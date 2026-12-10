//
// Canadian Hydrological Model - The Canadian Hydrological Model (CHM) is a novel
// modular unstructured mesh based approach for hydrological modelling
// Copyright (C) 2018 Christopher Marsh
//
// This file is part of Canadian Hydrological Model.
//
// Canadian Hydrological Model is free software: you can redistribute it and/or
// modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// Canadian Hydrological Model is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with Canadian Hydrological Model.  If not, see
// <http://www.gnu.org/licenses/>.
//

#include "metdata.hpp"
#include "rectilinear_grid.hpp"
#include <array>
#include <unordered_map>

metdata::metdata(const mesh& mesh, boost::filesystem::path output_dir, boost::optional<int> num_stations_to_use,
                 bool spline_forcing, boost::optional<double> search_radius)
    : _spline_mesh(spline_forcing ? mesh : nullptr), _search_radius(search_radius)
{
    _nc = nullptr;
    _use_netcdf = false;
    _n_timesteps = 0;
    _nstations = 0;

    is_first_timestep = true;
    _is_multipart_nc = false;
    _just_loaded_nc = false;
    _missing_z = false;
    _output_dir = output_dir;

    _mesh_proj4 = mesh->proj4();
    OGRSpatialReference srs;
    srs.importFromProj4(_mesh_proj4.c_str());
    _is_geographic = srs.IsGeographic();

    // make a copy as we might need to modify it
    _bounding_box = mesh->_bounding_box;

    _num_stations_to_use = num_stations_to_use;

    // write out the geojson and vtp of this rank's stations
    boost::filesystem::create_directories(output_dir / "forcing");
}

metdata::~metdata()
{

}

void metdata::load_from_listof_netcdf(const std::string& path, std::map<std::string, std::shared_ptr<filter_base> > filters)
{
    _is_multipart_nc = true;
    SPDLOG_DEBUG("Loading forcing from list of netcdf file");

    auto nclist_root = read_json(path);

    try
    {
        // Iterate through the array
        for (const auto& item : nclist_root)
        {
            const auto& obj = item.second;

            _nc_list.emplace(
                boost::posix_time::from_iso_string(obj.get<std::string>("start_time")),
                boost::posix_time::from_iso_string(obj.get<std::string>("end_time")),
                obj.get<std::string>("file_name")
            );

        }
    }
    catch (const pt::json_parser_error& e)
    {
        CHM_THROW_EXCEPTION(config_error, e.what());

    }

    auto [start_time, _, nc_path] = _nc_list.front();
    auto [___, end_time, ____] = _nc_list.back();

    _start_time = start_time;
    _end_time = end_time;

    SPDLOG_DEBUG("Global start is {}",  boost::posix_time::to_simple_string(start_time));
    SPDLOG_DEBUG("Global end is {}",  boost::posix_time::to_simple_string(end_time));

    _nc_list.pop();
    load_from_netcdf(nc_path, filters);

}

namespace
{
/// @param cell Flat index (row * nx + column) of the first of the four grid points in file order.
/// @param nx Number of longitude coordinates, also the row stride in the unpruned station array.
/// @return Two adjacent points on the first row followed by the corresponding pair on the next row.
std::array<size_t, 4> grid_corners(size_t cell, size_t nx) { return {cell, cell + 1, cell + nx, cell + nx + 1}; }

/// @param domain Mesh partition whose owned face centres are to be bracketed.
/// @param lons One-dimensional longitude coordinates in the NetCDF file's column order.
/// @param lats One-dimensional latitude coordinates in the NetCDF file's row order.
/// @param to_mesh Forcing-to-mesh coordinate transformation, or null when the mesh already uses geographic coordinates.
/// @return First corner's flat index for each local face, or std::nullopt where the face cannot be bracketed.
/// An empty vector means the reverse coordinate transformation could not be constructed or there are no local faces.
std::vector<std::optional<size_t>> enclosing_cells(const mesh& domain, const netcdf::vec& lons, const netcdf::vec& lats,
                                                   OGRCoordinateTransformation* to_mesh)
{
    // GDAL owns the destruction routine for the reverse transform. to_grid maps mesh face centres to lon/lat.
    using transform_ptr =
        std::unique_ptr<OGRCoordinateTransformation, decltype(&OGRCoordinateTransformation::DestroyCT)>;
    transform_ptr to_grid(to_mesh ? OGRCreateCoordinateTransformation(to_mesh->GetTargetCS(), to_mesh->GetSourceCS())
                                  : nullptr,
                          &OGRCoordinateTransformation::DestroyCT);
    if (to_mesh && !to_grid)
        return {};

    // These views validate both axes once and preserve the row and column order of the station array.
    rectilinear_axis longitude({lons->data(), lons->num_elements()});
    rectilinear_axis latitude({lats->data(), lats->num_elements()});
    // cells[i] stays empty if the centre of local face i cannot be transformed or lies outside either axis.
    std::vector<std::optional<size_t>> cells(domain->size_local_faces());
    for (size_t i = 0; i < cells.size(); ++i)
    {
        // x and y start in f's mesh CRS. The transformation writes longitude and latitude back into them.
        auto f = domain->face(i);
        double x = f->get_x(), y = f->get_y();
        if (to_grid && !to_grid->Transform(1, &x, &y))
            continue;
        // col and row are the first endpoint indices of the two bracketing intervals, even for a descending axis.
        auto col = longitude.interval(x);
        if (!col && to_grid) // PROJ may return -180..180 for a 0..360 forcing axis.
            col = longitude.interval(x < 0. ? x + 360. : x - 360.);
        const auto row = latitude.interval(y);
        if (col && row)
            cells[i] = *col + *row * lons->num_elements();
    }
    return cells;
}
} // namespace

std::shared_ptr<const station_list> metdata::enclosing_stations(size_t local_face) const
{
    return _face_corners.empty() ? nullptr : _face_corners.at(local_face);
}

void metdata::load_from_netcdf(const std::string& path, std::map<std::string, std::shared_ptr<filter_base> > filters, bool preserve_current_ts)
{
    if(_mesh_proj4 == "")
    {
        CHM_THROW_EXCEPTION(forcing_error, "Met loader not initialized with proj4 string");
    }

    SPDLOG_DEBUG("Found NetCDF file {}", path);

    _use_netcdf = true;
    _just_loaded_nc = true;
    _nc = std::make_unique<netcdf>();

    // only do this once, don't repeat if we have them cached
    if(_netcdf_filters.empty())
    {
        // make a copy of the filters and track what they provide
        for(auto& itr : filters)
        {
            _netcdf_filters[itr.first] = itr.second;
            for(auto& p : itr.second->provides())
            {
                _provides_from_nc_filters.insert(p);
            }
        }
    }

    // spatial reference conversions to ensure the virtual station coordinates are the same as the meshes'
    OGRSpatialReference insrs, outsrs;

    //enforce the order to be x,y
    insrs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);
    outsrs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER);

    insrs.SetWellKnownGeogCS("EPSG:4326");
    bool err = outsrs.importFromProj4(_mesh_proj4.c_str());

    if(err)
    {
        CHM_THROW_EXCEPTION(forcing_error, "Failure importing mesh proj4 string");
    }
    OGRCoordinateTransformation* coordTrans =  nullptr;
    if(!_is_geographic)
    {
        coordTrans = OGRCreateCoordinateTransformation(&insrs, &outsrs);
        if(!coordTrans)
        {
            CHM_THROW_EXCEPTION(forcing_error,"Error creating CRS transform in Met loader");
        }
    }

    try
    {
        // reset variables as we may have reloaded from a new netcdf file
        _variables.clear();
        _stations.clear();
        _face_corners.clear();
        _dD_tree.clear();
        _nc_ignored_variables.clear();

        _nc->open_GEM(path);

        _missing_z = _nc->missing_z();
    } catch(netCDF::exceptions::NcException& e)
    {
        OGRCoordinateTransformation::DestroyCT(coordTrans);
        CHM_THROW_EXCEPTION(forcing_error, fmt::format("Failed to open netcdf file {}. Error: {}", path, e.what()));
    }

    try
    {
        // these variables might have unknown to CHM variables names that we can convert to CHM names via
        // the standard_name mapping
        auto _variables_nc = _nc->get_variable_names();

        for(const auto& itr : _variables_nc)
        {
            std::string stdname;
            try
            {
                stdname = _nc->get_var_standard_name(itr);
            }
            catch(netCDF::exceptions::NcException& e)
            {
                _nc_ignored_variables.insert(itr);
                SPDLOG_WARN("No standard_name for nc var {}, ignoring", itr);
            }


            // check if we have a nc standard_name -> CHM mapping
            auto chm_var = itr;
            if(!stdname.empty())
            {
                auto mapped = CF_name_mapping::standard_names.right.find(stdname);
                if(mapped == CF_name_mapping::standard_names.right.end())
                {
                    _nc_ignored_variables.insert(itr);

                    // silence these warnings as it leads to users thinking something is wrong
                    if (stdname != "geopotential_height" && stdname != "time")
                        SPDLOG_WARN("Could not remap nc var {} with standard_name {}, ignoring", itr, stdname);

                    continue;
                }

                chm_var = mapped->second;
                SPDLOG_DEBUG("Remapping variable nc var {} to {} ", itr, chm_var);
            }
            _variables.insert(chm_var);
        }

        _variables.insert(_provides_from_nc_filters.begin(),_provides_from_nc_filters.end());
    } catch(netCDF::exceptions::NcException& e)
    {
        OGRCoordinateTransformation::DestroyCT(coordTrans);
        CHM_THROW_EXCEPTION(forcing_error, fmt::format("Failed to map variables. Error: {}", e.what()));
    }

    try{

        if(_is_multipart_nc)
        {
            // the global start and end times will have been handled by the multipart loader
            // only update the file start/end times
            _file_start_time = _nc->get_start();
            _file_end_time = _nc->get_end();

            // we need to compute this from the globally known start / end times
            // +1 to be inclusive of the start time
            _n_timesteps = (_end_time - _start_time).total_seconds() /  _nc->get_dt().total_seconds() +1 ;
        }
        else
        {
            _file_start_time = _start_time = _nc->get_start();
            _file_end_time = _end_time = _nc->get_end();
            _n_timesteps = _nc->get_ntimesteps();
        }



        _nstations = _nc->get_xsize() * _nc->get_ysize();
        _stations.resize(_nstations);

        SPDLOG_DEBUG( "Grid is (y) {} by (x) {}", _nc->get_ysize(),  _nc->get_xsize());

        SPDLOG_DEBUG("Loading lat/long grid...");
    } catch(netCDF::exceptions::NcException& e)
    {
        OGRCoordinateTransformation::DestroyCT(coordTrans);
        CHM_THROW_EXCEPTION(forcing_error, fmt::format("Failed to load coordinates. Error: {}", e.what()));
    }

    try
    {
        auto is_2D_coords = _nc->get_coord_dimensionality() == 2;

        std::variant<netcdf::data, netcdf::vec> lat = is_2D_coords ? std::variant<netcdf::data, netcdf::vec>(_nc->get_lat2D()) : std::variant<netcdf::data, netcdf::vec>(_nc->get_lat());
        std::variant<netcdf::data, netcdf::vec> lon = is_2D_coords ? std::variant<netcdf::data, netcdf::vec>(_nc->get_lon2D()) : std::variant<netcdf::data, netcdf::vec>(_nc->get_lon());

        SPDLOG_DEBUG("Building list of forcing inputs");

        // nx is the number of columns per row. cells maps local face indices to their first corner in this file.
        const auto nx = _nc->get_xsize();
        std::vector<std::optional<size_t>> cells;
        // Union of flat station indices at the corners of all cells needed on this rank, including outside its box.
        std::unordered_set<size_t> required;
        if (_spline_mesh && !is_2D_coords)
        {
            cells = enclosing_cells(_spline_mesh, std::get<netcdf::vec>(lon), std::get<netcdf::vec>(lat), coordTrans);
            for (const auto& cell : cells)
            {
                if (cell)
                {
                    // Each cell contributes four indices. Adjacent cells can share two stations.
                    const auto corners = grid_corners(*cell, nx);
                    required.insert(corners.begin(), corners.end());
                }
            }
        }

        netcdf::data e;
        if(!missing_z())
            e = _nc->get_z();


        // #pragma omp parallel for
        // hangs, unclear why, critical sections around the json and gdal calls
        // don't seem to help. Probably _dD_tree is not thread safe

        // guarantee at least this number of stations are found, might need to expand bbox
        size_t at_least = _num_stations_to_use ? *_num_stations_to_use : 0;
        size_t tries = 0;
        size_t skipped = 0; // Stations excluded from the primary search count on this bounding-box attempt.

        bool done = false;
        do
        {
            skipped = 0;
            for (size_t y = 0; y < _nc->get_ysize(); y++)
            {
                for (size_t x = 0; x < _nc->get_xsize(); x++)
                {
                    // Before compaction, index identifies the same grid point in _stations and required.
                    size_t index = x + y * _nc->get_xsize();

                    double latitude = 0;
                    double longitude = 0;
                    double z = -9999.;

                    if(is_2D_coords)
                    {
                        latitude = (*std::get<netcdf::data>(lat))[y][x];
                        longitude = (*std::get<netcdf::data>(lon))[y][x];
                    }
                    else
                    {
                        latitude = (*std::get<netcdf::vec>(lat))[y];
                        longitude = (*std::get<netcdf::vec>(lon))[x];
                    }

                    if(!missing_z())
                    {
                        z = (*e)[y][x];
                    }

                    // Some Netcdf files have NaN grid squares (latitude/longitude or sometimes height). Drop those points
                    // so downstream modules never see undefined forcing values.
                    if (std::isnan(latitude) || std::isnan(longitude) || std::isnan(z))
                    {
                        _stations.at(index) = nullptr;
                        ++skipped;
                        continue;
                    }

                    std::string station_name = std::to_string(index); // these don't really have names

                    //need to convert the input lat/long into the coordinate system our mesh is in
                    if (!_is_geographic)
                    {
                        //CRS created with the “EPSG:4326” or “WGS84” strings use the latitude first, longitude second axis order.
                        if (!coordTrans->Transform(1, &longitude, &latitude))
                        {
                            CHM_THROW_EXCEPTION(forcing_error, "Station=" + station_name + ": unable to convert coordinates to mesh format.");
                        }
                    }

                    // in_box determines eligibility for the primary search in mesh coordinates.
                    const bool in_box = longitude >= _bounding_box.x_min && longitude <= _bounding_box.x_max &&
                                        latitude >= _bounding_box.y_min && latitude <= _bounding_box.y_max;
                    if (!in_box)
                    {
                        // A required point outside the box is still loaded for the retry. Counting it as skipped
                        // allows the normal box expansion to find enough primary stations.
                        ++skipped;
                        if (!required.contains(index))
                            continue;
                    }

                    if(missing_z())
                        z = -9999; // estimate this later
                    else
                        z = (*e)[y][x];

                    std::shared_ptr<station> s = std::make_shared<station>(station_name,
                        longitude, latitude, z, _variables);

                    //holds the corresponding x,y grid cell of the netcdf file
                    s->_nc_x = x;
                    s->_nc_y = y;

                    //index this linear array as if it were 2D to make the lazy load in the main run() loop easier.
                    //it will allow us to pull out the station for a specific x,y more easily.
                    _stations.at(index) = s;

                    if (in_box)
                        _dD_tree.insert(boost::make_tuple(Kernel::Point_2(s->x(), s->y()), s));

                }
            }

            if(_nstations-skipped >= at_least)
                done = true;
            else
            {

                SPDLOG_DEBUG("Expanding station search bounding box by 25\%");

                double x_expansion = (_bounding_box.x_max - _bounding_box.x_min) * 0.25;
                double y_expansion = (_bounding_box.y_max - _bounding_box.y_min) * 0.25;

                // Expand in all directions
                _bounding_box.x_min -= x_expansion;
                _bounding_box.x_max += x_expansion;
                _bounding_box.y_min -= y_expansion;
                _bounding_box.y_max += y_expansion;

                // This will hold stale stations upon the bbox expansion, so clear it
                _dD_tree.clear();

                tries++;
            }

            // give up
            if(tries > 10)
            {
                CHM_THROW_EXCEPTION(forcing_error, "Tried to expanded the domain search by 250% but this was insufficient to "
                             "find any nearby forcing stations. This likely means that a station is too far away. If "
                             "using a netcdf input, it means the spatial resolution of the driving meteorology is "
                             "too coarse for a domain of this size.");

                done = true;
            }



        }while(!done);

        SPDLOG_DEBUG("Done initializing datastructure");

        // Resolve the flat grid indices before _stations is compacted. corner_lists caches one shared list per
        // cell on this rank for this load. A null mapped value records an incomplete cell.
        std::unordered_map<size_t, std::shared_ptr<const station_list>> corner_lists;
        _face_corners.resize(cells.size());
        for (size_t i = 0; i < cells.size(); ++i)
        {
            if (!cells[i])
                continue;
            // it identifies the cell used by local face i. Only its first face (inserted) builds the list.
            auto [it, inserted] = corner_lists.try_emplace(*cells[i]);
            if (inserted)
            {
                // Collect the loaded station at each corner index. Publish the list only if all four exist.
                station_list corners;
                for (auto index : grid_corners(*cells[i], nx))
                {
                    if (_stations[index])
                        corners.push_back(_stations[index]);
                }
                if (corners.size() == 4)
                    it->second = std::make_shared<const station_list>(std::move(corners));
            }

            // The radius is measured from f's centre to each station s. Faces sharing a cell can qualify differently.
            auto f = _spline_mesh->face(i);
            if (it->second &&
                (!_search_radius ||
                 std::all_of(it->second->begin(), it->second->end(), [&](const auto& s)
                             { return std::hypot(s->x() - f->get_x(), s->y() - f->get_y()) <= *_search_radius; })))
                _face_corners[i] = it->second;
        }
        _prune_nullptr_stations();
        SPDLOG_DEBUG("This rank is using # grid cells = {}", _stations.size());

        boost::mpi::communicator local;
        boost::filesystem::path nc_path(path);

        boost::filesystem::create_directories(_output_dir / "forcing" / nc_path.stem());
        auto forcing_point_path = _output_dir / "forcing" / nc_path.stem() / fmt::format("stations_{}.", local.rank());

        // SPDLOG_DEBUG("Forcing points: {}", forcing_point_path.string());
        // write_stations_to_ptv(forcing_point_path.string() + "vtp");
        write_stations_to_shp(forcing_point_path.string() + "geojson");

        // Give all the ranks a chance to expand the bbox and find the stations.
        // The output diagnostic forcing points and bbox need to be written before we bail if there were any mistakes
        local.barrier();

        if (_dD_tree.size() == 0)
        {
            CHM_THROW_EXCEPTION(forcing_error,
                                "All forcing grid cells were skipped due to being NaN values. Elevation and lat/lon,"
                                " regardless of the timestep the model is started from, are defined from timestep = 0 "
                                ". Ensure it is defined then. Also, could be a bounding box issue.");
        }


        
    } catch(netCDF::exceptions::NcException& e)
    {
        OGRCoordinateTransformation::DestroyCT(coordTrans);
        CHM_THROW_EXCEPTION(forcing_error, e.what());
    }

    OGRCoordinateTransformation::DestroyCT(coordTrans);
    _dt = _nc->get_dt();

    if(!preserve_current_ts)
        _current_ts = _file_start_time;
}

void metdata::load_from_ascii(std::vector<ascii_metdata> stations, int utc_offset)
{
    if(_mesh_proj4 == "")
    {
        CHM_THROW_EXCEPTION(config_error, "Metdata has not been initialized with the mesh and has no CRS.");
    }

    // a set of the ids we've loaded, ensure there are no duplicated IDs as there is some assumption we are not loading the same thing twic
    std::set<std::string> loaded_ids;

    for(auto& itr: stations)
    {
        if( (itr.latitude > 90 || itr.latitude < -90) ||
            (itr.longitude > 180 || itr.longitude < -180) )
        {
            CHM_THROW_EXCEPTION(forcing_error, "Station " + itr.id + " coordinate is invalid.");
        }


        if (!_is_geographic)
        {
            // spatial reference conversions to ensure the virtual station coordinates are the same as the meshes'
            OGRSpatialReference insrs, outsrs;

            insrs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER); // enforce x,y
            outsrs.SetAxisMappingStrategy(OAMS_TRADITIONAL_GIS_ORDER); // enforce x,y
            insrs.SetWellKnownGeogCS("EPSG:4326");
            bool err = outsrs.importFromProj4(_mesh_proj4.c_str());
            if(err)
            {
                CHM_THROW_EXCEPTION(forcing_error, "Failure importing mesh proj4 string");
            }

            OGRCoordinateTransformation* coordTrans =  OGRCreateCoordinateTransformation(&insrs, &outsrs);
            //CRS created with the “EPSG:4326” use the latitude first, longitude second axis order.
            if (!coordTrans->Transform(1, &itr.longitude, &itr.latitude))
            {
                CHM_THROW_EXCEPTION(forcing_error, "Station=" + itr.id + ": unable to convert coordinates to mesh format.");
            }
            // ensure we clean this up correctly
            OGRCoordinateTransformation::DestroyCT(coordTrans);
        }

        std::shared_ptr<station> s = std::make_shared<station>();
        s->ID(itr.id);
        s->x(itr.longitude);
        s->y(itr.latitude);
        s->z(itr.elevation);

        if(loaded_ids.find(s->ID()) == loaded_ids.end())
        {
            loaded_ids.insert(s->ID());
        }
        else
        {
            CHM_THROW_EXCEPTION(forcing_error, "Stations with duplicated ID (" + s->ID() + ") inserted.");
        }

        // load the ascii data into the timeseries object
        _ascii_stations.insert( std::make_pair(s->ID(), std::make_unique<ascii_data>()));
        _ascii_stations[s->ID()]->_obs.open(itr.path);

        // computes dt
        if(_ascii_stations[s->ID()]->_obs.get_date_timeseries().size() == 1)
        {
            CHM_THROW_EXCEPTION(model_init_error,"Unable to determine model timestep from only 1 input timestep.");
        }

        _ascii_stations[s->ID()]->_itr =  _ascii_stations[s->ID()]->_obs.begin();
        _ascii_stations[s->ID()]->id = s->ID();

        _variables = _ascii_stations[s->ID()]->_obs.list_variables();

        std::set<std::string> provides;

        for (auto filt : itr.filters)
        {
            filt->init();
            _ascii_stations[s->ID()]->filters.push_back(filt);         //copy the ptr for the filters, we own these now

            auto p = filt->provides();
            provides.insert(p.begin(),p.end());
        }

        _variables.insert(provides.begin(),provides.end());
        // init the datastore with timeseries variables + anything from the filters
        s->init(_variables);
        _stations.push_back(s);

        _dD_tree.insert( boost::make_tuple(Kernel::Point_2(s->x(),s->y()),s) );
    }

    // compute the dt for all stations and ensure they match
    std::vector<boost::posix_time::time_duration> dts;
    for(auto& itr: _ascii_stations)
    {
        auto t0 = itr.second->_obs.get_date_timeseries().at(0);
        auto t1 = itr.second->_obs.get_date_timeseries().at(1);
        auto dt = (t1 - t0);
        dts.push_back(dt);
    }

    if(dts.empty() || !std::all_of(dts.begin(),dts.end(),
                     [&](const auto& r) {return r==dts.front();}) )
    {
        CHM_THROW_EXCEPTION(model_init_error, "Input forcing file timesteps are not consistent");
    }

    _dt = dts.front();

    std::tie(_start_time,_end_time) = find_unified_start_end();
    subset(_start_time,_end_time); //subset assumes we have a valid dt

    // even though multi-part ascii text files are not supported, various pieces of code assumes that both start_times
    // are valid

    _current_ts = _file_start_time = _start_time;
    _file_end_time = _end_time;

    SPDLOG_DEBUG(boost::posix_time::to_simple_string(_current_ts));
    _n_timesteps = _ascii_stations.begin()->second->_obs.get_date_timeseries().size(); //grab the first timeseries, they are all the same period now
    _nstations = _ascii_stations.size();

}

boost::posix_time::ptime metdata::start_time()
{
    return _start_time;
}
boost::posix_time::ptime metdata::end_time()
{
    return _end_time;
}

boost::posix_time::time_duration metdata::dt()
{
    return _dt;
}
size_t metdata::dt_seconds()
{
    return dt().total_seconds();
}

size_t metdata::n_timestep()
{
    return _n_timesteps;
}
boost::posix_time::ptime metdata::current_time()
{
    return _current_ts;
}

std::string metdata::current_time_str()
{
    return boost::posix_time::to_iso_string(current_time());
}
std::string metdata::start_time_str()
{
    return boost::posix_time::to_iso_string(start_time());
}
std::string metdata::end_time_str()
{
    return boost::posix_time::to_iso_string(end_time());
}

std::set<std::string> metdata::list_variables()
{
    return _variables;
}

void metdata::check_ts_consistency()
{
    //ensure all the stations have the same start and end times
    // per-timestep agreeent happens during runtime.

    for (auto& itr : _ascii_stations)
    {
        if (itr.second->_obs.get_date_timeseries().at(0) != _start_time ||
            itr.second->_obs.get_date_timeseries().back() != _end_time)
        {
            CHM_THROW_EXCEPTION(forcing_timestep_mismatch,
                                     "Timestep mismatch at station: " + itr.second->id);
        }
    }
}
bool metdata::is_netcdf()
{
    return _use_netcdf;
}
void metdata::subset(boost::posix_time::ptime start, boost::posix_time::ptime end)
{
    if( _dt.total_seconds() == 0)
    {
        CHM_THROW_EXCEPTION(forcing_error, "dt = 0");
    }
    // the netcdf files are simple and don't need this subsetting
    if(!_use_netcdf)
    {
        for(auto& itr : _ascii_stations)
        {
            itr.second->_obs.subset(start, end);
            itr.second->_itr = itr.second->_obs.begin();
        }
    }

    _start_time = start;
    _end_time = end;
    _current_ts = _start_time;

    _n_timesteps = ( (_end_time+_dt) - _start_time).total_seconds() / _dt.total_seconds(); // need to add +dt so that we are inclusive of the last timestep
}

std::pair<boost::posix_time::ptime,boost::posix_time::ptime> metdata::start_end_time()
{
    return std::make_pair(_start_time,_end_time);
}

std::pair<boost::posix_time::ptime,boost::posix_time::ptime> metdata::find_unified_start_end()
{
    if(!_use_netcdf)
    {

        _start_time = _ascii_stations.begin()->second->_obs.get_date_timeseries().at(0);
        _end_time = _ascii_stations.begin()->second->_obs.get_date_timeseries().back();

        // find the latest start time and the earliest end time
        for (auto& itr: _ascii_stations)
        {
            auto tmp = itr.second->_obs.get_date_timeseries().front();

            if (tmp > _start_time)
                _start_time = tmp;

            tmp = itr.second->_obs.get_date_timeseries().back();
            if (tmp < _end_time)
                _end_time = tmp;
        }
    }
    else
    {
        _start_time = _nc->get_start();
        _end_time = _nc->get_end();
    }
    return std::make_pair(_start_time,_end_time);
}

size_t metdata::nstations()
{
    return _nstations;
}

void metdata::write_stations_to_ptv(const std::string& path)
{
    assert(_nstations > 0);
    vtkSmartPointer<vtkPoints> points = vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkStringArray> labels = vtkSmartPointer<vtkStringArray>::New();
    labels->SetName("Station name");
    labels->SetNumberOfValues(_nstations);
    for(size_t i = 0; i < _nstations;i++)
    {
        auto s = _stations.at(i);
        if(!s)
            continue ;
        points->InsertNextPoint(s->x(), s->y(), s->z());
        labels->SetValue(i, s->ID() );
    }
    vtkSmartPointer<vtkPolyData> polydata = vtkSmartPointer<vtkPolyData>::New();
    polydata->SetPoints(points);
    polydata->GetPointData()->AddArray(labels);
    // Write the file
    vtkSmartPointer<vtkXMLPolyDataWriter> writer = vtkSmartPointer<vtkXMLPolyDataWriter>::New();
    writer->SetFileName(path.c_str());

#if VTK_MAJOR_VERSION <= 5
    writer->SetInput(polydata);
#else
    writer->SetInputData(polydata);
#endif

    writer->Write();
}

std::shared_ptr<station> metdata::at(size_t idx)
{
    return _stations.at(idx);
}

bool metdata::next()
{
    bool has_next = false;

    // allows for doing first timestep loading without incrementing the timestep
     if(!is_first_timestep)
        _current_ts = _current_ts + _dt;

    if(_use_netcdf)
    {
        has_next = next_nc();
    }
    else
    {
        has_next = next_ascii();
    }

    is_first_timestep = false;
    return has_next;
}

bool metdata::next_ascii()
{
    SPDLOG_DEBUG(boost::posix_time::to_simple_string(_current_ts));
    for(size_t i = 0; i < nstations();i++)
    {
        auto s = _stations.at(i);
        auto& proxy = _ascii_stations[s->ID()];

        //the very first timestep needs to handle loading the data without incrementing the internal iterators
        if(!is_first_timestep)
        {
            ++proxy->_itr;
            if (proxy->_itr == proxy->_obs.end())
                return false;
        }


        if(proxy->_itr->get_posix() != _current_ts)
        {
            CHM_THROW_EXCEPTION(forcing_error,
                "Mismatch between model timestep and ascii file timestep. Current model = " +
                boost::posix_time::to_simple_string(_current_ts) + ", ascii was:"+
                boost::posix_time::to_simple_string(proxy->_itr->get_posix()) +" @station id="+s->ID());
        }

        // don't use the stations variable map as it'll contain anything inserted by a filter which won't exist in the ascii file
        for (auto &v: proxy->_obs.list_variables() )
        {
            (*s)[v] = proxy->_itr->get(v);

        }

        //get the list of filters to run for this station
        auto filters = proxy->filters;

        for (auto& filt : filters)
        {
            filt->process(s);
        }

        s->set_posix(_current_ts);

    }

    return true;
}

bool metdata::nc_just_loaded()
{
    return _just_loaded_nc;
}

bool metdata::next_nc()
{

    // assume we won't have to load a netcdf
    _just_loaded_nc = false;

    //_current_ts is already ++ from the next() call
    if(_current_ts > _end_time)
    {
        return false;
    }

    if(_is_multipart_nc && (_current_ts > _file_end_time))
    {

        // we have no extra nc to process and we are at the end
        if(_nc_list.empty() )
        {
            return false; // we've run out of data, we done
        }

        // we might be trying to start from a time that isn't in the first loaded netcdf file
        // so find the right file. Otherwise, we are just loading the next file
        std::string file_name;
        while(!_nc_list.empty())
        {
            auto [start_time, end_time, mp_fname] = _nc_list.front();
            _nc_list.pop();
            if (_current_ts <= end_time)
            {
                file_name = mp_fname;
                break;
            }
        }

        // edge case:
        // IF we are the first timestep AND we have a user/chkpt supplied start
        // the nc file load will overwrite the current_ts time, which currently holds this custom time.
        // we can't hit this on the first time step AND have (_current_ts > _file_end_time) without having to
        // load extra files

        // we already have the filters cached, so don't pass it in again
        load_from_netcdf(file_name,
            {}, // these will be cached
            is_first_timestep);


    }

    //The call to netCDF isn't thread safe. It is protected by a critical section, but it's costly, and not running this
    // in parallel is about 2x faster  #pragma omp parallel for
    for(size_t i = 0; i < nstations();i++)
    {
        auto s = _stations.at(i);

        // we might have a NaN point (a nullptr station), just keep going
        if(!s)
            continue;

        s->set_posix(_current_ts);

        // don't use the stations variable map as it'll contain anything inserted by a
        // filter which won't exist in the nc file
        // note: this iterates over the netcdf variables names, which we might need to shim to be the currently
        // excepted CHM names
        for (auto &v: _nc->get_variable_names() )
        {
            if(_nc_ignored_variables.contains(v))
            {
                // SPDLOG_DEBUG("ignoring variable {}", v);
                continue;
            }


            double d = _nc->get_var(v, _current_ts, s->_nc_x, s->_nc_y);

            auto stdname = _nc->get_var_standard_name(v);
            auto chm_var = CF_name_mapping::standard_names.right.find(stdname)->second;

            auto unit = _nc->get_unit(v);

            if(stdname == "precipitation_amount" && unit == "m")
            {
                // auto ud = d * si::metre;
                // d = ud.numerical_value_in(si::unit_symbols::mm);
                d = d * 1000.0;
            }

            if(stdname == "air_temperature" && unit == "K")
            {
                //auto ud = d * si::kelvin;
                //d = ud.numerical_value_in(si::degree_Celsius);
                d = d - 273.15;
            }

            if(stdname == "relative_humidity" && unit == "1")
            {
                d = d * 100.;
            }

            // SPDLOG_DEBUG("nc var:{} chm_var: {}", v, chm_var);
            (*s)[chm_var] = d;

        }

        // run all the filters for this station
        for (auto& f : _netcdf_filters)
        {
            f.second->process(s);
        }
    }

    return true;

}

std::vector< std::shared_ptr<station> > metdata::get_stations_in_radius(double x, double y, double radius )
{
    // define exact circular range query  (fuzziness=0)
    Kernel::Point_2 center(x, y);
    Fuzzy_circle exact_range(center, radius);

    std::vector<boost::tuple<Kernel::Point_2, std::shared_ptr<station> > > result;
    _dD_tree.search(std::back_inserter(result), exact_range);

    std::vector< std::shared_ptr<station> > stations;
    stations.reserve(result.size());
    for (auto& itr : result)
    {
        stations.push_back( boost::get<1>(itr));
    }
    return stations;

}

std::vector< std::shared_ptr<station> > metdata::nearest_station(double x, double y,unsigned int N)
{
    Kernel::Point_2 query(x,y);
    Neighbor_search search(_dD_tree, query, N);

    std::vector< std::shared_ptr<station> > stations;
    for (auto itr : search)
    {
        stations.push_back( boost::get<1>(itr.first));
    }
    return stations;

}

void metdata::_prune_nullptr_stations()
{
    _stations.erase(
    std::remove_if(_stations.begin(), _stations.end(),
                   [](auto const& it) {
                       return it == nullptr;   // erase only nullptr entries
                   }),
    _stations.end());

    _nstations = _stations.size();
}

void metdata::prune_stations(std::unordered_set<std::string>& station_ids)
{
    _stations.erase(
        std::remove_if(std::begin(_stations), std::end(_stations),
        [&](auto const& it)
        {
          //handle nan stations from the nc
          return (!it || station_ids.find(it->ID()) != std::end(station_ids));
        }),
        std::end(_stations));

    _nstations = _stations.size();
}

std::vector< std::shared_ptr<station>>& metdata::stations()
{
    return _stations;
}

bool metdata::is_multipart_nc()
{
    return _is_multipart_nc;
}

void metdata::write_stations_to_shp(const std::string& fname)
{
    std::vector<std::tuple<float, float>> xy;
    for(auto itr: _stations)
    {
        if(itr)
            xy.emplace_back(itr->x(), itr->y());
    }
    gis::xy2geojson(xy, fname, _mesh_proj4);
}

bool metdata::missing_z()
{
    return _missing_z;
}

void metdata::set_working_output_dir(boost::filesystem::path working_dir)
{
    _output_dir = working_dir;
}
