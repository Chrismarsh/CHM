// SPDX-License-Identifier: GPL-3.0-or-later
#include "snow_redistribution.hpp"
#include "snowslide_pde.hpp"
#include <boost/property_tree/json_parser.hpp>
#include <gtest/gtest.h>
#include <iterator>

namespace
{
constexpr double rad = std::numbers::pi / 180;
snowslide::Release paper(double slope, double swe, double vert, double vegetation = 0)
{
    return snowslide::release(snowslide::Profile::bernhardt_schulz, slope * rad, vegetation, 3178.4, -1.998, swe,
                              vert * std::cos(slope * rad), vert, 500);
}

TEST(SnowSlidePhysics, PaperTriggerDepthVegetationAndSteepSweFloor)
{
    EXPECT_EQ(paper(25, 1000, 10).mass, 0);
    EXPECT_GT(paper(25.001, 1000, 10).mass, 0);
    EXPECT_NEAR(paper(40, 800, 4).mass, 440, 1e-10);
    EXPECT_NEAR(paper(40, 800, 4, 3).mass, 200, 1e-10);
    EXPECT_NEAR(paper(74.99, 200, 1).mass, 100, 0.1);
    EXPECT_EQ(paper(75, 200, 1).mass, 150);
    EXPECT_EQ(paper(80, 200, 2).mass, 150);
    EXPECT_EQ(paper(80, 200, 0.5).mass, 150);
    EXPECT_EQ(paper(80, 35, 0.5).mass, 0);
    EXPECT_EQ(paper(80, 0, 0).capacity_left, 50);
}

TEST(SnowSlidePhysics, ChmNormalDepthAndDensity)
{
    const std::array slopes{30., 45., 60., 75.}, expected{3.079, 1.118, 0.445, 0.148};
    for (size_t i = 0; i < slopes.size(); ++i)
        EXPECT_NEAR(snowslide::chm_depth(slopes[i] * rad, 0, 3178.4, -1.998), expected[i], 0.001);
    const auto r = snowslide::release(snowslide::Profile::chm_vionnet, 60 * rad, 1.0, 3178.4, -1.998, 800, 2, 4, 500);
    EXPECT_EQ(r.mass, 400);
    EXPECT_EQ(r.normal_removed, 1);
    EXPECT_EQ(r.vertical_left, 2);
    EXPECT_EQ(r.capacity_left, 0);
    EXPECT_EQ(snowslide::chm_depth(5 * rad, 0, 3178.4, -1.998), 20);
}

TEST(SnowSlidePhysics, FluxReversesAndJacobianIncludesTheMovingSurface)
{
    const double a = 40, b = 20, rho = 300, T = 7, epsilon = 1e-5;
    for (double bed : {-2., 2.})
    {
        auto flux = [&](double x, double y) { return snowslide::edge_flux(x, y, bed + (x - y) / rho, T, rho); };
        const auto f = flux(a, b);
        EXPECT_DOUBLE_EQ(f.value, -snowslide::edge_flux(b, a, -bed + (b - a) / rho, T, rho).value);
        EXPECT_NEAR(f.donor_derivative, (flux(a + epsilon, b).value - flux(a - epsilon, b).value) / (2 * epsilon),
                    1e-8);
        EXPECT_NEAR(f.neighbour_derivative, (flux(a, b + epsilon).value - flux(a, b - epsilon).value) / (2 * epsilon),
                    1e-8);
    }
    EXPECT_EQ(snowslide::edge_flux(a, b, 0, T, rho).value, 0);
}

TEST(SnowSlidePhysics, TrackHoldsOnlyItsRemainingCapacity)
{
    // 100 mm mobile SWE at 300 kg/m³ is a 1/3 m layer. A 1 m head drop exposes it all.
    EXPECT_EQ(snowslide::deposit(100., .5, 0., 1., 300.), 0.);
    EXPECT_EQ(snowslide::deposit(100., .5, 12., 1., 300.), 12.);
    EXPECT_EQ(snowslide::deposit(100., .5, 0., 0., 300.), 50.);
}

TEST(SnowSlidePhysics, SettlingIsContinuousAsTheHeadDropCrossesZero)
{
    // A 0.2 m drop exposes 60 mm SWE. Half of the sheltered 40 mm can settle.
    EXPECT_NEAR(snowslide::deposit(100., .5, 12., .2, 300.), 20., 1e-12);
    EXPECT_EQ(snowslide::deposit(100., .5, 35., .2, 300.), 35.);
    EXPECT_EQ(snowslide::deposit(100., .5, 100., .2, 300.), 50.);
    EXPECT_NEAR(snowslide::deposit(100., .5, 0., 1e-9, 300.), 50. - 1.5e-7, 1e-12);
    EXPECT_EQ(snowslide::deposit(100., .5, 0., -1e-9, 300.), 50.);
}

TEST(SnowSlidePhysics, WindErosionReducesMassAndBothDepthsBeforeRelease)
{
    double swe = 200, normal = 0.4, vertical = 2;
    snowslide::reserve_wind_erosion(75, swe, normal, vertical);
    EXPECT_DOUBLE_EQ(swe, 200);
    EXPECT_DOUBLE_EQ(normal, 0.4);
    EXPECT_DOUBLE_EQ(vertical, 2);
    snowslide::reserve_wind_erosion(-100, swe, normal, vertical);
    EXPECT_DOUBLE_EQ(swe, 100);
    EXPECT_DOUBLE_EQ(normal, 0.2);
    EXPECT_DOUBLE_EQ(vertical, 1);
    EXPECT_DOUBLE_EQ(paper(80, swe, vertical).mass, 50);
    snowslide::reserve_wind_erosion(-150, swe, normal, vertical);
    EXPECT_DOUBLE_EQ(swe, 0);
    EXPECT_DOUBLE_EQ(normal, 0);
    EXPECT_DOUBLE_EQ(vertical, 0);
}

// The JSON reader loads a serial mesh. Give its faces the same ownership,
// halo metadata and row numbering used by CHM's partitioned mesh reader.
class FanMesh : public triangulation
{
  public:
    void distribute()
    {
        partition_mesh();
        for (auto f : _faces)
        {
            f->owner = determine_owner_of_global_index(static_cast<int>(f->cell_global_id), _num_faces_in_partition);
            f->is_ghost = f->owner != _comm_world.rank();
            if (!f->is_ghost)
                _global_to_local_faces_index_map[f->cell_global_id] = f->cell_local_id;
        }
        determine_local_boundary_faces();
        determine_process_ghost_faces_nearest_neighbors();
        determine_ghost_owners();
        setup_nearest_neighbor_communication();
    }
};

TEST(SnowSlideEvent, TailStepCeilingCanMatchOrExceedTheInitialCeiling)
{
    config_file cfg;
    cfg.put("event_step", 8.);
    cfg.put("event_tail_max_step", 4.);
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
    cfg.put("event_tail_max_step", 8.);
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
    cfg.put("event_step", 2048.);
    cfg.erase("event_tail_max_step");
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
}

TEST(SnowSlideEvent, SaturatedFacesSettleAcrossALevelSharedEdge)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 2)
        GTEST_SKIP() << "The fixture has two faces";
    // Both faces slope steeply in x. Their centres lie along a contour, so only the
    // evolving snow surface drives flow across their shared edge.
    std::istringstream json(R"({"mesh":{"version":"1.0.0","proj4":"+proj=utm +zone=11","is_geographic":0,
        "nvertex":4,"nelem":2,"vertex":[[0,0,1000],[48,0,1110],[24,24,1055],[24,-24,1055]],
        "elem":[[0,1,2],[1,0,3]],"neigh":[[-1,-1,1],[-1,-1,0]]},"parameters":{}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    fan->from_json(spec);
    mesh domain = fan;
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("event_step", 8.);
    cfg.put("log_timing", true);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    constexpr double release_swe = 1500.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
        const double swe = capacity + (f->cell_global_id == 0 ? release_swe : 0.);
        (*f)["swe"_s] = swe;
        (*f)["snowdepthavg"_s] = swe / 300.;
        (*f)["snowdepthavg_vert"_s] = swe / (300. * std::cos(f->slope()));
    }
    slide.run(domain);
    double net = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_release_swe"_s], f->cell_global_id == 0 ? release_swe : 0., 1e-10);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], release_swe / 2., .1);
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.);
        net += (*f)["delta_avalanche_mass"_s];
    }
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>()), 0., 1e-8);
}

TEST(SnowSlideEvent, NearlyLevelRunoutBoundsTheRemainingDepositOnTheSmallerFace)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 2)
        GTEST_SKIP() << "The fixture has two faces";
    std::istringstream json(R"({"mesh":{"version":"1.0.0","proj4":"+proj=utm +zone=11","is_geographic":0,
        "nvertex":4,"nelem":2,"vertex":[[0,0,0],[3,0,18],[1.5,5.2,9],[1.5,-2.6,9]],
        "elem":[[0,1,2],[1,0,3]],"neigh":[[-1,-1,1],[-1,-1,0]]},"parameters":{}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    // The donor has twice the receiver's area. Even with all 2 mm deposited on the receiver
    // the donor's stationary surface is 1 micrometre higher, so every bit can drain to it.
    const double final_depth = 2.0 * std::sqrt(37.0) / snow_redistribution::default_deposit_density;
    std::next(spec.get_child("mesh.vertex").begin(), 2)->second.back().second.put_value(9.0 + 3 * (final_depth + 1e-6));
    fan->from_json(spec);
    mesh domain = fan;
    config_file cfg;
    cfg.put("log_timing", true);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double swe = f->cell_global_id == 0 ? 51.0 : 50.0;
        (*f)["swe"_s] = swe;
        (*f)["snowdepthavg_vert"_s] = swe / 100.0;
        (*f)["snowdepthavg"_s] = (swe / 100.0) * std::cos(f->slope());
    }
    slide.run(domain);
    double net = 0.0;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const bool donor = f->cell_global_id == 0;
        EXPECT_DOUBLE_EQ((*f)["avalanche_release_swe"_s], donor ? 1.0 : 0.0);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], donor ? 0.0 : 2.0, donor ? 0.05 : 0.1);
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.0);
        net += (*f)["delta_avalanche_mass"_s];
    }
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>()), 0.0, 1e-12);

    // Drain to the strict relative threshold starting at the default 0.25 interval.
    // Holding that cap throughout the tail would exhaust the 100,000-trial guard.
    cfg.put("event_tail_abs_tol", 0.0);
    snowslide_pde reference(cfg);
    reference.global_param = slide.global_param;
    reference.init(domain);
    reference.run(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], f->cell_global_id == 0 ? 0.0 : 2.0, 2e-8);
    }
}

enum class Boundary
{
    closed,
    closed_with_wind,
    outlet,
    raised_fan,
    water
};

class SnowSlideFan : public ::testing::TestWithParam<Boundary>
{
};

pt::ptree fan_spec()
{
    std::istringstream json(R"({"mesh":{"version":"1.0.0","proj4":"+proj=utm +zone=11","is_geographic":0,
        "nvertex":6,"nelem":4,"vertex":[[0,0,0],[30,0,0],[15,26,0],[-15,26,120],[45,26,120],[15,-26,-3]],
        "elem":[[0,2,3],[0,1,2],[2,1,4],[1,0,5]],"neigh":[[-1,-1,1],[2,0,3],[-1,-1,1],[-1,-1,1]]},
        "parameters":{"snowslide_outlet":[0,0,0,0]}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    return spec;
}

TEST(SnowSlideEvent, DepositDensityUsesTheReceivingColumnAndSurvivesTheHandoff)
{
    auto fan = std::make_shared<FanMesh>();
    mesh domain = fan;
    auto spec = fan_spec();
    fan->from_json(spec);
    config_file cfg;
    cfg.put("deposit_density_mode", "wet_dry");
    snowslide_pde slide(cfg);
    slide.set_optional_found("Sliq[0]");
    slide.global_param = std::make_shared<global>();
    std::set<std::string> fields{"swe", "snowdepthavg", "snowdepthavg_vert", "Sliq[0]", "drift_mass"};
    for (const auto& v : *slide.provides())
        fields.insert(v.name);
    fan->init_timeseries(fields);
    fan->distribute();
    slide.init(domain);
    // Two steep donors, a wet receiving face, and a bare receiving face.
    constexpr std::array swe{200., 10., 200., 0.}, liquid{0., .3, -9999., 0.}, rho{350., 500., 400., 400.};
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto id = f->cell_global_id;
        (*f)["swe"] = swe[id];
        (*f)["snowdepthavg"] = swe[id] / 250.;
        (*f)["snowdepthavg_vert"] = (*f)["snowdepthavg"] / std::cos(f->slope());
        (*f)["Sliq[0]"] = liquid[id];
    }
    slide.run(domain);
    // Use the same reader as the four snow models, with both gross and legacy fields available.
    snowslide_pde reader(config_file{});
    snow_redistribution::declare_inputs(reader);
    for (const auto& key : *reader.optionals())
        reader.set_optional_found(key);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto id = f->cell_global_id;
        EXPECT_EQ((*f)["avalanche_deposit_density"], rho[id]);
        const double deposited = (*f)["avalanche_deposit_swe"];
        const double released = (*f)["avalanche_release_swe"];
        const double ddepth = (*f)["delta_avalanche_snowdepth"] / f->get_area();
        EXPECT_NEAR(ddepth, deposited / rho[id] - released / 250., 1e-10);
        if (id == 1 || id == 3)
        {
            EXPECT_GT(deposited, 1.);
        }
        // Simultaneous release and differently packed replacement on the same face.
        (*f)["drift_mass"] = 15.;
        (*f)["avalanche_release_swe"] = (*f)["avalanche_deposit_swe"] = 20.;
        (*f)["avalanche_deposit_density"] = 400.;
        (*f)["delta_avalanche_mass"] = 0.;
        auto mixed = snow_redistribution::read(reader, f);
        EXPECT_EQ(mixed.erosion(), 20.);
        EXPECT_EQ(mixed.incoming(), 35.);
        EXPECT_DOUBLE_EQ(mixed.incoming_depth(), .1);
        EXPECT_DOUBLE_EQ(mixed.incoming_density(), 350.);
        (*f)["drift_mass"] = -5.;
        mixed = snow_redistribution::read(reader, f);
        EXPECT_EQ(mixed.erosion(), 25.);
        EXPECT_EQ(mixed.incoming(), 20.);
        EXPECT_DOUBLE_EQ(mixed.incoming_depth(), .05);
    }
}

TEST(SnowSlideEvent, RestoresNetTransferFromAnOlderCheckpoint)
{
    auto fan = std::make_shared<FanMesh>();
    mesh domain = fan;
    auto spec = fan_spec();
    fan->from_json(spec);
    snowslide_pde slide(config_file{});
    slide.global_param = std::make_shared<global>();
    std::set<std::string> fields;
    for (const auto& v : *slide.provides())
        fields.insert(v.name);
    fan->init_timeseries(fields);
    fan->distribute();
    slide.init(domain);
    const auto path =
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("slide-old-%%%%-%%%%.nc");
    {
        netcdf file;
        file.create(path.string());
        for (const std::string key : {"delta_avalanche_mass", "delta_avalanche_snowdepth", "delta_avalanche_mass_sum",
                                      "delta_avalanche_snowdepth_sum"})
        {
            const std::string name = "snowslide_pde:" + key;
            file.create_variable1D(name, fan->size_local_faces());
            for (size_t i = 0; i < fan->size_local_faces(); ++i)
                file.put_var1D(name, i, (key == "delta_avalanche_mass" ? .02 : .04) * fan->face(i)->get_area());
        }
    }
    {
        netcdf file;
        file.open(path.string());
        slide.load_checkpoint(domain, file);
    }
    boost::filesystem::remove(path);
    snowslide_pde reader(config_file{});
    snow_redistribution::declare_inputs(reader);
    for (auto key : {"delta_avalanche_mass", "delta_avalanche_snowdepth", "avalanche_deposit_density"})
        reader.set_optional_found(key);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto incoming = snow_redistribution::read(reader, f);
        EXPECT_NEAR(incoming.deposit, 20., 1e-12);
        EXPECT_NEAR(incoming.density, 500., 1e-12);
        EXPECT_DOUBLE_EQ(incoming.release, 0.);
    }
}

TEST(SnowSlideHalo, ExchangesPairedFieldsInOrderAndPreservesScalarTransfers)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() < 2 || fan->_comm_world.size() > 4)
        GTEST_SKIP() << "The fixture needs two to four MPI ranks";
    auto spec = fan_spec();
    fan->from_json(spec);
    fan->init_timeseries({"first", "second"});
    fan->distribute();
    constexpr auto first = xxh64::hash("first", 5);
    constexpr auto second = xxh64::hash("second", 6);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        (*f)[first] = 10. + f->cell_global_id;
        (*f)[second] = -20. - f->cell_global_id;
    }
    fan->ghost_neighbors_communicate_variables({second, first});
    const auto check_ghosts = [&](double first_base)
    {
        size_t checked = 0;
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
            for (int j = 0; j < 3; ++j)
                if (auto n = fan->face(i)->neighbor(j); n != nullptr && n->is_ghost)
                {
                    EXPECT_DOUBLE_EQ((*n)[first], first_base + n->cell_global_id);
                    EXPECT_DOUBLE_EQ((*n)[second], -20. - n->cell_global_id);
                    ++checked;
                }
        EXPECT_GT(checked, 0U);
    };
    check_ghosts(10.);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        (*f)[first] += 30.;
        (*f)[second] = 100.;
    }
    fan->ghost_neighbors_communicate_variable("first");
    check_ghosts(40.);
}

TEST_P(SnowSlideFan, TwoSourcesFeedTwoFanFacesAndCloseTheWaterBudget)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 4)
        GTEST_SKIP() << "The fixture has four faces";
    auto spec = fan_spec();
    const bool outlet = GetParam() == Boundary::outlet;
    const bool water = GetParam() == Boundary::water;
    const bool wind = GetParam() == Boundary::closed_with_wind;
    const bool trace = GetParam() == Boundary::closed || wind;
    if (GetParam() == Boundary::raised_fan)
        spec.get_child("mesh.vertex").back().second.back().second.put_value(0.3); // A 0.1 m adverse bed step.
    if (water)
    {
        pt::ptree cover;
        for (int id : {0, 0, 0, 1})
        {
            pt::ptree value;
            value.put_value(id);
            cover.push_back({"", value});
        }
        spec.add_child("parameters.landcover", cover);
    }
    fan->from_json(spec);
    fan->face(3)->parameter("snowslide_outlet"_s) = outlet ? 1 : 0;
    mesh domain = fan;
    config_file config;
    if (wind)
    {
        config.put("reserve_drift_erosion", true);
        config.put("log_timing", true);
    }
    snowslide_pde slide(config);
    slide.global_param = std::make_shared<global>();
    slide.global_param->parameters.put("landcover.1.is_water", true);
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    if (wind)
        variables.insert("drift_mass");
    if (trace)
    {
        slide.set_optional_found("crocus_pending_snow");
        variables.insert("crocus_pending_snow");
    }
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const bool source = f->cell_global_id == 0 || f->cell_global_id == 2;
        (*f)["swe"_s] = source ? 200 : 0;
        (*f)["snowdepthavg"_s] = source ? 0.4 : 0;
        (*f)["snowdepthavg_vert"_s] = (*f)["snowdepthavg"_s] / std::cos(f->slope());
        if (wind)
        {
            constexpr std::array drift{-100., 0., 100., -9999.};
            (*f)["drift_mass"_s] = drift[f->cell_global_id];
        }
        if (trace)
        {
            (*f)["crocus_pending_snow"_s] = f->cell_global_id == 1 ? 0.00005 : 0;
            (*f)["swe"_s] += (*f)["crocus_pending_snow"_s];
        }
    }
    if (water)
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
            if (auto f = fan->face(i); f->cell_global_id == 3)
                (*f)["swe"_s] = (*f)["snowdepthavg"_s] = (*f)["snowdepthavg_vert"_s] = -9999.;
    slide.global_param->first_time_step = false;
    slide.run(domain);
    // A closed and an exporting event must give the same fan split on all partitions.
    std::vector<double> adaptive_deposit(fan->size_local_faces());
    double net = 0, exported = 0;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const bool source = f->cell_global_id == 0 || f->cell_global_id == 2;
        const double source_release = wind && f->cell_global_id == 0 ? 50. : 150.;
        EXPECT_EQ((*f)["avalanche_deposit_density"_s], 400.);
        EXPECT_DOUBLE_EQ((*f)["avalanche_release_swe"_s], source ? source_release : 0.);
        if (water && f->cell_global_id == 3)
            EXPECT_EQ((*f)["avalanche_deposit_swe"_s], 0.);
        else if (!source)
            EXPECT_GT((*f)["avalanche_deposit_swe"_s], 1.0);
        EXPECT_GE((*f)["avalanche_deposit_swe"_s], 0);
        if (trace && f->cell_global_id == 1)
            EXPECT_DOUBLE_EQ((*f)["swe"_s], 0.00005);
        net += (*f)["delta_avalanche_mass"_s];
        exported += (*f)["avalanche_export_volume"_s];
        RecordProperty("face_" + std::to_string(f->cell_global_id) + "_deposit_mm",
                       std::to_string((*f)["avalanche_deposit_swe"_s]));
        adaptive_deposit[i] = (*f)["avalanche_deposit_swe"_s];
    }
    net = boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>());
    exported = boost::mpi::all_reduce(fan->_comm_world, exported, std::plus<double>());
    EXPECT_NEAR(net + exported, 0, 1e-7);
    if (outlet)
        EXPECT_GT(exported, 0);
    else
        EXPECT_EQ(exported, 0);
    // Persist the coupling state before another module consumes it.
    const auto path =
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("chm-slide-%%%%-%%%%-%%%%.nc");
    constexpr std::array keys{"delta_avalanche_mass",          "delta_avalanche_snowdepth", "delta_avalanche_mass_sum",
                              "delta_avalanche_snowdepth_sum", "avalanche_release_swe",     "avalanche_deposit_swe",
                              "avalanche_deposit_density"};
    std::vector<std::array<double, keys.size()>> saved(fan->size_local_faces());
    {
        netcdf file;
        file.create(path.string());
        slide.checkpoint(domain, file);
    }
    for (size_t i = 0; i < saved.size(); ++i)
        for (size_t k = 0; k < keys.size(); ++k)
        {
            auto& value = (*fan->face(i))[keys[k]];
            saved[i][k] = value;
            value = 0;
        }
    {
        netcdf file;
        file.open(path.string());
        slide.load_checkpoint(domain, file);
    }
    boost::filesystem::remove(path);
    for (size_t i = 0; i < saved.size(); ++i)
        for (size_t k = 0; k < keys.size(); ++k)
            EXPECT_DOUBLE_EQ((*fan->face(i))[keys[k]], saved[i][k]);

    // Repeat the same snapshot at a much finer fixed event step.
    config_file fixed = config;
    fixed.put("adaptive", false);
    fixed.put("event_step", 0.005);
    snowslide_pde reference(fixed);
    if (trace)
        reference.set_optional_found("crocus_pending_snow");
    reference.global_param = slide.global_param;
    reference.init(domain);
    reference.run(domain);
    for (size_t i = 0; i < saved.size(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], adaptive_deposit[i], 2.0);
        (*f)["swe"_s] = 0;
    }
    slide.run(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
        EXPECT_EQ((*fan->face(i))["delta_avalanche_mass"_s], 0);
    if (trace)
    {
        // A positive SWE with zero depths must be accounted for by the column's pending snow.
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
            if (auto f = fan->face(i); f->cell_global_id == 1)
                (*f)["swe"_s] = 1.;
        EXPECT_THROW(slide.run(domain), module_error);
    }
}
INSTANTIATE_TEST_SUITE_P(Boundary, SnowSlideFan,
                         ::testing::Values(Boundary::closed, Boundary::closed_with_wind, Boundary::outlet,
                                           Boundary::raised_fan, Boundary::water));
} // namespace
