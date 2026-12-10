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

/// @file
/// Station candidates and required observation fields for meteorological interpolation on a mesh face.
#pragma once

#include "utility/xxh64.hpp"
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <vector>

class station;

/// Station variables a module needs together for one sample at the current timestep.
/// The `_s` literal supplies field names with SAFE_CHECKS enabled and compile-time hashes otherwise.
using forcing_fields = std::initializer_list<decltype(""_s)>;
/// References to forcing stations. Each station's observations are updated in place at every timestep.
using station_list = std::vector<std::shared_ptr<station>>;

/// Station candidates and spline geometry for one mesh face on the current forcing grid.
class forcing_stencil
{
  public:
    /// Full result of the configured nearest-N or radius search, including stations with missing observations.
    station_list nearest;

    /// Install the station lists when the forcing grid is loaded and check their geometry at the face centre.
    /// @param primary Stations returned by the configured search.
    /// @param corners Four enclosing grid stations shared by faces in the same cell, or null if unavailable.
    /// @param x Face-centre x coordinate in the mesh CRS.
    /// @param y Face-centre y coordinate in the mesh CRS.
    void reset(station_list primary, std::shared_ptr<const station_list> corners, double x, double y);

    /// Choose the station list before the module applies any field-specific transformations.
    /// @param x Face-centre x coordinate used in reset().
    /// @param y Face-centre y coordinate used in reset().
    /// @param fields Variables defined on the stations that must each have a usable value for a sample.
    /// @return A reference to the enclosing four when the primary samples cannot give a stable spline and every
    /// corner has the requested values. Otherwise return the full primary list. The module skips missing values
    /// before the spline or its final IDW fallback. The reference is valid until the next reset or destruction.
    /// @throws module_error If a station lookup encounters an undefined field.
    const station_list& select(double x, double y, forcing_fields fields) const;

  private:
    /// Shared enclosing stations with stable geometry at this face. Null when no four-corner retry is available.
    std::shared_ptr<const station_list> _corners;
    /// Stability of the full primary geometry at reset(). Used only with eligible corners and complete primary data.
    bool _nearest_stable = true;
};
