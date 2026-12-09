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

#pragma once

#include "utility/xxh64.hpp"
#include <cstddef>
#include <initializer_list>
#include <memory>
#include <vector>

class station;
// The station literal selects names or compile-time hashes according to SAFE_CHECKS.
using forcing_fields = std::initializer_list<decltype(""_s)>;
using station_list = std::vector<std::shared_ptr<station>>;

// The four forcing points can be shared by all mesh faces in one forcing grid cell.
// Each face tests the spline at its own coordinates.
class forcing_stencil
{
  public:
    station_list nearest;
    void reset(station_list primary, std::shared_ptr<const station_list> corners, double x, double y);
    const station_list& select(double x, double y, forcing_fields fields) const;

  private:
    std::shared_ptr<const station_list> _corners;
    bool _nearest_stable = true;
};
