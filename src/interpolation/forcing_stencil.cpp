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

#include "forcing_stencil.hpp"
#include "TPSpline.hpp"
#include "station.hpp"
#include <algorithm>

namespace
{
bool available(station& s, forcing_fields fields)
{
    return std::all_of(fields.begin(), fields.end(), [&](auto field) { return !station::is_missing(s[field]); });
}

bool stable(const station_list& stations, double x, double y, forcing_fields fields = {})
{
    std::vector<thin_plate_spline::sample> points;
    points.reserve(stations.size());
    for (const auto& s : stations)
    {
        if (available(*s, fields))
            points.emplace_back(s->x(), s->y(), 0.);
    }
    return thin_plate_spline{}.try_interpolate(points, {x, y, 0.}).has_value();
}
} // namespace

void forcing_stencil::reset(station_list primary, std::shared_ptr<const station_list> corners, double x, double y)
{
    nearest = std::move(primary);
    _corners.reset();
    if (corners && corners->size() == 4 && stable(*corners, x, y))
    {
        _corners = std::move(corners);
        _nearest_stable = stable(nearest, x, y);
    }
}

const station_list& forcing_stencil::select(double x, double y, forcing_fields fields) const
{
    if (!_corners)
        return nearest;

    // Modules drop stations missing any input to the field (e.g. either wind component).
    // Only a changing mask needs a fresh spline geometry test.
    const auto usable = [&](const auto& s) { return available(*s, fields); };
    const bool complete = std::all_of(nearest.begin(), nearest.end(), usable);
    if (complete ? _nearest_stable : stable(nearest, x, y, fields))
        return nearest;
    if (std::all_of(_corners->begin(), _corners->end(), usable))
        return *_corners;
    return nearest;
}
