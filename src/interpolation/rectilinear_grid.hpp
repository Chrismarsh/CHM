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

#include <algorithm>
#include <cmath>
#include <optional>
#include <span>

// Check each coordinate axis once when opening a rectilinear forcing file. An invalid
// axis or a point beyond either endpoint cannot supply an enclosing grid cell.
class rectilinear_axis
{
  public:
    explicit rectilinear_axis(std::span<const double> values) : _values(values)
    {
        if (values.size() < 2)
            return;
        _ascending = values.front() < values.back();
        for (size_t i = 0; i < values.size(); ++i)
        {
            if (!std::isfinite(values[i]) || (i && !before(values[i - 1], values[i])))
                return;
        }
        _valid = true;
    }

    std::optional<size_t> interval(double x) const
    {
        if (!_valid || !std::isfinite(x) || before(x, _values.front()) || before(_values.back(), x))
            return {};
        const auto end =
            std::lower_bound(_values.begin() + 1, _values.end(), x, [&](double a, double b) { return before(a, b); });
        return static_cast<size_t>(end - _values.begin() - 1);
    }

  private:
    bool before(double a, double b) const { return _ascending ? a < b : a > b; }
    std::span<const double> _values;
    bool _ascending = false;
    bool _valid = false;
};
