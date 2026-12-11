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

/// Locate neighbouring NetCDF grid coordinates on one rectilinear longitude or latitude axis.
class rectilinear_axis
{
  public:
    /// @param values Coordinates in file order. The underlying array must outlive this non-owning view.
    explicit rectilinear_axis(std::span<const double> values) : _values(values)
    {
        if (values.size() < 2)
            return;
        _ascending = values.front() < values.back();
        // Check consecutive file coordinates once so interval() can use binary search for every face.
        for (size_t i = 0; i < values.size(); ++i)
        {
            if (!std::isfinite(values[i]) || (i && !before(values[i - 1], values[i])))
                return;
        }
        _valid = true;
    }

    /// @param x Query coordinate in the same units as the axis.
    /// @return File index i such that values[i] and values[i+1] bracket x, or std::nullopt for an invalid axis,
    /// a non-finite query or a query outside the axis. An exact interior node uses the preceding interval.
    std::optional<size_t> interval(double x) const
    {
        if (!_valid || !std::isfinite(x) || before(x, _values.front()) || before(_values.back(), x))
            return {};
        // end points to the second coordinate of the bracket. Starting at index 1 also handles x at the first node.
        const auto end =
            std::lower_bound(_values.begin() + 1, _values.end(), x, [&](double a, double b) { return before(a, b); });
        return static_cast<size_t>(end - _values.begin() - 1);
    }

  private:
    /// Whether coordinate a precedes b in the original axis order.
    bool before(double a, double b) const { return _ascending ? a < b : a > b; }
    /// Borrowed coordinates from the active file. Their indices map directly to forcing stations.
    std::span<const double> _values;
    /// True for increasing coordinates. A valid decreasing axis uses the reverse comparison.
    bool _ascending = false;
    /// True when there are at least two entries and all coordinates are finite and strictly ordered.
    bool _valid = false;
};
