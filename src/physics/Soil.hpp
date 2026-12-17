/* * Canadian Hydrological Model - The Canadian Hydrological Model (CHM) is a novel
 * modular unstructured mesh based approach for hydrological modelling
 * Copyright (C) 2018 Christopher Marsh
 *
 * This file is part of Canadian Hydrological Model.
 *
 * Canadian Hydrological Model is free software: you can redistribute it and/or
 * modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * Canadian Hydrological Model is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with Canadian Hydrological Model.  If not, see
 * <http://www.gnu.org/licenses/>.
 */
#pragma once

#include <string>

/**
 * @brief Supported soil types in the Parameters namespace.
 *
 * The following soil type identifiers are accepted:
 *
 * - `sand`         - Sand
 * - `loam`         - Loam
 * - `clay`         - Clay
 * - `loamsand`     - Loamy sand
 * - `sandloam`     - Sandy loam
 * - `siltloam`     - Silty loam
 * - `sandclayloam` - Sandy clay loam
 * - `siltclayloam` - Silty clay loam
 * - `clayloam`     - Clay loam
 * - `sandclay`     - Sandy clay
 * - `siltclay`     - Silty clay
 */
namespace Soil::Parameters
{
double porosity(const std::string& soil_type);

double pore_size_index(const std::string& soil_type);

double wilt_point(const std::string& soil_type);

double air_entry_tension(const std::string& soil_type);
} // namespace Soil::Parameters