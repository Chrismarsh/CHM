// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "module_base.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <optional>

namespace snow_redistribution
{
inline constexpr double default_deposit_density = 400.;
inline constexpr double wind_density = 300.;
inline constexpr std::array gross_fields{"avalanche_release_swe", "avalanche_deposit_swe", "avalanche_deposit_density"};

inline void declare_inputs(module_base& model)
{
    for (auto key : gross_fields)
        model.optional(key);
    for (auto key : {"drift_mass", "delta_avalanche_mass", "delta_avalanche_snowdepth"})
        model.optional(key);
}

struct Transfer
{
    // Wind is signed (positive deposits snow). Avalanche release and deposit are separate,
    // nonnegative amounts. A face can both release old snow and receive debris in one event.
    double wind{}, release{}, deposit{}; // kg/m² per CHM timestep
    double density = default_deposit_density;
    std::optional<double> legacy_depth; // signed slope-normal metres when only net volumes are available

    double erosion() const { return release + std::max(-wind, 0.); }
    double incoming() const { return deposit + std::max(wind, 0.); }
    // For a column accepting one incoming layer, sum the two slope-normal thicknesses.
    // Dividing total SWE by that sum gives a density that preserves both mass and added depth.
    double incoming_depth(double drift_density = wind_density) const
    {
        return deposit / density + std::max(wind, 0.) / drift_density;
    }
    double incoming_density() const { return incoming() > 0 ? incoming() / incoming_depth() : wind_density; }
};

inline Transfer read(module_base& model, mesh_elem& face)
{
    Transfer t;
    const auto field = [&](const char* name, auto key)
    {
        if (!model.has_optional(name))
            return 0.;
        const double value = (*face)[key];
        return model.is_nan(value) ? 0. : value;
    };
    t.wind = field("drift_mass", "drift_mass"_s);
    // A valid receiving density marks a gross transfer, including a legitimate zero-SWE event.
    // Older checkpoints use a missing density to select the pending legacy volume increment.
    if (model.has_optional("avalanche_deposit_density") && !model.is_nan((*face)["avalanche_deposit_density"_s]))
    {
        if (!model.has_optional("avalanche_release_swe") || !model.has_optional("avalanche_deposit_swe"))
            CHM_THROW_EXCEPTION(module_error, "Avalanche deposit density requires both gross SWE fields");
        t.release = (*face)["avalanche_release_swe"_s];
        t.deposit = (*face)["avalanche_deposit_swe"_s];
        t.density = (*face)["avalanche_deposit_density"_s];
        if (!(std::isfinite(t.release) && t.release >= 0 && std::isfinite(t.deposit) && t.deposit >= 0 &&
              std::isfinite(t.density) && t.density > 0))
            CHM_THROW_EXCEPTION(module_error,
                                "Invalid gross avalanche transfer on face " + std::to_string(face->cell_global_id));
        return t;
    }
    // Legacy snow_slide and pending increments from older PDE checkpoints supply net volumes only.
    if (model.has_optional("delta_avalanche_mass"))
    {
        const double area = face->get_area();
        if (!(area > 0.) || !std::isfinite(area))
            CHM_THROW_EXCEPTION(module_error, "Avalanche net transfer requires a finite positive face area");
        // Legacy mass is a signed water-equivalent volume in m³. Only the net gain or loss
        // survives in that diagnostic, so assign it to the receiver or donor according to its sign.
        const double mass = 1000. * field("delta_avalanche_mass", "delta_avalanche_mass"_s) / area;
        t.release = std::max(-mass, 0.);
        t.deposit = std::max(mass, 0.);
        if (model.has_optional("delta_avalanche_snowdepth"))
        {
            t.legacy_depth = field("delta_avalanche_snowdepth", "delta_avalanche_snowdepth"_s) / area;
            if (*t.legacy_depth > 0.)
            {
                const double inferred = t.deposit / *t.legacy_depth;
                if (inferred >= 50. && inferred <= 917.)
                    t.density = inferred;
            }
        }
    }
    return t;
}
} // namespace snow_redistribution
