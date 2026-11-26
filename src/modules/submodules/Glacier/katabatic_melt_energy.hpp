#pragma once

#include "Atmosphere.h"
#include "PhysConst.hpp"
#include "units.h"
#include <concepts>

namespace katabatic_melt_energy
{
struct Params
{
    const double heat_capacity_air = PhysConst::Cp;
    const double molecular_wt_ratio = PhysConst::M;
    const double g = PhysConst::g;

    double prandtl = 5.0;
    double k = 4e-4;
    double k2 = 1.0;
    size_t seconds_per_step = 3600.0;
};

units::m_per_s bulk_coefficient(const Params&, units::TempDiff deficit, units::LapseRateSI gamma,
                                units::Kelvin glacier_temperature);

units::Watts_per_m2 sensible_heat(const Params&, units::m_per_s coeff, units::TempDiff deficit,
                                  units::DensitySI air_density);

units::Watts_per_m2 latent_heat(const Params&, units::m_per_s coeff, units::Pa vapour_pressure_deficit,
                                units::Kelvin glacier_temperature, units::DensitySI air_density);

struct Inputs
{
    units::Kelvin glacier_temperature;
    units::Kelvin air_temperature;
    units::Pa air_pressure;
    units::Pa vapour_pressure;
    units::Pa vapour_pressure_surface;
    units::LapseRateSI lapse_rate;
};

struct Outputs
{
    double latent_heat;
    double sensible_heat;
};

Outputs execute(const Inputs& inputs, const Params& params);

}; // namespace katabatic_melt_energy
