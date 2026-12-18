#include "katabatic_melt_energy.hpp"

#include "PhysFunc.hpp"
#include "Atmosphere.h"

#include <format>
#include <stdexcept>

namespace KatabaticMeltEnergy
{
units::m_per_s bulk_coefficient(const Params& p, const units::TempDiff deficit, const units::LapseRateSI gamma,
                                const units::Kelvin glacier_temperature)
{
    if (gamma == units::LapseRateSI{0.0} || p.prandtl == 0.0 || glacier_temperature == units::Kelvin{0.0})
    {
        std::string err = std::format(
            "Divide by zero in katabatic_melt_energy::bulk_coefficient for gamma = {} K/m, Pr = {}, T = {} K",
            gamma.value, p.prandtl, glacier_temperature.value);
        throw std::runtime_error(err);
    }
    const auto result = units::m_per_s{p.k * std::pow(p.k2, 2.0) * deficit.value *
                                       std::sqrt(p.g / (glacier_temperature.value * gamma.value * p.prandtl))};
    return result;
};

units::Watts_per_m2 sensible_heat(const Params& p, const units::m_per_s coeff, const units::TempDiff deficit,
                                  const units::DensitySI air_density)
{
    auto m = units::Watts_per_m2{air_density.value * p.heat_capacity_air

                                 * coeff.value * deficit.value};

    return m;
};

units::Watts_per_m2 latent_heat(const Params& p, const units::m_per_s coeff, const units::Pa vapour_pressure_deficit,
                                const units::Kelvin glacier_temperature, const units::DensitySI air_density)
{
    const units::Celsius Temp{glacier_temperature.value - 273.15};
    const auto m = units::Watts_per_m2{p.molecular_wt_ratio * air_density.value * PhysFunc::Lv(Temp.value) *
                                       coeff.value * vapour_pressure_deficit.value};

    return m;
};

Outputs execute(const Inputs& inputs, const Params& params)
{
    const auto air_pressure = inputs.air_pressure;
    const auto vapour_pressure = inputs.vapour_pressure;
    const auto glacier_temperature = inputs.glacier_temperature;
    const auto air_temperature = inputs.air_temperature;
    const auto lapse_rate = inputs.lapse_rate;

    const auto rho_air =
        units::DensitySI{Atmosphere::air_density(air_pressure.value, glacier_temperature.value, vapour_pressure.value)};

    const units::TempDiff T_deficit{air_temperature.value - glacier_temperature.value};

    const auto K = bulk_coefficient(params, T_deficit, lapse_rate, glacier_temperature);

    const auto Q_sensible = sensible_heat(params, K, T_deficit, rho_air);

    const units::Pa vapour_pressure_deficit{vapour_pressure.value - inputs.vapour_pressure_surface.value};

    const auto Q_latent = latent_heat(params, K, vapour_pressure_deficit, glacier_temperature, rho_air);

    return Outputs{
        .latent_heat = Q_latent.value,
        .sensible_heat = Q_sensible.value,
    };
};
}; // namespace katabatic_melt_energy
