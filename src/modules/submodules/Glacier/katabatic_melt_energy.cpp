#include "katabatic_melt_energy.hpp"
#include <format>
#include <stdexcept>

namespace katabatic_melt_energy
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

const units::Watts_per_m2 latent_heat(const Params& p, const units::m_per_s coeff,
                                      const units::Pa vapour_pressure_deficit, const units::Kelvin glacier_temperature,
                                      const units::DensitySI air_density)
{
    units::Celsius Temp{glacier_temperature.value - 273.15};
    auto m = units::Watts_per_m2{p.molecular_wt_ratio * air_density.value * PhysConst::Lv(Temp) * coeff.value *
                                 vapour_pressure_deficit.value};

    return m;
};

}; // namespace katabatic_melt_energy
