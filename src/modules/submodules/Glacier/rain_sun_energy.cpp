//
// Created by Allum, Donovan on 2026-11-27.
//
#include "rain_sun_energy.hpp"
RainSunEnergy::NetRadiation RainSunEnergy::compute(const Inputs& inputs, const Params& params)
{
    auto emissivity = 0.0;
    constexpr auto ZERO_RADIATION = NetRadiation{.sun = units::Watts_per_m2{0.0}, .rain = units::Watts_per_m2{0.0}};
    if (inputs.swe.value > 0.0)
        return ZERO_RADIATION;

    if (inputs.total_firn.value > 0.0)
        emissivity = params.firn_emissivity;
    else if (inputs.total_ice.value > 0.0)
        emissivity = params.ice_emissivity;
    else
        return ZERO_RADIATION; // Total energy for melt from rain and run for a glacier, if there is no glacier, don't melt anything

    const auto outgoing_lw = params.stefan_boltzman_constant * emissivity * std::pow(inputs.air_temperature.value + 273.15, 4.0);

    const auto outgoing_sw = inputs.glacier_albedo * inputs.incoming_shortwave.value;

    const auto Qsun = units::Watts_per_m2{
        (inputs.incoming_longwave.value - outgoing_lw)
            + (inputs.incoming_shortwave.value - outgoing_sw)
    };

    const auto Qrain = units::Watts_per_m2{inputs.rainfall_energy.value};

    return NetRadiation{.sun = Qsun, .rain= Qrain};
}
