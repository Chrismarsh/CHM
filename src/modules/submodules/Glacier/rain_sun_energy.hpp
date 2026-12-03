#pragma once

#include "units.h"
#include "PhysConst.hpp"

namespace RainSunEnergy
{
struct Inputs
{
    units::Watts_per_m2 incoming_shortwave;
    units::Watts_per_m2 incoming_longwave;
    units::Milimetres total_firn;
    units::Milimetres total_ice;
    units::Milimetres swe;
    units::Watts_per_m2 rainfall_energy;
    units::Celsius air_temperature;
    double glacier_albedo;
};

struct Params
{
    const double stefan_boltzman_constant = PhysConst::sbc;

    double firn_emissivity{};
    double ice_emissivity{};
};

struct NetRadiation
{
    units::Watts_per_m2 sun;
    units::Watts_per_m2 rain;
};
NetRadiation compute(const Inputs& inputs, const Params& params);
}