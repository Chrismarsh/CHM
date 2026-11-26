#pragma once

#include "PhysConst.hpp"
#include "units.h"

namespace GlacierRouting
{
struct Params
{
    size_t chain_length = 10u;
    double k = 4e3;
    size_t seconds_per_step = 3600u;
};

class LinearReservoir
{
    static double get_c0(double k, size_t dt);
    static double get_c1(double k, size_t dt);
    const double c0;
    const double c1;

    double last_input;
    double last_output;

  public:
    LinearReservoir(double k, double dt);

    double step(double input);
};

class GlacierReservoir
{
    const Params* const p;
    std::vector<LinearReservoir> reservoir_chain;
    std::vector<double> old_outputs;

  public:
    explicit GlacierReservoir(const Params* _p);

    double step(const double input);
};

struct State
{
    explicit State(const Params* p);
    // Delete copy constructors
    State(const State&) = delete;
    State& operator=(const State&) = delete;
    GlacierReservoir snow_route;
    GlacierReservoir firn_route;
    GlacierReservoir ice_route;
};

struct Inputs
{
    units::Milimetres snowmelt;
    units::Milimetres firnmelt;
    units::Milimetres icemelt;
};

struct Outputs
{
    units::Milimetres snowmelt_delayed;
    units::Milimetres firnmelt_delayed;
    units::Milimetres icemelt_delayed;
    units::Milimetres total_delayed;
};

class Model
{
    State _state;

  public:
    explicit Model(const Params* params) : _state(State(params)) {}
    Outputs execute_impl(const Inputs& inputs)
    {
        auto snowmelt = inputs.snowmelt;
        auto firnmelt = inputs.firnmelt;
        auto icemelt = inputs.icemelt;

        const auto snow = _state.snow_route.step(snowmelt.value);
        const auto firn = _state.firn_route.step(firnmelt.value);
        const auto ice = _state.ice_route.step(icemelt.value);

        return Outputs{
            .snowmelt_delayed = {snow},
            .firnmelt_delayed = {firn},
            .icemelt_delayed = {ice},
            .total_delayed = {snow + firn + ice},
        };
    };
};
} // namespace GlacierRouting
