#include "katabatic_routing_glacier.hpp"
#include "Atmosphere.h"
// data and view constructors
REGISTER_MODULE_CPP(katabatic_routing_glacier);

katabatic_routing_glacier::katabatic_routing_glacier(config_file cfg)
    : module_base("katabatic_routing_glacier", parallel::data, cfg)
{
    depends("Pa");
    depends("t");
    depends("rh");
    // vapour pressure surface??
    depends("t_lapse_rate");
    depends("snowmelt_int");
    depends("swe");
    depends("iswr_subcanopy");
    depends("ilwr_subcanopy");

    // All submodule outputs
    provides("glacier_water_equivalent");
    provides("total_depth");
    provides("firnmelt");
    provides("icemelt");
    provides("latent_heat");
    provides("sensible_heat");
    provides("snowmelt_delayed");
    provides("firnmelt_delayed");
    provides("icemelt_delayed");
    provides("total_delayed");
};
katabatic_routing_glacier::~katabatic_routing_glacier() {};

void katabatic_routing_glacier::init(mesh& domain)
{

    {
        using namespace Glacier;

        if (const auto densify_version = cfg.get<std::string>("densify_version", "Linear"); densify_version == "Linear")
            params.glacier.densify_version = DensifyVersion::Linear;
        else if (densify_version == "HerronLangway")
            params.glacier.densify_version = DensifyVersion::HerronLangway;
        else
        {
            params.glacier.densify_version = DensifyVersion::HerronLangway;
            SPDLOG_DEBUG("Unknown densify version specified. Using HerronLangway as the default");
        }

        switch (params.glacier.densify_version)
        {
        case DensifyVersion::Linear:
            params.glacier.small_increment = cfg.get<double>("small_increment", 25.0);
            params.glacier.big_increment = cfg.get<double>("big_increment", 50.0);
            break;
        case DensifyVersion::HerronLangway:
            params.glacier.critical_density = cfg.get<double>("critical_density", 550.0);
            params.glacier.firn_to_ice_density = cfg.get<double>("firn_to_ice_density", 830.0);
            break;
        };

        params.glacier.thermal_factor = cfg.get<double>("thermal_factor", 0.95);
        params.glacier.seconds_per_step = global_param->dt();
    }
    {
        params.katabatic.prandtl = cfg.get<double>("Pr", 5.0);
        params.katabatic.k = cfg.get<double>("k", 4e-4);
        params.katabatic.k2 = cfg.get<double>("k2", 1.0);
        params.katabatic.seconds_per_step = global_param->dt();
    }
    {
        params.routing.chain_length = cfg.get<size_t>("routing_lag", 10u);
        params.routing.seconds_per_step = global_param->dt();
    }

    for (size_t i = 0; i < domain->size_local_faces(); ++i)
    {
        auto face = domain->face(i);
        const auto initial_glacier_state = build_initial_glacier_state(face);
        face->make_module_data<data>(ID, initial_glacier_state, &params.routing);
    };
}
katabatic_routing_glacier::data::data(const Glacier::State& initial_glacier_state,
                                      const GlacierRouting::Params* routing_params)
    : routing(routing_params), glacier(initial_glacier_state) {}

RainSunEnergy::NetRadiation katabatic_routing_glacier::rain_sun_energy(const mesh_elem& face, const data& d) const
{
    using namespace RainSunEnergy;

    const auto& glacier_state = d.glacier.state();

    const auto inputs = Inputs{
        .incoming_shortwave = units::Watts_per_m2{(*face)["iswr_subcanopy"_s]},
        .incoming_longwave = units::Watts_per_m2{(*face)["ilwr_subcanopy"_s]},
        .total_firn = glacier_state.firn.water_equivalent(),
        .total_ice = glacier_state.ice.water_equivalent(),
        .swe = units::Milimetres{(*face)["swe"_s]},
        .rainfall_energy = units::Watts_per_m2{(*face)["Q_rain"_s]},
        .air_temperature = units::Celsius{(*face)["t"_s]},
        .glacier_albedo = (*face)["glacier_albedo"_s], // double
    };

    return compute(inputs,params.rain_sun);
}

katabatic_routing_glacier::GlacierInputs::GlacierInputs(global& global_param)
    : _update(global_param.day() == 310) {}

bool katabatic_routing_glacier::GlacierInputs::update_now() const { return _update; }
Glacier::State katabatic_routing_glacier::build_initial_glacier_state(const mesh_elem& face)
{
    const auto initial_firn = face->parameter("initial_glacier_firn"_s);
    std::vector<Glacier::Layer> firn;
    firn.emplace_back(units::Milimetres{initial_firn});

    const auto layed_firn = Glacier::LayeredFirn(
        &params.glacier,
        firn
        );

    const auto layered_firn = Glacier::LayeredFirn(&params.glacier);

    const auto initial_ice = face->parameter("initial_glacier_ice"_s);
    const auto ice = Glacier::Ice(&params.glacier, units::Milimetres{initial_ice});

    return Glacier::State(layered_firn, ice);
};

void katabatic_routing_glacier::do_routing(mesh_elem& face, katabatic_routing_glacier::data& d)
{
    const GlacierRouting::Inputs routing_inputs{.snowmelt = units::Milimetres{(*face)["snowmelt_int"_s]},
                                                .firnmelt = units::Milimetres{(*face)["firnmelt"_s]},
                                                .icemelt = units::Milimetres{(*face)["icemelt"_s]}};

    const auto routing_outputs = d.routing.execute_impl(routing_inputs);

    // TODO this has to be used by someone (another module)
    // Each *_delayed variable is the amount output NOW and should be used
    (*face)["snowmelt_delayed"_s] = routing_outputs.snowmelt_delayed.value;
    (*face)["icemelt_delayed"_s] = routing_outputs.icemelt_delayed.value;
    (*face)["firnmelt_delayed"_s] = routing_outputs.firnmelt_delayed.value;
    (*face)["total_delayed"_s] = routing_outputs.total_delayed.value;
}
void katabatic_routing_glacier::do_glacier(mesh_elem& face, data& d) const
{
    const std::unique_ptr<Glacier::Inputs> glacier_inputs = std::make_unique<GlacierInputs>(GlacierInputs(*global_param));
    glacier_inputs->melt_energy = units::Watts_per_m2{d.net_radiation_per_day};
    const auto glacier_outputs = d.glacier.step(glacier_inputs.get(), params.glacier);

    (*face)["glacier_water_equivalent"_s] = glacier_outputs.glacier_water_equivalent;
    (*face)["firnmelt"_s] = glacier_outputs.firn_melt;
    (*face)["icemelt"_s] = glacier_outputs.ice_melt;
    (*face)["total_depth"_s] = glacier_outputs.total_depth;
}
KatabaticMeltEnergy::Outputs katabatic_routing_glacier::do_katabatic_melt_energy(mesh_elem& face)
{
    const double rh = (*face)["rh"_s];
    const double t = (*face)["t"_s];
    const double air_pressure = (*face)["air_pressure"_s];
    const double lapse_rate = (*face)["t_lapse_rate"_s];

    const KatabaticMeltEnergy::Inputs inputs{
        .glacier_temperature = units::Kelvin{273.15}, // Assumed equal to freezing temperature
        .air_temperature = units::Kelvin{t},
        .air_pressure = units::Pa{air_pressure},
        .vapour_pressure = units::Pa{rh * Atmosphere::saturatedVapourPressure(t)},
        .vapour_pressure_surface = units::Pa{6112.0},
        .lapse_rate = units::Degree_per_metre{lapse_rate},
    };

    if (inputs.air_temperature.value < 0.0)
    {
        CHM_THROW_EXCEPTION(module_error, "Air temperature is negative when its units are Kelvin!");
    }

    const auto outputs = KatabaticMeltEnergy::execute(inputs, params.katabatic);

    (*face)["latent_heat"_s] = outputs.latent_heat;
    (*face)["sensible_heat"_s] = outputs.sensible_heat;
    return outputs;
}
void katabatic_routing_glacier::run(mesh_elem& face)
{
    auto& d = face->get_module_data<data>(ID);

    const KatabaticMeltEnergy::Outputs outputs = do_katabatic_melt_energy(face);

    const auto net_rad = rain_sun_energy(face,d);

    d.net_radiation_per_day += net_rad.rain.value
        + net_rad.sun.value
        + outputs.latent_heat
        + outputs.sensible_heat;

    // only run once per day
    if (is_new_day())
    {
        if (global_param)
        {
            do_glacier(face, d);
        }
        else
            CHM_THROW_EXCEPTION(module_error,"global_param was empty?!");

        d.net_radiation_per_day = 0.0;
    }

    // run every step
    do_routing(face, d);
};

bool katabatic_routing_glacier::is_new_day() const
{
    // TODO This has hard coded elements, Chris suggested something different here: https://godbolt.org/z/3c51T1avT
    if (
        const int td = global_param->posix_time().time_of_day().total_seconds();
        td >= 0 && td < global_param->dt()
        )
    {
        return true;
    }

    return false;
};