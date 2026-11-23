#pragma once

#include "PhysConst.hpp"
#include "units.h"
#include "submodules/base_step.hpp"
#include <concepts>
#include <deque>
#include <optional>

namespace Glacier
{
    enum class DensifyVersion {
        HerronLangway,
        Linear
    };

    struct Params
    {
        const double water_density =       PhysConst::water_reference_density;
        const double heat_capacity_air =   PhysConst::Cp;
        const double latent_heat_vapour =  PhysConst::Lv;
        const double gas_constant_dry =    PhysConst::RgasDry;
        const double gas_constant_vapour = PhysConst::RgasVapour;
        const double molecular_wt_ratio =  PhysConst::M;
        DensifyVersion densify_version =   DensifyVersion::HerronLangway;
        double small_increment =           25.0;
        double big_increment =             50.0;
        double critical_density =          550.0;
        double firn_to_ice_density =       830.0;
        double thermal_factor =            0.95;
        size_t seconds_per_step =          3600;
    };

    namespace Densification
    {
        // Low density
        const double HerronLangway(double depth, double density, double glacier_temperature);
        // Above density
        double HerronLangway(double depth, double density, double glacier_temperature,
            double accumulation_rate, double critical_density = 550.0);

        double Linear(const double density, const double density_increment);
    };


    class Layer
    {
    public:
        struct Height : units::Metres {};
        struct Density : units::DensitySI {};

        explicit Layer(units::Milimetres water_equivalent);
        Layer(Height, Density);

        units::Milimetres water_equivalent() const;
        void densifyLinear(Density small, Density big, Density critical);
        void densifyHerronLangway(
            units::Kelvin,
            double depth,
            double accumulation_rate,
            Density critical_density);
        void remove(units::Milimetres);

        Height height() const;
        Density density() const;
    
    private:
        Height _height;
        Density _density;

        void update_height(const double old);
        
    };

    struct MeltInfo
    {
        units::Milimetres melt;
        units::Milimetres remaining_energy;
    };

    class LayeredFirn
    {
    public: 
        using LayerContainer = std::deque<Layer>;

    private:
        const Params* const p;
        LayerContainer layers;

    public:
        explicit LayeredFirn(const Params*);
        LayeredFirn(const Params*,const std::vector<Layer>&);
        LayeredFirn(const Params*,const LayerContainer&);
        std::optional<units::Milimetres> convert_to_ice();

        void accumulate(const units::Milimetres);

        MeltInfo melt(const units::Milimetres);
        units::Milimetres water_equivalent() const;
        const LayerContainer& get_layers() const;
    };
    
    class Ice
    {
        const Params* const p;
        units::Milimetres _water_equivalent{0.0};
    public:
        explicit Ice(const Params*);
        Ice(const Params*, const units::Milimetres);

        void accumulate(const units::Milimetres);
        MeltInfo melt(const units::Milimetres);
        units::Milimetres water_equivalent() const;
    };

    struct State
    {
        LayeredFirn firn;
        Ice ice;

        State() = delete;
        explicit State(const Params* p);
        State(const Params* p, const Ice& i);
        State(const Params* p, const LayeredFirn& f);
        State(const LayeredFirn& f, const Ice& i);
        units::Milimetres total_water_equiv() const;
        units::Metres total_depth() const;
    };

    namespace Melt
    {
        enum class MeltScenario
        {
            NoMelt,
            FirnMelt,
            FirnAndIceMelt,
            IceMelt,
        };

        units::Milimetres convert_to_mass(units::Watts_per_m2,const Params&);

        MeltScenario get_scenario(const State&, units::Milimetres melt_energy, units::Milimetres swe);

        std::optional<MeltInfo> compute_melt(MeltScenario,State&, units::Milimetres);
    };

    namespace Updates
    {
        void swe_to_firn(const Params&, LayeredFirn&, units::Milimetres& swe);
        void firn_to_ice(const Params&, LayeredFirn&, Ice&);
    };

    template<class T>
    concept GlacierData = requires(T& t)
    {
        { t.get_state() } -> std::same_as<State&>;
        { t.swe() } -> std::same_as<const units::Milimetres>;
        { t.melt_energy() } -> std::same_as<const units::Watts_per_m2>;
	{ t.glacier_temperature() } -> std::same_as<const units::Celsius>;
        { t.update_now() } -> std::same_as<bool>;
				
    	{ t.glacier_water_equivalent(std::declval<const double>()) } -> std::same_as<void>;
        { t.total_depth(std::declval<const double>()) } -> std::same_as<void>;
        { t.firn_melt(std::declval<const double>()) } -> std::same_as<void>;
        { t.ice_melt(std::declval<const double>()) } -> std::same_as<void>;
    };

    template<GlacierData data>
    class Model : public base_step<Model<data>,data>
    {
    public:
        void execute_impl(data& d) const
        {
            auto& s = d.get_state();
            auto SWE = d.swe();
            units::Milimetres melt_energy_mm_per_dt = Melt::convert_to_mass(d.melt_energy(),p);

            using namespace Melt;
            auto scenario = get_scenario(s,melt_energy_mm_per_dt,SWE);

            std::optional<State> state_copy;

            if (scenario == MeltScenario::FirnAndIceMelt)
                state_copy.emplace(s);

            auto info = compute_melt(scenario,s,melt_energy_mm_per_dt);

            switch (scenario) {
                case MeltScenario::NoMelt:
                    d.firn_melt(0.0);
                    d.ice_melt(0.0);
                    break;
                case MeltScenario::FirnMelt:
                    d.firn_melt(info->melt.value);
                    d.ice_melt(0.0);
                    break;
                case MeltScenario::IceMelt:
                    d.ice_melt(info->melt.value);
                    d.firn_melt(0.0);
                    break;
                case MeltScenario::FirnAndIceMelt:
                    d.firn_melt(state_copy->firn.water_equivalent().value);

                    d.ice_melt(state_copy->ice.water_equivalent().value
                        - s.ice.water_equivalent().value);

                    break;
                default:;
                }

            if (d.update_now())
            {
                using namespace Updates;

                swe_to_firn(p,s.firn,SWE);

                firn_to_ice(p,s.firn,s.ice);
            }

            d.glacier_water_equivalent(s.total_water_equiv().value);
            d.total_depth(s.total_depth().value);
        };

        Params& get_params()
        {
            return p;
        };
    private:
        Params p;
    };
};
