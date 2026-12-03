#pragma once

#include "PhysConst.hpp"
#include "units.h"

#include <deque>
#include <optional>

namespace Glacier
{
    /// The methods for the densification of firn
    enum class DensifyVersion {
        HerronLangway,
        Linear
    };

    /// Input parameters for the Glacier model. Default values are sepecified in the type declaration
    /// but can be overwritten by the user.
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

    /// Densification method entrypoints
    namespace Densification
    {
        // Low density
        double HerronLangway(double depth, double density, double glacier_temperature);
        // Above density threshold
        double HerronLangway(double depth, double density, double glacier_temperature,
            double accumulation_rate, double critical_density = 550.0);

        double Linear(double density, double density_increment);
    };

    /// Single layer of firn
    class Layer
    {
    public:
        struct Height : units::Metres {};
        struct Density : units::DensitySI {};

        explicit Layer(units::Milimetres water_equivalent);
        Layer(Height, Density);

        [[nodiscard]] units::Milimetres water_equivalent() const;
        void densifyLinear(Density small, Density big, Density critical);
        void densifyHerronLangway(
            units::Kelvin,
            double depth,
            double accumulation_rate,
            Density critical_density);
        void remove(units::Milimetres);

        [[nodiscard]] Height height() const;
        [[nodiscard]] Density density() const;
    
    private:
        /// Layer height
        Height _height{};
        /// Layer density
        Density _density{};

        void update_height(double old);
        
    };

    /// Output of melt calculation
    struct MeltInfo
    {
        units::Milimetres melt;
        units::Milimetres remaining_energy;
    };

    /// Organizer and storage for all the layers of Firn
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

        void accumulate(units::Milimetres);

        MeltInfo melt(units::Milimetres);
        [[nodiscard]] units::Milimetres water_equivalent() const;
        [[nodiscard]] const LayerContainer& get_layers() const;
    };

    /// Ice is modelled as single-layer, bulk quantity
    class Ice
    {
        const Params* const p;
        units::Milimetres _water_equivalent{0.0};
    public:
        explicit Ice(const Params*);
        Ice(const Params*, units::Milimetres);

        void accumulate(units::Milimetres);
        MeltInfo melt(units::Milimetres);
        [[nodiscard]] units::Milimetres water_equivalent() const;
    };

    /// State of the Glacier model in terms of firn and ice
    struct State
    {
        LayeredFirn firn;
        Ice ice;

        State() = delete;
        explicit State(const Params* p);
        State(const Params* p, const Ice& i);
        // State(const Params* p, const LayeredFirn& f); Not implemented
        State(LayeredFirn  f, const Ice& i);
        [[nodiscard]] units::Milimetres total_water_equiv() const;
        [[nodiscard]] units::Metres total_depth() const;
    };

    namespace Melt
    {
        /// Scenario classification for clearer code intent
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

    struct Inputs
    {
        virtual ~Inputs() = default;
        units::Milimetres swe{0.0};
        units::Watts_per_m2 melt_energy{0.0};
        units::Celsius glacier_temperature{0.0};

        /// Allow user to define the time-of-year to update
        [[nodiscard]] virtual bool update_now() const = 0;
    };

    struct Outputs
    {
        double glacier_water_equivalent{0.0};
        double total_depth{0.0};
        double firn_melt{0.0};
        double ice_melt{0.0};
    };

    class Model
    {
    public:
        explicit Model(State  state);

        Outputs step(const Inputs* inputs, const Params& params);

        [[nodiscard]] const State& state() const;

      private:
        State _state;
    };
    };
