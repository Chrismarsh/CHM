#include "Glacier.hpp"
#include "math/Bisection.hpp"

#include <cassert>
#include <format>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace Glacier
{
    constexpr auto MM_PER_M = 1000.0;
    constexpr auto MegaGram_per_KiloGram = 1 / 1000.0;
    namespace Densification
    {
        // TODO This namespace requires some documentation or better function names
        static constexpr auto ice_density = PhysConst::rho_ice;

        static double k_1(const double T)
        {
            // Empirical constants
            constexpr auto a = 11.0 * MegaGram_per_KiloGram;
            constexpr auto b = 10160.0;
            return a * std::exp(-b/(PhysConst::R * T));

        };
        static double Z(const double h, const double rho, const double T)
        {
            auto k = k_1(T); 
            return std::exp(ice_density * k * h) * rho / ( ice_density - rho);
        };
        static double Z(const double h, const double rho, const double T, const double A, const double rho_c)
        {
            constexpr double a = 575.0, b = 21400.0;
            const auto k_2 = a * std::exp(-b/(PhysConst::R * T)) * MegaGram_per_KiloGram;

            const auto critical_depth = 1/(ice_density * k_1(T)) *
                std::log( rho_c * ( ice_density - rho ) / (rho * (ice_density - rho_c)));

            return std::exp(ice_density * k_2 * (h - critical_depth) / std::sqrt(A)) * rho_c / (ice_density - rho_c);
        };
        static double HerronLangwayFormula(const double Z) {
            return ice_density * Z / (1 + Z);
        };
        double HerronLangway(const double depth, const double density, const double glacier_temperature,
                             const double accumulation_rate, const double critical_density)
        {
            if (density >= ice_density) [[unlikely]]
            {
                const std::string err = std::format("Herron and Langway Densification formula cannot handle a density at or above {} kg/m^3. Received {} kg/m^3",ice_density,density);
                throw std::runtime_error(err);
            }

            double z;

            if (density <= critical_density)
                z = Z(depth,density,glacier_temperature);
            else
                z = Z(depth,density,glacier_temperature,accumulation_rate,critical_density);

            return HerronLangwayFormula(z);
        };

        double Linear(const double density, const double density_increment) {
            return density + density_increment;
        };

    }; // Densification namespace

    static constexpr double swe_to_firn(const double h) {
        return 450.0 - 204.7 / h * (1 - std::exp(-h / 0.673));
    };

    Layer::Layer(const units::Milimetres water_equivalent)
    {
        using namespace math;

        auto test_function = [=,WE = water_equivalent](const double h) {
            const auto height = std::max(h,0.6);
            const auto rho = swe_to_firn(height);
            return rho * height * MM_PER_M / PhysConst::water_reference_density - WE.value;
        };
        constexpr double low_guess = 0.6;
        constexpr double high_guess = 8.0;
		constexpr double tolerance = 1e-15;

        const auto result = bisection(test_function,
				low_guess,high_guess,
				tolerance);

        switch (result.root) {
            case Root::Found:
                _height.value = result.value;
                _density.value = swe_to_firn(_height.value);
                break;
            case Root::DidNotConverge:
            {
                const std::string err = std::format("Layer Bisection did not converge, with guess bounds ({},{}) and water equivalent {} mm",low_guess,high_guess,water_equivalent.value);
                throw std::runtime_error(err);
                break;
            }
            case Root::NoRootGuaranteed:
            {
                /*
                 * swe_to_firn is only well defined for snow depths above 0.6 m
                 * Therefore, for WE < rho(0.6) * 0.6, it means that the SWE value is 
                 * unsuited for this equation. Instead, take the minimal density value
                 * and recompute height
                 */
                if ( swe_to_firn(0.6) * 0.6 - water_equivalent.value > 0.0 )
                {
                    _density.value = swe_to_firn(0.6);
                    update_height(water_equivalent.value);
                }
                else
                {
                    const std::string err = std::format("Layer Bisection might never converge, with guess bounds ({},{}) and water equivalent {} mm",low_guess,high_guess,water_equivalent.value);
                    throw std::runtime_error(err);
                }
                break;
            }
        }

    };

    Layer::Layer(const Height h, const Density rho)
    {
        _height = h;
        _density = rho;
    };

    Layer::Height Layer::height() const { return _height;};
    Layer::Density Layer::density() const { return _density;};

    void Layer::densifyLinear(const Density small, const Density big, const Density critical)
    {
        Density increment{0.0};
        const auto WE = water_equivalent();

        if (_density.value <= critical.value)
            increment += small;
        else
            increment += big;

        _density.value = Densification::Linear(_density.value,increment.value);
        update_height(WE.value);
    };

    void Layer::densifyHerronLangway(const units::Kelvin T, double depth,
                const double accumulation_rate, const Density critical_density)
    {
        depth += _height.value;
        const auto WE = water_equivalent();

        if (const auto new_value =
                Densification::HerronLangway(
                    depth,
                    _density.value,
                    T.value,
                    accumulation_rate,
                    critical_density.value);
            new_value > _density.value
            )
        {
            _density.value = new_value;
            update_height(WE.value);
        }
    };

    void Layer::update_height(const double old)
    {
        _height.value = old  * PhysConst::water_reference_density / (_density.value * MM_PER_M);
    };

    void Layer::remove(const units::Milimetres amount)
    {
        auto current = water_equivalent();
        if (amount >= current)
            throw std::invalid_argument("Layer::remove amount must not be in excess of or equal to current");

        // Not the same as update_height, this is a flat height reduction without changing density
        current -= amount;
        _height.value = current.value * PhysConst::water_reference_density /
            ( _density.value * MM_PER_M );
    };

    units::Milimetres Layer::water_equivalent() const
    {
        return units::Milimetres{_height.value * _density.value / PhysConst::water_reference_density * MM_PER_M};
    };

    LayeredFirn::LayeredFirn(const Params* _p) : p(_p) {};

    LayeredFirn::LayeredFirn(const Params* _p,const std::vector<Layer>& L) : p(_p) {
        layers.assign(L.begin(),L.end());
    };

    LayeredFirn::LayeredFirn(const Params* _p, const std::deque<Layer>& L) : p(_p), layers(L) {};

    units::Milimetres LayeredFirn::water_equivalent() const
    {
        if (layers.empty())
            return units::Milimetres{0.0};

        const auto sum = std::accumulate(layers.begin(),layers.end(),0.0,
                [](double sum, const Layer& layer) {
                    return sum + layer.water_equivalent().value;
                    });

        return units::Milimetres{sum};
    };

    void LayeredFirn::accumulate(const units::Milimetres WE)
    {
        const Layer new_layer(WE);
        layers.push_back(new_layer);
    };

    MeltInfo LayeredFirn::melt(units::Milimetres input)
    {
        units::Milimetres melt{0.0};
        while (input.value > 0.0 && !layers.empty())
        {
            Layer& current = layers.back();

            if ( input.value < current.water_equivalent().value )
            {
                current.remove(input);
                melt += input;
                input.value = 0.0;
                if (current.water_equivalent().value < 1e-12)
                        layers.pop_back();
            }
            else
            {
                const auto value = current.water_equivalent();
                melt += value;
                input -= value;
                layers.pop_back();
            };
        };
		
		if (input.value > 0.0 && input.value < 1e-12)
		{
			input.value = 0.0;
			layers.pop_back();
		};

        return MeltInfo {
            .melt = melt,
            .remaining_energy = input
        };

    };

    const LayeredFirn::LayerContainer& LayeredFirn::get_layers() const
    {
        return layers;
    };

	std::optional<units::Milimetres> LayeredFirn::convert_to_ice()
    {
        std::optional<units::Milimetres> result;

        if (layers.empty())
            return result;

        if (layers.front().density().value > p->firn_to_ice_density)
        {
            result.emplace(layers.front().water_equivalent());
            layers.pop_front();
        }
        return result;
    };

    Ice::Ice(const Params* _p) : p(_p) {};

    Ice::Ice(const Params* _p, const units::Milimetres WE) : p(_p), _water_equivalent(WE) {};

    void Ice::accumulate(const units::Milimetres WE)
    {
        _water_equivalent += WE;
    };

    MeltInfo Ice::melt(const units::Milimetres input)
    {
		units::Milimetres local_input = input;
        auto melted = units::Milimetres{0.0};

        if (input > _water_equivalent)
        {
            melted += _water_equivalent;
			_water_equivalent.value = 0.0;
        }
        else
		{
            melted += input;
			_water_equivalent -= input;
		}

		units::Milimetres remaining_energy = local_input;
		remaining_energy -= melted;
        remaining_energy.value = std::max(remaining_energy.value,0.0);

        return MeltInfo{melted,
                remaining_energy};
    };

    units::Milimetres Ice::water_equivalent() const {
        return _water_equivalent;
    }

	namespace Melt
	{
        units::Milimetres convert_to_mass(const units::Watts_per_m2 energy,const Params& p)
        {
            return units::Milimetres{
                energy.value
                * static_cast<double>(p.seconds_per_step)
                * MM_PER_M
                / (PhysConst::Lf * PhysConst::water_reference_density * p.thermal_factor)
            };
        };

		MeltScenario get_scenario(const State& s,
				units::Milimetres melt_energy,const units::Milimetres swe)
		{
			if (swe.value > 0.0 || melt_energy.value == 0.0)
				return MeltScenario::NoMelt;

			if (s.firn.water_equivalent().value > 0.0
					&& s.ice.water_equivalent().value == 0.0)
				return MeltScenario::FirnMelt;

			if (s.firn.water_equivalent().value == 0.0
					&& s.ice.water_equivalent().value > 0.0)
				return MeltScenario::IceMelt;

			if (s.firn.water_equivalent().value > 0.0
					&& s.ice.water_equivalent().value > 0.0)
			{
				if ( melt_energy.value > s.firn.water_equivalent().value)
					return MeltScenario::FirnAndIceMelt;
				else
					return MeltScenario::FirnMelt;
			}

			if (s.total_water_equiv().value == 0.0)
				return MeltScenario::NoMelt;

			std::string err = 
				std::format("Unhandled melt scenario in glacier submodule for SWE of {} mm, firn of {} mm, and ice of {} mm",swe.value,s.firn.water_equivalent().value,s.ice.water_equivalent().value);
			throw std::logic_error(err);
		};

		std::optional<MeltInfo> compute_melt(const MeltScenario scenario,State& s,const units::Milimetres melt_mass_max)
		{
			std::optional<MeltInfo> info;
			switch(scenario)
			{
				case MeltScenario::NoMelt:
					// No melt, so info remains uninitialized
					break;
				case MeltScenario::FirnMelt:
					info.emplace(s.firn.melt(melt_mass_max));
					break;
				case MeltScenario::FirnAndIceMelt: {
					info.emplace(s.firn.melt(melt_mass_max));
					MeltInfo ice_info = s.ice.melt(info->remaining_energy);
					info->melt += ice_info.melt;
					info->remaining_energy += ice_info.remaining_energy;
				}
					break;
				case MeltScenario::IceMelt:
					info.emplace(s.ice.melt(melt_mass_max));
					
			}
			return info;
					
		};


	};

    namespace Updates
    {
        void swe_to_firn(const Params& p, LayeredFirn& firn, units::Milimetres& swe)
        {
            if (swe.value == 0.0)
                return;

            firn.accumulate(swe);

            swe.value = 0.0;  
             
        };

        void firn_to_ice(const Params& p, LayeredFirn& firn, Ice& ice)
        {

            if (const auto new_ice = firn.convert_to_ice())
                ice.accumulate(*new_ice);

        };
    }

	State::State(const Params* p) : firn(p), ice(p) {};

	State::State(const Params* p, const Ice& i) : firn(p), ice(i) {};

	State::State(LayeredFirn f,const Ice& i) : firn(std::move(f)), ice(i) {};

        units::Milimetres State::total_water_equiv() const
        {
		auto result = ice.water_equivalent();
		result += firn.water_equivalent();

		return result;
	};

        units::Metres State::total_depth() const
        {
		using namespace PhysConst;
		units::Metres sum{water_reference_density / rho_ice *
			ice.water_equivalent().value / MM_PER_M};

		auto& layers = firn.get_layers();

		for (auto layer : layers)
		{
			sum += layer.height();
		}

		return sum;
	}

        Model::Model(State  state) : _state(std::move(state)) {}
        Outputs Model::step(const Inputs* const inputs, const Params& params)
        {
            auto SWE = inputs->swe;
            const units::Milimetres melt_energy_mm_per_dt = Melt::convert_to_mass(inputs->melt_energy, params);

            using namespace Melt;
            const auto scenario = get_scenario(_state, melt_energy_mm_per_dt, SWE);

            std::optional<State> state_copy;

            if (scenario == MeltScenario::FirnAndIceMelt)
                state_copy.emplace(_state);

            auto info = compute_melt(scenario, _state, melt_energy_mm_per_dt);
            double firn_melt{};
            double ice_melt{};
            switch (scenario)
            {
            case MeltScenario::NoMelt:
                assert(!info.has_value());
                assert(!state_copy.has_value());
                firn_melt = 0.0;
                ice_melt = 0.0;
                break;
            case MeltScenario::FirnMelt:
                assert(info.has_value());
                assert(!state_copy.has_value());
                firn_melt = info->melt.value;
                ice_melt = info->melt.value;
                break;
            case MeltScenario::IceMelt:
                assert(info.has_value());
                assert(!state_copy.has_value());
                ice_melt = info->melt.value;
                firn_melt = 0.0;
                break;
            case MeltScenario::FirnAndIceMelt:
                assert(info.has_value());
                assert(state_copy.has_value());
                firn_melt = state_copy->firn.water_equivalent().value;
                ice_melt = state_copy->ice.water_equivalent().value - _state.ice.water_equivalent().value;
                break;
            default:;
            }

            if (inputs->update_now())
            {
                using namespace Updates;

                swe_to_firn(params, _state.firn, SWE);

                firn_to_ice(params, _state.firn, _state.ice);
            }

            return Outputs{
                .glacier_water_equivalent = _state.total_water_equiv().value,
                .total_depth = _state.total_depth().value,
                .firn_melt = firn_melt,
                .ice_melt = ice_melt,
            };
        };

    const State& Model::state() const { return _state; }
};
