#include "submodules/Glacier/Glacier.hpp"
#include "submodules/Glacier/katabatic_melt_energy.hpp"
#include "submodules/Glacier/melt_routing_glacier.hpp"
#include "submodules/Glacier/rain_sun_energy.hpp"

#include "Atmosphere.h"
#include "PhysConst.hpp"
#include "gtest/gtest.h"

#include <cmath>
#include <stdexcept>

namespace
{
constexpr double kTolerance = 1e-9;

struct GlacierTestInputs : Glacier::Inputs
{
    bool update = false;
    bool update_now() const override { return update; }
};

TEST(GlacierDensification, LinearAddsTheRequestedDensityIncrement)
{
    EXPECT_DOUBLE_EQ(Glacier::Densification::Linear(400.0, 25.0), 425.0);
}

TEST(GlacierDensification, HerronLangwayIncreasesFirnDensityBelowIceDensity)
{
    const auto new_density = Glacier::Densification::HerronLangway(10.0, 500.0, 263.15, 0.3, 550.0);

    EXPECT_GT(new_density, 500.0);
    EXPECT_LT(new_density, PhysConst::rho_ice);
}

TEST(GlacierDensification, HerronLangwayRejectsIceDensityAndAbove)
{
    EXPECT_THROW(Glacier::Densification::HerronLangway(10.0, PhysConst::rho_ice, 263.15, 0.3, 550.0),
                 std::runtime_error);
    EXPECT_THROW(Glacier::Densification::HerronLangway(10.0, PhysConst::rho_ice + 1.0, 263.15, 0.3, 550.0),
                 std::runtime_error);
}

TEST(GlacierLayer, WaterEquivalentConstructionRoundTripsAndRemovalPreservesDensity)
{
    Glacier::Layer layer(units::Milimetres{300.0});
    const auto initial_density = layer.density().value;
    const auto initial_height = layer.height().value;

    EXPECT_NEAR(layer.water_equivalent().value, 300.0, kTolerance);
    layer.remove(units::Milimetres{100.0});

    EXPECT_NEAR(layer.water_equivalent().value, 200.0, kTolerance);
    EXPECT_DOUBLE_EQ(layer.density().value, initial_density);
    EXPECT_NEAR(layer.height().value, initial_height * (2.0 / 3.0), kTolerance);
}

TEST(GlacierLayer, RemovalCannotConsumeTheEntireLayer)
{
    Glacier::Layer layer(Glacier::Layer::Height{1.0}, Glacier::Layer::Density{300.0});

    EXPECT_THROW(layer.remove(layer.water_equivalent()), std::invalid_argument);
}

TEST(GlacierLayer, LinearDensificationPreservesWaterEquivalent)
{
    Glacier::Layer layer(Glacier::Layer::Height{1.0}, Glacier::Layer::Density{300.0});
    const auto water_equivalent = layer.water_equivalent().value;

    layer.densifyLinear(Glacier::Layer::Density{20.0}, Glacier::Layer::Density{40.0},
                        Glacier::Layer::Density{350.0});

    EXPECT_DOUBLE_EQ(layer.density().value, 320.0);
    EXPECT_NEAR(layer.water_equivalent().value, water_equivalent, kTolerance);
    EXPECT_LT(layer.height().value, 1.0);
}

TEST(GlacierLayeredFirn, EmptyFirnHasNoWaterEquivalentAndNoIceConversion)
{
    Glacier::Params params;
    Glacier::LayeredFirn firn(&params);

    EXPECT_DOUBLE_EQ(firn.water_equivalent().value, 0.0);
    EXPECT_FALSE(firn.convert_to_ice().has_value());
}

TEST(GlacierLayeredFirn, MeltConsumesNewestLayerFirstAndReportsExcessEnergy)
{
    Glacier::Params params;
    Glacier::LayeredFirn firn(&params);
    firn.accumulate(units::Milimetres{100.0});
    firn.accumulate(units::Milimetres{200.0});

    const auto result = firn.melt(units::Milimetres{250.0});

    EXPECT_NEAR(result.melt.value, 250.0, kTolerance);
    EXPECT_DOUBLE_EQ(result.remaining_energy.value, 0.0);
    EXPECT_EQ(firn.get_layers().size(), 1u);
    EXPECT_NEAR(firn.water_equivalent().value, 50.0, kTolerance);
}

TEST(GlacierLayeredFirn, MeltReturnsEnergyThatCouldNotBeUsed)
{
    Glacier::Params params;
    Glacier::LayeredFirn firn(&params);
    firn.accumulate(units::Milimetres{100.0});

    const auto result = firn.melt(units::Milimetres{150.0});

    EXPECT_NEAR(result.melt.value, 100.0, kTolerance);
    EXPECT_NEAR(result.remaining_energy.value, 50.0, kTolerance);
    EXPECT_TRUE(firn.get_layers().empty());
}

TEST(GlacierLayeredFirn, OnlyFirnAboveThresholdConvertsToIce)
{
    const Glacier::Params params;
    std::deque<Glacier::Layer> layers;
    layers.emplace_back(Glacier::Layer::Height{1.0}, Glacier::Layer::Density{840.0});
    layers.emplace_back(Glacier::Layer::Height{1.0}, Glacier::Layer::Density{400.0});
    Glacier::LayeredFirn firn(&params, layers);

    const auto converted = firn.convert_to_ice();

    ASSERT_TRUE(converted.has_value());
    EXPECT_NEAR(converted->value, 840.0, kTolerance);
    ASSERT_EQ(firn.get_layers().size(), 1u);
    EXPECT_DOUBLE_EQ(firn.get_layers().front().density().value, 400.0);
}

TEST(GlacierIce, MeltIsLimitedByAvailableIceAndReportsUnusedEnergy)
{
    const Glacier::Params params;
    Glacier::Ice ice(&params, units::Milimetres{80.0});

    const auto result = ice.melt(units::Milimetres{100.0});

    EXPECT_NEAR(result.melt.value, 80.0, kTolerance);
    EXPECT_NEAR(result.remaining_energy.value, 20.0, kTolerance);
    EXPECT_DOUBLE_EQ(ice.water_equivalent().value, 0.0);
}

TEST(GlacierMelt, EnergyConversionScalesWithTimeStepAndThermalFactor)
{
    const Glacier::Params params;
    const auto melt_mass = Glacier::Melt::convert_to_mass(units::Watts_per_m2{100.0}, params);
    const auto expected = 100.0 * static_cast<double>(params.seconds_per_step) * 1000.0 /
                          (PhysConst::Lf * PhysConst::water_reference_density * params.thermal_factor);

    EXPECT_NEAR(melt_mass.value, expected, kTolerance);
}

TEST(GlacierMelt, ScenarioSelectionDistinguishesSnowFirnAndIce)
{
    const Glacier::Params params;
    Glacier::LayeredFirn firn(&params);
    firn.accumulate(units::Milimetres{100.0});
    Glacier::Ice ice(&params, units::Milimetres{200.0});
    Glacier::State state(firn, ice);

    using Glacier::Melt::MeltScenario;
    EXPECT_EQ(Glacier::Melt::get_scenario(state, units::Milimetres{10.0}, units::Milimetres{1.0}),
              MeltScenario::NoMelt);
    EXPECT_EQ(Glacier::Melt::get_scenario(state, units::Milimetres{0.0}, units::Milimetres{0.0}),
              MeltScenario::NoMelt);
    EXPECT_EQ(Glacier::Melt::get_scenario(state, units::Milimetres{50.0}, units::Milimetres{0.0}),
              MeltScenario::FirnMelt);
    EXPECT_EQ(Glacier::Melt::get_scenario(state, units::Milimetres{150.0}, units::Milimetres{0.0}),
              MeltScenario::FirnAndIceMelt);
}

TEST(GlacierUpdates, SnowWaterEquivalentBecomesFirnOnlyWhenRequested)
{
    const Glacier::Params params;
    Glacier::LayeredFirn firn(&params);
    units::Milimetres swe{125.0};

    Glacier::Updates::swe_to_firn(params, firn, swe);

    EXPECT_DOUBLE_EQ(swe.value, 0.0);
    EXPECT_NEAR(firn.water_equivalent().value, 125.0, kTolerance);
}

TEST(GlacierUpdates, FirnAboveTheIceThresholdIsTransferredToIce)
{
    const Glacier::Params params;
    std::deque<Glacier::Layer> layers;
    layers.emplace_back(Glacier::Layer::Height{1.0}, Glacier::Layer::Density{840.0});
    Glacier::LayeredFirn firn(&params, layers);
    Glacier::Ice ice(&params);

    Glacier::Updates::firn_to_ice(params, firn, ice);

    EXPECT_NEAR(ice.water_equivalent().value, 840.0, kTolerance);
    EXPECT_TRUE(firn.get_layers().empty());
}

TEST(GlacierModel, StepAddsSnowToFirnOnAnUpdateWithoutReportingMelt)
{
    Glacier::Params params;
    Glacier::State initial_state(&params);
    Glacier::Model model(initial_state);
    GlacierTestInputs inputs;
    inputs.swe = units::Milimetres{100.0};
    inputs.update = true;

    const auto outputs = model.step(&inputs, params);

    EXPECT_DOUBLE_EQ(outputs.firn_melt, 0.0);
    EXPECT_DOUBLE_EQ(outputs.ice_melt, 0.0);
    EXPECT_NEAR(outputs.glacier_water_equivalent, 100.0, kTolerance);
    EXPECT_NEAR(model.state().total_water_equiv().value, 100.0, kTolerance);
}

TEST(GlacierRoutingLinearReservoir, StableReservoirRespondsToAnImpulse)
{
    constexpr double k = 10.0;
    constexpr double dt = 4.0;
    GlacierRouting::LinearReservoir reservoir(k, dt);

    const auto first = reservoir.step(1.0);
    const auto second = reservoir.step(0.0);

    EXPECT_NEAR(first, dt / (2.0 * k + dt), kTolerance);
    EXPECT_NEAR(second, dt / (2.0 * k + dt) + (2.0 * k - dt) / (2.0 * k + dt) * first, kTolerance);
}

TEST(GlacierRoutingLinearReservoir, RejectsUnstablePositiveTimeConstants)
{
    EXPECT_THROW(GlacierRouting::LinearReservoir(1.0, 2.0), std::runtime_error);
    EXPECT_NO_THROW(GlacierRouting::LinearReservoir(0.0, 2.0));
}

TEST(GlacierRoutingModel, SingleReservoirRoutesEachMeltComponentAndSumsThem)
{
    GlacierRouting::Params params;
    params.chain_length = 1;
    params.k = 10.0;
    params.seconds_per_step = 4;
    GlacierRouting::Model model(&params);
    constexpr GlacierRouting::Inputs inputs{.snowmelt = units::Milimetres{1.0},
                                        .firnmelt = units::Milimetres{2.0},
                                        .icemelt = units::Milimetres{3.0}};

    const auto outputs = model.execute_impl(inputs);

    EXPECT_NEAR(outputs.snowmelt_delayed.value, 4.0 / 24.0, kTolerance);
    EXPECT_NEAR(outputs.firnmelt_delayed.value, 8.0 / 24.0, kTolerance);
    EXPECT_NEAR(outputs.icemelt_delayed.value, 12.0 / 24.0, kTolerance);
    EXPECT_NEAR(outputs.total_delayed.value, 1.0, kTolerance);
}

TEST(RainSunEnergy, SnowCoverSuppressesGlacierRadiationAndRainEnergy)
{
    const RainSunEnergy::Inputs inputs{.incoming_shortwave = units::Watts_per_m2{200.0},
                                       .incoming_longwave = units::Watts_per_m2{300.0},
                                       .total_firn = units::Milimetres{100.0},
                                       .total_ice = units::Milimetres{200.0},
                                       .swe = units::Milimetres{1.0},
                                       .rainfall_energy = units::Watts_per_m2{50.0},
                                       .air_temperature = units::Celsius{0.0},
                                       .glacier_albedo = 0.3};
    const RainSunEnergy::Params params{.firn_emissivity = 0.9, .ice_emissivity = 0.95};

    const auto result = RainSunEnergy::compute(inputs, params);

    EXPECT_DOUBLE_EQ(result.sun.value, 0.0);
    EXPECT_DOUBLE_EQ(result.rain.value, 0.0);
}

TEST(RainSunEnergy, BareFirnUsesFirnEmissivityAndIncludesRainEnergy)
{
    const RainSunEnergy::Inputs inputs{.incoming_shortwave = units::Watts_per_m2{200.0},
                                       .incoming_longwave = units::Watts_per_m2{300.0},
                                       .total_firn = units::Milimetres{100.0},
                                       .total_ice = units::Milimetres{0.0},
                                       .swe = units::Milimetres{0.0},
                                       .rainfall_energy = units::Watts_per_m2{50.0},
                                       .air_temperature = units::Celsius{0.0},
                                       .glacier_albedo = 0.25};
    const RainSunEnergy::Params params{.firn_emissivity = 0.9, .ice_emissivity = 0.5};

    const auto result = RainSunEnergy::compute(inputs, params);
    const auto expected_sun = 300.0 - PhysConst::sbc * 0.9 * std::pow(273.15, 4.0) +
                              200.0 * (1.0 - 0.25);

    EXPECT_NEAR(result.sun.value, expected_sun, kTolerance);
    EXPECT_DOUBLE_EQ(result.rain.value, 50.0);
}

TEST(RainSunEnergy, NoGlacierReturnsNoEnergy)
{
    const RainSunEnergy::Inputs inputs{.incoming_shortwave = units::Watts_per_m2{200.0},
                                       .incoming_longwave = units::Watts_per_m2{300.0},
                                       .total_firn = units::Milimetres{0.0},
                                       .total_ice = units::Milimetres{0.0},
                                       .swe = units::Milimetres{0.0},
                                       .rainfall_energy = units::Watts_per_m2{50.0},
                                       .air_temperature = units::Celsius{0.0},
                                       .glacier_albedo = 0.25};
    const RainSunEnergy::Params params{.firn_emissivity = 0.9, .ice_emissivity = 0.95};

    const auto result = RainSunEnergy::compute(inputs, params);

    EXPECT_DOUBLE_EQ(result.sun.value, 0.0);
    EXPECT_DOUBLE_EQ(result.rain.value, 0.0);
}

TEST(RainSunEnergy, BareIceUsesIceEmissivity)
{
    auto inputs = RainSunEnergy::Inputs{.incoming_shortwave = units::Watts_per_m2{0.0},
                                        .incoming_longwave = units::Watts_per_m2{300.0},
                                        .total_firn = units::Milimetres{0.0},
                                        .total_ice = units::Milimetres{1.0},
                                        .swe = units::Milimetres{0.0},
                                        .rainfall_energy = units::Watts_per_m2{0.0},
                                        .air_temperature = units::Celsius{0.0},
                                        .glacier_albedo = 0.0};
    const RainSunEnergy::Params params{.firn_emissivity = 0.9, .ice_emissivity = 0.5};

    const auto result = RainSunEnergy::compute(inputs, params);

    EXPECT_NEAR(result.sun.value, 300.0 - PhysConst::sbc * 0.5 * std::pow(273.15, 4.0), kTolerance);
}

TEST(KatabaticMeltEnergy, BulkCoefficientRejectsSingularAtmosphericInputs)
{
    KatabaticMeltEnergy::Params params;

    EXPECT_THROW(KatabaticMeltEnergy::bulk_coefficient(params, units::TempDiff{1.0},
                                                        units::LapseRateSI{0.0}, units::Kelvin{273.15}),
                 std::runtime_error);
    EXPECT_THROW(KatabaticMeltEnergy::bulk_coefficient(params, units::TempDiff{1.0},
                                                        units::LapseRateSI{0.0065}, units::Kelvin{0.0}),
                 std::runtime_error);
}

TEST(KatabaticMeltEnergy, FreeFunctionsAndExecuteProducePositiveTurbulentHeatFluxes)
{
    KatabaticMeltEnergy::Params params;
    const units::TempDiff deficit{2.0};
    constexpr units::LapseRateSI lapse_rate{0.0065};
    const units::Kelvin glacier_temperature{273.15};
    constexpr units::DensitySI density{1.2};
    const auto coefficient = KatabaticMeltEnergy::bulk_coefficient(params, deficit, lapse_rate, glacier_temperature);

    EXPECT_NEAR(coefficient.value,
                params.k * params.k2 * params.k2 * deficit.value *
                    std::sqrt(params.g / (glacier_temperature.value * lapse_rate.value * params.prandtl)),
                kTolerance);
    EXPECT_GT(KatabaticMeltEnergy::sensible_heat(params, coefficient, deficit, density).value, 0.0);
    EXPECT_GT(KatabaticMeltEnergy::latent_heat(params, coefficient, units::Pa{100.0}, glacier_temperature, density).value,
              0.0);

    const KatabaticMeltEnergy::Inputs inputs{.glacier_temperature = glacier_temperature,
                                             .air_temperature = units::Kelvin{275.15},
                                             .air_pressure = units::Pa{90000.0},
                                             .vapour_pressure = units::Pa{500.0},
                                             .vapour_pressure_surface = units::Pa{400.0},
                                             .lapse_rate = lapse_rate};
    const auto outputs = KatabaticMeltEnergy::execute(inputs, params);

    EXPECT_TRUE(std::isfinite(outputs.sensible_heat));
    EXPECT_TRUE(std::isfinite(outputs.latent_heat));
    EXPECT_GT(outputs.sensible_heat, 0.0);
    EXPECT_GT(outputs.latent_heat, 0.0);
}
} // namespace
