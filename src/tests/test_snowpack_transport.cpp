// SPDX-License-Identifier: GPL-3.0-or-later
#include <gtest/gtest.h>
#include <snowpack/SnowDrift.h>
#include <snowpack/snowpackCore/Snowpack.h>

namespace
{
SnowDrift snow_drift()
{
    mio::Config config;
    config.addKey("ENFORCE_MEASURED_SNOW_HEIGHTS", "Snowpack", "false");
    config.addKey("CALCULATION_STEP_LENGTH", "Snowpack", "60");
    config.addKey("ALPINE3D", "SnowpackAdvanced", "true");
    return SnowDrift(SnowpackConfig(config));
}

// One soil element under two 10 kg/m² layers of 100 kg/m³ snow.
void seed_column(SnowStation& station)
{
    station.resize(3);
    station.SoilNode = 1;
    station.ErosionLevel = 2;
    station.Ground = 0.1;
    station.cH = 0.3;
    for (size_t i = 0; i < station.Edata.size(); ++i)
    {
        auto& layer = station.Edata[i];
        layer.L = layer.L0 = 0.1;
        layer.Rho = i == 0 ? 1000. : 100.;
        layer.M = layer.L * layer.Rho;
        layer.theta[SOIL] = i == 0 ? 1. : 0.;
        if (i > 0)
        {
            layer.theta[ICE] = layer.Rho / Constants::density_ice;
            layer.theta[AIR] = 1. - layer.theta[ICE];
        }
        station.Ndata[i + 1].z = (i + 1) * layer.L;
    }
}
} // namespace

TEST(SnowpackTransport, GrossReleaseRemovesExactlyTheRoutedMassEvenWithoutWind)
{
    const auto drift = snow_drift();
    CurrentMeteo meteo;
    meteo.vw_drift = mio::IOUtils::nodata;
    SnowStation station(false, true);
    seed_column(station);
    SurfaceFluxes fluxes;

    // Cross a layer boundary, then remove 98% of the next layer. Native wind erosion
    // normally rounds this fraction up, which would lose 0.2 kg/m² from the donor.
    double release = -19.8;
    drift.compSnowDrift(meteo, station, fluxes, release, true);
    ASSERT_EQ(station.getNumberOfElements(), 2u);
    EXPECT_DOUBLE_EQ(station.ErosionMass, 19.8);
    EXPECT_NEAR(station.Edata.back().M, 0.2, 1e-12);
    EXPECT_NEAR(station.cH - station.Ground, 0.002, 1e-12);

    release = -1e-9;
    drift.compSnowDrift(meteo, station, fluxes, release, true);
    EXPECT_DOUBLE_EQ(station.ErosionMass, 1e-9);
    EXPECT_NEAR(station.Edata.back().M, 0.2 - 1e-9, 1e-12);

    release = -station.Edata.back().M;
    drift.compSnowDrift(meteo, station, fluxes, release, true);
    ASSERT_EQ(station.getNumberOfElements(), station.SoilNode);
    EXPECT_DOUBLE_EQ(station.Edata.front().M, 100.);
    EXPECT_NEAR(station.cH, station.Ground, 1e-12);
}

TEST(SnowpackTransport, StandaloneWindErosionRetainsTheNativeWholeLayerCutoff)
{
    const auto drift = snow_drift();
    CurrentMeteo meteo;
    meteo.vw_drift = 5.;
    SnowStation station(false, true);
    seed_column(station);
    SurfaceFluxes fluxes;

    double wind = -9.8;
    drift.compSnowDrift(meteo, station, fluxes, wind);
    ASSERT_EQ(station.getNumberOfElements(), 2u);
    EXPECT_DOUBLE_EQ(station.ErosionMass, 10.);
    EXPECT_DOUBLE_EQ(station.Edata.back().M, 10.);
}

TEST(SnowpackTransport, TraceDepositAtMachinePrecisionNeverCreatesAZeroThicknessElement)
{
    SnowStation station(false, true);
    seed_column(station);
    // At a 0.3 m surface the mass can still increase while the node height rounds to its old value.
    const Snowpack::LateralDeposit trace{1e-14, 400.}, visible{0.01, 400.};
    const double height = station.Ndata.back().z;
    ASSERT_EQ(height + trace.mass / trace.density, height);
    const double old_mass = station.Edata.back().M;
    EXPECT_FALSE(visible.absorbIfUnresolved(station));
    EXPECT_TRUE(trace.absorbIfUnresolved(station));
    EXPECT_EQ(station.getNumberOfElements(), 3u);
    EXPECT_EQ(station.Ndata.back().z, height);
    EXPECT_GT(station.Edata.back().M, old_mass);
    EXPECT_NEAR(station.Edata.back().M - old_mass, trace.mass, 2e-15);

    station.resize(station.SoilNode);
    station.Ndata.back().hoar = 0.;
    const Snowpack::LateralDeposit bare_trace{1e-16, 400.};
    EXPECT_TRUE(bare_trace.absorbIfUnresolved(station));
    EXPECT_DOUBLE_EQ(station.Ndata.back().hoar, bare_trace.mass);
}
