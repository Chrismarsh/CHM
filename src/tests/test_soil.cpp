#include "exception.hpp"
#include "Soil.hpp"

#include <array>
#include <gtest/gtest.h>
/// Functionality is get string, return double
///
static constexpr std::array soil_types = {
    "sand",
    "loam",
    "clay",
    "loamsand",
    "sandloam",
    "siltloam",
    "sandclayloam",
    "clayloam",
    "siltclayloam",
    "sandclay",
    "siltclay"
};

TEST(SoilParametersMap,Porosity)
{
    for (const auto soil_type : soil_types) {
        Soil::Parameters::porosity(soil_type);
    }

    EXPECT_DOUBLE_EQ(Soil::Parameters::porosity("sand"), 0.395);

    EXPECT_THROW(Soil::Parameters::porosity("unobtainium"), std::exception);
}
TEST(SoilParametersMap,PoreSizeIndex)
{
    for (const auto soil_type : soil_types) {
        Soil::Parameters::pore_size_index(soil_type);
    }

    EXPECT_DOUBLE_EQ(Soil::Parameters::pore_size_index("clayloam"), 8.52);

    EXPECT_THROW(Soil::Parameters::pore_size_index("unobtainium"), std::exception);
}
TEST(SoilParametersMap,WiltPoint)
{
    for (const auto soil_type : soil_types) {
        Soil::Parameters::wilt_point(soil_type);
    }

    EXPECT_DOUBLE_EQ(Soil::Parameters::wilt_point("sandclayloam"), 0.14);

    EXPECT_THROW(Soil::Parameters::wilt_point("unobtainium"), std::exception);
}
TEST(SoilParametersMap,AirEntryTension)
{
    for (const auto soil_type : soil_types) {
        Soil::Parameters::air_entry_tension(soil_type);
    }

    EXPECT_DOUBLE_EQ(Soil::Parameters::air_entry_tension("loam"), 0.478);

    EXPECT_THROW(Soil::Parameters::air_entry_tension("unobtainium"), std::exception);
}
