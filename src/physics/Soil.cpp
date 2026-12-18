#include "Soil.hpp"

#include "exception.hpp"
#include "logger.hpp"
#include <unordered_map>

namespace Soil::Parameters
{
namespace {
struct Parameters
{
    double porosity;
    double pore_size_index;
    double wilt_point;
    double air_entry_tension;
};
const std::unordered_map<std::string,Parameters>& getParameters()
{
    /// porosity: Table 6-1 In Dingman (2008)
    /// pore size distribution index: Table 6-1 In Dingman (2008)
    /// Wilt point is possibly from Rowell (1994). Unfortunately not able to access a copy to verify. Copied from CRHM
    /// Air entry tension: Table 6-1 In Dingman (2008)
    static const std::unordered_map<std::string,Parameters> map = {
        {"sand",Parameters{
            .porosity = 0.395,
            .pore_size_index = 4.05,
            .wilt_point = 0.04,
            .air_entry_tension = 0.121,
        }},
        {"loam",Parameters{
            .porosity = 0.451,
            .pore_size_index = 5.39,
            .wilt_point = 0.11,
            .air_entry_tension = 0.478,
        }},
        {"clay",Parameters{
            .porosity = 0.482,
            .pore_size_index = 11.4,
            .wilt_point = 0.215,
            .air_entry_tension = 0.405,
        }},
        {"loamsand",Parameters{
            .porosity = 0.410,
            .pore_size_index = 4.38,
            .wilt_point = 0.06,
            .air_entry_tension = 0.09,
        }},
        {"sandloam",Parameters{
            .porosity = 0.435,
            .pore_size_index = 4.90,
            .wilt_point = 0.1,
            .air_entry_tension = 0.218,
        }},
        {"siltloam",Parameters{
            .porosity = 0.485,
            .pore_size_index = 5.30,
            .wilt_point = 0.13,
            .air_entry_tension = 0.786,
        }},
        {"sandclayloam",Parameters{
            .porosity = 0.420,
            .pore_size_index = 7.12,
            .wilt_point = 0.14,
            .air_entry_tension = 0.299,
        }},
        {"clayloam",Parameters{
            .porosity = 0.476,
            .pore_size_index = 8.52,
            .wilt_point = 0.15,
            .air_entry_tension = 0.630,
        }},
        {"siltclayloam",Parameters{
            .porosity = 0.477,
            .pore_size_index = 7.75,
            .wilt_point = 0.19,
            .air_entry_tension = 0.356,
        }},
        {"sandclay",Parameters{
            .porosity = 0.426,
            .pore_size_index = 10.4,
            .wilt_point = 0.2,
            .air_entry_tension = 0.153,
        }},
        {"siltclay",Parameters{
            .porosity = 0.492,
            .pore_size_index = 10.4,
            .wilt_point = 0.21,
            .air_entry_tension = 0.49,
        }},
    };

    return map;
};

std::unordered_map<std::string, Parameters>::const_iterator
get_iter(const std::string& soil_type, const std::unordered_map<std::string, Parameters>& map)
{
    const auto it = map.find(soil_type);
    if (it == map.end())
    {
        const auto err = std::format("porosity, unknown soil type: {}", soil_type);
        CHM_THROW_EXCEPTION(module_error, err);
    }
    return it;
}
double get_parameter(const std::string& soil_type,double Parameters::*member)
{
    static const auto& map = getParameters();
    const auto it = get_iter(soil_type, map);
    return it->second.*member;
}
}
double porosity(const std::string& soil_type)
{
    return get_parameter(soil_type, &Parameters::porosity);
}
double pore_size_index(const std::string& soil_type)
{
    return get_parameter(soil_type, &Parameters::pore_size_index);
}
double wilt_point(const std::string& soil_type)
{
    return get_parameter(soil_type, &Parameters::wilt_point);
}
double air_entry_tension(const std::string& soil_type)
{
    return get_parameter(soil_type, &Parameters::air_entry_tension);
}
}