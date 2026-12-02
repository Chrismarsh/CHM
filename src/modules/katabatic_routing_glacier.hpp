//
// Canadian Hydrological Model - The Canadian Hydrological Model (CHM) is a novel
// modular unstructured mesh based approach for hydrological modelling
// Copyright (C) 2018 Christopher Marsh
//
// This file is part of Canadian Hydrological Model.
//
// Canadian Hydrological Model is free software: you can redistribute it and/or
// modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// Canadian Hydrological Model is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with Canadian Hydrological Model.  If not, see
// <http://www.gnu.org/licenses/>.
//

#pragma once

#include "module_base.hpp"
#include "submodules/Glacier/Glacier.hpp"
#include "submodules/Glacier/katabatic_melt_energy.hpp"
#include "submodules/Glacier/melt_routing_glacier.hpp"
#include "submodules/Glacier/rain_sun_energy.hpp"
#include "triangulation.hpp"

/**
 * \ingroup modules infil soils exp
 * @{
 * \class katabatic_routing_glacier
 *
 *
 * Summary
 *
 * **Depends:**
 * - Snow water equivalent "swe" [mm]
 *
 * **Provides:**
 * - Infiltration "inf" [\f$mm \cdot dt^{-1}\f$]
 *
 * \rst
 * .. note::
 *
 * \endrst
 *
 * **References:**
 * @}
 */
class katabatic_routing_glacier : public module_base
{
    REGISTER_MODULE_HPP(katabatic_routing_glacier)
  public:
    explicit katabatic_routing_glacier(config_file cfg);

    ~katabatic_routing_glacier() override;

    void run(mesh_elem& face) override;
    void init(mesh& domain) override;

    class data : public face_info
    {
      public:
        data(const Glacier::State&, const GlacierRouting::Params*);

        double net_radiation_per_day = 0.0;

        GlacierRouting::Model routing;
        Glacier::Model glacier;
    };

  private:
    bool is_new_day() const;
    RainSunEnergy::NetRadiation rain_sun_energy(const mesh_elem& face,const data& d) const;
    
    struct Params {
        Glacier::Params glacier;
        GlacierRouting::Params routing;
        KatabaticMeltEnergy::Params katabatic;
        RainSunEnergy::Params rain_sun;
    };

    class GlacierInputs : public Glacier::Inputs
    {
        const bool _update;
    public:
        explicit GlacierInputs(global& global_param);
        ~GlacierInputs() override {};
        bool update_now() const override;
    };

    Params params;

    Glacier::State build_initial_glacier_state(const mesh_elem& face);
    static void do_routing(mesh_elem& face, data& d);
    void do_glacier(mesh_elem& face, data& d) const;
    const KatabaticMeltEnergy::Outputs do_katabatic_melt_energy(mesh_elem& face);
};
