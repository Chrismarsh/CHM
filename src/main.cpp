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

#include <boost/filesystem.hpp>
#include <boost/mpi.hpp>
#include <cstdlib>
#include <iostream>
#include <string>

#include <Kokkos_Core.hpp>

#define BOOST_SPIRIT_THREADSAFE

#include "core.hpp"

int main (int argc, char *argv[])
{
    boost::mpi::environment mpi_env;
    // MPI is now init, so explicitly init kokkos to avoid
    // https://github.com/trilinos/Trilinos/issues/14389
    Kokkos::initialize(argc, argv);

    auto kernel = std::make_unique<core>();

    int ret = 0;
    bool module_failed = false;
    try
    {
        kernel->init(argc, argv) ;
        module_failed = !kernel->run();
    }
    catch(chm_done& e)
    {
        // This catches the chm_done exception which we use to handle the version and help commands
        kernel->end();
    }
    catch(const module_error& e)
    {
        ret = 1;
        SPDLOG_ERROR(boost::diagnostic_information(e));
    }
    catch(const exception_base& e)
    {
        ret = 1;
        SPDLOG_ERROR(boost::diagnostic_information(e));
    }
    catch(const std::exception& e)
    {
        ret = 1;
        SPDLOG_ERROR(boost::diagnostic_information(e));
    }
    catch(...)
    {
       SPDLOG_ERROR("Unknown exception");
       ret = 1;
    }

    // if we have an exception, ensure we tear down all of the MPI
    if(ret == 1)
    {
        kernel->end(true);
        mpi_env.abort(-1);
    }
    else
    {
        kernel->end();
    }

    kernel.reset();
    // and finalize kokkos right before we call MPI finalize
    Kokkos::finalize();

    // A synchronized timestep failure allows normal MPI and Kokkos teardown.
    return module_failed ? EXIT_FAILURE : ret;
}
