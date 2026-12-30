// SPDX-License-Identifier: GPL-3.0-or-later
// This small MPI executable also runs outside a CHM build.
#include "cvode_integrator.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace
{
using Solver = math::CvodeIntegrator;

void require(bool condition, const char* failure)
{
    if (!condition)
        throw std::runtime_error(failure);
}

void test_exchange(int rank, bool embedded)
{
    // Each rank owns a different amount. The transfer is conservative and
    // has an analytic solution that can be evaluated at CVODE's actual times.
    const std::array initial{10. * (rank + 1), 0.};
    const double k = 1. + rank;
    int calls = 0;
    Solver::LinearSolve solve;
    if (embedded)
        solve = [&](double gamma, auto y, auto b, auto x)
        {
            ++calls;
            require(y.size() == initial.size(), "Wrong local solve size");
            x[0] = b[0] / (1. + gamma * k);
            x[1] = b[1] + gamma * k * x[0];
            return true;
        };

    Solver integrator(
        MPI_COMM_WORLD, initial, {1e-9, 1e-7, .1, 2, true},
        [k](double, auto y, auto f)
        {
            f[0] = -k * y[0];
            f[1] = -f[0];
        },
        solve);
    long steps = 0;
    double max_error = 0., imbalance = 0.;
    while (integrator.time() < 1. && steps < 10000)
    {
        const auto y = integrator.step();
        ++steps;
        max_error = std::max(max_error, std::abs(y[0] / initial[0] - std::exp(-k * integrator.time())));
        imbalance = std::max(imbalance, std::abs(y[0] + y[1] - initial[0]));
    }
    const auto stats = integrator.statistics();
    const double before = integrator.time();
    integrator.set_nonlinear_coefficient(.001);
    require(integrator.time() == before && integrator.statistics().steps == steps, "Newton adjustment reset the event");
    integrator.set_max_step(1e-5);
    integrator.step();
    require(integrator.time() > before && integrator.time() <= before + 1.001e-5, "Ignored new ceiling");
    require(steps < 10000 && steps == stats.steps && stats.last_order == 2, "Unexpected BDF step statistics");
    require(!embedded || calls > 0, "No application linear solves");
    require(max_error < 2e-5 && imbalance < 1e-10, "Incorrect exchange or mass balance");
}

void test_projection(int rank)
{
    const std::array initial{1., 0.};
    int calls = 0;
    Solver integrator(
        MPI_COMM_WORLD, initial, {1e-6, 1e-6, .2},
        [](double, auto, auto f)
        {
            f[0] = 1.;
            f[1] = -1.;
        },
        {},
        [&](auto y, auto correction)
        {
            // A single rank requests a retry. On acceptance move the
            // negative component back to zero while preserving the sum.
            ++calls;
            if (rank == 0 && calls == 1)
                return false;
            correction[0] = y[1];
            correction[1] = -y[1];
            return true;
        });
    Solver::Statistics stats;
    const auto y = integrator.step(&stats);
    require(calls >= 2 && stats.steps == 1 && stats.projection_failures == 1, "Projection retry was not collective");
    require(std::abs(y[0] - 1.) < 1e-14 && std::abs(y[1]) < 1e-14, "Incorrect projected state");
}

void test_quiet_padding(int rank, bool embedded)
{
    // Put a single nonlinear decay on the last rank. The other ranks
    // start empty and acquire only zero entries in the second integration.
    int size;
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    const bool active = rank == size - 1;
    Solver::LinearSolve solve;
    if (embedded)
        solve = [](double gamma, auto y, auto b, auto x)
        {
            for (size_t i = 0; i < y.size(); ++i)
                x[i] = b[i] / (1. + 2. * gamma * y[i]);
            return true;
        };
    const auto integrate = [&](size_t padding)
    {
        std::vector<double> initial(padding + active);
        if (active)
            initial.front() = 1.;
        Solver integrator(
            MPI_COMM_WORLD, initial,
            {.absolute_tolerance = 1e-6, .relative_tolerance = 1e-4, .max_step = 1., .componentwise_control = true},
            [](double, auto y, auto f)
            {
                for (size_t i = 0; i < y.size(); ++i)
                    f[i] = -y[i] * y[i];
            },
            solve);
        std::vector<double> times;
        Solver::Statistics stats;
        while (integrator.time() < 1. && times.size() < 500)
        {
            const auto y = integrator.step(&stats);
            times.push_back(integrator.time());
            if (active)
                require(std::abs(y.front() - 1. / (1. + integrator.time())) < .002, "Wrong decay solution");
        }
        require(integrator.time() >= 1. && stats.last_order == 2, "Padded problem failed to advance at BDF2");
        return std::pair{times, stats.nonlinear_iterations};
    };
    const auto unpadded = integrate(0);
    const auto padded = integrate(1024);
    require(unpadded == padded, "Quiet entries changed componentwise step times or Newton work");
}

void test_block_tolerances(int rank)
{
    // Identical decays, with a third, quiet block. The tighter of the
    // two decays must set the maximum weighted error after each switch.
    // Exercise the same changes on ranks owning no local entries.
    const std::vector<double> initial = rank == 0 ? std::vector<double>{1., 1., 0.} : std::vector<double>{};
    constexpr double tight = 1e-7, loose = .01;
    Solver integrator(
        MPI_COMM_WORLD, initial,
        {.absolute_tolerance = tight,
         .relative_tolerance = 0.,
         .max_step = .1,
         .componentwise_control = true,
         .tolerance_blocks = 3},
        [](double, auto y, auto f)
        {
            for (size_t i = 0; i < y.size(); ++i)
                f[i] = -y[i];
        },
        [](double gamma, auto, auto b, auto x)
        {
            for (size_t i = 0; i < x.size(); ++i)
                x[i] = b[i] / (1. + gamma);
            return true;
        });
    Solver::Statistics stats;
    for (int i = 0; i < 10; ++i)
        integrator.step(&stats);
    for (size_t block : {0u, 1u})
    {
        const auto before = stats.steps;
        integrator.set_block_absolute_tolerance(1 - block, tight);
        integrator.set_block_absolute_tolerance(block, loose);
        const auto y = integrator.step(&stats);
        const auto peak = integrator.local_error_peak();
        require(stats.steps == before + 1, "Changing block tolerances restarted the integration");
        if (rank == 0)
        {
            require(y[0] == y[1], "Reading the error estimate modified the state");
            require(peak.index == 1 - block && peak.weighted > 0. &&
                        std::abs(peak.weighted - std::abs(peak.error) / tight) < 1e-12,
                    "Wrong error scale after changing a block tolerance");
        }
        else
            require(peak.weighted == 0., "An empty rank acquired a weighted error");
    }
}

void test_terminal_projection(int rank)
{
    const std::array initial{1.};
    int calls = 0;
    Solver::Statistics stats;
    try
    {
        Solver integrator(
            MPI_COMM_WORLD, initial, {1e-6, 1e-6, .2}, [](double, auto, auto f) { f[0] = 1.; }, {},
            [&](auto, auto correction)
            {
                ++calls;
                correction[0] = 0.;
                return rank != 0; // One rank exhausts the retries on the very first step.
            });
        integrator.step(&stats);
    }
    catch (const std::runtime_error&)
    {
        // Like SnowSlide's failure report, this runs after integrator destruction.
        require(stats.steps == 0 && calls > 0 && stats.projection_failures == calls &&
                    stats.first_order_projection_failures == calls,
                "Terminal projection failures missing from step statistics");
        return;
    }
    throw std::runtime_error("Persistent projection failure did not reach all ranks");
}

void test_linear_retry(int rank)
{
    const std::array initial{1.};
    int calls = 0;
    Solver integrator(
        MPI_COMM_WORLD, initial, {1e-6, 1e-6, .2, 2, false, 6}, [](double, auto y, auto f) { f[0] = -y[0]; },
        [&](double gamma, auto, auto b, auto x)
        {
            ++calls;
            x[0] = b[0] / (1. + gamma);
            return rank != 0 || calls > 1;
        },
        [](auto, auto correction)
        {
            correction[0] = 0.;
            return true;
        });
    Solver::Statistics stats;
    integrator.step(&stats);
    require(stats.steps == 1 && stats.linear_failures == 1 && stats.step_solve_failures == 1 &&
                stats.projection_failures == 0 && stats.error_failures == 0,
            "One failed linear solve should produce one collective step retry");
}

void test_drying(int max_order)
{
    // The fast donor becomes smaller than the WRMS linear-solve cutoff.
    // Its inventory constraint must still be respected on every rank.
    const std::array initial{1e-6, 0.};
    int solves = 0;
    Solver integrator(
        MPI_COMM_WORLD, initial, {.001, .0001, 8., max_order},
        [](double, auto y, auto f)
        {
            f[0] = -std::max(0., y[0]);
            f[1] = -f[0];
        },
        [&](double gamma, auto y, auto b, auto x)
        {
            ++solves;
            const double d = std::max(0., -y[0]);
            x[0] = d + (b[0] - d) / (1. + gamma);
            x[1] = b[1] + gamma * (x[0] - d);
            return true;
        },
        [](auto y, auto c)
        {
            c[0] = std::max(0., -y[0]);
            c[1] = -c[0];
            return c[0] <= 1e-9;
        });
    for (int i = 0; i < 100 && integrator.time() < 40.; ++i)
    {
        const auto y = integrator.step();
        require(y[0] >= -1e-15 && std::abs(y[0] + y[1] - initial[0]) < 1e-15, "Invalid drying step");
    }
    require(solves > 0 && integrator.time() >= 40., "Drying solve was skipped");
    require(integrator.statistics().projection_failures == 0, "Projection retries during implicit drying");
}

void test_drying_correction(int rank, bool exhaust)
{
    // Force an inexact but conservative update on one rank. Either the
    // second correction resolves the defect, or projection must retry.
    const std::array initial{1e-5, 0.};
    constexpr double k = 2.;
    int solves = 0, evaluations = 0;
    Solver integrator(
        MPI_COMM_WORLD, initial, {.001, .0001, .2, 1},
        [&](double, auto y, auto f)
        {
            ++evaluations;
            f[0] = -k * y[0];
            f[1] = -f[0];
        },
        [&](double gamma, auto y, auto b, auto x)
        {
            ++solves;
            if (rank == 0 && solves <= (exhaust ? 3 : 2))
            {
                x[0] = -y[0] - 5e-9;
                x[1] = -x[0];
                return true;
            }
            x[0] = b[0] / (1. + gamma * k);
            x[1] = b[1] + gamma * k * x[0];
            return true;
        },
        [](auto y, auto c)
        {
            c[0] = c[1] = 0.;
            return y[0] >= -1e-9;
        },
        [](auto y, auto dx) { return y[0] + dx[0] < -1e-9; });
    Solver::Statistics stats;
    const auto y = integrator.step(&stats);
    require(stats.steps == 1 && stats.defect_corrections == 2 && solves >= 3 && stats.rhs_evaluations == evaluations,
            "Missing collective drying corrections");
    require(stats.projection_failures == int(exhaust) && stats.first_order_projection_failures == int(exhaust),
            "Incorrect retry after drying corrections");
    const double expected = initial[0] / (1. + k * integrator.time());
    require(std::abs(y[0] - expected) < 1e-14 && std::abs(y[0] + y[1] - initial[0]) < 1e-14,
            "Drying correction changed the backward Euler solution or total mass");
}

void test_empty_partition(int rank)
{
    const std::vector<double> initial(rank == 0 ? 1 : 0, 2.);
    Solver integrator(MPI_COMM_WORLD, initial, {1e-8, 1e-6, .2},
                      [](double, auto, auto f)
                      {
                          for (double& value : f)
                              value = 1.;
                      });
    const auto y = integrator.step();
    require(y.size() == initial.size(), "An empty rank acquired state");
    require(y.empty() || std::abs(y.front() - (2. + integrator.time())) < 1e-12, "Lost constant source");
}

void test_callback_failure(int rank, bool embedded)
{
    const std::array initial{1.};
    Solver::LinearSolve solve;
    if (embedded)
        solve = [rank](double, auto, auto, auto) -> bool
        {
            if (rank == 0)
                throw std::runtime_error("Invalid forcing");
            return true;
        };
    Solver integrator(
        MPI_COMM_WORLD, initial, {1e-8, 1e-6, 1.},
        [rank, embedded](double, auto y, auto f)
        {
            if (!embedded && rank == 0)
                throw std::runtime_error("Invalid forcing");
            f[0] = -y[0];
        },
        solve);
    try
    {
        Solver::Statistics stats;
        integrator.step(&stats);
    }
    catch (const std::runtime_error& e)
    {
        require(rank != 0 || std::string(e.what()) == "Invalid forcing", "Lost original exception");
        return;
    }
    throw std::runtime_error("Callback failure did not reach all ranks");
}
} // namespace

int main(int argc, char** argv)
{
    MPI_Init(&argc, &argv);
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    try
    {
        test_exchange(rank, false);
        test_exchange(rank, true);
        test_quiet_padding(rank, false);
        test_quiet_padding(rank, true);
        test_projection(rank);
        test_terminal_projection(rank);
        test_linear_retry(rank);
        test_drying(1);
        test_drying(2);
        test_drying_correction(rank, false);
        test_drying_correction(rank, true);
        test_empty_partition(rank);
        test_block_tolerances(rank);
        test_callback_failure(rank, false);
        test_callback_failure(rank, true);
    }
    catch (const std::exception& e)
    {
        std::cerr << "Rank " << rank << " failed CVODE tests, " << e.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }
    MPI_Finalize();
}
