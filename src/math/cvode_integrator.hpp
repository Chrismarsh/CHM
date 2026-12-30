// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <mpi.h>

#include <functional>
#include <memory>
#include <span>

namespace math
{
// One distributed initial value problem. The communicator is borrowed and must
// outlive this object. Only owned unknowns enter the norm. The caller supplies
// any halo exchanges in the callbacks and chooses when to stop stepping.
class CvodeIntegrator
{
  public:
    using Values = std::span<const double>;
    using Output = std::span<double>;
    using Rates = std::function<void(double time, Values state, Output rates)>;
    // Solve (I - gamma J) correction = rhs. Allows an application to keep its
    // sparse matrix and solver (e.g. Tpetra/Belos) and local ordering. Return
    // false for a recoverable failure. Without a callback CVODE uses SPGMR.
    using LinearSolve = std::function<bool(double gamma, Values state, Values rhs, Output correction)>;
    // A local constraint can be unresolved even when the global Newton norm
    // is small. At BDF order one, return true to refine the candidate
    // y + dx. Up to two extra corrections precede CVODE's usual tests.
    using Refine = std::function<bool(Values y, Values dx)>;

    // Supply an additive correction before CVODE accepts a step. Returning
    // false on any rank requests a shorter interval on all ranks.
    using Projection = std::function<bool(Values state, Output correction)>;

    struct Options
    {
        double absolute_tolerance;
        double relative_tolerance;
        double max_step;
        int max_order = 2;
        bool nonnegative = false;
        int max_nonlinear_iterations = 0; // zero keeps CVODE's default
        // Use the largest weighted component for Newton and BDF error
        // control so adding quiet unknowns cannot dilute a local error.
        bool componentwise_control = false;
        // Equal-length local state blocks, all initially using absolute_tolerance.
        // More than one enables changing an individual block between accepted steps.
        size_t tolerance_blocks = 1;
    };

    struct Statistics
    {
        long steps{}, rhs_evaluations{}, error_failures{}, nonlinear_iterations{}, nonlinear_failures{};
        // A failed linear solve can cause a nonlinear failure and a step
        // retry. These counters overlap. Count the rejected step only once.
        long projection_failures{}, linear_failures{}, step_solve_failures{};
        long first_order_projection_failures{}, defect_corrections{};
        int last_order{};
        double last_step{}, next_step{};
    };

    // All ranks must supply the same options and call the same collective
    // operations. Initial conditions are copied. Time starts at zero.
    CvodeIntegrator(MPI_Comm comm, Values initial, Options options, Rates rates, LinearSolve solve = {},
                    Projection project = {}, Refine refine = {});
    ~CvodeIntegrator();
    CvodeIntegrator(const CvodeIntegrator&) = delete;
    CvodeIntegrator& operator=(const CvodeIntegrator&) = delete;

    // Advance one accepted BDF step. The returned view is valid until the next
    // step or destruction. Use a global stopping test before calling step again.
    // If requested, snapshot cumulative statistics including rejected trials
    // before returning or propagating a CVODE or callback failure.
    Values step(Statistics* stats = nullptr);
    double time() const;
    void set_max_step(double limit);
    // Adjust the convergence test inside Newton without changing the BDF
    // error weights, step history or accepted state.
    void set_nonlinear_coefficient(double coefficient);
    void set_block_absolute_tolerance(size_t block, double tolerance);
    Statistics statistics() const;

    struct ErrorPeak
    {
        size_t index{};
        double error{}, weighted{};
    };
    // Snapshot the last accepted local error estimate and the weights used
    // on that interval. No reduction. An empty partition returns all zeros.
    ErrorPeak local_error_peak() const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl;
};
} // namespace math
