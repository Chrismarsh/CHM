// SPDX-License-Identifier: GPL-3.0-or-later
#include "cvode_integrator.hpp"

#include <cvode/cvode.h>
#include <cvode/cvode_ls.h>
#include <cvode/cvode_proj.h>
#include <nvector/nvector_parallel.h>
#include <sunlinsol/sunlinsol_spgmr.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace math
{
namespace
{
static_assert(std::is_same_v<sunrealtype, double>, "CHM requires a double precision SUNDIALS build");

void check(int code, const char* operation)
{
    if (code != SUN_SUCCESS)
        throw std::runtime_error(std::string(operation) + " failed with code " + std::to_string(code));
}

std::span<double> local(N_Vector v) { return {NV_DATA_P(v), static_cast<size_t>(NV_LOCLENGTH_P(v))}; }

// CVODE supplies the same weights as for its usual RMS norm.
double local_weighted_max(N_Vector x, N_Vector weight)
{
    const auto values = local(x), weights = local(weight);
    double peak = 0.;
    for (size_t i = 0; i < values.size(); ++i)
    {
        const double error = std::abs(values[i] * weights[i]);
        // Neither std::max nor MPI_MAX reliably propagates NaNs.
        if (!std::isfinite(error))
        {
            peak = std::numeric_limits<double>::infinity();
            break;
        }
        peak = std::max(peak, error);
    }
    return peak;
}

double weighted_max(N_Vector x, N_Vector weight)
{
    // All ranks in a distributed region participate, even those with no unknowns.
    double peak = local_weighted_max(x, weight);
    MPI_Allreduce(MPI_IN_PLACE, &peak, 1, MPI_DOUBLE, MPI_MAX, NV_COMM_P(x));
    return peak;
}
} // namespace

struct CvodeIntegrator::Impl
{
    MPI_Comm comm;
    bool distributed{};
    SUNContext context{};
    N_Vector state{};
    SUNLinearSolver linear{};
    void* memory{};
    double relative_tolerance{};
    std::vector<double> block_tolerances;
    Rates rates;
    LinearSolve solve;
    Projection project;
    Refine refine;
    std::vector<double> trial, defect, update;
    long first_order_projection_failures{}, defect_corrections{};
    double time{}, max_step{};
    std::exception_ptr exception;

    ~Impl()
    {
        if (memory)
            CVodeFree(&memory);
        if (linear)
            SUNLinSolFree(linear);
        if (state)
            N_VDestroy(state);
        if (context)
            SUNContext_Free(&context);
    }

    // Larger values take priority when ranks request different actions.
    enum Action : int
    {
        done,
        refine_step,
        retry,
        failed
    };

    // No exception may cross the C API. Agree on retry/failure even if just
    // one rank rejects the solve. Collective callbacks must finish their own
    // communication before reporting a rank-local error.
    template <typename Function> int invoke(Function&& callback, bool* refine_requested = nullptr)
    {
        int status = done;
        try
        {
            if (!callback())
                status = retry;
            else if (refine_requested && *refine_requested)
                status = refine_step;
        }
        catch (...)
        {
            exception = std::current_exception();
            status = failed;
        }
        if (distributed)
            MPI_Allreduce(MPI_IN_PLACE, &status, 1, MPI_INT, MPI_MAX, comm);
        // Agree on refinement in the same reduction as solve success.
        // A failed solve or an exception on any rank takes precedence.
        if (refine_requested)
            *refine_requested = status == refine_step;
        return status == failed ? -1 : int(status == retry);
    }

    // Register the weight function once, before the first step. Altering
    // the stored absolute scales between steps keeps the BDF history and
    // lets CVODE recompute its weights normally at the next accepted time.
    static int error_weights(N_Vector state, N_Vector weight, void* data)
    {
        const auto& self = *static_cast<Impl*>(data);
        const auto y = local(state), w = local(weight);
        const auto width = y.size() / self.block_tolerances.size();
        size_t i = 0;
        for (const double absolute : self.block_tolerances)
            for (size_t j = 0; j < width; ++j, ++i)
                w[i] = 1. / (self.relative_tolerance * std::abs(y[i]) + absolute);
        return 0;
    }

    static int rhs(sunrealtype t, N_Vector y, N_Vector dy, void* data)
    {
        auto& self = *static_cast<Impl*>(data);
        return self.invoke(
            [&]
            {
                self.rates(t, local(y), local(dy));
                return true;
            });
    }

    static int project_state(sunrealtype, N_Vector y, N_Vector correction, sunrealtype, N_Vector, void* data)
    {
        auto& self = *static_cast<Impl*>(data);
        const int status = self.invoke([&] { return self.project(local(y), local(correction)); });
        if (status > 0)
        {
            // GetLastOrder describes the preceding accepted interval. For
            // the current BDF trial 1/l_1 is exactly one only at order one.
            sunrealtype t, gamma, rl1;
            N_Vector predictor, state, fy, zn1;
            void* user;
            if (CVodeGetNonlinearSystemData(self.memory, &t, &predictor, &state, &fy, &gamma, &rl1, &zn1, &user) ==
                    CV_SUCCESS &&
                rl1 == 1.)
                ++self.first_order_projection_failures;
        }
        return status;
    }

    static int linear_solve(SUNLinearSolver solver, SUNMatrix, N_Vector x, N_Vector b, sunrealtype)
    {
        auto& self = *static_cast<Impl*>(solver->content);
        sunrealtype t, gamma, rl1;
        N_Vector predictor, y, fy, zn1;
        void* user;
        bool again = false;
        int status = self.invoke(
            [&]
            {
                // gamma changes with both the interval and BDF order. Using h here
                // would give the wrong Newton matrix as soon as CVODE changes order.
                check(CVodeGetNonlinearSystemData(self.memory, &t, &predictor, &y, &fy, &gamma, &rl1, &zn1, &user),
                      "CVodeGetNonlinearSystemData");
                if (!self.solve(gamma, local(y), local(b), local(x)))
                    return false;
                again = self.refine && rl1 == 1. && self.refine(local(y), local(x));
                return true;
            },
            &again);
        // A first-order drying front can need a second update when
        // recomputing the neighbouring heads changes the active edges.
        // Keep the work bounded and leave any remaining violation to
        // CVODE's normal projection/retry path.
        constexpr int max_refinements = 2;
        for (int pass = 0; again && pass < max_refinements; ++pass)
        {
            // Re-evaluate the nonlinear defect at y+x. The BDF history
            // cancels in b(y+x) = b(y) - x + gamma [f(y+x) - f(y)].
            // Return the combined update to CVODE so that both its error
            // test and its projection see the entire correction.
            ++self.defect_corrections;
            const auto state = local(y), dx = local(x), rhs = local(b), rates = local(fy);
            for (size_t i = 0; i < dx.size(); ++i)
                self.trial[i] = state[i] + dx[i];
            status = self.invoke(
                [&]
                {
                    self.rates(t, self.trial, self.defect);
                    return true;
                });
            if (status)
                break;
            for (size_t i = 0; i < dx.size(); ++i)
                self.defect[i] = rhs[i] - dx[i] + gamma * (self.defect[i] - rates[i]);
            status = self.invoke(
                [&]
                {
                    if (!self.solve(gamma, self.trial, self.defect, self.update))
                        return false;
                    for (size_t i = 0; i < dx.size(); ++i)
                        dx[i] += self.update[i];
                    again = pass + 1 < max_refinements && self.refine(state, dx);
                    return true;
                },
                &again);
        }
        // CVODE recognises a specific set of linear solver failure codes.
        if (status < 0)
            return SUN_ERR_EXT_FAIL;
        return status > 0 ? SUNLS_CONV_FAIL : SUN_SUCCESS;
    }
};

CvodeIntegrator::CvodeIntegrator(MPI_Comm comm, Values initial, Options options, Rates rates, LinearSolve solve,
                                 Projection project, Refine refine)
    : impl(std::make_unique<Impl>())
{
    if (!rates || !(options.absolute_tolerance > 0.) || !std::isfinite(options.absolute_tolerance) ||
        !(options.relative_tolerance >= 0.) || !std::isfinite(options.relative_tolerance) || options.max_order < 1 ||
        options.max_order > 5 || options.max_nonlinear_iterations < 0)
        throw std::invalid_argument("Invalid CVODE options or missing rate function");

    auto& s = *impl;
    s.comm = comm;
    // A one-rank region already has the global result. Check the communicator
    // once, rather than querying its size in every norm and callback.
    int ranks;
    MPI_Comm_size(comm, &ranks);
    s.distributed = ranks > 1;
    s.rates = std::move(rates);
    s.solve = std::move(solve);
    s.project = std::move(project);
    s.refine = std::move(refine);
    if (s.refine)
    {
        if (!s.solve)
            throw std::invalid_argument("CVODE defect correction requires an application linear solve");
        s.trial.resize(initial.size());
        s.defect.resize(initial.size());
        s.update.resize(initial.size());
    }
    if (s.project && options.nonnegative)
        throw std::invalid_argument("Choose either CVODE constraints or a custom projection");
    const auto count = static_cast<unsigned long long>(initial.size());
    auto global_count = count;
    if (s.distributed)
        MPI_Allreduce(&count, &global_count, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM, comm);
    if (!global_count || !std::in_range<sunindextype>(global_count))
        throw std::invalid_argument("Invalid CVODE global vector length");

    check(SUNContext_Create(comm, &s.context), "SUNContext_Create");
    s.state =
        N_VNew_Parallel(comm, static_cast<sunindextype>(count), static_cast<sunindextype>(global_count), s.context);
    if (!s.state)
        throw std::bad_alloc();
    // Set this per vector before CVodeInit clones it for the initial step
    // estimate, Newton corrections, error tests and BDF order selection.
    if (options.componentwise_control)
        s.state->ops->nvwrmsnorm = s.distributed ? weighted_max : local_weighted_max;
    std::copy(initial.begin(), initial.end(), local(s.state).begin());
    s.memory = CVodeCreate(CV_BDF, s.context);
    if (!s.memory)
        throw std::bad_alloc();
    check(CVodeInit(s.memory, Impl::rhs, 0., s.state), "CVodeInit");
    check(CVodeSetUserData(s.memory, &s), "CVodeSetUserData");
    if (options.tolerance_blocks == 1)
        check(CVodeSStolerances(s.memory, options.relative_tolerance, options.absolute_tolerance), "CVodeSStolerances");
    else
    {
        int invalid = !options.tolerance_blocks || initial.size() % options.tolerance_blocks != 0;
        if (s.distributed)
            MPI_Allreduce(MPI_IN_PLACE, &invalid, 1, MPI_INT, MPI_MAX, comm);
        if (invalid)
            throw std::invalid_argument("CVODE tolerance blocks must divide each local vector");
        s.relative_tolerance = options.relative_tolerance;
        s.block_tolerances.assign(options.tolerance_blocks, options.absolute_tolerance);
        check(CVodeWFtolerances(s.memory, Impl::error_weights), "CVodeWFtolerances");
    }
    check(CVodeSetMaxOrd(s.memory, options.max_order), "CVodeSetMaxOrd");
    if (options.max_nonlinear_iterations)
        check(CVodeSetMaxNonlinIters(s.memory, options.max_nonlinear_iterations), "CVodeSetMaxNonlinIters");
    set_max_step(options.max_step);
    if (options.nonnegative)
    {
        // Both CVodeInit and CVodeSetConstraints copy their input. Reuse the
        // output vector here, before the first call to CVode.
        N_VConst(1., s.state);
        check(CVodeSetConstraints(s.memory, s.state), "CVodeSetConstraints");
    }
    if (s.project)
    {
        check(CVodeSetProjFn(s.memory, Impl::project_state), "CVodeSetProjFn");
        // Keep the unprojected local truncation error in the BDF error test.
        check(CVodeSetProjErrEst(s.memory, SUNFALSE), "CVodeSetProjErrEst");
    }
    if (s.solve)
    {
        s.linear = SUNLinSolNewEmpty(s.context);
        if (!s.linear)
            throw std::bad_alloc();
        s.linear->content = &s;
        s.linear->ops->gettype = [](SUNLinearSolver) { return SUNLINEARSOLVER_MATRIX_EMBEDDED; };
        s.linear->ops->solve = Impl::linear_solve;
        s.linear->ops->free = [](SUNLinearSolver solver) -> SUNErrCode
        {
            solver->content = nullptr; // Impl owns the callback context.
            SUNLinSolFreeEmpty(solver);
            return SUN_SUCCESS;
        };
    }
    else
        s.linear = SUNLinSol_SPGMR(s.state, SUN_PREC_NONE, 0, s.context);
    if (!s.linear)
        throw std::bad_alloc();
    check(CVodeSetLinearSolver(s.memory, s.linear, nullptr), "CVodeSetLinearSolver");
    // CVODE normally multiplies the tolerance by sqrt(N) for a 2-norm
    // linear solver. A 2-norm bound of the same size already bounds every
    // component and does not become looser when adding quiet entries.
    if (options.componentwise_control)
        check(CVodeSetLSNormFactor(s.memory, 1.), "CVodeSetLSNormFactor");
    if (s.solve && s.project)
    {
        // CVODE treats a matrix-embedded solver as iterative. For a small
        // weighted residual it can skip the callback and use b as the
        // first Newton correction. A stiff drying face can then overshoot
        // zero even when most faces are quiet. Let the application solve
        // enforce its own local accuracy. Zero would restore CVODE's default.
        check(CVodeSetEpsLin(s.memory, std::numeric_limits<double>::epsilon()), "CVodeSetEpsLin");
    }
}

CvodeIntegrator::~CvodeIntegrator() = default;

CvodeIntegrator::Values CvodeIntegrator::step(Statistics* stats)
{
    // In one-step mode tout sets only the initial direction and time scale.
    auto& s = *impl;
    const double horizon = s.time + s.max_step;
    if (!(horizon > s.time))
        throw std::runtime_error("CVODE interval too small to advance time");
    const int result = CVode(s.memory, horizon, s.state, &s.time, CV_ONE_STEP);
    // A terminal call can exhaust projection retries without accepting a
    // single interval. Capture those counters while CVODE is still alive.
    if (stats)
    {
        try
        {
            *stats = statistics();
        }
        catch (...)
        {
            // A diagnostic query must not mask the original failure.
            if (!s.exception && (result == CV_SUCCESS || result == CV_TSTOP_RETURN))
                throw;
        }
    }
    if (s.exception)
        std::rethrow_exception(s.exception);
    if (result != CV_TSTOP_RETURN)
        check(result, "CVode");
    return local(s.state);
}

double CvodeIntegrator::time() const { return impl->time; }

void CvodeIntegrator::set_nonlinear_coefficient(double coefficient)
{
    if (!(coefficient > 0.) || !std::isfinite(coefficient))
        throw std::invalid_argument("CVODE nonlinear coefficient must be finite and positive");
    check(CVodeSetNonlinConvCoef(impl->memory, coefficient), "CVodeSetNonlinConvCoef");
}

void CvodeIntegrator::set_block_absolute_tolerance(size_t block, double tolerance)
{
    if (block >= impl->block_tolerances.size() || !(tolerance > 0.) || !std::isfinite(tolerance))
        throw std::invalid_argument("Invalid CVODE block or absolute tolerance");
    impl->block_tolerances[block] = tolerance;
}

CvodeIntegrator::ErrorPeak CvodeIntegrator::local_error_peak() const
{
    // Only sampled for diagnostics. These getters copy into caller-owned
    // vectors, leaving the solution and internal error estimates intact.
    using Vector = std::unique_ptr<std::remove_pointer_t<N_Vector>, decltype(&N_VDestroy)>;
    Vector errors(N_VClone(impl->state), N_VDestroy), weights(N_VClone(impl->state), N_VDestroy);
    if (!errors || !weights)
        throw std::bad_alloc();
    check(CVodeGetEstLocalErrors(impl->memory, errors.get()), "CVodeGetEstLocalErrors");
    check(CVodeGetErrWeights(impl->memory, weights.get()), "CVodeGetErrWeights");
    const auto e = local(errors.get()), w = local(weights.get());
    ErrorPeak peak{};
    for (size_t i = 0; i < e.size(); ++i)
    {
        const double weighted = std::abs(e[i] * w[i]);
        if (weighted > peak.weighted)
            peak = {i, e[i], weighted};
    }
    return peak;
}

void CvodeIntegrator::set_max_step(double limit)
{
    if (!(limit > 0.) || !std::isfinite(limit))
        throw std::invalid_argument("CVODE max_step must be finite and positive");
    // CVodeSetMaxStep alone does not shorten an already proposed step.
    // Enforce a lowered ceiling immediately, even after a long interval.
    if (impl->time > 0. && limit < impl->max_step)
        check(CVodeSetStopTime(impl->memory, impl->time + limit), "CVodeSetStopTime");
    impl->max_step = limit;
    check(CVodeSetMaxStep(impl->memory, limit), "CVodeSetMaxStep");
}

CvodeIntegrator::Statistics CvodeIntegrator::statistics() const
{
    Statistics stats;
    auto mem = impl->memory;
    check(CVodeGetNumSteps(mem, &stats.steps), "CVodeGetNumSteps");
    check(CVodeGetNumRhsEvals(mem, &stats.rhs_evaluations), "CVodeGetNumRhsEvals");
    check(CVodeGetNumErrTestFails(mem, &stats.error_failures), "CVodeGetNumErrTestFails");
    check(CVodeGetNonlinSolvStats(mem, &stats.nonlinear_iterations, &stats.nonlinear_failures),
          "CVodeGetNonlinSolvStats");
    check(CVodeGetNumLinConvFails(mem, &stats.linear_failures), "CVodeGetNumLinConvFails");
    check(CVodeGetNumStepSolveFails(mem, &stats.step_solve_failures), "CVodeGetNumStepSolveFails");
    if (impl->project)
        check(CVodeGetNumProjFails(mem, &stats.projection_failures), "CVodeGetNumProjFails");
    check(CVodeGetLastOrder(mem, &stats.last_order), "CVodeGetLastOrder");
    check(CVodeGetLastStep(mem, &stats.last_step), "CVodeGetLastStep");
    check(CVodeGetCurrentStep(mem, &stats.next_step), "CVodeGetCurrentStep");
    stats.first_order_projection_failures = impl->first_order_projection_failures;
    stats.defect_corrections = impl->defect_corrections;
    // These rate evaluations happen inside the application linear solver.
    stats.rhs_evaluations += stats.defect_corrections;
    return stats;
}
} // namespace math
