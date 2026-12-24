// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "LinearAlgebra.hpp"
#include "module_base.hpp"
#include "snowslide_physics.hpp"

#include <limits>
#include <optional>
#include <span>

/** \ingroup modules snow
 * Once per CHM timestep each eligible face releases the portion of its excess SWE
 * exposed by downhill relief on the intact snow surface.
 * run() advances a dimensionless event clock until the remaining mobile mass meets the stopping
 * criterion. The default advance() solves for mobile SWE at the end of transport,
 * then exchanges it with this event's fresh deposits at unit relaxation rate. The optional
 * CVODE integrator solves both processes together at the same rate and recomputes the head
 * from the coupled state. The snow column receives the initial release and final
 * deposit once the event is complete. Initially sheltered snow stays in the original column.
 *
 * With mobile SWE m and stationary surface elevation B, the flux is -m K grad(B + m/rho).
 * K has mobility_length_m (ell) along grad(B) and lateral_mobility_length_m across it.
 * The latter defaults to ell, recovering isotropic spreading with diffusivity ell * m/rho.
 * On uniform grade g with negligible mobile-depth gradients and unrestricted settling,
 * ell * g is the horizontal e-folding travel distance. See docs/snowslide_pde.rst for calibration.
 */
class snowslide_pde : public module_base
{
    REGISTER_MODULE_HPP(snowslide_pde);

  public:
    explicit snowslide_pde(config_file cfg);
    void init(mesh& domain) override;
    void run(mesh& domain) override;
    void checkpoint(mesh& domain, netcdf& file) override;
    void load_checkpoint(mesh& domain, netcdf& file) override;

  private:
    // CHM allocates these four halo fields on each owned and ghost face before module init.
    struct Surface
    {
        size_t global_id;
        // Land with zero mobile SWE can still have a stationary snowpack and can receive a slide.
        // A negative mobile value identifies a water face to every rank sharing this stencil.
        double& mobile;
        double& head;
        // These paired halo fields first carry the limited SWE gradient for the edge reconstruction.
        // Anisotropic runs reuse them for the stationary gradient. Each residual then
        // fills them with the current head gradient before evaluating fluxes.
        double& gx;
        double& gy;
        // Local copies of the previous head fit let each rank check its owned and ghost faces for reuse.
        double last_gx{}, last_gy{};
        bool was_dry{}, unchanged_dry{};
    };
    static constexpr size_t exterior = std::numeric_limits<size_t>::max();
    // neighbour indexes surfaces, which includes ghost faces. The exterior sentinel marks a domain edge.
    struct Edge
    {
        size_t neighbour = exterior;
        double grad_x{}, grad_y{}; // least-squares weights for the neighbour's head difference
        double offset_x{}, offset_y{}, distance{}, normal_distance{}, transmissibility{};
        double nx{}, ny{}, peer_weight{};     // outward unit normal and neighbour's gradient interpolation weight
        double bed_skew{};                    // terrain correction along the edge, in metres
        double mid_x{}, mid_y{};              // centre-to-edge-midpoint vector (m)
        double own_scale{1.}, peer_scale{1.}; // bounded donor reconstructions for this substep
    };
    struct Cell
    {
        std::array<Edge, 3> edges;
        double bed{}, area{}, slope{}, cosine{}, vegetation{}, deposit_density{};
        bool outlet{}, water{};
        snowslide::Release source{};
    };
    // Allocated only for unequal mobilities. The tangential bed correction is fixed by
    // the mesh. The projection changes with the stationary surface after each deposit.
    struct LateralEdge
    {
        double bed_tangent{};
        snowslide::LateralCorrection correction;
    };
    // One owned face. Fresh deposits can remobilize during the event. Only export is cumulative.
    struct State
    {
        double mobile{}, deposited{}, exported{}; // kg/m2
    };
    // swe is the transport imbalance per unit plan area (kg/m²). The matrix stores approximate
    // derivatives of the area-integrated imbalance. export_rate is outward SWE per unit event time.
    struct ResidualRow
    {
        double swe{}, export_rate{}, diagonal{};
        std::array<double, 3> off_diagonal{};
        double downhill_grade{};     // accessible downhill head gradient, m/m
        double max_remobilization{}; // kg/m² of fresh deposit that can return to flow this interval
    };
    struct EventTiming
    {
        size_t residuals{}, linear_solves{}, diagonal_sweeps{}, local_sweeps{};
        size_t gmres_iterations{};
        // Count tail implicit advances entering GMRES once, classified by the local sweep exit.
        size_t tail_gmres_stalled{}, tail_gmres_slow{}, tail_gmres_limit{};
        int gmres_max_iterations{};
        double residual_seconds{}, defect_reduce_seconds{}, halo_seconds{}, linear_halo_seconds{}, linear_seconds{},
            ilut_seconds{}, gmres_seconds{};
    };
    using Field = std::vector<State>;
    // new_substep reconstructs the donor profiles. shared_start is the first half step taken from
    // the same state as the full step, so it reuses those profiles. Both starts rebuild the rows
    // because the time interval enters the Jacobian. iterate evaluates another SWE trial at fixed step.
    enum class ResidualStage
    {
        iterate,
        new_substep,
        shared_start
    };
    // Returns the maximum transport defect (mm SWE) over all ranks and leaves the
    // flux diagnostics and approximate Jacobian rows valid at the supplied trial state.
    double residual(mesh& domain, const Field& initial, const std::vector<double>& trial, double step,
                    double undershoot_weight, ResidualStage stage = ResidualStage::iterate);
    void reconstruct_mobile(mesh& domain);
    void update_lateral_mobility(mesh& domain);
    void fit_head_gradients(mesh& domain);
    // Both passes set row.downhill_grade. Only transport needs the net interior
    // outflow, export rate and derivatives, so omit them when screening releases.
    template <bool transport, bool continuous = false>
    double evaluate_edges(size_t i, double step, double relaxed_scale, auto& row) const;
    double initialize_release(mesh& domain, Field& state);
    void assemble_jacobian();
    void exchange_halo(mesh& domain, std::initializer_list<uint64_t> fields);
    // Advance transport and then reversible exchange. Only a converged solve updates state.
    bool advance(mesh& domain, Field& state, double step, double balance_tol, bool tail,
                 ResidualStage start = ResidualStage::new_substep);
    bool use_cvode = false;
#ifdef CHM_USE_SUNDIALS
    double cvode_abs_tol{}, cvode_rel_tol{};
    int cvode_max_order{};
    struct CvodeRow : ResidualRow
    {
        // Frozen-gradient sensitivities for the coupled CVODE Newton solve.
        double export_speed{}, exposure_slope{}, lift_slope{}, shifted_diagonal{};
        bool deposit_only{};
        snowslide::ExchangeRate exchange{};
    };
    std::vector<CvodeRow> cvode_rows;
    void cvode_rates(mesh& domain, std::span<const double> y, std::span<double> rates);
    bool cvode_project(std::span<const double> y, std::span<double> correction) const;
    bool cvode_solve(mesh& domain, double gamma, std::span<const double> rhs, std::span<double> correction);
#endif
    std::vector<Cell> cells;
    std::vector<std::array<LateralEdge, 3>> lateral_edges;
    std::vector<Surface> surfaces;
    std::vector<double> trial, candidate;
    // Allocated on demand for a mass-weighted tail solve. Empty selects a uniform balance tolerance.
    std::vector<double> tail_weights;
    std::vector<ResidualRow> residual_rows;
    std::optional<EventTiming> timing;
    std::unique_ptr<math::LinearAlgebra::NearestNeighborProblem> problem;
    snowslide::Profile profile;
    double mobility, lateral_mobility, shelter_length, mobile_density, deposit_density, dry_density, wet_density;
    double multiplier, exponent;
    double max_step, min_step, abs_tol, rel_tol, active_transport_tol, tail_transport_tol;
    std::optional<double> tail_max_step;
    double tail_abs_tol, tail_rel_tol{0.}, min_land_area{};
    bool adaptive, batch_tail_sweeps, reserve_drift_erosion, wet_dry;
};
