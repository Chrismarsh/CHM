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
 * run() advances a dimensionless event clock until both the local SWE and remaining mass
 * limits are satisfied. CVODE integrates mobile SWE, total event SWE and export together, updating
 * the surface head as fresh deposits settle or return to flow at unit relaxation rate.
 * The snow column receives the initial release and final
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
    // CHM allocates these halo fields on each owned and ghost face before module init.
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
        // One-hop stencil flag sent with the reconstruction, including across ranks.
        double& active;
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
        double own_scale{1.}, peer_scale{1.}; // bounded donor reconstructions at the current state
    };
    struct Cell
    {
        std::array<Edge, 3> edges;
        double bed{}, area{}, slope{}, cosine{}, vegetation{}, deposit_density{};
        double roundoff_mm{}; // per-component projection limit for this event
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
    // One transport row per owned face. Flux derivatives are area integrated.
    // Export and exchange rates are per unit area and per unit of event time.
    struct CvodeRow
    {
        double export_rate{}, export_speed{}, downhill_grade{}, max_remobilization{};
        double diagonal{};
        std::array<double, 3> off_diagonal{};
        // Freeze gradients in the approximate Newton matrix. If the deposit
        // limits entrainment, only its thickness changes the exit aperture.
        double exposure_slope{}, lift_slope{};
        bool deposit_only{};
        snowslide::ExchangeRate exchange{};
        // Keep one sample for the next Newton iteration at the same trial time.
        double mobile{}, total{};
        double shifted_diagonal{}, shifted_rhs{};
        bool sweep{};
    };
    struct EventTiming
    {
        size_t residuals{}, linear_solves{}, local_sweeps{}, drying_refinements{}, exchange_secants{};
        size_t gmres_iterations{};
        size_t inventory_faces{}, residual_faces{}, sweep_visits{}, solve_attempts{};
        size_t gmres_samples{}, gmres_faces{}, gmres_active_calls{}, buffer_faces{}, graph_builds{}, buffered_count{};
        double sweeps_seconds{}, probe_seconds{};
        std::vector<unsigned char> buffered;
        int gmres_max_iterations{};
        double residual_seconds{}, halo_seconds{}, linear_halo_seconds{}, linear_seconds{}, ilut_seconds{},
            gmres_seconds{};
    };
    using Field = std::vector<State>;
    // Indices always refer to the full, fixed CHM partition. Only work lists change.
    std::vector<size_t> rate_faces, sweep_faces;
    std::vector<std::array<double, 2>> head_gradients;
    bool first_rates{};
    void reconstruct_mobile(mesh& domain);
    void expand_sweeps(size_t expanded);
    void sample_graph(mesh& domain);
    std::string work_status(mesh& domain) const;
    void update_lateral_mobility(mesh& domain);
    void fit_head_gradients(mesh& domain);
    // Both passes set row.downhill_grade. Only transport needs the net interior
    // outflow, export rate and derivatives, so omit them when screening releases.
    template <bool transport> double evaluate_edges(size_t i, CvodeRow& row) const;
    double initialize_release(mesh& domain, Field& state);
    void exchange_halo(mesh& domain, std::initializer_list<uint64_t> fields);
    double cvode_abs_tol{}, cvode_rel_tol{};
    int cvode_max_order{};
    std::vector<CvodeRow> cvode_rows;
    void cvode_rates(mesh& domain, std::span<const double> y, std::span<double> rates, bool same_trial);
    struct ProjectionStats;
    bool cvode_project(std::span<const double> y, std::span<double> correction, ProjectionStats& stats) const;
    bool cvode_solve(mesh& domain, double gamma, std::span<const double> y, std::span<const double> rhs,
                     std::span<double> correction);
    std::vector<Cell> cells;
    std::vector<std::array<LateralEdge, 3>> lateral_edges;
    std::vector<Surface> surfaces;
    std::optional<EventTiming> timing;
    std::unique_ptr<math::LinearAlgebra::NearestNeighborProblem> problem;
    snowslide::Profile profile;
    double mobility, lateral_mobility, shelter_length, mobile_density, deposit_density, dry_density, wet_density;
    double multiplier, exponent;
    double max_step;
    std::optional<double> tail_max_step;
    double tail_abs_tol, tail_rel_tol{0.};
    bool reserve_drift_erosion, wet_dry;
};
