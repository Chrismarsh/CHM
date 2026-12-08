// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include "LinearAlgebra.hpp"
#include "module_base.hpp"
#include "snowslide_physics.hpp"

#include <limits>
#include <optional>

/** \ingroup modules snow
 * Once per CHM timestep each eligible face releases the SWE above its holding threshold.
 * The event transports and settles that inventory on a dimensionless clock until its remaining
 * mobile mass meets the stopping criterion. The column receives the gross release and deposit.
 *
 * With mobile SWE m, stationary surface elevation B and mobile density rho, the flux is
 * -ell * m * grad(B) - (ell * m/rho) * grad(m). The first term carries snow downslope.
 * The second spreads mobile snow with effective diffusivity ell * m/rho (m² per unit event time).
 * Both scale with mobility_length_m (ell).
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
        double& mobile;
        double& head;
        double& gx;
        double& gy;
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
    // One owned face. Deposited and exported SWE accumulate from the start of this event.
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
        double downhill_grade{}; // accessible downhill head gradient, m/m
    };
    struct EventTiming
    {
        size_t residuals{}, linear_solves{}, diagonal_sweeps{}, local_sweeps{};
        double halo_seconds{}, ilut_seconds{};
    };
    using Field = std::vector<State>;
    enum class ResidualStage
    {
        iterate,
        new_substep,
        shared_start
    };
    // Each evaluation replaces the flux diagnostics and Jacobian coefficients for the trial state.
    double residual(mesh& domain, const Field& initial, const std::vector<double>& trial, double step,
                    ResidualStage stage = ResidualStage::iterate);
    void reconstruct_mobile(mesh& domain);
    void assemble_jacobian();
    void exchange_halo(mesh& domain, std::initializer_list<uint64_t> fields);
    // Advance transport and then settling over one event interval. Only a converged solve updates state.
    bool advance(mesh& domain, Field& state, double step, ResidualStage start = ResidualStage::new_substep);
    std::vector<Cell> cells;
    std::vector<Surface> surfaces;
    std::vector<double> trial, candidate;
    std::vector<ResidualRow> residual_rows;
    std::optional<EventTiming> timing;
    std::unique_ptr<math::LinearAlgebra::NearestNeighborProblem> problem;
    snowslide::Profile profile;
    double mobility, shelter_length, mobile_density, deposit_density, dry_density, wet_density, multiplier, exponent;
    double max_step, min_step, abs_tol, rel_tol;
    std::optional<double> tail_max_step;
    double tail_abs_tol, tail_rel_tol{1e-8}, min_land_area{};
    bool adaptive, reserve_drift_erosion, wet_dry;
};
