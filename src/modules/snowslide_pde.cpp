// SPDX-License-Identifier: GPL-3.0-or-later
#include "snowslide_pde.hpp"
#include "snow_redistribution.hpp"

#include <chrono>
#include <fmt/format.h>
#include <string_view>

REGISTER_MODULE_CPP(snowslide_pde);

namespace
{
using Clock = std::chrono::steady_clock;
// Volume diagnostics consumed by the snow column, including the pending increment on restart.
constexpr std::array coupling = {"delta_avalanche_mass", "delta_avalanche_snowdepth", "delta_avalanche_mass_sum",
                                 "delta_avalanche_snowdepth_sum"};
constexpr uint64_t field_key(std::string_view name) { return xxh64::hash(name.data(), name.size()); }
constexpr auto mobile_key = field_key("snowslide_pde_mobile");
constexpr auto head_key = field_key("snowslide_pde_head");
constexpr auto gx_key = field_key("snowslide_pde_gradient_x");
constexpr auto gy_key = field_key("snowslide_pde_gradient_y");

double global_max(mesh& domain, double value)
{
#ifdef USE_MPI
    return boost::mpi::all_reduce(domain->_comm_world, value, boost::mpi::maximum<double>());
#else
    return value;
#endif
}

double global_sum(mesh& domain, double value)
{
#ifdef USE_MPI
    return boost::mpi::all_reduce(domain->_comm_world, value, std::plus<double>());
#else
    return value;
#endif
}

struct XY
{
    double x, y;
};

template <class P, class Q> XY displacement(P a, Q b, bool geographic, double latitude)
{
    double dx = b.x() - a.x();
    double dy = b.y() - a.y();
    if (geographic)
    {
        constexpr double rad = std::numbers::pi / 180;
        constexpr double metres = 6378137.0 * rad; // same radius as math::gis::distance_latlong
        dx = std::remainder(dx, 360.0) * metres * std::cos(latitude * rad);
        dy *= metres;
    }
    return {dx, dy};
}
} // namespace

snowslide_pde::snowslide_pde(config_file cfg) : module_base("snowslide_pde", parallel::domain, cfg)
{
    const auto name = cfg.get<std::string>("release_profile", "bernhardt_schulz_2010");
    if (name == "bernhardt_schulz_2010")
        profile = snowslide::Profile::bernhardt_schulz;
    else if (name == "chm_vionnet_2021")
        profile = snowslide::Profile::chm_vionnet;
    else
        CHM_THROW_EXCEPTION(module_error, "Unknown snowslide_pde release_profile: " + name);

    mobility = cfg.get("mobility_length_m", 150.0);
    mobile_density = cfg.get("mobile_density", 300.0);
    deposit_density = cfg.get("deposit_density", snow_redistribution::default_deposit_density);
    const auto density_mode = cfg.get<std::string>("deposit_density_mode", "constant");
    wet_dry = density_mode == "wet_dry";
    if (!wet_dry && density_mode != "constant")
        CHM_THROW_EXCEPTION(module_error, "Unknown snowslide_pde deposit_density_mode: " + density_mode);
    dry_density = cfg.get("dry_deposit_density", 350.);
    wet_density = cfg.get("wet_deposit_density", 500.);
    if (wet_dry)
        optional("Sliq[0]");
    multiplier = cfg.get("avalache_mult", 3178.4);
    exponent = cfg.get("avalache_pow", -1.998);
    max_step = cfg.get("event_step", 0.25);
    min_step = cfg.get("min_event_step", 1e-5);
    adaptive = cfg.get("adaptive", true);
    abs_tol = cfg.get("event_abs_tol", 0.1);
    rel_tol = cfg.get("event_rel_tol", 0.01);
    tail_abs_tol = cfg.get("event_tail_abs_tol", abs_tol);
    if (cfg.get("log_timing", false))
        timing.emplace();
    for (double v : {mobility, mobile_density, deposit_density, dry_density, wet_density, multiplier, max_step,
                     min_step, abs_tol, rel_tol})
        if (!std::isfinite(v) || v <= 0)
            CHM_THROW_EXCEPTION(module_error, "snowslide_pde requires finite positive transport and step parameters");
    if (!std::isfinite(exponent) || min_step > max_step)
        CHM_THROW_EXCEPTION(module_error, "Invalid snowslide_pde exponent or event step bounds");
    if (!std::isfinite(tail_abs_tol) || tail_abs_tol < 0)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde event_tail_abs_tol must be finite and nonnegative");

    conflicts("snow_slide");
    for (auto key : {"swe", "snowdepthavg", "snowdepthavg_vert"})
        depends(key, SpatialType::neighbor);
    reserve_drift_erosion = cfg.get("reserve_drift_erosion", false);
    if (reserve_drift_erosion)
        depends("drift_mass");
    optional("crocus_pending_snow");
    for (auto key : coupling)
        provides(key);
    for (auto key : snow_redistribution::gross_fields)
        provides(key);
    for (auto key : {"maxDepth", "avalanche_export_volume", "snowslide_pde_mobile", "snowslide_pde_head",
                     "snowslide_pde_gradient_x", "snowslide_pde_gradient_y"})
        provides(key);
}

void snowslide_pde::init(mesh& domain)
{
    const bool geographic = domain->is_geographic();
    const size_t count = domain->size_local_faces();
    cells.resize(count);
    residual_rows.resize(count);
    bool invalid = false;
    min_land_area = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < count; ++i)
    {
        auto f = domain->face(i);
        auto& c = cells[i];
        c.area = f->get_area();
        c.slope = f->slope();
        c.cosine = std::max(0.001, std::cos(c.slope));
        c.water = is_water(f);
        if (!c.water)
            min_land_area = std::min(min_land_area, c.area);
        c.vegetation = 0.0;
        if (!c.water && profile == snowslide::Profile::bernhardt_schulz)
        {
            const auto landcover = f->has_parameter("landcover"_s)
                                       ? "landcover." + std::to_string(static_cast<int>(f->parameter("landcover"_s)))
                                       : std::string{};
            if (f->has_parameter("snow_holding_depth"_s))
                c.vegetation = f->parameter("snow_holding_depth"_s);
            else if (auto value = global_param->parameters.get_optional<double>(landcover + ".snow_holding_depth"))
                c.vegetation = *value;
            else if (f->has_parameter("CanopyHeight"_s))
                c.vegetation = f->parameter("CanopyHeight"_s);
            else if (!landcover.empty())
                c.vegetation = global_param->parameters.get(landcover + ".CanopyHeight", 0.0);
        }
        else if (!c.water && f->has_vegetation())
            c.vegetation = f->veg_attribute("CanopyHeight");
        c.outlet = f->has_parameter("snowslide_outlet"_s) && f->parameter("snowslide_outlet"_s) > 0;
        invalid |= !(c.area > 0 && std::isfinite(c.area) && std::isfinite(c.slope) && c.vegetation >= 0 &&
                     std::isfinite(c.vegetation)) ||
                   (geographic && !f->has_parameter("area"_s));
        for (int j = 0; j < 3; ++j)
        {
            auto n = f->neighbor(j);
            const auto [a, b] = f->edge_vertexes(j);
            const double lat = (a.y() + b.y()) * 0.5;
            const auto tangent = displacement(a, b, geographic, lat);
            const auto to_a = displacement(f->center(), a, geographic, lat);
            const auto to_b = displacement(f->center(), b, geographic, lat);
            const XY delta = n != nullptr ? displacement(f->center(), n->center(), geographic, lat)
                                          : XY{(to_a.x + to_b.x) * 0.5, (to_a.y + to_b.y) * 0.5};
            auto& e = c.edges[j];
            e.dx = delta.x;
            e.dy = delta.y;
            e.length = std::hypot(tangent.x, tangent.y);
            e.nx = tangent.y / e.length;
            e.ny = -tangent.x / e.length;
            if (e.nx * e.dx + e.ny * e.dy < 0)
            {
                e.nx = -e.nx;
                e.ny = -e.ny;
            }
            e.normal_distance = e.nx * e.dx + e.ny * e.dy;
            invalid |= !(e.normal_distance > 0 && std::isfinite(e.normal_distance));
        }
        for (auto key : coupling)
            (*f)[key] = 0.0;
        (*f)["avalanche_release_swe"_s] = (*f)["avalanche_deposit_swe"_s] = 0.;
        (*f)["avalanche_deposit_density"_s] = deposit_density;
    }
    if (global_max(domain, invalid) > 0)
        CHM_THROW_EXCEPTION(module_error, "Invalid snowslide_pde mesh geometry or holding depth");
#ifdef USE_MPI
    min_land_area = boost::mpi::all_reduce(domain->_comm_world, min_land_area, boost::mpi::minimum<double>());
#endif
    if (!std::isfinite(min_land_area)) // All faces are water.
        min_land_area = 0;
    problem = std::make_unique<math::LinearAlgebra::NearestNeighborProblem>(domain, 1);
}

void snowslide_pde::exchange_halo(mesh& domain, std::initializer_list<uint64_t> fields)
{
    const auto start = timing ? Clock::now() : Clock::time_point{};
    domain->ghost_neighbors_communicate_variables(fields);
    if (timing)
        timing->halo_seconds += std::chrono::duration<double>(Clock::now() - start).count();
}

double snowslide_pde::residual(mesh& domain, const Field& initial, const std::vector<double>& trial, double step)
{
    if (timing)
        ++timing->residuals;
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto f = domain->face(i);
        const auto& c = cells[i];
        // A negative halo value marks a no-flux water face.
        (*f)[mobile_key] = c.water ? -1.0 : trial[i];
        (*f)[head_key] = f->center().z() + c.source.vertical_left +
                         initial[i].deposited / (c.deposit_density * c.cosine) + trial[i] / mobile_density;
    }
    exchange_halo(domain, {mobile_key, head_key});

    // Weighted least-squares gradient; a lone neighbour resolves just the along-centre component.
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto f = domain->face(i);
        double xx = 0, xy = 0, yy = 0, bx = 0, by = 0;
        for (int j = 0; j < 3; ++j)
        {
            auto n = f->neighbor(j);
            if (n == nullptr || (*n)[mobile_key] < 0)
                continue;
            const auto& e = cells[i].edges[j];
            const double w = 1.0 / (e.dx * e.dx + e.dy * e.dy);
            const double dh = (*n)[head_key] - (*f)[head_key];
            xx += w * e.dx * e.dx;
            xy += w * e.dx * e.dy;
            yy += w * e.dy * e.dy;
            bx += w * e.dx * dh;
            by += w * e.dy * dh;
        }
        const double det = xx * yy - xy * xy;
        const double trace = xx + yy;
        if (det > 1e-12 * trace * trace)
        {
            (*f)[gx_key] = (yy * bx - xy * by) / det;
            (*f)[gy_key] = (xx * by - xy * bx) / det;
        }
        else
        {
            (*f)[gx_key] = trace > 0 ? bx / trace : 0.0;
            (*f)[gy_key] = trace > 0 ? by / trace : 0.0;
        }
    }
    exchange_halo(domain, {gx_key, gy_key});

    double worst = 0;
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto f = domain->face(i);
        const auto& c = cells[i];
        auto& row = residual_rows[i];
        row = {};
        row.diagonal = c.area;
        double net = 0;
        for (int j = 0; j < 3; ++j)
        {
            const auto& e = c.edges[j];
            auto n = f->neighbor(j);
            if (c.water || (n != nullptr && (*n)[mobile_key] < 0))
                continue;
            if (n == nullptr)
            {
                if (c.outlet)
                {
                    const double speed =
                        mobility * e.length * std::max(0.0, -((*f)[gx_key] * e.nx + (*f)[gy_key] * e.ny));
                    row.export_rate += speed * trial[i] / c.area;
                    row.diagonal += step * speed;
                    row.outflow |= speed > 0;
                }
                continue;
            }
            const double gx = 0.5 * ((*f)[gx_key] + (*n)[gx_key]);
            const double gy = 0.5 * ((*f)[gy_key] + (*n)[gy_key]);
            const double drop = (*f)[head_key] - (*n)[head_key];
            const double skew = gx * (e.dx - e.normal_distance * e.nx) + gy * (e.dy - e.normal_distance * e.ny);
            // Bound the reconstructed normal slope by the resolved gradient magnitude.
            const double limit =
                e.normal_distance * std::max(std::hypot(gx, gy), std::abs(drop) / std::hypot(e.dx, e.dy));
            const double corrected = std::clamp(drop + skew, -limit, limit);
            const auto flux = snowslide::edge_flux(trial[i], (*n)[mobile_key], corrected,
                                                   mobility * e.length / e.normal_distance, mobile_density);
            net += flux.value;
            row.outflow |= corrected > 0;
            row.diagonal += step * flux.donor_derivative;
            row.off_diagonal[j] = step * flux.neighbour_derivative;
        }
        row.swe = (trial[i] - initial[i].mobile) + step * (net / c.area + row.export_rate);
        worst = std::max(worst, std::isfinite(row.swe) ? std::abs(row.swe) : std::numeric_limits<double>::infinity());
    }
    return global_max(domain, worst);
}

void snowslide_pde::assemble_jacobian(mesh& domain)
{
    problem->zeroSystem();
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto f = domain->face(i);
        const auto& row = residual_rows[i];
        for (int j = 0; j < 3; ++j)
            if (row.off_diagonal[j] != 0.)
                problem->matrixSumIntoGlobalValues(f->cell_global_id, f->neighbor(j)->cell_global_id,
                                                   row.off_diagonal[j]);
        problem->matrixReplaceGlobalValues(f->cell_global_id, f->cell_global_id, row.diagonal);
        problem->rhsSumIntoGlobalValue(f->cell_global_id, -cells[i].area * row.swe);
    }
}

bool snowslide_pde::advance(mesh& domain, Field& state, double step)
{
    std::vector<double> trial(state.size()), candidate(state.size());
    for (size_t i = 0; i < state.size(); ++i)
        trial[i] = state[i].mobile;

    constexpr double newton_tol = 1e-9; // residual in kg/m2, independent of the event error tolerance
    double norm = residual(domain, state, trial, step);
    for (int iteration = 0; iteration < 30; ++iteration)
    {
        if (norm <= newton_tol)
        {
            // Recover the accepted inventory from the common edge fluxes. This prevents Krylov
            // residuals from accumulating as a distributed mass source over many substeps.
            bool invalid = false;
            for (size_t i = 0; i < state.size(); ++i)
                invalid |= trial[i] - residual_rows[i].swe < -newton_tol;
            if (global_max(domain, invalid) > 0)
                return false;
            for (size_t i = 0; i < state.size(); ++i)
            {
                const auto& row = residual_rows[i];
                const double transported = std::max(0.0, trial[i] - row.swe);
                const double settled = snowslide::deposit(
                    transported, step, cells[i].source.capacity_left - state[i].deposited, row.outflow);
                state[i].mobile = transported - settled;
                state[i].deposited += settled;
                state[i].exported += step * row.export_rate;
            }
            return true;
        }
        if (!std::isfinite(norm))
            return false;
        assemble_jacobian(domain);
        if (timing)
            ++timing->linear_solves;
        const auto result = problem->Solve(false, timing ? &timing->ilut_seconds : nullptr);
        if (global_max(domain, !result.converged) > 0)
            return false;
        const auto update = problem->getSolutionView();
        bool accepted = false;
        for (double damping = 1.0; damping >= 1.0 / 4096.0; damping *= 0.5)
        {
            bool invalid = false;
            for (size_t i = 0; i < state.size(); ++i)
            {
                candidate[i] = trial[i] + damping * update[domain->face(i)->cell_local_id];
                invalid |= !std::isfinite(candidate[i]) || candidate[i] < -newton_tol;
                candidate[i] = std::max(0.0, candidate[i]);
            }
            if (global_max(domain, invalid) > 0)
                continue;
            const double candidate_norm = residual(domain, state, candidate, step);
            if (candidate_norm < norm)
            {
                // The cached rows already correspond to the accepted candidate.
                norm = candidate_norm;
                trial.swap(candidate);
                accepted = true;
                break;
            }
        }
        if (!accepted)
            return false;
    }
    return false;
}

void snowslide_pde::run(mesh& domain)
{
    const auto start = timing ? Clock::now() : Clock::time_point{};
    if (timing)
        timing.emplace();
    Field state(cells.size());
    double released = 0;
    bool invalid = false;
    const bool use_liquid = wet_dry && has_optional("Sliq[0]");
    const bool has_pending_snow = has_optional("crocus_pending_snow");
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto f = domain->face(i);
        auto& c = cells[i];
        double swe = (*f)["swe"_s];
        double normal = (*f)["snowdepthavg"_s];
        double vertical = (*f)["snowdepthavg_vert"_s];
        // CHM may call redistribution before the snow column publishes its first state.
        if (c.water || swe == 0 || (global_param->first_time_step && is_nan(swe)))
            swe = normal = vertical = 0;
        // Crocus counts unlayered snowfall in SWE. A trace-only face can still receive deposits.
        else if (has_pending_snow && normal == 0 && vertical == 0 && swe > 0 && std::isfinite(swe) &&
                 swe == (*f)["crocus_pending_snow"_s])
            swe = 0;
        if (!std::isfinite(swe) || swe < 0 || !std::isfinite(normal) || !std::isfinite(vertical) ||
            (swe > 0 && (normal <= 0 || vertical <= 0)))
        {
            invalid = true;
            continue;
        }
        c.deposit_density = deposit_density;
        if (use_liquid && swe > 0 && normal > 0)
        {
            const double liquid = (*f)["Sliq[0]"_s]; // previous column state, kg/m² in the top layer
            if (std::isfinite(liquid) && liquid >= 0)
                c.deposit_density = liquid > 0 ? wet_density : dry_density;
        }
        if (reserve_drift_erosion && swe > 0)
        {
            const double drift = (*f)["drift_mass"_s]; // kg/m² per CHM step, numerically equal to mm SWE
            if (!is_nan(drift))
                snowslide::reserve_wind_erosion(drift, swe, normal, vertical);
        }
        c.source = snowslide::release(profile, c.slope, c.vegetation, multiplier, exponent, swe, normal, vertical,
                                      c.deposit_density);
        state[i].mobile = c.source.mass;
        released += c.area * c.source.mass;
    }
    if (global_max(domain, invalid) > 0)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde received inconsistent SWE or snow depth");
    released = global_sum(domain, released);
    // Even if every remaining kilogram reached the smallest land face, its additional
    // deposit could be at most remaining / min_land_area mm SWE for this event.
    const double target_mass = std::max(released * 1e-8, tail_abs_tol * min_land_area);
    double remaining = released, step = max_step;
    double event_time = 0;
    size_t accepted_steps = 0, rejected_steps = 0, steps_at_cap = 0, step_99_99 = 0;
    const auto event_status = [&]
    {
        return fmt::format("event_time={:.6g} next_step={:.6g} cap_fraction={:.4f} step_99_99={} "
                           "released_kg={:.9g} remaining_kg={:.9g} target_kg={:.9g}",
                           event_time, step, accepted_steps ? static_cast<double>(steps_at_cap) / accepted_steps : 0.,
                           step_99_99, released, remaining, target_mass);
    };
    while (released > 0 && (accepted_steps == 0 || remaining > target_mass))
    {
        const auto attempts = accepted_steps + rejected_steps;
        if (attempts == 100000)
        {
            double peak = 0;
            for (const auto& s : state)
                peak = std::max(peak, s.mobile);
            peak = global_max(domain, peak);
            CHM_THROW_EXCEPTION(module_error,
                                fmt::format("snowslide_pde event did not settle: accepted={} rejected={} {} "
                                            "peak_mobile_mm={:.9g}",
                                            accepted_steps, rejected_steps, event_status(), peak));
        }
        if (timing && (attempts == 1000 || attempts == 10000))
        {
#ifdef USE_MPI
            if (domain->_comm_world.rank() == 0)
#endif
                SPDLOG_INFO("[snowslide_pde] in progress accepted={} rejected={} {}", accepted_steps, rejected_steps,
                            event_status());
        }
        Field next = state;
        bool ok = advance(domain, next, step);
        double error = 0;
        if (ok && adaptive)
        {
            Field fine = state;
            ok = advance(domain, fine, step * 0.5) && advance(domain, fine, step * 0.5);
            if (ok)
            {
                for (size_t i = 0; i < state.size(); ++i)
                {
                    auto scaled = [&](double a, double b)
                    { return std::abs(a - b) / (abs_tol + rel_tol * std::max(std::abs(a), std::abs(b))); };
                    error = std::max(
                        {error, scaled(next[i].mobile, fine[i].mobile),
                         scaled(next[i].deposited - state[i].deposited, fine[i].deposited - state[i].deposited),
                         scaled(next[i].exported - state[i].exported, fine[i].exported - state[i].exported)});
                }
                error = global_max(domain, error);
                next.swap(fine);
            }
        }
        if (!ok || error > 1.0)
        {
            ++rejected_steps;
            if (step <= min_step)
                CHM_THROW_EXCEPTION(module_error,
                                    fmt::format("snowslide_pde {} at min_event_step: accepted={} rejected={} {}",
                                                ok ? "accuracy check failed" : "implicit advance failed",
                                                accepted_steps, rejected_steps, event_status()));
            step = std::max(min_step, 0.5 * step);
            continue;
        }
        state.swap(next);
        remaining = 0;
        for (size_t i = 0; i < state.size(); ++i)
            remaining += cells[i].area * state[i].mobile;
        remaining = global_sum(domain, remaining);
        ++accepted_steps;
        event_time += step;
        steps_at_cap += step == max_step;
        if (step_99_99 == 0 && remaining <= released * 1e-4)
            step_99_99 = accepted_steps;
        if (adaptive)
            step = std::clamp(step * std::clamp(0.9 / std::sqrt(std::max(1e-12, error)), 0.5, 2.0), min_step, max_step);
    }

    // Settle the tolerance-sized tail in place and check the event before publishing any delta.
    double accounted = 0;
    for (size_t i = 0; i < state.size(); ++i)
    {
        state[i].deposited += state[i].mobile;
        accounted += cells[i].area * (state[i].deposited + state[i].exported);
    }
    const double imbalance = global_sum(domain, accounted) - released;
    if (!std::isfinite(imbalance) || std::abs(imbalance) > 1e-7 * std::max(1.0, released))
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde mass balance failed (kg): " + std::to_string(imbalance));
    for (size_t i = 0; i < state.size(); ++i)
    {
        auto f = domain->face(i);
        const auto& c = cells[i];
        const double mass = c.area * (state[i].deposited - c.source.mass) / 1000.0;
        const double depth = c.area * (state[i].deposited / c.deposit_density - c.source.normal_removed);
        (*f)["maxDepth"_s] = c.source.max_depth;
        (*f)["avalanche_deposit_density"_s] = c.deposit_density;
        (*f)["avalanche_release_swe"_s] = c.source.mass;
        (*f)["avalanche_deposit_swe"_s] = state[i].deposited;
        (*f)["avalanche_export_volume"_s] = c.area * state[i].exported / 1000.0;
        (*f)["delta_avalanche_mass"_s] = mass;
        (*f)["delta_avalanche_snowdepth"_s] = depth;
        (*f)["delta_avalanche_mass_sum"_s] += mass;
        (*f)["delta_avalanche_snowdepth_sum"_s] += depth;
    }
    if (timing)
    {
        const std::array local = {std::chrono::duration<double>(Clock::now() - start).count(), timing->halo_seconds,
                                  timing->ilut_seconds};
        auto maxima = local;
#ifdef USE_MPI
        boost::mpi::reduce(domain->_comm_world, local.data(), 3, maxima.data(), boost::mpi::maximum<double>(), 0);
        if (domain->_comm_world.rank() != 0)
            return;
#endif
        SPDLOG_INFO("[snowslide_pde] accepted={} rejected={} residuals={} linear_solves={} "
                    "max_seconds total={:.6f} halo={:.6f} ilut={:.6f} {}",
                    accepted_steps, rejected_steps, timing->residuals, timing->linear_solves, maxima[0], maxima[1],
                    maxima[2], event_status());
    }
}

void snowslide_pde::checkpoint(mesh& domain, netcdf& file)
{
    const auto save = [&](const char* key)
    {
        const std::string name = std::string("snowslide_pde:") + key;
        file.create_variable1D(name, domain->size_local_faces());
        for (size_t i = 0; i < domain->size_local_faces(); ++i)
            file.put_var1D(name, i, (*domain->face(i))[key]);
    };
    for (auto key : coupling)
        save(key);
    for (auto key : snow_redistribution::gross_fields)
        save(key);
}

void snowslide_pde::load_checkpoint(mesh& domain, netcdf& file)
{
    const auto restore = [&](const char* key)
    {
        const std::string name = std::string("snowslide_pde:") + key;
        for (size_t i = 0; i < domain->size_local_faces(); ++i)
            (*domain->face(i))[key] = file.get_var1D(name, i);
    };
    for (auto key : coupling)
        restore(key);
    if (!file.get_ncfile().getVar("snowslide_pde:avalanche_deposit_density").isNull())
    {
        for (auto key : snow_redistribution::gross_fields)
            restore(key);
    }
    else
    {
        // The next column update can consume the restored net volumes if it precedes the next slide.
        for (size_t i = 0; i < domain->size_local_faces(); ++i)
            for (auto key : snow_redistribution::gross_fields)
                (*domain->face(i))[key] = -9999.;
    }
}
