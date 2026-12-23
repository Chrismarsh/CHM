// SPDX-License-Identifier: GPL-3.0-or-later
#include "snowslide_pde.hpp"
#include "snow_redistribution.hpp"

#include <chrono>
#include <fmt/format.h>
#include <string_view>
#include <unordered_map>

REGISTER_MODULE_CPP(snowslide_pde);

namespace
{
using Clock = std::chrono::steady_clock;
constexpr double strict_transport_tol = 1e-9; // mm SWE, also the largest permitted positivity correction
constexpr double milestone_fraction = 1e-4;   // remaining fraction at 99.99% settled or exported

// Integrate the exchange rate at fixed target for tau = 1 event unit.
// expm1 retains precision for short intervals.
double relaxation_fraction(double step) { return -std::expm1(-step); }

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
    lateral_mobility = mobility;
    if (const auto length = cfg.get_child_optional("lateral_mobility_length_m"))
        lateral_mobility = length->get_value<double>(std::numeric_limits<double>::quiet_NaN());
    shelter_length = cfg.get("shelter_length_m", mobility);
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
    // event_step is the first trial interval and the ordinary ceiling on the dimensionless
    // event clock. The CHM timestep determines when a new release is evaluated.
    max_step = cfg.get("event_step", 8.);
    // E8 uses a fixed tail ceiling. Keep the previous automatic growth rule available
    // for slowly draining tracks, and never reduce a larger user-supplied event_step.
    if (const auto cap = cfg.get_child_optional("event_tail_max_step"))
    {
        if (cap->get_value<std::string>() != "auto")
            tail_max_step = cap->get_value<double>(std::numeric_limits<double>::quiet_NaN());
    }
    else
        tail_max_step = std::max(4096., max_step);
    min_step = cfg.get("min_event_step", 1e-5);
    adaptive = cfg.get("adaptive", true);
    batch_tail_sweeps = cfg.get("event_tail_batched_sweeps", true);
    // abs_tol (mm SWE) and rel_tol scale the per-face error in a trial interval.
    // The tail tolerances determine when the event's remaining mass can settle in place.
    abs_tol = cfg.get("event_abs_tol", 2.);
    rel_tol = cfg.get("event_rel_tol", 0.001);
    // An active slide can require thousands of step-doubling comparisons. Allow a separate
    // budget for each implicit solve within those comparisons. Leave four orders of magnitude
    // between the inner defect and the absolute allowance for the full-step/half-step difference.
    const double transport_ceiling = std::max(strict_transport_tol, 1e-4 * abs_tol);
    const auto read_transport_tol = [&](const char* key, double fallback)
    {
        if (const auto tol = cfg.get_child_optional(key))
        {
            const double requested = tol->get_value<double>(std::numeric_limits<double>::quiet_NaN());
            if (!std::isfinite(requested) || requested <= 0.)
                CHM_THROW_EXCEPTION(module_error, fmt::format("snowslide_pde {} must be finite and positive", key));
            return std::min(requested, transport_ceiling);
        }
        return std::min(fallback, transport_ceiling);
    };
    active_transport_tol = read_transport_tol("event_transport_abs_tol", 1e-5);
    tail_transport_tol = read_transport_tol("event_tail_transport_abs_tol", std::min(1e-5, active_transport_tol));
    // Varying the step-doubling tolerance alone must leave the event's stopping mass unchanged.
    tail_abs_tol = cfg.get("event_tail_abs_tol", 5.);
    if (const auto tol = cfg.get_child_optional("event_tail_rel_tol"))
        tail_rel_tol = tol->get_value<double>(std::numeric_limits<double>::quiet_NaN());
    if (cfg.get("log_timing", false))
        timing.emplace();
    for (double v : {mobility, shelter_length, mobile_density, deposit_density, dry_density, wet_density, multiplier,
                     max_step, min_step, abs_tol, rel_tol})
        if (!std::isfinite(v) || v <= 0)
            CHM_THROW_EXCEPTION(module_error, "snowslide_pde requires finite positive transport and step parameters");
    if (!std::isfinite(lateral_mobility / mobility) || lateral_mobility / mobility <= 0.)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde lateral_mobility_length_m must be finite and positive");
    if (!std::isfinite(exponent) || min_step > max_step)
        CHM_THROW_EXCEPTION(module_error, "Invalid snowslide_pde exponent or event step bounds");
    if (tail_max_step && (!std::isfinite(*tail_max_step) || *tail_max_step < max_step))
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde event_tail_max_step must be finite and at least event_step");
    if (!std::isfinite(tail_abs_tol) || tail_abs_tol < 0)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde event_tail_abs_tol must be finite and nonnegative");
    if (!std::isfinite(tail_rel_tol) || tail_rel_tol < 0 || tail_rel_tol >= 1 ||
        (tail_rel_tol == 0 && tail_abs_tol == 0))
        CHM_THROW_EXCEPTION(module_error,
                            "snowslide_pde requires event_tail_rel_tol in [0, 1) and a positive tail tolerance");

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
    cells.assign(count, {});
    if (lateral_mobility != mobility)
        lateral_edges.assign(count, {});
    residual_rows.resize(count);
    surfaces.clear();
    surfaces.reserve(count);
    std::unordered_map<size_t, size_t> ghost_indices;
    const auto add_surface = [&](mesh_elem f)
    { surfaces.push_back({f->cell_global_id, (*f)[mobile_key], (*f)[head_key], (*f)[gx_key], (*f)[gy_key]}); };
    for (size_t i = 0; i < count; ++i)
    {
        auto f = domain->face(i);
        add_surface(f); // owned indices match CHM's local face and event-state order
        cells[i].water = is_water(f);
        surfaces[i].mobile = cells[i].water ? -1. : 0.;
    }
    // Build every stencil using the owner's water mask, including across a partition.
    domain->ghost_neighbors_communicate_variable(mobile_key);
    bool invalid = false;
    min_land_area = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < count; ++i)
    {
        auto f = domain->face(i);
        auto& c = cells[i];
        c.area = f->get_area();
        c.slope = f->slope();
        c.cosine = std::max(0.001, std::cos(c.slope));
        c.bed = f->center().z();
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
        double xx = 0., xy = 0., yy = 0.;
        for (int j = 0; j < 3; ++j)
        {
            auto n = f->neighbor(j);
            const auto [a, b] = f->edge_vertexes(j);
            const double lat = (a.y() + b.y()) * 0.5;
            const auto tangent = displacement(a, b, geographic, lat);
            const auto to_a = displacement(f->center(), a, geographic, lat);
            const auto to_b = displacement(f->center(), b, geographic, lat);
            // Interior fluxes use the two face centres. At the boundary, project the vector
            // from this centre to the edge midpoint onto the outward normal. All lengths are horizontal metres.
            const XY delta = n != nullptr ? displacement(f->center(), n->center(), geographic, lat)
                                          : XY{(to_a.x + to_b.x) * 0.5, (to_a.y + to_b.y) * 0.5};
            auto& e = c.edges[j];
            const double length = std::hypot(tangent.x, tangent.y);
            XY normal{tangent.y / length, -tangent.x / length};
            if (normal.x * delta.x + normal.y * delta.y < 0)
                normal = {-normal.x, -normal.y};
            e.nx = normal.x;
            e.ny = normal.y;
            e.mid_x = 0.5 * (to_a.x + to_b.x);
            e.mid_y = 0.5 * (to_a.y + to_b.y);
            e.normal_distance = normal.x * delta.x + normal.y * delta.y;
            e.distance = std::hypot(delta.x, delta.y);
            invalid |= !(e.normal_distance > 0 && std::isfinite(e.normal_distance));
            // The head drop divided by normal_distance gives a grade (m/m). The shared edge
            // length integrates the flux across the boundary. The same mobility length applies
            // on both sides of a coarse-to-fine transition.
            e.transmissibility = mobility * length / e.normal_distance;
            if (n == nullptr)
            {
                // Extrapolate an exterior head drop from the reconstructed interior gradient.
                e.offset_x = -e.normal_distance * normal.x;
                e.offset_y = -e.normal_distance * normal.y;
                continue;
            }
            e.neighbour = n->cell_local_id;
            if (n->is_ghost)
            {
                const auto [it, inserted] = ghost_indices.try_emplace(n->cell_global_id, surfaces.size());
                if (inserted)
                    add_surface(n);
                e.neighbour = it->second;
            }
            // Retain the tangential part of the centre displacement so the flux can remove
            // its contribution to the head difference on a nonorthogonal triangle pair.
            e.offset_x = delta.x - e.normal_distance * normal.x;
            e.offset_y = delta.y - e.normal_distance * normal.y;
            // The two terrain planes have exactly the same slope along their shared edge,
            // including at a break in grade. Compute that part of the skew correction directly.
            const double dz = f->vertex(domain->cw(j))->point().z() - f->vertex(domain->ccw(j))->point().z();
            e.bed_skew = dz * (tangent.x * e.offset_x + tangent.y * e.offset_y) / (length * length);
            // Use t = (-ny, nx) consistently on both sides. Unlike bed_skew this
            // component is needed even when the centre line is normal to the edge.
            if (!lateral_edges.empty())
                lateral_edges[i][j].bed_tangent = dz * (tangent.y * e.nx - tangent.x * e.ny) / (length * length);
            e.peer_weight = (e.mid_x * e.nx + e.mid_y * e.ny) / e.normal_distance;
            if (surfaces[e.neighbour].mobile < 0)
                continue;
            // Fit grad(head)·delta to the neighbour's head difference with weight 1/|delta|².
            // This makes each contribution to the 2×2 normal matrix depend on the direction of delta.
            const double w = 1. / (delta.x * delta.x + delta.y * delta.y);
            e.grad_x = w * delta.x;
            e.grad_y = w * delta.y;
            xx += e.grad_x * delta.x;
            xy += e.grad_x * delta.y;
            yy += e.grad_y * delta.y;
        }
        // Apply the fixed least-squares inverse once. Each residual still uses the current heads.
        const double det = xx * yy - xy * xy, trace = xx + yy;
        for (auto& e : c.edges)
        {
            const double wx = e.grad_x, wy = e.grad_y;
            if (det > 1e-12 * trace * trace)
            {
                e.grad_x = (yy * wx - xy * wy) / det;
                e.grad_y = (xx * wy - xy * wx) / det;
            }
            else if (trace > 0.)
            {
                // At a narrow boundary the available neighbours can lie along one line.
                // Fit the resolved slope along that line without dividing by a near-zero determinant.
                e.grad_x /= trace;
                e.grad_y /= trace;
            }
        }
        auto& surface = surfaces[i];
        surface.gx = surface.gy = 0.;
        for (int j = 0; j < 3; ++j)
        {
            const auto& e = c.edges[j];
            if (e.neighbour == exterior || surfaces[e.neighbour].mobile < 0.)
                continue;
            const double dz = f->neighbor(j)->center().z() - c.bed;
            surface.gx += e.grad_x * dz;
            surface.gy += e.grad_y * dz;
        }
        for (auto key : coupling)
            (*f)[key] = 0.0;
        (*f)["avalanche_release_swe"_s] = (*f)["avalanche_deposit_swe"_s] = 0.;
        (*f)["avalanche_deposit_density"_s] = deposit_density;
    }
    if (global_max(domain, invalid) > 0)
        CHM_THROW_EXCEPTION(module_error, "Invalid snowslide_pde mesh geometry or holding depth");
    // The runtime fit to total head already includes the bed. Store measured minus fitted
    // tangential bed relief here. Adding that difference at the edge uses the vertex elevations
    // for terrain while allowing the fitted snow-thickness gradient to evolve.
    domain->ghost_neighbors_communicate_variables({gx_key, gy_key});
    for (size_t i = 0; i < cells.size(); ++i)
        for (size_t j = 0; j < cells[i].edges.size(); ++j)
        {
            auto& e = cells[i].edges[j];
            if (e.neighbour == exterior)
                continue;
            const auto& peer = surfaces[e.neighbour];
            const double gx = (1. - e.peer_weight) * surfaces[i].gx + e.peer_weight * peer.gx;
            const double gy = (1. - e.peer_weight) * surfaces[i].gy + e.peer_weight * peer.gy;
            e.bed_skew -= gx * e.offset_x + gy * e.offset_y;
            if (!lateral_edges.empty())
                lateral_edges[i][j].bed_tangent -= gy * e.nx - gx * e.ny;
        }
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

void snowslide_pde::reconstruct_mobile(mesh& domain)
{
    // Fit a linear mobile-SWE profile to the starting cell means. Limit its three midpoint
    // values to the range of local land-face means (Barth-Jespersen reconstruction).
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto& f = surfaces[i];
        f.gx = f.gy = 0.;
        if (f.mobile <= 0.)
            continue;
        double low = f.mobile, high = f.mobile;
        for (const auto& e : cells[i].edges)
        {
            if (e.neighbour == exterior || surfaces[e.neighbour].mobile < 0.)
                continue;
            const double other = surfaces[e.neighbour].mobile;
            low = std::min(low, other);
            high = std::max(high, other);
            f.gx += e.grad_x * (other - f.mobile);
            f.gy += e.grad_y * (other - f.mobile);
        }
        // Apply one limiter to the whole gradient so the reconstructed plane retains the cell mean.
        double limiter = 1.;
        for (const auto& e : cells[i].edges)
        {
            const double change = f.gx * e.mid_x + f.gy * e.mid_y;
            if (change > 0.)
                limiter = std::min(limiter, (high - f.mobile) / change);
            else if (change < 0.)
            {
                // A positive donor must still drain toward a dry neighbour. Bound its decrease
                // at the edge by the fraction of the centre-to-centre distance that it spans.
                const double floor = e.neighbour != exterior && surfaces[e.neighbour].mobile >= 0.
                                         ? std::max(low, (1. - e.peer_weight) * f.mobile)
                                         : low;
                limiter = std::min(limiter, (floor - f.mobile) / change);
            }
        }
        f.gx *= limiter;
        f.gy *= limiter;
    }
    // Use the owner's limited gradient on either side of a partition. Lag only the normalized
    // profile for this substep. The donor mean and the head remain implicit at every iteration.
    exchange_halo(domain, {gx_key, gy_key});
    const auto scale = [](const Surface& f, double dx, double dy)
    {
        // A face starting dry may fill and supply an outgoing flux during this implicit solve.
        // A unit ratio then uses its current trial mean at the edge.
        if (f.mobile <= 0.)
            return 1.;
        // On a planar triangle the three midpoint values sum to three times the cell mean.
        // Once limited to nonnegative SWE, each edge-to-mean ratio therefore lies in [0, 3].
        return std::clamp(1. + (f.gx * dx + f.gy * dy) / f.mobile, 0., 3.);
    };
    for (size_t i = 0; i < cells.size(); ++i)
        for (auto& e : cells[i].edges)
        {
            e.own_scale = scale(surfaces[i], e.mid_x, e.mid_y);
            if (e.neighbour != exterior)
            {
                // Subtract the centre displacement to evaluate the peer at the same midpoint.
                const double dx = e.mid_x - (e.offset_x + e.normal_distance * e.nx);
                const double dy = e.mid_y - (e.offset_y + e.normal_distance * e.ny);
                e.peer_scale = scale(surfaces[e.neighbour], dx, dy);
            }
        }
}

void snowslide_pde::update_lateral_mobility(mesh& domain)
{
    // Remove the mobile thickness from the exchanged heads. Both owners can then
    // reconstruct the same stationary surface B, including the previous deposit.
    const auto stationary = [&](const Surface& f) { return f.head - f.mobile / mobile_density; };
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto& f = surfaces[i];
        f.gx = f.gy = 0.;
        for (const auto& e : cells[i].edges)
        {
            if (e.neighbour == exterior || surfaces[e.neighbour].mobile < 0.)
                continue;
            const double delta = stationary(surfaces[e.neighbour]) - stationary(f);
            f.gx += e.grad_x * delta;
            f.gy += e.grad_y * delta;
        }
    }
    // Reuse the two gradient slots before the first trial head fit. Only one additional
    // paired halo exchange per new starting state, regardless of the Newton iteration count.
    exchange_halo(domain, {gx_key, gy_key});
    for (size_t i = 0; i < cells.size(); ++i)
    {
        const auto& f = surfaces[i];
        if (cells[i].water)
            continue;
        for (size_t j = 0; j < cells[i].edges.size(); ++j)
        {
            const auto& e = cells[i].edges[j];
            auto& axis = lateral_edges[i][j];
            double gx = f.gx, gy = f.gy;
            double normal = gx * e.nx + gy * e.ny;
            if (e.neighbour != exterior)
            {
                const auto& n = surfaces[e.neighbour];
                if (n.mobile < 0.)
                    continue;
                gx = (1. - e.peer_weight) * f.gx + e.peer_weight * n.gx;
                gy = (1. - e.peer_weight) * f.gy + e.peer_weight * n.gy;
                const double skew = gx * e.offset_x + gy * e.offset_y + e.bed_skew;
                normal = (stationary(n) - stationary(f) - skew) / e.normal_distance;
            }
            const double tangent = gy * e.nx - gx * e.ny + axis.bed_tangent;
            axis.correction = snowslide::lateral_correction(normal, tangent, lateral_mobility / mobility);
        }
    }
}

void snowslide_pde::fit_head_gradients(mesh& domain)
{
    // Each owner now has the neighbouring heads for its gradient fit. Exchange those
    // fitted gradients before evaluating a shared edge so both ranks use the same pair.
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto& f = surfaces[i];
        double gx = 0., gy = 0.;
        for (const auto& e : cells[i].edges)
        {
            if (e.neighbour == exterior || surfaces[e.neighbour].mobile < 0.)
                continue;
            const double dh = surfaces[e.neighbour].head - f.head;
            gx += e.grad_x * dh;
            gy += e.grad_y * dh;
        }
        f.gx = gx;
        f.gy = gy;
    }
    exchange_halo(domain, {gx_key, gy_key});
}

// At release all snow is stationary, so the head gradient lies along the stationary
// slope and the transverse correction vanishes. Use the geometric drops directly.
// This also keeps the release independent of lateral axes from the previous event.
template <bool transport>
double snowslide_pde::evaluate_edges(size_t i, double step, double relaxed_scale, ResidualRow& row) const
{
    const auto& f = surfaces[i];
    const auto& c = cells[i];
    const double ratio = lateral_mobility / mobility;
    double net = 0., max_projected_grade = 0., max_outward_grade = 0.;
    for (int j = 0; j < 3; ++j)
    {
        const auto& e = c.edges[j];
        if (c.water)
            continue;
        // All edge normals contribute to the geometric reference slope. Positive drops
        // to land neighbours or open outlets supply the accessible outward slope.
        max_projected_grade = std::max(max_projected_grade, -f.gx * e.nx - f.gy * e.ny);
        if (e.neighbour == exterior)
        {
            if (c.outlet)
            {
                // Only a marked exterior edge can export. Clamp the extrapolated drop at
                // zero because there is no mobile inventory to draw from outside the mesh.
                const double drop = std::max(0., f.gx * e.offset_x + f.gy * e.offset_y);
                // Continue the interior cell mean to the outlet (zero-gradient SWE outflow).
                double drive = drop, relief = drop;
                if (transport && !lateral_edges.empty() && drop > 0.)
                {
                    const double along = e.normal_distance * (f.gx * e.ny - f.gy * e.nx);
                    drive =
                        snowslide::transport_drop({drop, 1.}, drop, along, lateral_edges[i][j].correction, ratio).value;
                    relief = snowslide::outward_drop(drop, drive, ratio);
                }
                if constexpr (transport)
                {
                    const double speed = e.transmissibility * drive;
                    row.export_rate += speed * f.mobile / c.area;
                    row.diagonal += step * speed;
                    // An open outlet has no downstream snow surface to obstruct the deposit.
                    row.max_remobilization =
                        std::max(row.max_remobilization, relaxed_scale * (relief / e.normal_distance));
                }
                max_outward_grade = std::max(max_outward_grade, relief / e.normal_distance);
            }
            continue;
        }
        const auto& n = surfaces[e.neighbour];
        if (n.mobile < 0.)
            continue;
        // On a skew pair the centre-to-centre drop includes -grad(head)·offset along the
        // edge. Add the tangential estimate back to isolate the normal drop. Both owners
        // interpolate to the same edge using perpendicular distances, giving opposite fluxes.
        const double gx = (1. - e.peer_weight) * f.gx + e.peer_weight * n.gx;
        const double gy = (1. - e.peer_weight) * f.gy + e.peer_weight * n.gy;
        const double drop = f.head - n.head;
        const double skew = gx * e.offset_x + gy * e.offset_y + e.bed_skew;
        // First bound the normal grade by the local slopes. Then require each transfer
        // to descend in total head. A blocked edge cannot keep snow mobile.
        const double limit = e.normal_distance * std::max(std::hypot(gx, gy), std::abs(drop) / e.distance);
        const auto limited = snowslide::limit_head_drop(drop, std::clamp(drop + skew, -limit, limit));
        auto drive = limited;
        double relief = limited.value;
        if (transport && !lateral_edges.empty())
        {
            const auto& axis = lateral_edges[i][j];
            const double along = -e.normal_distance * (gy * e.nx - gx * e.ny + axis.bed_tangent);
            drive = snowslide::transport_drop(limited, drop + skew, along, axis.correction, ratio);
            relief = snowslide::outward_drop(limited.value, drive.value, ratio);
        }
        if constexpr (transport)
        {
            // A thick mobile layer can generate a downhill head drop even above
            // a level deposit. Drawing on that deposit using the same drop can
            // sustain flow indefinitely as snow alternates between two faces.
            // Require relief from the top of the deposit to the neighbour's live
            // head, on an edge that actually drains under the flux limiter.
            if (relief > 0.)
            {
                const double uncovered = drop - f.mobile / mobile_density;
                const double lift = snowslide::remobilization_limit(relief, uncovered, e.normal_distance, relaxed_scale,
                                                                    c.deposit_density * c.cosine, mobile_density);
                row.max_remobilization = std::max(row.max_remobilization, lift);
            }
            const auto flux = snowslide::edge_flux(f.mobile, n.mobile, drive.value, e.transmissibility, mobile_density,
                                                   e.own_scale, e.peer_scale, drive.derivative);
            net += flux.value;
            row.diagonal += step * flux.donor_derivative;
            row.off_diagonal[j] = step * flux.neighbour_derivative;
        }
        max_outward_grade = std::max(max_outward_grade, relief / e.normal_distance);
    }
    row.downhill_grade = snowslide::accessible_grade(std::hypot(f.gx, f.gy), max_projected_grade, max_outward_grade);
    return net;
}

double snowslide_pde::residual(mesh& domain, const Field& initial, const std::vector<double>& trial, double step,
                               double undershoot_weight, ResidualStage stage)
{
    const auto start = timing ? Clock::now() : Clock::time_point{};
    if (timing)
        ++timing->residuals;
    // The unknown is end-of-substep mobile SWE on each face. Recompute the mobile thickness and
    // routing slope at each trial. Retained snow and previously settled deposits stay fixed during
    // this solve. Deposit depth is slope-normal, while m/mobile_density is vertical.
    for (size_t i = 0; i < cells.size(); ++i)
    {
        const auto& c = cells[i];
        auto& f = surfaces[i];
        f.mobile = c.water ? -1. : trial[i];
        f.head = c.bed + c.source.vertical_left + initial[i].deposited / (c.deposit_density * c.cosine) +
                 trial[i] / mobile_density;
    }
    exchange_halo(domain, {mobile_key, head_key});
    if (stage == ResidualStage::new_substep)
    {
        reconstruct_mobile(domain);
        // B is fixed throughout the solve and shared by the full and first half step.
        // Even a rank with no owned faces must participate in the extra exchange.
        if (lateral_mobility != mobility)
            update_lateral_mobility(domain);
    }

    fit_head_gradients(domain);

    // A dry face keeps its stationary head throughout this implicit substep. Its fitted
    // gradient can still change as snow moves on a neighbouring face, including across MPI.
    for (auto& f : surfaces)
    {
        const bool dry = f.mobile <= 0.;
        f.unchanged_dry = stage == ResidualStage::iterate && dry && f.was_dry && f.gx == f.last_gx && f.gy == f.last_gy;
        f.was_dry = dry;
        f.last_gx = f.gx;
        f.last_gy = f.gy;
    }
    // Multiply an exit grade by this scale to obtain the SWE that the rate
    // law can remobilize in this interval, before the geometric depth limit.
    const double relaxed_scale = relaxation_fraction(step) * mobile_density * shelter_length;
    double worst = 0;
    for (size_t i = 0; i < cells.size(); ++i)
    {
        const auto& f = surfaces[i];
        const auto& c = cells[i];
        auto& row = residual_rows[i];
        // A zero flux between two dry faces can still have a nonzero derivative with respect
        // to donor SWE. Keep the assembled row, including those derivatives, when every edge
        // sees the same dry states and head gradients. A dry face next to moving snow must be
        // evaluated again so the wet front can advance across local and MPI edges alike.
        if (f.unchanged_dry && trial[i] == 0. && row.swe == 0. &&
            std::all_of(c.edges.begin(), c.edges.end(),
                        [&](const auto& e) { return e.neighbour == exterior || surfaces[e.neighbour].unchanged_dry; }))
            continue;
        row = {};
        row.diagonal = c.area;
        const double net = evaluate_edges<true>(i, step, relaxed_scale, row);
        // Backward Euler balances the change in storage against outward interior and boundary
        // fluxes, all expressed as kg/m² over this interval. Local exchange follows in advance().
        row.swe = (trial[i] - initial[i].mobile) + step * (net / c.area + row.export_rate);
        worst = std::max(worst, snowslide::transport_defect(trial[i], row.swe, undershoot_weight,
                                                            tail_weights.empty() ? 1. : tail_weights[i]));
    }
#ifdef USE_MPI
    // This collective can spend time waiting for other ranks to finish their rows.
    // Time the existing call separately so that wait is visible in the residual budget.
    const auto reduce_start = timing ? Clock::now() : Clock::time_point{};
    worst = global_max(domain, worst);
#endif
    if (timing)
    {
        const auto end = Clock::now();
        timing->residual_seconds += std::chrono::duration<double>(end - start).count();
#ifdef USE_MPI
        timing->defect_reduce_seconds += std::chrono::duration<double>(end - reduce_start).count();
#endif
    }
    return worst;
}

void snowslide_pde::assemble_jacobian()
{
    // Solve J delta_m = -area * row.swe on PBSM's one-layer nearest-neighbour graph.
    // Holding the gradient correction fixed keeps J on that graph. residual() still
    // reconstructs the full limited flux when testing each proposed update.
    problem->zeroSystem();
    for (size_t i = 0; i < cells.size(); ++i)
    {
        const auto gid = surfaces[i].global_id;
        const auto& row = residual_rows[i];
        for (int j = 0; j < 3; ++j)
            if (row.off_diagonal[j] != 0.)
                problem->matrixSumIntoGlobalValues(gid, surfaces[cells[i].edges[j].neighbour].global_id,
                                                   row.off_diagonal[j]);
        problem->matrixReplaceGlobalValues(gid, gid, row.diagonal);
        problem->rhsSumIntoGlobalValue(gid, -cells[i].area * row.swe);
    }
}

bool snowslide_pde::advance(mesh& domain, Field& state, double step, double balance_tol, bool tail, ResidualStage start)
{
    trial.resize(state.size());
    candidate.resize(state.size());
    for (size_t i = 0; i < state.size(); ++i)
        trial[i] = state[i].mobile;

    // residual() reduces both the balance defect and any negative flux-derived SWE in a
    // single MPI norm. Keep the admissible undershoot small even when the iteration can
    // stop earlier on positive SWE. Apply that same positivity bound in the line search.
    const double positivity_tol = std::min(balance_tol, strict_transport_tol);
    const double undershoot_weight = balance_tol / positivity_tol;
    double norm = residual(domain, state, trial, step, undershoot_weight, start);
    // Start with a diagonal correction. Local Gauss-Seidel sweeps can then propagate a
    // correction between adjacent cells before paying for a global Newton–GMRES solve.
    // In the tail the weighted maximum can move between wet and dry faces. Let corrections
    // propagate through the owned stencil before testing how much the global defect fell.
    // Three local pairs share one frozen Jacobian and require no intermediate halo exchange.
    const int pairs_per_update = tail && batch_tail_sweeps ? 3 : 1;
    const int progress_window = tail && batch_tail_sweeps ? 3 : 1;
    double window_start = norm;
    enum class Handoff
    {
        stalled,
        slow,
        limit
    };
    auto handoff = Handoff::limit;
    for (int sweep = 0; sweep < 12 && std::isfinite(norm) && norm > balance_tol; ++sweep)
    {
        if (sweep == 0)
        {
            for (size_t i = 0; i < state.size(); ++i)
            {
                const auto& row = residual_rows[i];
                candidate[i] = std::max(0., trial[i] - row.swe * (cells[i].area / row.diagonal));
            }
            if (timing)
                ++timing->diagonal_sweeps;
        }
        else
        {
            // During local sweeps candidate holds SWE increments δm. Solve each row as
            // J_ii δm_i = -area_i R_i - sum(J_ij δm_j), using the latest owned increments.
            // Ghost increments are fixed at zero for this local solve. The next full residual
            // exchanges the updated SWE and head gradients and includes every partition-edge flux.
            if ((sweep - 1) % progress_window == 0)
                window_start = norm;
            std::fill(candidate.begin(), candidate.end(), 0.);
            const auto relax = [&](size_t i)
            {
                const auto& row = residual_rows[i];
                double rhs = -cells[i].area * row.swe;
                for (size_t j = 0; j < cells[i].edges.size(); ++j)
                {
                    const auto n = cells[i].edges[j].neighbour;
                    if (n < state.size())
                        rhs -= row.off_diagonal[j] * candidate[n];
                }
                candidate[i] = rhs / row.diagonal;
            };
            // Each pass solves the same local linear correction with the newest owned
            // increments. Keep those increments between passes. Only the final candidate
            // is projected to nonnegative SWE and tested against the full distributed PDE.
            for (int pair = 0; pair < pairs_per_update; ++pair)
            {
                for (size_t i = 0; i < state.size(); ++i)
                    relax(i);
                for (size_t i = state.size(); i > 0; --i)
                    relax(i - 1);
            }
            for (size_t i = 0; i < state.size(); ++i)
                candidate[i] = std::max(0., trial[i] + candidate[i]);
            if (timing)
                timing->local_sweeps += pairs_per_update;
        }
        const double before = norm;
        const double after = residual(domain, state, candidate, step, undershoot_weight);
        if (after >= before)
        {
            // residual(candidate) also writes the Jacobian rows. Restore the rows for trial
            // before using its diagonal or off-diagonal coefficients in another correction.
            norm = residual(domain, state, trial, step, undershoot_weight);
            if (sweep == 0)
                continue;
            handoff = Handoff::stalled;
            break;
        }
        trial.swap(candidate);
        norm = after;
        // Always test convergence after this update. Judge slower but improving updates
        // over a short window so a single change in the worst face need not trigger GMRES.
        // The cap of twelve candidate updates includes the initial diagonal correction.
        if (sweep > 0 && sweep % progress_window == 0 && after > 0.5 * window_start)
        {
            handoff = Handoff::slow;
            break;
        }
    }
    if (timing && tail && std::isfinite(norm) && norm > balance_tol)
    {
        if (handoff == Handoff::stalled)
            ++timing->tail_gmres_stalled;
        else if (handoff == Handoff::slow)
            ++timing->tail_gmres_slow;
        else
            ++timing->tail_gmres_limit;
    }
    for (int iteration = 0; iteration < 30; ++iteration)
    {
        if (norm <= balance_tol)
        {
            // With transport paused, m + D is constant. Each exit already
            // bounds the relaxed return to flow for this same interval.
            const double fraction = relaxation_fraction(step);
            for (size_t i = 0; i < state.size(); ++i)
            {
                const auto& row = residual_rows[i];
                // Subtracting R from trial gives starting SWE minus integrated net outflow.
                // Interior transfers then cancel in the domain budget up to roundoff and
                // the positivity clamp. The global defect check bounds this clamp by
                // positivity_tol on each face, including faces that started dry.
                const double transported = std::max(0.0, trial[i] - row.swe);
                // A dry face may have a fresh deposit above a newly opened exit.
                // A negative change returns some of that deposit to the next
                // transport solve without increasing the original column release.
                const double exposure = snowslide::exposure_limit(row.downhill_grade, shelter_length, mobile_density);
                const double change =
                    snowslide::deposit_change(transported, state[i].deposited, cells[i].source.capacity_left, exposure,
                                              row.max_remobilization, fraction);
                state[i].mobile = transported - change;
                state[i].deposited += change;
                state[i].exported += step * row.export_rate;
            }
            return true;
        }
        if (!std::isfinite(norm))
            return false;
        const auto linear_start = timing ? Clock::now() : Clock::time_point{};
        assemble_jacobian();
        const auto result =
            problem->Solve(false, timing ? &timing->ilut_seconds : nullptr, timing ? &timing->gmres_seconds : nullptr);
        if (timing)
        {
            timing->linear_seconds += std::chrono::duration<double>(Clock::now() - linear_start).count();
            ++timing->linear_solves;
            timing->gmres_iterations += result.numIters;
            timing->gmres_max_iterations = std::max(timing->gmres_max_iterations, result.numIters);
        }
        if (global_max(domain, !result.converged) > 0)
            return false;
        const auto update = problem->getSolutionView();
        bool accepted = false;
        // All ranks try the same damping factor until the global residual decreases.
        // Clip negative SWE within positivity_tol to zero and reject larger undershoots.
        for (double damping = 1.0; damping >= 1.0 / 4096.0; damping *= 0.5)
        {
            bool invalid = false;
            for (size_t i = 0; i < state.size(); ++i)
            {
                candidate[i] = trial[i] + damping * update[i];
                invalid |= !std::isfinite(candidate[i]) || candidate[i] < -positivity_tol;
                candidate[i] = std::max(0.0, candidate[i]);
            }
            if (global_max(domain, invalid) > 0)
                continue;
            const double candidate_norm = residual(domain, state, candidate, step, undershoot_weight);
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

double snowslide_pde::initialize_release(mesh& domain, Field& state)
{
    // All ranks, including those without local excess, supply the intact post-wind
    // surface. Leave it unchanged until every donor has been screened. Stripping a
    // neighbour first would create an artificial exit and make release order dependent.
    exchange_halo(domain, {mobile_key, head_key});
    fit_head_gradients(domain);

    double released = 0.;
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto& c = cells[i];
        if (c.source.mass <= 0.)
            continue;
        ResidualRow row{};
        evaluate_edges<false>(i, 0., 0., row);
        snowslide::limit_release(c.source, surfaces[i].head - c.bed, row.downhill_grade, shelter_length,
                                 mobile_density);
        state[i].mobile = c.source.mass;
        released += c.area * c.source.mass;
    }
    return global_sum(domain, released);
}

void snowslide_pde::run(mesh& domain)
{
    const auto start = timing ? Clock::now() : Clock::time_point{};
    if (timing)
        timing.emplace();
    Field state(cells.size());
    double eligible = 0.;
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
        // Choose the receiving density once per event, using initial surface wetness when requested
        // and available. This density sets the storage, settled surface and column increment.
        c.deposit_density = deposit_density;
        if (use_liquid && swe > 0 && normal > 0)
        {
            const double liquid = (*f)["Sliq[0]"_s]; // previous column state, kg/m² in the top layer
            if (std::isfinite(liquid) && liquid >= 0)
                c.deposit_density = liquid > 0 ? wet_density : dry_density;
        }
        if (reserve_drift_erosion && swe > 0)
        {
            // Reserve the donor SWE already claimed by wind. Positive drift enters the column
            // separately and becomes available for release on a later CHM timestep.
            const double drift = (*f)["drift_mass"_s]; // kg/m² per CHM step, numerically equal to mm SWE
            if (!is_nan(drift))
                snowslide::reserve_wind_erosion(drift, swe, normal, vertical);
        }
        c.source = snowslide::release(profile, c.slope, c.vegetation, multiplier, exponent, swe, normal, vertical,
                                      c.deposit_density);
        eligible += c.area * c.source.mass;
        // This is still one intact snow column, even on faces above the threshold.
        surfaces[i].mobile = c.water ? -1. : 0.;
        surfaces[i].head = c.bed + vertical;
    }
    if (global_max(domain, invalid) > 0)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde received inconsistent SWE or snow depth");
    // Skip both release halos on quiet timesteps. Only actual release contributes
    // to the mass budget, the stopping criterion and the gross snow-column transfer.
    eligible = global_sum(domain, eligible);
    const double released = eligible > 0. ? initialize_release(domain, state) : 0.;
    const double release_halo_seconds = timing ? timing->halo_seconds : 0.;
    // Both stopping tests are expressed in kg and apply to currently mobile snow.
    // The absolute test bounds the final in-place addition even on the smallest
    // land face. The relative test can allow a larger local deposit.
    // Either test permits final settlement in place, hence the larger of the two thresholds.
    const double target_mass = std::max(released * tail_rel_tol, tail_abs_tol * min_land_area);
    double remaining = released, step = max_step;
    double event_time = 0., step_limit = max_step, largest_step = 0.;
    double seconds_99_99 = 0., gmres_seconds_99_99 = 0.;
    size_t accepted_steps = 0, rejected_steps = 0, steps_at_cap = 0, step_99_99 = 0;
    size_t accuracy_rejections = 0, residuals_99_99 = 0, linear_solves_99_99 = 0, gmres_iterations_99_99 = 0;
    size_t exchange_refinements = 0;
    bool retrying = false;
    const auto event_status = [&]
    {
        return fmt::format(
            "event_step={:.6g} active_transport_tol_mm={:.6g} tail_transport_tol_mm={:.6g} "
            "event_time={:.6g} next_step={:.6g} "
            "step_limit={:.6g} largest_step={:.6g} "
            "cap_fraction={:.4f} step_99_99={} rejected_accuracy={} rejected_implicit={} "
            "released_kg={:.9g} remaining_kg={:.9g} target_kg={:.9g} "
            "event_abs_tol={:.6g} event_rel_tol={:.6g} event_tail_abs_tol={:.6g} event_tail_rel_tol={:.6g} "
            "mobility_length_m={:.6g} lateral_mobility_length_m={:.6g} eligible_kg={:.9g} sheltered_kg={:.9g} "
            "exchange_refinements={}",
            max_step, active_transport_tol, tail_transport_tol, event_time, step, step_limit, largest_step,
            accepted_steps ? static_cast<double>(steps_at_cap) / accepted_steps : 0., step_99_99, accuracy_rejections,
            rejected_steps - accuracy_rejections, released, remaining, target_mass, abs_tol, rel_tol, tail_abs_tol,
            tail_rel_tol, mobility, lateral_mobility, eligible, eligible - released,
            exchange_refinements);
    };
    // A few mm on a large face can account for the entire remaining mass.
    // Locate that face only at progress reports or failure, outside the hot
    // path. All ranks participate, even when only rank zero prints the result.
    const auto peak_status = [&]
    {
        double peak = 0.;
        for (const auto& s : state)
            peak = std::max(peak, s.mobile);
        peak = global_max(domain, peak);
        size_t gid = std::numeric_limits<size_t>::max();
        double kg = 0.;
        for (size_t i = 0; i < state.size(); ++i)
            if (state[i].mobile == peak && surfaces[i].global_id < gid)
            {
                gid = surfaces[i].global_id;
                kg = cells[i].area * peak;
            }
#ifdef USE_MPI
        const auto owner_gid = boost::mpi::all_reduce(domain->_comm_world, gid, boost::mpi::minimum<size_t>());
        kg = global_max(domain, gid == owner_gid ? kg : 0.);
        gid = owner_gid;
#endif
        return fmt::format("peak_mobile_mm={:.9g} peak_mobile_gid={} peak_mobile_kg={:.9g}", peak, gid, kg);
    };
    Field next, fine;
    // Give every positive release one opportunity to move, even when it starts below target_mass.
    while (released > 0 && (accepted_steps == 0 || remaining > target_mass))
    {
        const auto attempts = accepted_steps + rejected_steps;
        if (attempts == 100000)
        {
            const auto peak = peak_status();
            CHM_THROW_EXCEPTION(module_error,
                                fmt::format("snowslide_pde event did not settle: accepted={} rejected={} {} {}",
                                            accepted_steps, rejected_steps, event_status(), peak));
        }
        if (timing && (attempts == 1000 || attempts == 10000))
        {
            const auto peak = peak_status();
#ifdef USE_MPI
            if (domain->_comm_world.rank() == 0)
#endif
                SPDLOG_INFO("[snowslide_pde] in progress accepted={} rejected={} {} {}", accepted_steps, rejected_steps,
                            event_status(), peak);
        }
        // Start both integrations from the last accepted state. A failed transport solve or
        // accuracy check discards the whole trial, including its deposits and outlet export.
        // Fixed-step runs and the first advance of an already-small release keep the strict
        // balance tolerance. The two adaptive regimes have independent balance ceilings.
        const bool adaptive_transport = adaptive && remaining > target_mass;
        const bool tail = adaptive_transport && remaining <= released * milestone_fraction;
        double balance_tol = std::min(active_transport_tol, strict_transport_tol);
        if (adaptive_transport)
            balance_tol = tail ? tail_transport_tol : active_transport_tol;
        if (tail && balance_tol > strict_transport_tol)
        {
            // Allocate this trial's extra defect allowance in proportion to the mobile mass
            // on each face. The area integral of the extra allowance for one implicit solve
            // is then at most min(rel_tol, 1) * target_mass kg. Reuse these weights for the
            // full step, both half steps and every line search. Dry receivers stay strict
            // throughout the comparison, even after the first half step moves snow onto them.
            const double fraction = std::min(1., rel_tol) * (target_mass / remaining);
            tail_weights.resize(state.size());
            for (size_t i = 0; i < state.size(); ++i)
                tail_weights[i] = balance_tol / snowslide::tail_face_tolerance(state[i].mobile, fraction,
                                                                               strict_transport_tol, balance_tol);
        }
        else
            tail_weights.clear();
        next = state;
        bool ok = advance(domain, next, step, balance_tol, tail);
        double error = 0;
        if (ok && adaptive)
        {
            fine = state;
            // The full step and the first half start with identical SWE, so their limited
            // edge-to-mean ratios are identical. The second half needs a fresh reconstruction.
            ok = advance(domain, fine, step * 0.5, balance_tol, tail, ResidualStage::shared_start) &&
                 advance(domain, fine, step * 0.5, balance_tol, tail);
            if (ok)
            {
                // Compare mobile SWE, signed deposit change and export on each face.
                // Subtract prior totals so a large earlier deposit cannot mask an error in the new one.
                // The worst scaled error across ranks decides whether to keep the two-half-step result.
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
            if (ok)
                ++accuracy_rejections;
            retrying = true;
            if (step <= min_step)
                CHM_THROW_EXCEPTION(module_error,
                                    fmt::format("snowslide_pde {} at min_event_step: accepted={} rejected={} {}",
                                                ok ? "accuracy check failed" : "implicit advance failed",
                                                accepted_steps, rejected_steps, event_status()));
            step = std::max(min_step, 0.5 * step);
            continue;
        }
        state.swap(next);
        const double previous_remaining = remaining;
        remaining = 0;
        for (size_t i = 0; i < state.size(); ++i)
            remaining += cells[i].area * state[i].mobile;
        remaining = global_sum(domain, remaining);
        ++accepted_steps;
        event_time += step;
        largest_step = std::max(largest_step, step);
        steps_at_cap += step == step_limit;
        // Record the first crossing only. Fresh deposits can become mobile again,
        // so the solver chooses its tolerances from current mass on every trial.
        if (step_99_99 == 0 && remaining <= released * milestone_fraction)
        {
            step_99_99 = accepted_steps;
            if (timing)
            {
                seconds_99_99 = std::chrono::duration<double>(Clock::now() - start).count();
                residuals_99_99 = timing->residuals;
                linear_solves_99_99 = timing->linear_solves;
                gmres_iterations_99_99 = timing->gmres_iterations;
                gmres_seconds_99_99 = timing->gmres_seconds;
            }
        }
        if (adaptive)
        {
            // Step doubling for this first-order update estimates a local error proportional to step².
            // The square root rescales the next interval. After a retry, allow growth only on a later step.
            const double growth = std::clamp(0.9 / std::sqrt(std::max(1e-12, error)), 0.5, retrying ? 1.0 : 2.0);
            // Re-entrainment can return the event to active transport.
            if (remaining <= 0.1 * released)
                step_limit = snowslide::tail_step_ceiling(step_limit, step, growth, tail_max_step);
            else
                step_limit = max_step;
            double proposed = std::clamp(step * growth, min_step, step_limit);
            // Two half-steps can undo the same local exchange even though the
            // full step falls within event_abs_tol. Check for this only when
            // global mass has stalled above target on a long interval. Every
            // rank uses the same reduced masses to decide whether to enter.
            if (step > 1. && proposed > std::max(1., min_step) && remaining > target_mass &&
                std::abs(remaining - previous_remaining) <= std::min(1., rel_tol) * target_mass)
            {
                // After both swaps, next is the starting state, fine holds
                // the full step and state holds the accepted two half-steps.
                double reversed = 0.;
                for (size_t i = 0; i < state.size(); ++i)
                {
                    const auto& initial = next[i];
                    const auto& coarse = fine[i];
                    const auto& accepted = state[i];
                    reversed += cells[i].area * snowslide::reversed_exchange(
                        initial.mobile, coarse.mobile, accepted.mobile, coarse.deposited - initial.deposited,
                        accepted.deposited - initial.deposited, balance_tol);
                }
                // Resolve the next interval at tau = 1 only if the reversal
                // could account for the entire excess. Keep the accepted
                // state, the mass test and the ordinary error check intact.
                if (global_sum(domain, reversed) >= remaining - target_mass)
                {
                    proposed = std::max(1., min_step);
                    ++exchange_refinements;
                }
            }
            step = proposed;
        }
        retrying = false;
    }

    // Assign the mobile remainder to its current faces. Peak mobile SWE describes the
    // largest local addition at this point. The budget includes both deposits and outlet export.
    double accounted = 0, peak_mobile = 0;
    for (size_t i = 0; i < state.size(); ++i)
    {
        peak_mobile = std::max(peak_mobile, state[i].mobile);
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
        // The legacy fields are signed volumes per face (m³ of water and bulk snow).
        // Publish the original removal and the final deposit once. Transfers
        // between mobile snow and fresh deposits are internal to the event.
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
                                  timing->ilut_seconds, seconds_99_99, peak_mobile};
        auto maxima = local;
#ifdef USE_MPI
        // Each maximum is taken separately. The largest halo time and largest ILUT time
        // may belong to different ranks when interpreting the timing line.
        boost::mpi::reduce(domain->_comm_world, local.data(), static_cast<int>(local.size()), maxima.data(),
                           boost::mpi::maximum<double>(), 0);
        if (domain->_comm_world.rank() != 0)
            return;
#endif
        // Form disjoint wall-time buckets on rank zero. The older per-field maxima above
        // can come from different ranks. Milestone measurements overlap these buckets.
        // The initial release exchanges precede the first residual, including on
        // steps where every candidate is sheltered and the solver never runs.
        const double residual_work = timing->residual_seconds - (timing->halo_seconds - release_halo_seconds);
        const double matrix_work = timing->linear_seconds - timing->ilut_seconds - timing->gmres_seconds;
        const double other_work = local[0] - timing->residual_seconds - timing->linear_seconds - release_halo_seconds;
        SPDLOG_INFO(
            "[snowslide_pde] accepted={} rejected={} residuals={} linear_solves={} diagonal_sweeps={} local_sweeps={} "
            "max_seconds total={:.6f} halo={:.6f} ilut={:.6f} seconds_99_99={:.6f} residuals_99_99={} "
            "linear_solves_99_99={} peak_mobile_mm={:.9g} {} gmres_iterations={} gmres_max_iterations={} "
            "gmres_iterations_99_99={} r0_gmres_99_99_s={:.6f} r0_total_s={:.6f} r0_residual_s={:.6f} "
            "r0_halo_s={:.6f} r0_matrix_s={:.6f} r0_ilut_s={:.6f} r0_gmres_s={:.6f} r0_other_s={:.6f} "
            "tail_batched_sweeps={} tail_gmres_stalled={} tail_gmres_slow={} tail_gmres_limit={} "
            "r0_defect_reduce_s={:.6f}",
            accepted_steps, rejected_steps, timing->residuals, timing->linear_solves, timing->diagonal_sweeps,
            timing->local_sweeps, maxima[0], maxima[1], maxima[2], maxima[3], residuals_99_99, linear_solves_99_99,
            maxima[4], event_status(), timing->gmres_iterations, timing->gmres_max_iterations, gmres_iterations_99_99,
            gmres_seconds_99_99, local[0], residual_work, timing->halo_seconds, matrix_work, timing->ilut_seconds,
            timing->gmres_seconds, other_work, batch_tail_sweeps, timing->tail_gmres_stalled, timing->tail_gmres_slow,
            timing->tail_gmres_limit, timing->defect_reduce_seconds);
    }
}

void snowslide_pde::checkpoint(mesh& domain, netcdf& file)
{
    // The event ends inside run(), but the snow column may still have to consume its transfer.
    // Save the published increments, receiving density and cumulative diagnostics for that handoff.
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
