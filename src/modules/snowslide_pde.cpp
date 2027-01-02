// SPDX-License-Identifier: GPL-3.0-or-later
#include "snowslide_pde.hpp"
#include "cvode_integrator.hpp"
#include "snow_redistribution.hpp"
#include "snowslide_regions.hpp"
#include <boost/mpi/group.hpp>

#include <chrono>
#include <fmt/format.h>
#include <numeric>
#include <string_view>
#include <unordered_map>

REGISTER_MODULE_CPP(snowslide_pde);

namespace
{
using Clock = std::chrono::steady_clock;
constexpr double linear_tolerance_fraction = .01; // fraction of the local CVODE error scale
constexpr double mass_roundoff_mm = 1e-9;         // maximum roundoff correction for total SWE and export
constexpr double milestone_fraction = 1e-4;       // remaining fraction at 99.99% settled or exported

// Volume diagnostics consumed by the snow column, including the pending increment on restart.
constexpr std::array coupling = {"delta_avalanche_mass", "delta_avalanche_snowdepth", "delta_avalanche_mass_sum",
                                 "delta_avalanche_snowdepth_sum"};
constexpr uint64_t field_key(std::string_view name) { return xxh64::hash(name.data(), name.size()); }
constexpr auto mobile_key = field_key("snowslide_pde_mobile");
constexpr auto head_key = field_key("snowslide_pde_head");
constexpr auto gx_key = field_key("snowslide_pde_gradient_x");
constexpr auto active_key = field_key("snowslide_pde_active");
constexpr auto gy_key = field_key("snowslide_pde_gradient_y");

double global_max(const boost::mpi::communicator& comm, double value)
{
#ifdef USE_MPI
    if (comm.size() == 1)
        return value;
    return boost::mpi::all_reduce(comm, value, boost::mpi::maximum<double>());
#else
    return value;
#endif
}

double global_sum(const boost::mpi::communicator& comm, double value)
{
#ifdef USE_MPI
    if (comm.size() == 1)
        return value;
    return boost::mpi::all_reduce(comm, value, std::plus<double>());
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
    // CVODE chooses the first interval. event_step caps it during active transport.
    step_limits.active = cfg.get("event_step", 8.);
    // Numeric caps are hard limits. By default only trace films use automatic growth.
    if (const auto cap = cfg.get_child_optional("event_tail_max_step"))
    {
        if (cap->get_value<std::string>() == "auto")
            step_limits.automatic = true;
        else
            step_limits.tail = cap->get_value<double>(std::numeric_limits<double>::quiet_NaN());
    }
    // ptree::get(key, default) also substitutes the default on conversion
    // failure. A malformed solver setting must not silently change a run.
    const auto numeric_option = [&](const char* key, auto fallback)
    {
        const auto node = cfg.get_child_optional(key);
        if (!node)
            return fallback;
        const auto value = node->get_value_optional<decltype(fallback)>();
        if (!value)
            CHM_THROW_EXCEPTION(module_error, fmt::format("Invalid snowslide_pde {} value '{}'", key, node->data()));
        return *value;
    };
    cvode_abs_tol = numeric_option("cvode_abs_tol", 1e-4);
    cvode_tail_mobile_abs_tol = numeric_option("cvode_tail_mobile_abs_tol", cvode_abs_tol);
    if (!(cvode_tail_mobile_abs_tol > 0.) || !std::isfinite(cvode_tail_mobile_abs_tol))
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde requires positive finite cvode_tail_mobile_abs_tol");
    cvode_rel_tol = numeric_option("cvode_rel_tol", 1e-4);
    cvode_max_order = numeric_option("cvode_max_order", 2);
    if (!std::isfinite(cvode_abs_tol) || cvode_abs_tol <= 0. || !std::isfinite(cvode_rel_tol) || cvode_rel_tol < 0. ||
        cvode_max_order < 1 || cvode_max_order > 2)
        CHM_THROW_EXCEPTION(module_error, "CVODE needs positive cvode_abs_tol, nonnegative "
                                          "cvode_rel_tol and cvode_max_order 1 or 2");
    buffer_rings = numeric_option("region_buffer_rings", 4);
    if (buffer_rings < 3)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde requires at least three region_buffer_rings");
    // The event's stopping mass is independent of CVODE's local error tolerances.
    tail_abs_tol = numeric_option("event_tail_abs_tol", 1.);
    tail_rel_tol = numeric_option("event_tail_rel_tol", .01);
    if (cfg.get("log_timing", false))
        timing.emplace();
    for (double v : {mobility, shelter_length, mobile_density, deposit_density, dry_density, wet_density, multiplier,
                     step_limits.active})
        if (!std::isfinite(v) || v <= 0)
            CHM_THROW_EXCEPTION(module_error, "snowslide_pde requires finite positive transport and step parameters");
    if (!std::isfinite(lateral_mobility / mobility) || lateral_mobility / mobility <= 0.)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde lateral_mobility_length_m must be finite and positive");
    if (!std::isfinite(exponent))
        CHM_THROW_EXCEPTION(module_error, "Invalid snowslide_pde exponent");
    if (step_limits.tail && (!std::isfinite(*step_limits.tail) || *step_limits.tail < step_limits.active))
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde event_tail_max_step must be finite and at least event_step");
    if (!std::isfinite(tail_abs_tol) || tail_abs_tol < 0)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde event_tail_abs_tol must be finite and nonnegative");
    if (!std::isfinite(tail_rel_tol) || tail_rel_tol < 0 || tail_rel_tol >= 1)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde requires event_tail_rel_tol in [0, 1)");
    if (tail_abs_tol == 0. && (tail_rel_tol == 0. || !cfg.get_child_optional("event_tail_rel_tol")))
        CHM_THROW_EXCEPTION(module_error,
                            "Disabling the local SnowSlide limit requires an explicit positive event_tail_rel_tol");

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
                     "snowslide_pde_gradient_x", "snowslide_pde_gradient_y", "snowslide_pde_active"})
        provides(key);
}

void snowslide_pde::init(mesh& domain)
{
    auto& cells = grid.cells;
    auto& surfaces = grid.surfaces;
    auto& lateral_edges = grid.lateral_edges;
    const bool geographic = domain->is_geographic();
    const size_t count = domain->size_local_faces();
    cells.assign(count, {});
    rate_faces.reserve(count);
    sweep_faces.reserve(count);
    if (lateral_mobility != mobility)
        lateral_edges.assign(count, {});
    surfaces.clear();
    // Reserve the owned and ghost storage together. A single appended
    // ghost should not double the capacity on a large MPI partition.
    size_t surface_count = count;
    domain->for_each_ghost_partner([&](int, int, const auto&, const auto& ghosts) { surface_count += ghosts.size(); });
    surfaces.reserve(surface_count);
    std::unordered_map<size_t, size_t> ghost_indices;
    for (size_t i = 0; i < count; ++i)
    {
        auto f = domain->face(i);
        cells[i].water = is_water(f);
        surfaces.push_back({f->cell_global_id, cells[i].water ? -1. : 0.});
    }
#ifdef USE_MPI
    // Ghost surfaces from each peer form a contiguous run in receive order.
    // Keep the mesh's send order too, even if only part of the stencil is wet.
    auto& halo_peers = grid.halo_peers;
    halo_peers.clear();
    domain->for_each_ghost_partner(
        [&](int rank, int tag, const auto& owned, const auto& ghosts)
        {
            auto& peer = halo_peers.emplace_back(rank, tag, surfaces.size(), ghosts.size(), owned);
            peer.send.resize(max_fields * owned.size());
            peer.receive.resize(max_fields * ghosts.size());
            for (const auto& ghost : ghosts)
            {
                ghost_indices.emplace(ghost->cell_global_id, surfaces.size());
                surfaces.push_back({ghost->cell_global_id});
            }
        });
    grid.halo_requests.resize(2 * halo_peers.size());
#endif
    // Build every stencil using the owner's water mask, including across a partition.
    exchange_halo(domain->_comm_world, grid, {&Surface::mobile});
    // Preserve the values at the failing check. In particular, a ghost's
    // index in surfaces is local to this rank and is not its mesh ID.
    constexpr size_t max_examples = 20;
    size_t invalid_count = 0;
    std::vector<std::string> examples;
    double min_land_area = std::numeric_limits<double>::infinity();
    for (size_t i = 0; i < count; ++i)
    {
        auto f = domain->face(i);
        auto& c = cells[i];
        c.area = f->get_area();
        const auto before = f->slope_cache_state();
        c.slope = f->slope();
        c.cosine = std::max(0.001, std::cos(c.slope));
        c.bed = f->center().z();
        if (!c.water)
            min_land_area = std::min(min_land_area, c.area);
        c.vegetation = 0.0;
        const char* holding_source = "none";
        if (!c.water && profile == snowslide::Profile::bernhardt_schulz)
        {
            const auto landcover = f->has_parameter("landcover"_s)
                                       ? "landcover." + std::to_string(static_cast<int>(f->parameter("landcover"_s)))
                                       : std::string{};
            if (f->has_parameter("snow_holding_depth"_s))
            {
                c.vegetation = f->parameter("snow_holding_depth"_s);
                holding_source = "face.snow_holding_depth";
            }
            else if (auto value = global_param->parameters.get_optional<double>(landcover + ".snow_holding_depth"))
            {
                c.vegetation = *value;
                holding_source = "landcover.snow_holding_depth";
            }
            else if (f->has_parameter("CanopyHeight"_s))
            {
                c.vegetation = f->parameter("CanopyHeight"_s);
                holding_source = "face.CanopyHeight";
            }
            else if (!landcover.empty())
            {
                c.vegetation = global_param->parameters.get(landcover + ".CanopyHeight", 0.0);
                holding_source = "landcover.CanopyHeight";
            }
        }
        else if (!c.water && f->has_vegetation())
        {
            c.vegetation = f->veg_attribute("CanopyHeight");
            holding_source = f->has_parameter("CanopyHeight"_s) ? "face.CanopyHeight" : "landcover.CanopyHeight";
        }
        c.outlet = f->has_parameter("snowslide_outlet"_s) && f->parameter("snowslide_outlet"_s) > 0;
        const char* failed = nullptr;
        if (!(c.area > 0.) || !std::isfinite(c.area))
            failed = "area";
        else if (!std::isfinite(c.slope))
            failed = "slope";
        else if (!(c.vegetation >= 0.) || !std::isfinite(c.vegetation))
            failed = "holding_depth";
        else if (geographic && !f->has_parameter("area"_s))
            failed = "missing_geographic_area";
        if (failed && invalid_count++ < max_examples)
        {
            examples.push_back(fmt::format(
                "check={} local_face={} gid={} water={} area={:.17g} has_area={} slope={:.17g} vegetation={:.17g} "
                "source={} centre=({:.17g},{:.17g},{:.17g})",
                failed, i, f->cell_global_id, c.water, c.area, f->has_parameter("area"_s), c.slope, c.vegetation,
                holding_source, f->center().x(), f->center().y(), c.bed));
            if (!std::isfinite(c.slope))
            {
                // A previous module can have populated either cache. A cached
                // NaN with no normal must stay that way for diagnosis.
                examples.back() += fmt::format(" slope_before={:.17g} normal_null_before={} face_geographic={}",
                                               before.slope, before.normal_null, f->_is_geographic);
                if (f->slope_cache_state().normal_null)
                    examples.back() += " normal=null";
                else
                {
                    const auto n = f->normal();
                    examples.back() += fmt::format(" normal=({:.17g},{:.17g},{:.17g})", n.x(), n.y(), n.z());
                }
            }
        }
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
            // Do not divide through a collapsed edge while collecting errors.
            const bool valid_length = length > 0. && std::isfinite(length);
            XY normal{};
            if (valid_length)
            {
                normal = {tangent.y / length, -tangent.x / length};
                if (normal.x * delta.x + normal.y * delta.y < 0)
                    normal = {-normal.x, -normal.y};
            }
            e.nx = normal.x;
            e.ny = normal.y;
            e.mid_x = 0.5 * (to_a.x + to_b.x);
            e.mid_y = 0.5 * (to_a.y + to_b.y);
            e.normal_distance = normal.x * delta.x + normal.y * delta.y;
            e.distance = std::hypot(delta.x, delta.y);
            if (!valid_length || !(e.normal_distance > 0.) || !std::isfinite(e.normal_distance))
            {
                if (invalid_count++ < max_examples)
                    examples.push_back(fmt::format(
                        "check={} local_face={} gid={} edge={} neighbour_gid={} ghost={} length={:.17g} "
                        "normal_distance={:.17g} delta=({:.17g},{:.17g}) a=({:.17g},{:.17g}) b=({:.17g},{:.17g})",
                        valid_length ? "normal_distance" : "edge_length", i, f->cell_global_id, j,
                        n != nullptr ? std::to_string(n->cell_global_id) : "exterior", n != nullptr && n->is_ghost,
                        length, e.normal_distance, delta.x, delta.y, a.x(), a.y(), b.x(), b.y()));
                continue;
            }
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
            if (n->is_ghost)
            {
                // An inconsistent partition must fail on all ranks at the
                // diagnostic reduction below, before the next halo round.
                const auto ghost = ghost_indices.find(n->cell_global_id);
                if (ghost == ghost_indices.end())
                {
                    if (invalid_count++ < max_examples)
                        examples.push_back(
                            fmt::format("check=missing_ghost local_face={} gid={} edge={} neighbour_gid={}", i,
                                        f->cell_global_id, j, n->cell_global_id));
                    continue;
                }
                e.neighbour = ghost->second;
            }
            else
                e.neighbour = n->cell_local_id;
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
    // One reduction on the valid path. On failure, finish the same collectives
    // everywhere and include the first bad rank's example in rank zero's exception.
    const auto& comm = domain->_comm_world;
    const int first_bad_rank =
        boost::mpi::all_reduce(comm, examples.empty() ? comm.size() : comm.rank(), boost::mpi::minimum<int>());
    if (first_bad_rank < comm.size())
    {
        std::string first;
        if (!examples.empty())
        {
            const auto context =
                fmt::format("rank={} geographic={} local_faces={} min_land_area={:.17g} invalid_checks={}", comm.rank(),
                            geographic, count, min_land_area, invalid_count);
            for (const auto& example : examples)
                SPDLOG_ERROR("[snowslide_pde] init {} {}", context, example);
            first = context + " " + examples.front();
        }
        boost::mpi::broadcast(comm, first, first_bad_rank);
        CHM_THROW_EXCEPTION(module_error, "Invalid snowslide_pde mesh geometry or holding depth. " + first);
    }
    // The runtime fit to total head already includes the bed. Store measured minus fitted
    // tangential bed relief here. Adding that difference at the edge uses the vertex elevations
    // for terrain while allowing the fitted snow-thickness gradient to evolve.
    exchange_halo(domain->_comm_world, grid, {&Surface::gx, &Surface::gy});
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
    // Only land-to-land edges can join two releases. Preserve the
    // original edge indices in grid for flux and outlet calculations.
    neighbours.resize(count);
    gids.resize(surfaces.size());
    for (size_t i = 0; i < surfaces.size(); ++i)
        gids[i] = surfaces[i].global_id;
    for (size_t i = 0; i < count; ++i)
        for (size_t j = 0; j < 3; ++j)
        {
            const auto k = cells[i].edges[j].neighbour;
            neighbours[i][j] = cells[i].water || k == exterior || surfaces[k].mobile < 0. ? exterior : k;
        }
}

template <size_t N>
void snowslide_pde::exchange_halo(const Comm& comm, Stencil& stencil, const SurfaceField (&fields)[N])
{
    // No communication or timing calls for a rank-local region. Keep
    // counting logical rounds so comparisons across rank counts still work.
    if (stencil.halo_peers.empty())
    {
        if (timing)
            ++timing->halo_rounds;
        return;
    }
    const auto start = timing ? Clock::now() : Clock::time_point{};
#ifdef USE_MPI
    auto& surfaces = stencil.surfaces;
    auto& halo_peers = stencil.halo_peers;
    auto& halo_requests = stencil.halo_requests;
    static_assert(N <= max_fields);
    // Fixed-size messages avoid vector serialization, per-face field lookups
    // and allocating buffers inside each Newton iteration. All receives are
    // posted before packing. No buffer or tag is reused until Waitall returns.
    size_t request = 0;
    for (auto& peer : halo_peers)
    {
        const auto count = peer.ghost_count * N;
        MPI_Irecv(peer.receive.data(), static_cast<int>(count), MPI_DOUBLE, peer.rank, peer.tag, comm,
                  &halo_requests[request++]);
    }
    for (auto& peer : halo_peers)
    {
        size_t k = 0;
        for (const auto i : peer.owned)
            for (const auto field : fields)
                peer.send[k++] = surfaces[i].*field;
        MPI_Isend(peer.send.data(), static_cast<int>(k), MPI_DOUBLE, peer.rank, peer.tag, comm,
                  &halo_requests[request++]);
    }
    if (request)
        MPI_Waitall(static_cast<int>(request), halo_requests.data(), MPI_STATUSES_IGNORE);
    for (const auto& peer : halo_peers)
    {
        size_t k = 0;
        for (size_t i = 0; i < peer.ghost_count; ++i)
            for (const auto field : fields)
                surfaces[peer.first_ghost + i].*field = peer.receive[k++];
    }
#endif
    if (timing)
    {
        ++timing->halo_rounds;
        timing->halo_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    }
}

void snowslide_pde::reconstruct_mobile()
{
    auto& surfaces = work.surfaces;
    auto& cells = work.cells;
    // Fit a linear mobile-SWE profile to the current cell means. Limit its three midpoint
    // values to the range of local land-face means (Barth-Jespersen reconstruction).
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto& f = surfaces[i];
        if (!f.active)
            continue;
        f.mx = f.my = 0.;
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
            f.mx += e.grad_x * (other - f.mobile);
            f.my += e.grad_y * (other - f.mobile);
        }
        // Apply one limiter to the whole gradient so the reconstructed plane retains the cell mean.
        double limiter = 1.;
        for (const auto& e : cells[i].edges)
        {
            const double change = f.mx * e.mid_x + f.my * e.mid_y;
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
        f.mx *= limiter;
        f.my *= limiter;
    }
}

void snowslide_pde::fit_gradients(Stencil& stencil, bool transport)
{
    auto& surfaces = stencil.surfaces;
    auto& cells = stencil.cells;
    // All three fits depend only on the exchanged means. Compute the head
    // and stationary gradients with their own differences, preserving the
    // cancellation of bed elevation on the original stencil.
    const bool lateral = transport && lateral_mobility != mobility;
    const auto stationary = [&](const Surface& f) { return f.head - f.mobile / mobile_density; };
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto& f = surfaces[i];
        // Outside the first ring all inputs are unchanged, including on
        // the second ring where a neighbour's gradient can still change.
        if (transport && !f.active)
            continue;
        f.gx = f.gy = f.bx = f.by = 0.;
        for (const auto& e : cells[i].edges)
        {
            if (e.neighbour == exterior || surfaces[e.neighbour].mobile < 0.)
                continue;
            const auto& other = surfaces[e.neighbour];
            const double dh = other.head - f.head;
            f.gx += e.grad_x * dh;
            f.gy += e.grad_y * dh;
            if (lateral)
            {
                const double db = stationary(other) - stationary(f);
                f.bx += e.grad_x * db;
                f.by += e.grad_y * db;
            }
        }
    }
}

void snowslide_pde::prepare_edges()
{
    auto& surfaces = work.surfaces;
    auto& cells = work.cells;
    // Fluxes use a gradient from each side, so a changed face can affect
    // Jacobian coefficients two edges away, even where the rate is zero.
    // On the second ring include peers of the one-hop flags sent above.
    // Compare against the immediately preceding evaluation, including
    // retries. Drying and rolling back must invalidate both rings.
    rate_faces.clear();
    for (size_t i = 0; i < cells.size(); ++i)
    {
        bool refresh = surfaces[i].active != 0.;
        if (!refresh)
            for (const auto& e : cells[i].edges)
                if (e.neighbour != exterior && surfaces[e.neighbour].active != 0.)
                    refresh = true;
        if (refresh)
            rate_faces.push_back(i);
    }
    const auto scale = [](const Surface& f, double dx, double dy)
    {
        // No profile to reconstruct for a dry face.
        if (f.mobile <= 0.)
            return 1.;
        // On a planar triangle the three midpoint values sum to three times the cell mean.
        // Once limited to nonnegative SWE, each edge-to-mean ratio therefore lies in [0, 3].
        return std::clamp(1. + (f.mx * dx + f.my * dy) / f.mobile, 0., 3.);
    };
    for (const size_t i : rate_faces)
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

void snowslide_pde::update_lateral_mobility()
{
    auto& surfaces = work.surfaces;
    auto& cells = work.cells;
    auto& lateral_edges = work.lateral_edges;
    const auto stationary = [&](const Surface& f) { return f.head - f.mobile / mobile_density; };
    for (const size_t i : rate_faces)
    {
        const auto& f = surfaces[i];
        if (cells[i].water)
            continue;
        for (size_t j = 0; j < cells[i].edges.size(); ++j)
        {
            const auto& e = cells[i].edges[j];
            auto& axis = lateral_edges[i][j];
            double gx = f.bx, gy = f.by;
            double normal = gx * e.nx + gy * e.ny;
            if (e.neighbour != exterior)
            {
                const auto& n = surfaces[e.neighbour];
                if (n.mobile < 0.)
                    continue;
                gx = (1. - e.peer_weight) * f.bx + e.peer_weight * n.bx;
                gy = (1. - e.peer_weight) * f.by + e.peer_weight * n.by;
                const double skew = gx * e.offset_x + gy * e.offset_y + e.bed_skew;
                normal = (stationary(n) - stationary(f) - skew) / e.normal_distance;
            }
            const double tangent = gy * e.nx - gx * e.ny + axis.bed_tangent;
            axis.correction = snowslide::lateral_correction(normal, tangent, lateral_mobility / mobility);
        }
    }
}

// At release all snow is stationary, so the head gradient lies along the stationary
// slope and the transverse correction vanishes. Use the geometric drops directly.
// This also keeps the release independent of lateral axes from the previous event.
template <bool transport> double snowslide_pde::evaluate_edges(const Stencil& stencil, size_t i, CvodeRow& row) const
{
    auto& surfaces = stencil.surfaces;
    auto& cells = stencil.cells;
    auto& lateral_edges = stencil.lateral_edges;
    const double exposure_scale = mobile_density * shelter_length;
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
                    row.export_speed += speed / c.area;
                    if (relief / e.normal_distance > max_outward_grade)
                        row.exposure_slope = 0.;
                    if (exposure_scale * (relief / e.normal_distance) > row.max_remobilization)
                        row.lift_slope = 0.;
                    row.diagonal += speed;
                    // An open outlet has no downstream snow surface to obstruct the deposit.
                    row.max_remobilization =
                        std::max(row.max_remobilization, exposure_scale * (relief / e.normal_distance));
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
                const double lift =
                    snowslide::remobilization_rate(relief, uncovered, e.normal_distance, exposure_scale);
                // Linearize the controlling exit only. The aperture from the
                // deposit surface excludes the donor's own mobile thickness.
                const double slope = exposure_scale * limited.derivative / e.normal_distance;
                if (relief / e.normal_distance > max_outward_grade)
                    row.exposure_slope = slope;
                if (lift > row.max_remobilization)
                {
                    row.deposit_only = uncovered < relief;
                    row.lift_slope = row.deposit_only ? exposure_scale / e.normal_distance : slope;
                }
                row.max_remobilization = std::max(row.max_remobilization, lift);
            }
            // A zero drive has no unique upwind face. Use the same zero
            // pressure derivative on both sides in the coupled linear solve.
            if (drive.value == 0.)
                drive.derivative = 0.;
            const auto flux = snowslide::edge_flux(f.mobile, n.mobile, drive.value, e.transmissibility, mobile_density,
                                                   e.own_scale, e.peer_scale, drive.derivative);
            net += flux.value;
            row.diagonal += flux.donor_derivative;
            row.off_diagonal[j] = flux.neighbour_derivative;
        }
        max_outward_grade = std::max(max_outward_grade, relief / e.normal_distance);
    }
    row.downhill_grade = snowslide::accessible_grade(std::hypot(f.gx, f.gy), max_projected_grade, max_outward_grade);
    if constexpr (transport)
    {
        if (max_projected_grade > 0. && max_outward_grade < max_projected_grade)
            row.exposure_slope *= std::hypot(f.gx, f.gy) / max_projected_grade;
        else if (max_outward_grade < std::hypot(f.gx, f.gy))
            row.exposure_slope = 0.;
    }
    return net;
}

double snowslide_pde::initialize_release(mesh& domain)
{
    auto& surfaces = grid.surfaces;
    auto& cells = grid.cells;
    // All ranks, including those without local excess, supply the intact post-wind
    // surface. Leave it unchanged until every donor has been screened. Stripping a
    // neighbour first would create an artificial exit and make release order dependent.
    exchange_halo(domain->_comm_world, grid, {&Surface::mobile, &Surface::head});
    fit_gradients(grid, false);
    exchange_halo(domain->_comm_world, grid, {&Surface::gx, &Surface::gy});

    double released = 0.;
    for (size_t i = 0; i < cells.size(); ++i)
    {
        auto& c = cells[i];
        if (c.source.mass <= 0.)
            continue;
        CvodeRow row{};
        evaluate_edges<false>(grid, i, row);
        snowslide::limit_release(c.source, surfaces[i].head - c.bed, row.downhill_grade, shelter_length,
                                 mobile_density);
        released += c.area * c.source.mass;
    }
    return global_sum(domain->_comm_world, released);
}

void snowslide_pde::cvode_rates(const Comm& comm, std::span<const double> y, std::span<double> rates, bool same_trial)
{
    auto& cells = work.cells;
    auto& surfaces = work.surfaces;
    const auto start = timing ? Clock::now() : Clock::time_point{};
    const size_t n = cells.size();
    size_t inventory = 0;
    // The three blocks are mobile SWE m, total on-face event SWE S=m+D
    // and cumulative export W. Advancing S directly keeps exchange out of
    // the budget even if CVODE corrects a tiny negative m during drying.
    // Evaluate trial rates on the physical interval 0 <= m <= S. Never
    // modify CVODE's input or mistake a negative probe for a water mask.
    for (size_t i = 0; i < n; ++i)
    {
        const auto& c = cells[i];
        auto& f = surfaces[i];
        const double total = std::max(0., y[n + i]);
        const double m = std::clamp(y[i], 0., total);
        f.mobile = c.water ? -1. : m;
        f.head = c.bed + c.source.vertical_left + (total - m) / (c.deposit_density * c.cosine) + m / mobile_density;
        // The rate and frozen-gradient Jacobian depend on (m,D) and
        // the neighbours' profiles. An unchanged deposit can remobilize
        // if a nearby exit opens. Invalidate both rings for ANY change,
        // even one below the integration or settlement tolerances.
        const auto& row = cvode_rows[i];
        f.scratch = first_rates || m != row.mobile || total - m != row.deposited;
        inventory += total > 0.;
    }
    // The outer two land rings must stay empty, including during Newton
    // probes. Continue the collective callback, then discard this attempt
    // and replay with a wider stencil at the next synchronized decision.
    for (const auto i : guard)
        escaped |= y[i] != 0. || y[n + i] != 0.;
    first_rates = false;
    exchange_halo(comm, work, {&Surface::mobile, &Surface::head, &Surface::scratch});
    for (size_t i = 0; i < n; ++i)
    {
        auto& f = surfaces[i];
        f.active = f.scratch;
        if (!f.active)
            for (const auto& e : cells[i].edges)
                if (e.neighbour != exterior && surfaces[e.neighbour].scratch != 0.)
                    f.active = 1.;
    }
    // Both m and D evolve in a single nonlinear system. Even the stationary
    // gradient must be recomputed for a new iterate, including for an MPI peer.
    reconstruct_mobile();
    fit_gradients(work, true);
    if (lateral_mobility != mobility)
        exchange_halo(
            comm, work,
            {&Surface::mx, &Surface::my, &Surface::active, &Surface::gx, &Surface::gy, &Surface::bx, &Surface::by});
    else
        exchange_halo(comm, work, {&Surface::mx, &Surface::my, &Surface::active, &Surface::gx, &Surface::gy});
    prepare_edges();
    if (lateral_mobility != mobility)
        update_lateral_mobility();

    // A repeated state can have a nonzero rate. CVODE may recycle its
    // output vector, so always write every block, even on quiet ranks.
    for (const size_t i : rate_faces)
    {
        auto& row = cvode_rows[i];
        const double previous_m = row.mobile, previous_s = row.mobile + row.deposited;
        const double previous_rate = row.exchange.rate;
        row = {};
        const auto& c = cells[i];
        const double m = std::max(0., surfaces[i].mobile), d = std::max(0., y[n + i] - m);
        const double net = evaluate_edges<true>(work, i, row);
        const double exposure = snowslide::exposure_limit(row.downhill_grade, shelter_length, mobile_density);
        auto exchange = snowslide::exchange_rate(m, d, c.source.capacity_left, exposure, row.max_remobilization);
        // On a steep contour, replacing m by D can raise the surface enough
        // to reopen the exit. Include the stiff local exchange mode, holding
        // neighbouring heads and the reconstructed slopes fixed. Only damp
        // the Jacobian where the linearization would amplify an exchange at
        // constant m+D. The evaluated rate is unchanged.
        if (exchange.rate < m && exchange.d_deposit == 0.)
        {
            const bool lifting = exchange.d_mobile == 0.;
            const double slope = lifting ? row.lift_slope : row.exposure_slope;
            exchange.d_deposit = -slope / (c.deposit_density * c.cosine);
            if (!lifting || !row.deposit_only)
                exchange.d_mobile = std::max(exchange.d_deposit, exchange.d_mobile - slope / mobile_density);
        }
        row.total_rate = -net / c.area - row.export_rate;
        row.mobile = m;
        row.deposited = d;
        row.base_mobile_slope = exchange.d_mobile;
        if (same_trial)
        {
            // A frozen gradient misses changes in the accessible exit between
            // Newton iterates. Only use differences that the linear solve can
            // resolve. This changes the matrix, never the rates above.
            const double resolution = linear_tolerance_fraction * (cvode_abs_tol + cvode_rel_tol * m);
            const bool refined = snowslide::refine_exchange_slope(exchange, previous_rate, m - previous_m,
                                                                  m + d - previous_s, resolution);
            if (timing && refined)
                ++timing->exchange_secants;
        }
        row.exchange = exchange;
    }
    for (size_t i = 0; i < n; ++i)
    {
        auto& row = cvode_rows[i];
        // A secant belongs only to the trial that changed this face's m.
        // At zero change the original derivative applies, even if the
        // previous row was refined during the same Newton solve.
        if (!surfaces[i].active)
            row.exchange.d_mobile = row.base_mobile_slope;
        rates[n + i] = row.total_rate;
        rates[i] = row.total_rate - row.exchange.rate;
        rates[2 * n + i] = row.export_rate;
    }
    for (const auto i : guard)
        escaped |= rates[n + i] != 0.;
    if (timing)
    {
        ++timing->residuals;
        timing->inventory_faces += inventory;
        timing->residual_faces += rate_faces.size();
        timing->residual_seconds += std::chrono::duration<double>(Clock::now() - start).count();
    }
}

// The face with the most mobile snow need not be forcing retries. Count
// each violating face once per trial. One rejected trial can have many hits.
struct snowslide_pde::ProjectionStats
{
    enum Reason
    {
        inventory,
        exported,
        below_zero,
        above_total,
        nonfinite
    };
    std::array<size_t, 5> counts{};
    std::vector<size_t> hits;
    size_t most_hits{}, gid{};
    Reason reason{};
    double mobile{}, total{}, out{};

    void record(size_t n, size_t i, size_t global_id, Reason cause, double m, double s, double w)
    {
        if (hits.empty())
            hits.resize(n);
        ++counts[cause];
        if (++hits[i] > most_hits || (hits[i] == most_hits && global_id <= gid))
        {
            most_hits = hits[i];
            gid = global_id;
            reason = cause;
            mobile = m;
            total = s;
            out = w;
        }
    }

    // Extra reductions only at report time, outside the projection callback.
    std::string report(const boost::mpi::communicator& comm) const
    {
        const auto peak = boost::mpi::all_reduce(comm, most_hits, boost::mpi::maximum<size_t>());
        if (!peak)
            return {};
        auto sums = counts;
        boost::mpi::all_reduce(comm, counts.data(), static_cast<int>(counts.size()), sums.data(), std::plus<size_t>());
        const int owner =
            boost::mpi::all_reduce(comm, most_hits == peak ? comm.rank() : comm.size(), boost::mpi::minimum<int>());
        std::string example;
        if (comm.rank() == owner)
        {
            constexpr std::array names{"negative_total", "negative_export", "negative_mobile", "excess_mobile",
                                       "nonfinite"};
            example = fmt::format("projection_gid={} projection_hits={} projection_reason={} "
                                  "trial_mobile_mm={:.9g} trial_total_mm={:.9g} trial_export_mm={:.9g}",
                                  gid, peak, names[reason], mobile, total, out);
        }
        boost::mpi::broadcast(comm, example, owner);
        return fmt::format(" negative_total_hits={} negative_export_hits={} negative_mobile_hits={} "
                           "excess_mobile_hits={} nonfinite_hits={} {}",
                           sums[inventory], sums[exported], sums[below_zero], sums[above_total], sums[nonfinite],
                           example);
    }
};

bool snowslide_pde::cvode_project(std::span<const double> y, std::span<double> correction, ProjectionStats& stats) const
{
    auto& cells = work.cells;
    auto& surfaces = work.surfaces;
    // Changing the partition between m and D leaves S fixed. Reject any
    // correction to S or export beyond roundoff, even on a single face.
    const size_t n = cells.size();
    bool valid = true;
    for (size_t i = 0; i < n; ++i)
    {
        const double total = y[n + i], out = y[2 * n + i];
        const double m = std::clamp(y[i], 0., std::max(0., total));
        ProjectionStats::Reason reason;
        if (!std::isfinite(total + out + y[i]))
            reason = ProjectionStats::nonfinite;
        else if (total < -cells[i].roundoff_mm)
            reason = ProjectionStats::inventory;
        else if (out < -cells[i].roundoff_mm)
            reason = ProjectionStats::exported;
        else if (std::abs(m - y[i]) > cvode_abs_tol + cvode_rel_tol * m)
            reason = y[i] < 0. ? ProjectionStats::below_zero : ProjectionStats::above_total;
        else
        {
            correction[i] = m - y[i];
            correction[n + i] = std::max(0., -total);
            correction[2 * n + i] = std::max(0., -out);
            continue;
        }
        valid = false;
        stats.record(n, i, surfaces[i].global_id, reason, y[i], total, out);
    }
    return valid;
}

void snowslide_pde::expand_sweeps(size_t expanded)
{
    auto& cells = work.cells;
    // A dry row may have a nonzero upwind derivative. Follow the actual
    // matrix couplings from the RHS, including receivers arbitrarily far
    // down a local chute. Only rows outside this closure are guaranteed to
    // stay zero. Restore local index order to reproduce the dense sweeps.
    const auto n = cells.size();
    const bool from_halo = expanded != 0;
    const auto seeds = sweep_faces.size();
    while (expanded < sweep_faces.size() && sweep_faces.size() < n)
    {
        const auto i = sweep_faces[expanded++];
        for (const auto& edge : cells[i].edges)
        {
            const auto k = edge.neighbour;
            if (k >= n || cvode_rows[k].sweep)
                continue;
            for (size_t j = 0; j < 3; ++j)
                if (cells[k].edges[j].neighbour == i && cvode_rows[k].off_diagonal[j] != 0.)
                {
                    cvode_rows[k].sweep = true;
                    sweep_faces.push_back(k);
                    break;
                }
        }
    }
    if (from_halo || seeds != sweep_faces.size())
    {
        sweep_faces.clear();
        for (size_t i = 0; i < n; ++i)
            if (cvode_rows[i].sweep)
                sweep_faces.push_back(i);
    }
}

bool snowslide_pde::cvode_solve(const Comm& comm, double gamma, std::span<const double> y, std::span<const double> rhs,
                                std::span<double> correction)
{
    auto& cells = work.cells;
    auto& surfaces = work.surfaces;
    const auto start = timing ? Clock::now() : Clock::time_point{};
    const size_t n = cells.size();
    // CVODE's Newton RHS evaluation just refreshed the transport rows and
    // local exchange derivatives. Freeze the edge reconstruction and the
    // dependence of flux on deposit thickness in this approximate Jacobian only.
    //
    // CVODE can predict a negative inventory at a drying front. The rates
    // and J are evaluated at the feasible state P(y), not that predictor.
    // Start the Newton linearization there too. With d = P(y) - y, solve
    // (I - gamma J) x = b - d, then return d + x. For a donor draining
    // at k*m this recovers m_old/(1+gamma*k) at order one even when the
    // predictor is negative. No inventory is added to the accepted state.
    const auto mobile_shift = [&](size_t i) { return std::max(0., surfaces[i].mobile) - y[i]; };
    const auto total_shift = [&](size_t i) { return std::max(0., -y[n + i]); };
    const auto mobile_rhs = [&](size_t i) { return rhs[i] - mobile_shift(i); };
    const auto deposit_rhs = [&](size_t i) { return rhs[n + i] - total_shift(i) - mobile_rhs(i); };

    // For the shifted RHS the D equation is local:
    //   x_D = (b_D + gamma R_m x_m) / (1 - gamma R_D), b_D = b_S - b_m.
    // Adding the m and D equations cancels exchange. Substituting x_D
    // leaves just the existing one-layer Tpetra graph for the global solve.
    // Outlet export has no feedback and is recovered after the solve.
    sweep_faces.clear();
    for (size_t i = 0; i < n; ++i)
    {
        auto& row = cvode_rows[i];
        const auto& r = row.exchange;
        const double scale = gamma / (1. - gamma * r.d_deposit);
        const double storage = (1. + gamma * (r.d_mobile - r.d_deposit)) / (1. - gamma * r.d_deposit);
        row.shifted_diagonal = cells[i].area * storage + gamma * row.diagonal;
        row.shifted_rhs = cells[i].area * (mobile_rhs(i) - scale * r.d_deposit * deposit_rhs(i));
        row.sweep = row.shifted_rhs != 0.;
        if (row.sweep)
            sweep_faces.push_back(i);
    }

    // For short BDF steps the mass term dominates. Try a few symmetric
    // Gauss-Seidel sweeps before rebuilding ILUT. Reuse the stencil
    // flag for the increment. Cached head gradients must stay intact.
    for (auto& f : surfaces)
        f.scratch = 0.;
    const auto neighbours = [&](size_t i)
    {
        double sum = 0.;
        for (size_t j = 0; j < 3; ++j)
            if (const auto k = cells[i].edges[j].neighbour; k != exterior)
                sum += cvode_rows[i].off_diagonal[j] * surfaces[k].scratch;
        return gamma * sum;
    };
    const auto sweep = [&](size_t i)
    {
        const auto& row = cvode_rows[i];
        surfaces[i].scratch = (row.shifted_rhs - neighbours(i)) / row.shifted_diagonal;
    };
    // Recover total SWE from the same paired flux on both sides of every
    // edge, even when the linear solution is approximate. Recovering S
    // from the local deposit equation instead would put each unresolved
    // row residual into the mass budget. The total shift cancels here.
    const auto recover = [&](size_t i, double x, double off)
    {
        const auto& row = cvode_rows[i];
        correction[i] = mobile_shift(i) + x;
        correction[n + i] = rhs[n + i] - (gamma * row.diagonal * x + off) / cells[i].area;
        correction[2 * n + i] = rhs[2 * n + i] + gamma * row.export_speed * x;
    };
    const auto sweep_start = timing ? Clock::now() : Clock::time_point{};
    const double halo_before = timing ? timing->halo_seconds : 0.;
    const auto record_sweeps = [&]
    {
        if (timing)
        {
            ++timing->solve_attempts;
            timing->sweeps_seconds += std::chrono::duration<double>(Clock::now() - sweep_start).count() -
                                      (timing->halo_seconds - halo_before);
        }
    };
    size_t expanded = 0;
    for (int batch = 0; batch < 5; ++batch)
    {
        if (expanded < sweep_faces.size())
        {
            expand_sweeps(expanded);
            expanded = sweep_faces.size();
        }
        if (timing)
            timing->sweep_visits += sweep_faces.size();
        for (int pair = 0; pair < 2; ++pair)
        {
            for (const auto i : sweep_faces)
                sweep(i);
            for (auto it = sweep_faces.rbegin(); it != sweep_faces.rend(); ++it)
                sweep(*it);
        }
        exchange_halo(comm, work, {&Surface::scratch});
        if (timing)
            timing->local_sweeps += 2;

        // Check the full shifted system, including off-rank neighbours.
        // One reduction still decides whether all ranks can stop. Give
        // ordinary residual failures priority so the timing counter measures
        // only batches that would otherwise have ended the linear solve.
        enum SweepStatus
        {
            converged,
            refine_drying,
            refine_residual
        };
        auto status = converged;
        for (size_t i = 0; i < n; ++i)
        {
            auto& row = cvode_rows[i];
            const double x = surfaces[i].scratch, off = neighbours(i);
            // The halo can introduce work on a previously quiet rank.
            // Include it in the next batch if this one needs refinement.
            if (!row.sweep && off != 0.)
            {
                row.sweep = true;
                sweep_faces.push_back(i);
            }
            // Allow at most 1% of the local error scale for this inexact
            // linear solve. Scale by the smaller diagonal so this test
            // covers both the mobile increment and total SWE balance.
            const double weight = cvode_abs_tol + cvode_rel_tol * std::max(0., surfaces[i].mobile);
            const double residual = row.shifted_rhs - row.shifted_diagonal * x - off;
            const double error = std::abs(residual) / (weight * std::min(cells[i].area, row.shifted_diagonal));
            if (!std::isfinite(error) || error > linear_tolerance_fraction)
                status = refine_residual;
            recover(i, x, off);

            // The conservative total above differs from the local m+D
            // recovery by residual / area. In particular, the halo just
            // refreshed an off-rank x that this sweep had not yet seen.
            // A residual acceptable at 1% of atol can still overdraw a
            // nearly dry face. Resolve that discrepancy here, before the
            // projection asks CVODE to retry the entire interval. A negative
            // trial with a resolved row still goes to the projection check.
            const double limit = cells[i].roundoff_mm;
            if (status == converged && y[n + i] + correction[n + i] < -limit &&
                std::abs(residual) > limit * cells[i].area)
                status = refine_drying;
        }
        const auto worst = global_max(comm, status);
        if (timing && worst == refine_drying)
            ++timing->drying_refinements;
        if (worst == converged)
        {
            record_sweeps();
            if (timing)
            {
                timing->linear_seconds += std::chrono::duration<double>(Clock::now() - start).count();
                timing->linear_halo_seconds += timing->halo_seconds - halo_before;
            }
            return true;
        }
    }
    record_sweeps();
    // Most regions never reach Belos. Only allocate the graph on the
    // first fallback, using this region's communicator and original GIDs.
    if (!problem)
    {
        std::vector<size_t> rows(n);
        std::vector<std::array<size_t, 3>> columns(n);
        for (size_t i = 0; i < n; ++i)
        {
            rows[i] = surfaces[i].global_id;
            for (size_t j = 0; j < 3; ++j)
            {
                const auto k = cells[i].edges[j].neighbour;
                columns[i][j] = k == exterior ? exterior : surfaces[k].global_id;
            }
        }
        problem = std::make_unique<math::LinearAlgebra::NearestNeighborProblem>(comm, rows, columns);
    }
    problem->zeroSystem();
    for (size_t i = 0; i < n; ++i)
    {
        const auto gid = surfaces[i].global_id;
        const auto& row = cvode_rows[i];
        problem->matrixReplaceGlobalValues(gid, gid, row.shifted_diagonal);
        for (size_t j = 0; j < cells[i].edges.size(); ++j)
            if (row.off_diagonal[j] != 0.)
                problem->matrixSumIntoGlobalValues(gid, surfaces[cells[i].edges[j].neighbour].global_id,
                                                   gamma * row.off_diagonal[j]);
        problem->rhsSumIntoGlobalValue(gid, row.shifted_rhs);
    }

    const auto result =
        problem->Solve(false, timing ? &timing->ilut_seconds : nullptr, timing ? &timing->gmres_seconds : nullptr);
    if (result.converged)
    {
        // Belos returns owned increments. Refresh their ghosts once so the
        // conservative recovery also holds across partition boundaries.
        const auto x = problem->getSolutionView();
        for (size_t i = 0; i < n; ++i)
            surfaces[i].scratch = x[i];
        exchange_halo(comm, work, {&Surface::scratch});
        for (size_t i = 0; i < n; ++i)
            recover(i, x[i], neighbours(i));
        if (timing)
            sample_graph(comm);
    }
    if (timing)
    {
        ++timing->linear_solves;
        timing->gmres_iterations += result.numIters;
        timing->gmres_max_iterations = std::max(timing->gmres_max_iterations, result.numIters);
        timing->linear_seconds += std::chrono::duration<double>(Clock::now() - start).count();
        timing->linear_halo_seconds += timing->halo_seconds - halo_before;
    }
    return result.converged;
}

// Estimate the coverage of a hypothetical reduced Trilinos graph without
// changing the real matrix. Sample the full solved increment, including tiny
// nonzero entries beyond the mobile front. This is a proxy, not a proof
// that excluded rows may be dropped from an implicit solve.
void snowslide_pde::sample_graph(const Comm& comm)
{
    auto& cells = work.cells;
    auto& surfaces = work.surfaces;
    const auto start = Clock::now();
    auto& t = *timing;
    const auto n = cells.size();
    if (t.buffered.empty())
        t.buffered.resize(n);
    ++t.gmres_samples;
    const size_t previous_faces = t.gmres_faces;
    bool misses = false;
    for (size_t i = 0; i < n; ++i)
        if (surfaces[i].scratch != 0.)
        {
            ++t.gmres_faces;
            misses |= !t.buffered[i];
        }
    t.gmres_active_calls += t.gmres_faces != previous_faces;
    // A new Tpetra map would require all ranks to participate. Grow the
    // union only on a miss, keeping all previously buffered rows this event.
    if (global_max(comm, misses) > 0.)
    {
        ++t.graph_builds;
        for (size_t i = 0; i < n; ++i)
        {
            if (t.buffered[i])
                continue;
            bool needed = surfaces[i].scratch != 0.;
            for (const auto& e : cells[i].edges)
                if (e.neighbour != exterior && surfaces[e.neighbour].scratch != 0.)
                    needed = true;
            if (needed)
            {
                t.buffered[i] = 1;
                ++t.buffered_count;
            }
        }
    }
    t.buffer_faces += t.buffered_count;
    t.probe_seconds += std::chrono::duration<double>(Clock::now() - start).count();
}

// Keep work and physical diagnostics distinct. Every attempt (even one
// discarded on expansion) costs time, but only the final state is snow.
struct snowslide_pde::Summary
{
    size_t release_components{}, regions{}, local_regions{}, shared_regions{}, largest_region_faces{}, region_replays{},
        region_merges{}, region_faces{}, region_attempts{}, region_rounds{};
    size_t accepted{}, rejected{}, max_region_steps{}, at_cap{}, film_steps{}, mobile_tail_steps{}, step_mass_target{},
        step_99_99{}, residuals_99_99{}, linear_solves_99_99{}, gmres_iterations_99_99{}, step_budget{};
    double event_time{}, largest_step{}, step_limit{}, next_step{}, seconds_mass_target{}, seconds_99_99{},
        gmres_seconds_99_99{}, outside_halo_seconds{}, region_work_seconds{};
    math::CvodeIntegrator::Statistics iterations{};
    EventTiming calls{};
    ProjectionStats projections{};
    size_t residual_slots{}, sweep_slots{}, gmres_slots{}, rank_samples{};
};

bool snowslide_pde::integrate(const Comm& comm, size_t id, Field& state, Summary& summary)
{
    auto& cells = work.cells;
    const auto& surfaces = work.surfaces;
    const auto start = timing ? Clock::now() : Clock::time_point{};
    const bool distributed = comm.size() > 1;
    EventTiming before;
    if (timing)
    {
        timing->buffered.clear();
        timing->buffered_count = 0;
        before = *timing;
    }

    // Replay from the post-shelter release. A neighbouring region may
    // already have settled provisionally on the previous pass.
    escaped = false;
    state.assign(cells.size(), {});
    double local_release = 0.;
    for (size_t i = 0; i < cells.size(); ++i)
    {
        state[i].mobile = cells[i].source.mass;
        local_release += cells[i].area * state[i].mobile;
    }
    const double released = global_sum(comm, local_release);
    const double budget_kg = 1e-7 * std::max(1., released);
    // Bound the in-place addition on each face, and require most of the
    // release to have settled or exited even if it was thin everywhere.
    // Neither duplicating a valley nor adding a tiny quiet face should
    // tighten the event's mass allowance per avalanche.
    // An explicit zero retains the historical 99.99% safeguard.
    const double target_mass = released * (tail_rel_tol > 0. ? tail_rel_tol : milestone_fraction);
    snowslide::SettlementBudget step_budget;
    size_t above_limit = 0;
    double remaining = released;
    const auto unsettled = [&] { return remaining > target_mass || above_limit != 0; };
    double previous_mass = released, penultimate_mass = released;
    double event_time = 0., step_limit = step_limits.active, largest_step = 0.;
    double seconds_99_99 = 0., gmres_seconds_99_99 = 0.;
    size_t steps_at_cap = 0, step_99_99 = 0, film_steps = 0;
    bool film = false;
    size_t step_mass_target = 0, mobile_tail_steps = 0;
    double seconds_mass_target = 0.;
    const bool use_mobile_tail = cvode_tail_mobile_abs_tol != cvode_abs_tol && tail_abs_tol > 0.;
    bool mobile_tail = false;
    size_t residuals_99_99 = 0, linear_solves_99_99 = 0, gmres_iterations_99_99 = 0;
    math::CvodeIntegrator::Statistics stats{};
    ProjectionStats projections;
    const auto failures = [&] { return stats.error_failures + stats.step_solve_failures + stats.projection_failures; };
    // Only sum face counts at report time. All ranks enter this reduction
    // before the rank-zero-only formatting of event_status().
    const auto secant_status = [&]() -> std::string
    {
        if (!timing)
            return {};
        return fmt::format(
            " exchange_secants={}",
            boost::mpi::all_reduce(comm, timing->exchange_secants - before.exchange_secants, std::plus<size_t>()));
    };
    const auto event_status = [&]
    {
        const double step = stats.next_step > 0. ? std::min(step_limit, stats.next_step) : step_limit;
        auto status = fmt::format(
            "event_step={:.6g} cvode_abs_tol={:.6g} cvode_rel_tol={:.6g} "
            "cvode_order={} newton_iterations={} event_time={:.6g} next_step={:.6g} "
            "step_limit={:.6g} largest_step={:.6g} cap_fraction={:.4f} step_99_99={} "
            "error_test_failures={} nonlinear_failures={} projection_failures={} step_solve_failures={} "
            "linear_failures={} projection_bdf1={} projection_bdf2={} defect_corrections={} "
            "released_kg={:.9g} "
            "remaining_kg={:.9g} target_kg={:.9g} mobility_length_m={:.6g} lateral_mobility_length_m={:.6g} "
            "region_id={} tail_limit_mm={:.9g} above_limit_faces={} "
            "step_budget={}",
            step_limits.active, cvode_abs_tol, cvode_rel_tol, stats.last_order, stats.nonlinear_iterations, event_time,
            step, step_limit, largest_step, stats.steps ? static_cast<double>(steps_at_cap) / stats.steps : 0.,
            step_99_99, stats.error_failures, stats.nonlinear_failures, stats.projection_failures,
            stats.step_solve_failures, stats.linear_failures, stats.first_order_projection_failures,
            stats.projection_failures - stats.first_order_projection_failures, stats.defect_corrections, released,
            remaining, target_mass, mobility, lateral_mobility, id, tail_abs_tol, above_limit, step_budget.limit);
        status += fmt::format(" cvode_tail_mobile_abs_tol={:.9g} mobile_tail_steps={} step_mass_target={}",
                              cvode_tail_mobile_abs_tol, mobile_tail_steps, step_mass_target);
        status += fmt::format(" film_steps={}", film_steps);
        if (timing)
            status += fmt::format(" seconds_mass_target={:.6f} drying_refinements={} halo_rounds={}",
                                  seconds_mass_target, timing->drying_refinements - before.drying_refinements,
                                  timing->halo_rounds - before.halo_rounds);
        return status;
    };
    // A few mm on a large face can account for the entire remaining mass.
    // Only scan for the peak at progress reports, budget reviews or
    // failure. All ranks participate, even when only rank zero logs.
    const auto peak_swe = [&]
    {
        double peak = 0.;
        for (const auto& s : state)
            peak = std::max(peak, s.mobile);
        return global_max(comm, peak);
    };
    const auto peak_status = [&](double peak, const std::vector<double>* rates = nullptr)
    {
        size_t gid = std::numeric_limits<size_t>::max();
        size_t index = 0;
        for (size_t i = 0; i < state.size(); ++i)
            if (state[i].mobile == peak && surfaces[i].global_id < gid)
            {
                gid = surfaces[i].global_id;
                index = i;
            }
        auto owner_gid = gid;
#ifdef USE_MPI
        owner_gid = boost::mpi::all_reduce(comm, gid, boost::mpi::minimum<size_t>());
#endif
        const bool owns_peak = gid == owner_gid && index < cells.size();
        const double kg = global_max(comm, owns_peak ? cells[index].area * peak : 0.);
        std::string details;
        if (rates)
        {
            // Only the owner contributes. Report signed rates at the accepted
            // state, which can differ substantially from the last Newton probe.
            std::array<double, 5> local{}, values{};
            if (owns_peak)
            {
                const auto& row = cvode_rows[index];
                local = {row.mobile + row.deposited,
                         snowslide::exposure_limit(row.downhill_grade, shelter_length, mobile_density),
                         row.max_remobilization, row.exchange.rate, (*rates)[state.size() + index]};
            }
            boost::mpi::all_reduce(comm, local.data(), static_cast<int>(local.size()), values.data(),
                                   std::plus<double>());
            details = fmt::format(" peak_total_mm={:.9g} peak_exposure_mm={:.9g} peak_lift_rate={:.9g}"
                                  " peak_exchange_rate={:.9g} peak_transport_rate={:.9g}",
                                  values[0], values[1], values[2], values[3], values[4]);
        }
        const auto secants = secant_status();
        return fmt::format("peak_mobile_mm={:.9g} peak_mobile_gid={} peak_mobile_kg={:.9g}"
                           " previous_kg={:.9g} penultimate_kg={:.9g}{}{}{}",
                           peak, owner_gid, kg, previous_mass, penultimate_mass, details, secants,
                           projections.report(comm));
    };
    const auto record_milestone = [&]
    {
        if (!step_mass_target && remaining <= target_mass)
        {
            step_mass_target = stats.steps;
            if (timing)
                seconds_mass_target = std::chrono::duration<double>(Clock::now() - start).count();
        }
        // Record the first crossing only. Fresh deposits can become mobile again,
        // so this milestone never decides whether an event can stop.
        if (step_99_99 == 0 && remaining <= released * milestone_fraction)
        {
            step_99_99 = stats.steps;
            if (timing)
            {
                seconds_99_99 = std::chrono::duration<double>(Clock::now() - start).count();
                residuals_99_99 = timing->residuals - before.residuals;
                linear_solves_99_99 = timing->linear_solves - before.linear_solves;
                gmres_iterations_99_99 = timing->gmres_iterations - before.gmres_iterations;
                gmres_seconds_99_99 = timing->gmres_seconds - before.gmres_seconds;
            }
        }
    };
    {
        const size_t n = cells.size();
        initial.assign(3 * n, 0.);
        // On small releases, even 1e-9 mm over a large triangle can
        // consume the entire mass budget. Limit a single component's
        // correction to one interval's share. The final audit checks
        // the combined effect of all faces and both inventories.
        const double correction_kg = budget_kg / step_budget.initial;
        for (size_t i = 0; i < n; ++i)
        {
            initial[i] = initial[n + i] = state[i].mobile;
            cells[i].roundoff_mm = std::min(mass_roundoff_mm, correction_kg / cells[i].area);
        }
        cvode_rows.assign(n, {});
        first_rates = true;
        try
        {
            // Give an updated exchange slope time to converge. CVODE still
            // cuts the interval on divergence and performs its error test.
            // A single draining triangle must have the same error budget
            // whether the rest of the catchment has two or two million faces.
            const math::CvodeIntegrator::Options options{.absolute_tolerance = cvode_abs_tol,
                                                         .relative_tolerance = cvode_rel_tol,
                                                         .max_step = step_limits.active,
                                                         .max_order = cvode_max_order,
                                                         .max_nonlinear_iterations = 6,
                                                         .componentwise_control = true,
                                                         .tolerance_blocks = use_mobile_tail ? 3u : 1u};
            double previous_time = -1.;
            math::CvodeIntegrator integrator(
                comm, initial, options,
                [&](double t, auto y, auto rates)
                {
                    // A new interval or a retry at a shorter interval has a
                    // different endpoint. Never carry a slope across them.
                    cvode_rates(comm, y, rates, t == previous_time);
                    previous_time = t;
                },
                [&](double gamma, auto y, auto b, auto x) { return cvode_solve(comm, gamma, y, b, x); },
                [&](auto y, auto x) { return cvode_project(y, x, projections); },
                [&](auto y, auto dx)
                {
                    // At order one a dry donor has no outgoing flux, so an
                    // overdrawn total cannot be a converged implicit step.
                    for (size_t i = 0; i < n; ++i)
                        if (y[n + i] + dx[n + i] < -cells[i].roundoff_mm)
                            return true;
                    return false;
                });
            // Only the accepted state is visible outside CVODE. Check the
            // local SWE and global mass after every accepted step,
            // including one opportunity for a sub-threshold release to move.
            do
            {
                const auto y = integrator.step(&stats);
                event_time = integrator.time();
                largest_step = std::max(largest_step, stats.last_step);
                steps_at_cap += stats.last_step >= step_limit * (1. - 1e-12);
                film_steps += film;
                bool bad_state = false, thicker_than_film = false;
                double local_mass = 0.;
                size_t local_above = 0;
                for (size_t i = 0; i < n; ++i)
                {
                    // The BDF history update can leave signed roundoff after
                    // projection. The final domain mass audit is unconditional.
                    const double total = std::max(0., y[n + i]);
                    const double m = std::clamp(y[i], 0., total);
                    state[i] = {m, total - m, std::max(0., y[2 * n + i])};
                    bad_state |= std::min({y[i], y[n + i], y[2 * n + i]}) < -mass_roundoff_mm ||
                                 !std::isfinite(y[i] + y[n + i] + y[2 * n + i]);
                    local_mass += cells[i].area * m;
                    local_above += tail_abs_tol > 0. && m > tail_abs_tol;
                    thicker_than_film |= total > snowslide::EventStepLimits::film_mm;
                }
                penultimate_mass = previous_mass;
                previous_mass = remaining;
                // Include the accepted projection in the guard check. Every
                // owner must abandon this history at the same step.
                for (const auto i : guard)
                    escaped |= y[i] != 0. || y[n + i] != 0.;
                // Use the same reduction for settlement, guard contact and the
                // next ceiling. A single thick face vetoes film mode on all owners.
                const std::array local = {bad_state ? std::numeric_limits<double>::infinity() : local_mass,
                                          static_cast<double>(local_above), double(escaped), double(thicker_than_film)};
                auto sums = local;
#ifdef USE_MPI
                if (distributed)
                    boost::mpi::all_reduce(comm, local.data(), static_cast<int>(local.size()), sums.data(),
                                           std::plus<double>());
#endif
                remaining = sums[0];
                above_limit = static_cast<size_t>(sums[1]);
                if (!std::isfinite(remaining))
                    throw std::runtime_error("invalid accepted mass");
                escaped = sums[2] > 0.;
                if (escaped)
                    break;
                record_milestone();
                // Decide from the global accepted mass, never a rank-local
                // face count. The following interval can use a different
                // absolute error scale for m only. S and export retain their
                // weights, as do the projection and linear defect checks.
                // Fresh deposits may lift again, so switch back immediately
                // after any accepted rebound above the mass target.
                mobile_tail_steps += mobile_tail;
                const bool next_tail = use_mobile_tail && remaining <= target_mass && above_limit != 0;
                if (next_tail != mobile_tail)
                {
                    mobile_tail = next_tail;
                    integrator.set_block_absolute_tolerance(0, mobile_tail ? cvode_tail_mobile_abs_tol : cvode_abs_tol);
                }
                // CVODE reports its next proposal *after* applying hmax.
                // In auto mode allow a larger ceiling when it stays at the
                // cap. CVODE still chooses and error-tests the actual step.
                const bool capped = std::min(stats.last_step, stats.next_step) >= step_limit * (1. - 1e-12);
                film = sums[3] == 0.;
                const double limit = step_limits.next(step_limit, capped, remaining <= 0.1 * released, film);
                if (limit != step_limit)
                {
                    step_limit = limit;
                    integrator.set_max_step(limit);
                }
                // Only long events pay for a global peak reduction. The
                // decision is identical on every rank, even without timing.
                const bool review = stats.steps % step_budget.interval == 0 && unsettled();
                if (review || (timing && (stats.steps == 1000 || stats.steps == 10000)))
                {
                    const double peak = peak_swe();
                    const double previous_peak = step_budget.previous_peak;
                    const double previous_review_mass = step_budget.previous_remaining;
                    const bool proceed =
                        !review || step_budget.review(stats.steps, peak, tail_abs_tol, remaining, target_mass);
                    if (timing || !proceed)
                    {
                        // Evaluate the accepted state even on budget failure.
                        // The last Newton probe can have different rates.
                        // This sample is diagnostic only. Keep the collective
                        // guard verdict from the accepted step on every rank.
                        cvode_rates(comm, y, initial, false);
                        escaped = false;
                        auto details = peak_status(peak, &initial);
                        // A thin film on a different face can dominate the
                        // BDF error estimate. Sample only at these reports.
                        const auto error = integrator.local_error_peak();
                        const double worst = global_max(comm, error.weighted);
                        if (worst > 0.)
                        {
                            const int owner = boost::mpi::all_reduce(
                                comm, error.weighted == worst ? comm.rank() : comm.size(), boost::mpi::minimum<int>());
                            std::string sample;
                            if (comm.rank() == owner)
                            {
                                constexpr std::array names{"mobile", "total", "export"};
                                const size_t i = error.index % n;
                                sample = fmt::format(" error_gid={} error_field={} weighted_error={:.9g} "
                                                     "error_mm={:.9g} error_mobile_mm={:.9g}",
                                                     surfaces[i].global_id, names[error.index / n], worst, error.error,
                                                     state[i].mobile);
                            }
                            boost::mpi::broadcast(comm, sample, owner);
                            details += sample;
                        }
                        if (comm.rank() == 0)
                            SPDLOG_INFO("[snowslide_pde] {} accepted={} rejected={} {} {} previous_peak_mm={:.9g} "
                                        "previous_review_kg={:.9g}",
                                        proceed ? "in progress" : "step budget exhausted", stats.steps, failures(),
                                        event_status(), details, previous_peak, previous_review_mass);
                    }
                    if (!proceed)
                        throw std::runtime_error("event did not settle");
                    if (stats.steps == step_budget.initial)
                    {
                        // Preserve all pre-extension projection thresholds.
                        // Debit any existing mass error before sharing the
                        // remaining budget over both possible extra blocks.
                        double inventory = 0.;
                        for (size_t i = 0; i < n; ++i)
                            inventory += cells[i].area * (state[i].mobile + state[i].deposited + state[i].exported);
                        const double used = std::abs(global_sum(comm, inventory) - released);
                        if (!(used <= budget_kg))
                            throw std::runtime_error("mass balance failed before extending the event");
                        const double allowance = (budget_kg - used) / (step_budget.maximum - step_budget.initial);
                        for (auto& c : cells)
                            c.roundoff_mm = std::min(c.roundoff_mm, allowance / c.area);
                    }
                }
            } while (unsettled());
        }
        catch (const std::exception& e)
        {
            // A trial can touch a guard before CVODE returns an accepted
            // step. Only that failure is recoverable by rebuilding the region.
            if (global_max(comm, escaped) > 0.)
                escaped = true;
            else
            {
                const auto peak = peak_status(peak_swe());
                throw std::runtime_error(fmt::format("snowslide_pde CVODE failed ({}), accepted={} rejected={} {} {}",
                                                     e.what(), stats.steps, failures(), event_status(), peak));
            }
        }
    }

    if (timing)
    {
        // Count all rejected probes. Keep the worst single attempt's
        // face and trial without retaining every region's per-face array.
        auto& all = summary.projections;
        for (size_t i = 0; i < all.counts.size(); ++i)
            all.counts[i] += projections.counts[i];
        if (projections.most_hits > all.most_hits)
        {
            all.most_hits = projections.most_hits;
            all.gid = projections.gid;
            all.reason = projections.reason;
            all.mobile = projections.mobile;
            all.total = projections.total;
            all.out = projections.out;
        }
        // Denominators cover the actual compact rows on this owner.
        const auto& t = *timing;
        const size_t n = cells.size();
        summary.residual_slots += n * (t.residuals - before.residuals);
        summary.sweep_slots += n * ((t.local_sweeps - before.local_sweeps) / 2);
        summary.gmres_slots += n * (t.gmres_samples - before.gmres_samples);
        summary.rank_samples += t.gmres_samples - before.gmres_samples;
        // CVODE counts are identical on all owners of a region.
        if (comm.rank() == 0)
        {
            summary.accepted += stats.steps;
            summary.rejected += failures();
            summary.max_region_steps = std::max(summary.max_region_steps, size_t(stats.steps));
            summary.step_budget = std::max(summary.step_budget, size_t(step_budget.limit));
            summary.at_cap += steps_at_cap;
            summary.film_steps += film_steps;
            summary.mobile_tail_steps += mobile_tail_steps;
            summary.step_mass_target += step_mass_target;
            summary.seconds_mass_target += seconds_mass_target;
            summary.region_work_seconds += std::chrono::duration<double>(Clock::now() - start).count();
            summary.step_99_99 += step_99_99;
            summary.seconds_99_99 += seconds_99_99;
            summary.residuals_99_99 += residuals_99_99;
            summary.linear_solves_99_99 += linear_solves_99_99;
            summary.gmres_iterations_99_99 += gmres_iterations_99_99;
            summary.step_limit = std::max(summary.step_limit, step_limit);
            summary.largest_step = std::max(summary.largest_step, largest_step);
            summary.event_time = std::max(summary.event_time, event_time);
            summary.next_step = std::max(summary.next_step, std::min(stats.next_step, step_limit));
            auto& it = summary.iterations;
            it.last_order = std::max(it.last_order, stats.last_order);
            it.nonlinear_iterations += stats.nonlinear_iterations;
            it.error_failures += stats.error_failures;
            it.nonlinear_failures += stats.nonlinear_failures;
            it.projection_failures += stats.projection_failures;
            it.step_solve_failures += stats.step_solve_failures;
            it.linear_failures += stats.linear_failures;
            it.first_order_projection_failures += stats.first_order_projection_failures;
            it.defect_corrections += stats.defect_corrections;
            summary.calls.residuals += t.residuals - before.residuals;
            summary.calls.linear_solves += t.linear_solves - before.linear_solves;
            summary.calls.local_sweeps += t.local_sweeps - before.local_sweeps;
            summary.calls.drying_refinements += t.drying_refinements - before.drying_refinements;
            summary.calls.halo_rounds += t.halo_rounds - before.halo_rounds;
            summary.calls.gmres_iterations += t.gmres_iterations - before.gmres_iterations;
            summary.calls.solve_attempts += t.solve_attempts - before.solve_attempts;
            summary.calls.gmres_samples += t.gmres_samples - before.gmres_samples;
            summary.calls.graph_builds += t.graph_builds - before.graph_builds;
        }
        summary.gmres_seconds_99_99 += gmres_seconds_99_99;
    }
    if (escaped)
        return false;

    // Check every accepted region as well as the full-domain ledger,
    // so opposite errors on independent slides cannot cancel.
    double inventory = 0.;
    for (size_t i = 0; i < cells.size(); ++i)
        inventory += cells[i].area * (state[i].mobile + state[i].deposited + state[i].exported);
    if (!(std::abs(global_sum(comm, inventory) - released) <= budget_kg))
        throw std::runtime_error(fmt::format("SnowSlide region {} failed mass balance", id));
    return true;
}

void snowslide_pde::exchange_labels(const Comm& world, std::vector<size_t>& values, std::vector<size_t>& send)
{
    // Use native integer labels (including SIZE_MAX) and the mesh wire
    // order. No physical halo is in flight during the discovery pass.
    const auto type = boost::mpi::get_mpi_datatype<size_t>(exterior);
    size_t requests = 0;
    for (const auto& p : grid.halo_peers)
    {
        MPI_Irecv(values.data() + p.first_ghost, static_cast<int>(p.ghost_count), type, p.rank, p.tag, world,
                  &grid.halo_requests[requests++]);
    }
    size_t offset = 0;
    for (const auto& p : grid.halo_peers)
    {
        const auto begin = offset;
        for (const auto i : p.owned)
            send[offset++] = values[i];
        MPI_Isend(send.data() + begin, static_cast<int>(p.owned.size()), type, p.rank, p.tag, world,
                  &grid.halo_requests[requests++]);
    }
    if (requests)
        MPI_Waitall(static_cast<int>(requests), grid.halo_requests.data(), MPI_STATUSES_IGNORE);
}

void snowslide_pde::prepare_region(const snowslide::Region& region, const std::vector<size_t>& labels,
                                   const std::vector<size_t>& boundary, std::vector<size_t>& index)
{
    const size_t n = region.faces.size();
    work.cells.resize(n);
    work.surfaces.resize(n);
    work.lateral_edges.resize(grid.lateral_edges.empty() ? 0 : n);
    guard.clear();
    for (size_t k = 0; k < n; ++k)
    {
        const auto i = region.faces[k];
        index[i] = k;
        work.cells[k] = grid.cells[i];
        work.surfaces[k] = grid.surfaces[i];
        if (!work.lateral_edges.empty())
            work.lateral_edges[k] = grid.lateral_edges[i];

        // The skew correction uses the neighbours' fitted gradients. Monitor
        // both the cut ring and its neighbours, including across MPI cuts.
        bool monitor = boundary[i] != 0;
        for (const auto j : neighbours[i])
            if (j != exterior && boundary[j])
                monitor = true;
        if (monitor)
            guard.push_back(k);
    }

    // Filter the original send and receive plans identically. Each direction
    // can have a different count, and an owner may send to several peers.
    size_t peers = 0;
    if (region.ranks.size() > 1)
        for (const auto& p : grid.halo_peers)
        {
            const auto pos = std::lower_bound(region.ranks.begin(), region.ranks.end(), p.rank);
            if (pos == region.ranks.end() || *pos != p.rank)
                continue;
            if (peers == work.halo_peers.size())
                work.halo_peers.emplace_back();
            auto& peer = work.halo_peers[peers];
            peer.rank = static_cast<int>(pos - region.ranks.begin());
            peer.tag = p.tag;
            peer.first_ghost = work.surfaces.size();
            peer.owned.clear();
            for (const auto i : p.owned)
                if (labels[i] == region.id)
                    peer.owned.push_back(static_cast<int>(index[i]));
            for (size_t j = p.first_ghost; j < p.first_ghost + p.ghost_count; ++j)
                if (labels[j] == region.id)
                {
                    index[j] = work.surfaces.size();
                    work.surfaces.push_back(grid.surfaces[j]);
                }
            peer.ghost_count = work.surfaces.size() - peer.first_ghost;
            if (peer.ghost_count || !peer.owned.empty())
            {
                peer.send.resize(max_fields * peer.owned.size());
                peer.receive.resize(max_fields * peer.ghost_count);
                ++peers;
            }
        }
    work.halo_peers.resize(peers);
    work.halo_requests.resize(2 * peers);

    // Only a true domain edge may export. A cut neighbour is temporarily
    // impermeable like water, even on a face with another edge at an outlet.
    const auto masked = work.surfaces.size();
    work.surfaces.push_back({exterior, -1.});
    for (auto& c : work.cells)
        for (auto& e : c.edges)
            if (e.neighbour != exterior)
                e.neighbour = labels[e.neighbour] == region.id ? index[e.neighbour] : masked;
}

void snowslide_pde::route(const Comm& world, Field& state, Summary& summary)
{
    const size_t n = grid.cells.size();
    const int rank = world.rank();
    // Same wire layout for the flood fill, label propagation and guards.
    size_t send_count = 0;
    for (const auto& peer : grid.halo_peers)
        send_count += peer.owned.size();
    std::vector<size_t> send(send_count);
    const auto exchange = [&](std::vector<size_t>& values) { exchange_labels(world, values, send); };
    const auto components = [&](const auto& mask)
    { return snowslide::regions(world, neighbours, gids, mask, exchange); };
    std::vector<unsigned char> included(n), previous_root(n);
    std::vector<size_t> labels(gids.size(), exterior), boundary(gids.size(), exterior);
    std::vector<size_t> completed(n, exterior), index(gids.size());
    // Visit the new frontier and the partition cut in each layer. A
    // long narrow chute should not require a whole-partition scan per hop.
    std::vector<size_t> frontier, next;
    std::vector<std::pair<size_t, size_t>> cut;
    for (size_t i = 0; i < n; ++i)
        for (auto j : neighbours[i])
            if (j >= n && j != exterior)
                cut.emplace_back(i, j);
    for (size_t i = 0; i < n; ++i)
        if (grid.cells[i].source.mass > 0.)
        {
            included[i] = 1;
            frontier.push_back(i);
            boundary[i] = 0;
        }
    if (timing)
        for (const auto& r : components(included))
            summary.release_components += r.ranks.front() == rank;

    auto owners = world.group();
    const auto communicator = [&](const auto& ranks)
    {
        if (ranks.size() == 1)
            return Comm(MPI_COMM_SELF, boost::mpi::comm_attach);
        if (ranks.size() == static_cast<size_t>(world.size()))
            return world;
        auto members = owners.include(ranks.begin(), ranks.end());
        MPI_Comm raw;
        MPI_Comm_create_group(world, members, 0, &raw);
        return Comm(raw, boost::mpi::comm_take_ownership);
    };

    int width = buffer_rings;
    while (true)
    {
        // boundary doubles as a distance field. Only the preceding ring feeds
        // the next, so an in-place scan cannot skip a ring on one partition.
        for (int depth = 0; depth < width; ++depth)
        {
            exchange(boundary);
            next.clear();
            const auto visit = [&](size_t i)
            {
                if (i < n && !included[i])
                {
                    included[i] = 1;
                    boundary[i] = depth + 1;
                    next.push_back(i);
                }
            };
            for (const auto i : frontier)
                for (const auto j : neighbours[i])
                    visit(j);
            for (const auto& [i, ghost] : cut)
                if (boundary[ghost] == static_cast<size_t>(depth))
                    visit(i);
            frontier.swap(next);
            // Avoid an extra global reduction on ordinary short buffers.
            // A very wide reference buffer may exhaust all reachable land.
            if (depth + 1 < width && (depth + 1) % 8 == 0 && global_max(world, !frontier.empty()) == 0.)
                break;
        }

        const auto regions = components(included);
        for (const auto& r : regions)
            for (const auto i : r.faces)
            {
                previous_root[i] = labels[i] == gids[i];
                labels[i] = r.id;
            }
        exchange(labels);
        std::fill(boundary.begin(), boundary.end(), 0);
        for (const auto& r : regions)
            for (const auto i : r.faces)
                for (const auto j : neighbours[i])
                    if (j != exterior && labels[j] == exterior)
                        boundary[i] = 1;
        exchange(boundary);

        // Count the final cover once. Attempts and merges accumulate across
        // rounds, including work discarded when a moving front hits a guard.
        summary.region_rounds += rank == 0;
        summary.regions = summary.local_regions = summary.shared_regions = 0;
        summary.region_faces = summary.largest_region_faces = 0;
        bool retry = false;
        std::string error;
        // Members enter overlapping groups in the same global ID order. Quiet
        // ranks need no communicator and wait only at the round reductions.
        for (const auto& r : regions)
        {
            const auto comm = communicator(r.ranks);
            std::array<size_t, 3> counts{r.faces.size(), 0, 0};
            for (const auto i : r.faces)
            {
                counts[1] += completed[i] == r.id;
                counts[2] += previous_root[i];
            }
            if (r.ranks.size() > 1)
                MPI_Allreduce(MPI_IN_PLACE, counts.data(), 3, boost::mpi::get_mpi_datatype<size_t>(exterior), MPI_SUM,
                              comm);
            const auto [faces, finished, prior] = counts;
            if (rank == r.ranks.front())
            {
                ++summary.regions;
                summary.local_regions += r.ranks.size() == 1;
                summary.shared_regions += r.ranks.size() > 1;
                summary.region_faces += faces;
                summary.largest_region_faces = std::max(summary.largest_region_faces, faces);
            }
            if (finished == faces)
                continue;
            if (rank == r.ranks.front())
            {
                ++summary.region_attempts;
                summary.region_replays += prior > 0;
                if (prior > 1)
                    summary.region_merges += prior - 1;
            }
            try
            {
                // A growing mask may absorb a previously settled region. Its
                // original release is still in grid, never advance old deposits
                // a second time. Overwrite state only after a complete solve.
                prepare_region(r, labels, boundary, index);
                if (integrate(comm, r.id, regional_state, summary))
                {
                    for (const auto i : r.faces)
                    {
                        completed[i] = r.id;
                        state[i] = regional_state[index[i]];
                    }
                }
                else
                {
                    retry = true;
                    for (const auto i : r.faces)
                        completed[i] = exterior;
                }
            }
            catch (const std::runtime_error& e)
            {
                if (error.empty())
                    error = fmt::format("snowslide_pde region {} failed: {}", r.id, e.what());
            }
            catch (...)
            {
                // Other ranks may still be waiting to enter later groups.
                if (error.empty())
                    error = fmt::format("snowslide_pde region {} failed: {}", r.id,
                                        boost::current_exception_diagnostic_information());
            }
            problem.reset(); // release Tpetra's references before the communicator
        }
        const int first_error =
            boost::mpi::all_reduce(world, error.empty() ? world.size() : rank, boost::mpi::minimum<int>());
        if (first_error < world.size())
        {
            boost::mpi::broadcast(world, error, first_error);
            CHM_THROW_EXCEPTION(module_error, error);
        }
        if (!boost::mpi::all_reduce(world, static_cast<int>(retry), boost::mpi::maximum<int>()))
            break;

        // The next dilation starts only at failed regions. Touching a
        // completed mask will merge the two before either is solved again.
        frontier.clear();
        std::fill(boundary.begin(), boundary.end(), exterior);
        for (size_t i = 0; i < n; ++i)
            if (included[i] && completed[i] == exterior)
            {
                boundary[i] = 0;
                frontier.push_back(i);
            }
        width = width < 32 ? 2 * width : 64;
    }
}

void snowslide_pde::run(mesh& domain)
{
    auto& cells = grid.cells;
    auto& surfaces = grid.surfaces;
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
        surfaces[i].gx = surfaces[i].gy = 0.;
        surfaces[i].active = 0.; // A quiet step never enters the rate callback.
    }
    if (global_max(domain->_comm_world, invalid) > 0)
        CHM_THROW_EXCEPTION(module_error, "snowslide_pde received inconsistent SWE or snow depth");
    // Skip both release halos on quiet timesteps. Only actual release contributes
    // to the mass budget, the stopping criterion and the gross snow-column transfer.
    eligible = global_sum(domain->_comm_world, eligible);
    const double released = eligible > 0. ? initialize_release(domain) : 0.;
    const double budget_kg = 1e-7 * std::max(1.0, released);
    Summary summary;
    if (timing && domain->_comm_world.rank() == 0)
        summary.calls.halo_rounds = timing->halo_rounds;
    if (released > 0.)
    {
        summary.outside_halo_seconds = timing ? timing->halo_seconds : 0.;
        route(domain->_comm_world, state, summary);
        // Expose the converged state, never a Newton probe from a replay.
        for (size_t i = 0; i < cells.size(); ++i)
        {
            const auto& c = cells[i];
            if (c.water)
                continue;
            auto& surface = surfaces[i];
            surface.mobile = state[i].mobile;
            surface.head = c.bed + c.source.vertical_left + state[i].deposited / (c.deposit_density * c.cosine) +
                           surface.mobile / mobile_density;
            surface.active = state[i].mobile > 0. || state[i].deposited > 0.;
        }
        const double before = timing ? timing->halo_seconds : 0.;
        exchange_halo(domain->_comm_world, grid, {&Surface::mobile, &Surface::head});
        fit_gradients(grid, false);
        if (timing && domain->_comm_world.rank() == 0)
            ++summary.calls.halo_rounds;
        if (timing)
            summary.outside_halo_seconds += timing->halo_seconds - before;
    }
    else if (timing)
        summary.outside_halo_seconds = timing->halo_seconds;

    // Assign the mobile remainder to its current faces. Peak mobile SWE describes the
    // largest local addition at this point. The budget includes both deposits and outlet export.
    double accounted = 0;
    for (size_t i = 0; i < state.size(); ++i)
    {
        state[i].deposited += state[i].mobile;
        accounted += cells[i].area * (state[i].deposited + state[i].exported);
    }
    const double imbalance = global_sum(domain->_comm_world, accounted) - released;
    if (!std::isfinite(imbalance) || std::abs(imbalance) > budget_kg)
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
        // Publish the work fields once per CHM step. The inner loop uses
        // compact local storage instead of looking up variables on CGAL faces.
        const auto& surface = surfaces[i];
        (*f)[mobile_key] = surface.mobile;
        (*f)[head_key] = surface.head;
        (*f)[gx_key] = surface.gx;
        (*f)[gy_key] = surface.gy;
        (*f)[active_key] = surface.active;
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
        report(domain->_comm_world, summary, state, eligible, released,
               std::chrono::duration<double>(Clock::now() - start).count());
}

void snowslide_pde::report(const Comm& world, Summary& s, const Field& state, double eligible, double released,
                           double seconds)
{
    auto& t = *timing;
    auto& calls = s.calls;
    auto& it = s.iterations;
    size_t faces = grid.cells.size();
    double peak = 0., remaining = 0.;
    for (size_t i = 0; i < state.size(); ++i)
    {
        peak = std::max(peak, state[i].mobile);
        remaining += grid.cells[i].area * state[i].mobile;
    }
    const auto ratio = [](size_t visits, size_t slots) { return slots ? double(visits) / slots : 0.; };
    double rank_fraction = ratio(t.gmres_faces, s.gmres_slots);
    double halo = t.halo_seconds, ilut = t.ilut_seconds, total = seconds;
    // Pack like-typed fields into a handful of reductions once per CHM
    // timestep. Do not ask unrelated ranks to synchronize per avalanche.
    const auto combine = [&]<class Op, class T>(Op op, T& first, auto&... rest)
    {
        std::array<T, 1 + sizeof...(rest)> input{first, rest...}, result{};
        boost::mpi::reduce(world, input.data(), static_cast<int>(input.size()), result.data(), op, 0);
        if (world.rank() == 0)
        {
            size_t k = 0;
            first = result[k++];
            ((rest = result[k++]), ...);
        }
    };
    combine(std::plus<size_t>(), faces, s.release_components, s.regions, s.local_regions, s.shared_regions,
            s.region_faces, s.region_merges, s.region_replays, s.region_attempts, s.accepted, s.rejected, s.at_cap,
            s.film_steps, s.mobile_tail_steps, s.step_mass_target, s.step_99_99, s.residuals_99_99,
            s.linear_solves_99_99, s.gmres_iterations_99_99, s.residual_slots, s.sweep_slots, s.gmres_slots,
            s.rank_samples, calls.residuals, calls.linear_solves, calls.local_sweeps, calls.drying_refinements,
            calls.halo_rounds, calls.gmres_iterations, calls.solve_attempts, calls.gmres_samples, calls.graph_builds,
            t.inventory_faces, t.residual_faces, t.sweep_visits, t.gmres_faces, t.buffer_faces, t.gmres_active_calls,
            t.exchange_secants);
    combine(std::plus<long>(), it.nonlinear_iterations, it.error_failures, it.nonlinear_failures,
            it.projection_failures, it.step_solve_failures, it.linear_failures, it.first_order_projection_failures,
            it.defect_corrections);
    combine(std::plus<double>(), remaining, s.seconds_mass_target, s.seconds_99_99, s.region_work_seconds);
    combine(boost::mpi::maximum<size_t>(), s.max_region_steps, s.step_budget, s.largest_region_faces, s.region_rounds);
    combine(boost::mpi::maximum<int>(), it.last_order, t.gmres_max_iterations);
    combine(boost::mpi::maximum<double>(), total, halo, ilut, peak, s.event_time, s.next_step, s.largest_step,
            s.step_limit, rank_fraction);
    const auto projections = s.projections.report(world);
    if (world.rank() != 0)
        return;

    const double target = released * (tail_rel_tol > 0. ? tail_rel_tol : milestone_fraction);
    const double residual = t.residual_seconds - (t.halo_seconds - s.outside_halo_seconds - t.linear_halo_seconds);
    const double matrix = t.linear_seconds - t.linear_halo_seconds - t.ilut_seconds - t.gmres_seconds;
    const double other = seconds - t.residual_seconds - t.linear_seconds - s.outside_halo_seconds;
    auto details = fmt::format(
        "event_step={:.6g} cvode_abs_tol={:.6g} cvode_rel_tol={:.6g} cvode_order={} newton_iterations={} "
        "event_time={:.6g} next_step={:.6g} step_limit={:.6g} largest_step={:.6g} cap_fraction={:.4f} step_99_99={} "
        "error_test_failures={} nonlinear_failures={} projection_failures={} step_solve_failures={} "
        "linear_failures={} projection_bdf1={} projection_bdf2={} defect_corrections={} released_kg={:.9g} "
        "remaining_kg={:.9g} target_kg={:.9g} mobility_length_m={:.6g} lateral_mobility_length_m={:.6g} "
        "eligible_kg={:.9g} sheltered_kg={:.9g} tail_limit_mm={:.9g} above_limit_faces=0 step_budget={} "
        "cvode_tail_mobile_abs_tol={:.9g} mobile_tail_steps={} step_mass_target={} seconds_mass_target={:.6f} "
        "drying_refinements={} halo_rounds={}",
        step_limits.active, cvode_abs_tol, cvode_rel_tol, it.last_order, it.nonlinear_iterations, s.event_time,
        s.next_step, s.step_limit, s.largest_step, ratio(s.at_cap, s.accepted), s.step_99_99, it.error_failures,
        it.nonlinear_failures, it.projection_failures, it.step_solve_failures, it.linear_failures,
        it.first_order_projection_failures, it.projection_failures - it.first_order_projection_failures,
        it.defect_corrections, released, remaining, target, mobility, lateral_mobility, eligible, eligible - released,
        tail_abs_tol, s.step_budget, cvode_tail_mobile_abs_tol, s.mobile_tail_steps, s.step_mass_target,
        s.seconds_mass_target, calls.drying_refinements, calls.halo_rounds);
    details += fmt::format(
        " exchange_secants={} faces={} inventory_fraction={:.8g} residual_fraction={:.8g} sweep_fraction={:.8g}"
        " solve_attempts={} gmres_samples={} gmres_active_fraction={:.8g} gmres_max_rank_fraction={:.8g}"
        " gmres_rank_fraction={:.8g} gmres_buffered_fraction={:.8g} gmres_graph_builds={} "
        "r0_sweep_s={:.6f} r0_graph_probe_s={:.6f}",
        t.exchange_secants, faces, ratio(t.inventory_faces, s.residual_slots),
        ratio(t.residual_faces, s.residual_slots), ratio(t.sweep_visits, s.sweep_slots), calls.solve_attempts,
        calls.gmres_samples, ratio(t.gmres_faces, s.gmres_slots), rank_fraction,
        ratio(t.gmres_active_calls, s.rank_samples), ratio(t.buffer_faces, s.gmres_slots), calls.graph_builds,
        t.sweeps_seconds, t.probe_seconds);
    details +=
        fmt::format(" release_components={} regions={} local_regions={} shared_regions={} region_faces={} "
                    "largest_region_faces={} region_attempts={} region_replays={} region_merges={} region_rounds={} "
                    "max_region_steps={} region_work_s={:.6f} region_buffer_rings={} film_steps={}",
                    s.release_components, s.regions, s.local_regions, s.shared_regions, s.region_faces,
                    s.largest_region_faces, s.region_attempts, s.region_replays, s.region_merges, s.region_rounds,
                    s.max_region_steps, s.region_work_seconds, buffer_rings, s.film_steps);
    details += projections;
    SPDLOG_INFO("[snowslide_pde] accepted={} rejected={} residuals={} linear_solves={} local_sweeps={} "
                "max_seconds total={:.6f} halo={:.6f} ilut={:.6f} seconds_99_99={:.6f} residuals_99_99={} "
                "linear_solves_99_99={} peak_mobile_mm={:.9g} {} gmres_iterations={} gmres_max_iterations={} "
                "gmres_iterations_99_99={} r0_gmres_99_99_s={:.6f} r0_total_s={:.6f} r0_residual_s={:.6f} "
                "r0_halo_s={:.6f} r0_matrix_s={:.6f} r0_ilut_s={:.6f} r0_gmres_s={:.6f} r0_other_s={:.6f}",
                s.accepted, s.rejected, calls.residuals, calls.linear_solves, calls.local_sweeps, total, halo, ilut,
                s.seconds_99_99, s.residuals_99_99, s.linear_solves_99_99, peak, details, calls.gmres_iterations,
                t.gmres_max_iterations, s.gmres_iterations_99_99, s.gmres_seconds_99_99, seconds, residual,
                t.halo_seconds, matrix, t.ilut_seconds, t.gmres_seconds, other);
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
