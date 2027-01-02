// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <optional>

namespace snowslide
{
enum class Profile
{
    bernhardt_schulz,
    chm_vionnet
};

// A saturated pair can retain a local peak after the mass test passes.
// Conversely, a widespread thin layer can pass the local test first.
// More work never exempts an event from either settlement requirement.
struct SettlementBudget
{
    static constexpr long initial = 100000;
    static constexpr long interval = 50000;
    static constexpr long maximum = 200000;
    long limit = initial;
    double previous_peak{};
    double previous_remaining{};

    // Called on an unsettled event at multiples of interval. The first
    // sample is a reference, taken before the initial budget expires.
    bool review(long steps, double peak, double local_limit, double remaining, double target_mass)
    {
        if (steps >= limit)
        {
            // Grant a block only if exactly one limit is still exceeded
            // and its excess has fallen by at least 10% over this block.
            // A newly exceeded limit cannot qualify on a rebound.
            const bool local_pending = local_limit > 0. && peak > local_limit;
            const bool mass_pending = remaining > target_mass;
            if (steps >= maximum || local_pending == mass_pending)
                return false;
            const bool draining = local_pending ? peak - local_limit <= .9 * (previous_peak - local_limit)
                                                : remaining - target_mass <= .9 * (previous_remaining - target_mass);
            if (!draining)
                return false;
            limit += interval;
        }
        previous_peak = peak;
        previous_remaining = remaining;
        return true;
    }
};

struct EventStepLimits
{
    double active = 8.;
    std::optional<double> tail{}; // An explicit numeric cap applies even to trace films.
    bool automatic = false;

    // On a level contour the pressure-driven flux scales as m². A trace
    // release can therefore spend most of its event time *above* 10%
    // mobile. Limit the exception to regions where even remobilizing all
    // fresh deposits would leave only a film on every face.
    static constexpr double film_mm = .01;

    double next(double current, bool capped, bool mass_tail, bool film) const
    {
        if (!film && !mass_tail)
            return active;
        if (tail)
            return *tail;
        if (!film && !automatic)
            return std::max(4096., active);

        // Start at 1024 and only double after both the accepted step
        // and CVODE's next proposal reach the ceiling.
        double limit = current;
        if (current < 1024.)
            limit = 1024.;
        else if (capped)
            limit += std::min(current, std::numeric_limits<double>::max() - current);

        // A concentrating film may need to return to the active ceiling.
        // Keep that interval representable on the event clock even after
        // the maximum number of accepted steps at the largest ceiling.
        constexpr double margin = 4. * std::numeric_limits<double>::epsilon() * SettlementBudget::maximum;
        return std::min(limit, active / margin);
    }
};

// Metres of vertical snow depth digitized every 5 degrees from Bernhardt & Schulz
// (2010), Fig. 2b. The printed curve has about 0.17 m per pixel on its depth axis.
// Section 3 specifies the >=75 degree plateau separately, in SWE.
inline double paper_depth(double degrees)
{
    constexpr std::array depths{5.0, 3.4, 2.4, 1.8, 1.4, 1.1, 0.9, 0.8, 0.6, 0.6, 0.5};
    const double index = std::clamp((degrees - 25.0) / 5.0, 0.0, 10.0);
    const size_t i = std::min<size_t>(static_cast<size_t>(index), depths.size() - 2);
    return std::lerp(depths[i], depths[i + 1], index - i);
}

// Preserve snow_slide's CHM/Vionnet calibration. Evaluate the power law in degrees, project it
// onto the slope normal, then apply canopy protection and the 20 m upper bound.
inline double chm_depth(double radians, double canopy, double coefficient, double exponent)
{
    const double degrees = radians * 180.0 / std::numbers::pi;
    return std::min(
        20.0, std::max(coefficient * std::pow(std::max(10.0, degrees), exponent) * std::max(0.01, std::cos(radians)),
                       canopy));
}

// SWE and signed drift must use the same units. Wind deposits enter the snow column after routing.
inline void reserve_wind_erosion(double drift, double& swe, double& normal, double& vertical)
{
    if (drift < 0 && swe > 0)
    {
        const double remaining = std::max(0.0, swe + drift);
        const double fraction = remaining / swe;
        normal *= fraction;
        vertical *= fraction;
        swe = remaining;
    }
}

struct Release
{
    double mass;           // kg/m2
    double normal_removed; // m
    double vertical_left;  // m
    double capacity_left;  // kg/m2 of new deposits that can stay on the track
    double max_depth;      // equivalent slope-normal threshold (m)
};

// The profile sets the maximum eligible release. The intact snow surface determines how
// much of it is exposed once all neighbours have reserved their wind erosion.
inline Release release(Profile profile, double radians, double vegetation, double coefficient, double exponent,
                       double mass, double normal, double vertical, double deposit_density)
{
    const double cosine = std::max(0.001, std::cos(radians));
    const double degrees = radians * 180.0 / std::numbers::pi;
    const bool paper = profile == Profile::bernhardt_schulz;
    // Each calibration uses its own depth convention. Use the donor's SWE per metre of that
    // depth to find the release mass. The Bernhardt-Schulz 50 mm floor is already in SWE.
    const double normal_density = normal > 0 ? mass / normal : deposit_density;
    const double vertical_density = vertical > 0 ? mass / vertical : deposit_density * cosine;
    const double normal_cap = paper ? 0.0 : chm_depth(radians, vegetation, coefficient, exponent);
    const double vertical_cap = paper ? std::max(vegetation, degrees < 75.0 ? paper_depth(degrees) : 0.0) : 0.0;
    const double capacity = paper ? std::max(50.0, vertical_cap * vertical_density) : normal_cap * normal_density;
    const bool eligible = !paper || radians > 25.0 * std::numbers::pi / 180.0;
    const double moved = eligible ? std::max(0.0, mass - capacity) : 0.0;
    // Removing the same fraction of both depths preserves the bulk density of the retained pack.
    const double fraction = mass > 0 ? moved / mass : 0.0;
    const double vertical_left = vertical * (1.0 - fraction);
    // Incoming snow fills the remaining depth at the receiving density. Convert the paper
    // profile's vertical room to slope-normal metres before converting to SWE. At or below
    // its 25-degree release threshold, that profile allows unlimited deposition.
    double room = (normal_cap - normal * (1.0 - fraction)) * deposit_density;
    if (paper)
    {
        room = std::max(50.0 - (mass - moved), (vertical_cap - vertical_left) * deposit_density * cosine);
    }
    return {moved, normal * fraction, vertical_left,
            eligible ? std::max(0.0, room) : std::numeric_limits<double>::infinity(),
            paper ? capacity / normal_density : normal_cap};
}

struct LimitedDrop
{
    double value;      // signed normal drop (m)
    double derivative; // sensitivity to the centre drop with the geometric correction frozen
};

inline LimitedDrop limit_head_drop(double drop, double corrected)
{
    // A skew correction as large as the centre drop can cancel or double it. Beyond
    // that, a reversed edge could complete a closed loop with zero net mass change
    // and an apparent downhill exit on every face. Swapping owners negates the drop.
    const double bound = 2. * drop;
    const double limited = std::clamp(corrected, std::min(0., bound), std::max(0., bound));
    // Retain the centre derivative at a tie, including when the two heads are equal.
    if (limited == corrected || drop == 0.)
        return {limited, 1.};
    return {limited, limited == 0. ? 0. : 2.};
}

// First row of (L_lateral / L_downhill - 1) P_cross in the edge's normal/tangent
// basis. The isotropic part is already included in the original transmissibility.
struct LateralCorrection
{
    double normal{}, tangent{};
};

inline LateralCorrection lateral_correction(double normal_grade, double tangent_grade, double ratio)
{
    // The stationary surface sets the reference direction. The mobile layer is free
    // to spread across it. Smoothly lose the preferred axis at a level surface.
    constexpr double flat_grade = 1e-8; // m/m
    const double scale = (ratio - 1.) * tangent_grade /
                         (normal_grade * normal_grade + tangent_grade * tangent_grade + flat_grade * flat_grade);
    return {scale * tangent_grade, -scale * normal_grade};
}

inline LimitedDrop transport_drop(LimitedDrop geometric, double normal_drop, double tangent_drop,
                                  LateralCorrection correction, double ratio)
{
    // Project the full head gradient before limiting. Both drops are -distance times
    // a gradient component. The two correction terms cancel for a uniform mobile layer,
    // even where limiting has reduced the geometric grade on a skew triangle.
    const double change = correction.normal * normal_drop + correction.tangent * tangent_drop;
    const double projected = geometric.value + change;
    // Bound the increment relative to the accessible drop. Never reverse a transfer,
    // reopen a blocked edge or introduce a jump when the downhill exit closes.
    const double factor = 1. + std::abs(ratio - 1.);
    const double bound = factor * geometric.value;
    const double value = std::clamp(projected, std::min(0., bound), std::max(0., bound));
    // The local Jacobian freezes the fitted tangential slope and the stationary tensor.
    // The raw normal drop changes one-for-one with the centre head difference.
    if (geometric.value == 0.)
        return {0., geometric.derivative * (1. + correction.normal)};
    if (value == projected)
        return {value, geometric.derivative + correction.normal};
    return {value, value == 0. ? 0. : factor * geometric.derivative};
}

inline double outward_drop(double geometric, double drive, double ratio)
{
    // Keep the geometric relief when the projected flow supports at least the slower
    // principal mobility. As the two components cancel, smoothly close the exit.
    // Switching abruptly to zero only at a blocked edge can stall a saturated track.
    return std::max(0., std::min(geometric, drive / std::min(1., ratio)));
}

struct Flux
{
    // value is the edge-integrated mass flow in kg per unit event time. The two partial
    // derivatives are ordered by face (i, j), even when j supplies the upwind SWE.
    double value, donor_derivative, neighbour_derivative;
};

// Across this edge the SWE flux is positive out of i. Transmissibility times head drop is swept
// plan area per unit event time. Its sign selects the donor. The bounded ratio of edge
// SWE to donor mean is refreshed with the state and held fixed for the Jacobian.
inline Flux edge_flux(double mi, double mj, double head_drop, double transmissibility, double mobile_density,
                      double own_scale, double peer_scale, double drop_derivative = 1.)
{
    const double velocity = transmissibility * head_drop;
    const double upwind = velocity >= 0.0 ? own_scale * mi : peer_scale * mj;
    // Head contains m/rho. Only this pressure term picks up the derivative of the
    // active drop bound. The donor SWE term already uses the limited velocity.
    const double pressure = transmissibility * upwind * drop_derivative / mobile_density;
    return {velocity * upwind, std::max(0.0, velocity) * own_scale + pressure,
            std::min(0.0, velocity) * peer_scale - pressure};
}

// The strongest accessible outward normal slope matches the strongest projected normal
// on an open plane. Use their ratio to reduce the full slope if an exit is blocked.
// A direct downhill edge can still drain a summit where the fitted gradient vanishes.
inline double accessible_grade(double gradient, double projected, double outward)
{
    if (projected <= 0.)
        return outward;
    return std::max(outward, gradient * std::min(1., outward / projected));
}

// A 1% grade over 50 m exposes 0.5 m, or 150 kg/m² at 300 kg/m³. The limit can
// exceed the current mobile SWE when an exit reopens above a fresh deposit.
inline double exposure_limit(double downhill_grade, double shelter_length, double mobile_density)
{
    return mobile_density * shelter_length * std::max(0., downhill_grade);
}

inline void limit_release(Release& source, double intact_vertical, double downhill_grade, double shelter_length,
                          double mobile_density)
{
    const double exposed = exposure_limit(downhill_grade, shelter_length, mobile_density);
    if (exposed >= source.mass)
        return;

    // Only part of the calibrated excess can leave. Undo the sheltered share of the
    // proposed erosion at the original column density. It never becomes a deposit.
    const double fraction = exposed / source.mass;
    source.mass = exposed;
    source.normal_removed *= fraction;
    source.vertical_left = std::lerp(intact_vertical, source.vertical_left, fraction);
    // Retaining any of the excess leaves the column above its calibrated threshold.
    source.capacity_left = 0.;
}

// Fresh deposits can return to flow only through an open exit. Re-evaluate
// its aperture on the live surface so entrainment stops when the exit closes.
inline double remobilization_rate(double relief, double uncovered, double distance, double scale)
{
    return scale * (std::max(0., std::min(relief, uncovered)) / distance);
}

struct ExchangeRate
{
    double rate, d_mobile, d_deposit;
};

// Signed deposition in mm SWE per unit of event time (tau = 1). Only this
// event's mobile SWE m and fresh deposits D exchange mass. The protected
// column affects the surface head but cannot supply additional snow.
// The mobile target is min(max(m + D - capacity, 0), exposure). Limit
// entrainment to the exposed part of the deposit. Writing the storage
// term as capacity - D avoids cancellation for a large mobile layer.
// These partial derivatives hold the exposure and aperture fixed.
inline ExchangeRate exchange_rate(double mobile, double deposited, double capacity, double exposure, double lift)
{
    const double room = capacity - deposited;
    if (room >= mobile || exposure == 0.)
        return {mobile, 1., 0.};
    if (std::max(mobile - exposure, room) < -lift)
        return {-lift, 0., 0.};
    if (mobile - exposure >= room)
        return {mobile - exposure, 1., 0.};
    return {room, 0., -1.};
}

// Exchange changes the partition m:D of the same total S=m+D. When
// adjacent Newton iterates straddle a closing exit, the local derivative
// on either side can miss most of the rate change. Estimate the slope
// along S=constant from the two rates, subtracting the contribution of
// the small change in S. Leave the physical rate and R_D unchanged.
inline bool refine_exchange_slope(ExchangeRate& r, double previous_rate, double dm, double ds, double resolution)
{
    // Reject noisy differences and changes dominated by transport. Require
    // at least a tenfold separation between partition and inventory changes.
    if (std::abs(dm) <= resolution || std::abs(ds) >= .1 * std::abs(dm))
        return false;
    const double slope = (r.rate - previous_rate - r.d_deposit * ds) / dm;
    // R_m - R_D is the damping at fixed S. An opening exit or a moving
    // neighbour must never weaken the existing implicit damping.
    if (!std::isfinite(slope) || slope <= r.d_mobile - r.d_deposit)
        return false;
    r.d_mobile = r.d_deposit + slope;
    return true;
}
} // namespace snowslide
