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

// run() calls this after at least 90% of the release has settled or exited. A configured
// tail ceiling stays fixed. The automatic ceiling can rise when an accepted interval reaches
// it and its error estimate permits growth. The proposed larger step still undergoes the
// full-step versus two-half-step check. Limit the doubling to the range of double.
inline double tail_step_ceiling(double current, double accepted_step, double growth, std::optional<double> configured)
{
    if (configured)
        return *configured;
    const double ceiling = std::max(1024., current);
    if (accepted_step == ceiling && growth > 1.)
        return ceiling + std::min(ceiling, std::numeric_limits<double>::max() - ceiling);
    return ceiling;
}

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

// Allocate a share of the trial's mass budget per unit plan area (mm SWE).
// The fraction is common to all faces, so larger triangles get their share through area.
inline double tail_face_tolerance(double mobile, double fraction, double floor, double ceiling)
{
    return std::clamp(mobile * fraction, floor, ceiling);
}

// SWE (mm) that a full step would deposit while two half-steps return
// the face to its starting partition. Require the discrepancy to be a
// local exchange between m and D, within the implicit balance tolerance.
// This estimate is only for choosing the next interval. Never debit it
// from the mobile inventory or credit it to the stopping criterion.
inline double reversed_exchange(double initial, double coarse, double fine, double coarse_deposit_change,
                                double fine_deposit_change, double tolerance)
{
    const double split = fine - coarse;
    if (split <= tolerance || std::abs(fine - initial) > tolerance || std::abs(fine_deposit_change) > tolerance ||
        std::abs(coarse_deposit_change - (initial - coarse)) > tolerance)
        return 0.;
    return split;
}

// The conservative SWE after transport is trial - residual. A relaxed mass-balance
// tolerance must still detect a negative value before the final positivity clamp.
// Both terms have SWE units. The caller scales the undershoot so one global maximum
// can enforce the balance and positivity tolerances on every rank. For a mass-weighted tail
// solve, balance_weight is the common ceiling divided by this face's allowed balance defect.
inline double transport_defect(double trial, double residual, double undershoot_weight, double balance_weight = 1.)
{
    if (!std::isfinite(residual))
        return std::numeric_limits<double>::infinity();
    return std::max(std::abs(residual) * balance_weight, (residual - trial) * undershoot_weight);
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
// SWE to donor mean is held fixed within this substep, including through a flux reversal.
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

// Bound the SWE (kg/m²) that can return to flow through one land exit in this
// interval. Both the rate and the depth limit need a usable exit on this edge.
inline double remobilization_limit(double relief, double uncovered, double distance, double relaxed_scale,
                                   double deposit_per_vertical_metre, double mobile_density)
{
    const double accessible = std::max(0., std::min(relief, uncovered));
    const double relaxed = relaxed_scale * (accessible / distance);
    // Lifting x mm changes the head by x (1/rho_m - 1/(rho_d cos(theta))).
    // When that lowers the surface, do not lift more than the exposed
    // thickness. On a skew pair the centres can be metres apart in elevation
    // along the shared edge, with only millimetres of relief across it.
    // Use the same corrected, limited drop that actually drives outward flow.
    if (deposit_per_vertical_metre < mobile_density)
        return std::min(relaxed, deposit_per_vertical_metre * accessible);
    return relaxed;
}

// In continuous event time the geometric bound on *one lift* is not
// a rate. For accessible depth a the discrete limit on a steep face is
// min((1-exp(-h)) rho_m L a / distance, rho_d cos(slope) a). Divide
// by h and take h -> 0. The instantaneous exit is re-evaluated on the
// coupled live surface, so entrainment stops when the aperture closes.
inline double remobilization_rate(double relief, double uncovered, double distance, double scale)
{
    return scale * (std::max(0., std::min(relief, uncovered)) / distance);
}

struct ExchangeRate
{
    double rate, d_mobile, d_deposit;
};

// Signed deposition in mm SWE per unit of event time (tau = 1). Only
// fresh deposits can supply a negative rate. Derivatives freeze the
// exposure and aperture for the approximate Newton matrix.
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

// Only mobile SWE m and this event's deposit D participate in exchange. C is
// the fixed room left after the initial release. The retained column, including
// sheltered excess, contributes to head but cannot supply additional mass.
//
// The mobile target is min(max(m + D - C, 0), exposure). When that would
// entrain fresh snow, limit the increase to the exposed part of the deposit.
// The exit limit already includes the relaxation fraction for this interval.
// Evaluate m minus the target using C - D to avoid subtracting two large,
// nearly equal mobile amounts. The signed change lies in [-D, m], even on
// dry faces and faces with unlimited storage.
inline double deposit_change(double mobile, double deposited, double capacity, double exposure,
                             double max_remobilization, double fraction)
{
    const double storage_gap = std::min(mobile, capacity - deposited);
    return std::max(fraction * std::max(mobile - exposure, storage_gap), -max_remobilization);
}
} // namespace snowslide
