// SPDX-License-Identifier: GPL-3.0-or-later
#include "snow_redistribution.hpp"
#include "snowslide_pde.hpp"
#include <boost/property_tree/json_parser.hpp>
#include <gtest/gtest.h>
#include <initializer_list>
#include <iterator>
#include <numeric>
#include <utility>

namespace
{
constexpr double rad = std::numbers::pi / 180;
snowslide::Release paper(double slope, double swe, double vert, double vegetation = 0)
{
    return snowslide::release(snowslide::Profile::bernhardt_schulz, slope * rad, vegetation, 3178.4, -1.998, swe,
                              vert * std::cos(slope * rad), vert, 500);
}

TEST(SnowSlidePhysics, PaperTriggerDepthVegetationAndSteepSweFloor)
{
    EXPECT_EQ(paper(25, 1000, 10).mass, 0);
    EXPECT_GT(paper(25.001, 1000, 10).mass, 0);
    EXPECT_NEAR(paper(40, 800, 4).mass, 440, 1e-10);
    EXPECT_NEAR(paper(40, 800, 4, 3).mass, 200, 1e-10);
    EXPECT_NEAR(paper(74.99, 200, 1).mass, 100, 0.1);
    EXPECT_EQ(paper(75, 200, 1).mass, 150);
    EXPECT_EQ(paper(80, 200, 2).mass, 150);
    EXPECT_EQ(paper(80, 200, 0.5).mass, 150);
    EXPECT_EQ(paper(80, 35, 0.5).mass, 0);
    EXPECT_EQ(paper(80, 0, 0).capacity_left, 50);
}

TEST(SnowSlidePhysics, ChmNormalDepthAndDensity)
{
    const std::array slopes{30., 45., 60., 75.}, expected{3.079, 1.118, 0.445, 0.148};
    for (size_t i = 0; i < slopes.size(); ++i)
        EXPECT_NEAR(snowslide::chm_depth(slopes[i] * rad, 0, 3178.4, -1.998), expected[i], 0.001);
    const auto r = snowslide::release(snowslide::Profile::chm_vionnet, 60 * rad, 1.0, 3178.4, -1.998, 800, 2, 4, 500);
    EXPECT_EQ(r.mass, 400);
    EXPECT_EQ(r.normal_removed, 1);
    EXPECT_EQ(r.vertical_left, 2);
    EXPECT_EQ(r.capacity_left, 0);
    EXPECT_EQ(snowslide::chm_depth(5 * rad, 0, 3178.4, -1.998), 20);
}

TEST(SnowSlidePhysics, ReleaseAndSettlingUseTheSameExposedSwe)
{
    // Both columns have 800 mm SWE in 4 vertical metres. The two profiles
    // use different holding depths. Neither uses the debris density to erode.
    const auto chm = snowslide::release(snowslide::Profile::chm_vionnet, 60 * rad, 1., 3178.4, -1.998, 800, 2, 4, 500);
    for (const auto& excess : {chm, paper(40, 800, 4)})
        for (auto [grade, expected] : {std::pair{0., 0.}, std::pair{.001, 45.}, std::pair{.01, excess.mass}})
        {
            auto source = excess;
            snowslide::limit_release(source, 4., grade, 150., 300.);
            EXPECT_NEAR(source.mass, expected, 1e-10);
            const double exposure = snowslide::exposure_limit(grade, 150., 300.);
            const double settled = snowslide::deposit_change(excess.mass, 0., 0., exposure, 0., 1.);
            EXPECT_NEAR(source.mass + settled, excess.mass, 1e-10);
            EXPECT_NEAR(source.vertical_left, 4. * (1. - expected / 800.), 1e-12);
            EXPECT_NEAR(source.normal_removed, excess.normal_removed * expected / excess.mass, 1e-12);
            EXPECT_NEAR(source.capacity_left, 0., 1e-10);
            EXPECT_EQ(source.max_depth, excess.max_depth);
        }

    // A face below the holding depth still has room for incoming snow.
    auto receiver = paper(80, 35, .5);
    snowslide::limit_release(receiver, .5, 0., 150., 300.);
    EXPECT_EQ(receiver.mass, 0.);
    EXPECT_EQ(receiver.capacity_left, 15.);
}

TEST(SnowSlidePhysics, FluxReversesAndJacobianIncludesTheMovingSurface)
{
    const double a = 40, b = 20, rho = 300, T = 7, epsilon = 1e-5;
    for (double bed : {-2., 2.})
    {
        auto flux = [&](double x, double y)
        { return snowslide::edge_flux(x, y, bed + (x - y) / rho, T, rho, .8, 1.2); };
        const auto f = flux(a, b);
        EXPECT_DOUBLE_EQ(f.value, -snowslide::edge_flux(b, a, -bed + (b - a) / rho, T, rho, 1.2, .8).value);
        EXPECT_NEAR(f.donor_derivative, (flux(a + epsilon, b).value - flux(a - epsilon, b).value) / (2 * epsilon),
                    1e-8);
        EXPECT_NEAR(f.neighbour_derivative, (flux(a, b + epsilon).value - flux(a, b - epsilon).value) / (2 * epsilon),
                    1e-8);
    }
    EXPECT_EQ(snowslide::edge_flux(a, b, 0, T, rho, .8, 1.2).value, 0);
}

TEST(SnowSlidePhysics, SkewCorrectionPreservesDownhillFlowAndItsJacobian)
{
    EXPECT_EQ(snowslide::limit_head_drop(0., 1.).value, 0.);
    for (double sign : {-1., 1.})
    {
        const double drop = sign * 2.;
        EXPECT_EQ(snowslide::limit_head_drop(drop, -drop).value, 0.);
        EXPECT_EQ(snowslide::limit_head_drop(drop, 0.75 * drop).value, 0.75 * drop);
        EXPECT_EQ(snowslide::limit_head_drop(drop, 3. * drop).value, 2. * drop);

        // Perturb the mobile layer with the skew term frozen, away from the limiter's kinks.
        for (double skew : {-2. * drop, 0.25 * drop, 2. * drop})
        {
            const auto flux = [&](double x, double y)
            {
                const double centre = drop + (x - y) / 300.;
                const auto limited = snowslide::limit_head_drop(centre, centre + skew);
                return snowslide::edge_flux(x, y, limited.value, 7., 300., .8, 1.2, limited.derivative);
            };
            constexpr double x = 40., y = 20., eps = 1e-4;
            const auto f = flux(x, y);
            EXPECT_NEAR(f.donor_derivative, (flux(x + eps, y).value - flux(x - eps, y).value) / (2. * eps), 1e-8);
            EXPECT_NEAR(f.neighbour_derivative, (flux(x, y + eps).value - flux(x, y - eps).value) / (2. * eps), 1e-8);
        }
    }
}

TEST(SnowSlidePhysics, TensorPreservesDownslopeDriveAndScalesOnlyCrossSlopeGradients)
{
    for (double ratio : {.5, 1., 2., 4.})
    {
        // Rotate the normal through a uniform stationary slope. Its two components
        // cancel out of the transverse correction even on an oblique or limited edge.
        for (double theta : {0., .3, .8, 1.2})
        {
            const double n = std::cos(theta), t = std::sin(theta);
            const auto axis = snowslide::lateral_correction(n, t, ratio);
            const auto drive = snowslide::transport_drop({.7 * n, 1.}, n, t, axis, ratio);
            EXPECT_NEAR(drive.value, .7 * n, 1e-14);
        }
        // A contour-normal flow across a slope is driven by mobile thickness alone.
        const auto cross = snowslide::lateral_correction(0., 1., ratio);
        const auto drive = snowslide::transport_drop({2., 1.}, 2., 1., cross, ratio);
        EXPECT_NEAR(drive.value, 2. * ratio, 1e-14);
        EXPECT_NEAR(drive.derivative, ratio, 1e-14);
        EXPECT_NEAR(snowslide::outward_drop(2., drive.value, ratio), 2., 1e-14);
        const auto flat = snowslide::lateral_correction(0., 0., ratio);
        EXPECT_EQ(snowslide::transport_drop({2., 1.}, 2., 1., flat, ratio).value, 2.);
    }
}

TEST(SnowSlidePhysics, ObliqueTensorFluxIsPairedAndIncludesTheNormalJacobian)
{
    constexpr double x = 60., y = 30., eps = 1e-4;
    for (double ratio : {.5, 2., 4.})
    {
        const auto flux = [&](double a, double b, double sign)
        {
            const auto axis = snowslide::lateral_correction(sign * .6, sign * .8, ratio);
            const double normal = .9 * sign + (a - b) / 300.;
            const auto drive = snowslide::transport_drop({normal, 1.}, normal, .5 * sign, axis, ratio);
            return snowslide::edge_flux(a, b, drive.value, 7., 300., 1., 1., drive.derivative);
        };
        const auto f = flux(x, y, 1.);
        // n·P_cross·(1, .5) = .8² - .6 * .8 * .5 = .4.
        EXPECT_NEAR(f.value, 7. * x * (1. + .4 * (ratio - 1.)), 1e-10);
        EXPECT_DOUBLE_EQ(f.value, -flux(y, x, -1.).value);
        EXPECT_NEAR(f.donor_derivative, (flux(x + eps, y, 1.).value - flux(x - eps, y, 1.).value) / (2 * eps), 1e-8);
        EXPECT_NEAR(f.neighbour_derivative, (flux(x, y + eps, 1.).value - flux(x, y - eps, 1.).value) / (2 * eps),
                    1e-8);
    }
}

TEST(SnowSlidePhysics, TensorCannotReopenBlockedEdgesOrCreateUphillExits)
{
    const auto axis = snowslide::lateral_correction(1., 1., 2.);
    for (double sign : {-1., 1.})
    {
        const auto blocked = snowslide::limit_head_drop(sign, -sign);
        EXPECT_EQ(snowslide::transport_drop(blocked, -sign, -10. * sign, axis, 2.).value, 0.);
        const auto tie = snowslide::limit_head_drop(0., sign);
        EXPECT_EQ(snowslide::transport_drop(tie, sign, -10. * sign, axis, 2.).value, 0.);
        const auto reverse = snowslide::transport_drop({sign, 1.}, sign, 10. * sign, axis, 2.);
        EXPECT_EQ(reverse.value, 0.);
        EXPECT_EQ(reverse.derivative, 0.);
        const auto capped = snowslide::transport_drop({sign, 1.}, sign, -10. * sign, axis, 2.);
        EXPECT_EQ(capped.value, 2. * sign);
        EXPECT_EQ(capped.derivative, 2.);
    }
    EXPECT_EQ(snowslide::outward_drop(1., 0., .5), 0.);
    EXPECT_NEAR(snowslide::outward_drop(1., 1e-10, .5), 2e-10, 1e-18);
    EXPECT_EQ(snowslide::outward_drop(1., 3., 3.), 1.);
}

TEST(SnowSlidePhysics, ARelaxedBalanceToleranceStillDetectsNegativeTransportedSwe)
{
    constexpr double balance_tol = 1e-5, positivity_tol = 1e-9;
    const double weight = balance_tol / positivity_tol;
    EXPECT_EQ(snowslide::transport_defect(15., 2e-6, weight), 2e-6);
    EXPECT_EQ(snowslide::transport_defect(0., -2e-6, weight), 2e-6); // incoming flux on a dry face
    // A positive iterate with a small balance defect would pass a plain residual norm.
    // Its flux-derived mass is -1e-8 mm and must trigger another solver iteration.
    EXPECT_GT(snowslide::transport_defect(1e-8, 2e-8, weight), balance_tol);
    EXPECT_LT(snowslide::transport_defect(0., .5 * positivity_tol, weight), balance_tol);
    EXPECT_EQ(snowslide::transport_defect(0., 2e-8, 1.), 2e-8);
    EXPECT_TRUE(std::isinf(snowslide::transport_defect(0., std::numeric_limits<double>::quiet_NaN(), weight)));
}

TEST(SnowSlidePhysics, TailBalanceAllowanceRespectsTheMassBudgetOnUnequalFaces)
{
    constexpr double strict = 1e-9, ceiling = 1e-5, fraction = 1e-6;
    const std::array mobile{0., 1e-5, 3., 500.};    // mm SWE at the start of the trial
    const std::array area{6000., 4000., 500., 50.}; // m² plan area
    const std::array expected{strict, strict, 3e-6, ceiling};
    double extra_kg = 0., mobile_kg = 0.;
    for (size_t i = 0; i < mobile.size(); ++i)
    {
        const double tolerance = snowslide::tail_face_tolerance(mobile[i], fraction, strict, ceiling);
        EXPECT_DOUBLE_EQ(tolerance, expected[i]);
        extra_kg += area[i] * (tolerance - strict);
        mobile_kg += area[i] * mobile[i];
    }
    EXPECT_LE(extra_kg, fraction * mobile_kg);
}

TEST(SnowSlidePhysics, TailDefectRespectsBothTheLocalBalanceAndPositivity)
{
    constexpr double ceiling = 1e-5, strict = 1e-9, local = 2e-7;
    EXPECT_LE(snowslide::transport_defect(.5, .9 * local, ceiling / strict, ceiling / local), ceiling);
    EXPECT_GT(snowslide::transport_defect(.5, 1.1 * local, ceiling / strict, ceiling / local), ceiling);
    // Dry at the start of the substep, now receiving snow. Its balance remains strict.
    EXPECT_GT(snowslide::transport_defect(.5, 2. * strict, ceiling / strict, ceiling / strict), ceiling);
    // Even a wet face cannot accept a flux projection below -1e-9 mm.
    EXPECT_GT(snowslide::transport_defect(1e-8, 2e-8, ceiling / strict, ceiling / local), ceiling);
}

TEST(SnowSlidePhysics, DetectsReversedLocalExchangeWithoutCountingTransport)
{
    constexpr double tol = 1e-5;
    EXPECT_DOUBLE_EQ(snowslide::reversed_exchange(1.6, 0., 1.6, 1.6, 0., tol), 1.6);
    EXPECT_DOUBLE_EQ(snowslide::reversed_exchange(1.5, .5, 1.5, 1., 0., tol), 1.);
    // A resolved change in either inventory, an outflow in the full step,
    // or disagreement below the transport tolerance does not qualify.
    EXPECT_EQ(snowslide::reversed_exchange(1.6, 0., 1.5, 1.6, 0., tol), 0.);
    EXPECT_EQ(snowslide::reversed_exchange(1.6, 0., 1.6, 1.6, .1, tol), 0.);
    EXPECT_EQ(snowslide::reversed_exchange(1.6, 0., 1.6, 0., 0., tol), 0.);
    EXPECT_EQ(snowslide::reversed_exchange(.5 * tol, 0., .5 * tol, .5 * tol, 0., tol), 0.);
}

TEST(SnowSlidePhysics, ContinuousExchangeIsTheShortIntervalLimit)
{
    // Full storage, an exposed track, an exit through the deposit only
    // and a blocked exit. D=0 must never be a source for entrainment.
    constexpr double h = 1e-7;
    const double fraction = -std::expm1(-h);
    for (double m : {0., 10., 200.})
        for (double d : {0., 100.})
            for (double room : {0., 20., 500.})
                for (double uncovered : {-.1, .002, .05})
                {
                    const double lift = snowslide::remobilization_rate(.04, uncovered, 100., 30000.);
                    const double interval =
                        snowslide::remobilization_limit(.04, uncovered, 100., 30000. * fraction, 160., 300.);
                    const auto rate = snowslide::exchange_rate(m, d, room, 150., lift);
                    EXPECT_NEAR(rate.rate, snowslide::deposit_change(m, d, room, 150., interval, fraction) / h, 2e-5);
                    EXPECT_GE(rate.rate, -d);
                    EXPECT_LE(rate.rate, m);
                }
}

TEST(SnowSlidePhysics, StorageAndReliefSetTheEquilibriumBeforeRelaxation)
{
    // At full exposure, 12 mm of storage takes up 6 mm during a half-life.
    // Applying the fraction to the entire mobile layer first would fill it immediately.
    const double open = snowslide::exposure_limit(.01, 100., 300.);
    EXPECT_EQ(snowslide::deposit_change(100., 0., 0., open, 0., .5), 0.);
    EXPECT_EQ(snowslide::deposit_change(100., 0., 12., open, 0., .5), 6.);
    EXPECT_EQ(snowslide::deposit_change(100., 5., 12., open, 0., .5), 3.5);
    EXPECT_EQ(snowslide::deposit_change(100., 0., 0., 0., 0., .5), 50.);

    // The paper profile gives shallow slopes unlimited storage.
    const double unlimited = paper(25, 0., 0.).capacity_left;
    EXPECT_EQ(snowslide::deposit_change(100., 80., unlimited, open, open, .5), 50.);
}

TEST(SnowSlidePhysics, FreshDepositCanResumeFlowWithoutReleasingShelteredSnow)
{
    // The initial release leaves an overfull original column. Even when the
    // exit opens fully, only this event's 100 mm deposit is available.
    auto source = snowslide::release(snowslide::Profile::chm_vionnet, 60 * rad, 1., 3178.4, -1.998, 800, 2, 4, 500);
    snowslide::limit_release(source, 4., 0., 150., 300.);
    ASSERT_EQ(source.mass, 0.);
    ASSERT_EQ(source.capacity_left, 0.);
    const double open = snowslide::exposure_limit(.01, 150., 300.);
    EXPECT_EQ(snowslide::deposit_change(0., 0., source.capacity_left, open, open, 1.), 0.);
    EXPECT_EQ(snowslide::deposit_change(0., 100., source.capacity_left, open, open, 1.), -100.);

    // A partly empty track holds 20 mm. Half the 80 mm excess returns in
    // one half-life, even when the face starts with no mobile snow.
    double m = 0., d = 100.;
    for (double expected : {40., 60., 70.})
    {
        const double change = snowslide::deposit_change(m, d, 20., open, open, .5);
        m -= change;
        d += change;
        EXPECT_EQ(m, expected);
        EXPECT_EQ(m + d, 100.);
    }
    EXPECT_EQ(snowslide::deposit_change(m, d, 20., open, open, 1.), -10.);
    EXPECT_EQ(snowslide::deposit_change(80., 20., 20., open, open, .5), 0.);
    EXPECT_EQ(snowslide::deposit_change(80., 20., 20., 0., 0., .5), 40.);
}

TEST(SnowSlidePhysics, MobileHeadAloneCannotExcavateAFreshDeposit)
{
    // A head drop can sustain existing flow while the stationary deposit
    // still lies below the adjacent snow surface. Only exposed debris can move.
    EXPECT_EQ(snowslide::deposit_change(10., 100., 20., 150., 0., 1.), 0.);
    // 12 mm is exposed on this exit. Half can return in one half-life.
    const double limit = snowslide::remobilization_limit(.04, .05, 100., .5 * 300. * 100., 400., 300.);
    EXPECT_DOUBLE_EQ(limit, 6.);
    EXPECT_EQ(snowslide::deposit_change(10., 100., 20., 150., limit, .5), -6.);
    EXPECT_EQ(snowslide::deposit_change(10., 100., 20., 15., limit, .5), -2.5);
    EXPECT_EQ(snowslide::deposit_change(10., 100., 20., 5., 0., .5), 2.5);
}

TEST(SnowSlidePhysics, LiftingFreshSnowCannotRemoveItsOwnDownhillExit)
{
    // With cos(theta) = 0.4, 1 mm of fresh SWE stands 6.25 mm tall but
    // only 3.33 mm tall when mobile. Just 3 mm of deposit clears the sill.
    const auto lift = [](double fraction, double density, double clearance)
    {
        const double limit =
            snowslide::remobilization_limit(.005, clearance, 16., fraction * 300. * 150., density, 300.);
        return -snowslide::deposit_change(0., 10., 0., 20., limit, fraction);
    };
    EXPECT_NEAR(lift(1., 160., .003), .48, 1e-12);
    // A 10 m centre drop on a skew pair still gives just 5 mm of outward relief.
    EXPECT_NEAR(lift(1., 160., 10.), .8, 1e-12);
    // Apply the thickness limit after relaxation so short steps retain the rate law.
    EXPECT_NEAR(lift(.01, 160., .003), .084375, 1e-12);
    EXPECT_EQ(lift(1., 160., -.003), 0.);
    // When lifting cannot lower the head, only the original grade and storage limits apply.
    EXPECT_NEAR(lift(1., 300., .003), 8.4375, 1e-12);
}

TEST(SnowSlidePhysics, SettlingIsContinuousAsTheDownhillGradeCrossesZero)
{
    // A 0.2% grade over 100 m exposes 60 mm SWE. Half of the sheltered 40 mm can settle.
    const auto settle = [](double room, double grade)
    { return snowslide::deposit_change(100., 0., room, snowslide::exposure_limit(grade, 100., 300.), 0., .5); };
    EXPECT_NEAR(settle(12., .002), 20., 1e-12);
    EXPECT_NEAR(settle(35., .002), 20., 1e-12);
    EXPECT_EQ(settle(100., .002), 50.);
    EXPECT_NEAR(settle(0., 1e-11), 50. - 1.5e-7, 1e-12);
    EXPECT_EQ(settle(0., -1e-11), 50.);
}

TEST(SnowSlidePhysics, ShelteringUsesPhysicalReliefAcrossDifferentEdgeSpacings)
{
    // A 1% slope exposes 0.5 m (150 kg/m²) over the specified 50 m reach.
    // On a plane, changing either edge spacing or triangle orientation preserves that relief.
    for (double spacing : {5., 25., 100.})
        for (double projection : {.55, .85, 1.})
        {
            const double head_drop = .01 * spacing * projection;
            const double grade = snowslide::accessible_grade(.01, .01 * projection, head_drop / spacing);
            EXPECT_NEAR(snowslide::deposit_change(300., 0., 0., snowslide::exposure_limit(grade, 50., 300.), 0., .5),
                        75., 1e-12);
            EXPECT_NEAR(snowslide::deposit_change(300., 0., 0., snowslide::exposure_limit(grade, 25., 300.), 0., .5),
                        112.5, 1e-12);
        }
    EXPECT_EQ(snowslide::accessible_grade(.01, .008, 0.), 0.);  // all downhill exits blocked
    EXPECT_EQ(snowslide::accessible_grade(0., 0., .005), .005); // local summit drains
}

TEST(SnowSlidePhysics, WindErosionReducesMassAndBothDepthsBeforeRelease)
{
    double swe = 200, normal = 0.4, vertical = 2;
    snowslide::reserve_wind_erosion(75, swe, normal, vertical);
    EXPECT_DOUBLE_EQ(swe, 200);
    EXPECT_DOUBLE_EQ(normal, 0.4);
    EXPECT_DOUBLE_EQ(vertical, 2);
    snowslide::reserve_wind_erosion(-100, swe, normal, vertical);
    EXPECT_DOUBLE_EQ(swe, 100);
    EXPECT_DOUBLE_EQ(normal, 0.2);
    EXPECT_DOUBLE_EQ(vertical, 1);
    EXPECT_DOUBLE_EQ(paper(80, swe, vertical).mass, 50);
    snowslide::reserve_wind_erosion(-150, swe, normal, vertical);
    EXPECT_DOUBLE_EQ(swe, 0);
    EXPECT_DOUBLE_EQ(normal, 0);
    EXPECT_DOUBLE_EQ(vertical, 0);
}

// Convergence and benchmark comparisons retain their original strict reference.
// Make every accuracy setting explicit so a change in defaults cannot weaken them.
config_file strict_event()
{
    config_file cfg;
    cfg.put("event_step", .25);
    cfg.put("event_abs_tol", .1);
    cfg.put("event_rel_tol", .01);
    cfg.put("event_tail_abs_tol", .1);
    cfg.put("event_tail_rel_tol", 1e-8);
    cfg.put("event_tail_max_step", "auto");
    cfg.put("event_transport_abs_tol", 1e-9);
    cfg.put("event_tail_transport_abs_tol", 1e-9);
    return cfg;
}

// The JSON reader loads a serial mesh. Give its faces the same ownership,
// halo metadata and row numbering used by CHM's partitioned mesh reader.
class FanMesh : public triangulation
{
  public:
    void distribute()
    {
        partition_mesh();
        for (auto f : _faces)
        {
            f->owner = determine_owner_of_global_index(static_cast<int>(f->cell_global_id), _num_faces_in_partition);
            f->is_ghost = f->owner != _comm_world.rank();
            if (!f->is_ghost)
                _global_to_local_faces_index_map[f->cell_global_id] = f->cell_local_id;
        }
        determine_local_boundary_faces();
        determine_process_ghost_faces_nearest_neighbors();
        determine_ghost_owners();
        setup_nearest_neighbor_communication();
    }
};

// A fixed 75% chute breaks onto a 10% fan at x=160 m. Change triangle spacing at x=200 m
// without changing the surface, release polygon, physical parameters or measurement section.
pt::ptree graded_fan(const std::vector<int>& xs, int ny, int dy)
{
    const int nx = static_cast<int>(xs.size()) - 1;
    pt::ptree vertices, elements, neighbours, spec;
    const auto append = [](pt::ptree& rows, auto values)
    {
        pt::ptree row;
        for (const auto value : values)
        {
            pt::ptree item;
            item.put_value(value);
            row.push_back({"", item});
        }
        rows.push_back({"", row});
    };
    for (int x : xs)
        for (int y = 0; y <= ny * dy; y += dy)
            append(vertices,
                   std::array{double(x), double(y), 1400. - .75 * std::min(x, 160) - .10 * std::max(x - 160, 0)});
    for (int ix = 0; ix < nx; ++ix)
        for (int iy = 0; iy < ny; ++iy)
        {
            const int ll = ix * (ny + 1) + iy, lr = ll + ny + 1, face = 2 * (ix * ny + iy);
            append(elements, std::array{ll, lr, lr + 1});
            append(elements, std::array{ll, lr + 1, ll + 1});
            append(neighbours, std::array{ix + 1 < nx ? face + 2 * ny + 1 : -1, face + 1, iy > 0 ? face - 1 : -1});
            append(neighbours, std::array{iy + 1 < ny ? face + 2 : -1, ix > 0 ? face - 2 * ny : -1, face});
        }
    spec.put("mesh.version", "1.0.0");
    spec.put("mesh.proj4", "+proj=utm +zone=11");
    spec.put("mesh.is_geographic", 0);
    spec.put("mesh.nvertex", vertices.size());
    spec.put("mesh.nelem", elements.size());
    spec.put_child("mesh.vertex", vertices);
    spec.put_child("mesh.elem", elements);
    spec.put_child("mesh.neigh", neighbours);
    spec.put_child("parameters", pt::ptree{});
    return spec;
}

struct FanFootprint
{
    double runout, transverse_sd;
};

FanFootprint fan_footprint(int upstream_spacing, int downstream_spacing, config_file cfg = strict_event())
{
    std::vector<int> xs{0};
    while (xs.back() < 480)
        xs.push_back(xs.back() + (xs.back() < 200 ? upstream_spacing : downstream_spacing));
    constexpr int ny = 8, dy = 20;
    const int nx = static_cast<int>(xs.size()) - 1;
    auto spec = graded_fan(xs, ny, dy);
    auto fan = std::make_shared<FanMesh>();
    fan->from_json(spec);
    mesh domain = fan;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("event_step", 8.);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    const double slope = std::atan(.75);
    const double stationary_depth = snowslide::chm_depth(slope, 0., 3178.4, -1.998) / std::cos(slope);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double x = f->center().x(), y = f->center().y(), cosine = std::cos(f->slope());
        const bool in_release = x > 40. && x < 80. && y > 40. && y < 120.;
        const double swe = 300. * stationary_depth * cosine + (in_release ? 100. : 0.);
        (*f)["swe"_s] = swe;
        (*f)["snowdepthavg"_s] = swe / 300.;
        (*f)["snowdepthavg_vert"_s] = swe / (300. * cosine);
    }
    slide.run(domain);
    // Accumulate deposits by column and triangle orientation. A cut at fraction t of a
    // column covers t² of its lower triangle and t(2-t) of its upper triangle.
    std::vector<double> local(2 * nx), mass(2 * nx);
    std::array<double, 3> local_moments{}, moments{};
    double released = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto id = f->cell_global_id;
        released += f->get_area() * (*f)["avalanche_release_swe"_s];
        const double kg = f->get_area() * (*f)["avalanche_deposit_swe"_s];
        local[2 * (id / (2 * ny)) + id % 2] += kg;
        if (f->center().x() > 160.)
        {
            const double y = f->center().y();
            local_moments[0] += kg;
            local_moments[1] += kg * y;
            // For either triangle orientation the within-face transverse variance is dy²/18.
            local_moments[2] += kg * (y * y + dy * dy / 18.);
        }
        EXPECT_GE((*f)["avalanche_deposit_swe"_s], 0.);
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.);
    }
    boost::mpi::all_reduce(fan->_comm_world, local.data(), 2 * nx, mass.data(), std::plus<double>());
    boost::mpi::all_reduce(fan->_comm_world, local_moments.data(), 3, moments.data(), std::plus<double>());
    const double total = boost::mpi::all_reduce(fan->_comm_world, released, std::plus<double>());
    EXPECT_NEAR(total, 100. * 40. * 80., 1e-6);
    EXPECT_NEAR(std::accumulate(mass.begin(), mass.end(), 0.), total, 1e-6);
    EXPECT_NEAR(moments[0], total, 1e-4);
    double left = 0., right = xs.back();
    while (right - left > .001)
    {
        const double x = .5 * (left + right);
        double deposited = 0.;
        for (int j = 0; j < nx; ++j)
        {
            const double t = std::clamp((x - xs[j]) / (xs[j + 1] - xs[j]), 0., 1.);
            deposited += t * t * mass[2 * j] + t * (2. - t) * mass[2 * j + 1];
        }
        if (deposited < .90 * total)
            left = x;
        else
            right = x;
    }
    const double mean_y = moments[1] / moments[0];
    return {.5 * (left + right) - 160., std::sqrt(moments[2] / moments[0] - mean_y * mean_y)};
}

TEST(SnowSlideEvent, ReversingAFourToOneMeshTransitionPreservesTheFanFootprint)
{
    const auto reference = fan_footprint(10, 10);
    const auto coarse_to_fine = fan_footprint(40, 10);
    const auto fine_to_coarse = fan_footprint(10, 40);
    // Both tolerances are distances on the terrain, in metres.
    EXPECT_NEAR(coarse_to_fine.runout, reference.runout, 8.);
    EXPECT_NEAR(fine_to_coarse.runout, reference.runout, 8.);
    EXPECT_NEAR(coarse_to_fine.runout, fine_to_coarse.runout, 6.);
    EXPECT_NEAR(coarse_to_fine.transverse_sd, reference.transverse_sd, 1.5);
    EXPECT_NEAR(fine_to_coarse.transverse_sd, reference.transverse_sd, 1.5);
}

TEST(SnowSlideEvent, LateralMobilityWidensTheFanAtFixedDownhillMobility)
{
    // E8 integration, identical 320,000 kg release and identical terrain.
    const auto routed = [](double lateral)
    {
        config_file cfg;
        cfg.put("lateral_mobility_length_m", lateral);
        return fan_footprint(10, 10, cfg);
    };
    const auto narrow = routed(75.);
    const auto original = fan_footprint(10, 10, {});
    const auto wide = routed(300.);
    EXPECT_LT(narrow.transverse_sd, original.transverse_sd);
    EXPECT_GT(wide.transverse_sd, original.transverse_sd);
    EXPECT_NEAR(wide.runout, narrow.runout, 1.);
}

TEST(SnowSlideEvent, LateralMobilityMustBeFiniteAndPositive)
{
    config_file cfg;
    for (const auto text : {"0", "-1", "nan", "inf", "invalid"})
    {
        cfg.put("lateral_mobility_length_m", text);
        EXPECT_THROW({ snowslide_pde invalid(cfg); }, module_error);
    }
}

TEST(SnowSlideEvent, RejectsNonpositiveShelterLength)
{
    config_file cfg;
    cfg.put("shelter_length_m", 0.);
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
    cfg.put("shelter_length_m", 25.);
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
}

TEST(SnowSlideEvent, TailStepCeilingCanMatchOrExceedTheInitialCeiling)
{
    config_file cfg;
    cfg.put("event_step", 8.);
    cfg.put("event_tail_max_step", 4.);
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
    cfg.put("event_tail_max_step", 8.);
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
    cfg.put("event_step", 2048.);
    cfg.erase("event_tail_max_step");
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
    cfg.put("event_step", 8192.);
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
    cfg.put("event_tail_max_step", "auto");
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
    cfg.put("event_tail_max_step", "bad");
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
}

TEST(SnowSlideEvent, AccurateTailIntervalsCanOutgrowTheAutomaticCeiling)
{
    EXPECT_EQ(snowslide::tail_step_ceiling(8., 8., 2., {}), 1024.);
    EXPECT_EQ(snowslide::tail_step_ceiling(1024., 800., 2., {}), 1024.);
    EXPECT_EQ(snowslide::tail_step_ceiling(1024., 1024., 1., {}), 1024.);
    EXPECT_EQ(snowslide::tail_step_ceiling(1024., 1024., 1.5, {}), 2048.);
    EXPECT_EQ(snowslide::tail_step_ceiling(2048., 2048., 2., {}), 4096.);
    EXPECT_EQ(snowslide::tail_step_ceiling(1024., 1024., 2., 1024.), 1024.);
    EXPECT_EQ(snowslide::tail_step_ceiling(8., 8., 2., 8.), 8.);
}

TEST(SnowSlideEvent, TailStoppingTolerancesRequireAPositiveMassBound)
{
    config_file cfg;
    cfg.put("event_tail_abs_tol", 0.);
    for (double fraction : {-0.1, 0., 1.})
    {
        cfg.put("event_tail_rel_tol", fraction);
        EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
    }
    cfg.put("event_tail_rel_tol", "0.01%");
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
    cfg.put("event_tail_rel_tol", 0.);
    cfg.put("event_tail_abs_tol", .1);
    EXPECT_NO_THROW({ snowslide_pde slide(cfg); });
}

pt::ptree contour_pair()
{
    // Both faces slope steeply in x. Their centres lie along a contour, so only the
    // evolving snow surface drives flow across their shared edge.
    std::istringstream json(R"({"mesh":{"version":"1.0.0","proj4":"+proj=utm +zone=11","is_geographic":0,
        "nvertex":4,"nelem":2,"vertex":[[0,0,1000],[48,0,1110],[24,24,1055],[24,-24,1055]],
        "elem":[[0,1,2],[1,0,3]],"neigh":[[-1,-1,1],[-1,-1,0]]},"parameters":{}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    return spec;
}

TEST(SnowSlideEvent, ShelteredExcessStaysInTheColumnUntilWindOpensAnExit)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 2)
        GTEST_SKIP() << "The fixture has two faces";
    auto spec = contour_pair();
    fan->from_json(spec);
    mesh domain = fan;
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("reserve_drift_erosion", true);
    cfg.put("lateral_mobility_length_m", 3000.);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert", "drift_mass"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);

    // Both columns are well above capacity. Removing 4.8 mm SWE from face 1
    // lowers its surface by 0.016 m over 16 m, exposing 45 mm on face 0.
    // Replay the closed pair afterwards to catch stale slopes or gross transfers.
    for (double erosion : {0., 4.8, 0.})
    {
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
        {
            auto f = fan->face(i);
            (*f)["swe"_s] = 1200.;
            (*f)["snowdepthavg"_s] = 4. * std::cos(f->slope());
            (*f)["snowdepthavg_vert"_s] = 4.;
            (*f)["drift_mass"_s] = f->cell_global_id == 1 ? -erosion : 0.;
        }
        slide.run(domain);
        double net = 0.;
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
        {
            auto f = fan->face(i);
            const double release = erosion > 0. && f->cell_global_id == 0 ? 45. : 0.;
            const double deposit = (*f)["avalanche_deposit_swe"_s];
            EXPECT_NEAR((*f)["avalanche_release_swe"_s], release, 1e-8);
            if (erosion == 0.)
                EXPECT_EQ(deposit, 0.);
            else if (f->cell_global_id == 1)
                EXPECT_GT(deposit, 0.);
            EXPECT_NEAR((*f)["delta_avalanche_snowdepth"_s] / f->get_area(),
                        deposit / 400. - release * std::cos(f->slope()) / 300., 1e-10);
            net += f->get_area() * (deposit - release);
        }
        EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>()), 0., 1e-5);
    }
}

void check_saturated_contour(config_file cfg, double rise, double release_swe, double sheltered_swe,
                             double apex_shift = 0.)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 2)
        GTEST_SKIP() << "The fixture has two faces";
    auto spec = contour_pair();
    auto vertex = std::next(spec.get_child("mesh.vertex").begin());
    vertex->second.back().second.put_value(1000. + rise);
    // Shift the two apices along the same inclined plane. Areas, normal
    // separation and holding depths stay fixed as the centre line rotates.
    for (double x : {24. + apex_shift, 24. - apex_shift})
    {
        ++vertex;
        vertex->second.front().second.put_value(x);
        vertex->second.back().second.put_value(1000. + rise * x / 48.);
    }
    fan->from_json(spec);
    mesh domain = fan;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("log_timing", true);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
        const double swe = capacity + (f->cell_global_id == 0 ? release_swe : sheltered_swe);
        (*f)["swe"_s] = swe;
        (*f)["snowdepthavg"_s] = swe / 300.;
        (*f)["snowdepthavg_vert"_s] = swe / (300. * std::cos(f->slope()));
    }
    slide.run(domain);
    // Both original columns hold the same threshold depth. The receiver
    // also retains sheltered snow at 300 kg/m³. Zero grade across the edge
    // requires that much extra depth of 400 kg/m³ debris on the donor.
    const double difference = sheltered_swe * snow_redistribution::default_deposit_density / 300.;
    double net = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_release_swe"_s], f->cell_global_id == 0 ? release_swe : 0., 1e-10);
        const double offset = f->cell_global_id == 0 ? difference : -difference;
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], (release_swe + offset) / 2., .1);
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.);
        net += (*f)["delta_avalanche_mass"_s];
    }
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>()), 0., 1e-8);
}

void check_saturated_contour(double rise, double sheltered_swe = 0.)
{
    auto cfg = strict_event();
    cfg.put("event_step", 8.);
    check_saturated_contour(cfg, rise, 1500., sheltered_swe);
}

TEST(SnowSlideEvent, SaturatedFacesSettleAcrossALevelSharedEdge) { check_saturated_contour(110.); }

TEST(SnowSlideEvent, SteepDepositDrainsInsteadOfAlternatingAcrossTwoHalfSteps)
{
    // Start directly at the E8 tail ceiling. The sheltered receiver stands
    // 7 mm above the retained donor. The released layer stands 5.39 mm tall
    // when mobile and 10.1 mm when deposited. Previously one half-step
    // deposited it all and the next lifted it all, with zero edge flux.
    // The 1.62 mm difference from a full step passed the 2 mm error check
    // for 100,000 trials. Require transfer to the receiver and mass closure.
    config_file cfg;
    cfg.put("event_step", 4096.);
    cfg.put("event_tail_abs_tol", .1);
    cfg.put("lateral_mobility_length_m", 300.);
    check_saturated_contour(cfg, 110., 1.61738518, .84);
}

TEST(SnowSlideEvent, SteepDepositRespectsNormalReliefOnASkewTrack)
{
    // At a 12 m apex shift the centres differ by 18.33 m in elevation,
    // all along the edge. The corrected normal drop is +2.49 mm with
    // the layer deposited and -1.28 mm with it fully mobile. Using just
    // the centre clearance let the two half-steps undo each other forever.
    config_file cfg;
    cfg.put("event_step", 4096.);
    cfg.put("event_tail_abs_tol", .1);
    cfg.put("lateral_mobility_length_m", 300.);
    check_saturated_contour(cfg, 110., 1.61888267, .84, 12.);
}

TEST(SnowSlideEvent, MobileSnowCannotKeepReopeningALevelTrack)
{
    // At this inclination 300 kg/m³ mobile snow is taller than the same
    // SWE at the receiving density. Using that height alone to entrain
    // the deposit kept the pair exchanging snow for 100,000 trials.
    check_saturated_contour(30.);
}

TEST(SnowSlideEvent, FreshDebrisCanReturnAcrossTheEdgeWhileTheUnderlyingExcessStaysPut)
{
    // The initially lower face has no downhill exit. The incoming slide
    // temporarily overfills it. Only fresh debris can return across the edge,
    // leaving about 16.67 mm deposited above the original 1,100 mm excess.
    check_saturated_contour(30., 1100.);
}

void check_saturated_skew_triangles(config_file cfg)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 4)
        GTEST_SKIP() << "The fixture has four faces";
    // The four centres have elevations 1, -1, -1, 1 m. Without a direction limit the
    // skew correction gives a 2 m drop around every spoke in cyclic order. The fluxes
    // cancel on each face, but the apparent exits prevent any of the 150 mm settling.
    std::istringstream json(R"({"mesh":{"version":"1.0.0","proj4":"+proj=utm +zone=11","is_geographic":0,
        "nvertex":5,"nelem":4,"vertex":[[0,0,0],[75,0,63],[45,60,-60],[-75,0,57],[-45,-60,-60]],
        "elem":[[0,1,2],[0,2,3],[0,3,4],[0,4,1]],"neigh":[[-1,1,3],[-1,2,0],[-1,3,1],[-1,0,2]]},"parameters":{}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    fan->from_json(spec);
    mesh domain = fan;
    cfg.put("release_profile", "chm_vionnet_2021");
    // Exactly half of each 4 m vertical column exceeds its holding threshold.
    cfg.put("avalache_mult", 2.);
    cfg.put("avalache_pow", 0.);
    cfg.put("event_step", 8.);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        (*f)["swe"_s] = 300.;
        (*f)["snowdepthavg"_s] = 4. * std::cos(f->slope());
        (*f)["snowdepthavg_vert"_s] = 4.;
    }
    slide.run(domain);
    double deposited = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        // The low faces have no exit. The corrected drop from 3 to 2 reverses
        // the centre drop and is blocked. Only the edge from 0 to 1 can drain.
        EXPECT_NEAR((*f)["avalanche_release_swe"_s], f->cell_global_id == 0 ? 150. : 0., 1e-10);
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.);
        const double swe = (*f)["avalanche_deposit_swe"_s];
        EXPECT_GE(swe, 0.);
        if (f->cell_global_id == 0)
            EXPECT_LT(swe, 150.);
        if (f->cell_global_id == 1)
            EXPECT_GT(swe, 0.);
        deposited += f->get_area() * swe;
    }
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, deposited, std::plus<double>()), 2250. * 150., 1e-5);
}

TEST(SnowSlideEvent, SaturatedSkewTrianglesDrainWithoutCirculating)
{
    check_saturated_skew_triangles({});
    for (double lateral : {75., 300.})
    {
        SCOPED_TRACE(lateral);
        config_file cfg;
        cfg.put("lateral_mobility_length_m", lateral);
        check_saturated_skew_triangles(cfg);
    }
}

TEST(SnowSlideEvent, NearlyLevelRunoutBoundsTheRemainingDepositOnTheSmallerFace)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 2)
        GTEST_SKIP() << "The fixture has two faces";
    std::istringstream json(R"({"mesh":{"version":"1.0.0","proj4":"+proj=utm +zone=11","is_geographic":0,
        "nvertex":4,"nelem":2,"vertex":[[0,0,0],[3,0,18],[1.5,5.2,9],[1.5,-2.6,9]],
        "elem":[[0,1,2],[1,0,3]],"neigh":[[-1,-1,1],[-1,-1,0]]},"parameters":{}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    // The donor has twice the receiver's area. Even with all 2 mm deposited on the receiver
    // the donor's stationary surface is 1 micrometre higher, so every bit can drain to it.
    const double final_depth = 2.0 * std::sqrt(37.0) / snow_redistribution::default_deposit_density;
    std::next(spec.get_child("mesh.vertex").begin(), 2)->second.back().second.put_value(9.0 + 3 * (final_depth + 1e-6));
    fan->from_json(spec);
    mesh domain = fan;
    auto cfg = strict_event();
    cfg.put("log_timing", true);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double swe = f->cell_global_id == 0 ? 51.0 : 50.0;
        (*f)["swe"_s] = swe;
        (*f)["snowdepthavg_vert"_s] = swe / 100.0;
        (*f)["snowdepthavg"_s] = (swe / 100.0) * std::cos(f->slope());
    }
    slide.run(domain);
    double net = 0.0;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const bool donor = f->cell_global_id == 0;
        EXPECT_DOUBLE_EQ((*f)["avalanche_release_swe"_s], donor ? 1.0 : 0.0);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], donor ? 0.0 : 2.0, donor ? 0.05 : 0.1);
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.0);
        net += (*f)["delta_avalanche_mass"_s];
    }
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>()), 0.0, 1e-12);

    // Drain to the strict relative threshold starting at a 0.25 interval.
    // Holding that cap throughout the tail would exhaust the 100,000-trial guard.
    cfg.put("event_tail_abs_tol", 0.0);
    // This 7.8e-8 kg target gives each face less than the strict SWE floor even with
    // a relaxed tail ceiling. The smaller face must still receive its full deposit.
    cfg.put("event_tail_transport_abs_tol", 1e-5);
    snowslide_pde reference(cfg);
    reference.global_param = slide.global_param;
    reference.init(domain);
    reference.run(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], f->cell_global_id == 0 ? 0.0 : 2.0, 2e-8);
    }

    // An explicit event-relative budget stops this same slide earlier. Residual mass
    // stays with the donor, whose area is twice the receiver's. Both faces conserve SWE.
    cfg.put("event_tail_rel_tol", 1e-4);
    snowslide_pde shorter(cfg);
    shorter.global_param = slide.global_param;
    shorter.init(domain);
    shorter.run(domain);
    double shorter_net = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double deposited = (*f)["avalanche_deposit_swe"_s];
        if (f->cell_global_id == 0)
        {
            EXPECT_GT(deposited, 2e-8);
            EXPECT_LE(deposited, 1e-4);
        }
        else
            EXPECT_NEAR(deposited, 2., 2e-4);
        shorter_net += (*f)["delta_avalanche_mass"_s];
    }
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, shorter_net, std::plus<double>()), 0., 1e-12);
}

enum class Boundary
{
    closed,
    closed_with_wind,
    outlet,
    raised_fan,
    water
};

class SnowSlideFan : public ::testing::TestWithParam<Boundary>
{
};

pt::ptree fan_spec()
{
    std::istringstream json(R"({"mesh":{"version":"1.0.0","proj4":"+proj=utm +zone=11","is_geographic":0,
        "nvertex":6,"nelem":4,"vertex":[[0,0,0],[30,0,0],[15,26,0],[-15,26,120],[45,26,120],[15,-26,-3]],
        "elem":[[0,2,3],[0,1,2],[2,1,4],[1,0,5]],"neigh":[[-1,-1,1],[2,0,3],[-1,-1,1],[-1,-1,1]]},
        "parameters":{"snowslide_outlet":[0,0,0,0]}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    return spec;
}

using ConfigChanges = std::initializer_list<std::pair<const char*, const char*>>;
template <typename SnowField>
void compare_event_runs(pt::ptree spec, config_file cfg, SnowField snow_swe, bool outlet, double deposit_tolerance,
                        ConfigChanges changes)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > spec.get<int>("mesh.nelem"))
        GTEST_SKIP() << "The fixture needs at least one owned face per rank";
    fan->from_json(spec);
    mesh domain = fan;
    snowslide_pde reference(cfg);
    reference.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *reference.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    reference.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        (*f)["swe"_s] = snow_swe(f);
        (*f)["snowdepthavg"_s] = (*f)["swe"_s] / 300.;
        (*f)["snowdepthavg_vert"_s] = (*f)["snowdepthavg"_s] / std::cos(f->slope());
    }
    reference.run(domain);
    std::vector<std::array<double, 3>> expected;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        expected.push_back(
            {(*f)["avalanche_release_swe"_s], (*f)["avalanche_deposit_swe"_s], (*f)["avalanche_export_volume"_s]});
    }

    // Each replay uses the same initial column. Change one setting at a time and
    // compare every face and the MPI-integrated mass budget with the preceding run.
    for (const auto& [key, value] : changes)
    {
        cfg.put(key, value);
        snowslide_pde replay(cfg);
        replay.global_param = reference.global_param;
        replay.init(domain);
        try
        {
            replay.run(domain);
        }
        catch (const module_error& e)
        {
            FAIL() << boost::diagnostic_information(e);
        }
        double balance = 0., exported = 0., released = 0., max_deposit_difference = 0., change = 0.;
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
        {
            auto f = fan->face(i);
            const double release = (*f)["avalanche_release_swe"_s], deposit = (*f)["avalanche_deposit_swe"_s];
            const double out = (*f)["avalanche_export_volume"_s]; // m³ of water
            EXPECT_EQ(release, expected[i][0]);
            EXPECT_GE(deposit, 0.);
            EXPECT_GE(out, 0.);
            EXPECT_NEAR(deposit, expected[i][1], deposit_tolerance); // mm SWE
            EXPECT_NEAR(1000. * (out - expected[i][2]) / f->get_area(), 0., deposit_tolerance);
            max_deposit_difference = std::max(max_deposit_difference, std::abs(deposit - expected[i][1]));
            change += f->get_area() * std::abs(deposit - expected[i][1]) + 1000. * std::abs(out - expected[i][2]);
            expected[i] = {release, deposit, out};
            released += f->get_area() * release;
            exported += out;
            balance += f->get_area() * (deposit - release) + 1000. * out;
        }
        const auto& comm = fan->_comm_world;
        const double mass = boost::mpi::all_reduce(comm, released, std::plus<double>());
        EXPECT_GT(mass, 0.);
        EXPECT_EQ(boost::mpi::all_reduce(comm, exported, std::plus<double>()) > 0., outlet);
        const double imbalance = boost::mpi::all_reduce(comm, balance, std::plus<double>());
        const bool coupled = cfg.get("event_integrator", "legacy") == "cvode";
        // Use a tighter budget than the module's production guard even
        // with the iterative coupled solve and BDF history corrections.
        EXPECT_NEAR(imbalance, 0., (coupled ? 1e-9 : 1e-11) * mass);
        if (cfg.get("log_timing", false))
        {
            const double maximum = boost::mpi::all_reduce(comm, max_deposit_difference, boost::mpi::maximum<double>());
            // The releases match. Half the L1 change in destination masses
            // measures the minimum fraction relocated by the solver change.
            const double fraction = boost::mpi::all_reduce(comm, change, std::plus<double>()) / (2. * mass);
            if (comm.rank() == 0)
                SPDLOG_INFO("[snowslide_pde benchmark] changed={} max_deposit_difference_mm={:.9g} "
                            "relocated_fraction={:.9g} imbalance_kg={:.9g}",
                            key, maximum, fraction, imbalance);
        }
    }
}

TEST(SnowSlideEvent, RejectsUnavailableEventIntegrator)
{
    config_file cfg;
    cfg.put("event_integrator", "unknown");
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
#ifndef CHM_USE_SUNDIALS
    cfg.put("event_integrator", "cvode");
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
#endif
}

#ifdef CHM_USE_SUNDIALS
TEST(SnowSlideEvent, CvodeRejectsInvalidControls)
{
    const ConfigChanges invalid{
        {"cvode_abs_tol", "0"}, {"cvode_rel_tol", "-1"}, {"cvode_max_order", "0"}, {"cvode_max_order", "3"}};
    for (const auto& [key, value] : invalid)
    {
        SCOPED_TRACE(key);
        config_file cfg;
        cfg.put("event_integrator", "cvode");
        cfg.put(key, value);
        EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
    }
}

TEST(SnowSlideEvent, CvodeSettlesSkewReversalAndProtectsShelteredExcess)
{
    config_file cfg;
    cfg.put("event_integrator", "cvode");
    cfg.put("event_tail_abs_tol", .1);
    cfg.put("lateral_mobility_length_m", 300.);
    // The sign of the normal drop changes as mobile snow settles. The second
    // case overfills the receiver, whose original 1,100 mm must stay put.
    check_saturated_contour(cfg, 110., 1.61888267, .84, 12.);
    check_saturated_contour(cfg, 30., 1500., 1100.);
}

TEST(SnowSlideEvent, CvodeClosesOpenAndClosedFanBudgets)
{
    // Compare both BDF orders with the same two donors. Refine the legacy
    // reference and allow a small difference in where the slide settles.
    auto cfg = strict_event();
    cfg.put("event_step", .025);
    for (bool outlet : {false, true})
    {
        SCOPED_TRACE(outlet);
        auto spec = fan_spec();
        spec.get_child("parameters.snowslide_outlet").back().second.put_value(outlet ? 1. : 0.);
        compare_event_runs(spec, cfg, [](mesh_elem f)
                           { return f->cell_global_id == 0 || f->cell_global_id == 2 ? 200. : 0.; }, outlet, 2.,
                           {{"event_integrator", "cvode"}, {"cvode_max_order", "1"}, {"cvode_max_order", "2"}});
    }
}

TEST(SnowSlideEvent, CvodeDrainsSteepInteriorFaceOnProjectedMesh)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 4)
        GTEST_SKIP() << "The fixture has four faces";
    // Project the six UGRID vertices back into the input mesh's Albers CRS.
    // Faces 0..3 correspond to 146484, 146481, 146597 and 148002. The three
    // neighbours have closed outer edges. This isolates the interior face
    // where the November 10 event stalled, with synthetic initial snow.
    std::istringstream json(R"({"mesh":{"version":"1.0.0",
        "proj4":"+proj=aea +lat_0=40 +lon_0=-96 +lat_1=20 +lat_2=60 +x_0=0 +y_0=0 +datum=NAD83 +units=m +no_defs",
        "is_geographic":0,"nvertex":6,"nelem":4,"vertex":[
            [-1285451.3855387077,1389124.6802854883,2664.639892578125],
            [-1285525.1909049293,1389114.2706796834,2559.360107421875],
            [-1285481.701742002,1389094.9147739606,2646.139892578125],
            [-1285513.3216785071,1389051.5114624817,2616.68994140625],
            [-1285539.0148906366,1389164.017589163,2581.010009765625],
            [-1285441.1428299272,1389056.1006008051,2767.510009765625]],
        "elem":[[0,1,2],[2,1,3],[4,1,0],[0,2,5]],"neigh":[[1,3,2],[-1,-1,0],[0,-1,-1],[-1,-1,0]]},
        "parameters":{}})");
    pt::ptree spec;
    pt::read_json(json, spec);
    fan->from_json(spec);
    mesh domain = fan;
    config_file cfg;
    cfg.put("event_integrator", "cvode");
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("log_timing", true);
    cfg.put("event_tail_abs_tol", .01); // The entire release is smaller than the default tail allowance.
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);

    // With a 0.513 m column on face 1, the corrected exit closes when the
    // release is fully mobile and reopens as the denser debris settles.
    constexpr double excess = 1.61888267;
    constexpr std::array vertical{0., .513, .6, .5};
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto id = f->cell_global_id;
        const double normal = id == 0 ? snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998) + excess / 300.
                                      : vertical[id] * std::cos(f->slope());
        (*f)["swe"_s] = normal * 300.;
        (*f)["snowdepthavg"_s] = normal;
        (*f)["snowdepthavg_vert"_s] = normal / std::cos(f->slope());
    }
    slide.run(domain);
    double net = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto id = f->cell_global_id;
        EXPECT_NEAR((*f)["avalanche_release_swe"_s], id == 0 ? excess : 0., 1e-9);
        const double deposit = (*f)["avalanche_deposit_swe"_s];
        EXPECT_GE(deposit, 0.);
        if (id == 1)
            EXPECT_GT(deposit, 0.);
        if (id >= 2)
            EXPECT_NEAR(deposit, 0., 1e-8);
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.);
        net += (*f)["delta_avalanche_mass"_s];
    }
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>()), 0., 1e-8);
}
#endif

TEST(SnowSlideEvent, DefaultEventMatchesExplicitE8)
{
    // Every override should leave the exact same release, face deposits and outlet export.
    auto spec = fan_spec();
    spec.get_child("parameters.snowslide_outlet").back().second.put_value(1.);
    compare_event_runs(spec, {}, [](mesh_elem f)
                       { return f->cell_global_id == 0 || f->cell_global_id == 2 ? 500. : 0.; }, true, 0.,
                       {{"event_integrator", "legacy"},
                        {"event_step", "8"},
                        {"event_abs_tol", "2"},
                        {"event_rel_tol", "0.001"},
                        {"event_tail_abs_tol", "5"},
                        {"event_tail_rel_tol", "0"},
                        {"event_tail_max_step", "4096"},
                        {"event_transport_abs_tol", "1e-5"},
                        {"event_tail_transport_abs_tol", "1e-5"}});
}

TEST(SnowSlideEvent, LateralMobilityInheritsTheConfiguredDownhillLength)
{
    auto spec = fan_spec();
    spec.get_child("parameters.snowslide_outlet").back().second.put_value(1.);
    config_file cfg;
    cfg.put("mobility_length_m", 90.);
    compare_event_runs(spec, cfg,
                       [](mesh_elem f) { return f->cell_global_id == 0 || f->cell_global_id == 2 ? 500. : 0.; }, true,
                       0., {{"lateral_mobility_length_m", "90"}});
}

TEST(SnowSlideEvent, TransportTolerancePreservesTheFanDepositAndOutletBudget)
{
    auto spec = fan_spec();
    spec.get_child("parameters.snowslide_outlet").back().second.put_value(1.);
    auto cfg = strict_event();
    cfg.put("event_step", 8.);
    cfg.put("event_transport_abs_tol", 0.);
    EXPECT_THROW({ snowslide_pde invalid(cfg); }, module_error);
    cfg.put("event_transport_abs_tol", 1e-9);
    cfg.put("event_tail_transport_abs_tol", "invalid");
    EXPECT_THROW({ snowslide_pde invalid(cfg); }, module_error);
    cfg.put("event_tail_transport_abs_tol", 1e-9);
    cfg.put("event_tail_batched_sweeps", false);
    compare_event_runs(spec, cfg, [](mesh_elem f)
                       { return f->cell_global_id == 0 || f->cell_global_id == 2 ? 500. : 0.; }, true, .01,
                       {{"event_transport_abs_tol", "1e-5"},
                        {"event_tail_transport_abs_tol", "1e-5"},
                        {"event_tail_batched_sweeps", "true"}});
}

// Opt-in timing case. A connected 672-face valley with a finite hillslope release and a
// transition from 40 m to 22 m columns exercises the many short steps seen in large bursts.
void replay_connected_valley(double scale, config_file cfg, double deposit_tolerance, ConfigChanges changes)
{
    constexpr int nx = 28, ny = 12;
    std::vector<int> xs{0};
    for (int ix = 0; ix < nx; ++ix)
        xs.push_back(xs.back() + (ix < 18 ? 40 : 22));
    auto spec = graded_fan(xs, ny, 40);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        auto coordinate = vertex.second.begin();
        const double x = (coordinate++)->second.get_value<double>();
        const double y = (coordinate++)->second.get_value<double>() - 220.;
        coordinate->second.put_value(1700. - .78 * std::min(x, 440.) - .14 * std::max(x - 440., 0.) + .001 * (y * y));
        if (scale != 1.)
            for (auto& v : vertex.second)
                v.second.put_value(scale * v.second.get_value<double>());
    }
    cfg.put("event_step", 8.);
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("log_timing", true);
    compare_event_runs(
        spec, cfg,
        [](mesh_elem f)
        {
            const int ix = f->cell_global_id / (2 * ny), iy = (f->cell_global_id / 2) % ny;
            const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
            if (ix >= 2 && ix < 13 && iy >= 2 && iy < 10)
                return capacity + (1250. + 180. * std::sin(ix + .2 * iy));
            return .75 * capacity;
        },
        false, deposit_tolerance, changes);
}

#ifdef CHM_USE_SUNDIALS
TEST(SnowSlideEvent, DISABLED_CvodeConnectedValley)
{
    // Replay the same release, default E8 stopping mass and 2:1 anisotropy.
    // Log the maximum local displacement of deposition as well as wall time.
    config_file cfg;
    cfg.put("lateral_mobility_length_m", 300.);
    replay_connected_valley(1., cfg, 60.,
                            {{"event_integrator", "cvode"}, {"cvode_abs_tol", ".001"}, {"cvode_abs_tol", ".01"}});
}
#endif

TEST(SnowSlideEvent, DISABLED_ConnectedValleyBurst)
{
    replay_connected_valley(1., strict_event(), .1,
                            {{"event_transport_abs_tol", "1e-5"}, {"event_tail_transport_abs_tol", "1e-5"}});
}

TEST(SnowSlideEvent, DISABLED_ConnectedValleyTail)
{
    // Scale all three coordinates together to retain the release slopes while raising
    // the event mass to about 4.61 billion kg. The smallest triangle was 440 m².
    constexpr double scale = 5.16064367;
    auto cfg = strict_event();
    cfg.put("event_transport_abs_tol", 1e-5);
    cfg.put("event_tail_transport_abs_tol", 1e-5);
    cfg.put("event_tail_batched_sweeps", false);
    cfg.put("event_tail_rel_tol", 0.);
    for (double target_kg : {57.5541275, 46084.3332})
    {
        cfg.put("event_tail_abs_tol", target_kg / (440. * scale * scale));
        replay_connected_valley(scale, cfg, 1., {{"event_tail_batched_sweeps", "true"}});
    }
}

TEST(SnowSlideEvent, DepositDensityUsesTheReceivingColumnAndSurvivesTheHandoff)
{
    auto fan = std::make_shared<FanMesh>();
    mesh domain = fan;
    auto spec = fan_spec();
    fan->from_json(spec);
    config_file cfg;
    cfg.put("deposit_density_mode", "wet_dry");
    snowslide_pde slide(cfg);
    slide.set_optional_found("Sliq[0]");
    slide.global_param = std::make_shared<global>();
    std::set<std::string> fields{"swe", "snowdepthavg", "snowdepthavg_vert", "Sliq[0]", "drift_mass"};
    for (const auto& v : *slide.provides())
        fields.insert(v.name);
    fan->init_timeseries(fields);
    fan->distribute();
    slide.init(domain);
    // Two steep donors, a wet receiving face, and a bare receiving face.
    constexpr std::array swe{200., 10., 200., 0.}, liquid{0., .3, -9999., 0.}, rho{350., 500., 400., 400.};
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto id = f->cell_global_id;
        (*f)["swe"] = swe[id];
        (*f)["snowdepthavg"] = swe[id] / 250.;
        (*f)["snowdepthavg_vert"] = (*f)["snowdepthavg"] / std::cos(f->slope());
        (*f)["Sliq[0]"] = liquid[id];
    }
    slide.run(domain);
    // Use the same reader as the four snow models, with both gross and legacy fields available.
    snowslide_pde reader(config_file{});
    snow_redistribution::declare_inputs(reader);
    for (const auto& key : *reader.optionals())
        reader.set_optional_found(key);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto id = f->cell_global_id;
        EXPECT_EQ((*f)["avalanche_deposit_density"], rho[id]);
        const double deposited = (*f)["avalanche_deposit_swe"];
        const double released = (*f)["avalanche_release_swe"];
        const double ddepth = (*f)["delta_avalanche_snowdepth"] / f->get_area();
        EXPECT_NEAR(ddepth, deposited / rho[id] - released / 250., 1e-10);
        if (id == 1 || id == 3)
        {
            EXPECT_GT(deposited, 1.);
        }
        // Simultaneous release and differently packed replacement on the same face.
        (*f)["drift_mass"] = 15.;
        (*f)["avalanche_release_swe"] = (*f)["avalanche_deposit_swe"] = 20.;
        (*f)["avalanche_deposit_density"] = 400.;
        (*f)["delta_avalanche_mass"] = 0.;
        auto mixed = snow_redistribution::read(reader, f);
        EXPECT_EQ(mixed.erosion(), 20.);
        EXPECT_EQ(mixed.incoming(), 35.);
        EXPECT_DOUBLE_EQ(mixed.incoming_depth(), .1);
        EXPECT_DOUBLE_EQ(mixed.incoming_density(), 350.);
        (*f)["drift_mass"] = -5.;
        mixed = snow_redistribution::read(reader, f);
        EXPECT_EQ(mixed.erosion(), 25.);
        EXPECT_EQ(mixed.incoming(), 20.);
        EXPECT_DOUBLE_EQ(mixed.incoming_depth(), .05);
    }
}

TEST(SnowSlideEvent, RestoresNetTransferFromAnOlderCheckpoint)
{
    auto fan = std::make_shared<FanMesh>();
    mesh domain = fan;
    auto spec = fan_spec();
    fan->from_json(spec);
    snowslide_pde slide(config_file{});
    slide.global_param = std::make_shared<global>();
    std::set<std::string> fields;
    for (const auto& v : *slide.provides())
        fields.insert(v.name);
    fan->init_timeseries(fields);
    fan->distribute();
    slide.init(domain);
    const auto path =
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("slide-old-%%%%-%%%%.nc");
    {
        netcdf file;
        file.create(path.string());
        for (const std::string key : {"delta_avalanche_mass", "delta_avalanche_snowdepth", "delta_avalanche_mass_sum",
                                      "delta_avalanche_snowdepth_sum"})
        {
            const std::string name = "snowslide_pde:" + key;
            file.create_variable1D(name, fan->size_local_faces());
            for (size_t i = 0; i < fan->size_local_faces(); ++i)
                file.put_var1D(name, i, (key == "delta_avalanche_mass" ? .02 : .04) * fan->face(i)->get_area());
        }
    }
    {
        netcdf file;
        file.open(path.string());
        slide.load_checkpoint(domain, file);
    }
    boost::filesystem::remove(path);
    snowslide_pde reader(config_file{});
    snow_redistribution::declare_inputs(reader);
    for (auto key : {"delta_avalanche_mass", "delta_avalanche_snowdepth", "avalanche_deposit_density"})
        reader.set_optional_found(key);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto incoming = snow_redistribution::read(reader, f);
        EXPECT_NEAR(incoming.deposit, 20., 1e-12);
        EXPECT_NEAR(incoming.density, 500., 1e-12);
        EXPECT_DOUBLE_EQ(incoming.release, 0.);
    }
}

TEST(SnowSlideHalo, ExchangesPairedFieldsInOrderAndPreservesScalarTransfers)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() < 2 || fan->_comm_world.size() > 4)
        GTEST_SKIP() << "The fixture needs two to four MPI ranks";
    // Multiple faces share each partition boundary. Each message must respect
    // the face order agreed during setup as well as the current list of fields.
    auto spec = graded_fan({0, 10, 20, 30, 40}, 3, 10);
    fan->from_json(spec);
    fan->init_timeseries({"first", "second"});
    fan->distribute();
    constexpr auto first = xxh64::hash("first", 5);
    constexpr auto second = xxh64::hash("second", 6);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        (*f)[first] = 10. + f->cell_global_id;
        (*f)[second] = -20. - f->cell_global_id;
    }
    fan->ghost_neighbors_communicate_variables({second, first});
    const auto check_ghosts = [&](double first_base, double second_base)
    {
        size_t checked = 0;
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
            for (int j = 0; j < 3; ++j)
                if (auto n = fan->face(i)->neighbor(j); n != nullptr && n->is_ghost)
                {
                    EXPECT_DOUBLE_EQ((*n)[first], first_base + n->cell_global_id);
                    EXPECT_DOUBLE_EQ((*n)[second], second_base - n->cell_global_id);
                    ++checked;
                }
        EXPECT_GT(checked, 1U);
    };
    check_ghosts(10., -20.);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        (*f)[first] += 30.;
        (*f)[second] = 100. - f->cell_global_id;
    }
    fan->ghost_neighbors_communicate_variable("first");
    check_ghosts(40., -20.);
    fan->ghost_neighbors_communicate_variables({first, second});
    check_ghosts(40., 100.);

    // The reverse transfer uses the same peer tags. All ghost copies of a
    // shared face carry the same value, regardless of which peer returns it.
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
        (*fan->face(i))[first] = 0.;
    fan->ghost_to_neighbors_communicate_variable(first);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        bool shared = false;
        for (int j = 0; j < 3; ++j)
            if (auto n = f->neighbor(j); n != nullptr && n->is_ghost)
                shared = true;
        EXPECT_DOUBLE_EQ((*f)[first], shared ? 40. + f->cell_global_id : 0.);
    }
}

TEST_P(SnowSlideFan, TwoSourcesFeedTwoFanFacesAndCloseTheWaterBudget)
{
    auto fan = std::make_shared<FanMesh>();
    if (fan->_comm_world.size() > 4)
        GTEST_SKIP() << "The fixture has four faces";
    auto spec = fan_spec();
    const bool outlet = GetParam() == Boundary::outlet;
    const bool water = GetParam() == Boundary::water;
    const bool wind = GetParam() == Boundary::closed_with_wind;
    const bool trace = GetParam() == Boundary::closed || wind;
    if (GetParam() == Boundary::raised_fan)
        spec.get_child("mesh.vertex").back().second.back().second.put_value(0.3); // A 0.1 m adverse bed step.
    if (water)
    {
        pt::ptree cover;
        for (int id : {0, 0, 0, 1})
        {
            pt::ptree value;
            value.put_value(id);
            cover.push_back({"", value});
        }
        spec.add_child("parameters.landcover", cover);
    }
    fan->from_json(spec);
    fan->face(3)->parameter("snowslide_outlet"_s) = outlet ? 1 : 0;
    mesh domain = fan;
    auto config = strict_event();
    if (wind)
    {
        config.put("reserve_drift_erosion", true);
        config.put("log_timing", true);
    }
    snowslide_pde slide(config);
    slide.global_param = std::make_shared<global>();
    slide.global_param->parameters.put("landcover.1.is_water", true);
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    if (wind)
        variables.insert("drift_mass");
    if (trace)
    {
        slide.set_optional_found("crocus_pending_snow");
        variables.insert("crocus_pending_snow");
    }
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const bool source = f->cell_global_id == 0 || f->cell_global_id == 2;
        (*f)["swe"_s] = source ? 200 : 0;
        (*f)["snowdepthavg"_s] = source ? 0.4 : 0;
        (*f)["snowdepthavg_vert"_s] = (*f)["snowdepthavg"_s] / std::cos(f->slope());
        if (wind)
        {
            constexpr std::array drift{-100., 0., 100., -9999.};
            (*f)["drift_mass"_s] = drift[f->cell_global_id];
        }
        if (trace)
        {
            (*f)["crocus_pending_snow"_s] = f->cell_global_id == 1 ? 0.00005 : 0;
            (*f)["swe"_s] += (*f)["crocus_pending_snow"_s];
        }
    }
    if (water)
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
            if (auto f = fan->face(i); f->cell_global_id == 3)
                (*f)["swe"_s] = (*f)["snowdepthavg"_s] = (*f)["snowdepthavg_vert"_s] = -9999.;
    slide.global_param->first_time_step = false;
    slide.run(domain);
    // A closed and an exporting event must give the same fan split on all partitions.
    std::vector<double> adaptive_deposit(fan->size_local_faces());
    double net = 0, exported = 0;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const bool source = f->cell_global_id == 0 || f->cell_global_id == 2;
        const double source_release = wind && f->cell_global_id == 0 ? 50. : 150.;
        EXPECT_EQ((*f)["avalanche_deposit_density"_s], 400.);
        EXPECT_DOUBLE_EQ((*f)["avalanche_release_swe"_s], source ? source_release : 0.);
        if (water && f->cell_global_id == 3)
            EXPECT_EQ((*f)["avalanche_deposit_swe"_s], 0.);
        else if (!source)
            EXPECT_GT((*f)["avalanche_deposit_swe"_s], 1.0);
        EXPECT_GE((*f)["avalanche_deposit_swe"_s], 0);
        if (trace && f->cell_global_id == 1)
            EXPECT_DOUBLE_EQ((*f)["swe"_s], 0.00005);
        net += (*f)["delta_avalanche_mass"_s];
        exported += (*f)["avalanche_export_volume"_s];
        RecordProperty("face_" + std::to_string(f->cell_global_id) + "_deposit_mm",
                       std::to_string((*f)["avalanche_deposit_swe"_s]));
        adaptive_deposit[i] = (*f)["avalanche_deposit_swe"_s];
    }
    net = boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>());
    exported = boost::mpi::all_reduce(fan->_comm_world, exported, std::plus<double>());
    EXPECT_NEAR(net + exported, 0, 1e-7);
    if (outlet)
        EXPECT_GT(exported, 0);
    else
        EXPECT_EQ(exported, 0);
    // Persist the coupling state before another module consumes it.
    const auto path =
        boost::filesystem::temp_directory_path() / boost::filesystem::unique_path("chm-slide-%%%%-%%%%-%%%%.nc");
    constexpr std::array keys{"delta_avalanche_mass",          "delta_avalanche_snowdepth", "delta_avalanche_mass_sum",
                              "delta_avalanche_snowdepth_sum", "avalanche_release_swe",     "avalanche_deposit_swe",
                              "avalanche_deposit_density"};
    std::vector<std::array<double, keys.size()>> saved(fan->size_local_faces());
    {
        netcdf file;
        file.create(path.string());
        slide.checkpoint(domain, file);
    }
    for (size_t i = 0; i < saved.size(); ++i)
        for (size_t k = 0; k < keys.size(); ++k)
        {
            auto& value = (*fan->face(i))[keys[k]];
            saved[i][k] = value;
            value = 0;
        }
    {
        netcdf file;
        file.open(path.string());
        slide.load_checkpoint(domain, file);
    }
    boost::filesystem::remove(path);
    for (size_t i = 0; i < saved.size(); ++i)
        for (size_t k = 0; k < keys.size(); ++k)
            EXPECT_DOUBLE_EQ((*fan->face(i))[keys[k]], saved[i][k]);

    // Repeat the same snapshot at a much finer fixed event step.
    config_file fixed = config;
    fixed.put("adaptive", false);
    fixed.put("event_step", 0.005);
    snowslide_pde reference(fixed);
    if (trace)
        reference.set_optional_found("crocus_pending_snow");
    reference.global_param = slide.global_param;
    reference.init(domain);
    reference.run(domain);
    for (size_t i = 0; i < saved.size(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], adaptive_deposit[i], 2.0);
        (*f)["swe"_s] = 0;
    }
    slide.run(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
        EXPECT_EQ((*fan->face(i))["delta_avalanche_mass"_s], 0);
    if (trace)
    {
        // A positive SWE with zero depths must be accounted for by the column's pending snow.
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
            if (auto f = fan->face(i); f->cell_global_id == 1)
                (*f)["swe"_s] = 1.;
        EXPECT_THROW(slide.run(domain), module_error);
    }
}
INSTANTIATE_TEST_SUITE_P(Boundary, SnowSlideFan,
                         ::testing::Values(Boundary::closed, Boundary::closed_with_wind, Boundary::outlet,
                                           Boundary::raised_fan, Boundary::water));
} // namespace
