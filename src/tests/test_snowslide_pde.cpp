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
            // With tau = 1, the initial deposition rate equals the sheltered excess.
            const double settled = snowslide::exchange_rate(excess.mass, 0., 0., exposure, 0.).rate;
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

TEST(SnowSlidePhysics, ExchangeRateIsBoundedByMobileSnowAndFreshDebris)
{
    // The local mobile target excludes the underlying column. Entrainment
    // toward that target also needs an open exit through the deposit.
    for (double m : {0., 10., 200.})
        for (double d : {0., 100.})
            for (double room : {0., 20., 500.})
                for (double uncovered : {-.1, .002, .05})
                {
                    const double lift = snowslide::remobilization_rate(.04, uncovered, 100., 30000.);
                    const auto rate = snowslide::exchange_rate(m, d, room, 150., lift);
                    const double target = std::clamp(m + d - room, 0., 150.);
                    EXPECT_DOUBLE_EQ(rate.rate, std::max(m - target, -lift));
                    EXPECT_GE(rate.rate, -d);
                    EXPECT_LE(rate.rate, m);
                }
}

TEST(SnowSlidePhysics, ExchangeJacobianMatchesRatesWithFixedAperture)
{
    // Stay away from transitions between full settling, storage control,
    // exposure control and lift control when differencing the rates.
    constexpr double h = 1e-4;
    for (double room : {0., 12., 200.})
        for (double exposure : {0., 30., 150.})
            for (double lift : {2., 100.})
            {
                const auto exchange = [=](double m, double d)
                { return snowslide::exchange_rate(m, d, room, exposure, lift); };
                const auto rate = exchange(100., 5.);
                EXPECT_NEAR(rate.d_mobile, (exchange(100. + h, 5.).rate - exchange(100. - h, 5.).rate) / (2. * h),
                            1e-9);
                EXPECT_NEAR(rate.d_deposit, (exchange(100., 5. + h).rate - exchange(100., 5. - h).rate) / (2. * h),
                            1e-9);
            }
}

TEST(SnowSlidePhysics, StorageAndReliefSetTheEquilibriumBeforeRelaxation)
{
    // At full exposure, 12 mm of storage accepts 12 mm per event time
    // initially. Deposition slows as that storage fills.
    const double open = snowslide::exposure_limit(.01, 100., 300.);
    EXPECT_EQ(snowslide::exchange_rate(100., 0., 0., open, 0.).rate, 0.);
    EXPECT_EQ(snowslide::exchange_rate(100., 0., 12., open, 0.).rate, 12.);
    EXPECT_EQ(snowslide::exchange_rate(100., 5., 12., open, 0.).rate, 7.);
    EXPECT_EQ(snowslide::exchange_rate(100., 0., 0., 0., 0.).rate, 100.);

    // The paper profile gives shallow slopes unlimited storage.
    const double unlimited = paper(25, 0., 0.).capacity_left;
    EXPECT_EQ(snowslide::exchange_rate(100., 80., unlimited, open, open).rate, 100.);
}

TEST(SnowSlidePhysics, ExchangeSecantOnlyStrengthensResolvedPartitionChanges)
{
    // Almost all of the change in m is a transfer from D. Remove the
    // contribution of the small change in total before estimating R_m.
    snowslide::ExchangeRate rate{.49, 1., -2.};
    EXPECT_TRUE(snowslide::refine_exchange_slope(rate, 0., .1, .005, 1e-5));
    EXPECT_NEAR(rate.d_mobile - rate.d_deposit, 5., 1e-12);
    EXPECT_DOUBLE_EQ(rate.rate, .49);
    EXPECT_DOUBLE_EQ(rate.d_deposit, -2.);
    EXPECT_FALSE(snowslide::refine_exchange_slope(rate, .48, .1, 0., 1e-5));  // weaker damping
    EXPECT_FALSE(snowslide::refine_exchange_slope(rate, 1., .1, 0., 1e-5));   // reversed slope
    EXPECT_FALSE(snowslide::refine_exchange_slope(rate, 0., 1e-6, 0., 1e-5)); // below resolution
    EXPECT_FALSE(snowslide::refine_exchange_slope(rate, 0., .01, .01, 1e-5)); // changing inventory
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
    EXPECT_EQ(snowslide::exchange_rate(0., 0., source.capacity_left, open, open).rate, 0.);
    EXPECT_EQ(snowslide::exchange_rate(0., 100., source.capacity_left, open, open).rate, -100.);

    // A partly empty track holds 20 mm. The excess above that equilibrium
    // can return to flow even when the face starts with no mobile snow.
    for (double d : {100., 60., 40., 30., 20.})
        EXPECT_EQ(snowslide::exchange_rate(100. - d, d, 20., open, open).rate, 20. - d);
    EXPECT_EQ(snowslide::exchange_rate(80., 20., 20., 0., 0.).rate, 80.);
}

TEST(SnowSlidePhysics, MobileHeadAloneCannotExcavateAFreshDeposit)
{
    // A head drop can sustain existing flow while the stationary deposit
    // still lies below the adjacent snow surface. Only exposed debris can move.
    EXPECT_EQ(snowslide::exchange_rate(10., 100., 20., 150., 0.).rate, 0.);
    const double lift = snowslide::remobilization_rate(.04, .05, 100., 300. * 100.);
    EXPECT_DOUBLE_EQ(lift, 12.);
    EXPECT_DOUBLE_EQ(snowslide::exchange_rate(10., 100., 20., 150., lift).rate, -12.);
    EXPECT_EQ(snowslide::exchange_rate(10., 100., 20., 15., lift).rate, -5.);
    EXPECT_EQ(snowslide::exchange_rate(10., 100., 20., 5., 0.).rate, 5.);
}

TEST(SnowSlidePhysics, RemobilizationStopsAsTheDownhillExitCloses)
{
    // On a skew pair even a 10 m centre drop can leave only 5 mm of
    // outward relief. A smaller opening through the deposit limits lift.
    const auto lift = [](double relief, double clearance)
    { return snowslide::remobilization_rate(relief, clearance, 16., 300. * 150.); };
    EXPECT_NEAR(lift(.005, 10.), 14.0625, 1e-12);
    EXPECT_NEAR(lift(.005, .003), 8.4375, 1e-12);
    EXPECT_EQ(lift(.005, 0.), 0.);
    EXPECT_EQ(lift(.005, -.003), 0.);
    EXPECT_EQ(lift(-.005, .003), 0.);
}

TEST(SnowSlidePhysics, SettlingIsContinuousAsTheDownhillGradeCrossesZero)
{
    // A 0.2% grade over 100 m exposes 60 mm SWE, sheltering 40 mm.
    const auto settle = [](double room, double grade)
    { return snowslide::exchange_rate(100., 0., room, snowslide::exposure_limit(grade, 100., 300.), 0.).rate; };
    EXPECT_NEAR(settle(12., .002), 40., 1e-12);
    EXPECT_NEAR(settle(35., .002), 40., 1e-12);
    EXPECT_EQ(settle(100., .002), 100.);
    EXPECT_NEAR(settle(0., 1e-11), 100. - 3e-7, 1e-12);
    EXPECT_EQ(settle(0., -1e-11), 100.);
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
            EXPECT_NEAR(snowslide::exchange_rate(300., 0., 0., snowslide::exposure_limit(grade, 50., 300.), 0.).rate,
                        150., 1e-12);
            EXPECT_NEAR(snowslide::exchange_rate(300., 0., 0., snowslide::exposure_limit(grade, 25., 300.), 0.).rate,
                        225., 1e-12);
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

// Limit the final mobile mass separately from the BDF truncation error.
config_file strict_event()
{
    config_file cfg;
    cfg.put("cvode_abs_tol", 1e-6);
    cfg.put("cvode_rel_tol", 1e-6);
    cfg.put("event_tail_abs_tol", .1);
    cfg.put("event_tail_rel_tol", 1e-8);
    cfg.put("event_tail_max_step", "auto");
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
    // The footprint samples only x > 160 m. A trace can settle above that
    // section. Require all but one part per billion to reach the fan, in
    // addition to the whole-domain conservation check above.
    EXPECT_NEAR(moments[0], total, 1e-9 * total);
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
    // Identical 320,000 kg release and terrain with the default integration tolerances.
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

TEST(SnowSlideEvent, TailStepCeilingCanMatchOrExceedTheActiveCeiling)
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
    const snowslide::EventStepLimits limits{.automatic = true};
    EXPECT_EQ(limits.next(8., true, true, false), 1024.);
    EXPECT_EQ(limits.next(1024., false, true, false), 1024.);
    EXPECT_EQ(limits.next(1024., true, true, false), 2048.);
    EXPECT_EQ(limits.next(2048., true, true, false), 4096.);
    EXPECT_EQ(limits.next(4096., true, false, false), 8.);
}

TEST(SnowSlideEvent, FilmCeilingRespectsConcentrationAndExplicitLimits)
{
    // The fraction can stay high on trace releases. If the snow piles
    // up again, immediately restore the ordinary active or tail ceiling.
    snowslide::EventStepLimits limits;
    EXPECT_EQ(limits.next(8., true, false, true), 1024.);
    EXPECT_EQ(limits.next(4096., true, false, true), 8192.);
    EXPECT_EQ(limits.next(8192., true, false, false), 8.);
    EXPECT_EQ(limits.next(8192., true, true, false), 4096.);
    double ceiling = 8.;
    for (int i = 0; i < 100; ++i)
        ceiling = limits.next(ceiling, true, false, true);
    const double time = ceiling * snowslide::SettlementBudget::maximum;
    EXPECT_GT(time + limits.active, time);

    limits.tail = 1024.;
    EXPECT_EQ(limits.next(1024., true, true, false), 1024.);
    EXPECT_EQ(limits.next(1024., true, false, true), 1024.);
    limits.tail = 8.;
    EXPECT_EQ(limits.next(8., true, true, true), 8.);
}

TEST(SnowSlideEvent, StepBudgetRequiresDecliningPeakExcessWhenMassPasses)
{
    snowslide::SettlementBudget budget;
    EXPECT_EQ(budget.limit, 100000);
    ASSERT_TRUE(budget.review(50000, 2., 1., 30., 10.));
    EXPECT_EQ(budget.limit, 100000);

    // Both tests still failing, or a flat, rebounding or slow peak.
    EXPECT_FALSE(budget.review(100000, 1.43, 1., 15., 10.));
    EXPECT_FALSE(budget.review(100000, 2., 1., 10., 10.));
    EXPECT_FALSE(budget.review(100000, 2.1, 1., 10., 10.));
    EXPECT_FALSE(budget.review(100000, 1.95, 1., 10., 10.));
    EXPECT_EQ(budget.limit, 100000);

    ASSERT_TRUE(budget.review(100000, 1.43, 1., 10., 10.));
    EXPECT_EQ(budget.limit, 150000);
    EXPECT_FALSE(budget.review(150000, 1.42, 1., 8., 10.));
    EXPECT_FALSE(budget.review(150000, 1.1, 1., 11., 10.));
    EXPECT_FALSE(budget.review(150000, .9, 1., 11., 10.));
    ASSERT_TRUE(budget.review(150000, 1.1, 1., 8., 10.));
    EXPECT_EQ(budget.limit, 200000);
    EXPECT_FALSE(budget.review(200000, 1.01, 1., 8., 10.));
}

TEST(SnowSlideEvent, StepBudgetExtendsForDrainingMassBelowTheLocalLimit)
{
    // May 26, 2018. Every face passed the 1 mm test. The remaining
    // mass above the 1% target fell by 65.6% between the two samples.
    snowslide::SettlementBudget budget;
    constexpr double target = 8155.41676;
    ASSERT_TRUE(budget.review(50000, .390, 1., 25081., target));
    ASSERT_TRUE(budget.review(100000, .29543141, 1., 13970.1462, target));
    EXPECT_EQ(budget.limit, 150000);

    // Synthetic continuation. Compare against the most recent sample,
    // even when the peak continues to fall faster than the mass.
    EXPECT_FALSE(budget.review(150000, .1, 1., 13970.1462, target));
    EXPECT_FALSE(budget.review(150000, .1, 1., 14500., target));
    EXPECT_FALSE(budget.review(150000, .1, 1., 13500., target));
    ASSERT_TRUE(budget.review(150000, .1, 1., 10000., target));
    EXPECT_EQ(budget.limit, 200000);
    EXPECT_FALSE(budget.review(200000, .05, 1., 8200., target));
}

TEST(SnowSlideEvent, StepBudgetChecksMassExcessEvenWithTheLocalTestDisabled)
{
    snowslide::SettlementBudget budget;
    ASSERT_TRUE(budget.review(50000, 2., 0., 110., 100.));
    EXPECT_FALSE(budget.review(100000, 1., 0., 109.01, 100.));
    ASSERT_TRUE(budget.review(100000, 2., 0., 109., 100.));
    EXPECT_EQ(budget.limit, 150000);
}

TEST(SnowSlideEvent, TailStoppingTolerancesRequireAPositiveMassBound)
{
    config_file cfg;
    cfg.put("event_tail_abs_tol", 0.);
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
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
    cfg.put("event_tail_abs_tol", "5mm");
    EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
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
                             double apex_shift = 0., double area = 576.)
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
    // Scale horizontal dimensions and relief together to keep the same slope.
    if (area != 576.)
    {
        const double scale = std::sqrt(area / 576.);
        for (auto& v : spec.get_child("mesh.vertex"))
        {
            auto coord = v.second.begin();
            coord->second.put_value(coord->second.get_value<double>() * scale);
            ++coord;
            coord->second.put_value(coord->second.get_value<double>() * scale);
            ++coord;
            coord->second.put_value(1000. + (coord->second.get_value<double>() - 1000.) * scale);
        }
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
    double net = 0., mobile = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_release_swe"_s], f->cell_global_id == 0 ? release_swe : 0., 1e-10);
        const double offset = f->cell_global_id == 0 ? difference : -difference;
        // At trace scale a 0.1 mm absolute check would allow no transfer at all.
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], (release_swe + offset) / 2., std::min(.1, .1 * release_swe));
        EXPECT_NEAR(f->get_area(), area, 1e-8);
        mobile += f->get_area() * (*f)["snowslide_pde_mobile"_s];
        EXPECT_DOUBLE_EQ((*f)["avalanche_export_volume"_s], 0.);
        net += (*f)["delta_avalanche_mass"_s];
    }
    EXPECT_LE(boost::mpi::all_reduce(fan->_comm_world, mobile, std::plus<double>()),
              area * release_swe * cfg.get("event_tail_rel_tol", .01));
    EXPECT_NEAR(boost::mpi::all_reduce(fan->_comm_world, net, std::plus<double>()), 0., 1e-8);
}

void check_saturated_contour(double rise, double sheltered_swe = 0.)
{
    check_saturated_contour(strict_event(), rise, 1500., sheltered_swe);
}

TEST(SnowSlideEvent, SaturatedFacesSettleAcrossALevelSharedEdge) { check_saturated_contour(110.); }

TEST(SnowSlideEvent, TraceRegionRoutesSnowBeforeMeetingItsMassLimit)
{
    // Region 193648 reported 0.338415191 kg released and 0.0547283652 kg
    // on a face carrying 2.76453743e-5 mm. Reproduce those scales on a
    // saturated contour. With two ranks the receiver starts on the other
    // partition with no mobile snow.
    constexpr double area = .0547283652 / 2.76453743e-5;
    config_file cfg;
    cfg.put("cvode_abs_tol", .001);
    cfg.put("cvode_tail_mobile_abs_tol", .05);
    cfg.put("lateral_mobility_length_m", 300.);
    check_saturated_contour(cfg, 48., .338415191 / area, 0., 0., area);
    // Merely switching from 8 to a fixed ceiling of 4096 still exhausts
    // the budget for this smaller release.
    check_saturated_contour(cfg, 48., 1e-5, 0., 0., area);
}

TEST(SnowSlideEvent, DrainingContourPassesTheLocalLimitAfterTheInitialStepBudget)
{
    // Force small intervals to exercise the work guard on two faces.
    // At 100,000 steps the release is over 99% settled but the donor
    // still carries about 1.4 mm. Continue the same BDF history until
    // it crosses 1 mm. Premature settlement misses the deposit split.
    config_file cfg;
    cfg.put("event_step", .00093);
    cfg.put("event_tail_max_step", .00093);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("lateral_mobility_length_m", 300.);
    check_saturated_contour(cfg, 48., 1500., 0.);
}

TEST(SnowSlideEvent, DrainingContourPassesTheMassLimitAfterTheInitialStepBudget)
{
    // Limit the interval on a small release to reproduce the May 26
    // review conditions. At 100,000 steps the peak is about 0.295 mm
    // but 1.7% is still mobile. Both extensions are needed to reach
    // the default 1% mass target without using relaxed mobile weights.
    config_file cfg;
    cfg.put("event_step", .0049);
    cfg.put("event_tail_max_step", .0049);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("cvode_tail_mobile_abs_tol", .05);
    cfg.put("lateral_mobility_length_m", 300.);
    check_saturated_contour(cfg, 48., 17.25, 0.);
}

TEST(SnowSlideEvent, SteepDepositDrainsWithALargeStepCeiling)
{
    // The sheltered receiver stands 7 mm above the retained donor. The
    // released layer stands 5.39 mm tall when mobile and 10.1 mm when
    // deposited. Require transfer to the receiver and mass closure.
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
    // the centre clearance would miss this reversal.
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

    // This 7.8e-8 kg target requires the integration error to resolve a
    // 1e-8 mm layer on the donor. The smaller face receives twice that SWE.
    cfg.put("event_tail_abs_tol", 0.);
    cfg.put("cvode_abs_tol", 1e-10);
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

    // Local and global safeguards must each be able to keep the event
    // running. The donor is twice as large as the smallest face. A local
    // threshold of 0.01 mm should therefore stop near 0.01, not 0.005 mm.
    const auto check_tail = [&](double expected)
    {
        snowslide_pde bounded(cfg);
        bounded.global_param = slide.global_param;
        bounded.init(domain);
        bounded.run(domain);
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
            if (fan->face(i)->cell_global_id == 0)
            {
                const double donor = (*fan->face(i))["avalanche_deposit_swe"_s];
                EXPECT_LE(donor, expected);
                EXPECT_GT(donor, .5 * expected);
            }
    };
    cfg.put("event_tail_abs_tol", .01);
    cfg.put("event_tail_rel_tol", .5);
    check_tail(.01);
    cfg.put("event_tail_abs_tol", 5.);
    cfg.put("event_tail_rel_tol", 0.);
    check_tail(1e-4);
    // A 1 mm release meets the default local limit immediately. The
    // default global limit still requires 99% of it to settle or exit.
    cfg.erase("event_tail_abs_tol");
    cfg.erase("event_tail_rel_tol");
    check_tail(.01);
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

TEST(SnowSlideEvent, InitIdentifiesInvalidFacesAndEdgesOnEveryRank)
{
    const boost::mpi::communicator comm;
    if (comm.size() > 4)
        GTEST_SKIP() << "The fixture has four faces";
    // Face 3 belongs to the last rank. Its details must also reach rank zero,
    // even if all of rank zero's own checks passed.
    const auto owner = "rank=" + std::to_string(comm.size() - 1);
    const auto check = [&](pt::ptree spec, std::initializer_list<std::string> expected, bool missing_ghost = false)
    {
        auto fan = std::make_shared<FanMesh>();
        fan->from_json(spec);
        mesh domain = fan;
        config_file cfg;
        cfg.put("release_profile", "chm_vionnet_2021");
        snowslide_pde slide(cfg);
        slide.global_param = std::make_shared<global>();
        std::set<std::string> variables;
        for (const auto& v : *slide.provides())
            variables.insert(v.name);
        fan->init_timeseries(variables);
        fan->distribute();
        // The exchange lists are already paired. Mark an owned neighbour
        // on one rank as a ghost without adding it to those lists.
        if (missing_ghost && comm.rank() == 0)
            fan->face(1)->is_ghost = true;
        try
        {
            slide.init(domain);
            FAIL() << "Accepted invalid mesh";
        }
        catch (const module_error& e)
        {
            const auto message = boost::diagnostic_information(e);
            for (const auto& field : expected)
                EXPECT_NE(message.find(field), std::string::npos) << field << " missing from " << message;
        }
    };

    auto spec = fan_spec();
    spec.put_child("parameters.CanopyHeight", spec.get_child("parameters.snowslide_outlet"));
    spec.get_child("parameters.CanopyHeight").back().second.put_value(-1.25);
    check(spec, {owner, "gid=3", "check=holding_depth", "vegetation=-1.25", "source=face.CanopyHeight"});

    if (comm.size() <= 2)
        check(fan_spec(), {"rank=0", "check=missing_ghost", "neighbour_gid=1"}, true);

    // Incorrectly pair two horizontal exterior edges. Their centres are
    // separated along the edge but the normal distance is zero. Keep the
    // neighbour table reciprocal so the MPI halo exchange still completes.
    spec = graded_fan({0, 10, 20}, 1, 10);
    auto& neighbours = spec.get_child("mesh.neigh");
    std::next(neighbours.begin())->second.front().second.put_value(3);
    neighbours.back().second.front().second.put_value(1);
    check(spec, {"check=normal_distance", "gid=1 edge=0 neighbour_gid=3", "length=10",
                 comm.size() > 1 ? "ghost=true" : "ghost=false"});

    // The geometric area can be positive but in square degrees.
    spec = fan_spec();
    spec.put("mesh.is_geographic", 1);
    check(spec, {"rank=0", "geographic=true", "check=missing_geographic_area", "has_area=false"});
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
        // Use a tighter budget than the module's production guard even
        // with the iterative coupled solve and BDF history corrections.
        EXPECT_NEAR(imbalance, 0., 1e-9 * mass);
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

TEST(SnowSlideEvent, SparseFrontCrossesDryPartitionsAndResetsBetweenEvents)
{
    // A long, narrow chute. The first source sits upstream of both MPI
    // cuts on three ranks. Receivers start with zero event inventory.
    std::vector<int> xs;
    for (int ix = 0; ix <= 24; ++ix)
        xs.push_back(20 * ix);
    auto spec = graded_fan(xs, 1, 20);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        const double x = vertex.second.front().second.get_value<double>();
        vertex.second.back().second.put_value(2500. - 1.5 * std::min(x, 400.));
    }
    auto fan = std::make_shared<FanMesh>();
    fan->from_json(spec);
    mesh domain = fan;
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("log_timing", true);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);

    const auto run = [&](int source)
    {
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
        {
            auto f = fan->face(i);
            const double room = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
            double swe = f->center().x() < 400. ? std::max(0., room - 1e-7) : 0.;
            if (static_cast<int>(f->cell_global_id) == source)
                swe += 25.;
            (*f)["swe"_s] = swe;
            (*f)["snowdepthavg"_s] = swe / 300.;
            (*f)["snowdepthavg_vert"_s] = swe / (300. * std::cos(f->slope()));
        }
        slide.run(domain);
        double balance = 0., downstream = 0.;
        std::vector<double> deposits;
        for (size_t i = 0; i < fan->size_local_faces(); ++i)
        {
            auto f = fan->face(i);
            const double deposit = (*f)["avalanche_deposit_swe"_s];
            EXPECT_GE(deposit, 0.);
            EXPECT_EQ((*f)["avalanche_export_volume"_s], 0.);
            if (source < 0)
            {
                EXPECT_EQ(deposit, 0.);
                EXPECT_EQ((*f)["snowslide_pde_active"_s], 0.);
                EXPECT_EQ((*f)["snowslide_pde_gradient_x"_s], 0.);
                EXPECT_EQ((*f)["snowslide_pde_gradient_y"_s], 0.);
            }
            deposits.push_back(deposit);
            balance += f->get_area() * (deposit - (*f)["avalanche_release_swe"_s]);
            if (f->center().x() > 340.)
                downstream += f->get_area() * deposit;
        }
        const auto& comm = fan->_comm_world;
        EXPECT_NEAR(boost::mpi::all_reduce(comm, balance, std::plus<double>()), 0., 1e-5);
        const double kg = boost::mpi::all_reduce(comm, downstream, std::plus<double>());
        if (source >= 0)
            EXPECT_GT(kg, 4900.); // 5,000 kg released
        else
            EXPECT_EQ(kg, 0.);
        return deposits;
    };
    const auto first = run(11);
    run(29);
    run(-1);
    EXPECT_EQ(first, run(11));
}

// Two sources on the same 128-face mesh. With the divide in place the first
// chute ends at x=680 m and the second at x=1220 m. Removing the divide lets
// the upstream slide reach the other source through initially dry faces.
std::vector<double> two_source_deposits(bool divide, double upstream, double downstream, int rings = 0)
{
    std::vector<int> xs;
    for (int i = 0; i <= 64; ++i)
        xs.push_back(20 * i);
    auto spec = graded_fan(xs, 1, 20);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        const double x = vertex.second.front().second.get_value<double>();
        double z = 2650. - 1.5 * std::min(x, 1220.);
        if (divide)
            z += 1.5 * std::clamp(x - 680., 0., 320.) + .25 * std::clamp(x - 700., 0., 300.);
        vertex.second.back().second.put_value(z);
    }
    auto fan = std::make_shared<FanMesh>();
    fan->from_json(spec);
    mesh domain = fan;
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("cvode_tail_mobile_abs_tol", .05);
    if (rings)
        cfg.put("region_buffer_rings", rings);
    snowslide_pde slide(cfg);
    slide.global_param = std::make_shared<global>();
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *slide.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    slide.init(domain);

    const auto release = [&](size_t gid) { return gid == 63 ? upstream : gid == 119 ? downstream : 0.; };
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
        const double extra = release(f->cell_global_id);
        const double swe = f->slope() > .5 ? capacity + (extra > 0. ? extra : -1e-7) : 0.;
        (*f)["swe"_s] = swe;
        (*f)["snowdepthavg"_s] = swe / 300.;
        (*f)["snowdepthavg_vert"_s] = swe / (300. * std::cos(f->slope()));
    }
    slide.run(domain);

    std::vector<double> local(128), deposits(128);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const auto gid = f->cell_global_id;
        local[gid] = f->get_area() * (*f)["avalanche_deposit_swe"_s];
        EXPECT_GE(local[gid], 0.);
        EXPECT_NEAR((*f)["avalanche_release_swe"_s], release(gid), 1e-9);
        EXPECT_EQ((*f)["avalanche_export_volume"_s], 0.);
        // A replay must publish the signed transfer exactly once.
        EXPECT_NEAR(1000. * (*f)["delta_avalanche_mass_sum"_s], local[gid] - f->get_area() * release(gid), 1e-6);
    }
    boost::mpi::all_reduce(fan->_comm_world, local.data(), 128, deposits.data(), std::plus<double>());
    EXPECT_NEAR(std::accumulate(deposits.begin(), deposits.end(), 0.), 200. * (upstream + downstream), 1e-5);
    return deposits;
}

TEST(SnowSlideEvent, DistantSlidesSettleIndependently)
{
    // Face 63 drains across the rank boundary at x=640 m on two and four
    // ranks. The large slide must not affect either the ordinary small
    // release or the trace film in the other chute.
    const auto large = two_source_deposits(true, 0., 125.);
    for (double swe : {.2, .338415191 / 200.})
    {
        const auto small = two_source_deposits(true, swe, 0.);
        const auto both = two_source_deposits(true, swe, 125.);
        EXPECT_GT(std::accumulate(small.begin() + 64, small.end(), 0.), 195. * swe);
        for (size_t i = 0; i < both.size(); ++i)
            EXPECT_NEAR(both[i], small[i] + large[i], 1e-6) << "gid=" << i;
    }
}

TEST(SnowSlideEvent, SkewFanWithWaterAndAnOutletMatchesFullLandStencil)
{
    // Shear a 2-D chute across the column edges. Only its last four
    // columns feed the fan. The upslope part stays outside the compact
    // solve even after the front has reached the true outlet.
    constexpr int nx = 24, ny = 5;
    constexpr int source = 2 * ((nx - 4) * ny + 2) + 1;
    constexpr int water = 2 * ((nx - 2) * ny + 3);
    std::vector<int> xs;
    for (int i = 0; i <= nx; ++i)
        xs.push_back(20 * i);
    auto spec = graded_fan(xs, ny, 20);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        auto& row = vertex.second;
        const double x = row.front().second.get_value<double>();
        auto& y = std::next(row.begin())->second;
        const double cross = y.get_value<double>();
        y.put_value(cross + .2 * x);
        row.back().second.put_value(2000. - .75 * std::min(x, 440.) - .1 * std::max(x - 440., 0.) - .12 * cross);
    }
    pt::ptree cover, outlets, canopy;
    for (int gid = 0; gid < 2 * nx * ny; ++gid)
    {
        pt::ptree value;
        value.put_value(gid == water ? 1 : 0);
        cover.push_back({"", value});
        value.put_value(0);
        canopy.push_back({"", value});
        // Flag interior faces too. Neither water edges nor artificial
        // cuts in the regional stencil may become exterior outlets.
        value.put_value(1);
        outlets.push_back({"", value});
    }
    spec.add_child("parameters.landcover", cover);
    spec.add_child("parameters.CanopyHeight", canopy);
    spec.add_child("parameters.snowslide_outlet", outlets);
    auto fan = std::make_shared<FanMesh>();
    fan->from_json(spec);
    mesh domain = fan;
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("region_buffer_rings", 3);
    cfg.put("log_timing", true);
    snowslide_pde compact(cfg);
    compact.global_param = std::make_shared<global>();
    compact.global_param->parameters.put("landcover.1.is_water", true);
    std::set<std::string> variables{"swe", "snowdepthavg", "snowdepthavg_vert"};
    for (const auto& v : *compact.provides())
        variables.insert(v.name);
    fan->init_timeseries(variables);
    fan->distribute();
    compact.init(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
        const double swe = f->cell_global_id == source ? capacity + 25. : 0.;
        (*f)["swe"_s] = swe;
        (*f)["snowdepthavg"_s] = swe / 300.;
        (*f)["snowdepthavg_vert"_s] = swe / (300. * std::cos(f->slope()));
    }

    compact.run(domain);
    std::vector<std::array<double, 2>> expected;
    double deposited = 0., exported = 0.;
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        const double d = f->get_area() * (*f)["avalanche_deposit_swe"_s];
        const double w = 1000. * (*f)["avalanche_export_volume"_s];
        expected.push_back({d, w});
        EXPECT_GE(d, 0.);
        EXPECT_GE(w, 0.);
        if (f->cell_global_id == water)
            EXPECT_EQ(d + w, 0.);
        if (f->neighbor(0) != nullptr && f->neighbor(1) != nullptr && f->neighbor(2) != nullptr)
            EXPECT_EQ(w, 0.);
        deposited += d;
        exported += w;
    }
    const auto& comm = fan->_comm_world;
    deposited = boost::mpi::all_reduce(comm, deposited, std::plus<double>());
    exported = boost::mpi::all_reduce(comm, exported, std::plus<double>());
    EXPECT_GT(deposited, 0.);
    EXPECT_GT(exported, 0.);
    EXPECT_NEAR(deposited + exported, 5000., 1e-5);

    cfg.put("region_buffer_rings", 2 * nx * ny);
    snowslide_pde full(cfg);
    full.global_param = compact.global_param;
    full.init(domain);
    full.run(domain);
    for (size_t i = 0; i < fan->size_local_faces(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR(f->get_area() * (*f)["avalanche_deposit_swe"_s], expected[i][0], 1e-6);
        EXPECT_NEAR(1000. * (*f)["avalanche_export_volume"_s], expected[i][1], 1e-6);
    }
}

TEST(SnowSlideEvent, ExpandingSlidesMergeAndMatchOneConnectedSolve)
{
    // The initial three-ring buffers are disjoint. Both releases must
    // reach the same initially bare runout beyond x=1220 m. A buffer of
    // 128 covers the entire connected mesh before any integration.
    const auto expanded = two_source_deposits(false, 25., 10., 3);
    const auto reference = two_source_deposits(false, 25., 10., 128);
    EXPECT_GT(std::accumulate(expanded.begin() + 122, expanded.end(), 0.), 6800.);
    for (size_t i = 0; i < expanded.size(); ++i)
        EXPECT_NEAR(expanded[i], reference[i], 1e-6) << "gid=" << i;
}

TEST(SnowSlideEvent, CvodeDriesAnIsolatedReleaseAmongQuietFaces)
{
    // A small release moves down a steep chute and settles on a level fan.
    // The other faces dilute the global RMS norm. In the old solve a single
    // drying donor forced repeated retries even at BDF order one.
    auto spec = graded_fan({0, 20, 40, 60, 80, 100}, 12, 20);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        const double x = vertex.second.front().second.get_value<double>();
        vertex.second.back().second.put_value(1000. + 2. * std::max(0., 40. - x));
    }
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("cvode_rel_tol", .0001);
    cfg.put("event_tail_abs_tol", .00005);
    cfg.put("event_tail_rel_tol", 1e-4); // Keep the 0.0002 kg target for this 2 kg drying test.
    cfg.put("log_timing", true);
    compare_event_runs(spec, cfg,
                       [](mesh_elem f)
                       {
                           const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
                           if (f->cell_global_id == 1)
                               return capacity + .01;
                           return f->center().x() < 40. ? capacity : 0.;
                       },
                       false, .001, {{"cvode_max_order", "1"}});
}

TEST(SnowSlideEvent, CvodeDriesAcrossAPartitionWithoutAddingSnow)
{
    // Global face 23 feeds 22, which drains to 25 across the two-rank
    // partition. Once that halo arrives, the first sweep's outflow can
    // exceed the receiver's inventory even at BDF order one. A very small
    // release makes accepting the negative total as roundoff detectable
    // in the kg budget. Continue well past the usual tail threshold.
    std::vector<int> xs;
    for (int i = 0; i <= 24; ++i)
        xs.push_back(i * 60);
    auto spec = graded_fan(xs, 1, 60);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        const double x = vertex.second.front().second.get_value<double>();
        vertex.second.back().second.put_value(2500. - 1.5 * std::min(x, 1380.));
    }
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("cvode_rel_tol", .0001);
    cfg.put("event_tail_abs_tol", 1e-10);
    cfg.put("log_timing", true);
    compare_event_runs(spec, cfg,
                       [](mesh_elem f)
                       {
                           const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
                           if (f->cell_global_id == 23)
                               return capacity + .0001; // 0.18 kg on 1800 m²
                           return f->center().x() < 1380. ? capacity : 0.;
                       },
                       false, .0001, {{"cvode_max_order", "1"}});
}

TEST(SnowSlideEvent, CvodeSettlesAtTheBreakOntoASaturatedFan)
{
    // Twelve 3,200 m² faces. The steep first column feeds a gently
    // cross-sloping saturated fan. The old Jacobian missed changes in the
    // exit between Newton iterates and the event hit the 100,000-step cap.
    auto spec = graded_fan({0, 80, 160, 240}, 2, 80);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        auto coordinate = vertex.second.begin();
        const double x = (coordinate++)->second.get_value<double>();
        const double y = (coordinate++)->second.get_value<double>();
        coordinate->second.put_value(2200. - .8 * std::min(x, 80.) - .005 * (y - 80.));
    }
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("event_tail_abs_tol", .02); // 64 kg local limit on each 3,200 m² triangle
    // Exercise the exchange update with diagnostic counters disabled.
    compare_event_runs(spec, cfg,
                       [](mesh_elem f)
                       {
                           const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
                           return capacity + (f->cell_global_id == 1 ? 850. : 0.);
                       },
                       false, .1, {{"cvode_abs_tol", ".0005"}});
}

TEST(SnowSlideEvent, CvodeRejectsInvalidControls)
{
    const ConfigChanges invalid{{"cvode_abs_tol", "0"},
                                {"cvode_rel_tol", "-1"},
                                {"cvode_max_order", "0"},
                                {"cvode_max_order", "3"},
                                {"cvode_abs_tol", "1e-4x"},
                                {"cvode_rel_tol", ""},
                                {"cvode_rel_tol", "bad"},
                                {"cvode_max_order", "1.5"},
                                {"cvode_tail_mobile_abs_tol", "-1"},
                                {"cvode_tail_mobile_abs_tol", "0"},
                                {"cvode_tail_mobile_abs_tol", "bad"},
                                {"region_buffer_rings", "-1"},
                                {"region_buffer_rings", "0"},
                                {"region_buffer_rings", "2"},
                                {"region_buffer_rings", "3.5"},
                                {"region_buffer_rings", "bad"}};
    for (const auto& [key, value] : invalid)
    {
        SCOPED_TRACE(std::string(key) + "=" + value);
        config_file cfg;
        cfg.put(key, value);
        EXPECT_THROW({ snowslide_pde slide(cfg); }, module_error);
    }
}

TEST(SnowSlideEvent, CvodeSettlesSkewReversalAndProtectsShelteredExcess)
{
    config_file cfg;
    cfg.put("event_tail_abs_tol", .1);
    cfg.put("lateral_mobility_length_m", 300.);
    // The sign of the normal drop changes as mobile snow settles. The second
    // case overfills the receiver, whose original 1,100 mm must stay put.
    check_saturated_contour(cfg, 110., 1.61888267, .84, 12.);
    check_saturated_contour(cfg, 30., 1500., 1100.);
}

TEST(SnowSlideEvent, CvodeResolvesOscillatingExchangeOnASaturatedContour)
{
    // Approximate the WRMS weight of two active faces among 365,193 by
    // multiplying both tolerances by sqrt(365193 / 2). A loose Newton
    // test let the partition between mobile snow and deposits cycle for
    // 100,000 accepted steps. Check the deposit split and water budget.
    config_file cfg;
    cfg.put("event_step", 4096.);
    cfg.put("event_tail_abs_tol", .1);
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("event_tail_rel_tol", 1e-4);
    cfg.put("cvode_abs_tol", .427312);
    cfg.put("cvode_rel_tol", .0427312);
    check_saturated_contour(cfg, 66.809308282882, 9.55247776489705, .891567791231623);
}

TEST(SnowSlideEvent, CvodeClosesOpenAndClosedFanBudgets)
{
    // Compare both BDF orders at the same accuracy and mass target.
    config_file cfg;
    cfg.put("event_tail_abs_tol", .1);
    for (bool outlet : {false, true})
    {
        SCOPED_TRACE(outlet);
        auto spec = fan_spec();
        spec.get_child("parameters.snowslide_outlet").back().second.put_value(outlet ? 1. : 0.);
        compare_event_runs(spec, cfg,
                           [](mesh_elem f) { return f->cell_global_id == 0 || f->cell_global_id == 2 ? 200. : 0.; },
                           outlet, 2., {{"cvode_max_order", "1"}});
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
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("log_timing", true);
    cfg.put("event_tail_abs_tol", .01);
    cfg.put("event_tail_rel_tol", 1e-4);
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

TEST(SnowSlideEvent, DefaultEventMatchesExplicitCvodeSettings)
{
    // Every override should leave the exact same release, face deposits and outlet export.
    auto spec = fan_spec();
    spec.get_child("parameters.snowslide_outlet").back().second.put_value(1.);
    compare_event_runs(spec, {}, [](mesh_elem f)
                       { return f->cell_global_id == 0 || f->cell_global_id == 2 ? 500. : 0.; }, true, 0.,
                       {{"event_step", "8"},
                        {"cvode_abs_tol", "1e-4"},
                        {"cvode_rel_tol", "1e-4"},
                        {"cvode_max_order", "2"},
                        {"event_tail_abs_tol", "1"},
                        {"event_tail_rel_tol", "0.01"},
                        {"event_tail_max_step", "4096"}});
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

TEST(SnowSlideEvent, CvodeTolerancesPreserveTheFanDepositAndOutletBudget)
{
    auto spec = fan_spec();
    spec.get_child("parameters.snowslide_outlet").back().second.put_value(1.);
    compare_event_runs(spec, strict_event(),
                       [](mesh_elem f) { return f->cell_global_id == 0 || f->cell_global_id == 2 ? 500. : 0.; }, true,
                       .5, {{"cvode_abs_tol", "1e-4"}, {"cvode_rel_tol", "1e-4"}});
}

// Hold both the terrain and tolerances fixed. For each source pattern
// compare a single connected solve with the default four-ring regions.
// At four ranks the middle chute crosses a cut, and the other two are
// independent. Report times and deposition changes, never assert a speedup.
TEST(SnowSlideEvent, DISABLED_CvodeSparseRegions)
{
    constexpr int nx = 2048;
    constexpr int first = nx / 8, middle = nx / 2, last = nx * 5 / 8;
    std::vector<int> xs;
    for (int i = 0; i <= nx; ++i)
        xs.push_back(20 * i);
    auto spec = graded_fan(xs, 1, 20);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        const double x = vertex.second.front().second.get_value<double>();
        double z = 3300.;
        for (auto centre : {first, middle, last})
            z -= 1.5 * std::clamp(x - (centre - 10) * 20., 0., 400.);
        vertex.second.back().second.put_value(z);
    }
    config_file cfg;
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("log_timing", true);
    cfg.put("cvode_abs_tol", .001);
    cfg.put("cvode_rel_tol", .0001);
    cfg.put("cvode_tail_mobile_abs_tol", .05);
    cfg.put("region_buffer_rings", 2 * nx);
    for (const auto [chute, second] : {std::pair{first, 0.}, {first, 25.}, {middle, 0.}, {first, 150.}})
    {
        const auto snow = [=](mesh_elem f)
        {
            if (f->slope() <= .5)
                return 0.;
            const auto source = [](size_t centre) { return 2 * (centre - 5) + 1; };
            const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
            if (f->cell_global_id == source(chute))
                return capacity + 25.;
            if (second > 0. && f->cell_global_id == source(last))
                return capacity + second;
            return capacity - 1e-7;
        };
        compare_event_runs(spec, cfg, snow, false, .1, {{"region_buffer_rings", "4"}});
    }
}

// Opt-in timing case. A connected 672-face valley with a finite hillslope release and a
// transition from 40 m to 22 m columns exercises the many short steps seen in large bursts.
TEST(SnowSlideEvent, DISABLED_CvodeConnectedValley)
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
    }
    // Change only the absolute BDF tolerance. Keep the same 2:1 anisotropy
    // and final mass budget for every replay.
    config_file cfg;
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("log_timing", true);
    compare_event_runs(spec, cfg,
                       [](mesh_elem f)
                       {
                           const int ix = f->cell_global_id / (2 * ny), iy = (f->cell_global_id / 2) % ny;
                           const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
                           if (ix >= 2 && ix < 13 && iy >= 2 && iy < 10)
                               return capacity + (1250. + 180. * std::sin(ix + .2 * iy));
                           return .75 * capacity;
                       },
                       false, 10., {{"cvode_abs_tol", ".001"}, {"cvode_abs_tol", ".01"}});
}

// A nearly level, saturated toe can keep exchanging m and D long after
// the domain meets its 99% mass test. Let CVODE pick every interval. This
// exercises a naturally long tail without artificially capping its steps.
TEST(SnowSlideEvent, DISABLED_CvodeSpringTail)
{
    constexpr int nx = 17, ny = 3;
    std::vector<int> xs;
    for (int ix = 0; ix <= nx; ++ix)
        xs.push_back(40 * ix);
    auto spec = graded_fan(xs, ny, 40);
    for (auto& vertex : spec.get_child("mesh.vertex"))
    {
        auto coordinate = vertex.second.begin();
        const double x = (coordinate++)->second.get_value<double>();
        const double y = (coordinate++)->second.get_value<double>() - 40.;
        coordinate->second.put_value(1700. - .78 * std::min(x, 440.) - .001 * std::max(x - 440., 0.) + .0001 * (y * y));
    }
    config_file cfg;
    cfg.put("lateral_mobility_length_m", 300.);
    cfg.put("release_profile", "chm_vionnet_2021");
    cfg.put("cvode_abs_tol", .001);
    cfg.put("log_timing", true);
    compare_event_runs(spec, cfg,
                       [](mesh_elem f)
                       {
                           const int ix = f->cell_global_id / (2 * ny), iy = (f->cell_global_id / 2) % ny;
                           const double capacity = 300. * snowslide::chm_depth(f->slope(), 0., 3178.4, -1.998);
                           if (ix >= 2 && ix < 13)
                               return capacity + (1250. + 180. * std::sin(ix + .2 * iy));
                           return capacity;
                       },
                       false, 1., {{"cvode_tail_mobile_abs_tol", ".05"}});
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
    std::vector<double> initial_deposit(fan->size_local_faces());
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
        initial_deposit[i] = (*f)["avalanche_deposit_swe"_s];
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

    // Repeat the same snapshot with tighter integration tolerances,
    // leaving the event's stopping mass unchanged.
    config_file refined = config;
    refined.put("cvode_abs_tol", 1e-7);
    refined.put("cvode_rel_tol", 1e-7);
    snowslide_pde reference(refined);
    if (trace)
        reference.set_optional_found("crocus_pending_snow");
    reference.global_param = slide.global_param;
    reference.init(domain);
    reference.run(domain);
    for (size_t i = 0; i < saved.size(); ++i)
    {
        auto f = fan->face(i);
        EXPECT_NEAR((*f)["avalanche_deposit_swe"_s], initial_deposit[i], 2.0);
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
