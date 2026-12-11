//
// Canadian Hydrological Model - The Canadian Hydrological Model (CHM) is a novel
// modular unstructured mesh based approach for hydrological modelling
// Copyright (C) 2018 Christopher Marsh
//
// This file is part of Canadian Hydrological Model.
//
// Canadian Hydrological Model is free software: you can redistribute it and/or
// modify
// it under the terms of the GNU General Public License as published by
// the Free Software Foundation, either version 3 of the License, or
// (at your option) any later version.
//
// Canadian Hydrological Model is distributed in the hope that it will be useful,
// but WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with Canadian Hydrological Model.  If not, see
// <http://www.gnu.org/licenses/>.
//


#include "interpolation.hpp"
#include "forcing_stencil.hpp"
#include "rectilinear_grid.hpp"
#include "station.hpp"
#include <array>
#include "logger.hpp"
#include <vector>
#include <boost/tuple/tuple.hpp>

#include "gtest/gtest.h"
#include <stdlib.h>
#include <string>
#include <utility>


class InterpTest : public testing::Test
{

protected:

    virtual void SetUp()
    {
        // // logging::core::get()->set_logging_enabled(false);
    }

};

TEST_F(InterpTest,spline)
{
    thin_plate_spline s;
    std::vector<boost::tuple<double,double,double> > xy;

    xy.push_back( boost::make_tuple(69.,76.,20.820));
    xy.push_back( boost::make_tuple(59.,64.,10.910 ));
    xy.push_back( boost::make_tuple(75.,52.,10.380 ));
    xy.push_back( boost::make_tuple(86.,73.,14.600 ));
    xy.push_back( boost::make_tuple(88.,53.,10.560 ));

    auto query = boost::make_tuple(69.,67.,0.);

    double z0 =  s(xy,query);
    std::cout << z0 << std::endl;

    double result = fabs(s(xy,query) - 15.795);

    ASSERT_LT(result,1);


}

TEST_F(InterpTest,spline2)
{
    thin_plate_spline s;
    std::vector<boost::tuple<double,double,double> > xy;

    xy.push_back( boost::make_tuple(-1276639.4142831599,1408220.6433826166,22.241299818717572));
    xy.push_back( boost::make_tuple(-1276628.96002623, 1408213.5776356135, 22.423794697169313));
    xy.push_back( boost::make_tuple(-1276628.8896492834,1408225.6645281466,22.301020204404736));

    auto query = boost::make_tuple(-1276633.6294519969,1408220.6575855566,2306.0533040364585);

    double result = s(xy,query);

    ASSERT_DOUBLE_EQ(result,22.30217013945628);


}

TEST_F(InterpTest,spline_forcedsize)
{
    thin_plate_spline s(5);
    std::vector<boost::tuple<double,double,double> > xy;

    xy.push_back( boost::make_tuple(69.,76.,20.820));
    xy.push_back( boost::make_tuple(59.,64.,10.910 ));
    xy.push_back( boost::make_tuple(75.,52.,10.380 ));
    xy.push_back( boost::make_tuple(86.,73.,14.600 ));
    xy.push_back( boost::make_tuple(88.,53.,10.560 ));

    auto query = boost::make_tuple(69.,67.,0.);

    std::cout << s(xy,query) << std::endl;
    double result = fabs(s(xy,query) - 15.795);

    ASSERT_LT(result,1);

}

TEST_F(InterpTest,interpolation_class)
{
    interpolation s(interp_alg::tpspline);
    std::vector<boost::tuple<double,double,double> > xy;

    xy.push_back( boost::make_tuple(69.,76.,20.820));
    xy.push_back( boost::make_tuple(59.,64.,10.910 ));
    xy.push_back( boost::make_tuple(75.,52.,10.380 ));
    xy.push_back( boost::make_tuple(86.,73.,14.600 ));
    xy.push_back( boost::make_tuple(88.,53.,10.560 ));

    auto query = boost::make_tuple(69.,67.,0.);

    std::cout << s(xy,query) << std::endl;
    double result = fabs(s(xy,query) - 15.795);

    ASSERT_LT(result,1);

}
TEST_F(InterpTest,interpolation_class_static_size)
{
    interpolation s(interp_alg::tpspline,5);
    std::vector<boost::tuple<double,double,double> > xy;

    xy.push_back( boost::make_tuple(69.,76.,20.820));
    xy.push_back( boost::make_tuple(59.,64.,10.910 ));
    xy.push_back( boost::make_tuple(75.,52.,10.380 ));
    xy.push_back( boost::make_tuple(86.,73.,14.600 ));
    xy.push_back( boost::make_tuple(88.,53.,10.560 ));

    auto query = boost::make_tuple(69.,67.,0.);

    std::cout << s(xy,query) << std::endl;
    double result = fabs(s(xy,query) - 15.795);

    ASSERT_LT(result,1);

}

TEST_F(InterpTest,interpolation_class_static_size2)
{
    interpolation s(interp_alg::tpspline,3);
    std::vector<boost::tuple<double,double,double> > xy;

    xy.push_back( boost::make_tuple(-1276639.4142831599,1408220.6433826166,22.241299818717572));
    xy.push_back( boost::make_tuple(-1276628.96002623, 1408213.5776356135, 22.423794697169313));
    xy.push_back( boost::make_tuple(-1276628.8896492834,1408225.6645281466,22.301020204404736));

    auto query = boost::make_tuple(-1276633.6294519969,1408220.6575855566,2306.0533040364585);

    double z0 =  s(xy,query);
    std::cout << z0 << std::endl;

    double result = s(xy,query);

    ASSERT_DOUBLE_EQ(result,22.30217013945628);


}

TEST_F(InterpTest, spline_falls_back_for_off_axis_query)
{
    // A unit pulse at the centre of five evenly spaced stations on the x-axis.
    // The off-axis spline amplifies the pulse although the matrix has full rank.
    std::vector<boost::tuple<double, double, double>> points = {
        {-100., 0., 0.}, {-50., 0., 0.}, {0., 0., 1.}, {50., 0., 0.}, {100., 0., 0.},
    };
    // query lies well off the station row. idw supplies the expected value if spline rejects that geometry.
    auto query = boost::make_tuple(0., 500., 0.);
    thin_plate_spline spline(points.size());
    inv_dist idw;
    EXPECT_DOUBLE_EQ(spline(points, query), idw(points, query));

    // Each field at the same locations should take the same geometric fallback.
    points.front().get<2>() = 10.;
    points[2].get<2>() = 0.;
    EXPECT_DOUBLE_EQ(spline(points, query), idw(points, query));
}

TEST_F(InterpTest, spline_handles_coincident_stations_after_stencil_change)
{
    // Start with three distinct points and an interior query. Reuse spline after two sites coincide so that
    // idw is the reference for the singular fit. Moving query onto the third site should recover its observation.
    std::vector<boost::tuple<double, double, double>> points = {{0, 0, 1}, {50, 0, 2}, {0, 50, 3}};
    auto query = boost::make_tuple(20., 20., 0.);
    thin_plate_spline spline(points.size());
    inv_dist idw;
    spline(points, query);
    points[1] = points[0];
    EXPECT_DOUBLE_EQ(spline(points, query), idw(points, query));
    query = points.back();
    EXPECT_DOUBLE_EQ(spline(points, query), 3.);
}

namespace
{
/// Create a zero-elevation station at (x, y) with precipitation and temperature both initialized to value.
std::shared_ptr<station> gauge(double x, double y, double value = 0.)
{
    auto s = std::make_shared<station>("test", x, y, 0., std::set<std::string>{"p", "t"});
    (*s)["p"_s] = (*s)["t"_s] = value;
    return s;
}
} // namespace

TEST_F(InterpTest, spline_retries_enclosing_grid_before_idw)
{
    // row is the dry primary set. corners shares its two lower stations with row. top is the wet upper corner
    // whose temperature and precipitation can be masked independently.
    station_list row = {gauge(-100, 0), gauge(-50, 0), gauge(0, 0), gauge(50, 0), gauge(100, 0)};
    auto top = gauge(0, 1000, 10.);
    auto corners = std::make_shared<station_list>(station_list{row[2], row[3], top, gauge(50, 1000, 10.)});
    // stencil chooses candidates at query, a face centre between the two rows.
    forcing_stencil stencil;
    auto query = boost::make_tuple(12., 380., 0.);
    stencil.reset(row, corners, query.get<0>(), query.get<1>());
    // As in a forcing module, interpolate builds (x, y, precipitation) points from its selected stations.
    auto interpolate = [&](const station_list& stations)
    {
        std::vector<thin_plate_spline::sample> points;
        for (const auto& s : stations)
            points.emplace_back(s->x(), s->y(), (*s)["p"_s]);
        return thin_plate_spline{}(points, query);
    };

    // rescued is the actual list returned to the module while both rows have precipitation.
    const auto& rescued = stencil.select(12., 380., {"p"_s});
    ASSERT_EQ(rescued, *corners);
    // The original row is dry. Only the enclosing spline can pick up the wet upper row.
    EXPECT_GT(interpolate(rescued), 0.);

    (*top)["t"_s] = -9999.;
    EXPECT_EQ(stencil.select(12., 380., {"p"_s}), *corners);
    EXPECT_EQ(stencil.select(12., 380., {"p"_s, "t"_s}), row);
    (*top)["p"_s] = std::numeric_limits<double>::quiet_NaN();
    // fallback is the original dry row once the enclosing cell loses a precipitation value.
    const auto& fallback = stencil.select(12., 380., {"p"_s});
    ASSERT_EQ(fallback, row);
    EXPECT_DOUBLE_EQ(interpolate(fallback), 0.);
    (*top)["p"_s] = 10.;
    EXPECT_EQ(stencil.select(12., 380., {"p"_s}), *corners);

    // Loading a new file may remove a corner, or yield four sites with singular geometry.
    stencil.reset(row, nullptr, 12., 380.);
    EXPECT_EQ(stencil.select(12., 380., {"p"_s}), row);
    (*corners)[3] = top;
    stencil.reset(row, corners, 12., 380.);
    EXPECT_EQ(stencil.select(12., 380., {"p"_s}), row);
}

TEST_F(InterpTest, spline_keeps_stable_primary_and_rechecks_missing_stations)
{
    // upper_left is the only primary station off the lower row. corners has its own upper pair, so removing
    // precipitation at upper_left leaves a complete enclosing cell and a collinear primary subset.
    auto upper_left = gauge(-50, 200);
    station_list primary = {gauge(-50, 0), gauge(0, 0), gauge(50, 0), upper_left};
    auto corners = std::make_shared<station_list>(station_list{primary[1], primary[2], gauge(0, 200), gauge(50, 200)});
    // Reuse one face stencil across the missing and restored timesteps to exercise the full-primary stability cache.
    forcing_stencil stencil;
    stencil.reset(primary, corners, 12., 160.);
    EXPECT_EQ(stencil.select(12., 160., {"p"_s}), primary);
    (*upper_left)["p"_s] = -9999.;
    EXPECT_EQ(stencil.select(12., 160., {"p"_s}), *corners);
    EXPECT_EQ(stencil.select(12., 160., {"t"_s}), primary);
    (*upper_left)["p"_s] = 0.;
    EXPECT_EQ(stencil.select(12., 160., {"p"_s}), primary);
}

TEST_F(InterpTest, rectilinear_axes_bracket_faces_in_both_directions)
{
    // up and down store identical nonuniform coordinates in opposite file orders. ascending and descending
    // report interval indices into their respective arrays, including at an exact node or endpoint.
    const std::array<double, 4> up = {-3., 0., 2., 8.}, down = {8., 2., 0., -3.};
    const rectilinear_axis ascending(up), descending(down);
    EXPECT_EQ(ascending.interval(-3.), 0u);
    EXPECT_EQ(ascending.interval(0.), 0u);
    EXPECT_EQ(ascending.interval(1.), 1u);
    EXPECT_EQ(ascending.interval(8.), 2u);
    EXPECT_EQ(descending.interval(8.), 0u);
    EXPECT_EQ(descending.interval(1.), 1u);
    EXPECT_EQ(descending.interval(-3.), 2u);
    EXPECT_FALSE(descending.interval(-4.));
    EXPECT_FALSE(ascending.interval(9.));
    EXPECT_FALSE(ascending.interval(std::numeric_limits<double>::quiet_NaN()));
    // duplicate repeats a node and folded reverses direction. Each violates strict monotonicity.
    const std::array<double, 3> duplicate = {1., 1., 4.}, folded = {1., 0., 4.};
    EXPECT_FALSE(rectilinear_axis(duplicate).interval(2.));
    EXPECT_FALSE(rectilinear_axis(folded).interval(2.));
    EXPECT_FALSE(rectilinear_axis(std::span(up).first(1)).interval(-3.));
}
