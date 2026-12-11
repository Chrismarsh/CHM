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

#include "TPSpline.hpp"
#include "inv_dist.hpp"
#include <mutex>

//#define FUNC_DEBUG
#include <func/func.hpp>
#include "TPSBasis.hpp"
#include <boost/predef.h>

// Build FunC lookup table for -(log(x)+gamma+gsl_sf_expint_E1(x))
// When built with those stepsizes, each LUT will have errors of at most 2*10^{-8}. We could have FunC rederive both
// values with generate_by_tol but computing them ahead of time saves lots of time. For the uniform LUT, each
// subinterval is of that length. For the nonuniform LUT it’s less intuitive, but it’s still guaranteed to use
// ceil((32-0)/0.149626) = 214 subintervals

// There is a compiler bug in gcc that interfers with boost 1.85.0 math and -frounding-math (needed for cgal) that
//  Use the uniform spaced LUT to avoid the proplematic call
// The compiler bug is fixed in gcc 12.4/13.3/14.0
// see https://github.com/boostorg/math/issues/1133 and https://gcc.gnu.org/bugzilla/show_bug.cgi?id=109359
#if BOOST_COMP_GNUC && BOOST_COMP_GNUC < BOOST_VERSION_NUMBER(13,3,0)
static func::UniformExactInterpTable<3,double> TPSBasis_LUT({TPSBasis<double>}, {0, 32,  0.107807});
#else
static func::NonUniformExactInterpTable<3,double> TPSBasis_LUT({FUNC_SET_F(TPSBasis,double)}, {0, 32, 0.149626});
#endif

//static func::DirectEvaluation<double> TPSBasis_LUT({OLD_TPSBasis<double>}, 1e-8, 6500);


/* Each MPI process will print that text from the destructor after it finishes */
//static struct Counter{
//  double total = 0.0;
//  ~Counter(){ std::cerr << "Spent " << total << " seconds in spline::operator()" << std::endl; }
//} counter;


double thin_plate_spline::operator()(std::vector< boost::tuple<double,double,double> >& sample_points, boost::tuple<double,double,double>& query_point)
{
    // value holds an accepted estimate, including a valid zero for a dry precipitation field.
    if (const auto value = try_interpolate(sample_points, query_point))
        return *value;

    // fallback is the IDW estimate from the samples supplied by this caller, in observation units.
    const double fallback = inv_dist{}(sample_points, query_point);
    // One warning flag per process (MPI rank), shared by every face, field, timestep and OpenMP thread.
    static std::once_flag warned;
    std::call_once(warned,
                   [&]
                   {
                       SPDLOG_WARN(
                           "Spline fell back to IDW at ({}, {}) with {} sample points because the spline weights were "
                           "unstable. Further IDW fallback warnings on this rank are suppressed.",
                           query_point.get<0>(), query_point.get<1>(), sample_points.size());
                   });
    return fallback;
}

std::optional<double> thin_plate_spline::try_interpolate(const std::vector<sample>& sample_points,
                                                         const sample& query_point)
{
    if (sample_points.empty())
        return std::nullopt;

    // At a station the interpolant is its observation, even if the remaining sites
    // do not constrain a 2-D surface.
    for (const auto& point : sample_points)
    {
        if (point.get<0>() == query_point.get<0>() && point.get<1>() == query_point.get<1>())
            return point.get<2>();
    }
    //see if we can reuse our vectors
    if(sample_points.size() + 1 != size)
    {
        size = sample_points.size();
        size++; // need to make room for the physics
        A = MatrixXXd::Zero(size,size);
        b = VectorXd::Zero(size);
        x = VectorXd::Zero(size);
        uninit_lu_decomp = true;
    }

    if(uninit_lu_decomp)
    {
        //build the LU decomp
        for (unsigned int i = 0; i < size - 1; i++)
        {
            double sxi = sample_points.at(i).get<0>(); //x
            double syi = sample_points.at(i).get<1>(); //y

            for (unsigned int j = i; j < size - 1; j++)
            {
                double sxj = sample_points.at(j).get<0>(); //x
                double syj = sample_points.at(j).get<1>(); //y

                double xdiff = (sxi - sxj);
                double ydiff = (syi - syj);

                // The kernel is zero at zero separation. Explicitly overwrite that
                // entry when the current station list contains coincident sites.
                double Rd = 0.;
                if (xdiff != 0. || ydiff != 0.)
                {
                    double dij = sqrt(xdiff * xdiff + ydiff * ydiff); //distance between this set of observation points

                    //none of the books and papers, despite citing Helena Mitášová, Lubos Mitáš seem to agree on the exact formula
                    //so I am following http://link.springer.com/article/10.1007/BF00893171#page-1
                    // eqn 10

                    dij = (dij * weight / 2.0) * (dij * weight / 2.0);

                    //Chang 4th edition 2008 uses bessel_k0
                    //gsl_sf_bessel_K0
                    // and has a -0.5 weight out fron
//                     Rd = -0.5/(pi*weight*weight)*( log(dij*weight/2.0) + c + gsl_sf_bessel_K0(dij*weight));

                    //And Hengl and Evans in geomorphometry p.52 do not, but have some undefined omega_0/omega_1 weights
                    //it is all rather confusing. But this follows Mitášová exactly, and produces essentially the same answer
                    //as the worked example in box 16.2 in Chang
                    //Rd = -(log(dij) + gamma + gsl_sf_expint_E1(dij));

                    if (dij < 32.0) Rd = TPSBasis_LUT(dij);
                    else Rd = -(log(dij) + gamma);
                }

                A(i, j + 1) = Rd;
                A(j, i + 1) = Rd;

            }
        }


        //set physics and build b values
        for (unsigned int i = 0; i < size; i++)
        {
            A(i, 0) = 1;
            A(size - 1, i) = 1;
        }
        A(size - 1, 0) = 0;
        lu.compute(A);
    }


    //this will skip the above computation of the lu decomp next time this is called
    if(reuse_LU)
        uninit_lu_decomp = false;

    if (!lu.isInvertible())
        return std::nullopt;

    // A * c fits the station observations with a final zero for the constraint. At the query the estimate is
    // b^T * c. Solving A^T * x = b gives one weight per observation directly in x, in sample order.
    b(0) = 1.0;
    for (size_t i = 0; i < sample_points.size(); ++i)
    {
        // dx and dy are the horizontal offsets from the query to station i in mesh coordinate units.
        const double dx = sample_points[i].get<0>() - query_point.get<0>();
        const double dy = sample_points[i].get<1>() - query_point.get<1>();
        // r scales that separation by half the spline tension. Its square, dij, is the radial basis argument.
        const double r = std::sqrt(dx * dx + dy * dy) * weight / 2.0;
        const double dij = r * r;
        b(i + 1) = dij < 32.0 ? TPSBasis_LUT(dij) : -(std::log(dij) + gamma);
    }
    x = lu.transpose().solve(b);

    // If each observation has error at most e, the error in the estimate is bounded by e * sum(abs(weights)).
    // The dimensionless cutoff of 4 accepts up to fourfold amplification. Nearly collinear sites can exceed it
    // even when the matrix has full rank, because large positive and negative weights cancel.
    constexpr double max_weight_sum = 4.0;
    // Only the first N entries multiply observations. The final entry multiplies the zero constraint.
    const auto weights = x.head(sample_points.size());
    if (!weights.allFinite() || weights.cwiseAbs().sum() > max_weight_sum)
        return std::nullopt;

    // Accumulate the interpolated value in the same units as the observations.
    double value = 0.0;
    for (size_t i = 0; i < sample_points.size(); ++i)
        value += weights(i) * sample_points[i].get<2>();
    return value;
}

thin_plate_spline::thin_plate_spline(size_t sz, std::map<std::string,std::string> config )
: thin_plate_spline()
{
    size = sz;
    size++; // need to make room for the physics

    A = MatrixXXd::Zero(size,size);
    b = VectorXd::Zero(size);
    x = VectorXd::Zero(size);

    auto itr = config.find("reuse_LU");
    if(itr != config.end())
    {
        if(config["reuse_LU"] == "true")
            reuse_LU = true;
    }
    reuse_LU = false;
}

thin_plate_spline::thin_plate_spline()
{
    pi       = 3.14159;
    gamma    = 0.5772156649015328606; //euler constant
    weight   = 0.01;
    size     = 0;

    reuse_LU = false;
    uninit_lu_decomp = true;
}

thin_plate_spline::~thin_plate_spline(){}
