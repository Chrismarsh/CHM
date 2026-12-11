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

#pragma once
#include <gsl/gsl_sf_bessel.h>
#include <gsl/gsl_sf_expint.h>

#include <Eigen/LU>
#include <Eigen/Dense>
#include <armadillo>

#include <boost/throw_exception.hpp>
#include <exception.hpp>
#include <iostream>
#include "interp_base.hpp"
#include "logger.hpp"
#include <optional>

/**
* \class thin_plate_spline
*
* Thin plate spline with tensions interpolation
*/
class thin_plate_spline : public interp_base
{
public:
    thin_plate_spline();
    ~thin_plate_spline();

    /**
     * Preallocate the spline system for sz observations and one constraint.
     */
    thin_plate_spline(size_t sz,std::map<std::string,std::string> config = std::map<std::string,std::string>());

    /**
    * \param sample_points Horizontal coordinates and observed values selected by the caller.
    * \param query_point Target in the same horizontal coordinate system as the samples.
    * \return The spline estimate when stable, otherwise the inverse-distance-squared estimate on these samples.
    */
    double operator()(std::vector< boost::tuple<double,double,double> >& sample_points, boost::tuple<double,double,double>& query_point);

    /// A sample is (x, y, observed value). A query uses the same tuple type and only its x and y coordinates.
    using sample = boost::tuple<double, double, double>;
    /// Evaluate one spline candidate. The caller can try a different set of samples when this returns std::nullopt.
    /// @param points Observations in station order. Zero-valued observations suffice to test a candidate's geometry.
    /// @param query Target location in the coordinate system of the observations.
    /// @return The observation at a coincident site. Otherwise return the weighted estimate, or std::nullopt for
    /// an empty set, a singular system, non-finite station weights or an excessive sum of absolute weights.
    std::optional<double> try_interpolate(const std::vector<sample>& points, const sample& query);

    /// Reuse the LU factorization between evaluations when station positions and ordering stay fixed.
    bool reuse_LU;
private:
    typedef Eigen::Matrix<double,Eigen::Dynamic,1> VectorXd;
    typedef Eigen::Matrix<double,Eigen::Dynamic, Eigen::Dynamic> MatrixXXd;

    /// Augmented spline matrix. Station rows evaluate the constant and radial basis functions.
    /// The final row constrains the radial basis coefficients to sum to zero.
    MatrixXXd A ;
    /// Right-hand side for the transposed solve. b[0] is 1 and b[i+1] is station i's basis at the query.
    VectorXd b;
    /// Solution of the transposed system. The first N entries weight the observations. The last is the multiplier
    /// for the spline constraint.
    VectorXd x;

    /// Full-pivot factorization of A used for the rank check and transposed solve.
    Eigen::FullPivLU< Eigen::Matrix<double,Eigen::Dynamic, Eigen::Dynamic> > lu;
    double pi;
    double gamma; //euler constant
    /// Spline tension parameter scaling horizontal distances in the radial basis.
    double weight;
    /// True when the next evaluation must build and factor A for its sample geometry.
    bool uninit_lu_decomp;
    /// Allocated system dimension, N observations plus one constraint, or zero before allocation.
    size_t size;
};
