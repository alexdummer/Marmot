/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck,
 * 2020 - today
 *
 * festigkeitslehre@uibk.ac.at
 *
 * This file is part of the MAteRialMOdellingToolbox (marmot).
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * The full text of the license can be found in the file LICENSE.md at
 * the top level directory of marmot.
 * ---------------------------------------------------------------------
 */
#include "StrainGradientBenchmarkHost.h"
#include "StrainGradientLocalizationProblems.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

/* Mesh objectivity of softening plasticity in a strain gradient continuum: localization problems with the model
 * StrainGradientVonMises and its finite strain counterpart StrainGradientFiniteStrainVonMises, solved with the RKPM
 * (StrainGradientParticle) and with the MPM on B-spline grids of order 2 and 3 (StrainGradientBSplineCell with
 * StrainGradientMaterialPoint); see StrainGradientBenchmarkHost.h for the host and StrainGradientLocalizationProblems.h
 * for the problems and their loading.
 *
 * With softening, the strain localizes. In the classical continuum (internal length l = 0) the width of the
 * localization zone is set by the discretization, and with it the load-displacement curve and the dissipated energy.
 * In the strain gradient continuum the width is set by the internal length: the solutions converge with mesh
 * refinement.
 *
 * Without arguments, the tests run: on coarse discretizations, they compare the shear layer of the strain gradient
 * continuum with its analytical solution, show the dependence of the classical continuum on the cell size, and let a
 * shear band form in the tension test. With a directory as the argument, the study on finer discretizations is run
 * and the result of each run is written to a JSON file in the directory; a second argument selects one run of the
 * study by its name.
 */

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::Testing::StrainGradientHost;
using namespace Marmot::Testing::StrainGradientLocalization;

namespace {

  // ---------------------------------------------------------------------------------------------------------------
  // The material: linear softening of the yield stress. In terms of the shear stress tau and the engineering plastic
  // shear strain gammaP of simple shear, the yield stress is
  //
  //   tau_y = tauY + hS gammaP,     tauY = fy / sqrt( 3 ),   hS = HLin / 3 < 0,
  //
  // and the tangent modulus in plastic loading Gt = G hS / ( G + hS ) < 0.
  // ---------------------------------------------------------------------------------------------------------------

  const double hS = -0.1 * G;
  const double Gt = G * hS / ( G + hS );

  // the plastic work per unit volume up to the equivalent plastic strain, with the softening modulus h of the shear
  // stress
  double plasticWork( double fy0, double kappa, double h = hS )
  {
    const double kappaU = fy0 / ( -3 * h ); // the yield stress is exhausted
    return kappa < kappaU ? fy0 * kappa + 1.5 * h * kappa * kappa : 0.5 * fy0 * kappaU;
  }

  // the models, with the same material properties E, nu, yieldStress, HLin, deltaYieldStress, delta, l, rho
  const std::string smallStrains  = "STRAINGRADIENTVONMISES";
  const std::string finiteStrains = "STRAINGRADIENTFINITESTRAINVONMISES";

  std::string modelName( const std::string& model )
  {
    return model == finiteStrains ? "finite strains" : "small strains";
  }

  // The softening material of the model. With the strain scale s, the moduli E / s and the softening modulus hS / s
  // give the same stresses at s times the strains: the solutions at small strains do not depend on s (up to the
  // scaling of the strains and displacements), those at finite strains do.
  SofteningMaterialFactory softeningPlasticity( double length, const std::string& model = smallStrains, double s = 1 )
  {
    return [length, model, s]( const YieldStressFactor& yieldStressFactor ) {
      const double      h = hS / s;
      SofteningMaterial softening;
      softening.material          = withImperfection( { model,
                                                        { E / s, nu, std::sqrt( 3. ) * tauY, 3 * h, 0., 0., length, 1.0 } },
                                             yieldStressFactor );
      softening.length            = length;
      softening.yieldStrainFactor = s;

      const auto initialYieldStress = [material = softening.material]( const Discretization& d, int point ) {
        return material.at( d.pointCoordinates( point ) )[yieldStressProperty];
      };
      softening.dissipation = [initialYieldStress, h]( const Discretization& d, int point ) {
        return plasticWork( initialYieldStress( d, point ), d.pointValue( point, "kappa", 0 ), h );
      };
      softening.remainingStrength = [initialYieldStress, h]( const Discretization& d, int point ) {
        return std::max( 1 + 3 * h * d.pointValue( point, "kappa", 0 ) / initialYieldStress( d, point ), 0. );
      };
      return softening;
    };
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The shear layer of the height H: with the shear strain gamma = u_x' and the shear stress tau( gamma ) of the
  // classical model, equilibrium is
  //
  //   tau( gamma ) - l^2 G gamma'' = tauBar,
  //
  // with the shear force tauBar per unit area. Below the yield stress the layer is homogeneous. Beyond, the solution
  // with a localization zone at y = y0, and elastic unloading elsewhere, is with r = sqrt( | Gt | / G ) and
  // A = ( tauY - tauBar ) / | Gt |
  //
  //   gamma = gammaY + A ( 1 + sqrt( 1 + r^2 ) cos( r ( y - y0 ) / l ) )         for | y - y0 | <= w / 2,
  //   gamma = gammaY - A r^2 ( 1 - exp( -( | y - y0 | - w / 2 ) / l ) )         elsewhere,
  //
  // with the width of the zone
  //
  //   w = 2 l ( pi - arctan( r ) ) / r,
  //
  // which does not change in the course of the loading; and the load-displacement curve descends linearly,
  //
  //   Delta = H tauBar / G + ( tauY - tauBar ) ( w + 2 l ) ( 1 / | Gt | + 1 / G ).
  //
  // (The solution holds while the zone is far from the ends, and until the yield stress is exhausted in its center, at
  // tauBar = tauY sqrt( 1 + r^2 ) / ( 1 + sqrt( 1 + r^2 ) ).)
  // ---------------------------------------------------------------------------------------------------------------

  namespace ShearLayerSolution {

    using ShearLayer::H;

    const double r = std::sqrt( -Gt / G );

    double zoneWidth( double length )
    {
      return 2 * length * ( std::numbers::pi - std::atan( r ) ) / r;
    }

    double displacement( double length, double tauBar )
    {
      return H * tauBar / G + ( tauY - tauBar ) * ( zoneWidth( length ) + 2 * length ) * ( 1 / -Gt + 1 / G );
    }

    // the width of a zone with a uniform equivalent plastic strain: ( int kappa dy )^2 / int kappa^2 dy
    double participatingWidth( double length )
    {
      const double w = zoneWidth( length );
      return std::pow( w + 2 * length, 2 ) / ( w * ( 1 + 0.5 * ( 1 + r * r ) ) + 3 * length );
    }

    // the equivalent plastic strain at the distance s from the middle of the zone, for the shear force tauBar:
    // kappa = gammaP / sqrt( 3 ) with the plastic shear strain gammaP = G ( gamma - gammaY ) / ( G + hS )
    double kappa( double length, double tauBar, double s )
    {
      if ( std::abs( s ) > 0.5 * zoneWidth( length ) )
        return 0.;
      const double A = ( tauY - tauBar ) / -Gt;
      return G / ( G + hS ) * A * ( 1 + std::sqrt( 1 + r * r ) * std::cos( r * s / length ) ) / std::sqrt( 3. );
    }

    // the plastic work per unit area for the shear force tauBar
    double dissipation( double length, double tauBar )
    {
      const double    w     = zoneWidth( length );
      const GaussRule gauss = gaussLegendre( 20 );
      double          D     = 0;
      for ( size_t i = 0; i < gauss.points.size(); i++ )
        D += plasticWork( std::sqrt( 3. ) * tauY, kappa( length, tauBar, ( gauss.points[i] - 0.5 ) * w ) ) *
             gauss.weights[i] * w;
      return D;
    }

  } // namespace ShearLayerSolution

  // ---------------------------------------------------------------------------------------------------------------
  // The study: one JSON file for each run (see write() for the content)
  // ---------------------------------------------------------------------------------------------------------------

  // A run that loses the path is written up to there.
  void solveAndWrite( const std::function< Result() >& solve, const std::string& problem, const std::string& fileName )
  {
    try {
      write( solve(), problem, fileName );
    }
    catch ( const PathLost& e ) {
      std::cout << e.what() << "\n";
      write( e.result, problem, fileName );
    }
  }

  // The study: the refinement of both models at the strain level of the problems (the names of the runs of the small
  // strain model have no prefix, those of the finite strain model the prefix "finite_"), and, on one discretization
  // each, both models at larger strain levels: the strain scale s (prefix "scale_s_small_" and "scale_s_finite_").
  std::vector< Job > study( const std::string& directory )
  {
    std::vector< Job > jobs;
    const auto         add =
      [&]( const std::string& name, const std::function< Result() >& solve, const std::string& problem ) {
        jobs.push_back( { name, [=] { solveAndWrite( solve, problem, directory + "/" + name + ".json" ); } } );
      };
    for ( const auto& model : { smallStrains, finiteStrains } ) {
      const std::string prefix = model == finiteStrains ? "finite_" : "";
      for ( size_t i = 0; i < discretizations.size(); i++ ) {
        const auto& factory = discretizations[i];
        for ( double length : { 0.02, 0. } )
          for ( int n : { 10, 20, 40, 80, 160 } )
            add(
              Marmot::Utilities::MakeString() << prefix << "shear_" << i << "_" << n << "_" << length,
              [=] { return ShearLayer::solve( factory, softeningPlasticity( length, model ), n ); },
              "shear" );
        for ( double length : { 0.015, 0. } )
          for ( int n : { 8, 16, 24, 32 } )
            add(
              Marmot::Utilities::MakeString() << prefix << "tension_" << i << "_" << n << "_" << length,
              [=] { return TensionTest::solve( factory, softeningPlasticity( length, model ), n ); },
              "tension" );
      }
    }
    for ( double s : { 4., 16., 64. } )
      for ( const auto& model : { smallStrains, finiteStrains } ) {
        const std::string prefix = Marmot::Utilities::MakeString()
                                   << "scale_" << s << "_" << ( model == finiteStrains ? "finite_" : "small_" );
        for ( size_t i = 0; i < discretizations.size(); i++ ) {
          const auto& factory = discretizations[i];
          for ( int n : { 20, 40, 80 } )
            add(
              Marmot::Utilities::MakeString() << prefix << "shear_" << i << "_" << n << "_" << 0.02,
              [=] { return ShearLayer::solve( factory, softeningPlasticity( 0.02, model, s ), n ); },
              "shear" );
          for ( int n : { 8, 16 } )
            add(
              Marmot::Utilities::MakeString() << prefix << "tension_" << i << "_" << n << "_" << 0.015,
              [=] { return TensionTest::solve( factory, softeningPlasticity( 0.015, model, s ), n ); },
              "tension" );
        }
      }
    return jobs;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The tests: on coarse discretizations, with larger steps than the study and up to a load not far beyond the peak
  // ---------------------------------------------------------------------------------------------------------------

  const double stepSizeOfShearLayer  = 8.;
  const double stepSizeOfTensionTest = 4.;

  // Shear layer of the strain gradient continuum: the solutions agree with the analytical one, up to the effect of the
  // imperfection and of the discretization.
  void testShearLayer( const std::vector< int >& cells, const std::string& model )
  {
    using namespace ShearLayer;
    using namespace ShearLayerSolution;
    const double length    = 0.03 * H;
    const double tauBar    = 0.75 * tauY; // the state beyond the peak that is compared
    const double softening = H / G - ( zoneWidth( length ) + 2 * length ) * ( 1 / -Gt + 1 / G );

    std::cout << "\nShear layer with softening, " << modelName( model ) << ", l / H = " << std::defaultfloat
              << std::setprecision( 6 ) << length / H << ": the localization zone, and the state at the shear force "
              << tauBar << " tauY beyond the peak\n"
              << "                                cells      peak   width of the zone   displacement   d displ. / "
              << "d force   dissipation   error of kappa\n"
              << "                                                  plastic   partic.\n"
              << std::left << std::setw( 47 ) << "analytical" << std::right << std::fixed << std::setprecision( 5 )
              << std::setw( 10 ) << zoneWidth( length ) << std::setw( 10 ) << participatingWidth( length )
              << std::setw( 15 ) << displacement( length, tauBar ) << std::setw( 15 ) << softening << std::scientific
              << std::setprecision( 4 ) << std::setw( 18 ) << dissipation( length, tauBar ) << "\n";

    Checks checks;
    for ( const auto& factory : discretizations )
      for ( int n : cells ) {
        const Result      result = solve( factory,
                                     softeningPlasticity( length, model ),
                                     n,
                                     0.7 * tauY,
                                     stepSizeOfShearLayer );
        const LoadStep    state  = beyondPeakAtLoad( result.curve, tauBar );
        const std::string label = Marmot::Utilities::MakeString() << result.discretization << ", " << modelName( model )
                                                                  << ", shear layer of " << n << " cells";

        const double slope = ( state.displacement - beyondPeakAtLoad( result.curve, 0.95 * tauY ).displacement ) /
                             ( tauBar - 0.95 * tauY );

        // the equivalent plastic strain at the end of the loading, around the middle of the zone
        double middle = 0, sum = 0;
        for ( const auto& point : result.points ) {
          middle += point[1] * point[2] * point[3];
          sum += point[2] * point[3];
        }
        middle /= sum;
        double error = 0;
        for ( const auto& point : result.points )
          error = std::max( error,
                            std::abs( point[3] - kappa( length, result.curve.back().load, point[1] - middle ) ) );
        error /= result.zone.maxKappa;

        std::cout << std::left << std::setw( 32 ) << result.discretization << std::right << std::setw( 5 ) << n
                  << std::fixed << std::setprecision( 5 ) << std::setw( 10 ) << peakLoad( result.curve )
                  << std::setw( 10 ) << result.zone.plasticVolume << std::setw( 10 ) << result.zone.participatingVolume
                  << std::setw( 15 ) << state.displacement << std::setw( 15 ) << slope << std::scientific
                  << std::setprecision( 4 ) << std::setw( 18 ) << state.dissipation << std::setprecision( 1 )
                  << std::setw( 14 ) << error << "\n";

        // the tolerances cover the imperfection (2 % of the yield stress) and the discretization
        const double h         = H / n;
        const double tolerance = h / H;
        requirePeakAndEnergyBalance( checks, label, result, tauY, imperfection );
        checks.require( std::abs( result.zone.plasticVolume - zoneWidth( length ) ) <= h,
                        Marmot::Utilities::MakeString()
                          << label << ": width of the plastic zone " << result.zone.plasticVolume );
        requireAgreement( checks,
                          label,
                          "participating width",
                          result.zone.participatingVolume,
                          participatingWidth( length ),
                          tolerance );
        requireAgreement( checks, label, "displacement", state.displacement, displacement( length, tauBar ), 0.04 );
        requireAgreement( checks, label, "slope of the descending branch", slope, softening, tolerance );
        requireAgreement( checks, label, "dissipation", state.dissipation, dissipation( length, tauBar ), 0.05 );
        checks.require( error < tolerance,
                        Marmot::Utilities::MakeString()
                          << label << ": error of the equivalent plastic strain " << error );
      }
    checks.throwOnFailure();
  }

} // namespace

int main( int argc, char** argv )
{
  if ( argc > 1 ) {
    run( study( argv[1] ), argc > 2 ? argv[2] : "" );
    return 0;
  }

  std::vector< std::function< void() > > tests = {
    []() {
      testShearLayer( { 8, 16 }, smallStrains );
    },
    []() {
      testShearLayer( { 8, 16 }, finiteStrains );
    },
    []() {
      ShearLayer::testClassicalContinuum( softeningPlasticity( 0. ), { 8, 16 }, stepSizeOfShearLayer );
    },
    []() {
      std::cout << "\n(finite strains)";
      ShearLayer::testClassicalContinuum( softeningPlasticity( 0., finiteStrains ), { 8, 16 }, stepSizeOfShearLayer );
    },
    []() {
      TensionTest::testShearBand( { { "strain gradient continuum", softeningPlasticity( 0.03 * TensionTest::B ) },
                                    { "classical continuum", softeningPlasticity( 0. ) } },
                                  4,
                                  stepSizeOfTensionTest );
    },
    []() {
      TensionTest::testShearBand( { { "strain gradient continuum, finite strains",
                                      softeningPlasticity( 0.03 * TensionTest::B, finiteStrains ) },
                                    { "classical continuum, finite strains",
                                      softeningPlasticity( 0., finiteStrains ) } },
                                  4,
                                  stepSizeOfTensionTest );
    },
  };

  executeTestsAndCollectExceptions( tests );
  return 0;
}
