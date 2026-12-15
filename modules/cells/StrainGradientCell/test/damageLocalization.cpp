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
#include <functional>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <sstream>
#include <string>
#include <vector>

/* Mesh objectivity of ideal plasticity with damage in a strain gradient continuum: the localization problems of
 * StrainGradientLocalizationProblems.h with the model StrainGradientVonMisesDamage, solved with the RKPM
 * (StrainGradientParticle) and with the MPM on B-spline grids of order 2 and 3 (StrainGradientBSplineCell with
 * StrainGradientMaterialPoint); see StrainGradientBenchmarkHost.h for the host.
 *
 * The effective stress is ideally plastic, and the softening results from the damage, which grows with the equivalent
 * plastic strain. In the classical continuum (internal length l = 0) the width of the localization zone is set by the
 * discretization. In the strain gradient continuum it is set by the internal length, and by the coupling beta of the
 * damage to the double stress: with the damaged double stress (beta = 1) the zone keeps its width and the strength is
 * lost in its middle at a finite load, with the elastic one (beta = 0) the zone widens and the load is never lost.
 *
 * The shear layer of the strain gradient continuum is solved with the imperfection in the middle of the layer, where
 * the discretizations are symmetric to it, and so is the study that is compared with the analytical solutions. A zone
 * that widens (beta = 0) on a discretization that is not symmetric to it takes in the rows of points on its two sides
 * one after the other, and there the solver often loses the path of the shear layer: Newton's method ends in a cycle
 * of states between which points at the edge of the zone switch from loading to unloading. The study records these
 * runs as well (imperfection next to the middle).
 *
 * Without arguments, the tests run: on coarse discretizations, they compare the shear layer of the strain gradient
 * continuum with its analytical solutions, show the dependence of the classical continuum on the cell size, and let a
 * shear band form in the tension test. With a directory as the argument, the study on finer discretizations is run
 * and the result of each run is written to a JSON file in the directory; a second argument selects one run of the
 * study by its name, a third one sets the fraction of the strength at which the loading ends.
 */

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::Testing::StrainGradientHost;
using namespace Marmot::Testing::StrainGradientLocalization;

namespace {

  // ---------------------------------------------------------------------------------------------------------------
  // The material: in simple shear with the shear stress tau and the shear strain gamma, the effective stress is tauY
  // in plastic loading, tauY = fy / sqrt( 3 ), the plastic shear strain is gamma - gammaY and the damage
  // omega = 1 - exp( -( gamma - gammaY ) / gammaF ) with gammaF = sqrt( 3 ) epsilonF:
  //
  //   tau = tauY exp( -( gamma - gammaY ) / gammaF ).
  //
  // The softening strain is such that the initial slope is the one of the softening plasticity of localization.cpp,
  // r0^2 = tauY / ( G gammaF ) = 1 / 9.
  // ---------------------------------------------------------------------------------------------------------------

  const double r0       = 1. / 3;
  const double gammaY   = tauY / G;
  const double gammaF   = tauY / ( G * r0 * r0 );
  const double epsilonF = gammaF / std::sqrt( 3. );

  // STRAINGRADIENTVONMISESDAMAGE: E, nu, yieldStress, epsilonF, l, beta, eta (linear interactions), rho
  SofteningMaterialFactory damagePlasticity( double length, double beta )
  {
    return [length, beta]( const YieldStressFactor& yieldStressFactor ) {
      SofteningMaterial softening;
      softening.material    = withImperfection( { "STRAINGRADIENTVONMISESDAMAGE",
                                                  { E, nu, std::sqrt( 3. ) * tauY, epsilonF, length, beta, 0., 1.0 } },
                                             yieldStressFactor );
      softening.length      = length;
      softening.dissipation = []( const Discretization& d, int point ) {
        return d.pointValue( point, "dissipated energy", 0 );
      };
      softening.remainingStrength = []( const Discretization& d, int point ) {
        return 1. - d.pointValue( point, "omega", 0 );
      };
      return softening;
    };
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The shear layer of the height H: with the shear strain gamma = u_x', the integrity u = 1 - omega and the shear
  // force tauBar per unit area, equilibrium is
  //
  //   tau - ( ( 1 - beta omega ) l^2 G gamma' )' = tauBar .
  //
  // Beyond the yield stress the strain localizes in a zone of the width w, in which the material is in plastic
  // loading, tau = tauY u and gamma = gammaY - gammaF ln( u ), and outside of which it unloads elastically,
  //
  //   gamma = tauBar / G + ( gammaY - tauBar / G ) exp( -( | y - y0 | - w / 2 ) / l ) .
  //
  // The strain and its derivative are continuous at the ends of the zone, and the displacement of the layer is the
  // integral of the strain.
  //
  // Damaged double stress, beta = 1: the double stress is -l^2 G gammaF u', and equilibrium is linear in u,
  //
  //   l^2 u'' + r0^2 ( u - tauBar / tauY ) = 0,
  //   u = tauBar / tauY - ( 1 - tauBar / tauY ) sqrt( 1 + r0^2 ) cos( r0 ( y - y0 ) / l ),
  //   w = 2 l ( pi - arctan( r0 ) ) / r0 .
  //
  // The zone keeps its width, and the integrity vanishes in its middle at the load
  // tauBar = tauY sqrt( 1 + r0^2 ) / ( 1 + sqrt( 1 + r0^2 ) ), where the strain is singular.
  //
  // Elastic double stress, beta = 0: with x = gamma - gammaY, equilibrium tauY exp( -x / gammaF ) - l^2 G x'' = tauBar
  // has the first integral
  //
  //   l^2 G x'^2 / 2 = f( x ) = tauY gammaF ( 1 - exp( -x / gammaF ) ) - tauBar x + ( tauY - tauBar )^2 / ( 2 G ),
  //
  // the strain in the middle of the zone is the root of f, and the distance from the middle is
  // l sqrt( G / 2 ) int dx / sqrt( f ) from x to the root. The zone widens in the course of the loading, the
  // strength in its middle decreases and vanishes for tauBar -> 0 only.
  //
  // (The solutions hold while the zone is far from the ends of the layer.)
  // ---------------------------------------------------------------------------------------------------------------

  namespace ShearLayerSolution {

    using ShearLayer::H;

    struct State {
      double zoneWidth;
      double remainingStrength; // the integrity in the middle of the zone
      double displacement;
    };

    // the integrity at the distance s from the middle of the zone, for the damaged double stress
    double integrity( double length, double tauBar, double s )
    {
      const double t = tauBar / tauY;
      return t - ( 1 - t ) * std::sqrt( 1 + r0 * r0 ) * std::cos( r0 * s / length );
    }

    State damagedDoubleStress( double length, double tauBar )
    {
      const double    w     = 2 * length * ( std::numbers::pi - std::atan( r0 ) ) / r0;
      const GaussRule gauss = gaussLegendre( 20 );
      double          sum   = 0; // the integral of the logarithm of the integrity
      for ( size_t i = 0; i < gauss.points.size(); i++ )
        sum += std::log( integrity( length, tauBar, ( gauss.points[i] - 0.5 ) * w ) ) * gauss.weights[i] * w;

      return { w,
               integrity( length, tauBar, 0. ),
               H * tauBar / G + ( gammaY - tauBar / G ) * ( w + 2 * length ) - gammaF * sum };
    }

    // the equivalent plastic strain at the distance s from the middle of the zone, for the damaged double stress
    double kappa( double length, double tauBar, double s )
    {
      if ( std::abs( s ) > 0.5 * damagedDoubleStress( length, tauBar ).zoneWidth )
        return 0.;
      return -gammaF * std::log( integrity( length, tauBar, s ) ) / std::sqrt( 3. );
    }

    State elasticDoubleStress( double length, double tauBar )
    {
      const auto f = [tauBar]( double x ) {
        return tauY * gammaF * ( 1 - std::exp( -x / gammaF ) ) - tauBar * x +
               ( tauY - tauBar ) * ( tauY - tauBar ) / ( 2 * G );
      };

      // the root beyond the maximum of f, by bisection
      double lower = gammaF * std::log( tauY / tauBar ), upper = ( tauY * gammaF + f( 0. ) ) / tauBar;
      for ( int i = 0; i < 100; i++ ) {
        const double middle                 = 0.5 * ( lower + upper );
        ( f( middle ) > 0 ? lower : upper ) = middle;
      }
      const double x0 = 0.5 * ( lower + upper );

      // the integrals over half of the zone, with x = x0 ( 1 - xi^2 ) that removes the singularity at the root
      const GaussRule gauss = gaussLegendre( 20 );
      double          half = 0, strain = 0;
      for ( size_t i = 0; i < gauss.points.size(); i++ ) {
        const double xi = gauss.points[i];
        const double x  = x0 * ( 1 - xi * xi );
        const double ds = length * std::sqrt( 0.5 * G ) * 2 * x0 * xi / std::sqrt( f( x ) ) * gauss.weights[i];
        half += ds;
        strain += ( gammaY + x - tauBar / G ) * ds;
      }

      return { 2 * half, std::exp( -x0 / gammaF ), H * tauBar / G + 2 * ( strain + length * ( gammaY - tauBar / G ) ) };
    }

  } // namespace ShearLayerSolution

  // ---------------------------------------------------------------------------------------------------------------
  // The study: one JSON file for each run (see write() for the content). The imperfection is in the middle of the
  // body (the runs _c) or next to it (the runs _o).
  // ---------------------------------------------------------------------------------------------------------------

  const double middleOfShearLayer = 0.5 * ShearLayer::H;
  const Vec    middleOfTensionTest( 0.5 * TensionTest::B, 0.5 * TensionTest::H );

  // runs a problem and writes the result, also the one up to the loss of the path
  void solveAndWrite( const std::function< Result() >& solve, const std::string& problem, const std::string& fileName )
  {
    try {
      write( solve(), problem, fileName );
    }
    catch ( const PathLost& lost ) {
      std::cout << "  " << lost.what() << std::endl;
      write( lost.result, problem, fileName );
    }
  }

  std::vector< Job > study( const std::string& directory, double strengthLimit )
  {
    std::vector< Job > jobs;
    for ( size_t i = 0; i < discretizations.size(); i++ ) {
      const auto& factory = discretizations[i];
      for ( double beta : { 1., 0. } )
        for ( bool centred : { true, false } ) {
          for ( double length : { 0.02, 0. } )
            for ( int n : { 10, 20, 40, 80, 160 } ) {
              if ( length == 0. && beta == 0. )
                continue; // without the double stress, beta has no effect
              std::ostringstream stream;
              stream << "shear_" << i << "_" << n << "_" << length << "_" << beta << ( centred ? "_c" : "_o" );
              const std::string name = stream.str();
              jobs.push_back( { name, [=] {
                                 solveAndWrite(
                                   [=] {
                                     return ShearLayer::solve( factory,
                                                               damagePlasticity( length, beta ),
                                                               n,
                                                               0.3 * tauY,
                                                               1.,
                                                               strengthLimit,
                                                               centred ? middleOfShearLayer
                                                                       : ShearLayer::weakestHeight );
                                   },
                                   "shear",
                                   directory + "/" + name + ".json" );
                               } } );
            }
          for ( double length : { 0.015, 0. } )
            for ( int n : { 8, 16, 24, 32 } ) {
              if ( length == 0. && beta == 0. )
                continue;
              std::ostringstream stream;
              stream << "tension_" << i << "_" << n << "_" << length << "_" << beta << ( centred ? "_c" : "_o" );
              const std::string name = stream.str();
              jobs.push_back( { name, [=] {
                                 solveAndWrite(
                                   [=] {
                                     return TensionTest::solve( factory,
                                                                damagePlasticity( length, beta ),
                                                                n,
                                                                0.3 * TensionTest::sigmaY,
                                                                1.,
                                                                strengthLimit,
                                                                centred ? middleOfTensionTest : TensionTest::weakest );
                                   },
                                   "tension",
                                   directory + "/" + name + ".json" );
                               } } );
            }
        }
    }
    return jobs;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The tests: on coarse discretizations, with larger steps than the study and up to a load not far beyond the peak.
  // The dissipation of an increment is the one of a backward Euler step: the energy balance holds up to an error of
  // the order of the step size.
  // ---------------------------------------------------------------------------------------------------------------

  const double stepSizeOfShearLayer     = 8.;
  const double stepSizeOfTensionTest    = 4.;
  const double toleranceOfEnergyBalance = 1e-2;

  // Shear layer of the strain gradient continuum: the solutions agree with the analytical ones, up to the effect of
  // the imperfection and of the discretization.
  void testShearLayer( double beta, const std::vector< int >& cells )
  {
    using namespace ShearLayer;
    using namespace ShearLayerSolution;
    const double length = 0.03 * H;
    const double tauBar = 0.75 * tauY; // the state beyond the peak that is compared

    std::cout << "\nShear layer with damage, beta = " << std::defaultfloat << std::setprecision( 6 ) << beta
              << ", l / H = " << length / H << ": the state at the shear force " << tauBar << " tauY beyond the peak\n"
              << "                                 beta   cells      peak   plastic   remaining   displacement   "
              << "dissipation   error of kappa\n"
              << "                                                            width    strength\n";

    Checks checks;
    {
      const State reference = beta == 1. ? damagedDoubleStress( length, tauBar )
                                         : elasticDoubleStress( length, tauBar );
      std::cout << std::left << std::setw( 32 ) << "analytical" << std::right << std::fixed << std::setprecision( 0 )
                << std::setw( 6 ) << beta << std::setprecision( 5 ) << std::setw( 28 ) << reference.zoneWidth
                << std::setw( 12 ) << reference.remainingStrength << std::setw( 15 ) << reference.displacement << "\n";

      for ( const auto& factory : discretizations )
        for ( int n : cells ) {
          const Result      result = solve( factory,
                                       damagePlasticity( length, beta ),
                                       n,
                                       0.7 * tauY,
                                       stepSizeOfShearLayer,
                                       0.05,
                                       middleOfShearLayer );
          const LoadStep    state  = beyondPeakAtLoad( result.curve, tauBar );
          const std::string label  = Marmot::Utilities::MakeString()
                                    << result.discretization << ", shear layer of " << n << " cells, beta = " << beta;

          std::cout << std::left << std::setw( 32 ) << result.discretization << std::right << std::fixed
                    << std::setprecision( 0 ) << std::setw( 6 ) << beta << std::setw( 8 ) << n << std::setprecision( 5 )
                    << std::setw( 10 ) << peakLoad( result.curve ) << std::setw( 10 ) << state.plasticVolume
                    << std::setw( 12 ) << state.remainingStrength << std::setw( 15 ) << state.displacement
                    << std::scientific << std::setprecision( 4 ) << std::setw( 14 ) << state.dissipation;

          // the tolerances cover the imperfection (2 % of the yield stress) and the discretization
          const double h = H / n;
          requirePeakAndEnergyBalance( checks, label, result, tauY, imperfection, toleranceOfEnergyBalance );
          checks.require( std::abs( state.plasticVolume - reference.zoneWidth ) <= h,
                          Marmot::Utilities::MakeString()
                            << label << ": width of the plastic zone " << state.plasticVolume );
          requireAgreement( checks,
                            label,
                            "remaining strength",
                            state.remainingStrength,
                            reference.remainingStrength,
                            h / H );
          requireAgreement( checks, label, "displacement", state.displacement, reference.displacement, 0.04 );

          if ( beta == 1. ) {
            // the equivalent plastic strain at the end of the loading
            double error = 0;
            for ( const auto& point : result.points )
              error = std::max( error,
                                std::abs( point[3] -
                                          kappa( length, result.curve.back().load, point[1] - middleOfShearLayer ) ) );
            error /= result.zone.maxKappa;
            std::cout << std::setprecision( 1 ) << std::setw( 17 ) << error;
            checks.require( error < 2 * h / H,
                            Marmot::Utilities::MakeString()
                              << label << ": error of the equivalent plastic strain " << error );
          }
          else {
            // the zone has widened, where the cells resolve it: at the peak it is as wide as the one of the damaged
            // double stress
            const double widthAtPeak = damagedDoubleStress( length, tauBar ).zoneWidth;
            checks.require( reference.zoneWidth - widthAtPeak < h || state.plasticVolume > widthAtPeak + 0.5 * h,
                            Marmot::Utilities::MakeString()
                              << label << ": the plastic zone has not widened, " << state.plasticVolume );
          }
          std::cout << "\n";
        }
    }
    checks.throwOnFailure();
  }

} // namespace

int main( int argc, char** argv )
{
  if ( argc > 1 ) {
    run( study( argv[1], argc > 3 ? std::stod( argv[3] ) : 0.05 ), argc > 2 ? argv[2] : "" );
    return 0;
  }

  std::vector< std::function< void() > > tests = {
    []() {
      testShearLayer( 1., { 8, 16 } );
    },
    []() {
      testShearLayer( 0., { 16 } ); // on cells that resolve the widening of the zone
    },
    []() {
      ShearLayer::testClassicalContinuum( damagePlasticity( 0., 1. ),
                                          { 8, 16 },
                                          stepSizeOfShearLayer,
                                          ShearLayer::weakestHeight,
                                          toleranceOfEnergyBalance );
    },
    []() {
      TensionTest::testShearBand( { { "damaged double stress", damagePlasticity( 0.03 * TensionTest::B, 1. ) },
                                    { "elastic double stress", damagePlasticity( 0.03 * TensionTest::B, 0. ) },
                                    { "classical continuum", damagePlasticity( 0., 1. ) } },
                                  4,
                                  stepSizeOfTensionTest,
                                  TensionTest::weakest,
                                  toleranceOfEnergyBalance );
    },
  };

  executeTestsAndCollectExceptions( tests );
  return 0;
}
