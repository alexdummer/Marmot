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
#pragma once
#include "StrainGradientBenchmarkHost.h"
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

/* The localization problems of the strain gradient continuum: a shear layer and a tension test in plane strain, for
 * softening materials whose yield stress is the third material property and whose equivalent plastic strain is the
 * state variable kappa (StrainGradientVonMises, StrainGradientVonMisesDamage); see StrainGradientBenchmarkHost.h for
 * the discretizations and the solver.
 *
 * With softening, the strain localizes. In the classical continuum (internal length l = 0) the width of the
 * localization zone is set by the discretization, and with it the load-displacement curve and the dissipated energy.
 * In the strain gradient continuum the width is set by the internal length.
 */

namespace Marmot::Testing::StrainGradientLocalization {

  using Block                 = StrainGradientHost::Block;
  using Checks                = StrainGradientHost::Checks;
  using Constraints           = StrainGradientHost::Constraints;
  using Discretization        = StrainGradientHost::Discretization;
  using DiscretizationFactory = StrainGradientHost::DiscretizationFactory;
  using Material              = StrainGradientHost::Material;
  using Vec                   = StrainGradientHost::Vec;

  // the elastic constants and the yield stress in shear, tauY = fy / sqrt( 3 ), of all problems
  inline const double E    = 1000.;
  inline const double nu   = 0.25;
  inline const double G    = E / ( 2 * ( 1 + nu ) );
  inline const double tauY = 1.;

  // ---------------------------------------------------------------------------------------------------------------
  // The softening material
  // ---------------------------------------------------------------------------------------------------------------

  // the index of the yield stress in the material properties
  inline constexpr int yieldStressProperty = 2;

  // the ratio of the yield stress at a point to the one of the material properties: an imperfection that triggers the
  // localization
  using YieldStressFactor = std::function< double( const Vec& ) >;

  struct SofteningMaterial {
    Material material;
    double   length = 0; // the internal length

    // the ratio of the yield strain of the material to the one of the elastic constants above (tauY / G in shear): a
    // material with the moduli E / s and the yield stress tauY has the same stresses at s times the strains
    double yieldStrainFactor = 1;

    // the energy that the point of a discretization has dissipated per unit volume, and the ratio of its strength to
    // the initial one
    std::function< double( const Discretization&, int ) > dissipation;
    std::function< double( const Discretization&, int ) > remainingStrength;
  };

  // the softening material of a problem, for the imperfection of the problem
  using SofteningMaterialFactory = std::function< SofteningMaterial( const YieldStressFactor& ) >;

  inline Material withImperfection( Material material, const YieldStressFactor& yieldStressFactor )
  {
    material.propertiesAt = [properties = material.properties, yieldStressFactor]( const Vec& x ) {
      auto p = properties;
      p[yieldStressProperty] *= yieldStressFactor( x );
      return p;
    };
    return material;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The localization zone and its measures
  // ---------------------------------------------------------------------------------------------------------------

  struct LocalizationZone {
    double plasticVolume       = 0; // the volume of the points with plastic strain
    double participatingVolume = 0; // ( int kappa dV )^2 / int kappa^2 dV: the volume of a zone with uniform kappa
    double dissipation         = 0; // the dissipated energy
    double maxKappa            = 0;
    double remainingStrength   = 1; // the lowest ratio of the strength of a point to its initial value
  };

  inline LocalizationZone localizationZone( const Discretization& d, const SofteningMaterial& material )
  {
    LocalizationZone zone;
    double           sum = 0, sumOfSquares = 0;
    for ( int i = 0; i < d.nPoints(); i++ ) {
      const double kappa  = d.pointValue( i, "kappa", 0 );
      const double volume = d.pointVolume( i );
      if ( kappa > 0 )
        zone.plasticVolume += volume;
      sum += kappa * volume;
      sumOfSquares += kappa * kappa * volume;
      zone.dissipation += material.dissipation( d, i ) * volume;
      zone.maxKappa          = std::max( zone.maxKappa, kappa );
      zone.remainingStrength = std::min( zone.remainingStrength, material.remainingStrength( d, i ) );
    }
    zone.participatingVolume = sumOfSquares > 0 ? sum * sum / sumOfSquares : 0.;
    return zone;
  }

  // the point with the lowest yield stress
  inline int weakestPoint( const Discretization& d, const Material& material )
  {
    int weakest = 0;
    for ( int i = 1; i < d.nPoints(); i++ )
      if ( material.at( d.pointCoordinates( i ) )[yieldStressProperty] <
           material.at( d.pointCoordinates( weakest ) )[yieldStressProperty] )
        weakest = i;
    return weakest;
  }

  // the state after a step: the load and the energies per unit area of the loaded face, and the localization zone
  struct LoadStep {
    double displacement, load, elasticEnergy, dissipation;
    double plasticVolume, remainingStrength;
  };

  struct Result {
    std::string                            discretization;
    int                                    n      = 0;
    double                                 length = 0;
    std::vector< LoadStep >                curve;
    LocalizationZone                       zone;   // at the end of the loading, per unit area of the loaded face
    std::vector< std::array< double, 4 > > points; // x, y, volume and kappa at the end of the loading
    int                                    nIterations = 0;
    bool                                   pathLost    = false; // the loading ended as the solver did not converge
  };

  // The solver has lost the path: Newton's method does not converge for any size of the step. The exception carries
  // the result up to there.
  struct PathLost : std::runtime_error {
    Result result;

    PathLost( const std::string& what, Result result_ ) : std::runtime_error( what ), result( std::move( result_ ) ) {}
  };

  // The loading. With softening, the displacement of the loaded face may snap back, and what grows throughout is the
  // strain in the localization zone: the load factor of the constraints (the displacement of the loaded face) is an
  // unknown, and a strain component at the weakest point is prescribed. The steps are small where the first points
  // yield: the solution follows the path on which the yielding spreads from the imperfection only if a step does not
  // take all of the material beyond the yield stress at once. The steps are those of the study times stepSize, except
  // right after the first yield, where the path is chosen: there, they are at most twice those of the study.
  //
  // The loading ends where the strength of a point has fallen to the strength limit, a fraction of its initial value,
  // or beyond the peak where the load falls below a limit.
  //
  // Beyond the peak, the equations have further solutions, e.g. the one in which all of the material has failed. A step
  // in which the load falls to less than half is taken for a jump to such a solution and is repeated with half the
  // size; the path is lost if the size of the steps does not help.
  inline Result load( Discretization&          d,
                      const SofteningMaterial& material,
                      const Constraints&       constraints,
                      const Eigen::VectorXd&   strainAtWeakestPoint,
                      double                   strainAtFirstYield,
                      double                   loadLimit,
                      double                   area,
                      double                   stepSize,
                      double                   strengthLimit = 0.05 )
  {
    Result result;
    result.discretization = d.name();
    result.length         = material.length;
    result.curve.push_back( { 0., 0., 0., 0., 0., 1. } );

    StrainGradientHost::SteppingSolver solver( d, constraints, strainAtWeakestPoint );

    solver.admissible = [&]( double /*loadFactor*/, double reaction ) {
      return reaction / area >= 0.5 * result.curve.back().load;
    };

    double     peak      = 0;
    const auto afterStep = [&] {
      const LocalizationZone zone = localizationZone( d, material );
      result.curve.push_back( { solver.loadFactor(),
                                solver.reaction() / area,
                                solver.energy() / area,
                                zone.dissipation / area,
                                zone.plasticVolume / area,
                                zone.remainingStrength } );
      result.nIterations += solver.iterations();
      peak = std::max( peak, result.curve.back().load );
      return result.curve.back().load >= std::min( peak, loadLimit ) && zone.remainingStrength > strengthLimit;
    };

    // the final values and the sizes of the steps of the stages, in terms of the strain at the first yield (the last
    // stage is ended by the criteria above)
    const std::vector< std::array< double, 2 > > stages = { { 0.999, 1. },
                                                            { 1.02, 0.004 * std::min( stepSize, 2. ) },
                                                            { 1.2, 0.004 * stepSize },
                                                            { 1.5, 0.01 * stepSize },
                                                            { 1000., 0.1 * stepSize } };
    std::string                                  failure;
    try {
      for ( const auto& stage : stages )
        if ( !StrainGradientHost::loadInSteps( solver,
                                               stage[0] * strainAtFirstYield,
                                               stage[1] * strainAtFirstYield,
                                               afterStep ) )
          break;
    }
    catch ( const std::runtime_error& e ) {
      failure = e.what();
    }

    result.zone = localizationZone( d, material );
    result.zone.plasticVolume /= area;
    result.zone.participatingVolume /= area;
    result.zone.dissipation /= area;

    for ( int i = 0; i < d.nPoints(); i++ ) {
      const Vec x = d.pointCoordinates( i );
      result.points.push_back( { x( 0 ), x( 1 ), d.pointVolume( i ), d.pointValue( i, "kappa", 0 ) } );
    }

    if ( !failure.empty() ) {
      result.pathLost = true;
      throw PathLost( Marmot::Utilities::MakeString()
                        << failure << " (" << d.name() << ", at the load " << result.curve.back().load
                        << " per unit area after " << result.curve.size() - 1 << " steps)",
                      result );
    }
    return result;
  }

  // the work of the load along the load-displacement curve (trapezoidal rule)
  inline double work( const std::vector< LoadStep >& curve )
  {
    double W = 0;
    for ( size_t i = 1; i < curve.size(); i++ )
      W += 0.5 * ( curve[i].load + curve[i - 1].load ) * ( curve[i].displacement - curve[i - 1].displacement );
    return W;
  }

  inline double peakLoad( const std::vector< LoadStep >& curve )
  {
    double peak = 0;
    for ( const auto& step : curve )
      peak = std::max( peak, step.load );
    return peak;
  }

  // the state at a load beyond the peak (linear interpolation along the descending branch)
  inline LoadStep beyondPeakAtLoad( const std::vector< LoadStep >& curve, double load )
  {
    size_t peak = 0;
    for ( size_t i = 0; i < curve.size(); i++ )
      if ( curve[i].load > curve[peak].load )
        peak = i;
    for ( size_t i = peak + 1; i < curve.size(); i++ ) {
      const auto& a = curve[i - 1];
      const auto& b = curve[i];
      if ( b.load <= load ) {
        const double t           = ( a.load - load ) / ( a.load - b.load );
        const auto   interpolate = [t]( double atA, double atB ) { return atA + t * ( atB - atA ); };
        return { interpolate( a.displacement, b.displacement ),
                 load,
                 interpolate( a.elasticEnergy, b.elasticEnergy ),
                 interpolate( a.dissipation, b.dissipation ),
                 interpolate( a.plasticVolume, b.plasticVolume ),
                 interpolate( a.remainingStrength, b.remainingStrength ) };
      }
    }
    throw std::runtime_error( "the load-displacement curve does not descend to the load" );
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Shear layer of the height H: u_x( y ) with u_x( 0 ) = 0 and u_x( H ) = Delta, and no double traction at both
  // ends. Below the yield stress the layer is homogeneous. Beyond, the strain localizes. The localization is triggered
  // by an imperfection: the yield stress is reduced by 2 % around the weakest height, with a kink at its minimum. By
  // default this is next to the middle of the layer, where the weakest point is unique also in the discretizations;
  // in the middle of the layer, the imperfection and the discretizations are symmetric, and so is the solution.
  // ---------------------------------------------------------------------------------------------------------------

  namespace ShearLayer {

    inline const double H = 1.;

    inline const double imperfection      = 0.02;
    inline const double imperfectionWidth = 0.05 * H;
    inline const double weakestHeight     = 0.513 * H; // next to the middle, and not a place of the discretization

    inline double yieldStressFactor( const Vec& x, double weakestHeight_ )
    {
      return 1 - imperfection * std::exp( -std::abs( x( 1 ) - weakestHeight_ ) / imperfectionWidth );
    }

    // Loads the layer of n cells until the strength is lost in the middle of the localization zone, or until the shear
    // force is below the limit beyond the peak.
    inline Result solve( const DiscretizationFactory&    factory,
                         const SofteningMaterialFactory& softeningMaterial,
                         int                             n,
                         double                          loadLimit      = 0.3 * tauY,
                         double                          stepSize       = 1,
                         double                          strengthLimit  = 0.05,
                         double                          weakestHeight_ = weakestHeight )
    {
      const YieldStressFactor factor = [weakestHeight_]( const Vec& x ) {
        return yieldStressFactor( x, weakestHeight_ );
      };
      const SofteningMaterial material = softeningMaterial( factor );
      const auto              d        = StrainGradientHost::createStrip( factory, 1, H, n, material.material );

      Constraints constraints;
      constraints.suppressComponent( 1, d->nNodes() );
      constraints.makeIndependentOf( 0, 0, d->nodeGrid() );
      constraints.addOnComponent( 0, d->vanishingOnLine( 1, 0., false ) );
      constraints.addOnComponent( 0, d->vanishingOnLine( 1, H, false ), 1. );

      const Vec       weakest = d->pointCoordinates( weakestPoint( *d, material.material ) );
      Eigen::VectorXd N;
      Eigen::MatrixXd dN;
      d->shapeFunctions( weakest, N, dN );
      Eigen::VectorXd shearStrain = Eigen::VectorXd::Zero( d->nDof() );
      for ( int A = 0; A < d->nNodes(); A++ )
        shearStrain( 2 * A ) = dN( 1, A );

      Result result = load( *d,
                            material,
                            constraints,
                            shearStrain,
                            factor( weakest ) * tauY / G * material.yieldStrainFactor,
                            loadLimit,
                            d->block.L,
                            stepSize,
                            strengthLimit );
      result.n      = n;
      return result;
    }

  } // namespace ShearLayer

  // ---------------------------------------------------------------------------------------------------------------
  // Tension test in plane strain: the block [0, B] x [0, H] between two frictionless platens, u_y = 0 at the bottom
  // and u_y = Delta at the top, the lateral faces are free and there is no double traction anywhere. Up to the yield
  // stress the block is in a homogeneous state with
  //
  //   sigma_yy = E / ( 1 - nu^2 ) eps_yy,   sigma_zz = nu sigma_yy,   q = sigma_yy sqrt( 1 - nu + nu^2 ),
  //
  // with the von Mises stress q. Beyond, a shear band forms. It passes through the imperfection, where the yield stress
  // is reduced by 2 %, and crosses the block from one free face to the other. By default, the imperfection is next to
  // the middle of the block; in the middle, the solution has the point symmetry of the block.
  // ---------------------------------------------------------------------------------------------------------------

  namespace TensionTest {

    inline const double B = 1.;
    inline const double H = 2.;

    // the stress sigma_yy and the strain eps_yy at the yield stress
    inline const double sigmaY   = std::sqrt( 3. ) * tauY / std::sqrt( 1 - nu + nu * nu );
    inline const double epsilonY = sigmaY * ( 1 - nu * nu ) / E;

    // the imperfection: four times as long as wide and inclined by 45 degrees
    inline const double imperfection      = 0.02;
    inline const double imperfectionWidth = 0.05 * B;
    inline const Vec    weakest( 0.513 * B, 0.513 * H );

    inline double yieldStressFactor( const Vec& x, const Vec& weakest_ )
    {
      const Vec    distance = x - weakest_;
      const double across   = ( distance( 1 ) - distance( 0 ) ) / std::sqrt( 2. );
      const double along    = ( distance( 1 ) + distance( 0 ) ) / std::sqrt( 2. );
      return 1 - imperfection * std::exp( -std::hypot( across, along / 4 ) / imperfectionWidth );
    }

    // Loads the block of n x 2 n cells until the strength is lost at a point, or until the load is below the limit
    // beyond the peak.
    inline Result solve( const DiscretizationFactory&    factory,
                         const SofteningMaterialFactory& softeningMaterial,
                         int                             n,
                         double                          loadLimit     = 0.3 * sigmaY,
                         double                          stepSize      = 1,
                         double                          strengthLimit = 0.05,
                         const Vec&                      weakest_      = weakest )
    {
      const YieldStressFactor factor   = [weakest_]( const Vec& x ) { return yieldStressFactor( x, weakest_ ); };
      const SofteningMaterial material = softeningMaterial( factor );
      const auto              d        = factory.create( Block{ B, H, n, 2 * n }, material.material );

      Eigen::VectorXd N;
      Eigen::MatrixXd dN;

      Constraints constraints;
      constraints.addOnComponent( 1, d->vanishingOnLine( 1, 0., false ) );
      constraints.addOnComponent( 1, d->vanishingOnLine( 1, H, false ), 1. );
      d->shapeFunctions( Vec( 0., 0. ), N, dN );
      constraints.addOnComponent( 0, { N } );

      const Vec weakestOfPoints = d->pointCoordinates( weakestPoint( *d, material.material ) );
      d->shapeFunctions( weakestOfPoints, N, dN );
      Eigen::VectorXd strain = Eigen::VectorXd::Zero( d->nDof() );
      for ( int A = 0; A < d->nNodes(); A++ )
        strain( 2 * A + 1 ) = dN( 1, A );

      Result result = load( *d,
                            material,
                            constraints,
                            strain,
                            factor( weakestOfPoints ) * epsilonY * material.yieldStrainFactor,
                            loadLimit,
                            B,
                            stepSize,
                            strengthLimit );
      result.n      = n;
      return result;
    }

  } // namespace TensionTest

  // ---------------------------------------------------------------------------------------------------------------
  // The studies: one JSON file for each run
  // ---------------------------------------------------------------------------------------------------------------

  inline void write( const Result& result, const std::string& problem, const std::string& fileName )
  {
    std::ofstream out( fileName );
    throwExceptionOnFailure( out.good(), "cannot write " + fileName );
    out << std::setprecision( 10 );
    out << "{\"problem\": \"" << problem << "\", \"discretization\": \"" << result.discretization
        << "\", \"n\": " << result.n << ", \"length\": " << result.length << ", \"iterations\": " << result.nIterations
        << ",\n \"plasticVolume\": " << result.zone.plasticVolume
        << ", \"participatingVolume\": " << result.zone.participatingVolume
        << ", \"dissipation\": " << result.zone.dissipation << ", \"maxKappa\": " << result.zone.maxKappa
        << ", \"remainingStrength\": " << result.zone.remainingStrength << ", \"work\": " << work( result.curve )
        << ", \"pathLost\": " << ( result.pathLost ? "true" : "false" ) << ",\n \"curve\": [";
    for ( size_t i = 0; i < result.curve.size(); i++ )
      out << ( i ? ", " : "" ) << "[" << result.curve[i].displacement << ", " << result.curve[i].load << ", "
          << result.curve[i].elasticEnergy << ", " << result.curve[i].dissipation << ", "
          << result.curve[i].plasticVolume << ", " << result.curve[i].remainingStrength << "]";
    out << "],\n \"points\": [";
    out << std::setprecision( 6 );
    for ( size_t i = 0; i < result.points.size(); i++ )
      out << ( i ? ", " : "" ) << "[" << result.points[i][0] << ", " << result.points[i][1] << ", "
          << result.points[i][2] << ", " << result.points[i][3] << "]";
    out << "]}\n";
  }

  struct Job {
    std::string             name;
    std::function< void() > run;
  };

  // runs the jobs of a study, or the one with the name
  inline void run( const std::vector< Job >& jobs, const std::string& name = "" )
  {
    for ( const auto& job : jobs )
      if ( name.empty() || job.name == name ) {
        std::cout << job.name << std::endl;
        job.run();
      }
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Checks of the tests
  // ---------------------------------------------------------------------------------------------------------------

  // requires a value to agree with its reference up to a relative tolerance
  inline void requireAgreement( Checks&            checks,
                                const std::string& label,
                                const std::string& quantity,
                                double             value,
                                double             reference,
                                double             tolerance )
  {
    checks.require( std::abs( value - reference ) <= tolerance * std::abs( reference ),
                    Marmot::Utilities::MakeString()
                      << label << ": " << quantity << " " << value << " instead of " << reference );
  }

  // the relative error of the energy balance: the work of the load is the elastic energy and the dissipation
  inline double errorOfEnergyBalance( const Result& result )
  {
    const double W = work( result.curve );
    return std::abs( W - result.curve.back().elasticEnergy - result.curve.back().dissipation ) / W;
  }

  // the peak of the load is the yield stress, up to the imperfection; and the energy balance holds
  inline void requirePeakAndEnergyBalance( Checks&            checks,
                                           const std::string& label,
                                           const Result&      result,
                                           double             yieldLoad,
                                           double             imperfection,
                                           double             toleranceOfEnergyBalance = 1e-3 )
  {
    const double peak = peakLoad( result.curve );
    checks.require( peak > ( 1 - imperfection ) * yieldLoad && peak < yieldLoad,
                    Marmot::Utilities::MakeString() << label << ": peak of the load " << peak );

    const double error = errorOfEnergyBalance( result );
    checks.require( error < toleranceOfEnergyBalance,
                    Marmot::Utilities::MakeString() << label << ": error of the energy balance " << error );
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Tests that the softening models share
  // ---------------------------------------------------------------------------------------------------------------

  namespace ShearLayer {

    // Shear layer of the classical continuum (the softening material has no internal length): the localization zone is
    // as wide as the discretization allows, and the dissipation is proportional to the size of the cells.
    inline void testClassicalContinuum( const SofteningMaterialFactory& softeningMaterial,
                                        const std::vector< int >&       cells,
                                        double                          stepSize,
                                        double                          weakestHeight_           = weakestHeight,
                                        double                          toleranceOfEnergyBalance = 1e-3 )
    {
      const double tauBar = 0.75 * tauY;

      std::cout << "\nShear layer with softening, l = 0: the localization zone, and the state at the shear force "
                << std::defaultfloat << std::setprecision( 6 ) << tauBar << " tauY beyond the peak\n"
                << "                                cells      peak   width of the zone   displacement   dissipation\n"
                << "                                                  in terms of cells\n"
                << "                                                  plastic   partic.\n";

      Checks checks;
      for ( const auto& factory : StrainGradientHost::discretizations ) {
        std::string           name;
        std::vector< double > widths, displacements, dissipations;
        for ( int n : cells ) {
          const Result   result = solve( factory, softeningMaterial, n, 0.7 * tauY, stepSize, 0.05, weakestHeight_ );
          const LoadStep state  = beyondPeakAtLoad( result.curve, tauBar );
          const double   h      = H / n;
          name                  = result.discretization;

          std::cout << std::left << std::setw( 32 ) << result.discretization << std::right << std::setw( 5 ) << n
                    << std::fixed << std::setprecision( 5 ) << std::setw( 10 ) << peakLoad( result.curve )
                    << std::setw( 10 ) << result.zone.plasticVolume / h << std::setw( 10 )
                    << result.zone.participatingVolume / h << std::setw( 15 ) << state.displacement << std::scientific
                    << std::setprecision( 4 ) << std::setw( 14 ) << state.dissipation << "\n";

          const std::string label = Marmot::Utilities::MakeString()
                                    << name << ", shear layer of the classical continuum of " << n << " cells";
          requirePeakAndEnergyBalance( checks, label, result, tauY, imperfection, toleranceOfEnergyBalance );
          checks.require( result.zone.participatingVolume < 2 * h,
                          Marmot::Utilities::MakeString()
                            << label << ": participating width " << result.zone.participatingVolume );

          widths.push_back( result.zone.participatingVolume );
          displacements.push_back( state.displacement );
          dissipations.push_back( state.dissipation );
        }

        for ( size_t i = 1; i < cells.size(); i++ ) {
          const std::string label = Marmot::Utilities::MakeString()
                                    << name << ", shear layer of the classical continuum of " << cells[i - 1] << " and "
                                    << cells[i] << " cells";
          const double ratioOfCellSizes = static_cast< double >( cells[i - 1] ) / cells[i];
          requireAgreement( checks,
                            label,
                            "ratio of the participating widths",
                            widths[i] / widths[i - 1],
                            ratioOfCellSizes,
                            0.1 );
          requireAgreement( checks,
                            label,
                            "ratio of the dissipations",
                            dissipations[i] / dissipations[i - 1],
                            ratioOfCellSizes,
                            0.1 );
          checks.require( displacements[i] < 0.9 * displacements[i - 1],
                          label + ": the displacement beyond the peak does not decrease with the cell size" );
        }
      }
      checks.throwOnFailure();
    }

  } // namespace ShearLayer

  namespace TensionTest {

    // Tension test, with the MPM on a coarse quadratic B-spline grid: a shear band forms, and the one of a strain
    // gradient continuum (a softening material with an internal length) is wider and dissipates more than the one of
    // the classical continuum (the last of the materials), which is as narrow as the cells allow. (The convergence
    // with the cell size is the subject of the studies: the grids that resolve the band take too long in a test.)
    inline void testShearBand( const std::vector< std::pair< std::string, SofteningMaterialFactory > >& materials,
                               int                                                                      n,
                               double                                                                   stepSize,
                               const Vec& weakest_                 = weakest,
                               double     toleranceOfEnergyBalance = 1e-3 )
    {
      const DiscretizationFactory& factory = StrainGradientHost::discretizations[1];
      const double                 load    = 0.85 * sigmaY; // the state beyond the peak that is compared

      std::cout << "\nTension test with softening on " << n << " x " << 2 * n
                << " cells: the shear band, and the state at the load " << std::defaultfloat << std::setprecision( 6 )
                << load / sigmaY << " sigmaY beyond the peak\n"
                << "                                                 l / B   peak / sigmaY   participating   "
                << "displacement   dissipation\n"
                << "                                                                                volume\n";

      Checks                checks;
      std::vector< double > volumes, dissipations;
      for ( const auto& [name, softeningMaterial] : materials ) {
        const Result      result = solve( factory, softeningMaterial, n, 0.8 * sigmaY, stepSize, 0.05, weakest_ );
        const LoadStep    state  = beyondPeakAtLoad( result.curve, load );
        const std::string label  = Marmot::Utilities::MakeString()
                                  << result.discretization << ", tension test, " << name;

        std::cout << std::left << std::setw( 49 ) << ( result.discretization.substr( 0, 3 ) + ", " + name )
                  << std::right << std::fixed << std::setprecision( 2 ) << std::setw( 5 ) << result.length / B
                  << std::setprecision( 5 ) << std::setw( 16 ) << peakLoad( result.curve ) / sigmaY << std::setw( 16 )
                  << result.zone.participatingVolume << std::setw( 15 ) << state.displacement << std::scientific
                  << std::setprecision( 4 ) << std::setw( 14 ) << state.dissipation << "\n";

        requirePeakAndEnergyBalance( checks, label, result, sigmaY, imperfection, toleranceOfEnergyBalance );
        checks.require( result.zone.participatingVolume < 0.5 * B * H,
                        Marmot::Utilities::MakeString()
                          << label << ": no shear band, participating volume " << result.zone.participatingVolume );

        volumes.push_back( result.zone.participatingVolume );
        dissipations.push_back( state.dissipation );
      }
      for ( size_t i = 0; i + 1 < materials.size(); i++ ) {
        checks.require( volumes[i] > 1.1 * volumes.back(),
                        "tension test, " + materials[i].first +
                          ": the shear band of the strain gradient continuum is not the wider one" );
        checks.require( dissipations[i] > 1.1 * dissipations.back(),
                        "tension test, " + materials[i].first +
                          ": the strain gradient continuum does not dissipate more" );
      }
      checks.throwOnFailure();
    }

  } // namespace TensionTest

} // namespace Marmot::Testing::StrainGradientLocalization
