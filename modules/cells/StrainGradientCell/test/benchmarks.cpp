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
#include <Eigen/Dense>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

/* Benchmarks of strain gradient elasticity in C1-continuous solution spaces: boundary value problems with analytical
 * solutions, solved with the RKPM (StrainGradientParticle) and with the MPM on B-spline grids of order 2 and 3
 * (StrainGradientBSplineCell with StrainGradientMaterialPoint); see StrainGradientBenchmarkHost.h for the host.
 *
 * All problems are plane strain problems on a rectangular block [0, L] x [0, H]: first with the linear model
 * (StrainGradientLinearElastic) at small strains, then with StrainGradientHyperelasticity at finite strains.
 */

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::Testing::StrainGradientHost;

namespace {

  // ---------------------------------------------------------------------------------------------------------------
  // One-dimensional problems: u_x depends on one coordinate s only, on x for the bar (direction 0, with the lateral
  // displacement suppressed, i.e. uniaxial strain) and on y for the shear layer (direction 1). With the modulus
  // C = lambda + 2 mu of the bar and C = mu of the shear layer, the energy per unit cross section is
  //
  //   1/2 C int ( u'^2 + l^2 u''^2 ) ds,       equilibrium:   C ( u'' - l^2 u'''' ) + b = 0.
  // ---------------------------------------------------------------------------------------------------------------

  const double E  = 1000.;
  const double nu = 0.3;

  double modulus( int direction )
  {
    const double lambda = E * nu / ( ( 1 + nu ) * ( 1 - 2 * nu ) );
    const double mu     = E / ( 2 * ( 1 + nu ) );
    return direction == 0 ? lambda + 2 * mu : mu;
  }

  // Size effect in a strip of length L with u = 0 at both ends under the body force b = b0 sin( pi s / L ):
  //
  //   u = b0 / ( C k^2 ( 1 + l^2 k^2 ) ) sin( k s ),   k = pi / L,
  //
  // (which also satisfies the natural boundary condition u'' = 0), i.e. a stiffness that increases by the factor
  // 1 + ( pi l / L )^2 over that of the classical continuum.
  void testSinusoidalBodyForce( int direction, const std::vector< double >& lengthsByL )
  {
    const double L  = 2.0;
    const double b0 = 3.0;
    const double k  = M_PI / L;
    const double C  = modulus( direction );

    std::cout << "\nSinusoidal body force, " << problemName( direction )
              << ": stiffness relative to the classical continuum\n"
              << "   l / L   analytical   " << std::setw( 46 ) << std::left << "numerical (16 cells along L)"
              << "relative error of u (8 -> 16 cells)\n";

    Checks checks;
    for ( double lByL : lengthsByL ) {
      const double l         = lByL * L;
      const double amplitude = b0 / ( C * k * k * ( 1 + l * l * k * k ) );
      std::cout << std::right << std::fixed << std::setprecision( 2 ) << std::setw( 8 ) << lByL
                << std::setprecision( 5 ) << std::setw( 13 ) << 1 + l * l * k * k << "   ";

      std::string errors;
      for ( const auto& discretization : discretizations ) {
        double      error[2];
        double      stiffness = 0;
        double      tolerance = 0;
        std::string label;
        for ( int level = 0; level < 2; level++ ) {
          const int  n = 8 << level;
          const auto d = createStrip( discretization, direction, L, n, linearElastic( E, nu, l ) );

          Constraints constraints;
          constraints.suppressComponent( 1, d->nNodes() );
          constraints.addOnComponent( 0, d->vanishingOnLine( direction, 0.0, false ) );
          constraints.addOnComponent( 0, d->vanishingOnLine( direction, L, false ) );

          Eigen::VectorXd f = Eigen::VectorXd::Zero( d->nDof() );
          d->addBodyForce( [&]( const Vec& x ) { return Vec( b0 * std::sin( k * x( direction ) ), 0.0 ); }, f );

          const Solution solution = solve( *d, constraints, f );
          label                   = Marmot::Utilities::MakeString()
                  << d->name() << ", " << problemName( direction ) << " with a sinusoidal body force, l/L = " << lByL;
          tolerance = d->order() == 2 ? 5e-3 : 1e-5;
          checks.require( solution.iterations == 1, label + ": a linear problem takes one iteration" );
          checks.require( energyIsHalfTheWorkOfTheLoads( solution, f ), label + ": energy" );

          error[level] = 0;
          for ( int i = 0; i <= 40; i++ ) {
            const double s = i * L / 40;
            const Vec    u = d->displacement( solution.q, pointOnStrip( d->block, direction, s ) );
            error[level]   = std::max( error[level], std::abs( u( 0 ) - amplitude * std::sin( k * s ) ) / amplitude );
            checks.require( std::abs( u( 1 ) ) < 1e-12 * amplitude, label + ": lateral displacement" );
          }

          stiffness = b0 / ( C * k * k ) /
                      d->displacement( solution.q, pointOnStrip( d->block, direction, 0.5 * L ) )( 0 );
        }
        std::cout << std::fixed << std::setprecision( 5 ) << std::setw( 10 ) << stiffness;
        std::ostringstream s;
        s << std::scientific << std::setprecision( 1 ) << "  " << error[0] << " -> " << error[1];
        errors += s.str();

        checks.require( error[1] < tolerance,
                        Marmot::Utilities::MakeString() << label << ": error of the displacement " << error[1] );
        checks.require( error[1] < error[0] / 3, label + ": the displacement does not converge" );
      }
      std::cout << "      " << errors << "\n";
    }
    checks.throwOnFailure();
  }

  // Boundary layer at a clamped end: u = 0 and u' = 0 at s = 0, and the traction t at s = L (where u'' = 0):
  //
  //   u' = t / C ( 1 - cosh( ( L - s ) / l ) / cosh( L / l ) ),      u( L ) = t / C ( L - l tanh( L / l ) ).
  //
  // The strain is suppressed in a layer of width l at the clamped end: the strip is the stiffer the shorter it is,
  // relative to l.
  void testBoundaryLayer( int direction, const std::vector< double >& lengthsByL )
  {
    const double L = 2.0;
    const double t = 5.0;
    const double C = modulus( direction );

    std::cout << "\nBoundary layer at a clamped end, " << problemName( direction )
              << ": displacement of the loaded end relative to the classical continuum\n"
              << "   l / L   analytical   " << std::setw( 46 ) << std::left << "numerical (16 cells along L)"
              << "largest error of the strain / (t/C) (8 -> 16 cells)\n";

    Checks checks;
    for ( double lByL : lengthsByL ) {
      const double l      = lByL * L;
      const double uL     = t / C * ( L - l * std::tanh( L / l ) );
      const auto   strain = [&]( double s ) { return t / C * ( 1 - std::cosh( ( L - s ) / l ) / std::cosh( L / l ) ); };
      std::cout << std::right << std::fixed << std::setprecision( 2 ) << std::setw( 8 ) << lByL
                << std::setprecision( 5 ) << std::setw( 13 ) << uL * C / ( t * L ) << "   ";

      std::string errors;
      for ( const auto& discretization : discretizations ) {
        double      error[2];
        double      uLNumerical = 0;
        bool        quadratic   = true;
        std::string label;
        for ( int level = 0; level < 2; level++ ) {
          const int  n = 8 << level;
          const auto d = createStrip( discretization, direction, L, n, linearElastic( E, nu, l ) );

          Constraints constraints;
          constraints.suppressComponent( 1, d->nNodes() );
          constraints.addOnComponent( 0, d->vanishingOnLine( direction, 0.0, false ) );
          constraints.addOnComponent( 0, d->vanishingOnLine( direction, 0.0, true ) );

          Eigen::VectorXd f = Eigen::VectorXd::Zero( d->nDof() );
          addLineTraction(
            *d, direction, L, [&]( const Vec& ) { return Vec( t, 0.0 ); }, f );

          const Solution solution = solve( *d, constraints, f );
          label                   = Marmot::Utilities::MakeString()
                  << d->name() << ", " << problemName( direction ) << " with a boundary layer, l/L = " << lByL;
          quadratic = d->order() == 2;
          checks.require( solution.iterations == 1, label + ": a linear problem takes one iteration" );
          checks.require( energyIsHalfTheWorkOfTheLoads( solution, f ), label + ": energy" );

          error[level] = 0;
          for ( int i = 0; i <= 80; i++ ) {
            const double          s = i * L / 80;
            const Eigen::Matrix2d H = d->displacementGradient( solution.q, pointOnStrip( d->block, direction, s ) );
            error[level]            = std::max( error[level], std::abs( H( 0, direction ) - strain( s ) ) / ( t / C ) );
          }
          uLNumerical = d->displacement( solution.q, pointOnStrip( d->block, direction, L ) )( 0 );
        }
        std::cout << std::fixed << std::setprecision( 5 ) << std::setw( 10 ) << uLNumerical * C / ( t * L );
        std::ostringstream s;
        s << std::scientific << std::setprecision( 1 ) << "  " << error[0] << " -> " << error[1];
        errors += s.str();

        checks.require( std::abs( uLNumerical - uL ) < ( quadratic ? 3e-3 : 1e-5 ) * uL,
                        Marmot::Utilities::MakeString()
                          << label << ": error of the end displacement " << std::abs( uLNumerical - uL ) / uL );
        checks.require( error[1] < ( quadratic ? 5e-2 : 5e-4 ),
                        Marmot::Utilities::MakeString() << label << ": error of the strain " << error[1] );
        checks.require( error[1] < error[0] / 2, label + ": the strain does not converge" );
      }
      std::cout << "      " << errors << "\n";
    }
    checks.throwOnFailure();
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Size effect in pure bending. A beam of length L and depth H (nu = 0) with the curvature kappa,
  //
  //   u_x = - kappa x ( y - H/2 ),   u_y = 1/2 kappa x^2,
  //
  // has the stress sigma_xx = - E kappa ( y - H/2 ) and the constant double stress Q_xxy = - l^2 E kappa, which is in
  // equilibrium with the tractions sigma_xx on the end and the line forces Q_xxy (per unit thickness) at the two edges
  // of the end, a couple: the bending moment is
  //
  //   M = E ( I + A l^2 ) kappa = E I ( 1 + 12 ( l / H )^2 ) kappa,
  //
  // the bending stiffness increases as the depth of the beam approaches the length l. The curvature for a given
  // moment is to be found, with u_x = 0 at x = 0 and the loads at x = L.
  // ---------------------------------------------------------------------------------------------------------------
  void testPureBending()
  {
    const double L  = 2.0;
    const double H  = 1.0;
    const double M  = 2.0;
    const int    nx = 4;
    const int    ny = 2;
    const double I  = H * H * H / 12;

    std::cout << "\nPure bending: bending stiffness relative to the classical continuum\n"
              << "   H / l   analytical   " << std::setw( 46 ) << std::left << "numerical"
              << "relative error of u\n";

    Checks checks;
    for ( double lByH : { 0.0, 0.05, 0.1, 0.2, 0.5, 1.0 } ) {
      const double l     = lByH * H;
      const double kappa = M / ( E * ( I + H * l * l ) );
      if ( l > 0 )
        std::cout << std::right << std::fixed << std::setprecision( 2 ) << std::setw( 8 ) << 1 / lByH;
      else
        std::cout << std::right << std::setw( 8 ) << "inf";
      std::cout << std::setprecision( 5 ) << std::setw( 13 ) << 1 + 12 * lByH * lByH << "   ";

      std::string errors;
      for ( const auto& discretization : discretizations ) {
        const auto d = discretization.create( Block{ L, H, nx, ny }, linearElastic( E, 0.0, l ) );

        Constraints constraints;
        constraints.addOnComponent( 0, d->vanishingOnLine( 0, 0.0, false ) );
        Eigen::VectorXd N;
        Eigen::MatrixXd dN;
        d->shapeFunctions( Vec( 0.0, 0.5 * H ), N, dN );
        constraints.addOnComponent( 1, { N } );

        Eigen::VectorXd f = Eigen::VectorXd::Zero( d->nDof() );
        addLineTraction(
          *d, 0, L, [&]( const Vec& x ) { return Vec( -E * kappa * ( x( 1 ) - 0.5 * H ), 0.0 ); }, f );
        addPointForce( *d, Vec( L, H ), Vec( -l * l * E * kappa, 0.0 ), f );
        addPointForce( *d, Vec( L, 0 ), Vec( l * l * E * kappa, 0.0 ), f );

        const Solution    solution = solve( *d, constraints, f );
        const std::string label    = Marmot::Utilities::MakeString() << d->name() << ", pure bending, l/H = " << lByH;
        checks.require( solution.iterations == 1, label + ": a linear problem takes one iteration" );
        checks.require( energyIsHalfTheWorkOfTheLoads( solution, f ), label + ": energy" );

        double error = 0;
        for ( int i = 0; i <= 8; i++ )
          for ( int j = 0; j <= 4; j++ ) {
            const Vec x( i * L / 8, j * H / 4 );
            const Vec u( -kappa * x( 0 ) * ( x( 1 ) - 0.5 * H ), 0.5 * kappa * x( 0 ) * x( 0 ) );
            error = std::max( error, ( d->displacement( solution.q, x ) - u ).norm() / ( 0.5 * kappa * L * L ) );
          }
        const double deflection = d->displacement( solution.q, Vec( L, 0.5 * H ) )( 1 );
        const double stiffness  = M * L * L / ( 2 * E * I ) / deflection;

        std::cout << std::fixed << std::setprecision( 5 ) << std::setw( 10 ) << stiffness;
        std::ostringstream s;
        s << std::scientific << std::setprecision( 1 ) << "  " << error;
        errors += s.str();

        // the solution is in the solution space: only the quadrature of the RKPM is left as a source of error
        const double tolerance = d->integratesPolynomialsExactly() ? 1e-10 : 1e-3;
        checks.require( error < tolerance,
                        Marmot::Utilities::MakeString() << label << ": error of the displacement " << error );
        // the energy is half the work of the moment on the rotation of the end
        checks.require( std::abs( solution.energy - 0.5 * M * kappa * L ) < tolerance * solution.energy,
                        label + ": bending energy" );
      }
      std::cout << "                " << errors << "\n";
    }
    checks.throwOnFailure();
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Finite strains: the one-dimensional problems with StrainGradientHyperelasticity,
  //
  //   W = G/2 ( I1bar - 3 ) + K/8 ( J - 1/J )^2 + 1/2 l^2 E_IJ,M C_IJKL E_KL,M      (E: the Green-Lagrange strain).
  //
  // With the strain g = u' (bar: the stretch is 1 + g, shear layer: g is the amount of shear), the energy per unit
  // cross section is int ( w( g ) + 1/2 a( g ) g'^2 ) ds with
  //
  //   bar:           w = G/2 ( s^(4/3) + 2 s^(-2/3) - 3 ) + K/8 ( s - 1/s )^2,    a = l^2 ( lambda + 2 mu ) s^2,
  //   shear layer:   w = G/2 g^2,                                                a = l^2 ( mu + ( lambda + 2 mu ) g^2
  //   ),
  //
  // where s = 1 + g: the strain gradient stiffness a depends on the strain, and with it the width of a boundary layer.
  //
  // StrainGradientFiniteStrainVonMises in its elastic range has the same strain gradient part and the logarithmic
  // (Hencky) elastic law W = 1/2 eps : C : eps, eps = 1/2 ln( F F^T ):
  //
  //   bar:           w = 1/2 ( lambda + 2 mu ) ln( s )^2,      shear layer:   w = 2 mu asinh( g / 2 )^2,
  //
  // (in simple shear, the principal logarithmic strains are +- asinh( g / 2 )).
  // ---------------------------------------------------------------------------------------------------------------

  struct FiniteStrainStrip {
    int    direction;
    double l;
    bool   hencky = false; // the Hencky law instead of the neo-Hooke one

    const double K      = E / ( 3 * ( 1 - 2 * nu ) );
    const double G      = E / ( 2 * ( 1 + nu ) );
    const double lambda = K - 2 * G / 3;

    double w( double g ) const
    {
      if ( hencky )
        return direction == 1 ? 2 * G * std::pow( std::asinh( 0.5 * g ), 2 )
                              : 0.5 * ( lambda + 2 * G ) * std::pow( std::log( 1 + g ), 2 );
      if ( direction == 1 )
        return 0.5 * G * g * g;
      const double s = 1 + g;
      const double c = std::cbrt( s );
      return 0.5 * G * ( s * c + 2 / ( c * c ) - 3 ) + K / 8 * ( s - 1 / s ) * ( s - 1 / s );
    }

    // the stress dw/dg (the first Piola-Kirchhoff stress of the classical continuum)
    double dw( double g ) const
    {
      if ( hencky )
        return direction == 1 ? 2 * G * std::asinh( 0.5 * g ) / std::sqrt( 1 + 0.25 * g * g )
                              : ( lambda + 2 * G ) * std::log( 1 + g ) / ( 1 + g );
      if ( direction == 1 )
        return G * g;
      const double s = 1 + g;
      const double c = std::cbrt( s );
      return 2 * G / 3 * ( c - 1 / ( s * c * c ) ) + K / 4 * ( s - 1 / ( s * s * s ) );
    }

    double a( double g ) const
    {
      return l * l * ( direction == 1 ? G + ( lambda + 2 * G ) * g * g : ( lambda + 2 * G ) * ( 1 + g ) * ( 1 + g ) );
    }

    double da( double g ) const { return 2 * l * l * ( lambda + 2 * G ) * ( direction == 1 ? g : 1 + g ); }
  };

  // The boundary layer at a clamped end at finite strain: u = 0 and g = 0 at s = 0, and the dead load t (per unit
  // undeformed cross section) at s = L, where g' = 0. The Euler-Lagrange equation of the energy with the potential
  // - t int g ds of the load,
  //
  //   a g'' = dw/dg - t - 1/2 da/dg g'^2,
  //
  // is integrated from the loaded end with the classical Runge-Kutta method; the strain g( L ) there, between zero and
  // the strain of the classical continuum, is found by bisection such that g( 0 ) = 0 (shooting).
  struct BoundaryLayer {
    static constexpr int nIntervals = 800;

    std::vector< double > strain;              // at s_i = i L / nIntervals
    double                endDisplacement;     // u( L )
    double                energy;              // the elastic energy per unit cross section
    double                firstIntegralDefect; // of 1/2 a g'^2 - w + t g = const, relative to t g( L )
  };

  BoundaryLayer finiteStrainBoundaryLayer( const FiniteStrainStrip& strip, double L, double classicalStrain )
  {
    using State = Eigen::Vector4d; // g, dg/dr, int g dr, energy, as functions of the distance r from the loaded end

    const double t    = strip.dw( classicalStrain );
    const double sign = classicalStrain > 0 ? 1.0 : -1.0;
    const double h    = L / BoundaryLayer::nIntervals;

    const auto rate = [&]( const State& y ) {
      return State( y( 1 ),
                    ( strip.dw( y( 0 ) ) - t - 0.5 * strip.da( y( 0 ) ) * y( 1 ) * y( 1 ) ) / strip.a( y( 0 ) ),
                    y( 0 ),
                    strip.w( y( 0 ) ) + 0.5 * strip.a( y( 0 ) ) * y( 1 ) * y( 1 ) );
    };

    // integrates from the loaded end; false if the strain changes its sign before the clamped end is reached
    const auto integrate = [&]( double strainAtLoadedEnd, BoundaryLayer& layer ) {
      State y( strainAtLoadedEnd, 0.0, 0.0, 0.0 );
      layer.strain.assign( BoundaryLayer::nIntervals + 1, 0.0 );
      layer.strain.back() = strainAtLoadedEnd;
      for ( int i = 1; i <= BoundaryLayer::nIntervals; i++ ) {
        const State k1 = rate( y );
        const State k2 = rate( y + 0.5 * h * k1 );
        const State k3 = rate( y + 0.5 * h * k2 );
        const State k4 = rate( y + h * k3 );
        y += h / 6 * ( k1 + 2 * k2 + 2 * k3 + k4 );
        if ( sign * y( 0 ) < 0 )
          return false;
        layer.strain[BoundaryLayer::nIntervals - i] = y( 0 );
      }
      layer.endDisplacement     = y( 2 );
      layer.energy              = y( 3 );
      layer.firstIntegralDefect = std::abs( 0.5 * strip.a( y( 0 ) ) * y( 1 ) * y( 1 ) - strip.w( y( 0 ) ) + t * y( 0 ) +
                                            strip.w( strainAtLoadedEnd ) - t * strainAtLoadedEnd ) /
                                  std::abs( t * strainAtLoadedEnd );
      return true;
    };

    // bisection down to two neighbouring numbers
    BoundaryLayer layer;
    double        tooSmall = 0, tooLarge = classicalStrain;
    for ( double trial = 0.5 * classicalStrain; trial != tooSmall && trial != tooLarge;
          trial        = 0.5 * ( tooSmall + tooLarge ) )
      ( integrate( trial, layer ) ? tooLarge : tooSmall ) = trial;
    integrate( tooLarge, layer );
    return layer;
  }

  // The reference solution is itself verified: by its first integral, and for a small load by the analytical solution
  // of the linear problem.
  void testFiniteStrainReferenceSolution()
  {
    const double L = 2.0;

    Checks checks;
    for ( int direction : { 0, 1 } )
      for ( double lByL : { 0.1, 1.0 } ) {
        const double            l = lByL * L;
        const FiniteStrainStrip strip{ direction, l };
        const std::string       label = Marmot::Utilities::MakeString()
                                  << "reference solution of the " << problemName( direction ) << ", l/L = " << lByL;

        for ( double classicalStrain : { 1e-6, -1e-6 } ) {
          const BoundaryLayer layer = finiteStrainBoundaryLayer( strip, L, classicalStrain );
          const double        uL    = classicalStrain * ( L - l * std::tanh( L / l ) );
          checks.require( std::abs( layer.endDisplacement - uL ) < 1e-5 * std::abs( uL ), label + ": small load" );
        }

        for ( double classicalStrain : { 0.5, -0.3 } ) {
          const BoundaryLayer layer = finiteStrainBoundaryLayer( strip, L, classicalStrain );
          checks.require( std::abs( layer.strain.front() ) < 1e-5 * std::abs( classicalStrain ),
                          label + ": strain at the clamped end" );
          checks.require( layer.firstIntegralDefect < 1e-8,
                          Marmot::Utilities::MakeString()
                            << label << ": first integral, defect " << layer.firstIntegralDefect );
        }
      }
    checks.throwOnFailure();
  }

  // The boundary layer at a clamped end, with the load t = dw/dg( classical strain ) that strains the classical
  // continuum by the given amount. In simple shear, the hyperelastic layer is not free of normal stresses on its
  // lateral faces (P_xx = - G g^2 / 3): the layer extends infinitely, u_x does not depend on x.
  //
  // The load is applied at once, and nothing is accepted: the dofs are the total displacements (a total Lagrangian
  // solution).
  void testFiniteStrainBoundaryLayer( int                          direction,
                                      double                       classicalStrain,
                                      const std::vector< double >& lengthsByL,
                                      bool                         hencky = false )
  {
    const double L      = 2.0;
    const int    nCells = 16;

    std::cout << "\nBoundary layer at a clamped end at finite strain, "
              << ( hencky ? "StrainGradientFiniteStrainVonMises in its elastic range, " : "" )
              << problemName( direction ) << " with the strain " << std::defaultfloat << classicalStrain
              << " of the classical continuum: displacement of the loaded end relative to the classical continuum\n"
              << "   l / L   small strains   reference   " << std::setw( 46 ) << std::left
              << "numerical (" + std::to_string( nCells ) + " cells along L)"
              << "largest error of the strain / classical strain\n";

    Checks checks;
    for ( double lByL : lengthsByL ) {
      const double            l = lByL * L;
      const FiniteStrainStrip strip{ direction, l, hencky };
      const double            t         = strip.dw( classicalStrain );
      const BoundaryLayer     reference = finiteStrainBoundaryLayer( strip, L, classicalStrain );
      std::cout << std::right << std::fixed << std::setprecision( 2 ) << std::setw( 8 ) << lByL
                << std::setprecision( 5 ) << std::setw( 16 ) << 1 - lByL * std::tanh( 1 / lByL ) << std::setw( 12 )
                << reference.endDisplacement / ( classicalStrain * L ) << "   ";

      std::string errors;
      for ( const auto& discretization : discretizations ) {
        const auto d = createStrip( discretization,
                                    direction,
                                    L,
                                    nCells,
                                    hencky ? finiteStrainVonMisesElastic( E, nu, l ) : hyperelastic( E, nu, l ) );

        Constraints constraints;
        constraints.suppressComponent( 1, d->nNodes() );
        constraints.addOnComponent( 0, d->vanishingOnLine( direction, 0.0, false ) );
        constraints.addOnComponent( 0, d->vanishingOnLine( direction, 0.0, true ) );
        if ( direction == 1 )
          constraints.makeIndependentOf( 0, 0, d->nodeGrid() );

        Eigen::VectorXd f = Eigen::VectorXd::Zero( d->nDof() );
        addLineTraction(
          *d, direction, L, [&]( const Vec& ) { return Vec( t, 0.0 ); }, f );

        const Solution    solution = solve( *d, constraints, f );
        const std::string label    = Marmot::Utilities::MakeString()
                                  << d->name() << ", " << problemName( direction )
                                  << " with a boundary layer at the strain " << classicalStrain << ", l/L = " << lByL;

        double error = 0;
        for ( int i = 0; i <= 80; i++ ) {
          const double          s = i * L / 80;
          const Eigen::Matrix2d H = d->displacementGradient( solution.q, pointOnStrip( d->block, direction, s ) );
          error                   = std::max( error,
                            std::abs( H( 0, direction ) - reference.strain[i * ( BoundaryLayer::nIntervals / 80 )] ) /
                              std::abs( classicalStrain ) );
        }
        const double uL            = d->displacement( solution.q, pointOnStrip( d->block, direction, L ) )( 0 );
        const double errorOfUL     = std::abs( uL / reference.endDisplacement - 1 );
        const double width         = direction == 0 ? d->block.H : d->block.L;
        const double errorOfEnergy = std::abs( solution.energy / ( reference.energy * width ) - 1 );

        std::cout << std::fixed << std::setprecision( 5 ) << std::setw( 10 ) << uL / ( classicalStrain * L );
        std::ostringstream s;
        s << std::scientific << std::setprecision( 1 ) << "  " << error;
        errors += s.str();

        const bool quadratic = d->order() == 2;
        checks.require( errorOfUL < ( quadratic ? 5e-3 : 2e-5 ),
                        Marmot::Utilities::MakeString() << label << ": error of the end displacement " << errorOfUL );
        checks.require( errorOfEnergy < ( quadratic ? 6e-3 : 2e-5 ),
                        Marmot::Utilities::MakeString() << label << ": error of the energy " << errorOfEnergy );
        checks.require( error < ( quadratic ? 5e-2 : 1e-3 ),
                        Marmot::Utilities::MakeString() << label << ": error of the strain " << error );
        // with the consistent tangent
        checks.require( solution.iterations <= 7,
                        Marmot::Utilities::MakeString() << label << ": " << solution.iterations << " iterations" );
      }
      std::cout << "      " << errors << "\n";
    }
    checks.throwOnFailure();
  }

  // The bar again, in an updated Lagrangian solution: the load is applied in steps, each of which is accepted. Then
  // the dofs are the displacement increments from the accepted configuration, the material points of the MPM move
  // through the grid (and are no longer the Gauss points of its cells), the particles and the kernels of the RKPM move
  // with the material, and the dead load acts on the moving end of the bar.
  void testFiniteStrainBoundaryLayerInSteps()
  {
    const double L               = 2.0;
    const double lByL            = 0.2;
    const double classicalStrain = 0.2;
    const int    nCells          = 16;
    const int    nLoadSteps      = 3;

    const FiniteStrainStrip strip{ 0, lByL * L };
    const double            t         = strip.dw( classicalStrain );
    const BoundaryLayer     reference = finiteStrainBoundaryLayer( strip, L, classicalStrain );

    std::cout << "\nBoundary layer at a clamped end at finite strain, bar with the strain " << std::defaultfloat
              << classicalStrain << " of the classical continuum and l / L = " << lByL
              << ", updated Lagrangian solution in " << nLoadSteps
              << " steps: displacement of the loaded end relative to the classical continuum\n"
              << "   reference   " << std::setw( 39 ) << std::left
              << "numerical (" + std::to_string( nCells ) + " cells along L)"
              << "relative error of the elastic energy\n"
              << std::right << std::fixed << std::setprecision( 5 ) << std::setw( 12 )
              << reference.endDisplacement / ( classicalStrain * L ) << "   ";

    // the supports of the kernels of the RKPM do not deform with the material: they are larger here, such that enough
    // kernels still cover the stretched end of the bar
    const std::vector< DiscretizationFactory > discretizationsForStretching = {
      { []( const Block& b, const Material& m ) { return std::make_unique< RKPM >( b, m, 3.0 ); },
        discretizations[0].cellsAcrossStrip },
      discretizations[1],
      discretizations[2],
    };

    Checks      checks;
    std::string errors;
    for ( const auto& discretization : discretizationsForStretching ) {
      Block block    = stripBlock( 0, L, nCells, discretization.cellsAcrossStrip );
      block.nxBeyond = 4;
      const auto d   = discretization.create( block, hyperelastic( E, nu, strip.l ) );

      // the material points of the loaded end, with their lengths
      const GaussRule    gauss = gaussLegendre( 5 );
      std::vector< Vec > end;
      for ( double point : gauss.points )
        end.push_back( Vec( L, point * block.H ) );

      Solution solution;
      for ( int step = 1; step <= nLoadSteps; step++ ) {
        Constraints constraints;
        constraints.suppressComponent( 1, d->nNodes() );
        constraints.addOnComponent( 0, d->vanishingOnLine( 0, 0.0, false ) );
        constraints.addOnComponent( 0, d->vanishingOnLine( 0, 0.0, true ) );
        constraints.fixNodes( d->nodesWithoutMaterial(), d->nNodes() );

        Eigen::VectorXd f = Eigen::VectorXd::Zero( d->nDof() );
        for ( size_t g = 0; g < end.size(); g++ )
          addPointForce( *d, end[g], Vec( t * step / nLoadSteps * gauss.weights[g] * block.H, 0.0 ), f );

        solution = solve( *d, constraints, f );
        for ( auto& x : end )
          x += d->displacement( solution.q, x );
        d->acceptState( solution.q );
      }

      double uL = 0;
      for ( size_t g = 0; g < end.size(); g++ )
        uL += gauss.weights[g] * ( end[g]( 0 ) - L );
      const double errorOfUL     = std::abs( uL / reference.endDisplacement - 1 );
      const double errorOfEnergy = std::abs( solution.energy / ( reference.energy * block.H ) - 1 );
      std::cout << std::fixed << std::setprecision( 5 ) << std::setw( 10 ) << uL / ( classicalStrain * L );
      std::ostringstream s;
      s << std::scientific << std::setprecision( 1 ) << "  " << errorOfEnergy;
      errors += s.str();

      // the integration with moved material points is less accurate than the one with Gauss points
      const std::string label     = d->name() + ", bar with a boundary layer, updated Lagrangian solution";
      const double      tolerance = d->order() == 2 ? 1e-2 : 1e-4;
      checks.require( errorOfUL < tolerance,
                      Marmot::Utilities::MakeString() << label << ": error of the end displacement " << errorOfUL );
      checks.require( errorOfEnergy < tolerance,
                      Marmot::Utilities::MakeString() << label << ": error of the energy " << errorOfEnergy );
    }
    std::cout << "         " << errors << "\n";
    checks.throwOnFailure();
  }

} // namespace

int main()
{
  std::cout << "Columns: RKPM, MPM on a B-spline grid of order 2, MPM on a B-spline grid of order 3\n";

  std::vector< std::function< void() > > tests = {
    []() {
      testSinusoidalBodyForce( 0, { 0.0, 0.1, 0.2, 0.5 } );
    },
    []() { testSinusoidalBodyForce( 1, { 0.2 } ); },
    []() {
      testBoundaryLayer( 0, { 0.2, 0.5, 1.0 } );
    },
    []() { testBoundaryLayer( 1, { 0.2 } ); },
    []() { testPureBending(); },
    []() { testFiniteStrainReferenceSolution(); },
    []() {
      testFiniteStrainBoundaryLayer( 0, 0.5, { 0.2, 0.5, 1.0 } );
    },
    []() { testFiniteStrainBoundaryLayer( 0, -0.3, { 0.2 } ); },
    []() { testFiniteStrainBoundaryLayer( 1, 1.0, { 0.2 } ); },
    []() {
      testFiniteStrainBoundaryLayer( 0, 0.5, { 0.2, 0.5, 1.0 }, true );
    },
    []() { testFiniteStrainBoundaryLayer( 0, -0.3, { 0.2 }, true ); },
    []() { testFiniteStrainBoundaryLayer( 1, 1.0, { 0.2 }, true ); },
    []() { testFiniteStrainBoundaryLayerInSteps(); },
  };

  executeTestsAndCollectExceptions( tests );
  return 0;
}
