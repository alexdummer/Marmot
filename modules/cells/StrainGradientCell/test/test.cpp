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
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotMPMLibrary.h"
#include "Marmot/MarmotMaterialPoint.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientCell.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <tuple>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;

namespace {

  // STRAINGRADIENTLINEARELASTIC: E, nu, l, rho
  const double          E        = 1000.;
  const double          nu       = 0.3;
  const double          length   = 0.4;
  const double          density  = 2.0;
  std::vector< double > matProps = { E, nu, length, density };
  const double          lambda   = E * nu / ( ( 1 + nu ) * ( 1 - 2 * nu ) );
  const double          mu       = E / ( 2 * ( 1 + nu ) );

  // A B-spline cell of order p: the unit knot span [p, p+1]^nDim of the uniform knot vector 0, 1, ..., 2p+1, with the
  // control points at the Greville abscissae (identity geometry map).
  template < int nDim >
  struct CellGeometry {
    std::string                      name;
    int                              order;
    std::vector< double >            nodes;
    std::vector< double >            knots;
    Eigen::Matrix< double, nDim, 1 > lower, upper;

    explicit CellGeometry( int p, bool mixed = false ) : order( p )
    {
      name = std::string( "StrainGradient/BSpline/" ) + ( nDim == 3 ? "3D/" : "" ) + std::to_string( p ) +
             ( mixed ? "/Mixed" : "" );

      const int             nKnots = 2 * p + 2;
      std::vector< double > z( nKnots );
      for ( int k = 0; k < nKnots; k++ )
        z[k] = k;
      for ( int d = 0; d < nDim; d++ ) // one knot vector per direction
        knots.insert( knots.end(), z.begin(), z.end() );

      std::vector< double > greville( p + 1 );
      for ( int i = 0; i <= p; i++ ) {
        greville[i] = 0;
        for ( int k = 1; k <= p; k++ )
          greville[i] += z[i + k] / p;
      }
      const int nN = p + 1;
      for ( int r = 0; r < ( nDim == 3 ? nN : 1 ); r++ )
        for ( int q = 0; q < nN; q++ )
          for ( int pp = 0; pp < nN; pp++ ) {
            nodes.push_back( greville[pp] );
            nodes.push_back( greville[q] );
            if constexpr ( nDim == 3 )
              nodes.push_back( greville[r] );
          }
      lower.setConstant( p );
      upper.setConstant( p + 1 );
    }

    int nNodes() const { return static_cast< int >( nodes.size() ) / nDim; }

    // the vertices of the knot span, vertex v = sum_d i_d 2^d at the corner with the indices i_d
    Eigen::Matrix< double, nDim, 1 > vertex( int v ) const
    {
      Eigen::Matrix< double, nDim, 1 > x;
      for ( int d = 0; d < nDim; d++ )
        x( d ) = ( v >> d ) & 1 ? upper( d ) : lower( d );
      return x;
    }

    Eigen::Matrix< double, nDim, 1 > node( int A ) const
    {
      return Eigen::Map< const Eigen::Matrix< double, nDim, 1 > >( &nodes[A * nDim] );
    }
  };

  // one cell with 2^nDim material points, as the host drives it
  template < int nDim >
  struct Setup {
    using Vec = Eigen::Matrix< double, nDim, 1 >;

    std::unique_ptr< Marmot::Discretizations::Cells::Cell >                                  cell;
    std::vector< std::unique_ptr< Marmot::Discretizations::MaterialPoints::MaterialPoint > > mps;
    std::vector< Vec >                                                                       mpCoordinates;
    std::vector< std::vector< double > >                                                     stateVars;
    Marmot::Discretizations::MaterialSection section{ "STRAINGRADIENTLINEARELASTIC",
                                                      matProps.data(),
                                                      static_cast< int >( matProps.size() ) };
    int                                      nDof;
    double                                   mpVolume;

    explicit Setup( const CellGeometry< nDim >& g )
    {
      cell.reset( Marmot::Registry::CellFactory::createBSplineCell( g.name,
                                                                    1,
                                                                    g.nodes.data(),
                                                                    static_cast< int >( g.nodes.size() ),
                                                                    g.knots.data(),
                                                                    static_cast< int >( g.knots.size() ) ) );
      nDof     = cell->getNDofPerCell();
      mpVolume = ( g.upper - g.lower ).prod() / std::pow( 2, nDim );

      int label = 1;
      for ( int k = 0; k < ( 1 << nDim ); k++ ) {
        Vec x;
        for ( int d = 0; d < nDim; d++ )
          x[d] = g.lower[d] + ( ( k >> d ) & 1 ? 0.7 : 0.2 ) * ( g.upper[d] - g.lower[d] );
        mpCoordinates.push_back( x );
        mps.emplace_back( Marmot::Registry::MaterialPointFactory::createMaterialPoint( nDim == 2
                                                                                         ? "StrainGradient/PlaneStrain"
                                                                                         : "StrainGradient/3D",
                                                                                       label++,
                                                                                       x.data(),
                                                                                       nDim,
                                                                                       mpVolume ) );
      }

      for ( auto& mp : mps ) {
        mp->assignMaterial( section );
        stateVars.emplace_back( mp->getNumberOfRequiredStateVars(), 0.0 );
        mp->assignStateVars( stateVars.back().data(), static_cast< int >( stateVars.back().size() ) );
        mp->initializeYourself();
      }
      assign();
    }

    void assign()
    {
      std::vector< Marmot::Discretizations::MaterialPoints::MaterialPoint* > raw;
      for ( auto& mp : mps )
        raw.push_back( mp.get() );
      cell->assignMaterialPoints( raw );
    }

    // one MPM increment: reset the increment, interpolate, compute the points, assemble
    std::pair< Eigen::VectorXd, Eigen::MatrixXd > kernels( const Eigen::VectorXd& dQ )
    {
      for ( auto& mp : mps )
        mp->prepareYourself( 1.0, 1.0 );
      cell->interpolateFieldsToMaterialPoints( dQ.data() );
      for ( auto& mp : mps )
        mp->computeYourself( 1.0, 1.0 );

      Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof, nDof );
      cell->computeMaterialPointKernels( dQ.data(), P.data(), K.data(), 1.0, 1.0 );
      return { P, K };
    }

    // evaluate without committing: the state is restored afterwards
    std::pair< Eigen::VectorXd, Eigen::MatrixXd > trial( const Eigen::VectorXd& dQ )
    {
      const auto backup = stateVars;
      auto       result = kernels( dQ );
      stateVars         = backup;
      return result;
    }

    // the elastic energy of the material points for a trial increment
    double trialEnergy( const Eigen::VectorXd& dQ )
    {
      const auto backup = stateVars;
      kernels( dQ );
      double energy = 0;
      for ( auto& mp : mps )
        energy += mp->getStateView( "elastic energy density" ).stateLocation[0] * mpVolume;
      stateVars = backup;
      return energy;
    }

    // accept the increment; the material points have moved in the (reset) grid
    void accept( const Eigen::VectorXd& dQ )
    {
      kernels( dQ );
      for ( auto& mp : mps )
        mp->acceptStateAndPosition();
      assign();
    }
  };

  Eigen::VectorXd increment( int nDof, double scale )
  {
    Eigen::VectorXd dQ( nDof );
    for ( int i = 0; i < nDof; i++ )
      dQ[i] = scale * std::sin( 1.7 * ( i + 1 ) );
    return dQ;
  }

  // The directions for the finite-difference checks: all unit vectors up to 64 dofs (the full Jacobian), beyond that
  // eight fixed random directions, which a wrong tangent fails with probability one.
  Eigen::MatrixXd directions( int n )
  {
    if ( n <= 64 )
      return Eigen::MatrixXd::Identity( n, n );
    std::mt19937                             rng( 1 );
    std::uniform_real_distribution< double > uniform( -1.0, 1.0 );
    Eigen::MatrixXd                          D( n, 8 );
    for ( int k = 0; k < D.cols(); k++ ) {
      for ( int j = 0; j < n; j++ )
        D( j, k ) = uniform( rng );
      D.col( k ).normalize();
    }
    return D;
  }

  template < typename Function >
  Eigen::MatrixXd centralDifferencesAlong( const Function& f, const Eigen::VectorXd& Q0, const Eigen::MatrixXd& D )
  {
    const double    h = 1e-5;
    Eigen::MatrixXd dF( f( Q0 ).size(), D.cols() );
    for ( int j = 0; j < D.cols(); j++ )
      dF.col( j ) = ( f( Q0 + h * D.col( j ) ) - f( Q0 - h * D.col( j ) ) ) / ( 2 * h );
    return dF;
  }

  // a quadratic displacement field u_i = a_i + B_iJ X_J + 1/2 C_iJK X_J X_K
  template < int nDim >
  struct QuadraticField {
    Eigen::Matrix< double, nDim, 1 >           a;
    Eigen::Matrix< double, nDim, nDim >        B;
    Eigen::Matrix< double, nDim, nDim * nDim > C; // C( i, J * nDim + K ), symmetric in J and K

    explicit QuadraticField( double scale )
    {
      for ( int i = 0; i < nDim; i++ ) {
        a( i ) = scale * ( 0.3 + 0.2 * i );
        for ( int J = 0; J < nDim; J++ ) {
          B( i, J ) = scale * std::sin( 1.3 * i + 2.1 * J + 0.4 );
          for ( int K = 0; K < nDim; K++ )
            C( i, J * nDim + K ) = scale * 0.5 * std::cos( 0.9 * i + 1.1 * ( J + K ) + 0.6 * J * K + 0.2 );
        }
      }
    }

    Eigen::Matrix< double, nDim, 1 > operator()( const Eigen::Matrix< double, nDim, 1 >& X ) const
    {
      Eigen::Matrix< double, nDim, 1 > u = a + B * X;
      for ( int i = 0; i < nDim; i++ )
        for ( int J = 0; J < nDim; J++ )
          for ( int K = 0; K < nDim; K++ )
            u( i ) += 0.5 * C( i, J * nDim + K ) * X( J ) * X( K );
      return u;
    }

    Eigen::Matrix< double, nDim, nDim > gradient( const Eigen::Matrix< double, nDim, 1 >& X ) const
    {
      Eigen::Matrix< double, nDim, nDim > H = B;
      for ( int i = 0; i < nDim; i++ )
        for ( int J = 0; J < nDim; J++ )
          for ( int K = 0; K < nDim; K++ )
            H( i, J ) += C( i, J * nDim + K ) * X( K );
      return H;
    }
  };

  // The control point values that make the B-spline cell reproduce a field on the knot span: the least-squares fit
  // of the values at a tensor grid of sample points (exact for a field in the spline space, i.e. a polynomial of
  // degree <= p per direction).
  template < int nDim, typename Field >
  Eigen::VectorXd controlPointValues( const Setup< nDim >& s, const CellGeometry< nDim >& g, const Field& field )
  {
    const int nNodes   = g.nNodes();
    const int nSamples = g.order + 2;
    const int nPoints  = static_cast< int >( std::pow( nSamples, nDim ) );

    Eigen::MatrixXd N( nPoints, nNodes );
    Eigen::MatrixXd U( nPoints, nDim );
    for ( int point = 0; point < nPoints; point++ ) {
      Eigen::Matrix< double, nDim, 1 > X;
      for ( int d = 0, rest = point; d < nDim; d++, rest /= nSamples )
        X( d ) = g.lower( d ) + ( 0.5 + rest % nSamples ) / nSamples * ( g.upper( d ) - g.lower( d ) );
      Eigen::VectorXd row( nNodes );
      s.cell->getInterpolationVector( row.data(), X.data() );
      N.row( point ) = row.transpose();
      U.row( point ) = field( X ).transpose();
    }
    const Eigen::MatrixXd q = N.colPivHouseholderQr().solve( U ); // nNodes x nDim

    Eigen::VectorXd Q( nNodes * nDim );
    for ( int A = 0; A < nNodes; A++ )
      for ( int i = 0; i < nDim; i++ )
        Q( A * nDim + i ) = q( A, i );
    return Q;
  }

  template < int nDim >
  void testInterface( int order )
  {
    const CellGeometry< nDim > g( order );
    Setup< nDim >              s( g );

    const int nNodes = static_cast< int >( std::pow( order + 1, nDim ) );
    throwExceptionOnFailure( s.cell->getNNodes() == nNodes && s.nDof == nDim * nNodes, g.name + ": layout" );
    for ( const auto& f : s.cell->getNodeFields() )
      throwExceptionOnFailure( f == std::vector< std::string >{ "displacement" }, g.name + ": node fields" );
    throwExceptionOnFailure( static_cast< int >( s.cell->getDofIndicesPermutationPattern().size() ) == s.nDof,
                             g.name + ": permutation pattern" );

    using Vec         = Eigen::Matrix< double, nDim, 1 >;
    const Vec inside  = g.lower + 0.37 * ( g.upper - g.lower );
    const Vec outside = g.upper + 0.1 * Vec::Ones();
    throwExceptionOnFailure( s.cell->isCoordinateInCell( inside.data() ) &&
                               !s.cell->isCoordinateInCell( outside.data() ),
                             g.name + ": coordinate in cell" );
    Vec lo, hi;
    s.cell->getBoundingBox( lo.data(), hi.data() );
    throwExceptionOnFailure( ( lo - g.lower ).norm() < 1e-14 && ( hi - g.upper ).norm() < 1e-14,
                             g.name + ": bounding box" );

    // partition of unity and linear precision of the interpolation vector
    Eigen::VectorXd N( nNodes );
    s.cell->getInterpolationVector( N.data(), inside.data() );
    Vec x = Vec::Zero();
    for ( int A = 0; A < nNodes; A++ )
      x += N( A ) * g.node( A );
    throwExceptionOnFailure( checkIfEqual( N.sum(), 1.0, 1e-13 ), g.name + ": partition of unity" );
    throwExceptionOnFailure( checkIfEqual< double >( x, inside, 1e-13 ), g.name + ": linear precision" );

    // loads
    throwExceptionOnFailure( s.cell->getSupportedDistributedLoadTypes().empty(), g.name + ": no distributed loads" );
    const auto throwsInvalidArgument = []( const std::function< void() >& f ) {
      try {
        f();
      }
      catch ( const std::invalid_argument& ) {
        return true;
      }
      return false;
    };
    Eigen::VectorXd P    = Eigen::VectorXd::Zero( s.nDof );
    Eigen::MatrixXd K    = Eigen::MatrixXd::Zero( s.nDof, s.nDof );
    const double    b[3] = { 1.5, -2.0, 0.7 };
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&]() { s.cell->computeDistributedLoad( 0, 1, 1, b, P.data(), K.data(), 1.0, 1.0 ); } ),
                             g.name + ": a distributed load must throw" );
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&]() { s.cell->computeBodyLoad( 99, b, P.data(), K.data(), 1.0, 1.0 ); } ),
                             g.name + ": an unknown body load must throw" );

    // body force per unit undeformed volume: the nodal loads sum to -b V0; a dead load has no tangent
    s.cell->computeBodyLoad( s.cell->getSupportedBodyLoadTypes().at( "BODYFORCE" ), b, P.data(), K.data(), 1.0, 1.0 );
    const double V0 = s.mpVolume * static_cast< double >( s.mps.size() );
    for ( int i = 0; i < nDim; i++ ) {
      double sum = 0;
      for ( int A = 0; A < nNodes; A++ )
        sum += P[A * nDim + i];
      throwExceptionOnFailure( checkIfEqual( sum, -b[i] * V0, 1e-12 ), g.name + ": body force resultant" );
    }
    throwExceptionOnFailure( K.norm() == 0.0, g.name + ": a dead body load has no tangent" );

    // mass: the consistent mass matrix is symmetric, its row sums are the lumped mass, which sums to nDim rho V0
    Eigen::MatrixXd M = Eigen::MatrixXd::Constant( s.nDof, s.nDof, 1e300 );
    Eigen::VectorXd m = Eigen::VectorXd::Constant( s.nDof, 1e300 );
    s.cell->computeConsistentInertia( M.data() );
    s.cell->computeLumpedInertia( m.data() );
    throwExceptionOnFailure( ( M - M.transpose() ).norm() < 1e-14, g.name + ": the mass matrix is symmetric" );
    throwExceptionOnFailure( ( M.rowwise().sum() - m ).norm() < 1e-13, g.name + ": lumped mass" );
    throwExceptionOnFailure( checkIfEqual( m.sum(), nDim * density * V0, 1e-12 ), g.name + ": lumped mass" );

    // a material point of another kind is refused
    const std::unique_ptr< Marmot::Discretizations::MaterialPoints::MaterialPoint > other(
      Marmot::Registry::MaterialPointFactory::createMaterialPoint( nDim == 2 ? "StrainGradient/3D"
                                                                             : "StrainGradient/PlaneStrain",
                                                                   99,
                                                                   inside.data(),
                                                                   nDim,
                                                                   1.0 ) );
    throwExceptionOnFailure( throwsInvalidArgument( [&]() { s.cell->assignMaterialPoints( { other.get() } ); } ),
                             g.name + ": a material point of another dimension must be refused" );
  }

  // The quadratic patch test: the control point values of a quadratic displacement field give the exact deformation
  // gradient and second gradient at the material points, and with them the stress and the double stress of the
  // material, sigma = C : eps, Q_ijk = l^2 C_ijmn eps_mn,k.
  template < int nDim >
  void testQuadraticPatch( int order )
  {
    const CellGeometry< nDim > g( order );
    Setup< nDim >              s( g );

    const QuadraticField< nDim > field( 0.002 ); // small enough for the material points to stay in the cell
    const Eigen::VectorXd        q = controlPointValues( s, g, field );

    Eigen::Matrix< double, nDim, nDim * nDim > Q;
    for ( int K = 0; K < nDim; K++ ) {
      Eigen::Matrix< double, nDim, nDim > dEps;
      for ( int i = 0; i < nDim; i++ )
        for ( int J = 0; J < nDim; J++ )
          dEps( i, J ) = 0.5 * ( field.C( i, J * nDim + K ) + field.C( J, i * nDim + K ) );
      for ( int i = 0; i < nDim; i++ )
        for ( int J = 0; J < nDim; J++ )
          Q( i, J * nDim + K ) = length * length *
                                 ( lambda * dEps.trace() * ( i == J ? 1. : 0. ) + 2 * mu * dEps( i, J ) );
    }

    s.accept( q );
    for ( size_t m = 0; m < s.mps.size(); m++ ) {
      const auto&                               X     = s.mpCoordinates[m];
      const Eigen::Matrix< double, nDim, nDim > H     = field.gradient( X );
      const Eigen::Matrix< double, nDim, nDim > eps   = 0.5 * ( H + H.transpose() );
      const Eigen::Matrix< double, nDim, nDim > sigma = lambda * eps.trace() *
                                                          Eigen::Matrix< double, nDim, nDim >::Identity() +
                                                        2 * mu * eps;

      const double* F  = s.mps[m]->getStateView( "deformation gradient" ).stateLocation;
      const double* G  = s.mps[m]->getStateView( "second deformation gradient" ).stateLocation;
      const double* P_ = s.mps[m]->getStateView( "stress" ).stateLocation;
      const double* Q_ = s.mps[m]->getStateView( "double stress" ).stateLocation;
      for ( int i = 0; i < nDim; i++ )
        for ( int J = 0; J < nDim; J++ ) {
          throwExceptionOnFailure( checkIfEqual( F[3 * i + J], ( i == J ? 1. : 0. ) + H( i, J ), 1e-12 ),
                                   g.name + ": deformation gradient" );
          throwExceptionOnFailure( checkIfEqual( P_[3 * i + J], sigma( i, J ), 1e-11 * E ), g.name + ": stress" );
          for ( int K = 0; K < nDim; K++ ) {
            throwExceptionOnFailure( checkIfEqual( G[9 * i + 3 * J + K], field.C( i, J * nDim + K ), 1e-12 ),
                                     g.name + ": second deformation gradient" );
            throwExceptionOnFailure( checkIfEqual( Q_[9 * i + 3 * J + K], Q( i, J * nDim + K ), 1e-11 * E ),
                                     g.name + ": double stress" );
          }
        }

      // the material point has moved with the field
      Eigen::Matrix< double, nDim, 1 > x;
      s.mps[m]->getCoordinatesAtCenter( x.data() );
      throwExceptionOnFailure( checkIfEqual< double >( x, X + field( X ), 1e-12 ),
                               g.name + ": position after the step" );
    }
  }

  // The internal force is the derivative of the elastic energy of the material points, and the tangent the derivative
  // of the internal force; from the undeformed state and after an accepted increment, in which the material points
  // have moved in the grid.
  template < int nDim >
  void testForceAndTangentAreDerivativesOfEnergy( int order )
  {
    const CellGeometry< nDim > g( order );
    for ( bool afterStep : { false, true } ) {
      Setup< nDim > s( g );
      if ( afterStep )
        s.accept( increment( s.nDof, 0.05 ) ); // small enough for the material points to stay in the cell

      const Eigen::VectorXd dQ = increment( s.nDof, 0.02 );
      const Eigen::MatrixXd D  = directions( s.nDof );
      const auto [P, K]        = s.trial( dQ );

      const Eigen::MatrixXd
                   dEnergy = centralDifferencesAlong( [&]( const Eigen::VectorXd&
                                                  q ) { return Eigen::VectorXd::Constant( 1, s.trialEnergy( q ) ); },
                                           dQ,
                                           D );
      const double errP    = ( P.transpose() * D - dEnergy ).norm() / dEnergy.norm();
      throwExceptionOnFailure( errP < 1e-7,
                               Marmot::Utilities::MakeString()
                                 << g.name << ( afterStep ? ", second" : ", first" )
                                 << " step: the internal force is not the derivative of the energy, " << errP );

      const Eigen::MatrixXd dP   = centralDifferencesAlong( [&](
                                                            const Eigen::VectorXd& q ) { return s.trial( q ).first; },
                                                          dQ,
                                                          D );
      const double          errK = ( K * D - dP ).norm() / dP.norm();
      throwExceptionOnFailure( errK < 1e-7,
                               Marmot::Utilities::MakeString() << g.name << ( afterStep ? ", second" : ", first" )
                                                               << " step: tangent inconsistent, " << errK );
      throwExceptionOnFailure( ( K - K.transpose() ).norm() < 1e-12 * K.norm(), g.name + ": the tangent is symmetric" );

      // rigid translations: no force, and they are in the null space of the tangent
      for ( int i = 0; i < nDim; i++ ) {
        Eigen::VectorXd t = Eigen::VectorXd::Zero( s.nDof );
        for ( int A = 0; A < s.cell->getNNodes(); A++ )
          t( A * nDim + i ) = 1.0;
        throwExceptionOnFailure( std::abs( P.dot( t ) ) < 1e-10 * P.norm(),
                                 g.name + ": the internal forces are not self-equilibrated" );
        throwExceptionOnFailure( ( K * t ).norm() < 1e-10 * K.norm(), g.name + ": a translation is not stress-free" );
      }
    }
  }

  // ---- the mixed cell ----

  // the dofs of the mixed cell from the displacement dofs of the displacement cell and the vertex values
  template < int nDim >
  Eigen::VectorXd mixedDofs( const Eigen::VectorXd& qU,
                             const Eigen::VectorXd& meanStress,
                             const Eigen::VectorXd& theta )
  {
    Eigen::VectorXd q( qU.size() + meanStress.size() + theta.size() );
    q << qU, meanStress, theta;
    return q;
  }

  template < int nDim >
  void testMixedInterface( int order )
  {
    const CellGeometry< nDim > g( order, true ), gU( order );
    Setup< nDim >              s( g ), sU( gU );

    const int nNodes = static_cast< int >( std::pow( order + 1, nDim ) ), nVertices = 1 << nDim;
    const int nDofU = nDim * nNodes;
    throwExceptionOnFailure( s.cell->getNNodes() == nNodes && s.nDof == nDofU + 2 * nVertices, g.name + ": layout" );

    // the vertex nodes, local index 0 or 1 in each direction, carry the mean stress and the volumetric strain
    const auto& fields = s.cell->getNodeFields();
    int         v      = 0;
    for ( int A = 0; A < nNodes; A++ ) {
      bool vertex = true;
      for ( int d = 0, rest = A; d < nDim; d++, rest /= order + 1 )
        vertex = vertex && rest % ( order + 1 ) <= 1;
      const std::vector< std::string > expected = vertex ? std::vector< std::string >{ "displacement",
                                                                                       "mean stress",
                                                                                       "volumetric strain" }
                                                         : std::vector< std::string >{ "displacement" };
      throwExceptionOnFailure( fields[A] == expected, g.name + ": node fields" );
      // ... and are the vertices in their order, at the corners of the knot span
      if ( vertex ) {
        Eigen::Matrix< double, nDim, 1 > corner = g.lower;
        for ( int d = 0, rest = A; d < nDim; d++, rest /= order + 1 )
          corner( d ) = rest % ( order + 1 ) ? g.upper( d ) : g.lower( d );
        throwExceptionOnFailure( checkIfEqual< double >( corner, g.vertex( v++ ), 1e-15 ), g.name + ": vertex order" );
      }
    }
    throwExceptionOnFailure( v == nVertices, g.name + ": number of vertices" );

    // the permutation pattern: node-wise index of each blocked dof, displacement, mean stress, volumetric strain
    const auto&        perm = s.cell->getDofIndicesPermutationPattern();
    std::vector< int > expected;
    std::vector< int > nodewiseVertexDofs;
    for ( int A = 0, idx = 0; A < nNodes; A++ ) {
      for ( int i = 0; i < nDim; i++ )
        expected.push_back( idx++ );
      if ( fields[A].size() > 1 ) {
        nodewiseVertexDofs.push_back( idx );
        idx += 2;
      }
    }
    for ( int k = 0; k < 2; k++ )
      for ( int vertexDof : nodewiseVertexDofs )
        expected.push_back( vertexDof + k );
    throwExceptionOnFailure( perm == expected, g.name + ": permutation pattern" );

    // mass and body force: those of the displacement cell for the displacement, none for the vertex values
    Eigen::MatrixXd M( s.nDof, s.nDof ), MU( nDofU, nDofU );
    Eigen::VectorXd m( s.nDof ), mU( nDofU );
    s.cell->computeConsistentInertia( M.data() );
    sU.cell->computeConsistentInertia( MU.data() );
    s.cell->computeLumpedInertia( m.data() );
    sU.cell->computeLumpedInertia( mU.data() );
    throwExceptionOnFailure( ( M.topLeftCorner( nDofU, nDofU ) - MU ).norm() < 1e-15 * MU.norm() &&
                               M.rightCols( 2 * nVertices ).norm() == 0 && M.bottomRows( 2 * nVertices ).norm() == 0,
                             g.name + ": consistent mass" );
    throwExceptionOnFailure( ( m.head( nDofU ) - mU ).norm() < 1e-15 * mU.norm() && m.tail( 2 * nVertices ).norm() == 0,
                             g.name + ": lumped mass" );

    const double    b[3] = { 1.5, -2.0, 0.7 };
    Eigen::VectorXd P = Eigen::VectorXd::Zero( s.nDof ), PU = Eigen::VectorXd::Zero( nDofU );
    Eigen::MatrixXd K = Eigen::MatrixXd::Zero( s.nDof, s.nDof ), KU = Eigen::MatrixXd::Zero( nDofU, nDofU );
    s.cell->computeBodyLoad( 0, b, P.data(), K.data(), 1.0, 1.0 );
    sU.cell->computeBodyLoad( 0, b, PU.data(), KU.data(), 1.0, 1.0 );
    throwExceptionOnFailure( ( P.head( nDofU ) - PU ).norm() < 1e-15 * PU.norm() && P.tail( 2 * nVertices ).norm() == 0,
                             g.name + ": body force" );
  }

  // The quadratic patch test of the mixed cell: with the volumetric strain at the vertices equal to the divergence of
  // a quadratic field (a linear function, represented exactly), the material points receive the exact gradients, as in
  // the displacement cell. For a linear field and the mean stress of the material at the vertices, the forces are
  // those of the displacement cell, and the forces of the vertex values vanish.
  template < int nDim >
  void testMixedPatch( int order )
  {
    const CellGeometry< nDim > g( order, true ), gU( order );
    const int                  nVertices = 1 << nDim;

    for ( bool linear : { false, true } ) {
      Setup< nDim > s( g ), sU( gU );

      QuadraticField< nDim > field( 0.002 );
      if ( linear )
        field.C.setZero();
      const Eigen::VectorXd qU = controlPointValues( sU, gU, field );

      Eigen::VectorXd theta( nVertices );
      for ( int v = 0; v < nVertices; v++ )
        theta( v ) = field.gradient( g.vertex( v ) ).trace();

      // the mean stress of the linear field, sigma = C : eps with eps in the plane
      const Eigen::Matrix< double, nDim, nDim > H     = field.B;
      const Eigen::Matrix< double, nDim, nDim > eps   = 0.5 * ( H + H.transpose() );
      const Eigen::Matrix< double, nDim, nDim > sigma = lambda * eps.trace() *
                                                          Eigen::Matrix< double, nDim, nDim >::Identity() +
                                                        2 * mu * eps;
      const Eigen::VectorXd meanStress = Eigen::VectorXd::Constant( nVertices, sigma.trace() / nDim );

      const Eigen::VectorXd q = mixedDofs< nDim >( qU, meanStress, theta );
      const auto [P, K]       = s.trial( q );
      const auto [PU, KU]     = sU.trial( qU );

      if ( linear ) {
        const int nDofU = static_cast< int >( qU.size() );
        throwExceptionOnFailure( ( P.head( nDofU ) - PU ).norm() < 1e-12 * PU.norm(),
                                 g.name + ": the forces of a homogeneous state are those of the displacement cell" );
        throwExceptionOnFailure( P.tail( 2 * nVertices ).norm() < 1e-12 * PU.norm(),
                                 g.name + ": the vertex values of a homogeneous state are in equilibrium" );
        continue;
      }

      s.accept( q );
      sU.accept( qU );
      for ( size_t m = 0; m < s.mps.size(); m++ )
        for ( const std::string name :
              { "deformation gradient", "second deformation gradient", "stress", "double stress" } ) {
          const auto   view  = s.mps[m]->getStateView( name );
          const auto   viewU = sU.mps[m]->getStateView( name );
          const double scale = name.find( "stress" ) != std::string::npos ? E : 1.0;
          for ( int k = 0; k < view.stateSize; k++ )
            throwExceptionOnFailure( checkIfEqual( view.stateLocation[k], viewU.stateLocation[k], 1e-12 * scale ),
                                     g.name + ": " + name + " of the quadratic patch" );
        }
    }
  }

  // The tangent of the mixed cell is the derivative of its forces, and symmetric; translations are stress-free.
  template < int nDim >
  void testMixedTangent( int order )
  {
    const CellGeometry< nDim > g( order, true );
    for ( bool afterStep : { false, true } ) {
      Setup< nDim > s( g );
      if ( afterStep )
        s.accept( increment( s.nDof, 0.05 ) );

      const Eigen::VectorXd dQ = increment( s.nDof, 0.02 );
      const Eigen::MatrixXd D  = directions( s.nDof );
      const auto [P, K]        = s.trial( dQ );

      const Eigen::MatrixXd dP   = centralDifferencesAlong( [&](
                                                            const Eigen::VectorXd& q ) { return s.trial( q ).first; },
                                                          dQ,
                                                          D );
      const double          errK = ( K * D - dP ).norm() / dP.norm();
      throwExceptionOnFailure( errK < 1e-7,
                               Marmot::Utilities::MakeString() << g.name << ( afterStep ? ", second" : ", first" )
                                                               << " step: tangent inconsistent, " << errK );
      throwExceptionOnFailure( ( K - K.transpose() ).norm() < 1e-12 * K.norm(), g.name + ": the tangent is symmetric" );

      for ( int i = 0; i < nDim; i++ ) {
        Eigen::VectorXd t = Eigen::VectorXd::Zero( s.nDof );
        for ( int A = 0; A < s.cell->getNNodes(); A++ )
          t( A * nDim + i ) = 1.0;
        throwExceptionOnFailure( ( K * t ).norm() < 1e-10 * K.norm(), g.name + ": a translation is not stress-free" );
      }
    }
  }

  // A plane strain block [0, 1]^2 on a grid of n x n cells with 2 x 2 material points each, clamped at the bottom and
  // loaded by a horizontal body force. Returns the compliance, the work of the body force.
  template < int order >
  double blockCompliance( const std::string& cellName, double poissonRatio, double internalLength, int n )
  {
    const double                                   h     = 1.0 / n;
    const int                                      nb    = n + order; // control points per direction
    std::vector< double >                          props = { E, poissonRatio, internalLength, density };
    const Marmot::Discretizations::MaterialSection section{ "STRAINGRADIENTLINEARELASTIC",
                                                            props.data(),
                                                            static_cast< int >( props.size() ) };

    struct GridCell {
      std::vector< double >                                   nodes, knots;
      std::vector< int >                                      globalNodes;
      std::unique_ptr< Marmot::Discretizations::Cells::Cell > cell;
    };
    std::vector< GridCell >                                                                  cells;
    std::vector< std::unique_ptr< Marmot::Discretizations::MaterialPoints::MaterialPoint > > mps;
    std::vector< std::vector< double > >                                                     stateVars;
    mps.reserve( 4 * n * n );
    stateVars.reserve( 4 * n * n );

    const auto knot     = [&]( int i ) { return ( i - order ) * h; };
    const auto greville = [&]( int i ) {
      double x = 0;
      for ( int k = 1; k <= order; k++ )
        x += knot( i + k ) / order;
      return x;
    };

    // global dofs by (control point, field, component)
    std::map< std::tuple< int, std::string, int >, int > dofs;
    for ( int ey = 0; ey < n; ey++ )
      for ( int ex = 0; ex < n; ex++ ) {
        GridCell c;
        for ( int d = 0; d < 2; d++ )
          for ( int k = 0; k < 2 * order + 2; k++ )
            c.knots.push_back( knot( ( d == 0 ? ex : ey ) + k ) );
        for ( int b = 0; b <= order; b++ )
          for ( int a = 0; a <= order; a++ ) {
            c.nodes.push_back( greville( ex + a ) );
            c.nodes.push_back( greville( ey + b ) );
            c.globalNodes.push_back( ( ex + a ) + nb * ( ey + b ) );
          }
        c.cell.reset( Marmot::Registry::CellFactory::createBSplineCell( cellName,
                                                                        static_cast< int >( cells.size() ),
                                                                        c.nodes.data(),
                                                                        static_cast< int >( c.nodes.size() ),
                                                                        c.knots.data(),
                                                                        static_cast< int >( c.knots.size() ) ) );
        const auto& fields = c.cell->getNodeFields();
        for ( size_t A = 0; A < fields.size(); A++ )
          for ( const auto& field : fields[A] )
            for ( int i = 0; i < ( field == "displacement" ? 2 : 1 ); i++ )
              dofs.try_emplace( { c.globalNodes[A], field, i }, static_cast< int >( dofs.size() ) );

        std::vector< Marmot::Discretizations::MaterialPoints::MaterialPoint* > cellPoints;
        for ( int k = 0; k < 4; k++ ) {
          const double x[2] = { ( ex + ( k & 1 ? 0.75 : 0.25 ) ) * h, ( ey + ( k & 2 ? 0.75 : 0.25 ) ) * h };
          mps.emplace_back(
            Marmot::Registry::MaterialPointFactory::createMaterialPoint( "StrainGradient/PlaneStrain",
                                                                         static_cast< int >( mps.size() + 1 ),
                                                                         x,
                                                                         2,
                                                                         h * h / 4 ) );
          mps.back()->assignMaterial( section );
          stateVars.emplace_back( mps.back()->getNumberOfRequiredStateVars(), 0.0 );
          mps.back()->assignStateVars( stateVars.back().data(), static_cast< int >( stateVars.back().size() ) );
          mps.back()->initializeYourself();
          mps.back()->prepareYourself( 1.0, 1.0 );
          cellPoints.push_back( mps.back().get() );
        }
        c.cell->assignMaterialPoints( cellPoints );
        cells.push_back( std::move( c ) );
      }

    // the global dofs of the blocked dofs of a cell
    const auto cellDofs = [&]( const GridCell& c ) {
      const auto&        fields = c.cell->getNodeFields();
      std::vector< int > nodewise;
      for ( size_t A = 0; A < fields.size(); A++ )
        for ( const auto& field : fields[A] )
          for ( int i = 0; i < ( field == "displacement" ? 2 : 1 ); i++ )
            nodewise.push_back( dofs.at( { c.globalNodes[A], field, i } ) );
      std::vector< int > blocked;
      for ( int k : c.cell->getDofIndicesPermutationPattern() )
        blocked.push_back( nodewise[k] );
      return blocked;
    };

    // linear elasticity at small strains: one Newton step from the undeformed state is the solution
    const int       nDof = static_cast< int >( dofs.size() );
    Eigen::VectorXd f    = Eigen::VectorXd::Zero( nDof );
    Eigen::MatrixXd K    = Eigen::MatrixXd::Zero( nDof, nDof );
    for ( auto& c : cells ) {
      const std::vector< int > global = cellDofs( c );
      const int                ne     = static_cast< int >( global.size() );
      const Eigen::VectorXd    q      = Eigen::VectorXd::Zero( ne );
      c.cell->interpolateFieldsToMaterialPoints( q.data() );
    }
    for ( auto& mp : mps )
      mp->computeYourself( 1.0, 1.0 );
    const double body[2] = { 1.0, 0.0 };
    for ( auto& c : cells ) {
      const std::vector< int > global = cellDofs( c );
      const int                ne     = static_cast< int >( global.size() );
      const Eigen::VectorXd    q      = Eigen::VectorXd::Zero( ne );
      Eigen::VectorXd          Pe     = Eigen::VectorXd::Zero( ne );
      Eigen::MatrixXd          Ke     = Eigen::MatrixXd::Zero( ne, ne );
      c.cell->computeMaterialPointKernels( q.data(), Pe.data(), Ke.data(), 1.0, 1.0 );
      c.cell->computeBodyLoad( 0, body, Pe.data(), Ke.data(), 1.0, 1.0 );
      for ( int a = 0; a < ne; a++ ) {
        f( global[a] ) += Pe( a );
        for ( int b = 0; b < ne; b++ )
          K( global[a], global[b] ) += Ke( a, b );
      }
    }

    // clamped: the displacement of the control points whose functions do not vanish at the bottom
    std::vector< int > freeDofs;
    for ( const auto& [key, dof] : dofs )
      if ( !( std::get< 1 >( key ) == "displacement" && std::get< 0 >( key ) / nb < order ) )
        freeDofs.push_back( dof );
    const int       nFree = static_cast< int >( freeDofs.size() );
    Eigen::MatrixXd KFree( nFree, nFree );
    Eigen::VectorXd fFree( nFree );
    for ( int a = 0; a < nFree; a++ ) {
      fFree( a ) = f( freeDofs[a] );
      for ( int b = 0; b < nFree; b++ )
        KFree( a, b ) = K( freeDofs[a], freeDofs[b] );
    }
    const Eigen::VectorXd q = KFree.partialPivLu().solve( -fFree );

    // the work of the body force on the free displacement dofs
    double compliance = 0;
    for ( int a = 0; a < nFree; a++ )
      compliance -= f( freeDofs[a] ) * q( a );
    return compliance;
  }

  // Volumetric locking: as the material becomes incompressible, the compliance of the mixed cell converges to a limit,
  // and the displacement cell becomes much stiffer than the mixed cell (it was only slightly stiffer when
  // compressible).
  template < int order >
  void testMixedLocking()
  {
    const std::string mixed = "StrainGradient/BSpline/" + std::to_string( order ) + "/Mixed";
    const std::string plain = "StrainGradient/BSpline/" + std::to_string( order );
    for ( double l : { 0.0, 0.1 } ) {
      const double compressible = blockCompliance< order >( plain, 0.3, l, 8 ) /
                                  blockCompliance< order >( mixed, 0.3, l, 8 );
      const double mixed6         = blockCompliance< order >( mixed, 0.499999, l, 8 );
      const double mixed7         = blockCompliance< order >( mixed, 0.4999999, l, 8 );
      const double incompressible = blockCompliance< order >( plain, 0.4999999, l, 8 ) / mixed7;

      const std::string name = mixed + ", l = " + std::to_string( l );
      throwExceptionOnFailure( std::abs( mixed7 / mixed6 - 1 ) < 2e-3,
                               Marmot::Utilities::MakeString()
                                 << name << ": the compliance does not converge as nu -> 0.5, " << mixed6 << " -> "
                                 << mixed7 );
      throwExceptionOnFailure( incompressible < compressible - 0.08,
                               Marmot::Utilities::MakeString()
                                 << name << ": compliance of the displacement cell / mixed cell, " << compressible
                                 << " at nu = 0.3, " << incompressible << " at nu -> 0.5" );
    }
  }

} // namespace

int main()
{
  std::vector< std::function< void() > > tests;
  for ( int order : { 2, 3 } ) {
    tests.push_back( [order]() { testInterface< 2 >( order ); } );
    tests.push_back( [order]() { testInterface< 3 >( order ); } );
    tests.push_back( [order]() { testQuadraticPatch< 2 >( order ); } );
    tests.push_back( [order]() { testQuadraticPatch< 3 >( order ); } );
    tests.push_back( [order]() { testForceAndTangentAreDerivativesOfEnergy< 2 >( order ); } );
    tests.push_back( [order]() { testForceAndTangentAreDerivativesOfEnergy< 3 >( order ); } );
    tests.push_back( [order]() { testMixedInterface< 2 >( order ); } );
    tests.push_back( [order]() { testMixedInterface< 3 >( order ); } );
    tests.push_back( [order]() { testMixedPatch< 2 >( order ); } );
    tests.push_back( [order]() { testMixedPatch< 3 >( order ); } );
    tests.push_back( [order]() { testMixedTangent< 2 >( order ); } );
    tests.push_back( [order]() { testMixedTangent< 3 >( order ); } );
  }
  tests.push_back( []() { testMixedLocking< 2 >(); } );

  executeTestsAndCollectExceptions( tests );
  return 0;
}
