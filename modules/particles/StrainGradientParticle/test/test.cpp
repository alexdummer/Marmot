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
#include "Marmot/MarmotMeshfreeKernelFunctionBSpline3rdOrderBoxed.h"
#include "Marmot/MarmotMeshfreeReproducingKernelApproximation.h"
#include "Marmot/MarmotMeshfreeReproducingKernelApproximationImplicit.h"
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/MarmotParticleTesting.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientParticle.h"
#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <functional>
#include <map>
#include <memory>
#include <random>
#include <string>
#include <vector>

using namespace Marmot;
using namespace Marmot::Discretizations::Meshfree;
using namespace Marmot::Testing;

namespace {

  // STRAINGRADIENTLINEARELASTIC: E, nu, l, rho
  const double                E        = 1000.;
  const double                nu       = 0.3;
  const double                length   = 0.4;
  const double                density  = 2.0;
  const std::vector< double > matProps = { E, nu, length, density };
  const double                lambda   = E * nu / ( ( 1 + nu ) * ( 1 - 2 * nu ) );
  const double                mu       = E / ( 2 * ( 1 + nu ) );

  // a grid of 5^nDim cubic B-spline kernels (C2) with spacing 1; with the support 2.3 all of them cover the particle
  template < int nDim >
  struct KernelGrid {
    std::vector< std::array< double, 3 > >                                                                  centers;
    std::vector< std::unique_ptr< Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed > > kernels;
    std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* >                                 pointers;

    KernelGrid()
    {
      const int nz = nDim == 3 ? 5 : 1;
      for ( int k = 0; k < nz; k++ )
        for ( int j = 0; j < 5; j++ )
          for ( int i = 0; i < 5; i++ )
            centers.push_back( { double( i ), double( j ), double( k ) } );
      for ( auto& c : centers ) {
        kernels.emplace_back(
          std::make_unique< Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed >( c.data(),
                                                                                                     nDim,
                                                                                                     2.3 ) );
        pointers.push_back( kernels.back().get() );
      }
    }
  };

  template < int nDim >
  std::string particleName()
  {
    return nDim == 2 ? "StrainGradient/PlaneStrain/Point" : "StrainGradient/3D/Point";
  }

  template < int nDim >
  std::vector< double > center()
  {
    return nDim == 2 ? std::vector< double >{ 1.9, 2.2 } : std::vector< double >{ 1.9, 2.2, 2.1 };
  }

  // a particle in the interior of the kernel grid, with a reproducing kernel approximation of second order, which
  // reproduces quadratic fields with their first and second gradients
  template < int nDim >
  struct Setup {
    KernelGrid< nDim >                                                  grid;
    std::unique_ptr< Marmot::Discretizations::Meshfree::Approximation > approximation;
    std::unique_ptr< Marmot::Discretizations::Meshfree::Particle >      particle;
    std::vector< double >                                               stateVars;
    std::vector< int >                                                  assignedGridIndices;
    const double                                                        volume = 0.36;

    explicit Setup( bool implicitGradients = false )
    {
      if ( implicitGradients )
        approximation = std::make_unique<
          Marmot::Discretizations::Meshfree::ReproducingKernelApproximationImplicit >( nDim, 2 );
      else
        approximation = std::make_unique< Marmot::Discretizations::Meshfree::ReproducingKernelApproximation >( nDim,
                                                                                                               2 );
      const auto x = center< nDim >();
      particle.reset( Marmot::Registry::ParticleFactory::createParticle( particleName< nDim >(),
                                                                         1,
                                                                         x.data(),
                                                                         static_cast< int >( x.size() ),
                                                                         volume,
                                                                         "STRAINGRADIENTLINEARELASTIC",
                                                                         matProps.data(),
                                                                         static_cast< int >( matProps.size() ),
                                                                         *approximation ) );
      stateVars.assign( particle->getNumberOfRequiredStateVars(), 0.0 );
      particle->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
      particle->initializeYourself();
    }

    void assignKernels()
    {
      const int             nEval = particle->getNumberOfEvaluationPoints();
      std::vector< double > eval( nEval * nDim );
      particle->getEvaluationCoordinates( eval.data() );

      std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > assigned;
      assignedGridIndices.clear();
      for ( size_t g = 0; g < grid.pointers.size(); g++ )
        for ( int e = 0; e < nEval; e++ )
          if ( grid.pointers[g]->isInSupport( &eval[e * nDim] ) ) {
            assigned.push_back( grid.pointers[g] );
            assignedGridIndices.push_back( static_cast< int >( g ) );
            break;
          }
      particle->assignMeshfreeKernelFunctions( assigned );
    }

    int nNodes() const { return static_cast< int >( assignedGridIndices.size() ); }
    int nDof() const { return nNodes() * nDim; }

    Eigen::Matrix< double, nDim, 1 > nodeCoordinates( int A ) const
    {
      return Eigen::Map< const Eigen::Matrix< double, nDim, 1 > >( grid.centers[assignedGridIndices[A]].data() );
    }

    // set properties by name, the others to zero
    void setProperties( const std::map< std::string, double >& values )
    {
      const auto            names = particle->getPropertyNames();
      std::vector< double > p( names.size(), 0.0 );
      for ( size_t i = 0; i < names.size(); i++ )
        if ( values.count( names[i] ) )
          p[i] = values.at( names[i] );
      particle->setProperties( p.data(), static_cast< int >( p.size() ) );
    }

    std::pair< Eigen::VectorXd, Eigen::MatrixXd > trial( const Eigen::VectorXd& dQ, double dT = 1.0 )
    {
      const auto      backup = stateVars;
      Eigen::VectorXd P      = Eigen::VectorXd::Zero( nDof() );
      Eigen::MatrixXd K      = Eigen::MatrixXd::Zero( nDof(), nDof() );
      particle->computePhysicsKernels( dQ.data(), P.data(), K.data(), dT, dT );
      stateVars = backup;
      return { P, K };
    }

    // the elastic energy of the particle for a trial increment
    double trialEnergy( const Eigen::VectorXd& dQ )
    {
      const auto      backup = stateVars;
      Eigen::VectorXd P      = Eigen::VectorXd::Zero( nDof() );
      Eigen::MatrixXd K      = Eigen::MatrixXd::Zero( nDof(), nDof() );
      particle->computePhysicsKernels( dQ.data(), P.data(), K.data(), 1.0, 1.0 );
      const double energy = particle->getStateView( "elastic energy density", 0 ).stateLocation[0] * volume;
      stateVars           = backup;
      return energy;
    }

    void accept( const Eigen::VectorXd& dQ, double dT = 1.0 )
    {
      Eigen::VectorXd P = Eigen::VectorXd::Zero( nDof() );
      Eigen::MatrixXd K = Eigen::MatrixXd::Zero( nDof(), nDof() );
      particle->computePhysicsKernels( dQ.data(), P.data(), K.data(), dT, dT );
      particle->acceptStateAndPosition();
      assignKernels();
    }
  };

  // fill freed heap chunks of many sizes with garbage, so that members which are read before they are set show up as
  // garbage instead of as zeros or as stale values of a previous, identical object
  void dirtyHeap()
  {
    for ( int n = 1; n <= 1024; n += 1 + n / 8 )
      std::vector< double >( n, 1.2345e300 );
  }

  Eigen::VectorXd increment( int nDof, double scale )
  {
    Eigen::VectorXd dQ( nDof );
    for ( int i = 0; i < nDof; i++ )
      dQ[i] = scale * std::sin( 1.7 * ( i + 1 ) );
    return dQ;
  }

  // The central differences of f along the columns of D, to be compared with K D: all unit vectors up to 64 dofs
  // (the full Jacobian), beyond that eight fixed random directions, which a wrong tangent fails with probability one.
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

    template < typename SetupType >
    Eigen::VectorXd atNodesOf( const SetupType& s ) const
    {
      Eigen::VectorXd q( s.nDof() );
      for ( int A = 0; A < s.nNodes(); A++ )
        q.template segment< nDim >( A * nDim ) = ( *this )( s.nodeCoordinates( A ) );
      return q;
    }
  };

  // The quadratic patch test: nodal values of a quadratic displacement field give the exact deformation gradient and
  // second gradient at the particle, and with them the stress and the double stress of the material,
  // sigma = C : eps, Q_ijk = l^2 C_ijmn eps_mn,k; the internal force is V0 ( P_iJ T_A,J + Q_iJK N_A,JK ), checked
  // through its resultants: the force sums to zero and the first moment sum_A f_Ai X_AJ to V0 ( P_iJ + ... ).
  template < int nDim >
  void testQuadraticPatch()
  {
    const std::string name = particleName< nDim >();
    Setup< nDim >     s;
    s.assignKernels();
    throwExceptionOnFailure( s.nNodes() == ( nDim == 2 ? 25 : 125 ), name + ": all kernels cover the particle" );

    const QuadraticField< nDim > field( 0.02 );
    const Eigen::VectorXd        q = field.atNodesOf( s );

    const Eigen::Matrix< double, nDim, 1 > X( center< nDim >().data() );
    const auto                             H = field.gradient( X );

    // the expected stresses
    const Eigen::Matrix< double, nDim, nDim > eps = 0.5 * ( H + H.transpose() );
    Eigen::Matrix< double, nDim, nDim > sigma = lambda * eps.trace() * Eigen::Matrix< double, nDim, nDim >::Identity() +
                                                2 * mu * eps;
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

    const auto P = s.trial( q ).first;

    // resultants of the internal force: by the reproducing conditions sum_A N_A,J = 0, sum_A N_A,J X_AK = delta_JK,
    // sum_A N_A,JK X_AL = 0, sum_A N_A,JK X_AL X_AM = delta_JL delta_KM + delta_JM delta_KL
    Eigen::Matrix< double, nDim, 1 >          force        = Eigen::Matrix< double, nDim, 1 >::Zero();
    Eigen::Matrix< double, nDim, nDim >       firstMoment  = Eigen::Matrix< double, nDim, nDim >::Zero();
    Eigen::Matrix< double, nDim, nDim* nDim > secondMoment = Eigen::Matrix< double, nDim, nDim * nDim >::Zero();
    for ( int A = 0; A < s.nNodes(); A++ ) {
      const Eigen::Matrix< double, nDim, 1 > f_A = P.template segment< nDim >( A * nDim );
      const Eigen::Matrix< double, nDim, 1 > D_A = s.nodeCoordinates( A ) - X;
      force += f_A;
      firstMoment += f_A * D_A.transpose();
      for ( int J = 0; J < nDim; J++ )
        for ( int K = 0; K < nDim; K++ )
          secondMoment.col( J * nDim + K ) += f_A * D_A( J ) * D_A( K );
    }
    Eigen::Matrix< double, nDim, nDim * nDim > secondMomentExpected;
    for ( int J = 0; J < nDim; J++ )
      for ( int K = 0; K < nDim; K++ )
        secondMomentExpected.col( J * nDim + K ) = s.volume * ( Q.col( J * nDim + K ) + Q.col( K * nDim + J ) );

    const double scale = s.volume * sigma.norm();
    throwExceptionOnFailure( force.norm() < 1e-10 * scale, name + ": the internal forces sum to zero" );
    throwExceptionOnFailure( ( firstMoment - s.volume * sigma ).norm() < 1e-10 * scale,
                             name + ": the first moment of the internal forces is V0 P" );
    throwExceptionOnFailure( ( secondMoment - secondMomentExpected ).norm() < 1e-10 * scale,
                             name + ": the second moment of the internal forces is V0 ( Q_iJK + Q_iKJ )" );

    // the accepted state: deformation gradient, second gradient, stresses
    s.accept( q );
    const double* F  = s.particle->getStateView( "deformation gradient", 0 ).stateLocation;
    const double* G  = s.particle->getStateView( "second deformation gradient", 0 ).stateLocation;
    const double* P_ = s.particle->getStateView( "stress", 0 ).stateLocation;
    const double* Q_ = s.particle->getStateView( "double stress", 0 ).stateLocation;
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ ) {
        const bool inPlane = i < nDim && J < nDim;
        throwExceptionOnFailure( checkIfEqual( F[3 * i + J],
                                               ( i == J ? 1. : 0. ) + ( inPlane ? H( i, J ) : 0. ),
                                               1e-11 ),
                                 particleName< nDim >() + ": deformation gradient" );
        if ( inPlane )
          throwExceptionOnFailure( checkIfEqual( P_[3 * i + J], sigma( i, J ), 1e-10 * sigma.norm() ),
                                   particleName< nDim >() + ": stress" );
        for ( int K = 0; K < 3; K++ ) {
          const bool inPlane3 = inPlane && K < nDim;
          throwExceptionOnFailure( checkIfEqual( G[9 * i + 3 * J + K],
                                                 inPlane3 ? field.C( i, J * nDim + K ) : 0.,
                                                 1e-11 ),
                                   particleName< nDim >() + ": second deformation gradient" );
          if ( inPlane3 )
            throwExceptionOnFailure( checkIfEqual( Q_[9 * i + 3 * J + K], Q( i, J * nDim + K ), 1e-10 * sigma.norm() ),
                                     particleName< nDim >() + ": double stress" );
        }
      }

    // the particle has moved with the field
    std::vector< double > x( nDim );
    s.particle->getCenterCoordinates( x.data() );
    throwExceptionOnFailure( checkIfEqual< double >( Eigen::Map< Eigen::Matrix< double, nDim, 1 > >( x.data() ),
                                                     X + field( X ),
                                                     1e-12 ),
                             particleName< nDim >() + ": position after the step" );
  }

  // The internal force is the derivative of the elastic energy V0 W of the particle, and the tangent the derivative of
  // the internal force; from the undeformed state and after an accepted increment (on which the gradients with
  // respect to the intermediate configuration are pulled back by the accepted deformation).
  template < int nDim >
  void testForceAndTangentAreDerivativesOfEnergy()
  {
    const std::string name = particleName< nDim >();
    for ( bool afterStep : { false, true } ) {
      dirtyHeap();
      Setup< nDim > s;
      s.assignKernels();
      if ( afterStep )
        s.accept( QuadraticField< nDim >( 0.05 ).atNodesOf( s ) + increment( s.nDof(), 0.01 ) );

      const Eigen::VectorXd dQ = increment( s.nDof(), 0.02 );
      const Eigen::MatrixXd D  = directions( s.nDof() );
      const auto [P, K]        = s.trial( dQ );

      const Eigen::MatrixXd
                   dEnergy = centralDifferencesAlong( [&]( const Eigen::VectorXd&
                                                  q ) { return Eigen::VectorXd::Constant( 1, s.trialEnergy( q ) ); },
                                           dQ,
                                           D );
      const double errP    = ( P.transpose() * D - dEnergy ).norm() / dEnergy.norm();
      throwExceptionOnFailure( errP < 1e-7,
                               Marmot::Utilities::MakeString()
                                 << name << ( afterStep ? ", second" : ", first" )
                                 << " step: the internal force is not the derivative of the energy, " << errP );

      const Eigen::MatrixXd dP   = centralDifferencesAlong( [&](
                                                            const Eigen::VectorXd& q ) { return s.trial( q ).first; },
                                                          dQ,
                                                          D );
      const double          errK = ( K * D - dP ).norm() / dP.norm();
      throwExceptionOnFailure( errK < 1e-7,
                               Marmot::Utilities::MakeString() << name << ( afterStep ? ", second" : ", first" )
                                                               << " step: tangent inconsistent, " << errK );
      throwExceptionOnFailure( ( K - K.transpose() ).norm() < 1e-12 * K.norm(), name + ": the tangent is symmetric" );

      // rigid translations: no force, and they are in the null space of the tangent
      for ( int i = 0; i < nDim; i++ ) {
        Eigen::VectorXd t = Eigen::VectorXd::Zero( s.nDof() );
        for ( int A = 0; A < s.nNodes(); A++ )
          t( A * nDim + i ) = 1.0;
        throwExceptionOnFailure( std::abs( P.dot( t ) ) < 1e-10 * P.norm(),
                                 name + ": the internal forces are not self-equilibrated" );
        throwExceptionOnFailure( ( K * t ).norm() < 1e-10 * K.norm(), name + ": a translation is not stress-free" );
      }
    }
  }

  // Newmark-beta from rest: a = du / ( beta dT^2 ), v = gamma du / ( beta dT ); the inertia rho0 a T_A V0 with its
  // tangent, the lumped mass and the lumped momentum. A quadratic field of the nodes gives du at the particle exactly.
  template < int nDim >
  void testInertia()
  {
    const std::string name = particleName< nDim >();
    dirtyHeap(); // the density must be known right after initialization, before the first increment
    Setup< nDim > s;
    s.assignKernels();

    const double V0 = s.particle->getVolumeUndeformed();
    throwExceptionOnFailure( checkIfEqual( V0, s.volume, 1e-15 ), particleName< nDim >() + ": undeformed volume" );

    Eigen::VectorXd m = Eigen::VectorXd::Zero( s.nDof() );
    s.particle->computeLumpedInertia( m.data() );
    throwExceptionOnFailure( checkIfEqual( m.sum(), nDim * density * V0, 1e-12 ),
                             particleName< nDim >() + ": lumped mass" );

    const QuadraticField< nDim >           field( 0.02 );
    const Eigen::VectorXd                  dQ = field.atNodesOf( s );
    const Eigen::Matrix< double, nDim, 1 > du = field( Eigen::Matrix< double, nDim, 1 >( center< nDim >().data() ) );

    const double beta = 0.25, gamma = 0.5, dT = 0.1;
    const auto   PStatic = s.trial( dQ, dT ).first;
    s.setProperties( { { "newmark-beta beta", beta }, { "newmark-beta gamma", gamma } } );
    const auto [P, K] = s.trial( dQ, dT );

    // the inertia forces sum to rho0 V0 a
    for ( int i = 0; i < nDim; i++ ) {
      double sum = 0;
      for ( int A = 0; A < s.nNodes(); A++ )
        sum += P( A * nDim + i ) - PStatic( A * nDim + i );
      throwExceptionOnFailure( checkIfEqual( sum, density * V0 * du( i ) / ( beta * dT * dT ), 1e-9 ),
                               particleName< nDim >() + ": inertia force" );
    }

    const Eigen::MatrixXd D   = directions( s.nDof() );
    const Eigen::MatrixXd dP  = centralDifferencesAlong( [&](
                                                          const Eigen::VectorXd& q ) { return s.trial( q, dT ).first; },
                                                        dQ,
                                                        D );
    const double          err = ( K * D - dP ).norm() / dP.norm();
    throwExceptionOnFailure( err < 1e-7,
                             Marmot::Utilities::MakeString()
                               << name << ": tangent with inertia inconsistent, " << err );

    // the momentum after the accepted increment
    s.accept( dQ, dT );
    Eigen::VectorXd p = Eigen::VectorXd::Zero( s.nDof() );
    s.particle->computeLumpedMomentum( p.data() );
    for ( int i = 0; i < nDim; i++ ) {
      double sum = 0;
      for ( int A = 0; A < s.nNodes(); A++ )
        sum += p( A * nDim + i );
      throwExceptionOnFailure( checkIfEqual( sum, density * V0 * gamma * du( i ) / ( beta * dT ), 1e-10 ),
                               particleName< nDim >() + ": lumped momentum" );
    }
  }

  // body force per unit undeformed volume: by the partition of unity of the test functions, the nodal loads sum
  // to -b V0 (the host's sign convention); a dead load has no tangent. A point particle has no faces.
  template < int nDim >
  void testLoads()
  {
    const std::string name = particleName< nDim >();
    Setup< nDim >     s;
    s.assignKernels();
    s.trial( increment( s.nDof(), 0.03 ) );

    const double    b[3] = { 1.5, -2.0, 0.7 };
    Eigen::VectorXd P    = Eigen::VectorXd::Zero( s.nDof() );
    Eigen::MatrixXd K    = Eigen::MatrixXd::Zero( s.nDof(), s.nDof() );
    s.particle
      ->computeBodyLoad( s.particle->getSupportedBodyLoadTypes().at( "BODYFORCE" ), b, P.data(), K.data(), 1.0, 1.0 );
    for ( int i = 0; i < nDim; i++ ) {
      double sum = 0;
      for ( int A = 0; A < s.nNodes(); A++ )
        sum += P[A * nDim + i];
      throwExceptionOnFailure( checkIfEqual( sum, -b[i] * s.volume, 1e-12 ),
                               particleName< nDim >() + ": body force resultant" );
    }
    throwExceptionOnFailure( K.norm() == 0.0, name + ": a dead body load has no tangent" );

    const auto throwsInvalidArgument = []( const std::function< void() >& f ) {
      try {
        f();
      }
      catch ( const std::invalid_argument& ) {
        return true;
      }
      return false;
    };
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&]() { s.particle->computeBodyLoad( 99, b, P.data(), K.data(), 1.0, 1.0 ); } ),
                             name + ": an unknown body load must throw" );
    throwExceptionOnFailure( s.particle->getSupportedDistributedLoadTypes().empty(),
                             name + ": a point particle advertises distributed loads" );
    throwExceptionOnFailure( throwsInvalidArgument(
                               [&]() { s.particle->computeDistributedLoad( 0, 1, b, P.data(), K.data(), 1.0, 1.0 ); } ),
                             name + ": a distributed load on a point particle must throw" );
  }

  // the interface: fields, properties, and an approximation without second gradients is refused
  template < int nDim >
  void testInterface()
  {
    const std::string name = particleName< nDim >();
    throwExceptionOnFailure( Marmot::Registry::ParticleFactory::isRegistered( name ), name + " is registered" );

    Setup< nDim > s;
    throwExceptionOnFailure( s.particle->getNBaseDof() == nDim, name + ": nDim dofs per node" );
    throwExceptionOnFailure( s.particle->getFields() == std::vector< std::string >{ "displacement" },
                             name + ": the field is the displacement" );
    throwExceptionOnFailure( s.particle->getNumberOfRequiredStateVars() == 121, name + ": 121 state variables" );

    const auto names = s.particle->getPropertyNames();
    throwExceptionOnFailure( names.size() >= 2 && names[names.size() - 2] == "newmark-beta beta" &&
                               names.back() == "newmark-beta gamma",
                             name + ": the Newmark parameters are the last properties" );
    bool         threw = false;
    const double one   = 1.0;
    try {
      s.particle->setProperties( &one, 1 );
    }
    catch ( const std::runtime_error& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw, name + ": a wrong number of properties must throw" );

    // the implicit gradients of ReproducingKernelApproximationImplicit have no second gradients
    Setup< nDim > implicit( true );
    threw = false;
    try {
      implicit.assignKernels();
    }
    catch ( const std::runtime_error& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw, name + ": an approximation without second gradients must be refused" );
  }

  // The description of the stiffness (Particle::describeStiffness) with its second gradient blocks: assembled, it is
  // the tangent of a zero increment; the bound of |K| W (addBoundOfAbsoluteStiffnessTimes) never lies below it; and
  // the description leaves the particle as it was. At a state off the reference.
  template < int nDim >
  void testStiffnessDescription( double maxOverestimate )
  {
    const std::string name = particleName< nDim >();
    Setup< nDim >     s;
    s.assignKernels();
    s.accept( QuadraticField< nDim >( 0.05 ).atNodesOf( s ) );

    const int             n = s.nDof();
    const Eigen::MatrixXd K = s.trial( Eigen::VectorXd::Zero( n ) ).second;
    Eigen::MatrixXd       W = Eigen::MatrixXd::Zero( n, 2 );
    for ( int a = 0; a < n; a++ ) {
      W( a, 0 ) = 1.0 + 0.5 * std::sin( 0.7 * a );
      if ( a % nDim == 0 )
        W( a, 1 ) = 1.0 + 0.5 * std::cos( 0.3 * a );
    }
    Marmot::Testing::checkAbsoluteStiffnessBoundAgainstStiffness( name, *s.particle, K, W, maxOverestimate );
    Marmot::Testing::checkDescribingTheStiffnessLeavesTheParticleUnchanged( name,
                                                                            *s.particle,
                                                                            s.stateVars,
                                                                            increment( n, 0.01 ),
                                                                            false );
  }

  // updateShapeFunctions() of a particle that has moved evaluates its shape functions (with the second gradients)
  // anew, and the same as assigning its kernel functions again
  template < int nDim >
  void testUpdateShapeFunctions()
  {
    Setup< nDim > s;
    s.assignKernels();
    s.accept( increment( s.nDof(), 0.02 ) );

    std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > kernelFunctions;
    for ( const int g : s.assignedGridIndices )
      kernelFunctions.push_back( s.grid.pointers[g] );
    Marmot::Testing::checkUpdatingTheShapeFunctionsEqualsAssigningTheKernelFunctionsAgain( particleName< nDim >(),
                                                                                           *s.particle,
                                                                                           kernelFunctions,
                                                                                           s.stateVars,
                                                                                           increment( s.nDof(),
                                                                                                      0.03 ) );
  }

} // namespace

int main()
{
  const std::vector< std::function< void() > > tests = {
    testInterface< 2 >,
    testInterface< 3 >,
    testQuadraticPatch< 2 >,
    testQuadraticPatch< 3 >,
    testForceAndTangentAreDerivativesOfEnergy< 2 >,
    testForceAndTangentAreDerivativesOfEnergy< 3 >,
    testInertia< 2 >,
    testInertia< 3 >,
    testLoads< 2 >,
    testLoads< 3 >,
    []() { testStiffnessDescription< 2 >( 3.0 ); },
    []() { testStiffnessDescription< 3 >( 3.0 ); },
    testUpdateShapeFunctions< 2 >,
    testUpdateShapeFunctions< 3 >,
  };

  executeTestsAndCollectExceptions( tests );
  return 0;
}
