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
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientMaterialPoint.h"
#include <Eigen/Dense>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <vector>

using namespace Marmot;
using namespace Marmot::Testing;
using namespace Marmot::Discretizations::MaterialPoints;

namespace {

  // STRAINGRADIENTLINEARELASTIC: E, nu, l, rho
  const double                density  = 2.0;
  const std::vector< double > matProps = { 1000., 0.3, 0.2, density };

  bool throws( const std::function< void() >& f )
  {
    try {
      f();
    }
    catch ( const std::exception& ) {
      return true;
    }
    return false;
  }

  template < int nDim >
  struct Setup {
    using MP = StrainGradientMaterialPoint< nDim >;

    std::unique_ptr< MaterialPoint >         basePointer;
    MP*                                      mp;
    std::vector< double >                    stateVars;
    Marmot::Discretizations::MaterialSection section{ "STRAINGRADIENTLINEARELASTIC",
                                                      matProps.data(),
                                                      static_cast< int >( matProps.size() ) };
    Eigen::Matrix< double, nDim, 1 >         X;

    Setup()
    {
      for ( int i = 0; i < nDim; i++ )
        X[i] = 0.3 + 0.2 * i;
      basePointer.reset( Marmot::Registry::MaterialPointFactory::createMaterialPoint( nDim == 2
                                                                                        ? "StrainGradient/PlaneStrain"
                                                                                        : "StrainGradient/3D",
                                                                                      7,
                                                                                      X.data(),
                                                                                      nDim,
                                                                                      0.5 ) );
      mp = dynamic_cast< MP* >( basePointer.get() );
      throwExceptionOnFailure( mp != nullptr, "the factory does not create a StrainGradientMaterialPoint" );
      mp->assignMaterial( section );
      stateVars.assign( mp->getNumberOfRequiredStateVars(), 0.0 );
      mp->assignStateVars( stateVars.data(), static_cast< int >( stateVars.size() ) );
      mp->initializeYourself();
    }

    // evaluate an increment without accepting it
    void compute( const typename MP::VectorD& du, const typename MP::Gradients& gradients )
    {
      mp->prepareYourself( 1.0, 1.0 );
      mp->incrementDeformation( du, gradients );
      mp->computeYourself( 1.0, 1.0 );
    }

    void accept( const typename MP::VectorD& du, const typename MP::Gradients& gradients )
    {
      compute( du, gradients );
      mp->acceptStateAndPosition();
    }
  };

  // a quadratic vector field w_i( y ) = a_i + b_iM y_M + 1/2 c_iMN y_M y_N with symmetric c
  template < int nDim >
  struct QuadraticField {
    using MP = StrainGradientMaterialPoint< nDim >;

    Eigen::Matrix< double, nDim, 1 >                                  a;
    Eigen::Matrix< double, nDim, nDim >                               b;
    std::array< Eigen::Matrix< double, nDim, nDim >, size_t( nDim ) > c;

    QuadraticField( double scale, double phase )
    {
      for ( int i = 0; i < nDim; i++ ) {
        a[i] = scale * std::sin( phase + i );
        for ( int M = 0; M < nDim; M++ ) {
          b( i, M ) = scale * std::cos( phase + 1.3 * i + 0.7 * M );
          for ( int N = 0; N <= M; N++ )
            c[i]( M, N ) = c[i]( N, M ) = scale * std::sin( phase + 0.9 * i + 1.1 * ( M + N ) + 0.3 * M * N );
        }
      }
    }

    Eigen::Matrix< double, nDim, 1 > operator()( const Eigen::Matrix< double, nDim, 1 >& y ) const
    {
      Eigen::Matrix< double, nDim, 1 > w = a + b * y;
      for ( int i = 0; i < nDim; i++ )
        w[i] += 0.5 * y.dot( c[i] * y );
      return w;
    }

    typename MP::Gradients gradients( const Eigen::Matrix< double, nDim, 1 >& y ) const
    {
      typename MP::Gradients g;
      for ( int i = 0; i < nDim; i++ ) {
        const Eigen::Matrix< double, nDim, 1 > grad = b.row( i ).transpose() + c[i] * y;
        for ( int M = 0; M < nDim; M++ ) {
          g( i, MP::indexOfGradient( M ) ) = grad[M];
          for ( int N = 0; N < nDim; N++ )
            g( i, MP::indexOfSecondGradient( M, N ) ) = c[i]( M, N );
        }
      }
      return g;
    }
  };

  template < int nDim >
  typename StrainGradientMaterialPoint< nDim >::Gradients arbitraryGradients( double scale, double phase )
  {
    typename StrainGradientMaterialPoint< nDim >::Gradients g;
    for ( int i = 0; i < g.rows(); i++ )
      for ( int a = 0; a < g.cols(); a++ )
        g( i, a ) = scale * std::sin( phase + 1.7 * i + 0.6 * a );
    return g;
  }

  template < int nDim >
  void testInitialStateAndInterface()
  {
    Setup< nDim > s;

    throwExceptionOnFailure( s.mp->getDimension() == nDim, "wrong dimension" );
    throwExceptionOnFailure( s.mp->getMaterialPointNumber() == 7, "wrong label" );
    throwExceptionOnFailure( s.mp->getNumberOfVertices() == 1, "wrong number of vertices" );
    throwExceptionOnFailure( s.mp->getMaterialPointShape() == "point", "wrong shape" );
    throwExceptionOnFailure( checkIfEqual( s.mp->getVolumeUndeformed(), 0.5, 1e-15 ), "wrong volume" );
    throwExceptionOnFailure( checkIfEqual( s.mp->getDensityUndeformed(), density, 1e-15 ), "wrong density" );
    throwExceptionOnFailure( s.mp->getNumberOfRequiredStateVars() == 3 * 4 + 9 + 27 + 9 + 27 + 9 + 27 + 1,
                             "wrong number of state variables" );

    // a zero increment of the undeformed state: no stress
    s.compute( StrainGradientMaterialPoint< nDim >::VectorD::Zero(),
               StrainGradientMaterialPoint< nDim >::Gradients::Zero() );
    throwExceptionOnFailure( s.mp->response.stress.norm() == 0.0, "stress in the undeformed state" );
    throwExceptionOnFailure( s.mp->response.elasticEnergyDensity == 0.0, "energy in the undeformed state" );

    const auto F = s.mp->getStateView( "deformation gradient" );
    throwExceptionOnFailure( F.stateSize == 9, "wrong size of the deformation gradient" );
    for ( int i = 0; i < 9; i++ )
      throwExceptionOnFailure( F.stateLocation[i] == ( i % 4 == 0 ? 1.0 : 0.0 ),
                               "the initial deformation gradient is not the identity" );
    throwExceptionOnFailure( s.mp->getStateView( "second deformation gradient" ).stateSize == 27 &&
                               s.mp->getStateView( "double stress" ).stateSize == 27 &&
                               s.mp->getStateView( "stress" ).stateSize == 9 &&
                               s.mp->getStateView( "elastic energy density" ).stateSize == 1,
                             "wrong sizes of the state views" );

    Eigen::Matrix< double, nDim, 1 > x;
    s.mp->getCoordinatesAtCenter( x.data() );
    throwExceptionOnFailure( ( x - s.X ).norm() == 0.0, "wrong initial coordinates" );

    const double value = 1.0;
    throwExceptionOnFailure( throws( [&]() { s.mp->setInitialCondition( "anything", &value ); } ),
                             "an unsupported initial condition does not throw" );

    // a material that is not a strain gradient material
    const std::vector< double >              props = { 1000., 0.3 };
    Marmot::Discretizations::MaterialSection wrongSection{ "LINEARELASTIC", props.data(), 2 };
    throwExceptionOnFailure( throws( [&]() { s.mp->assignMaterial( wrongSection ); } ),
                             "a material without a strain gradient interface does not throw" );
  }

  // from the undeformed state, the generalized stress is the stress of the material: P and Q
  template < int nDim >
  void testFirstIncrementGivesMaterialStresses()
  {
    using MP = StrainGradientMaterialPoint< nDim >;
    Setup< nDim > s;

    const auto g = arbitraryGradients< nDim >( 1e-2, 0.4 );
    s.compute( MP::VectorD::Constant( 0.1 ), g );

    const auto P = s.mp->getStateView( "stress" );
    const auto Q = s.mp->getStateView( "double stress" );
    for ( int i = 0; i < nDim; i++ )
      for ( int J = 0; J < nDim; J++ ) {
        throwExceptionOnFailure( checkIfEqual( s.mp->response.stress( i, MP::indexOfGradient( J ) ),
                                               P.stateLocation[3 * i + J],
                                               1e-13 ),
                                 "the generalized stress of the first gradient is not P" );
        for ( int K = 0; K < nDim; K++ )
          throwExceptionOnFailure( checkIfEqual( s.mp->response.stress( i, MP::indexOfSecondGradient( J, K ) ),
                                                 Q.stateLocation[9 * i + 3 * J + K],
                                                 1e-13 ),
                                   "the generalized stress of the second gradient is not Q" );
      }

    // P_11 of the linear model: lambda tr(eps) + 2 mu eps_11
    const double E = matProps[0], nu = matProps[1];
    const double lambda = E * nu / ( ( 1 + nu ) * ( 1 - 2 * nu ) ), mu = E / ( 2 * ( 1 + nu ) );
    double       trace = 0;
    for ( int i = 0; i < nDim; i++ )
      trace += g( i, MP::indexOfGradient( i ) );
    throwExceptionOnFailure( checkIfEqual( P.stateLocation[0], lambda * trace + 2 * mu * g( 0, 0 ), 1e-12 ),
                             "wrong stress P_11" );

    // Q_111 of the linear model: l^2 ( lambda kappa_mm1 + 2 mu kappa_111 ), kappa_ijk = sym_ij u_i,jk
    const double l2        = matProps[2] * matProps[2];
    double       kappa_mm1 = 0;
    for ( int m = 0; m < nDim; m++ )
      kappa_mm1 += g( m, MP::indexOfSecondGradient( m, 0 ) );
    throwExceptionOnFailure( checkIfEqual( Q.stateLocation[0],
                                           l2 * ( lambda * kappa_mm1 +
                                                  2 * mu * g( 0, MP::indexOfSecondGradient( 0, 0 ) ) ),
                                           1e-12 ),
                             "wrong double stress Q_111" );
  }

  // the accepted deformation measures F_n, G_n after two increments are the gradients of the composed map
  // x( X ) = Y( X ) + w( Y( X ) ), Y( X ) = X + u( X ), with quadratic fields u and w
  template < int nDim >
  void testAcceptedDeformationIsGradientOfComposedMap()
  {
    using Vector = Eigen::Matrix< double, nDim, 1 >;
    Setup< nDim > s;

    const QuadraticField< nDim > u( 0.05, 0.3 ), w( 0.04, 1.1 );

    s.accept( u( s.X ), u.gradients( s.X ) );
    Vector Y;
    s.mp->getCoordinatesAtCenter( Y.data() );
    throwExceptionOnFailure( checkIfEqual< double >( Y, s.X + u( s.X ), 1e-14 ), "wrong coordinates after one step" );
    s.accept( w( Y ), w.gradients( Y ) );

    const auto x = [&]( const Eigen::VectorXd& X_ ) -> Eigen::VectorXd {
      const Vector X = X_;
      const Vector y = X + u( X );
      return y + w( y );
    };
    const auto F = [&]( const Eigen::VectorXd& X_ ) -> Eigen::VectorXd {
      // exact first gradient of the composed map, row-major: ( I + grad w ) ( I + grad u )
      const Vector                        X  = X_;
      const Vector                        y  = X + u( X );
      const auto                          gu = u.gradients( X );
      const auto                          gw = w.gradients( y );
      Eigen::Matrix< double, nDim, nDim > Fu = Eigen::Matrix< double, nDim, nDim >::Identity() +
                                               gu.template leftCols< nDim >();
      Eigen::Matrix< double, nDim, nDim > Fw = Eigen::Matrix< double, nDim, nDim >::Identity() +
                                               gw.template leftCols< nDim >();
      const Eigen::Matrix< double, nDim, nDim, Eigen::RowMajor > F_ = Fw * Fu;
      return Eigen::Map< const Eigen::VectorXd >( F_.data(), nDim * nDim );
    };

    const Eigen::MatrixXd F_numerical = Math::Differentiation::Numerical::centralDifference( x, s.X );
    const Eigen::MatrixXd G_numerical = Math::Differentiation::Numerical::centralDifference( F, s.X );

    const auto F_n = s.mp->getStateView( "deformation gradient" );
    const auto G_n = s.mp->getStateView( "second deformation gradient" );
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ ) {
        const bool   inPlane  = i < nDim && J < nDim;
        const double expected = inPlane ? F_numerical( i, J ) : ( i == J ? 1.0 : 0.0 );
        throwExceptionOnFailure( checkIfEqual( F_n.stateLocation[3 * i + J], expected, 1e-8 ),
                                 "the accepted deformation gradient is not the gradient of the composed map" );
        for ( int K = 0; K < 3; K++ ) {
          const double expectedG = inPlane && K < nDim ? G_numerical( i * nDim + J, K ) : 0.0;
          throwExceptionOnFailure( checkIfEqual( G_n.stateLocation[9 * i + 3 * J + K], expectedG, 1e-8 ),
                                   "the accepted second gradient is not the second gradient of the composed map" );
        }
      }

    Vector xAccepted, displacement;
    s.mp->getCoordinatesAtCenter( xAccepted.data() );
    s.mp->getCenterDisplacement( displacement.data() );
    throwExceptionOnFailure( checkIfEqual< double >( xAccepted, x( s.X ), 1e-14 ), "wrong accepted coordinates" );
    throwExceptionOnFailure( checkIfEqual< double >( displacement, x( s.X ) - s.X, 1e-14 ),
                             "wrong accepted displacement" );
  }

  // on top of a deformed, accepted state: the generalized stress is the derivative of the energy density with respect
  // to the generalized gradients of the increment, and the tangent its second derivative
  template < int nDim >
  void testStressAndTangentAreDerivativesOfEnergy()
  {
    using MP = StrainGradientMaterialPoint< nDim >;
    Setup< nDim > s;

    const QuadraticField< nDim > u( 0.1, 0.3 );
    s.accept( u( s.X ), u.gradients( s.X ) );

    const auto accepted = s.stateVars;
    const int  n        = MP::nGeneralizedGradients;
    const auto g0       = arbitraryGradients< nDim >( 0.05, 0.9 );
    const auto pack     = []( const typename MP::Gradients& g ) -> Eigen::VectorXd {
      Eigen::VectorXd v( g.size() );
      for ( int i = 0; i < g.rows(); i++ )
        for ( int a = 0; a < g.cols(); a++ )
          v[i * g.cols() + a] = g( i, a );
      return v;
    };
    const auto unpack = []( const Eigen::VectorXd& v ) {
      typename MP::Gradients g;
      for ( int i = 0; i < g.rows(); i++ )
        for ( int a = 0; a < g.cols(); a++ )
          g( i, a ) = v[i * g.cols() + a];
      return g;
    };
    const auto energy = [&]( const Eigen::VectorXd& v ) -> Eigen::VectorXd {
      s.stateVars = accepted;
      s.compute( MP::VectorD::Zero(), unpack( v ) );
      return Eigen::VectorXd::Constant( 1, s.mp->response.elasticEnergyDensity );
    };
    const auto stress = [&]( const Eigen::VectorXd& v ) -> Eigen::VectorXd {
      s.stateVars = accepted;
      s.compute( MP::VectorD::Zero(), unpack( v ) );
      return pack( s.mp->response.stress );
    };

    const Eigen::VectorXd stressAnalytical  = stress( pack( g0 ) );
    const Eigen::MatrixXd tangentAnalytical = s.mp->tangents.dStress_dGradients;

    const Eigen::MatrixXd dEnergy = Math::Differentiation::Numerical::centralDifference( energy, pack( g0 ) );
    const Eigen::MatrixXd dStress = Math::Differentiation::Numerical::centralDifference( stress, pack( g0 ) );

    throwExceptionOnFailure( stressAnalytical.norm() > 1.0, "the test state is stress free" );
    throwExceptionOnFailure( ( dEnergy.transpose() - stressAnalytical ).norm() <= 1e-7 * stressAnalytical.norm(),
                             "the generalized stress is not the derivative of the energy density" );
    throwExceptionOnFailure( ( dStress - tangentAnalytical ).norm() <= 1e-7 * tangentAnalytical.norm(),
                             "the tangent is not the derivative of the generalized stress" );
    throwExceptionOnFailure( ( tangentAnalytical - tangentAnalytical.transpose() ).norm() <=
                               1e-12 * tangentAnalytical.norm(),
                             "the tangent of a hyperelastic material is not symmetric" );
    throwExceptionOnFailure( tangentAnalytical.rows() == n, "wrong size of the tangent" );
  }

  // a 3D point with an in-plane deformation has the in-plane response of the plane strain point
  void testPlaneStrainIsInPlanePartOf3D()
  {
    using MP2 = StrainGradientMaterialPoint< 2 >;
    using MP3 = StrainGradientMaterialPoint< 3 >;
    Setup< 2 > s2;
    Setup< 3 > s3;

    const auto embed = []( const MP2::Gradients& g2 ) {
      MP3::Gradients g3 = MP3::Gradients::Zero();
      for ( int i = 0; i < 2; i++ )
        for ( int M = 0; M < 2; M++ ) {
          g3( i, MP3::indexOfGradient( M ) ) = g2( i, MP2::indexOfGradient( M ) );
          for ( int N = 0; N < 2; N++ )
            g3( i, MP3::indexOfSecondGradient( M, N ) ) = g2( i, MP2::indexOfSecondGradient( M, N ) );
        }
      return g3;
    };

    // a deformed accepted state, then a further increment
    const auto first  = arbitraryGradients< 2 >( 0.08, 0.2 );
    const auto second = arbitraryGradients< 2 >( 0.05, 1.5 );
    s2.accept( MP2::VectorD::Zero(), first );
    s3.accept( MP3::VectorD::Zero(), embed( first ) );
    s2.compute( MP2::VectorD::Zero(), second );
    s3.compute( MP3::VectorD::Zero(), embed( second ) );

    const MP3::Gradients expected = embed( s2.mp->response.stress );
    double               error    = 0;
    for ( int i = 0; i < 2; i++ )
      for ( int M = 0; M < 2; M++ ) {
        error = std::max( error,
                          std::abs( s3.mp->response.stress( i, MP3::indexOfGradient( M ) ) -
                                    expected( i, MP3::indexOfGradient( M ) ) ) );
        for ( int N = 0; N < 2; N++ )
          error = std::max( error,
                            std::abs( s3.mp->response.stress( i, MP3::indexOfSecondGradient( M, N ) ) -
                                      expected( i, MP3::indexOfSecondGradient( M, N ) ) ) );
      }
    throwExceptionOnFailure( error <= 1e-12 * s2.mp->response.stress.norm(),
                             "the plane strain response is not the in-plane part of the 3D response" );
    throwExceptionOnFailure( checkIfEqual( s2.mp->response.elasticEnergyDensity,
                                           s3.mp->response.elasticEnergyDensity,
                                           1e-12 ),
                             "the plane strain energy differs from the 3D energy" );
  }

  template < int nDim >
  void testVelocityAndAcceleration()
  {
    using MP = StrainGradientMaterialPoint< nDim >;
    Setup< nDim >              s;
    const typename MP::VectorD v = MP::VectorD::LinSpaced( 1.0, 2.0 );
    const typename MP::VectorD a = MP::VectorD::LinSpaced( -3.0, 5.0 );
    s.mp->setVelocity( v );
    s.mp->setAcceleration( a );
    throwExceptionOnFailure( s.mp->getVelocity() == v && s.mp->getAcceleration() == a,
                             "velocity or acceleration are not stored" );
    throwExceptionOnFailure( s.mp->getStateView( "velocity" ).stateLocation[0] == 1.0, "wrong velocity state view" );
    throwExceptionOnFailure( s.mp->dx_dY().isIdentity() && s.mp->dY_dX().isIdentity(),
                             "wrong initial deformation gradients" );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testInitialStateAndInterface< 2 >,
    testInitialStateAndInterface< 3 >,
    testFirstIncrementGivesMaterialStresses< 2 >,
    testFirstIncrementGivesMaterialStresses< 3 >,
    testAcceptedDeformationIsGradientOfComposedMap< 2 >,
    testAcceptedDeformationIsGradientOfComposedMap< 3 >,
    testStressAndTangentAreDerivativesOfEnergy< 2 >,
    testStressAndTangentAreDerivativesOfEnergy< 3 >,
    testPlaneStrainIsInPlanePartOf3D,
    testVelocityAndAcceleration< 2 >,
    testVelocityAndAcceleration< 3 >,
  };

  executeTestsAndCollectExceptions( tests );
  return 0;
}
