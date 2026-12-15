#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientGeneralizedVonMises.h"
#include "Marmot/StrainGradientLinearElastic.h"
#include "Marmot/StrainGradientVonMises.h"
#include "Marmot/VonMises.h"
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Materials;

namespace {

  using Material = MaterialStrainGradientFiniteStrain;

  constexpr double E           = 210.;
  constexpr double nu          = 0.3;
  constexpr double mu          = E / ( 2. * ( 1. + nu ) );
  constexpr double yieldStress = 0.5;
  constexpr double hardening   = 20.;

  /// E, nu, yieldStress, H, le, lp, rho
  using Properties = std::array< double, 7 >;

  Properties properties( double H, double le, double lp )
  {
    return { E, nu, yieldStress, H, le, lp, 2.5 };
  }

  using State = std::array< double, 37 >; // plastic strain (9), plastic strain gradient (27), q

  Eigen::VectorXd pack( const Material::Deformation& deformation )
  {
    Eigen::VectorXd x( 36 );
    x.head( 9 )  = Eigen::Map< const Eigen::VectorXd >( deformation.F.data(), 9 );
    x.tail( 27 ) = Eigen::Map< const Eigen::VectorXd >( deformation.G.data(), 27 );
    return x;
  }

  Material::Deformation unpack( const Eigen::VectorXd& x )
  {
    Material::Deformation deformation;
    Eigen::Map< Eigen::VectorXd >( deformation.F.data(), 9 )  = x.head( 9 );
    Eigen::Map< Eigen::VectorXd >( deformation.G.data(), 27 ) = x.tail( 27 );
    return deformation;
  }

  Material::Deformation undeformed()
  {
    Material::Deformation deformation;
    deformation.F.eye();
    deformation.G.zeros();
    return deformation;
  }

  /// A non-symmetric displacement gradient and a second gradient symmetric in J, K, scaled by a factor.
  Material::Deformation arbitraryDeformation( double factor )
  {
    Material::Deformation deformation;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ ) {
        deformation.F( i, j ) = ( i == j ? 1. : 0. ) + factor * ( 0.3 + i - 0.7 * j + 0.2 * i * j );
        for ( int k = j; k < 3; k++ ) {
          deformation.G( i, j, k ) = factor * ( 0.5 - 0.4 * i + 0.3 * j * k + 0.1 * ( j + k ) - 0.25 * i * ( j + k ) );
          deformation.G( i, k, j ) = deformation.G( i, j, k );
        }
      }
    return deformation;
  }

  Material::Deformation homogeneousStrain( const Marmot::Math::Vector6d& strain )
  {
    Material::Deformation deformation = undeformed();
    deformation.F( 0, 0 ) += strain( 0 );
    deformation.F( 1, 1 ) += strain( 1 );
    deformation.F( 2, 2 ) += strain( 2 );
    deformation.F( 0, 1 ) += strain( 3 );
    deformation.F( 0, 2 ) += 0.5 * strain( 4 );
    deformation.F( 2, 0 ) += 0.5 * strain( 4 );
    deformation.F( 2, 1 ) += strain( 5 );
    return deformation;
  }

  Marmot::Math::Vector6d voigt( const Fastor::Tensor< double, 3, 3 >& stress )
  {
    Marmot::Math::Vector6d v;
    v << stress( 0, 0 ), stress( 1, 1 ), stress( 2, 2 ), stress( 0, 1 ), stress( 0, 2 ), stress( 1, 2 );
    return v;
  }

  struct Evaluation {
    Material::ConstitutiveResponse response;
    Material::AlgorithmicModuli    tangents;
  };

  /// Evaluates the material; the state is updated in place.
  template < typename StateType >
  Evaluation evaluate( const Material& material, const Material::Deformation& deformation, StateType& state )
  {
    Evaluation                    result;
    const Material::TimeIncrement timeIncrement = { 0., 1. };
    result.response.stateVars                   = state.data();
    material.computeStress( result.response, result.tangents, deformation, timeIncrement );
    return result;
  }

  Eigen::MatrixXd tangentMatrix( const Material::AlgorithmicModuli& tangents )
  {
    Eigen::MatrixXd matrix( 36, 36 );
    matrix.topLeftCorner( 9, 9 ) = Eigen::Map< const Eigen::Matrix< double, 9, 9, Eigen::RowMajor > >(
      tangents.dP_dF.data() );
    matrix.topRightCorner( 9, 27 ) = Eigen::Map< const Eigen::Matrix< double, 9, 27, Eigen::RowMajor > >(
      tangents.dP_dG.data() );
    matrix.bottomLeftCorner( 27, 9 ) = Eigen::Map< const Eigen::Matrix< double, 27, 9, Eigen::RowMajor > >(
      tangents.dQ_dF.data() );
    matrix.bottomRightCorner( 27, 27 ) = Eigen::Map< const Eigen::Matrix< double, 27, 27, Eigen::RowMajor > >(
      tangents.dQ_dG.data() );
    return matrix;
  }

  /// The effective stress S of the yield function, from the stress and the double stress.
  double effectiveStress( const Material::ConstitutiveResponse& response, double lp )
  {
    const double p  = ( response.P( 0, 0 ) + response.P( 1, 1 ) + response.P( 2, 2 ) ) / 3.;
    double       ss = 0., mm = 0.;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ ) {
        const double s = response.P( i, j ) - ( i == j ? p : 0. );
        ss += s * s;
        for ( int k = 0; k < 3; k++ ) {
          // the volumetric part of the double stress, le^2 K delta_ij eta_mmk, is the trace over i, j
          const double trace = response.Q( 0, 0, k ) + response.Q( 1, 1, k ) + response.Q( 2, 2, k );
          const double m     = response.Q( i, j, k ) - ( i == j ? trace / 3. : 0. );
          mm += m * m;
        }
      }
    return std::sqrt( 1.5 * ( ss + mm / ( lp * lp ) ) );
  }

  // Below the yield stress, the model is linear strain gradient elasticity with the length le.
  void testElasticRangeIsStrainGradientLinearElastic()
  {
    const auto                              props = properties( hardening, 0.4, 0.9 );
    const StrainGradientGeneralizedVonMises material( props.data(), 6, 1 );
    const std::array< double, 3 >           elasticProperties = { E, nu, 0.4 };
    const StrainGradientLinearElastic       elastic( elasticProperties.data(), 3, 1 );

    const auto deformation = arbitraryDeformation( 1e-4 );

    State state{};
    const auto [response, tangents] = evaluate( material, deformation, state );

    Material::ConstitutiveResponse reference;
    Material::AlgorithmicModuli    referenceTangents;
    elastic.computeStress( reference, referenceTangents, deformation, { 0., 1. } );

    const std::string where = " in " + std::string( __PRETTY_FUNCTION__ );
    throwExceptionOnFailure( checkIfEqual( response.P, reference.P, 1e-12 ), "stress failed" + where );
    throwExceptionOnFailure( checkIfEqual( response.Q, reference.Q, 1e-12 ), "double stress failed" + where );
    throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, reference.elasticEnergyDensity, 1e-13 ),
                             "energy density failed" + where );
    throwExceptionOnFailure( checkIfEqual< double >( tangentMatrix( tangents ),
                                                     tangentMatrix( referenceTangents ),
                                                     1e-11 ),
                             "tangents failed" + where );
    throwExceptionOnFailure( response.dissipation == 0. && state == State{}, "plastic flow" + where );
  }

  // Without the elastic length, the double stress vanishes and the model is classical von Mises plasticity, whatever
  // the strain gradient: along a path with loading, a change of direction and unloading, stress, tangent, equivalent
  // plastic strain and dissipation are those of VonMisesModel.
  void testZeroElasticLengthIsVonMises()
  {
    const auto                              props = properties( hardening, 0., 0.5 );
    const StrainGradientGeneralizedVonMises material( props.data(), 6, 1 );
    const std::array< double, 6 >           classicalProperties = { E, nu, yieldStress, hardening, 0., 0. };
    const VonMisesModel                     classical( classicalProperties.data(), 6, 1 );

    Marmot::Math::Vector6d tension, shear, unloading;
    tension << 1e-3, -2e-4, -3e-4, 4e-4, 0., 1e-4;
    shear << -2e-4, 5e-4, 0., -1.2e-3, 6e-4, 3e-4;
    unloading                                                          = -0.02 * shear;
    const std::vector< std::pair< Marmot::Math::Vector6d, int > > path = { { tension, 6 },
                                                                           { shear, 6 },
                                                                           { unloading, 3 } };

    State                        state{};
    double                       classicalKappa = 0.;
    MaterialHypoElastic::state3D classicalState;
    classicalState.stateVars = &classicalKappa;

    Marmot::Math::Vector6d strain      = Marmot::Math::Vector6d::Zero();
    double                 dissipation = 0.;
    int                    step        = 0;

    for ( const auto& [increment, nSteps] : path )
      for ( int i = 0; i < nSteps; i++, step++ ) {
        strain += increment;
        auto deformation = homogeneousStrain( strain );
        deformation.G    = arbitraryDeformation( 0.1 * ( step + 1 ) ).G;

        const auto [response, tangents] = evaluate( material, deformation, state );
        dissipation += response.dissipation;

        Marmot::Math::Matrix6d dStress_dStrain;
        classical.computeStress( classicalState, dStress_dStrain, increment, { 0., 1. } );

        const std::string where = " in step " + std::to_string( step ) + " of " + std::string( __PRETTY_FUNCTION__ );
        throwExceptionOnFailure( checkIfEqual< double >( voigt( response.P ), classicalState.stress, 1e-12 ),
                                 "stress differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( state[36], classicalKappa, 1e-13 ),
                                 "equivalent plastic strain differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( dissipation, classicalState.dissipation, 1e-12 ),
                                 "dissipation differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-15 ),
                                 "double stress without an elastic length" + where );

        Marmot::Math::Matrix6d tangent;
        const int              index[6][2] = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 0, 1 }, { 0, 2 }, { 1, 2 } };
        for ( int a = 0; a < 6; a++ )
          for ( int b = 0; b < 6; b++ )
            tangent( a, b ) = tangents.dP_dF( index[a][0], index[a][1], index[b][0], index[b][1] );
        throwExceptionOnFailure( checkIfEqual< double >( tangent, dStress_dStrain, 1e-10 ),
                                 "tangent differs from VonMisesModel" + where );
      }
    throwExceptionOnFailure( classicalKappa > 5e-3, "no plastic flow in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // For lp -> infinity the double stress does not enter the yield function: the model is StrainGradientVonMises, whose
  // double stress is elastic.
  void testLargeDissipativeLengthIsStrainGradientVonMises()
  {
    const double                            le    = 0.6;
    const auto                              props = properties( hardening, le, 1e7 );
    const StrainGradientGeneralizedVonMises material( props.data(), 6, 1 );
    const std::array< double, 7 >           referenceProperties = { E, nu, yieldStress, hardening, 0., 0., le };
    const StrainGradientVonMises            reference( referenceProperties.data(), 7, 1 );

    State                   state{};
    std::array< double, 7 > referenceState{};
    for ( int step = 1; step <= 4; step++ ) {
      const auto deformation = arbitraryDeformation( 3e-3 * step );
      const auto result      = evaluate( material, deformation, state );
      const auto expected    = evaluate( reference, deformation, referenceState );

      const std::string where = " in step " + std::to_string( step ) + " of " + std::string( __PRETTY_FUNCTION__ );
      throwExceptionOnFailure( checkIfEqual( result.response.P, expected.response.P, 1e-9 ), "stress failed" + where );
      throwExceptionOnFailure( checkIfEqual( result.response.Q, expected.response.Q, 1e-9 ),
                               "double stress failed" + where );
      throwExceptionOnFailure( checkIfEqual( state[36], referenceState[6], 1e-11 ),
                               "equivalent plastic strain failed" + where );
      throwExceptionOnFailure( checkIfEqual< double >( tangentMatrix( result.tangents ),
                                                       tangentMatrix( expected.tangents ),
                                                       1e-7 ),
                               "tangents failed" + where );
    }
    throwExceptionOnFailure( state[36] > 1e-3, "no plastic flow in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // A pure shear strain gradient, u_1 = 1/2 g X_2^2, loads only the double stress, which yields at its own yield
  // stress: with m_011 = m_101 = le^2 G g b, S = sqrt( 3 ) m_011 / lp, the update is the radial return of the second
  // gradient part with the modulus G r^2,
  //
  //   S = S_tr - 3 G r^2 dq = fy + H dq,   S_tr = sqrt( 3 ) G le^2 g / lp,   dQ_011 / dg = le^2 G H / ( 3 G r^2 + H ).
  void testPureStrainGradientYields()
  {
    const double le = 0.3, lp = 0.8, r2 = le * le / ( lp * lp );
    for ( double H : { 0., hardening } ) {
      const auto                              props = properties( H, le, lp );
      const StrainGradientGeneralizedVonMises material( props.data(), 6, 1 );

      for ( double factor : { 0.5, 3. } ) {
        const double          STrial      = factor * yieldStress;
        const double          g           = STrial * lp / ( std::sqrt( 3. ) * mu * le * le );
        Material::Deformation deformation = undeformed();
        deformation.G( 0, 1, 1 )          = g;

        State state{};
        const auto [response, tangents] = evaluate( material, deformation, state );

        const double dq      = std::max( ( STrial - yieldStress ) / ( 3. * mu * r2 + H ), 0. );
        const double S       = STrial - 3. * mu * r2 * dq;
        const double Q011    = lp * S / std::sqrt( 3. );
        const double tangent = dq > 0. ? le * le * mu * H / ( 3. * mu * r2 + H ) : le * le * mu;

        Fastor::Tensor< double, 3, 3, 3 > Q( 0. );
        Q( 0, 1, 1 ) = Q( 1, 0, 1 ) = Q011;

        const std::string where = " for H = " + std::to_string( H ) + ", S_tr / fy = " + std::to_string( factor ) +
                                  " in " + std::string( __PRETTY_FUNCTION__ );
        throwExceptionOnFailure( checkIfEqual( response.Q, Q, 1e-13 ), "double stress failed" + where );
        throwExceptionOnFailure( checkIfEqual( response.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ),
                                 "stress failed" + where );
        throwExceptionOnFailure( checkIfEqual( state[36], dq, 1e-14 ), "equivalent plastic strain failed" + where );
        // the plastic strain gradient: eta^p_011 = eta^p_101 = 3 / ( 2 lp^2 ) dq m_011 / S
        throwExceptionOnFailure( checkIfEqual( state[9 + 1 * 3 + 1], 1.5 / ( lp * lp ) * dq * Q011 / S, 1e-14 ) &&
                                   checkIfEqual( state[9 + 9 + 1], state[9 + 1 * 3 + 1], 1e-16 ),
                                 "plastic strain gradient failed" + where );
        throwExceptionOnFailure( checkIfEqual( tangents.dQ_dG( 0, 1, 1, 0, 1, 1 ), tangent, 1e-10 ),
                                 "tangent failed" + where );
        throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity,
                                               Q011 * Q011 / ( 2. * mu * le * le ),
                                               1e-14 ),
                                 "energy density failed" + where );
        throwExceptionOnFailure( checkIfEqual( response.dissipation, S * dq, 1e-14 ), "dissipation failed" + where );
      }
    }
  }

  // After a plastic step the state is on the yield surface, S = fy( q ); for r = 1 the update is the radial return
  // of the generalized trial stress.
  void testConsistencyAndRadialReturn()
  {
    for ( const auto& [le, lp] :
          std::vector< std::pair< double, double > >{ { 0.5, 0.5 }, { 0.3, 0.9 }, { 0.8, 0.4 } } ) {
      const auto                              props = properties( hardening, le, lp );
      const StrainGradientGeneralizedVonMises material( props.data(), 6, 1 );

      const auto deformation = arbitraryDeformation( 1e-2 );
      State      state{};
      const auto result = evaluate( material, deformation, state );

      const std::string where = " for le = " + std::to_string( le ) + ", lp = " + std::to_string( lp ) + " in " +
                                std::string( __PRETTY_FUNCTION__ );
      throwExceptionOnFailure( state[36] > 1e-3, "no plastic flow" + where );
      const double S = effectiveStress( result.response, lp );
      throwExceptionOnFailure( checkIfEqual( S, yieldStress + hardening * state[36], 1e-12 ),
                               "the state is not on the yield surface" + where );
      throwExceptionOnFailure( checkIfEqual( result.response.dissipation, S * state[36], 1e-13 ),
                               "dissipation failed" + where );

      if ( le == lp ) {
        // the trial state is the elastic response
        const std::array< double, 3 >     elasticProperties = { E, nu, le };
        const StrainGradientLinearElastic elastic( elasticProperties.data(), 3, 1 );
        Material::ConstitutiveResponse    trial;
        Material::AlgorithmicModuli       trialTangents;
        elastic.computeStress( trial, trialTangents, deformation, { 0., 1. } );
        const double STrial = effectiveStress( trial, lp );
        throwExceptionOnFailure( checkIfEqual( S, STrial - 3. * mu * state[36], 1e-12 ),
                                 "radial return failed" + where );
        const double scale = S / STrial;
        for ( int i = 0; i < 3; i++ )
          for ( int j = i + 1; j < 3; j++ ) {
            throwExceptionOnFailure( checkIfEqual( result.response.P( i, j ), scale * trial.P( i, j ), 1e-14 ),
                                     "stress of the radial return failed" + where );
            for ( int k = 0; k < 3; k++ )
              throwExceptionOnFailure( checkIfEqual( result.response.Q( i, j, k ), scale * trial.Q( i, j, k ), 1e-14 ),
                                       "double stress of the radial return failed" + where );
          }
      }
    }
  }

  // The consistent tangents match central differences, for r = 1, r < 1 and r > 1, with and without hardening, in a
  // first plastic increment and in a second one from a plastic state; for the associated flow they are symmetric.
  void testTangentsAgainstNumericalDifferentiation()
  {
    for ( const auto& [le, lp] :
          std::vector< std::pair< double, double > >{ { 0.5, 0.5 }, { 0.3, 0.9 }, { 0.8, 0.4 } } )
      for ( double H : { 0., hardening } ) {
        const auto                              props = properties( H, le, lp );
        const StrainGradientGeneralizedVonMises material( props.data(), 6, 1 );

        Material::Deformation first = undeformed();
        first.F( 0, 0 ) += 6e-3;
        first.F( 1, 2 ) -= 4e-3;
        first.G( 0, 1, 1 ) = 1e-2;

        for ( int increment = 0; increment < 2; increment++ ) {
          State committed{};
          if ( increment == 1 )
            evaluate( material, first, committed );

          const auto deformation          = arbitraryDeformation( 1e-2 );
          State      state                = committed;
          const auto [response, tangents] = evaluate( material, deformation, state );

          const std::string where = " for le = " + std::to_string( le ) + ", lp = " + std::to_string( lp ) +
                                    ", H = " + std::to_string( H ) + " in increment " + std::to_string( increment ) +
                                    " of " + std::string( __PRETTY_FUNCTION__ );
          throwExceptionOnFailure( state[36] > committed[36] + 1e-3, "the step is not plastic" + where );

          const auto stresses = [&]( const Eigen::VectorXd& x ) -> Eigen::VectorXd {
            State           restored = committed;
            const auto      result   = evaluate( material, unpack( x ), restored );
            Eigen::VectorXd s( 36 );
            s.head( 9 )  = Eigen::Map< const Eigen::VectorXd >( result.response.P.data(), 9 );
            s.tail( 27 ) = Eigen::Map< const Eigen::VectorXd >( result.response.Q.data(), 27 );
            return s;
          };

          const Eigen::MatrixXd
            numerical = Marmot::Math::Differentiation::Numerical::centralDifference( stresses, pack( deformation ) );
          const Eigen::MatrixXd analytical = tangentMatrix( tangents );

          throwExceptionOnFailure( checkIfEqual( analytical, numerical, 1e-6 ),
                                   "tangents do not match numerical differentiation" + where );
          throwExceptionOnFailure( checkIfEqual< double >( analytical, analytical.transpose(), 1e-11 ),
                                   "tangent is not symmetric" + where );
        }
      }
  }

  // Elastic unloading from a plastic state leaves the state untouched and has the elastic tangents.
  void testElasticUnloading()
  {
    const auto                              props = properties( hardening, 0.3, 0.9 );
    const StrainGradientGeneralizedVonMises material( props.data(), 6, 1 );
    const std::array< double, 3 >           elasticProperties = { E, nu, 0.3 };
    const StrainGradientLinearElastic       elastic( elasticProperties.data(), 3, 1 );

    State state{};
    evaluate( material, arbitraryDeformation( 1e-2 ), state );
    const State plastic = state;

    const auto [response, tangents] = evaluate( material, arbitraryDeformation( 0.99e-2 ), state );

    Material::ConstitutiveResponse reference;
    Material::AlgorithmicModuli    referenceTangents;
    elastic.computeStress( reference, referenceTangents, undeformed(), { 0., 1. } );

    const std::string where = " in " + std::string( __PRETTY_FUNCTION__ );
    throwExceptionOnFailure( state == plastic && response.dissipation == 0., "plastic flow in unloading" + where );
    throwExceptionOnFailure( checkIfEqual< double >( tangentMatrix( tangents ),
                                                     tangentMatrix( referenceTangents ),
                                                     1e-11 ),
                             "unloading tangents are not elastic" + where );
  }

  void testFactoryStateDensityAndPropertyValidation()
  {
    using Factory = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory;

    const auto                        props = properties( hardening, 0.3, 0.9 );
    const std::unique_ptr< Material > material(
      Factory::createMaterial( "STRAINGRADIENTGENERALIZEDVONMISES", props.data(), 7, 7 ) );

    const std::string where = " in " + std::string( __PRETTY_FUNCTION__ );
    throwExceptionOnFailure( material->materialNumber == 7 && material->getNumberOfRequiredStateVars() == 37,
                             "factory-created material is inconsistent" + where );
    throwExceptionOnFailure( checkIfEqual( material->getDensity( nullptr ), 2.5 ), "getDensity() failed" + where );

    State state;
    state.fill( 1. );
    material->initializeYourself( state.data(), 37 );
    throwExceptionOnFailure( state == State{}, "initializeYourself() failed" + where );

    const auto q        = material->getStateView( "q", state.data() );
    const auto gradient = material->getStateView( "plastic strain gradient", state.data() );
    throwExceptionOnFailure( q.stateSize == 1 && q.stateLocation == &state[36] && gradient.stateSize == 27 &&
                               gradient.stateLocation == &state[9],
                             "state views failed" + where );

    const auto throws = []( const std::function< void() >& f ) {
      try {
        f();
      }
      catch ( const std::invalid_argument& ) {
        return true;
      }
      catch ( const std::runtime_error& ) {
        return true;
      }
      return false;
    };

    throwExceptionOnFailure( throws( [&] { StrainGradientGeneralizedVonMises( props.data(), 5, 1 ); } ),
                             "too few properties did not throw" + where );

    const auto with = [&]( int index, double value ) {
      auto modified   = props;
      modified[index] = value;
      return modified;
    };
    const std::vector< std::pair< std::string, Properties > > inadmissible = {
      { "negative Young's modulus", with( 0, -1. ) },
      { "Poisson's ratio of 0.5", with( 1, 0.5 ) },
      { "zero yield stress", with( 2, 0. ) },
      { "softening", with( 3, -1. ) },
      { "negative elastic length", with( 4, -1. ) },
      { "zero dissipative length", with( 5, 0. ) },
    };
    for ( const auto& [what, modified] : inadmissible )
      throwExceptionOnFailure( throws( [&] { StrainGradientGeneralizedVonMises( modified.data(), 7, 1 ); } ),
                               what + " did not throw" + where );

    const StrainGradientGeneralizedVonMises noDensity( props.data(), 6, 1 );
    throwExceptionOnFailure( throws( [&] { noDensity.getDensity( nullptr ); } ),
                             "getDensity() without density did not throw" + where );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testElasticRangeIsStrainGradientLinearElastic,
    testZeroElasticLengthIsVonMises,
    testLargeDissipativeLengthIsStrainGradientVonMises,
    testPureStrainGradientYields,
    testConsistencyAndRadialReturn,
    testTangentsAgainstNumericalDifferentiation,
    testElasticUnloading,
    testFactoryStateDensityAndPropertyValidation,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
