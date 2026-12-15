#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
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

  constexpr double E      = 210.;
  constexpr double nu     = 0.3;
  constexpr double length = 0.7;
  constexpr double mu     = E / ( 2. * ( 1. + nu ) );

  // E, nu, yieldStress, HLin, deltaYieldStress, delta, l, rho: linear and exponential softening
  const std::array< double, 8 > properties = { E, nu, 0.5, -10., -0.1, 20., length, 2.5 };

  // linear softening only, for the analytical solutions
  constexpr double              yieldStress     = 0.5;
  constexpr double              HLin            = -30.;
  const std::array< double, 7 > linearSoftening = { E, nu, yieldStress, HLin, 0., 0., length };

  using State = std::array< double, 7 >; // plastic strain (6), kappa

  /// The generalized deformation ( F, G ) as a vector of 9 + 27 entries (row-major each).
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

  /// A state with a non-symmetric displacement gradient and a second gradient symmetric in J, K, scaled by a factor.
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

  /// The deformation with the strain of a Voigt vector (engineering shear strains) and no strain gradient.
  Material::Deformation homogeneousStrain( const Marmot::Math::Vector6d& strain )
  {
    Material::Deformation deformation = undeformed();
    deformation.F( 0, 0 ) += strain( 0 );
    deformation.F( 1, 1 ) += strain( 1 );
    deformation.F( 2, 2 ) += strain( 2 );
    deformation.F( 0, 1 ) += strain( 3 ); // the model depends on the symmetric part only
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
  Evaluation evaluate( const Material& material, const Material::Deformation& deformation, State& state )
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

  // Below the yield stress, the model is the linear strain gradient elasticity model.
  void testElasticRangeIsStrainGradientLinearElastic()
  {
    const StrainGradientVonMises      material( properties.data(), 8, 1 );
    const std::array< double, 3 >     elasticProperties = { E, nu, length };
    const StrainGradientLinearElastic elastic( elasticProperties.data(), 3, 1 );

    const auto deformation = arbitraryDeformation( 1e-4 );

    State state{};
    const auto [response, tangents] = evaluate( material, deformation, state );

    Material::ConstitutiveResponse reference;
    Material::AlgorithmicModuli    referenceTangents;
    const Material::TimeIncrement  timeIncrement = { 0., 1. };
    elastic.computeStress( reference, referenceTangents, deformation, timeIncrement );

    throwExceptionOnFailure( checkIfEqual( response.P, reference.P, 1e-14 ),
                             "stress in the elastic range failed in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.Q, reference.Q, 1e-14 ),
                             "double stress in the elastic range failed in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, reference.elasticEnergyDensity, 1e-14 ),
                             "energy density in the elastic range failed in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual< double >( tangentMatrix( tangents ),
                                                     tangentMatrix( referenceTangents ),
                                                     1e-11 ),
                             "tangents in the elastic range failed in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( response.dissipation == 0. && state == State{},
                             "plastic flow in the elastic range in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // The first gradient part is the classical model: along a strain path with loading into the softening range, a
  // change of the direction and unloading, stress, tangent, equivalent plastic strain and energies are those of
  // VonMisesModel, which is driven by the strain increments.
  void testFirstGradientPartIsVonMises()
  {
    const StrainGradientVonMises material( properties.data(), 8, 1 );
    const VonMisesModel          classical( properties.data(), 6, 1 );

    // strain increments (Voigt, engineering shear strains) and the number of steps with each of them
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

    Marmot::Math::Vector6d strain       = Marmot::Math::Vector6d::Zero();
    double                 dissipation  = 0.;
    int                    plasticSteps = 0, elasticSteps = 0;

    for ( const auto& [increment, nSteps] : path )
      for ( int step = 0; step < nSteps; step++ ) {
        strain += increment;

        const double kappaOld           = classicalKappa;
        const auto [response, tangents] = evaluate( material, homogeneousStrain( strain ), state );
        dissipation += response.dissipation;

        Marmot::Math::Matrix6d dStress_dStrain;
        classical.computeStress( classicalState, dStress_dStrain, increment, { 0., 1. } );
        ( classicalKappa > kappaOld ? plasticSteps : elasticSteps )++;

        const std::string where = " in step " + std::to_string( plasticSteps + elasticSteps ) + " of " +
                                  std::string( __PRETTY_FUNCTION__ );

        throwExceptionOnFailure( checkIfEqual< double >( voigt( response.P ), classicalState.stress, 1e-12 ),
                                 "stress differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( state[6], classicalKappa, 1e-13 ),
                                 "equivalent plastic strain differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity,
                                               classicalState.elasticEnergyDensity,
                                               1e-13 ),
                                 "elastic energy density differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( dissipation, classicalState.dissipation, 1e-13 ),
                                 "dissipation differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-15 ),
                                 "double stress without a strain gradient" + where );

        // d sigma_ij / d F_kl is the Voigt tangent at ( ij, kl )
        Marmot::Math::Matrix6d tangent;
        const int              index[6][2] = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 0, 1 }, { 0, 2 }, { 1, 2 } };
        for ( int a = 0; a < 6; a++ )
          for ( int b = 0; b < 6; b++ )
            tangent( a, b ) = tangents.dP_dF( index[a][0], index[a][1], index[b][0], index[b][1] );
        throwExceptionOnFailure( checkIfEqual< double >( tangent, dStress_dStrain, 1e-10 ),
                                 "tangent differs from VonMisesModel" + where );

        // the plastic strain is the strain without the elastic strain
        const Marmot::Math::Vector6d
          plasticStrain = strain - Marmot::ContinuumMechanics::Elasticity::Isotropic::complianceTensor( E, nu ) *
                                     classicalState.stress;
        throwExceptionOnFailure( checkIfEqual< double >( Eigen::Map< const Marmot::Math::Vector6d >( state.data() ),
                                                         plasticStrain,
                                                         1e-14 ),
                                 "plastic strain failed" + where );
      }

    throwExceptionOnFailure( plasticSteps >= 8 && elasticSteps >= 3,
                             "the strain path does not cover plastic and elastic steps in " +
                               std::string( __PRETTY_FUNCTION__ ) );
    // softening: the yield stress has dropped
    throwExceptionOnFailure( state[6] > 5e-3, "no softening in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // Simple shear with linear softening: with the shear yield stress fy / sqrt( 3 ) and kappa = gammaP / sqrt( 3 ),
  //
  //   tau = tauY0 + h/3 gammaP,   gammaP = ( G gamma - tauY0 ) / ( G + h/3 ),   d tau / d gamma = G h/3 / ( G + h/3 ),
  //
  // until the yield stress is exhausted at kappa = fy0 / | h |.
  void testSimpleShearWithLinearSoftening()
  {
    const StrainGradientVonMises material( linearSoftening.data(), 7, 1 );

    const double tauY0 = yieldStress / std::sqrt( 3. );
    const double h3    = HLin / 3.;

    for ( double gamma : { 0.5 * tauY0 / mu, 2. * tauY0 / mu, 5. * tauY0 / mu } ) {
      Material::Deformation deformation = undeformed();
      deformation.F( 0, 1 ) += gamma;

      State state{};
      const auto [response, tangents] = evaluate( material, deformation, state );

      const double gammaP  = std::max( ( mu * gamma - tauY0 ) / ( mu + h3 ), 0. );
      const double tau     = mu * ( gamma - gammaP );
      const double kappa   = gammaP / std::sqrt( 3. );
      const double tangent = gammaP > 0. ? mu * h3 / ( mu + h3 ) : mu;

      Fastor::Tensor< double, 3, 3 > P( 0. );
      P( 0, 1 ) = P( 1, 0 ) = tau;

      const std::string where = Marmot::Utilities::MakeString()
                                << " for gamma = " << gamma << " in " << __PRETTY_FUNCTION__;

      throwExceptionOnFailure( checkIfEqual( response.P, P, 1e-13 ), "shear stress failed" + where );
      throwExceptionOnFailure( checkIfEqual( state[6], kappa, 1e-14 ), "equivalent plastic strain failed" + where );
      throwExceptionOnFailure( checkIfEqual( state[3], gammaP, 1e-14 ), "plastic shear strain failed" + where );
      throwExceptionOnFailure( checkIfEqual( tangents.dP_dF( 0, 1, 0, 1 ), tangent, 1e-11 ) &&
                                 checkIfEqual( tangents.dP_dF( 0, 1, 1, 0 ), tangent, 1e-11 ),
                               "tangent failed" + where );
      throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, 0.5 * tau * tau / mu, 1e-14 ),
                               "elastic energy density failed" + where );
      // the plastic work of the (single) increment, with the yield stress at its end
      throwExceptionOnFailure( checkIfEqual( response.dissipation, std::sqrt( 3. ) * tau * kappa, 1e-14 ),
                               "dissipation failed" + where );
    }

    // softening: the tangent is negative, and the stress below the initial yield stress
    throwExceptionOnFailure( mu * h3 / ( mu + h3 ) < 0., "no softening in " + std::string( __PRETTY_FUNCTION__ ) );

    // beyond kappa = fy0 / | h |, no strength is left
    Material::Deformation deformation = undeformed();
    deformation.F( 0, 1 ) += 2. * std::sqrt( 3. ) * yieldStress / std::abs( HLin );
    State state{};
    const auto [response, tangents] = evaluate( material, deformation, state );
    throwExceptionOnFailure( checkIfEqual( response.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ),
                             "stress with exhausted yield stress failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // The second gradient part is elastic: a strain gradient causes the double stress of the linear elastic model, but
  // neither a stress nor plastic flow, however large it is; and the double stress does not depend on the plastic state.
  void testDoubleStressIsElastic()
  {
    const StrainGradientVonMises material( linearSoftening.data(), 7, 1 );

    // u_1 = 1/2 g X_2^2: only G_122 = g
    const double          g           = 0.5;
    Material::Deformation deformation = undeformed();
    deformation.G( 0, 1, 1 )          = g;

    Fastor::Tensor< double, 3, 3, 3 > Q( 0. );
    Q( 0, 1, 1 ) = length * length * mu * g;
    Q( 1, 0, 1 ) = length * length * mu * g;

    State state{};
    const auto [response, tangents] = evaluate( material, deformation, state );

    throwExceptionOnFailure( checkIfEqual( response.Q, Q, 1e-13 ),
                             "double stress of a shear strain gradient failed in " +
                               std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ) &&
                               state == State{},
                             "a pure strain gradient causes stress or plastic flow in " +
                               std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, 0.5 * length * length * mu * g * g, 1e-14 ),
                             "energy density failed in " + std::string( __PRETTY_FUNCTION__ ) );

    // the same strain gradient in a plastic state
    deformation.F( 0, 1 ) += 5. * yieldStress / mu;
    const auto plastic = evaluate( material, deformation, state );
    throwExceptionOnFailure( state[6] > 0. && checkIfEqual( plastic.response.Q, Q, 1e-13 ),
                             "double stress depends on the plastic state in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // The algorithmic tangents of a plastic step that starts from a plastic state, with loading in another direction.
  void testTangentsAgainstNumericalDifferentiation()
  {
    for ( const auto* theProperties : { properties.data(), linearSoftening.data() } ) {
      const StrainGradientVonMises material( theProperties, 7, 1 );

      State                 committed{};
      Material::Deformation first = undeformed();
      first.F( 0, 0 ) += 6e-3;
      first.F( 1, 2 ) -= 4e-3;
      evaluate( material, first, committed );
      throwExceptionOnFailure( committed[6] > 1e-3,
                               "the first step is not plastic in " + std::string( __PRETTY_FUNCTION__ ) );

      const auto deformation = arbitraryDeformation( 1e-2 );

      State state                     = committed;
      const auto [response, tangents] = evaluate( material, deformation, state );
      throwExceptionOnFailure( state[6] > committed[6] + 1e-3,
                               "the second step is not plastic in " + std::string( __PRETTY_FUNCTION__ ) );

      // each evaluation starts from the state at the beginning of the increment
      const auto stresses = [&]( const Eigen::VectorXd& x ) -> Eigen::VectorXd {
        State           restored = committed;
        const auto      result   = evaluate( material, unpack( x ), restored );
        Eigen::VectorXd s( 36 );
        s.head( 9 )  = Eigen::Map< const Eigen::VectorXd >( result.response.P.data(), 9 );
        s.tail( 27 ) = Eigen::Map< const Eigen::VectorXd >( result.response.Q.data(), 27 );
        return s;
      };

      const Eigen::MatrixXd numerical  = Marmot::Math::Differentiation::Numerical::centralDifference( stresses,
                                                                                                     pack(
                                                                                                       deformation ) );
      const Eigen::MatrixXd analytical = tangentMatrix( tangents );

      throwExceptionOnFailure( checkIfEqual( analytical, numerical, 1e-6 ),
                               "tangents do not match numerical differentiation in " +
                                 std::string( __PRETTY_FUNCTION__ ) );

      // associated flow: the tangent is symmetric
      throwExceptionOnFailure( checkIfEqual< double >( analytical, analytical.transpose(), 1e-11 ),
                               "tangent is not symmetric in " + std::string( __PRETTY_FUNCTION__ ) );

      // and it differs from the elastic one
      throwExceptionOnFailure( std::abs( analytical( 0, 0 ) - ( E * ( 1 - nu ) / ( ( 1 + nu ) * ( 1 - 2 * nu ) ) ) ) >
                                 1.,
                               "tangent of a plastic step is elastic in " + std::string( __PRETTY_FUNCTION__ ) );
    }
  }

  // The state is updated in place. With the updated state, the same deformation is an elastic step with the same
  // response, and a small step back unloads elastically.
  void testStateUpdateAndElasticUnloading()
  {
    const StrainGradientVonMises material( properties.data(), 8, 1 );
    const auto                   deformation = arbitraryDeformation( 1e-2 );

    State      state{};
    const auto plastic = evaluate( material, deformation, state );
    throwExceptionOnFailure( state[6] > 1e-3 && plastic.response.dissipation > 0.,
                             "the step is not plastic in " + std::string( __PRETTY_FUNCTION__ ) );

    // the plastic strain is deviatoric
    throwExceptionOnFailure( std::abs( state[0] + state[1] + state[2] ) < 1e-15,
                             "plastic strain is not deviatoric in " + std::string( __PRETTY_FUNCTION__ ) );

    const State updated  = state;
    const auto  repeated = evaluate( material, deformation, state );
    throwExceptionOnFailure( checkIfEqual( repeated.response.P, plastic.response.P, 1e-12 ) &&
                               checkIfEqual( repeated.response.Q, plastic.response.Q, 1e-15 ),
                             "response changes with the updated state in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual< double >( Eigen::Map< const Eigen::Matrix< double, 7, 1 > >( state.data() ),
                                                     Eigen::Map< const Eigen::Matrix< double, 7, 1 > >(
                                                       updated.data() ),
                                                     1e-14 ) &&
                               repeated.response.dissipation < 1e-12,
                             "plastic flow with the updated state in " + std::string( __PRETTY_FUNCTION__ ) );

    // unloading: 1 % of the way back
    Material::Deformation back = deformation;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        back.F( i, j ) -= 0.01 * ( deformation.F( i, j ) - ( i == j ? 1. : 0. ) );

    const auto unloaded = evaluate( material, back, state );
    throwExceptionOnFailure( state == updated && unloaded.response.dissipation == 0.,
                             "plastic flow in unloading in " + std::string( __PRETTY_FUNCTION__ ) );

    const std::array< double, 3 >     elasticProperties = { E, nu, 0. };
    const StrainGradientLinearElastic elastic( elasticProperties.data(), 3, 1 );
    Material::ConstitutiveResponse    reference;
    Material::AlgorithmicModuli       referenceTangents;
    const Material::TimeIncrement     timeIncrement = { 0., 1. };
    elastic.computeStress( reference, referenceTangents, deformation, timeIncrement );
    throwExceptionOnFailure( checkIfEqual( unloaded.tangents.dP_dF, referenceTangents.dP_dF, 1e-11 ),
                             "tangent of unloading is not elastic in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testZeroLengthIsClassicalPlasticity()
  {
    const std::array< double, 7 > classical = { E, nu, 0.5, -10., -0.1, 20., 0. };
    const StrainGradientVonMises  material( classical.data(), 7, 1 );

    State state{};
    const auto [response, tangents] = evaluate( material, arbitraryDeformation( 1e-2 ), state );

    throwExceptionOnFailure( checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-15 ) &&
                               checkIfEqual( tangents.dQ_dG, Fastor::Tensor< double, 3, 3, 3, 3, 3, 3 >( 0. ), 1e-15 ),
                             "double stress does not vanish for l = 0 in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testFactoryStateDensityAndPropertyValidation()
  {
    using Factory = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory;

    const std::unique_ptr< Material > material(
      Factory::createMaterial( "STRAINGRADIENTVONMISES", properties.data(), 8, 7 ) );

    throwExceptionOnFailure( material->materialNumber == 7 && material->getNumberOfRequiredStateVars() == 7,
                             "factory-created material is inconsistent in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( material->getDensity( nullptr ), 2.5 ),
                             "getDensity() failed in " + std::string( __PRETTY_FUNCTION__ ) );

    State state = { 1., 2., 3., 4., 5., 6., 7. };
    material->initializeYourself( state.data(), 7 );
    throwExceptionOnFailure( state == State{}, "initializeYourself() failed in " + std::string( __PRETTY_FUNCTION__ ) );

    evaluate( *material, arbitraryDeformation( 1e-2 ), state );
    const auto kappa         = material->getStateView( "kappa", state.data() );
    const auto plasticStrain = material->getStateView( "plastic strain", state.data() );
    throwExceptionOnFailure( kappa.stateSize == 1 && kappa.stateLocation == &state[6] && plasticStrain.stateSize == 6 &&
                               plasticStrain.stateLocation == state.data(),
                             "state views failed in " + std::string( __PRETTY_FUNCTION__ ) );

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

    throwExceptionOnFailure( throws( [&] { StrainGradientVonMises( properties.data(), 6, 1 ); } ),
                             "too few properties did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const auto with = []( int index, double value ) {
      auto modified   = properties;
      modified[index] = value;
      return modified;
    };

    const std::vector< std::pair< std::string, std::array< double, 8 > > > inadmissible = {
      { "negative Young's modulus", with( 0, -1. ) },
      { "Poisson's ratio of 0.5", with( 1, 0.5 ) },
      { "zero yield stress", with( 2, 0. ) },
      { "negative rate of the exponential term", with( 5, -1. ) },
      { "negative internal length", with( 6, -1. ) },
      // d fy / d kappa <= -3 G: by the linear term, and by the exponential term at kappa = 0
      { "snap back by linear softening", with( 3, -3. * mu ) },
      { "snap back by exponential softening", with( 5, 3. * mu / 0.1 ) },
    };
    for ( const auto& [what, modified] : inadmissible )
      throwExceptionOnFailure( throws( [&] { StrainGradientVonMises( modified.data(), 8, 1 ); } ),
                               what + " did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const StrainGradientVonMises noDensity( properties.data(), 7, 1 );
    throwExceptionOnFailure( throws( [&] { noDensity.getDensity( nullptr ); } ),
                             "getDensity() without density did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testElasticRangeIsStrainGradientLinearElastic,
    testFirstGradientPartIsVonMises,
    testSimpleShearWithLinearSoftening,
    testDoubleStressIsElastic,
    testTangentsAgainstNumericalDifferentiation,
    testStateUpdateAndElasticUnloading,
    testZeroLengthIsClassicalPlasticity,
    testFactoryStateDensityAndPropertyValidation,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
