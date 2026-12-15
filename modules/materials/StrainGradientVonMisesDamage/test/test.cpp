#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientLinearElastic.h"
#include "Marmot/StrainGradientVonMisesDamage.h"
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

  constexpr double yieldStress = 0.5;
  constexpr double epsilonF    = 4e-3;

  // E, nu, yieldStress, epsilonF, l, beta, eta, rho
  std::array< double, 8 > properties( double beta, double eta = 0. )
  {
    return { E, nu, yieldStress, epsilonF, length, beta, eta, 2.5 };
  }

  /// The interaction function: linear for eta = 0, else the one of Poh & Sun (2017) with R = 1 - beta.
  double interactions( double omega, double beta, double eta )
  {
    if ( eta == 0. )
      return 1. - beta * omega;
    return ( beta * std::exp( -eta * omega ) + 1. - beta - std::exp( -eta ) ) / ( 1. - std::exp( -eta ) );
  }

  /// The derivative of the interaction function with respect to the damage.
  double interactionsDerivative( double omega, double beta, double eta )
  {
    if ( eta == 0. )
      return -beta;
    return -beta * eta * std::exp( -eta * omega ) / ( 1. - std::exp( -eta ) );
  }

  /// The pairs ( beta, eta ) of the tests: linear and exponentially decreasing interactions.
  const std::vector< std::pair< double, double > > couplings = { { 0., 0. },
                                                                 { 0.4, 0. },
                                                                 { 1., 0. },
                                                                 { 0.4, 5. },
                                                                 { 1., 5. } };

  // plastic strain (6), kappa, omega, dissipated energy
  using State              = std::array< double, 9 >;
  constexpr int kappaIndex = 6, omegaIndex = 7, dissipatedEnergyIndex = 8;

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
    const auto                         theProperties = properties( 1. );
    const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );
    const std::array< double, 3 >      elasticProperties = { E, nu, length };
    const StrainGradientLinearElastic  elastic( elasticProperties.data(), 3, 1 );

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
                             "plastic flow or damage in the elastic range in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // The effective stress is the stress of the classical model without hardening: along a strain path with loading, a
  // change of the direction and unloading, the stress is ( 1 - omega ) times the one of VonMisesModel, which is driven
  // by the strain increments, and the damage follows from its equivalent plastic strain.
  void testEffectiveStressIsIdealVonMises()
  {
    const auto                         theProperties = properties( 1. );
    const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );
    const std::array< double, 6 >      idealPlasticity = { E, nu, yieldStress, 0., 0., 0. };
    const VonMisesModel                classical( idealPlasticity.data(), 6, 1 );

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
        const double omegaOld           = state[omegaIndex];
        const auto [response, tangents] = evaluate( material, homogeneousStrain( strain ), state );
        dissipation += response.dissipation;

        Marmot::Math::Matrix6d dStress_dStrain;
        classical.computeStress( classicalState, dStress_dStrain, increment, { 0., 1. } );
        const bool plastic = classicalKappa > kappaOld;
        ( plastic ? plasticSteps : elasticSteps )++;

        const std::string where = " in step " + std::to_string( plasticSteps + elasticSteps ) + " of " +
                                  std::string( __PRETTY_FUNCTION__ );

        const double omega = 1. - std::exp( -classicalKappa / epsilonF );

        throwExceptionOnFailure( checkIfEqual( state[kappaIndex], classicalKappa, 1e-13 ),
                                 "equivalent plastic strain differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( state[omegaIndex], omega, 1e-13 ), "damage failed" + where );
        throwExceptionOnFailure( checkIfEqual< double >( voigt( response.P ),
                                                         ( 1. - omega ) * classicalState.stress,
                                                         1e-12 ),
                                 "stress differs from the damaged one of VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity,
                                               ( 1. - omega ) * classicalState.elasticEnergyDensity,
                                               1e-13 ),
                                 "free energy density differs from the damaged one of VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-15 ),
                                 "double stress without a strain gradient" + where );

        // plastic work and the energy released by the damage
        throwExceptionOnFailure( checkIfEqual( response.dissipation,
                                               ( yieldStress * epsilonF + classicalState.elasticEnergyDensity ) *
                                                 ( omega - omegaOld ),
                                               1e-14 ) &&
                                   ( plastic ? response.dissipation > 0. : response.dissipation == 0. ),
                                 "dissipation failed" + where );
        throwExceptionOnFailure( checkIfEqual( state[dissipatedEnergyIndex], dissipation, 1e-14 ),
                                 "dissipated energy failed" + where );

        // the plastic strain is the strain without the elastic strain
        const Marmot::Math::Vector6d
          plasticStrain = strain - Marmot::ContinuumMechanics::Elasticity::Isotropic::complianceTensor( E, nu ) *
                                     classicalState.stress;
        throwExceptionOnFailure( checkIfEqual< double >( Eigen::Map< const Marmot::Math::Vector6d >( state.data() ),
                                                         plasticStrain,
                                                         1e-14 ),
                                 "plastic strain failed" + where );

        // elastic steps: the stiffness is the damaged elastic one
        if ( !plastic ) {
          Marmot::Math::Matrix6d tangent;
          const int              index[6][2] = { { 0, 0 }, { 1, 1 }, { 2, 2 }, { 0, 1 }, { 0, 2 }, { 1, 2 } };
          for ( int a = 0; a < 6; a++ )
            for ( int b = 0; b < 6; b++ )
              tangent( a, b ) = tangents.dP_dF( index[a][0], index[a][1], index[b][0], index[b][1] );
          throwExceptionOnFailure( checkIfEqual< double >( tangent, ( 1. - omega ) * dStress_dStrain, 1e-10 ),
                                   "tangent of an elastic step is not the damaged elastic stiffness" + where );
        }
      }

    throwExceptionOnFailure( plasticSteps >= 8 && elasticSteps >= 3,
                             "the strain path does not cover plastic and elastic steps in " +
                               std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( state[omegaIndex] > 0.5, "little damage in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // Simple shear: with the shear yield stress tauY = fy / sqrt( 3 ), gammaY = tauY / G, kappa = gammaP / sqrt( 3 ) and
  // gammaF = sqrt( 3 ) epsilonF,
  //
  //   gammaP = gamma - gammaY,   tau = tauY exp( -gammaP / gammaF ),   d tau / d gamma = -tau / gammaF,
  //
  // and the dissipation ( tauY gammaF + tauY^2 / ( 2 G ) ) omega is the work of the stress without the free energy
  // ( 1 - omega ) tauY^2 / ( 2 G ), whatever the size of the steps.
  void testSimpleShearWithExponentialSoftening()
  {
    const auto                         theProperties = properties( 1. );
    const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );

    const double tauY   = yieldStress / std::sqrt( 3. );
    const double gammaY = tauY / mu;
    const double gammaF = std::sqrt( 3. ) * epsilonF;

    for ( double gamma : { 0.5 * gammaY, 2. * gammaY, 5. * gammaY, gammaY + 40. * gammaF } )
      for ( int nSteps : { 1, 7 } ) {
        State      state{};
        Evaluation result;
        for ( int step = 1; step <= nSteps; step++ ) {
          Material::Deformation deformation = undeformed();
          deformation.F( 0, 1 ) += gamma * step / nSteps;
          result = evaluate( material, deformation, state );
        }
        const auto& [response, tangents] = result;

        const double gammaP  = std::max( gamma - gammaY, 0. );
        const double omega   = 1. - std::exp( -gammaP / gammaF );
        const double tau     = ( 1. - omega ) * std::min( mu * gamma, tauY );
        const double tangent = gammaP > 0. ? -tau / gammaF : mu;

        Fastor::Tensor< double, 3, 3 > P( 0. );
        P( 0, 1 ) = P( 1, 0 ) = tau;

        const std::string where = Marmot::Utilities::MakeString() << " for gamma = " << gamma << " in " << nSteps
                                                                  << " steps in " << __PRETTY_FUNCTION__;

        throwExceptionOnFailure( checkIfEqual( response.P, P, 1e-13 ), "shear stress failed" + where );
        throwExceptionOnFailure( checkIfEqual( state[kappaIndex], gammaP / std::sqrt( 3. ), 1e-14 ),
                                 "equivalent plastic strain failed" + where );
        throwExceptionOnFailure( checkIfEqual( state[3], gammaP, 1e-14 ), "plastic shear strain failed" + where );
        throwExceptionOnFailure( checkIfEqual( state[omegaIndex], omega, 1e-13 ), "damage failed" + where );
        throwExceptionOnFailure( checkIfEqual( tangents.dP_dF( 0, 1, 0, 1 ), tangent, 1e-11 ) &&
                                   checkIfEqual( tangents.dP_dF( 0, 1, 1, 0 ), tangent, 1e-11 ),
                                 "tangent failed" + where );
        throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity,
                                               ( 1. - omega ) * 0.5 * std::pow( std::min( mu * gamma, tauY ), 2 ) / mu,
                                               1e-14 ),
                                 "free energy density failed" + where );
        throwExceptionOnFailure( checkIfEqual( state[dissipatedEnergyIndex],
                                               ( tauY * gammaF + 0.5 * tauY * tauY / mu ) * omega,
                                               1e-14 ),
                                 "dissipated energy failed" + where );
      }

    // far beyond the softening strain, no strength is left
    State                 state{};
    Material::Deformation deformation = undeformed();
    deformation.F( 0, 1 ) += gammaY + 40. * gammaF;
    const auto [response, tangents] = evaluate( material, deformation, state );
    throwExceptionOnFailure( checkIfEqual( response.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ) &&
                               state[omegaIndex] > 1. - 1e-15,
                             "stress of the damaged material failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // The second gradient part: a strain gradient causes the double stress of the linear elastic model, but neither a
  // stress nor plastic flow nor damage, however large it is; and the damage reduces the double stress by the factor
  // g( omega ), and releases the energy -g'( omega ) psi_g omega.
  void testDoubleStressAndItsDamage()
  {
    // u_1 = 1/2 g X_2^2: only G_122 = g
    const double          g              = 0.5;
    Material::Deformation strainGradient = undeformed();
    strainGradient.G( 0, 1, 1 )          = g;

    Fastor::Tensor< double, 3, 3, 3 > elasticQ( 0. );
    elasticQ( 0, 1, 1 )         = length * length * mu * g;
    elasticQ( 1, 0, 1 )         = length * length * mu * g;
    const double gradientEnergy = 0.5 * length * length * mu * g * g;

    const double tauY   = yieldStress / std::sqrt( 3. );
    const double gammaF = std::sqrt( 3. ) * epsilonF;

    for ( const auto& [beta, eta] : couplings ) {
      const auto                         theProperties = properties( beta, eta );
      const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );

      const std::string where = Marmot::Utilities::MakeString()
                                << " for beta = " << beta << ", eta = " << eta << " in " << __PRETTY_FUNCTION__;

      State state{};
      const auto [response, tangents] = evaluate( material, strainGradient, state );

      throwExceptionOnFailure( checkIfEqual( response.Q, elasticQ, 1e-13 ),
                               "double stress of a shear strain gradient failed" + where );
      throwExceptionOnFailure( checkIfEqual( response.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ) &&
                                 state == State{},
                               "a pure strain gradient causes stress, plastic flow or damage" + where );
      throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, gradientEnergy, 1e-14 ),
                               "energy density failed" + where );

      // the same strain gradient with a shear strain beyond the yield stress
      Material::Deformation deformation = strainGradient;
      deformation.F( 0, 1 ) += tauY / mu + 1.5 * gammaF;
      const double omega = 1. - std::exp( -1.5 );
      const double g     = interactions( omega, beta, eta );

      const auto damaged = evaluate( material, deformation, state );
      throwExceptionOnFailure( checkIfEqual( state[omegaIndex], omega, 1e-13 ), "damage failed" + where );
      throwExceptionOnFailure( checkIfEqual( damaged.response.Q,
                                             Fastor::Tensor< double, 3, 3, 3 >( g * elasticQ ),
                                             1e-13 ),
                               "double stress of the damaged material failed" + where );
      throwExceptionOnFailure( checkIfEqual( damaged.response.elasticEnergyDensity,
                                             ( 1. - omega ) * 0.5 * tauY * tauY / mu + g * gradientEnergy,
                                             1e-14 ),
                               "free energy density of the damaged material failed" + where );
      throwExceptionOnFailure( checkIfEqual( damaged.response.dissipation,
                                             ( tauY * gammaF + 0.5 * tauY * tauY / mu -
                                               interactionsDerivative( omega, beta, eta ) * gradientEnergy ) *
                                               omega,
                                             1e-14 ),
                               "dissipation failed" + where );

      // the stiffness of the second gradient part is damaged, too
      Fastor::Tensor< double, 3, 3, 3, 3, 3, 3 > dQ_dG = tangents.dQ_dG;
      dQ_dG *= g;
      throwExceptionOnFailure( checkIfEqual( damaged.tangents.dQ_dG, dQ_dG, 1e-12 ),
                               "tangent of the double stress failed" + where );
    }
  }

  // The algorithmic tangents of a plastic step that starts from a plastic state, with loading in another direction.
  void testTangentsAgainstNumericalDifferentiation()
  {
    for ( const auto& [beta, eta] : couplings ) {
      const auto                         theProperties = properties( beta, eta );
      const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );

      const std::string where = Marmot::Utilities::MakeString()
                                << " for beta = " << beta << ", eta = " << eta << " in " << __PRETTY_FUNCTION__;

      State                 committed{};
      Material::Deformation first = undeformed();
      first.F( 0, 0 ) += 4e-3;
      first.F( 1, 2 ) -= 3e-3;
      evaluate( material, first, committed );
      throwExceptionOnFailure( committed[omegaIndex] > 0.1, "the first step is not plastic" + where );

      const auto deformation = arbitraryDeformation( 3e-3 );

      State state                     = committed;
      const auto [response, tangents] = evaluate( material, deformation, state );
      throwExceptionOnFailure( state[omegaIndex] > committed[omegaIndex] + 0.1 && state[omegaIndex] < 0.9,
                               "the second step is not plastic" + where );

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

      // the exponential damage law is strongly curved: the central differences are accurate to some 1e-6
      throwExceptionOnFailure( checkIfEqual( analytical, numerical, 1e-5 ),
                               "tangents do not match numerical differentiation" + where );

      // the stress does not depend on the strain gradient; the double stress depends on the strain by its damage
      throwExceptionOnFailure( analytical.topRightCorner( 9, 27 ).isZero( 0. ), "dP_dG does not vanish" + where );
      throwExceptionOnFailure( ( analytical.bottomLeftCorner( 27, 9 ).norm() > 1. ) == ( beta > 0. ),
                               "dQ_dF failed" + where );

      // the damage softens: the tangent is not positive definite
      throwExceptionOnFailure( Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd >(
                                 0.5 * ( analytical + analytical.transpose() ) )
                                   .eigenvalues()( 0 ) < -1.,
                               "the tangent of a plastic step does not soften" + where );
    }
  }

  // The work of the stresses is the free energy and the dissipation. The energy released by the damage is integrated
  // with the energy release rate at the end of the steps: the balance holds up to an error that is proportional to
  // the size of the steps. And no step dissipates a negative amount.
  void testEnergyBalance()
  {
    for ( const auto& [beta, eta] : std::vector< std::pair< double, double > >{ { 0., 0. }, { 1., 0. }, { 1., 5. } } ) {
      const auto                         theProperties = properties( beta, eta );
      const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );

      const std::string where = Marmot::Utilities::MakeString()
                                << " for beta = " << beta << ", eta = " << eta << " in " << __PRETTY_FUNCTION__;

      const Eigen::VectorXd reference = pack( undeformed() );
      const Eigen::VectorXd loading   = pack( arbitraryDeformation( 5e-3 ) ) - reference;
      Eigen::VectorXd       turn      = loading;
      turn.head( 9 ) *= 0.2; // the strain gradient grows with little change of the strain
      turn.tail( 27 ) *= 2.;

      std::vector< double > errors;
      for ( int nSteps : { 50, 100, 200 } ) {
        State           state{};
        Eigen::VectorXd x = reference, stresses = Eigen::VectorXd::Zero( 36 );
        double          work = 0., energy = 0.;
        for ( const auto& direction : { loading, turn } )
          for ( int step = 0; step < nSteps; step++ ) {
            const Eigen::VectorXd increment = direction / nSteps;
            x += increment;
            const auto      result = evaluate( material, unpack( x ), state );
            Eigen::VectorXd updated( 36 );
            updated.head( 9 )  = Eigen::Map< const Eigen::VectorXd >( result.response.P.data(), 9 );
            updated.tail( 27 ) = Eigen::Map< const Eigen::VectorXd >( result.response.Q.data(), 27 );
            work += 0.5 * ( stresses + updated ).dot( increment );
            stresses = updated;
            energy   = result.response.elasticEnergyDensity;
            throwExceptionOnFailure( result.response.dissipation >= 0., "negative dissipation" + where );
          }
        throwExceptionOnFailure( state[omegaIndex] > 0.8 && state[omegaIndex] < 0.99,
                                 "the damage at the end of the path failed" + where );
        errors.push_back( std::abs( work - energy - state[dissipatedEnergyIndex] ) / work );
      }

      throwExceptionOnFailure( errors.back() < 5e-3,
                               Marmot::Utilities::MakeString()
                                 << "error of the energy balance " << errors.back() << where );
      for ( size_t i = 1; i < errors.size(); i++ )
        throwExceptionOnFailure( errors[i] < 0.6 * errors[i - 1],
                                 Marmot::Utilities::MakeString()
                                   << "the error of the energy balance does not decrease with the steps: "
                                   << errors[i - 1] << ", " << errors[i] << where );
    }
  }

  // The state is updated in place. With the updated state, the same deformation is an elastic step with the same
  // response, and a small step back unloads with the damaged stiffness.
  void testStateUpdateAndElasticUnloading()
  {
    const double                       beta          = 0.4;
    const auto                         theProperties = properties( beta );
    const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );
    const auto                         deformation = arbitraryDeformation( 3e-3 );

    State      state{};
    const auto plastic = evaluate( material, deformation, state );
    throwExceptionOnFailure( state[omegaIndex] > 0.1 && plastic.response.dissipation > 0.,
                             "the step is not plastic in " + std::string( __PRETTY_FUNCTION__ ) );

    // the plastic strain is deviatoric
    throwExceptionOnFailure( std::abs( state[0] + state[1] + state[2] ) < 1e-15,
                             "plastic strain is not deviatoric in " + std::string( __PRETTY_FUNCTION__ ) );

    const State updated  = state;
    const auto  repeated = evaluate( material, deformation, state );
    throwExceptionOnFailure( checkIfEqual( repeated.response.P, plastic.response.P, 1e-12 ) &&
                               checkIfEqual( repeated.response.Q, plastic.response.Q, 1e-15 ),
                             "response changes with the updated state in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual< double >( Eigen::Map< const Eigen::Matrix< double, 9, 1 > >( state.data() ),
                                                     Eigen::Map< const Eigen::Matrix< double, 9, 1 > >(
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

    const std::array< double, 3 >     elasticProperties = { E, nu, length };
    const StrainGradientLinearElastic elastic( elasticProperties.data(), 3, 1 );
    Material::ConstitutiveResponse    reference;
    Material::AlgorithmicModuli       referenceTangents;
    const Material::TimeIncrement     timeIncrement = { 0., 1. };
    elastic.computeStress( reference, referenceTangents, deformation, timeIncrement );

    const double omega = state[omegaIndex];
    referenceTangents.dP_dF *= 1. - omega;
    referenceTangents.dQ_dG *= 1. - beta * omega;
    throwExceptionOnFailure( checkIfEqual< double >( tangentMatrix( unloaded.tangents ),
                                                     tangentMatrix( referenceTangents ),
                                                     1e-11 ),
                             "tangents of unloading are not the damaged elastic ones in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  void testZeroLengthIsClassicalDamagePlasticity()
  {
    const std::array< double, 6 >      classical = { E, nu, yieldStress, epsilonF, 0., 1. };
    const StrainGradientVonMisesDamage material( classical.data(), 6, 1 );

    State state{};
    const auto [response, tangents] = evaluate( material, arbitraryDeformation( 3e-3 ), state );

    throwExceptionOnFailure( state[omegaIndex] > 0.1 &&
                               checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-15 ) &&
                               checkIfEqual( tangents.dQ_dG,
                                             Fastor::Tensor< double, 3, 3, 3, 3, 3, 3 >( 0. ),
                                             1e-15 ) &&
                               checkIfEqual( tangents.dQ_dF, Fastor::Tensor< double, 3, 3, 3, 3, 3 >( 0. ), 1e-15 ),
                             "double stress does not vanish for l = 0 in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testFactoryStateDensityAndPropertyValidation()
  {
    using Factory = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory;

    const auto                        theProperties = properties( 0.4 );
    const std::unique_ptr< Material > material(
      Factory::createMaterial( "STRAINGRADIENTVONMISESDAMAGE", theProperties.data(), 8, 7 ) );

    throwExceptionOnFailure( material->materialNumber == 7 && material->getNumberOfRequiredStateVars() == 9,
                             "factory-created material is inconsistent in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( material->getDensity( nullptr ), 2.5 ),
                             "getDensity() failed in " + std::string( __PRETTY_FUNCTION__ ) );

    State state = { 1., 2., 3., 4., 5., 6., 7., 8., 9. };
    material->initializeYourself( state.data(), 9 );
    throwExceptionOnFailure( state == State{}, "initializeYourself() failed in " + std::string( __PRETTY_FUNCTION__ ) );

    evaluate( *material, arbitraryDeformation( 3e-3 ), state );
    const auto kappa            = material->getStateView( "kappa", state.data() );
    const auto omega            = material->getStateView( "omega", state.data() );
    const auto dissipatedEnergy = material->getStateView( "dissipated energy", state.data() );
    const auto plasticStrain    = material->getStateView( "plastic strain", state.data() );
    throwExceptionOnFailure( kappa.stateSize == 1 && kappa.stateLocation == &state[kappaIndex] &&
                               omega.stateSize == 1 && omega.stateLocation == &state[omegaIndex] &&
                               dissipatedEnergy.stateSize == 1 &&
                               dissipatedEnergy.stateLocation == &state[dissipatedEnergyIndex] &&
                               plasticStrain.stateSize == 6 && plasticStrain.stateLocation == state.data(),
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

    throwExceptionOnFailure( throws( [&] { StrainGradientVonMisesDamage( theProperties.data(), 4, 1 ); } ),
                             "too few properties did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const auto with = [&]( int index, double value ) {
      auto modified   = theProperties;
      modified[index] = value;
      return modified;
    };

    const std::vector< std::pair< std::string, std::array< double, 8 > > > inadmissible = {
      { "negative Young's modulus", with( 0, -1. ) },
      { "Poisson's ratio of 0.5", with( 1, 0.5 ) },
      { "zero yield stress", with( 2, 0. ) },
      { "zero softening strain", with( 3, 0. ) },
      { "negative internal length", with( 4, -1. ) },
      { "negative coupling of the damage", with( 5, -0.1 ) },
      { "coupling of the damage above 1", with( 5, 1.1 ) },
      { "negative rate of decrease of the interactions", with( 6, -1. ) },
    };
    for ( const auto& [what, modified] : inadmissible )
      throwExceptionOnFailure( throws( [&] { StrainGradientVonMisesDamage( modified.data(), 8, 1 ); } ),
                               what + " did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const StrainGradientVonMisesDamage noDensity( theProperties.data(), 7, 1 );
    throwExceptionOnFailure( throws( [&] { noDensity.getDensity( nullptr ); } ),
                             "getDensity() without density did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // Without the sixth material property the double stress is elastic: the material is the one with beta = 0, also
  // after damage, and it has no density.
  void testElasticDoubleStressIsTheDefault()
  {
    const auto                         elasticDoubleStress = properties( 0. );
    const auto                         damagedDoubleStress = properties( 1. );
    const StrainGradientVonMisesDamage withoutBeta( elasticDoubleStress.data(), 5, 1 );
    const StrainGradientVonMisesDamage elastic( elasticDoubleStress.data(), 8, 1 );
    const StrainGradientVonMisesDamage damaged( damagedDoubleStress.data(), 8, 1 );

    State stateWithoutBeta{}, stateElastic{}, stateDamaged{};
    for ( double factor : { 1e-4, 3e-3, 6e-3 } ) {
      const auto  deformation = arbitraryDeformation( factor );
      const auto  a           = evaluate( withoutBeta, deformation, stateWithoutBeta );
      const auto  b           = evaluate( elastic, deformation, stateElastic );
      const auto  c           = evaluate( damaged, deformation, stateDamaged );
      const auto& omega       = stateWithoutBeta[omegaIndex];

      const std::string where = Marmot::Utilities::MakeString()
                                << " at omega = " << omega << " in " << __PRETTY_FUNCTION__;
      throwExceptionOnFailure( checkIfEqual( a.response.P, b.response.P, 1e-15 ) &&
                                 checkIfEqual( a.response.Q, b.response.Q, 1e-15 ) &&
                                 checkIfEqual( a.tangents.dP_dF, b.tangents.dP_dF, 1e-15 ) &&
                                 checkIfEqual( a.tangents.dQ_dG, b.tangents.dQ_dG, 1e-15 ) &&
                                 checkIfEqual( a.tangents.dQ_dF, b.tangents.dQ_dF, 1e-15 ) &&
                                 stateWithoutBeta == stateElastic,
                               "the material without beta differs from the one with beta = 0" + where );
      const Eigen::Map< const Eigen::VectorXd > defaultQ( a.response.Q.data(), 27 ),
        damagedQ( c.response.Q.data(), 27 );
      if ( omega > 0. )
        throwExceptionOnFailure( ( defaultQ - damagedQ ).norm() > 0.1 * omega * damagedQ.norm(),
                                 "the default double stress is the damaged one" + where );
    }
    throwExceptionOnFailure( stateWithoutBeta[omegaIndex] > 0.1,
                             "the deformation does not damage the material in " + std::string( __PRETTY_FUNCTION__ ) );

    bool threw = false;
    try {
      withoutBeta.getDensity( nullptr );
    }
    catch ( const std::runtime_error& ) {
      threw = true;
    }
    throwExceptionOnFailure( threw,
                             "getDensity() without density did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // The interactions of Poh & Sun: g( 0 ) = 1, g( 1 ) = 1 - beta, decreasing in between and below the linear function
  // for eta > 0; they tend to the linear function for eta -> 0, and for beta = 0 the double stress stays elastic for
  // any eta.
  void testDecreasingInteractions()
  {
    const Material::Deformation strainGradient = [] {
      auto deformation         = undeformed();
      deformation.G( 0, 1, 1 ) = 0.5;
      deformation.F( 0, 1 ) += 6e-3; // beyond the yield strain 3.6e-3
      return deformation;
    }();

    const auto doubleStress = [&]( double beta, double eta, double factor ) {
      const auto                         theProperties = properties( beta, eta );
      const StrainGradientVonMisesDamage material( theProperties.data(), 8, 1 );
      State                              state{};
      auto                               deformation = strainGradient;
      deformation.F( 0, 1 ) *= factor;
      const auto result = evaluate( material, deformation, state );
      return std::pair{ result.response.Q( 0, 1, 1 ), state[omegaIndex] };
    };

    const auto [elasticQ, noDamage] = doubleStress( 0., 0., 0. );
    throwExceptionOnFailure( noDamage == 0.,
                             "the elastic reference is damaged in " + std::string( __PRETTY_FUNCTION__ ) );

    for ( double factor : { 1., 2., 4., 8. } ) {
      const std::string where = Marmot::Utilities::MakeString()
                                << " for the strain factor " << factor << " in " << __PRETTY_FUNCTION__;

      const auto [linear, omega] = doubleStress( 1., 0., factor );
      const double almostLinear  = doubleStress( 1., 1e-6, factor ).first;
      const double poh           = doubleStress( 1., 5., factor ).first;
      const double undamaged     = doubleStress( 0., 5., factor ).first;

      throwExceptionOnFailure( omega > 0.1, "the deformation does not damage the material" + where );
      throwExceptionOnFailure( checkIfEqual( linear, ( 1. - omega ) * elasticQ, 1e-12 ) &&
                                 checkIfEqual( almostLinear, linear, 1e-6 * elasticQ ),
                               "the interactions do not tend to the linear ones for eta -> 0" + where );
      throwExceptionOnFailure( checkIfEqual( poh, interactions( omega, 1., 5. ) * elasticQ, 1e-12 ) && poh < linear &&
                                 poh > 0.,
                               "the interactions of Poh & Sun failed" + where );
      throwExceptionOnFailure( checkIfEqual( undamaged, elasticQ, 1e-12 ),
                               "the double stress for beta = 0 is damaged" + where );
    }

    throwExceptionOnFailure( checkIfEqual( interactions( 0., 0.4, 5. ), 1., 1e-15 ) &&
                               checkIfEqual( interactions( 1., 0.4, 5. ), 0.6, 1e-15 ),
                             "the limits of the interactions failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testElasticRangeIsStrainGradientLinearElastic,
    testEffectiveStressIsIdealVonMises,
    testSimpleShearWithExponentialSoftening,
    testDoubleStressAndItsDamage,
    testTangentsAgainstNumericalDifferentiation,
    testEnergyBalance,
    testStateUpdateAndElasticUnloading,
    testZeroLengthIsClassicalDamagePlasticity,
    testFactoryStateDensityAndPropertyValidation,
    testElasticDoubleStressIsTheDefault,
    testDecreasingInteractions,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
