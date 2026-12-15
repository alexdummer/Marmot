#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientFiniteStrainVonMises.h"
#include "Marmot/StrainGradientHyperelasticity.h"
#include "Marmot/StrainGradientVonMises.h"
#include "Marmot/VonMises.h"
#include <Eigen/Geometry>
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
  constexpr double lambda = E * nu / ( ( 1. + nu ) * ( 1. - 2. * nu ) );

  // E, nu, yieldStress, HLin, deltaYieldStress, delta, l, rho: linear and exponential softening
  const std::array< double, 8 > properties = { E, nu, 0.5, -10., -0.1, 20., length, 2.5 };

  // hardening, for steps far into the plastic range at finite strains
  const std::array< double, 7 > hardening = { E, nu, 0.5, 5., 1., 10., length };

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

  Eigen::Matrix3d matrix( const Fastor::Tensor< double, 3, 3 >& T )
  {
    Eigen::Matrix3d M;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        M( i, j ) = T( i, j );
    return M;
  }

  double maxAbs( const Eigen::MatrixXd& M )
  {
    return M.cwiseAbs().maxCoeff();
  }

  // Along a path with fixed principal axes, the exponential map is exact: the model is the classical one in the
  // logarithmic strains, also at large strains. With F = diag( exp( eps ) ), the Kirchhoff stress tau = P F^T, the
  // equivalent plastic strain, the plastic strain and the energies are those of VonMisesModel for the logarithmic
  // strain increments.
  void testCoaxialPathIsClassicalModelInLogarithmicStrains()
  {
    const StrainGradientFiniteStrainVonMises material( hardening.data(), 7, 1 );
    const VonMisesModel                      classical( hardening.data(), 6, 1 );

    // logarithmic principal strain increments: tension, compression in another direction, and unloading
    const Eigen::Vector3d                                  tension( 0.04, -0.015, -0.01 );
    const Eigen::Vector3d                                  compression( -0.01, 0.05, -0.03 );
    const Eigen::Vector3d                                  unloading = -0.001 * compression;
    const std::vector< std::pair< Eigen::Vector3d, int > > path      = { { tension, 6 },
                                                                         { compression, 6 },
                                                                         { unloading, 2 } };

    State                        state{};
    double                       classicalKappa = 0.;
    MaterialHypoElastic::state3D classicalState;
    classicalState.stateVars = &classicalKappa;

    Eigen::Vector3d strain      = Eigen::Vector3d::Zero();
    double          dissipation = 0.;
    int             step = 0, plasticSteps = 0;
    for ( const auto& [increment, nSteps] : path )
      for ( int k = 0; k < nSteps; k++, step++ ) {
        strain += increment;
        Material::Deformation deformation = undeformed();
        for ( int i = 0; i < 3; i++ )
          deformation.F( i, i ) = std::exp( strain( i ) );

        const double kappaOld           = classicalKappa;
        const auto [response, tangents] = evaluate( material, deformation, state );
        dissipation += response.dissipation;

        Marmot::Math::Vector6d increment6 = Marmot::Math::Vector6d::Zero();
        increment6.head( 3 )              = increment;
        Marmot::Math::Matrix6d dStress_dStrain;
        classical.computeStress( classicalState, dStress_dStrain, increment6, { 0., 1. } );
        plasticSteps += classicalKappa > kappaOld;

        const std::string where = " in step " + std::to_string( step ) + " of " + std::string( __PRETTY_FUNCTION__ );

        const Eigen::Matrix3d tau = matrix( response.P ) * matrix( deformation.F ).transpose();
        throwExceptionOnFailure( maxAbs( tau - Marmot::ContinuumMechanics::Voigt::voigtToStress(
                                                 classicalState.stress ) ) < 1e-12,
                                 "Kirchhoff stress differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( state[6], classicalKappa, 1e-13 ),
                                 "equivalent plastic strain differs from VonMisesModel" + where );
        throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity,
                                               classicalState.elasticEnergyDensity,
                                               1e-12 ) &&
                                   checkIfEqual( dissipation, classicalState.dissipation, 1e-12 ),
                                 "energies differ from VonMisesModel" + where );

        Marmot::Math::Vector6d
          plasticStrain = -Marmot::ContinuumMechanics::Elasticity::Isotropic::complianceTensor( E, nu ) *
                          classicalState.stress;
        plasticStrain.head( 3 ) += strain;
        throwExceptionOnFailure( checkIfEqual< double >( Eigen::Map< const Marmot::Math::Vector6d >( state.data() ),
                                                         plasticStrain,
                                                         1e-13 ),
                                 "plastic strain failed" + where );
      }

    throwExceptionOnFailure( plasticSteps >= 10 && state[6] > 0.08,
                             "the path does not reach large plastic strains in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // For small strains, the model is StrainGradientVonMises: with a yield strain of 1e-6, all strains of the path are
  // of that order, and the relative differences of stress, double stress and state of the order of the strains.
  void testSmallStrainsAreStrainGradientVonMises()
  {
    const double                             scale = 1e-5;
    std::array< double, 7 >                  small = { E, nu, 0.5 * scale, -10., -0.1 * scale, 20. / scale, length };
    const StrainGradientFiniteStrainVonMises finite( small.data(), 7, 1 );
    const StrainGradientVonMises             reference( small.data(), 7, 1 );

    State finiteState{}, referenceState{};
    for ( int step = 1; step <= 8; step++ ) {
      // proportional loading and then a change of the direction: arbitraryDeformation( step ) up to step 4
      const double          factor      = 2e-3 * scale * std::min( step, 4 );
      Material::Deformation deformation = arbitraryDeformation( factor );
      if ( step > 4 )
        deformation.F( 1, 2 ) += 1e-3 * scale * ( step - 4 );

      const auto a = evaluate( finite, deformation, finiteState );
      const auto b = evaluate( reference, deformation, referenceState );

      const std::string where = " in step " + std::to_string( step ) + " of " + std::string( __PRETTY_FUNCTION__ );

      const double stress = Fastor::norm( b.response.P );
      throwExceptionOnFailure( Fastor::norm( a.response.P - b.response.P ) < 1e-4 * stress,
                               "stress differs from StrainGradientVonMises" + where );
      throwExceptionOnFailure( Fastor::norm( a.response.Q - b.response.Q ) < 1e-4 * Fastor::norm( b.response.Q ),
                               "double stress differs from StrainGradientVonMises" + where );
      throwExceptionOnFailure( std::abs( finiteState[6] - referenceState[6] ) < 1e-4 * referenceState[6] + 1e-18,
                               "equivalent plastic strain differs from StrainGradientVonMises" + where );
      throwExceptionOnFailure( maxAbs( tangentMatrix( a.tangents ) - tangentMatrix( b.tangents ) ) <
                                 1e-4 * maxAbs( tangentMatrix( b.tangents ) ),
                               "tangents differ from StrainGradientVonMises" + where );
    }
    // several times the yield strain
    throwExceptionOnFailure( referenceState[6] > 4. * small[2] / E,
                             "the path is not plastic in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  // The algorithmic tangents of an elastic step and of plastic steps at finite strains, which start from a plastic
  // state, against numerical differentiation.
  void testTangentsAgainstNumericalDifferentiation()
  {
    for ( const auto* theProperties : { properties.data(), hardening.data() } )
      for ( const double size : { 1e-4, 5e-2, 0.2 } ) {
        const StrainGradientFiniteStrainVonMises material( theProperties, 7, 1 );

        State                 committed{};
        Material::Deformation first = undeformed();
        first.F( 0, 0 ) += 0.5 * size;
        first.F( 1, 2 ) -= 0.3 * size;
        evaluate( material, first, committed );

        const auto deformation = arbitraryDeformation( size );

        State state                     = committed;
        const auto [response, tangents] = evaluate( material, deformation, state );
        const bool plastic              = state[6] > committed[6];

        const std::string where = Marmot::Utilities::MakeString()
                                  << " for the size " << size << ( plastic ? " (plastic)" : " (elastic)" ) << " in "
                                  << __PRETTY_FUNCTION__;
        throwExceptionOnFailure( plastic == ( size > 1e-3 ), "unexpected kind of step" + where );

        // each evaluation starts from the state at the beginning of the increment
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

        throwExceptionOnFailure( maxAbs( analytical - numerical ) < 1e-6 * maxAbs( numerical ),
                                 "tangents do not match numerical differentiation" + where );

        // an incremental potential exists (associated flow, exponential map, isotropy): the tangent is symmetric
        throwExceptionOnFailure( maxAbs( analytical - analytical.transpose() ) < 1e-10 * maxAbs( analytical ),
                                 "tangent is not symmetric" + where );
      }
  }

  // Objectivity: a superposed rotation, F -> R F and G_iJK -> R_ij G_jJK, rotates the stress and the double stress and
  // leaves the energies and the state unchanged.
  void testObjectivity()
  {
    const StrainGradientFiniteStrainVonMises material( hardening.data(), 7, 1 );
    const Eigen::Matrix3d R = Eigen::AngleAxisd( 0.8, Eigen::Vector3d( 1., -2., 0.5 ).normalized() ).toRotationMatrix();

    State committed{};
    evaluate( material, arbitraryDeformation( 0.05 ), committed );

    const auto            deformation = arbitraryDeformation( 0.15 );
    Material::Deformation rotated;
    rotated.F.zeros();
    rotated.G.zeros();
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        for ( int J = 0; J < 3; J++ ) {
          rotated.F( i, J ) += R( i, j ) * deformation.F( j, J );
          for ( int K = 0; K < 3; K++ )
            rotated.G( i, J, K ) += R( i, j ) * deformation.G( j, J, K );
        }

    State      a = committed, b = committed;
    const auto original = evaluate( material, deformation, a );
    const auto turned   = evaluate( material, rotated, b );

    Fastor::Tensor< double, 3, 3 >    P( 0. );
    Fastor::Tensor< double, 3, 3, 3 > Q( 0. );
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        for ( int J = 0; J < 3; J++ ) {
          P( i, J ) += R( i, j ) * original.response.P( j, J );
          for ( int K = 0; K < 3; K++ )
            Q( i, J, K ) += R( i, j ) * original.response.Q( j, J, K );
        }

    const std::string where = " in " + std::string( __PRETTY_FUNCTION__ );
    throwExceptionOnFailure( a[6] > committed[6], "the step is not plastic" + where );
    throwExceptionOnFailure( Fastor::norm( turned.response.P - P ) < 1e-12 * Fastor::norm( P ) &&
                               Fastor::norm( turned.response.Q - Q ) < 1e-12 * Fastor::norm( Q ),
                             "stress or double stress do not rotate" + where );
    throwExceptionOnFailure( checkIfEqual( turned.response.elasticEnergyDensity,
                                           original.response.elasticEnergyDensity,
                                           1e-12 ) &&
                               checkIfEqual( turned.response.dissipation, original.response.dissipation, 1e-12 ),
                             "energies change with a rotation" + where );
    throwExceptionOnFailure( checkIfEqual< double >( Eigen::Map< const Eigen::Matrix< double, 7, 1 > >( a.data() ),
                                                     Eigen::Map< const Eigen::Matrix< double, 7, 1 > >( b.data() ),
                                                     1e-13 ),
                             "state changes with a rotation" + where );
  }

  // The second gradient part is the one of StrainGradientHyperelasticity: the double stress, its tangents and the
  // contribution of the strain gradient to the stress agree; and a plastic step is isochoric: tr ln C^p = 0.
  void testSecondGradientPartAndIsochoricFlow()
  {
    const StrainGradientFiniteStrainVonMises material( hardening.data(), 7, 1 );
    const std::array< double, 3 >            hyperProperties = { lambda + 2. / 3. * mu, mu, length };
    const StrainGradientHyperelasticity      hyperelastic( hyperProperties.data(), 3, 1 );

    const auto deformation = arbitraryDeformation( 0.15 );
    auto       homogeneous = deformation;
    homogeneous.G.zeros();

    State      state{}, homogeneousState{};
    const auto withGradient    = evaluate( material, deformation, state );
    const auto withoutGradient = evaluate( material, homogeneous, homogeneousState );

    const Material::TimeIncrement  timeIncrement = { 0., 1. };
    Material::ConstitutiveResponse h, h0;
    Material::AlgorithmicModuli    ht, h0t;
    hyperelastic.computeStress( h, ht, deformation, timeIncrement );
    hyperelastic.computeStress( h0, h0t, homogeneous, timeIncrement );

    const std::string where = " in " + std::string( __PRETTY_FUNCTION__ );
    throwExceptionOnFailure( state[6] > 0.05, "the step is not plastic" + where );
    throwExceptionOnFailure( Fastor::norm( withGradient.response.Q - h.Q ) < 1e-12 * Fastor::norm( h.Q ),
                             "double stress differs from StrainGradientHyperelasticity" + where );
    throwExceptionOnFailure( Fastor::norm( ( withGradient.response.P - withoutGradient.response.P ) - ( h.P - h0.P ) ) <
                               1e-12 * Fastor::norm( h.P - h0.P ),
                             "stress of the strain gradient differs from StrainGradientHyperelasticity" + where );

    Eigen::MatrixXd difference = tangentMatrix( withGradient.tangents ) - tangentMatrix( ht );
    difference.topLeftCorner( 9, 9 ) -= tangentMatrix( withoutGradient.tangents ).topLeftCorner( 9, 9 ) -
                                        tangentMatrix( h0t ).topLeftCorner( 9, 9 );
    throwExceptionOnFailure( maxAbs( difference ) < 1e-10 * maxAbs( tangentMatrix( ht ) ),
                             "tangents of the strain gradient differ from StrainGradientHyperelasticity" + where );

    throwExceptionOnFailure( std::abs( state[0] + state[1] + state[2] ) < 1e-13,
                             "plastic flow is not isochoric" + where );
  }

  // The state is updated in place. With the updated state, the same deformation is an elastic step with the same
  // response, and a small step back unloads elastically (with hardening: softening would exhaust the yield stress).
  void testStateUpdateAndElasticUnloading()
  {
    const StrainGradientFiniteStrainVonMises material( hardening.data(), 7, 1 );
    const auto                               deformation = arbitraryDeformation( 0.1 );

    State      state{};
    const auto plastic = evaluate( material, deformation, state );
    throwExceptionOnFailure( state[6] > 1e-2 && plastic.response.dissipation > 0.,
                             "the step is not plastic in " + std::string( __PRETTY_FUNCTION__ ) );

    const State updated  = state;
    const auto  repeated = evaluate( material, deformation, state );
    throwExceptionOnFailure( Fastor::norm( repeated.response.P - plastic.response.P ) <
                                 1e-10 * Fastor::norm( plastic.response.P ) &&
                               checkIfEqual( repeated.response.Q, plastic.response.Q, 1e-15 ),
                             "response changes with the updated state in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( std::abs( state[6] - updated[6] ) < 1e-14 && repeated.response.dissipation < 1e-12,
                             "plastic flow with the updated state in " + std::string( __PRETTY_FUNCTION__ ) );

    // unloading: 1 % of the way back
    Material::Deformation back = deformation;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        back.F( i, j ) -= 0.01 * ( deformation.F( i, j ) - ( i == j ? 1. : 0. ) );

    State      unloadedState = updated;
    const auto unloaded      = evaluate( material, back, unloadedState );
    throwExceptionOnFailure( unloadedState == updated && unloaded.response.dissipation == 0.,
                             "plastic flow in unloading in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testInvertedVolumeThrows()
  {
    const StrainGradientFiniteStrainVonMises material( properties.data(), 8, 1 );
    Material::Deformation                    deformation = undeformed();
    deformation.F( 2, 2 )                                = -1.;
    State state{};
    bool  thrown = false;
    try {
      evaluate( material, deformation, state );
    }
    catch ( const Marmot::Utilities::StressUpdateFailed& ) {
      thrown = true;
    }
    throwExceptionOnFailure( thrown, "det F < 0 did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testFactoryStateDensityAndPropertyValidation()
  {
    using Factory = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory;

    const std::unique_ptr< Material > material(
      Factory::createMaterial( "STRAINGRADIENTFINITESTRAINVONMISES", properties.data(), 8, 7 ) );

    throwExceptionOnFailure( material->materialNumber == 7 && material->getNumberOfRequiredStateVars() == 7,
                             "factory-created material is inconsistent in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( material->getDensity( nullptr ), 2.5 ),
                             "getDensity() failed in " + std::string( __PRETTY_FUNCTION__ ) );

    State state{};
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

    throwExceptionOnFailure( throws( [&] { StrainGradientFiniteStrainVonMises( properties.data(), 6, 1 ); } ),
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
      { "snap back by linear softening", with( 3, -3. * mu ) },
      { "snap back by exponential softening", with( 5, 3. * mu / 0.1 ) },
    };
    for ( const auto& [what, modified] : inadmissible )
      throwExceptionOnFailure( throws( [&] { StrainGradientFiniteStrainVonMises( modified.data(), 8, 1 ); } ),
                               what + " did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const StrainGradientFiniteStrainVonMises noDensity( properties.data(), 7, 1 );
    throwExceptionOnFailure( throws( [&] { noDensity.getDensity( nullptr ); } ),
                             "getDensity() without density did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testCoaxialPathIsClassicalModelInLogarithmicStrains,
    testSmallStrainsAreStrainGradientVonMises,
    testTangentsAgainstNumericalDifferentiation,
    testObjectivity,
    testSecondGradientPartAndIsochoricFlow,
    testStateUpdateAndElasticUnloading,
    testInvertedVolumeThrows,
    testFactoryStateDensityAndPropertyValidation,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
