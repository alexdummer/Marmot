#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientLinearElastic.h"
#include <array>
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
  constexpr double lambda = E * nu / ( ( 1. + nu ) * ( 1. - 2. * nu ) );
  constexpr double mu     = E / ( 2. * ( 1. + nu ) );

  const std::array< double, 4 > properties = { E, nu, length, 2.5 };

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

  /// An arbitrary state with a non-symmetric displacement gradient and a second gradient symmetric in J, K.
  Material::Deformation arbitraryDeformation()
  {
    Material::Deformation deformation;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ ) {
        deformation.F( i, j ) = ( i == j ? 1. : 0. ) + 1e-2 * ( 0.3 + i - 0.7 * j + 0.2 * i * j );
        for ( int k = j; k < 3; k++ ) {
          deformation.G( i, j, k ) = 1e-2 * ( 0.5 - 0.4 * i + 0.3 * j * k + 0.1 * ( j + k ) - 0.25 * i * ( j + k ) );
          deformation.G( i, k, j ) = deformation.G( i, j, k );
        }
      }
    return deformation;
  }

  struct Evaluation {
    Material::ConstitutiveResponse response;
    Material::AlgorithmicModuli    tangents;
  };

  Evaluation evaluate( const Material& material, const Material::Deformation& deformation )
  {
    Evaluation                    result;
    const Material::TimeIncrement timeIncrement = { 0., 1. };
    material.computeStress( result.response, result.tangents, deformation, timeIncrement );
    return result;
  }

  void testUniaxialStrainAndStrainGradient()
  {
    const StrainGradientLinearElastic material( properties.data(), 4, 1 );

    const double eps  = 1e-3;
    const double grad = 2e-3;

    Material::Deformation deformation;
    deformation.F.eye();
    deformation.G.zeros();
    deformation.F( 0, 0 ) += eps;
    deformation.G( 0, 0, 0 ) = grad;

    const auto [response, tangents] = evaluate( material, deformation );

    Fastor::Tensor< double, 3, 3 > P( 0. );
    P( 0, 0 ) = ( lambda + 2. * mu ) * eps;
    P( 1, 1 ) = lambda * eps;
    P( 2, 2 ) = lambda * eps;

    Fastor::Tensor< double, 3, 3, 3 > Q( 0. );
    Q( 0, 0, 0 ) = length * length * ( lambda + 2. * mu ) * grad;
    Q( 1, 1, 0 ) = length * length * lambda * grad;
    Q( 2, 2, 0 ) = length * length * lambda * grad;

    throwExceptionOnFailure( checkIfEqual( response.P, P, 1e-13 ),
                             "stress of uniaxial strain failed in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.Q, Q, 1e-13 ),
                             "double stress of uniaxial strain gradient failed in " +
                               std::string( __PRETTY_FUNCTION__ ) );

    const double energy = 0.5 * ( lambda + 2. * mu ) * ( eps * eps + length * length * grad * grad );
    throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, energy, 1e-14 ),
                             "energy density failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testShearStrainGradient()
  {
    const StrainGradientLinearElastic material( properties.data(), 4, 1 );

    // u_1 = 1/2 g X_2^2: only G_122 = g, the shear strain eps_12 = eps_21 = 1/2 g X_2 varies along X_2
    const double          g = 3e-3;
    Material::Deformation deformation;
    deformation.F.eye();
    deformation.G.zeros();
    deformation.G( 0, 1, 1 ) = g;

    const auto [response, tangents] = evaluate( material, deformation );

    Fastor::Tensor< double, 3, 3, 3 > Q( 0. );
    Q( 0, 1, 1 ) = length * length * mu * g;
    Q( 1, 0, 1 ) = length * length * mu * g;

    throwExceptionOnFailure( checkIfEqual( response.Q, Q, 1e-13 ),
                             "double stress of a shear strain gradient failed in " +
                               std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ),
                             "stress of a pure strain gradient failed in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, 0.5 * length * length * mu * g * g, 1e-14 ),
                             "energy density failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testRigidRotationIsStressFreeToFirstOrder()
  {
    const StrainGradientLinearElastic material( properties.data(), 4, 1 );

    Material::Deformation deformation;
    deformation.F.eye();
    deformation.G.zeros();
    deformation.F( 0, 1 ) -= 1e-3;
    deformation.F( 1, 0 ) += 1e-3;

    const auto [response, tangents] = evaluate( material, deformation );
    throwExceptionOnFailure( checkIfEqual( response.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ),
                             "infinitesimal rotation is not stress free in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testStressesAreEnergyDerivatives()
  {
    const StrainGradientLinearElastic material( properties.data(), 4, 1 );
    const auto                        deformation = arbitraryDeformation();
    const auto [response, tangents]               = evaluate( material, deformation );

    const auto energy = [&]( const Eigen::VectorXd& x ) -> Eigen::VectorXd {
      Eigen::VectorXd W( 1 );
      W( 0 ) = evaluate( material, unpack( x ) ).response.elasticEnergyDensity;
      return W;
    };

    const Eigen::MatrixXd dW = Marmot::Math::Differentiation::Numerical::centralDifference( energy,
                                                                                            pack( deformation ) );

    Eigen::MatrixXd stresses( 1, 36 );
    stresses.leftCols( 9 )   = Eigen::Map< const Eigen::RowVectorXd >( response.P.data(), 9 );
    stresses.rightCols( 27 ) = Eigen::Map< const Eigen::RowVectorXd >( response.Q.data(), 27 );

    throwExceptionOnFailure( checkIfEqual( stresses, dW, 1e-8 ),
                             "P, Q are not the derivatives of the energy density in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  void testTangentsAgainstNumericalDifferentiation()
  {
    const StrainGradientLinearElastic material( properties.data(), 4, 1 );
    const auto                        deformation = arbitraryDeformation();
    const auto [response, tangents]               = evaluate( material, deformation );

    const auto stresses = [&]( const Eigen::VectorXd& x ) -> Eigen::VectorXd {
      const auto      result = evaluate( material, unpack( x ) );
      Eigen::VectorXd s( 36 );
      s.head( 9 )  = Eigen::Map< const Eigen::VectorXd >( result.response.P.data(), 9 );
      s.tail( 27 ) = Eigen::Map< const Eigen::VectorXd >( result.response.Q.data(), 27 );
      return s;
    };

    const Eigen::MatrixXd numerical = Marmot::Math::Differentiation::Numerical::centralDifference( stresses,
                                                                                                   pack(
                                                                                                     deformation ) );

    Eigen::MatrixXd analytical( 36, 36 );
    analytical.topLeftCorner( 9, 9 ) = Eigen::Map< const Eigen::Matrix< double, 9, 9, Eigen::RowMajor > >(
      tangents.dP_dF.data() );
    analytical.topRightCorner( 9, 27 ) = Eigen::Map< const Eigen::Matrix< double, 9, 27, Eigen::RowMajor > >(
      tangents.dP_dG.data() );
    analytical.bottomLeftCorner( 27, 9 ) = Eigen::Map< const Eigen::Matrix< double, 27, 9, Eigen::RowMajor > >(
      tangents.dQ_dF.data() );
    analytical.bottomRightCorner( 27, 27 ) = Eigen::Map< const Eigen::Matrix< double, 27, 27, Eigen::RowMajor > >(
      tangents.dQ_dG.data() );

    throwExceptionOnFailure( checkIfEqual( analytical, numerical, 1e-6 ),
                             "tangents do not match numerical differentiation in " +
                               std::string( __PRETTY_FUNCTION__ ) );

    throwExceptionOnFailure( checkIfEqual< double >( analytical, analytical.transpose(), 1e-12 ),
                             "tangent of the hyperelastic model is not symmetric in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  void testZeroLengthIsClassicalElasticity()
  {
    const std::array< double, 3 >     classical = { E, nu, 0. };
    const StrainGradientLinearElastic material( classical.data(), 3, 1 );
    const auto [response, tangents] = evaluate( material, arbitraryDeformation() );

    throwExceptionOnFailure( checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-15 ),
                             "double stress does not vanish for l = 0 in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testFactoryDensityAndPropertyValidation()
  {
    using Factory = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory;

    const std::unique_ptr< Material > material(
      Factory::createMaterial( "STRAINGRADIENTLINEARELASTIC", properties.data(), 4, 7 ) );

    throwExceptionOnFailure( material->materialNumber == 7 && material->getNumberOfRequiredStateVars() == 0,
                             "factory-created material is inconsistent in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( material->getDensity( nullptr ), 2.5 ),
                             "getDensity() failed in " + std::string( __PRETTY_FUNCTION__ ) );

    const auto throws = []( const std::function< void() >& f ) {
      try {
        f();
      }
      catch ( const std::exception& ) {
        return true;
      }
      return false;
    };

    throwExceptionOnFailure( throws( [&] {
                               const std::unique_ptr< Material > m(
                                 Factory::createMaterial( "NOSUCHMATERIAL", properties.data(), 4, 1 ) );
                             } ),
                             "unknown material did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    throwExceptionOnFailure( throws( [&] { StrainGradientLinearElastic( properties.data(), 2, 1 ); } ),
                             "too few properties did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const std::array< double, 3 > negativeLength = { E, nu, -1. };
    throwExceptionOnFailure( throws( [&] { StrainGradientLinearElastic( negativeLength.data(), 3, 1 ); } ),
                             "negative internal length did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const StrainGradientLinearElastic noDensity( properties.data(), 3, 1 );
    throwExceptionOnFailure( throws( [&] { noDensity.getDensity( nullptr ); } ),
                             "getDensity() without density did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testUniaxialStrainAndStrainGradient,
    testShearStrainGradient,
    testRigidRotationIsStressFreeToFirstOrder,
    testStressesAreEnergyDerivatives,
    testTangentsAgainstNumericalDifferentiation,
    testZeroLengthIsClassicalElasticity,
    testFactoryDensityAndPropertyValidation,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
