#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotTesting.h"
#include "Marmot/StrainGradientHyperelasticity.h"
#include "Marmot/StrainGradientLinearElastic.h"
#include <array>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Materials;

namespace {

  using Material = MaterialStrainGradientFiniteStrain;

  constexpr double K      = 175.;
  constexpr double G      = 80.;
  constexpr double length = 0.7;
  constexpr double lambda = K - 2. / 3. * G;
  constexpr double mu     = G;

  const std::array< double, 4 > properties = { K, G, length, 2.5 };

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

  /// A state with a non-symmetric displacement gradient and a second gradient symmetric in J, K, both of the given
  /// magnitude.
  Material::Deformation arbitraryDeformation( double magnitude )
  {
    Material::Deformation deformation;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ ) {
        deformation.F( i, j ) = ( i == j ? 1. : 0. ) + magnitude * ( 0.3 + i - 0.7 * j + 0.2 * i * j );
        for ( int k = j; k < 3; k++ ) {
          deformation.G( i, j, k ) = magnitude *
                                     ( 0.5 - 0.4 * i + 0.3 * j * k + 0.1 * ( j + k ) - 0.25 * i * ( j + k ) );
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

  /// The four tangents as one 36 x 36 matrix, the derivative of ( P, Q ) with respect to ( F, G ).
  Eigen::MatrixXd pack( const Material::AlgorithmicModuli& tangents )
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

  /// Energy density and stress P_11 of the neo-Hooke part in uniaxial strain, F = diag( stretch, 1, 1 ).
  double neoHookeEnergy( double stretch )
  {
    return 0.5 * G * ( std::pow( stretch, -2. / 3. ) * ( stretch * stretch + 2. ) - 3. ) +
           K / 8. * std::pow( stretch - 1. / stretch, 2 );
  }

  double neoHookeStress( double stretch )
  {
    return 2. / 3. * G * ( std::cbrt( stretch ) - std::pow( stretch, -5. / 3. ) ) +
           K / 4. * ( stretch - std::pow( stretch, -3 ) );
  }

  void testHomogeneousDeformationIsNeoHooke()
  {
    const StrainGradientHyperelasticity material( properties.data(), 4, 1 );

    for ( double stretch : { 0.6, 1.0, 1.8 } ) {
      Material::Deformation deformation;
      deformation.F.eye();
      deformation.G.zeros();
      deformation.F( 0, 0 ) = stretch;

      const auto [response, tangents] = evaluate( material, deformation );

      throwExceptionOnFailure( checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-14 ),
                               "double stress of a homogeneous deformation does not vanish in " +
                                 std::string( __PRETTY_FUNCTION__ ) );
      throwExceptionOnFailure( checkIfEqual( response.P( 0, 0 ), neoHookeStress( stretch ), 1e-11 ),
                               "stress of uniaxial strain failed in " + std::string( __PRETTY_FUNCTION__ ) );
      throwExceptionOnFailure( checkIfEqual( response.P( 0, 1 ), 0., 1e-12 ) &&
                                 checkIfEqual( response.P( 1, 1 ), response.P( 2, 2 ), 1e-12 ),
                               "lateral stresses of uniaxial strain failed in " + std::string( __PRETTY_FUNCTION__ ) );
      throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, neoHookeEnergy( stretch ), 1e-11 ),
                               "energy density of uniaxial strain failed in " + std::string( __PRETTY_FUNCTION__ ) );
    }
  }

  void testUniaxialStrainGradient()
  {
    const StrainGradientHyperelasticity material( properties.data(), 4, 1 );

    // x_1 = X_1 + u( X_1 ): the gradient of the Green-Lagrange strain is E_11,1 = stretch * grad
    const double stretch = 1.3;
    const double grad    = 0.2;

    Material::Deformation deformation;
    deformation.F.eye();
    deformation.G.zeros();
    deformation.F( 0, 0 )    = stretch;
    deformation.G( 0, 0, 0 ) = grad;

    const auto [response, tangents] = evaluate( material, deformation );

    const double                      l2 = length * length;
    Fastor::Tensor< double, 3, 3, 3 > Q( 0. );
    Q( 0, 0, 0 ) = l2 * ( lambda + 2. * mu ) * stretch * stretch * grad;
    Q( 1, 1, 0 ) = l2 * lambda * stretch * grad;
    Q( 2, 2, 0 ) = l2 * lambda * stretch * grad;

    throwExceptionOnFailure( checkIfEqual( response.Q, Q, 1e-12 ),
                             "double stress of a uniaxial strain gradient failed in " +
                               std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.P( 0, 0 ),
                                           neoHookeStress( stretch ) +
                                             l2 * ( lambda + 2. * mu ) * stretch * grad * grad,
                                           1e-11 ),
                             "stress of a uniaxial strain gradient failed in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity,
                                           neoHookeEnergy( stretch ) +
                                             0.5 * l2 * ( lambda + 2. * mu ) * std::pow( stretch * grad, 2 ),
                                           1e-11 ),
                             "energy density failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testShearStrainGradient()
  {
    const StrainGradientHyperelasticity material( properties.data(), 4, 1 );

    // x_1 = X_1 + u( X_2 ) with the shear u' = gamma and its gradient u'' = g: E_12,2 = 1/2 g, E_22,2 = gamma g
    const double gamma = 0.4;
    const double g     = 0.3;

    Material::Deformation deformation;
    deformation.F.eye();
    deformation.G.zeros();
    deformation.F( 0, 1 )    = gamma;
    deformation.G( 0, 1, 1 ) = g;

    const auto [response, tangents] = evaluate( material, deformation );

    // simple shear is isochoric: the neo-Hooke part is 1/2 G gamma^2
    const double energy = 0.5 * G * gamma * gamma +
                          0.5 * length * length * g * g * ( mu + ( lambda + 2. * mu ) * gamma * gamma );
    throwExceptionOnFailure( checkIfEqual( response.elasticEnergyDensity, energy, 1e-11 ),
                             "energy density failed in " + std::string( __PRETTY_FUNCTION__ ) );

    // conjugate to u'': the derivative of the energy with respect to g
    throwExceptionOnFailure( checkIfEqual( response.Q( 0, 1, 1 ),
                                           length * length * g * ( mu + ( lambda + 2. * mu ) * gamma * gamma ),
                                           1e-11 ),
                             "double stress failed in " + std::string( __PRETTY_FUNCTION__ ) );
    // conjugate to u': the derivative of the energy with respect to gamma
    throwExceptionOnFailure( checkIfEqual( response.P( 0, 1 ),
                                           G * gamma + length * length * g * g * ( lambda + 2. * mu ) * gamma,
                                           1e-11 ),
                             "stress failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testObjectivity()
  {
    const StrainGradientHyperelasticity material( properties.data(), 4, 1 );
    const auto                          deformation = arbitraryDeformation( 0.1 );
    const auto [response, tangents]                 = evaluate( material, deformation );

    // a finite rotation about an inclined axis
    const Eigen::Matrix3d R = Eigen::AngleAxisd( 1.1, Eigen::Vector3d( 1., -2., 0.5 ).normalized() ).toRotationMatrix();

    Material::Deformation             rotated;
    Fastor::Tensor< double, 3, 3 >    P( 0. );
    Fastor::Tensor< double, 3, 3, 3 > Q( 0. );
    rotated.F.zeros();
    rotated.G.zeros();
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        for ( int J = 0; J < 3; J++ ) {
          rotated.F( i, J ) += R( i, j ) * deformation.F( j, J );
          P( i, J ) += R( i, j ) * response.P( j, J );
          for ( int L = 0; L < 3; L++ ) {
            rotated.G( i, J, L ) += R( i, j ) * deformation.G( j, J, L );
            Q( i, J, L ) += R( i, j ) * response.Q( j, J, L );
          }
        }

    const auto [responseRotated, tangentsRotated] = evaluate( material, rotated );

    throwExceptionOnFailure( checkIfEqual( responseRotated.elasticEnergyDensity, response.elasticEnergyDensity, 1e-12 ),
                             "the energy density is not objective in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( responseRotated.P, P, 1e-11 ),
                             "the stress does not rotate with the body in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( responseRotated.Q, Q, 1e-11 ),
                             "the double stress does not rotate with the body in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  void testStressesAreEnergyDerivatives()
  {
    const StrainGradientHyperelasticity material( properties.data(), 4, 1 );
    const auto                          deformation = arbitraryDeformation( 0.1 );
    const auto [response, tangents]                 = evaluate( material, deformation );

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

    throwExceptionOnFailure( checkIfEqual( stresses, dW, 1e-7 ),
                             "P, Q are not the derivatives of the energy density in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  void testTangentsAgainstNumericalDifferentiation()
  {
    const StrainGradientHyperelasticity material( properties.data(), 4, 1 );
    const auto                          deformation = arbitraryDeformation( 0.1 );
    const auto [response, tangents]                 = evaluate( material, deformation );

    const auto stresses = [&]( const Eigen::VectorXd& x ) -> Eigen::VectorXd {
      const auto      result = evaluate( material, unpack( x ) );
      Eigen::VectorXd s( 36 );
      s.head( 9 )  = Eigen::Map< const Eigen::VectorXd >( result.response.P.data(), 9 );
      s.tail( 27 ) = Eigen::Map< const Eigen::VectorXd >( result.response.Q.data(), 27 );
      return s;
    };

    const Eigen::MatrixXd numerical  = Marmot::Math::Differentiation::Numerical::centralDifference( stresses,
                                                                                                   pack(
                                                                                                     deformation ) );
    const Eigen::MatrixXd analytical = pack( tangents );

    throwExceptionOnFailure( checkIfEqual( analytical, numerical, 1e-6 ),
                             "tangents do not match numerical differentiation in " +
                               std::string( __PRETTY_FUNCTION__ ) );

    throwExceptionOnFailure( checkIfEqual< double >( analytical, analytical.transpose(), 1e-11 ),
                             "tangent of the hyperelastic model is not symmetric in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  void testLinearizationIsStrainGradientLinearElastic()
  {
    const StrainGradientHyperelasticity material( properties.data(), 4, 1 );

    const double                      E                = 9. * K * G / ( 3. * K + G );
    const double                      nu               = ( 3. * K - 2. * G ) / ( 2. * ( 3. * K + G ) );
    const std::array< double, 3 >     linearProperties = { E, nu, length };
    const StrainGradientLinearElastic linear( linearProperties.data(), 3, 1 );

    // the tangents in the undeformed state are those of the linear model
    Material::Deformation undeformed;
    undeformed.F.eye();
    undeformed.G.zeros();
    const auto [response0, tangents0]           = evaluate( material, undeformed );
    const auto [responseLinear, tangentsLinear] = evaluate( linear, undeformed );

    throwExceptionOnFailure( checkIfEqual( response0.P, Fastor::Tensor< double, 3, 3 >( 0. ), 1e-13 ) &&
                               checkIfEqual( response0.elasticEnergyDensity, 0., 1e-13 ),
                             "the undeformed state is not stress free in " + std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual< double >( pack( tangents0 ), pack( tangentsLinear ), 1e-11 ),
                             "the tangents in the undeformed state are not those of the linear model in " +
                               std::string( __PRETTY_FUNCTION__ ) );

    // the stresses agree to first order in the displacement gradient
    const double magnitude    = 1e-6;
    const auto   deformation  = arbitraryDeformation( magnitude );
    const auto   nonlinear    = evaluate( material, deformation ).response;
    const auto   geometricLin = evaluate( linear, deformation ).response;

    throwExceptionOnFailure( checkIfEqual( nonlinear.P, geometricLin.P, 1e3 * K * magnitude * magnitude ),
                             "the stress does not linearize to the linear model in " +
                               std::string( __PRETTY_FUNCTION__ ) );
    throwExceptionOnFailure( checkIfEqual( nonlinear.Q, geometricLin.Q, 1e3 * K * magnitude * magnitude ),
                             "the double stress does not linearize to the linear model in " +
                               std::string( __PRETTY_FUNCTION__ ) );
  }

  void testZeroLengthIsClassicalHyperelasticity()
  {
    const std::array< double, 3 >       classical = { K, G, 0. };
    const StrainGradientHyperelasticity material( classical.data(), 3, 1 );
    const auto [response, tangents] = evaluate( material, arbitraryDeformation( 0.1 ) );

    throwExceptionOnFailure( checkIfEqual( response.Q, Fastor::Tensor< double, 3, 3, 3 >( 0. ), 1e-15 ),
                             "double stress does not vanish for l = 0 in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  void testFactoryDensityAndPropertyValidation()
  {
    using Factory = Marmot::Registry::MaterialStrainGradientFiniteStrainFactory;

    const std::unique_ptr< Material > material(
      Factory::createMaterial( "STRAINGRADIENTHYPERELASTICITY", properties.data(), 4, 7 ) );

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

    throwExceptionOnFailure( throws( [&] { StrainGradientHyperelasticity( properties.data(), 2, 1 ); } ),
                             "too few properties did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const std::array< double, 3 > negativeLength = { K, G, -1. };
    throwExceptionOnFailure( throws( [&] { StrainGradientHyperelasticity( negativeLength.data(), 3, 1 ); } ),
                             "negative internal length did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const std::array< double, 3 > negativeShearModulus = { K, -G, length };
    throwExceptionOnFailure( throws( [&] { StrainGradientHyperelasticity( negativeShearModulus.data(), 3, 1 ); } ),
                             "negative shear modulus did not throw in " + std::string( __PRETTY_FUNCTION__ ) );

    const StrainGradientHyperelasticity noDensity( properties.data(), 3, 1 );
    throwExceptionOnFailure( throws( [&] { noDensity.getDensity( nullptr ); } ),
                             "getDensity() without density did not throw in " + std::string( __PRETTY_FUNCTION__ ) );
  }

} // namespace

int main()
{
  auto tests = std::vector< std::function< void() > >{
    testHomogeneousDeformationIsNeoHooke,
    testUniaxialStrainGradient,
    testShearStrainGradient,
    testObjectivity,
    testStressesAreEnergyDerivatives,
    testTangentsAgainstNumericalDifferentiation,
    testLinearizationIsStrainGradientLinearElastic,
    testZeroLengthIsClassicalHyperelasticity,
    testFactoryDensityAndPropertyValidation,
  };

  executeTestsAndCollectExceptions( tests );

  return 0;
}
