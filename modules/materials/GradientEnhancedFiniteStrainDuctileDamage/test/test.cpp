#include "Marmot/FiniteStrainJ2Plasticity.h"
#include "Marmot/GradientEnhancedFiniteStrainDuctileDamage.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotMaterialGradientEnhancedFiniteStrainFactory.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <array>
#include <cmath>
#include <functional>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

using namespace Marmot::Testing;
using namespace Marmot::Materials;
using namespace Marmot::Math::Tensors::FastorTensors;
using namespace Marmot::Math::Tensors::FastorIndices;

using Mat = GradientEnhancedFiniteStrainDuctileDamage;

namespace {

  // a steel in MPa: K, G, and the Voce and linear hardening of the yield stress
  constexpr double K = 175000., G = 80770., fy = 450., fyInf = 600., delta = 16.9, H = 130.;

  // K, G, fy, fyInf, delta, H, c, kappa0, epsF, omegaMax, l, m, rho
  std::array< double, 13 > properties( double c = 1.5, double kappa0 = 1e10, double epsF = 0.1, double m = 0.0 )
  {
    return { K, G, fy, fyInf, delta, H, c, kappa0, epsF, 0.99, 0.5, m, 7.85e-9 };
  }

  struct Result {
    Tensor33d                   tau;
    double                      L;
    double                      dissipation;
    std::vector< double >       state;
    Mat::AlgorithmicModuli< 3 > t;
  };

  // one call on a COPY of the given state (the history is not committed)
  Result evaluate( const Mat&                   mat,
                   const Tensor33d&             F,
                   double                       N,
                   const std::vector< double >& stateIn,
                   double                       dissipationIn = 0.0 )
  {
    std::vector< double >          state = stateIn;
    Mat::ConstitutiveResponse< 3 > response( Tensor33d( 0.0 ),
                                             Mat::NonlocalVector::Zero(),
                                             Mat::NonlocalVector::Zero(),
                                             0.,
                                             dissipationIn,
                                             state.data() );
    Mat::AlgorithmicModuli< 3 >    t;
    mat.computeStress( response, t, { F, Mat::NonlocalVector::Constant( N ) }, { 0.0, 1.0 } );
    return { response.tau, response.L( 0 ), response.dissipation, state, t };
  }

  std::vector< double > freshState( Mat& mat )
  {
    std::vector< double > state( mat.getNumberOfRequiredStateVars() );
    mat.initializeYourself( state.data(), static_cast< int >( state.size() ) );
    return state;
  }

  double stateValue( const Mat& mat, const std::vector< double >& state, const std::string& name )
  {
    return *mat.getStateView( name, const_cast< double* >( state.data() ) ).stateLocation;
  }

  Tensor33d stretch( double lx, double ly, double lz )
  {
    Tensor33d F( 0.0 );
    F( 0, 0 ) = lx;
    F( 1, 1 ) = ly;
    F( 2, 2 ) = lz;
    return F;
  }

  // a general deformation gradient with shear, stretch and rotation, and a small dilatation: a metal reaches a
  // moderate triaxiality (about 0.5 at s = 0.05)
  Tensor33d testF( double s )
  {
    Tensor33d F = { { 1. + 0.3 * s, 0.9 * s, -0.1 * s },
                    { 0.2 * s, 1. - 0.25 * s, 0.4 * s },
                    { 0.05 * s, -0.2 * s, 1. - 0.03 * s } };
    return F;
  }

  // the invariants of the Kirchhoff stress, which are those of the Mandel stress
  std::pair< double, double > pressureAndEquivalentStress( const Tensor33d& tau )
  {
    const double    p   = trace( tau ) / 3.;
    const Tensor33d dev = Marmot::Math::Tensors::deviatoric( tau );
    return { p, std::sqrt( 1.5 * Fastor::inner( dev, dev ) ) };
  }

  double yieldStress( double alphaP )
  {
    return fy + ( fyInf - fy ) * ( 1. - std::exp( -delta * alphaP ) ) + H * alphaP;
  }

  const std::string where = " in " + std::string( __FILE__ );

} // namespace

void testUndamagedIsFiniteStrainJ2Plasticity()
{
  // without damage, the model is FiniteStrainJ2Plasticity (analytical tangents, implementation type 1), an
  // independent implementation of the same plasticity
  const auto props = properties();
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );

  const std::array< double, 8 >                       j2Props = { K, G, fy, fyInf, delta, H, 1., 7.85e-9 };
  FiniteStrainJ2Plasticity                            j2( j2Props.data(), 8, 1 );
  std::vector< double >                               j2State( j2.getNumberOfRequiredStateVars() );
  FiniteStrainJ2Plasticity::ConstitutiveResponse< 3 > r( Tensor33d( 0.0 ), 0., 0., j2State.data() );
  FiniteStrainJ2Plasticity::AlgorithmicModuli< 3 >    t;

  std::vector< double > state = freshState( mat );
  j2.initializeYourself( j2State.data(), static_cast< int >( j2State.size() ) );
  for ( double s : { 0.001, 0.01, 0.03, 0.06 } ) {
    j2.computeStress( r, t, { testF( s ) }, { 0.0, 1.0 } );
    const auto res = evaluate( mat, testF( s ), 0.0, state );
    state          = res.state;
    throwExceptionOnFailure( checkIfEqual( res.tau, r.tau, 1e-7 * norm( r.tau ) ),
                             Marmot::Utilities::MakeString()
                               << "stress != FiniteStrainJ2Plasticity at s = " << s << where );
    throwExceptionOnFailure( checkIfEqual( res.t.dTau_dF, t.dTau_dF, 1e-5 * norm( t.dTau_dF ) ),
                             Marmot::Utilities::MakeString()
                               << "tangent != FiniteStrainJ2Plasticity at s = " << s << where );
  }
  throwExceptionOnFailure( stateValue( mat, state, "alphaP" ) > 0.0, "the test path must yield" + where );
}

void testConsistencyAndFlowRule()
{
  const auto props = properties();
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );
  const auto res = evaluate( mat, testF( 0.05 ), 0.0, freshState( mat ) );

  const double alphaP = stateValue( mat, res.state, "alphaP" );
  throwExceptionOnFailure( alphaP > 0.0, "the test deformation must yield" + where );

  const auto [p, sigmaEq] = pressureAndEquivalentStress( res.tau );
  throwExceptionOnFailure( std::abs( sigmaEq - yieldStress( alphaP ) ) < 1e-8 * fy,
                           Marmot::Utilities::MakeString() << "the returned state is not on the yield surface, f = "
                                                           << sigmaEq - yieldStress( alphaP ) << where );

  // the plastic flow is isochoric
  const Tensor33d Fp( mat.getStateView( "Fp", const_cast< double* >( res.state.data() ) ).stateLocation );
  throwExceptionOnFailure( std::abs( determinant( Fp ) - 1.0 ) < 1e-12, "det Fp must be one" + where );
}

void testTriaxialityWeighting()
{
  // from the virgin state, one increment: alphaD = w(eta) alphaP with the triaxiality of the end of the increment
  for ( const double c : { 0.0, 1.5, 3.0 } ) {
    const auto props = properties( c );
    Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );
    for ( const Tensor33d& F : { testF( 0.05 ), stretch( 1.004, 1.0, 1.0 ), stretch( 1.004, 0.999, 0.999 ) } ) {
      const auto   res     = evaluate( mat, F, 0.0, freshState( mat ) );
      const double alphaP  = stateValue( mat, res.state, "alphaP" );
      const auto [p, sEq]  = pressureAndEquivalentStress( res.tau );
      const double eta     = p / sEq;
      const double alphaD  = alphaP * std::exp( c * ( eta - 1. / 3. ) );
      const double alphaDs = stateValue( mat, res.state, "alphaD" );
      throwExceptionOnFailure( alphaP > 0.0 && std::abs( alphaDs - alphaD ) < 1e-10 * alphaD && res.L == alphaDs,
                               Marmot::Utilities::MakeString() << "alphaD = " << alphaDs << ", expected " << alphaD
                                                               << " (eta = " << eta << ", c = " << c << ")" << where );
    }
  }

  // the higher the triaxiality, the faster the damage variable grows: uniaxial strain against simple shear
  const auto props = properties();
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );
  Tensor33d  shear     = stretch( 1., 1., 1. );
  shear( 0, 1 )        = 0.01;
  const auto resShear  = evaluate( mat, shear, 0.0, freshState( mat ) );
  const auto resStrain = evaluate( mat, stretch( 1.004, 1., 1. ), 0.0, freshState( mat ) );
  const auto ratio     = [&]( const Result& r_ ) {
    return stateValue( mat, r_.state, "alphaD" ) / stateValue( mat, r_.state, "alphaP" );
  };
  throwExceptionOnFailure( ratio( resStrain ) > 1.0 && ratio( resShear ) < 1.0,
                           "uniaxial strain (eta > 1/3) must damage faster, shear (eta = 0) slower" + where );
}

void testDamageLaw()
{
  const double kappa0 = 0.01, epsF = 0.05, m = 1.2, N = 0.03;
  const auto   props = properties( 1.5, kappa0, epsF, m );
  Mat          mat( props.data(), static_cast< int >( props.size() ), 1 );

  const auto   res    = evaluate( mat, testF( 0.05 ), N, freshState( mat ) );
  const double kappa  = m * N + ( 1. - m ) * res.L;
  const double omega  = stateValue( mat, res.state, "omega" );
  const double expect = 1. - std::exp( -( kappa - kappa0 ) / epsF );
  throwExceptionOnFailure( kappa > kappa0 && std::abs( omega - expect ) < 1e-14,
                           Marmot::Utilities::MakeString() << "omega = " << omega << ", expected " << expect << where );

  // damage scales the effective stress
  const auto propsU = properties( 1.5 );
  Mat        undamaged( propsU.data(), static_cast< int >( propsU.size() ), 1 );
  const auto resU = evaluate( undamaged, testF( 0.05 ), N, freshState( undamaged ) );
  throwExceptionOnFailure( checkIfEqual( res.tau, Tensor33d( ( 1. - omega ) * resU.tau ), 1e-9 * norm( resU.tau ) ),
                           "tau != (1 - omega) tau_eff" + where );

  // below the threshold there is no damage
  const auto below = evaluate( mat, testF( 0.05 ), 0.0, freshState( mat ) );
  throwExceptionOnFailure( stateValue( mat, below.state, "omega" ) == 0.0 && norm( below.t.dTau_dN[0] ) == 0.0,
                           "no damage below the threshold" + where );

  // irreversible: a smaller nonlocal field in the next increment does not heal the material
  const auto later = evaluate( mat, testF( 0.05 ), 0.0, res.state );
  throwExceptionOnFailure( stateValue( mat, later.state, "omega" ) == omega, "damage must not decrease" + where );

  // the maximum damage caps omega
  const auto capped = evaluate( mat, testF( 0.05 ), 100., freshState( mat ) );
  throwExceptionOnFailure( stateValue( mat, capped.state, "omega" ) == props[9], "omega <= omegaMax" + where );
}

// the algorithmic tangents against central differences of the full update, from the same initial state
void checkTangents( const Mat&                   mat,
                    const Tensor33d&             F,
                    double                       N,
                    const std::vector< double >& state0,
                    const std::string&           branch,
                    double                       h           = 1e-7,
                    double                       relativeTol = 1e-5 )
{
  const auto   res      = evaluate( mat, F, N, state0 );
  const double scaleTau = 1e-6 * norm( res.t.dTau_dF );
  const double scaleL   = 1e-6 * ( 1. + norm( res.t.dL_dF[0] ) );
  const auto   tol      = [&]( double num, double scale ) { return relativeTol * std::abs( num ) + scale; };

  for ( int k = 0; k < 3; k++ )
    for ( int l = 0; l < 3; l++ ) {
      Tensor33d Fp = F, Fm = F;
      Fp( k, l ) += h;
      Fm( k, l ) -= h;
      const auto rp = evaluate( mat, Fp, N, state0 );
      const auto rm = evaluate( mat, Fm, N, state0 );
      for ( int i = 0; i < 3; i++ )
        for ( int j = 0; j < 3; j++ ) {
          const double num = ( rp.tau( i, j ) - rm.tau( i, j ) ) / ( 2 * h );
          throwExceptionOnFailure( std::abs( res.t.dTau_dF( i, j, k, l ) - num ) < tol( num, scaleTau ),
                                   Marmot::Utilities::MakeString()
                                     << branch << ": dTau_dF(" << i << j << k << l
                                     << ") = " << res.t.dTau_dF( i, j, k, l ) << " vs " << num << where );
        }
      const double numL = ( rp.L - rm.L ) / ( 2 * h );
      throwExceptionOnFailure( std::abs( res.t.dL_dF[0]( k, l ) - numL ) < tol( numL, scaleL ),
                               Marmot::Utilities::MakeString() << branch << ": dL_dF(" << k << l << ") = "
                                                               << res.t.dL_dF[0]( k, l ) << " vs " << numL << where );
    }

  const double hN = 1e-8;
  const auto   rp = evaluate( mat, F, N + hN, state0 );
  const auto   rm = evaluate( mat, F, N - hN, state0 );
  for ( int i = 0; i < 3; i++ )
    for ( int j = 0; j < 3; j++ ) {
      const double num = ( rp.tau( i, j ) - rm.tau( i, j ) ) / ( 2 * hN );
      throwExceptionOnFailure( std::abs( res.t.dTau_dN[0]( i, j ) - num ) < tol( num, 1e-6 * norm( res.tau ) ),
                               Marmot::Utilities::MakeString() << branch << ": dTau_dN(" << i << j << ") = "
                                                               << res.t.dTau_dN[0]( i, j ) << " vs " << num << where );
    }
  const double numL = ( rp.L - rm.L ) / ( 2 * hN );
  throwExceptionOnFailure( std::abs( res.t.dL_dN( 0, 0 ) - numL ) < 1e-8, branch + ": dL_dN inconsistent" + where );
}

void testTangents()
{
  // elastic, plastic without damage, plastic with damage (local, nonlocal, over-nonlocal)
  {
    const auto props = properties();
    Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );
    checkTangents( mat, testF( 0.001 ), 0.0, freshState( mat ), "elastic" );
    checkTangents( mat, testF( 0.05 ), 0.0, freshState( mat ), "plastic" );
  }
  for ( const double m : { 0.0, 0.5, 1.5 } ) {
    const auto        props = properties( 1.5, 0.005, 0.05, m );
    Mat               mat( props.data(), static_cast< int >( props.size() ), 1 );
    const std::string branch = "damage, m = " + std::to_string( m );
    checkTangents( mat, testF( 0.05 ), 0.03, freshState( mat ), branch );

    // from a plastic, damaged state (Fp != I), a second increment
    const std::vector< double > state = evaluate( mat, testF( 0.05 ), 0.03, freshState( mat ) ).state;
    checkTangents( mat, testF( 0.08 ), 0.05, state, branch + ", second increment" );
  }
}

void testObjectivity()
{
  const auto props = properties( 1.5, 0.005, 0.05, 0.5 );
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );

  const auto      ref = evaluate( mat, testF( 0.05 ), 0.03, freshState( mat ) );
  const Tensor33d Fp0( mat.getStateView( "Fp", const_cast< double* >( ref.state.data() ) ).stateLocation );

  for ( int deg = 30; deg <= 180; deg += 50 ) {
    const double phi = Marmot::Math::degToRad( deg );
    Tensor33d    Q( 0.0 );
    Q( 0, 0 ) = cos( phi );
    Q( 0, 1 ) = -sin( phi );
    Q( 1, 0 ) = sin( phi );
    Q( 1, 1 ) = cos( phi );
    Q( 2, 2 ) = 1.;

    const auto rot = evaluate( mat, Tensor33d( einsum< ik, kj, to_ij >( Q, testF( 0.05 ) ) ), 0.03, freshState( mat ) );
    const Tensor33d tauRotated = einsum< iI, IJ, jJ, to_ij >( Q, ref.tau, Q );
    const Tensor33d Fp( mat.getStateView( "Fp", const_cast< double* >( rot.state.data() ) ).stateLocation );

    throwExceptionOnFailure( checkIfEqual( rot.tau, tauRotated, 1e-9 * norm( ref.tau ) ),
                             "tau is not objective" + where );
    throwExceptionOnFailure( checkIfEqual( Fp, Fp0, 1e-10 ), "Fp must not see a superposed rotation" + where );
    throwExceptionOnFailure( std::abs( rot.L - ref.L ) < 1e-12 * ref.L, "L is not objective" + where );
  }
}

void testLargeIncrement()
{
  // an isochoric plastic increment of order one in one step, beyond the range of the plain series of the tensor
  // exponential
  const auto props = properties();
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );
  Tensor33d  F = stretch( 1.6, 0.625, 1.0 );
  F( 0, 1 )    = 0.5;

  const auto   res    = evaluate( mat, F, 0.0, freshState( mat ) );
  const double alphaP = stateValue( mat, res.state, "alphaP" );
  const auto [p, sEq] = pressureAndEquivalentStress( res.tau );
  throwExceptionOnFailure( alphaP > 0.3 && std::abs( sEq - yieldStress( alphaP ) ) < 1e-8 * fy,
                           Marmot::Utilities::MakeString()
                             << "a large increment must return to the yield surface, alphaP = " << alphaP << where );
}

void testHighTriaxiality()
{
  // uniaxial strain (an iterate of a global scheme in a constrained region): a triaxiality far beyond that of a neck,
  // with a weight w of order 1e4. The return mapping must converge and the tangents must hold.
  const auto props = properties( 1.5, 0.005, 0.05, 0.5 );
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );
  for ( const double strain : { 0.02, 0.05 } ) {
    const auto res      = evaluate( mat, stretch( 1. + strain, 1., 1. ), 0.0, freshState( mat ) );
    const auto [p, sEq] = pressureAndEquivalentStress( res.tau );
    throwExceptionOnFailure( p / sEq > 3.0 && stateValue( mat, res.state, "alphaP" ) > 0.0,
                             "a plastic state of high triaxiality expected" + where );
  }
  checkTangents( mat, stretch( 1.02, 1., 1. ), 0.01, freshState( mat ), "high triaxiality" );
}

void testElasticUnloadingAndDissipation()
{
  const auto props = properties( 1.5, 0.005, 0.05, 0.5 );
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );

  // the incoming dissipation is carried over and incremented by a plastic, damaging step ...
  const double carried = 3.0;
  const auto   loaded  = evaluate( mat, testF( 0.05 ), 0.03, freshState( mat ), carried );
  const double alphaP  = stateValue( mat, loaded.state, "alphaP" );
  throwExceptionOnFailure( alphaP > 0.0 && stateValue( mat, loaded.state, "omega" ) > 0.0,
                           "the step must yield and damage" + where );
  throwExceptionOnFailure( loaded.dissipation > carried, "plastic flow and damage must dissipate" + where );

  // ... and left unchanged by an elastic one, which neither flows nor changes the local damage variable
  const auto unloaded = evaluate( mat, testF( 0.045 ), 0.03, loaded.state, loaded.dissipation );
  throwExceptionOnFailure( stateValue( mat, unloaded.state, "alphaP" ) == alphaP && unloaded.L == loaded.L,
                           "a small reverse increment must unload elastically" + where );
  throwExceptionOnFailure( std::abs( unloaded.dissipation - loaded.dissipation ) < 1e-14,
                           "an elastic step must not dissipate" + where );
  throwExceptionOnFailure( norm( unloaded.t.dL_dF[0] ) == 0.0, "no dL/dF in an elastic step" + where );
}

void testFactoryAndValidation()
{
  const auto                                                                      props = properties();
  std::unique_ptr< Marmot::Materials::MaterialGradientEnhancedFiniteStrain< 1 > > mat(
    Marmot::Registry::MaterialGradientEnhancedFiniteStrainFactory<
      1 >::createMaterial( "GRADIENTENHANCEDFINITESTRAINDUCTILEDAMAGE",
                           props.data(),
                           static_cast< int >( props.size() ),
                           1 ) );
  throwExceptionOnFailure( mat != nullptr, "factory" + where );
  throwExceptionOnFailure( mat->getNumberOfRequiredStateVars() == 13,
                           "state layout: Fp, alphaP, alphaD, kappa, omega" + where );
  throwExceptionOnFailure( mat->getDensity( nullptr ) == props[12], "density" + where );

  auto rejects = [&]( std::vector< double > p, const std::string& what ) {
    bool thrown = false;
    try {
      Mat m( p.data(), static_cast< int >( p.size() ), 1 );
    }
    catch ( const std::invalid_argument& ) {
      thrown = true;
    }
    throwExceptionOnFailure( thrown, what + " must be rejected" + where );
  };
  rejects( std::vector< double >( props.begin(), props.begin() + 11 ), "a too short property array" );
  for ( auto [idx, value, what] : std::vector< std::tuple< int, double, std::string > >{ { 0, 0.0, "K = 0" },
                                                                                         { 1, -1.0, "G < 0" },
                                                                                         { 2, 0.0, "fy = 0" },
                                                                                         { 3, 400.0, "fyInf < fy" },
                                                                                         { 4, -1.0, "delta < 0" },
                                                                                         { 5, -1.0, "H < 0" },
                                                                                         { 6, -0.1, "c < 0" },
                                                                                         { 7, -0.1, "kappa0 < 0" },
                                                                                         { 8, 0.0, "epsF = 0" },
                                                                                         { 9, 1.0, "maxDamage = 1" },
                                                                                         { 9, -0.1, "maxDamage < 0" },
                                                                                         { 10, 0.0, "l = 0" },
                                                                                         { 11, -0.1, "m < 0" } } ) {
    std::vector< double > p( props.begin(), props.end() );
    p[idx] = value;
    rejects( p, what );
  }

  // the density is optional in the card, but asking for it without one is an error
  Mat  noDensity( props.data(), 12, 1 );
  bool threw = false;
  try {
    noDensity.getDensity( nullptr );
  }
  catch ( const std::runtime_error& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "a missing density must be reported" + where );
}

void testFailurePaths()
{
  // a degenerate deformation gradient cannot be decomposed
  const auto props = properties();
  Mat        mat( props.data(), static_cast< int >( props.size() ), 1 );
  Tensor33d  F = stretch( 1.0, 1.0, 1.0 );
  F( 2, 0 ) = F( 2, 1 ) = F( 2, 2 ) = 0.0;
  bool threw                        = false;
  try {
    evaluate( mat, F, 0.0, freshState( mat ) );
  }
  catch ( const Marmot::Utilities::StressUpdateFailed& ) {
    threw = true;
  }
  throwExceptionOnFailure( threw, "a singular F must raise StressUpdateFailed" + where );
}

int main()
{
  auto testFunctions = std::vector< std::function< void() > >{ testUndamagedIsFiniteStrainJ2Plasticity,
                                                               testConsistencyAndFlowRule,
                                                               testTriaxialityWeighting,
                                                               testDamageLaw,
                                                               testTangents,
                                                               testObjectivity,
                                                               testLargeIncrement,
                                                               testHighTriaxiality,
                                                               testElasticUnloadingAndDissipation,
                                                               testFactoryAndValidation,
                                                               testFailurePaths };
  executeTestsAndCollectExceptions( testFunctions );
  return 0;
}
