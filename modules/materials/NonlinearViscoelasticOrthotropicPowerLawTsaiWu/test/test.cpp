#include "Marmot/MarmotMaterialHypoElasticFactory.h"
#include "Marmot/MarmotMaterialPointSolverHypoElastic.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <cmath>
#include <memory>
#include <string>
#include <vector>

using Marmot::Materials::MaterialPointSolverHypoElastic;

namespace {

  /// Spruce-like orthotropic properties of LINEARVISCOELASTICORTHOTROPICPOWERLAW (23 values)
  std::vector< double > linearProperties( bool rotated )
  {
    std::vector< double > p = { 1.0,
                                12000.,
                                900.,
                                500.,
                                0.05,
                                0.3,
                                0.03,
                                700.,
                                50.,
                                650., // elasticity
                                1.356e-6,
                                0.312,
                                7,
                                20,
                                1e-5,
                                3.1622776601683795, // power law
                                1.0 };              // timeToDays
    if ( rotated )
      p.insert( p.end(), { 1.0, 0.5, 0.0, -0.5, 1.0, 1.0 } );
    else
      p.insert( p.end(), { 1.0, 0.0, 0.0, 0.0, 1.0, 0.0 } );
    return p;
  }

  /// The nonlinear material: the linear properties, Tsai-Wu strengths and aCr
  std::vector< double > nonlinearProperties( bool rotated, double strengthScale, double aCr )
  {
    auto p = linearProperties( rotated );
    for ( double s : { 80., 40., 4., 5., 2.5, 4., 8., 2., 7. } ) // T1 C1 T2 C2 T3 C3 S12 S23 S13
      p.push_back( s * strengthScale );
    p.push_back( aCr );
    return p;
  }

  MaterialPointSolverHypoElastic::Step step( double t0, double t1, double dT )
  {
    MaterialPointSolverHypoElastic::Step s;
    s.isStrainComponentControlled = { true, true, true, true, true, true };
    s.isStressComponentControlled = { false, false, false, false, false, false };
    s.strainIncrementTarget.setZero();
    s.stressIncrementTarget.setZero();
    s.timeStart     = t0;
    s.timeEnd       = t1;
    s.dTStart       = dT;
    s.dTMax         = dT;
    s.dTMin         = 1e-14;
    s.maxIncrements = 10000;
    return s;
  }

  /// Uniaxial stress in direction 1 (all other stress components zero)
  MaterialPointSolverHypoElastic::Step uniaxial( double t0, double t1, double dT )
  {
    auto s                        = step( t0, t1, dT );
    s.isStrainComponentControlled = { true, false, false, false, false, false };
    s.isStressComponentControlled = { false, true, true, true, true, true };
    return s;
  }

  std::vector< MaterialPointSolverHypoElastic::HistoryEntry > run(
    std::string                                                name,
    std::vector< double >                                      p,
    const std::vector< MaterialPointSolverHypoElastic::Step >& steps )
  {
    MaterialPointSolverHypoElastic solver( name,
                                           p.data(),
                                           static_cast< int >( p.size() ),
                                           MaterialPointSolverHypoElastic::SolverOptions() );
    for ( const auto& s : steps )
      solver.addStep( s );
    solver.solve();
    return solver.getHistory();
  }

  /// With aCr = 0 and unreachable strengths, the model is LINEARVISCOELASTICORTHOTROPICPOWERLAW
  void testLinearLimit()
  {
    std::vector< MaterialPointSolverHypoElastic::Step > steps;
    auto                                                load = step( 0.0, 0.01, 0.001 );
    load.strainIncrementTarget << -2e-4, 1e-4, 5e-5, 3e-4, -1e-4, 2e-4;
    steps.push_back( load );
    steps.push_back( step( 0.01, 100.0, 5.0 ) );

    const auto linear    = run( "LINEARVISCOELASTICORTHOTROPICPOWERLAW", linearProperties( true ), steps );
    const auto nonlinear = run( "NONLINEARVISCOELASTICORTHOTROPICPOWERLAWTSAIWU",
                                nonlinearProperties( true, 1e8, 0.0 ),
                                steps );

    Marmot::Testing::throwExceptionOnFailure( Marmot::Testing::checkIfEqual< double >( nonlinear.back().stress,
                                                                                       linear.back().stress,
                                                                                       1e-10 ),
                                              "linear limit failed in " + std::string( __PRETTY_FUNCTION__ ) );
  }

  /// Under constant uniaxial compression sigma = -C1 / 2, the utilization is 1/2 and the creep strain is
  /// F = 1 + aCr / 16 times the linear creep strain
  void testCreepAmplification()
  {
    const double aCr   = 16.0;
    const double sigma = -20.0; // C1 = 40

    std::vector< MaterialPointSolverHypoElastic::Step > steps;
    steps.push_back( step( 0.0, 1.0, 1.0 ) );
    auto load = uniaxial( 1.0, 1.0 + 1e-9, 1e-10 );
    load.isStrainComponentControlled << false, false, false, false, false, false;
    load.isStressComponentControlled << true, true, true, true, true, true;
    load.stressIncrementTarget << sigma, 0., 0., 0., 0., 0.;
    steps.push_back( load );
    auto hold = load;
    hold.stressIncrementTarget.setZero();
    hold.timeStart = 1.0 + 1e-9;
    hold.timeEnd   = 101.0;
    hold.dTStart = hold.dTMax = 2.0;
    steps.push_back( hold );

    auto creepStrain = []( const std::vector< MaterialPointSolverHypoElastic::HistoryEntry >& h ) {
      double strainAtLoad = 0;
      for ( const auto& e : h )
        if ( e.time <= 1.0 + 1e-9 * ( 1 + 1e-6 ) )
          strainAtLoad = e.strain( 0 );
      return h.back().strain( 0 ) - strainAtLoad;
    };

    const auto linear    = run( "LINEARVISCOELASTICORTHOTROPICPOWERLAW", linearProperties( false ), steps );
    const auto nonlinear = run( "NONLINEARVISCOELASTICORTHOTROPICPOWERLAWTSAIWU",
                                nonlinearProperties( false, 1.0, aCr ),
                                steps );

    const double ratio = creepStrain( nonlinear ) / creepStrain( linear );
    Marmot::Testing::throwExceptionOnFailure( Marmot::Testing::checkIfEqual( ratio, 1.0 + aCr / 16., 1e-6 ),
                                              "creep amplification failed in " + std::string( __PRETTY_FUNCTION__ ) +
                                                ": ratio " + std::to_string( ratio ) );
  }

  /// Uniaxial straining beyond the strength: the stress saturates at the strength (perfect plasticity)
  void testUniaxialStrength( double strainTarget, double strength )
  {
    auto load = uniaxial( 0.0, 1e-6, 1e-8 );
    load.strainIncrementTarget << strainTarget, 0., 0., 0., 0., 0.;
    const auto h = run( "NONLINEARVISCOELASTICORTHOTROPICPOWERLAWTSAIWU",
                        nonlinearProperties( false, 1.0, 0.0 ),
                        { load } );

    Marmot::Testing::throwExceptionOnFailure( Marmot::Testing::checkIfEqual( h.back().stress( 0 ),
                                                                             strength,
                                                                             1e-6 * std::abs( strength ) ),
                                              "uniaxial strength failed in " + std::string( __PRETTY_FUNCTION__ ) +
                                                ": stress " + std::to_string( h.back().stress( 0 ) ) );
  }

  /// The algorithmic tangent of a plastic increment with creep, against central finite differences
  void testTangent()
  {
    auto                                                      p = nonlinearProperties( true, 1.0, 2.0 );
    std::unique_ptr< Marmot::Materials::MaterialHypoElastic > material(
      Marmot::Registry::MaterialHypoElasticFactory::createMaterial( "NONLINEARVISCOELASTICORTHOTROPICPOWERLAWTSAIWU",
                                                                    p.data(),
                                                                    static_cast< int >( p.size() ),
                                                                    1 ) );
    const int nStateVars = material->getNumberOfRequiredStateVars();

    // preload close to the strength, then a plastic increment with creep
    Eigen::VectorXd                                 stateVars = Eigen::VectorXd::Zero( nStateVars );
    Marmot::Materials::MaterialHypoElastic::state3D state;
    state.stress.setZero();
    state.stateVars = stateVars.data();
    Marmot::Math::Matrix6d C;
    Marmot::Math::Vector6d dE;
    dE << -3.5e-3, 1.5e-3, 1e-3, 3e-3, -2e-3, 2e-3;
    Marmot::Materials::MaterialHypoElastic::timeInfo t0{ 0.0, 1e-6 };
    material->computeStress( state, C, dE, t0 );

    const Marmot::Math::Vector6d stress0 = state.stress;
    const Eigen::VectorXd        sv0     = stateVars;

    Marmot::Math::Vector6d dE1;
    dE1 << -1e-3, 5e-4, 3e-4, 1e-3, -5e-4, 5e-4;
    Marmot::Materials::MaterialHypoElastic::timeInfo t1{ 1e-6, 2.0 };

    auto stressFor = [&]( const Marmot::Math::Vector6d& de, Marmot::Math::Matrix6d& tangent ) {
      Eigen::VectorXd                                 sv = sv0;
      Marmot::Materials::MaterialHypoElastic::state3D s;
      s.stress    = stress0;
      s.stateVars = sv.data();
      material->computeStress( s, tangent, de, t1 );
      return Marmot::Math::Vector6d( s.stress );
    };

    Marmot::Math::Matrix6d tangent;
    stressFor( dE1, tangent );

    Marmot::Math::Matrix6d numerical, dummy;
    const double           h = 1e-7;
    for ( int j = 0; j < 6; j++ ) {
      Marmot::Math::Vector6d plus = dE1, minus = dE1;
      plus( j ) += h;
      minus( j ) -= h;
      numerical.col( j ) = ( stressFor( plus, dummy ) - stressFor( minus, dummy ) ) / ( 2 * h );
    }

    const double error = ( tangent - numerical ).norm() / numerical.norm();
    if ( !( error < 1e-5 ) )
      throw std::runtime_error( "tangent check failed in " + std::string( __PRETTY_FUNCTION__ ) + ": relative error " +
                                std::to_string( error ) );

    // the increment must have been plastic for the check to be meaningful
    Eigen::VectorXd                                 sv = sv0;
    Marmot::Materials::MaterialHypoElastic::state3D s;
    s.stress    = stress0;
    s.stateVars = sv.data();
    material->computeStress( s, dummy, dE1, t1 );
    if ( !( sv( nStateVars - 2 ) > sv0( nStateVars - 2 ) ) )
      throw std::runtime_error( "tangent check in " + std::string( __PRETTY_FUNCTION__ ) +
                                ": the increment was not plastic" );
  }

} // namespace

int main()
{
  testLinearLimit();
  testCreepAmplification();
  testUniaxialStrength( -0.05, -40.0 );
  testUniaxialStrength( 0.05, 80.0 );
  testTangent();
  return 0;
}
