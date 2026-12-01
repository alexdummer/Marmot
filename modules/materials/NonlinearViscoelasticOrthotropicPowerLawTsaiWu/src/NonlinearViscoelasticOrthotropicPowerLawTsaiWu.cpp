#include "Marmot/NonlinearViscoelasticOrthotropicPowerLawTsaiWu.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotViscoelasticity.h"
#include "Marmot/MarmotVoigt.h"
#include <cmath>

namespace Marmot::Materials {

  namespace {
    /// Tolerance and iteration limit of the return mapping
    constexpr double returnMappingTolerance     = 1e-10;
    constexpr int    maxReturnMappingIterations = 25;
  } // namespace

  NonlinearViscoelasticOrthotropicPowerLawTsaiWu::NonlinearViscoelasticOrthotropicPowerLawTsaiWu(
    const double* materialProperties,
    int           nMaterialProperties,
    int           materialLabel )
    : Marmot::Materials::MaterialHypoElastic( materialProperties, nMaterialProperties, materialLabel ),
      // clang-format off
      stiffnessScaleFactor       ( materialProperties[0] ),
      E1                         ( materialProperties[1] ),
      E2                         ( materialProperties[2] ),
      E3                         ( materialProperties[3] ),
      nu12                       ( materialProperties[4] ),
      nu23                       ( materialProperties[5] ),
      nu13                       ( materialProperties[6] ),
      G12                        ( materialProperties[7] ),
      G23                        ( materialProperties[8] ),
      G13                        ( materialProperties[9] ),
      m                          ( materialProperties[10] ),
      n                          ( materialProperties[11] ),
      powerLawApproximationOrder ( static_cast< int >( materialProperties[12] ) ),
      nKelvin                    ( static_cast< size_t >( materialProperties[13] ) ),
      minTau                     ( materialProperties[14] ),
      spacing                    ( materialProperties[15] ),
      timeToDays                 ( materialProperties[16] ),
      direction1                 ( { materialProperties[17], materialProperties[18], materialProperties[19] } ),
      direction2                 ( { materialProperties[20], materialProperties[21], materialProperties[22] } ),
      aCr                        ( materialProperties[32] )
  // clang-format on
  {
    if ( nMaterialProperties < 33 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": 33 material properties required, "
                                   << nMaterialProperties << " given." );

    stateLayout.add( "kelvinStateVars", 6 * nKelvin );
    stateLayout.add( "plasticStrain", 6 );
    stateLayout.add( "kappa", 1 );
    stateLayout.add( "utilization", 1 );
    stateLayout.finalize();

    // Kelvin chain approximation of the power-law compliance, as in LinearViscoelasticOrthotropicPowerLaw
    using namespace Marmot::ContinuumMechanics::Viscoelasticity;
    retardationTimes = KelvinChain::generateRetardationTimes( static_cast< int >( nKelvin ), minTau, spacing );

    auto computeZerothKelvinChainCompliance = [&]( const int order, double tau ) {
      const int& k   = order;
      double     fac = 1;
      for ( int a = 1; a < k; a++ )
        fac *= ( n - a );
      return -std::pow( -k, k ) / Math::factorial( k - 1 ) * m * fac * std::pow( k, n - k ) * std::pow( tau, n );
    };

    switch ( powerLawApproximationOrder ) {
    case 2: {
      auto phi = [&]( Marmot::Math::Differentiation::Automatic::Taylor< 2 > tau ) {
        return ComplianceFunctions::powerLaw( tau, m, n );
      };
      elasticModuli = KelvinChain::computeElasticModuli< 2 >( phi, retardationTimes );
      break;
    }
    case 3: {
      auto phi = [&]( Marmot::Math::Differentiation::Automatic::Taylor< 3 > tau ) {
        return ComplianceFunctions::powerLaw( tau, m, n );
      };
      elasticModuli = KelvinChain::computeElasticModuli< 3 >( phi, retardationTimes );
      break;
    }
    case 4: {
      auto phi = [&]( Marmot::Math::Differentiation::Automatic::Taylor< 4 > tau ) {
        return ComplianceFunctions::powerLaw( tau, m, n );
      };
      elasticModuli = KelvinChain::computeElasticModuli< 4 >( phi, retardationTimes );
      break;
    }
    case 7: {
      auto phi = [&]( Marmot::Math::Differentiation::Automatic::Taylor< 7 > tau ) {
        return ComplianceFunctions::powerLaw( tau, m, n );
      };
      elasticModuli = KelvinChain::computeElasticModuli< 7 >( phi, retardationTimes );
      break;
    }
    default: throw std::invalid_argument( "powerLawApproximationOrder must be in [2,3,4,7]" );
    }
    zerothKelvinChainCompliance = computeZerothKelvinChainCompliance( powerLawApproximationOrder,
                                                                      minTau / std::sqrt( spacing ) );

    // elastic stiffness, normalized by s E1
    using namespace Marmot::ContinuumMechanics;
    const Marmot::Math::Matrix6d
      Cel = stiffnessScaleFactor *
            Elasticity::Orthotropic::stiffnessTensor( E1, E2, E3, nu12, nu23, nu13, G12, G23, G13 );
    elasticCompliance = 1. / ( E1 * stiffnessScaleFactor );
    CelUnit           = elasticCompliance * Cel;
    CelUnitInv        = CelUnit.inverse();

    localCoordinateSystem = Marmot::Math::orthonormalCoordinateSystem( direction1, direction2 );
    CelUnitGlobal         = Voigt::Transformations::transformStiffnessToGlobalSystem( CelUnit, localCoordinateSystem );

    // Tsai-Wu coefficients; Voigt order 11, 22, 33, 12, 13, 23, interaction terms -1/2 sqrt( Fii Fjj )
    const double& T1  = materialProperties[23];
    const double& C1  = materialProperties[24];
    const double& T2  = materialProperties[25];
    const double& C2  = materialProperties[26];
    const double& T3  = materialProperties[27];
    const double& C3  = materialProperties[28];
    const double& S12 = materialProperties[29];
    const double& S23 = materialProperties[30];
    const double& S13 = materialProperties[31];
    for ( int i = 23; i < 32; i++ )
      if ( !( materialProperties[i] > 0.0 ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": the strengths must be positive." );

    const double F11 = 1. / ( T1 * C1 );
    const double F22 = 1. / ( T2 * C2 );
    const double F33 = 1. / ( T3 * C3 );

    q.setZero();
    q( 0 ) = 1. / T1 - 1. / C1;
    q( 1 ) = 1. / T2 - 1. / C2;
    q( 2 ) = 1. / T3 - 1. / C3;

    P.setZero();
    P( 0, 0 ) = F11;
    P( 1, 1 ) = F22;
    P( 2, 2 ) = F33;
    P( 0, 1 ) = P( 1, 0 ) = -0.5 * std::sqrt( F11 * F22 );
    P( 0, 2 ) = P( 2, 0 ) = -0.5 * std::sqrt( F11 * F33 );
    P( 1, 2 ) = P( 2, 1 ) = -0.5 * std::sqrt( F22 * F33 );
    P( 3, 3 )             = 1. / ( S12 * S12 );
    P( 4, 4 )             = 1. / ( S13 * S13 );
    P( 5, 5 )             = 1. / ( S23 * S23 );
  }

  double NonlinearViscoelasticOrthotropicPowerLawTsaiWu::getDensity( [[maybe_unused]] const double* stateVars ) const
  {
    if ( nMaterialProperties < 34 )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": Density not provided in material properties array!" );
    return materialProperties[33];
  }

  double NonlinearViscoelasticOrthotropicPowerLawTsaiWu::utilization( const Marmot::Math::Vector6d& S ) const
  {
    const double qs  = q.dot( S );
    const double sps = S.dot( P * S );
    return 0.5 * ( qs + std::sqrt( qs * qs + 4. * sps ) );
  }

  Marmot::Math::Vector6d NonlinearViscoelasticOrthotropicPowerLawTsaiWu::utilizationGradient(
    const Marmot::Math::Vector6d& S ) const
  {
    const double qs      = q.dot( S );
    const double discrim = qs * qs + 4. * S.dot( P * S );
    if ( discrim < 1e-16 )
      return 0.5 * q;
    return 0.5 * ( q + ( q * qs + 4. * P * S ) / std::sqrt( discrim ) );
  }

  Marmot::Math::Matrix6d NonlinearViscoelasticOrthotropicPowerLawTsaiWu::utilizationHessian(
    const Marmot::Math::Vector6d& S ) const
  {
    const double qs      = q.dot( S );
    const double discrim = qs * qs + 4. * S.dot( P * S );
    if ( discrim < 1e-16 )
      return Marmot::Math::Matrix6d::Zero();
    const double                 root = std::sqrt( discrim );
    const Marmot::Math::Vector6d v    = q * qs + 4. * P * S;
    return 0.5 * ( ( q * q.transpose() + 4. * P ) / root - ( v * v.transpose() ) / ( root * discrim ) );
  }

  void NonlinearViscoelasticOrthotropicPowerLawTsaiWu::computeStress( state3D&                      state,
                                                                      Marmot::Math::Matrix6d&       dStressDDStrain,
                                                                      const Marmot::Math::Vector6d& dStrain,
                                                                      const timeInfo&               timeInfo ) const
  {
    using namespace Marmot::ContinuumMechanics;
    using Marmot::Math::Matrix6d;
    using Marmot::Math::Vector6d;

    Marmot::Math::mVector6d stress( state.stress.data() );
    const double&           dT = timeInfo.dT;

    if ( dStrain.isZero( 1e-14 ) && dT == 0 ) {
      dStressDDStrain = CelUnitGlobal / elasticCompliance;
      return;
    }

    auto    kelvinStateVars = stateLayout.getAs< Eigen::Map< Eigen::MatrixXd > >( state.stateVars,
                                                                               "kelvinStateVars",
                                                                               6,
                                                                               nKelvin );
    auto    plasticStrain   = stateLayout.getAs< Eigen::Map< Vector6d > >( state.stateVars, "plasticStrain" );
    double& kappa           = stateLayout.getAs< double& >( state.stateVars, "kappa" );
    double& utilizationEnd  = stateLayout.getAs< double& >( state.stateVars, "utilization" );

    const Vector6d stressOldLocal = Voigt::Transformations::transformStressToLocalSystem( stress,
                                                                                          localCoordinateSystem );
    const Vector6d dELocal = Voigt::Transformations::transformStrainToLocalSystem( dStrain, localCoordinateSystem );

    // creep amplification factor from the utilization at the start of the increment (explicit)
    const double utilizationOld = utilization( stressOldLocal );
    const double F              = 1. + aCr * std::pow( utilizationOld, 4 );

    // amplified Kelvin chain: creep compliance and creep strain of the increment
    const double dTimeDays       = dT * timeToDays;
    double       creepCompliance = 0;
    Vector6d     dECreep         = Vector6d::Zero();
    Viscoelasticity::KelvinChain::evaluateKelvinChain( dTimeDays,
                                                       elasticModuli,
                                                       retardationTimes,
                                                       kelvinStateVars,
                                                       creepCompliance,
                                                       dECreep,
                                                       F );

    const double   effectiveCompliance = elasticCompliance + F * zerothKelvinChainCompliance + creepCompliance;
    const Matrix6d Ceff                = CelUnit / effectiveCompliance;

    // viscoelastic trial stress
    const Vector6d trialStress = stressOldLocal + Ceff * ( dELocal - dECreep );

    Vector6d S       = trialStress;
    Matrix6d tangent = Ceff;
    double   dLambda = 0.0;

    if ( utilization( trialStress ) > 1.0 ) {
      // perfectly plastic return mapping onto rho( S ) = 1 with associated flow, unknowns S and dLambda
      Matrix6d JssInv  = Matrix6d::Identity();
      int      counter = 0;
      while ( true ) {
        const Vector6d nS = utilizationGradient( S );
        const Vector6d Rs = S - trialStress + dLambda * ( Ceff * nS );
        const double   Rl = utilization( S ) - 1.0;

        const Matrix6d Jss = Matrix6d::Identity() + dLambda * Ceff * utilizationHessian( S );
        JssInv             = Jss.inverse();

        if ( std::abs( Rl ) < returnMappingTolerance && Rs.norm() < returnMappingTolerance * ( 1. + S.norm() ) )
          break;

        if ( counter++ >= maxReturnMappingIterations )
          throw Marmot::Utilities::StressUpdateFailed( Marmot::Utilities::MakeString()
                                                       << __PRETTY_FUNCTION__ << ": return mapping did not converge." );

        const Vector6d Jsl      = Ceff * nS;
        const double   ddLambda = ( Rl - nS.dot( JssInv * Rs ) ) / nS.dot( JssInv * Jsl );
        S -= JssInv * ( Rs + Jsl * ddLambda );
        dLambda += ddLambda;
      }

      // consistent tangent
      const Vector6d nS   = utilizationGradient( S );
      const Matrix6d Calg = JssInv * Ceff;
      tangent             = Calg - ( Calg * nS * nS.transpose() * Calg ) / nS.dot( Calg * nS );

      plasticStrain += dLambda * nS;
      kappa += dLambda;
    }

    const Vector6d dStressLocal = S - stressOldLocal;
    stress += Voigt::Transformations::transformStressToGlobalSystem( dStressLocal, localCoordinateSystem );
    dStressDDStrain = Voigt::Transformations::transformStiffnessToGlobalSystem( tangent, localCoordinateSystem );
    utilizationEnd  = utilization( S );

    // the Kelvin chain follows the stress history linearly; the amplification acts on its output
    Viscoelasticity::KelvinChain::updateStateVarMatrix( dTimeDays,
                                                        elasticModuli,
                                                        retardationTimes,
                                                        kelvinStateVars,
                                                        dStressLocal,
                                                        CelUnitInv );
  }

} // namespace Marmot::Materials
