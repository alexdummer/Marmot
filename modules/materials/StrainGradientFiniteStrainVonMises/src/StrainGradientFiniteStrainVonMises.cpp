#include "Marmot/StrainGradientFiniteStrainVonMises.h"
#include "Marmot/MarmotEigenSystems.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotVoigt.h"
#include "Marmot/StrainGradientHyperelasticity.h"
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace Marmot::Materials {

  namespace {

    /// Number of mandatory material properties: E, nu, yieldStress, HLin, deltaYieldStress, delta, l.
    constexpr int nMandatoryProperties = 7;

    /// Number of material properties of the classical von Mises model (without the density).
    constexpr int nVonMisesProperties = 6;

    /// Checks the material properties and returns the pointer for use in the member initializer list.
    const double* checkedProperties( const double* materialProperties, int nMaterialProperties )
    {
      if ( nMaterialProperties < nMandatoryProperties )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientFiniteStrainVonMises expects the "
                                     << "material properties E, nu, yieldStress, HLin, deltaYieldStress, delta, l "
                                     << "[, rho], but got " << nMaterialProperties );

      const double E                = materialProperties[0];
      const double nu               = materialProperties[1];
      const double yieldStress      = materialProperties[2];
      const double HLin             = materialProperties[3];
      const double deltaYieldStress = materialProperties[4];
      const double delta            = materialProperties[5];
      const double l                = materialProperties[6];

      if ( !( E > 0. ) || !( nu > -1. && nu < 0.5 ) || !( l >= 0. ) || !( yieldStress > 0. ) || !( delta >= 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientFiniteStrainVonMises requires E > 0, "
                                     << "-1 < nu < 0.5, l >= 0, yieldStress > 0 and delta >= 0, but got E = " << E
                                     << ", nu = " << nu << ", l = " << l << ", yieldStress = " << yieldStress
                                     << ", delta = " << delta );

      // the steepest slope of the yield stress, at kappa = 0 for the exponential term
      const double G             = ContinuumMechanics::Elasticity::Isotropic::shearModulus( E, nu );
      const double steepestSlope = HLin + std::min( deltaYieldStress * delta, 0. );
      if ( !( steepestSlope > -3. * G ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientFiniteStrainVonMises requires a "
                                     << "softening slope d fy / d kappa > -3 G = " << -3. * G << ", but got "
                                     << steepestSlope );

      return materialProperties;
    }

    using Eigensystem = Eigen::SelfAdjointEigenSolver< Eigen::Matrix3d >;

    /// The isotropic function f of a symmetric tensor from its spectral decomposition.
    template < typename Function >
    Eigen::Matrix3d isotropicFunction( const Eigensystem& eigensystem, Function f )
    {
      return eigensystem.eigenvectors() * eigensystem.eigenvalues().unaryExpr( f ).asDiagonal() *
             eigensystem.eigenvectors().transpose();
    }

    /// The spectral decomposition of a tensor that is symmetric up to round-off.
    Eigensystem symmetricEigensystem( const Eigen::Matrix3d& A )
    {
      return Eigensystem( 0.5 * ( A + A.transpose() ) );
    }

  } // namespace

  StrainGradientFiniteStrainVonMises::StrainGradientFiniteStrainVonMises( const double* materialProperties_,
                                                                          int           nMaterialProperties_,
                                                                          int           materialLabel )
    : MaterialStrainGradientFiniteStrain( checkedProperties( materialProperties_, nMaterialProperties_ ),
                                          nMaterialProperties_,
                                          materialLabel ),
      vonMises( materialProperties_, nVonMisesProperties, materialLabel ),
      compliance(
        ContinuumMechanics::Elasticity::Isotropic::complianceTensor( materialProperties_[0], materialProperties_[1] ) ),
      lambda(
        ContinuumMechanics::Elasticity::Isotropic::lameParameter( materialProperties_[0], materialProperties_[1] ) ),
      mu( ContinuumMechanics::Elasticity::Isotropic::shearModulus( materialProperties_[0], materialProperties_[1] ) ),
      lengthSquare( materialProperties_[6] * materialProperties_[6] )
  {
    stateLayout.add( "plastic strain", 6 );
    stateLayout.add( "kappa", 1 );
    stateLayout.finalize();
  }

  void StrainGradientFiniteStrainVonMises::computeStress( ConstitutiveResponse& response,
                                                          AlgorithmicModuli&    tangents,
                                                          const Deformation&    deformation,
                                                          const TimeIncrement&  timeIncrement ) const
  {
    using namespace ContinuumMechanics::Voigt;
    using Tensor3333d = Marmot::Math::Tensors::FastorTensors::Tensor3333d;

    Eigen::Matrix3d F;
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ )
        F( i, J ) = deformation.F( i, J );

    const double detF = F.determinant();
    if ( !( detF > 0. ) )
      throw Marmot::Utilities::StressUpdateFailed( Marmot::Utilities::MakeString()
                                                   << __PRETTY_FUNCTION__ << ": det F = " << detF );
    const Eigen::Matrix3d Finv = F.inverse();

    auto plasticStrain = stateLayout.getAs< Eigen::Map< Marmot::Math::Vector6d > >( response.stateVars,
                                                                                    "plastic strain" );

    double&      kappa    = stateLayout.getAs< double& >( response.stateVars, "kappa" );
    const double kappaOld = kappa;

    // the elastic trial state: b^e,tr = F C^p_n^-1 F^T with C^p_n^-1 = exp( -2 E^p_n ), and its logarithmic strain
    const Eigen::Matrix3d inversePlasticRightCauchyGreen = isotropicFunction( symmetricEigensystem(
                                                                                voigtToStrain( Marmot::Math::Vector6d(
                                                                                  plasticStrain ) ) ),
                                                                              []( double e ) {
                                                                                return std::exp( -2. * e );
                                                                              } );

    const Eigen::Matrix3d CpInvFt = inversePlasticRightCauchyGreen * F.transpose();
    const Eigensystem     trial   = symmetricEigensystem( F * CpInvFt );
    if ( !( trial.eigenvalues().minCoeff() > 0. ) )
      throw Marmot::Utilities::StressUpdateFailed( Marmot::Utilities::MakeString()
                                                   << __PRETTY_FUNCTION__ << ": b^e,tr is not positive definite" );

    const Eigen::Matrix3d trialStrain = isotropicFunction( trial, []( double b ) { return 0.5 * std::log( b ); } );

    // the return mapping of the classical model in the logarithmic strains, from the stress free state
    MaterialHypoElastic::state3D classical;
    classical.stateVars = &kappa;

    Marmot::Math::Matrix6d dTau_dTrialStrainVoigt;
    vonMises.computeStress( classical,
                            dTau_dTrialStrainVoigt,
                            strainToVoigt( trialStrain ),
                            { timeIncrement.time, timeIncrement.dT } );

    // the plastic state of a plastic step: b^e = exp( 2 eps^e ), C^p^-1 = F^-1 b^e F^-T; an elastic step leaves the
    // state untouched
    if ( kappa > kappaOld ) {
      const Eigen::Matrix3d elasticLeftCauchyGreen = isotropicFunction( symmetricEigensystem(
                                                                          voigtToStrain( Marmot::Math::Vector6d(
                                                                            compliance * classical.stress ) ) ),
                                                                        []( double e ) { return std::exp( 2. * e ); } );

      plasticStrain = strainToVoigt(
        isotropicFunction( symmetricEigensystem( Finv * elasticLeftCauchyGreen * Finv.transpose() ),
                           []( double c ) { return -0.5 * std::log( c ); } ) );
    }

    // P = tau F^-T
    const Eigen::Matrix3d tau      = voigtToStress( classical.stress );
    const Eigen::Matrix3d tauFinvT = tau * Finv.transpose();
    auto&                 P        = response.P;
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ )
        P( i, J ) = tauFinvT( i, J );

    // d eps^tr_ij / d b_mn of the logarithm; ( ln a - ln b ) / ( a - b ) without cancellation by log1p
    const Tensor3333d dTrialStrain_db = Marmot::Math::spectralDerivative( trial.eigenvalues(),
                                                                          trial.eigenvectors(),
                                                                          []( double a, double b ) {
                                                                            const double x = a / b - 1.;
                                                                            return 0.5 * ( x == 0. ? 1. / b
                                                                                                   : std::log1p( x ) /
                                                                                                       ( a - b ) );
                                                                          } );

    // d b_mn / d F_kL = delta_mk ( C^p^-1 F^T )_Ln + delta_nk ( C^p^-1 F^T )_Lm
    Tensor3333d dTrialStrain_dF;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        for ( int k = 0; k < 3; k++ )
          for ( int L = 0; L < 3; L++ ) {
            double d = 0.;
            for ( int n = 0; n < 3; n++ )
              d += ( dTrialStrain_db( i, j, k, n ) + dTrialStrain_db( i, j, n, k ) ) * CpInvFt( L, n );
            dTrialStrain_dF( i, j, k, L ) = d;
          }

    // d tau_ij / d F_kL, and d P_iJ / d F_kL = d tau_ij / d F_kL F^-1_Jj - P_iL F^-1_Jk
    const Tensor3333d dTau_dTrialStrain = voigtToStiffness( dTau_dTrialStrainVoigt );
    auto&             dP_dF             = tangents.dP_dF;
    for ( int k = 0; k < 3; k++ )
      for ( int L = 0; L < 3; L++ ) {
        Eigen::Matrix3d dTau;
        for ( int i = 0; i < 3; i++ )
          for ( int j = 0; j < 3; j++ ) {
            double d = 0.;
            for ( int c = 0; c < 3; c++ )
              for ( int e = 0; e < 3; e++ )
                d += dTau_dTrialStrain( i, j, c, e ) * dTrialStrain_dF( c, e, k, L );
            dTau( i, j ) = d;
          }
        const Eigen::Matrix3d dTauFinvT = dTau * Finv.transpose();
        for ( int i = 0; i < 3; i++ )
          for ( int J = 0; J < 3; J++ )
            dP_dF( i, J, k, L ) = dTauFinvT( i, J ) - tauFinvT( i, L ) * Finv( J, k );
      }

    // the second gradient part
    const double gradientEnergy = StrainGradientHyperelasticity::addStrainGradientPart( lambda,
                                                                                        mu,
                                                                                        lengthSquare,
                                                                                        deformation,
                                                                                        response,
                                                                                        tangents );

    response.elasticEnergyDensity = classical.elasticEnergyDensity + gradientEnergy;
    response.dissipation          = classical.dissipation;
  }

  double StrainGradientFiniteStrainVonMises::getDensity( const double* /*stateVars*/ ) const
  {
    if ( nMaterialProperties <= nMandatoryProperties )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": No density given in the material properties" );

    return materialProperties[nMandatoryProperties];
  }

} // namespace Marmot::Materials
