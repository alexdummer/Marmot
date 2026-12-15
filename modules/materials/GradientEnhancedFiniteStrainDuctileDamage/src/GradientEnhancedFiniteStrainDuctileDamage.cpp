#include "Marmot/GradientEnhancedFiniteStrainDuctileDamage.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotNumericalDifferentiation.h"
#include "Marmot/MarmotStressMeasures.h"
#include "Marmot/MarmotTensorExponential.h"
#include "Marmot/MarmotUtils.h"
#include <Eigen/Dense>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <stdexcept>

namespace Marmot::Materials {

  using namespace Fastor;
  using namespace Marmot::Math::Tensors::FastorTensors;

  namespace {

    /// absolute tolerance of the return-map residual (the yield function is scaled by the yield stress); the round-off
    /// floor of the yield function of a stiff metal (K / fy ~ 400) is ~1e-12
    constexpr double newtonTol = 1e-10;
    /// number of material properties without the (optional) density
    constexpr int nRequiredProperties = 12;

    using namespace Marmot::Math::Tensors::FastorIndices;

    /// the local Newton and its implicit function theorem work on Eigen vectors (as Marmot's complex step does);
    /// this view maps Fastor's row-major tensors to them
    using Matrix9dRowMajor = Eigen::Matrix< double, 9, 9, Eigen::RowMajor >;

    /**
     * @brief Derivative of the trial elastic deformation gradient.
     * @param[in] FpInv Inverse of the plastic deformation gradient at the beginning of the increment.
     * @return @f$ \partial( F_{iK} F^{p,-1}_{KJ} ) / \partial F_{kL} = \delta_{ik} F^{p,-1}_{LJ} @f$.
     */
    Tensor3333d dFeTrial_dF( const Tensor33d& FpInv )
    {
      return einsum< IK, JL, to_IJKL >( Spatial3D::I, Fastor::transpose( FpInv ) );
    }

  } // namespace

  GradientEnhancedFiniteStrainDuctileDamage::GradientEnhancedFiniteStrainDuctileDamage(
    const double* materialProperties,
    int           nMaterialProperties,
    int           materialNumber )
    : Marmot::Materials::MaterialGradientEnhancedFiniteStrain< 1 >( materialProperties,
                                                                    nMaterialProperties,
                                                                    materialNumber ),
      K( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 0 ) ),
      G( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 1 ) ),
      fy( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 2 ) ),
      fyInf( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 3 ) ),
      delta( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 4 ) ),
      H( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 5 ) ),
      triaxialitySensitivity(
        Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 6 ) ),
      damageThreshold( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 7 ) ),
      softeningModulus( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 8 ) ),
      maxDamage( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 9 ) ),
      nonLocalRadius( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 10 ) ),
      weightingParameter( Marmot::Utilities::checkedMaterialProperty( materialProperties, nMaterialProperties, 11 ) )
  {
    if ( K <= 0.0 || G <= 0.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": bulk and shear modulus must be positive" );
    if ( fy <= 0.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": the yield stress must be positive" );
    // a softening yield stress would localize without regularization; the softening is the damage's
    if ( fyInf < fy || delta < 0.0 || H < 0.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__
                                   << ": expected a hardening yield stress (fyInf >= fy, delta >= 0, H >= 0)" );
    if ( triaxialitySensitivity < 0.0 || damageThreshold < 0.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__
                                   << ": the triaxiality sensitivity and the damage threshold must not be negative" );
    if ( softeningModulus <= 0.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": the softening modulus must be positive" );
    if ( maxDamage < 0.0 || maxDamage >= 1.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": expected 0 <= maximum damage < 1" );
    if ( nonLocalRadius <= 0.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": the nonlocal radius must be positive" );
    // m > 1 is the over-nonlocal formulation
    if ( weightingParameter < 0.0 )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__
                                   << ": the nonlocal weighting parameter must not be negative" );

    stateLayout.add( "Fp", 9 );     // plastic deformation gradient
    stateLayout.add( "alphaP", 1 ); // equivalent plastic strain
    stateLayout.add( "alphaD", 1 ); // local damage variable, the source L of the nonlocal balance
    stateLayout.add( "kappa", 1 );  // damage history
    stateLayout.add( "omega", 1 );  // scalar damage
    stateLayout.finalize();
  }

  double GradientEnhancedFiniteStrainDuctileDamage::getDensity( const double* stateVars ) const
  {
    if ( nMaterialProperties <= nRequiredProperties )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": density not provided (property 12)" );
    return materialProperties[nRequiredProperties];
  }

  void GradientEnhancedFiniteStrainDuctileDamage::initializeYourself( double* stateVars, int nStateVars )
  {
    for ( int i = 0; i < nStateVars; ++i )
      stateVars[i] = 0.0;

    std::memcpy( stateLayout.getPtr( stateVars, "Fp" ), Spatial3D::I.data(), 9 * sizeof( double ) );
  }

  GradientEnhancedFiniteStrainDuctileDamage::ReturnMapping GradientEnhancedFiniteStrainDuctileDamage::returnMapping(
    const Tensor33d&    F,
    const TensorMap33d& FpOld,
    double              alphaPOld,
    double              alphaDOld ) const
  {
    using namespace Eigen;

    // a copy of the state: Fastor's products of a map of host memory trip GCC's -Wmaybe-uninitialized
    const Tensor33d FpOldCopy( FpOld );
    const Tensor33d FpOldInv = Fastor::inverse( FpOldCopy );
    const Tensor33d FeTrial  = F % FpOldInv;

    const double JeTrial = Fastor::determinant( FeTrial );
    if ( !( JeTrial > 0.0 ) || !std::isfinite( JeTrial ) )
      throw Marmot::Utilities::StressUpdateFailed( Marmot::Utilities::MakeString()
                                                   << __PRETTY_FUNCTION__ << ": non-positive elastic volume ratio" );

    const Tensor33d MTrial       = mandelStress( FeTrial );
    const double    sigmaEqTrial = equivalentStress( MTrial );
    const double    fTrial       = sigmaEqTrial - yieldStress( alphaPOld );

    ReturnMapping r;
    if ( fTrial <= 0.0 ) {
      r.Fe          = FeTrial;
      r.FpNew       = FpOldCopy;
      r.alphaP      = alphaPOld;
      r.alphaD      = alphaDOld;
      r.plasticWork = 0.0;
      r.dFe_dF      = dFeTrial_dF( FpOldInv );
      r.dAlphaD_dF  = Tensor33d( 0.0 );
      return r;
    }

    auto residual = [&]( const VectorXcd& X_ ) -> VectorXcd {
      return returnMappingResidual< Marmot::Math::complexDouble >( X_, FeTrial, alphaPOld );
    };

    // an iterate whose deviator has turned against the trial deviator has crossed the axis of the cylinder
    const Tensor33d devTrial   = Marmot::Math::Tensors::deviatoric( MTrial );
    const auto      admissible = [&]( const VectorXd& X_ ) {
      const Tensor33d dev_ = Marmot::Math::Tensors::deviatoric(
        mandelStress( Tensor33d( X_.head( 9 ).eval().data() ) ) );
      return X_( 10 ) >= 0.0 && Fastor::inner( dev_, devTrial ) > 0.0;
    };

    // initial guesses: the radial return of the linearized (Hencky) problem, exact for small strains, and fractions
    // of it
    const double hardeningModulus = delta * ( fyInf - fy ) * std::exp( -delta * alphaPOld ) + H;
    const double dLambdaLinear    = fTrial / ( 3. * G + hardeningModulus );

    VectorXd X( 11 ), R;
    MatrixXd dR_dX;
    bool     converged = false;
    for ( const double fraction : { 1.0, 0.5, 0.25, 0.9 } ) {
      const double dLambda0 = fraction * dLambdaLinear;
      Tensor33d    dFp0;
      try {
        dFp0 = ContinuumMechanics::Plasticity::FlowIntegration::exponentialMapScalingAndSquaring(
          Tensor33d( 1.5 * dLambda0 / sigmaEqTrial * devTrial ) );
      }
      catch ( const Marmot::Math::Tensors::TensorExponential::ExponentialMapFailed& ) {
        continue;
      }
      const Tensor33d Fe0 = FeTrial % Fastor::inverse( dFp0 );
      X.head( 9 )         = Map< const Matrix< double, 9, 1 > >( Fe0.data() );
      X( 9 )              = alphaPOld + dLambda0;
      X( 10 )             = dLambda0;
      if ( admissible( X ) &&
           ContinuumMechanics::Algorithms::newtonWithBacktracking( residual, X, R, dR_dX, admissible, newtonTol ) ) {
        converged = true;
        break;
      }
    }
    if ( !converged || !( X( 10 ) > 0.0 ) )
      throw Marmot::Utilities::StressUpdateFailed( Marmot::Utilities::MakeString()
                                                   << __PRETTY_FUNCTION__ << ": the return mapping did not converge" );

    r.Fe                    = Tensor33d( X.head( 9 ).eval().data() );
    r.alphaP                = X( 9 );
    const double    dLambda = X( 10 );
    const Tensor33d M       = mandelStress( r.Fe );
    r.plasticWork           = dLambda * equivalentStress( M ); // M : dLambda N

    r.FpNew = Fastor::inverse( r.Fe ) % FeTrial % FpOldCopy;

    // implicit function theorem: R( X, FeTrial ) = 0 with dR/dFeTrial = [-I; 0; 0]
    const Tensor3333d dFeTr_dF                 = dFeTrial_dF( FpOldInv );
    MatrixXd          dR_dF                    = MatrixXd::Zero( 11, 9 );
    dR_dF.topRows( 9 )                         = -Map< const Matrix9dRowMajor >( dFeTr_dF.data() );
    const MatrixXd dX_dF                       = -dR_dX.colPivHouseholderQr().solve( dR_dF );
    Map< Matrix9dRowMajor >( r.dFe_dF.data() ) = dX_dF.topRows( 9 );

    // the local damage variable, alphaD = alphaD_n + w( M( Fe ) ) dLambda, with dw/dFe by the complex step
    const auto weight = [&]( const VectorXcd& Fe_ ) -> VectorXcd {
      return VectorXcd::Constant( 1,
                                  triaxialityWeight(
                                    mandelStress( Tensor33t< Marmot::Math::complexDouble >( Fe_.eval().data() ) ) ) );
    };
    const auto [w, dW_dFe] = Marmot::Math::Differentiation::Numerical::Complex::
      forwardDifference( weight, Map< const Matrix< double, 9, 1 > >( r.Fe.data() ) );
    r.alphaD                                             = alphaDOld + w( 0 ) * dLambda;
    Map< Marmot::Math::Vector9d >( r.dAlphaD_dF.data() ) = w( 0 ) * dX_dF.row( 10 ).transpose() +
                                                           dLambda * ( dW_dFe * dX_dF.topRows( 9 ) ).transpose();

    return r;
  }

  void GradientEnhancedFiniteStrainDuctileDamage::computeStress( ConstitutiveResponse< 3 >& response,
                                                                 AlgorithmicModuli< 3 >&    tangents,
                                                                 const Deformation< 3 >&    deformation,
                                                                 const TimeIncrement&       timeIncrement ) const
  {
    double*      sv     = response.stateVars;
    TensorMap33d Fp     = stateLayout.getAs< TensorMap33d >( sv, "Fp" );
    double&      alphaP = stateLayout.getAs< double& >( sv, "alphaP" );
    double&      alphaD = stateLayout.getAs< double& >( sv, "alphaD" );
    double&      kappa  = stateLayout.getAs< double& >( sv, "kappa" );
    double&      omega  = stateLayout.getAs< double& >( sv, "omega" );

    const Tensor33d F( deformation.F );
    const double    N = deformation.N( 0 );

    const ReturnMapping r = returnMapping( F, Fp, alphaP, alphaD );

    std::memcpy( Fp.data(), r.FpNew.data(), 9 * sizeof( double ) );
    alphaP = r.alphaP;
    alphaD = r.alphaD;

    // implicit-gradient damage, irreversible through the history maximum kappa, setting in at the threshold kappa0
    const double m             = weightingParameter;
    const double omegaOld      = omega;
    const double kappaOld      = kappa;
    const double alphaWeighted = m * N + ( 1.0 - m ) * alphaD;
    kappa                      = std::max( kappaOld, alphaWeighted );
    const double decay = kappa > damageThreshold ? std::exp( -( kappa - damageThreshold ) / softeningModulus ) : 1.0;
    const double omegaFree     = 1.0 - decay;
    omega                      = std::min( omegaFree, maxDamage );
    const bool   loading       = alphaWeighted > kappaOld && kappa > damageThreshold && omegaFree < maxDamage;
    const double dOmega_dKappa = loading ? decay / softeningModulus : 0.0;

    // effective Kirchhoff stress and its sensitivity to Fe, as in FiniteStrainJ2Plasticity
    const auto [Ce,
                dCe_dFe] = ContinuumMechanics::Kinematics::DeformationMeasures::FirstOrder::rightCauchyGreen( r.Fe );
    const auto [psiEff,
                dPsi_dCe,
                d2Psi]   = ContinuumMechanics::Elasticity::EnergyDensityFunctions::SecondOrder::PenceGouPotentialB( Ce,
                                                                                                                  K,
                                                                                                                  G );
    const Tensor33d PK2  = 2. * dPsi_dCe;
    const auto [tauEff,
                dTau_dPK2,
                dTau_dFePartial]  = ContinuumMechanics::StressMeasures::FirstOrder::KirchhoffStressFromPK2( PK2, r.Fe );
    const Tensor3333d dPK2_dFe    = einsum< ijKL, KLMN >( Tensor3333d( 2. * d2Psi ), dCe_dFe );
    const Tensor3333d dTauEff_dFe = einsum< ijKL, KLMN >( dTau_dPK2, dPK2_dFe ) + dTau_dFePartial;

    response.tau                  = ( 1.0 - omega ) * tauEff;
    response.L( 0 )               = alphaD;
    response.nonLocalRadius( 0 )  = nonLocalRadius;
    response.elasticEnergyDensity = ( 1.0 - omega ) * psiEff;
    // cumulative: the host carries the dissipation of the previous increments in
    response.dissipation += ( 1.0 - omega ) * r.plasticWork + psiEff * ( omega - omegaOld );

    // tangents: tau = (1 - omega) tauEff( Fe( F ) ), omega( kappa ), kappa = m N + (1 - m) alphaD( F )
    const Tensor33d dOmega_dF = dOmega_dKappa * ( 1.0 - m ) * r.dAlphaD_dF;
    const double    dOmega_dN = dOmega_dKappa * m;

    tangents.dTau_dF = ( 1.0 - omega ) * Tensor3333d( einsum< ijKL, KLMN >( dTauEff_dFe, r.dFe_dF ) ) -
                       Tensor3333d( outer( tauEff, dOmega_dF ) );
    tangents.dTau_dN[0]    = -dOmega_dN * tauEff;
    tangents.dL_dF[0]      = r.dAlphaD_dF;
    tangents.dL_dN( 0, 0 ) = 0.0;
  }

} // namespace Marmot::Materials
