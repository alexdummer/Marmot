#include "Marmot/StrainGradientVonMises.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotVoigt.h"
#include <algorithm>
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
                                     << __PRETTY_FUNCTION__ << ": StrainGradientVonMises expects the material "
                                     << "properties E, nu, yieldStress, HLin, deltaYieldStress, delta, l [, rho], "
                                     << "but got " << nMaterialProperties );

      const double E                = materialProperties[0];
      const double nu               = materialProperties[1];
      const double yieldStress      = materialProperties[2];
      const double HLin             = materialProperties[3];
      const double deltaYieldStress = materialProperties[4];
      const double delta            = materialProperties[5];
      const double l                = materialProperties[6];

      if ( !( E > 0. ) || !( nu > -1. && nu < 0.5 ) || !( l >= 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientVonMises requires E > 0, "
                                     << "-1 < nu < 0.5 and l >= 0, but got E = " << E << ", nu = " << nu
                                     << ", l = " << l );

      if ( !( yieldStress > 0. ) || !( delta >= 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientVonMises requires yieldStress > 0 "
                                     << "and delta >= 0, but got yieldStress = " << yieldStress
                                     << ", delta = " << delta );

      // the steepest slope of the yield stress, at kappa = 0 for the exponential term
      const double G             = ContinuumMechanics::Elasticity::Isotropic::shearModulus( E, nu );
      const double steepestSlope = HLin + std::min( deltaYieldStress * delta, 0. );
      if ( !( steepestSlope > -3. * G ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientVonMises requires a softening slope "
                                     << "d fy / d kappa > -3 G = " << -3. * G << ", but got " << steepestSlope );

      return materialProperties;
    }

  } // namespace

  StrainGradientVonMises::StrainGradientVonMises( const double* materialProperties_,
                                                  int           nMaterialProperties_,
                                                  int           materialLabel )
    : MaterialStrainGradientFiniteStrain( checkedProperties( materialProperties_, nMaterialProperties_ ),
                                          nMaterialProperties_,
                                          materialLabel ),
      gradientElasticityProperties{ materialProperties_[0], materialProperties_[1], materialProperties_[6] },
      vonMises( materialProperties_, nVonMisesProperties, materialLabel ),
      gradientElasticity( gradientElasticityProperties.data(),
                          static_cast< int >( gradientElasticityProperties.size() ),
                          materialLabel ),
      compliance(
        ContinuumMechanics::Elasticity::Isotropic::complianceTensor( materialProperties_[0], materialProperties_[1] ) )
  {
    stateLayout.add( "plastic strain", 6 );
    stateLayout.add( "kappa", 1 );
    stateLayout.finalize();
  }

  void StrainGradientVonMises::computeStress( ConstitutiveResponse& response,
                                              AlgorithmicModuli&    tangents,
                                              const Deformation&    deformation,
                                              const TimeIncrement&  timeIncrement ) const
  {
    const auto& F = deformation.F;

    // second gradient part: the double stress, its energy and the constant tangents of the linear elastic model, for
    // a vanishing strain
    Deformation gradientDeformation;
    gradientDeformation.F.eye();
    gradientDeformation.G = deformation.G;

    ConstitutiveResponse gradientResponse;
    gradientElasticity.computeStress( gradientResponse, tangents, gradientDeformation, timeIncrement );

    // first gradient part: the return mapping of the classical model from the stress free state, i.e. for the elastic
    // trial strain as the strain increment
    Marmot::Math::Vector6d strain;
    strain << F( 0, 0 ) - 1., F( 1, 1 ) - 1., F( 2, 2 ) - 1., F( 0, 1 ) + F( 1, 0 ), F( 0, 2 ) + F( 2, 0 ),
      F( 1, 2 ) + F( 2, 1 );

    auto plasticStrain = stateLayout.getAs< Eigen::Map< Marmot::Math::Vector6d > >( response.stateVars,
                                                                                    "plastic strain" );

    double&      kappa    = stateLayout.getAs< double& >( response.stateVars, "kappa" );
    const double kappaOld = kappa;

    MaterialHypoElastic::state3D classical;
    classical.stateVars = &kappa;

    Marmot::Math::Matrix6d       dStress_dStrain;
    const Marmot::Math::Vector6d trialElasticStrain = strain - plasticStrain;
    vonMises.computeStress( classical, dStress_dStrain, trialElasticStrain, { timeIncrement.time, timeIncrement.dT } );

    // an elastic step leaves the state untouched
    if ( kappa > kappaOld )
      plasticStrain = strain - compliance * classical.stress;

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        response.P( i, j ) = classical.stress( Marmot::Math::Tensors::IndexNotation::toVoigt< 3 >( i, j ) );

    response.Q                    = gradientResponse.Q;
    response.elasticEnergyDensity = classical.elasticEnergyDensity + gradientResponse.elasticEnergyDensity;
    response.dissipation          = classical.dissipation;

    // the stress depends on the symmetric part of F only: d sigma_ij / d F_kl = d sigma_ij / d eps_kl
    tangents.dP_dF = ContinuumMechanics::Voigt::voigtToStiffness( dStress_dStrain );
  }

  double StrainGradientVonMises::getDensity( const double* /*stateVars*/ ) const
  {
    if ( nMaterialProperties <= nMandatoryProperties )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": No density given in the material properties" );

    return materialProperties[nMandatoryProperties];
  }

} // namespace Marmot::Materials
