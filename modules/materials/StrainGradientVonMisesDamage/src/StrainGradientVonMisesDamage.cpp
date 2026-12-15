#include "Marmot/StrainGradientVonMisesDamage.h"
#include "Marmot/MarmotConstants.h"
#include "Marmot/MarmotDecreasingInteractions.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotVoigt.h"
#include <cmath>
#include <stdexcept>

namespace Marmot::Materials {

  namespace {

    /// Number of mandatory material properties: E, nu, yieldStress, epsilonF, l.
    constexpr int nMandatoryProperties = 5;

    /// Indices of the optional material properties beta (default 0: elastic double stress), eta (default 0: linear
    /// decrease of the interactions) and rho.
    constexpr int betaIndex = 5, etaIndex = 6, densityIndex = 7;

    /// The coupling of the damage to the double stress: the sixth material property, if given.
    double couplingOfTheDamage( const double* materialProperties, int nMaterialProperties )
    {
      return nMaterialProperties > betaIndex ? materialProperties[betaIndex] : 0.;
    }

    /// The rate of decrease of the interactions: the seventh material property, if given.
    double rateOfDecrease( const double* materialProperties, int nMaterialProperties )
    {
      return nMaterialProperties > etaIndex ? materialProperties[etaIndex] : 0.;
    }

    /// Checks the material properties and returns the pointer for use in the member initializer list.
    const double* checkedProperties( const double* materialProperties, int nMaterialProperties )
    {
      if ( nMaterialProperties < nMandatoryProperties )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientVonMisesDamage expects the material "
                                     << "properties E, nu, yieldStress, epsilonF, l [, beta [, eta [, rho]]], but got "
                                     << nMaterialProperties );

      const double E           = materialProperties[0];
      const double nu          = materialProperties[1];
      const double yieldStress = materialProperties[2];
      const double epsilonF    = materialProperties[3];
      const double l           = materialProperties[4];
      const double beta        = couplingOfTheDamage( materialProperties, nMaterialProperties );
      const double eta         = rateOfDecrease( materialProperties, nMaterialProperties );

      if ( !( E > 0. ) || !( nu > -1. && nu < 0.5 ) || !( l >= 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientVonMisesDamage requires E > 0, "
                                     << "-1 < nu < 0.5 and l >= 0, but got E = " << E << ", nu = " << nu
                                     << ", l = " << l );

      if ( !( yieldStress > 0. ) || !( epsilonF > 0. ) || !( beta >= 0. && beta <= 1. ) || !( eta >= 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientVonMisesDamage requires "
                                     << "yieldStress > 0, epsilonF > 0, 0 <= beta <= 1 and eta >= 0, but got "
                                     << "yieldStress = " << yieldStress << ", epsilonF = " << epsilonF
                                     << ", beta = " << beta << ", eta = " << eta );

      return materialProperties;
    }

  } // namespace

  StrainGradientVonMisesDamage::StrainGradientVonMisesDamage( const double* materialProperties_,
                                                              int           nMaterialProperties_,
                                                              int           materialLabel )
    : MaterialStrainGradientFiniteStrain( checkedProperties( materialProperties_, nMaterialProperties_ ),
                                          nMaterialProperties_,
                                          materialLabel ),
      idealPlasticityProperties{ materialProperties_[0], materialProperties_[1], materialProperties_[2], 0., 0., 0. },
      gradientElasticityProperties{ materialProperties_[0], materialProperties_[1], materialProperties_[4] },
      vonMises( idealPlasticityProperties.data(),
                static_cast< int >( idealPlasticityProperties.size() ),
                materialLabel ),
      gradientElasticity( gradientElasticityProperties.data(),
                          static_cast< int >( gradientElasticityProperties.size() ),
                          materialLabel ),
      compliance(
        ContinuumMechanics::Elasticity::Isotropic::complianceTensor( materialProperties_[0], materialProperties_[1] ) ),
      yieldStress( materialProperties_[2] ),
      epsilonF( materialProperties_[3] ),
      beta( couplingOfTheDamage( materialProperties_, nMaterialProperties_ ) ),
      eta( rateOfDecrease( materialProperties_, nMaterialProperties_ ) )
  {
    stateLayout.add( "plastic strain", 6 );
    stateLayout.add( "kappa", 1 );
    stateLayout.add( "omega", 1 );
    stateLayout.add( "dissipated energy", 1 );
    stateLayout.finalize();
  }

  void StrainGradientVonMisesDamage::computeStress( ConstitutiveResponse& response,
                                                    AlgorithmicModuli&    tangents,
                                                    const Deformation&    deformation,
                                                    const TimeIncrement&  timeIncrement ) const
  {
    const auto& F = deformation.F;

    // undamaged second gradient part: the double stress, its energy and the constant tangents of the linear elastic
    // model, for a vanishing strain
    Deformation gradientDeformation;
    gradientDeformation.F.eye();
    gradientDeformation.G = deformation.G;

    ConstitutiveResponse gradientResponse;
    gradientElasticity.computeStress( gradientResponse, tangents, gradientDeformation, timeIncrement );

    // effective stress: the return mapping of the classical model from the stress free state, i.e. for the elastic
    // trial strain as the strain increment
    Marmot::Math::Vector6d strain;
    strain << F( 0, 0 ) - 1., F( 1, 1 ) - 1., F( 2, 2 ) - 1., F( 0, 1 ) + F( 1, 0 ), F( 0, 2 ) + F( 2, 0 ),
      F( 1, 2 ) + F( 2, 1 );

    auto plasticStrain = stateLayout.getAs< Eigen::Map< Marmot::Math::Vector6d > >( response.stateVars,
                                                                                    "plastic strain" );

    double&      kappa            = stateLayout.getAs< double& >( response.stateVars, "kappa" );
    double&      omega            = stateLayout.getAs< double& >( response.stateVars, "omega" );
    double&      dissipatedEnergy = stateLayout.getAs< double& >( response.stateVars, "dissipated energy" );
    const double kappaOld         = kappa;
    const double omegaOld         = omega;

    MaterialHypoElastic::state3D effective;
    effective.stateVars = &kappa;

    Marmot::Math::Matrix6d       dStress_dStrain;
    const Marmot::Math::Vector6d trialElasticStrain = strain - plasticStrain;
    vonMises.computeStress( effective, dStress_dStrain, trialElasticStrain, { timeIncrement.time, timeIncrement.dT } );

    // an elastic step leaves the state untouched
    const bool plasticStep = kappa > kappaOld;
    if ( plasticStep ) {
      plasticStrain = strain - compliance * effective.stress;
      omega         = 1. - std::exp( -kappa / epsilonF );
    }

    const double integrity                                    = 1. - omega;
    const auto [gradientIntegrity, dGradientIntegrity_dOmega] = interactions( omega );

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        response.P( i, j ) = integrity * effective.stress( Marmot::Math::Tensors::IndexNotation::toVoigt< 3 >( i, j ) );

    response.Q                    = gradientIntegrity * gradientResponse.Q;
    response.elasticEnergyDensity = integrity * effective.elasticEnergyDensity +
                                    gradientIntegrity * gradientResponse.elasticEnergyDensity;

    // plastic work: the integral of ( 1 - omega ) fy d kappa = fy epsilonF d omega; and the energy released by the
    // damage, with the energy release rate at the end of the increment
    response.dissipation = ( yieldStress * epsilonF + effective.elasticEnergyDensity -
                             dGradientIntegrity_dOmega * gradientResponse.elasticEnergyDensity ) *
                           ( omega - omegaOld );
    dissipatedEnergy += response.dissipation;

    // the stress depends on the symmetric part of F only: d sigma_ij / d F_kl = d sigma_ij / d eps_kl
    dStress_dStrain *= integrity;
    tangents.dQ_dG *= gradientIntegrity;

    if ( plasticStep ) {
      // the damage grows with kappa, and by the return mapping d kappa / d eps = sqrt( 2/3 ) n with the direction
      // n = s / || s || of the deviator of the effective stress
      const Marmot::Math::Vector6d deviator = ContinuumMechanics::Voigt::IDev * effective.stress;
      const double                 rho      = std::sqrt( 2. * ContinuumMechanics::Invariants::J2( effective.stress ) );
      const Marmot::Math::Vector6d dOmega_dStrain = integrity / epsilonF * Marmot::Math::Constants::sqrt2_3 / rho *
                                                    deviator;

      dStress_dStrain -= effective.stress * dOmega_dStrain.transpose();

      if ( beta > 0. )
        for ( int i = 0; i < 3; i++ )
          for ( int j = 0; j < 3; j++ )
            for ( int k = 0; k < 3; k++ )
              for ( int l = 0; l < 3; l++ )
                for ( int m = 0; m < 3; m++ )
                  tangents.dQ_dF( i, j, k, l, m ) = dGradientIntegrity_dOmega * gradientResponse.Q( i, j, k ) *
                                                    dOmega_dStrain(
                                                      Marmot::Math::Tensors::IndexNotation::toVoigt< 3 >( l, m ) );
    }

    tangents.dP_dF = ContinuumMechanics::Voigt::voigtToStiffness( dStress_dStrain );
  }

  std::pair< double, double > StrainGradientVonMisesDamage::interactions( double omega ) const
  {
    if ( eta == 0. )
      return { 1. - beta * omega, -beta };

    // Poh & Sun (2017) with the residual interactions R = 1 - beta; the derivative is needed for omega > 0 only
    const auto [g, dg_dOmega] = ContinuumMechanics::Degradation::GradientDamage::DecreasingInteractions::FirstOrder::
      poh( omega, eta, 1. - beta );
    return { g, dg_dOmega };
  }

  double StrainGradientVonMisesDamage::getDensity( const double* /*stateVars*/ ) const
  {
    if ( nMaterialProperties <= densityIndex )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": No density given in the material properties" );

    return materialProperties[densityIndex];
  }

} // namespace Marmot::Materials
