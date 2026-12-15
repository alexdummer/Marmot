#include "Marmot/StrainGradientLinearElastic.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotJournal.h"
#include <stdexcept>

namespace Marmot::Materials {

  namespace {

    /// Number of mandatory material properties: E, nu, l.
    constexpr int nMandatoryProperties = 3;

    /// Checks the material properties and returns the pointer for use in the member initializer list.
    const double* checkedProperties( const double* materialProperties, int nMaterialProperties )
    {
      if ( nMaterialProperties < nMandatoryProperties )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientLinearElastic expects the material "
                                     << "properties E, nu, l [, rho], but got " << nMaterialProperties );

      const double E  = materialProperties[0];
      const double nu = materialProperties[1];
      const double l  = materialProperties[2];

      if ( !( E > 0. ) || !( nu > -1. && nu < 0.5 ) || !( l >= 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientLinearElastic requires E > 0, "
                                     << "-1 < nu < 0.5 and l >= 0, but got E = " << E << ", nu = " << nu
                                     << ", l = " << l );
      return materialProperties;
    }

    constexpr double delta( int i, int j )
    {
      return i == j ? 1. : 0.;
    }
  } // namespace

  StrainGradientLinearElastic::StrainGradientLinearElastic( const double* materialProperties_,
                                                            int           nMaterialProperties_,
                                                            int           materialLabel )
    : MaterialStrainGradientFiniteStrain( checkedProperties( materialProperties_, nMaterialProperties_ ),
                                          nMaterialProperties_,
                                          materialLabel ),
      lambda(
        ContinuumMechanics::Elasticity::Isotropic::lameParameter( materialProperties_[0], materialProperties_[1] ) ),
      mu( ContinuumMechanics::Elasticity::Isotropic::shearModulus( materialProperties_[0], materialProperties_[1] ) ),
      lengthSquare( materialProperties_[2] * materialProperties_[2] )
  {
    stateLayout.finalize();

    constantTangents.dP_dF.zeros();
    constantTangents.dP_dG.zeros();
    constantTangents.dQ_dF.zeros();
    constantTangents.dQ_dG.zeros();

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        for ( int k = 0; k < 3; k++ )
          for ( int l = 0; l < 3; l++ ) {
            const double C_ijkl = lambda * delta( i, j ) * delta( k, l ) +
                                  mu * ( delta( i, k ) * delta( j, l ) + delta( i, l ) * delta( j, k ) );

            constantTangents.dP_dF( i, j, k, l ) = C_ijkl;

            // dQ_ijm / dG_kln = l^2 C_ijkl delta_mn
            for ( int m = 0; m < 3; m++ )
              constantTangents.dQ_dG( i, j, m, k, l, m ) = lengthSquare * C_ijkl;
          }
  }

  void StrainGradientLinearElastic::computeStress( ConstitutiveResponse& response,
                                                   AlgorithmicModuli&    tangents,
                                                   const Deformation&    deformation,
                                                   const TimeIncrement& /*timeIncrement*/ ) const
  {
    const auto& F = deformation.F;
    const auto& G = deformation.G;
    auto&       P = response.P;
    auto&       Q = response.Q;

    // infinitesimal strain and its trace
    Fastor::Tensor< double, 3, 3 > eps;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        eps( i, j ) = 0.5 * ( F( i, j ) + F( j, i ) ) - delta( i, j );

    const double trEps = eps( 0, 0 ) + eps( 1, 1 ) + eps( 2, 2 );

    double energy = 0.;

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ ) {
        P( i, j ) = lambda * trEps * delta( i, j ) + 2. * mu * eps( i, j );
        energy += 0.5 * P( i, j ) * eps( i, j );
      }

    // strain gradient eps_ij,k = 1/2 ( G_ijk + G_jik ) and double stress Q_ijk = l^2 C_ijmn eps_mn,k
    for ( int k = 0; k < 3; k++ ) {
      const double trGradEps = G( 0, 0, k ) + G( 1, 1, k ) + G( 2, 2, k );

      for ( int i = 0; i < 3; i++ )
        for ( int j = 0; j < 3; j++ ) {
          const double gradEps = 0.5 * ( G( i, j, k ) + G( j, i, k ) );
          Q( i, j, k )         = lengthSquare * ( lambda * trGradEps * delta( i, j ) + 2. * mu * gradEps );
          energy += 0.5 * Q( i, j, k ) * gradEps;
        }
    }

    response.elasticEnergyDensity = energy;
    response.dissipation          = 0.;

    tangents = constantTangents;
  }

  double StrainGradientLinearElastic::getDensity( const double* /*stateVars*/ ) const
  {
    if ( nMaterialProperties <= nMandatoryProperties )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": No density given in the material properties" );

    return materialProperties[nMandatoryProperties];
  }

} // namespace Marmot::Materials
