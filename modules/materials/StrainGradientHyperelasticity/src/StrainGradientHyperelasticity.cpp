#include "Marmot/StrainGradientHyperelasticity.h"
#include "Marmot/MarmotDeformationMeasures.h"
#include "Marmot/MarmotEnergyDensityFunctions.h"
#include "Marmot/MarmotJournal.h"
#include <stdexcept>

namespace Marmot::Materials {

  namespace {
    namespace EDF = ContinuumMechanics::Elasticity::EnergyDensityFunctions;

    /// Number of mandatory material properties: K, G, l.
    constexpr int nMandatoryProperties = 3;

    /// Checks the material properties and returns the pointer for use in the member initializer list.
    const double* checkedProperties( const double* materialProperties, int nMaterialProperties )
    {
      if ( nMaterialProperties < nMandatoryProperties )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientHyperelasticity expects the material "
                                     << "properties K, G, l [, rho], but got " << nMaterialProperties );

      const double K = materialProperties[0];
      const double G = materialProperties[1];
      const double l = materialProperties[2];

      if ( !( K > 0. ) || !( G > 0. ) || !( l >= 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientHyperelasticity requires K > 0, "
                                     << "G > 0 and l >= 0, but got K = " << K << ", G = " << G << ", l = " << l );
      return materialProperties;
    }
  } // namespace

  StrainGradientHyperelasticity::StrainGradientHyperelasticity( const double* materialProperties_,
                                                                int           nMaterialProperties_,
                                                                int           materialLabel )
    : MaterialStrainGradientFiniteStrain( checkedProperties( materialProperties_, nMaterialProperties_ ),
                                          nMaterialProperties_,
                                          materialLabel ),
      bulkModulus( materialProperties_[0] ),
      shearModulus( materialProperties_[1] ),
      lambda( bulkModulus - 2. / 3. * shearModulus ),
      lengthSquare( materialProperties_[2] * materialProperties_[2] )
  {
    stateLayout.finalize();
  }

  void StrainGradientHyperelasticity::computeStress( ConstitutiveResponse& response,
                                                     AlgorithmicModuli&    tangents,
                                                     const Deformation&    deformation,
                                                     const TimeIncrement& /*timeIncrement*/ ) const
  {
    const auto& F     = deformation.F;
    auto&       P     = response.P;
    auto&       dP_dF = tangents.dP_dF;

    // --- the neo-Hooke part: S = 2 dPsi/dC, P_iJ = F_iI S_IJ ---
    const auto C            = ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( F );
    const auto [psi,
                dPsi_dC,
                d2Psi_dCdC] = EDF::SecondOrder::DecoupledPotential( C,
                                                                    EDF::Isochoric::NeoHooke{ shearModulus },
                                                                    EDF::Volumetric::DollSchweizerhof{ bulkModulus,
                                                                                                       1.,
                                                                                                       3. } );

    // FdS_iJKL = F_iI dS_IJ/dC_KL,   dS/dC = 2 d2Psi/dCdC
    Fastor::Tensor< double, 3, 3, 3, 3 > FdS;
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ ) {
        P( i, J ) = 2. * ( F( i, 0 ) * dPsi_dC( 0, J ) + F( i, 1 ) * dPsi_dC( 1, J ) + F( i, 2 ) * dPsi_dC( 2, J ) );
        for ( int K = 0; K < 3; K++ )
          for ( int L = 0; L < 3; L++ )
            FdS( i, J, K, L ) = 2. * ( F( i, 0 ) * d2Psi_dCdC( 0, J, K, L ) + F( i, 1 ) * d2Psi_dCdC( 1, J, K, L ) +
                                       F( i, 2 ) * d2Psi_dCdC( 2, J, K, L ) );
      }

    // dP_iJ/dF_kL = delta_ik S_LJ + F_iI dS_IJ/dC_MN dC_MN/dF_kL,   dC_MN/dF_kL = delta_ML F_kN + F_kM delta_NL
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ )
        for ( int k = 0; k < 3; k++ )
          for ( int L = 0; L < 3; L++ ) {
            double dP = ( FdS( i, J, L, 0 ) + FdS( i, J, 0, L ) ) * F( k, 0 ) +
                        ( FdS( i, J, L, 1 ) + FdS( i, J, 1, L ) ) * F( k, 1 ) +
                        ( FdS( i, J, L, 2 ) + FdS( i, J, 2, L ) ) * F( k, 2 );
            if ( i == k )
              dP += 2. * dPsi_dC( L, J );
            dP_dF( i, J, k, L ) = dP;
          }

    response.elasticEnergyDensity = psi + addStrainGradientPart( lambda,
                                                                 shearModulus,
                                                                 lengthSquare,
                                                                 deformation,
                                                                 response,
                                                                 tangents );
    response.dissipation          = 0.;
  }

  double StrainGradientHyperelasticity::addStrainGradientPart( double                lambda,
                                                               double                mu,
                                                               double                lengthSquare,
                                                               const Deformation&    deformation,
                                                               ConstitutiveResponse& response,
                                                               AlgorithmicModuli&    tangents )
  {
    const auto& F     = deformation.F;
    const auto& G     = deformation.G;
    auto&       P     = response.P;
    auto&       Q     = response.Q;
    auto&       dP_dF = tangents.dP_dF;
    auto&       dP_dG = tangents.dP_dG;
    auto&       dQ_dF = tangents.dQ_dF;
    auto&       dQ_dG = tangents.dQ_dG;

    // gradient of the Green-Lagrange strain, E_IJK = 1/2 ( F_iI G_iJK + F_iJ G_iIK ), and its conjugate double stress
    // Xi_IJK = l^2 ( lambda delta_IJ E_MMK + 2 mu E_IJK )
    Fastor::Tensor< double, 3, 3, 3 > FtG, Xi;
    for ( int I = 0; I < 3; I++ )
      for ( int J = 0; J < 3; J++ )
        for ( int K = 0; K < 3; K++ )
          FtG( I, J, K ) = F( 0, I ) * G( 0, J, K ) + F( 1, I ) * G( 1, J, K ) + F( 2, I ) * G( 2, J, K );

    double energy = 0.;
    for ( int K = 0; K < 3; K++ ) {
      const double trace = FtG( 0, 0, K ) + FtG( 1, 1, K ) + FtG( 2, 2, K );
      for ( int I = 0; I < 3; I++ )
        for ( int J = 0; J < 3; J++ ) {
          const double gradE = 0.5 * ( FtG( I, J, K ) + FtG( J, I, K ) );
          Xi( I, J, K )      = lengthSquare * ( ( I == J ? lambda * trace : 0. ) + 2. * mu * gradE );
          energy += 0.5 * Xi( I, J, K ) * gradE;
        }
    }

    // Q_iJK = F_iI Xi_IJK,   P_iJ += Xi_JMK G_iMK
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ ) {
        for ( int K = 0; K < 3; K++ )
          Q( i, J, K ) = F( i, 0 ) * Xi( 0, J, K ) + F( i, 1 ) * Xi( 1, J, K ) + F( i, 2 ) * Xi( 2, J, K );
        for ( int M = 0; M < 3; M++ )
          for ( int K = 0; K < 3; K++ )
            P( i, J ) += Xi( J, M, K ) * G( i, M, K );
      }

    // b_ik = F_iI F_kI,   GG_ik = G_iMK G_kMK,   FGt_ikM = F_iN G_kNM
    Fastor::Tensor< double, 3, 3 >    b, GG;
    Fastor::Tensor< double, 3, 3, 3 > FGt;
    for ( int i = 0; i < 3; i++ )
      for ( int k = 0; k < 3; k++ ) {
        b( i, k )  = F( i, 0 ) * F( k, 0 ) + F( i, 1 ) * F( k, 1 ) + F( i, 2 ) * F( k, 2 );
        GG( i, k ) = 0.;
        for ( int M = 0; M < 3; M++ ) {
          FGt( i, k, M ) = F( i, 0 ) * G( k, 0, M ) + F( i, 1 ) * G( k, 1, M ) + F( i, 2 ) * G( k, 2, M );
          for ( int K = 0; K < 3; K++ )
            GG( i, k ) += G( i, M, K ) * G( k, M, K );
        }
      }

    // With dXi_IJK/dF_kL = l^2 ( lambda delta_IJ G_kLK + mu ( delta_IL G_kJK + delta_JL G_kIK ) ) and
    // dXi_IJK/dG_kLM = l^2 delta_KM ( lambda delta_IJ F_kL + mu ( F_kI delta_JL + delta_IL F_kJ ) ):
    //
    //   dP_iJ/dF_kL  += l^2 ( lambda G_iJK G_kLK + mu ( delta_JL G_iMK G_kMK + G_iLK G_kJK ) )
    //   dP_iJ/dG_kLM  = delta_ik Xi_JLM + l^2 ( lambda F_kL G_iJM + mu ( F_kJ G_iLM + delta_JL F_kN G_iNM ) )
    //   dQ_iJK/dF_lM  = dP_lM/dG_iJK
    //   dQ_iJK/dG_lMN = l^2 delta_KN ( lambda F_iJ F_lM + mu ( F_iI F_lI delta_JM + F_iM F_lJ ) )
    dQ_dG.zeros();
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ )
        for ( int k = 0; k < 3; k++ )
          for ( int L = 0; L < 3; L++ ) {
            double dP = 0.;
            for ( int K = 0; K < 3; K++ )
              dP += lambda * G( i, J, K ) * G( k, L, K ) + mu * G( i, L, K ) * G( k, J, K );
            if ( J == L )
              dP += mu * GG( i, k );
            dP_dF( i, J, k, L ) += lengthSquare * dP;

            for ( int M = 0; M < 3; M++ ) {
              double dPdG = lengthSquare * ( lambda * F( k, L ) * G( i, J, M ) + mu * F( k, J ) * G( i, L, M ) );
              if ( J == L )
                dPdG += lengthSquare * mu * FGt( k, i, M );
              if ( i == k )
                dPdG += Xi( J, L, M );
              dP_dG( i, J, k, L, M ) = dPdG;
              dQ_dF( k, L, M, i, J ) = dPdG;
            }

            double dQ = lambda * F( i, J ) * F( k, L ) + mu * F( i, L ) * F( k, J );
            if ( J == L )
              dQ += mu * b( i, k );
            for ( int K = 0; K < 3; K++ )
              dQ_dG( i, J, K, k, L, K ) = lengthSquare * dQ;
          }

    return energy;
  }

  double StrainGradientHyperelasticity::getDensity( const double* /*stateVars*/ ) const
  {
    if ( nMaterialProperties <= nMandatoryProperties )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": No density given in the material properties" );

    return materialProperties[nMandatoryProperties];
  }

} // namespace Marmot::Materials
