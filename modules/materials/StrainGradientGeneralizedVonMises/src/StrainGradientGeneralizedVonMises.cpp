#include "Marmot/StrainGradientGeneralizedVonMises.h"
#include "Marmot/MarmotElasticity.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotJournal.h"
#include <cmath>
#include <stdexcept>

namespace Marmot::Materials {

  namespace {

    /// Number of mandatory material properties: E, nu, yieldStress, H, le, lp.
    constexpr int nMandatoryProperties = 6;

    /// Tolerance of the scalar equation of the update, relative to the yield stress.
    constexpr double relativeTolerance = 1e-13;

    /// Maximum number of iterations of the scalar equation.
    constexpr int maxIterations = 100;

    /// Checks the material properties and returns the pointer for use in the member initializer list.
    const double* checkedProperties( const double* materialProperties, int nMaterialProperties )
    {
      if ( nMaterialProperties < nMandatoryProperties )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientGeneralizedVonMises expects the "
                                     << "material properties E, nu, yieldStress, H, le, lp [, rho], but got "
                                     << nMaterialProperties );

      const double E           = materialProperties[0];
      const double nu          = materialProperties[1];
      const double yieldStress = materialProperties[2];
      const double H           = materialProperties[3];
      const double le          = materialProperties[4];
      const double lp          = materialProperties[5];

      if ( !( E > 0. ) || !( nu > -1. && nu < 0.5 ) || !( yieldStress > 0. ) || !( H >= 0. ) || !( le >= 0. ) ||
           !( lp > 0. ) )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": StrainGradientGeneralizedVonMises requires E > 0, "
                                     << "-1 < nu < 0.5, yieldStress > 0, H >= 0, le >= 0 and lp > 0, but got E = " << E
                                     << ", nu = " << nu << ", yieldStress = " << yieldStress << ", H = " << H
                                     << ", le = " << le << ", lp = " << lp );
      return materialProperties;
    }

    constexpr double delta( int i, int j )
    {
      return i == j ? 1. : 0.;
    }

    /// The position of a component of the generalized deviatoric vectors: the strain (ij) and the strain gradient (ijk)
    constexpr int index2( int i, int j )
    {
      return 3 * i + j;
    }
    constexpr int index3( int i, int j, int k )
    {
      return 9 + 9 * i + 3 * j + k;
    }

  } // namespace

  StrainGradientGeneralizedVonMises::StrainGradientGeneralizedVonMises( const double* materialProperties_,
                                                                        int           nMaterialProperties_,
                                                                        int           materialLabel )
    : MaterialStrainGradientFiniteStrain( checkedProperties( materialProperties_, nMaterialProperties_ ),
                                          nMaterialProperties_,
                                          materialLabel ),
      K( materialProperties_[0] / ( 3. * ( 1. - 2. * materialProperties_[1] ) ) ),
      G( ContinuumMechanics::Elasticity::Isotropic::shearModulus( materialProperties_[0], materialProperties_[1] ) ),
      yieldStress( materialProperties_[2] ),
      H( materialProperties_[3] ),
      le( materialProperties_[4] ),
      lp( materialProperties_[5] ),
      r2( ( materialProperties_[4] / materialProperties_[5] ) * ( materialProperties_[4] / materialProperties_[5] ) )
  {
    stateLayout.add( "plastic strain", 9 );
    stateLayout.add( "plastic strain gradient", 27 );
    stateLayout.add( "q", 1 );
    stateLayout.finalize();
  }

  double StrainGradientGeneralizedVonMises::plasticMultiplier( double A, double B, double qOld ) const
  {
    // phi( dq ) = sqrt( 3/2 ( a^2 A + b^2 B ) ) - S, with S = fy( qOld + dq ), a = S / ( S + 3 G dq ),
    // b = S / ( S + 3 G r^2 dq ): strictly decreasing, positive at dq = 0
    const auto phi = [&]( double dq, double& dPhi ) {
      const double S        = yieldStress + H * ( qOld + dq );
      const double a        = S / ( S + 3. * G * dq );
      const double b        = S / ( S + 3. * G * r2 * dq );
      const double da       = 3. * G * ( H * dq - S ) / ( ( S + 3. * G * dq ) * ( S + 3. * G * dq ) );
      const double db       = 3. * G * r2 * ( H * dq - S ) / ( ( S + 3. * G * r2 * dq ) * ( S + 3. * G * r2 * dq ) );
      const double effTrial = std::sqrt( 1.5 * ( a * a * A + b * b * B ) );
      dPhi                  = 1.5 * ( a * da * A + b * db * B ) / effTrial - H;
      return effTrial - S;
    };

    // a bracket [lo, hi] of the root: phi decreases, and the radial return of r = 1 is a first guess of hi
    const double fyOld = yieldStress + H * qOld;
    double       lo = 0., hi = ( std::sqrt( 1.5 * ( A + B ) ) - fyOld ) / ( 3. * G + H );
    double       dPhi;
    for ( int i = 0; i < 64 && phi( hi, dPhi ) > 0.; i++ )
      hi *= 2.;
    if ( !( phi( hi, dPhi ) <= 0. ) )
      throw Marmot::Utilities::StressUpdateFailed( Marmot::Utilities::MakeString()
                                                   << __PRETTY_FUNCTION__ << ": no plastic multiplier found" );

    double dq = 0.5 * ( lo + hi );
    for ( int i = 0; i < maxIterations; i++ ) {
      const double value = phi( dq, dPhi );
      if ( std::abs( value ) < relativeTolerance * yieldStress )
        return dq;
      ( value > 0. ? lo : hi ) = dq;
      // Newton, safeguarded by the bracket
      const double newton = dq - value / dPhi;
      dq                  = newton > lo && newton < hi ? newton : 0.5 * ( lo + hi );
    }
    throw Marmot::Utilities::StressUpdateFailed(
      Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": the plastic multiplier did not converge" );
  }

  void StrainGradientGeneralizedVonMises::computeStress( ConstitutiveResponse& response,
                                                         AlgorithmicModuli&    tangents,
                                                         const Deformation&    deformation,
                                                         const TimeIncrement& /*timeIncrement*/ ) const
  {
    const auto& F  = deformation.F;
    const auto& Gr = deformation.G;

    // volumetric parts, elastic
    const double theta = F( 0, 0 ) + F( 1, 1 ) + F( 2, 2 ) - 3.;
    double       thetaGrad[3];
    for ( int k = 0; k < 3; k++ )
      thetaGrad[k] = Gr( 0, 0, k ) + Gr( 1, 1, k ) + Gr( 2, 2, k );

    // the generalized deviatoric strain y = ( e, lp eta^D )
    Vector36d y;
    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ ) {
        y( index2( i, j ) ) = 0.5 * ( F( i, j ) + F( j, i ) ) - delta( i, j ) * ( 1. + theta / 3. );
        for ( int k = 0; k < 3; k++ )
          y( index3( i, j, k ) ) = lp * ( 0.5 * ( Gr( i, j, k ) + Gr( j, i, k ) ) - delta( i, j ) * thetaGrad[k] / 3. );
      }

    double* plasticStrain         = stateLayout.getPtr( response.stateVars, "plastic strain" );
    double* plasticStrainGradient = stateLayout.getPtr( response.stateVars, "plastic strain gradient" );
    double& q                     = stateLayout.getAs< double& >( response.stateVars, "q" );

    Vector36d yp;
    for ( int a = 0; a < 9; a++ )
      yp( a ) = plasticStrain[a];
    for ( int a = 0; a < 27; a++ )
      yp( 9 + a ) = lp * plasticStrainGradient[a];

    // trial state x = 2 G diag( 1, r^2 ) ( y - yp )
    Vector36d x = 2. * G * ( y - yp );
    x.tail< 27 >() *= r2;
    const double A       = x.head< 9 >().squaredNorm();
    const double B       = x.tail< 27 >().squaredNorm();
    const double STrial  = std::sqrt( 1.5 * ( A + B ) );
    const double fyTrial = yieldStress + H * q;

    // the tangent dx/dy, the elastic one diag( 2 G, 2 G r^2 ) unless the state flows
    Eigen::Matrix< double, 36, 36 > dX_dY       = Eigen::Matrix< double, 36, 36 >::Zero();
    double                          dissipation = 0.;

    if ( STrial <= fyTrial ) {
      dX_dY.diagonal().head< 9 >().setConstant( 2. * G );
      dX_dY.diagonal().tail< 27 >().setConstant( 2. * G * r2 );
    }
    else {
      const double dq = plasticMultiplier( A, B, q );
      const double S  = fyTrial + H * dq;
      const double a  = S / ( S + 3. * G * dq );
      const double b  = S / ( S + 3. * G * r2 * dq );
      x.head< 9 >() *= a;
      x.tail< 27 >() *= b;

      const Vector36d n = 1.5 / S * x;
      yp += dq * n;
      q += dq;
      dissipation = S * dq;

      // Xi = ( P - dq / S n n^T )^-1 with P^-1 = diag( 2 G a, 2 G r^2 b ) (Sherman-Morrison), and the consistency
      // condition: dx/dy = Xi - Xi n ( Xi n )^T / ( H + n^T Xi n )
      Vector36d pInv;
      pInv.head< 9 >().setConstant( 2. * G * a );
      pInv.tail< 27 >().setConstant( 2. * G * r2 * b );
      const Vector36d pInvN = pInv.cwiseProduct( n );
      const double    beta  = ( dq / S ) / ( 1. - ( dq / S ) * n.dot( pInvN ) );

      dX_dY.diagonal() = pInv;
      dX_dY += beta * pInvN * pInvN.transpose();
      const Vector36d xiN = dX_dY * n;
      dX_dY -= xiN * xiN.transpose() / ( H + n.dot( xiN ) );

      for ( int a_ = 0; a_ < 9; a_++ )
        plasticStrain[a_] = yp( a_ );
      for ( int a_ = 0; a_ < 27; a_++ )
        plasticStrainGradient[a_] = yp( 9 + a_ ) / lp;
    }

    // stresses: sigma = K theta I + s, mu = le^2 K delta_ij theta_,k + lp ( m / lp )
    auto&  P      = response.P;
    auto&  Q      = response.Q;
    double energy = 0.5 * K * theta * theta + 0.25 / G * x.head< 9 >().squaredNorm();
    for ( int k = 0; k < 3; k++ )
      energy += 0.5 * le * le * K * thetaGrad[k] * thetaGrad[k];
    if ( r2 > 0. )
      energy += 0.25 / ( G * r2 ) * x.tail< 27 >().squaredNorm();

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ ) {
        P( i, j ) = K * theta * delta( i, j ) + x( index2( i, j ) );
        for ( int k = 0; k < 3; k++ )
          Q( i, j, k ) = le * le * K * thetaGrad[k] * delta( i, j ) + lp * x( index3( i, j, k ) );
      }

    response.elasticEnergyDensity = energy;
    response.dissipation          = dissipation;

    // the tangents, through dy/dF = dev sym and dy/dG = lp dev sym of the first two indices
    const auto devSym = [&]( int i, int j, int k, int l ) {
      return 0.5 * ( delta( i, k ) * delta( j, l ) + delta( i, l ) * delta( j, k ) ) -
             delta( i, j ) * delta( k, l ) / 3.;
    };

    // dX/dF ( 36 x 9 ) and dX/dG ( 36 x 27 )
    Eigen::Matrix< double, 36, 9 >  dX_dF = Eigen::Matrix< double, 36, 9 >::Zero();
    Eigen::Matrix< double, 36, 27 > dX_dG = Eigen::Matrix< double, 36, 27 >::Zero();
    for ( int k = 0; k < 3; k++ )
      for ( int l = 0; l < 3; l++ )
        for ( int i = 0; i < 3; i++ )
          for ( int j = 0; j < 3; j++ ) {
            const double d = devSym( i, j, k, l );
            if ( d == 0. )
              continue;
            dX_dF.col( index2( k, l ) ) += d * dX_dY.col( index2( i, j ) );
            for ( int m = 0; m < 3; m++ )
              dX_dG.col( index3( k, l, m ) - 9 ) += lp * d * dX_dY.col( index3( i, j, m ) );
          }

    for ( int i = 0; i < 3; i++ )
      for ( int j = 0; j < 3; j++ )
        for ( int k = 0; k < 3; k++ )
          for ( int l = 0; l < 3; l++ ) {
            tangents.dP_dF( i, j, k, l ) = K * delta( i, j ) * delta( k, l ) + dX_dF( index2( i, j ), index2( k, l ) );
            for ( int m = 0; m < 3; m++ ) {
              tangents.dP_dG( i, j, k, l, m ) = dX_dG( index2( i, j ), index3( k, l, m ) - 9 );
              tangents.dQ_dF( i, j, m, k, l ) = lp * dX_dF( index3( i, j, m ), index2( k, l ) );
              for ( int n = 0; n < 3; n++ )
                tangents.dQ_dG( i, j, m, k, l, n ) = le * le * K * delta( i, j ) * delta( k, l ) * delta( m, n ) +
                                                     lp * dX_dG( index3( i, j, m ), index3( k, l, n ) - 9 );
            }
          }
  }

  double StrainGradientGeneralizedVonMises::getDensity( const double* /*stateVars*/ ) const
  {
    if ( nMaterialProperties <= nMandatoryProperties )
      throw std::runtime_error( Marmot::Utilities::MakeString()
                                << __PRETTY_FUNCTION__ << ": No density given in the material properties" );

    return materialProperties[nMandatoryProperties];
  }

} // namespace Marmot::Materials
