#include "Marmot/MarmotFiniteStrainPlasticity.h"
#include "Marmot/MarmotTensorExponential.h"
#include <Eigen/Dense>
#include <tuple>

namespace Marmot::ContinuumMechanics::Plasticity::FlowIntegration::FirstOrder {

  using namespace Fastor;
  using namespace Marmot::Math::Tensors::FastorTensors;
  using namespace Marmot::Math::Tensors::FastorIndices;

  std::pair< Tensor33d, Tensor3333d > explicitIntegration( const Tensor33d& dGp )
  {
    const auto&              I       = Spatial3D::I;
    const Tensor33d          dFp     = permute< Index< 1, 0 > >( I + dGp );
    const static Tensor3333d dFp_dGp = einsum< in, Im, to_iImn >( I, I ); // TODO: Simply Transposition operator..
    return { dFp, dFp_dGp };
  }

  std::pair< Tensor33d, Tensor3333d > exponentialMap( const Tensor33d& dGp )
  {
    const auto [dFpT,
                dFpT_dGp] = Marmot::Math::Tensors::TensorExponential::FirstOrder::computeTensorExponential( dGp,
                                                                                                            15,
                                                                                                            1e-14 );
    // clang-format off
            return { permute< Index< 1, 0 > >      ( dFpT     ),
                     permute< Index< 1, 0, 2, 3 > >( dFpT_dGp ) };
    // clang-format on
  }

} // namespace Marmot::ContinuumMechanics::Plasticity::FlowIntegration::FirstOrder

namespace Marmot::ContinuumMechanics::Algorithms {

  bool newtonWithBacktracking(
    const Math::Differentiation::Numerical::Complex::vector_to_vector_function_type& residual,
    Eigen::VectorXd&                                                                 X,
    Eigen::VectorXd&                                                                 R,
    Eigen::MatrixXd&                                                                 dR_dX,
    const std::function< bool( const Eigen::VectorXd& ) >&                           admissible,
    double                                                                           tolerance,
    int                                                                              maxIterations,
    int                                                                              maxHalvings )
  {
    namespace Complex = Math::Differentiation::Numerical::Complex;
    using Math::Tensors::TensorExponential::ExponentialMapFailed;

    try {
      std::tie( R, dR_dX ) = Complex::forwardDifference( residual, X );
    }
    catch ( const ExponentialMapFailed& ) {
      return false;
    }
    for ( int counter = 0; counter <= maxIterations; counter++ ) {
      if ( !R.allFinite() || !dR_dX.allFinite() )
        return false;
      if ( R.norm() < tolerance )
        return true;

      const Eigen::VectorXd dX   = -dR_dX.colPivHouseholderQr().solve( R );
      double                step = 1.0;
      for ( int halving = 0; halving <= maxHalvings; halving++, step *= 0.5 ) {
        const Eigen::VectorXd Xtrial = X + step * dX;
        if ( !admissible( Xtrial ) ) {
          if ( halving == maxHalvings )
            return false;
          continue;
        }
        try {
          const auto [Rtrial, Jtrial] = Complex::forwardDifference( residual, Xtrial );
          if ( Rtrial.allFinite() && ( Rtrial.norm() < R.norm() || halving == maxHalvings ) ) {
            X     = Xtrial;
            R     = Rtrial;
            dR_dX = Jtrial;
            break;
          }
        }
        catch ( const ExponentialMapFailed& ) {
          // the iterate is too far off for the exponential map: a shorter step
          if ( halving == maxHalvings )
            return false;
        }
      }
    }
    return false;
  }

} // namespace Marmot::ContinuumMechanics::Algorithms
