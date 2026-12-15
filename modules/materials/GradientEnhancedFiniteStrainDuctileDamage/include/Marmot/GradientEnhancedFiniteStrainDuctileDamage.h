/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck,
 * 2020 - today
 *
 * festigkeitslehre@uibk.ac.at
 *
 * This file is part of the MAteRialMOdellingToolbox (marmot).
 *
 * This library is free software; you can redistribute it and/or
 * modify it under the terms of the GNU Lesser General Public
 * License as published by the Free Software Foundation; either
 * version 2.1 of the License, or (at your option) any later version.
 *
 * The full text of the license can be found in the file LICENSE.md at
 * the top level directory of marmot.
 * ---------------------------------------------------------------------
 */
#pragma once
#include "Marmot/MarmotDeformationMeasures.h"
#include "Marmot/MarmotEnergyDensityFunctions.h"
#include "Marmot/MarmotFastorTensorBasics.h"
#include "Marmot/MarmotFiniteStrainPlasticity.h"
#include "Marmot/MarmotMaterialGradientEnhancedFiniteStrain.h"
#include "Marmot/MarmotMath.h"
#include "Marmot/MarmotTypedefs.h"
#include <cmath>

namespace Marmot::Materials {

  /**
   * @class GradientEnhancedFiniteStrainDuctileDamage
   * @brief Finite-strain J2 plasticity with a triaxiality-dependent, implicit-gradient (nonlocal) ductile damage.
   *
   * The plasticity is that of FiniteStrainJ2Plasticity: multiplicative split @f$ \boldsymbol{F} =
   * \boldsymbol{F}^e\boldsymbol{F}^p @f$ with the plastic deformation gradient as state, elasticity of the
   * compressible Neo-Hooke model of Pence & Gou (PenceGouPotentialB) in @f$ \boldsymbol{C}^e @f$, the von Mises yield
   * function on the Mandel stress @f$ \boldsymbol{M} = \boldsymbol{C}^e\boldsymbol{S} @f$ with isotropic Voce and
   * linear hardening, and the associated flow integrated with the exponential map,
   * @f[
   *   f = \sigma_\mathrm{eq}(\boldsymbol{M}) - \sigma_y(\alpha), \qquad
   *   \sigma_y = f_y + (f_{y,\infty} - f_y)(1 - e^{-\delta\alpha}) + H\alpha, \qquad
   *   \boldsymbol{F}^{e,\mathrm{trial}} = \boldsymbol{F}^e \exp( \Delta\lambda\,\boldsymbol{N} ), \qquad
   *   \boldsymbol{N} = \frac{3}{2}\frac{\operatorname{dev}\boldsymbol{M}}{\sigma_\mathrm{eq}},
   * @f]
   * so that @f$ \Delta\alpha = \Delta\lambda @f$ is the increment of the equivalent plastic (logarithmic) strain.
   *
   * **Damage.** The local damage variable accumulates the plastic strain weighted by the stress triaxiality
   * @f$ \eta = p/\sigma_\mathrm{eq} @f$ of the end of the increment, after the void growth law of Rice & Tracey,
   * normalized to uniaxial tension,
   * @f[
   *   \Delta\alpha_D = w(\eta)\,\Delta\lambda, \qquad w(\eta) = e^{c\,(\eta - 1/3)} .
   * @f]
   * It is the source @f$ L @f$ of the nonlocal balance @f$ \bar{N} - l^2\nabla^2\bar{N} = L @f$; the damage follows
   * from the (over-)nonlocal weighting of the local and the nonlocal measure, with a history maximum that makes it
   * irreversible, and sets in at @f$ \kappa_0 @f$,
   * @f[
   *   \kappa = \max_t( m\bar{N} + (1-m)\alpha_D ), \qquad
   *   \omega = \min( 1 - e^{-\langle\kappa - \kappa_0\rangle/\varepsilon_f}, \omega_\max ), \qquad
   *   \boldsymbol{\tau} = (1-\omega)\,\boldsymbol{\tau}_\mathrm{eff} .
   * @f]
   *
   * The return mapping solves the flow rule, the hardening law and the consistency condition for
   * @f$ \{\boldsymbol{F}^e, \alpha, \Delta\lambda\} @f$ with Newton's method; its Jacobian is computed by the complex
   * step, and the algorithmic tangent follows from the same Jacobian by the implicit function theorem. The local damage
   * variable is updated afterwards, with @f$ \partial L/\partial\boldsymbol{F} @f$ from @f$ \partial\Delta\lambda/
   * \partial\boldsymbol{F} @f$, @f$ \partial\boldsymbol{F}^e/\partial\boldsymbol{F} @f$ and the complex-step derivative
   * of @f$ w @f$: it does not enter the plasticity, and the exponential weight would spoil the round-off of the Newton
   * residual at a high triaxiality.
   *
   * Material properties:
   * | idx | symbol                  | meaning                                                       |
   * |-----|-------------------------|---------------------------------------------------------------|
   * | 0   | @f$ K @f$               | bulk modulus                                                  |
   * | 1   | @f$ G @f$               | shear modulus                                                 |
   * | 2   | @f$ f_y @f$             | initial yield stress                                          |
   * | 3   | @f$ f_{y,\infty} @f$    | saturated yield stress of the Voce hardening                  |
   * | 4   | @f$ \delta @f$          | saturation rate of the Voce hardening                         |
   * | 5   | @f$ H @f$               | linear hardening modulus                                      |
   * | 6   | @f$ c @f$               | triaxiality sensitivity of the damage (Rice & Tracey: 1.5)    |
   * | 7   | @f$ \kappa_0 @f$        | damage threshold                                              |
   * | 8   | @f$ \varepsilon_f @f$   | softening modulus of the damage                               |
   * | 9   | @f$ \omega_\max @f$     | maximum damage                                                |
   * | 10  | @f$ l @f$               | nonlocal radius, @f$ c = l^2 @f$ of the nonlocal balance      |
   * | 11  | @f$ m @f$               | weighting of the nonlocal measure in the damage               |
   * | 12  | @f$ \rho @f$            | density in the reference configuration (optional)             |
   *
   * Constraints: @f$ K, G, f_y, \varepsilon_f, l > 0 @f$, @f$ f_{y,\infty} \geq f_y @f$,
   * @f$ \delta, H, c, \kappa_0 \geq 0 @f$, @f$ 0 \leq \omega_\max < 1 @f$ and @f$ m \geq 0 @f$ (@f$ m > 1 @f$:
   * over-nonlocal). The softening is the damage's: the hardening must not decrease.
   *
   * State variables: @c Fp (9), @c alphaP (equivalent plastic strain), @c alphaD (local damage variable),
   * @c kappa (damage history), @c omega (damage).
   *
   * The dissipation is cumulative: the incoming ConstitutiveResponse::dissipation is incremented by
   * @f$ (1-\omega)\,\sigma_y\,\Delta\lambda + \psi_\mathrm{eff}\,\Delta\omega @f$.
   */
  class GradientEnhancedFiniteStrainDuctileDamage
    : public Marmot::Materials::MaterialGradientEnhancedFiniteStrain< 1 > {

  public:
    template < typename T >
    using Tensor33t    = Marmot::Math::Tensors::FastorTensors::Tensor33t< T >;
    using Tensor33d    = Marmot::Math::Tensors::FastorTensors::Tensor33d;
    using TensorMap33d = Marmot::Math::Tensors::FastorTensors::TensorMap33d;

    /**
     * @brief Construct the material and validate its properties.
     * @param[in] materialProperties Array of the material properties, see the table above.
     * @param[in] nMaterialProperties Length of @p materialProperties (at least 12; 13 with the density).
     * @param[in] materialNumber Material label.
     * @throws std::invalid_argument for a too short property array or a property out of range.
     */
    GradientEnhancedFiniteStrainDuctileDamage( const double* materialProperties,
                                               int           nMaterialProperties,
                                               int           materialNumber );

    using Marmot::Materials::MaterialGradientEnhancedFiniteStrain< 1 >::computeStress;

    /**
     * @brief Compute the Kirchhoff stress, the local driving force and the algorithmic tangents.
     * @details Performs the elastic trial; if it is not admissible, the return mapping, then the damage update.
     * @param[in,out] response Kirchhoff stress, local driving force @f$ L @f$, nonlocal radius, energy density,
     * cumulative dissipation and the state variables, updated in place.
     * @param[out] tangents @f$ \partial\boldsymbol{\tau}/\partial\boldsymbol{F} @f$,
     * @f$ \partial\boldsymbol{\tau}/\partial\bar{N} @f$, @f$ \partial L/\partial\boldsymbol{F} @f$ and
     * @f$ \partial L/\partial\bar{N} @f$.
     * @param[in] deformation Deformation gradient and nonlocal field at the end of the increment.
     * @param[in] timeIncrement Time and time increment (not used, the model is rate independent).
     * @throws Marmot::Utilities::StressUpdateFailed if the elastic volume ratio is not positive or the return mapping
     * does not converge.
     */
    void computeStress( ConstitutiveResponse< 3 >& response,
                        AlgorithmicModuli< 3 >&    tangents,
                        const Deformation< 3 >&    deformation,
                        const TimeIncrement&       timeIncrement ) const override;

    /**
     * @brief The density in the reference configuration.
     * @param[in] stateVars State variables (not used).
     * @return The density, property 12.
     * @throws std::runtime_error if the density is not given.
     */
    double getDensity( const double* stateVars ) const override;

    /**
     * @brief Initialize the state variables: zero, except for @f$ \boldsymbol{F}^p = \boldsymbol{I} @f$ (the base
     * default zero-fill would be singular).
     * @param[out] stateVars State variables.
     * @param[in] nStateVars Number of state variables.
     */
    void initializeYourself( double* stateVars, int nStateVars ) override;

    /**
     * @brief Mandel stress of the elastic deformation gradient.
     * @tparam T Scalar type (real, or complex for the complex-step Jacobians).
     * @param[in] Fe Elastic deformation gradient.
     * @return @f$ \boldsymbol{M} = \boldsymbol{C}^e\boldsymbol{S} @f$, @f$ \boldsymbol{S} = 2\,\partial\psi/\partial
     * \boldsymbol{C}^e @f$.
     */
    template < typename T >
    Tensor33t< T > mandelStress( const Tensor33t< T >& Fe ) const
    {
      const Tensor33t< T > Ce     = ContinuumMechanics::Kinematics::DeformationMeasures::rightCauchyGreen( Fe );
      const auto [psi_, dPsi_dCe] = ContinuumMechanics::Elasticity::EnergyDensityFunctions::FirstOrder::
        PenceGouPotentialB( Ce, K, G );
      return Tensor33t< T >( Ce % Marmot::Math::Tensors::multiplyFastorTensorWithScalar( dPsi_dCe, T( 2.0 ) ) );
    }

    /**
     * @brief The von Mises equivalent stress.
     * @tparam T Scalar type.
     * @param[in] M Mandel stress.
     * @return @f$ \sigma_\mathrm{eq} = \sqrt{\frac32\operatorname{dev}\boldsymbol{M}:\operatorname{dev}\boldsymbol{M}}
     * @f$.
     */
    template < typename T >
    static T equivalentStress( const Tensor33t< T >& M )
    {
      const Tensor33t< T > dev = Marmot::Math::Tensors::deviatoric( M );
      return sqrt( 1.5 * Fastor::inner( dev, dev ) );
    }

    /**
     * @brief The yield stress of the isotropic hardening.
     * @tparam T Scalar type.
     * @param[in] alphaP Equivalent plastic strain.
     * @return @f$ \sigma_y = f_y + (f_{y,\infty} - f_y)(1 - e^{-\delta\alpha}) + H\alpha @f$.
     */
    template < typename T >
    T yieldStress( const T alphaP ) const
    {
      return fy + ( fyInf - fy ) * ( 1. - exp( -delta * alphaP ) ) + H * alphaP;
    }

    /**
     * @brief The triaxiality weighting of the damage driver.
     * @tparam T Scalar type.
     * @param[in] M Mandel stress, with a deviator (the stress is on the yield surface when it is called).
     * @return @f$ w = e^{c\,(\eta - 1/3)} @f$ with @f$ \eta = p/\sigma_\mathrm{eq} @f$.
     */
    template < typename T >
    T triaxialityWeight( const Tensor33t< T >& M ) const
    {
      const T p = ( M( 0, 0 ) + M( 1, 1 ) + M( 2, 2 ) ) / 3.;
      return exp( triaxialitySensitivity * ( p / equivalentStress( M ) - 1. / 3. ) );
    }

    /**
     * @brief Residual of the return mapping.
     * @details The flow rule @f$ \boldsymbol{F}^e\exp(\Delta\lambda\boldsymbol{N}) - \boldsymbol{F}^{e,\mathrm{trial}}
     * @f$ (with the exponential map by scaling and squaring, which also represents the large plastic increments of
     * intermediate Newton iterates), the hardening law and the yield function scaled by @f$ f_y @f$.
     * @tparam T Scalar type.
     * @param[in] X Unknowns @f$ \{\boldsymbol{F}^e \text{ (9, row major)}, \alpha, \Delta\lambda\} @f$.
     * @param[in] FeTrial Trial elastic deformation gradient.
     * @param[in] alphaPOld Equivalent plastic strain at the beginning of the increment.
     * @return The residual (11).
     */
    template < typename T >
    Marmot::Math::VectorXt< T > returnMappingResidual( const Marmot::Math::VectorXt< T >& X,
                                                       const Tensor33d&                   FeTrial,
                                                       const double                       alphaPOld ) const
    {
      using namespace Marmot::Math::Tensors::FastorIndices;
      const Tensor33t< T > Fe( X.segment( 0, 9 ).eval().data() );
      const T              alphaP  = X( 9 );
      const T              dLambda = X( 10 );

      const Tensor33t< T > M       = mandelStress( Fe );
      const T              sigmaEq = equivalentStress( M );
      const Tensor33t< T >
        dGp = Marmot::Math::Tensors::multiplyFastorTensorWithScalar( Marmot::Math::Tensors::deviatoric( M ),
                                                                     T( 1.5 ) * dLambda / sigmaEq );
      const Tensor33t< T > dFp = ContinuumMechanics::Plasticity::FlowIntegration::exponentialMapScalingAndSquaring(
        dGp );
      const Tensor33t< T > Fe_dFp = Fastor::einsum< iJ, JK >( Fe, dFp );

      Marmot::Math::VectorXt< T > R( 11 );
      for ( int i = 0; i < 9; i++ )
        R( i ) = Fe_dFp.data()[i] - T( FeTrial.data()[i] );
      R( 9 )  = alphaP - alphaPOld - dLambda;
      R( 10 ) = ( sigmaEq - yieldStress( alphaP ) ) / fy;
      return R;
    }

  protected:
    const double& K;                      ///< bulk modulus
    const double& G;                      ///< shear modulus
    const double& fy;                     ///< initial yield stress
    const double& fyInf;                  ///< saturated yield stress of the Voce hardening
    const double& delta;                  ///< saturation rate of the Voce hardening
    const double& H;                      ///< linear hardening modulus
    const double& triaxialitySensitivity; ///< triaxiality sensitivity @f$ c @f$ of the damage
    const double& damageThreshold;        ///< damage threshold @f$ \kappa_0 @f$
    const double& softeningModulus;       ///< softening modulus @f$ \varepsilon_f @f$ of the damage
    const double& maxDamage;              ///< maximum damage
    const double& nonLocalRadius;         ///< nonlocal radius @f$ l @f$
    const double& weightingParameter;     ///< weighting @f$ m @f$ of the nonlocal measure in the damage

    /**
     * @struct ReturnMapping
     * @brief The converged return mapping: the new elastic state, and the sensitivities needed for the tangents.
     */
    struct ReturnMapping {
      Tensor33d                                         Fe;          ///< elastic deformation gradient
      Tensor33d                                         FpNew;       ///< plastic deformation gradient
      double                                            alphaP;      ///< equivalent plastic strain
      double                                            alphaD;      ///< local damage variable
      double                                            plasticWork; ///< M : dEp
      Marmot::Math::Tensors::FastorTensors::Tensor3333d dFe_dF;      ///< d Fe / d F
      Tensor33d                                         dAlphaD_dF;  ///< d alphaD / d F
    };

    /**
     * @brief The elastic trial and, if it is not admissible, the return mapping.
     * @param[in] F Deformation gradient at the end of the increment.
     * @param[in] FpOld Plastic deformation gradient at the beginning of the increment, a view of the state.
     * @param[in] alphaPOld Equivalent plastic strain at the beginning of the increment.
     * @param[in] alphaDOld Local damage variable at the beginning of the increment.
     * @return The converged return mapping.
     * @throws Marmot::Utilities::StressUpdateFailed if the elastic volume ratio is not positive or the return mapping
     * does not converge.
     */
    ReturnMapping returnMapping( const Tensor33d&    F,
                                 const TensorMap33d& FpOld,
                                 double              alphaPOld,
                                 double              alphaDOld ) const;
  };

} // namespace Marmot::Materials
