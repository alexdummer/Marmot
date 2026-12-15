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
#include "Marmot/MarmotMaterialStrainGradientFiniteStrain.h"
#include "Marmot/VonMises.h"

namespace Marmot::Materials {

  /**
   * @class Marmot::Materials::StrainGradientFiniteStrainVonMises
   * @brief Von Mises plasticity at finite strains with isotropic hardening or softening in a strain gradient continuum
   * with one internal length: the finite strain counterpart of StrainGradientVonMises.
   *
   * @details The first gradient part is the classical model of multiplicative plasticity with a logarithmic (Hencky)
   * elastic law and the exponential map of the flow rule (Simo, 1992). With the multiplicative split
   * \f$\boldsymbol F = \boldsymbol F^\mathrm{e} \boldsymbol F^\mathrm{p}\f$, the elastic left Cauchy-Green tensor
   * \f$\boldsymbol b^\mathrm{e} = \boldsymbol F\, \boldsymbol C^{\mathrm{p}\,-1} \boldsymbol F^T\f$,
   * \f$\boldsymbol C^\mathrm{p} = \boldsymbol F^{\mathrm{p}\,T} \boldsymbol F^\mathrm{p}\f$, and the logarithmic
   * elastic strain \f$\boldsymbol\varepsilon^\mathrm{e} = \tfrac{1}{2} \ln \boldsymbol b^\mathrm{e}\f$, the free
   * energy density per unit undeformed volume is
   * \f[
   *   \psi = \tfrac{1}{2}\, \varepsilon^\mathrm{e}_{ij}\, C_{ijkl}\, \varepsilon^\mathrm{e}_{kl}
   *        + \tfrac{1}{2}\, l^2\, \mathcal{E}_{IJM}\, C_{IJKL}\, \mathcal{E}_{KLM},
   *   \qquad \mathcal{E}_{IJK} = E_{IJ,K},
   * \f]
   * with the isotropic elasticity tensor \f$\mathbb C\f$ of E and nu and the gradient of the Green-Lagrange strain
   * \f$\boldsymbol E\f$. The Kirchhoff stress is \f$\boldsymbol\tau = \mathbb C : \boldsymbol\varepsilon^\mathrm{e}\f$.
   * The yield function, the flow rule and the yield stress are those of the classical von Mises model, written in the
   * Kirchhoff stress,
   * \f[
   *   f = \| \operatorname{dev} \boldsymbol\tau \| - \sqrt{\tfrac{2}{3}}\, f_\mathrm{y}( \kappa ), \qquad
   *   -\tfrac{1}{2} \mathcal{L}_v \boldsymbol b^\mathrm{e} \cdot \boldsymbol b^{\mathrm{e}\,-1}
   *     = \dot\lambda\, \frac{\operatorname{dev}\boldsymbol\tau}{\| \operatorname{dev}\boldsymbol\tau \|}, \qquad
   *   \dot\kappa = \sqrt{\tfrac{2}{3}}\, \dot\lambda,
   * \f]
   * \f[
   *   f_\mathrm{y}( \kappa ) = \max\left( f_\mathrm{y}^0 + H_\mathrm{lin}\, \kappa
   *     + \Delta f_\mathrm{y}\, ( 1 - \mathrm{e}^{-\delta \kappa} ),\ 0 \right).
   * \f]
   * The flow is isochoric. Integrated with the exponential map, the update of the logarithmic elastic strain is the
   * radial return of the small strain model applied to the trial strain
   * \f$\boldsymbol\varepsilon^\mathrm{e,tr} = \tfrac{1}{2} \ln( \boldsymbol F\, \boldsymbol C^{\mathrm{p}\,-1}_n
   * \boldsymbol F^T )\f$: the stress update is the return mapping of Marmot::Materials::VonMisesModel, the very one of
   * StrainGradientVonMises, in the logarithmic strains of the current configuration. For small strains, the model
   * reduces to StrainGradientVonMises.
   *
   * The second gradient part is the one of StrainGradientHyperelasticity with the Lamé parameters of E and nu: an
   * elastic double stress of the gradient of the total Green-Lagrange strain, the finite strain counterpart of the one
   * of StrainGradientVonMises. The stress and the double stress of the interface are
   * \f[
   *   P_{iJ} = \tau_{ij}\, F^{-1}_{Jj} + \Xi_{JMK}\, G_{iMK}, \qquad Q_{iJK} = F_{iI}\, \Xi_{IJK}, \qquad
   *   \Xi_{IJK} = l^2\, C_{IJMN}\, \mathcal{E}_{MNK}.
   * \f]
   * Both parts are objective. The algorithmic tangent of the first gradient part follows from the one of the return
   * mapping, \f$\partial\boldsymbol\tau / \partial\boldsymbol\varepsilon^\mathrm{e,tr}\f$, and the derivative of the
   * logarithm of \f$\boldsymbol b^\mathrm{e,tr}\f$ by its spectral decomposition
   * (Marmot::Math::spectralDerivative()); the tangents of the second gradient part are those of
   * StrainGradientHyperelasticity.
   *
   * @par Material properties
   * The properties of StrainGradientVonMises:
   * - @b E - Young's modulus
   * - @b nu - Poisson's ratio
   * - @b yieldStress - initial yield stress \f$f_\mathrm{y}^0 > 0\f$
   * - @b HLin - linear hardening modulus \f$H_\mathrm{lin}\f$ (softening if negative)
   * - @b deltaYieldStress - change of the yield stress by the exponential term \f$\Delta f_\mathrm{y}\f$ (softening if
   *   negative)
   * - @b delta - rate \f$\delta \ge 0\f$ of the exponential term
   * - @b l - internal length \f$l \ge 0\f$
   * - @b rho - density (optional, only read by getDensity())
   *
   * As for StrainGradientVonMises, the softening is bounded by \f$\mathrm{d} f_\mathrm{y} / \mathrm{d}\kappa > -3 G\f$.
   *
   * @par State variables
   * - @b plastic @b strain (6) - the logarithmic plastic strain \f$\tfrac{1}{2} \ln \boldsymbol C^\mathrm{p}\f$ of the
   *   reference configuration, in Voigt notation (xx, yy, zz, xy, xz, yz) with engineering shear strains; zero in the
   *   initial state, and the plastic strain of StrainGradientVonMises for small strains
   * - @b kappa (1) - equivalent plastic strain \f$\kappa\f$
   *
   * The state variables are updated in place: a host restores the state of the beginning of the increment before it
   * evaluates the material again within the same increment.
   */
  class StrainGradientFiniteStrainVonMises : public Marmot::Materials::MaterialStrainGradientFiniteStrain {
  public:
    /**
     * @brief Construct a StrainGradientFiniteStrainVonMises material.
     * @param[in] materialProperties The material properties E, nu, yieldStress, HLin, deltaYieldStress, delta, l and,
     * optionally, the density.
     * @param[in] nMaterialProperties Length of @p materialProperties.
     * @param[in] materialLabel Material label.
     * @throws std::invalid_argument for too few material properties or inadmissible values.
     */
    StrainGradientFiniteStrainVonMises( const double* materialProperties, int nMaterialProperties, int materialLabel );

    /**
     * @brief Compute the stress, the double stress, the elastic energy density, the dissipation and the algorithmic
     * tangents, and update the plastic strain and the equivalent plastic strain.
     * @param[in,out] response Stress \f$\boldsymbol P\f$, double stress \f$\boldsymbol Q\f$, free energy density and,
     * as the dissipation, the plastic work of the increment. On input, the state variables are those of the beginning
     * of the increment, on output the updated ones; an elastic step leaves them untouched.
     * @param[out] tangents The four algorithmic tangents.
     * @param[in] deformation Deformation gradient \f$\boldsymbol F\f$ and its gradient \f$\boldsymbol G\f$.
     * @param[in] timeIncrement Time increment (the model is rate independent).
     * @throws Marmot::Utilities::StressUpdateFailed if \f$\det\boldsymbol F \le 0\f$ or if the return mapping does not
     * converge.
     */
    void computeStress( ConstitutiveResponse& response,
                        AlgorithmicModuli&    tangents,
                        const Deformation&    deformation,
                        const TimeIncrement&  timeIncrement ) const override;

    /**
     * @brief Get material density.
     * @param[in] stateVars State variables (unused).
     * @return Density value, the eighth material property.
     * @throws std::runtime_error if no density is given.
     */
    double getDensity( const double* stateVars ) const override;

  protected:
    /// The first gradient part: classical von Mises plasticity, on the first six material properties.
    const VonMisesModel vonMises;

    /// The elastic compliance \f$\mathbb C^{-1}\f$ in Voigt notation.
    const Marmot::Math::Matrix6d compliance;

    const double lambda;       ///< first Lamé parameter of the second gradient part
    const double mu;           ///< second Lamé parameter of the second gradient part
    const double lengthSquare; ///< squared internal length \f$l^2\f$
  };

} // namespace Marmot::Materials
