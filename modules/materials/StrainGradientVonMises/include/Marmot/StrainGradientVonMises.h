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
#include "Marmot/StrainGradientLinearElastic.h"
#include "Marmot/VonMises.h"
#include <array>

namespace Marmot::Materials {

  /**
   * @class Marmot::Materials::StrainGradientVonMises
   * @brief Geometrically linear von Mises plasticity with isotropic hardening or softening in a strain gradient
   * continuum with one internal length (a local second gradient model in the sense of Chambon, Caillerie and
   * Matsushima).
   *
   * @details The model combines two existing ones. Its first gradient part is the classical von Mises model
   * Marmot::Materials::VonMisesModel, its second gradient part the one of
   * Marmot::Materials::StrainGradientLinearElastic. With the infinitesimal strain
   * \f$\varepsilon_{ij} = \tfrac{1}{2}( H_{ij} + H_{ji} )\f$, \f$\boldsymbol H = \boldsymbol F - \boldsymbol I\f$,
   * its gradient \f$\varepsilon_{ij,k} = \tfrac{1}{2}( G_{ijk} + G_{jik} )\f$ and the plastic strain
   * \f$\boldsymbol\varepsilon^\mathrm{p}\f$, the free energy density is
   * \f[
   *   \psi = \tfrac{1}{2}\, ( \varepsilon_{ij} - \varepsilon^\mathrm{p}_{ij} )\, C_{ijkl}\,
   *          ( \varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl} )
   *        + \tfrac{1}{2}\, l^2\, \varepsilon_{ij,m}\, C_{ijkl}\, \varepsilon_{kl,m},
   * \f]
   * with the isotropic elasticity tensor \f$\mathbb C\f$. The stress and the double stress are
   * \f[
   *   P_{ij} = \sigma_{ij} = C_{ijkl}\, ( \varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl} ), \qquad
   *   Q_{ijk} = l^2\, C_{ijmn}\, \varepsilon_{mn,k} :
   * \f]
   * the double stress is elastic and depends on the gradient of the total strain, the plastic flow is local. The yield
   * function and the associated flow rule are those of the classical model,
   * \f[
   *   f = \| \boldsymbol s \| - \sqrt{\tfrac{2}{3}}\, f_\mathrm{y}( \kappa ), \qquad
   *   \dot{\boldsymbol\varepsilon}^\mathrm{p} = \dot\lambda\, \frac{\boldsymbol s}{\| \boldsymbol s \|}, \qquad
   *   \dot\kappa = \sqrt{\tfrac{2}{3}}\, \dot\lambda,
   * \f]
   * with the stress deviator \f$\boldsymbol s\f$, the equivalent plastic strain \f$\kappa\f$ and the yield stress
   * \f[
   *   f_\mathrm{y}( \kappa ) = \max\left( f_\mathrm{y}^0 + H_\mathrm{lin}\, \kappa
   *     + \Delta f_\mathrm{y}\, ( 1 - \mathrm{e}^{-\delta \kappa} ),\ 0 \right),
   * \f]
   * which softens for \f$H_\mathrm{lin} < 0\f$ (linearly, down to zero) and for \f$\Delta f_\mathrm{y} < 0\f$
   * (exponentially, down to the residual yield stress \f$f_\mathrm{y}^0 + \Delta f_\mathrm{y}\f$). The dissipation
   * \f$\boldsymbol\sigma : \dot{\boldsymbol\varepsilon}^\mathrm{p} = f_\mathrm{y}\, \dot\kappa \ge 0\f$ is the one of
   * the classical model.
   *
   * In a softening classical continuum, the strain localizes in a zone whose width is set by the discretization. Here,
   * the second gradient term penalizes strain gradients and sets the width: with the (negative) tangent modulus
   * \f$C_\mathrm{t}\f$ of a one-dimensional localization mode and the corresponding elastic modulus \f$C\f$, the
   * equilibrium equation \f$\sigma - l^2 C\, \varepsilon_{,ss} = \mathrm{const}\f$ has harmonic solutions with the
   * wave length \f$2 \pi l \sqrt{C / |C_\mathrm{t}|}\f$ in the softening zone. As the second gradient part remains
   * elastic, the zone widens as \f$|C_\mathrm{t}|\f$ decreases.
   *
   * The stress update is the return mapping of Marmot::Materials::VonMisesModel, applied to the elastic trial strain
   * \f$\boldsymbol\varepsilon - \boldsymbol\varepsilon^\mathrm{p}_n\f$: the model depends on the total deformation
   * and on the plastic state at the beginning of the increment only. For \f$l = 0\f$ the classical model is
   * recovered, and below the yield stress the model is Marmot::Materials::StrainGradientLinearElastic. In the
   * geometrically linear setting, the first Piola-Kirchhoff stress of the interface is the Cauchy stress and no
   * distinction is made between the configurations.
   *
   * @par Material properties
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
   * The softening is bounded by \f$\mathrm{d} f_\mathrm{y} / \mathrm{d}\kappa > -3 G\f$ with the shear modulus
   * \f$G\f$: beyond, the stress strain relation of a material point snaps back and the return mapping has no unique
   * solution.
   *
   * @par State variables
   * - @b plastic @b strain (6) - plastic strain \f$\boldsymbol\varepsilon^\mathrm{p}\f$ in Voigt notation (xx, yy,
   *   zz, xy, xz, yz) with engineering shear strains
   * - @b kappa (1) - equivalent plastic strain \f$\kappa\f$
   *
   * The state variables are updated in place: a host restores the state of the beginning of the increment before it
   * evaluates the material again within the same increment.
   */
  class StrainGradientVonMises : public Marmot::Materials::MaterialStrainGradientFiniteStrain {
  public:
    /**
     * @brief Construct a StrainGradientVonMises material.
     * @param[in] materialProperties The material properties E, nu, yieldStress, HLin, deltaYieldStress, delta, l and,
     * optionally, the density.
     * @param[in] nMaterialProperties Length of @p materialProperties.
     * @param[in] materialLabel Material label.
     * @throws std::invalid_argument for too few material properties or inadmissible values.
     */
    StrainGradientVonMises( const double* materialProperties, int nMaterialProperties, int materialLabel );

    /**
     * @brief Compute the stress, the double stress, the elastic energy density, the dissipation and the algorithmic
     * tangents, and update the plastic strain and the equivalent plastic strain.
     * @param[in,out] response Stress \f$\boldsymbol P\f$, double stress \f$\boldsymbol Q\f$, free energy density and,
     * as the dissipation, the plastic work of the increment. On input, the state variables are those of the beginning
     * of the increment, on output the updated ones; an elastic step leaves them untouched.
     * @param[out] tangents The algorithmic tangent @c dP_dF of the return mapping and the constant @c dQ_dG; the cross
     * terms @c dP_dG and @c dQ_dF are zero.
     * @param[in] deformation Deformation gradient \f$\boldsymbol F\f$ and its gradient \f$\boldsymbol G\f$.
     * @param[in] timeIncrement Time increment (the model is rate independent).
     * @throws Marmot::Utilities::StressUpdateFailed if the return mapping does not converge.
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
    /// Young's modulus, Poisson's ratio and the internal length: the material properties of the second gradient part.
    const std::array< double, 3 > gradientElasticityProperties;

    /// The first gradient part: classical von Mises plasticity, on the first six material properties.
    const VonMisesModel vonMises;

    /// The second gradient part: the double stress of linear strain gradient elasticity.
    const StrainGradientLinearElastic gradientElasticity;

    /// The elastic compliance \f$\mathbb C^{-1}\f$ in Voigt notation.
    const Marmot::Math::Matrix6d compliance;
  };

} // namespace Marmot::Materials
