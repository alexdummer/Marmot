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
#include <utility>

namespace Marmot::Materials {

  /**
   * @class Marmot::Materials::StrainGradientVonMisesDamage
   * @brief Geometrically linear, ideal von Mises plasticity in the effective stress combined with isotropic damage
   * that is driven by the equivalent plastic strain, in a strain gradient continuum with one internal length.
   *
   * @details With the infinitesimal strain \f$\varepsilon_{ij} = \tfrac{1}{2}( H_{ij} + H_{ji} )\f$,
   * \f$\boldsymbol H = \boldsymbol F - \boldsymbol I\f$, its gradient
   * \f$\varepsilon_{ij,k} = \tfrac{1}{2}( G_{ijk} + G_{jik} )\f$, the plastic strain
   * \f$\boldsymbol\varepsilon^\mathrm{p}\f$ and the damage \f$\omega\f$, the free energy density is
   * \f[
   *   \psi = ( 1 - \omega )\, \bar\psi_\mathrm{e} + g( \omega )\, \bar\psi_\mathrm{g}, \qquad
   *   \bar\psi_\mathrm{e} = \tfrac{1}{2}\, ( \varepsilon_{ij} - \varepsilon^\mathrm{p}_{ij} )\, C_{ijkl}\,
   *          ( \varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl} ), \qquad
   *   \bar\psi_\mathrm{g} = \tfrac{1}{2}\, l^2\, \varepsilon_{ij,m}\, C_{ijkl}\, \varepsilon_{kl,m},
   * \f]
   * with the isotropic elasticity tensor \f$\mathbb C\f$. The stress and the double stress are
   * \f[
   *   P_{ij} = \sigma_{ij} = ( 1 - \omega )\, \bar\sigma_{ij}, \qquad
   *   \bar\sigma_{ij} = C_{ijkl}\, ( \varepsilon_{kl} - \varepsilon^\mathrm{p}_{kl} ), \qquad
   *   Q_{ijk} = g( \omega )\, l^2\, C_{ijmn}\, \varepsilon_{mn,k} .
   * \f]
   * The interaction function \f$g\f$ couples the damage to the second gradient part. It decreases from
   * \f$g( 0 ) = 1\f$ to \f$g( 1 ) = 1 - \beta\f$, with the coupling \f$0 \le \beta \le 1\f$: for \f$\eta = 0\f$
   * linearly,
   * \f[
   *   g( \omega ) = 1 - \beta\, \omega,
   * \f]
   * and for \f$\eta > 0\f$ exponentially, by the decreasing interactions of Poh & Sun (2017),
   * Marmot::ContinuumMechanics::Degradation::GradientDamage::DecreasingInteractions::poh, with the residual
   * interactions \f$R = 1 - \beta\f$,
   * \f[
   *   g( \omega ) = \frac{ ( 1 - R )\, \mathrm{e}^{-\eta\, \omega} + R - \mathrm{e}^{-\eta} }{ 1 - \mathrm{e}^{-\eta}
   * }, \f] which tends to the linear function for \f$\eta \to 0\f$ and lets the interactions drop already at moderate
   * damage for large \f$\eta\f$. For \f$\beta = 0\f$ the double stress is the elastic one of
   * Marmot::Materials::StrainGradientLinearElastic, as in Marmot::Materials::StrainGradientVonMises, for
   * \f$\beta = 1\f$ it vanishes with complete damage. The default is \f$\beta = 0\f$: the regularization by the
   * internal length is then kept up to complete damage.
   *
   * The plastic flow is the one of the classical von Mises model Marmot::Materials::VonMisesModel without hardening,
   * in terms of the effective stress \f$\bar{\boldsymbol\sigma}\f$,
   * \f[
   *   f = \| \bar{\boldsymbol s} \| - \sqrt{\tfrac{2}{3}}\, f_\mathrm{y}, \qquad
   *   \dot{\boldsymbol\varepsilon}^\mathrm{p} = \dot\lambda\, \frac{\bar{\boldsymbol s}}{\| \bar{\boldsymbol s} \|},
   *   \qquad \dot\kappa = \sqrt{\tfrac{2}{3}}\, \dot\lambda,
   * \f]
   * with the deviator \f$\bar{\boldsymbol s}\f$ of the effective stress and the equivalent plastic strain
   * \f$\kappa\f$. The softening results from the damage only, which grows with the equivalent plastic strain,
   * \f[
   *   \omega = 1 - \exp\left( -\frac{\kappa}{\varepsilon_\mathrm{f}} \right) :
   * \f]
   * the von Mises stress is \f$( 1 - \omega )\, f_\mathrm{y} = f_\mathrm{y}\, \mathrm{e}^{-\kappa /
   * \varepsilon_\mathrm{f}}\f$ in plastic loading, with the initial slope
   * \f$-f_\mathrm{y} / \varepsilon_\mathrm{f}\f$ with respect to \f$\kappa\f$, and the material unloads with the
   * damaged stiffness \f$( 1 - \omega )\, \mathbb C\f$. The dissipation is
   * \f[
   *   \boldsymbol\sigma : \dot{\boldsymbol\varepsilon}^\mathrm{p} + Y\, \dot\omega
   *   = ( 1 - \omega )\, f_\mathrm{y}\, \dot\kappa + Y\, \dot\omega \ge 0, \qquad
   *   Y = -\frac{\partial\psi}{\partial\omega} = \bar\psi_\mathrm{e} - g'( \omega )\, \bar\psi_\mathrm{g} .
   * \f]
   *
   * In a softening classical continuum, the strain localizes in a zone whose width is set by the discretization. Here,
   * the second gradient term sets the width. For \f$\beta = 0\f$ the localization zone widens in the course of the
   * loading, and the load is lost only once the zone covers the whole body: the undamaged double stress keeps
   * transferring it. For \f$\beta = 1\f$ the zone keeps its width, and the damage reaches \f$\omega = 1\f$ in the
   * middle of the zone, where the strain becomes singular: the material fails.
   *
   * The stress update is the return mapping of Marmot::Materials::VonMisesModel, applied to the elastic trial strain
   * \f$\boldsymbol\varepsilon - \boldsymbol\varepsilon^\mathrm{p}_n\f$: the model depends on the total deformation
   * and on the state at the beginning of the increment only. As the effective stress does not soften, the return
   * mapping has a unique solution for any softening strain \f$\varepsilon_\mathrm{f} > 0\f$. Below the yield stress
   * the model is Marmot::Materials::StrainGradientLinearElastic. In the geometrically linear setting, the first
   * Piola-Kirchhoff stress of the interface is the Cauchy stress and no distinction is made between the
   * configurations.
   *
   * @par Material properties
   * - @b E - Young's modulus
   * - @b nu - Poisson's ratio
   * - @b yieldStress - yield stress \f$f_\mathrm{y} > 0\f$ (of the effective stress)
   * - @b epsilonF - softening strain \f$\varepsilon_\mathrm{f} > 0\f$ of the damage law
   * - @b l - internal length \f$l \ge 0\f$
   * - @b beta - coupling \f$0 \le \beta \le 1\f$ of the damage to the double stress, the share of the double stress
   *   lost at complete damage (optional, default 0)
   * - @b eta - rate \f$\eta \ge 0\f$ of the decrease of the interactions (optional, default 0: linear; requires
   *   @b beta)
   * - @b rho - density (optional, only read by getDensity(); requires @b eta)
   *
   * @par State variables
   * - @b plastic @b strain (6) - plastic strain \f$\boldsymbol\varepsilon^\mathrm{p}\f$ in Voigt notation (xx, yy,
   *   zz, xy, xz, yz) with engineering shear strains
   * - @b kappa (1) - equivalent plastic strain \f$\kappa\f$
   * - @b omega (1) - damage \f$\omega\f$
   * - @b dissipated @b energy (1) - the dissipated energy per unit volume, plastic work and energy released by the
   *   damage
   *
   * The state variables are updated in place: a host restores the state of the beginning of the increment before it
   * evaluates the material again within the same increment.
   */
  class StrainGradientVonMisesDamage : public Marmot::Materials::MaterialStrainGradientFiniteStrain {
  public:
    /**
     * @brief Construct a StrainGradientVonMisesDamage material.
     * @param[in] materialProperties The material properties E, nu, yieldStress, epsilonF, l and, optionally, beta
     * (default 0), eta (default 0) and the density.
     * @param[in] nMaterialProperties Length of @p materialProperties.
     * @param[in] materialLabel Material label.
     * @throws std::invalid_argument for too few material properties or inadmissible values.
     */
    StrainGradientVonMisesDamage( const double* materialProperties, int nMaterialProperties, int materialLabel );

    /**
     * @brief Compute the stress, the double stress, the free energy density, the dissipation and the algorithmic
     * tangents, and update the state variables.
     * @param[in,out] response Stress \f$\boldsymbol P\f$, double stress \f$\boldsymbol Q\f$, free energy density
     * \f$\psi\f$ and the dissipation of the increment: the plastic work
     * \f$f_\mathrm{y}\, \varepsilon_\mathrm{f}\, \Delta\omega\f$ (exact for the exponential damage law) and the
     * energy released by the damage \f$Y \Delta\omega\f$ with \f$Y\f$ at the end of the increment. On input, the state
     * variables are those of the beginning of the increment, on output the updated ones; an elastic step leaves them
     * untouched.
     * @param[out] tangents The algorithmic tangents. In a plastic step, @c dP_dF is not symmetric and, for
     * \f$\beta > 0\f$, the double stress depends on the strain by the damage (@c dQ_dF), whereas @c dP_dG is zero.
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
    /**
     * @brief The interaction function and its derivative.
     * @param[in] omega Damage \f$\omega\f$.
     * @return \f$g( \omega )\f$ and \f$g'( \omega )\f$; the derivative is exact for \f$\omega > 0\f$.
     */
    std::pair< double, double > interactions( double omega ) const;

    /// The material properties of ideal plasticity for Marmot::Materials::VonMisesModel: E, nu, yieldStress and no
    /// hardening.
    const std::array< double, 6 > idealPlasticityProperties;

    /// Young's modulus, Poisson's ratio and the internal length: the material properties of the second gradient part.
    const std::array< double, 3 > gradientElasticityProperties;

    /// The plasticity model of the effective stress.
    const VonMisesModel vonMises;

    /// The undamaged second gradient part: the double stress of linear strain gradient elasticity.
    const StrainGradientLinearElastic gradientElasticity;

    /// The elastic compliance \f$\mathbb C^{-1}\f$ in Voigt notation.
    const Marmot::Math::Matrix6d compliance;

    const double yieldStress; ///< Yield stress \f$f_\mathrm{y}\f$.
    const double epsilonF;    ///< Softening strain \f$\varepsilon_\mathrm{f}\f$.
    const double beta;        ///< Coupling \f$\beta\f$ of the damage to the double stress.
    const double eta;         ///< Rate \f$\eta\f$ of the decrease of the interactions.
  };

} // namespace Marmot::Materials
