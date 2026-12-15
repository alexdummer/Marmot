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
#include <Eigen/Core>

namespace Marmot::Materials {

  /**
   * @class Marmot::Materials::StrainGradientGeneralizedVonMises
   * @brief Geometrically linear strain gradient plasticity in which the strain gradient yields together with the
   * strain: von Mises plasticity in the generalized strain space \f$(\boldsymbol\varepsilon, l_\mathrm{p}
   * \nabla\boldsymbol\varepsilon)\f$ (Nazarenko, Chirkov & Altenbach 2026, Int. J. Plast. 206, 104810; in the spirit
   * of Fleck & Hutchinson 1997).
   *
   * @details With the infinitesimal strain \f$\varepsilon_{ij} = \tfrac{1}{2}( H_{ij} + H_{ji} )\f$,
   * \f$\boldsymbol H = \boldsymbol F - \boldsymbol I\f$, and its gradient \f$\eta_{ijk} = \varepsilon_{ij,k} =
   * \tfrac{1}{2}( G_{ijk} + G_{jik} )\f$, the deviatoric parts \f$e_{ij}\f$ and \f$\eta^\mathrm{D}_{ijk} = \eta_{ijk}
   * - \tfrac13\delta_{ij}\eta_{mmk}\f$ split additively into elastic and plastic parts; the volumetric parts are
   * elastic. The free energy is that of Marmot::Materials::StrainGradientLinearElastic in the elastic parts, with the
   * elastic length \f$l_\mathrm{e}\f$,
   * \f[
   *   \psi = \tfrac{K}{2}\varepsilon_{mm}^2 + G\,(e_{ij} - e^\mathrm{p}_{ij})(e_{ij} - e^\mathrm{p}_{ij})
   *        + l_\mathrm{e}^2\left( \tfrac{K}{2}\eta_{mmk}\eta_{nnk}
   *        + G\,(\eta^\mathrm{D}_{ijk} - \eta^\mathrm{p}_{ijk})(\eta^\mathrm{D}_{ijk} - \eta^\mathrm{p}_{ijk}) \right),
   * \f]
   * so that \f$\sigma_{ij} = K\varepsilon_{mm}\delta_{ij} + s_{ij}\f$, \f$s_{ij} = 2G(e_{ij} - e^\mathrm{p}_{ij})\f$,
   * \f$\mu_{ijk} = l_\mathrm{e}^2 K \eta_{mmk}\delta_{ij} + m_{ijk}\f$, \f$m_{ijk} = 2Gl_\mathrm{e}^2
   * (\eta^\mathrm{D}_{ijk} - \eta^\mathrm{p}_{ijk})\f$. The deviatoric stress and double stress yield together, with
   * the effective stress of the dissipative length \f$l_\mathrm{p}\f$,
   * \f[
   *   f = S - f_\mathrm{y}(q), \qquad S = \sqrt{\tfrac32\left( s_{ij}s_{ij} + \frac{m_{ijk}m_{ijk}}{l_\mathrm{p}^2}
   *   \right)}, \qquad f_\mathrm{y} = f_\mathrm{y}^0 + H q,
   * \f]
   * and the associated flow
   * \f[
   *   \Delta e^\mathrm{p}_{ij} = \frac32\,\Delta q\,\frac{s_{ij}}{S}, \qquad
   *   \Delta\eta^\mathrm{p}_{ijk} = \frac{3}{2 l_\mathrm{p}^2}\,\Delta q\,\frac{m_{ijk}}{S},
   * \f]
   * with the generalized equivalent plastic strain (Odqvist parameter) \f$\Delta q = \sqrt{\tfrac23( \Delta
   * e^\mathrm{p}_{ij}\Delta e^\mathrm{p}_{ij} + l_\mathrm{p}^2 \Delta\eta^\mathrm{p}_{ijk}\Delta\eta^\mathrm{p}_{ijk}
   * )}\f$. The plastic strain gradient \f$\eta^\mathrm{p}\f$ is an internal variable of the material point, not the
   * gradient of the plastic strain field: the model is a local second gradient model and needs no higher-order
   * boundary conditions on the plastic strain.
   *
   * In the generalized deviatoric strain \f$\boldsymbol y = (\boldsymbol e, l_\mathrm{p}\boldsymbol\eta^\mathrm{D})\f$
   * and stress \f$\boldsymbol x = (\boldsymbol s, \boldsymbol m/l_\mathrm{p})\f$ this is von Mises plasticity with the
   * elasticity \f$\boldsymbol x = 2G\,\mathrm{diag}(1, r^2)(\boldsymbol y - \boldsymbol y^\mathrm{p})\f$,
   * \f$r = l_\mathrm{e}/l_\mathrm{p}\f$. The implicit (backward Euler) update scales the two parts of the trial stress,
   * \f$\boldsymbol s = \boldsymbol s^\mathrm{tr}/(1 + 3G\Delta q/S)\f$, \f$\boldsymbol m = \boldsymbol m^\mathrm{tr}/(1
   * + 3Gr^2\Delta q/S)\f$; for \f$r = 1\f$ it is the radial return \f$S = S^\mathrm{tr} - 3G\Delta q\f$, otherwise a
   * scalar equation for \f$\Delta q\f$ is solved. The tangents are the consistent ones of the update. For
   * \f$l_\mathrm{e} = 0\f$ the model is classical von Mises plasticity; for \f$l_\mathrm{p} \to \infty\f$ the double
   * stress is elastic, as in Marmot::Materials::StrainGradientVonMises.
   *
   * The paper integrates the flow rule with a secant (deformation theory like) update, exact for proportional
   * loading; the backward Euler update here is consistent for every loading path.
   *
   * @par Material properties
   * - @b E - Young's modulus
   * - @b nu - Poisson's ratio
   * - @b yieldStress - initial yield stress \f$f_\mathrm{y}^0 > 0\f$
   * - @b H - linear hardening modulus \f$H \ge 0\f$
   * - @b le - elastic (energetic) length \f$l_\mathrm{e} \ge 0\f$
   * - @b lp - dissipative length \f$l_\mathrm{p} > 0\f$
   * - @b rho - density (optional, only read by getDensity())
   *
   * @par State variables
   * - @b plastic @b strain (9) - deviatoric plastic strain \f$e^\mathrm{p}_{ij}\f$, row major
   * - @b plastic @b strain @b gradient (27) - \f$\eta^\mathrm{p}_{ijk}\f$, index \f$9i + 3j + k\f$
   * - @b q (1) - generalized equivalent plastic strain
   *
   * The state variables are updated in place: a host restores the state of the beginning of the increment before it
   * evaluates the material again within the same increment.
   */
  class StrainGradientGeneralizedVonMises : public Marmot::Materials::MaterialStrainGradientFiniteStrain {
  public:
    /**
     * @brief Construct a StrainGradientGeneralizedVonMises material.
     * @param[in] materialProperties The material properties E, nu, yieldStress, H, le, lp and, optionally, the
     * density.
     * @param[in] nMaterialProperties Length of @p materialProperties.
     * @param[in] materialLabel Material label.
     * @throws std::invalid_argument for too few material properties or inadmissible values.
     */
    StrainGradientGeneralizedVonMises( const double* materialProperties, int nMaterialProperties, int materialLabel );

    /**
     * @brief Compute the stress, the double stress, the elastic energy density, the dissipation and the algorithmic
     * tangents, and update the plastic state.
     * @param[in,out] response Stress \f$\boldsymbol P\f$, double stress \f$\boldsymbol Q\f$, free energy density and,
     * as the dissipation, the plastic work \f$S\,\Delta q\f$ of the increment. On input, the state variables are those
     * of the beginning of the increment, on output the updated ones; an elastic step leaves them untouched.
     * @param[out] tangents The consistent tangents of the update; in the plastic range all four blocks are coupled.
     * @param[in] deformation Deformation gradient \f$\boldsymbol F\f$ and its gradient \f$\boldsymbol G\f$.
     * @param[in] timeIncrement Time increment (the model is rate independent).
     * @throws Marmot::Utilities::StressUpdateFailed if the scalar equation of the update has no solution.
     */
    void computeStress( ConstitutiveResponse& response,
                        AlgorithmicModuli&    tangents,
                        const Deformation&    deformation,
                        const TimeIncrement&  timeIncrement ) const override;

    /**
     * @brief Get material density.
     * @param[in] stateVars State variables (unused).
     * @return Density value, the seventh material property.
     * @throws std::runtime_error if no density is given.
     */
    double getDensity( const double* stateVars ) const override;

  protected:
    /// The generalized deviatoric vectors: 9 components of the strain, 27 of the strain gradient.
    using Vector36d = Eigen::Matrix< double, 36, 1 >;

    const double K;           ///< bulk modulus
    const double G;           ///< shear modulus
    const double yieldStress; ///< initial yield stress
    const double H;           ///< linear hardening modulus
    const double le;          ///< elastic length
    const double lp;          ///< dissipative length
    const double r2;          ///< \f$(l_\mathrm{e}/l_\mathrm{p})^2\f$

    /**
     * @brief The increment of the generalized equivalent plastic strain of the implicit update.
     * @param[in] A \f$s^\mathrm{tr}_{ij}s^\mathrm{tr}_{ij}\f$.
     * @param[in] B \f$m^\mathrm{tr}_{ijk}m^\mathrm{tr}_{ijk}/l_\mathrm{p}^2\f$.
     * @param[in] qOld The generalized equivalent plastic strain at the beginning of the increment.
     * @return \f$\Delta q > 0\f$, for a trial state beyond the yield surface.
     * @throws Marmot::Utilities::StressUpdateFailed if the iteration does not converge.
     */
    double plasticMultiplier( double A, double B, double qOld ) const;
  };

} // namespace Marmot::Materials
