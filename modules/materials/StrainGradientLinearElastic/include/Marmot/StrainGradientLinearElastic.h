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

namespace Marmot::Materials {

  /**
   * @class Marmot::Materials::StrainGradientLinearElastic
   * @brief Geometrically linear, isotropic strain gradient elasticity with one internal length (the gradient
   * elasticity model of Aifantis / Altan and Aifantis, a special case of Mindlin's form II).
   *
   * @details With the infinitesimal strain \f$\varepsilon_{ij} = \tfrac{1}{2}( H_{ij} + H_{ji} )\f$,
   * \f$\boldsymbol H = \boldsymbol F - \boldsymbol I\f$, and its gradient
   * \f$\varepsilon_{ij,k} = \tfrac{1}{2}( G_{ijk} + G_{jik} )\f$, the energy density is
   * \f[
   *   W = \tfrac{1}{2}\, \varepsilon_{ij}\, C_{ijkl}\, \varepsilon_{kl}
   *     + \tfrac{1}{2}\, l^2\, \varepsilon_{ij,m}\, C_{ijkl}\, \varepsilon_{kl,m},
   *   \qquad C_{ijkl} = \lambda\, \delta_{ij} \delta_{kl} + \mu\, ( \delta_{ik} \delta_{jl} + \delta_{il} \delta_{jk}
   * ), \f] such that the stress and the double stress are \f[ P_{ij} = \sigma_{ij} = C_{ijkl}\, \varepsilon_{kl},
   * \qquad Q_{ijk} = l^2\, C_{ijmn}\, \varepsilon_{mn,k} = l^2\, \sigma_{ij,k} . \f] In the geometrically linear
   * setting, the first Piola-Kirchhoff stress of the interface is the Cauchy stress and no distinction is made between
   * the configurations. The equilibrium equation of the model is \f$\left[ ( 1 - l^2 \nabla^2 )\, \sigma_{ij}
   * \right]_{,j} + b_i = 0\f$. For \f$l = 0\f$ classical linear elasticity is recovered.
   *
   * @par Material properties
   * - @b E - Young's modulus
   * - @b nu - Poisson's ratio
   * - @b l - internal length \f$l \ge 0\f$
   * - @b rho - density (optional, only read by getDensity())
   *
   * @par State variables
   * - No state variables required.
   */
  class StrainGradientLinearElastic : public Marmot::Materials::MaterialStrainGradientFiniteStrain {
  public:
    /**
     * @brief Construct a StrainGradientLinearElastic material.
     * @param[in] materialProperties Young's modulus, Poisson's ratio, internal length and, optionally, the density.
     * @param[in] nMaterialProperties Length of @p materialProperties.
     * @param[in] materialLabel Material label.
     * @throws std::invalid_argument for too few material properties or inadmissible values.
     */
    StrainGradientLinearElastic( const double* materialProperties, int nMaterialProperties, int materialLabel );

    /**
     * @brief Compute the stress, the double stress, the elastic energy density and the (constant) tangents.
     * @param[in,out] response Stress \f$\boldsymbol P\f$, double stress \f$\boldsymbol Q\f$ and elastic energy density.
     * @param[out] tangents The constant tangents; the cross terms @c dP_dG and @c dQ_dF are zero.
     * @param[in] deformation Deformation gradient \f$\boldsymbol F\f$ and its gradient \f$\boldsymbol G\f$.
     * @param[in] timeIncrement Time increment (unused).
     */
    void computeStress( ConstitutiveResponse& response,
                        AlgorithmicModuli&    tangents,
                        const Deformation&    deformation,
                        const TimeIncrement&  timeIncrement ) const override;

    /**
     * @brief Get material density.
     * @param[in] stateVars State variables (unused).
     * @return Density value, the fourth material property.
     * @throws std::runtime_error if no density is given.
     */
    double getDensity( const double* stateVars ) const override;

  protected:
    const double lambda;       ///< first Lamé parameter \f$\lambda\f$
    const double mu;           ///< shear modulus \f$\mu\f$
    const double lengthSquare; ///< squared internal length \f$l^2\f$

    /// The constant tangents \f$\partial \boldsymbol P / \partial \boldsymbol F = \mathbb C\f$ and
    /// \f$\partial Q_{ijk} / \partial G_{lmn} = l^2\, C_{ijlm}\, \delta_{kn}\f$ (zero cross terms).
    AlgorithmicModuli constantTangents;
  };

} // namespace Marmot::Materials
