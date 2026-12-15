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
   * @class Marmot::Materials::StrainGradientHyperelasticity
   * @brief Isotropic strain gradient hyperelasticity at finite strains with one internal length: a compressible
   * neo-Hooke potential of the deformation gradient and a quadratic potential of the gradient of the Green-Lagrange
   * strain.
   *
   * @details With the right Cauchy-Green tensor \f$C_{IJ} = F_{iI} F_{iJ}\f$, the Green-Lagrange strain
   * \f$E_{IJ} = \tfrac{1}{2}( C_{IJ} - \delta_{IJ} )\f$ and its gradient with respect to the undeformed configuration
   * \f[
   *   \mathcal{E}_{IJK} = E_{IJ,K} = \tfrac{1}{2} \left( F_{iI}\, G_{iJK} + F_{iJ}\, G_{iIK} \right) ,
   * \f]
   * the energy density per unit undeformed volume is
   * \f[
   *   W( \boldsymbol F, \boldsymbol G ) = \frac{G}{2} \left( \bar I_1 - 3 \right) + \frac{K}{8} \left( J - \frac{1}{J}
   *   \right)^2 + \tfrac{1}{2}\, l^2\, \mathcal{E}_{IJM}\, C^{0}_{IJKL}\, \mathcal{E}_{KLM},
   *   \qquad C^{0}_{IJKL} = \lambda\, \delta_{IJ} \delta_{KL} + \mu\, ( \delta_{IK} \delta_{JL} + \delta_{IL}
   *   \delta_{JK} ),
   * \f]
   * with \f$J = \det \boldsymbol F\f$, \f$\bar I_1 = J^{-2/3}\, \mathrm{tr}\, \boldsymbol C\f$ and the Lamé parameters
   * \f$\lambda = K - \tfrac{2}{3} G\f$, \f$\mu = G\f$ of the linearized model. The first two terms are the compressible
   * neo-Hooke model of Pence & Gou (variant B), which is CompressibleHyperelasticity with the isochoric part
   * @c NeoHooke and the volumetric part @c DollSchweizerhof ( \f$\alpha = 1, \beta = 3\f$ ). The gradient term depends
   * on \f$\boldsymbol F\f$ and \f$\boldsymbol G\f$ through \f$\boldsymbol C\f$ and its gradient only, so the model is
   * objective: the energy is invariant under superposed rigid body motions.
   *
   * With the double stress conjugate to the strain gradient,
   * \f$\Xi_{IJK} = \partial W / \partial \mathcal{E}_{IJK} = l^2 ( \lambda\, \delta_{IJ}\, \mathcal{E}_{MMK} + 2 \mu\,
   * \mathcal{E}_{IJK} )\f$, and the second Piola-Kirchhoff stress \f$\boldsymbol S\f$ of the neo-Hooke part, the
   * stress and the double stress of the interface are
   * \f[
   *   P_{iJ} = F_{iI}\, S_{IJ} + \Xi_{JMK}\, G_{iMK}, \qquad Q_{iJK} = F_{iI}\, \Xi_{IJK} .
   * \f]
   * A homogeneous deformation has no double stress, and the stress of the classical neo-Hooke model. For small
   * displacement gradients the model reduces to StrainGradientLinearElastic with the same internal length. All four
   * tangents are evaluated in closed form.
   *
   * @par Material properties
   * - @b K - bulk modulus
   * - @b G - shear modulus
   * - @b l - internal length \f$l \ge 0\f$
   * - @b rho - density (optional, only read by getDensity())
   *
   * @par State variables
   * - No state variables required.
   */
  class StrainGradientHyperelasticity : public Marmot::Materials::MaterialStrainGradientFiniteStrain {
  public:
    /**
     * @brief Construct a StrainGradientHyperelasticity material.
     * @param[in] materialProperties Bulk modulus, shear modulus, internal length and, optionally, the density.
     * @param[in] nMaterialProperties Length of @p materialProperties.
     * @param[in] materialLabel Material label.
     * @throws std::invalid_argument for too few material properties or inadmissible values.
     */
    StrainGradientHyperelasticity( const double* materialProperties, int nMaterialProperties, int materialLabel );

    /**
     * @brief Compute the stress, the double stress, the elastic energy density and the tangents.
     * @param[in,out] response First Piola-Kirchhoff stress \f$\boldsymbol P\f$, double stress \f$\boldsymbol Q\f$ and
     * elastic energy density.
     * @param[out] tangents The four tangents, in closed form.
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

    /**
     * @brief Adds the strain gradient part of the model, the quadratic potential of the gradient of the
     * Green-Lagrange strain, to a stress, double stress and tangents of the first gradient part.
     * @details Also for other models with this second gradient part, e.g. StrainGradientFiniteStrainVonMises.
     * @param[in] lambda First Lamé parameter \f$\lambda\f$ of the potential.
     * @param[in] mu Second Lamé parameter \f$\mu\f$ of the potential.
     * @param[in] lengthSquare Squared internal length \f$l^2\f$.
     * @param[in] deformation Deformation gradient \f$\boldsymbol F\f$ and its gradient \f$\boldsymbol G\f$.
     * @param[in,out] response The contribution \f$\Xi_{JMK} G_{iMK}\f$ is added to \f$\boldsymbol P\f$, the double
     * stress \f$\boldsymbol Q\f$ is set.
     * @param[in,out] tangents The contribution is added to @c dP_dF; @c dP_dG, @c dQ_dF and @c dQ_dG are set.
     * @return The energy density of the potential.
     */
    static double addStrainGradientPart( double                lambda,
                                         double                mu,
                                         double                lengthSquare,
                                         const Deformation&    deformation,
                                         ConstitutiveResponse& response,
                                         AlgorithmicModuli&    tangents );

  protected:
    const double bulkModulus;  ///< bulk modulus \f$K\f$
    const double shearModulus; ///< shear modulus \f$G = \mu\f$
    const double lambda;       ///< first Lamé parameter \f$\lambda = K - \tfrac{2}{3} G\f$
    const double lengthSquare; ///< squared internal length \f$l^2\f$
  };

} // namespace Marmot::Materials
