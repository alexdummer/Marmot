/* ---------------------------------------------------------------------
 *                                       _
 *  _ __ ___   __ _ _ __ _ __ ___   ___ | |_
 * | '_ ` _ \ / _` | '__| '_ ` _ \ / _ \| __|
 * | | | | | | (_| | |  | | | | | | (_) | |_
 * |_| |_| |_|\__,_|_|  |_| |_| |_|\___/ \__|
 *
 * Unit of Strength of Materials and Structural Analysis
 * University of Innsbruck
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
#include "Marmot/MarmotKelvinChain.h"
#include "Marmot/MarmotMaterialHypoElastic.h"

namespace Marmot::Materials {

  /**
   * @brief Orthotropic viscoelastic material with a power-law creep compliance, nonlinear creep and perfectly
   * plastic Tsai-Wu plasticity.
   *
   * @details The total strain is split into an elastic, a viscoelastic (creep) and a plastic part. The elastic and
   * the linear viscoelastic behavior are those of LinearViscoelasticOrthotropicPowerLaw: a power-law creep compliance
   * \f$ J(t) = m\,t^n \f$, approximated by a Kelvin chain, with Poisson's ratios constant in time.
   *
   * Nonlinear creep follows Dummer, Neuner and Hofstetter (2022), Int. J. Solids Struct. 243, 111541: the creep
   * strain rate of the linear model is multiplied by the creep amplification factor
   * \f$ F = 1 + a_{\rm cr}\,\mathcal{U}^4 \f$ (exponent 4 instead of the paper's 2, which concentrates the
   * amplification at highly utilized regions), in which the degree of material utilization
   * \f$ \mathcal{U} = \langle 1 + f(\boldsymbol\sigma) / |f(\boldsymbol 0)| \rangle \f$ is the normalized yield
   * function. For the Tsai-Wu criterion, written in its homogeneous form
   * \f$ f = \rho(\boldsymbol\sigma) - 1 \f$ with
   * \f$ \rho = \frac{1}{2}\left( \boldsymbol q \cdot \boldsymbol\sigma
   * + \sqrt{ (\boldsymbol q \cdot \boldsymbol\sigma)^2 + 4\, \boldsymbol\sigma \cdot \mathbf P \boldsymbol\sigma }
   * \right) \f$, this is \f$ \mathcal{U} = \rho \f$: the stress intensity relative to the strength in the direction
   * of the stress. The factor is evaluated with the stress at the beginning of the increment and amplifies the creep
   * compliance and the creep strain of the Kelvin chain in the increment, as in the Solidification Theory
   * implementation.
   *
   * Plasticity is perfectly plastic with the Tsai-Wu yield surface \f$ \rho(\boldsymbol\sigma) = 1 \f$ and an
   * associated flow rule. The return mapping uses the effective viscoelastic stiffness of the increment, so the
   * algorithmic tangent is consistent with the stress update.
   *
   * Material properties (the first 23 are those of LinearViscoelasticOrthotropicPowerLaw):
   * | index | name |
   * |-------|------|
   * | 0 | stiffnessScaleFactor |
   * | 1-3 | E1, E2, E3 |
   * | 4-6 | nu12, nu23, nu13 |
   * | 7-9 | G12, G23, G13 |
   * | 10, 11 | m, n of the power-law compliance |
   * | 12 | powerLawApproximationOrder (2, 3, 4 or 7) |
   * | 13 | nKelvin |
   * | 14 | minTau |
   * | 15 | spacing |
   * | 16 | timeToDays |
   * | 17-19 | direction1 |
   * | 20-22 | direction2 |
   * | 23, 24 | tensile and compressive strength in direction 1, T1, C1 (positive) |
   * | 25, 26 | T2, C2 |
   * | 27, 28 | T3, C3 |
   * | 29-31 | shear strengths S12, S23, S13 |
   * | 32 | aCr, the creep amplification parameter (0: linear creep) |
   * | 33 | density (optional) |
   *
   * State variables: the Kelvin chain (6 nKelvin), the plastic strain in the material coordinate system (6), the
   * accumulated plastic multiplier (1) and the degree of material utilization at the end of the increment (1).
   */
  class NonlinearViscoelasticOrthotropicPowerLawTsaiWu : public Marmot::Materials::MaterialHypoElastic {

    /// @brief Factor to scale the elastic stiffness
    const double& stiffnessScaleFactor;

    /// @brief Young's modulus in x1 direction
    const double& E1;

    /// @brief Young's modulus in x2 direction
    const double& E2;

    /// @brief Young's modulus in x3 direction
    const double& E3;

    /// @brief Poisson's ratio \f$\nu_{12}\f$
    const double& nu12;

    /// @brief Poisson's ratio \f$\nu_{23}\f$
    const double& nu23;

    /// @brief Poisson's ratio \f$\nu_{13}\f$
    const double& nu13;

    /// @brief Shear modulus in the x1-x2 plane
    const double& G12;

    /// @brief Shear modulus in the x2-x3 plane
    const double& G23;

    /// @brief Shear modulus in the x1-x3 plane
    const double& G13;

    /// @brief Power-law compliance parameter
    const double& m;

    /// @brief Power-law exponent
    const double& n;

    /// @brief Approximation order of the retardation spectrum (2, 3, 4 or 7)
    const int powerLawApproximationOrder;

    /// @brief Number of Kelvin units
    const size_t nKelvin;

    /// @brief Smallest retardation time of the Kelvin chain
    const double& minTau;

    /// @brief Logarithmic spacing of the retardation times
    const double& spacing;

    /// @brief Ratio of simulation time to days
    const double& timeToDays;

    /// @brief Direction x1 w.r.t. the global coordinate system
    const Marmot::Math::Vector3d direction1;

    /// @brief Direction x2 w.r.t. the global coordinate system
    const Marmot::Math::Vector3d direction2;

    /// @brief Creep amplification parameter \f$ a_{\rm cr} \f$
    const double& aCr;

  public:
    using Marmot::Materials::MaterialHypoElastic::MaterialHypoElastic;

    /**
     * @brief Constructs the material from its properties.
     * @param materialProperties the material properties, see the class description
     * @param nMaterialProperties the number of material properties (33 or 34)
     * @param materialLabel the material label
     */
    NonlinearViscoelasticOrthotropicPowerLawTsaiWu( const double* materialProperties,
                                                    int           nMaterialProperties,
                                                    int           materialLabel );

    void computeStress( state3D&                      state,
                        Marmot::Math::Matrix6d&       dStressDDStrain,
                        const Marmot::Math::Vector6d& dStrain,
                        const timeInfo&               timeInfo ) const override;

    double getDensity( const double* stateVars ) const override;

    /**
     * @brief The degree of material utilization \f$ \rho(\boldsymbol\sigma) \f$ of a stress in the material
     * coordinate system: 1 on the Tsai-Wu yield surface, homogeneous of degree one in the stress.
     * @param stressLocal the stress in the material coordinate system
     * @return the degree of material utilization
     */
    double utilization( const Marmot::Math::Vector6d& stressLocal ) const;

  private:
    /// @brief The gradient \f$ \partial\rho / \partial\boldsymbol\sigma \f$ in the material coordinate system
    Marmot::Math::Vector6d utilizationGradient( const Marmot::Math::Vector6d& stressLocal ) const;

    /// @brief The Hessian \f$ \partial^2\rho / \partial\boldsymbol\sigma^2 \f$ in the material coordinate system
    Marmot::Math::Matrix6d utilizationHessian( const Marmot::Math::Vector6d& stressLocal ) const;

    /// @brief Elastic moduli of the Kelvin chain units
    ContinuumMechanics::Viscoelasticity::KelvinChain::Properties elasticModuli;

    /// @brief Retardation times of the Kelvin chain units
    ContinuumMechanics::Viscoelasticity::KelvinChain::Properties retardationTimes;

    /// @brief Compliance of the zeroth Kelvin unit (creep below the smallest retardation time)
    double zerothKelvinChainCompliance;

    /// @brief Elastic compliance in direction 1, \f$ 1 / (s\,E_1) \f$
    double elasticCompliance;

    /// @brief Elastic stiffness normalized by \f$ s\,E_1 \f$, material coordinate system
    Marmot::Math::Matrix6d CelUnit;

    /// @brief Inverse of CelUnit
    Marmot::Math::Matrix6d CelUnitInv;

    /// @brief CelUnit in the global coordinate system
    Marmot::Math::Matrix6d CelUnitGlobal;

    /// @brief Material coordinate system
    Marmot::Math::Matrix3d localCoordinateSystem;

    /// @brief Quadratic Tsai-Wu coefficients \f$ \mathbf P \f$ (Voigt order 11, 22, 33, 12, 13, 23)
    Marmot::Math::Matrix6d P;

    /// @brief Linear Tsai-Wu coefficients \f$ \boldsymbol q \f$
    Marmot::Math::Vector6d q;
  };

} // namespace Marmot::Materials
