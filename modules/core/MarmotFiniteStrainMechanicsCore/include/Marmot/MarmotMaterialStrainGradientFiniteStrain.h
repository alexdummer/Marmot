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
#include "Marmot/MarmotStateHelpers.h"
#include <Fastor/tensor/Tensor.h>
#include <string>

namespace Marmot::Materials {

  /**
   * @class MaterialStrainGradientFiniteStrain
   * @brief Abstract base class for strain gradient (second gradient) materials in the finite strain regime.
   *
   * @details A strain gradient material depends on the deformation gradient
   * \f$F_{iJ} = \partial x_i / \partial X_J\f$ and on its gradient
   * \f$G_{iJK} = \partial F_{iJ} / \partial X_K = \partial^2 x_i / \partial X_J \partial X_K\f$ with respect to the
   * undeformed configuration (symmetric in \f$J, K\f$). For an energy density \f$W(\boldsymbol F, \boldsymbol G)\f$
   * per unit undeformed volume, the stress measures are the work conjugates
   * \f[
   *   P_{iJ} = \frac{\partial W}{\partial F_{iJ}}, \qquad Q_{iJK} = \frac{\partial W}{\partial G_{iJK}},
   * \f]
   * the first Piola-Kirchhoff stress and the double stress, such that the internal virtual work is
   * \f[
   *   \delta W_\mathrm{int} = \int_{\Omega_0} \left( P_{iJ}\, \delta F_{iJ} + Q_{iJK}\, \delta G_{iJK} \right)
   *   \mathrm{d}V_0 .
   * \f]
   * The second gradient of the test function in this weak form requires \f$C^1\f$-continuous shape functions
   * (e.g., B-splines of order \f$\ge 2\f$, reproducing kernel shape functions with a \f$C^1\f$ kernel).
   *
   * Derived classes implement computeStress() to provide the constitutive response and the four algorithmic
   * tangents. The derivatives with respect to \f$\boldsymbol G\f$ regard all 27 components of \f$\boldsymbol G\f$
   * as independent; as \f$\boldsymbol G\f$ and its variation are symmetric in the last two indices, only the
   * respective symmetric parts of \f$\boldsymbol Q\f$ and of the tangents contribute, and a material need not
   * symmetrize them.
   *
   * The interface is three-dimensional. A plane strain state is the 3D state with \f$F_{33} = 1\f$ and all other
   * components of \f$\boldsymbol F\f$ and \f$\boldsymbol G\f$ with an out-of-plane index equal to zero: a host uses
   * the in-plane components of the 3D response and tangents.
   *
   * A geometrically linear model fits in this interface with the displacement gradient
   * \f$\boldsymbol H = \boldsymbol F - \boldsymbol I\f$, \f$\boldsymbol\varepsilon = \mathrm{sym}\, \boldsymbol H\f$
   * and \f$\varepsilon_{ij,k} = \tfrac{1}{2}( G_{ijk} + G_{jik} )\f$.
   */
  class MaterialStrainGradientFiniteStrain {

  protected:
    const double* materialProperties;  ///< Pointer to the array of material property values.
    const int     nMaterialProperties; ///< Number of material property values.

  public:
    const int materialNumber; ///< Unique identifier for this material instance.

    /**
     * @brief Construct a MaterialStrainGradientFiniteStrain.
     * @param[in] matProperties_       Pointer to the array of material property values.
     * @param[in] nMaterialProperties_ Number of material property values.
     * @param[in] materialNumber_      Unique identifier for this material instance.
     */
    MaterialStrainGradientFiniteStrain( const double* matProperties_, int nMaterialProperties_, int materialNumber_ )
      : materialProperties( matProperties_ ),
        nMaterialProperties( nMaterialProperties_ ),
        materialNumber( materialNumber_ )
    {
    }

    /// Default destructor
    virtual ~MaterialStrainGradientFiniteStrain() = default;

    /// Layout of the state variables
    Marmot::Utilities::StateLayoutDynamic stateLayout;

    /**
     * @struct ConstitutiveResponse
     * @brief Constitutive response of a material at given state.
     *
     * Contains the stresses, the elastic energy density and the dissipation; all are per unit **undeformed** volume.
     */
    struct ConstitutiveResponse {
      Fastor::Tensor< double, 3, 3 >    P;                              ///< first Piola-Kirchhoff stress \f$P_{iJ}\f$
      Fastor::Tensor< double, 3, 3, 3 > Q;                              ///< double stress \f$Q_{iJK}\f$
      double                            elasticEnergyDensity = 0.0;     ///< elastic energy per unit undeformed volume
      double                            dissipation          = 0.0;     ///< dissipation per unit undeformed volume
      double*                           stateVars            = nullptr; ///< pointer to state variables
    };

    /**
     * @struct AlgorithmicModuli
     * @brief Algorithmic tangent moduli of a material: the derivatives of both stresses with respect to
     * \f$\boldsymbol F\f$ and \f$\boldsymbol G\f$, the derivative indices trailing.
     */
    struct AlgorithmicModuli {
      Fastor::Tensor< double, 3, 3, 3, 3 >       dP_dF; ///< \f$\partial P_{iJ} / \partial F_{kL}\f$
      Fastor::Tensor< double, 3, 3, 3, 3, 3 >    dP_dG; ///< \f$\partial P_{iJ} / \partial G_{kLM}\f$
      Fastor::Tensor< double, 3, 3, 3, 3, 3 >    dQ_dF; ///< \f$\partial Q_{iJK} / \partial F_{lM}\f$
      Fastor::Tensor< double, 3, 3, 3, 3, 3, 3 > dQ_dG; ///< \f$\partial Q_{iJK} / \partial G_{lMN}\f$
    };

    /**
     * @struct Deformation
     * @brief Represents the deformation state of a material.
     */
    struct Deformation {
      Fastor::Tensor< double, 3, 3 >    F; ///< deformation gradient \f$F_{iJ}\f$
      Fastor::Tensor< double, 3, 3, 3 > G; ///< gradient of the deformation gradient \f$G_{iJK} = F_{iJ,K}\f$
    };

    /**
     * @struct TimeIncrement
     * @brief Represents a time increment in a simulation.
     */
    struct TimeIncrement {
      const double time; ///< time at the beginning of the increment
      const double dT;   ///< size of the time increment
    };

    /**
     * @brief Updates the material state.
     * @param[in,out] response ConstitutiveResponse instance
     * @param[out] tangents AlgorithmicModuli instance
     * @param[in] deformation Deformation instance
     * @param[in] timeIncrement TimeIncrement instance
     *
     * Computes the first Piola-Kirchhoff stress \f$\boldsymbol P\f$ and the double stress \f$\boldsymbol Q\f$ from
     * the deformation gradient \f$\boldsymbol F\f$, its gradient \f$\boldsymbol G\f$ and the time increment
     * \f$\Delta t\f$, together with the elastic energy density and the algorithmic tangent moduli.
     */
    virtual void computeStress( ConstitutiveResponse& response,
                                AlgorithmicModuli&    tangents,
                                const Deformation&    deformation,
                                const TimeIncrement&  timeIncrement ) const = 0;

    /**
     * @brief Get a view to the state variables.
     * @param stateName Name of the state variable
     * @param stateVars Pointer to the state variable array
     * @return StatView to access the state variable
     */
    virtual Marmot::Utilities::StateView getStateView( const std::string& stateName, double* stateVars ) const
    {
      return stateLayout.getStateView( stateVars, stateName );
    }

    /**
     * @brief Get the total number of required state variables.
     * @return Total number of required state variables
     */
    int getNumberOfRequiredStateVars() const { return stateLayout.totalSize(); }

    /**
     * @brief Initialize the state variables at a material point.
     * @param stateVars Pointer to the state variable array
     * @param nStateVars Number of state variables
     *
     * @note The default implementation initializes all state variables to zero.
     */
    virtual void initializeYourself( double* stateVars, int nStateVars )
    {
      for ( int i = 0; i < nStateVars; ++i ) {
        stateVars[i] = 0.0;
      }
    }

    /**
     * @brief Get the mass density of the material in the undeformed configuration.
     * @param[in] stateVars Pointer to the state variable array
     * @return Mass density
     */
    virtual double getDensity( const double* stateVars ) const = 0;
  };

} // namespace Marmot::Materials
