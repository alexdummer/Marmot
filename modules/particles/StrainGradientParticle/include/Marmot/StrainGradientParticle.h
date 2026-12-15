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
#include "Marmot/GenericParticle.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMeshfreeApproximation.h"
#include "Marmot/MarmotMonomialBasisFunctions.h"
#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleStiffness.h"
#include "Marmot/NewmarkBetaIntegrator.h"
#include "Marmot/StrainGradientMaterialPoint.h"
#include <Eigen/Dense>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace Marmot::Discretizations::Meshfree {

  /**
   * @class Marmot::Discretizations::Meshfree::StrainGradientParticle
   * @brief Meshfree point particle for strain gradient (second gradient) continua.
   *
   * @details The particle carries a Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint at its center
   * and with it a Marmot::Materials::MaterialStrainGradientFiniteStrain with the strain energy density
   * @f$ W(\boldsymbol{F}, \nabla\boldsymbol{F}) @f$. The weak form contains second gradients of the displacement, so
   * the approximation must provide the second gradients of its shape functions
   * (Approximation::computeShapeFunctionsGradientsAndSecondGradients()) and must be @f$ C^1 @f$-continuous: a
   * reproducing kernel approximation with a basis of at least second order (which reproduces constant strain
   * gradients) and kernels that are at least @f$ C^1 @f$, e.g. KernelFunctionBSpline3rdOrderBoxed.
   *
   * The dofs @f$ \Delta q_{Bk} @f$ are the displacement increments of the step. With the shape functions @f$ N_B @f$
   * evaluated at the particle center in the intermediate configuration @f$ \boldsymbol{Y} @f$ (the last accepted
   * state), the material point receives
   * @f[
   *   \Delta u_i = N_B\,\Delta q_{Bi}, \qquad
   *   \frac{\partial \Delta u_i}{\partial Y_M} = \frac{\partial N_B}{\partial Y_M}\,\Delta q_{Bi}, \qquad
   *   \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N}
   *     = \frac{\partial^2 N_B}{\partial Y_M \partial Y_N}\,\Delta q_{Bi},
   * @f]
   * and returns the generalized stress @f$ \tilde{\boldsymbol{s}}_i @f$ conjugate to the first and second gradients of
   * the increment, per unit undeformed volume, with its tangent (see StrainGradientMaterialPoint). The internal force
   * and its tangent are
   * @f[
   *   f_{Ai} = V_0 \left( \tilde{s}_{i,M}\,\frac{\partial T_A}{\partial Y_M}
   *          + \tilde{s}_{i,MN}\,\frac{\partial^2 N_A}{\partial Y_M \partial Y_N} \right)
   *          + \rho_0\,a_i\,T_A\,V_0, \qquad
   *   K_{AiBk} = V_0\, g_{Aa}\, \frac{\partial \tilde{s}_{ia}}{\partial \gamma_{kb}}\, g_{Bb}
   *          + \rho_0\,\frac{\partial a_i}{\partial \Delta u_k}\,T_A\,N_B\,V_0,
   * @f]
   * where @f$ \boldsymbol{g}_A @f$ collects the first and second gradients of node @f$ A @f$, and the acceleration
   * @f$ \boldsymbol{a} @f$ follows from the Newmark-beta scheme (no inertia for @f$ \beta = 0 @f$, the default).
   * The test functions @f$ T_A @f$ are the shape functions, unless a variationally consistent integration (VCI,
   * property "VCI order") corrects their first gradients (see GenericParticle); their second gradients are not
   * corrected.
   *
   * **Properties** (setProperties()): the ones of GenericParticle ("VCI order"), "newmark-beta beta" and
   * "newmark-beta gamma".
   *
   * @tparam nDim Spatial dimension (2: plane strain, 3).
   */
  template < int nDim >
  class StrainGradientParticle : public Marmot::Discretizations::Meshfree::GenericParticle< nDim > {

  protected:
    /// the material point type at the particle center
    using MaterialPoint = Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint< nDim >;

    static constexpr int nGradients = MaterialPoint::nGradients;    ///< number of first and second gradients of a field

    using VectorD         = typename MaterialPoint::VectorD;        ///< vector of size nDim
    using Gradients       = typename MaterialPoint::Gradients;      ///< gradients of a vector field
    using GradientsOfNode = Eigen::Matrix< double, nGradients, 1 >; ///< gradients of a shape function

    std::unique_ptr< MaterialPoint > _mp;                           ///< the material point at the particle center

    double _newmark_beta;  ///< Newmark parameter @f$ \beta @f$ (property "newmark-beta beta", default 0)
    double _newmark_gamma; ///< Newmark parameter @f$ \gamma @f$ (property "newmark-beta gamma", default 0)

    /// Second gradients @f$ \partial^2 N_A/\partial Y_M \partial Y_N @f$ at the center (row
    /// @f$ M\,n_\mathrm{dim} + N @f$, column @f$ A @f$).
    Eigen::MatrixXd _d2N_dYdY;

    /// the names of the properties of this particle, after the ones of GenericParticle
    inline static const std::vector< std::string > _validProperties = {
      "newmark-beta beta",
      "newmark-beta gamma",
    };

    /**
     * @brief The first and second gradients of the trial function of a node.
     * @param[in] B The node.
     * @return @f$ [\partial N_B/\partial Y_M;\ \partial^2 N_B/\partial Y_M \partial Y_N] @f$.
     */
    GradientsOfNode trialGradientsOfNode( int B ) const
    {
      GradientsOfNode g;
      g.template head< nDim >()        = this->_dN_dY.col( B );
      g.template tail< nDim * nDim >() = _d2N_dYdY.col( B );
      return g;
    }

    /**
     * @brief The first and second gradients of the test function of a node.
     * @param[in] A The node.
     * @return @f$ [\partial T_A/\partial Y_M;\ \partial^2 N_A/\partial Y_M \partial Y_N] @f$.
     */
    GradientsOfNode testGradientsOfNode( int A ) const
    {
      GradientsOfNode g;
      g.template head< nDim >()        = this->_dT_dY.col( A );
      g.template tail< nDim * nDim >() = _d2N_dYdY.col( A );
      return g;
    }

    /**
     * @brief Resets the increment of the material point, sets a new one and evaluates the material.
     * @param[in] du Displacement increment.
     * @param[in] gradients Its first and second gradients.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void evaluateMaterialPoint( const VectorD& du, const Gradients& gradients, double timeNew, double dT )
    {
      _mp->prepareYourself( timeNew, dT );
      _mp->incrementDeformation( du, gradients );
      _mp->computeYourself( timeNew, dT );
    }

    /**
     * @brief Adds the stiffness of a node with respect to the first and second gradients of the displacement
     * increment at the particle center (without inertia), from the tangents of the material point.
     * @param[in] A The node.
     * @param[in,out] ofNode The stiffness of the node.
     */
    void addStiffnessOfNode( int A, StiffnessOfNode< nDim, nDim >& ofNode ) const;

  public:
    /// Supported body loads.
    enum BodyLoadTypes {
      BodyForce, ///< body force per undeformed volume ("BODYFORCE")
    };

    /**
     * @brief Supported body loads.
     * @return "BODYFORCE".
     */
    const std::unordered_map< std::string, int >& getSupportedBodyLoadTypes() const override
    {
      static const std::unordered_map< std::string, int > _supportedBodyLoadTypes = { { "BODYFORCE", BodyForce } };
      return _supportedBodyLoadTypes;
    };

    /**
     * @brief Supported distributed loads.
     * @return None: a point particle has no faces.
     */
    const std::unordered_map< std::string, int >& getSupportedDistributedLoadTypes() const override
    {
      static const std::unordered_map< std::string, int > _supportedDistributedLoadTypes = {};
      return _supportedDistributedLoadTypes;
    };

    static constexpr int nDofPerNodeU = nDim; ///< dofs per node of the displacement field

    /**
     * @brief Sets all properties at once, in the order of getPropertyNames().
     * @param[in] properties The property values.
     * @param[in] nProperties Their number.
     * @throws std::runtime_error if the number of properties is wrong.
     */
    void setProperties( const double* properties, int nProperties ) override
    {
      const std::vector< std::string > allPropertyNames = getPropertyNames();

      if ( nProperties != static_cast< int >( allPropertyNames.size() ) ) {
        std::ostringstream oss;
        oss << "Error in " << __PRETTY_FUNCTION__ << ": ";
        oss << "Expected " << allPropertyNames.size() << " properties, but got " << nProperties << ". ";
        oss << "Valid properties are: ";
        for ( const auto& prop : allPropertyNames ) {
          oss << prop << ", ";
        }
        throw std::runtime_error( oss.str() );
      }

      for ( int i = 0; i < nProperties; i++ ) {
        setProperty( allPropertyNames[i], &properties[i] );
      }
    };

    /**
     * @brief Sets a property by name.
     * @param[in] propertyName "newmark-beta beta", "newmark-beta gamma" or a property of GenericParticle.
     * @param[in] property The value.
     */
    void setProperty( const std::string& propertyName, const double* property ) override
    {
      if ( propertyName == "newmark-beta beta" ) {
        _newmark_beta = property[0];
      }
      else if ( propertyName == "newmark-beta gamma" ) {
        _newmark_gamma = property[0];
      }
      else {
        Marmot::Discretizations::Meshfree::GenericParticle< nDim >::setProperty( propertyName, property );
      }
    };

    /**
     * @brief Names of the properties.
     * @return The properties of GenericParticle, followed by "newmark-beta beta" and "newmark-beta gamma".
     */
    std::vector< std::string > getPropertyNames() const override
    {
      std::vector< std::string > names = Marmot::Discretizations::Meshfree::GenericParticle< nDim >::getPropertyNames();
      names.insert( names.end(), _validProperties.begin(), _validProperties.end() );
      return names;
    };

    /**
     * @brief Number of state variables, the ones of the material point.
     * @return The number of state variables.
     */
    int getNumberOfRequiredStateVars() const override { return _mp->getNumberOfRequiredStateVars(); };

    /**
     * @brief Assigns the state vector to the material point.
     * @param[in] stateVars The state vector.
     * @param[in] nStateVars Its size.
     */
    void assignStateVars( double* stateVars, int nStateVars ) override
    {
      _mp->assignStateVars( stateVars, nStateVars );
    }

    /**
     * @brief Dofs per node.
     * @return nDim.
     */
    int getNBaseDof() const override { return nDofPerNodeU; }

    /**
     * @brief Node fields.
     * @return "displacement".
     */
    const std::vector< std::string >& getFields() const override
    {
      static const std::vector< std::string > nodeFields = { "displacement" };
      return nodeFields;
    };

    /**
     * @brief Constructs a particle with its material point.
     * @param[in] elementID Label of the particle.
     * @param[in] centerCoordinates0 Center in the undeformed configuration (nDim values).
     * @param[in] sizeCenterCoordinates0 Number of coordinates.
     * @param[in] volume Volume in the undeformed configuration.
     * @param[in] materialName Name of a registered Marmot::Materials::MaterialStrainGradientFiniteStrain.
     * @param[in] materialProperties Material properties.
     * @param[in] nMaterialProperties Number of material properties.
     * @param[in] approximation The meshfree approximation; it must provide second gradients.
     */
    StrainGradientParticle( int                                                     elementID,
                            const double*                                           centerCoordinates0,
                            int                                                     sizeCenterCoordinates0,
                            double                                                  volume,
                            const std::string&                                      materialName,
                            const double*                                           materialProperties,
                            int                                                     nMaterialProperties,
                            const Marmot::Discretizations::Meshfree::Approximation& approximation );

    /// @brief Initializes the material point.
    void initializeYourself() override { _mp->initializeYourself(); };

    /**
     * @brief Evaluates @f$ N_A @f$, @f$ \partial N_A/\partial Y_M @f$ and
     * @f$ \partial^2 N_A/\partial Y_M \partial Y_N @f$ at the particle center with the assigned kernel functions; the
     * test functions are set equal to the trial functions, which resets any previous VCI correction.
     * @throws std::runtime_error if the approximation or a kernel does not provide second gradients.
     */
    void updateShapeFunctions() override
    {
      Eigen::Matrix< double, nDim, 1 > coords;
      this->getCenterCoordinates( coords.data() );

      this->_N     = Eigen::MatrixXd::Zero( 1, this->_nNodes );
      this->_dN_dY = Eigen::MatrixXd::Zero( nDim, this->_nNodes );
      _d2N_dYdY    = Eigen::MatrixXd::Zero( nDim * nDim, this->_nNodes );

      this->_meshfreeApproximation.computeShapeFunctionsGradientsAndSecondGradients( coords.data(),
                                                                                     this->_assignedKernelFunctions,
                                                                                     this->_N.data(),
                                                                                     this->_dN_dY.data(),
                                                                                     _d2N_dYdY.data() );

      this->_T     = this->_N;
      this->_dT_dY = this->_dN_dY;
    }

    /**
     * @brief Accepts the increment of the material point and moves the particle to the new intermediate
     * configuration (center, volume, VCI basis).
     */
    void acceptStateAndPosition() override
    {
      _mp->acceptStateAndPosition();
      _mp->prepareYourself( 0, 0 );

      this->_volReferenceIntermediate = getVolumeUndeformed() * _mp->dY_dX().determinant();
      _mp->getVertexCoordinates( this->_centerReferenceIntermediate.data() );

      Math::computeMonomialBasis( this->_vciOrder, this->_centerReferenceIntermediate, this->_P );
      Math::computeMonomialBasisGradient( this->_vciOrder, this->_centerReferenceIntermediate, this->_P_Gradient );
    };

    /**
     * @brief Internal force and tangent, see the class description.
     * @param[in] dQ Nodal displacement increments (node-wise, nDim values per node).
     * @param[in,out] fInt Internal force vector, the contribution is added.
     * @param[in,out] dFInt_ddQ Tangent, the contribution is added.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void computePhysicsKernels( const double* dQ, double* fInt, double* dFInt_ddQ, double timeNew, double dT ) override;

    /**
     * @brief Body load: @f$ f_{Ai} \mathrel{-}= T_A\,b_i\,V_0 @f$ with a body force @f$ \boldsymbol{b} @f$ per
     * undeformed volume; no tangent.
     * @param[in] type The body load type (BodyForce).
     * @param[in] load The body force (nDim values).
     * @param[in,out] fExt Load vector, the contribution is added.
     * @param[in,out] dExt_dQ Tangent (not modified).
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     * @throws std::invalid_argument for an unsupported type.
     */
    void computeBodyLoad( int type, const double* load, double* fExt, double* dExt_dQ, double timeNew, double dT )
      const override;

    /**
     * @brief Not available: a point particle has no faces.
     * @param[in] type The load type.
     * @param[in] surfaceID The face.
     * @param[in] load The load.
     * @param[in,out] fExt Load vector.
     * @param[in,out] dExt_dQ Tangent.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     * @throws std::invalid_argument always.
     */
    void computeDistributedLoad( int           type,
                                 int           surfaceID,
                                 const double* load,
                                 double*       fExt,
                                 double*       dExt_dQ,
                                 double        timeNew,
                                 double        dT ) const override;

    /**
     * @brief Lumped mass @f$ m_{Ai} \mathrel{+}= \rho_0\,T_A\,V_0 @f$.
     * @param[in,out] mLumped Lumped mass vector, the contribution is added.
     */
    void computeLumpedInertia( double* mLumped ) const override;

    /**
     * @brief Lumped momentum @f$ p_{Ai} \mathrel{+}= \rho_0\,T_A\,V_0\,v_i @f$.
     * @param[in,out] pLumped Lumped momentum vector, the contribution is added.
     */
    void computeLumpedMomentum( double* pLumped ) const override;

    /**
     * @brief Describes the stiffness at the current state (a zero increment) node by node, with respect to the first
     * and second gradients of the displacement increment; the particle is left as it was.
     * @param[in,out] visitor The visitor.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void describeStiffness( StiffnessVisitor& visitor, double timeNew, double dT ) override;

    /**
     * @brief View on a state variable of the material point or its material.
     * @param[in] stateName Name of the state variable.
     * @param[in] qp Evaluation point (not used, there is one).
     * @return The view.
     */
    Marmot::Utilities::StateView getStateView( const std::string& stateName, int qp ) const override;

    /**
     * @brief Boundary integral of the VCI: @f$ R_{AiC} \mathrel{+}= T_A\,P_C\,n_i\,\mathrm{d}A_Y @f$ with the surface
     * vector pushed to the intermediate configuration by Nanson's formula.
     * @param[in,out] R_AiC_RowMajor The integral, the contribution is added.
     * @param[in] boundarySurfaceVector Surface vector @f$ \boldsymbol{N}\,\mathrm{d}A_0 @f$ in the undeformed
     * configuration.
     * @param[in] boundaryFaceID The face (not used).
     */
    void vci_compute_Test_P_BoundaryIntegral( double*              R_AiC_RowMajor,
                                              const double*        boundarySurfaceVector,
                                              [[maybe_unused]] int boundaryFaceID ) override
    {
      const Eigen::Matrix< double, nDim, nDim > F_n   = _mp->dY_dX();
      const VectorD                             n_dAY = F_n.determinant() * F_n.inverse().transpose() *
                            Eigen::Map< const VectorD >( boundarySurfaceVector );

      for ( int A = 0; A < this->_nNodes; A++ )
        for ( int i = 0; i < nDim; i++ )
          for ( int C = 0; C < this->_nVCIConstraints; C++ )
            R_AiC_RowMajor[A * ( nDim * this->_nVCIConstraints ) + i * this->_nVCIConstraints + C] += this->_T( A ) *
                                                                                                      this->_P( C ) *
                                                                                                      n_dAY[i];
    };

    /**
     * @brief Volume in the undeformed configuration.
     * @return @f$ V_0 @f$.
     */
    double getVolumeUndeformed() const override { return _mp->getVolumeUndeformed(); };

    /**
     * @brief Forwards an initial condition to the material point.
     * @param[in] conditionName Name of the condition.
     * @param[in] value Its values.
     */
    void setInitialCondition( const std::string& conditionName, const double* value ) override
    {
      _mp->setInitialCondition( conditionName, value );
    };
  };

  template < int nDim >
  Marmot::Utilities::StateView StrainGradientParticle< nDim >::getStateView( const std::string&   stateName,
                                                                             [[maybe_unused]] int qp ) const
  {
    return _mp->getStateView( stateName );
  }

  template < int nDim >
  StrainGradientParticle< nDim >::StrainGradientParticle(
    int                                                     elementID,
    const double*                                           centerCoordinates0,
    int                                                     sizeCenterCoordinates0,
    double                                                  volume,
    const std::string&                                      materialName,
    const double*                                           materialProperties,
    int                                                     nMaterialProperties,
    const Marmot::Discretizations::Meshfree::Approximation& approximation )
    : Marmot::Discretizations::Meshfree::GenericParticle< nDim >( elementID,
                                                                  centerCoordinates0,
                                                                  sizeCenterCoordinates0,
                                                                  volume,
                                                                  approximation ),
      _mp( std::make_unique< MaterialPoint >( elementID, centerCoordinates0, sizeCenterCoordinates0, volume ) ),
      _newmark_beta( 0. ),
      _newmark_gamma( 0. )
  {
    Marmot::Discretizations::MaterialSection materialSection( materialName, materialProperties, nMaterialProperties );

    _mp->assignMaterial( materialSection );
  }

  template < int nDim >
  void StrainGradientParticle< nDim >::computePhysicsKernels( const double* dQ,
                                                              double*       fInt,
                                                              double*       dFInt_ddQ,
                                                              double        timeNew,
                                                              double        dT )
  {
    const int nDof = this->_nNodes * nDim;

    VectorD   du        = VectorD::Zero();
    Gradients gradients = Gradients::Zero();

    for ( int B = 0; B < this->_nNodes; B++ ) {
      const Eigen::Map< const VectorD > dQ_B( dQ + nDim * B );
      du += this->_N( B ) * dQ_B;
      gradients += dQ_B * trialGradientsOfNode( B ).transpose();
    }

    evaluateMaterialPoint( du, gradients, timeNew, dT );

    const double density0 = _mp->getDensityUndeformed();
    const double V0       = getVolumeUndeformed();

    VectorD                             v      = _mp->getVelocity();
    VectorD                             a      = _mp->getAcceleration();
    Eigen::Matrix< double, nDim, nDim > da_ddu = Eigen::Matrix< double, nDim, nDim >::Zero();
    Marmot::ContinuumMechanics::TimeIntegration::newmarkBetaIntegration< nDim >( du.data(),
                                                                                 v.data(),
                                                                                 a.data(),
                                                                                 dT,
                                                                                 _newmark_beta,
                                                                                 _newmark_gamma,
                                                                                 da_ddu.data() );
    _mp->setVelocity( v );
    _mp->setAcceleration( a );

    Eigen::Map< Eigen::VectorXd > P( fInt, nDof );
    Eigen::Map< Eigen::MatrixXd > K( dFInt_ddQ, nDof, nDof );

    StiffnessOfNode< nDim, nDim > rowsOfNode;
    for ( int A = 0; A < this->_nNodes; A++ ) {
      const double T_A = this->_T( A );

      P.template segment< nDim >( nDim * A ) += V0 * ( _mp->response.stress * testGradientsOfNode( A ) ) +
                                                density0 * T_A * V0 * a;

      // the rows of the tangent: the stiffness of the node plus its inertia (da_ddu is diagonal)
      rowsOfNode.setZero();
      addStiffnessOfNode( A, rowsOfNode );
      rowsOfNode.df_dIncrement += density0 * T_A * V0 * da_ddu;
      addRowsOfNode( rowsOfNode, A, this->_N, this->_dN_dY, _d2N_dYdY, K );
    }
  }

  template < int nDim >
  void StrainGradientParticle< nDim >::addStiffnessOfNode( int A, StiffnessOfNode< nDim, nDim >& ofNode ) const
  {
    const double          V0  = getVolumeUndeformed();
    const GradientsOfNode g_A = testGradientsOfNode( A );
    const auto&           D   = _mp->tangents.dStress_dGradients;

    for ( int i = 0; i < nDim; i++ )
      for ( int k = 0; k < nDim; k++ ) {
        // d f_Ai / d gamma_kb = V0 g_Aa D_(ia)(kb)
        const Eigen::Matrix< double, 1, nGradients >
          df_dGradients = V0 * g_A.transpose() *
                          D.template block< nGradients, nGradients >( i * nGradients, k * nGradients );
        for ( int l = 0; l < nDim; l++ ) {
          ofNode.gradientBlock( l )( i, k ) += df_dGradients( MaterialPoint::indexOfGradient( l ) );
          for ( int m = 0; m < nDim; m++ )
            ofNode.secondGradientBlock( l * nDim +
                                        m )( i, k ) += df_dGradients( MaterialPoint::indexOfSecondGradient( l, m ) );
        }
      }
  }

  template < int nDim >
  void StrainGradientParticle< nDim >::describeStiffness( StiffnessVisitor& visitor, double timeNew, double dT )
  {
    // what the evaluation changes is put back on return
    const SavedMaterialPoint saved( *_mp );

    // the material point at the current state: a zero increment
    evaluateMaterialPoint( VectorD::Zero(), Gradients::Zero(), timeNew, dT );

    describeStiffnessNodeByNode< nDim, nDim >( visitor,
                                               this->_N,
                                               this->_dN_dY,
                                               _d2N_dYdY,
                                               [&]( int A, StiffnessOfNode< nDim, nDim >& ofNode ) {
                                                 addStiffnessOfNode( A, ofNode );
                                               } );
  }

  template < int nDim >
  void StrainGradientParticle< nDim >::computeDistributedLoad( [[maybe_unused]] int           type,
                                                               [[maybe_unused]] int           surfaceID,
                                                               [[maybe_unused]] const double* load,
                                                               [[maybe_unused]] double*       fExt,
                                                               [[maybe_unused]] double*       dExt_dQ,
                                                               [[maybe_unused]] double        timeNew,
                                                               [[maybe_unused]] double        dT ) const
  {
    throw std::invalid_argument( Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << ": a point particle has no faces for a distributed load" );
  }

  template < int nDim >
  void StrainGradientParticle< nDim >::computeBodyLoad( int                      type,
                                                        const double*            load,
                                                        double*                  fExt,
                                                        [[maybe_unused]] double* dExt_dQ,
                                                        [[maybe_unused]] double  timeNew,
                                                        [[maybe_unused]] double  dT ) const
  {
    switch ( type ) {
    case BodyForce: {
      const double V0 = getVolumeUndeformed();
      for ( int A = 0; A < this->_nNodes; A++ )
        for ( int i = 0; i < nDofPerNodeU; i++ )
          fExt[nDofPerNodeU * A + i] -= this->_T( A ) * load[i] * V0;
      break;
    }
    default:
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": invalid body load type" );
    }
  }

  template < int nDim >
  void StrainGradientParticle< nDim >::computeLumpedInertia( double* mLumped ) const
  {
    const double density0 = _mp->getDensityUndeformed();
    const double V0       = getVolumeUndeformed();

    for ( int A = 0; A < this->_nNodes; A++ )
      for ( int i = 0; i < nDofPerNodeU; i++ )
        mLumped[nDofPerNodeU * A + i] += density0 * this->_T( A ) * V0;
  }

  template < int nDim >
  void StrainGradientParticle< nDim >::computeLumpedMomentum( double* pLumped ) const
  {
    const double  density0 = _mp->getDensityUndeformed();
    const double  V0       = getVolumeUndeformed();
    const VectorD v        = _mp->getVelocity();

    for ( int A = 0; A < this->_nNodes; A++ )
      for ( int i = 0; i < nDofPerNodeU; i++ )
        pLumped[nDofPerNodeU * A + i] += density0 * this->_T( A ) * V0 * v[i];
  }

} // namespace Marmot::Discretizations::Meshfree
