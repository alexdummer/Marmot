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
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialPoint.h"
#include "Marmot/MarmotMaterialStrainGradientFiniteStrain.h"
#include "Marmot/MarmotMaterialStrainGradientFiniteStrainFactory.h"
#include "Marmot/MarmotStateVarVectorManager.h"
#include <Eigen/Core>
#include <memory>
#include <stdexcept>
#include <string>

namespace Marmot::Discretizations::MaterialPoints {

  /**
   * @class Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint
   * @brief Material point for strain gradient (second gradient) continua, driven by the displacement gradient and the
   * second displacement gradient.
   *
   * @details The material point carries a Marmot::Materials::MaterialStrainGradientFiniteStrain, whose strain energy
   * density @f$ W(\boldsymbol{F}, \boldsymbol{G}) @f$ per unit undeformed volume depends on the deformation gradient
   * @f$ F_{iJ} = \partial x_i/\partial X_J @f$ and on its gradient
   * @f$ G_{iJK} = \partial^2 x_i/\partial X_J \partial X_K @f$. The host (a StrainGradientCell with
   * @f$ C^1 @f$-continuous B-splines, or a StrainGradientParticle with a reproducing kernel approximation of at least
   * quadratic order and @f$ C^1 @f$ kernels) interpolates a displacement increment and its first and second gradients
   * with respect to the intermediate configuration @f$ \boldsymbol{Y} @f$ (the configuration of the last accepted
   * state, in which the shape functions are evaluated),
   * @f[
   *   \Delta F_{iM} = \delta_{iM} + \frac{\partial \Delta u_i}{\partial Y_M}, \qquad
   *   \Delta G_{iMN} = \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N} .
   * @f]
   * With the accepted state @f$ \boldsymbol{F}_n @f$, @f$ \boldsymbol{G}_n @f$, the chain rule gives the total
   * measures
   * @f[
   *   F_{iJ} = \Delta F_{iM}\,F_{n,MJ}, \qquad
   *   G_{iJK} = \Delta G_{iMN}\,F_{n,MJ}\,F_{n,NK} + \Delta F_{iM}\,G_{n,MJK} .
   * @f]
   *
   * **Generalized gradients.** For each displacement component @f$ i @f$, the first and second gradients are
   * collected in a vector of @f$ n_\mathrm{grad} = n_\mathrm{dim} + n_\mathrm{dim}^2 @f$ entries, the first gradient
   * @f$ (\cdot)_{,M} @f$ at index @f$ M @f$ and the second gradient @f$ (\cdot)_{,MN} @f$ at index
   * @f$ n_\mathrm{dim} + M\,n_\mathrm{dim} + N @f$. The total measures
   * @f$ \boldsymbol{h}_i = [F_{iJ};\, G_{iJK}] @f$ depend linearly on the incremental ones
   * @f$ \boldsymbol{\gamma}_i = [\partial \Delta u_i/\partial Y_M;\, \partial^2 \Delta u_i/\partial Y_M\partial Y_N]
   * @f$ through one matrix for all components,
   * @f[
   *   \frac{\partial \boldsymbol{h}_i}{\partial \boldsymbol{\gamma}_k} = \delta_{ik}\,\boldsymbol{B}, \qquad
   *   \boldsymbol{B} = \begin{bmatrix} F_{n,LJ} & 0 \\ G_{n,LJK} & F_{n,LJ}\,F_{n,MK} \end{bmatrix}
   *   \quad \text{(rows } J \text{ and } JK \text{, columns } L \text{ and } LM \text{)} .
   * @f]
   * The material point provides the generalized stress conjugate to @f$ \boldsymbol{\gamma}_i @f$ per unit undeformed
   * volume and its tangent,
   * @f[
   *   \tilde{\boldsymbol{s}}_i = \boldsymbol{B}^\mathsf{T} \begin{bmatrix} P_{iJ} \\ Q_{iJK} \end{bmatrix}, \qquad
   *   \frac{\partial \tilde{\boldsymbol{s}}_i}{\partial \boldsymbol{\gamma}_k}
   *     = \boldsymbol{B}^\mathsf{T}\,
   *       \frac{\partial [P_{iJ};\, Q_{iJK}]}{\partial [F_{kL};\, G_{kLM}]}\, \boldsymbol{B},
   * @f]
   * with the first Piola--Kirchhoff stress @f$ P_{iJ} = \partial W/\partial F_{iJ} @f$ and the double stress
   * @f$ Q_{iJK} = \partial W/\partial G_{iJK} @f$ of the material. The internal virtual work of a host is then
   * @f$ \delta W_\mathrm{int} = V_0\, \tilde{\boldsymbol{s}}_i \cdot \delta\boldsymbol{\gamma}_i @f$, which is linear
   * in the shape function gradients: there is no geometric stiffness, the tangent above is the complete one.
   *
   * The state is stored with three-dimensional tensors for both dimensions. In 2D (plane strain), the in-plane
   * components are driven, and the out-of-plane components stay at @f$ F_{33} = 1 @f$ and zero.
   *
   * **State variables** (see getStateView()): "displacement" (3), "velocity" (3), "acceleration" (3),
   * "delta displacement" (3), "delta deformation gradient" (9, @f$ \Delta\boldsymbol{F} @f$, row-major),
   * "delta second gradient" (27, @f$ \Delta G_{iMN} @f$ at @f$ 9i + 3M + N @f$), "deformation gradient" (9,
   * @f$ \boldsymbol{F}_n @f$), "second deformation gradient" (27, @f$ \boldsymbol{G}_n @f$), "stress" (9, the first
   * Piola--Kirchhoff stress @f$ P_{iJ} @f$), "double stress" (27, @f$ Q_{iJK} @f$), "elastic energy density" (1),
   * followed by the state variables of the material.
   *
   * @tparam nDim Spatial dimension (2: plane strain, 3).
   */
  template < int nDim >
  class StrainGradientMaterialPoint : public Marmot::Discretizations::MaterialPoints::MaterialPoint {

  public:
    /// number of first and second gradients of a scalar field, @f$ n_\mathrm{dim} + n_\mathrm{dim}^2 @f$
    static constexpr int nGradients = nDim + nDim * nDim;

    /// number of generalized gradients of the displacement field
    static constexpr int nGeneralizedGradients = nDim * nGradients;

    using VectorD   = Eigen::Matrix< double, nDim, 1 >;    ///< vector of size nDim
    using MatrixDD  = Eigen::Matrix< double, nDim, nDim >; ///< second-order tensor of size nDim
    using Gradients = Eigen::Matrix< double,
                                     nDim,
                                     nGradients >; ///< first and second gradients of a vector field, one row per
                                                   ///< component
    using GradientsTangent = Eigen::Matrix< double,
                                            nGeneralizedGradients,
                                            nGeneralizedGradients >; ///< tangent with respect to the generalized
                                                                     ///< gradients

    /**
     * @brief Index of a first gradient @f$ (\cdot)_{,M} @f$ in the vector of gradients.
     * @param[in] M Direction.
     * @return The index.
     */
    static constexpr int indexOfGradient( int M ) { return M; }

    /**
     * @brief Index of a second gradient @f$ (\cdot)_{,MN} @f$ in the vector of gradients.
     * @param[in] M First direction.
     * @param[in] N Second direction.
     * @return The index.
     */
    static constexpr int indexOfSecondGradient( int M, int N ) { return nDim + M * nDim + N; }

  protected:
    constexpr static int _nVertices = 1; ///< a material point has a single vertex, its center

    int _mpNumber;                       ///< label of the material point, also passed to the material

    VectorD _x0;                         ///< coordinates in the undeformed configuration @f$ \boldsymbol{X} @f$

    double _vol0;                        ///< volume in the undeformed configuration @f$ V_0 @f$
    double
      _density; ///< mass density in the undeformed configuration, as provided by the material at initializeYourself()

    /// material interface consumed by the material point
    using Material = Marmot::Materials::MaterialStrainGradientFiniteStrain;

    std::unique_ptr< Material > material; ///< the strain gradient material

    /// index of the component @f$ (i, J, K) @f$ of a third-order tensor stored with 27 values
    static constexpr int index3( int i, int J, int K ) { return 9 * i + 3 * J + K; }

    /**
     * @class Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint::MPStateVarManager
     * @brief Named views on the state vector of the material point; the material state follows at the end.
     */
    class MPStateVarManager : public Marmot::Utilities::StateVarVectorManager {

      /// @cond INTERNAL
      // the layout of the state vector (names and lengths)
      inline const static auto layout = makeLayout( {
        { .name = "displacement", .length = 3 },
        { .name = "velocity", .length = 3 },
        { .name = "acceleration", .length = 3 },
        { .name = "delta displacement", .length = 3 },
        { .name = "delta deformation gradient", .length = 9 },
        { .name = "delta second gradient", .length = 27 },
        { .name = "deformation gradient", .length = 9 },
        { .name = "second deformation gradient", .length = 27 },
        { .name = "stress", .length = 9 },
        { .name = "double stress", .length = 27 },
        { .name = "elastic energy density", .length = 1 },
        { .name = "begin of material state", .length = 0 },
      } );
      /// @endcond

    public:
      using Vector3  = Eigen::Map< Eigen::Matrix< double, 3, 1 > >;                  ///< view on a vector
      using Matrix33 = Eigen::Map< Eigen::Matrix< double, 3, 3, Eigen::RowMajor > >; ///< view on a second-order tensor
      using Vector27 = Eigen::Map< Eigen::Matrix< double, 27, 1 > >;                 ///< view on a third-order tensor

      Vector3  u;            ///< total displacement of the last accepted state
      Vector3  v;            ///< velocity
      Vector3  a;            ///< acceleration
      Vector3  du;           ///< displacement increment @f$ \Delta\boldsymbol{u} @f$
      Matrix33 dx_dY;        ///< incremental deformation gradient @f$ \Delta\boldsymbol{F} @f$
      Vector27 d2x_dYdY;     ///< incremental second gradient @f$ \Delta G_{iMN} @f$
      Matrix33 dY_dX;        ///< deformation gradient of the last accepted state @f$ \boldsymbol{F}_n @f$
      Vector27 d2Y_dXdX;     ///< second deformation gradient of the last accepted state @f$ \boldsymbol{G}_n @f$
      Matrix33 stress;       ///< first Piola--Kirchhoff stress @f$ P_{iJ} @f$
      Vector27 doubleStress; ///< double stress @f$ Q_{iJK} @f$
      double&  elasticEnergyDensity;               ///< strain energy density per unit undeformed volume
      Eigen::Map< Eigen::VectorXd > materialState; ///< state variables of the material

      /**
       * @brief Number of state variables of the material point itself (without the material).
       * @return The number of state variables.
       */
      static int getNumberOfRequiredStateVars() { return layout.nRequiredStateVars; };

      /**
       * @brief Maps the views onto a state vector.
       * @param[in] theStateVarVector The state vector.
       * @param[in] nStateVars Its size, including the state variables of the material.
       */
      MPStateVarManager( double* theStateVarVector, int nStateVars )
        : Marmot::Utilities::StateVarVectorManager( theStateVarVector, layout ),
          u( &find( "displacement" ) ),
          v( &find( "velocity" ) ),
          a( &find( "acceleration" ) ),
          du( &find( "delta displacement" ) ),
          dx_dY( &find( "delta deformation gradient" ) ),
          d2x_dYdY( &find( "delta second gradient" ) ),
          dY_dX( &find( "deformation gradient" ) ),
          d2Y_dXdX( &find( "second deformation gradient" ) ),
          stress( &find( "stress" ) ),
          doubleStress( &find( "double stress" ) ),
          elasticEnergyDensity( find( "elastic energy density" ) ),
          materialState( &find( "begin of material state" ), nStateVars - getNumberOfRequiredStateVars() ){};
    };

    std::unique_ptr< MPStateVarManager > state; ///< view on the state vector, set by assignStateVars()

    /**
     * @brief The total deformation measures of the current increment, see the class description.
     * @return @f$ \boldsymbol{F} @f$ and @f$ \boldsymbol{G} @f$.
     */
    Material::Deformation computeDeformation() const;

  public:
    /**
     * @brief Constructs a material point.
     * @param[in] mpNumber Label of the material point.
     * @param[in] vertexCoordinates Coordinates of the material point in the undeformed configuration (nDim values).
     * @param[in] nVertexCoordinates Number of coordinates (not used).
     * @param[in] volume Volume in the undeformed configuration.
     */
    StrainGradientMaterialPoint( int                  mpNumber,
                                 const double*        vertexCoordinates,
                                 [[maybe_unused]] int nVertexCoordinates,
                                 double               volume )
      : _mpNumber( mpNumber ),
        _x0( Eigen::Map< const VectorD >( vertexCoordinates ) ),
        _vol0( volume ),
        _density( 0.0 ){};

    /**
     * @brief Assigns the state vector.
     * @param[in] stateVars The state vector, of size getNumberOfRequiredStateVars().
     * @param[in] nStateVars Its size.
     */
    void assignStateVars( double* stateVars, int nStateVars ) override;

    /**
     * @brief View on a state variable of the material point (see the class description) or, for any other name, of
     * the material.
     * @param[in] stateName Name of the state variable.
     * @return The view.
     */
    Marmot::Utilities::StateView getStateView( const std::string& stateName ) const override;

    /**
     * @brief Shape of the material point.
     * @return "point".
     */
    std::string getMaterialPointShape() const override { return "point"; };

    /**
     * @brief Creates the material from the section.
     * @param[in] section Name and properties of a Marmot::Materials::MaterialStrainGradientFiniteStrain.
     * @throws std::invalid_argument if the material is not registered as a strain gradient material.
     */
    void assignMaterial( const Marmot::Discretizations::MaterialSection& section ) override;

    /**
     * @brief Initializes the state (@f$ \boldsymbol{F}_n = \boldsymbol{I} @f$, @f$ \boldsymbol{G}_n = \boldsymbol{0}
     * @f$, a zero increment) and the material, and asks the material for the density.
     */
    void initializeYourself() override;

    /**
     * @brief Label of the material point.
     * @return The label.
     */
    int getMaterialPointNumber() const override { return _mpNumber; }

    /**
     * @brief Spatial dimension.
     * @return nDim.
     */
    int getDimension() const override { return nDim; }

    /**
     * @brief Number of vertices.
     * @return 1.
     */
    int getNumberOfVertices() const override { return _nVertices; };

    /**
     * @brief Number of state variables of the material point and its material.
     * @return The number of state variables.
     */
    int getNumberOfRequiredStateVars() const override
    {
      return MPStateVarManager::getNumberOfRequiredStateVars() + material->getNumberOfRequiredStateVars();
    };

    /**
     * @brief Volume in the undeformed configuration.
     * @return @f$ V_0 @f$.
     */
    double getVolumeUndeformed() const override { return _vol0; }

    /**
     * @brief Coordinates of the vertex, the center.
     * @param[out] coordinates The coordinates (nDim values).
     */
    void getVertexCoordinates( double* coordinates ) const override { return getCoordinatesAtCenter( coordinates ); };

    /**
     * @brief Coordinates @f$ \boldsymbol{Y} = \boldsymbol{X} + \boldsymbol{u}_n @f$ in the last accepted state.
     * @param[out] coordinates The coordinates (nDim values).
     */
    void getCoordinatesAtCenter( double* coordinates ) const override
    {
      for ( int i = 0; i < nDim; i++ )
        coordinates[i] = _x0( i ) + state->u( i );
    };

    /**
     * @brief Total displacement of the last accepted state.
     * @param[out] displacement The displacement (nDim values).
     */
    void getCenterDisplacement( double* displacement ) const override
    {
      for ( int i = 0; i < nDim; i++ )
        displacement[i] = state->u( i );
    };

    /**
     * @brief Mass density in the undeformed configuration.
     * @return @f$ \rho_0 @f$.
     */
    double getDensityUndeformed() const override { return _density; };

    /**
     * @brief Coordinates in the undeformed configuration.
     * @return @f$ \boldsymbol{X} @f$.
     */
    const VectorD& getCoordinatesUndeformed() const { return _x0; };

    /**
     * @brief Resets the increment: @f$ \Delta\boldsymbol{u} = \boldsymbol{0} @f$,
     * @f$ \Delta\boldsymbol{F} = \boldsymbol{I} @f$, @f$ \Delta\boldsymbol{G} = \boldsymbol{0} @f$.
     * @param[in] timeNew Time at the end of the increment (not used).
     * @param[in] dT Time increment (not used).
     */
    void prepareYourself( double timeNew, double dT ) override;

    /**
     * @brief Evaluates the material for the current increment and fills #response and #tangents, see the class
     * description; stores the stresses and the energy density in the state vector.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void computeYourself( double timeNew, double dT ) override;

    /**
     * @brief Accepts the increment: @f$ \boldsymbol{u}_n \leftarrow \boldsymbol{u}_n + \Delta\boldsymbol{u} @f$,
     * @f$ \boldsymbol{F}_n \leftarrow \boldsymbol{F} @f$, @f$ \boldsymbol{G}_n \leftarrow \boldsymbol{G} @f$. The
     * increment itself is reset by the next prepareYourself().
     */
    void acceptStateAndPosition() override;

    /**
     * @brief Adds to the increment of the current step.
     * @param[in] displacementIncrement @f$ \Delta\boldsymbol{u} @f$.
     * @param[in] displacementGradientsIncrement The gradients @f$ \partial \Delta u_i/\partial Y_M @f$ and
     * @f$ \partial^2 \Delta u_i/\partial Y_M \partial Y_N @f$ in row @f$ i @f$, at indexOfGradient() and
     * indexOfSecondGradient().
     */
    void incrementDeformation( const VectorD& displacementIncrement, const Gradients& displacementGradientsIncrement );

    /**
     * @struct Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint::Response
     * @brief The response of the last computeYourself().
     */
    struct Response {
      /// generalized stress @f$ \tilde{\boldsymbol{s}}_i @f$ (row @f$ i @f$) conjugate to the gradients of the
      /// displacement increment with respect to @f$ \boldsymbol{Y} @f$, per unit undeformed volume
      Gradients stress               = Gradients::Zero();
      double    elasticEnergyDensity = 0.0; ///< strain energy density per unit undeformed volume
    } response;                             ///< the response of the last computeYourself()

    /**
     * @struct Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint::Tangents
     * @brief The tangents of the last computeYourself().
     */
    struct Tangents {
      /// @f$ \partial \tilde{s}_{ia}/\partial \gamma_{kb} @f$ at row @f$ i\,n_\mathrm{grad} + a @f$ and column
      /// @f$ k\,n_\mathrm{grad} + b @f$
      GradientsTangent dStress_dGradients = GradientsTangent::Zero();
    } tangents; ///< the tangents of the last computeYourself()

    /**
     * @brief Incremental deformation gradient @f$ \Delta\boldsymbol{F} = \partial\boldsymbol{x}/\partial\boldsymbol{Y}
     * @f$.
     * @return The nDim x nDim part.
     */
    MatrixDD dx_dY() const { return state->dx_dY.template topLeftCorner< nDim, nDim >(); };

    /**
     * @brief Deformation gradient of the last accepted state
     * @f$ \boldsymbol{F}_n = \partial\boldsymbol{Y}/\partial\boldsymbol{X} @f$.
     * @return The nDim x nDim part.
     */
    MatrixDD dY_dX() const { return state->dY_dX.template topLeftCorner< nDim, nDim >(); };

    /**
     * @brief Velocity.
     * @return The velocity.
     */
    VectorD getVelocity() const { return state->v.template head< nDim >(); };

    /**
     * @brief Acceleration.
     * @return The acceleration.
     */
    VectorD getAcceleration() const { return state->a.template head< nDim >(); };

    /**
     * @brief Sets the velocity.
     * @param[in] velocity The velocity.
     */
    void setVelocity( const VectorD& velocity ) { state->v.template head< nDim >() = velocity; };

    /**
     * @brief Sets the acceleration.
     * @param[in] acceleration The acceleration.
     */
    void setAcceleration( const VectorD& acceleration ) { state->a.template head< nDim >() = acceleration; };

    /**
     * @brief Initial conditions are not supported.
     * @param[in] conditionName Name of the condition.
     * @param[in] value Its values (not used).
     * @throws std::invalid_argument always.
     */
    void setInitialCondition( const std::string& conditionName, [[maybe_unused]] const double* value ) override
    {
      throw std::invalid_argument( Marmot::Utilities::MakeString() << __PRETTY_FUNCTION__ << ": initial condition '"
                                                                   << conditionName << "' is not supported" );
    };
  };

  template < int nDim >
  void StrainGradientMaterialPoint< nDim >::assignStateVars( double* stateVars, int nStateVars )
  {
    state                    = std::make_unique< MPStateVarManager >( stateVars, nStateVars );
    this->_assignedStateVars = { stateVars, nStateVars };
  }

  template < int nDim >
  Marmot::Utilities::StateView StrainGradientMaterialPoint< nDim >::getStateView( const std::string& stateName ) const
  {
    if ( state->contains( stateName ) )
      return state->getStateView( stateName );
    else
      return material->getStateView( stateName, state->materialState.data() );
  }

  template < int nDim >
  void StrainGradientMaterialPoint< nDim >::assignMaterial( const Marmot::Discretizations::MaterialSection& section )
  {
    material = std::unique_ptr< Material >(
      Marmot::Registry::MaterialStrainGradientFiniteStrainFactory::createMaterial( section.materialName,
                                                                                   section.materialProperties,
                                                                                   section.nMaterialProperties,
                                                                                   _mpNumber ) );

    if ( !material )
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": invalid strain gradient material assigned!" );
  }

  template < int nDim >
  void StrainGradientMaterialPoint< nDim >::initializeYourself()
  {
    state->dY_dX.setIdentity();
    state->d2Y_dXdX.setZero();
    this->prepareYourself( 0, 0 );
    material->initializeYourself( state->materialState.data(), static_cast< int >( state->materialState.size() ) );
    // known from the start, so that inertia can be assembled before the first computation
    _density = material->getDensity( state->materialState.data() );
  }

  template < int nDim >
  void StrainGradientMaterialPoint< nDim >::prepareYourself( [[maybe_unused]] double timeNew,
                                                             [[maybe_unused]] double dT )
  {
    state->du.setZero();
    state->dx_dY.setIdentity();
    state->d2x_dYdY.setZero();
  }

  template < int nDim >
  void StrainGradientMaterialPoint< nDim >::incrementDeformation( const VectorD&   displacementIncrement,
                                                                  const Gradients& displacementGradientsIncrement )
  {
    for ( int i = 0; i < nDim; i++ ) {
      state->du( i ) += displacementIncrement( i );
      for ( int M = 0; M < nDim; M++ ) {
        state->dx_dY( i, M ) += displacementGradientsIncrement( i, indexOfGradient( M ) );
        for ( int N = 0; N < nDim; N++ )
          state->d2x_dYdY( index3( i, M, N ) ) += displacementGradientsIncrement( i, indexOfSecondGradient( M, N ) );
      }
    }
  }

  template < int nDim >
  typename StrainGradientMaterialPoint< nDim >::Material::Deformation StrainGradientMaterialPoint<
    nDim >::computeDeformation() const
  {
    const auto& dF  = state->dx_dY;
    const auto& dG  = state->d2x_dYdY;
    const auto& F_n = state->dY_dX;
    const auto& G_n = state->d2Y_dXdX;

    Material::Deformation deformation;

    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ ) {
        double F_iJ = 0.0;
        for ( int M = 0; M < 3; M++ )
          F_iJ += dF( i, M ) * F_n( M, J );
        deformation.F( i, J ) = F_iJ;

        for ( int K = 0; K < 3; K++ ) {
          double G_iJK = 0.0;
          for ( int M = 0; M < 3; M++ ) {
            G_iJK += dF( i, M ) * G_n( index3( M, J, K ) );
            for ( int N = 0; N < 3; N++ )
              G_iJK += dG( index3( i, M, N ) ) * F_n( M, J ) * F_n( N, K );
          }
          deformation.G( i, J, K ) = G_iJK;
        }
      }

    return deformation;
  }

  template < int nDim >
  void StrainGradientMaterialPoint< nDim >::computeYourself( double timeNew, double dT )
  {
    const Material::Deformation   deformation = computeDeformation();
    const Material::TimeIncrement timeIncrement{ timeNew, dT };

    Material::ConstitutiveResponse materialResponse;
    materialResponse.stateVars = state->materialState.data();
    Material::AlgorithmicModuli moduli;

    material->computeStress( materialResponse, moduli, deformation, timeIncrement );

    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ ) {
        state->stress( i, J ) = materialResponse.P( i, J );
        for ( int K = 0; K < 3; K++ )
          state->doubleStress( index3( i, J, K ) ) = materialResponse.Q( i, J, K );
      }
    state->elasticEnergyDensity = materialResponse.elasticEnergyDensity;

    // d [F_iJ; G_iJK] / d [dDeltaU_k/dY_L; d2DeltaU_k/dY_LdY_M] = delta_ik B
    const auto& F_n = state->dY_dX;
    const auto& G_n = state->d2Y_dXdX;

    Eigen::Matrix< double, nGradients, nGradients > B = Eigen::Matrix< double, nGradients, nGradients >::Zero();
    for ( int J = 0; J < nDim; J++ )
      for ( int L = 0; L < nDim; L++ ) {
        B( indexOfGradient( J ), indexOfGradient( L ) ) = F_n( L, J );
        for ( int K = 0; K < nDim; K++ ) {
          B( indexOfSecondGradient( J, K ), indexOfGradient( L ) ) = G_n( index3( L, J, K ) );
          for ( int M = 0; M < nDim; M++ )
            B( indexOfSecondGradient( J, K ), indexOfSecondGradient( L, M ) ) = F_n( L, J ) * F_n( M, K );
        }
      }

    // the stresses [P_iJ; Q_iJK] and their tangent with respect to [F_kL; G_kLM]
    Gradients        s;
    GradientsTangent ds_dh;
    for ( int i = 0; i < nDim; i++ )
      for ( int J = 0; J < nDim; J++ ) {
        s( i, indexOfGradient( J ) ) = materialResponse.P( i, J );
        for ( int K = 0; K < nDim; K++ )
          s( i, indexOfSecondGradient( J, K ) ) = materialResponse.Q( i, J, K );

        for ( int k = 0; k < nDim; k++ )
          for ( int L = 0; L < nDim; L++ ) {
            const int rowP      = i * nGradients + indexOfGradient( J );
            const int colF      = k * nGradients + indexOfGradient( L );
            ds_dh( rowP, colF ) = moduli.dP_dF( i, J, k, L );
            for ( int M = 0; M < nDim; M++ )
              ds_dh( rowP, k * nGradients + indexOfSecondGradient( L, M ) ) = moduli.dP_dG( i, J, k, L, M );

            for ( int K = 0; K < nDim; K++ ) {
              const int rowQ      = i * nGradients + indexOfSecondGradient( J, K );
              ds_dh( rowQ, colF ) = moduli.dQ_dF( i, J, K, k, L );
              for ( int M = 0; M < nDim; M++ )
                ds_dh( rowQ, k * nGradients + indexOfSecondGradient( L, M ) ) = moduli.dQ_dG( i, J, K, k, L, M );
            }
          }
      }

    response.stress               = s * B;
    response.elasticEnergyDensity = materialResponse.elasticEnergyDensity;

    for ( int i = 0; i < nDim; i++ )
      for ( int k = 0; k < nDim; k++ )
        tangents.dStress_dGradients.template block<
          nGradients,
          nGradients >( i * nGradients,
                        k * nGradients ) = B.transpose() *
                                           ds_dh.template block< nGradients, nGradients >( i * nGradients,
                                                                                           k * nGradients ) *
                                           B;
  }

  template < int nDim >
  void StrainGradientMaterialPoint< nDim >::acceptStateAndPosition()
  {
    const Material::Deformation deformation = computeDeformation();

    state->u += state->du;
    for ( int i = 0; i < 3; i++ )
      for ( int J = 0; J < 3; J++ ) {
        state->dY_dX( i, J ) = deformation.F( i, J );
        for ( int K = 0; K < 3; K++ )
          state->d2Y_dXdX( index3( i, J, K ) ) = deformation.G( i, J, K );
      }
  }

} // namespace Marmot::Discretizations::MaterialPoints
