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
#include "Marmot/MarmotBSplineCellGeometry.h"
#include "Marmot/MarmotCell.h"
#include "Marmot/MarmotDofLayoutTools.h"
#include "Marmot/MarmotJournal.h"
#include "Marmot/MarmotMaterialPoint.h"
#include "Marmot/StrainGradientMaterialPoint.h"
#include <Eigen/Dense>
#include <map>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>

namespace Marmot::Discretizations::Cells {

  /**
   * @class Marmot::Discretizations::Cells::StrainGradientBSplineCell
   * @brief B-spline cell (one knot span of a B-spline background grid) for strain gradient (second gradient)
   * continua in the material point method.
   *
   * @details The cell hosts Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint, whose
   * Marmot::Materials::MaterialStrainGradientFiniteStrain has the strain energy density
   * @f$ W(\boldsymbol{F}, \nabla\boldsymbol{F}) @f$. The weak form contains second gradients of the displacement and
   * requires a @f$ C^1 @f$-continuous solution space: B-splines of degree @f$ p \ge 2 @f$ with simple interior knots,
   * which are @f$ C^{p-1} @f$ across the cell boundaries.
   *
   * The dofs @f$ \Delta q_{Bk} @f$ are the displacement increments of the step at the control points. With the shape
   * functions @f$ N_B @f$ evaluated at a material point in the configuration of the grid @f$ \boldsymbol{Y} @f$ (the
   * last accepted state, to which the grid is reset), the material point receives
   * @f[
   *   \Delta u_i = N_B\,\Delta q_{Bi}, \qquad
   *   \frac{\partial \Delta u_i}{\partial Y_M} = \frac{\partial N_B}{\partial Y_M}\,\Delta q_{Bi}, \qquad
   *   \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N}
   *     = \frac{\partial^2 N_B}{\partial Y_M \partial Y_N}\,\Delta q_{Bi},
   * @f]
   * (interpolateFieldsToMaterialPoints()) and returns the generalized stress @f$ \tilde{\boldsymbol{s}}_i @f$ conjugate
   * to the first and second gradients of the increment, per unit undeformed volume, with its tangent (see
   * StrainGradientMaterialPoint). The internal force and its tangent are the sums over the material points
   * @f[
   *   f_{Ai} = \sum_\mathrm{mp} V_0\, \tilde{s}_{ia}\, g_{Aa}, \qquad
   *   K_{AiBk} = \sum_\mathrm{mp} V_0\, g_{Aa}\, \frac{\partial \tilde{s}_{ia}}{\partial \gamma_{kb}}\, g_{Bb},
   *   \qquad \boldsymbol{g}_A = \left[ \frac{\partial N_A}{\partial Y_M};\
   *     \frac{\partial^2 N_A}{\partial Y_M \partial Y_N} \right].
   * @f]
   *
   * The knot vectors are given in physical coordinates, and the geometry map of the grid is the identity (see
   * BSplineCellGeometry), so the parametric derivatives of the B-splines are the gradients.
   *
   * Loads: the body force per undeformed volume ("BODYFORCE"). Tractions and double tractions on the boundary of the
   * body are not provided by the cell.
   *
   * @tparam nDim Spatial dimension (2: plane strain, 3).
   * @tparam order Degree @f$ p @f$ of the B-splines (2 and 3 are registered).
   */
  template < int nDim, int order >
  class StrainGradientBSplineCell : public Marmot::Discretizations::Cells::Cell,
                                    public Marmot::Discretizations::Cells::BSplineCellGeometry< nDim, order > {

  protected:
    using GeometryCell = Marmot::Discretizations::Cells::BSplineCellGeometry< nDim, order >; ///< the geometry

    static constexpr int nNodes = GeometryCell::nNodes; ///< number of control points of the cell

    /// Supported body loads.
    enum BodyLoadTypes {
      BodyForce, ///< body force per undeformed volume
    };

    /// node fields: name, dimension and number of nodes
    static inline const std::map< std::string, std::pair< int, int > > _fields = {
      { "displacement", { nDim, nNodes } },
    };

    /// names of the supported body loads
    static inline const std::unordered_map< std::string, int > _supportedBodyLoadTypes = { { "BODYFORCE", BodyForce } };

    /// names of the supported distributed loads: none
    static inline const std::unordered_map< std::string, int > _supportedDistributedLoadTypes = {};

    static constexpr int nDofPerNodeU   = nDim;                  ///< dofs per node of the displacement field
    static constexpr int sizeLoadVector = nNodes * nDofPerNodeU; ///< number of dofs of the cell

    /// the consumed material point type
    using MaterialPoint = Marmot::Discretizations::MaterialPoints::StrainGradientMaterialPoint< nDim >;

    static constexpr int nGradients = MaterialPoint::nGradients; ///< number of first and second gradients of a field

    using XiSized = typename GeometryCell::XiSized;              ///< parametric coordinates

    const int _cellLabel;                                        ///< label of the cell

    /// A hosted material point with the shape functions at its position.
    struct MaterialPointLocation {
      MaterialPoint*                              materialPoint; ///< the material point
      XiSized                                     xi;            ///< its parametric coordinates in the cell
      Eigen::Matrix< double, 1, nNodes >          N;             ///< shape functions @f$ N_A @f$
      Eigen::Matrix< double, nGradients, nNodes > gradients;     ///< first and second gradients @f$ g_{Aa} @f$ (row
                                                                 ///< @f$ a @f$, column @f$ A @f$), ordered as in
                                                                 ///< StrainGradientMaterialPoint
    };

    std::vector< MaterialPointLocation > _materialPointLocations; ///< the currently hosted material points

  public:
    /**
     * @brief Constructs the cell.
     * @param[in] cellLabel Label of the cell.
     * @param[in] nodeCoordinates Control point coordinates, point by point; mapped, not copied.
     * @param[in] sizeNodeCoordinates Size of @p nodeCoordinates.
     * @param[in] knotVectors Knot vectors (@f$ 2p+2 @f$ knots per direction, direction by direction), in physical
     * coordinates.
     * @param[in] sizeKnotVectors Size of @p knotVectors.
     */
    StrainGradientBSplineCell( int           cellLabel,
                               const double* nodeCoordinates,
                               int           sizeNodeCoordinates,
                               const double* knotVectors,
                               int           sizeKnotVectors )
      : GeometryCell( nodeCoordinates, sizeNodeCoordinates, knotVectors, sizeKnotVectors ), _cellLabel( cellLabel ){};

    /**
     * @brief Fields of each node.
     * @return "displacement" for every node.
     */
    const std::vector< std::vector< std::string > >& getNodeFields() const override
    {
      static const std::vector< std::vector< std::string > >
        nodeFields = Marmot::Discretizations::Elements::makeNodeFieldLayout( _fields );
      return nodeFields;
    }

    /**
     * @brief Permutation from the field-wise (blocked) to the node-wise dof layout.
     * @return The permutation pattern (the identity for a single field).
     */
    const std::vector< int >& getDofIndicesPermutationPattern() const override
    {
      static const std::vector< int >
        permutationPattern = Marmot::Discretizations::Elements::makeBlockedLayoutPermutationPattern( getNodeFields(),
                                                                                                     _fields );
      return permutationPattern;
    }

    /**
     * @brief Supported body loads.
     * @return "BODYFORCE".
     */
    const std::unordered_map< std::string, int >& getSupportedBodyLoadTypes() const override
    {
      return _supportedBodyLoadTypes;
    }

    /**
     * @brief Supported distributed loads.
     * @return None.
     */
    const std::unordered_map< std::string, int >& getSupportedDistributedLoadTypes() const override
    {
      return _supportedDistributedLoadTypes;
    }

    /**
     * @brief Number of control points.
     * @return @f$ (p+1)^{n_\mathrm{dim}} @f$.
     */
    int getNNodes() const override { return nNodes; }

    /**
     * @brief Number of dofs.
     * @return nDim per control point.
     */
    int getNDofPerCell() const override { return sizeLoadVector; }

    /**
     * @brief Shape name for output.
     * @return The shape of the geometry (empty for cubic cells).
     */
    std::string getCellShape() const override { return GeometryCell::getElementShape(); }

    /**
     * @brief Knot span test.
     * @param[in] coordinates Point coordinates (nDim values).
     * @return Whether the point is inside the knot span (half-open).
     */
    bool isCoordinateInCell( const double* coordinates ) const override
    {
      return GeometryCell::isCoordinateInCell( coordinates );
    }

    /**
     * @brief Bounding box of the cell, the knot span.
     * @param[out] boundingBoxMin Lower corner (nDim values).
     * @param[out] boundingBoxMax Upper corner (nDim values).
     */
    void getBoundingBox( double* boundingBoxMin, double* boundingBoxMax ) const override
    {
      GeometryCell::getBoundingBox( boundingBoxMin, boundingBoxMax );
    }

    /**
     * @brief Assigns the material points that are currently in the cell and evaluates the shape functions with their
     * first and second gradients at their positions.
     * @param[in] materialPoints The material points.
     * @throws std::invalid_argument if a material point is not a StrainGradientMaterialPoint of this dimension.
     */
    void assignMaterialPoints(
      const std::vector< Marmot::Discretizations::MaterialPoints::MaterialPoint* >& materialPoints ) override;

    /**
     * @brief Passes the displacement increment with its first and second gradients to the material points.
     * @param[in] dQ Displacement increments of the control points (node-wise, nDim values per node).
     */
    void interpolateFieldsToMaterialPoints( const double* dQ ) const override;

    /**
     * @brief Internal force and tangent from the generalized stresses of the (already computed) material points, see
     * the class description.
     * @param[in] dQ Displacement increments of the control points (not used).
     * @param[in,out] fInt Internal force vector, the contribution is added.
     * @param[in,out] dfInt_dQ Tangent (column-major, nDof x nDof), the contribution is added.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void computeMaterialPointKernels( const double* dQ,
                                      double*       fInt,
                                      double*       dfInt_dQ,
                                      double        timeNew,
                                      double        dT ) const override;

    /**
     * @brief Lumped mass, the row sums of the consistent mass matrix.
     * @param[out] I Lumped mass vector (nDof values).
     */
    void computeLumpedInertia( double* I ) override;

    /**
     * @brief Consistent mass matrix @f$ M_{AiBi} = \sum_\mathrm{mp} N_A\,N_B\,\rho_0\,V_0 @f$.
     * @param[out] I Mass matrix (column-major, nDof x nDof).
     */
    void computeConsistentInertia( double* I ) override;

    /**
     * @brief Body load: @f$ f_{Ai} \mathrel{-}= \sum_\mathrm{mp} N_A\,b_i\,V_0 @f$ with a body force
     * @f$ \boldsymbol{b} @f$ per undeformed volume; no tangent.
     * @param[in] type The body load type (BodyForce).
     * @param[in] load The body force (nDim values).
     * @param[in,out] fExt Load vector, the contribution is added.
     * @param[in,out] dfExt_dQ Tangent (not modified).
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     * @throws std::invalid_argument for an unsupported type.
     */
    void computeBodyLoad( int type, const double* load, double* fExt, double* dfExt_dQ, double timeNew, double dT )
      const override;

    /**
     * @brief Not available: the cell provides no distributed loads.
     * @param[in] type The load type.
     * @param[in] surfaceID The surface.
     * @param[in] materialPointNumber The loaded material point.
     * @param[in] load The load.
     * @param[in,out] fExt Load vector.
     * @param[in,out] dExt_dQ Tangent.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     * @throws std::invalid_argument always.
     */
    void computeDistributedLoad( int           type,
                                 int           surfaceID,
                                 int           materialPointNumber,
                                 const double* load,
                                 double*       fExt,
                                 double*       dExt_dQ,
                                 double        timeNew,
                                 double        dT ) const override;

    /**
     * @brief Shape functions at a point of the cell.
     * @param[out] vec @f$ N_A @f$ (nNodes values).
     * @param[in] coordinates The point (nDim values).
     */
    void getInterpolationVector( double* vec, const double* coordinates ) const override;
  };

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::assignMaterialPoints(
    const std::vector< Marmot::Discretizations::MaterialPoints::MaterialPoint* >& materialPoints )
  {
    _materialPointLocations.clear();

    XiSized coordsMP;

    for ( auto& mp : materialPoints ) {

      auto sgMp = dynamic_cast< MaterialPoint* >( mp );
      if ( !sgMp )
        throw std::invalid_argument( Marmot::Utilities::MakeString()
                                     << __PRETTY_FUNCTION__ << ": material point " << mp->getMaterialPointNumber()
                                     << " is not a StrainGradientMaterialPoint" );

      mp->getCoordinatesAtCenter( coordsMP.data() );
      const XiSized xi = GeometryCell::findReferenceCoordinate( coordsMP );

      // the second gradients of the geometry are ordered as the ones of the material point: row M * nDim + N
      Eigen::Matrix< double, nGradients, nNodes > gradients;
      gradients.template topRows< nDim >()           = GeometryCell::dNdX( xi );
      gradients.template bottomRows< nDim * nDim >() = GeometryCell::d2NdX2( xi );

      _materialPointLocations.push_back( {
        .materialPoint = sgMp,
        .xi            = xi,
        .N             = GeometryCell::N( xi ),
        .gradients     = gradients,
      } );
    }
  }

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::interpolateFieldsToMaterialPoints( const double* dQ ) const
  {
    // column A: the increment of node A
    const Eigen::Map< const Eigen::Matrix< double, nDim, nNodes > > dQU( dQ );

    for ( const auto& mpl : _materialPointLocations ) {
      const typename MaterialPoint::VectorD   du        = dQU * mpl.N.transpose();
      const typename MaterialPoint::Gradients gradients = dQU * mpl.gradients.transpose();

      mpl.materialPoint->incrementDeformation( du, gradients );
    }
  }

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::computeMaterialPointKernels( [[maybe_unused]] const double* dQ,
                                                                              double*                        fInt,
                                                                              double*                        dfInt_dQ,
                                                                              [[maybe_unused]] double        timeNew,
                                                                              [[maybe_unused]] double        dT ) const
  {
    // column A: the force of node A
    Eigen::Map< Eigen::Matrix< double, nDim, nNodes > > f( fInt );
    Eigen::Map< Eigen::MatrixXd >                       K( dfInt_dQ, sizeLoadVector, sizeLoadVector );

    // dynamic storage: fixed-size temporaries of the size of the cell are too large for the stack
    Eigen::MatrixXd Dg( nGradients, nNodes );
    Eigen::MatrixXd gDg( nNodes, nNodes );

    for ( const auto& mpl : _materialPointLocations ) {

      const auto&  mp = mpl.materialPoint;
      const auto&  g  = mpl.gradients;
      const double V0 = mp->getVolumeUndeformed();
      const auto&  D  = mp->tangents.dStress_dGradients;

      f.noalias() += V0 * mp->response.stress * g;

      // K_(Ai)(Bk) = V0 g_Aa D_(ia)(kb) g_Bb
      for ( int i = 0; i < nDim; i++ )
        for ( int k = 0; k < nDim; k++ ) {
          Dg.noalias()  = D.template block< nGradients, nGradients >( i * nGradients, k * nGradients ) * g;
          gDg.noalias() = g.transpose() * Dg;
          for ( int B = 0; B < nNodes; B++ )
            for ( int A = 0; A < nNodes; A++ )
              K( A * nDim + i, B * nDim + k ) += V0 * gDg( A, B );
        }
    }
  }

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::computeConsistentInertia( double* I )
  {
    Eigen::Map< Eigen::MatrixXd > M( I, sizeLoadVector, sizeLoadVector );
    M.setZero();

    for ( const auto& mpl : _materialPointLocations ) {
      const double m = mpl.materialPoint->getDensityUndeformed() * mpl.materialPoint->getVolumeUndeformed();
      for ( int A = 0; A < nNodes; A++ )
        for ( int B = 0; B < nNodes; B++ )
          for ( int i = 0; i < nDim; i++ )
            M( A * nDim + i, B * nDim + i ) += mpl.N( A ) * mpl.N( B ) * m;
    }
  }

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::computeLumpedInertia( double* I )
  {
    Eigen::Map< Eigen::VectorXd > lumped( I, sizeLoadVector );
    lumped.setZero();

    // the row sums of the consistent mass matrix, by the partition of unity of the shape functions
    for ( const auto& mpl : _materialPointLocations ) {
      const double m = mpl.materialPoint->getDensityUndeformed() * mpl.materialPoint->getVolumeUndeformed();
      for ( int A = 0; A < nNodes; A++ )
        for ( int i = 0; i < nDim; i++ )
          lumped( A * nDim + i ) += mpl.N( A ) * m;
    }
  }

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::computeBodyLoad( int                      type,
                                                                  const double*            load,
                                                                  double*                  fExt,
                                                                  [[maybe_unused]] double* dfExt_dQ,
                                                                  [[maybe_unused]] double  timeNew,
                                                                  [[maybe_unused]] double  dT ) const
  {
    switch ( type ) {

    case BodyForce: {
      Eigen::Map< Eigen::Matrix< double, nDim, nNodes > >       f( fExt );
      const Eigen::Map< const typename MaterialPoint::VectorD > b( load );

      for ( const auto& mpl : _materialPointLocations )
        f.noalias() -= mpl.materialPoint->getVolumeUndeformed() * b * mpl.N;
      break;
    }
    default: {
      throw std::invalid_argument( Marmot::Utilities::MakeString()
                                   << __PRETTY_FUNCTION__ << ": invalid BodyLoadType specified" );
    }
    }
  }

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::computeDistributedLoad( [[maybe_unused]] int type,
                                                                         [[maybe_unused]] int surfaceID,
                                                                         [[maybe_unused]] int materialPointNumber,
                                                                         [[maybe_unused]] const double* load,
                                                                         [[maybe_unused]] double*       fExt,
                                                                         [[maybe_unused]] double*       dExt_dQ,
                                                                         [[maybe_unused]] double        timeNew,
                                                                         [[maybe_unused]] double        dT ) const
  {
    throw std::invalid_argument( Marmot::Utilities::MakeString()
                                 << __PRETTY_FUNCTION__ << ": the cell provides no distributed loads" );
  }

  template < int nDim, int order >
  void StrainGradientBSplineCell< nDim, order >::getInterpolationVector( double* vec, const double* coordinates ) const
  {
    const XiSized xi = GeometryCell::findReferenceCoordinate( Eigen::Map< const XiSized >( coordinates ) );

    Eigen::Map< Eigen::Matrix< double, 1, nNodes > > interpolationVector( vec );
    interpolationVector = GeometryCell::N( xi );
  }

  /**
   * @class Marmot::Discretizations::Cells::StrainGradientMixedBSplineCell
   * @brief Mixed displacement / volumetric strain / mean stress B-spline cell for strain gradient continua in the
   * material point method, free of volumetric locking.
   *
   * @details Under (nearly) isochoric deformation, e.g. in the plastic flow of von Mises plasticity, the
   * displacement formulation of StrainGradientBSplineCell locks: the quadratic and cubic B-splines cannot represent
   * the many divergence-free fields the constraint requires. The mixed cell replaces the volumetric part of the
   * displacement increment and of its gradient by an independent field, the volumetric strain increment
   * @f$ \bar\theta @f$, which a Lagrange multiplier, the mean stress @f$ p @f$, ties to the divergence
   * @f$ \theta = \partial\Delta u_k/\partial Y_k @f$ of the displacement increment. Both are interpolated by the
   * @f$ C^0 @f$ multilinear functions @f$ L_v @f$ of the knot span, with values at its @f$ 2^{n_\mathrm{dim}} @f$
   * vertices; displacement and volumetric strain form an isogeometric Taylor--Hood pair.
   *
   * The material points receive the modified gradients of the displacement increment
   * @f[
   *   \frac{\partial \Delta u_i}{\partial Y_M} + \frac{\delta_{iM}}{n_\mathrm{dim}}\,(\bar\theta - \theta), \qquad
   *   \frac{\partial^2 \Delta u_i}{\partial Y_M \partial Y_N}
   *     + \frac{\delta_{iM}}{n_\mathrm{dim}}\,(\bar\theta_{,N} - \theta_{,N}),
   * @f]
   * so that the divergence of the increment is @f$ \bar\theta @f$ and its gradient @f$ \nabla\bar\theta @f$, while the
   * deviatoric parts are those of the displacement (a B-bar of the strain and of its gradient, applied to the increment
   * of the step). In plane strain the split acts in the plane, and the out-of-plane strain stays zero. With the
   * generalized gradients @f$ \bar{\boldsymbol\gamma}(\Delta\boldsymbol q, \bar{\boldsymbol\theta}) @f$ of a material
   * point and its generalized stress @f$ \tilde{\boldsymbol s} @f$, the cell evaluates the stationarity conditions of
   * @f[
   *   \sum_\mathrm{mp} V_0\, W(\bar{\boldsymbol\gamma})
   *   + \sum_v p_v \Big( \sum_\mathrm{mp} V_0\, L_v\, \theta - M_v\, \bar\theta_v \Big), \qquad
   *   M_v = \sum_\mathrm{mp} V_0\, L_v,
   * @f]
   * i.e. the internal forces
   * @f[
   *   f_{Ak} = \sum_\mathrm{mp} V_0 \left( \tilde{\boldsymbol s} \cdot \frac{\partial\bar{\boldsymbol\gamma}}
   *            {\partial \Delta q_{Ak}} + \hat p\, \frac{\partial N_A}{\partial Y_k} \right),\quad
   *   f_v^{\bar\theta} = \sum_\mathrm{mp} V_0 \left( \tilde{\boldsymbol s} \cdot
   *            \frac{\partial\bar{\boldsymbol\gamma}}{\partial\bar\theta_v} - L_v\, p_v \right),\quad
   *   f_v^{p} = \sum_\mathrm{mp} V_0\, L_v\, (\theta - \bar\theta_v),
   * @f]
   * with @f$ \hat p = L_v\,p_v @f$, and their symmetric tangent. The coupling of @f$ \bar\theta @f$ and @f$ p @f$ is
   * lumped to the vertices (@f$ M_v @f$): eliminating @f$ p @f$ and @f$ \bar\theta @f$ from the assembled system gives
   * @f$ \bar\theta_v = \sum V_0 L_v \theta / M_v @f$, the B-bar method with the volumetric strain projected to the
   * vertices of the grid. The projection is global, and the cell evaluates it in this mixed form, without the
   * material points of its neighbours. At convergence, @f$ p_v @f$ is the mean stress projected to the vertex.
   *
   * The system is symmetric but indefinite (the mean stress block is zero) and needs a solver that pivots. The
   * volumetric strain and the mean stress have no mass: the cell is meant for implicit, quasi-static analyses.
   *
   * Layout: the vertex values are stored at the control points with the local indices 0 and 1 in each direction,
   * which are the vertex control points of the neighbouring cells too (control point @f$ i @f$ of the grid carries
   * the values of vertex @f$ i @f$). The cell's dofs are blocked by field: the displacement increments (node-wise),
   * the mean stress and the volumetric strain increment, each in the order of the vertex nodes. All three are values
   * of the step: the host may reset them with the grid.
   *
   * @tparam nDim Spatial dimension (2: plane strain, 3).
   * @tparam order Degree @f$ p @f$ of the B-splines (2 and 3 are registered).
   */
  template < int nDim, int order >
  class StrainGradientMixedBSplineCell : public StrainGradientBSplineCell< nDim, order > {

    using Base          = StrainGradientBSplineCell< nDim, order >; ///< the displacement cell
    using GeometryCell  = typename Base::GeometryCell;              ///< the geometry
    using MaterialPoint = typename Base::MaterialPoint;             ///< the consumed material point type

    static constexpr int nNodes     = Base::nNodes;                 ///< number of control points of the cell
    static constexpr int nGradients = Base::nGradients;             ///< number of first and second gradients of a field
    static constexpr int nVertices  = 1 << nDim;                    ///< number of vertices of the knot span

    static constexpr int bsU            = nNodes * nDim;            ///< size of the displacement block
    static constexpr int idxMeanStress  = bsU;                      ///< first index of the mean stress block
    static constexpr int idxVolumetric  = bsU + nVertices;          ///< first index of the volumetric strain block
    static constexpr int sizeLoadVector = bsU + 2 * nVertices;      ///< number of dofs of the cell
    static constexpr int nGeneralized   = nDim * nGradients;        ///< generalized gradients of a material point

    /// node fields: name, dimension and number of nodes (in the order of the blocks)
    static inline const std::map< std::string, std::pair< int, int > > _mixedFields = {
      { "displacement", { nDim, nNodes } },
      { "mean stress", { 1, nVertices } },
      { "volumetric strain", { 1, nVertices } },
    };

    /// whether control point @p A of the cell carries vertex values (local index 0 or 1 in each direction)
    static constexpr bool isVertexNode( int A )
    {
      for ( int d = 0; d < nDim; d++, A /= order + 1 )
        if ( A % ( order + 1 ) > 1 )
          return false;
      return true;
    }

    /// lower corner and size of the knot span
    Eigen::Matrix< double, nDim, 1 > _spanLower, _spanSize;

    /// The multilinear vertex functions @f$ L_v @f$ (vertex @f$ v = \sum_d i_d 2^d @f$) at a point of the knot span,
    /// and their gradients (row @f$ N @f$).
    void vertexFunctions( const typename Base::XiSized&             xi,
                          Eigen::Matrix< double, 1, nVertices >&    L,
                          Eigen::Matrix< double, nDim, nVertices >& dL_dY ) const;

    /**
     * @brief The generalized gradients @f$ \bar\gamma_{ia} @f$ (row @f$ i\,n_\mathrm{grad} + a @f$) of a material
     * point as a linear function of the displacement and volumetric strain dofs of the cell.
     * @param[in] mpl The material point location.
     * @param[out] L The vertex functions at the material point.
     * @return The Jacobian @f$ \partial\bar{\boldsymbol\gamma}/\partial\boldsymbol q @f$ (all dofs of the cell; the
     * columns of the mean stress are zero).
     */
    Eigen::MatrixXd generalizedGradientsOperator( const typename Base::MaterialPointLocation& mpl,
                                                  Eigen::Matrix< double, 1, nVertices >&      L ) const;

  public:
    /**
     * @brief Constructs the cell.
     * @param[in] cellLabel Label of the cell.
     * @param[in] nodeCoordinates Control point coordinates, point by point; mapped, not copied.
     * @param[in] sizeNodeCoordinates Size of @p nodeCoordinates.
     * @param[in] knotVectors Knot vectors (@f$ 2p+2 @f$ knots per direction, direction by direction), in physical
     * coordinates.
     * @param[in] sizeKnotVectors Size of @p knotVectors.
     */
    StrainGradientMixedBSplineCell( int           cellLabel,
                                    const double* nodeCoordinates,
                                    int           sizeNodeCoordinates,
                                    const double* knotVectors,
                                    int           sizeKnotVectors )
      : Base( cellLabel, nodeCoordinates, sizeNodeCoordinates, knotVectors, sizeKnotVectors )
    {
      Eigen::Matrix< double, nDim, 1 > upper;
      GeometryCell::getBoundingBox( _spanLower.data(), upper.data() );
      _spanSize = upper - _spanLower;
    };

    /**
     * @brief Fields of each node.
     * @return "displacement" for every node, and "mean stress" and "volumetric strain" for the vertex nodes.
     */
    const std::vector< std::vector< std::string > >& getNodeFields() const override
    {
      static const std::vector< std::vector< std::string > > nodeFields = []() {
        std::vector< std::vector< std::string > > fields( nNodes, { "displacement" } );
        for ( int A = 0; A < nNodes; A++ )
          if ( isVertexNode( A ) )
            fields[A] = { "displacement", "mean stress", "volumetric strain" };
        return fields;
      }();
      return nodeFields;
    }

    /**
     * @brief Permutation from the node-wise to the field-wise (blocked) dof layout of the cell.
     * @return The permutation pattern.
     */
    const std::vector< int >& getDofIndicesPermutationPattern() const override
    {
      static const std::vector< int >
        permutationPattern = Marmot::Discretizations::Elements::makeBlockedLayoutPermutationPattern( getNodeFields(),
                                                                                                     _mixedFields );
      return permutationPattern;
    }

    /**
     * @brief Number of dofs.
     * @return nDim per control point and two per vertex.
     */
    int getNDofPerCell() const override { return sizeLoadVector; }

    /**
     * @brief Passes the displacement increment with its modified first and second gradients to the material points.
     * @param[in] dQ The dofs of the cell (blocked).
     */
    void interpolateFieldsToMaterialPoints( const double* dQ ) const override;

    /**
     * @brief Internal forces and tangent of the mixed formulation, see the class description.
     * @param[in] dQ The dofs of the cell (blocked).
     * @param[in,out] fInt Internal force vector, the contribution is added.
     * @param[in,out] dfInt_dQ Tangent (column-major, nDof x nDof), the contribution is added.
     * @param[in] timeNew Time at the end of the increment.
     * @param[in] dT Time increment.
     */
    void computeMaterialPointKernels( const double* dQ,
                                      double*       fInt,
                                      double*       dfInt_dQ,
                                      double        timeNew,
                                      double        dT ) const override;

    /**
     * @brief Lumped mass of the displacement dofs; the volumetric strain and the mean stress have no mass.
     * @param[out] I Lumped mass vector (nDof values).
     */
    void computeLumpedInertia( double* I ) override;

    /**
     * @brief Consistent mass matrix of the displacement dofs; the volumetric strain and the mean stress have no mass.
     * @param[out] I Mass matrix (column-major, nDof x nDof).
     */
    void computeConsistentInertia( double* I ) override;
  };

  template < int nDim, int order >
  void StrainGradientMixedBSplineCell< nDim, order >::vertexFunctions(
    const typename Base::XiSized&             xi,
    Eigen::Matrix< double, 1, nVertices >&    L,
    Eigen::Matrix< double, nDim, nVertices >& dL_dY ) const
  {
    const Eigen::Matrix< double, nDim, 1 > t = ( xi - _spanLower ).cwiseQuotient( _spanSize );

    for ( int v = 0; v < nVertices; v++ ) {
      L( v ) = 1.0;
      dL_dY.col( v ).setOnes();
      for ( int d = 0; d < nDim; d++ ) {
        const bool   upper = ( v >> d ) & 1;
        const double f     = upper ? t( d ) : 1.0 - t( d );
        const double df    = ( upper ? 1.0 : -1.0 ) / _spanSize( d );
        L( v ) *= f;
        for ( int N = 0; N < nDim; N++ )
          dL_dY( N, v ) *= N == d ? df : f;
      }
    }
  }

  template < int nDim, int order >
  Eigen::MatrixXd StrainGradientMixedBSplineCell< nDim, order >::generalizedGradientsOperator(
    const typename Base::MaterialPointLocation& mpl,
    Eigen::Matrix< double, 1, nVertices >&      L ) const
  {
    Eigen::Matrix< double, nDim, nVertices > dL_dY;
    vertexFunctions( mpl.xi, L, dL_dY );

    const auto& g = mpl.gradients;

    Eigen::MatrixXd J = Eigen::MatrixXd::Zero( nGeneralized, sizeLoadVector );
    for ( int i = 0; i < nDim; i++ ) {
      // the gradients of the displacement increment
      for ( int A = 0; A < nNodes; A++ )
        J.block< nGradients, 1 >( i * nGradients, A * nDim + i ) = g.col( A );

      // the volumetric part: theta replaced by theta_bar, and its gradient by the gradient of theta_bar
      const int rowF = i * nGradients + MaterialPoint::indexOfGradient( i );
      for ( int A = 0; A < nNodes; A++ )
        for ( int k = 0; k < nDim; k++ )
          J( rowF, A * nDim + k ) -= g( MaterialPoint::indexOfGradient( k ), A ) / nDim;
      J.block< 1, nVertices >( rowF, idxVolumetric ) += L / nDim;

      for ( int N = 0; N < nDim; N++ ) {
        const int rowG = i * nGradients + MaterialPoint::indexOfSecondGradient( i, N );
        for ( int A = 0; A < nNodes; A++ )
          for ( int k = 0; k < nDim; k++ )
            J( rowG, A * nDim + k ) -= g( MaterialPoint::indexOfSecondGradient( k, N ), A ) / nDim;
        J.block< 1, nVertices >( rowG, idxVolumetric ) += dL_dY.row( N ) / nDim;
      }
    }
    return J;
  }

  template < int nDim, int order >
  void StrainGradientMixedBSplineCell< nDim, order >::interpolateFieldsToMaterialPoints( const double* dQ ) const
  {
    const Eigen::Map< const Eigen::Matrix< double, nDim, nNodes > > dQU( dQ );
    const Eigen::Map< const Eigen::VectorXd >                       q( dQ, sizeLoadVector );

    Eigen::Matrix< double, 1, nVertices > L;
    for ( const auto& mpl : this->_materialPointLocations ) {
      const Eigen::VectorXd gamma = generalizedGradientsOperator( mpl, L ) * q;

      typename MaterialPoint::Gradients gradients;
      for ( int i = 0; i < nDim; i++ )
        gradients.row( i ) = gamma.segment< nGradients >( i * nGradients ).transpose();

      mpl.materialPoint->incrementDeformation( dQU * mpl.N.transpose(), gradients );
    }
  }

  template < int nDim, int order >
  void StrainGradientMixedBSplineCell< nDim, order >::computeMaterialPointKernels( const double*           dQ,
                                                                                   double*                 fInt,
                                                                                   double*                 dfInt_dQ,
                                                                                   [[maybe_unused]] double timeNew,
                                                                                   [[maybe_unused]] double dT ) const
  {
    const Eigen::Map< const Eigen::VectorXd > q( dQ, sizeLoadVector );
    Eigen::Map< Eigen::VectorXd >             f( fInt, sizeLoadVector );
    Eigen::Map< Eigen::MatrixXd >             K( dfInt_dQ, sizeLoadVector, sizeLoadVector );

    const auto p        = q.segment< nVertices >( idxMeanStress );
    const auto thetaBar = q.segment< nVertices >( idxVolumetric );

    Eigen::Matrix< double, 1, nVertices > L;
    Eigen::VectorXd                       s( nGeneralized );
    Eigen::RowVectorXd                    divergence( bsU ); // d theta / d q_Ak
    Eigen::MatrixXd                       DJ( nGeneralized, sizeLoadVector );

    for ( const auto& mpl : this->_materialPointLocations ) {

      const auto&           mp = mpl.materialPoint;
      const double          V0 = mp->getVolumeUndeformed();
      const Eigen::MatrixXd J  = generalizedGradientsOperator( mpl, L );

      for ( int i = 0; i < nDim; i++ )
        s.segment< nGradients >( i * nGradients ) = mp->response.stress.row( i ).transpose();

      // the material point: W(gamma_bar)
      f.noalias() += V0 * J.transpose() * s;
      DJ.noalias() = mp->tangents.dStress_dGradients * J;
      K.noalias() += V0 * J.transpose() * DJ;

      // the constraint: p_v ( V0 L_v theta - V0 L_v theta_bar_v ), lumped
      for ( int A = 0; A < nNodes; A++ )
        for ( int k = 0; k < nDim; k++ )
          divergence( A * nDim + k ) = mpl.gradients( MaterialPoint::indexOfGradient( k ), A );
      const double theta = ( divergence * q.head< bsU >() ).value();
      const double pHat  = ( L * p ).value(); // the mean stress at the material point

      f.head< bsU >() += V0 * pHat * divergence.transpose();
      f.segment< nVertices >( idxMeanStress ) += V0 * L.transpose().cwiseProduct(
                                                        Eigen::Matrix< double, nVertices, 1 >::Constant( theta ) -
                                                        thetaBar );
      f.segment< nVertices >( idxVolumetric ) -= V0 * L.transpose().cwiseProduct( p );

      K.block< bsU, nVertices >( 0, idxMeanStress ).noalias() += V0 * divergence.transpose() * L;
      K.block< nVertices, bsU >( idxMeanStress, 0 ).noalias() += V0 * L.transpose() * divergence;
      for ( int v = 0; v < nVertices; v++ ) {
        K( idxMeanStress + v, idxVolumetric + v ) -= V0 * L( v );
        K( idxVolumetric + v, idxMeanStress + v ) -= V0 * L( v );
      }
    }
  }

  template < int nDim, int order >
  void StrainGradientMixedBSplineCell< nDim, order >::computeConsistentInertia( double* I )
  {
    Eigen::Map< Eigen::MatrixXd > M( I, sizeLoadVector, sizeLoadVector );
    M.setZero();
    Eigen::MatrixXd MU( bsU, bsU );
    Base::computeConsistentInertia( MU.data() );
    M.topLeftCorner( bsU, bsU ) = MU;
  }

  template < int nDim, int order >
  void StrainGradientMixedBSplineCell< nDim, order >::computeLumpedInertia( double* I )
  {
    Eigen::Map< Eigen::VectorXd > lumped( I, sizeLoadVector );
    lumped.setZero();
    Base::computeLumpedInertia( I );
  }

} // namespace Marmot::Discretizations::Cells
