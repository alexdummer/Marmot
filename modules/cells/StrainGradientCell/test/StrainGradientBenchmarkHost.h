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
#include "Marmot/MarmotElementProperty.h"
#include "Marmot/MarmotExceptions.h"
#include "Marmot/MarmotMPMLibrary.h"
#include "Marmot/MarmotMaterialPoint.h"
#include "Marmot/MarmotMeshfreeKernelFunctionBSpline3rdOrderBoxed.h"
#include "Marmot/MarmotMeshfreeReproducingKernelApproximation.h"
#include "Marmot/MarmotParticle.h"
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/MarmotTesting.h"
#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

/* The host of the strain gradient benchmarks: plane strain problems on a rectangular block [0, L] x [0, H], discretized
 * with
 *
 *  - the reproducing kernel particle method (RKPM): StrainGradientParticle with a quadratic reproducing kernel
 *    approximation of cubic B-spline kernels, the particles being the integration points, and
 *  - the material point method on a B-spline grid (MPM): StrainGradientBSplineCell of order 2 and 3 with
 *    StrainGradientMaterialPoint.
 *
 * The (dense, quasi-static) host assembles the kernels of the particles and cells, imposes the essential boundary
 * conditions as linear constraints and solves with Newton's method.
 */

namespace Marmot::Testing::StrainGradientHost {

  using Vec = Eigen::Vector2d;

  struct Material {
    std::string           name;
    std::vector< double > properties;

    // for properties that vary in space (e.g. an imperfection): the properties of the material at a point
    std::function< std::vector< double >( const Vec& ) > propertiesAt = nullptr;

    std::vector< double > at( const Vec& x ) const { return propertiesAt ? propertiesAt( x ) : properties; }
  };

  // STRAINGRADIENTLINEARELASTIC: E, nu, l, rho
  inline Material linearElastic( double E, double nu, double length )
  {
    return { "STRAINGRADIENTLINEARELASTIC", { E, nu, length, 1.0 } };
  }

  // STRAINGRADIENTHYPERELASTICITY: K, G, l, rho, with the moduli of the linearization
  inline Material hyperelastic( double E, double nu, double length )
  {
    return { "STRAINGRADIENTHYPERELASTICITY", { E / ( 3 * ( 1 - 2 * nu ) ), E / ( 2 * ( 1 + nu ) ), length, 1.0 } };
  }

  // STRAINGRADIENTFINITESTRAINVONMISES in its elastic range (a yield stress out of reach): E, nu, yieldStress, HLin,
  // deltaYieldStress, delta, l, rho
  inline Material finiteStrainVonMisesElastic( double E, double nu, double length )
  {
    return { "STRAINGRADIENTFINITESTRAINVONMISES", { E, nu, 1e100, 0.0, 0.0, 0.0, length, 1.0 } };
  }

  // the block [0, L] x [0, H] and its background cells; the grid of the MPM extends beyond x = L by some cells, for
  // material that leaves the block
  struct Block {
    double L, H;
    int    nx, ny;
    int    nxBeyond = 0;
  };

  // Gauss-Legendre rule on [0, 1] (Golub-Welsch)
  struct GaussRule {
    std::vector< double > points, weights;
  };

  inline GaussRule gaussLegendre( int n )
  {
    Eigen::MatrixXd J = Eigen::MatrixXd::Zero( n, n );
    for ( int i = 0; i + 1 < n; i++ )
      J( i, i + 1 ) = J( i + 1, i ) = ( i + 1 ) / std::sqrt( 4.0 * ( i + 1 ) * ( i + 1 ) - 1.0 );
    const Eigen::SelfAdjointEigenSolver< Eigen::MatrixXd > es( J );
    GaussRule                                              rule;
    for ( int i = 0; i < n; i++ ) {
      rule.points.push_back( 0.5 * ( 1 + es.eigenvalues()( i ) ) );
      rule.weights.push_back( std::pow( es.eigenvectors()( 0, i ), 2 ) );
    }
    return rule;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // The discretizations. The dofs are the displacements of the nodes, node by node.
  // ---------------------------------------------------------------------------------------------------------------

  class Discretization {
  public:
    const Block block;

    explicit Discretization( const Block& block ) : block( block ) {}
    virtual ~Discretization() = default;

    virtual std::string name() const                         = 0;
    virtual int         order() const                        = 0; // the polynomials up to this order are reproduced
    virtual bool        integratesPolynomialsExactly() const = 0; // the stiffness of a linear problem is exact then
    virtual int         nNodes() const                       = 0;
    int                 nDof() const { return 2 * nNodes(); }

    // the nodes form a grid: node i + nodeGrid()[0] * j is the i-th node along x and the j-th along y
    virtual std::array< int, 2 > nodeGrid() const = 0;

    // the shape functions of all nodes and their gradients (2 x nNodes) at a point
    virtual void shapeFunctions( const Vec& x, Eigen::VectorXd& N, Eigen::MatrixXd& dN ) const = 0;

    // The linear constraints on the nodal values of a scalar field with which the field (or its derivative normal
    // to the line) vanishes on the line x_direction = coordinate.
    virtual std::vector< Eigen::VectorXd > vanishingOnLine( int    direction,
                                                            double coordinate,
                                                            bool   normalDerivative ) const = 0;

    // internal force and tangent for the displacement increment dQ; returns the elastic energy
    virtual double assemble( const Eigen::VectorXd& dQ, Eigen::VectorXd& P, Eigen::MatrixXd& K ) = 0;

    // adds the nodal forces of a body force per unit undeformed volume
    virtual void addBodyForce( const std::function< Vec( const Vec& ) >& b, Eigen::VectorXd& f ) const = 0;

    // Accepts the state of the converged increment dQ: the material moves, and the dofs of the next increment are the
    // displacements from the accepted configuration (an updated Lagrangian solution).
    virtual void acceptState( const Eigen::VectorXd& dQ ) = 0;

    // the nodes whose shape functions do not reach any material
    virtual std::vector< int > nodesWithoutMaterial() const = 0;

    // The integration points (particles or material points): their position and volume, and the value of a state
    // variable.
    virtual int    nPoints() const                                                        = 0;
    virtual Vec    pointCoordinates( int point ) const                                    = 0;
    virtual double pointVolume( int point ) const                                         = 0;
    virtual double pointValue( int point, const std::string& state, int component ) const = 0;

    // The state of all points. A material with a history updates its state in place with every evaluation: for an
    // increment from an accepted state, the host saves the state and restores it before each assemble().
    virtual std::vector< std::vector< double > > saveState() const                                           = 0;
    virtual void                                 restoreState( const std::vector< std::vector< double > >& ) = 0;

    Vec displacement( const Eigen::VectorXd& q, const Vec& x ) const
    {
      Eigen::VectorXd N;
      Eigen::MatrixXd dN;
      shapeFunctions( x, N, dN );
      return Eigen::Map< const Eigen::MatrixXd >( q.data(), 2, nNodes() ) * N;
    }

    Eigen::Matrix2d displacementGradient( const Eigen::VectorXd& q, const Vec& x ) const
    {
      Eigen::VectorXd N;
      Eigen::MatrixXd dN;
      shapeFunctions( x, N, dN );
      return Eigen::Map< const Eigen::MatrixXd >( q.data(), 2, nNodes() ) * dN.transpose();
    }
  };

  // RKPM: kernels at the vertices of the background cells, particles at the Gauss points of the background cells.
  class RKPM : public Discretization {
    using Kernel = Marmot::Discretizations::Meshfree::KernelFunctionBSpline3rdOrderBoxed;

    static constexpr int nGauss = 3;

    const Material                                                          material;
    std::vector< std::array< double, 2 > >                                  centers;
    std::vector< std::unique_ptr< Kernel > >                                kernels;
    std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > allKernels;
    Marmot::Discretizations::Meshfree::ReproducingKernelApproximation       approximation{ 2, 2 };

    struct Point {
      std::unique_ptr< Marmot::Discretizations::Meshfree::Particle > particle;
      std::vector< double >                                          properties, stateVars;
      std::vector< int >                                             nodes;
    };
    std::vector< Point > points;

    // hands the kernels that cover the particle over to it; the particle evaluates its shape functions
    void assignKernels( Point& point ) const
    {
      Vec x;
      point.particle->getCenterCoordinates( x.data() );
      std::vector< const Marmot::Discretizations::Meshfree::KernelFunction* > covering;
      point.nodes.clear();
      for ( size_t A = 0; A < allKernels.size(); A++ )
        if ( allKernels[A]->isInSupport( x.data() ) ) {
          covering.push_back( allKernels[A] );
          point.nodes.push_back( static_cast< int >( A ) );
        }
      point.particle->assignMeshfreeKernelFunctions( covering );
    }

  public:
    RKPM( const Block& block, const Material& material, double supportPerNodeSpacing = 2.3 )
      : Discretization( block ), material( material )
    {
      const double hx = block.L / block.nx;
      const double hy = block.H / block.ny;
      throwExceptionOnFailure( std::abs( hx - hy ) < 1e-12 * hx, "RKPM: the node spacing must be uniform" );

      for ( int j = 0; j <= block.ny; j++ )
        for ( int i = 0; i <= block.nx; i++ )
          centers.push_back( { i * hx, j * hy } );
      for ( auto& c : centers ) {
        kernels.push_back( std::make_unique< Kernel >( c.data(), 2, supportPerNodeSpacing * hx ) );
        allKernels.push_back( kernels.back().get() );
      }

      const GaussRule gauss = gaussLegendre( nGauss );
      int             label = 1;
      for ( int ey = 0; ey < block.ny; ey++ )
        for ( int ex = 0; ex < block.nx; ex++ )
          for ( int gy = 0; gy < nGauss; gy++ )
            for ( int gx = 0; gx < nGauss; gx++ ) {
              const Vec    x( ( ex + gauss.points[gx] ) * hx, ( ey + gauss.points[gy] ) * hy );
              const double volume = gauss.weights[gx] * gauss.weights[gy] * hx * hy;

              Point point;
              point.properties = this->material.at( x );
              point.particle.reset(
                Marmot::Registry::ParticleFactory::createParticle( "StrainGradient/PlaneStrain/Point",
                                                                   label++,
                                                                   x.data(),
                                                                   2,
                                                                   volume,
                                                                   this->material.name,
                                                                   point.properties.data(),
                                                                   static_cast< int >( point.properties.size() ),
                                                                   approximation ) );
              point.stateVars.assign( point.particle->getNumberOfRequiredStateVars(), 0.0 );
              point.particle->assignStateVars( point.stateVars.data(), static_cast< int >( point.stateVars.size() ) );
              point.particle->initializeYourself();
              assignKernels( point );
              points.push_back( std::move( point ) );
            }
    }

    std::string name() const override { return "RKPM"; }
    int         order() const override { return 2; }
    bool        integratesPolynomialsExactly() const override { return false; } // the shape functions are rational
    int         nNodes() const override { return static_cast< int >( centers.size() ); }

    std::array< int, 2 > nodeGrid() const override { return { block.nx + 1, block.ny + 1 }; }

    void shapeFunctions( const Vec& x, Eigen::VectorXd& N, Eigen::MatrixXd& dN ) const override
    {
      N.setZero( nNodes() );
      dN.setZero( 2, nNodes() );
      approximation.computeShapeFunctionsAndGradients( x.data(), allKernels, N.data(), dN.data() );
    }

    // collocation at the nodes on the line
    std::vector< Eigen::VectorXd > vanishingOnLine( int    direction,
                                                    double coordinate,
                                                    bool   normalDerivative ) const override
    {
      std::vector< Eigen::VectorXd > rows;
      Eigen::VectorXd                N;
      Eigen::MatrixXd                dN;
      for ( const auto& c : centers )
        if ( std::abs( c[direction] - coordinate ) < 1e-10 ) {
          shapeFunctions( Vec( c[0], c[1] ), N, dN );
          rows.push_back( normalDerivative ? Eigen::VectorXd( dN.row( direction ).transpose() ) : N );
        }
      return rows;
    }

    double assemble( const Eigen::VectorXd& dQ, Eigen::VectorXd& P, Eigen::MatrixXd& K ) override
    {
      P.setZero( nDof() );
      K.setZero( nDof(), nDof() );
      double energy = 0;
      for ( auto& point : points ) {
        const int       n = 2 * static_cast< int >( point.nodes.size() );
        Eigen::VectorXd dQe( n );
        for ( int a = 0; a < n; a++ )
          dQe( a ) = dQ( 2 * point.nodes[a / 2] + a % 2 );
        Eigen::VectorXd Pe = Eigen::VectorXd::Zero( n );
        Eigen::MatrixXd Ke = Eigen::MatrixXd::Zero( n, n );
        point.particle->computePhysicsKernels( dQe.data(), Pe.data(), Ke.data(), 1.0, 1.0 );
        for ( int a = 0; a < n; a++ ) {
          P( 2 * point.nodes[a / 2] + a % 2 ) += Pe( a );
          for ( int b = 0; b < n; b++ )
            K( 2 * point.nodes[a / 2] + a % 2, 2 * point.nodes[b / 2] + b % 2 ) += Ke( a, b );
        }
        energy += point.particle->getStateView( "elastic energy density", 0 ).stateLocation[0] *
                  point.particle->getVolumeUndeformed();
      }
      return energy;
    }

    void addBodyForce( const std::function< Vec( const Vec& ) >& b, Eigen::VectorXd& f ) const override
    {
      for ( const auto& point : points ) {
        Vec x;
        point.particle->getCenterCoordinates( x.data() );
        const Vec       load = b( x );
        const int       n    = 2 * static_cast< int >( point.nodes.size() );
        Eigen::VectorXd Pe   = Eigen::VectorXd::Zero( n );
        Eigen::MatrixXd Ke   = Eigen::MatrixXd::Zero( n, n );
        point.particle->computeBodyLoad( point.particle->getSupportedBodyLoadTypes().at( "BODYFORCE" ),
                                         load.data(),
                                         Pe.data(),
                                         Ke.data(),
                                         1.0,
                                         1.0 );
        for ( int a = 0; a < n; a++ )
          f( 2 * point.nodes[a / 2] + a % 2 ) -= Pe( a ); // the particle adds to the residual
      }
    }

    // the kernels are material, too: their centers move with the displacement field
    void acceptState( const Eigen::VectorXd& dQ ) override
    {
      auto moved = centers;
      for ( size_t A = 0; A < centers.size(); A++ ) {
        const Vec u = displacement( dQ, Vec( centers[A][0], centers[A][1] ) );
        moved[A]    = { centers[A][0] + u( 0 ), centers[A][1] + u( 1 ) };
      }
      centers = moved;
      for ( size_t A = 0; A < centers.size(); A++ )
        kernels[A]->moveTo( centers[A].data() );

      for ( auto& point : points ) {
        point.particle->acceptStateAndPosition();
        assignKernels( point );
      }
    }

    std::vector< int > nodesWithoutMaterial() const override { return {}; }

    int nPoints() const override { return static_cast< int >( points.size() ); }

    Vec pointCoordinates( int point ) const override
    {
      Vec x;
      points[point].particle->getCenterCoordinates( x.data() );
      return x;
    }

    double pointVolume( int point ) const override { return points[point].particle->getVolumeUndeformed(); }

    double pointValue( int point, const std::string& state, int component ) const override
    {
      return points[point].particle->getStateView( state, 0 ).stateLocation[component];
    }

    std::vector< std::vector< double > > saveState() const override
    {
      std::vector< std::vector< double > > state;
      for ( const auto& point : points )
        state.push_back( point.stateVars );
      return state;
    }

    // the particles keep the pointer to their state: the values are copied
    void restoreState( const std::vector< std::vector< double > >& state ) override
    {
      for ( size_t i = 0; i < points.size(); i++ )
        std::copy( state[i].begin(), state[i].end(), points[i].stateVars.begin() );
    }
  };

  // MPM: a grid of B-spline cells of order p (the knot spans of a uniform knot vector that extends over the block by
  // p spans on each side), material points at the Gauss points of the cells.
  template < int p >
  class BSplineMPM : public Discretization {
    using Geometry = Marmot::Discretizations::Cells::BSplineCellGeometry< 2, p >;

    const Material material;
    const double   hx, hy;
    const int      ncx;      // cells along x
    const int      nbx, nby; // basis functions per direction

    struct GridCell {
      std::vector< double >                                                  nodes, knots;
      std::vector< int >                                                     globalNodes;
      std::unique_ptr< Marmot::Discretizations::Cells::Cell >                cell;
      const Geometry*                                                        geometry = nullptr;
      std::vector< Marmot::Discretizations::MaterialPoints::MaterialPoint* > materialPoints;
    };
    std::vector< GridCell > cells;

    struct Point {
      std::unique_ptr< Marmot::Discretizations::MaterialPoints::MaterialPoint > materialPoint;
      std::vector< double >                                                     properties, stateVars;
    };
    std::vector< Point > points;

    const GridCell& cellAt( const Vec& x ) const
    {
      const int ex = std::clamp( static_cast< int >( std::floor( x( 0 ) / hx ) ), 0, ncx - 1 );
      const int ey = std::clamp( static_cast< int >( std::floor( x( 1 ) / hy ) ), 0, block.ny - 1 );
      return cells[ex + ncx * ey];
    }

    // sort the material points into the cells
    void assignMaterialPoints()
    {
      for ( auto& c : cells )
        c.materialPoints.clear();
      for ( auto& point : points ) {
        Vec x;
        point.materialPoint->getCoordinatesAtCenter( x.data() );
        const_cast< GridCell& >( cellAt( x ) ).materialPoints.push_back( point.materialPoint.get() );
      }
      for ( auto& c : cells )
        c.cell->assignMaterialPoints( c.materialPoints );
    }

  public:
    BSplineMPM( const Block& block, const Material& material_ )
      : Discretization( block ),
        material( material_ ),
        hx( block.L / block.nx ),
        hy( block.H / block.ny ),
        ncx( block.nx + block.nxBeyond ),
        nbx( ncx + p ),
        nby( block.ny + p )
    {
      const auto knot     = []( int i, double h ) { return ( i - p ) * h; };
      const auto greville = [&]( int i, double h ) {
        double g = 0;
        for ( int k = 1; k <= p; k++ )
          g += knot( i + k, h ) / p;
        return g;
      };

      int label = 1;
      for ( int ey = 0; ey < block.ny; ey++ )
        for ( int ex = 0; ex < ncx; ex++ ) {
          GridCell c;
          for ( int k = 0; k < 2 * p + 2; k++ )
            c.knots.push_back( knot( ex + k, hx ) );
          for ( int k = 0; k < 2 * p + 2; k++ )
            c.knots.push_back( knot( ey + k, hy ) );
          for ( int b = 0; b <= p; b++ )
            for ( int a = 0; a <= p; a++ ) {
              c.nodes.push_back( greville( ex + a, hx ) );
              c.nodes.push_back( greville( ey + b, hy ) );
              c.globalNodes.push_back( ( ex + a ) + nbx * ( ey + b ) );
            }
          cells.push_back( std::move( c ) );
          auto& cell = cells.back();
          cell.cell.reset(
            Marmot::Registry::CellFactory::createBSplineCell( "StrainGradient/BSpline/" + std::to_string( p ),
                                                              label++,
                                                              cell.nodes.data(),
                                                              static_cast< int >( cell.nodes.size() ),
                                                              cell.knots.data(),
                                                              static_cast< int >( cell.knots.size() ) ) );
          cell.geometry = dynamic_cast< const Geometry* >( cell.cell.get() );
          throwExceptionOnFailure( cell.geometry != nullptr, "MPM: the cell is not a B-spline cell" );
        }

      const GaussRule gauss = gaussLegendre( p + 1 );
      label                 = 1;
      for ( int ey = 0; ey < block.ny; ey++ )
        for ( int ex = 0; ex < block.nx; ex++ )
          for ( int gy = 0; gy <= p; gy++ )
            for ( int gx = 0; gx <= p; gx++ ) {
              const Vec    x( ( ex + gauss.points[gx] ) * hx, ( ey + gauss.points[gy] ) * hy );
              const double volume = gauss.weights[gx] * gauss.weights[gy] * hx * hy;

              Point point;
              point.materialPoint.reset(
                Marmot::Registry::MaterialPointFactory::createMaterialPoint( "StrainGradient/PlaneStrain",
                                                                             label++,
                                                                             x.data(),
                                                                             2,
                                                                             volume ) );
              // the material keeps the pointer to the properties of the point
              point.properties = material.at( x );
              point.materialPoint->assignMaterial(
                { material.name, point.properties.data(), static_cast< int >( point.properties.size() ) } );
              point.stateVars.assign( point.materialPoint->getNumberOfRequiredStateVars(), 0.0 );
              point.materialPoint->assignStateVars( point.stateVars.data(),
                                                    static_cast< int >( point.stateVars.size() ) );
              point.materialPoint->initializeYourself();
              points.push_back( std::move( point ) );
            }
      assignMaterialPoints();
    }

    std::string name() const override { return "MPM, B-spline grid of order " + std::to_string( p ); }
    int         order() const override { return p; }
    bool        integratesPolynomialsExactly() const override { return true; }
    int         nNodes() const override { return nbx * nby; }

    std::array< int, 2 > nodeGrid() const override { return { nbx, nby }; }

    void shapeFunctions( const Vec& x, Eigen::VectorXd& N, Eigen::MatrixXd& dN ) const override
    {
      N.setZero( nNodes() );
      dN.setZero( 2, nNodes() );
      const auto& c   = cellAt( x );
      const auto  Ne  = c.geometry->N( x );
      const auto  dNe = c.geometry->dNdX( x );
      for ( size_t a = 0; a < c.globalNodes.size(); a++ ) {
        N( c.globalNodes[a] )      = Ne( a );
        dN.col( c.globalNodes[a] ) = dNe.col( a );
      }
    }

    // The B-splines are tensor products N_i(x) M_j(y): the field vanishes on the line x = const if the weighted sum of
    // the nodal values, sum_i N_i(x) q_ij, vanishes for each j.
    std::vector< Eigen::VectorXd > vanishingOnLine( int    direction,
                                                    double coordinate,
                                                    bool   normalDerivative ) const override
    {
      Vec x( 0.5 * block.L, 0.5 * block.H );
      x( direction ) = coordinate;
      Eigen::VectorXd N;
      Eigen::MatrixXd dN;
      shapeFunctions( x, N, dN );
      const Eigen::VectorXd values = normalDerivative ? Eigen::VectorXd( dN.row( direction ).transpose() ) : N;

      // the univariate values: the sum over the other direction, in which the B-splines are a partition of unity
      const int       n          = direction == 0 ? nbx : nby;
      const int       m          = direction == 0 ? nby : nbx;
      Eigen::VectorXd univariate = Eigen::VectorXd::Zero( n );
      for ( int j = 0; j < nby; j++ )
        for ( int i = 0; i < nbx; i++ )
          univariate( direction == 0 ? i : j ) += values( i + nbx * j );

      std::vector< Eigen::VectorXd > rows;
      for ( int t = 0; t < m; t++ ) {
        Eigen::VectorXd row = Eigen::VectorXd::Zero( nNodes() );
        for ( int s = 0; s < n; s++ )
          row( direction == 0 ? s + nbx * t : t + nbx * s ) = univariate( s );
        rows.push_back( row );
      }
      return rows;
    }

    double assemble( const Eigen::VectorXd& dQ, Eigen::VectorXd& P, Eigen::MatrixXd& K ) override
    {
      P.setZero( nDof() );
      K.setZero( nDof(), nDof() );
      for ( auto& point : points )
        point.materialPoint->prepareYourself( 1.0, 1.0 );

      const int n = 2 * ( p + 1 ) * ( p + 1 );
      for ( auto& c : cells ) {
        if ( c.materialPoints.empty() )
          continue;
        Eigen::VectorXd dQe( n );
        for ( int a = 0; a < n; a++ )
          dQe( a ) = dQ( 2 * c.globalNodes[a / 2] + a % 2 );
        c.cell->interpolateFieldsToMaterialPoints( dQe.data() );
        for ( auto* mp : c.materialPoints )
          mp->computeYourself( 1.0, 1.0 );

        Eigen::VectorXd Pe = Eigen::VectorXd::Zero( n );
        Eigen::MatrixXd Ke = Eigen::MatrixXd::Zero( n, n );
        c.cell->computeMaterialPointKernels( dQe.data(), Pe.data(), Ke.data(), 1.0, 1.0 );
        for ( int a = 0; a < n; a++ ) {
          P( 2 * c.globalNodes[a / 2] + a % 2 ) += Pe( a );
          for ( int b = 0; b < n; b++ )
            K( 2 * c.globalNodes[a / 2] + a % 2, 2 * c.globalNodes[b / 2] + b % 2 ) += Ke( a, b );
        }
      }

      double energy = 0;
      for ( auto& point : points )
        energy += point.materialPoint->getStateView( "elastic energy density" ).stateLocation[0] *
                  point.materialPoint->getVolumeUndeformed();
      return energy;
    }

    void addBodyForce( const std::function< Vec( const Vec& ) >& b, Eigen::VectorXd& f ) const override
    {
      Eigen::VectorXd N;
      Eigen::MatrixXd dN;
      for ( const auto& point : points ) {
        Vec x;
        point.materialPoint->getCoordinatesAtCenter( x.data() );
        shapeFunctions( x, N, dN );
        const Vec load = b( x ) * point.materialPoint->getVolumeUndeformed();
        for ( int A = 0; A < nNodes(); A++ )
          f.segment< 2 >( 2 * A ) += N( A ) * load;
      }
    }

    // the material points move through the grid
    void acceptState( const Eigen::VectorXd& ) override
    {
      for ( auto& point : points )
        point.materialPoint->acceptStateAndPosition();
      assignMaterialPoints();
    }

    std::vector< int > nodesWithoutMaterial() const override
    {
      std::vector< bool > hasMaterial( nNodes(), false );
      for ( const auto& c : cells )
        if ( !c.materialPoints.empty() )
          for ( int A : c.globalNodes )
            hasMaterial[A] = true;
      std::vector< int > nodes;
      for ( int A = 0; A < nNodes(); A++ )
        if ( !hasMaterial[A] )
          nodes.push_back( A );
      return nodes;
    }

    int nPoints() const override { return static_cast< int >( points.size() ); }

    Vec pointCoordinates( int point ) const override
    {
      Vec x;
      points[point].materialPoint->getCoordinatesAtCenter( x.data() );
      return x;
    }

    double pointVolume( int point ) const override { return points[point].materialPoint->getVolumeUndeformed(); }

    double pointValue( int point, const std::string& state, int component ) const override
    {
      return points[point].materialPoint->getStateView( state ).stateLocation[component];
    }

    std::vector< std::vector< double > > saveState() const override
    {
      std::vector< std::vector< double > > state;
      for ( const auto& point : points )
        state.push_back( point.stateVars );
      return state;
    }

    // the material points keep the pointer to their state: the values are copied
    void restoreState( const std::vector< std::vector< double > >& state ) override
    {
      for ( size_t i = 0; i < points.size(); i++ )
        std::copy( state[i].begin(), state[i].end(), points[i].stateVars.begin() );
    }
  };

  struct DiscretizationFactory {
    std::function< std::unique_ptr< Discretization >( const Block&, const Material& ) > create;

    // the background cells across the strip of a one-dimensional problem: the quadratic basis of the RKPM needs three
    // rows of nodes, a B-spline grid is complete with one cell
    int cellsAcrossStrip;
  };

  inline const std::vector< DiscretizationFactory > discretizations = {
    { []( const Block& b, const Material& m ) { return std::make_unique< RKPM >( b, m ); }, 2 },
    { []( const Block& b, const Material& m ) { return std::make_unique< BSplineMPM< 2 > >( b, m ); }, 1 },
    { []( const Block& b, const Material& m ) { return std::make_unique< BSplineMPM< 3 > >( b, m ); }, 1 },
  };

  // ---------------------------------------------------------------------------------------------------------------
  // The host: constraints, loads and the solver
  // ---------------------------------------------------------------------------------------------------------------

  // linear constraints C q = g on the dofs
  struct Constraints {
    std::vector< Eigen::VectorXd > rows;
    std::vector< double >          values;

    void add( const Eigen::VectorXd& row, double value = 0.0 )
    {
      rows.push_back( row );
      values.push_back( value );
    }

    // constraints on the nodal values of one displacement component
    void addOnComponent( int component, const std::vector< Eigen::VectorXd >& nodalRows, double value = 0.0 )
    {
      for ( const auto& nodal : nodalRows ) {
        Eigen::VectorXd row = Eigen::VectorXd::Zero( 2 * nodal.size() );
        for ( int A = 0; A < nodal.size(); A++ )
          row( 2 * A + component ) = nodal( A );
        add( row, value );
      }
    }

    // A displacement component does not depend on the coordinate x_direction: its nodal values are equal along the
    // direction.
    void makeIndependentOf( int direction, int component, const std::array< int, 2 >& nodeGrid )
    {
      const int nNodes = nodeGrid[0] * nodeGrid[1];
      for ( int j = 0; j < nodeGrid[1]; j++ )
        for ( int i = 0; i < nodeGrid[0]; i++ ) {
          if ( ( direction == 0 ? i : j ) == 0 )
            continue;
          const int       A        = i + nodeGrid[0] * j;
          const int       B        = direction == 0 ? A - 1 : A - nodeGrid[0];
          Eigen::VectorXd row      = Eigen::VectorXd::Zero( 2 * nNodes );
          row( 2 * A + component ) = 1.0;
          row( 2 * B + component ) = -1.0;
          add( row );
        }
    }

    // both displacement components of a node vanish
    void fixNodes( const std::vector< int >& nodes, int nNodes )
    {
      for ( int A : nodes )
        for ( int component = 0; component < 2; component++ ) {
          Eigen::VectorXd row      = Eigen::VectorXd::Zero( 2 * nNodes );
          row( 2 * A + component ) = 1.0;
          add( row );
        }
    }

    // a displacement component vanishes everywhere
    void suppressComponent( int component, int nNodes )
    {
      for ( int A = 0; A < nNodes; A++ ) {
        Eigen::VectorXd row      = Eigen::VectorXd::Zero( 2 * nNodes );
        row( 2 * A + component ) = 1.0;
        add( row );
      }
    }
  };

  // the nodal forces of a traction t(x) on the line x_direction = coordinate of the block
  inline void addLineTraction( const Discretization&                     d,
                               int                                       direction,
                               double                                    coordinate,
                               const std::function< Vec( const Vec& ) >& traction,
                               Eigen::VectorXd&                          f )
  {
    const GaussRule gauss  = gaussLegendre( 5 );
    const int       nCells = direction == 0 ? d.block.ny : d.block.nx;
    const double    h      = direction == 0 ? d.block.H / d.block.ny : d.block.L / d.block.nx;
    Eigen::VectorXd N;
    Eigen::MatrixXd dN;
    for ( int e = 0; e < nCells; e++ )
      for ( size_t g = 0; g < gauss.points.size(); g++ ) {
        Vec x;
        x( direction )     = coordinate;
        x( 1 - direction ) = ( e + gauss.points[g] ) * h;
        d.shapeFunctions( x, N, dN );
        const Vec t = traction( x ) * gauss.weights[g] * h;
        for ( int A = 0; A < d.nNodes(); A++ )
          f.segment< 2 >( 2 * A ) += N( A ) * t;
      }
  }

  inline void addPointForce( const Discretization& d, const Vec& x, const Vec& force, Eigen::VectorXd& f )
  {
    Eigen::VectorXd N;
    Eigen::MatrixXd dN;
    d.shapeFunctions( x, N, dN );
    for ( int A = 0; A < d.nNodes(); A++ )
      f.segment< 2 >( 2 * A ) += N( A ) * force;
  }

  struct Solution {
    Eigen::VectorXd q;
    double          energy;
    int             iterations;
  };

  // Newton's method in the null space of the constraints
  inline Solution solve( Discretization& d, const Constraints& constraints, const Eigen::VectorXd& fExt )
  {
    const int       nDof = d.nDof();
    Eigen::MatrixXd C( constraints.rows.size(), nDof );
    Eigen::VectorXd g( constraints.rows.size() );
    for ( size_t r = 0; r < constraints.rows.size(); r++ ) {
      C.row( r ) = constraints.rows[r].transpose();
      g( r )     = constraints.values[r];
    }
    const Eigen::MatrixXd Z = Eigen::FullPivLU< Eigen::MatrixXd >( C ).kernel();

    Solution        solution;
    Eigen::VectorXd P;
    Eigen::MatrixXd K;
    solution.q = C.completeOrthogonalDecomposition().solve( g );

    double reference = 0;
    for ( solution.iterations = 0; solution.iterations < 25; solution.iterations++ ) {
      solution.energy         = d.assemble( solution.q, P, K );
      const Eigen::VectorXd r = Z.transpose() * ( fExt - P );
      reference               = std::max( { reference, r.norm(), ( Z.transpose() * fExt ).norm() } );
      if ( r.norm() <= 1e-9 * reference )
        return solution;
      solution.q += Z * ( Z.transpose() * K * Z ).ldlt().solve( r );
    }
    throw std::runtime_error( d.name() + ": Newton's method did not converge" );
  }

  // collects the failed checks of a benchmark: its table is printed completely before the benchmark fails
  class Checks {
    std::string failures;

  public:
    void require( bool condition, const std::string& message )
    {
      if ( !condition )
        failures += "\n  " + message;
    }

    void throwOnFailure() const { throwExceptionOnFailure( failures.empty(), failures ); }
  };

  // Clapeyron's theorem: the elastic energy of a linear problem is half the work of the loads
  inline bool energyIsHalfTheWorkOfTheLoads( const Solution& solution, const Eigen::VectorXd& f )
  {
    return std::abs( solution.energy - 0.5 * f.dot( solution.q ) ) <= 1e-9 * solution.energy;
  }

  // ---------------------------------------------------------------------------------------------------------------
  // Loading in steps, for materials with a history at small strains: the dofs are the total displacements, and the
  // state of the points at the end of a step is the initial state of the next one (the configuration is not updated).
  //
  // The constraints are proportional to a load factor, C q = lambda g. The load factor is either prescribed
  // (displacement control), or it follows from the prescribed value of a linear function c . q of the dofs (indirect
  // displacement control, e.g. with the relative displacement across a localization zone, which also increases where
  // the load-displacement curve snaps back). With the multipliers mu of the constraints, the equations are
  //
  //   P( q ) + C^T mu = 0,     C q - lambda g = 0,     lambda = value   or   c . q = value,
  //
  // and the load that is conjugate to the load factor is the reaction - mu . g.
  //
  // With softening, the equations have more than one solution, and an iteration that starts too far from the path may
  // converge to another one. A step can therefore be made subject to a criterion in terms of its load factor and its
  // reaction: a converged step that does not meet it is treated like one that has not converged.
  // ---------------------------------------------------------------------------------------------------------------
  class SteppingSolver {
    Discretization&               d;
    Eigen::SparseMatrix< double > C;               // the linearly independent constraints
    Eigen::VectorXd               g;
    const Eigen::VectorXd         controlFunction; // empty for a prescribed load factor
    const double                  tolerance;
    const int                     maxIterations;

    // the accepted state, and the one before with the values of the control (for the predictor)
    Eigen::VectorXd                      x; // q, mu, lambda
    Eigen::VectorXd                      xPrevious;
    double                               value         = 0;
    double                               valuePrevious = 0;
    std::vector< std::vector< double > > state;
    double                               elasticEnergy = 0;
    double                               reference     = 0;
    int                                  nIterations   = 0;

    int nDof() const { return d.nDof(); }
    int nConstraints() const { return static_cast< int >( C.rows() ); }

  public:
    // the criterion of a step, in terms of its load factor and its reaction (none by default)
    std::function< bool( double, double ) > admissible;

    SteppingSolver( Discretization&        discretization,
                    const Constraints&     constraints,
                    const Eigen::VectorXd& controlFunction_ = Eigen::VectorXd(),
                    double                 tolerance_       = 1e-8,
                    int                    maxIterations_   = 12 )
      : d( discretization ),
        controlFunction( controlFunction_ ),
        tolerance( tolerance_ ),
        maxIterations( maxIterations_ ),
        state( discretization.saveState() )
    {
      // a maximal set of linearly independent constraints: the pivot columns of C^T
      Eigen::MatrixXd Ct( nDof(), constraints.rows.size() );
      for ( size_t r = 0; r < constraints.rows.size(); r++ )
        Ct.col( r ) = constraints.rows[r];
      const Eigen::ColPivHouseholderQR< Eigen::MatrixXd > qr( Ct );
      const int                                           rank = static_cast< int >( qr.rank() );

      std::vector< Eigen::Triplet< double > > entries;
      g.resize( rank );
      for ( int k = 0; k < rank; k++ ) {
        const int r = qr.colsPermutation().indices()( k );
        g( k )      = constraints.values[r];
        for ( int i = 0; i < nDof(); i++ )
          if ( Ct( i, r ) != 0. )
            entries.emplace_back( k, i, Ct( i, r ) );
      }
      C.resize( rank, nDof() );
      C.setFromTriplets( entries.begin(), entries.end() );

      x.setZero( nDof() + rank + 1 );
    }

    Eigen::VectorXd q() const { return x.head( nDof() ); }
    double          loadFactor() const { return x( nDof() + nConstraints() ); }
    double          controlValue() const { return value; }
    double          reaction() const { return -x.segment( nDof(), nConstraints() ).dot( g ); }
    double          energy() const { return elasticEnergy; }
    int             iterations() const { return nIterations; }

    // Newton's method for the value of the load factor or of the control function, from the accepted state. Returns
    // false, with the accepted state restored, if it does not converge or if the step is not admissible.
    bool advanceTo( double nextValue )
    {
      const int n = nDof();
      const int m = nConstraints();

      // the predictor continues the last increment: with softening, the material that unloads keeps unloading
      Eigen::VectorXd trial     = x;
      const bool      predicted = xPrevious.size() > 0 && value != valuePrevious;
      if ( predicted )
        trial += ( nextValue - value ) / ( value - valuePrevious ) * ( x - xPrevious );
      Eigen::VectorXd P, residual( n + m + 1 );
      Eigen::MatrixXd K;

      for ( int iteration = 0; iteration <= maxIterations; iteration++ ) {
        d.restoreState( state );
        double trialEnergy = 0;
        try {
          trialEnergy = d.assemble( trial.head( n ), P, K );
        }
        catch ( const Marmot::Utilities::StressUpdateFailed& ) {
          break;
        }

        residual.head( n )       = -( P + C.transpose() * trial.segment( n, m ) );
        residual.segment( n, m ) = trial( n + m ) * g - C * trial.head( n );
        residual( n + m )        = nextValue -
                            ( controlFunction.size() > 0 ? controlFunction.dot( trial.head( n ) ) : trial( n + m ) );
        if ( !residual.allFinite() )
          break;

        // the constraints are linear: they hold for the predictor and after the first iteration
        const double scale = std::max( reference, iteration > 0 ? P.norm() : 0. );
        if ( ( iteration > 0 || predicted ) && residual.head( n ).norm() <= tolerance * scale ) {
          if ( admissible && !admissible( trial( n + m ), -trial.segment( n, m ).dot( g ) ) )
            break;
          reference     = std::max( reference, P.norm() );
          xPrevious     = x;
          valuePrevious = value;
          x             = trial;
          value         = nextValue;
          elasticEnergy = trialEnergy;
          nIterations   = iteration;
          state         = d.saveState();
          return true;
        }

        std::vector< Eigen::Triplet< double > > entries;
        for ( int j = 0; j < n; j++ )
          for ( int i = 0; i < n; i++ )
            if ( K( i, j ) != 0. )
              entries.emplace_back( i, j, K( i, j ) );
        for ( int k = 0; k < C.outerSize(); k++ )
          for ( Eigen::SparseMatrix< double >::InnerIterator it( C, k ); it; ++it ) {
            entries.emplace_back( static_cast< int >( it.col() ), n + static_cast< int >( it.row() ), it.value() );
            entries.emplace_back( n + static_cast< int >( it.row() ), static_cast< int >( it.col() ), it.value() );
          }
        for ( int r = 0; r < m; r++ )
          if ( g( r ) != 0. )
            entries.emplace_back( n + r, n + m, -g( r ) );
        if ( controlFunction.size() > 0 ) {
          for ( int i = 0; i < n; i++ )
            if ( controlFunction( i ) != 0. )
              entries.emplace_back( n + m, i, controlFunction( i ) );
        }
        else
          entries.emplace_back( n + m, n + m, 1. );

        Eigen::SparseMatrix< double > A( n + m + 1, n + m + 1 );
        A.setFromTriplets( entries.begin(), entries.end() );
        const Eigen::SparseLU< Eigen::SparseMatrix< double > > lu( A );
        if ( lu.info() != Eigen::Success )
          break;
        trial += lu.solve( residual );
      }

      d.restoreState( state );
      return false;
    }
  };

  // Loads from the accepted state up to the final value of the load factor or of the control function in steps, or
  // until the function that is called after each step returns false (and so does this function then). The step is
  // halved where Newton's method fails and doubled again after a step that has been accepted.
  inline bool loadInSteps( SteppingSolver&                solver,
                           double                         finalValue,
                           double                         stepSize,
                           const std::function< bool() >& afterStep )
  {
    double value = solver.controlValue();
    double step  = stepSize;
    while ( value < finalValue - 1e-12 * std::abs( finalValue ) ) {
      const double next = std::min( value + step, finalValue );
      if ( solver.advanceTo( next ) ) {
        value = next;
        step  = std::min( 2 * step, stepSize );
        if ( !afterStep() )
          return false;
      }
      else {
        step *= 0.5;
        throwExceptionOnFailure( step > 1e-4 * stepSize, "loading in steps: Newton's method did not converge" );
      }
    }
    return true;
  }

  // a strip of n background cells along the direction, and some across
  inline Block stripBlock( int direction, double L, int n, int nAcross )
  {
    const double h = L / n;
    return direction == 0 ? Block{ L, nAcross * h, n, nAcross } : Block{ nAcross * h, L, nAcross, n };
  }

  inline std::unique_ptr< Discretization > createStrip( const DiscretizationFactory& discretization,
                                                        int                          direction,
                                                        double                       L,
                                                        int                          n,
                                                        const Material&              material )
  {
    return discretization.create( stripBlock( direction, L, n, discretization.cellsAcrossStrip ), material );
  }

  inline Vec pointOnStrip( const Block& block, int direction, double s )
  {
    Vec x( 0.37 * block.L, 0.37 * block.H ); // anywhere across
    x( direction ) = s;
    return x;
  }

  inline const char* problemName( int direction )
  {
    return direction == 0 ? "bar" : "shear layer";
  }

} // namespace Marmot::Testing::StrainGradientHost
