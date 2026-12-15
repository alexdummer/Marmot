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
#include "Marmot/MarmotMPMLibrary.h"
#include "Marmot/StrainGradientCell.h"

namespace {
  using namespace Marmot::Discretizations::Cells;

  const static bool StrainGradientBSpline2D_2_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/2",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientBSplineCell< 2, 2 >( cellID,
                                                                         nodeCoordinates,
                                                                         sizeNodeCoordinates,
                                                                         knotVectors,
                                                                         sizeKnotVectors );
                         } );

  const static bool StrainGradientBSpline2D_3_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/3",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientBSplineCell< 2, 3 >( cellID,
                                                                         nodeCoordinates,
                                                                         sizeNodeCoordinates,
                                                                         knotVectors,
                                                                         sizeKnotVectors );
                         } );

  const static bool StrainGradientBSpline3D_2_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/3D/2",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientBSplineCell< 3, 2 >( cellID,
                                                                         nodeCoordinates,
                                                                         sizeNodeCoordinates,
                                                                         knotVectors,
                                                                         sizeKnotVectors );
                         } );

  const static bool StrainGradientBSpline3D_3_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/3D/3",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientBSplineCell< 3, 3 >( cellID,
                                                                         nodeCoordinates,
                                                                         sizeNodeCoordinates,
                                                                         knotVectors,
                                                                         sizeKnotVectors );
                         } );

  const static bool StrainGradientMixedBSpline2D_2_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/2/Mixed",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientMixedBSplineCell< 2, 2 >( cellID,
                                                                              nodeCoordinates,
                                                                              sizeNodeCoordinates,
                                                                              knotVectors,
                                                                              sizeKnotVectors );
                         } );

  const static bool StrainGradientMixedBSpline2D_3_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/3/Mixed",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientMixedBSplineCell< 2, 3 >( cellID,
                                                                              nodeCoordinates,
                                                                              sizeNodeCoordinates,
                                                                              knotVectors,
                                                                              sizeKnotVectors );
                         } );

  const static bool StrainGradientMixedBSpline3D_2_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/3D/2/Mixed",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientMixedBSplineCell< 3, 2 >( cellID,
                                                                              nodeCoordinates,
                                                                              sizeNodeCoordinates,
                                                                              knotVectors,
                                                                              sizeKnotVectors );
                         } );

  const static bool StrainGradientMixedBSpline3D_3_isRegistered = Marmot::Registry::CellFactory::
    registerBSplineCell( "StrainGradient/BSpline/3D/3/Mixed",
                         []( int           cellID,
                             const double* nodeCoordinates,
                             int           sizeNodeCoordinates,
                             const double* knotVectors,
                             int           sizeKnotVectors ) -> Marmot::Discretizations::Cells::Cell* {
                           return new StrainGradientMixedBSplineCell< 3, 3 >( cellID,
                                                                              nodeCoordinates,
                                                                              sizeNodeCoordinates,
                                                                              knotVectors,
                                                                              sizeKnotVectors );
                         } );

} // namespace
