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
#include "Marmot/StrainGradientMaterialPoint.h"

namespace {

  using namespace Marmot::Discretizations::MaterialPoints;

  const static bool StrainGradientMaterialPoint2D_isRegistered = Marmot::Registry::MaterialPointFactory::
    registerMaterialPoint( "StrainGradient/PlaneStrain",
                           []( int           materialPointNumber,
                               const double* vertexCoordinates,
                               int           nVertexCoordinates,
                               double        volume ) -> Marmot::Discretizations::MaterialPoints::MaterialPoint* {
                             return new StrainGradientMaterialPoint< 2 >( materialPointNumber,
                                                                          vertexCoordinates,
                                                                          nVertexCoordinates,
                                                                          volume );
                           } );

  const static bool StrainGradientMaterialPoint3D_isRegistered = Marmot::Registry::MaterialPointFactory::
    registerMaterialPoint( "StrainGradient/3D",
                           []( int           materialPointNumber,
                               const double* vertexCoordinates,
                               int           nVertexCoordinates,
                               double        volume ) -> Marmot::Discretizations::MaterialPoints::MaterialPoint* {
                             return new StrainGradientMaterialPoint< 3 >( materialPointNumber,
                                                                          vertexCoordinates,
                                                                          nVertexCoordinates,
                                                                          volume );
                           } );

} // namespace
