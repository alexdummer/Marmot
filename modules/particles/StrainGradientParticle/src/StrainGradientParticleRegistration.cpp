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
#include "Marmot/MarmotParticleLibrary.h"
#include "Marmot/StrainGradientParticle.h"

namespace {

  using namespace Marmot::Discretizations::Meshfree;

  const static bool StrainGradientParticlePlaneStrainPoint_isRegistered = Marmot::Registry::ParticleFactory::
    registerParticle( "StrainGradient/PlaneStrain/Point",
                      []( int                                                     particleID,
                          const double*                                           centerCoordinates,
                          int                                                     sizeCenterCoordinates,
                          double                                                  volume,
                          const std::string&                                      materialName,
                          const double*                                           materialProperties,
                          int                                                     sizeMaterialProperties,
                          const Marmot::Discretizations::Meshfree::Approximation& approximation )
                        -> Marmot::Discretizations::Meshfree::Particle* {
                        return new StrainGradientParticle< 2 >( particleID,
                                                                centerCoordinates,
                                                                sizeCenterCoordinates,
                                                                volume,
                                                                materialName,
                                                                materialProperties,
                                                                sizeMaterialProperties,
                                                                approximation );
                      } );

  const static bool StrainGradientParticle3DPoint_isRegistered = Marmot::Registry::ParticleFactory::
    registerParticle( "StrainGradient/3D/Point",
                      []( int                                                     particleID,
                          const double*                                           centerCoordinates,
                          int                                                     sizeCenterCoordinates,
                          double                                                  volume,
                          const std::string&                                      materialName,
                          const double*                                           materialProperties,
                          int                                                     sizeMaterialProperties,
                          const Marmot::Discretizations::Meshfree::Approximation& approximation )
                        -> Marmot::Discretizations::Meshfree::Particle* {
                        return new StrainGradientParticle< 3 >( particleID,
                                                                centerCoordinates,
                                                                sizeCenterCoordinates,
                                                                volume,
                                                                materialName,
                                                                materialProperties,
                                                                sizeMaterialProperties,
                                                                approximation );
                      } );

} // namespace
