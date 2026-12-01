/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2024 TotalEnergies
 * Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2023-2024 Chevron
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file ParticleSubRegionBase.cpp
 */

#include "ParticleSubRegionBase.hpp"
#include "physicsSolvers/solidMechanics/MPMSolverFields.hpp"

// CC: TODO check if this is needed
#include "physicsSolvers/solidMechanics/MPMSolverFields.hpp"

namespace geos
{

using namespace dataRepository;

ParticleSubRegionBase::ParticleSubRegionBase( string const & name, Group * const parent ):
  ObjectManagerBase( name, parent ),
  m_constitutiveModels( groupKeyStruct::constitutiveModelsString(), this ),
  m_particleType(),
  m_particleRank(),
  m_particleID(),
  m_particleGroup(),
  m_particleColor(),
  m_particleSurfaceFlag(),
  m_particleDamage(),
  m_particlePorosity(),
  m_particleTemperature(),
  m_particleTemperatureRate(),
  m_particleStrengthScale(),
  m_particleCrackTipDistance(),
  m_particleCenter(),
  m_particleVelocity(),
  m_particleMaterialDirection(),
  m_particleVolume(),
  m_particleGeometryCurrent(),
  m_particleSurfaceNormal(),
  m_particleSurfacePosition(),
  m_particleSurfaceTraction()
{
  registerGroup( groupKeyStruct::constitutiveModelsString(), &m_constitutiveModels ).
    setSizedFromParent( 1 );

  // Register the same schema on every rank, including empty partitions.
  registerWrapper<array1d<integer>>(particleGeometry::shapeKey()).
    setSizedFromParent(1).setPlotLevel(PlotLevel::LEVEL_1);
  registerWrapper<array3d<real64>>(particleGeometry::vectorsKey()).
    setSizedFromParent(1).setPlotLevel(PlotLevel::NOPLOT).
    reference().resizeDimension<1,2>(3,3);

  registerWrapper( viewKeyStruct::particleRankString(), &m_particleRank ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleIDString(), &m_particleID ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleGroupString(), &m_particleGroup ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleColorString(), &m_particleColor ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleSurfaceFlagString(), &m_particleSurfaceFlag ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleDamageString(), &m_particleDamage ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particlePorosityString(), &m_particlePorosity ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleTemperatureString(), &m_particleTemperature ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleTemperatureRateString(), &m_particleTemperatureRate ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleStrengthScaleString(), &m_particleStrengthScale ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleCrackTipDistanceString(), &m_particleCrackTipDistance ).
    setPlotLevel( PlotLevel::LEVEL_1 );   

  registerWrapper( viewKeyStruct::particleCenterString(), &m_particleCenter ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleVelocityString(), &m_particleVelocity ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleMaterialDirectionString(), &m_particleMaterialDirection ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1, 2 >( 3, 3 );

  registerWrapper( viewKeyStruct::particleVolumeString(), &m_particleVolume ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleGeometryCurrentString(), &m_particleGeometryCurrent ).
    setPlotLevel( PlotLevel::NOPLOT ).
    reference().resizeDimension< 1, 2 >( 3, 3 );

  registerWrapper( viewKeyStruct::particleReferenceSurfaceAreaVectorString(), &m_particleReferenceSurfaceAreaVector ).
    setPlotLevel( PlotLevel::LEVEL_1 ).reference().resizeDimension< 1 >( 3 );
  registerWrapper( viewKeyStruct::particleSurfaceAreaVectorString(), &m_particleSurfaceAreaVector ).
    setPlotLevel( PlotLevel::LEVEL_1 ).reference().resizeDimension< 1 >( 3 );
  registerWrapper( viewKeyStruct::particleConvectionCoefficientString(), &m_particleConvectionCoefficient ).
    setPlotLevel( PlotLevel::LEVEL_1 );
  registerWrapper( viewKeyStruct::particleSurfacePressureTagString(), &m_particleSurfacePressureTag ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleSurfaceNormalString(), &m_particleSurfaceNormal ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleSurfacePositionString(), &m_particleSurfacePosition ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleSurfaceTractionString(), &m_particleSurfaceTraction ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleCZTagString(), &m_particleCZTag ).
    setPlotLevel( PlotLevel::LEVEL_1 );
}

ParticleSubRegionBase::~ParticleSubRegionBase()
{}

ParticleSubRegionBase::GeometryView ParticleSubRegionBase::geometryViewOnHost()
{
  getWrapperBase(particleGeometry::shapeKey()).move(LvArray::MemorySpace::host,false);
  getWrapperBase(particleGeometry::vectorsKey()).move(LvArray::MemorySpace::host,false);
  getWrapperBase(particleGeometry::currentKey()).move(LvArray::MemorySpace::host,true);
  return {getParticleGeometryShape(),
          getReference<array3d<real64>>(particleGeometry::vectorsKey()).toViewConst(),
          getParticleGeometryCurrent()};
}

unsigned int ParticleSubRegionBase::particlePack( buffer_type & buffer,
                                                  arrayView1d< localIndex > const & localIndices,
                                                  bool doPack ) const
{
  // Declarations
  parallelDeviceEvents events; // I have no idea what this thing is
  unsigned int packedSize = 0;

  // Pack particle fields
  if( !doPack ) // doPack == false, so we're just getting the size
  {
    packedSize += this->packSize( localIndices, 0, false, events );
  }
  else // doPack == true, perform the pack
  {
    buffer_unit_type * bufferPtr = buffer.data();
    packedSize += this->pack( bufferPtr, localIndices, 0, false, events );
  }

  return packedSize;
}

void ParticleSubRegionBase::particleUnpack( buffer_type & buffer,
                                            int const & startingIndex,
                                            int const & numberOfIncomingParticles )
{
  // Declarations
  parallelDeviceEvents events; // I have no idea what this thing is
  const buffer_unit_type * receiveBufferPtr = buffer.data(); // needed for const cast

  // Get the indices we're overwriting during unpack.
  // Before unpacking, those indices should contain junk/default data created when subRegion.resize() was called.
  array1d< localIndex > indices( numberOfIncomingParticles );
  for( int i=0; i<numberOfIncomingParticles; i++ )
  {
    indices[i] = startingIndex + i;
  }

  // Unpack
  this->unpack( receiveBufferPtr, indices, 0, false, events );
}

void ParticleSubRegionBase::erase( std::set< localIndex > const & indicesToErase )
{
  if( indicesToErase.size() > 0 )
  {
    // The new subregion size
    int newSize = (this->size()) - indicesToErase.size();

    // Call ObjectManagerBase::eraseObject
    this->eraseObject( indicesToErase );

    // Decrease the size of this subregion
    this->resize( newSize );

    // Reconstruct the list of non-ghost indices
    this->setActiveParticleIndices();
  }
}

void ParticleSubRegionBase::setActiveParticleIndices()
{
  m_activeParticleIndices.move( LvArray::MemorySpace::host, true ); // TODO: Is this needed?
  m_activeParticleIndices.clear();

  m_inactiveParticleIndices.move( LvArray::MemorySpace::host, true ); // TODO: Is this needed?
  m_inactiveParticleIndices.clear();

  arrayView1d< int const > const particleRank = m_particleRank.toViewConst();
  arrayView1d< int const > const particleDeleteFlag = this->getField< fields::mpm::particleDeleteFlag >();

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );

  // Must be on serial because it requires insertion into SortedArray
  // To parallelize we would need to first count active and inactive particles initialize arrays then go back and add them with atomics
  // Two step approach
  forAll< serialPolicy >( this->size(), [&, particleRank, particleDeleteFlag] GEOS_HOST ( localIndex const p )
    {
      if( particleRank[p] == rank && particleDeleteFlag[p] != 1 )
      {
        m_activeParticleIndices.insert( p );
      }
      else
      {
        m_inactiveParticleIndices.insert( p );
      }
    } );
}

void ParticleSubRegionBase::updateMaps()
{
  arrayView1d< globalIndex > const localToGlobalMap = m_localToGlobalMap;
  arrayView1d< globalIndex const > const particleID = m_particleID;
  forAll< serialPolicy >( this->size(), [=] GEOS_HOST ( localIndex const p ) // TODO: must be on host because constructGlobalToLocalMap has
                                                                             // to be on host?
    {
      localToGlobalMap[p] = particleID[p];
    } );
  this->constructGlobalToLocalMap();
}

} /* namespace geos */
