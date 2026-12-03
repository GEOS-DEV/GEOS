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

namespace geos
{

using namespace dataRepository;

ParticleSubRegionBase::ParticleSubRegionBase( string const & name, Group * const parent ):
  ObjectManagerBase( name, parent ),
  m_constitutiveModels( groupKeyStruct::constitutiveModelsString(), this ),
  m_hasRVectors(),
  m_particleRank(),
  m_particleID(),
  m_particleGroup(),
  m_particleSurfaceFlag(),
  m_particleDamage(),
  m_particleStrengthScale(),
  m_particleCenter(),
  m_particleVelocity(),
  m_particleMaterialDirection(),
  m_particleVolume(),
  m_particleType(),
  m_particleRVectors()
{
  registerGroup( groupKeyStruct::constitutiveModelsString(), &m_constitutiveModels ).
    setSizedFromParent( 1 );

  registerWrapper( viewKeyStruct::particleRankString(), &m_particleRank ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleIDString(), &m_particleID ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleGroupString(), &m_particleGroup ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleSurfaceFlagString(), &m_particleSurfaceFlag ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleDamageString(), &m_particleDamage ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleStrengthScaleString(), &m_particleStrengthScale ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleCenterString(), &m_particleCenter ).
    setPlotLevel( PlotLevel::NOPLOT ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleVelocityString(), &m_particleVelocity ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleMaterialDirectionString(), &m_particleMaterialDirection ).
    setPlotLevel( PlotLevel::LEVEL_1 ).
    reference().resizeDimension< 1 >( 3 );

  registerWrapper( viewKeyStruct::particleVolumeString(), &m_particleVolume ).
    setPlotLevel( PlotLevel::LEVEL_1 );

  registerWrapper( viewKeyStruct::particleRVectorsString(), &m_particleRVectors ).
    setPlotLevel( PlotLevel::NOPLOT ).
    reference().resizeDimension< 1, 2 >( 3, 3 );
}

ParticleSubRegionBase::~ParticleSubRegionBase()
{}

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
  if( indicesToErase.empty() ) return;
  localIndex const newSize = size() - LvArray::integerConversion< localIndex >( indicesToErase.size() );
  array1d< localIndex > source, destination;
  // Compact only survivors after the first hole, retaining their original order.
  auto removed = indicesToErase.begin();
  localIndex const firstHole = *removed;
  for( localIndex row = firstHole; row < size(); ++row )
  {
    if( removed != indicesToErase.end() && row == *removed )
    {
      ++removed;
    }
    else
    {
      destination.emplace_back( firstHole + source.size() );
      source.emplace_back( row );
    }
  }
  forWrappers( [&]( WrapperBase & field )
  {
    if( !field.sizedFromParent() ) return;
    auto const space = field.indexedDataSpace();
    if( space != LvArray::MemorySpace::undefined )
    {
      if( source.empty() ) return;
      parallelDeviceEvents events;
      buffer_unit_type * unused = nullptr;
      localIndex const bytes = field.packByIndex< false >( unused, source, false, true, events );
      if( bytes == 0 ) return;
      array1d< buffer_unit_type > packed;
      bool const device = MpiWrapper::gpuAwareMPI() && space != hostMemorySpace;
      packed.resizeWithoutInitializationOrDestruction( device ? parallelDeviceMemorySpace : hostMemorySpace, bytes );
      if( !device )
      {
        field.copyHostRows( packed.data(), source, true );
        field.copyHostRows( packed.data(), destination, false );
        return;
      }
      auto * output = packed.data();
      field.packByIndex< true >( output, source, false, true, events );
      waitAllDeviceEvents( events );
      buffer_unit_type const * input = packed.data();
      field.unpackByIndex( input, destination, false, true, events, MPI_REPLACE );
      waitAllDeviceEvents( events );
    }
    else
    {
      field.move( hostMemorySpace, true );
      field.erase( indicesToErase );
    }
  } );
  if( MpiWrapper::gpuAwareMPI() ) resizeInResidentSpace( newSize );
  else resize( newSize );
  setActiveParticleIndices();
}

void ParticleSubRegionBase::setActiveParticleIndices()
{
  m_activeParticleIndices.move( LvArray::MemorySpace::host ); // TODO: Is this needed?
  m_activeParticleIndices.clear();
  arrayView1d< int const > const particleRank = m_particleRank.toViewConst();
  particleRank.move( hostMemorySpace, false );
  forAll< serialPolicy >( this->size(), [&, particleRank] GEOS_HOST ( localIndex const p ) // This must be on host since we're dealing with
                                                                                           // a sorted array. Parallelize with atomics?
  {
    if( particleRank[p] == MpiWrapper::commRank( MPI_COMM_GEOS ) )
    {
      m_activeParticleIndices.insert( p );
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
