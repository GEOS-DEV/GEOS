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

#include "ParticleFieldExchange.hpp"
#include "NeighborExchange.hpp"
#include "mesh/ParticleSubRegionBase.hpp"

#include <deque>
#include <map>

namespace geos
{
namespace
{
using dataRepository::WrapperBase;

struct FieldPacket
{
  WrapperBase & field;
  LvArray::MemorySpace space;
  bool dense;
  array1d< buffer_unit_type > data;

  FieldPacket( WrapperBase & wrapper, LvArray::MemorySpace resident, localIndex bytes ):
    field( wrapper ),
    space( MpiWrapper::gpuAwareMPI() && resident == parallelDeviceMemorySpace ? resident : hostMemorySpace ),
    dense( resident != LvArray::MemorySpace::undefined )
  {
    data.resizeWithoutInitializationOrDestruction( space, bytes );
  }

  void transfer( arrayView1d< localIndex const > const & indices, bool pack, parallelDeviceEvents & events )
  {
    if( data.empty() ) return;
    bool const device = MpiWrapper::gpuAwareMPI() && space != hostMemorySpace;
    auto * ptr = data.data();
    if( dense && !device )
    {
      field.copyHostRows( ptr, indices, pack );
    }
    else if( pack )
    {
      if( !device ) field.move( hostMemorySpace, false );
      localIndex const bytes = field.packByIndex< true >( ptr, indices, false, device, events );
      GEOS_ERROR_IF_NE( bytes, data.size() );
    }
    else
    {
      if( !device ) field.move( hostMemorySpace, true );
      buffer_unit_type const * input = ptr;
      localIndex const bytes = field.unpackByIndex( input, indices, false, device, events, MPI_REPLACE );
      GEOS_ERROR_IF_NE( bytes, data.size() );
    }
  }
};

localIndex packedSize( WrapperBase const & field, arrayView1d< localIndex const > const & indices,
                       bool dense, parallelDeviceEvents & events )
{
  buffer_unit_type * unused = nullptr;
  if( !dense ) field.move( hostMemorySpace, false );
  return field.packByIndex< false >( unused, indices, false, dense, events );
}

template< typename T >
void append( array1d< buffer_unit_type > & directory, T const & value )
{
  buffer_unit_type * ptr = nullptr;
  localIndex const start = directory.size();
  directory.resize( start + bufferOps::Pack< false >( ptr, value ) );
  ptr = directory.data() + start;
  bufferOps::Pack< true >( ptr, value );
}
}

void exchangeParticleFields( ParticleSubRegionBase & particles, stdVector< NeighborCommunicator > & neighbors,
                             MPI_iCommData & comm, stdVector< array1d< localIndex > > const & sendIndices,
                             stdVector< int > const & starts, stdVector< int > const & counts )
{
  int const n = LvArray::integerConversion< int >( neighbors.size() );
  if( n == 0 ) return;

  string_array names;
  particles.forWrappers( [&]( WrapperBase const & field ){ names.emplace_back( field.getName() ); } );
  auto const fields = particles.getWrappersForPacking( names );
  stdVector< array1d< buffer_unit_type > > directories( n ), incomingDirectories;
  stdVector< std::deque< FieldPacket > > outgoing( n ), incoming( n );
  parallelDeviceEvents events;

  // Pack before a growing partition invalidates its source views. Describe fields by name
  // so a receiving rank can choose its own memory space and handle empty neighbor lists.
  for( int i = 0; i < n; ++i )
  {
    auto const indices = sendIndices[i].toViewConst();
    append( directories[i], indices.size() );
    if( indices.empty() ) continue;
    for( WrapperBase const * source : fields )
    {
      auto & field = particles.getWrapperBase( source->getName() );
      auto const space = field.indexedDataSpace();
      localIndex const bytes = packedSize( field, indices, space != LvArray::MemorySpace::undefined, events );
      append( directories[i], field.getName() );
      append( directories[i], bytes );
      append( directories[i], static_cast< int >( space ) );
      outgoing[i].emplace_back( field, space, bytes );
      outgoing[i].back().transfer( indices, true, events );
    }
  }
  waitAllDeviceEvents( events );
  exchangeNeighborArrays( neighbors, comm, [&]( int i ) -> auto const & { return directories[i]; }, incomingDirectories );

  bool const initiallyEmpty = particles.size() == 0;
  localIndex const newSize = starts.back() + counts.back();
  if( newSize > particles.size() )
  {
    if( MpiWrapper::gpuAwareMPI() ) particles.resizeInResidentSpace( newSize );
    else particles.resize( newSize );
  }

  stdVector< array1d< localIndex > > receiveIndices( n );
  std::map< string, LvArray::MemorySpace > initialSpaces;
  stdVector< MPI_Request > requests;
  int const tag = comm.commID();
  for( int i = 0; i < n; ++i )
  {
    auto & indices = receiveIndices[i];
    indices.resize( counts[i] );
    for( localIndex j = 0; j < indices.size(); ++j ) indices[j] = starts[i] + j;

    buffer_unit_type const * ptr = incomingDirectories[i].data();
    buffer_unit_type const * const end = ptr + incomingDirectories[i].size();
    localIndex receivedRows;
    bufferOps::Unpack( ptr, receivedRows );
    GEOS_ERROR_IF_NE( receivedRows, indices.size() );
    while( ptr < end )
    {
      string name;
      localIndex bytes;
      int sourceSpaceValue;
      bufferOps::Unpack( ptr, name );
      bufferOps::Unpack( ptr, bytes );
      bufferOps::Unpack( ptr, sourceSpaceValue );
      auto const sourceSpace = static_cast< LvArray::MemorySpace >( sourceSpaceValue );
      GEOS_ERROR_IF_LT( bytes, 0 );
      auto & field = particles.getWrapperBase( name );
      auto space = field.indexedDataSpace();
      bool const dense = space != LvArray::MemorySpace::undefined;
      GEOS_ERROR_IF_NE( dense, sourceSpace != LvArray::MemorySpace::undefined );
      if( dense )
      {
        GEOS_ERROR_IF_NE( packedSize( field, indices.toViewConst(), true, events ), bytes );
        if( initiallyEmpty )
        {
          // Multiple neighbors may send the same field from different memory spaces.
          space = initialSpaces.emplace( name, sourceSpace ).first->second;
        }
      }
      incoming[i].emplace_back( field, space, bytes );
      auto & packet = incoming[i].back();
      requests.emplace_back( MPI_REQUEST_NULL );
      MPI_CHECK_ERROR( MpiWrapper::iRecv( packet.data.data(), bytes, neighbors[i].neighborRank(), tag, MPI_COMM_GEOS, &requests.back() ) );
    }
    GEOS_ERROR_IF( ptr != end, "Invalid particle field directory" );
    for( auto & packet : outgoing[i] )
    {
      requests.emplace_back( MPI_REQUEST_NULL );
      MPI_CHECK_ERROR( MpiWrapper::iSend( packet.data.data(), packet.data.size(), neighbors[i].neighborRank(), tag, MPI_COMM_GEOS, &requests.back() ) );
    }
  }
  MpiWrapper::waitAll( LvArray::integerConversion< int >( requests.size() ), requests.data(), MPI_STATUSES_IGNORE );
  for( int i = 0; i < n; ++i )
  {
    for( auto & packet : incoming[i] ) packet.transfer( receiveIndices[i].toViewConst(), false, events );
  }
  waitAllDeviceEvents( events );
}
} // namespace geos
