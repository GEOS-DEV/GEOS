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


#include "mainInterface/initialization.hpp"
#include "mesh/mpiCommunications/NeighborCommunicator.hpp"

#include "mesh/MeshLevel.hpp"
#include "mesh/ParticleSubRegion.hpp"
#include "mesh/mpiCommunications/SpatialPartition.hpp"
#include "mesh/mpiCommunications/MPI_iCommData.hpp"
#include "mesh/mpiCommunications/CommunicationTools.hpp"
#include "mesh/mpiCommunications/NeighborExchange.hpp"

#include <gtest/gtest.h>

#include <ctime>
#include <cstdlib>

using namespace geos;

#ifndef GTEST_SKIP
#define GTEST_SKIP() return
#endif

char crand( )
{
  return 'a' + rand()%26;
}

TEST( TestNeighborComms, testBuffers )
{
  {
    size_t sz = 100;
    stdVector< char > sd( sz );
    for( size_t ii = 0; ii < sz; ++ii )
      sd[ii] = crand();

    auto nc = NeighborCommunicator();
    nc.resizeSendBuffer( 0, sz );

    auto & sb = nc.sendBuffer( 0 );
    for( size_t ii = 0; ii < sz; ++ii )
      sb[ii] = sd[ii];

    for( size_t ii = 0; ii < sz; ++ii )
      EXPECT_EQ( sb[ii], sd[ii] );
  }
}


#if defined( GEOS_USE_MPI ) && ( defined( GEOS_USE_CUDA ) || defined( GEOS_USE_HIP ) )
static void initializeFields( arrayView1d< integer > const ids, arrayView2d< real64 > const v, int rank )
{
  geos::forAll< geos::parallelDevicePolicy<> >( ids.size(), [=] GEOS_DEVICE ( localIndex i )
  {
    ids[i] = 100 * rank + i;
    for( int d = 0; d < 3; ++d ) v[i][d] = 1000 * rank + 10 * i + d;
  } );
}

static void checkDeviceFieldExchange()
{
  if( MpiWrapper::commSize() != 2 ) GTEST_SKIP();

  int const rank = MpiWrapper::commRank();
  int const peer = 1 - rank;
  CommunicationTools communication;
  conduit::Node rootNode;
  dataRepository::Group root( "root", rootNode );
  NodeManager nodes( "nodes", &root );
  nodes.resize( 10 );
  array1d< integer > labels( 10 );
  array2d< real64 > velocity( 10, 3 );
  nodes.registerWrapper( "label", &labels ).setSizedFromParent( 1 );
  nodes.registerWrapper( "velocity", &velocity ).setSizedFromParent( 1 );
  nodes.addNeighbor( peer );
  stdVector< NeighborCommunicator > neighbors;
  neighbors.emplace_back( peer );

  for( int const width : { 1, 5, 0, 3 } )
  {
    // Different counts in the two directions include a zero-byte field payload.
    int const sends = rank == 0 ? width : 2;
    int const recvs = rank == 0 ? 2 : width;
    auto & sendList = nodes.getNeighborData( peer ).ghostsToSend();
    auto & recvList = nodes.getNeighborData( peer ).ghostsToReceive();
    sendList.move( hostMemorySpace );
    recvList.move( hostMemorySpace );
    sendList.resize( sends );
    recvList.resize( recvs );
    for( int i = 0; i < sends; ++i ) sendList[i] = i;
    for( int i = 0; i < recvs; ++i ) recvList[i] = 5 + i;
    initializeFields( labels.toView(), velocity.toView(), rank );
    communication.synchronizeFields( { "velocity", "label" }, nodes, neighbors, true );
    EXPECT_EQ( labels.getPreviousSpace(), parallelDeviceMemorySpace );
    EXPECT_EQ( velocity.getPreviousSpace(), parallelDeviceMemorySpace );
    labels.move( hostMemorySpace, false );
    velocity.move( hostMemorySpace, false );
    for( int i = 0; i < recvs; ++i )
    {
      EXPECT_EQ( labels[5+i], 100 * peer + i );
      for( int d = 0; d < 3; ++d ) EXPECT_EQ( velocity[5+i][d], 1000 * peer + 10 * i + d );
    }
  }
}

static void initializeIndices( arrayView1d< globalIndex > const data, int rank )
{
  geos::forAll< geos::parallelDevicePolicy<> >( data.size(), [=] GEOS_DEVICE ( localIndex i )
  {
    data[i] = 100 * rank + i;
  } );
}

TEST( TestNeighborComms, typedNeighborArrays )
{
  if( MpiWrapper::commSize() != 2 ) GTEST_SKIP();
  int const rank = MpiWrapper::commRank();
  int const peer = 1 - rank;
  stdVector< NeighborCommunicator > neighbors;
  neighbors.emplace_back( peer );
  CommunicationTools communication;
  MPI_iCommData comm;
  stdVector< array1d< globalIndex > > received;
  array1d< globalIndex > sent;
  auto const space = MpiWrapper::gpuAwareMPI() ? parallelDeviceMemorySpace : hostMemorySpace;
  for( int width : { 2, 0, 5 } )
  {
    int const count = rank == 0 ? width : 3;
    sent.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, 0 );
    sent.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, count );
    initializeIndices( sent.toView(), rank );
    exchangeNeighborArrays( neighbors, comm, [&]( int ) -> auto const & { return sent; }, received );
    auto & result = received.front();
    ASSERT_EQ( result.size(), peer == 0 ? width : 3 );
    EXPECT_EQ( result.getPreviousSpace(), space );
    result.move( hostMemorySpace, false );
    for( localIndex i = 0; i < result.size(); ++i ) EXPECT_EQ( result[i], 100 * peer + i );
    result.move( space );
  }
}

TEST( TestNeighborComms, particleFields )
{
  if( MpiWrapper::commSize() != 2 ) GTEST_SKIP();
  int const rank = MpiWrapper::commRank();
  int const peer = 1 - rank;
  CommunicationTools communication;
  MPI_iCommData comm;
  SpatialPartition partition;
  partition.setPartitions( 2, 1, 1 );
  real64 const low[3] = { 0, 0, 0 }, high[3] = { 1, 1, 1 };
  partition.setSizes( low, high );
  conduit::Node node;
  dataRepository::Group root( "root", node );
  ParticleSubRegion particles( "particles", &root );
  particles.resize( 3 );
  using Components = array2d< real64, camp::idx_seq< 1, 0 > >;
  auto & field = particles.registerWrapper< Components >( "state" ).setApplyDefaultValue( -17.0 ).reference();
  auto & mixed = particles.registerWrapper< array1d< integer > >( "mixed" ).reference();
  auto & labels = particles.registerWrapper< array1d< integer > >( "label" ).reference();
  field.resize( 3, 2 );
  for( int i = 0; i < 3; ++i )
  {
    for( int d = 0; d < 2; ++d ) field[i][d] = 100 * rank + 10 * i + d;
    mixed[i] = labels[i] = 100 * rank + i;
  }
  field.move( parallelDeviceMemorySpace );
  if( rank == 0 ) mixed.move( parallelDeviceMemorySpace );
  stdVector< array1d< localIndex > > indices( 1 );
  indices[0].emplace_back( 2 );
  if( rank == 1 ) indices[0].emplace_back( 1 );
  int const incoming = rank == 0 ? 2 : 1;
  // Leave a new row untouched to verify that growth preserves the field default.
  partition.sendParticlesToNeighbor( particles, { 4 }, { incoming }, comm, indices );
  EXPECT_EQ( particles.size(), 4 + incoming );
  EXPECT_EQ( field.getPreviousSpace(), MpiWrapper::gpuAwareMPI() ? parallelDeviceMemorySpace : hostMemorySpace );
  EXPECT_EQ( mixed.getPreviousSpace(), MpiWrapper::gpuAwareMPI() && rank == 0 ? parallelDeviceMemorySpace : hostMemorySpace );
  EXPECT_EQ( labels.getPreviousSpace(), hostMemorySpace );
  field.move( hostMemorySpace, false );
  mixed.move( hostMemorySpace, false );
  for( int i = 0; i < 3; ++i )
  {
    EXPECT_EQ( mixed[i], 100 * rank + i );
    for( int d = 0; d < 2; ++d ) EXPECT_EQ( field[i][d], 100 * rank + 10 * i + d );
  }
  for( int d = 0; d < 2; ++d ) EXPECT_DOUBLE_EQ( field[3][d], -17.0 );
  for( int i = 0; i < incoming; ++i )
  {
    EXPECT_EQ( labels[4+i], 100 * peer + 2 - i );
    EXPECT_EQ( mixed[4+i], 100 * peer + 2 - i );
    for( int d = 0; d < 2; ++d ) EXPECT_EQ( field[4+i][d], 100 * peer + 10 * ( 2 - i ) + d );
  }
  field.move( parallelDeviceMemorySpace );
  particles.erase( { 0, 2 } );
  EXPECT_EQ( particles.size(), 2 + incoming );
  EXPECT_EQ( field.getPreviousSpace(), MpiWrapper::gpuAwareMPI() ? parallelDeviceMemorySpace : hostMemorySpace );
  field.move( hostMemorySpace, false );
  for( int d = 0; d < 2; ++d )
  {
    EXPECT_EQ( field[0][d], 100 * rank + 10 + d );
    EXPECT_EQ( field[1][d], -17.0 );
    for( int i = 0; i < incoming; ++i ) EXPECT_EQ( field[2+i][d], 100 * peer + 10 * ( 2 - i ) + d );
  }
}

TEST( TestNeighborComms, deviceFieldExchange )
{
  checkDeviceFieldExchange();
}

TEST( TestNeighborComms, deviceFieldExchangePageable )
{
  bool const pinned = getPreferPinned();
  setPreferPinned( false );
  checkDeviceFieldExchange();
  setPreferPinned( pinned );
}

TEST( TestNeighborComms, concurrentGhostReductions )
{
  int const n = MpiWrapper::commSize();
  if( n < 2 ) GTEST_SKIP();
  int const rank = MpiWrapper::commRank();
  CommunicationTools communication;
  conduit::Node rootNode;
  dataRepository::Group root( "root", rootNode );
  MeshLevel mesh( "level", &root );
  NodeManager & nodes = mesh.getNodeManager();
  nodes.resize( 2 );
  array1d< integer > summed( 2 ), largest( 2 );
  summed[0] = largest[0] = rank + 1;
  summed[1] = largest[1] = 0;
  nodes.registerWrapper( "sum", &summed ).setSizedFromParent( 1 );
  nodes.registerWrapper( "max", &largest ).setSizedFromParent( 1 );
  stdVector< NeighborCommunicator > neighbors;
  for( int peer = 0; peer < n; ++peer )
  {
    if( peer != rank )
    {
      neighbors.emplace_back( peer );
      nodes.addNeighbor( peer );
      nodes.getNeighborData( peer ).ghostsToSend().emplace_back( 0 );
      nodes.getNeighborData( peer ).ghostsToReceive().emplace_back( 1 );
    }
  }
  FieldIdentifiers sumFields, maxFields;
  sumFields.addFields( FieldLocation::Node, { "sum" } );
  maxFields.addFields( FieldLocation::Node, { "max" } );
  MPI_iCommData sumComm, maxComm;
  communication.synchronizePackSendRecvSizes( sumFields, mesh, neighbors, sumComm, true );
  communication.synchronizePackSendRecvSizes( maxFields, mesh, neighbors, maxComm, true );
  communication.synchronizePackSendRecv( sumFields, mesh, neighbors, sumComm, true );
  communication.synchronizePackSendRecv( maxFields, mesh, neighbors, maxComm, true );
  parallelDeviceEvents events;
  communication.finalizeUnpack( mesh, neighbors, maxComm, true, events, MPI_MAX );
  communication.finalizeUnpack( mesh, neighbors, sumComm, true, events, MPI_SUM );
  summed.move( hostMemorySpace, false );
  largest.move( hostMemorySpace, false );
  EXPECT_EQ( summed[1], n * ( n + 1 ) / 2 - ( rank + 1 ) );
  EXPECT_EQ( largest[1], rank == n - 1 ? n - 1 : n );
}
#endif

int main( int ac, char * av[] )
{
  ::testing::InitGoogleTest( &ac, av );
  geos::basicSetup( ac, av, false );
  int const result = RUN_ALL_TESTS();
  geos::basicCleanup();
  return result;
}
