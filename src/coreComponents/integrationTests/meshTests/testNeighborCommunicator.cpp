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

#include "mesh/NodeManager.hpp"
#include "mesh/mpiCommunications/CommunicationTools.hpp"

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

TEST( TestNeighborComms, deviceFieldExchange )
{
  if( MpiWrapper::commSize() != 2 ) GTEST_SKIP();

  int const rank = MpiWrapper::commRank();
  int const peer = 1 - rank;
  CommunicationTools communication;
  conduit::Node rootNode;
  dataRepository::Group root( "root", rootNode );
  NodeManager nodes( "nodes", &root );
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
#endif

int main( int ac, char * av[] )
{
  ::testing::InitGoogleTest( &ac, av );
  geos::basicSetup( ac, av, false );
  int const result = RUN_ALL_TESTS();
  geos::basicCleanup();
  return result;
}
