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
 * @file NeighborCommunicator.cpp
 *
 */

#include "NeighborCommunicator.hpp"
#include "MPI_iCommData.hpp"
#include "LvArray/src/umpireInterface.hpp"

#include "common/TimingMacros.hpp"
#include "mesh/ObjectManagerBase.hpp"
#include "mesh/MeshLevel.hpp"

namespace geos
{

using namespace dataRepository;

NeighborCommunicator::NeighborCommunicator( int rank ):
  m_neighborRank( rank ),
  m_sendBufferSize(),
  m_receiveBufferSize(),
  m_sendBuffer{ maxComm },
  m_receiveBuffer{ maxComm }
{}

void NeighborCommunicator::mpiISendReceive( buffer_unit_type const * const sendBuffer,
                                            int const sendSize,
                                            MPI_Request & sendRequest,
                                            buffer_unit_type * const receiveBuffer,
                                            int const receiveSize,
                                            MPI_Request & receiveRequest,
                                            int const commID,
                                            MPI_Comm mpiComm )
{
  int const sendTag = CommTag( MpiWrapper::commRank(), m_neighborRank, commID );
  //m_rank * m_size + m_neighborRank + m_size*m_size*commID;
  MpiWrapper::iSend( const_cast< buffer_unit_type * >(sendBuffer),
                     sendSize,
                     m_neighborRank,
                     sendTag,
                     mpiComm,
                     &sendRequest );

  int const receiveTag = CommTag( m_neighborRank, MpiWrapper::commRank(), commID );
  //m_neighborRank * m_size + m_rank + m_size*m_size*commID;
  MpiWrapper::iRecv( receiveBuffer,
                     receiveSize,
                     m_neighborRank,
                     receiveTag,
                     mpiComm,
                     &receiveRequest );
}


void NeighborCommunicator::mpiISendReceiveBufferSizes( int const commID,
                                                       MPI_Request & mpiSendRequest,
                                                       MPI_Request & mpiRecvRequest,
                                                       MPI_Comm mpiComm )
{
//  m_sendBufferSize[commID] = LvArray::integerConversion<int>( m_sendBuffer[commID].size());
  mpiISendReceive( &m_sendBufferSize[commID], 1, mpiSendRequest,
                   &m_receiveBufferSize[commID],
                   1, mpiRecvRequest,
                   commID,
                   mpiComm );
}

void NeighborCommunicator::mpiISendReceiveBuffers( int const commID,
                                                   MPI_Request & mpiSendRequest,
                                                   MPI_Request & mpiRecvRequest,
                                                   MPI_Comm mpiComm )
{
  m_receiveBuffer[commID].resize( m_receiveBufferSize[commID] );

  mpiISendReceive( m_sendBuffer[commID].data(),
                   LvArray::integerConversion< int >( m_sendBuffer[commID].size()),
                   mpiSendRequest,
                   m_receiveBuffer[commID].data(),
                   LvArray::integerConversion< int >( m_receiveBuffer[commID].size()),
                   mpiRecvRequest,
                   commID,
                   mpiComm );

}


void NeighborCommunicator::mpiWaitAll( int const GEOS_UNUSED_PARAM( commID ),
                                       MPI_Request & mpiSendRequest,
                                       MPI_Status & mpiSendStatus,
                                       MPI_Request & mpiRecvRequest,
                                       MPI_Status & mpiReceiveStatus )

{
  MpiWrapper::waitAll( 1, &mpiRecvRequest, &mpiReceiveStatus );
  MpiWrapper::waitAll( 1, &mpiSendRequest, &mpiSendStatus );
}

void NeighborCommunicator::clear()
{
  m_deviceExchanges.clear();
  for( int i = 0; i < maxComm; ++i )
  {
    m_sendBuffer[i].clear();
    m_receiveBuffer[i].clear();
  }
}

void NeighborCommunicator::addNeighborGroupToMesh( MeshLevel & mesh ) const
{
  mesh.getNodeManager().addNeighbor( m_neighborRank );
  mesh.getEdgeManager().addNeighbor( m_neighborRank );
  mesh.getFaceManager().addNeighbor( m_neighborRank );

  mesh.getElemManager().forElementSubRegions< ElementSubRegionBase >( [&]( ElementSubRegionBase & elementSubRegion )
  {
    elementSubRegion.addNeighbor( m_neighborRank );
  } );
}

int NeighborCommunicator::postSizeRecv( int const commID,
                                        MPI_Request & mpiRecvSizeRequest )
{
  int const recvTag = 101; //CommTag( m_neighborRank, MpiWrapper::commRank(), commID );
  return MpiWrapper::iRecv( &m_receiveBufferSize[commID],
                            1,
                            m_neighborRank,
                            recvTag,
                            MPI_COMM_GEOS,
                            &mpiRecvSizeRequest );
}

int NeighborCommunicator::postSizeSend( int const commID,
                                        MPI_Request & mpiSendSizeRequest )
{
  int const sendTag = 101; //CommTag( m_neighborRank, MpiWrapper::commRank(), commID );
  return MpiWrapper::iSend( &m_sendBufferSize[commID],
                            1,
                            m_neighborRank,
                            sendTag,
                            MPI_COMM_GEOS,
                            &mpiSendSizeRequest );
}

int NeighborCommunicator::postRecv( int const commID,
                                    MPI_Request & mpRecvRequest )
{
  int const recvTag = 102; //CommTag( m_neighborRank, MpiWrapper::commRank(), commID );
  m_receiveBuffer[commID].resize( m_receiveBufferSize[commID] );
  return MpiWrapper::iRecv( m_receiveBuffer[commID].data(),
                            m_receiveBufferSize[commID],
                            m_neighborRank,
                            recvTag,
                            MPI_COMM_GEOS,
                            &mpRecvRequest );
}

int NeighborCommunicator::postSend( int const commID,
                                    MPI_Request & mpiSendRequest )
{
  int const sendTag = 102; //CommTag( m_neighborRank, MpiWrapper::commRank(), commID );
  return MpiWrapper::iSend( m_sendBuffer[commID].data(),
                            m_sendBufferSize[commID],
                            m_neighborRank,
                            sendTag,
                            MPI_COMM_GEOS,
                            &mpiSendRequest );
}


inline int GhostSize( NodeManager & nodeManager, arrayView1d< localIndex const > const nodeAdjacencyList,
                      EdgeManager & edgeManager, arrayView1d< localIndex const > const edgeAdjacencyList,
                      FaceManager & faceManager, arrayView1d< localIndex const > const faceAdjacencyList,
                      ElementRegionManager & elemManager, NeighborCommunicator::ElemAdjListViewType const & elementAdjacencyList )
{
  int bufferSize = 0;
  bufferSize += nodeManager.packGlobalMapsSize( nodeAdjacencyList, 0 );
  bufferSize += edgeManager.packGlobalMapsSize( edgeAdjacencyList, 0 );
  bufferSize += faceManager.packGlobalMapsSize( faceAdjacencyList, 0 );
  bufferSize += elemManager.packGlobalMapsSize( elementAdjacencyList );
  bufferSize += nodeManager.packUpDownMapsSize( nodeAdjacencyList );
  bufferSize += edgeManager.packUpDownMapsSize( edgeAdjacencyList );
  bufferSize += faceManager.packUpDownMapsSize( faceAdjacencyList );
  bufferSize += elemManager.packUpDownMapsSize( elementAdjacencyList );
  parallelDeviceEvents events;
  bufferSize += nodeManager.packSize( nodeAdjacencyList, 0, false, events );
  bufferSize += edgeManager.packSize( edgeAdjacencyList, 0, false, events );
  bufferSize += faceManager.packSize( faceAdjacencyList, 0, false, events );
  bufferSize += elemManager.packSize( elementAdjacencyList );
  waitAllDeviceEvents( events );
  return bufferSize;
}

inline int PackGhosts( buffer_unit_type * sendBufferPtr,
                       NodeManager & nodeManager, arrayView1d< localIndex const > const nodeAdjacencyList,
                       EdgeManager & edgeManager, arrayView1d< localIndex const > const edgeAdjacencyList,
                       FaceManager & faceManager, arrayView1d< localIndex const > const faceAdjacencyList,
                       ElementRegionManager & elemManager, NeighborCommunicator::ElemAdjListViewType const & elementAdjacencyList )
{
  int packedSize = 0;
  packedSize += nodeManager.packGlobalMaps( sendBufferPtr, nodeAdjacencyList, 0 );
  packedSize += edgeManager.packGlobalMaps( sendBufferPtr, edgeAdjacencyList, 0 );
  packedSize += faceManager.packGlobalMaps( sendBufferPtr, faceAdjacencyList, 0 );
  packedSize += elemManager.packGlobalMaps( sendBufferPtr, elementAdjacencyList );
  packedSize += nodeManager.packUpDownMaps( sendBufferPtr, nodeAdjacencyList );
  packedSize += edgeManager.packUpDownMaps( sendBufferPtr, edgeAdjacencyList );
  packedSize += faceManager.packUpDownMaps( sendBufferPtr, faceAdjacencyList );
  packedSize += elemManager.packUpDownMaps( sendBufferPtr, elementAdjacencyList );
  parallelDeviceEvents events;
  packedSize += nodeManager.pack( sendBufferPtr, nodeAdjacencyList, 0, false, events );
  packedSize += edgeManager.pack( sendBufferPtr, edgeAdjacencyList, 0, false, events );
  packedSize += faceManager.pack( sendBufferPtr, faceAdjacencyList, 0, false, events );
  packedSize += elemManager.pack( sendBufferPtr, elementAdjacencyList );
  waitAllDeviceEvents( events );
  return packedSize;
}

void NeighborCommunicator::prepareAndSendGhosts( bool const GEOS_UNUSED_PARAM( contactActive ),
                                                 integer const depth,
                                                 MeshLevel & mesh,
                                                 int const commID,
                                                 MPI_Request & mpiRecvSizeRequest,
                                                 MPI_Request & mpiSendSizeRequest,
                                                 MPI_Request & mpiSendRequest )
{
  GEOS_MARK_FUNCTION;

  this->postSizeRecv( commID, mpiRecvSizeRequest ); // post recv for buffer size from neighbor.

  NodeManager & nodeManager = mesh.getNodeManager();
  EdgeManager & edgeManager = mesh.getEdgeManager();
  FaceManager & faceManager = mesh.getFaceManager();
  ElementRegionManager & elemManager = mesh.getElemManager();

  array1d< localIndex > & nodeAdjacencyList = nodeManager.getNeighborData( m_neighborRank ).adjacencyList();
  array1d< localIndex > & edgeAdjacencyList = edgeManager.getNeighborData( m_neighborRank ).adjacencyList();
  array1d< localIndex > & faceAdjacencyList = faceManager.getNeighborData( m_neighborRank ).adjacencyList();

  {
    ElemAdjListRefWrapType elementAdjacencyList =
      elemManager.constructReferenceAccessor< array1d< localIndex > >( ObjectManagerBase::viewKeyStruct::adjacencyListString(),
                                                                       std::to_string( this->m_neighborRank ) );

    mesh.generateAdjacencyLists( nodeManager.getNeighborData( m_neighborRank ).matchedPartitionBoundary(),
                                 nodeAdjacencyList,
                                 edgeAdjacencyList,
                                 faceAdjacencyList,
                                 elementAdjacencyList,
                                 depth );
  }

  ElemAdjListViewType const elemAdjacencyList =
    elemManager.constructViewAccessor< array1d< localIndex >, arrayView1d< localIndex > >( ObjectManagerBase::viewKeyStruct::adjacencyListString(),
                                                                                           std::to_string( this->m_neighborRank ) );
  int const bufferSize = GhostSize( nodeManager, nodeAdjacencyList,
                                    edgeManager, edgeAdjacencyList,
                                    faceManager, faceAdjacencyList,
                                    elemManager, elemAdjacencyList );

  this->resizeSendBuffer( commID, bufferSize );
  this->postSizeSend( commID, mpiSendSizeRequest );

  buffer_type & sendBuff = sendBuffer( commID );
  buffer_unit_type * sendBufferPtr = sendBuff.data();

  int const packedSize = PackGhosts( sendBufferPtr,
                                     nodeManager, nodeAdjacencyList,
                                     edgeManager, edgeAdjacencyList,
                                     faceManager, faceAdjacencyList,
                                     elemManager, elemAdjacencyList );

  GEOS_ERROR_IF_NE( bufferSize, packedSize );

  this->postSend( commID, mpiSendRequest );
}

void NeighborCommunicator::unpackGhosts( MeshLevel & mesh,
                                         int const commID )
{
  GEOS_MARK_FUNCTION;

  NodeManager & nodeManager = mesh.getNodeManager();
  EdgeManager & edgeManager = mesh.getEdgeManager();
  FaceManager & faceManager = mesh.getFaceManager();
  ElementRegionManager & elemManager = mesh.getElemManager();

  buffer_type const & receiveBuff = receiveBuffer( commID );
  m_receiveBufferPtr = receiveBuff.data();

  m_unpackedSize = 0;

  m_nodeUnpackList.resize( 0 );
  m_unpackedSize += nodeManager.unpackGlobalMaps( m_receiveBufferPtr, m_nodeUnpackList, 0 );

  m_edgeUnpackList.resize( 0 );
  m_unpackedSize += edgeManager.unpackGlobalMaps( m_receiveBufferPtr, m_edgeUnpackList, 0 );

  m_faceUnpackList.resize( 0 );
  m_unpackedSize += faceManager.unpackGlobalMaps( m_receiveBufferPtr, m_faceUnpackList, 0 );

  m_elementAdjacencyReceiveListArray = elemManager.constructReferenceAccessor< localIndex_array >( ObjectManagerBase::viewKeyStruct::ghostsToReceiveString(),
                                                                                                   std::to_string( this->m_neighborRank ) );

  m_unpackedSize += elemManager.unpackGlobalMaps( m_receiveBufferPtr,
                                                  m_elementAdjacencyReceiveListArray );

}

void NeighborCommunicator::unpackGhostsData( MeshLevel & mesh,
                                             int const commID )
{
  NodeManager & nodeManager = mesh.getNodeManager();
  EdgeManager & edgeManager = mesh.getEdgeManager();
  FaceManager & faceManager = mesh.getFaceManager();
  ElementRegionManager & elemManager = mesh.getElemManager();

  ElemAdjListViewType elementAdjacencyReceiveList =
    elemManager.constructViewAccessor< array1d< localIndex >, arrayView1d< localIndex > >( ObjectManagerBase::viewKeyStruct::ghostsToReceiveString(),
                                                                                           std::to_string( this->m_neighborRank ) );


  m_unpackedSize += nodeManager.unpackUpDownMaps( m_receiveBufferPtr, m_nodeUnpackList, false, false );
  m_unpackedSize += edgeManager.unpackUpDownMaps( m_receiveBufferPtr, m_edgeUnpackList, false, false );
  m_unpackedSize += faceManager.unpackUpDownMaps( m_receiveBufferPtr, m_faceUnpackList, false, false );
  m_unpackedSize += elemManager.unpackUpDownMaps( m_receiveBufferPtr, m_elementAdjacencyReceiveListArray, false );

  parallelDeviceEvents events;
  m_unpackedSize += nodeManager.unpack( m_receiveBufferPtr, m_nodeUnpackList, 0, false, events );
  m_unpackedSize += edgeManager.unpack( m_receiveBufferPtr, m_edgeUnpackList, 0, false, events );
  m_unpackedSize += faceManager.unpack( m_receiveBufferPtr, m_faceUnpackList, 0, false, events );
  m_unpackedSize += elemManager.unpack( m_receiveBufferPtr, elementAdjacencyReceiveList );

  waitAllDeviceEvents( events );

  buffer_type const & receiveBuff = receiveBuffer( commID );
  GEOS_ERROR_IF_NE( receiveBuff.size(), m_unpackedSize );
}

void NeighborCommunicator::prepareAndSendSyncLists( MeshLevel const & mesh,
                                                    int const commID,
                                                    MPI_Request & mpiRecvSizeRequest,
                                                    MPI_Request & mpiSendSizeRequest,
                                                    MPI_Request & mpiSendRequest
                                                    )
{
  GEOS_MARK_FUNCTION;

  this->postSizeRecv( commID,
                      mpiRecvSizeRequest );

  NodeManager const & nodeManager = mesh.getNodeManager();
  EdgeManager const & edgeManager = mesh.getEdgeManager();
  FaceManager const & faceManager = mesh.getFaceManager();
  ElementRegionManager const & elemManager = mesh.getElemManager();

  arrayView1d< localIndex const > const nodeGhostsToReceive = nodeManager.getNeighborData( m_neighborRank ).ghostsToReceive();
  arrayView1d< localIndex const > const edgeGhostsToReceive = edgeManager.getNeighborData( m_neighborRank ).ghostsToReceive();
  arrayView1d< localIndex const > const faceGhostsToReceive = faceManager.getNeighborData( m_neighborRank ).ghostsToReceive();

  arrayView1d< globalIndex const > const nodeLocalToGlobal = nodeManager.localToGlobalMap();
  arrayView1d< globalIndex const > const edgeLocalToGlobal = edgeManager.localToGlobalMap();
  arrayView1d< globalIndex const > const faceLocalToGlobal = faceManager.localToGlobalMap();

  buffer_type & sendBuff = sendBuffer( commID );
  buffer_unit_type * sendBufferPtrTemp = sendBuff.data();

  int bufferSize = 0;
  bufferSize += bufferOps::Pack< false >( sendBufferPtrTemp,
                                          nodeGhostsToReceive.toSliceConst(),
                                          nullptr,
                                          nodeGhostsToReceive.size(),
                                          nodeLocalToGlobal.toSliceConst() );

  bufferSize += bufferOps::Pack< false >( sendBufferPtrTemp,
                                          edgeGhostsToReceive.toSliceConst(),
                                          nullptr,
                                          edgeGhostsToReceive.size(),
                                          edgeLocalToGlobal.toSliceConst() );

  bufferSize += bufferOps::Pack< false >( sendBufferPtrTemp,
                                          faceGhostsToReceive.toSliceConst(),
                                          nullptr,
                                          faceGhostsToReceive.size(),
                                          faceLocalToGlobal.toSliceConst() );

  elemManager.forElementSubRegions< ElementSubRegionBase >( [&]( ElementSubRegionBase const & subRegion )
  {
    arrayView1d< localIndex const > const ghostsToReceive = subRegion.getNeighborData( m_neighborRank ).ghostsToReceive();
    arrayView1d< globalIndex const > const localToGlobal = subRegion.localToGlobalMap();
    bufferSize += bufferOps::Pack< false >( sendBufferPtrTemp,
                                            ghostsToReceive.toSliceConst(),
                                            nullptr,
                                            ghostsToReceive.size(),
                                            localToGlobal.toSliceConst() );
  } );

  this->resizeSendBuffer( commID, bufferSize );
  this->postSizeSend( commID, mpiSendSizeRequest );
  buffer_unit_type * sendBufferPtr = sendBuff.data();

  int packedSize = 0;
  packedSize += bufferOps::Pack< true >( sendBufferPtr,
                                         nodeGhostsToReceive.toSliceConst(),
                                         nullptr,
                                         nodeGhostsToReceive.size(),
                                         nodeLocalToGlobal.toSliceConst() );

  packedSize += bufferOps::Pack< true >( sendBufferPtr,
                                         edgeGhostsToReceive.toSliceConst(),
                                         nullptr,
                                         edgeGhostsToReceive.size(),
                                         edgeLocalToGlobal.toSliceConst() );

  packedSize += bufferOps::Pack< true >( sendBufferPtr,
                                         faceGhostsToReceive.toSliceConst(),
                                         nullptr,
                                         faceGhostsToReceive.size(),
                                         faceLocalToGlobal.toSliceConst() );

  elemManager.forElementSubRegions< ElementSubRegionBase >( [&]( ElementSubRegionBase const & subRegion )
  {
    arrayView1d< localIndex const > const ghostsToReceive = subRegion.getNeighborData( m_neighborRank ).ghostsToReceive();
    arrayView1d< globalIndex const > const localToGlobal = subRegion.localToGlobalMap();
    packedSize += bufferOps::Pack< true >( sendBufferPtr,
                                           ghostsToReceive.toSliceConst(),
                                           nullptr,
                                           ghostsToReceive.size(),
                                           localToGlobal.toSliceConst() );
  } );

  GEOS_ERROR_IF( bufferSize != packedSize, "Allocated Buffer Size is not equal to packed buffer size" );

  this->postSend( commID, mpiSendRequest );
}

void NeighborCommunicator::unpackAndRebuildSyncLists( MeshLevel & mesh,
                                                      int const commID )
{
  GEOS_MARK_FUNCTION;

  NodeManager & nodeManager = mesh.getNodeManager();
  EdgeManager & edgeManager = mesh.getEdgeManager();
  FaceManager & faceManager = mesh.getFaceManager();
  ElementRegionManager & elemManager = mesh.getElemManager();

  localIndex_array & nodeGhostsToSend = nodeManager.getNeighborData( m_neighborRank ).ghostsToSend();
  localIndex_array & edgeGhostsToSend = edgeManager.getNeighborData( m_neighborRank ).ghostsToSend();
  localIndex_array & faceGhostsToSend = faceManager.getNeighborData( m_neighborRank ).ghostsToSend();

  buffer_type const & receiveBuff = receiveBuffer( commID );
  buffer_unit_type const * receiveBufferPtr = receiveBuff.data();

  bufferOps::UnpackSyncList( receiveBufferPtr,
                             nodeGhostsToSend,
                             nodeManager.globalToLocalMap() );

  bufferOps::UnpackSyncList( receiveBufferPtr,
                             edgeGhostsToSend,
                             edgeManager.globalToLocalMap() );

  bufferOps::UnpackSyncList( receiveBufferPtr,
                             faceGhostsToSend,
                             faceManager.globalToLocalMap() );

  nodeManager.setGhostRankForSenders( m_neighborRank );
  edgeManager.setGhostRankForSenders( m_neighborRank );
  faceManager.setGhostRankForSenders( m_neighborRank );

  elemManager.forElementSubRegions< ElementSubRegionBase >( [&] ( ElementSubRegionBase & subRegion )
  {
    bufferOps::UnpackSyncList( receiveBufferPtr,
                               subRegion.getNeighborData( m_neighborRank ).ghostsToSend(),
                               subRegion.globalToLocalMap() );

    subRegion.setGhostRankForSenders( m_neighborRank );
  } );
}


namespace
{

bool useDeviceMessage( bool onDevice )
{
#if defined( GEOS_USE_CHAI ) && ( defined( GEOS_USE_CUDA ) || defined( GEOS_USE_HIP ) )
  return onDevice && ( MpiWrapper::gpuAwareMPI() || !getPreferPinned() );
#else
  GEOS_UNUSED_VAR( onDevice );
  return false;
#endif
}

// Apply the same manager ordering to sizing, packing and unpacking.
template< typename MESH, typename F >
void forFieldManagers( FieldIdentifiers const & fields, MESH & mesh, F && visit )
{
  for( auto const & [key, names] : fields.getFields() )
  {
    FieldLocation const location = fields.getLocation( key );
    switch( location )
    {
      case FieldLocation::Node: visit( mesh.getNodeManager(), names, location ); break;
      case FieldLocation::Edge: visit( mesh.getEdgeManager(), names, location ); break;
      case FieldLocation::Face: visit( mesh.getFaceManager(), names, location ); break;
      case FieldLocation::Elem:
        mesh.getElemManager().getRegion( fields.getRegionName( key ) ).template forElementSubRegions< ElementSubRegionBase >(
          [&]( auto & subRegion ){ visit( subRegion, names, location ); } );
        break;
    }
  }
}

int nextFieldOffset( int offset, localIndex bytes )
{
  constexpr size_t alignment = alignof( std::max_align_t );
  size_t const end = size_t( offset ) + LvArray::integerConversion< size_t >( bytes );
  return LvArray::integerConversion< int >( ( end + alignment - 1 ) / alignment * alignment );
}

template< typename T >
void appendMetadata( buffer_type & metadata, T const & value )
{
  size_t const start = metadata.size();
  buffer_unit_type * ptr = nullptr;
  metadata.resize( start + bufferOps::Pack< false >( ptr, value ) );
  ptr = metadata.data() + start;
  bufferOps::Pack< true >( ptr, value );
}

}

void NeighborCommunicator::DeviceMessage::allocate()
{
  GEOS_ERROR_IF_LT( sizes.payload, 0 );
  GEOS_ERROR_IF_LT( sizes.directory, 0 );
  // Discard the previous message before growing an allocation in device memory.
  storage.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, 0 );
  storage.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, sizes.payload );
  directory.resize( sizes.directory );
  if( !MpiWrapper::gpuAwareMPI() )
  {
    staging.resize( sizes.payload );
  }
}

buffer_unit_type * NeighborCommunicator::DeviceMessage::mpiData()
{
  return MpiWrapper::gpuAwareMPI() ? storage.data() : staging.data();
}

void NeighborCommunicator::DeviceExchange::waitDirectory()
{
  MpiWrapper::wait( &receive.directoryRequest, MPI_STATUS_IGNORE );
  MpiWrapper::wait( &send.directoryRequest, MPI_STATUS_IGNORE );
  if( !MpiWrapper::gpuAwareMPI() && receive.sizes.payload )
  {
    LvArray::umpireInterface::copy( receive.storage.data(), receive.staging.data(), receive.sizes.payload );
  }
}

void NeighborCommunicator::DeviceExchange::reset()
{
  fields.clear();
  send.directory.clear();
  send.sizes.payload = 0;
  send.sizes.directory = 0;
}

void NeighborCommunicator::DeviceExchange::add( ObjectManagerBase const & manager, string_array const & names,
                                                int neighbor, parallelDeviceEvents & events )
{
  auto const indices = manager.getNeighborData( neighbor ).ghostsToSend();
  appendMetadata( send.directory, manager.getName() );
  appendMetadata( send.directory, indices.size() );
  if( indices.empty() )
  {
    return;
  }

  auto const wrappers = manager.getWrappersForPacking( names );
  appendMetadata( send.directory, LvArray::integerConversion< localIndex >( wrappers.size() ) );
  for( auto const * wrapper : wrappers )
  {
    buffer_unit_type * unused = nullptr;
    localIndex const bytes = wrapper->packByIndex< false >( unused, indices, false, true, events );
    appendMetadata( send.directory, wrapper->getName() );
    appendMetadata( send.directory, bytes );
    if( bytes > 0 )
    {
      fields.push_back( { wrapper, indices, send.sizes.payload, bytes } );
    }
    send.sizes.payload = nextFieldOffset( send.sizes.payload, bytes );
  }
}

void NeighborCommunicator::DeviceExchange::pack( parallelDeviceEvents & events )
{
  for( SendField const & field : fields )
  {
    auto * ptr = send.storage.data() + field.offset;
    localIndex const bytes = field.wrapper->packByIndex< true >( ptr, field.indices, false, true, events );
    GEOS_ERROR_IF_NE( bytes, field.bytes );
  }

}

void NeighborCommunicator::DeviceReader::unpack( ObjectManagerBase & manager, int neighbor,
                                                 MPI_Op op, parallelDeviceEvents & events )
{
  string name;
  bufferOps::Unpack( metadata, name );
  GEOS_ERROR_IF_NE( name, manager.getName() );
  auto const indices = manager.getNeighborData( neighbor ).ghostsToReceive().toViewConst();
  localIndex count;
  bufferOps::Unpack( metadata, count );
  GEOS_ERROR_IF_NE( indices.size(), count );
  if( count == 0 )
  {
    return;
  }

  localIndex numFields;
  bufferOps::Unpack( metadata, numFields );
  for( localIndex i = 0; i < numFields; ++i )
  {
    bufferOps::Unpack( metadata, name );
    localIndex sentBytes;
    bufferOps::Unpack( metadata, sentBytes );
    auto & wrapper = manager.getWrapperBase( name );
    buffer_unit_type * unused = nullptr;
    localIndex const bytes = wrapper.packByIndex< false >( unused, indices, false, true, events );
    GEOS_ERROR_IF_NE( bytes, sentBytes );
    if( bytes == 0 )
    {
      continue;
    }
    auto const * ptr = message.storage.data() + offset;
    offset = nextFieldOffset( offset, bytes );
    GEOS_ERROR_IF_GT( offset, message.sizes.payload );
    wrapper.unpackByIndex( ptr, indices, false, true, events, op );
  }
}

void NeighborCommunicator::DeviceReader::finish() const
{
  GEOS_ERROR_IF_NE( offset, message.sizes.payload );
  GEOS_ERROR_IF( message.sizes.directory && metadata != message.directory.data() + message.sizes.directory, "Incorrect field directory size" );
}

void NeighborCommunicator::exchangeFieldSizes( MPI_iCommData & comm, int neighbor, bool onDevice )
{
  int const id = comm.commID();
  if( useDeviceMessage( onDevice ) )
  {
    auto & exchange = m_deviceExchanges.at( id );
    exchange.send.sizes.directory = LvArray::integerConversion< int >( exchange.send.directory.size() );
    exchange.send.allocate();
    mpiISendReceive( &exchange.send.sizes, 1, comm.mpiSendBufferSizeRequest( neighbor ),
                     &exchange.receive.sizes, 1, comm.mpiRecvBufferSizeRequest( neighbor ), id, MPI_COMM_GEOS );
  }
  else
  {
    mpiISendReceiveBufferSizes( id, comm.mpiSendBufferSizeRequest( neighbor ), comm.mpiRecvBufferSizeRequest( neighbor ), MPI_COMM_GEOS );
    resizeSendBuffer( id, m_sendBufferSize[id] );
  }
}

void NeighborCommunicator::exchangeFields( MPI_iCommData & comm, int neighbor, bool onDevice )
{
  int const id = comm.commID();
  if( useDeviceMessage( onDevice ) )
  {
    auto & exchange = m_deviceExchanges.at( id );
    exchange.receive.allocate();
    if( !MpiWrapper::gpuAwareMPI() && exchange.send.sizes.payload )
    {
      LvArray::umpireInterface::copy( exchange.send.staging.data(), exchange.send.storage.data(), exchange.send.sizes.payload );
    }
    // MPI matches the directory before the payload for the same source and tag.
    mpiISendReceive( exchange.send.directory.data(), exchange.send.sizes.directory, exchange.send.directoryRequest,
                     exchange.receive.directory.data(), exchange.receive.sizes.directory, exchange.receive.directoryRequest, id, MPI_COMM_GEOS );
    mpiISendReceive( exchange.send.mpiData(), exchange.send.sizes.payload, comm.mpiSendBufferRequest( neighbor ),
                     exchange.receive.mpiData(), exchange.receive.sizes.payload, comm.mpiRecvBufferRequest( neighbor ), id, MPI_COMM_GEOS );
  }
  else
  {
    mpiISendReceiveBuffers( id, comm.mpiSendBufferRequest( neighbor ), comm.mpiRecvBufferRequest( neighbor ), MPI_COMM_GEOS );
  }
}

int NeighborCommunicator::packCommSizeForSync( string_array const & names, ObjectManagerBase const & manager,
                                               int const id, bool onDevice, parallelDeviceEvents & events )
{
  if( useDeviceMessage( onDevice ) )
  {
    auto & exchange = m_deviceExchanges[id];
    exchange.reset();
    exchange.add( manager, names, m_neighborRank, events );
    return LvArray::integerConversion< int >( exchange.send.sizes.payload + exchange.send.directory.size() );
  }
  auto const & indices = manager.getNeighborData( m_neighborRank ).ghostsToSend();
  return m_sendBufferSize[id] = LvArray::integerConversion< int >( manager.packSize( names, indices, 0, onDevice, events ) );
}

int NeighborCommunicator::packCommSizeForSync( FieldIdentifiers const & fields, MeshLevel const & mesh,
                                               int const id, bool onDevice, parallelDeviceEvents & events )
{
  GEOS_MARK_FUNCTION;
  if( useDeviceMessage( onDevice ) )
  {
    auto & exchange = m_deviceExchanges[id];
    exchange.reset();
    forFieldManagers( fields, mesh, [&]( auto const & manager, auto const & names, FieldLocation )
    {
      exchange.add( manager, names, m_neighborRank, events );
    } );
    return LvArray::integerConversion< int >( exchange.send.sizes.payload + exchange.send.directory.size() );
  }
  localIndex bytes = 0;
  forFieldManagers( fields, mesh, [&]( auto const & manager, auto const & names, FieldLocation )
  {
    bytes += manager.packSize( names, manager.getNeighborData( m_neighborRank ).ghostsToSend(), 0, onDevice, events );
  } );
  return m_sendBufferSize[id] = LvArray::integerConversion< int >( bytes );
}

void NeighborCommunicator::packCommBufferForSync( string_array const & names, ObjectManagerBase const & manager,
                                                  int const id, bool onDevice, parallelDeviceEvents & events )
{
  if( useDeviceMessage( onDevice ) )
  {
    m_deviceExchanges.at( id ).pack( events );
    return;
  }
  auto * ptr = sendBuffer( id ).data();
  auto const & indices = manager.getNeighborData( m_neighborRank ).ghostsToSend();
  auto const bytes = manager.pack( ptr, names, indices, 0, onDevice, events );
  GEOS_ERROR_IF_NE( m_sendBufferSize[id], bytes );
}

void NeighborCommunicator::packCommBufferForSync( FieldIdentifiers const & fields, MeshLevel const & mesh,
                                                  int const id, bool onDevice, parallelDeviceEvents & events )
{
  GEOS_MARK_FUNCTION;
  if( useDeviceMessage( onDevice ) )
  {
    m_deviceExchanges.at( id ).pack( events );
    return;
  }
  auto * ptr = sendBuffer( id ).data();
  localIndex bytes = 0;
  forFieldManagers( fields, mesh, [&]( auto const & manager, auto const & names, FieldLocation )
  {
    bytes += manager.pack( ptr, names, manager.getNeighborData( m_neighborRank ).ghostsToSend(), 0, onDevice, events );
  } );
  GEOS_ERROR_IF_NE( m_sendBufferSize[id], bytes );
}

void NeighborCommunicator::unpackBufferForSync( ObjectManagerBase & manager, int const id, bool onDevice, parallelDeviceEvents & events )
{
  if( useDeviceMessage( onDevice ) )
  {
    auto & exchange = m_deviceExchanges.at( id );
    exchange.waitDirectory();
    auto const & receive = exchange.receive;
    DeviceReader reader{ receive, receive.directory.data() };
    reader.unpack( manager, m_neighborRank, MPI_REPLACE, events );
    reader.finish();
    return;
  }
  auto const * ptr = receiveBuffer( id ).data();
  auto & indices = manager.getNeighborData( m_neighborRank ).ghostsToReceive();
  manager.unpack( ptr, indices, 0, onDevice, events );
}

void NeighborCommunicator::unpackBufferForSync( FieldIdentifiers const & fields, MeshLevel & mesh,
                                                int const id, bool onDevice, parallelDeviceEvents & events, MPI_Op op )
{
  GEOS_MARK_FUNCTION;
  if( useDeviceMessage( onDevice ) )
  {
    auto & exchange = m_deviceExchanges.at( id );
    exchange.waitDirectory();
    auto const & receive = exchange.receive;
    DeviceReader reader{ receive, receive.directory.data() };
    forFieldManagers( fields, mesh, [&]( auto & manager, auto const &, FieldLocation loc )
    {
      reader.unpack( manager, m_neighborRank, loc == FieldLocation::Node ? op : MPI_REPLACE, events );
    } );
    reader.finish();
    return;
  }
  auto const * ptr = receiveBuffer( id ).data();
  forFieldManagers( fields, mesh, [&]( auto & manager, auto const &, FieldLocation loc )
  {
    auto & indices = manager.getNeighborData( m_neighborRank ).ghostsToReceive();
    manager.unpack( ptr, indices, 0, onDevice, events, loc == FieldLocation::Node ? op : MPI_REPLACE );
  } );
}



} /* namespace geos */
