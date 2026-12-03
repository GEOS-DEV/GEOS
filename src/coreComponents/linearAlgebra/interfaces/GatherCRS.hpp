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

#ifndef GEOS_LINEARALGEBRA_INTERFACES_GATHERCRS_HPP_
#define GEOS_LINEARALGEBRA_INTERFACES_GATHERCRS_HPP_

#include "common/GEOS_RAJA_Interface.hpp"
#include "common/MpiWrapper.hpp"

namespace geos
{

/// Gather each backend's local CSR rows in their native memory space directly
/// into the root's buffers. Counts and displacements are MPI host arguments.
template< typename POLICY, typename MATRIX, typename OFFSET, typename COLUMN >
void gatherCRS( MATRIX const & mat, int root, LvArray::MemorySpace space,
                arrayView1d< OFFSET > const & rowOffsets,
                arrayView1d< COLUMN > const & colIndices,
                arrayView1d< real64 > const & values )
{
  int const rank = MpiWrapper::commRank( mat.comm() );
  int const n = MpiWrapper::commSize( mat.comm() );
  int const rows = LvArray::integerConversion< int >( mat.numLocalRows() );
  int const entries = LvArray::integerConversion< int >( mat.numLocalNonzeros() );

  // Send the terminal offset exactly once, even if the final rank owns no rows.
  int const offsetsToSend = LvArray::integerConversion< int >( size_t( rows ) + ( rank == n - 1 ) );
  array1d< int > rowCounts, entryCounts;
  MpiWrapper::allGather( offsetsToSend, rowCounts, mat.comm() );
  MpiWrapper::allGather( entries, entryCounts, mat.comm() );
  array1d< int > rowStarts( n + 1 ), entryStarts( n + 1 );
  for( int r = 0; r < n; ++r )
  {
    rowStarts[r+1] = LvArray::integerConversion< int >( size_t( rowStarts[r] ) + rowCounts[r] );
    entryStarts[r+1] = LvArray::integerConversion< int >( size_t( entryStarts[r] ) + entryCounts[r] );
  }
  if( rank == root )
  {
    GEOS_ERROR_IF_NE( rowOffsets.size(), rowStarts[n] );
    GEOS_ERROR_IF_NE( colIndices.size(), entryStarts[n] );
    GEOS_ERROR_IF_NE( values.size(), entryStarts[n] );
  }

  array1d< OFFSET > localOffsets;
  array1d< COLUMN > localColumns;
  array1d< real64 > localValues;
  localOffsets.resizeWithoutInitializationOrDestruction( space, LvArray::integerConversion< localIndex >( size_t( rows ) + 1 ) );
  localColumns.resizeWithoutInitializationOrDestruction( space, entries );
  localValues.resizeWithoutInitializationOrDestruction( space, entries );
  typename MATRIX::Export localExport;
  localExport.exportCRS( mat, localOffsets.toView(), localColumns.toView(), localValues.toView() );
  OFFSET * offsets = localOffsets.data();
  OFFSET const first = entryStarts[rank];
  forAll< POLICY >( offsetsToSend, [=] GEOS_HOST_DEVICE ( localIndex i )
  {
    offsets[i] += first;
  } );

  MPI_CHECK_ERROR( MpiWrapper::gatherv( offsets, offsetsToSend, MpiWrapper::bufferData( rowOffsets, true ),
                                        rowCounts.data(), rowStarts.data(), root, mat.comm() ) );
  MPI_CHECK_ERROR( MpiWrapper::gatherv( localColumns.data(), entries, MpiWrapper::bufferData( colIndices, true ),
                                        entryCounts.data(), entryStarts.data(), root, mat.comm() ) );
  MPI_CHECK_ERROR( MpiWrapper::gatherv( localValues.data(), entries, MpiWrapper::bufferData( values, true ),
                                        entryCounts.data(), entryStarts.data(), root, mat.comm() ) );
}

} // namespace geos

#endif
