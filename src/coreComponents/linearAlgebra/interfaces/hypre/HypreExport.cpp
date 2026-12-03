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
 * @file HypreExport.cpp
 */

#include "HypreExport.hpp"
#include "linearAlgebra/interfaces/GatherCRS.hpp"

#include "common/MpiWrapper.hpp"
#include "linearAlgebra/interfaces/hypre/HypreMatrix.hpp"
#include "linearAlgebra/interfaces/hypre/HypreUtils.hpp"
#include "LvArray/src/sortedArrayManipulation.hpp"

#include <_hypre_parcsr_mv.h>
#include <_hypre_IJ_mv.h>
#include <algorithm>

namespace geos
{

HypreExport::HypreExport() = default;

HypreExport::HypreExport( HypreMatrix const & mat,
                          integer const targetRank )
  : m_vectors( mat.numLocalRows(), targetRank, mat.comm() )
{}

namespace
{

template< typename T >
void exportArray( HYPRE_MemoryLocation const location,
                  T const * const src,
                  arrayView1d< T > const & dst )
{
  // hypre does not maintain const-correctness of its APIs, hence the const_cast<>
  dst.move( hypre::getLvArrayMemorySpace( location ), true );
  hypre_TMemcpy( dst.data(), const_cast< T * >( src ), T, dst.size(), location, location );
}

template< typename T >
void exportArray( HYPRE_MemoryLocation const location,
                  arrayView1d< T const > const & src,
                  T * const dst )
{
  // hypre does not maintain const-correctness of its APIs, hence the const_cast<>
  src.move( hypre::getLvArrayMemorySpace( location ), false );
  hypre_TMemcpy( dst, const_cast< T * >( src.data() ), T, src.size(), location, location );
}

template< typename T, typename U >
void exportArray( HYPRE_MemoryLocation const location,
                  T const * const src,
                  arrayView1d< U > const & dst )
{
  if( location == HYPRE_MEMORY_HOST )
  {
    dst.move( hostMemorySpace, true );
    std::transform( src, src + dst.size(), dst.begin(),
                    []( T const v ) { return static_cast< U >( v ); } );
  }
  else // src is on device
  {
    forAll< hypre::execPolicy >( dst.size(), [dst, src] GEOS_HYPRE_DEVICE ( localIndex const i )
    {
      dst[i] = static_cast< U >( src[i] );
    } );
  }
}

template< typename T, typename U >
void exportArray( HYPRE_MemoryLocation const location,
                  arrayView1d< T const > const & src,
                  U * const dst )
{
  if( location == HYPRE_MEMORY_HOST )
  {
    src.move( hostMemorySpace, false );
    std::transform( src.begin(), src.end(), dst,
                    []( T const v ) { return static_cast< U >( v ); } );
  }
  else // dst is on device
  {
    forAll< hypre::execPolicy >( src.size(), [dst, src] GEOS_HYPRE_DEVICE ( localIndex const i )
    {
      dst[i] = static_cast< U >( src[i] );
    } );
  }
}

} // namespace

template< typename OFFSET_TYPE, typename COLUMN_TYPE >
void HypreExport::exportCRS( HypreMatrix const & mat,
                             arrayView1d< OFFSET_TYPE > const & rowOffsets,
                             arrayView1d< COLUMN_TYPE > const & colIndices,
                             arrayView1d< real64 > const & values ) const
{
  int const rank = MpiWrapper::commRank( mat.comm() );

  if( m_vectors.root() >= 0 && MpiWrapper::gpuAwareMPI() && hypre_ParCSRMatrixMemoryLocation( mat.unwrapped() ) == HYPRE_MEMORY_DEVICE )
  {
    gatherCRS< hypre::execPolicy >( mat, m_vectors.root(), hypre::memorySpace, rowOffsets, colIndices, values );
    return;
  }

  // import on target rank if needed, or extract diag+offd part in each rank
  hypre_CSRMatrix * const localMatrix = m_vectors.root() < 0
                                      ? hypre_MergeDiagAndOffd( mat.unwrapped() )
                                      : hypre_ParCSRMatrixToCSRMatrixAll( mat.unwrapped() );
  GEOS_ERROR_IF( rank == m_vectors.root() && !localMatrix, "HypreExport: matrix is empty on target rank" );

  if( m_vectors.root() < 0 || m_vectors.root() == rank )
  {
    HYPRE_Int const numRow = hypre_CSRMatrixNumRows( localMatrix );
    HYPRE_Int const numNz  = hypre_CSRMatrixNumNonzeros( localMatrix );

    GEOS_LAI_ASSERT_EQ( rowOffsets.size(), numRow + 1 );
    GEOS_LAI_ASSERT_EQ( colIndices.size(), numNz );
    GEOS_LAI_ASSERT_EQ( values.size(), numNz );

    HYPRE_MemoryLocation const location = hypre_CSRMatrixMemoryLocation( localMatrix );

    exportArray( location, hypre_CSRMatrixI( localMatrix ), rowOffsets );
    exportArray( location, hypre_CSRMatrixData( localMatrix ), values );

    // We have to handle two cases differently because hypre uses two different struct members
    // (j/big_j) to store the column indices depending on how we obtained the local matrix.
    if( m_vectors.root() < 0 )
    {
      exportArray( location, hypre_CSRMatrixBigJ( localMatrix ), colIndices );
    }
    else
    {
      exportArray( location, hypre_CSRMatrixJ( localMatrix ), colIndices );
    }

    // Sort the values by column index after copying (some solvers expect this)
    forAll< hypre::execPolicy >( numRow, [rowOffsets, colIndices, values] GEOS_HYPRE_DEVICE ( HYPRE_Int const i )
    {
      LvArray::sortedArrayManipulation::dualSort( colIndices.data() + rowOffsets[i],
                                                  colIndices.data() + rowOffsets[i + 1],
                                                  values.data() + rowOffsets[i] );
    } );
  }

  GEOS_LAI_CHECK_ERROR( hypre_CSRMatrixDestroy( localMatrix ) );
}

void HypreExport::exportVector( HypreVector const & vec,
                                arrayView1d< real64 > const & values ) const
{
  if( m_vectors.root() >= 0 )
  {
    m_vectors.gather( vec.values(), values, vec.comm() );
    return;
  }
  auto * local = hypre_ParVectorLocalVector( vec.unwrapped() );
  GEOS_LAI_ASSERT_EQ( values.size(), vec.localSize() );
  exportArray( hypre_VectorMemoryLocation( local ), hypre_VectorData( local ), values );
}

void HypreExport::importVector( arrayView1d< real64 const > const & values,
                                HypreVector & vec ) const
{
  if( m_vectors.root() >= 0 )
  {
    m_vectors.scatter( values, vec.open(), vec.comm() );
    vec.close();
    return;
  }
  auto * local = hypre_ParVectorLocalVector( vec.unwrapped() );
  GEOS_LAI_ASSERT_EQ( values.size(), vec.localSize() );
  exportArray( hypre_VectorMemoryLocation( local ), values, hypre_VectorData( local ) );
  vec.touch();
}

/**
 * Explicit template instantiation macro for HypreExport::exportCRS.
 * We need to explicitly instantiate this function template because:
 * - we want CRS consumers to specify their own destination buffer types;
 * - we're "hiding" Hypre headers from being included by consumer code.
 */
#define INST_HYPRE_EXPORT_CRS( OFFSET_TYPE, COLUMN_TYPE ) \
  template void \
  HypreExport::exportCRS< OFFSET_TYPE, COLUMN_TYPE >( HypreMatrix const &, \
                                                      arrayView1d< OFFSET_TYPE > const &, \
                                                      arrayView1d< COLUMN_TYPE > const &, \
                                                      arrayView1d< real64 > const & ) const

// Add other instantiations as needed (only use built-in types)
INST_HYPRE_EXPORT_CRS( int, int );
INST_HYPRE_EXPORT_CRS( long, long );
INST_HYPRE_EXPORT_CRS( long long, long long );

#undef INST_HYPRE_EXPORT_CRS

} // namespace geos
