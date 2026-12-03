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
 * @file PetscExport.cpp
 */

#include "PetscExport.hpp"
#include "linearAlgebra/interfaces/GatherCRS.hpp"

#include "common/MpiWrapper.hpp"
#include "linearAlgebra/interfaces/petsc/PetscMatrix.hpp"

#include <petsc.h>

namespace geos
{

PetscExport::PetscExport() = default;

PetscExport::PetscExport( PetscMatrix const & mat,
                          integer targetRank )
  : m_vectors( mat.numLocalRows(), targetRank, mat.comm() )
{
  if( targetRank < 0 || MpiWrapper::gpuAwareMPI() )
  {
    return;
  }
  globalIndex const numGlobalRows = mat.numGlobalRows();

  int const rank = MpiWrapper::commRank( mat.comm() );
  localIndex const N = ( rank == m_vectors.root() ) ? numGlobalRows : 0;

  GEOS_LAI_CHECK_ERROR( ISCreateStride( PETSC_COMM_SELF, N, 0, 1, &m_indexSet ) );
}

PetscExport::~PetscExport()
{
  ISDestroy( &m_indexSet );
}

template< typename OFFSET_TYPE, typename COLUMN_TYPE >
void PetscExport::exportCRS( PetscMatrix const & mat,
                             arrayView1d< OFFSET_TYPE > const & rowOffsets,
                             arrayView1d< COLUMN_TYPE > const & colIndices,
                             arrayView1d< real64 > const & values ) const
{
  if( m_vectors.root() >= 0 && MpiWrapper::gpuAwareMPI() )
  {
    gatherCRS< serialPolicy >( mat, m_vectors.root(), hostMemorySpace, rowOffsets, colIndices, values );
    return;
  }

  int const rank = MpiWrapper::commRank( mat.comm() );

  // import on target rank if needed, or extract diag+offdiag part in each rank
  Mat * submat; // needed by MatCreateSubMatrices API
  Mat localMatrix;

  rowOffsets.move( hostMemorySpace, false );
  colIndices.move( hostMemorySpace, false );
  values.move( hostMemorySpace, false );

  if( m_vectors.root() < 0 )
  {
    GEOS_LAI_CHECK_ERROR( MatMPIAIJGetLocalMat( mat.unwrapped(), MAT_INITIAL_MATRIX, &localMatrix ) );
  }
  else
  {
    GEOS_LAI_CHECK_ERROR( MatCreateSubMatrices( mat.unwrapped(), rank == m_vectors.root() ? 1 : 0,
                                                &m_indexSet, &m_indexSet, MAT_INITIAL_MATRIX, &submat ) );
    localMatrix = rank == m_vectors.root() ? submat[0] : nullptr;
  }

  // export the raw CRS data
  if( m_vectors.root() < 0 || m_vectors.root() == rank )
  {
    PetscInt numRows;
    PetscInt const * ia;
    PetscInt const * ja;
    PetscBool status;
    GEOS_LAI_CHECK_ERROR( MatGetRowIJ( localMatrix, 0, PETSC_FALSE, PETSC_FALSE, &numRows, &ia, &ja, &status ) );
    GEOS_ERROR_IF( !status, "PetscExtract: MatGetRowIJ reported an error" );

    real64 const * va;
    GEOS_LAI_CHECK_ERROR( MatSeqAIJGetArrayRead( localMatrix, &va ) );

    MatInfo info;
    GEOS_LAI_CHECK_ERROR( MatGetInfo( localMatrix, MAT_LOCAL, &info ) );
    PetscInt const numNz = static_cast< PetscInt >( info.nz_used );

    std::transform( ia, ia + numRows + 1, rowOffsets.data(), LvArray::integerConversion< OFFSET_TYPE, PetscInt > );
    std::transform( ja, ja + numNz, colIndices.data(), LvArray::integerConversion< COLUMN_TYPE, PetscInt > );
    std::copy( va, va + numNz, values.data() );

    GEOS_LAI_CHECK_ERROR( MatSeqAIJRestoreArrayRead( localMatrix, &va ) );
    GEOS_LAI_CHECK_ERROR( MatRestoreRowIJ( localMatrix, 0, PETSC_FALSE, PETSC_FALSE, &numRows, &ia, &ja, &status ) );
  }

  if( m_vectors.root() < 0 )
  {
    GEOS_LAI_CHECK_ERROR( MatDestroy( &localMatrix ));
  }
  else
  {
    GEOS_LAI_CHECK_ERROR( MatDestroySubMatrices( rank == m_vectors.root() ? 1 : 0, &submat ) );
  }
}

void PetscExport::exportVector( PetscVector const & vec,
                                arrayView1d< real64 > const & values ) const
{
  if( m_vectors.root() >= 0 )
  {
    m_vectors.gather( vec.values(), values, vec.comm() );
    return;
  }
  arrayView1d< real64 const > const data = vec.values();
  data.move( hostMemorySpace, false );
  values.move( hostMemorySpace, true );
  std::copy( data.begin(), data.end(), values.data() );
}

void PetscExport::importVector( arrayView1d< const real64 > const & values,
                                PetscVector & vec ) const
{
  if( m_vectors.root() >= 0 )
  {
    m_vectors.scatter( values, vec.open(), vec.comm() );
    vec.close();
    return;
  }
  arrayView1d< real64 > const data = vec.open();
  data.move( hostMemorySpace, true );
  values.move( hostMemorySpace, false );
  std::copy( values.begin(), values.end(), data.begin() );
  vec.close();
}

/**
 * Explicit template instantiation macro for PetscExport::exportCRS.
 * We need to explicitly instantiate this function template because:
 * - we want CRS consumers to specify their own destination buffer types;
 * - we're "hiding" PETSc headers from being included by consumer code.
 */
#define INST_PETSC_EXPORT_CRS( OFFSET_TYPE, COLUMN_TYPE ) \
  template void \
  PetscExport::exportCRS< OFFSET_TYPE, COLUMN_TYPE >( PetscMatrix const &, \
                                                      arrayView1d< OFFSET_TYPE > const &, \
                                                      arrayView1d< COLUMN_TYPE > const &, \
                                                      arrayView1d< real64 > const & ) const

// Add other instantiations as needed (only use built-in types)
INST_PETSC_EXPORT_CRS( int, int );
INST_PETSC_EXPORT_CRS( long, long );
INST_PETSC_EXPORT_CRS( long long, long long );

#undef INST_PETSC_EXPORT_CRS

} // namespace geos
