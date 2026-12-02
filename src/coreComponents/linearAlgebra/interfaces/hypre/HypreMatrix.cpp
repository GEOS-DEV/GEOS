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
 * @file HypreMatrix.cpp
 */

#include "HypreMatrix.hpp"

#include "common/TimingMacros.hpp"
#include "common/GeosxConfig.hpp"
#include "codingUtilities/Utilities.hpp"
#include "linearAlgebra/DofManager.hpp"
#include "linearAlgebra/interfaces/hypre/HypreKernels.hpp"
#include "linearAlgebra/interfaces/hypre/HypreUtils.hpp"
#include "LvArray/src/output.hpp"

#include "HYPRE.h"
#include "_hypre_IJ_mv.h"
#include "_hypre_parcsr_mv.h"

#include <cstdlib>
#include <functional>
#include <cstring>
#include <iomanip>
#include <numeric>
#include <algorithm>

namespace geos
{

// Helper function that performs the following sequence of IJMatrix
// call: Create, SetObjectType, Initialize.
static void initialize( MPI_Comm const & comm,
                        HYPRE_BigInt const & ilower,
                        HYPRE_BigInt const & iupper,
                        HYPRE_BigInt const & jlower,
                        HYPRE_BigInt const & jupper,
                        arrayView1d< HYPRE_Int const > const & ncols,
                        HYPRE_IJMatrix & ij_matrix )
{
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixCreate( comm,
                                              ilower,
                                              iupper,
                                              jlower,
                                              jupper,
                                              &ij_matrix ) );

  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixSetObjectType( ij_matrix, HYPRE_PARCSR ) );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixSetRowSizes( ij_matrix, ncols.data() ) );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixInitialize( ij_matrix ) );
}

#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
static void forceHypreComputeStreamSync()
{
#if !defined(HYPRE_RELEASE_NUMBER)
#error "HYPRE_RELEASE_NUMBER is required to select the HYPRE compute-stream API"
#elif HYPRE_RELEASE_NUMBER < 23300
  GEOS_LAI_CHECK_ERROR( hypre_ForceSyncComputeStream( hypre_handle() ) );
#else
  GEOS_LAI_CHECK_ERROR( hypre_ForceSyncComputeStream() );
#endif
}

static void copyOffdColumnMapToDevice( hypre_ParCSRMatrix * const matrix )
{
#if HYPRE_RELEASE_NUMBER < 30000
  // HYPRE 2.27 through 2.32 expose this helper as void.
  hypre_ParCSRMatrixCopyColMapOffdToDevice( matrix );
#else
  GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixCopyColMapOffdToDevice( matrix ) );
#endif
}
#endif

HypreMatrix::HypreMatrix()
  : LinearOperator(),
  MatrixBase()
{}

HypreMatrix::HypreMatrix( HypreMatrix const & src )
  : HypreMatrix()
{
  *this = src;
}

HypreMatrix::HypreMatrix( HypreMatrix && src ) noexcept
  : HypreMatrix()
{
  *this = std::move( src );
}

HypreMatrix & HypreMatrix::operator=( HypreMatrix const & src )
{
  if( &src != this )
  {
    reset();
    if( src.ready() )
    {
      // Copy parcsr matrix
      HYPRE_ParCSRMatrix const dst_parcsr = hypre_ParCSRMatrixClone( src.m_parcsr_mat, 1 );
      // Create IJ layer (with matrix closed)
      parCSRtoIJ( dst_parcsr );
    }
    m_dofManager = src.dofManager();
  }
  return *this;
}

HypreMatrix & HypreMatrix::operator=( HypreMatrix && src ) noexcept
{
  if( &src != this )
  {
    std::swap( m_ij_mat, src.m_ij_mat );
    std::swap( m_parcsr_mat, src.m_parcsr_mat );
    std::swap( m_nativeAssemblyRowsSorted, src.m_nativeAssemblyRowsSorted );
    std::swap( m_refreshPatternId, src.m_refreshPatternId );
    std::swap( m_refreshVerified, src.m_refreshVerified );
    MatrixBase::operator=( std::move( src ) );
  }
  return *this;
}

HypreMatrix::~HypreMatrix()
{
  reset();
}

void HypreMatrix::createWithGlobalSize( globalIndex const globalRows,
                                        globalIndex const globalCols,
                                        localIndex const maxEntriesPerRow,
                                        MPI_Comm const & comm )
{
  GEOS_LAI_ASSERT( closed() );
  GEOS_LAI_ASSERT_GE( globalRows, 0 );
  GEOS_LAI_ASSERT_GE( globalCols, 0 );
  GEOS_LAI_ASSERT_GE( maxEntriesPerRow, 0 );

  reset();

  HYPRE_Int const rank  = LvArray::integerConversion< HYPRE_Int >( MpiWrapper::commRank( comm ) );
  HYPRE_Int const nproc = LvArray::integerConversion< HYPRE_Int >( MpiWrapper::commSize( comm ) );

  HYPRE_Int const localRowSize = LvArray::integerConversion< HYPRE_Int >( globalRows / nproc );
  HYPRE_Int const rowResidual = LvArray::integerConversion< HYPRE_Int >( globalRows % nproc );

  HYPRE_Int const localColSize = LvArray::integerConversion< HYPRE_Int >( globalCols / nproc );
  HYPRE_Int const colResidual = LvArray::integerConversion< HYPRE_Int >( globalCols % nproc );

  HYPRE_BigInt const ilower = rank * localRowSize + ( rank == 0 ? 0 : rowResidual );
  HYPRE_BigInt const iupper = ilower + localRowSize + ( rank == 0 ? rowResidual : 0 ) - 1;
  HYPRE_BigInt const jlower = rank * localColSize + ( rank == 0 ? 0 : colResidual );
  HYPRE_BigInt const jupper = jlower + localColSize + ( rank == 0 ? colResidual : 0 ) - 1;

  array1d< HYPRE_Int > row_sizes;
  row_sizes.resizeDefault( LvArray::integerConversion< localIndex >( iupper - ilower + 1 ),
                           LvArray::integerConversion< HYPRE_Int >( maxEntriesPerRow ) );

  initialize( comm,
              ilower,
              iupper,
              jlower,
              jupper,
              row_sizes,
              m_ij_mat );
}

void HypreMatrix::create( CRSMatrixView< real64 const, globalIndex const > const & localMatrix,
                          localIndex const numLocalColumns,
                          MPI_Comm const & comm )
{
  GEOS_MARK_FUNCTION;

  // Copy, do not alias. localMatrix stores global column indices in a single
  // CRS row, while the assembled ParCSR object splits each row into DIAG and
  // OFFD CSR blocks with a retained off-diagonal column map. IJMatrixAddToValues2
  // therefore allocates backend-owned buffers. The consuming MatrixBase::create
  // overload forwards here, then releases a temporary CRS owner. Persistent
  // assembly matrices avoid this copy through createFromSparsity(), which builds
  // the split layout directly; this path serves the CRS fallback and throwaway
  // matrices.

  RAJA::ReduceMax< ReducePolicy< hypre::execPolicy >, localIndex > maxRowEntries( 0 );
  forAll< hypre::execPolicy >( localMatrix.numRows(),
                               [localMatrix, maxRowEntries] GEOS_HYPRE_DEVICE ( localIndex const row )
  {
    maxRowEntries.max( localMatrix.numNonZeros( row ) );
  } );

  createWithLocalSize( localMatrix.numRows(), numLocalColumns, maxRowEntries.get(), comm );
  globalIndex const rankOffset = ilower();

  array1d< HYPRE_BigInt > rows;
  rows.resizeWithoutInitializationOrDestruction( hypre::memorySpace, localMatrix.numRows() );

  array1d< HYPRE_Int > sizes;
  sizes.resizeWithoutInitializationOrDestruction( hypre::memorySpace, localMatrix.numRows() );

  array1d< HYPRE_Int > offsets;
  offsets.resizeWithoutInitializationOrDestruction( hypre::memorySpace, localMatrix.numRows() );

  auto const rowsView = rows.toView();
  auto const sizesView = sizes.toView();
  auto const offsetsView = offsets.toView();
  forAll< hypre::execPolicy >( localMatrix.numRows(),
                               [localMatrix, rankOffset, rowsView, sizesView, offsetsView] GEOS_HYPRE_DEVICE ( localIndex const row )
  {
    rowsView[row] = LvArray::integerConversion< HYPRE_BigInt >( row + rankOffset );
    sizesView[row] = LvArray::integerConversion< HYPRE_Int >( localMatrix.numNonZeros( row ) );
    offsetsView[row] = LvArray::integerConversion< HYPRE_Int >( localMatrix.getOffsets()[row] );
  } );

  // This is necessary so that localMatrix.getColumns() and localMatrix.getEntries() return device pointers
  localMatrix.move( hypre::memorySpace, false );

  open();
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "before HYPRE_IJMatrixAddToValues2" );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues2( m_ij_mat,
                                                    localMatrix.numRows(),
                                                    sizes.data(),
                                                    rows.data(),
                                                    offsets.data(),
                                                    localMatrix.getColumns(),
                                                    localMatrix.getEntries() ) );
  close();
}

namespace hypreDirectAssembly
{

/**
 * @brief Build the structure of a ParCSR matrix from a compressed sparsity pattern with kernels in the HYPRE memory space.
 * @param patternOffsets row offsets of the pattern (HYPRE memory space, length localRows + 1)
 * @param patternColumns sorted unique global columns of every row (HYPRE memory space)
 * @param patternNonZeros total number of entries
 * @param retireOldStorage called once the structure is known, just before HYPRE allocates the new coefficients
 * @return the new matrix, with initialized structure arrays and zeroed coefficients
 */
HYPRE_ParCSRMatrix buildDirectParCSR( localIndex const * const patternOffsets,
                                      globalIndex const * const patternColumns,
                                      globalIndex const patternNonZeros,
                                      localIndex const localRows,
                                      globalIndex const globalColumns,
                                      localIndex const localColumns,
                                      MPI_Comm const & comm,
                                      std::function< void() > const & retireOldStorage )
{
  // HYPRE stores the local dimensions and CSR offsets in HYPRE_Int.
  LvArray::integerConversion< HYPRE_Int >( localRows );
  LvArray::integerConversion< HYPRE_Int >( localColumns );
  globalIndex const globalRows = MpiWrapper::sum( static_cast< globalIndex >( localRows ), comm );
  globalIndex const globalColumnCount = MpiWrapper::sum( static_cast< globalIndex >( localColumns ), comm );
  GEOS_LAI_ASSERT_EQ( globalColumns, globalColumnCount );

  HYPRE_BigInt const firstRow = MpiWrapper::prefixSum< HYPRE_BigInt >( localRows, comm );
  HYPRE_BigInt const firstColumn = MpiWrapper::prefixSum< HYPRE_BigInt >( localColumns, comm );
  HYPRE_BigInt rowStarts[2] = { firstRow, firstRow + localRows };
  HYPRE_BigInt columnStarts[2] = { firstColumn, firstColumn + localColumns };

  // SparsityPattern insertion maintains sorted, unique columns in every row. Build the exact
  // DIAG/OFFD structure with kernels in the HYPRE memory space, so that on GPU builds the
  // pattern is moved to the device once and no host pass over the matrix entries is needed.
  // HYPRE allocates the coefficient arrays directly in its configured memory space below.
  GEOS_MARK_BEGIN( createFromSparsityStructure );
  HYPRE_BigInt const endColumn = firstColumn + localColumns;

  // Per-row DIAG/OFFD sizes (the last entry stays zero so that a scan yields the totals).
  array1d< HYPRE_Int > diagOffsets;
  array1d< HYPRE_Int > offdOffsets;
  diagOffsets.resizeWithoutInitializationOrDestruction( hypre::memorySpace, localRows + 1 );
  offdOffsets.resizeWithoutInitializationOrDestruction( hypre::memorySpace, localRows + 1 );
  auto const diagOffsetsView = diagOffsets.toView();
  auto const offdOffsetsView = offdOffsets.toView();

  RAJA::ReduceSum< ReducePolicy< hypre::execPolicy >, HYPRE_BigInt > nonemptyRowsSum( 0 );
  RAJA::ReduceSum< ReducePolicy< hypre::execPolicy >, HYPRE_BigInt > diagTotal( 0 );
  RAJA::ReduceSum< ReducePolicy< hypre::execPolicy >, HYPRE_BigInt > offdTotal( 0 );
  RAJA::ReduceSum< ReducePolicy< hypre::execPolicy >, HYPRE_BigInt > invalidSum( 0 );
  forAll< hypre::execPolicy >( localRows + 1,
                               [=] GEOS_HYPRE_DEVICE ( localIndex const row )
  {
    if( row == localRows )
    {
      diagOffsetsView[row] = 0;
      offdOffsetsView[row] = 0;
      return;
    }
    localIndex const rowBegin = patternOffsets[row];
    localIndex const rowSize = patternOffsets[row + 1] - rowBegin;
    globalIndex const * const columns = patternColumns + rowBegin;
    localIndex lo = 0;
    localIndex hi = rowSize;
    while( lo < hi )  // first column >= firstColumn
    {
      localIndex const mid = lo + ( hi - lo ) / 2;
      if( columns[mid] < firstColumn )
      {
        lo = mid + 1;
      }
      else
      {
        hi = mid;
      }
    }
    localIndex const diagBegin = lo;
    hi = rowSize;
    while( lo < hi )  // first column >= endColumn
    {
      localIndex const mid = lo + ( hi - lo ) / 2;
      if( columns[mid] < endColumn )
      {
        lo = mid + 1;
      }
      else
      {
        hi = mid;
      }
    }
    localIndex const diagCount = lo - diagBegin;
    diagOffsetsView[row] = LvArray::integerConversion< HYPRE_Int >( diagCount );
    offdOffsetsView[row] = LvArray::integerConversion< HYPRE_Int >( rowSize - diagCount );
    nonemptyRowsSum += ( rowSize > 0 ) ? 1 : 0;
    diagTotal += diagCount;
    offdTotal += rowSize - diagCount;

    // Sorted, unique and in-range columns are required by the structure built below.
    HYPRE_BigInt bad = 0;
    for( localIndex j = 0; j < rowSize; ++j )
    {
      globalIndex const column = columns[j];
      bad += ( column < 0 || column >= globalColumns || ( j > 0 && column <= columns[j - 1] ) ) ? 1 : 0;
    }
    invalidSum += bad;
  } );
  GEOS_ERROR_IF( invalidSum.get() != 0, "createFromSparsity: the sparsity pattern is not sorted, unique and in range" );
  HYPRE_BigInt const globalNonemptyRows = MpiWrapper::sum( nonemptyRowsSum.get(), comm );

  RAJA::exclusive_scan_inplace< hypre::execPolicy >( RAJA::make_span( diagOffsets.data(), localRows + 1 ) );
  RAJA::exclusive_scan_inplace< hypre::execPolicy >( RAJA::make_span( offdOffsets.data(), localRows + 1 ) );
  HYPRE_Int const numDiagNonzeros = LvArray::integerConversion< HYPRE_Int >( diagTotal.get() );
  HYPRE_Int const numOffdNonzeros = LvArray::integerConversion< HYPRE_Int >( offdTotal.get() );
  GEOS_LAI_ASSERT_EQ( static_cast< globalIndex >( diagTotal.get() + offdTotal.get() ), patternNonZeros );

  // Sorted list of the distinct off-process columns (the column map of the OFFD block).
  array1d< HYPRE_BigInt > offdMapDevice;
  HYPRE_Int numOffdColumns = 0;
  if( numOffdNonzeros > 0 )
  {
    array1d< HYPRE_BigInt > offdGlobal;
    offdGlobal.resizeWithoutInitializationOrDestruction( hypre::memorySpace, numOffdNonzeros );
    auto const offdGlobalView = offdGlobal.toView();
    forAll< hypre::execPolicy >( localRows,
                                 [=] GEOS_HYPRE_DEVICE ( localIndex const row )
    {
      localIndex const rowBegin = patternOffsets[row];
      localIndex const rowSize = patternOffsets[row + 1] - rowBegin;
      globalIndex const * const columns = patternColumns + rowBegin;
      HYPRE_Int out = offdOffsetsView[row];
      for( localIndex j = 0; j < rowSize; ++j )
      {
        globalIndex const column = columns[j];
        if( column < firstColumn || column >= endColumn )
        {
          offdGlobalView[out++] = LvArray::integerConversion< HYPRE_BigInt >( column );
        }
      }
    } );
    RAJA::stable_sort< hypre::execPolicy >( RAJA::make_span( offdGlobal.data(), numOffdNonzeros ) );

    array1d< HYPRE_Int > position;
    position.resizeWithoutInitializationOrDestruction( hypre::memorySpace, numOffdNonzeros );
    auto const positionView = position.toView();
    RAJA::ReduceSum< ReducePolicy< hypre::execPolicy >, HYPRE_Int > uniqueSum( 0 );
    forAll< hypre::execPolicy >( numOffdNonzeros,
                                 [=] GEOS_HYPRE_DEVICE ( localIndex const i )
    {
      HYPRE_Int const isFirst = ( i == 0 || offdGlobalView[i] != offdGlobalView[i - 1] ) ? 1 : 0;
      positionView[i] = isFirst;
      uniqueSum += isFirst;
    } );
    numOffdColumns = uniqueSum.get();
    RAJA::exclusive_scan_inplace< hypre::execPolicy >( RAJA::make_span( position.data(), numOffdNonzeros ) );

    offdMapDevice.resizeWithoutInitializationOrDestruction( hypre::memorySpace, numOffdColumns );
    auto const offdMapView = offdMapDevice.toView();
    forAll< hypre::execPolicy >( numOffdNonzeros,
                                 [=] GEOS_HYPRE_DEVICE ( localIndex const i )
    {
      if( i == 0 || offdGlobalView[i] != offdGlobalView[i - 1] )
      {
        offdMapView[positionView[i]] = offdGlobalView[i];
      }
    } );
  }

  // All users of the old storage have completed. Retire it before allocating
  // coefficients for the new topology, rather than overlapping both value arrays.
  retireOldStorage();
  HYPRE_ParCSRMatrix const nativeMatrix = hypre_ParCSRMatrixCreate( comm,
                                                                    globalRows,
                                                                    globalColumns,
                                                                    rowStarts,
                                                                    columnStarts,
                                                                    numOffdColumns,
                                                                    numDiagNonzeros,
                                                                    numOffdNonzeros );
  GEOS_LAI_ASSERT( nativeMatrix != nullptr );
  GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixInitialize_v2( nativeMatrix, hypre::memoryLocation ) );

  hypre_CSRMatrix * const diag = hypre_ParCSRMatrixDiag( nativeMatrix );
  hypre_CSRMatrix * const offd = hypre_ParCSRMatrixOffd( nativeMatrix );
  HYPRE_Int * const diagI = hypre_CSRMatrixI( diag );
  HYPRE_Int * const diagJ = hypre_CSRMatrixJ( diag );
  HYPRE_Int * const offdI = hypre_CSRMatrixI( offd );
  HYPRE_Int * const offdJ = hypre_CSRMatrixJ( offd );
  auto const offdMapConstView = offdMapDevice.toViewConst();
  forAll< hypre::execPolicy >( localRows + 1,
                               [=] GEOS_HYPRE_DEVICE ( localIndex const row )
  {
    diagI[row] = diagOffsetsView[row];
    offdI[row] = offdOffsetsView[row];
    if( row == localRows )
    {
      return;
    }

    localIndex const rowBegin = patternOffsets[row];
    localIndex const rowSize = patternOffsets[row + 1] - rowBegin;
    globalIndex const * const columns = patternColumns + rowBegin;
    HYPRE_BigInt const globalRow = firstRow + row;
    HYPRE_Int diagOut = diagOffsetsView[row];
    HYPRE_Int offdOut = offdOffsetsView[row];

    // HYPRE keeps the diagonal entry first in each row of a square DIAG block.
    bool const rowDiagonalIsLocal = globalRow >= firstColumn && globalRow < endColumn;
    localIndex diagonalPosition = -1;
    if( rowDiagonalIsLocal )
    {
      localIndex lo = 0;
      localIndex hi = rowSize;
      while( lo < hi )
      {
        localIndex const mid = lo + ( hi - lo ) / 2;
        if( columns[mid] < globalRow )
        {
          lo = mid + 1;
        }
        else
        {
          hi = mid;
        }
      }
      if( lo < rowSize && columns[lo] == globalRow )
      {
        diagonalPosition = lo;
        diagJ[diagOut++] = LvArray::integerConversion< HYPRE_Int >( globalRow - firstColumn );
      }
    }

    for( localIndex j = 0; j < rowSize; ++j )
    {
      globalIndex const column = columns[j];
      if( column >= firstColumn && column < endColumn )
      {
        if( j != diagonalPosition )
        {
          diagJ[diagOut++] = LvArray::integerConversion< HYPRE_Int >( column - firstColumn );
        }
      }
      else
      {
        localIndex lo = 0;
        localIndex hi = numOffdColumns;
        while( lo < hi )
        {
          localIndex const mid = lo + ( hi - lo ) / 2;
          if( offdMapConstView[mid] < column )
          {
            lo = mid + 1;
          }
          else
          {
            hi = mid;
          }
        }
        offdJ[offdOut++] = LvArray::integerConversion< HYPRE_Int >( lo );
      }
    }
  } );
  if( numOffdColumns > 0 )
  {
    offdMapDevice.move( hostMemorySpace, false );
    std::copy( offdMapDevice.begin(), offdMapDevice.end(), hypre_ParCSRMatrixColMapOffd( nativeMatrix ) );
  }
  parallelDeviceSync();
  GEOS_MARK_END( createFromSparsityStructure );

#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  copyOffdColumnMapToDevice( nativeMatrix );
#endif
  hypre_ParCSRMatrixGlobalNumRownnz( nativeMatrix ) = globalNonemptyRows;
  return nativeMatrix;
}

} // namespace hypreDirectAssembly

void HypreMatrix::retirePendingWork()
{
  // The old IJ handle owns native storage and may still be referenced by pending
  // solver work. Retire that work before parCSRtoIJ() eventually destroys it.
  parallelDeviceSync();
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  forceHypreComputeStreamSync();
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "before replacing the direct ParCSR matrix" );
#endif
}

void HypreMatrix::createFromSparsity( SparsityPattern< globalIndex > && pattern,
                                      localIndex const localColumns,
                                      MPI_Comm const & comm )
{
  GEOS_MARK_FUNCTION;
  GEOS_LAI_ASSERT( closed() );
  GEOS_LAI_ASSERT( supportsDirectAssembly );
  GEOS_LAI_ASSERT_GE( localColumns, 0 );
  retirePendingWork();

  // The kernels read the compressed rows through raw offsets and columns.
  pattern.compress();
  localIndex const localRows = pattern.numRows();
  globalIndex const globalColumns = pattern.numColumns();
  globalIndex const patternNonZeros = pattern.numNonZeros();
  pattern.move( hypre::memorySpace, false );
  HYPRE_ParCSRMatrix const nativeMatrix =
    hypreDirectAssembly::buildDirectParCSR( pattern.getOffsets(), pattern.getColumns(), patternNonZeros,
                                            localRows, globalColumns, localColumns, comm, [this] { reset(); } );
  adoptDirectParCSR( nativeMatrix );
  // The native graph is independent of the input pattern. Complete the consuming
  // handoff now, rather than retaining its index buffers until the caller returns.
  pattern = SparsityPattern< globalIndex >{};
}

void HypreMatrix::createFromSparsity( DeviceSparsityPattern && pattern,
                                      localIndex const localColumns,
                                      MPI_Comm const & comm )
{
  GEOS_MARK_FUNCTION;
  GEOS_LAI_ASSERT( closed() );
  GEOS_LAI_ASSERT( supportsDirectAssembly );
  GEOS_LAI_ASSERT_GE( localColumns, 0 );
  retirePendingWork();

  localIndex const localRows = pattern.numRows();
  globalIndex const patternNonZeros = LvArray::integerConversion< globalIndex >( pattern.columns.size() );
  pattern.offsets.move( hypre::memorySpace, false );
  pattern.columns.move( hypre::memorySpace, false );
  HYPRE_ParCSRMatrix const nativeMatrix =
    hypreDirectAssembly::buildDirectParCSR( pattern.offsets.data(), pattern.columns.data(), patternNonZeros,
                                            localRows, pattern.numColumns, localColumns, comm, [this] { reset(); } );
  adoptDirectParCSR( nativeMatrix );
  pattern = DeviceSparsityPattern{};
}

void HypreMatrix::adoptDirectParCSR( HYPRE_ParCSRMatrix const nativeMatrix )
{
  hypre_CSRMatrix * const diag = hypre_ParCSRMatrixDiag( nativeMatrix );
  hypre_CSRMatrix * const offd = hypre_ParCSRMatrixOffd( nativeMatrix );
  GEOS_LAI_CHECK_ERROR( hypre_CSRMatrixSetRownnz( diag ) );
  GEOS_LAI_CHECK_ERROR( hypre_CSRMatrixSetRownnz( offd ) );
  GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixSetNumNonzeros( nativeMatrix ) );
  GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixSetDNumNonzeros( nativeMatrix ) );

  // Copies to device memory can be asynchronous; keep the host structure staging alive
  // until the HYPRE stream has completed. Coefficient arrays were never copied.
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  forceHypreComputeStreamSync();
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "after direct ParCSR structure initialization" );
#endif

  parCSRtoIJ( nativeMatrix );
  // parCSRtoIJ() wraps the preassembled object without converting its row structure.
  // The binary-search layout is valid for equal row/column partition starts.
  m_nativeAssemblyRowsSorted = hypre_ParCSRMatrixFirstRowIndex( nativeMatrix ) == hypre_ParCSRMatrixFirstColDiag( nativeMatrix );
}


bool HypreMatrix::nativeAssemblyEnabled( bool const deviceSafe )
{
  if constexpr ( !supportsDirectAssembly )
  {
    GEOS_UNUSED_VAR( deviceSafe );
    return false;
  }
  else
  {
    constexpr bool deviceBuild = hypre::memoryLocation == HYPRE_MEMORY_DEVICE;
    // GEOS_HYPRE_DIRECT_ASSEMBLY=0 forces the CRS fallback; read on every call so that tests can toggle it.
    char const * const value = std::getenv( "GEOS_HYPRE_DIRECT_ASSEMBLY" );
    bool const disabled = value != nullptr && ( std::strcmp( value, "0" ) == 0 ||
                                                std::strcmp( value, "off" ) == 0 ||
                                                std::strcmp( value, "false" ) == 0 );
    return !disabled && ( deviceSafe || !deviceBuild );
  }
}

AssemblyMatrixView HypreMatrix::assemblyView() const
{
  GEOS_LAI_ASSERT( supportsDirectAssembly );
  GEOS_LAI_ASSERT( created() && assembled() );

  hypre::CSRData< false > const diag{ hypre_ParCSRMatrixDiag( m_parcsr_mat ) };
  hypre::CSRData< false > const offd{ hypre_ParCSRMatrixOffd( m_parcsr_mat ) };
  return AssemblyMatrixView::fromSplitCSR( diag.nrow,
                                           numGlobalCols(),
                                           numLocalCols(),
                                           jlower(),
                                           reinterpret_cast< std::int32_t const * >( diag.rowptr ),
                                           reinterpret_cast< std::int32_t const * >( diag.colind ),
                                           diag.values,
                                           reinterpret_cast< std::int32_t const * >( offd.rowptr ),
                                           reinterpret_cast< std::int32_t const * >( offd.colind ),
                                           offd.values,
                                           reinterpret_cast< globalIndex const * >( hypre::getOffdColumnMap( m_parcsr_mat ) ),
                                           offd.ncol,
                                           m_nativeAssemblyRowsSorted,
                                           hypre::memoryLocation == HYPRE_MEMORY_DEVICE );
}

// Direct assembly changes the coefficients in place. HYPRE can keep copies of the values
// that it derives from them: sorted data, triangular-solve data and transposes.
// Remove these copies so that HYPRE builds them again from the new values.
static void invalidateDerivedValueCopies( hypre_ParCSRMatrix * const matrix )
{
#if defined(HYPRE_USING_CUSPARSE) || defined(HYPRE_USING_ROCSPARSE) || defined(HYPRE_USING_ONEMKLSPARSE)
  hypre_CSRMatrix * const blocks[2] = { hypre_ParCSRMatrixDiag( matrix ), hypre_ParCSRMatrixOffd( matrix ) };
  for( hypre_CSRMatrix * const block : blocks )
  {
    if( block != nullptr )
    {
      HYPRE_MemoryLocation const location = hypre_CSRMatrixMemoryLocation( block );
      hypre_TFree( hypre_CSRMatrixSortedData( block ), location );
      hypre_TFree( hypre_CSRMatrixSortedJ( block ), location );
      hypre_CsrsvDataDestroy( hypre_CSRMatrixCsrsvData( block ) );
      hypre_CSRMatrixCsrsvData( block ) = nullptr;
    }
  }
#endif
  if( hypre_ParCSRMatrixDiagT( matrix ) != nullptr )
  {
    hypre_CSRMatrixDestroy( hypre_ParCSRMatrixDiagT( matrix ) );
    hypre_ParCSRMatrixDiagT( matrix ) = nullptr;
  }
  if( hypre_ParCSRMatrixOffdT( matrix ) != nullptr )
  {
    hypre_CSRMatrixDestroy( hypre_ParCSRMatrixOffdT( matrix ) );
    hypre_ParCSRMatrixOffdT( matrix ) = nullptr;
  }
}

void HypreMatrix::beginAssembly()
{
  GEOS_LAI_ASSERT( supportsDirectAssembly );
  GEOS_LAI_ASSERT( created() && assembled() );
  parallelDeviceSync();
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  forceHypreComputeStreamSync();
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "before direct ParCSR assembly" );
#endif
  invalidateDerivedValueCopies( m_parcsr_mat );
  m_closed = false;
}

void HypreMatrix::endAssembly()
{
  GEOS_LAI_ASSERT( supportsDirectAssembly );
  GEOS_LAI_ASSERT( created() && assembled() );
  parallelDeviceSync();
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "after direct ParCSR assembly" );
#endif
  invalidateDerivedValueCopies( m_parcsr_mat );
  m_closed = true;
}

bool HypreMatrix::refreshValues( CRSMatrixView< real64 const, globalIndex const > const & localMatrix,
                                 std::uint64_t const patternId )
{
  GEOS_MARK_FUNCTION;

  if( patternId == 0 || patternId != m_refreshPatternId || !created() || !assembled() || !closed() ||
      localMatrix.numRows() != numLocalRows() )
  {
    return false;
  }

  parallelDeviceSync();
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  forceHypreComputeStreamSync();
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "before refreshing the ParCSR values" );
#endif

  hypre::CSRData< false > const diag{ hypre_ParCSRMatrixDiag( m_parcsr_mat ) };
  hypre::CSRData< false > const offd{ hypre_ParCSRMatrixOffd( m_parcsr_mat ) };
  HYPRE_BigInt const * const colMap = offd.ncol > 0 ? hypre::getOffdColumnMap( m_parcsr_mat ) : nullptr;
  HYPRE_BigInt const firstColumn = LvArray::integerConversion< HYPRE_BigInt >( jlower() );
  HYPRE_BigInt const endColumn = firstColumn + LvArray::integerConversion< HYPRE_BigInt >( numLocalCols() );
  bool const verify = !m_refreshVerified;

  // The CRS arrays must be where the HYPRE arrays are.
  localMatrix.move( hypre::memorySpace, false );

  RAJA::ReduceSum< ReducePolicy< hypre::execPolicy >, int > mismatches( 0 );
  forAll< hypre::execPolicy >( localMatrix.numRows(),
                               [localMatrix, diag, offd, colMap, firstColumn, endColumn, verify, mismatches]
                               GEOS_HYPRE_DEVICE ( localIndex const row )
  {
    HYPRE_Int const diagBegin = diag.rowptr[row];
    HYPRE_Int const diagEnd = diag.rowptr[row + 1];
    HYPRE_Int diagPos = diagBegin;
    HYPRE_Int offdPos = offd.ncol > 0 ? offd.rowptr[row] : 0;
    HYPRE_Int const offdEnd = offd.ncol > 0 ? offd.rowptr[row + 1] : 0;
    // HYPRE keeps the diagonal first in a DIAG row that has one.
    bool const diagonalFirst = diagBegin < diagEnd && diag.colind[diagBegin] == row;
    if( diagonalFirst )
    {
      ++diagPos;
    }

    auto const columns = localMatrix.getColumns( row );
    auto const values = localMatrix.getEntries( row );
    for( localIndex k = 0; k < columns.size(); ++k )
    {
      globalIndex const column = columns[k];
      real64 * target = nullptr;
      if( column >= firstColumn && column < endColumn )
      {
        HYPRE_Int const localColumn = LvArray::integerConversion< HYPRE_Int >( column - firstColumn );
        HYPRE_Int const position = ( diagonalFirst && localColumn == row ) ? diagBegin : diagPos++;
        if( position < diagEnd && ( !verify || diag.colind[position] == localColumn ) )
        {
          target = diag.values + position;
        }
      }
      else
      {
        HYPRE_Int const position = offdPos++;
        if( position < offdEnd && ( !verify || colMap[offd.colind[position]] == column ) )
        {
          target = offd.values + position;
        }
      }
      if( target != nullptr )
      {
        *target = values[k];
      }
      else
      {
        mismatches += 1;
      }
    }
    // Every ParCSR entry of the row must have been matched by one CRS entry.
    if( verify && ( diagPos != diagEnd || offdPos != offdEnd ) )
    {
      mismatches += 1;
    }
  } );

  bool const consistent = mismatches.get() == 0;
  parallelDeviceSync();
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "after refreshing the ParCSR values" );
#endif
  if( !consistent )
  {
    // Some coefficients may have been written; the caller rebuilds the matrix.
    m_refreshPatternId = 0;
    return false;
  }
  m_refreshVerified = true;
  invalidateDerivedValueCopies( m_parcsr_mat );
  return true;
}

CRSMatrix< real64, globalIndex > HypreMatrix::exportLocalMatrix()
{
  GEOS_LAI_ASSERT( created() && assembled() );
  parallelDeviceSync();
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  forceHypreComputeStreamSync();
  GEOS_HYPRE_CHECK_DEVICE_ERRORS( "before exporting ParCSR assembly values" );
#endif

  // MatrixBase::extract() normally requires ready(). Direct assembly does not touch
  // IJ lifecycle flags, so temporarily expose the completed native values as closed.
  struct ClosedStateGuard
  {
    bool & closed;
    bool const previous;
    ~ClosedStateGuard() { closed = previous; }
  } guard{ m_closed, m_closed };
  m_closed = true;
  return MatrixBase::extract();
}

void HypreMatrix::createWithLocalSize( localIndex const localRows,
                                       localIndex const localCols,
                                       localIndex const maxEntriesPerRow,
                                       MPI_Comm const & comm )
{
  GEOS_LAI_ASSERT_GE( localRows, 0 );
  GEOS_LAI_ASSERT_GE( localCols, 0 );
  GEOS_LAI_ASSERT_GE( maxEntriesPerRow, 0 );

  reset();

  HYPRE_BigInt const ilower = MpiWrapper::prefixSum< HYPRE_BigInt >( localRows );
  HYPRE_BigInt const iupper = ilower + localRows - 1;

  HYPRE_BigInt const jlower = MpiWrapper::prefixSum< HYPRE_BigInt >( localCols );
  HYPRE_BigInt const jupper = jlower + localCols - 1;

  array1d< HYPRE_Int > row_sizes;
  row_sizes.resizeDefault( localRows, LvArray::integerConversion< HYPRE_Int >( maxEntriesPerRow ) );

  initialize( comm,
              ilower,
              iupper,
              jlower,
              jupper,
              row_sizes,
              m_ij_mat );
}

void HypreMatrix::set( real64 const value )
{
  GEOS_LAI_ASSERT( ready() );
  open();
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixSetConstantValues( m_ij_mat, value ) );
  close();
}

void HypreMatrix::reset()
{
  MatrixBase::reset();
  m_nativeAssemblyRowsSorted = false;
  m_refreshPatternId = 0;
  m_refreshVerified = false;
  if( m_ij_mat )
  {
    // IJ owns the ParCSR object; destroying it invalidates m_parcsr_mat.
    GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixDestroy( m_ij_mat ) );
    m_ij_mat = nullptr;
    m_parcsr_mat = nullptr;
  }
}

void HypreMatrix::zero()
{
  set( 0.0 );
}

void HypreMatrix::open()
{
  GEOS_LAI_ASSERT( created() && closed() );
  if( m_assembled )
  {
    GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixInitialize( m_ij_mat ) );
  }
  m_closed = false;
}

void HypreMatrix::close()
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( !closed() );

  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAssemble( m_ij_mat ) );

  // Borrow a non-owning ParCSR pointer from the IJ object. Done only on the
  // first assembly call when the sparsity pattern of the matrix is defined.
  if( !m_assembled )
  {
    // Only the first IJ assemble moves entries from the auxiliary storage into ParCSR and
    // reorders rows. Later open/close cycles of an assembled matrix (set, zero, in-place
    // value updates) never change the structure, so the layout flag set by
    // createFromSparsity() stays valid for them.
    m_nativeAssemblyRowsSorted = false;
    GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixGetObject( m_ij_mat, (void * *) &m_parcsr_mat ) );
    if( !hypre_ParCSRMatrixCommPkg( m_parcsr_mat ) )
    {
      GEOS_LAI_CHECK_ERROR( hypre_MatvecCommPkgCreate( m_parcsr_mat ) );
    }
  }

  m_closed = true;
  m_assembled = true;
}

bool HypreMatrix::created() const
{
  return m_ij_mat != nullptr;
}

void HypreMatrix::add( globalIndex const rowIndex,
                       globalIndex const colIndex,
                       real64 const value )
{
  GEOS_LAI_ASSERT( modifiable() );

  HYPRE_Int ncols = 1;
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues( m_ij_mat,
                                                   1,
                                                   &ncols,
                                                   hypre::toHypreBigInt( &rowIndex ),
                                                   hypre::toHypreBigInt( &colIndex ),
                                                   &value ) );
}

void HypreMatrix::set( globalIndex const rowIndex,
                       globalIndex const colIndex,
                       real64 const value )
{
  GEOS_LAI_ASSERT( modifiable() );
  GEOS_LAI_ASSERT_GE( rowIndex, ilower() );
  GEOS_LAI_ASSERT_GT( iupper(), rowIndex );

  HYPRE_Int ncols = 1;
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixSetValues( m_ij_mat,
                                                 1,
                                                 &ncols,
                                                 hypre::toHypreBigInt( &rowIndex ),
                                                 hypre::toHypreBigInt( &colIndex ),
                                                 &value ) );

}

void HypreMatrix::insert( globalIndex const rowIndex0,
                          globalIndex const colIndex0,
                          real64 const value0 )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( insertable() );

#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  array1d< HYPRE_BigInt > rowIndexDevice( 1 );
  array1d< HYPRE_BigInt > colIndexDevice( 1 );
  array1d< HYPRE_Int > ncolsDevice( 1 );
  array1d< real64 > valueDevice( 1 );

  rowIndexDevice[0] = rowIndex0;
  colIndexDevice[0] = colIndex0;
  ncolsDevice[0] = 1;
  valueDevice[0] = value0;

  rowIndexDevice.move( parallelDeviceMemorySpace, false );
  colIndexDevice.move( parallelDeviceMemorySpace, false );
  ncolsDevice.move( parallelDeviceMemorySpace, false );
  valueDevice.move( parallelDeviceMemorySpace, false );

  HYPRE_Int * const ncols = ncolsDevice.data();
  HYPRE_BigInt const * const rowIndex = rowIndexDevice.data();
  HYPRE_BigInt const * const colIndex = colIndexDevice.data();
  real64 * const value = valueDevice.data();
#else
  HYPRE_Int one = 1;
  HYPRE_Int * const ncols = &one;
  HYPRE_BigInt const rowIndexData = rowIndex0;
  HYPRE_BigInt const colIndexData = colIndex0;
  HYPRE_BigInt const * const rowIndex = &rowIndexData;
  HYPRE_BigInt const * const colIndex = &colIndexData;
  real64 const * const value = &value0;
#endif

  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues( m_ij_mat,
                                                   1,
                                                   ncols,
                                                   rowIndex,
                                                   colIndex,
                                                   value ) );


}

void HypreMatrix::add( globalIndex const rowIndex,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex size )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( modifiable() );

  HYPRE_Int ncols = LvArray::integerConversion< HYPRE_Int >( size );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues( m_ij_mat,
                                                   1,
                                                   &ncols,
                                                   hypre::toHypreBigInt( &rowIndex ),
                                                   hypre::toHypreBigInt( colIndices ),
                                                   values ) );
}

void HypreMatrix::set( globalIndex const rowIndex,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex size )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( modifiable() );
  GEOS_LAI_ASSERT_GE( rowIndex, ilower() );
  GEOS_LAI_ASSERT_GT( iupper(), rowIndex );

  HYPRE_Int ncols = LvArray::integerConversion< HYPRE_Int >( size );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixSetValues( m_ij_mat,
                                                 1,
                                                 &ncols,
                                                 hypre::toHypreBigInt( &rowIndex ),
                                                 hypre::toHypreBigInt( colIndices ),
                                                 values ) );
}

void HypreMatrix::insert( globalIndex const rowIndex0,
                          globalIndex const * colIndices,
                          real64 const * values,
                          localIndex size )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( insertable() );

#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  array1d< globalIndex > rowIndexDevice( 1 );
  array1d< HYPRE_Int > ncolsDevice( 1 );

  rowIndexDevice[0] = rowIndex0;
  ncolsDevice[0] = LvArray::integerConversion< HYPRE_Int >( size );

  rowIndexDevice.move( parallelDeviceMemorySpace, false );
  ncolsDevice.move( parallelDeviceMemorySpace, false );

  globalIndex const * const rowIndex = rowIndexDevice.data();
  HYPRE_Int * const ncols = ncolsDevice.data();
#else
  globalIndex const * const rowIndex = &rowIndex0;
  HYPRE_Int hypreSize = size;
  HYPRE_Int * const ncols = &hypreSize;
#endif

  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues( m_ij_mat,
                                                   1,
                                                   ncols,
                                                   rowIndex,
                                                   hypre::toHypreBigInt( colIndices ),
                                                   values ) );
}

void HypreMatrix::add( globalIndex const rowIndex,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice1d< real64 const > const & values )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( modifiable() );

  HYPRE_Int ncols = LvArray::integerConversion< HYPRE_Int >( colIndices.size() );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues( m_ij_mat,
                                                   1,
                                                   &ncols,
                                                   hypre::toHypreBigInt( &rowIndex ),
                                                   hypre::toHypreBigInt( colIndices ),
                                                   values ) );
}

void HypreMatrix::set( globalIndex const rowIndex,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice1d< real64 const > const & values )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( modifiable() );
  GEOS_LAI_ASSERT_GE( rowIndex, ilower() );
  GEOS_LAI_ASSERT_GT( iupper(), rowIndex );

  HYPRE_Int ncols = LvArray::integerConversion< HYPRE_Int >( colIndices.size() );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixSetValues( m_ij_mat,
                                                 1,
                                                 &ncols,
                                                 hypre::toHypreBigInt( &rowIndex ),
                                                 hypre::toHypreBigInt( colIndices ),
                                                 values ) );
}

void HypreMatrix::insert( globalIndex const rowIndex,
                          arraySlice1d< globalIndex const > const & colIndices,
                          arraySlice1d< real64 const > const & values )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT( insertable() );

  HYPRE_Int ncols = LvArray::integerConversion< HYPRE_Int >( colIndices.size() );
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues( m_ij_mat,
                                                   1,
                                                   &ncols,
                                                   hypre::toHypreBigInt( &rowIndex ),
                                                   hypre::toHypreBigInt( colIndices ),
                                                   values ) );
}

void HypreMatrix::add( arraySlice1d< globalIndex const > const & rowIndices,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice2d< real64 const > const & values )
{
  for( localIndex i = 0; i < rowIndices.size(); ++i )
  {
    add( rowIndices[i], colIndices, values[i] );
  }
}

void HypreMatrix::set( arraySlice1d< globalIndex const > const & rowIndices,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice2d< real64 const > const & values )
{
  for( localIndex i = 0; i < LvArray::integerConversion< localIndex >( rowIndices.size() ); ++i )
  {
    set( rowIndices[i], colIndices, values[i] );
  }
}

void HypreMatrix::insert( arraySlice1d< globalIndex const > const & rowIndices,
                          arraySlice1d< globalIndex const > const & colIndices,
                          arraySlice2d< real64 const > const & values )
{
  for( localIndex i = 0; i < rowIndices.size(); ++i )
  {
    insert( rowIndices[i], colIndices, values[i] );
  }
}

void HypreMatrix::add( globalIndex const * rowIndices,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex const numRows,
                       localIndex const numCols )
{
  for( localIndex i = 0; i < numRows; ++i )
  {
    add( rowIndices[i], colIndices, values + numCols * i, numCols );
  }
}

void HypreMatrix::set( globalIndex const * rowIndices,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex const numRows,
                       localIndex const numCols )
{
  for( localIndex i = 0; i < numRows; ++i )
  {
    set( rowIndices[i], colIndices, values + numCols * i, numCols );
  }
}

void HypreMatrix::insert( globalIndex const * rowIndices,
                          globalIndex const * colIndices,
                          real64 const * values,
                          localIndex const numRows,
                          localIndex const numCols )
{
  for( localIndex i = 0; i < numRows; ++i )
  {
    insert( rowIndices[i], colIndices, values + numCols * i, numCols );
  }
}

void HypreMatrix::insert( arrayView1d< globalIndex const > const & rowIndices,
                          arrayView1d< globalIndex const > const & colIndices,
                          arrayView1d< real64 const > const & values )
{
  GEOS_MARK_FUNCTION;

  GEOS_LAI_ASSERT_EQ( rowIndices.size(), colIndices.size() );
  GEOS_LAI_ASSERT_GE( rowIndices.size(), values.size() );

  HYPRE_BigInt const numRows = rowIndices.size();

  array1d< HYPRE_Int > nCols( numRows );
  for( int i=0; i<numRows; ++i )
  {
    nCols[i] = 1;
  }
#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  rowIndices.move( parallelDeviceMemorySpace, false );
  colIndices.move( parallelDeviceMemorySpace, false );
  values.move( parallelDeviceMemorySpace, false );
  nCols.move( parallelDeviceMemorySpace, false );
#endif
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixAddToValues( m_ij_mat,
                                                   numRows,
                                                   nCols.data(),
                                                   hypre::toHypreBigInt( rowIndices.data() ),
                                                   hypre::toHypreBigInt( colIndices.data() ),
                                                   values.data()
                                                   ) );
}


void HypreMatrix::apply( HypreVector const & src,
                         HypreVector & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( src.ready() );
  GEOS_LAI_ASSERT( dst.ready() );
  GEOS_LAI_ASSERT_EQ( numLocalRows(), dst.localSize() );
  GEOS_LAI_ASSERT_EQ( numLocalCols(), src.localSize() );

  GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixMatvec( 1.0,
                                                  m_parcsr_mat,
                                                  src.unwrapped(),
                                                  0.0,
                                                  dst.unwrapped() ) );
  dst.touch();
}

void HypreMatrix::applyTranspose( HypreVector const & src,
                                  HypreVector & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( src.ready() );
  GEOS_LAI_ASSERT( dst.ready() );
  GEOS_LAI_ASSERT_EQ( numLocalCols(), dst.localSize() );
  GEOS_LAI_ASSERT_EQ( numLocalRows(), src.localSize() );

  GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixMatvecT( 1.0,
                                                   m_parcsr_mat,
                                                   src.unwrapped(),
                                                   0.0,
                                                   dst.unwrapped() ) );
  dst.touch();
}

void HypreMatrix::multiply( HypreMatrix const & src,
                            HypreMatrix & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( src.ready() );
  GEOS_LAI_ASSERT_EQ( numLocalCols(), src.numLocalRows() );

  // Compute product
  HYPRE_ParCSRMatrix const dst_parcsr = hypre_ParCSRMatMat( m_parcsr_mat, src.m_parcsr_mat );

  // Create IJ layer (with matrix closed)
  dst.parCSRtoIJ( dst_parcsr );
}

void HypreMatrix::leftMultiplyTranspose( HypreMatrix const & src,
                                         HypreMatrix & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( src.ready() );
  GEOS_LAI_ASSERT_EQ( numLocalRows(), src.numLocalRows() );

  // Compute product
  HYPRE_ParCSRMatrix const dst_parcsr = hypre_ParCSRTMatMat( m_parcsr_mat, src.m_parcsr_mat );

  // Create IJ layer (with matrix closed)
  dst.parCSRtoIJ( dst_parcsr );
}

void HypreMatrix::rightMultiplyTranspose( HypreMatrix const & src,
                                          HypreMatrix & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( src.ready() );
  GEOS_LAI_ASSERT_EQ( numLocalCols(), src.numLocalCols() );

  // Transpose this
  HypreMatrix tmp;
  transpose( tmp );

  // Compute product
  src.multiply( tmp, dst );
}

void HypreMatrix::multiplyRAP( HypreMatrix const & R,
                               HypreMatrix const & P,
                               HypreMatrix & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( R.ready() );
  GEOS_LAI_ASSERT( P.ready() );
  GEOS_LAI_ASSERT_EQ( numLocalRows(), R.numLocalCols() );
  GEOS_LAI_ASSERT_EQ( numLocalCols(), P.numLocalRows() );

  HypreMatrix Rt;
  R.transpose( Rt );

  HYPRE_ParCSRMatrix const dst_parcsr = hypre_ParCSRMatrixRAP( Rt.unwrapped(),
                                                               m_parcsr_mat,
                                                               P.unwrapped() );
  dst.parCSRtoIJ( dst_parcsr );
}

void HypreMatrix::multiplyP1tAP2( HypreMatrix const & P1,
                                  HypreMatrix const & P2,
                                  HypreMatrix & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( P1.ready() );
  GEOS_LAI_ASSERT( P2.ready() );
  GEOS_LAI_ASSERT_EQ( numLocalRows(), P1.numLocalRows() );
  GEOS_LAI_ASSERT_EQ( numLocalCols(), P2.numLocalRows() );

  HYPRE_ParCSRMatrix const dst_parcsr = hypre_ParCSRMatrixRAPKT( P1.unwrapped(),
                                                                 m_parcsr_mat,
                                                                 P2.unwrapped(),
                                                                 0, 1 );

  dst.parCSRtoIJ( dst_parcsr );
}

void HypreMatrix::parCSRtoIJ( HYPRE_ParCSRMatrix const & parCSRMatrix )
{
  reset();
  m_closed = false;

#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA || GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  hypre_CSRMatrix const * const diag = hypre_ParCSRMatrixDiag( parCSRMatrix );
  hypre_CSRMatrix const * const offd = hypre_ParCSRMatrixOffd( parCSRMatrix );
  if( hypre_CSRMatrixMemoryLocation( diag ) != HYPRE_MEMORY_HOST &&
      hypre_CSRMatrixNumCols( offd ) > 0 &&
      hypre_ParCSRMatrixDeviceColMapOffd( parCSRMatrix ) == nullptr )
  {
    // HYPRE's ParCSR clone copies the host column map but leaves the device map empty.
    // Prepare the device map before this matrix is exposed through its IJ wrapper.
    copyOffdColumnMapToDevice( parCSRMatrix );
    forceHypreComputeStreamSync();
    GEOS_HYPRE_CHECK_DEVICE_ERRORS( "after preparing the device off-diagonal column map" );
  }
#endif

  hypre_IJMatrix * const ijmatrix = hypre_CTAlloc( hypre_IJMatrix, 1, HYPRE_MEMORY_HOST );

  hypre_IJMatrixComm( ijmatrix ) = hypre_ParCSRMatrixComm( parCSRMatrix );
  hypre_IJMatrixObject( ijmatrix ) = parCSRMatrix;
  hypre_IJMatrixTranslator( ijmatrix ) = nullptr;
  hypre_IJMatrixAssumedPart( ijmatrix ) = hypre_ParCSRMatrixAssumedPartition( parCSRMatrix );
  hypre_ParCSRMatrixOwnsAssumedPartition( parCSRMatrix ) = 0;

  hypre_IJMatrixAssembleFlag( ijmatrix ) = 1;

  hypre_IJMatrixObjectType( ijmatrix ) = HYPRE_PARCSR;
#ifdef HYPRE_USING_OPENMP
  hypre_IJMatrixOMPFlag( ijmatrix ) = 1;
#else
  hypre_IJMatrixOMPFlag( ijmatrix ) = 0;
#endif
  hypre_IJMatrixPrintLevel( ijmatrix ) = 0;

  array1d< HYPRE_BigInt > info( 2 );
  if( MpiWrapper::commRank( hypre_IJMatrixComm( ijmatrix ) ) == 0 )
  {
    info( 0 ) = hypre_ParCSRMatrixFirstRowIndex( parCSRMatrix );
    info( 1 ) = hypre_ParCSRMatrixFirstColDiag( parCSRMatrix );
  }
  MpiWrapper::bcast( info.data(), 2, 0, hypre_IJMatrixComm( ijmatrix ) );
  hypre_IJMatrixGlobalFirstRow( ijmatrix ) = info( 0 );
  hypre_IJMatrixGlobalFirstCol( ijmatrix ) = info( 1 );

  hypre_IJMatrixGlobalNumRows( ijmatrix ) = hypre_ParCSRMatrixGlobalNumRows( parCSRMatrix );
  hypre_IJMatrixGlobalNumCols( ijmatrix ) = hypre_ParCSRMatrixGlobalNumCols( parCSRMatrix );

  // Set row partitioning
  hypre_IJMatrixRowPartitioning( ijmatrix )[0] = hypre_ParCSRMatrixRowStarts( parCSRMatrix )[0];
  hypre_IJMatrixRowPartitioning( ijmatrix )[1] = hypre_ParCSRMatrixRowStarts( parCSRMatrix )[1];

  // Square global dimensions do not imply matching per-rank row and column
  // partitions (for example, a rank may own no rows but still own columns).
  hypre_IJMatrixColPartitioning( ijmatrix )[0] = hypre_ParCSRMatrixColStarts( parCSRMatrix )[0];
  hypre_IJMatrixColPartitioning( ijmatrix )[1] = hypre_ParCSRMatrixColStarts( parCSRMatrix )[1];

  m_ij_mat = (HYPRE_IJMatrix) ijmatrix;
  close();
}

void HypreMatrix::gemv( real64 const alpha,
                        HypreVector const & x,
                        real64 const beta,
                        HypreVector & y,
                        bool useTranspose ) const
{
  GEOS_LAI_ASSERT( ready() );

  if( !useTranspose )
  {
    GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixMatvec( alpha,
                                                    m_parcsr_mat,
                                                    x.unwrapped(),
                                                    beta,
                                                    y.unwrapped() ) );
  }
  else
  {
    GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixMatvecT( alpha,
                                                     m_parcsr_mat,
                                                     x.unwrapped(),
                                                     beta,
                                                     y.unwrapped() ) );
  }
  y.touch();
}

void HypreMatrix::scale( real64 const scalingFactor )
{
  GEOS_LAI_ASSERT( ready() );
  hypre::scaleMatrixValues( hypre_ParCSRMatrixDiag( m_parcsr_mat ), scalingFactor );
  hypre::scaleMatrixValues( hypre_ParCSRMatrixOffd( m_parcsr_mat ), scalingFactor );
}

void HypreMatrix::leftScale( HypreVector const & vec )
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( vec.ready() );
  GEOS_LAI_ASSERT_EQ( vec.localSize(), numLocalRows() );

  GEOS_LAI_CHECK_ERROR( HYPRE_ParCSRMatrixDiagScale( m_parcsr_mat, vec.unwrapped(), nullptr ) );
}

void HypreMatrix::rightScale( HypreVector const & vec )
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( vec.ready() );
  GEOS_LAI_ASSERT_EQ( vec.localSize(), numLocalRows() );

  GEOS_LAI_CHECK_ERROR( HYPRE_ParCSRMatrixDiagScale( m_parcsr_mat, nullptr, vec.unwrapped() ) );
}

void HypreMatrix::leftRightScale( HypreVector const & vecLeft,
                                  HypreVector const & vecRight )
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( vecLeft.ready() );
  GEOS_LAI_ASSERT( vecRight.ready() );
  GEOS_LAI_ASSERT_EQ( vecLeft.localSize(), numLocalRows() );
  GEOS_LAI_ASSERT_EQ( vecRight.localSize(), numLocalRows() );

  GEOS_LAI_CHECK_ERROR( HYPRE_ParCSRMatrixDiagScale( m_parcsr_mat, vecLeft.unwrapped(), vecRight.unwrapped() ) );
}

void HypreMatrix::rescaleRows( arrayView1d< globalIndex const > const & rowIndices,
                               RowSumType const rowSumType )
{
  GEOS_LAI_ASSERT( ready() );

  switch( rowSumType )
  {
    case RowSumType::SumValues:
    {
      hypre::rescaleMatrixRows( unwrapped(), rowIndices,
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const x ){ return x; },
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const a, HYPRE_Real const b ){ return a + b; } );
      break;
    }
    case RowSumType::SumAbsValues:
    {
      hypre::rescaleMatrixRows( unwrapped(), rowIndices,
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const x ){ return LvArray::math::abs( x ); },
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const a, HYPRE_Real const b ){ return a + b; } );
      break;
    }
    case RowSumType::SumSqrValues:
    {
      hypre::rescaleMatrixRows( unwrapped(), rowIndices,
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const x ){ return LvArray::math::square( x ); },
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const a, HYPRE_Real const b ){ return a + b; } );
      break;
    }
    case RowSumType::MaxAbsValues:
    {
      hypre::rescaleMatrixRows( unwrapped(), rowIndices,
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const x ){ return LvArray::math::abs( x ); },
                                [] GEOS_HYPRE_DEVICE ( HYPRE_Real const a, HYPRE_Real const b ){ return LvArray::math::max( a, b ); } );
      break;
    }
  }
}

void HypreMatrix::separateComponentFilter( HypreMatrix & dst,
                                           integer const dofsPerNode ) const
{
  GEOS_MARK_FUNCTION;
  GEOS_LAI_ASSERT( ready() );

  CRSMatrix< real64, globalIndex > tempMat;

  tempMat.resize( numLocalRows(), numGlobalCols(), ( maxRowLengthLocal() + dofsPerNode - 1 ) / dofsPerNode );
  CRSMatrixView< real64, globalIndex > const tempMatView = tempMat.toView();

  globalIndex const firstLocalRow = ilower();
  globalIndex const firstLocalCol = jlower();

  hypre::CSRData< true > const diag{ hypre_ParCSRMatrixDiag( unwrapped() ) };

  hypre::CSRData< true > const offd{ hypre_ParCSRMatrixOffd( unwrapped() ) };

  HYPRE_BigInt const * const colMap = hypre::getOffdColumnMap( unwrapped() );

  forAll< hypre::execPolicy >( numLocalRows(), [diag, offd, tempMatView, dofsPerNode,
                                                firstLocalRow, firstLocalCol, colMap] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    integer const rowComponent =
      LvArray::integerConversion< integer >( ( firstLocalRow + localRow ) % dofsPerNode );
    for( HYPRE_Int k = diag.rowptr[localRow]; k < diag.rowptr[localRow + 1]; ++k )
    {
      HYPRE_BigInt const globalCol = firstLocalCol + diag.colind[k];
      if( LvArray::integerConversion< integer >( globalCol % dofsPerNode ) == rowComponent )
      {
        tempMatView.insertNonZero( localRow, globalCol, diag.values[k] );
      }
    }
    if( offd.ncol > 0 )
    {
      for( HYPRE_Int k = offd.rowptr[localRow]; k < offd.rowptr[localRow + 1]; ++k )
      {
        HYPRE_BigInt const globalCol = colMap[offd.colind[k]];
        if( LvArray::integerConversion< integer >( globalCol % dofsPerNode ) == rowComponent )
        {
          tempMatView.insertNonZero( localRow, globalCol, offd.values[k] );
        }
      }
    }
  } );

  // tempMat is not reused; consume it so the local CRS is released after the copy.
  dst.create( std::move( tempMat ), numLocalCols(), comm() );

  dst.setDofManager( dofManager() );
}

void HypreMatrix::addEntries( HypreMatrix const & src,
                              MatrixPatternOp const op,
                              real64 const scale )
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( src.ready() );
  GEOS_LAI_ASSERT( numLocalRows() == src.numLocalRows() );
  GEOS_LAI_ASSERT( numLocalCols() == src.numLocalCols() );

  switch( op )
  {
    case MatrixPatternOp::Restrict:
    {
      hypre::addMatrixEntries< hypre::AddEntriesRestrictedKernel >( src.unwrapped(), unwrapped(), scale );
      break;
    }
    case MatrixPatternOp::Equal:
    {
      hypre::addMatrixEntries< hypre::AddEntriesSamePatternKernel >( src.unwrapped(), unwrapped(), scale );
      break;
    }
    case MatrixPatternOp::Subset:
    case MatrixPatternOp::Extend:
    {
      HYPRE_ParCSRMatrix sumMat;
      GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixAdd( 1.0, unwrapped(), scale, src.unwrapped(), &sumMat ) );
      parCSRtoIJ( sumMat );
      break;
    }
  }
}

void HypreMatrix::addDiagonal( HypreVector const & src,
                               real64 const scale )
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( src.ready() );
  GEOS_LAI_ASSERT( numGlobalRows() == numGlobalCols() );
  GEOS_LAI_ASSERT( numLocalRows() == src.localSize() );

  hypre::CSRData< false > const csr{ hypre_ParCSRMatrixDiag( m_parcsr_mat ) };
  arrayView1d< real64 const > const values = src.values();

  if( isEqual( scale, 1.0 ) )
  {
    forAll< hypre::execPolicy >( numLocalRows(), [=] GEOS_HYPRE_DEVICE ( localIndex const localRow )
    {
      // Hypre stores diagonal element at the beginning of each row, we assume it's always present
      csr.values[csr.rowptr[localRow]] += values[localRow];
    } );
  }
  else
  {
    forAll< hypre::execPolicy >( numLocalRows(), [=] GEOS_HYPRE_DEVICE ( localIndex const localRow )
    {
      // Hypre stores diagonal element at the beginning of each row, we assume it's always present
      csr.values[csr.rowptr[localRow]] += scale * values[localRow];
    } );
  }
}

void HypreMatrix::clampEntries( real64 const lo,
                                real64 const hi,
                                bool const excludeDiag )
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_ERROR_IF( excludeDiag && numGlobalRows() != numGlobalCols(), "excludeDiag = true, but matrix is not square" );

  hypre::clampMatrixEntries( hypre_ParCSRMatrixDiag( m_parcsr_mat ), lo, hi, excludeDiag );
  hypre::clampMatrixEntries( hypre_ParCSRMatrixOffd( m_parcsr_mat ), lo, hi, false );
}

localIndex HypreMatrix::maxRowLengthLocal() const
{
  GEOS_LAI_ASSERT( assembled() );

  HYPRE_Int const * const ia_diag = hypre_CSRMatrixI( hypre_ParCSRMatrixDiag( m_parcsr_mat ) );
  HYPRE_Int const * const ia_offd = hypre_CSRMatrixI( hypre_ParCSRMatrixOffd( m_parcsr_mat ) );

  RAJA::ReduceMax< ReducePolicy< hypre::execPolicy >, localIndex > localMaxRowLength( 0 );
  forAll< hypre::execPolicy >( numLocalRows(), [=] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    localMaxRowLength.max( (ia_diag[localRow + 1] - ia_diag[localRow]) + (ia_offd[localRow + 1] - ia_offd[localRow] ) );
  } );

  return localMaxRowLength.get();
}

localIndex HypreMatrix::rowLength( globalIndex const globalRowIndex ) const
{
  GEOS_LAI_ASSERT( assembled() );

  localIndex const localRow = LvArray::integerConversion< localIndex >( globalRowIndex - ilower() );
  GEOS_ASSERT( 0 <= localRow && localRow < numLocalRows() );

  HYPRE_Int const * const ia_diag = hypre_CSRMatrixI( hypre_ParCSRMatrixDiag( unwrapped() ) );
  HYPRE_Int const * const ia_offd = hypre_CSRMatrixI( hypre_ParCSRMatrixOffd( unwrapped() ) );
  HYPRE_Int ia_diag_h[2];
  HYPRE_Int ia_offd_h[2];

#if GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA
  // Don't know if this is faster or slower than launching a kernel. We should deprecate this function in any case.
  cudaMemcpy( ia_diag_h, ia_diag + localRow, 2 * sizeof( HYPRE_Int ), cudaMemcpyDeviceToHost );
  cudaMemcpy( ia_offd_h, ia_offd + localRow, 2 * sizeof( HYPRE_Int ), cudaMemcpyDeviceToHost );
#elif GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP
  // Don't know if this is faster or slower than launching a kernel. We should deprecate this function in any case.
  hipError_t err = hipMemcpy( ia_diag_h, ia_diag + localRow, 2 * sizeof( HYPRE_Int ), hipMemcpyDeviceToHost );
  GEOS_ERROR_IF( err != 0, GEOS_FMT( "{}", hipGetErrorString( err ) ) );
  err = hipMemcpy( ia_offd_h, ia_offd + localRow, 2 * sizeof( HYPRE_Int ), hipMemcpyDeviceToHost );
  GEOS_ERROR_IF( err != 0, GEOS_FMT( "{}", hipGetErrorString( err ) ) );
#else
  ia_diag_h[0] = ia_diag[localRow]; ia_diag_h[1] = ia_diag[localRow + 1];
  ia_offd_h[0] = ia_offd[localRow]; ia_offd_h[1] = ia_offd[localRow + 1];
#endif

  return LvArray::integerConversion< localIndex >( ( ia_diag_h[1] - ia_diag_h[0] ) + ( ia_offd_h[1] - ia_offd_h[0] ) );
}

void HypreMatrix::getRowLengths( arrayView1d< localIndex > const & lengths ) const
{
  GEOS_LAI_ASSERT( assembled() );
  lengths.move( hypre::memorySpace );
  HYPRE_Int const * const ia_diag = hypre_CSRMatrixI( hypre_ParCSRMatrixDiag( m_parcsr_mat ) );
  HYPRE_Int const * const ia_offd = hypre_CSRMatrixI( hypre_ParCSRMatrixOffd( m_parcsr_mat ) );
  forAll< hypre::execPolicy >( numLocalRows(), [=] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    lengths[localRow] = (ia_diag[localRow + 1] - ia_diag[localRow]) + (ia_offd[localRow + 1] - ia_offd[localRow]);
  } );
}

void HypreMatrix::getRowLocalLengths( arrayView1d< localIndex > const & lengths ) const
{
  GEOS_LAI_ASSERT( assembled() );
  lengths.move( hypre::memorySpace );
  HYPRE_Int const * const ia_diag = hypre_CSRMatrixI( hypre_ParCSRMatrixDiag( m_parcsr_mat ) );
  forAll< hypre::execPolicy >( numLocalRows(), [=] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    lengths[localRow] = ia_diag[localRow + 1] - ia_diag[localRow];
  } );
}

void HypreMatrix::getRowCopy( globalIndex const globalRowIndex,
                              arraySlice1d< globalIndex > const & colIndices,
                              arraySlice1d< real64 > const & values ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT_GE( globalRowIndex, ilower() );
  GEOS_LAI_ASSERT_GT( iupper(), globalRowIndex );

  HYPRE_BigInt row = LvArray::integerConversion< HYPRE_BigInt >( globalRowIndex );
  HYPRE_Int numEntries = LvArray::integerConversion< HYPRE_Int >( rowLength( globalRowIndex ) );

  GEOS_LAI_ASSERT_GE( colIndices.size(), numEntries );
  GEOS_LAI_ASSERT_GE( values.size(), numEntries );

  // XXX: this is only correct on host! We should deprecate row-wise functions.
  GEOS_LAI_CHECK_ERROR( hypre_IJMatrixGetValuesParCSR( m_ij_mat,
                                                       -1,
                                                       &numEntries,
                                                       &row,
                                                       nullptr,
                                                       hypre::toHypreBigInt( colIndices ),
                                                       values,
                                                       0 ) );
}

void HypreMatrix::extractDiagonal( HypreVector & dst ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( dst.ready() );
  GEOS_LAI_ASSERT_EQ( dst.localSize(), numLocalRows() );

  HYPRE_Real * const data = hypre_VectorData( hypre_ParVectorLocalVector( dst.unwrapped() ) );
  hypre_CSRMatrixExtractDiagonal( hypre_ParCSRMatrixDiag( m_parcsr_mat ), data, 0 );
  dst.touch();
}

void HypreMatrix::extract( CRSMatrixView< real64, globalIndex > const & localMat ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT_EQ( localMat.numRows(), numLocalRows() );
  GEOS_LAI_ASSERT_EQ( localMat.numColumns(), numGlobalCols() );
  localMat.move( hypre::memorySpace );

  hypre::CSRData< true > const diag{ hypre_ParCSRMatrixDiag( unwrapped() ) };
  hypre::CSRData< true > const offd{ hypre_ParCSRMatrixOffd( unwrapped() ) };
  HYPRE_BigInt const * const colMap = hypre::getOffdColumnMap( unwrapped() );
  globalIndex const firstLocalCol = jlower();

  forAll< hypre::execPolicy >( localMat.numRows(),
                               [localMat, diag, offd,
                                colMap, firstLocalCol] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    localMat.removeNonZeros( localRow, localMat.getColumns( localRow ), localMat.numNonZeros( localRow ) );
    for( HYPRE_Int k = diag.rowptr[localRow]; k < diag.rowptr[localRow + 1]; ++k )
    {
      globalIndex const col = firstLocalCol + diag.colind[k];
      localMat.insertNonZero( localRow, col, diag.values[k] );
    }
    if( offd.ncol > 0 )
    {
      for( HYPRE_Int k = offd.rowptr[localRow]; k < offd.rowptr[localRow + 1]; ++k )
      {
        globalIndex const col = colMap[offd.colind[k]];
        localMat.insertNonZero( localRow, col, offd.values[k] );
      }
    }
  } );
}

void HypreMatrix::extract( CRSMatrixView< real64, globalIndex const > const & localMat ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT_EQ( localMat.numRows(), numLocalRows() );
  GEOS_LAI_ASSERT_EQ( localMat.numColumns(), numGlobalCols() );
  localMat.move( hypre::memorySpace );

  hypre::CSRData< true > const diag{ hypre_ParCSRMatrixDiag( unwrapped() ) };
  hypre::CSRData< true > const offd{ hypre_ParCSRMatrixOffd( unwrapped() ) };
  HYPRE_BigInt const * const colMap = hypre::getOffdColumnMap( unwrapped() );
  globalIndex const firstLocalCol = jlower();

  localMat.zero();
  forAll< hypre::execPolicy >( localMat.numRows(),
                               [localMat, diag, offd,
                                colMap, firstLocalCol] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    for( HYPRE_Int k = diag.rowptr[localRow]; k < diag.rowptr[localRow + 1]; ++k )
    {
      globalIndex const col = firstLocalCol + diag.colind[k];
      localMat.addToRow< serialAtomic >( localRow, &col, &diag.values[k], 1 );
    }
    if( offd.ncol > 0 )
    {
      for( HYPRE_Int k = offd.rowptr[localRow]; k < offd.rowptr[localRow + 1]; ++k )
      {
        globalIndex const col = colMap[offd.colind[k]];
        localMat.addToRow< serialAtomic >( localRow, &col, &offd.values[k], 1 );
      }
    }
  } );
}

void HypreMatrix::extractLocal( CRSMatrixView< real64, localIndex > const & localMat ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT_EQ( localMat.numRows(), numLocalRows() );
  GEOS_LAI_ASSERT_EQ( localMat.numColumns(), numGlobalCols() );
  localMat.move( hypre::memorySpace );

  hypre::CSRData< true > const diag{ hypre_ParCSRMatrixDiag( unwrapped() ) };
  forAll< hypre::execPolicy >( localMat.numRows(),
                               [localMat, diag] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    localMat.removeNonZeros( localRow, localMat.getColumns( localRow ), localMat.numNonZeros( localRow ) );
    GEOS_ASSERT_GE( localMat.nonZeroCapacity( localRow ), diag.rowptr[localRow + 1] - diag.rowptr[localRow] );
    for( HYPRE_Int k = diag.rowptr[localRow]; k < diag.rowptr[localRow + 1]; ++k )
    {
      localMat.insertNonZero( localRow, diag.colind[k], diag.values[k] );
    }
  } );
}

namespace
{

constexpr HYPRE_Int getHypreRowSumType( RowSumType const rowSumType )
{
  switch( rowSumType )
  {
    case RowSumType::SumValues: return 0;
    case RowSumType::SumAbsValues: return 1;
    case RowSumType::SumSqrValues: return 2;
    default: return -1;
  }
}

}

void HypreMatrix::getRowSums( HypreVector & dst,
                              RowSumType const rowSumType ) const
{
  GEOS_LAI_ASSERT( ready() );
  GEOS_LAI_ASSERT( dst.ready() );
  GEOS_LAI_ASSERT_EQ( dst.localSize(), numLocalRows() );

  switch( rowSumType )
  {
    case RowSumType::SumValues:
    case RowSumType::SumAbsValues:
    case RowSumType::SumSqrValues:
    {
      HYPRE_Real * const values = hypre_VectorData( hypre_ParVectorLocalVector( dst.unwrapped() ) );
      HYPRE_Int const type = getHypreRowSumType( rowSumType );
      hypre_CSRMatrixComputeRowSum( hypre_ParCSRMatrixDiag( m_parcsr_mat ), nullptr, nullptr, values, type, 1.0, "set" );
      if( hypre_CSRMatrixNumCols( hypre_ParCSRMatrixOffd( m_parcsr_mat ) ) > 0 )
      {
        hypre_CSRMatrixComputeRowSum( hypre_ParCSRMatrixOffd( m_parcsr_mat ), nullptr, nullptr, values, type, 1.0, "add" );
      }
      break;
    }
    case RowSumType::MaxAbsValues:
    {
      hypre::computeRowsSums( m_parcsr_mat, dst.unwrapped(), LvArray::math::abs< HYPRE_Real >, LvArray::math::max< HYPRE_Real > );
      break;
    }
  }
  dst.touch();
}

real64 HypreMatrix::clearRow( globalIndex const globalRow,
                              bool const keepDiag,
                              real64 const diagValue )
{
  GEOS_LAI_ASSERT( modifiable() );
  GEOS_LAI_ASSERT_GE( globalRow, ilower() );
  GEOS_LAI_ASSERT_GT( iupper(), globalRow );

  // Get local row index
  HYPRE_Int const localRow = LvArray::integerConversion< HYPRE_Int >( getLocalRowID( globalRow ) );

  // Clear row in diagonal block
  hypre::CSRData< false > const diag{ hypre_ParCSRMatrixDiag( m_parcsr_mat ) };
  bool const square = numGlobalRows() == numGlobalCols();
  real64 oldDiag = 0.0;

  for( HYPRE_Int j = diag.rowptr[localRow]; j < diag.rowptr[localRow + 1]; ++j )
  {
    if( square && diag.colind[j] == localRow )
    {
      oldDiag = diag.values[j];
    }
    diag.values[j] = 0.0;
  }

  // Clear row in off-diagonal block
  hypre::CSRData< false > const offd{ hypre_ParCSRMatrixOffd( m_parcsr_mat ) };
  for( HYPRE_Int j = offd.rowptr[localRow]; j < offd.rowptr[localRow + 1]; ++j )
  {
    offd.values[j] = 0.0;
  }

  // Set diagonal value
  real64 const newDiag = keepDiag ? oldDiag : diagValue;
  if( square && std::fabs( newDiag ) > 0.0 )
  {
    set( globalRow, globalRow, newDiag );
  }
  return oldDiag;
}

HYPRE_ParCSRMatrix const & HypreMatrix::unwrapped() const
{
  return m_parcsr_mat;
}

HYPRE_IJMatrix const & HypreMatrix::unwrappedIJ() const
{
  return m_ij_mat;
}

localIndex HypreMatrix::getLocalRowID( globalIndex const index ) const
{
  GEOS_LAI_ASSERT( created() );
  HYPRE_BigInt ilower, iupper, jlower, jupper;
  GEOS_LAI_CHECK_ERROR( HYPRE_IJMatrixGetLocalRange( m_ij_mat, &ilower, &iupper, &jlower, &jupper ) );
  return (index >= ilower && index <= iupper ) ? LvArray::integerConversion< localIndex >( index - ilower ) : -1;
}

globalIndex HypreMatrix::getGlobalRowID( localIndex const index ) const
{
  GEOS_LAI_ASSERT( created() );
  GEOS_LAI_ASSERT_GE( index, 0 );
  GEOS_LAI_ASSERT_GT( numLocalRows(), index );
  return ilower() + index;
}

globalIndex HypreMatrix::numGlobalRows() const
{
  GEOS_LAI_ASSERT( created() );
  return hypre_IJMatrixGlobalNumRows( m_ij_mat );
}

globalIndex HypreMatrix::numGlobalCols() const
{
  GEOS_LAI_ASSERT( created() );
  return hypre_IJMatrixGlobalNumCols( m_ij_mat );
}

localIndex HypreMatrix::numLocalRows() const
{
  GEOS_LAI_ASSERT( created() );
  return LvArray::integerConversion< localIndex >( iupper() - ilower() );
}

localIndex HypreMatrix::numLocalCols() const
{
  GEOS_LAI_ASSERT( created() );
  return LvArray::integerConversion< localIndex >( jupper() - jlower() );
}

globalIndex HypreMatrix::ilower() const
{
  GEOS_LAI_ASSERT( created() );
  return LvArray::integerConversion< globalIndex >( hypre_IJMatrixRowPartitioning( m_ij_mat )[0] );
}

globalIndex HypreMatrix::iupper() const
{
  GEOS_LAI_ASSERT( created() );
  return LvArray::integerConversion< globalIndex >( hypre_IJMatrixRowPartitioning( m_ij_mat )[1] );
}

globalIndex HypreMatrix::jlower() const
{
  GEOS_LAI_ASSERT( created() );
  return LvArray::integerConversion< globalIndex >( hypre_IJMatrixColPartitioning( m_ij_mat )[0] );
}

globalIndex HypreMatrix::jupper() const
{
  GEOS_LAI_ASSERT( created() );
  return LvArray::integerConversion< globalIndex >( hypre_IJMatrixColPartitioning( m_ij_mat )[1] );
}

localIndex HypreMatrix::numLocalNonzeros() const
{
  GEOS_LAI_ASSERT( assembled() );
  HYPRE_Int const nnz_diag = hypre_CSRMatrixNumNonzeros( hypre_ParCSRMatrixDiag( m_parcsr_mat ) );
  HYPRE_Int const nnz_offd = hypre_CSRMatrixNumNonzeros( hypre_ParCSRMatrixOffd( m_parcsr_mat ) );
  return LvArray::integerConversion< localIndex >( nnz_diag + nnz_offd );
}

globalIndex HypreMatrix::numGlobalNonzeros() const
{
  return MpiWrapper::sum( LvArray::integerConversion< globalIndex >( numLocalNonzeros() ), comm() );
}

void HypreMatrix::print( std::ostream & os ) const
{
  GEOS_LAI_ASSERT( ready() );

  int const myRank = MpiWrapper::commRank( comm() );
  int const numProcs = MpiWrapper::commSize( comm() );
  char str[77];

  static constexpr char const lineFormat[] = "{:>11}{:>18}{:>18}{:>28.16e}\n";
  static constexpr char const headFormat[] = "{:>11}{:>18}{:>18}{:>28}\n";

  if( myRank == 0 )
  {
    GEOS_FMT_TO( str, sizeof( str ), headFormat, "MPI_Process", "GlobalRowID", "GlobalColID", "Value" );
    os << str;
  }

  for( int rank = 0; rank < numProcs; ++rank )
  {
    MpiWrapper::barrier( comm() );
    if( rank == myRank )
    {
      globalIndex const firstRowID = ilower();
      globalIndex const firstDiagColID = jlower();

      hypre::CSRData< true > diag{ hypre_ParCSRMatrixDiag( m_parcsr_mat ) };
      hypre::CSRData< true > offd{ hypre_ParCSRMatrixOffd( m_parcsr_mat ) };
      HYPRE_BigInt const * const colMapOffd = hypre_ParCSRMatrixColMapOffd( m_parcsr_mat );

      for( HYPRE_Int i = 0; i < diag.nrow; ++i )
      {
        for( HYPRE_Int k = diag.rowptr[i]; k < diag.rowptr[i + 1]; ++k )
        {
          GEOS_FMT_TO( str, sizeof( str ), lineFormat,
                       rank,
                       firstRowID + i,
                       firstDiagColID + diag.colind[k],
                       diag.values[k] );
          os << str;
        }
        if( offd.ncol > 0 )
        {
          for( HYPRE_Int k = offd.rowptr[i]; k < offd.rowptr[i + 1]; ++k )
          {
            GEOS_FMT_TO( str, sizeof( str ), lineFormat,
                         rank,
                         firstRowID + i,
                         colMapOffd[offd.colind[k]],
                         offd.values[k] );
            os << str;
          }
        }
      }
    }
  }
}

void HypreMatrix::write( string const & filename,
                         LAIOutputFormat const format ) const
{
  GEOS_LAI_ASSERT( ready() );

  switch( format )
  {
    case LAIOutputFormat::NATIVE_ASCII:
    {
      GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixPrintIJ( m_parcsr_mat, 1, 1, filename.c_str() ) );
      break;
    }
    case LAIOutputFormat::MATRIX_MARKET:
    {
      int const rank = MpiWrapper::commRank( comm() );

      globalIndex const numRows = numGlobalRows();
      globalIndex const numCols = numGlobalCols();
      globalIndex const numNonzeros = numGlobalNonzeros();

      // Write MatrixMarket header
      if( rank == 0 )
      {
        std::ofstream os( filename );
        GEOS_ERROR_IF( !os, GEOS_FMT( "Unable to open file for writing: {}", filename ) );
        os << "%%MatrixMarket matrix coordinate real general\n";
        os << GEOS_FMT( "{} {} {}\n", numRows, numCols, numNonzeros );
      }

      // Write matrix values
      if( numRows > 0 && numCols > 0 )
      {
        // Copy distributed parcsr matrix in a local CSR matrix on every process with at least one row
        // Warning: works for a parcsr matrix that is smaller than 2^31-1
        // A logical device location may map to host memory, depending on hypre's memory model.
        bool const onHost = hypre_GetActualMemLocation( hypre_ParCSRMatrixMemoryLocation( m_parcsr_mat ) ) == hypre_MEMORY_HOST;
        hypre_ParCSRMatrix * const hostMat = onHost ? m_parcsr_mat
                                                 : hypre_ParCSRMatrixClone_v2( m_parcsr_mat, 1, HYPRE_MEMORY_HOST );
        hypre_CSRMatrix * const fullMatrix = hypre_ParCSRMatrixToCSRMatrixAll( hostMat );
        if( !onHost )
        {
          GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixDestroy( hostMat ) );
        }

        // Identify the smallest process where CSRmatrix exists
        int const printRank = MpiWrapper::min( fullMatrix ? rank : MpiWrapper::commSize( comm() ), comm() );

        // Write to file CSRmatrix on one rank
        if( rank == printRank )
        {
          hypre::CSRData< true > csr{ fullMatrix };
          std::ofstream os( filename, std::ios_base::app );
          GEOS_ERROR_IF( !os, GEOS_FMT( "Unable to open file for writing on rank {}: {}", rank, filename ) );
          char str[64];
          int const width = static_cast< int >( std::log10( std::max( csr.nrow, csr.ncol ) ) ) + 1;

          for( HYPRE_Int i = 0; i < csr.nrow; i++ )
          {
            for( HYPRE_Int k = csr.rowptr[i]; k < csr.rowptr[i + 1]; k++ )
            {
              // MatrixMarket row/col indices are 1-based
              GEOS_FMT_TO( str, sizeof( str ), "{1:>{0}} {2:>{0}} {3:>24.16e}\n",
                           width, i + 1, csr.colind[k] + 1, csr.values[k] );
              os << str;
            }
          }
        }

        // Destroy temporary matrix
        GEOS_LAI_CHECK_ERROR( hypre_CSRMatrixDestroy( fullMatrix ) );
      }
      break;
    }
    default:
    {
      GEOS_ERROR( "Unsupported matrix output format" );
    }
  }
}

real64 HypreMatrix::norm1() const
{
  GEOS_LAI_ASSERT( ready() );

  HypreMatrix matT;
  transpose( matT );
  return matT.normInf();
}

real64 HypreMatrix::normInf() const
{
  GEOS_LAI_ASSERT( ready() );

  hypre::CSRData< true > diag{ hypre_ParCSRMatrixDiag( m_parcsr_mat ) };
  hypre::CSRData< true > offd{ hypre_ParCSRMatrixOffd( m_parcsr_mat ) };

  RAJA::ReduceMax< ReducePolicy< hypre::execPolicy >, HYPRE_Real > maxRowAbsSum( 0.0 );
  forAll< hypre::execPolicy >( numLocalRows(), [=] GEOS_HYPRE_DEVICE ( localIndex const localRow )
  {
    HYPRE_Real rowAbsSum = 0.0;
    for( HYPRE_Int j = diag.rowptr[localRow]; j < diag.rowptr[localRow + 1]; ++j )
    {
      rowAbsSum += LvArray::math::abs( diag.values[j] );
    }
    for( HYPRE_Int j = offd.rowptr[localRow]; j < offd.rowptr[localRow + 1]; ++j )
    {
      rowAbsSum += LvArray::math::abs( offd.values[j] );
    }
    maxRowAbsSum.max( rowAbsSum );
  } );

  return MpiWrapper::max( maxRowAbsSum.get(), comm() );

}

real64 HypreMatrix::normFrobenius() const
{
  GEOS_LAI_ASSERT( ready() );
  return hypre_ParCSRMatrixFnorm( m_parcsr_mat );
}

real64 HypreMatrix::normMax() const
{
  GEOS_LAI_ASSERT( ready() );
  real64 const maxNorm = std::max( hypre::computeMaxNorm( hypre_ParCSRMatrixDiag( m_parcsr_mat ) ),
                                   hypre::computeMaxNorm( hypre_ParCSRMatrixOffd( m_parcsr_mat ) ) );
  return MpiWrapper::max( maxNorm, comm() );
}

real64 HypreMatrix::normMax( arrayView1d< globalIndex const > const & rowIndices ) const
{
  GEOS_LAI_ASSERT( ready() );
  real64 const maxNorm = std::max( hypre::computeMaxNorm( hypre_ParCSRMatrixDiag( m_parcsr_mat ), rowIndices, ilower() ),
                                   hypre::computeMaxNorm( hypre_ParCSRMatrixOffd( m_parcsr_mat ), rowIndices, ilower() ) );
  return MpiWrapper::max( maxNorm, comm() );
}

void HypreMatrix::transpose( HypreMatrix & dst ) const
{
  GEOS_LAI_ASSERT( ready() );

  // Transpose this->m_parcsr_mat
  HYPRE_ParCSRMatrix dst_parcsr;
  GEOS_LAI_CHECK_ERROR( hypre_ParCSRMatrixTranspose( m_parcsr_mat, &dst_parcsr, 1 ) );

  // Create IJ layer (with matrix closed)
  dst.parCSRtoIJ( dst_parcsr );
}

MPI_Comm HypreMatrix::comm() const
{
  GEOS_LAI_ASSERT( created() );
  return hypre_IJMatrixComm( m_ij_mat );
}

void HypreMatrix::computeScalingVector( HypreVector & scaling ) const
{
  GEOS_LAI_ASSERT( ready() );

  // Get number of components
  HYPRE_Int num_tags = LvArray::integerConversion< HYPRE_Int >( m_dofManager->numComponents() );

  // Get local dof component labels
  array1d< HYPRE_Int > pointMarkers( numLocalRows() );
  m_dofManager->getLocalDofComponentLabels( pointMarkers );

  // Let hypre own the temporary vector so tagged scaling is free to resize
  // and attach metadata without mutating GEOS-managed vector storage.
  HYPRE_ParVector tempScaling = nullptr;
  GEOS_LAI_CHECK_ERROR( HYPRE_ParCSRMatrixComputeScalingTagged( m_parcsr_mat, 1, HYPRE_MEMORY_HOST, num_tags,
                                                                pointMarkers.data(), &tempScaling ) );

  // Copy the computed values back into the wrapped GEOS vector.
  scaling.create( numLocalRows(), comm() );
  GEOS_LAI_CHECK_ERROR( HYPRE_ParVectorCopy( tempScaling, scaling.unwrapped() ) );
  GEOS_LAI_CHECK_ERROR( HYPRE_ParVectorDestroy( tempScaling ) );
  scaling.touch();
}

}// end namespace geos
