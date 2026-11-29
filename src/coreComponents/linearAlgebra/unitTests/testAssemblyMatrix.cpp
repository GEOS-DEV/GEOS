/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file testAssemblyMatrix.cpp
 */

#include "common/AssemblyMatrixView.hpp"
#include "common/FieldSpecificationOps.hpp"
#include "linearAlgebra/AssemblyMatrix.hpp"
#include "linearAlgebra/solvers/KrylovSolver.hpp"
#include "linearAlgebra/solvers/PreconditionerIdentity.hpp"
#include "linearAlgebra/unitTests/testLinearAlgebraUtils.hpp"

#ifdef GEOS_USE_HYPRE
#include "linearAlgebra/interfaces/hypre/HypreMatrix.hpp"
#include "linearAlgebra/interfaces/hypre/HypreInterface.hpp"
#endif

#include <gtest/gtest.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <memory>
#include <random>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <sys/resource.h>
#include <unistd.h>

#if defined( GEOS_USE_CUDA )
#include <cuda_runtime_api.h>
#elif defined( GEOS_USE_HIP )
#include <hip/hip_runtime_api.h>
#endif

using namespace geos;

namespace
{

localIndex constexpr localRows = 2;
localIndex constexpr contributionsPerRow = 64;

struct CopyingBackend
{
  ParallelMatrix matrix;

  void create( CRSMatrixView< real64 const, globalIndex const > const & localMatrix,
               localIndex const localColumns,
               MPI_Comm const & comm )
  {
    matrix.create( localMatrix, localColumns, comm );
  }
};

SparsityPattern< globalIndex > makeSmallPattern( globalIndex const numGlobalRows,
                                                 globalIndex const rankOffset,
                                                 bool const expanded )
{
  localIndex const maxRowEntries = expanded ? 3 : 2;
  SparsityPattern< globalIndex > pattern( localRows, numGlobalRows, maxRowEntries );

  for( localIndex row = 0; row < localRows; ++row )
  {
    globalIndex const globalRow = rankOffset + row;
    // A vector rather than a fixed-size array: GCC 13 reports -Werror=array-bounds for
    // std::sort over a short, variable-length range of a local array.
    stdVector< globalIndex > columns{ globalRow };

    if( expanded )
    {
      columns.push_back( ( globalRow + 1 ) % numGlobalRows );
      columns.push_back( ( globalRow + numGlobalRows - 1 ) % numGlobalRows );
    }
    else
    {
      columns.push_back( numGlobalRows - globalRow - 1 );
    }

    std::sort( columns.begin(), columns.end() );
    columns.erase( std::unique( columns.begin(), columns.end() ), columns.end() );
    pattern.insertNonZeros( row, columns.data(), columns.data() + columns.size() );
  }

  pattern.compress();
  return pattern;
}

SparsityPattern< globalIndex > makeDensePattern( localIndex const numLocalRows,
                                                 globalIndex const numGlobalColumns )
{
  SparsityPattern< globalIndex > pattern( numLocalRows,
                                          numGlobalColumns,
                                          static_cast< localIndex >( numGlobalColumns ) );
  globalIndex columns[ 6 ];
  for( globalIndex column = 0; column < numGlobalColumns; ++column )
  {
    columns[ column ] = column;
  }
  for( localIndex row = 0; row < numLocalRows; ++row )
  {
    pattern.insertNonZeros( row, columns, columns + numGlobalColumns );
  }
  pattern.compress();
  return pattern;
}

SparsityPattern< globalIndex > makeBandPattern( globalIndex const numGlobalRows,
                                                localIndex const numLocalRows,
                                                globalIndex const rankOffset,
                                                localIndex const entriesPerRow )
{
  SparsityPattern< globalIndex > pattern( numLocalRows, numGlobalRows, entriesPerRow );
  for( localIndex row = 0; row < numLocalRows; ++row )
  {
    globalIndex const globalRow = rankOffset + row;
    globalIndex columns[ 27 ];
    localIndex count = 0;
    for( localIndex entry = 0; entry < entriesPerRow; ++entry )
    {
      globalIndex offset = 0;
      if( entry > 0 )
      {
        globalIndex const magnitude = ( entry + 1 ) / 2;
        offset = entry % 2 == 1 ? magnitude : -magnitude;
      }
      globalIndex candidate = ( globalRow + offset ) % numGlobalRows;
      if( candidate < 0 )
      {
        candidate += numGlobalRows;
      }
      bool duplicate = false;
      for( localIndex j = 0; j < count; ++j )
      {
        duplicate = duplicate || columns[j] == candidate;
      }
      if( !duplicate )
      {
        columns[count++] = candidate;
      }
    }
    std::sort( columns, columns + count );
    pattern.insertNonZeros( row, columns, columns + count );
  }
  pattern.compress();
  return pattern;
}

void assembleConcurrently( AssemblyMatrixView const & matrix,
                           globalIndex const rankOffset,
                           localIndex const contributors,
                           real64 const diagonalIncrement,
                           real64 const offDiagonalIncrement )
{
  localIndex const workItems = matrix.numRows() * contributors;
  forAll< geos::parallelDevicePolicy<> >( workItems,
                                          [=] GEOS_DEVICE ( localIndex const item )
  {
    localIndex const row = item % matrix.numRows();
    globalIndex const globalRow = rankOffset + row;
    AssemblyMatrixRowColumns const rowColumns = matrix.getColumns( row );
    localIndex const count = matrix.numNonZeros( row );
    globalIndex columns[ 27 ];
    real64 values[ 27 ];
    for( localIndex j = 0; j < count; ++j )
    {
      columns[j] = rowColumns[j];
      values[j] = columns[j] == globalRow ? diagonalIncrement : offDiagonalIncrement;
    }
    matrix.addToRowBinarySearchUnsorted< parallelDeviceAtomic >( row, columns, values, count );
  } );
}

void applyDirichletRow( AssemblyMatrixView const & matrix,
                        globalIndex const dof,
                        globalIndex const rankOffset,
                        real64 const bcValue,
                        real64 const fieldValue,
                        real64 & rhsValue )
{
  RAJA::ReduceSum< parallelDeviceReduce, real64 > rhsReduction( 0.0 );
  forAll< geos::parallelDevicePolicy<> >( 1, [=] GEOS_DEVICE ( localIndex const )
  {
    real64 localRhs = 0.0;
    FieldSpecificationEqual::SpecifyFieldValue( dof, rankOffset, matrix, localRhs, bcValue, fieldValue );
    rhsReduction += localRhs;
  } );
  rhsValue = rhsReduction.get();
}

void expectSameRows( AssemblyMatrixView const & lhs,
                     AssemblyMatrixView const & rhs )
{
  ASSERT_EQ( lhs.numRows(), rhs.numRows() );
  ASSERT_EQ( lhs.numColumns(), rhs.numColumns() );

  RAJA::ReduceSum< ReducePolicy< geos::parallelDevicePolicy<> >, localIndex > mismatches( 0 );
  forAll< geos::parallelDevicePolicy<> >( lhs.numRows(), [=] GEOS_DEVICE ( localIndex const row )
  {
    localIndex const lhsCount = lhs.numNonZeros( row );
    localIndex const rhsCount = rhs.numNonZeros( row );
    if( lhsCount != rhsCount )
    {
      mismatches += 1;
      return;
    }

    auto const lhsColumns = lhs.getColumns( row );
    auto const lhsValues = lhs.getEntries( row );
    auto const rhsColumns = rhs.getColumns( row );
    auto const rhsValues = rhs.getEntries( row );
    for( localIndex i = 0; i < lhsCount; ++i )
    {
      localIndex match = -1;
      for( localIndex j = 0; j < rhsCount; ++j )
      {
        if( lhsColumns[i] == rhsColumns[j] )
        {
          match = j;
          break;
        }
      }
      if( match < 0 )
      {
        mismatches += 1;
      }
      else
      {
        real64 const difference = lhsValues[i] - rhsValues[match];
        if( difference > 1e-12 || difference < -1e-12 )
        {
          mismatches += 1;
        }
      }
    }
  } );
  EXPECT_EQ( mismatches.get(), 0 );
}

void fillDeterministicValues( AssemblyMatrixView const & matrix,
                              globalIndex const firstRow,
                              real64 const base,
                              real64 const rowScale,
                              real64 const columnScale )
{
  forAll< geos::parallelDevicePolicy<> >( matrix.numRows(),
                                          [=] GEOS_DEVICE ( localIndex const row )
  {
    auto const columns = matrix.getColumns( row );
    auto const values = matrix.getEntries( row );
    for( localIndex entry = 0; entry < columns.size(); ++entry )
    {
      values[ entry ] = base + rowScale * ( firstRow + row ) + columnScale * ( columns[ entry ] + 1 );
    }
  } );
}

#ifdef GEOS_USE_HYPRE
void expectSameBackendMatrix( HypreMatrix const & lhs,
                              HypreMatrix const & rhs )
{
  EXPECT_EQ( lhs.numGlobalRows(), rhs.numGlobalRows() );
  EXPECT_EQ( lhs.numGlobalCols(), rhs.numGlobalCols() );
  EXPECT_EQ( lhs.numLocalRows(), rhs.numLocalRows() );
  EXPECT_EQ( lhs.numLocalCols(), rhs.numLocalCols() );

  CRSMatrix< real64, globalIndex > lhsCrs = lhs.extract();
  CRSMatrix< real64, globalIndex > rhsCrs = rhs.extract();
  AssemblyMatrixView lhsView = lhsCrs.toView();
  AssemblyMatrixView rhsView = rhsCrs.toView();
  lhsView.move( parallelDeviceMemorySpace, false );
  rhsView.move( parallelDeviceMemorySpace, false );
  expectSameRows( lhsView, rhsView );
}
#endif

real64 getEntry( AssemblyMatrixView const & matrix,
                 localIndex const row,
                 globalIndex const column )
{
  RAJA::ReduceSum< parallelDeviceReduce, real64 > value( 0.0 );
  forAll< geos::parallelDevicePolicy<> >( 1, [=] GEOS_DEVICE ( localIndex const )
  {
    value += matrix.value( row, column );
  } );
  return value.get();
}

template< typename MATRIX >
void expectNativeAliasesBackendStorage( MATRIX & backend,
                                        AssemblyMatrixT< MATRIX > const & owner )
{
  GEOS_UNUSED_VAR( backend, owner );
#ifdef GEOS_USE_HYPRE
  if constexpr ( std::is_same_v< MATRIX, HypreMatrix > )
  {
    if constexpr ( HypreMatrix::supportsDirectAssembly )
    {
      // Native storage can be switched off with GEOS_HYPRE_DIRECT_ASSEMBLY=0.
      if( !HypreMatrix::nativeAssemblyEnabled() )
      {
        return;
      }
      ASSERT_TRUE( owner.usesNativeStorage() );
      AssemblyMatrixView const ownerView = owner.toView();
      AssemblyMatrixView const backendView = backend.assemblyView();
      RAJA::ReduceMin< ReducePolicy< geos::parallelDevicePolicy<> >, integer > sameAddresses( 1 );
      forAll< geos::parallelDevicePolicy<> >( ownerView.numRows(), [=] GEOS_DEVICE ( localIndex const row )
      {
        auto const ownerValues = ownerView.getEntries( row );
        auto const backendValues = backendView.getEntries( row );
        if( ownerValues.size() != backendValues.size() )
        {
          sameAddresses.min( 0 );
          return;
        }
        for( localIndex i = 0; i < ownerValues.size(); ++i )
        {
          if( &ownerValues[i] != &backendValues[i] )
          {
            sameAddresses.min( 0 );
          }
        }
      } );
      EXPECT_EQ( sameAddresses.get(), 1 );
    }
  }
#endif
}

template< typename MATRIX >
void verifyNativeCopyMoveReset( MATRIX & original,
                                globalIndex const rankOffset,
                                globalIndex const globalRows )
{
#ifdef GEOS_USE_HYPRE
  if constexpr ( std::is_same_v< MATRIX, HypreMatrix > && HypreMatrix::supportsDirectAssembly )
  {
    // Native storage can be switched off with GEOS_HYPRE_DIRECT_ASSEMBLY=0.
    if( !HypreMatrix::nativeAssemblyEnabled() )
    {
      return;
    }
    CRSMatrix< real64, globalIndex > originalSnapshot = original.extract();
    AssemblyMatrixView originalView = originalSnapshot.toView();
    originalView.move( parallelDeviceMemorySpace, false );

    MATRIX copied( original );
    ASSERT_TRUE( copied.ready() );
    CRSMatrix< real64, globalIndex > copiedSnapshot = copied.extract();
    AssemblyMatrixView copiedView = copiedSnapshot.toView();
    copiedView.move( parallelDeviceMemorySpace, false );
    expectSameRows( copiedView, originalView );

    MATRIX moved( std::move( copied ) );
    ASSERT_TRUE( moved.ready() );
    CRSMatrix< real64, globalIndex > movedSnapshot = moved.extract();
    AssemblyMatrixView movedViewSnapshot = movedSnapshot.toView();
    movedViewSnapshot.move( parallelDeviceMemorySpace, false );
    expectSameRows( movedViewSnapshot, originalView );

    moved.beginAssembly();
    AssemblyMatrixView movedAssemblyView = moved.assemblyView();
    movedAssemblyView.move( parallelDeviceMemorySpace, false );
    movedAssemblyView.zero();
    assembleConcurrently( movedAssemblyView, rankOffset, 1, 10.0, -1.0 );
    moved.endAssembly();

    CRSMatrix< real64, globalIndex > changedMovedSnapshot = moved.extract();
    AssemblyMatrixView changedMovedView = changedMovedSnapshot.toView();
    changedMovedView.move( parallelDeviceMemorySpace, false );
    EXPECT_DOUBLE_EQ( getEntry( changedMovedView, 0, rankOffset ), 10.0 );
    EXPECT_DOUBLE_EQ( getEntry( changedMovedView, 0, globalRows - rankOffset - 1 ), -1.0 );

    CRSMatrix< real64, globalIndex > originalAfterCopyAssembly = original.extract();
    AssemblyMatrixView originalAfterCopyView = originalAfterCopyAssembly.toView();
    originalAfterCopyView.move( parallelDeviceMemorySpace, false );
    expectSameRows( originalAfterCopyView, originalView );

    moved.reset();
    EXPECT_FALSE( moved.created() );
    EXPECT_TRUE( original.ready() );
    CRSMatrix< real64, globalIndex > originalAfterReset = original.extract();
    AssemblyMatrixView originalAfterResetView = originalAfterReset.toView();
    originalAfterResetView.move( parallelDeviceMemorySpace, false );
    expectSameRows( originalAfterResetView, originalView );
  }
#else
  GEOS_UNUSED_VAR( original, rankOffset, globalRows );
#endif
}

template< typename MATRIX >
void verifyExportDuringOpenNativeAssembly( MATRIX & backend,
                                           AssemblyMatrixT< MATRIX > & owner,
                                           globalIndex const rankOffset,
                                           globalIndex const globalRows )
{
#ifdef GEOS_USE_HYPRE
  if constexpr ( std::is_same_v< MATRIX, HypreMatrix > && HypreMatrix::supportsDirectAssembly )
  {
    // Native storage can be switched off with GEOS_HYPRE_DIRECT_ASSEMBLY=0.
    if( !HypreMatrix::nativeAssemblyEnabled() )
    {
      return;
    }
    EXPECT_TRUE( backend.closed() );
    if( !backend.closed() )
    {
      return;
    }

    // Exporting a completed matrix must preserve the closed state too.
    {
      CRSMatrix< real64, globalIndex > closedSnapshot = owner.exportCRS();
      EXPECT_TRUE( backend.closed() );
      AssemblyMatrixView closedView = closedSnapshot.toView();
      closedView.move( parallelDeviceMemorySpace, false );
      EXPECT_DOUBLE_EQ( getEntry( closedView, 0, rankOffset ), 64.0 );
    }

    owner.beginAssembly();
    EXPECT_FALSE( backend.closed() );
    if( backend.closed() )
    {
      return;
    }

    CRSMatrix< real64, globalIndex > callbackSnapshot = owner.exportCRS();
    EXPECT_FALSE( backend.closed() );
    if( backend.closed() )
    {
      return;
    }
    AssemblyMatrixView callbackView = callbackSnapshot.toView();
    callbackView.move( parallelDeviceMemorySpace, false );
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 0, rankOffset ), 64.0 );
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 0, globalRows - rankOffset - 1 ), 0.0 );
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 1, rankOffset + 1 ), 64.0 );
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 1, globalRows - rankOffset - 2 ), -16.0 );

    AssemblyMatrixView openView = owner.toView();
    openView.move( parallelDeviceMemorySpace, false );
    owner.template setValues< geos::parallelDevicePolicy<> >( 0.0 );
    EXPECT_FALSE( backend.closed() );
    assembleConcurrently( openView, rankOffset, 1, 1.0, 0.5 );
    owner.finishAssembly();
    EXPECT_TRUE( backend.closed() );

    // The callback snapshot owns its CRS copy and is unchanged by native writes.
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 0, rankOffset ), 64.0 );
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 0, globalRows - rankOffset - 1 ), 0.0 );
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 1, rankOffset + 1 ), 64.0 );
    EXPECT_DOUBLE_EQ( getEntry( callbackView, 1, globalRows - rankOffset - 2 ), -16.0 );

    CRSMatrix< real64, globalIndex > assembledSnapshot = backend.extract();
    AssemblyMatrixView assembledView = assembledSnapshot.toView();
    assembledView.move( parallelDeviceMemorySpace, false );
    EXPECT_DOUBLE_EQ( getEntry( assembledView, 0, rankOffset ), 1.0 );
    EXPECT_DOUBLE_EQ( getEntry( assembledView, 0, globalRows - rankOffset - 1 ), 0.5 );
    EXPECT_DOUBLE_EQ( getEntry( assembledView, 1, rankOffset + 1 ), 1.0 );
    EXPECT_DOUBLE_EQ( getEntry( assembledView, 1, globalRows - rankOffset - 2 ), 0.5 );
  }
#else
  GEOS_UNUSED_VAR( backend, owner, rankOffset, globalRows );
#endif
}

template< typename MATRIX >
void verifyNativePartitionEdgeGraphs()
{
#ifdef GEOS_USE_HYPRE
  if constexpr ( std::is_same_v< MATRIX, HypreMatrix > && HypreMatrix::supportsDirectAssembly )
  {
    // Native storage can be switched off with GEOS_HYPRE_DIRECT_ASSEMBLY=0.
    if( !HypreMatrix::nativeAssemblyEnabled() )
    {
      return;
    }
    int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
    int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
    if( ranks != 2 )
    {
      return;
    }

    // Two rows by three columns with uneven column ownership exercises a
    // rectangular ParCSR graph and different row/column partition starts.
    {
      globalIndex constexpr globalRows = 2;
      globalIndex constexpr globalColumns = 3;
      localIndex constexpr localGraphRows = 1;
      localIndex const localColumns = rank == 0 ? 1 : 2;
      globalIndex const rankOffset = rank;
      SparsityPattern< globalIndex > pattern( localGraphRows, globalColumns, 3 );
      globalIndex const rowColumns[3] = { 0, 1, 2 };
      if( rank == 0 )
      {
        globalIndex const columns[2] = { 0, 2 };
        pattern.insertNonZeros( 0, columns, columns + 2 );
      }
      else
      {
        pattern.insertNonZeros( 0, rowColumns, rowColumns + 3 );
      }
      pattern.compress();

      HypreMatrix backend;
      AssemblyMatrixT< HypreMatrix > owner;
      owner.bind( backend, localColumns, MPI_COMM_GEOS );
      owner.assimilate< geos::parallelDevicePolicy<> >( std::move( pattern ) );
      ASSERT_TRUE( owner.usesNativeStorage() );
      owner.move( parallelDeviceMemorySpace, false );
      owner.zero();
      AssemblyMatrixView view = owner.toView();
      view.move( parallelDeviceMemorySpace, false );
      assembleConcurrently( view, rankOffset, 4, 2.0, -0.5 );
      owner.finishAssembly();

      SparsityPattern< globalIndex > legacyPattern( localGraphRows, globalColumns, 3 );
      if( rank == 0 )
      {
        globalIndex const columns[2] = { 0, 2 };
        legacyPattern.insertNonZeros( 0, columns, columns + 2 );
      }
      else
      {
        legacyPattern.insertNonZeros( 0, rowColumns, rowColumns + 3 );
      }
      legacyPattern.compress();
      CRSMatrix< real64, globalIndex > legacy;
      legacy.assimilate< geos::parallelDevicePolicy<> >( std::move( legacyPattern ) );
      AssemblyMatrixView legacyView = legacy.toView();
      legacyView.move( parallelDeviceMemorySpace, false );
      legacyView.zero();
      assembleConcurrently( legacyView, rankOffset, 4, 2.0, -0.5 );

      CRSMatrix< real64, globalIndex > exported = owner.exportCRS();
      AssemblyMatrixView exportedView = exported.toView();
      exportedView.move( parallelDeviceMemorySpace, false );
      expectSameRows( exportedView, legacyView );
      EXPECT_EQ( backend.numGlobalRows(), globalRows );
      EXPECT_EQ( backend.numGlobalCols(), globalColumns );
      EXPECT_DOUBLE_EQ( getEntry( exportedView, 0, rankOffset ), 8.0 );
      EXPECT_DOUBLE_EQ( getEntry( exportedView, 0, rank == 0 ? 2 : 0 ), -2.0 );
    }

    // Rank zero owns zero rows and one column; rank one owns two rows and one
    // column. This is a square global matrix with uneven row/column partitions,
    // and rank one's first row has a diagonal column outside its local columns.
    {
      globalIndex constexpr globalRows = 2;
      globalIndex constexpr globalColumns = 2;
      localIndex const localGraphRows = rank == 0 ? 0 : 2;
      localIndex constexpr localColumns = 1;
      SparsityPattern< globalIndex > pattern( localGraphRows, globalColumns, 2 );
      for( localIndex row = 0; row < localGraphRows; ++row )
      {
        globalIndex const columns[2] = { 0, 1 };
        pattern.insertNonZeros( row, columns, columns + 2 );
      }
      pattern.compress();

      HypreMatrix backend;
      AssemblyMatrixT< HypreMatrix > owner;
      owner.bind( backend, localColumns, MPI_COMM_GEOS );
      owner.assimilate< geos::parallelDevicePolicy<> >( std::move( pattern ) );
      ASSERT_TRUE( owner.usesNativeStorage() );
      owner.move( parallelDeviceMemorySpace, false );
      owner.zero();
      AssemblyMatrixView view = owner.toView();
      view.move( parallelDeviceMemorySpace, false );
      assembleConcurrently( view, 0, 3, 1.0, -0.5 );
      owner.finishAssembly();

      if( rank == 0 )
      {
        CRSMatrix< real64, globalIndex > emptyNativeExport = owner.toView().exportCRS();
        EXPECT_EQ( emptyNativeExport.numRows(), 0 );
        EXPECT_EQ( emptyNativeExport.numColumns(), globalColumns );
        EXPECT_EQ( emptyNativeExport.numNonZeros(), 0 );
      }

      SparsityPattern< globalIndex > legacyPattern( localGraphRows, globalColumns, 2 );
      for( localIndex row = 0; row < localGraphRows; ++row )
      {
        globalIndex const columns[2] = { 0, 1 };
        legacyPattern.insertNonZeros( row, columns, columns + 2 );
      }
      legacyPattern.compress();
      CRSMatrix< real64, globalIndex > legacy;
      legacy.assimilate< geos::parallelDevicePolicy<> >( std::move( legacyPattern ) );
      AssemblyMatrixView legacyView = legacy.toView();
      legacyView.move( parallelDeviceMemorySpace, false );
      legacyView.zero();
      assembleConcurrently( legacyView, 0, 3, 1.0, -0.5 );

      CRSMatrix< real64, globalIndex > exported = owner.exportCRS();
      AssemblyMatrixView exportedView = exported.toView();
      exportedView.move( parallelDeviceMemorySpace, false );
      expectSameRows( exportedView, legacyView );
      EXPECT_EQ( backend.numGlobalRows(), globalRows );
      EXPECT_EQ( backend.numGlobalCols(), globalColumns );
      EXPECT_EQ( backend.numLocalRows(), localGraphRows );
      EXPECT_EQ( backend.numLocalCols(), localColumns );
      EXPECT_EQ( backend.ilower(), 0 );
      EXPECT_EQ( backend.jlower(), rank );
      if( rank == 1 )
      {
        EXPECT_DOUBLE_EQ( getEntry( exportedView, 0, 0 ), 3.0 );
        EXPECT_DOUBLE_EQ( getEntry( exportedView, 0, 1 ), -1.5 );
        EXPECT_DOUBLE_EQ( getEntry( exportedView, 1, 0 ), -1.5 );
        EXPECT_DOUBLE_EQ( getEntry( exportedView, 1, 1 ), 3.0 );
      }
    }
  }
#endif
}

size_t currentRssBytes()
{
  std::ifstream statm( "/proc/self/statm" );
  uint64_t totalPages = 0;
  uint64_t residentPages = 0;
  if( statm >> totalPages >> residentPages )
  {
    return static_cast< size_t >( residentPages ) * static_cast< size_t >( ::sysconf( _SC_PAGESIZE ) );
  }
  return 0;
}

size_t peakRssBytes()
{
  rusage usage{};
  if( getrusage( RUSAGE_SELF, &usage ) != 0 )
  {
    return 0;
  }
  // Linux reports ru_maxrss in KiB.
  return static_cast< size_t >( usage.ru_maxrss ) * 1024;
}

#if defined( GEOS_USE_CUDA ) || defined( GEOS_USE_HIP )
struct DeviceMemorySnapshot
{
  bool querySucceeded = false;
  size_t freeBytes = 0;
  size_t totalBytes = 0;
};

DeviceMemorySnapshot captureDeviceMemory( int const rank )
{
  parallelDeviceSync();
  MpiWrapper::barrier( MPI_COMM_GEOS );

  DeviceMemorySnapshot snapshot;
  if( rank == 0 )
  {
#if defined( GEOS_USE_CUDA )
    snapshot.querySucceeded = cudaMemGetInfo( &snapshot.freeBytes, &snapshot.totalBytes ) == cudaSuccess;
#elif defined( GEOS_USE_HIP )
    snapshot.querySucceeded = hipMemGetInfo( &snapshot.freeBytes, &snapshot.totalBytes ) == hipSuccess;
#endif
  }

  // Keep other ranks at this phase boundary until the device-wide sample is complete.
  MpiWrapper::barrier( MPI_COMM_GEOS );
  return snapshot;
}
#endif

struct MemoryReportOptions
{
  bool enabled = false;
  std::string mode;
  std::string backend = "active";
  localIndex rowsPerRank = 100000;
  localIndex entriesPerRow = 7;
};

template< typename INTERFACE >
void runMemoryReport( MemoryReportOptions const & options )
{
  using Matrix = typename INTERFACE::ParallelMatrix;
  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const rankOffset = static_cast< globalIndex >( rank ) * options.rowsPerRank;
  globalIndex const globalRows = static_cast< globalIndex >( ranks ) * options.rowsPerRank;
  size_t const currentBefore = currentRssBytes();
  size_t const peakBefore = peakRssBytes();
#if defined( GEOS_USE_CUDA ) || defined( GEOS_USE_HIP )
  DeviceMemorySnapshot const deviceBefore = captureDeviceMemory( rank );
#endif
  Matrix backend;
  CRSMatrix< real64, globalIndex > legacy;
  AssemblyMatrixT< Matrix > owner;
  size_t legacyCrsValueBytes = 0;
  size_t legacyCrsCapacityEntries = 0;
  size_t fallbackValueBytes = 0;
  size_t backendValueBytes = 0;
  size_t knownMatrixValueBytes = 0;
  globalIndex backendLocalNonzeros = 0;
  globalIndex backendGlobalNonzeros = 0;
  localIndex backendLocalRows = 0;
  localIndex backendLocalColumns = 0;
  globalIndex backendGlobalRows = 0;
  globalIndex backendGlobalColumns = 0;
  bool nativeStorage = false;

  SparsityPattern< globalIndex > pattern = makeBandPattern( globalRows,
                                                            options.rowsPerRank,
                                                            rankOffset,
                                                            options.entriesPerRow );
  if( options.mode == "legacy" )
  {
    legacy.assimilate< geos::parallelDevicePolicy<> >( std::move( pattern ) );
    legacy.move( parallelDeviceMemorySpace, false );
    AssemblyMatrixView const legacyView = legacy.toView();
    legacyView.setValues< geos::parallelDevicePolicy<> >( 1.0 );
    legacyCrsCapacityEntries = static_cast< size_t >( legacy.nonZeroCapacity() );
    legacyCrsValueBytes = legacyCrsCapacityEntries * sizeof( real64 );

    backend.create( legacy.toViewConst(), options.rowsPerRank, MPI_COMM_GEOS );
    backendLocalNonzeros = backend.numLocalNonzeros();
    backendValueBytes = static_cast< size_t >( backendLocalNonzeros ) * sizeof( real64 );
    backendGlobalNonzeros = MpiWrapper::sum( backendLocalNonzeros, MPI_COMM_GEOS );
    knownMatrixValueBytes = legacyCrsValueBytes + backendValueBytes;
    backendLocalRows = backend.numLocalRows();
    backendLocalColumns = backend.numLocalCols();
    backendGlobalRows = backend.numGlobalRows();
    backendGlobalColumns = backend.numGlobalCols();
  }
  else
  {
    owner.bind( backend, options.rowsPerRank, MPI_COMM_GEOS );
    owner.template assimilate< geos::parallelDevicePolicy<> >( std::move( pattern ) );
    owner.move( parallelDeviceMemorySpace, false );
    owner.zero();
    owner.finishAssembly();
    nativeStorage = owner.usesNativeStorage();
    fallbackValueBytes = owner.fallbackValueBytes();
    backendLocalNonzeros = backend.numLocalNonzeros();
    backendValueBytes = static_cast< size_t >( backendLocalNonzeros ) * sizeof( real64 );
    backendGlobalNonzeros = MpiWrapper::sum( backendLocalNonzeros, MPI_COMM_GEOS );
    knownMatrixValueBytes = fallbackValueBytes + backendValueBytes;
    backendLocalRows = backend.numLocalRows();
    backendLocalColumns = backend.numLocalCols();
    backendGlobalRows = backend.numGlobalRows();
    backendGlobalColumns = backend.numGlobalCols();
  }

#if defined( GEOS_USE_CUDA ) || defined( GEOS_USE_HIP )
  DeviceMemorySnapshot const deviceAfter = captureDeviceMemory( rank );
#endif
  size_t const currentAfter = currentRssBytes();
  size_t const peakAfter = peakRssBytes();
  std::ostringstream line;
  line << "assembly-memory-report"
       << " mode=" << options.mode
       << " backend=" << options.backend
       << " rank=" << rank
       << " rows_local=" << options.rowsPerRank
       << " rows_global=" << globalRows
       << " nnz_per_row_requested=" << options.entriesPerRow
       << " backend_local_rows=" << backendLocalRows
       << " backend_local_columns=" << backendLocalColumns
       << " backend_global_rows=" << backendGlobalRows
       << " backend_global_columns=" << backendGlobalColumns
       << " backend_local_nnz=" << backendLocalNonzeros
       << " backend_global_nnz=" << backendGlobalNonzeros
       << " backend_value_bytes=" << backendValueBytes
       << " legacy_crs_capacity_entries=" << legacyCrsCapacityEntries
       << " legacy_crs_value_capacity_bytes=" << legacyCrsValueBytes
       << " fallback_value_bytes=" << fallbackValueBytes
       << " known_matrix_value_bytes=" << knownMatrixValueBytes
       << " assembly_owner_native=" << ( nativeStorage ? "true" : "false" )
       << " process_rss_before_bytes=" << currentBefore
       << " process_rss_after_bytes=" << currentAfter
       << " process_rss_delta_bytes=" << ( currentAfter >= currentBefore ? currentAfter - currentBefore : 0 )
       << " process_peak_rss_before_bytes=" << peakBefore
       << " process_peak_rss_after_bytes=" << peakAfter
       << " process_peak_rss_delta_bytes=" << ( peakAfter >= peakBefore ? peakAfter - peakBefore : 0 );
#if defined( GEOS_USE_CUDA ) || defined( GEOS_USE_HIP )
  if( rank == 0 )
  {
    line << " device_memory_scope=rank0_visible_device_wide_no_mpi_sum"
         << " device_memory_sample_rank=0"
         << " device_memory_mpi_ranks=" << ranks
         << " device_memory_before_query_succeeded=" << ( deviceBefore.querySucceeded ? "true" : "false" )
         << " device_memory_after_query_succeeded=" << ( deviceAfter.querySucceeded ? "true" : "false" );
    if( deviceBefore.querySucceeded )
    {
      line << " device_memory_total_before_bytes=" << deviceBefore.totalBytes
           << " device_memory_free_before_bytes=" << deviceBefore.freeBytes
           << " device_memory_used_before_bytes=" << deviceBefore.totalBytes - deviceBefore.freeBytes;
    }
    if( deviceAfter.querySucceeded )
    {
      line << " device_memory_total_after_bytes=" << deviceAfter.totalBytes
           << " device_memory_free_after_bytes=" << deviceAfter.freeBytes
           << " device_memory_used_after_bytes=" << deviceAfter.totalBytes - deviceAfter.freeBytes;
    }
  }
#endif
  line << "\n";
  std::cout << line.str() << std::flush;
}

MemoryReportOptions parseMemoryOptions( int & argc, char * * argv )
{
  MemoryReportOptions options;
  int outputArg = 1;
  for( int inputArg = 1; inputArg < argc; ++inputArg )
  {
    std::string const arg( argv[inputArg] );
    auto const parseInteger = [&]( std::string const & prefix, localIndex & destination )
    {
      if( arg.rfind( prefix, 0 ) == 0 )
      {
        destination = static_cast< localIndex >( std::stoll( arg.substr( prefix.size() ) ) );
        return true;
      }
      return false;
    };

    if( arg.rfind( "--assembly-memory-report=", 0 ) == 0 )
    {
      options.enabled = true;
      options.mode = arg.substr( std::string( "--assembly-memory-report=" ).size() );
    }
    else if( arg.rfind( "--assembly-memory-backend=", 0 ) == 0 )
    {
      options.backend = arg.substr( std::string( "--assembly-memory-backend=" ).size() );
    }
    else if( parseInteger( "--assembly-memory-rows=", options.rowsPerRank ) )
    {}
    else if( parseInteger( "--assembly-memory-nnz-per-row=", options.entriesPerRow ) )
    {}
    else
    {
      argv[outputArg++] = argv[inputArg];
    }
  }
  argc = outputArg;
  return options;
}

template< typename INTERFACE >
void runAssemblyLifecycleTest()
{
  using Matrix = typename INTERFACE::ParallelMatrix;
  using Vector = typename INTERFACE::ParallelVector;
  using Owner = AssemblyMatrixT< Matrix >;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  Matrix backend;
  Owner owner;
  owner.bind( backend, localRows, MPI_COMM_GEOS );
  SparsityPattern< globalIndex > pattern = makeSmallPattern( globalRows, rankOffset, false );
  owner.template assimilate< geos::parallelDevicePolicy<> >( std::move( pattern ) );
  if( owner.usesNativeStorage() )
  {
    EXPECT_EQ( pattern.numRows(), 0 );
    EXPECT_EQ( pattern.numColumns(), 0 );
    EXPECT_EQ( pattern.nonZeroCapacity(), 0 );
  }

  CRSMatrix< real64, globalIndex > legacy;
  legacy.assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, false ) );
  AssemblyMatrixView legacyView = legacy.toView();
  owner.move( parallelDeviceMemorySpace, false );
  legacyView.move( parallelDeviceMemorySpace, false );
  owner.zero();
  legacyView.zero();
  AssemblyMatrixView ownerView = owner.toView();
  ownerView.move( parallelDeviceMemorySpace, false );
  legacyView.move( parallelDeviceMemorySpace, false );
  assembleConcurrently( ownerView, rankOffset, contributionsPerRow, 1.0, -0.25 );
  assembleConcurrently( legacyView, rankOffset, contributionsPerRow, 1.0, -0.25 );

  real64 ownerRhs = 0.0;
  real64 legacyRhs = 0.0;
  applyDirichletRow( ownerView, rankOffset, rankOffset, 2.0, 0.5, ownerRhs );
  applyDirichletRow( legacyView, rankOffset, rankOffset, 2.0, 0.5, legacyRhs );
  EXPECT_DOUBLE_EQ( ownerRhs, legacyRhs );
  EXPECT_DOUBLE_EQ( ownerRhs, -96.0 );

  owner.finishAssembly();
#ifdef GEOS_USE_HYPRE
  verifyNativeCopyMoveReset( backend, rankOffset, globalRows );
#endif
  auto exported = owner.exportCRS();
  AssemblyMatrixView exportedView = exported.toView();
  legacyView = legacy.toView();
  exportedView.move( parallelDeviceMemorySpace, false );
  legacyView.move( parallelDeviceMemorySpace, false );
  expectSameRows( exportedView, legacyView );

  size_t const legacyValueBytes = static_cast< size_t >( legacy.nonZeroCapacity() ) * sizeof( real64 );
  ASSERT_GT( legacyValueBytes, 0U );
  if( owner.usesNativeStorage() )
  {
    EXPECT_EQ( owner.fallbackValueBytes(), 0U );
    EXPECT_GT( legacyValueBytes, owner.fallbackValueBytes() );
  }
  else
  {
    EXPECT_EQ( owner.fallbackValueBytes(), legacyValueBytes );
  }
  expectNativeAliasesBackendStorage( backend, owner );

  Vector exactSolution;
  Vector rhs;
  Vector computedSolution;
  exactSolution.create( localRows, MPI_COMM_GEOS );
  exactSolution.set( 1.0 );
  rhs.create( localRows, MPI_COMM_GEOS );
  computedSolution.create( localRows, MPI_COMM_GEOS );
  computedSolution.zero();
  rhs.zero();
  backend.apply( exactSolution, rhs );
  arrayView1d< real64 const > rhsValues = rhs.values();
  rhsValues.move( hostMemorySpace, false );
  for( localIndex row = 0; row < localRows; ++row )
  {
    real64 const expected = row == 0 ? 64.0 : 48.0;
    EXPECT_NEAR( rhsValues[row], expected, 1e-12 );
  }

  LinearSolverParameters parameters;
  parameters.solverType = LinearSolverParameters::SolverType::gmres;
  parameters.krylov.relTolerance = 1e-12;
  parameters.krylov.maxIterations = 20;
  PreconditionerIdentity< INTERFACE > preconditioner;
  preconditioner.setup( backend );
  std::unique_ptr< KrylovSolver< Vector > > solver = KrylovSolver< Vector >::create( parameters, backend, preconditioner );
  solver->solve( rhs, computedSolution );
  EXPECT_TRUE( solver->result().success() );
  Vector difference( computedSolution );
  difference.axpy( -1.0, exactSolution );
  EXPECT_LT( difference.norm2() / exactSolution.norm2(), 1e-10 );
#ifdef GEOS_USE_HYPRE
  verifyExportDuringOpenNativeAssembly( backend, owner, rankOffset, globalRows );
#endif

  // Reopen the same graph and verify that zeroing and a second assembly reuse it.
  owner.move( parallelDeviceMemorySpace, false );
  legacyView.move( parallelDeviceMemorySpace, false );
  owner.zero();
  legacyView.zero();
  ownerView = owner.toView();
  ownerView.move( parallelDeviceMemorySpace, false );
  legacyView.move( parallelDeviceMemorySpace, false );
  assembleConcurrently( ownerView, rankOffset, 16, 2.0, 0.5 );
  assembleConcurrently( legacyView, rankOffset, 16, 2.0, 0.5 );
  ownerRhs = 0.0;
  legacyRhs = 0.0;
  applyDirichletRow( ownerView, rankOffset, rankOffset, 2.0, 0.5, ownerRhs );
  applyDirichletRow( legacyView, rankOffset, rankOffset, 2.0, 0.5, legacyRhs );
  owner.finishAssembly();
  exported = owner.exportCRS();
  exportedView = exported.toView();
  exportedView.move( parallelDeviceMemorySpace, false );
  expectSameRows( exportedView, legacyView );
  EXPECT_DOUBLE_EQ( ownerRhs, legacyRhs );

  // Reassimilate a different graph, then check the new off-process entries.
  ownerView = AssemblyMatrixView{};
  exportedView = AssemblyMatrixView{};
  owner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, true ) );
  CRSMatrix< real64, globalIndex > expandedLegacy;
  expandedLegacy.assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, true ) );
  AssemblyMatrixView expandedView = owner.toView();
  AssemblyMatrixView expandedLegacyView = expandedLegacy.toView();
  owner.move( parallelDeviceMemorySpace, false );
  expandedView.move( parallelDeviceMemorySpace, false );
  expandedLegacyView.move( parallelDeviceMemorySpace, false );
  owner.zero();
  expandedLegacyView.zero();
  assembleConcurrently( expandedView, rankOffset, 8, 1.0, 0.25 );
  assembleConcurrently( expandedLegacyView, rankOffset, 8, 1.0, 0.25 );
  owner.finishAssembly();
  exported = owner.exportCRS();
  exportedView = exported.toView();
  exportedView.move( parallelDeviceMemorySpace, false );
  expandedLegacyView.move( parallelDeviceMemorySpace, false );
  expectSameRows( exportedView, expandedLegacyView );
  expectNativeAliasesBackendStorage( backend, owner );

  rhs.zero();
  backend.apply( exactSolution, rhs );
  localIndex const expandedRowEntries = static_cast< localIndex >( std::min< globalIndex >( 3, globalRows ) );
  localIndex const offDiagonalCount = expandedRowEntries - 1;
  real64 const expectedExpandedRowSum = 8.0 + 2.0 * offDiagonalCount;
  rhsValues = rhs.values();
  rhsValues.move( hostMemorySpace, false );
  for( localIndex row = 0; row < localRows; ++row )
  {
    EXPECT_NEAR( rhsValues[row], expectedExpandedRowSum, 1e-12 );
  }
#ifdef GEOS_USE_HYPRE
  verifyNativePartitionEdgeGraphs< Matrix >();
#endif
}

}

TEST( AssemblyMatrix, NativeAndFallbackAssemblyLifecycle )
{
#ifdef GEOS_USE_TRILINOS
  runAssemblyLifecycleTest< TrilinosInterface >();
#endif
#ifdef GEOS_USE_HYPRE
  runAssemblyLifecycleTest< HypreInterface >();
#endif
#ifdef GEOS_USE_PETSC
  runAssemblyLifecycleTest< PetscInterface >();
#endif
}

namespace
{

/// Hand-built split CSR storage, laid out like the native HYPRE factory: the diagonal
/// first when present, remaining DIAG columns ascending, OFFD indices into a sorted map.
struct SplitFixture
{
  static constexpr localIndex numRows = 6;
  static constexpr globalIndex firstColumn = 10;
  static constexpr globalIndex numGlobalColumns = 40;

  stdVector< std::int32_t > diagOffsets{ 0 };
  stdVector< std::int32_t > diagColumns;
  stdVector< std::int32_t > offdOffsets{ 0 };
  stdVector< std::int32_t > offdColumns;
  stdVector< globalIndex > offdMap{ 2, 5, 7, 30, 33, 38 };
  stdVector< stdVector< globalIndex > > rowPatterns;

  SplitFixture()
  {
    // Local DIAG columns per row. Row 3 has no diagonal entry, row 5 only has the diagonal.
    stdVector< stdVector< std::int32_t > > const diag = {
      { 0, 1, 2, 3 }, { 0, 1, 2, 4 }, { 1, 2, 3, 4, 5 }, { 0, 1, 2, 4, 5 }, { 1, 3, 4 }, { 5 } };
    // OFFD map indices per row, ascending.
    stdVector< stdVector< std::int32_t > > const offd = {
      { 0, 3 }, { 1, 2, 4 }, { }, { 0, 1, 2, 3, 4, 5 }, { 5 }, { 0, 5 } };
    for( localIndex row = 0; row < numRows; ++row )
    {
      stdVector< globalIndex > pattern;
      bool const hasDiagonal = std::find( diag[row].begin(), diag[row].end(), row ) != diag[row].end();
      if( hasDiagonal )
      {
        diagColumns.push_back( static_cast< std::int32_t >( row ) );
        pattern.push_back( firstColumn + row );
      }
      for( std::int32_t const c: diag[row] )
      {
        if( !( hasDiagonal && c == row ) )
        {
          diagColumns.push_back( c );
          pattern.push_back( firstColumn + c );
        }
      }
      for( std::int32_t const c: offd[row] )
      {
        offdColumns.push_back( c );
        pattern.push_back( offdMap[c] );
      }
      diagOffsets.push_back( static_cast< std::int32_t >( diagColumns.size() ) );
      offdOffsets.push_back( static_cast< std::int32_t >( offdColumns.size() ) );
      rowPatterns.push_back( pattern );
    }
  }

  AssemblyMatrixView view( stdVector< real64 > & diagValues,
                           stdVector< real64 > & offdValues,
                           bool const sortedRows ) const
  {
    diagValues.assign( diagColumns.size(), 0.0 );
    offdValues.assign( offdColumns.size(), 0.0 );
    return AssemblyMatrixView::fromSplitCSR( numRows, numGlobalColumns, numRows, firstColumn,
                                             diagOffsets.data(), diagColumns.data(), diagValues.data(),
                                             offdOffsets.data(), offdColumns.data(), offdValues.data(),
                                             offdMap.data(), static_cast< localIndex >( offdMap.size() ),
                                             sortedRows );
  }
};

} // namespace

// The sorted lookup keeps position hints between the columns of one call. Compare it with
// the scanning lookup of the same arrays for orders that exercise every hint path.
TEST( AssemblyMatrix, SplitLookupHintsMatchScan )
{
  SplitFixture const fixture;
  stdVector< real64 > sortedDiag, sortedOffd, scanDiag, scanOffd;
  AssemblyMatrixView const sortedView = fixture.view( sortedDiag, sortedOffd, true );
  AssemblyMatrixView const scanView = fixture.view( scanDiag, scanOffd, false );

  auto const apply = [&]( localIndex const row, stdVector< globalIndex > const & columns, real64 const scale )
  {
    stdVector< real64 > values( columns.size() );
    for( size_t i = 0; i < values.size(); ++i )
    {
      values[i] = scale * static_cast< real64 >( i + 1 );
    }
    sortedView.addToRowBinarySearchUnsorted< geos::serialAtomic >( row, columns.data(), values.data(),
                                                                   static_cast< localIndex >( columns.size() ) );
    scanView.addToRowBinarySearchUnsorted< geos::serialAtomic >( row, columns.data(), values.data(),
                                                                 static_cast< localIndex >( columns.size() ) );
  };

  std::mt19937 generator( 12345 );
  for( localIndex row = 0; row < SplitFixture::numRows; ++row )
  {
    stdVector< globalIndex > const & pattern = fixture.rowPatterns[row];

    // Ascending, descending, and the stored (diagonal-first) order.
    stdVector< globalIndex > ascending = pattern;
    std::sort( ascending.begin(), ascending.end() );
    stdVector< globalIndex > descending( ascending.rbegin(), ascending.rend() );
    apply( row, ascending, 1.0 );
    apply( row, descending, 2.0 );
    apply( row, pattern, 3.0 );

    // A column repeated back to back and again after other columns, and a single column.
    stdVector< globalIndex > repeated;
    for( globalIndex const c: pattern )
    {
      repeated.push_back( c );
      repeated.push_back( c );
    }
    repeated.insert( repeated.end(), pattern.begin(), pattern.end() );
    apply( row, repeated, 0.5 );
    apply( row, { pattern.back() }, 4.0 );
    apply( row, { pattern.front() }, 5.0 );

    // Random subsets in random order, with repeats.
    for( int trial = 0; trial < 100; ++trial )
    {
      std::uniform_int_distribution< size_t > length( 1, 2 * pattern.size() );
      std::uniform_int_distribution< size_t > pick( 0, pattern.size() - 1 );
      stdVector< globalIndex > columns( length( generator ) );
      for( globalIndex & c: columns )
      {
        c = pattern[pick( generator )];
      }
      apply( row, columns, 1.0 );
    }
  }

  ASSERT_EQ( sortedDiag.size(), scanDiag.size() );
  ASSERT_EQ( sortedOffd.size(), scanOffd.size() );
  for( size_t i = 0; i < sortedDiag.size(); ++i )
  {
    EXPECT_DOUBLE_EQ( sortedDiag[i], scanDiag[i] ) << "DIAG entry " << i;
  }
  for( size_t i = 0; i < sortedOffd.size(); ++i )
  {
    EXPECT_DOUBLE_EQ( sortedOffd[i], scanOffd[i] ) << "OFFD entry " << i;
  }
  // Every entry of the pattern was reached at least once.
  for( real64 const v: sortedDiag )
  {
    EXPECT_GT( v, 0.0 );
  }
  for( real64 const v: sortedOffd )
  {
    EXPECT_GT( v, 0.0 );
  }

  // Single-column access agrees too.
  for( localIndex row = 0; row < SplitFixture::numRows; ++row )
  {
    for( globalIndex const c: fixture.rowPatterns[row] )
    {
      EXPECT_DOUBLE_EQ( sortedView.value( row, c ), scanView.value( row, c ) );
    }
  }
}

#ifdef GEOS_USE_HYPRE
TEST( AssemblyMatrix, ScalingDoesNotSurviveReassembly )
{
  if constexpr ( !HypreMatrix::supportsDirectAssembly )
  {
    // With the CRS fallback the owner keeps its own coefficients, so scaling the backend
    // does not change what the owner exports.
    GTEST_SKIP() << "This test needs native HYPRE assembly storage.";
  }
  if( !HypreMatrix::nativeAssemblyEnabled() )
  {
    GTEST_SKIP() << "Native HYPRE assembly is switched off (GEOS_HYPRE_DIRECT_ASSEMBLY=0).";
  }

  using Matrix = HypreInterface::ParallelMatrix;
  using Owner = AssemblyMatrixT< Matrix >;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  Matrix backend;
  Owner owner;
  owner.bind( backend, localRows, MPI_COMM_GEOS );
  owner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, true ) );

  owner.move( parallelDeviceMemorySpace, false );
  owner.zero();
  AssemblyMatrixView ownerView = owner.toView();
  ownerView.move( parallelDeviceMemorySpace, false );
  assembleConcurrently( ownerView, rankOffset, contributionsPerRow, 1.0, -0.25 );
  owner.finishAssembly();
  CRSMatrix< real64, globalIndex > const reference = owner.exportCRS();

  // Scaling changes the values in the native storage. An export after it returns the scaled values.
  real64 const factor = -2.0;
  backend.scale( factor );
  CRSMatrix< real64, globalIndex > const scaled = owner.exportCRS();
  ASSERT_EQ( scaled.numRows(), reference.numRows() );
  for( localIndex row = 0; row < reference.numRows(); ++row )
  {
    ASSERT_EQ( scaled.numNonZeros( row ), reference.numNonZeros( row ) );
    for( localIndex k = 0; k < reference.numNonZeros( row ); ++k )
    {
      EXPECT_DOUBLE_EQ( scaled.getEntries( row )[k], factor * reference.getEntries( row )[k] );
    }
  }

  // A new assembly must not keep the scaling.
  owner.move( parallelDeviceMemorySpace, false );
  owner.zero();
  ownerView = owner.toView();
  ownerView.move( parallelDeviceMemorySpace, false );
  assembleConcurrently( ownerView, rankOffset, contributionsPerRow, 1.0, -0.25 );
  owner.finishAssembly();
  CRSMatrix< real64, globalIndex > const again = owner.exportCRS();
  ASSERT_EQ( again.numRows(), reference.numRows() );
  for( localIndex row = 0; row < reference.numRows(); ++row )
  {
    ASSERT_EQ( again.numNonZeros( row ), reference.numNonZeros( row ) );
    for( localIndex k = 0; k < reference.numNonZeros( row ); ++k )
    {
      EXPECT_DOUBLE_EQ( again.getEntries( row )[k], reference.getEntries( row )[k] );
    }
  }
}

TEST( AssemblyMatrix, RuntimeSwitchSelectsStorage )
{
  if constexpr ( !HypreMatrix::supportsDirectAssembly )
  {
    GTEST_SKIP() << "The configured HYPRE does not support direct ParCSR assembly.";
  }

  using Matrix = HypreInterface::ParallelMatrix;
  using Owner = AssemblyMatrixT< Matrix >;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  char const * const previous = std::getenv( "GEOS_HYPRE_DIRECT_ASSEMBLY" );
  std::string const saved = previous != nullptr ? previous : "";

  // Assemble the same matrix with the given switch and report what storage was used.
  auto const run = [&]( char const * const value, bool const deviceSafe, bool & native )
  {
    if( value != nullptr )
    {
      setenv( "GEOS_HYPRE_DIRECT_ASSEMBLY", value, 1 );
    }
    else
    {
      unsetenv( "GEOS_HYPRE_DIRECT_ASSEMBLY" );
    }
    Matrix backend;
    Owner owner;
    owner.bind( backend, localRows, MPI_COMM_GEOS );
    owner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, true ), deviceSafe );
    native = owner.usesNativeStorage();
    owner.move( parallelDeviceMemorySpace, false );
    owner.zero();
    AssemblyMatrixView view = owner.toView();
    view.move( parallelDeviceMemorySpace, false );
    assembleConcurrently( view, rankOffset, contributionsPerRow, 1.0, -0.25 );
    owner.finishAssembly();
    return owner.exportCRS();
  };

  bool nativeOff = true, nativeUnsafe = false, nativeDefault = false;
  CRSMatrix< real64, globalIndex > const off = run( "0", true, nativeOff );
  CRSMatrix< real64, globalIndex > const unsafe = run( nullptr, false, nativeUnsafe );
  CRSMatrix< real64, globalIndex > const unset = run( nullptr, true, nativeDefault );

  if( !saved.empty() )
  {
    setenv( "GEOS_HYPRE_DIRECT_ASSEMBLY", saved.c_str(), 1 );
  }

  constexpr bool deviceBuild = GEOS_USE_HYPRE_DEVICE != GEOS_USE_HYPRE_CPU;
  // GEOS_HYPRE_DIRECT_ASSEMBLY=0 forces the fallback, otherwise native storage is the default.
  EXPECT_FALSE( nativeOff );
  EXPECT_TRUE( nativeDefault );
  // Writers on the host can only use native storage when it is in host memory.
  EXPECT_EQ( nativeUnsafe, !deviceBuild );

  for( CRSMatrix< real64, globalIndex > const * other : { &unsafe, &unset } )
  {
    ASSERT_EQ( other->numRows(), off.numRows() );
    for( localIndex row = 0; row < off.numRows(); ++row )
    {
      ASSERT_EQ( other->numNonZeros( row ), off.numNonZeros( row ) );
      for( localIndex k = 0; k < off.numNonZeros( row ); ++k )
      {
        EXPECT_EQ( other->getColumns( row )[k], off.getColumns( row )[k] );
        EXPECT_DOUBLE_EQ( other->getEntries( row )[k], off.getEntries( row )[k] );
      }
    }
  }
}

namespace
{

/// Sets an environment variable for the lifetime of the object.
struct ScopedEnvironment
{
  ScopedEnvironment( char const * const name, char const * const value ):
    m_name( name )
  {
    char const * const previous = std::getenv( name );
    m_hadPrevious = previous != nullptr;
    if( m_hadPrevious )
    {
      m_previous = previous;
    }
    setenv( name, value, 1 );
  }

  ~ScopedEnvironment()
  {
    if( m_hadPrevious )
    {
      setenv( m_name, m_previous.c_str(), 1 );
    }
    else
    {
      unsetenv( m_name );
    }
  }

  char const * m_name;
  std::string m_previous;
  bool m_hadPrevious = false;
};

void expectSameMatrices( CRSMatrix< real64, globalIndex > const & actual,
                         CRSMatrix< real64, globalIndex > const & expected )
{
  ASSERT_EQ( actual.numRows(), expected.numRows() );
  for( localIndex row = 0; row < expected.numRows(); ++row )
  {
    ASSERT_EQ( actual.numNonZeros( row ), expected.numNonZeros( row ) );
    for( localIndex k = 0; k < expected.numNonZeros( row ); ++k )
    {
      EXPECT_EQ( actual.getColumns( row )[k], expected.getColumns( row )[k] );
      EXPECT_DOUBLE_EQ( actual.getEntries( row )[k], expected.getEntries( row )[k] );
    }
  }
}

}

TEST( AssemblyMatrix, RefreshValuesInPlaceMatchesRebuild )
{
  using Matrix = HypreInterface::ParallelMatrix;
  using Owner = AssemblyMatrixT< Matrix >;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  // The CRS fallback is the only path that can refresh: native storage is already in place.
  ScopedEnvironment const fallbackOnly( "GEOS_HYPRE_DIRECT_ASSEMBLY", "0" );

  for( bool const expanded : { false, true } )
  {
    Matrix refreshed;
    Matrix rebuilt;
    Owner refreshedOwner;
    Owner rebuiltOwner;
    refreshedOwner.bind( refreshed, localRows, MPI_COMM_GEOS );
    rebuiltOwner.bind( rebuilt, localRows, MPI_COMM_GEOS );
    refreshedOwner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, expanded ) );
    rebuiltOwner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, expanded ) );
    ASSERT_FALSE( refreshedOwner.usesNativeStorage() );

    auto const assemble = [&]( Owner & owner, real64 const diagonal, real64 const offDiagonal )
    {
      owner.move( parallelDeviceMemorySpace, false );
      owner.zero();
      AssemblyMatrixView view = owner.toView();
      view.move( parallelDeviceMemorySpace, false );
      assembleConcurrently( view, rankOffset, contributionsPerRow, diagonal, offDiagonal );
      owner.finishAssembly();
    };

    void const * firstObject = nullptr;
    for( int iteration = 0; iteration < 4; ++iteration )
    {
      real64 const diagonal = 1.0 + 3.0 * iteration;
      real64 const offDiagonal = -0.25 * ( iteration + 1 );

      assemble( refreshedOwner, diagonal, offDiagonal );
      // A new pattern identity every time, so that this matrix is created from scratch.
      rebuiltOwner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, expanded ) );
      assemble( rebuiltOwner, diagonal, offDiagonal );

      // The first finish builds the matrix, the others update it where it is.
      EXPECT_EQ( refreshedOwner.backendKeptInPlace(), iteration > 0 );
      EXPECT_FALSE( rebuiltOwner.backendKeptInPlace() );
      if( iteration == 0 )
      {
        firstObject = refreshed.unwrapped();
      }
      else
      {
        EXPECT_EQ( refreshed.unwrapped(), firstObject );
      }

      expectSameMatrices( refreshed.extract(), rebuilt.extract() );
    }

    // A new pattern must not be refreshed into the old matrix.
    refreshedOwner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, !expanded ) );
    assemble( refreshedOwner, 2.0, -1.0 );
    EXPECT_FALSE( refreshedOwner.backendKeptInPlace() );
    rebuiltOwner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, !expanded ) );
    assemble( rebuiltOwner, 2.0, -1.0 );
    expectSameMatrices( refreshed.extract(), rebuilt.extract() );
  }
}

TEST( AssemblyMatrix, RefreshValuesRefusesAnotherPattern )
{
  using Matrix = HypreInterface::ParallelMatrix;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  auto const makeCrs = [&]( bool const full )
  {
    // The full pattern couples neighbouring rows; the other one only has the diagonal.
    SparsityPattern< globalIndex > pattern = makeSmallPattern( globalRows, rankOffset, true );
    if( !full )
    {
      pattern = SparsityPattern< globalIndex >( localRows, globalRows, 1 );
      for( localIndex row = 0; row < localRows; ++row )
      {
        globalIndex const column = rankOffset + row;
        pattern.insertNonZeros( row, &column, &column + 1 );
      }
      pattern.compress();
    }
    CRSMatrix< real64, globalIndex > crs;
    crs.template assimilate< geos::parallelDevicePolicy<> >( std::move( pattern ) );
    AssemblyMatrixView const view = crs.toViewConstSizes();
    view.move( parallelDeviceMemorySpace, false );
    assembleConcurrently( view, rankOffset, contributionsPerRow, 1.0, -0.5 );
    return crs;
  };

  CRSMatrix< real64, globalIndex > const original = makeCrs( true );
  CRSMatrix< real64, globalIndex > const other = makeCrs( false );

  Matrix matrix;
  matrix.create( original.toViewConst(), localRows, MPI_COMM_GEOS );

  // Not declared refreshable yet, or declared under another identity.
  EXPECT_FALSE( matrix.refreshValues( original.toViewConst(), 5 ) );
  matrix.setRefreshPattern( 5 );
  EXPECT_FALSE( matrix.refreshValues( original.toViewConst(), 6 ) );
  EXPECT_FALSE( matrix.refreshValues( original.toViewConst(), 0 ) );

  // The same pattern works, and survives a repeat.
  EXPECT_TRUE( matrix.refreshValues( original.toViewConst(), 5 ) );
  EXPECT_TRUE( matrix.refreshValues( original.toViewConst(), 5 ) );
  // The values of `original` were written on the device, the comparison reads them on the host.
  parallelDeviceSync();
  original.move( hostMemorySpace );
  expectSameMatrices( matrix.extract(), original );

  // A different pattern under the same identity is caught by the layout check
  // of the first refresh after create(), and disables further refreshes.
  Matrix victim;
  victim.create( original.toViewConst(), localRows, MPI_COMM_GEOS );
  victim.setRefreshPattern( 9 );
  EXPECT_FALSE( victim.refreshValues( other.toViewConst(), 9 ) );
  EXPECT_FALSE( victim.refreshValues( original.toViewConst(), 9 ) );
}

TEST( AssemblyMatrix, RankWithoutRows )
{
  using Matrix = HypreInterface::ParallelMatrix;
  using Vector = HypreInterface::ParallelVector;
  using Owner = AssemblyMatrixT< Matrix >;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  if( MpiWrapper::commSize( MPI_COMM_GEOS ) < 2 )
  {
    GTEST_SKIP() << "This test needs at least two ranks.";
  }

  // Rank 0 owns all rows. Every other rank owns no row and no column.
  localIndex const myRows = rank == 0 ? 4 : 0;
  globalIndex const globalRows = 4;
  SparsityPattern< globalIndex > pattern( myRows, globalRows, 3 );
  for( localIndex row = 0; row < myRows; ++row )
  {
    globalIndex columns[3] = { row - 1, row, row + 1 };
    localIndex const first = row == 0 ? 1 : 0;
    localIndex const last = row == globalRows - 1 ? 2 : 3;
    pattern.insertNonZeros( row, columns + first, columns + last );
  }

  Matrix backend;
  Owner owner;
  owner.bind( backend, myRows, MPI_COMM_GEOS );
  owner.template assimilate< geos::parallelDevicePolicy<> >( std::move( pattern ) );
  owner.move( parallelDeviceMemorySpace, false );
  owner.zero();
  AssemblyMatrixView ownerView = owner.toView();
  ownerView.move( parallelDeviceMemorySpace, false );
  assembleConcurrently( ownerView, 0, 1, 2.0, -1.0 );
  owner.finishAssembly();
  EXPECT_EQ( backend.numLocalRows(), myRows );
  EXPECT_EQ( backend.numGlobalRows(), globalRows );

  Vector x;
  Vector y;
  x.create( myRows, MPI_COMM_GEOS );
  y.create( myRows, MPI_COMM_GEOS );
  x.set( 1.0 );
  y.zero();
  backend.apply( x, y );
  arrayView1d< real64 const > yValues = y.values();
  yValues.move( hostMemorySpace, false );
  real64 const expected[4] = { 1.0, 0.0, 0.0, 1.0 };
  for( localIndex row = 0; row < myRows; ++row )
  {
    EXPECT_NEAR( yValues[row], expected[row], 1e-14 );
  }
}
#endif

TEST( AssemblyMatrix, NativeProductEquivalence )
{
#ifdef GEOS_USE_HYPRE
  if constexpr ( !HypreMatrix::supportsDirectAssembly )
  {
    GTEST_SKIP() << "The configured HYPRE index types do not support direct ParCSR assembly.";
  }
  if( !HypreMatrix::nativeAssemblyEnabled() )
  {
    GTEST_SKIP() << "Native HYPRE assembly is switched off (GEOS_HYPRE_DIRECT_ASSEMBLY=0).";
  }

  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  if( ranks != 2 )
  {
    GTEST_SKIP() << "This test requires two ranks to exercise native DIAG/OFFD storage.";
  }

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  localIndex const productLocalRows = rank == 0 ? 1 : 3;
  globalIndex constexpr systemSize = 4;
  globalIndex constexpr coarseSize = 6;
  globalIndex const firstRow = rank == 0 ? 0 : 1;
  localIndex const localSystemColumns = productLocalRows;
  localIndex const localCoarseColumns = rank == 0 ? 2 : 4;
  globalIndex const firstCoarseColumn = rank == 0 ? 0 : 2;

  // Assemble a dense square system directly into HYPRE's native split CSR.
  HypreMatrix nativeSystem;
  AssemblyMatrixT< HypreMatrix > nativeSystemOwner;
  nativeSystemOwner.bind( nativeSystem, localSystemColumns, MPI_COMM_GEOS );
  nativeSystemOwner.assimilate< geos::parallelDevicePolicy<> >( makeDensePattern( productLocalRows, systemSize ) );
  ASSERT_TRUE( nativeSystemOwner.usesNativeStorage() );
  nativeSystemOwner.move( parallelDeviceMemorySpace, false );
  fillDeterministicValues( nativeSystemOwner.toView(), firstRow, 1.0, 0.25, 0.0625 );
  nativeSystemOwner.finishAssembly();

  // Independently create the reference matrix from a conventional CRS copy.
  CRSMatrix< real64, globalIndex > legacySystemCrs;
  legacySystemCrs.assimilate< geos::parallelDevicePolicy<> >( makeDensePattern( productLocalRows, systemSize ) );
  AssemblyMatrixView legacySystemView = legacySystemCrs.toView();
  legacySystemView.move( parallelDeviceMemorySpace, false );
  fillDeterministicValues( legacySystemView, firstRow, 1.0, 0.25, 0.0625 );
  HypreMatrix legacySystem;
  legacySystem.create( legacySystemCrs.toViewConst(), localSystemColumns, MPI_COMM_GEOS );
  expectSameBackendMatrix( nativeSystem, legacySystem );

  // Use a rectangular 4x6 prolongation. On rank one the row partition starts
  // at 1 while the column partition starts at 2, with four local DIAG entries
  // and two OFFD entries in every row.
  EXPECT_EQ( nativeSystem.numGlobalRows(), systemSize );
  EXPECT_EQ( nativeSystem.numGlobalCols(), systemSize );
  EXPECT_EQ( nativeSystem.ilower(), firstRow );
  EXPECT_EQ( nativeSystem.jlower(), firstRow );
  if( rank == 1 )
  {
    EXPECT_NE( firstRow, firstCoarseColumn );
  }

  HypreMatrix nativeProlongation;
  AssemblyMatrixT< HypreMatrix > nativeProlongationOwner;
  nativeProlongationOwner.bind( nativeProlongation, localCoarseColumns, MPI_COMM_GEOS );
  nativeProlongationOwner.assimilate< geos::parallelDevicePolicy<> >( makeDensePattern( productLocalRows, coarseSize ) );
  ASSERT_TRUE( nativeProlongationOwner.usesNativeStorage() );
  nativeProlongationOwner.move( parallelDeviceMemorySpace, false );
  fillDeterministicValues( nativeProlongationOwner.toView(), firstRow, 0.5, 0.125, 0.25 );
  nativeProlongationOwner.finishAssembly();

  CRSMatrix< real64, globalIndex > legacyProlongationCrs;
  legacyProlongationCrs.assimilate< geos::parallelDevicePolicy<> >( makeDensePattern( productLocalRows, coarseSize ) );
  AssemblyMatrixView legacyProlongationView = legacyProlongationCrs.toView();
  legacyProlongationView.move( parallelDeviceMemorySpace, false );
  fillDeterministicValues( legacyProlongationView, firstRow, 0.5, 0.125, 0.25 );
  HypreMatrix legacyProlongation;
  legacyProlongation.create( legacyProlongationCrs.toViewConst(), localCoarseColumns, MPI_COMM_GEOS );
  EXPECT_EQ( nativeProlongation.numGlobalRows(), systemSize );
  EXPECT_EQ( nativeProlongation.numGlobalCols(), coarseSize );
  EXPECT_EQ( nativeProlongation.numLocalRows(), productLocalRows );
  EXPECT_EQ( nativeProlongation.numLocalCols(), localCoarseColumns );
  EXPECT_EQ( nativeProlongation.ilower(), firstRow );
  EXPECT_EQ( nativeProlongation.jlower(), firstCoarseColumn );
  expectSameBackendMatrix( nativeProlongation, legacyProlongation );

  HypreMatrix nativeAP;
  HypreMatrix legacyAP;
  nativeSystem.multiply( nativeProlongation, nativeAP );
  legacySystem.multiply( legacyProlongation, legacyAP );
  expectSameBackendMatrix( nativeAP, legacyAP );

  HypreMatrix nativePtAP;
  HypreMatrix legacyPtAP;
  nativeSystem.multiplyPtAP( nativeProlongation, nativePtAP );
  legacySystem.multiplyPtAP( legacyProlongation, legacyPtAP );
  expectSameBackendMatrix( nativePtAP, legacyPtAP );
#else
  GTEST_SKIP() << "This test requires HYPRE native assembly support.";
#endif
}

TEST( AssemblyMatrixView, ExportEmptyShapes )
{
  CRSMatrix< real64, globalIndex > zeroRows( 0, 5 );
  AssemblyMatrixView zeroRowsView( zeroRows );
  CRSMatrix< real64, globalIndex > zeroRowsExport = zeroRowsView.exportCRS();
  EXPECT_EQ( zeroRowsExport.numRows(), 0 );
  EXPECT_EQ( zeroRowsExport.numColumns(), 5 );
  EXPECT_EQ( zeroRowsExport.numNonZeros(), 0 );

  CRSMatrix< real64, globalIndex > zeroColumns( 3, 0 );
  AssemblyMatrixView zeroColumnsView( zeroColumns );
  CRSMatrix< real64, globalIndex > zeroColumnsExport = zeroColumnsView.exportCRS();
  EXPECT_EQ( zeroColumnsExport.numRows(), 3 );
  EXPECT_EQ( zeroColumnsExport.numColumns(), 0 );
  EXPECT_EQ( zeroColumnsExport.numNonZeros(), 0 );

  AssemblyMatrixView defaultView;
  CRSMatrix< real64, globalIndex > defaultExport = defaultView.exportCRS();
  EXPECT_EQ( defaultExport.numRows(), 0 );
  EXPECT_EQ( defaultExport.numColumns(), 0 );
  EXPECT_EQ( defaultExport.numNonZeros(), 0 );
}

TEST( AssemblyMatrix, CopyingBackendFallbackOwnerIsolation )
{
  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  CopyingBackend backend;
  AssemblyMatrixT< CopyingBackend > owner;
  owner.bind( backend, localRows, MPI_COMM_GEOS );
  owner.assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, false ) );
  ASSERT_FALSE( owner.usesNativeStorage() );
  ASSERT_GT( owner.fallbackValueBytes(), 0U );

  owner.move( parallelDeviceMemorySpace, false );
  owner.zero();
  AssemblyMatrixView ownerView = owner.toView();
  ownerView.move( parallelDeviceMemorySpace, false );
  assembleConcurrently( ownerView, rankOffset, 8, 3.0, -0.5 );
  owner.finishAssembly();

  CRSMatrix< real64, globalIndex > firstOwnerSnapshot = owner.exportCRS();
  CRSMatrix< real64, globalIndex > firstBackendSnapshot = backend.matrix.extract();
  AssemblyMatrixView firstOwnerView = firstOwnerSnapshot.toView();
  AssemblyMatrixView firstBackendView = firstBackendSnapshot.toView();
  firstOwnerView.move( parallelDeviceMemorySpace, false );
  firstBackendView.move( parallelDeviceMemorySpace, false );
  expectSameRows( firstBackendView, firstOwnerView );
  EXPECT_DOUBLE_EQ( getEntry( firstOwnerView, 0, rankOffset ), 24.0 );

  // Edits to the fallback owner stay isolated from the copied backend until finishAssembly.
  owner.zero();
  ownerView = owner.toView();
  ownerView.move( parallelDeviceMemorySpace, false );
  assembleConcurrently( ownerView, rankOffset, 4, 2.0, 0.25 );

  CRSMatrix< real64, globalIndex > pendingBackendSnapshot = backend.matrix.extract();
  AssemblyMatrixView pendingBackendView = pendingBackendSnapshot.toView();
  pendingBackendView.move( parallelDeviceMemorySpace, false );
  expectSameRows( pendingBackendView, firstBackendView );
  EXPECT_DOUBLE_EQ( getEntry( pendingBackendView, 0, rankOffset ), 24.0 );

  owner.finishAssembly();
  CRSMatrix< real64, globalIndex > secondOwnerSnapshot = owner.exportCRS();
  CRSMatrix< real64, globalIndex > secondBackendSnapshot = backend.matrix.extract();
  AssemblyMatrixView secondOwnerView = secondOwnerSnapshot.toView();
  AssemblyMatrixView secondBackendView = secondBackendSnapshot.toView();
  secondOwnerView.move( parallelDeviceMemorySpace, false );
  secondBackendView.move( parallelDeviceMemorySpace, false );
  expectSameRows( secondBackendView, secondOwnerView );
  EXPECT_DOUBLE_EQ( getEntry( secondBackendView, 0, rankOffset ), 8.0 );
}


namespace
{

/// A device pattern with the same rows as a host pattern.
DeviceSparsityPattern makeDevicePattern( SparsityPattern< globalIndex > const & pattern )
{
  DeviceSparsityPattern device;
  device.numColumns = pattern.numColumns();
  device.offsets.resize( pattern.numRows() + 1 );
  device.columns.resize( pattern.numNonZeros() );
  localIndex position = 0;
  for( localIndex row = 0; row < pattern.numRows(); ++row )
  {
    device.offsets[row] = position;
    arraySlice1d< globalIndex const > const columns = pattern.getColumns( row );
    for( localIndex j = 0; j < columns.size(); ++j )
    {
      device.columns[position++] = columns[j];
    }
  }
  device.offsets[pattern.numRows()] = position;
  device.offsets.move( parallelDeviceMemorySpace, false );
  device.columns.move( parallelDeviceMemorySpace, false );
  return device;
}

}

#ifdef GEOS_USE_HYPRE
TEST( AssemblyMatrix, DevicePatternGivesTheHostPatternMatrix )
{
  if constexpr ( !HypreMatrix::supportsDirectAssembly )
  {
    GTEST_SKIP() << "This test needs native HYPRE assembly storage.";
  }
  if( !HypreMatrix::nativeAssemblyEnabled() )
  {
    GTEST_SKIP() << "Native HYPRE assembly is switched off (GEOS_HYPRE_DIRECT_ASSEMBLY=0).";
  }

  using Matrix = HypreInterface::ParallelMatrix;
  using Owner = AssemblyMatrixT< Matrix >;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  for( bool const expanded : { false, true } )
  {
    // The same pattern goes in through the host and through the device overload.
    Matrix hostBackend;
    Owner hostOwner;
    hostOwner.bind( hostBackend, localRows, MPI_COMM_GEOS );
    hostOwner.template assimilate< geos::parallelDevicePolicy<> >( makeSmallPattern( globalRows, rankOffset, expanded ) );

    Matrix deviceBackend;
    Owner deviceOwner;
    deviceOwner.bind( deviceBackend, localRows, MPI_COMM_GEOS );
    DeviceSparsityPattern devicePattern = makeDevicePattern( makeSmallPattern( globalRows, rankOffset, expanded ) );
    ASSERT_TRUE( deviceOwner.assimilate( std::move( devicePattern ) ) );
    EXPECT_TRUE( deviceOwner.usesNativeStorage() );
    EXPECT_EQ( devicePattern.offsets.size(), 0 );

    for( Owner * owner : { &hostOwner, &deviceOwner } )
    {
      owner->move( parallelDeviceMemorySpace, false );
      owner->zero();
      AssemblyMatrixView view = owner->toView();
      view.move( parallelDeviceMemorySpace, false );
      assembleConcurrently( view, rankOffset, contributionsPerRow, 1.0, -0.25 );
      owner->finishAssembly();
    }

    CRSMatrix< real64, globalIndex > const fromHost = hostOwner.exportCRS();
    CRSMatrix< real64, globalIndex > const fromDevice = deviceOwner.exportCRS();
    ASSERT_EQ( fromDevice.numRows(), fromHost.numRows() );
    for( localIndex row = 0; row < fromHost.numRows(); ++row )
    {
      ASSERT_EQ( fromDevice.numNonZeros( row ), fromHost.numNonZeros( row ) ) << "row " << row;
      for( localIndex k = 0; k < fromHost.numNonZeros( row ); ++k )
      {
        EXPECT_EQ( fromDevice.getColumns( row )[k], fromHost.getColumns( row )[k] );
        EXPECT_DOUBLE_EQ( fromDevice.getEntries( row )[k], fromHost.getEntries( row )[k] );
      }
    }
  }
}

TEST( AssemblyMatrix, DevicePatternIsRefusedWithoutNativeStorage )
{
  if constexpr ( !HypreMatrix::supportsDirectAssembly )
  {
    GTEST_SKIP() << "The configured HYPRE does not support direct ParCSR assembly.";
  }

  using Matrix = HypreInterface::ParallelMatrix;
  using Owner = AssemblyMatrixT< Matrix >;

  int const rank = MpiWrapper::commRank( MPI_COMM_GEOS );
  int const ranks = MpiWrapper::commSize( MPI_COMM_GEOS );
  globalIndex const globalRows = localRows * ranks;
  globalIndex const rankOffset = localRows * rank;

  char const * const previous = std::getenv( "GEOS_HYPRE_DIRECT_ASSEMBLY" );
  std::string const saved = previous != nullptr ? previous : "";
  setenv( "GEOS_HYPRE_DIRECT_ASSEMBLY", "0", 1 );

  Matrix backend;
  Owner owner;
  owner.bind( backend, localRows, MPI_COMM_GEOS );
  DeviceSparsityPattern devicePattern = makeDevicePattern( makeSmallPattern( globalRows, rankOffset, true ) );
  localIndex const rows = devicePattern.numRows();
  bool const accepted = owner.assimilate( std::move( devicePattern ) );

  if( saved.empty() )
  {
    unsetenv( "GEOS_HYPRE_DIRECT_ASSEMBLY" );
  }
  else
  {
    setenv( "GEOS_HYPRE_DIRECT_ASSEMBLY", saved.c_str(), 1 );
  }

  // The owner refuses the pattern and leaves it to the caller, who then builds a host pattern.
  EXPECT_FALSE( accepted );
  EXPECT_EQ( devicePattern.numRows(), rows );
}
#endif

int main( int argc, char * * argv )
{
  MemoryReportOptions const memoryOptions = parseMemoryOptions( argc, argv );
  geos::testing::LinearAlgebraTestScope scope( argc, argv );
  if( memoryOptions.enabled )
  {
    GEOS_ERROR_IF( memoryOptions.mode != "legacy" && memoryOptions.mode != "owner",
                   "--assembly-memory-report must be legacy or owner." );
    GEOS_ERROR_IF( memoryOptions.rowsPerRank <= 0,
                   "--assembly-memory-rows must be positive." );
    GEOS_ERROR_IF( memoryOptions.entriesPerRow <= 0 || memoryOptions.entriesPerRow > 27,
                   "--assembly-memory-nnz-per-row must be in [1,27]." );

    std::cout << "# Process RSS includes GEOS/MPI runtime and temporary sparsity storage; it is not matrix-only.\n";
    if( memoryOptions.backend == "active" )
    {
      runMemoryReport< LAInterface >( memoryOptions );
    }
#ifdef GEOS_USE_HYPRE
    else if( memoryOptions.backend == "hypre" )
    {
      runMemoryReport< HypreInterface >( memoryOptions );
    }
#endif
    else
    {
      GEOS_ERROR( "--assembly-memory-backend must be active or hypre when HYPRE is enabled." );
    }
    return 0;
  }
  int const result = RUN_ALL_TESTS();
#if defined( GEOS_USE_CUDA )
  // RAJA's reductions return allocations to reusable pools. Release those
  // process-lifetime arenas after all test reducers have been destroyed so
  // leak checking can distinguish them from allocations owned by this test.
  parallelDeviceSync();
  RAJA::cuda::pinned_mempool_type::getInstance().free_chunks();
  RAJA::cuda::device_mempool_type::getInstance().free_chunks();
  RAJA::cuda::device_zeroed_mempool_type::getInstance().free_chunks();
#endif
  return result;
}
