/*
 * SPDX-License-Identifier: LGPL-2.1-only
 * Copyright (c) 2026 GEOS/GEOSX Contributors
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 */

#ifndef GEOS_LINEARALGEBRA_ASSEMBLYMATRIX_HPP_
#define GEOS_LINEARALGEBRA_ASSEMBLYMATRIX_HPP_

#include "common/AssemblyMatrixView.hpp"
#include "linearAlgebra/DeviceSparsityPattern.hpp"
#include "linearAlgebra/interfaces/InterfaceTypes.hpp"

#include <atomic>
#include <cstdint>
#include <type_traits>

namespace geos
{

namespace assemblyMatrixDetail
{
template< typename MATRIX >
struct HasNativeAssembly : std::false_type {};

#ifdef GEOS_USE_HYPRE
template<>
struct HasNativeAssembly< HypreMatrix > : std::integral_constant< bool, HypreMatrix::supportsDirectAssembly > {};
#endif
}

/**
 * @brief Owns fallback CRS storage or borrows a backend's assembly storage.
 * @tparam MATRIX Linear algebra backend.
 *
 * Bind before assimilating the final sparsity pattern. HYPRE owns all native
 * arrays; the fallback CRS is empty on that path. Views must not outlive a
 * backend reset or sparsity recreation. Exporting a CRS snapshot is explicit
 * and is reserved for diagnostics and the existing assembly callback API.
 */
template< typename MATRIX >
class AssemblyMatrixT
{
public:
  AssemblyMatrixT() = default;
  AssemblyMatrixT( AssemblyMatrixT const & ) = delete;
  AssemblyMatrixT & operator=( AssemblyMatrixT const & ) = delete;

  /**
   * @brief Bind to a backend matrix.
   * @param matrix the backend matrix
   * @param localColumns number of local columns
   * @param comm MPI communicator
   * @details Rebinding to the same backend keeps its assembled storage. Binding to a
   *          different backend drops native ownership state, so the new backend must
   *          be assimilated again before any view or assembly call.
   */
  void bind( MATRIX & matrix, localIndex const localColumns, MPI_Comm const & comm )
  {
    if( m_matrix != &matrix )
    {
      m_native = false;
    }
    m_matrix = &matrix;
    m_localColumns = localColumns;
    m_comm = comm;
  }

  /**
   * @brief Whether a matrix with the given writers is assembled into native backend storage.
   * @param deviceSafe whether every loop that writes the matrix uses a device policy
   * @return false if the backend has no native assembly, or if native assembly is switched off
   */
  static bool nativeStorageEnabled( bool const deviceSafe = true )
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      return MATRIX::nativeAssemblyEnabled( deviceSafe );
    }
    else
    {
      GEOS_UNUSED_VAR( deviceSafe );
      return false;
    }
  }

  /**
   * @brief Assimilate the final sparsity pattern into native or fallback storage.
   * @tparam POLICY execution policy of the fallback assimilation
   * @param pattern sparsity pattern, consumed
   * @param deviceSafe whether every loop that writes this matrix uses a device policy. A matrix
   *        with host-policy writers stays on the CRS fallback in builds with a device.
   * @details Native storage is chosen at run time, see nativeStorageEnabled().
   */
  template< typename POLICY >
  void assimilate( SparsityPattern< globalIndex > && pattern, bool const deviceSafe = true )
  {
    startNewPattern();
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_matrix != nullptr && nativeStorageEnabled( deviceSafe ) )
      {
        closeNativeAssembly();
        m_matrix->createFromSparsity( std::move( pattern ), m_localColumns, m_comm );
        m_native = true;
        m_fallback = CRSMatrix< real64, globalIndex >{};
        return;
      }
    }
    m_native = false;
    m_fallback.template assimilate< POLICY >( std::move( pattern ) );
  }

  /**
   * @brief Assimilate a sparsity pattern that was built on the device into native storage.
   * @param pattern sparsity pattern, consumed if the call returns true
   * @param deviceSafe whether every loop that writes this matrix uses a device policy
   * @return false, with the pattern untouched, if the matrix would not be assembled into
   *         native backend storage; the caller then builds a host pattern instead.
   */
  bool assimilate( DeviceSparsityPattern && pattern, bool const deviceSafe = true )
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_matrix != nullptr && nativeStorageEnabled( deviceSafe ) )
      {
        startNewPattern();
        closeNativeAssembly();
        m_matrix->createFromSparsity( std::move( pattern ), m_localColumns, m_comm );
        m_native = true;
        m_fallback = CRSMatrix< real64, globalIndex >{};
        return true;
      }
    }
    GEOS_UNUSED_VAR( pattern );
    GEOS_UNUSED_VAR( deviceSafe );
    return false;
  }

  /// @return a view of the matrix, over native storage or over the fallback CRS matrix
  AssemblyMatrixView toView() const
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_native )
      {
        return m_matrix->assemblyView();
      }
    }
    return m_fallback.toViewConstSizes();
  }

  /// @return a view with mutable values and a fixed pattern
  AssemblyMatrixView toViewConstSizes() const { return toView(); }
  /// @return a view with const values
  ConstAssemblyMatrixView toViewConst() const { return toView().toViewConst(); }
  /// @return the same view as toView()
  operator AssemblyMatrixView() const { return toView(); }

  /// @return the number of local rows
  localIndex numRows() const { return toView().numRows(); }
  /// @return the global number of columns
  globalIndex numColumns() const { return toView().numColumns(); }
  /**
   * @brief Number of entries of a row.
   * @param row local row index
   * @return the number of entries of the row
   */
  localIndex numNonZeros( localIndex const row ) const { return toView().numNonZeros( row ); }
  /// @return the total number of entries of the local rows
  localIndex numNonZeros() const
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_native )
      {
        return m_matrix->numLocalNonzeros();
      }
    }
    return m_fallback.numNonZeros();
  }
  /**
   * @brief Columns of a row.
   * @param row local row index
   * @return an adapter over the global columns of the row
   */
  auto getColumns( localIndex const row ) const { return toView().getColumns( row ); }
  /**
   * @brief Values of a row.
   * @param row local row index
   * @return an adapter over the values of the row
   */
  auto getEntries( localIndex const row ) const { return toView().getEntries( row ); }

  /** @brief Reopen native storage without clearing unchanged rows. */
  void beginAssembly()
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_native )
      {
        m_matrix->beginAssembly();
      }
    }
  }

  /// Set every stored value to zero. Native storage is reopened first.
  void zero()
  {
    beginAssembly();
    toView().zero();
  }

  /** @brief Complete native writes before early convergence or diagnostic reads. */
  void closeNativeAssembly()
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_native )
      {
        m_matrix->endAssembly();
      }
    }
  }

  /** @brief Set every stored entry to @p value, reopening native storage first like zero(). */
  template< typename POLICY >
  void setValues( real64 const value )
  {
    beginAssembly();
    toView().template setValues< POLICY >( value );
  }

  /**
   * @brief Move the matrix data to a memory space.
   * @param space target memory space
   * @param touch whether the data is marked as modified in that space
   */
  void move( LvArray::MemorySpace const space, bool const touch = true ) const
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_native )
      {
        toView().move( space, touch );
        return;
      }
    }
    m_fallback.move( space, touch );
  }

  /**
   * @brief Name the fallback matrix, for diagnostics.
   * @param name the name
   */
  void setName( string const & name ) { m_fallback.setName( name ); }
  /// @return true if the matrix is assembled into native backend storage
  bool usesNativeStorage() const { return m_native; }

  /**
   * @brief Whether the backend matrix object, and the storage under it, survived the last finishAssembly().
   * @details True for native storage, and for a fallback whose values were refreshed in place. Anything
   *          that keeps pointers to the backend matrix (a preconditioner setup) stays valid only then.
   */
  bool backendKeptInPlace() const { return m_native || m_refreshedInPlace; }
  /// @return the bytes of the fallback value array; zero for native storage
  size_t fallbackValueBytes() const
  {
    return m_native ? 0 : static_cast< size_t >( m_fallback.nonZeroCapacity() ) * sizeof( real64 );
  }

  /** @brief Close assembly without copying native values, or copy the fallback. */
  void finishAssembly()
  {
    GEOS_ERROR_IF( m_matrix == nullptr, "Assembly matrix has no bound backend" );
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_native )
      {
        m_matrix->endAssembly();
        return;
      }
    }
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      // Refresh the coefficients of the previous backend matrix in place when the pattern is
      // unchanged, instead of destroying and rebuilding it.
      if( m_matrix->refreshValues( m_fallback.toViewConst(), m_patternId ) )
      {
        m_refreshedInPlace = true;
        return;
      }
    }
    m_refreshedInPlace = false;
    m_matrix->create( m_fallback.toViewConst(), m_localColumns, m_comm );
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      m_matrix->setRefreshPattern( m_patternId );
    }
  }

  /**
   * @brief Copy the matrix into a CRS matrix on the host, for diagnostics and callbacks.
   * @return the copy
   */
  CRSMatrix< real64, globalIndex > exportCRS() const
  {
    if constexpr ( assemblyMatrixDetail::HasNativeAssembly< MATRIX >::value )
    {
      if( m_native )
      {
        return m_matrix->exportLocalMatrix();
      }
    }
    parallelDeviceSync();
    m_fallback.move( hostMemorySpace );
    return m_fallback;
  }

private:
  /// Every new pattern gets its own identity, so that value refreshes of the backend
  /// copy of the fallback are never applied across a pattern change.
  void startNewPattern()
  {
    static std::atomic< std::uint64_t > nextPatternId{ 1 };
    m_patternId = nextPatternId++;
    m_refreshedInPlace = false;
  }

  mutable CRSMatrix< real64, globalIndex > m_fallback;
  MATRIX * m_matrix = nullptr;
  localIndex m_localColumns = 0;
  MPI_Comm m_comm = MPI_COMM_GEOS;
  bool m_native = false;
  bool m_refreshedInPlace = false;
  std::uint64_t m_patternId = 0;
};

using AssemblyMatrix = AssemblyMatrixT< ParallelMatrix >;

}

#endif
