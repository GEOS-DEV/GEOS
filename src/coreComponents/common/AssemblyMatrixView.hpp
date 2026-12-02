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
 * @file AssemblyMatrixView.hpp
 * @brief Non-owning assembly access to legacy CRS and backend-owned split-CSR matrices.
 */

#ifndef GEOS_COMMON_ASSEMBLYMATRIXVIEW_HPP_
#define GEOS_COMMON_ASSEMBLYMATRIXVIEW_HPP_

#include "common/DataTypes.hpp"
#include "common/GEOS_RAJA_Interface.hpp"
#include "LvArray/src/output.hpp"

#include <cstdint>
#include <cstdlib>
#include <ostream>
#include <type_traits>

/// Inlining of the small per-entry lookup helpers matters for assembly speed; plain `inline` is only a hint.
#if defined(__CUDACC__) || defined(__HIPCC__)
#define GEOS_ASSEMBLY_INLINE __forceinline__
#elif defined(__GNUC__) || defined(__clang__)
#define GEOS_ASSEMBLY_INLINE inline __attribute__(( always_inline ))
#else
#define GEOS_ASSEMBLY_INLINE inline
#endif

namespace geos
{

/**
 * @brief A lightweight row adapter over either a contiguous CRS row or split CSR rows.
 *
 * The split representation exposes DIAG entries followed by OFFD entries. This is a
 * zero-allocation concatenation; it does not imply that the resulting global columns
 * are sorted.
 */
template< typename T >
class AssemblyMatrixRowValues
{
public:
  GEOS_HOST_DEVICE constexpr AssemblyMatrixRowValues() = default;

  /**
   * @brief Build a row of values.
   * @param contiguousValues first value of a contiguous CRS row
   * @param diagValues DIAG values of a split row
   * @param offdValues OFFD values of a split row
   * @param diagBegin offset of the row in the DIAG arrays
   * @param offdBegin offset of the row in the OFFD arrays
   * @param diagSize number of DIAG entries of the row
   * @param offdSize number of OFFD entries of the row
   * @param split whether the row is split into DIAG and OFFD parts
   */
  GEOS_HOST_DEVICE constexpr AssemblyMatrixRowValues( T * const contiguousValues,
                                                      T * const diagValues,
                                                      T * const offdValues,
                                                      std::int32_t const diagBegin,
                                                      std::int32_t const offdBegin,
                                                      localIndex const diagSize,
                                                      localIndex const offdSize,
                                                      bool const split ):
    m_contiguousValues( contiguousValues ),
    m_diagValues( diagValues ),
    m_offdValues( offdValues ),
    m_diagBegin( diagBegin ),
    m_offdBegin( offdBegin ),
    m_diagSize( diagSize ),
    m_offdSize( offdSize ),
    m_split( split )
  {}

  /// @return the number of entries of the row
  GEOS_HOST_DEVICE constexpr localIndex size() const { return m_diagSize + m_offdSize; }

  /**
   * @brief Access one value of the row.
   * @param i position in the row, DIAG entries first
   * @return a reference to the value
   */
  GEOS_HOST_DEVICE constexpr T & operator[]( localIndex const i ) const
  {
    if( !m_split )
    {
      return m_contiguousValues[i];
    }
    return i < m_diagSize ? m_diagValues[m_diagBegin + i] : m_offdValues[m_offdBegin + i - m_diagSize];
  }

private:
  T * m_contiguousValues{};
  T * m_diagValues{};
  T * m_offdValues{};
  std::int32_t m_diagBegin{};
  std::int32_t m_offdBegin{};
  localIndex m_diagSize{};
  localIndex m_offdSize{};
  bool m_split{};
};

/**
 * @brief A lightweight column adapter over either a contiguous CRS row or split CSR rows.
 *
 * Split DIAG columns are local column numbers and are translated to global IDs by adding
 * the first local column. Split OFFD columns index the backend's global off-process map.
 */
class AssemblyMatrixRowColumns
{
public:
  GEOS_HOST_DEVICE constexpr AssemblyMatrixRowColumns() = default;

  /**
   * @brief Build a row of columns.
   * @param contiguousColumns first global column of a contiguous CRS row
   * @param diagColumns local DIAG column numbers of a split row
   * @param offdColumns OFFD indices into @p offdMap of a split row
   * @param offdMap global columns indexed by the OFFD indices
   * @param firstLocalColumn global number of the first local column
   * @param diagBegin offset of the row in the DIAG arrays
   * @param offdBegin offset of the row in the OFFD arrays
   * @param diagSize number of DIAG entries of the row
   * @param offdSize number of OFFD entries of the row
   * @param split whether the row is split into DIAG and OFFD parts
   */
  GEOS_HOST_DEVICE constexpr AssemblyMatrixRowColumns( globalIndex const * contiguousColumns,
                                                       std::int32_t const * diagColumns,
                                                       std::int32_t const * offdColumns,
                                                       globalIndex const * offdMap,
                                                       globalIndex const firstLocalColumn,
                                                       std::int32_t const diagBegin,
                                                       std::int32_t const offdBegin,
                                                       localIndex const diagSize,
                                                       localIndex const offdSize,
                                                       bool const split ):
    m_contiguousColumns( contiguousColumns ),
    m_diagColumns( diagColumns ),
    m_offdColumns( offdColumns ),
    m_offdMap( offdMap ),
    m_firstLocalColumn( firstLocalColumn ),
    m_diagBegin( diagBegin ),
    m_offdBegin( offdBegin ),
    m_diagSize( diagSize ),
    m_offdSize( offdSize ),
    m_split( split )
  {}

  GEOS_HOST_DEVICE constexpr localIndex size() const { return m_diagSize + m_offdSize; }

  /**
   * @brief Access one column of the row.
   * @param i position in the row, DIAG entries first
   * @return the global column index
   */
  GEOS_HOST_DEVICE constexpr globalIndex operator[]( localIndex const i ) const
  {
    if( !m_split )
    {
      return m_contiguousColumns[i];
    }
    return i < m_diagSize ? m_firstLocalColumn + m_diagColumns[m_diagBegin + i]
                          : m_offdMap[m_offdColumns[m_offdBegin + i - m_diagSize]];
  }

private:
  globalIndex const * m_contiguousColumns{};
  std::int32_t const * m_diagColumns{};
  std::int32_t const * m_offdColumns{};
  globalIndex const * m_offdMap{};
  globalIndex m_firstLocalColumn{};
  std::int32_t m_diagBegin{};
  std::int32_t m_offdBegin{};
  localIndex m_diagSize{};
  localIndex m_offdSize{};
  bool m_split{};
};

/**
 * @brief A borrowed, device-callable view used to assemble into a fixed matrix pattern.
 *
 * The view never owns its arrays. The CRS constructor borrows storage from the supplied
 * CRS matrix or view. The split-CSR factory borrows raw backend storage. In either case,
 * the owner must keep the storage alive and must not replace or resize it while any copy
 * of this view is in use. The split factory is intended for backend arrays already
 * accessible from the selected execution space; this class performs no virtual calls.
 */
template< bool CONST_VALUES >
class AssemblyMatrixViewT
{
public:
  /// Type of the values: const if the view has const values
  using ValueType = std::conditional_t< CONST_VALUES, real64 const, real64 >;
  /// View type with const values
  using ConstView = AssemblyMatrixViewT< true >;

  GEOS_HOST_DEVICE constexpr AssemblyMatrixViewT() = default;

  /**
   * @brief Construct a mutable-value view from a CRS matrix view with const column storage.
   * @param matrix the CRS matrix view
   */
  template< bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  AssemblyMatrixViewT( CRSMatrixView< real64, globalIndex const > const & matrix ):
    m_crsView( matrix.toViewConstSizes() ),
    m_numRows( matrix.numRows() ),
    m_numColumns( matrix.numColumns() )
  {}

  /**
   * @brief Construct a mutable-value view from the usual mutable-column CRS view.
   * @param matrix the CRS matrix view
   */
  template< bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  AssemblyMatrixViewT( CRSMatrixView< real64, globalIndex > const & matrix ):
    m_crsView( matrix.toViewConstSizes() ),
    m_numRows( matrix.numRows() ),
    m_numColumns( matrix.numColumns() )
  {}

  /**
   * @brief Construct a mutable-value view from a CRS matrix owner.
   * @param matrix the CRS matrix
   */
  template< bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  AssemblyMatrixViewT( CRSMatrix< real64, globalIndex > & matrix ):
    m_crsView( matrix.toViewConstSizes() ),
    m_numRows( matrix.numRows() ),
    m_numColumns( matrix.numColumns() )
  {}

  /**
   * @brief Build a view over native split CSR arrays.
   * @param rowCount Number of locally owned rows.
   * @param globalColumnCount Number of global columns.
   * @param localColumnCount Number of columns in the local diagonal block.
   * @param firstLocalColumn Global ID of the first local column.
   * @param diagOffsets DIAG row offsets, of length rowCount + 1.
   * @param diagColumns DIAG local column numbers.
   * @param diagValues Mutable DIAG values.
   * @param offdOffsets OFFD row offsets, of length rowCount + 1.
   * @param offdColumns OFFD indices into offdMap.
   * @param offdValues Mutable OFFD values.
   * @param offdMap Global IDs indexed by OFFD column number.
   * @param offdColumnCount Number of entries in offdMap.
   * @param sortedRows Whether backend creation guarantees diagonal-first DIAG rows,
   *        sorted remaining DIAG columns, sorted OFFD local indices, and a sorted offdMap.
   * @param devicePointers Whether the arrays are reachable only from device code. A host
   *        loop that touches such a view stops with an error in builds with a device
   *        instead of dereferencing a device pointer.
   *
   * The row offsets and column numbers use the backend's 32-bit integer type. By default,
   * lookup scans each row because HYPRE does not generally promise sorted row entries.
   * Set @p sortedRows only for structures created with the stated ordering guarantees.
   * @return the view
   */
  static AssemblyMatrixViewT fromSplitCSR( localIndex const rowCount,
                                           globalIndex const globalColumnCount,
                                           localIndex const localColumnCount,
                                           globalIndex const firstLocalColumn,
                                           std::int32_t const * const diagOffsets,
                                           std::int32_t const * const diagColumns,
                                           real64 * const diagValues,
                                           std::int32_t const * const offdOffsets,
                                           std::int32_t const * const offdColumns,
                                           real64 * const offdValues,
                                           globalIndex const * const offdMap,
                                           localIndex const offdColumnCount,
                                           bool const sortedRows = false,
                                           bool const devicePointers = false )
  {
    AssemblyMatrixViewT result;
    result.m_isSplit = true;
    result.m_numRows = rowCount;
    result.m_numColumns = globalColumnCount;
    result.m_localColumnCount = localColumnCount;
    result.m_firstLocalColumn = firstLocalColumn;
    result.m_diagOffsets = diagOffsets;
    result.m_diagColumns = diagColumns;
    result.m_diagValues = diagValues;
    result.m_offdOffsets = offdOffsets;
    result.m_offdColumns = offdColumns;
    result.m_offdValues = offdValues;
    result.m_offdMap = offdMap;
    result.m_offdColumnCount = offdColumnCount;
    result.m_sortedRows = sortedRows;
    result.m_devicePointers = devicePointers;
    return result;
  }

  /// @return A shallow copy with the same value mutability and fixed pattern.
  GEOS_HOST_DEVICE constexpr AssemblyMatrixViewT toView() const { return *this; }

  /// @return A shallow copy with mutable values and immutable structure.
  GEOS_HOST_DEVICE constexpr AssemblyMatrixViewT toViewConstSizes() const { return *this; }

  /// @return A shallow copy whose value access is const-qualified.
  GEOS_HOST_DEVICE constexpr ConstView toViewConst() const
  {
    if constexpr ( CONST_VALUES )
    {
      return *this;
    }
    else
    {
      return ConstView( *this );
    }
  }

  /// @return true if the view reads native split DIAG/OFFD storage, false for CRS storage
  GEOS_HOST_DEVICE constexpr bool isSplitCSR() const { return m_isSplit; }
  /// @return the number of local rows
  GEOS_HOST_DEVICE constexpr localIndex numRows() const { return m_numRows; }
  /// @return the global number of columns
  GEOS_HOST_DEVICE constexpr globalIndex numColumns() const { return m_numColumns; }

  /**
   * @brief Number of entries of a row.
   * @param row local row index
   * @return the number of entries of the row
   */
  GEOS_HOST_DEVICE localIndex numNonZeros( localIndex const row ) const
  {
    assertValidRow( row );
    if( !m_isSplit )
    {
      return m_crsView.numNonZeros( row );
    }
    return static_cast< localIndex >( m_diagOffsets[row + 1] - m_diagOffsets[row] +
                                      m_offdOffsets[row + 1] - m_offdOffsets[row] );
  }

  /// @return the total number of entries of the local rows
  GEOS_HOST_DEVICE localIndex numNonZeros() const
  {
    if( !m_isSplit )
    {
      return m_crsView.numNonZeros();
    }
    return static_cast< localIndex >( m_diagOffsets[m_numRows] ) +
           static_cast< localIndex >( m_offdOffsets[m_numRows] );
  }

  /**
   * @brief Columns of a row.
   * @param row local row index
   * @return an adapter over the global column indices of the row
   */
  GEOS_HOST_DEVICE AssemblyMatrixRowColumns getColumns( localIndex const row ) const
  {
    assertValidRow( row );
    if( !m_isSplit )
    {
      auto const columns = m_crsView.getColumns( row );
      return AssemblyMatrixRowColumns( columns.dataIfContiguous(), nullptr, nullptr, nullptr,
                                       0, 0, 0, columns.size(), 0, false );
    }
    localIndex const diagSize = static_cast< localIndex >( m_diagOffsets[row + 1] - m_diagOffsets[row] );
    localIndex const offdSize = static_cast< localIndex >( m_offdOffsets[row + 1] - m_offdOffsets[row] );
    return AssemblyMatrixRowColumns( nullptr, m_diagColumns, m_offdColumns, m_offdMap,
                                     m_firstLocalColumn, m_diagOffsets[row], m_offdOffsets[row],
                                     diagSize, offdSize, true );
  }

  /**
   * @brief Values of a row.
   * @param row local row index
   * @return an adapter over the values of the row, in the order of getColumns()
   */
  GEOS_HOST_DEVICE AssemblyMatrixRowValues< ValueType > getEntries( localIndex const row ) const
  {
    assertValidRow( row );
    if( !m_isSplit )
    {
      auto const entries = m_crsView.getEntries( row );
      return AssemblyMatrixRowValues< ValueType >( entries.dataIfContiguous(), nullptr, nullptr,
                                                   0, 0, entries.size(), 0, false );
    }
    localIndex const diagSize = static_cast< localIndex >( m_diagOffsets[row + 1] - m_diagOffsets[row] );
    localIndex const offdSize = static_cast< localIndex >( m_offdOffsets[row + 1] - m_offdOffsets[row] );
    return AssemblyMatrixRowValues< ValueType >( nullptr,
                                                 const_cast< ValueType * >( m_diagValues ),
                                                 const_cast< ValueType * >( m_offdValues ),
                                                 m_diagOffsets[row], m_offdOffsets[row],
                                                 diagSize, offdSize, true );
  }

  /**
   * @brief One entry of the matrix.
   * @param row local row index
   * @param column global column index
   * @return a reference to the value; the call stops with an error if the entry is not in the pattern
   */
  GEOS_HOST_DEVICE ValueType & value( localIndex const row, globalIndex const column ) const
  {
    assertValidRow( row );
    if( m_isSplit )
    {
      SplitRowSearch search = beginSplitRowSearch( row );
      ValueType * const entry = findSplitEntry( search, column );
      return entry != nullptr ? *entry : missingColumn();
    }
    localIndex const position = findCrsEntry( row, column );
    if( position >= 0 )
    {
      return getEntries( row )[position];
    }
    return missingColumn();
  }

  template< typename AtomicPolicy, bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  /**
   * @brief Add values to entries of a row, with atomic additions.
   * @tparam AtomicPolicy atomic policy of the additions
   * @param row local row index
   * @param columns global columns of the entries
   * @param values values to add
   * @param count number of entries
   */
  GEOS_HOST_DEVICE void addToRow( localIndex const row,
                                  globalIndex const * const columns,
                                  real64 const * const values,
                                  localIndex const count ) const
  {
    if( !m_isSplit )
    {
      m_crsView.template addToRow< AtomicPolicy >( row, columns, values, count );
      return;
    }
    assertValidRow( row );
    // The row bounds are read once. The search state keeps a position hint per block so
    // that lists whose columns ascend, or repeat, mostly skip the binary searches.
    SplitRowSearch search = beginSplitRowSearch( row );
    for( localIndex i = 0; i < count; ++i )
    {
      ValueType * const entry = findSplitEntry( search, columns[i] );
      if( entry == nullptr )
      {
        missingColumn();
      }
      RAJA::atomicAdd< AtomicPolicy >( entry, values[i] );
    }
  }

  template< typename AtomicPolicy, bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  /**
   * @brief Add values to entries of a row, with atomic additions, for sorted columns.
   * @tparam AtomicPolicy atomic policy of the additions
   * @param row local row index
   * @param columns global columns of the entries
   * @param values values to add
   * @param count number of entries
   */
  GEOS_HOST_DEVICE void addToRowBinarySearch( localIndex const row,
                                              globalIndex const * const columns,
                                              real64 const * const values,
                                              localIndex const count ) const
  {
    if( !m_isSplit )
    {
      m_crsView.template addToRowBinarySearch< AtomicPolicy >( row, columns, values, count );
      return;
    }
    addToRow< AtomicPolicy >( row, columns, values, count );
  }

  template< typename AtomicPolicy, bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  /**
   * @brief Add values to entries of a row, with atomic additions, for columns in any order.
   * @tparam AtomicPolicy atomic policy of the additions
   * @param row local row index
   * @param columns global columns of the entries
   * @param values values to add
   * @param count number of entries
   */
  GEOS_HOST_DEVICE void addToRowBinarySearchUnsorted( localIndex const row,
                                                      globalIndex const * const columns,
                                                      real64 const * const values,
                                                      localIndex const count ) const
  {
    if( !m_isSplit )
    {
      m_crsView.template addToRowBinarySearchUnsorted< AtomicPolicy >( row, columns, values, count );
      return;
    }
    addToRow< AtomicPolicy >( row, columns, values, count );
  }

  template< typename POLICY >
  /**
   * @brief Set every stored value.
   * @tparam POLICY execution policy of the loop
   * @param valueToSet the value
   */
  void setValues( real64 const valueToSet ) const
  {
    static_assert( !CONST_VALUES, "Cannot modify a const assembly view." );
    AssemblyMatrixViewT const view = *this;
    RAJA::forall< POLICY >( RAJA::TypedRangeSegment< localIndex >( 0, m_numRows ),
                            [view, valueToSet] GEOS_HOST_DEVICE ( localIndex const row )
    {
      AssemblyMatrixRowValues< real64 > const entries = view.getEntries( row );
      for( localIndex i = 0; i < entries.size(); ++i )
      {
        entries[i] = valueToSet;
      }
    } );
  }

  template< bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  /// Set every stored value to zero
  void zero() const
  {
    if( !m_isSplit )
    {
      m_crsView.zero();
    }
    else
    {
      setValues< parallelDevicePolicy<> >( 0.0 );
    }
  }

  template< typename POLICY, bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  /// Set every stored value to zero, with the loop policy @p POLICY
  void zero() const
  { setValues< POLICY >( 0.0 ); }

  template< bool ENABLE = !CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  /**
   * @brief Set the values of a row to zero.
   * @param row local row index
   */
  GEOS_HOST_DEVICE void clearRow( localIndex const row ) const
  {
    AssemblyMatrixRowValues< real64 > const entries = getEntries( row );
    for( localIndex i = 0; i < entries.size(); ++i )
    {
      entries[i] = 0.0;
    }
  }

  /**
   * @brief Move the data to a memory space.
   * @param space target memory space
   * @param touch whether the data is marked as modified in that space
   */
  void move( LvArray::MemorySpace const space, bool const touch = true ) const
  {
    if( !m_isSplit )
    {
      m_crsView.move( space, touch );
      return;
    }
    // Native arrays are owned by the backend and never staged. Accepting a request for
    // any other space would silently leave raw backend pointers in place, so refuse it
    // in every build type rather than only asserting in debug builds.
    LVARRAY_ERROR_IF( space != parallelDeviceMemorySpace,
                      "Native assembly arrays live in the backend memory space and cannot be moved to another space." );
    GEOS_UNUSED_VAR( touch );
  }

  /**
   * @brief Copy the represented matrix into an owning CRS matrix.
   * @details This allocates temporary storage and is intended for diagnostics, output,
   *          and compatibility callbacks. Ordinary assembly does not call this method.
   * @return a copy of the matrix in an owning CRS matrix
   */
  CRSMatrix< real64, globalIndex > exportCRS() const
  {
    CRSMatrix< real64, globalIndex > result;
    // Preserve empty shapes without launching a device kernel.
    if( m_numRows == 0 || m_numColumns == 0 )
    {
      result.resize( m_numRows, m_numColumns, 0 );
      return result;
    }

    parallelDeviceSync();
    move( parallelDeviceMemorySpace );
    array1d< localIndex > rowCapacities( m_numRows );
    rowCapacities.move( parallelDeviceMemorySpace );
    AssemblyMatrixViewT const source = *this;
    auto const rowCapacitiesView = rowCapacities.toView();
    forAll< parallelDevicePolicy<> >( m_numRows, [source, rowCapacitiesView]
                                      GEOS_HOST_DEVICE ( localIndex const row )
    {
      rowCapacitiesView[row] = source.numNonZeros( row );
    } );
    parallelDeviceSync();
    rowCapacities.move( hostMemorySpace );

    result.resizeFromRowCapacities< parallelHostPolicy >( m_numRows, m_numColumns, rowCapacities.data() );
    result.move( parallelDeviceMemorySpace );
    CRSMatrixView< real64, globalIndex > const resultView = result.toView();
    forAll< parallelDevicePolicy<> >( m_numRows, [source, resultView] GEOS_HOST_DEVICE ( localIndex const row )
    {
      AssemblyMatrixRowColumns const columns = source.getColumns( row );
      AssemblyMatrixRowValues< ValueType > const entries = source.getEntries( row );
      for( localIndex i = 0; i < columns.size(); ++i )
      {
        resultView.insertNonZero( row, columns[i], entries[i] );
      }
    } );
    parallelDeviceSync();
    result.move( hostMemorySpace );
    return result;
  }

private:
  template< bool > friend class AssemblyMatrixViewT;

  GEOS_HOST_DEVICE void assertValidRow( localIndex const row ) const
  {
#if ( defined(GEOS_USE_CUDA) || defined(GEOS_USE_HIP) ) && !defined(LVARRAY_DEVICE_COMPILE)
    // Host-compiled code only runs in host loops. Report them instead of crashing in the
    // dereference of a device pointer.
    LVARRAY_ERROR_IF( m_devicePointers,
                      "A host loop accessed an assembly matrix that lives in device memory. "
                      "Use a device kernel policy, or run this solver with GEOS_HYPRE_DIRECT_ASSEMBLY=0." );
#endif
    LVARRAY_ASSERT_GE( row, 0 );
    LVARRAY_ASSERT_GT( m_numRows, row );
    GEOS_UNUSED_VAR( row );
  }

  GEOS_HOST_DEVICE ValueType & missingColumn() const
  {
    // LVARRAY_ERROR_IF already traps in device code (asm "trap;" on CUDA, assert on HIP).
    LVARRAY_ERROR_IF( true, "AssemblyMatrixView column is absent from the fixed sparsity pattern." );
#if !defined(LVARRAY_DEVICE_COMPILE)
    std::abort();
#endif
    __builtin_unreachable();
  }

  GEOS_HOST_DEVICE localIndex findCrsEntry( localIndex const row, globalIndex const column ) const
  {
    // CRS rows keep their columns sorted, so a binary search is valid here.
    auto const columns = m_crsView.getColumns( row );
    localIndex first = 0;
    localIndex last = columns.size();
    while( first < last )
    {
      localIndex const middle = first + ( last - first ) / 2;
      if( columns[middle] < column )
      {
        first = middle + 1;
      }
      else
      {
        last = middle;
      }
    }
    return ( first < columns.size() && columns[first] == column ) ? first : -1;
  }

  /// Row bounds and lookup hints of one row of native split storage.
  struct SplitRowSearch
  {
    std::int32_t diagBegin;
    std::int32_t diagEnd;
    /// First DIAG position after the leading diagonal entry, if the row has one.
    std::int32_t diagSearchBegin;
    std::int32_t offdBegin;
    std::int32_t offdEnd;
    /// Position after the last entry found in the block; initially the block start.
    std::int32_t diagHint;
    std::int32_t offdHint;
    localIndex row;
    bool leadingDiagonal;
  };

  /// Global column of a DIAG entry, by position.
  struct DiagKey
  {
    std::int32_t const * columns;
    globalIndex firstColumn;
    GEOS_HOST_DEVICE GEOS_ASSEMBLY_INLINE globalIndex operator()( std::int32_t const i ) const
    { return firstColumn + columns[i]; }
  };

  /// Global column of an OFFD entry, by position. Rows keep OFFD entries in ascending global order.
  struct OffdKey
  {
    std::int32_t const * columns;
    globalIndex const * map;
    GEOS_HOST_DEVICE GEOS_ASSEMBLY_INLINE globalIndex operator()( std::int32_t const i ) const
    { return map[columns[i]]; }
  };

  GEOS_HOST_DEVICE GEOS_ASSEMBLY_INLINE SplitRowSearch beginSplitRowSearch( localIndex const row ) const
  {
    SplitRowSearch search;
    search.row = row;
    search.diagBegin = m_diagOffsets[row];
    search.diagEnd = m_diagOffsets[row + 1];
    search.offdBegin = m_offdOffsets[row];
    search.offdEnd = m_offdOffsets[row + 1];
    // Native rows store the diagonal first when the row has one.
    bool const rowMayStartWithDiagonal = m_localColumnCount > row && search.diagEnd > search.diagBegin;
    search.leadingDiagonal = rowMayStartWithDiagonal && m_sortedRows && m_diagColumns[search.diagBegin] == row;
    search.diagSearchBegin = search.diagBegin + ( search.leadingDiagonal ? 1 : 0 );
    search.diagHint = search.diagSearchBegin;
    search.offdHint = search.offdBegin;
    return search;
  }

  /**
   * @brief Find the entry of a column in one block of a sorted native row.
   * @param key maps a block position to its global column; ascending over [begin, end)
   * @param hint position after the previous match in this block, or @p begin
   * @return the position of @p target, or -1
   * @details A match at the hint costs one comparison. Otherwise the previous match
   *          narrows the binary search to the side that can hold the target. This is
   *          correct for any column order; ascending lists just take the short paths.
   */
  template< typename KEY >
  GEOS_HOST_DEVICE GEOS_ASSEMBLY_INLINE static std::int32_t searchBlock( KEY const & key,
                                                                         std::int32_t const begin,
                                                                         std::int32_t const end,
                                                                         std::int32_t & hint,
                                                                         globalIndex const target )
  {
    if( hint < end && key( hint ) == target )
    {
      return hint++;
    }
    std::int32_t lo = begin;
    std::int32_t hi = end;
    if( hint > begin )
    {
      globalIndex const previous = key( hint - 1 );
      if( previous == target )
      {
        return hint - 1;
      }
      if( previous < target )
      {
        lo = hint;
      }
      else
      {
        hi = hint - 1;
      }
    }
    while( lo < hi )
    {
      std::int32_t const middle = lo + ( hi - lo ) / 2;
      if( key( middle ) < target )
      {
        lo = middle + 1;
      }
      else
      {
        hi = middle;
      }
    }
    if( lo < end && key( lo ) == target )
    {
      hint = lo + 1;
      return lo;
    }
    return -1;
  }

  /// @return the storage of the entry at (search.row, column), or nullptr if it is not in the pattern
  GEOS_HOST_DEVICE GEOS_ASSEMBLY_INLINE ValueType * findSplitEntry( SplitRowSearch & search,
                                                                    globalIndex const column ) const
  {
    if( !m_sortedRows )
    {
      // Row order is not guaranteed: scan the row.
      for( std::int32_t i = search.diagBegin; i < search.diagEnd; ++i )
      {
        if( m_firstLocalColumn + m_diagColumns[i] == column )
        {
          return m_diagValues + i;
        }
      }
      for( std::int32_t i = search.offdBegin; i < search.offdEnd; ++i )
      {
        if( m_offdMap[m_offdColumns[i]] == column )
        {
          return m_offdValues + i;
        }
      }
      return nullptr;
    }

    if( column >= m_firstLocalColumn && column - m_firstLocalColumn < m_localColumnCount )
    {
      if( search.leadingDiagonal && column - m_firstLocalColumn == search.row )
      {
        return m_diagValues + search.diagBegin;
      }
      std::int32_t const pos = searchBlock( DiagKey{ m_diagColumns, m_firstLocalColumn },
                                            search.diagSearchBegin, search.diagEnd, search.diagHint, column );
      return pos >= 0 ? m_diagValues + pos : nullptr;
    }

    std::int32_t const pos = searchBlock( OffdKey{ m_offdColumns, m_offdMap },
                                          search.offdBegin, search.offdEnd, search.offdHint, column );
    return pos >= 0 ? m_offdValues + pos : nullptr;
  }

  template< bool ENABLE = CONST_VALUES, std::enable_if_t< ENABLE, int > = 0 >
  GEOS_HOST_DEVICE explicit AssemblyMatrixViewT( AssemblyMatrixViewT< false > const & source ):
    m_crsView( source.m_crsView.toViewConst() ),
    m_isSplit( source.m_isSplit ),
    m_numRows( source.m_numRows ),
    m_numColumns( source.m_numColumns ),
    m_localColumnCount( source.m_localColumnCount ),
    m_firstLocalColumn( source.m_firstLocalColumn ),
    m_diagOffsets( source.m_diagOffsets ),
    m_diagColumns( source.m_diagColumns ),
    m_diagValues( source.m_diagValues ),
    m_offdOffsets( source.m_offdOffsets ),
    m_offdColumns( source.m_offdColumns ),
    m_offdValues( source.m_offdValues ),
    m_offdMap( source.m_offdMap ),
    m_offdColumnCount( source.m_offdColumnCount ),
    m_sortedRows( source.m_sortedRows ),
    m_devicePointers( source.m_devicePointers )
  {}

  CRSMatrixView< ValueType, globalIndex const > m_crsView{};
  bool m_isSplit{};
  localIndex m_numRows{};
  globalIndex m_numColumns{};
  localIndex m_localColumnCount{};
  globalIndex m_firstLocalColumn{};
  std::int32_t const * m_diagOffsets{};
  std::int32_t const * m_diagColumns{};
  ValueType * m_diagValues{};
  std::int32_t const * m_offdOffsets{};
  std::int32_t const * m_offdColumns{};
  ValueType * m_offdValues{};
  globalIndex const * m_offdMap{};
  localIndex m_offdColumnCount{};
  bool m_sortedRows{};
  bool m_devicePointers{};
};

/// Assembly view with mutable values.
using AssemblyMatrixView = AssemblyMatrixViewT< false >;
/// Assembly view with const values.
using ConstAssemblyMatrixView = AssemblyMatrixViewT< true >;

/**
 * @brief Write a host-readable CRS snapshot of the view.
 * @tparam CONST_VALUES whether the view has const values
 * @param stream the output stream
 * @param view the matrix view to print
 * @return @p stream
 */
template< bool CONST_VALUES >
std::ostream & operator<<( std::ostream & stream, AssemblyMatrixViewT< CONST_VALUES > const & view )
{
  CRSMatrix< real64, globalIndex > exported = view.exportCRS();
  exported.move( hostMemorySpace );
  return stream << exported.toViewConst();
}

} // namespace geos

#endif // GEOS_COMMON_ASSEMBLYMATRIXVIEW_HPP_
