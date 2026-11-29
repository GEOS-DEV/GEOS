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
 * @file HypreMatrix.hpp
 */

#ifndef GEOS_LINEARALGEBRA_INTERFACES_HYPREMATRIX_HPP_
#define GEOS_LINEARALGEBRA_INTERFACES_HYPREMATRIX_HPP_

#include "common/DataTypes.hpp"
#include "common/AssemblyMatrixView.hpp"
#include "linearAlgebra/DeviceSparsityPattern.hpp"
#include "linearAlgebra/interfaces/hypre/HypreVector.hpp"
#include "linearAlgebra/interfaces/hypre/HypreExport.hpp"
#include "linearAlgebra/common/LinearOperator.hpp"
#include "linearAlgebra/interfaces/MatrixBase.hpp"

#include <HYPRE_utilities.h>

#include <cstdint>
#include <type_traits>

/**
 * @name Hypre forward declarations.
 *
 * Forward declare hypre's matrix structs and pointer aliases in order
 * to avoid including hypre headers and leaking into the rest of GEOS.
 */
///@{

/// IJMatrix struct forward declaration
extern "C" struct hypre_IJMatrix_struct;

/// ParCSRMatrix struct forward declaration
extern "C" struct hypre_ParCSRMatrix_struct;

///@}

namespace geos
{

/**
 * @brief Wrapper class for hypre's ParCSRMatrix.
 *
 * This class creates and provides basic support for the HYPRE_ParCSRMatrix object
 * type used in Hypre using the linear-algebraic system interface (IJ interface).
 *
 * Ownership is not symmetric between the two Hypre handles. @c m_ij_mat is the
 * owning object created by this wrapper. @c m_parcsr_mat is a non-owning pointer
 * obtained from @c HYPRE_IJMatrixGetObject after the first assemble; solvers and
 * kernels use the ParCSR DIAG/OFFD CSR blocks, while reopen, zero, add, set, and
 * insert still go through the IJ object. Destroying the IJ handle releases the
 * ParCSR storage. A local @c CRSMatrix with global column indices cannot alias
 * those DIAG/OFFD buffers, so the inherited consuming @c MatrixBase::create
 * overload still copies.
 */
class HypreMatrix final : public virtual LinearOperator< HypreVector >,
  private MatrixBase< HypreMatrix, HypreVector >
{
public:

  /**
   * @brief Whether this build can borrow native ParCSR storage for the generic assembly view.
   *
   * This is the type capability only: split CSR offsets and columns in AssemblyMatrixView use
   * 32-bit integers, and the HYPRE scalar types must match GEOS's. Whether a given matrix
   * really uses native storage is a run-time decision, see nativeAssemblyEnabled().
   */
  static constexpr bool supportsDirectAssembly =
#if ( GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CPU && !defined(GEOS_USE_CUDA) && !defined(GEOS_USE_HIP) ) || \
    ( GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_CUDA && defined(GEOS_USE_CUDA) ) || \
    ( GEOS_USE_HYPRE_DEVICE == GEOS_USE_HYPRE_HIP && defined(GEOS_USE_HIP) )
    std::is_same< HYPRE_Int, std::int32_t >::value &&
    std::is_same< HYPRE_BigInt, globalIndex >::value &&
    std::is_same< HYPRE_Real, real64 >::value;
#else
    false;
#endif

  /**
   * @brief Run-time decision to assemble into native ParCSR storage.
   * @param deviceSafe whether every loop that writes the matrix uses a device policy
   *        (only meaningful in builds with a device)
   * @return true if the matrix should be assimilated into native storage.
   * @details On whenever the build supports it. Setting the environment variable
   *          GEOS_HYPRE_DIRECT_ASSEMBLY to 0 forces the CRS fallback. In a device build, a matrix
   *          whose writers include host loops (@p deviceSafe false) stays on the CRS fallback,
   *          because a host loop cannot dereference the device pointers of the native arrays.
   */
  static bool nativeAssemblyEnabled( bool const deviceSafe = true );

  /// Compatible vector type
  using Vector = HypreVector;

  /// Associated exporter type
  using Export = HypreExport;

  /// IJMatrix pointer alias
  using HYPRE_IJMatrix = hypre_IJMatrix_struct *;

  /// ParCSRMatrix pointer alias
  using HYPRE_ParCSRMatrix = hypre_ParCSRMatrix_struct *;

  /**
   * @name Constructor/Destructor Methods
   */
  ///@{

  /**
   * @brief Empty matrix constructor.
   *
   * Create an empty (distributed) matrix.
   */
  HypreMatrix();

  /**
   * @brief Copy constructor.
   * @param[in] src matrix to be copied
   */
  HypreMatrix( HypreMatrix const & src );

  /**
   * @brief Move constructor.
   * @param src matrix to be moved from
   */
  HypreMatrix( HypreMatrix && src ) noexcept;

  /**
   * @brief Copy assignment.
   * @param src matrix to be copied
   * @return the new vector
   */
  HypreMatrix & operator=( HypreMatrix const & src );

  /**
   * @brief Move assignment.
   * @param src matrix to be moved from
   * @return the new vector
   */
  HypreMatrix & operator=( HypreMatrix && src ) noexcept;

  /**
   * @brief Virtual destructor.
   */
  ~HypreMatrix() override;

  ///@}

  /**
   * @name MatrixBase interface
   */
  ///@{

  using MatrixBase::createWithLocalSize;
  using MatrixBase::createWithGlobalSize;
  using MatrixBase::closed;
  using MatrixBase::assembled;
  using MatrixBase::insertable;
  using MatrixBase::modifiable;
  using MatrixBase::ready;
  using MatrixBase::residual;
  using MatrixBase::setDofManager;
  using MatrixBase::dofManager;
  // The rvalue CRS overload is inherited and still copies: ParCSR DIAG/OFFD
  // storage cannot adopt a single global-index CRS buffer.
  using MatrixBase::create;
  using MatrixBase::extract;
  using MatrixBase::extractLocal;
  using MatrixBase::multiplyPtAP;
  using MatrixBase::multiplyP1tAP2;

  virtual void create( CRSMatrixView< real64 const, globalIndex const > const & localMatrix,
                       localIndex const numLocalColumns,
                       MPI_Comm const & comm ) override;

  /**
   * @brief Construct an assembled ParCSR matrix directly from a fixed sparsity pattern.
   * @param pattern the sparsity pattern, consumed
   * @param localColumns number of local columns
   * @param comm MPI communicator
   * @details Only structural index arrays are staged on the host; coefficient arrays are
   *          allocated once by HYPRE and remain the matrix's native DIAG/OFFD values.
   */
  void createFromSparsity( SparsityPattern< globalIndex > && pattern,
                           localIndex const localColumns,
                           MPI_Comm const & comm );

  /**
   * @brief Construct an assembled ParCSR matrix from a sparsity pattern that was built on the device.
   * @param pattern the device sparsity pattern, consumed
   * @param localColumns number of local columns
   * @param comm MPI communicator
   * @details The structure is built with device kernels directly in HYPRE storage; nothing is staged on the host.
   */
  void createFromSparsity( DeviceSparsityPattern && pattern,
                           localIndex const localColumns,
                           MPI_Comm const & comm );

  /// @brief Borrow the native DIAG/OFFD arrays as a fixed-pattern assembly view.
  /// @return the assembly view
  AssemblyMatrixView assemblyView() const;

  /// @brief Begin direct value assembly without reopening or reinitializing the IJ matrix.
  void beginAssembly();

  /// @brief Finish direct value assembly without asking IJ to rebuild the ParCSR matrix.
  void endAssembly();

  /// @brief Copy the current matrix values and structure to an owning CRS matrix.
  /// @return the copy
  CRSMatrix< real64, globalIndex > exportLocalMatrix();

  /**
   * @brief Declare which CRS pattern this matrix was just created from.
   * @param patternId caller-chosen non-zero identifier of the CRS sparsity pattern
   * @details Call right after create() so that refreshValues() can later update the coefficients
   *          in place. Any operation that rebuilds the matrix clears the declaration.
   */
  void setRefreshPattern( std::uint64_t const patternId )
  {
    m_refreshPatternId = patternId;
    m_refreshVerified = false;
  }

  /**
   * @brief Overwrite the coefficients in place from a CRS matrix of the same pattern.
   * @param localMatrix CRS matrix with the pattern that create() was given
   * @param patternId identifier passed to setRefreshPattern()
   * @return false if the matrix cannot be refreshed, in which case the caller must create() it again
   * @details The ParCSR layout that HYPRE builds from sorted CRS rows is relied on: diagonal entry first
   *          in a DIAG row when present, the other DIAG entries and all OFFD entries in the column order
   *          of the CRS row, OFFD columns numbered by the sorted off-process column map. The first
   *          refresh after create() checks every entry against this layout and refuses when it is
   *          not met. The matrix is not otherwise re-validated: @p patternId must change whenever the
   *          CRS pattern does.
   */
  bool refreshValues( CRSMatrixView< real64 const, globalIndex const > const & localMatrix,
                      std::uint64_t const patternId );

  virtual void createWithLocalSize( localIndex const localRows,
                                    localIndex const localCols,
                                    localIndex const maxEntriesPerRow,
                                    MPI_Comm const & comm ) override;

  virtual void createWithGlobalSize( globalIndex const globalRows,
                                     globalIndex const globalCols,
                                     localIndex const maxEntriesPerRow,
                                     MPI_Comm const & comm ) override;

  virtual void open() override;

  virtual void close() override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreMatrix>::created
   */
  virtual bool created() const override;

  virtual void reset() override;

  virtual void set( real64 const value ) override;

  virtual void zero() override;

  virtual void add( globalIndex const rowIndex,
                    globalIndex const colIndex,
                    real64 const value ) override;

  virtual void set( globalIndex const rowIndex,
                    globalIndex const colIndex,
                    real64 const value ) override;

  virtual void insert( globalIndex const rowIndex,
                       globalIndex const colIndex,
                       real64 const value ) override;

  virtual void add( globalIndex const rowIndex,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const size ) override;

  virtual void set( globalIndex const rowIndex,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const size ) override;

  virtual void insert( globalIndex const rowIndex,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex const size ) override;

  virtual void add( globalIndex const rowIndex,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice1d< real64 const > const & values ) override;

  virtual void set( globalIndex const rowIndex,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice1d< real64 const > const & values ) override;

  virtual void insert( globalIndex const rowIndex,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice1d< real64 const > const & values ) override;

  virtual void add( arraySlice1d< globalIndex const > const & rowIndices,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice2d< real64 const > const & values ) override;

  virtual void set( arraySlice1d< globalIndex const > const & rowIndices,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice2d< real64 const > const & values ) override;

  virtual void insert( arraySlice1d< globalIndex const > const & rowIndices,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice2d< real64 const > const & values ) override;

  virtual void add( globalIndex const * rowIndices,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const numRows,
                    localIndex const numCols ) override;

  virtual void set( globalIndex const * rowIndices,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const numRows,
                    localIndex const numCols ) override;

  virtual void insert( globalIndex const * rowIndices,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex const numRows,
                       localIndex const numCols ) override;

  virtual void insert( arrayView1d< globalIndex const > const & rowIndices,
                       arrayView1d< globalIndex const > const & colIndices,
                       arrayView1d< real64 const > const & values ) override;

  virtual void apply( HypreVector const & src,
                      HypreVector & dst ) const override;

  virtual void applyTranspose( HypreVector const & src,
                               HypreVector & dst ) const override;

  virtual void multiply( HypreMatrix const & src,
                         HypreMatrix & dst ) const override;

  virtual void leftMultiplyTranspose( HypreMatrix const & src,
                                      HypreMatrix & dst ) const override;

  virtual void rightMultiplyTranspose( HypreMatrix const & src,
                                       HypreMatrix & dst ) const override;

  virtual void multiplyRAP( HypreMatrix const & R,
                            HypreMatrix const & P,
                            HypreMatrix & dst ) const override;

  virtual void multiplyP1tAP2( Matrix const & P1,
                               Matrix const & P2,
                               Matrix & dst ) const override;

  virtual void gemv( real64 const alpha,
                     HypreVector const & x,
                     real64 const beta,
                     HypreVector & y,
                     bool useTranspose = false ) const override;

  virtual void scale( real64 const scalingFactor ) override;

  virtual void leftScale( HypreVector const & vec ) override;

  virtual void rescaleRows( arrayView1d< globalIndex const > const & rowIndices,
                            RowSumType const rowSumType ) override;

  virtual void rightScale( HypreVector const & vec ) override;

  /**
   * @copydoc MatrixBase<HypreMatrix>::computeScalingVector
   */
  virtual void computeScalingVector( HypreVector & scaling ) const override;

  /**
   * @copydoc MatrixBase<HypreMatrix>::leftRightScale
   */

  virtual void leftRightScale( HypreVector const & vecLeft,
                               HypreVector const & vecRight ) override;

  virtual void transpose( HypreMatrix & dst ) const override;

  virtual void separateComponentFilter( HypreMatrix & dst,
                                        integer const dofPerPoint ) const override;

  virtual real64 clearRow( globalIndex const row,
                           bool const keepDiag = false,
                           real64 const diagValue = 0.0 ) override;

  virtual void addEntries( HypreMatrix const & src,
                           MatrixPatternOp const op,
                           real64 const scale ) override;

  virtual void addDiagonal( HypreVector const & src,
                            real64 const scale ) override;

  virtual void clampEntries( real64 const lo,
                             real64 const hi,
                             bool const excludeDiag ) override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::maxRowLengthLocal
   */
  virtual localIndex maxRowLengthLocal() const override;

  virtual localIndex rowLength( globalIndex const globalRowIndex ) const override;

  virtual void getRowLengths( arrayView1d< localIndex > const & lengths ) const override;

  virtual void getRowLocalLengths( arrayView1d< localIndex > const & lengths ) const override;

  virtual void getRowCopy( globalIndex globalRowIndex,
                           arraySlice1d< globalIndex > const & colIndices,
                           arraySlice1d< real64 > const & values ) const override;

  virtual void extractDiagonal( HypreVector & dst ) const override;

  virtual void extract( CRSMatrixView< real64, globalIndex > const & localMat ) const override;

  virtual void extract( CRSMatrixView< real64, globalIndex const > const & localMat ) const override;

  virtual void extractLocal( CRSMatrixView< real64, localIndex > const & localMat ) const override;

  virtual void getRowSums( HypreVector & dst,
                           RowSumType const rowSumType ) const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::numGlobalRows
   */
  virtual globalIndex numGlobalRows() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::numGlobalCols
   */
  virtual globalIndex numGlobalCols() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::numLocalRows
   */
  virtual localIndex numLocalRows() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::numLocalCols
   */
  virtual localIndex numLocalCols() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::ilower
   */
  virtual globalIndex ilower() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::iupper
   */
  virtual globalIndex iupper() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::jlower
   */
  virtual globalIndex jlower() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::jupper
   */
  virtual globalIndex jupper() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::numLocalNonzeros
   */
  virtual localIndex numLocalNonzeros() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::numGlobalNonzeros
   */
  virtual globalIndex numGlobalNonzeros() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::normInf
   */
  virtual real64 normInf() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::norm1
   */
  virtual real64 norm1() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::normFrobenius
   */
  virtual real64 normFrobenius() const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::normMax
   */
  virtual real64 normMax() const override;

  virtual real64 normMax( arrayView1d< globalIndex const > const & rowIndices ) const override;

  virtual localIndex getLocalRowID( globalIndex const index ) const override;

  virtual globalIndex getGlobalRowID( localIndex const index ) const override;

  /**
   * @copydoc MatrixBase<HypreMatrix,HypreVector>::comm
   */
  virtual MPI_Comm comm() const override;

  virtual void print( std::ostream & os = std::cout ) const override;

  virtual void write( string const & filename,
                      LAIOutputFormat const format = LAIOutputFormat::MATRIX_MARKET ) const override;

  ///@}

  /**
   * @brief Returns a pointer to implementation.
   * @return the underlying HYPRE_ParCSRMatrix object.
   */
  HYPRE_ParCSRMatrix const & unwrapped() const;

  /**
   * @brief Returns a pointer to implementation.
   * @return the underlying HYPRE_IJMatrix object.
   */
  HYPRE_IJMatrix const & unwrappedIJ() const;

private:

  /**
   * @brief Perform a matrix matrix product with Parallel Matrix
   */
  void parCSRtoIJ( HYPRE_ParCSRMatrix const & parCSRMatrix );

  /// Wait for all work that may still use the storage that createFromSparsity() replaces.
  void retirePendingWork();

  /// Finish and adopt a ParCSR matrix whose structure was built by createFromSparsity().
  void adoptDirectParCSR( HYPRE_ParCSRMatrix const nativeMatrix );

  /**
   * Owning pointer to the underlying HYPRE_IJMatrix.
   * @c reset() destroys this handle and thereby the associated ParCSR storage.
   */
  HYPRE_IJMatrix m_ij_mat{};

  /**
   * Non-owning pointer to the underlying HYPRE_ParCSRMatrix.
   * Populated by @c HYPRE_IJMatrixGetObject on first assemble; do not destroy it.
   */
  HYPRE_ParCSRMatrix m_parcsr_mat{};

  /// True while native DIAG rows keep the diagonal first and remaining columns sorted.
  bool m_nativeAssemblyRowsSorted{};

  /// Identifier of the CRS pattern the matrix was created from, or 0 if refreshValues() is not allowed.
  std::uint64_t m_refreshPatternId{};

  /// Whether refreshValues() has checked the ParCSR layout since the last create().
  bool m_refreshVerified{};

};

} // namespace geos

#endif /*GEOS_LINEARALGEBRA_INTERFACES_HYPREMATRIX_HPP_*/
