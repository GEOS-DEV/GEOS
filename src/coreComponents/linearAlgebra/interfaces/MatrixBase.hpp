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
 * @file MatrixBase.hpp
 */

#ifndef GEOS_LINEARALGEBRA_INTERFACES_MATRIXBASE_HPP_
#define GEOS_LINEARALGEBRA_INTERFACES_MATRIXBASE_HPP_

#include "linearAlgebra/common/common.hpp"
#include "linearAlgebra/common/LinearOperator.hpp"
#include "common/GEOS_RAJA_Interface.hpp"
#include "LvArray/src/output.hpp"

#include <utility>

namespace geos
{

class DofManager;

/**
 * @brief Type of row sum to compute.
 */
enum class RowSumType
{
  SumValues,
  SumAbsValues,
  SumSqrValues,
  MaxAbsValues
};

/**
 * @brief Describes relationship between and treatment of nonzero
 *        patterns of arguments in matrix functions like addEntries().
 */
enum class MatrixPatternOp
{
  Equal,    // Caller guarantees patterns of arguments are exactly the same
  Subset,   // Caller guarantees pattern of second argument is a subset of the first
  Restrict, // Restrict pattern of second argument, ignoring any entries that don't exist in first
  Extend    // Extend pattern of the first argument with entries from the second
};

/**
 * @brief Common base template for all matrix wrapper types.
 * @tparam MATRIX derived matrix type
 * @tparam VECTOR compatible vector type
 *
 * This class template provides a common interface for all derived matrix
 * wrapper types. Most methods are pure abstract in order to get the compiler
 * to enforce a common interface in all derived classes; the class should be
 * inherited from privately by implementations to avoid the possibility of
 * accidentally invoking virtual function calls. Some basic facilities are
 * provided related to matrix lifecycle. These include status flags and
 * corresponding status query functions.
 *
 * As an added benefit, the documentation for matrix interface also lives here
 * and does not need to be duplicated across matrix wrappers. Derived classes
 * should still document specific functions in case a particular LA package's
 * behavior deviates from expectations or has unexpected performance impacts.
 * In that case, @c \@copydoc tag can be used to copy over the documentation.
 */
template< typename MATRIX, typename VECTOR >
class MatrixBase : public virtual LinearOperator< VECTOR >
{
protected:

  /// Alias for base type
  using Base = LinearOperator< VECTOR >;

  /// Type alias for actual derived matrix class
  using Matrix = MATRIX;

  /// Type alias for a compatible vector class
  using Vector = VECTOR;

  using Base::numGlobalRows;
  using Base::numGlobalCols;
  using Base::numGlobalNonzeros;
  using Base::numLocalRows;
  using Base::numLocalCols;
  using Base::numLocalNonzeros;

  /**
   * @name Status query methods
   */
  ///@{

  /**
   * @brief Query matrix closed status
   * @return @p true if matrix has been opened and has not been closed since; @p false otherwise
   */
  inline bool closed() const { return m_closed; }

  /**
   * @brief Query matrix assembled status
   * @return @p true if matrix has been opened and closed since creation; @p false otherwise
   */
  inline bool assembled() const { return m_assembled; }

  /**
   * @brief Query matrix ready status
   * @return @p true if matrix has been assembled and is currently closed;
   *         this implies it's ready to be used or re-opened for adding/setting values
   */
  inline bool ready() const { return closed() && assembled(); }

  /**
   * @brief Query matrix status
   * @return @p true if matrix has been assembled and is currently open;
   *         this implies individual entries within existing sparsity pattern
   *         can be altered via set()/add() methods.
   */
  inline bool modifiable() const { return !closed() && assembled(); }

  /**
   * @brief Query matrix status
   * @return @p true if matrix has NOT been assembled yet (not closed since
   *         last create() call) and is currently open for insertion of new entries
   */
  inline bool insertable() const { return !closed() && !assembled(); }

  /**
   * @brief Query matrix creation status
   * @return @p true if matrix has been created
   */
  virtual bool created() const = 0;

  ///@}

  ///@{
  /**
   * @name DofManager related methods
   *
   * Some solvers and preconditioners rely on information about degrees-of-freedom
   * of the linear problem represented by a matrix (for example, to decompose the
   * matrix into blocks representing various parts of the physical problem).
   * This lightweight interface allows one to associate a DofManager instance with
   * the matrix, and thus avoid having to pass it to the preconditioner separately.
   * The association is non-owning, the user must ensure the lifetime of DofManager
   * object while any solvers/preconditioners set up with this matrix are in use.
   */

  /**
   * @brief Associate a DofManager with this matrix
   * @param dofManager the DofManager containing the relevant degrees of freedom
   */
  void setDofManager( DofManager const * const dofManager )
  {
    m_dofManager = dofManager;
  }

  /**
   * @brief @return the associated DofManager
   */
  DofManager const * dofManager() const
  {
    return m_dofManager;
  }

  ///@}

  /**
   * @name Create Methods
   */
  ///@{

  /**
   * @brief Create a square matrix from local number of rows.
   *
   * @param localSize local number of rows for square matrix.
   * @param maxEntriesPerRow Maximum number of non-zero entries per row.
   * @param comm MPI communicator.
   *
   */
  virtual void
  createWithLocalSize( localIndex const localSize,
                       localIndex const maxEntriesPerRow,
                       MPI_Comm const & comm )
  {
    createWithLocalSize( localSize, localSize, maxEntriesPerRow, comm );
  }

  /**
   * @brief Create a square matrix from global number of rows.
   *
   * Create a square matrix with an (approximately) even partitioning of rows.
   *
   * @param globalSize Global dimensions for a square matrix.
   * @param maxEntriesPerRow Maximum number of non-zero entries per row.
   * @param comm MPI communicator.
   *
   */
  virtual void
  createWithGlobalSize( globalIndex const globalSize,
                        localIndex const maxEntriesPerRow,
                        MPI_Comm const & comm )
  {
    createWithGlobalSize( globalSize, globalSize, maxEntriesPerRow, comm );
  }

  /**
   * @brief Create a rectangular matrix from number of rows/columns.
   *
   * @param comm MPI communicator.
   * @param localRows Local number of rows.
   * @param localCols Local number of columns.
   * @param maxEntriesPerRow Maximum number of entries per row (hint).
   */
  virtual void
  createWithLocalSize( localIndex const localRows,
                       localIndex const localCols,
                       localIndex const maxEntriesPerRow,
                       MPI_Comm const & comm ) = 0;

  /**
   * @brief Create a rectangular matrix from number of rows/columns.
   *
   * @param comm MPI communicator.
   * @param globalRows Global number of rows.
   * @param globalCols Global number of columns.
   * @param maxEntriesPerRow Maximum number of entries per row (hint).
   */
  virtual void
  createWithGlobalSize( globalIndex const globalRows,
                        globalIndex const globalCols,
                        localIndex const maxEntriesPerRow,
                        MPI_Comm const & comm ) = 0;

  /**
   * @brief Create parallel matrix from a local CRS matrix.
   * @param localMatrix The input local matrix.
   * @param numLocalColumns number of local columns (not available from localMatrix in general)
   * @param comm The MPI communicator to use.
   *
   * @note Copies values, so that @p localMatrix does not need to retain its values after the call.
   * @todo Replace generic implementation with more efficient ones in each package.
   */
  virtual void create( CRSMatrixView< real64 const, globalIndex const > const & localMatrix,
                       localIndex const numLocalColumns,
                       MPI_Comm const & comm )
  {
    localMatrix.move( hostMemorySpace, false );

    localIndex maxEntriesPerRow = 0;
    for( localIndex i = 0; i < localMatrix.numRows(); ++i )
    {
      maxEntriesPerRow = std::max( maxEntriesPerRow, localMatrix.numNonZeros( i ) );
    }

    createWithLocalSize( localMatrix.numRows(),
                         numLocalColumns,
                         maxEntriesPerRow,
                         comm );

    globalIndex const rankOffset = ilower();

    open();
    for( localIndex localRow = 0; localRow < localMatrix.numRows(); ++localRow )
    {
      insert( localRow + rankOffset, localMatrix.getColumns( localRow ), localMatrix.getEntries( localRow ) );
    }
    close();
  }

  /**
   * @brief Create a parallel matrix by consuming an owning local CRS matrix.
   * @param localMatrix the local matrix to consume
   * @param numLocalColumns number of local columns (not available from localMatrix in general)
   * @param comm The MPI communicator to use.
   *
   * @note The default implementation forwards to the view overload, so it has
   *       the same copy semantics as the existing interface while releasing
   *       the local CRS storage when the call returns. Hypre, PETSc, and Epetra
   *       currently inherit this copy path: Hypre ParCSR DIAG/OFFD storage cannot
   *       adopt a single global-index CRS buffer. Backend implementations can
   *       override this overload when their native matrix can adopt compatible
   *       buffers without a copy.
   * @warning The caller must not use @p localMatrix after passing it with
   *          @c std::move. Capture @p numLocalColumns before the call:
   *          evaluating members of @p localMatrix in the same statement as
   *          the move has unspecified argument order. Persistent assembly
   *          storage must not be moved into this overload, since the next
   *          nonlinear assembly needs it. @c PhysicsSolverBase::m_localMatrix
   *          is an @c AssemblyMatrix: it assembles into the backend's native
   *          storage when supported, and otherwise keeps a CRS fallback that
   *          is passed through the view overload by @c finishAssembly().
   *          Throwaway local matrices may use this overload so the source
   *          buffers are released after the backend copy.
   */
  virtual void create( CRSMatrix< real64, globalIndex > && localMatrix,
                       localIndex const numLocalColumns,
                       MPI_Comm const & comm )
  {
    // Move the owner into a local scope before dispatching to the view
    // overload. This makes the lifetime transfer explicit and guarantees
    // that the source buffers are released after the backend has finished
    // consuming the view.
    CRSMatrix< real64, globalIndex > ownedMatrix = std::move( localMatrix );
    create( ownedMatrix.toViewConst(), numLocalColumns, comm );
  }

  ///@}

  /**
   * @name Open/close methods
   */
  ///@{

  /**
   * @brief Open matrix for adding new entries.
   *
   * @note Adding entries that result in modifications of sparsity pattern may not be allowed
   *       by most implementations. An error will be raised in that case.
   */
  virtual void open() = 0;

  /**
   * @brief Assemble and compress the matrix.
   *
   * Compresses the matrix to CSR format with contiguous memory on each processor. Prevents from
   * adding new entries in the sparsity pattern but allows for modification of existing entries.
   */
  virtual void close() = 0;

  /**
   * @brief Reset the matrix to default state
   */
  virtual void reset()
  {
    m_assembled = false;
    m_closed = true;
  }

  ///@}

  /**
   * @name Global modification methods
   */
  ///@{

  /**
   * @brief Set all non-zero elements to a value.
   * @param value the value to set all elements to
   */
  virtual void set( real64 const value ) = 0;

  /**
   * @brief Set all elements to zero.
   */
  virtual void zero() = 0;

  ///@}

  /**
   * @name Add/Set/Insert Methods
   *
   * @p insert method can only be used while the matrix is being filled for the first time,
   * e.g. during sparsity pattern construction. @p add and @p set methods can only be used
   * after the matrix has been assembled, and both only accept entries that already exist
   * in the sparsity pattern.
   *
   * @note Caution: these methods are not thread-safe.
   */
  ///@{

  /**
   * @brief Add to one element.
   * @param rowIndex Global row index
   * @param colIndex Global column index
   * @param value Value to add to prescribed location
   */
  virtual void add( globalIndex const rowIndex,
                    globalIndex const colIndex,
                    real64 const value ) = 0;

  /**
   * @brief Set one element.
   * @param rowIndex Global row index
   * @param colIndex Global column index
   * @param value Value to set at prescribed location
   */
  virtual void set( globalIndex const rowIndex,
                    globalIndex const colIndex,
                    real64 const value ) = 0;

  /**
   * @brief Insert one element.
   * @param rowIndex Global row index
   * @param colIndex Global column index
   * @param value Value to insert at prescribed location
   */
  virtual void insert( globalIndex const rowIndex,
                       globalIndex const colIndex,
                       real64 const value ) = 0;

  /**
   * @brief Add elements to one row using c-style arrays
   * @param rowIndex Global row index
   * @param colIndices Global column indices
   * @param values Values to add to prescribed locations
   * @param size Number of elements
   */
  virtual void add( globalIndex const rowIndex,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const size ) = 0;

  /**
   * @brief Set elements to one row using c-style arrays
   * @param rowIndex Global row index
   * @param colIndices Global column indices
   * @param values Values to add to prescribed locations
   * @param size Number of elements
   */
  virtual void set( globalIndex const rowIndex,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const size ) = 0;

  /**
   * @brief Insert elements to one row using c-style arrays
   * @param rowIndex Global row index
   * @param colIndices Global column indices
   * @param values Values to add to prescribed locations
   * @param size Number of elements
   */
  virtual void insert( globalIndex const rowIndex,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex const size ) = 0;

  /**
   * @brief Add elements to one row using array1d
   * @param rowIndex Global row index
   * @param colIndices Global column indices
   * @param values Values to add to prescribed locations
   */
  virtual void add( globalIndex const rowIndex,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice1d< real64 const > const & values ) = 0;

  /**
   * @brief Set elements of one row using array1d
   * @param rowIndex Global row index
   * @param colIndices Global column indices
   * @param values Values to add to prescribed locations
   */
  virtual void set( globalIndex const rowIndex,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice1d< real64 const > const & values ) = 0;

  /**
   * @brief Insert elements of one row using array1d
   * @param rowIndex Global row index
   * @param colIndices Global column indices
   * @param values Values to add to prescribed locations
   */
  virtual void insert( globalIndex const rowIndex,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice1d< real64 const > const & values ) = 0;

  /**
   * @brief Add a dense block of values.
   * @param rowIndices Global row indices
   * @param colIndices Global col indices
   * @param values Dense local matrix of values
   */
  virtual void add( arraySlice1d< globalIndex const > const & rowIndices,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice2d< real64 const > const & values ) = 0;

  /**
   * @brief Set a dense block of values.
   * @param rowIndices Global row indices
   * @param colIndices Global col indices
   * @param values Dense local matrix of values
   */
  virtual void set( arraySlice1d< globalIndex const > const & rowIndices,
                    arraySlice1d< globalIndex const > const & colIndices,
                    arraySlice2d< real64 const > const & values ) = 0;

  /**
   * @brief Insert a dense block of values.
   * @param rowIndices Global row indices
   * @param colIndices Global col indices
   * @param values Dense local matrix of values
   */
  virtual void insert( arraySlice1d< globalIndex const > const & rowIndices,
                       arraySlice1d< globalIndex const > const & colIndices,
                       arraySlice2d< real64 const > const & values ) = 0;

  /**
   * @brief Add a dense block of values.
   * @param rowIndices Global row indices
   * @param colIndices Global col indices
   * @param values Dense local matrix of values
   * @param numRows Number of row indices
   * @param numCols Number of column indices
   *
   * @note Row major layout assumed in values
   */
  virtual void add( globalIndex const * rowIndices,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const numRows,
                    localIndex const numCols ) = 0;

  /**
   * @brief Set a dense block of values.
   * @param rowIndices Global row indices
   * @param colIndices Global col indices
   * @param values Dense local matrix of values
   * @param numRows Number of row indices
   * @param numCols Number of column indices
   *
   * @note Row major layout assumed in values
   */
  virtual void set( globalIndex const * rowIndices,
                    globalIndex const * colIndices,
                    real64 const * values,
                    localIndex const numRows,
                    localIndex const numCols ) = 0;

  /**
   * @brief Insert dense matrix.
   *
   * @param rowIndices Global row indices
   * @param colIndices Global col indices
   * @param values Dense local matrix of values
   * @param numRows Number of row indices
   * @param numCols Number of column indices
   * @note Row major layout assumed in values
   */
  virtual void insert( globalIndex const * rowIndices,
                       globalIndex const * colIndices,
                       real64 const * values,
                       localIndex const numRows,
                       localIndex const numCols ) = 0;

  /**
   * @brief Insert values stored in 3 linear vectors.
   * @param rowIndices Array of global row indices
   * @param colIndices Array of global column indices
   * @param values Array of values
   *
   */
  virtual void insert( arrayView1d< globalIndex const > const & rowIndices,
                       arrayView1d< globalIndex const > const & colIndices,
                       arrayView1d< real64 const > const & values ) = 0;

  ///@}

  /**
   * @name Linear Algebra Methods
   */
  ///@{

  virtual void apply( Vector const & src, Vector & dst ) const override = 0;

  /**
   * @brief Apply transpose of the matrix to a vector
   * @param src Input vector (x).
   * @param dst Output vector (b).
   */
  virtual void applyTranspose( Vector const & src, Vector & dst ) const = 0;

  /**
   * @brief Compute residual <tt>r = b - A * x</tt>.
   *
   * Overrides LinearOperator::residual().
   *
   * @param x Input solution.
   * @param b Input right hand side.
   * @param r Output residual.
   *
   * @warning @p x and @p r cannot alias the same vector, but @p b and @p r can.
   */
  virtual void residual( Vector const & x, Vector const & b, Vector & r ) const override
  {
    if( &b != &r )
    {
      r.copy( b );
    }
    gemv( -1.0, x, 1.0, r );
  }

  /**
   * @brief Matrix/Matrix multiplication.
   *
   * Compute <tt>this * B = C</tt>.
   *
   * @param src Input matrix (B).
   * @param dst Output matrix (C).
   *
   * @note The output matrix @p dst doesn't need to be created beforehand.
   */
  virtual void multiply( Matrix const & src,
                         Matrix & dst ) const = 0;

  /**
   * @brief Matrix/Matrix transpose multiplication.
   *
   * Compute <tt>this^T * B = C</tt>.
   *
   * @param src Input matrix (B).
   * @param dst Output matrix (C).
   *
   * @note The output matrix @p dst doesn't need to be created beforehand.
   */
  virtual void leftMultiplyTranspose( Matrix const & src,
                                      Matrix & dst ) const = 0;

  /**
   * @brief Matrix/Matrix transpose multiplication.
   *
   * Compute <tt>B * this^T = C</tt>.
   *
   * @param src Input matrix (B).
   * @param dst Output matrix (C).
   *
   * @note The output matrix @p dst doesn't need to be created beforehand.
   */
  virtual void rightMultiplyTranspose( Matrix const & src,
                                       Matrix & dst ) const = 0;

  /**
   * @brief Compute the triple product <tt>dst = R * this * P</tt>
   * @param R the "restriction" matrix
   * @param P the "prolongation" matrix
   * @param dst the resulting product matrix (will be re-created as needed)
   */
  virtual void multiplyRAP( Matrix const & R,
                            Matrix const & P,
                            Matrix & dst ) const
  {
    GEOS_LAI_ASSERT( ready() );
    GEOS_LAI_ASSERT( R.ready() );
    GEOS_LAI_ASSERT( P.ready() );
    GEOS_LAI_ASSERT_EQ( numGlobalRows(), R.numGlobalCols() );
    GEOS_LAI_ASSERT_EQ( numGlobalCols(), P.numGlobalRows() );

    Matrix AP;
    multiply( P, AP );
    R.multiply( AP, dst );
  }

  /**
   * @brief Compute the triple product <tt>dst = P1^T * this * P2</tt>
   * @param P1 the left "prolongation" matrix
   * @param P2 the right "prolongation" matrix
   * @param dst the resulting product matrix (will be re-created as needed)
   */
  virtual void multiplyP1tAP2( Matrix const & P1,
                               Matrix const & P2,
                               Matrix & dst ) const
  {
    GEOS_LAI_ASSERT( ready() );
    GEOS_LAI_ASSERT( P1.ready() );
    GEOS_LAI_ASSERT( P2.ready() );
    GEOS_LAI_ASSERT_EQ( numLocalRows(), P1.numLocalRows() );
    GEOS_LAI_ASSERT_EQ( numLocalCols(), P2.numLocalRows() );

    Matrix AP2;
    multiply( P2, AP2 );
    P1.leftMultiplyTranspose( AP2, dst );
  }

  /**
   * @brief Compute the triple product <tt>dst = P^T * this * P</tt>
   * @param P the "prolongation" matrix
   * @param dst the resulting product matrix (will be re-created as needed)
   */
  virtual void multiplyPtAP( Matrix const & P,
                             Matrix & dst ) const
  {
    multiplyP1tAP2( P, P, dst );
  }

  /**
   * @brief Compute the triple product <tt>dst = R * this * R^T</tt>
   * @param R the "restriction" matrix
   * @param dst the resulting product matrix (will be re-created as needed)
   */
  virtual void multiplyRARt( Matrix const & R,
                             Matrix & dst ) const
  {
    Matrix P;
    R.transpose( P );
    multiplyPtAP( P, dst );
  }

  /**
   * @brief Compute gemv <tt>y = alpha*A*x + beta*y</tt>.
   *
   * @note The naming convention follows the BLAS library.
   *
   * @param alpha Scalar factor for added matvec product.
   * @param x Input vector.
   * @param beta Scalar factor for right hand side.
   * @param y Output vector.
   * @param useTranspose Boolean, set to true to use <tt>A^T</tt>.
   *
   * @warning @p x and @p y cannot alias the same vector.
   */
  virtual void gemv( real64 const alpha,
                     Vector const & x,
                     real64 const beta,
                     Vector & y,
                     bool useTranspose = false ) const = 0;

  /**
   * @brief Apply a separate component approximation (filter) to this matrix.
   * @param dst         the target (filtered) matrix
   * @param dofPerPoint number of degrees-of-freedom per node
   */
  virtual void separateComponentFilter( Matrix & dst,
                                        integer const dofPerPoint ) const = 0;



  /**
   * @brief Multiply all elements by scalingFactor.
   * @param scalingFactor Scaling factor.
   */
  virtual void scale( real64 const scalingFactor ) = 0;

  /**
   * @brief Pre-multiplies (left) with diagonal matrix consisting of the values in vec.
   * @param vec Vector to pre-multiply with.
   */
  virtual void leftScale( Vector const & vec ) = 0;

  /**
   * @brief Post-multiplies (right) with diagonal matrix consisting of the values in vec.
   * @param vec Vector to post-multiply with.
   */
  virtual void rightScale( Vector const & vec ) = 0;

  /**
   * @brief Post-multiplies (right) with diagonal matrix consisting of the values in vecRight
   * and pre-multiplies (left) with diagonal matrix consisting of the values in vec.
   * @param vecLeft vec to pre-multiply with.
   * @param vecRight vec to post-multiply with.
   */
  virtual void leftRightScale( Vector const & vecLeft,
                               Vector const & vecRight ) = 0;

  /**
   * @brief Compute left and right scaling vectors for diagonal scaling.
   * @param scaling Vector to be filled with scaling factors.
   */
  virtual void computeScalingVector( Vector & scaling ) const = 0;

  /**
   * @brief Rescales selected rows of matrix using row sum reciprocal as a factor.
   * @param rowIndices global indicies of rows to scale (all must be locally owned)
   * @param rowSumType type of row sums to use as scaling factors
   */
  virtual void rescaleRows( arrayView1d< globalIndex const > const & rowIndices,
                            RowSumType const rowSumType ) = 0;

  /**
   * @brief Matrix transposition.
   *
   * Compute <tt>B = this^T</tt>.
   *
   * @param dst Output matrix (B).
   *
   */
  virtual void transpose( Matrix & dst ) const = 0;

  /**
   * @brief Clear a row, and optionally set diagonal element to <tt>diagValue</tt>.
   * @param row globalIndex of the row to be cleared.
   * @param diagValue (Optional) set diagonal element to desired value.
   * @param keepDiag if @p true, @p diagValue is ignored and original diagonal is preserved
   * @return original diagonal value if matrix is square; zero otherwise
   *
   * @note @p diagValue and @p keepDiag are ignored if the matrix is not square
   */
  virtual real64 clearRow( globalIndex const row,
                           bool const keepDiag = false,
                           real64 const diagValue = 0.0 ) = 0;

  /**
   * @brief Add entries of another matrix to this.
   * @param src the source matrix
   * @param op handling of nonzero patterns, see MatrixPatternOp
   * @param scale factor to scale entries of @p src by
   *
   * @note Sparsity pattern of @p this must be a superset of sparsity of @p src.
   *       @p this and @p src must have the same parallel row distribution.
   */
  virtual void addEntries( Matrix const & src,
                           MatrixPatternOp const op,
                           real64 const scale ) = 0;

  /**
   * @brief Add (scaled) entries of a vector to the diagonal of this matrix.
   * @param src the source vector
   * @param scale optional scaling factor
   *
   * @note @p this must be square and have a (possibly zero) diagonal entry in every row.
   *       @p this and @p src must have the same parallel row distribution.
   */
  virtual void addDiagonal( Vector const & src,
                            real64 const scale ) = 0;

  /**
   * @brief Clamp each matrix value between values of @p lo and @p hi.
   * @param lo min value
   * @param hi max value
   * @param excludeDiag iff @p true, diagonal values are unchanged
   *
   * Effectively sets each matrix value v to min(max(v, lo), hi).
   */
  virtual void clampEntries( real64 const lo,
                             real64 const hi,
                             bool const excludeDiag ) = 0;

  ///@}

  /**
   * @name Accessors Methods
   */
  ///@{

  /**
   * @brief Returns the number of nonzero entries in the longest local row of the matrix.
   * @return the max length of a row
   *
   * Not collective.
   */
  virtual localIndex maxRowLengthLocal() const = 0;

  /**
   * @brief Returns the number of nonzero entries in the longest row of the matrix.
   * @return the max length of a row
   *
   * Collective.
   */
  virtual localIndex maxRowLength() const
  {
    return MpiWrapper::max( maxRowLengthLocal(), this->comm() );
  }

  /**
   * @brief Get row length via global row index.
   * @param[in] globalRowIndex the global row index
   * @return the number of nonzero entries in the row
   */
  virtual localIndex rowLength( globalIndex const globalRowIndex ) const = 0;

  /**
   * @brief Get the row lengths of every local row.
   * @param lengths an array view to be populated with row lengths
   * @note The implementation may move the view's buffer to a different memory space.
   */
  virtual void getRowLengths( arrayView1d< localIndex > const & lengths ) const = 0;

  /**
   * @brief Get the local row lengths of every local row (number of nonzeros in local columns)
   * @param lengths an array view to be populated with row lengths
   * @note The implementation may move the view's buffer to a different memory space.
   */
  virtual void getRowLocalLengths( arrayView1d< localIndex > const & lengths ) const = 0;

  /**
   * @brief Returns a copy of the data in row @p globalRow.
   * @param[in]  globalRow  the index of global row to extract
   * @param[out] colIndices the output array of global column indices (must have a large enough size)
   * @param[out] values     the output array of values (must have a large enough size)
   */
  virtual void getRowCopy( globalIndex const globalRow,
                           arraySlice1d< globalIndex > const & colIndices,
                           arraySlice1d< real64 > const & values ) const = 0;

  /**
   * @brief Extract diagonal values into a vector.
   * @param dst the target vector, must have the same row partitioning as @p this
   */
  virtual void extractDiagonal( Vector & dst ) const = 0;

  /**
   * @brief Extract local part of the matrix using previously allocated storage.
   * @param localMat view into the local matrix to populate
   */
  virtual void extract( CRSMatrixView< real64, globalIndex > const & localMat ) const = 0;

  /**
   * @brief Extract local part of the matrix using previously allocated storage and structure.
   * @param localMat view into the local matrix to populate
   */
  virtual void extract( CRSMatrixView< real64, globalIndex const > const & localMat ) const = 0;

  /**
   * @brief Extract local part of the matrix
   * @return the local matrix
   */
  CRSMatrix< real64, globalIndex > extract() const
  {
    array1d< localIndex > rowLengths( numLocalRows() );
    getRowLengths( rowLengths.toView() );
    parallelDeviceSync();
    rowLengths.move( LvArray::MemorySpace::host );
    CRSMatrix< real64, globalIndex > localMat;
    localMat.resizeFromRowCapacities< parallelHostPolicy >( numLocalRows(), numGlobalCols(), rowLengths.data() );
    extract( localMat.toView() );
    parallelDeviceSync();
    localMat.move( hostMemorySpace );
    return localMat;
  }

  /**
   * @brief Extract block of the matrix corresponding to locally owned columns using previously allocated storage
   * @param localMat the local matrix
   * @note the column indices are shifted linearly to the local range
   */
  virtual void extractLocal( CRSMatrixView< real64, localIndex > const & localMat ) const = 0;

  /**
   * @brief Extract block of the matrix corresponding to locally owned columns
   * @return the local matrix
   * @note the column indices are shifted linearly to the local range
   */
  CRSMatrix< real64, localIndex > extractLocal() const
  {
    array1d< localIndex > rowLengths( numLocalRows() );
    getRowLocalLengths( rowLengths.toView() );
    parallelDeviceSync();
    rowLengths.move( hostMemorySpace );
    CRSMatrix< real64, localIndex > localMat;
    localMat.resizeFromRowCapacities< parallelHostPolicy >( numLocalRows(), numGlobalCols(), rowLengths.data() );
    extractLocal( localMat.toView() );
    parallelDeviceSync();
    localMat.move( hostMemorySpace );
    return localMat;
  }

  /**
   * @brief Populate a vector with row sums of @p this.
   * @param dst the target vector, must have the same row partitioning as @p this
   * @param rowSumType type of row sum operation to perform
   */
  virtual void getRowSums( Vector & dst, RowSumType const rowSumType ) const = 0;

  /**
   * @brief Returns the index of the first global row owned by that processor.
   * @return the index of the first global row owned by that processor
   */
  virtual globalIndex ilower() const = 0;

  /**
   * @brief Returns index one past the last global row owned by that processor.
   * @return the next index after last global row owned by that processor
   *
   * @note The intention is for [ilower; iupper) to be used as a half-open index range
   */
  virtual globalIndex iupper() const = 0;

  /**
   * @brief Returns the index of the first global col owned by that processor.
   * @return index of the first owned global col
   *
   * @note Matrix implementations don't physically "own" column ranges the same way
   * they do row ranges. Instead, the column range refers to the "diagonal" block of
   * columns which would correspond to the local range of entries of a vector created
   * with the same local/global size as the number of matrix columns.
   */
  virtual globalIndex jlower() const = 0;

  /**
   * @brief Returns index one past the last global col owned by that processor.
   * @return index one past the last owned global col
   *
   * @note The intention is for [jlower; jupper) to be used as a half-open index range.
   * @note Also see note for @p jlower() about the meaning of "owned" columns.
   */
  virtual globalIndex jupper() const = 0;

  /**
   * @brief Returns the infinity norm of the matrix.
   * @return the value of infinity norm
   */
  virtual real64 normInf() const = 0;

  /**
   * @brief Returns the one norm of the matrix.
   * @return the value of 1-norm
   */
  virtual real64 norm1() const = 0;

  /**
   * @brief Returns the Frobenius norm of the matrix.
   * @return the value of Frobenius norm
   */
  virtual real64 normFrobenius() const = 0;

  /**
   * @brief Returns the max norm of the matrix (the largest absolute element value).
   * @return the value of max norm
   */
  virtual real64 normMax() const = 0;

  /**
   * @brief Returns the max norm of the matrix on a subset of rows.
   * @param rowIndices global indices of rows to compute norm over
   * @return the value of max norm
   */
  virtual real64 normMax( arrayView1d< globalIndex const > const & rowIndices ) const = 0;

  /**
   * @brief Map a global row index to local row index
   * @param index the global row index
   * @return the local row index corresponding to @p index, or -1 if not a local row
   */
  virtual localIndex getLocalRowID( globalIndex const index ) const = 0;

  /**
   * @brief Map a local row index to global row index
   * @param index the local row index (between 0 and number of local rows)
   * @return the global row index corresponding to @p index
   */
  virtual globalIndex getGlobalRowID( localIndex const index ) const = 0;

  ///@}

  /**
   * @name I/O Methods
   */
  ///@{

  /**
   * @brief Print the matrix in Trilinos format to a stream.
   * @param os the output stream
   */
  virtual void print( std::ostream & os = std::cout ) const = 0;

  /**
   * @brief Write the matrix to filename in a matlab-compatible format.
   * @param filename name of the output file
   * @param format   output format
   *
   * Within octave / matlab:
   * >> load filename
   * >> M = spconvert(filename_root)
   */
  virtual void write( string const & filename,
                      LAIOutputFormat const format = LAIOutputFormat::MATRIX_MARKET ) const = 0;

  ///@}

  /**
   * @brief Stream insertion operator for all matrix types
   * @param os the output stream
   * @param matrix the matrix to be printed
   * @return reference to the output stream
   */
  friend std::ostream & operator<<( std::ostream & os, Matrix const & matrix )
  {
    matrix.print( os );
    return os;
  }

  /// Flag indicating whether the matrix is currently open for adding new entries
  bool m_closed = true;

  /// Flag indicating whether the matrix (sparsity pattern) has been assembled
  bool m_assembled = false;

  /// (optional) DofManager associated with this matrix
  DofManager const * m_dofManager{};

};

} // namespace geos

#endif //GEOS_LINEARALGEBRA_INTERFACES_MATRIXBASE_HPP_
