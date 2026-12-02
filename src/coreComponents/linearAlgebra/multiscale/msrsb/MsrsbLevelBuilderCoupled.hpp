/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2018-2019 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2019 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2018-2019 Total, S.A
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All right reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file MsrsbLevelBuilderCoupled.hpp
 */

#ifndef GEOS_LINEARALGEBRA_MULTISCALE_MSRSBLEVELBUILDERCOUPLED_HPP
#define GEOS_LINEARALGEBRA_MULTISCALE_MSRSBLEVELBUILDERCOUPLED_HPP

#include "MsrsbLevelBuilder.hpp"
#include "linearAlgebra/AssemblyMatrix.hpp"
#include "linearAlgebra/solvers/BlockPreconditioner.hpp"

namespace geos
{
namespace multiscale
{

/**
 * @brief MsRSB level builder for coupled problems.
 * @tparam LAI linear algebra interface type
 */
template< typename LAI >
class MsrsbLevelBuilderCoupled : public MsrsbLevelBuilderBase< LAI >
{
public:

  /// Alias for base type
  using Base = MsrsbLevelBuilderBase< LAI >;

  /// Alias for vector type
  using Vector = typename Base::Vector;

  /// Alias for matrix type
  using Matrix = typename Base::Matrix;

  /**
   * @brief Constructor.
   * @param name level name
   * @param params linear solver parameters
   */
  explicit MsrsbLevelBuilderCoupled( string name, LinearSolverParameters params );

  /**
   * @brief Initialize the finest level (level 0).
   * @param domain the physical domain object
   * @param dofManager the source DofManager
   * @param comm MPI communicator
   */
  virtual void initializeFineLevel( DomainPartition & domain,
                                    geos::DofManager const & dofManager,
                                    MPI_Comm const & comm ) override;

  /**
   * @brief Initialize a coarse level (levels 1 and above).
   * @param fineLevel the previous (fine) level
   * @param fineMatrix the previous (fine) level system matrix
   */
  virtual void initializeCoarseLevel( LevelBuilderBase< LAI > & fineLevel,
                                      Matrix const & fineMatrix ) override;

  /**
   * @brief Update current level's prolongation using a new previous level matrix
   * @param fineMatrix the previous level matrix
   * @return whether an update was actually performed (it may not be when the change is below threshold)
   */
  virtual bool updateProlongation( Matrix const & fineMatrix ) override;

  virtual std::unique_ptr< PreconditionerBase< LAI > > makeCoarseSolver() const override;

private:

  using Base::m_params;
  using Base::m_name;
  using Base::m_prolongation;
  using Base::m_restriction;
  using Base::m_matrix;
  using Base::m_dofManager;
  using Base::m_preSmoother;
  using Base::m_postSmoother;
  using Base::m_fineLevel;

  void initializeCommon( DomainPartition & domain, MPI_Comm const & comm );

  void createSmoothers();

  void buildProlongationStructure( DofManager const & fineDofManager );

  /// A field description for each sub-block
  stdVector< string > m_fields;

  /// Subproblem selector matrices at the current level
  stdVector< Matrix > m_selectors;

  /// Levels for each sub-problem
  stdVector< std::unique_ptr< MsrsbLevelBuilder< LAI > > > m_builders;

  /// Sub-problem prolongators in extracted (local) form
  stdVector< CRSMatrix< real64, globalIndex > > m_prolongationBlocks;

  /// Compact old-to-coupled maps for ghost columns in each extracted block
  stdVector< array1d< globalIndex > > m_prolongationBlockGhostDofKeys;
  stdVector< array1d< globalIndex > > m_prolongationBlockCoupledGhostDofs;

  /// Combined prolongation assembly view (stored to avoid recreating the structure)
  AssemblyMatrixT< Matrix > m_localProlongation;
};

} // namespace multiscale

} // namespace geos

#endif //GEOS_LINEARALGEBRA_MULTISCALE_MSRSBLEVELBUILDERCOUPLED_HPP
