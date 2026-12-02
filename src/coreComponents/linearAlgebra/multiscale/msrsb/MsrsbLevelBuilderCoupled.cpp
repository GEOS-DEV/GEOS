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
 * @file MsrsbLevelBuilderCoupled.cpp
 */

#include "MsrsbLevelBuilderCoupled.hpp"

#include "linearAlgebra/interfaces/InterfaceTypes.hpp"
#include "linearAlgebra/multiscale/msrsb/MsrsbUtils.hpp"
#include "linearAlgebra/solvers/PreconditionerNull.hpp"

#include <algorithm>
#include <utility>

namespace geos
{

namespace multiscale
{

template< typename LAI >
MsrsbLevelBuilderCoupled< LAI >::MsrsbLevelBuilderCoupled( string name, LinearSolverParameters params )
  : Base( std::move( name ), std::move( params ) )
{
  GEOS_ASSERT( !m_params.block.subParams.empty() );
  for( LinearSolverParameters const * const p : m_params.block.subParams )
  {
    GEOS_ASSERT_MSG( p != nullptr, "Sub-preconditioner parameters for each block must be set by the solver" );
    string levelName = GEOS_FMT( "{}_{}", m_name, p->multiscale.label );
    m_builders.emplace_back( std::make_unique< MsrsbLevelBuilder< LAI > >( std::move( levelName ), *p ) );
    m_fields.push_back( p->multiscale.fieldName );
    GEOS_LOG_RANK_0_IF( m_params.multiscale.debugLevel >= 2, GEOS_FMT( "[MsRSB] {}: adding field {}: {}", m_name, m_fields.size(), m_fields.back() ) );
  }
  m_prolongationBlocks.resize( m_builders.size() );
  m_prolongationBlockGhostDofKeys.resize( m_builders.size() );
  m_prolongationBlockCoupledGhostDofs.resize( m_builders.size() );
  m_selectors.resize( m_builders.size() );
}

template< typename LAI >
void MsrsbLevelBuilderCoupled< LAI >::createSmoothers()
{
  auto const makeSmoother = [&]( auto const getSmoother ) -> std::unique_ptr< PreconditionerBase< LAI > >
  {
    if( m_params.multiscale.coupled.useBlockSmoother )
    {
      integer const numBlocks = m_params.block.subParams.size();
      GEOS_ERROR_IF_NE_MSG( numBlocks, 2, "Only 2 blocks are supported" );
      GEOS_ERROR_IF_NE_MSG( m_params.block.order.size(), numBlocks, "The order of blocks must be prescribed" );
      auto smoother = std::make_unique< BlockPreconditioner< LAI > >( m_params.block );
      for( integer i = 0; i < numBlocks; ++i )
      {
        LinearSolverParameters params;
        params.preconditionerType = m_params.block.subParams[i]->multiscale.smoother.type;
        geos::DofManager::SubComponent comp{ m_params.block.subParams[i]->multiscale.fieldName, { m_builders[i]->numComp(), true } };
        smoother->setupBlock( m_params.block.order[i], { comp }, getSmoother( *m_builders[i] ) );
        smoother->setProlongation( m_params.block.order[i], m_selectors[i] );

      }
      return smoother;
    }
    else
    {
      LinearSolverParameters params;
      params.preconditionerType = m_params.multiscale.smoother.type;
      return LAI::createPreconditioner( params );
    }
  };

  using PreOrPost = LinearSolverParameters::AMG::PreOrPost;
  PreOrPost const & preOrPost = m_params.multiscale.smoother.preOrPost;

  m_preSmoother = preOrPost == PreOrPost::pre || preOrPost == PreOrPost::both
                  ? makeSmoother( []( auto & b ) { return b.presmoother(); } )
                  : std::make_unique< PreconditionerNull< LAI > >();
  m_postSmoother = preOrPost == PreOrPost::post || preOrPost == PreOrPost::both
                   ? makeSmoother( []( auto & b ) { return b.postsmoother(); } )
                   : std::make_unique< PreconditionerNull< LAI > >();
}

template< typename LAI >
void MsrsbLevelBuilderCoupled< LAI >::initializeCommon( DomainPartition & domain,
                                                        MPI_Comm const & comm )
{
  // Populate the coupled multiscale DofManager
  m_dofManager.setDomain( domain );
  for( size_t i = 0; i < m_builders.size(); ++i )
  {
    m_dofManager.addField( m_fields[i], m_builders[i]->numComp(), m_builders[i]->manager() );
  }
  m_dofManager.reorderByRank();

  // Construct subproblem selectors
  for( size_t i = 0; i < m_builders.size(); ++i )
  {
    m_dofManager.makeRestrictor( m_fields[i], comm, true, m_selectors[i] );
  }

  localIndex const numLocalRows =
    std::accumulate( m_builders.begin(), m_builders.end(), localIndex{},
                     []( auto const s, auto const & b ){ return s + b->matrix().numLocalRows(); } );

  // Create a "fake" fine matrix (no data, just correct sizes/comms for use at coarse level init)
  m_matrix.createWithLocalSize( numLocalRows, numLocalRows, 0, comm );
}

template< typename LAI >
void MsrsbLevelBuilderCoupled< LAI >::initializeFineLevel( DomainPartition & domain,
                                                           geos::DofManager const & dofManager,
                                                           MPI_Comm const & comm )
{
  for( size_t i = 0; i < m_builders.size(); ++i )
  {
    m_builders[i]->initializeFineLevel( domain, dofManager, comm );
  }

  initializeCommon( domain, comm );
  createSmoothers();
}

stdUnorderedMap< globalIndex, globalIndex >
makeGhostDofMap( MeshObjectManager const & manager,
                 string const & oldDofKey,
                 string const & newDofKey )
{
  stdUnorderedMap< globalIndex, globalIndex > ghostDofMap;
  arrayView1d< globalIndex const > const oldDofNumber = manager.getReference< array1d< globalIndex > >( oldDofKey );
  arrayView1d< globalIndex const > const newDofNumber = manager.getReference< array1d< globalIndex > >( newDofKey );
  for( localIndex i = manager.numOwnedObjects(); i < manager.size(); ++i )
  {
    ghostDofMap.get_inserted( oldDofNumber[i] ) = newDofNumber[i];
  }
  return ghostDofMap;
}

namespace
{

struct MappedBlockGhostDofs
{
  array1d< globalIndex > ghostDofKeys;
  array1d< globalIndex > coupledGhostDofs;
};

MappedBlockGhostDofs mapBlockGhostDofs( stdUnorderedMap< globalIndex, globalIndex > const & ghostDofMap )
{
  MappedBlockGhostDofs result;
  stdVector< std::pair< globalIndex, globalIndex > > entries;
  entries.reserve( ghostDofMap.size() );
  for( auto const & entry : ghostDofMap )
  {
    entries.emplace_back( entry.first, entry.second );
  }
  std::sort( entries.begin(), entries.end(), []( auto const & a, auto const & b ) { return a.first < b.first; } );

  localIndex const numGhostDofs = LvArray::integerConversion< localIndex >( entries.size() );
  result.ghostDofKeys.resize( numGhostDofs );
  result.coupledGhostDofs.resize( numGhostDofs );
  for( localIndex i = 0; i < numGhostDofs; ++i )
  {
    result.ghostDofKeys[i] = entries[i].first;
    result.coupledGhostDofs[i] = entries[i].second;
  }

  return result;
}

template< typename MATRIX >
void copyBlockValues( CRSMatrix< real64, globalIndex > & block,
                      AssemblyMatrixT< MATRIX > & coupledProlongation,
                      array1d< globalIndex > & ghostDofKeys,
                      array1d< globalIndex > & coupledGhostDofs,
                      localIndex const rowOffset,
                      globalIndex const minLocalDof,
                      globalIndex const maxLocalDof,
                      globalIndex const colOffset,
                      integer const numComp )
{
  block.move( parallelDeviceMemorySpace );
  ghostDofKeys.move( parallelDeviceMemorySpace );
  coupledGhostDofs.move( parallelDeviceMemorySpace );

  auto const blockView = block.toViewConst();
  auto const prolongationView = coupledProlongation.toViewConstSizes();
  auto const ghostDofKeysView = ghostDofKeys.toViewConst();
  auto const coupledGhostDofsView = coupledGhostDofs.toViewConst();

  forAll< parallelDevicePolicy<> >( blockView.numRows(),
                                    [blockView,
                                     prolongationView,
                                     ghostDofKeysView,
                                     coupledGhostDofsView,
                                     rowOffset,
                                     minLocalDof,
                                     maxLocalDof,
                                     colOffset,
                                     numComp]
                                    GEOS_HOST_DEVICE ( localIndex const row )
  {
    auto const columns = blockView.getColumns( row );
    auto const entries = blockView.getEntries( row );
    for( localIndex k = 0; k < entries.size(); ++k )
    {
      globalIndex const col = columns[k];
      globalIndex coupledCol;
      if( minLocalDof <= col && col < maxLocalDof )
      {
        coupledCol = colOffset + col;
      }
      else
      {
        globalIndex const component = col % numComp;
        globalIndex const ghostDof = col - component;
        localIndex first = 0;
        localIndex last = ghostDofKeysView.size();
        while( first < last )
        {
          localIndex const middle = first + ( last - first ) / 2;
          if( ghostDofKeysView[middle] < ghostDof )
          {
            first = middle + 1;
          }
          else
          {
            last = middle;
          }
        }
        LVARRAY_ERROR_IF( first >= ghostDofKeysView.size() || ghostDofKeysView[first] != ghostDof,
                          "MsRSB coupled prolongation: a ghost column has no coupled index." );
        coupledCol = coupledGhostDofsView[first] + component;
      }
      prolongationView.value( row + rowOffset, coupledCol ) = entries[k];
    }
  } );
  parallelDeviceSync();
}

} // namespace

template< typename LAI >
void MsrsbLevelBuilderCoupled< LAI >::buildProlongationStructure( DofManager const & fineDofManager )
{
  GEOS_ASSERT_EQ( m_prolongationBlocks.size(), m_dofManager.numFields() );

  array1d< localIndex > rowLength( fineDofManager.numLocalDofs() );
  for( std::size_t blockId = 0; blockId < m_prolongationBlocks.size(); ++blockId )
  {
    // Backend extraction may have produced device-resident CRS buffers. The
    // structure merge below runs on the host; value updates move back to device.
    m_prolongationBlocks[blockId].move( hostMemorySpace, false );
    localIndex const rowOffset = fineDofManager.localOffset( m_fields[blockId] );
    for( localIndex localRow = 0; localRow < m_prolongationBlocks[blockId].numRows(); ++localRow )
    {
      rowLength[localRow + rowOffset] = m_prolongationBlocks[blockId].numNonZeros( localRow );
    }
  }

  SparsityPattern< globalIndex > pattern;
  pattern.resizeFromRowCapacities< parallelHostPolicy >( fineDofManager.numLocalDofs(),
                                                         m_dofManager.numGlobalDofs(),
                                                         rowLength.data() );

  for( std::size_t blockId = 0; blockId < m_prolongationBlocks.size(); ++blockId )
  {
    DofManager const & dofManager = m_builders[blockId]->dofManager();
    string const & fieldName = m_fields[blockId];
    localIndex const rowOffset = fineDofManager.localOffset( fieldName );
    stdUnorderedMap< globalIndex, globalIndex > const ghostDofMap =
      makeGhostDofMap( m_builders[blockId]->manager(), dofManager.key( fieldName ), m_dofManager.key( fieldName ) );
    MappedBlockGhostDofs mappedGhostDofs = mapBlockGhostDofs( ghostDofMap );
    m_prolongationBlockGhostDofKeys[blockId] = std::move( mappedGhostDofs.ghostDofKeys );
    m_prolongationBlockCoupledGhostDofs[blockId] = std::move( mappedGhostDofs.coupledGhostDofs );

    globalIndex const minLocalDof = dofManager.rankOffset();
    globalIndex const maxLocalDof = minLocalDof + dofManager.numLocalDofs();
    globalIndex const colOffset = m_dofManager.globalOffset( fieldName ) - dofManager.globalOffset( fieldName );
    integer const numComp = m_dofManager.numComponents( fieldName );
    auto const mapGhostCol = [numComp, &ghostDofMap]( globalIndex const col )
    {
      if( numComp == 1 )
      {
        return ghostDofMap.at( col );
      }
      auto const d = std::div( col, static_cast< globalIndex >( numComp ) );
      return ghostDofMap.at( d.quot * numComp ) + d.rem;
    };
    auto const mapColumn = [mapGhostCol, colOffset, minLocalDof, maxLocalDof]( globalIndex const col )
    {
      return ( minLocalDof <= col && col < maxLocalDof ) ? colOffset + col : mapGhostCol( col );
    };

    forAll< parallelHostPolicy >( m_prolongationBlocks[blockId].numRows(),
                                  [block = m_prolongationBlocks[blockId].toViewConst(),
                                   pattern = pattern.toView(),
                                   rowOffset,
                                   mapColumn]( localIndex const localRow )
    {
      auto const columns = block.getColumns( localRow );
      for( localIndex k = 0; k < columns.size(); ++k )
      {
        pattern.insertNonZero( localRow + rowOffset, mapColumn( columns[k] ) );
      }
    } );
  }

  m_localProlongation.bind( m_prolongation, m_dofManager.numLocalDofs(), m_matrix.comm() );
  // The prolongation blocks are filled by host loops, so device builds keep the CRS fallback here.
  m_localProlongation.template assimilate< parallelDevicePolicy<> >( std::move( pattern ), false );
  m_localProlongation.beginAssembly();

  for( std::size_t blockId = 0; blockId < m_prolongationBlocks.size(); ++blockId )
  {
    DofManager const & dofManager = m_builders[blockId]->dofManager();
    string const & fieldName = m_fields[blockId];
    localIndex const rowOffset = fineDofManager.localOffset( fieldName );
    globalIndex const minLocalDof = dofManager.rankOffset();
    globalIndex const maxLocalDof = minLocalDof + dofManager.numLocalDofs();
    globalIndex const colOffset = m_dofManager.globalOffset( fieldName ) - dofManager.globalOffset( fieldName );
    integer const numComp = m_dofManager.numComponents( fieldName );
    copyBlockValues( m_prolongationBlocks[blockId],
                     m_localProlongation,
                     m_prolongationBlockGhostDofKeys[blockId],
                     m_prolongationBlockCoupledGhostDofs[blockId],
                     rowOffset,
                     minLocalDof,
                     maxLocalDof,
                     colOffset,
                     numComp );
  }
  m_localProlongation.finishAssembly();
}

template< typename LAI >
void MsrsbLevelBuilderCoupled< LAI >::initializeCoarseLevel( LevelBuilderBase< LAI > & fineLevel,
                                                             Matrix const & fineMatrix )
{
  MsrsbLevelBuilderCoupled< LAI > & fine = dynamicCast< MsrsbLevelBuilderCoupled< LAI > & >( fineLevel );
  GEOS_ASSERT( fine.m_builders.size() == m_builders.size() );
  m_fineLevel = &fine;

  for( size_t blockId = 0; blockId < m_builders.size(); ++blockId )
  {
    Matrix fineBlock;
    fineMatrix.multiplyPtAP( fine.m_selectors[blockId], fineBlock );
    m_builders[blockId]->initializeCoarseLevel( *fine.m_builders[blockId], fineBlock );
    m_prolongationBlocks[blockId] = m_builders[blockId]->prolongation().extract();
  }

  initializeCommon( fine.dofManager().domain(), fineMatrix.comm() );
  createSmoothers();

  buildProlongationStructure( fine.dofManager() );
  m_restriction = msrsb::makeRestriction( m_params.multiscale, m_prolongation );
}

template< typename LAI >
bool MsrsbLevelBuilderCoupled< LAI >::updateProlongation( Matrix const & fineMatrix )
{
  GEOS_MARK_FUNCTION;

  // Extract diagonal blocks, update and extract sub-block prolongations
  bool update = false;
  auto const & fine = dynamicCast< MsrsbLevelBuilderCoupled< LAI > const & >( *m_fineLevel );
  array1d< integer > updateBlocks( m_builders.size() );
  for( size_t blockId = 0; blockId < m_builders.size(); ++blockId )
  {
    Matrix fineBlock;
    {
      GEOS_MARK_SCOPE( extract blocks );
      fineMatrix.multiplyPtAP( fine.m_selectors[blockId], fineBlock );
    }

    bool const updateBlock = m_builders[blockId]->updateProlongation( fineBlock );
    updateBlocks[blockId] = updateBlock ? 1 : 0;
    update = update || updateBlock;
  }

  if( update )
  {
    GEOS_MARK_SCOPE( create LAI object );
    GEOS_LOG_RANK_0_IF( m_params.multiscale.debugLevel >= 2, GEOS_FMT( "[MsRSB] {}: updating coupled prolongation", m_name ) );
    m_localProlongation.beginAssembly();
    for( size_t blockId = 0; blockId < m_builders.size(); ++blockId )
    {
      if( updateBlocks[blockId] == 0 )
      {
        continue;
      }
      GEOS_MARK_SCOPE( merge blocks );
      m_builders[blockId]->prolongation().extract( m_prolongationBlocks[blockId].toViewConstSizes() );
      DofManager const & dofManager = m_builders[blockId]->dofManager();
      string const & fieldName = m_fields[blockId];
      localIndex const rowOffset = fine.dofManager().localOffset( m_fields[blockId] );
      globalIndex const minLocalDof = dofManager.rankOffset();
      globalIndex const maxLocalDof = minLocalDof + dofManager.numLocalDofs();
      globalIndex const colOffset = m_dofManager.globalOffset( fieldName ) - dofManager.globalOffset( fieldName );
      integer const numComp = m_dofManager.numComponents( fieldName );
      copyBlockValues( m_prolongationBlocks[blockId],
                       m_localProlongation,
                       m_prolongationBlockGhostDofKeys[blockId],
                       m_prolongationBlockCoupledGhostDofs[blockId],
                       rowOffset,
                       minLocalDof,
                       maxLocalDof,
                       colOffset,
                       numComp );
    }
    m_localProlongation.finishAssembly();
  }

  if( m_params.multiscale.debugLevel >= 4 )
  {
    m_prolongation.write( GEOS_FMT( "{}_P_{}.mtx", m_name, "conv" ), LAIOutputFormat::MATRIX_MARKET );
  }

  return update;
}

template< typename LAI >
std::unique_ptr< PreconditionerBase< LAI > >
MsrsbLevelBuilderCoupled< LAI >::makeCoarseSolver() const
{
  LinearSolverParameters params = m_params;
  if( params.multiscale.coarseType == LinearSolverParameters::PreconditionerType::direct )
  {
    params.solverType = LinearSolverParameters::SolverType::direct;
    return LAI::createSolver( params );
  }
  else if( params.multiscale.coarseType == LinearSolverParameters::PreconditionerType::block )
  {
    GEOS_ERROR_IF_NE_MSG( m_builders.size(), 2, "More than 2 blocks are not supported yet" );
    auto solver = std::make_unique< BlockPreconditioner< LAI > >( params.block );
    for( integer i = 0; i < static_cast< integer >( m_builders.size() ); ++i )
    {
      geos::DofManager::SubComponent comp{ params.block.subParams[i]->multiscale.fieldName, { m_builders[i]->numComp(), true } };
      solver->setupBlock( m_params.block.order[i], { comp }, m_builders[i]->makeCoarseSolver() );
      solver->setProlongation( m_params.block.order[i], m_selectors[i] );
    }
    return solver;
  }
  else
  {
    params.preconditionerType = params.multiscale.coarseType;
    return LAI::createPreconditioner( params );
  }
}

// -----------------------
// Explicit Instantiations
// -----------------------
#ifdef GEOS_USE_TRILINOS
template class MsrsbLevelBuilderCoupled< TrilinosInterface >;
#endif

#ifdef GEOS_USE_HYPRE
template class MsrsbLevelBuilderCoupled< HypreInterface >;
#endif

#ifdef GEOS_USE_PETSC
template class MsrsbLevelBuilderCoupled< PetscInterface >;
#endif

} // namespace multiscale
} // namespace geos
