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
 * @file SinglePhaseReservoirAndWells.cpp
 *
 */

#include "SinglePhaseReservoirAndWells.hpp"
#include "common/AssemblyMatrixView.hpp"

#include "common/TimingMacros.hpp"
#include "mesh/PerforationFields.hpp"
#include "physicsSolvers/KernelLaunchSelectors.hpp"
#include "physicsSolvers/fluidFlow/SinglePhaseFVM.hpp"
#include "physicsSolvers/fluidFlow/SinglePhaseHybridFVM.hpp"
#include "physicsSolvers/fluidFlow/wells/SinglePhaseWellFields.hpp"
#include "physicsSolvers/fluidFlow/wells/WellControls.hpp"
#include "physicsSolvers/fluidFlow/wells/kernels/SinglePhaseWellKernels.hpp"
#include "physicsSolvers/multiphysics/CoupledReservoirAndSinglePhaseWellKernels.hpp"
#include "physicsSolvers/multiphysics/SinglePhasePoromechanics.hpp"
#include "physicsSolvers/multiphysics/SinglePhasePoromechanicsConformingFractures.hpp"

namespace geos
{

using namespace dataRepository;
using namespace fields;

template< typename RESERVOIR_SOLVER >
SinglePhaseReservoirAndWells< RESERVOIR_SOLVER >::
SinglePhaseReservoirAndWells( const string & name,
                              Group * const parent )
  : Base( name, parent )
{ }

template< typename RESERVOIR_SOLVER >
SinglePhaseReservoirAndWells< RESERVOIR_SOLVER >::
~SinglePhaseReservoirAndWells() = default;

template<>
SinglePhaseBase *
SinglePhaseReservoirAndWells<>::
flowSolver() const
{
  return this->reservoirSolver();
}

template< typename POROMECHANICS_SOLVER >
SinglePhaseBase *
SinglePhaseReservoirAndWells< POROMECHANICS_SOLVER >::
flowSolver() const
{
  return this->reservoirSolver()->flowSolver();
}

template<>
void
SinglePhaseReservoirAndWells<>::
setMGRStrategy()
{
  LinearSolverParameters & linearSolverParameters = m_linearSolverParameters.get();

  if( linearSolverParameters.preconditionerType != LinearSolverParameters::PreconditionerType::mgr )
    return;

  linearSolverParameters.mgr.separateComponents = true;
  linearSolverParameters.dofsPerNode = 3;

  if( dynamic_cast< SinglePhaseHybridFVM * >( this->flowSolver() ) )
  {
    linearSolverParameters.mgr.strategy = LinearSolverParameters::MGR::StrategyType::singlePhaseReservoirHybridFVM;
  }
  else
  {
    if( isThermal() )
    {
      m_linearSolverParameters.get().mgr.strategy = LinearSolverParameters::MGR::StrategyType::thermalSinglePhaseReservoirFVM;
    }
    else
    {
      linearSolverParameters.mgr.strategy = LinearSolverParameters::MGR::StrategyType::singlePhaseReservoirFVM;
    }
  }
  GEOS_LOG_LEVEL_RANK_0( logInfo::LinearSolver,
                         GEOS_FMT( "{}: MGR strategy set to {}", getName(),
                                   EnumStrings< LinearSolverParameters::MGR::StrategyType >::toString( linearSolverParameters.mgr.strategy )));
}

template<>
void
SinglePhaseReservoirAndWells< SinglePhasePoromechanics<> >::
setMGRStrategy()
{
  LinearSolverParameters & linearSolverParameters = m_linearSolverParameters.get();

  if( linearSolverParameters.preconditionerType != LinearSolverParameters::PreconditionerType::mgr )
    return;

  linearSolverParameters.mgr.separateComponents = true;
  linearSolverParameters.dofsPerNode = 3;

  if( dynamic_cast< SinglePhaseHybridFVM * >( this->flowSolver() ) )
  {
    GEOS_ERROR( GEOS_FMT( "MGR strategy is not implemented for poromechanics {}/{}",
                          this->getName(), this->getCatalogName(), this->flowSolver()->getCatalogName()),
                getDataContext() );
  }
  else
  {
    linearSolverParameters.mgr.strategy =
      wellSolver()->isThermal()
      ? LinearSolverParameters::MGR::StrategyType::thermalSinglePhasePoromechanicsReservoirFVM
      : LinearSolverParameters::MGR::StrategyType::singlePhasePoromechanicsReservoirFVM;
  }
  GEOS_LOG_LEVEL_RANK_0( logInfo::LinearSolver,
                         GEOS_FMT( "{}: MGR strategy set to {}", this->getName(),
                                   EnumStrings< LinearSolverParameters::MGR::StrategyType >::toString( linearSolverParameters.mgr.strategy )));
}

template< typename RESERVOIR_SOLVER >
void
SinglePhaseReservoirAndWells< RESERVOIR_SOLVER >::
initializePreSubGroups()
{
  Base::initializePreSubGroups();
  SinglePhaseBase const * const flowSolver = this->flowSolver();
  Base::wellSolver()->setFlowSolverName( flowSolver->getName() );

  bool const isThermalFlow = flowSolver->getReference< integer >( SinglePhaseBase::viewKeyStruct::isThermalString() );
  bool const isThermalWell = Base::wellSolver()->template getReference< integer >( WellManager::viewKeyStruct::isThermalString() );
  GEOS_THROW_IF( isThermalFlow != isThermalWell,
                 GEOS_FMT( "{}: the input flag {} must be the same in the flow and well solvers, respectively '{}' and '{}'",
                           this->getDataContext(), SinglePhaseBase::viewKeyStruct::isThermalString(),
                           Base::reservoirSolver()->getDataContext(), Base::wellSolver()->getDataContext() ),
                 InputError, this->getDataContext(), Base::reservoirSolver()->getDataContext(), Base::wellSolver()->getDataContext() );
  DomainPartition & domain = this->template getGroupByPath< DomainPartition >( "/Problem/domain" );

  this->template forDiscretizationOnMeshTargets<>( domain.getMeshBodies(), [&] ( string const &,
                                                                                 MeshLevel & mesh,
                                                                                 string_array const & regionNames )
  {
    ElementRegionManager & elemManager = mesh.getElemManager();
    elemManager.forElementSubRegions< WellElementSubRegion >( regionNames, [&]( localIndex const,
                                                                                WellElementSubRegion const & subRegion )
    {
      WellControls & wellControls = Base::wellSolver()->getWellControls( subRegion );
      wellControls.setFlowSolverName( flowSolver->getName() );

    } );
  } );
}

template< typename RESERVOIR_SOLVER >
void
SinglePhaseReservoirAndWells< RESERVOIR_SOLVER >::
addCouplingSparsityPattern( DomainPartition const & domain,
                            DofManager const & dofManager,
                            SparsityPatternView< globalIndex > const & pattern ) const
{
  GEOS_MARK_FUNCTION;

  this->template forDiscretizationOnMeshTargets<>( domain.getMeshBodies(), [&] ( string const &,
                                                                                 MeshLevel const & mesh,
                                                                                 string_array const & regionNames )
  {
    ElementRegionManager const & elemManager = mesh.getElemManager();

    // TODO: remove this and just call PhysicsSolverBase::setupSystem when DofManager can handle the coupling

    // Populate off-diagonal sparsity between well and reservoir

    string const resDofKey  = dofManager.getKey( Base::wellSolver()->resElementDofName() );
    string const wellDofKey = dofManager.getKey( Base::wellSolver()->wellElementDofName() );
    integer isThermal = Base::wellSolver()->isThermal();

    integer const resNDOF = Base::wellSolver()->numDofPerResElement();
    integer const wellNDOF = Base::wellSolver()->numDofPerWellElement();

    ElementRegionManager::ElementViewAccessor< arrayView1d< globalIndex const > > const & resDofNumber =
      elemManager.constructArrayViewAccessor< globalIndex, 1 >( resDofKey );

    globalIndex const rankOffset = dofManager.rankOffset();
    geos::internal::kernelLaunchSelectorThermalSwitch( isThermal, [&] ( auto ISTHERMAL ) {
      integer constexpr IS_THERMAL = ISTHERMAL();
      elemManager.forElementSubRegions< WellElementSubRegion >( regionNames, [&]( localIndex const,
                                                                                  WellElementSubRegion const & subRegion )
      {
        PerforationData const * const perforationData = subRegion.getPerforationData();

        // get the well degrees of freedom and ghosting info
        arrayView1d< globalIndex const > const & wellElemDofNumber =
          subRegion.getReference< array1d< globalIndex > >( wellDofKey );

        // get the well element indices corresponding to each perforation
        arrayView1d< localIndex const > const & perfWellElemIndex =
          perforationData->getField< perforation::wellElementIndex >();

        // get the element region, subregion, index
        arrayView1d< localIndex const > const & resElementRegion =
          perforationData->getField< perforation::reservoirElementRegion >();
        arrayView1d< localIndex const > const & resElementSubRegion =
          perforationData->getField< perforation::reservoirElementSubRegion >();
        arrayView1d< localIndex const > const & resElementIndex =
          perforationData->getField< perforation::reservoirElementIndex >();

        // Insert the entries corresponding to reservoir-well perforations
        // This will fill J_WR, and J_RW
        forAll< serialPolicy >( perforationData->size(), [=] ( localIndex const iperf )
        {
          // Get the reservoir (sub)region and element indices
          localIndex const er = resElementRegion[iperf];
          localIndex const esr = resElementSubRegion[iperf];
          localIndex const ei = resElementIndex[iperf];
          localIndex const iwelem = perfWellElemIndex[iperf];

          // working arrays
          stackArray1d< globalIndex, 2+IS_THERMAL > eqnRowIndicesRes( resNDOF );
          stackArray1d< globalIndex, 2+IS_THERMAL > eqnRowIndicesWell( wellNDOF );
          stackArray1d< globalIndex, 2+IS_THERMAL > dofColIndicesRes( resNDOF );
          stackArray1d< globalIndex, 2+IS_THERMAL > dofColIndicesWell( wellNDOF );

          for( integer idof = 0; idof < resNDOF; ++idof )
          {
            eqnRowIndicesRes[idof] = resDofNumber[er][esr][ei] + idof - rankOffset;
            dofColIndicesRes[idof] = resDofNumber[er][esr][ei] + idof;
          }

          for( integer idof = 0; idof < wellNDOF; ++idof )
          {
            eqnRowIndicesWell[idof] = wellElemDofNumber[iwelem] + idof - rankOffset;
            dofColIndicesWell[idof] = wellElemDofNumber[iwelem] + idof;
          }
          for( localIndex i = 0; i < eqnRowIndicesRes.size(); ++i )
          {
            if( eqnRowIndicesRes[i] >= 0 && eqnRowIndicesRes[i] < pattern.numRows() )
            {
              for( localIndex j = 0; j < dofColIndicesWell.size(); ++j )
              {
                pattern.insertNonZero( eqnRowIndicesRes[i], dofColIndicesWell[j] );
              }
            }
          }

          for( localIndex i = 0; i < eqnRowIndicesWell.size(); ++i )
          {
            if( eqnRowIndicesWell[i] >= 0 && eqnRowIndicesWell[i] < pattern.numRows() )
            {
              for( localIndex j = 0; j < dofColIndicesRes.size(); ++j )
              {
                pattern.insertNonZero( eqnRowIndicesWell[i], dofColIndicesRes[j] );
              }
            }
          }
        } );
      } );
    } );
  } );
}

template< typename RESERVOIR_SOLVER >
void
SinglePhaseReservoirAndWells< RESERVOIR_SOLVER >::
assembleCouplingTerms( real64 const time_n,
                       real64 const dt,
                       DomainPartition const & domain,
                       DofManager const & dofManager,
                       AssemblyMatrixView const & localMatrix,
                       arrayView1d< real64 > const & localRhs )
{
  GEOS_UNUSED_VAR( time_n );
  GEOS_THROW_IF( !Base::m_isWellTransmissibilityComputed,
                 "The well transmissibility has not been computed yet",
                 geos::RuntimeError, Base::getDataContext() );

  this->template forDiscretizationOnMeshTargets<>( domain.getMeshBodies(), [&] ( string const &,
                                                                                 MeshLevel const & mesh,
                                                                                 string_array const & regionNames )
  {
    integer areWellsShut = 1;

    ElementRegionManager const & elemManager = mesh.getElemManager();
    // get the degrees of freedom
    string const wellDofKey = dofManager.getKey( Base::wellSolver()->wellElementDofName() );
    string const resDofKey = dofManager.getKey( Base::wellSolver()->resElementDofName() );
    ElementRegionManager::ElementViewAccessor< arrayView1d< globalIndex const > > const resDofNumberAccessor =
      elemManager.constructArrayViewAccessor< globalIndex, 1 >( resDofKey );
    ElementRegionManager::ElementViewConst< arrayView1d< globalIndex const > > const resDofNumber =
      resDofNumberAccessor.toNestedViewConst();

    // loop over the wells
    elemManager.forElementSubRegions< WellElementSubRegion >( regionNames, [&]( localIndex const,
                                                                                WellElementSubRegion const & subRegion )
    {

      PerforationData const * const perforationData = subRegion.getPerforationData();

      WellControls const & wellControls = Base::wellSolver()->getWellControls( subRegion );
      if( !wellControls.isWellOpen( ) )
      {
        return;
      }
      bool const isProducer = wellControls.isProducer();
      areWellsShut = 0;

      if( Base::wellSolver()->isThermal() )
      {
        coupledReservoirAndSinglePhaseWellKernels::
          ThermalSinglePhaseFluxKernelFactory::
          createAndLaunch< parallelDevicePolicy<> >( isProducer,
                                                     dt,
                                                     dofManager.rankOffset(),
                                                     wellDofKey,
                                                     resDofNumber,
                                                     subRegion,
                                                     perforationData,
                                                     localMatrix,
                                                     localRhs );
      }
      else
      {
        coupledReservoirAndSinglePhaseWellKernels::
          IsothermalSinglePhaseFluxKernelFactory::
          createAndLaunch< parallelDevicePolicy<> >( dt,
                                                     dofManager.rankOffset(),
                                                     wellDofKey,

                                                     resDofNumber,
                                                     subRegion,
                                                     perforationData,
                                                     localMatrix,
                                                     localRhs );
      }
    } );

    // update dynamically the MGR recipe to optimize the linear solve if all wells are shut
    areWellsShut = MpiWrapper::min( areWellsShut );
    m_linearSolverParameters.get().mgr.areWellsShut = areWellsShut;


  } );

}

template class SinglePhaseReservoirAndWells<>;
template class SinglePhaseReservoirAndWells< SinglePhasePoromechanics<> >;
template class SinglePhaseReservoirAndWells< SinglePhasePoromechanicsConformingFractures<> >;

namespace
{
typedef SinglePhaseReservoirAndWells<> SinglePhaseFlowAndWells;
REGISTER_CATALOG_ENTRY( PhysicsSolverBase, SinglePhaseFlowAndWells, string const &, Group * const )
typedef SinglePhaseReservoirAndWells< SinglePhasePoromechanics<> > SinglePhasePoromechanicsAndWells;
REGISTER_CATALOG_ENTRY( PhysicsSolverBase, SinglePhasePoromechanicsAndWells, string const &, Group * const )
typedef SinglePhaseReservoirAndWells< SinglePhasePoromechanicsConformingFractures<> > SinglePhasePoromechanicsConformingFracturesAndWells;
REGISTER_CATALOG_ENTRY( PhysicsSolverBase, SinglePhasePoromechanicsConformingFracturesAndWells, string const &, Group * const )
}

} /* namespace geos */
