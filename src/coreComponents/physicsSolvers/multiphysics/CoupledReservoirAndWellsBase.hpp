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
 * @file CoupledReservoirAndWellsBase.hpp
 *
 */

#ifndef GEOS_PHYSICSSOLVERS_MULTIPHYSICS_COUPLEDRESERVOIRANDWELLSBASE_HPP_
#define GEOS_PHYSICSSOLVERS_MULTIPHYSICS_COUPLEDRESERVOIRANDWELLSBASE_HPP_

#include "common/AssemblyMatrixView.hpp"
#include "linearAlgebra/AssemblyMatrix.hpp"
#include "physicsSolvers/multiphysics/CoupledSolver.hpp"
#include "linearAlgebra/utilities/SparsityPatternUtilities.hpp"

#include "common/TimingMacros.hpp"
#include "constitutive/permeability/PermeabilityFields.hpp"
#include "constitutive/permeability/PermeabilityBase.hpp"
#include "mesh/PerforationFields.hpp"
#include "mesh/DomainPartition.hpp"
#include "physicsSolvers/fluidFlow/wells/WellControls.hpp"
#include "physicsSolvers/fluidFlow/wells/WellManager.hpp"

namespace geos
{

namespace coupledReservoirAndWellsInternal
{
/**
 * @brief Utility function for the implementation details of addCouplingNumZeros
 * @param solver the coupled solver
 * @param domain the physical domain object
 * @param dofManager degree-of-freedom manager associated with the linear system
 * @param rowLengths the row-by-row length
 * @param resNumDof number of reservoir element dofs
 * @param wellNumDof number of well element dofs
 * @param resElemDofName name of the reservoir element dofs
 * @param wellElemDofName name of the well element dofs
 */
void
addCouplingNumNonzeros( PhysicsSolverBase const * const solver,
                        DomainPartition & domain,
                        DofManager & dofManager,
                        arrayView1d< localIndex > const & rowLengths,
                        integer const resNumDof,
                        integer const wellNumDof,
                        string const & resElemDofName,
                        string const & wellElemDofName );

/**
 * @brief Validate the well perforations ensuring that each perforation is located in a reservoir region that is also
 * targetted by the solver
 * @param reservoirSolver the reservoir solver
 * @param wellSolver the well solver
 * @param domain the physical domain object
 */
bool validateWellPerforations( PhysicsSolverBase const * const reservoirSolver,
                               WellManager const * const wellSolver,
                               DomainPartition const & domain );

}

template< typename RESERVOIR_SOLVER, typename WELL_SOLVER >
class CoupledReservoirAndWellsBase : public CoupledSolver< RESERVOIR_SOLVER, WELL_SOLVER >
{
public:

  using Base = CoupledSolver< RESERVOIR_SOLVER, WELL_SOLVER >;
  using Base::m_solvers;
  using Base::m_names;
  using Base::m_dofManager;
  using Base::m_localMatrix;
  using Base::m_rhs;
  using Base::m_solution;

  enum class SolverType : integer
  {
    Reservoir = 0,
    Well = 1
  };

  /// String used to form the solverName used to register solvers in CoupledSolver
  static string coupledSolverAttributePrefix() { return "reservoirAndWells"; }

  /**
   * @brief main constructor for ManagedGroup Objects
   * @param name the name of this instantiation of ManagedGroup in the repository
   * @param parent the parent group of this instantiation of ManagedGroup
   */
  CoupledReservoirAndWellsBase ( const string & name,
                                 dataRepository::Group * const parent )
    : Base( name, parent ),
    m_isWellTransmissibilityComputed( false )
  {
    this->template getWrapper< string >( Base::viewKeyStruct::discretizationString() ).
      setInputFlag( dataRepository::InputFlags::FALSE );
  }

  /**
   * @defgroup Solver Interface Functions
   *
   * These functions provide the primary interface that is required for derived classes
   */
  /**@{*/

  virtual void setSparsityPattern( DomainPartition & domain,
                                   DofManager & dofManager,
                                   AssemblyMatrix & localMatrix,
                                   SparsityPattern< globalIndex > & pattern ) override
  {
    // Set the reservoir sparsity pattern without reservoir-well coupling
    SparsityPattern< globalIndex > patternDiag;
    {
      GEOS_MARK_SCOPE( reservoirSparsity );
      reservoirSolver()->setSparsityPattern( domain, dofManager, localMatrix, patternDiag );
    }

    // Get the original row lengths (diagonal blocks only)
    array1d< localIndex > rowLengths( patternDiag.numRows());
    {
      GEOS_MARK_SCOPE( wellRowLengths );
      for( localIndex localRow = 0; localRow < patternDiag.numRows(); ++localRow )
      {
        rowLengths[localRow] = patternDiag.numNonZeros( localRow );
      }

      // Add the number of nonzeros induced by coupling on perforations
      addCouplingNumNonzeros( domain, dofManager, rowLengths.toView());
    }

    // Create a new pattern with enough capacity for coupled matrix
    {
      GEOS_MARK_SCOPE( wellPatternResize );
      pattern.resizeFromRowCapacities< parallelHostPolicy >( patternDiag.numRows(), patternDiag.numColumns(), rowLengths.data());
    }

    // Copy the original nonzeros
    {
      GEOS_MARK_SCOPE( wellPatternCopy );
      appendSparsityPattern( pattern, patternDiag );
    }

    // Add the nonzeros from coupling
    {
      GEOS_MARK_SCOPE( wellCouplingPattern );
      addCouplingSparsityPattern( domain, dofManager, pattern.toView());
    }
  }

  /// The couplings between the reservoir cells and the wells.
  virtual typename Base::ExtraSparsityEntries
  extraSparsityEntries( DomainPartition & domain,
                        DofManager & dofManager ) override
  {
    typename Base::ExtraSparsityEntries wells;
    wells.count = [&domain, &dofManager, this]( arrayView1d< localIndex > const & rowLengths )
    {
      addCouplingNumNonzeros( domain, dofManager, rowLengths );
    };
    wells.fill = [&domain, &dofManager, this]( SparsityPatternView< globalIndex > const & view )
    {
      addCouplingSparsityPattern( domain, dofManager, view );
    };
    return wells;
  }

  /// The reservoir solver builds its pattern on the device, and the well couplings are merged in.
  virtual bool setSparsityPatternOnDevice( DomainPartition & domain,
                                           DofManager & dofManager,
                                           AssemblyMatrix & localMatrix,
                                           DeviceSparsityPattern & pattern,
                                           typename Base::ExtraSparsityEntries const & extra = {} ) override
  {
    // The extra entries of the caller, if any, come first. The well couplings come last.
    typename Base::ExtraSparsityEntries const wells = extraSparsityEntries( domain, dofManager );
    typename Base::ExtraSparsityEntries all;
    all.count = [&extra, &wells]( arrayView1d< localIndex > const & rowLengths )
    {
      if( extra.count )
      {
        extra.count( rowLengths );
      }
      wells.count( rowLengths );
    };
    all.fill = [&extra, &wells]( SparsityPatternView< globalIndex > const & view )
    {
      if( extra.fill )
      {
        extra.fill( view );
      }
      wells.fill( view );
    };
    return reservoirSolver()->setSparsityPatternOnDevice( domain, dofManager, localMatrix, pattern, all );
  }

  /**@}*/

  /**
   * @brief accessor for the pointer to the reservoir solver
   * @return a pointer to the reservoir solver
   */
  RESERVOIR_SOLVER *
  reservoirSolver() const { return std::get< toUnderlying( SolverType::Reservoir ) >( m_solvers ); }

  /**
   * @brief accessor for the pointer to the well solver
   * @return a pointer to the well solver
   */
  WELL_SOLVER *
  wellSolver() const { return std::get< toUnderlying( SolverType::Well ) >( m_solvers ); }

  virtual void
  initializePostInitialConditionsPreSubGroups() override
  {
    Base::initializePostInitialConditionsPreSubGroups( );

    DomainPartition & domain = this->template getGroupByPath< DomainPartition >( "/Problem/domain" );

    // Validate well perforations: Ensure that each perforation is in a region targeted by the solver
    if( !validateWellPerforations( domain ))
    {
      GEOS_ERROR( GEOS_FMT( "{}: well perforations validation failed, bad perforations found", this->getName()));
    }
  }

  virtual void
  postInputInitialization() override
  {
    Base::postInputInitialization();

    // assume that reservoir solver discretization is the primary one
    this->m_discretizationName = reservoirSolver()->getDiscretizationName();

    setMGRStrategy();
  }

  virtual void
  implicitStepSetup( real64 const & time_n,
                     real64 const & dt,
                     DomainPartition & domain ) override
  {
    Base::implicitStepSetup( time_n, dt, domain );

    // we delay the computation of the transmissibility until the last minute
    // because we want to make sure that the permeability has been updated (in the flow solver)
    // this is necessary for some permeability models (like Karman-Kozeny) that do not use the imported permeability
    // ultimately, we may want to use this mechanism to update the well transmissibility at each time step (if needed)
    if( !m_isWellTransmissibilityComputed )
    {
      computeWellTransmissibility( domain );
      m_isWellTransmissibilityComputed = true;
    }
  }

  void initializeState( DomainPartition & domain ) const { return reservoirSolver()->initializeState( domain ); }

  void
  assembleFluxTerms( real64 const dt,
                     DomainPartition const & domain,
                     DofManager const & dofManager,
                     AssemblyMatrixView const & localMatrix,
                     arrayView1d< real64 > const & localRhs ) const
  { reservoirSolver()->assembleFluxTerms( dt, domain, dofManager, localMatrix, localRhs );  }

  void
  assembleStabilizedFluxTerms( real64 const dt,
                               DomainPartition const & domain,
                               DofManager const & dofManager,
                               AssemblyMatrixView const & localMatrix,
                               arrayView1d< real64 > const & localRhs ) const
  { reservoirSolver()->assembleStabilizedFluxTerms( dt, domain, dofManager, localMatrix, localRhs );  }

  real64 updateFluidState( ElementSubRegionBase & subRegion ) const
  { return reservoirSolver()->updateFluidState( subRegion ); }

  template< typename ELEMENT_SUB_REGION >
  void updatePorosityAndPermeability( ELEMENT_SUB_REGION & subRegion ) const
  { reservoirSolver()->updatePorosityAndPermeability( subRegion ); }

  void updateSolidInternalEnergyModel( ObjectManagerBase & dataGroup ) const
  { reservoirSolver()->updateSolidInternalEnergyModel( dataGroup ); }

  integer & isThermal() { return reservoirSolver()->isThermal(); }

  void enableJumpStabilization()
  { reservoirSolver()->enableJumpStabilization(); }

  void enableFixedStressPoromechanicsUpdate()
  { reservoirSolver()->enableFixedStressPoromechanicsUpdate(); }

  void setKeepVariablesConstantDuringInitStep( bool const keepVariablesConstantDuringInitStep )
  {
    reservoirSolver()->setKeepVariablesConstantDuringInitStep( keepVariablesConstantDuringInitStep );
    wellSolver()->setKeepVariablesConstantDuringInitStep( keepVariablesConstantDuringInitStep );
  }

  virtual void saveSequentialIterationState( DomainPartition & domain ) override
  { reservoirSolver()->saveSequentialIterationState( domain ); }

protected:

  /**
   * @Brief loop over perforations and increase Jacobian matrix row lengths for reservoir and well elements accordingly
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the row-by-row length
   */
  void
  addCouplingNumNonzeros( DomainPartition & domain,
                          DofManager & dofManager,
                          arrayView1d< localIndex > const & rowLengths ) const
  {
    coupledReservoirAndWellsInternal::
      addCouplingNumNonzeros( this,
                              domain,
                              dofManager,
                              rowLengths,
                              wellSolver()->numDofPerResElement(),
                              wellSolver()->numDofPerWellElement(),
                              wellSolver()->resElementDofName(),
                              wellSolver()->wellElementDofName() );
  }

  /**
   * @Brief add the sparsity pattern induced by the perforations
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param pattern the sparsity pattern
   */
  virtual void
  addCouplingSparsityPattern( DomainPartition const & domain,
                              DofManager const & dofManager,
                              SparsityPatternView< globalIndex > const & pattern ) const = 0;

  virtual void setMGRStrategy()
  {
    if( this->m_linearSolverParameters.get().preconditionerType == LinearSolverParameters::PreconditionerType::mgr )
      GEOS_ERROR( GEOS_FMT( "{}: MGR strategy is not implemented for {}", this->getName(), this->getCatalogName()));
  }

  /// Flag to determine whether the well transmissibility needs to be computed
  bool m_isWellTransmissibilityComputed;

private:

  /**
   * @brief Validate the well perforations ensuring that each perforation is located in a reservoir region that is also
   * targeted by the solver
   * @param domain the physical domain object
   */
  bool validateWellPerforations( DomainPartition const & domain ) const
  {
    return coupledReservoirAndWellsInternal::validateWellPerforations( reservoirSolver(), wellSolver(), domain );
  }

  /**
   * @brief Compute the transmissibility at all the perforations
   * @param domain the physical domain object
   */
  void computeWellTransmissibility( DomainPartition & domain ) const
  {
    this->template forDiscretizationOnMeshTargets<>( domain.getMeshBodies(), [&] ( string const &,
                                                                                   MeshLevel & meshLevel,
                                                                                   string_array const & regionNames )
    {
      ElementRegionManager & elemManager = meshLevel.getElemManager();

      ElementRegionManager::ElementViewAccessor< arrayView2d< real64 > > const elemCenter =
        elemManager.constructViewAccessor< array2d< real64 >, arrayView2d< real64 > >( ElementSubRegionBase::viewKeyStruct::elementCenterString() );

      // loop over the wells
      elemManager.forElementSubRegions< WellElementSubRegion >( regionNames, [&]( localIndex const,
                                                                                  WellElementSubRegion & subRegion )
      {
        array1d< array1d< arrayView3d< real64 const > > > const permeability =
          elemManager.constructMaterialFieldAccessor< constitutive::PermeabilityBase,
                                                      fields::permeability::permeability >();

        PerforationData & perforationData = *subRegion.getPerforationData();
        WellControls const & wellControls = wellSolver()->getWellControls( subRegion );

        // compute the Peaceman index (if not read from XML)
        perforationData.computeWellTransmissibility( meshLevel, subRegion, permeability );

        // if the log level is 1, we output the value of the transmissibilities
        if( wellControls.getLogLevel() >= 2 )
        {
          arrayView2d< real64 const > const perfLocation =
            perforationData.getField< fields::perforation::location >();
          arrayView1d< real64 const > const perfTrans =
            perforationData.getField< fields::perforation::wellTransmissibility >();

          // get the element region, subregion, index
          arrayView1d< localIndex const > const resElemRegion =
            perforationData.getField< fields::perforation::reservoirElementRegion >();
          arrayView1d< localIndex const > const resElemSubRegion =
            perforationData.getField< fields::perforation::reservoirElementSubRegion >();
          arrayView1d< localIndex const > const resElemIndex =
            perforationData.getField< fields::perforation::reservoirElementIndex >();

          GEOS_UNUSED_VAR( perfLocation ); // unused if geos_error_if is nulld
          GEOS_UNUSED_VAR( perfTrans ); // unused if geos_error_if is nulld
          GEOS_UNUSED_VAR( resElemRegion ); // unused if geos_error_if is nulld
          GEOS_UNUSED_VAR( resElemSubRegion ); // unused if geos_error_if is nulld
          GEOS_UNUSED_VAR( resElemIndex ); // unused if geos_error_if is nulld

          forAll< serialPolicy >( perforationData.size(), [=, this] ( localIndex const iperf )
          {
            GEOS_UNUSED_VAR( iperf ); // unused if geos_error_if is nulld
            GEOS_LOG_RANK( GEOS_FMT( "{}: perforation at ({},{},{}), perforated element center = ({},{},{}), transmissibility = {} [{}]",
                                     this->getName(), perfLocation[iperf][0], perfLocation[iperf][1], perfLocation[iperf][2],
                                     elemCenter[resElemRegion[iperf]][resElemSubRegion[iperf]][resElemIndex[iperf]][0],
                                     elemCenter[resElemRegion[iperf]][resElemSubRegion[iperf]][resElemIndex[iperf]][1],
                                     elemCenter[resElemRegion[iperf]][resElemSubRegion[iperf]][resElemIndex[iperf]][2],
                                     perfTrans[iperf], getSymbol( units::Transmissibility ) ) );
          } );
        }
      } );
    } );
  }

};


} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_MULTIPHYSICS_COUPLEDRESERVOIRANDWELLSBASE_HPP_ */
