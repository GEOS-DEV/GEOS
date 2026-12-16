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
 * @file PoromechanicsConformingFractures.hpp
 * @brief Common base of the poromechanics solvers with conforming fractures (contact on fracture surface elements).
 */

#ifndef GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSCONFORMINGFRACTURES_HPP_
#define GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSCONFORMINGFRACTURES_HPP_

#include "common/logger/Logger.hpp"
#include "physicsSolvers/fluidFlow/SinglePhaseBase.hpp"
#include "physicsSolvers/multiphysics/SinglePhaseReservoirAndWells.hpp"
#include "physicsSolvers/solidMechanics/contact/SolidMechanicsLagrangeContact.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"
#include "physicsSolvers/solidMechanics/SolidMechanicsFields.hpp"
#include "physicsSolvers/fluidFlow/FlowSolverBase.hpp"
#include "physicsSolvers/fluidFlow/FlowSolverBaseFields.hpp"
#include "physicsSolvers/fluidFlow/SinglePhaseBaseFields.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"
#include "physicsSolvers/multiphysics/poromechanicsKernels/SinglePhasePoromechanicsFractures.hpp"
#include "physicsSolvers/multiphysics/PoromechanicsSolver.hpp"
#include "constitutive/solid/CoupledSolidBase.hpp"
#include "constitutive/contact/HydraulicApertureBase.hpp"
#include "constitutive/contact/HydraulicApertureRelationSelector.hpp"
#include "finiteVolume/FluxApproximationBase.hpp"
#include "finiteVolume/FaceElementToCellStencil.hpp"
#include "common/DataTypes.hpp"
#include "mesh/DomainPartition.hpp"
#include "linearAlgebra/utilities/SparsityPatternUtilities.hpp"

namespace geos
{

/**
 * @class PoromechanicsConformingFractures
 * @brief Base class of the poromechanics solvers with conforming fractures.
 * @tparam POROMECHANICS_BASE the bulk poromechanics solver template (single phase or multiphase)
 * @tparam FLOW_SOLVER the flow solver type
 * @tparam CONTACT_SOLVER the contact mechanics solver type (Lagrange multipliers, with or without face bubbles, or ALM)
 *
 * Couples the flow in the matrix and in the fracture elements with the contact mechanics: the fracture pressure
 * loads the fracture faces, and the displacement jump sets the fracture aperture, the hydraulic aperture, the
 * fracture permeability and hence the fracture transmissibilities.
 *
 * Conventions (shared with the contact solvers): the local frame of a fracture element has the normal as
 * component 0 (column 0 of the rotation matrix) and the two tangential directions as components 1 and 2; the
 * normal jump gN is positive in opening and the normal traction tN is negative in compression.
 *
 * Fracture pressure on the faces (total versus effective traction). The fracture pressure p is not part of the
 * contact traction unknown: it is added to the mechanics residual as a separate force on the two faces of each
 * fracture element, in assembleForceResidualDerivativeWrtPressure. The contribution is
 *   R_u += p * d( area * gN )/du,
 * i.e. the work of the pressure on the opening: on face 0 the nodal force is -p * nodalArea * n and on face 1
 * it is +p * nodalArea * n, so the pressure pushes the faces apart. Its Jacobian block is dR_u/dp = d( area * gN )/du.
 *  - Lagrange multiplier contact (no face bubbles): n is the normalized difference of the two face normals
 *    (Nbar = normalize( n_face0 - n_face1 )) and the nodal areas weight each node; the same assembly is used by
 *    the single-phase and multiphase solvers (the multiphase one uses the element pressure field, without
 *    capillary pressure).
 *  - Augmented Lagrangian contact (face bubbles): n is column 0 of the rotation matrix, and the force is
 *    p * transpose( Atu ) * n on the nodes and p * transpose( Atb ) * n on the face bubbles, Atu and Atb being the
 *    jump operators of the contact kernels (poromechanicsALMKernels::AssembleForceResidualDerivativeWrtPressure).
 *
 * The total normal stress on a fracture face is therefore tN - p: the contact traction tN carries the effective
 * (Terzaghi) part only, and the friction law sees the effective normal traction. By contrast, the one-way coupled
 * solver adds p to the stored normal traction after the mechanics solve (OneWayCoupledFractureFlowContactMechanics).
 */
template< template< typename, typename > class POROMECHANICS_BASE, typename FLOW_SOLVER = SinglePhaseBase, typename CONTACT_SOLVER = SolidMechanicsLagrangeContact >
class PoromechanicsConformingFractures : public POROMECHANICS_BASE< FLOW_SOLVER, CONTACT_SOLVER >
{
public:
  /// Alias for the base class
  using Base = POROMECHANICS_BASE< FLOW_SOLVER, CONTACT_SOLVER >;

  /// True when the flow is single phase (with or without wells)
  static constexpr bool isSinglePhaseFlow = std::is_base_of_v< SinglePhaseBase, FLOW_SOLVER > ||
                                            std::is_same_v< FLOW_SOLVER, SinglePhaseReservoirAndWells<> >;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver
   * @param parent the parent group of this instantiation of the solver
   */
  PoromechanicsConformingFractures( const string & name,
                                    dataRepository::Group * const parent )
    : Base( name, parent )
  {}

  /**
   * @brief Add the bulk poromechanics couplings, plus the fracture pressure coupling with the traction
   *        (or with the face bubble displacements when the contact solver has face bubbles).
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   */
  virtual void setupCoupling( DomainPartition const & domain,
                              DofManager & dofManager ) const override
  {
    /// We need to add 2 coupling terms:
    // 1. Poromechanical coupling in the bulk (p<->disp)
    Base::setupCoupling( domain, dofManager );

    if constexpr (CONTACT_SOLVER::hasFaceBubbles) {
      // 2. Pressure - bubble displacement coupling in the fracture
      dofManager.addCoupling( this->getFlowDofKey(),
                              fields::contact::totalBubbleDisplacement::key(),
                              DofManager::Connector::Elem );
    }
    else
    {
      // 2. Traction - pressure coupling in the fracture
      dofManager.addCoupling( this->getFlowDofKey(),
                              fields::contact::traction::key(),
                              DofManager::Connector::Elem );
    }
  }

  /**
   * @brief Build the sparsity pattern of the coupled system: the flow pattern (and the mechanics pattern with
   *        face bubbles), plus the nonzeros of the fracture flux, fracture-matrix and bubble couplings.
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param pattern the sparsity pattern to fill
   */
  virtual void setSparsityPattern( DomainPartition & domain,
                                   DofManager & dofManager,
                                   CRSMatrix< real64, globalIndex > & localMatrix,
                                   SparsityPattern< globalIndex > & pattern ) override
  {
    // start with the flow solver sparsity pattern (it could be reservoir + wells)
    SparsityPattern< globalIndex > patternOriginal;
    this->flowSolver()->setSparsityPattern( domain, dofManager, localMatrix, patternOriginal );

    SparsityPattern< globalIndex > mechanicsPattern;
    if constexpr (CONTACT_SOLVER::hasFaceBubbles) {
      this->solidMechanicsSolver()->setSparsityPattern( domain, dofManager, localMatrix, mechanicsPattern );
    }

    // Get the original row lengths (diagonal blocks only)
    array1d< localIndex > rowLengths( patternOriginal.numRows());
    for( localIndex localRow = 0; localRow < patternOriginal.numRows(); ++localRow )
    {
      rowLengths[localRow] = patternOriginal.numNonZeros( localRow );
      if constexpr ( CONTACT_SOLVER::hasFaceBubbles )
      {
        //compute overlap to have the exact size
        auto const flowCols = patternOriginal.getColumns( localRow );
        auto const mechCols = mechanicsPattern.getColumns( localRow );
        localIndex i = 0, j = 0, numUnion = 0;
        while( i < flowCols.size() && j < mechCols.size() )
        {
          if( flowCols[i] < mechCols[j] ) { ++i; }
          else if( mechCols[j] < flowCols[i] ) { ++j; }
          else { ++i; ++j; }
          ++numUnion;
        }
        rowLengths[localRow] = numUnion + ( flowCols.size() - i ) + ( mechCols.size() - j );
      }
    }

    // Add the number of nonzeros induced by coupling
    //displacement (and opt. bubble) to flow coupling
    addTransmissibilityCouplingNNZ( domain, dofManager, rowLengths.toView());
    addFractureMatrixCouplingNNZ( domain, dofManager, rowLengths.toView() );
    if constexpr (CONTACT_SOLVER::hasFaceBubbles) {
      // fracture pressure to bubble, and matrix cell flow to/from bubble couplings
      addPressureForceCouplingNNZ( domain, dofManager, rowLengths.toView() );
      addMatrixTemperaturePressureBubbleCouplingNNZ( domain, dofManager, rowLengths.toView() );
    }


    // Create a new pattern with enough capacity for coupled matrix
    pattern.resizeFromRowCapacities< parallelHostPolicy >( patternOriginal.numRows(),
                                                           patternOriginal.numColumns(),
                                                           rowLengths.data());

    // Copy the original nonzeros
    appendSparsityPattern( pattern, patternOriginal );
    //ALM appendSparsityPattern( pattern, flowPattern );
    if constexpr (CONTACT_SOLVER::hasFaceBubbles) {
      appendSparsityPattern( pattern, mechanicsPattern );
    }

    // Add the nonzeros from coupling
    //displacement (and opt. bubble) to flow coupling
    addTransmissibilityCouplingPattern( domain, dofManager, pattern.toView());
    addFractureMatrixCouplingPattern( domain, dofManager, pattern.toView() );
    if constexpr (CONTACT_SOLVER::hasFaceBubbles) {
      addPressureForceCouplingPattern( domain, dofManager, pattern.toView() );
      addMatrixTemperaturePressureBubbleCouplingPattern( domain, dofManager, pattern.toView() );
    }

    setUpDerivativeFluxResidual_dNormalJump( domain );
  }

  /**
   * @brief Add the nnz of the fracture pressure columns in the face bubble rows (face bubbles only)
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the nnz in each row
   */
  void addPressureForceCouplingNNZ( DomainPartition const & domain,
                                    DofManager const & dofManager,
                                    arrayView1d< localIndex > const & rowLengths ) const
  {
    GEOS_MARK_FUNCTION;

    integer const numComp = this->flowSolver()->numFluidComponents();

    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & )
    {
      FaceManager const & faceManager = mesh.getFaceManager();
      ElementRegionManager const & elemManager = mesh.getElemManager();

      string const bubbleDofKey = dofManager.getKey( fields::contact::totalBubbleDisplacement::key() );

      arrayView1d< globalIndex const > const &
      bubbleDofNumber = faceManager.getReference< globalIndex_array >( bubbleDofKey );

      globalIndex const rankOffset = dofManager.rankOffset();

      string const & fractureRegionName = this->solidMechanicsSolver()->getUniqueFractureRegionName();
      SurfaceElementRegion const & fractureRegion =
        elemManager.getRegion< SurfaceElementRegion >( fractureRegionName );
      FaceElementSubRegion const & fractureSubRegion =
        fractureRegion.getUniqueSubRegion< FaceElementSubRegion >();

      arrayView2d< localIndex const > const elem2dToFaces = fractureSubRegion.faceList().toViewConst();

      // For each fracture element, add NNZ for (displacement_row, pressure_col) and (bubble_row, pressure_col)
      forAll< serialPolicy >( fractureSubRegion.size(), [=, &rowLengths] ( localIndex const kfe )
      {
        // For bubble DOFs: add 1 pressure column per bubble DOF row
        for( localIndex kf = 0; kf < 2; ++kf )
        {
          localIndex const faceIndex = elem2dToFaces[kfe][kf];
          for( localIndex i = 0; i < 3; ++i )
          {
            globalIndex const rowNumber = bubbleDofNumber[faceIndex] + i - rankOffset;
            if( rowNumber >= 0 && rowNumber < rowLengths.size() )
            {
              rowLengths[rowNumber] += numComp; // One pressure column
            }
          }
        }
      } );
    } );
  }

  /**
   * @brief Add the fracture pressure columns to the face bubble rows of the sparsity pattern (face bubbles only)
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param pattern the sparsity pattern
   */
  void addPressureForceCouplingPattern( DomainPartition const & domain,
                                        DofManager const & dofManager,
                                        SparsityPatternView< globalIndex > const & pattern ) const
  {
    GEOS_MARK_FUNCTION;

    integer const numComp = this->flowSolver()->numFluidComponents();

    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & )
    {
      FaceManager const & faceManager = mesh.getFaceManager();
      ElementRegionManager const & elemManager = mesh.getElemManager();

      string const bubbleDofKey = dofManager.getKey( fields::contact::totalBubbleDisplacement::key() );
      string const flowDofKey = dofManager.getKey( this->getFlowDofKey() );

      arrayView1d< globalIndex const > const &
      bubbleDofNumber = faceManager.getReference< globalIndex_array >( bubbleDofKey );

      globalIndex const rankOffset = dofManager.rankOffset();

      string const & fractureRegionName = this->solidMechanicsSolver()->getUniqueFractureRegionName();
      SurfaceElementRegion const & fractureRegion =
        elemManager.getRegion< SurfaceElementRegion >( fractureRegionName );
      FaceElementSubRegion const & fractureSubRegion =
        fractureRegion.getUniqueSubRegion< FaceElementSubRegion >();

      arrayView2d< localIndex const > const elem2dToFaces = fractureSubRegion.faceList().toViewConst();
      arrayView1d< globalIndex const > const &
      flowDofNumber = fractureSubRegion.getReference< globalIndex_array >( flowDofKey );

      // For each fracture element, add pattern for (displacement_row, pressure_col) and (bubble_row, pressure_col)
      forAll< serialPolicy >( fractureSubRegion.size(), [=] ( localIndex const kfe )
      {
        globalIndex const pressureColIndex = flowDofNumber[kfe];

        // For bubble DOFs
        for( localIndex kf = 0; kf < 2; ++kf )
        {
          localIndex const faceIndex = elem2dToFaces[kfe][kf];
          for( localIndex i = 0; i < 3; ++i )
          {
            globalIndex const rowIndex = bubbleDofNumber[faceIndex] + i - rankOffset;
            if( rowIndex >= 0 && rowIndex < pattern.numRows() )
            {
              for( integer ic = 0; ic < numComp; ++ic )
                pattern.insertNonZero( rowIndex, pressureColIndex + ic );
            }
          }
        }
      } );
    } );
  }

  /**
   * @brief Add the nnz of the couplings between the matrix cell flow DOFs (pressure, and temperature when thermal)
   *        and the face bubble DOFs of the cell faces, in both directions (face bubbles only)
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the nnz in each row
   */
  void addMatrixTemperaturePressureBubbleCouplingNNZ( DomainPartition const & domain,
                                                      DofManager const & dofManager,
                                                      arrayView1d< localIndex > const & rowLengths ) const
  {
    GEOS_MARK_FUNCTION;

    integer const numCoupledFlowDofs = numCoupledFlowDofsPerElem();
    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & regionNames )
    {
      FaceManager const & faceManager = mesh.getFaceManager();
      ElementRegionManager const & elemManager = mesh.getElemManager();

      string const bubbleDofKey = dofManager.getKey( fields::contact::totalBubbleDisplacement::key() );
      string const flowDofKey = dofManager.getKey( this->getFlowDofKey() );
      arrayView1d< globalIndex const > const bubbleDofNumber = faceManager.getReference< globalIndex_array >( bubbleDofKey );

      globalIndex const rankOffset = dofManager.rankOffset();

      // Loop over matrix cell regions that have bubbles
      elemManager.forElementSubRegions< CellElementSubRegion >( regionNames,
                                                                [&]( localIndex const, CellElementSubRegion const & subRegion )
      {
        arrayView1d< localIndex const > const bubbleElems = subRegion.bubbleElementsList();
        arrayView2d< localIndex const > const elemsToFaces = subRegion.faceElementsList();
        arrayView1d< globalIndex const > const pressureDofNumber = subRegion.getReference< array1d< globalIndex > >( flowDofKey );

        forAll< serialPolicy >( bubbleElems.size(), [=, &rowLengths]( localIndex const kk )
        {
          localIndex const k = bubbleElems[kk];
          localIndex const faceIndex = elemsToFaces[kk][0];

          // (bubble_row, flow_col): the flow DOFs of the matrix cell (pressure, then temperature when thermal)
          // for each of the 3 bubble DOFs (A_bp, A_bT)
          for( localIndex i = 0; i < 3; ++i )
          {
            globalIndex const rowNumber = bubbleDofNumber[faceIndex] + i - rankOffset;
            if( rowNumber >= 0 && rowNumber < rowLengths.size() )
            {
              rowLengths[rowNumber] += numCoupledFlowDofs;
            }
          }

          // (pressure_row, bubble_col): the matrix cell pressure couples to its 3 bubble DOFs (A_pb),
          // and so does the energy row packed right after the mass rows when thermal (A_Tb)
          globalIndex const pRow = pressureDofNumber[k] - rankOffset;
          if( pRow >= 0 && pRow < rowLengths.size() )
          {
            for( integer ic = 0; ic < numCoupledFlowDofs; ++ic )
              rowLengths[pRow + ic] += 3; // Three bubble DOFs
          }
        } );
      } );
    } );
  }

  /**
   * @brief Add to the sparsity pattern the couplings between the matrix cell flow DOFs and the face bubble DOFs
   *        of the cell faces, in both directions (face bubbles only)
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param pattern the sparsity pattern
   */
  void addMatrixTemperaturePressureBubbleCouplingPattern( DomainPartition const & domain,
                                                          DofManager const & dofManager,
                                                          SparsityPatternView< globalIndex > const & pattern ) const
  {
    GEOS_MARK_FUNCTION;

    integer const numCoupledFlowDofs = numCoupledFlowDofsPerElem();

    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & regionNames )
    {
      FaceManager const & faceManager = mesh.getFaceManager();
      ElementRegionManager const & elemManager = mesh.getElemManager();

      string const bubbleDofKey = dofManager.getKey( fields::contact::totalBubbleDisplacement::key() );
      string const flowDofKey = dofManager.getKey( this->getFlowDofKey() );

      arrayView1d< globalIndex const > const bubbleDofNumber = faceManager.getReference< globalIndex_array >( bubbleDofKey );

      globalIndex const rankOffset = dofManager.rankOffset();

      // Loop over matrix cell regions that have bubbles
      elemManager.forElementSubRegions< CellElementSubRegion >( regionNames,
                                                                [&]( localIndex const, CellElementSubRegion const & subRegion )
      {
        arrayView1d< localIndex const > const bubbleElems = subRegion.bubbleElementsList();
        arrayView2d< localIndex const > const elemsToFaces = subRegion.faceElementsList();
        arrayView1d< globalIndex const > const pressureDofNumber = subRegion.getReference< array1d< globalIndex > >( flowDofKey );

        forAll< serialPolicy >( bubbleElems.size(), [=]( localIndex const kk )
        {
          localIndex const k = bubbleElems[kk];
          localIndex const faceIndex = elemsToFaces[kk][0];
          globalIndex const pressureColIndex = pressureDofNumber[k];

          // (bubble_row, flow_col) : A_bp, plus A_bT when thermal
          for( localIndex i = 0; i < 3; ++i )
          {
            globalIndex const rowIndex = bubbleDofNumber[faceIndex] + i - rankOffset;
            if( rowIndex >= 0 && rowIndex < pattern.numRows() )
            {
              for( integer ic = 0; ic < numCoupledFlowDofs; ++ic )
                pattern.insertNonZero( rowIndex, pressureColIndex + ic );
            }
          }

          // (pressure_row, bubble_col) : A_pb -- transpose location, plus (temperature_row, bubble_col) : A_Tb
          globalIndex const pRow = pressureDofNumber[k] - rankOffset;
          if( pRow >= 0 && pRow < pattern.numRows() )
          {
            for( localIndex i = 0; i < 3; ++i )
            {
              for( integer ic = 0; ic < numCoupledFlowDofs; ++ic )
                pattern.insertNonZero( pRow + ic, bubbleDofNumber[faceIndex] + i );
            }
          }
        } );
      } );
    } );
  }


  /**
   * @brief Assemble the coupled system: element-based terms, fracture and fracture-matrix fluxes, then the
   *        pressure-displacement coupling terms (and the well terms when the flow solver has wells).
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  virtual void assembleSystem( real64 const time_n,
                               real64 const dt,
                               DomainPartition & domain,
                               DofManager const & dofManager,
                               CRSMatrixView< real64, globalIndex const > const & localMatrix,
                               arrayView1d< real64 > const & localRhs ) override
  {

    GEOS_MARK_FUNCTION;

    this->solidMechanicsSolver()->synchronizeFractureState( domain );

    // The flux assembly accumulates into this matrix. Clear it before every
    // Newton assembly and make the host copy explicit before the host-side
    // coupling kernels consume it.

    if( !m_derivativeFluxResidual_dNormalJump )
    {
      setUpDerivativeFluxResidual_dNormalJump( domain );
    }
    m_derivativeFluxResidual_dNormalJump->move( parallelDeviceMemorySpace, false );
    m_derivativeFluxResidual_dNormalJump->zero();
    // every fracture-matrix connection overwrites its entries in the flux assembly
    m_dFractureMatrixFlux_dNormalJump.move( parallelDeviceMemorySpace, true );

    assembleElementBasedContributions( time_n,
                                       dt,
                                       domain,
                                       dofManager,
                                       localMatrix,
                                       localRhs );

    // Assemble fluxes 3D/2D and get dFluidResidualDAperture
    this->flowSolver()->assembleHydrofracFluxTerms( time_n,
                                                    dt,
                                                    domain,
                                                    dofManager,
                                                    localMatrix,
                                                    localRhs,
                                                    getDerivativeFluxResidual_dNormalJump(),
                                                    m_derivativeFluxResidual_dNormalJumpEnergyOffset,
                                                    m_dFractureMatrixFlux_dNormalJump.toView() );

    m_derivativeFluxResidual_dNormalJump->move( hostMemorySpace, false );
    m_dFractureMatrixFlux_dNormalJump.move( hostMemorySpace, false );

    // This step must occur after the fluxes are assembled because that's when DerivativeFluxResidual_dNormalJump is filled.
    assembleCouplingTerms( time_n,
                           dt,
                           domain,
                           dofManager,
                           localMatrix,
                           localRhs );
    if constexpr ( std::is_same_v< FLOW_SOLVER, SinglePhaseReservoirAndWells<> >  )
    {
      this->flowSolver()->wellSolver()->assembleSystem( time_n, dt, domain, dofManager, localMatrix, localRhs );
      this->flowSolver()->assembleCouplingTerms( time_n, dt, domain, dofManager, localMatrix, localRhs );
    }

  }

  /**
   * @brief Set up the step, then recompute the hydraulic aperture, fracture permeability and stencil weights
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the physical domain object
   */
  virtual void implicitStepSetup( real64 const & time_n,
                                  real64 const & dt,
                                  DomainPartition & domain ) override
  {
    GEOS_MARK_FUNCTION;

    Base::implicitStepSetup( time_n, dt, domain );

    // The flow step setup refreshes the fracture permeability with dHa/dgN = 1
    // (CompressibleSolid::updateStateFromPressureAndAperture), which would enter the first Jacobian of the step:
    // recompute it with the hydraulic aperture law
    if( !this->m_performStressInitialization )
    {
      // remove the contribution of the hydraulic aperture from the stencil weights
      this->flowSolver()->prepareStencilWeights( domain );

      updateHydraulicApertureAndFracturePermeability( domain );

      // update the stencil weights using the updated hydraulic aperture
      this->flowSolver()->updateStencilWeights( domain );
    }
  }

  /**
   * @brief Update the bulk and contact states, then the hydraulic aperture, fracture permeability, stencil
   *        weights and fracture mass (and energy)
   * @param domain the physical domain object
   */
  virtual void updateState( DomainPartition & domain ) override
  {
    GEOS_MARK_FUNCTION;

    // call base poromechanics update
    Base::updateState( domain );
    // need to call solid mechanics update separately to compute face displacement jump
    this->solidMechanicsSolver()->updateState( domain );

    // remove the contribution of the hydraulic aperture from the stencil weights
    this->flowSolver()->prepareStencilWeights( domain );

    updateHydraulicApertureAndFracturePermeability( domain );

    // update the stencil weights using the updated hydraulic aperture
    this->flowSolver()->updateStencilWeights( domain );

    // Base::updateState above computed the fracture mass (and energy) with the previous deltaVolume.
    // Refresh them with the volume just updated
    // Note that the order cannot simply be swapped:
    // the flow porosity/permeability update of the surface elements would then overwrite dPerm_dDispJump
    if constexpr ( isSinglePhaseFlow )
    {
      this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                          MeshLevel & mesh,
                                                                          string_array const & regionNames )
      {
        mesh.getElemManager().forElementSubRegions< FaceElementSubRegion >( regionNames,
                                                                            [&]( localIndex const,
                                                                                 FaceElementSubRegion & subRegion )
        {
          this->flowSolver()->updateMass( subRegion );
          if( this->m_isThermal )
          {
            this->flowSolver()->updateEnergy( subRegion );
          }
        } );
      } );
    }
  }

  /**
   * @brief Rewind the flow and mechanics states to the beginning of the step and recompute the fracture
   *        quantities that depend on the displacement jump
   * @param domain the physical domain object
   */
  virtual void resetStateToBeginningOfStep( DomainPartition & domain ) override
  {
    GEOS_MARK_FUNCTION;

    // rewind the flow and mechanics (incl. contact) states
    Base::resetStateToBeginningOfStep( domain );

    // The sequential loop also resets at dtAttempt == 0, before anything was solved: the state is then
    // still consistent with the beginning of step and the (heavy) update can be skipped.
    // The fully implicit loop only resets after a failure (cut or Newton failure), so always update.
    NonlinearSolverParameters const & solverParams = this->getNonlinearSolverParameters();
    bool const isFreshSequentialAttempt =
      solverParams.couplingType() == NonlinearSolverParameters::CouplingType::Sequential &&
      solverParams.m_numTimeStepAttempts == 0;

    if( !isFreshSequentialAttempt )
    {
      // the hydraulic aperture, fracture permeability, stencil weights and fracture mass (and energy)
      // still hold the values of the failed attempt: recompute them from the restored displacement jump
      updateState( domain );
    }
  }

protected:

  /**
   * @brief add the nnz induced by the flux-aperture coupling
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the nnz in each row
   */
  void addTransmissibilityCouplingNNZ( DomainPartition const & domain,
                                       DofManager const & dofManager,
                                       arrayView1d< localIndex > const & rowLengths ) const
  {
    GEOS_MARK_FUNCTION;


    integer const numRowsPerElem = numCoupledFlowDofsPerElem();

    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &, //  meshBodyName,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & ) // regionNames
    {
      ElementRegionManager const & elemManager = mesh.getElemManager();

      string const flowDofKey = dofManager.getKey( this->getFlowDofKey() );

      globalIndex const rankOffset = dofManager.rankOffset();

      NumericalMethodsManager const & numericalMethodManager = domain.getNumericalMethodManager();
      FiniteVolumeManager const & fvManager = numericalMethodManager.getFiniteVolumeManager();

      // Lagrange multipliers: the traction stabilization stencil connects the fracture elements
      if constexpr ( !CONTACT_SOLVER::hasFaceBubbles )
      {

        FluxApproximationBase const & stabilizationMethod = fvManager.getFluxApproximation( this->solidMechanicsSolver()->getStabilizationName() );

        stabilizationMethod.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
        {
          for( localIndex iconn=0; iconn<stencil.size(); ++iconn )
          {
            localIndex const numFluxElems = stencil.stencilSize( iconn );
            typename SurfaceElementStencil::IndexContainerViewConstType const & seri = stencil.getElementRegionIndices();
            typename SurfaceElementStencil::IndexContainerViewConstType const & sesri = stencil.getElementSubRegionIndices();
            typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();

            FaceElementSubRegion const & elementSubRegion =
              elemManager.getRegion( seri[iconn][0] ).getSubRegion< FaceElementSubRegion >( sesri[iconn][0] );

            ArrayOfArraysView< localIndex const > const elemsToNodes = elementSubRegion.nodeList().toViewConst();

            arrayView1d< globalIndex const > const faceElementDofNumber =
              elementSubRegion.getReference< array1d< globalIndex > >( flowDofKey );

            for( localIndex k0=0; k0<numFluxElems; ++k0 )
            {
              globalIndex const activeFlowDOF = faceElementDofNumber[sei[iconn][k0]];
              globalIndex const rowNumber = activeFlowDOF - rankOffset;

              if( rowNumber >= 0 && rowNumber < rowLengths.size() )
              {
                for( localIndex k1=0; k1<numFluxElems; ++k1 )
                {
                  // The coupling with the nodal displacements of the cell itself has already been added by the dofManager
                  // so we only add the coupling with the nodal displacements of the neighbors.
                  if( k1 != k0 )
                  {
                    localIndex const numNodesPerElement = elemsToNodes[sei[iconn][k1]].size();
                    for( integer ic = 0; ic < numRowsPerElem; ic++ )
                    {
                      rowLengths[rowNumber + ic] += 3*numNodesPerElement;
                    }
                  }
                }
              }
            }
          }
        } );
      }
      // Face bubbles (augmented Lagrangian): the flow stencil connects the fracture elements, and the flow rows
      // also couple to the bubble DOFs of the neighbors
      else
      {

        FluxApproximationBase const & fvMethod = fvManager.getFluxApproximation( this->flowSolver()->getDiscretizationName() );

        fvMethod.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
        {
          for( localIndex iconn=0; iconn<stencil.size(); ++iconn )
          {
            localIndex const numFluxElems = stencil.stencilSize( iconn );
            typename SurfaceElementStencil::IndexContainerViewConstType const & seri = stencil.getElementRegionIndices();
            typename SurfaceElementStencil::IndexContainerViewConstType const & sesri = stencil.getElementSubRegionIndices();
            typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();

            FaceElementSubRegion const & elementSubRegion =
              elemManager.getRegion( seri[iconn][0] ).getSubRegion< FaceElementSubRegion >( sesri[iconn][0] );

            ArrayOfArraysView< localIndex const > const elemsToNodes = elementSubRegion.nodeList().toViewConst();

            arrayView1d< globalIndex const > const faceElementDofNumber =
              elementSubRegion.getReference< array1d< globalIndex > >( flowDofKey );

            for( localIndex k0=0; k0<numFluxElems; ++k0 )
            {
              globalIndex const activeFlowDOF = faceElementDofNumber[sei[iconn][k0]];
              globalIndex const rowNumber = activeFlowDOF - rankOffset;

              if( rowNumber >= 0 && rowNumber < rowLengths.size() )
              {
                for( localIndex k1=0; k1<numFluxElems; ++k1 )
                {
                  // The coupling with the nodal displacements of the cell itself has already been added by the dofManager
                  // so we only add the coupling with the nodal displacements of the neighbors.
                  if( k1 != k0 )
                  {
                    for( integer ic = 0; ic < numRowsPerElem; ic++ )
                    {
                      localIndex const numNodesPerElement = elemsToNodes[sei[iconn][k1]].size();
                      rowLengths[rowNumber + ic] += 3*numNodesPerElement;
                      rowLengths[rowNumber + ic] += 6;
                    }
                  }
                }
              }
            }
          }
        } );

      }
    } );//end forAll
  }

  /**
   * @brief Add the nonzeros induced by the flux-normal jump coupling
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param pattern the sparsity pattern
   */
  void addTransmissibilityCouplingPattern( DomainPartition const & domain,
                                           DofManager const & dofManager,
                                           SparsityPatternView< globalIndex > const & pattern ) const
  {
    GEOS_MARK_FUNCTION;

    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & )
    {

      NodeManager const & nodeManager = mesh.getNodeManager();
      FaceManager const & faceManager = mesh.getFaceManager();
      ArrayOfArraysView< localIndex const > const & faceToNodeMap = faceManager.nodeList().toViewConst();

      addTransmissibilityCouplingPattern( domain, mesh, dofManager, pattern,
                                          nodeManager.getReference< globalIndex_array >( dofManager.getKey( fields::solidMechanics::totalDisplacement::key() ) ),
                                          [&faceToNodeMap]( localIndex const & faceIndex, localIndex const & a ){ return faceToNodeMap( faceIndex, a ); },
                                          [&faceToNodeMap]( localIndex const & faceIndex ){ return faceToNodeMap.sizeOfArray( faceIndex ); } );

      if constexpr (CONTACT_SOLVER::hasFaceBubbles)
      {
        addTransmissibilityCouplingPattern( domain, mesh, dofManager, pattern,
                                            faceManager.getReference< globalIndex_array >( dofManager.getKey( fields::contact::totalBubbleDisplacement::key() ) ),
                                            []( localIndex const & faceIndex, localIndex const & GEOS_UNUSED_PARAM( a )){ return faceIndex; },
                                            []( localIndex const & GEOS_UNUSED_PARAM( faceIndex )){ return 1; } );
      }

    } );
  }

  /**
   * @brief Add the nonzeros induced by the flux-normal jump coupling for one family of displacement DOFs
   * @tparam NODE_INDEX_MAP type of the callback returning the DOF owner index of the a-th node of a face
   * @tparam NNODE_PER_FACE type of the callback returning the number of DOF owners of a face
   * @param domain the physical domain object
   * @param mesh the mesh level
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param pattern the sparsity pattern
   * @param coupledDisplacementDofNumber the DOF numbers of the coupled displacements (nodes or face bubbles)
   * @param dofIndirectionCb callback (faceIndex, a) returning the index of the a-th DOF owner of the face
   * @param numNodesPerFace callback (faceIndex) returning the number of DOF owners of the face
   */
  template< typename NODE_INDEX_MAP, typename NNODE_PER_FACE >
  void addTransmissibilityCouplingPattern( DomainPartition const & domain,
                                           MeshLevel const & mesh,
                                           DofManager const & dofManager,
                                           SparsityPatternView< globalIndex > const & pattern,
                                           arrayView1d< globalIndex const > const & coupledDisplacementDofNumber,
                                           NODE_INDEX_MAP && dofIndirectionCb,
                                           NNODE_PER_FACE && numNodesPerFace
                                           ) const
  {

    // Get the finite volume method used to compute the fracture fluxes
    NumericalMethodsManager const & numericalMethodManager = domain.getNumericalMethodManager();
    FiniteVolumeManager const & fvManager = numericalMethodManager.getFiniteVolumeManager();
    FluxApproximationBase const & fvDiscretization = fvManager.getFluxApproximation( this->flowSolver()->getDiscretizationName() );

    SurfaceElementRegion const & fractureRegion =
      mesh.getElemManager().getRegion< SurfaceElementRegion >( this->solidMechanicsSolver()->getUniqueFractureRegionName() );
    FaceElementSubRegion const & fractureSubRegion =
      fractureRegion.getUniqueSubRegion< FaceElementSubRegion >();

    GEOS_ERROR_IF( !fractureSubRegion.hasWrapper( fields::flow::pressure::key() ),
                   "The fracture subregion must contain pressure field.", this->getDataContext() );

    arrayView2d< localIndex const > const elem2dToFaces = fractureSubRegion.faceList().toViewConst();

    arrayView1d< globalIndex const > const &
    flowDofNumber = fractureSubRegion.getReference< globalIndex_array >( dofManager.getKey( this->getFlowDofKey()) );

    globalIndex const rankOffset = dofManager.rankOffset();

    // the mass rows and, when thermal, the energy row couple to the same displacements
    integer const numRowsPerElem = numCoupledFlowDofsPerElem();

    fvDiscretization.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
    {
      forAll< serialPolicy >( stencil.size(), [=] ( localIndex const iconn )
      {
        localIndex const numFluxElems = stencil.stencilSize( iconn );
        typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();

        // A fracture connector is an edge shared by two faces, or by more at a fracture junction:
        // the flow rows of each element k0 couple to the (nodal/bubble) displacements of every other
        // element k1 of the connector (the element's own displacements come from the dofManager coupling).
        for( localIndex k0 = 0; k0 < numFluxElems; ++k0 )
        {
          localIndex const rowIndex = flowDofNumber[sei[iconn][k0]] - rankOffset;
          if( rowIndex < 0 || rowIndex >= pattern.numRows() )
            continue;

          for( localIndex k1 = 0; k1 < numFluxElems; ++k1 )
          {
            if( k1 == k0 )
              continue;

            {
              localIndex const fractureIndex = sei[iconn][k1];

              // Loop over the two sides of each fracture element
              for( localIndex kf1 = 0; kf1 < 2; ++kf1 )
              {
                localIndex const faceIndex = elem2dToFaces[fractureIndex][kf1];

                // Save the list of DOF associated with nodes
                for( localIndex a=0; a<numNodesPerFace( elem2dToFaces[fractureIndex][0] ); ++a )
                {
                  for( localIndex i = 0; i < 3; ++i )
                  {
                    globalIndex const colIndex = coupledDisplacementDofNumber[dofIndirectionCb( faceIndex, a )] + LvArray::integerConversion< globalIndex >( i );
                    for( integer ic = 0; ic < numRowsPerElem; ic++ )
                    {
                      pattern.insertNonZero( rowIndex + ic, colIndex );
                    }
                  }
                }
              }
            }
          }
        }
      } );
    } );

  }


  /**
   * @brief Set up the matrix of the derivatives of the flux residual w.r.t. the normal jump
   * @param domain the physical domain object
   */
  void setUpDerivativeFluxResidual_dNormalJump( DomainPartition & domain )
  {
    integer const numComp = this->flowSolver()->numFluidComponents();

    NumericalMethodsManager const & numericalMethodManager = domain.getNumericalMethodManager();
    FiniteVolumeManager const & fvManager = numericalMethodManager.getFiniteVolumeManager();
    FluxApproximationBase const & fluxApprox = fvManager.getFluxApproximation( this->flowSolver()->getDiscretizationName() );

    string const & fractureRegionName = this->solidMechanicsSolver()->getUniqueFractureRegionName();

    localIndex numMeshTargets = 0;
    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const & meshName,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & regionNames )
    {
      GEOS_UNUSED_VAR( regionNames );
      ElementRegionManager const & elemManager = mesh.getElemManager();

      // The matrix and every consumer of it (the flow solver's fracture flux kernels and the
      // coupling assembly) index it by the raw surface-element index, so a single mesh target
      // is supported: a second one would alias into the rows of the first.
      ++numMeshTargets;
      GEOS_ERROR_IF_GT_MSG( numMeshTargets, 1,
                            GEOS_FMT( "{}: this solver supports a single mesh target; '{}' is the second.",
                                      this->getName(), meshName ) );

      // For the same reason, the contact fracture must be the only face-element region on the
      // target. Embedded-surface regions hold a different subregion type and contribute no
      // SurfaceElementStencil here, so they are left alone.
      localIndex numFractureRegions = 0;
      elemManager.forElementRegions< SurfaceElementRegion >( [&]( SurfaceElementRegion const & region )
      {
        if( region.subRegionType() == SurfaceElementRegion::SurfaceSubRegionType::faceElement )
        {
          ++numFractureRegions;
        }
      } );
      GEOS_ERROR_IF_NE_MSG( numFractureRegions, 1,
                            GEOS_FMT( "{}: mesh target '{}' holds {} face-element regions. The conforming fracture "
                                      "formulation requires exactly one, named '{}'.",
                                      this->getName(), meshName, numFractureRegions, fractureRegionName ) );
      GEOS_ERROR_IF( !elemManager.hasRegion( fractureRegionName ),
                     GEOS_FMT( "{}: mesh target '{}' does not hold the fracture region '{}' of the contact solver.",
                               this->getName(), meshName, fractureRegionName ) );

      SurfaceElementRegion const & fractureRegion = elemManager.getRegion< SurfaceElementRegion >( fractureRegionName );
      FaceElementSubRegion const & fractureSubRegion = fractureRegion.getUniqueSubRegion< FaceElementSubRegion >();

      // Layout: numComp mass-balance rows per fracture element, then (when thermal) one
      // energy-balance row per fracture element appended as a second block, not interleaved.
      // The energy rows carry the advective (enthalpy-carried) and conductive contributions; the
      // latter through the aperture dependence of the stencil weights only (the conductivity itself
      // has no dConductivity/dDispJump constitutive derivative). One column per fracture element.
      localIndex const numElems = fractureSubRegion.size();
      localIndex const numMassRows = numElems * numComp;
      m_derivativeFluxResidual_dNormalJumpEnergyOffset = this->m_isThermal ? numMassRows : -1;
      localIndex const numRows = numMassRows + ( this->m_isThermal ? numElems : 0 );

      array1d< localIndex > rowCapacities( numRows );
      fluxApprox.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
      {
        for( localIndex iconn = 0; iconn < stencil.size(); ++iconn )
        {
          localIndex const numFluxElems = stencil.stencilSize( iconn );
          typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();
          for( localIndex k0 = 0; k0 < numFluxElems; ++k0 )
          {
            GEOS_ERROR_IF_GE_MSG( sei[iconn][k0], numElems,
                                  "Surface stencil index exceeds the fracture derivative matrix size." );
            for( integer ic = 0; ic < numComp; ++ic )
            {
              rowCapacities[ sei[iconn][k0] * numComp + ic ] += numFluxElems;
            }
            if( this->m_isThermal )
            {
              rowCapacities[ numMassRows + sei[iconn][k0] ] += numFluxElems;
            }
          }
        }
      } );

      // Fracture-matrix connections (single phase only): one row per connection, one column per coupled flow equation
      if constexpr ( isSinglePhaseFlow )
      {
        localIndex numFractureMatrixConnections = 0;
        fluxApprox.forStencils< FaceElementToCellStencil >( mesh, [&]( FaceElementToCellStencil const & stencil )
        {
          numFractureMatrixConnections += stencil.size();
        } );
        m_dFractureMatrixFlux_dNormalJump.resize( numFractureMatrixConnections, numCoupledFlowDofsPerElem() );
        m_dFractureMatrixFlux_dNormalJump.setName( this->getName() + "/dFractureMatrixFlux_dNormalJump" );
      }

      std::unique_ptr< CRSMatrix< real64, localIndex > > & derivativeFluxResidual_dNormalJump = getRefDerivativeFluxResidual_dNormalJump();
      derivativeFluxResidual_dNormalJump = std::make_unique< CRSMatrix< real64, localIndex > >( numRows, numElems );
      derivativeFluxResidual_dNormalJump->setName( this->getName() + "/derivativeFluxResidual_dNormalJump" );
      if( numRows > 0 )
      {
        derivativeFluxResidual_dNormalJump->resizeFromRowCapacities< parallelHostPolicy >( numRows,
                                                                                           numElems,
                                                                                           rowCapacities.data() );
      }

      fluxApprox.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
      {
        for( localIndex iconn = 0; iconn < stencil.size(); ++iconn )
        {
          localIndex const numFluxElems = stencil.stencilSize( iconn );
          typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();
          for( localIndex k0 = 0; k0 < numFluxElems; ++k0 )
          {
            for( localIndex k1 = 0; k1 < numFluxElems; ++k1 )
            {
              for( integer ic = 0; ic < numComp; ++ic )
              {
                derivativeFluxResidual_dNormalJump->insertNonZero( sei[iconn][k0] * numComp + ic, sei[iconn][k1], 0.0 );
              }
              if( this->m_isThermal )
              {
                derivativeFluxResidual_dNormalJump->insertNonZero( numMassRows + sei[iconn][k0], sei[iconn][k1], 0.0 );
              }
            }
          }
        }
      } );
    } );
  }

  /**
   * @brief Assemble the element-based poromechanics terms of the matrix cells, the flow accumulation of the
   *        fracture elements and the contact terms
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  void assembleElementBasedContributions( real64 const time_n,
                                          real64 const dt,
                                          DomainPartition & domain,
                                          DofManager const & dofManager,
                                          CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                          arrayView1d< real64 > const & localRhs )
  {
    GEOS_UNUSED_VAR( time_n, dt );

    /// Assemble the element-based poromechanics terms of the matrix cells, the flow accumulation of the
    /// fracture elements and the contact terms. The pressure-displacement couplings of the fractures are
    /// assembled later, in assembleCouplingTerms.

    Base::assembleElementBasedTerms( time_n, dt, domain, dofManager, localMatrix, localRhs );
    // the bulk kernel has just recomputed the porosity from the nodal strain, discarding any enrichment increment
    m_isPorosityReset = true;

    // Flow accumulation for fractures
    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                        MeshLevel & mesh,
                                                                        string_array const & regionNames )
    {
      mesh.getElemManager().forElementSubRegions< FaceElementSubRegion >( regionNames, [&]( localIndex const,
                                                                                            FaceElementSubRegion const & subRegion )
      {
        this->flowSolver()->accumulationAssemblyLaunch( dofManager, subRegion, localMatrix, localRhs );
      } );
    } );

    this->solidMechanicsSolver()->assembleContact( time_n, dt, domain, dofManager, localMatrix, localRhs );
  }

  /**
   * @brief Assemble the fracture pressure-displacement coupling blocks (and the bubble couplings with face bubbles).
   *        Must be called after the fluxes are assembled.
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  virtual void assembleCouplingTerms( real64 const time_n,
                                      real64 const dt,
                                      DomainPartition const & domain,
                                      DofManager const & dofManager,
                                      CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                      arrayView1d< real64 > const & localRhs ) override
  {
    GEOS_UNUSED_VAR( time_n, dt );
    // These 2 steps need to occur after the fluxes are assembled because that's when DerivativeFluxResidual_dNormalJump is filled.
    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const & meshName,
                                                                        MeshLevel const & mesh,
                                                                        string_array const & regionNames )
    {
      /// 3. assemble Force Residual w.r.t. pressure and Flow mass residual w.r.t. displacement
      assembleForceResidualDerivativeWrtPressure( meshName, mesh, regionNames, dofManager, localMatrix, localRhs );
      assembleFluidMassResidualDerivativeWrtDisplacement( meshName, mesh, regionNames, dofManager, localMatrix, localRhs );
    } );

    // face bubbles: matrix cell flow to/from bubble couplings (A_bp, A_bT, A_pb, A_Tb)
    if constexpr (CONTACT_SOLVER::hasFaceBubbles)
      assembleMatrixPressureBubbleContribution( dt, const_cast< DomainPartition & >( domain ), dofManager, localMatrix, localRhs );

  }

  // Hidden from Doxygen: the Doxygen configuration does not expand GEOS_UNUSED_PARAM, so the parameter list
  // cannot be matched with the @param list.
  /// @cond DO_NOT_DOCUMENT
  /**
   * @brief Assemble the derivatives of the mechanics residual with respect to the fracture pressure
   * @param meshName the name of the mesh
   * @param mesh the mesh level
   * @param regionNames the names of the target regions
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  virtual void assembleForceResidualDerivativeWrtPressure( string const & GEOS_UNUSED_PARAM( meshName ),
                                                           MeshLevel const & mesh,
                                                           string_array const & regionNames,
                                                           DofManager const & dofManager,
                                                           CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                           arrayView1d< real64 > const & localRhs ) = 0;
  /// @endcond

  /**
   * @brief Assemble the derivatives of the fracture flow residuals with respect to the displacements
   * @param meshName the name of the mesh
   * @param mesh the mesh level
   * @param regionNames the names of the target regions
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  virtual void assembleFluidMassResidualDerivativeWrtDisplacement( string const & meshName,
                                                                   MeshLevel const & mesh,
                                                                   string_array const & regionNames,
                                                                   DofManager const & dofManager,
                                                                   CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                                   arrayView1d< real64 > const & localRhs ) = 0;

  // Hidden from Doxygen: the Doxygen configuration does not expand GEOS_UNUSED_PARAM (see above).
  /// @cond DO_NOT_DOCUMENT
  /**
   * @brief assemble the contribution of matrix cell pressure on bubble DOFs
   * with full Jacobian for fully-implicit coupling.
   * @param dt the time step size
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  virtual void assembleMatrixPressureBubbleContribution( real64 const GEOS_UNUSED_PARAM( dt ),
                                                         DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                                         DofManager const & GEOS_UNUSED_PARAM( dofManager ),
                                                         CRSMatrixView< real64, globalIndex const > const & GEOS_UNUSED_PARAM( localMatrix ),
                                                         arrayView1d< real64 > const & GEOS_UNUSED_PARAM( localRhs ) )
  { GEOS_WARNING( "Should override" ); };
  /// @endcond

  /**
   * @brief After the mechanics solve of a sequential iteration, update the hydraulic aperture, fracture
   *        permeability and stencil weights, then call the base class
   * @param domain the physical domain object
   * @param solverType the index of the solver that has just been solved
   */
  virtual void mapSolutionBetweenSolvers( DomainPartition & domain, integer const solverType ) override
  {
    GEOS_MARK_FUNCTION;

    /// After the solid mechanics solver
    if( solverType == static_cast< integer >( Base::SolverType::SolidMechanics )
        && !this->m_performStressInitialization ) // do not update during poromechanics initialization
    {
      // remove the contribution of the hydraulic aperture from the stencil weights
      this->flowSolver()->prepareStencilWeights( domain );

      updateHydraulicApertureAndFracturePermeability( domain );

      // update the stencil weights using the updated hydraulic aperture
      this->flowSolver()->updateStencilWeights( domain );
    }

    Base::mapSolutionBetweenSolvers( domain, solverType );
  }

  /**
   * @brief Compute the fluid mass and, when thermal, the energy per unit volume of every fracture element (single phase).
   *        Both accumulation terms depend on the displacements through the element volume only (porosity does not
   *        depend on it), so these are their derivatives w.r.t. the volume.
   * @param subRegion the fracture subregion
   * @param massPerVolume the mass per unit volume of each element (zero for a zero-volume element)
   * @param energyPerVolume the energy per unit volume of each element (left untouched when not thermal)
   */
  void computeAccumulationPerVolume( FaceElementSubRegion const & subRegion,
                                     arrayView1d< real64 > const & massPerVolume,
                                     arrayView1d< real64 > const & energyPerVolume ) const
  {
    arrayView1d< real64 const > const mass = subRegion.getField< fields::flow::mass >();
    arrayView1d< real64 const > const deltaVolume = subRegion.getField< fields::flow::deltaVolume >();
    arrayView1d< real64 const > const volume = subRegion.getElementVolume();
    for( localIndex kfe = 0; kfe < subRegion.size(); ++kfe )
    {
      real64 const vol = volume[kfe] + deltaVolume[kfe];
      massPerVolume[kfe] = vol > 0.0 ? mass[kfe] / vol : 0.0;
    }
    if( this->m_isThermal )
    {
      arrayView1d< real64 const > const energy = subRegion.getField< fields::flow::energy >();
      for( localIndex kfe = 0; kfe < subRegion.size(); ++kfe )
      {
        real64 const vol = volume[kfe] + deltaVolume[kfe];
        energyPerVolume[kfe] = vol > 0.0 ? energy[kfe] / vol : 0.0;
      }
    }
  }

  /**
   * @brief Update the aperture, hydraulic aperture, its derivative w.r.t. the normal jump, the volume change and
   *        the fracture permeability of every fracture element from the displacement jump
   * @param domain the physical domain object
   */
  void updateHydraulicApertureAndFracturePermeability( DomainPartition & domain )
  {
    using namespace constitutive;

    this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                        MeshLevel & mesh,
                                                                        string_array const & regionNames )
    {
      ElementRegionManager & elemManager = mesh.getElemManager();

      elemManager.forElementSubRegions< FaceElementSubRegion >( regionNames,
                                                                [&]( localIndex const,
                                                                     FaceElementSubRegion & subRegion )
      {
        arrayView2d< real64 const > const dispJump           = subRegion.getField< fields::contact::dispJump >();
        arrayView1d< real64 const > const area               = subRegion.getElementArea();
        arrayView1d< real64 const > const volume             = subRegion.getElementVolume();
        arrayView2d< real64 const > const fractureTraction   = subRegion.getField< fields::contact::traction >();
        arrayView1d< real64 const > const pressure           = subRegion.getField< fields::flow::pressure >();
        arrayView1d< real64 const > const oldHydraulicAperture = subRegion.getField< fields::flow::aperture0 >();

        arrayView1d< real64 > const aperture                 = subRegion.getElementAperture();
        arrayView1d< real64 > const hydraulicAperture        = subRegion.getField< fields::flow::hydraulicAperture >();
        arrayView1d< real64 > const dHydraulicAperture_dNormalJump = subRegion.getField< fields::flow::dHydraulicAperture_dNormalJump >();
        arrayView1d< real64 > const deltaVolume              = subRegion.getField< fields::flow::deltaVolume >();
        arrayView1d< integer > const & fractureState   = subRegion.getField< fields::contact::fractureState >();

        string const porousSolidName = subRegion.getReference< string >( FlowSolverBase::viewKeyStruct::solidNamesString() );
        CoupledSolidBase & porousSolid = subRegion.getConstitutiveModel< CoupledSolidBase >( porousSolidName );

        string const & hydraulicApertureRelationName = subRegion.template getReference< string >( viewKeyStruct::hydraulicApertureRelationNameString()  );
        HydraulicApertureBase const & hydraulicApertureModel = this->template getConstitutiveModel< HydraulicApertureBase >( subRegion, hydraulicApertureRelationName );

        constitutiveUpdatePassThru( hydraulicApertureModel, [&] ( auto & castedHydraulicAperture )
        {
          using HydraulicApertureType = TYPEOFREF( castedHydraulicAperture );
          typename HydraulicApertureType::KernelWrapper hydraulicApertureWrapper = castedHydraulicAperture.createKernelWrapper();

          ConstitutivePassThru< CompressibleSolidBase >::execute( porousSolid, [=, &subRegion] ( auto & castedPorousSolid )
          {
            typename TYPEOFREF( castedPorousSolid ) ::KernelWrapper porousMaterialWrapper = castedPorousSolid.createKernelUpdates();

            poromechanicsFracturesKernels::StateUpdateKernel::
              launch< parallelDevicePolicy<> >( subRegion.size(),
                                                porousMaterialWrapper,
                                                hydraulicApertureWrapper,
                                                dispJump,
                                                pressure,
                                                area,
                                                volume,
                                                deltaVolume,
                                                aperture,
                                                oldHydraulicAperture,
                                                hydraulicAperture,
                                                dHydraulicAperture_dNormalJump,
                                                fractureTraction,
                                                fractureState );

          } );
        } );
      } );
    } );
  }

  /**
   * @brief Accessor to the owner of the derivative of the fracture flux residuals w.r.t. the normal jumps
   * @return a reference to the pointer to the matrix
   */
  std::unique_ptr< CRSMatrix< real64, localIndex > > & getRefDerivativeFluxResidual_dNormalJump()
  {
    return m_derivativeFluxResidual_dNormalJump;
  }

  /**
   * @brief Accessor to the derivative of the fracture flux residuals w.r.t. the normal jumps
   * @return a view of the matrix with constant sizes
   */
  CRSMatrixView< real64, localIndex const > getDerivativeFluxResidual_dNormalJump()
  {
    return m_derivativeFluxResidual_dNormalJump->toViewConstSizes();
  }

  /**
   * @brief Accessor to the derivative of the fracture flux residuals w.r.t. the normal jumps
   * @return a constant view of the matrix
   */
  CRSMatrixView< real64 const, localIndex const > getDerivativeFluxResidual_dNormalJump() const
  {
    return m_derivativeFluxResidual_dNormalJump->toViewConst();
  }

  /**
   * @brief First row of the energy-balance block appended after all mass-balance rows in
   * getDerivativeFluxResidual_dNormalJump(), or -1 when the flow solver is not thermal.
   * @return the row offset
   */
  localIndex getDerivativeFluxResidual_dNormalJumpEnergyOffset() const
  {
    return m_derivativeFluxResidual_dNormalJumpEnergyOffset;
  }

  /**
   * @brief Offset of the temperature DOF, and of the energy-balance row, from the first flow DOF of an element.
   * The temperature is packed right after the numFluidComponents() mass DOFs (thermal is single-phase only).
   * @return the offset
   */
  integer temperatureDofOffset() const
  {
    return this->flowSolver()->numFluidComponents();
  }

  /**
   * @brief Number of flow DOFs (and rows) of an element coupled to the displacements: the
   * numFluidComponents() mass ones, then the temperature (energy-balance) one when thermal.
   * @return the number of coupled flow DOFs per element
   */
  integer numCoupledFlowDofsPerElem() const
  {
    return this->flowSolver()->numFluidComponents() + ( this->m_isThermal ? 1 : 0 );
  }

  /**
   * @brief Loop over the fracture-matrix connections (FaceElementToCellStencil) of a mesh
   * @tparam LAMBDA the type of the callback, called as lambda( iconn, cellDofNumber, kfe ) with the connection index,
   *         the (global) first flow DOF number of the matrix cell and the index of the fracture element
   * @param domain the physical domain object
   * @param mesh the mesh level
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param lambda the callback
   */
  template< typename LAMBDA >
  void forFractureMatrixConnections( DomainPartition const & domain,
                                     MeshLevel const & mesh,
                                     DofManager const & dofManager,
                                     LAMBDA && lambda ) const
  {
    FluxApproximationBase const & fluxApprox =
      domain.getNumericalMethodManager().getFiniteVolumeManager().getFluxApproximation( this->flowSolver()->getDiscretizationName() );

    ElementRegionManager::ElementViewAccessor< arrayView1d< globalIndex const > > const flowDofNumber =
      mesh.getElemManager().constructArrayViewAccessor< globalIndex, 1 >( dofManager.getKey( this->getFlowDofKey() ) );

    fluxApprox.forStencils< FaceElementToCellStencil >( mesh, [&]( FaceElementToCellStencil const & stencil )
    {
      typename FaceElementToCellStencil::IndexContainerViewConstType const & seri = stencil.getElementRegionIndices();
      typename FaceElementToCellStencil::IndexContainerViewConstType const & sesri = stencil.getElementSubRegionIndices();
      typename FaceElementToCellStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();

      // the matrix cell is the first point of a connection, the fracture element the second
      for( localIndex iconn = 0; iconn < stencil.size(); ++iconn )
      {
        lambda( iconn, flowDofNumber[seri[iconn][0]][sesri[iconn][0]][sei[iconn][0]], sei[iconn][1] );
      }
    } );
  }

  /**
   * @brief Add the nnz induced by the aperture dependence of the fracture-matrix fluxes: the flow rows of the matrix
   *        cell couple to the nodal (and bubble) displacements of both faces of the fracture element. The flow rows of
   *        the fracture element already hold these columns.
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the nnz in each row
   */
  void addFractureMatrixCouplingNNZ( DomainPartition const & domain,
                                     DofManager const & dofManager,
                                     arrayView1d< localIndex > const & rowLengths ) const
  {
    GEOS_MARK_FUNCTION;

    if constexpr ( isSinglePhaseFlow )
    {
      integer const numCoupledFlowDofs = numCoupledFlowDofsPerElem();
      globalIndex const rankOffset = dofManager.rankOffset();

      this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                          MeshLevel const & mesh,
                                                                          string_array const & )
      {
        ArrayOfArraysView< localIndex const > const faceToNodeMap = mesh.getFaceManager().nodeList().toViewConst();
        FaceElementSubRegion const & fractureSubRegion =
          mesh.getElemManager().getRegion< SurfaceElementRegion >( this->solidMechanicsSolver()->getUniqueFractureRegionName() ).
            template getUniqueSubRegion< FaceElementSubRegion >();
        arrayView2d< localIndex const > const elemsToFaces = fractureSubRegion.faceList().toViewConst();

        forFractureMatrixConnections( domain, mesh, dofManager, [&]( localIndex const,
                                                                     globalIndex const cellDofNumber,
                                                                     localIndex const kfe )
        {
          globalIndex const cellRow = cellDofNumber - rankOffset;
          if( cellRow < 0 || cellRow >= rowLengths.size() )
          {
            return;
          }
          // nodal displacements of both faces, and their two bubbles
          localIndex const numColumns = 2 * 3 * faceToNodeMap.sizeOfArray( elemsToFaces[kfe][0] )
                                        + ( CONTACT_SOLVER::hasFaceBubbles ? 2 * 3 : 0 );
          for( integer ic = 0; ic < numCoupledFlowDofs; ++ic )
          {
            rowLengths[cellRow + ic] += numColumns;
          }
        } );
      } );
    }
  }

  /**
   * @brief Add the nonzeros induced by the aperture dependence of the fracture-matrix fluxes
   *        (see addFractureMatrixCouplingNNZ)
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param pattern the sparsity pattern
   */
  void addFractureMatrixCouplingPattern( DomainPartition const & domain,
                                         DofManager const & dofManager,
                                         SparsityPatternView< globalIndex > const & pattern ) const
  {
    GEOS_MARK_FUNCTION;

    if constexpr ( isSinglePhaseFlow )
    {
      integer const numCoupledFlowDofs = numCoupledFlowDofsPerElem();
      globalIndex const rankOffset = dofManager.rankOffset();

      this->forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                          MeshLevel const & mesh,
                                                                          string_array const & )
      {
        FaceManager const & faceManager = mesh.getFaceManager();
        ArrayOfArraysView< localIndex const > const faceToNodeMap = faceManager.nodeList().toViewConst();
        arrayView1d< globalIndex const > const dispDofNumber =
          mesh.getNodeManager().getReference< globalIndex_array >( dofManager.getKey( fields::solidMechanics::totalDisplacement::key() ) );
        arrayView1d< globalIndex const > bubbleDofNumber;//lack constness because it is assigned in the if constexpr below
        if constexpr ( CONTACT_SOLVER::hasFaceBubbles )
        {
          bubbleDofNumber = faceManager.getReference< globalIndex_array >( dofManager.getKey( fields::contact::totalBubbleDisplacement::key() ) );
        }

        FaceElementSubRegion const & fractureSubRegion =
          mesh.getElemManager().getRegion< SurfaceElementRegion >( this->solidMechanicsSolver()->getUniqueFractureRegionName() ).
            template getUniqueSubRegion< FaceElementSubRegion >();
        arrayView2d< localIndex const > const elemsToFaces = fractureSubRegion.faceList().toViewConst();

        forFractureMatrixConnections( domain, mesh, dofManager, [&]( localIndex const,
                                                                     globalIndex const cellDofNumber,
                                                                     localIndex const kfe )
        {
          globalIndex const cellRow = cellDofNumber - rankOffset;
          if( cellRow < 0 || cellRow >= pattern.numRows() )
          {
            return;
          }
          for( localIndex kf = 0; kf < 2; ++kf )
          {
            localIndex const faceIndex = elemsToFaces[kfe][kf];
            for( localIndex i = 0; i < 3; ++i )
            {
              for( localIndex a = 0; a < faceToNodeMap.sizeOfArray( faceIndex ); ++a )
              {
                globalIndex const colIndex = dispDofNumber[faceToNodeMap( faceIndex, a )] + i;
                for( integer ic = 0; ic < numCoupledFlowDofs; ++ic )
                {
                  pattern.insertNonZero( cellRow + ic, colIndex );
                }
              }
              if constexpr ( CONTACT_SOLVER::hasFaceBubbles )
              {
                for( integer ic = 0; ic < numCoupledFlowDofs; ++ic )
                {
                  pattern.insertNonZero( cellRow + ic, bubbleDofNumber[faceIndex] + i );
                }
              }
            }
          }
        } );
      } );
    }
  }

  /// Keys of the data registered by this solver (none besides those of the base class)
  struct viewKeyStruct : public Base::viewKeyStruct
  {};

  /// Maximum number of nodes on a contact face
  static const localIndex m_maxFaceNodes = 11; // Maximum number of nodes on a contact face

  /// Derivative, for each fracture-matrix connection (FaceElementToCellStencil) and coupled flow equation, of the flux
  /// of the matrix cell row w.r.t. the normal jump of the fracture element (single phase only; the fracture row gets
  /// its opposite). The fracture-side half-transmissibility of these connections depends on the hydraulic aperture.
  array2d< real64 > m_dFractureMatrixFlux_dNormalJump;

  /// Derivative of the fracture flux residuals (mass rows, then energy rows when thermal) w.r.t. the normal jump
  /// of the fracture elements
  std::unique_ptr< CRSMatrix< real64, localIndex > > m_derivativeFluxResidual_dNormalJump;
  /// First row of the energy-balance block in m_derivativeFluxResidual_dNormalJump (-1 if not thermal)
  localIndex m_derivativeFluxResidual_dNormalJumpEnergyOffset = -1;

  /// True when the bulk poromechanics kernel has reset the porosity and no enrichment (face bubble)
  /// increment has been added to it since: such an increment is added on top of the stored porosity,
  /// so adding it twice without a reset in between would count it twice.
  bool m_isPorosityReset = false;

};

}

#endif //GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSCONFORMINGFRACTURES_HPP_
