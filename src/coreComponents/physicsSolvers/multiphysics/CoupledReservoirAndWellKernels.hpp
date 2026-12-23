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
 * @file ThermalCompositionalMultiphaseWellKernels.hpp
 */

#ifndef GEOS_PHYSICSSOLVERS_MULTIPHYSICS_COUPLEDRESERVOIRANDWELLS_HPP
#define GEOS_PHYSICSSOLVERS_MULTIPHYSICS_COUPLEDRESERVOIRANDWELLS_HPP


#include "common/DataTypes.hpp"
#include "common/GEOS_RAJA_Interface.hpp"
#include "constitutive/fluid/multifluid/Layouts.hpp"
#include "mesh/PerforationFields.hpp"
#include "physicsSolvers/fluidFlow/wells/kernels/CompositionalMultiphaseWellKernels.hpp"
#include "physicsSolvers/fluidFlow/wells/CompositionalMultiphaseWellFields.hpp"
#include "physicsSolvers/fluidFlow/wells/WellTags.hpp"
#include "physicsSolvers/fluidFlow/wells/WellFields.hpp"
namespace geos
{

namespace coupledReservoirAndWellKernels
{

using namespace constitutive;

/**
 * @struct CrossflowDetectionKernel
 * @brief Count the open perforations where the fluid flows against the well type
 */
struct CrossflowDetectionKernel
{
  /**
   * @brief Launch the kernel
   * @tparam POLICY the policy used in the RAJA kernel
   * @param[in] numComps the number of fluid components
   * @param[in] isProducer flag indicating whether the well is a producer
   * @param[in] perforationData the perforation data of the well
   * @return the number of perforations with crossflow on this rank
   */
  template< typename POLICY >
  static integer
  launch( integer const numComps,
          bool const isProducer,
          PerforationData const & perforationData )
  {
    arrayView2d< real64 const > const compPerfRate = perforationData.getField< fields::well::compPerforationRate >();
    arrayView1d< integer const > const perfStatus = perforationData.getField< fields::perforation::perforationStatus >();

    // a positive rate is from the reservoir into the well: crossflow for an injector, normal flow for a producer
    real64 const sign = isProducer ? -1.0 : 1.0;

    RAJA::ReduceSum< ReducePolicy< POLICY >, integer > numCrossflowPerforations( 0 );
    forAll< POLICY >( perforationData.size(), [=] GEOS_HOST_DEVICE ( localIndex const iperf )
    {
      bool isCrossflow = false;
      for( integer ic = 0; ic < numComps; ++ic )
      {
        isCrossflow = isCrossflow || ( sign * compPerfRate[iperf][ic] > LvArray::NumericLimits< real64 >::epsilon );
      }
      if( perfStatus[iperf] && isCrossflow )
      {
        numCrossflowPerforations += 1;
      }
    } );
    return numCrossflowPerforations.get();
  }
};

/**
 * @class FaceBasedAssemblyKernel
 * @tparam NUM_COMP number of fluid components
 * @brief Define the interface for the assembly kernel in charge of flux terms
 */
template< integer NC, integer IS_THERMAL >
class IsothermalCompositionalMultiPhaseFluxKernel
{
public:

  /// Compile time value for the number of components
  static constexpr integer numComp = NC;
  static constexpr integer resNumDOF  = NC+1+IS_THERMAL;

  // Well jacobian column and row indicies
  using WJ_COFFSET = compositionalMultiphaseWellKernels::ColOffset_WellJac< NC, IS_THERMAL >;
  using WJ_ROFFSET = compositionalMultiphaseWellKernels::RowOffset_WellJac< NC, IS_THERMAL >;

  using ROFFSET = compositionalMultiphaseWellKernels::RowOffset;
  using COFFSET = compositionalMultiphaseWellKernels::ColOffset;

  using CP_Deriv = multifluid::DerivativeOffsetC< NC, IS_THERMAL >;

  using TAG = compositionalMultiphaseWellKernels::SubRegionTag;



  /// Compute time value for the number of degrees of freedom
  static constexpr integer numDof = WJ_COFFSET::nDer;

  /// Compile time value for the number of equations except volume and momentum
  static constexpr integer numEqn = WJ_ROFFSET::nEqn - 2;

  /**
   * @brief Constructor for the kernel interface
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] stencilWrapper reference to the stencil wrapper
   * @param[in] dofNumberAccessor
   * @param[in] compFlowAccessors
   * @param[in] multiFluidAccessors
   * @param[in] capPressureAccessors
   * @param[in] permeabilityAccessors
   * @param[in] dt time step size
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   * @param[in] kernelFlags flags packed together
   */
  IsothermalCompositionalMultiPhaseFluxKernel( real64 const dt,
                                               globalIndex const rankOffset,
                                               string const wellDofKey,
                                               WellElementSubRegion const & subRegion,
                                               ElementRegionManager::ElementViewConst< arrayView1d< globalIndex const > > const resDofNumber,
                                               PerforationData const * const perforationData,
                                               MultiFluidBase const & fluid,

                                               arrayView1d< real64 > const & localRhs,
                                               CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                               BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags )
    :
    m_dt( dt ),
    m_numPhases ( fluid.numFluidPhases()),
    m_rankOffset( rankOffset ),
    m_compPerfRate( perforationData->getField< fields::well::compPerforationRate >() ),
    m_dCompPerfRate( perforationData->getField< fields::well::dCompPerforationRate >() ),
    m_perfWellElemIndex( perforationData->getField< fields::perforation::wellElementIndex >() ),
    m_perfStatus( perforationData->getField< fields::perforation::perforationStatus >() ),
    m_wellElemDofNumber( subRegion.getReference< array1d< globalIndex > >( wellDofKey ) ),
    m_resElemDofNumber( resDofNumber ),
    m_resElementRegion( perforationData->getField< fields::perforation::reservoirElementRegion >() ),
    m_resElementSubRegion( perforationData->getField< fields::perforation::reservoirElementSubRegion >() ),
    m_resElementIndex( perforationData->getField< fields::perforation::reservoirElementIndex >() ),
    m_localRhs( localRhs ),
    m_localMatrix( localMatrix ),
    m_useTotalMassEquation ( kernelFlags.isSet( isothermalCompositionalMultiphaseBaseKernels::KernelFlags::TotalMassEquation ) )
  { }


  /**
   * @brief Compute the local flux contributions to the residual and Jacobian
   * @tparam FUNC the type of the function that can be used to customize the computation of the phase fluxes
   * @param[in] ie the element index
   * @param[inout] stack the stack variables
   * @param[in] compFluxKernelOp the function used to customize the computation of the component fluxes
   */

  template< typename FUNC = NoOpFunc >
  GEOS_HOST_DEVICE
  inline
  void computeFlux( localIndex const iperf,
                    FUNC && compFluxKernelOp = NoOpFunc{} ) const
  {

    using namespace compositionalMultiphaseUtilities;
    if( m_perfStatus[iperf ] )
    {
      // local working variables and arrays
      stackArray1d< localIndex, 2* numComp > eqnRowIndices( 2 * numComp );
      stackArray1d< globalIndex, 2*resNumDOF > dofColIndices( 2 * resNumDOF );

      stackArray1d< real64, 2 * numComp > localPerf( 2 * numComp );
      stackArray2d< real64, 2 * resNumDOF * 2 * numComp > localPerfJacobian( 2 * numComp, 2 * resNumDOF );

      // get the reservoir (sub)region and element indices
      localIndex const er  = m_resElementRegion[iperf];
      localIndex const esr = m_resElementSubRegion[iperf];
      localIndex const ei  = m_resElementIndex[iperf];

      // get the well element index for this perforation
      localIndex const iwelem = m_perfWellElemIndex[iperf];
      globalIndex const resOffset = m_resElemDofNumber[er][esr][ei];
      globalIndex const wellElemOffset = m_wellElemDofNumber[iwelem];

      for( integer ic = 0; ic < numComp; ++ic )
      {
        eqnRowIndices[TAG::RES * numComp + ic] = LvArray::integerConversion< localIndex >( resOffset - m_rankOffset ) + ic;
        eqnRowIndices[TAG::WELL * numComp + ic] = LvArray::integerConversion< localIndex >( wellElemOffset - m_rankOffset ) + WJ_ROFFSET::MASSBAL + ic;
      }
      // Note res and well have same col lineup for P and compdens
      for( integer jdof = 0; jdof < NC+1; ++jdof )
      {
        dofColIndices[TAG::RES * resNumDOF + jdof] = resOffset + jdof;
        dofColIndices[TAG::WELL * resNumDOF + jdof] = wellElemOffset + WJ_COFFSET::dP + jdof;
      }
      // For temp its different
      if constexpr ( IS_THERMAL )
      {
        dofColIndices[TAG::RES * resNumDOF + NC+1 ] = resOffset + NC+1;
        dofColIndices[TAG::WELL * resNumDOF + NC+1 ] = wellElemOffset + WJ_COFFSET::dT;
      }
      // populate local flux vector and derivatives
      for( integer ic = 0; ic < numComp; ++ic )
      {
        localPerf[TAG::RES * numComp + ic] = m_dt * m_compPerfRate[iperf][ic];
        localPerf[TAG::WELL * numComp + ic] = -m_dt * m_compPerfRate[iperf][ic];

        for( integer ke = 0; ke < 2; ++ke )
        {
          localIndex localDofIndexPres = ke * resNumDOF;

          localPerfJacobian[TAG::RES * numComp + ic][localDofIndexPres] = m_dt *  m_dCompPerfRate[iperf][ke][ic][CP_Deriv::dP];
          localPerfJacobian[TAG::WELL * numComp + ic][localDofIndexPres] = -m_dt *  m_dCompPerfRate[iperf][ke][ic][CP_Deriv::dP];
          for( integer jc = 0; jc < numComp; ++jc )
          {
            localIndex const localDofIndexComp = localDofIndexPres + jc + 1;

            localPerfJacobian[TAG::RES * numComp + ic][localDofIndexComp] = m_dt * m_dCompPerfRate[iperf][ke][ic][CP_Deriv::dC+jc];
            localPerfJacobian[TAG::WELL * numComp + ic][localDofIndexComp] = -m_dt * m_dCompPerfRate[iperf][ke][ic][CP_Deriv::dC+jc];
          }
          if constexpr ( IS_THERMAL )
          {
            localIndex localDofIndexTemp  = localDofIndexPres + NC + 1;
            localPerfJacobian[TAG::RES * numComp + ic][localDofIndexTemp] = m_dt *  m_dCompPerfRate[iperf][ke][ic][CP_Deriv::dT];
            localPerfJacobian[TAG::WELL * numComp + ic][localDofIndexTemp] = -m_dt *  m_dCompPerfRate[iperf][ke][ic][CP_Deriv::dT];
          }
        }
      }

      if( m_useTotalMassEquation )
      {
        // Apply equation/variable change transformation(s)
        stackArray1d< real64, 2 * resNumDOF > work( 2 * resNumDOF );
        shiftBlockRowsAheadByOneAndReplaceFirstRowWithColumnSum( numComp, numComp, resNumDOF * 2, 2, localPerfJacobian, work );
        shiftBlockElementsAheadByOneAndReplaceFirstElementWithSum( numComp, numComp, 2, localPerf );
      }

      for( localIndex i = 0; i < localPerf.size(); ++i )
      {
        if( eqnRowIndices[i] >= 0 && eqnRowIndices[i] < m_localMatrix.numRows() )
        {
          m_localMatrix.addToRowBinarySearchUnsorted< parallelDeviceAtomic >( eqnRowIndices[i],
                                                                              dofColIndices.data(),
                                                                              localPerfJacobian[i].dataIfContiguous(),
                                                                              2 * resNumDOF );
          RAJA::atomicAdd( parallelDeviceAtomic{}, &m_localRhs[eqnRowIndices[i]], localPerf[i] );
        }
      }
      compFluxKernelOp( resOffset, wellElemOffset, dofColIndices, iwelem );
    }
  }


  /**
   * @brief Performs the kernel launch
   * @tparam POLICY the policy used in the RAJA kernels
   * @tparam KERNEL_TYPE the kernel type
   * @param[in] numElements the number of elements
   * @param[inout] kernelComponent the kernel component providing access to setup/compute/complete functions and stack
   * variables
   */
  template< typename POLICY, typename KERNEL_TYPE >
  static void
  launch( localIndex const numElements,
          KERNEL_TYPE const & kernelComponent )
  {
    GEOS_MARK_FUNCTION;
    forAll< POLICY >( numElements, [=] GEOS_HOST_DEVICE ( localIndex const ie )
    {
      kernelComponent.computeFlux( ie );

    } );
  }

protected:

  /// Time step size
  real64 const m_dt;

  /// Number of phases
  integer const m_numPhases;

  globalIndex const m_rankOffset;
  // Perfoation variables
  arrayView2d< real64 const > const m_compPerfRate;
  arrayView4d< real64 const > const m_dCompPerfRate;
  arrayView1d< localIndex const > const m_perfWellElemIndex;
  arrayView1d< integer const > const m_perfStatus;
  // Element region, subregion, index
  arrayView1d< globalIndex const > const m_wellElemDofNumber;
  ElementRegionManager::ElementViewConst< arrayView1d< globalIndex const > > const m_resElemDofNumber;
  arrayView1d< localIndex const > const m_resElementRegion;
  arrayView1d< localIndex const > const m_resElementSubRegion;
  arrayView1d< localIndex const > const m_resElementIndex;

  // RHS and Jacobian
  arrayView1d< real64 > const m_localRhs;
  CRSMatrixView< real64, globalIndex const >  m_localMatrix;

  integer const m_useTotalMassEquation;
};

/**
 * @class FaceBasedAssemblyKernelFactory
 */
class IsothermalCompositionalMultiPhaseFluxKernelFactory
{
public:

  /**
   * @brief Create a new kernel and launch
   * @tparam POLICY the policy used in the RAJA kernel
   * @param[in] numComps the number of fluid components
   * @param[in] dt time step size
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] useTotalMassEquation flag specifying whether to replace one component bal eqn with total mass eqn
   * @param[in] dofKey string to get the element degrees of freedom numbers
   * @param[in] wellControls object holding well control/constraint information
   * @param[in] subregion well subregion
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   */
  template< typename POLICY >
  static void
  createAndLaunch( integer const numComps,
                   real64 const dt,
                   globalIndex const rankOffset,
                   string const wellDofKey,
                   WellElementSubRegion const & subRegion,
                   ElementRegionManager::ElementViewConst< arrayView1d< globalIndex const > > const resDofNumber,
                   PerforationData const * const perforationData,
                   MultiFluidBase const & fluid,
                   BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags,
                   arrayView1d< real64 > const & localRhs,
                   CRSMatrixView< real64, globalIndex const > const & localMatrix
                   )
  {
    isothermalCompositionalMultiphaseBaseKernels::internal::kernelLaunchSelectorCompSwitch( numComps, [&]( auto NC )
    {
      integer constexpr NUM_COMP = NC();

      using kernelType = IsothermalCompositionalMultiPhaseFluxKernel< NUM_COMP, 0 >;
      kernelType kernel( dt, rankOffset, wellDofKey, subRegion, resDofNumber, perforationData,
                         fluid, localRhs, localMatrix, kernelFlags );
      kernelType::template launch< POLICY >( perforationData->size(), kernel );
    } );

  }
};

/**
 * @class FaceBasedAssemblyKernel
 * @tparam NUM_COMP number of fluid components
 * @brief Define the interface for the assembly kernel in charge of flux terms
 */
template< integer NC, integer IS_THERMAL >
class IsothermalCompositionalMultiPhaseWellFluxKernel
{
public:

  /// Compile time value for the number of components
  static constexpr integer numComp = NC;
  static constexpr integer resNumDOF  = NC+1+IS_THERMAL;

  // Well jacobian column and row indicies
  using WJ_COFFSET = compositionalMultiphaseWellKernels::ColOffset_WellJac< NC, IS_THERMAL >;
  using WJ_ROFFSET = compositionalMultiphaseWellKernels::RowOffset_WellJac< NC, IS_THERMAL >;

  using ROFFSET = compositionalMultiphaseWellKernels::RowOffset;
  using COFFSET = compositionalMultiphaseWellKernels::ColOffset;

  using CP_Deriv = multifluid::DerivativeOffsetC< NC, IS_THERMAL >;

  using TAG = compositionalMultiphaseWellKernels::SubRegionTag;



  /// Compute time value for the number of degrees of freedom
  static constexpr integer numDof = WJ_COFFSET::nDer;

  /// Compile time value for the number of equations except volume and momentum
  static constexpr integer numEqn = WJ_ROFFSET::nEqn - 2;

  /**
   * @brief Constructor for the kernel interface
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] stencilWrapper reference to the stencil wrapper
   * @param[in] dofNumberAccessor
   * @param[in] compFlowAccessors
   * @param[in] multiFluidAccessors
   * @param[in] capPressureAccessors
   * @param[in] permeabilityAccessors
   * @param[in] dt time step size
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   * @param[in] kernelFlags flags packed together
   */
  IsothermalCompositionalMultiPhaseWellFluxKernel( real64 const dt,
                                                   globalIndex const rankOffset,
                                                   string const wellDofKey,
                                                   WellElementSubRegion const & subRegion,
                                                   PerforationData const * const perforationData,
                                                   MultiFluidBase const & fluid,
                                                   arrayView1d< real64 > const & localRhs,
                                                   CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                   BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags )
    :
    m_dt( dt ),
    m_numPhases ( fluid.numFluidPhases()),
    m_rankOffset( rankOffset ),
    m_compPerfRate( perforationData->getField< fields::well::compPerforationRate >() ),
    m_dCompPerfRate( perforationData->getField< fields::well::dCompPerforationRate >() ),
    m_perfWellElemIndex( perforationData->getField< fields::perforation::wellElementIndex >() ),
    m_wellElemDofNumber( subRegion.getReference< array1d< globalIndex > >( wellDofKey ) ),
    m_localRhs( localRhs ),
    m_localMatrix( localMatrix ),
    m_useTotalMassEquation ( kernelFlags.isSet( isothermalCompositionalMultiphaseBaseKernels::KernelFlags::TotalMassEquation ) )
  { }


  /**
   * @brief Compute the local flux contributions to the residual and Jacobian
   * @tparam FUNC the type of the function that can be used to customize the computation of the phase fluxes
   * @param[in] ie the element index
   * @param[inout] stack the stack variables
   * @param[in] compFluxKernelOp the function used to customize the computation of the component fluxes
   */

  template< typename FUNC = NoOpFunc >
  GEOS_HOST_DEVICE
  inline
  void computeFlux( localIndex const iperf,
                    FUNC && compFluxKernelOp = NoOpFunc{} ) const
  {

    using namespace compositionalMultiphaseUtilities;
    // local working variables and arrays
    stackArray1d< localIndex, numComp > eqnRowIndices( numComp );
    stackArray1d< globalIndex, resNumDOF > dofColIndices( resNumDOF );

    stackArray1d< real64, numComp > localPerf( numComp );
    stackArray2d< real64, numComp *resNumDOF > localPerfJacobian( numComp, resNumDOF );

    // get the reservoir (sub)region and element indices
    //localIndex const er  = m_resElementRegion[iperf];
    //localIndex const esr = m_resElementSubRegion[iperf];
    //localIndex const ei  = m_resElementIndex[iperf];

    // get the well element index for this perforation
    localIndex const iwelem = m_perfWellElemIndex[iperf];
    //globalIndex const resOffset = m_resElemDofNumber[er][esr][ei];
    globalIndex const wellElemOffset = m_wellElemDofNumber[iwelem];

    for( integer ic = 0; ic < numComp; ++ic )
    {
      eqnRowIndices[ ic] = LvArray::integerConversion< localIndex >( wellElemOffset - m_rankOffset ) + WJ_ROFFSET::MASSBAL + ic;
    }
    for( integer jdof = 0; jdof < NC+1; ++jdof )
    {
      dofColIndices[ jdof] = wellElemOffset + WJ_COFFSET::dP + jdof;
    }
    // For temp its different
    if constexpr ( IS_THERMAL )
    {
      dofColIndices[ NC+1 ] = wellElemOffset + WJ_COFFSET::dT;
    }
    // populate local flux vector and derivatives

    for( integer ic = 0; ic < numComp; ++ic )
    {
      localPerf[ic] = -m_dt * m_compPerfRate[iperf][ic];
    }
    for( integer ic = 0; ic < numComp; ++ic )
    {
      localIndex localDofIndexPres = 0;

      localPerfJacobian[ic][localDofIndexPres] = -m_dt *  m_dCompPerfRate[iperf][TAG::WELL ][ic][CP_Deriv::dP];
      for( integer jc = 0; jc < numComp; ++jc )
      {
        localIndex const localDofIndexComp = localDofIndexPres + jc + 1;

        localPerfJacobian[ic][localDofIndexComp] = -m_dt * m_dCompPerfRate[iperf][TAG::WELL ][ic][CP_Deriv::dC+jc];
      }
      if constexpr ( IS_THERMAL )
      {
        localIndex localDofIndexTemp  = localDofIndexPres + NC + 1;
        localPerfJacobian[ic][localDofIndexTemp] = -m_dt *  m_dCompPerfRate[iperf][TAG::WELL ][ic][CP_Deriv::dT];
      }
    }

    if( m_useTotalMassEquation )
    {
      stackArray1d< real64, resNumDOF > work( resNumDOF );
      shiftBlockRowsAheadByOneAndReplaceFirstRowWithColumnSum( numComp, numComp, resNumDOF, 1, localPerfJacobian, work );

      // Apply equation/variable change transformation(s)
      shiftBlockElementsAheadByOneAndReplaceFirstElementWithSum( numComp, numComp, 1, localPerf );
    }

    for( localIndex i = 0; i < localPerf.size(); ++i )
    {
      if( eqnRowIndices[i] >= 0 && eqnRowIndices[i] < m_localMatrix.numRows() )
      {
        m_localMatrix.addToRowBinarySearchUnsorted< parallelDeviceAtomic >( eqnRowIndices[i],
                                                                            dofColIndices.data(),
                                                                            localPerfJacobian[i].dataIfContiguous(),
                                                                            resNumDOF );
        RAJA::atomicAdd( parallelDeviceAtomic{}, &m_localRhs[eqnRowIndices[i]], localPerf[i] );
      }
    }

    compFluxKernelOp( wellElemOffset, iwelem, dofColIndices );

  }


/**
 * @brief Performs the kernel launch
 * @tparam POLICY the policy used in the RAJA kernels
 * @tparam KERNEL_TYPE the kernel type
 * @param[in] numElements the number of elements
 * @param[inout] kernelComponent the kernel component providing access to setup/compute/complete functions and stack
 * variables
 */
  template< typename POLICY, typename KERNEL_TYPE >
  static void
  launch( localIndex const numElements,
          KERNEL_TYPE const & kernelComponent )
  {
    GEOS_MARK_FUNCTION;
    forAll< POLICY >( numElements, [=] GEOS_HOST_DEVICE ( localIndex const ie )
    {
      kernelComponent.computeFlux( ie );

    } );
  }

protected:

/// Time step size
  real64 const m_dt;

/// Number of phases
  integer const m_numPhases;

  globalIndex const m_rankOffset;
// Perfoation variables
  arrayView2d< real64 const > const m_compPerfRate;
  arrayView4d< real64 const > const m_dCompPerfRate;
  arrayView1d< localIndex const > const m_perfWellElemIndex;

// Element region, subregion, index
  arrayView1d< globalIndex const > const m_wellElemDofNumber;

// RHS and Jacobian
  arrayView1d< real64 > const m_localRhs;
  CRSMatrixView< real64, globalIndex const >  m_localMatrix;

  integer const m_useTotalMassEquation;
};

/**
 * @class FaceBasedAssemblyKernelFactory
 */
class IsothermalCompositionalMultiPhaseWellFluxKernelFactory
{
public:

  /**
   * @brief Create a new kernel and launch
   * @tparam POLICY the policy used in the RAJA kernel
   * @param[in] numComps the number of fluid components
   * @param[in] dt time step size
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] useTotalMassEquation flag specifying whether to replace one component bal eqn with total mass eqn
   * @param[in] dofKey string to get the element degrees of freedom numbers
   * @param[in] wellControls object holding well control/constraint information
   * @param[in] subregion well subregion
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   */
  template< typename POLICY >
  static void
  createAndLaunch( integer const numComps,
                   real64 const dt,
                   globalIndex const rankOffset,
                   string const wellDofKey,
                   WellElementSubRegion const & subRegion,
                   PerforationData const * const perforationData,
                   MultiFluidBase const & fluid,
                   arrayView1d< real64 > const & localRhs,
                   CRSMatrixView< real64, globalIndex const > const & localMatrix,
                   BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags )
  {
    isothermalCompositionalMultiphaseBaseKernels::internal::kernelLaunchSelectorCompSwitch( numComps, [&]( auto NC )
    {
      integer constexpr NUM_COMP = NC();

      using kernelType = IsothermalCompositionalMultiPhaseWellFluxKernel< NUM_COMP, 0 >;
      kernelType kernel( dt, rankOffset, wellDofKey, subRegion, perforationData,
                         fluid, localRhs, localMatrix, kernelFlags );
      kernelType::template launch< POLICY >( perforationData->size(), kernel );
    } );

  }
};
/********************************************************/
/**
 * @class FaceBasedAssemblyKernel
 * @tparam NUM_COMP number of fluid components
 * @brief Define the interface for the assembly kernel in charge of flux terms
 */
template< integer NC, integer IS_THERMAL >
class ThermalCompositionalMultiPhaseFluxKernel : public IsothermalCompositionalMultiPhaseFluxKernel< NC, IS_THERMAL >
{
public:
  using Base = IsothermalCompositionalMultiPhaseFluxKernel< NC, IS_THERMAL >;
  /// Compile time value for the number of components
  static constexpr integer numComp = NC;
  static constexpr integer resNumDOF  = NC+1+IS_THERMAL;

  // Well jacobian column and row indicies
  using WJ_COFFSET = compositionalMultiphaseWellKernels::ColOffset_WellJac< NC, IS_THERMAL >;
  using WJ_ROFFSET = compositionalMultiphaseWellKernels::RowOffset_WellJac< NC, IS_THERMAL >;

  using ROFFSET = compositionalMultiphaseWellKernels::RowOffset;
  using COFFSET = compositionalMultiphaseWellKernels::ColOffset;

  using CP_Deriv = multifluid::DerivativeOffsetC< NC, IS_THERMAL >;

  using TAG = compositionalMultiphaseWellKernels::SubRegionTag;

  using Base::m_dt;
  using Base::m_localRhs;
  using Base::m_localMatrix;
  using Base::m_rankOffset;



  /// Compute time value for the number of degrees of freedom
  static constexpr integer numDof = WJ_COFFSET::nDer;

  /// Compile time value for the number of equations except volume and momentum
  static constexpr integer numEqn = WJ_ROFFSET::nEqn - 2;

  /**
   * @brief Constructor for the kernel interface
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] stencilWrapper reference to the stencil wrapper
   * @param[in] dofNumberAccessor
   * @param[in] compFlowAccessors
   * @param[in] multiFluidAccessors
   * @param[in] capPressureAccessors
   * @param[in] permeabilityAccessors
   * @param[in] dt time step size
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   * @param[in] kernelFlags flags packed together
   */
  ThermalCompositionalMultiPhaseFluxKernel( real64 const dt,
                                            bool const thermalEffectsEnabled,
                                            integer const isProducer,
                                            globalIndex const rankOffset,
                                            string const wellDofKey,
                                            WellElementSubRegion const & subRegion,
                                            ElementRegionManager::ElementViewConst< arrayView1d< globalIndex const > > const resDofNumber,
                                            PerforationData const * const perforationData,
                                            MultiFluidBase const & fluid,
                                            arrayView1d< real64 > const & localRhs,
                                            CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                            BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags )
    : Base( dt,
            rankOffset,
            wellDofKey,
            subRegion,
            resDofNumber,
            perforationData,
            fluid,
            localRhs,
            localMatrix,
            kernelFlags ),
    m_thermalEffectsEnabled( thermalEffectsEnabled ),
    m_isProducer( isProducer ),
    m_globalWellElementIndex( subRegion.getGlobalWellElementIndex() ),
    m_energyPerfFlux( perforationData->getField< fields::well::energyPerforationFlux >()),
    m_dEnergyPerfFlux( perforationData->getField< fields::well::dEnergyPerforationFlux >())

  { }


  /**
   * @brief Compute the local flux contributions to the residual and Jacobian
   * @tparam FUNC the type of the function that can be used to customize the computation of the phase fluxes
   * @param[in] ie the element index
   * @param[inout] stack the stack variables
   * @param[in] compFluxKernelOp the function used to customize the computation of the component fluxes
   */

  GEOS_HOST_DEVICE
  inline
  void computeFlux( localIndex const iperf ) const
  {
    Base::computeFlux( iperf, [&] ( globalIndex const & resOffset,
                                    globalIndex const & wellElemOffset,
                                    stackArray1d< globalIndex, 2*resNumDOF > & dofColIndices,
                                    localIndex const iwelem )
    {
      if( !m_thermalEffectsEnabled )
        return;
      // The top injector segment uses a fixed temperature BC on the well side,
      // so skip only the well energy row while still assembling the reservoir
      // energy flux from the injected mass.
      bool const isTopInjectorElement = !m_isProducer && m_globalWellElementIndex[iwelem] == 0;
      // local working variables and arrays
      stackArray1d< localIndex, 2* numComp > eqnRowIndices( 2* numComp );

      stackArray1d< real64, 2 * numComp > localPerf( 2 );
      stackArray2d< real64, 2 * resNumDOF * 2 * numComp > localPerfJacobian( 2, 2 * resNumDOF );


      // equantion offsets - note res and well have different equation lineups
      eqnRowIndices[TAG::RES  ] = LvArray::integerConversion< localIndex >( resOffset - m_rankOffset )      + NC + 1;
      eqnRowIndices[TAG::WELL ] = LvArray::integerConversion< localIndex >( wellElemOffset - m_rankOffset ) + WJ_ROFFSET::ENERGYBAL;

      // populate local flux vector and derivatives
      localPerf[TAG::RES  ]   = m_dt * m_energyPerfFlux[iperf];
      localPerf[TAG::WELL ]   = isTopInjectorElement ? 0.0 : -m_dt * m_energyPerfFlux[iperf];

      for( integer ke = 0; ke < 2; ++ke )
      {
        localIndex localDofIndexPres = ke * resNumDOF;
        localPerfJacobian[TAG::RES  ][localDofIndexPres] = m_dt *  m_dEnergyPerfFlux[iperf][ke][CP_Deriv::dP];
        localPerfJacobian[TAG::RES ][localDofIndexPres+NC+1] = m_dt * m_dEnergyPerfFlux[iperf][ke][CP_Deriv::dT];

        // populate local flux vector and derivatives
        for( integer ic = 0; ic < numComp; ++ic )
        {
          localIndex const localDofIndexComp = localDofIndexPres + ic + 1;
          localPerfJacobian[TAG::RES ][localDofIndexComp] = m_dt * m_dEnergyPerfFlux[iperf][ke][CP_Deriv::dC+ic];
          localPerfJacobian[TAG::WELL][localDofIndexComp] = isTopInjectorElement ? 0.0 : -m_dt * m_dEnergyPerfFlux[iperf][ke][CP_Deriv::dC+ic];
        }

        if( !isTopInjectorElement )
        {
          localPerfJacobian[TAG::WELL ][localDofIndexPres] =  -m_dt *  m_dEnergyPerfFlux[iperf][ke][CP_Deriv::dP];
          localPerfJacobian[TAG::WELL][localDofIndexPres+NC+1] =   -m_dt * m_dEnergyPerfFlux[iperf][ke][CP_Deriv::dT];
        }
      }


      for( localIndex i = 0; i < localPerf.size(); ++i )
      {
        if( eqnRowIndices[i] >= 0 && eqnRowIndices[i] < m_localMatrix.numRows() )
        {
          m_localMatrix.template addToRowBinarySearchUnsorted< parallelDeviceAtomic >( eqnRowIndices[i],
                                                                                       dofColIndices.data(),
                                                                                       localPerfJacobian[i].dataIfContiguous(),
                                                                                       2 * resNumDOF );
          RAJA::atomicAdd( parallelDeviceAtomic{}, &m_localRhs[eqnRowIndices[i]], localPerf[i] );
        }
      }
    } );
  }


  /**
   * @brief Performs the kernel launch
   * @tparam POLICY the policy used in the RAJA kernels
   * @tparam KERNEL_TYPE the kernel type
   * @param[in] numElements the number of elements
   * @param[inout] kernelComponent the kernel component providing access to setup/compute/complete functions and stack
   * variables
   */
  template< typename POLICY, typename KERNEL_TYPE >
  static void
  launch( localIndex const numElements,
          KERNEL_TYPE const & kernelComponent )
  {
    GEOS_MARK_FUNCTION;
    forAll< POLICY >( numElements, [=] GEOS_HOST_DEVICE ( localIndex const ie )
    {
      kernelComponent.computeFlux( ie );

    } );
  }

protected:
  /// Flag specifying whether thermal effects are enabled
  bool const m_thermalEffectsEnabled;

  /// Well type
  integer const m_isProducer;

  /// Global index of local element
  arrayView1d< globalIndex const >  m_globalWellElementIndex;

  /// Views on energy flux
  arrayView1d< real64 const > const m_energyPerfFlux;
  arrayView3d< real64 const > const m_dEnergyPerfFlux;
};

/**
 * @class ThermalCompositionalMultiPhaseFluxKernelFactory
 */
class ThermalCompositionalMultiPhaseFluxKernelFactory
{
public:

  /**
   * @brief Create a new kernel and launch
   * @tparam POLICY the policy used in the RAJA kernel
   * @param[in] numComps the number of fluid components
   * @param[in] dt time step size
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] useTotalMassEquation flag specifying whether to replace one component bal eqn with total mass eqn
   * @param[in] dofKey string to get the element degrees of freedom numbers
   * @param[in] wellControls object holding well control/constraint information
   * @param[in] subregion well subregion
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   */
  template< typename POLICY >
  static void
  createAndLaunch( integer const numComps,
                   integer const thermalEffectsEnabled,
                   integer const isProducer,
                   real64 const dt,
                   globalIndex const rankOffset,
                   string const wellDofKey,
                   WellElementSubRegion const & subRegion,
                   ElementRegionManager::ElementViewConst< arrayView1d< globalIndex const > > const resDofNumber,
                   PerforationData const * const perforationData,
                   MultiFluidBase const & fluid,
                   BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags,
                   arrayView1d< real64 > const & localRhs,
                   CRSMatrixView< real64, globalIndex const > const & localMatrix
                   )
  {
    isothermalCompositionalMultiphaseBaseKernels::internal::kernelLaunchSelectorCompSwitch( numComps, [&]( auto NC )
    {
      integer constexpr NUM_COMP = NC();

      using kernelType = ThermalCompositionalMultiPhaseFluxKernel< NUM_COMP, 1 >;
      kernelType kernel( dt, thermalEffectsEnabled, isProducer, rankOffset, wellDofKey, subRegion, resDofNumber, perforationData,
                         fluid, localRhs, localMatrix, kernelFlags );
      kernelType::template launch< POLICY >( perforationData->size(), kernel );
    } );

  }
};

/********************************************************/
/**
 * @class FaceBasedAssemblyKernel
 * @tparam NUM_COMP number of fluid components
 * @brief Define the interface for the assembly kernel in charge of flux terms
 */
template< integer NC, integer IS_THERMAL >
class ThermalCompositionalMultiPhaseWellFluxKernel : public IsothermalCompositionalMultiPhaseWellFluxKernel< NC, IS_THERMAL >
{
public:
  using Base = IsothermalCompositionalMultiPhaseWellFluxKernel< NC, IS_THERMAL >;
  /// Compile time value for the number of components
  static constexpr integer numComp = NC;
  static constexpr integer resNumDOF  = NC+1+IS_THERMAL;

  // Well jacobian column and row indicies
  using WJ_COFFSET = compositionalMultiphaseWellKernels::ColOffset_WellJac< NC, IS_THERMAL >;
  using WJ_ROFFSET = compositionalMultiphaseWellKernels::RowOffset_WellJac< NC, IS_THERMAL >;

  using ROFFSET = compositionalMultiphaseWellKernels::RowOffset;
  using COFFSET = compositionalMultiphaseWellKernels::ColOffset;

  using CP_Deriv = multifluid::DerivativeOffsetC< NC, IS_THERMAL >;

  using TAG = compositionalMultiphaseWellKernels::SubRegionTag;

  using Base::m_dt;
  using Base::m_localRhs;
  using Base::m_localMatrix;
  using Base::m_rankOffset;



  /// Compute time value for the number of degrees of freedom
  static constexpr integer numDof = WJ_COFFSET::nDer;

  /// Compile time value for the number of equations except volume and momentum
  static constexpr integer numEqn = WJ_ROFFSET::nEqn - 2;

  /**
   * @brief Constructor for the kernel interface
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] stencilWrapper reference to the stencil wrapper
   * @param[in] dofNumberAccessor
   * @param[in] compFlowAccessors
   * @param[in] multiFluidAccessors
   * @param[in] capPressureAccessors
   * @param[in] permeabilityAccessors
   * @param[in] dt time step size
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   * @param[in] kernelFlags flags packed together
   */
  ThermalCompositionalMultiPhaseWellFluxKernel( real64 const dt,
                                                bool const thermalEffectsEnabled,
                                                integer const isProducer,
                                                globalIndex const rankOffset,
                                                string const wellDofKey,
                                                WellElementSubRegion const & subRegion,
                                                PerforationData const * const perforationData,
                                                MultiFluidBase const & fluid,
                                                arrayView1d< real64 > const & localRhs,
                                                CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags )
    : Base( dt,
            rankOffset,
            wellDofKey,
            subRegion,
            perforationData,
            fluid,
            localRhs,
            localMatrix,
            kernelFlags ),
    m_thermalEffectsEnabled( thermalEffectsEnabled ),
    m_isProducer( isProducer ),
    m_globalWellElementIndex( subRegion.getGlobalWellElementIndex() ),
    m_energyPerfFlux( perforationData->getField< fields::well::energyPerforationFlux >()),
    m_dEnergyPerfFlux( perforationData->getField< fields::well::dEnergyPerforationFlux >())

  { }


  /**
   * @brief Compute the local flux contributions to the residual and Jacobian
   * @tparam FUNC the type of the function that can be used to customize the computation of the phase fluxes
   * @param[in] ie the element index
   * @param[inout] stack the stack variables
   * @param[in] compFluxKernelOp the function used to customize the computation of the component fluxes
   */

  GEOS_HOST_DEVICE
  inline
  void computeFlux( localIndex const iperf ) const
  {
    Base::computeFlux( iperf, [&] ( globalIndex const & wellElemOffset,
                                    localIndex const iwelem,
                                    stackArray1d< globalIndex, resNumDOF > & dofColIndices )
    {
      GEOS_UNUSED_VAR( dofColIndices );
      if( !m_thermalEffectsEnabled )   // tjb iso
        return;
      // No energy equation if top element and Injector
      // Top element defined by global index == 0
      // Assumption is global index == 0 is top segment with fixed temp BC
      if( !m_isProducer )
      {
        if( m_globalWellElementIndex[iwelem] == 0 )
          return;
      }
      // local working variables and arrays
      localIndex eqnRowIndices = LvArray::integerConversion< localIndex >( wellElemOffset - m_rankOffset ) + WJ_ROFFSET::ENERGYBAL;

      stackArray2d< real64, resNumDOF > localPerfJacobian( 1, resNumDOF );
      // populate local flux vector and derivatives

      real64 localPerf  =   -m_dt * m_energyPerfFlux[iperf];

      // std::cout << "Local perf: " << iperf << " " << localPerf << std::endl;
      localIndex localDofIndexPres = 0;
      localPerfJacobian [0][localDofIndexPres] = -m_dt *  m_dEnergyPerfFlux[iperf][TAG::WELL][CP_Deriv::dP];

      // populate local flux vector and derivatives
      for( integer ic = 0; ic < numComp; ++ic )
      {
        localIndex const localDofIndexComp = localDofIndexPres + ic + 1;
        localPerfJacobian [0][localDofIndexComp] = -m_dt * m_dEnergyPerfFlux[iperf][TAG::WELL ][CP_Deriv::dC+ic];
      }
      localPerfJacobian [0][localDofIndexPres+NC+1] = -m_dt * m_dEnergyPerfFlux[iperf][TAG::WELL ][CP_Deriv::dT];

      if( eqnRowIndices >= 0 && eqnRowIndices < m_localMatrix.numRows() )
      {
        // tjb iso
        m_localMatrix.template addToRowBinarySearchUnsorted< parallelDeviceAtomic >( eqnRowIndices,
                                                                                     dofColIndices.data(),
                                                                                     localPerfJacobian[0].dataIfContiguous(),
                                                                                     resNumDOF );
        RAJA::atomicAdd( parallelDeviceAtomic{}, &m_localRhs[eqnRowIndices], localPerf );
      }
    } );


  }


  /**
   * @brief Performs the kernel launch
   * @tparam POLICY the policy used in the RAJA kernels
   * @tparam KERNEL_TYPE the kernel type
   * @param[in] numElements the number of elements
   * @param[inout] kernelComponent the kernel component providing access to setup/compute/complete functions and stack
   * variables
   */
  template< typename POLICY, typename KERNEL_TYPE >
  static void
  launch( localIndex const numElements,
          KERNEL_TYPE const & kernelComponent )
  {
    GEOS_MARK_FUNCTION;
    forAll< POLICY >( numElements, [=] GEOS_HOST_DEVICE ( localIndex const ie )
    {
      kernelComponent.computeFlux( ie );

    } );
  }

protected:
  /// Thermal effects enabled
  bool const m_thermalEffectsEnabled;
  /// Well type
  integer const m_isProducer;

  /// Global index of local element
  arrayView1d< globalIndex const >  m_globalWellElementIndex;

  /// Views on energy flux
  arrayView1d< real64 const > const m_energyPerfFlux;
  arrayView3d< real64 const > const m_dEnergyPerfFlux;
};

/**
 * @class ThermalCompositionalMultiPhaseFluxWellKernelFactory
 */
class ThermalCompositionalMultiPhaseWellFluxKernelFactory
{
public:

  /**
   * @brief Create a new kernel and launch
   * @tparam POLICY the policy used in the RAJA kernel
   * @param[in] numComps the number of fluid components
   * @param[in] dt time step size
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] useTotalMassEquation flag specifying whether to replace one component bal eqn with total mass eqn
   * @param[in] dofKey string to get the element degrees of freedom numbers
   * @param[in] wellControls object holding well control/constraint information
   * @param[in] subregion well subregion
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   */
  template< typename POLICY >
  static void
  createAndLaunch( integer const numComps,
                   WellControls const & wellControls,
                   integer const isProducer,
                   real64 const dt,
                   globalIndex const rankOffset,
                   string const wellDofKey,
                   WellElementSubRegion const & subRegion,
                   PerforationData const * const perforationData,
                   MultiFluidBase const & fluid,
                   BitFlags< isothermalCompositionalMultiphaseBaseKernels::KernelFlags > kernelFlags,
                   arrayView1d< real64 > const & localRhs,
                   CRSMatrixView< real64, globalIndex const > const & localMatrix
                   )
  {
    isothermalCompositionalMultiphaseBaseKernels::internal::kernelLaunchSelectorCompSwitch( numComps, [&]( auto NC )
    {
      integer constexpr NUM_COMP = NC();

      using kernelType = ThermalCompositionalMultiPhaseWellFluxKernel< NUM_COMP, 1 >;
      kernelType kernel( dt, wellControls.thermalEffectsEnabled(), isProducer, rankOffset, wellDofKey, subRegion, perforationData,
                         fluid, localRhs, localMatrix, kernelFlags );
      kernelType::template launch< POLICY >( perforationData->size(), kernel );
    } );

  }
};

} // end namespace coupledReservoirAndWellKernels

} // end namespace geos

#endif // GEOS_PHYSICSSOLVERS_MULTIPHYSICS_COUPLEDRESERVOIRANDWELLS_HPP
