/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2024 Total, S.A
 * Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2018-2024 Chevron
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file MultiphasePoromechanicsConformingFractures.hpp
 */

#ifndef GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSKERNELS_MULTIPHASEPOROMECHANICSCONFORMINGFRACTURES_HPP
#define GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSKERNELS_MULTIPHASEPOROMECHANICSCONFORMINGFRACTURES_HPP

#include "physicsSolvers/multiphysics/poromechanicsKernels/ConformingFracturesFluxKernelBase.hpp"
#include "physicsSolvers/fluidFlow/kernels/compositional/FluxComputeKernel.hpp"
#include "physicsSolvers/fluidFlow/kernels/compositional/PhaseComponentFlux.hpp"

namespace geos
{

namespace multiphasePoromechanicsConformingFracturesKernels
{

/**
 * @class FluxComputeKernel
 * @brief Compositional multiphase flux kernel on the conforming fracture elements: assembles the fracture fluxes and
 *        stores their derivatives wrt the normal jump (through the hydraulic aperture) in dR_dAper.
 * @tparam NUM_EQN number of equations per element
 * @tparam NUM_DOF number of degrees of freedom per element
 */
template< integer NUM_EQN, integer NUM_DOF >
class FluxComputeKernel
  : public poromechanicsConformingFracturesKernels::
    ConformingFracturesFluxKernelBase< isothermalCompositionalMultiphaseFVMKernels::FluxComputeKernel< NUM_EQN, NUM_DOF, SurfaceElementStencilWrapper > >
{
public:

  /**
   * @brief The type for element-based data. Consists entirely of ArrayView's.
   *
   * Can be converted from ElementRegionManager::ElementViewConstAccessor
   * by calling .toView() or .toViewConst() on an accessor instance
   */
  template< typename VIEWTYPE >
  using ElementViewConst = ElementRegionManager::ElementViewConst< VIEWTYPE >;

  /// Alias for the abstract flux kernel base class
  using AbstractBase = isothermalCompositionalMultiphaseFVMKernels::FluxComputeKernelBase;
  /// Type of the accessor to the dof numbers
  using DofNumberAccessor = AbstractBase::DofNumberAccessor;
  /// Type of the accessors to the compositional flow fields
  using CompFlowAccessors = AbstractBase::CompFlowAccessors;
  /// Type of the accessors to the multiphase fluid fields
  using MultiFluidAccessors = AbstractBase::MultiFluidAccessors;
  /// Type of the accessors to the capillary pressure fields
  using CapPressureAccessors = AbstractBase::CapPressureAccessors;
  /// Type of the accessors to the permeability fields
  using PermeabilityAccessors = AbstractBase::PermeabilityAccessors;

  using AbstractBase::m_dt;
  using AbstractBase::m_dofNumber;
  using AbstractBase::m_gravCoef;
  using AbstractBase::m_pres;

  /// Alias for the base class
  using Base = poromechanicsConformingFracturesKernels::
                 ConformingFracturesFluxKernelBase< isothermalCompositionalMultiphaseFVMKernels::FluxComputeKernel< NUM_EQN, NUM_DOF, SurfaceElementStencilWrapper > >;
  /// Type of the accessors to the derivative of the fracture permeability wrt the displacement jump
  using FracturePermeabilityAccessors = typename Base::FracturePermeabilityAccessors;
  /// Type of the accessors to the hydraulic aperture and its derivative wrt the normal jump
  using FractureApertureAccessors = typename Base::FractureApertureAccessors;
  using Base::numDof;
  using Base::numEqn;
  using Base::maxNumElems;
  using Base::maxNumConns;
  using Base::maxStencilSize;
  using Base::m_stencilWrapper;
  using Base::m_seri;
  using Base::m_sesri;
  using Base::m_sei;
  using Base::numFluxSupportPoints;
  using Base::numComp;
  using Base::m_numPhases;
  using Base::m_kernelFlags;
  using Base::m_dR_dAper;

  using Base::m_permeability;
  using Base::m_dPerm_dPres;
  using Base::m_phaseMob;
  using Base::m_dPhaseMob;
  using Base::m_phaseVolFrac;
  using Base::m_dPhaseVolFrac;
  using Base::m_phaseCompFrac;
  using Base::m_dPhaseCompFrac;
  using Base::m_dCompFrac_dCompDens;
  using Base::m_phaseMassDens;
  using Base::m_dPhaseMassDens;
  using Base::m_phaseCapPressure;
  using Base::m_dPhaseCapPressure_dPhaseVolFrac;

  /**
   * @brief Constructor
   * @param numPhases the number of fluid phases
   * @param rankOffset the offset of my MPI rank
   * @param stencilWrapper reference to the stencil wrapper
   * @param dofNumberAccessor accessor to the flow dof numbers
   * @param compFlowAccessors accessor for wrappers registered by the flow solver
   * @param multiFluidAccessors accessor for wrappers registered by the multiphase fluid model
   * @param capPressureAccessors accessor for wrappers registered by the capillary pressure model
   * @param permeabilityAccessors accessor for wrappers registered by the permeability model
   * @param fracturePermeabilityAccessors accessors to the derivative of the fracture permeability wrt the displacement jump
   * @param fractureApertureAccessors accessors to the hydraulic aperture and its derivative wrt the normal jump
   * @param dt time step size
   * @param localMatrix the local CRS matrix
   * @param localRhs the local right-hand side vector
   * @param kernelFlags flags packed together
   * @param dR_dAper matrix of the derivatives of the fracture flow residuals wrt the normal jump
   */
  FluxComputeKernel( integer const numPhases,
                     globalIndex const rankOffset,
                     SurfaceElementStencilWrapper const & stencilWrapper,
                     DofNumberAccessor const & dofNumberAccessor,
                     CompFlowAccessors const & compFlowAccessors,
                     MultiFluidAccessors const & multiFluidAccessors,
                     CapPressureAccessors const & capPressureAccessors,
                     PermeabilityAccessors const & permeabilityAccessors,
                     FracturePermeabilityAccessors const & fracturePermeabilityAccessors,
                     FractureApertureAccessors const & fractureApertureAccessors,
                     real64 const dt,
                     CRSMatrixView< real64, globalIndex const > const & localMatrix,
                     arrayView1d< real64 > const & localRhs,
                     BitFlags< isothermalCompositionalMultiphaseFVMKernels::KernelFlags > kernelFlags,
                     CRSMatrixView< real64, localIndex const > const & dR_dAper )
    : Base( fracturePermeabilityAccessors,
            fractureApertureAccessors,
            dR_dAper,
            numPhases,
            rankOffset,
            stencilWrapper,
            dofNumberAccessor,
            compFlowAccessors,
            multiFluidAccessors,
            capPressureAccessors,
            permeabilityAccessors,
            dt,
            localMatrix,
            localRhs,
            kernelFlags )
  {}


  /**
   * @struct StackVariables
   * @brief Kernel variables (dof numbers, jacobian and residual) located on the stack
   */
  struct StackVariables : public Base::StackVariables
  {
public:

    /**
     * @brief Constructor for the stack variables
     * @param[in] size size of the stencil for this connection
     * @param[in] numElems number of elements for this connection
     */
    GEOS_HOST_DEVICE
    StackVariables( localIndex const size, localIndex numElems )
      : Base::StackVariables( size, numElems ),
      dFlux_dAperture( numComp, numElems, size )
    {}

    /// Derivatives of the component flux residuals of each element of the connection wrt the aperture of each
    /// element of the stencil, indexed by component, element and stencil element
    stackArray3d< real64, numEqn * maxNumElems * maxStencilSize > dFlux_dAperture;
  };

  /**
   * @brief Compute the local flux contributions to the residual and Jacobian
   * @tparam FUNC the type of the function that can be used to customize the computation of the flux
   * @param[in] iconn the connection index
   * @param[inout] stack the stack variables
   * @param[in] compFluxKernelOp the function used to customize the computation of the flux
   */
  template< typename FUNC = NoOpFunc >
  GEOS_HOST_DEVICE
  void computeFlux( localIndex const iconn,
                    StackVariables & stack,
                    FUNC && compFluxKernelOp = NoOpFunc{} ) const
  {
    Base::computeTransmissibilityAndApertureDerivatives( iconn, stack );

    localIndex k[numFluxSupportPoints];
    localIndex connectionIndex = 0;
    for( k[0] = 0; k[0] < stack.numConnectedElems; ++k[0] )
    {
      for( k[1] = k[0] + 1; k[1] < stack.numConnectedElems; ++k[1] )
      {
        /// cell indices
        localIndex const seri[numFluxSupportPoints]  = {m_seri( iconn, k[0] ), m_seri( iconn, k[1] )};
        localIndex const sesri[numFluxSupportPoints] = {m_sesri( iconn, k[0] ), m_sesri( iconn, k[1] )};
        localIndex const sei[numFluxSupportPoints]   = {m_sei( iconn, k[0] ), m_sei( iconn, k[1] )};

        // clear working arrays
        real64 compFlux[numComp]{};
        real64 dCompFlux_dP[numFluxSupportPoints][numComp]{};
        real64 dCompFlux_dC[numFluxSupportPoints][numComp][numComp]{};
        real64 dCompFlux_dTrans[numComp]{};

        real64 const trans[numFluxSupportPoints] = { stack.transmissibility[connectionIndex][0],
                                                     stack.transmissibility[connectionIndex][1] };

        real64 const dTrans_dPres[numFluxSupportPoints] = { stack.dTrans_dPres[connectionIndex][0],
                                                            stack.dTrans_dPres[connectionIndex][1] };

        //***** calculation of flux *****
        // loop over phases, compute and upwind phase flux and sum contributions to each component's flux
        for( integer ip = 0; ip < m_numPhases; ++ip )
        {
          // create local work arrays
          real64 potGrad = 0.0;
          real64 phaseFlux = 0.0;
          real64 dPhaseFlux_dP[numFluxSupportPoints]{};
          real64 dPhaseFlux_dC[numFluxSupportPoints][numComp]{};
          real64 dPhaseFlux_dTrans = 0.0;

          isothermalCompositionalMultiphaseFVMKernelUtilities::PPUPhaseFlux::compute< numComp, numFluxSupportPoints >
            ( m_numPhases,
            ip,
            m_kernelFlags.isSet( isothermalCompositionalMultiphaseFVMKernels::KernelFlags::CapPressure ),
            m_kernelFlags.isSet( isothermalCompositionalMultiphaseFVMKernels::KernelFlags::CheckPhasePresenceInGravity ),
            seri, sesri, sei,
            trans,
            dTrans_dPres,
            m_pres,
            m_gravCoef,
            m_phaseMob, m_dPhaseMob,
            m_phaseVolFrac, m_dPhaseVolFrac,
            m_dCompFrac_dCompDens,
            m_phaseMassDens, m_dPhaseMassDens,
            m_phaseCapPressure, m_dPhaseCapPressure_dPhaseVolFrac,
            potGrad,
            phaseFlux,
            dPhaseFlux_dP,
            dPhaseFlux_dC,
            dPhaseFlux_dTrans );

          // choose upstream cell for composition upwinding
          localIndex const k_up = (phaseFlux >= 0) ? 0 : 1;

          // distribute on phaseComponentFlux here
          isothermalCompositionalMultiphaseFVMKernelUtilities::PhaseComponentFlux::
            compute( ip, k_up, seri, sesri, sei,
                     m_phaseCompFrac, m_dPhaseCompFrac, m_dCompFrac_dCompDens,
                     phaseFlux, dPhaseFlux_dP, dPhaseFlux_dC, dPhaseFlux_dTrans,
                     compFlux, dCompFlux_dP, dCompFlux_dC, dCompFlux_dTrans );

          // call the lambda in the phase loop to allow the reuse of the phase fluxes and their derivatives
          // possible use: assemble the derivatives wrt temperature, and the flux term of the energy equation for this phase
          compFluxKernelOp( ip, k, seri, sesri, sei, connectionIndex,
                            k_up, seri[k_up], sesri[k_up], sei[k_up], potGrad,
                            phaseFlux, dPhaseFlux_dP, dPhaseFlux_dC, dPhaseFlux_dTrans );

        } // loop over phases

        /// populate local flux vector and derivatives
        for( integer ic = 0; ic < numComp; ++ic )
        {
          integer const eqIndex0 = k[0] * numEqn + ic;
          integer const eqIndex1 = k[1] * numEqn + ic;

          stack.localFlux[eqIndex0]  +=  m_dt * compFlux[ic];
          stack.localFlux[eqIndex1]  -=  m_dt * compFlux[ic];

          for( integer ke = 0; ke < numFluxSupportPoints; ++ke )
          {
            localIndex const localDofIndexPres = k[ke] * numDof;
            stack.localFluxJacobian[eqIndex0][localDofIndexPres] += m_dt * dCompFlux_dP[ke][ic];
            stack.localFluxJacobian[eqIndex1][localDofIndexPres] -= m_dt * dCompFlux_dP[ke][ic];

            for( integer jc = 0; jc < numComp; ++jc )
            {
              localIndex const localDofIndexComp = localDofIndexPres + jc + 1;
              stack.localFluxJacobian[eqIndex0][localDofIndexComp] += m_dt * dCompFlux_dC[ke][ic][jc];
              stack.localFluxJacobian[eqIndex1][localDofIndexComp] -= m_dt * dCompFlux_dC[ke][ic][jc];
            }
          }
        }

        // dCompFlux/dNormalJump_j for every element j of the stencil (at a junction, also those this connection does not link)
        for( integer ic = 0; ic < numComp; ++ic )
        {
          real64 dCompFlux_dAper[maxNumElems]{};
          Base::accumulateFluxApertureDerivative( stack, k, connectionIndex, dCompFlux_dTrans[ic], stack.dFlux_dAperture[ic], dCompFlux_dAper );
        }

        connectionIndex++;
      }
    }
  }

  /**
   * @brief Performs the complete phase for the kernel.
   * @param[in] iconn the connection index
   * @param[inout] stack the stack variables
   * @param kernelOp the function used to customize the assembly (e.g. the thermal terms)
   */
  template< typename FUNC = NoOpFunc >
  GEOS_HOST_DEVICE
  void complete( localIndex const iconn,
                 StackVariables & stack,
                 FUNC && kernelOp = NoOpFunc{} ) const
  {
    // Call Base::complete to assemble the mass balance equations
    // In the lambda, fill the dR_dAper matrix
    Base::complete( iconn, stack, [&] ( integer const i,
                                        localIndex const localRow )
    {
      // add the flux derivatives wrt aperture of element i of the connection to its rows of m_dR_dAper
      localIndex const ei = LvArray::integerConversion< localIndex >( m_sei( iconn, i ) );
      for( integer ic = 0; ic < numComp; ++ic )
      {
        localIndex const row = ei * numComp + ic;

        m_dR_dAper.template addToRowBinarySearch< parallelDeviceAtomic >( row,
                                                                          stack.localColIndices.data(),
                                                                          stack.dFlux_dAperture[ic][i].dataIfContiguous(),
                                                                          stack.stencilSize );
      }

      // call the lambda to assemble additional terms, such as thermal terms
      kernelOp( i, localRow );
    } );
  }

};



/**
 * @class FluxComputeKernelFactory
 * @brief Factory creating and launching the compositional multiphase flux kernel on conforming fractures
 */
class FluxComputeKernelFactory
{
public:

  /**
   * @brief Create a new kernel and launch
   * @tparam POLICY the policy used in the RAJA kernel
   * @param[in] rankOffset the offset of my MPI rank
   * @param[in] dofKey string to get the element degrees of freedom numbers
   * @param[in] solverName name of the solver (to name accessors)
   * @param[in] elemManager reference to the element region manager
   * @param[in] stencilWrapper reference to the stencil wrapper
   * @param[in] dt time step size
   * @param[inout] localMatrix the local CRS matrix
   * @param[inout] localRhs the local right-hand side vector
   * @param numComps the number of fluid components
   * @param numPhases the number of fluid phases
   * @param kernelFlags flags packed together
   * @param dR_dAper matrix of the derivatives of the fracture flow residuals wrt the normal jump
   */
  template< typename POLICY >
  static void
  createAndLaunch( integer const numComps,
                   integer const numPhases,
                   globalIndex const rankOffset,
                   string const & dofKey,
                   BitFlags< isothermalCompositionalMultiphaseFVMKernels::KernelFlags > kernelFlags,
                   string const & solverName,
                   ElementRegionManager const & elemManager,
                   SurfaceElementStencilWrapper const & stencilWrapper,
                   real64 const dt,
                   CRSMatrixView< real64, globalIndex const > const & localMatrix,
                   arrayView1d< real64 > const & localRhs,
                   CRSMatrixView< real64, localIndex const > const & dR_dAper )
  {
    isothermalCompositionalMultiphaseBaseKernels::internal::kernelLaunchSelectorCompSwitch( numComps, [&]( auto NC )
    {
      // MultiphasePoromechanics supports at most three components; skip larger instantiations.
      if constexpr ( NC() > 3 )
      {
        GEOS_ERROR( GEOS_FMT( "Conforming-fracture poromechanics supports at most 3 components, got {}.", numComps ) );
      }
      else
      {
        integer constexpr NUM_COMP = NC();
        integer constexpr NUM_DOF = NC() + 1;

        ElementRegionManager::ElementViewAccessor< arrayView1d< globalIndex const > > dofNumberAccessor =
          elemManager.constructArrayViewAccessor< globalIndex, 1 >( dofKey );
        dofNumberAccessor.setName( solverName + "/accessors/" + dofKey );

        using kernelType = FluxComputeKernel< NUM_COMP, NUM_DOF >;
        typename kernelType::CompFlowAccessors compFlowAccessors( elemManager, solverName );
        typename kernelType::MultiFluidAccessors multiFluidAccessors( elemManager, solverName );
        typename kernelType::CapPressureAccessors capPressureAccessors( elemManager, solverName );
        typename kernelType::PermeabilityAccessors permeabilityAccessors( elemManager, solverName );
        typename kernelType::FracturePermeabilityAccessors fracPermAccessors( elemManager, solverName );
        typename kernelType::FractureApertureAccessors fractureApertureAccessors( elemManager, solverName );

        kernelType kernel( numPhases, rankOffset, stencilWrapper, dofNumberAccessor,
                           compFlowAccessors, multiFluidAccessors, capPressureAccessors, permeabilityAccessors, fracPermAccessors,
                           fractureApertureAccessors, dt, localMatrix, localRhs, kernelFlags, dR_dAper );

        kernelType::template launch< POLICY >( stencilWrapper.size(), kernel );
      }
    } );
  }
};

} // namespace multiphasePoromechanicsConformingFracturesKernels

} // namespace geos

#endif //GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSKERNELS_MULTIPHASEPOROMECHANICSCONFORMINGFRACTURES_HPP
