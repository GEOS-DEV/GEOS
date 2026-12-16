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
 * @file SinglePhasePoromechanicsConformingFracturesALMKernels.hpp
 */

#ifndef GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSKERNELS_SINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMKERNELS_HPP_
#define GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSKERNELS_SINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMKERNELS_HPP_

#include "finiteElement/kernelInterface/ImplicitKernelBase.hpp"
#include "physicsSolvers/solidMechanics/contact/kernels/SolidMechanicsConformingContactKernelsBase.hpp"
#include "physicsSolvers/solidMechanics/contact/kernels/SolidMechanicsConformingContactKernelsHelper.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"
#include "physicsSolvers/fluidFlow/FlowSolverBaseFields.hpp"
#include "constitutive/fluid/singlefluid/SingleFluidBase.hpp"

namespace geos
{

namespace poromechanicsALMKernels
{

/**
 * @brief Kernel to assemble the pressure force contribution to displacement equations
 *        AND the Jacobian derivative dR_u/dP for fully implicit coupling.
 *
 * This kernel is similar to SolidMechanicsConformingPressureContributionKernels::AssemblePressureContribution
 * but also adds the Jacobian terms needed for fully implicit poromechanics coupling.
 * The sign convention matches the existing sequential coupling kernel.
 */
template< typename CONSTITUTIVE_TYPE,
          typename FE_TYPE >
class AssembleForceResidualDerivativeWrtPressure :
  public solidMechanicsConformingContactKernels::ConformingContactKernelsBase< CONSTITUTIVE_TYPE,
                                                                               FE_TYPE >
{

public:
  /// Alias for the base class
  using Base = solidMechanicsConformingContactKernels::ConformingContactKernelsBase< CONSTITUTIVE_TYPE,
                                                                                     FE_TYPE >;

  /// Number of nodes per element
  static constexpr int numNodesPerElem = Base::maxNumTestSupportPointsPerElem;

  /// The number of displacement dofs per element.
  static constexpr int numUdofs = Base::numUdofs;

  /// The number of bubble dofs per element.
  static constexpr int numBdofs = Base::numBdofs;

  using Base::m_elemsToFaces;
  using Base::m_faceToNodes;
  using Base::m_X;
  using Base::m_finiteElementSpace;
  using Base::m_dofNumber;
  using Base::m_bDofNumber;
  using Base::m_dofRankOffset;
  using Base::m_rotationMatrix;
  using Base::m_matrix;
  using Base::m_rhs;

  /**
   * @brief Constructor
   * @param nodeManager Reference to the NodeManager object.
   * @param edgeManager Reference to the EdgeManager object.
   * @param faceManager Reference to the FaceManager object.
   * @param targetRegionIndex Index of the region the subregion belongs to.
   * @param elementSubRegion Reference to the subregion on which the kernel operates.
   * @param finiteElementSpace Placeholder for the finite element space object.
   * @param inputConstitutiveType The constitutive object.
   * @param uDofNumber The global dof numbers of the nodal displacements.
   * @param bDofNumber The global dof numbers of the face bubble displacements.
   * @param rankOffset dof index offset of current rank
   * @param inputMatrix Reference to the Jacobian matrix.
   * @param inputRhs Reference to the RHS vector.
   * @param inputDt The timestep for the physics update.
   * @param faceElementList The list of fracture elements of the same type processed by this kernel.
   * @param pressureDofNumber The global dof numbers of the fracture pressure.
   */
  AssembleForceResidualDerivativeWrtPressure( NodeManager const & nodeManager,
                                              EdgeManager const & edgeManager,
                                              FaceManager const & faceManager,
                                              localIndex const targetRegionIndex,
                                              FaceElementSubRegion & elementSubRegion,
                                              FE_TYPE const & finiteElementSpace,
                                              CONSTITUTIVE_TYPE & inputConstitutiveType,
                                              arrayView1d< globalIndex const > const uDofNumber,
                                              arrayView1d< globalIndex const > const bDofNumber,
                                              globalIndex const rankOffset,
                                              CRSMatrixView< real64, globalIndex const > const inputMatrix,
                                              arrayView1d< real64 > const inputRhs,
                                              real64 const inputDt,
                                              arrayView1d< localIndex const > const & faceElementList,
                                              arrayView1d< globalIndex const > const & pressureDofNumber ):
    Base( nodeManager,
          edgeManager,
          faceManager,
          targetRegionIndex,
          elementSubRegion,
          finiteElementSpace,
          inputConstitutiveType,
          uDofNumber,
          bDofNumber,
          rankOffset,
          inputMatrix,
          inputRhs,
          inputDt,
          faceElementList ),
    m_pressure( elementSubRegion.getField< fields::flow::pressure >().toView() ),
    m_pressureDofNumber( pressureDofNumber )
  {}

  /**
   * @copydoc finiteElement::InterfaceKernelBase::StackVariables
   */
  struct StackVariables : public Base::StackVariables
  {
public:

    /// Constructor
    GEOS_HOST_DEVICE
    StackVariables():
      Base::StackVariables(),
                                       dispEqnRowIndices{},
                                       bEqnRowIndices{},
                                       pressureColIndex( 0 ),
      unitNormal{},
      localRu{},
      localRb{},
      dRudP{},
      dRbdP{}
    {}

    /// Row indices for displacement equations
    globalIndex dispEqnRowIndices[numUdofs];

    /// Row indices for bubble equations
    globalIndex bEqnRowIndices[numBdofs];

    /// Column index for pressure
    globalIndex pressureColIndex;

    /// Unit normal from rotation matrix
    real64 unitNormal[3];

    /// Local residual for displacement
    real64 localRu[numUdofs];

    /// Local residual for bubble
    real64 localRb[numBdofs];

    /// Jacobian dRu/dP
    real64 dRudP[numUdofs];

    /// Jacobian dRb/dP
    real64 dRbdP[numBdofs];
  };

  /**
   * @copydoc ::geos::finiteElement::KernelBase::kernelLaunch
   */
  template< typename POLICY,
            typename KERNEL_TYPE >
  static
  real64
  kernelLaunch( localIndex const numElems,
                KERNEL_TYPE const & kernelComponent )
  {
    return Base::template kernelLaunch< POLICY, KERNEL_TYPE >( numElems, kernelComponent );
  }

  /**
   * @brief Setup for each element
   * @param k the element index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  inline
  void setup( localIndex const k,
              StackVariables & stack ) const
  {
    constexpr int shift = numNodesPerElem * 3;

    int permutation[numNodesPerElem];
    m_finiteElementSpace.getPermutation( permutation );

    localIndex const kf0 = m_elemsToFaces[k][0];
    localIndex const kf1 = m_elemsToFaces[k][1];

    for( localIndex a = 0; a < numNodesPerElem; ++a )
    {
      localIndex const kn0 = m_faceToNodes( kf0, a );
      localIndex const kn1 = m_faceToNodes( kf1, a );
      for( int i = 0; i < 3; ++i )
      {
        stack.dispEqnRowIndices[a * 3 + i] = m_dofNumber[kn0] + i - m_dofRankOffset;
        stack.dispEqnRowIndices[shift + a * 3 + i] = m_dofNumber[kn1] + i - m_dofRankOffset;
        stack.X[a][i] = m_X[m_faceToNodes( kf0, permutation[a] )][i];
      }
    }

    for( int i = 0; i < 3; ++i )
    {
      stack.unitNormal[i] = m_rotationMatrix( k, i, 0 );
    }

    for( int i = 0; i < 3; ++i )
    {
      stack.bEqnRowIndices[i] = m_bDofNumber[kf0] + i - m_dofRankOffset;
      stack.bEqnRowIndices[3 + i] = m_bDofNumber[kf1] + i - m_dofRankOffset;
    }

    stack.pressureColIndex = m_pressureDofNumber[k];
  }

  /**
   * @brief Complete - compute residuals and Jacobians
   * @return zero (the residual norm is not tracked by this kernel)
   * @param k the element index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  inline
  real64 complete( localIndex const k,
                   StackVariables & stack ) const
  {
    // Compute residual and Jacobian for displacement DOFs:
    // R_u = transpose(Atu) * unitNormal * pressure
    // dR_u/dP = transpose(Atu) * unitNormal
    // Note: This matches the existing AssemblePressureContribution kernel used for sequential coupling.
    LvArray::tensorOps::Ri_eq_AjiBj< numUdofs, 3 >( stack.localRu, stack.localAtu, stack.unitNormal );
    LvArray::tensorOps::Ri_eq_AjiBj< numUdofs, 3 >( stack.dRudP, stack.localAtu, stack.unitNormal );

    // Scale residual by pressure
    LvArray::tensorOps::scale< numUdofs >( stack.localRu, m_pressure[k] );

    // Compute residual and Jacobian for bubble DOFs:
    // R_b = transpose(Atb) * unitNormal * pressure
    // dR_b/dP = transpose(Atb) * unitNormal
    LvArray::tensorOps::Ri_eq_AjiBj< numBdofs, 3 >( stack.localRb, stack.localAtb, stack.unitNormal );
    LvArray::tensorOps::Ri_eq_AjiBj< numBdofs, 3 >( stack.dRbdP, stack.localAtb, stack.unitNormal );

    // Scale residual by pressure
    LvArray::tensorOps::scale< numBdofs >( stack.localRb, m_pressure[k] );

    // Assemble displacement contributions
    for( localIndex i = 0; i < numUdofs; ++i )
    {
      localIndex const dof = LvArray::integerConversion< localIndex >( stack.dispEqnRowIndices[i] );

      if( dof < 0 || dof >= m_matrix.numRows() )
        continue;

      // Add residual
      RAJA::atomicAdd< parallelDeviceAtomic >( &m_rhs[dof], stack.localRu[i] );

      // Add Jacobian
      m_matrix.template addToRow< parallelDeviceAtomic >( dof,
                                                          &stack.pressureColIndex,
                                                          &stack.dRudP[i],
                                                          1 );
    }

    // Assemble bubble contributions
    for( localIndex i = 0; i < numBdofs; ++i )
    {
      localIndex const dof = LvArray::integerConversion< localIndex >( stack.bEqnRowIndices[i] );

      if( dof < 0 || dof >= m_matrix.numRows() )
        continue;

      // Add residual
      RAJA::atomicAdd< parallelDeviceAtomic >( &m_rhs[dof], stack.localRb[i] );

      // Add Jacobian
      m_matrix.template addToRow< parallelDeviceAtomic >( dof,
                                                          &stack.pressureColIndex,
                                                          &stack.dRbdP[i],
                                                          1 );
    }

    return 0.0;
  }

protected:

  /// Pressure array
  arrayView1d< real64 const > const m_pressure;

  /// Pressure DOF numbers
  arrayView1d< globalIndex const > const m_pressureDofNumber;
};

/// Factory for AssembleForceResidualDerivativeWrtPressure kernel
using AssembleForceResidualDerivativeWrtPressureFactory =
  finiteElement::InterfaceKernelFactory< AssembleForceResidualDerivativeWrtPressure,
                                         arrayView1d< globalIndex const > const,
                                         arrayView1d< globalIndex const > const,
                                         globalIndex const,
                                         CRSMatrixView< real64, globalIndex const > const,
                                         arrayView1d< real64 > const,
                                         real64 const,
                                         arrayView1d< localIndex const > const,
                                         arrayView1d< globalIndex const > const >;


/**
 * @brief Kernel to compute d(normalJump)/du and d(normalJump)/db for each fracture element.
 *
 * This kernel computes the derivative of aperture with respect to displacement and bubble DOFs
 * using the properly computed Atu/Atb matrices. The results are stored for later use in
 * flux derivative computation.
 *
 * d(normalJump)/du = (1/area) * unitNormal^T * Atu
 * d(normalJump)/db = (1/area) * unitNormal^T * Atb
 *
 * The Atu/Atb matrices encode the sign convention directly: face 0 gets -N*detJ
 * and face 1 gets +N*detJ. This means (1/area) * Atu^T * unitNormal already gives
 * the correct dNormalJump/dU matching the LM convention (negative for face 0 nodes,
 * positive for face 1 nodes).
 */
template< typename CONSTITUTIVE_TYPE,
          typename FE_TYPE >
class ComputeNormalJumpDerivatives :
  public solidMechanicsConformingContactKernels::ConformingContactKernelsBase< CONSTITUTIVE_TYPE,
                                                                               FE_TYPE >
{

public:
  /// Alias for the base class
  using Base = solidMechanicsConformingContactKernels::ConformingContactKernelsBase< CONSTITUTIVE_TYPE,
                                                                                     FE_TYPE >;

  /// Number of nodes per element
  static constexpr int numNodesPerElem = Base::maxNumTestSupportPointsPerElem;

  /// The number of displacement dofs per element.
  static constexpr int numUdofs = Base::numUdofs;

  /// The number of bubble dofs per element.
  static constexpr int numBdofs = Base::numBdofs;

  using Base::m_elemsToFaces;
  using Base::m_faceToNodes;
  using Base::m_X;
  using Base::m_finiteElementSpace;
  using Base::m_dofNumber;
  using Base::m_bDofNumber;
  using Base::m_dofRankOffset;
  using Base::m_rotationMatrix;
  using Base::m_matrix;
  using Base::m_rhs;

  /**
   * @brief Constructor
   * @param nodeManager Reference to the NodeManager object.
   * @param edgeManager Reference to the EdgeManager object.
   * @param faceManager Reference to the FaceManager object.
   * @param targetRegionIndex Index of the region the subregion belongs to.
   * @param elementSubRegion Reference to the subregion on which the kernel operates.
   * @param finiteElementSpace Placeholder for the finite element space object.
   * @param inputConstitutiveType The constitutive object.
   * @param uDofNumber The global dof numbers of the nodal displacements.
   * @param bDofNumber The global dof numbers of the face bubble displacements.
   * @param rankOffset dof index offset of current rank
   * @param inputMatrix Reference to the Jacobian matrix.
   * @param inputRhs Reference to the RHS vector.
   * @param inputDt The timestep for the physics update.
   * @param faceElementList The list of fracture elements of the same type processed by this kernel.
   * @param dNormalJump_dU Output: derivative of the normal jump w.r.t. the nodal displacements of each fracture element.
   * @param dNormalJump_dB Output: derivative of the normal jump w.r.t. the face bubble displacements of each fracture element.
   */
  ComputeNormalJumpDerivatives( NodeManager const & nodeManager,
                                EdgeManager const & edgeManager,
                                FaceManager const & faceManager,
                                localIndex const targetRegionIndex,
                                FaceElementSubRegion & elementSubRegion,
                                FE_TYPE const & finiteElementSpace,
                                CONSTITUTIVE_TYPE & inputConstitutiveType,
                                arrayView1d< globalIndex const > const uDofNumber,
                                arrayView1d< globalIndex const > const bDofNumber,
                                globalIndex const rankOffset,
                                CRSMatrixView< real64, globalIndex const > const inputMatrix,
                                arrayView1d< real64 > const inputRhs,
                                real64 const inputDt,
                                arrayView1d< localIndex const > const & faceElementList,
                                arrayView2d< real64 > const & dNormalJump_dU,
                                arrayView2d< real64 > const & dNormalJump_dB ):
    Base( nodeManager,
          edgeManager,
          faceManager,
          targetRegionIndex,
          elementSubRegion,
          finiteElementSpace,
          inputConstitutiveType,
          uDofNumber,
          bDofNumber,
          rankOffset,
          inputMatrix,
          inputRhs,
          inputDt,
          faceElementList ),
    m_area( elementSubRegion.getElementArea().toViewConst() ),
    m_dNormalJump_dU( dNormalJump_dU ),
    m_dNormalJump_dB( dNormalJump_dB )
  {}

  /**
   * @copydoc finiteElement::InterfaceKernelBase::StackVariables
   */
  struct StackVariables : public Base::StackVariables
  {
public:

    /// Constructor
    GEOS_HOST_DEVICE
    StackVariables():
      Base::StackVariables(),
                                       unitNormal{},
                                       localDNormalJump_dU{},
                                       localDNormalJump_dB{}
    {}

    /// Unit normal from rotation matrix
    real64 unitNormal[3];

    /// Local d(normalJump)/dU
    real64 localDNormalJump_dU[numUdofs];

    /// Local d(normalJump)/dB
    real64 localDNormalJump_dB[numBdofs];
  };

  /**
   * @copydoc ::geos::finiteElement::KernelBase::kernelLaunch
   */
  template< typename POLICY,
            typename KERNEL_TYPE >
  static
  real64
  kernelLaunch( localIndex const numElems,
                KERNEL_TYPE const & kernelComponent )
  {
    return Base::template kernelLaunch< POLICY, KERNEL_TYPE >( numElems, kernelComponent );
  }

  /**
   * @brief Setup for each element
   * @param k the element index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  inline
  void setup( localIndex const k,
              StackVariables & stack ) const
  {
    int permutation[numNodesPerElem];
    m_finiteElementSpace.getPermutation( permutation );

    localIndex const kf0 = m_elemsToFaces[k][0];

    for( localIndex a = 0; a < numNodesPerElem; ++a )
    {
      for( int i = 0; i < 3; ++i )
      {
        stack.X[a][i] = m_X[m_faceToNodes( kf0, permutation[a] )][i];
      }
    }

    for( int i = 0; i < 3; ++i )
    {
      stack.unitNormal[i] = m_rotationMatrix( k, i, 0 );
    }
  }

  /**
   * @brief Complete - compute and store d(normalJump)/dU and d(normalJump)/dB
   * @return zero, nothing is assembled
   * @param k the element index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  inline
  real64 complete( localIndex const k,
                   StackVariables & stack ) const
  {
    real64 const invArea = 1.0 / m_area[k];

    // Compute d(normalJump)/dU = (1/area) * unitNormal^T * Atu
    // This gives: dNormalJump_dU[j] = (1/area) * sum_i(unitNormal[i] * Atu[i][j])
    // Use Ri_eq_AjiBj for transpose: R[i] = sum_j(A[j][i] * B[j])
    LvArray::tensorOps::Ri_eq_AjiBj< numUdofs, 3 >( stack.localDNormalJump_dU, stack.localAtu, stack.unitNormal );
    LvArray::tensorOps::scale< numUdofs >( stack.localDNormalJump_dU, invArea );

    // Compute d(normalJump)/dB = (1/area) * unitNormal^T * Atb
    LvArray::tensorOps::Ri_eq_AjiBj< numBdofs, 3 >( stack.localDNormalJump_dB, stack.localAtb, stack.unitNormal );
    LvArray::tensorOps::scale< numBdofs >( stack.localDNormalJump_dB, invArea );

    // Store the results
    for( localIndex i = 0; i < numUdofs; ++i )
    {
      m_dNormalJump_dU( k, i ) = stack.localDNormalJump_dU[i];
    }
    for( localIndex i = 0; i < numBdofs; ++i )
    {
      m_dNormalJump_dB( k, i ) = stack.localDNormalJump_dB[i];
    }

    return 0.0;
  }

protected:

  /// Element area
  arrayView1d< real64 const > const m_area;

  /// Storage for d(normalJump)/dU
  arrayView2d< real64 > const m_dNormalJump_dU;

  /// Storage for d(normalJump)/dB
  arrayView2d< real64 > const m_dNormalJump_dB;
};

/// Factory for ComputeNormalJumpDerivatives kernel
using ComputeNormalJumpDerivativesFactory =
  finiteElement::InterfaceKernelFactory< ComputeNormalJumpDerivatives,
                                         arrayView1d< globalIndex const > const,
                                         arrayView1d< globalIndex const > const,
                                         globalIndex const,
                                         CRSMatrixView< real64, globalIndex const > const,
                                         arrayView1d< real64 > const,
                                         real64 const,
                                         arrayView1d< localIndex const > const,
                                         arrayView2d< real64 > const,
                                         arrayView2d< real64 > const >;

} // namespace poromechanicsALMKernels


namespace poromechanicsMatrixBubbleKernels
{

/**
 * @brief Kernel to compute the contribution of matrix cell pressure on bubble DOFs
 *        with full Jacobian for fully-implicit poromechanics coupling.
 *
 * This kernel is based on SolidMechanicsPressureFaceBubbleKernels but adds the Jacobian
 * term dR_b/dP_matrix needed for fully implicit coupling.
 *
 * Physics:
 *   R_b = -∫ B_b^T * (biot * p * I) * detJ dΩ
 *   dR_b/dP = -∫ B_b^T * (biot * I) * detJ dΩ
 *   dR_b/dT = -∫ B_b^T * dSigma/dT * detJ dΩ, dSigma/dT = -3 alpha K I when isotropic   (thermal only)
 *
 * Only its derivative w.r.t. temperature is missing, hence the dR_b/dT column below.
 * sigma is already updated w.r.t temperature so no need for extra edition of residuals.
 *
 * where B_b is the strain-displacement matrix for bubble functions.
 */
template< typename SUBREGION_TYPE,
          typename CONSTITUTIVE_TYPE,
          typename FE_TYPE >
class MatrixPressureBubbleKernels :
  public finiteElement::ImplicitKernelBase< SUBREGION_TYPE,
                                            CONSTITUTIVE_TYPE,
                                            FE_TYPE,
                                            3,
                                            3 >
{
public:

  /// Alias for the base class
  using Base = finiteElement::ImplicitKernelBase< SUBREGION_TYPE,
                                                  CONSTITUTIVE_TYPE,
                                                  FE_TYPE,
                                                  3,
                                                  3 >;

  /// Number of nodes per element
  static constexpr int numNodesPerElem = Base::maxNumTestSupportPointsPerElem;

  /// Compile time value for the number of faces per element.
  static constexpr int numFacesPerElem = FE_TYPE::numFaces;

  /// Compile time value for the number of quadrature points per element.
  static constexpr int numQuadraturePointsPerElem = FE_TYPE::numQuadraturePoints;

  /// Offset of the temperature DOF (and energy-balance row) from the pressure DOF (and mass-balance row)
  /// of a cell: single-phase flow packs the temperature right after the pressure (thermal only)
  static constexpr integer temperatureDofOffset = 1;

  using Base::m_elemsToNodes;
  using Base::m_finiteElementSpace;
  using Base::m_constitutiveUpdate;
  using Base::m_dofNumber;
  using Base::m_dofRankOffset;
  using Base::m_matrix;
  using Base::m_rhs;
  using Base::m_dt;

  /**
   * @brief Constructor
   * @param nodeManager Reference to the NodeManager object.
   * @param edgeManager Reference to the EdgeManager object.
   * @param faceManager Reference to the FaceManager object.
   * @param targetRegionIndex Index of the region the subregion belongs to.
   * @param elementSubRegion Reference to the subregion on which the kernel operates.
   * @param finiteElementSpace Placeholder for the finite element space object.
   * @param inputConstitutiveType The constitutive object.
   * @param uDofNumber The global dof numbers of the nodal displacements.
   * @param bDofNumber The global dof numbers of the face bubble displacements.
   * @param rankOffset dof index offset of current rank
   * @param inputMatrix Reference to the Jacobian matrix.
   * @param inputRhs Reference to the RHS vector.
   * @param inputDt The timestep for the physics update.
   * @param pressureDofKey the key of the pressure dof numbers
   * @param fluidModelKey the key of the fluid model names
   * @param isThermal flag for thermal coupling
   * @param performStressInitialization flag set during the stress initialization (no update of the porosity state)
   */
  MatrixPressureBubbleKernels( NodeManager const & nodeManager,
                               EdgeManager const & edgeManager,
                               FaceManager const & faceManager,
                               localIndex const targetRegionIndex,
                               SUBREGION_TYPE const & elementSubRegion,
                               FE_TYPE const & finiteElementSpace,
                               CONSTITUTIVE_TYPE & inputConstitutiveType,
                               arrayView1d< globalIndex const > const uDofNumber,
                               arrayView1d< globalIndex const > const bDofNumber,
                               globalIndex const rankOffset,
                               CRSMatrixView< real64, globalIndex const > const inputMatrix,
                               arrayView1d< real64 > const inputRhs,
                               real64 const inputDt,
                               string const pressureDofKey,
                               string const fluidModelKey,
                               integer const isThermal,
                               integer const performStressInitialization ):
    Base( nodeManager,
          edgeManager,
          faceManager,
          targetRegionIndex,
          elementSubRegion,
          finiteElementSpace,
          inputConstitutiveType,
          uDofNumber,
          rankOffset,
          inputMatrix,
          inputRhs,
          inputDt ),
    m_X( nodeManager.referencePosition()),
    m_bDofNumber( bDofNumber ),
    m_pDofNumber( elementSubRegion.template getReference< array1d< globalIndex > >( pressureDofKey ) ),
    m_bubbleElems( elementSubRegion.bubbleElementsList() ),
    m_elemsToFaces( elementSubRegion.faceElementsList() ),
    m_pressure( elementSubRegion.template getField< fields::flow::pressure >().toViewConst() ),
    m_isThermal( isThermal ),
    m_performStressInitialization( performStressInitialization ),
    m_incrBubbleDisp( faceManager.getField< fields::contact::incrementalBubbleDisplacement >().toViewConst() ),
    m_fluidDensity( elementSubRegion.template getConstitutiveModel< constitutive::SingleFluidBase >(
                      elementSubRegion.template getReference< string >( fluidModelKey ) ).density() ),
    m_dFluidDensity( elementSubRegion.template getConstitutiveModel< constitutive::SingleFluidBase >(
                       elementSubRegion.template getReference< string >( fluidModelKey ) ).dDensity() ),
    m_fluidInternalEnergy( elementSubRegion.template getConstitutiveModel< constitutive::SingleFluidBase >(
                             elementSubRegion.template getReference< string >( fluidModelKey ) ).internalEnergy() ),
    m_dFluidInternalEnergy( elementSubRegion.template getConstitutiveModel< constitutive::SingleFluidBase >(
                              elementSubRegion.template getReference< string >( fluidModelKey ) ).dInternalEnergy() ),
    // the solid internal energy model only exists in thermal runs
    m_rockInternalEnergy( isThermal ? inputConstitutiveType.getInternalEnergy() : arrayView2d< real64 const >() ),
    m_dRockInternalEnergy_dTemperature( isThermal ? inputConstitutiveType.getDinternalEnergy_dTemperature() : arrayView2d< real64 const >() )
  {}

  //***************************************************************************

  /**
   * @copydoc finiteElement::ImplicitKernelBase::StackVariables
   */
  struct StackVariables
  {
public:

    /// The number of displacement dofs per element.
    static constexpr int numUdofs = numNodesPerElem * 3;

    /// The number of bubble dofs per element (all faces).
    static constexpr int numBubbleUdofs = numFacesPerElem * 3;

    /// The number of pressure dofs per element.
    static constexpr int numPdofs = 1;

    /**
     * Default constructor
     */
    GEOS_HOST_DEVICE
    StackVariables():
      bEqnRowIndices{},
      bColIndices{},
      pColIndex( 0 ),
      tColIndex( 0 ),
      pRowIndex( 0 ),
      localRb{},
      localdRbdP{},
      localdRbdT{},
      localG{},
      X{ {} },
      pLocal{}
    {}

    /// C-array storage for the element local row degrees of freedom (bubble).
    globalIndex bEqnRowIndices[3];

    /// C-array storage for the (global) bubble column degrees of freedom (for A_pb).
    globalIndex bColIndices[3];

    /// Column index for pressure DOF (for A_bp)
    globalIndex pColIndex;

    /// Column index for temperature DOF (for A_bT, thermal only), packed right after pressure
    globalIndex tColIndex;

    /// Row index (local) for pressure DOF (for A_pb)
    globalIndex pRowIndex;

    /// C-array storage for the element local Rb residual vector.
    real64 localRb[numBubbleUdofs];

    /// C-array storage for the element local dRb/dP Jacobian.
    real64 localdRbdP[numBubbleUdofs];

    /// C-array storage for the element local dRb/dT Jacobian (thermal only).
    real64 localdRbdT[numBubbleUdofs];

    /// C-array storage for the geometric storage vector G = int biot div(beta) (A_pb / A_Tb bulk terms,
    /// before multiplication by the fluid-mass / energy prefactors).
    real64 localG[numBubbleUdofs];

    /// local nodal coordinates
    real64 X[ numNodesPerElem ][ 3 ];

    /// local pressure
    real64 pLocal[numPdofs];

  };

  //***************************************************************************

  /**
   * @copydoc ::geos::finiteElement::KernelBase::kernelLaunch
   *
   * @details it uses the kernelLaunch interface of KernelBase but it only launches the kernel
   * on the set of elements that have bubble dof within the subregion.
   */
  template< typename POLICY,
            typename KERNEL_TYPE >
  static
  real64
  kernelLaunch( localIndex const numElems,
                KERNEL_TYPE const & kernelComponent )
  {
    GEOS_MARK_FUNCTION;
    GEOS_UNUSED_VAR( numElems );

    // Define a RAJA reduction variable to get the maximum residual contribution.
    RAJA::ReduceMax< ReducePolicy< POLICY >, real64 > maxResidual( 0 );

    forAll< POLICY >( kernelComponent.m_bubbleElems.size(),
                      [=] GEOS_HOST_DEVICE ( localIndex const i )
    {
      typename KERNEL_TYPE::StackVariables stack;

      kernelComponent.setup( i, stack );
      for( integer q=0; q<numQuadraturePointsPerElem; ++q )
      {
        kernelComponent.quadraturePointKernel( i, q, stack );
      }
      maxResidual.max( kernelComponent.complete( i, stack ) );
    } );

    return maxResidual.get();
  }

  /**
   * @brief Setup for each element
   * @param kk the index of the element in the list processed by this kernel
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  inline
  void setup( localIndex const kk,
              StackVariables & stack ) const
  {
    localIndex const k = m_bubbleElems[kk];

    for( localIndex a=0; a<numNodesPerElem; ++a )
    {
      localIndex const localNodeIndex = m_elemsToNodes( k, a );

      for( int i=0; i<3; ++i )
      {
        stack.X[ a ][ i ] = m_X[ localNodeIndex ][ i ];
      }
    }

    localIndex const localFaceIndex = m_elemsToFaces[kk][0];

    for( int i=0; i<3; ++i )
    {
      stack.bEqnRowIndices[i] = m_bDofNumber[localFaceIndex] + i - m_dofRankOffset;
      stack.bColIndices[i] = m_bDofNumber[localFaceIndex] + i;  // global column for A_pb
    }

    stack.pColIndex = m_pDofNumber[k];
    stack.tColIndex = m_pDofNumber[k] + temperatureDofOffset;
    stack.pRowIndex = m_pDofNumber[k] - m_dofRankOffset;
    stack.pLocal[0] = m_pressure( k );
  }

  /**
   * @brief Quadrature point kernel - compute contributions at each quadrature point
   * @param kk the index of the element in the list processed by this kernel
   * @param q the quadrature point index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  inline
  void quadraturePointKernel( localIndex const kk,
                              localIndex const q,
                              StackVariables & stack ) const
  {
    localIndex const k = m_bubbleElems[kk];

    constexpr int nBubbleUdof = numFacesPerElem*3;

    real64 dBubbleNdX[ numFacesPerElem ][ 3 ];
    // Initialize to zero (needed because calcGradFaceBubbleN may be a placeholder in some FE)
    LvArray::tensorOps::fill< numFacesPerElem, 3 >( dBubbleNdX, 0 );

    real64 const detJ = m_finiteElementSpace.calcGradFaceBubbleN( q, stack.X, dBubbleNdX );

    real64 biotCoefficient;
    m_constitutiveUpdate.getBiotCoefficient( k, biotCoefficient );

    // Assemble the strain-displacement matrix for bubble functions: B_b
    real64 strainBubbleMatrix[6][nBubbleUdof];
    solidMechanicsConformingContactKernelsHelper::
      assembleStrainOperator< 6, nBubbleUdof, numFacesPerElem >( strainBubbleMatrix, dBubbleNdX );

    // Compute biotPressure = -biot * p * I (Voigt notation: [1,1,1,0,0,0])
    real64 biotPressure[6] = {0};
    LvArray::tensorOps::symAddIdentity< 3 >( biotPressure, -biotCoefficient * stack.pLocal[0] );

    // Compute biotIdentity = -biot * I (for Jacobian)
    real64 biotIdentity[6] = {0};
    LvArray::tensorOps::symAddIdentity< 3 >( biotIdentity, -biotCoefficient );

    // Residual contribution: R_b += B_b^T * biotPressure * detJ
    // (note: scaledAdd with -detJ because biotPressure already has negative sign)
    real64 Rb_gauss[nBubbleUdof];
    LvArray::tensorOps::Ri_eq_AjiBj< nBubbleUdof, 6 >( Rb_gauss, strainBubbleMatrix, biotPressure );
    LvArray::tensorOps::scaledAdd< nBubbleUdof >( stack.localRb, Rb_gauss, -detJ );

    // Jacobian contribution: dR_b/dP += B_b^T * biotIdentity * detJ
    real64 dRbdP_gauss[nBubbleUdof];
    LvArray::tensorOps::Ri_eq_AjiBj< nBubbleUdof, 6 >( dRbdP_gauss, strainBubbleMatrix, biotIdentity );
    LvArray::tensorOps::scaledAdd< nBubbleUdof >( stack.localdRbdP, dRbdP_gauss, -detJ );

    // Jacobian contribution: dR_b/dT += B_b^T * dSigma/dT * (-detJ) (thermal only), i.e. the temperature
    // derivative of -B_b^T sigma_new, with the same dSigma/dT (-3 alpha K I when isotropic) as the bulk kernel
    if( m_isThermal )
    {
      real64 dTotalStress_dTemperature[6];
      m_constitutiveUpdate.getDtotalStress_dTemperature( k, q, dTotalStress_dTemperature );
      real64 dRbdT_gauss[nBubbleUdof];
      LvArray::tensorOps::Ri_eq_AjiBj< nBubbleUdof, 6 >( dRbdT_gauss, strainBubbleMatrix, dTotalStress_dTemperature );
      LvArray::tensorOps::scaledAdd< nBubbleUdof >( stack.localdRbdT, dRbdT_gauss, -detJ );
    }

    // ---- A_pb^Omega / A_Tb^Omega : transpose Biot term for the fluid-mass and energy equations ----
    // The bubble mode contributes to the cell volumetric strain, hence to the fluid mass
    // and energy storage. With dPorosity_dVolStrain = biot (BiotPorosity), and as in
    // (Thermal)SinglePhasePoromechanics::computeFluidIncrement,
    //   dFluidMassIncrement_dVolStrainIncrement = biot * fluidDensity,
    //   dEnergyIncrement_dVolStrainIncrement    = biot * ( fluidDensity * fluidInternalEnergy - rockInternalEnergy ).
    // Here we only accumulate the geometric factor G = int biot*div(beta) (reusing dRbdP_gauss);
    // the prefactors are cell-wise constant and applied, with their p/T derivatives, in complete().
    LvArray::tensorOps::scaledAdd< nBubbleUdof >( stack.localG, dRbdP_gauss, -detJ );

    // Persist the bubble storage in the porosity state:
    // The residual/Jacobian are not affected (the bulk kernel has already used its own porosity).
    if( !m_performStressInitialization )
    {
      localIndex const parentFaceIndex = m_elemsToFaces[kk][1];
      localIndex const bFace = m_elemsToFaces[kk][0];
      real64 const bubbleVolumetricStrainIncrement =
        solidMechanicsConformingContactKernelsHelper::computeFaceBubbleVolumetricStrain( strainBubbleMatrix, parentFaceIndex, m_incrBubbleDisp[bFace] );
      m_constitutiveUpdate.addVolumetricStrainIncrementToPorosity( k, q, bubbleVolumetricStrainIncrement );
    }
  }

  /**
   * @brief Complete - assemble residual and Jacobian into global system
   * @return zero (the residual norm is not tracked by this kernel)
   * @param kk the index of the element in the list processed by this kernel
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  inline
  real64 complete( localIndex const kk,
                   StackVariables & stack ) const
  {
    localIndex const parentFaceIndex = m_elemsToFaces[kk][1];

    // Extract only the components corresponding to the parent face
    // on which the bubble function was applied.
    real64 localRb[3];
    real64 localdRbdP[3];
    real64 localdRbdT[3];
    real64 localG[3];
    for( localIndex i = 0; i < 3; ++i )
    {
      localRb[i] = stack.localRb[parentFaceIndex*3+i];
      localdRbdP[i] = stack.localdRbdP[parentFaceIndex*3+i];
      localdRbdT[i] = stack.localdRbdT[parentFaceIndex*3+i];
      localG[i] = stack.localG[parentFaceIndex*3+i];
    }

    // ---- A_bp : bubble-momentum row (dR_b/dP) ----
    for( localIndex i=0; i < 3; ++i )
    {
      localIndex const dof = LvArray::integerConversion< localIndex >( stack.bEqnRowIndices[ i ] );

      if( dof < 0 || dof >= m_matrix.numRows() )
        continue;

      // Add residual
      RAJA::atomicAdd< parallelDeviceAtomic >( &m_rhs[dof], localRb[i] );

      // Add Jacobian dR_b/dP
      m_matrix.template addToRow< parallelDeviceAtomic >( dof,
                                                          &stack.pColIndex,
                                                          &localdRbdP[i],
                                                          1 );

      // Add Jacobian dR_b/dT (thermal only)
      if( m_isThermal )
      {
        m_matrix.template addToRow< parallelDeviceAtomic >( dof,
                                                            &stack.tColIndex,
                                                            &localdRbdT[i],
                                                            1 );
      }
    }

    // ---- A_pb^Omega : fluid-mass row + storage residual ----
    localIndex const pRow = LvArray::integerConversion< localIndex >( stack.pRowIndex );
    if( pRow >= 0 && pRow < m_matrix.numRows() )
    {
      using DerivOffset = constitutive::singlefluid::DerivativeOffsetC< 1 >;

      localIndex const k = m_bubbleElems[kk];

      // g = G . delta_b, using the incremental bubble displacement of the bubble face.
      localIndex const bFace = m_elemsToFaces[kk][0];
      real64 g = 0.0;
      for( localIndex i = 0; i < 3; ++i )
      {
        g += localG[i] * m_incrBubbleDisp[bFace][i];
      }

      // flow columns: pressure, then temperature (thermal only), packed contiguously
      globalIndex const flowColIndices[2] = { stack.pColIndex, stack.tColIndex };
      integer const numFlowCols = m_isThermal ? 2 : 1;

      // Residual: R_p += fluidDensity * g (bubble storage)
      real64 const rhof = m_fluidDensity( k, 0 );
      RAJA::atomicAdd< parallelDeviceAtomic >( &m_rhs[pRow], rhof * g );

      // Jacobian dR_p/db (three bubble columns of the parent face)
      real64 dRpdB[3];
      LvArray::tensorOps::scaledCopy< 3 >( dRpdB, localG, rhof );
      m_matrix.template addToRowBinarySearchUnsorted< parallelDeviceAtomic >( pRow,
                                                                              stack.bColIndices,
                                                                              dRpdB,
                                                                              3 );

      // Jacobian dR_p/dp, dR_p/dT (prefactor derivatives)
      real64 dRpdFlow[2] = { m_dFluidDensity( k, 0, DerivOffset::dP ) * g, 0.0 };
      if( m_isThermal )
      {
        dRpdFlow[1] = m_dFluidDensity( k, 0, DerivOffset::dT ) * g;
      }
      m_matrix.template addToRow< parallelDeviceAtomic >( pRow,
                                                          flowColIndices,
                                                          dRpdFlow,
                                                          numFlowCols );

      // ---- A_Tb^Omega : energy row + storage residual, temperature packed right after pressure ----
      localIndex const tRow = pRow + temperatureDofOffset;
      if( m_isThermal && tRow < m_matrix.numRows() )
      {
        real64 const uf = m_fluidInternalEnergy( k, 0 );
        real64 const energyFactor = rhof * uf - m_rockInternalEnergy( k, 0 );

        // Residual: R_T += ( fluidDensity * fluidInternalEnergy - rockInternalEnergy ) * g
        RAJA::atomicAdd< parallelDeviceAtomic >( &m_rhs[tRow], energyFactor * g );

        // Jacobian dR_T/db
        real64 dRTdB[3];
        LvArray::tensorOps::scaledCopy< 3 >( dRTdB, localG, energyFactor );
        m_matrix.template addToRowBinarySearchUnsorted< parallelDeviceAtomic >( tRow,
                                                                                stack.bColIndices,
                                                                                dRTdB,
                                                                                3 );

        // Jacobian dR_T/dp, dR_T/dT (prefactor derivatives)
        real64 const dRTdFlow[2] =
        { ( m_dFluidDensity( k, 0, DerivOffset::dP ) * uf + rhof * m_dFluidInternalEnergy( k, 0, DerivOffset::dP ) ) * g,
          ( m_dFluidDensity( k, 0, DerivOffset::dT ) * uf + rhof * m_dFluidInternalEnergy( k, 0, DerivOffset::dT )
            - m_dRockInternalEnergy_dTemperature( k, 0 ) ) * g };
        m_matrix.template addToRow< parallelDeviceAtomic >( tRow,
                                                            flowColIndices,
                                                            dRTdFlow,
                                                            2 );
      }
    }

    return 0.0;
  }

protected:

  /// The array containing the nodal position array.
  arrayView2d< real64 const, nodes::REFERENCE_POSITION_USD > const m_X;

  /// The global degree of freedom number of bubble
  arrayView1d< globalIndex const > const m_bDofNumber;

  /// The global degree of freedom number of pressure
  arrayView1d< globalIndex const > const m_pDofNumber;

  /// The array containing the list of bubble elements.
  arrayView1d< localIndex const > const m_bubbleElems;

  /// The array containing the element to bubble face map.
  arrayView2d< localIndex const > const m_elemsToFaces;

  /// The array containing the pressure of each element.
  arrayView1d< real64 const > const m_pressure;

  /// Flag indicating whether the temperature DOF (and its Jacobian column) is present.
  integer const m_isThermal;

  /// Flag indicating the poromechanics stress initialization, during which the porosity is not updated.
  integer const m_performStressInitialization;

  /// Incremental bubble displacement (face field) -- used for the fluid-mass storage residual.
  arrayView2d< real64 const > const m_incrBubbleDisp;

  /// Fluid density [elem][q].
  arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const m_fluidDensity;

  /// Derivatives of fluid density wrt pressure (and temperature, thermal only) [elem][q][der].
  arrayView3d< real64 const, constitutive::singlefluid::USD_FLUID_DER > const m_dFluidDensity;

  /// Fluid internal energy [elem][q] (used in thermal runs only).
  arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const m_fluidInternalEnergy;

  /// Derivatives of fluid internal energy wrt pressure and temperature [elem][q][der] (used in thermal runs only).
  arrayView3d< real64 const, constitutive::singlefluid::USD_FLUID_DER > const m_dFluidInternalEnergy;

  /// Rock internal energy [elem][q] (thermal only, empty otherwise).
  arrayView2d< real64 const > const m_rockInternalEnergy;

  /// Derivative of rock internal energy wrt temperature [elem][q] (thermal only, empty otherwise).
  arrayView2d< real64 const > const m_dRockInternalEnergy_dTemperature;

};

/// The factory used to construct MatrixPressureBubbleKernels.
using MatrixPressureBubbleFactory = finiteElement::KernelFactory< MatrixPressureBubbleKernels,
                                                                  arrayView1d< globalIndex const > const,
                                                                  arrayView1d< globalIndex const > const,
                                                                  globalIndex const,
                                                                  CRSMatrixView< real64, globalIndex const > const,
                                                                  arrayView1d< real64 > const,
                                                                  real64 const,
                                                                  string const,
                                                                  string const,
                                                                  integer const,
                                                                  integer const >;

} // namespace poromechanicsMatrixBubbleKernels

} // namespace geos

#endif /* GEOS_PHYSICSSOLVERS_MULTIPHYSICS_POROMECHANICSKERNELS_SINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMKERNELS_HPP_ */
