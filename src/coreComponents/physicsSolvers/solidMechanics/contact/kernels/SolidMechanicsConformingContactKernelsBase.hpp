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
 * @file SolidMechanicsALMKernelsBase.hpp
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSCONFORMINGCONTACTKERNELSBASE_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSCONFORMINGCONTACTKERNELSBASE_HPP_

#include "finiteElement/kernelInterface/InterfaceKernelBase.hpp"
#include "SolidMechanicsConformingContactKernelsHelper.hpp"
#include "codingUtilities/Utilities.hpp"

namespace geos
{

namespace solidMechanicsConformingContactKernels
{

/**
 * @brief Base class of the conforming contact kernels, used by the Lagrange multiplier, bubble stabilization and
 * augmented Lagrangian contact solvers.
 * @details The quadrature point kernel accumulates the jump operators of each fracture element: Atu maps the nodal
 * displacements of the two faces (first face elemsToFaces[k][0], then second face) to the integral of the jump
 * over the element in the global frame, with -N on the first face and +N on the second face, and Atb does the same
 * for the bubble displacements. The jump in the local frame is g = R^T ( Atu u + Atb b ) / area, with column 0 of
 * the rotation matrix R the normal pointing from the first face towards the second (see DispJumpUpdate); g[0] > 0
 * is opening.
 * @copydoc geos::finiteElement::InterfaceKernelBase
 */
template< typename CONSTITUTIVE_TYPE,
          typename FE_TYPE >
class ConformingContactKernelsBase :
  public finiteElement::InterfaceKernelBase< CONSTITUTIVE_TYPE,
                                             FE_TYPE,
                                             3, 3 >
{
public:
  /// Alias for the base class;
  using Base = finiteElement::InterfaceKernelBase< CONSTITUTIVE_TYPE,
                                                   FE_TYPE,
                                                   3, 3 >;

  /// Number of nodes per element...which is equal to the
  /// numTestSupportPointPerElem and numTrialSupportPointPerElem by definition.
  static constexpr int numNodesPerElem = Base::maxNumTestSupportPointsPerElem;

  /// Compile time value for the number of quadrature points per element.
  static constexpr int numQuadraturePointsPerElem = FE_TYPE::numQuadraturePoints;

  /// The number of displacement dofs per element.
  static constexpr int numUdofs = numNodesPerElem * 3 * 2;

  /// The number of lagrange multiplier dofs per element.
  static constexpr int numTdofs = 3;

  /// The number of bubble dofs per element.
  static constexpr int numBdofs = 3*2;

  using Base::m_dofNumber;
  using Base::m_dofRankOffset;
  using Base::m_finiteElementSpace;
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
   */
  ConformingContactKernelsBase( NodeManager const & nodeManager,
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
                                arrayView1d< localIndex const > const & faceElementList ):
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
    m_faceToNodes( faceManager.nodeList().toViewConst()),
    m_elemsToFaces( elementSubRegion.faceList().toViewConst()),
    m_faceElementList( faceElementList ),
    m_bDofNumber( bDofNumber ),
    m_rotationMatrix( elementSubRegion.getField< fields::contact::rotationMatrix >().toViewConst()),
    m_dispJump( elementSubRegion.getField< fields::contact::dispJump >().toView() ),
    m_oldDispJump( elementSubRegion.getField< fields::contact::oldDispJump >().toViewConst() )
  {}

  //***************************************************************************
  /**
   * @copydoc finiteElement::InterfaceKernelBase::StackVariables
   */
  struct StackVariables
  {


public:

    /// Constructor.
    GEOS_HOST_DEVICE
    StackVariables():
      localAtu{ {} },
      localAtb{ {} },
      localRotationMatrix{ {} },
      localPenalty{ {} },
      dispJumpLocal{},
      oldDispJumpLocal{},
      X{ {} }
    {}

    /// C-array storage for the element local Atu matrix.
    real64 localAtu[numTdofs][numUdofs];

    /// C-array storage for the element local Atb matrix.
    real64 localAtb[numTdofs][numBdofs];

    /// C-array storage for rotation matrix
    real64 localRotationMatrix[3][3];

    /// C-array storage for penalty matrix
    real64 localPenalty[3][3];

    /// Stack storage for the element local displacement jump vector
    real64 dispJumpLocal[numTdofs];

    /// Stack storage for the element local old displacement jump vector
    real64 oldDispJumpLocal[numTdofs];

    /// local nodal coordinates
    real64 X[ numNodesPerElem ][ 3 ];

  };

  //***************************************************************************

  /**
   * @copydoc ::geos::finiteElement::InterfaceKernelBase::kernelLaunch
   *
   */
  //START_kernelLauncher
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

    forAll< POLICY >( kernelComponent.m_faceElementList.size(),
                      [=] GEOS_HOST_DEVICE ( localIndex const i )
    {

      localIndex k = kernelComponent.m_faceElementList[i];
      typename KERNEL_TYPE::StackVariables stack;

      kernelComponent.setup( k, stack );
      for( integer q=0; q<numQuadraturePointsPerElem; ++q )
      {
        kernelComponent.quadraturePointKernel( k, q, stack );
      }
      maxResidual.max( kernelComponent.complete( k, stack ) );
    } );

    return maxResidual.get();
  }
  //END_kernelLauncher

  /**
   * @brief Accumulate at a quadrature point the operators that map the nodal displacements (Atu) and the
   *   bubble displacements (Atb) to the integral of the displacement jump over the element.
   * @tparam LAMBDA type of the function called at the end with the quadrature weight
   * @param k The element index.
   * @param q The quadrature point index.
   * @param stack The StackVariables object that hold the stack variables relevant to the kernel.
   * @param lambda The function called with the transformed quadrature weight detJ.
   */
  template< typename LAMBDA = NoOpFunc >
  GEOS_HOST_DEVICE
  inline
  void quadraturePointKernel( localIndex const k,
                              localIndex const q,
                              StackVariables & stack,
                              LAMBDA && lambda = NoOpFunc{} ) const
  {
    GEOS_UNUSED_VAR( k );

    real64 const detJ = m_finiteElementSpace.transformedQuadratureWeight( q, stack.X );

    real64 N[ numNodesPerElem ];
    m_finiteElementSpace.calcN( q, N );

    real64 BubbleN[1];
    // Next line is needed because I only inserted a placeholder for calcBubbleN in some finite elements
    BubbleN[0]=0.0;  //make 0
    constexpr int bperm[1] = {0};
    m_finiteElementSpace.calcBubbleN( q, BubbleN );

    int permutation[numNodesPerElem];
    m_finiteElementSpace.getPermutation( permutation );

    // TODO: Try using bilinear utilities to perform these two operations
    solidMechanicsConformingContactKernelsHelper::accumulateAtuLocalOperator< numTdofs,
                                                                              numUdofs,
                                                                              numNodesPerElem >( stack.localAtu,
                                                                                                 N,
                                                                                                 permutation,
                                                                                                 detJ );

    solidMechanicsConformingContactKernelsHelper::accumulateAtuLocalOperator< numTdofs,
                                                                              numBdofs,
                                                                              1 >( stack.localAtb,
                                                                                   BubbleN,
                                                                                   bperm,
                                                                                   detJ );

    lambda( detJ );
  }

protected:

  /// The array containing the nodal position array.
  arrayView2d< real64 const, nodes::REFERENCE_POSITION_USD > const m_X;

  /// The array of array containing the face to node map.
  ArrayOfArraysView< localIndex const > const m_faceToNodes;

  /// The array of array containing the element to face map.
  arrayView2d< localIndex const > const m_elemsToFaces;

  /// The array containing the list of face element of the same type.
  arrayView1d< localIndex const > const m_faceElementList;

  /// The global degree of freedom number of bubble.
  arrayView1d< globalIndex const > const m_bDofNumber;

  /// The array containing the rotation matrix for each element.
  arrayView3d< real64 const > const m_rotationMatrix;

  /// The array containing the displacement jump.
  arrayView2d< real64 > const m_dispJump;

  /// The array containing the displacement jump of previous time step.
  arrayView2d< real64 const > const m_oldDispJump;
};


/**
 * @brief A struct to compute rotation matrices
 */
struct ComputeRotationMatricesKernel
{

  /**
   * @brief Launch the kernel function to compute rotation matrices
   * @details The normal of a fracture element is the normalized difference between the normals of its first and
   * second faces. The rotation matrix has this normal as its first column and two tangent vectors as its other columns.
   * @tparam POLICY the type of policy used in the kernel launch
   * @param[in] size the size of the subregion
   * @param[in] faceNormal the array containing the face normals
   * @param[in] elemsToFaces the array of array containing the element to faces map
   * @param[out] rotationMatrix the array containing the rotation matrices
   * @param[out] unitNormal the array containing the unit normal of each element
   * @param[out] unitTangent1 the array containing the first unit tangent of each element
   * @param[out] unitTangent2 the array containing the second unit tangent of each element
   */
  template< typename POLICY >
  static void
  launch( localIndex const size,
          arrayView2d< real64 const > const & faceNormal,
          arrayView2d< localIndex const > const & elemsToFaces,
          arrayView3d< real64 > const & rotationMatrix,
          arrayView2d< real64 > const & unitNormal,
          arrayView2d< real64 > const & unitTangent1,
          arrayView2d< real64 > const & unitTangent2 )
  {

    forAll< POLICY >( size, [=] GEOS_HOST_DEVICE ( localIndex const k )
    {

      localIndex const f0 = elemsToFaces[k][0];
      localIndex const f1 = elemsToFaces[k][1];

      real64 Nbar[3];
      Nbar[0] = faceNormal[f0][0] - faceNormal[f1][0];
      Nbar[1] = faceNormal[f0][1] - faceNormal[f1][1];
      Nbar[2] = faceNormal[f0][2] - faceNormal[f1][2];

      LvArray::tensorOps::normalize< 3 >( Nbar );
      computationalGeometry::RotationMatrix_3D( Nbar, rotationMatrix[k] );

      real64 const columnVector1[3] = { rotationMatrix[k][ 0 ][ 1 ],
                                        rotationMatrix[k][ 1 ][ 1 ],
                                        rotationMatrix[k][ 2 ][ 1 ] };

      real64 const columnVector2[3] = { rotationMatrix[k][ 0 ][ 2 ],
                                        rotationMatrix[k][ 1 ][ 2 ],
                                        rotationMatrix[k][ 2 ][ 2 ] };

      LvArray::tensorOps::copy< 3 >( unitNormal[k], Nbar );
      LvArray::tensorOps::copy< 3 >( unitTangent1[k], columnVector1 );
      LvArray::tensorOps::copy< 3 >( unitTangent2[k], columnVector2 );
    } );
  }

};


} // namespace solidMechanicsConformingContactKernels

} // namespace geos


#endif /* GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSCONFORMINGCONTACTKERNELSBASE_HPP_ */
