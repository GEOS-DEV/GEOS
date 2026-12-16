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
 * @file SolidMechanicsDisplacementJumpUpdateKernels.hpp
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSDISPLACEMENTJUPDATEKERNELS_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSDISPLACEMENTJUPDATEKERNELS_HPP_

#include "SolidMechanicsConformingContactKernelsBase.hpp"
#include "mesh/MeshFields.hpp"

namespace geos
{

namespace solidMechanicsConformingContactKernels
{

/**
 * @brief Kernel that computes the displacement jump, its increment over the time step and the slip of each
 *   conforming fracture element.
 * @details The jump is the average over the element of the displacement of the second face (elemsToFaces[k][1])
 *   minus the displacement of the first face (elemsToFaces[k][0]), nodal and bubble parts, in the local frame:
 *   g = R^T ( Atu u + Atb b ) / area and Delta g = R^T ( Atu Delta u + Atb Delta b ) / area, with Delta u and
 *   Delta b the increments since the beginning of the time step. Column 0 of R is the normal n, computed from
 *   n_0 - n_1, the normals of the two faces (ComputeRotationMatricesKernel); the face normals point out of their
 *   cells, so n points from the first face towards the second, and g[0] > 0 means opening. The slip is the norm of
 *   g[1] and g[2]. Nothing is assembled.
 * @tparam CONSTITUTIVE_TYPE the friction law (unused)
 * @tparam FE_TYPE the finite element of the fracture faces
 */
template< typename CONSTITUTIVE_TYPE,
          typename FE_TYPE >
class DispJumpUpdate :
  public ConformingContactKernelsBase< CONSTITUTIVE_TYPE,
                                       FE_TYPE >
{
public:
  /// Alias for the base class;
  using Base = ConformingContactKernelsBase< CONSTITUTIVE_TYPE,
                                             FE_TYPE >;

  /// Maximum number of nodes per element, which is equal to the maxNumTestSupportPointPerElem and
  /// maxNumTrialSupportPointPerElem by definition.
  static constexpr int numNodesPerElem = Base::maxNumTestSupportPointsPerElem;

  /// The number of displacement dofs per element.
  static constexpr int numUdofs = Base::numUdofs;

  /// The number of bubble dofs per element.
  static constexpr int numBdofs = Base::numBdofs;

  /// The number of lagrange multiplier dofs per element.
  static constexpr int numTdofs = Base::numTdofs;

  using Base::m_X;
  using Base::m_finiteElementSpace;
  using Base::m_dofNumber;
  using Base::m_dofRankOffset;
  using Base::m_elemsToFaces;
  using Base::m_faceToNodes;
  using Base::m_rotationMatrix;
  using Base::m_dispJump;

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
  DispJumpUpdate( NodeManager const & nodeManager,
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
          bDofNumber,
          rankOffset,
          inputMatrix,
          inputRhs,
          inputDt,
          faceElementList ),
    m_displacement( nodeManager.getField< fields::solidMechanics::totalDisplacement >()),
    m_bubbleDisp( faceManager.getField< fields::contact::totalBubbleDisplacement >() ),
    m_incrDisp( nodeManager.getField< fields::solidMechanics::incrementalDisplacement >() ),
    m_incrBubbleDisp( faceManager.getField< fields::contact::incrementalBubbleDisplacement >() ),
    m_deltaDispJump( elementSubRegion.getField< fields::contact::deltaDispJump >().toView() ),
    m_elementArea( elementSubRegion.getField< fields::elementArea >().toView() ),
    m_slip( elementSubRegion.getField< fields::contact::slip >().toView() )
  {}

  //***************************************************************************

  /**
   * @copydoc finiteElement::KernelBase::StackVariables
   */
  struct StackVariables : public Base::StackVariables
  {

public:

    /// Constructor.
    GEOS_HOST_DEVICE
    StackVariables():
      Base::StackVariables(),
                                       uLocal{},
                                       bLocal{},
                                       duLocal{},
                                       dbLocal{},
                                       deltaDispJumpLocal{}
    {}

    /// Stack storage for the element local displacement vector
    real64 uLocal[numUdofs];

    /// Stack storage for the element local bubble displacement vector
    real64 bLocal[numBdofs];

    /// Stack storage for the element local incremental displacement vector
    real64 duLocal[numUdofs];

    /// Stack storage for the element local incremental bubble displacement vector
    real64 dbLocal[numBdofs];

    /// Stack storage for the element local delta displacement jump vector
    real64 deltaDispJumpLocal[numTdofs];

  };

  //***************************************************************************

  /**
   * @copydoc geos::solidMechanicsConformingContactKernels::ConformingContactKernelsBase::kernelLaunch
   */
  //START_kernelLauncher
  template< typename POLICY,
            typename KERNEL_TYPE >
  static
  real64
  kernelLaunch( localIndex const numElems,
                KERNEL_TYPE const & kernelComponent )
  {
    return Base::template kernelLaunch< POLICY, KERNEL_TYPE >( numElems, kernelComponent );
  }
  //END_kernelLauncher

  /**
   * @brief Copy global values from primary field to a local stack array.
   * @copydoc ::geos::finiteElement::InterfaceKernelBase::setup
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
    for( localIndex a=0; a<numNodesPerElem; ++a )
    {
      localIndex const kn0 = m_faceToNodes( kf0, a );
      localIndex const kn1 = m_faceToNodes( kf1, a );

      for( int i=0; i<3; ++i )
      {
        stack.X[ a ][ i ] = m_X[ m_faceToNodes( kf0, permutation[ a ] ) ][ i ];
        stack.uLocal[a*3+i] = m_displacement[kn0][i];
        stack.uLocal[shift + a*3+i] = m_displacement[kn1][i];
        stack.duLocal[a*3+i] = m_incrDisp[kn0][i];
        stack.duLocal[shift + a*3+i] = m_incrDisp[kn1][i];
      }
    }

    for( int j=0; j<3; ++j )
    {
      for( int i=0; i<3; ++i )
      {
        stack.localRotationMatrix[ i ][ j ] = m_rotationMatrix( k, i, j );
      }
    }

    for( int i=0; i<3; ++i )
    {
      stack.bLocal[ i ] = m_bubbleDisp[ kf0 ][i];
      stack.bLocal[ 3 + i ] = m_bubbleDisp[ kf1 ][i];
      stack.dbLocal[ i ] = m_incrBubbleDisp[ kf0 ][i];
      stack.dbLocal[ 3 + i ] = m_incrBubbleDisp[ kf1 ][i];
    }

  }

  /**
   * @brief Compute the displacement jump of the element, its increment and the slip.
   * @details The jump is the average over the element of the displacement of the second face minus the
   *   displacement of the first face, nodal and bubble parts, rotated to the local frame:
   *   g = R^T ( Atu u + Atb b ) / area, with R the rotation matrix (normal component first). The slip is the norm
   *   of the two tangential components.
   * @param k The element index.
   * @param stack The StackVariables object that hold the stack variables relevant to the kernel.
   * @return 0
   */
  GEOS_HOST_DEVICE
  inline
  real64 complete( localIndex const k,
                   StackVariables & stack ) const
  {
    real64 matRtAtu[3][numUdofs];
    real64 matRtAtb[3][numBdofs];

    // transp(R) * Atu
    LvArray::tensorOps::Rij_eq_AkiBkj< 3, numUdofs, 3 >( matRtAtu, stack.localRotationMatrix,
                                                         stack.localAtu );
    // transp(R) * Atb
    LvArray::tensorOps::Rij_eq_AkiBkj< 3, numBdofs, 3 >( matRtAtb, stack.localRotationMatrix,
                                                         stack.localAtb );

    // Compute the node contribute of the displacement and delta displacement jump
    LvArray::tensorOps::Ri_eq_AijBj< 3, numUdofs >( stack.dispJumpLocal, matRtAtu, stack.uLocal );
    LvArray::tensorOps::Ri_eq_AijBj< 3, numUdofs >( stack.deltaDispJumpLocal, matRtAtu, stack.duLocal );

    // Compute the bubble contribute of the displacement and delta displacement jump
    LvArray::tensorOps::Ri_add_AijBj< 3, numBdofs >( stack.dispJumpLocal, matRtAtb, stack.bLocal );
    LvArray::tensorOps::Ri_add_AijBj< 3, numBdofs >( stack.deltaDispJumpLocal, matRtAtb, stack.dbLocal );

    // Store the results
    real64 const scale = 1 / m_elementArea[k];

    for( int i=0; i<3; ++i )
    {
      m_dispJump[ k ][ i ] = scale * stack.dispJumpLocal[ i ];
      m_deltaDispJump[ k ][ i ] = scale * stack.deltaDispJumpLocal[ i ];
    }

    m_slip[k] = LvArray::math::sqrt( LvArray::math::square( m_dispJump( k, 1 ) ) + LvArray::math::square( m_dispJump( k, 2 ) ) );


    return 0.0;
  }

protected:

  /// The rank-global displacement array.
  arrayView2d< real64 const, nodes::TOTAL_DISPLACEMENT_USD > const m_displacement;

  /// The rank-global bubble displacement array.
  arrayView2d< real64 const > const m_bubbleDisp;

  /// The rank-global incremental displacement array.
  arrayView2d< real64 const, nodes::INCR_DISPLACEMENT_USD > const m_incrDisp;

  /// The rank-global incremental bubble displacement array.
  arrayView2d< real64 const > const m_incrBubbleDisp;

  /// The rank-global delta displacement jump array.
  arrayView2d< real64 > const m_deltaDispJump;

  /// The area of each fracture element.
  arrayView1d< real64 const > const m_elementArea;

  /// The slip (norm of the tangential jump) of each fracture element.
  arrayView1d< real64 > const m_slip;

};

/// The factory used to construct the kernel.
using DispJumpUpdateFactory = finiteElement::InterfaceKernelFactory< DispJumpUpdate,
                                                                     arrayView1d< globalIndex const > const,
                                                                     arrayView1d< globalIndex const > const,
                                                                     globalIndex const,
                                                                     CRSMatrixView< real64, globalIndex const > const,
                                                                     arrayView1d< real64 > const,
                                                                     real64 const,
                                                                     arrayView1d< localIndex const > const >;

} // namespace SolidMechanicsALMKernels

} // namespace geos

#endif /* GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSDISPLACEMENTJUPDATEKERNELS_HPP_ */
