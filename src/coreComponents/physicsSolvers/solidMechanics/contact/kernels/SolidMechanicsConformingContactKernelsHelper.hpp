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
 * @file SolidMechanicsConformingContactKernelsHelper.hpp
 * @brief Helper functions of the conforming contact kernels: displacement jump operators and bubble strains.
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSCONFORMINGCONTACTKERNELSHELPER_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSCONFORMINGCONTACTKERNELSHELPER_HPP_

#include "common/GeosxMacros.hpp"

namespace geos
{

/// Helper functions of the conforming contact kernels
namespace solidMechanicsConformingContactKernelsHelper
{

/**
 * @brief Accumulate, at one quadrature point, the operator that maps the nodal displacements of the two faces of a
 *   fracture element to the integral of the displacement jump.
 * @details The jump is the displacement of the second face minus the displacement of the first face, in the
 *   global frame: the first 3*NUM_NODES columns (first face) receive -N detJ and the next 3*NUM_NODES columns
 *   (second face) receive +N detJ.
 * @tparam I_SIZE number of rows (jump components)
 * @tparam J_SIZE number of columns (displacement DOFs of both faces)
 * @tparam NUM_NODES number of nodes per face
 * @param matrix the operator to accumulate into
 * @param N the values of the face shape functions at the quadrature point
 * @param perm the permutation from the node ordering of the face to the ordering of the shape functions
 * @param detJ the transformed quadrature weight
 */
template< int I_SIZE,
          int J_SIZE,
          int NUM_NODES >
GEOS_HOST_DEVICE
inline
void accumulateAtuLocalOperator( real64 ( & matrix )[I_SIZE][J_SIZE],
                                 real64 ( & N )[NUM_NODES],
                                 int const ( &perm )[NUM_NODES],
                                 real64 const detJ )
{
  for( int a=0; a < NUM_NODES; ++a )
  {
    for( int i=0; i < I_SIZE; ++i )
    {
      matrix[i][ a*3 + i ] += -N[ perm[ a ] ] * detJ;
      matrix[i][ 3*NUM_NODES + a*3 + i ] += N[ perm[ a ] ] * detJ;
    }
  }
}

/**
 * @brief Assemble the strain-displacement operator (Voigt notation, engineering shear strains, order
 *   xx, yy, zz, yz, xz, xy) from the shape function derivatives.
 * @tparam I_SIZE number of rows (6 strain components)
 * @tparam J_SIZE number of columns (3 DOFs per support point)
 * @tparam NUM_SUPPORTS number of support points
 * @param strainMatrix the strain operator (output)
 * @param dNdX the shape function derivatives
 */
template< int I_SIZE,
          int J_SIZE,
          int NUM_SUPPORTS >
GEOS_HOST_DEVICE
inline
void assembleStrainOperator( real64 ( & strainMatrix )[I_SIZE][J_SIZE],
                             real64 ( & dNdX )[NUM_SUPPORTS][3] )
{
  LvArray::tensorOps::fill< I_SIZE, J_SIZE >( strainMatrix, 0 );  //make 0
  for( int a=0; a < NUM_SUPPORTS; ++a )
  {

    strainMatrix[0][a*3 + 0] = dNdX[a][0];
    strainMatrix[1][a*3 + 1] = dNdX[a][1];
    strainMatrix[2][a*3 + 2] = dNdX[a][2];

    strainMatrix[3][a*3 + 1] = dNdX[a][2];
    strainMatrix[3][a*3 + 2] = dNdX[a][1];

    strainMatrix[4][a*3 + 0] = dNdX[a][2];
    strainMatrix[4][a*3 + 2] = dNdX[a][0];

    strainMatrix[5][a*3 + 0] = dNdX[a][1];
    strainMatrix[5][a*3 + 1] = dNdX[a][0];
  }
}

/**
 * @brief Compute the strain (Voigt, engineering shear) of the bubble function of one face of an element.
 * @tparam NUM_BUBBLE_DOFS the number of bubble DOFs of the element (3 per face)
 * @tparam DISP_TYPE the type of the bubble displacement (3 components)
 * @param[in] strainBubbleMatrix the bubble strain operator B_b of the element (see assembleStrainOperator)
 * @param[in] faceIndex the local index, in the element, of the face carrying the bubble
 * @param[in] bubbleDisp the (total or incremental) bubble displacement of that face
 * @param[out] strain the strain B_b * b of that face's bubble
 */
template< int NUM_BUBBLE_DOFS, typename DISP_TYPE >
GEOS_HOST_DEVICE
inline
void computeFaceBubbleStrain( real64 const ( &strainBubbleMatrix )[6][NUM_BUBBLE_DOFS],
                              localIndex const faceIndex,
                              DISP_TYPE const & bubbleDisp,
                              real64 ( & strain )[6] )
{
  for( int i = 0; i < 6; ++i )
  {
    strain[i] = 0.0;
    for( int j = 0; j < 3; ++j )
    {
      strain[i] += strainBubbleMatrix[i][faceIndex*3+j] * bubbleDisp[j];
    }
  }
}

/**
 * @brief Compute the volumetric strain tr( B_b * b ) of the bubble function of one face of an element.
 * @tparam NUM_BUBBLE_DOFS the number of bubble DOFs of the element (3 per face)
 * @tparam DISP_TYPE the type of the bubble displacement (3 components)
 * @param[in] strainBubbleMatrix the bubble strain operator B_b of the element (see assembleStrainOperator)
 * @param[in] faceIndex the local index, in the element, of the face carrying the bubble
 * @param[in] bubbleDisp the (total or incremental) bubble displacement of that face
 * @return the volumetric strain of that face's bubble
 */
template< int NUM_BUBBLE_DOFS, typename DISP_TYPE >
GEOS_HOST_DEVICE
inline
real64 computeFaceBubbleVolumetricStrain( real64 const ( &strainBubbleMatrix )[6][NUM_BUBBLE_DOFS],
                                          localIndex const faceIndex,
                                          DISP_TYPE const & bubbleDisp )
{
  real64 volumetricStrain = 0.0;
  for( int i = 0; i < 3; ++i )
  {
    for( int j = 0; j < 3; ++j )
    {
      volumetricStrain += strainBubbleMatrix[i][faceIndex*3+j] * bubbleDisp[j];
    }
  }
  return volumetricStrain;
}

} // solidMechanicsConformingContactKernelsHelper

} // geos

#endif /* GEOS_PHYSICSSOLVERS_CONTACT_KERNELS_SOLIDMECHANICSCONFORMINGCONTACTKERNELSHELPER_HPP_ */
