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
 * @file ThermalSinglePhasePoromechanicsConformingFracturesALM.hpp
 */

#ifndef GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRTHERMALSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALM_HPP_
#define GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRTHERMALSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALM_HPP_

#include "linearAlgebra/interfaces/hypre/mgrStrategies/SinglePhasePoromechanicsConformingFracturesALM.hpp"

namespace geos
{

namespace hypre
{

namespace mgr
{

/**
 * @brief ThermalSinglePhasePoromechanicsConformingFracturesALM strategy.
 *
 * dofLabel: 0 = displacement, x-component
 * dofLabel: 1 = displacement, y-component
 * dofLabel: 2 = displacement, z-component
 * dofLabel: 3 = displacement bubble function, x-component
 * dofLabel: 4 = displacement bubble function, y-component
 * dofLabel: 5 = displacement bubble function, z-component
 * dofLabel: 6 = pressure (cell elem + fracture elems)
 * dofLabel: 7 = temperature (cell elem + fracture elems)
 *
 * Same reduction as SinglePhasePoromechanicsConformingFracturesALM: the outer
 * F-block is the coupled displacement/bubble block, relaxed by the nested MGR
 * (nodal displacement AMG, bubble AMG). The pressure/temperature Schur
 * complement (6,7) is solved with a two-function BoomerAMG, as in
 * ThermalSinglePhasePoromechanics.
 */
class ThermalSinglePhasePoromechanicsConformingFracturesALM : public SinglePhasePoromechanicsConformingFracturesALM
{
public:

  /**
   * @brief Constructor.
   * @param numComponentsPerField array with number of components for each field
   */
  explicit ThermalSinglePhasePoromechanicsConformingFracturesALM( arrayView1d< int const > const & numComponentsPerField )
    : SinglePhasePoromechanicsConformingFracturesALM( numComponentsPerField, true )
  {}
};

} // namespace mgr

} // namespace hypre

} // namespace geos

#endif /*GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRTHERMALSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALM_HPP_*/
