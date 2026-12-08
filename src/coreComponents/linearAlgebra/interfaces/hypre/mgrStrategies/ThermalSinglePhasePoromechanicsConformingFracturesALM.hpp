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
 * Ingredients:
 * 1. Level 0: the F-block is the coupled displacement/bubble block, relaxed
 *    by the same nested MGR as SinglePhasePoromechanicsConformingFracturesALM
 *    (nodal displacement AMG, bubble AMG).
 * 2. Level 1: temperature is eliminated from the pressure/temperature Schur
 *    complement with a True-IMPES-like partial column-lumped restriction and
 *    one ILU(0) global smoothing sweep over the pressure/temperature system,
 *    as in ThermalCompositionalMultiphaseFVM. The ILU(0) handles the
 *    advection-dominated energy equation in conductive faults, where a single
 *    two-function AMG on (p,T) does not converge.
 * 3. The pressure coarse system is solved with BoomerAMG.
 */
class ThermalSinglePhasePoromechanicsConformingFracturesALM : public MGRStrategyBase< 2 >
{
public:

  /**
   * @brief Constructor.
   * @param numComponentsPerField array with number of components for each field
   */
  explicit ThermalSinglePhasePoromechanicsConformingFracturesALM( arrayView1d< int const > const & numComponentsPerField )
    : MGRStrategyBase( totalNumBlocks( numComponentsPerField ) )
  {
    char const * const name = "thermalSinglePhasePoromechanicsConformingFracturesALM";
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField.size(), 3,
                          GEOS_FMT( "{} requires exactly the displacement, bubble-displacement, and flow fields. "
                                    "Use the ALMReservoirFVM variant when wells are present.", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[0], 3,
                          GEOS_FMT( "{} requires three displacement components", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[1], 3,
                          GEOS_FMT( "{} requires three bubble-displacement components", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[2], 2,
                          GEOS_FMT( "{} requires two flow components (pressure, temperature)", name ) );

    // Level 0: eliminate displacement and bubble displacement, keep p and T
    m_labels[0].push_back( 6 );
    m_labels[0].push_back( 7 );
    // Level 1: eliminate temperature, keep pressure
    m_labels[1].push_back( 6 );

    setupLabels();

    // Level 0: nested MGR F-relaxation over all six displacement unknowns.
    // HYPRE requires the AMG F-relaxation enum for the callback-based solver.
    m_levelFRelaxType[0]          = MGRFRelaxationType::amgVCycle;
    m_levelFRelaxIters[0]         = 1;
    m_levelGlobalSmootherType[0]  = MGRGlobalSmootherType::none;
    m_levelGlobalSmootherIters[0] = 0;
    m_levelInterpType[0]          = MGRInterpolationType::jacobi;
    m_levelRestrictType[0]        = MGRRestrictionType::injection;
    m_levelCoarseGridMethod[0]    = MGRCoarseGridMethod::galerkin;

    // Level 1: temperature reduction, smoothed by ILU(0) on the (p,T) system
    m_levelFRelaxType[1]          = MGRFRelaxationType::none;
    m_levelInterpType[1]          = MGRInterpolationType::injection;
    m_levelRestrictType[1]        = MGRRestrictionType::partialColLumped;
    m_levelCoarseGridMethod[1]    = MGRCoarseGridMethod::galerkin;
    m_levelGlobalSmootherType[1]  = MGRGlobalSmootherType::ilu0;
    m_levelGlobalSmootherIters[1] = 1;
  }

  /**
   * @brief Setup the MGR strategy.
   * @param mgrParams MGR configuration parameters
   * @param precond preconditioner wrapper
   * @param mgrData auxiliary MGR data
   */
  void setup( LinearSolverParameters::MGR const & mgrParams,
              HyprePrecWrapper & precond,
              HypreMGRData & mgrData )
  {
    GEOS_UNUSED_VAR( mgrParams );
    setReduction( precond, mgrData );
    setMGRCycleSettings( precond.ptr );

    setupSinglePhaseALMNestedMGR( precond, mgrData );

    // Configure the BoomerAMG solver used as the outer coarse solver for the
    // pressure reduced system.
    setPressureAMG( mgrData.coarseSolver );
  }
};

} // namespace mgr

} // namespace hypre

} // namespace geos

#endif /*GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRTHERMALSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALM_HPP_*/
