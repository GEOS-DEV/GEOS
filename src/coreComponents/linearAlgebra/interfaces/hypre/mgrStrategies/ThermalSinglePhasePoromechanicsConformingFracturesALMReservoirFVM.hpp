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
 * @file ThermalSinglePhasePoromechanicsConformingFracturesALMReservoirFVM.hpp
 */

#ifndef GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRTHERMALSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMRESERVOIRFVM_HPP_
#define GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRTHERMALSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMRESERVOIRFVM_HPP_

#include "linearAlgebra/interfaces/hypre/mgrStrategies/SinglePhasePoromechanicsConformingFracturesALM.hpp"

namespace geos
{

namespace hypre
{

namespace mgr
{

/**
 * @brief ThermalSinglePhasePoromechanicsConformingFracturesALMReservoirFVM strategy.
 *
 * dofLabel: 0 = displacement, x-component
 * dofLabel: 1 = displacement, y-component
 * dofLabel: 2 = displacement, z-component
 * dofLabel: 3 = displacement bubble function, x-component
 * dofLabel: 4 = displacement bubble function, y-component
 * dofLabel: 5 = displacement bubble function, z-component
 * dofLabel: 6 = pressure (cell elem + fracture elems)
 * dofLabel: 7 = temperature (cell elem + fracture elems)
 * dofLabel: 8 = well pressure
 * dofLabel: 9 = well rate
 * dofLabel: 10 = well temperature
 *
 * Ingredients:
 * 1. Level 0 eliminates the fully coupled displacement/bubble block (0-5)
 *    with the nested MGR of the ALM strategies without wells.
 * 2. Level 1 eliminates the thermal well block (8,9,10), as in
 *    ThermalSinglePhasePoromechanicsReservoirFVM.
 * 3. Level 2 eliminates the temperature with an ILU(0) global smoother on the
 *    (p,T) system, as in ThermalSinglePhasePoromechanicsConformingFracturesALM.
 * 4. The reservoir pressure Schur complement is solved with BoomerAMG
 *    (a two-function (p,T) BoomerAMG instead of level 2 converges much worse).
 */
class ThermalSinglePhasePoromechanicsConformingFracturesALMReservoirFVM : public MGRStrategyBase< 3 >
{
public:

  /**
   * @brief Constructor.
   * @param numComponentsPerField array with number of components for each field
   */
  explicit ThermalSinglePhasePoromechanicsConformingFracturesALMReservoirFVM( arrayView1d< int const > const & numComponentsPerField )
    : MGRStrategyBase( totalNumBlocks( numComponentsPerField ) )
  {
    char const * const name = "thermalSinglePhasePoromechanicsConformingFracturesALMReservoirFVM";
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField.size(), 4,
                          GEOS_FMT( "{} requires exactly the displacement, bubble-displacement, flow, and well "
                                    "fields. Any further field would be swept into the well block eliminated on "
                                    "level 1.", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[0], 3,
                          GEOS_FMT( "{} requires three displacement components", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[1], 3,
                          GEOS_FMT( "{} requires three bubble-displacement components", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[2], 2,
                          GEOS_FMT( "{} requires two reservoir flow components (pressure, temperature)", name ) );

    // Level 0: eliminate displacement and bubble displacement, keep p, T and the well block
    for( HYPRE_Int label = 6; label < m_numBlocks; ++label )
    {
      m_labels[0].push_back( label );
    }
    // Level 1: eliminate the well block, keep p and T
    m_labels[1].push_back( 6 );
    m_labels[1].push_back( 7 );
    // Level 2: eliminate the temperature, keep the pressure
    m_labels[2].push_back( 6 );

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

    // Level 1: thermal well block
    m_levelFRelaxType[1]          = MGRFRelaxationType::gsElimWInverse;
    m_levelFRelaxIters[1]         = 1;
    m_levelGlobalSmootherType[1]  = MGRGlobalSmootherType::none;
    m_levelGlobalSmootherIters[1] = 0;
    m_levelInterpType[1]          = MGRInterpolationType::blockJacobi;
    m_levelRestrictType[1]        = MGRRestrictionType::injection;
    m_levelCoarseGridMethod[1]    = MGRCoarseGridMethod::galerkin;

    // Level 2: temperature reduction, smoothed by ILU(0) on the (p,T) system
    m_levelFRelaxType[2]          = MGRFRelaxationType::none;
    m_levelInterpType[2]          = MGRInterpolationType::injection;
    m_levelRestrictType[2]        = MGRRestrictionType::partialColLumped;
    m_levelCoarseGridMethod[2]    = MGRCoarseGridMethod::galerkin;
    m_levelGlobalSmootherType[2]  = MGRGlobalSmootherType::ilu0;
    m_levelGlobalSmootherIters[2] = 1;
  }

  /**
   * @brief Adjust the hierarchy to the state of the wells.
   * @param mgrParams MGR configuration parameters
   */
  void configure( LinearSolverParameters::MGR const & mgrParams )
  {
    // with all the wells shut, the well block is not invertible by elimination
    if( mgrParams.areWellsShut )
    {
      m_levelFRelaxType[1] = MGRFRelaxationType::jacobi;
    }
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
    configure( mgrParams );
    setReduction( precond, mgrData );
    setMGRCycleSettings( precond.ptr );

    setupSinglePhaseALMNestedMGR( precond, mgrData );

    // Configure the BoomerAMG solver used as the coarse solver for the
    // pressure reduced system.
    setPressureAMG( mgrData.coarseSolver );
  }
};

} // namespace mgr

} // namespace hypre

} // namespace geos

#endif /*GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRTHERMALSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMRESERVOIRFVM_HPP_*/
