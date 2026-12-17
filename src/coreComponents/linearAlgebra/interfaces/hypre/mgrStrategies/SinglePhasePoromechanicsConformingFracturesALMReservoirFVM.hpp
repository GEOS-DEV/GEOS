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
 * @file SinglePhasePoromechanicsConformingFracturesALMReservoirFVM.hpp
 */

#ifndef GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMRESERVOIRFVM_HPP_
#define GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMRESERVOIRFVM_HPP_

#include "linearAlgebra/interfaces/hypre/HypreMGR.hpp"
#include "linearAlgebra/interfaces/hypre/mgrStrategies/SinglePhasePoromechanicsConformingFracturesALM.hpp"

namespace geos
{

namespace hypre
{

namespace mgr
{

/**
 * @brief SinglePhasePoromechanicsConformingFracturesALMReservoirFVM strategy.
 *
 * dofLabel: 0 = displacement, x-component
 * dofLabel: 1 = displacement, y-component
 * dofLabel: 2 = displacement, z-component
 * dofLabel: 3 = displacement bubble function, x-component
 * dofLabel: 4 = displacement bubble function, y-component
 * dofLabel: 5 = displacement bubble function, z-component
 * dofLabel: 6 = pressure (cell elem + fracture elems)
 * dofLabel: 7 = well pressure
 * dofLabel: 8 = well rate
 *
 * Ingredients:
 * 1. Level 0 eliminates the fully coupled displacement/bubble block (0-5) with
 *    the nested MGR of SinglePhasePoromechanicsConformingFracturesALM
 *    (AMG on nodal displacement, AMG on the bubble block). Eliminating the
 *    bubble block alone with a point smoother, then the nodal displacement,
 *    does not converge on a real fault case.
 * 2. Level 1 eliminates the well block (7,8), as in
 *    SinglePhasePoromechanicsReservoirFVM. Leaving the well unknowns in the
 *    coarse grid would hand BoomerAMG the well rate and BHP constraint rows,
 *    which have no elliptic structure.
 * 3. The reservoir pressure Schur complement is solved with BoomerAMG.
 * 4. The MGR V-cycle uses pre-relaxation only and no global smoother.
 * See ThermalSinglePhasePoromechanicsConformingFracturesALMReservoirFVM for
 * the thermal variant.
 */
class SinglePhasePoromechanicsConformingFracturesALMReservoirFVM : public MGRStrategyBase< 2 >
{
public:

  /**
   * @brief Constructor.
   * @param numComponentsPerField array with number of components for each field
   */
  explicit SinglePhasePoromechanicsConformingFracturesALMReservoirFVM( arrayView1d< int const > const & numComponentsPerField )
    : MGRStrategyBase( totalNumBlocks( numComponentsPerField ) )
  {
    char const * const name = "singlePhasePoromechanicsConformingFracturesALMReservoirFVM";
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField.size(), 4,
                          GEOS_FMT( "{} requires exactly the displacement, bubble-displacement, flow, and well "
                                    "fields. Any further field would be swept into the well block eliminated on "
                                    "level 1.", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[0], 3,
                          GEOS_FMT( "{} requires three displacement components", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[1], 3,
                          GEOS_FMT( "{} requires three bubble-displacement components", name ) );
    GEOS_ERROR_IF_NE_MSG( numComponentsPerField[2], 1,
                          GEOS_FMT( "{} requires one reservoir flow component (pressure)", name ) );

    // Level 0: eliminate displacement and bubble displacement, keep pressure and the well block
    for( HYPRE_Int label = 6; label < m_numBlocks; ++label )
    {
      m_labels[0].push_back( label );
    }
    // Level 1: eliminate the well block, keep pressure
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

    // Level 1: well block
    m_levelFRelaxType[1]          = MGRFRelaxationType::gsElimWInverse;
    m_levelFRelaxIters[1]         = 1;
    m_levelGlobalSmootherType[1]  = MGRGlobalSmootherType::none;
    m_levelGlobalSmootherIters[1] = 0;
    m_levelInterpType[1]          = MGRInterpolationType::blockJacobi;
    m_levelRestrictType[1]        = MGRRestrictionType::injection;
    m_levelCoarseGridMethod[1]    = MGRCoarseGridMethod::galerkin;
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

#endif /*GEOS_LINEARALGEBRA_INTERFACES_HYPREMGRSINGLEPHASEPOROMECHANICSCONFORMINGFRACTURESALMRESERVOIRFVM_HPP_*/
