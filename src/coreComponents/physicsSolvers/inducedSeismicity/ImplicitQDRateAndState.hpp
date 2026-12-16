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

#ifndef GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_IMPLICITQDRATEANDSTATE_HPP
#define GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_IMPLICITQDRATEANDSTATE_HPP

#include "QDRateAndStateBase.hpp"

namespace geos
{

/**
 * @class ImplicitQDRateAndState
 * @brief Quasi-dynamic rate-and-state solver with implicit (backward Euler) integration.
 * @details At fixed tractions, the friction and state equations are solved locally per
 * fault element with Newton iterations, and the time step is set from the maximum slip rate
 * and the target slip increment.
 */
class ImplicitQDRateAndState : public QDRateAndStateBase
{
public:
  /// The default nullary constructor is disabled to avoid compiler auto-generation:
  ImplicitQDRateAndState() = delete;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  ImplicitQDRateAndState( const string & name,
                          Group * const parent );

  /// Destructor
  virtual ~ImplicitQDRateAndState() override;

  /// @return the prefix added to the catalog name of solvers derived from this one
  static string derivedSolverPrefix() { return "Implicit";};

  /// Keys of the data registered by this solver
  struct viewKeyStruct : public QDRateAndStateBase::viewKeyStruct
  {
    /// @return target slip increment string
    constexpr static char const * targetSlipIncrementString() { return "targetSlipIncrement"; }
  };

  /**
   * @brief Compute the next time step from the slip rate
   * @details nextDt = targetSlipIncrement / max( V ), with the maximum slip rate over all fault elements and ranks,
   * so that the fastest element slips by about targetSlipIncrement in the next step.
   * @param currentTime the current time (unused)
   * @param currentDt the current time step (unused)
   * @param domain the domain object
   * @return the next time step
   */
  virtual real64 setNextDt( real64 const & currentTime,
                            real64 const & currentDt,
                            DomainPartition & domain ) override final;

  /**
   * @brief Set the slip increment to slip velocity times dt
   * @param subRegion the fault subregion
   * @param dt the time step
   */
  void updateSlip( ElementSubRegionBase & subRegion, real64 const dt ) const;

  virtual real64 solverStep( real64 const & time_n,
                             real64 const & dt,
                             integer const cycleNumber,
                             DomainPartition & domain ) override final;
protected:

  /**
   * @brief Solve the local rate-and-state equations on every fault element, then update the slip
   * @param time_n the time at the beginning of the step
   * @param dt the time step
   * @param domain the domain object
   */
  void solveRateAndStateEquations( real64 const time_n,
                                   real64 const dt,
                                   DomainPartition & domain ) const;

  /// target slip rate
  real64 m_targetSlipIncrement;
};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_IMPLICITQDRATEANDSTATE_HPP */
