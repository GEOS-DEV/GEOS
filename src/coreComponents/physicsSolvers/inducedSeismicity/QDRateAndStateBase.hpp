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

#ifndef GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_QDRATEANDSTATEBASE_HPP
#define GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_QDRATEANDSTATEBASE_HPP

#include "physicsSolvers/PhysicsSolverBase.hpp"

namespace geos
{

/**
 * @class QDRateAndStateBase
 * @brief Base class of the quasi-dynamic rate-and-state fault solvers.
 * @details Holds the fault slip, state and traction fields and the shear impedance
 * (radiation damping) coefficient shared by the implicit and explicit solvers.
 */
class QDRateAndStateBase : public PhysicsSolverBase
{
public:
  /// The default nullary constructor is disabled to avoid compiler auto-generation:
  QDRateAndStateBase() = delete;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  QDRateAndStateBase( const string & name,
                      Group * const parent );

  /// Destructor
  virtual ~QDRateAndStateBase() override;

  /**
   * @brief Register the fault fields on the mesh
   * @param meshBodies the group containing the mesh bodies
   */
  virtual void registerDataOnMesh( Group & meshBodies ) override;

  /// Keys of the data registered by this solver
  struct viewKeyStruct : public PhysicsSolverBase::viewKeyStruct
  {
    /// @return Friction law name string
    constexpr static char const * frictionLawNameString() { return "frictionLawName"; }
    /// @return Shear impedance string
    constexpr static char const * shearImpedanceString() { return "shearImpedance"; }
  };

  /**
   * @brief Save the current state of the solver fields
   * @param domain the domain object
   */
  void saveState( DomainPartition & domain ) const;

  /**
   * @brief Check that only one of slip rate or slip velocity are specified as initial conditions
   * and initialize the unspecified field
   * @param subRegion the element subregion
   */
  void enforceRateAndVelocityConsistency( SurfaceElementSubRegion & subRegion ) const;

  /**
   * @brief Compute stresses and update tractions on the fault
   * @param time_n the current time
   * @param dt the time step
   * @param cycleNumber the current cycle number
   * @param domain the domain object
   * @return the time step size achieved by the stress update
   */
  virtual real64 updateStresses( real64 const & time_n,
                                 real64 const & dt,
                                 const int cycleNumber,
                                 DomainPartition & domain ) const = 0;

  /**
   * @brief Apply initial conditions to fields on the fault
   * @param cycleNumber the current cycle number
   * @param domain the domain object
   */
  virtual void applyInitialConditionsToFault( int const cycleNumber,
                                              DomainPartition & domain ) const;

protected:

  /// shear impedance
  real64 m_shearImpedance;
};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_INDUCEDSEISMICTY_QDRATEANDSTATEBASE_HPP */
