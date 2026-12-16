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

#ifndef GEOS_PHYSICSSOLVERS_INDUCED_SEISMICITY_SEISMICITYRATE_HPP
#define GEOS_PHYSICSSOLVERS_INDUCED_SEISMICITY_SEISMICITYRATE_HPP

#include "physicsSolvers/PhysicsSolverBase.hpp"

namespace geos
{

/**
 * @class SeismicityRate
 * @brief Solver for the seismicity rate of a fault population with a prescribed orientation.
 * @details The stress from a stress solver (or from boundary conditions on the projected
 * tractions) is projected on the fault orientation, and the seismicity rate follows from the
 * closed-form integral solution of Heimisson and Segall (2018) to the Dieterich (1994) ODE.
 */
class SeismicityRate : public PhysicsSolverBase
{
public:
  /// The default nullary constructor is disabled to avoid compiler auto-generation:
  SeismicityRate() = delete;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  SeismicityRate( const string & name,
                  Group * const parent );

  /// Destructor
  virtual ~SeismicityRate() override;

  /// @return the name of this solver in the object catalog
  static string catalogName() { return "SeismicityRate"; }

  /**
   * @return Get the final class Catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }

  /**
   * @brief Register the seismicity rate and projected traction fields on the mesh
   * @param meshBodies the group containing the mesh bodies
   */
  virtual void registerDataOnMesh( Group & meshBodies ) override;

  /// Keys of the data registered by this solver
  struct viewKeyStruct : public PhysicsSolverBase::viewKeyStruct
  {
    /// @return stress solver name string
    static constexpr char const * stressSolverNameString() { return "stressSolverName"; }
    /// @return initial fault normal traction string
    static constexpr char const * initialFaultNormalTractionString() { return "initialFaultNormalTraction"; }
    /// @return initial fault shear traction string
    static constexpr char const * initialFaultShearTractionString() { return "initialFaultShearTraction"; }
    /// @return fault normal direction string
    static constexpr char const * faultNormalDirectionString() { return "faultNormalDirection"; }
    /// @return fault shear direction string
    static constexpr char const * faultShearDirectionString() { return "faultShearDirection"; }
    /// @return direct effect string
    static constexpr char const * directEffectString() { return "directEffect"; }
    /// @return background stressing rate string
    static constexpr char const * backgroundStressingRateString() { return "backgroundStressingRate"; }
  };

  virtual real64 solverStep( real64 const & time_n,
                             real64 const & dt,
                             integer const cycleNumber,
                             DomainPartition & domain ) override final;

  /**
   * @brief single step advance in computing the seismicity rate based on
   *  stress history according to closed form integral solution (Heimisson & Segall, 2018)
   *  to the ODE formulated by Dieterich, 1994
   * @param time_n time at previous converged step
   * @param dt time step size
   * @param subRegion ElementSubRegionBase to compute the solution in
   */
  void integralSolverStep( real64 const & time_n,
                           real64 const & dt,
                           ElementSubRegionBase & subRegion );

  /**
   * @brief called in SolverStep after member stress solver is called to
   *  project the stress state to pre-defined fault orientations
   * @param subRegion The ElementSubRegionBase that will have the stress information
   */
  void updateFaultTraction( ElementSubRegionBase & subRegion ) const;

  /**
   * @brief save the old state
   * @param subRegion
   */
  void saveOldState( ElementSubRegionBase & subRegion ) const;

  /**
   * @brief Add the contribution of the pore pressure, -biotCoefficient * pres * I, to the normal and shear tractions
   *   projected on the fault, to obtain the total tractions
   * @param biotCoefficient the Biot coefficient of each element
   * @param pres the pressure of each element
   * @param faultNormalProjectionTensor the tensor, in Voigt notation, that projects a stress on the fault normal
   * @param faultShearProjectionTensor the tensor, in Voigt notation, that projects a stress on the fault shear direction
   * @param sig the normal traction on the fault, updated in place
   * @param tau the shear traction on the fault, updated in place
   */
  void computeTotalStressOnFault( arrayView1d< real64 const > const & biotCoefficient,
                                  arrayView1d< real64 const > const & pres,
                                  real64 const (&faultNormalProjectionTensor)[6],
                                  real64 const (&faultShearProjectionTensor)[6],
                                  arrayView1d< real64 > const & sig,
                                  arrayView1d< real64 > const & tau ) const;

  /**
   * @brief called in SolverStep before member stress solver is called to
   *  project the initial stress state to pre-defined fault orientations,
   *  only when cycleNumber == 0
   * @param time_n the current time
   * @param cycleNumber current cycle number
   * @param domain The DomainPartition of the problem
   */
  void initializeFaultTraction( real64 const time_n,
                                integer const cycleNumber,
                                DomainPartition & domain ) const;


protected:

  /**
   * @brief update the stresses either by asking the stressSolver or by applying b.c.
   * @param time_n the current time
   * @param dt the current time step
   * @param cycleNumber the cycle number
   * @param domain the DomainPartion group
   * @return the time step achieved by the stress solver, or dt when boundary conditions are applied
   */
  real64 updateStresses( real64 const & time_n,
                         real64 const & dt,
                         const int cycleNumber,
                         DomainPartition & domain ) const;


  /**
   * @brief Build the Voigt tensors that project a stress on the fault normal and shear directions
   * @details With n the normal and s the shear direction, the normal traction is
   * sig = n.sigma.n and the shear traction tau = s.sigma.n; the off-diagonal Voigt entries
   * carry the factor 2 (normal) or the symmetrized sum (shear).
   * @param faultNormalProjectionTensor the normal projection tensor, filled on output
   * @param faultShearProjectionTensor the shear projection tensor, filled on output
   */
  void constructFaultStressProjectionTensors( real64 ( &faultNormalProjectionTensor )[6],
                                              real64 ( &faultShearProjectionTensor )[6] ) const;

  virtual void postInputInitialization() override;

  /// pointer to stress solver
  PhysicsSolverBase *m_stressSolver;

  /// stress solver name string
  string m_stressSolverName;

  /// fault orientation: normal direction
  R1Tensor m_faultNormalDirection;

  /// fault orientation: shear direction
  R1Tensor m_faultShearDirection;

  /// direct effect coefficient
  real64 m_directEffect;

  /// bacground stressing rate
  real64 m_backgroundStressingRate;
};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_INDUCED_SEISMICITY_SEISMICITYRATE_HPP */
