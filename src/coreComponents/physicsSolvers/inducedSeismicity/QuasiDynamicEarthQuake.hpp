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


#ifndef GEOS_PHYSICSSOLVERS_INDUCED_QUASIDYNAMICEARTHQUAKE_HPP
#define GEOS_PHYSICSSOLVERS_INDUCED_QUASIDYNAMICEARTHQUAKE_HPP

#include "ImplicitQDRateAndState.hpp"

namespace geos
{

/**
 * @class QuasiDynamicEarthQuake
 * @brief Quasi-dynamic earthquake solver: a rate-and-state fault coupled to a stress solver.
 * @tparam RSSOLVER_TYPE the rate-and-state solver (implicit or explicit) this class derives from
 * @details Each step imposes the slip increment as a target displacement jump on the
 * stress solver, then adds the background stress to the resulting fault traction.
 */
template< typename RSSOLVER_TYPE = ImplicitQDRateAndState >
class QuasiDynamicEarthQuake : public RSSOLVER_TYPE
{
public:

  /// The default nullary constructor is disabled to avoid compiler auto-generation:
  QuasiDynamicEarthQuake() = delete;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  QuasiDynamicEarthQuake( const string & name,
                          dataRepository::Group * const parent );

  /// Destructor
  virtual ~QuasiDynamicEarthQuake() override;

  /// @return the name of this solver in the object catalog
  static string catalogName() { return RSSOLVER_TYPE::derivedSolverPrefix() + "QuasiDynamicEQ"; }

  /**
   * @return Get the final class Catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }

  /// Keys of the data registered by this solver
  struct viewKeyStruct : public RSSOLVER_TYPE::viewKeyStruct
  {
    /// @return stress solver name string
    static constexpr char const * stressSolverNameString() { return "stressSolverName"; }
  };

  void postInputInitialization() override final;

  /**
   * @brief Copy the slip increment into the target incremental displacement jump of the stress solver
   * @details The normal component of the target jump is set to zero, and the two shear components
   * to deltaSlip.
   * @param domain the domain object
   */
  void setTargetDispJump( DomainPartition & domain ) const;

  virtual real64 updateStresses( real64 const & time_n,
                                 real64 const & dt,
                                 const int cycleNumber,
                                 DomainPartition & domain ) const override final;

private:

  string m_stressSolverName;

  PhysicsSolverBase * m_stressSolver;

};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_INDUCED_QUASIDYNAMICEQBASE_HPP */
