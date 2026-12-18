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
 * @file GeochemistryReactionDriver.hpp
 */

#ifndef GEOS_CONSTITUTIVE_GEOCHEMISTRY_GEOCHEMISTRYREACTIONDRIVER_HPP_
#define GEOS_CONSTITUTIVE_GEOCHEMISTRY_GEOCHEMISTRYREACTIONDRIVER_HPP_

#include "events/tasks/TaskBase.hpp"
#include "common/format/EnumStrings.hpp"
#include "constitutive/HPCReact/src/reactions/geochemistry/GeochemicalSystems.hpp"
#include "constitutive/HPCReact/src/reactions/reactionsSystems/EquilibriumReactions.hpp"
#include "constitutive/HPCReact/src/reactions/massActions/MassActions.hpp"

namespace geos
{

/**
 * @class GeochemistryReactionDriver
 *
 * Standalone driver for testing HPCReact geochemical equilibrium calculations.
 * Allows users to specify a geochemical system (ultramafic, carbonate, etc.),
 * initial primary species concentrations, and computes equilibrium concentrations
 * for all species using HPCReact's enforceEquilibrium functions.
 */
class GeochemistryReactionDriver : public TaskBase
{
public:
  GeochemistryReactionDriver( string const & name, Group * const parent );
  ~GeochemistryReactionDriver() override;

  static string catalogName() { return "GeochemistryReactionDriver"; }

  /// Available geochemical systems
  enum class GeochemicalSystem : integer
  {
    ultramafic,
    carbonate,
    carbonateAllEquilibrium,
    forge
  };

  void postInputInitialization() override;

  bool execute( real64 const time_n,
                real64 const dt,
                integer const cycleNumber,
                integer const eventCounter,
                real64 const eventProgress,
                DomainPartition & domain ) override;

private:
  /**
   * @struct viewKeyStruct holds XML input keys
   */
  struct viewKeyStruct
  {
    constexpr static char const * geochemicalSystemString() { return "geochemicalSystem"; }
    constexpr static char const * speciesConcentrationString() { return "speciesConcentration"; }
    constexpr static char const * temperatureString() { return "temperature"; }
    constexpr static char const * outputString() { return "output"; }
  };

  /**
   * @brief Run equilibrium calculation for a specific system
   * @param params The system parameters (stoichiometric matrix, equilibrium constants, etc.)
   */
  template< typename SYSTEM_TYPE >
  void runEquilibriumCalculation( SYSTEM_TYPE const & params );

  /**
   * @brief Output results to file
   */
  void outputResults() const;

  /// Geochemical system type (ultramafic, carbonate, etc.)
  GeochemicalSystem m_systemType;

  /// User-specified concentrations for all species [mol/kg solvent]
  array1d< real64 > m_speciesConcentration;

  /// Temperature [K]
  real64 m_temperature;

  /// Output file path
  string m_outputFile;

  /// Results storage
  array1d< real64 > m_primarySpeciesConcentration;
  array1d< real64 > m_logPrimarySpeciesConcentration;
  array1d< real64 > m_secondarySpeciesConcentration;
  array1d< real64 > m_aggregateConcentration;
};

/// Declare strings associated with enumeration values
ENUM_STRINGS( GeochemistryReactionDriver::GeochemicalSystem,
              "ultramafic",
              "carbonate",
              "carbonateAllEquilibrium",
              "forge" );

} // namespace geos

#endif /* GEOS_CONSTITUTIVE_GEOCHEMISTRY_GEOCHEMISTRYREACTIONDRIVER_HPP_ */
