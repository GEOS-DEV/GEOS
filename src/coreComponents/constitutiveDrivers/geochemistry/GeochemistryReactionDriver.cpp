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
 * @file GeochemistryReactionDriver.cpp
 */

#include "GeochemistryReactionDriver.hpp"
#include "constitutiveDrivers/LogLevelsInfo.hpp"
#include "common/MpiWrapper.hpp"
#include <fstream>

namespace geos
{
using namespace dataRepository;

GeochemistryReactionDriver::GeochemistryReactionDriver( string const & name, Group * const parent )
  : TaskBase( name, parent ),
    m_temperature( 298.15 ) // Default: 25°C
{
  registerWrapper( viewKeyStruct::geochemicalSystemString(), &m_systemType )
    .setInputFlag( InputFlags::REQUIRED )
    .setDescription( "Geochemical system: ultramafic, carbonate, carbonateAllEquilibrium, or forge" );

  registerWrapper( viewKeyStruct::speciesConcentrationString(),
                   &m_speciesConcentration )
    .setInputFlag( InputFlags::REQUIRED )
    .setDescription( "Initial concentrations for all species in the system [mol/kg solvent]" );

  registerWrapper( viewKeyStruct::temperatureString(), &m_temperature )
    .setApplyDefaultValue( 298.15 )
    .setInputFlag( InputFlags::OPTIONAL )
    .setDescription( "Temperature [K]" );

  registerWrapper( viewKeyStruct::outputString(), &m_outputFile )
    .setInputFlag( InputFlags::OPTIONAL )
    .setApplyDefaultValue( "none" )
    .setDescription( "Output file for results" );

  addLogLevel< logInfo::LogOutput >();
}

GeochemistryReactionDriver::~GeochemistryReactionDriver() = default;

void GeochemistryReactionDriver::postInputInitialization()
{
  // Validate that the number of species matches the system
  integer expectedNumSpecies = 0;

  switch( m_systemType )
  {
    case GeochemicalSystem::ultramafic:
      expectedNumSpecies = 25; // Total species in ultramafic system
      break;
    case GeochemicalSystem::carbonate:
      expectedNumSpecies = 17; // Total species in carbonate system (verify)
      break;
    case GeochemicalSystem::carbonateAllEquilibrium:
      expectedNumSpecies = 17; // Total species in carbonate system (verify)
      break;
    case GeochemicalSystem::forge:
      expectedNumSpecies = 15; // Total species in forge system (verify)
      break;
  }

  GEOS_THROW_IF( m_speciesConcentration.size() != expectedNumSpecies,
                 GEOS_FMT( "Expected {} species concentrations for system, got {}",
                           expectedNumSpecies, m_speciesConcentration.size() ),
                 InputError, getDataContext() );
}

bool GeochemistryReactionDriver::execute( real64 const GEOS_UNUSED_PARAM( time_n ),
                                          real64 const GEOS_UNUSED_PARAM( dt ),
                                          integer const GEOS_UNUSED_PARAM( cycleNumber ),
                                          integer const GEOS_UNUSED_PARAM( eventCounter ),
                                          real64 const GEOS_UNUSED_PARAM( eventProgress ),
                                          DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  // Should run in serial only
  GEOS_THROW_IF( MpiWrapper::commRank() > 0,
                 "GeochemistryReactionDriver should only be run in serial",
                 RuntimeError );

  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "Launching GeochemistryReactionDriver" );
  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "  System: " << static_cast<integer>(m_systemType) );
  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "  Temperature: " << m_temperature << " K" );
  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "  Num Species: " << m_speciesConcentration.size() );

  // Dispatch to appropriate system (pass the predefined constexpr instance)
  switch( m_systemType )
  {
    case GeochemicalSystem::ultramafic:
      runEquilibriumCalculation( hpcReact::geochemistry::ultramaficSystem );
      break;
    case GeochemicalSystem::carbonate:
      runEquilibriumCalculation( hpcReact::geochemistry::carbonateSystem );
      break;
    case GeochemicalSystem::carbonateAllEquilibrium:
      runEquilibriumCalculation( hpcReact::geochemistry::carbonateSystemAllEquilibrium );
      break;
    case GeochemicalSystem::forge:
      runEquilibriumCalculation( hpcReact::geochemistry::forgeSystem );
      break;
  }

  if( m_outputFile != "none" )
  {
    outputResults();
  }

  return false;
}

template< typename SYSTEM_TYPE >
void GeochemistryReactionDriver::runEquilibriumCalculation( SYSTEM_TYPE const & params )
{
  using namespace hpcReact::reactionsSystems;

  // Define the equilibrium reaction system
  using EquilibriumReactionsType = EquilibriumReactions< real64, integer, localIndex >;

  // Get dimensions
  integer const numSecondary = params.numSecondarySpecies();
  integer const numTotal = m_speciesConcentration.size();
  integer const numPrimary = numTotal - numSecondary;

  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "  Num Primary Species: " << numPrimary );
  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "  Num Secondary Species: " << numSecondary );

  // Allocate arrays for results
  m_primarySpeciesConcentration.resize( numPrimary );
  m_logPrimarySpeciesConcentration.resize( numPrimary );
  m_secondarySpeciesConcentration.resize( numSecondary );
  m_aggregateConcentration.resize( numPrimary );

  // Create working arrays for enforceEquilibrium_Extents
  // This function updates ALL species concentrations in place
  array1d< real64 > allSpeciesConcentrations( numTotal );
  array1d< real64 > allSpeciesConcentrations0( numTotal );

  // Copy input concentrations as initial guess and backup
  for( integer i = 0; i < numTotal; ++i )
  {
    allSpeciesConcentrations[i] = m_speciesConcentration[i];
    allSpeciesConcentrations0[i] = m_speciesConcentration[i];
  }

  // Debug: print input concentrations
  for(integer i = 0; i<numTotal ; i++)
    std::cout << "m_speciesConcentration[" << i << "]=" << m_speciesConcentration[i] << "\n";

  std::cout << "numPrimary = " << numPrimary << "\n";
  std::cout << "numSecondary = " << numSecondary << "\n";

  // Create views (need lvalue references)
  arrayView1d< real64 > speciesView0 = allSpeciesConcentrations0.toView();
  arrayView1d< real64 > speciesView = allSpeciesConcentrations.toView();

  std::cout << "calling enforceEquilibrium_Extents \n";

  // Call HPCReact's enforceEquilibrium_Extents
  // This solves for equilibrium and updates ALL species concentrations in place
  EquilibriumReactionsType::enforceEquilibrium_Extents(
    m_temperature,
    params,
    speciesView0, // Initial concentrations for all species
    speciesView   // Output: Updated equilibrium concentrations for all species
  );

  std::cout << "back from enforceEquilibrium_Extents \n";

  // Extract results - species are ordered as [secondary | primary]
  // Extract secondary species concentrations
  for( integer i = 0; i < numSecondary; ++i )
  {
    m_secondarySpeciesConcentration[i] = allSpeciesConcentrations[i];
    std::cout << "m_secondarySpeciesConcentration[" << i << "] = " << m_secondarySpeciesConcentration[i] << "\n";
  }

  // Extract primary species concentrations and compute logs
  for( integer i = 0; i < numPrimary; ++i )
  {
    m_primarySpeciesConcentration[i] = allSpeciesConcentrations[numSecondary + i];
    m_logPrimarySpeciesConcentration[i] = std::log( m_primarySpeciesConcentration[i] );
    std::cout << "m_primarySpeciesConcentration[" << i << "] = " << m_primarySpeciesConcentration[i] << "\n";
  }

  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "Equilibrium calculation complete" );
}

void GeochemistryReactionDriver::outputResults() const
{
  std::ofstream file( m_outputFile );
  GEOS_THROW_IF( !file.is_open(),
                 GEOS_FMT( "Failed to open output file: {}", m_outputFile ),
                 InputError );

  file << "# GeochemistryReactionDriver Results\n";
  file << "# Temperature: " << m_temperature << " K\n";
  file << "\n# Primary Species (log concentrations):\n";
  for( integer i = 0; i < m_logPrimarySpeciesConcentration.size(); ++i )
  {
    file << i << " " << m_logPrimarySpeciesConcentration[i] << "\n";
  }

  file << "\n# Secondary Species (concentrations):\n";
  for( integer i = 0; i < m_secondarySpeciesConcentration.size(); ++i )
  {
    file << i << " " << m_secondarySpeciesConcentration[i] << "\n";
  }

  file << "\n# Aggregate Concentrations:\n";
  for( integer i = 0; i < m_aggregateConcentration.size(); ++i )
  {
    file << i << " " << m_aggregateConcentration[i] << "\n";
  }

  file.close();
  GEOS_LOG_LEVEL_RANK_0( logInfo::LogOutput, "Results written to " << m_outputFile );
}

// Register in TaskBase catalog
REGISTER_CATALOG_ENTRY( TaskBase,
                        GeochemistryReactionDriver,
                        string const &,
                        dataRepository::Group * const )

} // namespace geos
