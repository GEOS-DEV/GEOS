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
 * @file ThermalCompressibleSinglePhaseFluid.cpp
 */

#include "ThermalCompressibleSinglePhaseFluid.hpp"

#include "constitutive/fluid/singlefluid/SingleFluidFields.hpp"
#include "functions/FunctionManager.hpp"

#include <cmath>
#include <utility>

namespace geos
{

using namespace dataRepository;

namespace constitutive
{

ThermalCompressibleSinglePhaseFluid::ThermalCompressibleSinglePhaseFluid( string const & name, Group * const parent ):
  CompressibleSinglePhaseFluid( name, parent )
{
  m_numDOF = 2;

  registerWrapper( viewKeyStruct::thermalExpansionCoeffString(), &m_thermalExpansionCoeff ).
    setApplyDefaultValue( 0.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Fluid thermal expansion coefficient. Unit: 1/K" );

  registerWrapper( viewKeyStruct::temperatureViscosityCoefficient(), &m_temperatureViscosityCoefficient ).
    setApplyDefaultValue( 0.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Fluid viscosity thermal expansion coefficient at the reference temperature. Unit: 1/K" );

  registerWrapper( viewKeyStruct::viscosityTableNameString(), &m_viscosityTableName ).
    setRTTypeName( rtTypes::CustomTypes::groupNameRef ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Optional linear TableFunction for dynamic viscosity [Pa*s], with axes in pressure [Pa] "
                    "and then temperature [K]. Pressure-only queries use referenceTemperature." );

  registerWrapper( viewKeyStruct::specificHeatCapacityString(), &m_specificHeatCapacity ).
    setApplyDefaultValue( 0.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Fluid heat capacity. Unit: J/kg/K" );

  registerWrapper( viewKeyStruct::referenceTemperatureString(), &m_referenceTemperature ).
    setApplyDefaultValue( 0.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Reference temperature" );

  registerWrapper( viewKeyStruct::referenceInternalEnergyString(), &m_referenceInternalEnergy ).
    setApplyDefaultValue( 0.001 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Reference fluid internal energy" );

  registerWrapper( viewKeyStruct::internalEnergyModelTypeString(), &m_internalEnergyModelType ).
    setApplyDefaultValue( ExponentApproximationType::Linear ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Type of internal energy model. Valid options:\n* " + EnumStrings< ExponentApproximationType >::concat( "\n* " ) );

}

void ThermalCompressibleSinglePhaseFluid::allocateConstitutiveData( Group & parent,
                                                                    localIndex const numPts )
{
  CompressibleSinglePhaseFluid::allocateConstitutiveData( parent, numPts );

  m_internalEnergy.value.setValues< serialPolicy >( m_referenceInternalEnergy );
}

void ThermalCompressibleSinglePhaseFluid::postInputInitialization()
{
  GEOS_THROW_IF( !std::isfinite( m_referenceViscosity ) || m_referenceViscosity <= 0.0,
                 "referenceViscosity must be positive and finite",
                 InputError, getDataContext() );
  GEOS_THROW_IF( !std::isfinite( m_defaultViscosity ) || m_defaultViscosity <= 0.0,
                 "defaultViscosity must be positive and finite",
                 InputError, getDataContext() );
  CompressibleSinglePhaseFluid::postInputInitialization();

  auto const checkNonnegative = [&]( real64 const value, auto const & attribute )
  {
    GEOS_THROW_IF_LT_MSG( value, 0.0,
                          GEOS_FMT( "invalid value of attribute '{}'", attribute ),
                          InputError, getDataContext() );
  };

  checkNonnegative( m_thermalExpansionCoeff, viewKeyStruct::thermalExpansionCoeffString() );
  checkNonnegative( m_temperatureViscosityCoefficient, viewKeyStruct::temperatureViscosityCoefficient() );
  checkNonnegative( m_specificHeatCapacity, viewKeyStruct::specificHeatCapacityString() );
  checkNonnegative( m_referenceInternalEnergy, viewKeyStruct::referenceInternalEnergyString() );

  // Due to the way update wrapper is currently implemented, we can only support one model type
  auto const checkModelType = [&]( ExponentApproximationType const value, ExponentApproximationType const expectedValue, auto const & attribute )
  {
    GEOS_THROW_IF( value != expectedValue,
                   GEOS_FMT( "invalid model type in attribute '{}' (only {} currently supported)",
                             attribute, EnumStrings< ExponentApproximationType >::toString( expectedValue ) ),
                   InputError, getDataContext() );
  };
  checkModelType( m_internalEnergyModelType, ExponentApproximationType::Linear, viewKeyStruct::internalEnergyModelTypeString() );

  m_viscosityTable = nullptr;
  if( m_viscosityTableName.empty() )
  {
    return;
  }

  FunctionManager & functionManager = FunctionManager::getInstance();
  GEOS_THROW_IF( !functionManager.hasGroup< TableFunction >( m_viscosityTableName ),
                 GEOS_FMT( "Viscosity table '{}' must name a TableFunction in Functions", m_viscosityTableName ),
                 InputError, getDataContext() );
  TableFunction & table = functionManager.getGroup< TableFunction >( m_viscosityTableName );
  table.initializeFunction();

  GEOS_THROW_IF( table.getInterpolationMethod() != TableFunction::InterpolationType::Linear,
                 GEOS_FMT( "Viscosity table '{}' must use linear interpolation", table.getName() ),
                 InputError, getDataContext() );
  GEOS_THROW_IF( table.numDimensions() != 2,
                 GEOS_FMT( "Viscosity table '{}' must have two axes: pressure [Pa], then temperature [K]", table.getName() ),
                 InputError, getDataContext() );
  auto const coords = std::as_const( table ).getCoordinates();
  for( localIndex dim = 0; dim < 2; ++dim )
  {
    units::Unit const expectedUnit = dim == 0 ? units::Pressure : units::Temperature;
    units::Unit const unit = table.getDimUnit( dim );
    GEOS_THROW_IF( unit != units::Unknown && unit != expectedUnit,
                   GEOS_FMT( "Viscosity table '{}' axis {} must use {}", table.getName(), dim,
                             units::getDescription( expectedUnit ) ),
                   InputError, getDataContext() );

    auto const axis = coords[dim];
    GEOS_THROW_IF( axis.size() < 2,
                   GEOS_FMT( "Viscosity table '{}' needs at least two coordinates along the {} axis",
                             table.getName(), units::getDescription( expectedUnit ) ),
                   InputError, getDataContext() );
    for( localIndex i = 0; i < axis.size(); ++i )
    {
      GEOS_THROW_IF( !std::isfinite( axis[i] ) || axis[i] < 0.0 || (dim == 1 && axis[i] <= 0.0)
                     || (i > 0 && axis[i] <= axis[i-1]),
                     GEOS_FMT( "Viscosity table '{}' has an invalid coordinate {} at index {} on the {} axis. "
                               "Coordinates must be physical, finite and strictly increasing",
                               table.getName(), axis[i], i, units::getDescription( expectedUnit ) ),
                     InputError, getDataContext() );
    }
  }

  auto const values = std::as_const( table ).getValues();
  localIndex const pressureCount = coords.sizeOfArray( 0 );
  GEOS_THROW_IF( values.size() / pressureCount != coords.sizeOfArray( 1 ) || values.size() % pressureCount != 0,
                 GEOS_FMT( "Viscosity table '{}' needs one value per pressure-temperature pair. "
                           "Found {} viscosity values for {} pressures and {} temperatures",
                           table.getName(), values.size(), pressureCount, coords.sizeOfArray( 1 ) ),
                 InputError, getDataContext() );
  units::Unit const valueUnit = table.getValueUnit();
  GEOS_THROW_IF( valueUnit != units::Unknown && valueUnit != units::Viscosity,
                 GEOS_FMT( "Viscosity table '{}' values must use Pa*s", table.getName() ),
                 InputError, getDataContext() );
  for( localIndex i = 0; i < values.size(); ++i )
  {
    GEOS_THROW_IF( !std::isfinite( values[i] ) || values[i] <= 0.0,
                   GEOS_FMT( "Viscosity table '{}' values must be positive and finite. Found {} Pa*s at index {}",
                             table.getName(), values[i], i ),
                   InputError, getDataContext() );
  }
  m_viscosityTable = &table;
}

std::unique_ptr< ConstitutiveBase >
ThermalCompressibleSinglePhaseFluid::deliverClone( string const & name, Group * const parent ) const
{
  std::unique_ptr< ConstitutiveBase > clone = CompressibleSinglePhaseFluid::deliverClone( name, parent );
  dynamicCast< ThermalCompressibleSinglePhaseFluid & >( *clone ).m_viscosityTable = m_viscosityTable;
  return clone;
}

ThermalCompressibleSinglePhaseFluid::KernelWrapper
ThermalCompressibleSinglePhaseFluid::createKernelWrapper()
{
  KernelWrapper::ViscosityTable viscosityTable;
  if( m_viscosityTable != nullptr )
  {
    auto const coords = m_viscosityTable->getCoordinates();
    auto const bounds = [&]( localIndex const dim ) -> KernelWrapper::TableAxis
    {
      auto const axis = coords[dim];
      localIndex const last = axis.size() - 1;
      return { axis[0], axis[last], axis[1], axis[last-1] };
    };
    viscosityTable = { m_viscosityTable->createKernelWrapper(), bounds( 0 ), bounds( 1 ), true };
  }

  return KernelWrapper( KernelWrapper::DensRelationType( m_referencePressure, m_referenceTemperature, m_referenceDensity, m_compressibility, -m_thermalExpansionCoeff ),
                        KernelWrapper::ViscRelationType( m_referencePressure, m_referenceTemperature, m_referenceViscosity, m_viscosibility, -m_temperatureViscosityCoefficient ),
                        KernelWrapper::IntEnergyRelationType( m_referenceTemperature, m_referenceInternalEnergy, m_specificHeatCapacity/m_referenceInternalEnergy ),
                        m_density.value,
                        m_density.derivs,
                        m_viscosity.value,
                        m_viscosity.derivs,
                        m_internalEnergy.value,
                        m_internalEnergy.derivs,
                        m_enthalpy.value,
                        m_enthalpy.derivs,
                        m_referenceInternalEnergy,
                        m_referenceTemperature,
                        viscosityTable );
}

REGISTER_CATALOG_ENTRY( ConstitutiveBase, ThermalCompressibleSinglePhaseFluid, string const &, Group * const )

} /* namespace constitutive */

} /* namespace geos */
