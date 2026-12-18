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

#include "common/initializeEnvironment.hpp"
#include "constitutive/fluid/singlefluid/ThermalCompressibleSinglePhaseFluid.hpp"
#include "functions/FunctionManager.hpp"
#include "functions/TableFunction.hpp"

#include <gtest/gtest.h>

namespace geos
{
namespace testing
{
namespace
{

using Fluid = constitutive::ThermalCompressibleSinglePhaseFluid;
using Keys = Fluid::viewKeyStruct;
using Deriv = Fluid::KernelWrapper::DerivOffset;

class ThermalCompressibleSinglePhaseFluidTest : public ::testing::Test
{
protected:
  Fluid & createFluid()
  {
    auto & fluid = m_parent.registerGroup< Fluid >( "fluid" );
    fluid.getReference< real64 >( Keys::defaultDensityString() ) = 1000.0;
    fluid.getReference< real64 >( Keys::defaultViscosityString() ) = 2.0e-3;
    fluid.getReference< real64 >( Keys::referenceViscosityString() ) = 2.0e-3;
    fluid.getReference< real64 >( Keys::referencePressureString() ) = 1.0e6;
    fluid.getReference< real64 >( Keys::referenceTemperatureString() ) = 300.0;
    fluid.getReference< real64 >( Keys::viscosibilityString() ) = 2.0e-8;
    fluid.getReference< real64 >( Keys::temperatureViscosityCoefficient() ) = 5.0e-3;
    return fluid;
  }

  Fluid & createTabularFluid( real64 const firstViscosity = 1.0e-3 )
  {
    auto & functions = m_parent.registerGroup< FunctionManager >( "Functions" );
    auto & table = dynamicCast< TableFunction & >( *functions.createChild( "TableFunction", "waterViscosity" ) );
    array1d< real64_array > coordinates( 2 );
    coordinates[0].emplace_back( 1.0e6 );
    coordinates[0].emplace_back( 9.0e6 );
    coordinates[1].emplace_back( 300.0 );
    coordinates[1].emplace_back( 380.0 );
    table.setTableCoordinates( coordinates, { units::Pressure, units::Temperature } );
    table.setInterpolationMethod( TableFunction::InterpolationType::Linear );

    // Pressure varies fastest. The pressure slope changes with temperature.
    real64_array values( 4 );
    values[0] = firstViscosity;
    values[1] = 1.8e-3;
    values[2] = 6.0e-4;
    values[3] = 1.0e-3;
    table.setTableValues( std::move( values ), units::Viscosity );

    auto & fluid = createFluid();
    fluid.getReference< string >( Keys::viscosityTableNameString() ) = table.getName();
    fluid.getReference< real64 >( Keys::referenceTemperatureString() ) = 340.0;
    return fluid;
  }

  void initializeFluid( Fluid & fluid )
  {
    fluid.postInputInitializationRecursive();
    m_parent.resize( 1 );
    fluid.allocateConstitutiveData( m_parent, 1 );
  }

  static void checkViscosity( Fluid & fluid,
                              real64 const pressure,
                              real64 const temperature,
                              real64 const viscosity,
                              real64 const dViscosity_dPressure,
                              real64 const dViscosity_dTemperature )
  {
    fluid.createKernelWrapper().update( 0, 0, pressure, temperature );
    EXPECT_NEAR( fluid.viscosity()( 0, 0 ), viscosity, 1.0e-15 );
    EXPECT_NEAR( fluid.dViscosity()( 0, 0, Deriv::dP ), dViscosity_dPressure, 1.0e-22 );
    EXPECT_NEAR( fluid.dViscosity()( 0, 0, Deriv::dT ), dViscosity_dTemperature, 1.0e-17 );
  }

  conduit::Node m_node;
  dataRepository::Group m_parent{ "parent", m_node };
};

TEST_F( ThermalCompressibleSinglePhaseFluidTest, bilinearViscosity )
{
  auto & fluid = createTabularFluid();
  initializeFluid( fluid );

  checkViscosity( fluid, 3.0e6, 350.0, 8.875e-4, 6.875e-11, -6.25e-6 );
  checkViscosity( fluid, 7.0e6, 320.0, 1.425e-3, 8.75e-11, -8.75e-6 );
  checkViscosity( fluid, 9.0e6, 300.0, 1.8e-3, 1.0e-10, -1.0e-5 );

  fluid.createKernelWrapper().update( 0, 0, 3.0e6 );
  EXPECT_NEAR( fluid.viscosity()( 0, 0 ), 9.5e-4, 1.0e-15 );
  EXPECT_NEAR( fluid.dViscosity()( 0, 0, Deriv::dP ), 7.5e-11, 1.0e-22 );
}

TEST_F( ThermalCompressibleSinglePhaseFluidTest, legacyViscosity )
{
  auto & fluid = createFluid();
  initializeFluid( fluid );

  checkViscosity( fluid, 3.0e6, 350.0, 1.56e-3, 3.0e-11, -1.04e-5 );
}

TEST_F( ThermalCompressibleSinglePhaseFluidTest, rejectsNonpositiveLegacyViscosity )
{
  auto & fluid = createFluid();
  initializeFluid( fluid );

  auto const kernel = fluid.createKernelWrapper();
  EXPECT_THROW( kernel.update( 0, 0, 3.0e6, 510.0 ), SimulationError );
}

TEST_F( ThermalCompressibleSinglePhaseFluidTest, rejectsQueriesOutsideTableBounds )
{
  auto & fluid = createTabularFluid();
  initializeFluid( fluid );

  auto const kernel = fluid.createKernelWrapper();
  EXPECT_THROW( kernel.update( 0, 0, 9.1e6 ), SimulationError );
  EXPECT_THROW( kernel.update( 0, 0, 3.0e6, 381.0 ), SimulationError );
}

TEST_F( ThermalCompressibleSinglePhaseFluidTest, rejectsNonpositiveTableValue )
{
  auto & fluid = createTabularFluid( 0.0 );
  EXPECT_THROW( initializeFluid( fluid ), InputError );
}

} // namespace
} // namespace testing
} // namespace geos

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );
  geos::setupEnvironment( argc, argv );
  int const result = RUN_ALL_TESTS();
  geos::cleanupEnvironment();
  return result;
}
