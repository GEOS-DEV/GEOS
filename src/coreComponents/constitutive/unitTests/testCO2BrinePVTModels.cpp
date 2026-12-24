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

// Source includes
#include "codingUtilities/UnitTestUtilities.hpp"
#include "common/initializeEnvironment.hpp"
#include "constitutive/fluid/multifluid/MultiFluidSelector.hpp"
#include "functions/FunctionManager.hpp"

// TPL includes
#include <conduit.hpp>
#include <gtest/gtest.h>

using namespace geos;
using namespace geos::testing;
using namespace geos::constitutive;
using namespace geos::dataRepository;
using namespace geos::stringutilities;
using namespace geos::constitutive::PVTProps;
using namespace geos::constitutive::multifluid;

template< typename MODEL >
struct Parameters
{
  static void populate( BrineFluidParameters & parameters )
  {
    parameters.m_pressureCoordinates.emplace_back( 1.0e6 );
    parameters.m_pressureCoordinates.emplace_back( 1.5e7 );
    parameters.m_pressureInterval = 5.0e4;
    parameters.m_temperatureCoordinates.emplace_back( 367.15 );
    parameters.m_temperatureCoordinates.emplace_back( 369.15 );
    parameters.m_temperatureInterval = 1.0;
    parameters.m_salinity = 0.2;
    parameters.m_ezrokhiDensityCoefficients.emplace_back( 2.01e-6 );
    parameters.m_ezrokhiDensityCoefficients.emplace_back( -6.34e-7 );
    parameters.m_ezrokhiDensityCoefficients.emplace_back( 1e-4 );
    parameters.m_ezrokhiViscosityCoefficients.emplace_back( 2.42e-7 );
    parameters.m_ezrokhiViscosityCoefficients.emplace_back( 0.0 );
    parameters.m_ezrokhiViscosityCoefficients.emplace_back( 1e-4 );
  }
};

template<>
struct Parameters< PhillipsBrineViscosity >
{
  static void populate( BrineFluidParameters & parameters )
  {
    Parameters< NoOpPVTFunction >::populate( parameters );
    parameters.m_salinity = 0.1;
  }
};

template<>
struct Parameters< SpanWagnerCO2Density >
{
  static void populate( BrineFluidParameters & parameters )
  {
    Parameters< NoOpPVTFunction >::populate( parameters );
    parameters.m_pressureCoordinates[0] = 1.0e5;
    parameters.m_pressureCoordinates[1] = 7.5e7;
    parameters.m_temperatureCoordinates[0] = 285.15;
    parameters.m_temperatureCoordinates[1] = 369.15;
    parameters.m_temperatureInterval = 4.0;
  }
};

template<>
struct Parameters< CO2Solubility >
{
  static void populate( BrineFluidParameters & parameters )
  {
    Parameters< SpanWagnerCO2Density >::populate( parameters );
    parameters.m_salinity = 0.15;
  }
};

template< typename PVT_WRAPPER >
void testValuesAgainstPreviousImplementation( PVT_WRAPPER const & pvtFunctionWrapper,
                                              real64 const pressure,
                                              real64 const temperature,
                                              arraySlice1d< real64 const > const & phaseComposition,
                                              real64 const & oldImplValue,
                                              bool const useMass,
                                              real64 const relTol )
{
  integer constexpr numPhase = 2;
  integer constexpr numComp  = 2;
  integer constexpr numDof   = numComp + 2;

  real64 value = 0.0;
  stackArray1d< real64, numDof > dValue( numDof );
  stackArray2d< real64, numDof *numPhase > dPhaseComposition( numPhase, numDof );

  pvtFunctionWrapper.compute( pressure,
                              temperature,
                              phaseComposition,
                              dPhaseComposition.toSliceConst(),
                              value,
                              dValue.toSlice(),
                              useMass );

  checkRelativeError( value, oldImplValue, relTol );
}

template< typename FLASH_WRAPPER >
void testValuesAgainstPreviousImplementation( FLASH_WRAPPER const & flashModelWrapper,
                                              real64 const & pressure,
                                              real64 const & temperature,
                                              arraySlice1d< real64 const > const & compFraction,
                                              real64 const & savedGasPhaseFrac,
                                              real64 const & savedWaterPhaseGasComp,
                                              real64 const relTol )
{
  integer constexpr numPhase = 2;
  integer constexpr numComp  = 2;
  integer constexpr numDof   = numComp + 2;

  StackArray< real64, 3, numPhase, LAYOUT_PHASE > phaseFrac( 1, 1, numPhase );
  StackArray< real64, 4, numDof *numPhase, LAYOUT_PHASE_DC > dPhaseFrac( 1, 1, numPhase, numDof );
  MultiFluidVarSlice< real64, 1, USD_PHASE - 2, USD_PHASE_DC - 2 >
  phaseFracAndDeriv { phaseFrac[0][0], dPhaseFrac[0][0] };

  StackArray< real64, 4, numComp *numPhase, LAYOUT_PHASE_COMP > phaseCompFrac( 1, 1, numPhase, numComp );
  StackArray< real64, 5, numDof *numComp *numPhase, LAYOUT_PHASE_COMP_DC > dPhaseCompFrac( 1, 1, numPhase, numComp, numDof );
  MultiFluidVarSlice< real64, 2, USD_PHASE_COMP - 2, USD_PHASE_COMP_DC - 2 >
  phaseCompFracAndDeriv { phaseCompFrac[0][0], dPhaseCompFrac[0][0] };

  flashModelWrapper.compute( pressure,
                             temperature,
                             compFraction,
                             phaseFracAndDeriv,
                             phaseCompFracAndDeriv );

  for( integer i = 0; i < numPhase; ++i )
  {
    real64 const savedPhaseFrac = (i == 0) ? savedGasPhaseFrac : 1.0 - savedGasPhaseFrac;
    checkRelativeError( phaseFracAndDeriv.value[i], savedPhaseFrac, relTol );

    for( integer j = 0; j < numComp; ++j )
    {
      real64 savedCompFrac = 0.0;
      if( i == 0 )
      {
        savedCompFrac = ( j == 0 ) ? 1 : 0;
      }
      else
      {
        savedCompFrac = ( j == 0 ) ? savedWaterPhaseGasComp : 1 - savedWaterPhaseGasComp;
      }
      checkRelativeError( phaseCompFracAndDeriv.value[i][j], savedCompFrac, relTol );
    }
  }
}

template< typename PVT_WRAPPER >
void testNumericalDerivatives( PVT_WRAPPER const & pvtFunctionWrapper,
                               real64 const pressure,
                               real64 const temperature,
                               arraySlice1d< real64 const > const & phaseComposition,
                               bool const useMass,
                               real64 const perturbParameter,
                               real64 const relTol )
{
  using Deriv = multifluid::DerivativeOffset;

  integer constexpr numComp  = 2;
  integer constexpr numDof   = numComp + 2;

  // 1) First compute the unperturbed pressure
  real64 value = 0.0;
  stackArray1d< real64, numDof > dValue( numDof );
  stackArray2d< real64, numDof *numComp > dPhaseComposition( numComp, numDof );

  dPhaseComposition[0][Deriv::dC]   = 1.0;
  dPhaseComposition[1][Deriv::dC+1] = 1.0;
  pvtFunctionWrapper.compute( pressure,
                              temperature,
                              phaseComposition,
                              dPhaseComposition.toSliceConst(),
                              value,
                              dValue.toSlice(),
                              useMass );
  real64 perturbedValue = 0.0;
  stackArray1d< real64, numDof > dPerturbedValue( numDof );

  // 2) Check derivative with respect to pressure
  real64 const dP = perturbParameter * (pressure + perturbParameter);
  pvtFunctionWrapper.compute( pressure + dP,
                              temperature,
                              phaseComposition,
                              dPhaseComposition.toSliceConst(),
                              perturbedValue,
                              dPerturbedValue.toSlice(),
                              useMass );
  checkRelativeError( (perturbedValue-value)/dP, dValue[Deriv::dP], relTol );

  // 3) Check derivative with respect to temperature
  real64 const dT = perturbParameter * (temperature + perturbParameter);
  pvtFunctionWrapper.compute( pressure,
                              temperature + dT,
                              phaseComposition,
                              dPhaseComposition.toSliceConst(),
                              perturbedValue,
                              dPerturbedValue.toSlice(),
                              useMass );
  checkRelativeError( (perturbedValue-value)/dT, dValue[Deriv::dT], relTol );

  // 4) Check derivatives with respect to phaseComposition
  for( integer i = 0; i < numComp; ++i )
  {
    real64 const dC = perturbParameter * (phaseComposition[i] + perturbParameter);
    stackArray1d< real64, numComp > perturbedPhaseComposition( numComp );
    for( integer j = 0; j < numComp; ++j )
    {
      perturbedPhaseComposition[j] = phaseComposition[j] + ( (i == j) ? dC : 0.0 );
    }
    pvtFunctionWrapper.compute( pressure,
                                temperature,
                                perturbedPhaseComposition.toSliceConst(),
                                dPhaseComposition.toSliceConst(),
                                perturbedValue,
                                dPerturbedValue.toSlice(),
                                useMass );
    checkRelativeError( (perturbedValue-value)/dC, dValue[Deriv::dC+i], relTol );
  }
}

template< typename FLASH_WRAPPER >
void testNumericalDerivatives( FLASH_WRAPPER const & flashModelWrapper,
                               real64 const pressure,
                               real64 const temperature,
                               arraySlice1d< real64 const > const & compFraction,
                               real64 const perturbParameter,
                               real64 const relTol,
                               real64 const absTol = std::numeric_limits< real64 >::epsilon() )
{
  using Deriv = DerivativeOffset;

  integer constexpr numPhase = 2;
  integer constexpr numComp  = 2;
  integer constexpr numDof   = numComp + 2;

  // 1) First compute the unperturbed pressure

  StackArray< real64, 3, numPhase, LAYOUT_PHASE > phaseFrac( 1, 1, numPhase );
  StackArray< real64, 4, numDof *numPhase, LAYOUT_PHASE_DC > dPhaseFrac( 1, 1, numPhase, numDof );
  MultiFluidVarSlice< real64, 1, USD_PHASE - 2, USD_PHASE_DC - 2 >
  phaseFracAndDeriv { phaseFrac[0][0], dPhaseFrac[0][0] };

  StackArray< real64, 4, numComp *numPhase, LAYOUT_PHASE_COMP > phaseCompFrac( 1, 1, numPhase, numComp );
  StackArray< real64, 5, numDof *numComp *numPhase, LAYOUT_PHASE_COMP_DC > dPhaseCompFrac( 1, 1, numPhase, numComp, numDof );
  MultiFluidVarSlice< real64, 2, USD_PHASE_COMP - 2, USD_PHASE_COMP_DC - 2 >
  phaseCompFracAndDeriv { phaseCompFrac[0][0], dPhaseCompFrac[0][0] };

  flashModelWrapper.compute( pressure,
                             temperature,
                             compFraction,
                             phaseFracAndDeriv,
                             phaseCompFracAndDeriv );

  StackArray< real64, 3, numPhase, LAYOUT_PHASE > perturbedPhaseFrac( 1, 1, numPhase );
  StackArray< real64, 4, numDof *numPhase, LAYOUT_PHASE_DC > dPerturbedPhaseFrac( 1, 1, numPhase, numDof );
  MultiFluidVarSlice< real64, 1, USD_PHASE - 2, USD_PHASE_DC - 2 >
  perturbedPhaseFracAndDeriv { perturbedPhaseFrac[0][0], dPerturbedPhaseFrac[0][0] };

  StackArray< real64, 4, numComp *numPhase, LAYOUT_PHASE_COMP > perturbedPhaseCompFrac( 1, 1, numPhase, numComp );
  StackArray< real64, 5, numDof *numComp *numPhase, LAYOUT_PHASE_COMP_DC > dPerturbedPhaseCompFrac( 1, 1, numPhase, numComp, numDof );
  MultiFluidVarSlice< real64, 2, USD_PHASE_COMP - 2, USD_PHASE_COMP_DC - 2 >
  perturbedPhaseCompFracAndDeriv { perturbedPhaseCompFrac[0][0], dPerturbedPhaseCompFrac[0][0] };

  // 2) Check derivative with respect to pressure
  real64 const dP = perturbParameter * (pressure + perturbParameter);
  flashModelWrapper.compute( pressure + dP,
                             temperature,
                             compFraction,
                             perturbedPhaseFracAndDeriv,
                             perturbedPhaseCompFracAndDeriv );

  for( integer i = 0; i < numPhase; ++i )
  {
    checkRelativeError( (perturbedPhaseFracAndDeriv.value[i]-phaseFracAndDeriv.value[i])/dP,
                        phaseFracAndDeriv.derivs[i][Deriv::dP],
                        relTol );
    for( integer j = 0; j < numComp; ++j )
    {
      checkRelativeError( (perturbedPhaseCompFracAndDeriv.value[i][j]-phaseCompFracAndDeriv.value[i][j])/dP,
                          phaseCompFracAndDeriv.derivs[i][j][Deriv::dP],
                          relTol );
    }
  }

  // 3) Check derivative with respect to temperature
  real64 const dT = perturbParameter * (temperature + perturbParameter);
  flashModelWrapper.compute( pressure,
                             temperature + dT,
                             compFraction,
                             perturbedPhaseFracAndDeriv,
                             perturbedPhaseCompFracAndDeriv );
  for( integer i = 0; i < numPhase; ++i )
  {
    checkRelativeError( (perturbedPhaseFracAndDeriv.value[i]-phaseFracAndDeriv.value[i])/dT,
                        phaseFracAndDeriv.derivs[i][Deriv::dT],
                        relTol );
    for( integer j = 0; j < numComp; ++j )
    {
      checkRelativeError( (perturbedPhaseCompFracAndDeriv.value[i][j]-phaseCompFracAndDeriv.value[i][j])/dT,
                          phaseCompFracAndDeriv.derivs[i][j][Deriv::dT],
                          relTol );
    }
  }

  // 4) Check derivatives with respect to phaseComposition
  for( integer i = 0; i < numComp; ++i )
  {
    real64 const dC = perturbParameter * (compFraction[i] + perturbParameter);
    stackArray1d< real64, numComp > perturbedCompFraction( numComp );
    for( integer j = 0; j < numComp; ++j )
    {
      perturbedCompFraction[j] = compFraction[j] + ( (i == j) ? dC : 0.0 );
    }
    flashModelWrapper.compute( pressure,
                               temperature,
                               perturbedCompFraction.toSliceConst(),
                               perturbedPhaseFracAndDeriv,
                               perturbedPhaseCompFracAndDeriv );
    for( integer j = 0; j < numPhase; ++j )
    {
      checkRelativeError( (perturbedPhaseFracAndDeriv.value[j]-phaseFracAndDeriv.value[j])/dC,
                          phaseFracAndDeriv.derivs[j][Deriv::dC+i],
                          relTol, absTol );
      for( integer k = 0; k < numComp; ++k )
      {
        checkRelativeError( (perturbedPhaseCompFracAndDeriv.value[j][k]-phaseCompFracAndDeriv.value[j][k])/dC,
                            phaseCompFracAndDeriv.derivs[j][k][Deriv::dC+i],
                            relTol, absTol );
      }
    }
  }
}

template< typename MODEL >
std::unique_ptr< MODEL > makePVTFunction()
{
  // define component names and molar weight
  string_array componentNames;
  componentNames.resize( 2 );
  componentNames[0] = "co2";
  componentNames[1] = "water";

  array1d< real64 > componentMolarWeight;
  componentMolarWeight.resize( 2 );
  componentMolarWeight[0] = 44e-3;
  componentMolarWeight[1] = 18e-3;

  TableFunction::OutputOptions const outputOpts = {
    true,   // writeCSV
    true,   // writeInLog
  };

  // Create parameters
  BrineFluidParameters parameters;
  Parameters< MODEL >::populate( parameters );

  return std::make_unique< MODEL >( MODEL::catalogName(),
                                    parameters,
                                    componentNames,
                                    componentMolarWeight,
                                    outputOpts );
}

template<>
std::unique_ptr< CO2Solubility > makePVTFunction< CO2Solubility >()
{
  // define phase names
  string_array phaseNames;
  phaseNames.resize( 2 );
  phaseNames[0] = "gas";
  phaseNames[1] = "liquid";

  // define component names and molar weight
  string_array componentNames;
  componentNames.resize( 2 );
  componentNames[0] = "co2";
  componentNames[1] = "water";

  array1d< real64 > componentMolarWeight;
  componentMolarWeight.resize( 2 );
  componentMolarWeight[0] = 44e-3;
  componentMolarWeight[1] = 18e-3;

  TableFunction::OutputOptions const outputOpts = {
    true,   // writeCSV
    true,   // writeInLog
  };

  // Create parameters
  BrineFluidParameters parameters;
  Parameters< CO2Solubility >::populate( parameters );

  return std::make_unique< CO2Solubility >( CO2Solubility::catalogName(),
                                            parameters,
                                            phaseNames,
                                            componentNames,
                                            componentMolarWeight,
                                            outputOpts );
}

template< typename MODEL >
class CO2BrineModelTestFixture : public ::testing::Test
{
public:
  CO2BrineModelTestFixture()
  {
    pvtFunction = makePVTFunction< MODEL >();
  }

  ~CO2BrineModelTestFixture() override = default;

protected:
  std::unique_ptr< MODEL > pvtFunction{};
};

using PhillipsBrineViscosityTest = CO2BrineModelTestFixture< PhillipsBrineViscosity >;
using EzrokhiBrineViscosityTest = CO2BrineModelTestFixture< EzrokhiBrineViscosity >;
using FenghourCO2ViscosityTest = CO2BrineModelTestFixture< FenghourCO2Viscosity >;
using PhillipsBrineDensityTest = CO2BrineModelTestFixture< PhillipsBrineDensity >;
using EzrokhiBrineDensityTest = CO2BrineModelTestFixture< EzrokhiBrineDensity >;
using SpanWagnerCO2DensityTest = CO2BrineModelTestFixture< SpanWagnerCO2Density >;
using CO2SolubilityTest = CO2BrineModelTestFixture< CO2Solubility >;
using BrineEnthalpyTest = CO2BrineModelTestFixture< BrineEnthalpy >;
using CO2EnthalpyTest = CO2BrineModelTestFixture< CO2Enthalpy >;

TEST_F( PhillipsBrineViscosityTest, brineViscosityValuesAndDeriv )
{
  real64 const P[3] = { 5e6, 7.5e6, 1.2e7 };
  real64 const TC[3] = { 94.5, 95, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;


  real64 const savedValues[] = { 0.000303214, 0.000301571, 0.000299598, 0.000303214, 0.000301571,
                                 0.000299598, 0.000303214, 0.000301571, 0.000299598, 0.000303214,
                                 0.000301571, 0.000299598, 0.000303214, 0.000301571, 0.000299598,
                                 0.000303214, 0.000301571, 0.000299598, 0.000303214, 0.000301571,
                                 0.000299598, 0.000303214, 0.000301571, 0.000299598, 0.000303214,
                                 0.000301571, 0.000299598 };

  PhillipsBrineViscosity::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter], true, relTol );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTol );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( EzrokhiBrineViscosityTest, brineViscosityValuesAndDeriv )
{
  real64 const P[3] = { 5e6, 7.5e6, 1.2e7 };
  real64 const TC[3] = { 94.5, 95, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  EzrokhiBrineViscosity::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTol );
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( FenghourCO2ViscosityTest, fenghourCO2ViscosityValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  real64 const savedValues[] = { 1.904605302e-05, 1.907031467e-05, 1.909055363e-05, 2.008611673e-05, 2.010303796e-05, 2.011728461e-05,
                                 2.508888392e-05, 2.504245053e-05, 2.500575965e-05, 1.904605302e-05, 1.907031467e-05, 1.909055363e-05,
                                 2.008611673e-05, 2.010303796e-05, 2.011728461e-05, 2.508888392e-05, 2.504245053e-05, 2.500575965e-05,
                                 1.904605302e-05, 1.907031467e-05, 1.909055363e-05, 2.008611673e-05, 2.010303796e-05, 2.011728461e-05,
                                 2.508888392e-05, 2.504245053e-05, 2.500575965e-05 };

  FenghourCO2Viscosity::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter], true, relTol );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTol );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( PhillipsBrineDensityTest, brineCO2DensityMassValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  real64 const savedValues[] = { 1186.281618, 1185.321099, 1184.511961, 1186.997612, 1186.037426, 1185.228539, 1188.470081, 1187.510437,
                                 1186.70195, 1477.603717, 1476.040357, 1474.719028, 1476.803422, 1475.235146, 1473.909633, 1475.091089,
                                 1473.51237, 1472.177974, 2162.60433, 2159.623476, 2157.097807, 2158.238706, 2155.240595, 2152.700314,
                                 2149.037782, 2146.003403, 2143.432409 };

  PhillipsBrineDensity::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter], true, relTol );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTol );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( PhillipsBrineDensityTest, brineCO2DensityMolarValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  PhillipsBrineDensity::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, false, eps, relTol );
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( EzrokhiBrineDensityTest, brineCO2DensityMassValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  EzrokhiBrineDensity::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTol );
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( EzrokhiBrineDensityTest, brineCO2DensityMolarValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  EzrokhiBrineDensity::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, false, eps, relTol );
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( SpanWagnerCO2DensityTest, spanWagnerCO2DensityMassValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTolPrevImpl = 1e-3; // the saved values have been generated with a different pressure spacing, so we loosen the tol a
                                      // little bit
  real64 const relTolDeriv = 5e-5;

  real64 const savedValues[] = { 82.78363562, 82.56888654, 82.39168811, 135.3774839, 134.9199659, 134.5440568, 281.9140962, 280.2559694,
                                 278.9092508, 82.78363562, 82.56888654, 82.39168811, 135.3774839, 134.9199659, 134.5440568, 281.9140962,
                                 280.2559694, 278.9092508, 82.78363562, 82.56888654, 82.39168811, 135.3774839, 134.9199659, 134.5440568,
                                 281.9140962, 280.2559694, 278.9092508 };

  SpanWagnerCO2Density::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter], true, relTolPrevImpl );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTolDeriv );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( SpanWagnerCO2DensityTest, spanWagnerCO2DensityMolarValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTolPrevImpl = 1e-3;
  real64 const relTolDeriv = 5e-5;

  real64 const savedValues[] = { 1881.446264, 1876.565603, 1872.538366, 3076.760999, 3066.362862, 3057.819473, 6407.138549, 6369.45385,
                                 6338.846609, 1881.446264, 1876.565603, 1872.538366, 3076.760999, 3066.362862, 3057.819473, 6407.138549,
                                 6369.45385, 6338.846609, 1881.446264, 1876.565603, 1872.538366, 3076.760999, 3066.362862, 3057.819473,
                                 6407.138549, 6369.45385, 6338.846609 };

  SpanWagnerCO2Density::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    // The saved values used pure-CO2 MW even for a mixture. Convert the retained
    // mass-specific reference to the actual phase molar basis analytically.
    real64 const phaseMW = comp[0] * 44e-3 + comp[1] * 18e-3;
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter] * (44e-3 / phaseMW), false, relTolPrevImpl );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, false, eps, relTolDeriv );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( CO2SolubilityTest, co2SolubilityValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 constexpr relTolPrevImpl = 5e-4;
  real64 constexpr relTolDeriv = 5e-5;
  real64 constexpr absTolDeriv = 1.0e-7;

  real64 const savedGasPhaseFrac[] = { 0.298158785, 0.298183347, 0.2982033821, 0.295950309, 0.2959791448, 0.2960026365, 0.2926988393,
                                       0.292724834, 0.2927459702, 0.499837295, 0.499854799, 0.4998690769, 0.4982634386, 0.4982839883,
                                       0.4983007295, 0.4959462993, 0.4959648242, 0.4959798868, 0.7015158051, 0.701526251, 0.7015347717,
                                       0.7005765682, 0.7005888317, 0.7005988224, 0.6991937592, 0.6992048145, 0.6992138034 };
  real64 const savedWaterPhaseGasComp[] = { 0.008322701666, 0.008287995083, 0.008259683449, 0.01143341315, 0.0113929227, 0.01135993384,
                                            0.01597786252, 0.01594169644, 0.015912288, 0.008322701666, 0.008287995083, 0.008259683449,
                                            0.01143341315, 0.0113929227, 0.01135993384, 0.01597786252, 0.01594169644, 0.015912288,
                                            0.008322701666, 0.008287995083, 0.008259683449, 0.01143341315, 0.0113929227, 0.01135993384,
                                            0.01597786252, 0.01594169644, 0.015912288 };

  CO2Solubility::KernelWrapper flashModelWrapper = pvtFunction->createKernelWrapper();

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( flashModelWrapper,
                                                 P[iPres], TC[iTemp], comp,
                                                 savedGasPhaseFrac[counter], savedWaterPhaseGasComp[counter], relTolPrevImpl );
        testNumericalDerivatives( flashModelWrapper, P[iPres], TC[iTemp], comp, eps, relTolDeriv, absTolDeriv );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( BrineEnthalpyTest, BrineEnthalpyMassValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;


  BrineEnthalpy::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();
  real64 const savedValues[] =
  {
    433113.53565788525, 435103.27575192007, 436760.34113363025,
    427298.93567474955, 429323.06852955243, 431008.30773618678,
    413078.05207381496, 415221.258401945, 417003.17458559189,
    462186.39246929891, 463800.91559508618, 465145.3577847628,
    452546.39776041603, 454217.9404632661, 455609.09188900131,
    428969.66968518239, 430838.62367275916, 432390.05534985708,
    491259.24928071257, 492498.55543825228, 493530.37443589536,
    477793.85984608252, 479112.81239697977, 480209.87604181573,
    444861.28729654977, 446455.98894357332, 447776.93611412233
  };

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter], true, relTol );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTol );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( BrineEnthalpyTest, BrineEnthalpyMolarValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  BrineEnthalpy::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();
  real64 const savedValues[] =
  {
    12019.048701308058, 12060.270240792677, 12094.595873930279,
    11763.206302050086, 11805.941123008499, 11841.506404442765,
    11137.487423608965, 11185.461477393776, 11225.280545816589,
    15320.652926193847, 15358.677282481583, 15390.335208864433,
    14896.493159003003, 14937.026376681499, 14970.739509450927,
    13859.11712369272, 13908.336437899196, 13949.101901728583,
    18622.257151079637, 18657.08432417049, 18686.07454379859,
    18029.780015955916, 18068.111630354499, 18099.97261445909,
    16580.746823776477, 16631.211398404615, 16672.923257640578
  };

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter], false, relTol );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, false, eps, relTol );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( CO2EnthalpyTest, CO2EnthalpyMassValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = sqrt( std::numeric_limits< real64 >::epsilon());
  real64 const relTol = 5e-5;

  CO2Enthalpy::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();
  real64 const savedValues[] =
  {
    534287.07736160478, 534971.06240613805, 535540.19907957152,
    515160.10373286891, 515957.22285887605, 516619.03658798116,
    468380.88136137358, 469569.68954437814, 470549.5196452348,
    534287.07736160478, 534971.06240613805, 535540.19907957152,
    515160.10373286891, 515957.22285887605, 516619.03658798116,
    468380.88136137358, 469569.68954437814, 470549.5196452348,
    534287.07736160478, 534971.06240613805, 535540.19907957152,
    515160.10373286891, 515957.22285887605, 516619.03658798116,
    468380.88136137358, 469569.68954437814, 470549.5196452348
  };

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter], true, relTol );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, true, eps, relTol );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

TEST_F( CO2EnthalpyTest, CO2EnthalpyMolarValuesAndDeriv )
{
  // when checking numerical derivatives, do not fall on the coordinate points of the tables!!
  // (see the txt file defined at the top of the file for the definition of the coordinates)
  real64 const P[3] = { 5.012e6, 7.546e6, 1.289e7 };
  real64 const TC[3] = { 94.5, 95.1, 95.6 };
  array1d< real64 > comp( 2 );
  comp[0] = 0.304; comp[1] = 0.696;
  real64 const deltaComp = 0.2;

  real64 const eps = 1.0e-6;
  real64 const relTol = 5e-5;

  CO2Enthalpy::KernelWrapper pvtFunctionWrapper = pvtFunction->createKernelWrapper();
  real64 const savedValues[] =
  {
    23508.631403910607, 23538.726745870074, 23563.768759501145,
    22667.044564246229, 22702.117805790542, 22731.237609871168,
    20608.758779900436, 20661.066339952638, 20704.178864390331,
    23508.631403910607, 23538.726745870074, 23563.768759501145,
    22667.044564246229, 22702.117805790542, 22731.237609871168,
    20608.758779900436, 20661.066339952638, 20704.178864390331,
    23508.631403910607, 23538.726745870074, 23563.768759501145,
    22667.044564246229, 22702.117805790542, 22731.237609871168,
    20608.758779900436, 20661.066339952638, 20704.178864390331
  };

  integer counter = 0;
  for( integer iComp = 0; iComp < 3; ++iComp )
  {
    // The saved values used pure-CO2 MW even for a mixture. Convert the retained
    // mass-specific reference to the actual phase molar basis analytically.
    real64 const phaseMW = comp[0] * 44e-3 + comp[1] * 18e-3;
    for( integer iPres = 0; iPres < 3; ++iPres )
    {
      for( integer iTemp = 0; iTemp < 3; ++iTemp )
      {
        testValuesAgainstPreviousImplementation( pvtFunctionWrapper,
                                                 P[iPres], TC[iTemp], comp, savedValues[counter] * (phaseMW / 44e-3), false, relTol );
        testNumericalDerivatives( pvtFunctionWrapper, P[iPres], TC[iTemp], comp, false, eps, relTol );
        counter++;
      }
    }
    comp[0] += deltaComp;
    comp[1] = 1 - comp[0];
  }
}

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );

  geos::setupEnvironment( argc, argv );

  conduit::Node node;
  dataRepository::Group parent( "parent", node );
  auto functionManager = std::make_unique< FunctionManager >( FunctionManager::catalogName(), &parent );

  int const result = RUN_ALL_TESTS();

  geos::cleanupEnvironment();

  return result;
}
