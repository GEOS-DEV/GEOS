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
#include "common/TimingMacros.hpp"
#include "constitutive/fluid/multifluid/MultiFluidUtils.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/StabilityTest.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/TangentPlaneStability.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/EquationOfState.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/CriticalVolume.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/FlashParameters.hpp"
#include "constitutive/fluid/multifluid/compositional/models/NegativeTwoPhaseFlashModel.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/PhaseType.hpp"
#include "TestFluid.hpp"
#include "TestFluidUtilities.hpp"

#include <chrono>

using namespace geos::constitutive;
using namespace geos::constitutive::compositional;

namespace geos
{
namespace testing
{

static constexpr integer numComps = 2;
static constexpr integer numPhases = 2;
static constexpr integer numDofs = numComps + 2;

// The reference values of this file (phase boundaries, vapour fractions, outcomes) come from an independent
// Peng-Robinson calculation in which the phase state is obtained by minimisation of the Gibbs energy.

//-------------------------------------------------------------------------------
// Fluids
//-------------------------------------------------------------------------------

// Methane (first component) and propane, as in testStabilityTest2Comp
static std::unique_ptr< TestFluid< numComps > > createMethanePropane()
{
  std::unique_ptr< TestFluid< numComps > > fluid = TestFluid< numComps >::create( {Fluid::CH4, Fluid::C3H8} );
  fluid->setBinaryCoefficients( Feed< 1 >{ 0.1 } );
  return fluid;
}

// Carbon dioxide (first component) and methane with the constants of the Joule-Thomson decks
static std::unique_ptr< TestFluid< numComps > > createCarbonDioxideMethane()
{
  std::unique_ptr< TestFluid< numComps > > fluid = TestFluid< numComps >::create( {Fluid::CO2, Fluid::CH4} );
  TestFluid< numComps >::populateArray( fluid->criticalPressure, Feed< 2 >{ 73.773e5, 45.992e5 } );
  TestFluid< numComps >::populateArray( fluid->criticalTemperature, Feed< 2 >{ 304.128, 190.564 } );
  TestFluid< numComps >::populateArray( fluid->acentricFactor, Feed< 2 >{ 0.2239, 0.01142 } );
  TestFluid< numComps >::populateArray( fluid->molecularWeight, Feed< 2 >{ 44.0098e-3, 16.0428e-3 } );
  fluid->setBinaryCoefficients( Feed< 1 >{ 0.1 } );
  return fluid;
}

// Two-phase window of carbon dioxide with 1e-4 (mole) methane at 5.00154 MPa: bubble and dew temperatures
static constexpr real64 windowPressure = 5.00154e6;
static constexpr real64 windowMethaneFraction = 1.0e-4;
static constexpr real64 bubbleTemperature = 287.36058280;
static constexpr real64 dewTemperature = 287.37520030;

static real64 windowTemperature( real64 const position )
{
  return bubbleTemperature + position * ( dewTemperature - bubbleTemperature );
}

//-------------------------------------------------------------------------------
// Helpers
//-------------------------------------------------------------------------------

static std::unique_ptr< ModelParameters > createFlashParameters()
{
  return FlashParameters::create( std::make_unique< ModelParameters >() );
}

static StabilityOutcome runStabilityTest( TestFluid< numComps > & fluid,
                                          EquationOfStateType const equationOfState,
                                          ModelParameters const & parameters,
                                          real64 const pressure,
                                          real64 const temperature,
                                          real64 const firstFraction,
                                          real64 const feedScale,
                                          real64 & tangentPlaneDistance,
                                          arraySlice1d< real64 > const & incipientComposition,
                                          Feed< numComps > const * const storedK = nullptr )
{
  auto componentProperties = fluid.createKernelWrapper();
  FlashParameters const * flashParameters = parameters.get< FlashParameters >();

  constitutive::compositional::FlashData flashData;
  flashData.liquidEos = equationOfState;
  flashData.vapourEos = equationOfState;

  stackArray1d< real64, numComps > composition( numComps );
  composition[0] = feedScale * firstFraction;
  composition[1] = feedScale * ( 1.0 - firstFraction );

  stackArray1d< real64, numComps > kValues( numComps );
  if( storedK )
  {
    for( integer ic = 0; ic < numComps; ++ic )
    {
      kValues[ic] = (*storedK)[ic];
    }
  }
  else
  {
    KValueInitialization::computeWilsonGasLiquidKvalue( numComps, pressure, temperature, componentProperties, kValues.toSlice() );
  }

  return TangentPlaneStability::compute( numComps,
                                         pressure,
                                         temperature,
                                         composition.toSliceConst(),
                                         componentProperties,
                                         equationOfState,
                                         flashData,
                                         kValues.toSliceConst(),
                                         flashParameters->m_continuousParameters.toSliceConst(),
                                         flashParameters->m_discreteParameters.toSliceConst(),
                                         tangentPlaneDistance,
                                         incipientComposition );
}

//-------------------------------------------------------------------------------
// Applicability of the test to a fluid
//-------------------------------------------------------------------------------

TEST( TangentPlaneStability, applicability )
{
  EquationOfStateType constexpr PR = EquationOfStateType::PengRobinson;
  EquationOfStateType constexpr SRK = EquationOfStateType::SoaveRedlichKwong;
  EquationOfStateType constexpr SW = EquationOfStateType::SoreideWhitson;

  // Water-free fluid: applicable with the same cubic equation of state for both phases only
  {
    auto fluid = createCarbonDioxideMethane();
    ComponentProperties const & properties = fluid->getComponentProperties();
    EXPECT_TRUE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( properties, PR, PR ) );
    EXPECT_TRUE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( properties, SRK, SRK ) );
    EXPECT_FALSE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( properties, PR, SRK ) );
    EXPECT_FALSE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( properties, SW, PR ) );
    EXPECT_FALSE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( properties, PR, SW ) );
    EXPECT_FALSE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( properties, SW, SW ) );
  }
  // Component typed as water
  {
    auto fluid = TestFluid< 4 >::create( {Fluid::N2, Fluid::C5H12, Fluid::C10H22, Fluid::H2O} );
    EXPECT_FALSE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( fluid->getComponentProperties(), PR, PR ) );
  }
  // Water under other names is recognised from its molar weight and critical temperature
  for( string const name : { "H20", "Aqua" } )
  {
    auto fluid = TestFluid< 4 >::create( {Fluid::N2, Fluid::C5H12, Fluid::C10H22, Fluid::H2O} );
    fluid->componentNames[3] = name;
    ComponentProperties const & properties = fluid->getComponentProperties();
    EXPECT_FALSE( isComponentType( properties.getComponentType()[3], ComponentType::Water ) );
    EXPECT_FALSE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( properties, PR, PR ) ) << name;
  }
  // A component typed as water is excluded whatever its properties
  {
    auto fluid = createCarbonDioxideMethane();
    fluid->componentNames[1] = "h2o";
    EXPECT_FALSE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( fluid->getComponentProperties(), PR, PR ) );
  }
  // Both properties must match: one of them alone does not make a component water
  {
    auto fluid = createCarbonDioxideMethane();
    fluid->criticalTemperature[1] = 647.1;
    EXPECT_TRUE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( fluid->getComponentProperties(), PR, PR ) );
  }
  {
    auto fluid = createCarbonDioxideMethane();
    fluid->molecularWeight[1] = 18.015e-3;
    EXPECT_TRUE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( fluid->getComponentProperties(), PR, PR ) );
  }
}

//-------------------------------------------------------------------------------
// Stability decision across phase boundaries
//-------------------------------------------------------------------------------

using StabilityData = std::tuple<
  real64 const,    // pressure
  real64 const,    // temperature
  real64 const,    // mole fraction of the first component
  bool const       // expected unstable mixture
  >;

class MethanePropaneStability : public ::testing::TestWithParam< StabilityData >
{};

TEST_P( MethanePropaneStability, testOutcome )
{
  auto const fluid = createMethanePropane();
  auto const parameters = createFlashParameters();
  StabilityData const data = GetParam();
  for( real64 const feedScale : { 1.0, 1.0 + 1.0e-6, 1.0 - 1.0e-6 } )
  {
    real64 tangentPlaneDistance = 0.0;
    stackArray1d< real64, numComps > incipientComposition( numComps );
    StabilityOutcome const outcome = runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters,
                                                       std::get< 0 >( data ), std::get< 1 >( data ), std::get< 2 >( data ), feedScale,
                                                       tangentPlaneDistance, incipientComposition.toSlice() );
    // The feed need not sum to one: the outcome is that of the normalised feed
    ASSERT_NE( outcome, StabilityOutcome::Undetermined );
    ASSERT_EQ( outcome == StabilityOutcome::Unstable, std::get< 3 >( data ) ) << "feed scaled by " << feedScale;
    if( outcome == StabilityOutcome::Unstable )
    {
      ASSERT_LT( tangentPlaneDistance, 0.0 );
    }
    else
    {
      ASSERT_GT( tangentPlaneDistance, -1.0e-10 );
    }
    ASSERT_NEAR( incipientComposition[0] + incipientComposition[1], 1.0, 1.0e-12 );
  }
}

/* UNCRUSTIFY-OFF */

// Phase boundaries of the reference:
//  - 5 MPa, 297.15 K: bubble point at 19.904 % methane, dew point at 70.006 % methane
//  - 50 % methane, 297.15 K: dew point at 2.1891 MPa, bubble point at 10.0236 MPa
//  - 50 % methane, 3 MPa: dew point at 307.545 K
INSTANTIATE_TEST_SUITE_P( TangentPlaneStability, MethanePropaneStability,
  ::testing::ValuesIn< StabilityData >({
    { 5.0e+06, 297.15, 0.1500, false },
    { 5.0e+06, 297.15, 0.1970, false },
    { 5.0e+06, 297.15, 0.2010, true  },
    { 5.0e+06, 297.15, 0.4000, true  },
    { 5.0e+06, 297.15, 0.6980, true  },
    { 5.0e+06, 297.15, 0.7020, false },
    { 5.0e+06, 297.15, 0.7860, false },   // a stationary point exists away from the feed with a positive distance
    { 5.0e+06, 297.15, 0.7870, false },
    { 5.0e+06, 297.15, 0.9500, false },
    { 2.00e+06, 297.15, 0.5000, false },
    { 2.17e+06, 297.15, 0.5000, false },
    { 2.21e+06, 297.15, 0.5000, true  },
    { 6.00e+06, 297.15, 0.5000, true  },
    { 9.95e+06, 297.15, 0.5000, true  },
    { 1.01e+07, 297.15, 0.5000, false },
    { 1.20e+07, 297.15, 0.5000, false },
    { 3.0e+06, 300.00, 0.5000, true  },
    { 3.0e+06, 307.30, 0.5000, true  },
    { 3.0e+06, 307.80, 0.5000, false },
    { 3.0e+06, 320.00, 0.5000, false }
  })
);

/* UNCRUSTIFY-ON */

// Carbon dioxide with a trace of methane: the two phases differ by less than 1e-4 in mole fraction
TEST( TangentPlaneStability, nearlyPureWindow )
{
  auto const fluid = createCarbonDioxideMethane();
  auto const parameters = createFlashParameters();
  // Position in the two-phase window: 0 at the bubble point, 1 at the dew point
  for( real64 const position : { -20.0, -1.0, -0.01, 0.01, 0.25, 0.5, 0.75, 0.99, 1.01, 2.0, 20.0 } )
  {
    real64 tangentPlaneDistance = 0.0;
    stackArray1d< real64, numComps > incipientComposition( numComps );
    StabilityOutcome const outcome = runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters,
                                                       windowPressure, windowTemperature( position ), 1.0 - windowMethaneFraction, 1.0,
                                                       tangentPlaneDistance, incipientComposition.toSlice() );
    bool const insideWindow = 0.0 < position && position < 1.0;
    ASSERT_EQ( outcome, insideWindow ? StabilityOutcome::Unstable : StabilityOutcome::Stable ) << "position " << position;
  }
}

// States where successive substitution does not converge in the allowed number of iterations
TEST( TangentPlaneStability, nearCriticalConvergence )
{
  auto const fluid = createMethanePropane();
  auto const parameters = createFlashParameters();
  FlashParameters const * flashParameters = parameters->get< FlashParameters >();
  auto componentProperties = fluid->createKernelWrapper();

  constitutive::compositional::FlashData flashData;
  flashData.liquidEos = EquationOfStateType::PengRobinson;
  flashData.vapourEos = EquationOfStateType::PengRobinson;

  for( auto const & state : { std::pair< real64, real64 >{ 9.6e6, 312.0 }, std::pair< real64, real64 >{ 9.8e6, 310.0 } } )
  {
    stackArray1d< real64, numComps > composition( numComps );
    composition[0] = 0.6;
    composition[1] = 0.4;
    stackArray1d< real64, numComps > kValues( numComps );
    KValueInitialization::computeWilsonGasLiquidKvalue( numComps, state.first, state.second, componentProperties, kValues.toSlice() );
    stackArray1d< real64, numComps > incipientComposition( numComps );

    // Successive substitution alone: at least one trial phase is not converged
    bool unstableMixture = false;
    EquationOfStateType incipientEos = EquationOfStateType::PengRobinson;
    bool const converged = StabilityTest::compute( numComps, state.first, state.second, composition.toSliceConst(), componentProperties,
                                                   flashData, kValues.toSliceConst(),
                                                   flashParameters->m_continuousParameters.toSliceConst(),
                                                   flashParameters->m_discreteParameters.toSliceConst(),
                                                   unstableMixture, incipientEos, incipientComposition.toSlice() );
    EXPECT_FALSE( converged || unstableMixture );

    // The reference state is a single phase
    real64 tangentPlaneDistance = 0.0;
    StabilityOutcome const outcome = runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters,
                                                       state.first, state.second, 0.6, 1.0,
                                                       tangentPlaneDistance, incipientComposition.toSlice() );
    EXPECT_EQ( outcome, StabilityOutcome::Stable );
  }
}

// The test is skipped when no iteration is allowed
TEST( TangentPlaneStability, noIteration )
{
  auto const fluid = createMethanePropane();
  auto parameters = createFlashParameters();
  auto * flashParameters = const_cast< FlashParameters * >( parameters->get< FlashParameters >() );
  flashParameters->m_discreteParameters[FlashParameters::STABILITY_MAX_ITERATIONS] = 0;
  real64 tangentPlaneDistance = 0.0;
  stackArray1d< real64, numComps > incipientComposition( numComps );
  StabilityOutcome const outcome = runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters,
                                                     5.0e6, 297.15, 0.4, 1.0, tangentPlaneDistance, incipientComposition.toSlice() );
  EXPECT_EQ( outcome, StabilityOutcome::Undetermined );
  EXPECT_DOUBLE_EQ( incipientComposition[0], 0.4 );
  EXPECT_DOUBLE_EQ( incipientComposition[1], 0.6 );
}

// Stability test with given stored k-values (the first two trial phases are z K and z / K)
static StabilityOutcome runStabilityTestWithKValues( TestFluid< numComps > & fluid,
                                                     ModelParameters const & parameters,
                                                     real64 const pressure,
                                                     real64 const temperature,
                                                     real64 const firstFraction,
                                                     real64 const firstKValue,
                                                     real64 const secondKValue,
                                                     real64 & tangentPlaneDistance,
                                                     arraySlice1d< real64 > const & incipientComposition )
{
  auto componentProperties = fluid.createKernelWrapper();
  FlashParameters const * flashParameters = parameters.get< FlashParameters >();
  constitutive::compositional::FlashData flashData;
  flashData.liquidEos = EquationOfStateType::PengRobinson;
  flashData.vapourEos = EquationOfStateType::PengRobinson;
  stackArray1d< real64, numComps > composition( numComps );
  composition[0] = firstFraction;
  composition[1] = 1.0 - firstFraction;
  stackArray1d< real64, numComps > kValues( numComps );
  kValues[0] = firstKValue;
  kValues[1] = secondKValue;
  return TangentPlaneStability::compute( numComps, pressure, temperature, composition.toSliceConst(), componentProperties,
                                         EquationOfStateType::PengRobinson, flashData, kValues.toSliceConst(),
                                         flashParameters->m_continuousParameters.toSliceConst(),
                                         flashParameters->m_discreteParameters.toSliceConst(),
                                         tangentPlaneDistance, incipientComposition );
}

static void setFlashParameter( ModelParameters & parameters, integer const index, real64 const value )
{
  auto * flashParameters = const_cast< FlashParameters * >( parameters.get< FlashParameters >() );
  flashParameters->m_continuousParameters[index] = value;
}

static void setMaxIterations( ModelParameters & parameters, integer const value )
{
  auto * flashParameters = const_cast< FlashParameters * >( parameters.get< FlashParameters >() );
  flashParameters->m_discreteParameters[FlashParameters::STABILITY_MAX_ITERATIONS] = value;
}

// Contract with tau = stabilityThreshold < 0, in this order:
//   an iterate with tm < tau                                                  -> Unstable
//   no witness, a converged non-trivial stationary point with tau <= tm < -tau -> Undetermined (boundary band)
//   no witness, a trial not converged                                          -> Undetermined
//   otherwise                                                                  -> Stable
// CH4 + C3H8 at 5 MPa and 297.15 K around the dew point (70.006 % CH4). Distance of the non-trivial stationary point
// (independent reference): 69.9 % -1.775e-3, 69.99 % -2.647e-4, 70.05 % +7.441e-4, 70.2 % +3.273e-3.
TEST( TangentPlaneStability, boundaryBandBothSidesOfThreshold )
{
  auto const fluid = createMethanePropane();
  auto parameters = createFlashParameters();
  real64 tangentPlaneDistance = 0.0;
  stackArray1d< real64, numComps > incipientComposition( numComps );
  auto run = [&]( real64 const feed )
  {
    return runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters, 5.0e6, 297.15, feed, 1.0,
                             tangentPlaneDistance, incipientComposition.toSlice() );
  };

  // Default threshold, tau = -1e-8: the band is negligible
  EXPECT_EQ( run( 0.6990 ), StabilityOutcome::Unstable );
  EXPECT_EQ( run( 0.6999 ), StabilityOutcome::Unstable );
  EXPECT_LT( tangentPlaneDistance, -1.0e-8 );
  EXPECT_EQ( run( 0.7005 ), StabilityOutcome::Stable );
  EXPECT_EQ( run( 0.7020 ), StabilityOutcome::Stable );

  // Non-default threshold, tau = -1e-3
  setFlashParameter( *parameters, FlashParameters::STABILITY_THRESHOLD, -1.0e-3 );
  EXPECT_EQ( run( 0.6990 ), StabilityOutcome::Unstable );   // tm < tau
  EXPECT_LT( tangentPlaneDistance, -1.0e-3 );
  EXPECT_EQ( run( 0.6999 ), StabilityOutcome::Undetermined );   // tau <= tm < 0: band, not a witness
  EXPECT_NEAR( incipientComposition[0], 0.19891, 1.0e-5 );
  EXPECT_EQ( run( 0.7005 ), StabilityOutcome::Undetermined );   // 0 <= tm < -tau: band
  EXPECT_NEAR( incipientComposition[0], 0.19938, 1.0e-5 );
  EXPECT_EQ( run( 0.7020 ), StabilityOutcome::Stable );   // tm >= -tau
}

// The two-phase composition difference becomes small near a mixture critical point.
TEST( TangentPlaneStability, weakInstabilityNearCriticalFeed )
{
  auto const fluid = createMethanePropane();
  auto const parameters = createFlashParameters();
  Feed< numComps > const storedK{ 1.013940122653217, 0.98625425655630228 };
  stackArray1d< real64, numComps > incipient( numComps );
  real64 distance = 0.0;
  auto run = [&]()
  {
    return runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters, 9532286.8312579338,
                             318.5, 0.49999999999999728, 1.0, distance, incipient.toSlice(), &storedK );
  };

  // Public PR fugacities place about half of this feed in each phase.
  EXPECT_EQ( run(), StabilityOutcome::Undetermined );
  EXPECT_LT( distance, TangentPlaneStability::refinedStabilityThreshold );
  setFlashParameter( *parameters, FlashParameters::STABILITY_THRESHOLD, TangentPlaneStability::refinedStabilityThreshold );
  EXPECT_EQ( run(), StabilityOutcome::Unstable );
}

// A trivial solution does not trigger the band, also with a feed that does not sum to one: the only stationary point
// of 95 % CH4 at 5 MPa and 297.15 K is the feed.
TEST( TangentPlaneStability, trivialSolutionOutsideBand )
{
  auto const fluid = createMethanePropane();
  auto parameters = createFlashParameters();
  setFlashParameter( *parameters, FlashParameters::STABILITY_THRESHOLD, -1.0e-3 );
  real64 tangentPlaneDistance = 0.0;
  stackArray1d< real64, numComps > incipientComposition( numComps );
  for( real64 const feedScale : { 1.0, 1.0 + 1.0e-6, 1.0 - 1.0e-6 } )
  {
    EXPECT_EQ( runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters, 5.0e6, 297.15, 0.95, feedScale,
                                 tangentPlaneDistance, incipientComposition.toSlice() ), StabilityOutcome::Stable ) << feedScale;
    EXPECT_NEAR( incipientComposition[0], 0.95, 1.0e-6 );
    EXPECT_LT( LvArray::math::abs( tangentPlaneDistance ), 1.0e-12 );
  }
}

// Witness precedence. CH4 + H2S (kij 0.08) at 2 MPa and 190 K, 30 % CH4: two non-trivial stationary points
// (independent reference), y_CH4 = 0.225860293658 with tm = -4.541e-4 and y_CH4 = 0.989523830 with tm = -0.858.
// With tau = -1e-3 the first lies in the band and the second is a witness.
TEST( TangentPlaneStability, witnessPrecedence )
{
  auto fluid = TestFluid< numComps >::create( {Fluid::CH4, Fluid::H2S} );
  fluid->setBinaryCoefficients( Feed< 1 >{ 0.08 } );
  auto parameters = createFlashParameters();
  setFlashParameter( *parameters, FlashParameters::STABILITY_THRESHOLD, -1.0e-3 );
  real64 const feed = 0.3;
  real64 tangentPlaneDistance = 0.0;
  stackArray1d< real64, numComps > incipientComposition( numComps );

  // Over a band candidate: the stored k-values place the first trial on the band stationary point
  real64 const yBand = 0.225860293658;
  StabilityOutcome outcome = runStabilityTestWithKValues( *fluid, *parameters, 2.0e6, 190.0, feed, yBand / feed, ( 1.0 - yBand ) / ( 1.0 - feed ),
                                                          tangentPlaneDistance, incipientComposition.toSlice() );
  EXPECT_EQ( outcome, StabilityOutcome::Unstable );
  EXPECT_LT( tangentPlaneDistance, -1.0e-3 );
  // The witness is an iterate of another trial, not the band candidate
  EXPECT_GT( LvArray::math::abs( incipientComposition[0] - yBand ), 0.05 );

  // Over a trial that does not converge: one iteration allowed, the first trial starts at y_CH4 = 0.26 (tm = -2.4e-4,
  // not stationary); the trial from the Wilson k-values starts with tm = -0.37
  setMaxIterations( *parameters, 1 );
  real64 const yStart = 0.26;
  outcome = runStabilityTestWithKValues( *fluid, *parameters, 2.0e6, 190.0, feed, yStart / feed, ( 1.0 - yStart ) / ( 1.0 - feed ),
                                         tangentPlaneDistance, incipientComposition.toSlice() );
  EXPECT_EQ( outcome, StabilityOutcome::Unstable );
  EXPECT_LT( tangentPlaneDistance, -1.0e-3 );
}

// Refinement of the returned stationary point and skipped test. CH4 + C3H8, 75 % CH4, 5 MPa, 297.15 K: stable, with
// a non-trivial stationary point y_CH4 = 0.2492811489243 (tm = +0.0889, independent reference).
TEST( TangentPlaneStability, refinementAndSkippedTest )
{
  auto const fluid = createMethanePropane();
  auto parameters = createFlashParameters();
  // Stationary liquid composition from equal component chemical-potential offsets
  // relative to the vapour feed (ThermoPack public fugacity calls, matched PR).
  real64 const yReference = 0.249281147382587;
  real64 tangentPlaneDistance = 0.0;
  stackArray1d< real64, numComps > incipientComposition( numComps );

  // A loose tolerance stops the trial early; the returned point is refined to round-off
  setFlashParameter( *parameters, FlashParameters::STABILITY_TOLERANCE, 1.0e-4 );
  EXPECT_EQ( runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters, 5.0e6, 297.15, 0.75, 1.0,
                               tangentPlaneDistance, incipientComposition.toSlice() ), StabilityOutcome::Stable );
  EXPECT_NEAR( incipientComposition[0], yReference, 1.0e-11 );

  // The refinement counts within stabilityMaxIterations: with the smallest budget for which every trial converges
  // the returned point is accurate to the tolerance only, and with a budget larger by the two refinement steps it
  // is accurate to round-off
  integer smallestBudget = 0;
  for( integer budget = 1; budget <= 300 && smallestBudget == 0; ++budget )
  {
    setMaxIterations( *parameters, budget );
    if( runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters, 5.0e6, 297.15, 0.75, 1.0,
                          tangentPlaneDistance, incipientComposition.toSlice() ) == StabilityOutcome::Stable )
    {
      smallestBudget = budget;
    }
  }
  ASSERT_GT( smallestBudget, 0 );
  real64 const unrefinedError = LvArray::math::abs( incipientComposition[0] - yReference );
  EXPECT_GT( unrefinedError, 1.0e-9 );
  EXPECT_LT( unrefinedError, 1.0e-4 );
  setMaxIterations( *parameters, smallestBudget + 2 );
  EXPECT_EQ( runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters, 5.0e6, 297.15, 0.75, 1.0,
                               tangentPlaneDistance, incipientComposition.toSlice() ), StabilityOutcome::Stable );
  EXPECT_NEAR( incipientComposition[0], yReference, 1.0e-11 );

  // Skipped test: no iteration, Undetermined, the normalised feed as incipient composition
  setMaxIterations( *parameters, 0 );
  EXPECT_EQ( runStabilityTest( *fluid, EquationOfStateType::PengRobinson, *parameters, 5.0e6, 297.15, 0.75, 1.0 + 1.0e-6,
                               tangentPlaneDistance, incipientComposition.toSlice() ), StabilityOutcome::Undetermined );
  EXPECT_NEAR( incipientComposition[0], 0.75, 1.0e-15 );
  EXPECT_DOUBLE_EQ( tangentPlaneDistance, 0.0 );
}

TEST( TangentPlaneStability, refinementPreservesConvergedIncipient )
{
  auto const fluid = createMethanePropane();
  auto const parameters = createFlashParameters();
  real64 const feed = 0.5;
  // Nearby stable states of cell 48 in the 316 K depletion case. Trial 0
  // converges to a distinct stationary point with positive tangent-plane distance.
  real64 const kMethane = 4.098903996555066;
  real64 const kPropane = 0.15274230500121624;
  for( real64 const pressure : { 9690269.6823427659, 9690269.6841883138 } )
  {
    real64 tangentPlaneDistance = 0.0;
    stackArray1d< real64, numComps > incipientComposition( numComps );
    EXPECT_EQ( runStabilityTestWithKValues( *fluid, *parameters, pressure, 316.0, feed,
                                            kMethane, kPropane, tangentPlaneDistance, incipientComposition.toSlice() ),
               StabilityOutcome::Stable );
    EXPECT_NEAR( incipientComposition[0], 0.520742, 1.0e-5 );
    EXPECT_NEAR( incipientComposition[0] + incipientComposition[1], 1.0, 1.0e-14 );
  }
}

// Host and device execution
TEST( TangentPlaneStability, kernelExecution )
{
  auto const fluid = createMethanePropane();
  auto const parameters = createFlashParameters();
  FlashParameters const * flashParameters = parameters->get< FlashParameters >();
  auto componentProperties = fluid->createKernelWrapper();

  integer constexpr numStates = 6;
  stdArray< real64, numStates > const firstFraction = { 0.15, 0.201, 0.4, 0.698, 0.702, 0.95 };
  stdArray< bool, numStates > const expectedUnstable = { false, true, true, true, false, false };
  real64 constexpr pressure = 5.0e6;
  real64 constexpr temperature = 297.15;

  array2d< real64 > compositions( numStates, numComps );
  array2d< real64 > kValues( numStates, numComps );
  array2d< real64 > incipientCompositions( numStates, numComps );
  array1d< integer > outcomes( numStates );
  array1d< real64 > distances( numStates );
  for( integer k = 0; k < numStates; ++k )
  {
    compositions( k, 0 ) = firstFraction[k];
    compositions( k, 1 ) = 1.0 - firstFraction[k];
    KValueInitialization::computeWilsonGasLiquidKvalue( numComps, pressure, temperature, componentProperties, kValues[k] );
  }

  arrayView2d< real64 const > const compositionsView = compositions.toViewConst();
  arrayView2d< real64 const > const kValuesView = kValues.toViewConst();
  arrayView2d< real64 > const incipientView = incipientCompositions.toView();
  arrayView1d< integer > const outcomesView = outcomes.toView();
  arrayView1d< real64 > const distancesView = distances.toView();
  arrayView1d< real64 const > const continuousParameters = flashParameters->m_continuousParameters.toViewConst();
  arrayView1d< integer const > const discreteParameters = flashParameters->m_discreteParameters.toViewConst();

  forAll< parallelDevicePolicy<> >( numStates, [=] GEOS_HOST_DEVICE ( localIndex const k )
  {
    constitutive::compositional::FlashData flashData;
    flashData.liquidEos = EquationOfStateType::PengRobinson;
    flashData.vapourEos = EquationOfStateType::PengRobinson;
    StabilityOutcome const outcome = TangentPlaneStability::compute( numComps,
                                                                     pressure,
                                                                     temperature,
                                                                     compositionsView[k],
                                                                     componentProperties,
                                                                     EquationOfStateType::PengRobinson,
                                                                     flashData,
                                                                     kValuesView[k],
                                                                     continuousParameters.toSliceConst(),
                                                                     discreteParameters.toSliceConst(),
                                                                     distancesView[k],
                                                                     incipientView[k] );
    outcomesView[k] = static_cast< integer >( outcome );
  } );

  forAll< serialPolicy >( numStates, [=]( localIndex const k )
  {
    EXPECT_EQ( outcomesView[k] == static_cast< integer >( StabilityOutcome::Unstable ), expectedUnstable[k] ) << "state " << k;
  } );
}

//-------------------------------------------------------------------------------
// Flash model
//-------------------------------------------------------------------------------

class TangentPlaneFlashModelFixture : public ::testing::Test
{
public:
  using Deriv = geos::constitutive::multifluid::DerivativeOffset;
  using PhasePropSlice = NegativeTwoPhaseFlashModelUpdate::PhaseProp::SliceType;
  using PhaseCompSlice = NegativeTwoPhaseFlashModelUpdate::PhaseComp::SliceType;
  using CompProp =  StackArray< real64, 3, numPhases, multifluid::LAYOUT_PHASE >;
  using PhaseProp = StackArray< real64, 4, numPhases *numDofs, multifluid::LAYOUT_PHASE_DC >;
  using PhaseComp = StackArray< real64, 5, numPhases *numComps *numDofs, multifluid::LAYOUT_PHASE_COMP_DC >;
  static constexpr integer numValues = numPhases * ( 1 + numComps );
  static constexpr integer liquidIndex = 0;
  static constexpr integer vapourIndex = 1;

  void createFlash( std::unique_ptr< TestFluid< numComps > > fluid,
                    real64 const stabilityTolerance,
                    EquationOfStateType const eos = EquationOfStateType::PengRobinson )
  {
    m_fluid = std::move( fluid );
    ComponentProperties const & componentProperties = m_fluid->getComponentProperties();

    m_parameters = NegativeTwoPhaseFlashModel::createParameters( std::move( m_parameters ) );

    auto * equationOfState = const_cast< EquationOfState * >( m_parameters->get< EquationOfState >() );
    string const eosName = EnumStrings< EquationOfStateType >::toString( eos );
    equationOfState->m_equationsOfStateNames.emplace_back( eosName );
    equationOfState->m_equationsOfStateNames.emplace_back( eosName );

    auto * criticalVolume = const_cast< CriticalVolume * >( m_parameters->get< CriticalVolume >() );
    criticalVolume->m_componentCriticalVolume.resize( numComps );
    TestFluid< numComps >::populateArray( criticalVolume->m_componentCriticalVolume, m_fluid->criticalVolume );

    auto * flashParameters = const_cast< FlashParameters * >( m_parameters->get< FlashParameters >() );
    flashParameters->m_continuousParameters[FlashParameters::STABILITY_TOLERANCE] = stabilityTolerance;

    m_phaseTypes.emplace_back( static_cast< integer >( PhaseType::LIQUID ) );
    m_phaseTypes.emplace_back( static_cast< integer >( PhaseType::VAPOUR ) );

    ASSERT_TRUE( NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( componentProperties, eos, eos ) );
    m_flash = std::make_unique< NegativeTwoPhaseFlashModel >( "FlashModel", componentProperties, *m_parameters, m_phaseTypes );
  }

  // Phase fractions and phase compositions, and their derivatives, for a cell at its first call
  template< typename VALUES, typename DERIVS >
  void evaluate( real64 const pressure,
                 real64 const temperature,
                 real64 const firstComponent,
                 real64 const secondComponent,
                 VALUES & values,
                 DERIVS * const derivatives ) const
  {
    stackArray1d< real64, numComps > composition( numComps );
    composition[0] = firstComponent;
    composition[1] = secondComponent;

    stackArray2d< real64, ( numPhases - 1 ) * numComps > kValues( numPhases - 1, numComps );
    LvArray::forValuesInSlice( kValues.toSlice(), []( real64 & v ){ v = 0.0; } );

    CompProp phaseFractionData( 1, 1, numPhases );
    PhaseProp dPhaseFractionData( 1, 1, numPhases, numDofs );
    PhaseProp phaseComponentFractionData( 1, 1, numPhases, numComps );
    PhaseComp dPhaseComponentFractionData( 1, 1, numPhases, numComps, numDofs );

    auto phaseFraction = phaseFractionData[0][0];
    auto dPhaseFraction = dPhaseFractionData[0][0];
    auto phaseComponentFraction = phaseComponentFractionData[0][0];
    auto dPhaseComponentFraction = dPhaseComponentFractionData[0][0];

    auto componentProperties = m_fluid->createKernelWrapper();
    auto flashKernelWrapper = m_flash->createKernelWrapper();
    flashKernelWrapper.compute( componentProperties,
                                pressure,
                                temperature,
                                composition.toSliceConst(),
                                kValues.toSlice(),
                                PhasePropSlice( phaseFraction, dPhaseFraction ),
                                PhaseCompSlice( phaseComponentFraction, dPhaseComponentFraction ) );
    integer j = 0;
    for( integer ip = 0; ip < numPhases; ++ip )
    {
      if( derivatives != nullptr )
      {
        for( integer idof = 0; idof < numDofs; ++idof )
        {
          ( *derivatives )( j, idof ) = dPhaseFraction( ip, idof );
        }
      }
      values[j++] = phaseFraction[ip];
      for( integer ic = 0; ic < numComps; ++ic )
      {
        if( derivatives != nullptr )
        {
          for( integer idof = 0; idof < numDofs; ++idof )
          {
            ( *derivatives )( j, idof ) = dPhaseComponentFraction( ip, ic, idof );
          }
        }
        values[j++] = phaseComponentFraction( ip, ic );
      }
    }
  }

  // Derivatives against central differences. The feed is perturbed one component at a time, without renormalisation
  void checkDerivatives( real64 const pressure, real64 const temperature, real64 const firstFraction, real64 const relTol ) const
  {
    stackArray1d< real64, numValues > values( numValues );
    stackArray1d< real64, numValues > plus( numValues );
    stackArray1d< real64, numValues > minus( numValues );
    stackArray2d< real64, numValues * numDofs > derivatives( numValues, numDofs );
    stackArray2d< real64, numValues * numDofs > * const noDerivatives = nullptr;

    real64 const z0 = firstFraction;
    real64 const z1 = 1.0 - firstFraction;
    evaluate( pressure, temperature, z0, z1, values, &derivatives );

    for( integer idof = 0; idof < numDofs; ++idof )
    {
      real64 step = 0.0;
      if( idof == Deriv::dP )
      {
        step = 1.0e-5 * pressure;
        evaluate( pressure + step, temperature, z0, z1, plus, noDerivatives );
        evaluate( pressure - step, temperature, z0, z1, minus, noDerivatives );
      }
      else if( idof == Deriv::dT )
      {
        step = 1.0e-6 * temperature;
        evaluate( pressure, temperature + step, z0, z1, plus, noDerivatives );
        evaluate( pressure, temperature - step, z0, z1, minus, noDerivatives );
      }
      else
      {
        step = 1.0e-6;
        bool const first = ( idof == Deriv::dC );
        evaluate( pressure, temperature, z0 + ( first ? step : 0.0 ), z1 + ( first ? 0.0 : step ), plus, noDerivatives );
        evaluate( pressure, temperature, z0 - ( first ? step : 0.0 ), z1 - ( first ? 0.0 : step ), minus, noDerivatives );
      }
      for( integer j = 0; j < numValues; ++j )
      {
        real64 const numerical = ( plus[j] - minus[j] ) / ( 2.0 * step );
        real64 const scale = LvArray::math::max( LvArray::math::abs( numerical ), LvArray::math::abs( derivatives( j, idof ) ) );
        EXPECT_NEAR( derivatives( j, idof ), numerical, relTol * scale + 1.0e-12 / step ) << "value " << j << ", degree of freedom " << idof;
      }
    }
  }

protected:
  std::unique_ptr< TestFluid< numComps > > m_fluid{};
  std::unique_ptr< NegativeTwoPhaseFlashModel > m_flash{};
  std::unique_ptr< ModelParameters > m_parameters{};
  array1d< integer > m_phaseTypes{};
};

// Final result of the flash across the two-phase window of the nearly pure mixture
TEST_F( TangentPlaneFlashModelFixture, nearlyPureFlash )
{
  createFlash( createCarbonDioxideMethane(), 1.0e-8 );
  stackArray1d< real64, numValues > values( numValues );
  stackArray2d< real64, numValues * numDofs > * const noDerivatives = nullptr;

  /* UNCRUSTIFY-OFF */
  // Position in the window, vapour fraction of the reference
  stdVector< std::pair< real64, real64 > > const reference = {
    { -1.00, 0.0 },
    { 0.25, 0.09049379 },
    { 0.50, 0.22988173 },
    { 0.75, 0.47244355 },
    { 2.00, 1.0 }
  };
  /* UNCRUSTIFY-ON */
  for( auto const & state : reference )
  {
    evaluate( windowPressure, windowTemperature( state.first ), 1.0 - windowMethaneFraction, windowMethaneFraction, values, noDerivatives );
    real64 const vapourFraction = values[vapourIndex * ( 1 + numComps )];
    real64 const liquidFraction = values[liquidIndex * ( 1 + numComps )];
    bool const singlePhase = state.second < 0.5 * MultiFluidConstants::epsilon || 1.0 - state.second < 0.5 * MultiFluidConstants::epsilon;
    if( singlePhase )
    {
      // The label of a single phase is not decided by the stability test: only a single phase is required
      EXPECT_DOUBLE_EQ( LvArray::math::max( vapourFraction, liquidFraction ), 1.0 ) << "position " << state.first;
    }
    else
    {
      EXPECT_NEAR( vapourFraction, state.second, 2.0e-5 ) << "position " << state.first;
    }
    EXPECT_NEAR( vapourFraction + liquidFraction, 1.0, 1.0e-12 );
  }
}

// ThermoPack public TP flash at three pressures inside the 0.151 Pa two-phase window.
TEST_F( TangentPlaneFlashModelFixture, traceMethaneFlash )
{
  createFlash( createCarbonDioxideMethane(), 1.0e-8 );
  stackArray1d< real64, numValues > values( numValues );
  stackArray2d< real64, numValues * numDofs > * const noDerivatives = nullptr;
  real64 const methaneFraction = 1.0e-8;
  real64 const reference[][2] = {
    { 5742934.438710634, 0.9973930833 },
    { 5742934.514253501, 0.2768801428 },
    { 5742934.589796367, 0.0003832473 }
  };
  for( auto const & state : reference )
  {
    evaluate( state[0], 293.15, 1.0 - methaneFraction, methaneFraction, values, noDerivatives );
    EXPECT_NEAR( values[vapourIndex * ( 1 + numComps )], state[1], 1.0e-5 ) << state[0];
  }
}

// Derivatives of a stable mixture whose incipient phase is not the feed, of a two-phase mixture, and of a stable
// mixture whose only stationary point is the feed
TEST_F( TangentPlaneFlashModelFixture, derivatives )
{
  createFlash( createMethanePropane(), 1.0e-12 );

  // Stable vapour with a liquid-like stationary point at about 25 % methane
  {
    stackArray1d< real64, numValues > values( numValues );
    stackArray2d< real64, numValues * numDofs > * const noDerivatives = nullptr;
    evaluate( 5.0e6, 297.15, 0.75, 0.25, values, noDerivatives );
    real64 const phaseFractionMax = LvArray::math::max( values[0], values[1 + numComps] );
    EXPECT_DOUBLE_EQ( phaseFractionMax, 1.0 );
    // One of the two phases carries the incipient composition
    real64 const incipientMethane = LvArray::math::min( values[1], values[1 + numComps + 1] );
    EXPECT_NEAR( incipientMethane, 0.249281149, 1.0e-7 );
  }
  checkDerivatives( 5.0e6, 297.15, 0.75, 1.0e-5 );
  checkDerivatives( 5.0e6, 297.15, 0.40, 1.0e-5 );
  checkDerivatives( 5.0e6, 297.15, 0.95, 1.0e-5 );
}

// Absent phase of the three cases of NegativeTwoPhaseFlashModel/SoaveRedlichKwong2.testFlash whose expected values
// change with the patch (/2, /3, /4): CH4 + C5H12, Soave-Redlich-Kwong, kij 0.5, 100 bar, 293.15 K. The feeds lie
// just outside the bubble and dew points. Expected composition of the absent phase and its derivatives (feed perturbed
// without renormalisation) from an independent calculation (stationary points of the tangent-plane distance;
// central differences on points converged to 1e-14): stability-test-redesign/reference/run_srk_cases.py.
TEST_F( TangentPlaneFlashModelFixture, absentPhaseSoaveRedlichKwong )
{
  auto fluid = TestFluid< numComps >::create( {Fluid::CH4, Fluid::C5H12} );
  fluid->setBinaryCoefficients( Feed< 1 >{ 0.5 } );
  createFlash( std::move( fluid ), 1.0e-8, EquationOfStateType::SoaveRedlichKwong );

  struct Case
  {
    real64 feed;          // mole fraction of CH4
    integer absentPhase;  // index of the absent phase
    real64 incipient;     // mole fraction of CH4 in the absent phase
    real64 derivs[numDofs];  // d incipient / d ( P, T, z_CH4, z_C5H12 )
  };
  /* UNCRUSTIFY-OFF */
  Case const cases[3] = {
    { 0.081779, vapourIndex, 0.9869613194, { -4.886131e-10, -5.377224e-04, 1.555083e-01, -1.997801e-03 } },
    { 0.081778, vapourIndex, 0.9869611619, { -4.886215e-10, -5.377294e-04, 1.555125e-01, -1.997871e-03 } },
    { 0.986962, liquidIndex, 0.0817833212, {  3.102320e-09,  3.414189e-03, 1.346431e-01, -6.215064e+00 } }
  };
  /* UNCRUSTIFY-ON */
  real64 const pressure = 1.0e7;
  real64 const temperature = 293.15;
  for( Case const & c : cases )
  {
    stackArray1d< real64, numValues > values( numValues );
    stackArray2d< real64, numValues * numDofs > derivatives( numValues, numDofs );
    evaluate( pressure, temperature, c.feed, 1.0 - c.feed, values, &derivatives );
    integer const presentPhase = ( c.absentPhase == vapourIndex ) ? liquidIndex : vapourIndex;
    EXPECT_DOUBLE_EQ( values[presentPhase * ( 1 + numComps )], 1.0 ) << "feed " << c.feed;
    integer const j = c.absentPhase * ( 1 + numComps ) + 1;
    EXPECT_NEAR( values[j], c.incipient, 1.0e-9 ) << "feed " << c.feed;
    // Units: per Pa, per K, per unit mole fraction. The independent values carry about 6 significant digits.
    for( integer idof = 0; idof < numDofs; ++idof )
    {
      EXPECT_NEAR( derivatives( j, idof ), c.derivs[idof], 1.0e-5 * LvArray::math::abs( c.derivs[idof] ) + 1.0e-12 )
        << "feed " << c.feed << ", degree of freedom " << idof;
    }
  }
}

//-------------------------------------------------------------------------------
// Cost of the stability test (reported, not asserted) on a grid of states of methane + propane (60/40)
//-------------------------------------------------------------------------------

static void measureCost( string const & title,
                         real64 const minPressure, real64 const pressureStep, integer const numPressures,
                         real64 const minTemperature, real64 const temperatureStep, integer const numTemperatures )
{
  auto const fluid = createMethanePropane();
  auto const parameters = createFlashParameters();
  FlashParameters const * flashParameters = parameters->get< FlashParameters >();
  auto componentProperties = fluid->createKernelWrapper();

  constitutive::compositional::FlashData flashData;
  flashData.liquidEos = EquationOfStateType::PengRobinson;
  flashData.vapourEos = EquationOfStateType::PengRobinson;

  integer constexpr numRepeats = 20;
  integer const numStates = numPressures * numTemperatures;

  stackArray1d< real64, numComps > composition( numComps );
  composition[0] = 0.6;
  composition[1] = 0.4;
  stackArray1d< real64, numComps > kValues( numComps );
  stackArray1d< real64, numComps > incipientComposition( numComps );

  // Per state: 1 if declared unstable, 0 if not, for each method; convergence of the existing test; outcome and
  // distance of the new test
  array2d< integer > unstable( 2, numStates );
  array1d< integer > convergedOld( numStates );
  array1d< integer > outcomeNew( numStates );
  array1d< real64 > distanceNew( numStates );
  integer numNotConverged = 0;
  integer numUndetermined = 0;
  real64 elapsed[2] = { 0.0, 0.0 };
  for( integer method = 0; method < 2; ++method )
  {
    auto const start = std::chrono::steady_clock::now();
    for( integer repeat = 0; repeat < numRepeats; ++repeat )
    {
      for( integer state = 0; state < numStates; ++state )
      {
        real64 const pressure = minPressure + ( state / numTemperatures ) * pressureStep;
        real64 const temperature = minTemperature + ( state % numTemperatures ) * temperatureStep;
        KValueInitialization::computeWilsonGasLiquidKvalue( numComps, pressure, temperature, componentProperties, kValues.toSlice() );
        if( method == 0 )
        {
          bool unstableMixture = false;
          EquationOfStateType incipientEos = EquationOfStateType::PengRobinson;
          bool const converged = StabilityTest::compute( numComps, pressure, temperature, composition.toSliceConst(), componentProperties,
                                                         flashData, kValues.toSliceConst(),
                                                         flashParameters->m_continuousParameters.toSliceConst(),
                                                         flashParameters->m_discreteParameters.toSliceConst(),
                                                         unstableMixture, incipientEos, incipientComposition.toSlice() );
          if( repeat == 0 )
          {
            numNotConverged += converged ? 0 : 1;
            unstable( method, state ) = unstableMixture ? 1 : 0;
            convergedOld[state] = converged ? 1 : 0;
          }
        }
        else
        {
          real64 tangentPlaneDistance = 0.0;
          StabilityOutcome const outcome = TangentPlaneStability::compute( numComps, pressure, temperature, composition.toSliceConst(),
                                                                           componentProperties, EquationOfStateType::PengRobinson,
                                                                           flashData, kValues.toSliceConst(),
                                                                           flashParameters->m_continuousParameters.toSliceConst(),
                                                                           flashParameters->m_discreteParameters.toSliceConst(),
                                                                           tangentPlaneDistance, incipientComposition.toSlice() );
          if( repeat == 0 )
          {
            numUndetermined += ( outcome == StabilityOutcome::Undetermined ) ? 1 : 0;
            unstable( method, state ) = ( outcome == StabilityOutcome::Unstable ) ? 1 : 0;
            outcomeNew[state] = static_cast< integer >( outcome );
            distanceNew[state] = tangentPlaneDistance;
          }
        }
      }
    }
    elapsed[method] = std::chrono::duration< real64 >( std::chrono::steady_clock::now() - start ).count();
  }
  integer numDifferent = 0;
  for( integer state = 0; state < numStates; ++state )
  {
    numDifferent += ( unstable( 0, state ) == unstable( 1, state ) ) ? 0 : 1;
  }
  integer const numCalls = numRepeats * numStates;
  GEOS_LOG( GEOS_FMT( "Stability test, methane + propane (60/40), {}: {} states", title, numStates ) );
  GEOS_LOG( GEOS_FMT( "  successive substitution: {:.3e} s per call, {} states with a trial phase not converged",
                      elapsed[0] / numCalls, numNotConverged ) );
  GEOS_LOG( GEOS_FMT( "  tangent-plane test:      {:.3e} s per call, {} states undetermined",
                      elapsed[1] / numCalls, numUndetermined ) );
  GEOS_LOG( GEOS_FMT( "  states declared unstable by one test only: {}", numDifferent ) );
  for( integer state = 0; state < numStates; ++state )
  {
    if( unstable( 0, state ) != unstable( 1, state ) )
    {
      // Columns: pressure, temperature, existing test (unstable, converged), new test (outcome: 0 stable,
      // 1 unstable, 2 undetermined; tangent-plane distance)
      GEOS_LOG( GEOS_FMT( "  DISAGREEMENT {:.6e} {:.4f} old {} {} new {} {:.6e}",
                          minPressure + ( state / numTemperatures ) * pressureStep,
                          minTemperature + ( state % numTemperatures ) * temperatureStep,
                          unstable( 0, state ), convergedOld[state], outcomeNew[state], distanceNew[state] ) );
    }
  }
  EXPECT_EQ( numUndetermined, 0 );
}

TEST( TangentPlaneStability, costNearCriticalPoint )
{
  measureCost( "8 to 10 MPa, 310 to 340 K", 8.0e6, 2.0e5, 11, 310.0, 2.0, 16 );
}

TEST( TangentPlaneStability, costWideRange )
{
  measureCost( "1 to 15 MPa, 250 to 400 K", 1.0e6, 1.0e6, 15, 250.0, 10.0, 16 );
}

} // testing

} // geos
