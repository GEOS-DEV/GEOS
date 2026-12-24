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
#include "constitutive/fluid/multifluid/MultiFluidUtils.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/NegativeTwoPhaseFlash.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/NegativeTwoPhaseFlashRecovery.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/KValueInitialization.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/EquationOfState.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/CriticalVolume.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/FlashParameters.hpp"
#include "constitutive/fluid/multifluid/compositional/models/NegativeTwoPhaseFlashModel.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/PhaseType.hpp"
#include "TestFluid.hpp"
#include "TestFluidUtilities.hpp"

#include <limits>

using namespace geos::constitutive;
using namespace geos::constitutive::compositional;

namespace geos
{
namespace testing
{

static constexpr integer numComps = 2;
static constexpr integer numPhases = 2;
static constexpr integer numDofs = numComps + 2;

// CH4 + C3H8, Peng-Robinson for both phases (eligible), TestFluid constants, kij 0.1. The reference vapour mole
// fractions come from an independent Peng-Robinson equilibrium (exhaustive tangent-plane scan, then successive
// substitution converged to 1e-9; stability-test-redesign/pvt-driver-study). At these states, near the critical
// region of the mixture, successive substitution needs 300 to 1 700 iterations and stops at flashMaxIterations.
struct NearCriticalState
{
  real64 pressure;
  real64 temperature;
  real64 methane;
  real64 vapourFraction;
};

/* UNCRUSTIFY-OFF */
static NearCriticalState const nearCriticalStates[14] = {
  { 9.50e6, 316.00, 0.50, 0.4031683107 },
  { 9.50e6, 316.50, 0.50, 0.4169184553 },
  { 9.50e6, 317.00, 0.50, 0.4329059810 },
  { 9.50e6, 317.50, 0.50, 0.4524331983 },
  { 9.50e6, 318.00, 0.50, 0.4785886887 },
  { 9.50e6, 318.50, 0.50, 0.5226013991 },
  { 9.25e6, 320.00, 0.50, 0.6541746262 },
  { 9.30e6, 320.00, 0.50, 0.6643361578 },
  { 9.35e6, 320.00, 0.50, 0.6884501193 },
  { 9.40e6, 320.00, 0.50, 0.7799275361 },
  { 1.055e7, 260.00, 0.70, 0.2675665507 },
  { 1.060e7, 260.00, 0.70, 0.2215909261 },
  { 1.065e7, 260.00, 0.70, 0.1502834289 },
  { 1.070e7, 260.00, 0.70, 0.0106644987 }
};
/* UNCRUSTIFY-ON */

class FlashRecoveryFixture : public ::testing::Test
{
public:
  using Deriv = geos::constitutive::multifluid::DerivativeOffset;
  using PhasePropSlice = NegativeTwoPhaseFlashModelUpdate::PhaseProp::SliceType;
  using PhaseCompSlice = NegativeTwoPhaseFlashModelUpdate::PhaseComp::SliceType;
  using CompProp = StackArray< real64, 3, numPhases, multifluid::LAYOUT_PHASE >;
  using PhaseProp = StackArray< real64, 4, numPhases *numDofs, multifluid::LAYOUT_PHASE_DC >;
  using PhaseComp = StackArray< real64, 5, numPhases *numComps *numDofs, multifluid::LAYOUT_PHASE_COMP_DC >;
  static constexpr integer numValues = numPhases * ( 1 + numComps );
  static constexpr integer vapourIndex = 1;

  FlashRecoveryFixture()
  {
    m_phaseTypes.emplace_back( static_cast< integer >( PhaseType::LIQUID ) );
    m_phaseTypes.emplace_back( static_cast< integer >( PhaseType::VAPOUR ) );
    createFlashModel( {Fluid::CH4, Fluid::C3H8} );
  }

  void createFlashModel( std::array< integer, numComps > const & componentOrder )
  {
    m_flash.reset();
    m_fluid = TestFluid< numComps >::create( componentOrder );
    m_fluid->setBinaryCoefficients( Feed< 1 >{ 0.1 } );
    ComponentProperties const & componentProperties = m_fluid->getComponentProperties();
    m_parameters = NegativeTwoPhaseFlashModel::createParameters( std::make_unique< ModelParameters >() );
    auto * equationOfState = const_cast< EquationOfState * >( m_parameters->get< EquationOfState >() );
    string const eosName = EnumStrings< EquationOfStateType >::toString( EquationOfStateType::PengRobinson );
    equationOfState->m_equationsOfStateNames.emplace_back( eosName );
    equationOfState->m_equationsOfStateNames.emplace_back( eosName );
    auto * criticalVolume = const_cast< CriticalVolume * >( m_parameters->get< CriticalVolume >() );
    criticalVolume->m_componentCriticalVolume.resize( numComps );
    TestFluid< numComps >::populateArray( criticalVolume->m_componentCriticalVolume, m_fluid->criticalVolume );
    m_flash = std::make_unique< NegativeTwoPhaseFlashModel >( "FlashModel", componentProperties, *m_parameters, m_phaseTypes );
  }

  // One call of the flash model with the given stored k-values (zero: initialised by the model)
  void evaluate( real64 const pressure,
                 real64 const temperature,
                 real64 const firstComponent,
                 real64 const secondComponent,
                 stackArray2d< real64, ( numPhases - 1 ) * numComps > & kValues,
                 stackArray1d< real64, numValues > & values,
                 stackArray2d< real64, numValues * numDofs > * const derivatives ) const
  {
    stackArray1d< real64, numComps > composition( numComps );
    composition[0] = firstComponent;
    composition[1] = secondComponent;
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
    flashKernelWrapper.compute( componentProperties, pressure, temperature, composition.toSliceConst(), kValues.toSlice(),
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

  void evaluateCold( real64 const pressure, real64 const temperature, real64 const methane,
                     stackArray1d< real64, numValues > & values, stackArray2d< real64, numValues * numDofs > * const derivatives ) const
  {
    stackArray2d< real64, ( numPhases - 1 ) * numComps > kValues( numPhases - 1, numComps );
    kValues( 0, 0 ) = 0.0;
    kValues( 0, 1 ) = 0.0;
    evaluate( pressure, temperature, methane, 1.0 - methane, kValues, values, derivatives );
  }

protected:
  std::unique_ptr< TestFluid< numComps > > m_fluid{};
  std::unique_ptr< NegativeTwoPhaseFlashModel > m_flash{};
  std::unique_ptr< ModelParameters > m_parameters{};
  array1d< integer > m_phaseTypes{};
};

TEST_F( FlashRecoveryFixture, collapsedStoredKValues )
{
  // ThermoPack 2.2.3 public TP flash, with matching PR constants and kij=0.1.
  // This is well inside the two-phase region, not a phase-boundary tolerance test.
  real64 const seeds[][2] = { {1.0, 1.0}, {2.0, 2.0}, {0.5, 0.5},
    {1.000001, 0.999999}, {1.001, 0.999}, {0.0, 0.0} };
  for( auto const & seed : seeds )
  {
    stackArray2d< real64, numComps > kValues( 1, numComps );
    kValues( 0, 0 ) = seed[0];
    kValues( 0, 1 ) = seed[1];
    for( integer repeat = 0; repeat < 3; ++repeat )
    {
      stackArray1d< real64, numValues > values( numValues );
      evaluate( 7.85e6, 260.0, 0.5, 0.5, kValues, values, nullptr );
      EXPECT_NEAR( values[3], 0.144204758, 1.0e-6 ) << seed[0] << ", " << seed[1] << ", repeat " << repeat;
      for( integer ic = 0; ic < numComps; ++ic )
      {
        EXPECT_NEAR( values[0] * values[1 + ic] + values[3] * values[4 + ic], 0.5, 1.0e-10 );
      }
    }
  }
}

TEST_F( FlashRecoveryFixture, exhaustedFlashIsNotSinglePhaseSuccess )
{
  stackArray1d< real64, numComps > composition( numComps ), incipient( numComps );
  composition[0] = 0.5;
  composition[1] = 0.5;
  stackArray2d< real64, numComps > kValues( 1, numComps );
  kValues( 0, 0 ) = 1.0;
  kValues( 0, 1 ) = 1.0;
  auto const properties = m_fluid->createKernelWrapper();
  auto * parameters = const_cast< FlashParameters * >( m_parameters->get< FlashParameters >() );
  // Valid but deliberately restrictive settings exercise exhaustion of the bounded solve.
  parameters->m_discreteParameters[FlashParameters::FLASH_MAX_ITERATIONS] = 1;
  parameters->m_continuousParameters[FlashParameters::FLASH_TOLERANCE] = MultiFluidConstants::epsilon;
  FlashData flashData;
  flashData.liquidEos = EquationOfStateType::PengRobinson;
  flashData.vapourEos = EquationOfStateType::PengRobinson;
  real64 distance = 0.0;
  auto const outcome = TangentPlaneStability::compute( numComps, 9.5e6, 317.0, composition.toSliceConst(), properties,
                                                       flashData.liquidEos, flashData, kValues[0].toSliceConst(),
                                                       parameters->m_continuousParameters.toSliceConst(),
                                                       parameters->m_discreteParameters.toSliceConst(), distance, incipient.toSlice() );
  ASSERT_EQ( outcome, StabilityOutcome::Unstable );
  ASSERT_LT( distance, parameters->m_continuousParameters[FlashParameters::STABILITY_THRESHOLD] );
  // Exhaustion after a proof of instability must take the existing error path.
  stackArray1d< real64, numValues > values( numValues );
  EXPECT_DEATH_IF_SUPPORTED( evaluate( 9.5e6, 317.0, 0.5, 0.5, kValues, values, nullptr ), "" );
}

// Cold start (k-values initialised by the model) at the near-critical states: the split of the reference
TEST_F( FlashRecoveryFixture, nearCriticalColdStart )
{
  for( NearCriticalState const & s : nearCriticalStates )
  {
    stackArray1d< real64, numValues > values( numValues );
    evaluateCold( s.pressure, s.temperature, s.methane, values, nullptr );
    real64 const vapourFraction = values[vapourIndex * ( 1 + numComps )];
    EXPECT_NEAR( vapourFraction, s.vapourFraction, 1.0e-5 ) << "P " << s.pressure << " T " << s.temperature;
  }
}

// Adjacent pressures straddle the bubble point. Public-API ThermoPack PR flash,
// using the component properties and binary interaction coefficient of this fixture.
TEST_F( FlashRecoveryFixture, bubblePointBracket317K )
{
  stackArray1d< real64, numValues > values( numValues );
  evaluateCold( 9.628e6, 317.0, 0.5, values, nullptr );
  EXPECT_NEAR( values[vapourIndex * ( 1 + numComps )], 0.064766964, 1.0e-5 );
  evaluateCold( 9.630e6, 317.0, 0.5, values, nullptr );
  real64 const vapourFraction = values[vapourIndex * ( 1 + numComps )];
  EXPECT_TRUE( vapourFraction == 0.0 || vapourFraction == 1.0 );
}

TEST_F( FlashRecoveryFixture, smallPhaseAppearance )
{
  // Logged depletion states and one pressure one pascal closer to the bubble point.
  // Reference fractions satisfy material balance and the ThermoPack public PR chemical potentials.
  NearCriticalState const states[] = {
    {9858200.0, 312.0, 0.5, 4.84882808178407e-5},
    {9781780.0, 314.0, 0.5, 9.50644797904056e-6},
    {9781781.0, 314.0, 0.5, 4.07841904295138e-6},
    {9629680.0, 317.0, 0.5, 1.09989150045478e-2},
    {9567330.0, 318.0, 0.5, 7.41181246482803e-3}
  };
  for( NearCriticalState const & s : states )
  {
    SCOPED_TRACE( s.pressure );
    stackArray1d< real64, numValues > values( numValues );
    evaluateCold( s.pressure, s.temperature, s.methane, values, nullptr );
    EXPECT_NEAR( values[3], s.vapourFraction, 5.0e-7 );
    EXPECT_LT( values[1], s.methane );
    EXPECT_LT( s.methane, values[4] );
    for( integer ic = 0; ic < numComps; ++ic )
    {
      EXPECT_NEAR( values[0] * values[1 + ic] + values[3] * values[4 + ic], 0.5, 1.0e-10 );
    }
  }
}

TEST_F( FlashRecoveryFixture, smallPhaseAppearanceWithStoredKValues )
{
  // Pressure and entering k-values of the first failed coupled 312 K update.
  stackArray2d< real64, numComps > kValues( 1, numComps );
  kValues( 0, 0 ) = 3.6272560348694189;
  kValues( 0, 1 ) = 0.12846501013069911;
  stackArray1d< real64, numValues > values( numValues );
  evaluate( 9858200.0448142793, 312.0, 0.5, 0.5, kValues, values, nullptr );
  EXPECT_NEAR( values[3], 4.84882808178407e-5, 5.0e-7 );
}

TEST_F( FlashRecoveryFixture, stableStateAfterUnresolvedFlash )
{
  // Exact state and stored k-values from the 318.25 K depletion failure.
  // The methane fraction is below the liquid endpoint of the nearby tie line.
  real64 const methane = 0.50001824796294192;
  real64 const propane = 0.49998175203705802;
  real64 const seeds[][2] = {{0.0, 0.0}, {1.0075768250910908, 0.99243773756650677}};
  for( auto const & seed : seeds )
  {
    stackArray2d< real64, numComps > kValues( 1, numComps );
    kValues( 0, 0 ) = seed[0];
    kValues( 0, 1 ) = seed[1];
    stackArray1d< real64, numValues > values( numValues );
    stackArray2d< real64, numValues * numDofs > derivatives( numValues, numDofs );
    evaluate( 9550685.1764119994, 318.25, methane, propane, kValues, values, &derivatives );
    EXPECT_DOUBLE_EQ( values[0], 1.0 );
    EXPECT_DOUBLE_EQ( values[1], methane );
    EXPECT_DOUBLE_EQ( values[2], propane );
    EXPECT_DOUBLE_EQ( values[3], 0.0 );
    for( integer idof = 0; idof < numDofs; ++idof )
    {
      EXPECT_DOUBLE_EQ( derivatives( 3, idof ), 0.0 );
      EXPECT_DOUBLE_EQ( derivatives( 1, idof ), idof == Deriv::dC ? 1.0 : 0.0 );
      EXPECT_DOUBLE_EQ( derivatives( 2, idof ), idof == Deriv::dC + 1 ? 1.0 : 0.0 );
    }
  }
}

TEST_F( FlashRecoveryFixture, narrowBinaryTieLine )
{
  // A weak two-phase state from the 318.5 K depletion path. The reference
  // uses independently integrated curvature of the public Peng-Robinson EOS.
  real64 const pressure = 9533392.5741746966;
  real64 const temperature = 318.5;
  real64 const methane = 0.50025095561571886;
  real64 const propane = 0.49974904438428103;
  real64 const liquidMethane = 0.4996851600259071;
  real64 const vapourMethane = 0.5002702501373903;
  real64 const vapourFraction = 0.967022991343035;
  real64 const seeds[][2] = {{0.0, 0.0}, {1.0043812383258335, 0.99563830613868742}};
  for( integer order = 0; order < 2; ++order )
  {
    createFlashModel( order == 0 ? std::array< integer, numComps >{Fluid::CH4, Fluid::C3H8}
                                 : std::array< integer, numComps >{Fluid::C3H8, Fluid::CH4} );
    for( auto const & seed : seeds )
    {
      SCOPED_TRACE( order );
      SCOPED_TRACE( seed[0] );
      stackArray2d< real64, numComps > kValues( 1, numComps );
      kValues( 0, 0 ) = seed[order];
      kValues( 0, 1 ) = seed[1 - order];
      stackArray1d< real64, numValues > values( numValues );
      stackArray2d< real64, numValues * numDofs > derivatives( numValues, numDofs );
      evaluate( pressure, temperature, order == 0 ? methane : propane, order == 0 ? propane : methane,
                kValues, values, &derivatives );
      EXPECT_NEAR( values[3], vapourFraction, 5.0e-7 );
      EXPECT_NEAR( values[1 + order], liquidMethane, 5.0e-9 );
      EXPECT_NEAR( values[4 + order], vapourMethane, 5.0e-9 );
      EXPECT_NEAR( values[0] * values[1 + order] + values[3] * values[4 + order], methane, 1.0e-12 );
      EXPECT_NEAR( derivatives( 3, Deriv::dC + order ) - derivatives( 3, Deriv::dC + 1 - order ),
                   1.0 / (vapourMethane - liquidMethane), 1.0e-3 );
      EXPECT_NEAR( derivatives( 3, Deriv::dP ), 0.02929291168835, 1.0e-8 );
      EXPECT_NEAR( derivatives( 3, Deriv::dT ), 2053.198306677, 1.0e-3 );
    }
  }
}

TEST_F( FlashRecoveryFixture, stableBinaryLabelsAcrossSaturationContinuations )
{
  // Pressures bracketing the spurious label jump in the coupled 316 K replay.
  // ThermoPack's PR envelope continues as oil above the 316 K bubble point,
  // and as gas below the normal dew and above the 319 K retrograde dew.
  NearCriticalState const states[] = {
    {9690269.6823427659, 316.0, 0.5, 0.0},
    {9690270.0745568536, 316.0, 0.5, 0.0},
    {10500000.0, 316.0, 0.5, 0.0},
    {3911818.622770347, 316.0, 0.5, 1.0},
    {9498532.670630787, 319.0, 0.5, 1.0},
    {10500000.0, 319.0, 0.5, 1.0},
  };
  std::array< integer, numComps > const componentOrders[] = {{Fluid::CH4, Fluid::C3H8}, {Fluid::C3H8, Fluid::CH4}};
  for( auto const & componentOrder : componentOrders )
  {
    createFlashModel( componentOrder );
    for( NearCriticalState const & state : states )
    {
      SCOPED_TRACE( state.pressure );
      stackArray1d< real64, numValues > values( numValues );
      evaluateCold( state.pressure, state.temperature, state.methane, values, nullptr );
      EXPECT_DOUBLE_EQ( values[3], state.vapourFraction );
    }
  }
}

// Warm start along the 95 bar isobar with the k-values carried from one state to the next, as in a flow cell
TEST_F( FlashRecoveryFixture, nearCriticalWarmStart )
{
  for( integer direction = 0; direction < 2; ++direction )
  {
    stackArray2d< real64, ( numPhases - 1 ) * numComps > kValues( numPhases - 1, numComps );
    kValues( 0, 0 ) = 0.0;
    kValues( 0, 1 ) = 0.0;
    for( integer n = 0; n < 6; ++n )
    {
      NearCriticalState const & s = nearCriticalStates[direction == 0 ? n : 5 - n];
      stackArray1d< real64, numValues > values( numValues );
      evaluate( s.pressure, s.temperature, s.methane, 1.0 - s.methane, kValues, values, nullptr );
      EXPECT_NEAR( values[vapourIndex * ( 1 + numComps )], s.vapourFraction, 1.0e-5 ) << "T " << s.temperature << " direction " << direction;
    }
  }
}

// A single-phase state next to the region: the recovery must not invent a split (95 bar, 319 K, single phase in the
// reference). Substitution from Wilson k-values does not converge there and its last iterate is two-phase; Newton
// from it converges to a split whose Gibbs energy is not below the single phase, which must be rejected.
TEST_F( FlashRecoveryFixture, noSplitInvented )
{
  stackArray1d< real64, numValues > values( numValues );
  evaluateCold( 9.5e6, 319.0, 0.5, values, nullptr );
  real64 const vapourFraction = values[vapourIndex * ( 1 + numComps )];
  EXPECT_TRUE( vapourFraction < 1.0e-12 || 1.0 - vapourFraction < 1.0e-12 ) << vapourFraction;

  // The function itself, from the last iterate of substitution
  auto componentProperties = m_fluid->createKernelWrapper();
  FlashParameters const * flashParameters = m_parameters->get< FlashParameters >();
  constitutive::compositional::FlashData flashData;
  flashData.liquidEos = EquationOfStateType::PengRobinson;
  flashData.vapourEos = EquationOfStateType::PengRobinson;
  stackArray1d< real64, numComps > composition( numComps );
  composition[0] = 0.5;
  composition[1] = 0.5;
  stackArray2d< real64, numComps > kValues( 1, numComps );
  KValueInitialization::computeWilsonGasLiquidKvalue( numComps, 9.5e6, 319.0, componentProperties, kValues[0] );
  stackArray1d< real64, numComps > x( numComps ), y( numComps );
  real64 V = 0.0;
  NegativeTwoPhaseFlash::compute( numComps, 9.5e6, 319.0, composition.toSliceConst(), componentProperties, flashData,
                                  flashParameters->m_continuousParameters.toSliceConst(), flashParameters->m_discreteParameters.toSliceConst(),
                                  kValues.toSlice(), V, x.toSlice(), y.toSlice() );
  real64 const k0 = kValues( 0, 0 ), k1 = kValues( 0, 1 );
  bool const recovered = NegativeTwoPhaseFlashRecovery::compute( numComps, 9.5e6, 319.0, composition.toSliceConst(), componentProperties, flashData,
                                                                 flashParameters->m_continuousParameters.toSliceConst(), kValues.toSlice(),
                                                                 V, x.toSlice(), y.toSlice() );
  EXPECT_FALSE( recovered );
  // nothing changed on rejection
  EXPECT_DOUBLE_EQ( kValues( 0, 0 ), k0 );
  EXPECT_DOUBLE_EQ( kValues( 0, 1 ), k1 );
}

// The recovery declines k-values that do not give a two-phase split
TEST_F( FlashRecoveryFixture, declinesWithoutSplit )
{
  auto componentProperties = m_fluid->createKernelWrapper();
  FlashParameters const * flashParameters = m_parameters->get< FlashParameters >();
  constitutive::compositional::FlashData flashData;
  flashData.liquidEos = EquationOfStateType::PengRobinson;
  flashData.vapourEos = EquationOfStateType::PengRobinson;
  stackArray1d< real64, numComps > composition( numComps );
  composition[0] = 0.5;
  composition[1] = 0.5;
  stackArray2d< real64, numComps > kValues( 1, numComps );
  stackArray1d< real64, numComps > x( numComps ), y( numComps );
  real64 V = -1.0;
  for( real64 const k : { 1.0, 2.0, 0.5 } )        // trivial, all above one, all below one
  {
    kValues( 0, 0 ) = k;
    kValues( 0, 1 ) = k;
    EXPECT_FALSE( NegativeTwoPhaseFlashRecovery::compute( numComps, 9.5e6, 317.0, composition.toSliceConst(), componentProperties, flashData,
                                                          flashParameters->m_continuousParameters.toSliceConst(), kValues.toSlice(),
                                                          V, x.toSlice(), y.toSlice() ) ) << k;
    EXPECT_DOUBLE_EQ( V, -1.0 );
  }
}

// Derivatives of the recovered split against central differences (feed perturbed without renormalisation)
TEST_F( FlashRecoveryFixture, derivatives )
{
  for( integer const index : { 2, 12 } )
  {
    NearCriticalState const & s = nearCriticalStates[index];
    stackArray1d< real64, numValues > values( numValues ), plus( numValues ), minus( numValues );
    stackArray2d< real64, numValues * numDofs > derivatives( numValues, numDofs );
    stackArray2d< real64, numValues * numDofs > * const noDerivatives = nullptr;
    evaluateCold( s.pressure, s.temperature, s.methane, values, &derivatives );
    for( integer idof = 0; idof < numDofs; ++idof )
    {
      real64 step = 0.0;
      stackArray2d< real64, ( numPhases - 1 ) * numComps > kPlus( numPhases - 1, numComps ), kMinus( numPhases - 1, numComps );
      kPlus( 0, 0 ) = 0.0; kPlus( 0, 1 ) = 0.0; kMinus( 0, 0 ) = 0.0; kMinus( 0, 1 ) = 0.0;
      real64 const z0 = s.methane, z1 = 1.0 - s.methane;
      if( idof == Deriv::dP )
      {
        step = 1.0e-6 * s.pressure;
        evaluate( s.pressure + step, s.temperature, z0, z1, kPlus, plus, noDerivatives );
        evaluate( s.pressure - step, s.temperature, z0, z1, kMinus, minus, noDerivatives );
      }
      else if( idof == Deriv::dT )
      {
        step = 1.0e-6 * s.temperature;
        evaluate( s.pressure, s.temperature + step, z0, z1, kPlus, plus, noDerivatives );
        evaluate( s.pressure, s.temperature - step, z0, z1, kMinus, minus, noDerivatives );
      }
      else
      {
        step = 1.0e-6;
        bool const first = ( idof == Deriv::dC );
        evaluate( s.pressure, s.temperature, z0 + ( first ? step : 0.0 ), z1 + ( first ? 0.0 : step ), kPlus, plus, noDerivatives );
        evaluate( s.pressure, s.temperature, z0 - ( first ? step : 0.0 ), z1 - ( first ? 0.0 : step ), kMinus, minus, noDerivatives );
      }
      for( integer j = 0; j < numValues; ++j )
      {
        real64 const numerical = ( plus[j] - minus[j] ) / ( 2.0 * step );
        real64 const scale = LvArray::math::max( LvArray::math::abs( numerical ), LvArray::math::abs( derivatives( j, idof ) ) );
        EXPECT_NEAR( derivatives( j, idof ), numerical, 1.0e-4 * scale + 1.0e-9 / step )
          << "state " << index << ", value " << j << ", degree of freedom " << idof;
      }
    }
  }
}


static std::unique_ptr< TestFluid< 9 > > createReservoirFluid()
{
  constexpr integer n = 9;
  auto fluid = TestFluid< n >::create( {Fluid::CO2, Fluid::N2, Fluid::CH4, Fluid::C2H6, Fluid::C3H8,
                                        Fluid::C4H10, Fluid::C5H12, Fluid::C8H18, Fluid::C10H22} );
  TestFluid< n >::populateArray( fluid->criticalTemperature, Feed< n >{ 304.7, 126.2, 190.6, 305.43, 369.8, 419.5, 465.9, 507.5, 678.8 } );
  TestFluid< n >::populateArray( fluid->criticalPressure, Feed< n >{ 7386590.0, 3394390.0, 4604210.0, 4883870.0, 4245520.0, 3747000.0, 3358920.0, 3010370.0, 2054900.0 } );
  TestFluid< n >::populateArray( fluid->acentricFactor, Feed< n >{ 0.225, 0.04, 0.013, 0.0986, 0.1524, 0.1956, 0.2413, 0.299, 0.5618 } );
  TestFluid< n >::populateArray( fluid->molecularWeight, Feed< n >{ 0.04401, 0.02801, 0.01604, 0.03007, 0.0441, 0.05812, 0.07215, 0.08618, 0.218 } );
  fluid->setBinaryCoefficients( Feed< 36 >{
        0.01,
        0.0, 0.003732,
        0.0, 0.01, 0.0,
        0.0, 0.01, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0,
        0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
        0.01, 0.0, 0.028, 0.01, 0.01, 0.0, 0.0,
        0.01, 0.0, 0.04532, 0.01, 0.01, 0.0, 0.0, 0.0 } );

  return fluid;
}

static std::unique_ptr< ModelParameters > reservoirFlashParameters( TestFluid< 9 > const & fluid, string const & eosName )
{
  constexpr integer n = 9;
  auto parameters = NegativeTwoPhaseFlashModel::createParameters( std::make_unique< ModelParameters >() );
  auto * eos = const_cast< EquationOfState * >( parameters->get< EquationOfState >() );
  eos->m_equationsOfStateNames.emplace_back( eosName );
  eos->m_equationsOfStateNames.emplace_back( eosName );
  auto * cv = const_cast< CriticalVolume * >( parameters->get< CriticalVolume >() );
  cv->m_componentCriticalVolume.resize( n );
  for( integer i = 0; i < n; ++i )
  {
    cv->m_componentCriticalVolume[i] = 2.215e-6 * fluid.criticalTemperature[i] / (0.025 + 1.0e-6 * fluid.criticalPressure[i]);
  }
  return parameters;
}

// Independent bubble continuation using matched PR component constants and public ThermoPack fugacities.
// The reference bubble pressure is 23475793.9728 Pa. Even the second split has a distinct incipient composition.
TEST( NegativeFlashEndpoint, signedTracePhase )
{
  constexpr integer n = 9;
  constexpr integer nd = n + 2;
  auto fluid = createReservoirFluid();
  auto parameters = reservoirFlashParameters( *fluid, "PengRobinson" );
  array1d< integer > types;
  types.emplace_back( static_cast< integer >( PhaseType::LIQUID ) );
  types.emplace_back( static_cast< integer >( PhaseType::VAPOUR ) );
  NegativeTwoPhaseFlashModel model( "Flash", fluid->getComponentProperties(), *parameters, types );
  auto const flash = model.createKernelWrapper();
  auto const properties = fluid->createKernelWrapper();
  stackArray1d< real64, n > z( n );
  TestFluid< n >::populateArray( z, Feed< n >{
        0.471590325849512, 0.0001285477220495052, 0.3029536369601463,
        0.05366393361524225, 0.054793588536753327, 0.017002213733869124,
        0.01589111997560643, 0.0033291154717553038, 0.08064751813506577 } );
  constexpr real64 pressures[] = { 23475793.921666436, 23475793.968618024, 23475793.94930683, 23475793.99625842 };
  constexpr real64 expected[] = { 3.023602529904421e-06, 2.5058664901556173e-07, 1.3807462813368625e-06, 0.0 };

  for( integer j = 0; j < 4; ++j )
  {
    stackArray2d< real64, n > k( 1, n );
    k.zero();
    StackArray< real64, 3, 2, multifluid::LAYOUT_PHASE > fraction( 1, 1, 2 );
    StackArray< real64, 4, 2*nd, multifluid::LAYOUT_PHASE_DC > df( 1, 1, 2, nd );
    StackArray< real64, 4, 2*n, multifluid::LAYOUT_PHASE_DC > comp( 1, 1, 2, n );
    StackArray< real64, 5, 2*n *nd, multifluid::LAYOUT_PHASE_COMP_DC > dc( 1, 1, 2, n, nd );
    flash.compute( properties, pressures[j], 400.24201486497964, z.toSliceConst(), k.toSlice(),
                   NegativeTwoPhaseFlashModelUpdate::PhaseProp::SliceType( fraction[0][0], df[0][0] ),
                   NegativeTwoPhaseFlashModelUpdate::PhaseComp::SliceType( comp[0][0], dc[0][0] ) );
    real64 const beta = fraction[0][0][1];
    EXPECT_NEAR( beta, expected[j], 3e-8 );
    if( expected[j] > 0.0 )
    {
      EXPECT_GT( beta, 0.0 );
      EXPECT_LT( df[0][0][1][0], 0.0 );
    }
    else
    {
      EXPECT_DOUBLE_EQ( beta, 0.0 );
      EXPECT_DOUBLE_EQ( df[0][0][1][0], 0.0 );
    }
    for( integer i = 0; i < n; ++i )
    {
      EXPECT_NEAR( z[i], (1.0-beta)*comp[0][0][0][i] + beta*comp[0][0][1][i], 1e-10 );
    }
  }
}

// At fixed pressure and 260 K, a trace of C7+ moves the lower dew point past
// the gas feed. Liquid fractions are from a matched ThermoPack fugacity continuation.
TEST( NegativeFlashEndpoint, traceHeavyComponentCreatesLiquid )
{
  constexpr integer n = 9;
  constexpr integer nd = n + 2;
  constexpr real64 levels[] = { 0.0, 5e-11, 1e-10, 2e-10 };
  constexpr real64 baseFeed[] = { 0.007034828710031089, 0.006168741770922507, 0.828801145437524, 0.09116040630991895,
                                  0.04540998953686877, 0.01504488132606421, 0.004479621925516523, 0.0019003849831538582 };
  struct DewCase
  {
    char const * eosName;
    real64 pressure;
    real64 liquidFraction[4];
  };
  constexpr DewCase cases[] = {
    { "PengRobinson", 958216.7964125113, { 0.0, 1.1404406170e-7, 4.0855265258e-7, 8.3077621338e-7 } },
    { "SoaveRedlichKwong", 896003.9594171416, { 0.0, 1.1436243853e-7, 4.0443326855e-7, 8.1477469736e-7 } }
  };
  auto fluid = createReservoirFluid();
  auto properties = fluid->createKernelWrapper();
  array1d< integer > types;
  types.emplace_back( static_cast< integer >( PhaseType::LIQUID ) );
  types.emplace_back( static_cast< integer >( PhaseType::VAPOUR ) );
  for( DewCase const & dew : cases )
  {
    SCOPED_TRACE( dew.eosName );
    auto parameters = reservoirFlashParameters( *fluid, dew.eosName );
    NegativeTwoPhaseFlashModel model( "Flash", fluid->getComponentProperties(), *parameters, types );
    auto const flash = model.createKernelWrapper();
    for( integer j = 0; j < 4; ++j )
    {
      SCOPED_TRACE( levels[j] );
      stackArray1d< real64, n > z( n );
      for( integer ic = 0; ic < n-1; ++ic )
      {
        z[ic] = ( 1.0 - levels[j] ) * baseFeed[ic];
      }
      z[n-1] = levels[j];
      stackArray2d< real64, n > k( 1, n );
      k.zero();
      StackArray< real64, 3, 2, multifluid::LAYOUT_PHASE > fraction( 1, 1, 2 );
      StackArray< real64, 4, 2*nd, multifluid::LAYOUT_PHASE_DC > df( 1, 1, 2, nd );
      StackArray< real64, 4, 2*n, multifluid::LAYOUT_PHASE_DC > comp( 1, 1, 2, n );
      StackArray< real64, 5, 2*n *nd, multifluid::LAYOUT_PHASE_COMP_DC > dc( 1, 1, 2, n, nd );
      flash.compute( properties, dew.pressure, 260.0, z.toSliceConst(), k.toSlice(),
                     NegativeTwoPhaseFlashModelUpdate::PhaseProp::SliceType( fraction[0][0], df[0][0] ),
                     NegativeTwoPhaseFlashModelUpdate::PhaseComp::SliceType( comp[0][0], dc[0][0] ) );
      real64 const liquid = fraction[0][0][0];
      EXPECT_NEAR( liquid, dew.liquidFraction[j], 0.01 * dew.liquidFraction[j] );
      real64 const recoveredHeavy = liquid * comp[0][0][0][n-1] + ( 1.0 - liquid ) * comp[0][0][1][n-1];
      EXPECT_NEAR( recoveredHeavy, levels[j], 1e-5 * levels[j] );
    }
  }
}

// At 280 K the binary CO2/N2 coexistence interval is about 0.0022 Pa wide.
// The references solve both cubic fugacity equalities with 45-digit arithmetic.
// The pressure slopes use a centered 1e-7 Pa perturbation of that reference.
TEST( NegativeFlashEndpoint, nearlyPureCarbonDioxide )
{
  constexpr integer n = 9;
  constexpr integer nd = n + 2;
  constexpr real64 nitrogen = 5e-11;
  struct SaturationCase
  {
    char const * eosName;
    real64 pressure;
    real64 vapour;
    real64 liquidNitrogen;
    real64 vapourNitrogen;
    real64 dVapour_dPressure;
  };
  constexpr SaturationCase cases[] = {
    { "PengRobinson", 4107384.435552417, 0.1119721, 2.815202e-11, 2.232719e-10, -177.3281 },
    { "SoaveRedlichKwong", 4146774.620560568, 0.1124410, 2.816710e-11, 2.223392e-10, -178.4731 }
  };
  auto fluid = createReservoirFluid();
  auto properties = fluid->createKernelWrapper();
  array1d< integer > types;
  types.emplace_back( static_cast< integer >( PhaseType::LIQUID ) );
  types.emplace_back( static_cast< integer >( PhaseType::VAPOUR ) );
  for( SaturationCase const & state : cases )
  {
    SCOPED_TRACE( state.eosName );
    auto parameters = reservoirFlashParameters( *fluid, state.eosName );
    NegativeTwoPhaseFlashModel model( "Flash", fluid->getComponentProperties(), *parameters, types );
    auto const flash = model.createKernelWrapper();
    for( real64 const trace : { 0.0, nitrogen } )
    {
      SCOPED_TRACE( trace );
      stackArray1d< real64, n > z( n );
      z.zero();
      z[0] = 1.0 - trace;
      z[1] = trace;
      stackArray2d< real64, n > k( 1, n );
      k.zero();
      for( real64 const deltaP : { -1.0, 0.0, 1.0, 0.0 } )
      {
        SCOPED_TRACE( deltaP );
        StackArray< real64, 3, 2, multifluid::LAYOUT_PHASE > fraction( 1, 1, 2 );
        StackArray< real64, 4, 2*nd, multifluid::LAYOUT_PHASE_DC > df( 1, 1, 2, nd );
        StackArray< real64, 4, 2*n, multifluid::LAYOUT_PHASE_DC > comp( 1, 1, 2, n );
        StackArray< real64, 5, 2*n *nd, multifluid::LAYOUT_PHASE_COMP_DC > dc( 1, 1, 2, n, nd );
        flash.compute( properties, state.pressure + deltaP, 280.0, z.toSliceConst(), k.toSlice(),
                       NegativeTwoPhaseFlashModelUpdate::PhaseProp::SliceType( fraction[0][0], df[0][0] ),
                       NegativeTwoPhaseFlashModelUpdate::PhaseComp::SliceType( comp[0][0], dc[0][0] ) );
        real64 const beta = fraction[0][0][1];
        if( deltaP != 0.0 || trace == 0.0 )
        {
          EXPECT_DOUBLE_EQ( beta, deltaP < 0.0 ? 1.0 : 0.0 );
          continue;
        }
        auto const x = comp[0][0][0];
        auto const y = comp[0][0][1];
        // Due to the narrow envelope, roundoff in fugacity can move beta by a few ppm.
        EXPECT_NEAR( beta, state.vapour, 1e-4 );
        EXPECT_NEAR( x[1], state.liquidNitrogen, 1e-14 );
        EXPECT_NEAR( y[1], state.vapourNitrogen, 1e-13 );
        EXPECT_NEAR( (1.0 - beta) * x[1] + beta * y[1], trace, 1e-17 );
        EXPECT_NEAR( df[0][0][1][multifluid::DerivativeOffset::dP], state.dVapour_dPressure, 0.01 * std::abs( state.dVapour_dPressure ) );
      }
    }
  }
}

// Below dew the gas contains all the feed, but the absent liquid has its own
// normalized trial composition. References use the liquid-root and gas-root fugacities.
TEST( NegativeFlashEndpoint, absentLiquidBelowDiluteDew )
{
  constexpr integer n = 9;
  constexpr integer nd = n + 2;
  real64 const nitrogen = 1.01 * std::sqrt( std::numeric_limits< real64 >::epsilon() );
  struct DewCase
  {
    char const * eosName;
    real64 pressure;
    real64 liquidNitrogen;
  };
  constexpr DewCase cases[] = {
    { "PengRobinson", 4107384.457251379, 1.89765396479e-9 },
    { "SoaveRedlichKwong", 4146774.64272382, 1.90663458113e-9 }
  };
  auto fluid = createReservoirFluid();
  auto properties = fluid->createKernelWrapper();
  array1d< integer > types;
  types.emplace_back( static_cast< integer >( PhaseType::LIQUID ) );
  types.emplace_back( static_cast< integer >( PhaseType::VAPOUR ) );
  stackArray1d< real64, n > z( n );
  z.zero();
  z[0] = 1.0 - nitrogen;
  z[1] = nitrogen;
  for( DewCase const & state : cases )
  {
    SCOPED_TRACE( state.eosName );
    auto parameters = reservoirFlashParameters( *fluid, state.eosName );
    NegativeTwoPhaseFlashModel model( "Flash", fluid->getComponentProperties(), *parameters, types );
    stackArray2d< real64, n > k( 1, n );
    k.zero();
    StackArray< real64, 3, 2, multifluid::LAYOUT_PHASE > fraction( 1, 1, 2 );
    StackArray< real64, 4, 2*nd, multifluid::LAYOUT_PHASE_DC > df( 1, 1, 2, nd );
    StackArray< real64, 4, 2*n, multifluid::LAYOUT_PHASE_DC > comp( 1, 1, 2, n );
    StackArray< real64, 5, 2*n *nd, multifluid::LAYOUT_PHASE_COMP_DC > dc( 1, 1, 2, n, nd );
    model.createKernelWrapper().compute( properties, state.pressure, 280.0, z.toSliceConst(), k.toSlice(),
                                         NegativeTwoPhaseFlashModelUpdate::PhaseProp::SliceType( fraction[0][0], df[0][0] ),
                                         NegativeTwoPhaseFlashModelUpdate::PhaseComp::SliceType( comp[0][0], dc[0][0] ) );
    EXPECT_DOUBLE_EQ( fraction[0][0][1], 1.0 );
    auto const x = comp[0][0][0];
    EXPECT_NEAR( x[1], state.liquidNitrogen, 1e-5 * state.liquidNitrogen );
    EXPECT_NEAR( x[0] + x[1], 1.0, 1e-14 );
    for( integer i = 2; i < n; ++i )
    {
      EXPECT_DOUBLE_EQ( x[i], 0.0 );
    }
  }
}

// Trace species at opposite ends of the volatility range enter and leave a CH4/C3H8 split.
TEST( NegativeTwoPhaseFlashModel, simultaneousTraceComponents )
{
  constexpr integer n = 4;
  constexpr integer nd = n + 2;
  constexpr real64 pressure = 3.0e6;
  constexpr real64 temperature = 270.0;
  auto fluid = TestFluid< n >::create( { Fluid::CH4, Fluid::C3H8, Fluid::N2, Fluid::C10H22 } );
  auto properties = fluid->createKernelWrapper();
  array1d< integer > types;
  types.emplace_back( static_cast< integer >( PhaseType::LIQUID ) );
  types.emplace_back( static_cast< integer >( PhaseType::VAPOUR ) );

  for( auto const eos : { EquationOfStateType::PengRobinson, EquationOfStateType::SoaveRedlichKwong } )
  {
    string const eosName = EnumStrings< EquationOfStateType >::toString( eos );
    SCOPED_TRACE( eosName );
    auto parameters = NegativeTwoPhaseFlashModel::createParameters( std::make_unique< ModelParameters >() );
    auto * eosParams = const_cast< EquationOfState * >( parameters->get< EquationOfState >() );
    eosParams->m_equationsOfStateNames.emplace_back( eosName );
    eosParams->m_equationsOfStateNames.emplace_back( eosName );
    auto * cv = const_cast< CriticalVolume * >( parameters->get< CriticalVolume >() );
    cv->m_componentCriticalVolume.resize( n );
    TestFluid< n >::populateArray( cv->m_componentCriticalVolume, fluid->criticalVolume );
    NegativeTwoPhaseFlashModel model( "Flash", fluid->getComponentProperties(), *parameters, types );
    auto const flash = model.createKernelWrapper();
    constitutive::compositional::FlashData data;
    data.liquidEos = eos;
    data.vapourEos = eos;
    stackArray2d< real64, n > k( 1, n );
    k.zero();
    constexpr real64 denorm = std::numeric_limits< real64 >::denorm_min();
    for( real64 const trace : { 0.0, 2.0 * denorm, 1e-14, 1e-10, 2e-10, 1e-14, 0.0 } )
    {
      SCOPED_TRACE( trace );
      stackArray1d< real64, n > z( n );
      TestFluid< n >::populateArray( z, Feed< n >{ 0.5 - 1.5 * trace, 0.5, trace, 0.5 * trace } );
      StackArray< real64, 3, 2, multifluid::LAYOUT_PHASE > fraction( 1, 1, 2 );
      StackArray< real64, 4, 2*nd, multifluid::LAYOUT_PHASE_DC > df( 1, 1, 2, nd );
      StackArray< real64, 4, 2*n, multifluid::LAYOUT_PHASE_DC > comp( 1, 1, 2, n );
      StackArray< real64, 5, 2*n *nd, multifluid::LAYOUT_PHASE_COMP_DC > dc( 1, 1, 2, n, nd );
      flash.compute( properties, pressure, temperature, z.toSliceConst(), k.toSlice(),
                     NegativeTwoPhaseFlashModelUpdate::PhaseProp::SliceType( fraction[0][0], df[0][0] ),
                     NegativeTwoPhaseFlashModelUpdate::PhaseComp::SliceType( comp[0][0], dc[0][0] ) );
      real64 const beta = fraction[0][0][1];
      ASSERT_GT( beta, 0.0 );
      ASSERT_LT( beta, 1.0 );
      auto const x = comp[0][0][0];
      auto const y = comp[0][0][1];
      stackArray1d< real64, n > logPhiL( n ), logPhiV( n );
      FugacityCalculator::computeLogFugacity( n, pressure, temperature, x.toSliceConst(), properties, eos, data, logPhiL.toSlice() );
      FugacityCalculator::computeLogFugacity( n, pressure, temperature, y.toSliceConst(), properties, eos, data, logPhiV.toSlice() );
      for( integer ic = 0; ic < n; ++ic )
      {
        SCOPED_TRACE( ic );
        if( z[ic] == 0.0 )
        {
          EXPECT_DOUBLE_EQ( x[ic], 0.0 );
          EXPECT_DOUBLE_EQ( y[ic], 0.0 );
        }
        else if( z[ic] < std::numeric_limits< real64 >::min() )
        {
          // Evaluate in units of the smallest representable value. The dilute phase
          // can round to zero while the enriched phase still carries the component.
          real64 const K = std::exp( logPhiL[ic] - logPhiV[ic] );
          real64 const expectedX = ( z[ic] / denorm ) / ( 1.0 - beta + beta * K );
          EXPECT_NEAR( x[ic] / denorm, expectedX, 1.0 );
          EXPECT_NEAR( y[ic] / denorm, K * expectedX, 1.0 );
          EXPECT_NEAR( ( 1.0 - beta ) * ( x[ic] / denorm ) + beta * ( y[ic] / denorm ), z[ic] / denorm, 1.0 );
        }
        else
        {
          ASSERT_GT( x[ic], 0.0 );
          ASSERT_GT( y[ic], 0.0 );
          EXPECT_NEAR( ( 1.0 - beta ) * x[ic] + beta * y[ic], z[ic], 1e-7 * z[ic] );
          EXPECT_NEAR( std::log( y[ic] / x[ic] ), logPhiL[ic] - logPhiV[ic], 1e-6 );
        }
      }
    }
  }
}

} // testing

} // geos
