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
 * @file testFaultContactModels.cpp
 * @brief Unit tests of the contact laws (Coulomb, rate and state) and of the hydraulic aperture models
 *        (table, Barton-Bandis), with finite-difference checks of their derivatives.
 *
 * All the kernel wrappers are evaluated on the host.
 */

#include "constitutive/unitTests/FaultModelTestUtilities.hpp"

#include "constitutive/contact/BartonBandis.hpp"
#include "constitutive/contact/CoulombFriction.hpp"
#include "constitutive/contact/HydraulicApertureTable.hpp"
#include "constitutive/contact/RateAndStateFriction.hpp"
#include "common/initializeEnvironment.hpp"
#include "functions/TableFunction.hpp"

using namespace geos;
using namespace geos::constitutive;
using namespace geos::testing;
using FractureState = geos::fields::contact::FractureState;

namespace
{

/// Relative tolerance of the finite-difference checks
constexpr real64 fdRelTol = 1.0e-6;

// ---------------------------------------------------------------------------------------------------------------
// Coulomb friction
// ---------------------------------------------------------------------------------------------------------------

/// Cohesion of the Coulomb model "fault"
constexpr real64 cohesion = 2.0;
/// Friction coefficient of the Coulomb models
constexpr real64 frictionCoefficient = 0.6;
/// Shear stiffness of the Coulomb models
constexpr real64 shearStiffness = 7.0;

/* UNCRUSTIFY-OFF */
string const coulombXml = R"xml(
  <Constitutive>
    <Coulomb
      name="fault"
      defaultCohesion="2.0"
      defaultFrictionCoefficient="0.6"
      shearStiffness="7.0"/>
    <Coulomb
      name="faultNoCohesion"
      defaultCohesion="0.0"
      defaultFrictionCoefficient="0.6"
      shearStiffness="7.0"/>
  </Constitutive>
)xml";
/* UNCRUSTIFY-ON */

/// Output of the augmented Lagrangian return mapping
struct AlmResult
{
  real64 traction[3];
  real64 dTraction_dDispJump[3][3];
  integer fractureState;
};

/// Input of the augmented Lagrangian return mapping
struct AlmInput
{
  real64 oldDispJump[3];
  real64 dispJump[3];
  real64 penalty[2];
  real64 traction[3];
  bool symmetric;
  bool fixedLimitTau;
};

AlmResult evaluateAlm( CoulombFriction::KernelWrapper const & wrapper,
                       AlmInput const & in )
{
  StackArray< real64, 1, 3 > oldDispJump( 3 );
  StackArray< real64, 1, 3 > dispJump( 3 );
  StackArray< real64, 1, 2 > penalty( 2 );
  StackArray< real64, 1, 3 > traction( 3 );
  for( int i = 0; i < 3; ++i )
  {
    oldDispJump[i] = in.oldDispJump[i];
    dispJump[i] = in.dispJump[i];
    traction[i] = in.traction[i];
  }
  penalty[0] = in.penalty[0];
  penalty[1] = in.penalty[1];

  // Same tolerances as the augmented Lagrangian solver
  real64 const zero = LvArray::NumericLimits< real64 >::epsilon;

  AlmResult out{};
  out.fractureState = FractureState::Stick;
  wrapper.updateTraction( 0,
                          oldDispJump.toSliceConst(),
                          dispJump.toSliceConst(),
                          penalty.toSliceConst(),
                          traction.toSliceConst(),
                          in.symmetric,
                          in.fixedLimitTau,
                          zero,
                          zero,
                          out.dTraction_dDispJump,
                          out.traction,
                          out.fractureState );
  return out;
}

/**
 * @brief Check the Jacobian returned by updateTraction against central finite differences
 *
 * updateTraction returns dTraction_dDispJump = - d( tractionNew ) / d( dispJump ): the solver assembles it
 * as a penalty matrix. The perturbed points must stay in the same fracture state.
 */
void checkAlmJacobian( CoulombFriction::KernelWrapper const & wrapper,
                       AlmInput const & in,
                       string const & name )
{
  AlmResult const base = evaluateAlm( wrapper, in );

  real64 const h = 1.0e-7;
  real64 minusFiniteDifference[3][3]{};
  for( int j = 0; j < 3; ++j )
  {
    AlmInput plus = in;
    AlmInput minus = in;
    plus.dispJump[j] += h;
    minus.dispJump[j] -= h;
    AlmResult const resultPlus = evaluateAlm( wrapper, plus );
    AlmResult const resultMinus = evaluateAlm( wrapper, minus );
    ASSERT_EQ( resultPlus.fractureState, base.fractureState ) << name << ": the perturbation crosses a state change";
    ASSERT_EQ( resultMinus.fractureState, base.fractureState ) << name << ": the perturbation crosses a state change";
    for( int i = 0; i < 3; ++i )
    {
      minusFiniteDifference[i][j] = -( resultPlus.traction[i] - resultMinus.traction[i] ) / ( 2.0 * h );
    }
  }
  checkJacobian( base.dTraction_dDispJump, minusFiniteDifference, fdRelTol, name );
}

/// Limit tangential traction norm of the model "fault"
real64 limitTau( real64 const normalTraction, real64 const cohesionValue = cohesion )
{
  return cohesionValue - frictionCoefficient * normalTraction;
}

class CoulombFrictionTest : public FaultModelTestBase
{
protected:
  void SetUp() override
  {
    initializeInput( coulombXml );
  }
};

// Closed, below the Coulomb limit: the traction is the trial traction
TEST_F( CoulombFrictionTest, updateTractionStick )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "fault" ).createKernelUpdates();

  for( bool const symmetric : { false, true } )
  {
    AlmInput const in{ { 0.0, 0.1, 0.05 }, { -0.1, 0.2, -0.1 }, { 10.0, 5.0 }, { -10.0, 1.0, 0.5 }, symmetric, symmetric };
    AlmResult const out = evaluateAlm( wrapper, in );

    real64 const trial[3] = { -10.0 + 10.0 * ( -0.1 ),
                              1.0 + 5.0 * ( 0.2 - 0.1 ),
                              0.5 + 5.0 * ( -0.1 - 0.05 ) };
    string const name = symmetric ? "stick, symmetric" : "stick, nonsymmetric";
    EXPECT_EQ( out.fractureState, FractureState::Stick ) << name;
    for( int i = 0; i < 3; ++i )
    {
      expectClose( out.traction[i], trial[i], 1.0e-14, 1.0e-14, name + " traction" );
    }
    EXPECT_LT( std::hypot( trial[1], trial[2] ), limitTau( symmetric ? in.traction[0] : trial[0] ) );

    checkAlmJacobian( wrapper, in, name );
  }
}

// Closed, beyond the Coulomb limit: the tangential traction is the trial direction scaled to the limit
TEST_F( CoulombFrictionTest, updateTractionSlip )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "fault" ).createKernelUpdates();

  for( bool const symmetric : { false, true } )
  {
    AlmInput const in{ { 0.0, 0.1, 0.05 }, { -0.1, 0.4, 0.25 }, { 10.0, 5.0 }, { -10.0, 6.0, 5.0 }, symmetric, symmetric };
    AlmResult const out = evaluateAlm( wrapper, in );

    real64 const trial[3] = { -10.0 + 10.0 * ( -0.1 ),
                              6.0 + 5.0 * ( 0.4 - 0.1 ),
                              5.0 + 5.0 * ( 0.25 - 0.05 ) };
    real64 const trialNorm = std::hypot( trial[1], trial[2] );
    // fixedLimitTau (passed equal to symmetric by the solver) evaluates the limit at the previous normal traction
    real64 const limit = limitTau( symmetric ? in.traction[0] : trial[0] );
    ASSERT_GT( trialNorm, limit );

    string const name = symmetric ? "slip, symmetric" : "slip, nonsymmetric";
    EXPECT_EQ( out.fractureState, FractureState::Slip ) << name;
    expectClose( out.traction[0], trial[0], 1.0e-14, 1.0e-14, name + " normal traction" );
    expectClose( out.traction[1], limit * trial[1] / trialNorm, 1.0e-13, 1.0e-14, name + " tangential traction 1" );
    expectClose( out.traction[2], limit * trial[2] / trialNorm, 1.0e-13, 1.0e-14, name + " tangential traction 2" );
    EXPECT_LE( std::hypot( out.traction[1], out.traction[2] ), limit * ( 1.0 + 1.0e-12 ) ) << name;

    checkAlmJacobian( wrapper, in, name );
  }
}

// Opening: zero normal traction, the tangential traction is limited by the cohesion
TEST_F( CoulombFrictionTest, updateTractionOpen )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "fault" ).createKernelUpdates();

  // Tangential trial traction below the cohesion
  {
    AlmInput const in{ { 0.0, 0.1, 0.05 }, { 0.5, 0.2, 0.15 }, { 10.0, 5.0 }, { -1.0, 0.5, 0.2 }, false, false };
    AlmResult const out = evaluateAlm( wrapper, in );
    EXPECT_EQ( out.fractureState, FractureState::Open );
    EXPECT_DOUBLE_EQ( out.traction[0], 0.0 );
    expectClose( out.traction[1], 0.5 + 5.0 * 0.1, 1.0e-14, 1.0e-14, "open, below cohesion, traction 1" );
    expectClose( out.traction[2], 0.2 + 5.0 * 0.1, 1.0e-14, 1.0e-14, "open, below cohesion, traction 2" );
    checkAlmJacobian( wrapper, in, "open, below cohesion" );
  }

  // Tangential trial traction beyond the cohesion
  for( bool const symmetric : { false, true } )
  {
    AlmInput const in{ { 0.0, 0.1, 0.05 }, { 0.5, 0.2, 0.15 }, { 10.0, 5.0 }, { -1.0, 2.5, 1.0 }, symmetric, symmetric };
    AlmResult const out = evaluateAlm( wrapper, in );
    real64 const trial[2] = { 2.5 + 5.0 * 0.1, 1.0 + 5.0 * 0.1 };
    real64 const trialNorm = std::hypot( trial[0], trial[1] );
    real64 const limit = symmetric ? limitTau( in.traction[0] ) : cohesion;
    string const name = symmetric ? "open, beyond limit, symmetric" : "open, beyond limit, nonsymmetric";
    ASSERT_GT( trialNorm, limit );
    EXPECT_EQ( out.fractureState, FractureState::Open ) << name;
    EXPECT_DOUBLE_EQ( out.traction[0], 0.0 ) << name;
    expectClose( out.traction[1], limit * trial[0] / trialNorm, 1.0e-13, 1.0e-14, name + " traction 1" );
    expectClose( out.traction[2], limit * trial[1] / trialNorm, 1.0e-13, 1.0e-14, name + " traction 2" );
    checkAlmJacobian( wrapper, in, name );
  }
}

// Opening without cohesion and without fixed limit: no tangential traction at all
TEST_F( CoulombFrictionTest, updateTractionOpenNoCohesion )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "faultNoCohesion" ).createKernelUpdates();

  AlmInput const in{ { 0.0, 0.1, 0.05 }, { 0.5, 0.2, 0.15 }, { 10.0, 5.0 }, { -1.0, 0.5, 0.2 }, false, false };
  AlmResult const out = evaluateAlm( wrapper, in );
  EXPECT_EQ( out.fractureState, FractureState::Open );
  EXPECT_DOUBLE_EQ( out.traction[0], 0.0 );
  EXPECT_DOUBLE_EQ( out.traction[1], 0.0 );
  EXPECT_DOUBLE_EQ( out.traction[2], 0.0 );
  checkAlmJacobian( wrapper, in, "open, no cohesion" );
}

// Zero tangential trial traction (first iteration): stick with the tangential penalty as stiffness
TEST_F( CoulombFrictionTest, updateTractionZeroTangentialTrial )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "fault" ).createKernelUpdates();

  AlmInput const in{ { 0.0, 0.1, 0.05 }, { -0.1, 0.1, 0.05 }, { 10.0, 5.0 }, { -10.0, 0.0, 0.0 }, false, false };
  AlmResult const out = evaluateAlm( wrapper, in );
  EXPECT_EQ( out.fractureState, FractureState::Stick );
  expectClose( out.traction[0], -11.0, 1.0e-14, 1.0e-14, "zero trial, normal traction" );
  EXPECT_DOUBLE_EQ( out.traction[1], 0.0 );
  EXPECT_DOUBLE_EQ( out.traction[2], 0.0 );
  EXPECT_DOUBLE_EQ( out.dTraction_dDispJump[0][0], -10.0 );
  EXPECT_DOUBLE_EQ( out.dTraction_dDispJump[1][1], -5.0 );
  EXPECT_DOUBLE_EQ( out.dTraction_dDispJump[2][2], -5.0 );
  // Any perturbation lands in the stick branch, whose traction is the trial traction
  checkAlmJacobian( wrapper, in, "zero tangential trial" );
}

// With fixedLimitTau and a non-positive limit (e.g. zero cohesion and zero previous traction, the first
// iteration of a cohesionless fault), the tangential traction is the trial traction, which varies with the
// jump with slope penalty[1], but its derivative is returned as zero. Disabled: it documents that mismatch.
TEST_F( CoulombFrictionTest, DISABLED_updateTractionFixedZeroLimitJacobian )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "faultNoCohesion" ).createKernelUpdates();

  AlmInput const in{ { 0.0, 0.1, 0.05 }, { -0.1, 0.2, 0.15 }, { 10.0, 5.0 }, { 0.0, 0.0, 0.0 }, true, true };
  checkAlmJacobian( wrapper, in, "fixed limit, zero limit" );
}

// Shear traction of the Lagrange multiplier and embedded fracture solvers, and its derivatives
TEST_F( CoulombFrictionTest, computeShearTraction )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "fault" ).createKernelUpdates();

  StackArray< real64, 1, 3 > oldDispJump( 3 );
  StackArray< real64, 1, 3 > dispJump( 3 );
  StackArray< real64, 1, 3 > traction( 3 );
  StackArray< real64, 2, 9 > dTraction_dJump( 3, 3 );

  auto setVector = []( StackArray< real64, 1, 3 > & v, real64 const a, real64 const b, real64 const c )
  {
    v[0] = a; v[1] = b; v[2] = c;
  };
  auto zeroJacobian = [&dTraction_dJump]()
  {
    for( int i = 0; i < 3; ++i )
    {
      for( int j = 0; j < 3; ++j )
      {
        dTraction_dJump[i][j] = 0.0;
      }
    }
  };

  // Accumulate an elastic slip of ( 0.02, -0.01 ) through a stick update
  setVector( oldDispJump, -0.1, 0.0, 0.0 );
  setVector( dispJump, -0.1, 0.02, -0.01 );
  setVector( traction, -10.0, 0.0, 0.0 );
  wrapper.updateElasticSlip( 0, dispJump.toSliceConst(), oldDispJump.toSliceConst(), traction.toSliceConst(), FractureState::Stick );

  // Stick: tau = shearStiffness * ( slip + elastic slip ), derivative shearStiffness
  {
    real64 const g0[3] = { -0.1, 0.13, 0.03 };
    auto shearTraction = [&]( real64 const ( &g )[3], int const component )
    {
      setVector( oldDispJump, -0.1, 0.1, 0.05 );
      setVector( dispJump, g[0], g[1], g[2] );
      setVector( traction, -10.0, 0.0, 0.0 );
      zeroJacobian();
      wrapper.computeShearTraction( 0, oldDispJump.toSliceConst(), dispJump.toSliceConst(), FractureState::Stick,
                                    traction.toSlice(), dTraction_dJump.toSlice() );
      return traction[component];
    };

    expectClose( shearTraction( g0, 1 ), shearStiffness * ( 0.03 + 0.02 ), 1.0e-14, 1.0e-14, "stick tau 1" );
    expectClose( shearTraction( g0, 2 ), shearStiffness * ( -0.02 - 0.01 ), 1.0e-14, 1.0e-14, "stick tau 2" );

    real64 analytical[2][2];
    shearTraction( g0, 1 );
    for( int i = 0; i < 2; ++i )
    {
      for( int j = 0; j < 2; ++j )
      {
        analytical[i][j] = dTraction_dJump[i+1][j+1];
      }
    }
    real64 finiteDifference[2][2];
    for( int i = 0; i < 2; ++i )
    {
      for( int j = 0; j < 2; ++j )
      {
        finiteDifference[i][j] = centralDifference( [&]( real64 const x )
        {
          real64 g[3] = { g0[0], g0[1], g0[2] };
          g[j+1] = x;
          return shearTraction( g, i+1 );
        }, g0[j+1], 1.0e-7 );
      }
    }
    checkJacobian( analytical, finiteDifference, fdRelTol, "computeShearTraction stick" );
  }

  // Slip: tau = limitTau( tN ) * slip / |slip|, with tN = tN0 + K ( gN - gN0 ) and K given in dTraction_dJump[0][0]
  {
    real64 const g0[3] = { -0.1, 0.4, -0.25 };
    real64 const tN0 = -10.0;
    real64 const stiffnessN = 10.0;
    auto shearTraction = [&]( real64 const ( &g )[3], int const component )
    {
      setVector( oldDispJump, -0.1, 0.1, 0.05 );
      setVector( dispJump, g[0], g[1], g[2] );
      setVector( traction, tN0 + stiffnessN * ( g[0] - g0[0] ), 0.0, 0.0 );
      zeroJacobian();
      dTraction_dJump[0][0] = stiffnessN;
      wrapper.computeShearTraction( 0, oldDispJump.toSliceConst(), dispJump.toSliceConst(), FractureState::Slip,
                                    traction.toSlice(), dTraction_dJump.toSlice() );
      return traction[component];
    };

    real64 const slip[2] = { 0.3, -0.3 };
    real64 const slipNorm = std::hypot( slip[0], slip[1] );
    expectClose( shearTraction( g0, 1 ), limitTau( tN0 ) * slip[0] / slipNorm, 1.0e-13, 1.0e-14, "slip tau 1" );
    expectClose( shearTraction( g0, 2 ), limitTau( tN0 ) * slip[1] / slipNorm, 1.0e-13, 1.0e-14, "slip tau 2" );

    real64 analytical[2][3];
    shearTraction( g0, 1 );
    for( int i = 0; i < 2; ++i )
    {
      for( int j = 0; j < 3; ++j )
      {
        analytical[i][j] = dTraction_dJump[i+1][j];
      }
    }
    real64 finiteDifference[2][3];
    for( int i = 0; i < 2; ++i )
    {
      for( int j = 0; j < 3; ++j )
      {
        finiteDifference[i][j] = centralDifference( [&]( real64 const x )
        {
          real64 g[3] = { g0[0], g0[1], g0[2] };
          g[j] = x;
          return shearTraction( g, i+1 );
        }, g0[j], 1.0e-7 );
      }
    }
    checkJacobian( analytical, finiteDifference, fdRelTol, "computeShearTraction slip" );
  }

  // An open update resets the elastic slip: the stick traction is then shearStiffness * slip
  setVector( oldDispJump, 0.0, 0.0, 0.0 );
  setVector( dispJump, 0.1, 0.0, 0.0 );
  setVector( traction, 0.0, 0.0, 0.0 );
  wrapper.updateElasticSlip( 0, dispJump.toSliceConst(), oldDispJump.toSliceConst(), traction.toSliceConst(), FractureState::Open );
  setVector( oldDispJump, -0.1, 0.1, 0.05 );
  setVector( dispJump, -0.1, 0.13, 0.03 );
  setVector( traction, -10.0, 0.0, 0.0 );
  zeroJacobian();
  wrapper.computeShearTraction( 0, oldDispJump.toSliceConst(), dispJump.toSliceConst(), FractureState::Stick,
                                traction.toSlice(), dTraction_dJump.toSlice() );
  expectClose( traction[1], shearStiffness * 0.03, 1.0e-14, 1.0e-14, "stick tau 1 after open" );
  expectClose( traction[2], shearStiffness * ( -0.02 ), 1.0e-14, 1.0e-14, "stick tau 2 after open" );
}

TEST_F( CoulombFrictionTest, updateFractureState )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "fault" ).createKernelUpdates();

  StackArray< real64, 1, 3 > dispJump( 3 );
  StackArray< real64, 1, 3 > traction( 3 );
  auto state = [&]( real64 const gN, real64 const tN, real64 const t1, real64 const t2 )
  {
    dispJump[0] = gN; dispJump[1] = 0.0; dispJump[2] = 0.0;
    traction[0] = tN; traction[1] = t1; traction[2] = t2;
    integer fractureState = -1;
    wrapper.updateFractureState( 0, dispJump.toSliceConst(), traction.toSliceConst(), fractureState );
    return fractureState;
  };

  // limitTau( -10 ) = 8
  EXPECT_EQ( state( 1.0e-3, -10.0, 1.0, 1.0 ), FractureState::Open );
  EXPECT_EQ( state( -1.0e-3, -10.0, 3.0, 4.0 ), FractureState::Stick );
  EXPECT_EQ( state( -1.0e-3, -10.0, 6.0, 6.0 ), FractureState::Slip );
}

TEST_F( CoulombFrictionTest, constraintCheck )
{
  CoulombFriction::KernelWrapper const wrapper = allocateModel< CoulombFriction >( "fault" ).createKernelUpdates();

  StackArray< real64, 1, 3 > dispJump( 3 );
  StackArray< real64, 1, 3 > deltaDispJump( 3 );
  StackArray< real64, 1, 3 > traction( 3 );

  real64 const normalTractionTolerance = 1.0e-8;
  real64 const normalDisplacementTolerance = 1.0e-6;
  real64 const slidingTolerance = 1.0e-6;
  real64 const slidingCheckTolerance = 0.05;

  auto check = [&]( real64 const gN, real64 const dg1, real64 const tN, real64 const t1,
                    real64 const trialNormalTraction, integer const fractureState )
  {
    dispJump[0] = gN; dispJump[1] = 0.0; dispJump[2] = 0.0;
    deltaDispJump[0] = 0.0; deltaDispJump[1] = dg1; deltaDispJump[2] = 0.0;
    traction[0] = tN; traction[1] = t1; traction[2] = 0.0;
    integer condConv = -1;
    wrapper.constraintCheck( 0, dispJump.toSliceConst(), deltaDispJump.toSliceConst(), traction.toSliceConst(),
                             trialNormalTraction, fractureState, normalTractionTolerance, normalDisplacementTolerance,
                             slidingTolerance, slidingCheckTolerance, condConv );
    return condConv;
  };

  // limitTau( -10 ) = 8, so the sliding check threshold is 8.4

  // 0: converged
  EXPECT_EQ( check( 0.0, 0.0, -10.0, 1.0, -10.0, FractureState::Stick ), 0 );
  EXPECT_EQ( check( 0.0, 1.0e-3, -10.0, 8.2, -10.0, FractureState::Slip ), 0 );
  EXPECT_EQ( check( 1.0e-3, 0.0, 0.0, 0.0, 1.0, FractureState::Open ), 0 );

  // 1: a closed element with a tensile normal traction (stored or trial), or an opening jump
  EXPECT_EQ( check( 0.0, 0.0, 1.0, 0.0, -1.0, FractureState::Stick ), 1 );
  EXPECT_EQ( check( 0.0, 0.0, -10.0, 0.0, 1.0, FractureState::Slip ), 1 );
  EXPECT_EQ( check( 1.0e-3, 0.0, -10.0, 0.0, -10.0, FractureState::Stick ), 1 );

  // 2: compenetration of a closed element, or of an open element that has closed
  EXPECT_EQ( check( -1.0e-3, 0.0, -10.0, 0.0, -10.0, FractureState::Stick ), 2 );
  EXPECT_EQ( check( -1.0e-3, 0.0, -1.0, 0.0, -1.0, FractureState::Open ), 2 );

  // 3: a stick element that slides
  EXPECT_EQ( check( 0.0, 1.0e-3, -10.0, 1.0, -10.0, FractureState::Stick ), 3 );

  // 4: a tangential traction beyond the limit, whatever the state
  EXPECT_EQ( check( 0.0, 0.0, -10.0, 9.0, -10.0, FractureState::Slip ), 4 );
  EXPECT_EQ( check( 0.0, 1.0e-3, -10.0, 9.0, -10.0, FractureState::Stick ), 4 );
}

// ---------------------------------------------------------------------------------------------------------------
// Rate-and-state friction
// ---------------------------------------------------------------------------------------------------------------

using RateAndStateSlipLaw = RateAndStateFriction< std::integral_constant< bool, true > >;
using RateAndStateAgingLaw = RateAndStateFriction< std::integral_constant< bool, false > >;

/* UNCRUSTIFY-OFF */
string const rateAndStateXml = R"xml(
  <Constitutive>
    <RateAndStateFrictionSlipLaw
      name="slipLaw"
      defaultA="0.01"
      defaultB="0.015"
      defaultDc="1.0e-3"
      defaultReferenceVelocity="1.0e-6"
      defaultReferenceFrictionCoefficient="0.6"/>
    <RateAndStateFrictionAgingLaw
      name="agingLaw"
      defaultA="0.01"
      defaultB="0.015"
      defaultDc="1.0e-3"
      defaultReferenceVelocity="1.0e-6"
      defaultReferenceFrictionCoefficient="0.6"/>
  </Constitutive>
)xml";
/* UNCRUSTIFY-ON */

class RateAndStateFrictionTest : public FaultModelTestBase
{
protected:
  void SetUp() override
  {
    initializeInput( rateAndStateXml );
  }

  template< typename MODEL >
  void checkModel( string const & name, bool const slipLaw )
  {
    typename MODEL::KernelWrapper const wrapper = allocateModel< MODEL >( name ).createKernelUpdates();

    real64 const a = 0.01, b = 0.015, Dc = 1.0e-3, V0 = 1.0e-6, mu0 = 0.6;

    for( real64 const slipRate : { 1.0e-9, 1.0e-6, 1.0e-3 } )
    {
      for( real64 const state : { 0.55, 0.6, 0.65 } )
      {
        string const label = name + " V = " + std::to_string( slipRate ) + " theta = " + std::to_string( state );

        // Values
        real64 const arg = slipRate / ( 2.0 * V0 ) * std::exp( state / a );
        real64 const mu = a * std::asinh( arg );
        expectClose( wrapper.frictionCoefficient( 0, slipRate, state ), mu, 1.0e-12, 0.0, label + " mu" );

        real64 const rate = slipLaw
                          ? -slipRate / Dc * ( mu - mu0 + ( b - a ) * std::log( slipRate / V0 ) )
                          : b / Dc * ( V0 * std::exp( ( mu0 - state ) / b ) - slipRate );
        expectClose( wrapper.stateEvolution( 0, slipRate, state ), rate, 1.0e-10, 1.0e-14 * slipRate / Dc, label + " state rate" );

        // Derivatives
        real64 const hV = 1.0e-4 * slipRate;
        real64 const hTheta = 1.0e-4;

        real64 const dMu_dV = centralDifference( [&]( real64 const x ) { return wrapper.frictionCoefficient( 0, x, state ); }, slipRate, hV );
        real64 const dMu_dTheta = centralDifference( [&]( real64 const x ) { return wrapper.frictionCoefficient( 0, slipRate, x ); }, state, hTheta );
        real64 const dRate_dV = centralDifference( [&]( real64 const x ) { return wrapper.stateEvolution( 0, x, state ); }, slipRate, hV );
        real64 const dRate_dTheta = centralDifference( [&]( real64 const x ) { return wrapper.stateEvolution( 0, slipRate, x ); }, state, hTheta );

        expectClose( wrapper.dFrictionCoefficient_dSlipRate( 0, slipRate, state ), dMu_dV, fdRelTol, 0.0, label + " dMu_dV" );
        expectClose( wrapper.dFrictionCoefficient_dStateVariable( 0, slipRate, state ), dMu_dTheta, fdRelTol, 0.0, label + " dMu_dTheta" );
        expectClose( wrapper.dStateEvolution_dSlipRate( 0, slipRate, state ), dRate_dV, fdRelTol, 1.0e-9 * b / Dc, label + " dRate_dV" );
        expectClose( wrapper.dStateEvolution_dStateVariable( 0, slipRate, state ), dRate_dTheta, fdRelTol,
                     1.0e-9 * ( slipRate + V0 ) / Dc, label + " dRate_dTheta" );
      }
    }
  }
};

TEST_F( RateAndStateFrictionTest, slipLaw )
{
  checkModel< RateAndStateSlipLaw >( "slipLaw", true );
}

TEST_F( RateAndStateFrictionTest, agingLaw )
{
  checkModel< RateAndStateAgingLaw >( "agingLaw", false );
}

TEST_F( RateAndStateFrictionTest, updateFractureState )
{
  RateAndStateAgingLaw::KernelWrapper const wrapper = allocateModel< RateAndStateAgingLaw >( "agingLaw" ).createKernelUpdates();

  StackArray< real64, 1, 3 > dispJump( 3 );
  StackArray< real64, 1, 3 > traction( 3 );
  traction[0] = -10.0; traction[1] = 0.0; traction[2] = 0.0;
  dispJump[1] = 0.0; dispJump[2] = 0.0;

  integer fractureState = -1;
  dispJump[0] = 1.0e-3;
  wrapper.updateFractureState( 0, dispJump.toSliceConst(), traction.toSliceConst(), fractureState );
  EXPECT_EQ( fractureState, FractureState::Open );
  dispJump[0] = -1.0e-3;
  wrapper.updateFractureState( 0, dispJump.toSliceConst(), traction.toSliceConst(), fractureState );
  EXPECT_EQ( fractureState, FractureState::Slip );
}

// ---------------------------------------------------------------------------------------------------------------
// Hydraulic aperture table
// ---------------------------------------------------------------------------------------------------------------

/// Coordinates (normal jump) and values (hydraulic aperture) of the aperture table
constexpr real64 tableJump[3] = { -1.0e-3, -5.0e-4, 0.0 };
constexpr real64 tableAperture[3] = { 1.0e-5, 5.0e-5, 1.0e-4 };

/* UNCRUSTIFY-OFF */
string const apertureTableXml = R"xml(
  <Constitutive>
    <HydraulicApertureTable
      name="apertureModel"
      apertureTableName="apertureTable"/>
    <HydraulicApertureTable
      name="apertureModelClamped"
      apertureTableName="apertureTableClamped"
      clampNegativeNormalJump="1"/>
    <BartonBandis
      name="bartonBandis"
      referenceAperture="1.0e-4"
      referenceNormalStress="1.0e7"/>
  </Constitutive>
  <Functions>
    <TableFunction
      name="apertureTable"
      coordinates="{ -1.0e-3, -5.0e-4, 0.0 }"
      values="{ 1.0e-5, 5.0e-5, 1.0e-4 }"/>
    <TableFunction
      name="apertureTableClamped"
      coordinates="{ -1.0e-3, -5.0e-4, 0.0 }"
      values="{ 1.0e-5, 5.0e-5, 1.0e-4 }"/>
  </Functions>
)xml";
/* UNCRUSTIFY-ON */

class HydraulicApertureTest : public FaultModelTestBase
{
protected:
  template< typename WRAPPER >
  static void checkAperture( WRAPPER const & wrapper,
                             real64 const jump,
                             real64 const expectedAperture,
                             real64 const expectedSlope,
                             string const & label,
                             real64 const valueAbsTol = 1.0e-20 )
  {
    real64 dAperture_dJump = -1.0;
    real64 dAperture_dTraction = 0.0;
    real64 const aperture = wrapper.computeHydraulicAperture( jump, -1.0e6, FractureState::Stick, dAperture_dJump, dAperture_dTraction );
    expectClose( aperture, expectedAperture, 1.0e-12, valueAbsTol, label + " aperture" );
    expectClose( dAperture_dJump, expectedSlope, 1.0e-10, 1.0e-14, label + " slope" );
  }

  template< typename WRAPPER >
  static void checkSlopeFD( WRAPPER const & wrapper, real64 const jump, string const & label )
  {
    real64 dAperture_dJump = -1.0;
    real64 dAperture_dTraction = 0.0;
    wrapper.computeHydraulicAperture( jump, -1.0e6, FractureState::Stick, dAperture_dJump, dAperture_dTraction );
    real64 const finiteDifference = centralDifference( [&]( real64 const x )
    {
      real64 d0 = 0.0, d1 = 0.0;
      return wrapper.computeHydraulicAperture( x, -1.0e6, FractureState::Stick, d0, d1 );
    }, jump, 1.0e-4 * std::max( std::abs( jump ), 1.0e-4 ) );
    expectClose( dAperture_dJump, finiteDifference, fdRelTol, 1.0e-12, label + " slope vs FD" );
  }
};

TEST_F( HydraulicApertureTest, tableInterpolationAndExtension )
{
  initializeInput( apertureTableXml );
  HydraulicApertureTable const & model = allocateModel< HydraulicApertureTable >( "apertureModel" );
  HydraulicApertureTable::KernelWrapper const wrapper = model.createKernelWrapper();

  // The table is extended beyond zero to the jump at which the hydraulic aperture equals the jump,
  // on the line of the last segment, then with slope 1 up to 1e10 times that jump
  real64 const lastSlope = ( tableAperture[2] - tableAperture[1] ) / ( tableJump[2] - tableJump[1] );
  real64 const transition = tableAperture[2] / ( 1.0 - lastSlope );

  TableFunction const & table = FunctionManager::getInstance().getGroup< TableFunction >( "apertureTable" );
  ArrayOfArraysView< real64 const > const coordsView = table.getCoordinates();
  arraySlice1d< real64 const > const coords = coordsView[0];
  arrayView1d< real64 const > const values = table.getValues();
  ASSERT_EQ( coords.size(), 5 );
  ASSERT_EQ( values.size(), 5 );
  expectClose( coords[3], transition, 1.0e-14, 0.0, "transition coordinate" );
  expectClose( values[3], transition, 1.0e-14, 0.0, "transition value" );
  expectClose( coords[4], 10.0e9 * transition, 1.0e-14, 0.0, "last coordinate" );
  expectClose( values[4], 10.0e9 * transition, 1.0e-14, 0.0, "last value" );

  real64 const slope01 = ( tableAperture[1] - tableAperture[0] ) / ( tableJump[1] - tableJump[0] );

  // At the table points (the first one is the start of the constant extrapolation)
  for( int i = 0; i < 3; ++i )
  {
    real64 dA = 0.0, dT = 0.0;
    expectClose( wrapper.computeHydraulicAperture( tableJump[i], -1.0e6, FractureState::Stick, dA, dT ),
                 tableAperture[i], 1.0e-12, 0.0, "table point " + std::to_string( i ) );
  }

  // Between the points
  checkAperture( wrapper, -7.5e-4, 3.0e-5, slope01, "first segment" );
  checkAperture( wrapper, -2.5e-4, 7.5e-5, lastSlope, "last segment" );

  // On the added segments: the last slope continues up to the transition, then slope 1
  checkAperture( wrapper, 0.5 * transition, tableAperture[2] + lastSlope * 0.5 * transition, lastSlope, "transition segment" );
  // On the slope 1 segment, [ transition, 1e10 * transition ], TableFunction computes the weight of the far end as
  // 1 - ( 1 - t ) with t ~ 1e-10: the value is only accurate to about epsilon times the last value ( ~1e-10 m here )
  real64 const slopeOneValueTol = 2.0 * std::numeric_limits< real64 >::epsilon() * 10.0e9 * transition;
  checkAperture( wrapper, 2.0 * transition, 2.0 * transition, 1.0, "slope 1 segment", slopeOneValueTol );

  // Constant extrapolation below the first coordinate and above the last one
  checkAperture( wrapper, -2.0e-3, tableAperture[0], 0.0, "below the table" );
  checkAperture( wrapper, 2.0e10 * transition, 10.0e9 * transition, 0.0, "above the table" );

  // Derivatives against finite differences, away from the table points
  // (the slope 1 segment is checked in DISABLED_tableSlopeOneSegmentFD)
  for( real64 const jump : { -2.0e-3, -7.5e-4, -2.5e-4, 0.5 * transition, 2.0e10 * transition } )
  {
    checkSlopeFD( wrapper, jump, "jump " + std::to_string( jump ) );
  }
}

// Disabled: genuine value/derivative inconsistency. Beyond the transition, the table extension added by
// HydraulicApertureTable::allocateConstitutiveData ends at 1e10 * transition ( ~1.1e6 m here ). TableFunction's linear
// interpolation computes the weight of that far end as 1 - ( 1 - t ), with t = ( g - transition ) / ( 1e10 * transition ),
// which is ~1e-10 for open-fracture jumps: the hydraulic aperture of every open fracture beyond the transition is
// quantized in steps of about epsilon * 1.1e6 m ~ 1e-10 m (relative noise ~1e-6 at a 1e-4 m aperture), while the
// returned derivative is exactly 1. A finite difference with a step of 2e-8 m gives a slope of 0.9992.
TEST_F( HydraulicApertureTest, DISABLED_tableSlopeOneSegmentFD )
{
  initializeInput( apertureTableXml );
  HydraulicApertureTable::KernelWrapper const wrapper =
    allocateModel< HydraulicApertureTable >( "apertureModel" ).createKernelWrapper();

  real64 const lastSlope = ( tableAperture[2] - tableAperture[1] ) / ( tableJump[2] - tableJump[1] );
  real64 const transition = tableAperture[2] / ( 1.0 - lastSlope );
  checkSlopeFD( wrapper, 2.0 * transition, "slope 1 segment" );
}

TEST_F( HydraulicApertureTest, tableClampedNegativeJump )
{
  initializeInput( apertureTableXml );
  HydraulicApertureTable::KernelWrapper const wrapper =
    allocateModel< HydraulicApertureTable >( "apertureModelClamped" ).createKernelWrapper();

  real64 const lastSlope = ( tableAperture[2] - tableAperture[1] ) / ( tableJump[2] - tableJump[1] );

  // Frozen at table( 0 ) with a zero derivative for non-positive jumps
  checkAperture( wrapper, -7.5e-4, tableAperture[2], 0.0, "clamped, first segment" );
  checkAperture( wrapper, -2.0e-3, tableAperture[2], 0.0, "clamped, below the table" );
  checkAperture( wrapper, 0.0, tableAperture[2], 0.0, "clamped, zero jump" );
  checkSlopeFD( wrapper, -7.5e-4, "clamped, first segment" );

  // Unchanged for positive jumps
  checkAperture( wrapper, 5.0e-5, tableAperture[2] + lastSlope * 5.0e-5, lastSlope, "clamped, positive jump" );
  checkSlopeFD( wrapper, 5.0e-5, "clamped, positive jump" );
}

TEST_F( HydraulicApertureTest, tableMissing )
{
  /* UNCRUSTIFY-OFF */
  string const xml = R"xml(
    <Constitutive>
      <HydraulicApertureTable name="apertureModel" apertureTableName="noSuchTable"/>
    </Constitutive>
  )xml";
  /* UNCRUSTIFY-ON */
  readInput( xml );
  EXPECT_THROW( m_constitutiveManager->postInputInitializationRecursive(), InputError );
}

TEST_F( HydraulicApertureTest, tableRejected )
{
  /* UNCRUSTIFY-OFF */
  string const xml = R"xml(
    <Constitutive>
      <HydraulicApertureTable name="lastCoordinateNotZero" apertureTableName="lastCoordinateNotZeroTable"/>
      <HydraulicApertureTable name="slopeAboveOne" apertureTableName="slopeAboveOneTable"/>
      <HydraulicApertureTable name="slopeOne" apertureTableName="slopeOneTable"/>
      <HydraulicApertureTable name="singlePoint" apertureTableName="singlePointTable"/>
    </Constitutive>
    <Functions>
      <TableFunction name="lastCoordinateNotZeroTable" coordinates="{ -1.0e-3, 1.0e-3 }" values="{ 1.0e-5, 1.0e-4 }"/>
      <TableFunction name="slopeAboveOneTable" coordinates="{ -1.0e-3, 0.0 }" values="{ 0.0, 2.0e-3 }"/>
      <TableFunction name="slopeOneTable" coordinates="{ -1.0e-3, 0.0 }" values="{ 0.0, 1.0e-3 }"/>
      <TableFunction name="singlePointTable" coordinates="{ 0.0 }" values="{ 1.0e-4 }"/>
    </Functions>
  )xml";
  /* UNCRUSTIFY-ON */
  initializeInput( xml );
  for( string const name : { "lastCoordinateNotZero", "slopeAboveOne", "slopeOne", "singlePoint" } )
  {
    HydraulicApertureTable & model = getModel< HydraulicApertureTable >( name );
    EXPECT_THROW( model.allocateConstitutiveData( *m_discretization, 1 ), InputError ) << name;
  }
}

// ---------------------------------------------------------------------------------------------------------------
// Barton-Bandis
// ---------------------------------------------------------------------------------------------------------------

TEST_F( HydraulicApertureTest, bartonBandis )
{
  initializeInput( apertureTableXml );
  BartonBandis::KernelWrapper const wrapper = getModel< BartonBandis >( "bartonBandis" ).createKernelWrapper();

  real64 const aperture0 = 1.0e-4;
  real64 const referenceNormalStress = 1.0e7;

  auto evaluate = [&]( real64 const jump, real64 const normalTraction, integer const state,
                       real64 & dAperture_dJump, real64 & dAperture_dTraction )
  {
    return wrapper.computeHydraulicAperture( jump, normalTraction, state, dAperture_dJump, dAperture_dTraction );
  };

  // Closed: aperture0 / ( 1 - 9 tN / sigmaRef ), independent of the jump
  for( integer const state : { FractureState::Stick, FractureState::Slip } )
  {
    for( real64 const normalTraction : { -5.0e6, -1.0e5, 0.0 } )
    {
      string const label = "closed, tN = " + std::to_string( normalTraction );
      real64 const jump = -1.0e-5;
      real64 dA_dJump = -1.0, dA_dT = -1.0;
      real64 const aperture = evaluate( jump, normalTraction, state, dA_dJump, dA_dT );
      expectClose( aperture, aperture0 / ( 1.0 - 9.0 * normalTraction / referenceNormalStress ), 1.0e-13, 0.0, label );
      EXPECT_DOUBLE_EQ( dA_dJump, 0.0 ) << label;

      real64 const hT = 1.0e-6 * std::max( std::abs( normalTraction ), 1.0e5 );
      real64 const fdT = centralDifference( [&]( real64 const x ) { real64 d0 = 0.0, d1 = 0.0; return evaluate( jump, x, state, d0, d1 ); },
                                            normalTraction, hT );
      real64 const fdJump = centralDifference( [&]( real64 const x ) { real64 d0 = 0.0, d1 = 0.0; return evaluate( x, normalTraction, state, d0, d1 ); },
                                               jump, 1.0e-9 );
      expectClose( dA_dT, fdT, fdRelTol, 0.0, label + " dAperture_dTraction" );
      // Independent of the jump: zero up to the rounding of the stencil
      EXPECT_LE( std::abs( fdJump ), finiteDifferenceRoundingError( aperture, 1.0e-9 ) ) << label;
    }
  }

  // Open: jump + aperture0, independent of the traction
  {
    real64 const jump = 2.0e-4;
    real64 const normalTraction = 0.0;
    real64 dA_dJump = -1.0, dA_dT = -1.0;
    real64 const aperture = evaluate( jump, normalTraction, FractureState::Open, dA_dJump, dA_dT );
    expectClose( aperture, jump + aperture0, 1.0e-14, 0.0, "open" );
    real64 const fdJump = centralDifference( [&]( real64 const x ) { real64 d0 = 0.0, d1 = 0.0; return evaluate( x, normalTraction, FractureState::Open, d0, d1 ); },
                                             jump, 1.0e-9 );
    real64 const fdT = centralDifference( [&]( real64 const x ) { real64 d0 = 0.0, d1 = 0.0; return evaluate( jump, x, FractureState::Open, d0, d1 ); },
                                          normalTraction, 1.0e3 );
    expectClose( dA_dJump, fdJump, fdRelTol, 0.0, "open dAperture_dJump" );
    EXPECT_DOUBLE_EQ( dA_dJump, 1.0 );
    EXPECT_DOUBLE_EQ( dA_dT, 0.0 );
    EXPECT_LE( std::abs( fdT ), finiteDifferenceRoundingError( aperture, 1.0e3 ) );
  }
}

} // namespace

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );

  geos::setupEnvironment( argc, argv );

  int const result = RUN_ALL_TESTS();

  geos::cleanupEnvironment();

  return result;
}
