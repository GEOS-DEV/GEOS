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
 * @file testFracturePermeability.cpp
 * @brief Unit tests of the fracture permeability models (slip dependent, Willis-Richards, exponential decay,
 *        parallel plates), with finite-difference checks of their derivatives.
 *
 * All the kernel wrappers are evaluated on the host.
 */

#include "constitutive/unitTests/FaultModelTestUtilities.hpp"

#include "constitutive/contact/BartonBandis.hpp"
#include "constitutive/permeability/ExponentialDecayPermeability.hpp"
#include "constitutive/permeability/ParallelPlatesPermeability.hpp"
#include "constitutive/permeability/SlipDependentPermeability.hpp"
#include "constitutive/permeability/WillisRichardsPermeability.hpp"
#include "common/initializeEnvironment.hpp"

using namespace geos;
using namespace geos::constitutive;
using namespace geos::testing;
using FractureState = geos::fields::contact::FractureState;

namespace
{

/// Relative tolerance of the finite-difference checks
constexpr real64 fdRelTol = 1.0e-6;

/* UNCRUSTIFY-OFF */
string const permeabilityXml = R"xml(
  <Constitutive>
    <SlipDependentPermeability
      name="slipDependent"
      shearDispThreshold="1.0e-3"
      maxPermMultiplier="100.0"
      initialPermeability="{ 1.0e-12, 1.0e-12, 2.0e-12 }"/>
    <WillisRichardsPermeability
      name="willisRichards"
      maxFracAperture="1.0e-4"
      dilationCoefficient="0.05"
      refClosureStress="1.0e7"/>
    <ExponentialDecayPermeability
      name="exponentialDecay"
      empiricalConstant="1.0e-7"
      initialPermeability="{ 1.0e-12, 2.0e-12, 3.0e-12 }"/>
    <ParallelPlatesPermeability
      name="parallelPlates"/>
    <ParallelPlatesPermeability
      name="parallelPlatesTransversal"
      transversalPermeability="1.0e-15"/>
    <BartonBandis
      name="bartonBandis"
      referenceAperture="1.0e-4"
      referenceNormalStress="1.0e7"/>
  </Constitutive>
)xml";
/* UNCRUSTIFY-ON */

/// Permeability and its derivatives
struct PermResult
{
  real64 perm[3];
  real64 dPerm_dDispJump[3][3];
  real64 dPerm_dTraction[3][3];
};

/// Copy the outputs of a compute call into a PermResult
struct PermOutput
{
  PermOutput()
    : perm( 3 ),
    dPerm_dDispJump( 3, 3 ),
    dPerm_dTraction( 3, 3 )
  {
    for( int i = 0; i < 3; ++i )
    {
      perm[i] = -1.0;
      for( int j = 0; j < 3; ++j )
      {
        dPerm_dDispJump[i][j] = -1.0;
        dPerm_dTraction[i][j] = -1.0;
      }
    }
  }

  PermResult result() const
  {
    PermResult r{};
    for( int i = 0; i < 3; ++i )
    {
      r.perm[i] = perm[i];
      for( int j = 0; j < 3; ++j )
      {
        r.dPerm_dDispJump[i][j] = dPerm_dDispJump[i][j];
        r.dPerm_dTraction[i][j] = dPerm_dTraction[i][j];
      }
    }
    return r;
  }

  StackArray< real64, 1, 3 > perm;
  StackArray< real64, 2, 9 > dPerm_dDispJump;
  StackArray< real64, 2, 9 > dPerm_dTraction;
};

/**
 * @brief Check the derivatives of the permeability w.r.t. the displacement jump (and the traction if requested)
 *        against fourth-order central finite differences
 * @param evaluate function ( dispJump, traction ) -> PermResult
 */
template< typename EVAL >
void checkPermDerivatives( EVAL && evaluate,
                           real64 const ( &dispJump )[3],
                           real64 const ( &traction )[3],
                           real64 const hJump,
                           real64 const hTraction,
                           bool const checkTraction,
                           string const & label )
{
  PermResult const base = evaluate( dispJump, traction );

  real64 fdJump[3][3]{};
  real64 fdTraction[3][3]{};
  for( int i = 0; i < 3; ++i )
  {
    for( int j = 0; j < 3; ++j )
    {
      fdJump[i][j] = centralDifference( [&]( real64 const x )
      {
        real64 g[3] = { dispJump[0], dispJump[1], dispJump[2] };
        g[j] = x;
        return evaluate( g, traction ).perm[i];
      }, dispJump[j], hJump );
      fdTraction[i][j] = centralDifference( [&]( real64 const x )
      {
        real64 t[3] = { traction[0], traction[1], traction[2] };
        t[j] = x;
        return evaluate( dispJump, t ).perm[i];
      }, traction[j], hTraction );
    }
  }
  // Absolute floor for the matrices that are zero (e.g. at zero shear): the finite differences of a constant
  // permeability are a few ulps of it divided by the step, not exactly zero
  real64 maxPerm = 0.0;
  for( int i = 0; i < 3; ++i )
  {
    maxPerm = std::max( maxPerm, std::abs( base.perm[i] ) );
  }
  checkJacobian( base.dPerm_dDispJump, fdJump, fdRelTol, label + " dPerm_dDispJump",
                 finiteDifferenceRoundingError( maxPerm, hJump ) );
  if( checkTraction )
  {
    checkJacobian( base.dPerm_dTraction, fdTraction, fdRelTol, label + " dPerm_dTraction",
                   finiteDifferenceRoundingError( maxPerm, hTraction ) );
  }
}

class FracturePermeabilityTest : public FaultModelTestBase
{
protected:
  void SetUp() override
  {
    initializeInput( permeabilityXml );
  }
};

TEST_F( FracturePermeabilityTest, slipDependent )
{
  SlipDependentPermeability & model = allocateModel< SlipDependentPermeability >( "slipDependent" );
  SlipDependentPermeability::KernelWrapper const wrapper = model.createKernelWrapper();
  R1Tensor const initialPermeability = model.getReference< R1Tensor >( "initialPermeability" );

  real64 const shearDispThreshold = 1.0e-3;
  real64 const maxPermMultiplier = 100.0;

  auto evaluate = [&]( real64 const ( &dispJump )[3], real64 const ( &traction )[3] )
  {
    GEOS_UNUSED_VAR( traction );
    PermOutput out;
    wrapper.compute( dispJump, initialPermeability, out.perm.toSlice(), out.dPerm_dDispJump.toSlice() );
    return out.result();
  };

  real64 const traction[3] = { -5.0e6, 0.0, 0.0 };
  for( real64 const shear : { 0.0, 1.0e-4, 3.6e-4, 1.5e-3 } )
  {
    // Shear jump in an oblique direction, with a small normal jump
    real64 const dispJump[3] = { -1.0e-5, 0.6 * shear, -0.8 * shear };
    string const label = "slip dependent, shear = " + std::to_string( shear );

    PermResult const r = evaluate( dispJump, traction );
    real64 const multiplier = ( maxPermMultiplier - 1.0 ) * std::tanh( 3.0 * shear / shearDispThreshold ) + 1.0;
    for( int i = 0; i < 3; ++i )
    {
      expectClose( r.perm[i], multiplier * initialPermeability[i], 1.0e-13, 0.0, label + " permeability" );
    }

    // At zero shear the derivative is zero (the central finite difference of the norm is zero too)
    checkPermDerivatives( evaluate, dispJump, traction, 1.0e-8, 1.0e3, false, label );
  }
}

TEST_F( FracturePermeabilityTest, willisRichards )
{
  WillisRichardsPermeability::KernelWrapper const wrapper =
    allocateModel< WillisRichardsPermeability >( "willisRichards" ).createKernelWrapper();

  real64 const maxFracAperture = 1.0e-4;
  real64 const dilationCoefficient = 0.05;
  real64 const refClosureStress = 1.0e7;

  auto evaluate = [&]( real64 const ( &dispJump )[3], real64 const ( &traction )[3] )
  {
    PermOutput out;
    wrapper.compute( dispJump, traction, out.perm.toSlice(), out.dPerm_dDispJump.toSlice(), out.dPerm_dTraction.toSlice() );
    return out.result();
  };

  for( real64 const normalTraction : { -5.0e6, -1.0e5, 0.0 } )
  {
    for( real64 const shear : { 0.0, 5.0e-4 } )
    {
      real64 const dispJump[3] = { -1.0e-5, 0.6 * shear, -0.8 * shear };
      real64 const traction[3] = { normalTraction, 1.0e5, -2.0e5 };
      string const label = "Willis-Richards, tN = " + std::to_string( normalTraction ) + ", shear = " + std::to_string( shear );

      PermResult const r = evaluate( dispJump, traction );
      real64 const aperture = ( maxFracAperture + dilationCoefficient * shear ) / ( 1.0 - 9.0 * normalTraction / refClosureStress );
      for( int i = 0; i < 3; ++i )
      {
        expectClose( r.perm[i], aperture * aperture / 12.0, 1.0e-13, 0.0, label + " permeability" );
      }

      checkPermDerivatives( evaluate, dispJump, traction, 1.0e-8, 1.0e3, true, label );
    }
  }
}

TEST_F( FracturePermeabilityTest, exponentialDecay )
{
  ExponentialDecayPermeability & model = allocateModel< ExponentialDecayPermeability >( "exponentialDecay" );
  ExponentialDecayPermeability::KernelWrapper const wrapper = model.createKernelWrapper();
  R1Tensor const initialPermeability = model.getReference< R1Tensor >( "initialPermeability" );

  real64 const empiricalConstant = 1.0e-7;

  auto evaluate = [&]( real64 const ( &dispJump )[3], real64 const ( &traction )[3] )
  {
    GEOS_UNUSED_VAR( dispJump );
    PermOutput out;
    wrapper.compute( traction, initialPermeability, out.perm.toSlice(), out.dPerm_dTraction.toSlice(), out.dPerm_dDispJump.toSlice() );
    return out.result();
  };

  for( real64 const normalTraction : { -5.0e6, 0.0, 1.0e6 } )
  {
    real64 const dispJump[3] = { -1.0e-5, 3.0e-4, -4.0e-4 };
    real64 const traction[3] = { normalTraction, 1.0e5, -2.0e5 };
    string const label = "exponential decay, tN = " + std::to_string( normalTraction );

    PermResult const r = evaluate( dispJump, traction );
    for( int i = 0; i < 3; ++i )
    {
      expectClose( r.perm[i], initialPermeability[i] * std::exp( empiricalConstant * normalTraction ), 1.0e-13, 0.0, label + " permeability" );
    }

    checkPermDerivatives( evaluate, dispJump, traction, 1.0e-8, 1.0e3, true, label );
  }
}

TEST_F( FracturePermeabilityTest, parallelPlates )
{
  // The hydraulic aperture comes from the Barton-Bandis model, to check the chain rule through it
  BartonBandis::KernelWrapper const apertureWrapper = getModel< BartonBandis >( "bartonBandis" ).createKernelWrapper();
  real64 const aperture0 = 1.0e-4;

  for( string const modelName : { "parallelPlates", "parallelPlatesTransversal" } )
  {
    bool const transversal = ( modelName == "parallelPlatesTransversal" );
    ParallelPlatesPermeability::KernelWrapper const wrapper =
      allocateModel< ParallelPlatesPermeability >( modelName ).createKernelWrapper();

    for( integer const fractureState : { FractureState::Open, FractureState::Stick } )
    {
      auto evaluate = [&]( real64 const ( &dispJump )[3], real64 const ( &traction )[3] )
      {
        real64 dAperture_dJump = 0.0;
        real64 dAperture_dTraction = 0.0;
        real64 const hydraulicAperture = apertureWrapper.computeHydraulicAperture( dispJump[0], traction[0], fractureState,
                                                                                   dAperture_dJump, dAperture_dTraction );
        PermOutput out;
        wrapper.compute( hydraulicAperture, hydraulicAperture, dAperture_dJump, out.perm.toSlice(), out.dPerm_dDispJump.toSlice() );
        PermResult r = out.result();
        if( transversal )
        {
          // The third component is not updated: it keeps the value set before the call
          EXPECT_DOUBLE_EQ( r.perm[2], -1.0 );
          for( int j = 0; j < 3; ++j )
          {
            EXPECT_DOUBLE_EQ( r.dPerm_dDispJump[2][j], -1.0 );
          }
          // Remove the untouched row from the comparison
          r.perm[2] = 0.0;
          for( int j = 0; j < 3; ++j )
          {
            r.dPerm_dDispJump[2][j] = 0.0;
          }
        }
        return r;
      };

      bool const open = ( fractureState == FractureState::Open );
      real64 const dispJump[3] = { open ? 2.0e-4 : -1.0e-5, 3.0e-4, -4.0e-4 };
      real64 const traction[3] = { open ? 0.0 : -5.0e6, 1.0e5, -2.0e5 };
      string const label = modelName + ( open ? ", open" : ", closed" );

      PermResult const r = evaluate( dispJump, traction );
      real64 const hydraulicAperture = open ? dispJump[0] + aperture0 : aperture0 / ( 1.0 - 9.0 * traction[0] / 1.0e7 );
      for( int i = 0; i < ( transversal ? 2 : 3 ); ++i )
      {
        expectClose( r.perm[i], hydraulicAperture * hydraulicAperture / 12.0, 1.0e-13, 0.0, label + " permeability" );
      }

      // dPerm_dDispJump only: the dependence on the traction through the closed aperture is not returned
      checkPermDerivatives( evaluate, dispJump, traction, 1.0e-8, 1.0e3, false, label );
    }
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
