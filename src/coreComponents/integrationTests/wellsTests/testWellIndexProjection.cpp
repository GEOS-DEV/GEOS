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
 * @file testWellIndexProjection.cpp
 * @brief Well index of vertical and slanted wells in box cells: Peaceman index per axis for the projections of the
 *        well length inside the cell, combined in quadrature (projection method).
 */

#include "integrationTests/fluidFlowTests/testCompFlowUtils.hpp"

#include "common/DataTypes.hpp"
#include "mainInterface/initialization.hpp"
#include "mainInterface/ProblemManager.hpp"
#include "mainInterface/GeosxState.hpp"
#include "mesh/DomainPartition.hpp"
#include "mesh/PerforationData.hpp"
#include "mesh/WellElementSubRegion.hpp"
#include "physicsSolvers/PhysicsSolverManager.hpp"
#include "physicsSolvers/multiphysics/SinglePhaseReservoirAndWells.hpp"
#include "physicsSolvers/fluidFlow/wells/WellManager.hpp"

using namespace geos;
using namespace geos::dataRepository;
using namespace geos::testing;

CommandLineOptions g_commandLineOptions;

namespace
{

// box cells of 20 x 20 x 2 m, anisotropic permeability
real64 constexpr DX = 20.0;
real64 constexpr DY = 20.0;
real64 constexpr DZ = 2.0;
real64 constexpr KX = 1.0e-13;
real64 constexpr KY = 1.0e-13;
real64 constexpr KZ = 1.0e-14;
real64 constexpr RW = 0.1;

// slanted well: 60 degrees from the vertical in the x-z plane, through the cell centre (30, 10, 13)
real64 constexpr SIN60 = 0.86602540378443864676;
real64 constexpr COS60 = 0.5;

char const * xmlInput =
  R"xml(
  <Problem>
    <Solvers gravityVector="{ 0.0, 0.0, -9.81 }">
      <SinglePhaseReservoir name="reservoirSystem"
                            flowSolverName="singlePhaseFlow"
                            wellSolverName="singlePhaseWell"
                            targetRegions="{ Region1, wellRegion1, wellRegion2 }">
        <NonlinearSolverParameters newtonMaxIter="10"/>
        <LinearSolverParameters solverType="direct"/>
      </SinglePhaseReservoir>
      <SinglePhaseFVM name="singlePhaseFlow"
                      discretization="singlePhaseTPFA"
                      targetRegions="{ Region1 }"/>
      <WellManager name="singlePhaseWell"
                   targetRegions="{ wellRegion1, wellRegion2 }">
        <SinglePhaseWell name="wellControls1"
                         control="BHP"
                         type="producer">
          <MinimumBHPConstraint name="minbhp"
                                targetBHP="1e6"
                                referenceElevation="10"/>
          <ProductionVolumeRateConstraint name="maxrate"
                                          volumeRate="1e-3"/>
        </SinglePhaseWell>
        <SinglePhaseWell name="wellControls2"
                         control="BHP"
                         type="producer">
          <MinimumBHPConstraint name="minbhp"
                                targetBHP="1e6"
                                referenceElevation="10"/>
          <ProductionVolumeRateConstraint name="maxrate"
                                          volumeRate="1e-3"/>
        </SinglePhaseWell>
      </WellManager>
    </Solvers>
    <Mesh>
      <InternalMesh name="mesh1"
                    elementTypes="{ C3D8 }"
                    xCoords="{ 0, 100 }"
                    yCoords="{ 0, 20 }"
                    zCoords="{ 0, 20 }"
                    nx="{ 5 }"
                    ny="{ 1 }"
                    nz="{ 10 }"
                    cellBlockNames="{ cb1 }">
        <InternalWell name="vertical"
                      wellRegionName="wellRegion1"
                      wellControlsName="wellControls1"
                      polylineNodeCoords="{ { 50, 10, 22 },
                                            { 50, 10, 0 } }"
                      polylineSegmentConn="{ { 0, 1 } }"
                      radius="0.1"
                      numElementsPerSegment="2">
          <Perforation name="perf1"
                       distanceFromHead="13"/>
          <Perforation name="perf2"
                       distanceFromHead="21"/>
        </InternalWell>
        <InternalWell name="slanted"
                      wellRegionName="wellRegion2"
                      wellControlsName="wellControls2"
                      polylineNodeCoords="{ { 14.411542731880104, 10, 22 },
                                            { 52.516660498395027, 10, 0 } }"
                      polylineSegmentConn="{ { 0, 1 } }"
                      radius="0.1"
                      numElementsPerSegment="2">
          <Perforation name="perf1"
                       distanceFromHead="18"/>
          <Perforation name="perf2"
                       distanceFromHead="39"/>
        </InternalWell>
      </InternalMesh>
    </Mesh>
    <NumericalMethods>
      <FiniteVolume>
        <TwoPointFluxApproximation name="singlePhaseTPFA"/>
      </FiniteVolume>
    </NumericalMethods>
    <ElementRegions>
      <CellElementRegion name="Region1"
                         cellBlocks="{ * }"
                         materialList="{ water, rock }"/>
      <WellElementRegion name="wellRegion1"
                         materialList="{ water }"/>
      <WellElementRegion name="wellRegion2"
                         materialList="{ water }"/>
    </ElementRegions>
    <Constitutive>
      <CompressibleSinglePhaseFluid name="water"
                                    defaultDensity="1000"
                                    defaultViscosity="0.001"
                                    referencePressure="0.0"
                                    referenceDensity="1000"
                                    compressibility="5e-10"
                                    referenceViscosity="0.001"
                                    viscosibility="0.0"/>
      <CompressibleSolidConstantPermeability name="rock"
                                             solidModelName="nullSolid"
                                             porosityModelName="rockPorosity"
                                             permeabilityModelName="rockPerm"/>
      <NullModel name="nullSolid"/>
      <PressurePorosity name="rockPorosity"
                        defaultReferencePorosity="0.2"
                        referencePressure="0.0"
                        compressibility="1.0e-9"/>
      <ConstantPermeability name="rockPerm"
                            permeabilityComponents="{ 1.0e-13, 1.0e-13, 1.0e-14 }"/>
    </Constitutive>
    <FieldSpecifications>
      <FieldSpecification name="initialPressure"
                          initialCondition="1"
                          setNames="{ all }"
                          objectPath="ElementRegions/Region1/cb1"
                          fieldName="pressure"
                          scale="5e6"/>
    </FieldSpecifications>
  </Problem>
  )xml";

/// Peaceman (1983) index of a well of length h along one axis, cell sizes d1, d2 and permeabilities k1, k2 across it
real64 peaceman( real64 const d1, real64 const d2, real64 const h, real64 const k1, real64 const k2 )
{
  real64 const k21 = k2 / k1;
  real64 const k12 = k1 / k2;
  real64 const rEq = 0.28 * std::sqrt( d1 * d1 * std::sqrt( k21 ) + d2 * d2 * std::sqrt( k12 ) )
                     / ( std::pow( k12, 0.25 ) + std::pow( k21, 0.25 ) );
  return 2 * M_PI * h * std::sqrt( k1 * k2 ) / std::log( rEq / RW );
}

/// Length of the line point + t * dir inside the box [lo, hi]
real64 chordInBox( real64 const (&point)[3], real64 const (&dir)[3], real64 const (&lo)[3], real64 const (&hi)[3] )
{
  real64 tMin = -1e300;
  real64 tMax = 1e300;
  for( int i = 0; i < 3; ++i )
  {
    if( std::fabs( dir[i] ) < 1e-14 )
    {
      continue;
    }
    real64 const t1 = ( lo[i] - point[i] ) / dir[i];
    real64 const t2 = ( hi[i] - point[i] ) / dir[i];
    tMin = std::max( tMin, std::min( t1, t2 ) );
    tMax = std::min( tMax, std::max( t1, t2 ) );
  }
  return tMax - tMin;
}

/// Projection-method index: Peaceman per axis for the projected chord lengths, combined in quadrature
real64 projectionIndex( real64 const chord, real64 const (&dir)[3] )
{
  real64 const hx = chord * std::fabs( dir[0] );
  real64 const hy = chord * std::fabs( dir[1] );
  real64 const hz = chord * std::fabs( dir[2] );
  real64 const wix = hx > 0 ? peaceman( DY, DZ, hx, KY, KZ ) : 0.0;
  real64 const wiy = hy > 0 ? peaceman( DX, DZ, hy, KX, KZ ) : 0.0;
  real64 const wiz = hz > 0 ? peaceman( DX, DY, hz, KX, KY ) : 0.0;
  return std::sqrt( wix * wix + wiy * wiy + wiz * wiz );
}

}

class WellIndexProjectionTest : public ::testing::Test
{
public:

  WellIndexProjectionTest():
    state( std::make_unique< CommandLineOptions >( g_commandLineOptions ) )
  {}

protected:

  void SetUp() override
  {
    setupProblemFromXML( state.getProblemManager(), xmlInput );
    solver = &state.getProblemManager().getPhysicsSolverManager().getGroup< SinglePhaseReservoirAndWells<> >( "reservoirSystem" );
    DomainPartition & domain = state.getProblemManager().getDomainPartition();
    solver->setupSystem( domain,
                         solver->getDofManager(),
                         solver->getLocalMatrix(),
                         solver->getSystemRhs(),
                         solver->getSystemSolution() );
    // the well transmissibility is computed in the first implicit step setup
    solver->implicitStepSetup( 0.0, 1.0, domain );
  }

  /// For each local perforation of the well in @p regionName: (transmissibility, chord in its cell, cell centre)
  void checkWell( string const & regionName, real64 const (&dir)[3], localIndex & numChecked )
  {
    DomainPartition & domain = state.getProblemManager().getDomainPartition();
    MeshLevel const & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();
    ElementRegionManager const & elemManager = mesh.getElemManager();
    WellElementRegion const & wellRegion = elemManager.getRegion< WellElementRegion >( regionName );
    WellElementSubRegion const & wellSubRegion =
      wellRegion.getSubRegion< WellElementSubRegion >( wellRegion.getSubRegionName() );
    PerforationData const & perfs = *wellSubRegion.getPerforationData();
    arrayView1d< real64 const > const trans = perfs.getWellTransmissibility();
    arrayView2d< real64 const > const location = perfs.getLocation();
    auto const & toElems = perfs.getMeshElements();

    for( localIndex iperf = 0; iperf < perfs.size(); ++iperf )
    {
      CellElementSubRegion const & cells =
        elemManager.getRegion( toElems.m_toElementRegion[iperf] ).getSubRegion< CellElementSubRegion >( toElems.m_toElementSubRegion[iperf] );
      localIndex const ei = toElems.m_toElementIndex[iperf];
      arrayView2d< real64 const > const center = cells.getElementCenter();
      real64 const lo[3] = { center[ei][0] - DX / 2, center[ei][1] - DY / 2, center[ei][2] - DZ / 2 };
      real64 const hi[3] = { center[ei][0] + DX / 2, center[ei][1] + DY / 2, center[ei][2] + DZ / 2 };
      real64 const point[3] = { location[iperf][0], location[iperf][1], location[iperf][2] };
      real64 const chord = chordInBox( point, dir, lo, hi );
      real64 const expected = projectionIndex( chord, dir );
      EXPECT_NEAR( trans[iperf], expected, 1e-10 * expected ) << regionName << " perforation " << iperf;
      ++numChecked;
    }
  }

  GeosxState state;
  SinglePhaseReservoirAndWells<> * solver;
};

TEST_F( WellIndexProjectionTest, verticalWellKeepsPeacemanIndex )
{
  real64 const dir[3] = { 0.0, 0.0, -1.0 };
  localIndex numChecked = 0;
  checkWell( "wellRegion1", dir, numChecked );

  // a vertical well through a box cell: the chord is the cell height, so the index is Peaceman's with h = dz
  DomainPartition & domain = state.getProblemManager().getDomainPartition();
  MeshLevel const & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();
  WellElementRegion const & wellRegion = mesh.getElemManager().getRegion< WellElementRegion >( "wellRegion1" );
  PerforationData const & perfs =
    *wellRegion.getSubRegion< WellElementSubRegion >( wellRegion.getSubRegionName() ).getPerforationData();
  for( localIndex iperf = 0; iperf < perfs.size(); ++iperf )
  {
    real64 const peacemanVertical = peaceman( DX, DY, DZ, KX, KY );
    EXPECT_NEAR( perfs.getWellTransmissibility()[iperf], peacemanVertical, 1e-10 * peacemanVertical );
  }
  EXPECT_EQ( MpiWrapper::sum( numChecked ), 2 );
}

TEST_F( WellIndexProjectionTest, slantedWellUsesProjectedLengths )
{
  real64 const dir[3] = { SIN60, 0.0, -COS60 };
  localIndex numChecked = 0;
  checkWell( "wellRegion2", dir, numChecked );
  EXPECT_EQ( MpiWrapper::sum( numChecked ), 2 );

  // the first perforation is at the centre of its cell: the chord is bounded by the top and bottom faces,
  // dz / cos(60) = 4 m, so h = 3.46 m along x and 2 m along z, far from the snapped value h = dx = 20 m
  real64 const expectedCentre = projectionIndex( DZ / COS60, dir );
  real64 const snapped = peaceman( DY, DZ, DX, KY, KZ );
  EXPECT_LT( expectedCentre, 0.5 * snapped );
}

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );
  g_commandLineOptions = *geos::basicSetup( argc, argv );
  int const result = RUN_ALL_TESTS();
  geos::basicCleanup();
  return result;
}
