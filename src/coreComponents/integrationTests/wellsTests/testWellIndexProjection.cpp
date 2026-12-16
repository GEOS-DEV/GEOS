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
 * @brief Well index with the projection method: the length of the well line inside the perforated cell (the chord,
 *        bounded by the planes of the cell faces) is projected on x, y and z, each projection gets the Peaceman index
 *        of that axis, and the three are combined in quadrature. The tests compute the expected chord independently
 *        (box slabs, dipping planes, tetrahedron faces) and compare the index GEOS stores with the formula.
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

#include "tests/meshDirName.hpp"

#include <functional>

using namespace geos;
using namespace geos::dataRepository;
using namespace geos::testing;

CommandLineOptions g_commandLineOptions;

namespace
{

// box cells of 20 x 20 x 2 m
real64 constexpr DX = 20.0;
real64 constexpr DY = 20.0;
real64 constexpr DZ = 2.0;
real64 constexpr RW = 0.1;
real64 constexpr SIN60 = 0.86602540378443864676;
real64 constexpr COS60 = 0.5;
real64 constexpr DIP = 0.2;     // slope of the layers of the sheared mesh: z' = z + DIP x

struct Perm
{
  real64 kx, ky, kz;
};

string const internalMesh( string const & elementType )
{
  return GEOS_FMT(
    R"xml(
      <InternalMesh name="mesh1"
                    elementTypes="{{ {} }}"
                    xCoords="{{ 0, 100 }}"
                    yCoords="{{ 0, 100 }}"
                    zCoords="{{ 0, 20 }}"
                    nx="{{ 5 }}"
                    ny="{{ 5 }}"
                    nz="{{ 10 }}"
                    cellBlockNames="{{ cb1 }}">)xml",
    elementType );
}

string const shearedMesh()
{
  return GEOS_FMT( R"xml(
      <VTKMesh name="mesh1"
               file="{}">)xml", testMeshDir + "/sheared_hex_layers.vtk" );
}

/// Straight well from head to tail, two elements, perforations at the given distances from the head
string const well( string const & name, int const iwell,
                   real64 const (&head)[3], real64 const (&tail)[3], real64 const d1, real64 const d2 )
{
  return GEOS_FMT(
    R"xml(
        <InternalWell name="{}"
                      wellRegionName="wellRegion{}"
                      wellControlsName="wellControls{}"
                      polylineNodeCoords="{{ {{ {:.15g}, {:.15g}, {:.15g} }}, {{ {:.15g}, {:.15g}, {:.15g} }} }}"
                      polylineSegmentConn="{{ {{ 0, 1 }} }}"
                      radius="0.1"
                      numElementsPerSegment="2">
          <Perforation name="perf1"
                       distanceFromHead="{:.15g}"/>
          <Perforation name="perf2"
                       distanceFromHead="{:.15g}"/>
        </InternalWell>)xml",
    name, iwell, iwell, head[0], head[1], head[2], tail[0], tail[1], tail[2], d1,
    d2 );
}

/// Horizontal well from head to tail, below a vertical top segment of length STUB (GEOS needs a non-horizontal
/// top segment); the perforation distances are measured from the head of the horizontal part
string const horizontalWell( string const & name, int const iwell,
                             real64 const (&head)[3], real64 const (&tail)[3], real64 const d1, real64 const d2 )
{
  real64 constexpr STUB = 1.0;
  return GEOS_FMT(
    R"xml(
        <InternalWell name="{}"
                      wellRegionName="wellRegion{}"
                      wellControlsName="wellControls{}"
                      polylineNodeCoords="{{ {{ {:.15g}, {:.15g}, {:.15g} }}, {{ {:.15g}, {:.15g}, {:.15g} }}, {{ {:.15g}, {:.15g}, {:.15g} }} }}"
                      polylineSegmentConn="{{ {{ 0, 1 }}, {{ 1, 2 }} }}"
                      radius="0.1"
                      numElementsPerSegment="2">
          <Perforation name="perf1"
                       distanceFromHead="{:.15g}"/>
          <Perforation name="perf2"
                       distanceFromHead="{:.15g}"/>
        </InternalWell>)xml",
    name, iwell, iwell, head[0], head[1], head[2] + STUB, head[0], head[1], head[2], tail[0], tail[1], tail[2],
    d1 + STUB,
    d2 + STUB );
}

string const problem( string const & meshOpen, string const & meshClose, string const & wells, Perm const & k )
{
  string const controls =
    R"xml(
          <MinimumBHPConstraint name="minbhp"
                                targetBHP="1e6"
                                referenceElevation="10"/>
          <ProductionVolumeRateConstraint name="maxrate"
                                          volumeRate="1e-3"/>)xml";
  return GEOS_FMT(
    R"xml(
  <Problem>
    <Solvers gravityVector="{{ 0.0, 0.0, -9.81 }}">
      <SinglePhaseReservoir name="reservoirSystem"
                            flowSolverName="singlePhaseFlow"
                            wellSolverName="singlePhaseWell"
                            targetRegions="{{ Region1, wellRegion1, wellRegion2 }}">
        <NonlinearSolverParameters newtonMaxIter="10"/>
        <LinearSolverParameters solverType="direct"/>
      </SinglePhaseReservoir>
      <SinglePhaseFVM name="singlePhaseFlow"
                      discretization="singlePhaseTPFA"
                      targetRegions="{{ Region1 }}"/>
      <WellManager name="singlePhaseWell"
                   targetRegions="{{ wellRegion1, wellRegion2 }}">
        <SinglePhaseWell name="wellControls1"
                         control="BHP"
                         type="producer">{}
        </SinglePhaseWell>
        <SinglePhaseWell name="wellControls2"
                         control="BHP"
                         type="producer">{}
        </SinglePhaseWell>
      </WellManager>
    </Solvers>
    <Mesh>{}{}
      {}
    </Mesh>
    <NumericalMethods>
      <FiniteVolume>
        <TwoPointFluxApproximation name="singlePhaseTPFA"/>
      </FiniteVolume>
    </NumericalMethods>
    <ElementRegions>
      <CellElementRegion name="Region1"
                         cellBlocks="{{ * }}"
                         materialList="{{ water, rock }}"/>
      <WellElementRegion name="wellRegion1"
                         materialList="{{ water }}"/>
      <WellElementRegion name="wellRegion2"
                         materialList="{{ water }}"/>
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
                            permeabilityComponents="{{ {:.15g}, {:.15g}, {:.15g} }}"/>
    </Constitutive>
    <FieldSpecifications>
      <FieldSpecification name="initialPressure"
                          initialCondition="1"
                          setNames="{{ all }}"
                          objectPath="ElementRegions/Region1"
                          fieldName="pressure"
                          scale="5e6"/>
    </FieldSpecifications>
  </Problem>
  )xml",
    controls, controls, meshOpen, wells, meshClose, k.kx, k.ky,
    k.kz );
}

/// Peaceman (1983) index of a well of length h along one axis, cell sizes d1, d2 and permeabilities k1, k2 across it
real64 peaceman( real64 const d1, real64 const d2, real64 const h, real64 const k1, real64 const k2 )
{
  real64 const k21 = k2 / k1;
  real64 const k12 = k1 / k2;
  real64 const rEq = 0.28 * std::sqrt( d1 * d1 * std::sqrt( k21 ) + d2 * d2 * std::sqrt( k12 ) )
                     / ( std::pow( k12, 0.25 ) + std::pow( k21, 0.25 ) );
  return 2 * M_PI * h * std::sqrt( k1 * k2 ) / std::log( rEq / RW );
}

/// Projection-method index for the chord and the cell sizes dx, dy, dz
real64 projectionIndex( real64 const chord, real64 const (&dir)[3], real64 const (&d)[3], Perm const & k )
{
  real64 const hx = chord * std::fabs( dir[0] );
  real64 const hy = chord * std::fabs( dir[1] );
  real64 const hz = chord * std::fabs( dir[2] );
  real64 const minLength = 1e-6 * chord;
  real64 const wix = hx > minLength ? peaceman( d[1], d[2], hx, k.ky, k.kz ) : 0.0;
  real64 const wiy = hy > minLength ? peaceman( d[0], d[2], hy, k.kx, k.kz ) : 0.0;
  real64 const wiz = hz > minLength ? peaceman( d[0], d[1], hz, k.kx, k.ky ) : 0.0;
  return std::sqrt( wix * wix + wiy * wiy + wiz * wiz );
}

/// Chord of the line point + t * dir between pairs of parallel planes n . x = c in [cLo, cHi]
real64 chordBetweenPlanes( real64 const (&point)[3], real64 const (&dir)[3],
                           std::vector< std::array< real64, 5 > > const & slabs )
{
  real64 tMin = -1e300;
  real64 tMax = 1e300;
  for( auto const & s : slabs )
  {
    real64 const nDotDir = s[0] * dir[0] + s[1] * dir[1] + s[2] * dir[2];
    if( std::fabs( nDotDir ) < 1e-12 )
    {
      continue;
    }
    real64 const nDotP = s[0] * point[0] + s[1] * point[1] + s[2] * point[2];
    real64 const t1 = ( s[3] - nDotP ) / nDotDir;
    real64 const t2 = ( s[4] - nDotP ) / nDotDir;
    tMin = std::max( tMin, std::min( t1, t2 ) );
    tMax = std::min( tMax, std::max( t1, t2 ) );
  }
  return tMax - tMin;
}

/// What a test needs to know about one perforation
struct PerfInfo
{
  real64 trans;
  real64 point[3];
  real64 center[3];
  real64 volume;
  real64 nodes[8][3];
  localIndex numNodes;
};

}

class WellIndexProjectionTest : public ::testing::Test
{
public:

  WellIndexProjectionTest():
    state( std::make_unique< CommandLineOptions >( g_commandLineOptions ) )
  {}

protected:

  void setup( string const & xml )
  {
    setupProblemFromXML( state.getProblemManager(), xml.c_str() );
    SinglePhaseReservoirAndWells<> & solver =
      state.getProblemManager().getPhysicsSolverManager().getGroup< SinglePhaseReservoirAndWells<> >( "reservoirSystem" );
    DomainPartition & domain = state.getProblemManager().getDomainPartition();
    solver.setupSystem( domain,
                        solver.getDofManager(),
                        solver.getLocalMatrix(),
                        solver.getSystemRhs(),
                        solver.getSystemSolution() );
    // the well transmissibility is computed in the first implicit step setup
    solver.implicitStepSetup( 0.0, 1.0, domain );
  }

  /// Local perforations of the well in wellRegion<iwell>
  std::vector< PerfInfo > perforations( int const iwell )
  {
    DomainPartition & domain = state.getProblemManager().getDomainPartition();
    MeshLevel const & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();
    ElementRegionManager const & elemManager = mesh.getElemManager();
    arrayView2d< real64 const, nodes::REFERENCE_POSITION_USD > const X = mesh.getNodeManager().referencePosition();
    WellElementRegion const & wellRegion = elemManager.getRegion< WellElementRegion >( GEOS_FMT( "wellRegion{}", iwell ) );
    PerforationData const & perfs =
      *wellRegion.getSubRegion< WellElementSubRegion >( wellRegion.getSubRegionName() ).getPerforationData();
    auto const & toElems = perfs.getMeshElements();

    std::vector< PerfInfo > out;
    for( localIndex iperf = 0; iperf < perfs.size(); ++iperf )
    {
      CellElementSubRegion const & cells =
        elemManager.getRegion( toElems.m_toElementRegion[iperf] ).getSubRegion< CellElementSubRegion >( toElems.m_toElementSubRegion[iperf] );
      localIndex const ei = toElems.m_toElementIndex[iperf];
      arrayView2d< real64 const > const location = perfs.getLocation();
      arrayView2d< real64 const > const elemCenter = cells.getElementCenter();
      PerfInfo p{};
      p.trans = perfs.getWellTransmissibility()[iperf];
      p.volume = cells.getElementVolume()[ei];
      p.numNodes = cells.numNodesPerElement();
      for( int i = 0; i < 3; ++i )
      {
        p.point[i] = location[iperf][i];
        p.center[i] = elemCenter[ei][i];
      }
      for( localIndex a = 0; a < p.numNodes && a < 8; ++a )
      {
        for( int i = 0; i < 3; ++i )
        {
          p.nodes[a][i] = X[cells.nodeList()[ei][a]][i];
        }
      }
      out.push_back( p );
    }
    return out;
  }

  /// Box cell of size DX, DY, DZ around its center
  static real64 chordBox( PerfInfo const & p, real64 const (&dir)[3] )
  {
    return chordBetweenPlanes( p.point, dir, { { 1, 0, 0, p.center[0] - DX / 2, p.center[0] + DX / 2 },
                                 { 0, 1, 0, p.center[1] - DY / 2, p.center[1] + DY / 2 },
                                 { 0, 0, 1, p.center[2] - DZ / 2, p.center[2] + DZ / 2 } } );
  }

  /// Check every local perforation of a well against the projection formula with the given chord
  void checkWell( int const iwell, real64 const (&dir)[3], Perm const & k,
                  std::function< real64( PerfInfo const &, real64 const (&)[3] ) > const & chord,
                  localIndex const expectedCount, std::array< real64, 3 > const & sizes = { DX, DY, DZ } )
  {
    localIndex numChecked = 0;
    real64 const d[3] = { sizes[0], sizes[1], sizes[2] };
    for( PerfInfo const & p : perforations( iwell ) )
    {
      real64 const expected = projectionIndex( chord( p, dir ), dir, d, k );
      EXPECT_NEAR( p.trans, expected, 1e-10 * expected ) << "well " << iwell << " at " << p.point[0] << ", " << p.point[1] << ", " << p.point[2];
      ++numChecked;
    }
    EXPECT_EQ( MpiWrapper::sum( numChecked ), expectedCount );
  }

  GeosxState state;
};

/// Vertical well (unchanged index) and a well at 60 degrees from the vertical in the x-z plane
TEST_F( WellIndexProjectionTest, verticalAndSlantedWells )
{
  Perm const k{ 1.0e-13, 1.0e-13, 1.0e-14 };
  real64 const slantHead[3] = { 30 - 18 * SIN60, 10, 22 };
  real64 const slantTail[3] = { 30 + 26 * SIN60, 10, 0 };
  setup( problem( internalMesh( "C3D8" ), "</InternalMesh>",
                  well( "vertical", 1, { 50, 10, 22 }, { 50, 10, 0 }, 13, 21 ) +
                  well( "slanted", 2, slantHead, slantTail, 18, 39 ), k ) );

  // vertical: the chord is the cell height, so the index is exactly Peaceman's with h = dz, as before
  real64 const down[3] = { 0, 0, -1 };
  checkWell( 1, down, k, chordBox, 2 );
  for( PerfInfo const & p : perforations( 1 ) )
  {
    EXPECT_DOUBLE_EQ( p.trans, peaceman( DX, DY, DZ, k.kx, k.ky ) );
  }

  // slanted through cell centers: chord dz / cos(60) = 4 m, far below the old h = dx = 20 m
  real64 const dir[3] = { SIN60, 0, -COS60 };
  checkWell( 2, dir, k, chordBox, 2 );
  for( PerfInfo const & p : perforations( 2 ) )
  {
    EXPECT_NEAR( chordBox( p, dir ), 4.0, 1e-12 );
    EXPECT_LT( p.trans, 0.5 * peaceman( DY, DZ, DX, k.ky, k.kz ) );
  }
}

/// Two perforations in one cell share its chord: each gets half of the index of the cell
TEST_F( WellIndexProjectionTest, twoPerforationsInOneCell )
{
  Perm const k{ 1.0e-13, 1.0e-13, 1.0e-14 };
  // perforations at z = 9.5 m and z = 8.5 m, both in the cell from 8 to 10 m
  setup( problem( internalMesh( "C3D8" ), "</InternalMesh>",
                  well( "vertical", 1, { 50, 10, 22 }, { 50, 10, 0 }, 12.5, 13.5 ) +
                  well( "other", 2, { 10, 10, 22 }, { 10, 10, 0 }, 13, 21 ), k ) );   // the problem has two wells
  localIndex numChecked = 0;
  for( PerfInfo const & p : perforations( 1 ) )
  {
    EXPECT_NEAR( p.trans, 0.5 * peaceman( DX, DY, DZ, k.kx, k.ky ), 1e-10 * p.trans );
    ++numChecked;
  }
  EXPECT_EQ( MpiWrapper::sum( numChecked ), 2 );
}

/// Horizontal wells: along y (unchanged index) and along the x-y diagonal
TEST_F( WellIndexProjectionTest, horizontalWells )
{
  Perm const k{ 1.0e-13, 1.0e-13, 1.0e-14 };
  real64 const d1 = 20 * std::sqrt( 2.0 );
  setup( problem( internalMesh( "C3D8" ), "</InternalMesh>",
                  horizontalWell( "alongY", 1, { 50, 2, 13 }, { 50, 98, 13 }, 28, 68 ) +
                  horizontalWell( "diagonal", 2, { 10, 10, 13 }, { 90, 90, 13 }, d1, 3 * d1 ), k ) );

  real64 const alongY[3] = { 0, 1, 0 };
  checkWell( 1, alongY, k, chordBox, 2 );
  for( PerfInfo const & p : perforations( 1 ) )
  {
    EXPECT_DOUBLE_EQ( p.trans, peaceman( DX, DZ, DY, k.kx, k.kz ) );
  }

  // diagonal through cell centers: chord 20 sqrt(2) m, so 20 m along x and along y
  real64 const diag[3] = { 1 / std::sqrt( 2.0 ), 1 / std::sqrt( 2.0 ), 0 };
  checkWell( 2, diag, k, chordBox, 2 );
  for( PerfInfo const & p : perforations( 2 ) )
  {
    EXPECT_NEAR( p.trans, std::sqrt( 2.0 ) * peaceman( DY, DZ, DX, k.ky, k.kz ), 1e-10 * p.trans );
  }
}

/// Anisotropic permeability with a well slanted in x, y and z, and a perforation off the cell center
TEST_F( WellIndexProjectionTest, anisotropicAndOffCenter )
{
  Perm const k{ 1.0e-13, 4.0e-14, 1.0e-14 };
  // well 1: 60 degrees from the vertical, azimuth 30 degrees from x, through the cell center (30, 30, 13)
  real64 const dir1[3] = { SIN60 * SIN60, SIN60 * COS60, -COS60 };
  real64 const head1[3] = { 30 - 18 * dir1[0], 30 - 18 * dir1[1], 22 };
  real64 const tail1[3] = { 30 + 26 * dir1[0], 30 + 26 * dir1[1], 0 };
  // well 2: 60 degrees in x-z through (39, 10, 13), 1 m from the cell's x face: the chord is cut by that face
  real64 const dir2[3] = { SIN60, 0, -COS60 };
  real64 const head2[3] = { 39 - 18 * SIN60, 10, 22 };
  real64 const tail2[3] = { 39 + 26 * SIN60, 10, 0 };
  setup( problem( internalMesh( "C3D8" ), "</InternalMesh>",
                  well( "azimuth", 1, head1, tail1, 18, 39 ) +
                  well( "offCenter", 2, head2, tail2, 18, 39 ), k ) );

  checkWell( 1, dir1, k, chordBox, 2 );
  checkWell( 2, dir2, k, chordBox, 2 );
  for( PerfInfo const & p : perforations( 2 ) )
  {
    if( std::fabs( p.point[0] - 39 ) < 1e-9 )
    {
      EXPECT_NEAR( chordBox( p, dir2 ), 1 / SIN60 + 2, 1e-12 );   // 1 m to the x face, 1 m below the top face
    }
  }
}

/// Hexahedra with layers dipping along x (z' = z + 0.2 x): the chord comes from the tilted face planes
TEST_F( WellIndexProjectionTest, dippingHexahedra )
{
  Perm const k{ 1.0e-13, 1.0e-13, 1.0e-14 };
  real64 const dir2[3] = { SIN60, 0, -COS60 };
  real64 const head2[3] = { 30 - 18 * SIN60, 10, 19 + 18 * COS60 };
  real64 const tail2[3] = { 30 + 26 * SIN60, 10, 19 - 26 * COS60 };
  setup( problem( shearedMesh(), "</VTKMesh>",
                  well( "vertical", 1, { 50, 10, 32 }, { 50, 10, 10 }, 13, 21 ) +
                  well( "slanted", 2, head2, tail2, 18, 30 ), k ) );

  // planes of a dipping cell: x faces, y faces, and z' - DIP x = const for the layer faces
  real64 const norm = std::sqrt( 1 + DIP * DIP );
  auto const chordDipping = [&]( PerfInfo const & p, real64 const (&dir)[3] )
  {
    real64 const c = ( p.center[2] - DIP * p.center[0] ) / norm;
    return chordBetweenPlanes( p.point, dir, { { 1, 0, 0, p.center[0] - DX / 2, p.center[0] + DX / 2 },
                                 { 0, 1, 0, p.center[1] - DY / 2, p.center[1] + DY / 2 },
                                 { -DIP / norm, 0, 1 / norm, c - DZ / 2 / norm, c + DZ / 2 / norm } } );
  };

  // the bounding box of a dipping cell is 20 x 20 x 6 m; GEOS takes the distances between opposite face centers:
  // along the layer sqrt( 20^2 + 4^2 ) = 20.4 m, across it 20 m, and the vertical thickness 2 m
  std::array< real64, 3 > const sizes = { DX * std::sqrt( 1 + DIP * DIP ), DY, DZ };
  real64 const down[3] = { 0, 0, -1 };
  checkWell( 1, down, k, chordDipping, 2, sizes );
  for( PerfInfo const & p : perforations( 1 ) )
  {
    EXPECT_NEAR( p.trans, peaceman( sizes[0], DY, DZ, k.kx, k.ky ), 1e-10 * p.trans );   // vertical thickness is still 2 m
  }
  checkWell( 2, dir2, k, chordDipping, 2, sizes );
  for( PerfInfo const & p : perforations( 2 ) )
  {
    if( std::fabs( p.point[0] - 30 ) < 1e-9 )
    {
      EXPECT_NEAR( chordDipping( p, dir2 ), 2 / ( COS60 + DIP * SIN60 ), 1e-12 );   // 2.97 m, against 4 m without dip
    }
  }
}

/// Tetrahedra: the chord comes from the four face planes; transverse sizes are still from the bounding box
TEST_F( WellIndexProjectionTest, tetrahedra )
{
  Perm const k{ 1.0e-13, 1.0e-13, 1.0e-14 };
  real64 const dir[3] = { SIN60, 0, -COS60 };
  real64 const head[3] = { 33 - 18 * SIN60, 13, 22 };
  real64 const tail[3] = { 33 + 26 * SIN60, 13, 0 };
  setup( problem( internalMesh( "C3D4" ), "</InternalMesh>",
                  well( "vertical", 1, { 47, 11, 22 }, { 47, 11, 0 }, 13, 21 ) +
                  well( "slanted", 2, head, tail, 18, 39 ), k ) );

  auto const chordTet = [&]( PerfInfo const & p, real64 const (&u)[3] )
  {
    real64 tMin = -1e300;
    real64 tMax = 1e300;
    for( int skip = 0; skip < 4; ++skip )
    {
      int f[3];
      int n = 0;
      for( int a = 0; a < 4; ++a )
      {
        if( a != skip )
        {
          f[n++] = a;
        }
      }
      real64 e1[3], e2[3], nrm[3];
      for( int i = 0; i < 3; ++i )
      {
        e1[i] = p.nodes[f[1]][i] - p.nodes[f[0]][i];
        e2[i] = p.nodes[f[2]][i] - p.nodes[f[0]][i];
      }
      nrm[0] = e1[1] * e2[2] - e1[2] * e2[1];
      nrm[1] = e1[2] * e2[0] - e1[0] * e2[2];
      nrm[2] = e1[0] * e2[1] - e1[1] * e2[0];
      real64 toSkipped = 0;
      for( int i = 0; i < 3; ++i )
      {
        toSkipped += nrm[i] * ( p.nodes[skip][i] - p.nodes[f[0]][i] );
      }
      real64 const sign = toSkipped > 0 ? -1.0 : 1.0;   // outward
      real64 const nDotU = sign * ( nrm[0] * u[0] + nrm[1] * u[1] + nrm[2] * u[2] );
      real64 const nNorm = std::sqrt( nrm[0] * nrm[0] + nrm[1] * nrm[1] + nrm[2] * nrm[2] );
      if( std::fabs( nDotU ) < 1e-12 * nNorm )
      {
        continue;
      }
      real64 const nDotQ = sign * ( nrm[0] * ( p.nodes[f[0]][0] - p.point[0] )
                                    + nrm[1] * ( p.nodes[f[0]][1] - p.point[1] )
                                    + nrm[2] * ( p.nodes[f[0]][2] - p.point[2] ) );
      real64 const t = nDotQ / nDotU;
      if( nDotU > 0 )
      {
        tMax = std::min( tMax, t );
      }
      else
      {
        tMin = std::max( tMin, t );
      }
    }
    return tMax - tMin;
  };

  for( int iwell = 1; iwell <= 2; ++iwell )
  {
    real64 const down[3] = { 0, 0, -1 };
    real64 const (&u)[3] = ( iwell == 1 ) ? down : dir;
    localIndex numChecked = 0;
    for( PerfInfo const & p : perforations( iwell ) )
    {
      ASSERT_EQ( p.numNodes, 4 );
      real64 lo[3] = { 1e300, 1e300, 1e300 };
      real64 hi[3] = { -1e300, -1e300, -1e300 };
      for( int a = 0; a < 4; ++a )
      {
        for( int i = 0; i < 3; ++i )
        {
          lo[i] = std::min( lo[i], p.nodes[a][i] );
          hi[i] = std::max( hi[i], p.nodes[a][i] );
        }
      }
      // as in getReservoirElementDimensions: bounding box in x and y, dz = volume / ( dx dy )
      real64 const d[3] = { hi[0] - lo[0], hi[1] - lo[1], p.volume / ( ( hi[0] - lo[0] ) * ( hi[1] - lo[1] ) ) };
      real64 const chord = chordTet( p, u );
      EXPECT_GT( chord, 0.0 );
      EXPECT_TRUE( std::isfinite( p.trans ) );
      EXPECT_GT( p.trans, 0.0 );
      real64 const expected = projectionIndex( chord, u, d, k );
      EXPECT_NEAR( p.trans, expected, 1e-10 * expected );
      ++numChecked;
    }
    EXPECT_EQ( MpiWrapper::sum( numChecked ), 2 );
  }
}

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );
  g_commandLineOptions = *geos::basicSetup( argc, argv );
  int const result = RUN_ALL_TESTS();
  geos::basicCleanup();
  return result;
}
