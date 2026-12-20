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

#include "integrationTests/fluidFlowTests/testCompFlowUtils.hpp"

#include "common/DataTypes.hpp"
#include "mainInterface/initialization.hpp"
#include "constitutive/fluid/multifluid/MultiFluidBase.hpp"
#include "mainInterface/ProblemManager.hpp"
#include "mesh/DomainPartition.hpp"
#include "mainInterface/GeosxState.hpp"
#include "mesh/WellElementSubRegion.hpp"
#include "physicsSolvers/PhysicsSolverManager.hpp"
#include "physicsSolvers/multiphysics/CompositionalMultiphaseReservoirAndWells.hpp"
#include "physicsSolvers/fluidFlow/CompositionalMultiphaseFVM.hpp"
#include "physicsSolvers/fluidFlow/wells/CompositionalMultiphaseWell.hpp"
#include "physicsSolvers/fluidFlow/wells/kernels/CompositionalMultiphaseWellKernels.hpp"
#include "physicsSolvers/fluidFlow/wells/CompositionalMultiphaseWellFields.hpp"
#include "physicsSolvers/fluidFlow/wells/WellSolverBaseFields.hpp"

using namespace geos;
using namespace geos::dataRepository;
using namespace geos::constitutive;
using namespace geos::testing;

CommandLineOptions g_commandLineOptions;

char const * xmlInput =
  R"xml(
  <Problem>
    <Solvers gravityVector="{ 0.0, 0.0, -9.81 }">
      <CompositionalMultiphaseReservoir name="reservoirSystem"
                 flowSolverName="compositionalMultiphaseFlow"
                 wellSolverName="compositionalMultiphaseWell"
                 logLevel="1"
                 targetRegions="{Region1,wellRegion1,wellRegion2}">
        <NonlinearSolverParameters newtonMaxIter="40"/>
        <LinearSolverParameters solverType="direct"
                                logLevel="2"/>
      </CompositionalMultiphaseReservoir>
      <CompositionalMultiphaseFVM name="compositionalMultiphaseFlow"
                                  logLevel="1"
                                  discretization="fluidTPFA"
                                  targetRegions="{Region1}"
                                  temperature="297.15"
                                  useMass="0">
      </CompositionalMultiphaseFVM>
      <WellManager name="compositionalMultiphaseWell"
                                   logLevel="1"
                                   targetRegions="{wellRegion1,wellRegion2}"
                                   useMass="0">
      <CompositionalMultiphaseWell
        name="wellControls1"
        control="BHP"
        type="producer">
        <ProductionPhaseVolumeRateConstraint
          name="maxoilprod"
          phaseName="oil"
          phaseRate="1"/>
        <MinimumBHPConstraint
          name="minbhp"
          targetBHP="2e6"
          referenceElevation="1.25"/>
      </CompositionalMultiphaseWell>
      <CompositionalMultiphaseWell
        name="wellControls2"
        control="totalVolRate"
        type="injector"
        referenceReservoirRegion="Region1">
        <MaximumBHPConstraint
          name="maxbhp"
          targetBHP="6e7"
          referenceElevation="1.25"/>
        <InjectionVolumeRateConstraint
          name="maxvolrateinj"
          volumeRate="1e-5"
          injectionStream="{ 0.1, 0.1, 0.1, 0.7 }"
          injectionTemperature="297.15"/>
      </CompositionalMultiphaseWell>
      </WellManager>
    </Solvers>
    <Mesh>
      <InternalMesh name="mesh1"
                    elementTypes="{C3D8}"
                    xCoords="{0, 5}"
                    yCoords="{0, 1}"
                    zCoords="{0, 1}"
                    nx="{3}"
                    ny="{1}"
                    nz="{1}"
                    cellBlockNames="{cb1}">
        <InternalWell name="well_producer1"
                      wellRegionName="wellRegion1"
                      wellControlsName="wellControls1"
                      polylineNodeCoords="{ {4.5, 0,  2  },
                                             {4.5, 0,  0.5} }"
                      polylineSegmentConn="{ {0, 1} }"
                      radius="0.1"
                      numElementsPerSegment="1">
            <Perforation name="producer1_perf1"
                         distanceFromHead="1.45"/>
        </InternalWell>
        <InternalWell name="well_injector1"
                      wellRegionName="wellRegion2"
                      wellControlsName="wellControls2"
                      polylineNodeCoords="{ {0.5, 0, 2  },
                                             {0.5, 0, 0.5} }"
                      polylineSegmentConn="{ {0, 1} }"
                      radius="0.1"
                      numElementsPerSegment="1">
            <Perforation name="injector1_perf1"
                         distanceFromHead="1.45"/>
        </InternalWell>
      </InternalMesh>
    </Mesh>
    <NumericalMethods>
      <FiniteVolume>
        <TwoPointFluxApproximation name="fluidTPFA"/>
      </FiniteVolume>
    </NumericalMethods>
    <ElementRegions>
      <CellElementRegion name="Region1"
                         cellBlocks="{cb1}"
                         materialList="{fluid1, rock, relperm}"/>
      <WellElementRegion name="wellRegion1"
                         materialList="{fluid1, relperm}"/>
      <WellElementRegion name="wellRegion2"
                         materialList="{fluid1, relperm}"/>
    </ElementRegions>
    <Constitutive>
      <CompositionalTwoPhaseFluid name="fluid1"
                                    phaseNames="{oil, gas}"
                                    equationsOfState="{PengRobinson, PengRobinson}"
                                    componentNames="{N2, C10, C20, H2O}"
                                    componentCriticalPressure="{34e5, 25.3e5, 14.6e5, 220.5e5}"
                                    componentCriticalTemperature="{126.2, 622.0, 782.0, 647.0}"
                                    componentAcentricFactor="{0.04, 0.443, 0.816, 0.344}"
                                    componentMolarWeight="{28e-3, 134e-3, 275e-3, 18e-3}"
                                    componentVolumeShift="{0, 0, 0, 0}"
                                    constantPhaseViscosity="{ 1.0e-3, 1.0e-3 }" />
      <CompressibleSolidConstantPermeability name="rock"
          solidModelName="nullSolid"
          porosityModelName="rockPorosity"
          permeabilityModelName="rockPerm"/>
     <NullModel name="nullSolid"/>
     <PressurePorosity name="rockPorosity"
                       defaultReferencePorosity="0.05"
                       referencePressure = "0.0"
                       compressibility="1.0e-9"/>
    <ConstantPermeability name="rockPerm"
                          permeabilityComponents="{2.0e-16, 2.0e-16, 2.0e-16}"/>
      <BrooksCoreyRelativePermeability name="relperm"
                                       phaseNames="{oil, gas}"
                                       phaseMinVolumeFraction="{0.1, 0.15}"
                                       phaseRelPermExponent="{2.0, 2.0}"
                                       phaseRelPermMaxValue="{0.8, 0.9}"/>
    </Constitutive>
    <FieldSpecifications>
      <FieldSpecification name="initialPressure"
                 initialCondition="1"
                 setNames="{all}"
                 objectPath="ElementRegions/Region1/cb1"
                 fieldName="pressure"
                 scale="5e6"/>
      <FieldSpecification name="initialComposition_N2"
                 initialCondition="1"
                 setNames="{all}"
                 objectPath="ElementRegions/Region1/cb1"
                 fieldName="globalCompFraction"
                 component="0"
                 scale="0.099"/>
      <FieldSpecification name="initialComposition_C10"
                 initialCondition="1"
                 setNames="{all}"
                 objectPath="ElementRegions/Region1/cb1"
                 fieldName="globalCompFraction"
                 component="1"
                 scale="0.3"/>
      <FieldSpecification name="initialComposition_C20"
                 initialCondition="1"
                 setNames="{all}"
                 objectPath="ElementRegions/Region1/cb1"
                 fieldName="globalCompFraction"
                 component="2"
                 scale="0.6"/>
      <FieldSpecification name="initialComposition_H20"
                 initialCondition="1"
                 setNames="{all}"
                 objectPath="ElementRegions/Region1/cb1"
                 fieldName="globalCompFraction"
                 component="3"
                 scale="0.001"/>
    </FieldSpecifications>
  </Problem>
  )xml";

template< typename LAMBDA >
void testNumericalJacobian( CompositionalMultiphaseReservoirAndWells<> & solver,
                            DomainPartition & domain,
                            real64 const perturbParameter,
                            real64 const relTol,
                            LAMBDA && assembleFunction )
{
  WellManager & wellSolver = *solver.wellSolver();
  CompositionalMultiphaseFVM & flowSolver = dynamicCast< CompositionalMultiphaseFVM & >( *solver.reservoirSolver() );

  localIndex const NC = flowSolver.numFluidComponents();

  CRSMatrix< real64, globalIndex > const & jacobian = solver.getLocalMatrix();
  array1d< real64 > residual( jacobian.numRows() );
  DofManager const & dofManager = solver.getDofManager();

  // assemble the analytical residual
  solver.resetStateToBeginningOfStep( domain );

  residual.zero();
  jacobian.zero();

  assembleFunction( jacobian.toViewConstSizes(), residual.toView() );
  residual.move( hostMemorySpace, false );

  // copy the analytical residual
  array1d< real64 > residualOrig( residual );

  // create the numerical jacobian
  jacobian.move( hostMemorySpace );
  CRSMatrix< real64, globalIndex > jacobianFD( jacobian );
  jacobianFD.zero();

  string const resDofKey  = dofManager.getKey( wellSolver.resElementDofName() );
  string const wellDofKey = dofManager.getKey( wellSolver.wellElementDofName() );

  // at this point we start assembling the finite-difference block by block

  ////////////////////////////////////////////////
  // Step 1) Compute the terms in J_RR and J_WR //
  ////////////////////////////////////////////////
  domain.forMeshBodies( [&] ( MeshBody & meshBody )
  {
    meshBody.forMeshLevels( [&] ( MeshLevel & mesh )
    {
      ElementRegionManager & elemManager = mesh.getElemManager();
      for( localIndex er = 0; er < elemManager.numRegions(); ++er )
      {
        ElementRegionBase & elemRegion = elemManager.getRegion( er );
        elemRegion.forElementSubRegionsIndex< CellElementSubRegion >( [&]( localIndex const, CellElementSubRegion & subRegion )
        {
          // get the degrees of freedom and ghosting information
          arrayView1d< globalIndex const > const & dofNumber =
            subRegion.getReference< array1d< globalIndex > >( resDofKey );

          // get the primary variables on the reservoir elements
          arrayView1d< real64 > const & pres =
            subRegion.getField< fields::well::pressure >();
          pres.move( hostMemorySpace, false );

          arrayView2d< real64, compflow::USD_COMP > const & compDens =
            subRegion.getField< fields::well::globalCompDensity >();
          compDens.move( hostMemorySpace, false );

          // a) compute all the derivatives wrt to the pressure in RESERVOIR elem ei
          for( localIndex ei = 0; ei < subRegion.size(); ++ei )
          {
            real64 totalDensity = 0.0;
            for( localIndex ic = 0; ic < NC; ++ic )
            {
              totalDensity += compDens[ei][ic];
            }

            {
              solver.resetStateToBeginningOfStep( domain );

              // here is the perturbation in the pressure of the element
              real64 const dP = perturbParameter * (pres[ei] + perturbParameter);
              pres.move( hostMemorySpace, true );
              pres[ei] += dP;

              // after perturbing, update the pressure-dependent quantities in the reservoir
              flowSolver.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                                       MeshLevel & mesh2,
                                                                                       string_array const & regionNames2 )
              {
                mesh2.getElemManager().forElementSubRegions( regionNames2,
                                                             [&]( localIndex const,
                                                                  ElementSubRegionBase & subRegion2 )
                {
                  flowSolver.updateFluidState( subRegion2 );
                } );
              } );

              wellSolver.updateState( domain );

              residual.zero();
              jacobian.zero();
              assembleFunction( jacobian.toViewConstSizes(), residual.toView() );

              fillNumericalJacobian( residual.toViewConst(),
                                     residualOrig.toViewConst(),
                                     dofNumber[ei],
                                     dP,
                                     jacobianFD.toViewConstSizes() );
            }

            for( localIndex jc = 0; jc < NC; ++jc )
            {
              solver.resetStateToBeginningOfStep( domain );

              real64 const dRho = perturbParameter * totalDensity;
              compDens.move( hostMemorySpace, true );
              compDens[ei][jc] += dRho;

              flowSolver.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                                       MeshLevel & mesh2,
                                                                                       string_array const & regionNames2 )
              {
                mesh2.getElemManager().forElementSubRegions( regionNames2,
                                                             [&]( localIndex const,
                                                                  ElementSubRegionBase & subRegion2 )
                {
                  flowSolver.updateFluidState( subRegion2 );
                } );
              } );

              residual.zero();
              jacobian.zero();
              assembleFunction( jacobian.toViewConstSizes(), residual.toView() );

              fillNumericalJacobian( residual.toViewConst(),
                                     residualOrig.toViewConst(),
                                     dofNumber[ei] + jc + 1,
                                     dRho,
                                     jacobianFD.toViewConstSizes() );
            }
          }
        } );
      }
    } );
  } );

  /////////////////////////////////////////////////
  // Step 2) Compute the terms in J_RW and J_WW //
  /////////////////////////////////////////////////

  // loop over the wells
  wellSolver.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                           MeshLevel & mesh,
                                                                           string_array const & regionNames )
  {
    mesh.getElemManager().forElementSubRegions< WellElementSubRegion >( regionNames,
                                                                        [&]( localIndex const,
                                                                             WellElementSubRegion & subRegion )
    {
      // get the degrees of freedom, ghosting info and next well elem index
      arrayView1d< globalIndex const > const & wellElemDofNumber =
        subRegion.getReference< array1d< globalIndex > >( wellDofKey );

      // get the primary variables on the well elements
      arrayView1d< real64 > const & wellElemPressure =
        subRegion.getField< fields::well::pressure >();
      wellElemPressure.move( hostMemorySpace, false );

      arrayView2d< real64, compflow::USD_COMP > const & wellElemCompDens =
        subRegion.getField< fields::well::globalCompDensity >();
      wellElemCompDens.move( hostMemorySpace, false );

      arrayView1d< real64 > const & connRate =
        subRegion.getField< fields::well::connectionRate >();
      connRate.move( hostMemorySpace, false );

      // a) compute all the derivatives wrt to the pressure in WELL elem iwelem
      for( localIndex iwelem = 0; iwelem < subRegion.size(); ++iwelem )
      {
        real64 wellElemTotalDensity = 0.0;
        for( localIndex ic = 0; ic < NC; ++ic )
        {
          wellElemTotalDensity += wellElemCompDens[iwelem][ic];
        }

        {
          solver.resetStateToBeginningOfStep( domain );

          // here is the perturbation in the pressure of the well element
          real64 const dP = perturbParameter * ( wellElemPressure[iwelem] + perturbParameter );
          wellElemPressure.move( hostMemorySpace, true );
          wellElemPressure[iwelem] += dP;

          // after perturbing, update the pressure-dependent quantities in the well
          wellSolver.updateState( domain );

          residual.zero();
          jacobian.zero();
          assembleFunction( jacobian.toViewConstSizes(), residual.toView() );

          fillNumericalJacobian( residual.toViewConst(),
                                 residualOrig.toViewConst(),
                                 wellElemDofNumber[iwelem] + compositionalMultiphaseWellKernels::ColOffset::DPRES,
                                 dP,
                                 jacobianFD.toViewConstSizes() );
        }

        for( localIndex jc = 0; jc < NC; ++jc )
        {
          solver.resetStateToBeginningOfStep( domain );

          real64 const dRho = perturbParameter * wellElemTotalDensity;
          wellElemCompDens.move( hostMemorySpace, true );
          wellElemCompDens[iwelem][jc] += dRho;

          wellSolver.updateState( domain );

          residual.zero();
          jacobian.zero();
          assembleFunction( jacobian.toViewConstSizes(), residual.toView() );

          fillNumericalJacobian( residual.toViewConst(),
                                 residualOrig.toViewConst(),
                                 wellElemDofNumber[iwelem] + compositionalMultiphaseWellKernels::ColOffset::DCOMP + jc,
                                 dRho,
                                 jacobianFD.toViewConstSizes() );
        }
      }

      // b) compute all the derivatives wrt to the connection in WELL elem iwelem
      for( localIndex iwelem = 0; iwelem < subRegion.size(); ++iwelem )
      {
        {
          solver.resetStateToBeginningOfStep( domain );

          // here is the perturbation in the rate of the well element
          real64 const dRate = perturbParameter * ( connRate[iwelem] + perturbParameter );
          connRate.move( hostMemorySpace, true );
          connRate[iwelem] += dRate;

          wellSolver.updateState( domain );

          residual.zero();
          jacobian.zero();
          assembleFunction( jacobian.toViewConstSizes(), residual.toView() );

          fillNumericalJacobian( residual.toViewConst(),
                                 residualOrig.toViewConst(),
                                 wellElemDofNumber[iwelem] + compositionalMultiphaseWellKernels::ColOffset::DCOMP + NC,
                                 dRate,
                                 jacobianFD.toViewConstSizes() );
        }
      }
    } );
  } );

  // assemble the analytical jacobian
  solver.resetStateToBeginningOfStep( domain );

  residual.zero();
  jacobian.zero();
  assembleFunction( jacobian.toViewConstSizes(), residual.toView() );

  compareLocalMatrices( jacobian.toViewConst(), jacobianFD.toViewConst(), relTol );
}

TEST( InitialWellState, AvailableBeforeFirstStep )
{
  GeosxState state( std::make_unique< CommandLineOptions >( g_commandLineOptions ) );
  setupProblemFromXML( state.getProblemManager(), xmlInput );
  DomainPartition & domain = state.getProblemManager().getDomainPartition();
  WellManager & manager = state.getProblemManager().getPhysicsSolverManager().getGroup< WellManager >( "compositionalMultiphaseWell" );
  localIndex wells = 0;
  manager.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                                    MeshLevel & mesh,
                                                                    string_array const & regions )
  {
    mesh.getElemManager().forElementSubRegions< WellElementSubRegion >( regions, [&]( localIndex const,
                                                                                   WellElementSubRegion const & subRegion )
    {
      ++wells;
      EXPECT_TRUE( manager.getWellControls( subRegion ).getWellState() );
      auto const & pressure = subRegion.getField< fields::well::pressure >();
      auto const & density = subRegion.getField< fields::well::globalCompDensity >();
      pressure.move( hostMemorySpace, false );
      density.move( hostMemorySpace, false );
      for( localIndex k = 0; k < subRegion.size(); ++k )
      {
        EXPECT_GT( pressure[k], 0.0 );
        real64 total = 0;
        for( localIndex c = 0; c < density.size( 1 ); ++c )
        {
          EXPECT_GE( density[k][c], 0.0 );
          total += density[k][c];
        }
        EXPECT_GT( total, 0.0 );
      }
    } );
  } );
  EXPECT_EQ( wells, 2 );
}

TEST( InitialWellState, ClosedWellWaitsForOpening )
{
  string input( xmlInput );
  string const name = "name=\"wellControls1\"";
  input.replace( input.find( name ), name.size(), name + " statusTableName=\"closedAtStart\"" );
  input.insert( input.find( "</Problem>" ), R"xml(
    <Functions>
      <TableFunction name="closedAtStart" inputVarNames="{ time }"
        coordinates="{ 0, 1e6 }" values="{ 0, 1 }" interpolation="lower"/>
    </Functions>
  )xml" );
  GeosxState state( std::make_unique< CommandLineOptions >( g_commandLineOptions ) );
  setupProblemFromXML( state.getProblemManager(), input.c_str() );
  DomainPartition & domain = state.getProblemManager().getDomainPartition();
  WellManager & manager = state.getProblemManager().getPhysicsSolverManager().getGroup< WellManager >( "compositionalMultiphaseWell" );
  manager.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                                    MeshLevel & mesh,
                                                                    string_array const & regions )
  {
    mesh.getElemManager().forElementSubRegions< WellElementSubRegion >( regions, [&]( localIndex const,
                                                                                   WellElementSubRegion const & subRegion )
    {
      WellControls const & controls = manager.getWellControls( subRegion );
      if( controls.getName() == "wellControls1" )
      {
        EXPECT_FALSE( controls.isWellOpen() );
        EXPECT_FALSE( controls.getWellState() );
        auto const & pressure = subRegion.getField< fields::well::pressure >();
        pressure.move( hostMemorySpace, false );
        for( localIndex k = 0; k < subRegion.size(); ++k )
        {
          EXPECT_EQ( pressure[k], 0.0 );
        }
      }
      else
      {
        EXPECT_TRUE( controls.isWellOpen() );
        EXPECT_TRUE( controls.getWellState() );
      }
    } );
  } );
}

class CompositionalMultiphaseReservoirSolverTest : public ::testing::Test
{
public:

  CompositionalMultiphaseReservoirSolverTest():
    state( std::make_unique< CommandLineOptions >( g_commandLineOptions ) )
  {}

protected:

  void SetUp() override
  {
    setupProblemFromXML( state.getProblemManager(), xmlInput );
    solver = &state.getProblemManager().getPhysicsSolverManager().getGroup< CompositionalMultiphaseReservoirAndWells<> >( "reservoirSystem" );

    DomainPartition & domain = state.getProblemManager().getDomainPartition();

    solver->setupSystem( domain,
                         solver->getDofManager(),
                         solver->getLocalMatrix(),
                         solver->getSystemRhs(),
                         solver->getSystemSolution() );

    solver->implicitStepSetup( time, dt, domain );
    WellManager & wellSolver = *solver->wellSolver();
    wellSolver.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const & meshBodyName,
                                                                            MeshLevel & meshLevel,
                                                                            string_array const & regionNames )
    {
      GEOS_UNUSED_VAR( meshBodyName );
      ElementRegionManager & elementRegionManager = meshLevel.getElemManager();
      elementRegionManager.forElementRegions< WellElementRegion >( regionNames,
                                                                   [&]( localIndex const,
                                                                        WellElementRegion & region )
      {
        WellElementSubRegion & subRegion = region.getGroup( ElementRegionBase::viewKeyStruct::elementSubRegions() )
                                             .getGroup< WellElementSubRegion >( region.getSubRegionName() );
        WellControls & wellControls = wellSolver.getWellControls( subRegion );
        wellControls.initializeWell( domain, domain.getMeshBodies(), meshBodyName, meshLevel, subRegion, time );
      } );
    } );
  }

  static real64 constexpr time = 0.0;
  static real64 constexpr dt = 1e4;
  static real64 constexpr eps = std::numeric_limits< real64 >::epsilon();

  GeosxState state;
  CompositionalMultiphaseReservoirAndWells<> * solver;
};

real64 constexpr CompositionalMultiphaseReservoirSolverTest::time;
real64 constexpr CompositionalMultiphaseReservoirSolverTest::dt;
real64 constexpr CompositionalMultiphaseReservoirSolverTest::eps;

#if 0

TEST_F( CompositionalMultiphaseReservoirSolverTest, jacobianNumericalCheck_Perforation )
{
  real64 const perturb = std::sqrt( eps );
  real64 const tol = 1e-1; // 10% error margin

  DomainPartition & domain = *state.getProblemManager().getDomainPartition();

  testNumericalJacobian( *solver, domain, perturb, tol,
                         [&] ( CRSMatrixView< real64, globalIndex const > const & localMatrix,
                               arrayView1d< real64 > const & localRhs )
  {
    solver->assembleCouplingTerms( time, dt, domain, solver->getDofManager(), localMatrix, localRhs );
  } );
}

#endif


TEST_F( CompositionalMultiphaseReservoirSolverTest, jacobianNumericalCheck_Flux )
{
  real64 const perturb = std::sqrt( eps );
  real64 const tol = 1e-1; // 10% error margin

  DomainPartition & domain = state.getProblemManager().getDomainPartition();

  testNumericalJacobian( *solver, domain, perturb, tol,
                         [&] ( CRSMatrixView< real64, globalIndex const > const & localMatrix,
                               arrayView1d< real64 > const & localRhs )
  {
    WellManager & wellSolver = *solver->wellSolver();
    wellSolver.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const & meshBodyName,
                                                                            MeshLevel & meshLevel,
                                                                            string_array const & regionNames )
    {
      GEOS_UNUSED_VAR( meshBodyName );
      ElementRegionManager & elementRegionManager = meshLevel.getElemManager();
      elementRegionManager.forElementRegions< WellElementRegion >( regionNames,
                                                                   [&]( localIndex const,
                                                                        WellElementRegion & region )
      {
        WellElementSubRegion & subRegion = region.getGroup( ElementRegionBase::viewKeyStruct::elementSubRegions() )
                                             .getGroup< WellElementSubRegion >( region.getSubRegionName() );
        WellControls & wellControls = wellSolver.getWellControls( subRegion );
        wellControls.assembleWellFluxTerms( time, dt, subRegion, solver->getDofManager(), localMatrix, localRhs );
      } );
    } );
  } );
}



TEST_F( CompositionalMultiphaseReservoirSolverTest, jacobianNumericalCheck_PressureRel )
{
  real64 const perturb = std::sqrt( eps );
  real64 const tol = 1e-1; // 10% error margin

  DomainPartition & domain = state.getProblemManager().getDomainPartition();

  testNumericalJacobian( *solver, domain, perturb, tol,
                         [&] ( CRSMatrixView< real64, globalIndex const > const & localMatrix,
                               arrayView1d< real64 > const & localRhs )
  {
    WellManager & wellSolver = *solver->wellSolver();
    wellSolver.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const & meshBodyName,
                                                                            MeshLevel & meshLevel,
                                                                            string_array const & regionNames )
    {
      GEOS_UNUSED_VAR( meshBodyName );
      ElementRegionManager & elementRegionManager = meshLevel.getElemManager();
      elementRegionManager.forElementRegions< WellElementRegion >( regionNames,
                                                                   [&]( localIndex const,
                                                                        WellElementRegion & region )
      {
        WellElementSubRegion & subRegion = region.getGroup( ElementRegionBase::viewKeyStruct::elementSubRegions() )
                                             .getGroup< WellElementSubRegion >( region.getSubRegionName() );
        WellControls & wellControls = wellSolver.getWellControls( subRegion );
        wellControls.assembleWellPressureRelations( time, dt, subRegion, solver->getDofManager(), localMatrix, localRhs );
      } );
    } );
  } );
}

// The injector's rate constraint is evaluated at the average conditions of Region1, which do not depend on the well
// unknowns within a Newton iteration: its row in the Jacobian must not carry a well pressure derivative. Checked
// directly, because the wrong entry (rate over density times the density's pressure derivative) is below the absolute
// tolerance of the finite-difference comparison for the small rate of this deck.
TEST_F( CompositionalMultiphaseReservoirSolverTest, constraintAtReferenceRegionHasNoPressureDerivative )
{
  DomainPartition & domain = state.getProblemManager().getDomainPartition();
  WellManager & wellSolver = *solver->wellSolver();
  CompositionalMultiphaseFVM & flowSolver = dynamicCast< CompositionalMultiphaseFVM & >( *solver->reservoirSolver() );
  integer const NC = flowSolver.numFluidComponents();
  DofManager const & dofManager = solver->getDofManager();
  string const wellDofKey = dofManager.getKey( wellSolver.wellElementDofName() );

  CRSMatrix< real64, globalIndex > const & jacobian = solver->getLocalMatrix();
  array1d< real64 > residual( jacobian.numRows() );
  solver->resetStateToBeginningOfStep( domain );

  integer numChecked = 0;
  wellSolver.forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                                          MeshLevel & meshLevel,
                                                                          string_array const & regionNames )
  {
    meshLevel.getElemManager().forElementSubRegions< WellElementSubRegion >( regionNames,
                                                                             [&]( localIndex const,
                                                                                  WellElementSubRegion & subRegion )
    {
      WellControls & wellControls = wellSolver.getWellControls( subRegion );
      if( wellControls.getName() != "wellControls2" || !subRegion.isLocallyOwned() )
      {
        return;
      }
      localIndex const iwelemRef = subRegion.getTopWellElementIndex();

      // a sizable injection rate, so that a pressure derivative of the rate equation would show
      arrayView1d< real64 > const connRate = subRegion.getField< fields::well::connectionRate >();
      connRate.move( hostMemorySpace, true );
      connRate[iwelemRef] = 1.0;
      wellSolver.updateState( domain );

      EXPECT_GT( wellControls.getRegionAveragePressure(), 0.0 );

      jacobian.zero();
      residual.zero();
      wellControls.assembleWellConstraintTerms( time, dt, subRegion, dofManager, jacobian.toViewConstSizes(), residual.toView() );

      jacobian.move( hostMemorySpace );
      arrayView1d< globalIndex const > const dofNumber = subRegion.getReference< array1d< globalIndex > >( wellDofKey );
      localIndex const row = dofNumber[iwelemRef] + compositionalMultiphaseWellKernels::RowOffset::CONTROL - dofManager.rankOffset();
      globalIndex const colP = dofNumber[iwelemRef] + compositionalMultiphaseWellKernels::ColOffset::DPRES;
      globalIndex const colQ = dofNumber[iwelemRef] + compositionalMultiphaseWellKernels::ColOffset::DCOMP + NC;
      real64 dP = 0.0, dQ = 0.0;
      arraySlice1d< globalIndex const > const cols = jacobian.getColumns( row );
      arraySlice1d< real64 const > const vals = jacobian.getEntries( row );
      for( localIndex k = 0; k < jacobian.numNonZeros( row ); ++k )
      {
        if( cols[k] == colP )
        {
          dP = vals[k];
        }
        if( cols[k] == colQ )
        {
          dQ = vals[k];
        }
      }
      EXPECT_NE( dQ, 0.0 );
      EXPECT_EQ( dP, 0.0 ) << "rate equation derivative with respect to the well pressure, dQ entry " << dQ;
      ++numChecked;
    } );
  } );
  EXPECT_EQ( numChecked, 1 );
}

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );
  g_commandLineOptions = *geos::basicSetup( argc, argv );
  int const result = RUN_ALL_TESTS();
  geos::basicCleanup();
  return result;
}
