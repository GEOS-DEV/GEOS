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

#include "PhysicsSolverBase.hpp"
#include "PhysicsSolverManager.hpp"

#include "common/MpiWrapper.hpp"
#include "codingUtilities/RTTypes.hpp"
#include "common/format/EnumStrings.hpp"
#include "dataRepository/Group.hpp"
#include "physicsSolvers/LogLevelsInfo.hpp"
#include "common/format/LogPart.hpp"
#include "common/TimingMacros.hpp"
#include "linearAlgebra/solvers/KrylovSolver.hpp"
#include "mesh/DomainPartition.hpp"
#include "math/interpolation/Interpolation.hpp"
#include "common/Timer.hpp"
#include "common/Units.hpp"
#ifdef GEOS_USE_HYPREDRV
#include "linearAlgebra/interfaces/hypre/hypredrive.hpp"
#endif

#if defined(GEOS_USE_PYGEOSX)
#include "python/PySolverType.hpp"
#endif

#include <cmath>
#include <cstdlib>
#include <cstring>

namespace geos
{

using namespace dataRepository;

PhysicsSolverBase::PhysicsSolverBase( string const & name,
                                      Group * const parent )
  :
  ExecutableGroup( name, parent ),
  m_cflFactor(),
  m_nextDt( 1e99 ),
  m_dofManager( name ),
  m_usePhysicsScaling( 1 ),
  m_linearSolverParameters( groupKeyStruct::linearSolverParametersString(), this ),
  m_nonlinearSolverParameters( groupKeyStruct::nonlinearSolverParametersString(), this ),
  m_solverStatistics( groupKeyStruct::solverStatisticsString(), this ),
  m_systemSetupTimestamp( 0 )
{
  setInputFlags( InputFlags::OPTIONAL_NONUNIQUE );

  // This sets a flag to indicate that this object is going to select the time step size
  this->setTimesteppingBehavior( ExecutableGroup::TimesteppingBehavior::DeterminesTimeStepSize );

  registerWrapper( viewKeyStruct::cflFactorString(), &m_cflFactor ).
    setApplyDefaultValue( 0.5 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Factor to apply to the `CFL condition <http://en.wikipedia.org/wiki/Courant-Friedrichs-Lewy_condition>`_"
                    " when calculating the maximum allowable time step. Values should be in the interval (0,1] " );

  this->registerWrapper( viewKeyStruct::discretizationString(), &m_discretizationName ).
    setRTTypeName( rtTypes::CustomTypes::groupNameRef ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Name of discretization object (defined in the :ref:`NumericalMethodsManager`) to use for this "
                    "solver. For instance, if this is a Finite Element Solver, the name of a :ref:`FiniteElement` "
                    "should be specified. If this is a Finite Volume Method, the name of a :ref:`FiniteVolume` "
                    "discretization should be specified." );

  registerWrapper( viewKeyStruct::targetRegionsString(), &m_targetRegionNames ).
    setRTTypeName( rtTypes::CustomTypes::groupNameRefArray ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Allowable regions that the solver may be applied to. Note that this does not indicate that "
                    "the solver will be applied to these regions, only that allocation will occur such that the "
                    "solver may be applied to these regions. The decision about what regions this solver will be"
                    "applied to rests in the EventManager." );

  registerWrapper( viewKeyStruct::initialDtString(), &m_nextDt ).
    setApplyDefaultValue( 1e99 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setRestartFlags( RestartFlags::WRITE_AND_READ ).
    setDescription( "Initial time-step value required by the solver to the event manager." );

  registerWrapper( viewKeyStruct::writeLinearSystemString(), &m_writeLinearSystem ).
    setApplyDefaultValue( 0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setRestartFlags( RestartFlags::WRITE_AND_READ ).
    setDescription( "Write matrix, rhs, solution to screen ( = 1) or file ( = 2)." );

  registerWrapper( viewKeyStruct::allowNonConvergedLinearSolverSolutionString(), &m_allowNonConvergedLinearSolverSolution ).
    setApplyDefaultValue( 1 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setRestartFlags( RestartFlags::WRITE_AND_READ ).
    setDescription( "Cut time step if linear solution fail without going until max nonlinear iterations." );

  registerWrapper( viewKeyStruct::usePhysicsScalingString(), &m_usePhysicsScaling ).
    setApplyDefaultValue( 1 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Enable physics-based scaling of the linear system. Default: true." );

  registerWrapper( viewKeyStruct::numTimestepsSinceLastDtCutString(), &m_numTimestepsSinceLastDtCut ).
    setApplyDefaultValue( -1 ).
    setInputFlag( InputFlags::FALSE ).
    setRestartFlags( RestartFlags::WRITE_AND_READ );

  registerWrapper( viewKeyStruct::writeStatisticsCSVString(), &m_writeStatisticsCSV ).
    setApplyDefaultValue( StatsOutputType::none ).
    setInputFlag( InputFlags::OPTIONAL ).
    setRestartFlags( RestartFlags::NO_WRITE ).
    setDescription( GEOS_FMT( "When set to `{}`, output iterations information to a csv\n"
                              "When set to `{}`, output convergence information to a csv\n"
                              "When set to `{}` output both convergence & iteration information to a csv.",
                              EnumStrings< StatsOutputType >::toString( StatsOutputType::iteration ),
                              EnumStrings< StatsOutputType >::toString( StatsOutputType::convergence ),
                              EnumStrings< StatsOutputType >::toString( StatsOutputType::all ) ));

  addLogLevel< logInfo::Convergence >();
  addLogLevel< logInfo::Fields >();
  addLogLevel< logInfo::LinearSolver >();
  addLogLevel< logInfo::ResidualNorm >();
  addLogLevel< logInfo::Solution >();
  addLogLevel< logInfo::TimeStep >();
  addLogLevel< logInfo::Timers >();

  registerGroup( groupKeyStruct::linearSolverParametersString(), &m_linearSolverParameters );
  registerGroup( groupKeyStruct::nonlinearSolverParametersString(), &m_nonlinearSolverParameters );
  registerGroup( groupKeyStruct::solverStatisticsString(), &m_solverStatistics );

  m_localMatrix.setName( this->getName() + "/localMatrix" );
  m_matrix.setDofManager( &m_dofManager );
}

void PhysicsSolverBase::postInputInitialization()
{
  if( m_linearSolverParameters.getLogLevel() < getLogLevel() )
  {
    m_linearSolverParameters.setLogLevel( getLogLevel() );
    m_linearSolverParameters.get().logLevel = m_linearSolverParameters.getLogLevel();
  }

  m_solverStatistics.setOutputFilesName( getName() );

  m_solverStatistics.makeDir( m_writeStatisticsCSV !=  StatsOutputType::none );

  getIterationStats().setTableName( getName() );
  getIterationStats().setLogOutputRequest( true );
  getIterationStats().setCSVOutputRequest( m_writeStatisticsCSV == StatsOutputType::iteration ||
                                           m_writeStatisticsCSV == StatsOutputType::all );
  getConvergenceStats().setCSVOutputRequest( m_writeStatisticsCSV == StatsOutputType::convergence ||
                                             m_writeStatisticsCSV == StatsOutputType::all );
}

PhysicsSolverBase::~PhysicsSolverBase() = default;

void PhysicsSolverBase::initialize_postMeshGeneration()
{
  ExecutableGroup::initialize_postMeshGeneration();
  DomainPartition const & domain = this->getGroupByPath< DomainPartition >( "/Problem/domain" );
  generateMeshTargetsFromTargetRegions( domain.getMeshBodies());
}

void PhysicsSolverBase::generateMeshTargetsFromTargetRegions( Group const & meshBodies )
{
  for( auto const & target : m_targetRegionNames )
  {

    stdVector< string > targetTokens = stringutilities::tokenize( target, "/" );

    if( targetTokens.size()==1 ) // no MeshBody or MeshLevel specified
    {
      GEOS_ERROR_IF( meshBodies.numSubGroups() != 1,
                     "No MeshBody information is specified in PhysicsSolverBase::meshTargets, "
                     "but there are multiple MeshBody objects",
                     getDataContext() );
      MeshBody const & meshBody = meshBodies.getGroup< MeshBody >( 0 );
      string const meshBodyName = meshBody.getName();

      string const meshLevelName = m_discretizationName;

      string const regionName = target;
      auto const key = std::make_pair( meshBodyName, meshLevelName );
      m_meshTargets[key].emplace_back( regionName );
    }
    else if( targetTokens.size()==2 )
    {
      string const meshBodyName = targetTokens[0];
      GEOS_ERROR_IF( !meshBodies.hasGroup( meshBodyName ),
                     GEOS_FMT( "MeshBody ({}) is specified in targetRegions, but does not exist.", meshBodyName ),
                     getWrapperDataContext( viewKeyStruct::targetRegionsString() ) );

      string const meshLevelName = m_discretizationName;

      string const regionName = targetTokens[1];


      auto const key = std::make_pair( meshBodyName, meshLevelName );
      m_meshTargets[key].emplace_back( regionName );
    }
    else
    {
      GEOS_ERROR( "Invalid specification of targetRegions", getDataContext()  );
    }
  }
}


void PhysicsSolverBase::registerDataOnMesh( Group & meshBodies )
{
  ExecutableGroup::registerDataOnMesh( meshBodies );

  forDiscretizationOnMeshTargets( meshBodies, [&] ( string const &,
                                                    MeshLevel & mesh,
                                                    string_array const & regionNames )
  {
    ElementRegionManager & elemManager = mesh.getElemManager();
    elemManager.forElementSubRegions< ElementSubRegionBase >( regionNames,
                                                              [&]( localIndex const,
                                                                   ElementSubRegionBase & subRegion )
    {
      setConstitutiveNamesCallSuper( subRegion );
      setConstitutiveNames( subRegion );
    } );

  } );

}



Group * PhysicsSolverBase::createChild( string const & GEOS_UNUSED_PARAM( childKey ), string const & GEOS_UNUSED_PARAM( childName ) )
{
  // Unused as all children are created within the constructor
  return nullptr;
}

PhysicsSolverBase::CatalogInterface::CatalogType & PhysicsSolverBase::getCatalog()
{
  static PhysicsSolverBase::CatalogInterface::CatalogType catalog;
  return catalog;
}

localIndex PhysicsSolverBase::targetRegionIndex( string const & regionName ) const
{
  auto const pos = std::find( m_targetRegionNames.begin(), m_targetRegionNames.end(), regionName );
  GEOS_ERROR_IF( pos == m_targetRegionNames.end(),
                 GEOS_FMT( "Region {} is not a target of the solver.",
                           regionName ), getDataContext() );
  return std::distance( m_targetRegionNames.begin(), pos );
}

bool PhysicsSolverBase::registerCallback( void * func, const std::type_info & funcType )
{
  if( std::type_index( funcType ) == std::type_index( typeid( std::function< void( CRSMatrix< real64, globalIndex >, array1d< real64 > ) > ) ) )
  {
    m_assemblyCallback = *reinterpret_cast< std::function< void( CRSMatrix< real64, globalIndex >, array1d< real64 > ) > * >( func );
    return true;
  }

  return false;
}

real64 PhysicsSolverBase::solverStep( real64 const & time_n,
                                      real64 const & dt,
                                      integer const cycleNumber,
                                      DomainPartition & domain )
{
  GEOS_MARK_FUNCTION;
  // Only build the sparsity pattern if the mesh has changed
  Timestamp const meshModificationTimestamp = getMeshModificationTimestamp( domain );

  if( meshModificationTimestamp > getSystemSetupTimestamp() )
  {
    setupSystem( domain, m_dofManager, m_localMatrix, m_rhs, m_solution );
    setSystemSetupTimestamp( meshModificationTimestamp );
  }
  {
    Timer timer( m_timers.get_inserted( "step setup" ) );
    implicitStepSetup( time_n, dt, domain );
  }

  // currently the only method is implicit time integration
  real64 const dt_return = nonlinearImplicitStep( time_n, dt, cycleNumber, domain );

  // final step for completion of timestep. typically secondary variable updates and cleanup.
  {
    Timer timer( m_timers.get_inserted( "step complete" ) );
    implicitStepComplete( time_n, dt_return, domain );
  }

  return dt_return;
}

bool PhysicsSolverBase::execute( real64 const time_n,
                                 real64 const dt,
                                 integer const cycleNumber,
                                 integer const GEOS_UNUSED_PARAM( eventCounter ),
                                 real64 const GEOS_UNUSED_PARAM( eventProgress ),
                                 DomainPartition & domain )
{
  GEOS_MARK_FUNCTION;

  real64 dtRemaining = dt;
  real64 nextDt = dt;

  integer const maxSubSteps = m_nonlinearSolverParameters.m_maxSubSteps;

  // Keep track of substeps. It is useful to output these.
  stdVector< real64 > subStepDts( maxSubSteps, 0.0 );
  integer numOfSubSteps = 0;

  for( integer subStep = 0; subStep < maxSubSteps && dtRemaining > 0.0; ++subStep )
  {
    // reset number of nonlinear and linear iterations
    getIterationStats().resetCurrentTimeStepStatistics();
    real64 const dtAccepted = solverStep( time_n + (dt - dtRemaining),
                                          nextDt,
                                          cycleNumber,
                                          domain );

    numOfSubSteps++;
    subStepDts[subStep] = dtAccepted;

    getIterationStats().iterateTimeStepStatistics();
    getIterationStats().writeIterationStatsToTable();

    /*
     * Let us check convergence history of previous solve:
     * - number of nonlinear iter.
     * - if the time-step was chopped. Then we can add some heuristics to choose next dt.
     * */
    dtRemaining -= dtAccepted;

    if( dtRemaining > 0.0 )
    {
      nextDt = setNextDt( time_n + (dt - dtRemaining), dtAccepted, domain );
      if( nextDt < dtRemaining )
      {
        // better to do two equal steps than one big and one small (even potentially tiny)
        if( nextDt * 2 > dtRemaining )
        {
          nextDt = dtRemaining / 2;
          GEOS_LOG_LEVEL_RANK_0_ON_GROUP( logInfo::Convergence,
                                          GEOS_FMT( "{}: shortening time step to {} to cover remaining time {} in two steps",
                                                    getName(), nextDt, dtRemaining ),
                                          m_nonlinearSolverParameters );
        }
      }
      else
      {
        nextDt = dtRemaining;
        GEOS_LOG_LEVEL_RANK_0_ON_GROUP( logInfo::Convergence,
                                        GEOS_FMT( "{}: shortening time step to {} to match remaining time", getName(), nextDt ),
                                        m_nonlinearSolverParameters );
      }
    }

    if( dtRemaining > 0.0 )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: sub-step = {}, accepted dt = {}, next dt = {}, remaining dt = {}",
                                       getName(), subStep, dtAccepted, nextDt, dtRemaining ) );
    }
  }
  if( dtRemaining > 0.0 )
  {
    real64 const lastSubStepDt = numOfSubSteps > 0 ? subStepDts[numOfSubSteps - 1] : 0.0;
    real64 const lastSubStepStart = time_n + ( dt - dtRemaining ) - lastSubStepDt;
    // number of sub-steps still needed at the size of the last one
    integer const subStepsLeft = lastSubStepDt > 0.0 ? static_cast< integer >( std::ceil( dtRemaining / lastSubStepDt ) ) : 0;
    GEOS_ERROR( GEOS_FMT( "Reached maximum allowed number of sub-steps ({}):\n"
                          "  - last sub-step:  started at {} s, {} s delta time\n"
                          "  - sub-steps left: {} ({} s of {} s)\n\n"
                          "Consider increasing maxSubSteps in NonlinearSolverParameters, or lowering maxEventDt of the event "
                          "that runs this solver.",
                          maxSubSteps, lastSubStepStart, lastSubStepDt, subStepsLeft, dtRemaining, dt ),
                getDataContext() );
  }

  // Decide what to do with the next Dt for the event running the solver.
  m_nextDt = setNextDt( time_n + dt, nextDt, domain );

  logEndOfCycleInformation( cycleNumber, numOfSubSteps, subStepDts );

  return false;
}

void PhysicsSolverBase::logEndOfCycleInformation( integer const cycleNumber,
                                                  integer const numOfSubSteps,
                                                  stdVector< real64 > const & subStepDts ) const
{
  LogPart logpart( "TIMESTEP", MpiWrapper::commRank() == 0 );
  logpart.addEndDescription( "- Cycle ", cycleNumber );
  logpart.addEndDescription( "- N substeps ", numOfSubSteps );

  std::stringstream logMessage;
  for( integer i = 0; i < numOfSubSteps; ++i )
  {
    if( i > 0 )
    {
      logMessage << ", ";
    }
    logMessage << subStepDts[i] << " " << units::getSymbol( units::Unit::Time );
  }

  if( logMessage.rdbuf()->in_avail() == 0 )
    logMessage << "/";

  logpart.addEndDescription( "- substep dts ", logMessage.str() );
  logpart.end();

  if( isLogLevelActive< logInfo::SolverExecutionDetails >( getLogLevel()))
    getIterationStats().outputStatistics();
}

real64 PhysicsSolverBase::setNextDt( real64 const & GEOS_UNUSED_PARAM( currentTime ),
                                     real64 const & currentDt,
                                     DomainPartition & domain )
{
  real64 const nextDtIter  = setNextDtBasedOnIterNumber( currentDt );
  GEOS_LOG_LEVEL_RANK_0_ON_GROUP( logInfo::TimeStep,
                                  GEOS_FMT( "{}: next time step based on number of iterations = {}", getName(), nextDtIter ),
                                  m_nonlinearSolverParameters );
  real64 const nextDtStateChange = setNextDtBasedOnStateChange( currentDt, domain );
  GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                         GEOS_FMT( "{}: next time step based on state change = {}", getName(), nextDtStateChange ));

  if( nextDtIter < nextDtStateChange )      // time step size decided based on convergence
  {
    if( nextDtIter > currentDt )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: time-step required will be increased based on number of iterations.",
                                       getName() ) );
    }
    else if( nextDtIter < currentDt )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: time-step required will be decreased based on number of iterations.",
                                       getName() ) );
    }
    else
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: time-step required will be kept the same based on number of iterations.",
                                       getName() ) );
    }
  }
  else         // time step size decided based on state change
  {
    if( nextDtStateChange > currentDt )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: time-step required will be increased based on state change.",
                                       getName()));
    }
    else if( nextDtStateChange < currentDt )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: time-step required will be decreased based on state change.",
                                       getName()));
    }
    else
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: time-step required will be kept the same based on state change.",
                                       getName()));
    }
  }

  real64 nextDt = LvArray::math::min( nextDtIter, nextDtStateChange );

  if( m_numTimestepsSinceLastDtCut >= 0 )
  {
    // Increase counter to indicate how many steps since the last timestep cut
    m_numTimestepsSinceLastDtCut++;

    integer const minTimeStepIncreaseInterval = m_nonlinearSolverParameters.minTimeStepIncreaseInterval();
    if( m_numTimestepsSinceLastDtCut < minTimeStepIncreaseInterval )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::TimeStep,
                             GEOS_FMT( "{}: time-step size will capped at {} s since it's been {} steps since last cut.",
                                       getName(), currentDt, m_numTimestepsSinceLastDtCut ) );
      nextDt = LvArray::math::min( nextDt, currentDt );
    }
    else
    {
      // Reset the counter
      m_numTimestepsSinceLastDtCut = -1;
    }
  }

  return nextDt;
}

real64 PhysicsSolverBase::setNextDtBasedOnStateChange( real64 const & currentDt,
                                                       DomainPartition & domain )
{
  GEOS_UNUSED_VAR( currentDt, domain );
  return LvArray::NumericLimits< real64 >::max; // i.e., not implemented
}

real64 PhysicsSolverBase::setNextDtBasedOnIterNumber( real64 const & currentDt )
{
  integer & newtonIter = m_nonlinearSolverParameters.m_numNewtonIterations;
  integer const iterDecreaseLimit = m_nonlinearSolverParameters.timeStepDecreaseIterLimit();
  integer const iterIncreaseLimit = m_nonlinearSolverParameters.timeStepIncreaseIterLimit();

  real64 nextDt = 0;
  if( newtonIter < iterIncreaseLimit )
  {
    // Easy convergence, let's increase the time-step.
    nextDt = currentDt * m_nonlinearSolverParameters.timeStepIncreaseFactor();

    GEOS_LOG_LEVEL_RANK_0_ON_GROUP( logInfo::TimeStep,
                                    GEOS_FMT( "{}: number of iterations = {} is less than {}, next time step = {} (increase)",
                                              getName(), newtonIter, iterIncreaseLimit, nextDt ),
                                    m_nonlinearSolverParameters );
  }
  else if( newtonIter > iterDecreaseLimit )
  {
    // Tough convergence let us make the time-step smaller!
    nextDt = currentDt * m_nonlinearSolverParameters.timeStepDecreaseFactor();

    GEOS_LOG_LEVEL_RANK_0_ON_GROUP( logInfo::TimeStep,
                                    GEOS_FMT( "{}: number of iterations = {} is more than {}, next time step = {} (decrease)",
                                              getName(), newtonIter, iterDecreaseLimit, nextDt ),
                                    m_nonlinearSolverParameters );
  }
  else
  {
    nextDt = currentDt;

    GEOS_LOG_LEVEL_RANK_0_ON_GROUP( logInfo::TimeStep,
                                    GEOS_FMT( "{}: number of iterations = {} is between {} and {}, next time step = {} (no change)",
                                              getName(), newtonIter, iterIncreaseLimit, iterDecreaseLimit, nextDt ),
                                    m_nonlinearSolverParameters );
  }
  return nextDt;
}

real64 PhysicsSolverBase::linearImplicitStep( real64 const & time_n,
                                              real64 const & dt,
                                              integer const cycleNumber,
                                              DomainPartition & domain )
{
  // call setup for physics solver. Pre step allocations etc.
  // TODO: Nonlinear step does not call its own setup, need to decide on consistent behavior
  implicitStepSetup( time_n, dt, domain );

  {
    Timer timer( m_timers.get_inserted( "assemble" ) );

    // zero out matrix/rhs before assembly
    m_localMatrix.zero();
    m_rhs.zero();

    arrayView1d< real64 > const localRhs = m_rhs.open();

    // call assemble to fill the matrix and the rhs
    assembleSystem( time_n,
                    dt,
                    domain,
                    m_dofManager,
                    m_localMatrix.toViewConstSizes(),
                    localRhs );

    // apply boundary conditions to system
    applyBoundaryConditions( time_n,
                             dt,
                             domain,
                             m_dofManager,
                             m_localMatrix.toViewConstSizes(),
                             localRhs );

    m_rhs.close();

    if( m_assemblyCallback )
    {
      // Make a copy of LA objects and ship off to the callback
      array1d< real64 > localRhsCopy( m_rhs.localSize() );
      localRhsCopy.setValues< parallelDevicePolicy<> >( m_rhs.values() );
      m_assemblyCallback( m_localMatrix.exportCRS(), std::move( localRhsCopy ) );
    }
  }

  {
    Timer timer( m_timers.get_inserted( "linear solver total" ) );

    {
      Timer timer_create( m_timers.get_inserted( "linear solver create" ) );

      // Finalize native assembly, or copy the CRS fallback for this backend.
      m_localMatrix.finishAssembly();
    }

    debugOutputSystem( time_n, cycleNumber, 0, m_matrix, m_rhs );

    solveLinearSystem( m_dofManager, m_matrix, m_rhs, m_solution,
                       cycleNumber, 0 );
  }

  getIterationStats().updateNonlinearIteration( m_linearSolverResult.numIterations );

  debugOutputSolution( 0.0, 0, 0, m_solution );

  {
    Timer timer( m_timers.get_inserted( "apply solution" ) );

    // apply the system solution to the fields/variables
    applySystemSolution( m_dofManager, m_solution.values(), 1.0, dt, domain );
  }

  {
    Timer timer( m_timers.get_inserted( "update state" ) );

    // update non-primary variables (constitutive models)
    updateState( domain );
  }

  // final step for completion of timestep. typically secondary variable updates and cleanup.
  implicitStepComplete( time_n, dt, domain );

  // return the achieved timestep
  return dt;
}


bool PhysicsSolverBase::lineSearch( real64 const & time_n,
                                    real64 const & dt,
                                    integer const cycleNumber,
                                    integer const newtonIter,
                                    DomainPartition & domain,
                                    DofManager const & dofManager,
                                    AssemblyMatrixView const & localMatrix,
                                    ParallelVector & rhs,
                                    ParallelVector & solution,
                                    real64 const scaleFactor,
                                    real64 & lastResidual )
{
  Timer timer( m_timers.get_inserted( "line search" ) );

  integer const maxNumberLineSearchCuts = m_nonlinearSolverParameters.m_lineSearchMaxCuts;
  real64 const lineSearchCutFactor = m_nonlinearSolverParameters.m_lineSearchCutFactor;

  // flag to determine if we should solve the system and apply the solution. If the line
  // search fails we just bail.
  bool lineSearchSuccess = false;

  real64 residualNorm = lastResidual;

  // scale factor is value applied to the previous solution. In this case we want to
  // subtract a portion of the previous solution.
  real64 localScaleFactor = -scaleFactor;
  // scale currently applied to the solution, and the scale the schedule asks for.
  // They differ only after a rejected trial, which is not applied.
  real64 cumulativeScale = scaleFactor;
  real64 targetScale = scaleFactor;

  // main loop for the line search.
  for( integer lineSearchIteration = 0; lineSearchIteration < maxNumberLineSearchCuts; ++lineSearchIteration )
  {
    // cut the scale factor by half. This means that the scale factors will
    // have values of -0.5, -0.25, -0.125, ...
    localScaleFactor *= lineSearchCutFactor;
    targetScale += localScaleFactor;
    // increment from the state that is actually applied. Equal to localScaleFactor
    // unless an earlier trial was rejected.
    real64 const deltaScaleFactor = targetScale - cumulativeScale;

    if( !checkSystemSolution( domain, dofManager, solution.values(), deltaScaleFactor ) )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::LineSearch,
                             GEOS_FMT( "        Line search {}, solution check failed", lineSearchIteration ) );
      continue;
    }

    applySystemSolution( dofManager, solution.values(), deltaScaleFactor, dt, domain );
    cumulativeScale = targetScale;

    // update non-primary variables (constitutive models)
    updateState( domain );

    // re-assemble system
    localMatrix.zero();
    rhs.zero();

    arrayView1d< real64 > const localRhs = rhs.open();
    assembleSystem( time_n, dt, domain, dofManager, localMatrix, localRhs );
    applyBoundaryConditions( time_n, dt, domain, dofManager, localMatrix, localRhs );
    rhs.close();

    GEOS_LOG_LEVEL_RANK_0( logInfo::LineSearch,
                           GEOS_FMT( "        Line search @ {:0.3f}:      ", cumulativeScale ));

    // get residual norm
    residualNorm = calculateResidualNorm( time_n, dt, domain, dofManager, rhs.values() );
    updateAndWriteConvergenceStep( time_n, dt, cycleNumber, newtonIter );

    GEOS_LOG_LEVEL_RANK_0( logInfo::LineSearch,
                           GEOS_FMT( "        ( R ) = ( {:4.2e} )", residualNorm ) );

    // if the residual norm is less than the last residual, we can proceed to the
    // solution step
    if( residualNorm < lastResidual )
    {
      lineSearchSuccess = true;
      break;
    }
  }

  lastResidual = residualNorm;
  return lineSearchSuccess;
}

bool PhysicsSolverBase::lineSearchWithParabolicInterpolation( real64 const & time_n,
                                                              real64 const & dt,
                                                              integer const cycleNumber,
                                                              integer const newtonIter,
                                                              DomainPartition & domain,
                                                              DofManager const & dofManager,
                                                              AssemblyMatrixView const & localMatrix,
                                                              ParallelVector & rhs,
                                                              ParallelVector & solution,
                                                              real64 const scaleFactor,
                                                              real64 & lastResidual,
                                                              real64 & residualNormT )
{
  Timer timer( m_timers.get_inserted( "line search" ) );

  bool lineSearchSuccess = true;

  integer const maxNumberLineSearchCuts = m_nonlinearSolverParameters.m_lineSearchMaxCuts;

  real64 const sigma1 = 0.5;
  real64 const alpha = 1.e-4;

  // scale currently applied to the solution; only updated when a trial is applied
  real64 localScaleFactor = scaleFactor;
  real64 lamm = scaleFactor;
  real64 lamc = localScaleFactor;
  integer lineSearchIteration = 0;
  // trial steps rejected by checkSystemSolution; they also count against the cut limit
  integer numRejectedTrials = 0;

  real64 residualNorm0 = lastResidual;

  real64 ff0 = residualNorm0*residualNorm0;
  real64 ffT = residualNormT*residualNormT;
  real64 ffm = ffT;
  real64 cumulativeScale = scaleFactor;

  while( residualNormT >= (1.0 - alpha*localScaleFactor)*residualNorm0 )
  {
    // Apply the three point parabolic model
    real64 trialScaleFactor;
    if( lineSearchIteration == 0 )
    {
      trialScaleFactor = localScaleFactor * sigma1;
    }
    else
    {
      trialScaleFactor = interpolation::parabolicInterpolationThreePoints( lamc, lamm, ff0, ffT, ffm );
    }

    // A trial that gives an inadmissible state is not applied. Shorten the step taken from
    // the applied state instead, so the books on lambda stay consistent and the number of
    // attempts is bounded by the cut limit.
    bool admissible = checkSystemSolution( domain, dofManager, solution.values(), trialScaleFactor - localScaleFactor );
    while( !admissible && numRejectedTrials < maxNumberLineSearchCuts )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::LineSearch,
                             GEOS_FMT( "        Line search {}, solution check failed", lineSearchIteration ) );
      ++numRejectedTrials;
      trialScaleFactor = localScaleFactor + sigma1 * ( trialScaleFactor - localScaleFactor );
      admissible = checkSystemSolution( domain, dofManager, solution.values(), trialScaleFactor - localScaleFactor );
    }
    if( !admissible )
    {
      lineSearchSuccess = false;
      break;
    }

    // Update x; keep the books on lambda
    real64 const deltaLocalScaleFactor = ( trialScaleFactor - localScaleFactor );
    localScaleFactor = trialScaleFactor;
    cumulativeScale += deltaLocalScaleFactor;

    applySystemSolution( dofManager, solution.values(), deltaLocalScaleFactor, dt, domain );

    updateState( domain );

    lamm = lamc;
    lamc = localScaleFactor;

    // Keep the books on the function norms

    // re-assemble system
    // TODO: add a flag to avoid a completely useless Jacobian computation: rhs is enough
    localMatrix.zero();
    rhs.zero();

    arrayView1d< real64 > const localRhs = rhs.open();
    assembleSystem( time_n, dt, domain, dofManager, localMatrix, localRhs );
    applyBoundaryConditions( time_n, dt, domain, dofManager, localMatrix, localRhs );
    rhs.close();

    if( MpiWrapper::commRank()==0 )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::LineSearch,
                             GEOS_FMT( "        Line search @ {:0.3f}:      ", cumulativeScale ) );
    }
    // get residual norm
    residualNormT = calculateResidualNorm( time_n, dt, domain, dofManager, rhs.values() );
    updateAndWriteConvergenceStep( time_n, dt, cycleNumber, newtonIter );

    GEOS_LOG_LEVEL_RANK_0( logInfo::ResidualNorm,
                           GEOS_FMT( "        ( R ) = ( {:4.2e} )", residualNormT ) );

    ffm = ffT;
    ffT = residualNormT*residualNormT;
    lineSearchIteration += 1;

    if( lineSearchIteration > maxNumberLineSearchCuts )
    {
      lineSearchSuccess = false;
      break;
    }
  }

  lastResidual = residualNormT;

  return lineSearchSuccess;
}


real64 PhysicsSolverBase::eisenstatWalker( real64 const newNewtonNorm,
                                           real64 const oldNewtonNorm,
                                           LinearSolverParameters::Krylov const & krylovParams )
{
  real64 normRatio = std::min( newNewtonNorm / oldNewtonNorm, 1.0 );
  real64 newKrylovTol = krylovParams.adaptiveGamma * std::pow( normRatio, krylovParams.adaptiveExponent );
  // the following is a safeguard to avoid too sharp tolerance reduction
  // the bound is the quadratic reduction wrt previous value
  real64 altKrylovTol = std::pow( krylovParams.relTolerance, 2.0 );

  real64 krylovTol = std::max( newKrylovTol, altKrylovTol );
  krylovTol = std::min( krylovTol, krylovParams.weakestTol );
  krylovTol = std::max( krylovTol, krylovParams.strongestTol );

  GEOS_LOG_LEVEL_RANK_0( logInfo::LinearSolver,
                         GEOS_FMT( "        Adaptive linear tolerance = {:4.2e} (norm ratio = {:4.2e}, old tolerance = {:4.2e}, new tolerance = {:4.2e}, safeguard = {:4.2e})",
                                   krylovTol, normRatio, krylovParams.relTolerance, newKrylovTol, altKrylovTol ) );

  return krylovTol;
}

real64 PhysicsSolverBase::nonlinearImplicitStep( real64 const & time_n,
                                                 real64 const & dt,
                                                 integer const cycleNumber,
                                                 DomainPartition & domain )
{
  GEOS_MARK_FUNCTION;
  // dt may be cut during the course of this step, so we are keeping a local
  // value to track the achieved dt for this step.
  real64 stepDt = dt;

  integer const maxNumberDtCuts = m_nonlinearSolverParameters.m_maxTimeStepCuts;
  real64 const dtCutFactor = m_nonlinearSolverParameters.m_timeStepCutFactor;

  bool const allowNonConverged = m_nonlinearSolverParameters.m_allowNonConverged > 0;

  integer & dtAttempt = m_nonlinearSolverParameters.m_numTimeStepAttempts;

  integer const & maxConfigurationIter = m_nonlinearSolverParameters.m_maxNumConfigurationAttempts;

  integer & configurationLoopIter = m_nonlinearSolverParameters.m_numConfigurationAttempts;

  bool isConfigurationLoopConverged = false;

  // outer loop attempts to apply full timestep, and managed the cutting of the timestep if
  // required.
  for( dtAttempt = 0; dtAttempt < maxNumberDtCuts; ++dtAttempt )
  {
    // reset the solver state, since we are restarting the time step
    if( dtAttempt > 0 )
    {
      Timer timer( m_timers.get_inserted( "reset state" ) );

      resetStateToBeginningOfStep( domain );
      resetConfigurationToBeginningOfStep( domain );
    }

    // it's the simplest configuration that can be attempted whenever Newton's fails as a last resource.
    bool attemptedSimplestConfiguration = false;

    // Configuration loop
    for( configurationLoopIter = 0; configurationLoopIter < maxConfigurationIter; ++configurationLoopIter )
    {
      if( isLogLevelActive< logInfo::NonlinearSolver >( getLogLevel() ) )
      {
        outputConfigurationStatistics( domain );
      }

      bool const isNewtonConverged = solveNonlinearSystem( time_n,
                                                           stepDt,
                                                           cycleNumber,
                                                           domain );

      if( isNewtonConverged )
      {
        isConfigurationLoopConverged = updateConfiguration( domain, configurationLoopIter );

        if( isConfigurationLoopConverged )
        {
          break; // get out of configuration loop coz everything converged.
        }
        else
        {
          // increment the solver statistics for reporting purposes
          getIterationStats().incrementConfigIteration();
          GEOS_LOG_LEVEL_RANK_0( logInfo::NonlinearSolver,
                                 "---------- Configuration did not converge. Testing new configuration. ----------" );
        }
      }
      else if( !attemptedSimplestConfiguration )
      {
        resetStateToBeginningOfStep( domain );
        bool const breakLoop = resetConfigurationToDefault( domain );
        attemptedSimplestConfiguration = true;
        if( breakLoop )
        {
          break;
        }
        else
        {
          GEOS_LOG_LEVEL_RANK_0( logInfo::NonlinearSolver,
                                 "---------- Restarting Newton loop using default configuration. ----------" );
        }
      }
      else
      {
        break; // get out of configuration loop and cut the time-step if you can.
      }

    }  // end of configuration loop

    if( isConfigurationLoopConverged )
    {
      // get out of outer loop
      break;
    }
    else
    {
      // cut timestep, go back to beginning of step and restart the Newton loop
      stepDt *= dtCutFactor;
      m_numTimestepsSinceLastDtCut = 0;
      GEOS_LOG_LEVEL_RANK_0 ( logInfo::TimeStep, GEOS_FMT( "New dt = {}", stepDt ) );

      // notify the solver statistics counter that this is a time step cut
      getIterationStats().updateTimeStepCut();
      getIterationStats().writeIterationStatsToTable();
    }
  } // end of outer loop (dt chopping strategy)

  if( !isConfigurationLoopConverged )
  {
    GEOS_LOG_RANK_0( "Convergence not achieved." );

    if( allowNonConverged )
    {
      GEOS_LOG_RANK_0( "The accepted solution may be inaccurate." );
    }
    else
    {
      GEOS_ERROR( "Nonconverged solutions not allowed. Terminating...", getDataContext()  );
    }
  }

  // return the achieved timestep
  return stepDt;
}

bool PhysicsSolverBase::solveNonlinearSystem( real64 const & time_n,
                                              real64 const & stepDt,
                                              integer const cycleNumber,
                                              DomainPartition & domain )
{
  integer const maxNewtonIter = m_nonlinearSolverParameters.m_maxIterNewton;
  integer & dtAttempt = m_nonlinearSolverParameters.m_numTimeStepAttempts;
  integer & configurationLoopIter = m_nonlinearSolverParameters.m_numConfigurationAttempts;
  integer const minNewtonIter = m_nonlinearSolverParameters.m_minIterNewton;
  real64 const newtonTol = m_nonlinearSolverParameters.m_newtonTol;

  // keep residual from previous iteration in case we need to do a line search
  real64 lastResidual = 1e99;
  integer & newtonIter = m_nonlinearSolverParameters.m_numNewtonIterations;
  real64 scaleFactor = 1.0;

  bool isNewtonConverged = false;

  for( newtonIter = 0; newtonIter < maxNewtonIter; ++newtonIter )
  {

    GEOS_LOG_LEVEL_RANK_0( logInfo::NonlinearSolver,
                           GEOS_FMT( "  Attempt: {:2}, ConfigurationIter: {:2}, NewtonIter: {:2}",
                                     dtAttempt, configurationLoopIter, newtonIter ));

    {
      Timer timer( m_timers.get_inserted( "assemble" ) );

      // We sync the nonlinear convergence history. The coupled solver parameters are the one being
      // used. We want to propagate the info to subsolvers. It can be important for solvers that
      // have special treatment for specific iterations.
      synchronizeNonlinearSolverParameters();

      // zero out matrix/rhs before assembly
      m_localMatrix.zero();
      m_rhs.zero();

      arrayView1d< real64 > const localRhs = m_rhs.open();

      // call assemble to fill the matrix and the rhs
      assembleSystem( time_n,
                      stepDt,
                      domain,
                      m_dofManager,
                      m_localMatrix.toViewConstSizes(),
                      localRhs );

      // apply boundary conditions to system
      applyBoundaryConditions( time_n,
                               stepDt,
                               domain,
                               m_dofManager,
                               m_localMatrix.toViewConstSizes(),
                               localRhs );

      m_rhs.close();

      if( m_assemblyCallback )
      {
        // Make a copy of LA objects and ship off to the callback
        array1d< real64 > localRhsCopy( m_rhs.localSize() );
        localRhsCopy.setValues< parallelDevicePolicy<> >( m_rhs.values() );
        m_assemblyCallback( m_localMatrix.exportCRS(), std::move( localRhsCopy ) );
      }
      m_localMatrix.closeNativeAssembly();
    }

    real64 residualNorm = 0;
    {
      Timer timer( m_timers.get_inserted( "convergence check" ) );

      // get residual norm
      residualNorm = calculateResidualNorm( time_n, stepDt, domain, m_dofManager, m_rhs.values() );

      GEOS_LOG_LEVEL_RANK_0( logInfo::ResidualNorm,
                             GEOS_FMT( "        ( R ) = ( {:4.2e} )", residualNorm ) );
      getConvergenceStats().setResidualValue( "R", residualNorm );
      updateAndWriteConvergenceStep( time_n, stepDt, cycleNumber, newtonIter );
    }

    // if the residual norm is less than the Newton tolerance we denote that we have
    // converged and break from the Newton loop immediately.
    if( residualNorm < newtonTol && newtonIter >= minNewtonIter )
    {
      isNewtonConverged = true;
      break;
    }

    // if the residual norm is above the max allowed residual norm, we break from
    // the Newton loop to avoid crashes due to Newton divergence
    if( residualNorm > m_nonlinearSolverParameters.m_maxAllowedResidualNorm )
    {
      string const maxAllowedResidualNormString = NonlinearSolverParameters::viewKeysStruct::maxAllowedResidualNormString();
      GEOS_LOG_LEVEL_RANK_0( logInfo::Convergence,
                             GEOS_FMT( "    The residual norm is above the {} of {}. Newton loop terminated.",
                                       maxAllowedResidualNormString,
                                       m_nonlinearSolverParameters.m_maxAllowedResidualNorm )  );
      isNewtonConverged = false;
      break;
    }

    // do line search in case residual has increased
    if( m_nonlinearSolverParameters.m_lineSearchAction != NonlinearSolverParameters::LineSearchAction::None
        && residualNorm > lastResidual * m_nonlinearSolverParameters.m_lineSearchResidualFactor
        && newtonIter >= m_nonlinearSolverParameters.m_lineSearchStartingIteration )
    {
      bool lineSearchSuccess = false;
      m_localMatrix.beginAssembly();
      if( m_nonlinearSolverParameters.m_lineSearchInterpType == NonlinearSolverParameters::LineSearchInterpolationType::Linear )
      {
        residualNorm = lastResidual;
        lineSearchSuccess = lineSearch( time_n,
                                        stepDt,
                                        cycleNumber,
                                        newtonIter,
                                        domain,
                                        m_dofManager,
                                        m_localMatrix.toViewConstSizes(),
                                        m_rhs,
                                        m_solution,
                                        scaleFactor,
                                        residualNorm );
      }
      else
      {
        lineSearchSuccess = lineSearchWithParabolicInterpolation( time_n,
                                                                  stepDt,
                                                                  cycleNumber,
                                                                  newtonIter,
                                                                  domain,
                                                                  m_dofManager,
                                                                  m_localMatrix.toViewConstSizes(),
                                                                  m_rhs,
                                                                  m_solution,
                                                                  scaleFactor,
                                                                  lastResidual,
                                                                  residualNorm );
      }

      m_localMatrix.closeNativeAssembly();
      if( !lineSearchSuccess )
      {
        if( m_nonlinearSolverParameters.m_lineSearchAction == NonlinearSolverParameters::LineSearchAction::Attempt )
        {
          GEOS_LOG_LEVEL_RANK_0( logInfo::LineSearch,
                                 "        Line search failed to produce reduced residual. Accepting iteration." );
        }
        else if( m_nonlinearSolverParameters.m_lineSearchAction == NonlinearSolverParameters::LineSearchAction::Require )
        {
          // if line search failed, then break out of the main Newton loop. Timestep will be cut.
          GEOS_LOG_LEVEL_RANK_0( logInfo::LineSearch,
                                 "        Line search failed to produce reduced residual. Exiting Newton Loop." );
          break;
        }
      }
    }

    {
      Timer timer( m_timers.get_inserted( "linear solver total" ) );

      // if using adaptive Krylov tolerance scheme, update tolerance.
      LinearSolverParameters::Krylov & krylovParams = m_linearSolverParameters.get().krylov;
      if( krylovParams.useAdaptiveTol )
      {
        krylovParams.relTolerance = newtonIter > 0 ? eisenstatWalker( residualNorm, lastResidual, krylovParams ) : krylovParams.weakestTol;
      }

      {
        Timer timer_setup( m_timers.get_inserted( "linear solver create" ) );

        // Finalize native assembly, or copy the CRS fallback for this backend.
        m_localMatrix.finishAssembly();
      }

      // Output the linear system matrix/rhs for debugging purposes
      debugOutputSystem( time_n, cycleNumber, newtonIter, m_matrix, m_rhs );

      // Solve the linear system
      solveLinearSystem( m_dofManager, m_matrix, m_rhs, m_solution,
                         cycleNumber, newtonIter );

      // Increment the solver statistics for reporting purposes
      getIterationStats().updateNonlinearIteration( m_linearSolverResult.numIterations );

      // Output the linear system solution for debugging purposes
      debugOutputSolution( time_n, cycleNumber, newtonIter, m_solution );

      // Do not allow non converged linear solver - cut time step
      if( !m_allowNonConvergedLinearSolverSolution && m_linearSolverResult.status == LinearSolverResult::Status::NotConverged )
      {
        return false;
      }
    }

    {
      Timer timer( m_timers.get_inserted( "apply solution" ) );

      // Compute the scaling factor for the Newton update
      scaleFactor = scalingForSystemSolution( domain, m_dofManager, m_solution.values() );

      GEOS_LOG_LEVEL_RANK_0( logInfo::Solution,
                             GEOS_FMT( "        {}: Global solution scaling factor = {}", getName(), scaleFactor ) );

      if( !checkSystemSolution( domain, m_dofManager, m_solution.values(), scaleFactor ) )
      {
        // TODO try chopping (similar to line search)
        GEOS_LOG_RANK_0( GEOS_FMT( "    {}: Solution check failed. Newton loop terminated.", getName()) );
        break;
      }

      // apply the system solution to the fields/variables
      applySystemSolution( m_dofManager, m_solution.values(), scaleFactor, stepDt, domain );
    }

    {
      Timer timer( m_timers.get_inserted( "update state" ) );

      // update non-primary variables (constitutive models)
      updateState( domain );
    }

    lastResidual = residualNorm;
  }

  return isNewtonConverged;
}

real64 PhysicsSolverBase::explicitStep( real64 const & GEOS_UNUSED_PARAM( time_n ),
                                        real64 const & GEOS_UNUSED_PARAM( dt ),
                                        integer const GEOS_UNUSED_PARAM( cycleNumber ),
                                        DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  GEOS_THROW( "PhysicsSolverBase::ExplicitStep called!. Should be overridden.", geos::RuntimeError );
  return 0;
}

void PhysicsSolverBase::implicitStepSetup( real64 const & GEOS_UNUSED_PARAM( time_n ),
                                           real64 const & GEOS_UNUSED_PARAM( dt ),
                                           DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  // clean the solution history
  while( m_solutionHistory.size() > 0 )
  {
    m_solutionHistory.eraseArray( 0 );
  }
}

void PhysicsSolverBase::setupDofs( DomainPartition const & GEOS_UNUSED_PARAM( domain ),
                                   DofManager & GEOS_UNUSED_PARAM( dofManager ) ) const
{
  GEOS_ERROR( "PhysicsSolverBase::setupDofs called!. Should be overridden." );
}

void PhysicsSolverBase::setupSystem( DomainPartition & domain,
                                     DofManager & dofManager,
                                     AssemblyMatrix & localMatrix,
                                     ParallelVector & rhs,
                                     ParallelVector & solution,
                                     bool const setSparsity )
{
  GEOS_MARK_FUNCTION;

  // The assembly matrix is bound to this solver's backend matrix below, so it must be
  // this solver's own owner: binding another owner would leave it without native storage.
  GEOS_ASSERT_MSG( &localMatrix == &m_localMatrix,
                   "setupSystem must receive the solver's own assembly matrix" );

  dofManager.setDomain( domain );

  {
    GEOS_MARK_SCOPE( setupDofsAndReorder );
    setupDofs( domain, dofManager );
    dofManager.reorderByRank();
  }
  localMatrix.bind( m_matrix, dofManager.numLocalDofs(), MPI_COMM_GEOS );

  if( setSparsity )
  {
    bool const deviceSafe = supportsNativeDeviceAssembly();
    bool assimilated = false;
    if( deviceSparsityEnabled() && AssemblyMatrix::nativeStorageEnabled( deviceSafe ) )
    {
      DeviceSparsityPattern devicePattern;
      bool built = false;
      {
        GEOS_MARK_SCOPE( setSparsityPatternDevice );
        built = setSparsityPatternOnDevice( domain, dofManager, localMatrix, devicePattern );
      }
      if( built )
      {
        if( deviceSparsityCheckEnabled() )
        {
          checkDeviceSparsityPattern( domain, dofManager, localMatrix, devicePattern );
        }
        GEOS_MARK_SCOPE( assimilatePattern );
        assimilated = localMatrix.assimilate( std::move( devicePattern ), deviceSafe );
      }
    }
    if( !assimilated )
    {
      SparsityPattern< globalIndex > pattern;
      {
        GEOS_MARK_SCOPE( setSparsityPatternHost );
        setSparsityPattern( domain, dofManager, localMatrix, pattern );
      }
      GEOS_MARK_SCOPE( assimilatePattern );
      localMatrix.assimilate< parallelDevicePolicy<> >( std::move( pattern ), deviceSafe );
    }
    if( getLogLevel() >= 1 )
    {
      // Which storage the matrix is assembled into, so that a silent fallback is visible.
      string storage = "native HYPRE storage";
      if( !localMatrix.usesNativeStorage() )
      {
        if( !assemblyMatrixDetail::HasNativeAssembly< ParallelMatrix >::value )
        {
          storage = "CRS fallback (the linear algebra backend has no native assembly)";
        }
        else if( !AssemblyMatrix::nativeStorageEnabled( true ) )
        {
          storage = "CRS fallback (GEOS_HYPRE_DIRECT_ASSEMBLY=0)";
        }
        else
        {
          storage = "CRS fallback (host-side matrix writers)";
        }
      }
      GEOS_LOG_RANK_0( GEOS_FMT( "{}: sparse matrix assembly: {}", this->getName(), storage ) );
    }
  }
  localMatrix.setName( this->getName() + "/matrix" );

  rhs.setName( this->getName() + "/rhs" );
  rhs.create( dofManager.numLocalDofs(), MPI_COMM_GEOS );

  solution.setName( this->getName() + "/solution" );
  solution.create( dofManager.numLocalDofs(), MPI_COMM_GEOS );
}

bool PhysicsSolverBase::setSparsityPatternOnDevice( DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                                    DofManager & GEOS_UNUSED_PARAM( dofManager ),
                                                    AssemblyMatrix & GEOS_UNUSED_PARAM( localMatrix ),
                                                    DeviceSparsityPattern & GEOS_UNUSED_PARAM( pattern ),
                                                    ExtraSparsityEntries const & GEOS_UNUSED_PARAM( extra ) )
{
  return false;
}

PhysicsSolverBase::ExtraSparsityEntries
PhysicsSolverBase::extraSparsityEntries( DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                         DofManager & GEOS_UNUSED_PARAM( dofManager ) )
{
  return {};
}

bool PhysicsSolverBase::deviceSparsityEnabled()
{
  // GEOS_DEVICE_SPARSITY=0 builds every sparsity pattern with the host code. Read on every call so that tests can toggle it.
  char const * const value = std::getenv( "GEOS_DEVICE_SPARSITY" );
  return !( value != nullptr && ( std::strcmp( value, "0" ) == 0 || std::strcmp( value, "off" ) == 0 ||
                                  std::strcmp( value, "false" ) == 0 ) );
}

bool PhysicsSolverBase::deviceSparsityCheckEnabled()
{
  char const * const value = std::getenv( "GEOS_CHECK_DEVICE_SPARSITY" );
  return value != nullptr && std::strcmp( value, "1" ) == 0;
}

void PhysicsSolverBase::checkDeviceSparsityPattern( DomainPartition & domain,
                                                    DofManager & dofManager,
                                                    AssemblyMatrix & localMatrix,
                                                    DeviceSparsityPattern & devicePattern )
{
  // Debugging aid: build the host pattern too and require the two to be identical.
  SparsityPattern< globalIndex > hostPattern;
  setSparsityPattern( domain, dofManager, localMatrix, hostPattern );
  hostPattern.compress();
  devicePattern.offsets.move( hostMemorySpace, false );
  devicePattern.columns.move( hostMemorySpace, false );
  GEOS_ERROR_IF_NE_MSG( hostPattern.numRows(), devicePattern.numRows(),
                        GEOS_FMT( "{}: the device sparsity pattern has a different number of rows", getName() ) );
  GEOS_ERROR_IF_NE_MSG( hostPattern.numNonZeros(), LvArray::integerConversion< localIndex >( devicePattern.columns.size() ),
                        GEOS_FMT( "{}: the device sparsity pattern has a different number of entries", getName() ) );
  localIndex numDifferentRows = 0;
  for( localIndex row = 0; row < hostPattern.numRows(); ++row )
  {
    arraySlice1d< globalIndex const > const hostColumns = hostPattern.getColumns( row );
    localIndex const first = devicePattern.offsets[row];
    localIndex const size = devicePattern.offsets[row + 1] - first;
    bool same = size == hostColumns.size();
    for( localIndex j = 0; same && j < size; ++j )
    {
      same = hostColumns[j] == devicePattern.columns[first + j];
    }
    numDifferentRows += same ? 0 : 1;
  }
  GEOS_ERROR_IF_NE_MSG( numDifferentRows, 0,
                        GEOS_FMT( "{}: the device sparsity pattern differs from the host pattern in some rows", getName() ) );
  GEOS_LOG_RANK_0( GEOS_FMT( "{}: the device sparsity pattern matches the host pattern", getName() ) );
  devicePattern.offsets.move( parallelDeviceMemorySpace, false );
  devicePattern.columns.move( parallelDeviceMemorySpace, false );
}

void PhysicsSolverBase::setSparsityPattern( DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                            DofManager & dofManager,
                                            AssemblyMatrix & GEOS_UNUSED_PARAM( localMatrix ),
                                            SparsityPattern< globalIndex > & pattern )
{
  dofManager.setSparsityPattern( pattern );
}

void PhysicsSolverBase::setSystemSetupTimestamp( Timestamp timestamp )
{
  m_systemSetupTimestamp = timestamp;

  std::ostringstream oss;
  m_dofManager.printFieldInfo( oss );
  GEOS_LOG_LEVEL( logInfo::Fields, oss.str());
}

bool PhysicsSolverBase::deferLinearSolverParametersPrint() const
{
#ifdef GEOS_USE_HYPREDRV
  return hypre::hypredrive::shouldUse( getLinearSolverParameters() );
#else
  return false;
#endif
}

std::unique_ptr< PreconditionerBase< LAInterface > >
PhysicsSolverBase::createPreconditioner( DomainPartition & GEOS_UNUSED_PARAM( domain ) ) const
{
  // By default, do not create a preconditioner, one will be created internally inside LA backend
  return {};

  // TODO: refactor interfaces to always create preconditioner externally and pass to backends
  // return LAInterface::createPreconditioner( m_linearSolverParameters.get() );
}

void PhysicsSolverBase::assembleSystem( real64 const GEOS_UNUSED_PARAM( time ),
                                        real64 const GEOS_UNUSED_PARAM( dt ),
                                        DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                        DofManager const & GEOS_UNUSED_PARAM( dofManager ),
                                        AssemblyMatrixView const & GEOS_UNUSED_PARAM( localMatrix ),
                                        arrayView1d< real64 > const & GEOS_UNUSED_PARAM( localRhs ) )
{
  GEOS_ERROR( "PhysicsSolverBase::Assemble called!. Should be overridden." );
}

void PhysicsSolverBase::applyBoundaryConditions( real64 const GEOS_UNUSED_PARAM( time ),
                                                 real64 const GEOS_UNUSED_PARAM( dt ),
                                                 DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                                 DofManager const & GEOS_UNUSED_PARAM( dofManager ),
                                                 AssemblyMatrixView const & GEOS_UNUSED_PARAM( localMatrix ),
                                                 arrayView1d< real64 > const & GEOS_UNUSED_PARAM( localRhs ) )
{
  GEOS_ERROR( "PhysicsSolverBase::applyBoundaryConditions called!. Should be overridden." );
}

namespace
{

/**
 * @brief Helper for debug output of linear algebra objects (matrices and vectors)
 * @tparam T type of LA object (must have stream insertion and .write() implemented)
 * @param obj                the object to output
 * @param cycleNumber        event cycle number
 * @param nonlinearIteration nonlinear iteration number
 * @param filePrefix          short filename prefix (e.g. "mat")
 * @param screenName           long name for screen output (e.g. "System matrix")
 * @param toScreen           whether to print on screen
 * @param toFile             whether to write to file
 */
template< typename T >
void debugOutputLAObject( T const & obj,
                          real64 const & GEOS_UNUSED_PARAM( time ),
                          integer const cycleNumber,
                          integer const nonlinearIteration,
                          string const & filePrefix,
                          string const & screenName,
                          bool const toScreen,
                          bool const toFile )
{
  if( toScreen )
  {
    GEOS_LOG_RANK_0( GEOS_FMT( "{2:=>{1}}\n{0}:\n{2:=>{1}}", screenName, screenName.size() + 1, "" ) );
    GEOS_LOG( obj );
  }

  if( toFile )
  {
    string const filename = GEOS_FMT( "{}_{:06}_{:02}.mtx", filePrefix.c_str(), cycleNumber, nonlinearIteration );
    obj.write( filename, LAIOutputFormat::MATRIX_MARKET );
    GEOS_LOG_RANK_0( GEOS_FMT( "{} written to {}", screenName, filename ) );
  }
}

}

void PhysicsSolverBase::debugOutputSystem( real64 const & time,
                                           integer const cycleNumber,
                                           integer const nonlinearIteration,
                                           ParallelMatrix const & matrix,
                                           ParallelVector const & rhs ) const
{
  // special case when flag value > 2
  if( m_writeLinearSystem > 2 && cycleNumber < m_writeLinearSystem )
    return;

  debugOutputLAObject( matrix,
                       time,
                       cycleNumber,
                       nonlinearIteration,
                       getName() + "_mat",
                       "System matrix",
                       m_writeLinearSystem == 1,
                       m_writeLinearSystem >= 2 );

  debugOutputLAObject( rhs,
                       time,
                       cycleNumber,
                       nonlinearIteration,
                       getName() + "_rhs",
                       "System right-hand side",
                       m_writeLinearSystem == 1,
                       m_writeLinearSystem >= 2 );
}

void PhysicsSolverBase::debugOutputSolution( real64 const & time,
                                             integer const cycleNumber,
                                             integer const nonlinearIteration,
                                             ParallelVector const & solution ) const
{
  // special case when flag value > 2
  if( m_writeLinearSystem > 2 && cycleNumber < m_writeLinearSystem )
    return;

  debugOutputLAObject( solution,
                       time,
                       cycleNumber,
                       nonlinearIteration,
                       getName() + "_sol",
                       "System solution",
                       m_writeLinearSystem == 1,
                       m_writeLinearSystem >= 2 );
}

void PhysicsSolverBase::updateAndWriteConvergenceStep( real64 const & time_n, real64 const & dt,
                                                       integer const cycleNumber, integer const iteration )
{
  getConvergenceStats().updateSolverStep( time_n, dt, cycleNumber, iteration );
  getConvergenceStats().writeConvergenceStatsToTable();
}

real64
PhysicsSolverBase::calculateResidualNorm( real64 const & GEOS_UNUSED_PARAM( time ),
                                          real64 const & GEOS_UNUSED_PARAM( dt ),
                                          DomainPartition const & GEOS_UNUSED_PARAM( domain ),
                                          DofManager const & GEOS_UNUSED_PARAM( dofManager ),
                                          arrayView1d< real64 const > const & GEOS_UNUSED_PARAM( localRhs ) )
{
  GEOS_ERROR( "PhysicsSolverBase::calculateResidualNorm called!. Should be overridden." );
  return 0;
}

void PhysicsSolverBase::solveLinearSystem( DofManager const & dofManager,
                                           ParallelMatrix & matrix,
                                           ParallelVector & rhs,
                                           ParallelVector & solution,
                                           integer const cycleNumber,
                                           integer const nonlinearIteration )
{
  GEOS_MARK_FUNCTION;

  rhs.scale( -1.0 );
  solution.zero();

  LinearSolverParameters const & params = m_linearSolverParameters.get();
  const bool isDirectSolver = (params.solverType == LinearSolverParameters::SolverType::direct);
  const bool isSetupNeeded = !(isDirectSolver && params.direct.reuseFactorization);

  matrix.setDofManager( &dofManager );

  GEOS_WARNING_IF( isDirectSolver && dofManager.numGlobalDofs() > 100000,
                   "Direct solver used for large system ( > 100,000 DOFs ). "
                   "This may lead to high memory consumption and long computation times. "
                   "Consider using an iterative solver for better performance." );

  // Apply physics-based scaling to the linear system if enabled
  if( m_usePhysicsScaling )
  {
    Timer timer_setup( m_timers.get_inserted( "linear solver scaling" ) );

    matrix.computeScalingVector( m_scaling );
    matrix.leftRightScale( m_scaling, m_scaling );
    rhs.pointwiseProduct( m_scaling );
    // Assume the solution is zeroed out, thus no need to scale it
  }

  if( isDirectSolver || !m_precond )
  {
    if( !m_linearSolver )
    {
      m_linearSolver = LAInterface::createSolver( params );
    }

    LinearSolverExecutionContext executionContext;
    executionContext.solverName = getName();
    executionContext.cycleNumber = cycleNumber;
    executionContext.timeStepAttempt = m_nonlinearSolverParameters.m_numTimeStepAttempts;
    executionContext.configurationAttempt = m_nonlinearSolverParameters.m_numConfigurationAttempts;
    executionContext.nonlinearIteration = nonlinearIteration;
    executionContext.systemSetupTimestamp = getSystemSetupTimestamp();
    m_linearSolver->setExecutionContext( executionContext );
    m_linearSolver->setNearNullKernel( getLinearSolverNearNullKernel() );

    if( isSetupNeeded )
    {
      Timer timer_setup( m_timers.get_inserted( "linear solver setup" ) );
      m_linearSolver->setup( matrix );
    }

    {
      Timer timer_setup( m_timers.get_inserted( "linear solver solve" ) );
      m_linearSolver->solve( rhs, solution );
    }

    m_linearSolverResult = m_linearSolver->result();
  }
  else
  {
    {
      Timer timer_setup( m_timers.get_inserted( "linear solver setup" ) );
      m_precond->setup( matrix );
    }
    std::unique_ptr< KrylovSolver< ParallelVector > > solver = KrylovSolver< ParallelVector >::create( params, matrix, *m_precond );
    {
      Timer timer_setup( m_timers.get_inserted( "linear solver solve" ) );
      solver->solve( rhs, solution );
    }
    m_linearSolverResult = solver->result();
  }

  getIterationStats().accumulateSolverLinearTime( m_linearSolverResult.setupTime, m_linearSolverResult.solveTime );

  GEOS_LOG_LEVEL_RANK_0( logInfo::LinearSolver,
                         GEOS_FMT( "        Linear solve: ( iter, res ) = ( {:3}, {:4.2e} )",
                                   m_linearSolverResult.numIterations,
                                   m_linearSolverResult.residualReduction ));

  if( params.stopIfError )
  {
    GEOS_ERROR_IF( m_linearSolverResult.breakdown(), "Linear solution breakdown -> simulation STOP",
                   getDataContext() );
  }
  else
  {
    GEOS_WARNING_IF( !m_linearSolverResult.success(), "Linear solution failed",
                     getDataContext() );
  }

  // Unscale the solution vector if physics-based scaling was applied
  if( m_usePhysicsScaling )
  {
    Timer timer_setup( m_timers.get_inserted( "linear solver scaling" ) );

    solution.pointwiseProduct( m_scaling );
  }
}

bool PhysicsSolverBase::checkSystemSolution( DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                             DofManager const & GEOS_UNUSED_PARAM( dofManager ),
                                             arrayView1d< real64 const > const & GEOS_UNUSED_PARAM( localSolution ),
                                             real64 const GEOS_UNUSED_PARAM( scalingFactor ) )
{
  return true;
}

real64 PhysicsSolverBase::scalingForSystemSolution( DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                                    DofManager const & GEOS_UNUSED_PARAM( dofManager ),
                                                    arrayView1d< real64 const > const & localSolution )
{
  real64 scalingFactor = 1.0;

  // Check for oscillations
  if( m_nonlinearSolverParameters.m_oscillationScaling )
  {
    if( detectOscillations() )
    {
      scalingFactor *= m_nonlinearSolverParameters.m_oscillationScalingFactor;
      GEOS_LOG_LEVEL_RANK_0( logInfo::NonlinearSolver,
                             GEOS_FMT( "        {}: oscillation detected, scaling factor set to {}", getName(), scalingFactor ) );
    }

    // The solution is produced on device and the history may have been captured by the
    // detectOscillations kernel; stage both on host before the host-side append/erase.
    localSolution.move( hostMemorySpace, false );
    m_solutionHistory.move( hostMemorySpace, true );
    m_solutionHistory.appendArray( localSolution.begin(), localSolution.end());
    if( m_solutionHistory.size() > m_nonlinearSolverParameters.m_oscillationCheckDepth )
    {
      // remove the oldest solution from the history
      m_solutionHistory.eraseArray( 0 );
    }
  }

  return scalingFactor;
}

void PhysicsSolverBase::applySystemSolution( DofManager const & GEOS_UNUSED_PARAM( dofManager ),
                                             arrayView1d< real64 const > const & GEOS_UNUSED_PARAM( localSolution ),
                                             real64 const GEOS_UNUSED_PARAM( scalingFactor ),
                                             real64 const GEOS_UNUSED_PARAM( dt ),
                                             DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  GEOS_ERROR( "PhysicsSolverBase::applySystemSolution called!. Should be overridden." );
}

void PhysicsSolverBase::updateState( DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  GEOS_ERROR( "PhysicsSolverBase::updateState called!. Should be overridden." );
}

bool PhysicsSolverBase::updateConfiguration( DomainPartition & GEOS_UNUSED_PARAM( domain ),
                                             integer const GEOS_UNUSED_PARAM( configurationLoopIter ) )
{
  return true;
}

void PhysicsSolverBase::outputConfigurationStatistics( DomainPartition const & GEOS_UNUSED_PARAM( domain ) ) const
{
  // For most solvers there is nothing to do.
}

void PhysicsSolverBase::resetConfigurationToBeginningOfStep( DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  // For most solvers there is nothing to do.
}

void PhysicsSolverBase::resetStateToBeginningOfStep( DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  // clean the solution history
  while( m_solutionHistory.size() > 0 )
  {
    m_solutionHistory.eraseArray( 0 );
  }
}

bool PhysicsSolverBase::resetConfigurationToDefault( DomainPartition & GEOS_UNUSED_PARAM( domain ) ) const
{
  // for most solvers it just breaks the loop.
  return true;
}

void PhysicsSolverBase::implicitStepComplete( real64 const & GEOS_UNUSED_PARAM( time ),
                                              real64 const & GEOS_UNUSED_PARAM( dt ),
                                              DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  GEOS_ERROR( "PhysicsSolverBase::ImplicitStepComplete called!. Should be overridden." );
}

void PhysicsSolverBase::cleanup( real64 const GEOS_UNUSED_PARAM( time_n ),
                                 integer const GEOS_UNUSED_PARAM( cycleNumber ),
                                 integer const GEOS_UNUSED_PARAM( eventCounter ),
                                 real64 const GEOS_UNUSED_PARAM( eventProgress ),
                                 DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  if( !isLogLevelActive< logInfo::SolverExecutionDetails >( getLogLevel() ) ) // to avoid double-printing
  {
    getIterationStats().outputStatistics();
  }

  bool wrongIterationCSVOutputRequest = getIterationStats().getCSVOutputRequest() &&
                                        !getIterationStats().getCSVOutputOpened();
  bool wrongConvergenceCSVOutputRequest = getConvergenceStats().getCSVOutputRequest() &&
                                          !getConvergenceStats().getCSVOutputOpened();

  GEOS_WARNING_IF( wrongIterationCSVOutputRequest,
                   GEOS_FMT( "The {} solver requests to output a CSV iteration but nothing was written\n"
                             "You can set {} to `{}`\n",
                             getName(),
                             PhysicsSolverBase::viewKeyStruct::writeStatisticsCSVString(),
                             EnumStrings< StatsOutputType >::toString( StatsOutputType::convergence )));

  GEOS_WARNING_IF( wrongConvergenceCSVOutputRequest,
                   GEOS_FMT( "The {} solver requests to output a CSV convergence but nothing was written\n"
                             "You can set {} to `{}`\n",
                             getName(),
                             PhysicsSolverBase::viewKeyStruct::writeStatisticsCSVString(),
                             EnumStrings< StatsOutputType >::toString( StatsOutputType::iteration ) ));

  getIterationStats().closeFile();
  getConvergenceStats().closeFile();

  for( auto & timer : m_timers )
  {
    real64 const time = std::chrono::duration< double >( timer.second ).count();
    real64 const minTime = MpiWrapper::min( time );
    real64 const maxTime = MpiWrapper::max( time );
    if( maxTime > 0 )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::Timers,
                             GEOS_FMT( "{}: {} time = {} s (min), {} s (max)",
                                       getName(), timer.first, minTime, maxTime ) );
    }
  }

}

Timestamp PhysicsSolverBase::getMeshModificationTimestamp( DomainPartition & domain ) const
{
  Timestamp meshModificationTimestamp = 0;
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                               MeshLevel & mesh,
                                                               string_array const & )
  {
    if( meshModificationTimestamp < mesh.getModificationTimestamp() )
    {
      meshModificationTimestamp = mesh.getModificationTimestamp();
    }
  } );
  return meshModificationTimestamp;
}

R1Tensor const PhysicsSolverBase::gravityVector() const
{
  // Avoid dynamic_cast< PhysicsSolverManager const * > here: it would force the
  // base library (physicsSolversBase) to link against PhysicsSolverManager's
  // typeinfo, which lives in the dependent physicsSolvers library — circular
  // on macOS dylibs. Probe by wrapper presence; the gravityVector wrapper is
  // only ever registered by PhysicsSolverManager.
  auto const key = PhysicsSolverManager::viewKeyStruct::gravityVectorString();
  if( getParent().hasWrapper( key ) )
  {
    return getParent().getReference< R1Tensor >( key );
  }
  return { 0.0, 0.0, -9.81 };
}

bool PhysicsSolverBase::checkSequentialSolutionIncrements( DomainPartition & GEOS_UNUSED_PARAM( domain ) ) const
{
  // default behavior - assume converged
  return true;
}

void PhysicsSolverBase::saveSequentialIterationState( DomainPartition & GEOS_UNUSED_PARAM( domain ) )
{
  // up to specific solver to save what is needed
  GEOS_ERROR( "Call to PhysicsSolverBase::saveSequentialIterationState. Method should be overloaded by the solver" );
}

// Detect oscillations for all dofs in the solution history
bool PhysicsSolverBase::detectOscillations() const
{
  // grab the parameters
  integer const oscillationCheckDepth = m_nonlinearSolverParameters.m_oscillationCheckDepth;
  real64 const oscillationTolerance = m_nonlinearSolverParameters.m_oscillationTolerance;
  real64 const oscillationFraction = m_nonlinearSolverParameters.m_oscillationFraction;

  if( m_solutionHistory.size() < oscillationCheckDepth )
    return false; // not enough history to check oscillations

  RAJA::ReduceSum< parallelDeviceReduce, localIndex > oscillationCount( 0 );

  auto const solutionHistory = m_solutionHistory.toViewConst();
  localIndex const numDofs = m_solutionHistory[0].size();
  localIndex const historySize = m_solutionHistory.size();

  RAJA::forall< parallelDevicePolicy<> >( RAJA::TypedRangeSegment< localIndex >( 0, numDofs ),
                                          [=] GEOS_HOST_DEVICE ( localIndex const dof )
  {
    bool oscillationDetected = true;
    for( localIndex i = historySize - 1; i > historySize - oscillationCheckDepth; --i )
    {
      real64 dxCur = solutionHistory[i][dof];
      real64 dxPrev = solutionHistory[i-1][dof];

      if( LvArray::math::abs( dxCur ) < oscillationTolerance || LvArray::math::abs( dxPrev ) < oscillationTolerance )
      {
        oscillationDetected = false;
        break;   // solution changes are too small
      }

      real64 maxAbs = LvArray::math::max( LvArray::math::abs( dxCur ), LvArray::math::abs( dxPrev ) );
      if( LvArray::math::abs( dxCur + dxPrev ) / maxAbs > oscillationTolerance )
      {
        oscillationDetected = false;
        break;   // solution changes are not oscillating
      }

      if( dxCur * dxPrev > 0 )
      {
        oscillationDetected = false;
        break;   // sign is not oscillating
      }
    }

    if( oscillationDetected )
    {
      oscillationCount += 1;
    }
  } );

  real64 const f = static_cast< real64 >( MpiWrapper::sum( oscillationCount.get() ) ) / MpiWrapper::sum( numDofs );

  return f > oscillationFraction;
}

#if defined(GEOS_USE_PYGEOSX)
PyTypeObject * PhysicsSolverBase::getPythonType() const
{ return python::getPySolverType(); }
#endif

} // namespace geos
