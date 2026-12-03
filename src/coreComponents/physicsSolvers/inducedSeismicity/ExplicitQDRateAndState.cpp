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
 * @file ExplicitQDRateAndState.cpp
 */

#include "ExplicitQDRateAndState.hpp"

#include "mesh/DomainPartition.hpp"
#include "kernels/ExplicitRateAndStateKernels.hpp"
#include "kernels/EmbeddedRungeKuttaKernels.hpp"
#include "rateAndStateFields.hpp"
#include "physicsSolvers/LogLevelsInfo.hpp"
#include "fieldSpecification/FieldSpecificationManager.hpp"

namespace geos
{

using namespace dataRepository;
using namespace fields;
using namespace constitutive;
using namespace rateAndStateKernels;

ExplicitQDRateAndState::ExplicitQDRateAndState( const string & name,
                                                Group * const parent ):
  QDRateAndStateBase( name, parent ),
  m_rungeKuttaScheme( RungeKuttaScheme::BogackiShampine32 ),
  m_butcherTable( makeButcherTable( m_rungeKuttaScheme ) ), // TODO: The butcher table should be specified in the XML input.
  m_successfulStep( false ),
  m_stepUpdateFactor( 1.0 ),
  m_absTimeStepTol( 1.0e-6 ),
  m_relTimeStepTol( 1.0e-6 ),
  m_timeStepAcceptSafety( 0.81 ),
  m_controller( PIDController( { 0.6, -0.2, 0.0 } ) ) // TODO: The control parameters should be specified in the XML input
{
  this->registerWrapper( viewKeyStruct::absTimeStepTol(), &m_absTimeStepTol ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( 1.0e-6 ).
    setDescription( "Absolute error tolerance for explicit adaptive time stepping" );
  this->registerWrapper( viewKeyStruct::relTimeStepTol(), &m_relTimeStepTol ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( 1.0e-6 ).
    setDescription( "Relative error tolerance for explicit adaptive time stepping" );
  this->registerWrapper( viewKeyStruct::timeStepAcceptSafety(), &m_timeStepAcceptSafety ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( 0.81 ).
    setDescription( "Acceptance safety factor for explicit adaptive time stepping" );
  this->registerWrapper( viewKeyStruct::rungeKuttaScheme(), &m_rungeKuttaScheme ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( RungeKuttaScheme::BogackiShampine32 ).
    setDescription( "Embedded Runge-Kutta scheme. Options are:\n* " + EnumStrings< RungeKuttaScheme >::concat( "\n* " ) );
  addLogLevel< logInfo::SolverSteps >();
}

ExplicitQDRateAndState::~ExplicitQDRateAndState()
{
  // TODO Auto-generated destructor stub
}

void ExplicitQDRateAndState::registerDataOnMesh( Group & meshBodies )
{
  QDRateAndStateBase::registerDataOnMesh( meshBodies );

  m_butcherTable = makeButcherTable( m_rungeKuttaScheme );

  forDiscretizationOnMeshTargets( meshBodies, [&] ( string const &,
                                                    MeshLevel & mesh,
                                                    string_array const & regionNames )
  {
    ElementRegionManager & elemManager = mesh.getElemManager();

    elemManager.forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                 [&]( localIndex const,
                                                                      SurfaceElementSubRegion & subRegion )
    {
      // Runge-Kutta stage rates and error
      integer const numRKComponents = 3;
      subRegion.registerField< rateAndState::rungeKuttaStageRates >( getName() ).reference().resizeDimension< 1, 2 >( m_butcherTable.numStages, numRKComponents );
      subRegion.registerField< rateAndState::error >( getName() ).reference().resizeDimension< 1 >( numRKComponents );
      subRegion.registerField< rateAndState::slipRateBounds >( getName() ).reference().resizeDimension< 1 >( 2 );
    } );
  } );
}

real64 ExplicitQDRateAndState::solverStep( real64 const & time_n,
                                           real64 const & dt,
                                           int const cycleNumber,
                                           DomainPartition & domain )
{
  applyInitialConditionsToFault( cycleNumber, domain );

  real64 dtAdaptive = dt;
  // Adaptive time step loop. Performs a Runge-Kutta time stepping with error control on total slip and state variable
  // Attempts to step to time_n + dtAdaptive. If the error exceeds the specified tolerance, dtAdaptive is updated, and the
  // step is retried.
  while( true ) // Beginning of adaptive time step loop. Retry until successfull step is achieved.
  {
    real64 dtStress; GEOS_UNUSED_VAR( dtStress );
    resetStateToBeginningOfStep( domain ); // Ensure the solver state is at the beginning of the time step
    bool slipRateConverged = true;

    //
    // Runge-Kutta time stepping for substages. Evolves delta slip and state variable
    // computing the stage rates required for the high-order update.
    // In each stage, stress and slip velocity is computed using the stage values for delta slip and state
    //
    for( integer stageIndex = 0; stageIndex < m_butcherTable.numStages-1; stageIndex++ )
    {
      GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps, GEOS_FMT( "{} substage {}, dt = {} s", getCatalogName(), stageIndex, dtAdaptive ) );
      real64 dtStage = m_butcherTable.c[stageIndex+1]*dtAdaptive; // Stage time step size
      // Evolve delta slip and state variable to time_n + dtStage
      stepRateStateODESubstage( stageIndex, dtAdaptive, domain );
      // Compute stresses (linear mechanic + fluid solve) at time_n + dtStage
      // Note: Reset stress solver to time_n to not accumulate fields in the stages.
      resetStressState( domain );
      dtStress = updateStresses( time_n, dtStage, cycleNumber, domain );
      // Compute slip velocity at time_n + dtStage using updated stresses and state
      slipRateConverged = updateSlipVelocity( time_n, dtStage, domain );
      if( !slipRateConverged )
      {
        break;
      }
    }

    if( !slipRateConverged )
    {
      // The slip rate solve failed at a stage: reject the step and retry with half of it
      m_successfulStep = false;
      m_stepUpdateFactor = 0.5;
      dtAdaptive = setNextDt( time_n, dtAdaptive, domain );
      continue;
    }

    // High-order update of delta slip, total slip and state variable to time_n + dtAdaptive
    // and estimate error in total slip and state based on lower-order update
    stepRateStateODEAndComputeError( dtAdaptive, domain );
    // Update timestep based on the time step error
    evalTimestep( domain ); // sets m_successfulStep and m_updateFactor
    if( m_successfulStep )
    {
      // Compute stresses, and slip velocity and save results at time_n + dtAdapitve
      if( !m_butcherTable.FSAL ) // Not needed for FSAL RK methods. Fields are already computed!
      {
        resetStressState( domain ); // Reset stress fields
        dtStress = updateStresses( time_n, dtAdaptive, cycleNumber, domain );
        updateSlipVelocity( time_n, dtAdaptive, domain );
      }
      saveState( domain );
      break; // exit adaptive time stepping loop
    }
    else
    {
      // Retry with updated time step
      dtAdaptive = setNextDt( time_n, dtAdaptive, domain );
    }
  }
  // return last successful adaptive time step (passed along to setNextDt)
  return dtAdaptive;
}

void ExplicitQDRateAndState::stepRateStateODESubstage( integer const stageIndex,
                                                       real64 const dt,
                                                       DomainPartition & domain ) const
{
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                               MeshLevel & mesh,
                                                               string_array const & regionNames )

  {
    mesh.getElemManager().forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                           [&]( localIndex const,
                                                                                SurfaceElementSubRegion & subRegion )
    {

      string const & frictionLawName = subRegion.template getReference< string >( viewKeyStruct::frictionLawNameString() );
      ConstitutiveBase & frictionLaw = subRegion.getConstitutiveModel< ConstitutiveBase >( frictionLawName );
      ConstitutivePassThru< RateAndStateFrictionBase >::execute( frictionLaw, [&] ( auto & castedFrictionLaw )
      {
        rateAndStateKernels::createAndlaunchStepRateStateODESubstage( subRegion, castedFrictionLaw, m_butcherTable, stageIndex, dt, m_successfulStep );
      } );
    } );
  } );
}

void ExplicitQDRateAndState::stepRateStateODEAndComputeError( real64 const dt, DomainPartition & domain ) const
{
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                               MeshLevel & mesh,
                                                               string_array const & regionNames )

  {
    mesh.getElemManager().forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                           [&]( localIndex const,
                                                                                SurfaceElementSubRegion & subRegion )
    {

      string const & frictionLawName = subRegion.template getReference< string >( viewKeyStruct::frictionLawNameString() );
      ConstitutiveBase & frictionLaw = getConstitutiveModel< ConstitutiveBase >( subRegion, frictionLawName );
      ConstitutivePassThru< RateAndStateFrictionBase >::execute( frictionLaw, [&] ( auto & castedFrictionLaw )
      {
        rateAndStateKernels::createAndlaunchStepRateStateODEAndComputeError( subRegion,
                                                                             castedFrictionLaw,
                                                                             m_butcherTable,
                                                                             m_relTimeStepTol,
                                                                             m_absTimeStepTol,
                                                                             dt );
      } );
    } );
  } );
}

bool ExplicitQDRateAndState::updateSlipVelocity( real64 const & time_n,
                                                 real64 const & dt,
                                                 DomainPartition & domain ) const
{
  GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps, "Rate and State solver" );
  integer const maxIterNewton = m_nonlinearSolverParameters.m_maxIterNewton;
  real64 const newtonTol = m_nonlinearSolverParameters.m_newtonTol;
  bool converged = true;
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                               MeshLevel & mesh,
                                                               string_array const & regionNames )

  {
    mesh.getElemManager().forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                           [&]( localIndex const,
                                                                                SurfaceElementSubRegion & subRegion )
    {
      string const & frictionLawName = subRegion.getReference< string >( viewKeyStruct::frictionLawNameString() );
      constitutive::ConstitutiveBase & frictionLaw = subRegion.getConstitutiveModel< constitutive::ConstitutiveBase >( frictionLawName );
      constitutive::ConstitutivePassThru< constitutive::RateAndStateFrictionBase >::execute( frictionLaw, [=, &subRegion, &converged, this] ( auto & castedFrictionLaw )
      {
        // solve rate and state equations.
        converged = rateAndStateKernels::createAndLaunch< rateAndStateKernels::ExplicitRateAndStateKernel,
                                                          parallelDevicePolicy<> >( subRegion,
                                                                                    castedFrictionLaw,
                                                                                    m_shearImpedance,
                                                                                    maxIterNewton,
                                                                                    newtonTol,
                                                                                    time_n,
                                                                                    dt ) && converged;
      } );
    } );
  } );
  return converged;
}

void ExplicitQDRateAndState::evalTimestep( DomainPartition & domain )
{
  real64 localMaxError = 0.0;
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                               MeshLevel const & mesh,
                                                               string_array const & regionNames )

  {
    mesh.getElemManager().forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                           [&]( localIndex const,
                                                                                SurfaceElementSubRegion const & subRegion )
    {
      arrayView2d< real64 const > const error = subRegion.getField< rateAndState::error >();
      arrayView1d< integer const > const ghostRank = subRegion.ghostRank();

      RAJA::ReduceMax< parallelDeviceReduce, real64 > maxError( 0.0 );
      forAll< parallelDevicePolicy<> >( subRegion.size(), [=] GEOS_HOST_DEVICE ( localIndex const k )
      {
        // Only owned elements contribute to the global norm
        if( ghostRank[k] < 0 )
        {
          for( integer i = 0; i < 3; ++i )
          {
            maxError.max( LvArray::math::abs( error[k][i] ) );
          }
        }
      } );
      localMaxError = LvArray::math::max( localMaxError, maxError.get() );
    } );
  } );
  // Maximum norm over the fault, so that the tolerance holds at every element
  m_controller.errors[0] = MpiWrapper::max( localMaxError );

  // Compute update factor to currentDt using PID error controller + limiter
  m_stepUpdateFactor = m_controller.computeUpdateFactor( m_butcherTable.algHighOrder, m_butcherTable.algLowOrder );
  // Check if step was acceptable
  m_successfulStep = (m_stepUpdateFactor >= m_timeStepAcceptSafety) ? true : false;
  if( m_successfulStep )
  {
    m_controller.errors[2] = m_controller.errors[1];
    m_controller.errors[1] = m_controller.errors[0];
  }
}

real64 ExplicitQDRateAndState::setNextDt( real64 const & currentTime,
                                          real64 const & currentDt,
                                          DomainPartition & domain )
{
  GEOS_UNUSED_VAR( currentTime, domain );
  real64 const nextDt = m_stepUpdateFactor*currentDt;
  if( m_successfulStep )
  {
    GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps,
                           GEOS_FMT( "Adaptive time step successful. The next dt will be {:.2e} s", nextDt ));
  }
  else
  {
    GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps,
                           GEOS_FMT( "Adaptive time step failed. Retry step with dt {:.2e} s", nextDt ));
  }
  return nextDt;
}

} // namespace geos
