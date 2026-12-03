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
 * @file ImplicitQDRateAndState.cpp
 */

#include "ImplicitQDRateAndState.hpp"

#include "dataRepository/InputFlags.hpp"
#include "mesh/DomainPartition.hpp"
#include "kernels/ImplicitRateAndStateKernels.hpp"
#include "rateAndStateFields.hpp"
#include "physicsSolvers/LogLevelsInfo.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"


namespace geos
{

using namespace dataRepository;
using namespace fields;

ImplicitQDRateAndState::ImplicitQDRateAndState( const string & name,
                                                Group * const parent ):
  QDRateAndStateBase( name, parent ),
  m_targetSlipIncrement( 1.0e-7 )
{
  this->registerWrapper( viewKeyStruct::targetSlipIncrementString(), &m_targetSlipIncrement ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( 1.0e-7 ).
    setDescription( "Target slip incrmeent for timestep size selction" );

  addLogLevel< logInfo::SolverSteps >();
}

ImplicitQDRateAndState::~ImplicitQDRateAndState()
{
  // TODO Auto-generated destructor stub
}

void ImplicitQDRateAndState::solveRateAndStateEquations( real64 const time_n,
                                                         real64 const dt,
                                                         DomainPartition & domain ) const
{
  integer const maxNewtonIter = m_nonlinearSolverParameters.m_maxIterNewton;
  real64 const newtonTol = m_nonlinearSolverParameters.m_newtonTol;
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
      constitutive::ConstitutivePassThru< constitutive::RateAndStateFrictionBase >::execute( frictionLaw, [=, &subRegion, this] ( auto & castedFrictionLaw )
      {

        // solve rate and state equations.
        rateAndStateKernels::createAndLaunch< rateAndStateKernels::ImplicitFixedStressRateAndStateKernel,
                                              parallelDevicePolicy<> >( subRegion,
                                                                        castedFrictionLaw,
                                                                        m_shearImpedance,
                                                                        maxNewtonIter, newtonTol,
                                                                        time_n,
                                                                        dt );

      } );

      updateSlip( subRegion, dt );
    } );
  } );
}

real64 ImplicitQDRateAndState::solverStep( real64 const & time_n,
                                           real64 const & dt,
                                           int const cycleNumber,
                                           DomainPartition & domain )
{
  applyInitialConditionsToFault( cycleNumber, domain );
  GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps, "Stress solver" );
  computeDeltaSlip( domain, dt );
  // The total slip is applied to the undeformed configuration, not as an increment
  resetStressState( domain );
  updateStresses( time_n, dt, cycleNumber, domain );
  GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps, "Rate and state solver" );
  solveRateAndStateEquations( time_n, dt, domain );
  saveState( domain );
  return dt;
}

void ImplicitQDRateAndState::computeDeltaSlip( DomainPartition & domain, real64 const dt ) const
{
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                               MeshLevel & mesh,
                                                               string_array const & regionNames )

  {
    mesh.getElemManager().forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                           [&]( localIndex const,
                                                                                SurfaceElementSubRegion & subRegion )
    {
      arrayView2d< real64 const > const slipVelocity = subRegion.getField< rateAndState::slipVelocity >();
      arrayView2d< real64 > const deltaSlip          = subRegion.getField< contact::deltaSlip >();
      arrayView2d< real64 const > const totalSlip_n  = subRegion.getField< rateAndState::totalSlip_n >();
      arrayView2d< real64 > const totalSlip          = subRegion.getField< rateAndState::totalSlip >();

      forAll< parallelDevicePolicy<> >( subRegion.size(), [=] GEOS_HOST_DEVICE ( localIndex const k )
      {
        deltaSlip[k][0] = slipVelocity[k][0] * dt;
        deltaSlip[k][1] = slipVelocity[k][1] * dt;
        totalSlip[k][0] = totalSlip_n[k][0] + deltaSlip[k][0];
        totalSlip[k][1] = totalSlip_n[k][1] + deltaSlip[k][1];
      } );
    } );
  } );
}

void ImplicitQDRateAndState::updateSlip( ElementSubRegionBase & subRegion, real64 const dt ) const
{
  arrayView2d< real64 const > const slipVelocity = subRegion.getField< rateAndState::slipVelocity >();
  arrayView2d< real64 > const deltaSlip          = subRegion.getField< contact::deltaSlip >();
  arrayView2d< real64 const > const totalSlip_n  = subRegion.getField< rateAndState::totalSlip_n >();
  arrayView2d< real64 > const totalSlip          = subRegion.getField< rateAndState::totalSlip >();

  forAll< parallelDevicePolicy<> >( subRegion.size(), [=] GEOS_HOST_DEVICE ( localIndex const k )
  {
    deltaSlip[k][0] = slipVelocity[k][0] * dt;
    deltaSlip[k][1] = slipVelocity[k][1] * dt;
    totalSlip[k][0] = totalSlip_n[k][0] + deltaSlip[k][0];
    totalSlip[k][1] = totalSlip_n[k][1] + deltaSlip[k][1];
  } );
}

real64 ImplicitQDRateAndState::setNextDt( real64 const & currentTime,
                                          real64 const & currentDt,
                                          DomainPartition & domain )
{
  GEOS_UNUSED_VAR( currentTime, currentDt );

  real64 maxSlipRate = 0.0;
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                               MeshLevel const & mesh,
                                                               string_array const & regionNames )

  {
    real64 maxSlipRateOnThisRank  = 0.0;
    mesh.getElemManager().forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                           [&]( localIndex const,
                                                                                SurfaceElementSubRegion const & subRegion )
    {
      arrayView1d< real64 const > const slipRate = subRegion.getField< rateAndState::slipRate >();

      RAJA::ReduceMax< parallelDeviceReduce, real64 > maximumSlipRateOnThisRegion( 0.0 );
      forAll< parallelDevicePolicy<> >( subRegion.size(), [=] GEOS_HOST_DEVICE ( localIndex const k )
      {
        maximumSlipRateOnThisRegion.max( slipRate[k] );
      } );
      if( maximumSlipRateOnThisRegion.get() > maxSlipRateOnThisRank )
        maxSlipRateOnThisRank = maximumSlipRateOnThisRegion.get();
    } );
    maxSlipRate = MpiWrapper::max( maxSlipRateOnThisRank );
  } );

  real64 const nextDt =  m_targetSlipIncrement / maxSlipRate;

  GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps, GEOS_FMT( "The next dt will be {:.2e} s", nextDt ));

  return nextDt;
}

} // namespace geos
