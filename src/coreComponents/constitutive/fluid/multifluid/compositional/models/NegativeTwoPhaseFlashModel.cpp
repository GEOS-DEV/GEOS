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
 * @file NegativeTwoPhaseFlashModel.cpp
 */

#include "NegativeTwoPhaseFlashModel.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/CriticalVolume.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/BrineSalinity.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/FlashParameters.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/PhaseType.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

// Naming conventions
string NegativeTwoPhaseFlashModel::catalogName()
{
  return "TwoPhase";
}

NegativeTwoPhaseFlashModel::NegativeTwoPhaseFlashModel( string const & name,
                                                        ComponentProperties const & componentProperties,
                                                        ModelParameters const & modelParameters,
                                                        arrayView1d< integer const > const phaseTypes ):
  FunctionBase( name, componentProperties ),
  m_parameters( modelParameters ),
  m_phaseTypes( phaseTypes )
{}

NegativeTwoPhaseFlashModel::KernelWrapper
NegativeTwoPhaseFlashModel::createKernelWrapper() const
{
  array1d< integer > phaseOrder( KernelWrapper::getNumberOfPhases());
  calculatePhaseOrdering( m_phaseTypes, phaseOrder );
  integer const liquidIndex = phaseOrder[0];
  integer const vapourIndex = phaseOrder[1];

  EquationOfState const * equationOfState = m_parameters.get< EquationOfState >();
  EquationOfStateType const liquidEos =  EnumStrings< EquationOfStateType >::fromString( equationOfState->m_equationsOfStateNames[liquidIndex] );
  EquationOfStateType const vapourEos =  EnumStrings< EquationOfStateType >::fromString( equationOfState->m_equationsOfStateNames[vapourIndex] );

  BrineSalinity const * brineSalinity = m_parameters.get< BrineSalinity >();
  real64 const salinity = (brineSalinity == nullptr) ? 0.0 : brineSalinity->m_salinity;

  CriticalVolume const * criticalVolume = m_parameters.get< CriticalVolume >();

  FlashParameters const * flashParameters = m_parameters.get< FlashParameters >();

  return KernelWrapper( m_componentProperties.getNumberOfComponents(),
                        liquidIndex,
                        vapourIndex,
                        liquidEos,
                        vapourEos,
                        salinity,
                        criticalVolume->m_componentCriticalVolume,
                        flashParameters->m_continuousParameters,
                        flashParameters->m_discreteParameters,
                        isTangentPlaneStabilityApplicable( m_componentProperties, liquidEos, vapourEos ) );
}

bool NegativeTwoPhaseFlashModel::isTangentPlaneStabilityApplicable( ComponentProperties const & componentProperties,
                                                                    EquationOfStateType const liquidEos,
                                                                    EquationOfStateType const vapourEos )
{
  // Molar weight [kg/mol] and critical temperature [K] of water, with the tolerances used to recognise a water
  // component that is not named as such
  real64 constexpr waterMolarWeight = 18.015e-3;
  real64 constexpr waterMolarWeightTolerance = 0.2e-3;
  real64 constexpr waterCriticalTemperature = 647.1;
  real64 constexpr waterCriticalTemperatureTolerance = 3.0;

  // Both phases must use the same cubic equation of state: they then share all their parameters
  if( liquidEos != vapourEos )
  {
    return false;
  }
  if( liquidEos != EquationOfStateType::PengRobinson && liquidEos != EquationOfStateType::SoaveRedlichKwong )
  {
    return false;
  }

  arrayView1d< integer const > const componentType = componentProperties.getComponentType().toViewConst();
  arrayView1d< real64 const > const molarWeight = componentProperties.getComponentMolarWeight().toViewConst();
  arrayView1d< real64 const > const criticalTemperature = componentProperties.getComponentCriticalTemperature().toViewConst();
  integer const numComps = componentProperties.getNumberOfComponents();
  for( integer ic = 0; ic < numComps; ++ic )
  {
    bool const namedWater = isComponentType( componentType[ic], ComponentType::Water );
    bool const waterProperties = LvArray::math::abs( molarWeight[ic] - waterMolarWeight ) <= waterMolarWeightTolerance &&
                                 LvArray::math::abs( criticalTemperature[ic] - waterCriticalTemperature ) <= waterCriticalTemperatureTolerance;
    if( namedWater || waterProperties )
    {
      return false;
    }
  }
  return true;
}

NegativeTwoPhaseFlashModelUpdate::NegativeTwoPhaseFlashModelUpdate(
  integer const numComponents,
  integer const liquidIndex,
  integer const vapourIndex,
  EquationOfStateType const liquidEos,
  EquationOfStateType const vapourEos,
  real64 const salinity,
  arrayView1d< real64 const > const componentCriticalVolume,
  arrayView1d< real64 const > const continuousFlashParameters,
  arrayView1d< integer const > const discreteFlashParameters,
  bool const useTangentPlaneStability ):
  m_numComponents( numComponents ),
  m_liquidIndex( liquidIndex ),
  m_vapourIndex( vapourIndex ),
  m_componentCriticalVolume( componentCriticalVolume ),
  m_continuousFlashParameters( continuousFlashParameters ),
  m_discreteFlashParameters( discreteFlashParameters ),
  m_useTangentPlaneStability( useTangentPlaneStability )
{
  m_flashData.liquidEos = liquidEos;
  m_flashData.vapourEos = vapourEos;
  m_flashData.salinity = salinity;
}

std::unique_ptr< ModelParameters >
NegativeTwoPhaseFlashModel::createParameters( std::unique_ptr< ModelParameters > parameters )
{
  std::unique_ptr< ModelParameters > params = FlashParameters::create( std::move( parameters ) );
  params = EquationOfState::create( std::move( params ) );
  params = CriticalVolume::create( std::move( params ) );
  return params;
}

void NegativeTwoPhaseFlashModel::calculatePhaseOrdering( arrayView1d< integer const > const & phaseTypes,
                                                         arrayView1d< integer > const & phaseOrder )
{
  integer li = -1;
  integer vi = -1;
  integer ai = -1;
  for( integer ip = 0; ip < KernelWrapper::getNumberOfPhases(); ++ip )
  {
    if( isPhaseType( phaseTypes[ip], PhaseType::LIQUID ))
    {
      li = ip;
    }
    if( isPhaseType( phaseTypes[ip], PhaseType::VAPOUR ))
    {
      vi = ip;
    }
    if( isPhaseType( phaseTypes[ip], PhaseType::AQUEOUS ))
    {
      ai = ip;
    }
  }

  integer liquidIndex = -1;
  integer vapourIndex = -1;
  if( vi < 0 )
  {
    // If there's no gas then there is oil and water: oil is the wetting phase
    vapourIndex = li;
    liquidIndex = ai;
  }
  else if( 0 <= li )
  {
    // Oil and gas both present: oil is the wetting phase
    vapourIndex = vi;
    liquidIndex = li;
  }
  else
  {
    // Gas and water: water is the wetting phase
    vapourIndex = vi;
    liquidIndex = ai;
  }

  phaseOrder[0] = liquidIndex;
  phaseOrder[1] = vapourIndex;
}

} // end namespace compositional

} // namespace constitutive

} // end namespace geos
