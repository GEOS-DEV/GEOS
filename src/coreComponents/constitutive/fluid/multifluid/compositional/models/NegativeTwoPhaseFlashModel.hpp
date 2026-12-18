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
 * @file NegativeTwoPhaseFlashModel.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_MODELS_NEGATIVETWOPHASEFLASHMODEL_HPP_
#define GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_MODELS_NEGATIVETWOPHASEFLASHMODEL_HPP_

#include "FunctionBase.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/EquationOfState.hpp"

#include "constitutive/fluid/multifluid/Layouts.hpp"
#include "constitutive/fluid/multifluid/MultiFluidUtils.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/Utilities.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/FlashData.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/ComponentType.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/CubicEOSPhaseModel.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/StabilityTest.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/TangentPlaneStability.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/NegativeTwoPhaseFlashRecovery.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/BinaryTieLineRecovery.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/NegativeTwoPhaseFlash.hpp"
#include "common/format/StringUtilities.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

class ModelParameters;

class NegativeTwoPhaseFlashModelUpdate final : public FunctionBaseUpdate
{
private:
  // Tolerance on temperature for phase labelling
  static constexpr real64 temperatureTolerance = 0.1;

public:
  using PhaseProp = MultiFluidVar< real64, 3, constitutive::multifluid::LAYOUT_PHASE, constitutive::multifluid::LAYOUT_PHASE_DC >;
  using PhaseComp = MultiFluidVar< real64, 4, constitutive::multifluid::LAYOUT_PHASE_COMP, constitutive::multifluid::LAYOUT_PHASE_COMP_DC >;
  using Deriv = constitutive::multifluid::DerivativeOffset;

  NegativeTwoPhaseFlashModelUpdate( integer const numComponents,
                                    integer const liquidIndex,
                                    integer const vapourIndex,
                                    EquationOfStateType const liquidEos,
                                    EquationOfStateType const vapourEos,
                                    real64 const salinity,
                                    arrayView1d< real64 const > const componentCriticalVolume,
                                    arrayView1d< real64 const > const continuousFlashParameters,
                                    arrayView1d< integer const > const discreteFlashParameters,
                                    bool const useTangentPlaneStability );

  // Mark as a 2-phase flash
  GEOS_HOST_DEVICE
  static constexpr integer getNumberOfPhases() { return 2; }

  template< int USD1, int USD2 >
  GEOS_HOST_DEVICE
  void compute( ComponentProperties::KernelWrapper const & componentProperties,
                real64 const & pressure,
                real64 const & temperature,
                arraySlice1d< real64 const, USD1 > const & compFraction,
                arraySlice2d< real64, USD2 > const & kValues,
                PhaseProp::SliceType const phaseFraction,
                PhaseComp::SliceType const phaseCompFraction ) const
  {
    constexpr integer maxNumComps = MultiFluidConstants::MAX_NUM_COMPONENTS;

    integer const numDofs = 2 + m_numComponents;

    StackArray< real64, 1, maxNumComps > incipientComposition( m_numComponents );

    integer pureComponent = -1;
    integer almostPureComponent = -1;
    checkPureMixture( m_numComponents, compFraction, pureComponent, almostPureComponent );

    auto kVapourLiquid = kValues[0];
    using Dilute = NegativeTwoPhaseFlashRecovery::DiluteOutcome;
    Dilute dilute = Dilute::Unresolved;
    auto const resolveDilute = [&]( arraySlice1d< real64 > const & trial, bool const nearBoundaryTrialOnly )
    {
      auto const liquid = phaseCompFraction.value[m_liquidIndex];
      auto const vapour = phaseCompFraction.value[m_vapourIndex];
      real64 & beta = phaseFraction.value[m_vapourIndex];
      return m_flashData.liquidEos == EquationOfStateType::PengRobinson
        ? NegativeTwoPhaseFlashRecovery::resolveDilute< PengRobinsonEOS >( m_numComponents, pressure, temperature, compFraction, componentProperties,
                                                                           kVapourLiquid, beta, liquid, vapour, trial, nearBoundaryTrialOnly )
        : NegativeTwoPhaseFlashRecovery::resolveDilute< SoaveRedlichKwongEOS >( m_numComponents, pressure, temperature, compFraction, componentProperties,
                                                                                kVapourLiquid, beta, liquid, vapour, trial, nearBoundaryTrialOnly );
    };
    real64 const diluteLimit = LvArray::math::sqrt( MultiFluidConstants::epsilon );
    if( m_useTangentPlaneStability && almostPureComponent >= 0 && 1.0 - compFraction[almostPureComponent] < diluteLimit )
    {
      real64 dilution = 0.0;
      for( integer ic = 0; ic < m_numComponents; ++ic )
      {
        if( ic != almostPureComponent )
        {
          dilution += compFraction[ic];
        }
      }
      if( dilution > 0.0 )
      {
        pureComponent = -1;
      }
      if( dilution > 0.0 && dilution < diluteLimit )
      {
        // A positive impurity opens a finite bubble/dew interval. Root selection is
        // decisive here because normalized compositions can agree to flash tolerance.
        dilute = resolveDilute( incipientComposition.toSlice(), false );
      }
    }

    // Check if k-Values need to be initialised
    bool const needsStability = dilute == Dilute::Unresolved && pureComponent < 0;
    bool const needInitialisation = needsStability && hasZero( m_numComponents, kVapourLiquid.toSliceConst() );
    if( needInitialisation )
    {
      initialiseKValues( componentProperties, pressure, temperature, compFraction, kVapourLiquid );
    }

    integer const stabilityIterations = m_discreteFlashParameters[FlashParameters::STABILITY_MAX_ITERATIONS];

    bool convergedBoundary = false;
    bool binaryTieLineRecovered = false;
    bool unstableMixture = false;
    bool stabilityStatus = !needsStability;
    EquationOfStateType incipientEquationOfState = m_flashData.liquidEos;

    if( (needsStability && 0 < stabilityIterations) || needInitialisation )
    {
      if( m_useTangentPlaneStability )
      {
        // Both phases use the same cubic equation of state and the mixture has no water component: the
        // decision is made on the tangent-plane distance. The outcome is mapped onto the flags used below.
        real64 tangentPlaneDistance = 0.0;
        StabilityOutcome outcome = TangentPlaneStability::compute( m_numComponents,
                                                                   pressure,
                                                                   temperature,
                                                                   compFraction,
                                                                   componentProperties,
                                                                   m_flashData.liquidEos,
                                                                   m_flashData,
                                                                   kVapourLiquid.toSliceConst(),
                                                                   m_continuousFlashParameters.toSliceConst(),
                                                                   m_discreteFlashParameters.toSliceConst(),
                                                                   tangentPlaneDistance,
                                                                   incipientComposition.toSlice() );
        // Resolve ambiguous near-boundary stationary points with a second bounded search.
        if( outcome == StabilityOutcome::Undetermined && stabilityIterations > 0 )
        {
          stackArray1d< real64, FlashParameters::NUM_FLOAT > refined( FlashParameters::NUM_FLOAT );
          for( integer i = 0; i < FlashParameters::NUM_FLOAT; ++i )
          {
            refined[i] = m_continuousFlashParameters[i];
          }
          refined[FlashParameters::STABILITY_THRESHOLD] = LvArray::math::max( refined[FlashParameters::STABILITY_THRESHOLD], TangentPlaneStability::refinedStabilityThreshold );
          refined[FlashParameters::STABILITY_TOLERANCE] = LvArray::math::min( refined[FlashParameters::STABILITY_TOLERANCE], 1.0e-12 );
          outcome = TangentPlaneStability::compute( m_numComponents, pressure, temperature, compFraction, componentProperties,
                                                    m_flashData.liquidEos, m_flashData, kVapourLiquid.toSliceConst(),
                                                    refined.toSliceConst(), m_discreteFlashParameters.toSliceConst(),
                                                    tangentPlaneDistance, incipientComposition.toSlice(), &convergedBoundary );
        }
        // At a mixture critical point, even distinct stationary compositions can have
        // indistinguishable tangent-plane distances. Check for a short tie line before
        // labelling a binary feed with such a stationary point as homogeneous.
        if( outcome == StabilityOutcome::Stable && m_numComponents == 2 && pureComponent < 0 &&
            LvArray::math::abs( tangentPlaneDistance ) < -TangentPlaneStability::refinedStabilityThreshold )
        {
          real64 const feed = compFraction[0] / (compFraction[0] + compFraction[1]);
          real64 const separation = LvArray::math::abs( incipientComposition[0] - feed );
          if( LvArray::math::sqrt( MultiFluidConstants::epsilon ) < separation &&
              separation < BinaryTieLineRecovery::maxTieLineWidth )
          {
            binaryTieLineRecovered = recoverBinaryTieLine( componentProperties, pressure, temperature, compFraction,
                                                           kVapourLiquid, phaseFraction, phaseCompFraction, false );
          }
        }
        // Outside the dilute solve, a stable subcritical feed may have converged only to
        // the feed itself. Recover an opposite-root stationary trial near its phase boundary
        // without changing the single-phase verdict.
        if( outcome == StabilityOutcome::Stable && !binaryTieLineRecovered && almostPureComponent >= 0 &&
            temperature < componentProperties.m_componentCriticalTemperature[almostPureComponent] )
        {
          bool trivial = true;
          for( integer ic = 0; ic < m_numComponents; ++ic )
          {
            trivial = trivial && LvArray::math::abs( incipientComposition[ic] - compFraction[ic] ) <= diluteLimit * compFraction[ic];
          }
          if( trivial )
          {
            StackArray< real64, 1, maxNumComps > trial( m_numComponents );
            dilute = resolveDilute( trial.toSlice(), true );
            if( dilute != Dilute::Unresolved )
            {
              for( integer ic = 0; ic < m_numComponents; ++ic )
              {
                incipientComposition[ic] = trial[ic];
              }
            }
          }
        }
        unstableMixture = ( outcome == StabilityOutcome::Unstable );
        stabilityStatus = ( outcome != StabilityOutcome::Undetermined );
        incipientEquationOfState = m_flashData.liquidEos;
      }
      else
      {
        stabilityStatus = StabilityTest::compute( m_numComponents,
                                                  pressure,
                                                  temperature,
                                                  compFraction,
                                                  componentProperties,
                                                  m_flashData,
                                                  kVapourLiquid.toSliceConst(),
                                                  m_continuousFlashParameters.toSliceConst(),
                                                  m_discreteFlashParameters.toSliceConst(),
                                                  unstableMixture,
                                                  incipientEquationOfState,
                                                  incipientComposition.toSlice() );
      }
    }
    else if( dilute == Dilute::Unresolved )
    {
      for( integer ic = 0; ic < m_numComponents; ++ic )
      {
        incipientComposition[ic] = compFraction[ic];
      }
    }

    // Pure mixtures are always stable
    if( 0 <= pureComponent )
    {
      unstableMixture = false;
    }

    // If the stability test failed to converge to a stationary point then we will assume the mixture is unstable
    if( dilute == Dilute::Split || binaryTieLineRecovered || unstableMixture || !stabilityStatus )
    {
      // Unstable mixture
      // Iterative solve to converge flash
      bool const requireSplit = m_useTangentPlaneStability && unstableMixture;
      bool fullCompositionFlash = dilute == Dilute::Split || (convergedBoundary && m_numComponents > 2 &&
                                                              recoverEndpoint( componentProperties, pressure, temperature, compFraction, incipientComposition.toSliceConst(),
                                                                               kVapourLiquid, phaseFraction, phaseCompFraction, false ));
      bool flashStatus = binaryTieLineRecovered || fullCompositionFlash || solveFlash( componentProperties, pressure, temperature, compFraction, kValues,
                                                                                       phaseFraction, phaseCompFraction, requireSplit );

      // The stability test found the mixture unstable but the flash collapsed to the trivial
      // solution: restart from the incipient phase found by the stability test
      // The solution is trivial when both phases have the same composition, that is when all the
      // k-values are equal. They need not be equal to one: with all k-values above (below) one the
      // Rachford-Rice solve returns a vapour fraction of one (zero) and the normalised phase
      // compositions are both equal to the feed.
      bool hasPositiveTrace = false;
      real64 minLogK = LvArray::NumericLimits< real64 >::max;
      real64 maxLogK = -LvArray::NumericLimits< real64 >::max;
      for( integer ic = 0; ic < m_numComponents; ++ic )
      {
        if( MultiFluidConstants::minForSpeciesPresence < compFraction[ic] )
        {
          real64 const logK = LvArray::math::log( kVapourLiquid[ic] );
          minLogK = LvArray::math::min( minLogK, logK );
          maxLogK = LvArray::math::max( maxLogK, logK );
        }
        else if( compFraction[ic] > 0.0 )
        {
          hasPositiveTrace = true;
        }
      }
      // The same restart is used when the flash did not converge: with all the starting k-values on
      // the same side of one the vapour fraction stays at its bound and the iteration stalls, whereas
      // the incipient phase gives k-values on both sides of one.
      if( unstableMixture && ( !flashStatus || maxLogK - minLogK < 1.0e-4 ) )
      {
        bool const incipientIsVapour = calculateLiTemperature( componentProperties, incipientComposition.toSliceConst() ) <
                                       calculateLiTemperature( componentProperties, compFraction );
        for( integer ic = 0; ic < m_numComponents; ++ic )
        {
          real64 const zi = LvArray::math::max( compFraction[ic], MultiFluidConstants::minForSpeciesPresence );
          real64 const yi = LvArray::math::max( incipientComposition[ic], MultiFluidConstants::minForSpeciesPresence );
          kVapourLiquid[ic] = incipientIsVapour ? yi / zi : zi / yi;
        }
        flashStatus = solveFlash( componentProperties, pressure, temperature, compFraction, kValues,
                                  phaseFraction, phaseCompFraction, requireSplit );
      }

      // The stored k-values carry the history of the cell and can be a poor starting point for the
      // current state: restart from freshly initialised k-values
      if( !flashStatus )
      {
        initialiseKValues( componentProperties, pressure, temperature, compFraction, kVapourLiquid );
        flashStatus = solveFlash( componentProperties, pressure, temperature, compFraction, kValues,
                                  phaseFraction, phaseCompFraction, requireSplit );
      }

      if( !flashStatus && m_useTangentPlaneStability && m_numComponents == 2 )
      {
        binaryTieLineRecovered = recoverBinaryTieLine( componentProperties, pressure, temperature, compFraction, kVapourLiquid,
                                                       phaseFraction, phaseCompFraction, requireSplit );
        flashStatus = binaryTieLineRecovered;
      }

      // Preserve the legacy endpoint fallback only when instability has not been proved by
      // the tangent-plane test. An unresolved unstable state must take the existing error path.
      if( !flashStatus && !requireSplit )
      {
        bool allAboveOne = true;
        bool allBelowOne = true;
        for( integer ic = 0; ic < m_numComponents; ++ic )
        {
          if( MultiFluidConstants::minForSpeciesPresence < compFraction[ic] )
          {
            allAboveOne = allAboveOne && ( 1.0 <= kVapourLiquid[ic] );
            allBelowOne = allBelowOne && ( kVapourLiquid[ic] <= 1.0 );
          }
        }
        real64 const vapourFraction = phaseFraction.value[m_vapourIndex];
        flashStatus = ( allAboveOne && 1.0 - vapourFraction < MultiFluidConstants::epsilon ) ||
                      ( allBelowOne && vapourFraction < MultiFluidConstants::epsilon );
      }

      // A positive species below the presence cutoff did not participate in the bulk
      // flash. For a physical split, restore it to the equilibrium and lever-rule
      // equations before differentiating. Exactly absent components stay excluded.
      real64 const bulkBeta = phaseFraction.value[m_vapourIndex];
      if( flashStatus && !fullCompositionFlash && m_useTangentPlaneStability && hasPositiveTrace &&
          MultiFluidConstants::epsilon < bulkBeta && bulkBeta < 1.0 - MultiFluidConstants::epsilon )
      {
        for( integer jc = 0; jc < m_numComponents; ++jc )
        {
          real64 const x = phaseCompFraction.value( m_liquidIndex, jc );
          real64 const y = phaseCompFraction.value( m_vapourIndex, jc );
          kVapourLiquid[jc] = ( compFraction[jc] > MultiFluidConstants::minForSpeciesPresence && x > 0.0 && y > 0.0 ) ? y / x : 1.0;
        }
        flashStatus = NegativeTwoPhaseFlash::compute( m_numComponents, pressure, temperature, compFraction,
                                                      componentProperties, m_flashData, m_continuousFlashParameters.toSliceConst(),
                                                      m_discreteFlashParameters.toSliceConst(), kValues,
                                                      phaseFraction.value[m_vapourIndex], phaseCompFraction.value[m_liquidIndex],
                                                      phaseCompFraction.value[m_vapourIndex], true );
        // A converged reflash can still be trivial. Preserve the stability
        // witness and route a collapsed split through recovery.
        flashStatus = flashStatus && ( !requireSplit || hasPhysicalSplit( phaseFraction, phaseCompFraction ) );
      }

      if( !flashStatus && m_numComponents > 2 && (requireSplit || (m_useTangentPlaneStability && hasPositiveTrace)) )
      {
        // A trace-bearing split can sit within roundoff of an endpoint. Use the
        // stability trial to continue the full equilibrium equations on either side.
        fullCompositionFlash = recoverEndpoint( componentProperties, pressure, temperature, compFraction,
                                                incipientComposition.toSliceConst(), kVapourLiquid,
                                                phaseFraction, phaseCompFraction, requireSplit );
        flashStatus = fullCompositionFlash;
      }

      // The ordinary fugacity tolerance is adequate for bulk compositions, but
      // can exceed the entire incipient fraction. Polish that fraction using
      // the converged minor phase as the starting point for the signed solve.
      real64 const splitBeta = phaseFraction.value[m_vapourIndex];
      real64 const minor = LvArray::math::min( splitBeta, 1.0 - splitBeta );
      if( flashStatus && !fullCompositionFlash && m_useTangentPlaneStability && m_numComponents > 2 &&
          0.0 < minor && minor < LvArray::math::sqrt( MultiFluidConstants::epsilon ) )
      {
        bool const trialIsVapour = splitBeta < 0.5;
        auto const seed = phaseCompFraction.value[trialIsVapour ? m_vapourIndex : m_liquidIndex].toSliceConst();
        NegativeTwoPhaseFlashRecovery::recoverEndpoint( m_numComponents, pressure, temperature, compFraction,
                                                        componentProperties, m_flashData, seed, trialIsVapour, requireSplit,
                                                        kVapourLiquid, phaseFraction.value[m_vapourIndex],
                                                        phaseCompFraction.value[m_liquidIndex], phaseCompFraction.value[m_vapourIndex] );
      }

#if defined(GEOS_DEVICE_COMPILE)
      GEOS_ERROR_IF( !flashStatus,
                     "Negative two phase flash failed to converge." );
#else
      GEOS_ERROR_IF( !flashStatus,
                     GEOS_FMT( "Negative two phase flash failed to converge at pressure {:.5e}, temperature {:.3f} and composition {}.",
                               pressure,
                               temperature,
                               stringutilities::concat( "", compFraction ) ) );
#endif

      // Calculate derivatives
      real64 const beta = phaseFraction.value[m_vapourIndex];
      if( binaryTieLineRecovered && MultiFluidConstants::epsilon < beta && beta < 1.0 - MultiFluidConstants::epsilon )
      {
        BinaryTieLineRecovery const recovery( pressure, temperature, componentProperties, m_flashData );
        real64 const total = compFraction[0] + compFraction[1];
        recovery.computeDerivatives( phaseCompFraction.value( m_liquidIndex, 0 ),
                                     phaseCompFraction.value( m_vapourIndex, 0 ),
                                     beta, compFraction[0] / total, total,
                                     phaseFraction.derivs[m_vapourIndex],
                                     phaseCompFraction.derivs[m_liquidIndex],
                                     phaseCompFraction.derivs[m_vapourIndex] );
      }
      else
      {
        NegativeTwoPhaseFlash::computeDerivatives( m_numComponents,
                                                   pressure,
                                                   temperature,
                                                   compFraction,
                                                   componentProperties,
                                                   m_flashData,
                                                   phaseFraction.value[m_vapourIndex],
                                                   phaseCompFraction.value[m_liquidIndex].toSliceConst(),
                                                   phaseCompFraction.value[m_vapourIndex].toSliceConst(),
                                                   phaseFraction.derivs[m_vapourIndex],
                                                   phaseCompFraction.derivs[m_liquidIndex],
                                                   phaseCompFraction.derivs[m_vapourIndex],
                                                   dilute == Dilute::Split );
      }

      // Handle the negative flash
      integer singlePhaseIndex = -1;
      real64 const & V = phaseFraction.value[m_vapourIndex];
      if( V < MultiFluidConstants::epsilon )
      {
        singlePhaseIndex = m_liquidIndex;
      }
      else if( 1.0 - V < MultiFluidConstants::epsilon )
      {
        singlePhaseIndex = m_vapourIndex;
      }
      // With an aqueous liquid phase, a single-phase result is the aqueous phase only if it is made mostly of
      // water (same rule as for a stable mixture). Otherwise liquid CO2 would be given to the aqueous phase,
      // with the density and the viscosity of a brine.
      if( singlePhaseIndex == m_liquidIndex && m_flashData.liquidEos == EquationOfStateType::SoreideWhitson )
      {
        real64 waterFraction = 0.0;
        for( integer ic = 0; ic < m_numComponents; ++ic )
        {
          if( isComponentType( componentProperties.m_componentType[ic], ComponentType::Water ) )
          {
            waterFraction += compFraction[ic];
          }
        }
        if( waterFraction < 0.5 )
        {
          singlePhaseIndex = m_vapourIndex;
        }
      }
      if( 0 <= singlePhaseIndex )
      {
        phaseFraction.value[m_vapourIndex] = (singlePhaseIndex == m_vapourIndex) ? 1.0 : 0.0;
        LvArray::forValuesInSlice( phaseFraction.derivs[m_vapourIndex], setZero );
        LvArray::forValuesInSlice( phaseCompFraction.derivs[singlePhaseIndex], setZero );
        for( integer ic = 0; ic < m_numComponents; ++ic )
        {
          phaseCompFraction.value( singlePhaseIndex, ic ) = compFraction[ic];
          phaseCompFraction.derivs( singlePhaseIndex, ic, Deriv::dC + ic ) = 1.0;
        }
      }
    }
    else
    {
      // Stable mixture - simply label
      // The gas phase has a lower Li-temperature
      real64 const sampleTemperature = calculateLiTemperature( componentProperties, compFraction );
      real64 const incipientTemperature = calculateLiTemperature( componentProperties, incipientComposition.toSliceConst());

      int sampleIndex = m_liquidIndex;
      int incipientIndex = m_vapourIndex;
      if( dilute == Dilute::Liquid || dilute == Dilute::Vapour )
      {
        sampleIndex = dilute == Dilute::Liquid ? m_liquidIndex : m_vapourIndex;
        incipientIndex = dilute == Dilute::Liquid ? m_vapourIndex : m_liquidIndex;
      }
      else if( m_flashData.liquidEos == EquationOfStateType::SoreideWhitson )
      {
        // The liquid phase is the aqueous phase. A stable mixture is therefore the liquid phase only
        // if it is made mostly of water. The Li-temperature cannot be used here: it would label a
        // single-phase CO2-rich gas as the aqueous phase as soon as it is colder than the critical
        // temperature of CO2.
        real64 waterFraction = 0.0;
        for( integer ic = 0; ic < m_numComponents; ++ic )
        {
          if( isComponentType( componentProperties.m_componentType[ic], ComponentType::Water ) )
          {
            waterFraction += compFraction[ic];
          }
        }
        if( waterFraction < 0.5 )
        {
          sampleIndex = m_vapourIndex;
          incipientIndex = m_liquidIndex;
        }
      }
      else if( sampleTemperature < incipientTemperature - temperatureTolerance )
      {
        sampleIndex = m_vapourIndex;
        incipientIndex = m_liquidIndex;
      }
      else if( incipientTemperature < sampleTemperature - temperatureTolerance )
      {
        /* Do nothing */
      }
      else if( sampleTemperature < temperature )
      {
        // An incipient trial can disappear while the single phase remains stable.
        // For a dense binary, check which phase emerges at the isothermal
        // stability limit before using the vapour label.
        bool const denseBinary = m_useTangentPlaneStability && m_numComponents == 2 && pureComponent < 0 &&
                                 !isVapourLike( componentProperties, pressure, temperature, compFraction );
        if( !denseBinary || !isLiquidAtBinarySpinodal( componentProperties, pressure, temperature, compFraction ) )
        {
          sampleIndex = m_vapourIndex;
          incipientIndex = m_liquidIndex;
        }
      }
      else if( isVapourLike( componentProperties, pressure, temperature, compFraction ) )
      {
        // Below the pseudo-critical temperature use the molar volume to
        // distinguish a single-phase gas from a liquid.
        sampleIndex = m_vapourIndex;
        incipientIndex = m_liquidIndex;
      }

      phaseFraction.value[m_vapourIndex] = (sampleIndex == m_vapourIndex) ? 1.0 : 0.0;

      LvArray::forValuesInSlice( phaseFraction.derivs[m_vapourIndex], setZero );

      EquationOfStateType const sampleEquationOfState = (incipientEquationOfState == m_flashData.liquidEos) ? m_flashData.vapourEos : m_flashData.liquidEos;
      CubicEOSRoot const sampleRoot = dilute == Dilute::Liquid ? CubicEOSRoot::MINIMUM :
                                      (dilute == Dilute::Vapour ? CubicEOSRoot::MAXIMUM : CubicEOSRoot::AUTO);
      StabilityTest::computeDerivatives( m_numComponents,
                                         pressure,
                                         temperature,
                                         compFraction,
                                         componentProperties,
                                         sampleEquationOfState,
                                         incipientEquationOfState,
                                         m_flashData,
                                         incipientComposition.toSliceConst(),
                                         phaseCompFraction.derivs[incipientIndex],
                                         phaseCompFraction.derivs[sampleIndex], sampleRoot );

      LvArray::forValuesInSlice( phaseCompFraction.derivs[sampleIndex], setZero );
      for( integer ic = 0; ic < m_numComponents; ++ic )
      {
        phaseCompFraction.value( sampleIndex, ic ) = compFraction[ic];
        phaseCompFraction.derivs( sampleIndex, ic, Deriv::dC + ic ) = 1.0;

        phaseCompFraction.value( incipientIndex, ic ) = incipientComposition[ic];
      }
    }

    // Complete by calculating liquid phase fraction
    phaseFraction.value[m_liquidIndex] = 1.0 - phaseFraction.value[m_vapourIndex];
    for( integer ic = 0; ic < numDofs; ic++ )
    {
      phaseFraction.derivs[m_liquidIndex][ic] = -phaseFraction.derivs[m_vapourIndex][ic];
    }
  }

  template< integer USD1, integer USD2 >
  GEOS_HOST_DEVICE
  bool recoverEndpoint( ComponentProperties::KernelWrapper const & properties,
                        real64 const pressure, real64 const temperature,
                        arraySlice1d< real64 const, USD1 > const & feed, arraySlice1d< real64 const > const & incipient,
                        arraySlice1d< real64, USD2 > const & kValues,
                        PhaseProp::SliceType const phaseFraction, PhaseComp::SliceType const phaseCompFraction,
                        bool const requireSplit ) const
  {
    bool const trialIsVapour = calculateLiTemperature( properties, incipient ) < calculateLiTemperature( properties, feed );
    return NegativeTwoPhaseFlashRecovery::recoverEndpoint( m_numComponents, pressure, temperature, feed, properties, m_flashData,
                                                           incipient, trialIsVapour, requireSplit, kValues, phaseFraction.value[m_vapourIndex],
                                                           phaseCompFraction.value[m_liquidIndex], phaseCompFraction.value[m_vapourIndex] );
  }

  /**
   * @brief Tell if a single-phase mixture colder than its pseudo-critical temperature is a vapour
   * @details The mixture is a vapour if its molar volume is larger than the critical molar volume of the
   *          equation of state, v_c = (Z_c / Omega_b) b. For a pure component the saturated vapour is always
   *          lighter and the saturated liquid always denser than the critical point, so that the limit lies
   *          inside the two-phase region and the label is consistent with the flash at the bubble and dew
   *          points. In terms of the compressibility factor: Z > (Z_c / Omega_b) B with B = b P / (R T).
   */
  /**
   * @brief Second-order recovery of a flash that successive substitution did not converge (eligible fluids only)
   * @return true if a two-phase solution was found and accepted; otherwise the outputs and k-values are unchanged
   */
  template< int USD1, int USD2 >
  GEOS_HOST_DEVICE
  bool recoverFlash( ComponentProperties::KernelWrapper const & componentProperties,
                     real64 const & pressure,
                     real64 const & temperature,
                     arraySlice1d< real64 const, USD1 > const & compFraction,
                     arraySlice2d< real64, USD2 > const & kValues,
                     PhaseProp::SliceType const phaseFraction,
                     PhaseComp::SliceType const phaseCompFraction,
                     bool const instabilityProven ) const
  {
    return NegativeTwoPhaseFlashRecovery::compute( m_numComponents,
                                                   pressure,
                                                   temperature,
                                                   compFraction,
                                                   componentProperties,
                                                   m_flashData,
                                                   m_continuousFlashParameters.toSliceConst(),
                                                   kValues,
                                                   phaseFraction.value[m_vapourIndex],
                                                   phaseCompFraction.value[m_liquidIndex],
                                                   phaseCompFraction.value[m_vapourIndex],
                                                   instabilityProven );
  }

  /**
   * @brief Check the returned phases, rather than inferring a split from stored k-values.
   */
  GEOS_HOST_DEVICE
  bool hasPhysicalSplit( PhaseProp::SliceType const phaseFraction,
                         PhaseComp::SliceType const phaseCompFraction ) const
  {
    real64 const vapourFraction = phaseFraction.value[m_vapourIndex];
    if( !(MultiFluidConstants::epsilon < vapourFraction && vapourFraction < 1.0 - MultiFluidConstants::epsilon) )
    {
      return false;
    }
    real64 liquidSum = 0.0;
    real64 vapourSum = 0.0;
    real64 separation = 0.0;
    for( integer ic = 0; ic < m_numComponents; ++ic )
    {
      real64 const x = phaseCompFraction.value( m_liquidIndex, ic );
      real64 const y = phaseCompFraction.value( m_vapourIndex, ic );
      if( !(0.0 <= x && x <= 1.0 && 0.0 <= y && y <= 1.0) )
      {
        return false;
      }
      liquidSum += x;
      vapourSum += y;
      separation = LvArray::math::max( separation, LvArray::math::abs( x - y ) );
    }
    return 1.0e-10 < separation && LvArray::math::abs( liquidSum - 1.0 ) < 1.0e-8 &&
           LvArray::math::abs( vapourSum - 1.0 ) < 1.0e-8;
  }

  /**
   * @brief Try substitution and the existing bounded recovery from one initialisation.
   * @details A successful substitution can still be a trivial solution. When a split is required,
   *          reject it and retain the original seed for recovery if substitution destroyed the split.
   */
  template< int USD1, int USD2 >
  GEOS_HOST_DEVICE
  bool solveFlash( ComponentProperties::KernelWrapper const & componentProperties,
                   real64 const & pressure,
                   real64 const & temperature,
                   arraySlice1d< real64 const, USD1 > const & composition,
                   arraySlice2d< real64, USD2 > const & kValues,
                   PhaseProp::SliceType const phaseFraction,
                   PhaseComp::SliceType const phaseCompFraction,
                   bool const requireSplit ) const
  {
    stackArray1d< real64, MultiFluidConstants::MAX_NUM_COMPONENTS > initialK( m_numComponents );
    if( requireSplit )
    {
      for( integer ic = 0; ic < m_numComponents; ++ic )
      {
        initialK[ic] = kValues( 0, ic );
      }
    }
    bool status = NegativeTwoPhaseFlash::compute( m_numComponents, pressure, temperature, composition,
                                                  componentProperties, m_flashData,
                                                  m_continuousFlashParameters.toSliceConst(),
                                                  m_discreteFlashParameters.toSliceConst(), kValues,
                                                  phaseFraction.value[m_vapourIndex],
                                                  phaseCompFraction.value[m_liquidIndex],
                                                  phaseCompFraction.value[m_vapourIndex] );
    status = status && (!requireSplit || hasPhysicalSplit( phaseFraction, phaseCompFraction ));
    if( !status && m_useTangentPlaneStability )
    {
      status = recoverFlash( componentProperties, pressure, temperature, composition, kValues, phaseFraction, phaseCompFraction, requireSplit );
      if( !status && requireSplit )
      {
        for( integer ic = 0; ic < m_numComponents; ++ic )
        {
          kValues( 0, ic ) = initialK[ic];
        }
        status = recoverFlash( componentProperties, pressure, temperature, composition, kValues, phaseFraction, phaseCompFraction, requireSplit );
      }
    }
    return status && (!requireSplit || hasPhysicalSplit( phaseFraction, phaseCompFraction ));
  }

  /// Resolve the physical split or the nearby single-phase continuation of a short binary tie line.
  template< int USD1, int USD2 >
  GEOS_HOST_DEVICE
  bool recoverBinaryTieLine( ComponentProperties::KernelWrapper const & componentProperties,
                             real64 const pressure,
                             real64 const temperature,
                             arraySlice1d< real64 const, USD1 > const & composition,
                             arraySlice1d< real64, USD2 > const & kValues,
                             PhaseProp::SliceType const phaseFraction,
                             PhaseComp::SliceType const phaseCompFraction,
                             bool const instabilityProven ) const
  {
    real64 const feed = composition[0] / (composition[0] + composition[1]);
    real64 lower = 0.0;
    real64 upper = 0.0;
    BinaryTieLineRecovery const recovery( pressure, temperature, componentProperties, m_flashData );
    if( !recovery.compute( feed, instabilityProven, lower, upper ) )
    {
      return false;
    }

    // Orient the tie line by the molar volumes of its endpoints.
    stackArray1d< real64, 2 > phase( 2 );
    auto const compressibility = [&]( real64 const fraction )
    {
      phase[0] = fraction;
      phase[1] = 1.0 - fraction;
      real64 Z = 0.0;
      if( m_flashData.liquidEos == EquationOfStateType::PengRobinson )
      {
        CubicEOSPhaseModel< PengRobinsonEOS >::computeCompressibilityFactor( 2, pressure, temperature, phase.toSliceConst(),
                                                                             componentProperties, Z );
      }
      else
      {
        CubicEOSPhaseModel< SoaveRedlichKwongEOS >::computeCompressibilityFactor( 2, pressure, temperature, phase.toSliceConst(),
                                                                                  componentProperties, Z );
      }
      return Z;
    };
    real64 const lowerZ = compressibility( lower );
    real64 const upperZ = compressibility( upper );
    if( !( 0.0 < lowerZ && 0.0 < upperZ &&
           LvArray::math::max( lowerZ, upperZ ) < LvArray::NumericLimits< real64 >::max &&
           (lowerZ < upperZ || upperZ < lowerZ) ) )
    {
      return false;
    }
    bool const upperIsVapour = lowerZ < upperZ;
    real64 const liquid = upperIsVapour ? lower : upper;
    real64 const vapour = upperIsVapour ? upper : lower;
    real64 const beta = LvArray::math::min( 1.0, LvArray::math::max( 0.0, (feed - liquid) / (vapour - liquid) ) );
    if( instabilityProven && !(MultiFluidConstants::epsilon < beta && beta < 1.0 - MultiFluidConstants::epsilon) )
    {
      return false;
    }
    phaseFraction.value[m_vapourIndex] = beta;
    bool const split = 0.0 < beta && beta < 1.0;
    phaseCompFraction.value( m_liquidIndex, 0 ) = split ? liquid : composition[0];
    phaseCompFraction.value( m_liquidIndex, 1 ) = split ? 1.0 - liquid : composition[1];
    phaseCompFraction.value( m_vapourIndex, 0 ) = split ? vapour : composition[0];
    phaseCompFraction.value( m_vapourIndex, 1 ) = split ? 1.0 - vapour : composition[1];
    kValues[0] = vapour / liquid;
    kValues[1] = (1.0 - vapour) / (1.0 - liquid);
    return true;
  }

  // Continue the curvature of a stable binary mixture along its isopleth.
  // At the high-pressure spinodal the quadratic composition term vanishes.
  // If the cubic term points towards a perturbation of higher molar volume,
  // the dense homogeneous state lies on the liquid side of the continuation.
  template< int USD >
  GEOS_HOST_DEVICE
  bool isLiquidAtBinarySpinodal( ComponentProperties::KernelWrapper const & componentProperties,
                                 real64 const pressure,
                                 real64 const temperature,
                                 arraySlice1d< real64 const, USD > const & composition ) const
  {
    if( !( MultiFluidConstants::minForSpeciesPresence < composition[0] &&
           MultiFluidConstants::minForSpeciesPresence < composition[1] ) )
    {
      return false;
    }
    stackArray1d< real64, 2 > feed( 2 ), logPhi( 2 );
    stackArray2d< real64, 8 > derivatives( 2, 4 );
    real64 const z0 = composition[0] / (composition[0] + composition[1]);
    real64 const z1 = 1.0 - z0;
    if( !( MultiFluidConstants::minForSpeciesPresence < LvArray::math::min( z0, z1 ) ) )
    {
      return false;
    }

    auto const curvature = [&]( real64 const p, real64 const z )
    {
      feed[0] = z;
      feed[1] = 1.0 - z;
      FugacityCalculator::computeLogFugacityDerivatives( 2, p, temperature, feed.toSliceConst(), componentProperties,
                                                         m_flashData.liquidEos, m_flashData, logPhi.toSlice(), derivatives.toSlice() );
      return 1.0 / feed[0] + 1.0 / feed[1] +
             (derivatives( 0, Deriv::dC ) - derivatives( 0, Deriv::dC + 1 )) -
             (derivatives( 1, Deriv::dC ) - derivatives( 1, Deriv::dC + 1 ));
    };

    real64 const relativeStep = LvArray::math::sqrt( MultiFluidConstants::epsilon );
    real64 const idealCurvature = 1.0 / z0 + 1.0 / z1;
    real64 const curvatureTolerance = relativeStep * idealCurvature;
    constexpr real64 finiteLimit = LvArray::NumericLimits< real64 >::max;
    real64 previousPressure = pressure;
    real64 previousCurvature = curvature( pressure, z0 );
    if( !( 0.0 < previousCurvature && previousCurvature < finiteLimit ) )
    {
      return false;
    }
    real64 trialPressure = pressure * (1.0 - relativeStep);
    real64 low = 0.0;
    real64 high = pressure;
    constexpr integer maxSpinodalIterations = 12;
    for( integer iteration = 0; iteration < maxSpinodalIterations; ++iteration )
    {
      real64 const value = curvature( trialPressure, z0 );
      if( !( LvArray::math::abs( value ) < finiteLimit ) )
      {
        return false;
      }
      if( 0.0 < value )
      {
        high = trialPressure;
      }
      else
      {
        low = trialPressure;
      }
      if( 0.0 < low && LvArray::math::abs( value ) < curvatureTolerance )
      {
        // The pressure derivative of the chemical-potential difference
        // is the composition derivative of molar volume, divided by RT.
        real64 const volumeGradient = derivatives( 0, Deriv::dP ) - derivatives( 1, Deriv::dP );
        real64 constexpr roundOff = 8.0 * MultiFluidConstants::epsilon;
        real64 const volumeRoundOff = roundOff * ( LvArray::math::abs( derivatives( 0, Deriv::dP ) ) +
                                                   LvArray::math::abs( derivatives( 1, Deriv::dP ) ) );
        real64 const compositionStep = relativeStep * LvArray::math::min( z0, z1 );
        real64 const curvatureTowardsFirst = curvature( trialPressure, z0 + compositionStep );
        real64 const curvatureTowardsSecond = curvature( trialPressure, z0 - compositionStep );
        real64 const curvatureDifference = curvatureTowardsFirst - curvatureTowardsSecond;
        return volumeRoundOff < LvArray::math::abs( volumeGradient ) &&
               roundOff * idealCurvature < LvArray::math::abs( curvatureDifference ) &&
               LvArray::math::abs( volumeGradient ) < finiteLimit &&
               LvArray::math::abs( curvatureDifference ) < finiteLimit &&
               ((0.0 < volumeGradient && curvatureDifference < 0.0) ||
                (volumeGradient < 0.0 && 0.0 < curvatureDifference));
      }
      real64 const slope = (value - previousCurvature) / (trialPressure - previousPressure);
      real64 newPressure = 0.5 * (low + high);
      if( 0.0 < slope && slope < finiteLimit )
      {
        real64 const newtonPressure = trialPressure - value / slope;
        if( !( 0.0 < low ) || ( low < newtonPressure && newtonPressure < high ) )
        {
          newPressure = newtonPressure;
        }
        if( !( 0.0 < low ) && 0.0 < value && value < curvatureTolerance )
        {
          // Verify the sign on the other side before declaring a spinodal.
          newPressure = newtonPressure - relativeStep * trialPressure;
        }
      }
      else if( !( 0.0 < low ) )
      {
        return false;
      }
      if( !( low < newPressure && newPressure < high ) ||
          !( newPressure < trialPressure || trialPressure < newPressure ) )
      {
        return false;
      }
      previousPressure = trialPressure;
      previousCurvature = value;
      trialPressure = newPressure;
    }
    return false;
  }

  template< int USD >
  GEOS_HOST_DEVICE
  bool isVapourLike( ComponentProperties::KernelWrapper const & componentProperties,
                     real64 const & pressure,
                     real64 const & temperature,
                     arraySlice1d< real64 const, USD > const & composition ) const
  {
    real64 compressibilityFactor = 0.0;
    real64 omegaB = 0.0;
    real64 criticalCompressibilityFactor = 0.0;
    if( m_flashData.vapourEos == EquationOfStateType::PengRobinson )
    {
      CubicEOSPhaseModel< PengRobinsonEOS >::computeCompressibilityFactor( m_numComponents, pressure, temperature, composition,
                                                                           componentProperties, compressibilityFactor );
      omegaB = PengRobinsonEOS::omegaB;
      criticalCompressibilityFactor = 0.307401309;
    }
    else if( m_flashData.vapourEos == EquationOfStateType::SoaveRedlichKwong )
    {
      CubicEOSPhaseModel< SoaveRedlichKwongEOS >::computeCompressibilityFactor( m_numComponents, pressure, temperature, composition,
                                                                                componentProperties, compressibilityFactor );
      omegaB = SoaveRedlichKwongEOS::omegaB;
      criticalCompressibilityFactor = 1.0 / 3.0;
    }
    else
    {
      return false;
    }
    arrayView1d< real64 const > const & criticalPressure = componentProperties.m_componentCriticalPressure;
    arrayView1d< real64 const > const & criticalTemperature = componentProperties.m_componentCriticalTemperature;
    real64 bMixture = 0.0;
    for( integer ic = 0; ic < m_numComponents; ++ic )
    {
      bMixture += composition[ic] * omegaB * criticalTemperature[ic] / criticalPressure[ic];
    }
    return criticalCompressibilityFactor * bMixture * pressure / temperature < omegaB * compressibilityFactor;
  }

  template< int USD >
  GEOS_HOST_DEVICE
  real64 calculateLiTemperature( ComponentProperties::KernelWrapper const & componentProperties,
                                 arraySlice1d< real64 const, USD > const & composition ) const
  {
    real64 sumVz = 0.0;
    real64 sumVzt = 0.0;
    arrayView1d< real64 const > const & criticalTemperature = componentProperties.m_componentCriticalTemperature;
    for( integer ic = 0; ic < m_numComponents; ++ic )
    {
      real64 const Vz = m_componentCriticalVolume[ic] * composition[ic];
      sumVz += Vz;
      sumVzt += Vz * criticalTemperature[ic];
    }
    return sumVzt / sumVz;
  }

  template< int USD1, int USD2 >
  GEOS_HOST_DEVICE
  void initialiseKValues( ComponentProperties::KernelWrapper const & componentProperties,
                          real64 const & pressure,
                          real64 const & temperature,
                          arraySlice1d< real64 const, USD1 > const & compFraction,
                          arraySlice1d< real64, USD2 > const & kVapourLiquid ) const
  {
    if( m_flashData.liquidEos == EquationOfStateType::SoreideWhitson )
    {
      // Initialise the trial compositions using SW uniform values
      KValueInitialization::computeSoreideWhitsonKvalue( m_numComponents,
                                                         pressure,
                                                         temperature,
                                                         componentProperties,
                                                         compFraction,
                                                         kVapourLiquid );
    }
    else
    {
      // Initialise the trial compositions using Wilson k-Values
      KValueInitialization::computeWilsonGasLiquidKvalue( m_numComponents,
                                                          pressure,
                                                          temperature,
                                                          componentProperties,
                                                          kVapourLiquid );
    }
  }

private:
  integer const m_numComponents;
  integer const m_liquidIndex;
  integer const m_vapourIndex;
  FlashData m_flashData;
  arrayView1d< real64 const > const m_componentCriticalVolume;
  arrayView1d< real64 const > const m_continuousFlashParameters;
  arrayView1d< integer const > const m_discreteFlashParameters;
  /// Flag to use the tangent-plane stability test (same cubic equation of state for both phases, no water)
  bool const m_useTangentPlaneStability;
};

class NegativeTwoPhaseFlashModel : public FunctionBase
{
public:
  NegativeTwoPhaseFlashModel( string const & name,
                              ComponentProperties const & componentProperties,
                              ModelParameters const & modelParameters,
                              arrayView1d< integer const > const phaseTypes );

  static string catalogName();

  FunctionType functionType() const override
  {
    return FunctionType::FLASH;
  }

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = NegativeTwoPhaseFlashModelUpdate;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const;

  // Create parameters unique to this model
  static std::unique_ptr< ModelParameters > createParameters( std::unique_ptr< ModelParameters > parameters );

  /**
   * @brief Tell if a fluid can use the tangent-plane stability test
   * @details The test applies when both phases use the same cubic equation of state (Peng-Robinson or
   *          Soave-Redlich-Kwong), which then share all their parameters, and when the fluid has no water
   *          component whatever its amount. A component counts as water if it is typed as water or if both its
   *          molar weight and its critical temperature are those of water. Other fluids keep the stability test
   *          of StabilityTest.
   * @param[in] componentProperties The compositional component properties
   * @param[in] liquidEos The equation of state of the liquid phase
   * @param[in] vapourEos The equation of state of the vapour phase
   * @return true if the tangent-plane stability test applies
   */
  static bool isTangentPlaneStabilityApplicable( ComponentProperties const & componentProperties,
                                                 EquationOfStateType const liquidEos,
                                                 EquationOfStateType const vapourEos );

  // Determine phase ordering
  static void calculatePhaseOrdering( arrayView1d< integer const > const & phaseTypes,
                                      arrayView1d< integer > const & phaseOrder );

private:
  ModelParameters const & m_parameters;
  arrayView1d< integer const > const m_phaseTypes;
};

} // end namespace compositional

} // end namespace constitutive

} // end namespace geos

#endif //GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_MODELS_NEGATIVETWOPHASEFLASHMODEL_HPP_
