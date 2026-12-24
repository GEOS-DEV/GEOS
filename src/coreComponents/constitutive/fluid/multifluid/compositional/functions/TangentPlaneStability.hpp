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
 * @file TangentPlaneStability.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_TANGENTPLANESTABILITY_HPP_
#define GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_TANGENTPLANESTABILITY_HPP_

#include "KValueInitialization.hpp"
#include "FugacityCalculator.hpp"
#include "Utilities.hpp"
#include "constitutive/fluid/multifluid/Layouts.hpp"
#include "constitutive/fluid/multifluid/MultiFluidConstants.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/ComponentProperties.hpp"
#include "constitutive/fluid/multifluid/compositional/parameters/FlashParameters.hpp"
#include "constitutive/fluid/multifluid/compositional/functions/FlashData.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

/**
 * @brief Outcome of the tangent-plane stability test
 * @details Stable is a finite-search verdict: every trial converged and none reached a tangent-plane distance
 *          below the threshold. It is not a proof of global thermodynamic stability.
 */
enum class StabilityOutcome : integer
{
  Stable,       ///< All trials converged and no instability witness was found
  Unstable,     ///< A trial phase reached a tangent-plane distance below the threshold
  Undetermined  ///< No witness was found and at least one trial did not converge (or no iteration was allowed)
};

/**
 * @brief Tangent-plane stability test (Michelsen, 1982) for a mixture whose two phases use the same cubic
 *        equation of state.
 * @details The modified tangent-plane distance of a trial phase W (un-normalised) against the feed z is
 *            tm( W ) = 1 + sum_i W_i ( ln W_i + ln phi_i( W / sum W ) - h_i - 1 ),  h_i = ln z_i + ln phi_i( z ).
 *          It is 1 - sum W at a stationary point, and tm( W ) < 0 implies a negative tangent-plane distance at
 *          the composition W / sum W whether or not the iteration has converged. Each trial is minimised by
 *          successive substitution followed by Newton steps in the variables alpha_i = 2 sqrt( W_i ).
 */
struct TangentPlaneStability
{
private:
  static constexpr integer maxNumComps = MultiFluidConstants::MAX_NUM_COMPONENTS;
  static constexpr integer maxNumDofs = MultiFluidConstants::MAX_NUM_COMPONENTS + 2;
  using Deriv = constitutive::multifluid::DerivativeOffset;

  /// Norm of the stationarity residual below which Newton steps replace successive substitution
  static constexpr real64 newtonSwitchResidual = 1.0e-3;
  /// Number of successive substitution steps after which Newton steps are tried whatever the residual
  static constexpr integer newtonSwitchIteration = 5;
  /// Largest number of diagonal shifts tried to obtain a positive definite Hessian and a descent direction
  static constexpr integer maxNumShifts = 12;
  /// Smallest diagonal shift, relative to the largest diagonal entry of the Hessian
  static constexpr real64 minRelativeShift = 1.0e-6;
  /// Growth factor of the diagonal shift
  static constexpr real64 shiftGrowth = 10.0;
  /// Largest number of halvings of a Newton step
  static constexpr integer maxNumStepCuts = 6;
  /// Fraction of the distance to the positivity bound that a Newton step may cover
  static constexpr real64 positivityFraction = 0.9;
  /// Difference on the logarithm of the k-values above which fresh k-values give additional trial phases
  static constexpr real64 freshKValueDistance = 1.0e-2;
  /// Number of trial phases: stored k-values (2), fresh k-values (2), uniform composition
  static constexpr integer maxNumTrials = 5;
  /// Number of Newton steps that refine the returned stationary point: its derivatives assume an exact stationary point
  static constexpr integer maxNumRefinementSteps = 2;
  /// Residual norm below which a stationary point is not refined (round-off level)
  static constexpr real64 refinementTolerance = 1.0e-13;
  /// Relative round-off of the tangent-plane distance: a step that reduces the residual is accepted within it
  static constexpr real64 distanceRoundOff = 1.0e-13;

public:
  /// Instability threshold used by the second, near-boundary stability search.
  static constexpr real64 refinedStabilityThreshold = -1.0e-12;

  /**
   * @brief Perform the stability test
   * @param[in] numComps number of components
   * @param[in] pressure pressure
   * @param[in] temperature temperature
   * @param[in] composition composition of the mixture (used as given, it need not sum to one)
   * @param[in] componentProperties The compositional component properties
   * @param[in] equationOfState The equation of state of both phases
   * @param[in] flashData The parameters required for the flash
   * @param[in] kValues the stored k-values, used to create trial phases
   * @param[in] continuousFlashParameters List of continuous (float) parameters for flash
   * @param[in] discreteFlashParameters List of discrete (integer) parameters for flash
   * @param[out] tangentPlaneDistance modified tangent-plane distance of the normalised feed: at the witness if the
   *             mixture is unstable, otherwise the lowest value among the converged trials (zero if none)
   * @param[out] incipientComposition normalised composition of the incipient phase: the witness if the mixture is
   *             unstable; otherwise the converged stationary point furthest from the feed, or the feed if no
   *             trial converged
   * @param[out] convergedBoundary optional flag for a converged search in the boundary band
   * @return the outcome of the test: Unstable if an iterate has a distance below the threshold; Stable if every
   *         trial converged and every converged stationary point away from the feed has a distance of at least the
   *         opposite of the threshold; Undetermined otherwise (a trial did not converge, or a stationary point away
   *         from the feed lies in the band around zero, that is on a phase boundary). The flash runs when the
   *         outcome is not Stable.
   * @note With a feed that does not sum to one the iteration follows the convention of StabilityTest (h evaluated
   *       at the feed as given, trial composition normalised to one), so that StabilityTest::computeDerivatives
   *       applies to the returned composition. The decision uses the distance of the normalised feed, which is
   *       zero at the trivial solution to second order in the deviation of the sum from one.
   */
  template< integer USD1, integer USD2 >
  GEOS_HOST_DEVICE
  static StabilityOutcome compute( integer const numComps,
                                   real64 const pressure,
                                   real64 const temperature,
                                   arraySlice1d< real64 const, USD1 > const & composition,
                                   ComponentProperties::KernelWrapper const & componentProperties,
                                   EquationOfStateType const equationOfState,
                                   FlashData const & flashData,
                                   arraySlice1d< real64 const, USD2 > const & kValues,
                                   arraySlice1d< real64 const > const & continuousFlashParameters,
                                   arraySlice1d< integer const > const & discreteFlashParameters,
                                   real64 & tangentPlaneDistance,
                                   arraySlice1d< real64 > const & incipientComposition,
                                   bool * const convergedBoundary = nullptr )
  {
    if( convergedBoundary != nullptr )
    {
      *convergedBoundary = false;
    }
    integer const numDofs = numComps + 2;

    stackArray2d< real64, 10*maxNumComps > workSpace( 10, numComps );
    arraySlice1d< real64 > const logFugacity = workSpace[0];
    arraySlice1d< real64 > const hyperplane = workSpace[1];        // h_i of the feed as given
    arraySlice1d< real64 > const feedShift = workSpace[2];         // h_i minus the h_i of the normalised feed
    arraySlice1d< real64 > const trial = workSpace[3];             // W_i
    arraySlice1d< real64 > const normalizedTrial = workSpace[4];   // W_i / sum W
    arraySlice1d< real64 > const residual = workSpace[5];          // r_i = ln W_i + ln phi_i - h_i
    arraySlice1d< real64 > const candidate = workSpace[6];         // W_i of a tentative Newton step
    arraySlice1d< real64 > const direction = workSpace[7];         // Newton direction in alpha
    arraySlice1d< real64 > const freshKValues = workSpace[8];
    arraySlice1d< real64 > const incipientTrial = workSpace[9];    // W_i of the converged point furthest from the feed
    stackArray2d< real64, maxNumComps * maxNumDofs > logFugacityDerivs( numComps, numDofs );
    stackArray2d< real64, 2 * maxNumComps * maxNumComps > hessianWork( 2 * numComps, numComps );
    stackArray1d< integer, maxNumComps > availableComponents( numComps );

    LvArray::forValuesInSlice( workSpace.toSlice(), setZero );

    // A trace in the feed can be enriched in the incipient phase. Retain normal
    // positive mole fractions in the logarithmic stability search.
    integer const numPresent = calculatePresentComponents( numComps, composition, availableComponents, LvArray::NumericLimits< real64 >::min );
    auto const presentComponents = availableComponents.toSliceConst();

    integer const maxIterations = discreteFlashParameters[FlashParameters::STABILITY_MAX_ITERATIONS];
    real64 const stabilityThreshold = continuousFlashParameters[FlashParameters::STABILITY_THRESHOLD];
    real64 const stabilityTolerance = continuousFlashParameters[FlashParameters::STABILITY_TOLERANCE];

    // Default results: the feed, as a normalised composition
    real64 feedTotal = 0.0;
    for( integer const ic : presentComponents )
    {
      feedTotal += composition[ic];
    }
    for( integer ic = 0; ic < numComps; ++ic )
    {
      incipientComposition[ic] = 0.0;
    }
    for( integer const ic : presentComponents )
    {
      incipientComposition[ic] = composition[ic] / feedTotal;
    }
    tangentPlaneDistance = 0.0;

    if( maxIterations <= 0 || numPresent == 0 )
    {
      return StabilityOutcome::Undetermined;
    }

    // Hyperplane of the feed as given: h_i = ln z_i + ln phi_i( z )
    FugacityCalculator::computeLogFugacity( numComps,
                                            pressure,
                                            temperature,
                                            composition,
                                            componentProperties,
                                            equationOfState,
                                            flashData,
                                            logFugacity );
    for( integer const ic : presentComponents )
    {
      hyperplane[ic] = LvArray::math::log( composition[ic] ) + logFugacity[ic];
    }

    // Shift between the hyperplane of the feed as given and that of the normalised feed. The decision is made
    // with the tangent-plane distance of the normalised feed, which vanishes at the trivial solution.
    if( MultiFluidConstants::epsilon < LvArray::math::abs( feedTotal - 1.0 ) )
    {
      for( integer const ic : presentComponents )
      {
        normalizedTrial[ic] = composition[ic] / feedTotal;
      }
      FugacityCalculator::computeLogFugacity( numComps,
                                              pressure,
                                              temperature,
                                              normalizedTrial.toSliceConst(),
                                              componentProperties,
                                              equationOfState,
                                              flashData,
                                              residual );
      for( integer const ic : presentComponents )
      {
        feedShift[ic] = LvArray::math::log( feedTotal ) + logFugacity[ic] - residual[ic];
      }
    }

    // Fresh (Wilson) k-values give two more trial phases when they differ from the stored ones
    KValueInitialization::computeWilsonGasLiquidKvalue( numComps,
                                                        pressure,
                                                        temperature,
                                                        componentProperties,
                                                        freshKValues );
    real64 kValueDistance = 0.0;
    for( integer const ic : presentComponents )
    {
      kValueDistance = LvArray::math::max( kValueDistance,
                                           LvArray::math::abs( LvArray::math::log( kValues[ic] ) - LvArray::math::log( freshKValues[ic] ) ) );
    }
    bool const useFreshKValues = freshKValueDistance < kValueDistance;

    bool allConverged = true;
    bool anyConverged = false;
    real64 maxDistanceToFeed = -1.0;
    real64 lowestDistance = LvArray::NumericLimits< real64 >::max;
    integer incipientIterations = 0;

    // Boundary band: a converged stationary point away from the feed whose distance lies between the threshold and its
    // opposite is not a proof either way. The mixture sits on a phase boundary, where a decision made on the sign of
    // a distance smaller than the threshold would make the phase split jump at the edge of the band (for a nearly
    // pure mixture the distance is small in the whole two-phase window). Such states are left to the flash.
    // "Away from the feed": squared distance on the logarithms above the limit used by StabilityTest.
    real64 const minDistanceToTrivialSolution = LvArray::math::max( 1.0e-4, -stabilityThreshold );
    bool onBoundary = false;

    for( integer trialIndex = 0; trialIndex < maxNumTrials; ++trialIndex )
    {
      // Starting composition of the trial phase
      if( trialIndex == 4 )
      {
        for( integer const ic : presentComponents )
        {
          trial[ic] = 1.0 / numPresent;
        }
      }
      else
      {
        if( 1 < trialIndex && !useFreshKValues )
        {
          continue;
        }
        real64 const exponent = ( trialIndex % 2 == 0 ) ? 1.0 : -1.0;
        for( integer const ic : presentComponents )
        {
          real64 const kValue = ( trialIndex < 2 ) ? kValues[ic] : freshKValues[ic];
          trial[ic] = LvArray::math::exp( LvArray::math::log( composition[ic] ) + exponent * LvArray::math::log( kValue ) );
        }
      }

      real64 trialDistance = 0.0;   // tm of the iterate for the feed as given, the function that is minimised
      real64 feedDistance = 0.0;    // tm of the iterate for the normalised feed, used for the decision
      real64 residualNorm = 0.0;
      bool finite = evaluate( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                              hyperplane.toSliceConst(), feedShift.toSliceConst(), trial.toSliceConst(),
                              normalizedTrial, logFugacity, residual, trialDistance, feedDistance, residualNorm );

      bool converged = false;
      bool witness = false;
      integer trialIterations = 0;
      for( integer iterationCount = 0; finite; ++iterationCount )
      {
        // A negative tangent-plane distance is a proof of instability at any iterate
        if( feedDistance < stabilityThreshold )
        {
          witness = true;
          break;
        }
        if( residualNorm < stabilityTolerance )
        {
          converged = true;
          trialIterations = iterationCount;
          break;
        }
        if( maxIterations <= iterationCount )
        {
          break;
        }

        bool accepted = false;
        if( residualNorm < newtonSwitchResidual || newtonSwitchIteration <= iterationCount )
        {
          accepted = newtonStep( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                                 hyperplane.toSliceConst(), feedShift.toSliceConst(),
                                 logFugacityDerivs.toSlice(), hessianWork.toSlice(), direction, candidate,
                                 trial, normalizedTrial, logFugacity, residual, trialDistance, feedDistance, residualNorm,
                                 stabilityThreshold, false );
        }
        if( !accepted )
        {
          // Successive substitution: ln W_i = h_i - ln phi_i( y )
          for( integer const ic : presentComponents )
          {
            trial[ic] = LvArray::math::exp( hyperplane[ic] - logFugacity[ic] );
          }
          finite = evaluate( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                             hyperplane.toSliceConst(), feedShift.toSliceConst(), trial.toSliceConst(),
                             normalizedTrial, logFugacity, residual, trialDistance, feedDistance, residualNorm );
        }
      }

      if( witness )
      {
        tangentPlaneDistance = feedDistance;
        for( integer const ic : presentComponents )
        {
          incipientComposition[ic] = normalizedTrial[ic];
        }
        return StabilityOutcome::Unstable;
      }

      allConverged = allConverged && converged;
      if( converged )
      {
        anyConverged = true;
        lowestDistance = LvArray::math::min( lowestDistance, feedDistance );
        // Among the converged stationary points the one furthest from the feed is the incipient phase
        real64 distanceToFeed = 0.0;
        for( integer const ic : presentComponents )
        {
          real64 const dZ = LvArray::math::log( normalizedTrial[ic] ) - LvArray::math::log( composition[ic] );
          distanceToFeed += dZ * dZ;
        }
        onBoundary = onBoundary || ( minDistanceToTrivialSolution < distanceToFeed && feedDistance < -stabilityThreshold );
        if( maxDistanceToFeed < distanceToFeed )
        {
          maxDistanceToFeed = distanceToFeed;
          incipientIterations = trialIterations;
          for( integer const ic : presentComponents )
          {
            incipientTrial[ic] = trial[ic];
            incipientComposition[ic] = normalizedTrial[ic];
          }
        }
      }
    }

    // Refinement of the returned stationary point, the only one passed to StabilityTest::computeDerivatives, which
    // assumes an exact stationary point. At most maxNumRefinementSteps Newton steps, counted within the iteration
    // budget of its trial. Keep the already converged stationary point unless a step improves its residual.
    // A distance below the threshold is a witness even if the step increases the residual.
    if( allConverged && anyConverged )
    {
      real64 trialDistance = 0.0;
      real64 feedDistance = 0.0;
      real64 residualNorm = 0.0;
      for( integer const ic : presentComponents )
      {
        trial[ic] = incipientTrial[ic];
      }
      bool const finite = evaluate( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                                    hyperplane.toSliceConst(), feedShift.toSliceConst(), trial.toSliceConst(),
                                    normalizedTrial, logFugacity, residual, trialDistance, feedDistance, residualNorm );
      if( finite )
      {
        for( integer refinementCount = 0;
             refinementCount < maxNumRefinementSteps && incipientIterations + refinementCount < maxIterations &&
             refinementTolerance < residualNorm && stabilityThreshold <= feedDistance;
             ++refinementCount )
        {
          if( !newtonStep( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                           hyperplane.toSliceConst(), feedShift.toSliceConst(),
                           logFugacityDerivs.toSlice(), hessianWork.toSlice(), direction, candidate,
                           trial, normalizedTrial, logFugacity, residual, trialDistance, feedDistance, residualNorm,
                           stabilityThreshold, true ) )
          {
            break;
          }
        }
        for( integer const ic : presentComponents )
        {
          incipientComposition[ic] = normalizedTrial[ic];
        }
        if( feedDistance < stabilityThreshold )
        {
          tangentPlaneDistance = feedDistance;
          return StabilityOutcome::Unstable;
        }
        lowestDistance = LvArray::math::min( lowestDistance, feedDistance );
        onBoundary = onBoundary || ( minDistanceToTrivialSolution < maxDistanceToFeed && feedDistance < -stabilityThreshold );
      }
    }

    if( anyConverged )
    {
      tangentPlaneDistance = lowestDistance;
      // Near a critical point a distinct lower-energy trial can be very close to the feed.
      // Preserve the configured instability threshold, but send a resolved negative distance
      // within its boundary band to the flash even when the composition-distance test misses it.
      // Binary tie-line recovery can also resolve a metastable feed with a weak negative
      // distance inside the refined threshold. Exclude cancellation noise at the trivial root.
      real64 const distanceRoundoff = 32.0 * numPresent * MultiFluidConstants::epsilon;
      onBoundary = onBoundary || ( numComps == 2 && lowestDistance < -distanceRoundoff );
    }
    if( convergedBoundary != nullptr )
    {
      *convergedBoundary = allConverged && onBoundary;
    }
    return ( allConverged && !onBoundary ) ? StabilityOutcome::Stable : StabilityOutcome::Undetermined;
  }

private:
  /**
   * @brief Evaluate the residual and the tangent-plane distances of a trial phase
   * @param[in] numComps number of components
   * @param[in] pressure pressure
   * @param[in] temperature temperature
   * @param[in] componentProperties The compositional component properties
   * @param[in] equationOfState The equation of state
   * @param[in] flashData The parameters required for the flash
   * @param[in] presentComponents indices of the components present in the feed
   * @param[in] hyperplane h_i of the feed as given
   * @param[in] feedShift difference between h_i of the feed as given and h_i of the normalised feed
   * @param[in] trial un-normalised composition W of the trial phase
   * @param[out] normalizedTrial W / sum W
   * @param[out] logFugacity ln phi_i( W / sum W )
   * @param[out] residual r_i = ln W_i + ln phi_i - h_i
   * @param[out] trialDistance tm( W ) for the feed as given
   * @param[out] feedDistance tm( W ) for the normalised feed
   * @param[out] residualNorm 2-norm of the residual
   * @return true if all the values are finite
   */
  GEOS_HOST_DEVICE
  static bool evaluate( integer const numComps,
                        real64 const pressure,
                        real64 const temperature,
                        ComponentProperties::KernelWrapper const & componentProperties,
                        EquationOfStateType const equationOfState,
                        FlashData const & flashData,
                        arraySlice1d< integer const > const & presentComponents,
                        arraySlice1d< real64 const > const & hyperplane,
                        arraySlice1d< real64 const > const & feedShift,
                        arraySlice1d< real64 const > const & trial,
                        arraySlice1d< real64 > const & normalizedTrial,
                        arraySlice1d< real64 > const & logFugacity,
                        arraySlice1d< real64 > const & residual,
                        real64 & trialDistance,
                        real64 & feedDistance,
                        real64 & residualNorm )
  {
    real64 trialTotal = 0.0;
    for( integer const ic : presentComponents )
    {
      trialTotal += trial[ic];
    }
    // The comparisons are false for a NaN and for a non-positive or infinite total
    if( !( 0.0 < trialTotal && trialTotal < LvArray::NumericLimits< real64 >::max ) )
    {
      return false;
    }
    for( integer const ic : presentComponents )
    {
      if( !( 0.0 < trial[ic] ) )
      {
        return false;
      }
      normalizedTrial[ic] = trial[ic] / trialTotal;
    }
    FugacityCalculator::computeLogFugacity( numComps,
                                            pressure,
                                            temperature,
                                            normalizedTrial.toSliceConst(),
                                            componentProperties,
                                            equationOfState,
                                            flashData,
                                            logFugacity );
    trialDistance = 1.0;
    feedDistance = 1.0;
    residualNorm = 0.0;
    for( integer const ic : presentComponents )
    {
      residual[ic] = LvArray::math::log( trial[ic] ) + logFugacity[ic] - hyperplane[ic];
      trialDistance += trial[ic] * ( residual[ic] - 1.0 );
      feedDistance += trial[ic] * ( residual[ic] + feedShift[ic] - 1.0 );
      residualNorm += residual[ic] * residual[ic];
    }
    residualNorm = LvArray::math::sqrt( residualNorm );
    return ( residualNorm < LvArray::NumericLimits< real64 >::max ) &&
           ( LvArray::math::abs( trialDistance ) < LvArray::NumericLimits< real64 >::max );
  }

  /**
   * @brief Attempt a safeguarded Newton step in the variables alpha_i = 2 sqrt( W_i )
   * @details The gradient is sqrt( W_i ) r_i and the Hessian is
   *            H_ij = delta_ij ( 1 + r_i / 2 ) + sqrt( W_i W_j ) d ln phi_i / d W_j.
   *          A diagonal shift is added until the Hessian is positive definite and the direction is a descent
   *          direction; the step is limited so that every alpha_i stays positive and halved until the
   *          tangent-plane distance decreases, or, within the round-off of the distance, the residual decreases.
   *          During refinement of an already converged point, require a residual decrease or an instability witness.
   * @param[in] numComps number of components
   * @param[in] pressure pressure
   * @param[in] temperature temperature
   * @param[in] componentProperties The compositional component properties
   * @param[in] equationOfState The equation of state
   * @param[in] flashData The parameters required for the flash
   * @param[in] presentComponents indices of the components present in the feed
   * @param[in] hyperplane h_i of the feed as given
   * @param[in] feedShift difference between h_i of the feed as given and h_i of the normalised feed
   * @param[out] logFugacityDerivs workspace for the derivatives of the fugacity coefficients
   * @param[out] hessianWork workspace for the Hessian and its factor
   * @param[out] direction workspace for the Newton direction
   * @param[out] candidate workspace for the tentative composition
   * @param[in,out] trial un-normalised composition W of the trial phase, updated if the step is accepted
   * @param[in,out] normalizedTrial W / sum W, updated if the step is accepted
   * @param[in,out] logFugacity ln phi_i( W / sum W ), updated if the step is accepted
   * @param[in,out] residual r_i, updated if the step is accepted
   * @param[in,out] trialDistance tm( W ) for the feed as given, updated if the step is accepted
   * @param[in,out] feedDistance tm( W ) for the normalised feed, updated if the step is accepted
   * @param[in,out] residualNorm 2-norm of the residual, updated if the step is accepted
   * @param[in] stabilityThreshold threshold below which a normalised trial proves instability
   * @param[in] refineStationaryPoint whether the trial has already converged and is being refined
   * @return true if a step was accepted; otherwise the state of the trial phase is unchanged
   */
  GEOS_HOST_DEVICE
  static bool newtonStep( integer const numComps,
                          real64 const pressure,
                          real64 const temperature,
                          ComponentProperties::KernelWrapper const & componentProperties,
                          EquationOfStateType const equationOfState,
                          FlashData const & flashData,
                          arraySlice1d< integer const > const & presentComponents,
                          arraySlice1d< real64 const > const & hyperplane,
                          arraySlice1d< real64 const > const & feedShift,
                          arraySlice2d< real64 > const & logFugacityDerivs,
                          arraySlice2d< real64 > const & hessianWork,
                          arraySlice1d< real64 > const & direction,
                          arraySlice1d< real64 > const & candidate,
                          arraySlice1d< real64 > const & trial,
                          arraySlice1d< real64 > const & normalizedTrial,
                          arraySlice1d< real64 > const & logFugacity,
                          arraySlice1d< real64 > const & residual,
                          real64 & trialDistance,
                          real64 & feedDistance,
                          real64 & residualNorm,
                          real64 const stabilityThreshold,
                          bool const refineStationaryPoint )
  {
    integer const numPresent = presentComponents.size();
    stackArray2d< real64, 4 * maxNumComps > stepWork( 4, numComps );
    arraySlice1d< real64 > const gradient = stepWork[0];
    arraySlice1d< real64 > const candidateNormalized = stepWork[1];
    arraySlice1d< real64 > const candidateLogFugacity = stepWork[2];
    arraySlice1d< real64 > const candidateResidual = stepWork[3];

    // Derivatives of the fugacity coefficients with respect to the (unconstrained) mole fractions
    FugacityCalculator::computeLogFugacityDerivatives( numComps,
                                                       pressure,
                                                       temperature,
                                                       normalizedTrial.toSliceConst(),
                                                       componentProperties,
                                                       equationOfState,
                                                       flashData,
                                                       candidateLogFugacity,
                                                       logFugacityDerivs );

    real64 trialTotal = 0.0;
    for( integer const ic : presentComponents )
    {
      trialTotal += trial[ic];
    }

    // Hessian in the upper block of the workspace (rows 0 to numPresent-1), indexed on the present components
    real64 maxDiagonal = 0.0;
    for( integer i = 0; i < numPresent; ++i )
    {
      integer const ic = presentComponents[i];
      real64 dLogFugacity_dTotal = 0.0;   // sum_k d ln phi_i / d x_k * y_k
      for( integer const kc : presentComponents )
      {
        dLogFugacity_dTotal += logFugacityDerivs( ic, Deriv::dC + kc ) * normalizedTrial[kc];
      }
      real64 const sqrtWi = LvArray::math::sqrt( trial[ic] );
      gradient[i] = sqrtWi * residual[ic];
      for( integer j = 0; j < numPresent; ++j )
      {
        integer const jc = presentComponents[j];
        real64 const dLogFugacity_dTrial = ( logFugacityDerivs( ic, Deriv::dC + jc ) - dLogFugacity_dTotal ) / trialTotal;
        hessianWork( i, j ) = sqrtWi * LvArray::math::sqrt( trial[jc] ) * dLogFugacity_dTrial;
      }
      hessianWork( i, i ) += 1.0 + 0.5 * residual[ic];
    }
    // The exact Hessian is symmetric: remove the round-off asymmetry
    for( integer i = 0; i < numPresent; ++i )
    {
      for( integer j = 0; j < i; ++j )
      {
        real64 const average = 0.5 * ( hessianWork( i, j ) + hessianWork( j, i ) );
        hessianWork( i, j ) = average;
        hessianWork( j, i ) = average;
      }
      maxDiagonal = LvArray::math::max( maxDiagonal, LvArray::math::abs( hessianWork( i, i ) ) );
    }

    // Direction: ( H + shift I ) p = -g, with H + shift I positive definite and g.p < 0
    bool haveDirection = false;
    real64 shift = 0.0;
    for( integer shiftCount = 0; shiftCount < maxNumShifts && !haveDirection; ++shiftCount )
    {
      if( choleskySolve( numPresent, numComps, shift, hessianWork, gradient.toSliceConst(), direction ) )
      {
        real64 slope = 0.0;
        bool finite = true;
        for( integer i = 0; i < numPresent; ++i )
        {
          slope += gradient[i] * direction[i];
          finite = finite && ( LvArray::math::abs( direction[i] ) < LvArray::NumericLimits< real64 >::max );
        }
        haveDirection = finite && slope < 0.0;
      }
      if( !haveDirection )
      {
        shift = LvArray::math::max( shiftGrowth * shift, minRelativeShift * LvArray::math::max( 1.0, maxDiagonal ) );
      }
    }
    if( !haveDirection )
    {
      return false;
    }

    // Positivity of alpha_i = 2 sqrt( W_i )
    real64 stepLength = 1.0;
    for( integer i = 0; i < numPresent; ++i )
    {
      if( direction[i] < 0.0 )
      {
        real64 const alpha = 2.0 * LvArray::math::sqrt( trial[presentComponents[i]] );
        stepLength = LvArray::math::min( stepLength, -positivityFraction * alpha / direction[i] );
      }
    }

    for( integer cutCount = 0; cutCount < maxNumStepCuts; ++cutCount )
    {
      for( integer i = 0; i < numPresent; ++i )
      {
        integer const ic = presentComponents[i];
        real64 const alpha = 2.0 * LvArray::math::sqrt( trial[ic] ) + stepLength * direction[i];
        candidate[ic] = 0.25 * alpha * alpha;
      }
      real64 candidateTrialDistance = 0.0;
      real64 candidateFeedDistance = 0.0;
      real64 candidateResidualNorm = 0.0;
      bool const finite = evaluate( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                                    hyperplane, feedShift, candidate.toSliceConst(),
                                    candidateNormalized, candidateLogFugacity, candidateResidual,
                                    candidateTrialDistance, candidateFeedDistance, candidateResidualNorm );
      // Close to a stationary point the decrease of the distance is below its round-off: the step is then
      // accepted if it reduces the residual
      bool const decreases = !refineStationaryPoint && candidateTrialDistance < trialDistance;
      bool const refines = candidateResidualNorm < residualNorm &&
                           candidateTrialDistance < trialDistance + distanceRoundOff * ( 1.0 + LvArray::math::abs( trialDistance ) );
      bool const witness = refineStationaryPoint && candidateFeedDistance < stabilityThreshold;
      if( finite && ( decreases || refines || witness ) )
      {
        for( integer const ic : presentComponents )
        {
          trial[ic] = candidate[ic];
          normalizedTrial[ic] = candidateNormalized[ic];
          logFugacity[ic] = candidateLogFugacity[ic];
          residual[ic] = candidateResidual[ic];
        }
        trialDistance = candidateTrialDistance;
        feedDistance = candidateFeedDistance;
        residualNorm = candidateResidualNorm;
        return true;
      }
      stepLength *= 0.5;
    }
    return false;
  }

  /**
   * @brief Solve ( H + shift I ) x = -b by a Cholesky factorisation
   * @param[in] size size of the system
   * @param[in] offset row offset of the factor in the workspace
   * @param[in] shift diagonal shift
   * @param[in,out] work workspace: H in rows 0 to size-1 (not modified), the factor in rows offset to offset+size-1
   * @param[in] rhs the vector b
   * @param[out] solution the solution x
   * @return true if the shifted matrix is positive definite
   */
  GEOS_HOST_DEVICE
  static bool choleskySolve( integer const size,
                             integer const offset,
                             real64 const shift,
                             arraySlice2d< real64 > const & work,
                             arraySlice1d< real64 const > const & rhs,
                             arraySlice1d< real64 > const & solution )
  {
    for( integer i = 0; i < size; ++i )
    {
      for( integer j = 0; j <= i; ++j )
      {
        real64 sum = work( i, j ) + ( ( i == j ) ? shift : 0.0 );
        for( integer k = 0; k < j; ++k )
        {
          sum -= work( offset + i, k ) * work( offset + j, k );
        }
        if( i == j )
        {
          // The comparison is false for a NaN
          if( !( MultiFluidConstants::epsilon < sum ) )
          {
            return false;
          }
          work( offset + i, i ) = LvArray::math::sqrt( sum );
        }
        else
        {
          work( offset + i, j ) = sum / work( offset + j, j );
        }
      }
    }
    // Forward substitution: L w = -b
    for( integer i = 0; i < size; ++i )
    {
      real64 sum = -rhs[i];
      for( integer k = 0; k < i; ++k )
      {
        sum -= work( offset + i, k ) * solution[k];
      }
      solution[i] = sum / work( offset + i, i );
    }
    // Backward substitution: L^T x = w
    for( integer i = size - 1; 0 <= i; --i )
    {
      real64 sum = solution[i];
      for( integer k = i + 1; k < size; ++k )
      {
        sum -= work( offset + k, i ) * solution[k];
      }
      solution[i] = sum / work( offset + i, i );
    }
    return true;
  }
};

} // namespace compositional

} // namespace constitutive

} // namespace geos

#endif //GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_TANGENTPLANESTABILITY_HPP_
