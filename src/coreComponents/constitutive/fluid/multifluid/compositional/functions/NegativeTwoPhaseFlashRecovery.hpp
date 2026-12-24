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
 * @file NegativeTwoPhaseFlashRecovery.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_NEGATIVETWOPHASEFLASHRECOVERY_HPP_
#define GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_NEGATIVETWOPHASEFLASHRECOVERY_HPP_

#include <cmath>

#include "RachfordRice.hpp"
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
 * @brief Second-order recovery of a two-phase flash that successive substitution did not converge
 * @details Near a critical point successive substitution on the k-values converges linearly with a ratio close to
 *          one and can stop at its iteration limit while the iterate is already close to the solution. This function
 *          continues from the k-values it left with Newton steps on the Gibbs energy of the split, over the vapour
 *          mole numbers v (liquid l = z - v):
 *            g_i = ln f_i(y) - ln f_i(x),
 *            H_ij = ( z_i / ( x_i y_i ) delta_ij - 1 + V Phi^L_ij + L Phi^V_ij ) / ( L V ),  Phi_ij = n d ln phi_i / d n_j,
 *          with a diagonal shift until H is positive definite, a step limited so that both phases keep every component,
 *          and step halving until the Gibbs energy decreases. Both phases use the same equation of state.
 *          A result is accepted only if the iteration converges (fugacity equality to the flash tolerance) and the split
 *          has physical phase fractions and positive compositions, satisfies the component material balance, has
 *          distinct phases, and has a Gibbs energy below that of the single phase; otherwise nothing is changed.
 */
struct NegativeTwoPhaseFlashRecovery
{
private:
  static constexpr integer maxNumComps = MultiFluidConstants::MAX_NUM_COMPONENTS;
  static constexpr integer maxNumDofs = MultiFluidConstants::MAX_NUM_COMPONENTS + 2;
  /// Maximum number of Newton steps
  static constexpr integer maxNewtonIterations = 30;
  /// Maximum number of step halvings
  static constexpr integer maxNumStepCuts = 30;
  /// Maximum number of diagonal shifts
  static constexpr integer maxNumShifts = 12;
  /// Fraction of the distance to the bounds 0 < v_i < z_i allowed in one step
  static constexpr real64 boundFraction = 0.9;
  /// Largest difference between the phase compositions below which the phases are identical
  static constexpr real64 identicalPhaseTolerance = 1.0e-10;
  /// Relative margin by which the Gibbs energy of the split must be below that of the single phase. Convergence to a
  /// gradient norm of the flash tolerance (1e-8 by default) leaves an error of the order of its square on the Gibbs
  /// energy, and its evaluation carries round-off of a few 1e-16: the margin is well above both.
  static constexpr real64 gibbsMargin = 1.0e-12;
  /// Largest component material-balance residual | z_i - ( L x_i + V y_i ) | of an accepted split
  static constexpr real64 materialBalanceTolerance = 1.0e-12;

public:
  enum class DiluteOutcome { Unresolved, Liquid, Vapour, Split };

  /**
   * @brief Resolve a near-pure feed on distinct liquid and vapour cubic roots.
   * @details Near pure-component saturation, the phase compositions may differ by less than the
   *          ordinary flash tolerance even with a macroscopic vapour fraction. For each trial
   *          fraction, equilibrate K on the outer roots at normalized compositions. The signs of
   *          the resulting Rachford-Rice function at zero and one distinguish a split from a
   *          homogeneous feed. All positive feed components enter that balance.
   */
  template< typename EOS, integer USD1, integer USD2, integer USD3 >
  GEOS_HOST_DEVICE
  static DiluteOutcome resolveDilute( integer const n, real64 const pressure, real64 const temperature,
                                      arraySlice1d< real64 const, USD1 > const & feed,
                                      ComponentProperties::KernelWrapper const & properties,
                                      arraySlice1d< real64, USD2 > const & kValues, real64 & vapourFraction,
                                      arraySlice1d< real64, USD3 > const & liquid, arraySlice1d< real64, USD3 > const & vapour,
                                      arraySlice1d< real64 > const & incipient, bool const nearBoundaryTrialOnly )
  {
    using Model = CubicEOSPhaseModel< EOS >;
    constexpr real64 eps = MultiFluidConstants::epsilon;
    typename Model::template StackVariables< false > stack( n, properties.m_componentBinaryCoeff.toSliceConst() );
    Model::initialiseStack( n, pressure, temperature, properties, stack );
    stackArray2d< real64, 5*maxNumComps > work( 5, n );
    auto const x = work[0], y = work[1], phiL = work[2], phiV = work[3], logK = work[4];
    for( integer i = 0; i < n; ++i )
    {
      x[i] = y[i] = feed[i];
      logK[i] = 0.0;
    }

    real64 lo = 0.0, hi = 1.0, beta = 0.0;
    real64 bubbleResidual = 0.0;
    for( integer step = 0; step < 40; ++step )
    {
      real64 residual = 0.0, slope = 0.0;
      bool converged = false;
      for( integer it = 0; it < 16; ++it )
      {
        real64 zl = 0.0, zv = 0.0;
        Model::computeMixtureCoefficients( n, x.toSliceConst(), stack );
        Model::computeCompressibilityFactor( n, x.toSliceConst(), stack, zl, nullptr, CubicEOSRoot::MINIMUM );
        Model::computeLogFugacityCoefficients( n, x.toSliceConst(), stack, zl, nullptr, phiL, nullptr );
        Model::computeMixtureCoefficients( n, y.toSliceConst(), stack );
        Model::computeCompressibilityFactor( n, y.toSliceConst(), stack, zv, nullptr, CubicEOSRoot::MAXIMUM );
        if( !( zv - zl > LvArray::math::sqrt( eps ) ) )
        {
          return DiluteOutcome::Unresolved;
        }
        Model::computeLogFugacityCoefficients( n, y.toSliceConst(), stack, zv, nullptr, phiV, nullptr );

        real64 sumX = 0.0, sumY = 0.0, change = 0.0;
        residual = slope = 0.0;
        for( integer i = 0; i < n; ++i )
        {
          real64 const q = phiL[i] - phiV[i];
          if( feed[i] > 0.0 )
          {
            change = LvArray::math::max( change, LvArray::math::abs( q - logK[i] ) );
          }
          logK[i] = q;
          real64 const k = LvArray::math::exp( q );
          real64 const delta = ::expm1( q );
          real64 const denom = (1.0 - beta) + beta*k;
          x[i] = feed[i] / denom;
          y[i] = k * x[i];
          sumX += x[i];
          sumY += y[i];
          residual += x[i] * delta;
          slope -= x[i] * delta * (delta / denom);
        }
        if( !(sumX > 0.0 && sumY > 0.0) )
        {
          return DiluteOutcome::Unresolved;
        }
        for( integer i = 0; i < n; ++i )
        {
          x[i] /= sumX;
          y[i] /= sumY;
        }
        // A new beta changes both compositions before its fugacities can be tested.
        if( it > 0 && change < 64.0 * eps )
        {
          converged = true;
          break;
        }
      }
      if( !converged )
      {
        return DiluteOutcome::Unresolved;
      }
      if( step == 0 )
      {
        bubbleResidual = residual;
        if( residual <= 8.0*eps )
        {
          for( integer i = 0; i < n; ++i )
          {
            incipient[i] = y[i];
          }
          if( !nearBoundaryTrialOnly )
          {
            return DiluteOutcome::Liquid;
          }
        }
        beta = 1.0;
        continue;
      }
      if( step == 1 && nearBoundaryTrialOnly )
      {
        // Measure distance to the nearest endpoint in units of the local RR change
        // between dew and bubble. Only repair a missing trial within one such interval.
        real64 const span = bubbleResidual - residual;
        if( bubbleResidual <= 0.0 )
        {
          return -bubbleResidual <= span ? DiluteOutcome::Liquid : DiluteOutcome::Unresolved;
        }
        if( !(0.0 <= residual && residual <= span) )
        {
          return DiluteOutcome::Unresolved;
        }
      }
      if( step == 1 && residual >= -8.0*eps )
      {
        for( integer i = 0; i < n; ++i )
        {
          incipient[i] = x[i];
        }
        return DiluteOutcome::Vapour;
      }
      if( step > 1 && (LvArray::math::abs( residual ) <= 2.0*eps ||
                       (hi - lo < 1.0e-12 && LvArray::math::abs( residual ) <= 32.0*eps)) )
      {
        vapourFraction = beta;
        for( integer i = 0; i < n; ++i )
        {
          kValues[i] = LvArray::math::exp( logK[i] );
          liquid[i] = x[i];
          vapour[i] = y[i];
        }
        return DiluteOutcome::Split;
      }
      if( residual > 0.0 )
      {
        lo = beta;
      }
      else
      {
        hi = beta;
      }
      // The fixed-K slope accelerates the scalar solve within the sign bracket.
      real64 const newton = slope < 0.0 ? beta - residual/slope : beta;
      beta = (lo < newton && newton < hi) ? newton : 0.5*(lo + hi);
    }
    return DiluteOutcome::Unresolved;
  }

  /**
   * @brief Continue a distinct incipient phase through zero phase amount.
   * @details For a converged stability search in the boundary band, or a failed unstable flash,
   * solve fugacity equality and Rachford-Rice simultaneously in log K
   * (incipient/parent) and signed incipient amount. The normalized phase compositions remain
   * positive on either side. A negative amount continues the homogeneous parent.
   */
  template< integer USD1, integer USD2, integer USD3 >
  GEOS_HOST_DEVICE
  static bool recoverEndpoint( integer const n, real64 const pressure, real64 const temperature,
                               arraySlice1d< real64 const, USD1 > const & feed,
                               ComponentProperties::KernelWrapper const & properties, FlashData const & data,
                               arraySlice1d< real64 const > const & seed, bool const trialIsVapour, bool const requireSplit,
                               arraySlice1d< real64, USD2 > const & kValues, real64 & vapourFraction,
                               arraySlice1d< real64, USD3 > const & liquid, arraySlice1d< real64, USD3 > const & vapour )
  {
    // A zero feed component contributes neither to material balance nor to the trial phase.
    constexpr real64 maxAmount = 1.0e-3;
    stackArray2d< real64, 7 * maxNumComps > work( 7, n );
    auto const u = work[0], k = work[1], denom = work[2], x = work[3], y = work[4], phiX = work[5], phiY = work[6];
    real64 total = 0.0;
    for( integer i = 0; i < n; ++i )
    {
      if( feed[i] < 0.0 || (feed[i] > 0.0 && !(seed[i] > 0.0)) )
      {
        return false;
      }
      total += feed[i];
      u[i] = feed[i] > 0.0 ? LvArray::math::log( seed[i] ) - LvArray::math::log( feed[i] ) : 0.0;
    }
    if( !( LvArray::math::abs( total - 1.0 ) < materialBalanceTolerance ) )
    {
      return false;
    }

    stackArray2d< real64, maxNumComps * maxNumDofs > dx( n, n+2 ), dy( n, n+2 );
    stackArray2d< real64, (maxNumComps+1)*(maxNumComps+1) > jacobian( n+1, n+1 );
    stackArray2d< real64, 2*(maxNumComps+1) > rhs( n+1, 2 );
    real64 amount = 0.0;
    for( integer iter = 0; iter < 10; ++iter )
    {
      real64 sx = 0.0, sy = 0.0, rr = 0.0;
      for( integer i = 0; i < n; ++i )
      {
        k[i] = LvArray::math::exp( u[i] );
        denom[i] = 1.0 + amount * (k[i] - 1.0);
        if( !( denom[i] > 0.0 ) )
        {
          return false;
        }
        x[i] = feed[i] / denom[i];
        y[i] = k[i]*x[i];
        sx += x[i];
        sy += y[i];
        rr += x[i]*(k[i]-1.0);
      }
      real64 separation = 0.0;
      for( integer i = 0; i < n; ++i )
      {
        x[i] /= sx;
        y[i] /= sy;
        separation = LvArray::math::max( separation, LvArray::math::abs( y[i]-x[i] ) );
      }
      if( !(separation > identicalPhaseTolerance) )
      {
        return false;
      }
      FugacityCalculator::computeLogFugacityDerivatives( n, pressure, temperature, x.toSliceConst(), properties,
                                                         data.liquidEos, data, phiX, dx.toSlice() );
      FugacityCalculator::computeLogFugacityDerivatives( n, pressure, temperature, y.toSliceConst(), properties,
                                                         data.liquidEos, data, phiY, dy.toSlice() );
      real64 norm = LvArray::math::abs( rr );
      jacobian( n, n ) = 0.0;
      rhs( n, 0 ) = -rr;
      rhs( n, 1 ) = 1.0;
      for( integer i = 0; i < n; ++i )
      {
        rhs( i, 0 ) = feed[i] > 0.0 ? -(u[i] + phiY[i] - phiX[i]) : 0.0;
        rhs( i, 1 ) = 0.0;
        norm = LvArray::math::max( norm, LvArray::math::abs( rhs( i, 0 ) ) );
        if( feed[i] == 0.0 )
        {
          for( integer j = 0; j <= n; ++j )
          {
            jacobian( i, j ) = i == j ? 1.0 : 0.0;
          }
          jacobian( n, i ) = 0.0;
          continue;
        }
        real64 avgX = 0.0, avgY = 0.0;
        for( integer j = 0; j < n; ++j )
        {
          avgX += x[j]*dx( i, Deriv::dC+j );
          avgY += y[j]*dy( i, Deriv::dC+j );
        }
        jacobian( i, n ) = 0.0;
        for( integer j = 0; j < n; ++j )
        {
          real64 const a = (dx( i, Deriv::dC+j ) - avgX) / sx;
          real64 const b = (dy( i, Deriv::dC+j ) - avgY) / sy;
          real64 const w = feed[j] / (denom[j]*denom[j]);
          jacobian( i, j ) = (i == j ? 1.0 : 0.0) + w*k[j]*(amount*a + (1.0-amount)*b);
          jacobian( i, n ) += w*(k[j]-1.0)*(a-k[j]*b);
        }
        real64 const w = feed[i] / (denom[i]*denom[i]);
        jacobian( n, i ) = w*k[i];
        jacobian( n, n ) -= w*(k[i]-1.0)*(k[i]-1.0);
      }
      auto matrix = jacobian.toSlice();
      if( !denseLinearAlgebra::solveGaussianElimination( matrix, rhs.toSlice() ) )
      {
        return false;
      }
      // The second RHS gives the inverse slope of the equilibrium RR residual.
      // Require the stable (decreasing) branch and a resolved phase amount.
      real64 const correction = LvArray::math::abs( rhs( n, 0 ) );
      real64 const roundoff = 16.0 * MultiFluidConstants::epsilon * LvArray::math::abs( rhs( n, 1 ) );
      bool const atBoundary = LvArray::math::abs( amount ) + correction <= LvArray::math::min( roundoff, 1.0e-7 );
      // A cubic fugacity residual can stall just above the absolute tolerance.
      // Accept that floor only when the phase-amount correction is at roundoff.
      bool const resolved = norm < 1.0e-13 || ( norm < 1.0e-12 && correction <= MultiFluidConstants::epsilon );
      if( resolved && correction < 1.0e-7 && rhs( n, 1 ) < 0.0 &&
          ( atBoundary || LvArray::math::abs( amount ) > 2.0 * correction ) )
      {
        if( requireSplit && (atBoundary || amount <= 0.0) )
        {
          return false;
        }
        for( integer i = 0; i < n; ++i )
        {
          liquid[i] = trialIsVapour ? x[i] : y[i];
          vapour[i] = trialIsVapour ? y[i] : x[i];
          kValues[i] = trialIsVapour ? k[i] : 1.0 / k[i];
        }
        real64 const signedFraction = atBoundary ? 0.0 : amount;
        vapourFraction = trialIsVapour ? signedFraction : 1.0 - signedFraction;
        return true;
      }
      amount += rhs( n, 0 );
      if( !(LvArray::math::abs( amount ) < maxAmount) )
      {
        return false;
      }
      for( integer i = 0; i < n; ++i )
      {
        if( !( LvArray::math::abs( rhs( i, 0 ) ) < 0.1 ) )
        {
          return false;
        }
        u[i] += rhs( i, 0 );
      }
    }
    return false;
  }

  /**
   * @brief Attempt the recovery from the k-values left by successive substitution
   * @param[in] numComps number of components
   * @param[in] pressure pressure
   * @param[in] temperature temperature
   * @param[in] composition composition of the mixture
   * @param[in] componentProperties The compositional component properties
   * @param[in] flashData The parameters required for the flash (both phases use flashData.liquidEos)
   * @param[in] continuousFlashParameters List of continuous (float) parameters for flash
   * @param[in,out] kValues the k-values (vapour/liquid) on entry; replaced by those of the solution if accepted
   * @param[out] vapourPhaseMoleFraction vapour mole fraction, written only if accepted
   * @param[out] liquidComposition liquid composition, written only if accepted
   * @param[out] vapourComposition vapour composition, written only if accepted
   * @param[in] instabilityProven whether the tangent-plane test found a negative-distance witness
   * @return true if a two-phase solution was found and accepted
   */
  template< integer USD1, integer USD2 >
  GEOS_HOST_DEVICE
  static bool compute( integer const numComps,
                       real64 const pressure,
                       real64 const temperature,
                       arraySlice1d< real64 const > const & composition,
                       ComponentProperties::KernelWrapper const & componentProperties,
                       FlashData const & flashData,
                       arraySlice1d< real64 const > const & continuousFlashParameters,
                       arraySlice2d< real64, USD1 > const & kValues,
                       real64 & vapourPhaseMoleFraction,
                       arraySlice1d< real64, USD2 > const & liquidComposition,
                       arraySlice1d< real64, USD2 > const & vapourComposition,
                       bool const instabilityProven = false )
  {
    integer const numDofs = numComps + 2;
    EquationOfStateType const equationOfState = flashData.liquidEos;
    real64 const tolerance = continuousFlashParameters[FlashParameters::FLASH_TOLERANCE];
    real64 const refinedTolerance = LvArray::math::min( tolerance, 1.0e-12 );
    auto const & kVapourLiquid = kValues[0];

    stackArray2d< real64, 10*maxNumComps > work( 10, numComps );
    arraySlice1d< real64 > const feed = work[0];          // normalised feed
    arraySlice1d< real64 > const v = work[1];             // vapour mole numbers
    arraySlice1d< real64 > const x = work[2];
    arraySlice1d< real64 > const y = work[3];
    arraySlice1d< real64 > const logPhiX = work[4];
    arraySlice1d< real64 > const logPhiY = work[5];
    arraySlice1d< real64 > const gradient = work[6];
    arraySlice1d< real64 > const direction = work[7];
    arraySlice1d< real64 > const candidate = work[8];
    arraySlice1d< real64 > const scratch = work[9];
    stackArray2d< real64, maxNumComps * maxNumDofs > dLogPhiX( numComps, numDofs );
    stackArray2d< real64, maxNumComps * maxNumDofs > dLogPhiY( numComps, numDofs );
    stackArray2d< real64, 2 * maxNumComps * maxNumComps > hessian( 2 * numComps, numComps );
    stackArray1d< integer, maxNumComps > availableComponents( numComps );
    LvArray::forValuesInSlice( work.toSlice(), setZero );

    integer const numPresent = calculatePresentComponents( numComps, composition, availableComponents );
    auto const presentComponents = availableComponents.toSliceConst();
    if( numPresent < 2 )
    {
      return false;
    }
    real64 feedTotal = 0.0;
    for( integer const ic : presentComponents )
    {
      feedTotal += composition[ic];
    }
    for( integer const ic : presentComponents )
    {
      feed[ic] = composition[ic] / feedTotal;
    }

    // Starting split from the k-values: it must be strictly two-phase
    real64 const V0 = RachfordRice::solve( kVapourLiquid.toSliceConst(), feed.toSliceConst(), presentComponents );
    if( !( MultiFluidConstants::epsilon < V0 && V0 < 1.0 - MultiFluidConstants::epsilon ) )
    {
      return false;
    }
    for( integer const ic : presentComponents )
    {
      real64 const xi = feed[ic] / ( 1.0 + V0 * ( kVapourLiquid[ic] - 1.0 ) );
      v[ic] = V0 * kVapourLiquid[ic] * xi;
      if( !( 0.0 < v[ic] && v[ic] < feed[ic] ) )
      {
        return false;
      }
    }

    real64 L = 0.0, V = 0.0, G = 0.0;
    if( !evaluate( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                   feed.toSliceConst(), v.toSliceConst(), x, y, logPhiX, logPhiY, L, V, G ) )
    {
      return false;
    }

    bool converged = false;
    bool positiveSplitCurvature = false;
    real64 gradientNorm = 0.0;
    for( integer iteration = 0; iteration < maxNewtonIterations; ++iteration )
    {
      // Gradient and its norm
      FugacityCalculator::computeLogFugacityDerivatives( numComps, pressure, temperature, x.toSliceConst(), componentProperties,
                                                         equationOfState, flashData, logPhiX, dLogPhiX.toSlice() );
      FugacityCalculator::computeLogFugacityDerivatives( numComps, pressure, temperature, y.toSliceConst(), componentProperties,
                                                         equationOfState, flashData, logPhiY, dLogPhiY.toSlice() );
      gradientNorm = 0.0;
      real64 phaseDifference = 0.0;
      for( integer const ic : presentComponents )
      {
        gradient[ic] = ( LvArray::math::log( y[ic] ) + logPhiY[ic] ) - ( LvArray::math::log( x[ic] ) + logPhiX[ic] );
        gradientNorm += gradient[ic] * gradient[ic];
        phaseDifference = LvArray::math::max( phaseDifference, LvArray::math::abs( x[ic] - y[ic] ) );
      }
      gradientNorm = LvArray::math::sqrt( gradientNorm );
      converged = gradientNorm < ( phaseDifference < 0.05 ? refinedTolerance : tolerance );
      if( converged && !(instabilityProven && gradientNorm < refinedTolerance) )
      {
        break;
      }

      // Hessian on the present components (rows 0 to numPresent-1 of the workspace)
      real64 maxDiagonal = 0.0;
      for( integer i = 0; i < numPresent; ++i )
      {
        integer const ic = presentComponents[i];
        real64 sumX = 0.0, sumY = 0.0;
        for( integer const kc : presentComponents )
        {
          sumX += dLogPhiX( ic, Deriv::dC + kc ) * x[kc];
          sumY += dLogPhiY( ic, Deriv::dC + kc ) * y[kc];
        }
        for( integer j = 0; j < numPresent; ++j )
        {
          integer const jc = presentComponents[j];
          real64 const phiL = dLogPhiX( ic, Deriv::dC + jc ) - sumX;
          real64 const phiV = dLogPhiY( ic, Deriv::dC + jc ) - sumY;
          hessian( i, j ) = ( -1.0 + V * phiL + L * phiV ) / ( L * V );
        }
        hessian( i, i ) += feed[ic] / ( x[ic] * y[ic] * L * V );
      }
      for( integer i = 0; i < numPresent; ++i )
      {
        for( integer j = 0; j < i; ++j )
        {
          real64 const average = 0.5 * ( hessian( i, j ) + hessian( j, i ) );
          hessian( i, j ) = average;
          hessian( j, i ) = average;
        }
        maxDiagonal = LvArray::math::max( maxDiagonal, LvArray::math::abs( hessian( i, i ) ) );
      }

      // Direction ( H + shift I ) d = -g, descent required
      for( integer i = 0; i < numPresent; ++i )
      {
        scratch[i] = gradient[presentComponents[i]];
      }
      if( converged )
      {
        positiveSplitCurvature = choleskySolve( numPresent, numComps, 0.0, hessian.toSlice(), scratch.toSliceConst(), direction );
        break;
      }
      bool haveDirection = false;
      real64 shift = 0.0;
      for( integer shiftCount = 0; shiftCount < maxNumShifts && !haveDirection; ++shiftCount )
      {
        if( choleskySolve( numPresent, numComps, shift, hessian.toSlice(), scratch.toSliceConst(), direction ) )
        {
          real64 slope = 0.0;
          for( integer i = 0; i < numPresent; ++i )
          {
            slope += scratch[i] * direction[i];
          }
          haveDirection = slope < 0.0;
        }
        if( !haveDirection )
        {
          shift = LvArray::math::max( 10.0 * shift, 1.0e-6 * LvArray::math::max( 1.0, maxDiagonal ) );
        }
      }
      if( !haveDirection )
      {
        return false;
      }

      // Step limited to 0 < v_i < z_i, then halved until the Gibbs energy decreases
      real64 step = 1.0;
      for( integer i = 0; i < numPresent; ++i )
      {
        integer const ic = presentComponents[i];
        if( direction[i] < 0.0 )
        {
          step = LvArray::math::min( step, -boundFraction * v[ic] / direction[i] );
        }
        else if( direction[i] > 0.0 )
        {
          step = LvArray::math::min( step, boundFraction * ( feed[ic] - v[ic] ) / direction[i] );
        }
      }
      bool accepted = false;
      for( integer cut = 0; cut < maxNumStepCuts && !accepted; ++cut )
      {
        for( integer i = 0; i < numPresent; ++i )
        {
          integer const ic = presentComponents[i];
          candidate[ic] = v[ic] + step * direction[i];
        }
        real64 Lc = 0.0, Vc = 0.0, Gc = 0.0;
        if( evaluate( numComps, pressure, temperature, componentProperties, equationOfState, flashData, presentComponents,
                      feed.toSliceConst(), candidate.toSliceConst(), x, y, logPhiX, logPhiY, Lc, Vc, Gc )
            && Gc <= G + 1.0e-14 * LvArray::math::abs( G ) )
        {
          for( integer const ic : presentComponents )
          {
            v[ic] = candidate[ic];
          }
          L = Lc; V = Vc; G = Gc;
          accepted = true;
        }
        step *= 0.5;
      }
      if( !accepted )
      {
        return false;
      }
      // evaluate() left x and y at the accepted point
      phaseDifference = 0.0;
      for( integer const ic : presentComponents )
      {
        phaseDifference = LvArray::math::max( phaseDifference, LvArray::math::abs( x[ic] - y[ic] ) );
      }
      if( phaseDifference < identicalPhaseTolerance )
      {
        return false;
      }
    }
    if( !converged )
    {
      return false;
    }

    // Acceptance checks on the converged split. Each is enforced during the iteration or holds by construction; they
    // are repeated here so that every accepted result satisfies all of them:
    //  1. physical phase fractions and finite, positive compositions;
    //  2. component material balance z_i = L x_i + V y_i;
    //  3. fugacity equality: the convergence test above, || ln f( y ) - ln f( x ) ||_2 < flash tolerance;
    //  4. distinct phases;
    //  5. a Gibbs energy below that of the single phase by more than the numerical uncertainty (below).
    // A lower Gibbs energy than the single phase shows an improvement over it, not that the split is the global
    // minimum of the Gibbs energy.
    if( !( MultiFluidConstants::epsilon < V && V < 1.0 - MultiFluidConstants::epsilon && 0.0 < L ) )
    {
      return false;
    }
    real64 balanceResidual = 0.0;
    real64 phaseDifference = 0.0;
    for( integer const ic : presentComponents )
    {
      if( !( 0.0 < x[ic] && x[ic] <= 1.0 && 0.0 < y[ic] && y[ic] <= 1.0 ) )
      {
        return false;
      }
      balanceResidual = LvArray::math::max( balanceResidual, LvArray::math::abs( feed[ic] - ( L * x[ic] + V * y[ic] ) ) );
      phaseDifference = LvArray::math::max( phaseDifference, LvArray::math::abs( x[ic] - y[ic] ) );
    }
    if( !( balanceResidual < materialBalanceTolerance ) || phaseDifference < identicalPhaseTolerance )
    {
      return false;
    }

    // Gibbs energy of the split against the single phase
    FugacityCalculator::computeLogFugacity( numComps, pressure, temperature, feed.toSliceConst(), componentProperties,
                                            equationOfState, flashData, scratch );
    real64 singlePhaseGibbs = 0.0;
    for( integer const ic : presentComponents )
    {
      singlePhaseGibbs += feed[ic] * ( LvArray::math::log( feed[ic] ) + scratch[ic] );
    }
    real64 const gibbsScale = LvArray::math::max( 1.0, LvArray::math::abs( singlePhaseGibbs ) );
    if( !( G < singlePhaseGibbs - gibbsMargin * gibbsScale ) )
    {
      // Close to phase appearance, subtracting the total Gibbs energies can lose
      // the second-order improvement. Only attempt the tangent calculation after
      // an independent instability witness and an unshifted curvature check.
      bool const liquidIsMajority = V < L;
      real64 const residualBound = (liquidIsMajority ? V : L) * gradientNorm;
      if( !positiveSplitCurvature || !lowersGibbsAtAppearance( numComps, pressure, temperature, componentProperties,
                                                               equationOfState, flashData, presentComponents,
                                                               feed.toSliceConst(), scratch.toSliceConst(),
                                                               (liquidIsMajority ? x : y).toSliceConst(),
                                                               (liquidIsMajority ? logPhiX : logPhiY).toSliceConst(),
                                                               residualBound, candidate, direction ) )
      {
        return false;
      }
    }

    // Accepted: outputs and k-values of the solution
    vapourPhaseMoleFraction = V;
    for( integer ic = 0; ic < numComps; ++ic )
    {
      liquidComposition[ic] = composition[ic];
      vapourComposition[ic] = composition[ic];
    }
    for( integer const ic : presentComponents )
    {
      liquidComposition[ic] = x[ic];
      vapourComposition[ic] = y[ic];
      kVapourLiquid[ic] = y[ic] / x[ic];
    }
    return true;
  }

private:
  using Deriv = constitutive::multifluid::DerivativeOffset;

  /**
   * @brief Compare the split and feed using the tangent plane of the majority phase.
   * @details With majority composition m, the reduction is the distance of the feed
   *          from that tangent plane minus the minority phase's fugacity residual.
   *          Compute the distance by integrating the chemical-potential change in the
   *          direction from m to the feed. Multiplying each change by the composition
   *          displacement makes the round-off scale with the phase that is appearing.
   */
  GEOS_HOST_DEVICE
  static bool lowersGibbsAtAppearance( integer const numComps,
                                       real64 const pressure,
                                       real64 const temperature,
                                       ComponentProperties::KernelWrapper const & componentProperties,
                                       EquationOfStateType const equationOfState,
                                       FlashData const & flashData,
                                       arraySlice1d< integer const > const & presentComponents,
                                       arraySlice1d< real64 const > const & feed,
                                       arraySlice1d< real64 const > const & logPhiFeed,
                                       arraySlice1d< real64 const > const & majority,
                                       arraySlice1d< real64 const > const & logPhiMajority,
                                       real64 const residualBound,
                                       arraySlice1d< real64 > const & midpoint,
                                       arraySlice1d< real64 > const & logPhiMidpoint )
  {
    LvArray::forValuesInSlice( midpoint, setZero );
    for( integer const ic : presentComponents )
    {
      midpoint[ic] = 0.5 * (majority[ic] + feed[ic]);
    }
    FugacityCalculator::computeLogFugacity( numComps, pressure, temperature, midpoint.toSliceConst(),
                                            componentProperties, equationOfState, flashData, logPhiMidpoint );
    real64 slopeMidpoint = 0.0;
    real64 slopeFeed = 0.0;
    for( integer const ic : presentComponents )
    {
      real64 const displacement = feed[ic] - majority[ic];
      slopeMidpoint += displacement * (LvArray::math::log( midpoint[ic] / majority[ic] ) +
                                       (logPhiMidpoint[ic] - logPhiMajority[ic]));
      slopeFeed += displacement * (LvArray::math::log( feed[ic] / majority[ic] ) +
                                   (logPhiFeed[ic] - logPhiMajority[ic]));
    }
    // Require both quadrature estimates to clear the fugacity residual, and use
    // their discrepancy as a margin for variation in curvature along the segment.
    real64 const trapezoid = 0.5 * slopeFeed;
    real64 const simpson = (4.0 * slopeMidpoint + slopeFeed) / 6.0;
    return residualBound < simpson - LvArray::math::abs( simpson - trapezoid );
  }

  /**
   * @brief Phase amounts, compositions, fugacity coefficients and Gibbs energy of a split
   * @return false if a component leaves either phase or a value is not finite
   */
  GEOS_HOST_DEVICE
  static bool evaluate( integer const numComps,
                        real64 const pressure,
                        real64 const temperature,
                        ComponentProperties::KernelWrapper const & componentProperties,
                        EquationOfStateType const equationOfState,
                        FlashData const & flashData,
                        arraySlice1d< integer const > const & presentComponents,
                        arraySlice1d< real64 const > const & feed,
                        arraySlice1d< real64 const > const & v,
                        arraySlice1d< real64 > const & x,
                        arraySlice1d< real64 > const & y,
                        arraySlice1d< real64 > const & logPhiX,
                        arraySlice1d< real64 > const & logPhiY,
                        real64 & L,
                        real64 & V,
                        real64 & G )
  {
    L = 0.0; V = 0.0;
    for( integer const ic : presentComponents )
    {
      real64 const li = feed[ic] - v[ic];
      if( !( 0.0 < v[ic] && 0.0 < li ) )
      {
        return false;
      }
      L += li; V += v[ic];
    }
    for( integer const ic : presentComponents )
    {
      x[ic] = ( feed[ic] - v[ic] ) / L;
      y[ic] = v[ic] / V;
    }
    FugacityCalculator::computeLogFugacity( numComps, pressure, temperature, x.toSliceConst(), componentProperties,
                                            equationOfState, flashData, logPhiX );
    FugacityCalculator::computeLogFugacity( numComps, pressure, temperature, y.toSliceConst(), componentProperties,
                                            equationOfState, flashData, logPhiY );
    G = 0.0;
    for( integer const ic : presentComponents )
    {
      G += ( feed[ic] - v[ic] ) * ( LvArray::math::log( x[ic] ) + logPhiX[ic] ) + v[ic] * ( LvArray::math::log( y[ic] ) + logPhiY[ic] );
    }
    return LvArray::math::abs( G ) < LvArray::NumericLimits< real64 >::max;
  }

  /**
   * @brief Solve ( H + shift I ) x = -b by a Cholesky factorisation
   * @param[in] size size of the system
   * @param[in] offset row offset of the factor in the workspace (the matrix is in rows 0 to size-1)
   * @param[in] shift diagonal shift
   * @param[in,out] work workspace holding the matrix and its factor
   * @param[in] rhs the vector b
   * @param[out] solution the solution x
   * @return false if the shifted matrix is not positive definite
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
          if( !( 0.0 < sum ) )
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
    for( integer i = 0; i < size; ++i )
    {
      real64 sum = -rhs[i];
      for( integer k = 0; k < i; ++k )
      {
        sum -= work( offset + i, k ) * solution[k];
      }
      solution[i] = sum / work( offset + i, i );
    }
    for( integer i = size - 1; i >= 0; --i )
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

#endif //GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_NEGATIVETWOPHASEFLASHRECOVERY_HPP_
