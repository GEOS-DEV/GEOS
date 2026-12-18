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
 * @file BinaryTieLineRecovery.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_BINARYTIELINERECOVERY_HPP_
#define GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_BINARYTIELINERECOVERY_HPP_

#include "FugacityCalculator.hpp"
#include "constitutive/fluid/multifluid/Layouts.hpp"

namespace geos
{

namespace constitutive
{

namespace compositional
{

/**
 * @brief Resolve a short binary coexistence tie line using the common tangent of the cubic EOS.
 *
 * At fixed pressure and temperature, the feed composition affects only the lever rule. Solving for
 * the endpoint compositions directly avoids the singular phase-amount Hessian at phase appearance.
 * The Gibbs curvature is integrated between the endpoints to enforce chemical-potential equality
 * without subtracting nearly equal chemical potentials on a short tie line.
 */
class BinaryTieLineRecovery
{
public:
  /// Maximum composition interval for which this local binary recovery is attempted.
  static constexpr real64 maxTieLineWidth = 0.05;

  GEOS_HOST_DEVICE
  BinaryTieLineRecovery( real64 const pressure,
                         real64 const temperature,
                         ComponentProperties::KernelWrapper const & componentProperties,
                         FlashData const & flashData )
    : m_pressure( pressure ),
    m_temperature( temperature ),
    m_componentProperties( componentProperties ),
    m_flashData( flashData )
  {}

  /**
   * @brief Resolve two coexistence endpoints (mole fraction of component 0), in increasing order.
   * @param[in] feed mole fraction of component 0
   * @param[in] instabilityProven whether a negative tangent-plane witness has already been found
   * @param[out] lower the lower endpoint of the tie line
   * @param[out] upper the upper endpoint of the tie line
   * @return whether the tie line and feed are consistent with a physical split or a nearby stable continuation
   */
  GEOS_HOST_DEVICE
  bool compute( real64 const feed,
                bool const instabilityProven,
                real64 & lower,
                real64 & upper ) const
  {
    if( !( minComposition < feed && feed < 1.0 - minComposition ) )
    {
      return false;
    }

    // Find a concave part of the Gibbs curve close to the feed. Both spinodals
    // must be present before trying a common tangent on the outer branches.
    real64 const feedCurvature = curvature( feed );
    real64 inside = feed;
    if( !( feedCurvature < 0.0 ) )
    {
      bool found = false;
      for( real64 step = 1.0e-6; step < 0.5 * maxTieLineWidth && !found; step *= 2.0 )
      {
        real64 const left = LvArray::math::max( minComposition, feed - step );
        real64 const right = LvArray::math::min( 1.0 - minComposition, feed + step );
        if( curvature( left ) < 0.0 )
        {
          inside = left;
          found = true;
        }
        else if( curvature( right ) < 0.0 )
        {
          inside = right;
          found = true;
        }
      }
      if( !found )
      {
        return false;
      }
    }

    real64 leftSpinodal = 0.0;
    real64 rightSpinodal = 0.0;
    if( !findSpinodal( inside, -1.0, leftSpinodal ) || !findSpinodal( inside, 1.0, rightSpinodal ) )
    {
      return false;
    }

    // For a quartic Gibbs curve, the distance from the centre to either
    // coexistence composition is sqrt(3) times the distance to the spinodal.
    real64 const centre = 0.5 * (leftSpinodal + rightSpinodal);
    real64 const radius = 0.5 * LvArray::math::sqrt( 3.0 ) * (rightSpinodal - leftSpinodal);
    lower = LvArray::math::max( minComposition, centre - radius );
    upper = LvArray::math::min( 1.0 - minComposition, centre + radius );

    for( integer iteration = 0; iteration < 12; ++iteration )
    {
      real64 const lowerCurvature = curvature( lower );
      real64 const upperCurvature = curvature( upper );
      real64 zerothMoment = 0.0;
      real64 firstMoment = 0.0;
      moments( lower, upper, zerothMoment, firstMoment );
      real64 const error = LvArray::math::max( LvArray::math::abs( zerothMoment ), LvArray::math::abs( firstMoment ) );
      if( !( 0.0 < lowerCurvature && 0.0 < upperCurvature && upper - lower < maxTieLineWidth ) )
      {
        return false;
      }
      if( error < momentTolerance )
      {
        return verify( feed, feedCurvature, lower, upper, instabilityProven );
      }

      // Integrating G'' times (upper - z) and (lower - z) gives the two
      // chemical-potential residuals projected onto the opposite endpoint.
      // These projections diagonalize the endpoint Newton equations.
      real64 const scale = 0.25 * (upper - lower);
      real64 const lowerStep = scale * (zerothMoment - firstMoment) / lowerCurvature;
      real64 const upperStep = -scale * (zerothMoment + firstMoment) / upperCurvature;
      bool accepted = false;
      for( real64 step = 1.0; 1.0 / 256.0 <= step; step *= 0.5 )
      {
        real64 const candidateLower = lower + step * lowerStep;
        real64 const candidateUpper = upper + step * upperStep;
        if( minComposition < candidateLower && candidateLower < leftSpinodal &&
            rightSpinodal < candidateUpper && candidateUpper < 1.0 - minComposition )
        {
          moments( candidateLower, candidateUpper, zerothMoment, firstMoment );
          if( LvArray::math::max( LvArray::math::abs( zerothMoment ), LvArray::math::abs( firstMoment ) ) < error )
          {
            lower = candidateLower;
            upper = candidateUpper;
            accepted = true;
            break;
          }
        }
      }
      if( !accepted )
      {
        return false;
      }
    }
    return false;
  }

  /// Differentiate the common-tangent endpoints and the binary lever rule.
  template< integer USD1, integer USD2 >
  GEOS_HOST_DEVICE
  void computeDerivatives( real64 const liquid,
                           real64 const vapour,
                           real64 const beta,
                           real64 const feed,
                           real64 const total,
                           arraySlice1d< real64, USD1 > const & betaDerivatives,
                           arraySlice2d< real64, USD2 > const & liquidDerivatives,
                           arraySlice2d< real64, USD2 > const & vapourDerivatives ) const
  {
    stackArray2d< real64, 8 > liquidLogPhi( 2, 4 ), vapourLogPhi( 2, 4 );
    real64 const liquidCurvature = curvature( liquid, liquidLogPhi.toSlice() );
    real64 const vapourCurvature = curvature( vapour, vapourLogPhi.toSlice() );
    real64 const width = vapour - liquid;
    for( integer dof = Deriv::dP; dof <= Deriv::dT; ++dof )
    {
      // Differentiate fugacity equality at fixed endpoint compositions. As
      // in the Newton solve, the opposite endpoint removes the cross term.
      real64 const difference0 = vapourLogPhi( 0, dof ) - liquidLogPhi( 0, dof );
      real64 const difference1 = vapourLogPhi( 1, dof ) - liquidLogPhi( 1, dof );
      real64 const dLiquid = (vapour * difference0 + (1.0 - vapour) * difference1) / (width * liquidCurvature);
      real64 const dVapour = (liquid * difference0 + (1.0 - liquid) * difference1) / (width * vapourCurvature);
      liquidDerivatives( 0, dof ) = dLiquid;
      liquidDerivatives( 1, dof ) = -dLiquid;
      vapourDerivatives( 0, dof ) = dVapour;
      vapourDerivatives( 1, dof ) = -dVapour;
      betaDerivatives[dof] = -((1.0 - beta) * dLiquid + beta * dVapour) / width;
    }
    // The endpoints depend only on pressure and temperature. The feed
    // derivatives act on its normalization in the lever rule.
    betaDerivatives[Deriv::dC] = (1.0 - feed) / (total * width);
    betaDerivatives[Deriv::dC + 1] = -feed / (total * width);
    for( integer ic = 0; ic < 2; ++ic )
    {
      for( integer jc = 0; jc < 2; ++jc )
      {
        liquidDerivatives( ic, Deriv::dC + jc ) = 0.0;
        vapourDerivatives( ic, Deriv::dC + jc ) = 0.0;
      }
    }
  }

private:
  using Deriv = constitutive::multifluid::DerivativeOffset;
  static constexpr real64 minComposition = MultiFluidConstants::minForSpeciesPresence;
  static constexpr real64 momentTolerance = 1.0e-12;

  GEOS_HOST_DEVICE
  real64 curvature( real64 const z ) const
  {
    stackArray2d< real64, 8 > dLogPhi( 2, 4 );
    return curvature( z, dLogPhi.toSlice() );
  }

  GEOS_HOST_DEVICE
  real64 curvature( real64 const z, arraySlice2d< real64 > const & dLogPhi ) const
  {
    stackArray1d< real64, 2 > composition( 2 );
    stackArray1d< real64, 2 > logPhi( 2 );
    composition[0] = z;
    composition[1] = 1.0 - z;
    FugacityCalculator::computeLogFugacityDerivatives( 2, m_pressure, m_temperature, composition.toSliceConst(),
                                                       m_componentProperties, m_flashData.liquidEos, m_flashData,
                                                       logPhi.toSlice(), dLogPhi );
    // G'' = d(ln f_0 - ln f_1) / dz with component 1 following 1 - z.
    return 1.0 / composition[0] + 1.0 / composition[1] +
           (dLogPhi( 0, Deriv::dC ) - dLogPhi( 0, Deriv::dC + 1 )) -
           (dLogPhi( 1, Deriv::dC ) - dLogPhi( 1, Deriv::dC + 1 ));
  }

  GEOS_HOST_DEVICE
  bool findSpinodal( real64 inside, real64 const side, real64 & spinodal ) const
  {
    for( real64 step = 1.0e-6; step < maxTieLineWidth; step *= 2.0 )
    {
      real64 outside = LvArray::math::min( 1.0 - minComposition, LvArray::math::max( minComposition, inside + side * step ) );
      if( 0.0 < curvature( outside ) )
      {
        while( 1.0e-9 < LvArray::math::abs( outside - inside ) )
        {
          real64 const midpoint = 0.5 * (inside + outside);
          if( curvature( midpoint ) < 0.0 )
          {
            inside = midpoint;
          }
          else
          {
            outside = midpoint;
          }
        }
        spinodal = outside;
        return true;
      }
    }
    return false;
  }

  // Eight-point Gauss-Legendre moments of G'' on the interval mapped to [-1, 1].
  GEOS_HOST_DEVICE
  void moments( real64 const from,
                real64 const to,
                real64 & zeroth,
                real64 & first ) const
  {
    constexpr real64 nodes[] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
    constexpr real64 weights[] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };
    real64 const centre = 0.5 * (to + from);
    real64 const radius = 0.5 * (to - from);
    zeroth = 0.0;
    first = 0.0;
    for( integer i = 0; i < 4; ++i )
    {
      real64 const left = curvature( centre - radius * nodes[i] );
      real64 const right = curvature( centre + radius * nodes[i] );
      zeroth += weights[i] * (right + left);
      first += weights[i] * nodes[i] * (right - left);
    }
  }

  GEOS_HOST_DEVICE
  bool verify( real64 const feed,
               real64 const feedCurvature,
               real64 const lower,
               real64 const upper,
               bool const instabilityProven ) const
  {
    bool const outside = feed < lower || upper < feed;
    real64 const nearest = (feed - lower < upper - feed) ? lower : upper;
    if( outside && (instabilityProven || !( 0.0 < feedCurvature ) ||
                    upper - lower < LvArray::math::abs( nearest - feed )) )
    {
      return false;
    }

    // G(feed) minus its value on the common tangent. The distance squared
    // factors out of the integral, so its sign can be tested near either end.
    real64 zeroth = 0.0;
    real64 first = 0.0;
    moments( nearest, feed, zeroth, first );
    if( !( momentTolerance < zeroth - first ) )
    {
      return false;
    }

    // Confirm fugacity equality on the selected EOS roots. The moment iteration
    // assumes a continuous Gibbs curve between the bracketed spinodals.
    stackArray1d< real64, 2 > x( 2 ), y( 2 ), logPhiX( 2 ), logPhiY( 2 );
    x[0] = lower;
    x[1] = 1.0 - lower;
    y[0] = upper;
    y[1] = 1.0 - upper;
    FugacityCalculator::computeLogFugacity( 2, m_pressure, m_temperature, x.toSliceConst(),
                                            m_componentProperties, m_flashData.liquidEos, m_flashData, logPhiX.toSlice() );
    FugacityCalculator::computeLogFugacity( 2, m_pressure, m_temperature, y.toSliceConst(),
                                            m_componentProperties, m_flashData.liquidEos, m_flashData, logPhiY.toSlice() );
    for( integer ic = 0; ic < 2; ++ic )
    {
      real64 const difference = LvArray::math::log( y[ic] / x[ic] ) + (logPhiY[ic] - logPhiX[ic]);
      if( !( LvArray::math::abs( difference ) < 1.0e-12 ) )
      {
        return false;
      }
    }
    return true;
  }

  real64 const m_pressure;
  real64 const m_temperature;
  ComponentProperties::KernelWrapper const & m_componentProperties;
  FlashData const & m_flashData;
};

}
}
}

#endif // GEOS_CONSTITUTIVE_FLUID_MULTIFLUID_COMPOSITIONAL_FUNCTIONS_BINARYTIELINERECOVERY_HPP_
