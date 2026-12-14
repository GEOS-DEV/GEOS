/*
 * SPDX-License-Identifier: LGPL-2.1-only
 * See top-level LICENSE for licensing information.
 */
#ifndef GEOS_PHYSICSSOLVERS_SOLIDMECHANICS_MPMLBARNUMERICS_HPP_
#define GEOS_PHYSICSSOLVERS_SOLIDMECHANICS_MPMLBARNUMERICS_HPP_

#include <cmath>

namespace geos
{
namespace mpmLBar
{

/** Compact normalized SPH polynomial (normalization cancels in the ratio). */
inline double neighborhoodWeight( int const mode, double const distance, double const radius )
{
  if( !( radius > 0.0 ) || !( distance >= 0.0 ) || !( distance < radius ) )
  {
    return 0.0;
  }
  if( mode == 2 )
  {
    return 1.0;
  }
  double const q = distance / radius;
  return ( 1.0 - q ) * ( 1.0 - q ) * ( 1.0 + 2.0 * q );
}

inline double blendedTrace( double const original, double const averaged, double const scale )
{
  return original + scale * ( averaged - original );
}

/** Preserve the deviatoric tensor while changing tr(L) by the requested amount. */
template< typename MATRIX >
inline void replaceTrace( MATRIX && gradient,
                          int const physicalDimensions,
                          double const original,
                          double const filtered )
{
  double const isotropicCorrection = ( filtered - original ) / physicalDimensions;
  for( int i = 0; i < physicalDimensions; ++i )
  {
    gradient[i][i] += isotropicCorrection;
  }
}

} // namespace mpmLBar
} // namespace geos

#endif
