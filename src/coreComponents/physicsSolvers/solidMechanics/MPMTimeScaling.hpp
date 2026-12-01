/* SPDX-License-Identifier: LGPL-2.1-only */
#ifndef GEOS_MPM_TIME_SCALING_HPP_
#define GEOS_MPM_TIME_SCALING_HPP_

// This unit-free mapping deliberately does NOT modify geometry, mass or
// material properties. It changes the physical clock for slow processes.
namespace geos
{
namespace mpmTimeScaling
{
template< typename REAL >
constexpr REAL physicalTime( REAL const numericalTime, REAL const factor )
{ return numericalTime*factor; }

template< typename REAL >
constexpr REAL physicalStep( REAL const numericalStep, REAL const factor )
{ return numericalStep*factor; }

template< typename REAL >
constexpr REAL solverStepLimit( REAL const physicalLimit, REAL const factor )
{ return physicalLimit/factor; }

template< typename REAL >
constexpr REAL physicalRate( REAL const increment, REAL const numericalStep, REAL const factor )
{ return increment/physicalStep( numericalStep, factor ); }
}
}
#endif
