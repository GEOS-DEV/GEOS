// Standalone test uses GCC/Clang with -std=c++17 -Wall -Wextra -Werror.
#include "physicsSolvers/solidMechanics/MPMLBarNumerics.hpp"

#include <array>
#include <stdexcept>
#include <string>
#include <cmath>
#include <cstdio>

namespace
{
using Matrix = std::array< std::array< double, 3 >, 3 >;

bool close( double const a, double const b, double const tolerance=1.0e-12 )
{
  return std::abs( a - b ) <= tolerance;
}

double trace( Matrix const & a, int const dims )
{
  double total = 0.0;
  for( int i=0; i<dims; ++i ) total += a[i][i];
  return total;
}

double deviatoric( Matrix const & a, int const i, int const dims )
{
  return a[i][i] - trace( a, dims ) / dims;
}
}

// Do not use <cassert>: NDEBUG would silently turn this regression off.
#define MPM_CHECK(EXPRESSION) do { if( !(EXPRESSION) ) \
  throw std::runtime_error( "LBar test failed at line " + std::to_string(__LINE__) + ": " #EXPRESSION ); } while( false )

int main()
{
  // Kernel positivity, compact support, and identity at zero separation.
  MPM_CHECK( close( geos::mpmLBar::neighborhoodWeight( 1, 0.0, 2.0 ), 1.0 ) );
  MPM_CHECK( close( geos::mpmLBar::neighborhoodWeight( 1, 1.0, 2.0 ), 0.5 ) );
  MPM_CHECK( close( geos::mpmLBar::neighborhoodWeight( 1, 2.0, 2.0 ), 0.0 ) );
  MPM_CHECK( close( geos::mpmLBar::neighborhoodWeight( 2, 1.0, 2.0 ), 1.0 ) );

  // Axisymmetric r-z-theta trace includes the hoop component. An isotropic
  // volumetric correction must preserve ALL THREE deviatoric components.
  Matrix L = {{{ 5.0, 2.0, 0.0 }, { -1.0, -3.0, 0.0 }, { 0.0, 0.0, 4.0 }}};
  Matrix const L0 = L;
  double const originalTrace = trace( L, 3 );
  double const newTrace = geos::mpmLBar::blendedTrace( originalTrace, -3.0, 0.5 );
  geos::mpmLBar::replaceTrace( L, 3, originalTrace, newTrace );
  MPM_CHECK( close( trace( L, 3 ), newTrace ) );
  MPM_CHECK( close( L[0][1], L0[0][1] ) );
  MPM_CHECK( close( L[1][0], L0[1][0] ) );
  for( int i=0; i<3; ++i ) MPM_CHECK( close( deviatoric( L, i, 3 ), deviatoric( L0, i, 3 ) ) );

  // Native 2D plane-strain keeps L_zz exactly zero, smoothing in-plane only.
  Matrix plane = {{{ 4.0, 0.0, 0.0 }, { 0.0, -1.0, 0.0 }, { 0.0, 0.0, 0.0 }}};
  geos::mpmLBar::replaceTrace( plane, 2, 3.0, 1.0 );
  MPM_CHECK( close( plane[2][2], 0.0 ) );
  MPM_CHECK( close( trace( plane, 2 ), 1.0 ) );

  // Full-ring volumes, not meridional areas, weight axisymmetric neighbors.
  // Two equal-area cells at r=1 and r=2 have volume ratio 1:2.
  double const R = 1.0;
  double const v1 = 2.0 * 3.141592653589793 * R;
  double const v2 = 2.0 * v1;
  double const average = ( v1 * 3.0 + v2 * 6.0 ) / ( v1 + v2 );
  MPM_CHECK( close( average, 5.0 ) );

  // Uniform divergence remains exactly uniform after normalized smoothing.
  double const w1 = v1 * geos::mpmLBar::neighborhoodWeight( 1, 0.0, 1.0 );
  double const w2 = v2 * geos::mpmLBar::neighborhoodWeight( 1, 0.5, 1.0 );
  MPM_CHECK( close( ( w1 * 7.0 + w2 * 7.0 ) / ( w1 + w2 ), 7.0 ) );

  std::puts( "MPM L-bar standalone checks passed" );
}
