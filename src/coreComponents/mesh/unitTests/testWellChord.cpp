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
 * @file testWellChord.cpp
 * @brief Length of a well line inside one convex cell, as used by the projection well index.
 *        Each cell is built from its nodes and faces, the face centers and normals come from
 *        computationalGeometry::centroid_3DPolygon as in the face manager, and the chord comes
 *        from PerforationData::clipLineByFacePlane, the routine the well index calls.
 */

#include "mesh/PerforationData.hpp"
#include "mesh/utilities/ComputationalGeometry.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

using namespace geos;

namespace
{

constexpr real64 TOL = 1e-12;

/// A convex cell given by its nodes and, for each face, the indices of its nodes in order around the face
struct Cell
{
  stdVector< stdVector< real64 > > nodes;
  stdVector< stdVector< localIndex > > faces;
};

/// Shift every node of a cell, e.g. to field coordinates
Cell translate( Cell cell, real64 const dx, real64 const dy, real64 const dz )
{
  for( stdVector< real64 > & n : cell.nodes )
  {
    n[0] += dx;
    n[1] += dy;
    n[2] += dz;
  }
  return cell;
}

/// Reverse the node order of every face, which reverses the face normals
Cell reverseFaces( Cell cell )
{
  for( stdVector< localIndex > & f : cell.faces )
  {
    std::reverse( f.begin(), f.end() );
  }
  return cell;
}

/// Chord of the line point + t * direction through the cell, -1 if the line misses the cell or is unbounded
real64 chord( Cell const & cell, real64 const (&point)[3], real64 const (&direction)[3] )
{
  localIndex const numNodes = LvArray::integerConversion< localIndex >( cell.nodes.size() );
  array2d< real64, nodes::REFERENCE_POSITION_PERM > coords( numNodes, 3 );
  real64 elemCenter[3] = { 0, 0, 0 };
  for( localIndex i = 0; i < numNodes; ++i )
  {
    for( int d = 0; d < 3; ++d )
    {
      coords( i, d ) = cell.nodes[i][d];
      elemCenter[d] += cell.nodes[i][d] / numNodes;
    }
  }

  real64 tMin = -LvArray::NumericLimits< real64 >::max;
  real64 tMax = LvArray::NumericLimits< real64 >::max;
  for( stdVector< localIndex > const & f : cell.faces )
  {
    array1d< localIndex > indices;
    for( localIndex const i : f )
    {
      indices.emplace_back( i );
    }
    real64 faceCenter[3], faceNormal[3];
    computationalGeometry::centroid_3DPolygon( indices.toSliceConst(), coords.toViewConst(), faceCenter, faceNormal );
    PerforationData::clipLineByFacePlane( faceCenter, faceNormal, elemCenter, point, direction, tMin, tMax );
  }
  if( tMax >= LvArray::NumericLimits< real64 >::max || tMin <= -LvArray::NumericLimits< real64 >::max || tMax <= tMin )
  {
    return -1;
  }
  return tMax - tMin;
}

/// Wedge: right triangle (0,0), (4,0), (0,4) extruded from z = 0 to z = 2
Cell wedge()
{
  return { { { 0, 0, 0 }, { 4, 0, 0 }, { 0, 4, 0 }, { 0, 0, 2 }, { 4, 0, 2 }, { 0, 4, 2 } },
    { { 0, 2, 1 }, { 3, 4, 5 }, { 0, 1, 4, 3 }, { 1, 2, 5, 4 }, { 2, 0, 3, 5 } } };
}

/// Pyramid: square base [-2,2] x [-2,2] at z = 0, apex at (0,0,2), so the cell is |x| + z <= 2 and |y| + z <= 2
Cell pyramid()
{
  return { { { -2, -2, 0 }, { 2, -2, 0 }, { 2, 2, 0 }, { -2, 2, 0 }, { 0, 0, 2 } },
    { { 0, 3, 2, 1 }, { 0, 1, 4 }, { 1, 2, 4 }, { 2, 3, 4 }, { 3, 0, 4 } } };
}

/// Tetrahedron: corner of the unit cube, x + y + z <= 1
Cell tetrahedron()
{
  return { { { 0, 0, 0 }, { 1, 0, 0 }, { 0, 1, 0 }, { 0, 0, 1 } },
    { { 0, 2, 1 }, { 0, 1, 3 }, { 1, 2, 3 }, { 2, 0, 3 } } };
}

/// Hexahedron: box [0,4] x [0,4] x [0,2]
Cell hexahedron()
{
  return { { { 0, 0, 0 }, { 4, 0, 0 }, { 4, 4, 0 }, { 0, 4, 0 }, { 0, 0, 2 }, { 4, 0, 2 }, { 4, 4, 2 }, { 0, 4, 2 } },
    { { 0, 3, 2, 1 }, { 4, 5, 6, 7 }, { 0, 1, 5, 4 }, { 1, 2, 6, 5 }, { 2, 3, 7, 6 }, { 3, 0, 4, 7 } } };
}

/// Widths along x, y and z of a hexahedral cell, from its face centers as in the well index
bool widths( Cell const & cell, real64 (& d)[3] )
{
  localIndex const numNodes = LvArray::integerConversion< localIndex >( cell.nodes.size() );
  array2d< real64, nodes::REFERENCE_POSITION_PERM > coords( numNodes, 3 );
  for( localIndex i = 0; i < numNodes; ++i )
  {
    for( int j = 0; j < 3; ++j )
    {
      coords( i, j ) = cell.nodes[i][j];
    }
  }
  real64 centers[6][3];
  if( cell.faces.size() != 6 )
  {
    return false;
  }
  for( int f = 0; f < 6; ++f )
  {
    array1d< localIndex > indices;
    for( localIndex const i : cell.faces[f] )
    {
      indices.emplace_back( i );
    }
    real64 normal[3];
    computationalGeometry::centroid_3DPolygon( indices.toSliceConst(), coords.toViewConst(), centers[f], normal );
  }
  return PerforationData::hexahedronWidths( centers, d );
}

/// Rotate every node of a cell about the vertical axis through the origin
Cell rotateAboutZ( Cell cell, real64 const angle )
{
  real64 const c = std::cos( angle );
  real64 const s = std::sin( angle );
  for( stdVector< real64 > & n : cell.nodes )
  {
    real64 const x = n[0];
    real64 const y = n[1];
    n[0] = c * x - s * y;
    n[1] = s * x + c * y;
  }
  return cell;
}

/// Box cell [0,a] x [0,b] x [0,c]
Cell box( real64 const a, real64 const b, real64 const c )
{
  return { { { 0, 0, 0 }, { a, 0, 0 }, { a, b, 0 }, { 0, b, 0 }, { 0, 0, c }, { a, 0, c }, { a, b, c }, { 0, b, c } },
    { { 0, 3, 2, 1 }, { 4, 5, 6, 7 }, { 0, 1, 5, 4 }, { 1, 2, 6, 5 }, { 2, 3, 7, 6 }, { 3, 0, 4, 7 } } };
}

real64 const SIN60 = std::sqrt( 3.0 ) / 2;
real64 const COS60 = 0.5;
real64 const SQRT2 = std::sqrt( 2.0 );

}

TEST( WellChord, wedge )
{
  Cell const cell = wedge();
  real64 const p[3] = { 1, 1, 1 };

  // vertical well: the full thickness
  EXPECT_NEAR( chord( cell, p, { 0, 0, 1 } ), 2.0, TOL );

  // horizontal well along x: from the face x = 0 to the slanted face x + y = 4
  EXPECT_NEAR( chord( cell, p, { 1, 0, 0 } ), 3.0, TOL );

  // horizontal well along the diagonal: from (0,0) to (2,2)
  EXPECT_NEAR( chord( cell, p, { 1 / SQRT2, 1 / SQRT2, 0 } ), 2 * SQRT2, TOL );

  // well 60 degrees from vertical in the xz plane: enters through x = 0, leaves through the top face
  EXPECT_NEAR( chord( cell, p, { SIN60, 0, COS60 } ), 1 / SIN60 + 1 / COS60, TOL );
}

TEST( WellChord, pyramid )
{
  Cell const cell = pyramid();

  // vertical well at (0.5, 0.25): from the base up to the face x + z = 2
  EXPECT_NEAR( chord( cell, { 0.5, 0.25, 0.5 }, { 0, 0, 1 } ), 1.5, TOL );

  // horizontal well along x at mid-height: |x| <= 1
  EXPECT_NEAR( chord( cell, { 0, 0, 1 }, { 1, 0, 0 } ), 2.0, TOL );

  // well parallel to the face -x + z = 2: from (-0.5, 0, 0) on the base to (0.75, 0, 1.25) on the face x + z = 2
  EXPECT_NEAR( chord( cell, { 0, 0, 0.5 }, { 1 / SQRT2, 0, 1 / SQRT2 } ), 1.25 * SQRT2, TOL );

  // well along the diagonal of the base at z = 0.5: from (-1.5, -1.5) to (1.5, 1.5)
  EXPECT_NEAR( chord( cell, { 0, 0, 0.5 }, { 1 / SQRT2, 1 / SQRT2, 0 } ), 3 * SQRT2, TOL );
}

TEST( WellChord, tetrahedron )
{
  Cell const cell = tetrahedron();

  // vertical well at (0.2, 0.3): from z = 0 to x + y + z = 1
  EXPECT_NEAR( chord( cell, { 0.2, 0.3, 0.1 }, { 0, 0, 1 } ), 0.5, TOL );

  // well normal to the slanted face, through the origin corner: the cell height along (1,1,1)
  real64 const s = 1 / std::sqrt( 3.0 );
  EXPECT_NEAR( chord( cell, { 0.1, 0.1, 0.1 }, { s, s, s } ), s, TOL );
}

TEST( WellChord, hexahedron )
{
  Cell const cell = hexahedron();
  real64 const p[3] = { 2, 2, 1 };

  // well 60 degrees from vertical through the center: 2 m / cos 60 = 4 m, as in the integrated test
  EXPECT_NEAR( chord( cell, p, { SIN60, 0, COS60 } ), 4.0, TOL );

  // well in the yz plane at 75 degrees: now limited by the faces y = 0 and y = 4
  real64 const a = 75 * M_PI / 180;
  EXPECT_NEAR( chord( cell, p, { 0, std::sin( a ), std::cos( a ) } ), 4.0 / std::sin( a ), TOL );
}

TEST( WellChord, faceOrientationDoesNotMatter )
{
  // inward normals are flipped by the routine, so reversing every face gives the same chord
  real64 const d[3] = { SIN60, 0, COS60 };
  EXPECT_NEAR( chord( reverseFaces( wedge() ), { 1, 1, 1 }, d ), chord( wedge(), { 1, 1, 1 }, d ), TOL );
  EXPECT_NEAR( chord( reverseFaces( pyramid() ), { 0.5, 0.25, 0.5 }, d ), chord( pyramid(), { 0.5, 0.25, 0.5 }, d ), TOL );
}

TEST( WellChord, fieldCoordinates )
{
  // cells far from the origin, as in field UTM coordinates: the chord keeps about 1e-9 relative accuracy
  real64 const X = 5.0e5, Y = 4.2e6, Z = -2.5e3;
  real64 const d[3] = { SIN60, 0, COS60 };
  EXPECT_NEAR( chord( translate( wedge(), X, Y, Z ), { X + 1, Y + 1, Z + 1 }, d ), 1 / SIN60 + 1 / COS60, 1e-8 );
  EXPECT_NEAR( chord( translate( pyramid(), X, Y, Z ), { X + 0.5, Y + 0.25, Z + 0.5 }, { 0, 0, 1 } ), 1.5, 1e-8 );
}

TEST( WellChord, perforationOnAFace )
{
  // the perforation sits on the top face of the wedge: the chord is unchanged
  EXPECT_NEAR( chord( wedge(), { 1, 1, 2 }, { 0, 0, 1 } ), 2.0, TOL );
}

TEST( HexahedronWidths, boxCell )
{
  // a box keeps its edge lengths, as with the bounding box
  real64 d[3];
  ASSERT_TRUE( widths( box( 20, 10, 2 ), d ) );
  EXPECT_NEAR( d[0], 20.0, TOL );
  EXPECT_NEAR( d[1], 10.0, TOL );
  EXPECT_NEAR( d[2], 2.0, TOL );

  // the order of the faces does not matter
  Cell shuffled = box( 20, 10, 2 );
  std::reverse( shuffled.faces.begin(), shuffled.faces.end() );
  ASSERT_TRUE( widths( shuffled, d ) );
  EXPECT_NEAR( d[0], 20.0, TOL );
  EXPECT_NEAR( d[1], 10.0, TOL );
  EXPECT_NEAR( d[2], 2.0, TOL );
}

TEST( HexahedronWidths, rotatedCell )
{
  // a 20 x 20 x 2 m cell turned 45 degrees: the bounding box would give 28.3 x 28.3 x 1 m with dz = volume / ( dx dy )
  real64 d[3];
  ASSERT_TRUE( widths( rotateAboutZ( box( 20, 20, 2 ), M_PI / 4 ), d ) );
  EXPECT_NEAR( d[0], 20.0, 1e-10 );
  EXPECT_NEAR( d[1], 20.0, 1e-10 );
  EXPECT_NEAR( d[2], 2.0, 1e-10 );

  // a 40 x 10 x 2 m cell turned 30 degrees: its long side stays on x
  ASSERT_TRUE( widths( rotateAboutZ( box( 40, 10, 2 ), M_PI / 6 ), d ) );
  EXPECT_NEAR( d[0], 40.0, 1e-10 );
  EXPECT_NEAR( d[1], 10.0, 1e-10 );
  EXPECT_NEAR( d[2], 2.0, 1e-10 );
}

TEST( HexahedronWidths, dippingCell )
{
  // a 20 x 20 x 2 m cell in a layer dipping with slope 0.2 along x: the bounding box is 20 x 20 x 6 m, the widths are
  // the length along the layer sqrt( 20^2 + 4^2 ), the width across it 20 m and the vertical thickness 2 m
  Cell cell = box( 20, 20, 2 );
  for( stdVector< real64 > & n : cell.nodes )
  {
    n[2] += 0.2 * n[0];
  }
  real64 d[3];
  ASSERT_TRUE( widths( cell, d ) );
  EXPECT_NEAR( d[0], std::sqrt( 416.0 ), 1e-10 );
  EXPECT_NEAR( d[1], 20.0, 1e-10 );
  EXPECT_NEAR( d[2], 2.0, 1e-10 );
}

TEST( HexahedronWidths, notAHexahedron )
{
  real64 d[3];
  EXPECT_FALSE( widths( wedge(), d ) );
}

/// Shares of a vertical chord from z = 0 to z = 2 among perforations at the given heights
array1d< real64 > sharesAlongZ( stdVector< real64 > const & heights )
{
  localIndex const n = LvArray::integerConversion< localIndex >( heights.size() );
  array2d< real64 > points( n, 3 );
  array2d< real64 > dirs( n, 3 );
  array1d< real64 > lows( n );
  array1d< real64 > highs( n );
  array1d< real64 > shares( n );
  for( localIndex k = 0; k < n; ++k )
  {
    points[k][0] = 1;
    points[k][1] = 1;
    points[k][2] = heights[k];
    dirs[k][2] = -1;   // top to bottom
    lows[k] = heights[k] - 2;
    highs[k] = heights[k];
  }
  PerforationData::chordShares( points.toViewConst(), dirs.toViewConst(), lows.toViewConst(), highs.toViewConst(), shares.toView() );
  return shares;
}

TEST( ChordShares, evenlySpaced )
{
  // two perforations at 0.5 and 1.5 m: each takes 1 m of the 2 m chord
  array1d< real64 > const s = sharesAlongZ( { 0.5, 1.5 } );
  EXPECT_NEAR( s[0], 0.5, TOL );
  EXPECT_NEAR( s[1], 0.5, TOL );
}

TEST( ChordShares, unevenlySpaced )
{
  // perforations at 0.2, 0.6 and 1.8 m: midpoints at 0.4 and 1.2 m, so 0.4, 0.8 and 0.8 m of the chord
  array1d< real64 > const s = sharesAlongZ( { 0.2, 0.6, 1.8 } );
  EXPECT_NEAR( s[0], 0.2, TOL );
  EXPECT_NEAR( s[1], 0.4, TOL );
  EXPECT_NEAR( s[2], 0.4, TOL );
  EXPECT_NEAR( s[0] + s[1] + s[2], 1.0, TOL );
}

TEST( ChordShares, samePlace )
{
  // two perforations at the same depth and one above: the pair splits the lower part
  array1d< real64 > const s = sharesAlongZ( { 0.5, 0.5, 1.5 } );
  EXPECT_NEAR( s[0], 0.25, TOL );
  EXPECT_NEAR( s[1], 0.25, TOL );
  EXPECT_NEAR( s[2], 0.5, TOL );
}

TEST( ChordShares, singlePerforation )
{
  array1d< real64 > const s = sharesAlongZ( { 0.7 } );
  EXPECT_NEAR( s[0], 1.0, TOL );
}

int main( int argc, char * * argv )
{
  ::testing::InitGoogleTest( &argc, argv );
  return RUN_ALL_TESTS();
}
