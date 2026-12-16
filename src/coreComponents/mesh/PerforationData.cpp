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

/*
 * @file PerforationData.cpp
 */

#include "PerforationData.hpp"

#include <algorithm>
#include <tuple>

#include "common/MpiWrapper.hpp"
#include "mesh/DomainPartition.hpp"
#include "mesh/PerforationFields.hpp"
#include "utilities/ComputationalGeometry.hpp"

namespace geos
{

using namespace dataRepository;

PerforationData::PerforationData( string const & name, Group * const parent )
  : ObjectManagerBase( name, parent ),
  m_numPerforationsGlobal( 0 ),
  m_location( 0, 3 )
{
  registerWrapper( viewKeyStruct::numPerforationsGlobalString(), &m_numPerforationsGlobal );

  registerField< fields::perforation::reservoirElementRegion >( &m_toMeshElements.m_toElementRegion );
  registerField< fields::perforation::reservoirElementSubRegion >( &m_toMeshElements.m_toElementSubRegion );
  registerField< fields::perforation::reservoirElementIndex >( &m_toMeshElements.m_toElementIndex );
  registerField< fields::perforation::reservoirElementGlobalIndex >( &m_reservoirElementGlobalIndex );

  registerField< fields::perforation::wellElementIndex >( &m_wellElementIndex );
  registerField< fields::perforation::location >( &m_location );
  registerField< fields::perforation::wellTransmissibility >( &m_wellTransmissibility );
  registerField< fields::perforation::wellSkinFactor >( &m_wellSkinFactor );
  registerField< fields::perforation::perforationStatus >( &m_localPerfStatus );

  registerWrapper( viewKeyStruct::perforationStatusTableName(), &m_perfStatusTableName ).
    setInputFlag( InputFlags::INVALID ).
    setRestartFlags( RestartFlags::NO_WRITE ).
    setDescription( "Perforation status table name" );

  registerWrapper( viewKeyStruct::perforationName(), &m_perfName ).
    setInputFlag( InputFlags::INVALID ).
    setRestartFlags( RestartFlags::NO_WRITE ).
    setDescription( "Perforation name" );
}

PerforationData::~PerforationData()
{}

namespace
{

/**
 * @brief Check if the well is along the x-, y-, or z- directions.
 * @tparam VEC_TYPE type of @p topToBottomVec
 * @tparam PERM_TYPE type of @p perm
 * @param[in] topToBottomVec vector connecting the well element center to the perforation
 * @param[in] dx dimension of the element in the x-direction
 * @param[in] dy dimension of the element in the y-direction
 * @param[in] dz dimension of the element in the z-direction
 * @param[in] perm absolute permeability in the reservoir element
 * @param[out] d1 dimension of the element in the first direction
 * @param[out] d2 dimension of the element in the second direction
 * @param[out] h dimension of the element in the third direction
 * @param[out] k1 absolute permeability in the reservoir element (first direction)
 * @param[out] k2 absolute permeability in the reservoir element (second direction)
 */
template< typename VEC_TYPE, typename PERM_TYPE >
void decideWellDirection( VEC_TYPE const & topToBottomVec,
                          real64 const & dx,
                          real64 const & dy,
                          real64 const & dz,
                          PERM_TYPE const & perm,
                          real64 & d1,
                          real64 & d2,
                          real64 & h,
                          real64 & k1,
                          real64 & k2 )
{
  // vertical well (approximately along the z-direction)
  if( fabs( topToBottomVec[2] ) > fabs( topToBottomVec[0] )
      && fabs( topToBottomVec[2] ) > fabs( topToBottomVec[1] ) )
  {
    d1 = dx;
    d2 = dy;
    h  = dz;
    k1 = perm[0];
    k2 = perm[1];
  }
  // well approximately along the y-direction
  else if( fabs( topToBottomVec[1] ) > fabs( topToBottomVec[0] )
           && fabs( topToBottomVec[1] ) > fabs( topToBottomVec[2] ) )
  {
    d1 = dx;
    d2 = dz;
    h  = dy;
    k1 = perm[0];
    k2 = perm[2];
  }
  // well approximately along the x-direction
  else
  {
    d1 = dy;
    d2 = dz;
    h  = dx;
    k1 = perm[1];
    k2 = perm[2];
  }
}

}

void PerforationData::computeWellTransmissibility( MeshLevel const & mesh,
                                                   WellElementSubRegion const & wellElemSubRegion,
                                                   array1d< array1d< arrayView3d< real64 const > > > const & perm )
{
  NodeManager const & nodeManager = mesh.getNodeManager();
  arrayView2d< real64 const, nodes::REFERENCE_POSITION_USD > const & X = nodeManager.referencePosition();
  WellElementSubRegion::NodeMapType const & elemToNodeMap = wellElemSubRegion.nodeList();

  // what the second pass needs to share the chord among the perforations of one element
  array1d< integer > isComputed( size() );
  array1d< integer > hasChord( size() );
  array1d< real64 > tLow( size() );
  array1d< real64 > tHigh( size() );
  array2d< real64 > direction( size(), 3 );

  // for all the local perforations on this well
  for( localIndex iperf = 0; iperf < size(); ++iperf )
  {
    // if the well transmissibility has been read from the XML
    // then skip the computation of the well transmissibility carried out below
    if( m_wellTransmissibility[iperf] >= 0 )
    {
      bool const close_perf = isZero( m_wellTransmissibility[iperf] );
      if( close_perf )
      {
        m_localPerfStatus[iperf] = PerforationStatus::CLOSED;
        GEOS_MAYBE_UNUSED WellElementRegion const & wellRegion = dynamicCast< WellElementRegion const & >( wellElemSubRegion.getParent().getParent() );
        GEOS_LOG_RANK( "\n \nWarning! Perforation " << wellRegion.getWellGeneratorName() <<
                       " is defined with a zero transmissibility.\n" <<
                       "The simulation is going to proceed with this zero transmissibility,\n" <<
                       "but a better strategy to shut down a perforation is to remove the " <<
                       "<Perforation> block from the XML\n \n" );
      }
      continue;
    }

    isComputed[iperf] = 1;

    // get the indices of the reservoir element
    localIndex const er  = m_toMeshElements.m_toElementRegion   [iperf];
    localIndex const esr = m_toMeshElements.m_toElementSubRegion[iperf];
    localIndex const ei  = m_toMeshElements.m_toElementIndex    [iperf];

    real64 dx = 0;
    real64 dy = 0;
    real64 dz = 0;

    // get an approximate dx, dy, dz for the reservoir element
    // this is done by computing a bounding box
    getReservoirElementDimensions( mesh, er, esr, ei, dx, dy, dz );

    // for a hexahedron, use the distances between opposite faces instead, right for rotated and dipping cells
    getHexahedronWidths( mesh, er, esr, ei, dx, dy, dz );

    if( dx <= 0 || dy <= 0 || dz <= 0 )
    {
      WellElementRegion const & wellRegion = dynamicCast< WellElementRegion const & >( wellElemSubRegion.getParent().getParent() );
      GEOS_THROW( GEOS_FMT( "The reservoir element dimensions (dx, dy, and dz) should be positive in {}",
                            wellRegion.getWellGeneratorName() ),
                  InputError, getDataContext() );
    }

    // get the index of the well element, and of the neighboring well nodes
    localIndex const wellElemIndex = m_wellElementIndex[iperf];
    localIndex const topNode = elemToNodeMap[wellElemIndex][LineBlockABC::NodeLocation::TOP];
    localIndex const bottomNode = elemToNodeMap[wellElemIndex][LineBlockABC::NodeLocation::BOTTOM];
    // using the direction of the segment, compute the perforation "direction"
    // that will be used to construct the Peaceman index
    real64 topToBottomVec[3] = { X[bottomNode][0],
                                 X[bottomNode][1],
                                 X[bottomNode][2] };
    LvArray::tensorOps::subtract< 3 >( topToBottomVec, X[topNode] );
    LvArray::tensorOps::normalize< 3 >( topToBottomVec );
    for( int i = 0; i < 3; ++i )
    {
      direction[iperf][i] = topToBottomVec[i];
    }

    arrayView1d< real64 const > const wellElemRadius =
      wellElemSubRegion.getReference< array1d< real64 > >( WellElementSubRegion::viewKeyStruct::radiusString() );
    real64 const rw = wellElemRadius[wellElemIndex];

    // Peaceman index of the well along one direction, for a well length h in the element
    auto const peacemanIndex = [&]( real64 const d1, real64 const d2, real64 const h, real64 const k1, real64 const k2 )
    {
      real64 const k21 = k1 > 0
                       ? k2 / k1
                       : 0;
      real64 const k12 = k2 > 0
                       ? k1 / k2
                       : 0;

      // compute the equivalent radius
      real64 const num = 0.28 * sqrt( d1*d1 * sqrt( k21 ) + d2*d2 * sqrt( k12 ) );
      real64 const den = std::pow( k12, 0.25 ) + std::pow( k21, 0.25 );
      real64 const rEq = (den > 0)
                       ? num / den
                       : 0.0;

      real64 const kh = h * sqrt( k1 * k2 );

      if( rEq < rw )
      {
        WellElementRegion const & wellRegion = dynamicCast< WellElementRegion const & >( wellElemSubRegion.getParent().getParent() );
        GEOS_THROW( GEOS_FMT( "The equivalent radius r_eq = {} is smaller than the well radius (r = {}) in {}",
                              rEq,
                              rw,
                              wellRegion.getWellGeneratorName() ),
                    InputError, getDataContext() );
      }

      // compute the well Peaceman index
      real64 const wellIndex = 2 * M_PI * kh / ( std::log( rEq / rw ) + m_wellSkinFactor[iperf] );

      if( wellIndex <= 0 )
      {
        WellElementRegion const & wellRegion = dynamicCast< WellElementRegion const & >( wellElemSubRegion.getParent().getParent() );
        GEOS_THROW( GEOS_FMT( "The well index is negative or equal to zero in {}",
                              wellRegion.getWellGeneratorName() ),
                    InputError, getDataContext() );
      }
      return wellIndex;
    };

    auto const elemPerm = perm[er][esr][ei][0];

    // length of the well line inside the reservoir element (chord through the perforation along the well direction)
    real64 chord = 0;
    if( getChordInReservoirElement( mesh, er, esr, ei, m_location[iperf], topToBottomVec, tLow[iperf], tHigh[iperf] ) )
    {
      hasChord[iperf] = 1;
      chord = tHigh[iperf] - tLow[iperf];
      // projection method: one Peaceman index per axis for the projections of the chord, combined in quadrature.
      // For a well along an axis, this is the Peaceman index of that axis with h equal to the element size.
      real64 const hx = chord * fabs( topToBottomVec[0] );
      real64 const hy = chord * fabs( topToBottomVec[1] );
      real64 const hz = chord * fabs( topToBottomVec[2] );
      real64 const minLength = 1e-6 * chord;
      real64 const wix = ( hx > minLength ) ? peacemanIndex( dy, dz, hx, elemPerm[1], elemPerm[2] ) : 0.0;
      real64 const wiy = ( hy > minLength ) ? peacemanIndex( dx, dz, hy, elemPerm[0], elemPerm[2] ) : 0.0;
      real64 const wiz = ( hz > minLength ) ? peacemanIndex( dx, dy, hz, elemPerm[0], elemPerm[1] ) : 0.0;
      m_wellTransmissibility[iperf] = sqrt( wix * wix + wiy * wiy + wiz * wiz );
    }
    else
    {
      // fallback: snap the well to its dominant axis and use the element size along that axis
      real64 d1 = 0;
      real64 d2 = 0;
      real64 h  = 0;
      real64 k1 = 0;
      real64 k2 = 0;
      decideWellDirection( topToBottomVec,
                           dx, dy, dz, elemPerm,
                           d1, d2, h, k1, k2 );
      m_wellTransmissibility[iperf] = peacemanIndex( d1, d2, h, k1, k2 );
    }
  }

  // second pass: when several perforations of this well fall in the same element, they share its chord
  array1d< localIndex > order;
  for( localIndex iperf = 0; iperf < size(); ++iperf )
  {
    if( isComputed[iperf] )
    {
      order.emplace_back( iperf );
    }
  }
  auto const elementOf = [&]( localIndex const iperf )
  {
    return std::make_tuple( m_toMeshElements.m_toElementRegion[iperf],
                            m_toMeshElements.m_toElementSubRegion[iperf],
                            m_toMeshElements.m_toElementIndex[iperf] );
  };
  std::sort( order.begin(), order.end(), [&]( localIndex const a, localIndex const b )
  {
    return elementOf( a ) < elementOf( b );
  } );

  localIndex first = 0;
  while( first < order.size() )
  {
    localIndex last = first + 1;
    while( last < order.size() && elementOf( order[last] ) == elementOf( order[first] ) )
    {
      ++last;
    }
    localIndex const n = last - first;
    if( n > 1 )
    {
      bool allChords = true;
      for( localIndex k = first; k < last; ++k )
      {
        allChords = allChords && hasChord[order[k]];
      }
      array2d< real64 > points( n, 3 );
      array2d< real64 > dirs( n, 3 );
      array1d< real64 > lows( n );
      array1d< real64 > highs( n );
      array1d< real64 > shares( n );
      for( localIndex k = 0; k < n; ++k )
      {
        localIndex const iperf = order[first + k];
        for( int i = 0; i < 3; ++i )
        {
          points[k][i] = m_location[iperf][i];
          dirs[k][i] = direction[iperf][i];
        }
        lows[k] = tLow[iperf];
        highs[k] = tHigh[iperf];
      }
      if( allChords )
      {
        chordShares( points.toViewConst(), dirs.toViewConst(), lows.toViewConst(), highs.toViewConst(), shares.toView() );
      }
      else
      {
        // without a chord, the element size along the well is shared equally
        shares.setValues< serialPolicy >( 1.0 / n );
      }
      for( localIndex k = 0; k < n; ++k )
      {
        m_wellTransmissibility[order[first + k]] *= shares[k];
      }
    }
    first = last;
  }
}

void PerforationData::chordShares( arrayView2d< real64 const > const & points,
                                   arrayView2d< real64 const > const & directions,
                                   arrayView1d< real64 const > const & tLow,
                                   arrayView1d< real64 const > const & tHigh,
                                   arrayView1d< real64 > const & shares )
{
  localIndex const n = points.size( 0 );
  for( localIndex i = 0; i < n; ++i )
  {
    real64 const chord = tHigh[i] - tLow[i];
    real64 lower = -LvArray::NumericLimits< real64 >::max;
    real64 upper = LvArray::NumericLimits< real64 >::max;
    localIndex numCoincident = 0;
    for( localIndex j = 0; j < n; ++j )
    {
      if( j == i )
      {
        continue;
      }
      // position of perforation j along the well line of perforation i
      real64 const t = ( points[j][0] - points[i][0] ) * directions[i][0]
                       + ( points[j][1] - points[i][1] ) * directions[i][1]
                       + ( points[j][2] - points[i][2] ) * directions[i][2];
      if( fabs( t ) <= 1e-9 * chord )
      {
        ++numCoincident;
      }
      else if( t < 0 )
      {
        lower = LvArray::math::max( lower, t );
      }
      else
      {
        upper = LvArray::math::min( upper, t );
      }
    }
    // perforation i takes the part of the chord closer to it than to the next perforations on each side
    real64 const a = ( lower > -LvArray::NumericLimits< real64 >::max ) ? LvArray::math::max( tLow[i], lower / 2 ) : tLow[i];
    real64 const b = ( upper < LvArray::NumericLimits< real64 >::max ) ? LvArray::math::min( tHigh[i], upper / 2 ) : tHigh[i];
    shares[i] = ( chord > 0 ) ? LvArray::math::max( b - a, 0.0 ) / chord / ( 1 + numCoincident ) : 1.0 / n;
  }
}


void PerforationData::getReservoirElementDimensions( MeshLevel const & mesh,
                                                     localIndex const er, localIndex const esr, localIndex const ei,
                                                     real64 & dx, real64 & dy, real64 & dz ) const
{
  ElementRegionManager const & elemManager = mesh.getElemManager();
  NodeManager const & nodeManager = mesh.getNodeManager();
  ElementRegionBase const & region = elemManager.getRegion< ElementRegionBase >( er );
  ElementSubRegionBase const & subRegionBase = region.getSubRegion< ElementSubRegionBase >( esr );

  region.applyLambdaToContainer< CellElementSubRegion, SurfaceElementSubRegion >( subRegionBase, [&]( auto const & subRegion )
  {
    // compute the bounding box of the element
    real64 boxDims[ 3 ];
    computationalGeometry::getBoundingBox( ei,
                                           subRegion.nodeList(),
                                           nodeManager.referencePosition(),
                                           boxDims );

    // dx and dz from bounding box
    dx = boxDims[ 0 ];
    dy = boxDims[ 1 ];
    dz = boxDims[ 2 ];

    if( isZero( dx ) )
    {
      dx  = subRegion.getElementVolume()[ei];
      dx /= dy * dz;
    }
    else if( isZero( dy ) )
    {
      dy  = subRegion.getElementVolume()[ei];
      dy /= dx * dz;
    }
    else
    {
      // dz is computed as vol / (dx * dy)
      dz  = subRegion.getElementVolume()[ei];
      dz /= dx * dy;
    }
  } );
}

bool PerforationData::getHexahedronWidths( MeshLevel const & mesh,
                                           localIndex const er, localIndex const esr, localIndex const ei,
                                           real64 & dx, real64 & dy, real64 & dz ) const
{
  ElementRegionBase const & region = mesh.getElemManager().getRegion< ElementRegionBase >( er );
  CellElementSubRegion const * const subRegion =
    dynamic_cast< CellElementSubRegion const * >( &region.getSubRegion< ElementSubRegionBase >( esr ) );
  if( subRegion == nullptr || subRegion->getElementType() != ElementType::Hexahedron )
  {
    return false;
  }
  arrayView2d< localIndex const > const elemToFaces = subRegion->faceList().toViewConst();
  if( elemToFaces.size( 1 ) != 6 )
  {
    return false;
  }
  arrayView2d< real64 const > const faceCenter = mesh.getFaceManager().faceCenter();
  real64 centers[6][3];
  for( localIndex kf = 0; kf < 6; ++kf )
  {
    localIndex const iface = elemToFaces[ei][kf];
    if( iface < 0 )
    {
      return false;
    }
    for( int i = 0; i < 3; ++i )
    {
      centers[kf][i] = faceCenter[iface][i];
    }
  }
  real64 d[3];
  if( !hexahedronWidths( centers, d ) )
  {
    return false;
  }
  dx = d[0];
  dy = d[1];
  dz = d[2];
  return true;
}

bool PerforationData::hexahedronWidths( real64 const (&faceCenters)[6][3], real64 (& widths)[3] )
{
  real64 center[3] = { 0, 0, 0 };
  for( int f = 0; f < 6; ++f )
  {
    for( int i = 0; i < 3; ++i )
    {
      center[i] += faceCenters[f][i] / 6;
    }
  }

  // directions from the cell center to the face centers
  real64 dir[6][3];
  for( int f = 0; f < 6; ++f )
  {
    real64 norm2 = 0;
    for( int i = 0; i < 3; ++i )
    {
      dir[f][i] = faceCenters[f][i] - center[i];
      norm2 += dir[f][i] * dir[f][i];
    }
    if( !( norm2 > 0 ) )
    {
      return false;
    }
    for( int i = 0; i < 3; ++i )
    {
      dir[f][i] /= sqrt( norm2 );
    }
  }

  // pair each face with the face whose center lies in the most opposite direction, seen from the cell center
  // (directions, not distances: in a flat cell the faces across the thickness are much closer to the center)
  int partner[6];
  for( int f = 0; f < 6; ++f )
  {
    real64 best = LvArray::NumericLimits< real64 >::max;
    partner[f] = -1;
    for( int g = 0; g < 6; ++g )
    {
      if( g == f )
      {
        continue;
      }
      real64 const cosine = dir[f][0] * dir[g][0] + dir[f][1] * dir[g][1] + dir[f][2] * dir[g][2];
      if( cosine < best )
      {
        best = cosine;
        partner[f] = g;
      }
    }
  }

  // three mutual pairs, each giving the vector between the two face centers
  real64 pairVec[3][3];
  real64 pairLength[3];
  int numPairs = 0;
  for( int f = 0; f < 6; ++f )
  {
    int const g = partner[f];
    if( g < 0 || partner[g] != f )
    {
      return false;
    }
    if( f < g )
    {
      if( numPairs == 3 )
      {
        return false;
      }
      real64 length2 = 0;
      for( int i = 0; i < 3; ++i )
      {
        pairVec[numPairs][i] = faceCenters[g][i] - faceCenters[f][i];
        length2 += pairVec[numPairs][i] * pairVec[numPairs][i];
      }
      pairLength[numPairs] = sqrt( length2 );
      if( !( pairLength[numPairs] > 0 ) )
      {
        return false;
      }
      ++numPairs;
    }
  }
  if( numPairs != 3 )
  {
    return false;
  }

  // give each pair to an axis, choosing among the six assignments the one where the pairs line up best with their axes
  int constexpr perms[6][3] = { { 0, 1, 2 }, { 0, 2, 1 }, { 1, 0, 2 }, { 1, 2, 0 }, { 2, 0, 1 }, { 2, 1, 0 } };
  int bestPerm = 0;
  real64 bestScore = -1;
  for( int ip = 0; ip < 6; ++ip )
  {
    real64 score = 0;
    for( int p = 0; p < 3; ++p )
    {
      score += fabs( pairVec[p][perms[ip][p]] ) / pairLength[p];
    }
    if( score > bestScore + 1e-12 )
    {
      bestScore = score;
      bestPerm = ip;
    }
  }
  for( int p = 0; p < 3; ++p )
  {
    widths[perms[bestPerm][p]] = pairLength[p];
  }
  return true;
}

bool PerforationData::getChordInReservoirElement( MeshLevel const & mesh,
                                                  localIndex const er, localIndex const esr, localIndex const ei,
                                                  arraySlice1d< real64 const > const & point,
                                                  real64 const (&direction)[3],
                                                  real64 & tMin,
                                                  real64 & tMax ) const
{
  tMin = 0;
  tMax = 0;
  ElementRegionManager const & elemManager = mesh.getElemManager();
  ElementRegionBase const & region = elemManager.getRegion< ElementRegionBase >( er );
  ElementSubRegionBase const & subRegionBase = region.getSubRegion< ElementSubRegionBase >( esr );
  CellElementSubRegion const * const subRegion = dynamic_cast< CellElementSubRegion const * >( &subRegionBase );
  if( subRegion == nullptr )
  {
    return false;
  }

  FaceManager const & faceManager = mesh.getFaceManager();
  arrayView2d< real64 const > const faceCenter = faceManager.faceCenter();
  arrayView2d< real64 const > const faceNormal = faceManager.faceNormal();
  arrayView2d< real64 const > const elemCenter = subRegion->getElementCenter();
  arrayView2d< localIndex const > const elemToFaces = subRegion->faceList().toViewConst();

  real64 const linePoint[3] = { point[0], point[1], point[2] };
  real64 const center[3] = { elemCenter[ei][0], elemCenter[ei][1], elemCenter[ei][2] };

  // the line is point + t * direction; each face plane bounds t from below (entering) or from above (exiting)
  tMin = -LvArray::NumericLimits< real64 >::max;
  tMax = LvArray::NumericLimits< real64 >::max;
  for( localIndex kf = 0; kf < elemToFaces.size( 1 ); ++kf )
  {
    localIndex const iface = elemToFaces[ei][kf];
    if( iface < 0 )
    {
      continue;
    }
    real64 const fCenter[3] = { faceCenter[iface][0], faceCenter[iface][1], faceCenter[iface][2] };
    real64 const fNormal[3] = { faceNormal[iface][0], faceNormal[iface][1], faceNormal[iface][2] };
    clipLineByFacePlane( fCenter, fNormal, center, linePoint, direction, tMin, tMax );
  }

  real64 const chord = tMax - tMin;
  return std::isfinite( chord ) && chord > 0 && tMax < LvArray::NumericLimits< real64 >::max && tMin > -LvArray::NumericLimits< real64 >::max;
}

void PerforationData::clipLineByFacePlane( real64 const (&faceCenter)[3],
                                           real64 const (&faceNormal)[3],
                                           real64 const (&elemCenter)[3],
                                           real64 const (&point)[3],
                                           real64 const (&direction)[3],
                                           real64 & tMin,
                                           real64 & tMax )
{
  real64 normal[3] = { faceNormal[0], faceNormal[1], faceNormal[2] };
  real64 toFace[3] = { faceCenter[0] - elemCenter[0],
                       faceCenter[1] - elemCenter[1],
                       faceCenter[2] - elemCenter[2] };
  if( LvArray::tensorOps::AiBi< 3 >( normal, toFace ) < 0 )
  {
    LvArray::tensorOps::scale< 3 >( normal, -1.0 );   // outward normal
  }
  real64 const normalDotDir = LvArray::tensorOps::AiBi< 3 >( normal, direction );
  if( fabs( normalDotDir ) < 1e-12 )
  {
    return;   // face parallel to the well
  }
  real64 const t = ( normal[0] * ( faceCenter[0] - point[0] )
                     + normal[1] * ( faceCenter[1] - point[1] )
                     + normal[2] * ( faceCenter[2] - point[2] ) ) / normalDotDir;
  if( normalDotDir > 0 )
  {
    tMax = LvArray::math::min( tMax, t );
  }
  else
  {
    tMin = LvArray::math::max( tMin, t );
  }
}

void PerforationData::connectToWellElements( LineBlockABC const & lineBlock,
                                             unordered_map< globalIndex, localIndex > const & globalToLocalWellElemMap,
                                             globalIndex elemOffsetGlobal )
{
  arrayView1d< globalIndex const > const & perfElemIndexGlobal = lineBlock.getPerfElemIndex();

  for( localIndex iperfLocal = 0; iperfLocal < size(); ++iperfLocal )
  {
    globalIndex const iwelemGlobal = perfElemIndexGlobal[m_localToGlobalMap[iperfLocal]];
    globalIndex const ielemGlobal  = elemOffsetGlobal + iwelemGlobal;
    GEOS_ASSERT( globalToLocalWellElemMap.count( ielemGlobal ) > 0 );
    m_wellElementIndex[iperfLocal] = globalToLocalWellElemMap.at( ielemGlobal );
  }

}

} //namespace geos
