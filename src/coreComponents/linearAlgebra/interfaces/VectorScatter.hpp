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

#ifndef GEOS_LINEARALGEBRA_INTERFACES_VECTORSCATTER_HPP_
#define GEOS_LINEARALGEBRA_INTERFACES_VECTORSCATTER_HPP_

#include "common/MpiWrapper.hpp"

namespace geos
{

/// MPI layout of a GEOS vector with contiguous, rank-ordered local partitions.
class VectorScatter
{
public:
  VectorScatter() = default;
  VectorScatter( localIndex localSize, int root, MPI_Comm comm )
    : m_root( root )
  {
    if( root >= 0 )
    {
      MpiWrapper::allGather( LvArray::integerConversion< int >( localSize ), m_counts, comm );
      m_offsets.resize( m_counts.size() + 1 );
      for( int i = 0; i < m_counts.size(); ++i )
      {
        m_offsets[i+1] = LvArray::integerConversion< int >( size_t( m_offsets[i] ) + m_counts[i] );
      }
    }
  }

  int root() const { return m_root; }

  void gather( arrayView1d< real64 const > const local, arrayView1d< real64 > const global, MPI_Comm comm ) const
  {
    int const rank = MpiWrapper::commRank( comm );
    GEOS_ERROR_IF_NE( m_counts[rank], local.size() );
    GEOS_ERROR_IF( rank == m_root && global.size() != m_offsets.back(), "Incorrect gather buffer size" );
    auto * dst = rank == m_root ? MpiWrapper::bufferData( global, true ) : nullptr;
    MPI_CHECK_ERROR( MpiWrapper::gatherv( MpiWrapper::bufferData( local, false ), m_counts[rank],
                                          dst, m_counts.data(), m_offsets.data(), m_root, comm ) );
  }

  void scatter( arrayView1d< real64 const > const global, arrayView1d< real64 > const local, MPI_Comm comm ) const
  {
    int const rank = MpiWrapper::commRank( comm );
    GEOS_ERROR_IF_NE( m_counts[rank], local.size() );
    GEOS_ERROR_IF( rank == m_root && global.size() != m_offsets.back(), "Incorrect scatter buffer size" );
    auto const * src = rank == m_root ? MpiWrapper::bufferData( global, false ) : nullptr;
    MPI_CHECK_ERROR( MpiWrapper::scatterv( src, m_counts.data(), m_offsets.data(),
                                           MpiWrapper::bufferData( local, true ), m_counts[rank], m_root, comm ) );
  }

private:
  int m_root = -1;
  array1d< int > m_counts;
  array1d< int > m_offsets;
};

} // namespace geos

#endif
