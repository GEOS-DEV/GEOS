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

#ifndef GEOS_MESH_MPICOMMUNICATIONS_PARTICLEFIELDEXCHANGE_HPP_
#define GEOS_MESH_MPICOMMUNICATIONS_PARTICLEFIELDEXCHANGE_HPP_

#include "common/DataTypes.hpp"

namespace geos
{
class NeighborCommunicator;
class MPI_iCommData;
class ParticleSubRegionBase;

/// Transfer selected particle rows. Each rank uses its field's native memory for MPI.
void exchangeParticleFields( ParticleSubRegionBase & particles, stdVector< NeighborCommunicator > & neighbors,
                             MPI_iCommData & comm, stdVector< array1d< localIndex > > const & sendIndices,
                             stdVector< int > const & starts, stdVector< int > const & counts );
}

#endif
