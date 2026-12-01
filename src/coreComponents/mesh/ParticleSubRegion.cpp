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


#include "ParticleSubRegion.hpp"

#include "common/TypeDispatch.hpp"
#include "mesh/MeshLevel.hpp"

namespace geos
{
using namespace dataRepository;

ParticleSubRegion::ParticleSubRegion( string const & name, Group * const parent ):
  ParticleSubRegionBase( name, parent )
{
  // Left blank
}

ParticleSubRegion::~ParticleSubRegion()
{
  // Left blank
}

void ParticleSubRegion::setParticleRank( int const rank )
{
  arrayView1d< int > const particleRank = m_particleRank;
  forAll< serialPolicy >( particleRank.size(), [=] GEOS_HOST_DEVICE ( localIndex const p )
  {
    particleRank[p] = rank;
  } );
}

void ParticleSubRegion::copyFromParticleBlock( ParticleBlockABC & particleBlock )
{
  // Defines the (unique) particle type of this cell particle region,
  // and its associated number of nodes, edges, faces.
  m_particleRank.resize( particleBlock.size() );
  m_particleType = particleBlock.getParticleType();
  m_particleID = particleBlock.getParticleID();
  m_particleGroup = particleBlock.getParticleGroup();
  m_particleColor = particleBlock.getParticleColor();
  m_particleSurfaceFlag = particleBlock.getParticleSurfaceFlag();
  m_particleDamage = particleBlock.getParticleDamage();
  m_particlePorosity = particleBlock.getParticlePorosity();
  m_particleTemperature = particleBlock.getParticleTemperature();
  m_particleTemperatureRate = particleBlock.getParticleTemperatureRate();
  m_particleStrengthScale = particleBlock.getParticleStrengthScale();
  m_particleCenter = particleBlock.getParticleCenter();
  m_particleVelocity = particleBlock.getParticleVelocity();
  m_particleMaterialDirection = particleBlock.getParticleMaterialDirection();
  m_particleVolume = particleBlock.getParticleVolume();
  m_particleGeometryCurrent = particleBlock.getParticleGeometryCurrent();
  m_particleReferenceSurfaceAreaVector = particleBlock.getParticleReferenceSurfaceAreaVector();
  m_particleSurfaceAreaVector = particleBlock.getParticleSurfaceAreaVector();
  m_particleConvectionCoefficient = particleBlock.getParticleConvectionCoefficient();
  m_particleSurfacePressureTag = particleBlock.getParticleSurfacePressureTag();
  m_particleSurfaceNormal = particleBlock.getParticleSurfaceNormal();
  m_particleSurfacePosition = particleBlock.getParticleSurfacePosition();
  m_particleSurfaceTraction = particleBlock.getParticleSurfaceTraction();
  m_particleCZTag = particleBlock.getParticleCZTag();

  // The versioned reader always supplies the same schema, even on empty ranks.
  getReference< array1d< integer > >( particleGeometry::shapeKey() ) =
    particleBlock.getReference< array1d< integer > >( particleGeometry::shapeKey() );
  getReference< array3d< real64 > >( particleGeometry::vectorsKey() ) = m_particleGeometryCurrent;

  // We call the `resize` member function of the cell to (nodes, edges, faces) relations,
  // before calling the `ParticleSubRegion::resize` in order to keep the first dimension.
  // Be careful when refactoring.
  this->resize( particleBlock.numParticles() );
  this->m_localToGlobalMap = particleBlock.localToGlobalMap();
  this->constructGlobalToLocalMap();
  particleBlock.forExternalProperties( [&]( WrapperBase const & wrapper )
  {
    types::dispatch( types::ListofTypeList< types::StandardArrays >{}, [&]( auto tupleOfTypes )
    {
      using ArrayType = camp::first< decltype( tupleOfTypes ) >;
      auto const src = Wrapper< ArrayType >::cast( wrapper ).reference().toViewConst();
      this->registerWrapper( wrapper.getName(), std::make_unique< ArrayType >( &src ) );
    }, wrapper );
  } );
}

REGISTER_CATALOG_ENTRY( ObjectManagerBase, ParticleSubRegion, string const &, Group * const )

} /* namespace geos */
