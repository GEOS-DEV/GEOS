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
 * @file DofManager.cpp
 */

#include "DofManager.hpp"

#include "common/FieldSpecificationOps.hpp"
#include "common/TypeDispatch.hpp"
#include "common/format/table/TableData.hpp"
#include "common/format/table/TableFormatter.hpp"
#include "common/format/table/TableLayout.hpp"
#include "finiteVolume/FluxApproximationBase.hpp"
#include "linearAlgebra/interfaces/InterfaceTypes.hpp"
#include "linearAlgebra/utilities/ReverseCutHillMcKeeOrdering.hpp"
#include "mesh/mpiCommunications/CommunicationTools.hpp"
#include "mesh/DomainPartition.hpp"
#include "mesh/ElementRegionManager.hpp"
#include "mesh/MeshLevel.hpp"
#include "mesh/NodeManager.hpp"

#include "DofManagerHelpers.hpp"

#include <limits>
#include <numeric>
#include <functional>

namespace geos
{

using namespace dataRepository;

DofManager::DofManager( string name )
  : m_name( std::move( name ) )
{}

void DofManager::clear()
{
  // deallocate index arrays from the mesh
  for( FieldDescription const & field : m_fields )
  {
    removeIndexArray( field );
  }

  // delete internal data
  m_fields.clear();
  m_coupling.clear();
  m_reordered = false;
}

void DofManager::setDomain( DomainPartition & domain )
{
  clear();
  m_domain = &domain;
}

integer DofManager::getFieldIndex( string const & name ) const
{
  auto const it = std::find_if( m_fields.begin(), m_fields.end(),
                                [&]( FieldDescription const & f ) { return f.name == name; } );
  GEOS_ERROR_IF( it == m_fields.end(), GEOS_FMT( "DofManager: field does not exist: {}", name ) );
  return std::distance( m_fields.begin(), it );
}

bool DofManager::fieldExists( string const & name ) const
{
  auto const it = std::find_if( m_fields.begin(), m_fields.end(),
                                [&]( FieldDescription const & f ) { return f.name == name; } );
  return it != m_fields.end();
}

string const & DofManager::getKey( string const & fieldName ) const
{
  return m_fields[getFieldIndex( fieldName )].key;
}

globalIndex DofManager::numGlobalDofs( string const & fieldName ) const
{
  return m_fields[getFieldIndex( fieldName )].numGlobalDof;
}

globalIndex DofManager::numGlobalDofs() const
{
  return std::accumulate( m_fields.begin(), m_fields.end(), globalIndex( 0 ),
                          []( globalIndex const n, FieldDescription const & f ) { return n + f.numGlobalDof; } );
}

localIndex DofManager::numLocalDofs( string const & fieldName ) const
{
  return m_fields[getFieldIndex( fieldName )].numLocalDof;
}

localIndex DofManager::numLocalDofs() const
{
  return std::accumulate( m_fields.begin(), m_fields.end(), localIndex( 0 ),
                          []( globalIndex const n, FieldDescription const & f ) { return n + f.numLocalDof; } );
}

globalIndex DofManager::rankOffset( string const & fieldName ) const
{
  return m_fields[getFieldIndex( fieldName )].rankOffset;
}

globalIndex DofManager::rankOffset() const
{
  return std::accumulate( m_fields.begin(), m_fields.end(), globalIndex( 0 ),
                          []( globalIndex const n, FieldDescription const & f ) { return n + f.rankOffset; } );
}

integer DofManager::numComponents( string const & fieldName ) const
{
  return m_fields[getFieldIndex( fieldName )].numComponents;
}

integer DofManager::numComponents() const
{
  return std::accumulate( m_fields.begin(), m_fields.end(), integer( 0 ),
                          []( globalIndex const n, FieldDescription const & f ) { return n + f.numComponents; } );
}

array1d< integer > DofManager::numComponentsPerField() const
{
  array1d< integer > ret( m_fields.size() );
  std::transform( m_fields.begin(), m_fields.end(), ret.begin(), std::mem_fn( &FieldDescription::numComponents ) );
  return ret;
}

stdVector< string > DofManager::fieldNames() const
{
  stdVector< string > ret( m_fields.size() );
  std::transform( m_fields.begin(), m_fields.end(), ret.begin(), std::mem_fn( &FieldDescription::name ) );
  return ret;
}

FieldLocation DofManager::location( string const & fieldName ) const
{
  return m_fields[getFieldIndex( fieldName )].location;
}

globalIndex DofManager::globalOffset( string const & fieldName ) const
{
  GEOS_ASSERT_MSG( m_reordered, "Global offset not available until after reorderByRank() has been called." );
  return m_fields[getFieldIndex( fieldName )].globalOffset;
}

Span< DofManager::FieldSupport const > DofManager::support( string const & fieldName ) const
{
  return m_fields[getFieldIndex( fieldName )].support;
}

namespace
{

template< typename FUNC >
void forMeshSupport( stdVector< DofManager::FieldSupport > const & support,
                     DomainPartition & domain,
                     FUNC && func )
{
  for( DofManager::FieldSupport const & regions : support )
  {
    MeshBody & meshBody = domain.getMeshBody( regions.meshBodyName );
    MeshLevel & meshLevel = meshBody.getMeshLevel( regions.meshLevelName );
    func( meshBody, meshLevel, regions.regionNames );
  }
}

template< typename FUNC >
void forMeshSupport( stdVector< DofManager::FieldSupport > const & support,
                     DomainPartition const & domain,
                     FUNC && func )
{
  for( DofManager::FieldSupport const & regions : support )
  {
    MeshBody const & meshBody = domain.getMeshBody( regions.meshBodyName );
    MeshLevel const & meshLevel = meshBody.getMeshLevel( regions.meshLevelName );
    func( meshBody, meshLevel, regions.regionNames );
  }
}

void fillTrivialPermutation( arrayView1d< localIndex > const permutation )
{
  forAll< parallelHostPolicy >( permutation.size(), [&]( localIndex const i )
  {
    permutation[i] = i;
  } );
}

} // namespace

array1d< localIndex > DofManager::computePermutation( FieldDescription & field )
{
  localIndex const fieldIndex = getFieldIndex( field.name );

  // step 1: save the number of components, and then set it to 1 temporarily
  //         do not forget to restore at the end
  //         we set the number of components to 1 to compute the reordering on a smaller matrix

  localIndex const numComps = field.numComponents;
  CompMask const globallyCoupledComps = field.globallyCoupledComponents;
  field.numComponents = 1;
  field.globallyCoupledComponents = CompMask( 1, true );

  // step 2: compute field dimensions (local dofs, global dofs, etc)
  //         this is needed to make sure that the sparsity pattern function work properly
  //         in particular, this function defines the rankOffset (computed with number of components = 1)

  computeFieldDimensions( fieldIndex );

  // the number of local dofs is available at this point, we allocate space for the permutation
  array1d< localIndex > permutation( numLocalDofs( field.name ) );

  // if no reordering is requesting, we just return the identity permutation
  if( field.reorderingType == LocalReorderingType::None )
  {
    fillTrivialPermutation( permutation );
  }
  else
  {
    fillTrivialPermutation( permutation );
    computePermutation( field, permutation );
  }

  // reset the number of components
  field.numComponents = numComps;
  field.globallyCoupledComponents = globallyCoupledComps;
  // reset the offsets, since they will be recomputed with the proper number of components
  // this is important to get the right reordering for multiphysics problems
  field.numLocalDof  = 0;
  field.rankOffset   = 0;
  field.numGlobalDof = 0;
  field.globalOffset = 0;
  field.blockOffset = 0;

  return permutation;
}

void DofManager::computePermutation( FieldDescription const & field,
                                     arrayView1d< localIndex > const permutation )
{
  localIndex const fieldIndex = getFieldIndex( field.name );

  // step 3: allocate and fill the dofNumber array
  //         this is needed to have dofNumber computed with numComps = 1
  //         note that the dofNumbers will be recomputed once we have obtained the permutation

  createIndexArray( field, permutation.toViewConst() );

  // step 4: compute the local sparsity pattern for this field

  SparsityPattern< globalIndex > pattern;
  array1d< localIndex > rowSizes( numLocalDofs( field.name ) );
  // in a first pass, count the row lengths to allocate enough space
  countRowLengthsOneBlock( rowSizes, fieldIndex, fieldIndex );

  // resize the sparsity pattern now that we know the row sizes
  pattern.resizeFromRowCapacities< parallelHostPolicy >( numLocalDofs( field.name ),
                                                         numGlobalDofs( field.name ),
                                                         rowSizes.data() );

  // compute the sparsity pattern
  setSparsityPatternOneBlock( pattern.toView(), fieldIndex, fieldIndex );

  // step 5: call the reordering function
  //         the goal of this step is to fill the permutation array

  localIndex const * const offsets = pattern.getOffsets();
  globalIndex const * const columns = pattern.getColumns();
  array1d< localIndex > reversePermutation( permutation.size() );

  if( field.reorderingType == LocalReorderingType::ReverseCutHillMcKee )
  {
    reverseCutHillMcKeeOrdering::
      computePermutation( offsets, columns, rankOffset(), reversePermutation );
  }
  else
  {
    GEOS_ERROR( "This local ordering type is not supported yet" );
  }

  forAll< parallelHostPolicy >( permutation.size(), [&]( localIndex const i )
  {
    permutation[reversePermutation[i]] = i;
  } );
}

void DofManager::createIndexArray( FieldDescription const & field,
                                   arrayView1d< localIndex const > const permutation )
{
  LocationSwitch( field.location, [&]( auto const loc )
  {
    localIndex index = 0;

    forMeshSupport( field.support, *m_domain, [&]( MeshBody &, MeshLevel & mesh, auto const & regions )
    {
      FieldLocation constexpr LOC = decltype(loc)::value;
      using helper = ArrayHelper< globalIndex, LOC >;

      FieldIdentifiers fieldsToBeSync;
      if( field.location == FieldLocation::Elem )
      {
        fieldsToBeSync.addElementFields( { field.key }, regions );
      }
      else
      {
        fieldsToBeSync.addFields( field.location, { field.key } );
      }

      // register index array
      helper::template create<>( mesh, field.key, field.docstring, regions );
      typename helper::Accessor indexArray = helper::get( mesh, field.key );

      // populate index array using a sequential counter
      forMeshLocation< LOC, false, serialPolicy >( mesh, regions, [&]( auto const locIdx )
      {
        helper::reference( indexArray, locIdx ) = field.rankOffset + field.numComponents * permutation[index++];
      } );

      // synchronize across ranks
      CommunicationTools::getInstance().synchronizeFields( fieldsToBeSync, mesh, m_domain->getNeighbors(), false );
    } );
  } );
}

void DofManager::removeIndexArray( FieldDescription const & field )
{
  LocationSwitch( field.location, [&]( auto const loc )
  {
    forMeshSupport( field.support, *m_domain, [&]( MeshBody &, MeshLevel & mesh, auto const & regions )
    {
      FieldLocation constexpr LOC = decltype(loc)::value;
      ArrayHelper< globalIndex, LOC >::template remove<>( mesh, field.key, regions );
    } );
  } );
}

void DofManager::computeFieldDimensions( integer const fieldIndex )
{
  FieldDescription & field = m_fields[fieldIndex];

  // determine number of local support points
  localIndex numLocalSupport = 0;
  forMeshSupport( field.support, *m_domain, [&]( MeshBody &, MeshLevel & mesh, auto const & regions )
  {
    numLocalSupport += countMeshObjects< false >( field.location, mesh, regions );
  } );
  field.numLocalDof = field.numComponents * numLocalSupport;

  // gather dof counts across ranks
  field.rankOffset = MpiWrapper::prefixSum< globalIndex >( field.numLocalDof );
  field.numGlobalDof = field.rankOffset + field.numLocalDof;
  MpiWrapper::broadcast( field.numGlobalDof, MpiWrapper::commSize() - 1 );

  // determine field's offsets
  if( fieldIndex > 0 )
  {
    FieldDescription const & prev = m_fields[fieldIndex - 1];
    field.blockOffset = prev.blockOffset + prev.numGlobalDof;
  }
  field.globalOffset = field.rankOffset; // actual value computed in reorderByRank()
}

namespace
{

std::set< string >
processFieldRegionList( MeshLevel const & mesh,
                        std::set< string > inputList )
{
  std::set< string > regions( std::move( inputList ) );
  ElementRegionManager const & elemManager = mesh.getElemManager();

  if( regions.empty() )
  {
    elemManager.forElementRegions( [&]( ElementRegionBase const & region )
    {
      regions.insert( region.getName() );
    } );
  }
  else
  {
    for( string const & regionName : regions )
    {
      // Check existence, discard return value
      elemManager.getRegion( regionName );
    }
  }

  return regions;
}

stdVector< DofManager::FieldSupport >
processFieldSupportList( DomainPartition const & domain,
                         stdVector< DofManager::FieldSupport > const & inputList )
{
  stdVector< DofManager::FieldSupport > result;
  std::set< std::pair< string, string > > processedMeshLevels;
  for( DofManager::FieldSupport const & r : inputList )
  {
    GEOS_ERROR_IF( processedMeshLevels.count( { r.meshBodyName, r.meshLevelName } ) > 0,
                   GEOS_FMT( "Duplicate mesh: {}/{}", r.meshBodyName, r.meshLevelName ) );
    processedMeshLevels.insert( { r.meshBodyName, r.meshLevelName } );

    MeshBody const & body = domain.getMeshBody( r.meshBodyName );
    MeshLevel const & mesh = body.getMeshLevel( r.meshLevelName );
    result.push_back( { r.meshBodyName, r.meshLevelName, processFieldRegionList( mesh, r.regionNames ) } );
  }
  return result;
}

void addNewSupports( stdVector< DofManager::FieldSupport > const & inputSupport,
                     stdVector< DofManager::FieldSupport > & fieldSupport )
{
  for( auto const & newRegion : inputSupport )
  {
    bool added = false;
    for( auto & support : fieldSupport )
    {
      added = support.add( newRegion );
      if( added )
        break;
    }
    if( !added )
    {
      fieldSupport.push_back( newRegion );
    }
  }
}

} // namespace

void DofManager::addField( string const & fieldName,
                           FieldLocation const location,
                           integer const components,
                           stdVector< FieldSupport > const & regions )
{
  GEOS_ASSERT_MSG( m_domain != nullptr, "Domain has not been set" );
  GEOS_ERROR_IF( m_reordered, "Cannot add fields after reorderByRank() has been called." );
  GEOS_ERROR_IF_GT_MSG( components, maxNumComp, "Number of components limit exceeded" );

  stdVector< FieldSupport > processedSupports = processFieldSupportList( *m_domain, regions );

  if( !fieldExists( fieldName ))
  {
    // populate basic info
    m_fields.emplace_back();
    FieldDescription & field = m_fields.back();
    field.name = fieldName;
    field.location = location;
    field.numComponents = components;
    field.globallyCoupledComponents = CompMask( components, true ); // everything globally coupled
    field.key = m_name + '_' + fieldName + "_dofIndex";
    field.docstring = fieldName + " DoF indices";
    // advanced processing
    field.support = processedSupports;
  }
  else
  {
    addNewSupports( processedSupports, m_fields[getFieldIndex( fieldName )].support );
  }
}

void DofManager::addField( string const & fieldName,
                           FieldLocation const location,
                           integer const components,
                           map< std::pair< string, string >, string_array > const & regions )
{
  // Convert input into internal format
  stdVector< FieldSupport > support;
  for( auto const & p : regions )
  {
    MeshBody const & meshBody = m_domain->getMeshBody( p.first.first );
    MeshLevel const & mesh = meshBody.getMeshLevel( p.first.second ).getShallowParent();
    std::set< string > regionNames( p.second.begin(), p.second.end() );
    support.push_back( { meshBody.getName(), mesh.getName(), std::move( regionNames ) } );
  }
  addField( fieldName, location, components, support );
}

void DofManager::setLocalReorderingType( string const & fieldName,
                                         LocalReorderingType const reorderingType )
{
  FieldDescription & field = m_fields[getFieldIndex( fieldName )];
  field.reorderingType = reorderingType;
}

void DofManager::disableGlobalCouplingForEquation( string const & fieldName,
                                                   integer const c )
{
  FieldDescription & field = m_fields[getFieldIndex( fieldName )];
  field.globallyCoupledComponents.unset( c ); // this equation will not interact with neighbors
}

void DofManager::disableGlobalCouplingForEquations( string const & fieldName,
                                                    arrayView1d< integer const > const components )
{
  FieldDescription & field = m_fields[getFieldIndex( fieldName )];
  for( integer c = 0; c < components.size(); ++c )
  {
    field.globallyCoupledComponents.unset( c ); // this equation will not interact with neighbors
  }
}

namespace
{

std::set< string >
processCouplingRegionList( std::set< string > inputList,
                           std::set< string > const & rowFieldRegions,
                           string const & rowFieldName,
                           std::set< string > const & colFieldRegions,
                           string const & colFieldName )
{
  std::set< string > regions( std::move( inputList ) );
  if( regions.empty() )
  {
    // Populate with regions common between two fields
    std::set_intersection( rowFieldRegions.begin(), rowFieldRegions.end(),
                           colFieldRegions.begin(), colFieldRegions.end(),
                           std::inserter( regions, regions.begin() ) );
  }
  else
  {
    // Check that both fields exist on all regions in the list
    auto const checkSupport = [&regions]( std::set< string > const & fieldRegions, string const & fieldName )
    {
      GEOS_UNUSED_VAR( fieldName ); // unused if geos_error_if is nulld
      // Both regions lists are sorted at this point
      GEOS_ERROR_IF( !std::includes( fieldRegions.begin(), fieldRegions.end(), regions.begin(), regions.end() ),
                     GEOS_FMT( "Coupling domain is not a subset of {}'s support:\nCoupling: {}\nField: {}",
                               fieldName, stringutilities::join( regions ), stringutilities::join( fieldRegions ) ) );
    };
    checkSupport( rowFieldRegions, rowFieldName );
    checkSupport( colFieldRegions, colFieldName );
  }

  return regions;
}

/// Comparison function that ignores region lists and only looks at mesh body/level names
template< typename OP >
struct RegionComp
{
  bool operator()( DofManager::FieldSupport const & l, DofManager::FieldSupport const & r ) const
  {
    return OP{} ( std::tie( l.meshBodyName, l.meshLevelName ), std::tie( r.meshBodyName, r.meshLevelName ) );
  }
};

stdVector< DofManager::FieldSupport >
processCouplingRegionList( stdVector< DofManager::FieldSupport > inputList,
                           stdVector< DofManager::FieldSupport > const & rowFieldRegions,
                           string const & rowFieldName,
                           stdVector< DofManager::FieldSupport > const & colFieldRegions,
                           string const & colFieldName )
{
  stdVector< DofManager::FieldSupport > regions( std::move( inputList ) );

  if( regions.empty() )
  {
    // First, compute a common set of mesh body/level pairs
    std::set_intersection( rowFieldRegions.begin(), rowFieldRegions.end(),
                           colFieldRegions.begin(), colFieldRegions.end(),
                           std::back_inserter( regions ), RegionComp< std::less<> >{} );
    // Now, compute intersections of region lists
    for( DofManager::FieldSupport & r : regions )
    {
      // Find the body/level pair in the column field list (unsorted range)
      auto const comp = [&r]( auto const & c ){ return RegionComp< std::equal_to<> >{} ( r, c ); };
      DofManager::FieldSupport const & colRegions = *std::find_if( colFieldRegions.begin(), colFieldRegions.end(), comp );
      // Intersect row field regions (already copied into result) with col field regions (found above)
      r.regionNames = processCouplingRegionList( {}, r.regionNames, rowFieldName, colRegions.regionNames, colFieldName );
    }
  }
  else
  {
    // Check that each input entry is included in both row and col field supports
    auto const checkSupport = [&regions]( stdVector< DofManager::FieldSupport > const & fieldRegions, string const & fieldName )
    {
      GEOS_UNUSED_VAR( fieldName ); // unused if geos_error_if is nulled
      for( DofManager::FieldSupport const & r : regions )
      {
        auto const comp = [&r]( auto const & f ){ return RegionComp< std::equal_to<> >{} ( r, f ); };
        auto const it = std::find_if( fieldRegions.begin(), fieldRegions.end(), comp );
        GEOS_ERROR_IF( it == fieldRegions.end(),
                       GEOS_FMT( "Mesh {}/{} not found in support of field {}", r.meshBodyName, r.meshLevelName, fieldName ) );

        GEOS_ERROR_IF( !std::includes( it->regionNames.begin(), it->regionNames.end(), r.regionNames.begin(), r.regionNames.end() ),
                       GEOS_FMT( "Coupling domain is not a subset of {}'s support:\nCoupling: {}\nField: {}",
                                 fieldName, stringutilities::join( r.regionNames ), stringutilities::join( it->regionNames ) ) );
      }
    };
    checkSupport( rowFieldRegions, rowFieldName );
    checkSupport( colFieldRegions, colFieldName );
  }

  return regions;
}

} // namespace

void DofManager::addCoupling( string const & rowFieldName,
                              string const & colFieldName,
                              Connector const connectivity,
                              stdVector< FieldSupport > const & supports,
                              bool const symmetric )
{
  GEOS_ASSERT_MSG( m_domain != nullptr, "Domain has not been set" );
  integer const rowFieldIndex = getFieldIndex( rowFieldName );
  integer const colFieldIndex = getFieldIndex( colFieldName );

  // Check if already defined
  stdVector< FieldSupport > processSupportList = processCouplingRegionList( supports,
                                                                            m_fields[rowFieldIndex].support,
                                                                            rowFieldName,
                                                                            m_fields[colFieldIndex].support,
                                                                            colFieldName );

  if( m_coupling.count( {rowFieldIndex, colFieldIndex} ) == 0 )
  {
    CouplingDescription & coupling = m_coupling.get_inserted( { rowFieldIndex, colFieldIndex } );
    coupling.connector = connectivity;
    if( connectivity == Connector::None && rowFieldIndex == colFieldIndex )
    {
      coupling.connector = static_cast< Connector >( m_fields[rowFieldIndex].location );
    }

    // Make a list of supports on which coupling is defined
    coupling.support = processSupportList;

    // Set connectivity with active symmetry flag
    if( symmetric && colFieldIndex != rowFieldIndex )
    {
      m_coupling.insert( { { colFieldIndex, rowFieldIndex }, coupling } );
    }
  }
  else
  {
    CouplingDescription & coupling = m_coupling.get_inserted( { rowFieldIndex, colFieldIndex } );
    addNewSupports( processSupportList, coupling.support );

    // Set connectivity with active symmetry flag
    if( symmetric && colFieldIndex != rowFieldIndex )
    {
      m_coupling.insert( { { colFieldIndex, rowFieldIndex }, coupling } );
    }
  }
}

void DofManager::addCoupling( string const & fieldName,
                              FluxApproximationBase const & stencils )
{
  integer const fieldIndex = getFieldIndex( fieldName );
  FieldDescription const & field = m_fields[fieldIndex];

  GEOS_ERROR_IF( field.location != FieldLocation::Elem, "Field must be supported on elements in order to use stencil sparsity" );

  CouplingDescription & coupling = m_coupling.get_inserted( { fieldIndex, fieldIndex} );
  coupling.connector = Connector::Stencil;
  coupling.support = field.support;
  coupling.stencils = &stencils;
}

void DofManager::addCoupling( string const & rowFieldName,
                              string const & colFieldName,
                              DofManager::Connector connectivity,
                              map< std::pair< string, string >, string_array > const & supports,
                              bool symmetric )
{
  // Convert input into internal format
  stdVector< FieldSupport > support;
  for( auto const & p : supports )
  {
    MeshBody const & meshBody = m_domain->getMeshBody( p.first.first );
    MeshLevel const & mesh = meshBody.getMeshLevel( p.first.second ).getShallowParent();
    std::set< string > regionNames( p.second.begin(), p.second.end() );
    support.push_back( { meshBody.getName(), mesh.getName(), std::move( regionNames ) } );
  }
  addCoupling( rowFieldName, colFieldName, connectivity, support, symmetric );
}

namespace
{

/**
 * @brief Implements a mesh loop that populates a local connector-to-location pattern.
 * @tparam LOC type of mesh locations
 * @tparam CONN type of mesh connector
 * @tparam SUBREGIONTYPES types of subregions to loop over
 *
 * The algorithm used requires that a connector-to-location map is present and populated in
 * the mesh data structure. We loop over connectors first, then visit adjacent locations from
 * each connector and thus populate sparsity pattern row-by-row. The numbering of connectors
 * is implicit, i.e. implied by the looping order, thus we don't have to compute/store it.
 *
 * The sparsity pattern thus constructed should only be contracted with another sparsity pattern that
 * was built with the same type of connectors and list of region names and types, otherwise connector
 * numbering will be incompatible between the two.
 */
template< FieldLocation LOC, FieldLocation CONN, typename ... SUBREGIONTYPES >
struct ConnLocPatternBuilder
{
  static void build( MeshLevel const & mesh,
                     string const & key,
                     DofManager::CompMask const & mask,
                     std::set< string > const & regions,
                     localIndex const rowOffset,
                     SparsityPattern< globalIndex > & connLocPattern )
  {
    using helper = ArrayHelper< globalIndex const, LOC >;
    typename helper::Accessor dofIndexArray = helper::get( mesh, key );
    auto connIdxPrev = MeshHelper< CONN >::invalid_local_index;

    localIndex connectorCount = -1;

    forMeshLocation< CONN, LOC, true, serialPolicy, SUBREGIONTYPES... >( mesh, regions,
                                                                         [&]( auto const & connIdx,
                                                                              auto const & locIdx,
                                                                              localIndex const GEOS_UNUSED_PARAM( k ) )
    {
      if( connIdx != connIdxPrev )
      {
        ++connectorCount;
        connIdxPrev = connIdx;
      }

      globalIndex const dofOffset = helper::value( dofIndexArray, locIdx );
      if( dofOffset >= 0 )
      {
        for( integer const c : mask )
        {
          connLocPattern.insertNonZero( rowOffset + connectorCount, dofOffset + c );
        }
      }
    } );
  }
};

/**
 * @brief A specialization of ConnLocPatternBuilder for elements connected through edges.
 * @tparam SUBREGIONTYPES types of subregions to loop over
 *
 * This is required because edge-to-element map does not exist in the mesh. Therefore, we have
 * to invert the loop order and go through elements first. This requires us to create a unique
 * connector numbering for edges in the regions of interest first - which comes with a memory
 * and runtime overhead, so we only use this method when absolutely have to, i.e. in this case.
 */
template< typename ... SUBREGIONTYPES >
struct ConnLocPatternBuilder< FieldLocation::Elem, FieldLocation::Edge, SUBREGIONTYPES... >
{
  static void build( MeshLevel const & mesh,
                     string const & key,
                     DofManager::CompMask const & mask,
                     std::set< string > const & regions,
                     localIndex const rowOffset,
                     SparsityPattern< globalIndex > & connLocPattern )
  {
    FieldLocation constexpr ELEM  = FieldLocation::Elem;
    FieldLocation constexpr EDGE = FieldLocation::Edge;

    EdgeManager const & edgeManager = mesh.getEdgeManager();
    ElementRegionManager const & elemManager = mesh.getElemManager();

    ElementRegionManager::ElementViewAccessor< arrayView1d< globalIndex const > > dofIndex =
      elemManager.constructViewAccessor< array1d< globalIndex >, arrayView1d< globalIndex const > >( key );

    array1d< localIndex > edgeConnectorIndex( edgeManager.size() );
    edgeConnectorIndex.setValues< serialPolicy >( -1 );

    localIndex edgeCount = 0;
    forMeshLocation< EDGE, true, serialPolicy, SUBREGIONTYPES... >( mesh, regions, [&] ( localIndex const edgeIdx )
    {
      edgeConnectorIndex[edgeIdx] = edgeCount++;
    } );

    forMeshLocation< ELEM, EDGE, true, serialPolicy, SUBREGIONTYPES... >( mesh, regions,
                                                                          [&]( auto const & elemIdx,
                                                                               auto const & edgeIdx,
                                                                               localIndex const GEOS_UNUSED_PARAM( k ) )
    {
      globalIndex const dofOffset = dofIndex[elemIdx[0]][elemIdx[1]][elemIdx[2]];
      if( dofOffset >= 0 )
      {
        for( integer const c : mask )
        {
          connLocPattern.insertNonZero( rowOffset + edgeConnectorIndex[edgeIdx], dofOffset + c );
        }
      }
    } );
  }
};

template< FieldLocation LOC, FieldLocation CONN >
void makeConnLocPattern( MeshLevel const & mesh,
                         string const & key,
                         localIndex const numComp,
                         DofManager::CompMask const & mask,
                         globalIndex const numGlobalDof,
                         std::set< string > const & regions,
                         SparsityPattern< globalIndex > & connLocPattern )
{
  using Loc = FieldLocation;

  // 1. Count number of connectors in order to size the sparsity pattern
  localIndex const numConnectors = countMeshObjects< CONN, true >( mesh, regions );
  localIndex numConnectorsTotal = numConnectors;

  // TPFA+fracture special case
  if( LOC == Loc::Elem && CONN == Loc::Face )
  {
    numConnectorsTotal += countMeshObjects< Loc::Edge, true, FaceElementSubRegion >( mesh, regions );
  }

  // 2. Resize the pattern appropriately
  localIndex const numEntriesPerRow = MeshIncidence< CONN, LOC >::max * numComp;
  connLocPattern.resize( numConnectorsTotal,
                         numGlobalDof,
                         std::min( LvArray::integerConversion< globalIndex >( numEntriesPerRow ), numGlobalDof ) );

  // 3. Populate the local CL pattern
  ConnLocPatternBuilder< LOC, CONN >::build( mesh, key, mask, regions, 0, connLocPattern );

  // TPFA+fracture special case
  if( LOC == Loc::Elem && CONN == Loc::Face )
  {
    ConnLocPatternBuilder< Loc::Elem, Loc::Edge, FaceElementSubRegion >::build( mesh, key, mask, regions, numConnectors, connLocPattern );
  }
}

} // namespace

void DofManager::setSparsityPatternFromStencil( SparsityPatternView< globalIndex > const & pattern,
                                                integer const fieldIndex ) const
{
  FieldDescription const & field = m_fields[fieldIndex];
  CouplingDescription const & coupling = m_coupling.at( {fieldIndex, fieldIndex} );
  integer const numComp = field.numComponents;
  globalIndex const rankDofOffset = rankOffset();
  CompMask const & globallyCoupledComps = field.globallyCoupledComponents;

  forMeshSupport( field.support, *m_domain, [&]( MeshBody const &, MeshLevel const & mesh, auto const & regions )
  {
    ElementRegionManager::ElementViewAccessor< arrayView1d< globalIndex const > > const dofNumber =
      mesh.getElemManager().constructArrayViewAccessor< globalIndex, 1 >( field.key );

    array1d< globalIndex > rowDofIndices;
    array1d< globalIndex > colDofIndices;

    // 1. Assemble diagonal and off-diagonal blocks for elements in stencil
    coupling.stencils->forAllStencils( mesh, [&]( auto const & stencil )
    {
      using StenciType = typename std::decay< decltype( stencil ) >::type;
      constexpr localIndex maxNumFluxElems = StenciType::maxNumPointsInFlux;
      constexpr localIndex maxStencilSize = StenciType::maxStencilSize;

      typename StenciType::IndexContainerViewConstType const & seri = stencil.getElementRegionIndices();
      typename StenciType::IndexContainerViewConstType const & sesri = stencil.getElementSubRegionIndices();
      typename StenciType::IndexContainerViewConstType const & sei = stencil.getElementIndices();

      rowDofIndices.reserve( maxNumFluxElems );
      colDofIndices.reserve( maxStencilSize * numComp );

      forAll< serialPolicy >( stencil.size(), [&]( localIndex const iconn )
      {
        // This weirdness is because of fracture stencils, which don't have separate
        // getters for num flux elems vs stencil size... it won't work for MPFA though
        localIndex const numFluxElems = stencil.stencilSize( iconn );
        localIndex const stencilSize = numFluxElems;

        rowDofIndices.resize( numFluxElems );
        for( localIndex i = 0; i < numFluxElems; ++i )
        {
          rowDofIndices[i] = dofNumber[seri( iconn, i )][sesri( iconn, i )][sei( iconn, i )];
        }

        colDofIndices.resize( stencilSize * numComp );
        for( localIndex i = 0; i < stencilSize; ++i )
        {
          for( integer c = 0; c < numComp; ++c )
          {
            colDofIndices[i * numComp + c] = dofNumber[seri( iconn, i )][sesri( iconn, i )][sei( iconn, i )] + c;
          }
        }

        std::sort( colDofIndices.begin(), colDofIndices.end() );

        for( localIndex i = 0; i < numFluxElems; ++i )
        {
          localIndex const localDofNumber = rowDofIndices[i] - rankDofOffset;
          if( localDofNumber >= 0 && localDofNumber < pattern.numRows() )
          {
            for( integer const c : globallyCoupledComps ) // add a non-zero for globally coupled components only
            {
              pattern.insertNonZeros( localDofNumber + c, colDofIndices.begin(), colDofIndices.end() );
            }
          }
        }
      } );
    } );

    // 2. Insert diagonal blocks, in case there are elements not included in stencil
    // (e.g. a single fracture element not connected to any other)
    auto dofNumberView = dofNumber.toNestedViewConst();
    colDofIndices.resize( numComp );
    forMeshLocation< FieldLocation::Elem, false, parallelHostPolicy >( mesh, regions, [=]( auto const & elemIdx )
    {
      globalIndex const elemDof = dofNumberView[elemIdx[0]][elemIdx[1]][elemIdx[2]];
      for( integer c = 0; c < numComp; ++c )
      {
        colDofIndices[c] = elemDof + c;
      }
      for( integer c = 0; c < numComp; ++c )
      {
        pattern.insertNonZeros( elemDof - rankDofOffset + c, colDofIndices.begin(), colDofIndices.end() );
      }
    } );
  } );
}

void DofManager::setSparsityPatternOneBlock( SparsityPatternView< globalIndex > const & pattern,
                                             integer const rowFieldIndex,
                                             integer const colFieldIndex ) const
{
  GEOS_ASSERT( rowFieldIndex >= 0 );
  GEOS_ASSERT( colFieldIndex >= 0 );

  FieldDescription const & rowField = m_fields[rowFieldIndex];
  FieldDescription const & colField = m_fields[colFieldIndex];

  if( m_coupling.count( {rowFieldIndex, colFieldIndex} ) == 0 )
  {
    return;
  }
  CouplingDescription const & coupling = m_coupling.at( {rowFieldIndex, colFieldIndex} );

  // Special treatment for stencil-based sparsity
  if( rowFieldIndex == colFieldIndex && coupling.connector == Connector::Stencil )
  {
    setSparsityPatternFromStencil( pattern, rowFieldIndex );
    return;
  }

  forMeshSupport( coupling.support, *m_domain, [&]( MeshBody const &, MeshLevel const & mesh, auto const & regions )
  {
    SparsityPattern< globalIndex > connLocRow( 0, 0, 0 ), connLocCol( 0, 0, 0 );

    LocationSwitch( rowField.location, static_cast< FieldLocation >( coupling.connector ),
                    [&]( auto const locType, auto const connType )
    {
      FieldLocation constexpr LOC  = decltype(locType)::value;
      FieldLocation constexpr CONN = decltype(connType)::value;

      makeConnLocPattern< LOC, CONN >( mesh,
                                       rowField.key,
                                       rowField.numComponents,
                                       rowField.globallyCoupledComponents, // select only globally coupled components
                                       rowField.numGlobalDof,
                                       regions,
                                       connLocRow );
    } );

    // we create a temporary mask including all components
    // if the colFieldIndex is equal to the rowFieldIndex and all components are in the mask,
    // we don't need to recomponent the connLocPattern
    CompMask const allComponentsMask( colField.numComponents, true );
    bool const areAllComponentsCoupled = colField.globallyCoupledComponents.begin() == allComponentsMask.begin();

    if( colFieldIndex == rowFieldIndex && areAllComponentsCoupled )
    {
      connLocCol = connLocRow; // TODO avoid copying
    }
    else
    {
      LocationSwitch( colField.location, static_cast< FieldLocation >( coupling.connector ),
                      [&]( auto const locType, auto const connType )
      {
        FieldLocation constexpr LOC = decltype(locType)::value;
        FieldLocation constexpr CONN = decltype(connType)::value;

        // note that below we activate all components using allComponentsMask and not colField.globallyCoupledComponents
        // for the following reasons:
        // - we want the **equation** in LOC to be decoupled from its neighbors (think volume balance constraint)
        // - however, we want the corresponding **dof** to always be coupled (think last component density)

        makeConnLocPattern< LOC, CONN >( mesh,
                                         colField.key,
                                         colField.numComponents,
                                         allComponentsMask, // select all components
                                         colField.numGlobalDof,
                                         regions,
                                         connLocCol );
      } );
    }
    GEOS_ASSERT_EQ( connLocRow.numRows(), connLocCol.numRows() );

    // First, we perform assembly/multiply patterns (at this step, locally coupled equations are excluded by construction)
    globalIndex const globalDofOffset = rankOffset();
    forAll< serialPolicy >( connLocRow.numRows(), [&]( localIndex const irow )
    {
      arraySlice1d< globalIndex const > const dofIndicesRow = connLocRow.getColumns( irow );
      arraySlice1d< globalIndex const > const dofIndicesCol = connLocCol.getColumns( irow );
      for( globalIndex const globalRow : dofIndicesRow )
      {
        localIndex const localRow = globalRow - globalDofOffset;
        if( localRow >= 0 && localRow < pattern.numRows() )
        {
          pattern.insertNonZeros( localRow, dofIndicesCol.begin(), dofIndicesCol.end() );
        }
      }
    } );

    // Finally, we add the diagonal terms of the locally coupled equations to the sparsity pattern
    // Note: this is only needed if some components in the row field are not globally coupled,
    // because the diagonal terms of the locally coupled components have not been added at the previous step
    if( rowFieldIndex == colFieldIndex && !areAllComponentsCoupled )
    {
      LocationSwitch( rowField.location, [&]( auto const loc )
      {
        FieldLocation constexpr LOC = decltype(loc)::value;
        using ArrayHelper = ArrayHelper< globalIndex const, LOC >;

        typename ArrayHelper::Accessor dofIndexArray = ArrayHelper::get( mesh, rowField.key );

        CompMask locallyCoupledComponents = rowField.globallyCoupledComponents;
        locallyCoupledComponents.invert();

        array1d< globalIndex > colDofIndices( rowField.numComponents );
        globalIndex const rankDofOffset = rankOffset();
        forMeshLocation< LOC, false, serialPolicy >( mesh, regions, [&]( auto const locIdx )
        {
          globalIndex const dofNumber = ArrayHelper::value( dofIndexArray, locIdx );
          for( localIndex c = 0; c < rowField.numComponents; ++c )
          {
            colDofIndices[c] = dofNumber + c;
          }
          // add a non-zero for locally coupled components since diagonal terms for globally coupled components have been added already
          for( integer const c : locallyCoupledComponents )
          {
            pattern.insertNonZeros( dofNumber - rankDofOffset + c, colDofIndices.begin(), colDofIndices.end() );
          }
        } );
      } );
    }
  } );
}

void DofManager::countRowLengthsFromStencil( arrayView1d< localIndex > const & rowLengths,
                                             integer const fieldIndex ) const
{
  FieldDescription const & field = m_fields[fieldIndex];
  CouplingDescription const & coupling = m_coupling.at( {fieldIndex, fieldIndex} );
  GEOS_ASSERT( coupling.connector == Connector::Stencil );
  GEOS_ASSERT( coupling.stencils != nullptr );

  integer const numComp = field.numComponents;
  globalIndex const rankDofOffset = rankOffset();
  CompMask const & globallyCoupledComps = field.globallyCoupledComponents;

  forMeshSupport( field.support, *m_domain, [&]( MeshBody const &, MeshLevel const & mesh, auto const & regions )
  {
    ElementRegionManager::ElementViewAccessor< arrayView1d< globalIndex const > > const dofNumberAccessor =
      mesh.getElemManager().constructArrayViewAccessor< globalIndex, 1 >( field.key );

    // 1. Count row contributions from stencil
    coupling.stencils->forAllStencils( mesh, [&]( auto const & stencil )
    {
      using StenciType = typename std::decay< decltype( stencil ) >::type;
      typename StenciType::IndexContainerViewConstType const & seri = stencil.getElementRegionIndices();
      typename StenciType::IndexContainerViewConstType const & sesri = stencil.getElementSubRegionIndices();
      typename StenciType::IndexContainerViewConstType const & sei = stencil.getElementIndices();

      forAll< parallelHostPolicy >( stencil.size(), [&]( localIndex const iconn )
      {
        // This weirdness is because of fracture stencils, which don't have separate
        // getters for num flux elems vs stencil size... it won't work for MPFA though
        localIndex const stencilSize = stencil.stencilSize( iconn );
        localIndex const numFluxElems = stencilSize;

        for( localIndex i = 0; i < numFluxElems; ++i )
        {
          localIndex const localDofNumber = dofNumberAccessor[seri( iconn, i )][sesri( iconn, i )][sei( iconn, i )] - rankDofOffset;
          if( localDofNumber >= 0 && localDofNumber < rowLengths.size() )
          {
            for( integer const c : globallyCoupledComps ) // add a non-zero for globally coupled components only
            {
              RAJA::atomicAdd( parallelHostAtomic{}, &rowLengths[localDofNumber + c], ( stencilSize - 1 ) * numComp );
            }
          }
        }
      } );
    } );

    // 2. Add diagonal contributions to account for elements not in stencil
    mesh.getElemManager().forElementSubRegions( regions, [&]( localIndex const, ElementSubRegionBase const & subRegion )
    {
      arrayView1d< integer const > const ghostRank = subRegion.ghostRank();
      arrayView1d< globalIndex const > const dofNumber = subRegion.getReference< array1d< globalIndex > >( field.key );
      forAll< parallelHostPolicy >( subRegion.size(), [&]( localIndex const ei )
      {
        if( ghostRank[ei] < 0 )
        {
          localIndex const localDofNumber = dofNumber[ei] - rankDofOffset;
          for( integer c = 0; c < numComp; ++c )
          {
            rowLengths[localDofNumber + c] += numComp;
          }
        }
      } );
    } );
  } );
}

void DofManager::countRowLengthsOneBlock( arrayView1d< localIndex > const & rowLengths,
                                          integer const rowFieldIndex,
                                          integer const colFieldIndex ) const
{
  GEOS_ASSERT( rowFieldIndex >= 0 );
  GEOS_ASSERT( colFieldIndex >= 0 );

  FieldDescription const & rowField = m_fields[rowFieldIndex];
  FieldDescription const & colField = m_fields[colFieldIndex];

  if( m_coupling.count( {rowFieldIndex, colFieldIndex} ) == 0 )
  {
    return;
  }
  CouplingDescription const & coupling = m_coupling.at( {rowFieldIndex, colFieldIndex} );

  if( rowFieldIndex == colFieldIndex && coupling.connector == Connector::Stencil )
  {
    countRowLengthsFromStencil( rowLengths, rowFieldIndex );
    return;
  }

  forMeshSupport( coupling.support, *m_domain, [&]( MeshBody const &, MeshLevel const & mesh, auto const & regions )
  {
    SparsityPattern< globalIndex > connLocRow( 0, 0, 0 ), connLocCol( 0, 0, 0 );

    LocationSwitch( rowField.location, static_cast< FieldLocation >( coupling.connector ),
                    [&]( auto const locType, auto const connType )
    {
      FieldLocation constexpr LOC  = decltype(locType)::value;
      FieldLocation constexpr CONN = decltype(connType)::value;

      makeConnLocPattern< LOC, CONN >( mesh,
                                       rowField.key,
                                       rowField.numComponents,
                                       rowField.globallyCoupledComponents, // select only globally coupled components
                                       rowField.numGlobalDof,
                                       regions,
                                       connLocRow );
    } );

    // we create a temporary mask including all components
    // if the colFieldIndex is equal to the rowFieldIndex and all components are in the mask,
    // we don't need to recomponent the connLocPattern
    CompMask const allComponentsMask( colField.numComponents, true );
    bool const areAllComponentsCoupled = colField.globallyCoupledComponents.begin() == allComponentsMask.begin();

    if( colFieldIndex == rowFieldIndex && areAllComponentsCoupled )
    {
      connLocCol = connLocRow;
    }
    else
    {
      LocationSwitch( colField.location, static_cast< FieldLocation >( coupling.connector ),
                      [&]( auto const locType, auto const connType )
      {
        FieldLocation constexpr LOC = decltype(locType)::value;
        FieldLocation constexpr CONN = decltype(connType)::value;

        // note that below we activate all components using allComponentsMask and not colField.globallyCoupledComponents
        // for the following reasons:
        // - we want the **equation** in LOC to be decoupled from its neighbors (think volume balance constraint)
        // - however, we want the corresponding dof to always be coupled (think last component density)

        makeConnLocPattern< LOC, CONN >( mesh,
                                         colField.key,
                                         colField.numComponents,
                                         allComponentsMask, // select all components
                                         colField.numGlobalDof,
                                         regions,
                                         connLocCol );
      } );
    }

    GEOS_ASSERT_EQ( connLocRow.numRows(), connLocCol.numRows() );

    // Estimate an upper bound on row length by adding adjacent entries on a connector
    globalIndex const rankDofOffset = rankOffset();
    forAll< parallelHostPolicy >( connLocRow.numRows(), [&]( localIndex const iconn )
    {
      arraySlice1d< globalIndex const > const dofIndicesRow = connLocRow.getColumns( iconn );
      for( globalIndex const globalRow : dofIndicesRow )
      {
        localIndex const localRow = globalRow - rankDofOffset;
        if( localRow >= 0 && localRow < rowLengths.size() )
        {
          RAJA::atomicAdd( parallelHostAtomic{}, &rowLengths[localRow], connLocCol.numNonZeros( iconn ) );
        }
      }
    } );

    // Finally, we add the diagonal terms of the locally coupled equations to the sparsity pattern
    // Note: this is only needed if some components in the row field are not globally coupled,
    // because the diagonal terms of the locally coupled components have not been added at the previous step
    if( rowFieldIndex == colFieldIndex && rowField.globallyCoupledComponents.begin() != allComponentsMask.begin() )
    {
      LocationSwitch( rowField.location, [&]( auto const loc )
      {
        FieldLocation constexpr LOC = decltype(loc)::value;
        using ArrayHelper = ArrayHelper< globalIndex const, LOC >;

        typename ArrayHelper::Accessor dofIndexArray = ArrayHelper::get( mesh, rowField.key );

        CompMask locallyCoupledComponents = rowField.globallyCoupledComponents;
        locallyCoupledComponents.invert();

        forMeshLocation< LOC, false, serialPolicy >( mesh, regions, [&]( auto const locIdx )
        {
          globalIndex const dofNumber = ArrayHelper::value( dofIndexArray, locIdx );
          localIndex const localDofNumber = dofNumber - rankDofOffset;
          if( localDofNumber >= 0 && localDofNumber < rowLengths.size() )
          {
            // add a non-zero for locally coupled components since diagonal terms for globally coupled components have been added already
            for( integer const c : locallyCoupledComponents )
            {
              RAJA::atomicAdd( parallelHostAtomic{}, &rowLengths[localDofNumber + c], rowField.numComponents );
            }
          }
        } );
      } );
    }
  } );
}

// Create the sparsity pattern (location-location). Low level interface
void DofManager::setSparsityPattern( SparsityPattern< globalIndex > & pattern ) const
{
  GEOS_ERROR_IF( !m_reordered, "Cannot set monolithic sparsity pattern before reorderByRank() has been called." );

  localIndex const numLocalRows = numLocalDofs();
  integer const numFields = LvArray::integerConversion< integer >( m_fields.size() );

  // Step 1. Do a dry run of sparsity construction to get the total number of nonzeros in each row
  array1d< localIndex > rowSizes( numLocalRows );
  {
    GEOS_MARK_SCOPE( dofSparsityCount );
    for( integer blockRow = 0; blockRow < numFields; ++blockRow )
    {
      for( integer blockCol = 0; blockCol < numFields; ++blockCol )
      {
        GEOS_MARK_SCOPE_STR( GEOS_FMT( "count block {}-{}", blockRow, blockCol ).c_str() );
        countRowLengthsOneBlock( rowSizes, blockRow, blockCol );
      }
    }
  }

  // Step 2. Allocate enough capacity for all nonzero entries in each row
  {
    GEOS_MARK_SCOPE( dofSparsityResize );
    pattern.resizeFromRowCapacities< parallelHostPolicy >( numLocalRows, numGlobalDofs(), rowSizes.data() );
  }

  // Step 3. Fill the sparsity block-by-block
  {
    GEOS_MARK_SCOPE( dofSparsityFill );
    for( integer blockRow = 0; blockRow < numFields; ++blockRow )
    {
      for( integer blockCol = 0; blockCol < numFields; ++blockCol )
      {
        GEOS_MARK_SCOPE_STR( GEOS_FMT( "fill block {}-{}", blockRow, blockCol ).c_str() );
        setSparsityPatternOneBlock( pattern.toView(), blockRow, blockCol );
      }
    }
  }

  // Step 4. Compress to remove unused space between rows
  {
    GEOS_MARK_SCOPE( dofSparsityCompress );
    pattern.compress();
  }
}

namespace
{

/// Largest number of incidence blocks that the device builder of the sparsity pattern handles.
constexpr int maxDeviceSparsityBlocks = 8;

/// Largest number of components of a field that the device builder handles.
constexpr int maxDeviceSparsityComponents = 16;

/// Number of entries that the device builder can gather for one row before it gives up.
constexpr localIndex deviceSparsityRowCapacity = 384;

/// Incidence of one coupling block between connectors (elements) and dofs, with its transpose, in device memory.
struct DeviceSparsityBlock
{
  /// connector -> dofs of the row field (masked components)
  array1d< localIndex > rowOffsets;
  array1d< globalIndex > rowDofs;
  /// connector -> dofs of the column field (all components)
  array1d< localIndex > colOffsets;
  array1d< globalIndex > colDofs;
  /// local row -> incident connectors
  array1d< localIndex > transposeOffsets;
  array1d< localIndex > transposeConnectors;
  /// number of connectors
  localIndex numConnectors = 0;
};

/// Views of what a kernel needs to gather the columns of a row of one block.
struct DeviceSparsityBlockView
{
  arrayView1d< localIndex const > colOffsets;
  arrayView1d< globalIndex const > colDofs;
  arrayView1d< localIndex const > transposeOffsets;
  arrayView1d< localIndex const > transposeConnectors;
};

bool hasOnlyCellSubRegions( MeshLevel const & mesh, std::set< string > const & regions )
{
  localIndex numSubRegions = 0;
  localIndex numCellSubRegions = 0;
  ElementRegionManager const & elemManager = mesh.getElemManager();
  elemManager.forElementSubRegions( regions, [&]( localIndex const, ElementSubRegionBase const & )
  {
    ++numSubRegions;
  } );
  elemManager.forElementSubRegions< CellElementSubRegion >( regions, [&]( localIndex const, CellElementSubRegion const & )
  {
    ++numCellSubRegions;
  } );
  return numSubRegions == numCellSubRegions;
}

/**
 * @brief Build, in device memory, the dofs that every element of the regions is connected to.
 * @param location location of the field: node (the dofs of the nodes of the element) or element
 * @param key key of the dof index array of the field
 * @param comps the components that take part
 * @param offsets (out) offset of the dofs of every element, plus the total
 * @param dofs (out) the dofs, -1 where the location has no dof
 * @param numConnectors (out) number of elements
 */
void buildIncidenceOnDevice( MeshLevel const & mesh,
                             std::set< string > const & regions,
                             FieldLocation const location,
                             string const & key,
                             stdVector< integer > const & comps,
                             array1d< localIndex > & offsets,
                             array1d< globalIndex > & dofs,
                             localIndex & numConnectors )
{
  GEOS_MARK_FUNCTION;
  ElementRegionManager const & elemManager = mesh.getElemManager();
  localIndex const numComps = LvArray::integerConversion< localIndex >( comps.size() );
  GEOS_ERROR_IF_GT( numComps, maxDeviceSparsityComponents );
  integer maskComps[maxDeviceSparsityComponents] = {};
  for( localIndex k = 0; k < numComps; ++k )
  {
    maskComps[k] = comps[k];
  }

  localIndex numElems = 0;
  localIndex numEntries = 0;
  elemManager.forElementSubRegions< CellElementSubRegion >( regions, [&]( localIndex const, CellElementSubRegion const & subRegion )
  {
    localIndex const perElem = ( location == FieldLocation::Node ? subRegion.numNodesPerElement() : 1 ) * numComps;
    numElems += subRegion.size();
    numEntries += subRegion.size() * perElem;
  } );
  numConnectors = numElems;
  offsets.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, numElems + 1 );
  dofs.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, numEntries );
  arrayView1d< localIndex > const offsetsView = offsets.toView();
  arrayView1d< globalIndex > const dofsView = dofs.toView();

  localIndex elemBase = 0;
  localIndex entryBase = 0;
  elemManager.forElementSubRegions< CellElementSubRegion >( regions, [&]( localIndex const, CellElementSubRegion const & subRegion )
  {
    localIndex const subRegionSize = subRegion.size();
    localIndex const numLocs = location == FieldLocation::Node ? subRegion.numNodesPerElement() : 1;
    localIndex const perElem = numLocs * numComps;
    localIndex const firstElem = elemBase;
    localIndex const firstEntry = entryBase;
    if( location == FieldLocation::Node )
    {
      arrayView1d< globalIndex const > const nodeDof = mesh.getNodeManager().getReference< array1d< globalIndex > >( key );
      arrayView2d< localIndex const, cells::NODE_MAP_USD > const elemToNodes = subRegion.nodeList().toViewConst();
      forAll< parallelDevicePolicy<> >( subRegionSize, [=] GEOS_HOST_DEVICE ( localIndex const e )
      {
        localIndex const first = firstEntry + e * perElem;
        offsetsView[firstElem + e] = first;
        for( localIndex a = 0; a < numLocs; ++a )
        {
          globalIndex const dof = nodeDof[elemToNodes( e, a )];
          for( localIndex k = 0; k < numComps; ++k )
          {
            dofsView[first + a * numComps + k] = dof >= 0 ? dof + maskComps[k] : -1;
          }
        }
      } );
    }
    else
    {
      arrayView1d< globalIndex const > const elemDof = subRegion.getReference< array1d< globalIndex > >( key );
      forAll< parallelDevicePolicy<> >( subRegionSize, [=] GEOS_HOST_DEVICE ( localIndex const e )
      {
        localIndex const first = firstEntry + e * perElem;
        offsetsView[firstElem + e] = first;
        globalIndex const dof = elemDof[e];
        for( localIndex k = 0; k < numComps; ++k )
        {
          dofsView[first + k] = dof >= 0 ? dof + maskComps[k] : -1;
        }
      } );
    }
    elemBase += subRegionSize;
    entryBase += subRegionSize * perElem;
  } );
  forAll< parallelDevicePolicy<> >( 1, [=] GEOS_HOST_DEVICE ( localIndex const )
  {
    offsetsView[numElems] = numEntries;
  } );
}

/**
 * @brief Build the transpose of the connector -> row dof incidence, restricted to the local rows.
 */
void buildTransposeOnDevice( DeviceSparsityBlock & block,
                             globalIndex const rankOffset,
                             localIndex const numRows )
{
  GEOS_MARK_FUNCTION;
  localIndex const numConnectors = block.numConnectors;
  arrayView1d< localIndex const > const rowOffsets = block.rowOffsets.toViewConst();
  arrayView1d< globalIndex const > const rowDofs = block.rowDofs.toViewConst();

  block.transposeOffsets.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, numRows + 1 );
  block.transposeOffsets.setValues< parallelDevicePolicy<> >( 0 );
  arrayView1d< localIndex > const counts = block.transposeOffsets.toView();
  RAJA::ReduceSum< ReducePolicy< parallelDevicePolicy<> >, globalIndex > total( 0 );
  forAll< parallelDevicePolicy<> >( numConnectors, [=] GEOS_HOST_DEVICE ( localIndex const c )
  {
    globalIndex local = 0;
    for( localIndex i = rowOffsets[c]; i < rowOffsets[c + 1]; ++i )
    {
      globalIndex const row = rowDofs[i] - rankOffset;
      if( rowDofs[i] >= 0 && row >= 0 && row < numRows )
      {
        RAJA::atomicAdd< parallelDeviceAtomic >( &counts[row], localIndex( 1 ) );
        ++local;
      }
    }
    total += local;
  } );
  GEOS_ERROR_IF( total.get() > std::numeric_limits< localIndex >::max(),
                 "DofManager: too many entries for the incidence of one block of the sparsity pattern" );
  RAJA::exclusive_scan_inplace< parallelDevicePolicy<> >( RAJA::make_span( block.transposeOffsets.data(), numRows + 1 ) );

  array1d< localIndex > cursor;
  cursor.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, numRows + 1 );
  arrayView1d< localIndex > const cursorView = cursor.toView();
  arrayView1d< localIndex const > const offsets = block.transposeOffsets.toViewConst();
  forAll< parallelDevicePolicy<> >( numRows + 1, [=] GEOS_HOST_DEVICE ( localIndex const r )
  {
    cursorView[r] = offsets[r];
  } );

  block.transposeConnectors.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, LvArray::integerConversion< localIndex >( total.get() ) );
  arrayView1d< localIndex > const connectors = block.transposeConnectors.toView();
  forAll< parallelDevicePolicy<> >( numConnectors, [=] GEOS_HOST_DEVICE ( localIndex const c )
  {
    for( localIndex i = rowOffsets[c]; i < rowOffsets[c + 1]; ++i )
    {
      globalIndex const row = rowDofs[i] - rankOffset;
      if( rowDofs[i] >= 0 && row >= 0 && row < numRows )
      {
        localIndex const position = RAJA::atomicAdd< parallelDeviceAtomic >( &cursorView[row], localIndex( 1 ) );
        connectors[position] = c;
      }
    }
  } );
}

/**
 * @brief Gather the columns of a row from all the blocks into a sorted list without repeats.
 * @return the number of columns, or -1 if the list does not fit in the buffer
 */
GEOS_HOST_DEVICE inline
localIndex gatherSparsityRow( localIndex const row,
                              DeviceSparsityBlockView const * const blocks,
                              int const numBlocks,
                              globalIndex * const buffer )
{
  localIndex n = 0;
  for( int b = 0; b < numBlocks; ++b )
  {
    DeviceSparsityBlockView const & block = blocks[b];
    for( localIndex k = block.transposeOffsets[row]; k < block.transposeOffsets[row + 1]; ++k )
    {
      localIndex const connector = block.transposeConnectors[k];
      for( localIndex j = block.colOffsets[connector]; j < block.colOffsets[connector + 1]; ++j )
      {
        globalIndex const dof = block.colDofs[j];
        if( dof >= 0 )
        {
          if( n == deviceSparsityRowCapacity )
          {
            // Many raw entries repeat (a node meets several elements). Remove the repeats before giving up.
            n = LvArray::sortedArrayManipulation::makeSortedUnique( buffer, buffer + n );
            if( n == deviceSparsityRowCapacity )
            {
              return -1;
            }
          }
          buffer[n++] = dof;
        }
      }
    }
  }
  return LvArray::sortedArrayManipulation::makeSortedUnique( buffer, buffer + n );
}

/**
 * @brief Merge a sorted list and a sorted row of the side pattern.
 * @param out if not null, receives the merged entries
 * @return the number of entries of the union
 */
template< typename ROW >
GEOS_HOST_DEVICE inline
localIndex mergeSparsityRow( globalIndex const * const gathered,
                             localIndex const numGathered,
                             ROW const & extra,
                             globalIndex * const out )
{
  localIndex const numExtra = extra.size();
  localIndex i = 0;
  localIndex j = 0;
  localIndex n = 0;
  while( i < numGathered || j < numExtra )
  {
    globalIndex value;
    if( j >= numExtra || ( i < numGathered && gathered[i] <= extra[j] ) )
    {
      value = gathered[i];
      if( j < numExtra && extra[j] == value )
      {
        ++j;
      }
      ++i;
    }
    else
    {
      value = extra[j++];
    }
    if( out != nullptr )
    {
      out[n] = value;
    }
    ++n;
  }
  return n;
}

} // namespace

bool DofManager::setSparsityPatternDevice( DeviceSparsityPattern & devicePattern,
                                           std::function< void( arrayView1d< localIndex > const & ) > const & countExtra,
                                           std::function< void( SparsityPatternView< globalIndex > const & ) > const & fillExtra ) const
{
  GEOS_MARK_FUNCTION;
  GEOS_ERROR_IF( !m_reordered, "Cannot set monolithic sparsity pattern before reorderByRank() has been called." );

  localIndex const numLocalRows = numLocalDofs();
  integer const numFields = LvArray::integerConversion< integer >( m_fields.size() );
  globalIndex const rankDofOffset = rankOffset();

  // Step 1. Find which blocks are built on the device: couplings through elements between node and element fields.
  stdVector< stdVector< int > > onDevice( numFields, stdVector< int >( numFields, 0 ) );
  int numDeviceBlocks = 0;
  for( integer blockRow = 0; blockRow < numFields; ++blockRow )
  {
    for( integer blockCol = 0; blockCol < numFields; ++blockCol )
    {
      auto const coupling = m_coupling.find( { blockRow, blockCol } );
      if( coupling == m_coupling.end() || coupling->second.connector != Connector::Elem )
      {
        continue;
      }
      FieldDescription const & rowField = m_fields[blockRow];
      FieldDescription const & colField = m_fields[blockCol];
      auto const isSupportedLocation = []( FieldLocation const location )
      {
        return location == FieldLocation::Node || location == FieldLocation::Elem;
      };
      CompMask const allComponents( colField.numComponents, true );
      bool const allCoupled = colField.globallyCoupledComponents.begin() == allComponents.begin();
      bool supported = isSupportedLocation( rowField.location ) && isSupportedLocation( colField.location ) &&
                       rowField.numComponents <= maxDeviceSparsityComponents &&
                       colField.numComponents <= maxDeviceSparsityComponents &&
                       ( blockRow != blockCol || allCoupled );
      int numSupports = 0;
      forMeshSupport( coupling->second.support, *m_domain, [&]( MeshBody const &, MeshLevel const & mesh, auto const & regions )
      {
        supported = supported && hasOnlyCellSubRegions( mesh, regions );
        ++numSupports;
      } );
      if( supported && numDeviceBlocks + numSupports <= maxDeviceSparsityBlocks )
      {
        onDevice[blockRow][blockCol] = 1;
        numDeviceBlocks += numSupports;
      }
    }
  }
  if( numDeviceBlocks == 0 )
  {
    return false;
  }

  // Step 2. The side pattern, on the host: all the other blocks and the extra couplings.
  SparsityPattern< globalIndex > side;
  {
    GEOS_MARK_SCOPE( sparsitySideBlocksOnHost );
    array1d< localIndex > rowSizes( numLocalRows );
    for( integer blockRow = 0; blockRow < numFields; ++blockRow )
    {
      for( integer blockCol = 0; blockCol < numFields; ++blockCol )
      {
        if( !onDevice[blockRow][blockCol] )
        {
          countRowLengthsOneBlock( rowSizes, blockRow, blockCol );
        }
      }
    }
    if( countExtra )
    {
      countExtra( rowSizes.toView() );
    }
    side.resizeFromRowCapacities< parallelHostPolicy >( numLocalRows, numGlobalDofs(), rowSizes.data() );
    for( integer blockRow = 0; blockRow < numFields; ++blockRow )
    {
      for( integer blockCol = 0; blockCol < numFields; ++blockCol )
      {
        if( !onDevice[blockRow][blockCol] )
        {
          setSparsityPatternOneBlock( side.toView(), blockRow, blockCol );
        }
      }
    }
    if( fillExtra )
    {
      fillExtra( side.toView() );
    }
    side.compress();
  }

  // Step 3. The incidence of the device blocks, with their transposes.
  stdVector< DeviceSparsityBlock > blocks;
  blocks.reserve( numDeviceBlocks );
  for( integer blockRow = 0; blockRow < numFields; ++blockRow )
  {
    for( integer blockCol = 0; blockCol < numFields; ++blockCol )
    {
      if( !onDevice[blockRow][blockCol] )
      {
        continue;
      }
      FieldDescription const & rowField = m_fields[blockRow];
      FieldDescription const & colField = m_fields[blockCol];
      stdVector< integer > rowComps;
      for( integer const c : rowField.globallyCoupledComponents )
      {
        rowComps.push_back( c );
      }
      stdVector< integer > colComps( colField.numComponents );
      std::iota( colComps.begin(), colComps.end(), 0 );
      forMeshSupport( m_coupling.at( { blockRow, blockCol } ).support, *m_domain,
                      [&]( MeshBody const &, MeshLevel const & mesh, auto const & regions )
      {
        GEOS_MARK_SCOPE( sparsityIncidenceOnDevice );
        blocks.emplace_back();
        DeviceSparsityBlock & block = blocks.back();
        localIndex numColConnectors = 0;
        buildIncidenceOnDevice( mesh, regions, rowField.location, rowField.key, rowComps,
                                block.rowOffsets, block.rowDofs, block.numConnectors );
        buildIncidenceOnDevice( mesh, regions, colField.location, colField.key, colComps,
                                block.colOffsets, block.colDofs, numColConnectors );
        GEOS_ERROR_IF_NE( block.numConnectors, numColConnectors );
        buildTransposeOnDevice( block, rankDofOffset, numLocalRows );
      } );
    }
  }

  // Step 4. Gather, sort and merge the columns of every row, twice: first to size the rows, then to fill them.
  {
    GEOS_MARK_SCOPE( sparsityRowsOnDevice );
    int const numBlocks = LvArray::integerConversion< int >( blocks.size() );
    DeviceSparsityBlockView blockViews[maxDeviceSparsityBlocks];
    for( int b = 0; b < numBlocks; ++b )
    {
      blockViews[b] = DeviceSparsityBlockView{ blocks[b].colOffsets.toViewConst(),
                                               blocks[b].colDofs.toViewConst(),
                                               blocks[b].transposeOffsets.toViewConst(),
                                               blocks[b].transposeConnectors.toViewConst() };
    }
    side.move( parallelDeviceMemorySpace, false );
    auto const sideView = side.toViewConst();

    array1d< localIndex > offsets;
    offsets.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, numLocalRows + 1 );
    arrayView1d< localIndex > const offsetsView = offsets.toView();
    RAJA::ReduceSum< ReducePolicy< parallelDevicePolicy<> >, localIndex > overflow( 0 );
    RAJA::ReduceSum< ReducePolicy< parallelDevicePolicy<> >, globalIndex > total( 0 );
    forAll< parallelDevicePolicy<> >( numLocalRows + 1, [=] GEOS_HOST_DEVICE ( localIndex const row )
    {
      if( row == numLocalRows )
      {
        offsetsView[row] = 0;
        return;
      }
      globalIndex buffer[deviceSparsityRowCapacity];
      localIndex const numGathered = gatherSparsityRow( row, blockViews, numBlocks, buffer );
      if( numGathered < 0 )
      {
        overflow += 1;
        offsetsView[row] = 0;
        return;
      }
      localIndex const size = mergeSparsityRow( buffer, numGathered, sideView.getColumns( row ), nullptr );
      offsetsView[row] = size;
      total += size;
    } );
    if( overflow.get() > 0 )
    {
      GEOS_LOG_RANK( GEOS_FMT( "DofManager: {} rows need more than {} entries. The host builds the sparsity pattern.",
                               overflow.get(), deviceSparsityRowCapacity ) );
      return false;
    }
    GEOS_ERROR_IF( total.get() > std::numeric_limits< localIndex >::max(),
                   "DofManager: too many entries in the sparsity pattern of this rank for a 32-bit local index" );
    RAJA::exclusive_scan_inplace< parallelDevicePolicy<> >( RAJA::make_span( offsets.data(), numLocalRows + 1 ) );

    array1d< globalIndex > columns;
    columns.resizeWithoutInitializationOrDestruction( parallelDeviceMemorySpace, LvArray::integerConversion< localIndex >( total.get() ) );
    arrayView1d< globalIndex > const columnsView = columns.toView();
    forAll< parallelDevicePolicy<> >( numLocalRows, [=] GEOS_HOST_DEVICE ( localIndex const row )
    {
      globalIndex buffer[deviceSparsityRowCapacity];
      localIndex const numGathered = gatherSparsityRow( row, blockViews, numBlocks, buffer );
      mergeSparsityRow( buffer, numGathered, sideView.getColumns( row ), columnsView.data() + offsetsView[row] );
    } );

    devicePattern.offsets = std::move( offsets );
    devicePattern.columns = std::move( columns );
    devicePattern.numColumns = numGlobalDofs();
  }
  return true;
}

namespace
{

template< typename FIELD_OP, typename POLICY, typename FIELD_VIEW >
void vectorToFieldKernel( ObjectManagerBase & GEOS_UNUSED_PARAM( manager ),
                          arrayView1d< real64 const > const & localVector,
                          FIELD_VIEW const & field,
                          arrayView1d< globalIndex const > const & dofNumber,
                          arrayView1d< integer const > const & ghostRank,
                          real64 const scalingFactor,
                          localIndex const dofOffset,
                          DofManager::CompMask const mask )
{
  forAll< POLICY >( dofNumber.size(), [=] GEOS_HOST_DEVICE ( localIndex const i )
  {
    if( ghostRank[i] < 0 && dofNumber[i] >= 0 )
    {
      localIndex const lid = dofNumber[i] - dofOffset;
      GEOS_ASSERT_GE( lid, 0 );

      integer fieldComp = 0;
      for( integer const vecComp : mask )
      {
        FIELD_OP::template SpecifyFieldValue<>( field,
                                                i,
                                                fieldComp++,
                                                scalingFactor * localVector[lid + vecComp] );
      }
    }
  } );
}

template< typename FIELD_OP, typename POLICY, typename FIELD_VIEW >
void vectorToFieldKernel( ObjectManagerBase & manager,
                          arrayView1d< real64 const > const & localVector,
                          FIELD_VIEW const & field,
                          arrayView1d< globalIndex const > const & dofNumber,
                          arrayView1d< integer const > const & ghostRank,
                          string const & scalingFactorName,
                          localIndex const dofOffset,
                          DofManager::CompMask const mask )
{
  arrayView1d< real64 const > const & scalingFactor = manager.getReference< array1d< real64 > >( scalingFactorName );

  forAll< POLICY >( dofNumber.size(), [=] GEOS_HOST_DEVICE ( localIndex const i )
  {
    if( ghostRank[i] < 0 && dofNumber[i] >= 0 )
    {
      localIndex const lid = dofNumber[i] - dofOffset;
      GEOS_ASSERT_GE( lid, 0 );

      integer fieldComp = 0;
      for( integer const vecComp : mask )
      {
        FIELD_OP::template SpecifyFieldValue<>( field,
                                                i,
                                                fieldComp++,
                                                scalingFactor[i] * localVector[lid + vecComp] );
      }
    }
  } );
}

template< typename FIELD_OP, typename POLICY, typename SCALING_FACTOR_TYPE >
void vectorToFieldImpl( arrayView1d< real64 const > const & localVector,
                        ObjectManagerBase & manager,
                        string const & dofKey,
                        string const & fieldName,
                        SCALING_FACTOR_TYPE const & scalingFactor,
                        localIndex const dofOffset,
                        DofManager::CompMask const mask )
{
  arrayView1d< globalIndex const > const dofNumber = manager.getReference< array1d< globalIndex > >( dofKey );
  arrayView1d< integer const > const ghostRank = manager.ghostRank();

  WrapperBase & wrapper = manager.getWrapperBase( fieldName );

  // Restrict primary solution fields to 1-2D real arrays,
  // because applying component index is not well defined for 3D and higher
  using FieldTypes = types::ListofTypeList< types::ArrayTypes< types::RealTypes, types::DimsUpTo< 2 > > >;
  types::dispatch( FieldTypes{}, [&]( auto tupleOfTypes )
  {
    using ArrayType = camp::first< decltype( tupleOfTypes ) >;
    Wrapper< ArrayType > & wrapperT = Wrapper< ArrayType >::cast( wrapper );
    vectorToFieldKernel< FIELD_OP, POLICY >( manager,
                                             localVector,
                                             wrapperT.reference().toView(),
                                             dofNumber,
                                             ghostRank,
                                             scalingFactor,
                                             dofOffset,
                                             mask );
  }, wrapper );
}

template< typename FIELD_OP, typename POLICY, typename FIELD_VIEW >
void fieldToVectorKernel( arrayView1d< real64 > const & localVector,
                          FIELD_VIEW const & field,
                          arrayView1d< globalIndex const > const & dofNumber,
                          arrayView1d< integer const > const & ghostRank,
                          real64 const GEOS_UNUSED_PARAM( scalingFactor ),
                          localIndex const dofOffset,
                          DofManager::CompMask const mask )
{
  forAll< POLICY >( dofNumber.size(), [=] GEOS_HOST_DEVICE ( localIndex const i )
  {
    if( ghostRank[i] < 0 && dofNumber[i] >= 0 )
    {
      localIndex const lid = dofNumber[i] - dofOffset;
      GEOS_ASSERT_GE( lid, 0 );

      integer fieldComp = 0;
      for( integer const vecComp : mask )
      {
        FIELD_OP::template readFieldValue<>( field,
                                             i,
                                             fieldComp++,
                                             localVector[lid + vecComp] );
      }
    }
  } );
}

template< typename FIELD_OP, typename POLICY, typename SCALING_FACTOR_TYPE >
void fieldToVectorImpl( arrayView1d< real64 > const & localVector,
                        ObjectManagerBase const & manager,
                        string const & dofKey,
                        string const & fieldName,
                        SCALING_FACTOR_TYPE const & scalingFactor,
                        localIndex const dofOffset,
                        DofManager::CompMask const mask )
{
  arrayView1d< globalIndex const > const & dofNumber = manager.getReference< array1d< globalIndex > >( dofKey );
  arrayView1d< integer const > const & ghostRank = manager.ghostRank();

  WrapperBase const & wrapper = manager.getWrapperBase( fieldName );

  // Restrict primary solution fields to 1-2D real arrays,
  // because applying component index is not well defined for 3D and higher
  using FieldTypes = types::ListofTypeList< types::ArrayTypes< types::RealTypes, types::DimsUpTo< 2 > > >;
  types::dispatch( FieldTypes{}, [&]( auto tupleOfTypes )
  {
    using ArrayType = camp::first< decltype( tupleOfTypes ) >;
    Wrapper< ArrayType > const & wrapperT = Wrapper< ArrayType >::cast( wrapper );
    fieldToVectorKernel< FIELD_OP, POLICY >( localVector,
                                             wrapperT.reference(),
                                             dofNumber,
                                             ghostRank,
                                             scalingFactor,
                                             dofOffset,
                                             mask );
  }, wrapper );
}

} // namespace

template< typename FIELD_OP, typename POLICY, typename SCALING_FACTOR_TYPE >
void DofManager::vectorToField( arrayView1d< real64 const > const & localVector,
                                string const & srcFieldName,
                                string const & dstFieldName,
                                SCALING_FACTOR_TYPE const & scalingFactor,
                                CompMask mask ) const
{
  FieldDescription const & field = m_fields[getFieldIndex( srcFieldName )];
  mask.setNumComp( field.numComponents );

  forMeshSupport( field.support, *m_domain, [&]( MeshBody const &, MeshLevel & mesh, auto const & regions )
  {
    if( field.location == FieldLocation::Elem )
    {
      mesh.getElemManager().forElementSubRegions( regions, [&]( localIndex const,
                                                                ElementSubRegionBase & subRegion )
      {
        vectorToFieldImpl< FIELD_OP, POLICY >( localVector,
                                               subRegion,
                                               field.key,
                                               dstFieldName,
                                               scalingFactor,
                                               rankOffset(),
                                               mask );
      } );
    }
    else
    {
      vectorToFieldImpl< FIELD_OP, POLICY >( localVector,
                                             getObjectManager( field.location, mesh ),
                                             field.key,
                                             dstFieldName,
                                             scalingFactor,
                                             rankOffset(),
                                             mask );
    }
  } );
}

void DofManager::copyVectorToField( arrayView1d< real64 const > const & localVector,
                                    string const & srcFieldName,
                                    string const & dstFieldName,
                                    real64 const scalingFactor,
                                    CompMask const mask ) const
{
  vectorToField< FieldSpecificationEqual, parallelDevicePolicy<> >( localVector,
                                                                    srcFieldName,
                                                                    dstFieldName,
                                                                    scalingFactor,
                                                                    mask );
}

template< typename SCALING_FACTOR_TYPE >
void DofManager::addVectorToField( arrayView1d< real64 const > const & localVector,
                                   string const & srcFieldName,
                                   string const & dstFieldName,
                                   SCALING_FACTOR_TYPE const & scalingFactor,
                                   CompMask const mask ) const
{
  vectorToField< FieldSpecificationAdd, parallelDevicePolicy<> >( localVector,
                                                                  srcFieldName,
                                                                  dstFieldName,
                                                                  scalingFactor,
                                                                  mask );
}
template void DofManager::addVectorToField< real64 >( arrayView1d< real64 const > const & localVector,
                                                      string const & srcFieldName,
                                                      string const & dstFieldName,
                                                      real64 const & scalingFactor,
                                                      CompMask const mask ) const;
template void DofManager::addVectorToField< char const * >( arrayView1d< real64 const > const & localVector,
                                                            string const & srcFieldName,
                                                            string const & dstFieldName,
                                                            char const * const & scalingFactor,
                                                            CompMask const mask ) const;

template< typename FIELD_OP, typename POLICY >
void DofManager::fieldToVector( arrayView1d< real64 > const & localVector,
                                string const & srcFieldName,
                                string const & dstFieldName,
                                real64 const scalingFactor,
                                CompMask mask ) const
{
  FieldDescription const & field = m_fields[getFieldIndex( srcFieldName )];
  mask.setNumComp( field.numComponents );

  forMeshSupport( field.support, *m_domain, [&]( MeshBody const &, MeshLevel & mesh, auto const & regions )
  {
    if( field.location == FieldLocation::Elem )
    {
      mesh.getElemManager().forElementSubRegions( regions, [&]( localIndex const,
                                                                ElementSubRegionBase const & subRegion )
      {
        fieldToVectorImpl< FIELD_OP, POLICY >( localVector,
                                               subRegion,
                                               field.key,
                                               dstFieldName,
                                               scalingFactor,
                                               rankOffset(),
                                               mask );
      } );
    }
    else
    {
      fieldToVectorImpl< FIELD_OP, POLICY >( localVector,
                                             getObjectManager( field.location, mesh ),
                                             field.key,
                                             dstFieldName,
                                             scalingFactor,
                                             rankOffset(),
                                             mask );
    }
  } );
}

void DofManager::copyFieldToVector( arrayView1d< real64 > const & localVector,
                                    string const & srcFieldName,
                                    string const & dstFieldName,
                                    real64 const scalingFactor,
                                    CompMask const mask ) const
{
  fieldToVector< FieldSpecificationEqual, parallelDevicePolicy<> >( localVector,
                                                                    srcFieldName,
                                                                    dstFieldName,
                                                                    scalingFactor,
                                                                    mask );
}

void DofManager::addFieldToVector( arrayView1d< real64 > const & localVector,
                                   string const & srcFieldName,
                                   string const & dstFieldName,
                                   real64 const scalingFactor,
                                   CompMask const mask ) const
{
  fieldToVector< FieldSpecificationAdd, parallelDevicePolicy<> >( localVector,
                                                                  srcFieldName,
                                                                  dstFieldName,
                                                                  scalingFactor,
                                                                  mask );
}

void DofManager::reorderByRank()
{
  GEOS_LAI_ASSERT( !m_reordered );

  stdMap< string, array1d< localIndex > > permutations;

  // First loop: compute the local permutation
  for( FieldDescription & field : m_fields )
  {
    // compute local permutation of dofs, if needed
    permutations.insert( {field.name, computePermutation( field ) } );
  }

  // Second loop: compute the dof number array
  for( FieldDescription & field : m_fields )
  {
    // compute field dimensions (local dofs, global dofs, etc)
    computeFieldDimensions( static_cast< integer >( getFieldIndex( field.name ) ) );
    // allocate and fill index array
    createIndexArray( field, permutations.at( field.name ).toViewConst() );
  }

  // update field offsets to account for renumbering
  globalIndex dofOffset = rankOffset();
  for( FieldDescription & field : m_fields )
  {
    field.globalOffset = dofOffset;
    dofOffset += field.numLocalDof;
  }

  // This is a map with a key that is the pair of strings specifying the
  // (MeshBody name, MeshLevel name), and a value that is another map with a
  // key that indicates the name of the object that contains the field to be
  // synced, and a value that contans the name of the field to be synced.
  stdMap< std::pair< string, string >, FieldIdentifiers > fieldsToBeSync;

  // adjust index arrays for owned locations
  for( FieldDescription const & field : m_fields )
  {
    globalIndex const adjustment = field.globalOffset - field.rankOffset;

    forMeshSupport( field.support, *m_domain, [&]( MeshBody const & body, MeshLevel & mesh, auto const & regions )
    {
      LocationSwitch( field.location, [&]( auto const loc )
      {
        FieldLocation constexpr LOC = decltype(loc)::value;
        using ArrayHelper = ArrayHelper< globalIndex, LOC >;

        typename ArrayHelper::Accessor indexArray = ArrayHelper::get( mesh, field.key );

        forMeshLocation< LOC, false, parallelHostPolicy >( mesh, regions, [&]( auto const locIdx )
        {
          ArrayHelper::reference( indexArray, locIdx ) += adjustment;
        } );

        if( field.location == FieldLocation::Elem )
        {
          fieldsToBeSync.get_inserted( { body.getName(), mesh.getName() } ).
            addElementFields( {field.key}, regions );

        }
        else
        {
          fieldsToBeSync.get_inserted( { body.getName(), mesh.getName() } ).
            addFields( field.location, {field.key} );
        }

      } );
    } );
  }

  for( auto const & meshFieldPair : fieldsToBeSync )
  {
    MeshLevel & mesh = m_domain->getMeshBody( meshFieldPair.first.first ).getMeshLevel( meshFieldPair.first.second );
    CommunicationTools::getInstance().synchronizeFields( meshFieldPair.second, mesh, m_domain->getNeighbors(), false );
  }

  m_reordered = true;
}

stdVector< DofManager::SubComponent >
DofManager::filterDofs( stdVector< SubComponent > const & excluded ) const
{
  stdVector< DofManager::SubComponent > result;
  for( const auto & field : m_fields )
  {
    auto const it = std::find_if( excluded.begin(), excluded.end(),
                                  [&]( SubComponent const & sc ) { return sc.fieldName == field.name; } );
    CompMask const includedComp = ( it != excluded.end() ) ? ~it->mask : ~CompMask( field.numComponents );
    if( !includedComp.empty() )
    {
      result.push_back( { field.name, includedComp } );
    }
  }

  return result;
}

void DofManager::setupFrom( DofManager const & source,
                            stdVector< SubComponent > const & selection )
{
  clear();
  m_domain = source.m_domain;
  for( FieldDescription const & field : source.m_fields )
  {
    auto const it = std::find_if( selection.begin(), selection.end(),
                                  [&]( SubComponent const & sc ) { return sc.fieldName == field.name; } );
    if( it != selection.end() )
    {
      SubComponent const & sc = *it;
      GEOS_ASSERT_GE( field.numComponents, sc.mask.size() );
      addField( field.name, field.location, sc.mask.size(), field.support );
    }
  }
  for( auto const & entry : source.m_coupling )
  {
    string const & rowFieldName = source.m_fields[entry.first.first].name;
    string const & colFieldName = source.m_fields[entry.first.second].name;
    if( fieldExists( rowFieldName ) && fieldExists( colFieldName ) )
    {
      integer const rowFieldIndex = getFieldIndex( rowFieldName );
      integer const colFieldIndex = getFieldIndex( colFieldName );
      m_coupling.insert( { {rowFieldIndex, colFieldIndex}, entry.second } );
    }
  }
  reorderByRank();
}

template< typename MATRIX >
void DofManager::makeRestrictor( stdVector< SubComponent > const & selection,
                                 MPI_Comm const & comm,
                                 bool const transpose,
                                 MATRIX & restrictor ) const
{
  GEOS_ERROR_IF( !m_reordered, "Cannot make restrictors before reorderByRank() has been called." );

  // 1. Populate selected fields and compute some basic dimensions
  stdVector< FieldDescription > fieldsSelected( selection.size() );

  for( std::size_t k = 0; k < fieldsSelected.size(); ++k )
  {
    SubComponent const & dof = selection[k];
    FieldDescription const & fieldOld = m_fields[getFieldIndex( dof.fieldName )];
    FieldDescription & fieldNew = fieldsSelected[k];

    fieldNew.name = selection[k].fieldName;
    fieldNew.numComponents = dof.mask.size();
    fieldNew.numLocalDof = fieldOld.numLocalDof / fieldOld.numComponents * fieldNew.numComponents;
    fieldNew.numGlobalDof = fieldOld.numGlobalDof / fieldOld.numComponents * fieldNew.numComponents;
    fieldNew.rankOffset = fieldOld.rankOffset / fieldOld.numComponents * fieldNew.numComponents;
  }

  // 2. Compute remaining offsets (we mostly just need globalOffset, but it depends on others)

  globalIndex blockOffset = 0;
  for( auto & field : fieldsSelected )
  {
    field.blockOffset = blockOffset;
    blockOffset += field.numGlobalDof;
  }

  globalIndex globalOffset = std::accumulate( fieldsSelected.begin(), fieldsSelected.end(), globalIndex{},
                                              []( localIndex const n, FieldDescription const & f )
  { return n + f.rankOffset; } );

  for( auto & field : fieldsSelected )
  {
    field.globalOffset = globalOffset;
    globalOffset += field.numLocalDof;
  }

  // 3. Build the restrictor field by field

  localIndex const numLocalDofSelected = std::accumulate( fieldsSelected.begin(), fieldsSelected.end(), localIndex{},
                                                          []( localIndex const n, FieldDescription const & f )
  { return n + f.numLocalDof; } );

  localIndex const rowSize = transpose ? numLocalDofs() : numLocalDofSelected;
  localIndex const colSize = transpose ? numLocalDofSelected : numLocalDofs();

  restrictor.createWithLocalSize( rowSize, colSize, 1, comm );
  restrictor.open();

  array1d< globalIndex > rows;
  array1d< globalIndex > cols;
  array1d< real64 > vals;

  for( std::size_t k = 0; k < fieldsSelected.size(); ++k )
  {
    FieldDescription const & fieldNew = fieldsSelected[k];
    FieldDescription const & fieldOld = m_fields[getFieldIndex( fieldNew.name )];

    CompMask const mask = selection[k].mask;
    localIndex const numLocalNodes = fieldNew.numLocalDof / fieldNew.numComponents;

    rows.resize( fieldNew.numLocalDof );
    cols.resize( fieldNew.numLocalDof );
    vals.resize( fieldNew.numLocalDof );
    vals.setValues< parallelHostPolicy >( 1.0 );

    forAll< parallelHostPolicy >( numLocalNodes, [&fieldNew, &fieldOld, mask, transpose,
                                                  rows = rows.toView(),
                                                  cols = cols.toView()]( localIndex const i )
    {
      integer newComp = 0;
      for( integer const oldComp : mask )
      {
        globalIndex row = fieldNew.globalOffset + i * fieldNew.numComponents + newComp;
        globalIndex col = fieldOld.globalOffset + i * fieldOld.numComponents + oldComp;
        if( transpose )
        {
          std::swap( row, col );
        }

        rows[ i * fieldNew.numComponents + newComp ] = row;
        cols[ i * fieldNew.numComponents + newComp ] = col;
        ++newComp;
      }
    } );

    restrictor.insert( rows.toViewConst(),
                       cols.toViewConst(),
                       vals.toViewConst() );
  }
  restrictor.close();
}


void DofManager::printFieldInfo( std::ostream & os ) const
{
  if( MpiWrapper::commRank( MPI_COMM_GEOS ) == 0 )
  {
    integer const numFields = LvArray::integerConversion< integer >( m_fields.size() );

    TableLayout const fieldLayout( "The summary of declared fields and coupling",
                                   {" ", "name", "comp", "N global DOF"} );
    TableData fieldData;
    for( integer i = 0; i < numFields; ++i )
    {
      FieldDescription const & f = m_fields[i];
      fieldData.addRow( i, f.name, f.numComponents, f.numGlobalDof );
    }
    TableTextFormatter const logFormatter( fieldLayout );
    GEOS_LOG_RANK_0( logFormatter.toString( fieldData ) );

    os << std::endl << "Connectivity:" << std::endl;
    for( integer i = 0; i < numFields; ++i )
    {
      for( integer j = 0; j < numFields; ++j )
      {
        if( m_coupling.count( {i, j} ) == 0 )
        {
          continue;
        }
        switch( m_coupling.at( {i, j} ).connector )
        {
          case Connector::Elem:
          {
            os << " E ";
            break;
          }
          case Connector::Face:
          {
            os << " F ";
            break;
          }
          case Connector::Edge:
          {
            os << " G ";
            break;
          }
          case Connector::Node:
          {
            os << " N ";
            break;
          }
          case Connector::None:
          {
            os << "   ";
            break;
          }
          case Connector::Stencil:
          {
            os << " S ";
            break;
          }
          default:
          {
            GEOS_ERROR( GEOS_FMT( "Invalid connector type: {}",
                                  static_cast< int >( m_coupling.at( {i, j} ).connector ) ) );
          }
        }
        if( j < numFields - 1 )
        {
          os << "|";
        }
      }
      os << std::endl;
      if( i < numFields - 1 )
      {
        for( integer j = 0; j < numFields - 1; ++j )
        {
          os << "---|";
        }
        os << "---";
      }
      os << std::endl;
    }
  }
}

#define MAKE_DOFMANAGER_METHOD_INST( LAI ) \
  template void DofManager::makeRestrictor( stdVector< SubComponent > const & selection, \
                                            MPI_Comm const & comm, \
                                            bool const transpose, \
                                            LAI::ParallelMatrix & restrictor ) const;

#ifdef GEOS_USE_TRILINOS
MAKE_DOFMANAGER_METHOD_INST( TrilinosInterface )
#endif

#ifdef GEOS_USE_HYPRE
MAKE_DOFMANAGER_METHOD_INST( HypreInterface )
#endif

#ifdef GEOS_USE_PETSC
MAKE_DOFMANAGER_METHOD_INST( PetscInterface )
#endif

} // namespace geos
