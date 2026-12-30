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
 * @file HydraulicApertureTable.cpp
 */

#include "HydraulicApertureTable.hpp"
#include "functions/FunctionManager.hpp"
#include "functions/TableFunction.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{

HydraulicApertureTable::HydraulicApertureTable( string const & name,
                                                Group * const parent ):
  HydraulicApertureBase( name, parent ),
  m_apertureTable( nullptr )
{
  registerWrapper( viewKeyStruct::apertureToleranceString(), &m_apertureTolerance ).
    setApplyDefaultValue( 1.0e-9 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Value to be used to avoid floating point errors in expressions involving aperture. "
                    "For example in the case of dividing by the actual aperture (not the effective aperture "
                    "that results from the aperture function) this value may be used to avoid the 1/0 error. "
                    "Note that this value may have some physical significance in its usage, as it may be used "
                    "to smooth out highly nonlinear behavior associated with 1/0 in addition to avoiding the "
                    "1/0 error." );

  registerWrapper( viewKeyStruct::apertureTableNameString(), &m_apertureTableName ).
    setRTTypeName( rtTypes::CustomTypes::groupNameRef ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Name of the aperture table" );

  registerWrapper( viewKeyStruct::clampNegativeNormalJumpString(), &m_clampNegativeNormalJump ).
    setApplyDefaultValue( 0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Flag (0 or 1) to evaluate the aperture table at max( normal jump, 0 ). "
                    "When set, the hydraulic aperture of a fracture with a non-positive normal jump is frozen at "
                    "its value at zero jump (with a zero derivative), i.e. the closure branch of the table is ignored. "
                    "Intended for contact enforcements that regularize the normal constraint (e.g. augmented Lagrangian), "
                    "whose non-positive normal jump of a closed fracture is a numerical overlap." );
}

void HydraulicApertureTable::postInputInitialization()
{
  GEOS_THROW_IF( m_apertureTableName.empty(),
                 GEOS_FMT( "the aperture table name {} is empty", m_apertureTableName ),
                 InputError, getDataContext() );

  FunctionManager & functionManager = FunctionManager::getInstance();

  GEOS_THROW_IF( !functionManager.hasGroup( m_apertureTableName ),
                 GEOS_FMT( "the aperture table named {} could not be found", m_apertureTableName ),
                 InputError, getDataContext() );
}

void HydraulicApertureTable::allocateConstitutiveData( dataRepository::Group & parent,
                                                       localIndex const numPts )
{
  HydraulicApertureBase::allocateConstitutiveData( parent, numPts );

  // TODO this should not be here

  FunctionManager & functionManager = FunctionManager::getInstance();
  TableFunction & apertureTable = functionManager.getGroup< TableFunction >( m_apertureTableName );

  validateApertureTable( apertureTable );

  ArrayOfArraysView< real64 > coords = apertureTable.getCoordinates();
  arraySlice1d< real64 const > apertureValues = coords[0];
  array1d< real64 > & hydraulicApertureValues = apertureTable.getValues();

  localIndex const n = apertureValues.size()-1;
  real64 const slope = ( hydraulicApertureValues[n] - hydraulicApertureValues[n-1] ) / ( apertureValues[n] - apertureValues[n-1] );
  real64 const apertureTransition = ( hydraulicApertureValues[n] - slope * apertureValues[n] ) / ( 1.0 - slope );

  // if the aperture transition is larger than the last coordinates, we enlarge the table
  // this check is necessary to ensure that the coordinates are strictly increasing
  if( apertureTransition > apertureValues[apertureValues.size()-1] )
  {
    GEOS_LOG_RANK_0( GEOS_FMT ( "Adding aperture transition for table {}:", m_apertureTableName ) );
    std::ostringstream s_orig;
    for( localIndex i = 0; i < apertureValues.size(); i++ )
      s_orig << "[ " << apertureValues[i] << ", " << hydraulicApertureValues[i] << " ] ";
    GEOS_LOG_RANK_0( GEOS_FMT ( "    Original table = {}", s_orig.str()));

    coords.emplaceBack( 0, apertureTransition );
    hydraulicApertureValues.emplace_back( apertureTransition );
    // if the aperture transition is larger than 0, we keep enlarging the table
    // this check is necessary to ensure that the coordinates are strictly increasing
    if( apertureTransition > 0 )
    {
      coords.emplaceBack( 0, apertureTransition*10e9 );
      hydraulicApertureValues.emplace_back( apertureTransition*10e9 );
      apertureTable.reInitializeFunction();
    }

    std::ostringstream s_mod;
    for( localIndex i = 0; i < apertureValues.size(); i++ )
      s_mod << "[ " << apertureValues[i] << ", " << hydraulicApertureValues[i] << " ] ";
    GEOS_LOG_RANK_0( GEOS_FMT ( "    Modified table = {}", s_mod.str()));
    GEOS_LOG_RANK_0( GEOS_FMT( "WARNING: {}: aperture table {} was extended. For a normal jump above {} m, "
                               "the hydraulic aperture now follows the jump, even if the input table looks constant.",
                               getDataContext().toString(), m_apertureTableName, apertureTransition ) );
  }

  m_apertureTable = &apertureTable;
}

void HydraulicApertureTable::validateApertureTable( TableFunction const & apertureTable ) const
{
  ArrayOfArraysView< real64 const > const coords = apertureTable.getCoordinates();
  arrayView1d< real64 const > const & hydraulicApertureValues = apertureTable.getValues();

  GEOS_THROW_IF( coords.size() == 0,
                 "Empty aperture table.",
                 InputError, getDataContext() );

  GEOS_THROW_IF( coords.size() > 1,
                 "Aperture limiter table cannot be greater than a 1D table.",
                 InputError, getDataContext() );

  arraySlice1d< real64 const > apertureValues = coords[0];
  localIndex const size = apertureValues.size();

  GEOS_THROW_IF( coords( 0, size-1 ) > 0.0 || coords( 0, size-1 ) < 0.0,
                 "Invalid aperture limiter table. Last coordinate must be zero!",
                 InputError, getDataContext() );

  GEOS_THROW_IF( apertureValues.size() < 2,
                 "Invalid aperture limiter table. Must have more than two points specified",
                 InputError, getDataContext() );

  localIndex const n = apertureValues.size()-1;
  real64 const slope = ( hydraulicApertureValues[n] - hydraulicApertureValues[n-1] ) / ( apertureValues[n] - apertureValues[n-1] );

  GEOS_THROW_IF( slope >= 1.0,
                 "Invalid aperture table. The slope of the last two points >= 1 is invalid.",
                 InputError, getDataContext() );
}



HydraulicApertureTableUpdates HydraulicApertureTable::createKernelWrapper() const
{
  return HydraulicApertureTableUpdates( *m_apertureTable, m_clampNegativeNormalJump );
}

REGISTER_CATALOG_ENTRY( ConstitutiveBase, HydraulicApertureTable, string const &, Group * const )

} /* end namespace constitutive */

} /* end namespace geos */
