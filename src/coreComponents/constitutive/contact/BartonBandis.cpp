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
 * @file BartonBandis.cpp
 */


#include "BartonBandis.hpp"


namespace geos
{

namespace constitutive
{

using namespace dataRepository;

BartonBandis::BartonBandis( string const & name, Group * const parent ):
  HydraulicApertureBase( name, parent ),
  m_referenceNormalStress( 0.0 )
{
  registerWrapper( viewKeyStruct::referenceNormalStressString(), &m_referenceNormalStress ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Reference normal stress [Pa], positive. The hydraulic aperture of a closed fracture is "
                    "referenceAperture / ( 1 - 9 * normalTraction / referenceNormalStress ), the normal traction being "
                    "negative in compression." );
}

void BartonBandis::postInputInitialization()
{
  GEOS_THROW_IF( m_referenceNormalStress <= 0.0,
                 GEOS_FMT( "The provided reference stress is zero or negative. Value: {}",
                           m_referenceNormalStress ),
                 InputError, getDataContext() );

}

BartonBandisUpdates BartonBandis::createKernelWrapper() const
{
  return KernelWrapper( m_aperture0, m_referenceNormalStress );
}

REGISTER_CATALOG_ENTRY( ConstitutiveBase, BartonBandis, string const &, Group * const )

} /* namespace constitutive */

} /* namespace geos */
