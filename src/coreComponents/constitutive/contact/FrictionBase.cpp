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
 * @file FrictionBase.cpp
 */

#include "FrictionBase.hpp"
#include "functions/FunctionManager.hpp"
#include "functions/TableFunction.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{

FrictionBase::FrictionBase( string const & name,
                            Group * const parent ):
  ConstitutiveBase( name, parent )
{
  registerWrapper( viewKeyStruct::displacementJumpThresholdString(), &m_displacementJumpThreshold ).
    setApplyDefaultValue( std::numeric_limits< real64 >::epsilon() ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Threshold on the normal displacement jump [m] used to decide whether a fracture element is open, "
                    "in the fracture state update of SolidMechanicsEmbeddedFractures. The Coulomb and rate-and-state laws "
                    "declare an element open when its normal jump exceeds -displacementJumpThreshold, the frictionless "
                    "law when it exceeds +displacementJumpThreshold." );
}

FrictionBaseUpdates FrictionBase::createKernelWrapper() const
{
  return FrictionBaseUpdates( m_displacementJumpThreshold );
}

} /* end namespace constitutive */

} /* end namespace geos */
