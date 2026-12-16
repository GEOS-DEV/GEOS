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
 * @file SlipDependentPermeability.cpp
 */

#include "SlipDependentPermeability.hpp"
#include "constitutive/permeability/PermeabilityFields.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{


SlipDependentPermeability::SlipDependentPermeability( string const & name, Group * const parent ):
  PermeabilityBase( name, parent )
{
  registerWrapper( viewKeyStruct::shearDispThresholdString(), &m_shearDispThreshold ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Shear displacement threshold s_t [m]. The permeability is initialPermeability * "
                    "( 1 + ( maxPermMultiplier - 1 ) * tanh( 3 * s / s_t ) ), with s the norm of the tangential "
                    "displacement jump, so the multiplier reaches 99.5% of its maximum increase at s = s_t." );

  registerWrapper( viewKeyStruct::maxPermMultiplierString(), &m_maxPermMultiplier ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Maximum permeability multiplier [-], reached for large slip." );

  registerWrapper( viewKeyStruct::initialPermeabilityString(), &m_initialPermeability ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Fracture permeability at zero slip [m^2], three components." );

  registerField< fields::permeability::dPerm_dDispJump >( &m_dPerm_dDispJump );
}

void SlipDependentPermeability::allocateConstitutiveData( Group & parent,
                                                          localIndex const numPts )
{
  // NOTE: enforcing 1 quadrature point
  m_dPerm_dDispJump.resize( 0, 1, 3, 3 );

  PermeabilityBase::allocateConstitutiveData( parent, numPts );
}

REGISTER_CATALOG_ENTRY( ConstitutiveBase, SlipDependentPermeability, string const &, Group * const )

} /* namespace constitutive */
} /* namespace geos */
