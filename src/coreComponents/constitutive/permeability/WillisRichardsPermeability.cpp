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
 * @file WillisRichardsPermeability.cpp
 */

#include "WillisRichardsPermeability.hpp"
#include "constitutive/permeability/PermeabilityFields.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{


WillisRichardsPermeability::WillisRichardsPermeability( string const & name, Group * const parent ):
  PermeabilityBase( name, parent )
{
  registerWrapper( viewKeyStruct::maxFracApertureString(), &m_maxFracAperture ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Hydraulic aperture at zero normal stress and zero slip [m]. The aperture is ( maxFracAperture + "
                    "dilationCoefficient * s ) / ( 1 + 9 * sigma_n / refClosureStress ), with s the norm of the tangential "
                    "displacement jump and sigma_n = -t_n, t_n being the normal traction, negative in compression. "
                    "The permeability is aperture^2 / 12." );

  registerWrapper( viewKeyStruct::dilationCoefficientString(), &m_dilationCoefficient ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Dilation coefficient [-], the tangent of the dilation angle: aperture increase per unit slip." );

  registerWrapper( viewKeyStruct::refClosureStressString(), &m_refClosureStress ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Reference closure stress [Pa]: the normal stress at which the aperture is reduced by 90%." );

  registerField< fields::permeability::dPerm_dDispJump >( &m_dPerm_dDispJump );
  registerField< fields::permeability::dPerm_dTraction >( &m_dPerm_dTraction );
}

void WillisRichardsPermeability::allocateConstitutiveData( Group & parent,
                                                           localIndex const numPts )
{
  // NOTE: enforcing 1 quadrature point
  m_dPerm_dDispJump.resize( 0, 1, 3, 3 );
  m_dPerm_dTraction.resize( 0, 1, 3, 3 );

  PermeabilityBase::allocateConstitutiveData( parent, numPts );
}

REGISTER_CATALOG_ENTRY( ConstitutiveBase, WillisRichardsPermeability, string const &, Group * const )

} /* namespace constitutive */
} /* namespace geos */
