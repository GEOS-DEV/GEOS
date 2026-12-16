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
 * @file ParallelPlatesPermeability.cpp
 */

#include "ParallelPlatesPermeability.hpp"

#include "constitutive/permeability/PermeabilityFields.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{


ParallelPlatesPermeability::ParallelPlatesPermeability( string const & name, Group * const parent ):
  PermeabilityBase( name, parent ),
  m_updateTransversalComponent( true )
{
  registerWrapper( viewKeyStruct::transversalPermeabilityString(), &m_transversalPermeability ).
    setApplyDefaultValue( -1 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setSizedFromParent( 0 ).
    setDescription( "Permeability normal to the fracture plane [m^2], used in the fracture-matrix connections and kept "
                    "constant. If not specified, this component is updated like the in-plane ones, as hydraulic aperture^2 / 12." );

  registerField< fields::permeability::dPerm_dDispJump >( &m_dPerm_dDispJump );
}

void ParallelPlatesPermeability::allocateConstitutiveData( Group & parent,
                                                           localIndex const numPts )
{
  // NOTE: enforcing 1 quadrature point
  m_dPerm_dDispJump.resize( 0, 1, 3, 3 );

  PermeabilityBase::allocateConstitutiveData( parent, numPts );
}

void ParallelPlatesPermeability::postInputInitialization()
{
  PermeabilityBase::postInputInitialization();

  if( m_transversalPermeability > -1 )
  {
    m_updateTransversalComponent = false;
  }
}

void ParallelPlatesPermeability::initializeState() const
{
  localIndex const numE = m_permeability.size( 0 );
  integer constexpr numQuad = 1; // NOTE: enforcing 1 quadrature point

  auto permView = m_permeability.toView();

  real64 const transversalPerm = m_transversalPermeability;

  forAll< parallelDevicePolicy<> >( numE, [=] GEOS_HOST_DEVICE ( localIndex const ei )
  {
    for( localIndex q = 0; q < numQuad; ++q )
    {
      permView[ei][q][2] = transversalPerm;
    }
  } );
}

REGISTER_CATALOG_ENTRY( ConstitutiveBase, ParallelPlatesPermeability, string const &, Group * const )

}
} /* namespace geos */
