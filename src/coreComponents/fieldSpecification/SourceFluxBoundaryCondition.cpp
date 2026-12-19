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

/*
 * SourceFluxBoundaryCondition.cpp
 *
 */

#include "SourceFluxBoundaryCondition.hpp"

namespace geos
{
using namespace dataRepository;

SourceFluxBoundaryCondition::SourceFluxBoundaryCondition( string const & name, Group * const parent ):
  FieldSpecification( name, parent ),
  m_injectionTemperature( -1.0 )
{
  registerWrapper( viewKeyStruct::injectionTemperatureString(), &m_injectionTemperature ).
    setApplyDefaultValue( -1.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( GEOS_FMT( "Temperature of the injected stream [K], used by the thermal flow solvers (single-phase and compositional). "
                              "When it is set, each cell where this {} injects receives, in its energy balance, the enthalpy "
                              "of the injected fluid (for compositional flow, of the injected component) at the cell pressure "
                              "and this temperature. Production (a positive "
                              "rate) is not affected. When it is not set, the injected mass carries no energy.",
                              catalogName() ) );

  getWrapper< string >( FieldSpecification::viewKeyStruct::fieldNameString() ).
    setInputFlag( InputFlags::FALSE );
  setFieldName( catalogName() );

  getWrapper< string >( FieldSpecification::viewKeyStruct::functionNameString() ).
    setDescription( GEOS_FMT( "Name of a function that specifies the variation of the production rate variations of this {}."
                              "Multiplied by {}. If no function is provided, a constant value of 1 is used."
                              "The produced fluid rate unit is in kg by default, or in mole if the flow solver uses moles.",
                              catalogName(),
                              FieldSpecification::viewKeyStruct::scaleString() ) );

  getWrapper< real64 >( FieldSpecification::viewKeyStruct::scaleString() ).
    setDescription( GEOS_FMT( "Multiplier of the {0} value. If no {0} is provided, this value is used directly.",
                              FieldSpecification::viewKeyStruct::functionNameString() ) );
}

REGISTER_CATALOG_ENTRY( FieldSpecification, SourceFluxBoundaryCondition, string const &, Group * const )

} /* namespace geos */
