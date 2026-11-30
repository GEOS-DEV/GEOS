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
 * @file BiotPorosity.cpp
 */

#include "BiotPorosity.hpp"
#include "PorosityFields.hpp"
#include "constitutive/solid/SolidBase.hpp"
#include "common/MpiWrapper.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{


BiotPorosity::BiotPorosity( string const & name, Group * const parent ):
  PorosityBase( name, parent )
{
  registerWrapper( viewKeyStruct::defaultGrainBulkModulusString(), &m_defaultGrainBulkModulus ).
    setInputFlag( InputFlags::REQUIRED ).
    setApplyDefaultValue( -1.0 ).
    setDescription( "Grain bulk modulus" );

  registerWrapper( viewKeyStruct::defaultThermalExpansionCoefficientString(), &m_defaultThermalExpansionCoefficient ).
    setApplyDefaultValue( 0.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Default thermal expansion coefficient" );

  registerWrapper( viewKeyStruct::useUniaxialFixedStressString(), &m_useUniaxialFixedStress ).
    setApplyDefaultValue( 0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Flag enabling uniaxial approximation in fixed stress update" );

  registerWrapper( viewKeyStruct::minimumPorosityString(), &m_minimumPorosity ).
    setApplyDefaultValue( 0.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Lower bound of the porosity. The default value 0 means no bound: the simulation then stops with an error "
                    "if the porosity is negative in a converged state. A positive value bounds the porosity from below "
                    "(the derivatives of the porosity vanish where the bound is active)." );

  registerWrapper( viewKeyStruct::solidBulkModulusString(), &m_bulkModulus ).
    setApplyDefaultValue( 1e-6 ).
    setDescription( "Solid bulk modulus" );

  registerWrapper( viewKeyStruct::solidShearModulusString(), &m_shearModulus ).
    setApplyDefaultValue( 1e-6 ).
    setDescription( "Solid shear modulus" );

  registerField< fields::porosity::biotCoefficient >( &m_biotCoefficient );

  registerField< fields::porosity::grainBulkModulus >( &m_grainBulkModulus );

  registerField< fields::porosity::thermalExpansionCoefficient >( &m_thermalExpansionCoefficient );

  registerField< fields::porosity::meanTotalStressIncrement_k >( &m_meanTotalStressIncrement_k );

  registerField< fields::porosity::averageMeanTotalStressIncrement_k >( &m_averageMeanTotalStressIncrement_k );
}

void BiotPorosity::allocateConstitutiveData( dataRepository::Group & parent, localIndex const numPts )
{
  m_meanTotalStressIncrement_k.resize( 0, numPts );

  PorosityBase::allocateConstitutiveData( parent, numPts );
}

void BiotPorosity::postInputInitialization()
{
  PorosityBase::postInputInitialization();

  GEOS_THROW_IF( m_minimumPorosity < 0.0 || m_minimumPorosity >= 1.0,
                 GEOS_FMT( "{}: {} must be in [0, 1), got {}", getName(), viewKeyStruct::minimumPorosityString(), m_minimumPorosity ),
                 InputError, getDataContext() );

  getWrapper< array1d< real64 > >( fields::porosity::thermalExpansionCoefficient::key() ).
    setApplyDefaultValue( m_defaultThermalExpansionCoefficient );

  // set results as array default values
  getWrapper< array1d< real64 > >( fields::porosity::grainBulkModulus::key() ).
    setApplyDefaultValue( m_defaultGrainBulkModulus );
}

void BiotPorosity::initializeState() const
{
  localIndex const numE = numElem();
  localIndex const numQ = numQuad();

  arrayView1d< real64 const > referencePorosity = m_referencePorosity;
  arrayView2d< real64 >             newPorosity = m_newPorosity;
  arrayView2d< real64 >             porosity_n  = m_porosity_n;
  arrayView2d< real64 >         initialPorosity = m_initialPorosity;

  forAll< parallelDevicePolicy<> >( numE, [=] GEOS_HOST_DEVICE ( localIndex const k )
  {
    for( localIndex q = 0; q < numQ; ++q )
    {
      newPorosity[k][q]     = referencePorosity[k];
      porosity_n[k][q]      = referencePorosity[k];
      initialPorosity[k][q] = referencePorosity[k];
    }
  } );
}

void BiotPorosity::saveConvergedState() const
{
  if( m_minimumPorosity <= 0.0 )
  {
    // no lower bound: a negative porosity (a negative pore volume) is an input error
    arrayView2d< real64 const > const porosity = m_newPorosity.toViewConst();
    RAJA::ReduceSum< parallelDeviceReduce, localIndex > numNegative( 0 );
    RAJA::ReduceMin< parallelDeviceReduce, real64 > minPorosity( LvArray::NumericLimits< real64 >::max );
    forAll< parallelDevicePolicy<> >( porosity.size( 0 ), [=] GEOS_HOST_DEVICE ( localIndex const k )
    {
      integer negative = 0;
      for( localIndex q = 0; q < porosity.size( 1 ); ++q )
      {
        minPorosity.min( porosity[k][q] );
        negative |= ( porosity[k][q] < 0.0 );
      }
      numNegative += negative;
    } );
    // all the ranks decide together (an exception on one rank only would block the other ranks)
    localIndex numNegativeGlobal = numNegative.get();
    real64 minPorosityGlobal = minPorosity.get();
    if( MpiWrapper::initialized() )
    {
      numNegativeGlobal = MpiWrapper::sum( numNegativeGlobal );
      minPorosityGlobal = MpiWrapper::min( minPorosityGlobal );
    }
    GEOS_THROW_IF( numNegativeGlobal > 0,
                   GEOS_FMT( "{}: the porosity is negative in {} elements (minimum {}). "
                             "The linear porosity update gives a negative pore volume where the rock is compacted "
                             "by more than its porosity. Check the porosity and the stiffness of these cells. "
                             "To continue, set {} to bound the porosity from below.",
                             getName(), numNegativeGlobal, minPorosityGlobal, viewKeyStruct::minimumPorosityString() ),
                   InputError, getDataContext() );
  }

  PorosityBase::saveConvergedState();
  m_meanTotalStressIncrement_k.zero();
  m_averageMeanTotalStressIncrement_k.zero();
}

void BiotPorosity::ignoreConvergedState() const
{
  PorosityBase::ignoreConvergedState();
  m_meanTotalStressIncrement_k.zero();
  m_averageMeanTotalStressIncrement_k.zero();
}


REGISTER_CATALOG_ENTRY( ConstitutiveBase, BiotPorosity, string const &, Group * const )
} /* namespace constitutive */
} /* namespace geos */
