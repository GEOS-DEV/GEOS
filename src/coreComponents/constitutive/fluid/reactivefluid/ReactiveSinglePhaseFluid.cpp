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
 * @file ReactiveSinglePhaseFluid.cpp
 */
#include "ReactiveSinglePhaseFluid.hpp"
#include "ReactiveFluidFields.hpp"
#include "codingUtilities/Utilities.hpp"

namespace geos
{

using namespace dataRepository;

namespace constitutive
{

namespace reactivefluid
{

template< typename BASE >
ReactiveSinglePhaseFluid< BASE >::
ReactiveSinglePhaseFluid( string const & name, Group * const parent ):
  BASE( name, parent )
{

  this->registerWrapper( viewKeyStruct::chemicalSystemNameString(), &m_chemicalSystemType ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Chemical System type. Available options are: "
                    "``" + EnumStrings< ChemicalSystemType >::concat( "|" ) + "``" );

  this->registerWrapper( viewKeyStruct::activityModelNameString(), &m_activityModelType ).
    setApplyDefaultValue( ActivityModelType::identity ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Activity model applied to the chemical system. Available options are: "
                    "``" + EnumStrings< ActivityModelType >::concat( "|" ) +
                    ". ``bdot`` requires ion size and b-dot parameters, which only the geochemical "
                    "systems carry." );

  this->registerWrapper( viewKeyStruct::solventMassFractionString(), &m_solventMassFraction ).
    setApplyDefaultValue( 1.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Mass fraction of solvent in the solution [-]. Species molality [mol/kg solvent] "
                    "times this fraction is the amount per kg of solution, and times the fluid density "
                    "the amount per m^3 of solution. The default of 1 is a dilute aqueous solution." );

  this->registerWrapper( viewKeyStruct::primarySpeciesConstraintTypesString(), &m_primarySpeciesConstraintTypeInput ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Constraint closing each primary species' row of the initial equilibrium solve, "
                    "one entry per primary species in declaration order. Available options are: "
                    "``" + EnumStrings< PrimarySpeciesConstraintType >::concat( "|" ) +
                    "``. Defaults to ``aggregateConcentration`` for every species when unset. Each "
                    "species reads its entry of the ``primarySpeciesConstraintValue`` field, set as "
                    "``<fluidName>_primarySpeciesConstraintValue``, in the units its constraint type "
                    "implies, and the solve reports the aggregate concentration of every species "
                    "not constrained by one." );

  this->registerWrapper( viewKeyStruct::primarySpeciesConstraintReactionIndicesString(), &m_primarySpeciesConstraintReactionIndexInput ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Kinetic reaction index (0 = first kinetic reaction of the chemical system) held at "
                    "a target saturation index by each primary species constrained by "
                    "``mineralEquilibrium``, -1 for every other species. One entry per primary species, "
                    "required when any species uses ``mineralEquilibrium``. The target log10(Q/K) is "
                    "read from ``primarySpeciesConstraintValue``, 0 meaning saturated." );

  this->template registerField< fields::reactivefluid::primarySpeciesConstraintValue >( &m_primarySpeciesConstraintValue );
  this->template registerField< fields::reactivefluid::initialPrimarySpeciesConcentration >( &m_initialPrimarySpeciesConcentration );
  this->template registerField< fields::reactivefluid::secondarySpeciesConcentration >( &m_secondarySpeciesConcentration );
  this->template registerField< fields::reactivefluid::primarySpeciesAggregateConcentration >( &m_primarySpeciesAggregateConcentration );
  this->template registerField< fields::reactivefluid::primarySpeciesAggregateConcentration_n >( &m_primarySpeciesAggregateConcentration_n );
  this->template registerField< fields::reactivefluid::primarySpeciesMobileAggregateConcentration >( &m_primarySpeciesMobileAggregateConcentration );
  this->template registerField< fields::reactivefluid::dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations >(
    &m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations );
  this->template registerField< fields::reactivefluid::dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations >(
    &m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations );
  this->template registerField< fields::reactivefluid::kineticReactionRates >( &m_kineticReactionRates );
  this->template registerField< fields::reactivefluid::aggregateSpeciesRates >( &m_aggregateSpeciesRates );
  this->template registerField< fields::reactivefluid::dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations >( &m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations );
}

template< typename BASE >
std::unique_ptr< ConstitutiveBase > ReactiveSinglePhaseFluid< BASE >::
deliverClone( string const & name, Group * const parent ) const
{
  std::unique_ptr< ConstitutiveBase > clone = BASE::deliverClone( name, parent );

  ReactiveSinglePhaseFluid & newConstitutiveRelation = dynamicCast< ReactiveSinglePhaseFluid & >( *clone );

  newConstitutiveRelation.m_chemicalSystemType = m_chemicalSystemType;
  newConstitutiveRelation.m_activityModelType = m_activityModelType;
  newConstitutiveRelation.m_numPrimarySpecies = m_numPrimarySpecies;
  newConstitutiveRelation.m_numSecondarySpecies = m_numSecondarySpecies;
  newConstitutiveRelation.m_numKineticReactions = m_numKineticReactions;
  newConstitutiveRelation.m_solventMassFraction = m_solventMassFraction;
  newConstitutiveRelation.m_primarySpeciesConstraintTypeInput = m_primarySpeciesConstraintTypeInput;
  newConstitutiveRelation.m_primarySpeciesConstraintType = m_primarySpeciesConstraintType;
  newConstitutiveRelation.m_primarySpeciesConstraintReactionIndexInput = m_primarySpeciesConstraintReactionIndexInput;
  newConstitutiveRelation.m_primarySpeciesConstraintReactionIndex = m_primarySpeciesConstraintReactionIndex;

  return clone;
}

template< typename BASE >
void ReactiveSinglePhaseFluid< BASE >::postInputInitialization()
{
  BASE::postInputInitialization();

  GEOS_THROW_IF( !isSupportedReactionSystem( m_chemicalSystemType, m_activityModelType ),
                 GEOS_FMT( "{}: chemical system '{}' has no '{}' activity model.",
                           this->getDataContext(),
                           EnumStrings< ChemicalSystemType >::toString( m_chemicalSystemType ),
                           EnumStrings< ActivityModelType >::toString( m_activityModelType ) ),
                 InputError );

  // taken from the reaction system itself
  forEachReactionSystem( [&]( auto system )
  {
    using System = decltype( system );
    if( System::chemicalSystem == m_chemicalSystemType && System::activityModel == m_activityModelType )
    {
      using ReactionParams = typename System::ReactionParamsType;
      m_numPrimarySpecies = ReactionParams::numPrimarySpecies();
      m_numSecondarySpecies = ReactionParams::numSecondarySpecies();
      m_numKineticReactions = ReactionParams::numKineticReactions();
    }
  } );

  GEOS_THROW_IF( m_solventMassFraction <= 0.0 || m_solventMassFraction > 1.0,
                 GEOS_FMT( "{}: invalid value of attribute '{}', expected a value in (0, 1]",
                           this->getDataContext(), viewKeyStruct::solventMassFractionString() ),
                 InputError );

  checkPrimarySpeciesConstraints();
}

template< typename BASE >
void ReactiveSinglePhaseFluid< BASE >::checkPrimarySpeciesConstraints()
{
  string const constraintKey = viewKeyStruct::primarySpeciesConstraintTypesString();
  string const reactionIndexKey = viewKeyStruct::primarySpeciesConstraintReactionIndicesString();

  m_primarySpeciesConstraintType.resize( m_numPrimarySpecies );
  m_primarySpeciesConstraintReactionIndex.resize( m_numPrimarySpecies );
  m_primarySpeciesConstraintReactionIndex.setValues< serialPolicy >( -1 );

  bool const hasReactionIndices = !m_primarySpeciesConstraintReactionIndexInput.empty();

  // If no constraint types are given, constrain every species by its aggregate concentration.
  if( m_primarySpeciesConstraintTypeInput.empty() )
  {
    GEOS_THROW_IF( hasReactionIndices,
                   GEOS_FMT( "{}: '{}' is given, but no mineralEquilibrium constraint is set in '{}'. "
                             "By default, every primary species is constrained by its aggregate concentration.",
                             this->getDataContext(), reactionIndexKey, constraintKey ),
                   InputError );

    for( integer i = 0; i < m_numPrimarySpecies; ++i )
    {
      m_primarySpeciesConstraintType[i] = static_cast< integer >( PrimarySpeciesConstraintType::AggregateConcentration );
    }
    return;
  }

  GEOS_THROW_IF_NE_MSG( LvArray::integerConversion< integer >( m_primarySpeciesConstraintTypeInput.size() ),
                        m_numPrimarySpecies,
                        GEOS_FMT( "{}: '{}' must have one entry per primary species. Chemical system "
                                  "'{}' has {} of them.",
                                  this->getDataContext(), constraintKey,
                                  EnumStrings< ChemicalSystemType >::toString( m_chemicalSystemType ),
                                  m_numPrimarySpecies ),
                        InputError );

  GEOS_THROW_IF( hasReactionIndices &&
                 LvArray::integerConversion< integer >( m_primarySpeciesConstraintReactionIndexInput.size() ) != m_numPrimarySpecies,
                 GEOS_FMT( "{}: '{}' must have one entry per primary species. Chemical system '{}' has {} of them.",
                           this->getDataContext(), reactionIndexKey,
                           EnumStrings< ChemicalSystemType >::toString( m_chemicalSystemType ),
                           m_numPrimarySpecies ),
                 InputError );

  integer chargeBalanceCount = 0;

  // The primary species each kinetic reaction constrains, -1 while unused.
  array1d< integer > constrainedSpeciesOfReaction( m_numKineticReactions );
  constrainedSpeciesOfReaction.setValues< serialPolicy >( -1 );

  for( integer i = 0; i < m_numPrimarySpecies; ++i )
  {
    PrimarySpeciesConstraintType const type =
      EnumStrings< PrimarySpeciesConstraintType >::fromString( m_primarySpeciesConstraintTypeInput[i] );

    integer const reactionIndex = hasReactionIndices ? m_primarySpeciesConstraintReactionIndexInput[i] : -1;

    if( type == PrimarySpeciesConstraintType::MineralEquilibrium )
    {
      GEOS_THROW_IF( !hasReactionIndices,
                     GEOS_FMT( "{}: '{}' entry {} requests '{}', which needs '{}'.",
                               this->getDataContext(), constraintKey, i,
                               EnumStrings< PrimarySpeciesConstraintType >::toString( type ), reactionIndexKey ),
                     InputError );

      GEOS_THROW_IF( reactionIndex < 0 || reactionIndex >= m_numKineticReactions,
                     GEOS_FMT( "{}: '{}' entry {} ({}) is out of range [0, {}) of the kinetic reactions in chemical system '{}'.",
                               this->getDataContext(), reactionIndexKey, i, reactionIndex, m_numKineticReactions,
                               EnumStrings< ChemicalSystemType >::toString( m_chemicalSystemType ) ),
                     InputError );

      // The species constrained by mineral equilibrium must be contained in the reaction given by the reaction index,
      // i.e., its stoichiometric coefficient is nonzero.
      integer stoichiometry = 0;
      forEachReactionSystem( [&]( auto system )
      {
        using System = decltype( system );
        if( System::chemicalSystem == m_chemicalSystemType )
        {
          stoichiometry = System::reactionParams().stoichiometricMatrix( m_numSecondarySpecies + reactionIndex, m_numSecondarySpecies + i );
        }
      } );

      GEOS_THROW_IF( stoichiometry == 0,
                     GEOS_FMT( "{}: '{}' entry {}: kinetic reaction {} does not involve this primary species.",
                               this->getDataContext(), reactionIndexKey, i, reactionIndex ),
                     InputError );

      GEOS_THROW_IF( constrainedSpeciesOfReaction[reactionIndex] != -1,
                     GEOS_FMT( "{}: kinetic reaction {} in '{}' is given to primary species {} and {}. One "
                               "kinetic mineral reaction can constrain only one primary species.",
                               this->getDataContext(), reactionIndex, reactionIndexKey,
                               constrainedSpeciesOfReaction[reactionIndex], i ),
                     InputError );
      constrainedSpeciesOfReaction[reactionIndex] = i;

      m_primarySpeciesConstraintReactionIndex[i] = reactionIndex;
    }
    else
    {
      GEOS_THROW_IF( reactionIndex != -1,
                     GEOS_FMT( "{}: '{}' entry {} is {}, but this species is constrained by '{}', so it must be -1.",
                               this->getDataContext(), reactionIndexKey, i, reactionIndex,
                               EnumStrings< PrimarySpeciesConstraintType >::toString( type ) ),
                     InputError );
    }

    if( type == PrimarySpeciesConstraintType::ChargeBalance )
    {
      // A neutral species does not appear in the charge balance, so it cannot be solved for by it.
      real64 charge = 0.0;
      forEachReactionSystem( [&]( auto system )
      {
        using System = decltype( system );
        if( System::chemicalSystem == m_chemicalSystemType && System::activityModel == m_activityModelType )
        {
          charge = System::activityParams().m_speciesCharge[i + m_numSecondarySpecies];
        }
      } );

      GEOS_THROW_IF( isZero( charge ),
                     GEOS_FMT( "{}: '{}' entry {} requests '{}' on a neutral species.",
                               this->getDataContext(), constraintKey, i,
                               EnumStrings< PrimarySpeciesConstraintType >::toString( type ) ),
                     InputError );

      ++chargeBalanceCount;
    }

    m_primarySpeciesConstraintType[i] = static_cast< integer >( type );
  }

  // Electroneutrality is one equation; more than one species carrying it makes the solve singular.
  GEOS_THROW_IF_GT_MSG( chargeBalanceCount, 1,
                        GEOS_FMT( "{}: {} primary species request '{}'. At most one species may carry it.",
                                  this->getDataContext(), chargeBalanceCount,
                                  EnumStrings< PrimarySpeciesConstraintType >::toString(
                                    PrimarySpeciesConstraintType::ChargeBalance ) ),
                        InputError );
}

template< typename BASE >
void ReactiveSinglePhaseFluid< BASE >::saveConvergedState() const
{
  BASE::saveConvergedState();

  m_primarySpeciesAggregateConcentration_n.setValues< parallelDevicePolicy<> >( m_primarySpeciesAggregateConcentration.toViewConst() );
}

template< typename BASE >
void ReactiveSinglePhaseFluid< BASE >::resizeFields( localIndex const size, localIndex const numPts )
{
  integer const numPrimarySpecies = this->numPrimarySpecies();
  integer const numSecondarySpecies = this->numSecondarySpecies();
  integer const numKineticReactions = this->numKineticReactions();

  m_primarySpeciesConstraintValue.resize( size, numPts, numPrimarySpecies );
  m_initialPrimarySpeciesConcentration.resize( size, numPts, numPrimarySpecies );
  m_secondarySpeciesConcentration.resize( size, numPts, numSecondarySpecies );
  m_primarySpeciesAggregateConcentration.resize( size, numPts, numPrimarySpecies );
  m_primarySpeciesAggregateConcentration_n.resize( size, numPts, numPrimarySpecies );
  m_primarySpeciesMobileAggregateConcentration.resize( size, numPts, numPrimarySpecies );
  m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations.resize( size, numPts, numPrimarySpecies, numPrimarySpecies );
  m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations.resize( size, numPts, numPrimarySpecies, numPrimarySpecies );
  m_kineticReactionRates.resize( size, numPts, numKineticReactions );
  m_aggregateSpeciesRates.resize( size, numPts, numPrimarySpecies );
  m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations.resize( size, numPts, numPrimarySpecies, numPrimarySpecies );
}

template< typename BASE >
void ReactiveSinglePhaseFluid< BASE >::allocateConstitutiveData( dataRepository::Group & parent,
                                                                 localIndex const numConstitutivePointsPerParentIndex )
{
  BASE::allocateConstitutiveData( parent, numConstitutivePointsPerParentIndex );
  resizeFields( parent.size(), numConstitutivePointsPerParentIndex );
}

template class ReactiveSinglePhaseFluid< CompressibleSinglePhaseFluid >;

REGISTER_CATALOG_ENTRY( ConstitutiveBase, ReactiveCompressibleSinglePhaseFluid, string const &, Group * const )

template class ReactiveSinglePhaseFluid< ThermalCompressibleSinglePhaseFluid >;

REGISTER_CATALOG_ENTRY( ConstitutiveBase, ReactiveThermalCompressibleSinglePhaseFluid, string const &, Group * const )

} // namespace reactivefluid

} // namespace constitutive

} // namespace geos
