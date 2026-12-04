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
 * @file ReactiveSinglePhaseFluid.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_REACTIVEFLUID_REACTIVESINGLEPHASEFLUID_HPP_
#define GEOS_CONSTITUTIVE_FLUID_REACTIVEFLUID_REACTIVESINGLEPHASEFLUID_HPP_

#include "common/format/EnumStrings.hpp"

#include "constitutive/ConstitutiveBase.hpp"
#include "constitutive/fluid/reactivefluid/ReactiveFluidLayouts.hpp"
#include "constitutive/fluid/singlefluid/CompressibleSinglePhaseFluid.hpp"
#include "constitutive/fluid/singlefluid/ThermalCompressibleSinglePhaseFluid.hpp"

#include "constitutive/fluid/reactivefluid/ReactiveFluidSystemSelector.hpp"
#include "constitutive/HPCReact/src/reactions/reactionsSystems/EquilibriumReactions.hpp"
#include "constitutive/HPCReact/src/reactions/reactionsSystems/MixedEquilibriumKineticReactions.hpp"
#include <memory>
#include <optional>

namespace geos
{

namespace constitutive
{

namespace reactivefluid
{

using namespace hpcReact::reactionsSystems;

template< typename BASE >
class ReactiveSinglePhaseFluid : public BASE
{
public:

  ReactiveSinglePhaseFluid( string const & name,
                            dataRepository::Group * const parent );

  virtual std::unique_ptr< ConstitutiveBase >
  deliverClone( string const & name,
                dataRepository::Group * const parent ) const override;

  static string catalogName() { return string( "Reactive" ) + BASE::catalogName(); }
  virtual string getCatalogName() const override { return catalogName(); }

  virtual void saveConvergedState() const override;

  virtual void allocateConstitutiveData( dataRepository::Group & parent,
                                         localIndex const numConstitutivePointsPerParentIndex ) override;

  static constexpr integer MAX_NUM_SPECIES = 20;
  static constexpr integer MAX_NUM_KINETIC_REACTIONS = 10;

  arrayView3d< real64 const, reactivefluid::USD_SPECIES > primarySpeciesConstraintValue() const
  { return m_primarySpeciesConstraintValue; }

  arrayView3d< real64 const, reactivefluid::USD_SPECIES > primarySpeciesAggregateConcentration() const
  { return m_primarySpeciesAggregateConcentration; }

  arrayView3d< real64 const, reactivefluid::USD_SPECIES > primarySpeciesAggregateConcentration_n() const
  { return m_primarySpeciesAggregateConcentration_n; }

  arrayView3d< real64 const, reactivefluid::USD_SPECIES > primarySpeciesMobileAggregateConcentration() const
  { return m_primarySpeciesMobileAggregateConcentration; }

  arrayView4d< real64 const, reactivefluid::USD_SPECIES_DC > dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations() const
  { return m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations; }

  arrayView4d< real64 const, reactivefluid::USD_SPECIES_DC > dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations() const
  { return m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations; }

  arrayView3d< real64 const, reactivefluid::USD_SPECIES > secondarySpeciesConcentration() const
  { return m_secondarySpeciesConcentration; }

  arrayView3d< real64 const, reactivefluid::USD_SPECIES > aggregateSpeciesRates() const
  { return m_aggregateSpeciesRates; }

  arrayView3d< real64 const, reactivefluid::USD_SPECIES > kineticReactionRates() const
  { return m_kineticReactionRates; }

  arrayView4d< real64 const, reactivefluid::USD_SPECIES_DC > dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations() const
  { return m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations; }

  integer numPrimarySpecies() const { return m_numPrimarySpecies; }

  integer numSecondarySpecies() const { return m_numSecondarySpecies; }

  integer numKineticReactions() const { return m_numKineticReactions; }

  /**
   * @brief Mass fraction of solvent in the solution [-].
   *
   * HPCReact is a molality based library: concentrations, equilibrium constants and mass-action
   * quotients are all on the molal scale [mol/kg solvent]. With w this fraction and rho the solution
   * density, moles per kg of solution are m w and moles per m^3 of solution are m w rho.
   */
  real64 solventMassFraction() const { return m_solventMassFraction; }

  /**
   * @brief Kernel wrapper class for ReactiveSinglePhaseFluid.
   */
  template< typename REACTION_PARAMS_TYPE, typename ACTIVITY_MODEL >
  class ReactionKernelWrapper
  {

public:

    ReactionKernelWrapper( arrayView3d< real64, reactivefluid::USD_SPECIES > const & primarySpeciesAggregateConcentration,
                           arrayView3d< real64, reactivefluid::USD_SPECIES > const & primarySpeciesMobileAggregateConcentration,
                           arrayView4d< real64, reactivefluid::USD_SPECIES_DC > const & dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations,
                           arrayView4d< real64, reactivefluid::USD_SPECIES_DC > const & dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations,
                           arrayView3d< real64 const, reactivefluid::USD_SPECIES > const & primarySpeciesConstraintValue,
                           arrayView3d< real64 const, reactivefluid::USD_SPECIES > const & initialPrimarySpeciesConcentration,
                           arrayView3d< real64, reactivefluid::USD_SPECIES > const & secondarySpeciesConcentration,
                           arrayView3d< real64, reactivefluid::USD_SPECIES > const & kineticReactionRates,
                           arrayView3d< real64, reactivefluid::USD_SPECIES > const & aggregateSpeciesRates,
                           arrayView4d< real64, reactivefluid::USD_SPECIES_DC > const & dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations,
                           arrayView1d< integer const > const & primarySpeciesConstraintType,
                           arrayView1d< integer const > const & primarySpeciesConstraintReactionIndex,
                           integer const numPrimarySpecies,
                           integer const numSecondarySpecies,
                           integer const numKineticReactions,
                           REACTION_PARAMS_TYPE params,
                           typename ACTIVITY_MODEL::Params activityParams ):
      m_primarySpeciesConstraintType( primarySpeciesConstraintType ),
      m_primarySpeciesConstraintReactionIndex( primarySpeciesConstraintReactionIndex ),
      m_numPrimarySpecies( numPrimarySpecies ),
      m_numSecondarySpecies( numSecondarySpecies ),
      m_numKineticReactions( numKineticReactions ),
      m_primarySpeciesAggregateConcentration( primarySpeciesAggregateConcentration ),
      m_primarySpeciesMobileAggregateConcentration( primarySpeciesMobileAggregateConcentration ),
      m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations( dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations ),
      m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations( dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations ),
      m_primarySpeciesConstraintValue( primarySpeciesConstraintValue ),
      m_initialPrimarySpeciesConcentration( initialPrimarySpeciesConcentration ),
      m_secondarySpeciesConcentration( secondarySpeciesConcentration ),
      m_kineticReactionRates( kineticReactionRates ),
      m_aggregateSpeciesRates( aggregateSpeciesRates ),
      m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations( dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations ),
      m_params( params ),
      m_activityParams( activityParams )
    {}

    using EquilibriumReactionsType = hpcReact::reactionsSystems::EquilibriumReactions< real64, integer, localIndex, ACTIVITY_MODEL >;

    /**
     * @brief Get number of elements in this wrapper.
     * @return number of elements
     */
    GEOS_HOST_DEVICE
    localIndex numElems() const { return m_secondarySpeciesConcentration.size( 0 ); }

    /**
     * @brief Speciate cell @p k at equilibrium.
     * @return whether the equilibrium solve converged
     */
    GEOS_HOST_DEVICE
    bool updateEquilibriumReaction( localIndex const k,
                                    real64 const pressure,
                                    real64 const temperature,
                                    arraySlice1d< real64, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration ) const;

    /**
     * @brief Solve for the primary and secondary concentrations at the target aggregates.
     * @return whether the solve converged
     */
    GEOS_HOST_DEVICE
    bool enforceEquilibrium( real64 const pressure,
                             real64 const temperature,
                             arraySlice1d< real64 const, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesConstraintValue,
                             arraySlice1d< real64 const, reactivefluid::USD_SPECIES - 2 > const & initialPrimarySpeciesConcentration,
                             arraySlice1d< real64, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration,
                             arraySlice1d< real64 > const & logSecondarySpeciesConcentration,
                             arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesAggregateConcentration ) const;

    GEOS_HOST_DEVICE
    void updateMixedReactionSystem( localIndex const k,
                                    real64 const pressure,
                                    real64 const temperature,
                                    arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration,
                                    arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & surfaceArea ) const;

    GEOS_HOST_DEVICE
    void computeAggregateConcentrationsAndRates( real64 const pressure,
                                                 real64 const temperature,
                                                 arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration,
                                                 arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & surfaceArea,
                                                 arraySlice1d< real64 > const & logSecondarySpeciesConcentration,
                                                 arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesAggregateConcentration,
                                                 arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesMobileAggregateConcentration,
                                                 arraySlice2d< real64, reactivefluid::USD_SPECIES_DC - 2 > const & dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations,
                                                 arraySlice2d< real64, reactivefluid::USD_SPECIES_DC - 2 > const & dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations,
                                                 arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & reactionRates,
                                                 arraySlice2d< real64 > const & dReactionRates_dLogPrimarySpeciesConcentrations,
                                                 arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & aggregateSpeciesRates,
                                                 arraySlice2d< real64, reactivefluid::USD_SPECIES_DC - 2 > const & dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations ) const;

protected:

    arrayView1d< integer const > m_primarySpeciesConstraintType;

    arrayView1d< integer const > m_primarySpeciesConstraintReactionIndex;

    integer m_numPrimarySpecies;

    integer m_numSecondarySpecies;

    integer m_numKineticReactions;

    arrayView3d< real64, reactivefluid::USD_SPECIES >  m_primarySpeciesAggregateConcentration;

    arrayView3d< real64, reactivefluid::USD_SPECIES >  m_primarySpeciesMobileAggregateConcentration;

    arrayView4d< real64, reactivefluid::USD_SPECIES_DC >  m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations;

    arrayView4d< real64, reactivefluid::USD_SPECIES_DC >  m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations;

    arrayView3d< real64 const, reactivefluid::USD_SPECIES > const m_primarySpeciesConstraintValue;

    arrayView3d< real64 const, reactivefluid::USD_SPECIES > const m_initialPrimarySpeciesConcentration;

    arrayView3d< real64, reactivefluid::USD_SPECIES >  m_secondarySpeciesConcentration;

    arrayView3d< real64, reactivefluid::USD_SPECIES >  m_kineticReactionRates;

    arrayView3d< real64, reactivefluid::USD_SPECIES >  m_aggregateSpeciesRates;

    arrayView4d< real64, reactivefluid::USD_SPECIES_DC >  m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations;

    REACTION_PARAMS_TYPE m_params;

    typename ACTIVITY_MODEL::Params m_activityParams;
  };

  /// The kernel wrapper for one system of reactivefluid::ReactionSystemList.
  template< typename SYSTEM >
  using WrapperFor = ReactionKernelWrapper< typename SYSTEM::ReactionParamsType, typename SYSTEM::ActivityType >;

  /// @cond DO_NOT_DOCUMENT
  template< typename LIST >
  struct WrapperVariantHelper;

  template< typename ... SYSTEMS >
  struct WrapperVariantHelper< std::variant< SYSTEMS... > >
  {
    using type = std::variant< WrapperFor< SYSTEMS > ... >;
  };
  /// @endcond

  /// One alternative per system of reactivefluid::ReactionSystemList.
  using ReactionKernelWrapperVariant = typename WrapperVariantHelper< reactivefluid::ReactionSystemList >::type;

  /**
   * @brief Build the kernel wrapper for the chemical system and activity model this fluid was given.
   * @return the wrapper, as the alternative of ReactionKernelWrapperVariant matching that pairing
   *
   * postInputInitialization has already rejected a pairing ReactionSystemList does not hold.
   */
  ReactionKernelWrapperVariant createReactionKernelWrapper() const
  {
    std::optional< ReactionKernelWrapperVariant > wrapper;

    reactivefluid::forEachReactionSystem( [&]( auto system )
    {
      using System = decltype( system );
      if( System::chemicalSystem == m_chemicalSystemType && System::activityModel == m_activityModelType )
      {
        wrapper.emplace( makeReactionKernelWrapper< WrapperFor< System > >( System::reactionParams(),
                                                                            System::activityParams() ) );
      }
    } );

    return std::move( wrapper.value() );
  }

  struct viewKeyStruct : ConstitutiveBase::viewKeyStruct
  {
    static constexpr char const * chemicalSystemNameString() { return "chemicalSystemType"; }
    static constexpr char const * activityModelNameString() { return "activityModelType"; }
    static constexpr char const * solventMassFractionString() { return "solventMassFraction"; }
    static constexpr char const * primarySpeciesConstraintTypesString() { return "primarySpeciesConstraintTypes"; }
    static constexpr char const * primarySpeciesConstraintReactionIndicesString() { return "primarySpeciesConstraintReactionIndices"; }
  };

protected:

  virtual void postInputInitialization() override;

  /**
   * @brief Check the input constraint types and reaction indices, and store them in the arrays the
   *        solve takes.
   * @details Rejects a length that does not match the species count, more than one chargeBalance,
   *          and a mineralEquilibrium reaction index that is out of range, does not involve its
   *          species, or is used twice.
   */
  void checkPrimarySpeciesConstraints();

  virtual void resizeFields( localIndex const size, localIndex const numPts );

  /**
   * @brief Build one kernel wrapper for the given reaction system and activity model.
   */
  template< typename WRAPPER_TYPE, typename REACTION_PARAMS_TYPE, typename ACTIVITY_PARAMS_TYPE >
  WRAPPER_TYPE makeReactionKernelWrapper( REACTION_PARAMS_TYPE const & params,
                                          ACTIVITY_PARAMS_TYPE const & activityParams ) const
  {
    return WRAPPER_TYPE( m_primarySpeciesAggregateConcentration,
                         m_primarySpeciesMobileAggregateConcentration,
                         m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations,
                         m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations,
                         m_primarySpeciesConstraintValue,
                         m_initialPrimarySpeciesConcentration,
                         m_secondarySpeciesConcentration,
                         m_kineticReactionRates,
                         m_aggregateSpeciesRates,
                         m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations,
                         m_primarySpeciesConstraintType.toViewConst(),
                         m_primarySpeciesConstraintReactionIndex.toViewConst(),
                         m_numPrimarySpecies,
                         m_numSecondarySpecies,
                         m_numKineticReactions,
                         params,
                         activityParams );
  }

  integer m_numPrimarySpecies;

  integer m_numSecondarySpecies;

  integer m_numKineticReactions;

  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_initialPrimarySpeciesConcentration;

  /// Value of the constraint each primary species carries, in the units its constraint type reads.
  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_primarySpeciesConstraintValue;

  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_secondarySpeciesConcentration;

  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_primarySpeciesAggregateConcentration;

  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_primarySpeciesAggregateConcentration_n;

  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_primarySpeciesMobileAggregateConcentration;

  array4d< real64, constitutive::reactivefluid::LAYOUT_SPECIES_DC >  m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations;

  array4d< real64, constitutive::reactivefluid::LAYOUT_SPECIES_DC >  m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations;

  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_kineticReactionRates;

  array3d< real64, constitutive::reactivefluid::LAYOUT_SPECIES >  m_aggregateSpeciesRates;

  array4d< real64, constitutive::reactivefluid::LAYOUT_SPECIES_DC >  m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations;

  ChemicalSystemType m_chemicalSystemType;

  ActivityModelType m_activityModelType;

  /// Constraint closing each primary species' row of the initial equilibrium solve, as named in the
  /// input file, in the species order of the chemical system. Empty means every species is
  /// constrained by its total concentration.
  string_array m_primarySpeciesConstraintTypeInput;

  /// m_primarySpeciesConstraintTypeInput resolved to PrimarySpeciesConstraintType values, always
  /// numPrimarySpecies long. Not an input.
  array1d< integer > m_primarySpeciesConstraintType;

  /// Kinetic reaction index of each mineralEquilibrium species, -1 for the others, as given in the
  /// input file. Empty when no species uses mineralEquilibrium.
  array1d< integer > m_primarySpeciesConstraintReactionIndexInput;

  /// m_primarySpeciesConstraintReactionIndexInput checked, always numPrimarySpecies long with -1
  /// where unused. Not an input.
  array1d< integer > m_primarySpeciesConstraintReactionIndex;

  /// Mass fraction of solvent in the solution [-], constant; for the carbonate brine EQ3/6 gives 0.898
  /// TODO: depends on concentration, w = 1 / (1 + sum_i m_i M_i)
  real64 m_solventMassFraction;
};

// these aliases are useful in constitutive dispatch
using ReactiveCompressibleSinglePhaseFluid = ReactiveSinglePhaseFluid< CompressibleSinglePhaseFluid >;

using ReactiveThermalCompressibleSinglePhaseFluid = ReactiveSinglePhaseFluid< ThermalCompressibleSinglePhaseFluid >;

template< typename BASE >
template< typename REACTION_PARAMS_TYPE, typename ACTIVITY_MODEL >
GEOS_HOST_DEVICE
inline bool
ReactiveSinglePhaseFluid< BASE >::ReactionKernelWrapper< REACTION_PARAMS_TYPE, ACTIVITY_MODEL >::
updateEquilibriumReaction( localIndex const k,
                           real64 const pressure,
                           real64 const temperature,
                           arraySlice1d< real64, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration ) const
{
  constexpr integer numSecondarySpecies = REACTION_PARAMS_TYPE::numSecondarySpecies();
  // A stack array needs a capacity of at least one, even when there are no secondary species.
  constexpr integer numSecondarySpeciesStorage = numSecondarySpecies > 0 ? numSecondarySpecies : 1;

  stackArray1d< real64, numSecondarySpeciesStorage > logSecondarySpeciesConcentration( numSecondarySpecies );

  bool const converged = enforceEquilibrium( pressure, temperature, m_primarySpeciesConstraintValue[k][0],
                                             m_initialPrimarySpeciesConcentration[k][0], logPrimarySpeciesConcentration,
                                             logSecondarySpeciesConcentration.toSlice(),
                                             m_primarySpeciesAggregateConcentration[k][0] );

  for( integer i=0; i < numSecondarySpecies; ++i )
  {
    m_secondarySpeciesConcentration[k][0][i] =  LvArray::math::exp( logSecondarySpeciesConcentration[i] );
  }

  return converged;

}

template< typename BASE >
template< typename REACTION_PARAMS_TYPE, typename ACTIVITY_MODEL >
GEOS_HOST_DEVICE
inline bool
ReactiveSinglePhaseFluid< BASE >::ReactionKernelWrapper< REACTION_PARAMS_TYPE, ACTIVITY_MODEL >::
enforceEquilibrium( real64 const pressure,
                    real64 const temperature,
                    arraySlice1d< real64 const, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesConstraintValue,
                    arraySlice1d< real64 const, reactivefluid::USD_SPECIES - 2 > const & initialPrimarySpeciesConcentration,
                    arraySlice1d< real64, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration,
                    arraySlice1d< real64 > const & logSecondarySpeciesConcentration,
                    arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesAggregateConcentration ) const
{
  GEOS_UNUSED_VAR( pressure );

  integer const numPrimarySpecies = m_numPrimarySpecies;

  stackArray1d< real64, MAX_NUM_SPECIES > logPrimarySpeciesConcentration0( numPrimarySpecies );
  stackArray1d< real64, MAX_NUM_SPECIES > constraintValue( numPrimarySpecies );

  using ConstraintType = PrimarySpeciesConstraintType;
  stackArray1d< ConstraintType, MAX_NUM_SPECIES > constraintType( numPrimarySpecies );

  for( integer i=0; i < numPrimarySpecies; ++i )
  {
    constraintValue[i] = primarySpeciesConstraintValue[i];
    logPrimarySpeciesConcentration0[i] = LvArray::math::log( initialPrimarySpeciesConcentration[i] );
    constraintType[i] = static_cast< ConstraintType >( m_primarySpeciesConstraintType[i] );
  }

  // Solve for the primary and secondary concentrations under the constraint each species carries.
  return EquilibriumReactionsType::enforceEquilibrium_PrimaryConcentrations( temperature,
                                                                             m_params,
                                                                             m_activityParams,
                                                                             constraintType,
                                                                             m_primarySpeciesConstraintReactionIndex,
                                                                             constraintValue,
                                                                             logPrimarySpeciesConcentration0,
                                                                             logPrimarySpeciesConcentration,
                                                                             logSecondarySpeciesConcentration,
                                                                             primarySpeciesAggregateConcentration );
}

template< typename BASE >
template< typename REACTION_PARAMS_TYPE, typename ACTIVITY_MODEL >
GEOS_HOST_DEVICE
inline void
ReactiveSinglePhaseFluid< BASE >::ReactionKernelWrapper< REACTION_PARAMS_TYPE, ACTIVITY_MODEL >::
updateMixedReactionSystem( localIndex const k,
                           real64 const pressure,
                           real64 const temperature,
                           arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration,
                           arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & surfaceArea ) const
{
  constexpr integer numPrimarySpecies = REACTION_PARAMS_TYPE::numPrimarySpecies();
  constexpr integer numSecondarySpecies = REACTION_PARAMS_TYPE::numSecondarySpecies();
  constexpr integer numKineticReactions = REACTION_PARAMS_TYPE::numKineticReactions();
  // A stack array needs a capacity of at least one, even when the system has none of these.
  constexpr integer numSecondarySpeciesStorage = numSecondarySpecies > 0 ? numSecondarySpecies : 1;
  constexpr integer dReactionRatesStorage = numKineticReactions * numPrimarySpecies > 0 ? numKineticReactions * numPrimarySpecies : 1;

  stackArray1d< real64, numSecondarySpeciesStorage > logSecondarySpeciesConcentration( numSecondarySpecies );
  stackArray2d< real64, dReactionRatesStorage > dReactionRates_dLogPrimarySpeciesConcentrations( numKineticReactions, numPrimarySpecies );

  computeAggregateConcentrationsAndRates( pressure,
                                          temperature,
                                          logPrimarySpeciesConcentration,
                                          surfaceArea,
                                          logSecondarySpeciesConcentration.toSlice(),
                                          m_primarySpeciesAggregateConcentration[k][0],
                                          m_primarySpeciesMobileAggregateConcentration[k][0],
                                          m_dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations[k][0],
                                          m_dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations[k][0],
                                          m_kineticReactionRates[k][0],
                                          dReactionRates_dLogPrimarySpeciesConcentrations.toSlice(),
                                          m_aggregateSpeciesRates[k][0],
                                          m_dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations[k][0] );

  for( integer i=0; i < numSecondarySpecies; ++i )
  {
    m_secondarySpeciesConcentration[k][0][i] =  LvArray::math::exp( logSecondarySpeciesConcentration[i] );
  }
}

template< typename BASE >
template< typename REACTION_PARAMS_TYPE, typename ACTIVITY_MODEL >
GEOS_HOST_DEVICE
inline void
ReactiveSinglePhaseFluid< BASE >::ReactionKernelWrapper< REACTION_PARAMS_TYPE, ACTIVITY_MODEL >::
computeAggregateConcentrationsAndRates( real64 const pressure,
                                        real64 const temperature,
                                        arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & logPrimarySpeciesConcentration,
                                        arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & surfaceArea,
                                        arraySlice1d< real64 > const & logSecondarySpeciesConcentration,
                                        arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesAggregateConcentration,
                                        arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & primarySpeciesMobileAggregateConcentration,
                                        arraySlice2d< real64, reactivefluid::USD_SPECIES_DC - 2 > const & dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations,
                                        arraySlice2d< real64, reactivefluid::USD_SPECIES_DC - 2 > const & dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations,
                                        arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & reactionRates,
                                        arraySlice2d< real64 > const & dReactionRates_dLogPrimarySpeciesConcentrations,
                                        arraySlice1d< real64, reactivefluid::USD_SPECIES - 2 > const & aggregateSpeciesRates,
                                        arraySlice2d< real64, reactivefluid::USD_SPECIES_DC - 2 > const & dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations ) const
{
  GEOS_UNUSED_VAR( pressure );

  MixedEquilibriumKineticReactions< real64, localIndex, localIndex, ACTIVITY_MODEL, true >::
  updateMixedSystem( temperature,
                     m_params,
                     m_activityParams,
                     logPrimarySpeciesConcentration,
                     surfaceArea,
                     logSecondarySpeciesConcentration,
                     primarySpeciesAggregateConcentration,
                     primarySpeciesMobileAggregateConcentration,
                     dPrimarySpeciesAggregateConcentration_dLogPrimarySpeciesConcentrations,
                     dPrimarySpeciesMobileAggregateConcentration_dLogPrimarySpeciesConcentrations,
                     reactionRates,
                     dReactionRates_dLogPrimarySpeciesConcentrations,
                     aggregateSpeciesRates,
                     dAggregateSpeciesRates_dLogPrimarySpeciesConcentrations );
}

} // namespace reactivefluid

} // namespace constitutive

} // namespace geos

#endif // GEOS_CONSTITUTIVE_FLUID_REACTIVEFLUID_REACTIVESINGLEPHASEFLUID_HPP_
