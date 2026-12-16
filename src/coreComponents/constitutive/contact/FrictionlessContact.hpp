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
 * @file FrictionlessContact.hpp
 */

#ifndef GEOS_CONSTITUTIVE_CONTACT_FRICTIONLESSCONTACT_HPP_
#define GEOS_CONSTITUTIVE_CONTACT_FRICTIONLESSCONTACT_HPP_

#include "constitutive/contact/FrictionBase.hpp"
#include "physicsSolvers/solidMechanics/contact/FractureState.hpp"

namespace geos
{

namespace constitutive
{

/**
 * @class FrictionlessContactUpdates
 *
 * This class is used for in-kernel contact relation updates
 */
class FrictionlessContactUpdates : public FrictionBaseUpdates
{
public:

  /**
   * @brief Constructor.
   * @param displacementJumpThreshold threshold on the normal displacement jump above which an element is open [m]
   */
  FrictionlessContactUpdates( real64 const & displacementJumpThreshold )
    : FrictionBaseUpdates( displacementJumpThreshold )
  {}

  /// Default copy constructor
  FrictionlessContactUpdates( FrictionlessContactUpdates const & ) = default;

  /// Default move constructor
  FrictionlessContactUpdates( FrictionlessContactUpdates && ) = default;

  /// Deleted default constructor
  FrictionlessContactUpdates() = default;

  /// Deleted copy assignment operator
  FrictionlessContactUpdates & operator=( FrictionlessContactUpdates const & ) = delete;

  /// Deleted move assignment operator
  FrictionlessContactUpdates & operator=( FrictionlessContactUpdates && ) =  delete;

  GEOS_HOST_DEVICE
  inline
  virtual void updateFractureState( localIndex const k,
                                    arraySlice1d< real64 const > const & dispJump,
                                    arraySlice1d< real64 const > const & tractionVector,
                                    integer & fractureState ) const override final;

};


/**
 * @class FrictionlessContact
 *
 * This class serves as the interface for implementing contact enforcement constitutive relations.
 * This does not include the actual enforcement algorithm, but only the constitutive relations that
 * govern the behavior of the contact. So things like penalty, or friction, or kinematic constraint.
 */
class FrictionlessContact : public FrictionBase
{
public:

  /**
   * @brief The standard data repository constructor
   * @param name The name of the relation in the data repository
   * @param parent The name of the parent Group that holds this relation object.
   */
  FrictionlessContact( string const & name,
                       Group * const parent );

  /**
   * @return A string that is used to register/lookup this class in the registry
   */
  static string catalogName() { return "FrictionlessContact"; }

  /**
   * @brief Get the catalog name of this model.
   * @return the catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = FrictionlessContactUpdates;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelUpdates() const;

};


GEOS_HOST_DEVICE
inline void FrictionlessContactUpdates::updateFractureState( localIndex const k,
                                                             arraySlice1d< real64 const > const & dispJump,
                                                             arraySlice1d< real64 const > const & tractionVector,
                                                             integer & fractureState ) const
{
  GEOS_UNUSED_VAR( k, tractionVector );
  using namespace fields::contact;
  fractureState = dispJump[0] > m_displacementJumpThreshold ? FractureState::Open : FractureState::Stick;
}

} /* namespace constitutive */

} /* namespace geos */

#endif /* GEOS_CONSTITUTIVE_CONTACT_FRICTIONLESSCONTACT_HPP_ */
