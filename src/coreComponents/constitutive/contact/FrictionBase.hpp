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
 * @file FrictionBase.hpp
 */

#ifndef GEOS_CONSTITUTIVE_CONTACT_FRICTIONBASE_HPP_
#define GEOS_CONSTITUTIVE_CONTACT_FRICTIONBASE_HPP_

#include "constitutive/ConstitutiveBase.hpp"
#include "physicsSolvers/solidMechanics/contact/FractureState.hpp"


namespace geos
{

namespace constitutive
{

/**
 * @class FrictionBaseUpdates
 * @brief In-kernel interface of the friction laws used by the contact solvers.
 *
 * Conventions shared by all friction laws and contact solvers. Vectors are expressed in the local frame of the
 * fracture element: component 0 is normal to the fracture, components 1 and 2 are tangential. The normal traction
 * t_N is negative in compression, the normal displacement jump g_N is positive in opening. The tangential traction
 * t_T is bounded by the limit tangential traction norm returned by computeLimitTangentialTractionNorm, which is
 * positive under compression. The fracture states are those of fields::contact::FractureState.
 */
class FrictionBaseUpdates
{
public:

  /**
   * @brief Constructor.
   * @param displacementJumpThreshold threshold on the normal displacement jump above which an element is open [m]
   */
  FrictionBaseUpdates( real64 const & displacementJumpThreshold )
    : m_displacementJumpThreshold( displacementJumpThreshold )
  {}

  /// Default copy constructor
  FrictionBaseUpdates( FrictionBaseUpdates const & ) = default;

  /// Default move constructor
  FrictionBaseUpdates( FrictionBaseUpdates && ) = default;

  /// Default constructor
  FrictionBaseUpdates() = default;

  /// Deleted copy assignment operator
  FrictionBaseUpdates & operator=( FrictionBaseUpdates const & ) = delete;

  /// Deleted move assignment operator
  FrictionBaseUpdates & operator=( FrictionBaseUpdates && ) =  delete;

  /**
   * @brief Evaluate the tangential components of the traction vector and their derivatives wrt the jump
   * @param[in] k the element index
   * @param[in] oldDispJump the displacement jump at the beginning of the time step
   * @param[in] dispJump the displacement jump
   * @param[in] fractureState the fracture state
   * @param[inout] tractionVector the traction vector; the normal component is read, the tangential ones are set
   * @param[inout] dTractionVector_dJump the derivative of the traction vector wrt displacement jump; the normal
   *               derivative is read, the derivatives of the tangential components are set
   */
  GEOS_HOST_DEVICE
  inline
  virtual void computeShearTraction( localIndex const k,
                                     arraySlice1d< real64 const > const & oldDispJump,
                                     arraySlice1d< real64 const > const & dispJump,
                                     integer const & fractureState,
                                     arraySlice1d< real64 > const & tractionVector,
                                     arraySlice2d< real64 > const & dTractionVector_dJump ) const
  {GEOS_UNUSED_VAR( k, oldDispJump, dispJump, tractionVector, dTractionVector_dJump, fractureState );}

  /**
   * @brief Update the fracture state from the displacement jump and the traction vector
   * @param[in] k the element index
   * @param[in] dispJump the displacement jump
   * @param[in] tractionVector the traction vector
   * @param[out] fractureState the fracture state
   */
  GEOS_HOST_DEVICE
  inline
  virtual void updateFractureState( localIndex const k,
                                    arraySlice1d< real64 const > const & dispJump,
                                    arraySlice1d< real64 const > const & tractionVector,
                                    integer & fractureState ) const
  { GEOS_UNUSED_VAR( k, dispJump, tractionVector, fractureState ); }

  /**
   * @brief Evaluate and store the elastic slip
   * @param[in] k the cell index
   * @param[in] dispJump the displacement jump
   * @param[in] oldDispJump the previous displacement jump
   * @param[in] tractionVector the traction vector
   * @param[in] fractureState the fracture state
   */
  GEOS_HOST_DEVICE
  inline
  virtual void updateElasticSlip( localIndex const k,
                                  arraySlice1d< real64 const > const & dispJump,
                                  arraySlice1d< real64 const > const & oldDispJump,
                                  arraySlice1d< real64 const > const & tractionVector,
                                  integer const & fractureState ) const
  { GEOS_UNUSED_VAR( k, dispJump, oldDispJump, tractionVector, fractureState ); }

  /**
   * @brief Update the trial traction vector ( return mapping )
   * @param[in] k the cell index
   * @param[in] oldDispJump the displacement jump of the previous time step
   * @param[in] dispJump the displacement jump of the current time step
   * @param[in] penalty  the penalty coefficients
   * @param[in] traction the traction vector
   * @param[in] symmetric flag to compute only the symmetric part of dTraction_dDispJump
   * @param[in] fixedLimitTau flag to keep fixed the tangential stress
   * @param[in] normalTractionTolerance normal traction tolerance (if tn > tol => fracture is open)
   * @param[in] tangentialTractionTolerance tangential traction tolerance (if tau < tol => tau = 0)
   * @param[out] dTraction_dDispJump matrix containing the derivatives of traction over the displacement jump
   * @param[out] tractionNew the new traction vector
   * @param[out] fractureState the fracture state
   */
  GEOS_HOST_DEVICE
  inline
  virtual void updateTraction( localIndex const k,
                               arraySlice1d< real64 const > const & oldDispJump,
                               arraySlice1d< real64 const > const & dispJump,
                               arraySlice1d< real64 const > const & penalty,
                               arraySlice1d< real64 const > const & traction,
                               bool const symmetric,
                               bool const fixedLimitTau,
                               real64 const normalTractionTolerance,
                               real64 const tangentialTractionTolerance,
                               real64 ( & dTraction_dDispJump )[3][3],
                               real64 ( & tractionNew )[3],
                               integer & fractureState ) const
  {
    GEOS_UNUSED_VAR( k, oldDispJump, dispJump, penalty, traction, symmetric, fixedLimitTau,
                     normalTractionTolerance, tangentialTractionTolerance,
                     dTraction_dDispJump, tractionNew, fractureState );
  }

  /**
   * @brief Update the traction vector only ( return mapping )
   * @param[in] k the cell index
   * @param[in] dispJump the displacement jump of the current time step
   * @param[in] deltaDispJump the delta displacement jump of the current time step
   * @param[in] penalty  the penalty coefficients
   * @param[in] traction the traction vector
   * @param[out] tractionNew the new traction vector
   */
  GEOS_HOST_DEVICE
  inline
  virtual void updateTractionOnly( localIndex const k,
                                   arraySlice1d< real64 const > const & dispJump,
                                   arraySlice1d< real64 const > const & deltaDispJump,
                                   arraySlice1d< real64 const > const & penalty,
                                   arraySlice1d< real64 const > const & traction,
                                   arraySlice1d< real64 > const & tractionNew ) const
  { GEOS_UNUSED_VAR( k, dispJump, deltaDispJump, penalty, traction, tractionNew ); }

  /**
   * @brief Check for the constraint satisfaction
   * @param[in] k the cell index
   * @param[in] dispJump the displacement jump of the current time step
   * @param[in] deltaDispJump the delta displacement jump of the current time step
   * @param[in] tractionVector the traction vector
   * @param[in] trialNormalTraction the normal traction updated from the current displacement jump
   * @param[in] fractureState the fracture state
   * @param[in] normalTractionTolerance tolerance on the normal traction (if tn >= tol => fracture is open)
   * @param[in] normalDisplacementTolerance tolerance on the normal displacement jump of a closed element
   * @param[in] slidingTolerance tolerance on the slip increment of a stick element
   * @param[in] slidingCheckTolerance relative tolerance on the tangential traction limit
   * @param[out] condConv flag indicating the result of the check, 0 if the constraints are satisfied
   */
  GEOS_HOST_DEVICE
  inline
  virtual void constraintCheck( localIndex const k,
                                arraySlice1d< real64 const > const & dispJump,
                                arraySlice1d< real64 const > const & deltaDispJump,
                                arraySlice1d< real64 const > const & tractionVector,
                                real64 const trialNormalTraction,
                                integer const fractureState,
                                real64 const normalTractionTolerance,
                                real64 const normalDisplacementTolerance,
                                real64 const slidingTolerance,
                                real64 const slidingCheckTolerance,
                                integer & condConv ) const
  {
    GEOS_UNUSED_VAR( k, dispJump, deltaDispJump, tractionVector, trialNormalTraction, fractureState,
                     normalTractionTolerance, normalDisplacementTolerance, slidingTolerance,
                     slidingCheckTolerance, condConv );
  }

  /**
   * @brief Evaluate the limit tangential traction norm and return the derivative wrt normal traction
   * @param[in] k the cell index
   * @param[in] normalTraction the normal traction
   * @param[out] dLimitTangentialTractionNorm_dTraction the derivative of the limit tangential traction norm wrt normal traction
   * @return the limit tangential traction norm
   */
  GEOS_HOST_DEVICE
  inline
  virtual real64 computeLimitTangentialTractionNorm( localIndex const k,
                                                     real64 const & normalTraction,
                                                     real64 & dLimitTangentialTractionNorm_dTraction ) const
  {
    GEOS_UNUSED_VAR( k, normalTraction );
    dLimitTangentialTractionNorm_dTraction = 0.0;
    return 0;
  }

protected:

  /// Threshold on the normal displacement jump used by updateFractureState to decide whether an element is open.
  real64 m_displacementJumpThreshold;

};


/**
 * @class FrictionBase
 * @brief Base class of the friction laws (frictionless, Coulomb, rate and state) of the contact solvers.
 *
 * The law gives the limit tangential traction, the fracture state and, for the augmented Lagrangian solver, the
 * return mapping of the traction. The enforcement algorithm itself (Lagrange multipliers, augmented Lagrangian,
 * penalty) is in the solvers. See FrictionBaseUpdates for the sign conventions.
 */
class FrictionBase : public ConstitutiveBase
{
public:

  /**
   * @brief The standard data repository constructor
   * @param name The name of the relation in the data repository
   * @param parent The name of the parent Group that holds this relation object.
   */
  FrictionBase( string const & name,
                Group * const parent );

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = FrictionBaseUpdates;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const;

  /**
   * @brief Structure to hold scoped key names
   */
  struct viewKeyStruct : public ConstitutiveBase::viewKeyStruct
  {
    /// @return string/key for the displacement jump threshold value
    static constexpr char const * displacementJumpThresholdString() { return "displacementJumpThreshold"; }
  };

protected:

  /// Threshold on the normal displacement jump used by updateFractureState to decide whether an element is open.
  real64 m_displacementJumpThreshold;

};

} /* namespace constitutive */

} /* namespace geos */

#endif /* GEOS_CONSTITUTIVE_CONTACT_FRICTIONBASE_HPP_ */
