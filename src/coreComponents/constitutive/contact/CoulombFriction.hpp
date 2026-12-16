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
 *  @file CoulombFriction.hpp
 */

#ifndef GEOS_CONSTITUTIVE_CONTACT_COULOMBFRICTION_HPP_
#define GEOS_CONSTITUTIVE_CONTACT_COULOMBFRICTION_HPP_

#include "FrictionBase.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"
#include "physicsSolvers/solidMechanics/contact/FractureState.hpp"
#include "LvArray/src/tensorOps.hpp"

namespace geos
{

namespace constitutive
{

/**
 * @class CoulombFrictionUpdates
 * @brief In-kernel update of the Coulomb friction law with cohesion.
 *
 * Local frame and signs as in FrictionBaseUpdates: index 0 is normal, t_N < 0 in compression, g_N > 0 in opening.
 * The limit tangential traction is tau_lim = c - mu * t_N, with c the cohesion and mu the friction coefficient.
 *
 * Lagrange multiplier and embedded fracture solvers (computeShearTraction, updateFractureState, updateElasticSlip):
 * - Stick: t_T = k_s * ( dg_T + g_T^el ), with dg_T = g_T - g_T^n the slip increment over the time step, g_T^el the
 *   stored elastic slip and k_s the shear stiffness;
 * - Slip: t_T = tau_lim * dg_T / |dg_T|, a traction on the Coulomb limit in the direction of the slip increment;
 * - updateFractureState: Open if g_N > -displacementJumpThreshold, else Stick if |t_T| < tau_lim, else Slip.
 *
 * Augmented Lagrangian solver (updateTraction, updateTractionOnly, constraintCheck): a return mapping of the
 * trial traction, see the comments in the body of updateTraction.
 */
class CoulombFrictionUpdates : public FrictionBaseUpdates
{
public:
  /**
   * @brief Constructor.
   * @param displacementJumpThreshold threshold on the normal displacement jump above which an element is open [m]
   * @param shearStiffness shear stiffness used to compute the elastic slip [Pa/m]
   * @param cohesion cohesion of each fracture element [Pa]
   * @param frictionCoefficient friction coefficient of each fracture element [-]
   * @param elasticSlip elastic slip of each fracture element, two tangential components [m]
   */
  CoulombFrictionUpdates( real64 const & displacementJumpThreshold,
                          real64 const & shearStiffness,
                          arrayView1d< real64 const > const & cohesion,
                          arrayView1d< real64 const > const & frictionCoefficient,
                          arrayView2d< real64 > const & elasticSlip )
    : FrictionBaseUpdates( displacementJumpThreshold ),
    m_shearStiffness( shearStiffness ),
    m_cohesion( cohesion ),
    m_frictionCoefficient( frictionCoefficient ),
    m_elasticSlip( elasticSlip )
  {}

  /// Default copy constructor
  CoulombFrictionUpdates( CoulombFrictionUpdates const & ) = default;

  /// Default move constructor
  CoulombFrictionUpdates( CoulombFrictionUpdates && ) = default;

  /// Deleted default constructor
  CoulombFrictionUpdates() = delete;

  /// Deleted copy assignment operator
  CoulombFrictionUpdates & operator=( CoulombFrictionUpdates const & ) = delete;

  /// Deleted move assignment operator
  CoulombFrictionUpdates & operator=( CoulombFrictionUpdates && ) =  delete;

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
                                                     real64 & dLimitTangentialTractionNorm_dTraction ) const override final;

  GEOS_HOST_DEVICE
  inline
  virtual void computeShearTraction( localIndex const k,
                                     arraySlice1d< real64 const > const & oldDispJump,
                                     arraySlice1d< real64 const > const & dispJump,
                                     integer const & fractureState,
                                     arraySlice1d< real64 > const & tractionVector,
                                     arraySlice2d< real64 > const & dTractionVector_dJump ) const override final;

  GEOS_HOST_DEVICE
  inline
  virtual void updateFractureState( localIndex const k,
                                    arraySlice1d< real64 const > const & dispJump,
                                    arraySlice1d< real64 const > const & tractionVector,
                                    integer & fractureState ) const override final;

  GEOS_HOST_DEVICE
  inline
  virtual void updateElasticSlip( localIndex const k,
                                  arraySlice1d< real64 const > const & dispJump,
                                  arraySlice1d< real64 const > const & oldDispJump,
                                  arraySlice1d< real64 const > const & tractionVector,
                                  integer const & fractureState ) const override final;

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
                               real64 ( &dTraction_dDispJump )[3][3],
                               real64 ( &tractionNew )[3],
                               integer & fractureState ) const override final;


  GEOS_HOST_DEVICE
  inline
  virtual void updateTractionOnly( localIndex const k,
                                   arraySlice1d< real64 const > const & dispJump,
                                   arraySlice1d< real64 const > const & deltaDispJump,
                                   arraySlice1d< real64 const > const & penalty,
                                   arraySlice1d< real64 const > const & traction,
                                   arraySlice1d< real64 > const & tractionNew ) const override final;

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
                                integer & condConv ) const override final;

private:
  /// The shear stiffness
  real64 m_shearStiffness;

  /// The cohesion for each upper level dimension (i.e. cell) of *this
  arrayView1d< real64 const > m_cohesion;

  /// The friction coefficient for each upper level dimension (i.e. cell) of *this
  arrayView1d< real64 const > m_frictionCoefficient;

  /// The elastic slip for each upper level dimension (i.e. cell) of *this
  arrayView2d< real64 > m_elasticSlip;
};


/**
 * @class CoulombFriction
 * @brief Coulomb friction law with cohesion: |t_T| <= c - mu * t_N, with t_N negative in compression.
 *
 * Cohesion and friction coefficient are fields on the fracture elements. The shear stiffness is only used by the
 * stick branch of computeShearTraction. See CoulombFrictionUpdates for the kernel-side formulas.
 */
class CoulombFriction : public FrictionBase
{
public:

  /**
   * constructor
   * @param[in] name name of the instance in the catalog
   * @param[in] parent the group which contains this instance
   */
  CoulombFriction( string const & name, Group * const parent );

  /**
   * @brief Name under which the model is registered in the catalog.
   * @return the catalog name
   */
  static string catalogName() { return "Coulomb"; }

  /**
   * @brief Get the catalog name of this model.
   * @return the catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }

  /**
   * @brief Allocate the constitutive data (elastic slip with two tangential components).
   * @param parent group holding the constitutive data
   * @param numPts number of quadrature points
   */
  virtual void allocateConstitutiveData( dataRepository::Group & parent,
                                         localIndex const numPts ) override final;

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = CoulombFrictionUpdates;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelUpdates() const;

  /**
   * @brief Set of "char const *" and keys for data specified in this class.
   */
  struct viewKeyStruct : public FrictionBase::viewKeyStruct
  {
    /// @return string/key for shear stiffness
    static constexpr char const * shearStiffnessString() { return "shearStiffness"; }

    /// @return string/key for the elastic slip
    static constexpr char const * elasticSlipString() { return "elasticSlip"; }

    /// @return string/key for the default cohesion
    static constexpr char const * defaultCohesionString() { return "defaultCohesion"; }

    /// @return string/key for the default friction coefficient
    static constexpr char const * defaultFrictionCoefficientString() { return "defaultFrictionCoefficient"; }
  };

protected:

  /// Check that the default cohesion and friction coefficient are not negative and apply them as field defaults
  virtual void postInputInitialization() override;

  /// Check that the cohesion and friction coefficient fields are not negative after the initial conditions
  virtual void initializePostInitialConditionsPreSubGroups() override;

private:

  /// The shear stiffness
  real64 m_shearStiffness;

  /// The cohesion for each upper level dimension (i.e. cell) of *this
  array1d< real64 > m_cohesion;

  /// The friction coefficient for each upper level dimension (i.e. cell) of *this
  array1d< real64 > m_frictionCoefficient;

  /// Elastic slip
  array2d< real64 > m_elasticSlip;

  /// Default cohesion value
  real64 m_defaultCohesion;

  /// Default friction coefficient value
  real64 m_defaultFrictionCoefficient;

};


GEOS_HOST_DEVICE
real64 CoulombFrictionUpdates::computeLimitTangentialTractionNorm( localIndex const k,
                                                                   real64 const & normalTraction,
                                                                   real64 & dLimitTangentialTractionNorm_dTraction ) const
{
  dLimitTangentialTractionNorm_dTraction = -m_frictionCoefficient[k];
  return ( m_cohesion[k] - normalTraction * m_frictionCoefficient[k] );
}


GEOS_HOST_DEVICE
inline void CoulombFrictionUpdates::computeShearTraction( localIndex const k,
                                                          arraySlice1d< real64 const > const & oldDispJump,
                                                          arraySlice1d< real64 const > const & dispJump,
                                                          integer const & fractureState,
                                                          arraySlice1d< real64 > const & tractionVector,
                                                          arraySlice2d< real64 > const & dTractionVector_dJump ) const
{
  using namespace fields::contact;

  // Compute the slip
  real64 const slip[2] = { dispJump[1] - oldDispJump[1],
                           dispJump[2] - oldDispJump[2] };

  switch( fractureState )
  {
    case FractureState::Stick:
    {
      // Elastic tangential deformation

      real64 const tau[2] = { m_shearStiffness * ( slip[0] + m_elasticSlip[k][0] ),
                              m_shearStiffness * ( slip[1] + m_elasticSlip[k][1] ) };

      // Tangential components of the traction are equal to tau
      tractionVector[1] = tau[0];
      tractionVector[2] = tau[1];

      dTractionVector_dJump[1][1] = m_shearStiffness;
      dTractionVector_dJump[2][2] = m_shearStiffness;

      break;
    }
    case FractureState::Slip:
    {
      // Plastic tangential deformation

      real64 dLimitTau_dNormalTraction;
      real64 const limitTau = computeLimitTangentialTractionNorm( k, tractionVector[0],
                                                                  dLimitTau_dNormalTraction );

      real64 const slipNorm = LvArray::tensorOps::l2Norm< 2 >( slip );

      // Tangential components of the traction computed based on the limitTau
      tractionVector[1] = limitTau * slip[0] / slipNorm;
      tractionVector[2] = limitTau * slip[1] / slipNorm;

      dTractionVector_dJump[1][0] = dTractionVector_dJump[0][0] * dLimitTau_dNormalTraction * slip[0] / slipNorm;
      dTractionVector_dJump[1][1] = limitTau * pow( slip[1], 2 )  / pow( LvArray::tensorOps::l2NormSquared< 2 >( slip ), 1.5 );
      dTractionVector_dJump[1][2] = -limitTau * slip[0] * slip[1] / pow( LvArray::tensorOps::l2NormSquared< 2 >( slip ), 1.5 );

      dTractionVector_dJump[2][0] = dTractionVector_dJump[0][0] * dLimitTau_dNormalTraction * slip[1] / slipNorm;
      dTractionVector_dJump[2][1] = -limitTau * slip[0] * slip[1] / pow( LvArray::tensorOps::l2NormSquared< 2 >( slip ), 1.5 );
      dTractionVector_dJump[2][2] = limitTau * pow( slip[0], 2 )  / pow( LvArray::tensorOps::l2NormSquared< 2 >( slip ), 1.5 );

      break;
    }
  }
}

GEOS_HOST_DEVICE
inline void CoulombFrictionUpdates::updateFractureState( localIndex const k,
                                                         arraySlice1d< real64 const > const & dispJump,
                                                         arraySlice1d< real64 const > const & tractionVector,
                                                         integer & fractureState ) const
{
  using namespace fields::contact;

  if( dispJump[0] >  -m_displacementJumpThreshold )
  {
    fractureState = FractureState::Open;
  }
  else
  {
    real64 const tau[2] = { tractionVector[1],
                            tractionVector[2] };
    real64 const tauNorm = LvArray::tensorOps::l2Norm< 2 >( tau );

    real64 dLimitTau_dNormalTraction;
    real64 const limitTau = computeLimitTangentialTractionNorm( k, tractionVector[0],
                                                                dLimitTau_dNormalTraction );

    // Yield function (not necessary but makes it clearer)
    real64 const yield = tauNorm - limitTau;

    if( yield < 0 )
    {
      fractureState = FractureState::Stick;
    }
    else
    {
      fractureState = FractureState::Slip;
    }
  }
}

GEOS_HOST_DEVICE
inline void CoulombFrictionUpdates::updateElasticSlip( localIndex const k,
                                                       arraySlice1d< real64 const > const & dispJump,
                                                       arraySlice1d< real64 const > const & oldDispJump,
                                                       arraySlice1d< real64 const > const & tractionVector,
                                                       integer const & fractureState ) const
{
  using namespace fields::contact;

  if( fractureState == FractureState::Open )
  {
    m_elasticSlip[k][0] = 0.0;
    m_elasticSlip[k][1] = 0.0;
  }
  else
  {
    if( fractureState == FractureState::Stick )
    {
      // The slip is only elastic: we add the full slip to the elastic one
      real64 const slip[2] = { dispJump[1] - oldDispJump[1],
                               dispJump[2] - oldDispJump[2] };
      LvArray::tensorOps::add< 2 >( m_elasticSlip[k], slip );
    }
    else if( fractureState == FractureState::Slip )
    {
      m_elasticSlip[k][0] = tractionVector[1] / m_shearStiffness;
      m_elasticSlip[k][1] = tractionVector[2] / m_shearStiffness;
    }
  }
}

GEOS_HOST_DEVICE
inline void CoulombFrictionUpdates::updateTraction( localIndex const k,
                                                    arraySlice1d< real64 const > const & oldDispJump,
                                                    arraySlice1d< real64 const > const & dispJump,
                                                    arraySlice1d< real64 const > const & penalty,
                                                    arraySlice1d< real64 const > const & traction,
                                                    bool const symmetric,
                                                    bool const fixedLimitTau,
                                                    real64 const normalTractionTolerance,
                                                    real64 const tangentialTractionTolerance,
                                                    real64 ( & dTraction_dDispJump )[3][3],
                                                    real64 ( & tractionNew ) [3],
                                                    integer & fractureState ) const
{

  using namespace fields::contact;

  // Return mapping of the augmented Lagrangian method, in the local frame (0 normal, 1 and 2 tangential).
  // Inputs: traction = multiplier t^k of the current augmented Lagrangian iteration, dispJump = g, oldDispJump =
  // g^n at the beginning of the time step, penalty[0] = k_N and penalty[1] = k_T (penalty layout in
  // SolidMechanicsAugmentedLagrangianContact).
  //
  // 1. Trial traction. The normal part uses the total normal jump, since the target is g_N = 0 in contact; the
  //    tangential part uses the slip increment over the time step:
  //      tTrial_N = t_N + k_N * g_N,   tTrial_T = t_T + k_T * ( g_T - g_T^n ).
  // 2. Normal part: Open (new t_N = 0) if tTrial_N > normalTractionTolerance, else new t_N = tTrial_N.
  // 3. Limit tau_lim = c - mu * t_N, evaluated with the multiplier t_N if fixedLimitTau, else with the new t_N.
  // 4. Tangential part, with psi = min( |tTrial_T| / tau_lim, 1 ):
  //      new t_T = psi * tau_lim * tTrial_T / |tTrial_T|,
  //    i.e. tTrial_T itself if it is inside the Coulomb cone (Stick) and its projection on the cone otherwise
  //    (Slip). Two degenerate cases: |tTrial_T| <= tangentialTractionTolerance keeps tTrial_T (first iteration,
  //    where t and g are zero), tau_lim <= tangentialTractionTolerance gives Slip with new t_T = 0, or tTrial_T if
  //    fixedLimitTau.
  //
  // Sign of dTraction_dDispJump: it holds the derivative with the sign used by the ALM kernels, which assemble the
  // traction term of the residual as -A^T R t. Its normal entry is -k_N while d( new t_N ) / d g_N = +k_N, and its
  // tangential block is -k_T times the derivative of the projection. The off-diagonal terms [1][0] and [2][0],
  // which come from the dependence of tau_lim on t_N, are only computed when symmetric is false.
  // The commented-out tanh lines are an unused smooth alternative to the min() in psi.

  real64 dLimitTangentialTractionNorm_dTraction = 0.0;
  real64 limitTau = 0.0;

  // Compute the trial traction
  real64 tractionTrial[ 3 ];
  tractionTrial[ 0 ] = traction[0] + penalty[0] * dispJump[0];
  tractionTrial[ 1 ] = traction[1] + penalty[1] * (dispJump[1] - oldDispJump[1]);
  tractionTrial[ 2 ] = traction[2] + penalty[1] * (dispJump[2] - oldDispJump[2]);

  // Compute tangential trial traction norm
  real64 const tau[2] = { tractionTrial[1],
                          tractionTrial[2] };
  real64 const tractionTrialNorm = LvArray::tensorOps::l2Norm< 2 >( tau );

  // If the normal trial traction is above the tolerance (opening)
  fractureState = FractureState::Stick;
  if( tractionTrial[ 0 ] > normalTractionTolerance )
  {
    tractionNew[0] = 0.0;
    dTraction_dDispJump[0][0] = 0.0;
    fractureState = FractureState::Open;
  }
  else
  {
    tractionNew[0] = tractionTrial[0];
    dTraction_dDispJump[0][0] = -penalty[ 0 ];
  }

  // Compute limit Tau
  if( fixedLimitTau )
  {
    limitTau = computeLimitTangentialTractionNorm( k, traction[0],
                                                   dLimitTangentialTractionNorm_dTraction );
  }
  else
  {
    limitTau = computeLimitTangentialTractionNorm( k, tractionNew[0],
                                                   dLimitTangentialTractionNorm_dTraction );
  }

  if( tractionTrialNorm <= tangentialTractionTolerance )
  {
    // It is needed for the first iteration (both t and u are equal to zero)
    dTraction_dDispJump[1][1] = -penalty[1];
    dTraction_dDispJump[2][2] = -penalty[1];

    tractionNew[1] = tractionTrial[1];
    tractionNew[2] = tractionTrial[2];

    if( fractureState != FractureState::Open )
    {
      fractureState =  FractureState::Stick;
    }
  }
  else if( limitTau <= tangentialTractionTolerance )
  {
    dTraction_dDispJump[1][1] = 0.0;
    dTraction_dDispJump[2][2] = 0.0;

    tractionNew[1] = (fixedLimitTau) ? tractionTrial[1] : 0.0;
    tractionNew[2] = (fixedLimitTau) ? tractionTrial[2] : 0.0;

    if( fractureState != FractureState::Open )
    {
      fractureState =  FractureState::Slip;
    }
  }
  else
  {
    // Compute psi and dpsi
    //real64 const psi = std::tanh( tractionTrialNorm/limitTau );
    //real64 const dpsi = 1.0-std::pow(psi,2);
    real64 const psi = ( tractionTrialNorm > limitTau) ? 1.0 : tractionTrialNorm/limitTau;
    real64 const dpsi = ( tractionTrialNorm > limitTau) ? 0.0 : 1.0;

    if( fractureState != FractureState::Open )
    {
      fractureState = ( tractionTrialNorm > limitTau) ? FractureState::Slip : FractureState::Stick;
    }

    // Two symmetric 2x2 matrices
    real64 dNormTTdgT[ 3 ];
    dNormTTdgT[ 0 ] = tractionTrial[ 1 ] * tractionTrial[ 1 ];
    dNormTTdgT[ 1 ] = tractionTrial[ 2 ] * tractionTrial[ 2 ];
    dNormTTdgT[ 2 ] = tractionTrial[ 1 ] * tractionTrial[ 2 ];

    real64 dTdgT[ 3 ];
    dTdgT[ 0 ] = (tractionTrialNorm * tractionTrialNorm - dNormTTdgT[0]);
    dTdgT[ 1 ] = (tractionTrialNorm * tractionTrialNorm - dNormTTdgT[1]);
    dTdgT[ 2 ] = -dNormTTdgT[2];

    LvArray::tensorOps::scale< 3 >( dNormTTdgT, 1. / std::pow( tractionTrialNorm, 2 ) );
    LvArray::tensorOps::scale< 3 >( dTdgT, 1. / std::pow( tractionTrialNorm, 3 )  );

    // Compute dTdDispJump
    dTraction_dDispJump[1][1] = -penalty[1] * (
      dpsi * dNormTTdgT[0] +
      psi * dTdgT[0] * limitTau );
    dTraction_dDispJump[2][2] = -penalty[1] * (
      dpsi * dNormTTdgT[1] +
      psi * dTdgT[1] * limitTau );
    dTraction_dDispJump[1][2] = -penalty[1] * (
      dpsi * dNormTTdgT[2] +
      psi * dTdgT[2] * limitTau );
    dTraction_dDispJump[2][1] = dTraction_dDispJump[1][2];

    if( !symmetric )
    {
      // Nonsymetric term
      dTraction_dDispJump[1][0] = -dTraction_dDispJump[0][0] * m_frictionCoefficient[k] *
                                  tractionTrial[1] * (psi/tractionTrialNorm - dpsi/limitTau);
      dTraction_dDispJump[2][0] = -dTraction_dDispJump[0][0] * m_frictionCoefficient[k]  *
                                  tractionTrial[2] * (psi/tractionTrialNorm - dpsi/limitTau);
    }

    LvArray::tensorOps::scale< 3 >( tractionTrial, (psi * limitTau)/tractionTrialNorm );
    tractionNew[1] = tractionTrial[1];
    tractionNew[2] = tractionTrial[2];
  }

}

GEOS_HOST_DEVICE
inline void CoulombFrictionUpdates::updateTractionOnly( localIndex const k,
                                                        arraySlice1d< real64 const > const & dispJump,
                                                        arraySlice1d< real64 const > const & deltaDispJump,
                                                        arraySlice1d< real64 const > const & penalty,
                                                        arraySlice1d< real64 const > const & traction,
                                                        arraySlice1d< real64 > const & tractionNew ) const
{

  // TODO: Pass this tol as an argument or define a new class member
  real64 const zero = LvArray::NumericLimits< real64 >::epsilon;

  // Same trial traction and projection on the Coulomb cone as updateTraction, without the derivatives, with the
  // slip increment passed as deltaDispJump, the limit always evaluated with the trial normal traction, and the
  // normal component left at its trial value even when it is tensile.
  tractionNew[0] = traction[0] + penalty[0] * dispJump[0];
  tractionNew[1] = traction[1] + penalty[1] * deltaDispJump[1];
  tractionNew[2] = traction[2] + penalty[1] * deltaDispJump[2];

  real64 const tau[2] = { tractionNew[1],
                          tractionNew[2] };
  real64 const currentTau = LvArray::tensorOps::l2Norm< 2 >( tau );

  real64 dLimitTangentialTractionNorm_dTraction = 0.0;
  real64 const limitTau = computeLimitTangentialTractionNorm( k, tractionNew[0],
                                                              dLimitTangentialTractionNorm_dTraction );

  // Compute psi
  real64 psi;
  if( limitTau < zero )
  {
    psi = 1.0;
  }
  else
  {
    //psi = std::tanh(currentTau / limitTau);
    psi = (currentTau > limitTau ) ? 1.0 : currentTau/limitTau;
  }

  // Compute the new tangential traction
  if( limitTau > zero && currentTau > zero )
  {
    tractionNew[1] *= limitTau * psi / currentTau;
    tractionNew[2] *= limitTau * psi / currentTau;
  }
  else
  {
    tractionNew[1] *= 0.0;
    tractionNew[2] *= 0.0;
  }
}

GEOS_HOST_DEVICE
inline void CoulombFrictionUpdates::constraintCheck( localIndex const k,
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
  using namespace fields::contact;

  // Convergence check of the augmented Lagrangian iterations. condConv = 0: constraints satisfied;
  // 1: an element that is not Open has a tensile normal traction or an opening jump beyond the tolerance;
  // 2: interpenetration beyond the tolerance; 3: a Stick element slides more than slidingTolerance;
  // 4: the tangential traction exceeds the Coulomb limit by more than the relative slidingCheckTolerance.
  // The later cases overwrite the earlier ones, so condConv reports the last violated condition.

  // Compute the slip
  real64 const deltaDisp[2] = { deltaDispJump[1],
                                deltaDispJump[2] };

  real64 const deltaDispNorm = LvArray::tensorOps::l2Norm< 2 >( deltaDisp );

  // Compute current Tau and limit Tau
  real64 const tau[2] = { tractionVector[1],
                          tractionVector[2] };
  real64 const currentTau = LvArray::tensorOps::l2Norm< 2 >( tau );

  // A tensile trial normal traction (updated from the current jump) detects the opening the stored
  // traction lags behind, which would otherwise be misreported as slip
  real64 const normalTraction = ( trialNormalTraction >= normalTractionTolerance ) ? trialNormalTraction : tractionVector[0];

  real64 dLimitTangentialTractionNorm_dTraction = 0.0;
  real64 const limitTau = computeLimitTangentialTractionNorm( k, normalTraction,
                                                              dLimitTangentialTractionNorm_dTraction );

  condConv = 0;
  // Case 1: if it is open
  if( normalTraction >= normalTractionTolerance )
  {
    if( fractureState != FractureState::Open )
    {
      condConv = 1;
    }
  }
  else
  {
    // Case 2: normal jump beyond tolerance on a closed element: opening (gN > 0, reported
    // with Case 1) or compenetration (gN < 0)
    if(( LvArray::math::abs( dispJump[0] ) > normalDisplacementTolerance ) &&
       (fractureState != FractureState::Open))
    {
      condConv = ( dispJump[0] > 0.0 ) ? 1 : 2;
    }
    // Case 2bis: an open element that has closed beyond the tolerance (interpenetration) must be
    // flagged too, otherwise the configuration is deemed converged and it can never go back to contact
    if( fractureState == FractureState::Open &&
        dispJump[0] < -normalDisplacementTolerance )
    {
      condConv = 2;
    }
    // Case 3: it is stick and dg is greater than 0
    if( fractureState == FractureState::Stick &&
        deltaDispNorm > slidingTolerance )
    {
      condConv = 3;
    }

    // Case 4: the elastic tangential traction is greater than the limit
    if( currentTau > (LvArray::math::abs( limitTau ) * (1.0 + slidingCheckTolerance)) )
    {
      condConv = 4;
    }
  }
}

} /* namespace constitutive */

} /* namespace geos */

#endif /* GEOS_CONSTITUTIVE_CONTACT_COULOMBFRICTION_HPP_ */
