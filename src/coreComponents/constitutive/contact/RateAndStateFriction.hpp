/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2024 TotalEnergies
 * Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2018-2024 Chevron
 * Copyright (c) 2019-     GEOS/GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 *  @file RateAndStateFriction.hpp
 */

#ifndef GEOS_CONSTITUTIVE_CONTACT_RATEANDSTATEFRICTION_HPP_
#define GEOS_CONSTITUTIVE_CONTACT_RATEANDSTATEFRICTION_HPP_

#include "FrictionBase.hpp"
#include "physicsSolvers/solidMechanics/contact/FractureState.hpp"

namespace geos
{

namespace constitutive
{

/**
 * @class RateAndStateFrictionBase
 *
 * Empty tag class used to select the rate-and-state friction models in ConstitutivePassThru.
 */
class RateAndStateFrictionBase {};

/**
 * @class RateAndStateFriction
 * @brief Regularized rate-and-state friction law, with the aging law or the slip law for the state.
 *
 * Unknowns: the slip rate V and a state variable Psi expressed as a friction value. Parameters per element: direct
 * effect a, evolution effect b, characteristic slip distance Dc, reference slip rate V0 and reference friction
 * coefficient mu0.
 * - Friction: mu = a * asinh( V / ( 2 V0 ) * exp( Psi / a ) ). For V / V0 large this is mu = Psi + a * ln( V / V0 ),
 *   since asinh( x ) is close to ln( 2 x ); the asinh form keeps mu finite and odd in V at V = 0.
 * - Aging law (USE_SLIP_LAW false): d Psi / dt = ( b / Dc ) * ( V0 * exp( ( mu0 - Psi ) / b ) - V ).
 * - Slip law (USE_SLIP_LAW true): d Psi / dt = -( V / Dc ) * ( mu - mu0 + ( b - a ) * ln( V / V0 ) ).
 * With Psi = mu0 + b * ln( V0 * theta / Dc ) these are the classical aging and slip laws for a state theta in
 * seconds, d theta / dt = 1 - V theta / Dc and d theta / dt = -( V theta / Dc ) ln( V theta / Dc ); for the slip
 * law, mu is replaced by its large-V form Psi + a ln( V / V0 ).
 * The friction coefficient field starts at mu0. updateFractureState only distinguishes Open (g_N above
 * -displacementJumpThreshold) and Slip, since a rate-and-state fault always slides.
 */
template< typename USE_SLIP_LAW >
class RateAndStateFriction : public FrictionBase
{
public:

  /**
   * constructor
   * @param[in] name name of the instance in the catalog
   * @param[in] parent the group which contains this instance
   */
  RateAndStateFriction( string const & name, Group * const parent );

  /**
   * @brief Name under which the model is registered in the catalog.
   * @return RateAndStateFrictionSlipLaw or RateAndStateFrictionAgingLaw
   */
  static string catalogName()
  {
    if constexpr ( USE_SLIP_LAW::value )
    {
      return "RateAndStateFrictionSlipLaw";
    }
    else
    {
      return "RateAndStateFrictionAgingLaw";
    }
  }

  /**
   * @brief Get the catalog name of this model.
   * @return the catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }

  /// State evolution laws. Not used: the law is selected by the template parameter USE_SLIP_LAW.
  enum class StateEvolutionLawType : integer
  {
    slipLaw, ///< slip law
    agingLaw ///< aging law
  };

  /**
   * @brief Set of "char const *" and keys for data specified in this class.
   */
  struct viewKeyStruct : public FrictionBase::viewKeyStruct
  {
    /// @return string/key for friction coefficient
    static constexpr char const * frictionCoefficientString() { return "frictionCoefficient"; }
    /// @return string/key for Rate and State coefficient a
    static constexpr char const * aCoefficientString() { return "a"; }
    /// @return string/key for Rate and State coefficient b
    static constexpr char const * bCoefficientString() { return "b"; }
    /// @return string/key for Rate and State characteristic length
    static constexpr char const * DcCoefficientString() { return "Dc"; }
    /// @return string/key for reference slip rate
    static constexpr char const * referenceVelocityString() { return "referenceVelocity"; }
    /// @return string/key for reference friction coefficient
    static constexpr char const * referenceFrictionCoefficientString() { return "referenceFrictionCoefficient"; }
    /// @return string/key for the default value of Rate and State coefficient a
    static constexpr char const * defaultACoefficientString() { return "defaultA"; }
    /// @return string/key for the default value of Rate and State coefficient b
    static constexpr char const * defaultBCoefficientString() { return "defaultB"; }
    /// @return string/key for the default value of Rate and State characteristic length
    static constexpr char const * defaultDcCoefficientString() { return "defaultDc"; }
    /// @return string/key for the default value of reference slip rate
    static constexpr char const * defaultReferenceVelocityString() { return "defaultReferenceVelocity"; }
    /// @return string/key for the default value of reference friction coefficient
    static constexpr char const * defaultReferenceFrictionCoefficientString() { return "defaultReferenceFrictionCoefficient"; }
  };

  /**
   * @class KernelWrapper
   * @brief In-kernel update of the rate-and-state friction law.
   */
  class KernelWrapper : public FrictionBaseUpdates
  {
public:
    /**
     * @brief Constructor.
     * @param displacementJumpThreshold threshold on the normal displacement jump [m]
     * @param frictionCoefficient friction coefficient of each fracture element, updated by frictionCoefficient() [-]
     * @param a direct effect coefficient a of each element [-]
     * @param b evolution effect coefficient b of each element [-]
     * @param Dc characteristic slip distance Dc of each element [m]
     * @param V0 reference slip rate V0 of each element [m/s]
     * @param mu0 reference friction coefficient mu0 of each element [-]
     */
    KernelWrapper( real64 const displacementJumpThreshold,
                   arrayView1d< real64 > frictionCoefficient,
                   arrayView1d< real64 const > a,
                   arrayView1d< real64 const > b,
                   arrayView1d< real64 const > Dc,
                   arrayView1d< real64 const > V0,
                   arrayView1d< real64 const > mu0 )
      : FrictionBaseUpdates( displacementJumpThreshold ),
      m_frictionCoefficient( frictionCoefficient ),
      m_a( a ),
      m_b( b ),
      m_Dc( Dc ),
      m_V0( V0 ),
      m_mu0( mu0 )
    {}

    /// Default copy constructor
    KernelWrapper( KernelWrapper const & ) = default;

    /// Default move constructor
    KernelWrapper( KernelWrapper && ) = default;

    /// Deleted default constructor
    KernelWrapper() = delete;

    /// Deleted copy assignment operator
    KernelWrapper & operator=( KernelWrapper const & ) = delete;

    /// Deleted move assignment operator
    KernelWrapper & operator=( KernelWrapper && ) =  delete;

    /**
     * @brief Get the direct effect coefficient.
     * @param k index of the fracture element
     * @return a [-]
     */
    GEOS_HOST_DEVICE
    real64 getACoefficient( localIndex const k ) const { return m_a[k]; }

    /**
     * @brief Get the evolution effect coefficient.
     * @param k index of the fracture element
     * @return b [-]
     */
    GEOS_HOST_DEVICE
    real64 getBCoefficient( localIndex const k ) const { return m_b[k]; }

    /**
     * @brief Get the characteristic slip distance.
     * @param k index of the fracture element
     * @return Dc [m]
     */
    GEOS_HOST_DEVICE
    real64 getDcCoefficient( localIndex const k ) const { return m_Dc[k]; }

    GEOS_HOST_DEVICE
    inline
    virtual void updateFractureState( localIndex const k,
                                      arraySlice1d< real64 const > const & dispJump,
                                      arraySlice1d< real64 const > const & tractionVector,
                                      integer & fractureState ) const override final;

    /**
     * @brief Compute the friction coefficient mu = a * asinh( V / ( 2 V0 ) * exp( Psi / a ) ) and store it.
     * @param k index of the fracture element
     * @param slipRate slip rate V [m/s]
     * @param stateVariable state variable Psi [-]
     * @return the friction coefficient [-]
     */
    GEOS_HOST_DEVICE
    inline real64 frictionCoefficient( localIndex const k,
                                       real64 const slipRate,
                                       real64 const stateVariable ) const;

    /**
     * @brief Derivative of the friction coefficient with respect to the slip rate.
     * @param k index of the fracture element
     * @param slipRate slip rate V [m/s]
     * @param stateVariable state variable Psi [-]
     * @return d mu / d V [s/m]
     */
    GEOS_HOST_DEVICE
    inline real64 dFrictionCoefficient_dSlipRate( localIndex const k,
                                                  real64 const slipRate,
                                                  real64 const stateVariable ) const;

    /**
     * @brief Derivative of the friction coefficient with respect to the state variable.
     * @param k index of the fracture element
     * @param slipRate slip rate V [m/s]
     * @param stateVariable state variable Psi [-]
     * @return d mu / d Psi [-]
     */
    GEOS_HOST_DEVICE
    inline real64 dFrictionCoefficient_dStateVariable( localIndex const k,
                                                       real64 const slipRate,
                                                       real64 const stateVariable ) const;

    /**
     * @brief Rate of change of the state variable, d Psi / dt, from the slip law or the aging law.
     * @param k index of the fracture element
     * @param slipRate slip rate V [m/s]
     * @param stateVariable state variable Psi [-]
     * @return d Psi / dt [1/s]
     */
    GEOS_HOST_DEVICE
    inline real64 stateEvolution( localIndex const k,
                                  real64 const slipRate,
                                  real64 const stateVariable ) const;

    /**
     * @brief Derivative of the state evolution rate with respect to the state variable.
     * @param k index of the fracture element
     * @param slipRate slip rate V [m/s]
     * @param stateVariable state variable Psi [-]
     * @return d( d Psi / dt ) / d Psi [1/s]
     */
    GEOS_HOST_DEVICE
    inline real64 dStateEvolution_dStateVariable( localIndex const k,
                                                  real64 const slipRate,
                                                  real64 const stateVariable ) const;

    /**
     * @brief Derivative of the state evolution rate with respect to the slip rate.
     * @param k index of the fracture element
     * @param slipRate slip rate V [m/s]
     * @param stateVariable state variable Psi [-]
     * @return d( d Psi / dt ) / d V [1/m]
     */
    GEOS_HOST_DEVICE
    inline real64 dStateEvolution_dSlipRate( localIndex const k,
                                             real64 const slipRate,
                                             real64 const stateVariable ) const;
private:
    /// The friction coefficient
    arrayView1d< real64 > m_frictionCoefficient;

    /// Rate and State coefficient a
    arrayView1d< real64 const > m_a;

    /// Rate and State coefficient b
    arrayView1d< real64 const > m_b;

    /// Rate and State characteristic length
    arrayView1d< real64 const > m_Dc;

    /// Rate and State reference velocity
    arrayView1d< real64 const > m_V0;

    /// Rate and State reference friction coefficient
    arrayView1d< real64 const > m_mu0;

    /// State evolution law type, never set nor read: the law is selected by the template parameter USE_SLIP_LAW
    StateEvolutionLawType m_stateEvolutionLawType;
  };

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelUpdates() const;

protected:

  /// Apply the default values of a, b, Dc, V0 and mu0 to their fields; the friction coefficient starts at mu0
  virtual void postInputInitialization() override;

private:

  /// The friction coefficient for each upper level dimension (i.e. cell) of *this
  array1d< real64 > m_frictionCoefficient;

  /// Rate and State coefficient a
  array1d< real64 > m_a;

  /// Rate and State coefficient b
  array1d< real64 > m_b;

  /// Rate and State characteristic length
  array1d< real64 > m_Dc;

  /// Rate and State reference velocity
  array1d< real64 > m_V0;

  /// Rate and State reference friction coefficient
  array1d< real64 > m_mu0;

  ///  Default value of Rate and State coefficient a
  real64 m_defaultA;
  /// Default value of Rate and State coefficient b
  real64 m_defaultB;

  ///  Default value of Rate and State characteristic length
  real64 m_defaultDc;

  ///  Default value of Rate and State reference velocity
  real64 m_defaultV0;

  /// Default value of Rate and State reference friction coefficient
  real64 m_defaultMu0;

};

template< typename USE_SLIP_LAW >
GEOS_HOST_DEVICE
inline void RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper::updateFractureState( localIndex const k,
                                                                                      arraySlice1d< real64 const > const & dispJump,
                                                                                      arraySlice1d< real64 const > const & tractionVector,
                                                                                      integer & fractureState ) const
{

  GEOS_UNUSED_VAR( k, tractionVector );
  using namespace fields::contact;

  if( dispJump[0] >  -m_displacementJumpThreshold )
  {
    fractureState = FractureState::Open;
  }
  else
  {
    fractureState = FractureState::Slip;
  }
}


template< typename USE_SLIP_LAW >
GEOS_HOST_DEVICE
inline real64 RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper::frictionCoefficient( localIndex const k,
                                                                                        real64 const slipRate,
                                                                                        real64 const stateVariable ) const
{

  real64 const arg = ( slipRate / (2 * m_V0[k]) ) * LvArray::math::exp( stateVariable / m_a[k] );
  m_frictionCoefficient[k]  = m_a[k] * LvArray::math::asinh( arg );

  return m_frictionCoefficient[k];
}

template< typename USE_SLIP_LAW >
GEOS_HOST_DEVICE
inline real64 RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper::dFrictionCoefficient_dSlipRate( localIndex const k,
                                                                                                   real64 const slipRate,
                                                                                                   real64 const stateVariable ) const
{

  real64 const arg = ( slipRate / (2 * m_V0[k]) ) * LvArray::math::exp( stateVariable / m_a[k] );

  return ( m_a[k] * LvArray::math::exp( stateVariable / m_a[k] ) ) / (2 * m_V0[k] * LvArray::math::sqrt( 1 + arg * arg ));
}

template< typename USE_SLIP_LAW >
GEOS_HOST_DEVICE
inline real64 RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper::dFrictionCoefficient_dStateVariable( localIndex const k,
                                                                                                        real64 const slipRate,
                                                                                                        real64 const stateVariable ) const
{

  real64 const arg = ( slipRate / (2 * m_V0[k]) ) * LvArray::math::exp( stateVariable / m_a[k] );

  return ( slipRate * LvArray::math::exp( stateVariable / m_a[k] ) ) / (2 * m_V0[k] * LvArray::math::sqrt( 1 + arg * arg ));
}

template< typename USE_SLIP_LAW >
GEOS_HOST_DEVICE
inline real64 RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper::stateEvolution( localIndex const k,
                                                                                   real64 const slipRate,
                                                                                   real64 const stateVariable ) const
{
  if constexpr ( USE_SLIP_LAW::value )
  {
    real64 const mu = frictionCoefficient( k, slipRate, stateVariable );

    return -slipRate / m_Dc[k] * (mu - m_mu0[k] + (m_b[k] - m_a[k]) * LvArray::math::log( slipRate / m_V0[k] ));
  }
  else
  {
    return m_b[k] / m_Dc[k] * ( m_V0[k] *  LvArray::math::exp( ( m_mu0[k] - stateVariable ) / m_b[k] ) - slipRate );
  }
}

template< typename USE_SLIP_LAW >
GEOS_HOST_DEVICE
inline real64 RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper::dStateEvolution_dStateVariable( localIndex const k,
                                                                                                   real64 const slipRate,
                                                                                                   real64 const stateVariable ) const
{
  if constexpr ( USE_SLIP_LAW::value )
  {
    return -slipRate / m_Dc[k] * dFrictionCoefficient_dStateVariable( k, slipRate, stateVariable );
  }
  else
  {
    return -m_V0[k] / m_Dc[k] * LvArray::math::exp( ( m_mu0[k] - stateVariable ) / m_b[k] );
  }
}

template< typename USE_SLIP_LAW >
GEOS_HOST_DEVICE
inline real64 RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper::dStateEvolution_dSlipRate( localIndex const k,
                                                                                              real64 const slipRate,
                                                                                              real64 const stateVariable ) const
{
  if constexpr ( USE_SLIP_LAW::value )
  {
    real64 const part1 =  frictionCoefficient( k, slipRate, stateVariable ) - m_mu0[k] + (m_b[k] - m_a[k]) * LvArray::math::log( slipRate / m_V0[k] );

    real64 const part2 = dFrictionCoefficient_dSlipRate( k, slipRate, stateVariable ) * slipRate + (m_b[k] - m_a[k]);

    return -1.0 / m_Dc[k] * ( part1 + part2 );
  }
  else
  {
    GEOS_UNUSED_VAR( slipRate, stateVariable );
    return -m_b[k] / m_Dc[k];
  }
}

template< typename USE_SLIP_LAW >
typename RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper RateAndStateFriction< USE_SLIP_LAW >::createKernelUpdates() const
{

  return typename RateAndStateFriction< USE_SLIP_LAW >::KernelWrapper ( m_displacementJumpThreshold,
                                                                        m_frictionCoefficient, m_a, m_b,
                                                                        m_Dc, m_V0, m_mu0 );
}

} /* namespace constitutive */

} /* namespace geos */

#endif /* GEOS_CONSTITUTIVE_CONTACT_RATEANDSTATEFRICTION_HPP_ */
