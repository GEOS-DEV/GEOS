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
 *  @file ExplicitRateAndStateKernels.hpp
 */

#ifndef GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_KERNELS_EXPLICITRATEANDSTATEKERNELS_HPP_
#define GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_KERNELS_EXPLICITRATEANDSTATEKERNELS_HPP_

#include "RateAndStateKernelsBase.hpp"
#include "denseLinearAlgebra/denseLASolvers.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"

namespace geos
{

namespace rateAndStateKernels
{

/**
 * @class ExplicitRateAndStateKernel
 * @brief Solves for the slip rate of each fault element at fixed traction and state
 * @tparam FRICTION_LAW_TYPE the rate-and-state friction law type
 * @details Used by the explicit (Runge-Kutta) solver, where the state variable Psi is integrated
 * separately by the Runge-Kutta kernels and is fixed here. The only unknown is the slip rate V, and the scalar
 * residual is the quasi-dynamic force balance
 *   F( V ) = |tau| - eta * V - sigma_n * mu( V, Psi ),   dF/dV = -eta - sigma_n * dmu/dV,
 * with tau the shear traction vector, eta the shear impedance, sigma_n the normal traction (positive in compression)
 * and mu the friction coefficient of constitutive::RateAndStateFriction.
 * Only the upper end of the bracket [0, |tau| / eta] is enforced: a slip rate above it, before or after a Newton
 * update, is reset to half of it (the factor 0.5; its origin is not documented). No lower bound is applied.
 */
template< typename FRICTION_LAW_TYPE >
class ExplicitRateAndStateKernel
{
public:

  /**
   * @brief Constructor
   * @param subRegion the fault subregion
   * @param frictionLaw the rate-and-state friction law
   * @param shearImpedance the shear impedance (radiation damping coefficient)
   */
  ExplicitRateAndStateKernel( SurfaceElementSubRegion & subRegion,
                              FRICTION_LAW_TYPE const & frictionLaw,
                              real64 const shearImpedance ):
    m_slipRate( subRegion.getField< fields::rateAndState::slipRate >() ),
    m_stateVariable( subRegion.getField< fields::rateAndState::stateVariable >() ),
    m_normalTraction( subRegion.getField< fields::rateAndState::normalTraction >() ),
    m_shearTraction( subRegion.getField< fields::rateAndState::shearTraction >() ),
    m_slipVelocity( subRegion.getField< fields::rateAndState::slipVelocity >() ),
    m_shearImpedance( shearImpedance ),
    m_frictionLaw( frictionLaw.createKernelUpdates()  )
  {}

  /**
   * @struct StackVariables
   * @brief Kernel variables located on the stack
   */
  struct StackVariables
  {
public:

    /// Default constructor
    StackVariables() = default;

    /// Derivative of the residual with respect to the slip rate
    real64 jacobian{};
    /// Residual
    real64 rhs{};

  };

  /**
   * @brief Evaluate the residual and its derivative at the current slip rate
   * @param k the fault element index
   * @param dt the time step (unused)
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  void setup( localIndex const k,
              real64 const dt,
              StackVariables & stack ) const
  {
    GEOS_UNUSED_VAR( dt );
    real64 const normalTraction = m_normalTraction[k];
    real64 const shearTractionMagnitude = LvArray::tensorOps::l2Norm< 2 >( m_shearTraction[k] );

    // Slip rate is bracketed between [0, shear traction magnitude / shear impedance]
    // If slip rate is outside the bracket, re-initialize to the middle value
    real64 const upperBound = shearTractionMagnitude/m_shearImpedance;
    real64 const bracketedSlipRate = m_slipRate[k] > upperBound ? 0.5*upperBound : m_slipRate[k];

    stack.rhs = shearTractionMagnitude - m_shearImpedance *bracketedSlipRate - normalTraction * m_frictionLaw.frictionCoefficient( k, bracketedSlipRate, m_stateVariable[k] );
    stack.jacobian = -m_shearImpedance - normalTraction * m_frictionLaw.dFrictionCoefficient_dSlipRate( k, bracketedSlipRate, m_stateVariable[k] );
  }

  /**
   * @brief Apply one Newton update to the slip rate
   * @param k the fault element index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  void solve( localIndex const k,
              StackVariables & stack ) const
  {
    m_slipRate[k] -= stack.rhs/stack.jacobian;

    // Slip rate is bracketed between [0, shear traction magnitude / shear impedance]
    // Check that the update did not end outside of the bracket.
    real64 const shearTractionMagnitude = LvArray::tensorOps::l2Norm< 2 >( m_shearTraction[k] );
    real64 const upperBound = shearTractionMagnitude/m_shearImpedance;
    if( m_slipRate[k] > upperBound ) m_slipRate[k] = 0.5*upperBound;

  }


  /**
   * @brief Check the convergence of the local Newton iterations
   * @param stack the stack variables
   * @param tol the tolerance on the absolute residual
   * @return a tuple ( converged flag, residual norm )
   */
  GEOS_HOST_DEVICE
  camp::tuple< int, real64 > checkConvergence( StackVariables const & stack,
                                               real64 const tol ) const
  {
    real64 const residualNorm = LvArray::math::abs( stack.rhs );
    int const converged = residualNorm < tol ? 1 : 0;
    camp::tuple< int, real64 > result { converged, residualNorm };
    return result;
  }

  /**
   * @brief Compute the slip velocity vector from the slip rate
   * @param k the fault element index
   */
  GEOS_HOST_DEVICE
  void projectSlipRate( localIndex const k ) const
  {
    real64 const frictionCoefficient = m_frictionLaw.frictionCoefficient( k, m_slipRate[k], m_stateVariable[k] );
    projectSlipRateBase( k, frictionCoefficient, m_shearImpedance, m_normalTraction, m_shearTraction, m_slipRate, m_slipVelocity );
  }

  /**
   * @brief Update the variables after convergence (projects the slip rate)
   * @param k the fault element index
   */
  GEOS_HOST_DEVICE
  void udpateVariables( localIndex const k ) const
  {
    projectSlipRate( k );
  }

  /**
   * @brief Reset the state after a failed solve (nothing to do in this kernel)
   * @param k the fault element index
   */
  GEOS_HOST_DEVICE
  void resetState( localIndex const k ) const
  {
    GEOS_UNUSED_VAR( k );
  }

  /**
   * @brief Performs the kernel launch
   * @details The convergence flag returned by newtonSolve is not checked: after maxNewtonIter iterations the slip
   * rate is used as is, and dt is always returned as accepted.
   * @tparam POLICY the policy used in the RAJA kernels
   * @param subRegion the fault subregion
   * @param kernel the kernel
   * @param dt the time step
   * @param maxNewtonIter the maximum number of Newton iterations
   * @param newtonTol the Newton tolerance
   * @return the time step dt
   */
  template< typename POLICY >
  static real64
  solveRateAndStateEquation( SurfaceElementSubRegion & subRegion,
                             ExplicitRateAndStateKernel & kernel,
                             real64 dt,
                             integer const maxNewtonIter,
                             real64 const newtonTol )
  {
    GEOS_MARK_FUNCTION;

    newtonSolve< POLICY >( subRegion, kernel, dt, maxNewtonIter, newtonTol );

    forAll< POLICY >( subRegion.size(), [=] GEOS_HOST_DEVICE ( localIndex const k )
    {
      kernel.projectSlipRate( k );
    } );
    return dt;
  }

private:

  arrayView1d< real64 > const m_slipRate;

  arrayView1d< real64 > const m_stateVariable;

  arrayView1d< real64 const > const m_normalTraction;

  arrayView2d< real64 const > const m_shearTraction;

  arrayView2d< real64 > const m_slipVelocity;

  real64 const m_shearImpedance;

  typename FRICTION_LAW_TYPE::KernelWrapper m_frictionLaw;

};



} /* namespace rateAndStateKernels */

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_INDUCEDSEISMICITY_KERNELS_EXPLICITRATEANDSTATEKERNELS_HPP_ */
