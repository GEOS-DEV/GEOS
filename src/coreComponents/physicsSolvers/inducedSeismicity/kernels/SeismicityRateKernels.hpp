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

#ifndef GEOS_PHYSICSSOLVERS_SEISMICITYRATEKERNELS_HPP_
#define GEOS_PHYSICSSOLVERS_SEISMICITYRATEKERNELS_HPP_

#include "common/DataTypes.hpp"
#include "common/GEOS_RAJA_Interface.hpp"
#include "physicsSolvers/inducedSeismicity/inducedSeismicityFields.hpp"
#include "physicsSolvers/fluidFlow/FlowSolverBaseFields.hpp"

namespace geos
{

namespace seismicityRateKernels
{
/**
 * @class SeismicityRateKernel
 *
 * @brief Kernel solving the ODE for seismicity rate from Dieterich, 1994
 *
 * @details This kernel finds a solution R(x, t) - the seismicity rate - to the ordinary differential equation (ODE)
 * formulated by Dieterich, 1994 given a certain stressing history. The stressing history is given by the normal and
 * shear tractions projected on the fault orientation at the initial time, the beginning of the time step and the end
 * of the time step, which the SeismicityRate solver computes from its stress solver before calling this kernel.
 *
 * Solving the ODE is currently implemented by computing the closed-form integral solution
 * to the ODE which involves numerical calculation of an integral of a stress functional.
 * We initially solve for the log of the seismicity rate in order to avoid overflow that
 * typically occurs in the exponential of the stress history.
 */
class SeismicityRateKernel
{
public:

  /**
   * @brief Constructor
   * @param subRegion the element subregion holding the projected tractions and the seismicity rate
   */
  SeismicityRateKernel( ElementSubRegionBase & subRegion ):
    m_R( subRegion.getField< fields::inducedSeismicity::seismicityRate >() ),
    m_logDenom( subRegion.getField< fields::inducedSeismicity::logDenom >() ),
    m_sigma_0( subRegion.getField< fields::inducedSeismicity::initialProjectedNormalTraction >() ),
    m_sigma_n( subRegion.getField< fields::inducedSeismicity::projectedNormalTraction_n >() ),
    m_sigma( subRegion.getField< fields::inducedSeismicity::projectedNormalTraction >() ),
    m_tau_0( subRegion.getField< fields::inducedSeismicity::initialProjectedShearTraction >() ),
    m_tau_n( subRegion.getField< fields::inducedSeismicity::projectedShearTraction_n >() ),
    m_tau( subRegion.getField< fields::inducedSeismicity::projectedShearTraction >() )
  {}

  /**
   * @struct StackVariables
   * @brief Kernel variables located on the stack
   */
  struct StackVariables
  {
public:

    /**
     * @brief Constructor
     * @param directEffect the direct effect coefficient
     * @param backgroundStressingRate the background stressing rate
     */
    GEOS_HOST_DEVICE
    StackVariables( real64 const directEffect,
                    real64 const backgroundStressingRate ):
      directEffectValue( directEffect ),
      backgroundStressingRateValue( backgroundStressingRate ),
      effectiveNormalTraction_0( 0.0 ),
      effectiveNormalTraction_n( 0.0 ),
      effectiveNormalTraction( 0.0 )
    {}

    /// Direct effect coefficient
    real64 const directEffectValue;

    /// Background stressing rate
    real64 const backgroundStressingRateValue;

    /// Effective normal traction at the initial time, positive in compression
    real64 effectiveNormalTraction_0;

    /// Effective normal traction at the beginning of the time step, positive in compression
    real64 effectiveNormalTraction_n;

    /// Effective normal traction at the end of the time step, positive in compression
    real64 effectiveNormalTraction;
  };

  /**
   * @brief Set the effective normal tractions, positive in compression, to minus the projected normal tractions
   * @param k the element index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  void setup( localIndex const k,
              StackVariables & stack ) const
  {
    stack.effectiveNormalTraction_0 = -m_sigma_0[k];
    stack.effectiveNormalTraction_n = -m_sigma_n[k];
    stack.effectiveNormalTraction   = -m_sigma[k];
  }

  /**
   * @brief Advance the log of the denominator of the integral solution over one step, and update the seismicity rate
   * @param k the element index
   * @param time_n the time at the beginning of the step
   * @param dt the time step
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  void computeSeismicityRate( localIndex const k,
                              real64 const & time_n,
                              real64 const & dt,
                              StackVariables & stack ) const
  {

    // arguments of stress exponential at current and previous time step
    real64 const g   = ( LvArray::math::abs( m_tau[k] ) + stack.backgroundStressingRateValue*(time_n+dt) ) / ( stack.directEffectValue*stack.effectiveNormalTraction ) -
                       LvArray::math::abs( m_tau_0[k] ) / (stack.directEffectValue * stack.effectiveNormalTraction_0 );

    real64 const g_n = ( LvArray::math::abs( m_tau_n[k] ) + stack.backgroundStressingRateValue*time_n ) / ( stack.directEffectValue*stack.effectiveNormalTraction_n ) -
                       LvArray::math::abs( m_tau_0[k] ) / (stack.directEffectValue*stack.effectiveNormalTraction_0);

    // Compute the difference of the log of the denominator of closed for integral solution.
    // This avoids directly computing the exponential of the current stress state which is more prone to overflow.
    m_logDenom[k] +=
      LvArray::math::log( 1 + dt/(2*(stack.directEffectValue*stack.effectiveNormalTraction_0/stack.backgroundStressingRateValue) ) *
                          ( LvArray::math::exp( g - m_logDenom[k] ) + LvArray::math::exp( g_n - m_logDenom[k] ) ));

    // Convert log seismicity rate to raw value
    m_R[k] = LvArray::math::exp( g - m_logDenom[k] );
  }

protected:

  /// Seismicity rate
  arrayView1d< real64 > m_R;

  /// Log of the denominator of the integral solution
  arrayView1d< real64 > m_logDenom;

  /// Projected normal traction at the initial time
  arrayView1d< real64 const > m_sigma_0;

  /// Projected normal traction at the beginning of the time step
  arrayView1d< real64 const > m_sigma_n;

  /// Projected normal traction at the end of the time step
  arrayView1d< real64 const > m_sigma;

  /// Projected shear traction at the initial time
  arrayView1d< real64 const > m_tau_0;

  /// Projected shear traction at the beginning of the time step
  arrayView1d< real64 const > m_tau_n;

  /// Projected shear traction at the end of the time step
  arrayView1d< real64 const > m_tau;
};

/**
 * @class SeismicityRateKernelPoroelastic
 * @brief Seismicity rate kernel in which the pore pressure is subtracted from the compressive normal traction
 */
class SeismicityRateKernelPoroelastic : public SeismicityRateKernel
{

public:

  /**
   * @brief Constructor
   * @param subRegion the element subregion holding the projected tractions, the pressure and the seismicity rate
   */
  SeismicityRateKernelPoroelastic( ElementSubRegionBase & subRegion ):
    SeismicityRateKernel( subRegion ),
    m_pressure_0( subRegion.getField< fields::flow::initialPressure >() ),
    m_pressure_n( subRegion.getField< fields::flow::pressure_n >() ),
    m_pressure( subRegion.getField< fields::flow::pressure >() )
  {}

  /**
   * @brief Set the effective normal tractions, positive in compression, to minus the projected normal traction minus
   * the pressure
   * @param k the element index
   * @param stack the stack variables
   */
  GEOS_HOST_DEVICE
  void setup( localIndex const k,
              StackVariables & stack ) const
  {
    stack.effectiveNormalTraction_0 = -m_sigma_0[k] - m_pressure_0[k];
    stack.effectiveNormalTraction_n = -m_sigma_n[k] - m_pressure_n[k];
    stack.effectiveNormalTraction   = -m_sigma[k]   - m_pressure[k];
  }

private:

  arrayView1d< real64 const > m_pressure_0;

  arrayView1d< real64 const > m_pressure_n;

  arrayView1d< real64 const > m_pressure;
};


/**
 * @brief Performs the kernel launch
 * @tparam POLICY the policy used in the RAJA kernels
 * @tparam ISPORO whether to subtract the pore pressure from the normal traction
 * @param subRegion the element subregion
 * @param time_n the time at the beginning of the step
 * @param dt the time step
 * @param directEffectValue the direct effect coefficient
 * @param backgroundStressingRateValue the background stressing rate
 */
template< typename POLICY, bool ISPORO >
static void
createAndLaunch( ElementSubRegionBase & subRegion,
                 real64 const time_n,
                 real64 const dt,
                 real64 const directEffectValue,
                 real64 const backgroundStressingRateValue )
{
  GEOS_MARK_FUNCTION;

  using kernelType = std::conditional_t< ISPORO, SeismicityRateKernelPoroelastic, SeismicityRateKernel >;
  kernelType kernel( subRegion );

  forAll< POLICY >( subRegion.size(), [=] GEOS_HOST_DEVICE ( localIndex const k )
  {
    typename kernelType::StackVariables stack( directEffectValue, backgroundStressingRateValue );
    kernel.setup( k, stack );
    kernel.computeSeismicityRate( k, time_n, dt, stack );
  } );
}

} /* namespace seismicityRateKernels */

}/* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_SEISMICITYRATEKERNELS_HPP_ */
