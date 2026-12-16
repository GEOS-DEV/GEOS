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
 * @file SlipDependentPermeability.hpp
 */

#ifndef GEOS_CONSTITUTIVE_PERMEABILITY_SLIPDEPENDENTPERMEABILITY_HPP_
#define GEOS_CONSTITUTIVE_PERMEABILITY_SLIPDEPENDENTPERMEABILITY_HPP_

#include "constitutive/permeability/PermeabilityBase.hpp"


namespace geos
{
namespace constitutive
{

/**
 * @class SlipDependentPermeabilityUpdate
 * @brief Kernel wrapper of SlipDependentPermeability: fracture permeability that grows with the tangential slip.
 */
class SlipDependentPermeabilityUpdate : public PermeabilityBaseUpdate
{
public:

  /**
   * @brief Constructor.
   * @param permeability permeability of each element and quadrature point [m^2]
   * @param dPerm_dPressure derivative of the permeability with respect to pressure
   * @param dPerm_dDispJump derivative of the permeability with respect to the displacement jump
   * @param shearDispThreshold shear displacement threshold s_t [m]
   * @param maxPermMultiplier maximum permeability multiplier [-]
   * @param initialPermeability permeability at zero slip [m^2]
   */
  SlipDependentPermeabilityUpdate( arrayView3d< real64 > const & permeability,
                                   arrayView3d< real64 > const & dPerm_dPressure,
                                   arrayView4d< real64 > const & dPerm_dDispJump,
                                   real64 const shearDispThreshold,
                                   real64 const maxPermMultiplier,
                                   R1Tensor const & initialPermeability )
    : PermeabilityBaseUpdate( permeability, dPerm_dPressure ),
    m_dPerm_dDispJump( dPerm_dDispJump ),
    m_shearDispThreshold( shearDispThreshold ),
    m_maxPermMultiplier( maxPermMultiplier ),
    m_initialPermeability( initialPermeability )
  {}

  /**
   * @brief Compute the permeability and its derivatives from the displacement jump.
   * @param dispJump displacement jump in the local frame of the fracture element (normal, tangential 1, tangential 2) [m]
   * @param initialPermeability permeability at zero slip [m^2]
   * @param permeability permeability of the quadrature point (output) [m^2]
   * @param dPerm_dDispJump derivative of each permeability component with respect to each jump component (output)
   */
  GEOS_HOST_DEVICE
  void compute( real64 const ( &dispJump )[3],
                R1Tensor const & initialPermeability,
                arraySlice1d< real64 > const & permeability,
                arraySlice2d< real64 > const & dPerm_dDispJump ) const;

  /**
   * @brief Update the permeability of a fracture element from its displacement jump.
   * @param k index of the fracture element
   * @param q index of the quadrature point (unused)
   * @param oldHydraulicAperture hydraulic aperture at the beginning of the time step (unused)
   * @param newHydraulicAperture current hydraulic aperture (unused)
   * @param dHydraulicAperture_dNormalJump derivative of the hydraulic aperture with respect to the normal jump (unused)
   * @param pressure fracture pressure (unused)
   * @param dispJump displacement jump in the local frame (normal, tangential 1, tangential 2) [m]
   * @param traction traction in the local frame (unused)
   */
  GEOS_HOST_DEVICE
  virtual void updateFromApertureAndShearDisplacement( localIndex const k,
                                                       localIndex const q,
                                                       real64 const & oldHydraulicAperture,
                                                       real64 const & newHydraulicAperture,
                                                       real64 const & dHydraulicAperture_dNormalJump,
                                                       real64 const & pressure,
                                                       real64 const ( &dispJump )[3],
                                                       real64 const ( &traction )[3] ) const override
  {
    GEOS_UNUSED_VAR( q, oldHydraulicAperture, newHydraulicAperture, dHydraulicAperture_dNormalJump, traction, pressure );

    compute( dispJump,
             m_initialPermeability,
             m_permeability[k][0],
             m_dPerm_dDispJump[k][0] );
  }

private:

  /// Derivative of fracture permeability to shear displacement jump between fracture surfaces
  arrayView4d< real64 > m_dPerm_dDispJump;

  /// Threshold of shear displacement
  real64 m_shearDispThreshold;

  /// Maximum permeability multiplier
  real64 m_maxPermMultiplier;

  /// Initial permeability tensor
  R1Tensor m_initialPermeability;

};


/**
 * @class SlipDependentPermeability
 * @brief Fracture permeability that increases with the norm s of the tangential displacement jump.
 *
 * Each component i is k_i = k0_i * ( 1 + ( maxPermMultiplier - 1 ) * tanh( 3 s / s_t ) ),
 * with k0 the initial permeability and s_t the shear displacement threshold.
 */
class SlipDependentPermeability : public PermeabilityBase
{
public:

  /**
   * @brief Constructor.
   * @param name name of the model
   * @param parent parent group
   */
  SlipDependentPermeability( string const & name, dataRepository::Group * const parent );

  /**
   * @brief Name under which the model is registered in the catalog.
   * @return the catalog name
   */
  static string catalogName() { return "SlipDependentPermeability"; }

  /**
   * @brief Get the catalog name of this model.
   * @return the catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }

  /**
   * @brief Allocate the constitutive data (one quadrature point per element).
   * @param parent group holding the constitutive data
   * @param numPts number of quadrature points
   */
  virtual void allocateConstitutiveData( dataRepository::Group & parent,
                                         localIndex const numPts ) override;

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = SlipDependentPermeabilityUpdate;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const
  {
    return KernelWrapper( m_permeability,
                          m_dPerm_dPressure,
                          m_dPerm_dDispJump,
                          m_shearDispThreshold,
                          m_maxPermMultiplier,
                          m_initialPermeability );
  }

private:

  /// Derivative of fracture permeability w.r.t. displacement jump
  array4d< real64 > m_dPerm_dDispJump;

  /// Threshold of shear displacement
  real64 m_shearDispThreshold;

  /// Maximum permeability multiplier
  real64 m_maxPermMultiplier;

  /// Initial permeability tensor
  R1Tensor m_initialPermeability;

  struct viewKeyStruct
  {
    static constexpr char const * shearDispThresholdString() { return "shearDispThreshold"; }
    static constexpr char const * maxPermMultiplierString() { return "maxPermMultiplier"; }
    static constexpr char const * initialPermeabilityString() { return "initialPermeability"; }
  };

};


GEOS_HOST_DEVICE
GEOS_FORCE_INLINE
void SlipDependentPermeabilityUpdate::compute( real64 const ( &dispJump )[3],
                                               R1Tensor const & initialPermeability,
                                               arraySlice1d< real64 > const & permeability,
                                               arraySlice2d< real64 > const & dPerm_dDispJump ) const
{
  real64 const shearMag = std::sqrt( dispJump[1]*dispJump[1] + dispJump[2]*dispJump[2] );

  real64 const tmpTanh = std::tanh ( 3.0 * shearMag/m_shearDispThreshold );

  real64 const permMultiplier = ( m_maxPermMultiplier - 1.0 ) * tmpTanh + 1.0;

  real64 const dpermMultiplier_dshearMag = ( m_maxPermMultiplier - 1.0 ) * ( 1.0 - tmpTanh * tmpTanh ) * 3.0/m_shearDispThreshold;

  for( localIndex i=0; i < permeability.size(); i++ )
  {
    permeability[i] = permMultiplier * initialPermeability[i];
    dPerm_dDispJump[i][0] = 0.0;
    real64 const tmpValue = shearMag > 0.0 ? initialPermeability[i] * dpermMultiplier_dshearMag /shearMag : 0.0;
    dPerm_dDispJump[i][1] = tmpValue * dispJump[1];
    dPerm_dDispJump[i][2] = tmpValue * dispJump[2];
  }
}



} /* namespace constitutive */

} /* namespace geos */

#endif //GEOS_CONSTITUTIVE_PERMEABILITY_SLIPDEPENDENTPERMEABILITY_HPP_
