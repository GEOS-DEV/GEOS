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
 * @file WillisRichardsPermeability.hpp
 */

#ifndef GEOS_CONSTITUTIVE_PERMEABILITY_WILLISRICHARDSPERMEABILITY_HPP_
#define GEOS_CONSTITUTIVE_PERMEABILITY_WILLISRICHARDSPERMEABILITY_HPP_

#include "constitutive/permeability/PermeabilityBase.hpp"


namespace geos
{
namespace constitutive
{

/**
 * @class WillisRichardsPermeabilityUpdate
 * @brief Kernel wrapper of WillisRichardsPermeability: fracture permeability from slip and normal stress.
 */
class WillisRichardsPermeabilityUpdate : public PermeabilityBaseUpdate
{
public:

  /**
   * @brief Constructor.
   * @param permeability permeability of each element and quadrature point [m^2]
   * @param dPerm_dPressure derivative of the permeability with respect to pressure
   * @param dPerm_dDispJump derivative of the permeability with respect to the displacement jump
   * @param dPerm_dTraction derivative of the permeability with respect to the traction
   * @param maxFracAperture hydraulic aperture at zero normal stress and zero slip [m]
   * @param dilationCoefficient dilation coefficient [-]
   * @param refClosureStress normal stress that reduces the aperture by 90% [Pa]
   */
  WillisRichardsPermeabilityUpdate( arrayView3d< real64 > const & permeability,
                                    arrayView3d< real64 > const & dPerm_dPressure,
                                    arrayView4d< real64 > const & dPerm_dDispJump,
                                    arrayView4d< real64 > const & dPerm_dTraction,
                                    real64 const maxFracAperture,
                                    real64 const dilationCoefficient,
                                    real64 const refClosureStress )
    : PermeabilityBaseUpdate( permeability, dPerm_dPressure ),
    m_dPerm_dDispJump( dPerm_dDispJump ),
    m_dPerm_dTraction( dPerm_dTraction ),
    m_maxFracAperture( maxFracAperture ),
    m_dilationCoefficient( dilationCoefficient ),
    m_refClosureStress( refClosureStress )
  {}

  /**
   * @brief Compute the permeability and its derivatives from the displacement jump and the traction.
   * @param dispJump displacement jump in the local frame of the fracture element (normal, tangential 1, tangential 2) [m]
   * @param traction traction in the local frame (normal, tangential 1, tangential 2) [Pa]
   * @param permeability permeability of the quadrature point (output) [m^2]
   * @param dPerm_dDispJump derivative of each permeability component with respect to each jump component (output)
   * @param dPerm_dTraction derivative of each permeability component with respect to each traction component (output)
   */
  GEOS_HOST_DEVICE
  void compute( real64 const ( &dispJump )[3],
                real64 const ( &traction )[3],
                arraySlice1d< real64 > const & permeability,
                arraySlice2d< real64 > const & dPerm_dDispJump,
                arraySlice2d< real64 > const & dPerm_dTraction ) const;

  /**
   * @brief Update the permeability of a fracture element from its displacement jump and traction.
   * @param k index of the fracture element
   * @param q index of the quadrature point (unused)
   * @param oldHydraulicAperture hydraulic aperture at the beginning of the time step (unused)
   * @param newHydraulicAperture current hydraulic aperture (unused)
   * @param dHydraulicAperture_dNormalJump derivative of the hydraulic aperture with respect to the normal jump (unused)
   * @param pressure fracture pressure (unused)
   * @param dispJump displacement jump in the local frame (normal, tangential 1, tangential 2) [m]
   * @param traction traction in the local frame (normal, tangential 1, tangential 2) [Pa]
   */
  GEOS_HOST_DEVICE
  virtual void updateFromApertureAndShearDisplacement( localIndex const k,
                                                       localIndex const q,
                                                       real64 const & oldHydraulicAperture,
                                                       real64 const & newHydraulicAperture,
                                                       real64 const & dHydraulicAperture_dNormalJump,
                                                       real64 const & pressure,
                                                       real64 const ( &dispJump )[3],
                                                       real64 const ( &traction )[3] ) const override final
  {
    GEOS_UNUSED_VAR( q, oldHydraulicAperture, newHydraulicAperture, dHydraulicAperture_dNormalJump, pressure );

    compute( dispJump,
             traction,
             m_permeability[k][0],
             m_dPerm_dDispJump[k][0],
             m_dPerm_dTraction[k][0] );
  }

private:

  /// Derivative of fracture permeability to shear displacement jump between fracture surfaces
  arrayView4d< real64 > m_dPerm_dDispJump;

  /// Derivative of fracture permeability to traction acting on fracture surfaces
  arrayView4d< real64 > m_dPerm_dTraction;

  /// Maximum fracture aperture at zero contact stress
  real64 m_maxFracAperture;

  /// Dilation coefficient
  real64 m_dilationCoefficient;

  /// Effective normal stress causes 90% reduction in aperture
  real64 m_refClosureStress;

};


/**
 * @class WillisRichardsPermeability
 * @brief Fracture permeability from a hydraulic aperture that grows with slip and closes with normal stress.
 *
 * The aperture is a = ( a_max + D * s ) / ( 1 + 9 * sigma_n / sigma_ref ), with s the norm of the tangential
 * displacement jump, sigma_n = -t_n the effective normal stress (t_n negative in compression), a_max the
 * maximum aperture, D the dilation coefficient and sigma_ref the reference closure stress. Every permeability
 * component is a^2 / 12.
 */
class WillisRichardsPermeability : public PermeabilityBase
{
public:

  /**
   * @brief Constructor.
   * @param name name of the model
   * @param parent parent group
   */
  WillisRichardsPermeability( string const & name, dataRepository::Group * const parent );

  /**
   * @brief Name under which the model is registered in the catalog.
   * @return the catalog name
   */
  static string catalogName() { return "WillisRichardsPermeability"; }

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
  using KernelWrapper = WillisRichardsPermeabilityUpdate;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const
  {
    return KernelWrapper( m_permeability,
                          m_dPerm_dPressure,
                          m_dPerm_dDispJump,
                          m_dPerm_dTraction,
                          m_maxFracAperture,
                          m_dilationCoefficient,
                          m_refClosureStress );
  }

private:

  /// Derivative of fracture permeability to shear displacement jump between fracture surfaces
  array4d< real64 > m_dPerm_dDispJump;

  /// Derivative of fracture permeability to traction acting on fracture surfaces
  array4d< real64 > m_dPerm_dTraction;

  /// Maximum fracture aperture at zero contact stress
  real64 m_maxFracAperture;

  /// Dilation coefficient
  real64 m_dilationCoefficient;

  /// Effective normal stress causes 90% reduction in aperture
  real64 m_refClosureStress;

  struct viewKeyStruct
  {
    static constexpr char const * maxFracApertureString() { return "maxFracAperture"; }
    static constexpr char const * dilationCoefficientString() { return "dilationCoefficient"; }
    static constexpr char const * refClosureStressString() { return "refClosureStress"; }
  };

};


GEOS_HOST_DEVICE
GEOS_FORCE_INLINE
void WillisRichardsPermeabilityUpdate::compute( real64 const ( &dispJump )[3],
                                                real64 const ( &traction )[3],
                                                arraySlice1d< real64 > const & permeability,
                                                arraySlice2d< real64 > const & dPerm_dDispJump,
                                                arraySlice2d< real64 > const & dPerm_dTraction ) const
{
  real64 const shearMag = std::sqrt( dispJump[1]*dispJump[1] + dispJump[2]*dispJump[2] );

  real64 const effNormalStress = -traction[0];

  real64 const aperture = ( m_maxFracAperture + shearMag * m_dilationCoefficient ) / ( 1.0 + 9.0 * effNormalStress/m_refClosureStress );

  real64 const dPerm_daperture = aperture / 6.0;

  real64 const daperture_dshearMag = m_dilationCoefficient / ( 1.0 + 9.0 * effNormalStress/m_refClosureStress );

  real64 const daperture_deffNormalStress = -( m_maxFracAperture + shearMag * m_dilationCoefficient ) / ( 1.0 + 9.0 * effNormalStress/m_refClosureStress ) /
                                            ( 1.0 + 9.0 * effNormalStress/m_refClosureStress ) * 9.0 /m_refClosureStress;

  for( localIndex i=0; i < permeability.size(); i++ )
  {
    permeability[i] = aperture * aperture / 12.0;

    dPerm_dDispJump[i][0] = 0.0;
    real64 const tmpValue = shearMag > 0.0 ? daperture_dshearMag /shearMag : 0.0;
    dPerm_dDispJump[i][1] = dPerm_daperture * tmpValue * dispJump[1];
    dPerm_dDispJump[i][2] = dPerm_daperture * tmpValue * dispJump[2];

    dPerm_dTraction[i][0] = -dPerm_daperture * daperture_deffNormalStress;
    dPerm_dTraction[i][1] = 0.0;
    dPerm_dTraction[i][2] = 0.0;
  }
}



} /* namespace constitutive */

} /* namespace geos */

#endif //GEOS_CONSTITUTIVE_PERMEABILITY_WILLISRICHARDSPERMEABILITY_HPP_
