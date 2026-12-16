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
 * @file ParallelPlatesPermeability.hpp
 */

#ifndef GEOS_CONSTITUTIVE_PERMEABILITY_PARALLELPLATESPERMEABILITY_HPP_
#define GEOS_CONSTITUTIVE_PERMEABILITY_PARALLELPLATESPERMEABILITY_HPP_

#include "constitutive/permeability/PermeabilityBase.hpp"


namespace geos
{
namespace constitutive
{

/**
 * @class ParallelPlatesPermeabilityUpdate
 * @brief Kernel wrapper of ParallelPlatesPermeability: cubic-law fracture permeability.
 */
class ParallelPlatesPermeabilityUpdate : public PermeabilityBaseUpdate
{
public:

  /**
   * @brief Constructor.
   * @param permeability permeability of each element and quadrature point [m^2]
   * @param dPerm_dPressure derivative of the permeability with respect to pressure
   * @param dPerm_dDispJump derivative of the permeability with respect to the displacement jump
   * @param updateTransversalComponent true to also update the third component (normal to the fracture)
   */
  ParallelPlatesPermeabilityUpdate( arrayView3d< real64 > const & permeability,
                                    arrayView3d< real64 > const & dPerm_dPressure,
                                    arrayView4d< real64 > const & dPerm_dDispJump,
                                    bool const updateTransversalComponent )
    : PermeabilityBaseUpdate( permeability, dPerm_dPressure ),
    m_dPerm_dDispJump( dPerm_dDispJump ),
    m_numDimensionsToUpdate( 3 )
  {
    m_numDimensionsToUpdate = updateTransversalComponent ? 3 : 2;
  }

  /**
   * @brief Compute the permeability and its derivatives from the hydraulic aperture.
   * @param oldHydraulicAperture hydraulic aperture at the beginning of the time step (unused) [m]
   * @param newHydraulicAperture current hydraulic aperture [m]
   * @param dHydraulicAperture_dNormalJump derivative of the hydraulic aperture with respect to the normal jump [-]
   * @param permeability permeability of the quadrature point (output) [m^2]
   * @param dPerm_dDispJump derivative of each permeability component with respect to each jump component (output)
   */
  GEOS_HOST_DEVICE
  void compute( real64 const & oldHydraulicAperture,
                real64 const & newHydraulicAperture,
                real64 const & dHydraulicAperture_dNormalJump,
                arraySlice1d< real64 > const & permeability,
                arraySlice2d< real64 > const & dPerm_dDispJump ) const
  {
    GEOS_UNUSED_VAR( oldHydraulicAperture );

    real64 const perm  = newHydraulicAperture*newHydraulicAperture / 12.0;
    real64 const dPerm_dHydraulicAperture = newHydraulicAperture / 6.0;

    for( int dim=0; dim < m_numDimensionsToUpdate; dim++ )
    {
      permeability[dim]        = perm;
      dPerm_dDispJump[dim][0]  = dPerm_dHydraulicAperture * dHydraulicAperture_dNormalJump;
      dPerm_dDispJump[dim][1]  = 0.0;
      dPerm_dDispJump[dim][2]  = 0.0;
    }
  }

  /**
   * @brief Update the permeability of a fracture element from its hydraulic aperture.
   * @param k index of the fracture element
   * @param q index of the quadrature point (unused)
   * @param oldHydraulicAperture hydraulic aperture at the beginning of the time step [m]
   * @param newHydraulicAperture current hydraulic aperture [m]
   * @param dHydraulicAperture_dNormalJump derivative of the hydraulic aperture with respect to the normal jump [-]
   */
  GEOS_HOST_DEVICE
  virtual void updateFromAperture( localIndex const k,
                                   localIndex const q,
                                   real64 const & oldHydraulicAperture,
                                   real64 const & newHydraulicAperture,
                                   real64 const & dHydraulicAperture_dNormalJump ) const override final
  {
    GEOS_UNUSED_VAR( q );

    compute( oldHydraulicAperture,
             newHydraulicAperture,
             dHydraulicAperture_dNormalJump,
             m_permeability[k][0],
             m_dPerm_dDispJump[k][0] );
  }

  /**
   * @brief Update the permeability of a fracture element from its hydraulic aperture; slip and traction are ignored.
   * @param k index of the fracture element
   * @param q index of the quadrature point (unused)
   * @param oldHydraulicAperture hydraulic aperture at the beginning of the time step [m]
   * @param newHydraulicAperture current hydraulic aperture [m]
   * @param dHydraulicAperture_dNormalJump derivative of the hydraulic aperture with respect to the normal jump [-]
   * @param pressure fracture pressure (unused)
   * @param dispJump displacement jump in the local frame (unused)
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
                                                       real64 const ( &traction )[3] ) const override final
  {
    GEOS_UNUSED_VAR( dispJump, traction, pressure );

    updateFromAperture( k, q, oldHydraulicAperture, newHydraulicAperture, dHydraulicAperture_dNormalJump );
  }

private:

  arrayView4d< real64 > m_dPerm_dDispJump;
  int m_numDimensionsToUpdate;
};


/**
 * @class ParallelPlatesPermeability
 * @brief Fracture permeability from the parallel plates (cubic) law, k = a^2 / 12 with a the hydraulic aperture.
 *
 * The flux through the fracture is k times the aperture, hence proportional to a^3. The first two components
 * (in the fracture plane) always follow a^2 / 12. The third one does too unless transversalPermeability is given.
 */
class ParallelPlatesPermeability : public PermeabilityBase
{
public:

  /**
   * @brief Constructor.
   * @param name name of the model
   * @param parent parent group
   */
  ParallelPlatesPermeability( string const & name, dataRepository::Group * const parent );

  /**
   * @brief Name under which the model is registered in the catalog.
   * @return the catalog name
   */
  static string catalogName() { return "ParallelPlatesPermeability"; }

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

  /**
   * @brief Set the third permeability component to transversalPermeability.
   *
   * When transversalPermeability is not given its value is -1 and the aperture update overwrites it.
   */
  virtual void initializeState() const override final;

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = ParallelPlatesPermeabilityUpdate;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const
  {
    return KernelWrapper( m_permeability,
                          m_dPerm_dPressure,
                          m_dPerm_dDispJump,
                          m_updateTransversalComponent );
  }


  /// Keys of the data registered by this model
  struct viewKeyStruct : public PermeabilityBase::viewKeyStruct
  {
    /// @return the key of the permeability normal to the fracture plane
    static constexpr char const * transversalPermeabilityString() { return "transversalPermeability"; }
  };

protected:

  /// Set the flag to update the third component when transversalPermeability is not given
  virtual void postInputInitialization() override;

private:

  /// Derivative of fracture permeability w.r.t. aperture (neither registered nor used)
  array3d< real64 > m_dPerm_dAperture;

  /// Derivative of fracture permeability w.r.t. displacement jump
  array4d< real64 > m_dPerm_dDispJump;

  /// Permeability normal to the fracture plane (third component), or -1 if it is updated with the aperture
  real64 m_transversalPermeability;

  /// Flag to update the third permeability component with the aperture, false if transversalPermeability is given
  bool m_updateTransversalComponent;

};

}/* namespace constitutive */

} /* namespace geos */


#endif //GEOS_CONSTITUTIVE_PERMEABILITY_PARALLELPLATESPERMEABILITY_HPP_
