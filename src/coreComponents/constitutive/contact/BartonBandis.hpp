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
 * @file BartonBandis.hpp
 */

#ifndef GEOS_CONSTITUTIVE_CONTACT_BARTONBANDIS_HPP_
#define GEOS_CONSTITUTIVE_CONTACT_BARTONBANDIS_HPP_

#include "constitutive/contact/HydraulicApertureBase.hpp"
#include "functions/TableFunction.hpp"
#include "physicsSolvers/solidMechanics/contact/FractureState.hpp"

namespace geos
{

namespace constitutive
{

/**
 * @class BartonBandisUpdates
 * @brief In-kernel update of the Barton-Bandis hydraulic aperture, see BartonBandis.
 */
class BartonBandisUpdates
{
public:

  /**
   * @brief Constructor.
   * @param aperture0 reference hydraulic aperture, at zero normal traction [m]
   * @param referenceNormalStress reference normal stress [Pa]
   */
  BartonBandisUpdates( real64 const aperture0,
                       real64 const referenceNormalStress )
    : m_aperture0( aperture0 ),
    m_referenceNormalStress( referenceNormalStress )
  {}

  /// Default copy constructor
  BartonBandisUpdates( BartonBandisUpdates const & ) = default;

  /// Default move constructor
  BartonBandisUpdates( BartonBandisUpdates && ) = default;

  /// Default constructor
  BartonBandisUpdates() = default;

  /// Deleted copy assignment operator
  BartonBandisUpdates & operator=( BartonBandisUpdates const & ) = delete;

  /// Deleted move assignment operator
  BartonBandisUpdates & operator=( BartonBandisUpdates && ) =  delete;

  /**
   * @brief Evaluate the hydraulic aperture and its derivatives wrt aperture and normal traction
   * @details For an open element, the hydraulic aperture is the aperture plus the reference aperture.
   * Otherwise it is referenceAperture / ( 1 - 9 * normalTraction / referenceNormalStress ), so it decreases
   * as the compressive (negative) normal traction grows.
   * @param[in] aperture the model aperture/gap, i.e. the normal displacement jump
   * @param[in] normalTraction the normal traction, negative in compression
   * @param[in] fractureState the fracture state
   * @param[out] dHydraulicAperture_aperture the derivative of the hydraulic aperture wrt aperture
   * @param[out] dHydraulicAperture_dNormalStress the derivative of the hydraulic aperture wrt normal traction
   * @return The hydraulic aperture
   */
  GEOS_HOST_DEVICE
  real64 computeHydraulicAperture( real64 const aperture,
                                   real64 const normalTraction,
                                   integer const fractureState,
                                   real64 & dHydraulicAperture_aperture,
                                   real64 & dHydraulicAperture_dNormalStress ) const;

private:
  /// Reference hydraulic aperture, at zero normal traction
  real64 m_aperture0;

  /// Reference normal stress
  real64 m_referenceNormalStress;
};


/**
 * @class BartonBandis
 * @brief Barton-Bandis hydraulic aperture model.
 *
 * Two apertures are distinguished on a fracture element. The mechanical aperture is the normal displacement jump
 * g_N (positive in opening). It closes to zero, or below with a penalty-type enforcement, when the faces touch. The
 * hydraulic aperture a_h is the one seen by the flow: it sets the fracture pore volume ( a_h * area ) and the
 * permeability. It stays positive when the fracture is closed. This model gives
 * - Open element: a_h = a_0 + g_N;
 * - other states: a_h = a_0 / ( 1 - 9 * t_N / sigma_ref ), with t_N the normal traction (negative in compression),
 *   a_0 the reference aperture and sigma_ref the reference normal stress. The factor 9 makes a_h = a_0 / 10, a 90%
 *   reduction, when the compressive stress -t_N equals sigma_ref; this is the same closure law as in
 *   WillisRichardsPermeability.
 * The two branches give a_h = a_0 at g_N = 0 and t_N = 0, so a_h is continuous at opening if the normal traction
 * vanishes there.
 */
class BartonBandis : public HydraulicApertureBase
{
public:

  /**
   * @brief The standard data repository constructor
   * @param name The name of the relation in the data repository
   * @param parent The name of the parent Group that holds this relation object.
   */
  BartonBandis( string const & name,
                Group * const parent );

  /**
   * @brief Name under which the model is registered in the catalog.
   * @return the catalog name
   */
  static string catalogName() { return "BartonBandis"; }

  /**
   * @brief Get the catalog name of this model.
   * @return the catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }


  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = BartonBandisUpdates;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const;

  /// Keys of the data registered by this model
  struct viewKeyStruct : public HydraulicApertureBase::viewKeyStruct
  {
    /// @return string/key for reference normal stress
    static constexpr char const * referenceNormalStressString() { return "referenceNormalStress"; }
  };

protected:

  /// Check that the reference normal stress is positive
  virtual void postInputInitialization() override;

private:

  /// Reference normal stress
  real64 m_referenceNormalStress;
};

GEOS_HOST_DEVICE
GEOS_FORCE_INLINE
real64 BartonBandisUpdates::computeHydraulicAperture( real64 const aperture,
                                                      real64 const normalTraction,
                                                      integer const fractureState,
                                                      real64 & dHydraulicAperture_aperture,
                                                      real64 & dHydraulicAperture_dNormalTraction ) const
{
  using namespace fields::contact;

  // Note: compressive
  real64 const hydraulicAperture = ( fractureState == FractureState::Open ) ? (aperture + m_aperture0) : m_aperture0 / ( 1.0 - 9.0 * normalTraction /m_referenceNormalStress );
  dHydraulicAperture_dNormalTraction =
    ( fractureState == FractureState::Open ) ? 0.0 : hydraulicAperture / ( 1.0 - 9.0 * normalTraction /m_referenceNormalStress ) * 9.0/m_referenceNormalStress;
  dHydraulicAperture_aperture = ( fractureState == FractureState::Open ) ? 1.0 : 0.0;

  return hydraulicAperture; ///It would be nice to change this to return a tuple.
}

} /* namespace constitutive */

} /* namespace geos */

#endif /* GEOS_CONSTITUTIVE_CONTACT_BARTONBANDIS_HPP_ */
