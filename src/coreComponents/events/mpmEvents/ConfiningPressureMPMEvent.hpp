/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2018-2020 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2020 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2018-2020 TotalEnergies
 * Copyright (c) 2019-     GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file ConfiningPressureMPMEvent.hpp
 */

#ifndef GEOSX_CONFININGPRESSURE_MPMEVENT_HPP_
#define GEOSX_CONFININGPRESSURE_MPMEVENT_HPP_

#include "MPMEventBase.hpp"
#include "LvArray/src/tensorOps.hpp"

namespace geos
{

/**
 * @class ConfiningPressureMPMEvent
 *
 * This class supports background-stress confinement or tagged surface-follower pressure ramps.
 */
class ConfiningPressureMPMEvent : public MPMEventBase
{
public:
  /// @copydoc geos::dataRepository::Group::Group( string const & name, Group * const parent )
  ConfiningPressureMPMEvent( const string & name,
                             Group * const parent );

  /// Destructor
  virtual ~ConfiningPressureMPMEvent() override;

  /**
   * @brief Catalog name interface.
   * @return This type's catalog name.
   **/
  static string catalogName() { return "ConfiningPressure"; }

  virtual string getCatalogName() const override { return catalogName(); }

  /// @cond DO_NOT_DOCUMENT
  struct viewKeyStruct
  {
    static constexpr char const * confiningPressureBoxMinString() { return "confiningPressureBoxMin"; }
    static constexpr char const * confiningPressureBoxMaxString() { return "confiningPressureBoxMax"; }
    static constexpr char const * confiningPressureSphereRadiusString() { return "confiningPressureSphereRadius"; }
    static constexpr char const * uniformPressureString() { return "uniformPressure"; }
    static constexpr char const * startPressureString() { return "startPressure"; }
    static constexpr char const * endPressureString() { return "endPressure"; }
    static constexpr char const * interpTypeString() { return "interpType"; }
    static constexpr char const * applicationModeString() { return "applicationMode"; }
    static constexpr char const * surfaceTagString() { return "surfaceTag"; }
  } ConfiningPressureMPMEventViewKeys;
  /// @endcond

  array1d< real64 > getConfiningPressureBoxMin() const { return m_confiningPressureBoxMin; }
  array1d< real64 > getConfiningPressureBoxMax() const { return m_confiningPressureBoxMax; }
  real64 getConfiningPressureSphereRadius() const { return m_confiningPressureSphereRadius; }
  int getUniformPressure() const { return m_uniformPressure; }
  real64 getStartPressure() const { return m_startPressure; }
  real64 getEndPressure() const { return m_endPressure; }
  int getInterpType() const { return m_interpType; }
  string const & getApplicationMode() const { return m_applicationMode; }
  integer getSurfaceTag() const { return m_surfaceTag; }

protected:
  virtual void postInputInitialization() override final;

  // Event variables
  array1d< real64 > m_confiningPressureBoxMin;
  array1d< real64 > m_confiningPressureBoxMax;
  real64 m_confiningPressureSphereRadius;
  int m_uniformPressure;
  real64 m_startPressure;
  real64 m_endPressure;
  int m_interpType;
  string m_applicationMode;
  integer m_surfaceTag;

};

} /* namespace geos */

#endif /* GEOSX_CONFININGPRESSURE_MPMEVENT_HPP_ */
