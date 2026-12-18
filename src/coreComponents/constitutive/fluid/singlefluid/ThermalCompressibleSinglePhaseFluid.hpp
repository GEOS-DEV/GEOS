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
 * @file ThermalCompressibleSinglePhaseFluid.hpp
 */

#ifndef GEOS_CONSTITUTIVE_FLUID_SINGLEFLUID_THERMALCOMPRESSIBLESINGLEPHASEFLUID_HPP_
#define GEOS_CONSTITUTIVE_FLUID_SINGLEFLUID_THERMALCOMPRESSIBLESINGLEPHASEFLUID_HPP_

#include "constitutive/fluid/singlefluid/SingleFluidBase.hpp"
#include "constitutive/fluid/singlefluid/CompressibleSinglePhaseFluid.hpp"

#include "constitutive/ExponentialRelation.hpp"
#include "functions/TableFunction.hpp"

#include <limits>

namespace geos
{

namespace constitutive
{

/**
 * @brief Update class for the model suitable for lambda capture.
 * @tparam DENS_EAT type of density exponent approximation for the pressure part
 * @tparam VISC_EAT type of viscosity exponent approximation
 * @tparam INTENERGY_EAT type of internal energy exponent approximation
 */
template< ExponentApproximationType DENS_EAT, ExponentApproximationType VISC_EAT, ExponentApproximationType INTENERGY_EAT >
class ThermalCompressibleSinglePhaseUpdate : public SingleFluidBaseUpdate
{
public:

  using DensRelationType      = ExponentialRelation< real64, DENS_EAT, 3 >;
  using ViscRelationType      = ExponentialRelation< real64, VISC_EAT, 3 >;
  using IntEnergyRelationType = ExponentialRelation< real64, INTENERGY_EAT >;
  using DerivOffset = constitutive::singlefluid::DerivativeOffsetC< 1 >;

  struct TableAxis
  {
    real64 lower;
    real64 upper;
    real64 nextAfterLower;
    real64 previousBeforeUpper;
  };

  struct ViscosityTable
  {
    TableFunction::KernelWrapper kernel;
    TableAxis pressure{};
    TableAxis temperature{};
    bool enabled = false;
  };

  ThermalCompressibleSinglePhaseUpdate( DensRelationType const & densRelation,
                                        ViscRelationType const & viscRelation,
                                        IntEnergyRelationType const & intEnergyRelation,
                                        arrayView2d< real64, constitutive::singlefluid::USD_FLUID > const & density,
                                        arrayView3d< real64, constitutive::singlefluid::USD_FLUID_DER > const & dDensity,
                                        arrayView2d< real64, constitutive::singlefluid::USD_FLUID > const & viscosity,
                                        arrayView3d< real64, constitutive::singlefluid::USD_FLUID_DER > const & dViscosity,
                                        arrayView2d< real64, constitutive::singlefluid::USD_FLUID > const & internalEnergy,
                                        arrayView3d< real64, constitutive::singlefluid::USD_FLUID_DER > const & dInternalEnergy,
                                        arrayView2d< real64, constitutive::singlefluid::USD_FLUID > const & enthalpy,
                                        arrayView3d< real64, constitutive::singlefluid::USD_FLUID_DER > const & dEnthalpy,
                                        real64 const refIntEnergy,
                                        real64 const refTemperature,
                                        ViscosityTable const & viscosityTable )
    : SingleFluidBaseUpdate( density,
                             dDensity,
                             viscosity,
                             dViscosity ),
    m_internalEnergy( internalEnergy ),
    m_dInternalEnergy( dInternalEnergy ),
    m_enthalpy( enthalpy ),
    m_dEnthalpy( dEnthalpy ),
    m_densRelation( densRelation ),
    m_viscRelation( viscRelation ),
    m_intEnergyRelation( intEnergyRelation ),
    m_refIntEnergy( refIntEnergy ),
    m_refTemperature( refTemperature ),
    m_viscosityTable( viscosityTable )
  {}

  /// Default copy constructor
  ThermalCompressibleSinglePhaseUpdate( ThermalCompressibleSinglePhaseUpdate const & ) = default;

  /// Default move constructor
  ThermalCompressibleSinglePhaseUpdate( ThermalCompressibleSinglePhaseUpdate && ) = default;

  /// Deleted copy assignment operator
  ThermalCompressibleSinglePhaseUpdate & operator=( ThermalCompressibleSinglePhaseUpdate const & ) = delete;

  /// Deleted move assignment operator
  ThermalCompressibleSinglePhaseUpdate & operator=( ThermalCompressibleSinglePhaseUpdate && ) = delete;

  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  virtual void compute( real64 const pressure,
                        real64 & density,
                        real64 & dDensity_dPressure,
                        real64 & viscosity,
                        real64 & dViscosity_dPressure ) const override final
  {
    m_densRelation.compute( pressure, density, dDensity_dPressure );
    real64 dViscosity_dTemperature = 0.0;
    if( m_viscosityTable.enabled )
    {
      computeTableViscosity( pressure, m_refTemperature, viscosity, dViscosity_dPressure, dViscosity_dTemperature );
    }
    else
    {
      m_viscRelation.compute( pressure, viscosity, dViscosity_dPressure );
    }
    checkViscosity( pressure, m_refTemperature, viscosity, dViscosity_dPressure, dViscosity_dTemperature );
  }

  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  virtual void compute( real64 const pressure,
                        real64 const temperature,
                        real64 & density,
                        real64 & dDensity_dPressure,
                        real64 & dDensity_dTemperature,
                        real64 & viscosity,
                        real64 & dViscosity_dPressure,
                        real64 & dViscosity_dTemperature,
                        real64 & internalEnergy,
                        real64 & dInternalEnergy_dPressure,
                        real64 & dInternalEnergy_dTemperature,
                        real64 & enthalpy,
                        real64 & dEnthalpy_dPressure,
                        real64 & dEnthalpy_dTemperature ) const override final
  {
    m_densRelation.compute( pressure, temperature, density, dDensity_dPressure, dDensity_dTemperature );

    if( m_viscosityTable.enabled )
    {
      computeTableViscosity( pressure, temperature, viscosity, dViscosity_dPressure, dViscosity_dTemperature );
    }
    else
    {
      m_viscRelation.compute( pressure, temperature, viscosity, dViscosity_dPressure, dViscosity_dTemperature );
    }
    checkViscosity( pressure, temperature, viscosity, dViscosity_dPressure, dViscosity_dTemperature );

    /// Compute the internal energy (only sensitive to temperature)
    m_intEnergyRelation.compute( temperature, internalEnergy, dInternalEnergy_dTemperature );
    dInternalEnergy_dPressure = 0.0;

    enthalpy = internalEnergy - m_refIntEnergy;
    dEnthalpy_dPressure = 0.0;
    dEnthalpy_dTemperature = dInternalEnergy_dTemperature;
  }

  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  virtual void update( localIndex const k,
                       localIndex const q,
                       real64 const pressure ) const override final
  {
    compute( pressure,
             m_density[k][q],
             m_dDensity[k][q][DerivOffset::dP],
             m_viscosity[k][q],
             m_dViscosity[k][q][DerivOffset::dP] );
  }

  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  virtual void update( localIndex const k,
                       localIndex const q,
                       real64 const pressure,
                       real64 const temperature ) const override final
  {
    compute( pressure,
             temperature,
             m_density[k][q],
             m_dDensity[k][q][DerivOffset::dP],
             m_dDensity[k][q][DerivOffset::dT],
             m_viscosity[k][q],
             m_dViscosity[k][q][DerivOffset::dP],
             m_dViscosity[k][q][DerivOffset::dT],
             m_internalEnergy[k][q],
             m_dInternalEnergy[k][q][DerivOffset::dP],
             m_dInternalEnergy[k][q][DerivOffset::dT],
             m_enthalpy[k][q],
             m_dEnthalpy[k][q][DerivOffset::dP],
             m_dEnthalpy[k][q][DerivOffset::dT] );
  }

  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  virtual void update( localIndex const k,
                       localIndex const q,
                       real64 const pressure,
                       real64 const temperature,
                       arraySlice1d< real64 const, compflow::USD_COMP - 1 > const & GEOS_UNUSED_PARAM( logPrimaryConcentration ) ) const override final
  {
    compute( pressure,
             temperature,
             m_density[k][q],
             m_dDensity[k][q][DerivOffset::dP],
             m_dDensity[k][q][DerivOffset::dT],
             m_viscosity[k][q],
             m_dViscosity[k][q][DerivOffset::dP],
             m_dViscosity[k][q][DerivOffset::dT],
             m_internalEnergy[k][q],
             m_dInternalEnergy[k][q][DerivOffset::dP],
             m_dInternalEnergy[k][q][DerivOffset::dT],
             m_enthalpy[k][q],
             m_dEnthalpy[k][q][DerivOffset::dP],
             m_dEnthalpy[k][q][DerivOffset::dT] );
  }

private:

  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  static void checkViscosity( real64 const pressure,
                              real64 const temperature,
                              real64 const viscosity,
                              real64 const dViscosity_dPressure,
                              real64 const dViscosity_dTemperature )
  {
    constexpr real64 max = std::numeric_limits< real64 >::max();
    GEOS_THROW_IF( !(viscosity > 0.0 && viscosity <= max),
                   GEOS_FMT( "Thermal fluid viscosity must be positive and finite. Got {} Pa*s at {} Pa and {} K",
                             viscosity, pressure, temperature ),
                   SimulationError );
    GEOS_THROW_IF( !(dViscosity_dPressure >= -max && dViscosity_dPressure <= max
                     && dViscosity_dTemperature >= -max && dViscosity_dTemperature <= max),
                   GEOS_FMT( "Thermal fluid viscosity derivatives must be finite at {} Pa and {} K",
                             pressure, temperature ),
                   SimulationError );
  }

  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  void computeTableViscosity( real64 const pressure,
                              real64 const temperature,
                              real64 & viscosity,
                              real64 & dViscosity_dPressure,
                              real64 & dViscosity_dTemperature ) const
  {
    TableAxis const & p = m_viscosityTable.pressure;
    TableAxis const & t = m_viscosityTable.temperature;
    GEOS_THROW_IF( !(pressure >= p.lower && pressure <= p.upper
                     && temperature >= t.lower && temperature <= t.upper),
                   GEOS_FMT( "Viscosity table query is outside its pressure-temperature bounds. "
                             "Requested {} Pa and {} K. Supported pressure is [{}, {}] Pa and temperature is [{}, {}] K",
                             pressure, temperature, p.lower, p.upper, t.lower, t.upper ),
                   SimulationError );

    real64 const coordinates[] = { pressure, temperature };
    real64 derivatives[2]{};
    viscosity = m_viscosityTable.kernel.compute( coordinates, derivatives );
    dViscosity_dPressure = derivatives[0];
    dViscosity_dTemperature = derivatives[1];

    // TableFunction returns zero slope at endpoints. Use the slope of the
    // adjacent cell where only the derivative into the table is defined.
    if( pressure <= p.lower || pressure >= p.upper )
    {
      real64 const adjacentPressure = pressure <= p.lower ? p.nextAfterLower : p.previousBeforeUpper;
      real64 const adjacent[] = { adjacentPressure, temperature };
      dViscosity_dPressure = (m_viscosityTable.kernel.compute( adjacent ) - viscosity) / (adjacentPressure - pressure);
    }
    if( temperature <= t.lower || temperature >= t.upper )
    {
      real64 const adjacentTemperature = temperature <= t.lower ? t.nextAfterLower : t.previousBeforeUpper;
      real64 const adjacent[] = { pressure, adjacentTemperature };
      dViscosity_dTemperature = (m_viscosityTable.kernel.compute( adjacent ) - viscosity) / (adjacentTemperature - temperature);
    }
  }

  /// Fluid internal energy and derivatives
  arrayView2d< real64, constitutive::singlefluid::USD_FLUID > m_internalEnergy;
  arrayView3d< real64, constitutive::singlefluid::USD_FLUID_DER > m_dInternalEnergy;

  /// Fluid enthalpy and derivatives
  arrayView2d< real64, constitutive::singlefluid::USD_FLUID > m_enthalpy;
  arrayView3d< real64, constitutive::singlefluid::USD_FLUID_DER > m_dEnthalpy;

  /// Relationship between the fluid density and pressure & temperature
  DensRelationType m_densRelation;

  /// Relationship between the fluid viscosity and pressure
  ViscRelationType m_viscRelation;

  /// Relationship between the fluid internal energy and temperature
  IntEnergyRelationType m_intEnergyRelation;

  /// Reference internal energy of the fluid
  real64 const m_refIntEnergy;

  /// Temperature used by pressure-only calls to the table model
  real64 const m_refTemperature;

  ViscosityTable m_viscosityTable;

};

class ThermalCompressibleSinglePhaseFluid : public CompressibleSinglePhaseFluid
{
public:

  ThermalCompressibleSinglePhaseFluid( string const & name, dataRepository::Group * const parent );

  static string catalogName() { return "ThermalCompressibleSinglePhaseFluid"; }

  virtual string getCatalogName() const override { return catalogName(); }

  virtual void allocateConstitutiveData( dataRepository::Group & parent,
                                         localIndex const numPts ) override;

  std::unique_ptr< ConstitutiveBase >
  deliverClone( string const & name, dataRepository::Group * const parent ) const override;

  using CompressibleSinglePhaseFluid::m_densityModelType;

  /// Type of kernel wrapper for in-kernel update (TODO: support multiple EAT combinations, not just this combination)
  using KernelWrapper = ThermalCompressibleSinglePhaseUpdate< ExponentApproximationType::Full, ExponentApproximationType::Linear, ExponentApproximationType::Linear >;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper();

  struct viewKeyStruct : public CompressibleSinglePhaseFluid::viewKeyStruct
  {
    static constexpr char const * thermalExpansionCoeffString() { return "thermalExpansionCoeff"; }
    static constexpr char const * temperatureViscosityCoefficient() { return "temperatureViscosityCoefficient"; }
    static constexpr char const * viscosityTableNameString() { return "viscosityTableName"; }
    static constexpr char const * specificHeatCapacityString() { return "specificHeatCapacity"; }
    static constexpr char const * referenceTemperatureString() { return "referenceTemperature"; }
    static constexpr char const * referenceInternalEnergyString() { return "referenceInternalEnergy"; }
    static constexpr char const * internalEnergyModelTypeString() { return "internalEnergyModelType"; }
  };

protected:

  virtual void postInputInitialization() override;

private:

  /// scalar fluid thermal expansion coefficient
  real64 m_thermalExpansionCoeff;

  /// scalar fluid temperature-viscosity coefficient
  real64 m_temperatureViscosityCoefficient;

  /// Optional pressure-temperature lookup table shared across constitutive clones
  string m_viscosityTableName;
  TableFunction const * m_viscosityTable = nullptr;

  /// scalar fluid volumetric heat capacity coefficient
  real64 m_specificHeatCapacity;

  /// reference temperature parameter
  real64 m_referenceTemperature;

  /// reference internal energy parameter
  real64 m_referenceInternalEnergy;

  /// type of internal energy model
  ExponentApproximationType m_internalEnergyModelType;
};

} /* namespace constitutive */

} /* namespace geos */

#endif /* GEOS_CONSTITUTIVE_FLUID_SINGLEFLUID_THERMALCOMPRESSIBLESINGLEPHASEFLUID_HPP_ */
