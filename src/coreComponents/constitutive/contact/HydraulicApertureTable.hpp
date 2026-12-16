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
 * @file HydraulicApertureTable.hpp
 */

#ifndef GEOS_CONSTITUTIVE_CONTACT_HYDRAULICAPERTURETABLE_HPP_
#define GEOS_CONSTITUTIVE_CONTACT_HYDRAULICAPERTURETABLE_HPP_

#include "constitutive/contact/HydraulicApertureBase.hpp"
#include "functions/TableFunction.hpp"
#include "physicsSolvers/solidMechanics/contact/FractureState.hpp"


namespace geos
{

namespace constitutive
{

/**
 * @class HydraulicApertureTableUpdates
 * @brief In-kernel update of the tabulated hydraulic aperture, see HydraulicApertureTable.
 */
class HydraulicApertureTableUpdates
{
public:

  /**
   * @brief Constructor.
   * @param apertureTable table of the hydraulic aperture versus the normal displacement jump
   * @param clampNegativeNormalJump flag to evaluate the table at max( normal jump, 0 )
   */
  HydraulicApertureTableUpdates( TableFunction const & apertureTable,
                                 integer const clampNegativeNormalJump )
    : m_apertureTable( apertureTable.createKernelWrapper() ),
    m_clampNegativeNormalJump( clampNegativeNormalJump )
  {}

  /// Default copy constructor
  HydraulicApertureTableUpdates( HydraulicApertureTableUpdates const & ) = default;

  /// Default move constructor
  HydraulicApertureTableUpdates( HydraulicApertureTableUpdates && ) = default;

  /// Default constructor
  HydraulicApertureTableUpdates() = default;

  /// Deleted copy assignment operator
  HydraulicApertureTableUpdates & operator=( HydraulicApertureTableUpdates const & ) = delete;

  /// Deleted move assignment operator
  HydraulicApertureTableUpdates & operator=( HydraulicApertureTableUpdates && ) =  delete;

  /**
   * @brief Evaluate the hydraulic aperture from the table, and its derivative wrt aperture
   * @param[in] aperture the model aperture/gap, i.e. the normal displacement jump
   * @param[in] normalTraction the normal traction (unused)
   * @param[in] fractureState the fracture state (unused)
   * @param[out] dHydraulicAperture_daperture the derivative of the hydraulic aperture wrt aperture
   * @param[out] dHydraulicAperture_dNormalStress the derivative of the hydraulic aperture wrt normal traction (not set)
   * @return The hydraulic aperture
   */
  GEOS_HOST_DEVICE
  real64 computeHydraulicAperture( real64 const aperture,
                                   real64 const normalTraction,
                                   integer const fractureState,
                                   real64 & dHydraulicAperture_daperture,
                                   real64 & dHydraulicAperture_dNormalStress ) const;

protected:

  /// The aperture table function wrapper
  TableFunction::KernelWrapper m_apertureTable;

  /// Flag to evaluate the table at max( normal jump, 0 ): the hydraulic aperture is then frozen at table(0) for g_N <= 0
  integer m_clampNegativeNormalJump;
};


/**
 * @class HydraulicApertureTable
 *
 * Hydraulic aperture model given by a 1D table function of the normal displacement jump. The last coordinate of
 * the table must be zero and the slope of its last segment must be below 1. The table is extended beyond zero up
 * to the jump at which the hydraulic aperture equals the jump.
 */
class HydraulicApertureTable : public HydraulicApertureBase
{
public:

  /**
   * @brief The standard data repository constructor
   * @param name The name of the relation in the data repository
   * @param parent The name of the parent Group that holds this relation object.
   */
  HydraulicApertureTable( string const & name,
                          Group * const parent );

  /**
   * @brief Name under which the model is registered in the catalog.
   * @return the catalog name
   */
  static string catalogName() { return "HydraulicApertureTable"; }

  /**
   * @brief Get the catalog name of this model.
   * @return the catalog name
   */
  virtual string getCatalogName() const override { return catalogName(); }

  /**
   * @brief Allocate the constitutive data, validate the aperture table and extend it beyond zero jump.
   * @param parent group holding the constitutive data
   * @param numPts number of quadrature points
   */
  virtual void allocateConstitutiveData( dataRepository::Group & parent,
                                         localIndex const numPts ) override final;

  /// Type of kernel wrapper for in-kernel update
  using KernelWrapper = HydraulicApertureTableUpdates;

  /**
   * @brief Create an update kernel wrapper.
   * @return the wrapper
   */
  KernelWrapper createKernelWrapper() const;

  /**
   * @brief Structure to hold scoped key names
   */
  struct viewKeyStruct : public HydraulicApertureBase::viewKeyStruct
  {
    /// @return string/key for aperture tolerance
    static constexpr char const * apertureToleranceString() { return "apertureTolerance"; }

    /// @return string/key for aperture table name
    static constexpr char const * apertureTableNameString() { return "apertureTableName"; }

    /// @return string/key for the flag clamping the negative normal jumps
    static constexpr char const * clampNegativeNormalJumpString() { return "clampNegativeNormalJump"; }
  };


protected:

  /// Check that the aperture table name is given and that the table exists
  virtual void postInputInitialization() override;

  /**
   * @brief Validate the values provided in the aperture table
   * @param[in] apertureTable the effective aperture vs aperture table
   */
  void validateApertureTable( TableFunction const & apertureTable ) const;

  /// The aperture tolerance to avoid floating point errors in expressions involving aperture
  real64 m_apertureTolerance;

  /// The name of the aperture table, if any
  string m_apertureTableName;

  /// Flag to evaluate the table at max( normal jump, 0 )
  integer m_clampNegativeNormalJump;

  /// Pointer to the function that limits the model aperture to a physically admissible value.
  TableFunction const * m_apertureTable;
};

GEOS_HOST_DEVICE
GEOS_FORCE_INLINE
real64 HydraulicApertureTableUpdates::computeHydraulicAperture( real64 const aperture,
                                                                real64 const normalTraction,
                                                                integer const fractureState,
                                                                real64 & dHydraulicAperture_dAperture,
                                                                real64 & dHydraulicAperture_dNormalStress ) const
{
  GEOS_UNUSED_VAR( normalTraction, dHydraulicAperture_dNormalStress, fractureState );

  // A non-positive normal jump of a closed fracture is the regularization overlap of the contact enforcement
  // (e.g. the augmented Lagrangian), not a physical closure: evaluate the table at max( g_N, 0 ), i.e. freeze the
  // hydraulic aperture at table(0) with a zero derivative. This is continuous in g_N (and independent of the
  // fracture state), so the volume does not jump when the fracture opens or closes.
  if( m_clampNegativeNormalJump && aperture <= 0.0 )
  {
    real64 const zero = 0.0;
    real64 dummy = 0.0;
    dHydraulicAperture_dAperture = 0.0;
    return m_apertureTable.compute( &zero, &dummy );
  }
  return m_apertureTable.compute( &aperture, &dHydraulicAperture_dAperture );
}

} /* namespace constitutive */

} /* namespace geos */

#endif /* GEOS_CONSTITUTIVE_CONTACT_HYDRAULICAPERTURETABLE_HPP_ */
