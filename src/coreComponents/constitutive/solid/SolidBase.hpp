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
 * @file SolidBase.hpp
 */

#ifndef GEOS_CONSTITUTIVE_SOLID_SOLIDBASE_HPP_
#define GEOS_CONSTITUTIVE_SOLID_SOLIDBASE_HPP_

#include "constitutive/ConstitutiveBase.hpp"
#include "LvArray/src/tensorOps.hpp"

namespace geos
{
namespace constitutive
{

/**
 * @brief Base class for all solid constitutive kernel wrapper classes.
 *
 * The responsibility of this base is to:
 *
 * 1) Contain views to state and parameter data for solid models.
 * 2) Specify an interface for state update functions.
 *
 * In general, the ArrayView data in the wrapper is specified to be of type
 * "arrayView<T> const" or "arrayView<T const> const". The "const-ness"
 * of the data indicates whether it is a parameter" or a state variable,
 * with the parameters being "T const" and state variables being "T".
 *
 * @note
 * If an allocation occurs on the underlying Array after a KernelWrapper is created,
 * then the ArrayView members of that KernelWrapper are silently invalid.
 */
class SolidBaseUpdates
{
protected:
  /**
   * @brief constructor
   * @param[in] newStress The new stress data from the constitutive model class.
   * @param[in] oldStress The old stress data from the constitutive model class.
   * @param[in] thermalExpansionCoefficient The ArrayView holding the thermal expansion coefficient data for each element.
   * @param[in] disableInelasticity Flag to disable inelastic response
   * @param[in] anelasticStrainRate The ArrayView holding the anelastic strain rate data for each element.
   * @param[in] enableAnelasticStrain Flag to enable stress modification due to anelastic strain
   */
  SolidBaseUpdates( arrayView3d< real64, solid::STRESS_USD > const & newStress,
                    arrayView3d< real64, solid::STRESS_USD > const & oldStress,
                    arrayView1d< real64 const > const & thermalExpansionCoefficient,
                    const bool & disableInelasticity,
                    arrayView2d< real64 const > const & anelasticStrainRate,
                    arrayView2d< real64 > const & newAnelasticStrain,
                    arrayView2d< real64 > const & oldAnelasticStrain,
                    const integer enableAnelasticStrain ):
    m_newStress( newStress ),
    m_oldStress( oldStress ),
    m_thermalExpansionCoefficient( thermalExpansionCoefficient ),
    m_disableInelasticity ( disableInelasticity ),
    m_anelasticStrainRate( anelasticStrainRate ),
    m_newAnelasticStrain( newAnelasticStrain ),
    m_oldAnelasticStrain( oldAnelasticStrain ),
    m_enableAnelasticStrain( enableAnelasticStrain )
  {}

  /// Deleted default constructor
  SolidBaseUpdates() = delete;

  /**
   * @brief Copy Constructor
   * @param source Object to copy
   */
  SolidBaseUpdates( SolidBaseUpdates const & source ) = default;

  /**
   * @brief Move Constructor
   * @param source Object to move resources from
   */
  SolidBaseUpdates( SolidBaseUpdates && source ) = default;

  /// Deleted copy assignment operator
  SolidBaseUpdates & operator=( SolidBaseUpdates const & ) = delete;

  /// Deleted move assignment operator
  SolidBaseUpdates & operator=( SolidBaseUpdates && ) =  delete;

public:

  /// A reference the current material stress at quadrature points.
  arrayView3d< real64, solid::STRESS_USD > const m_newStress;

  /// A reference the previous material stress at quadrature points.
  arrayView3d< real64, solid::STRESS_USD > const m_oldStress;

  /// A reference to the ArrayView holding the thermal expansion coefficient for each element.
  arrayView1d< real64 const > const m_thermalExpansionCoefficient;

  /// Flag to disable inelasticity
  const bool m_disableInelasticity;

  /// The anelastic strain rate (i.e. chemistry, electrochemistry, etc.)
  arrayView2d< real64 const > const m_anelasticStrainRate;

  /// The current accumulated anelastic strain components.
  arrayView2d< real64 > const m_newAnelasticStrain;

  /// The previous accumulated anelastic strain components.
  arrayView2d< real64 > const m_oldAnelasticStrain;

  /// Flag to enable stress modification due to anelastic strain
  const integer m_enableAnelasticStrain;

  /**
   * @brief Get bulkModulus
   * @param[in] k Element index.
   * @return the bulkModulus of element k
   */
  GEOS_HOST_DEVICE
  virtual real64 getBulkModulus( localIndex const k ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_ERROR( "getBulkModulus() not implemented for this model" );

    return 0;
  }

  /**
   * @brief Get thermalExpansionCoefficient
   * @param[in] k Element index.
   * @return the thermalExpansionCoefficient of element k
   */
  GEOS_HOST_DEVICE
  real64 getThermalExpansionCoefficient( localIndex const k ) const
  {
    return m_thermalExpansionCoefficient[k];
  }

  /**
   * @brief Get anelasticStrainRate
   * @param[in] k Element index.
   * @return the anelasticStrainRate of element k
   */
  GEOS_HOST_DEVICE
  arraySlice1d< real64 const > getAnelasticStrainRate( localIndex const k ) const
  {
    return m_anelasticStrainRate[k];
  }

  /**
   * @brief Get shear modulus
   * @param[in] k Element index.
   * @return the shear modulus of element k
   */
  GEOS_HOST_DEVICE
  virtual real64 getShearModulus( localIndex const k ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_ERROR( "getShearModulus() not implemented for this model" );
    return 0;
  }

  /**
   * @name Update Interfaces: Stress and Stiffness
   *
   * We define a variety of interfaces for constitutive models using different
   * strain theories.  Derived classes only need to implement the subset of interfaces
   * most relevant to them.
   *
   * This group of interfaces returns stress and stiffness simultaneously, and
   * are most useful for implicit finite element formulations.
   */
  ///@{

  /**
   * @brief Small strain update.
   *
   * @param[in] k Element index.
   * @param[in] q Quadrature point index.
   * @param[in] timeIncrement time increment for rate-dependent models.
   * @param[in] strainIncrement Strain increment in Voight notation (linearized strain)
   * @param[out] stress New stress value (Cauchy stress)
   * @param[out] stiffness New tangent stiffness value
   */
  GEOS_HOST_DEVICE
  /**
   * this function is not virtual to avoid a compilation warning with nvcc.
   */
  void smallStrainUpdate( localIndex const k,
                          localIndex const q,
                          real64 const & timeIncrement,
                          real64 const ( &strainIncrement )[6],
                          real64 ( & stress )[6],
                          real64 ( & stiffness )[6][6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( timeIncrement );
    GEOS_UNUSED_VAR( strainIncrement );
    GEOS_UNUSED_VAR( stress );
    GEOS_UNUSED_VAR( stiffness );
    GEOS_ERROR( "smallStrainUpdate() not implemented for this model" );
  }

  GEOS_HOST_DEVICE
  virtual void smallStrainUpdate_ElasticOnly( localIndex const k,
                                              localIndex const q,
                                              real64 const & timeIncrement,
                                              real64 const ( &strainIncrement )[6],
                                              real64 ( & stress )[6],
                                              real64 ( & stiffness )[6][6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( timeIncrement );
    GEOS_UNUSED_VAR( strainIncrement );
    GEOS_UNUSED_VAR( stress );
    GEOS_UNUSED_VAR( stiffness );
    GEOS_ERROR( "smallStrainUpdate_ElasticOnly() not implemented for this model, or the model is already elastic." );
  }

  /**
   * @brief Small strain, stateless update.
   *
   * @param[in] k Element index.
   * @param[in] q Quadrature point index.
   * @param[in] totalStrain Total strain in Voight notation (linearized strain)
   * @param[out] stress New stress value (Cauchy stress)
   * @param[out] stiffness New tangent stiffness value
   */
  GEOS_HOST_DEVICE
  virtual void smallStrainNoStateUpdate( localIndex const k,
                                         localIndex const q,
                                         real64 const ( &totalStrain )[6],
                                         real64 ( & stress )[6],
                                         real64 ( & stiffness )[6][6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( totalStrain );
    GEOS_UNUSED_VAR( stress );
    GEOS_UNUSED_VAR( stiffness );
    GEOS_ERROR( "smallStrainNoStateUpdate() not implemented for this model" );
  }

  ///@}
  /**
   * @name Update Interfaces: Stress-Only
   *
   * We define a variety of interfaces for constitutive models using different
   * strain theories.  Derived classes only need to implement the subset of interfaces
   * most relevant to them.
   *
   * This group of interfaces returns stress only, with no stiffness, and
   * are most useful for explicit finite element formulations.
   *
   * @note
   * The base class versions implement a naive call to the versions
   * of the updates that returns both stress and stiffness, and then discards
   * the stiffness.  Derived classes can implement an optimized version to
   * avoid extranenous work, but we delegate this detail to them.
   */
  ///@{

  /**
   * @brief Small strain update, returning only stress.
   *
   * @param[in] k Element index.
   * @param[in] q Quadrature point index.
   * @param[in] timeIncrement time increment for rate-dependent models.
   * @param[in] strainIncrement Strain increment in Voight notation (linearized strain)
   * @param[out] stress New stress value (Cauchy stress)
   */
  GEOS_HOST_DEVICE
  virtual void smallStrainUpdate_StressOnly( localIndex const k,
                                             localIndex const q,
                                             real64 const & timeIncrement,
                                             real64 const ( &strainIncrement )[6],
                                             real64 ( & stress )[6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( timeIncrement );
    GEOS_UNUSED_VAR( strainIncrement );
    GEOS_UNUSED_VAR( stress );
    GEOS_ERROR( "smallStrainUpdate_StressOnly() not implemented for this model" );
  }


  /**
   * @brief Small strain, stateless update, returning only stress.
   *
   * @param[in] k Element index.
   * @param[in] q Quadrature point index.
   * @param[in] totalStrain total strain in Voight notation (linearized strain)
   * @param[out] stress New stress value (Cauchy stress)
   */
  GEOS_HOST_DEVICE
  virtual void smallStrainNoStateUpdate_StressOnly( localIndex const k,
                                                    localIndex const q,
                                                    real64 const ( &totalStrain )[6],
                                                    real64 ( & stress )[6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( totalStrain );
    GEOS_UNUSED_VAR( stress );
    GEOS_ERROR( "smallStrainNoStateUpdate_StressOnly() not implemented for this model" );
  }

  /**
   * @brief Helper to save point stress back to m_newStress array
   *
   * This is mostly defined for improving code readability.
   *
   * @param[in] k Element index.
   * @param[in] q Quadrature point index.
   * @param[in] stress Stress to be save to m_newStress[k][q]
   */
  GEOS_HOST_DEVICE
  GEOS_FORCE_INLINE
  void saveStress( localIndex const k,
                   localIndex const q,
                   real64 const ( &stress )[6] ) const
  {
    LvArray::tensorOps::copy< 6 >( m_newStress[k][q], stress );
  }

  /**
   * @brief Save converged state data at index (k,q)
   *
   * @param[in] k Element index.
   * @param[in] q Quadrature point index.
   */
  GEOS_HOST_DEVICE
  inline
  virtual void saveConvergedState( localIndex const k,
                                   localIndex const q ) const
  {
    LvArray::tensorOps::copy< 6 >( m_oldStress[k][q], m_newStress[k][q] );
  }

  /**
   * @brief Return the current elastic strain at a given material point (small-strain interface)
   *
   * @param k the element inex
   * @param q the quadrature index
   * @param elasticStrain Current elastic strain
   */
  GEOS_HOST_DEVICE
  virtual void getElasticStrain( localIndex const k,
                                 localIndex const q,
                                 real64 ( & elasticStrain )[6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( elasticStrain );
    GEOS_ERROR( "getElasticStrain() not implemented for this model" );
  }

  /**
   * @brief Return the current elastic strain increment at a given material point (small-strain interface)
   *
   * @param k the element inex
   * @param q the quadrature index
   * @param elasticStrainInc Current elastic strain increment
   */
  GEOS_HOST_DEVICE
  virtual void getElasticStrainInc( localIndex const k,
                                    localIndex const q,
                                    real64 ( & elasticStrainInc )[6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( elasticStrainInc );
    GEOS_ERROR( "getElasticStrainInc() of SolidBase was called." );
  }

  /**
   * @brief Perform a viscous (rate-dependent) state update
   *
   * @param beta time-dependent parameter
   */
  GEOS_HOST_DEVICE
  virtual void viscousStateUpdate( localIndex const k,
                                   localIndex const q,
                                   real64 beta ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( beta );
    GEOS_ERROR( "viscousStateUpdate() not implemented for this model" );
  }

  /**
   * @brief Remove the anelastic strain increment of the step from a strain increment
   *
   * The constitutive update then sees only the elastic (and inelastic) part, so damage
   * degradation, energy splits and plasticity all act on strain minus anelastic strain.
   *
   * @param[in] k Element index.
   * @param[inout] strainIncrement Strain increment (Voigt), modified in place
   */
  GEOS_HOST_DEVICE
  inline void removeAnelasticStrainIncrement( localIndex const k,
                                              real64 ( & strainIncrement )[6] ) const
  {
    if( m_enableAnelasticStrain == 0 )
    {
      return;
    }
    for( integer i = 0; i < 3; ++i )
    {
      strainIncrement[i] -= m_newAnelasticStrain[k][i] - m_oldAnelasticStrain[k][i];
    }
  }

  /**
   * @brief Return the strain energy density at a given material point
   *
   * @param k the element inex
   * @param q the quadrature index
   * @return Strain energy density
   */
  GEOS_HOST_DEVICE
  virtual real64 getStrainEnergyDensity( localIndex const k,
                                         localIndex const q ) const
  {
    auto const & stress = m_newStress[k][q];

    real64 strain[6]{};
    getElasticStrain( k, q, strain );

    real64 energy = 0;

    for( localIndex i=0; i<6; ++i )
    {
      energy += stress[i]*strain[i];  // contraction sigma:epsilon
    }
    energy *= 0.5;

    GEOS_ASSERT_MSG( energy >= 0.0, "negative strain energy density detected" );

    return energy;
  }

  /**
   * @brief Return the stiffness at a given element (small-strain interface)
   *
   * @note If the material model has a strain-dependent material stiffness (e.g.
   * any plasticity, damage, or nonlinear elastic model) then this interface will
   * not work.  Users should instead use one of the interfaces where a strain
   * tensor is provided as input.
   *
   * @note Given the limitations above, this function may be removed from the
   * public interface in the future.  Direct use in physics
   * solvers is discouraged.
   *
   * @param k the element number
   * @param stiffness the stiffness array
   */
  GEOS_HOST_DEVICE
  virtual void getElasticStiffness( localIndex const k, localIndex const q, real64 ( & stiffness )[6][6] ) const
  {
    GEOS_UNUSED_VAR( k );
    GEOS_UNUSED_VAR( q );
    GEOS_UNUSED_VAR( stiffness );
    GEOS_ERROR( "getElasticStiffness() not implemented for this model" );
  }

  /**
   * @brief Perform a finite-difference stiffness computation
   *
   * This method uses stress evaluations and finite differencing to
   * approximate the 6x6 stiffness matrix.
   *
   * @note This method only works for models providing the smallStrainUpdate
   * method returning a 6x6 stiffness, as it will primarily be used to check
   * the hand coded tangent against a finite difference reference.
   * A similar method would need to be implemented to check compressed stiffness,
   * stress-only, or finite-strain interfaces.
   *
   * @param k the element number
   * @param q the quadrature index
   * @param strainIncrement strain increment (on top of which a FD perturbation will be added)
   * @param stiffnessFD finite different stiffness approximation
   */
  GEOS_HOST_DEVICE
  void computeSmallStrainFiniteDifferenceStiffness( localIndex k,
                                                    localIndex q,
                                                    real64 const & timeIncrement,
                                                    real64 const ( &strainIncrement )[6],
                                                    real64 ( & stiffnessFD )[6][6] ) const
  {
    real64 stiffness[6][6]{};      // coded stiffness
    real64 stress[6]{};            // original stress
    real64 stressFD[6]{};          // perturbed stress
    real64 strainIncrementFD[6]{}; // perturbed strain
    real64 norm = 0;               // norm for scaling (note: method is fragile w.r.t. scaling)

    for( localIndex i=0; i<6; ++i )
    {
      strainIncrementFD[i] = strainIncrement[i];
      norm += fabs( strainIncrement[i] );
    }

    real64 eps = 1e-4*norm;     // finite difference perturbation

    smallStrainUpdate( k, q, timeIncrement, strainIncrement, stress, stiffness );

    for( localIndex i=0; i<6; ++i )
    {
      strainIncrementFD[i] += eps;

      if( i>0 )
      {
        strainIncrementFD[i-1] -= eps;
      }

      smallStrainUpdate( k, q, timeIncrement, strainIncrementFD, stressFD, stiffnessFD );

      for( localIndex j=0; j<6; ++j )
      {
        stiffnessFD[j][i] = (stressFD[j]-stress[j])/eps;
      }
    }

    return;
  }

  /**
   * @brief Perform a finite-difference check of the stiffness computation
   *
   * This method uses several stress evaluations and finite differencing to
   * approximate the 6x6 stiffness matrix, and then computes an error between
   * the coded stiffness method and the finite difference version.
   *
   * @note This method only works for models providing the smallStrainUpdate
   * method returning a 6x6 stiffness.
   *
   * @param k the element number
   * @param q the quadrature index
   * @param strainIncrement strain increment (on top of which a FD perturbation will be added)
   */
  GEOS_HOST_DEVICE
  bool checkSmallStrainStiffness( localIndex k,
                                  localIndex q,
                                  real64 const & timeIncrement,
                                  real64 const ( &strainIncrement )[6],
                                  bool print = false ) const
  {
    real64 stiffness[6][6]{};     // coded stiffness
    real64 stiffnessFD[6][6]{};   // finite difference approximation
    real64 stress[6]{};           // original stress

    smallStrainUpdate( k, q, timeIncrement, strainIncrement, stress, stiffness );
    computeSmallStrainFiniteDifferenceStiffness( k, q, timeIncrement, strainIncrement, stiffnessFD );

    // compute relative error between two versions

    real64 error = 0;
    real64 norm = 0;

    for( localIndex i=0; i<6; ++i )
    {
      for( localIndex j=0; j<6; ++j )
      {
        error += fabs( stiffnessFD[i][j]-stiffness[i][j] );
        norm += fabs( stiffnessFD[i][j] );
      }
    }
    error /= norm;

    // optional printing for debugging purposes

    if( print )
    {
      for( localIndex i=0; i<6; ++i )
      {
        for( localIndex j=0; j<6; ++j )
        {
          printf( "[%8.1e vs %8.1e] ", stiffnessFD[i][j], stiffness[i][j] );
        }
        printf( "\n" );
      }
    }

    return (error < 1e-3);
  }

};


/**
 * @class SolidBase
 * This class serves as the base class for solid constitutive models.
 */
class SolidBase : public constitutive::ConstitutiveBase
{
public:
  /**
   * @brief Constructor
   * @param name Name of the SolidBase object in the repository.
   * @param parent The parent group of the SolidBase object.
   */
  SolidBase( string const & name,
             Group * const parent );

  virtual void allocateConstitutiveData( dataRepository::Group & parent, localIndex const numPts ) override;

  /// Keys for data in this class
  struct viewKeyStruct : public ConstitutiveBase::viewKeyStruct
  {
    /// Default density key
    static constexpr char const * defaultDensityString() { return "defaultDensity"; }
    // Default drained linear thermal expansion coefficient key
    static constexpr char const * defaultThermalExpansionCoefficientString() { return "defaultDrainedLinearTEC"; }
    // Anelastic strain direction key
    static constexpr char const * anelasticStrainDirectionString() { return "anelasticStrainDirection"; }
    // Anelastic strain magnitude table key
    static constexpr char const * anelasticStrainTableNameString() { return "anelasticStrainTableName"; }
    // Enable stress modification due to anelastic strain key
    static constexpr char const * enableAnelasticStrainString() { return "enableAnelasticStrain"; }
  };

  /// Save state data in preparation for next timestep
  virtual void saveConvergedState() const override;

  /**
   * @brief Set the anelastic strain to direction * f(time_n + dt) for the coming step
   * @param time_n time at the beginning of the step
   * @param dt time step size
   * @note No-op without an anelastic strain table. Call after saveConvergedState.
   */
  void updateAnelasticStrainFromTable( real64 const time_n, real64 const dt ) const;

  /**
   * @brief Enable/disable inelasticity
   * @param flag Flag to disable (if true) or enable (if false) inelastic response
   */
  void disableInelasticity( bool const flag )
  {
    m_disableInelasticity = flag;
  }

  /**
   * @brief Number of elements storing solid data
   * @return Number of elements
   */
  localIndex numElem() const
  {
    return m_oldStress.size( 0 );
  }

  /**
   * @brief Number of quadrature points storing solid data
   * @return Number of quadrature points
   */
  localIndex numQuad() const
  {
    return m_oldStress.size( 1 );
  }

  /**
   * @name Accessors
   */
  ///@{

  /**
   * @brief Non-const/mutable accessor for stress
   * @return Accessor
   */
  arrayView3d< real64, solid::STRESS_USD > const getStress()
  {
    return m_newStress;
  }

  /**
   * @brief Const/non-mutable accessor for stress
   * @return Accessor
   */
  arrayView3d< real64 const, solid::STRESS_USD > const getStress() const
  {
    return m_newStress;
  }

  /**
   * @brief Non-const/Mutable accessor for density.
   * @return Accessor
   */
  arrayView2d< real64 > const getDensity()
  {
    return m_density;
  }

  /**
   * @brief Const/non-mutable accessor for density
   * @return Accessor
   */
  arrayView2d< real64 const > const getDensity() const
  {
    return m_density;
  }

  ///@}
  //

  /**
   *@brief Get bulkModulus vector
   *@return the bulkModulus of all elements
   */
  GEOS_HOST_DEVICE
  virtual arrayView1d< real64 const > getBulkModulus( ) const
  {
    GEOS_ERROR( "getBulkModulus() not implemented for this model" );

    array1d< real64 > out;
    return out.toViewConst();
  }

  /**
   *@brief Get shearModulus vector
   *@return the shearModulus of all elements
   */
  GEOS_HOST_DEVICE
  virtual arrayView1d< real64 const > getShearModulus( ) const
  {
    GEOS_ERROR( "getShearModulus() not implemented for this model" );

    array1d< real64 > out;
    return out.toViewConst();
  }

protected:

  /// Post-process XML input
  virtual void postInputInitialization() override;

  /// The current stress at a quadrature point (i.e. at timestep n, global newton iteration k)
  array3d< real64, solid::STRESS_PERMUTATION > m_newStress;

  /// The previous stress at a quadrature point (i.e. at timestep (n-1))
  array3d< real64, solid::STRESS_PERMUTATION > m_oldStress;

  /// The material density at a quadrature point.
  array2d< real64 > m_density;

  /// The default density for new allocations.
  real64 m_defaultDensity = 0;

  /// The thermal expansion coefficient for each upper level dimension (i.e. cell) of *this
  array1d< real64 > m_thermalExpansionCoefficient;

  /// The default value of the thermal expansion coefficient for any new allocations.
  real64 m_defaultThermalExpansionCoefficient = 0;

  /// Flag to disable inelasticity (plasticity, damage, etc.)
  bool m_disableInelasticity = false;

  /// The anelastic strain rate (i.e. chemistry, electrochemistry, etc.)
  array2d< real64 > m_anelasticStrainRate;

  /// The current accumulated anelastic strain components.
  array2d< real64 > m_newAnelasticStrain;

  /// The previous accumulated anelastic strain components.
  array2d< real64 > m_oldAnelasticStrain;

  /// Normal components of the anelastic strain per unit table magnitude
  R1Tensor m_anelasticStrainDirection = { 0.0, 0.0, 0.0 };

  /// Name of the table giving the anelastic strain magnitude as a function of time
  string m_anelasticStrainTableName;

  /// Flag to enable stress modification due to anelastic strain
  integer m_enableAnelasticStrain;

};

} // namespace constitutive
} // namespace geos

#endif /* GEOS_CONSTITUTIVE_SOLID_SOLIDBASE_HPP_ */
