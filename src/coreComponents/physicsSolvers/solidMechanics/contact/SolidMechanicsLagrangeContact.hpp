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
 * @file SolidMechanicsLagrangeContact.hpp
 *
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSLAGRANGECONTACT_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSLAGRANGECONTACT_HPP_

#include "physicsSolvers/solidMechanics/contact/ContactSolverBase.hpp"

namespace geos
{

class NumericalMethodsManager;

/**
 * @class SolidMechanicsLagrangeContact
 * @brief Contact mechanics on conforming fractures with Lagrange multipliers.
 *
 * The unknowns are the nodal displacements and one traction vector per fracture element (piecewise constant),
 * expressed in the local frame of the element. The contact conditions depend on the fracture state, which is
 * updated in an outer configuration loop. The traction equations are stabilized with a TPFA-based jump term
 * (stabilizationName).
 */
class SolidMechanicsLagrangeContact : public ContactSolverBase
{
public:
  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  SolidMechanicsLagrangeContact( const string & name,
                                 Group * const parent );

  /// Destructor
  ~SolidMechanicsLagrangeContact() override;

  /**
   * @brief name of the solver in the object catalog
   * @return string that contains the catalog name to generate a new SolidMechanicsLagrangeContact object through the object
   * catalog.
   */
  static string catalogName()
  {
    return "SolidMechanicsLagrangeContact";
  }
  /**
   * @copydoc PhysicsSolverBase::getCatalogName()
   */
  string getCatalogName() const override { return catalogName(); }

  /// Add the traction field and the fracture regions to the stabilization flux approximation.
  virtual void initializePreSubGroups() override;

  /**
   * @brief Register the Lagrange contact fields (rotation matrix, tolerances, traction increments) on the mesh.
   * @param MeshBodies the group of mesh bodies
   */
  virtual void registerDataOnMesh( Group & MeshBodies ) override final;

  /// @copydoc PhysicsSolverBase::setupDofs
  virtual void
  setupDofs( DomainPartition const & domain,
             DofManager & dofManager ) const override;

  /// @copydoc PhysicsSolverBase::setSparsityPattern
  virtual void setSparsityPattern( DomainPartition & domain,
                                   DofManager & dofManager,
                                   CRSMatrix< real64, globalIndex > & localMatrix,
                                   SparsityPattern< globalIndex > & pattern ) override;

  /// @copydoc PhysicsSolverBase::createPreconditioner
  virtual std::unique_ptr< PreconditionerBase< LAInterface > >
  createPreconditioner( DomainPartition & domain ) const override;

  /// @copydoc PhysicsSolverBase::implicitStepSetup
  virtual void
  implicitStepSetup( real64 const & time_n,
                     real64 const & dt,
                     DomainPartition & domain ) override final;

  /**
   * @brief Complete the time step: accept the solution and save the start-of-step values of the next step.
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the domain partition
   */
  virtual void
  implicitStepComplete( real64 const & time_n,
                        real64 const & dt,
                        DomainPartition & domain ) override final;

  /// @copydoc PhysicsSolverBase::assembleSystem
  virtual void
  assembleSystem( real64 const time,
                  real64 const dt,
                  DomainPartition & domain,
                  DofManager const & dofManager,
                  CRSMatrixView< real64, globalIndex const > const & localMatrix,
                  arrayView1d< real64 > const & localRhs ) override;

  /// @copydoc PhysicsSolverBase::calculateResidualNorm
  virtual real64
  calculateResidualNorm( real64 const & time,
                         real64 const & dt,
                         DomainPartition const & domain,
                         DofManager const & dofManager,
                         arrayView1d< real64 const > const & localRhs ) override;

  /// @copydoc PhysicsSolverBase::applySystemSolution
  virtual void
  applySystemSolution( DofManager const & dofManager,
                       arrayView1d< real64 const > const & localSolution,
                       real64 const scalingFactor,
                       real64 const dt,
                       DomainPartition & domain ) override;

  /// @copydoc PhysicsSolverBase::resetStateToBeginningOfStep
  virtual void
  resetStateToBeginningOfStep( DomainPartition & domain ) override;

  /// @copydoc PhysicsSolverBase::updateState
  void updateState( DomainPartition & domain ) override final;

  /**
   * @brief Assemble the contact terms: force residual derivative with respect to the traction, traction
   *   residual and its derivatives, and the stabilization.
   * @param time the time at the beginning of the step
   * @param dt the time step size
   * @param domain the domain partition
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleContact( real64 const time,
                        real64 const dt,
                        DomainPartition & domain,
                        DofManager const & dofManager,
                        CRSMatrixView< real64, globalIndex const > const & localMatrix,
                        arrayView1d< real64 > const & localRhs );

  /**
   * @brief Assemble the contribution of the fracture traction to the nodal force residual and its derivative
   *   with respect to the traction.
   * @param mesh the mesh level
   * @param regionNames the names of the target regions
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleForceResidualDerivativeWrtTraction( MeshLevel const & mesh,
                                                   string_array const & regionNames,
                                                   DofManager const & dofManager,
                                                   CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                   arrayView1d< real64 > const & localRhs );

  /**
   * @brief Assemble the traction (contact constraint) residual, which depends on the fracture state, and its
   *   derivatives with respect to the displacement and to the traction.
   * @param mesh the mesh level
   * @param regionNames the names of the target regions
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleTractionResidualDerivativeWrtDisplacementAndTraction( MeshLevel const & mesh,
                                                                     string_array const & regionNames,
                                                                     DofManager const & dofManager,
                                                                     CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                                     arrayView1d< real64 > const & localRhs );

  /**
   * @brief Assemble the contribution of the fracture fluid pressure to the nodal force residual.
   * @param mesh the mesh level
   * @param regionNames the names of the target regions
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleForceResidualPressureContribution( MeshLevel const & mesh,
                                                  string_array const & regionNames,
                                                  DofManager const & dofManager,
                                                  CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                  arrayView1d< real64 > const & localRhs );

  /**
   * @brief Assemble the stabilization of the traction equations, built on the stencil of the TPFA
   *   discretization named by stabilizationName.
   * @param mesh the mesh level
   * @param numericalMethodManager the numerical methods manager
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleStabilization( MeshLevel const & mesh,
                              NumericalMethodsManager const & numericalMethodManager,
                              DofManager const & dofManager,
                              CRSMatrixView< real64, globalIndex const > const & localMatrix,
                              arrayView1d< real64 > const & localRhs );

  /// @copydoc PhysicsSolverBase::resetConfigurationToDefault
  bool resetConfigurationToDefault( DomainPartition & domain ) const override final;

  /// @copydoc PhysicsSolverBase::updateConfiguration
  bool updateConfiguration( DomainPartition & domain,
                            integer const configurationLoopIter ) override final;

  /**
   * @brief Check whether all fracture elements are in the stick state.
   * @param domain the domain partition
   * @return true if no element is in the new slip, slip or open state
   */
  bool isFractureAllInStickCondition( DomainPartition const & domain ) const;

  /**
   * @brief Compute the rotation matrix of each fracture element from the face normal.
   * @param domain the domain partition
   */
  void computeRotationMatrices( DomainPartition & domain ) const;

  /**
   * @brief Compute the normal displacement, normal traction and sliding tolerances of each fracture element
   *   used in the configuration update.
   * @param domain the domain partition
   */
  void computeTolerances( DomainPartition & domain ) const;

  /// Machine epsilon for real64
  real64 const machinePrecision = std::numeric_limits< real64 >::epsilon();

  /**
   * @brief Get the name of the stabilization (TPFA) discretization.
   * @return the name of the stabilization discretization
   */
  string getStabilizationName() const { return m_stabilizationName; }

protected:

  /**
   * @brief Compute the norm of the traction residual.
   * @param domain the domain partition
   * @param dofManager the degree-of-freedom manager
   * @param localRhs the local right-hand side vector
   * @return the norm of the traction residual
   */
  real64 calculateContactResidualNorm( DomainPartition const & domain,
                                       DofManager const & dofManager,
                                       arrayView1d< real64 const > const & localRhs );

  /// Check the input and set the MGR strategy.
  virtual void postInputInitialization() override final;

  /// Select the Lagrangian contact MGR strategy when the MGR preconditioner is used.
  void setMGRStrategy();

private:
  string m_stabilizationName;

  real64 const m_slidingCheckTolerance = 0.05;

  real64 m_stabilizationScalingCoefficient = 1.0;

  void computeFaceDisplacementJump( DomainPartition & domain );

  struct viewKeyStruct : ContactSolverBase::viewKeyStruct
  {
    constexpr static char const * stabilizationNameString() { return "stabilizationName"; }

    constexpr static char const * rotationMatrixString() { return "rotationMatrix"; }

    constexpr static char const * normalDisplacementToleranceString() { return "normalDisplacementTolerance"; }

    constexpr static char const * normalTractionToleranceString() { return "normalTractionTolerance"; }

    constexpr static char const * slidingToleranceString() { return "slidingTolerance"; }

    constexpr static char const * transMultiplierString() { return "penaltyStiffnessTransMultiplier"; }

    constexpr static char const * stabilizationScalingCoefficientString() { return "stabilizationScalingCoefficient"; }

    constexpr static char const * useLocalYieldAccelerationString() { return "useLocalYieldAcceleration"; }

    constexpr static char const * localYieldAccelerationBufferString() { return "localYieldAccelerationBuffer"; }
  };

  /// Member variables and functions needed for yield acceleration. Naming convention follows ( Jiang & Tchelepi, 2019 )

  integer m_useLocalYieldAcceleration; // flag for applying acceleration to yield
  real64 m_localYieldAccelerationBuffer; // buffer to control the acceleration

  void tryLocalYieldAcceleration( FaceElementSubRegion & subRegion,
                                  integer configurationLoopIter,
                                  localIndex kfe,
                                  real64 currentTau_unscaled,
                                  real64 limitTau,
                                  real64 currentTau,
                                  integer & fractureState );

};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSLAGRANGECONTACT_HPP_ */
