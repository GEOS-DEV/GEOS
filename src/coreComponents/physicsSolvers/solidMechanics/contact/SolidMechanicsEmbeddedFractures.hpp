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

/*
 * SolidMechanicsEmbeddedFractures.hpp
 *
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSEMBEDDEDFRACTURES_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSEMBEDDEDFRACTURES_HPP_

#include "physicsSolvers/solidMechanics/contact/ContactSolverBase.hpp"

namespace geos
{

/**
 * @class SolidMechanicsEmbeddedFractures
 * @brief Contact mechanics on embedded fractures (EFEM).
 *
 * The fractures cut the cells and are represented by an element-wise constant displacement jump, the unknown of
 * the fracture equations, in addition to the nodal displacements. The traction is computed from the jump by the
 * contact law, which uses the penalty stiffness contactPenaltyStiffness. With useStaticCondensation, the jump
 * unknowns are condensed out of the global system.
 */
class SolidMechanicsEmbeddedFractures : public ContactSolverBase
{
public:
  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  SolidMechanicsEmbeddedFractures( const string & name,
                                   Group * const parent );

  /**
   * @brief name of the solver in the object catalog
   * @return string that contains the catalog name to generate a new SolidMechanicsEmbeddedFractures object through the object
   * catalog.
   */
  static string catalogName()
  {
    return "SolidMechanicsEmbeddedFractures";
  }
  /**
   * @copydoc PhysicsSolverBase::getCatalogName()
   */
  string getCatalogName() const override { return catalogName(); }

  /**
   * @brief Register the embedded fracture fields (derivative of the traction with respect to the jump) on the mesh.
   * @param meshBodies the group of mesh bodies
   */
  virtual void registerDataOnMesh( dataRepository::Group & meshBodies ) override final;

  /// @copydoc PhysicsSolverBase::setupDofs
  virtual void setupDofs( DomainPartition const & domain,
                          DofManager & dofManager ) const override;

  /// @copydoc PhysicsSolverBase::setSparsityPattern
  virtual void setSparsityPattern( DomainPartition & domain,
                                   DofManager & dofManager,
                                   CRSMatrix< real64, globalIndex > & localMatrix,
                                   SparsityPattern< globalIndex > & pattern ) override;

  /**
   * @brief Complete the time step: accept the solution and save the start-of-step values of the next step.
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the domain partition
   */
  virtual void implicitStepComplete( real64 const & time_n,
                                     real64 const & dt,
                                     DomainPartition & domain ) override final;

  /**
   * @brief Update the elastic slip of each fracture element through the friction law.
   * @tparam WRAPPER_TYPE type of the friction law kernel wrapper
   * @param subRegion the embedded surface subregion
   * @param frictionWrapper the friction law kernel wrapper
   * @param dispJump the displacement jump
   * @param oldDispJump the displacement jump at the beginning of the time step
   * @param traction the traction
   * @param fractureState the fracture state
   */
  template< typename WRAPPER_TYPE >
  static void updateElasticSlip( EmbeddedSurfaceSubRegion const & subRegion,
                                 WRAPPER_TYPE & frictionWrapper,
                                 arrayView2d< real64 const > const & dispJump,
                                 arrayView2d< real64 const > const & oldDispJump,
                                 arrayView2d< real64 const > const & traction,
                                 arrayView1d< integer > const & fractureState );

  /// @copydoc PhysicsSolverBase::assembleSystem
  virtual void assembleSystem( real64 const time,
                               real64 const dt,
                               DomainPartition & domain,
                               DofManager const & dofManager,
                               CRSMatrixView< real64, globalIndex const > const & localMatrix,
                               arrayView1d< real64 > const & localRhs ) override;

  /**
   * @brief Compute the norm of the global residual (displacement and contact equations).
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the domain partition
   * @param dofManager the degree-of-freedom manager
   * @param localRhs the local right-hand side vector
   * @return the norm of the residual
   */
  virtual real64
  calculateResidualNorm( real64 const & time_n,
                         real64 const & dt,
                         DomainPartition const & domain,
                         DofManager const & dofManager,
                         arrayView1d< real64 const > const & localRhs ) override;

  /**
   * @brief Compute the norm of the residual of the fracture (jump) equations.
   * @param domain the domain partition
   * @param dofManager the degree-of-freedom manager
   * @param localRhs the local right-hand side vector
   * @return the norm of the fracture residual
   */
  real64 calculateFractureResidualNorm( DomainPartition const & domain,
                                        DofManager const & dofManager,
                                        arrayView1d< real64 const > const & localRhs );

  /// @copydoc PhysicsSolverBase::applySystemSolution
  virtual void
  applySystemSolution( DofManager const & dofManager,
                       arrayView1d< real64 const > const & localSolution,
                       real64 const scalingFactor,
                       real64 const dt,
                       DomainPartition & domain ) override;

  /// @copydoc PhysicsSolverBase::resetStateToBeginningOfStep
  virtual void resetStateToBeginningOfStep( DomainPartition & domain ) override final;

  /// @copydoc PhysicsSolverBase::updateState
  void updateState( DomainPartition & domain ) override final;

  /**
   * @brief Add the number of non-zero entries induced by the coupling between the nodal displacements and the
   *   displacement jumps.
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the number of non-zero entries of each row
   */
  void addCouplingNumNonzeros( DomainPartition & domain,
                               DofManager & dofManager,
                               arrayView1d< localIndex > const & rowLengths ) const;

  /**
   * @brief add the sparsity pattern induced by the coupling
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param pattern the sparsity pattern
   */
  void addCouplingSparsityPattern( DomainPartition const & domain,
                                   DofManager const & dofManager,
                                   SparsityPatternView< globalIndex > const & pattern ) const;

  /**
   * @brief Apply the traction values prescribed by field specifications on the fracture elements.
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the domain partition
   */
  void applyTractionBC( real64 const time_n,
                        real64 const dt,
                        DomainPartition & domain );

  /// @copydoc PhysicsSolverBase::updateConfiguration
  virtual bool updateConfiguration( DomainPartition & domain,
                                    integer configurationLoopIter ) override final;

  /**
   * @brief Whether the displacement jumps are condensed out of the global system.
   * @return true if static condensation is used
   */
  bool useStaticCondensation() const { return m_useStaticCondensation; }

  /// Keys of the data registered by the embedded fracture solver
  struct viewKeyStruct : ContactSolverBase::viewKeyStruct
  {
    /// @return string key for the static condensation flag
    constexpr static char const * useStaticCondensationString() { return "useStaticCondensation"; }

    /// @return string key for the penalty stiffness, same key as in SolidMechanicsLagrangianFEM which registers it
    constexpr static char const * contactPenaltyStiffnessString() { return "contactPenaltyStiffness"; }
  };

protected:

  /// Compute the initial traction from the initial displacement jump (calls updateState).
  virtual void initializePostInitialConditionsPreSubGroups() override final;

  /// Set the MGR strategy, or the AMG options when static condensation is used.
  virtual void postInputInitialization() override final;

  /// Select the embedded fracture MGR strategy when the MGR preconditioner is used.
  void setMGRStrategy();

private:

  void updateJump( DofManager const & dofManager,
                   real64 const dt,
                   DomainPartition & domain );

  /// decide whether to use static condensation or not
  integer m_useStaticCondensation;

  // The penalty stiffness is the member m_contactPenaltyStiffness of SolidMechanicsLagrangianFEM, made a required
  // input in the constructor of this solver.
  // TODO: activate when solidMechanicsPenalty contact is used and this is removed from base solver.
  // real64 m_contactPenaltyStiffness;

};


} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSEMBEDDEDFRACTURES_HPP_ */
