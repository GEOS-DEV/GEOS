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
 * The unknowns are the nodal displacements u and one traction vector t per fracture element (piecewise constant),
 * expressed in the local frame of the element. The contact conditions depend on the fracture state, which is
 * updated in an outer configuration loop. The traction equations are stabilized with a TPFA-based jump term
 * (stabilizationName). The formulation is the algebraically stabilized Lagrange multiplier method of
 * Franceschini, Castelletto, White and Tchelepi, Comput. Methods Appl. Mech. Engrg. 368 (2020) 113161,
 * doi:10.1016/j.cma.2020.113161, with the opposite sign for the force and stabilization terms (see the comments
 * in assembleForceResidualDerivativeWrtTraction).
 *
 * Conventions: column 0 of the rotation matrix R is the normal n, pointing from the first face of the element
 * towards the second; the jump g is the displacement of the second face minus that of the first, in the local
 * frame, so g_N = g[0] > 0 is opening; t_N = t[0] < 0 in compression; gOld is the jump of the previous time step.
 *
 * Residuals (r = f_ext - f_int, Jacobian dr/du, as in the solid mechanics kernels), with A_a the integral of the
 * shape function of face node a (computeFaceNodalArea) and |e| the element area:
 * - force on the face nodes: + A_a R t on the first face and - A_a R t on the second face, so a compressive t_N
 *   pushes the faces apart (assembleForceResidualDerivativeWrtTraction);
 * - traction equations (assembleTractionResidualDerivativeWrtDisplacementAndTraction), by state:
 *   - Stick: |e| g_N = 0 and |e| ( g_T - gOld_T ) = 0;
 *   - Slip and NewSlip: |e| g_N = 0 and |e| ( t_T - tau_lim s / |s| ) = 0, with s = g_T - gOld_T the slip
 *     increment and tau_lim the limit of the friction law evaluated with t_N. When |s| is below the sliding
 *     tolerance, or at the first Newton iteration of a NewSlip element, the direction of t_T is used instead:
 *     |e| t_T ( 1 - tau_lim / |t_T| ) = 0;
 *   - Open: |e| t = 0.
 *   The derivatives with respect to u are assembled for every state but Open, those with respect to t for every
 *   state but Stick.
 * - stabilization (assembleStabilization): for each pair of fracture elements sharing an edge, a term built from
 *   a local compliance estimate times the difference of their tractions, on the components that are constrained
 *   by the state (three for Stick, the normal one for Slip and NewSlip, none for Open). The normal component uses
 *   the traction and the tangential ones the traction increment of the time step.
 *
 * State update (updateConfiguration), after each converged Newton loop, for each element:
 * - Open becomes Stick if g_N <= -normalDisplacementTolerance;
 * - any other state becomes Open if t_N > normalTractionTolerance;
 * - otherwise, with tau = |t_T| and tau_lim the limit of the friction law, a hysteresis of relative width
 *   m_slidingCheckTolerance (0.05, hard-coded) is applied: a Stick element with tau >= tau_lim uses
 *   tau ( 1 - 0.05 ), a Slip or NewSlip element with tau <= tau_lim uses tau ( 1 + 0.05 ); the element is then
 *   NewSlip (if it was Stick) or Slip if this tau exceeds tau_lim, and Stick otherwise. A Stick element thus starts
 *   sliding only above tau_lim / 0.95 and a sliding element sticks again only below tau_lim / 1.05.
 * The loop converges when the area of the elements whose state changed (NewSlip and Slip counted as the same
 * state) is at most configurationTolerance times the fracture area.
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
   * @details For each of the two adjacent cells, a diagonal stiffness is estimated along each coordinate direction
   *   j as k_j = E / ((1 + nu)(1 - 2 nu)) * 4/9 * (2 - 3 nu) * V / L_j^2, with V the cell volume and L_j the extent
   *   of its bounding box along j ("like it was an hexahedron" in the code; the origin of the factors is not
   *   documented). The compliances of the two cells are added and rotated to the local frame,
   *   C = area * R^T diag( 1/k_0 + 1/k_1 ) R, and E and M = K + 4/3 G are averaged over the two cells. Then:
   *   - normal displacement tolerance = C_00 * E / 2e7;
   *   - sliding tolerance = sqrt( C_11^2 + C_22^2 ) * E / 2e7;
   *   - normal traction tolerance = 0.5 * M / L_x * normal displacement tolerance, with L_x the average extent of the
   *     two cells along x only, whatever the orientation of the fracture.
   *   The factors 2e7 and 0.5 are hard-coded and their origin is not documented in the code.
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

  /// Relative width of the hysteresis of the stick/slip check in updateConfiguration (hard-coded, not an input)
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

  /**
   * @brief Accelerate the stick/slip decision of a Stick element across configuration iterations.
   * @details The yield function x = tau - tau_lim of the element is stored over the iterations (x0, x1, x2 and the
   *   unaccelerated x1_tilde, x2_tilde). From the third iteration on, when the element is within
   *   localYieldAccelerationBuffer / (iteration - 1) of the limit, a relaxation factor
   *   omega1 = -omega0 ( x1_tilde - x0 ) / ( ( x1_tilde - x0 ) - ( x2_tilde - x1 ) ) gives the extrapolated value
   *   x2 = ( 1 - omega1 ) x1 + omega1 x2_tilde, and the element becomes NewSlip if ( x2 + tau_lim ) ( 1 - 0.05 )
   *   exceeds tau_lim.
   * @param subRegion the fracture subregion holding the yield fields
   * @param configurationLoopIter the configuration iteration
   * @param kfe the fracture element
   * @param currentTau_unscaled the tangential traction norm
   * @param limitTau the limit tangential traction
   * @param currentTau the tangential traction norm after the hysteresis scaling
   * @param fractureState the fracture state, set to NewSlip when the extrapolated yield is reached
   */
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
