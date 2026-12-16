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
 * SolidMechanicsAugmentedLagrangianContact.hpp
 *
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSAUGMENTEDLAGRANGIANCONTACT_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSAUGMENTEDLAGRANGIANCONTACT_HPP_

#include "common/format/Format.hpp"
#include "common/logger/Logger.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactSolverBase.hpp"

namespace geos
{

/**
 * @class SolidMechanicsAugmentedLagrangianContact
 * @brief Contact mechanics on conforming fractures with an augmented Lagrangian method.
 *
 * The unknowns of the linear system are the nodal displacements u and the bubble displacements b of the fracture
 * faces. The traction t of each fracture element is not an unknown: it is the Lagrange multiplier estimate,
 * updated in the outer configuration loop (updateConfiguration). The approach follows Frigo, Castelletto, Cusini,
 * Settgast and Tchelepi, J. Comput. Phys. (2026), doi:10.1016/j.jcp.2026.114988; where the two differ, the code
 * is described here.
 *
 * Conventions, as in the conforming contact kernels:
 * - local frame: column 0 of the rotation matrix is the normal n, columns 1 and 2 the tangents;
 * - jump: g = R^T ( Atu u + Atb b ) / area, the displacement of the second face minus that of the first face,
 *   in the local frame (DispJumpUpdate); g_N = g[0] > 0 is opening;
 * - traction: t_N = t[0] < 0 in compression, t_N > 0 is tension; the limit of the Coulomb law is c - mu t_N.
 *
 * Penalty array (field iterativePenalty, 5 columns per element):
 * - column 0: normal penalty k_N = iterPenaltyN * M / h;
 * - column 1: tangential penalty k_T = iterPenaltyT * M / h;
 *   with M the average constrained modulus of the two adjacent cells and h their average characteristic length
 *   (computeTolerances). Columns 0 and 1 are set once per time step and are not changed by the outer loop.
 * - columns 2, 3, 4: entries 11, 22 and 12 of the tangential block of the derivative of the traction with
 *   respect to the jump, used by the ALMSimultaneous kernel. In implicitStepSetup (simultaneous only) they are
 *   k_T, k_T, 0 for stick elements and 0 otherwise; each outer iteration that does not converge overwrites
 *   them with the consistent tangent of the return mapping (UpdateStateKernel).
 *
 * Trial traction and return mapping (CoulombFrictionUpdates::updateTraction):
 *   tTrial_N = t_N + k_N g_N,   tTrial_T = t_T + k_T ( g_T - g_T^n ),
 * with g^n the jump at the beginning of the time step; the element opens (zero traction) if tTrial_N is above
 * the tolerance, and tTrial_T is projected on the Coulomb cone otherwise (Stick inside, Slip on the cone).
 *
 * Newton loop (assembleContact): the residual of u and b receives -(R^T Atu)^T tNew and -(R^T Atb)^T tNew.
 * - simultaneous = 0 (ALM kernel): tNew is the return mapping of the trial traction at each assembly, with its
 *   consistent tangent;
 * - simultaneous = 1 (ALMSimultaneous kernel): tNew = t + K [ g_N, g_T - g_T^n ] with K the frozen penalty
 *   matrix of columns 0, 2, 3, 4, linear in the jump, with no return mapping during the Newton loop.
 * In both cases t itself only changes in updateConfiguration.
 *
 * Outer loop (updateConfiguration), after each converged Newton loop:
 * 1. tNew is computed from t and the current jump (ComputeTractionKernel or ComputeTractionSimultaneousKernel);
 * 2. each element is checked (ConstraintCheckKernel, codes in CoulombFrictionUpdates::constraintCheck);
 * 3. if every element passes, t = tNew and the time step is complete;
 * 4. otherwise t is replaced by the return mapping of the trial traction (multiplier update
 *    t = P( t + k g )), the fracture state and the columns 2 to 4 of the penalty array are updated
 *    (UpdateStateKernel), the stick and slip lists are rebuilt, and Newton restarts.
 */
class SolidMechanicsAugmentedLagrangianContact : public ContactSolverBase
{
public:
  /// The contact is stabilized with face bubble functions, which carry their own (bubble displacement) DOFs
  static constexpr bool hasFaceBubbles = true;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  SolidMechanicsAugmentedLagrangianContact( const string & name,
                                            Group * const parent );

  /// Destructor
  ~SolidMechanicsAugmentedLagrangianContact() override;

  /**
   * @brief name of the solver in the object catalog
   * @return string that contains the catalog name to generate a new SolidMechanicsAugmentedLagrangianContact object through the object
   * catalog.
   */
  static string catalogName()
  {
    return "SolidMechanicsAugmentedLagrangianContact";
  }
  /**
   * @copydoc PhysicsSolverBase::getCatalogName()
   */
  string getCatalogName() const override { return catalogName(); }

  /// Create the finite elements used on the quadrilateral and triangular fracture faces.
  virtual void postInputInitialization() override;

  /**
   * @brief Register the augmented Lagrangian contact fields on the mesh.
   * @param meshBodies the group of mesh bodies
   */
  virtual void registerDataOnMesh( dataRepository::Group & meshBodies ) override final;

  /// Check the quadrature rule on tetrahedral meshes and the solid model used by the face bubble kernels.
  virtual void initializePostInitialConditionsPreSubGroups() override;

  /// @copydoc PhysicsSolverBase::setupDofs
  virtual void setupDofs( DomainPartition const & domain,
                          DofManager & dofManager ) const override;

  /// @copydoc PhysicsSolverBase::setupSystem
  virtual void setupSystem( DomainPartition & domain,
                            DofManager & dofManager,
                            CRSMatrix< real64, globalIndex > & localMatrix,
                            ParallelVector & rhs,
                            ParallelVector & solution,
                            bool const setSparsity = true ) override final;

  /// @copydoc PhysicsSolverBase::setSparsityPattern
  virtual void setSparsityPattern( DomainPartition & domain,
                                   DofManager & dofManager,
                                   CRSMatrix< real64, globalIndex > & localMatrix,
                                   SparsityPattern< globalIndex > & pattern ) override final;

  /// @copydoc PhysicsSolverBase::implicitStepSetup
  virtual void implicitStepSetup( real64 const & time_n,
                                  real64 const & dt,
                                  DomainPartition & domain ) override final;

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
   * @brief Rewind the contact state to the beginning of the time step (e.g. on a time-step cut):
   *        nodal and bubble displacements, tractions, iterative penalty coefficients,
   *        displacement jumps and fracture states.
   * @param domain the domain partition
   */
  virtual void resetStateToBeginningOfStep( DomainPartition & domain ) override;

  /// @copydoc PhysicsSolverBase::assembleSystem
  virtual void assembleSystem( real64 const time,
                               real64 const dt,
                               DomainPartition & domain,
                               DofManager const & dofManager,
                               CRSMatrixView< real64, globalIndex const > const & localMatrix,
                               arrayView1d< real64 > const & localRhs ) override;

  /**
   * @brief Assemble the contact terms (bubble and nodal contributions of the fracture traction).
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
   * @brief Assemble the contribution of the fracture fluid pressure to the nodal force residual.
   * @param domain the domain partition
   * @param dt the time step size
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleForceResidualPressureContribution( DomainPartition & domain,
                                                  real64 const & dt,
                                                  DofManager const & dofManager,
                                                  CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                  arrayView1d< real64 > const & localRhs );

  /**
   * @brief Compute the norm of the global residual (displacement and contact equations).
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param domain the domain partition
   * @param dofManager the degree-of-freedom manager
   * @param localRhs the local right-hand side vector
   * @return the norm of the residual
   */
  virtual real64 calculateResidualNorm( real64 const & time_n,
                                        real64 const & dt,
                                        DomainPartition const & domain,
                                        DofManager const & dofManager,
                                        arrayView1d< real64 const > const & localRhs ) override;

  /// @copydoc PhysicsSolverBase::applySystemSolution
  virtual void applySystemSolution( DofManager const & dofManager,
                                    arrayView1d< real64 const > const & localSolution,
                                    real64 const scalingFactor,
                                    real64 const dt,
                                    DomainPartition & domain ) override;

  /// @copydoc PhysicsSolverBase::updateState
  void updateState( DomainPartition & domain ) override final;

  /// @copydoc PhysicsSolverBase::updateConfiguration
  virtual bool updateConfiguration( DomainPartition & domain,
                                    integer configurationLoopIter ) override final;


  /**
   * @brief Loop over the finite element type on the fracture subregions of meshName and apply callback.
   * @tparam LAMBDA The callback function type
   * @param meshName The mesh name.
   * @param lambda The callback function. Take the finite element type name and the list of face element of the same type.
   */
  template< typename LAMBDA >
  void forFiniteElementOnFractureSubRegions( string const & meshName, LAMBDA && lambda ) const
  {

    stdMap< string,
            array1d< localIndex > > const & faceTypesToFaceElements = m_faceTypesToFaceElements.at( meshName );

    for( const auto & [finiteElementName, faceElementList] : faceTypesToFaceElements )
    {
      arrayView1d< localIndex const > const faceElemList = faceElementList.toViewConst();

      finiteElement::FiniteElementBase const & subRegionFE = *(m_faceTypeToFiniteElements.at( finiteElementName ));

      lambda( finiteElementName, subRegionFE, faceElemList );
    }

  }

  /**
   * @brief Loop over the finite element type on the stick fracture subregions of meshName and apply callback.
   * @tparam LAMBDA The callback function type
   * @param meshName The mesh name.
   * @param lambda The callback function. Take the finite element type name and the list of face element of the same type.
   */
  template< typename LAMBDA >
  void forFiniteElementOnStickFractureSubRegions( string const & meshName, LAMBDA && lambda ) const
  {

    bool const isStickState = true;

    stdMap< string, array1d< localIndex > > const &
    faceTypesToFaceElements = m_faceTypesToFaceElementsStick.at( meshName );

    for( const auto & [finiteElementName, faceElementList] : faceTypesToFaceElements )
    {
      arrayView1d< localIndex const > const faceElemList = faceElementList.toViewConst();

      finiteElement::FiniteElementBase const & subRegionFE = *(m_faceTypeToFiniteElements.at( finiteElementName ));

      lambda( finiteElementName, subRegionFE, faceElemList, isStickState );
    }

  }

  /**
   * @brief Loop over the finite element type on the slip fracture subregions of meshName and apply callback.
   * @tparam LAMBDA The callback function type
   * @param meshName The mesh name.
   * @param lambda The callback function. Take the finite element type name and the list of face element of the same type.
   */
  template< typename LAMBDA >
  void forFiniteElementOnSlipFractureSubRegions( string const & meshName, LAMBDA && lambda ) const
  {

    bool const isStickState = false;

    stdMap< string, array1d< localIndex > > const &
    faceTypesToFaceElements = m_faceTypesToFaceElementsSlip.at( meshName );

    for( const auto & [finiteElementName, faceElementList] : faceTypesToFaceElements )
    {
      arrayView1d< localIndex const > const faceElemList = faceElementList.toViewConst();

      finiteElement::FiniteElementBase const & subRegionFE = *(m_faceTypeToFiniteElements.at( finiteElementName ));

      lambda( finiteElementName, subRegionFE, faceElemList, isStickState );
    }

  }

  /**
   * @brief Create the list of finite elements of the same type for each FaceElementSubRegion (Triangle or Quadrilateral) and of the same
   * fracture state (Stick or Slip).
   * @param domain The physical domain object
   */
  void updateStickSlipList( DomainPartition const & domain );

  /**
   * @brief Create the list of finite elements of the same type for each FaceElementSubRegion (Triangle or Quadrilateral).
   * @param domain The physical domain object
   */
  void createFaceTypeList( DomainPartition const & domain );

  /**
   * @brief Create the list of elements belonging to CellElementSubRegion that are enriched with the bubble basis functions
   * @param domain The physical domain object
   */
  void createBubbleCellList( DomainPartition & domain ) const;

  /**
   * @brief Recompute face and element geometric quantities (normals, areas, centers, volumes) after mesh
   * topology changes, and reorder kf1 fracture nodes to match kf0 for the conforming contact kernels.
   * @param domain The physical domain object
   *
   * This is called from setupSystem() for the standalone contact solver. Coupled solvers built on top of this
   * contact solver (e.g. poromechanics conforming fractures) that do not route through setupSystem() must call
   * this explicitly before assembling contact-dependent sparsity/terms.
   */
  void updateFractureGeometry( DomainPartition & domain );

private:

  /**
   * @brief Validate that tetrahedral meshes use high-order quadrature rules
   * @param meshBodies the group containing the mesh bodies
   */
  void validateTetrahedralQuadrature( Group & meshBodies );

  /**
   * @brief Validate the solid model of every target cell region for the face-bubble kernels.
   *        These kernels (Abb/Abu/Aub and the bubble residual built from the stored stress) are dispatched on
   *        ElasticIsotropic and assume a linear isotropic elastic response of the bubble enrichment:
   *        - a model not derived from ElasticIsotropic cannot be dispatched: input error;
   *        - a derived model (e.g. plasticity, damage) is accepted with a warning, the bubble enrichment being then
   *          exact only while the cells along the fracture stay elastic.
   * @param meshBodies the group containing the mesh bodies
   */
  void validateFaceBubbleSolidModel( Group & meshBodies );

  /**
   * @brief add the number of non-zero elements induced by the coupling between nodal and bubble displacement.
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the array containing the number of non-zero elements for each row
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
   * @brief Compute the tolerances and the penalty coefficients k_N and k_T of each fracture element.
   * @param domain the physical domain object
   * @details For each of the two cells adjacent to the element, with E, nu and M = K + 4/3 G its Young modulus,
   *   Poisson ratio and constrained modulus, a diagonal stiffness is estimated along each coordinate direction j:
   *   - anisotropic = 1: k_j = E / ((1 + nu)(1 - 2 nu)) * 4/9 * (2 - 3 nu) * V / L_j^2, with V the cell volume and
   *     L_j the extent of the cell bounding box along j; the characteristic length h is L_x, the extent along x
   *     only, whatever the orientation of the fracture;
   *   - anisotropic = 0: k_j = E / ((1 + nu)(1 - 2 nu)) * 4/9 * (2 - 3 nu) * h on quadrilateral faces, with
   *     h = V^(1/3), and the same without the factor 4/9 on triangular faces, with h = (6 sqrt(2) V)^(1/3), the
   *     edge of a regular tetrahedron of volume V.
   *   The code calls this "a stiffness approximation like it was an hexahedron"; the origin of the factors 4/9 and
   *   (2 - 3 nu), and of dropping 4/9 for triangles, is not documented in the code.
   *   The compliances of the two cells are added (springs in series), rotated to the local frame,
   *   C = area * R^T diag( 1/k_0 + 1/k_1 ) R, and E, M and h are averaged over the two cells. Then:
   *   - normal jump tolerance = C_00 * E * tolJumpN;
   *   - sliding tolerance = sqrt( C_11^2 + C_22^2 ) * E * tolJumpT;
   *   - normal traction tolerance = tolNormalTrac * (M / h) * normal jump tolerance;
   *   - k_N = iterPenaltyN * M / h and k_T = iterPenaltyT * M / h (columns 0 and 1 of the penalty array).
   */
  void computeTolerances( DomainPartition & domain ) const;

  /**
   * @brief Initialize the traction field from the stress in adjacent volume elements.
   * @param domain The physical domain object
   *
   * This function computes the initial traction on each fracture element by:
   * 1. Getting the stress tensor from both adjacent volume elements (one on each side of the fracture)
   * 2. Computing the traction vector as t = sigma * n (where n is the face normal) for each side
   * 3. Averaging the tractions from both sides
   * 4. Rotating the averaged traction to the local coordinate system of the fracture
   * 5. Validating the traction against the Coulomb friction law and warning if inconsistent
   *
   * This initialization ensures that the ALM traction field starts with a physically consistent value rather than zero, which is important
   * for proper convergence when the domain is under stress.
   */
  void initializeTractionFromAdjacentCellStress( DomainPartition & domain ) const;

  /// Finite element type to face element index map
  stdMap< string, stdMap< string, array1d< localIndex > > > m_faceTypesToFaceElements;

  /// Finite element type to face element index map (stick mode)
  stdMap< string, stdMap< string, array1d< localIndex > > > m_faceTypesToFaceElementsStick;

  /// Finite element type to face element index map (slip mode)
  stdMap< string, stdMap< string, array1d< localIndex > > > m_faceTypesToFaceElementsSlip;

  /// Finite element type to finite element object map
  stdMap< string, std::unique_ptr< geos::finiteElement::FiniteElementBase > > m_faceTypeToFiniteElements;

  struct viewKeyStruct : ContactSolverBase::viewKeyStruct
  {

    constexpr static char const * normalDisplacementToleranceString() { return "normalDisplacementTolerance"; }

    constexpr static char const * normalTractionToleranceString() { return "normalTractionTolerance"; }

    constexpr static char const * slidingToleranceString() { return "slidingTolerance"; }

    constexpr static char const * dispJumpUpdPenaltyString() { return "dispJumpUpdPenalty"; }

    constexpr static char const * iterativePenalty_nString() { return "iterativePenalty_n"; }

    constexpr static char const * simultaneousString() { return "simultaneous"; }

    constexpr static char const * symmetricString() { return "symmetric"; }

    constexpr static char const * iterativePenaltyNFacString() { return "iterPenaltyN"; }

    constexpr static char const * iterativePenaltyTFacString() { return "iterPenaltyT"; }

    constexpr static char const * tolJumpDispNFacString() { return "tolJumpN"; }

    constexpr static char const * tolJumpDispTFacString() { return "tolJumpT"; }

    constexpr static char const * tolNormalTracFacString() { return "tolNormalTrac"; }

    constexpr static char const * tolTauLimitString() { return "tolTauLimit"; }

    constexpr static char const * isAnisotropicString() { return "anisotropic"; }

  };

  /// Tolerance for the sliding check: the tangential traction must exceed (1 + m_slidingCheckTolerance) * t_lim to activate the sliding
  /// condition
  real64 m_slidingCheckTolerance = 5.e-02;

  /// Flag selecting the contact kernel of the Newton loop: 1 for ALMSimultaneous (traction linear in the jump with the
  /// frozen penalty matrix), 0 for ALM (return mapping at each assembly). In both cases the multiplier is updated in
  /// updateConfiguration only (see the class description).
  int m_simultaneous = 1;

  /// Flag to neglect the non-symmetric contribution in the tangential matrix, i.e., the derivative of tangential traction with respect to
  /// the normal displacement is neglected
  int m_symmetric = 1;

  /// Factor for tuning the iterative penalty coefficient for normal traction
  real64 m_iterPenaltyNFac = 10.0;

  /// Factor for tuning the iterative penalty coefficient for tangential traction
  real64 m_iterPenaltyTFac = 0.1;

  /// Factor to adjust the tolerance for normal jump
  real64 m_tolJumpDispNFac = 1.e-07;

  /// Factor to adjust the tolerance for tangential jump
  real64 m_tolJumpDispTFac = 1.e-05;

  /// Factor to adjust the tolerance for normal traction
  real64 m_tolNormalTracFac = 0.5;

  /// Flag for anisotropic scaling in Tolerances and Penalties
  int m_isAnisotropic = 1;

};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSAUGMENTEDLAGRANGIANCONTACT_HPP_ */
