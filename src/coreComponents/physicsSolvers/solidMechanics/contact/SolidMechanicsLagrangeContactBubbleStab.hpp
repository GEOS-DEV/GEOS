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
 * @file SolidMechanicsLagrangeContactBubbleStab.hpp
 *
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSLAGRANGECONTACTBUBBLESTAB_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSLAGRANGECONTACTBUBBLESTAB_HPP_

#include "physicsSolvers/solidMechanics/contact/ContactSolverBase.hpp"

namespace geos
{

class NumericalMethodsManager;

/**
 * @class SolidMechanicsLagrangeContactBubbleStab
 * @brief Contact mechanics on conforming fractures with Lagrange multipliers, stabilized with face bubble
 *   functions.
 *
 * The unknowns are the nodal displacements, the bubble displacements of the fracture faces, and one traction
 * vector per fracture element. The bubble functions enrich the cells adjacent to the fracture and replace the
 * TPFA-based stabilization of SolidMechanicsLagrangeContact.
 */
class SolidMechanicsLagrangeContactBubbleStab : public ContactSolverBase
{
public:

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  SolidMechanicsLagrangeContactBubbleStab( const string & name,
                                           Group * const parent );

  /// Destructor
  ~SolidMechanicsLagrangeContactBubbleStab() override;

  /**
   * @brief name of the solver in the object catalog
   * @return string that contains the catalog name to generate a new SolidMechanicsLagrangeContactBubbleStab object through the object
   * catalog.
   */
  static string catalogName()
  {
    return "SolidMechanicsLagrangeContactBubbleStab";
  }
  /**
   * @copydoc PhysicsSolverBase::getCatalogName()
   */
  string getCatalogName() const override { return catalogName(); }

  /// Create the finite elements used on the quadrilateral and triangular fracture faces.
  virtual void postInputInitialization() override;

  /// Check that tetrahedral meshes use the high-order quadrature rule.
  virtual void initializePostInitialConditionsPreSubGroups() override;

  /**
   * @brief Register the bubble-stabilized contact fields on the mesh.
   * @param MeshBodies the group of mesh bodies
   */
  virtual void registerDataOnMesh( Group & MeshBodies ) override final;

  /**
   * @brief Apply the initial conditions on the mesh at the first cycle, then perform the solver step.
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param cycleNumber the cycle number
   * @param domain the domain partition
   * @return the time step size achieved
   */
  real64 solverStep( real64 const & time_n,
                     real64 const & dt,
                     integer const cycleNumber,
                     DomainPartition & domain ) override final;

  /// @copydoc PhysicsSolverBase::setupDofs
  virtual void
  setupDofs( DomainPartition const & domain,
             DofManager & dofManager ) const override;

  /// @copydoc PhysicsSolverBase::setupSystem
  virtual void
  setupSystem( DomainPartition & domain,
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

  /**
   * @brief Assemble the contact terms: traction contributions to the nodal and bubble residuals, and the
   *   traction residual with its derivatives.
   * @param dt the time step size
   * @param domain the domain partition
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleContact( real64 const dt,
                        DomainPartition & domain,
                        DofManager const & dofManager,
                        CRSMatrixView< real64, globalIndex const > const & localMatrix,
                        arrayView1d< real64 > const & localRhs );

  /**
   * @brief Assemble the bubble blocks of the cells adjacent to the fracture (bubble-bubble, bubble-displacement
   *   and displacement-bubble).
   * @param dt the time step size
   * @param domain the domain partition
   * @param dofManager the degree-of-freedom manager
   * @param localMatrix the local system matrix
   * @param localRhs the local right-hand side vector
   */
  void assembleStabilization( real64 const dt,
                              DomainPartition & domain,
                              DofManager const & dofManager,
                              CRSMatrixView< real64, globalIndex const > const & localMatrix,
                              arrayView1d< real64 > const & localRhs );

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

  /**
   * @brief Loop over the finite element type on the fracture subregions of meshName and apply callback.
   * @tparam LAMBDA The callback function type
   * @param meshName The mesh name.
   * @param lambda The callback function. Take the finite element type name and
   * the list of face element of the same type.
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
   * @param lambda The callback function. Take the finite element type name and
   * the list of face element of the same type.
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
 * @brief Create the list of finite elements of the same type
 *   for each FaceElementSubRegion (Triangle or Quadrilateral)
 *   and of the same fracture state (Stick or Slip).
 * @param domain The physical domain object
 */
  void updateStickSlipList( DomainPartition const & domain );

  /**
   * @brief Create the list of finite elements of the same type
   *   for each FaceElementSubRegion (Triangle or Quadrilateral).
   * @param domain The physical domain object
   */
  void createFaceTypeList( DomainPartition const & domain );

  /**
   * @brief Create the list of elements belonging to CellElementSubRegion
   *  that are enriched with the bubble basis functions
   * @param domain The physical domain object
   */
  void createBubbleCellList( DomainPartition & domain ) const;

  /**
   * @brief Compute rotation matrices and unit normal vectors for Face elements.
   * @param domain The domain partition object
   */
  void computeRotationMatrices( DomainPartition & domain ) const;


private:
  /**
   * @brief Validate that tetrahedral meshes use high-order quadrature rules
   * @param meshBodies the group containing the mesh bodies
   */
  void validateTetrahedralQuadrature( Group & meshBodies );

  /**
   * @brief add the number of non-zero elements induced by the coupling between
   *   nodal and bubble displacement.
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
    constexpr static char const * rotationMatrixString() { return "rotationMatrix"; }
  };

};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_CONTACT_SOLIDMECHANICSLAGRANGECONTACTBUBBLESTAB_HPP_ */
