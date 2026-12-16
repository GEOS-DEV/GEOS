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
 *  @file ContactSolverBase.hpp
 *
 */

#ifndef GEOS_PHYSICSSOLVERS_CONTACT_CONTACTSOLVERBASE_HPP_
#define GEOS_PHYSICSSOLVERS_CONTACT_CONTACTSOLVERBASE_HPP_

#include "physicsSolvers/solidMechanics/SolidMechanicsLagrangianFEM.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"

namespace geos
{

/**
 * @class ContactSolverBase
 * @brief Base class of the quasi-static contact mechanics solvers on conforming or embedded fractures.
 *
 * It registers the fields shared by all contact solvers on the fracture subregion (displacement jump,
 * traction, fracture state, slip), assigns the friction law to the fracture elements, and provides the
 * fracture state statistics and the face integrals used by the solvers and by the coupled poromechanics
 * solvers. Only quasi-static time integration and a single fracture region are supported.
 */
class ContactSolverBase : public SolidMechanicsLagrangianFEM
{
public:
  /// Whether the contact is stabilized with face bubble functions, which carry their own (bubble displacement) DOFs
  static constexpr bool hasFaceBubbles = false;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver in the repository
   * @param parent the parent group of the solver
   */
  ContactSolverBase( const string & name,
                     Group * const parent );

  /// Destructor
  ~ContactSolverBase() override = default;

  /**
   * @brief Register the contact fields on the fracture subregions, after the solid mechanics fields.
   * @param meshBodies the group of mesh bodies
   */
  virtual void registerDataOnMesh( dataRepository::Group & meshBodies ) override;

  /**
   * @brief Explicit time stepping is not available for contact solvers: this function raises an error.
   * @param time_n the time at the beginning of the step
   * @param dt the time step size
   * @param cycleNumber the cycle number
   * @param domain the domain partition
   * @return the time step size (never reached)
   */
  virtual real64
  explicitStep( real64 const & time_n,
                real64 const & dt,
                integer const cycleNumber,
                DomainPartition & domain ) override final;

  /**
   * @brief Get the name of the fracture region (only one fracture region is supported).
   * @return the name of the fracture region
   */
  string const & getUniqueFractureRegionName() const { return m_fractureRegionNames[0]; }

  /**
   * @brief Print the number of fracture elements in each state (stick, new slip, slip, open).
   * @param domain the domain partition
   */
  void outputConfigurationStatistics( DomainPartition const & domain ) const override final;

  /**
   * @brief Synchronize the fracture state and the traction across ranks.
   * @param domain the domain partition
   */
  void synchronizeFractureState( DomainPartition & domain ) const;

  /**
   * @brief Compute the integral over a face of each nodal basis function (the nodal area of each face node).
   * @details Triangles and quadrilaterals use the first-order Lagrange face elements. Polygons with 5 to
   *   m_maxFaceNodes nodes use the virtual element projection of computeFaceIntegrals.
   * @param kf0 the face index
   * @param nodePosition the reference positions of the nodes
   * @param faceToNodeMap the face-to-node map
   * @param faceToEdgeMap the face-to-edge map
   * @param edgeToNodeMap the edge-to-node map
   * @param faceCenters the face centers
   * @param faceNormals the face unit normals
   * @param faceAreas the face areas
   * @param basisIntegrals the integral of each nodal basis function over the face (output, resized to the
   *   number of face nodes)
   */
  void computeFaceNodalArea( localIndex const kf0,
                             arrayView2d< real64 const, nodes::REFERENCE_POSITION_USD > const & nodePosition,
                             ArrayOfArraysView< localIndex const > const & faceToNodeMap,
                             ArrayOfArraysView< localIndex const > const & faceToEdgeMap,
                             arrayView2d< localIndex const > const & edgeToNodeMap,
                             arrayView2d< real64 const > const faceCenters,
                             arrayView2d< real64 const > const faceNormals,
                             arrayView1d< real64 const > const faceAreas,
                             stackArray1d< real64, FaceManager::maxFaceNodes() > & basisIntegrals ) const;

  /**
   * @brief Compute the integrals of the virtual element basis functions over a polygonal face.
   * @param nodesCoords the reference positions of the nodes
   * @param faceToNodes the nodes of the face
   * @param faceToEdges the edges of the face
   * @param numFaceVertices the number of vertices of the face
   * @param faceArea the face area
   * @param faceCenter the face center
   * @param faceNormal the face unit normal
   * @param edgeToNodes the edge-to-node map
   * @param invCellDiameter the inverse of the cell diameter
   * @param cellCenter the cell center
   * @param basisIntegrals the integral of each basis function over the face (output)
   * @param threeDMonomialIntegrals the integrals over the face of the three linear monomials of the cell (output)
   */
  void computeFaceIntegrals( arrayView2d< real64 const, nodes::REFERENCE_POSITION_USD > const & nodesCoords,
                             localIndex const (&faceToNodes)[11],
                             localIndex const (&faceToEdges)[11],
                             localIndex const & numFaceVertices,
                             real64 const & faceArea,
                             real64 const (&faceCenter)[3],
                             real64 const (&faceNormal)[3],
                             arrayView2d< localIndex const > const & edgeToNodes,
                             real64 const & invCellDiameter,
                             real64 const (&cellCenter)[3],
                             stackArray1d< real64, FaceManager::maxFaceNodes() > & basisIntegrals,
                             real64 ( &threeDMonomialIntegrals )[3] ) const;

  /// Keys of the data registered by the contact solvers
  struct viewKeyStruct : SolidMechanicsLagrangianFEM::viewKeyStruct
  {
    /// @return the key of the fracture state field
    constexpr static char const * fractureStateString() { return "fractureState"; }

    /// @return the key of the fracture state field at the previous configuration
    constexpr static char const * oldFractureStateString() { return "oldFractureState"; }

    /// @return the key of the name of the friction law
    constexpr static char const * frictionLawNameString() { return "frictionLawName"; }

  };

  /// Maximum number of nodes on a contact face
  static constexpr localIndex m_maxFaceNodes = 11;


protected:
  /// Check that the time integration option is quasi-static.
  virtual void postInputInitialization() override;

  /**
   * @brief Assign the solid constitutive names on the cell subregions and the friction law on the
   *   fracture subregions.
   * @param subRegion the element subregion
   */
  virtual void setConstitutiveNamesCallSuper( ElementSubRegionBase & subRegion ) const override final;

  /**
   * @brief Count the fracture elements in each state over all ranks.
   * @param mesh the mesh level
   * @param numStick number of elements in the stick state (output)
   * @param numNewSlip number of elements in the new slip state (output)
   * @param numSlip number of elements in the slip state (output)
   * @param numOpen number of elements in the open state (output)
   */
  void computeFractureStateStatistics( MeshLevel const & mesh,
                                       globalIndex & numStick,
                                       globalIndex & numNewSlip,
                                       globalIndex & numSlip,
                                       globalIndex & numOpen ) const;

  /**
   * @brief Compare two fracture states, considering NewSlip and Slip as the same state.
   * @param state0 the first state
   * @param state1 the second state
   * @return true if the states are equal, or if one is NewSlip and the other is Slip
   */
  GEOS_HOST_DEVICE
  inline
  static bool compareFractureStates( integer const state0,
                                     integer const state1 )
  {
    return state0 == state1
           || ( state0 == fields::contact::FractureState::NewSlip && state1 == fields::contact::FractureState::Slip )
           || ( state0 == fields::contact::FractureState::Slip && state1 == fields::contact::FractureState::NewSlip );
  }

  /**
   * @brief Collect the names of the fracture (surface element) regions among the target regions.
   *   Raises an error if there is more than one.
   * @param domain the group of mesh bodies
   */
  void setFractureRegions( dataRepository::Group const & domain );

  /// Names of the fracture regions (a single one is supported)
  stdVector< string > m_fractureRegionNames;

  /**
   * @brief Apply a function to each fracture region of the target meshes (const version).
   * @tparam LAMBDA type of the function, called with a SurfaceElementRegion const &
   * @param meshBodies the group of mesh bodies
   * @param lambda the function to apply
   */
  template< typename LAMBDA >
  void forFractureRegionOnMeshTargets( Group const & meshBodies, LAMBDA && lambda ) const
  {
    forDiscretizationOnMeshTargets( meshBodies,
                                    [&]( string const,
                                         MeshLevel const & mesh,
                                         string_array const & )
    {
      ElementRegionManager const & elemManager = mesh.getElemManager();

      elemManager.forElementRegions< SurfaceElementRegion >( m_fractureRegionNames,
                                                             [&] ( localIndex const,
                                                                   SurfaceElementRegion const & region )
      {
        lambda( region );
      } );
    } );
  }

  /**
   * @brief Apply a function to each fracture region of the target meshes.
   * @tparam LAMBDA type of the function, called with a SurfaceElementRegion &
   * @param meshBodies the group of mesh bodies
   * @param lambda the function to apply
   */
  template< typename LAMBDA >
  void forFractureRegionOnMeshTargets( Group & meshBodies, LAMBDA && lambda ) const
  {
    forDiscretizationOnMeshTargets( meshBodies,
                                    [&]( string const,
                                         MeshLevel & mesh,
                                         string_array const & )
    {
      ElementRegionManager & elemManager = mesh.getElemManager();

      elemManager.forElementRegions< SurfaceElementRegion >( m_fractureRegionNames,
                                                             [&] ( localIndex const,
                                                                   SurfaceElementRegion & region )
      {
        lambda( region );
      } );
    } );
  }
};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_CONTACT_CONTACTSOLVERBASE_HPP_ */
