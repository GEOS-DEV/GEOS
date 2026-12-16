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
 * @file SurfaceGenerator.hpp
 */
#ifndef GEOS_PHYSICSSOLVERS_SURFACEGENERATION_SURFACEGENERATOR_HPP_
#define GEOS_PHYSICSSOLVERS_SURFACEGENERATION_SURFACEGENERATOR_HPP_

#include "mesh/mpiCommunications/NeighborCommunicator.hpp"
#include "physicsSolvers/PhysicsSolverBase.hpp"
#include "mesh/DomainPartition.hpp"
#include "mesh/CellElementSubRegion.hpp"
#include "ParallelTopologyChange.hpp"

namespace geos
{

class SpatialPartition;
class NodeManager;
class EdgeManager;
class FaceManager;
class ElementRegionManager;
class ElementRegionBase;

/**
 * @brief Comparator for (CellElementSubRegion const *, localIndex) pairs that
 * provides deterministic ordering based on localIndex/region/subregion indices in that precedence
 */
struct ElemLocComparator
{
  bool operator()( std::pair< CellElementSubRegion const *, localIndex > const & a,
                   std::pair< CellElementSubRegion const *, localIndex > const & b ) const
  {
    if( a.first != b.first )
    {
      localIndex const regionA = a.first->getParent().getParent().getIndexInParent();
      localIndex const regionB = b.first->getParent().getParent().getIndexInParent();
      if( regionA != regionB )
        return regionA < regionB;
      return a.first->getIndexInParent() < b.first->getIndexInParent();
    }
    return a.second < b.second;
  }
};

/// Type alias for the element location map with deterministic ordering.
using ElemLocMapType = stdMap< std::pair< CellElementSubRegion const *, localIndex >, int, ElemLocComparator >;

/**
 * @class SurfaceGenerator
 *
 * This solver manages the mesh topology splitting methods.
 *
 */
class SurfaceGenerator : public PhysicsSolverBase
{
public:
  SurfaceGenerator( const string & name,
                    Group * const parent );
  ~SurfaceGenerator() override;


  /**
   * @enum TipFaceSplitCriterion
   *
   * Rule for selecting the tip faces to split around a critical tip node, i.e. a tip node whose SIF-to-toughness
   * ratio exceeds 1 (node-based SIF only).
   */
  enum class TipFaceSplitCriterion : integer
  {
    MaxNodeSIF,  //!< default: split the tip faces of a critical node by SIFonFace (max over the face's tip nodes)
    MinNodeSIF,  //!< split a tip face if the minimum node SIF-to-toughness ratio on one of its tip edges exceeds 1
    MeanNodeSIF  //!< split a tip face if the mean node SIF-to-toughness ratio on one of its tip edges exceeds 1
  };

  static string catalogName() { return "SurfaceGenerator"; }
  /**
   * @copydoc PhysicsSolverBase::getCatalogName()
   */
  string getCatalogName() const override { return catalogName(); }

  virtual void registerDataOnMesh( Group & MeshBody ) override final;

  /**
   * @defgroup Solver Interface Functions
   *
   * These functions provide the primary interface that is required for derived classes
   */
  /**@{*/

  virtual bool execute( real64 const time_n,
                        real64 const dt,
                        integer const cycleNumber,
                        integer const eventCounter,
                        real64 const eventProgress,
                        DomainPartition & domain ) override;

  virtual real64 solverStep( real64 const & time_n,
                             real64 const & dt,
                             integer const cycleNumber,
                             DomainPartition & domain ) override;

  /**@}*/

  inline string const getFractureRegionName() const { return m_fractureRegionName; }

  void postInputInitialization() override final;

protected:

  virtual void initializePostInitialConditionsPreSubGroups() override final;
  virtual void postRestartInitialization() override final;

private:

  int separationDriver( DomainPartition & domain,
                        MeshLevel & mesh,
                        stdVector< NeighborCommunicator > & neighbors,
                        int const tileColor,
                        int const numTileColors,
                        const bool prefrac,
                        const real64 time_np1 );

  /**
   * @brief Function to generate new global indices of a simple object (node, edge, face)
   * @param[in,out] object A reference to the object that needs new global indices
   * @param[in] indexList the list of local indices that need new global indices
   */
  void assignNewGlobalIndicesSerial( ObjectManagerBase & object,
                                     std::set< localIndex > const & indexList );


  /**
   * @brief Function to generate new global indices for elements
   * @param[in,out] elementManager A reference to the ElementRegionManager that needs new global indices
   * @param[in] indexList the list of local indices that need new global indices
   */
  void
  assignNewGlobalIndicesSerial( ElementRegionManager & elementManager,
                                map< std::pair< localIndex, localIndex >, std::set< localIndex > > const & indexList );

  /**
   * @brief Function to identify which faces are ready for rupture
   * @param domain
   * @param nodeManager Field @p SIFNode is modified.
   * @param edgeManager Fields @p SIF_I, @p SIF_II, @p SIF_III are modified.
   * @param faceManager Fields @p SIFonFace, @p RuptureState are modified.
   * @param elementManager
   * @param prefrac
   */
  void identifyRupturedFaces( DomainPartition const & domain,
                              NodeManager & nodeManager,
                              EdgeManager & edgeManager,
                              FaceManager & faceManager,
                              ElementRegionManager const & elementManager,
                              bool const prefrac );

  /**
   * @brief
   * @param edgeID
   * @param trailFaceID
   * @param nodeManager
   * @param edgeManager Fields @p SIF_I, @p SIF_II, @p SIF_III are modified.
   * @param faceManager
   * @param elementManager
   * @param vecTipNorm
   * @param vecTip
   * @return
   */
  real64 calculateEdgeSif( DomainPartition const & domain,
                           localIndex const edgeID,
                           localIndex & trailFaceID,
                           NodeManager const & nodeManager,
                           EdgeManager & edgeManager,
                           FaceManager const & faceManager,
                           ElementRegionManager const & elementManager,
                           real64 ( &vecTipNorm )[3],
                           real64 ( &vecTip )[3] );

  /**
   * @brief
   * @param nodeManager Field @p SIFNode gets modified.
   * @param edgeManager
   * @param faceManager Field @p SIFonFace gets modified.
   * @param elementManager
   * @return
   */
  void calculateNodeAndFaceSif( DomainPartition const & domain,
                                NodeManager & nodeManager,
                                EdgeManager const & edgeManager,
                                FaceManager & faceManager,
                                ElementRegionManager const & elementManager );

  /**
   * @brief Function to calculate f_disconnect and f_u.
   * @param edgeID
   * @param edgeLength
   * @param nodeIndices
   * @param nodeManager
   * @param edgeManager
   * @param elementManager
   * @param vecTipNorm
   * @param fNode
   * @param GdivBeta
   * @param threeNodesPinched
   * @param calculatef_u. True: calculate f_u; False: calculate f_disconnect.
   */
  int calculateElementForcesOnEdge( DomainPartition const & domain,
                                    localIndex const edgeID,
                                    real64 edgeLength,
                                    localIndex_array & nodeIndices,
                                    NodeManager const & nodeManager,
                                    EdgeManager const & edgeManager,
                                    ElementRegionManager const & elementManager,
                                    real64 ( &vecTipNorm )[3],
                                    real64 ( &fNode )[3],
                                    real64 & GdivBeta,
                                    bool threeNodesPinched,
                                    bool calculatef_u );

  /**
   * @brief
   * @param edgeID
   * @param trailFaceID
   * @param nodeManager
   * @param edgeManager
   * @param faceManager Field @p SIFonFace is modified. @p KIC, @p SIF_I, @p SIF_II are used.
   * @param elementManager
   * @param vecTipNorm
   * @param vecTip
   * @param modifiedObjects
   * @param edgeMode
   */
  void markRuptureFaceFromEdgeSIF( localIndex const edgeID,
                                   localIndex const & trailFaceID,
                                   NodeManager const & nodeManager,
                                   EdgeManager const & edgeManager,
                                   FaceManager & faceManager,
                                   ElementRegionManager const & elementManager,
                                   real64 ( &vecTipNorm )[3],
                                   real64 ( &vecTip )[3],
                                   ModifiedObjectLists & modifiedObjects,
                                   int const edgeMode );

  /**
   * @brief
   * @param nodeIndex
   * @param nodeManager
   * @param nodeManager
   * @param edgeManager
   * @param faceManager Field @p RuptureState gets modified.
   * @param modifiedObjects
   */
  void markRuptureFaceFromNodeSIF( localIndex const nodeIndex,
                                   NodeManager const & nodeManager,
                                   EdgeManager const & edgeManager,
                                   FaceManager & faceManager,
                                   ElementRegionManager const & elementManager,
                                   ModifiedObjectLists & modifiedObjects );

  /**
   *
   * @param nodeManager
   * @param edgeManager
   * @param faceManager
   * @param elementManager
   * @param nodesToRupturedFaces
   * @param edgesToRupturedFaces
   */
  void postUpdateRuptureStates( NodeManager const & nodeManager,
                                EdgeManager const & edgeManager,
                                FaceManager const & faceManager,
                                ElementRegionManager const & elementManager,
                                stdVector< std::set< localIndex > > & nodesToRupturedFaces,
                                stdVector< std::set< localIndex > > & edgesToRupturedFaces );

  /**
   * @brief Group ruptured faces into disjoint fracture sets using connected-component analysis.
   *
   * Two ruptured faces belong to the same fracture set if they share at least one node.
   * This uses a union-find (disjoint-set) algorithm on the face connectivity graph.
   *
   * @param[in] nodesToRupturedFaces  Per-node sets of ruptured parent-face indices.
   * @param[in] nodeManager           Node manager for size information.
   * @param[in] faceManager           Face manager (provides localToGlobalMap for
   *            deterministic cross-rank ordering of the returned sets).
   * @return A vector of fracture sets, where each set contains the parent-face indices
   *         belonging to one connected fracture component.  The vector is sorted by the
   *         minimum global face index in each set so that every MPI rank processes the
   *         same fracture at the same loop iteration.
   */
  stdVector< std::set< localIndex > > groupRupturedFacesIntoSets(
    stdVector< std::set< localIndex > > const & nodesToRupturedFaces,
    NodeManager const & nodeManager,
    FaceManager const & faceManager ) const;

  /**
   * @brief Build filtered nodesToRupturedFaces and edgesToRupturedFaces maps
   *        containing only faces that belong to the given fracture set.
   *
   * @param[in]  fractureSetFaces     The set of ruptured parent-face indices for one fracture.
   * @param[in]  nodeManager          Node manager.
   * @param[in]  edgeManager          Edge manager.
   * @param[in]  faceManager          Face manager.
   * @param[out] nodesToRupturedFaces Filtered per-node sets of ruptured faces.
   * @param[out] edgesToRupturedFaces Filtered per-edge sets of ruptured faces.
   */
  void buildFilteredRuptureMaps(
    std::set< localIndex > const & fractureSetFaces,
    NodeManager const & nodeManager,
    EdgeManager const & edgeManager,
    FaceManager const & faceManager,
    stdVector< std::set< localIndex > > & nodesToRupturedFaces,
    stdVector< std::set< localIndex > > & edgesToRupturedFaces ) const;

  /**
   *
   * @param elementManager
   * @param faceManager
   * @param iFace
   */
  int checkOrphanElement( ElementRegionManager const & elementManager,
                          FaceManager const & faceManager,
                          localIndex iFace );

  /**
   *
   * @param edgeID
   * @param nodeManager
   * @param faceManager
   * @param edgeManager
   * @param prefrac
   * @return
   */
  int checkEdgeSplitability( localIndex const edgeID,
                             NodeManager const & nodeManager,
                             FaceManager const & faceManager,
                             EdgeManager const & edgeManager,
                             const bool prefrac );


//  void UpdatePathCheckingArrays();

  /**
   * @brief check and split node in mesh
   * @param nodeID
   * @param nodeManager
   * @param edgeManager
   * @param faceManager
   * @param elemManager
   * @param nodesToRupturedFaces
   * @param edgesToRupturedFaces
   * @param elementManager
   * @param modifiedObjects
   * @param prefrac
   * @return
   */
  bool processNode( const localIndex nodeID,
                    real64 const time,
                    NodeManager & nodeManager,
                    EdgeManager & edgeManager,
                    FaceManager & faceManager,
                    ElementRegionManager & elemManager,
                    stdVector< std::set< localIndex > > & nodesToRupturedFaces,
                    stdVector< std::set< localIndex > > & edgesToRupturedFaces,
                    ElementRegionManager & elementManager,
                    ModifiedObjectLists & modifiedObjects,
                    const bool prefrac );

  /**
   * @brief Find a fracture path for surface generation
   * @param nodeID
   * @param nodeManager
   * @param edgeManager
   * @param faceManager
   * @param elemManager
   * @param nodesToRupturedFaces
   * @param edgesToRupturedFaces
   * @param separationPathFaces
   * @param edgeLocations
   * @param faceLocations
   * @param elemLocations
   * @return
   */
  bool findFracturePlanes( localIndex const nodeID,
                           NodeManager const & nodeManager,
                           EdgeManager const & edgeManager,
                           FaceManager const & faceManager,
                           ElementRegionManager const & elemManager,
                           stdVector< std::set< localIndex > > const & nodesToRupturedFaces,
                           stdVector< std::set< localIndex > > const & edgesToRupturedFaces,
                           std::set< localIndex > & separationPathFaces,
                           map< localIndex, int > & edgeLocations,
                           map< localIndex, int > & faceLocations,
                           ElemLocMapType & elemLocations );


  /**
   * @brief given a fracture path, split the mesh according to the path.
   * @param nodeID
   * @param nodeManager
   * @param edgeManager
   * @param faceManager
   * @param elementManager
   * @param modifiedObjects
   * @param nodesToRupturedFaces
   * @param edgesToRupturedFaces
   * @param separationPathFaces
   * @param edgeLocations
   * @param faceLocations
   * @param elemLocations
   */
  void performFracture( localIndex const nodeID,
                        real64 const time_np1,
                        NodeManager & nodeManager,
                        EdgeManager & edgeManager,
                        FaceManager & faceManager,
                        ElementRegionManager & elementManager,
                        ModifiedObjectLists & modifiedObjects,
                        stdVector< std::set< localIndex > > & nodesToRupturedFaces,
                        stdVector< std::set< localIndex > > & edgesToRupturedFaces,
                        std::set< localIndex > const & separationPathFaces,
                        map< localIndex, int > const & edgeLocations,
                        map< localIndex, int > const & faceLocations,
                        ElemLocMapType const & elemLocations );

  void mapConsistencyCheck( localIndex const nodeID,
                            NodeManager const & nodeManager,
                            EdgeManager const & edgeManager,
                            FaceManager const & faceManager,
                            ElementRegionManager const & elementManager,
                            ElemLocMapType const & elemLocations );

  /**
   * @brief Assign fracture-plane sides to all elements, faces, and edges
   *        around a splitting node using breadth-first-search (BFS).
   *
   * Starting from the first element in @p nodeToElementMaps (which is sorted
   * by global index for determinism), the BFS assigns location 0 to that
   * element and propagates through the face-to-element connectivity graph.
   * When the traversal crosses a face in @p separationPathFaces the location
   * flips from 0 to 1 (or vice-versa).
   *
   * Ghost-boundary faces (where the second element slot is -1 because the
   * neighbor lives on a different MPI rank) are handled gracefully: the BFS
   * simply does not cross those faces.  After the main BFS completes, a
   * fallback sweep assigns any elements that were left unreached (INT_MIN)
   * by finding a same-node neighbor that *has* been assigned and propagating
   * through non-separation faces.
   *
   * @param[in]  separationPathFaces Set of face indices that define the
   *             fracture plane.
   * @param[in]  elemManager         Element region manager for subregion lookups.
   * @param[in]  faceManager         Face manager for parent-index queries.
   * @param[in]  nodeToElementMaps   Deterministically-sorted list of
   *             (subRegion*, localElemIndex) pairs.
   * @param[in]  localFacesToEdges   Map from face → (edge0, edge1) for the
   *             two edges on the face that are attached to the splitting node.
   * @param[out] edgeLocations       Assigned side for each edge (0, 1, or -1
   *             for edges on the fracture plane).
   * @param[out] faceLocations       Assigned side for each face (0, 1, or -1).
   * @param[out] elemLocations       Assigned side for each element (0 or 1).
   * @return @c true always (kept for API compatibility).
   */
  bool assignLocationsBFS( std::set< localIndex > const & separationPathFaces,
                           ElementRegionManager const & elemManager,
                           FaceManager const & faceManager,
                           stdVector< std::pair< CellElementSubRegion const *, localIndex > > const & nodeToElementMaps,
                           map< localIndex, std::pair< localIndex, localIndex > > const & localFacesToEdges,
                           map< localIndex, int > & edgeLocations,
                           map< localIndex, int > & faceLocations,
                           ElemLocMapType & elemLocations );

  /**
   *
   * @param nodeID
   * @param nodeManager
   * @param edgeManager
   * @param faceManager
   * @return
   */
  real64 calculateKinkAngle( localIndex const nodeID,
                             NodeManager const & nodeManager,
                             EdgeManager const & edgeManager,
                             FaceManager const & faceManager );

  /**
   *
   * @param faceManager
   * @param edgeManager Field @p kinkAngle is modified.
   * @param nodeManager
   * @param modifiedObjects
   * @param prefrac
   */
  void calculateKinkAngles( FaceManager const & faceManager,
                            EdgeManager & edgeManager,
                            NodeManager const & nodeManager,
                            ModifiedObjectLists const & modifiedObjects,
                            bool const prefrac );

  /**
   *
   * @param ModifiedObjectLists
   */
  void synchronizeTipSets( FaceManager & faceManager,
                           EdgeManager & edgeManager,
                           NodeManager & nodeManager,
                           ModifiedObjectLists & receivedObjects );


//  void setDegreeFromCrackTip( NodeManager & nodeManager,
//                              FaceManager & faceManager );

  /**
   *
   * @param edgeID
   * @param nodeManager
   * @param edgeManager
   * @param faceManager
   * @return
   */
  real64 minimumToughnessOnEdge( localIndex const edgeID,
                                 NodeManager const & nodeManager,
                                 EdgeManager const & edgeManager,
                                 FaceManager const & faceManager );

  /**
   *
   * @param nodeID
   * @param nodeManager
   * @param edgeManager
   * @param faceManager
   * @return
   */
  real64 minimumToughnessOnNode( localIndex const nodeID,
                                 NodeManager const & nodeManager,
                                 EdgeManager const & edgeManager,
                                 FaceManager const & faceManager );


  real64 calculateRuptureRate( SurfaceElementRegion & faceElementRegion );

  /**
   * @brief Check whether a face lies on a partition boundary with incomplete
   *        element connectivity.
   *
   * On a partitioned mesh, an internal face shared between two MPI domains
   * has its second element slot set to -1 on the rank that does not own the
   * neighboring element.  All fracture-path and flood-fill algorithms must
   * handle these faces gracefully (e.g. by skipping neighbor traversal)
   * instead of blindly de-referencing the -1 indices.
   *
   * @param faceIndex The local index of the face (use the *virtual/parent*
   *                  face index when working with split faces).
   * @return @c true if the face has only one locally-known attached element.
   */
  bool isGhostBoundaryFace( localIndex const faceIndex ) const
  {
    return m_originalFacesToElemIndex( faceIndex, 1 ) == -1;
  }

  real64 scalingToughness( R1Tensor const fractureOrigin,
                           real64 const (&faceCenter)[3],
                           real64 const initialRockToughness,
                           real64 const toughnessScalingFactor );

  /**
   * @struct viewKeyStruct holds char strings and viewKeys for fast lookup
   */
  struct viewKeyStruct : PhysicsSolverBase::viewKeyStruct
  {
    constexpr static char const * failCriterionString() { return "failCriterion"; }
    constexpr static char const * solidMaterialNameString() { return "solidMaterialNames"; }
    constexpr static char const * fExternalString() { return "fExternal"; }
    constexpr static char const * tipNodesString() { return "tipNodes"; }
    constexpr static char const * tipEdgesString() { return "tipEdges"; }
    constexpr static char const * tipFacesString() { return "tipFaces"; }
    constexpr static char const * trailingFacesString() { return "trailingFaces"; }
    constexpr static char const * fractureRegionNameString() { return "fractureRegion"; }
    constexpr static char const * mpiCommOrderString() { return "mpiCommOrder"; }
    constexpr static char const * isPoroelasticString() {return "isPoroelastic";}

    //TODO: rock toughness should be a material parameter, and we need to make rock toughness to KIC a constitutive
    // relation.
    constexpr static char const * initialRockToughnessString() { return "initialRockToughness"; }
    constexpr static char const * toughnessScalingFactorString() { return "toughnessScalingFactor"; }
    //TODO: fracture origin can be obtained from the initial fracture geometry
    constexpr static char const * fractureOriginString() { return "fractureOrigin"; }

//    //TODO: Once the node-based SIF criterion becomes mature and robust, remove the edge-based criterion.
    constexpr static char const * nodeBasedSIFString() { return "nodeBasedSIF"; }
    constexpr static char const * tipFaceSplitCriterionString() { return "tipFaceSplitCriterion"; }
  };


private:

  constexpr static real64 m_nonRuptureTime = 1e9;

  /// choice of failure criterion
  integer m_failCriterion=1;

  array1d< localIndex > m_solidMaterialFullIndex;

  int m_nodeBasedSIF;

  /// rule for selecting the tip faces to split around a critical tip node (node-based SIF only)
  TipFaceSplitCriterion m_tipFaceSplitCriterion = TipFaceSplitCriterion::MaxNodeSIF;

  int m_isPoroelastic;

  real64 m_initialRockToughness;

  real64 m_toughnessScalingFactor;

  R1Tensor m_fractureOrigin;

  // Flag for consistent communication ordering
  int m_mpiCommOrder;

  /// set of separable faces
  SortedArray< localIndex > m_separableFaceSet;

  /// copy of the original node->face mapping prior to any separation
  ArrayOfSets< localIndex > m_originalNodetoFaces;

  /// copy of the original node->edge mapping prior to any separation
  ArrayOfSets< localIndex > m_originalNodetoEdges;

  /// copy of the original face->edge mapping prior to any separation
  ArrayOfArrays< localIndex >  m_originalFaceToEdges;

  /// collection of faces that have been used for separation of each node
  array1d< SortedArray< localIndex > > m_usedFacesForNode;

  /// copy of the original face->elemRegion mapping prior to any separation
  array2d< localIndex > m_originalFacesToElemRegion;

  /// copy of the original face->elemSubRegion mapping prior to any separation
  array2d< localIndex > m_originalFacesToElemSubRegion;

  /// copy of the original face->elemIndex mapping prior to any separation
  array2d< localIndex > m_originalFacesToElemIndex;

  /// name of the element region to place all new fractures
  string m_fractureRegionName;

  SortedArray< localIndex > m_tipNodes;

  SortedArray< localIndex > m_tipEdges;

  SortedArray< localIndex > m_tipFaces;

  SortedArray< localIndex > m_trailingFaces;

  SortedArray< localIndex > m_faceElemsRupturedThisSolve;

  /// Number of locally-owned fracture elements at the start of the current solve step.
  /// Used to compute "new fracture elements" = total_after - total_before.
  localIndex m_numFractureElementsBefore = 0;

};

/// Declare strings associated with enumeration values.
ENUM_STRINGS( SurfaceGenerator::TipFaceSplitCriterion,
              "maxNodeSIF",
              "minNodeSIF",
              "meanNodeSIF" );

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_SURFACEGENERATION_SURFACEGENERATOR_HPP_ */
