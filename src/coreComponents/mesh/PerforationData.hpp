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
 * @file PerforationData.hpp
 */

#ifndef GEOS_MESH_PERFORATIONDATA_HPP
#define GEOS_MESH_PERFORATIONDATA_HPP

#include "dataRepository/Group.hpp"
#include "mesh/ObjectManagerBase.hpp"
#include "mesh/ToElementRelation.hpp"
#include "mesh/generators/LineBlockABC.hpp"
#include "functions/TableFunction.hpp"
namespace geos
{

class DomainPartition;
class MeshLevel;
class WellElementSubRegion;

/**
 * @class PerforationData
 * This class keeps track of all the local perforations on this rank
 */
class PerforationData : public ObjectManagerBase
{
public:

  /**
   * @brief enumeration for values element state
   */
  enum PerforationStatus : unsigned
  {
    CLOSED = 0,            //  no flow in element
    OPEN = 1
  };

  /**
   * @name Constructor / Destructor
   */
  ///@{

  /**
   * @brief Constructor for PerforationData Objects.
   * @param[in] name name of this instantiation of PerforationData in the repository
   * @param[in] parent parent group of this instantiation of PerforationData
   */
  explicit PerforationData( string const & name, dataRepository::Group * const parent );

  /**
   * @brief Default destructor.
   */
  ~PerforationData() override;

  /**
   * @brief Deleted default constructor.
   */
  PerforationData() = delete;

  /**
   * @brief Deleted copy constructor.
   */
  PerforationData( PerforationData const & ) = delete;

  /**
   * @brief Deleted move constructor.
   */
  PerforationData( PerforationData && ) = delete;

  /**
   * @brief Deleted assignment operator.
   * @return a reference to a PerforationData object
   */
  PerforationData & operator=( PerforationData const & ) = delete;

  /**
   * @brief Deleted move operator.
   * @return a reference to a PerforationData object
   */
  PerforationData & operator=( PerforationData && ) = delete;

  ///@}

  /**
   * @name Static Factory Catalog Functions
   */
  ///@{

  /**
   * @brief Get the catalog name.
   * @return the name of this class in the catalog
   */
  static string catalogName() { return "PerforationData"; }

  /**
   * @copydoc catalogName()
   */
  virtual string getCatalogName() const override { return catalogName(); }

  ///@}

  /**
   * @name Getters / Setters
   */
  ///@{

  /**
   * @brief Set the global number of perforations used for well initialization.
   * @param[in] nPerfs global number of perforations (obtained from LineBlockABC)
   */
  void setNumPerforationsGlobal( globalIndex nPerfs ) { m_numPerforationsGlobal = nPerfs; }


  /**
   * @brief Get the global number of perforations (used for well initialization).
   * @return global number of perforations
   */
  globalIndex getNumPerforationsGlobal() const { return m_numPerforationsGlobal; }


  /**
   * @brief Get perforation-to-mesh-element connectivity.
   * @return list of element region/subregion/index connected to each perforation
   */
  ToElementRelation< array1d< localIndex > > & getMeshElements() { return m_toMeshElements; }


  /**
   * @brief Provide an immutable accessor to a const perforation-to-mesh-element connectivity.
   * @return list of element region/subregion/index connected to each perforation
   */
  ToElementRelation< array1d< localIndex > > const & getMeshElements() const { return m_toMeshElements; }

  /**
   * @brief Get perforation-to-well-element connectivity.
   * @return list of well element index connected to each perforation
   */
  arrayView1d< localIndex > getWellElements() { return m_wellElementIndex; }

  /**
   * @return an array of booleans value of hasLocalPerforationInReservoir() per perforation.
   */
  array1d< bool > & isReservoirElementFound() { return m_isReservoirElementFound; }

  /**
   * @return an immutable accessor an array of booleans value of hasLocalPerforationInReservoir()
   * per perforation.
   */
  arrayView1d< bool const > isReservoirElementFound() const { return m_isReservoirElementFound; }

  /**
   * @param perfoLocalIndex Local index of the perforation
   * @return  Whether the reservoir element associated with this local perforation is found.
   */
  bool hasLocalPerforationInReservoir( localIndex perfoLocalIndex ) const
  { return m_isReservoirElementFound[perfoLocalIndex]; }

  /**
   * @brief Provide an immutable accessor to a const perforation-to-well-element connectivity.
   * @return list of well element index connected to each perforation
   */
  arrayView1d< localIndex const > getWellElements() const { return m_wellElementIndex; }

  /**
   * @brief Get perforation-to-reservoir-element connectivity.
   * @return list of global reservoir element index connected to each perforation
   */
  arrayView1d< globalIndex > getReservoirElementGlobalIndex() { return m_reservoirElementGlobalIndex; }



  /**
   * @brief Provide an immutable accessor to a const perforation-to-reservoir-element connectivity.
   * @return list of well element index connected to each perforation
   */
  arrayView1d< globalIndex const > getReservoirElementGlobalIndex() const { return m_reservoirElementGlobalIndex; }


  /**
   * @brief Get perforation locations.
   * @return list of perforation locations
   */
  arrayView2d< real64 > getLocation() { return m_location; }


  /**
   * @brief Provide an immutable accessor to a const perforation location arrayView.
   * @return list of perforation locations
   */
  arrayView2d< real64 const > getLocation() const { return m_location; }


  /**
   * @brief Provide an immutable accessor to a const perforation well indices array.
   * @return list of perforation well indices
   */
  arrayView1d< real64 const > getWellTransmissibility() const { return m_wellTransmissibility; }


  /**
   * @brief Get perforation well indices.
   * @return list of perforation well indices
   */
  arrayView1d< real64 > getWellTransmissibility() { return m_wellTransmissibility; }


  /**
   * @brief Provide an immutable accessor to a const perforation skin factor array.
   * @return list of perforation well skin factors
   */
  arrayView1d< real64 const > getWellSkinFactor() const { return m_wellSkinFactor; }


  /**
   * @brief Get perforation well skin factors.
   * @return list of perforation well skin factors
   */
  arrayView1d< real64 > getWellSkinFactor() { return m_wellSkinFactor; }


  /**
   * @brief Get perforation name
   * @return array of names
   */
  string_array & getPerfName() { return m_perfName; }

  /**
   * @brief Get perforation name
   * @return array of names
   */
  string_array const & getPerfName() const { return m_perfName; }

  /**
   * @brief Get perforation status table name
   * @return array of names
   */
  string_array & getPerfStatusTableName() { return m_perfStatusTableName; }

  /**
   * @brief Get perforation status table name
   * @return array of names
   */
  string_array const & getPerfStatusTableName() const { return m_perfStatusTableName; }

  /**
   * @brief Get perforation's status
   * @return status array
   */
  arrayView1d< localIndex const > getLocalPerfStatus() const { return m_localPerfStatus; }


  /**
   * @brief Get perforation's status
   * @return status array
   */
  arrayView1d< localIndex > getLocalPerfStatus() { return m_localPerfStatus; }

  ///@}

  /**
   * @name Well transmissibility computation
   */
  ///@{

  /**
   * @brief Compute the well transmissibility for each local perforation on this well.
   * @param[in] mesh target mesh level
   * @param[in] wellElemSubRegion  subRegion corresponding to this well
   * @param[in] perm the permeability in the reservoir
   */
  void computeWellTransmissibility( MeshLevel const & mesh,
                                    WellElementSubRegion const & wellElemSubRegion,
                                    array1d< array1d< arrayView3d< real64 const > > > const & perm );

  ///@}

  /**
   * @name Construction of the connectivity
   */
  ///@{

  /**
   * @brief Connect each perforation to a local wellbore element.
   * @param[in] lineBlock LineBlockABC containing the global well topology
   * @param[in] globalToLocalWellElementMap  global-to-local map of wellbore elements
   * @param[in] elemOffsetGlobal the offset of the first global well element ( = offset of last global mesh elem + 1 )
   */
  void connectToWellElements( LineBlockABC const & lineBlock,
                              unordered_map< globalIndex, localIndex > const & globalToLocalWellElementMap,
                              globalIndex elemOffsetGlobal );

  /**
   * @brief Clip the line point + t * direction by the plane of one face of a convex element.
   *        The face normal is flipped if needed so that it points out of the element.
   *        A face whose plane is parallel to the line leaves the bounds unchanged.
   * @param[in] faceCenter a point of the face plane, usually the face center
   * @param[in] faceNormal normal to the face, inward or outward
   * @param[in] elemCenter a point inside the element, usually the element center
   * @param[in] point a point of the line
   * @param[in] direction unit vector along the line
   * @param[inout] tMin lower bound of the line parameter inside the element
   * @param[inout] tMax upper bound of the line parameter inside the element
   */
  static void clipLineByFacePlane( real64 const (&faceCenter)[3],
                                   real64 const (&faceNormal)[3],
                                   real64 const (&elemCenter)[3],
                                   real64 const (&point)[3],
                                   real64 const (&direction)[3],
                                   real64 & tMin,
                                   real64 & tMax );

  /**
   * @brief Widths of a hexahedron along x, y and z from the centers of its six faces.
   *        Each face is paired with the face most opposite to it, the width of a pair is the distance between
   *        the two face centers, and each pair goes to the axis it lines up with best.
   *        For a box cell this gives its edge lengths; for a dipping or rotated cell, its widths in its own frame.
   * @param[in] faceCenters centers of the six faces, in any order
   * @param[out] widths widths assigned to x, y and z
   * @return true if the faces form three opposite pairs, false otherwise
   */
  static bool hexahedronWidths( real64 const (&faceCenters)[6][3], real64 ( &widths )[3] );

  /**
   * @brief Shares of the chord of one element among the perforations of a well that fall in it.
   *        Each perforation takes the part of its well line inside the element that is closer to it than to the
   *        next perforations on either side; perforations at the same place split their part equally.
   *        For perforations on one straight line the shares add up to one.
   * @param[in] points locations of the perforations
   * @param[in] directions unit vectors along the well at each perforation
   * @param[in] tLow where the well line of each perforation enters the element, relative to the perforation
   * @param[in] tHigh where it leaves the element
   * @param[out] shares fraction of the chord given to each perforation
   */
  static void chordShares( arrayView2d< real64 const > const & points,
                           arrayView2d< real64 const > const & directions,
                           arrayView1d< real64 const > const & tLow,
                           arrayView1d< real64 const > const & tHigh,
                           arrayView1d< real64 > const & shares );

  ///@}

  /**
   * @brief Struct to serve as a container for variable strings and keys.
   * @struct viewKeyStruct
   */
  struct viewKeyStruct : public ObjectManagerBase::viewKeyStruct
  {
    /// @return String key for the global number of perforations
    static constexpr char const * numPerforationsGlobalString() { return "numPerforationsGlobal"; }
    /// @return String key for perforation names
    static constexpr char const * perforationStatusTableName() { return "perforationStatusTableName"; }
    /// @return String key for perforation names
    static constexpr char const * perforationName() { return "perforationName"; }
  }
  /// ViewKey struct for the PerforationData class
  viewKeysPerforationData;

private:

  /**
   * @name Helpers for transmissibility computation
   */
  ///@{

  /**
   * @brief Compute the approximate dimensions of the reservoir element containing a perforation.
   *        This is done by computing a bounding box containing the element.
   * @param[in] mesh target mesh level
   * @param[in] er  index of the element region containing the reservoir element
   * @param[in] esr  index of the element subRegion containing the reservoir element
   * @param[in] ei  index of the reservoir element
   * @param[out] dx dimension of the element in the x-direction
   * @param[out] dy dimension of the element in the y-direction
   * @param[out] dz dimension of the element in the z-direction
   */
  void getReservoirElementDimensions( MeshLevel const & mesh,
                                      localIndex const er, localIndex const esr, localIndex const ei,
                                      real64 & dx, real64 & dy, real64 & dz ) const;

  /**
   * @brief Replace dx, dy and dz by the widths of a hexahedral reservoir element between its opposite faces.
   * @param[in] mesh target mesh level
   * @param[in] er  index of the element region containing the reservoir element
   * @param[in] esr  index of the element subRegion containing the reservoir element
   * @param[in] ei  index of the reservoir element
   * @param[inout] dx width along x, unchanged if the element is not a hexahedron
   * @param[inout] dy width along y, unchanged if the element is not a hexahedron
   * @param[inout] dz width along z, unchanged if the element is not a hexahedron
   * @return true if the widths were replaced
   */
  bool getHexahedronWidths( MeshLevel const & mesh,
                            localIndex const er, localIndex const esr, localIndex const ei,
                            real64 & dx, real64 & dy, real64 & dz ) const;

  /**
   * @brief Compute the length of the well line inside the reservoir element containing a perforation.
   *        The line goes through the perforation along the well direction, and the element is assumed convex:
   *        the chord is bounded by the planes of the element faces.
   * @param[in] mesh target mesh level
   * @param[in] er  index of the element region containing the reservoir element
   * @param[in] esr  index of the element subRegion containing the reservoir element
   * @param[in] ei  index of the reservoir element
   * @param[in] point location of the perforation
   * @param[in] direction unit vector along the well
   * @param[out] tMin where the line point + t * direction enters the element
   * @param[out] tMax where the line leaves the element; the chord is tMax - tMin
   * @return true if the chord could be computed (cell element, finite positive length), false otherwise
   */
  bool getChordInReservoirElement( MeshLevel const & mesh,
                                   localIndex const er, localIndex const esr, localIndex const ei,
                                   arraySlice1d< real64 const > const & point,
                                   real64 const (&direction)[3],
                                   real64 & tMin,
                                   real64 & tMax ) const;

  ///@}


  /// Global number of perforations
  globalIndex m_numPerforationsGlobal;

  /// Indices of the mesh elements connected to perforations
  ToElementRelation< array1d< localIndex > > m_toMeshElements;

  /// Indices of the well elements to which perforations are attached
  array1d< localIndex > m_wellElementIndex;

  /// Global indices of reservoir cell containing perforation
  array1d< globalIndex > m_reservoirElementGlobalIndex;

  /// Vector indicating if the local perforation is connected to a reservoir element
  array1d< bool > m_isReservoirElementFound;

  /// Location of the perforations
  array2d< real64 > m_location;

  /// Well transmissibility at the perforations
  array1d< real64 > m_wellTransmissibility;

  /// Well skin factor at the perforations
  array1d< real64 > m_wellSkinFactor;

  /// Name of perforations
  string_array m_perfName;

  /// Name of perforation table function defining perforation status as a function of time
  string_array m_perfStatusTableName;

  /// The status (open or closed) of perforations belonging to mesh partition for this rank
  array1d< localIndex > m_localPerfStatus;

};

} //namespace geos

#endif //GEOS_MESH_PERFORATIONDATA_HPP
