/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2018-2020 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2020 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2018-2020 TotalEnergies
 * Copyright (c) 2019-     GEOSX Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file MultiphasePoromechanicsConformingFractures.hpp
 * @brief Multiphase poromechanics with conforming fractures and Lagrange multiplier contact.
 */

#ifndef GEOS_PHYSICSSOLVERS_MULTIPHYSICS_MULTIPHASEPOROMECHANICSCONFORMINGFRACTURES_HPP_
#define GEOS_PHYSICSSOLVERS_MULTIPHYSICS_MULTIPHASEPOROMECHANICSCONFORMINGFRACTURES_HPP_

#include "physicsSolvers/multiphysics/PoromechanicsConformingFractures.hpp"
#include "physicsSolvers/multiphysics/MultiphasePoromechanics.hpp"

namespace geos
{

/**
 * @class MultiphasePoromechanicsConformingFractures
 * @brief Compositional multiphase poromechanics solver with conforming fractures, using the Lagrange multiplier
 *        contact solver. Thermal coupling is not supported.
 * @tparam FLOW_SOLVER the compositional multiphase flow solver
 */
template< typename FLOW_SOLVER = CompositionalMultiphaseBase >
class MultiphasePoromechanicsConformingFractures : public PoromechanicsConformingFractures< MultiphasePoromechanics, FLOW_SOLVER >
{
public:

  /// Alias for the base class
  using Base = PoromechanicsConformingFractures< MultiphasePoromechanics, FLOW_SOLVER >;
  using Base::m_solvers;
  using Base::m_dofManager;
  using Base::m_localMatrix;
  using Base::m_rhs;
  using Base::m_solution;
  using Base::m_maxFaceNodes;

  /**
   * @brief String used to form the solverName used to register solvers in CoupledSolver
   * @return the prefix
   */
  static string coupledSolverAttributePrefix() { return "poromechanicsConformingFractures"; }

  /**
   * @brief main constructor for MultiphasePoromechanicsConformingFractures objects
   * @param name the name of this instantiation of MultiphasePoromechanicsConformingFractures in the repository
   * @param parent the parent group of this instantiation of MultiphasePoromechanicsConformingFractures
   */
  MultiphasePoromechanicsConformingFractures( const string & name,
                                              dataRepository::Group * const parent );

  /// Destructor for the class
  ~MultiphasePoromechanicsConformingFractures() override {}

  /**
   * @brief name of the solver in the object catalog
   * @return string that contains the catalog name to generate a new MultiphasePoromechanicsConformingFractures object through the object
   * catalog.
   */
  static string catalogName()
  {
    if constexpr ( std::is_same_v< FLOW_SOLVER, CompositionalMultiphaseBase > )
    {
      return "MultiphasePoromechanicsConformingFractures";
    }
    else
    {
      return FLOW_SOLVER::catalogName() + "PoromechanicsConformingFractures";
    }
  }

  /**
   * @copydoc PhysicsSolverBase::getCatalogName()
   */
  string getCatalogName() const override { return catalogName(); }

  GEOS_MGR_STRATEGY_NOT_SUPPORTED()//TODO should we keep ?

  void assembleSystem( real64 const time_n,
                       real64 const dt,
                       DomainPartition & domain,
                       DofManager const & dofManager,
                       CRSMatrixView< real64, globalIndex const > const & localMatrix,
                       arrayView1d< real64 > const & localRhs ) override;

protected:

  /**
   * @brief Check the input before the sub-groups are initialized (thermal coupling is refused)
   */
  virtual void initializePreSubGroups() override;

  /**
   * @brief Assemble the derivatives of the mechanics residual with respect to the fracture pressure
   * @param meshName the name of the mesh
   * @param mesh the mesh level
   * @param regionNames the names of the target regions
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  virtual void assembleForceResidualDerivativeWrtPressure( string const & meshName,
                                                           MeshLevel const & mesh,
                                                           string_array const & regionNames,
                                                           DofManager const & dofManager,
                                                           CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                           arrayView1d< real64 > const & localRhs ) override final;

  virtual void assembleFluidMassResidualDerivativeWrtDisplacement( string const & meshName,
                                                                   MeshLevel const & mesh,
                                                                   string_array const & regionNames,
                                                                   DofManager const & dofManager,
                                                                   CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                                   arrayView1d< real64 > const & localRhs ) override;

  /**
   * @brief Key of the flow degrees of freedom
   * @return the key of the compositional multiphase element DOF field
   */
  virtual string getFlowDofKey() const override { return CompositionalMultiphaseBase::viewKeyStruct::elemDofFieldString(); }

};

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_MULTIPHYSICS_MULTIPHASEPOROMECHANICSCONFORMINGFRACTURES_HPP_ */
