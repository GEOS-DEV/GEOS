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
 * @file SinglePhasePoromechanicsEmbeddedFractures.hpp
 * @brief Single-phase poromechanics with embedded fractures (EFEM mechanics, EDFM flow).
 */

#ifndef GEOS_PHYSICSSOLVERS_MULTIPHYSICS_SINGLEPHASEPOROMECHANICSEMBEDDEDFRACTURES_HPP_
#define GEOS_PHYSICSSOLVERS_MULTIPHYSICS_SINGLEPHASEPOROMECHANICSEMBEDDEDFRACTURES_HPP_

#include "physicsSolvers/multiphysics/SinglePhasePoromechanics.hpp"
#include "physicsSolvers/solidMechanics/contact/SolidMechanicsEmbeddedFractures.hpp"
#include "physicsSolvers/fluidFlow/SinglePhaseBase.hpp"

#include "physicsSolvers/multiphysics/poromechanicsKernels/PoromechanicsEFEMKernelsDispatchTypeList.hpp"

namespace geos
{

/**
 * @class SinglePhasePoromechanicsEmbeddedFractures
 * @brief Single-phase poromechanics solver with embedded fractures: the mechanics uses the embedded finite element
 *        method with a displacement jump per fracture element, and the flow the fracture elements of the embedded
 *        surfaces. Static condensation of the jump is not supported.
 */
class SinglePhasePoromechanicsEmbeddedFractures : public SinglePhasePoromechanics< SinglePhaseBase, SolidMechanicsEmbeddedFractures >
{
public:

  /// Alias for the base class
  using Base = SinglePhasePoromechanics< SinglePhaseBase, SolidMechanicsEmbeddedFractures >;

  /**
   * @brief Constructor
   * @param name the name of this instantiation of the solver
   * @param parent the parent group of this instantiation of the solver
   */
  SinglePhasePoromechanicsEmbeddedFractures( const std::string & name,
                                             Group * const parent );
  /// Destructor
  ~SinglePhasePoromechanicsEmbeddedFractures() override;

  /**
   * @brief name of the solver in the object catalog
   * @return string that contains the catalog name to generate a new SinglePhasePoromechanicsEmbeddedFractures object through the object
   * catalog.
   */
  static string catalogName() { return Base::catalogName() + "EmbeddedFractures"; }
  /**
   * @copydoc PhysicsSolverBase::getCatalogName()
   */
  string getCatalogName() const override { return catalogName(); }

  /**
   * @brief Register the base class data plus the derivative of the traction w.r.t. the pressure on the embedded surfaces
   * @param meshBodies the group of mesh bodies
   */
  virtual void registerDataOnMesh( dataRepository::Group & meshBodies ) override final;

  /**
   * @brief Build the sparsity pattern of the coupled system, including the jump-pressure couplings
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param pattern the sparsity pattern to fill
   */
  virtual void setSparsityPattern( DomainPartition & domain,
                                   DofManager & dofManager,
                                   CRSMatrix< real64, globalIndex > & localMatrix,
                                   SparsityPattern< globalIndex > & pattern ) override;

  /**
   * @brief Add the bulk poromechanics couplings and the displacement jump couplings
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   */
  virtual void
  setupCoupling( DomainPartition const & domain,
                 DofManager & dofManager ) const override;

  /**
   * @brief Assemble the coupled system
   * @param time the time at the beginning of the step
   * @param dt the time step size
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param localMatrix the local system matrix
   * @param localRhs the local system right-hand side vector
   */
  virtual void
  assembleSystem( real64 const time,
                  real64 const dt,
                  DomainPartition & domain,
                  DofManager const & dofManager,
                  CRSMatrixView< real64, globalIndex const > const & localMatrix,
                  arrayView1d< real64 > const & localRhs ) override;

  /**
   * @brief add extra nnz to each row induced by the coupling
   * @param domain the physical domain object
   * @param dofManager degree-of-freedom manager associated with the linear system
   * @param rowLengths the number of NNZ of each row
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
   * @brief Update the bulk state, then the fracture aperture, hydraulic aperture, volume change, stencil weights,
   *        porosity, permeability and fluid state of the embedded surface elements
   * @param domain the physical domain object
   */
  virtual void updateState( DomainPartition & domain ) override final;


  /// Keys of the data registered by this solver
  struct viewKeyStruct : SinglePhasePoromechanics::viewKeyStruct
  {
    /// @return the key of the derivative of the traction w.r.t. the pressure
    constexpr static char const * dTraction_dPressureString() { return "dTraction_dPressure"; }
  };


protected:

  /**
   * @brief Initialize the base class, then refuse static condensation in the embedded fractures solver
   */
  virtual void postInputInitialization() override final;

  /**
   * @brief Initialize the base class, then update the state once the initial conditions are applied
   */
  virtual void initializePostInitialConditionsPreSubGroups() override final;

  /**
   * @brief Select the embedded fractures MGR strategy when the preconditioner is MGR
   */
  virtual void setMGRStrategy() override;

private:

  template< typename KERNEL_WRAPPER,
            typename EFEM_KERNEL_WRAPPER >
  real64 assemblyLaunch( MeshLevel & mesh,
                         DofManager const & dofManager,
                         string_array const & regionNames,
                         string const & materialNamesString,
                         CRSMatrixView< real64, globalIndex const > const & localMatrix,
                         arrayView1d< real64 > const & localRhs,
                         real64 const & dt );

};


template< typename KERNEL_WRAPPER,
          typename EFEM_KERNEL_WRAPPER >
real64 SinglePhasePoromechanicsEmbeddedFractures::assemblyLaunch( MeshLevel & mesh,
                                                                  DofManager const & dofManager,
                                                                  string_array const & regionNames,
                                                                  string const & materialNamesString,
                                                                  CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                                  arrayView1d< real64 > const & localRhs,
                                                                  real64 const & dt )
{
  GEOS_MARK_FUNCTION;

  NodeManager const & nodeManager = mesh.getNodeManager();

  ElementRegionManager const & elemManager = mesh.getElemManager();
  SurfaceElementRegion const & region = elemManager.getRegion< SurfaceElementRegion >( solidMechanicsSolver()->getUniqueFractureRegionName() );
  EmbeddedSurfaceSubRegion const & subRegion = region.getSubRegion< EmbeddedSurfaceSubRegion >( 0 );

  string const dofKey = dofManager.getKey( fields::solidMechanics::totalDisplacement::key() );
  string const jumpDofKey = dofManager.getKey( fields::contact::dispJump::key() );
  arrayView1d< globalIndex const > const & dispDofNumber = nodeManager.getReference< globalIndex_array >( dofKey );
  arrayView1d< globalIndex const > const & jumpDofNumber = subRegion.getReference< globalIndex_array >( jumpDofKey );

  string const flowDofKey = dofManager.getKey( SinglePhaseBase::viewKeyStruct::elemDofFieldString() );

  real64 const gravityVectorData[3] = LVARRAY_TENSOROPS_INIT_LOCAL_3( gravityVector() );

  KERNEL_WRAPPER kernelWrapper( dispDofNumber,
                                dofManager.rankOffset(),
                                localMatrix,
                                localRhs,
                                dt,
                                gravityVectorData,
                                flowDofKey,
                                m_performStressInitialization,
                                FlowSolverBase::viewKeyStruct::fluidNamesString() );

  real64 const maxForce =
    finiteElement::
      regionBasedKernelApplication< parallelDevicePolicy< >,
                                    PoromechanicsEFEMKernelsDispatchTypeList >( mesh,
                                                                                regionNames,
                                                                                solidMechanicsSolver()->getDiscretizationName(),
                                                                                materialNamesString,
                                                                                kernelWrapper );

  EFEM_KERNEL_WRAPPER EFEMkernelWrapper( subRegion,
                                         dispDofNumber,
                                         jumpDofNumber,
                                         flowDofKey,
                                         dofManager.rankOffset(),
                                         localMatrix,
                                         localRhs,
                                         dt,
                                         gravityVectorData,
                                         FlowSolverBase::viewKeyStruct::fluidNamesString() );

  finiteElement::
    regionBasedKernelApplication< parallelDevicePolicy< >,
                                  PoromechanicsEFEMKernelsDispatchTypeList >( mesh,
                                                                              regionNames,
                                                                              solidMechanicsSolver()->getDiscretizationName(),
                                                                              materialNamesString,
                                                                              EFEMkernelWrapper );

  return maxForce;

}

} /* namespace geos */

#endif /* GEOS_PHYSICSSOLVERS_MULTIPHYSICS_SINGLEPHASEPOROMECHANICSEMBEDDEDFRACTURES_HPP_ */
