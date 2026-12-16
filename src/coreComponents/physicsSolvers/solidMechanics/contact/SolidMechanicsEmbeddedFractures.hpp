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

class SolidMechanicsEmbeddedFractures : public ContactSolverBase
{
public:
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

  virtual void registerDataOnMesh( dataRepository::Group & meshBodies ) override final;

  virtual void setupDofs( DomainPartition const & domain,
                          DofManager & dofManager ) const override;

  virtual void setSparsityPattern( DomainPartition & domain,
                                   DofManager & dofManager,
                                   CRSMatrix< real64, globalIndex > & localMatrix,
                                   SparsityPattern< globalIndex > & pattern ) override;

  virtual void implicitStepComplete( real64 const & time_n,
                                     real64 const & dt,
                                     DomainPartition & domain ) override final;

  template< typename WRAPPER_TYPE >
  static void updateElasticSlip( EmbeddedSurfaceSubRegion const & subRegion,
                                 WRAPPER_TYPE & frictionWrapper,
                                 arrayView2d< real64 const > const & dispJump,
                                 arrayView2d< real64 const > const & oldDispJump,
                                 arrayView2d< real64 const > const & traction,
                                 arrayView1d< integer > const & fractureState );

  virtual void assembleSystem( real64 const time,
                               real64 const dt,
                               DomainPartition & domain,
                               DofManager const & dofManager,
                               CRSMatrixView< real64, globalIndex const > const & localMatrix,
                               arrayView1d< real64 > const & localRhs ) override;

  virtual real64
  calculateResidualNorm( real64 const & time_n,
                         real64 const & dt,
                         DomainPartition const & domain,
                         DofManager const & dofManager,
                         arrayView1d< real64 const > const & localRhs ) override;

  real64 calculateFractureResidualNorm( DomainPartition const & domain,
                                        DofManager const & dofManager,
                                        arrayView1d< real64 const > const & localRhs );

  virtual void
  applySystemSolution( DofManager const & dofManager,
                       arrayView1d< real64 const > const & localSolution,
                       real64 const scalingFactor,
                       real64 const dt,
                       DomainPartition & domain ) override;

  virtual void resetStateToBeginningOfStep( DomainPartition & domain ) override final;

  void updateState( DomainPartition & domain ) override final;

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

  void applyTractionBC( real64 const time_n,
                        real64 const dt,
                        DomainPartition & domain );

  virtual bool updateConfiguration( DomainPartition & domain,
                                    integer configurationLoopIter ) override final;

  bool useStaticCondensation() const { return m_useStaticCondensation; }

  struct viewKeyStruct : ContactSolverBase::viewKeyStruct
  {
    /// @return string key for the static condensation flag
    constexpr static char const * useStaticCondensationString() { return "useStaticCondensation"; }

    /// @return string key for the penalty stiffness, same key as in SolidMechanicsLagrangianFEM which registers it
    constexpr static char const * contactPenaltyStiffnessString() { return "contactPenaltyStiffness"; }
  };

protected:

  virtual void initializePostInitialConditionsPreSubGroups() override final;

  virtual void postInputInitialization() override final;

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
