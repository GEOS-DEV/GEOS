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
 * @file SolidMechanicsMPMCoupledContact.cpp
 */

#include "SolidMechanicsMPM.hpp"
#include "NewtonRaphsonContact.hpp"
#include "constitutive/solid/ThermalLaw.hpp"

#if defined( GEOS_USE_HIP )
#include <hip/hip_runtime.h>
#endif

#include "codingUtilities/Utilities.hpp"
#include "common/GEOS_RAJA_Interface.hpp"
#include "common/MpiWrapper.hpp"
#include "common/TimingMacros.hpp"
#include "common/TypeDispatch.hpp"
#include "constitutive/cohesiveZone/CohesiveZoneBase.hpp"
#include "constitutive/ConstitutiveManager.hpp"
#include "constitutive/ConstitutivePassThru.hpp"
#include "discretizationMethods/NumericalMethodsManager.hpp"
#include "events/mpmEvents/MPMEvents.hpp"
#include "fieldSpecification/FieldSpecificationManager.hpp"
#include "fieldSpecification/TractionBoundaryCondition.hpp"
#include "finiteElement/FiniteElementDiscretization.hpp"
#include "finiteElement/FiniteElementDiscretizationManager.hpp"
#include "finiteElement/Kinematics.h"
#include "LvArray/src/output.hpp"
#include "mesh/DomainPartition.hpp"
#include "mesh/FaceElementSubRegion.hpp"
#include "mesh/mpiCommunications/CommunicationTools.hpp"
#include "mesh/mpiCommunications/NeighborCommunicator.hpp"
#include "mesh/mpiCommunications/SpatialPartition.hpp"
#include "mesh/utilities/ComputationalGeometry.hpp"
#include "physicsSolvers/solidMechanics/LogLevelsInfo.hpp"

#include <chrono>
#include <cfenv>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>
#include <string>
#include <sstream>
#include <iomanip>
#include <fstream>
#include <algorithm>
#include <cctype>
#include <limits>
#include <random>
#include <thread>
#include <tuple>
#include <type_traits>
#include <utility>
#include <unordered_map>


namespace geos
{
using namespace dataRepository;
using namespace constitutive;

void SolidMechanicsMPM::computeCoupledContact(
  real64 const dt,
  ParticleManager & particleManager,
  NodeManager & nodeManager,
  arrayView3d< real64 const > const trialVelocity,
  arrayView3d< real64 > const contactOutput,
  real64 const outputScale )
{
  GEOS_MARK_FUNCTION;

  // Coupled contact is intentionally contained inside a held floating-point
  // environment.  All accepted values are checked below; this final layer
  // prevents a malformed nodal field or a rejected trial step from raising
  // SIGFPE before the solver can roll back to a finite state.
  mpm::projectedGaussSeidelContact::FloatingPointEnvironmentGuard
    floatingPointEnvironmentGuard;

  real64 hEl[3] = {};
  LvArray::tensorOps::copy< 3 >( hEl, m_hEl );
  GEOS_ERROR_IF( !mpm::projectedGaussSeidelContact::finiteValue( dt ) ||
                 !( dt > 0.0 ),
                 "Coupled contact requires a finite positive time step." );
  GEOS_ERROR_IF( !mpm::projectedGaussSeidelContact::finiteValue( outputScale ),
                 "Coupled contact requires a finite output scale." );
  GEOS_ERROR_IF( !mpm::projectedGaussSeidelContact::finiteValue( hEl[0] ) ||
                 !mpm::projectedGaussSeidelContact::finiteValue( hEl[1] ) ||
                 !mpm::projectedGaussSeidelContact::finiteValue( hEl[2] ) ||
                 !( hEl[0] > 0.0 ) || !( hEl[1] > 0.0 ) ||
                 !( hEl[2] > 0.0 ),
                 "Coupled contact requires finite positive grid spacings." );

  mpm::ContactNormalTypeOption const contactNormalType = m_contactNormalType;
  mpm::ContactGapCorrectionOption const contactGapCorrection = m_contactGapCorrection;
  real64 const contactGapActivationRelativeTolerance =
    m_contactGapActivationRelativeTolerance;
  mpm::OverlapCorrectionOption const overlapCorrection = m_overlapCorrection;
  mpm::ContactSolverOption const contactSolver = m_contactSolver;
  GEOS_ERROR_IF( contactSolver == mpm::ContactSolverOption::Pairwise,
                 "computeCoupledContact requires a coupled contact solver." );
  char const * const contactSolverName =
    contactSolver == mpm::ContactSolverOption::ProjectedGaussSeidel
    ? "ProjectedGaussSeidel"
    : "NewtonRaphson";
  integer const contactSolverMaximumIterations =
    contactSolver == mpm::ContactSolverOption::ProjectedGaussSeidel
    ? m_contactPGSMaximumIterations
    : m_contactNRMaximumIterations;
  real64 const contactSolverVelocityTolerance =
    contactSolver == mpm::ContactSolverOption::ProjectedGaussSeidel
    ? m_contactPGSVelocityTolerance
    : m_contactNRVelocityTolerance;
  int const contactSolverRequireConvergence =
    contactSolver == mpm::ContactSolverOption::ProjectedGaussSeidel
    ? m_contactPGSRequireConvergence
    : m_contactNRRequireConvergence;
  int const useLogisticRegressionForMultifield =
    m_contactPGSUseLogisticRegressionForMultifield;
  int const contactSolverDiagnostics = m_contactSolverDiagnostics;
  int const contactSolverFailureDiagnostics =
    m_contactSolverFailureDiagnostics;
  integer const contactSolverFailureDiagnosticMaxNodes =
    m_contactSolverFailureDiagnosticMaxNodes;
  integer const contactSolverDiagnosticMaxNodes =
    m_contactSolverDiagnosticMaxNodes;

  int const planeStrain = m_planeStrain;
  int const damageFieldPartitioning = m_damageFieldPartitioning;
  int const maxLRIterations = m_maxLRIterations;
  real64 const LRtolerance = m_LRtolerance;
  int const preventCZInterpenetration = m_preventCZInterpenetration;
  int const useSurfacePositionForContact = m_useSurfacePositionForContact;
  // The obsolete weak-interface-trace projection was intentionally removed
  // by the newer MPM geometry implementation. Do not manufacture placeholder
  // nodal suppression flags for a disabled interface mechanism.

  int const numContactGroups = m_numContactGroups;
  int const numVelocityFields = m_numVelocityFields;
  GEOS_ERROR_IF( numContactGroups <= 0,
                 "Coupled contact requires at least one contact group." );
  int const rigidBodyMode = m_rigidBodyMode;
  real64 const rigidBodyPenetrationPenaltyBeta =
    rigidBodyMode == 1 ? m_rigidBodyPenetrationPenaltyBeta : 0.0;
  // Preserve the original multifield contact criterion when validating a
  // candidate field normal. This was formerly file-local to MPM.cpp.
  constexpr real64 contactNormalMagnitudeTolerance = 1.0e-8;
  real64 const smallMass = m_smallMass;
  GEOS_ERROR_IF( !mpm::projectedGaussSeidelContact::finiteValue( smallMass ) ||
                 smallMass < 0.0,
                 "Coupled contact requires a finite non-negative smallMass." );
  real64 const contactMinimumMass = m_contactMinimumMass;
  real64 const contactMinimumMassFraction = m_contactMinimumMassFraction;
  real64 const neighborRadius = m_neighborRadius;
  real64 const separabilityMinDamage = m_separabilityMinDamage;
  real64 const thinFeatureDFGThreshold = m_thinFeatureDFGThreshold;
  real64 const overlapThreshold1 = m_overlapThreshold1;
  real64 const overlapThreshold2 = m_overlapThreshold2;
  real64 const maxParticleVelocitySquared = m_maxParticleVelocitySquared;
  real64 const surfaceQualityThreshold = m_surfaceQualityThreshold;
  real64 const maxSingleFieldStateFractionForSeparability =
    m_maxSingleFieldStateFractionForSeparability;

  arrayView2d< integer const > const rigidBodyGridFieldColor =
    nodeManager.getReference< array2d< integer > >( viewKeyStruct::gridRigidBodyFieldColorString() );
  arrayView2d< integer const > const rigidBodyGridFieldContactGroup =
    nodeManager.getReference< array2d< integer > >( viewKeyStruct::gridRigidBodyFieldContactGroupString() );
  arrayView2d< int const > const gridCohesiveFieldFlag =
    nodeManager.getReference< array2d< int > >( viewKeyStruct::gridCohesiveFieldFlagString() );
  arrayView2d< real64 const > const gridDamage =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridDamageString() );
  arrayView2d< real64 > const gridDamageGradient =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridDamageGradientString() );
  arrayView3d< real64 const > const gridMappingNormalTensor =
    nodeManager.getReference< array3d< real64 > >( viewKeyStruct::gridMappingNormalTensorString() );
  arrayView2d< real64 const > const gridMass =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridMassString() );
  arrayView2d< real64 const > const gridMaterialVolume =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridMaterialVolumeString() );
  arrayView2d< real64 const > const gridMaxDamage =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridMaxDamageString() );
  arrayView2d< real64 const > const gridSingleFieldStateFraction =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridSingleFieldStateFractionString() );
  arrayView2d< real64, nodes::REFERENCE_POSITION_USD > const gridPosition =
    nodeManager.referencePosition();
  arrayView2d< real64 const > const gridSurfaceFieldMass =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridSurfaceFieldMassString() );
  arrayView2d< real64 const > const gridSurfaceNormalWeights =
    nodeManager.getReference< array2d< real64 > >( viewKeyStruct::gridSurfaceNormalWeightsString() );
  arrayView3d< real64 const > const gridCenterOfMass =
    nodeManager.getReference< array3d< real64 > >( viewKeyStruct::gridCenterOfMassString() );
  arrayView3d< real64 const > const gridSurfaceNormal =
    nodeManager.getReference< array3d< real64 > >( viewKeyStruct::gridSurfaceNormalString() );
  arrayView3d< real64 const > const gridSurfacePosition =
    nodeManager.getReference< array3d< real64 > >( viewKeyStruct::gridSurfacePositionString() );
  arrayView1d< globalIndex const > const nodeGlobalID =
    static_cast< NodeManager const & >( nodeManager ).localToGlobalMap();
  arrayView1d< int const > const gridGhostRank = nodeManager.ghostRank();

  ParticleManager::ParticleViewAccessor< arrayView1d< localIndex const > > particleGroupAccessor =
    particleManager.constructArrayViewAccessor< localIndex, 1 >( "particleGroup" );
  ParticleManager::ParticleViewAccessor< arrayView2d< real64 const > > particleDamageGradientAccessor =
    particleManager.constructArrayViewAccessor< real64, 2 >( "particleDamageGradient" );
  ParticleManager::ParticleViewAccessor< arrayView2d< real64 const > > particlePositionAccessor =
    particleManager.constructArrayViewAccessor< real64, 2 >( "particleCenter" );
  ParticleManager::ParticleViewAccessor< arrayView2d< real64 const > > particleSurfaceNormalAccessor =
    particleManager.constructArrayViewAccessor< real64, 2 >( "particleSurfaceNormal" );
  ParticleManager::ParticleViewConst< arrayView1d< localIndex const > > particleGroupView =
    particleGroupAccessor.toNestedViewConst();
  ParticleManager::ParticleViewConst< arrayView2d< real64 const > > particleDamageGradientView =
    particleDamageGradientAccessor.toNestedViewConst();
  ParticleManager::ParticleViewConst< arrayView2d< real64 const > > particlePositionView =
    particlePositionAccessor.toNestedViewConst();
  ParticleManager::ParticleViewConst< arrayView2d< real64 const > > particleSurfaceNormalView =
    particleSurfaceNormalAccessor.toNestedViewConst();
  arrayView1d< localIndex const > const numNeighborsAll =
    m_nodalNeighborList.m_numParticles.toViewConst();
  ArrayOfArraysView< localIndex const > const neighborRegions =
    m_nodalNeighborList.m_toParticleRegion.toViewConst();
  ArrayOfArraysView< localIndex const > const neighborSubRegions =
    m_nodalNeighborList.m_toParticleSubRegion.toViewConst();
  ArrayOfArraysView< localIndex const > const neighborIndices =
    m_nodalNeighborList.m_toParticleIndex.toViewConst();

  real64 maxFrictionCoefficient = 0.0;
  for( integer i = 0; i < numContactGroups; ++i )
  {
    for( integer j = 0; j < numContactGroups; ++j )
    {
      maxFrictionCoefficient = std::max( maxFrictionCoefficient,
                                         m_frictionCoefficientTable[i][j] );
    }
  }

  std::vector< real64 > nodalMass( numVelocityFields, 0.0 );
  std::vector< unsigned char > candidateContactField( numVelocityFields, 0 );
  std::vector< unsigned char > usableContactField( numVelocityFields, 0 );
  std::vector< std::array< real64, 3 > > initialVelocity( numVelocityFields );
  std::vector< std::array< real64, 3 > > solvedVelocity( numVelocityFields );
  std::vector< mpm::ProjectedGaussSeidelContactConstraint > constraints;
  struct PairDiagnostic
  {
    mpm::ProjectedGaussSeidelContactConstraint constraint;
    localIndex activeConstraintIndex = -1;
    bool gapConstraintActive = false;
    bool biasConstraintActive = false;
  };
  std::vector< PairDiagnostic > pairDiagnostics;
  // A small reserve avoids allocations in the common case without allocating
  // O(numVelocityFields^2) storage when the global contact-group count is large.
  constraints.reserve( 8 );
  pairDiagnostics.reserve( 8 );

  integer localSolvedNodes = 0;
  integer localNonconvergedNodes = 0;
  integer localMaximumIterations = 0;
  integer localMaximumRegularizedSteps = 0;
  integer localMaximumLineSearchReductions = 0;
  integer localDetailedDiagnosticNodes = 0;
  integer localFailureDiagnosticNodes = 0;
  integer localNumericalGuardActivations = 0;
  integer localNumericallySkippedNodes = 0;
  integer localNumericallySkippedPairs = 0;
  integer localNewtonToPGSFallbackNodes = 0;
  integer localSolverRollbackNodes = 0;
  integer localContactMassFilteredFields = 0;
  integer localContactMassFilteredCandidatePairs = 0;
  real64 localMaximumResidual = 0.0;
  real64 localMaximumPenetration = 0.0;
  real64 localMaximumContactMassCutoff = 0.0;

  for( localIndex g = 0; g < nodeManager.size(); ++g )
  {
    constraints.clear();
    pairDiagnostics.clear();
    localIndex candidateContactFieldCount = 0;
    localIndex activeContactFieldCount = 0;
    real64 nodeMaximumContactMass = 0.0;
    bool nodeInputFinite = true;
    for( localIndex fieldIndex = 0; fieldIndex < numVelocityFields; ++fieldIndex )
    {
      real64 const fieldMass = gridMass[g][fieldIndex];
      std::array< real64, 3 > const fieldNormal = {{
        gridSurfaceNormal[g][fieldIndex][0],
        gridSurfaceNormal[g][fieldIndex][1],
        gridSurfaceNormal[g][fieldIndex][2]
      }};
      real64 fieldNormalMagnitude = 0.0;
      bool const finiteMass =
        mpm::projectedGaussSeidelContact::finiteValue( fieldMass );
      bool const finiteNormal =
        mpm::projectedGaussSeidelContact::robustNorm(
          fieldNormal,
          fieldNormalMagnitude );
      bool const candidateField = finiteMass && finiteNormal &&
                                  fieldMass > smallMass &&
                                  fieldNormalMagnitude >
                                    contactNormalMagnitudeTolerance;
      candidateContactField[fieldIndex] = candidateField ? 1 : 0;
      if( candidateField )
      {
        ++candidateContactFieldCount;
        nodeMaximumContactMass = std::max( nodeMaximumContactMass,
                                           fieldMass );
      }
      for( localIndex i = 0; i < 3; ++i )
      {
        real64 const component = trialVelocity[g][fieldIndex][i];
        bool const finiteComponent =
          mpm::projectedGaussSeidelContact::finiteValue( component );
        initialVelocity[fieldIndex][i] = finiteComponent ? component : 0.0;
        solvedVelocity[fieldIndex][i] = initialVelocity[fieldIndex][i];
        contactOutput[g][fieldIndex][i] = 0.0;
      }
    }
    real64 const nodeContactMassCutoff =
      mpm::projectedGaussSeidelContact::contactMassCutoff(
        smallMass,
        contactMinimumMass,
        contactMinimumMassFraction,
        nodeMaximumContactMass );
    localMaximumContactMassCutoff = std::max( localMaximumContactMassCutoff,
                                              nodeContactMassCutoff );
    for( localIndex fieldIndex = 0; fieldIndex < numVelocityFields; ++fieldIndex )
    {
      bool const usableField =
        candidateContactField[fieldIndex] != 0 &&
        gridMass[g][fieldIndex] > nodeContactMassCutoff;
      usableContactField[fieldIndex] = usableField ? 1 : 0;
      nodalMass[fieldIndex] = usableField ? gridMass[g][fieldIndex] : 0.0;
      if( usableField )
      {
        ++activeContactFieldCount;
        for( localIndex component = 0; component < 3; ++component )
        {
          nodeInputFinite = nodeInputFinite &&
            mpm::projectedGaussSeidelContact::finiteValue(
              trialVelocity[g][fieldIndex][component] );
        }
      }
    }
    localIndex const massFilteredFieldCount =
      candidateContactFieldCount - activeContactFieldCount;
    localContactMassFilteredFields += massFilteredFieldCount;
    localContactMassFilteredCandidatePairs +=
      candidateContactFieldCount * ( candidateContactFieldCount - 1 ) / 2 -
      activeContactFieldCount * ( activeContactFieldCount - 1 ) / 2;
    if( !nodeInputFinite )
    {
      ++localNumericallySkippedNodes;
      ++localNumericalGuardActivations;
      continue;
    }
    bool const recordNodeDiagnostics =
      contactSolverDiagnostics != 0 &&
      activeContactFieldCount > 2 &&
      localDetailedDiagnosticNodes < contactSolverDiagnosticMaxNodes;
    bool const collectFailureDiagnostics =
      contactSolverFailureDiagnostics != 0 &&
      localFailureDiagnosticNodes < contactSolverFailureDiagnosticMaxNodes;
    bool const collectPairDiagnostics =
      recordNodeDiagnostics || collectFailureDiagnostics;

    for( localIndex A = 0; A < numVelocityFields - 1; ++A )
    {
      for( localIndex B = A + 1; B < numVelocityFields; ++B )
      {
        bool const active = usableContactField[A] != 0 &&
                            usableContactField[B] != 0;
        if( !active )
        {
          continue;
        }

        real64 frictionCoefficient =
          m_frictionCoefficientTable[A % numContactGroups][B % numContactGroups];
        bool const rigidBodyContactPair =
          rigidBodyMode == 1 &&
          rigidBodyGridFieldColor[g][A] != -1 &&
          rigidBodyGridFieldColor[g][B] != -1 &&
          rigidBodyGridFieldColor[g][A] != rigidBodyGridFieldColor[g][B];
        if( rigidBodyMode == 1 && !rigidBodyContactPair )
        {
          continue;
        }
        if( rigidBodyContactPair )
        {
          integer const groupA = rigidBodyGridFieldContactGroup[g][A];
          integer const groupB = rigidBodyGridFieldContactGroup[g][B];
          if( groupA >= 0 && groupA < numContactGroups &&
              groupB >= 0 && groupB < numContactGroups )
          {
            frictionCoefficient = m_frictionCoefficientTable[groupA][groupB];
          }
          else
          {
            frictionCoefficient = maxFrictionCoefficient;
          }
        }
        if( !mpm::projectedGaussSeidelContact::finiteValue(
              frictionCoefficient ) ||
            frictionCoefficient < 0.0 )
        {
          // A malformed friction entry must not poison the entire node.  The
          // conservative finite fallback is frictionless normal contact.
          frictionCoefficient = 0.0;
          ++localNumericalGuardActivations;
        }

        bool separable = false;
        bool const cohesivePair =
          gridCohesiveFieldFlag[g][A] != 0 &&
          gridCohesiveFieldFlag[g][B] != 0;
        if( rigidBodyMode == 1 )
        {
          separable = true;
        }
        else if( cohesivePair )
        {
          if( mpm::projectedGaussSeidelContact::suppressContactForCohesivePair(
                gridCohesiveFieldFlag[g][A],
                gridCohesiveFieldFlag[g][B],
                preventCZInterpenetration ) )
          {
            // Cohesive traction already owns this interface.  Ordinary
            // contact is added only when the user requests normal
            // interpenetration prevention.
            continue;
          }
          separable = true;
          frictionCoefficient = 0.0;
        }
        else
        {
          real64 surfaceQuality =
            computeSurfaceQualityFromMappingNormalTensor( planeStrain,
                                                          gridMappingNormalTensor[g][A],
                                                          gridMappingNormalTensor[g][B],
                                                          gridMaterialVolume[g][A],
                                                          gridMaterialVolume[g][B] );
          if( !mpm::projectedGaussSeidelContact::finiteValue(
                surfaceQuality ) )
          {
            surfaceQuality = 0.0;
            ++localNumericalGuardActivations;
          }
          real64 pairMaterialVolume = 0.0;
          real64 singleFieldStateFraction = 0.0;
          real64 weightedFractionA = 0.0;
          real64 weightedFractionB = 0.0;
          real64 weightedFraction = 0.0;
          bool const finiteFraction =
            mpm::projectedGaussSeidelContact::safeAdd(
              gridMaterialVolume[g][A],
              gridMaterialVolume[g][B],
              pairMaterialVolume ) &&
            mpm::projectedGaussSeidelContact::safeMultiply(
              gridSingleFieldStateFraction[g][A],
              gridMaterialVolume[g][A],
              weightedFractionA ) &&
            mpm::projectedGaussSeidelContact::safeMultiply(
              gridSingleFieldStateFraction[g][B],
              gridMaterialVolume[g][B],
              weightedFractionB ) &&
            mpm::projectedGaussSeidelContact::safeAdd(
              weightedFractionA,
              weightedFractionB,
              weightedFraction ) &&
            ( pairMaterialVolume <= 1.0e-30 ||
              mpm::projectedGaussSeidelContact::safeDivide(
                weightedFraction,
                pairMaterialVolume,
                singleFieldStateFraction ) );
          if( !finiteFraction )
          {
            pairMaterialVolume = 0.0;
            singleFieldStateFraction = 0.0;
            ++localNumericalGuardActivations;
          }
          separable = evaluateSeparabilityCriterion(
            numContactGroups,
            maxSingleFieldStateFractionForSeparability,
            separabilityMinDamage,
            thinFeatureDFGThreshold,
            neighborRadius,
            surfaceQualityThreshold,
            A,
            B,
            gridDamage[g][A],
            gridDamage[g][B],
            gridMaxDamage[g][A],
            gridMaxDamage[g][B],
            gridCenterOfMass[g][A],
            gridCenterOfMass[g][B],
            surfaceQuality,
            singleFieldStateFraction );
        }

        real64 const mA = gridMass[g][A];
        real64 const mB = gridMass[g][B];
        real64 const VA = gridMaterialVolume[g][A];
        real64 const VB = gridMaterialVolume[g][B];
        real64 nA[3] = {};
        real64 nB[3] = {};
        real64 nAB[3] = {};
        LvArray::tensorOps::copy< 3 >( nA, gridSurfaceNormal[g][A] );
        LvArray::tensorOps::copy< 3 >( nB, gridSurfaceNormal[g][B] );

        mpm::ContactNormalTypeOption const requestedContactNormalType =
          mpm::projectedGaussSeidelContact::useMultifieldLogisticRegression(
            useLogisticRegressionForMultifield,
            activeContactFieldCount,
            rigidBodyMode == 1 )
          ? mpm::ContactNormalTypeOption::LogisticRegression
          : contactNormalType;
        mpm::ContactNormalTypeOption const activeContactNormalType =
          rigidBodyMode == 1 &&
          requestedContactNormalType == mpm::ContactNormalTypeOption::LogisticRegression
          ? mpm::ContactNormalTypeOption::MassWeighted
          : requestedContactNormalType;
        switch( activeContactNormalType )
        {
          case mpm::ContactNormalTypeOption::Difference:
            LvArray::tensorOps::copy< 3 >( nAB, nA );
            LvArray::tensorOps::subtract< 3 >( nAB, nB );
            break;
          case mpm::ContactNormalTypeOption::MassWeighted:
            LvArray::tensorOps::scaledCopy< 3 >( nAB, nA, mA );
            LvArray::tensorOps::scaledAdd< 3 >( nAB, nB, -mB );
            break;
          case mpm::ContactNormalTypeOption::LargerMass:
            if( mA > mB )
            {
              LvArray::tensorOps::copy< 3 >( nAB, nA );
            }
            else
            {
              LvArray::tensorOps::scaledCopy< 3 >( nAB, nB, -1.0 );
            }
            break;
          case mpm::ContactNormalTypeOption::Mixed:
          {
            real64 rhoA = 0.0;
            real64 rhoB = 0.0;
            bool const densityAvailable = VA > 0.0 && VB > 0.0 &&
              mpm::projectedGaussSeidelContact::safeDivide(
                mA, VA, rhoA ) &&
              mpm::projectedGaussSeidelContact::safeDivide(
                mB, VB, rhoB );
            if( !densityAvailable )
            {
              LvArray::tensorOps::scaledCopy< 3 >( nAB, nA, mA );
              LvArray::tensorOps::scaledAdd< 3 >( nAB, nB, -mB );
              ++localNumericalGuardActivations;
            }
            else if( isZero( rhoA - rhoB, 0.1 * rhoA ) )
            {
              LvArray::tensorOps::scaledCopy< 3 >( nAB, nA, mA );
              LvArray::tensorOps::scaledAdd< 3 >( nAB, nB, -mB );
            }
            else if( rhoA > rhoB )
            {
              LvArray::tensorOps::copy< 3 >( nAB, nA );
            }
            else
            {
              LvArray::tensorOps::scaledCopy< 3 >( nAB, nB, -1.0 );
            }
            break;
          }
          case mpm::ContactNormalTypeOption::Aligned:
          {
            real64 tempA[3] = {};
            real64 tempB[3] = {};
            real64 const threshold = 0.9;
            real64 const xxA = LvArray::math::min(
              LvArray::math::max( ( gridSurfaceNormalWeights[g][A] - threshold ) /
                                  threshold, 0.0 ), 1.0 );
            real64 const xxB = LvArray::math::min(
              LvArray::math::max( ( gridSurfaceNormalWeights[g][B] - threshold ) /
                                  threshold, 0.0 ), 1.0 );
            LvArray::tensorOps::scaledCopy< 3 >(
              tempA, nA, 3 * LvArray::math::pow( xxA, 2 ) -
                          2 * LvArray::math::pow( xxA, 3 ) );
            LvArray::tensorOps::scaledCopy< 3 >(
              tempB, nB, 3 * LvArray::math::pow( xxB, 2 ) -
                          2 * LvArray::math::pow( xxB, 3 ) );
            LvArray::tensorOps::copy< 3 >( nAB, tempA );
            LvArray::tensorOps::subtract< 3 >( nAB, tempB );
            break;
          }
          case mpm::ContactNormalTypeOption::LogisticRegression:
          {
            real64 n0[3] = {};
            real64 unusedSurfacePosition[3] = {};
            LvArray::tensorOps::scaledCopy< 3 >( n0, nA, mA );
            LvArray::tensorOps::scaledAdd< 3 >( n0, nB, -mB );
            logisticRegression( planeStrain,
                                numContactGroups,
                                damageFieldPartitioning,
                                maxLRIterations,
                                LRtolerance,
                                hEl,
                                A,
                                B,
                                numNeighborsAll[g],
                                neighborRegions[g],
                                neighborSubRegions[g],
                                neighborIndices[g],
                                particleGroupView,
                                particleDamageGradientView,
                                particleSurfaceNormalView,
                                particlePositionView,
                                gridPosition[g],
                                gridDamageGradient[g],
                                n0,
                                nAB,
                                unusedSurfacePosition );

            break;
          }
          default:
            GEOS_ERROR( "Unrecognized contact normal type." );
        }

        std::array< real64, 3 > checkedNormal = {{ nAB[0],
                                                   nAB[1],
                                                   nAB[2] }};
        real64 normalMagnitude = 0.0;
        if( !mpm::projectedGaussSeidelContact::robustNorm(
              checkedNormal,
              normalMagnitude ) ||
            normalMagnitude < 1.0e-20 )
        {
          bool fallbackAvailable = true;
          for( localIndex component = 0; component < 3; ++component )
          {
            fallbackAvailable = fallbackAvailable &&
              mpm::projectedGaussSeidelContact::safeSubtract(
                nA[component],
                nB[component],
                checkedNormal[component] );
          }
          fallbackAvailable = fallbackAvailable &&
            mpm::projectedGaussSeidelContact::robustNorm(
              checkedNormal,
              normalMagnitude ) &&
            normalMagnitude >= 1.0e-20;
          if( !fallbackAvailable )
          {
            checkedNormal = {{ nA[0], nA[1], nA[2] }};
            fallbackAvailable =
              mpm::projectedGaussSeidelContact::robustNorm(
                checkedNormal,
                normalMagnitude ) &&
              normalMagnitude >= 1.0e-20;
          }
          if( !fallbackAvailable )
          {
            ++localNumericallySkippedPairs;
            ++localNumericalGuardActivations;
            continue;
          }
          ++localNumericalGuardActivations;
        }
        if( planeStrain == 1 )
        {
          checkedNormal[2] = 0.0;
        }
        if( !mpm::projectedGaussSeidelContact::robustNorm(
              checkedNormal,
              normalMagnitude ) ||
            normalMagnitude < 1.0e-20 )
        {
          ++localNumericallySkippedPairs;
          ++localNumericalGuardActivations;
          continue;
        }
        bool normalized = true;
        for( localIndex component = 0; component < 3; ++component )
        {
          normalized = normalized &&
            mpm::projectedGaussSeidelContact::safeDivide(
              checkedNormal[component],
              normalMagnitude,
              nAB[component] );
        }
        if( !normalized )
        {
          ++localNumericallySkippedPairs;
          ++localNumericalGuardActivations;
          continue;
        }

        mpm::ProjectedGaussSeidelContactConstraint constraint;
        constraint.fieldA = A;
        constraint.fieldB = B;
        constraint.normal = {{ nAB[0], nAB[1], nAB[2] }};
        constraint.frictionCoefficient = frictionCoefficient;
        constraint.bilateral = !separable;
        if( !separable )
        {
          localIndex const activeConstraintIndex =
            static_cast< localIndex >( constraints.size() );
          constraints.emplace_back( constraint );
          if( collectPairDiagnostics )
          {
            PairDiagnostic diagnostic;
            diagnostic.constraint = constraint;
            diagnostic.activeConstraintIndex = activeConstraintIndex;
            pairDiagnostics.emplace_back( diagnostic );
          }
          continue;
        }

        real64 pairEffectiveMass = 0.0;
        std::array< real64, 3 > initialRelativeVelocity = {{ 0.0, 0.0, 0.0 }};
        real64 initialNormalVelocity = 0.0;
        if( !mpm::projectedGaussSeidelContact::effectiveMass(
              mA, mB, pairEffectiveMass ) ||
            !mpm::projectedGaussSeidelContact::tryRelativeVelocity(
              initialVelocity,
              constraint,
              initialRelativeVelocity ) ||
            !mpm::projectedGaussSeidelContact::safeDot(
              initialRelativeVelocity,
              constraint.normal,
              initialNormalVelocity ) )
        {
          ++localNumericallySkippedPairs;
          ++localNumericalGuardActivations;
          continue;
        }

        std::array< real64, 3 > inverseCellNormal = {{ 0.0, 0.0, 0.0 }};
        bool cellDirectionAvailable = true;
        integer const activeDimensions = planeStrain == 1 ? 2 : 3;
        for( integer component = 0; component < activeDimensions; ++component )
        {
          cellDirectionAvailable = cellDirectionAvailable &&
            mpm::projectedGaussSeidelContact::safeDivide(
              constraint.normal[component],
              hEl[component],
              inverseCellNormal[component] );
        }
        real64 inverseGap0 = 0.0;
        real64 gap0 = 0.0;
        cellDirectionAvailable = cellDirectionAvailable &&
          mpm::projectedGaussSeidelContact::robustNorm(
            inverseCellNormal,
            inverseGap0 ) &&
          inverseGap0 > 0.0 &&
          mpm::projectedGaussSeidelContact::safeDivide(
            1.0,
            inverseGap0,
            gap0 );
        if( !cellDirectionAvailable )
        {
          ++localNumericallySkippedPairs;
          ++localNumericalGuardActivations;
          continue;
        }

        real64 gapScale = 0.0;
        std::array< real64, 3 > surfacePositionA = {{ 0.0, 0.0, 0.0 }};
        std::array< real64, 3 > surfacePositionB = {{ 0.0, 0.0, 0.0 }};
        auto copyFinitePosition = []( auto const & source,
                                      std::array< real64, 3 > & destination )
        {
          destination = {{ source[0], source[1], source[2] }};
          return mpm::projectedGaussSeidelContact::finiteVector( destination );
        };
        bool const mappedPositionARequested =
          mpm::projectedGaussSeidelContact::finiteValue(
            gridSurfaceFieldMass[g][A] ) &&
          gridSurfaceFieldMass[g][A] > nodeContactMassCutoff &&
          useSurfacePositionForContact;
        bool const mappedPositionBRequested =
          mpm::projectedGaussSeidelContact::finiteValue(
            gridSurfaceFieldMass[g][B] ) &&
          gridSurfaceFieldMass[g][B] > nodeContactMassCutoff &&
          useSurfacePositionForContact;
        bool const mappedPositionAAvailable = mappedPositionARequested &&
          copyFinitePosition( gridSurfacePosition[g][A], surfacePositionA );
        bool const mappedPositionBAvailable = mappedPositionBRequested &&
          copyFinitePosition( gridSurfacePosition[g][B], surfacePositionB );
        bool positionAvailable = true;
        if( !mappedPositionAAvailable )
        {
          positionAvailable = copyFinitePosition( gridCenterOfMass[g][A],
                                                  surfacePositionA );
          gapScale += 0.5;
          localNumericalGuardActivations += mappedPositionARequested ? 1 : 0;
        }
        if( !mappedPositionBAvailable )
        {
          positionAvailable = positionAvailable &&
            copyFinitePosition( gridCenterOfMass[g][B], surfacePositionB );
          gapScale += 0.5;
          localNumericalGuardActivations += mappedPositionBRequested ? 1 : 0;
        }
        if( !positionAvailable )
        {
          ++localNumericallySkippedPairs;
          ++localNumericalGuardActivations;
          continue;
        }

        std::array< real64, 3 > surfaceSeparation = {{ 0.0, 0.0, 0.0 }};
        bool gapAvailable = true;
        for( localIndex component = 0; component < 3; ++component )
        {
          gapAvailable = gapAvailable &&
            mpm::projectedGaussSeidelContact::safeSubtract(
              surfacePositionB[component],
              surfacePositionA[component],
              surfaceSeparation[component] );
        }
        real64 projectedSurfaceSeparation = 0.0;
        real64 gapOffset = 0.0;
        real64 gap = 0.0;
        real64 gapActivationTolerance = 0.0;
        gapAvailable = gapAvailable &&
          mpm::projectedGaussSeidelContact::safeDot(
            surfaceSeparation,
            constraint.normal,
            projectedSurfaceSeparation ) &&
          mpm::projectedGaussSeidelContact::safeMultiply(
            gapScale,
            gap0,
            gapOffset ) &&
          mpm::projectedGaussSeidelContact::safeSubtract(
            projectedSurfaceSeparation,
            gapOffset,
            gap ) &&
          mpm::projectedGaussSeidelContact::safeMultiply(
            contactGapActivationRelativeTolerance,
            gap0,
            gapActivationTolerance );
        if( !gapAvailable )
        {
          ++localNumericallySkippedPairs;
          ++localNumericalGuardActivations;
          continue;
        }
        constraint.gap = gap;
        constraint.gapActivationTolerance = gapActivationTolerance;
        constraint.hasGap = true;
        localMaximumPenetration = std::max( localMaximumPenetration,
                                            std::max( 0.0, -gap ) );

        bool gapConstraintActive = false;
        constraint.targetNormalVelocity = initialNormalVelocity;
        switch( contactGapCorrection )
        {
          case mpm::ContactGapCorrectionOption::Simple:
            gapConstraintActive = true;
            constraint.targetNormalVelocity = 0.0;
            break;
          case mpm::ContactGapCorrectionOption::Implicit:
            gapConstraintActive =
              mpm::projectedGaussSeidelContact::implicitGapConstraintCandidate(
                gap,
                gapActivationTolerance );
            if( gapConstraintActive )
            {
              constraint.targetNormalVelocity = 0.0;
            }
            break;
          case mpm::ContactGapCorrectionOption::Softened:
            gapConstraintActive = gap < gap0;
            if( gap <= 0.0 )
            {
              constraint.targetNormalVelocity = 0.0;
            }
            else if( gapConstraintActive )
            {
              // This target reproduces the legacy softened correction for an
              // isolated closing pair while allowing all pairs to converge
              // against the same node velocity.
              if( initialNormalVelocity < 0.0 )
              {
                real64 scaledNormalVelocity = 0.0;
                if( !mpm::projectedGaussSeidelContact::safeMultiply(
                      initialNormalVelocity,
                      gap,
                      scaledNormalVelocity ) ||
                    !mpm::projectedGaussSeidelContact::safeDivide(
                      scaledNormalVelocity,
                      gap0,
                      constraint.targetNormalVelocity ) )
                {
                  constraint.targetNormalVelocity = 0.0;
                  ++localNumericalGuardActivations;
                }
              }
              else
              {
                constraint.targetNormalVelocity = 0.0;
              }
            }
            break;
          default:
            GEOS_ERROR( "Unknown contact gap correction type specified." );
        }

        real64 signedNormalBiasImpulse = 0.0;
        if( overlapCorrection == mpm::OverlapCorrectionOption::NormalForce )
        {
          real64 cellAreaProduct = 0.0;
          real64 cellVolume = 0.0;
          real64 cellLength = 0.0;
          bool overlapDataAvailable =
            mpm::projectedGaussSeidelContact::safeMultiply(
              hEl[0], hEl[1], cellAreaProduct ) &&
            mpm::projectedGaussSeidelContact::safeMultiply(
              cellAreaProduct, hEl[2], cellVolume );
          for( localIndex component = 0;
               component < 3 && overlapDataAvailable;
               ++component )
          {
            real64 lengthContribution = 0.0;
            overlapDataAvailable =
              mpm::projectedGaussSeidelContact::safeMultiply(
                std::abs( constraint.normal[component] ),
                hEl[component],
                lengthContribution ) &&
              mpm::projectedGaussSeidelContact::safeAdd(
                cellLength,
                lengthContribution,
                cellLength );
          }
          real64 cellArea = 0.0;
          real64 overlapNumerator = 0.0;
          real64 overlapLength = 0.0;
          real64 volumeSum = 0.0;
          overlapDataAvailable = overlapDataAvailable &&
            mpm::projectedGaussSeidelContact::safeDivide(
              cellVolume, cellLength, cellArea ) &&
            mpm::projectedGaussSeidelContact::safeAdd( VA, VB, volumeSum );
          if( overlapDataAvailable )
          {
            real64 scaledVolumeSum = volumeSum;
            if( planeStrain == 1 )
            {
              overlapDataAvailable =
                mpm::projectedGaussSeidelContact::safeMultiply(
                  2.0, volumeSum, scaledVolumeSum );
            }
            overlapDataAvailable = overlapDataAvailable &&
              mpm::projectedGaussSeidelContact::safeSubtract(
                scaledVolumeSum,
                cellVolume,
                overlapNumerator ) &&
              mpm::projectedGaussSeidelContact::safeDivide(
                overlapNumerator,
                cellArea,
                overlapLength );
          }

          real64 lowerLength = 0.0;
          real64 upperLength = 0.0;
          overlapDataAvailable = overlapDataAvailable &&
            mpm::projectedGaussSeidelContact::finiteValue(
              maxParticleVelocitySquared ) &&
            maxParticleVelocitySquared >= 0.0 &&
            mpm::projectedGaussSeidelContact::safeMultiply(
              overlapThreshold1 - 1.0,
              cellLength,
              lowerLength ) &&
            mpm::projectedGaussSeidelContact::safeMultiply(
              overlapThreshold2 - 1.0,
              cellLength,
              upperLength );
          if( overlapDataAvailable &&
              overlapLength > lowerLength && overlapLength < upperLength )
          {
            real64 overlapDenominator = cellVolume;
            if( planeStrain == 1 )
            {
              overlapDataAvailable =
                mpm::projectedGaussSeidelContact::safeMultiply(
                  0.5, cellVolume, overlapDenominator );
            }
            real64 overlap = 0.0;
            real64 thresholdRange = 0.0;
            real64 normalizedOverlap = 0.0;
            overlapDataAvailable = overlapDataAvailable &&
              mpm::projectedGaussSeidelContact::safeDivide(
                volumeSum,
                overlapDenominator,
                overlap ) &&
              mpm::projectedGaussSeidelContact::safeSubtract(
                overlapThreshold2,
                overlapThreshold1,
                thresholdRange ) &&
              mpm::projectedGaussSeidelContact::safeSubtract(
                overlap,
                overlapThreshold1,
                normalizedOverlap ) &&
              mpm::projectedGaussSeidelContact::safeDivide(
                normalizedOverlap,
                thresholdRange,
                normalizedOverlap );
            if( overlapDataAvailable )
            {
              real64 const correctionScale = std::min(
                1.0, std::max( 0.0, normalizedOverlap ) );
              real64 const maxVelocity = std::sqrt(
                maxParticleVelocitySquared );
              real64 massVelocity = 0.0;
              real64 maxGapImpulseMagnitude = 0.0;
              real64 overlapMass = 0.0;
              real64 overlapImpulseRate = 0.0;
              real64 kinematicGapImpulse = 0.0;
              real64 legacyGapImpulse = 0.0;
              overlapDataAvailable =
                mpm::projectedGaussSeidelContact::safeMultiply(
                  std::min( mA, mB ),
                  maxVelocity,
                  massVelocity ) &&
                mpm::projectedGaussSeidelContact::safeMultiply(
                  0.05,
                  massVelocity,
                  maxGapImpulseMagnitude ) &&
                mpm::projectedGaussSeidelContact::safeMultiply(
                  overlapLength,
                  pairEffectiveMass,
                  overlapMass ) &&
                mpm::projectedGaussSeidelContact::safeMultiply(
                  -2.0,
                  overlapMass,
                  overlapImpulseRate ) &&
                mpm::projectedGaussSeidelContact::safeDivide(
                  overlapImpulseRate,
                  dt,
                  kinematicGapImpulse ) &&
                mpm::projectedGaussSeidelContact::safeMultiply(
                  correctionScale,
                  std::max( -maxGapImpulseMagnitude,
                            kinematicGapImpulse ),
                  legacyGapImpulse ) &&
                mpm::projectedGaussSeidelContact::safeSubtract(
                  signedNormalBiasImpulse,
                  legacyGapImpulse,
                  signedNormalBiasImpulse );
            }
          }
          if( !overlapDataAvailable )
          {
            signedNormalBiasImpulse = 0.0;
            ++localNumericalGuardActivations;
          }
        }
        if( rigidBodyPenetrationPenaltyBeta > 0.0 && gap < 0.0 )
        {
          real64 penaltyMass = 0.0;
          real64 penaltyGapImpulse = 0.0;
          real64 penaltyImpulse = 0.0;
          real64 updatedBiasImpulse = 0.0;
          if( mpm::projectedGaussSeidelContact::safeMultiply(
                rigidBodyPenetrationPenaltyBeta,
                pairEffectiveMass,
                penaltyMass ) &&
              mpm::projectedGaussSeidelContact::safeMultiply(
                penaltyMass,
                -gap,
                penaltyGapImpulse ) &&
              mpm::projectedGaussSeidelContact::safeDivide(
                penaltyGapImpulse,
                dt,
                penaltyImpulse ) &&
              mpm::projectedGaussSeidelContact::safeAdd(
                signedNormalBiasImpulse,
                penaltyImpulse,
                updatedBiasImpulse ) )
          {
            signedNormalBiasImpulse = updatedBiasImpulse;
          }
          else
          {
            ++localNumericalGuardActivations;
          }
        }

        if( !isZero(signedNormalBiasImpulse) )
        {
          real64 biasVelocity = 0.0;
          real64 updatedTarget = 0.0;
          if( mpm::projectedGaussSeidelContact::safeDivide(
                signedNormalBiasImpulse,
                pairEffectiveMass,
                biasVelocity ) &&
              mpm::projectedGaussSeidelContact::safeAdd(
                constraint.targetNormalVelocity,
                biasVelocity,
                updatedTarget ) )
          {
            constraint.targetNormalVelocity = updatedTarget;
          }
          else
          {
            signedNormalBiasImpulse = 0.0;
            ++localNumericalGuardActivations;
          }
        }
        constraint.normalBiasImpulse =
          std::max( 0.0, signedNormalBiasImpulse );

        bool const biasConstraintActive = !isZero( signedNormalBiasImpulse );
        bool const pairConstraintActive =
          gapConstraintActive || biasConstraintActive;
        localIndex activeConstraintIndex = -1;
        if( pairConstraintActive )
        {
          activeConstraintIndex =
            static_cast< localIndex >( constraints.size() );
          constraints.emplace_back( constraint );
        }
        if( collectPairDiagnostics )
        {
          PairDiagnostic diagnostic;
          diagnostic.constraint = constraint;
          diagnostic.activeConstraintIndex = activeConstraintIndex;
          diagnostic.gapConstraintActive = gapConstraintActive;
          diagnostic.biasConstraintActive = biasConstraintActive;
          pairDiagnostics.emplace_back( diagnostic );
        }
      }
    }

    integer nodeIterations = 0;
    integer nodeFallbackIterations = 0;
    integer nodeRegularizedSteps = 0;
    integer nodeLineSearchReductions = 0;
    integer nodeNumericalGuardActivations = 0;
    real64 nodeResidual = 0.0;
    bool nodeConverged = true;
    bool nodeUsedNewtonToPGSFallback = false;
    bool nodeUsedSolverRollback = false;
    if( contactSolver == mpm::ContactSolverOption::ProjectedGaussSeidel )
    {
      mpm::ProjectedGaussSeidelContactResult const result =
        mpm::projectedGaussSeidelContact::solve(
          nodalMass,
          solvedVelocity,
          constraints,
          m_contactPGSMaximumIterations,
          m_contactPGSVelocityTolerance,
          m_contactPGSRelaxation );
      nodeIterations = result.iterations;
      nodeResidual = result.residual;
      nodeConverged = result.converged;
      nodeNumericalGuardActivations = result.numericalGuardActivations;
      nodeUsedSolverRollback = result.usedSafeFallback;
    }
    else
    {
      std::vector< mpm::ProjectedGaussSeidelContactConstraint > const
        constraintsBeforeNewton = constraints;
      mpm::NewtonRaphsonContactResult const result =
        mpm::newtonRaphsonContact::solve(
          nodalMass,
          solvedVelocity,
          constraints,
          m_contactNRMaximumIterations,
          m_contactNRVelocityTolerance,
          m_contactNRFiniteDifferenceRelativeStep,
          m_contactNRLineSearchMinimumScale,
          m_contactNRRegularization );
      nodeIterations = result.iterations;
      nodeRegularizedSteps = result.regularizedSteps;
      nodeLineSearchReductions = result.lineSearchReductions;
      nodeResidual = result.residual;
      nodeConverged = result.converged;
      nodeNumericalGuardActivations = result.numericalGuardActivations;
      nodeUsedSolverRollback = result.usedSafeFallback;

      if( !result.converged && !constraints.empty() )
      {
        // Newton can legitimately encounter a singular generalized Jacobian
        // at a redundant multifield node.  Restart from the unmodified trial
        // velocity and use the independently guarded PGS projection rather
        // than accepting a failed or non-finite Newton state.
        solvedVelocity = initialVelocity;
        constraints = constraintsBeforeNewton;
        mpm::ProjectedGaussSeidelContactResult const fallbackResult =
          mpm::projectedGaussSeidelContact::solve(
            nodalMass,
            solvedVelocity,
            constraints,
            m_contactPGSMaximumIterations,
            m_contactPGSVelocityTolerance,
            m_contactPGSRelaxation );
        nodeUsedNewtonToPGSFallback = true;
        nodeFallbackIterations = fallbackResult.iterations;
        nodeResidual = fallbackResult.residual;
        nodeConverged = fallbackResult.converged;
        nodeNumericalGuardActivations +=
          fallbackResult.numericalGuardActivations;
        nodeUsedSolverRollback = nodeUsedSolverRollback ||
                                 fallbackResult.usedSafeFallback;
      }
    }

    localNumericalGuardActivations += nodeNumericalGuardActivations;
    localNewtonToPGSFallbackNodes += nodeUsedNewtonToPGSFallback ? 1 : 0;
    localSolverRollbackNodes += nodeUsedSolverRollback ? 1 : 0;

    if( !constraints.empty() )
    {
      ++localSolvedNodes;
    }
    localMaximumIterations = std::max( localMaximumIterations,
                                       nodeIterations );
    localMaximumRegularizedSteps = std::max( localMaximumRegularizedSteps,
                                             nodeRegularizedSteps );
    localMaximumLineSearchReductions = std::max(
      localMaximumLineSearchReductions,
      nodeLineSearchReductions );
    localMaximumResidual = std::max( localMaximumResidual, nodeResidual );
    if( !nodeConverged )
    {
      ++localNonconvergedNodes;
    }

    bool const recordFailureDiagnostics =
      collectFailureDiagnostics && !nodeConverged;
    bool const reportNodeDiagnostics =
      recordNodeDiagnostics || recordFailureDiagnostics;

    if( reportNodeDiagnostics )
    {
      char const * const nodeDiagnosticName = recordFailureDiagnostics
        ? "CoupledContactFailureNodeDiagnostics"
        : "CoupledContactNodeDiagnostics";
      char const * const pairDiagnosticName = recordFailureDiagnostics
        ? "CoupledContactFailurePairDiagnostics"
        : "CoupledContactPairDiagnostics";
      std::ostringstream nodeReport;
      nodeReport << std::scientific << std::setprecision( 17 )
                 << nodeDiagnosticName
                 << " solver=" << contactSolverName
                 << " nodeGlobalID=" << nodeGlobalID[g]
                 << " nodeLocalIndex=" << g
                 << " ghostRank=" << gridGhostRank[g]
                 << " nodePosition=[" << gridPosition[g][0] << ","
                 << gridPosition[g][1] << "," << gridPosition[g][2] << "]"
                 << " dt=" << dt
                 << " configuredNormalType="
                 << EnumStrings< mpm::ContactNormalTypeOption >::toString(
                      contactNormalType )
                 << " gapCorrection="
                 << EnumStrings< mpm::ContactGapCorrectionOption >::toString(
                      contactGapCorrection )
                 << " multifieldLogisticRegression="
                 << useLogisticRegressionForMultifield
                 << " gapActivationRelativeTolerance="
                 << contactGapActivationRelativeTolerance
                 << " candidateMassFields=" << candidateContactFieldCount
                 << " massFilteredFields=" << massFilteredFieldCount
                 << " contactMassCutoff=" << nodeContactMassCutoff
                 << " activeFields=" << activeContactFieldCount
                 << " candidatePairs=" << pairDiagnostics.size()
                 << " activeConstraints=" << constraints.size()
                 << " iterations=" << nodeIterations
                 << " fallbackIterations=" << nodeFallbackIterations
                 << " velocityResidual=" << nodeResidual
                 << " velocityTolerance="
                 << contactSolverVelocityTolerance
                 << " converged=" << ( nodeConverged ? 1 : 0 )
                 << " regularizedSteps=" << nodeRegularizedSteps
                 << " lineSearchReductions=" << nodeLineSearchReductions
                 << " numericalGuardActivations="
                 << nodeNumericalGuardActivations
                 << " fallback="
                 << ( nodeUsedNewtonToPGSFallback
                      ? "ProjectedGaussSeidel"
                      : ( nodeUsedSolverRollback ? "lastFiniteState" : "none" ) );
      GEOS_LOG_RANK( nodeReport.str() );

      if( recordFailureDiagnostics )
      {
        for( localIndex fieldIndex = 0;
             fieldIndex < numVelocityFields;
             ++fieldIndex )
        {
          bool const candidateField =
            candidateContactField[fieldIndex] != 0;
          bool const activeField = usableContactField[fieldIndex] != 0;
          if( !candidateField )
          {
            continue;
          }

          bool const useMappedSurfacePosition =
            gridSurfaceFieldMass[g][fieldIndex] > nodeContactMassCutoff &&
            useSurfacePositionForContact;
          real64 usedSurfacePosition[3] = {};
          if( useMappedSurfacePosition )
          {
            LvArray::tensorOps::copy< 3 >(
              usedSurfacePosition,
              gridSurfacePosition[g][fieldIndex] );
          }
          else
          {
            LvArray::tensorOps::copy< 3 >(
              usedSurfacePosition,
              gridCenterOfMass[g][fieldIndex] );
          }

          integer const contactGroup = numContactGroups > 0
            ? fieldIndex % numContactGroups
            : fieldIndex;
          integer const damageField = numContactGroups > 0
            ? fieldIndex / numContactGroups
            : 0;
          std::ostringstream fieldReport;
          fieldReport << std::scientific << std::setprecision( 17 )
                      << "CoupledContactFailureFieldDiagnostics"
                      << " solver=" << contactSolverName
                      << " nodeGlobalID=" << nodeGlobalID[g]
                      << " field=" << fieldIndex
                      << " contactActive=" << ( activeField ? 1 : 0 )
                      << " contactMassCutoff=" << nodeContactMassCutoff
                      << " contactGroup=" << contactGroup
                      << " damageField=" << damageField
                      << " mass=" << gridMass[g][fieldIndex]
                      << " materialVolume="
                      << gridMaterialVolume[g][fieldIndex]
                      << " surfaceFieldMass="
                      << gridSurfaceFieldMass[g][fieldIndex]
                      << " surfaceNormalWeight="
                      << gridSurfaceNormalWeights[g][fieldIndex]
                      << " surfaceNormal=["
                      << gridSurfaceNormal[g][fieldIndex][0] << ","
                      << gridSurfaceNormal[g][fieldIndex][1] << ","
                      << gridSurfaceNormal[g][fieldIndex][2] << "]"
                      << " centerOfMass=["
                      << gridCenterOfMass[g][fieldIndex][0] << ","
                      << gridCenterOfMass[g][fieldIndex][1] << ","
                      << gridCenterOfMass[g][fieldIndex][2] << "]"
                      << " mappedSurfacePosition=["
                      << gridSurfacePosition[g][fieldIndex][0] << ","
                      << gridSurfacePosition[g][fieldIndex][1] << ","
                      << gridSurfacePosition[g][fieldIndex][2] << "]"
                      << " usedSurfacePosition=["
                      << usedSurfacePosition[0] << ","
                      << usedSurfacePosition[1] << ","
                      << usedSurfacePosition[2] << "]"
                      << " surfacePositionSource="
                      << ( useMappedSurfacePosition
                           ? "mappedSurface"
                           : "centerOfMass" )
                      << " preVelocity=["
                      << initialVelocity[fieldIndex][0] << ","
                      << initialVelocity[fieldIndex][1] << ","
                      << initialVelocity[fieldIndex][2] << "]"
                      << " postVelocity=["
                      << solvedVelocity[fieldIndex][0] << ","
                      << solvedVelocity[fieldIndex][1] << ","
                      << solvedVelocity[fieldIndex][2] << "]"
                      << " cohesiveFieldFlag="
                      << gridCohesiveFieldFlag[g][fieldIndex]
                      << " damage=" << gridDamage[g][fieldIndex]
                      << " maxDamage=" << gridMaxDamage[g][fieldIndex]
                      << " singleFieldStateFraction="
                      << gridSingleFieldStateFraction[g][fieldIndex]
                      << " rigidBodyColor="
                      << rigidBodyGridFieldColor[g][fieldIndex]
                      << " rigidBodyContactGroup="
                      << rigidBodyGridFieldContactGroup[g][fieldIndex];
          GEOS_LOG_RANK( fieldReport.str() );
        }
      }

      for( std::size_t pairIndex = 0;
           pairIndex < pairDiagnostics.size();
           ++pairIndex )
      {
        PairDiagnostic const & pairDiagnostic = pairDiagnostics[pairIndex];
        bool const activeConstraint =
          pairDiagnostic.activeConstraintIndex >= 0;
        mpm::ProjectedGaussSeidelContactConstraint const & constraint =
          activeConstraint
          ? constraints[pairDiagnostic.activeConstraintIndex]
          : pairDiagnostic.constraint;
        std::array< real64, 3 > const preRelativeVelocity =
          mpm::projectedGaussSeidelContact::relativeVelocity(
            initialVelocity,
            constraint );
        std::array< real64, 3 > const postRelativeVelocity =
          mpm::projectedGaussSeidelContact::relativeVelocity(
            solvedVelocity,
            constraint );
        real64 const preNormalVelocity =
          mpm::projectedGaussSeidelContact::dot(
            preRelativeVelocity,
            constraint.normal );
        real64 const postNormalVelocity =
          mpm::projectedGaussSeidelContact::dot(
            postRelativeVelocity,
            constraint.normal );
        real64 const tangentialImpulseNorm =
          mpm::projectedGaussSeidelContact::norm(
            constraint.accumulatedTangentialImpulse );
        real64 const frictionNormalImpulse = std::max(
          0.0,
          constraint.accumulatedNormalImpulse -
          constraint.normalBiasImpulse );
        real64 const coulombLimit =
          constraint.frictionCoefficient * frictionNormalImpulse;
        real64 const coulombMargin =
          coulombLimit - tangentialImpulseNorm;
        real64 const normalSlack =
          postNormalVelocity - constraint.targetNormalVelocity;

        char const * activation = "inactive";
        if( constraint.bilateral )
        {
          activation = "bilateral";
        }
        else if( pairDiagnostic.gapConstraintActive &&
                 pairDiagnostic.biasConstraintActive )
        {
          activation = "gap+bias";
        }
        else if( pairDiagnostic.gapConstraintActive )
        {
          activation = "gap";
        }
        else if( pairDiagnostic.biasConstraintActive )
        {
          activation = "bias";
        }

        std::ostringstream pairReport;
        pairReport << std::scientific << std::setprecision( 17 )
                   << pairDiagnosticName
                   << " solver=" << contactSolverName
                   << " nodeGlobalID=" << nodeGlobalID[g]
                   << " pairIndex=" << pairIndex
                   << " fieldA=" << constraint.fieldA
                   << " fieldB=" << constraint.fieldB
                   << " active=" << ( activeConstraint ? 1 : 0 )
                   << " constraintIndex="
                   << pairDiagnostic.activeConstraintIndex
                   << " activation=" << activation
                   << " bilateral=" << ( constraint.bilateral ? 1 : 0 )
                   << " hasGap=" << ( constraint.hasGap ? 1 : 0 )
                   << " gap=" << constraint.gap
                   << " gapActivationTolerance="
                   << constraint.gapActivationTolerance
                   << " normal=[" << constraint.normal[0] << ","
                   << constraint.normal[1] << ","
                   << constraint.normal[2] << "]"
                   << " targetNormalVelocity="
                   << constraint.targetNormalVelocity
                   << " preRelativeVelocity=[" << preRelativeVelocity[0]
                   << "," << preRelativeVelocity[1]
                   << "," << preRelativeVelocity[2] << "]"
                   << " postRelativeVelocity=[" << postRelativeVelocity[0]
                   << "," << postRelativeVelocity[1]
                   << "," << postRelativeVelocity[2] << "]"
                   << " preNormalVelocity=" << preNormalVelocity
                   << " postNormalVelocity=" << postNormalVelocity
                   << " normalSlack=" << normalSlack
                   << " normalImpulse="
                   << constraint.accumulatedNormalImpulse
                   << " normalBiasImpulse="
                   << constraint.normalBiasImpulse
                   << " tangentialImpulse=["
                   << constraint.accumulatedTangentialImpulse[0] << ","
                   << constraint.accumulatedTangentialImpulse[1] << ","
                   << constraint.accumulatedTangentialImpulse[2] << "]"
                   << " tangentialImpulseNorm=" << tangentialImpulseNorm
                   << " frictionCoefficient="
                   << constraint.frictionCoefficient
                   << " coulombLimit=" << coulombLimit
                   << " coulombMargin=" << coulombMargin
                   << " impulseAvailable="
                   << ( constraint.bilateral ? 0 : 1 );

        if( recordFailureDiagnostics )
        {
          localIndex const fieldA = constraint.fieldA;
          localIndex const fieldB = constraint.fieldB;
          bool const useMappedSurfacePositionA =
            gridSurfaceFieldMass[g][fieldA] > nodeContactMassCutoff &&
            useSurfacePositionForContact;
          bool const useMappedSurfacePositionB =
            gridSurfaceFieldMass[g][fieldB] > nodeContactMassCutoff &&
            useSurfacePositionForContact;
          real64 const gapScale =
            ( useMappedSurfacePositionA ? 0.0 : 0.5 ) +
            ( useMappedSurfacePositionB ? 0.0 : 0.5 );
          real64 usedSurfacePositionA[3] = {};
          real64 usedSurfacePositionB[3] = {};
          if( useMappedSurfacePositionA )
          {
            LvArray::tensorOps::copy< 3 >(
              usedSurfacePositionA,
              gridSurfacePosition[g][fieldA] );
          }
          else
          {
            LvArray::tensorOps::copy< 3 >(
              usedSurfacePositionA,
              gridCenterOfMass[g][fieldA] );
          }
          if( useMappedSurfacePositionB )
          {
            LvArray::tensorOps::copy< 3 >(
              usedSurfacePositionB,
              gridSurfacePosition[g][fieldB] );
          }
          else
          {
            LvArray::tensorOps::copy< 3 >(
              usedSurfacePositionB,
              gridCenterOfMass[g][fieldB] );
          }

          real64 gap0 = 0.0;
          if( constraint.hasGap )
          {
            gap0 = planeStrain == 1
              ? 1.0 / LvArray::math::sqrt(
                  LvArray::math::pow( constraint.normal[0] / hEl[0], 2 ) +
                  LvArray::math::pow( constraint.normal[1] / hEl[1], 2 ) )
              : 1.0 / LvArray::math::sqrt(
                  LvArray::math::pow( constraint.normal[0] / hEl[0], 2 ) +
                  LvArray::math::pow( constraint.normal[1] / hEl[1], 2 ) +
                  LvArray::math::pow( constraint.normal[2] / hEl[2], 2 ) );
          }
          real64 const fieldNormalDot =
            gridSurfaceNormal[g][fieldA][0] *
              gridSurfaceNormal[g][fieldB][0] +
            gridSurfaceNormal[g][fieldA][1] *
              gridSurfaceNormal[g][fieldB][1] +
            gridSurfaceNormal[g][fieldA][2] *
              gridSurfaceNormal[g][fieldB][2];
          integer const contactGroupA = numContactGroups > 0
            ? fieldA % numContactGroups
            : fieldA;
          integer const contactGroupB = numContactGroups > 0
            ? fieldB % numContactGroups
            : fieldB;
          integer const damageFieldA = numContactGroups > 0
            ? fieldA / numContactGroups
            : 0;
          integer const damageFieldB = numContactGroups > 0
            ? fieldB / numContactGroups
            : 0;
          mpm::ContactNormalTypeOption const failureNormalType =
            mpm::projectedGaussSeidelContact::useMultifieldLogisticRegression(
              useLogisticRegressionForMultifield,
              activeContactFieldCount,
              rigidBodyMode == 1 )
            ? mpm::ContactNormalTypeOption::LogisticRegression
            : contactNormalType;
          mpm::ContactNormalTypeOption const activeFailureNormalType =
            rigidBodyMode == 1 &&
            failureNormalType == mpm::ContactNormalTypeOption::LogisticRegression
            ? mpm::ContactNormalTypeOption::MassWeighted
            : failureNormalType;

          pairReport << " contactGroupA=" << contactGroupA
                     << " contactGroupB=" << contactGroupB
                     << " damageFieldA=" << damageFieldA
                     << " damageFieldB=" << damageFieldB
                     << " normalType="
                     << EnumStrings< mpm::ContactNormalTypeOption >::toString(
                          activeFailureNormalType )
                     << " massA=" << gridMass[g][fieldA]
                     << " massB=" << gridMass[g][fieldB]
                     << " materialVolumeA="
                     << gridMaterialVolume[g][fieldA]
                     << " materialVolumeB="
                     << gridMaterialVolume[g][fieldB]
                     << " surfaceFieldMassA="
                     << gridSurfaceFieldMass[g][fieldA]
                     << " surfaceFieldMassB="
                     << gridSurfaceFieldMass[g][fieldB]
                     << " surfaceNormalA=["
                     << gridSurfaceNormal[g][fieldA][0] << ","
                     << gridSurfaceNormal[g][fieldA][1] << ","
                     << gridSurfaceNormal[g][fieldA][2] << "]"
                     << " surfaceNormalB=["
                     << gridSurfaceNormal[g][fieldB][0] << ","
                     << gridSurfaceNormal[g][fieldB][1] << ","
                     << gridSurfaceNormal[g][fieldB][2] << "]"
                     << " fieldNormalDot=" << fieldNormalDot
                     << " centerOfMassA=["
                     << gridCenterOfMass[g][fieldA][0] << ","
                     << gridCenterOfMass[g][fieldA][1] << ","
                     << gridCenterOfMass[g][fieldA][2] << "]"
                     << " centerOfMassB=["
                     << gridCenterOfMass[g][fieldB][0] << ","
                     << gridCenterOfMass[g][fieldB][1] << ","
                     << gridCenterOfMass[g][fieldB][2] << "]"
                     << " mappedSurfacePositionA=["
                     << gridSurfacePosition[g][fieldA][0] << ","
                     << gridSurfacePosition[g][fieldA][1] << ","
                     << gridSurfacePosition[g][fieldA][2] << "]"
                     << " mappedSurfacePositionB=["
                     << gridSurfacePosition[g][fieldB][0] << ","
                     << gridSurfacePosition[g][fieldB][1] << ","
                     << gridSurfacePosition[g][fieldB][2] << "]"
                     << " usedSurfacePositionA=["
                     << usedSurfacePositionA[0] << ","
                     << usedSurfacePositionA[1] << ","
                     << usedSurfacePositionA[2] << "]"
                     << " usedSurfacePositionB=["
                     << usedSurfacePositionB[0] << ","
                     << usedSurfacePositionB[1] << ","
                     << usedSurfacePositionB[2] << "]"
                     << " surfacePositionSourceA="
                     << ( useMappedSurfacePositionA
                          ? "mappedSurface"
                          : "centerOfMass" )
                     << " surfacePositionSourceB="
                     << ( useMappedSurfacePositionB
                          ? "mappedSurface"
                          : "centerOfMass" )
                     << " gapScale=" << gapScale
                     << " gap0=" << gap0;
        }
        GEOS_LOG_RANK( pairReport.str() );
      }
      if( recordNodeDiagnostics )
      {
        ++localDetailedDiagnosticNodes;
      }
      if( recordFailureDiagnostics )
      {
        ++localFailureDiagnosticNodes;
      }
    }

    bool outputRollback = false;
    for( localIndex fieldIndex = 0; fieldIndex < numVelocityFields; ++fieldIndex )
    {
      if( usableContactField[fieldIndex] != 0 )
      {
        for( localIndex i = 0; i < 3; ++i )
        {
          real64 velocityCorrection = 0.0;
          real64 momentumCorrection = 0.0;
          if( mpm::projectedGaussSeidelContact::safeSubtract(
                solvedVelocity[fieldIndex][i],
                initialVelocity[fieldIndex][i],
                velocityCorrection ) &&
              mpm::projectedGaussSeidelContact::safeMultiply(
                nodalMass[fieldIndex],
                velocityCorrection,
                momentumCorrection ) &&
              mpm::projectedGaussSeidelContact::safeMultiply(
                outputScale,
                momentumCorrection,
                contactOutput[g][fieldIndex][i] ) )
          {
            continue;
          }
          contactOutput[g][fieldIndex][i] = 0.0;
          ++localNumericalGuardActivations;
          outputRollback = true;
        }
      }
    }
    localSolverRollbackNodes += outputRollback ? 1 : 0;
  }

  integer const globalNonconvergedNodes =
    MpiWrapper::sum( localNonconvergedNodes );
  integer const globalSolvedNodes = MpiWrapper::sum( localSolvedNodes );
  integer const globalFailureDiagnosticNodes =
    MpiWrapper::sum( localFailureDiagnosticNodes );
  integer const globalNumericalGuardActivations =
    MpiWrapper::sum( localNumericalGuardActivations );
  integer const globalNumericallySkippedNodes =
    MpiWrapper::sum( localNumericallySkippedNodes );
  integer const globalNumericallySkippedPairs =
    MpiWrapper::sum( localNumericallySkippedPairs );
  integer const globalNewtonToPGSFallbackNodes =
    MpiWrapper::sum( localNewtonToPGSFallbackNodes );
  integer const globalSolverRollbackNodes =
    MpiWrapper::sum( localSolverRollbackNodes );
  integer const globalContactMassFilteredFields =
    MpiWrapper::sum( localContactMassFilteredFields );
  integer const globalContactMassFilteredCandidatePairs =
    MpiWrapper::sum( localContactMassFilteredCandidatePairs );
  integer const globalMaximumIterations =
    MpiWrapper::max( localMaximumIterations );
  integer const globalMaximumRegularizedSteps =
    MpiWrapper::max( localMaximumRegularizedSteps );
  integer const globalMaximumLineSearchReductions =
    MpiWrapper::max( localMaximumLineSearchReductions );
  real64 const globalMaximumResidual =
    MpiWrapper::max( localMaximumResidual );
  real64 const globalMaximumContactMassCutoff =
    MpiWrapper::max( localMaximumContactMassCutoff );
  GEOS_LOG_RANK_IF(
    contactSolverFailureDiagnostics != 0 &&
    localNonconvergedNodes > localFailureDiagnosticNodes,
    GEOS_FMT( "CoupledContactFailureDiagnosticsTruncated solver={} "
              "nonconvergedNodes={} reportedNodes={} maximumReportedNodes={}.",
              contactSolverName,
              localNonconvergedNodes,
              localFailureDiagnosticNodes,
              contactSolverFailureDiagnosticMaxNodes ) );
  GEOS_LOG_RANK_0_IF(
    ( contactSolverDiagnostics != 0 ||
    ( contactSolverFailureDiagnostics != 0 &&
      globalNonconvergedNodes != 0 ) ||
    globalNumericalGuardActivations != 0 ||
    globalNewtonToPGSFallbackNodes != 0 ||
    globalSolverRollbackNodes != 0 ||
    globalContactMassFilteredFields != 0 ),
    GEOS_FMT( "CoupledContactSolverDiagnostics solver={} solvedNodes={} "
              "nonconvergedNodes={} maximumNodeIterations={} "
              "maximumVelocityResidual={} velocityTolerance={} "
              "maximumRegularizedSteps={} maximumLineSearchReductions={} "
              "failureDiagnosticNodes={} numericalGuardActivations={} "
              "numericallySkippedNodes={} numericallySkippedPairs={} "
              "newtonToPGSFallbackNodes={} solverRollbackNodes={}.",
              contactSolverName,
              globalSolvedNodes,
              globalNonconvergedNodes,
              globalMaximumIterations,
              globalMaximumResidual,
              contactSolverVelocityTolerance,
              globalMaximumRegularizedSteps,
              globalMaximumLineSearchReductions,
              globalFailureDiagnosticNodes,
              globalNumericalGuardActivations,
              globalNumericallySkippedNodes,
              globalNumericallySkippedPairs,
              globalNewtonToPGSFallbackNodes,
              globalSolverRollbackNodes,
              globalContactMassFilteredFields,
              globalContactMassFilteredCandidatePairs,
              globalMaximumContactMassCutoff ) );
  GEOS_ERROR_IF( contactSolverRequireConvergence != 0 &&
                 globalNonconvergedNodes != 0,
                 GEOS_FMT( "{} contact failed to converge at {} grid nodes "
                           "within {} iterations; maximum projected velocity residual was {}.",
                           contactSolverName,
                           globalNonconvergedNodes,
                           contactSolverMaximumIterations,
                           globalMaximumResidual ) );
  GEOS_LOG_RANK_0_IF( contactSolverRequireConvergence == 0 &&
                      globalNonconvergedNodes != 0,
                      GEOS_FMT( "Warning: {} contact did not converge at {} grid nodes; "
                                "maximum projected velocity residual was {}.",
                                contactSolverName,
                                globalNonconvergedNodes,
                                globalMaximumResidual ) );

  if( rigidBodyMode == 1 )
  {
    real64 const globalMaximumPenetration =
      MpiWrapper::max( localMaximumPenetration );
    m_rigidBodyObservedMaxPenetration = std::max(
      m_rigidBodyObservedMaxPenetration,
      globalMaximumPenetration );
  }
}

} // namespace geos
