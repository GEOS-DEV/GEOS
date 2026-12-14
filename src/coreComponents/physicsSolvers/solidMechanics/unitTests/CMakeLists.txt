# SPDX-License-Identifier: LGPL-2.1-only
#
# Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
# Copyright (c) 2018-2024 TotalEnergies
# Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
# Copyright (c) 2023-2024 Chevron
# Copyright (c) 2019-     GEOS/GEOSX Contributors
# All rights reserved
#
# See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.

set( solidMechanicsMPM_tests
     testMPMThermal.cpp
     testMPMTimeScaling.cpp
     testMPMThermomechanics.cpp
     testProjectedGaussSeidelContact.cpp
     testCohesiveZoneMultipleFields.cpp
     testMPMLBarNumericsStandalone.cpp )

set( dependencyList gtest solidMechanicsSolvers ${parallelDeps} )

foreach( test ${solidMechanicsMPM_tests} )
  get_filename_component( test_name ${test} NAME_WE )
  blt_add_executable( NAME ${test_name}
                      SOURCES ${test}
                      OUTPUT_DIR ${TEST_OUTPUT_DIRECTORY}
                      DEPENDS_ON ${dependencyList} )

  geos_add_test( NAME ${test_name}
                 COMMAND ${test_name} )
endforeach()

# Each MPM fast regression is an independently selectable, <1-second CTest.
# The case IDs are also consumed by mpm_fast_regression.py, which compiles
# this production-header test executable without BLT/GEOS for local checking.
blt_add_executable( NAME testMPMFastKernels
                    SOURCES testMPMFastKernels.cpp
                    OUTPUT_DIR ${TEST_OUTPUT_DIRECTORY}
                    DEPENDS_ON solidMechanicsSolvers ${parallelDeps}
                    FOLDER UnitTests )

file( STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/mpm_fast_cases.txt" mpm_fast_case_ids )
foreach( mpm_case IN LISTS mpm_fast_case_ids )
  if( mpm_case STREQUAL "" OR mpm_case MATCHES "^#" )
    continue()
  endif()
  geos_add_test( NAME ${mpm_case}
                 EXECUTABLE testMPMFastKernels
                 COMMAND testMPMFastKernels ${mpm_case} )
  set_tests_properties( ${mpm_case} PROPERTIES LABELS "mpm;mpm-fast;kernel" )
endforeach()

# Reuse the existing production PGS/Newton/CZ gtests, but expose individual
# constraints to CTest so a regression identifies the failing contact mechanism.
# Their full executables remain registered above for exhaustive checks.
function( mpm_register_contact_case case_id gtest_filter )
  geos_add_test( NAME ${case_id}
                 EXECUTABLE testProjectedGaussSeidelContact
                 COMMAND testProjectedGaussSeidelContact "--gtest_filter=${gtest_filter}" )
  set_tests_properties( ${case_id} PROPERTIES LABELS "mpm;mpm-fast;contact" )
endfunction()
mpm_register_contact_case( MPM-CONT-pgs_three_constraint
  ProjectedGaussSeidelContact.CoupledThreeFieldNodeConvergesSimultaneously )
mpm_register_contact_case( MPM-CONT-newton_constraint
  NewtonRaphsonContact.RedundantThreeFieldConstraintsConverge )
mpm_register_contact_case( MPM-CONT-pgs_pairwise_impulse
  ProjectedGaussSeidelContact.IsolatedFrictionlessPairMatchesImpulseProjection )
mpm_register_contact_case( MPM-CONT-friction_projection
  ProjectedGaussSeidelContact.CoulombProjectionLimitsTangentialImpulse )
mpm_register_contact_case( MPM-CONT-contact_separating
  ProjectedGaussSeidelContact.SeparatingTouchingPairIsNonadhesiveForBothSolvers )
mpm_register_contact_case( MPM-CONT-three_field_corner
  ProjectedGaussSeidelContact.IndependentCornerNormalsRemainSharp )
mpm_register_contact_case( MPM-CONT-newton_friction
  NewtonRaphsonContact.CoupledCoulombConstraintsShareAField )
mpm_register_contact_case( MPM-NEG-contact_nonfinite
  NewtonRaphsonContact.NonfiniteNormalIsRejectedAndVelocityIsRolledBack )

geos_add_test( NAME MPM-CZ-multifield_accumulation
               EXECUTABLE testCohesiveZoneMultipleFields
               COMMAND testCohesiveZoneMultipleFields
                 --gtest_filter=CohesiveZoneStateUpdateKernel.AccumulatesThreeFieldPairsIntoSharedSlots )
set_tests_properties( MPM-CZ-multifield_accumulation PROPERTIES LABELS "mpm;mpm-fast;cohesive" )
