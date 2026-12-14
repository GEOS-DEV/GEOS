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
#
#--------------------------------------------------------------------------------------------------

#[[
Package: solidMechanicsSolvers

Contains:
#]]

if( NOT GEOS_ENABLE_SOLIDMECHANICS_MPM AND NOT GEOS_ENABLE_SOLIDMECHANICS_FEM )
  message( FATAL_ERROR "GEOS_ENABLE_SOLIDMECHANICS requires at least one of GEOS_ENABLE_SOLIDMECHANICS_MPM or GEOS_ENABLE_SOLIDMECHANICS_FEM" )
endif()

# SolidMechanicsFields is shared by MPM and FEM. State reset and statistics
# currently depend on SolidMechanicsLagrangianFEM and are added with FEM below.
set( solidMechanicsSolvers_headers
     SolidMechanicsFields.hpp )

set( solidMechanicsSolvers_sources )

if( GEOS_ENABLE_SOLIDMECHANICS_MPM )
  list( APPEND solidMechanicsSolvers_headers
        SolidMechanicsMPM.hpp
        MPMThermalSettings.hpp
        MPMTimeScaling.hpp
        MPMThermalNumerics.hpp
        MPMLBarNumerics.hpp
        MPMMappingKernels.hpp
        MPMGeometryMeasures.hpp
        MPMAxisymmetricSurfaces.hpp
        MPMDamageGradient.hpp
        MPMSurfaceDetection.hpp
        MPMSolverFields.hpp
        kernels/ExplicitMPM.hpp )

  list( APPEND solidMechanicsSolvers_sources
        SolidMechanicsMPM.cpp
        SolidMechanicsMPMRigidBody.cpp
        SolidMechanicsMPMCoupledContact.cpp
        SolidMechanicsMPMThermal.cpp
        SolidMechanicsMPMThermomechanics.cpp
        MPMThermalSettings.cpp )
endif()

if( GEOS_ENABLE_SOLIDMECHANICS_FEM )
  list( APPEND solidMechanicsSolvers_headers
        SolidMechanicsLagrangianFEM.hpp
        SolidMechanicsStateReset.hpp
        SolidMechanicsStatistics.hpp
        kernels/SolidMechanicsLagrangianFEMKernels.hpp
        kernels/ExplicitFiniteStrain.hpp
        kernels/ExplicitFiniteStrain_impl.hpp
        kernels/ExplicitSmallStrain.hpp
        kernels/ExplicitSmallStrain_impl.hpp
        kernels/FixedStressThermoPoromechanics.hpp
        kernels/FixedStressThermoPoromechanics_impl.hpp
        kernels/ImplicitSmallStrainNewmark.hpp
        kernels/ImplicitSmallStrainNewmark_impl.hpp
        kernels/ImplicitSmallStrainQuasiStatic.hpp
        kernels/ImplicitSmallStrainQuasiStatic_impl.hpp )

  list( APPEND solidMechanicsSolvers_sources
        SolidMechanicsLagrangianFEM.cpp
        SolidMechanicsStateReset.cpp
        SolidMechanicsStatistics.cpp )
endif()

if( GEOS_ENABLE_CONTACT )
  if( NOT GEOS_ENABLE_SOLIDMECHANICS_FEM )
    message( FATAL_ERROR "GEOS_ENABLE_CONTACT requires GEOS_ENABLE_SOLIDMECHANICS_FEM=ON" )
  endif()

  list( APPEND solidMechanicsSolvers_headers
        contact/ContactSolverBase.hpp
        contact/FractureState.hpp
        contact/ContactFields.hpp
        contact/SolidMechanicsEmbeddedFractures.hpp
        contact/SolidMechanicsLagrangeContact.hpp
        contact/SolidMechanicsLagrangeContactBubbleStab.hpp
        contact/SolidMechanicsAugmentedLagrangianContact.hpp
        contact/kernels/SolidMechanicsConformingContactKernelsBase.hpp
        contact/kernels/SolidMechanicsDisplacementJumpUpdateKernels.hpp
        contact/kernels/SolidMechanicsEFEMKernelsBase.hpp
        contact/kernels/SolidMechanicsEFEMKernels.hpp
        contact/kernels/SolidMechanicsEFEMStaticCondensationKernels.hpp
        contact/kernels/SolidMechanicsEFEMKernelsHelper.hpp
        contact/kernels/SolidMechanicsALMKernelsBase.hpp
        contact/kernels/SolidMechanicsALMKernels.hpp
        contact/kernels/SolidMechanicsConformingContactKernelsHelper.hpp
        contact/kernels/SolidMechanicsContactFaceBubbleKernels.hpp
        contact/kernels/SolidMechanicsLagrangeContactKernels.hpp
        contact/LogLevelsInfo.hpp )

  list( APPEND solidMechanicsSolvers_sources
        contact/ContactSolverBase.cpp
        contact/SolidMechanicsEmbeddedFractures.cpp
        contact/SolidMechanicsLagrangeContact.cpp
        contact/SolidMechanicsLagrangeContactBubbleStab.cpp
        contact/SolidMechanicsAugmentedLagrangianContact.cpp )
endif()

set( dependencyList ${parallelDeps} physicsSolversBase )

geos_decorate_link_dependencies( LIST decoratedDependencies DEPENDENCIES ${dependencyList} )

if( GEOS_ENABLE_SOLIDMECHANICS_FEM )
  file( READ "${CMAKE_CURRENT_LIST_DIR}/kernelSpecs.json" kernelSpecs )
  set( kernelTemplateFileList
       kernels/SolidMechanicsKernels.cpp.template
       kernels/SolidMechanicsFixedStressThermoPoromechanicsKernels.cpp.template )

  foreach( kernelTemplateFile ${kernelTemplateFileList} )
    get_filename_component( jsonKey ${kernelTemplateFile} NAME_WE )
    generateKernels( TEMPLATE ${kernelTemplateFile}
                     JSON kernelSpecs
                     KEY ${jsonKey}
                     HEADERS headerFiles
                     SOURCES sourceFiles )

    list( APPEND solidMechanicsSolvers_headers ${headerFiles} )
    list( APPEND solidMechanicsSolvers_sources ${sourceFiles} )
  endforeach()
endif()

blt_add_library( NAME       solidMechanicsSolvers
                 SOURCES    ${solidMechanicsSolvers_sources}
                 HEADERS    ${solidMechanicsSolvers_headers}
                 DEPENDS_ON ${decoratedDependencies} ${externalComponentDeps}
                 OBJECT     ${GEOS_BUILD_OBJ_LIBS}
                 SHARED     ${GEOS_BUILD_SHARED_LIBS}
               )

target_include_directories( solidMechanicsSolvers PUBLIC ${CMAKE_SOURCE_DIR}/coreComponents )

install( TARGETS solidMechanicsSolvers LIBRARY DESTINATION ${CMAKE_INSTALL_PREFIX}/lib )

if( externalComponentDeps )
  target_include_directories( solidMechanicsSolvers PUBLIC ${CMAKE_SOURCE_DIR}/externalComponents )
endif()

# Keep the MPM-specific unit tests discoverable through the standard GEOS
# CMake/CTest build. These tests previously had a CMakeLists file but no
# add_subdirectory call, so none of them were actually registered.
if( GEOS_ENABLE_TESTS AND GEOS_ENABLE_SOLIDMECHANICS_MPM )
  add_subdirectory( unitTests )
endif()
