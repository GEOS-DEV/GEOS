/*
 * ------------------------------------------------------------------------------------------------------------
 * SPDX-License-Identifier: LGPL-2.1-only
 *
 * Copyright (c) 2016-2024 Lawrence Livermore National Security LLC
 * Copyright (c) 2018-2024 TotalEnergies
 * Copyright (c) 2018-2024 The Board of Trustees of the Leland Stanford Junior University
 * Copyright (c) 2023-2024 Chevron
 * Copyright (c) 2019-     GEOS/GEOS Contributors
 * All rights reserved
 *
 * See top level LICENSE, COPYRIGHT, CONTRIBUTORS, NOTICE, and ACKNOWLEDGEMENTS files for details.
 * ------------------------------------------------------------------------------------------------------------
 */

/**
 * @file HydrofractureSolver.cpp
 */

#include "HydrofractureSolver.hpp"

#include "constitutive/contact/HydraulicApertureRelationSelector.hpp"
#include "constitutive/fluid/singlefluid/SingleFluidBase.hpp"
#include "constitutive/fluid/singlefluid/SingleFluidFields.hpp"
#include "constitutive/fluid/singlefluid/ThermalCompressibleSinglePhaseFluid.hpp"
#include "constitutive/solid/ElasticIsotropic.hpp"
#include "constitutive/solid/SolidFields.hpp"
#include "physicsSolvers/multiphysics/HydrofractureSolverKernels.hpp"
#include "linearAlgebra/utilities/SparsityPatternUtilities.hpp"
#include "physicsSolvers/solidMechanics/SolidMechanicsFields.hpp"
#include "physicsSolvers/multiphysics/SinglePhasePoromechanics.hpp"
#include "physicsSolvers/fluidFlow/SinglePhaseBase.hpp"
#include "physicsSolvers/LogLevelsInfo.hpp"
#include "mesh/MeshFields.hpp"
#include "finiteVolume/FluxApproximationBase.hpp"
#include "physicsSolvers/solidMechanics/contact/ContactFields.hpp"

namespace geos
{

using namespace constitutive;
using namespace dataRepository;
using namespace fields;

template< typename POROMECHANICS_SOLVER >
HydrofractureSolver< POROMECHANICS_SOLVER >::HydrofractureSolver( const string & name,
                                                                  Group * const parent )
  : Base( name, parent ),
  m_surfaceGeneratorName(),
  m_surfaceGenerator( nullptr ),
  m_maxNumResolves( 10 ),
  m_isMatrixPoroelastic(),
  m_newFractureInitializationType()
{
  registerWrapper( viewKeyStruct::surfaceGeneratorNameString(), &m_surfaceGeneratorName ).
    setRTTypeName( rtTypes::CustomTypes::groupNameRef ).
    setInputFlag( InputFlags::REQUIRED ).
    setDescription( "Name of the surface generator to use in the hydrofracture solver" );

  registerWrapper( viewKeyStruct::maxNumResolvesString(), &m_maxNumResolves ).
    setApplyDefaultValue( 10 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Value to indicate how many resolves may be executed to perform surface generation after the execution of flow and mechanics solver. " );

  registerWrapper( viewKeyStruct::isMatrixPoroelasticString(), &m_isMatrixPoroelastic ).
    setApplyDefaultValue( 0 ).
    setInputFlag( InputFlags::OPTIONAL );

  /// GEOS mainly initializes pressure in the new fracture elements.
  registerWrapper( viewKeyStruct::newFractureInitializationTypeString(), &m_newFractureInitializationType ).
    setInputFlag( InputFlags::OPTIONAL ).
    setApplyDefaultValue( InitializationType::Pressure ).
    setDescription( "Type of new fracture element initialization. Can be Pressure or Displacement. " );

  registerWrapper( viewKeyStruct::useQuasiNewtonString(), &m_useQuasiNewton ).
    setApplyDefaultValue( 0 ).
    setInputFlag( InputFlags::OPTIONAL );

  registerWrapper( viewKeyStruct::isLaggingFractureStencilWeightsUpdateString(), &m_isLaggingFractureStencilWeightsUpdate ).
    setApplyDefaultValue( 0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Flag to determine whether or not to apply lagging update for the fracture stencil weights. " );

  registerWrapper( viewKeyStruct::leakoffConstString(), &m_leakoffCoefficient ).
    setApplyDefaultValue( -1.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Carter's leakoff coefficient (2*delta_p*(k*phi*Ct/mu/pi)^0.5)." );

  registerWrapper( viewKeyStruct::matrixTemperatureString(), &m_matrixTemperature ).
    setApplyDefaultValue( -1.0 ).
    setInputFlag( InputFlags::OPTIONAL ).
    setDescription( "Constant matrix temperature. Required for a thermal simulation with a matrix that is "
                    "not poroelastic: the matrix then carries no temperature degree of freedom, and this "
                    "value is the reference the fracture thermal stress is computed from." );

  Base::template addLogLevel< logInfo::SurfaceGenerator >();

  m_numResolves[0] = 0;
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::setMGRStrategy()
{
  LinearSolverParameters & linearSolverParameters = this->m_linearSolverParameters.get();

  if( linearSolverParameters.preconditionerType != LinearSolverParameters::PreconditionerType::mgr )
    return;

  // the hydrofracture strategy assumes 4 dof labels (ux, uy, uz, p); thermal adds a 5th (T)
  GEOS_ERROR_IF( this->m_isThermal,
                 GEOS_FMT( "{}: MGR strategy is not implemented for thermal hydrofracture, use a direct solver",
                           this->getName() ) );

  linearSolverParameters.mgr.separateComponents = true;
  linearSolverParameters.dofsPerNode = 3;

  // This may need to be different depending on whether poroelasticity is on or not.
  linearSolverParameters.mgr.strategy = LinearSolverParameters::MGR::StrategyType::hydrofracture;
  GEOS_LOG_LEVEL_RANK_0( logInfo::LinearSolver,
                         GEOS_FMT( "{}: MGR strategy set to {}", this->getName(),
                                   EnumStrings< LinearSolverParameters::MGR::StrategyType >::toString( linearSolverParameters.mgr.strategy )));
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::registerDataOnMesh( dataRepository::Group & meshBodies )
{
  Base::registerDataOnMesh( meshBodies );

  forDiscretizationOnMeshTargets( meshBodies, [&]( string const,
                                                   MeshLevel & mesh,
                                                   string_array const & )
  {
    ElementRegionManager & elemManager = mesh.getElemManager();

    elemManager.forElementSubRegions< FaceElementSubRegion >( [&]( FaceElementSubRegion & subRegion )
    {
      subRegion.registerField< fields::contact::fractureState >( this->getName());
      subRegion.registerField< fields::contact::oldFractureState >( this->getName());
    } );
  } );

#ifdef GEOS_USE_SEPARATION_COEFFICIENT
  meshBodies.forSubGroups< MeshBody >( [&] ( MeshBody & meshBody )
  {
    MeshLevel & meshLevel = *meshBody.getBaseDiscretization();

    ElementRegionManager & elemManager = meshLevel.getElemManager();
    elemManager.forElementRegions< SurfaceElementRegion >( [&] ( SurfaceElementRegion * const region )
    {
      region->forElementSubRegions< FaceElementSubRegion >( [&]( FaceElementSubRegion * const subRegion )
      {
        subRegion->registerWrapper< array1d< real64 > >( viewKeyStruct::separationCoeff0String() ).
          setRestartFlags( RestartFlags::NO_WRITE );
        subRegion->registerWrapper< array1d< real64 > >( viewKeyStruct::apertureAtFailureString() ).
          setApplyDefaultValue( -1.0 ).
          setPlotLevel( PlotLevel::LEVEL_0 );

        subRegion->registerWrapper< array1d< real64 > >( FaceElementSubRegion::viewKeyStruct::dSeparationCoeffdAperString() ).
          setRestartFlags( RestartFlags::NO_WRITE );
      } );
    } );
  } );
#endif

  forDiscretizationOnMeshTargets( meshBodies, [&] ( string const &,
                                                    MeshLevel & mesh,
                                                    string_array const & regionNames )
  {
    ElementRegionManager & elemManager = mesh.getElemManager();
    elemManager.forElementSubRegions< FaceElementSubRegion >( regionNames,
                                                              [&]( localIndex const,
                                                                   ElementSubRegionBase & subRegion )
    {
      subRegion.registerField< fields::flow::fractureCreationTime >( viewKeyStruct::fractureCreationTimeString() ).
        setApplyDefaultValue( 0.0 );
      subRegion.registerField< fields::flow::deferredCarterLeakoff >( this->getName() ).
        setApplyDefaultValue( 0.0 );
    } );
  } );

  if( m_isLaggingFractureStencilWeightsUpdate )
  {
    flowSolver()->enableLaggingFractureStencilWeightsUpdate();
  }

  checkRockOnlyMatrix( meshBodies );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::implicitStepSetup( real64 const & time_n,
                                                                     real64 const & dt,
                                                                     DomainPartition & domain )
{
  Base::implicitStepSetup( time_n, dt, domain );
  updateHydraulicApertureAndFracturePermeability( domain );

  if( m_leakoffCoefficient > 0 )
  {
    // Carter leak-off acts only on the elements open at the start of the step (see assembleFluidLeakSource)
    MeshLevel & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();
    mesh.getElemManager().forElementSubRegions< FaceElementSubRegion >( [&]( FaceElementSubRegion & subRegion )
    {
      arrayView1d< integer const > const fractureState = subRegion.getField< fields::contact::fractureState >();
      arrayView1d< integer > const oldFractureState = subRegion.getField< fields::contact::oldFractureState >();
      oldFractureState.setValues< parallelDevicePolicy<> >( fractureState );
    } );
  }

#ifdef GEOS_USE_SEPARATION_COEFFICIENT
  MeshLevel & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();

  mesh.getElemManager().forElementRegions< SurfaceElementRegion >( [&]( SurfaceElementRegion & faceElemRegion )
  {
    faceElemRegion.forElementSubRegions< FaceElementSubRegion >( [&]( FaceElementSubRegion & subRegion )
    {
      arrayView1d< real64 > const &
      separationCoeff0 = subRegion.getReference< array1d< real64 > >( viewKeyStruct::separationCoeff0String() );
      arrayView1d< real64 const > const &
      separationCoeff = subRegion.getSeparationCoefficient();
      for( localIndex k=0; k<separationCoeff0.size(); ++k )
      {
        separationCoeff0[k] = separationCoeff[k];
      }
    } );
  } );
#endif

}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::checkRockOnlyMatrix( dataRepository::Group & meshBodies )
{
  bool rockOnlyMatrix = true;
  forDiscretizationOnMeshTargets( meshBodies, [&] ( string const &,
                                                    MeshLevel & mesh,
                                                    string_array const & regionNames )
  {
    ElementRegionManager & elemManager = mesh.getElemManager();
    elemManager.forElementSubRegions< CellElementSubRegion >( regionNames,
                                                              [&]( localIndex const,
                                                                   ElementSubRegionBase & )
    {
      rockOnlyMatrix = false;
    } );
  } );
  GEOS_THROW_IF( (!rockOnlyMatrix && m_leakoffCoefficient > 0),
                 "Carter's leak-off model is only compatible with rock-only matrix",
                 InputError );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::postInputInitialization()
{
  Base::postInputInitialization();

  setMGRStrategy();

  static const std::set< integer > binaryOptions = { 0, 1 };
  GEOS_ERROR_IF( binaryOptions.count( m_isMatrixPoroelastic ) == 0,
                 GEOS_FMT( "{} option can be either 0 (false) or 1 (true)",
                           viewKeyStruct::isMatrixPoroelasticString() ) );

  GEOS_ERROR_IF( m_newFractureInitializationType != InitializationType::Pressure && m_newFractureInitializationType != InitializationType::Displacement,
                 GEOS_FMT( "{} option can be either Pressure or Displacement",
                           viewKeyStruct::newFractureInitializationTypeString() ) );

  // without a poroelastic matrix there is no temperature dof in the matrix, so the thermal stress acting
  // on the fracture faces has to be computed from a prescribed matrix temperature
  GEOS_THROW_IF( this->m_isThermal && !m_isMatrixPoroelastic && m_matrixTemperature < 0.0,
                 GEOS_FMT( "{}: {} must be specified for a thermal simulation when {} is 0",
                           this->getName(),
                           viewKeyStruct::matrixTemperatureString(),
                           viewKeyStruct::isMatrixPoroelasticString() ),
                 InputError );

  m_surfaceGenerator = &this->getParent().template getGroup< SurfaceGenerator >( m_surfaceGeneratorName );

  GEOS_LOG_RANK_0_IF( m_useQuasiNewton, GEOS_FMT( "{}: activated Quasi-Newton", this->getName()));
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::initializePostInitialConditionsPreSubGroups()
{
  Base::initializePostInitialConditionsPreSubGroups();

  if( !this->m_isThermal )
  {
    return;
  }

  // Fluid enthalpy excludes referenceInternalEnergy, so fluid entering a fracture element carries that much
  // too little energy per unit mass, which spuriously cools the newly generated fracture elements.
  // For now, require the fluid models to use a negligible referenceInternalEnergy in thermal hydrofracture
  // simulations; the enthalpy calculation will be fixed in a separate PR.
  real64 constexpr maxAllowableReferenceInternalEnergy = 1.0e-3;
  string const referenceInternalEnergyKey = ThermalCompressibleSinglePhaseFluid::viewKeyStruct::referenceInternalEnergyString();

  DomainPartition & domain = this->template getGroupByPath< DomainPartition >( "/Problem/domain" );
  MeshLevel & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();

  mesh.getElemManager().forElementSubRegions< FaceElementSubRegion >( [&]( FaceElementSubRegion & subRegion )
  {
    string const & fluidName = subRegion.getReference< string >( FlowSolverBase::viewKeyStruct::fluidNamesString() );
    SingleFluidBase const & fluid = this->template getConstitutiveModel< SingleFluidBase >( subRegion, fluidName );

    if( !fluid.hasWrapper( referenceInternalEnergyKey ) )
    {
      return;
    }
    real64 const referenceInternalEnergy = fluid.template getReference< real64 >( referenceInternalEnergyKey );

    GEOS_THROW_IF( LvArray::math::abs( referenceInternalEnergy ) > maxAllowableReferenceInternalEnergy,
                   GEOS_FMT( "{}: fluid model {} sets {} to {:g}, which must not exceed {:g} in a thermal "
                             "hydrofracture simulation, otherwise the fluid filling a fracture element cools it.",
                             this->getName(), fluidName, referenceInternalEnergyKey,
                             referenceInternalEnergy, maxAllowableReferenceInternalEnergy ),
                   InputError );
  } );
}

template< typename POROMECHANICS_SOLVER >
real64 HydrofractureSolver< POROMECHANICS_SOLVER >::fullyCoupledSolverStep( real64 const & time_n,
                                                                            real64 const & dt,
                                                                            int const cycleNumber,
                                                                            DomainPartition & domain )
{
  // for initial fracture initialization in case when surface generator was called outside of the solver
  initializeNewFractureFields( time_n, domain );

  real64 dtReturn = dt;

  implicitStepSetup( time_n, dt, domain );

  int const maxIter = m_maxNumResolves + 1;
  m_numResolves[1] = m_numResolves[0];
  int solveIter;
  for( solveIter=0; solveIter<maxIter; ++solveIter )
  {
    GEOS_LOG_RANK_0( GEOS_FMT( "  Fracture propagation iteration {}", solveIter ) );

    int locallyFractured = 0;
    int globallyFractured = 0;

    Timestamp const meshModificationTimestamp = getMeshModificationTimestamp( domain );

    // Only build the sparsity pattern if the mesh has changed
    if( meshModificationTimestamp > getSystemSetupTimestamp() )
    {
      this->setupSystem( domain,
                         m_dofManager,
                         m_localMatrix,
                         m_rhs,
                         m_solution );
      setSystemSetupTimestamp( meshModificationTimestamp );
    }

    // currently the only method is implicit time integration
    dtReturn = nonlinearImplicitStep( time_n, dt, cycleNumber, domain );

    if( !this->m_performStressInitialization && m_surfaceGenerator->solverStep( time_n, dt, cycleNumber, domain ) > 0 )
    {
      locallyFractured = 1;
    }
    globallyFractured = MpiWrapper::allReduce( locallyFractured,
                                               MpiWrapper::Reduction::Max,
                                               MPI_COMM_GEOS );

    if( globallyFractured == 0 )
    {
      break;
    }
    else
    {
      // We initialize the fields for new fracture cells
      initializeNewFractureFields( time_n, domain );

      FieldIdentifiers fieldsToBeSync;

      fieldsToBeSync.addElementFields( { flow::pressure::key(),
                                         flow::pressure_n::key(),
                                         flow::temperature::key(),
                                         flow::temperature_n::key(),
                                         fields::elementAperture::key() },
                                       { m_surfaceGenerator->getFractureRegionName() } );

      fieldsToBeSync.addFields( FieldLocation::Node,
                                { solidMechanics::incrementalDisplacement::key(),
                                  solidMechanics::totalDisplacement::key() } );

      CommunicationTools::getInstance().synchronizeFields( fieldsToBeSync,
                                                           domain.getMeshBody( 0 ).getBaseDiscretization(),
                                                           domain.getNeighbors(),
                                                           false );

      this->updateState( domain );

      GEOS_LOG_LEVEL_RANK_0( logInfo::SolverSteps,
                             "++ Fracture propagation. Re-entering Newton Solve." );
    }
  }

  // final step for completion of timestep. typically secondary variable updates and cleanup.
  implicitStepComplete( time_n, dtReturn, domain );
  m_numResolves[1] = solveIter;

  return dtReturn;
}
template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::updateHydraulicApertureAndFracturePermeability( DomainPartition & domain )
{
  MeshLevel & meshLevel = domain.getMeshBody( 0 ).getBaseDiscretization();
  ElementRegionManager & elemManager = meshLevel.getElemManager();
  NodeManager const & nodeManager = meshLevel.getNodeManager();
  FaceManager & faceManager = meshLevel.getFaceManager();

  solidMechanics::arrayViewConst2dLayoutTotalDisplacement const u =
    nodeManager.getField< solidMechanics::totalDisplacement >();
  arrayView2d< real64 const > const faceNormal = faceManager.faceNormal();
  ArrayOfArraysView< localIndex const > const faceToNodeMap = faceManager.nodeList().toViewConst();

  real64 maxApertureChange( 0.0 );
  real64 maxHydraulicApertureChange( 0.0 );
  real64 minAperture( 1e10 );
  real64 maxAperture( -1e10 );
  real64 minHydraulicAperture( 1e10 );
  real64 maxHydraulicAperture( -1e10 );

  elemManager.forElementSubRegions< FaceElementSubRegion >( [&]( FaceElementSubRegion & subRegion )
  {

    string const & hydraulicApertureRelationName = subRegion.template getReference< string >( viewKeyStruct::hydraulicApertureRelationNameString()  );
    HydraulicApertureBase const & hydraulicApertureModel = this->template getConstitutiveModel< HydraulicApertureBase >( subRegion, hydraulicApertureRelationName );

    arrayView1d< real64 > const aperture = subRegion.getElementAperture();
    arrayView1d< real64 > const hydraulicAperture = subRegion.getField< flow::hydraulicAperture >();
    arrayView1d< real64 const > const volume = subRegion.getElementVolume();
    arrayView1d< real64 > const deltaVolume = subRegion.getField< flow::deltaVolume >();
    arrayView1d< real64 const > const area = subRegion.getElementArea();
    arrayView2d< localIndex const > const elemsToFaces = subRegion.faceList().toViewConst();
    arrayView1d< integer > const fractureState = subRegion.getField< contact::fractureState >();

    string const porousSolidName = subRegion.template getReference< string >( FlowSolverBase::viewKeyStruct::solidNamesString() );
    CoupledSolidBase const & porousSolid = subRegion.template getConstitutiveModel< CoupledSolidBase >( porousSolidName );

#ifdef GEOS_USE_SEPARATION_COEFFICIENT
    arrayView1d< real64 const > const &
    apertureF = subRegion.getReference< array1d< real64 > >( viewKeyStruct::apertureAtFailureString() );

    arrayView1d< real64 > const &
    separationCoeff = subRegion.getSeparationCoefficient();

    arrayView1d< real64 > const &
    dSeparationCoeff_dAper = subRegion.getReference< array1d< real64 > >( FaceElementSubRegion::viewKeyStruct::dSeparationCoeffdAperString() );
    arrayView1d< real64 const > const &
    separationCoeff0 = subRegion.getReference< array1d< real64 > >( viewKeyStruct::separationCoeff0String() );
#endif
    constitutive::ConstitutivePassThru< CompressibleSolidBase >::execute( porousSolid, [&] ( auto & castedPorousSolid )
    {
      typename TYPEOFREF( castedPorousSolid ) ::KernelWrapper porousMaterialWrapper = castedPorousSolid.createKernelUpdates();

      constitutiveUpdatePassThru( hydraulicApertureModel, [&] ( auto & castedHydraulicApertureModel )
      {
        using HydraulicApertureModelType = TYPEOFREF( castedHydraulicApertureModel );
        typename HydraulicApertureModelType::KernelWrapper hydraulicApertureWrapper = castedHydraulicApertureModel.createKernelWrapper();

        auto const statistics = hydrofractureSolverKernels::DeformationUpdateKernel
                                  ::launch< parallelDevicePolicy<> >( subRegion.size(),
                                                                      hydraulicApertureWrapper,
                                                                      porousMaterialWrapper,
                                                                      u,
                                                                      faceNormal,
                                                                      faceToNodeMap,
                                                                      elemsToFaces,
                                                                      area,
                                                                      volume,
                                                                      deltaVolume,
                                                                      aperture,
                                                                      fractureState,
                                                                      hydraulicAperture
#ifdef GEOS_USE_SEPARATION_COEFFICIENT
                                                                      ,
                                                                      apertureF,
                                                                      separationCoeff,
                                                                      dSeparationCoeff_dAper,
                                                                      separationCoeff0
#endif
                                                                      );

        maxApertureChange = std::max( maxApertureChange, std::get< 0 >( statistics ));
        maxHydraulicApertureChange = std::max( maxHydraulicApertureChange, std::get< 1 >( statistics ));
        minAperture = std::min( minAperture, std::get< 2 >( statistics ));
        maxAperture = std::max( maxAperture, std::get< 3 >( statistics ));
        minHydraulicAperture = std::min( minHydraulicAperture, std::get< 4 >( statistics ));
        maxHydraulicAperture = std::max( maxHydraulicAperture, std::get< 5 >( statistics ));

      } );

    } );

//#if defined(USE_CUDA)
//    deltaVolume.move( parallelDeviceMemorySpace );
//    aperture.move( parallelDeviceMemorySpace );
//    hydraulicAperture.move( parallelDeviceMemorySpace );
//#endif
  } );

  maxApertureChange = MpiWrapper::max( maxApertureChange );
  maxHydraulicApertureChange = MpiWrapper::max( maxHydraulicApertureChange );
  minAperture  = MpiWrapper::min( minAperture );
  maxAperture  = MpiWrapper::max( maxAperture );
  minHydraulicAperture  = MpiWrapper::min( minHydraulicAperture );
  maxHydraulicAperture  = MpiWrapper::max( maxHydraulicAperture );

  GEOS_LOG_LEVEL_RANK_0( logInfo::Solution,
                         GEOS_FMT( "        {}: Max aperture change: {} m, max hydraulic aperture change: {} m",
                                   this->getName(),
                                   fmt::format( "{:.{}e}", maxApertureChange, 6 ),
                                   fmt::format( "{:.{}e}", maxHydraulicApertureChange, 6 ) ) );
  GEOS_LOG_LEVEL_RANK_0( logInfo::Solution,
                         GEOS_FMT( "        {}: Min aperture: {} m, max aperture: {} m",
                                   this->getName(),
                                   fmt::format( "{:.{}e}", minAperture, 6 ),
                                   fmt::format( "{:.{}e}", maxAperture, 6 ) ) );
  GEOS_LOG_LEVEL_RANK_0( logInfo::Solution,
                         GEOS_FMT( "        {}: Min hydraulic aperture: {} m, max hydraulic aperture: {} m",
                                   this->getName(),
                                   fmt::format( "{:.{}e}", minHydraulicAperture, 6 ),
                                   fmt::format( "{:.{}e}", maxHydraulicAperture, 6 ) ) );
}
template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::setupCoupling( DomainPartition const & domain,
                                                                 DofManager & dofManager ) const
{
  if( m_isMatrixPoroelastic )
  {
    Base::setupCoupling( domain, dofManager );
  }
  else
  {
    string const solidDiscretizationName = solidMechanicsSolver()->getDiscretizationName();
    string const flowDiscretizationName = flowSolver()->getDiscretizationName();

    // restrict coupling to fracture regions only (as done originally in setupSystem)
    map< std::pair< string, string >, string_array > dispMeshTargets;
    map< std::pair< string, string >, string_array > presMeshTargets;

    forDiscretizationOnMeshTargets( domain.getMeshBodies(),
                                    [&] ( string const & meshBodyName,
                                          MeshLevel const & meshLevel,
                                          string_array const & regionNames )
    {
      string_array regions;
      ElementRegionManager const & elementRegionManager = meshLevel.getElemManager();
      elementRegionManager.forElementRegions< SurfaceElementRegion >( regionNames,
                                                                      [&]( localIndex const,
                                                                           SurfaceElementRegion const & region )
      {
        regions.emplace_back( region.getName() );
      } );

      dispMeshTargets[std::make_pair( meshBodyName, solidDiscretizationName )] = regions;
      presMeshTargets[std::make_pair( meshBodyName, flowDiscretizationName )] = regions;
    } );

    dofManager.addCoupling( solidMechanics::totalDisplacement::key(),
                            SinglePhaseBase::viewKeyStruct::elemDofFieldString(),
                            DofManager::Connector::Elem,
                            dispMeshTargets );
  }
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::setSparsityPattern( DomainPartition & domain,
                                                                      DofManager & dofManager,
                                                                      CRSMatrix< real64, globalIndex > & GEOS_UNUSED_PARAM( localMatrix ),
                                                                      SparsityPattern< globalIndex > & pattern )
{
  SparsityPattern< globalIndex > patternOriginal;
  dofManager.setSparsityPattern( patternOriginal );

  // Get the original row lengths (diagonal blocks only)
  array1d< localIndex > rowLengths( patternOriginal.numRows());
  for( localIndex localRow = 0; localRow < patternOriginal.numRows(); ++localRow )
  {
    rowLengths[localRow] = patternOriginal.numNonZeros( localRow );
  }

  // Add the number of nonzeros induced by coupling
  addFluxApertureCouplingNNZ( domain, dofManager, rowLengths.toView());

  // Create a new pattern with enough capacity for coupled matrix
  pattern.resizeFromRowCapacities< parallelHostPolicy >( patternOriginal.numRows(),
                                                         patternOriginal.numColumns(),
                                                         rowLengths.data());

  // Copy the original nonzeros
  appendSparsityPattern( pattern, patternOriginal );

  // Add the nonzeros from coupling
  addFluxApertureCouplingSparsityPattern( domain, dofManager, pattern.toView());

  setUpDflux_dApertureMatrix( domain );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::addFluxApertureCouplingNNZ( DomainPartition & domain,
                                                                              DofManager & dofManager,
                                                                              arrayView1d< localIndex > const & rowLengths ) const
{
  GEOS_MARK_FUNCTION;

  MeshLevel & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();

  ElementRegionManager const & elemManager = mesh.getElemManager();

  string const presDofKey = dofManager.getKey( SinglePhaseBase::viewKeyStruct::elemDofFieldString() );

  globalIndex const rankOffset = dofManager.rankOffset();

  // number of flow dofs per fracture element: 1 (pressure) or 2 (pressure, temperature) if thermal
  integer const numFlowDof = flowSolver()->numberOfDofsPerCell();

  NumericalMethodsManager const & numericalMethodManager = domain.getNumericalMethodManager();
  FiniteVolumeManager const & fvManager = numericalMethodManager.getFiniteVolumeManager();
  FluxApproximationBase const & fluxApprox = fvManager.getFluxApproximation( flowSolver()->getDiscretizationName() );

  fluxApprox.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
  {
    for( localIndex iconn=0; iconn<stencil.size(); ++iconn )
    {
      localIndex const numFluxElems = stencil.stencilSize( iconn );
      typename SurfaceElementStencil::IndexContainerViewConstType const & seri = stencil.getElementRegionIndices();
      typename SurfaceElementStencil::IndexContainerViewConstType const & sesri = stencil.getElementSubRegionIndices();
      typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();

      FaceElementSubRegion const & elementSubRegion =
        elemManager.getRegion( seri[iconn][0] ).getSubRegion< FaceElementSubRegion >( sesri[iconn][0] );

      ArrayOfArraysView< localIndex const > const elemsToNodes = elementSubRegion.nodeList().toViewConst();

      arrayView1d< globalIndex const > const faceElementDofNumber =
        elementSubRegion.getReference< array1d< globalIndex > >( presDofKey );

      for( localIndex k0=0; k0<numFluxElems; ++k0 )
      {
        globalIndex const activeFlowDOF = faceElementDofNumber[sei[iconn][k0]];

        for( integer idof=0; idof<numFlowDof; ++idof )
        {
          globalIndex const rowNumber = activeFlowDOF + idof - rankOffset;

          if( rowNumber >= 0 && rowNumber < rowLengths.size() )
          {
            for( localIndex k1=0; k1<numFluxElems; ++k1 )
            {
              // The coupling with the nodal displacements of the cell itself has already been added by the dofManager
              // so we only add the coupling with the nodal displacements of the neighbours.
              if( k1 != k0 )
              {
                localIndex const numNodesPerElement = elemsToNodes[sei[iconn][k1]].size();
                rowLengths[rowNumber] += 3*numNodesPerElement;
              }
            }
          }
        }
      }
    }
  } );

}
template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::addFluxApertureCouplingSparsityPattern( DomainPartition & domain,
                                                                                          DofManager & dofManager,
                                                                                          SparsityPatternView< globalIndex > const & pattern ) const
{
  GEOS_MARK_FUNCTION;

  MeshLevel & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();

  NodeManager const & nodeManager = mesh.getNodeManager();
  ElementRegionManager const & elemManager = mesh.getElemManager();

  string const presDofKey = dofManager.getKey( SinglePhaseBase::viewKeyStruct::elemDofFieldString() );
  string const dispDofKey = dofManager.getKey( solidMechanics::totalDisplacement::key() );

  globalIndex const rankOffset = dofManager.rankOffset();

  arrayView1d< globalIndex const > const & dispDofNumber = nodeManager.getReference< globalIndex_array >( dispDofKey );

  // number of flow dofs per fracture element: must stay in lockstep with addFluxApertureCouplingNNZ
  integer const numFlowDof = flowSolver()->numberOfDofsPerCell();

  NumericalMethodsManager const & numericalMethodManager = domain.getNumericalMethodManager();
  FiniteVolumeManager const & fvManager = numericalMethodManager.getFiniteVolumeManager();
  FluxApproximationBase const & fluxApprox = fvManager.getFluxApproximation( flowSolver()->getDiscretizationName() );

  fluxApprox.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
  {
    for( localIndex iconn=0; iconn<stencil.size(); ++iconn )
    {
      localIndex const numFluxElems = stencil.stencilSize( iconn );
      typename SurfaceElementStencil::IndexContainerViewConstType const & seri = stencil.getElementRegionIndices();
      typename SurfaceElementStencil::IndexContainerViewConstType const & sesri = stencil.getElementSubRegionIndices();
      typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();

      FaceElementSubRegion const & elementSubRegion =
        elemManager.getRegion( seri[iconn][0] ).getSubRegion< FaceElementSubRegion >( sesri[iconn][0] );

      ArrayOfArraysView< localIndex const > const elemsToNodes = elementSubRegion.nodeList().toViewConst();

      arrayView1d< globalIndex const > const faceElementDofNumber =
        elementSubRegion.getReference< array1d< globalIndex > >( presDofKey );

      for( localIndex k0=0; k0<numFluxElems; ++k0 )
      {
        globalIndex const activeFlowDOF = faceElementDofNumber[sei[iconn][k0]];

        for( integer idof=0; idof<numFlowDof; ++idof )
        {
          globalIndex const rowIndex = activeFlowDOF + idof - rankOffset;

          if( rowIndex >= 0 && rowIndex < pattern.numRows() )
          {
            for( localIndex k1=0; k1<numFluxElems; ++k1 )
            {
              // The coupling with the nodal displacements of the cell itself has already been added by the dofManager
              // so we only add the coupling with the nodal displacements of the neighbours.
              if( k1 != k0 )
              {
                localIndex const numNodesPerElement = elemsToNodes[sei[iconn][k1]].size();

                for( localIndex a=0; a<numNodesPerElement; ++a )
                {
                  for( int d=0; d<3; ++d )
                  {
                    globalIndex const colIndex = dispDofNumber[elemsToNodes[sei[iconn][k1]][a]] + d;
                    pattern.insertNonZero( rowIndex, colIndex );
                  }
                }
              }
            }
          }
        }
      }
    }
  } );
}
template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::assembleSystem( real64 const time,
                                                                  real64 const dt,
                                                                  DomainPartition & domain,
                                                                  DofManager const & dofManager,
                                                                  CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                                  arrayView1d< real64 > const & localRhs )
{
  GEOS_MARK_FUNCTION;

  if( m_isMatrixPoroelastic )
  {
    assembleElementBasedTerms( time,
                               dt,
                               domain,
                               dofManager,
                               localMatrix,
                               localRhs );


    forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&]( string const &,
                                                                 MeshLevel & mesh,
                                                                 string_array const & regionNames )
    {
      mesh.getElemManager().forElementSubRegions< SurfaceElementSubRegion >( regionNames,
                                                                             [&]( localIndex const,
                                                                                  SurfaceElementSubRegion & subRegion )
      {
        flowSolver()->accumulationAssemblyLaunch( dofManager,
                                                  subRegion,
                                                  localMatrix,
                                                  localRhs );
      } );
    } );
  }
  else
  {

    solidMechanicsSolver()->assembleSystem( time,
                                            dt,
                                            domain,
                                            dofManager,
                                            localMatrix,
                                            localRhs );

    flowSolver()->assembleAccumulationTerms( domain,
                                             dofManager,
                                             localMatrix,
                                             localRhs );
  }

  if( !getRefDerivativeFluxResidual_dAperture() )
  {
    setUpDflux_dApertureMatrix( domain );
  }
  // Move without touching: zero() memsets the entries in this space, and
  // touching here would mark the immutable sparsity structure dirty on device.
  getRefDerivativeFluxResidual_dAperture()->move( parallelDeviceMemorySpace, false );
  getRefDerivativeFluxResidual_dAperture()->zero();
  flowSolver()->assembleHydrofracFluxTerms( time,
                                            dt,
                                            domain,
                                            dofManager,
                                            localMatrix,
                                            localRhs,
                                            getDerivativeFluxResidual_dNormalJump(),
                                            nullptr );

  // Read-only on the host from here on: do not touch, or the next iteration
  // has to re-upload the whole matrix.
  getRefDerivativeFluxResidual_dAperture()->move( hostMemorySpace, false );

  assembleForceResidualDerivativeWrtPressureAndTemperature( domain, localMatrix, localRhs );

  assembleFluidMassResidualDerivativeWrtDisplacement( domain, localMatrix );

  assembleFluidLeakSource( time, dt, domain, dofManager, localMatrix, localRhs );

}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::
assembleFluidLeakSource( real64 const time,
                         real64 const dt,
                         DomainPartition & domain,
                         DofManager const & dofManager,
                         CRSMatrixView< real64, globalIndex const > const & localMatrix,
                         arrayView1d< real64 > const & localRhs ) const
{
  GEOS_MARK_FUNCTION;

  if( m_leakoffCoefficient <= 0 )
    return;

  using DerivOffset = constitutive::singlefluid::DerivativeOffsetC< 0 >;

  string const presDofKey = dofManager.getKey( SinglePhaseBase::viewKeyStruct::elemDofFieldString() );

  globalIndex const rankOffset = dofManager.rankOffset();

  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                MeshLevel const & mesh,
                                                                string_array const & regionNames )
  {
    ElementRegionManager const & elemManager = mesh.getElemManager();

    elemManager.forElementSubRegions< FaceElementSubRegion >( regionNames,
                                                              [&]( localIndex const,
                                                                   FaceElementSubRegion const & subRegion )
    {
      localIndex regionSize = subRegion.size();

      string const & fluidName = subRegion.getReference< string >( FlowSolverBase::viewKeyStruct::fluidNamesString() );
      SingleFluidBase const & fluid = this->template getConstitutiveModel< SingleFluidBase >( subRegion, fluidName );

      arrayView1d< globalIndex const > const presDofNumber = subRegion.getReference< array1d< globalIndex > >( presDofKey );

      arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const dens = fluid.density();
      arrayView3d< real64 const, constitutive::singlefluid::USD_FLUID_DER > const & dDens = fluid.dDensity();

      arrayView1d< real64 const > const area = subRegion.getElementArea();
      arrayView1d< integer const > const elemGhostRank = subRegion.ghostRank();

      arrayView1d< real64 const > const fractureCreationTime = subRegion.getField< fields::flow::fractureCreationTime >();
      arrayView1d< integer const > const oldFractureState = subRegion.getField< fields::contact::oldFractureState >();
      arrayView1d< real64 const > const mass_n = subRegion.getField< fields::flow::mass_n >();
      arrayView1d< real64 const > const deferredLeakoff = subRegion.getField< fields::flow::deferredCarterLeakoff >();
      real64 const residualAperture =
        dynamicCast< SurfaceElementRegion const & >( subRegion.getParent().getParent() ).getDefaultAperture();

      constexpr integer numDof = 1;
      constexpr integer numEqn = 1;
      globalIndex dofIndices[numDof]{};
      real64 localJacobian[numEqn][numDof]{};
      forAll< serialPolicy >( regionSize,
                              [&] ( localIndex const kfe )
      {
        // Carter leak-off applies within the open fracture only: no leak-off from elements closed (in contact)
        // at the start of the step. t0 stays the creation time when an element reopens.
        if( elemGhostRank[kfe] >= 0 || oldFractureState[kfe] != fields::contact::FractureState::Open )
          return;
        const globalIndex localRow = presDofNumber[kfe] - rankOffset;
        for( integer idof = 0; idof < numDof; ++idof )
          dofIndices[idof] = presDofNumber[kfe] + idof;
        // Leak-off over the step before the cap, as a volume per unit area: the exact integral of
        // leakoffCoefficient / sqrt( t - t0 ) from time to time + dt, plus the leak-off deferred from earlier steps.
        // Summed over steps it gives 2 * leakoffCoefficient * sqrt( t - t0 ) for any step sizes. An element created
        // during a step does not leak in that step; its first increment is deferred to the next step
        // (updateDeferredCarterLeakoff).
        real64 const exposureTime = LvArray::math::max( time - fractureCreationTime[kfe], 0.0 );
        real64 const uncappedLeakoffPerArea =
          2.0 * m_leakoffCoefficient * ( LvArray::math::sqrt( exposureTime + dt ) - LvArray::math::sqrt( exposureTime ) )
          + deferredLeakoff[kfe];
        real64 const uncappedLeakoffMass = area[kfe] * dens[kfe][0] * uncappedLeakoffPerArea;
        // Cap the leak-off at the fluid held above the residual aperture at the start of the step: the aperture
        // cannot drop below the residual one, so a larger leak has no solution and Newton diverges. The Carter
        // leak-off above the cap is deferred to later steps (updateDeferredCarterLeakoff).
        real64 const maxLeakableMass = LvArray::math::max( mass_n[kfe] - dens[kfe][0] * area[kfe] * residualAperture, 0.0 );
        if( uncappedLeakoffMass > maxLeakableMass )
        {
          localRhs[localRow] += maxLeakableMass;
          return;
        }
        localJacobian[0][0] = area[kfe] * dDens[kfe][0][DerivOffset::dP] * uncappedLeakoffPerArea;
        localMatrix.template addToRow< serialAtomic >( localRow,
                                                       dofIndices,
                                                       localJacobian[0],
                                                       numDof );
        localRhs[localRow] += uncappedLeakoffMass;
      } );
    } );
  } );
}


template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::
assembleForceResidualDerivativeWrtPressureAndTemperature( DomainPartition & domain,
                                                          CRSMatrixView< real64, globalIndex const > const & localMatrix,
                                                          arrayView1d< real64 > const & localRhs )
{
  GEOS_MARK_FUNCTION;
  MeshLevel & mesh = domain.getMeshBody( 0 ).getBaseDiscretization();

  FaceManager const & faceManager = mesh.getFaceManager();
  NodeManager & nodeManager = mesh.getNodeManager();
  ElementRegionManager const & elemManager = mesh.getElemManager();

  arrayView2d< real64 const > const & faceNormal = faceManager.faceNormal();
  ArrayOfArraysView< localIndex const > const & faceToNodeMap = faceManager.nodeList().toViewConst();

  // When the matrix is poroelastic the thermal stress is assembled by the bulk thermoporomechanics
  // kernel, so it must not be added again here.
  integer const addThermalStress = this->m_isThermal && !m_isMatrixPoroelastic;
  real64 const matrixTemperature = m_matrixTemperature;

  arrayView2d< localIndex const > const & faceToRegionMap = faceManager.elementRegionList();
  arrayView2d< localIndex const > const & faceToSubRegionMap = faceManager.elementSubRegionList();
  arrayView2d< localIndex const > const & faceToElementMap = faceManager.elementList();

  ElementRegionManager::ElementViewAccessor< arrayView1d< real64 const > > const youngModulus =
    elemManager.template constructMaterialViewAccessor< ElasticIsotropic, array1d< real64 >, arrayView1d< real64 const > >(
      fields::solid::youngModulus::key() );

  ElementRegionManager::ElementViewAccessor< arrayView1d< real64 const > > const poissonRatio =
    elemManager.template constructMaterialViewAccessor< ElasticIsotropic, array1d< real64 >, arrayView1d< real64 const > >(
      fields::solid::poissonRatio::key() );

  ElementRegionManager::ElementViewAccessor< arrayView1d< real64 const > > const thermalExpansionCoefficient =
    elemManager.template constructMaterialViewAccessor< SolidBase, array1d< real64 >, arrayView1d< real64 const > >(
      fields::solid::thermalExpansionCoefficient::key() );

  arrayView2d< real64 > const &
  fext = nodeManager.getField< solidMechanics::externalForce >();
  fext.zero();

  string const presDofKey = m_dofManager.getKey( SinglePhaseBase::viewKeyStruct::elemDofFieldString() );
  string const dispDofKey = m_dofManager.getKey( solidMechanics::totalDisplacement::key() );

  globalIndex const rankOffset = m_dofManager.rankOffset();
  arrayView1d< globalIndex const > const & dispDofNumber = nodeManager.getReference< globalIndex_array >( dispDofKey );

  elemManager.forElementSubRegions< FaceElementSubRegion >( [&]( FaceElementSubRegion const & subRegion )
  {

    arrayView1d< globalIndex const > const &
    pressureDofNumber = subRegion.getReference< array1d< globalIndex > >( presDofKey );

    if( subRegion.hasField< flow::pressure >() )
    {
      arrayView1d< real64 const > const & fluidPressure = subRegion.getField< flow::pressure >();
      arrayView1d< real64 const > const & fluidTemperature = subRegion.getField< flow::temperature >();
      arrayView1d< real64 const > const & area = subRegion.getElementArea();
      arrayView2d< localIndex const > const & elemsToFaces = subRegion.faceList().toViewConst();

      // if matching on lassen/crusher, move to device policy
      using execPolicy = serialPolicy;
      forAll< execPolicy >( subRegion.size(), [=] ( localIndex const kfe )
      {

        constexpr int kfSign[2] = { -1, 1 };

        real64 Nbar[3] = LVARRAY_TENSOROPS_INIT_LOCAL_3( faceNormal[elemsToFaces[kfe][0]] );
        LvArray::tensorOps::subtract< 3 >( Nbar, faceNormal[elemsToFaces[kfe][1]] );
        LvArray::tensorOps::normalize< 3 >( Nbar );

        localIndex const kf0 = elemsToFaces[kfe][0];
        localIndex const numNodesPerFace = faceToNodeMap.sizeOfArray( kf0 );

        // TODO make if work for any element type.
        globalIndex rowDOF[24];   // Here it assumes 8 nodes?
        real64 nodeRHS[24];   // Here it assumes 8 nodes?
        stackArray2d< real64, 12*12 > dRdP( numNodesPerFace*3, 1 );
        stackArray2d< real64, 12*12 > dRdT( numNodesPerFace*3, 1 );
        globalIndex colDOFPres = pressureDofNumber[kfe];
        globalIndex colDOFTemp = pressureDofNumber[kfe] + 1;

        real64 const Ja = area[kfe] / numNodesPerFace;

        // Thermal stress acting on the fracture faces, averaged over the matrix cells on both sides:
        // sigma = E * alpha * ( T - matrixTemperature ) / ( 1 - nu ).
        // Cooling makes it negative, which opens the fracture.
        real64 dThermalStress_dTemperature = 0.0;
        if( addThermalStress )
        {
          localIndex const faces[2] = { kf0, elemsToFaces[kfe][1] };
          integer numContributions = 0;

          for( localIndex k = 0; k < faceToRegionMap.size( 1 ); ++k )
          {
            for( localIndex kf = 0; kf < 2; ++kf )
            {
              localIndex const er = faceToRegionMap[faces[kf]][k];
              localIndex const esr = faceToSubRegionMap[faces[kf]][k];
              localIndex const ei = faceToElementMap[faces[kf]][k];

              if( er >= 0 && esr >= 0 && ei >= 0 && youngModulus[er][esr].size() > 0 )
              {
                real64 const E = youngModulus[er][esr][ei];
                real64 const nu = poissonRatio[er][esr][ei];
                real64 const alpha = thermalExpansionCoefficient[er][esr][ei];

                dThermalStress_dTemperature += E * alpha / ( 1.0 - nu );
                ++numContributions;
              }
            }
          }

          if( numContributions > 0 )
          {
            dThermalStress_dTemperature /= numContributions;
          }
        }

        real64 const thermalStress = dThermalStress_dTemperature * ( fluidTemperature[kfe] - matrixTemperature );

        real64 nodalForceMag = ( fluidPressure[kfe] - thermalStress ) * Ja;
        real64 nodalForce[3] = LVARRAY_TENSOROPS_INIT_LOCAL_3( Nbar );
        LvArray::tensorOps::scale< 3 >( nodalForce, nodalForceMag );

        for( localIndex kf=0; kf<2; ++kf )
        {
          localIndex const faceIndex = elemsToFaces[kfe][kf];
          for( localIndex a=0; a<numNodesPerFace; ++a )
          {

            for( int i=0; i<3; ++i )
            {
              rowDOF[3*a+i] = dispDofNumber[faceToNodeMap( faceIndex, a )] + i;
              nodeRHS[3*a+i] = nodalForce[i] * kfSign[kf];
              RAJA::atomicAdd( AtomicPolicy< execPolicy >{}, &(fext[faceToNodeMap( faceIndex, a )][i]), nodalForce[i] * kfSign[kf] );

              dRdP( 3*a+i, 0 ) = Ja * Nbar[i] * kfSign[kf];
              dRdT( 3*a+i, 0 ) = -dThermalStress_dTemperature * Ja * Nbar[i] * kfSign[kf];
            }
          }

          for( localIndex a=0; a<numNodesPerFace; ++a )
          {
            localIndex const localRow = LvArray::integerConversion< localIndex >( rowDOF[3*a] - rankOffset );
            if( localRow >= 0 && localRow < localMatrix.numRows() )
            {
              for( int i=0; i<3; ++i )
              {
                // TODO: use parallel atomic when loop is parallel
                RAJA::atomicAdd( AtomicPolicy< execPolicy >{}, &localRhs[localRow + i], nodeRHS[3*a+i] );
                localMatrix.addToRowBinarySearchUnsorted< AtomicPolicy< execPolicy > >( localRow + i,
                                                                                        &colDOFPres,
                                                                                        &dRdP[3*a+i][0],
                                                                                        1 );
                if( addThermalStress )
                {
                  localMatrix.addToRowBinarySearchUnsorted< AtomicPolicy< execPolicy > >( localRow + i,
                                                                                          &colDOFTemp,
                                                                                          &dRdT[3*a+i][0],
                                                                                          1 );
                }
              }
            }
          }

        }
      } );
    }
  } );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::
assembleFluidMassResidualDerivativeWrtDisplacement( DomainPartition const & domain,
                                                    CRSMatrixView< real64, globalIndex const > const & localMatrix )
{
  GEOS_MARK_FUNCTION;

  string const presDofKey = m_dofManager.getKey( SinglePhaseBase::viewKeyStruct::elemDofFieldString() );
  string const dispDofKey = m_dofManager.getKey( solidMechanics::totalDisplacement::key() );

  globalIndex const rankOffset = m_dofManager.rankOffset();

  CRSMatrixView< real64 const, localIndex const > const
  dFluxResidual_dNormalJump = getDerivativeFluxResidual_dNormalJump().toViewConst();

  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                MeshLevel const & mesh,
                                                                string_array const & regionNames )
  {
    FaceManager const & faceManager = mesh.getFaceManager();
    NodeManager const & nodeManager = mesh.getNodeManager();
    ElementRegionManager const & elemManager = mesh.getElemManager();

    elemManager.forElementSubRegions< FaceElementSubRegion >( regionNames,
                                                              [&]( localIndex const,
                                                                   FaceElementSubRegion const & subRegion )
    {
      string const & hydraulicApertureRelationName = subRegion.template getReference< string >( viewKeyStruct::hydraulicApertureRelationNameString()  );
      HydraulicApertureBase const & hydraulicApertureModel = this->template getConstitutiveModel< HydraulicApertureBase >( subRegion, hydraulicApertureRelationName );

      string const & fluidName = subRegion.getReference< string >( FlowSolverBase::viewKeyStruct::fluidNamesString() );
      SingleFluidBase const & fluid = this->template getConstitutiveModel< SingleFluidBase >( subRegion, fluidName );

      arrayView1d< globalIndex const > const presDofNumber = subRegion.getReference< array1d< globalIndex > >( presDofKey );
      arrayView1d< globalIndex const > const dispDofNumber = nodeManager.getReference< array1d< globalIndex > >( dispDofKey );

      arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const dens = fluid.density();
      arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const intEnergy = fluid.internalEnergy();

      arrayView1d< real64 const > const aperture = subRegion.getElementAperture();
      arrayView1d< real64 const > const area = subRegion.getElementArea();

      arrayView1d< integer const > const fractureState = subRegion.getField< fields::contact::fractureState >();

      arrayView2d< localIndex const > const elemsToFaces = subRegion.faceList().toViewConst();
      ArrayOfArraysView< localIndex const > const faceToNodeMap = faceManager.nodeList().toViewConst();

      arrayView2d< real64 const > const faceNormal = faceManager.faceNormal();

      constitutiveUpdatePassThru( hydraulicApertureModel, [&] ( auto & castedHydraulicApertureModel )
      {
        using HydraulicApertureModelType = TYPEOFREF( castedHydraulicApertureModel );
        typename HydraulicApertureModelType::KernelWrapper hydraulicApertureWrapper = castedHydraulicApertureModel.createKernelWrapper();

        hydrofractureSolverKernels::FluidResidualDerivativeAssemblyKernel::
          launch< parallelDevicePolicy<> >( subRegion.size(),
                                            rankOffset,
                                            hydraulicApertureWrapper,
                                            m_useQuasiNewton,
                                            elemsToFaces,
                                            faceToNodeMap,
                                            faceNormal,
                                            area,
                                            aperture,
                                            fractureState,
                                            presDofNumber,
                                            dispDofNumber,
                                            dens,
                                            this->m_isThermal,
                                            intEnergy,
                                            dFluxResidual_dNormalJump,
                                            localMatrix );

      } );
    } );
  } );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::updateState( DomainPartition & domain )
{
  GEOS_MARK_FUNCTION;

  Base::updateState( domain );

  if( !m_isLaggingFractureStencilWeightsUpdate )
  {
    // remove the contribution of the hydraulic aperture from the stencil weights
    flowSolver()->prepareStencilWeights( domain );
  }

  updateHydraulicApertureAndFracturePermeability( domain );

  if( !m_isLaggingFractureStencilWeightsUpdate )
  {
    // update the stencil weights using the updated hydraulic aperture
    flowSolver()->updateStencilWeights( domain );
  }

  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                MeshLevel & mesh,
                                                                string_array const & regionNames )
  {
    ElementRegionManager & elemManager = mesh.getElemManager();

    elemManager.forElementSubRegions< FaceElementSubRegion >( regionNames,
                                                              [&]( localIndex const,
                                                                   FaceElementSubRegion & subRegion )
    {
      // update fluid model
      flowSolver()->updateFluidState( subRegion );
      if( this->m_isThermal )
      {
        // update the rock internal energy and thermal conductivity, then the total energy
        // (updateEnergy reads porosity, fluid internal energy and rock internal energy, so it must come last)
        flowSolver()->updateSolidInternalEnergyModel( subRegion );
        flowSolver()->updateThermalConductivity( subRegion );
        flowSolver()->updateEnergy( subRegion );
      }
    } );
  } );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::updateDeferredCarterLeakoff( real64 const time_n,
                                                                               real64 const dt,
                                                                               DomainPartition & domain )
{
  GEOS_MARK_FUNCTION;

  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                MeshLevel & mesh,
                                                                string_array const & regionNames )
  {
    mesh.getElemManager().forElementSubRegions< FaceElementSubRegion >( regionNames,
                                                                        [&]( localIndex const,
                                                                             FaceElementSubRegion & subRegion )
    {
      string const & fluidName = subRegion.getReference< string >( FlowSolverBase::viewKeyStruct::fluidNamesString() );
      SingleFluidBase const & fluid = this->template getConstitutiveModel< SingleFluidBase >( subRegion, fluidName );
      arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const dens = fluid.density();

      arrayView1d< real64 const > const area = subRegion.getElementArea();
      arrayView1d< integer const > const elemGhostRank = subRegion.ghostRank();
      arrayView1d< real64 const > const fractureCreationTime = subRegion.getField< fields::flow::fractureCreationTime >();
      arrayView1d< integer const > const oldFractureState = subRegion.getField< fields::contact::oldFractureState >();
      arrayView1d< real64 const > const mass_n = subRegion.getField< fields::flow::mass_n >();
      arrayView1d< real64 > const deferredLeakoff = subRegion.getField< fields::flow::deferredCarterLeakoff >();
      real64 const residualAperture =
        dynamicCast< SurfaceElementRegion const & >( subRegion.getParent().getParent() ).getDefaultAperture();

      // Repeat the leak-off of assembleFluidLeakSource to compute deferredLeakoff for the next step.
      forAll< serialPolicy >( subRegion.size(), [&] ( localIndex const kfe )
      {
        if( elemGhostRank[kfe] >= 0 )
          return;
        real64 const exposureTime = LvArray::math::max( time_n - fractureCreationTime[kfe], 0.0 );
        real64 const uncappedLeakoffPerArea =
          2.0 * m_leakoffCoefficient * ( LvArray::math::sqrt( exposureTime + dt ) - LvArray::math::sqrt( exposureTime ) )
          + deferredLeakoff[kfe];
        if( oldFractureState[kfe] != fields::contact::FractureState::Open )
        {
          // An element created in this step did not leak in it (it was not open at the start of the step): its first
          // increment is carried over to the next step. Other elements not open keep their deferred leak-off.
          if( fractureCreationTime[kfe] >= time_n )
            deferredLeakoff[kfe] = uncappedLeakoffPerArea;
          return;
        }
        real64 const areaDensity = area[kfe] * dens[kfe][0];
        real64 const maxLeakableMass = LvArray::math::max( mass_n[kfe] - areaDensity * residualAperture, 0.0 );
        real64 const leakedPerArea = LvArray::math::min( uncappedLeakoffPerArea, maxLeakableMass / areaDensity );
        deferredLeakoff[kfe] = uncappedLeakoffPerArea - leakedPerArea;
      } );
    } );
  } );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::implicitStepComplete( real64 const & time_n,
                                                                        real64 const & dt,
                                                                        DomainPartition & domain )
{
  // mass_n is still the fluid mass at time_n, needed for the deferredCarterLeakoff update.
  if( m_leakoffCoefficient > 0 )
    updateDeferredCarterLeakoff( time_n, dt, domain );

  Base::implicitStepComplete( time_n, dt, domain );

  if( m_isLaggingFractureStencilWeightsUpdate )
  {
    // remove the contribution of the hydraulic aperture from the stencil weights
    flowSolver()->prepareStencilWeights( domain );

    // update the stencil weights using the updated hydraulic aperture
    flowSolver()->updateStencilWeights( domain );
  }
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::resetStateToBeginningOfStep( DomainPartition & domain )
{
  Base::resetStateToBeginningOfStep( domain );
  updateState( domain );
}

template< typename POROMECHANICS_SOLVER >
real64 HydrofractureSolver< POROMECHANICS_SOLVER >::setNextDt( real64 const & currentTime,
                                                               real64 const & currentDt,
                                                               DomainPartition & domain )
{
  GEOS_UNUSED_VAR( currentTime, domain );
  real64 nextDt = 0.0;

  if( m_numResolves[0] == 0 && m_numResolves[1] == 0 )
  {
    nextDt = this->setNextDtBasedOnIterNumber( currentDt );
  }
  else
  {
    nextDt = m_surfaceGenerator->getTimestepRequest() < 1e99 ? m_surfaceGenerator->getTimestepRequest() : currentDt;
  }

  return nextDt;
}
template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::setUpDflux_dApertureMatrix( DomainPartition & domain )
{
  std::unique_ptr< CRSMatrix< real64, localIndex > > &
  derivativeFluxResidual_dAperture = this->getRefDerivativeFluxResidual_dAperture();

  NumericalMethodsManager const & numericalMethodManager = domain.getNumericalMethodManager();
  FiniteVolumeManager const & fvManager = numericalMethodManager.getFiniteVolumeManager();
  FluxApproximationBase const & fluxApprox = fvManager.getFluxApproximation( flowSolver()->getDiscretizationName() );

  // number of rows a fracture element occupies in the flow block: the mass balance equation, plus the
  // energy balance equation when thermal
  integer const numFlowDof = flowSolver()->numberOfDofsPerCell();

  // Count the fracture rows and accumulate their capacities in one traversal.
  stdVector< localIndex > rowCapacities;
  // number of columns (derivatives) = number of fracture elements
  localIndex numCol = 0;
  localIndex numMeshTargets = 0;
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const & meshName,
                                                                MeshLevel const & mesh,
                                                                string_array const & regionNames )
  {
    // The stencil sweeps here, the insertion sweep below and the flux kernel
    // (called with a null offset map) all index dR/dAperture by the raw
    // per-target surface element index. That is only unambiguous for a single
    // target: a second one would alias into the first target's rows.
    ++numMeshTargets;
    GEOS_ERROR_IF_GT_MSG( numMeshTargets, 1,
                          GEOS_FMT( "{}: the hydrofracture solver supports a single mesh target; '{}' is the second.",
                                    this->getName(), meshName ) );

    localIndex numMeshRows = 0;
    mesh.getElemManager().forElementSubRegions< FaceElementSubRegion >( regionNames, [&]( localIndex const,
                                                                                          FaceElementSubRegion const & elementSubRegion )
    {
      numMeshRows += elementSubRegion.size();
    } );
    numCol = numMeshRows;
    // number of rows (equations) = number of fracture elements * number of flow equations
    rowCapacities.resize( rowCapacities.size() + numMeshRows * numFlowDof, 0 );

    fluxApprox.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
    {
      for( localIndex iconn = 0; iconn < stencil.size(); ++iconn )
      {
        localIndex const numFluxElems = stencil.stencilSize( iconn );
        typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();

        for( localIndex k0 = 0; k0 < numFluxElems; ++k0 )
        {
          GEOS_ERROR_IF_GE_MSG( sei[iconn][k0] * numFlowDof + numFlowDof - 1,
                                LvArray::integerConversion< localIndex >( rowCapacities.size() ),
                                "Surface stencil index exceeds the fracture derivative matrix size." );
          for( integer idof = 0; idof < numFlowDof; ++idof )
          {
            rowCapacities[sei[iconn][k0] * numFlowDof + idof] += numFluxElems;
          }
        }
      }
    } );
  } );

  localIndex const numRows = LvArray::integerConversion< localIndex >( rowCapacities.size() );
  derivativeFluxResidual_dAperture = std::make_unique< CRSMatrix< real64, localIndex > >( numRows, numCol );
  derivativeFluxResidual_dAperture->setName( this->getName() + "/derivativeFluxResidual_dAperture" );

  if( numRows > 0 )
  {
    derivativeFluxResidual_dAperture->resizeFromRowCapacities< parallelHostPolicy >( numRows,
                                                                                     numCol,
                                                                                     rowCapacities.data() );
  }

  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                MeshLevel const & mesh,
                                                                string_array const & )
  {
    fluxApprox.forStencils< SurfaceElementStencil >( mesh, [&]( SurfaceElementStencil const & stencil )
    {
      for( localIndex iconn = 0; iconn < stencil.size(); ++iconn )
      {
        localIndex const numFluxElems = stencil.stencilSize( iconn );
        typename SurfaceElementStencil::IndexContainerViewConstType const & sei = stencil.getElementIndices();
        for( localIndex k0 = 0; k0 < numFluxElems; ++k0 )
        {
          GEOS_ERROR_IF_GE_MSG( sei[iconn][k0] * numFlowDof + numFlowDof - 1, numRows,
                                "Surface stencil index exceeds the fracture derivative matrix size." );
          for( localIndex k1 = 0; k1 < numFluxElems; ++k1 )
          {
            for( integer idof = 0; idof < numFlowDof; ++idof )
            {
              derivativeFluxResidual_dAperture->insertNonZero( sei[iconn][k0] * numFlowDof + idof,
                                                               sei[iconn][k1],
                                                               0.0 );
            }
          }
        }
      }
    } );
  } );
}

template< typename POROMECHANICS_SOLVER >
void HydrofractureSolver< POROMECHANICS_SOLVER >::initializeNewFractureFields( real64 time,
                                                                               DomainPartition & domain )
{
  forDiscretizationOnMeshTargets( domain.getMeshBodies(), [&] ( string const &,
                                                                MeshLevel & meshLevel,
                                                                string_array const & regionNames )
  {
    ElementRegionManager & elemManager = meshLevel.getElemManager();
    NodeManager & nodeManager = meshLevel.getNodeManager();
    FaceManager const & faceManager = meshLevel.getFaceManager();
    ArrayOfArraysView< localIndex const > const faceToNodesMap = faceManager.nodeList().toViewConst();
    arrayView2d< real64 const > faceNormal = faceManager.faceNormal();

    solidMechanics::arrayView2dLayoutIncrDisplacement const incrementalDisplacement =
      nodeManager.getField< solidMechanics::incrementalDisplacement >();
    solidMechanics::arrayView2dLayoutTotalDisplacement const totalDisplacement =
      nodeManager.getField< solidMechanics::totalDisplacement >();

    elemManager.forElementRegions< SurfaceElementRegion >( regionNames,
                                                           [=, this] ( localIndex const,
                                                                       SurfaceElementRegion & region )
    {
      real64 const defaultAperture = region.getDefaultAperture();
      region.forElementSubRegions< FaceElementSubRegion >( [=, this]( FaceElementSubRegion & subRegion )
      {
        ArrayOfArraysView< localIndex const > const facesToEdges = subRegion.edgeList().toViewConst();
        ArrayOfArraysView< localIndex const > const & fractureConnectorsToFaceElements = subRegion.m_2dFaceTo2dElems.toViewConst();
        map< localIndex, localIndex > const & edgesToConnectorEdges = subRegion.m_edgesTo2dFaces;

        arrayView2d< localIndex const > const faceMap = subRegion.faceList().toViewConst();

        arrayView1d< real64 > const fluidPressure_n = subRegion.getField< flow::pressure_n >();
        arrayView1d< real64 > const fluidPressure = subRegion.getField< flow::pressure >();
        arrayView1d< real64 > const fluidTemperature_n = subRegion.getField< flow::temperature_n >();
        arrayView1d< real64 > const fluidTemperature = subRegion.getField< flow::temperature >();
        string const & fluidName = subRegion.getReference< string >( FlowSolverBase::viewKeyStruct::fluidNamesString() );
        SingleFluidBase & fluid = subRegion.getConstitutiveModel< SingleFluidBase >( fluidName );
        real64 const defaultDensity = fluid.defaultDensity();
        arrayView1d< real64 > const massCreated  = subRegion.getField< flow::massCreated >();
        arrayView1d< real64 > const fractureCreationTime = subRegion.getField< flow::fractureCreationTime >();


        arrayView1d< real64 > const aperture = subRegion.getField< fields::elementAperture >();
        arrayView1d< real64 > const elementArea = subRegion.getElementArea();

        // Get the list of newFractureElements
        SortedArrayView< localIndex const > const newFractureElements = subRegion.m_newFaceElements.toViewConst();

  #ifdef GEOS_USE_SEPARATION_COEFFICIENT
        arrayView1d< real64 > const apertureF = subRegion.getReference< array1d< real64 > >( "apertureAtFailure" );
  #endif

        //     arrayView1d< real64 > const dens = subRegion.getReference< array1d< real64 > >( "density_n" ); // change it to make aperture
        // zero

        forAll< serialPolicy >( newFractureElements.size(), [&] ( localIndex const k )
        {
          localIndex const newElemIndex = newFractureElements[k];
          real64 initialPressure = 1.0e99;
          real64 initialAperture = 1.0e99;
          real64 initialTemperature = 1.0e99;
  #ifdef GEOS_USE_SEPARATION_COEFFICIENT
          apertureF[newElemIndex] = aperture[newElemIndex];
  #endif
          if( m_newFractureInitializationType == InitializationType::Displacement )
          {
            aperture[newElemIndex] = 1.0e99;
          }
          arraySlice1d< localIndex const > const faceToEdges = facesToEdges[newElemIndex];

          for( localIndex ke=0; ke<faceToEdges.size(); ++ke )
          {
            localIndex const edgeIndex = faceToEdges[ke];

            auto connIter = edgesToConnectorEdges.find( edgeIndex );
            if( connIter == edgesToConnectorEdges.end() )
            {
              return;
            }
            localIndex const connectorIndex = edgesToConnectorEdges.at( edgeIndex );
            localIndex const numElems = fractureConnectorsToFaceElements.sizeOfArray( connectorIndex );

            for( localIndex kfe=0; kfe<numElems; ++kfe )
            {
              localIndex const fractureElementIndex = fractureConnectorsToFaceElements[connectorIndex][kfe];

              if( newFractureElements.count( fractureElementIndex ) == 0 )
              {
                initialPressure = std::min( initialPressure, fluidPressure_n[fractureElementIndex] );
                initialAperture = std::min( initialAperture, aperture[fractureElementIndex] );
                if( this->m_isThermal )
                {
                  initialTemperature = std::min( initialTemperature, fluidTemperature_n[fractureElementIndex] );
                }
              }
            }
          }
          // if no pre-existing neighbour was found (initial fracture at t=0), keep the current value,
          // i.e. the initial conditions re-applied by the SurfaceGenerator
          if( this->m_isThermal )
          {
            if( initialTemperature < 1.0e98 )
            {
              fluidTemperature[newElemIndex] = initialTemperature;
            }
            fluidTemperature_n[newElemIndex] = fluidTemperature[newElemIndex];
          }
          if( m_newFractureInitializationType == InitializationType::Pressure )
          {
            if( initialPressure < 1.0e98 )
            {
              fluidPressure[newElemIndex] = initialPressure;
            }
            fluidPressure_n[newElemIndex] = fluidPressure[newElemIndex];
            massCreated[newElemIndex] = defaultDensity * defaultAperture * elementArea[newElemIndex];
          }
          else if( m_newFractureInitializationType == InitializationType::Displacement )
          {
            // Set the aperture/fluid pressure for the new face element to be the minimum
            // of the existing value, smallest aperture/pressure from a connected face element.
            // aperture[newElemIndex] = std::min(aperture[newElemIndex], initialAperture);

            localIndex const faceIndex0 = faceMap[newElemIndex][0];
            localIndex const faceIndex1 = faceMap[newElemIndex][1];

            localIndex const numNodesPerFace = faceToNodesMap.sizeOfArray( faceIndex0 );

            bool zeroDisp = true;

            for( localIndex a=0; a<numNodesPerFace; ++a )
            {
              localIndex const node0 = faceToNodesMap( faceIndex0, a );
              localIndex const node1 = faceToNodesMap( faceIndex1, a==0 ? a : numNodesPerFace-a );
              if( LvArray::math::abs( LvArray::tensorOps::l2Norm< 3 >( totalDisplacement[node0] ) ) > 1.0e-99 &&
                  LvArray::math::abs( LvArray::tensorOps::l2Norm< 3 >( totalDisplacement[node1] ) ) > 1.0e-99 )
              {
                zeroDisp = false;
              }
            }
            if( zeroDisp )
            {
              aperture[newElemIndex] = 0;
            }
          }
          // add creation time
          fractureCreationTime[newElemIndex] = time;
          GEOS_LOG_LEVEL_RANK_0( logInfo::SurfaceGenerator,
                                 GEOS_FMT( "New elem index = {:4d} , init aper = {:4.2e}, init press = {:4.2e} ",
                                           newElemIndex, aperture[newElemIndex], fluidPressure[newElemIndex] ) );
          if( this->m_isThermal )
          {
            GEOS_LOG_LEVEL_RANK_0( logInfo::SurfaceGenerator,
                                   GEOS_FMT( "New elem index = {:4d} , init temp = {:4.2e} ",
                                             newElemIndex, fluidTemperature[newElemIndex] ) );
          }
        } );

        if( this->m_isThermal && newFractureElements.size() > 0 )
        {
          // Copy the fluid state just computed at the birth pressure and temperature into the _n arrays of the
          // new elements, which would otherwise stay zero all step. New elements only: this also runs from the
          // resolve loop, where the pre-existing elements have already been advanced past t_n.
          flowSolver()->updateFluidModel( subRegion );

          arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const density = fluid.density();
          arrayView2d< real64 const, constitutive::singlefluid::USD_FLUID > const intEnergy = fluid.internalEnergy();
          arrayView2d< real64, constitutive::singlefluid::USD_FLUID > const density_n = fluid.density_n();
          arrayView2d< real64, constitutive::singlefluid::USD_FLUID > const intEnergy_n = fluid.internalEnergy_n();

          forAll< serialPolicy >( newFractureElements.size(), [=] ( localIndex const k )
          {
            localIndex const newElemIndex = newFractureElements[k];
            for( localIndex q = 0; q < density.size( 1 ); ++q )
            {
              density_n[newElemIndex][q] = density[newElemIndex][q];
              intEnergy_n[newElemIndex][q] = intEnergy[newElemIndex][q];
            }
          } );
        }

        if( m_newFractureInitializationType == InitializationType::Displacement )
        {
          SortedArray< localIndex > touchedNodes;
          forAll< serialPolicy >( newFractureElements.size(), [ newFractureElements
                                                                , aperture
                                                                , faceMap
                                                                , faceNormal
                                                                , faceToNodesMap
                                                                , &touchedNodes
                                                                , incrementalDisplacement
                                                                , totalDisplacement ]( localIndex const k )
          {
            localIndex const newElemIndex = newFractureElements[k];

            if( aperture[newElemIndex] < 1e98 )
            {
              localIndex const faceIndex0 = faceMap( newElemIndex, 0 );
              localIndex const faceIndex1 = faceMap( newElemIndex, 1 );
              localIndex const numNodesPerFace = faceToNodesMap.sizeOfArray( faceIndex0 );

              real64 newDisp[3] = LVARRAY_TENSOROPS_INIT_LOCAL_3( faceNormal[ faceIndex0 ] );
              LvArray::tensorOps::scale< 3 >( newDisp, -aperture[newElemIndex] );
              for( localIndex a=0; a<numNodesPerFace; ++a )
              {
                localIndex const node0 = faceToNodesMap( faceIndex0, a );
                localIndex const node1 = faceToNodesMap( faceIndex1, a==0 ? a : numNodesPerFace-a );

                touchedNodes.insert( node0 );
                touchedNodes.insert( node1 );

                if( node0 != node1 && touchedNodes.count( node0 )==0 )
                {
                  LvArray::tensorOps::add< 3 >( incrementalDisplacement[node0], newDisp );
                  LvArray::tensorOps::add< 3 >( totalDisplacement[node0], newDisp );
                  LvArray::tensorOps::subtract< 3 >( incrementalDisplacement[node1], newDisp );
                  LvArray::tensorOps::subtract< 3 >( totalDisplacement[node1], newDisp );
                }
              }
            }
          } );
        }
        subRegion.m_recalculateConnectionsFor2dFaces.clear();
        subRegion.m_newFaceElements.clear();
      } );
    } );
  } );
}

namespace
{
typedef HydrofractureSolver<> SinglePhaseHydrofracture;
REGISTER_CATALOG_ENTRY( PhysicsSolverBase, SinglePhaseHydrofracture, string const &, Group * const )
}

} /* namespace geos */
