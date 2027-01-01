set( TESTNAME fem )
set( TESTLABELS fast )

include_directories( ${BELFEM_SOURCE_DIR}/mesh )
include_directories( ${BELFEM_SOURCE_DIR}/numerics/integration )
include_directories( ${BELFEM_SOURCE_DIR}/fem/interpolation )
include_directories( ${BELFEM_SOURCE_DIR}/fem/kernel )
include_directories( ${BELFEM_SOURCE_DIR}/circuit )
include_directories( ${BELFEM_SOURCE_DIR}/numerics/ode )
include_directories( ${BELFEM_SOURCE_DIR}/fem/iwg )
include_directories( ${BELFEM_SOURCE_DIR}/physics )
include_directories( ${BELFEM_SOURCE_DIR}/physics/materials )
include_directories( ${BELFEM_SOURCE_DIR}/math/tools )
include_directories( ${BELFEM_SOURCE_DIR}/math/graph )
include_directories( ${BELFEM_SOURCE_DIR}/numerics/sources )
include_directories( ${BELFEM_SOURCE_DIR}/fem/postproc )
include_directories( ${BELFEM_SOURCE_DIR}/fem/thermal )

set( SOURCES
        test_FacetIntegrationPoints.cpp
        test_FacetNormals.cpp
        test_CurvedFlag.cpp
        test_LagrangeInterpolation.cpp
        test_EdgeFunctions.cpp
        test_Tet10FaceConformity.cpp
        test_Integration.cpp
        test_IntegrationExactness.cpp
        test_AndersonMixing.cpp
        test_TimestepControl.cpp
        test_BdfTimestepMethod.cpp
        test_DofSeeding.cpp
        test_DirichletPin.cpp
        test_Pipette.cpp
        test_IwgNodeCoords.cpp
        test_GhostSwitch.cpp
        test_BlockRebuild.cpp
        test_Tmatrix.cpp
        test_OwnershipContracts.cpp
        test_SolverParametersDeck.cpp
        test_RhoWindow.cpp
        test_IwgDefaults.cpp
        test_ElementMapper.cpp
        test_DofSelfContainment.cpp
        test_QoldTable.cpp
        test_ResumeIVTrace.cpp
        test_IntegrationAuto.cpp
        test_DeckIntegers.cpp
        test_PenaltyUnits.cpp
        test_Hex8FlipEdges.cpp
        test_MeshChecker.cpp
        test_ThinShellNodeFacetTables.cpp
        )

set( LIBLIST
        mesh
        integration
        interpolation
        kernel
        iwg
        postproc
        )

# the interface-orientation battery exercises the Maxwell IWGs; the maxwell
# library only exists when the module is enabled
if( USE_MAXWELL )
    include_directories( ${BELFEM_SOURCE_DIR}/fem/maxwell )
    include_directories( ${BELFEM_SOURCE_DIR}/fem/maxwell/matrices )
    # cl_MaxwellFactory.hpp includes cl_Topology.hpp
    include_directories( ${BELFEM_SOURCE_DIR}/homology )
    list( APPEND SOURCES test_InterfaceOrientation.cpp )
    list( APPEND SOURCES test_SideSetRebuild.cpp )
    list( APPEND SOURCES test_ThinShellSelection.cpp )
    list( APPEND SOURCES test_PostprocessorRecovery.cpp )
    list( APPEND SOURCES test_AdmissionRefusals.cpp )
    list( APPEND SOURCES test_ThermalBlockAdmission.cpp )
    list( APPEND SOURCES test_IwgPenaltyDefaults.cpp )
    list( APPEND SOURCES test_FreeCutCurrents.cpp )
    list( APPEND SOURCES test_Hex8TsVolume.cpp )
    list( APPEND SOURCES test_BackgroundField.cpp )
    list( APPEND SOURCES test_ThinShellTerminalCurves.cpp )
    list( APPEND SOURCES test_ThinShellAlignment.cpp )
    list( APPEND SOURCES test_AutoPinGauge.cpp )
    list( APPEND SOURCES test_WarmRestartFrameIndex.cpp )
    list( APPEND SOURCES test_ControllerTimestep.cpp )
    list( APPEND SOURCES test_ConductorBoundary.cpp )
    list( APPEND SOURCES test_PeriodicThinShell.cpp )
    list( APPEND SOURCES test_SideCoating.cpp )
    if( USE_MUMPS AND USE_HDF5 )
        list( APPEND SOURCES test_PeriodicHeat.cpp )
        list( APPEND SOURCES test_EnergyTolerance.cpp )
        list( APPEND SOURCES test_TimeError.cpp )
        list( APPEND SOURCES test_CircuitCoupling.cpp )
        list( APPEND SOURCES test_DirichletSideSets.cpp )
        list( APPEND SOURCES test_ProcessedMesh.cpp )
        list( APPEND SOURCES test_SavedCurrentDensity.cpp )
        list( APPEND SOURCES test_DistributedCurvedFlag.cpp )
    endif()
    list( APPEND SOURCES test_BufferRim.cpp )
    list( APPEND SOURCES test_SecondOrderSeeding.cpp )
    list( APPEND LIBLIST maxwell )
endif()

list( APPEND LIBLIST materials )

include( ${BELFEM_CONFIG_DIR}/scripts/Add_Test.cmake )

target_compile_definitions( test_fem
        PRIVATE BELFEM_TEST_MESHES="${CMAKE_SOURCE_DIR}/tests/meshes"
                BELFEM_TEST_SOURCE_PLUGIN="$<TARGET_FILE:test_source_plugin>" )
add_dependencies( test_fem test_source_plugin )

if( USE_MAXWELL AND USE_MPI AND USE_MUMPS AND USE_HDF5 )

    set( TESTNAME femmpi )
    unset( TESTLABELS )
    set( SOURCES test_Distributor.cpp test_DistributedCurvedFlag.cpp test_ShellStacksMPI.cpp test_HexHeatConduction.cpp test_SideCoatingMPI.cpp test_PeriodicHeat.cpp test_EnergyTolerance.cpp test_SavedCurrentDensity.cpp )
    set( TESTRANKS 2 4 )

    include( ${BELFEM_CONFIG_DIR}/scripts/Add_Test.cmake )

    target_compile_definitions( test_femmpi
            PRIVATE BELFEM_TEST_MESHES="${CMAKE_SOURCE_DIR}/tests/meshes" )

    set( TESTNAME femtimempi )
    set( SOURCES test_TimeError.cpp test_CircuitCoupling.cpp test_DirichletSideSets.cpp )
    set( TESTRANKS 2 4 )
    # many complete runs, oversubscribed on small machines
    set( TESTTIMEOUT 900 )

    include( ${BELFEM_CONFIG_DIR}/scripts/Add_Test.cmake )

    target_compile_definitions( test_femtimempi
            PRIVATE BELFEM_TEST_MESHES="${CMAKE_SOURCE_DIR}/tests/meshes"
                    BELFEM_TEST_SOURCE_PLUGIN="$<TARGET_FILE:test_source_plugin>" )
    add_dependencies( test_femtimempi test_source_plugin )
endif()
