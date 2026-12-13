set( TESTNAME physics )

include_directories( ${BELFEM_SOURCE_DIR}/math/tensor )
include_directories( ${BELFEM_SOURCE_DIR}/math/tools )
include_directories( ${BELFEM_SOURCE_DIR}/numerics/bezier )
include_directories( ${BELFEM_SOURCE_DIR}/numerics/integration )
include_directories( ${CMAKE_BINARY_DIR}/src/numerics/integration )
include_directories( ${BELFEM_SOURCE_DIR}/numerics/spline )
include_directories( ${BELFEM_SOURCE_DIR}/physics )
include_directories( ${BELFEM_SOURCE_DIR}/physics/database )
include_directories( ${BELFEM_SOURCE_DIR}/physics/materials )
include_directories( ${BELFEM_SOURCE_DIR}/mesh )

set( SOURCES
        test_YBCO.cpp
        test_JcFunctions.cpp
        test_MetalFieldDependence.cpp
        test_JcCustomGuard.cpp
        test_MetalElastic.cpp
        test_MaterialDerivatives.cpp
        test_MaterialFactoryDeck.cpp
        test_MaterialValues.cpp
        test_MaterialExpansion.cpp
        test_SplineLookupTable.cpp
        test_Database.cpp
        test_JcDatabaseTable.cpp
        test_CriticalTemperature.cpp
        )

set( LIBLIST
        mesh
        integration
        interpolation
        bezier
        database
        materials
        )

include( ${BELFEM_CONFIG_DIR}/scripts/Add_Test.cmake )

# Gas tables and gas models. Their data lives in share/fluid and is found at
# runtime, so these tests are gated at configure time on the modules existing and
# skip themselves at runtime when the tables cannot be located.
if( USE_GASMODELS )
    add_subdirectory( gastables )
    add_subdirectory( gasmodels )
endif()

# compile-only gate: user-material API must build without a linalg backend
add_subdirectory( backendfree )

# -----------------------------------------------------------------------------
# user-material plugin fixture
# -----------------------------------------------------------------------------
# The suite's only dlopen-loaded artifact: test_JcCustomGuard.cpp needs a real
# plugin to reach the jc / n registration guards. Built into
# <build>/tests/physics/plugindata/material/, an absolute path passed to
# UserDefinedMaterial, and kept out of ${CMAKE_BINARY_DIR}/lib, which a
# USE_SHARED_LIBS=ON test binary carries on its RPATH.
#
# MODULE, not SHARED: only dlopen()ed, and named lib<name>.so on macOS too.
# It links nothing: the plugin reaches the material only through the virtual
# set_user_defined_function, so it needs no BELFEM symbol.
set( BELFEM_TEST_PLUGIN_ROOT ${CMAKE_CURRENT_BINARY_DIR}/plugindata )

add_library( test_material_plugin MODULE plugin/test_material_plugin.cpp )

set_target_properties( test_material_plugin PROPERTIES
        PREFIX "lib"
        SUFFIX ".so"
        LIBRARY_OUTPUT_DIRECTORY ${BELFEM_TEST_PLUGIN_ROOT}/material )

# the include closure of cl_Material.hpp: src/physics/materials' list plus that
# directory
target_include_directories( test_material_plugin PRIVATE
        ${BELFEM_SOURCE_DIR}/core
        ${BELFEM_SOURCE_DIR}/comm
        ${BELFEM_SOURCE_DIR}/containers
        ${BELFEM_SOURCE_DIR}/linalg
        ${BELFEM_SOURCE_DIR}/numerics/spline
        ${BELFEM_SOURCE_DIR}/numerics/bezier
        ${BELFEM_SOURCE_DIR}/numerics/integration
        ${CMAKE_BINARY_DIR}/src/numerics/integration
        ${BELFEM_SOURCE_DIR}/math/tensor
        ${BELFEM_SOURCE_DIR}/math/tools
        ${BELFEM_SOURCE_DIR}/physics
        ${BELFEM_SOURCE_DIR}/physics/materials
        ${BELFEM_SOURCE_DIR}/physics/database
        ${BELFEM_SOURCE_DIR}/mesh
        ${CMAKE_BINARY_DIR}/generated )

if( APPLE )
    # Mach-O rejects undefined symbols at link time; the host resolves them
    target_link_options( test_material_plugin PRIVATE -Wl,-undefined,dynamic_lookup )
endif()

# without the fixture location the test compiles no cases, so a missing plugin
# reads as "not built", not as a passing suite
target_compile_definitions( test_physics
        PRIVATE BELFEM_TEST_PLUGIN_ROOT="${BELFEM_TEST_PLUGIN_ROOT}" )

add_dependencies( test_physics test_material_plugin )
