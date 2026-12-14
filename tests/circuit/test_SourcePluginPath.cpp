/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

// BELFEM_TEST_PLUGIN_ROOT/material keeps the fixture off the test binary's loader path.
// EnvironmentIsNotContaminated checks that the loader cannot find the bare name.

#include <gtest/gtest.h>

#include <string>

#include "typedefs.hpp"
#include "globals.hpp"
#include "filetools.hpp"
#include "cl_SourceFunction.hpp"

using belfem::real;
using belfem::SourceFunction;
using belfem::SourceFunctionType;

#ifdef BELFEM_TEST_PLUGIN_ROOT

namespace
{
    //! the fixture library, named the way a deck would name it: no directory
    //! component at all, so dlopen cannot find it without the data-path search
    const std::string tPluginName = "libtest_source_plugin.so" ;

    const std::string tPluginLabel = "TestPluginSource" ;

    //! matches test_source_plugin.cpp
    real
    expected( const real aTime )
    {
        return 7.0 * aTime + 3.0 ;
    }

    //! RAII for the resolver root. The environment cannot be used: Add_Test
    //! forces BELFEM_DATA into every test process, and Communicator::
    //! set_globals() copies it once before any test runs, so the global is the
    //! only thing a test can move
    class ScopedDataPath
    {
        const belfem::string mSaved ;

    public:

        explicit ScopedDataPath( const belfem::string & aPath ) :
                mSaved( belfem::gBelfemDataPath )
        {
            belfem::gBelfemDataPath = aPath ;
        }

        ~ScopedDataPath()
        {
            belfem::gBelfemDataPath = mSaved ;
        }
    };
}

//------------------------------------------------------------------------------

// the fixture must not be reachable any other way, or the test below would
// pass without the fix and prove nothing
TEST( SourcePluginPath, FixtureIsNotReachableFromTheRunDirectory )
{
    EXPECT_FALSE( belfem::file_exists( tPluginName ) );

    ScopedDataPath tRoot( BELFEM_TEST_PLUGIN_ROOT );

    EXPECT_TRUE( belfem::file_exists(
            belfem::string( BELFEM_TEST_PLUGIN_ROOT ) + "/material/" + tPluginName ) );
}

//------------------------------------------------------------------------------

// The fixture lies outside every loader search path, see EnvironmentIsNotContaminated.
TEST( SourcePluginPath, BareNameLoadsFromTheDataDirectory )
{
    ScopedDataPath tRoot( BELFEM_TEST_PLUGIN_ROOT );

    SourceFunction tFun ;

    ASSERT_NO_THROW( tFun.read_user_defined( tPluginName, tPluginLabel ) );

    EXPECT_EQ( tFun.type(), SourceFunctionType::UserDefined );

    // the plugin really ran, rather than the object surviving in a default
    // state: this waveform is not one any builtin type produces
    EXPECT_NEAR( tFun.compute( 0.0 ), expected( 0.0 ), 1.0e-12 );
    EXPECT_NEAR( tFun.compute( 2.5 ), expected( 2.5 ), 1.0e-12 );
}

//------------------------------------------------------------------------------

// A load with no resolver root would invalidate BareNameLoadsFromTheDataDirectory.
TEST( SourcePluginPath, EnvironmentIsNotContaminated )
{
    ScopedDataPath tRoot( "" );

    SourceFunction tFun ;

    EXPECT_ANY_THROW( tFun.read_user_defined( tPluginName, tPluginLabel ) )
            << "the fixture loaded with no resolver root, so it is reachable "
               "through the dynamic loader's own search path. The "
               "BareNameLoadsFromTheDataDirectory case cannot discriminate in "
               "this environment." ;
}

//------------------------------------------------------------------------------

// an unresolvable name still reaches dlopen unchanged, so the error names what
// the user wrote rather than a path they never asked for
TEST( SourcePluginPath, UnresolvedNameIsReportedAsWritten )
{
    ScopedDataPath tRoot( BELFEM_TEST_PLUGIN_ROOT );

    SourceFunction tFun ;

    EXPECT_ANY_THROW( tFun.read_user_defined( "no_such_plugin.so", tPluginLabel ) );
}

//------------------------------------------------------------------------------

// a second plugin on one object would strand the first mapping
TEST( SourcePluginPath, SecondLoadIsRefused )
{
    ScopedDataPath tRoot( BELFEM_TEST_PLUGIN_ROOT );

    SourceFunction tFun ;

    ASSERT_NO_THROW( tFun.read_user_defined( tPluginName, tPluginLabel ) );
    EXPECT_ANY_THROW( tFun.read_user_defined( tPluginName, tPluginLabel ) );
}

//------------------------------------------------------------------------------

#endif // BELFEM_TEST_PLUGIN_ROOT
