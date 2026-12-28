/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */
#include <gtest/gtest.h>
#include <filesystem>

#include "cl_ElectricalCircuitFactory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_MaxwellFactory.hpp"
#include "support/bar_in_air.hpp"
#include "support/side_coating.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    std::string
    setup( const std::string & aDeck, const bool aHasCircuit = false )
    {
        return refusal( [ & ]()
        {
            fem::MaxwellFactory tFactory( aDeck );
            std::unique_ptr< electronics::ElectricalCircuitFactory > tCircuit ;
            if ( aHasCircuit )
            {
                tCircuit = std::make_unique< electronics::ElectricalCircuitFactory >( aDeck, tFactory.boundary_conditions() );
            }
            auto tKernel = tFactory.create_magnetic_kernel();
        } );
    }

    std::string
    on_file( std::string aDeck, const std::string & aFile )
    {
        replace( aDeck, "    file : bar.msh ;\n    unit : mm ;\n", "    file : " + aFile + " ;\n" );
        return aDeck ;
    }

    std::string
    two_bars( const std::string & aGroups, const std::string & aAmplitude )
    {
        std::string aDeck = deck( Drive::Current, "bdf1", "" );
        replace( aDeck, "blocks : 2 ;", "blocks : 5 ;" );
        replace( aDeck, "blocks : 1 ;", "blocks : 1:4 ;" );
        replace( aDeck, "input terminals : [1] ;", "input terminals : " + aGroups + " ;" );
        replace( aDeck, "amplitude : 30 A ;", "amplitude : " + aAmplitude + " ;" );
        return aDeck ;
    }
}

TEST( ProcessedMesh, TerminalsMustBeThoseOfTheBuild )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_bar( "four_bars_in_air_tri3.msh" );
    ASSERT_EQ( setup( tDir.write( "build.conf", two_bars( "[1], [2]", "30 A" ) ) ), "" );

    const auto tLoad = [ & ]( const std::string & aGroups, const std::string & aAmplitude )
    {
        return setup( tDir.write( "load.conf", on_file( two_bars( aGroups, aAmplitude ), "bar.bfm" ) ) );
    };
    EXPECT_EQ( tLoad( "[1], [2]", "7 A" ), "" );
    for ( const char * tGroups : { "[2], [1]", "[1]", "[1], [2], [3]" } )
    {
        EXPECT_NE( tLoad( tGroups, "30 A" ).find( "must be those the mesh was built with" ), std::string::npos ) << tGroups ;
    }

    hid_t tFile = H5Fopen( "bar.bfm", H5F_ACC_RDWR, H5P_DEFAULT );
    ASSERT_GE( H5Ldelete( tFile, "nodes/terminals", H5P_DEFAULT ), 0 );
    H5Fclose( tFile );
    // the tag of the file covers the terminals
    const auto tWritten = backdate( "bar.bfm" );
    EXPECT_EQ( setup( "build.conf" ), "" );
    EXPECT_EQ( std::filesystem::last_write_time( "bar.bfm" ), tWritten ) << "the mesh was rebuilt" ;
    EXPECT_NE( tLoad( "[2], [1]", "30 A" ).find( "does not tell which terminals" ), std::string::npos );
}

TEST( ProcessedMesh, TerminalPairsOfACircuitAreCompared )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_bar( "four_bars_in_air_tri3.msh" );
    tDir.write( "drive.cir", "* two bars in series\nI1 live 0 DC 1\nR1 live 0 1\n.end\n" );
    std::string tText = deck( Drive::Circuit, "bdf1", "" );
    replace( tText, "blocks : 2 ;", "blocks : 5 ;" );
    replace( tText, "blocks : 1 ;", "blocks : 1:4 ;" );
    ASSERT_EQ( setup( tDir.write( "build.conf", tText ), true ), "" );

    tText = on_file( tText, "bar.bfm" );
    EXPECT_EQ( setup( tDir.write( "same.conf", tText ), true ), "" );
    replace( tText, "input terminals : [1] ;", "input terminals : [2] ;" );
    EXPECT_NE( setup( tDir.write( "other.conf", tText ), true ).find( "must be those the mesh was built with" ), std::string::npos );
}

TEST( ProcessedMesh, IsRecognizedByItsEndingInAnyCase )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_bar();
    const std::string tDeck = deck( Drive::Current, "bdf1", "" );
    ASSERT_EQ( setup( tDir.write( "build.conf", tDeck ) ), "" );
    std::filesystem::remove( "bar.msh" );

    for ( const char * tName : { "upper.BFM", "lower.hdf5", "mixed.HdF5" } )
    {
        std::filesystem::copy_file( "bar.bfm", tName );
        EXPECT_EQ( setup( tDir.write( "load.conf", on_file( tDeck, tName ) ) ), "" ) << tName ;

        std::string tOther = on_file( tDeck, tName );
        replace( tOther, "input terminals : [1] ;", "input terminals : [2] ;" );
        EXPECT_NE( setup( tDir.write( "other.conf", tOther ) ).find( "must be those the mesh was built with" ), std::string::npos ) << tName ;
    }
    EXPECT_NE( setup( tDir.write( "dump.conf", on_file( tDeck, "Memdump.hdf5" ) ) ).find( "restart data" ), std::string::npos );
    EXPECT_FALSE( std::filesystem::exists( "lower.bfm" ) || std::filesystem::exists( "mixed.bfm" ) );
}
