/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 *
 * A warm restart continues the current-voltage trace of the run before it.
 */

#include <gtest/gtest.h>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "fn_FEM_resume_iv_trace.hpp"

using namespace belfem;

namespace
{
    class ScratchDir
    {
        std::string mPath ;

    public:

        explicit ScratchDir( const std::string & aName )
        {
            std::string tTemplate = ::testing::TempDir() + aName + "_XXXXXX" ;
            if ( mkdtemp( tTemplate.data() ) == nullptr )
            {
                throw std::runtime_error( "could not create a directory from " + tTemplate );
            }
            mPath = tTemplate + "/" ;
        }

        ScratchDir( const ScratchDir & ) = delete ;
        ScratchDir( ScratchDir && ) = delete ;
        ScratchDir & operator=( const ScratchDir & ) = delete ;
        ScratchDir & operator=( ScratchDir && ) = delete ;

        ~ScratchDir()
        {
            std::error_code tIgnored ;
            std::filesystem::remove_all( mPath, tIgnored );
        }

        const std::string &
        path() const
        {
            return mPath ;
        }

        std::string
        write( const std::string & aName, const std::string & aBody ) const
        {
            const std::string tPath = mPath + aName ;
            std::ofstream tFile( tPath );
            tFile << aBody ;
            if ( ! tFile )
            {
                throw std::runtime_error( "could not write " + tPath );
            }
            return tPath ;
        }
    };

    std::string
    read( const std::string & aPath )
    {
        std::ifstream tFile( aPath );
        std::stringstream tBody ;
        tBody << tFile.rdbuf();
        return tBody.str();
    }
}

//------------------------------------------------------------------------------

TEST( ResumeIVTrace, KeepsTheRowsUpToTheRestart )
{
    ScratchDir tDir( "resume_iv_trace" );
    const std::string tPath   = tDir.path() + "iv.csv" ;
    const std::string tHeader = "time I_1 U_1" ;

    EXPECT_FALSE( fem::resume_iv_trace( tPath, tHeader, 0.2 ) );
    EXPECT_FALSE( std::filesystem::exists( tPath ) );

    tDir.write( "iv.csv", "" );
    EXPECT_FALSE( fem::resume_iv_trace( tPath, tHeader, 0.2 ) );

    // 16 digits print 0.1 + 0.2 as 0.3
    tDir.write( "iv.csv", tHeader + "\n0.1 1 2\n0.3 3 4\n0.4 5 6\n0.5 7 8\n" );
    EXPECT_TRUE( fem::resume_iv_trace( tPath, tHeader, 0.1 + 0.2 ) );
    EXPECT_EQ( read( tPath ), tHeader + "\n0.1 1 2\n0.3 3 4\n" );

    EXPECT_TRUE( fem::resume_iv_trace( tPath, tHeader, 0.3 ) );
    EXPECT_EQ( read( tPath ), tHeader + "\n0.1 1 2\n0.3 3 4\n" );

    // later by one unit of the last printed digit
    tDir.write( "iv.csv", tHeader + "\n1000 1 2\n1000.000000000001 3 4\n" );
    EXPECT_TRUE( fem::resume_iv_trace( tPath, tHeader, 1000.0 ) );
    EXPECT_EQ( read( tPath ), tHeader + "\n1000 1 2\n" );

    tDir.write( "iv.csv", tHeader + "\n0.1 1 2\n0.2 3" );
    EXPECT_TRUE( fem::resume_iv_trace( tPath, tHeader, 1.0 ) );
    EXPECT_EQ( read( tPath ), tHeader + "\n0.1 1 2\n" );
    EXPECT_FALSE( std::filesystem::exists( tPath + ".tmp" ) );
}

//------------------------------------------------------------------------------

TEST( ResumeIVTrace, MovesAFileItCannotContinueAside )
{
    ScratchDir tDir( "resume_iv_trace_header" );
    const std::string tPath = tDir.path() + "iv.csv" ;
    const std::string tBody = "time I_1 U_1\n0.1 1 2\n" ;

    tDir.write( "iv.csv.1", "older" );
    tDir.write( "iv.csv", tBody );

    EXPECT_FALSE( fem::resume_iv_trace( tPath, "time I_coil U_coil", 1.0 ) );
    EXPECT_FALSE( std::filesystem::exists( tPath ) );
    EXPECT_EQ( read( tPath + ".1" ), "older" );
    EXPECT_EQ( read( tPath + ".2" ), tBody );

    uint tCount = 3 ;
    for ( const std::string tRow : { "note", "nan 1 2", "inf 1 2", "0.2x 1 2" } )
    {
        const std::string tEdited = tBody + tRow + "\n" ;
        tDir.write( "iv.csv", tEdited );
        EXPECT_FALSE( fem::resume_iv_trace( tPath, "time I_1 U_1", 1.0 ) ) << tRow ;
        EXPECT_EQ( read( tPath + "." + std::to_string( tCount++ ) ), tEdited );
    }
    EXPECT_FALSE( std::filesystem::exists( tPath + ".tmp" ) );
}
