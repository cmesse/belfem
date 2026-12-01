/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * File-mode tests of belfem::Logger.
 */

#include <gtest/gtest.h>

#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <unistd.h>

#include "typedefs.hpp"
#include "cl_Logger.hpp"

namespace
{
    //! owns an absolute scratch log file under the gtest temp directory; the
    //! pid keeps concurrent runs apart.
    class ScopedLogFile
    {
        const std::string mPath ;

    public:

        explicit ScopedLogFile( const std::string & aName ) :
                mPath( ::testing::TempDir() + "belfem_test_logger_" + aName
                       + "_" + std::to_string( ( long ) getpid() ) + ".log" )
        {
        }

        ~ScopedLogFile()
        {
            std::remove( mPath.c_str() );
        }

        const std::string &
        path() const
        {
            return mPath ;
        }
    };

    //! reads the file back; the Logger must already be destroyed. An unopenable
    //! file returns a marker no case expects.
    std::string
    read_log( const std::string & aPath )
    {
        std::ifstream tFile( aPath.c_str(), std::ios::binary );
        if ( ! tFile.is_open() )
        {
            return "<log file could not be opened>" ;
        }
        std::ostringstream tBuffer ;
        tBuffer << tFile.rdbuf();
        return tBuffer.str();
    }
}

// =============================================================================
// what reaches the file
// =============================================================================

TEST( Logger, PercentSequencesSurviveTheStringRoute )
{
    // arbitrary text passes unchanged only as a "%s" argument, and the logger
    // must never use the formatted text as a format.
    const ScopedLogFile tFile( "percent" );

    {
        belfem::Logger tLog( belfem::InfoLevel::Default, tFile.path() );
        tLog.message( belfem::InfoLevel::Minimal, "%s", "50% of %s and %d" );
    }

    EXPECT_EQ( read_log( tFile.path() ), std::string( "50% of %s and %d\n" ) );
}

TEST( Logger, FormatRouteExpandsArguments )
{
    // a format with arguments is expanded; "%%" yields a literal percent sign
    const ScopedLogFile tFile( "format" );

    {
        belfem::Logger tLog( belfem::InfoLevel::Default, tFile.path() );
        tLog.message( belfem::InfoLevel::Minimal, "%d%%", 50 );
    }

    EXPECT_EQ( read_log( tFile.path() ), std::string( "50%\n" ) );
}

// =============================================================================
// what does not reach the file
// =============================================================================

TEST( Logger, LevelFilterWritesNothing )
{
    // a message above the logger's level is dropped before formatting
    const ScopedLogFile tFile( "level" );

    {
        belfem::Logger tLog( belfem::InfoLevel::Default, tFile.path() );
        tLog.message( belfem::InfoLevel::Everything, "%s", "must not appear" );
    }

    EXPECT_TRUE( read_log( tFile.path() ).empty() );
}

TEST( Logger, MessageAtTheLoggersOwnLevelIsWritten )
{
    // the filter is inclusive
    const ScopedLogFile tFile( "equal" );

    {
        belfem::Logger tLog( belfem::InfoLevel::Default, tFile.path() );
        tLog.message( belfem::InfoLevel::Default, "%s", "at the boundary" );
    }

    EXPECT_EQ( read_log( tFile.path() ), std::string( "at the boundary\n" ) );
}
