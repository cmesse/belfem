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

#include "fn_FEM_resume_iv_trace.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <sstream>

#include "assert.hpp"
#include "cl_Logger.hpp"
#include "commtools.hpp"

namespace belfem
{
    namespace fem
    {
        namespace
        {
            bool
            file_present( const string & aFilename )
            {
                std::error_code tError ;
                const bool tPresent = std::filesystem::exists( aFilename, tError );
                BELFEM_ERROR( ! tError, "could not look up %s: %s",
                    aFilename.c_str(), tError.message().c_str() );
                return tPresent ;
            }

            void
            move_aside( const string & aFilename )
            {
                uint tCount = 1 ;
                string tMoved = aFilename + ".1" ;
                while ( file_present( tMoved ) )
                {
                    tMoved = aFilename + "." + std::to_string( ++tCount );
                }

                std::error_code tError ;
                std::filesystem::rename( aFilename, tMoved, tError );
                BELFEM_ERROR( ! tError, "could not move %s to %s: %s",
                    aFilename.c_str(), tMoved.c_str(), tError.message().c_str() );

                message( InfoLevel::Minimal,
                    "    %s cannot be continued by this run, moved it to %s",
                    aFilename.c_str(), tMoved.c_str() );
            }
        }

//------------------------------------------------------------------------------

        bool
        resume_iv_trace(
            const string & aFilename,
            const string & aHeader,
            const real     aTime )
        {
            BELFEM_ASSERT( comm_rank() == 0, "resume_iv_trace must be called by rank 0 only" );

            if ( ! file_present( aFilename ) )
            {
                return false ;
            }

            std::ifstream tOld( aFilename );
            BELFEM_ERROR( tOld.is_open(), "could not open %s", aFilename.c_str() );

            string tLine ;
            if ( ! std::getline( tOld, tLine ) )
            {
                BELFEM_ERROR( ! tOld.bad(), "could not read %s", aFilename.c_str() );
                return false ;
            }

            if ( tLine != aHeader )
            {
                tOld.close();
                move_aside( aFilename );
                return false ;
            }

            // round like the trace, or the row of the restart time itself could be dropped
            std::stringstream tPrinted ;
            tPrinted << std::setprecision( gIVTracePrecision ) << aTime ;
            const real tLast = std::strtod( tPrinted.str().c_str(), nullptr );

            const string tTemp = aFilename + ".tmp" ;
            std::ofstream tNew( tTemp, std::ios::trunc );
            tNew << aHeader << '\n' ;

            // a row without a newline is an interrupted write
            while ( std::getline( tOld, tLine ) && ! tOld.eof() )
            {
                char * tEnd = nullptr ;
                const real tTime = std::strtod( tLine.c_str(), &tEnd );

                if ( tEnd == tLine.c_str() || ! std::isfinite( tTime ) || ( *tEnd != ' ' && *tEnd != '\0' ) )
                {
                    tOld.close();
                    tNew.close();
                    std::error_code tIgnored ;
                    std::filesystem::remove( tTemp, tIgnored );
                    move_aside( aFilename );
                    return false ;
                }
                if ( tTime > tLast )
                {
                    break ;
                }
                tNew << tLine << '\n' ;
            }

            BELFEM_ERROR( ! tOld.bad(), "could not read %s", aFilename.c_str() );

            tOld.close();
            tNew.close();
            BELFEM_ERROR( tNew.good(), "could not write %s", tTemp.c_str() );

            std::error_code tError ;
            std::filesystem::rename( tTemp, aFilename, tError );
            BELFEM_ERROR( ! tError, "could not replace %s: %s",
                aFilename.c_str(), tError.message().c_str() );
            return true ;
        }
    }
}
