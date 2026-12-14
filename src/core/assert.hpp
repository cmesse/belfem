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

#ifndef BELFEM_ASSERT_HPP
#define BELFEM_ASSERT_HPP

#include <sstream>
#include <stdexcept>
#include <vector>

#include "typedefs.hpp"
#include "fn_sprint.hpp"

//------------------------------------------------------------------------------

// Whether BELFEM_ASSERT expands to a check at all. Owned by this header: tests
// that exercise an assertion-tier error path must guard on this macro rather
// than restate the condition as #ifndef NDEBUG, which is not equivalent when
// both NDEBUG and DEBUG are defined.
#if !defined( NDEBUG ) || defined( DEBUG )
#define BELFEM_ASSERTIONS_ACTIVE 1
#else
#define BELFEM_ASSERTIONS_ACTIVE 0
#endif

//------------------------------------------------------------------------------

namespace belfem
{
    namespace assert
    {

//------------------------------------------------------------------------------

        std::vector<std::string>
        wrap_lines(std::size_t aMaxWidth, const std::string & aLine);

//------------------------------------------------------------------------------

        void
        hatch_dragon( std::vector< std::string > & aDragon ) ;

//------------------------------------------------------------------------------

        void
        print_line(const std::vector<std::string> & aDragon, std::size_t & aCounter );

//------------------------------------------------------------------------------

        void
        print_line( const std::vector<std::string> & aDragon,
            const string & aLine, std::size_t & aCounter );

//------------------------------------------------------------------------------

        void
        print_line( const string & aLine );

//------------------------------------------------------------------------------

        void
        get_lines( const string & aWhat, std::vector< std::string > & aLines );

//------------------------------------------------------------------------------

        void
        print_errorbox(
            const std::string    & aLocation,
            const std::string    & aTask,
            const std::string    & aCheck,
            const std::vector< std::string  > & aMessage ) ;

//------------------------------------------------------------------------------

        void
        error_abort();

//------------------------------------------------------------------------------

        /**
         * A failed check throws when this flag is true and calls error_abort() otherwise.
         * By default it throws where assertions are active, at any rank count.
         * A throw preserves the failing rank's live backtrace for its debugger and
         * leaves peers inspectable. Production aborts the job because an uncaught
         * throw can leave other ranks blocked in a collective.
         * Tests set this flag after gComm.init() to catch errors in release builds.
         * The state lives in assert.cpp so a test can change the reaction of
         * already-compiled libraries as well as its own translation unit.
         */
        bool
        throw_on_error();

        void
        set_throw_on_error( const bool aValue );


//------------------------------------------------------------------------------

        /**
         * Failed checks write to syslog by default (identity "belfem", LOG_CRIT),
         * independently of throw_on_error(). Tests disable logging for expected failures.
         */
        bool
        syslog_on_error();

        void
        set_syslog_on_error( const bool aValue );

        //! write one LOG_CRIT line for the failed check ( rank + location )
        //! and one per message line ( rank only ); LOG_PID identifies
        //! processes, not ranks.
        //! Normal control flow only — syslog() is not async-signal-safe,
        //! so this must never be called from a signal handler
        void
        log_to_syslog(
                const std::string & aLocation,
                const std::string & aCheck,
                const std::vector< std::string > & aMessage );

//------------------------------------------------------------------------------

        template< typename Exception >
        void
        error(
                const std::string    & aLocation,
                const std::string    & aTask,
                const std::string    & aCheck,
                const Exception & aException = Exception()
        )
        {

            std::istringstream tExceptionMessage( aException.what() );
            std::string  tExceptionLine ;


            std::vector< std::string  > tMessage ;
            while ( std::getline( tExceptionMessage, tExceptionLine) )
            {
                tMessage.push_back( tExceptionLine );
            }

            print_errorbox( aLocation, aTask, aCheck, tMessage );

            // the syslog hook sits before the reaction branch, and it must
            // stay there: a debug build still throws ( that is the daily gdb /
            // make check path, serial or parallel ), so an abort-only
            // placement would go silent exactly where a developer reads the
            // message
            if ( syslog_on_error() )
            {
                log_to_syslog( aLocation, aCheck, tMessage );
            }

            if ( throw_on_error() )
            {
                throw aException;
            }

            error_abort();
        }

//------------------------------------------------------------------------------

        std::string
        extract_function_name( const std::string & aPrettyFunction );

//------------------------------------------------------------------------------

        template < typename ... Args >
        void
        belfem_assert(
                const std::string & aFile,
                const std::size_t & aLine,
                const std::string & aFunction,
                const std::string & aCheck,
                const Args ...      aArgs )
        {
            std::stringstream tLocation;

            // get the basename (deliberately not including stringtools here)
            // find last entry of directory delimeter
            tLocation <<  aFile.substr( aFile.find_last_of("/\\") + 1 ) << " (line " << aLine << ")";

            std::stringstream tTask;
            tTask << "complete call to function " << extract_function_name( aFunction ) << "()";

            std::stringstream tReason;
            tReason << "Assertion " << aCheck << " failed.";

            // format output message
            std::string tMessage = belfem::sprint( aArgs ... );

            belfem::assert::error(
                    tLocation.str(),
                    tTask.str(),
                    tReason.str(),
                    std::runtime_error( tMessage.c_str() ) );
        }


//------------------------------------------------------------------------------
    } /* namespace assert */
} /* namespace belfem */

//------------------------------------------------------------------------------

#if BELFEM_ASSERTIONS_ACTIVE
#define BELFEM_ASSERT( aCheck, ... ) \
    do \
    { \
        if ( ! ( aCheck ) ) \
        { \
            belfem::assert::belfem_assert(  \
                __FILE__, \
                __LINE__, \
                __PRETTY_FUNCTION__, \
                #aCheck, \
                __VA_ARGS__ \
                ); \
        } \
    } while ( false )
#else
#define BELFEM_ASSERT( aCheck, ... )
#endif

//---------------------------------------------------------------------------

#define BELFEM_ERROR( aCheck, ... ) \
    do \
    { \
        if ( ! ( aCheck ) ) \
        { \
            belfem::assert::belfem_assert(  \
                __FILE__, \
                __LINE__, \
                __PRETTY_FUNCTION__, \
                #aCheck, \
                __VA_ARGS__ \
                ); \
        } \
    } while ( false )

//------------------------------------------------------------------------------

#endif //BELFEM_ASSERT_HPP
