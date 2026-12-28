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

#ifndef BELFEM_TEST_PERIODIC_TAPE_HPP
#define BELFEM_TEST_PERIODIC_TAPE_HPP

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "commtools.hpp"

namespace belfem
{
namespace test
{
    // a fresh working directory under the test temp directory, removed on scope exit
    class ScratchDir
    {
        std::string           mPath ;
        std::filesystem::path mPrevious ;

    public:

        ScratchDir()
        {
            std::string tTemplate = ::testing::TempDir() + "periodic_thin_shell_XXXXXX" ;
            if ( mkdtemp( tTemplate.data() ) == nullptr )
            {
                throw std::runtime_error( "could not create a directory from " + tTemplate );
            }
            mPath = tTemplate + "/" ;
            mPrevious = std::filesystem::current_path();
            std::filesystem::current_path( mPath );
        }

        ScratchDir( const ScratchDir & ) = delete ;
        ScratchDir( ScratchDir && ) = delete ;
        ScratchDir & operator=( const ScratchDir & ) = delete ;
        ScratchDir & operator=( ScratchDir && ) = delete ;

        ~ScratchDir()
        {
            std::error_code tIgnored ;
            std::filesystem::current_path( mPrevious, tIgnored );
            std::filesystem::remove_all( mPath, tIgnored );
        }

        std::string
        write( const std::string & aName, const std::string & aBody ) const
        {
            std::ofstream tFile( mPath + aName );
            tFile << aBody ;
            if ( ! tFile ) throw std::runtime_error( "could not write " + aName );
            return mPath + aName ;
        }
    };

    const real gPeriod = 4.0 ; // [mm]

    // periodic_tape_tet4 [mm], twisted by aTwist [rad] over the period; exchanging the ids 1 and 38 turns slave cap edges
    inline std::string
    box_mesh( const real aTwist, const bool aExchange )
    {
        std::ifstream tFile( std::string( BELFEM_TEST_MESHES ) + "/periodic_tape_tet4.msh" );
        if ( ! tFile ) throw std::runtime_error( "could not read periodic_tape_tet4.msh" );

        auto tID = [ aExchange ]( const id_t aID ) -> id_t
        {
            if ( ! aExchange ) return aID ;
            return aID == 1 ? 38 : aID == 38 ? 1 : aID ;
        };

        std::ostringstream aText ;
        aText.precision( 15 );
        std::string tLine ;
        std::string tSection ;

        while ( std::getline( tFile, tLine ) )
        {
            if ( tLine[ 0 ] == '$' ) tSection = tLine ;

            std::istringstream tWords( tLine );
            id_t tNode ;
            real x, y, z ;
            id_t tElement, tType, tNumTags, tTag ;

            if ( tSection == "$Nodes" && tWords >> tNode >> x >> y >> z )
            {
                const real c = std::cos( aTwist * z / gPeriod );
                const real s = std::sin( aTwist * z / gPeriod );
                aText << tID( tNode ) << " " << c * x - s * y << " " << s * x + c * y << " " << z << "\n" ;
            }
            else if ( tSection == "$Elements" && tWords >> tElement >> tType >> tNumTags )
            {
                aText << tElement << " " << tType << " " << tNumTags ;
                for ( id_t k=0; k<tNumTags; ++k )
                {
                    tWords >> tTag ;
                    aText << " " << tTag ;
                }
                while ( tWords >> tNode ) aText << " " << tID( tNode );
                aText << "\n" ;
            }
            else
            {
                aText << tLine << "\n" ;
            }
        }
        return aText.str() ;
    }

    const char * const gDeck =
        "mesh\n{\n    file : box.msh ;\n    unit : mm ;\n}\n\n"
        "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n"
        "    nonlinear\n    {\n        tolerance : 1e-10 ;\n    }\n"
        "    timestep\n    {\n        initial timestep : 1 ms ;\n        simulation time : 2 ms ;\n    }\n}\n\n"
        "materials\n{\n"
        "    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n"
        "    buffer\n    {\n        builtin : magnesia ;\n    }\n}\n\n"
        "layers : tape\n{\n    copper : 20 mum ;\n    copper : 2 mum ;\n"
        "    buffer : 1 mum ;\n    copper : 20 mum ;\n}\n\n"
        "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
        "topology\n{\n"
        "    thinshell : tape\n    {\n        sidesets : 32 ;\n    }\n"
        "    air\n    {\n        blocks : 1, 2 ;\n    }\n"
        "    curves\n    {\n        1 : 1 @ 32 ;\n        2 : 41 @ 32 ;\n    }\n"
        "    periodic\n    {\n        source : 1, 2, 4 ;\n        target : 9, 10, 28 ;\n    }\n}\n\n"
        "boundary conditions\n{\n    current\n    {\n"
        "        input curves : [1] ;\n        output curves : [2] ;\n"
        "        type : constant ;\n        amplitude : 1 A ;\n    }\n}\n" ;

    inline std::string
    without_buffer( std::string aDeck )
    {
        const std::string tLayer = "    buffer : 1 mum ;\n" ;
        aDeck.replace( aDeck.find( tLayer ), tLayer.size(), "    copper : 1 mum ;\n" );
        return aDeck ;
    }

    // the deck for the mesh periodic_two_tapes_tet4
    inline std::string
    two_tape_deck( const std::string & aShells )
    {
        std::string aDeck = gDeck ;
        auto tReplace = [ & ]( const std::string & aOld, const std::string & aNew )
        {
            aDeck.replace( aDeck.find( aOld ), aOld.size(), aNew );
        };
        tReplace( "    thinshell : tape\n    {\n        sidesets : 32 ;\n    }\n", aShells );
        tReplace( "blocks : 1, 2 ;", "blocks : 1, 2, 3, 4, 5, 6 ;" );
        tReplace( "1 : 1 @ 32 ;", "1 : 1 @ 37 ;" );
        tReplace( "2 : 41 @ 32 ;", "2 : 78 @ 69 ;" );
        tReplace( "source : 1, 2, 4 ;", "source : 1, 2, 5 ;" );
        tReplace( "target : 9, 10, 28 ;", "target : 563, 567, 106 ;" );
        tReplace( "homology\n", "layers : tape2\n{\n    copper : 20 mum ;\n    copper : 2 mum ;\n"
                                "    buffer : 1 mum ;\n    copper : 20 mum ;\n}\n\nhomology\n" );
        return aDeck ;
    }

    const uint gNumLevels = 5 ;

    inline bool
    can_run()
    {
#ifndef BELFEM_MUMPS
        return false ;
#else
        return comm_size() == 1 ;
#endif
    }

    // makes a rewrite within the same second visible
    inline std::filesystem::file_time_type
    backdate( const std::string & aFile )
    {
        std::filesystem::last_write_time( aFile, std::filesystem::last_write_time( aFile ) - std::chrono::hours( 1 ) );
        return std::filesystem::last_write_time( aFile );
    }

    // the message of a refusal, empty if there was none
    template< typename F >
    std::string
    refusal( F && aCall )
    {
        try
        {
            aCall();
        }
        catch ( const std::runtime_error & aError )
        {
            return aError.what();
        }
        return "" ;
    }
}
}

#endif // BELFEM_TEST_PERIODIC_TAPE_HPP
