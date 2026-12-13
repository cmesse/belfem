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
 * A warm restart continues the Exodus frame numbering after the last frame the
 * dumped run wrote, instead of writing that frame again, and it keeps the rows of
 * the current-voltage trace up to the restart time.
 */

#include <gtest/gtest.h>
#include <algorithm>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "commtools.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Mesh.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Controller.hpp"

using namespace belfem;

namespace
{
    // a unique temp directory, removed recursively on scope exit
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

    // the working directory for one scope, restored on exit
    class WorkingDir
    {
        std::filesystem::path mPrevious ;

    public:

        explicit WorkingDir( const std::string & aPath ) :
            mPrevious( std::filesystem::current_path() )
        {
            std::filesystem::current_path( aPath );
        }

        WorkingDir( const WorkingDir & ) = delete ;
        WorkingDir( WorkingDir && ) = delete ;
        WorkingDir & operator=( const WorkingDir & ) = delete ;
        WorkingDir & operator=( WorkingDir && ) = delete ;

        ~WorkingDir()
        {
            std::error_code tIgnored ;
            std::filesystem::current_path( mPrevious, tIgnored );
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

    const uint gNx = 5 ;
    const uint gNy = 2 ;

    //! test_AutoPinGauge.cpp's strip: air blocks 1 and 3, copper block 2, point element 11
    std::string
    strip_mesh()
    {
        auto tNodeID = []( const uint aI, const uint aJ ) -> id_t
        {
            return 1 + aI + ( gNx + 1 ) * aJ ;
        };

        std::string tNodes ;
        for ( uint j = 0; j <= gNy; ++j )
        {
            for ( uint i = 0; i <= gNx; ++i )
            {
                tNodes += std::to_string( tNodeID( i, j ) ) + " "
                        + std::to_string( i ) + " " + std::to_string( j ) + " 0\n" ;
            }
        }

        // one .msh 2.2 element line; both tags are the group id
        id_t tID = 1 ;
        std::string tElements ;
        auto tLine = [ & ]( const uint aGmshType, const id_t aTag, const Cell< id_t > & aNodes )
        {
            tElements += std::to_string( tID++ ) + " " + std::to_string( aGmshType ) + " 2 "
                       + std::to_string( aTag ) + " " + std::to_string( aTag );
            for ( id_t tNode : aNodes )
            {
                tElements += " " + std::to_string( tNode );
            }
            tElements += "\n" ;
        };

        for ( uint j = 0; j < gNy; ++j )
        {
            for ( uint i = 0; i < gNx; ++i )
            {
                const id_t tBlock = i < 2 ? 1 : ( i == 2 ? 2 : 3 );
                tLine( 2, tBlock, { tNodeID( i, j ), tNodeID( i + 1, j ), tNodeID( i + 1, j + 1 ) } );
                tLine( 2, tBlock, { tNodeID( i, j ), tNodeID( i + 1, j + 1 ), tNodeID( i, j + 1 ) } );
            }
        }
        for ( uint j = 0; j < gNy; ++j )
        {
            tLine( 1, 24, { tNodeID( 0, j ), tNodeID( 0, j + 1 ) } );
            tLine( 1, 25, { tNodeID( gNx, j ), tNodeID( gNx, j + 1 ) } );
        }
        tLine( 15, 11, { tNodeID( 4, 1 ) } );

        return "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n"
             + std::to_string( ( gNx + 1 ) * ( gNy + 1 ) ) + "\n" + tNodes
             + "$EndNodes\n$Elements\n"
             + std::to_string( tID - 1 ) + "\n" + tElements
             + "$EndElements\n" ;
    }

    //! test_AutoPinGauge.cpp's deck with its constant gauge, plus the controller's solver keys
    std::string
    deck( const std::string & aMeshPath )
    {
        return "mesh\n{\n    file : " + aMeshPath + " ;\n    unit : m ;\n}\n\n"
               "solver\n{\n"
               "    linear\n    {\n        library : mumps ;\n    }\n"
               "    nonlinear\n    {\n        tolerance : 1e-6 ;\n    }\n"
               "    timestep\n    {\n        initial timestep : 1 ms ;\n"
               "        simulation time : 1 s ;\n    }\n"
               "}\n\n"
               "materials\n{\n    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n}\n\n"
               "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
               "topology\n{\n"
               "    air\n    {\n        blocks : 1, 3 ;\n    }\n"
               "    conductor\n    {\n        blocks : 2 ;\n        material : copper ;\n    }\n"
               "}\n\n"
               "boundary conditions\n{\n"
               "    gauge\n    {\n        nodes     : 11 ;\n        type      : constant ;\n        amplitude : 0 ;\n    }\n"
               "}\n" ;
    }

    // isolate the fixture from the global bulk temperature of other tests
    struct Solve
    {
        struct TbulkGuard
        {
            const real mSaved ;
            TbulkGuard() : mSaved( gTbulk ) { gTbulk = 77.0 ; }
            ~TbulkGuard() { gTbulk = mSaved ; }
        };

        TbulkGuard mTbulkGuard ;

        std::unique_ptr< fem::MaxwellFactory > mFactory ;
        std::shared_ptr< fem::Kernel >         mKernel ;
        std::shared_ptr< fem::Controller >     mControl ;

        explicit Solve( const std::string & aDeck )
        {
            mFactory.reset( new fem::MaxwellFactory( aDeck ) );
            mKernel = mFactory->create_magnetic_kernel();
            mKernel->mesh()->field_data( "phi" ).fill( 0.0 );
            mControl = mFactory->create_controller();
        }
    };
}

//------------------------------------------------------------------------------

TEST( WarmRestart, FirstFrameFollowsTheDumpedFrame )
{
#ifndef BELFEM_EXODUS
    GTEST_SKIP() << "the frames are written through Exodus" ;
#endif
#ifndef BELFEM_MUMPS
    GTEST_SKIP() << "the deck asks for MUMPS" ;
#endif
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    ScratchDir tDir( "warm_restart_frame" );
    tDir.write( "strip.msh", strip_mesh() );
    const std::string tDeck   = tDir.write( "input.conf", deck( tDir.path() + "strip.msh" ) );
    const std::string tDump   = tDir.path() + "memdump.hdf5" ;
    const std::string tExodus = tDir.path() + "frames.e-s" ;

    WorkingDir tWorkingDir( tDir.path() );

    // Write fewer frames than time steps to distinguish the two counters.
    {
        Solve tRun( tDeck );
        tRun.mControl->load_memdump( tDump );

        // a cold run initializes at its first assembly; this one never assembles
        tRun.mKernel->dofmgr()->initialize();

        for ( uint tStep = 1; tStep <= 4; ++tStep )
        {
            tRun.mControl->initialize_timestep();
            if ( tStep >= 3 )
            {
                tRun.mControl->save( tExodus );
            }
        }
        tRun.mControl->save_memdump( tDump );
    }

    const bool tHaveFrame2 = std::filesystem::exists( tExodus + ".00002" );
    const bool tHaveFrame3 = std::filesystem::exists( tExodus + ".00003" );

    uint tRestartedStep = 0 ;
    bool tWroteFrame3 = false ;
    {
        Solve tRun( tDeck );
        tRun.mControl->load_memdump( tDump );

        tRun.mControl->initialize_timestep();
        tRestartedStep = tRun.mKernel->mesh()->time_step();

        tRun.mControl->save( tExodus );
        tWroteFrame3 = std::filesystem::exists( tExodus + ".00003" );
    }

    ASSERT_TRUE( tHaveFrame2 );
    ASSERT_FALSE( tHaveFrame3 );
    EXPECT_EQ( tRestartedStep, 3u );
    EXPECT_TRUE( tWroteFrame3 );
}

//------------------------------------------------------------------------------

TEST( WarmRestart, SaveIVContinuesTheTraceOfTheDumpedRun )
{
#ifndef BELFEM_MUMPS
    GTEST_SKIP() << "the deck asks for MUMPS" ;
#endif
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    ScratchDir tDir( "warm_restart_trace" );
    tDir.write( "strip.msh", strip_mesh() );
    const std::string tDeck  = tDir.write( "input.conf", deck( tDir.path() + "strip.msh" ) );
    const std::string tDump  = tDir.path() + "memdump.hdf5" ;
    const std::string tTrace = tDir.path() + "iv.csv" ;

    WorkingDir tWorkingDir( tDir.path() );

    // no solve: the trimming depends on the times only
    auto tStep = []( Solve & aRun )
    {
        aRun.mControl->initialize_timestep();
        aRun.mControl->finalize( true );
    };

    std::string tAtTheDump ;
    {
        Solve tRun( tDeck );
        tRun.mControl->load_memdump( tDump );
        tRun.mKernel->dofmgr()->initialize();
        for ( uint k = 0; k < 2; ++k )
        {
            tStep( tRun );
            tRun.mControl->save_IV( tTrace );
        }
        tRun.mControl->save_memdump( tDump );
        tAtTheDump = read( tTrace );

        // interrupted between the trace and the dump
        tStep( tRun );
        tRun.mControl->save_IV( tTrace );
    }
    ASSERT_GT( read( tTrace ).size(), tAtTheDump.size() );

    {
        Solve tRun( tDeck );
        tRun.mControl->load_memdump( tDump );
        for ( uint k = 0; k < 2; ++k )
        {
            tStep( tRun );
            tRun.mControl->save_IV( tTrace );
        }
    }

    const std::string tFinal = read( tTrace );
    EXPECT_EQ( tFinal.substr( 0, tAtTheDump.size() ), tAtTheDump );
    EXPECT_EQ( std::count( tFinal.begin(), tFinal.end(), '\n' ),
               std::count( tAtTheDump.begin(), tAtTheDump.end(), '\n' ) + 2 );
}
