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
#include "cl_Matrix.hpp"
#include "cl_Mesh.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_IWG_Maxwell.hpp"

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

    //! .msh 2.2 text; both element tags are the group id
    class GridMesh
    {
        const uint mNx ;
        const uint mNy ;
        id_t mCount = 0 ;
        std::string mElements ;

    public:

        GridMesh( const uint aNx, const uint aNy ) : mNx( aNx ), mNy( aNy ) {}

        id_t
        node( const uint aI, const uint aJ ) const
        {
            return 1 + aI + ( mNx + 1 ) * aJ ;
        }

        void
        add( const uint aGmshType, const id_t aTag, const Cell< id_t > & aNodes )
        {
            mElements += std::to_string( ++mCount ) + " " + std::to_string( aGmshType ) + " 2 "
                       + std::to_string( aTag ) + " " + std::to_string( aTag );
            for ( id_t tNode : aNodes )
            {
                mElements += " " + std::to_string( tNode );
            }
            mElements += "\n" ;
        }

        void
        add_cell( const uint aI, const uint aJ, const id_t aBlock )
        {
            this->add( 2, aBlock, { node( aI, aJ ), node( aI + 1, aJ ), node( aI + 1, aJ + 1 ) } );
            this->add( 2, aBlock, { node( aI, aJ ), node( aI + 1, aJ + 1 ), node( aI, aJ + 1 ) } );
        }

        std::string
        text() const
        {
            std::string tNodes ;
            for ( uint j = 0; j <= mNy; ++j )
            {
                for ( uint i = 0; i <= mNx; ++i )
                {
                    tNodes += std::to_string( node( i, j ) ) + " "
                            + std::to_string( i ) + " " + std::to_string( j ) + " 0\n" ;
                }
            }
            return "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n"
                 + std::to_string( ( mNx + 1 ) * ( mNy + 1 ) ) + "\n" + tNodes
                 + "$EndNodes\n$Elements\n" + std::to_string( mCount ) + "\n" + mElements
                 + "$EndElements\n" ;
        }
    };

    //! copper block 2 between the air blocks 1 and 3
    std::string
    strip_mesh()
    {
        GridMesh tMesh( 5, 2 );
        for ( uint j = 0; j < 2; ++j )
        {
            for ( uint i = 0; i < 5; ++i )
            {
                tMesh.add_cell( i, j, i < 2 ? 1 : ( i == 2 ? 2 : 3 ) );
            }
        }
        for ( uint j = 0; j < 2; ++j )
        {
            tMesh.add( 1, 24, { tMesh.node( 0, j ), tMesh.node( 0, j + 1 ) } );
            tMesh.add( 1, 25, { tMesh.node( 5, j ), tMesh.node( 5, j + 1 ) } );
            tMesh.add( 1, 26, { tMesh.node( 2, j ), tMesh.node( 2, j + 1 ) } );
            tMesh.add( 1, 27, { tMesh.node( 3, j ), tMesh.node( 3, j + 1 ) } );
        }
        tMesh.add( 15, 11, { tMesh.node( 4, 1 ) } );
        return tMesh.text();
    }

    //! copper block 2 inside the air block 1
    std::string
    wire_mesh()
    {
        GridMesh tMesh( 5, 5 );
        for ( uint j = 0; j < 5; ++j )
        {
            for ( uint i = 0; i < 5; ++i )
            {
                tMesh.add_cell( i, j, i == 2 && j == 2 ? 2 : 1 );
            }
        }
        for ( uint k = 0; k < 5; ++k )
        {
            tMesh.add( 1, 24, { tMesh.node( k, 0 ), tMesh.node( k + 1, 0 ) } );
            tMesh.add( 1, 25, { tMesh.node( 5, k ), tMesh.node( 5, k + 1 ) } );
            tMesh.add( 1, 26, { tMesh.node( k, 5 ), tMesh.node( k + 1, 5 ) } );
            tMesh.add( 1, 27, { tMesh.node( 0, k ), tMesh.node( 0, k + 1 ) } );
        }

        // these line elements couple the copper to the air
        tMesh.add( 1, 28, { tMesh.node( 2, 2 ), tMesh.node( 3, 2 ) } );
        tMesh.add( 1, 28, { tMesh.node( 3, 2 ), tMesh.node( 3, 3 ) } );
        tMesh.add( 1, 28, { tMesh.node( 3, 3 ), tMesh.node( 2, 3 ) } );
        tMesh.add( 1, 28, { tMesh.node( 2, 3 ), tMesh.node( 2, 2 ) } );

        tMesh.add( 15, 11, { tMesh.node( 1, 1 ) } );
        return tMesh.text();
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

    std::string
    wire_deck( const std::string & aMeshPath )
    {
        return "mesh\n{\n    file : " + aMeshPath + " ;\n    unit : mm ;\n}\n\n"
               "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n"
               "    nonlinear\n    {\n        tolerance : 1e-10 ;\n        algorithm : Newton ;\n    }\n"
               "    timestep\n    {\n        initial timestep : 1 ms ;\n        maximum timestep : 1 ms ;\n"
               "        adapt timestep : false ;\n        simulation time : 1 s ;\n    }\n}\n\n"
               "materials\n{\n    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n}\n\n"
               "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
               "topology\n{\n    air\n    {\n        blocks : 1 ;\n    }\n"
               "    conductor\n    {\n        blocks : 2 ;\n        material : copper ;\n    }\n}\n\n"
               "boundary conditions\n{\n    current\n    {\n        input terminal : 2 ;\n        type : sine ;\n"
               "        amplitude : 100 A ;\n        period : 20 ms ;\n    }\n"
               "    gauge\n    {\n        nodes : 11 ;\n        type : constant ;\n        amplitude : 0 ;\n    }\n}\n" ;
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

//------------------------------------------------------------------------------

TEST( WarmRestart, VoltageOfTheFirstStepHasItsInductivePart )
{
#ifndef BELFEM_MUMPS
    GTEST_SKIP() << "the deck asks for MUMPS" ;
#endif
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    ScratchDir tDir( "warm_restart_voltage" );
    tDir.write( "wire.msh", wire_mesh() );
    const std::string tDeck = tDir.write( "input.conf", wire_deck( tDir.path() + "wire.msh" ) );
    const std::string tDump = tDir.path() + "memdump.hdf5" ;

    WorkingDir tWorkingDir( tDir.path() );

    // returns I and U by row; a nonzero aDumpAt is the step to dump
    auto tRunSteps = [ & ]( const uint aSteps, const uint aDumpAt )
    {
        Solve tRun( tDeck );
        auto * tIWG = static_cast< fem::IWG_Maxwell * >( tRun.mKernel->dofmgr()->iwg() );
        Vector< real > tCurrent( 1, BELFEM_EPS );
        tIWG->set_currents( tCurrent );
        tRun.mControl->load_memdump( tDump );

        Matrix< real > tIU( 2, aSteps );
        for ( uint k = 0; k < aSteps; ++k )
        {
            tRun.mControl->initialize_timestep();
            tCurrent( 0 ) = tRun.mFactory->current_BCs()( 0 )->value();
            tIWG->set_currents( tCurrent );
            tRun.mControl->solve_coupled();
            if ( tRun.mControl->reset() )
            {
                throw std::runtime_error( "the timestep was rejected" );
            }
            tRun.mControl->finalize( true );
            tRun.mControl->save_IV( "" );

            tIU( 0, k ) = tRun.mKernel->mesh()->global_variable( "I_1" )->value();
            tIU( 1, k ) = tRun.mKernel->mesh()->global_variable( "U_1" )->value();

            if ( k + 1 == aDumpAt )
            {
                tRun.mControl->save_memdump( tDump );
            }
        }
        return tIU ;
    };

    const Matrix< real > tFull = tRunSteps( 4, 3 );
    const Matrix< real > tRestarted = tRunSteps( 1, 0 );

    EXPECT_NEAR( tRestarted( 1, 0 ), tFull( 1, 3 ), 1e-9 * tFull( 1, 3 ) );

    // fit U = R I + L dI on steps 2 and 3 to predict step 1
    const real d1 = tFull( 0, 0 );
    const real d2 = tFull( 0, 1 ) - tFull( 0, 0 );
    const real d3 = tFull( 0, 2 ) - tFull( 0, 1 );
    const real tDet = tFull( 0, 1 ) * d3 - tFull( 0, 2 ) * d2 ;
    const real R = ( tFull( 1, 1 ) * d3 - tFull( 1, 2 ) * d2 ) / tDet ;
    const real L = ( tFull( 0, 1 ) * tFull( 1, 2 ) - tFull( 0, 2 ) * tFull( 1, 1 ) ) / tDet ;
    EXPECT_GT( L * d1, 0.1 * tFull( 1, 0 ) );
    EXPECT_NEAR( tFull( 1, 0 ), R * tFull( 0, 0 ) + L * d1, 1e-3 * tFull( 1, 0 ) );
}

//------------------------------------------------------------------------------

TEST( WarmRestart, SaveIVKeepsTheOhmicPowerOfTheStep )
{
#ifndef BELFEM_MUMPS
    GTEST_SKIP() << "the deck asks for MUMPS" ;
#endif
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    ScratchDir tDir( "warm_restart_dotq" );
    tDir.write( "wire.msh", wire_mesh() );
    const std::string tDeck = tDir.write( "input.conf", wire_deck( tDir.path() + "wire.msh" ) );

    WorkingDir tWorkingDir( tDir.path() );

    Solve tRun( tDeck );
    auto * tIWG = static_cast< fem::IWG_Maxwell * >( tRun.mKernel->dofmgr()->iwg() );
    Vector< real > tCurrent( 1, BELFEM_EPS );
    tIWG->set_currents( tCurrent );
    tRun.mControl->load_memdump( tDir.path() + "memdump.hdf5" );

    tRun.mControl->initialize_timestep();
    tCurrent( 0 ) = tRun.mFactory->current_BCs()( 0 )->value();
    tIWG->set_currents( tCurrent );
    tRun.mControl->solve_coupled();
    ASSERT_FALSE( tRun.mControl->reset() );
    tRun.mControl->finalize( true );

    real & tDotQ = tRun.mKernel->mesh()->global_variable( "dotQ" )->value();
    const real tStep = tDotQ ;
    ASSERT_GT( tStep, 0.0 );

    // reference: the step's last assembly, at the fields the certified exit committed
    for ( uint k = 0; k < 2; ++k )
    {
        tDotQ = -1.0 ;
        tRun.mControl->save_IV( "" );
        EXPECT_NEAR( tDotQ, tStep, 1e-12 * tStep );
    }
}
