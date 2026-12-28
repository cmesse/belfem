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
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "commtools.hpp"
#include "cl_Cell.hpp"
#include "cl_Circuit.hpp"
#include "cl_Vector.hpp"
#include "cl_Mesh.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_IWG_Maxwell.hpp"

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

    std::string
    deck( const std::string & aMeshPath, const std::string & aTimestepKeys )
    {
        return "mesh\n{\n    file : " + aMeshPath + " ;\n    unit : m ;\n}\n\n"
               "solver\n{\n"
               "    linear\n    {\n        library : mumps ;\n    }\n"
               "    nonlinear\n    {\n        tolerance : 1e-6 ;\n    }\n"
               "    timestep\n    {\n" + aTimestepKeys + "    }\n"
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

    class SpoilingCircuit : public Circuit
    {
        const std::string mReport ;

    public:

        Vector< real > * mLoad = nullptr ;

        CircuitStatus
        linearize( const Vector< real > &, Vector< real > &, Matrix< real > & ) override
        {
            // The controller calls this after the assembly and before the residual.
            if ( mLoad != nullptr ) ( *mLoad )( 0 ) = BELFEM_QUIET_NAN ;
            return CircuitStatus::Solved ;
        }

        const std::string & defect_report() const override { return mReport ; }
        index_t number_of_terminal_pairs() const override { return 0 ; }
        void set_timestep( const real ) override {}
        void set_omega( const real ) override {}
        void compute_jacobian_and_rhs() override {}
        void compute_MNA_matrix() override {}
        void shift() override {}
        void shift_back() override {}
        void solve() override {}
        real residual() const override { return 0.0 ; }
        real current( const index_t ) const override { return 0.0 ; }
        real voltage( const index_t ) const override { return 0.0 ; }
        void set_current_and_voltage( const index_t, const real, const real ) override {}
        void save_timestep() override {}
        void save_state( hid_t ) override {}
        void load_state( hid_t ) override {}
    };

    struct Solve
    {
        struct TbulkGuard
        {
            const real mSaved ;
            TbulkGuard() : mSaved( gTbulk ) { gTbulk = 77.0 ; }
            ~TbulkGuard() { gTbulk = mSaved ; }
        };

        TbulkGuard      mTbulkGuard ;
        SpoilingCircuit mCircuit ;

        std::unique_ptr< fem::MaxwellFactory > mFactory ;
        std::shared_ptr< fem::Kernel >         mKernel ;
        std::shared_ptr< fem::Controller >     mControl ;

        explicit Solve( const std::string & aDeck )
        {
            mFactory.reset( new fem::MaxwellFactory( aDeck ) );
            mKernel = mFactory->create_magnetic_kernel();
            mKernel->mesh()->field_data( "phi" ).fill( 0.0 );
            mControl = mFactory->create_controller();
            mControl->set_circuit( &mCircuit );
        }

        //! accepts without a solve and returns the step in ms
        real
        accept()
        {
            const real tStart = mControl->time();
            mControl->initialize_timestep();
            mControl->finalize( false );
            return 1000.0 * ( mControl->time() - tStart );
        }

        //! returns the attempted step in ms
        real
        reject()
        {
            const real tStart = mControl->time();
            mControl->initialize_timestep();
            const real tStep = 1000.0 * ( mControl->time() - tStart );
            mCircuit.mLoad = &mKernel->dofmgr()->rhs_vector();
            mControl->solve_coupled();
            mCircuit.mLoad = nullptr ;
            EXPECT_TRUE( mControl->reset() );
            EXPECT_DOUBLE_EQ( mControl->time(), tStart );
            return tStep ;
        }
    };
}

//------------------------------------------------------------------------------

class ControllerTimestep : public ::testing::Test
{
protected:

    std::unique_ptr< ScratchDir > mDir ;
    std::unique_ptr< WorkingDir > mWorkingDir ;

    void
    SetUp() override
    {
#ifndef BELFEM_MUMPS
        GTEST_SKIP() << "the deck asks for MUMPS" ;
#endif
        if ( comm_size() != 1 )
        {
            GTEST_SKIP() << "serial-only fixture" ;
        }
        mDir.reset( new ScratchDir( "controller_timestep" ) );
        mDir->write( "strip.msh", strip_mesh() );
        mWorkingDir.reset( new WorkingDir( mDir->path() ) );
    }

    std::unique_ptr< Solve >
    run( const std::string & aTimestepKeys )
    {
        std::unique_ptr< Solve > aRun( new Solve(
            mDir->write( "input.conf", deck( mDir->path() + "strip.msh", aTimestepKeys ) ) ) );
        aRun->mControl->load_memdump( "memdump.hdf5" );
        aRun->mKernel->dofmgr()->initialize();
        return aRun ;
    }
};

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, GrowthResumesAfterThreeAcceptedSteps )
{
    auto tRun = this->run( "initial timestep : 8 ms ;\nsimulation time : 1000 s ;\n" );

    EXPECT_NEAR( tRun->accept(),  8.0, 1e-3 );
    EXPECT_NEAR( tRun->reject(), 12.0, 1e-3 );
    EXPECT_NEAR( tRun->reject(),  6.0, 1e-3 );
    EXPECT_NEAR( tRun->accept(),  3.0, 1e-3 );
    EXPECT_NEAR( tRun->accept(),  3.0, 1e-3 );
    EXPECT_NEAR( tRun->accept(),  3.0, 1e-3 );
    EXPECT_NEAR( tRun->accept(),  3.0, 1e-3 );
    EXPECT_NEAR( tRun->accept(),  4.5, 1e-3 );
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, RetriesAtTheMinimumEndInAnError )
{
    auto tRun = this->run( "initial timestep : 3 ms ;\nminimum timestep : 1 ms ;\n"
                           "simulation time : 1000 s ;\nfloor retries : 2 ;\n" );

    EXPECT_NEAR( tRun->reject(), 3.0, 1e-3 );
    EXPECT_NEAR( tRun->reject(), 1.5, 1e-3 );
    EXPECT_NEAR( tRun->reject(), 1.0, 1e-3 );
    EXPECT_NEAR( tRun->reject(), 1.0, 1e-3 );

    EXPECT_NEAR( tRun->accept(), 1.0, 1e-3 );
    EXPECT_NEAR( tRun->reject(), 1.0, 1e-3 );
    EXPECT_NEAR( tRun->reject(), 1.0, 1e-3 );
    std::string tMessage ;
    try { tRun->reject(); } catch ( const std::exception & tError ) { tMessage = tError.what(); }
    EXPECT_NE( tMessage.find( "the timestep stayed" ), std::string::npos ) << tMessage ;
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, StepsMeetTheSavePointsAfterARejection )
{
    auto tRun = this->run( "initial timestep : 10 ms ;\nmaximum timestep : 10 ms ;\n"
                           "minimum timestep : 4 ms ;\nsave every : 10 ms ;\nsimulation time : 25 ms ;\n" );

    EXPECT_NEAR( tRun->reject(), 10.0, 1e-9 );
    EXPECT_NEAR( tRun->accept(),  5.0, 1e-9 );
    EXPECT_FALSE( tRun->mControl->save() );
    EXPECT_NEAR( tRun->reject(),  5.0, 1e-9 );

    // two equal steps to the save point, below the minimum of 4 ms
    EXPECT_NEAR( tRun->accept(),  2.5, 1e-9 );
    EXPECT_FALSE( tRun->mControl->save() );
    EXPECT_NEAR( tRun->accept(),  2.5, 1e-9 );
    EXPECT_TRUE( tRun->mControl->save() );
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, RestartKeepsTheWishAndTheLastStep )
{
    const std::string tKeys = "initial timestep : 10 ms ;\nmaximum timestep : 10 ms ;\n"
                              "save every : 12 ms ;\nsimulation time : 1000 s ;\n" ;
    {
        auto tRun = this->run( tKeys );
        EXPECT_NEAR( tRun->accept(), 6.0, 1e-9 );
        EXPECT_NEAR( tRun->reject(), 6.0, 1e-9 );
        EXPECT_NEAR( tRun->accept(), 3.0, 1e-9 );
        tRun->mControl->save_memdump( "memdump.hdf5" );
    }
    {
        // the dump keeps the halved wish, not the growth hold
        auto tRun = this->run( tKeys );
        EXPECT_NEAR( tRun->accept(), 3.0, 1e-9 );
        EXPECT_TRUE( tRun->mControl->save() );
        EXPECT_NEAR( tRun->accept(), 4.0, 1e-9 );
    }
    {
        // twice the last step before the restart
        auto tRun = this->run( "initial timestep : 10 ms ;\nminimum timestep : 10 ms ;\n"
                               "simulation time : 1000 s ;\n" );
        EXPECT_NEAR( tRun->accept(), 6.0, 1e-3 );
        EXPECT_NEAR( tRun->accept(), 9.0, 1e-3 );
    }
    {
        auto tRun = this->run( "initial timestep : 10 ms ;\nminimum timestep : 10 ms ;\n"
                               "simulation time : 1000 s ;\nadapt timestep : false ;\n" );
        EXPECT_NEAR( tRun->accept(), 10.0, 1e-9 );
    }
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, RejectionBelowTheMinimumKeepsTheStep )
{
    auto tRun = this->run( "initial timestep : 4 ms ;\nminimum timestep : 4 ms ;\n"
                           "save every : 10 ms ;\nsimulation time : 13.9 ms ;\n" );

    EXPECT_NEAR( tRun->reject(), 10.0 / 3.0, 1e-9 );
    for ( uint k = 0; k < 3; ++k )
    {
        EXPECT_NEAR( tRun->accept(), 10.0 / 3.0, 1e-9 );
    }
    EXPECT_NEAR( tRun->accept(), 1.95, 1e-9 );
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, RestartReadsTheWishNotTheStep )
{
    {
        auto tRun = this->run( "initial timestep : 4 ms ;\nmaximum timestep : 4 ms ;\n"
                               "save every : 5 ms ;\nsimulation time : 1000 s ;\n" );
        EXPECT_NEAR( tRun->accept(), 2.5, 1e-9 );
        tRun->mControl->save_memdump( "memdump.hdf5" );
    }
    auto tRun = this->run( "initial timestep : 4 ms ;\nsimulation time : 1000 s ;\n" );
    EXPECT_NEAR( tRun->accept(), 4.0, 1e-3 );
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, GrowthFollowsTheOrderOfTheNextStep )
{
    auto tRun = this->run( "initial timestep : 10 ms ;\nscheme : bdf5 ;\nsimulation time : 1.0e6 s ;\n" );

    real tLast = tRun->accept();
    for ( const real tRatio : { 1.5, 1.4, 1.2, 1.1, 1.1 } )
    {
        const real tStep = tRun->accept();
        EXPECT_NEAR( tStep / tLast, tRatio, 1e-5 );
        tLast = tStep ;
    }
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, FixedTimestepIsNotDivided )
{
    auto tRun = this->run( "initial timestep : 4 ms ;\nadapt timestep : false ;\n"
                           "save every : 6 ms ;\nsimulation time : 1000 s ;\n" );

    EXPECT_NEAR( tRun->accept(), 4.0, 1e-9 );
    EXPECT_NEAR( tRun->accept(), 4.0, 1e-9 );
    EXPECT_FALSE( tRun->mControl->save() );
    EXPECT_NEAR( tRun->accept(), 4.0, 1e-9 );
    EXPECT_TRUE( tRun->mControl->save() );
}

//------------------------------------------------------------------------------

TEST_F( ControllerTimestep, SaveIntervalMustBePositive )
{
    EXPECT_ANY_THROW( this->run( "initial timestep : 4 ms ;\nsave every : 0 ms ;\nsimulation time : 1 s ;\n" ) );
}
