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
 * A tape in air that crosses both period planes: every layer node and every
 * cap edge must be tied, and the potential of the buffer may jump over the
 * period by one value.
 */

#include <gtest/gtest.h>
#include <cmath>
#include <filesystem>
#include <functional>
#include <map>
#include <memory>
#include <set>
#include <string>

#include "typedefs.hpp"
#include "commtools.hpp"
#include "cl_Cell.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_Edge.hpp"
#include "cl_Element.hpp"
#include "cl_Block.hpp"
#include "cl_ThinShell.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_IWG.hpp"
#include "cl_IWG_Timestep.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_ThermalFactory.hpp"
#include "cl_Mesh_Periodicity.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_Mesh_BfmFile.hpp"
#include "hdf5_tools.hpp"
#include "support/periodic_tape.hpp"

#ifdef BELFEM_HDF5

using namespace belfem;
using namespace belfem::test;

namespace
{
    // the deck for the mesh periodic_wire_tet4: a copper wire through the box, no shell
    const char * gWireDeck =
        "mesh\n{\n    file : wire.msh ;\n    unit : mm ;\n}\n\n"
        "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n"
        "    nonlinear\n    {\n        tolerance : 1e-10 ;\n    }\n"
        "    timestep\n    {\n        initial timestep : 1 ms ;\n        simulation time : 2 ms ;\n    }\n}\n\n"
        "materials\n{\n"
        "    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n}\n\n"
        "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
        "topology\n{\n"
        "    air\n    {\n        blocks : 2 ;\n    }\n"
        "    conductor\n    {\n        blocks : 1 ;\n        material : copper ;\n    }\n"
        "    periodic\n    {\n        source : 1, 2, 3 ;\n        target : 19, 20, 24 ;\n    }\n}\n\n"
        "boundary conditions\n{\n    current\n    {\n"
        "        input terminals : 1 ;\n        output terminals : 30 ;\n"
        "        type : constant ;\n        amplitude : 1 A ;\n    }\n}\n" ;

    struct Geometry
    {
        real mTwist ;          // [rad]
        real mPeriod ;         // [mm]
        uint mNumTapes ;       // a second tape has y > 0 on the master plane
        uint mNumCapNodes ;    // per tape
    };

    // the value of a dof for arbitrary values of the free ones
    real
    value( fem::Dof * aDof )
    {
        if ( ! aDof->is_hanging() ) return std::sin( ( real ) aDof->id() );

        real aValue = 0.0 ;
        for ( uint s=0; s<aDof->number_of_sources(); ++s )
        {
            EXPECT_FALSE( aDof->source( s )->is_hanging() );
            aValue += aDof->weight( s ) * std::sin( ( real ) aDof->source( s )->id() );
        }
        return aValue ;
    }

    void
    check_ties( Mesh * aMesh, fem::DofManager * aField, const Geometry & aGeometry )
    {
        auto tPhi = [ & ]( mesh::Node * aNode ) -> fem::Dof *
        {
            return aField->dof( aField->calculate_dof_id( aNode, aField->iwg()->doftype( "phi" ) ) );
        };
        auto tH = [ & ]( mesh::Edge * aEdge ) -> fem::Dof *
        {
            return aField->dof( aField->calculate_dof_id( aEdge, aField->iwg()->doftype( "edge_h" ) ) );
        };

        // an extruded node is at most the thickness of the tape off its plane
        const real tLength = aGeometry.mPeriod * 1e-3 ;
        const real tNear   = 50e-6 ;
        const real c = std::cos( aGeometry.mTwist );
        const real s = std::sin( aGeometry.mTwist );

        auto tSide = [ & ]( mesh::Node * aNode ) -> int
        {
            if ( std::abs( aNode->z() ) < tNear ) return 0 ;
            return std::abs( aNode->z() - tLength ) < tNear ? 1 : -1 ;
        };

        ASSERT_EQ( aMesh->thin_shells().size(), 1u );

        // a buffer is its own phi component, also where its tape continues in another one
        std::set< mesh::Node * > tBufferNodes ;
        for ( mesh::Block * tBlock : aMesh->blocks() )
        {
            if ( tBlock->domain_type() != DomainType::Buffer ) continue ;
            for ( mesh::Element * tElement : tBlock->elements() )
            {
                for ( uint k=0; k<tElement->number_of_nodes(); ++k ) tBufferNodes.insert( tElement->node( k ) );
            }
        }
        uint tNumPins = 0 ;
        for ( mesh::Node * tPin : aMesh->autopins() ) tNumPins += tBufferNodes.count( tPin );
        EXPECT_EQ( tNumPins, aGeometry.mNumTapes );

        std::map< mesh::Node *, uint > tLevels ;
        uint tNumBlocks = 0 ;
        for ( mesh::Block * tBlock : aMesh->thin_shells()( 0 )->blocks() )
        {
            for ( mesh::Element * tElement : tBlock->elements() )
            {
                for ( uint k=0; k<6; ++k )
                {
                    tLevels[ tElement->node( k ) ] = tNumBlocks + k / 3 ;
                }
            }
            ++tNumBlocks ;
        }

        std::set< mesh::Node * > tMasters ;
        std::set< mesh::Node * > tBuffer ;
        std::set< mesh::Edge * > tMasterEdges ;
        uint tNumInner = 0 ;
        uint tNumLayers = 0 ;

        for ( mesh::Block * tBlock : aMesh->thin_shells()( 0 )->blocks() )
        {
            for ( mesh::Element * tElement : tBlock->elements() )
            {
                for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                {
                    mesh::Node * tNode = tElement->node( k );
                    if ( tSide( tNode ) < 0 ) continue ;

                    ASSERT_TRUE( tNode->is_periodic() ) << "node " << tNode->id() ;
                    if ( tSide( tNode ) == 1 ) continue ;

                    // same level, same place in the turned cross section; the nodes are 1 mm apart
                    mesh::Node * tOther = tNode->periodic();
                    EXPECT_EQ( tSide( tOther ), 1 );
                    EXPECT_EQ( tLevels.at( tOther ), tLevels.at( tNode ) );
                    EXPECT_NEAR( tOther->x(), c * tNode->x() - s * tNode->y(), tNear );
                    EXPECT_NEAR( tOther->y(), s * tNode->x() + c * tNode->y(), tNear );

                    tMasters.insert( tNode );
                    if ( tBlock->domain_type() == DomainType::Buffer ) tBuffer.insert( tNode );
                }

                for ( uint e=0; e<tElement->number_of_edges(); ++e )
                {
                    mesh::Edge * tEdge = tElement->edge( e );
                    const int tPlane = tSide( tEdge->node( 0 ) );
                    if ( tPlane < 0 || tPlane != tSide( tEdge->node( 1 ) ) ) continue ;

                    ASSERT_TRUE( tEdge->is_periodic() ) << "edge " << tEdge->id() ;
                    EXPECT_EQ( tEdge->periodic()->node( 0 ), tEdge->node( 0 )->periodic() );
                    EXPECT_EQ( tEdge->periodic()->node( 1 ), tEdge->node( 1 )->periodic() );

                    if ( tPlane == 0 && tMasterEdges.insert( tEdge ).second )
                    {
                        EXPECT_NEAR( value( tH( tEdge->periodic() ) ), value( tH( tEdge ) ), 1e-12 )
                            << "edge " << tEdge->id() << " of layer " << tNumLayers ;
                        if ( ! tH( tEdge )->is_hanging() ) ++tNumInner ;
                    }
                }
            }
            ++tNumLayers ;
        }

        const uint tNumTapes = aGeometry.mNumTapes ;
        const uint tNumCapNodes = aGeometry.mNumCapNodes ;
        EXPECT_EQ( tMasters.size(), tNumTapes * gNumLevels * tNumCapNodes );
        EXPECT_EQ( tMasterEdges.size(), tNumTapes * gNumLevels * ( tNumCapNodes - 1 ) );

        // the copper-copper interface, the only level whose edges carry their own unknowns
        EXPECT_EQ( tNumInner, tNumTapes * ( tNumCapNodes - 1 ) );

        // the two levels of a tape's buffer share one jump, which one free node decides
        for ( uint t=0; t<tNumTapes; ++t )
        {
            uint tNumNodes = 0 ;
            uint tNumFree = 0 ;
            real tJump = 0.0 ;
            const real tCenter = tNumTapes == 1 ? 0.0 : t == 1 ? 1e-3 : -1e-3 ;
            for ( mesh::Node * tNode : tBuffer )
            {
                if ( tNumTapes == 2 && ( tNode->y() > 0.0 ) != ( t == 1 ) ) continue ;

                fem::Dof * tMaster = tPhi( tNode );
                fem::Dof * tSlave  = tPhi( tNode->periodic() );
                // the buffer lies between levels 2 and 3 of this stack
                const bool tIsRim = std::abs( std::hypot( tNode->x(), tNode->y() - tCenter ) - 1e-3 ) < 1e-6 ;
                EXPECT_EQ( tMaster->is_hanging(), tIsRim && tLevels.at( tNode ) == 3 );

                if ( tNumNodes++ == 0 ) tJump = value( tSlave ) - value( tMaster );
                EXPECT_NEAR( value( tSlave ) - value( tMaster ), tJump, 1e-12 );

                if ( ! tSlave->is_hanging() )
                {
                    ++tNumFree ;
                    EXPECT_FALSE( tSlave->is_fixed() );
                }

                // the thermal kernel reads the sources of these nodes next; a temperature has no jump
                EXPECT_FALSE( tNode->periodic()->is_hanging() );
            }
            EXPECT_EQ( tNumNodes, 2 * tNumCapNodes );
            EXPECT_EQ( tNumFree, 1u );
            EXPECT_GT( std::abs( tJump ), 1e-6 );
        }
    }

    //! the thermal factory refuses a NaN bulk temperature
    struct TbulkGuard
    {
        const real mSaved ;
        TbulkGuard() : mSaved( gTbulk ) { gTbulk = 77.0 ; }
        ~TbulkGuard() { gTbulk = mSaved ; }
    };

    // aNumExpected comes from the fixture
    void
    check_temperature_ties( Mesh * aMesh, fem::DofManager * aField, const uint aNumExpected )
    {
        ASSERT_TRUE( aMesh->has_periodicity() );
        Cell< mesh::Node * > & tMasters = aMesh->periodicity()->master_nodes();
        Cell< mesh::Node * > & tSlaves  = aMesh->periodicity()->slave_nodes();
        ASSERT_GT( tMasters.size(), 0u );
        ASSERT_EQ( tMasters.size(), tSlaves.size() );

        const uint tType = aField->iwg()->doftype( "T" );
        uint tNumTied = 0 ;

        for ( index_t k=0; k<tMasters.size(); ++k )
        {
            if ( tMasters( k ) == tSlaves( k ) ) continue ;

            const id_t tMasterID = aField->calculate_dof_id( tMasters( k ), tType );
            const id_t tSlaveID  = aField->calculate_dof_id( tSlaves( k ), tType );

            ASSERT_EQ( aField->dof_exists( tMasterID ), aField->dof_exists( tSlaveID ) )
                << "nodes " << tMasters( k )->id() << " and " << tSlaves( k )->id() ;
            if ( ! aField->dof_exists( tMasterID ) ) continue ;

            fem::Dof * tMaster = aField->dof( tMasterID );
            fem::Dof * tSlave  = aField->dof( tSlaveID );

            EXPECT_FALSE( tMaster->is_hanging() ) << "node " << tMasters( k )->id() ;
            ASSERT_EQ( tSlave->number_of_sources(), 1u ) << "node " << tSlaves( k )->id() ;
            EXPECT_EQ( tSlave->source( 0 ), tMaster );
            EXPECT_EQ( tSlave->weight( 0 ), 1.0 );
            ++tNumTied ;
        }
        EXPECT_EQ( tNumTied, aNumExpected );
    }

    // a fresh setup, then one that reads the .bfm of the first
    void
    run( const real aTwist, const bool aExchange )
    {
        ScratchDir tDir ;
        tDir.write( "box.msh", box_mesh( aTwist, aExchange ) );
        const std::string tDeck = tDir.write( "input.conf", gDeck );

        std::filesystem::file_time_type tWritten ;

        for ( const bool tFresh : { true, false } )
        {
            SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );
            fem::MaxwellFactory tFactory( tDeck );
            auto tKernel = tFactory.create_magnetic_kernel();
            check_ties( tFactory.mesh(), tKernel->dofmgr(), { aTwist, gPeriod, 1, 3 } );

            if ( tFresh ) tWritten = std::filesystem::last_write_time( "box.bfm" );
            EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;
        }
    }

    void
    run_thermal( const real aTwist )
    {
        ScratchDir tDir ;
        tDir.write( "box.msh", box_mesh( aTwist, false ) );
        const std::string tDeck = tDir.write( "input.conf", gDeck );
        TbulkGuard tGuard ;

        std::filesystem::file_time_type tWritten ;

        for ( const bool tFresh : { true, false } )
        {
            SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );
            fem::MaxwellFactory tFactory( tDeck );
            auto tKernel = tFactory.create_magnetic_kernel();
            fem::ThermalFactory tThermal( tDeck, tKernel.get() );
            auto tKernel2 = tThermal.create_thermal_kernel();

            if ( tFresh ) tWritten = std::filesystem::last_write_time( "box.bfm" );
            EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;

            // one tape: three cap nodes on each of the five levels
            check_temperature_ties( tFactory.mesh(), tKernel2->dofmgr(), 3 * gNumLevels );

            // the buffer keeps its jump in phi
            check_ties( tFactory.mesh(), tKernel->dofmgr(), { aTwist, gPeriod, 1, 3 } );
        }
    }

}

//------------------------------------------------------------------------------

TEST( PeriodicThinShell, StraightTapeIsTiedOnEveryLevel )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;
    run( 0.0, false );
}

TEST( PeriodicThinShell, TwistedTapeIsTiedOnEveryLevel )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;
    run( 0.8, false );
}

TEST( PeriodicThinShell, OppositeEdgesKeepTheirSign )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;
    run( 0.8, true );
}

TEST( PeriodicThinShell, TemperatureIsTiedOnEveryLevel )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;
    run_thermal( 0.0 );
    run_thermal( 0.8 );
}

TEST( PeriodicThinShell, TemperatureOfAWireIsTied )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/periodic_wire_tet4.msh", "wire.msh" );
    const std::string tDeck = tDir.write( "input.conf", gWireDeck );
    TbulkGuard tGuard ;

    std::filesystem::file_time_type tWritten ;

    for ( const bool tFresh : { true, false } )
    {
        SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );
        fem::MaxwellFactory tFactory( tDeck );
        auto tKernel = tFactory.create_magnetic_kernel();
        fem::ThermalFactory tThermal( tDeck, tKernel.get() );
        auto tKernel2 = tThermal.create_thermal_kernel();

        if ( tFresh ) tWritten = std::filesystem::last_write_time( "wire.bfm" );
        EXPECT_EQ( std::filesystem::last_write_time( "wire.bfm" ), tWritten ) << "the mesh was rebuilt" ;

        // the wire has twelve nodes on a plane, eight of them twins of the interface to the air
        check_temperature_ties( tFactory.mesh(), tKernel2->dofmgr(), 12 );
    }
}

// the temperature history of a slave node is read back as it was saved
TEST( PeriodicThinShell, DumpsWithAFreeTemperatureAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    tDir.write( "box.msh", box_mesh( 0.0, false ) );
    const std::string tDeck = tDir.write( "input.conf", gDeck );
    TbulkGuard tGuard ;

    fem::MaxwellFactory tFactory( tDeck );
    auto tKernel  = tFactory.create_magnetic_kernel();
    auto tControl = tFactory.create_controller();
    fem::ThermalFactory tThermal( tDeck, tKernel.get() );
    auto tKernel2 = tThermal.create_thermal_kernel();
    static_cast< fem::IWG_Timestep * >( tKernel2->dofmgr()->iwg() )
        ->set_timestepping_method( tControl->euler_method() );
    tControl->set_thermal_kernel( tKernel2.get() );

    tControl->initialize_timestep();
    tControl->finalize( false );
    tControl->save_memdump( "new.hdf5" );
    EXPECT_EQ( refusal( [ & ]() { tControl->load_memdump( "new.hdf5" ); } ), "" );

    std::filesystem::copy_file( "new.hdf5", "old.hdf5" );
    hid_t tFile = H5Fopen( "old.hdf5", H5F_ACC_RDWR, H5P_DEFAULT );
    const herr_t tDeleted = H5Ldelete( tFile, "meta/periodic_temperature", H5P_DEFAULT );
    H5Fclose( tFile );
    ASSERT_GE( tDeleted, 0 );
    EXPECT_NE( refusal( [ & ]() { tControl->load_memdump( "old.hdf5" ); } )
                   .find( "without the periodic tie of the temperature" ),
               std::string::npos );
}

// files written while the layers were free at the planes lack the marks
TEST( PeriodicThinShell, FilesWithFreeLayersAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    tDir.write( "box.msh", box_mesh( 0.8, false ) );
    const std::string tDeck = tDir.write( "input.conf", gDeck );

    fem::MaxwellFactory tFactory( tDeck );
    auto tKernel  = tFactory.create_magnetic_kernel();
    auto tControl = tFactory.create_controller();

    // a dump needs one accepted step
    tControl->initialize_timestep();
    tControl->finalize( false );
    tControl->save_memdump( "new.hdf5" );
    EXPECT_EQ( refusal( [ & ]() { tControl->load_memdump( "new.hdf5" ); } ), "" );

    std::filesystem::copy_file( "new.hdf5", "old.hdf5" );
    hid_t tFile = H5Fopen( "old.hdf5", H5F_ACC_RDWR, H5P_DEFAULT );
    ASSERT_GE( H5Ldelete( tFile, "meta/periodic_thinshell", H5P_DEFAULT ), 0 );
    H5Fclose( tFile );
    EXPECT_NE( refusal( [ & ]() { tControl->load_memdump( "old.hdf5" ); } ).find( "without the periodic ties" ),
               std::string::npos );

    std::string tNamesBfm = gDeck ;
    tNamesBfm.replace( tNamesBfm.find( "box.msh" ), 7, "box.bfm" );
    const std::string tBfmDeck = tDir.write( "bfm.conf", tNamesBfm );
    EXPECT_EQ( refusal( [ & ]() { fem::MaxwellFactory tOther( tBfmDeck ); } ), "" );

    // With a buffer layer, the mesh configuration must match the build.
    const std::string tPeriodic = "    periodic\n    {\n        source : 1, 2, 4 ;\n        target : 9, 10, 28 ;\n    }\n" ;
    ASSERT_NE( tNamesBfm.find( tPeriodic ), std::string::npos );
    tNamesBfm.erase( tNamesBfm.find( tPeriodic ), tPeriodic.size() );
    const std::string tBareDeck = tDir.write( "bare.conf", tNamesBfm );
    EXPECT_NE( refusal( [ & ]() { fem::MaxwellFactory tOther( tBareDeck ); } ).find( "different mesh configuration" ),
               std::string::npos );

    EXPECT_EQ( refusal( [ & ]()
    {
        fem::MaxwellFactory tOther( tBfmDeck );
        auto tOtherKernel = tOther.create_magnetic_kernel();
        check_ties( tOther.mesh(), tOtherKernel->dofmgr(), { 0.8, gPeriod, 1, 3 } );

        auto tOtherControl = tOther.create_controller();
        tOtherControl->initialize_timestep();
        tOtherControl->finalize( false );
        tOtherControl->save_memdump( "bare.hdf5" );
        EXPECT_TRUE( std::filesystem::exists( "bare.hdf5" ) );
        tOtherControl->load_memdump( "bare.hdf5" );
        tOtherControl->load_memdump( "new.hdf5" );
    } ), "" );

    mesh::BfmFile tSaved( "box.bfm" );
    std::string tText = tSaved.config_text();
    const std::string tMark = "periodic.thinshell = tied\n" ;
    ASSERT_NE( tText.find( tMark ), std::string::npos );
    tText.erase( tText.find( tMark ), tMark.size() );

    tSaved.load();
    std::unique_ptr< Mesh > tMesh( tSaved.get() );
    tMesh->set_config_tag( 1, tText );
    tMesh->save( "box.bfm" );
    EXPECT_NE( refusal( [ & ]() { fem::MaxwellFactory tOther( tBfmDeck ); } ).find( "without the periodic ties" ),
               std::string::npos );
    EXPECT_NE( refusal( [ & ]() { fem::MaxwellFactory tOther( tBareDeck ); } ).find( "without the periodic ties" ),
               std::string::npos );

    // Without a buffer layer, the file supplies the period. The deck can omit the periodic block.
    std::filesystem::remove( "box.bfm" );
    {
        fem::MaxwellFactory tPlain( tDir.write( "plain.conf", without_buffer( gDeck ) ) );
        tPlain.create_magnetic_kernel();
    }
    const std::string tBarePlain = tDir.write( "bare_plain.conf", without_buffer( tNamesBfm ) );
    EXPECT_EQ( refusal( [ & ]() { fem::MaxwellFactory tOther( tBarePlain ); tOther.create_magnetic_kernel(); } ), "" );
}

// the counts of the entities agree in every case, so only the tag can tell the meshes apart
TEST( PeriodicThinShell, DumpsOfAnotherNumberingAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    tDir.write( "box.msh", box_mesh( 0.8, false ) );
    const std::string tDeck = tDir.write( "input.conf", gDeck );
    const std::string tNumbering = "another numbering" ;

    {
        fem::MaxwellFactory tFactory( tDeck );
        auto tKernel  = tFactory.create_magnetic_kernel();
        auto tControl = tFactory.create_controller();
        tControl->initialize_timestep();
        tControl->finalize( false );
        tControl->save_memdump( "new.hdf5" );

        auto tLoad = [ & ]() { return refusal( [ & ]() { tControl->load_memdump( "new.hdf5" ); } ); };
        auto tSwapNodes = []( auto * aEntity )
        {
            mesh::Node * tNode = aEntity->node( 0 );
            aEntity->insert_node( aEntity->node( 1 ), 0 );
            aEntity->insert_node( tNode, 1 );
        };
        EXPECT_EQ( tLoad(), "" );

        mesh::Edge * tEdge = tFactory.mesh()->edges()( 0 );
        tSwapNodes( tEdge );
        EXPECT_NE( tLoad().find( tNumbering ), std::string::npos ) << "edge" ;
        tSwapNodes( tEdge );

        mesh::Element * tElement = tFactory.mesh()->elements()( 0 );
        tSwapNodes( tElement );
        EXPECT_NE( tLoad().find( tNumbering ), std::string::npos ) << "element" ;
        tSwapNodes( tElement );

        Cell< mesh::Node * > & tNodes = tFactory.mesh()->nodes();
        std::swap( tNodes( 0 ), tNodes( 1 ) );
        EXPECT_NE( tLoad().find( tNumbering ), std::string::npos ) << "order of the nodes" ;
        std::swap( tNodes( 0 ), tNodes( 1 ) );

        Cell< mesh::Node * > & tSlaves = tFactory.mesh()->periodicity()->slave_nodes();
        std::swap( tSlaves( 0 ), tSlaves( 1 ) );
        EXPECT_NE( tLoad().find( tNumbering ), std::string::npos ) << "period pairs" ;
        std::swap( tSlaves( 0 ), tSlaves( 1 ) );

        Cell< mesh::Node * > & tCurrents = tFactory.mesh()->abstract_nodes();
        ASSERT_GE( tCurrents.size(), 2u );
        std::swap( tCurrents( 0 ), tCurrents( 1 ) );
        EXPECT_NE( tLoad().find( tNumbering ), std::string::npos ) << "order of the currents" ;
        std::swap( tCurrents( 0 ), tCurrents( 1 ) );

        mesh::Facet * tFacet = tFactory.mesh()->facets()( 0 );
        const uint tIndex = tFacet->index_on_master();
        tFacet->set_master( tFacet->master(), ( tIndex + 1 ) % 4, false );
        EXPECT_NE( tLoad().find( tNumbering ), std::string::npos ) << "facet" ;
        tFacet->set_master( tFacet->master(), tIndex, false );
        EXPECT_EQ( tLoad(), "" );

        // a dump of an older build has neither entry
        std::filesystem::copy_file( "new.hdf5", "old.hdf5" );
        auto tLoadWithout = [ & ]( const char * aEntry )
        {
            hid_t tFile = H5Fopen( "old.hdf5", H5F_ACC_RDWR, H5P_DEFAULT );
            EXPECT_GE( H5Ldelete( tFile, aEntry, H5P_DEFAULT ), 0 );
            H5Fclose( tFile );
            return refusal( [ & ]() { tControl->load_memdump( "old.hdf5" ); } );
        };
        EXPECT_NE( tLoadWithout( "meta/layer_thicknesses" ).find( "incomplete" ), std::string::npos );
        EXPECT_EQ( tLoadWithout( "meta/discretization" ), "" );

        // a file written after the setup would lack node sources
        EXPECT_NE( refusal( [ & ]() { tFactory.mesh()->save( "late.bfm" ); } ).find( "removed the ties" ),
                   std::string::npos );
        EXPECT_FALSE( std::filesystem::exists( "late.bfm" ) );
    }

    // the dump of the fresh mesh in a setup from another deck, or from the saved mesh
    auto tRestart = [ & ]( const std::string & aDeck )
    {
        return refusal( [ & ]()
        {
            fem::MaxwellFactory tFactory( aDeck );
            auto tKernel = tFactory.create_magnetic_kernel();
            tFactory.create_controller()->load_memdump( "new.hdf5" );
        } );
    };
    const auto tWritten = std::filesystem::last_write_time( "box.bfm" );
    EXPECT_EQ( tRestart( tDeck ), "" );
    EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;

    std::string tThick = gDeck ;
    const std::string tLayer = "copper : 20 mum ;" ;
    tThick.replace( tThick.find( tLayer ), tLayer.size(), "copper : 30 mum ;" );
    EXPECT_NE( tRestart( tDir.write( "thick.conf", tThick ) ).find( "other layer thicknesses" ), std::string::npos );
}

// half a turn over the period: each tape continues in the other one
TEST( PeriodicThinShell, TapesThatSwapPlacesAreTied )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/periodic_two_tapes_tet4.msh", "box.msh" );

    auto tSetup = [ & ]( const std::string & aShells ) -> std::string
    {
        const std::string tDeck = tDir.write( "input.conf", two_tape_deck( aShells ) );
        return refusal( [ & ]()
        {
            fem::MaxwellFactory tFactory( tDeck );
            auto tKernel = tFactory.create_magnetic_kernel();
            check_ties( tFactory.mesh(), tKernel->dofmgr(), { 0.0, 6.0, 2, 3 } );
        } );
    };

    // the second setup reads the mesh that the first one saved
    std::filesystem::file_time_type tWritten ;
    for ( uint k=0; k<2; ++k )
    {
        EXPECT_EQ( tSetup( "    thinshell : tape\n    {\n        sidesets : 37, 69, -111, -153 ;\n    }\n" ), "" );

        if ( k == 0 ) tWritten = std::filesystem::last_write_time( "box.bfm" );
        EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;
    }

    EXPECT_NE( tSetup( "    thinshell : tape\n    {\n        sidesets : 37, 69, 111, 153 ;\n    }\n" )
               .find( "upside down" ), std::string::npos );

    EXPECT_NE( tSetup( "    thinshell : tape\n    {\n        sidesets : 37, 69 ;\n    }\n"
                       "    thinshell : tape2\n    {\n        sidesets : -111, -153 ;\n    }\n" )
               .find( "in one thinshell section" ), std::string::npos );
}

//------------------------------------------------------------------------------

TEST( PeriodicThinShell, ATapeOnTheRotationAxisIsRefused )
{
    if ( ! can_run() ) GTEST_SKIP();

    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/periodic_wedge_tape_tet4.msh", "box.msh" );

    std::string tText = gDeck ;
    auto tReplace = [ & ]( const std::string & aOld, const std::string & aNew )
    {
        ASSERT_NE( tText.find( aOld ), std::string::npos ) << aOld ;
        tText.replace( tText.find( aOld ), aOld.size(), aNew );
    };
    tReplace( "sidesets : 32 ;", "sidesets : 28 ;" );
    tReplace( "1 : 1 @ 32 ;", "1 : 1 @ 28 ;" );
    tReplace( "2 : 41 @ 32 ;", "2 : 30 @ 28 ;" );
    tReplace( "source : 1, 2, 4 ;", "source : 1, 3, 5 ;" );
    tReplace( "target : 9, 10, 28 ;", "target : 1, 3, 9 ;" );

    for ( const std::string & tDeckText : { tText, without_buffer( tText ) } )
    {
        const std::string tDeck = tDir.write( "input.conf", tDeckText );
        const std::string tMessage = refusal( [ & ]()
        {
            fem::MaxwellFactory tFactory( tDeck );
            tFactory.create_magnetic_kernel();
        } );
        EXPECT_NE( tMessage.find( "on the rotation axis of the period" ), std::string::npos ) << tMessage ;
    }
}

//------------------------------------------------------------------------------

TEST( PeriodicThinShell, TheThermalSetupRefusesUnusablePairs )
{
    if ( ! can_run() ) GTEST_SKIP();

    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/periodic_wire_tet4.msh", "wire.msh" );
    const std::string tDeck = tDir.write( "input.conf", gWireDeck );
    TbulkGuard tGuard ;

    auto tRefusal = [ & ]( const std::function< void( Mesh * ) > & aChange ) -> std::string
    {
        fem::MaxwellFactory tFactory( tDeck );
        auto tKernel = tFactory.create_magnetic_kernel();
        aChange( tFactory.mesh() );
        return refusal( [ & ]()
        {
            fem::ThermalFactory tThermal( tDeck, tKernel.get() );
            tThermal.create_thermal_kernel();
        } );
    };

    EXPECT_EQ( tRefusal( []( Mesh * ) {} ), "" );

    EXPECT_NE( tRefusal( []( Mesh * aMesh )
    {
        aMesh->periodicity()->master_nodes().clear();
    } ).find( "has no table of node pairs" ), std::string::npos );

    // the slave of one pair becomes the master of another one
    EXPECT_NE( tRefusal( []( Mesh * aMesh )
    {
        std::set< mesh::Node * > tWire ;
        for ( mesh::Element * tElement : aMesh->block( 1 )->elements() )
        {
            for ( uint k=0; k<tElement->number_of_nodes(); ++k ) tWire.insert( tElement->node( k ) );
        }

        Cell< mesh::Node * > & tMasters = aMesh->periodicity()->master_nodes();
        Cell< mesh::Node * > & tSlaves  = aMesh->periodicity()->slave_nodes();
        mesh::Node ** tFirst = nullptr ;
        for ( index_t k=0; k<tMasters.size(); ++k )
        {
            if ( tWire.count( tMasters( k ) ) == 0 ) continue ;
            if ( tFirst != nullptr )
            {
                *tFirst = tSlaves( k );
                return ;
            }
            tFirst = &tMasters( k );
        }
        FAIL() << "the wire has fewer than two pairs" ;
    } ).find( "depends on other dofs itself" ), std::string::npos );
}

#endif // BELFEM_HDF5
