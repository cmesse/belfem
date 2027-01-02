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
#include <chrono>
#include <fstream>
#include <map>
#include <set>
#include <sstream>
#include <vector>

#include "cl_Block.hpp"
#include "cl_Element.hpp"
#include "cl_ElectricalCircuitFactory.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_InputFile.hpp"
#include "cl_Material.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_Mesh_Periodicity.hpp"
#include "cl_ThermalFactory.hpp"
#include "cl_ThinShell.hpp"
#include "fn_buffer_rim.hpp"
#include "fn_mesh_config_tag.hpp"
#include "hdf5_tools.hpp"
#include "support/side_coating.hpp"
#include "support/steady_current.hpp"

#ifdef BELFEM_HDF5

using namespace belfem;
using namespace belfem::test;

namespace
{
    const std::string gPeriodic = "    periodic\n    {\n        source : 1, 2, 4 ;\n        target : 9, 10, 28 ;\n    }\n" ;

    std::string
    with_terminals( std::string aDeck )
    {
        replace( aDeck, gPeriodic, "" );
        return aDeck ;
    }

    // the ids are those of tape_tri3.msh and half_tape_tri3.msh
    std::string
    flat( std::string aDeck )
    {
        aDeck = with_terminals( aDeck );
        replace( aDeck, "sidesets : 32 ;", "sidesets : 8 ;" );
        replace( aDeck, "1 : 1 @ 32 ;\n        2 : 41 @ 32 ;", "1 : 8 ;" );
        replace( aDeck, "        output curves : [2] ;\n", "" );
        return aDeck ;
    }

    // three tapes; sidesets 5 to 7 of three_tapes_tri3.msh
    std::string
    stack()
    {
        std::string aDeck = flat( gDeck );
        replace( aDeck, "sidesets : 8 ;", "sidesets : 5:7 ;" );
        replace( aDeck, "blocks : 1, 2 ;", "blocks : 1:3 ;" );
        replace( aDeck, "1 : 8 ;", "1 : 5 ;\n        2 : 6 ;\n        3 : 7 ;" );
        replace( aDeck, "input curves : [1] ;", "input curves : [1], [2], [3] ;" );
        return aDeck ;
    }

    // sidesets 5 and 6 form the plane x = 0 of half_tape_tri3.msh
    std::string
    half( const std::string & aPlane )
    {
        std::string aDeck = flat( gDeck );
        replace( aDeck, "    curves\n", "    " + aPlane + "\n    {\n        sidesets : 5, 6 ;\n    }\n    curves\n" );
        return aDeck ;
    }

    // the plane x = 0 of half_tape_tet4.msh
    std::string
    half_3d( const std::string & aPlane )
    {
        std::string aDeck = gDeck ;
        replace( aDeck, "sidesets : 32 ;", "sidesets : 31 ;" );
        replace( aDeck, "1 : 1 @ 32 ;\n        2 : 41 @ 32 ;", "1 : 1 @ 31 ;\n        2 : 36 @ 31 ;" );
        replace( aDeck, "target : 9, 10, 28 ;", "target : 9, 10, 24 ;" );
        replace( aDeck, "    curves\n", "    " + aPlane + "\n    {\n        sidesets : 35, 54 ;\n    }\n    curves\n" );
        return aDeck ;
    }

    // two surfaces side by side, split_tape_tet4.msh
    std::string
    split()
    {
        std::string aDeck = with_terminals( gDeck );
        replace( aDeck, "sidesets : 32 ;", "sidesets : 34, 38 ;" );
        replace( aDeck, "1 : 1 @ 32 ;\n        2 : 41 @ 32 ;",
                        "1 : 1 @ 34 ;\n        2 : 1 @ 38 ;\n        3 : 47 @ 34 ;\n        4 : 47 @ 38 ;" );
        replace( aDeck, "input curves : [1] ;\n        output curves : [2] ;",
                        "input curves : [1,2] ;\n        output curves : [3,4] ;" );
        return aDeck ;
    }

    // In two_tapes_one_open_tri3.msh, tape 8 starts at x = 0. Tape 10 touches no boundary.
    std::string
    one_open( const std::string & aDriven )
    {
        std::string aDeck = flat( gDeck );
        replace( aDeck, "sidesets : 8 ;", "sidesets : 8, 10 ;" );
        replace( aDeck, "blocks : 1, 2 ;", "blocks : 1:3 ;" );
        replace( aDeck, "1 : 8 ;", "1 : " + aDriven + " ;" );
        return aDeck ;
    }

    // three_tapes_one_open_tri3.msh adds tape 18 to one_open as a second tape that touches no boundary.
    std::string
    two_closed_one_open( const std::string & aDriven )
    {
        std::string aDeck = flat( gDeck );
        replace( aDeck, "sidesets : 8 ;", "sidesets : 8, 10, 18 ;" );
        replace( aDeck, "blocks : 1, 2 ;", "blocks : 1:4 ;" );
        replace( aDeck, "1 : 8 ;", "1 : 10 ;\n        2 : 18 ;" );
        replace( aDeck, "input curves : [1] ;", "input curves : [" + aDriven + "] ;" );
        return aDeck ;
    }

    std::string
    without_current( std::string aDeck )
    {
        aDeck.erase( aDeck.find( "boundary conditions" ) );
        return aDeck + "boundary conditions\n{\n    bearing\n    {\n        nodes : 2 ;\n    }\n}\n" ;
    }

    std::string
    without_curves( std::string aDeck )
    {
        const size_t tStart = aDeck.find( "    curves\n" );
        aDeck.erase( tStart, aDeck.find( "}\n", tStart ) + 2 - tStart );
        return without_current( aDeck );
    }

    std::string
    with_layers( std::string aDeck, const std::string & aLayers )
    {
        const size_t tStart = aDeck.find( "    copper : 20 mum ;" );
        aDeck.replace( tStart, aDeck.find( "}", tStart ) - tStart, aLayers );
        return aDeck ;
    }

    std::string
    steady( std::string aDeck )
    {
        replace( aDeck, "initial timestep : 1 ms ;\n        simulation time : 2 ms ;",
                        "initial timestep : 50 ms ;\n        maximum timestep : 50 ms ;\n        simulation time : 200 ms ;" );
        return with_layers( aDeck, "    copper : 20 mum ;\n    buffer : 1 mum ;\n    copper : 20 mum ;\n" );
    }

    // A matching stamp simulates a cache that missed a change in the input file.
    void
    restamp( const std::string & aDeck )
    {
        hid_t  tFile   = H5Fopen( "box.bfm", H5F_ACC_RDWR, H5P_DEFAULT );
        hid_t  tGroup  = H5Gopen2( tFile, "meta", H5P_DEFAULT );
        herr_t tStatus = H5Ldelete( tGroup, "config", H5P_DEFAULT );
        tStatus = H5Ldelete( tGroup, "config_text", H5P_DEFAULT );
        const InputFile tInput( aDeck );
        hdf5::save_scalar_to_file( tGroup, "config", fem::maxwell::mesh_config_tag( tInput ), tStatus );
        hdf5::save_string_to_file( tGroup, "config_text", fem::maxwell::mesh_config_text( tInput ), tStatus );
        H5Gclose( tGroup );
        H5Fclose( tFile );
    }

    // A named mesh with buffer layers needs a matching stamp to expose the next refusal.
    std::string
    refusal_behind_the_stamp( const std::string & aDeck )
    {
        const std::string tMessage = refusal( [ & ]() { fem::MaxwellFactory tFactory( aDeck ); tFactory.create_magnetic_kernel(); } );
        EXPECT_NE( tMessage.find( "different mesh configuration" ), std::string::npos ) << tMessage ;
        restamp( aDeck );
        return refusal( [ & ]() { fem::MaxwellFactory tFactory( aDeck ); tFactory.create_magnetic_kernel(); } );
    }

    // rewrites a dataset of box.bfm in place
    template< typename T, typename F >
    void
    edit( const char * aPath, const hid_t aType, F && aChange )
    {
        hid_t tFile = H5Fopen( "box.bfm", H5F_ACC_RDWR, H5P_DEFAULT );
        hid_t tData = H5Dopen2( tFile, aPath, H5P_DEFAULT );
        hid_t tSpace = H5Dget_space( tData );
        std::vector< T > tValues( H5Sget_simple_extent_npoints( tSpace ) );
        ASSERT_GE( H5Dread( tData, aType, H5S_ALL, H5S_ALL, H5P_DEFAULT, tValues.data() ), 0 );
        aChange( tValues );
        ASSERT_GE( H5Dwrite( tData, aType, H5S_ALL, H5S_ALL, H5P_DEFAULT, tValues.data() ), 0 );
        H5Treclaim( aType, tSpace, H5P_DEFAULT, tValues.data() );
        H5Sclose( tSpace );
        H5Dclose( tData );
        H5Fclose( tFile );
    }

    void
    copy_mesh( const std::string & aName )
    {
        std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/" + aName + ".msh", "box.msh",
                                    std::filesystem::copy_options::overwrite_existing );
    }

    struct TapeCase
    {
        fem::MaxwellFactory mFactory ;
        std::shared_ptr< fem::Kernel > mKernel ;

        explicit TapeCase( const std::string & aDeck ) :
            mFactory( aDeck ), mKernel( mFactory.create_magnetic_kernel() ) {}

        Mesh * mesh() { return mFactory.mesh(); }
        fem::DofManager * field() { return mKernel->dofmgr(); }
    };

    // upper node -> lower node of every buffer layer
    std::map< mesh::Node *, mesh::Node * >
    buffer_pairs( Mesh * aMesh )
    {
        std::map< mesh::Node *, mesh::Node * > aPairs ;
        for ( mesh::Block * tBlock : aMesh->blocks() )
        {
            if ( tBlock->domain_type() != DomainType::Buffer ) continue ;
            for ( mesh::Element * tElement : tBlock->elements() )
            {
                if ( aMesh->number_of_dimensions() == 3 )
                {
                    for ( uint k=0; k<3; ++k ) aPairs[ tElement->node( k + 3 ) ] = tElement->node( k );
                }
                else
                {
                    aPairs[ tElement->node( 3 ) ] = tElement->node( 0 );
                    aPairs[ tElement->node( 2 ) ] = tElement->node( 1 );
                }
            }
        }
        return aPairs ;
    }

    typedef std::vector< std::pair< id_t, id_t > > Pairs ;
    typedef std::pair< Pairs, Pairs > Record ;

    Record
    record( Mesh * aMesh )
    {
        return { aMesh->rim_planes().vector_data(), aMesh->rim_curves().vector_data() };
    }

    uint
    count( const Pairs & aPairs, const mesh::RimEdge aValue )
    {
        uint aCount = 0 ;
        for ( const auto & tPair : aPairs ) aCount += tPair.second == static_cast< id_t >( aValue );
        return aCount ;
    }

    // the tapes end at x = +-1 mm; aAxis adds the symmetry plane x = 0
    void
    check_step( TapeCase & aSetup, const uint aNumRim, const uint aNumInner, const bool aAxis=false, const bool aHasPins=true )
    {
        uint tNumRim   = 0 ;
        uint tNumInner = 0 ;
        for ( const auto & tPair : buffer_pairs( aSetup.mesh() ) )
        {
            const Row tUpper = row( aSetup.field(), tPair.first );
            const Row tLower = row( aSetup.field(), tPair.second );

            const real tX = std::abs( tPair.first->x() );
            if ( std::abs( tX - 1e-3 ) < 1e-9 || ( aAxis && tX < 1e-9 ) )
            {
                expect_equal( tUpper, tLower, tPair.first->id() );
                ++tNumRim ;
            }
            else
            {
                EXPECT_NE( tUpper, tLower ) << "node " << tPair.first->id() ;
                ++tNumInner ;
            }
        }
        EXPECT_EQ( tNumRim, aNumRim );
        EXPECT_EQ( tNumInner, aNumInner );

        if ( ! aHasPins ) return ;
        for ( mesh::Node * tPin : aSetup.mesh()->autopins() )
        {
            const Row tRow = row( aSetup.field(), tPin );
            ASSERT_EQ( tRow.size(), 1u ) << "pin " << tPin->id() ;
            EXPECT_TRUE( aSetup.field()->dof( tRow.begin()->first )->is_fixed() ) << "pin " << tPin->id() ;
        }
    }
}

//------------------------------------------------------------------------------

TEST( BufferRim, StepIsClosedAtTheRimOnly )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    const std::string tTwoBuffers = with_layers( gDeck,
        "    copper : 20 mum ;\n    buffer : 1 mum ;\n    buffer : 2 mum ;\n    copper : 20 mum ;\n" );

    struct Case { const char * mName ; const char * mMesh ; std::string mDeck ; uint mNumRim ; uint mNumInner ; bool mTie ; bool mAxis = false ; };
    const Case tCases[] = {
        { "periodic",         "periodic_tape_tet4",        gDeck,                    10, 8, false },
        { "terminals",        "periodic_tape_tet4",        with_terminals( gDeck ),  10, 8, false },
        { "free walls",       "periodic_tape_tet4",        coated( gDeck ),          10, 8, false },
        { "tied walls",       "periodic_tape_tet4",        coated( gDeck ),          10, 8, true  },
        { "two buffers",      "periodic_tape_tet4",        tTwoBuffers,              20, 16, false },
        { "2D",               "tape_tri3",                 flat( gDeck ),             2, 3, false },
        { "2D, three tapes",  "three_tapes_tri3",          stack(),                   6, 9, false },
        { "2D, symmetry",     "half_tape_tri3",            half( "air symmetry" ),     2, 1, false, true },
        { "2D, antisymmetry", "half_tape_tri3",            without_current( half( "air antisymmetry" ) ), 1, 2, false },
        { "3D, symmetry",     "half_tape_tet4",            half_3d( "air symmetry" ), 10, 5, false, true },
        { "3D, antisymmetry", "half_tape_tet4",            without_current( half_3d( "air antisymmetry" ) ), 5, 10, false },
        { "split tape",       "split_tape_tet4",           split(),                  10, 15, false },
        { "no curves",        "periodic_tape_tet4",        without_curves( gDeck ),  10, 8, false } };

    auto tHas = []( const Case & aCase, const char * aWord ) { return aCase.mDeck.find( aWord ) != std::string::npos ; };

    std::map< std::pair< std::string, std::string >, uint64_t > tTags ;
    for ( const Case & tCase : tCases )
    {
        SCOPED_TRACE( tCase.mName );
        ScratchDir tDir ;
        copy_mesh( tCase.mMesh );
        const std::string tDeck = tDir.write( "input.conf", tCase.mDeck );
        CoatingGuard tGuard( tCase.mTie );

        std::filesystem::file_time_type tWritten ;
        Record tRecord ;
        for ( const bool tFresh : { true, false } )
        {
            SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );
            TapeCase tSetup( tDeck );
            check_step( tSetup, tCase.mNumRim, tCase.mNumInner, tCase.mAxis,
                        ! tCase.mAxis && tCase.mDeck.find( "bearing" ) == std::string::npos );

            // In the half-tape meshes, the tape ends where two sidesets meet at x = 0.
            ASSERT_TRUE( tSetup.mesh()->has_rim_record() );
            const Record tRead = record( tSetup.mesh() );
            EXPECT_EQ( count( tRead.first, mesh::RimEdge::Tied ),     tHas( tCase, "air symmetry" ) ? 2u : 0u );
            EXPECT_EQ( count( tRead.first, mesh::RimEdge::Open ),     tHas( tCase, "air antisymmetry" ) ? 2u : 0u );
            // Terminal curve edges do not count as plane edges.
            EXPECT_EQ( count( tRead.first, mesh::RimEdge::Periodic ) > 0, tHas( tCase, "periodic" ) && ! tHas( tCase, "curves" ) );
            EXPECT_EQ( count( tRead.second, mesh::RimEdge::Open ) > 0,
                       tHas( tCase, "air antisymmetry" ) && tHas( tCase, "curves" ) );
            if ( tFresh ) tRecord = tRead ;
            EXPECT_EQ( tRead, tRecord );

            const uint64_t tTag = tSetup.mesh()->buffer_rim_tag();
            EXPECT_NE( tTag, 0u );
            if ( tFresh )
            {
                // These meshes need distinct rim tags even when their tie counts match.
                for ( const auto & tOther : tTags )
                {
                    if ( tOther.first.first == tCase.mMesh ) continue ;
                    EXPECT_NE( tTag, tOther.second ) << tOther.first.second ;
                }
                tTags[ { tCase.mMesh, tCase.mName } ] = tTag ;

                tWritten = backdate( "box.bfm" );
                continue ;
            }
            EXPECT_EQ( tTag, ( tTags[ { tCase.mMesh, tCase.mName } ] ) );
            EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;
        }
    }
}

TEST( BufferRim, SteadyCurrentKeepsItsVoltage )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    struct Case { const char * mName ; const char * mMesh ; std::string mDeck ; real mLength ; bool mTie ; real mWidth = 2e-3 ; };
    const Case tCases[] = {
        { "periodic",   "periodic_tape_tet4", steady( gDeck ),                   4e-3, false },
        { "terminals",  "periodic_tape_tet4", steady( with_terminals( gDeck ) ), 4e-3, false },
        { "free walls", "periodic_tape_tet4", steady( coated( gDeck ) ),         4e-3, false },
        { "tied walls", "periodic_tape_tet4", steady( coated( gDeck ) ),         4e-3, true  },
        { "2D",         "tape_tri3",          steady( flat( gDeck ) ),           1.0,  false },
        { "2D, symmetry", "half_tape_tri3",   steady( half( "air symmetry" ) ),  1.0,  false, 1e-3 },
        { "3D, symmetry", "half_tape_tet4",   steady( half_3d( "air symmetry" ) ), 4e-3, false, 1e-3 } };

    TbulkGuard tBulk ;
    for ( const Case & tCase : tCases )
    {
        SCOPED_TRACE( tCase.mName );
        ScratchDir tDir ;
        copy_mesh( tCase.mMesh );
        CoatingGuard tGuard( tCase.mTie );
        TapeCase tSetup( tDir.write( "input.conf", tCase.mDeck ) );
        const Steady tResult = run_steady( tSetup.mFactory, tSetup.mKernel.get() );

        // Ohm's law for 1 A in two copper layers of 20 um each
        const id_t tCopper  = tSetup.mesh()->thin_shells()( 0 )->blocks()( 0 )->id();
        const real tVoltage = tSetup.field()->block( tCopper )->material()->rho( gTbulk ) * tCase.mLength / ( tCase.mWidth * 40e-6 );

        ASSERT_TRUE( std::isfinite( tResult.mVoltage ) );
        ASSERT_GT( tVoltage, 0.0 );
        EXPECT_NEAR( std::abs( tResult.mVoltage ), tVoltage, 1e-3 * tVoltage );
        EXPECT_LT( std::abs( tResult.mDrift ), 1e-3 * tVoltage );
    }
}

TEST( BufferRim, SlaveNodesAreSkippedAndPinsFollow )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "periodic_tape_tet4" );
    TapeCase tSetup( tDir.write( "input.conf", gDeck ) );
    Mesh * tMesh = tSetup.mesh();

    std::set< mesh::Node * > tSlaves ;
    for ( mesh::Node * tNode : tMesh->periodicity()->slave_nodes() ) tSlaves.insert( tNode );

    Cell< std::pair< mesh::Node *, mesh::Node * > > tInner ;
    Cell< std::pair< mesh::Node *, mesh::Node * > > tSlavePairs ;
    for ( const auto & tPair : buffer_pairs( tMesh ) )
    {
        ( tSlaves.count( tPair.first ) > 0 ? tSlavePairs : tInner ).push( std::make_pair( tPair.second, tPair.first ) );
    }
    ASSERT_EQ( tSlavePairs.size(), 3u );
    EXPECT_EQ( mesh::close_buffer_rims( tMesh, tSlavePairs ), 0u );
    for ( const auto & tPair : tSlavePairs ) EXPECT_FALSE( tPair.second->is_hanging() );

    mesh::Node * tLower = tInner( 0 ).first ;
    mesh::Node * tUpper = tInner( 0 ).second ;
    tMesh->autopins().clear();
    tMesh->autopins().push( tUpper );
    tInner.clear();
    tInner.push( std::make_pair( tLower, tUpper ) );
    EXPECT_EQ( mesh::close_buffer_rims( tMesh, tInner ), 1u );
    ASSERT_EQ( tUpper->number_of_sources(), 1u );
    EXPECT_EQ( tUpper->source( 0 ), tLower );
    EXPECT_EQ( tMesh->autopins()( 0 ), tLower );
    EXPECT_NE( refusal( [ & ]() { mesh::close_buffer_rims( tMesh, tInner ); } ).find( "already" ), std::string::npos );

    // Rim ties would also tie temperature.
    EXPECT_NE( refusal( [ & ]() { fem::ThermalFactory tThermal( "input.conf", tMesh ); } ).find( "magnetic kernel" ),
               std::string::npos );
}

TEST( BufferRim, UnsupportedTapesAreRefusedByName )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    {
        ScratchDir tDir ;
        copy_mesh( "tape_tri3" );
        std::string tDeck = without_current( flat( gDeck ) );
        std::string tTwice = tDeck ;
        replace( tTwice, "sidesets : 8 ;", "sidesets : 8, 8 ;" );
        const std::string tFirst = refusal( [ & ]() { TapeCase tSetup( tDir.write( "input.conf", tTwice ) ); } );
        EXPECT_NE( tFirst.find( "only once" ), std::string::npos ) << tFirst ;

        // curve 2 is part of the outer boundary
        replace( tDeck, "sidesets : 8 ;", "sidesets : 2 ;" );
        replace( tDeck, "1 : 8 ;", "1 : 2 ;" );
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDir.write( "input.conf", tDeck ) ); } );
        EXPECT_NE( tMessage.find( "outer boundary of the mesh" ), std::string::npos ) << tMessage ;
    }

    ScratchDir tDir ;
    copy_mesh( "branching_tape_tri3" );
    std::string tDeck = without_curves( flat( gDeck ) );
    replace( tDeck, "sidesets : 8 ;", "sidesets : 8, 10, 11 ;" );
    replace( tDeck, "blocks : 1, 2 ;", "blocks : 1:3 ;" );
    for ( const std::string & tCase : { tDeck, without_buffer( tDeck ) } )
    {
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDir.write( "input.conf", tCase ) ); } );
        EXPECT_NE( tMessage.find( "branching tape" ), std::string::npos ) << tMessage ;
    }
}

TEST( BufferRim, ALayerWithADecimalCommaIsRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "periodic_tape_tet4" );
    const std::string tDeck = tDir.write( "input.conf", with_layers( gDeck, "    copper : 2,5 mum ;\n" ) );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDeck ); } ).find( "must be positive, but is 2,5 mum" ), std::string::npos );
}

TEST( BufferRim, OutermostBufferIsRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    for ( const char * tLayers : { "    buffer : 1 mum ;\n    copper : 20 mum ;\n    copper : 20 mum ;\n",
                                   "    copper : 20 mum ;\n    copper : 20 mum ;\n    buffer : 1 mum ;\n" } )
    {
        ScratchDir tDir ;
        copy_mesh( "periodic_tape_tet4" );
        const std::string tDeck = tDir.write( "input.conf", with_layers( gDeck, tLayers ) );
        EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDeck ); } ).find( "outermost layer" ), std::string::npos );
    }
}

TEST( BufferRim, CurrentAlongAnOpenLongEdgeIsRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    auto tVoltage = []( std::string aDeck )
    {
        replace( aDeck, "    current\n    {\n", "    voltage\n    {\n        length : 1 m ;\n" );
        replace( aDeck, "amplitude : 1 A ;", "amplitude : 1 muV ;" );
        return aDeck ;
    };

    // An undeclared plane defaults to antisymmetry. In 3D, cut generation rejects this current.
    for ( const std::string & tText : { half( "air antisymmetry" ), flat( gDeck ), tVoltage( half( "air antisymmetry" ) ) } )
    {
        ScratchDir tDir ;
        copy_mesh( "half_tape_tri3" );
        const std::string tDeck = tDir.write( "input.conf", tText );
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDeck ); } );
        EXPECT_NE( tMessage.find( "a long edge of that tape" ), std::string::npos ) << tMessage ;
    }

    // The mesh stamp does not show that a run ignored the current.
    {
        ScratchDir tDir ;
        copy_mesh( "half_tape_tri3" );
        std::string tText = half( "air antisymmetry" );
        const std::string tDriven = tDir.write( "driven.conf", tText );
        replace( tText, "amplitude : 1 A ;\n    }\n",
                        "amplitude : 1 A ;\n    }\n    maxwell\n    {\n        bearing\n        {\n            nodes : 2 ;\n        }\n    }\n" );
        const std::string tIgnored = tDir.write( "ignored.conf", tText );
        ASSERT_EQ( fem::maxwell::mesh_config_tag( InputFile( tIgnored ) ), fem::maxwell::mesh_config_tag( InputFile( tDriven ) ) );

        { TapeCase tSetup( tIgnored ); }
        ASSERT_TRUE( std::filesystem::exists( "box.bfm" ) );
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDriven ); } );
        EXPECT_NE( tMessage.find( "through curve 1," ), std::string::npos ) << tMessage ;
    }

    // An open edge requires the terminals used to build the mesh.
    {
        ScratchDir tDir ;
        copy_mesh( "two_tapes_one_open_tri3" );
        std::string tText = one_open( "10" );
        { TapeCase tSetup( tDir.write( "input.conf", tText ) ); }
        replace( tText, "box.msh", "box.bfm" );
        const std::string tSame = tDir.write( "same.conf", tText );
        EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tSame ); } ), "" );
        for ( const char * tGroups : { "[1], [1]", "[1, 1]" } )
        {
            std::string tOther = tText ;
            replace( tOther, "input curves : [1] ;", std::string( "input curves : " ) + tGroups + " ;" );
            const std::string tMessage = refusal_behind_the_stamp( tDir.write( "other.conf", tOther ) );
            EXPECT_NE( tMessage.find( "terminals in this input file" ), std::string::npos ) << tGroups << tMessage ;
            restamp( tSame );
        }
    }

    // the same number of terminals with another curve
    {
        ScratchDir tDir ;
        copy_mesh( "three_tapes_one_open_tri3" );
        std::string tText = two_closed_one_open( "1" );
        { TapeCase tSetup( tDir.write( "input.conf", tText ) ); }
        tText = two_closed_one_open( "2" );
        replace( tText, "box.msh", "box.bfm" );
        const std::string tMessage = refusal_behind_the_stamp( tDir.write( "other.conf", tText ) );
        EXPECT_NE( tMessage.find( "terminals in this input file" ), std::string::npos ) << tMessage ;
    }

    // the same terminals in another order
    {
        ScratchDir tDir ;
        copy_mesh( "three_tapes_one_open_tri3" );
        std::string tText = two_closed_one_open( "1], [2" );
        { TapeCase tSetup( tDir.write( "input.conf", tText ) ); }
        tText = two_closed_one_open( "2], [1" );
        replace( tText, "box.msh", "box.bfm" );
        const std::string tMessage = refusal_behind_the_stamp( tDir.write( "other.conf", tText ) );
        EXPECT_NE( tMessage.find( "terminals in this input file" ), std::string::npos ) << tMessage ;
    }

    // One shell's curve follows another's open tape along sideset 15 to the plane x = 4.
    {
        ScratchDir tDir ;
        copy_mesh( "two_tapes_one_open_tri3" );
        std::string tText = flat( gDeck );
        replace( tText, "    thinshell : tape\n    {\n        sidesets : 8 ;\n    }\n",
            "    thinshell : tape\n    {\n        sidesets : 15 ;\n    }\n    thinshell : inner\n    {\n        sidesets : 10 ;\n    }\n" );
        replace( tText, "blocks : 1, 2 ;", "blocks : 1:3 ;" );
        replace( tText, "1 : 8 ;", "1 : 10, 15 ;" );
        replace( tText, "homology\n", "layers : inner\n{\n    copper : 20 mum ;\n    copper : 2 mum ;\n    copper : 20 mum ;\n}\n\nhomology\n" );
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDir.write( "input.conf", tText ) ); } );
        EXPECT_NE( tMessage.find( "a long edge of that tape" ), std::string::npos ) << tMessage ;
    }

    // a circuit drives the tape as a current does
    {
        ScratchDir tDir ;
        copy_mesh( "half_tape_tri3" );
        tDir.write( "drive.cir", "* a current source on the tape\nIs live 0 SIN(0 1 10)\n.end\n" );
        const std::string tDeck = tDir.write( "input.conf", without_current( half( "air antisymmetry" ) )
            + "circuit\n{\n    file : drive.cir ;\n    topology\n    {\n        terminal pair\n        {\n"
              "            label : Z1 ;\n            node + : live ;\n            node - : 0 ;\n"
              "            input curves : [1] ;\n            length : 1 m ;\n        }\n    }\n}\n" );
        const std::string tMessage = refusal( [ & ]()
        {
            fem::MaxwellFactory tFactory( tDeck );
            electronics::ElectricalCircuitFactory tCircuit( tDeck, tFactory.boundary_conditions() );
            tFactory.create_magnetic_kernel();
        } );
        EXPECT_NE( tMessage.find( "a long edge of that tape" ), std::string::npos ) << tMessage ;
    }

    // a curve around the domain encloses the tape as its own curve does
    {
        ScratchDir tDir ;
        copy_mesh( "half_tape_tri3" );
        std::string tText = half( "air antisymmetry" );
        replace( tText, "1 : 8 ;", "1 : 8 ;\n        2 : 1:6 ;" );
        replace( tText, "input curves : [1] ;", "input curves : [2] ;" );
        const std::string tDeck = tDir.write( "input.conf", tText );
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDeck ); } );
        EXPECT_NE( tMessage.find( "is no terminal curve of a tape" ), std::string::npos ) << tMessage ;
    }

    // in 3D, the open edge is reached only through a mesh file
    {
        ScratchDir tDir ;
        copy_mesh( "half_tape_tet4" );
        { TapeCase tSetup( tDir.write( "open.conf", without_current( half_3d( "air antisymmetry" ) ) ) ); }
        std::string tText = half_3d( "air antisymmetry" );
        replace( tText, "box.msh", "box.bfm" );
        const std::string tMessage = refusal_behind_the_stamp( tDir.write( "bfm.conf", tText ) );
        EXPECT_NE( tMessage.find( "through curve 1," ), std::string::npos ) << tMessage ;
    }

    // The open edge rule applies per tape within a shell.
    ScratchDir tDir ;
    copy_mesh( "two_tapes_one_open_tri3" );
    const std::string tInner = tDir.write( "inner.conf", one_open( "10" ) );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tInner ); } ), "" );
    const std::string tOuter = tDir.write( "outer.conf", one_open( "8" ) );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tOuter ); } ).find( "through curve 1," ), std::string::npos );
}

TEST( BufferRim, BulkTerminalsBesideAnOpenEdgeGiveAWarning )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    // block 3 of half_tape_and_conductor_tri3.msh carries the current, the tape none
    auto tWithConductor = []( std::string aDeck )
    {
        replace( aDeck, "blocks : 1, 2 ;\n    }\n", "blocks : 1, 2 ;\n    }\n"
                        "    conductor\n    {\n        blocks : 3 ;\n        material : copper ;\n    }\n" );
        replace( aDeck, "input curves : [1] ;", "input terminals : [3] ;" );
        return aDeck ;
    };

    struct Case { const char * mName ; std::string mDeck ; bool mWarns ; };
    for ( const Case & tCase : { Case{ "symmetry",   tWithConductor( half( "air symmetry" ) ), false },
                                 Case{ "undeclared", tWithConductor( flat( gDeck ) ),          true  } } )
    {
        SCOPED_TRACE( tCase.mName );
        ScratchDir tDir ;
        copy_mesh( "half_tape_and_conductor_tri3" );
        const std::string tDeck = tDir.write( "input.conf", tCase.mDeck );

        std::filesystem::file_time_type tWritten ;
        for ( const bool tFresh : { true, false } )
        {
            SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );
            ::testing::internal::CaptureStdout();
            const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDeck ); } );
            const std::string tOutput  = ::testing::internal::GetCapturedStdout();
            EXPECT_EQ( tMessage, "" );
            EXPECT_EQ( tOutput.find( "symmetry plane ( sidesets 5, 6 )" ) != std::string::npos, tCase.mWarns ) << tOutput ;

            // backdated, so that a rebuild within the same second is visible
            if ( tFresh )
            {
                tWritten = backdate( "box.bfm" );
                continue ;
            }
            EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;
        }
    }
}

TEST( BufferRim, IncompleteInputIsRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "periodic_tape_tet4" );
    const std::string tEmpty = tDir.write( "empty.conf", with_layers( gDeck, "" ) );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tEmpty ); } ).find( "is empty" ), std::string::npos );

    // a mesh file that has the period but not its node pairs
    {
        const std::string tDeck = tDir.write( "input.conf", gDeck );
        { TapeCase tSetup( tDeck ); }
        hid_t tFile = H5Fopen( "box.bfm", H5F_ACC_RDWR, H5P_DEFAULT );
        ASSERT_GE( H5Ldelete( tFile, "periodic/nodes", H5P_DEFAULT ), 0 );
        H5Fclose( tFile );
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDeck ); } );
        EXPECT_NE( tMessage.find( "no table of node pairs" ), std::string::npos ) << tMessage ;
        std::filesystem::remove( "box.bfm" );
    }

    {
        const std::string tDeck = tDir.write( "input.conf", gDeck );
        { TapeCase tSetup( tDeck ); }
        hid_t tFile = H5Fopen( "box.bfm", H5F_ACC_RDWR, H5P_DEFAULT );
        ASSERT_GE( H5Ldelete( tFile, "thinshells/rims", H5P_DEFAULT ), 0 );
        H5Fclose( tFile );
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDeck ); } );
        EXPECT_NE( tMessage.find( "how the edges of its buffer layers were treated" ), std::string::npos ) << tMessage ;
        std::filesystem::remove( "box.bfm" );
    }

    // the same mesh without the triangles of the four caps
    std::ifstream tIn( "box.msh" );
    std::ostringstream tHead ;
    std::ostringstream tBody ;
    std::string tLine ;
    while ( std::getline( tIn, tLine ) && tLine != "$Elements" ) tHead << tLine << "\n" ;
    std::getline( tIn, tLine );
    uint tCount = 0 ;
    while ( std::getline( tIn, tLine ) && tLine != "$EndElements" )
    {
        std::istringstream tWords( tLine );
        uint tID, tType, tNumTags, tPhysical, tGeometry ;
        tWords >> tID >> tType >> tNumTags >> tPhysical >> tGeometry ;
        if ( tType == 2 && ( tGeometry == 1 || tGeometry == 2 || tGeometry == 41 || tGeometry == 73 ) ) continue ;
        tBody << tLine << "\n" ;
        ++tCount ;
    }
    tIn.close();
    tDir.write( "box.msh", tHead.str() + "$Elements\n" + std::to_string( tCount ) + "\n" + tBody.str() + "$EndElements\n" );

    const std::string tBare = tDir.write( "bare.conf", without_curves( gDeck ) );
    const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tBare ); } );
    EXPECT_NE( tMessage.find( "plane of the period has no facets" ), std::string::npos ) << tMessage ;
}

TEST( BufferRim, TemperaturesAtTheRimAreIndependent )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "periodic_tape_tet4" );
    const std::string tDeck = tDir.write( "input.conf", with_terminals( gDeck ) );
    TbulkGuard tBulk ;

    for ( const bool tFresh : { true, false } )
    {
        SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );
        TapeCase tSetup( tDeck );
        fem::ThermalFactory tThermal( tDeck, tSetup.mKernel.get() );
        auto tKernel = tThermal.create_thermal_kernel();
        check_step( tSetup, 10, 8 );
        for ( const auto & tPair : buffer_pairs( tSetup.mesh() ) )
        {
            EXPECT_NE( row( tKernel->dofmgr(), tPair.first, "T" ), row( tKernel->dofmgr(), tPair.second, "T" ) )
                << "node " << tPair.first->id() ;
        }
    }
}

TEST( BufferRim, FilesOfAnotherPlaneTypeAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "half_tape_tri3" );
    auto tDump = []( TapeCase & aSetup, const std::string & aPath )
    {
        auto tControl = aSetup.mFactory.create_controller();
        tControl->initialize_timestep();
        tControl->finalize( false );
        tControl->save_memdump( aPath );
        return tControl ;
    };

    TapeCase tOpen( tDir.write( "open.conf", without_current( half( "air antisymmetry" ) ) ) );
    tDump( tOpen, "open.hdf5" );
    EXPECT_NE( refusal( [ & ]() { tOpen.mesh()->save( "late.bfm" ); } ).find( "removed the ties" ), std::string::npos );
    EXPECT_FALSE( std::filesystem::exists( "late.bfm" ) );

    // The open edge is valid without current.
    {
        std::string tDriven = half( "air antisymmetry" );
        replace( tDriven, "box.msh", "box.bfm" );
        EXPECT_NE( refusal_behind_the_stamp( tDir.write( "driven.conf", tDriven ) ).find( "through curve 1," ), std::string::npos );
    }

    std::string tText = without_current( half( "air symmetry" ) );
    const std::string tClosedDeck = tDir.write( "closed.conf", tText );
    replace( tText, "box.msh", "box.bfm" );
    const std::string tBfmDeck = tDir.write( "bfm.conf", tText );
    EXPECT_NE( refusal_behind_the_stamp( tBfmDeck ).find( "makes it a symmetry plane" ), std::string::npos );
    std::filesystem::remove( "box.bfm" );

    TapeCase tClosed( tClosedDeck );
    std::filesystem::copy_file( "box.bfm", "closed.bfm" );

    // The last of two sideset declarations takes precedence.
    {
        std::string tTwice = tText ;
        replace( tTwice, "    curves\n", "    air antisymmetry\n    {\n        sidesets : 6 ;\n    }\n    curves\n" );
        const std::string tMessage = refusal_behind_the_stamp( tDir.write( "twice.conf", tTwice ) );
        EXPECT_NE( tMessage.find( "sideset 6" ), std::string::npos ) << tMessage ;
        EXPECT_NE( tMessage.find( "makes it a plane that is no symmetry plane" ), std::string::npos ) << tMessage ;
        std::filesystem::copy_file( "closed.bfm", "box.bfm", std::filesystem::copy_options::overwrite_existing );
    }
    auto tControl = tDump( tClosed, "closed.hdf5" );
    EXPECT_EQ( refusal( [ & ]() { tControl->load_memdump( "closed.hdf5" ); } ), "" );
    EXPECT_NE( refusal( [ & ]() { tControl->load_memdump( "open.hdf5" ); } ), "" );

    // Only the tag changes because the edge count already distinguishes the two meshes.
    {
        hid_t  tFile   = H5Fopen( "closed.hdf5", H5F_ACC_RDWR, H5P_DEFAULT );
        hid_t  tGroup  = H5Gopen2( tFile, "meta", H5P_DEFAULT );
        herr_t tStatus = H5Ldelete( tGroup, "buffer_rim", H5P_DEFAULT );
        ASSERT_GE( tStatus, 0 );
        hdf5::save_scalar_to_file( tGroup, "buffer_rim", tOpen.mesh()->buffer_rim_tag(), tStatus );
        H5Gclose( tGroup );
        H5Fclose( tFile );
    }
    EXPECT_NE( refusal( [ & ]() { tControl->load_memdump( "closed.hdf5" ); } ).find( "other nodes tied" ), std::string::npos );

    {
        hid_t  tFile   = H5Fopen( "open.hdf5", H5F_ACC_RDONLY, H5P_DEFAULT );
        hid_t  tGroup  = H5Gopen2( tFile, "meta", H5P_DEFAULT );
        herr_t tStatus = 0 ;
        uint64_t tTag  = 0 ;
        hdf5::load_scalar_from_file( tGroup, "buffer_rim", tTag, tStatus );
        H5Gclose( tGroup );
        H5Fclose( tFile );
        EXPECT_EQ( tTag, tOpen.mesh()->buffer_rim_tag() );
        EXPECT_NE( tTag, 0u );
    }

    TapeCase tReloaded( tBfmDeck );
    EXPECT_NE( tClosed.mesh()->buffer_rim_tag(), 0u );
    EXPECT_NE( tClosed.mesh()->buffer_rim_tag(), tOpen.mesh()->buffer_rim_tag() );
    EXPECT_EQ( tClosed.mesh()->buffer_rim_tag(), tReloaded.mesh()->buffer_rim_tag() );
}

TEST( BufferRim, ChangedFilesAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "tape_tri3" );
    std::string tText = flat( gDeck );
    id_t tBuffer = 0 ;
    {
        TapeCase tSetup( tDir.write( "input.conf", tText ) );
        for ( mesh::Block * tBlock : tSetup.mesh()->blocks() )
        {
            if ( tBlock->domain_type() == DomainType::Buffer ) tBuffer = tBlock->id();
        }
    }
    ASSERT_NE( tBuffer, 0u );
    replace( tText, "box.msh", "box.bfm" );
    const std::string tDeck = tDir.write( "bfm.conf", tText );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tDeck ); } ), "" );

    // The deck changes the type of the saved buffer block.
    {
        std::string tOther = tText ;
        replace( tOther, "    curves\n", "    ferro\n    {\n        blocks : " + std::to_string( tBuffer )
                                         + " ;\n        material : buffer ;\n    }\n    curves\n" );
        std::filesystem::copy_file( "box.bfm", "keep.bfm" );
        const std::string tMessage = refusal_behind_the_stamp( tDir.write( "retyped.conf", tOther ) );
        EXPECT_NE( tMessage.find( "were built with buffer layers" ), std::string::npos ) << tMessage ;
        std::filesystem::copy_file( "keep.bfm", "box.bfm", std::filesystem::copy_options::overwrite_existing );
    }

    auto tDelete = []( const char * aPath )
    {
        hid_t tFile = H5Fopen( "box.bfm", H5F_ACC_RDWR, H5P_DEFAULT );
        const herr_t tStatus = H5Ldelete( tFile, aPath, H5P_DEFAULT );
        H5Fclose( tFile );
        return tStatus ;
    };

    for ( const std::string tChange : { "none", "weight", "source" } )
    {
        if ( tChange == "none" )
        {
            ASSERT_GE( tDelete( "hanging/nodes" ), 0 );
        }
        else if ( tChange == "weight" )
        {
            // one row per tied node
            const hid_t tRows = H5Tvlen_create( H5T_NATIVE_DOUBLE );
            edit< hvl_t >( "hanging/nodes/weights", tRows, []( std::vector< hvl_t > & aRows )
            {
                for ( hvl_t & tRow : aRows )
                {
                    for ( size_t k=0; k<tRow.len; ++k ) static_cast< double * >( tRow.p )[ k ] *= 0.5 ;
                }
            } );
            H5Tclose( tRows );
        }
        else
        {
            // each node with one source takes the source of the next such node
            const hid_t tRows = H5Tvlen_create( H5T_NATIVE_UINT );
            edit< hvl_t >( "hanging/nodes/topology", tRows, []( std::vector< hvl_t > & aRows )
            {
                unsigned int * tLast = nullptr ;
                for ( hvl_t & tRow : aRows )
                {
                    if ( tRow.len != 1 ) continue ;
                    if ( tLast != nullptr ) std::swap( *tLast, *static_cast< unsigned int * >( tRow.p ) );
                    tLast = static_cast< unsigned int * >( tRow.p );
                }
            } );
            H5Tclose( tRows );
        }
        const std::string tMessage = refusal( [ & ]() { TapeCase tSetup( tDeck ); } );
        EXPECT_NE( tMessage.find( "the ties at their rims" ), std::string::npos ) << tChange << tMessage ;
        std::filesystem::copy_file( "keep.bfm", "box.bfm", std::filesystem::copy_options::overwrite_existing );
    }

    ASSERT_GE( tDelete( "thinshells/rim_tag" ), 0 );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDeck ); } ).find( "is damaged" ), std::string::npos );

    // Separate cases add a buffer layer to the plain shell and reorder the conductors.
    copy_mesh( "two_tapes_one_open_tri3" );
    std::filesystem::remove( "box.bfm" );
    tText = one_open( "8" );
    replace( tText, "    thinshell : tape\n    {\n        sidesets : 8, 10 ;\n    }\n",
                    "    thinshell : plain\n    {\n        sidesets : 8 ;\n    }\n    thinshell : tape\n    {\n        sidesets : 10 ;\n    }\n" );
    replace( tText, "homology\n", "layers : plain\n{\n    copper : 20 mum ;\n    copper : 1 mum ;\n    copper : 20 mum ;\n}\n\nhomology\n" );
    id_t tMiddle = 0 ;
    {
        TapeCase tSetup( tDir.write( "two.conf", tText ) );
        ASSERT_GE( tSetup.mesh()->abstract_nodes().size(), 2u );
        for ( mesh::ThinShell * tShell : tSetup.mesh()->thin_shells() )
        {
            if ( tShell->blocks().size() == 3 ) tMiddle = tShell->blocks()( 1 )->id();
        }
    }
    ASSERT_NE( tMiddle, 0u );
    std::filesystem::copy_file( "box.bfm", "keep.bfm", std::filesystem::copy_options::overwrite_existing );
    replace( tText, "box.msh", "box.bfm" );
    const std::string tTwo = tDir.write( "two_bfm.conf", tText );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tTwo ); } ), "" );

    replace( tText, "    curves\n", "    buffer\n    {\n        blocks : " + std::to_string( tMiddle )
                                   + " ;\n        material : buffer ;\n    }\n    curves\n" );
    EXPECT_NE( refusal_behind_the_stamp( tDir.write( "more.conf", tText ) ).find( "The buffer layers, the ties" ), std::string::npos );
    std::filesystem::copy_file( "keep.bfm", "box.bfm", std::filesystem::copy_options::overwrite_existing );

    edit< unsigned int >( "nodes/abstract", H5T_NATIVE_UINT, []( std::vector< unsigned int > & aIDs )
    {
        std::swap( aIDs.front(), aIDs.back() );
    } );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tTwo ); } ).find( "order of the conductors" ), std::string::npos );
}

TEST( BufferRim, FilesWithAnOpenRimAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "periodic_tape_tet4" );
    std::string tText = with_terminals( gDeck );
    const std::string tDeck = tDir.write( "input.conf", tText );
    replace( tText, "box.msh", "box.bfm" );
    const std::string tBfmDeck = tDir.write( "bfm.conf", tText );

    auto tDelete = []( const char * aFile, const char * aPath )
    {
        hid_t tFile = H5Fopen( aFile, H5F_ACC_RDWR, H5P_DEFAULT );
        const herr_t tStatus = H5Ldelete( tFile, aPath, H5P_DEFAULT );
        H5Fclose( tFile );
        return tStatus ;
    };

    fem::MaxwellFactory tFactory( tDeck );
    auto tKernel  = tFactory.create_magnetic_kernel();
    auto tControl = tFactory.create_controller();
    tControl->initialize_timestep();
    tControl->finalize( false );
    tControl->save_memdump( "new.hdf5" );
    EXPECT_EQ( refusal( [ & ]() { tControl->load_memdump( "new.hdf5" ); } ), "" );
    ASSERT_GE( tDelete( "new.hdf5", "meta/buffer_rim" ), 0 );
    EXPECT_NE( refusal( [ & ]() { tControl->load_memdump( "new.hdf5" ); } ).find( "rims of the buffer" ),
               std::string::npos );

    EXPECT_EQ( refusal( [ & ]() { fem::MaxwellFactory tOther( tBfmDeck ); } ), "" );
    {
        ASSERT_GE( tDelete( "box.bfm", "meta/config" ), 0 );
        ASSERT_GE( tDelete( "box.bfm", "meta/config_text" ), 0 );
        hid_t  tFile   = H5Fopen( "box.bfm", H5F_ACC_RDWR, H5P_DEFAULT );
        hid_t  tGroup  = H5Gopen2( tFile, "meta", H5P_DEFAULT );
        herr_t tStatus = 0 ;
        hdf5::save_string_to_file( tGroup, "config_text", "thinshell.ghost = off", tStatus );
        H5Gclose( tGroup );
        H5Fclose( tFile );
    }
    EXPECT_NE( refusal( [ & ]() { fem::MaxwellFactory tOther( tBfmDeck ); } ).find( "rims of its buffer" ),
               std::string::npos );

    TapeCase tSetup( tDeck );
    EXPECT_NE( ( "\n" + tSetup.mesh()->config_text() + "\n" ).find( "\nbuffer.rim = closed\n" ), std::string::npos );
    check_step( tSetup, 10, 8 );
}


// The mesh stamp records only the name of each layer material.
TEST( BufferRim, LayersOfAnotherKindAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    const std::string tBuffer = "    mid\n    {\n        builtin : magnesia ;\n    }\n" ;
    const std::string tMetal  = "    mid\n    {\n        builtin : copper ;\n    }\n" ;
    struct Case { std::string mBuilt ; std::string mUsed ; const char * mMessage ; };
    const Case tCases[] = {
        { tMetal,  tBuffer, "was meshed as a conducting layer" },
        { tBuffer, tMetal,  "was meshed as a buffer layer" } };

    for ( const Case & tCase : tCases )
    {
        SCOPED_TRACE( tCase.mMessage );
        ScratchDir tDir ;
        copy_mesh( "periodic_tape_tet4" );
        std::string tText = gDeck ;
        replace( tText, "    buffer\n    {\n        builtin : magnesia ;\n    }\n", tCase.mBuilt );
        replace( tText, "    buffer : 1 mum ;", "    mid : 1 mum ;" );
        const std::string tBuilt = tDir.write( "built.conf", tText );
        { TapeCase tSetup( tBuilt ); }
        EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tBuilt ); } ), "" );

        replace( tText, tCase.mBuilt, tCase.mUsed );
        const std::string tUsed = tDir.write( "used.conf", tText );
        ASSERT_EQ( fem::maxwell::mesh_config_tag( InputFile( tBuilt ) ), fem::maxwell::mesh_config_tag( InputFile( tUsed ) ) );
        EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tUsed ); } ).find( tCase.mMessage ), std::string::npos );

        std::filesystem::remove( "box.bfm" );
        EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tUsed ); } ), "" );
    }

    // Only the second of two shells changes.
    ScratchDir tDir ;
    copy_mesh( "three_tapes_tri3" );
    std::string tText = stack();
    replace( tText, "    thinshell : tape\n    {\n        sidesets : 5:7 ;\n    }\n",
        "    thinshell : tape\n    {\n        sidesets : 5 ;\n    }\n    thinshell : other\n    {\n        sidesets : 6, 7 ;\n    }\n" );
    replace( tText, "homology\n", "layers : other\n{\n    copper : 20 mum ;\n    mid : 1 mum ;\n    copper : 20 mum ;\n}\n\nhomology\n" );
    replace( tText, "materials\n{\n", "materials\n{\n" + tMetal );
    { TapeCase tSetup( tDir.write( "built.conf", tText ) ); }
    replace( tText, tMetal, tBuffer );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDir.write( "used.conf", tText ) ); } ).find( "of thin shell other was meshed as a conducting layer" ),
               std::string::npos );
}

TEST( BufferRim, FingerprintNamesTheBufferLayers )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "tape_tri3" );
    TapeCase tSetup( tDir.write( "input.conf", without_buffer( flat( gDeck ) ) ) );
    EXPECT_EQ( mesh::compute_buffer_rim_tag( tSetup.mesh() ), 0u );

    // Only the position of the one buffer layer changes.
    Cell< mesh::Block * > & tLayers = tSetup.mesh()->thin_shells()( 0 )->blocks();
    ASSERT_GE( tLayers.size(), 2u );
    uint64_t tTags[ 2 ] ;
    for ( uint k=0; k<2; ++k )
    {
        const DomainType tType = tLayers( k )->domain_type();
        tLayers( k )->set_domain_type( DomainType::Buffer );
        tTags[ k ] = mesh::compute_buffer_rim_tag( tSetup.mesh() );
        tLayers( k )->set_domain_type( tType );
    }
    EXPECT_NE( tTags[ 0 ], 0u );
    EXPECT_NE( tTags[ 0 ], tTags[ 1 ] );
}

TEST( BufferRim, CurveAlongASymmetryPlaneIsRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    // Sideset 35 of half_tape_tet4.msh meets the tape along its long edge on the plane x = 0.
    ScratchDir tDir ;
    copy_mesh( "half_tape_tet4" );
    std::string tText = half_3d( "air symmetry" );
    replace( tText, "2 : 36 @ 31 ;", "2 : 36 @ 31 ;\n        3 : 35 @ 31 ;" );
    const std::string tDeck = tDir.write( "input.conf", tText );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDeck ); } ).find( "Curve 3 of thin shell tape runs along the symmetry plane" ),
               std::string::npos );

    // Without a buffer layer, the deck may use this terminal curve.
    const std::string tPlain = tDir.write( "plain.conf", without_buffer( tText ) );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tPlain ); } ), "" );
    std::filesystem::remove( "box.bfm" );

    // A background field overrides symmetry. Removing it invalidates the saved mesh.
    const std::string tQuiet = without_current( tText );
    std::string tField = tQuiet ;
    replace( tField, "    bearing\n", "    background\n    {\n        sidesets : 35, 54 ;\n        direction : 1, 0, 0 ;\n"
                                      "        type : constant ;\n        amplitude : 1 A/m ;\n    }\n    bearing\n" );
    const std::string tBuilt = tDir.write( "field.conf", tField );
    ASSERT_EQ( fem::maxwell::mesh_config_tag( InputFile( tBuilt ) ),
               fem::maxwell::mesh_config_tag( InputFile( tDir.write( "quiet.conf", tQuiet ) ) ) );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tBuilt ); } ), "" );
    // The edge lies on both sidesets. Either one alone can restore symmetry.
    for ( const char * tStill : { "35", "54", "" } )
    {
        for ( const char * tFile : { "box.msh", "box.bfm" } )
        {
            std::string tLoaded = tStill[ 0 ] == 0 ? tQuiet : tField ;
            replace( tLoaded, "box.msh", tFile );
            if ( tStill[ 0 ] != 0 ) replace( tLoaded, "sidesets : 35, 54 ;\n        direction", std::string( "sidesets : " ) + tStill + " ;\n        direction" );
            EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDir.write( "loaded.conf", tLoaded ) ); } ).find( "a plane with a terminal curve" ),
                       std::string::npos ) << tFile << " " << tStill ;
        }
    }
}

TEST( BufferRim, CurveInsideTheMeshIsRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    // sideset 37 of periodic_soldered_tapes_tet4.msh meets the tape of sideset 49 along a long edge
    ScratchDir tDir ;
    copy_mesh( "periodic_soldered_tapes_tet4" );
    std::string tText = with_terminals( gDeck );
    replace( tText, "sidesets : 32 ;", "sidesets : 49 ;" );
    replace( tText, "1 : 1 @ 32 ;\n        2 : 41 @ 32 ;", "1 : 2 @ 49 ;\n        2 : 72 @ 49 ;" );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tDir.write( "input.conf", tText ) ); } ), "" );
    std::filesystem::remove( "box.bfm" );

    replace( tText, "2 : 72 @ 49 ;", "2 : 72 @ 49 ;\n        3 : 37 @ 49 ;" );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDir.write( "inner.conf", tText ) ); } ).find( "Curve 3 of thin shell tape runs along an edge of the tape inside the mesh" ),
               std::string::npos );

    // Without a buffer layer, the deck may use this terminal curve.
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tDir.write( "plain.conf", without_buffer( tText ) ) ); } ), "" );

    // one element long: both ends of the long edge lie on the caps, the edge itself does not
    copy_mesh( "soldered_tapes_one_cell_tet4" );
    std::filesystem::remove( "box.bfm" );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDir.write( "short.conf", tText ) ); } ).find( "Curve 3 of thin shell tape runs along an edge of the tape inside the mesh" ),
               std::string::npos );
    replace( tText, "\n        3 : 37 @ 49 ;", "" );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tDir.write( "short.conf", tText ) ); } ), "" );
}

// the tapes of periodic_two_tapes_tet4.msh swap places over the period; sidesets 61 and 145 are part of one side
TEST( BufferRim, TiesThatDifferOverThePeriodAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "periodic_two_tapes_tet4" );
    std::string tText = without_curves( two_tape_deck( "    thinshell : tape\n    {\n        sidesets : 33, 65, -115, -157 ;\n    }\n" ) );
    EXPECT_EQ( refusal( [ & ]() { TapeCase tSetup( tDir.write( "input.conf", tText ) ); } ), "" );
    std::filesystem::remove( "box.bfm" );

    // the tie at the slave end only, then at the master end only
    for ( const char * tPlane : { "61, 145", "119, 193" } )
    {
        std::string tHalf = tText ;
        replace( tHalf, "    periodic\n", std::string( "    air symmetry\n    {\n        sidesets : " ) + tPlane + " ;\n    }\n    periodic\n" );
        EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDir.write( "half.conf", tHalf ) ); } ).find( "but the period ties the two" ),
                   std::string::npos ) << tPlane ;
        std::filesystem::remove( "box.bfm" );
    }
}

TEST( BufferRim, CurveNumbersAreUnique )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    copy_mesh( "periodic_tape_tet4" );
    std::string tText = gDeck ;
    replace( tText, "2 : 41 @ 32 ;", "2 : 41 @ 32 ;\n        01 : 41 @ 32 ;" );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDir.write( "input.conf", tText ) ); } ).find( "Curve 1 is declared twice" ),
               std::string::npos );

    copy_mesh( "tape_tri3" );
    tText = flat( gDeck );
    replace( tText, "1 : 8 ;", "1 : 8 ;\n        01 : 8 ;" );
    EXPECT_NE( refusal( [ & ]() { TapeCase tSetup( tDir.write( "flat.conf", tText ) ); } ).find( "Curve 1 is declared twice" ),
               std::string::npos );
}

// a restart reads the saved mesh, the dump was written on the fresh one
TEST( BufferRim, SavedMeshKeepsTheDiscretizationTag )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    TbulkGuard tBulk ;
    struct Case { const char * mMesh ; std::string mDeck ; };
    for ( const Case & tCase : { Case{ "tape_tri3", flat( gDeck ) },
                                 Case{ "half_tape_tet4", half_3d( "air symmetry" ) },
                                 Case{ "periodic_tape_tet4", coated( without_buffer( gDeck ) ) } } )
    {
        SCOPED_TRACE( tCase.mMesh );
        ScratchDir tDir ;
        copy_mesh( tCase.mMesh );
        const std::string tDeck = tDir.write( "input.conf", tCase.mDeck );
        uint64_t tTags[ 2 ];
        std::filesystem::file_time_type tWritten ;
        for ( uint64_t & tTag : tTags )
        {
            {
                TapeCase tSetup( tDeck );
                tTag = tSetup.mesh()->discretization_tag();
            }
            if ( & tTag != tTags ) continue ;

            // backdated, so that a rebuild within the same second is visible
            std::filesystem::last_write_time( "box.bfm",
                std::filesystem::last_write_time( "box.bfm" ) - std::chrono::hours( 1 ) );
            tWritten = std::filesystem::last_write_time( "box.bfm" );
        }
        EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;
        EXPECT_EQ( tTags[ 0 ], tTags[ 1 ] );
    }
}

#endif

