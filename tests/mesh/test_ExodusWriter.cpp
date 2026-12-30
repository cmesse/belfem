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

#ifdef BELFEM_EXODUS

#include <algorithm>
#include <cstdio>
#include <string>
#include <unistd.h>
#include <vector>

#include "exodusII.h"

#include "typedefs.hpp"
#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_Facet.hpp"
#include "cl_Mesh.hpp"
#include "cl_SideSet.hpp"

using namespace belfem ;

namespace
{
    // Block b starts at x = 2b. Side set b+1 lists facet 0 of its element at y = 2 before the one at y = 0.
    void
    build_row( Mesh & aMesh, const std::vector< id_t > & aBlockIDs, const ElementType aLineType, const int aLinePosition )
    {
        mesh::ElementFactory tFactory ;
        const bool tFlat = aMesh.number_of_dimensions() == 2 ;
        const uint tNumCorners = tFlat ? 4 : 8 ;
        id_t tElementID = 100 ;

        auto node = [ & ]( const real x, const real y, const real z )
        {
            aMesh.nodes().push( new mesh::Node( aMesh.nodes().size() + 1, x, y, z ) );
            return aMesh.nodes().last();
        };

        auto add_lines = [ & ]()
        {
            mesh::Block * tBlock = new mesh::Block( 50, 1 );
            mesh::Element * tLine = tFactory.create_element( aLineType, --tElementID );
            for ( uint k=0; k<tLine->number_of_nodes(); ++k ) tLine->insert_node( node( k, 9, 0 ), k );
            tLine->set_block_id( 50 );
            tBlock->insert_element( tLine );
            aMesh.blocks().push( tBlock );
        };

        Cell< mesh::Node * > tNodes ;
        for ( uint b=0; b<aBlockIDs.size(); ++b )
        {
            if ( aLinePosition == static_cast< int >( b ) ) add_lines();

            mesh::Block   * tBlock   = new mesh::Block( aBlockIDs[ b ], 2 );
            mesh::SideSet * tSideSet = new mesh::SideSet( b + 1, 2 );
            mesh::Element * tElements[ 2 ];
            for ( uint e=0; e<2; ++e )
            {
                mesh::Element * tElement = tFactory.create_element( tFlat ? ElementType::QUAD4 : ElementType::HEX8, --tElementID );
                for ( uint k=0; k<tNumCorners; ++k )
                {
                    tElement->insert_node( node( 2.0 * b + ( k % 4 == 1 || k % 4 == 2 ), 2.0 * e + ( k % 4 > 1 ), k / 4 ), k );
                }
                tElement->set_block_id( aBlockIDs[ b ] );
                tBlock->insert_element( tElement );
                tElements[ e ] = tElement ;
            }
            for ( const uint e : { 1u, 0u } )
            {
                mesh::Element * tSide = tFactory.create_element( tFlat ? ElementType::LINE2 : ElementType::QUAD4, 200 + 2 * b + e );
                tElements[ e ]->get_nodes_of_facet( 0, tNodes );
                for ( uint k=0; k<tNodes.size(); ++k ) tSide->insert_node( tNodes( k ), k );
                mesh::Facet * tFacet = new mesh::Facet( tSide );
                tFacet->set_master( tElements[ e ], 0 );
                tSideSet->insert_facet( tFacet );
            }
            aMesh.blocks().push( tBlock );
            aMesh.sidesets().push( tSideSet );
        }
        if ( aLinePosition == static_cast< int >( aBlockIDs.size() ) ) add_lines();

        aMesh.finalize();
    }

    struct Contents
    {
        int NumElements = 0 ;
        // lowest x and y of the element behind each facet, per side set
        std::vector< std::vector< std::pair< double, double > > > Corners ;
    };

    void
    read_file( const std::string & aPath, Contents & aContents )
    {
        int tCpu = sizeof( double ), tIo = 0 ;
        float tVersion ;
        const int f = ex_open( aPath.c_str(), EX_READ, & tCpu, & tIo, & tVersion );
        ASSERT_GE( f, 0 );

        char tTitle[ MAX_LINE_LENGTH + 1 ];
        int tDim, tNumNodes, tNumBlocks, tNumNodeSets, tNumSideSets ;
        ASSERT_EQ( ex_get_init( f, tTitle, & tDim, & tNumNodes, & aContents.NumElements, & tNumBlocks, & tNumNodeSets, & tNumSideSets ), 0 );

        std::vector< double > x( tNumNodes ), y( tNumNodes ), z( tNumNodes );
        ASSERT_EQ( ex_get_coord( f, x.data(), y.data(), z.data() ), 0 );

        std::vector< int > tBlockIDs( tNumBlocks );
        ASSERT_EQ( ex_get_ids( f, EX_ELEM_BLOCK, tBlockIDs.data() ), 0 );

        std::vector< std::pair< double, double > > tCorners ;
        for ( const int tID : tBlockIDs )
        {
            char tType[ MAX_STR_LENGTH + 1 ];
            int tCount, tNodesPerElement, a, b, c ;
            ASSERT_EQ( ex_get_block( f, EX_ELEM_BLOCK, tID, tType, & tCount, & tNodesPerElement, & a, & b, & c ), 0 );
            std::vector< int > tNodes( tCount * tNodesPerElement );
            ASSERT_EQ( ex_get_conn( f, EX_ELEM_BLOCK, tID, tNodes.data(), nullptr, nullptr ), 0 );
            for ( int e=0; e<tCount; ++e )
            {
                std::pair< double, double > tLow( 1e9, 1e9 );
                for ( int k=0; k<tNodesPerElement; ++k )
                {
                    const int n = tNodes[ e * tNodesPerElement + k ] - 1 ;
                    tLow.first  = std::min( tLow.first, x[ n ] );
                    tLow.second = std::min( tLow.second, y[ n ] );
                }
                tCorners.push_back( tLow );
            }
        }

        for ( int s=1; s<=tNumSideSets; ++s )
        {
            int tCount = 0, tNumFactors = 0 ;
            ASSERT_EQ( ex_get_set_param( f, EX_SIDE_SET, s, & tCount, & tNumFactors ), 0 );
            ASSERT_EQ( tCount, 2 );
            int tElements[ 2 ] = { 0, 0 }, tSides[ 2 ];
            ASSERT_EQ( ex_get_set( f, EX_SIDE_SET, s, tElements, tSides ), 0 );
            aContents.Corners.emplace_back();
            for ( const int e : tElements )
            {
                ASSERT_GE( e, 1 );
                ASSERT_LE( e, static_cast< int >( tCorners.size() ) );
                aContents.Corners.back().push_back( tCorners[ e - 1 ] );
            }
        }
        ex_close( f );
    }

    std::string
    file_name()
    {
        return ::testing::TempDir() + "belfem_test_exodus_" + std::to_string( ::getpid() ) + ".exo" ;
    }
}

TEST( ExodusWriter, SideSetsNameTheirOwnElement )
{
    const std::string tPath = file_name();

    for ( const uint tDim : { 2u, 3u } )
    for ( const ElementType tLineType : { ElementType::LINE2, ElementType::LINE3 } )
    for ( const std::vector< id_t > & tIDs : { std::vector< id_t >{ 1, 2, 3 }, { 3, 1, 2 }, { 60, 70, 40 } } )
    {
        for ( int tPosition=-1; tPosition<4; ++tPosition )
        {
            SCOPED_TRACE( std::to_string( tDim ) + "D, " + to_string( tLineType ) + ", first block "
                          + std::to_string( tIDs[ 0 ] ) + ", lines at " + std::to_string( tPosition ) );
            Mesh tMesh( tDim, 0, false );
            build_row( tMesh, tIDs, tLineType, tPosition );
            tMesh.save( tPath );

            Contents tContents ;
            read_file( tPath, tContents );
            std::remove( tPath.c_str() );
            if ( HasFatalFailure() ) return ;

            EXPECT_EQ( tContents.NumElements, 6 + ( tDim == 2 && tPosition >= 0 ? 1 : 0 ) );
            ASSERT_EQ( tContents.Corners.size(), 3u );
            for ( uint s=0; s<3; ++s )
            {
                EXPECT_EQ( tContents.Corners[ s ][ 0 ], std::make_pair( 2.0 * s, 2.0 ) );
                EXPECT_EQ( tContents.Corners[ s ][ 1 ], std::make_pair( 2.0 * s, 0.0 ) );
            }
        }
    }
}

TEST( ExodusWriter, RefusesWhatTheFileCannotHold )
{
    const std::string tPath = file_name();
    {
        Mesh tMesh( 3, 0, false );
        build_row( tMesh, {}, ElementType::LINE2, 0 );
        EXPECT_THROW( tMesh.save( tPath ), std::exception );
        EXPECT_NE( ::access( tPath.c_str(), F_OK ), 0 );
    }
    {
        Mesh tMesh( 3, 0, false );
        build_row( tMesh, { 1 }, ElementType::LINE2, 1 );
        tMesh.sidesets()( 0 )->facet_by_index( 0 )->set_master( tMesh.blocks()( 1 )->element( 0 ), 0, false );
        EXPECT_THROW( tMesh.save( tPath ), std::exception );
        std::remove( tPath.c_str() );
    }
}

#endif
