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

#include <algorithm>
#include <cmath>
#include <memory>

#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_Facet.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_FEM_SideSet.hpp"
#include "cl_IF_InterpolationFunctionFactory.hpp"
#include "cl_IWG.hpp"
#include "cl_Material.hpp"
#include "cl_MaterialFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_MeshChecker.hpp"
#include "cl_SideSet.hpp"
#include "commtools.hpp"
#include "meshtools.hpp"

using namespace belfem;

namespace
{
    const uint gCells[ 3 ] = { 2, 2, 3 };
    const real gSize[ 3 ]  = { 0.004, 0.006, 0.01 }; // [m]

    const uint gNormalOrder = 48 ;

    const real gAlpha = 3.0e4 ; // [W/(m^2 K)]
    const real gHot   = 600.0 ; // [K]
    const real gCold  = 300.0 ; // [K]

    real
    coordinate( const mesh::Node * aNode, const uint aAxis )
    {
        return aAxis == 0 ? aNode->x() : aAxis == 1 ? aNode->y() : aNode->z() ;
    }

    bool
    lies_on( mesh::Element * aFacet, const uint aAxis, const real aPosition )
    {
        for ( uint k=0; k<aFacet->number_of_nodes(); ++k )
        {
            if ( std::abs( coordinate( aFacet->node( k ), aAxis ) - aPosition ) > 1e-9 ) return false ;
        }
        return true ;
    }

    // sidesets 1 to 6 are the outer faces, 7 to 9 the first inner plane of each axis
    real
    plane( const id_t aSideSet )
    {
        const uint tAxis = ( aSideSet - 1 ) % 3 ;
        return aSideSet < 4 ? 0.0 : aSideSet < 7 ? gSize[ tAxis ] : gSize[ tAxis ] / gCells[ tAxis ];
    }

    void
    build_box( Mesh & aMesh, const ElementType aType, const uint aFirstCase )
    {
        fem::InterpolationFunctionFactory tFunctions ;
        std::unique_ptr< fem::InterpolationFunction > tFunction( tFunctions.create_lagrange_function( aType ) );
        Matrix< real > tXi ;
        tFunction->param_coords( tXi );

        const uint tOrder = static_cast< uint >( mesh::interpolation_order_numeric( aType ) );
        uint n[ 3 ];
        for ( uint d=0; d<3; ++d ) n[ d ] = gCells[ d ] * tOrder + 1 ;

        Cell< mesh::Node * > tNodes( n[ 0 ] * n[ 1 ] * n[ 2 ], nullptr );
        mesh::ElementFactory tFactory ;
        mesh::Block * tBlock = new mesh::Block( 1, gCells[ 0 ] * gCells[ 1 ] * gCells[ 2 ] );

        for ( uint e=0; e<gCells[ 0 ] * gCells[ 1 ] * gCells[ 2 ]; ++e )
        {
            const uint tCell[ 3 ] = { e % gCells[ 0 ], ( e / gCells[ 0 ] ) % gCells[ 1 ], e / ( gCells[ 0 ] * gCells[ 1 ] ) };

            // the 48 symmetries of the cube, half of them mirror images; four runs use them all
            const uint tCase = aFirstCase < 48 ? 7 * ( aFirstCase + e ) % 48 : 0 ;
            const uint tAxes[ 6 ][ 3 ] = { { 0, 1, 2 }, { 1, 0, 2 }, { 1, 2, 0 }, { 0, 2, 1 }, { 2, 0, 1 }, { 2, 1, 0 } };

            mesh::Element * tElement = tFactory.create_element( aType, e + 1 );
            for ( uint k=0; k<tElement->number_of_nodes(); ++k )
            {
                uint l[ 3 ];
                for ( uint d=0; d<3; ++d )
                {
                    const real tSign = ( tCase >> d ) & 1 ? -1.0 : 1.0 ;
                    const real x = tSign * tXi( tAxes[ tCase / 8 ][ d ], k );
                    l[ d ] = tCell[ d ] * tOrder + static_cast< uint >( std::lround( 0.5 * ( x + 1.0 ) * tOrder ) );
                }
                mesh::Node * & tNode = tNodes( ( l[ 2 ] * n[ 1 ] + l[ 1 ] ) * n[ 0 ] + l[ 0 ] );
                if ( tNode == nullptr )
                {
                    tNode = new mesh::Node( aMesh.nodes().size() + 1,
                        gSize[ 0 ] * l[ 0 ] / ( n[ 0 ] - 1 ), gSize[ 1 ] * l[ 1 ] / ( n[ 1 ] - 1 ), gSize[ 2 ] * l[ 2 ] / ( n[ 2 ] - 1 ) );
                    aMesh.nodes().push( tNode );
                }
                tElement->insert_node( tNode, k );
            }
            tElement->set_block_id( 1 );
            tBlock->insert_element( tElement );
        }
        aMesh.blocks().push( tBlock );

        id_t tID = tBlock->number_of_elements();
        for ( id_t s=1; s<10; ++s )
        {
            const uint tAxis = ( s - 1 ) % 3 ;
            mesh::SideSet * tSideSet = new mesh::SideSet( s, tBlock->number_of_elements() / gCells[ tAxis ] );
            Cell< mesh::Node * > tSide ;
            for ( mesh::Element * tElement : tBlock->elements() )
            {
                real tCenter = 0.0 ;
                for ( uint k=0; k<8; ++k ) tCenter += 0.125 * coordinate( tElement->node( k ), tAxis );
                if ( std::abs( tCenter - plane( s ) ) > 0.6 * gSize[ tAxis ] / gCells[ tAxis ] ) continue ;
                if ( s > 6 && tCenter > plane( s ) ) continue ;

                for ( uint f=0; f<6; ++f )
                {
                    mesh::Element * tQuad = tFactory.create_element( mesh::element_type_of_facet( aType, f ), tID + 1 );
                    tElement->get_nodes_of_facet( f, tSide );
                    for ( uint k=0; k<tSide.size(); ++k ) tQuad->insert_node( tSide( k ), k );
                    if ( lies_on( tQuad, tAxis, plane( s ) ) )
                    {
                        mesh::Facet * tFacet = new mesh::Facet( tQuad );
                        tFacet->set_sideset_id( s );
                        tSideSet->insert_facet( tFacet );
                        ++tID ;
                    }
                    else
                    {
                        delete tQuad ;
                    }
                }
            }
            aMesh.sidesets().push( tSideSet );
        }
        aMesh.finalize();
        for ( mesh::Facet * tFacet : aMesh.facets() ) tFacet->compute_orientation();
    }

    void
    expect_facets_on_their_elements( Mesh & aMesh )
    {
        Cell< mesh::Node * > tNodes ;
        for ( mesh::SideSet * tSideSet : aMesh.sidesets() )
        {
            const uint a = ( tSideSet->id() - 1 ) % 3 ;
            const uint b = ( a + 1 ) % 3 ;
            const uint c = ( a + 2 ) % 3 ;

            EXPECT_EQ( tSideSet->number_of_facets(), aMesh.block( 1 )->number_of_elements() / gCells[ a ] );
            for ( mesh::Facet * tFacet : tSideSet->facets() )
            {
                EXPECT_TRUE( lies_on( tFacet->element(), a, plane( tSideSet->id() ) ) );

                ASSERT_TRUE( tFacet->has_master() );
                tFacet->master()->get_nodes_of_facet( tFacet->index_on_master(), tNodes );
                for ( uint k=0; k<tNodes.size(); ++k ) EXPECT_EQ( tFacet->element()->node( k ), tNodes( k ) );

                const mesh::Node * p = tNodes( 0 );
                const mesh::Node * q = tNodes( 1 );
                const mesh::Node * r = tNodes( 2 );
                const real tNormal = ( coordinate( q, b ) - coordinate( p, b ) ) * ( coordinate( r, c ) - coordinate( p, c ) )
                                   - ( coordinate( q, c ) - coordinate( p, c ) ) * ( coordinate( r, b ) - coordinate( p, b ) );
                real tCenter = 0.0 ;
                for ( uint k=0; k<8; ++k ) tCenter += 0.125 * coordinate( tFacet->master()->node( k ), a );
                EXPECT_GT( tNormal * ( plane( tSideSet->id() ) - tCenter ), 0.0 );

                EXPECT_EQ( tFacet->has_slave(), tSideSet->id() > 6 );
                if ( ! tFacet->has_slave() ) continue ;

                Cell< mesh::Node * > tSlave ;
                tFacet->slave()->get_nodes_of_facet( tFacet->index_on_slave(), tSlave );
                for ( mesh::Node * tNode : tSlave ) EXPECT_NEAR( coordinate( tNode, a ), plane( tSideSet->id() ), 1e-9 );
                const uint tOrientation = tFacet->orientation_on_slave();
                ASSERT_TRUE( tOrientation > 0 && tOrientation < 5 );
                for ( uint k=0; k<4; ++k ) EXPECT_EQ( tSlave( k ), tNodes( ( tOrientation + 3 - k ) % 4 ) );
            }
        }
    }

    real
    lambda_integral( const Material * aMaterial, const real aFrom, const real aTo )
    {
        const uint n = 400 ;
        const real tStep = ( aTo - aFrom ) / n ;
        real tSum = 0.0 ;
        for ( uint k=0; k<n; ++k ) tSum += aMaterial->lambda( aFrom + ( k + 0.5 ) * tStep ) * tStep ;
        return tSum ;
    }

    void
    expect_heat_balance( const ElementType aType, const uint aAxis, const uint aFirstCase )
    {
        SCOPED_TRACE( to_string( aType ) + ", heat flux along axis " + std::to_string( aAxis ) );

        Mesh tMesh( 3, 0, true );
        if ( comm_rank() == 0 ) build_box( tMesh, aType, aFirstCase );

        const id_t tHotFace  = aAxis + 1 ;
        const id_t tColdFace = aAxis + 4 ;

        fem::KernelParameters tParams( tMesh );
        if ( comm_rank() == 0 )
        {
            Vector< id_t > tBlocks( 1, 1 );
            Vector< id_t > tFaces( 2 );
            tFaces( 0 ) = tHotFace ;
            tFaces( 1 ) = tColdFace ;
            tParams.select_blocks( tBlocks );
            tParams.select_sidesets( tFaces );
        }
        fem::Kernel tKernel( & tParams );
        if ( comm_rank() == 0 ) expect_facets_on_their_elements( tMesh );

        MaterialFactory tMaterials ;
        Material * tCopper = tMaterials.create_material( "copper", 50.0, false );
        tKernel.add_material( "copper", tCopper );

        fem::DofManager * tField = tKernel.create_field(
            tKernel.create_equation( IwgType::StaticHeatConduction, ModelDimensionality::ThreeD, { 1 }, { tHotFace, tColdFace } ) );
        tField->set_solver( SolverType::MUMPS );
        if ( tField->block_exists( 1 ) )
        {
            tField->block( 1 )->set_material( "copper" );
            if ( aType == ElementType::HEX27 )
            {
                EXPECT_EQ( tField->block( 1 )->integration()->number_of_integration_points(), 27u );
            }
        }
        for ( const id_t s : { tHotFace, tColdFace } )
        {
            if ( tField->sideset_exists( s ) ) tField->sideset( s )->impose_alpha( gAlpha, s == tHotFace ? gHot : gCold );
        }
        tField->initialize();

        // impose_alpha creates alpha as zero and Tinf with one value for all nodes
        Mesh & tParts = * tField->mesh() ;
        tParts.field_data( "T" ).fill( 0.5 * ( gHot + gCold ) );
        if ( comm_rank() == 0 )
        {
            for ( mesh::Node * tNode : tParts.nodes() )
            {
                tParts.field_data( "alpha" )( tNode->index() ) = gAlpha ;
                tParts.field_data( "Tinf" )( tNode->index() ) = coordinate( tNode, aAxis ) < 0.5 * gSize[ aAxis ] ? gHot : gCold ;
            }
        }
        tField->distribute_fields( { "T", "alpha", "Tinf" } );

        for ( uint i=0; i<12; ++i )
        {
            tField->compute_jacobian_and_rhs();
            tField->solve();
        }

        if ( comm_rank() != 0 ) return ;

        real tLow = gCold, tHigh = gHot, tWallHot = 0.0, tWallCold = 0.0, tFlux = 0.0 ;
        for ( uint i=0; i<60; ++i )
        {
            tWallHot  = 0.5 * ( tLow + tHigh );
            tWallCold = gCold + ( gHot - tWallHot );
            tFlux     = gAlpha * ( gHot - tWallHot );
            ( lambda_integral( tCopper, tWallCold, tWallHot ) > tFlux * gSize[ aAxis ] ? tHigh : tLow ) = tWallHot ;
        }
        ASSERT_GT( tWallHot - tWallCold, 10.0 );

        // 1D balance: the integral of lambda from the cold wall to T is flux times distance
        real tError = 0.0 ;
        for ( mesh::Node * tNode : tParts.nodes() )
        {
            const real T = tParts.field_data( "T" )( tNode->index() );
            ASSERT_TRUE( std::isfinite( T ) );
            const real tHeat = lambda_integral( tCopper, tWallCold, T ) - tFlux * ( gSize[ aAxis ] - coordinate( tNode, aAxis ) );
            tError = std::max( tError, std::abs( tHeat / tCopper->lambda( T ) ) );
        }
        EXPECT_LT( tError, 1e-5 );
    }

    void
    expect_heat_balance( const ElementType aType )
    {
        expect_heat_balance( aType, 0, gNormalOrder );
        for ( uint k=0; k<4; ++k ) expect_heat_balance( aType, k % 3, 12 * k );
    }
}

TEST( HexHeatConduction, Hex8AnyNodeOrder )  { expect_heat_balance( ElementType::HEX8 ); }
TEST( HexHeatConduction, Hex20AnyNodeOrder ) { expect_heat_balance( ElementType::HEX20 ); }
TEST( HexHeatConduction, Hex27AnyNodeOrder ) { expect_heat_balance( ElementType::HEX27 ); }
TEST( HexHeatConduction, Hex64AnyNodeOrder ) { expect_heat_balance( ElementType::HEX64 ); }

TEST( HexHeatConduction, FlipBeforeTheMeshIsFinalizedAgain )
{
    if ( comm_rank() != 0 ) GTEST_SKIP() << "serial";

    for ( const ElementType tType : { ElementType::HEX8, ElementType::HEX20, ElementType::HEX27, ElementType::HEX64 } )
    {
        SCOPED_TRACE( to_string( tType ) );
        Mesh tMesh( 3, 0, true );
        build_box( tMesh, tType, 0 );
        tMesh.unfinalize();
        MeshChecker tChecker( & tMesh );
        tMesh.finalize();
        expect_facets_on_their_elements( tMesh );
    }
}
