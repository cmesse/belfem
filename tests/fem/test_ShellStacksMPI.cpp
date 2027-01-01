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

#include <cmath>
#include <memory>

#include "cl_Block.hpp"
#include "cl_Element.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_Facet.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_Mesh_ConnectivityCalculator.hpp"
#include "cl_Mesh_Distributor.hpp"
#include "cl_SideSet.hpp"
#include "cl_ThinShell.hpp"
#include "cl_Vector.hpp"
#include "commtools.hpp"
#include "support/periodic_tape.hpp"
#include "support/side_coating.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    const uint gNumColumns   = 6 ;
    const uint gNumTriangles = 2 * gNumColumns ;

    real
    thickness( const uint aLayer ) { return 0.1 * ( aLayer + 1 ) ; }

    // layer number 9 is reserved for the shell facets
    id_t
    layer_id( const uint q, const uint l, const uint e ) { return 1000 * ( q + 1 ) + 100 * l + e + 1 ; }

    // two strips whose facets share one edge, but whose layers share no nodes
    std::unique_ptr< Mesh >
    create_strips( const uint aNumLayers, const bool aHasSolid )
    {
        auto aMesh = std::make_unique< Mesh >( 3, 0, true );
        if ( comm_rank() != 0 ) return aMesh ;

        mesh::ElementFactory tFactory ;
        id_t tNodeID = 0 ;
        auto tNode = [ & ]( const real x, const real y, const real z )
        {
            aMesh->nodes().push( new mesh::Node( ++tNodeID, x, y, z ) );
            return aMesh->nodes()( aMesh->nodes().size() - 1 );
        };
        auto tPenta = [ & ]( const ElementType aType, const id_t aID, mesh::Block * aBlock,
                             Cell< mesh::Node * > & aBottom, Cell< mesh::Node * > & aTop, const uint * aCorners )
        {
            mesh::Element * aElement = tFactory.create_element( aType, aID );
            for ( uint k=0; k<3; ++k )
            {
                aElement->insert_node( aBottom( aCorners[ k ] ), k );
                aElement->insert_node( aTop( aCorners[ k ] ), k + 3 );
            }
            aElement->set_block_id( aBlock->id() );
            aBlock->insert_element( aElement );
            return aElement ;
        };

        const uint tNumStations = 2 * gNumColumns + 1 ;
        Cell< mesh::Node * > tSurface, tBelow, tAbove ;
        for ( uint i=0; i<2*tNumStations; ++i )
        {
            const real c = i / 2 ;
            const real x = c + 0.05 * c * c ;
            tSurface.push( tNode( x, i % 2, 0.0 ) );
            if ( aHasSolid )
            {
                tBelow.push( tNode( x, i % 2, -1.0 ) );
                tAbove.push( tNode( x, i % 2,  1.0 ) );
            }
        }

        mesh::Block * tSolids[ 2 ] = { nullptr, nullptr };
        for ( uint s=0; s<2 && aHasSolid; ++s )
        {
            tSolids[ s ] = new mesh::Block( 1 + s, 2 * gNumTriangles );
            aMesh->blocks().push( tSolids[ s ] );
        }

        for ( uint q=0; q<2; ++q )
        {
            const uint tOffset = 2 * q * gNumColumns ;

            Cell< mesh::Block * > tBlocks ;
            for ( uint l=0; l<aNumLayers; ++l )
            {
                tBlocks.push( new mesh::Block( 10 * ( q + 1 ) + l, gNumTriangles ) );
                tBlocks( l )->set_domain_type( DomainType::ThinShell );
                aMesh->blocks().push( tBlocks( l ) );
            }

            Cell< Cell< mesh::Node * > > tLevels( aNumLayers + 1, Cell< mesh::Node * >() );
            real z = 0.0 ;
            for ( uint l=0; l<=aNumLayers; ++l )
            {
                for ( uint i=0; i<2*( gNumColumns + 1 ); ++i )
                {
                    mesh::Node * tFoot = tSurface( tOffset + i );
                    tLevels( l ).push( tNode( tFoot->x(), tFoot->y(), z ) );
                }
                z += thickness( l );
            }

            // with this type, finalize() leaves the facets on the surface nodes
            mesh::SideSet * tSideSet = new mesh::SideSet( q + 1, gNumTriangles );
            tSideSet->set_domain_type( DomainType::ThinShell );
            for ( uint e=0; e<gNumTriangles; ++e )
            {
                const uint c = 2 * ( e / 2 );
                const uint tCorners[ 2 ][ 3 ] = { { c, c + 2, c + 3 }, { c, c + 3, c + 1 } };
                const uint * n = tCorners[ e % 2 ];

                mesh::Element * tTriangle = tFactory.create_element( ElementType::TRI3, layer_id( q, 9, e ) );
                for ( uint k=0; k<3; ++k ) tTriangle->insert_node( tSurface( tOffset + n[ k ] ), k );
                mesh::Facet * tFacet = new mesh::Facet( tTriangle );
                tFacet->set_sideset_id( q + 1 );

                mesh::Element * tFirst = nullptr ;
                mesh::Element * tLast  = nullptr ;
                for ( uint l=0; l<aNumLayers; ++l )
                {
                    tLast = tPenta( ElementType::PENTA6TS, layer_id( q, l, e ), tBlocks( l ), tLevels( l ), tLevels( l + 1 ), n );
                    if ( l == 0 ) tFirst = tLast ;
                }
                if ( aHasSolid )
                {
                    const uint s[ 3 ] = { tOffset + n[ 0 ], tOffset + n[ 1 ], tOffset + n[ 2 ] };
                    tFirst = tPenta( ElementType::PENTA6, 100 * q + e + 1, tSolids[ 0 ], tBelow, tSurface, s );
                    tLast  = tPenta( ElementType::PENTA6, 100 * q + e + 51, tSolids[ 1 ], tSurface, tAbove, s );
                }
                tFacet->set_master( tFirst, 4, false );
                tFacet->set_slave( tLast, 3, 0 );
                tSideSet->insert_facet( tFacet );
            }
            aMesh->sidesets().push( tSideSet );

            mesh::ThinShell * tShell = new mesh::ThinShell( tSideSet, nullptr );
            tShell->blocks() = tBlocks ;
            Vector< real > tThicknesses( aNumLayers );
            for ( uint l=0; l<aNumLayers; ++l ) tThicknesses( l ) = thickness( l );
            tShell->set_thicknesses( tThicknesses );
            tShell->set_materials( Cell< string >( aNumLayers, "copper" ) );
            aMesh->thin_shells().push( tShell );
        }
        aMesh->finalize();
        return aMesh ;
    }

    // the last rank owns shell aLastShell, the others share the other shell
    void
    set_owners( Mesh * aMesh, const uint aLastShell )
    {
        const proc_t tLast = comm_size() - 1 ;
        for ( mesh::Node * tNode : aMesh->nodes() ) tNode->set_owner( comm_size() );

        auto tSet = [ & ]( mesh::Element * aElement, const proc_t aOwner )
        {
            aElement->set_owner( aOwner );
            for ( uint k=0; k<aElement->number_of_nodes(); ++k )
            {
                mesh::Node * tNode = aElement->node( k );
                tNode->set_owner( std::min( tNode->owner(), aOwner ) );
            }
        };
        for ( uint q=0; q<2; ++q )
        {
            mesh::ThinShell * tShell = aMesh->thin_shells()( q );
            for ( uint e=0; e<gNumTriangles; ++e )
            {
                const proc_t tOwner = q == aLastShell ? tLast : ( proc_t ) ( e * tLast / gNumTriangles );
                mesh::Facet * tFacet = tShell->facets()( e );
                tFacet->set_owner( tOwner );
                tSet( tFacet->element(), tOwner );
                tSet( tFacet->master(), tOwner );
                tSet( tFacet->slave(), tOwner );
                for ( mesh::Block * tBlock : tShell->blocks() ) tSet( tBlock->element( e ), tOwner );
            }
        }
    }

    bool
    has_stack( Mesh * aMesh, const uint q, const uint e ) { return aMesh->facet_exists( layer_id( q, 9, e ) ); }

    void
    check_stacks( Mesh * aMesh, const uint aNumLayers )
    {
        uint tNumShells = 0 ;
        for ( uint q=0; q<2; ++q )
        {
            bool tHasShell = false ;
            for ( uint e=0; e<gNumTriangles; ++e )
            {
                const bool tHasStack = has_stack( aMesh, q, e );
                tHasShell = tHasShell || tHasStack ;
                for ( uint l=0; l<aNumLayers; ++l )
                {
                    EXPECT_EQ( aMesh->element_exists( layer_id( q, l, e ) ), tHasStack )
                        << "shell " << q + 1 << ", facet " << e << ", layer " << l ;
                }
            }
            if ( tHasShell ) ++tNumShells ;
        }
        EXPECT_EQ( aMesh->thin_shells().size(), tNumShells );
        for ( mesh::ThinShell * tShell : aMesh->thin_shells() ) EXPECT_EQ( tShell->blocks().size(), aNumLayers );
    }

    std::unique_ptr< Mesh >
    distribute_strips( Mesh * aMesh )
    {
        if ( comm_rank() == 0 )
        {
            mesh::ConnectivityCalculator tCalculator( aMesh );
            tCalculator.connect_elements_to_elements();
            tCalculator.connect_facets_to_facets();
        }
        mesh::Distributor tDistributor( comm_rank() == 0 ? aMesh : nullptr );
        tDistributor.run();
        return std::unique_ptr< Mesh >( comm_rank() == 0 ? nullptr : tDistributor.partial_mesh() );
    }

    const std::pair< uint, bool > gCases[ 4 ] = { { 2, false }, { 3, false }, { 2, true }, { 3, true } };
}

TEST( ShellStacksMPI, ARankGetsTheStackBeyondTheCommonEdge )
{
    for ( const auto & [ tNumLayers, tHasSolid ] : gCases )
    {
        for ( const uint tLastShell : { 0, 1 } )
        {
            SCOPED_TRACE( std::to_string( tNumLayers ) + " layers" + ( tHasSolid ? " between solids" : "" )
                          + ", last rank owns shell " + std::to_string( tLastShell + 1 ) );
            auto tMesh = create_strips( tNumLayers, tHasSolid );
            if ( comm_rank() == 0 ) set_owners( tMesh.get(), tLastShell );
            auto tPart = distribute_strips( tMesh.get() );
            if ( comm_rank() == 0 ) continue ;

            check_stacks( tPart.get(), tNumLayers );
            if ( comm_rank() != comm_size() - 1 ) continue ;

            // facet 10 of the first and 1 of the second shell lie on the common edge
            EXPECT_TRUE( has_stack( tPart.get(), 0, 10 ) );
            EXPECT_TRUE( has_stack( tPart.get(), 1, 1 ) );
            EXPECT_FALSE( has_stack( tPart.get(), 1 - tLastShell, tLastShell == 0 ? gNumTriangles - 1 : 0 ) );
        }
    }
}

TEST( ShellStacksMPI, AMiddleLayerBringsItsStackItsFacetAndTheSolids )
{
    for ( const uint tShell : { 0, 1 } )
    {
        SCOPED_TRACE( "shell " + std::to_string( tShell + 1 ) );
        auto tMesh = create_strips( 3, true );
        const id_t tOriginalID = 100000 ;
        if ( comm_rank() == 0 )
        {
            // a node of the solid below is the duplicate of a node without elements
            mesh::Node * tDuplicate = tMesh->facet( layer_id( tShell, 9, 5 ) )->master()->node( 0 );
            mesh::Node * tOriginal = new mesh::Node( tOriginalID, tDuplicate->x(), tDuplicate->y(), tDuplicate->z() );
            tOriginal->set_index( tMesh->nodes().size() );
            tOriginal->allocate_duplicate_container( 1 );
            tOriginal->add_duplicate( tDuplicate );
            tDuplicate->set_original( tOriginal );
            tMesh->nodes().push( tOriginal );

            for ( mesh::Node * tNode : tMesh->nodes() ) tNode->set_owner( 0 );
            for ( mesh::Element * tElement : tMesh->elements() ) tElement->set_owner( 0 );
            for ( mesh::Facet * tFacet : tMesh->facets() )
            {
                tFacet->set_owner( 0 );
                tFacet->element()->set_owner( 0 );
            }
            tMesh->element( layer_id( tShell, 1, 5 ) )->set_owner( comm_size() - 1 );
        }
        auto tPart = distribute_strips( tMesh.get() );
        if ( comm_rank() != comm_size() - 1 ) continue ;

        check_stacks( tPart.get(), 3 );
        // no ASSERT: the other ranks are already in the next distribution
        EXPECT_TRUE( has_stack( tPart.get(), tShell, 5 ) );
        if ( ! has_stack( tPart.get(), tShell, 5 ) ) continue ;
        mesh::Facet * tFacet = tPart->facet( layer_id( tShell, 9, 5 ) );
        EXPECT_TRUE( tFacet->has_master() && tFacet->has_slave() );
        if ( ! tFacet->has_master() || ! tFacet->has_slave() ) continue ;
        EXPECT_EQ( tFacet->master()->id(), 100 * tShell + 6 );
        EXPECT_EQ( tFacet->slave()->id(), 100 * tShell + 56 );
        EXPECT_EQ( tFacet->master()->node( 0 )->original()->id(), tOriginalID );
        EXPECT_FALSE( has_stack( tPart.get(), 1 - tShell, tShell == 0 ? gNumTriangles - 1 : 0 ) );
    }
}

TEST( ShellStacksMPI, TheKernelKnowsTheVolumeOfEveryLayerElement )
{
    for ( const auto & [ tNumLayers, tHasSolid ] : gCases )
    {
        SCOPED_TRACE( std::to_string( tNumLayers ) + " layers" + ( tHasSolid ? " between solids" : "" ) );
        auto tMesh = create_strips( tNumLayers, tHasSolid );

        fem::KernelParameters tParams( *tMesh );
        if ( comm_rank() == 0 )
        {
            Vector< id_t > tBlocks( tMesh->blocks().size() );
            for ( uint b=0; b<tBlocks.length(); ++b ) tBlocks( b ) = tMesh->blocks()( b )->id();
            tParams.select_blocks( tBlocks );
        }
        fem::Kernel tKernel( & tParams );
        if ( comm_rank() != 0 ) check_stacks( tKernel.mesh(), tNumLayers );

        const Vector< real > & tVolumes = tKernel.mesh()->field_data( "_Volumes" );
        for ( mesh::Element * tElement : tKernel.mesh()->elements() )
        {
            // volume of a prism: 0.5 x column length x 1 m x height
            real tLength = 0.0 ;
            for ( uint k=1; k<3; ++k ) tLength = std::max( tLength, std::abs( tElement->node( k )->x() - tElement->node( 0 )->x() ) );
            const real tHeight = tElement->type() == ElementType::PENTA6TS ? thickness( ( tElement->id() / 100 ) % 10 ) : 1.0 ;
            const real tExpected = 0.5 * tLength * tHeight ;
            EXPECT_NEAR( tVolumes( tElement->index() ), tExpected, 1e-12 ) << "element " << tElement->id() ;
        }
    }
}

TEST( ShellStacksMPI, APeriodicTapeWithABufferHasCompleteStacks )
{
    for ( const bool tIsCoated : { false, true } )
    {
        SCOPED_TRACE( tIsCoated ? "coated" : "bare" );
        ScratchDir tDir ;
        tDir.write( "box.msh", box_mesh( 0.0, false ) );
        fem::MaxwellFactory tFactory( tDir.write( "input.conf", tIsCoated ? coated( gDeck ) : std::string( gDeck ) ) );
        auto tKernel = tFactory.create_magnetic_kernel();

        Mesh * tMesh = tKernel->mesh();

        uint tNumShells = tMesh->thin_shells().size();
        broadcast( tNumShells );
        ASSERT_EQ( tNumShells, 1u );

        // per facet of rank 0: its owner, its ID, and the IDs of its layers
        Vector< id_t > tStacks ;
        uint tNumLayers = 0 ;
        if ( comm_rank() == 0 )
        {
            mesh::ThinShell * tShell = tMesh->thin_shells()( 0 );
            tNumLayers = tShell->blocks().size();
            tStacks.set_size( tShell->facets().size() * ( tNumLayers + 2 ) );
            index_t c = 0 ;
            for ( index_t e=0; e<tShell->facets().size(); ++e )
            {
                tStacks( c++ ) = tShell->facets()( e )->owner();
                tStacks( c++ ) = tShell->facets()( e )->id();
                for ( mesh::Block * tBlock : tShell->blocks() ) tStacks( c++ ) = tBlock->element( e )->id();
            }
            share( tStacks );
        }
        else
        {
            receive( tStacks );
        }
        broadcast( tNumLayers );

        uint tCount = 0 ;
        for ( index_t c=0; c<tStacks.length(); c+=tNumLayers + 2 )
        {
            const bool tHasFacet = tMesh->facet_exists( tStacks( c + 1 ) );
            if ( tStacks( c ) == ( id_t ) comm_rank() )
            {
                EXPECT_TRUE( tHasFacet ) << "facet " << tStacks( c + 1 );
            }
            for ( uint l=0; l<tNumLayers; ++l )
            {
                EXPECT_EQ( tMesh->element_exists( tStacks( c + 2 + l ) ), tHasFacet )
                    << "facet " << tStacks( c + 1 ) << ", layer " << l ;
            }
            if ( tHasFacet ) ++tCount ;
        }
        EXPECT_EQ( tMesh->thin_shells().size(), tCount > 0 ? 1u : 0u );
        for ( mesh::ThinShell * tShell : tMesh->thin_shells() )
        {
            EXPECT_EQ( tShell->facets().size(), tCount );
            EXPECT_EQ( tShell->blocks().size(), tNumLayers );
        }
    }
}
