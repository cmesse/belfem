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

#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_Facet.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_Calculator.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Element.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_IWG.hpp"
#include "cl_Material.hpp"
#include "cl_MaterialFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_SideSet.hpp"
#include "commtools.hpp"

using namespace belfem;

namespace
{
    const uint gCells      = 8 ;
    const uint gFirstFacet = 1001 ;
    const real gThickness  = 0.5 ;
    const real gTwist      = 0.25 ;

    // Only the first column is straight, so each part of a balanced partition has twisted cells.
    bool
    is_twisted( const uint aElement )
    {
        return ( ( aElement - 1 ) / 2 ) % gCells > 0 ;
    }

    // The top is distorted so that most cross sections are quadratic in z; a linear layer would hide a wrong volume.
    void
    build_layer( Mesh & aMesh, const real aTwist )
    {
        const uint n = gCells + 1 ;
        for ( uint k=0; k<2*n*n; ++k )
        {
            const real x = k % n ;
            const real y = ( k / n ) % n ;
            const real tShift = k < n * n || x < 1.0 ? 0.0 : aTwist * ( x - 1.0 );
            aMesh.nodes().push( new mesh::Node( k + 1, x + tShift, y + tShift * y / gCells, k < n * n ? 0.0 : gThickness ) );
        }

        mesh::ElementFactory tFactory ;
        mesh::Block * tBlock = new mesh::Block( 1, 2 * gCells * gCells );
        mesh::SideSet * tSideSet = new mesh::SideSet( 1, 2 * gCells * gCells );
        for ( uint e=0; e<2*gCells*gCells; ++e )
        {
            const uint k = ( e / 2 / gCells ) * n + ( e / 2 ) % gCells ;
            const uint tCorners[ 2 ][ 3 ] = { { k, k + 1, k + n + 1 }, { k, k + n + 1, k + n } };

            mesh::Element * tElement = tFactory.create_element( ElementType::PENTA6TS, e + 1 );
            mesh::Element * tTriangle = tFactory.create_element( ElementType::TRI3, gFirstFacet + e );
            for ( uint i=0; i<3; ++i )
            {
                tElement->insert_node( aMesh.nodes()( tCorners[ e % 2 ][ i ] ), i );
                tElement->insert_node( aMesh.nodes()( tCorners[ e % 2 ][ i ] + n * n ), i + 3 );

                // seen from outside, the lower face runs the other way round
                tTriangle->insert_node( aMesh.nodes()( tCorners[ e % 2 ][ 2 - i ] ), i );
            }
            tElement->set_block_id( 1 );
            tBlock->insert_element( tElement );

            mesh::Facet * tFacet = new mesh::Facet( tTriangle );
            tFacet->set_sideset_id( 1 );
            tSideSet->insert_facet( tFacet );
        }
        aMesh.blocks().push( tBlock );
        aMesh.sidesets().push( tSideSet );
        aMesh.finalize();
    }

    // area of the cross section at the height z = aPosition * gThickness
    real
    section( mesh::Element * aElement, const real aPosition )
    {
        real x[ 3 ];
        real y[ 3 ];
        for ( uint i=0; i<3; ++i )
        {
            x[ i ] = ( 1.0 - aPosition ) * aElement->node( i )->x() + aPosition * aElement->node( i + 3 )->x();
            y[ i ] = ( 1.0 - aPosition ) * aElement->node( i )->y() + aPosition * aElement->node( i + 3 )->y();
        }
        return 0.5 * ( ( x[ 1 ] - x[ 0 ] ) * ( y[ 2 ] - y[ 0 ] ) - ( x[ 2 ] - x[ 0 ] ) * ( y[ 1 ] - y[ 0 ] ) );
    }

    void
    expect_flags_and_volumes( const real aTwist )
    {
        Mesh tMesh( 3, 0, true );
        if ( comm_rank() == 0 ) build_layer( tMesh, aTwist );

        fem::KernelParameters tParams( tMesh );
        Vector< id_t > tIDs( 1, 1 );
        if ( comm_rank() == 0 )
        {
            tParams.select_blocks( tIDs );
            tParams.select_sidesets( tIDs );
        }
        fem::Kernel tKernel( & tParams );

        for ( mesh::Element * tElement : tKernel.mesh()->elements() )
        {
            EXPECT_EQ( tElement->is_curved(), aTwist > 0.0 && is_twisted( tElement->id() ) ) << "element " << tElement->id();
        }
        uint tNumFacets = 0 ;
        for ( mesh::Facet * tFacet : tKernel.mesh()->facets() )
        {
            const bool tTwisted = is_twisted( tFacet->id() - gFirstFacet + 1 );
            EXPECT_EQ( tFacet->is_curved(), aTwist > 0.0 && tTwisted ) << "facet " << tFacet->id();
            if ( tTwisted ) ++tNumFacets ;
        }
        EXPECT_GT( tNumFacets, 0u );

        MaterialFactory tMaterials ;
        tKernel.add_material( "copper", tMaterials.create_material( "copper", 50.0, false ) );
        fem::DofManager * tField = tKernel.create_field(
            tKernel.create_equation( IwgType::StaticHeatConduction, ModelDimensionality::ThreeD, { 1 }, {} ) );
        tField->set_solver( SolverType::MUMPS );
        if ( tField->block_exists( 1 ) ) tField->block( 1 )->set_material( "copper" );
        tField->initialize();

        ASSERT_TRUE( tField->block_exists( 1 ) );
        fem::Calculator * tCalc = tField->block( 1 )->calculator();
        const Vector< real > & w = tCalc->integration()->weights();
        uint tNumQuadratic = 0 ;
        for ( fem::Element * tElement : tField->block( 1 )->elements() )
        {
            tCalc->link( tElement );
            real tVolume = 0.0 ;
            for ( uint k=0; k<w.length(); ++k ) tVolume += w( k ) * tCalc->dV( k );

            // Simpson's rule is exact for this cross section; the 1e-12 tolerance allows for rounding.
            mesh::Element * tPrism = tElement->element();
            const real tMiddle = section( tPrism, 0.5 );
            const real tExact  = gThickness / 6.0 * ( section( tPrism, 0.0 ) + 4.0 * tMiddle + section( tPrism, 1.0 ) );
            EXPECT_NEAR( tVolume, tExact, 1e-12 ) << "element " << tElement->id();
            if ( tExact - gThickness * tMiddle > 1e-6 ) ++tNumQuadratic ;
        }
        EXPECT_EQ( tNumQuadratic > 0, aTwist > 0.0 );
    }
}

TEST( DistributedCurvedFlag, TwistedLayerElementsAreFlaggedOnEveryRank ) { expect_flags_and_volumes( gTwist ); }
TEST( DistributedCurvedFlag, StraightLayerElementsAreFlaggedOnNoRank ) { expect_flags_and_volumes( 0.0 ); }
