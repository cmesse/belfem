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
#include <limits>
#include <memory>
#include <string>

#include "typedefs.hpp"
#include "cl_Block.hpp"
#include "cl_Cell.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_Facet.hpp"
#include "cl_IF_InterpolationFunctionFactory.hpp"
#include "cl_Matrix.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_SideSet.hpp"
#include "meshtools.hpp"

using namespace belfem;

namespace
{
    struct Placement
    {
        real mSmallestEdge ;
        real mLargestEdge ;
        real mDistanceFromOrigin ;
    };

    const Placement gPlacements[ 4 ] = { { 1.0, 1.0, 0.0 }, { 1e-6, 1e-6, 0.0 }, { 1e-6, 1e-3, 0.0 }, { 1e-6, 1e-6, 0.1 } };

    class SingleElement
    {
        Mesh            mMesh ;
        mesh::Element * mElement ;

    public:

        // aTwist moves the top face against the bottom face, so that the sides are not plane
        SingleElement( const ElementType aType, const uint aDimension, const Placement & aPlace, const real aTwist = 0.0 ) :
            mMesh( aDimension, 0, true )
        {
            fem::InterpolationFunctionFactory tFunctions ;
            std::unique_ptr< fem::InterpolationFunction > tFunction( tFunctions.create_lagrange_function( aType ) );
            Matrix< real > tXi ;
            tFunction->param_coords( tXi );

            mesh::ElementFactory tFactory ;
            mElement = tFactory.create_element( aType, 1 );
            for ( uint k=0; k<mElement->number_of_nodes(); ++k )
            {
                const real u = tXi( 0, k ), v = tXi( 1, k ), w = tXi.n_rows() > 2 ? tXi( 2, k ) : 0.0 ;
                const real o = aPlace.mDistanceFromOrigin ;
                const real a = aPlace.mLargestEdge, b = aPlace.mSmallestEdge ;
                const bool tIsSurface = aDimension == 3 && tXi.n_rows() == 2 ;
                const real x = a * ( u + ( tIsSurface ? 0.0 : 0.2 * v ) );
                const real y = b * ( v + ( tIsSurface ? 0.0 : 0.3 * w + aTwist * u * w ) );
                const real z = aDimension == 2 ? 0.0 : a * ( tIsSurface ? 0.5 * u + aTwist * u * v : w );
                mMesh.nodes().push( new mesh::Node( k + 1, o + x, o + y, aDimension == 2 ? 0.0 : o + z ) );
                mElement->insert_node( mMesh.nodes()( k ), k );
            }
            mesh::Block * tBlock = new mesh::Block( 1, 1 );
            mElement->set_block_id( 1 );
            tBlock->insert_element( mElement );
            mMesh.blocks().push( tBlock );
        }

        Mesh &
        mesh()
        {
            return mMesh ;
        }

        mesh::Element *
        element()
        {
            return mElement ;
        }

        bool
        is_curved()
        {
            mMesh.flag_curved_elements();
            return mElement->is_curved();
        }
    };

    void
    expect_flag( const ElementType aType, const uint aDimension )
    {
        for ( const Placement & tPlace : gPlacements )
        {
            SCOPED_TRACE( to_string( aType ) + " " + std::to_string( aDimension ) + "D, edges " + std::to_string( 1e6 * tPlace.mSmallestEdge )
                + " and " + std::to_string( 1e6 * tPlace.mLargestEdge ) + " um, at " + std::to_string( tPlace.mDistanceFromOrigin ) + " m" );

            SingleElement tStraight( aType, aDimension, tPlace );
            EXPECT_TRUE( tStraight.element()->is_curved() );
            EXPECT_FALSE( tStraight.is_curved() );

            real tDistance = 0.0 ;
            for ( uint k=0; k<tStraight.element()->number_of_nodes(); ++k )
            {
                for ( uint d=0; d<3; ++d ) tDistance = std::max( tDistance, std::abs( tStraight.element()->node( k )->x( d ) ) );
            }

            // far above rounding, far below any deviation that matters
            const real tBend = 100.0 * std::numeric_limits< real >::epsilon() * tDistance ;
            for ( uint k=mesh::number_of_corner_nodes( aType ); k<tStraight.element()->number_of_nodes(); ++k )
            {
                mesh::Node * tNode = tStraight.element()->node( k );
                const real x[ 3 ] = { tNode->x(), tNode->y(), tNode->z() };
                for ( uint d=0; d<aDimension; ++d )
                {
                    tNode->set_coords( x[ 0 ] + ( d == 0 ? tBend : 0.0 ), x[ 1 ] + ( d == 1 ? tBend : 0.0 ), x[ 2 ] + ( d == 2 ? tBend : 0.0 ) );
                    EXPECT_TRUE( tStraight.is_curved() ) << "node " << k << ", direction " << d ;
                    tNode->set_coords( x[ 0 ], x[ 1 ], x[ 2 ] );
                    EXPECT_FALSE( tStraight.is_curved() ) << "node " << k << ", direction " << d ;
                }
            }
        }
    }

    void
    expect_flag_if_twisted( const ElementType aType )
    {
        for ( const Placement & tPlace : gPlacements )
        {
            SingleElement tTwisted( aType, 3, tPlace, 1e-3 );
            EXPECT_TRUE( tTwisted.is_curved() ) << to_string( aType );
        }
    }
}

TEST( CurvedElementChecker, StraightSecondOrderElementsLoseTheFlag )
{
    for ( const ElementType tType : { ElementType::TRI6, ElementType::QUAD8, ElementType::QUAD9 } )
    {
        expect_flag( tType, 2 );
        expect_flag( tType, 3 );
    }
    for ( const ElementType tType : { ElementType::TET10, ElementType::PENTA15, ElementType::PENTA18, ElementType::HEX20, ElementType::HEX27 } )
    {
        expect_flag( tType, 3 );
    }
}

TEST( CurvedElementChecker, TwistedFacesKeepTheFlag )
{
    for ( const ElementType tType : { ElementType::QUAD8, ElementType::QUAD9, ElementType::PENTA15, ElementType::PENTA18,
                                      ElementType::HEX20, ElementType::HEX27 } )
    {
        expect_flag_if_twisted( tType );
    }
}

TEST( CurvedElementChecker, FirstOrderElementsKeepTheirFlag )
{
    SingleElement tHex( ElementType::HEX8, 3, gPlacements[ 0 ] );
    EXPECT_FALSE( tHex.is_curved() );
    tHex.element()->set_curved_flag();
    EXPECT_TRUE( tHex.is_curved() );
}

TEST( CurvedElementChecker, BentElementFarFromTheOriginKeepsTheFlag )
{
    // All coordinates are exact; the area deviates by 0.13 %.
    SingleElement tTri( ElementType::TRI6, 2, gPlacements[ 0 ] );
    const real X = std::ldexp( 1.0, 20 ), L = std::ldexp( 1.0, -10 ), h = std::ldexp( 1.0, -20 );
    const real x[ 6 ][ 2 ] = { { X, 0.0 }, { X + L, 0.0 }, { X, h }, { X + 0.5 * L, std::ldexp( 1.0, -30 ) },
                               { X + 0.5 * L, 0.5 * h }, { X, 0.5 * h } };
    for ( uint k=0; k<6; ++k ) tTri.element()->node( k )->set_coords( x[ k ][ 0 ], x[ k ][ 1 ], 0.0 );
    EXPECT_TRUE( tTri.is_curved() );
}

TEST( CurvedElementChecker, BendHiddenByRoundingKeepsTheFlag )
{
    // Each midpoint is off, but the residual in check_midpoint rounds to zero; the first element needs the sum for that.
    const real X = std::ldexp( 1.0, 19 ), q = std::ldexp( 1.0, -33 );
    const real h = std::ldexp( 1.0, -38 ), d = std::ldexp( 1.0, -55 );
    const real x[ 2 ][ 6 ][ 2 ] = {
        { { X, 0.0 }, { X + 65537.0 * q, 0.0 }, { X + 2.0 * q, 65536.0 * q },
          { X + 32768.0 * q, 0.0 }, { X + 32770.0 * q, 32768.0 * q }, { X + q, 32768.0 * q } },
        { { -1.0, -1.0 }, { 1.0, 1.0 }, { 0.0, h }, { 0.0, d }, { 0.5, 0.5 * ( 1.0 + h ) }, { -0.5, 0.5 * ( h - 1.0 ) } } };
    for ( uint e=0; e<2; ++e )
    {
        SingleElement tTri( ElementType::TRI6, 2, gPlacements[ 0 ] );
        for ( uint k=0; k<6; ++k ) tTri.element()->node( k )->set_coords( x[ e ][ k ][ 0 ], x[ e ][ k ][ 1 ], 0.0 );
        EXPECT_TRUE( tTri.is_curved() ) << "element " << e ;
    }
}

TEST( CurvedElementChecker, NarrowEndSetsTheTolerance )
{
    // The upper edge is 1e-8 m; either its midpoint or corner 2 is displaced, by less than the allowance for rounding.
    const real tShift = std::ldexp( 1.0, -50 );
    for ( const bool tMoveCorner : { false, true } )
    {
        SingleElement tQuad( ElementType::QUAD8, 3, gPlacements[ 0 ] );
        real x[ 8 ][ 3 ] = { { 0.0, 0.0, 0.0 }, { 1.0, 0.0, 0.0 }, { 1e-8, 1.0, tMoveCorner ? tShift : 0.0 }, { 0.0, 1.0, 0.0 } };
        for ( uint k=0; k<4; ++k )
        {
            for ( uint d=0; d<3; ++d ) x[ k + 4 ][ d ] = 0.5 * ( x[ k ][ d ] + x[ ( k + 1 ) % 4 ][ d ] );
        }
        if ( ! tMoveCorner ) x[ 6 ][ 1 ] += tShift ;
        for ( uint k=0; k<8; ++k ) tQuad.element()->node( k )->set_coords( x[ k ][ 0 ], x[ k ][ 1 ], x[ k ][ 2 ] );
        EXPECT_TRUE( tQuad.is_curved() );
    }
}

TEST( CurvedElementChecker, FacetsFollowTheirElement )
{
    SingleElement tTet( ElementType::TET10, 3, gPlacements[ 0 ] );
    mesh::ElementFactory tFactory ;
    mesh::Element * tTri = tFactory.create_element( ElementType::TRI6, 2 );
    Cell< mesh::Node * > tNodes ;
    tTet.element()->get_nodes_of_facet( 0, tNodes );
    for ( uint k=0; k<6; ++k ) tTri->insert_node( tNodes( k ), k );
    mesh::Facet * tFacet = new mesh::Facet( tTri );
    tFacet->set_master( tTet.element(), 0 );
    mesh::SideSet * tSideSet = new mesh::SideSet( 1, 1 );
    tSideSet->insert_facet( tFacet );
    tTet.mesh().sidesets().push( tSideSet );

    EXPECT_FALSE( tTet.is_curved() );
    EXPECT_FALSE( tFacet->is_curved() );

    mesh::Node * tNode = tTet.element()->node( 9 );
    tNode->set_coords( tNode->x() + 0.01, tNode->y(), tNode->z() );
    EXPECT_TRUE( tTet.is_curved() );
    EXPECT_TRUE( tFacet->is_curved() );
}
