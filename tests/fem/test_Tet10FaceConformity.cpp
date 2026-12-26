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
 * Two TET10 with a common face: the second-order Nedelec functions have the same
 * tangential trace and the same normal curl from both sides ( Monk 2003, Ch. 5 ).
 */

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <map>
#include <utility>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Matrix.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_Edge.hpp"
#include "cl_Face.hpp"
#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_FEM_DofManagerBase.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_Element.hpp"
#include "nedelec/cl_EF_TET10.hpp"

using namespace belfem;

namespace
{
    // EXODUS edges
    const uint gEdge[ 6 ][ 2 ] = { { 0, 1 }, { 1, 2 }, { 2, 0 }, { 0, 3 }, { 1, 3 }, { 2, 3 } };

    // facets, outward
    const uint gFacet[ 4 ][ 3 ] = { { 0, 1, 3 }, { 1, 2, 3 }, { 0, 3, 2 }, { 0, 2, 1 } };

    // corner that is not on the facet
    const uint gApex[ 4 ] = { 2, 0, 1, 3 };

    // parameter that belongs to corners 0, 1, 2; corner 3 has 1 - xi - eta - zeta
    const uint gParam[ 3 ] = { 0, 2, 1 };

    // element 0 owns the face; mesh nodes 0 to 2 follow its order, 3 and 4 are the apices
    class TwoTets
    {
        Mesh                  * mMesh ;
        fem::KernelParameters * mParams ;
        fem::Kernel           * mKernel ;
        fem::DofManagerBase   * mDofBase ;
        fem::Block            * mBlock ;
        Cell< mesh::Edge * > mEdges ;
        Cell< mesh::Face * > mFaces ;

    public:

        fem::Element * mElement[ 2 ];
        uint           mFacet[ 2 ];
        uint           mCorner[ 2 ][ 4 ];   // mesh corner of each local corner
        mesh::Face   * mShared ;

        TwoTets( const uint aOwnerFacet, const uint aFacet, const uint aOrientation, const bool aCurved )
        {
            const real tX[ 5 ][ 3 ] = { { 0.1, 0.0, 0.2 }, { 1.2, 0.1, 0.0 }, { 0.3, 1.1, 0.1 },
                                        { 0.4, 0.5, -0.9 }, { 0.7, 0.3, 1.3 } };

            mFacet[ 0 ] = aOwnerFacet ;
            mFacet[ 1 ] = aFacet ;
            mCorner[ 0 ][ gApex[ aOwnerFacet ] ] = 3 ;
            mCorner[ 1 ][ gApex[ aFacet ] ]      = 4 ;
            for ( uint j = 0; j < 3; ++j )
            {
                mCorner[ 0 ][ gFacet[ aOwnerFacet ][ j ] ] = j ;
                // the neighbour walks the face backwards from the owner's corner aOrientation - 1
                mCorner[ 1 ][ gFacet[ aFacet ][ j ] ] = ( aOrientation + 2 - j ) % 3 ;
            }

            mMesh = new Mesh( 3, 0, false );
            Cell< mesh::Node * > & tNodes = mMesh->nodes();
            for ( uint k = 0; k < 5; ++k )
            {
                tNodes.push( new mesh::Node( k + 1, tX[ k ][ 0 ], tX[ k ][ 1 ], tX[ k ][ 2 ] ) );
            }

            std::map< std::pair< uint, uint >, mesh::Node * > tMid ;
            mesh::ElementFactory tFactory ;
            mesh::Block * tBlock = new mesh::Block( 1, 2 );
            for ( uint e = 0; e < 2; ++e )
            {
                mesh::Element * tElement = tFactory.create_element( ElementType::TET10, e + 1 );
                for ( uint k = 0; k < 4; ++k )
                {
                    tElement->insert_node( tNodes( mCorner[ e ][ k ] ), k );
                }
                for ( uint k = 0; k < 6; ++k )
                {
                    const uint a = std::min( mCorner[ e ][ gEdge[ k ][ 0 ] ], mCorner[ e ][ gEdge[ k ][ 1 ] ] );
                    const uint b = std::max( mCorner[ e ][ gEdge[ k ][ 0 ] ], mCorner[ e ][ gEdge[ k ][ 1 ] ] );
                    mesh::Node * & tNode = tMid[ { a, b } ];
                    if ( tNode == nullptr )
                    {
                        const real h = aCurved ? 0.05 : 0.0 ;
                        tNode = new mesh::Node( tNodes.size() + 1,
                                0.5 * ( tX[ a ][ 0 ] + tX[ b ][ 0 ] ) + h * std::cos( 1.0 + a + 3.0 * b ),
                                0.5 * ( tX[ a ][ 1 ] + tX[ b ][ 1 ] ) + h * std::sin( 2.0 * a + b ),
                                0.5 * ( tX[ a ][ 2 ] + tX[ b ][ 2 ] ) + h * std::cos( 2.0 + a - b ) );
                        tNodes.push( tNode );
                    }
                    tElement->insert_node( tNode, 4 + k );
                }
                tElement->set_block_id( 1 );
                mMesh->elements().push( tElement );
                tBlock->insert_element( tElement );
            }
            mMesh->blocks().push( tBlock );
            mMesh->finalize();
            for ( mesh::Element * tElement : mMesh->elements() )
            {
                if ( aCurved ) tElement->set_curved_flag(); else tElement->unset_curved_flag();
            }

            mParams  = new fem::KernelParameters( mMesh );
            mKernel  = new fem::Kernel( mParams );
            mDofBase = new fem::DofManagerBase( DofManagerType::UNDEFINED, mKernel );
            mBlock   = new fem::Block( mDofBase, ElementType::TET10 );

            // edges run from the smaller to the larger mesh corner, so both signs occur
            std::map< std::pair< uint, uint >, mesh::Edge * > tEdges ;
            for ( uint e = 0; e < 2; ++e )
            {
                mesh::Element * tElement = mMesh->elements()( e );
                tElement->allocate_edge_container();
                for ( uint k = 0; k < 6; ++k )
                {
                    const uint a = std::min( mCorner[ e ][ gEdge[ k ][ 0 ] ], mCorner[ e ][ gEdge[ k ][ 1 ] ] );
                    const uint b = std::max( mCorner[ e ][ gEdge[ k ][ 0 ] ], mCorner[ e ][ gEdge[ k ][ 1 ] ] );
                    mesh::Edge * & tEdge = tEdges[ { a, b } ];
                    if ( tEdge == nullptr )
                    {
                        tEdge = new mesh::Edge();
                        tEdge->set_id( tEdges.size() );
                        tEdge->allocate_node_container( 3 );
                        tEdge->insert_node( tNodes( a ), 0 );
                        tEdge->insert_node( tNodes( b ), 1 );
                        tEdge->insert_node( tMid[ { a, b } ], 2 );
                        mEdges.push( tEdge );
                    }
                    tElement->insert_edge( tEdge, k );
                }
            }

            mesh::Element * tOwner     = mMesh->elements()( 0 );
            mesh::Element * tNeighbour = mMesh->elements()( 1 );
            mShared = new mesh::Face( tOwner, aOwnerFacet, tNeighbour, aFacet );
            mFaces.push( mShared );
            mShared->set_id( 1 );
            for ( uint e = 0; e < 2; ++e )
            {
                mesh::Element * tElement = mMesh->elements()( e );
                tElement->allocate_face_container();
                for ( uint f = 0; f < 4; ++f )
                {
                    mesh::Face * tFace = mShared ;
                    if ( f != mFacet[ e ] )
                    {
                        tFace = new mesh::Face( tElement, f, nullptr, BELFEM_UINT_MAX, 0 );
                        mFaces.push( tFace );
                        tFace->set_id( mFaces.size() );
                    }
                    tElement->insert_face( tFace, f );
                }
                mElement[ e ] = new fem::Element( mBlock, tElement );
            }
        }

        ~TwoTets()
        {
            delete mElement[ 0 ];
            delete mElement[ 1 ];
            for ( mesh::Face * tFace : mFaces ) delete tFace ;
            for ( mesh::Edge * tEdge : mEdges ) delete tEdge ;
            delete mBlock ;
            delete mDofBase ;
            delete mKernel ;
            delete mParams ;
            delete mMesh ;
        }

        //! derivative of a quadratic nodal quantity at barycentrics aL in the direction aD
        template < typename F >
        real
        derivative( const uint aElement, const real * aL, const real * aD, F aValue ) const
        {
            const mesh::Element * tElement = mMesh->elements()( aElement );
            real aSum = 0.0 ;
            for ( uint k = 0; k < 4; ++k )
            {
                aSum += ( 4.0 * aL[ k ] - 1.0 ) * aD[ k ] * aValue( tElement->node( k ) );
            }
            for ( uint k = 0; k < 6; ++k )
            {
                const uint a = gEdge[ k ][ 0 ];
                const uint b = gEdge[ k ][ 1 ];
                aSum += 4.0 * ( aL[ a ] * aD[ b ] + aL[ b ] * aD[ a ] ) * aValue( tElement->node( 4 + k ) );
            }
            return aSum ;
        }

        void
        tangent( const uint aElement, const real * aL, const real * aD, real * aT ) const
        {
            for ( uint i = 0; i < 3; ++i )
            {
                aT[ i ] = this->derivative( aElement, aL, aD, [ i ]( const mesh::Node * n ) { return n->x( i ); } );
            }
        }

        //! local column of unknown aSlot of edge aEdge, as linked in fem::Element
        uint
        edge_column( const uint aElement, const uint aEdge, const uint aSlot ) const
        {
            real tS[ 6 ];
            mElement[ aElement ]->edge_directions( tS );
            return 2 * aEdge + ( tS[ aEdge ] > 0 ? aSlot : 1 - aSlot );
        }
    };

    const uint gNumFacePoints  = 3 ;
    const real gFacePoints[ 3 ][ 3 ] = { { 0.2, 0.3, 0.5 }, { 0.55, 0.15, 0.3 }, { 0.1, 0.7, 0.2 } };
    const real gFaceDirections[ 2 ][ 3 ] = { { 1.0, 0.0, -1.0 }, { 0.0, 1.0, -1.0 } };

    const real gInterior[ 4 ] = { 0.3, 0.2, 0.15, 0.35 };
    const real gStep = 1.0e-4 ;

    // column 0: interior point; 1 to 6: shifted by -/+ gStep in each parameter; then the face points
    Matrix< real >
    points( const TwoTets & aTets, const uint aElement )
    {
        Matrix< real > aXi( 3, 7 + gNumFacePoints, 0.0 );
        for ( uint k = 0; k < 3; ++k )
        {
            for ( uint c = 0; c < 7; ++c ) aXi( gParam[ k ], c ) = gInterior[ k ];
            for ( uint p = 0; p < gNumFacePoints; ++p )
            {
                const uint m = aTets.mCorner[ aElement ][ k ];
                aXi( gParam[ k ], 7 + p ) = m < 3 ? gFacePoints[ p ][ m ] : 0.0 ;
            }
        }
        for ( uint d = 0; d < 3; ++d )
        {
            aXi( d, 1 + 2 * d ) -= gStep ;
            aXi( d, 2 + 2 * d ) += gStep ;
        }
        return aXi ;
    }

    //! barycentrics of the element for values given at the corners of the face
    void
    to_element( const TwoTets & aTets, const uint aElement, const real * aFace, real * aL )
    {
        for ( uint k = 0; k < 4; ++k )
        {
            const uint m = aTets.mCorner[ aElement ][ k ];
            aL[ k ] = m < 3 ? aFace[ m ] : 0.0 ;
        }
    }

    template < typename F >
    void
    for_all_pairs( F aCheck )
    {
        for ( const bool tCurved : { false, true } )
        {
            for ( uint tOwner = 0; tOwner < 4; ++tOwner )
            {
                for ( uint f = 0; f < 4; ++f )
                {
                    for ( uint r = 1; r < 4; ++r )
                    {
                        SCOPED_TRACE( testing::Message() << "owner facet " << tOwner << ", neighbour facet " << f
                                << ", orientation " << r << ( tCurved ? ", curved" : ", straight" ) );
                        TwoTets tTets( tOwner, f, r, tCurved );
                        ASSERT_EQ( tTets.mShared->orientation_on_slave(), r );
                        aCheck( tTets, tCurved );
                    }
                }
            }
        }
    }

//------------------------------------------------------------------------------

    // both elements against F_a = 8 ( 2bc da - ac db - ab dc ) and its curl on the face
    void
    check_face_functions( const TwoTets & aTets )
    {
        for ( uint e = 0; e < 2; ++e )
        {
            fem::EF_TET10 tEF ;
            tEF.precompute( points( aTets, e ) );
            tEF.link( aTets.mElement[ e ] );

            for ( uint p = 0; p < gNumFacePoints; ++p )
            {
                const real * m = gFacePoints[ p ];
                real tL[ 4 ], tD[ 4 ], tT[ 2 ][ 3 ];
                to_element( aTets, e, m, tL );
                for ( uint d = 0; d < 2; ++d )
                {
                    to_element( aTets, e, gFaceDirections[ d ], tD );
                    aTets.tangent( e, tL, tD, tT[ d ] );
                }

                for ( uint j = 0; j < 2; ++j )
                {
                    const uint b = ( j + 1 ) % 3 ;
                    const uint c = ( j + 2 ) % 3 ;
                    const uint tCol = 12 + 2 * aTets.mFacet[ e ] + j ;

                    const Matrix< real > & tE = tEF.E( 7 + p );
                    for ( uint d = 0; d < 2; ++d )
                    {
                        const real * g = gFaceDirections[ d ];
                        const real tExpect = 8.0 * ( 2.0 * m[ b ] * m[ c ] * g[ j ]
                                - m[ j ] * m[ c ] * g[ b ] - m[ j ] * m[ b ] * g[ c ] );
                        EXPECT_NEAR( tE( 0, tCol ) * tT[ d ][ 0 ] + tE( 1, tCol ) * tT[ d ][ 1 ]
                                   + tE( 2, tCol ) * tT[ d ][ 2 ], tExpect, 1e-11 )
                            << "trace, element " << e << " function " << j << " direction " << d ;
                    }

                    // curl F_a = -24 ( c da ^ db + b da ^ dc )
                    auto tWedge = []( const uint x, const uint y )
                    {
                        return gFaceDirections[ 0 ][ x ] * gFaceDirections[ 1 ][ y ]
                             - gFaceDirections[ 0 ][ y ] * gFaceDirections[ 1 ][ x ];
                    };
                    const real tNormal[ 3 ] = {
                        tT[ 0 ][ 1 ] * tT[ 1 ][ 2 ] - tT[ 0 ][ 2 ] * tT[ 1 ][ 1 ],
                        tT[ 0 ][ 2 ] * tT[ 1 ][ 0 ] - tT[ 0 ][ 0 ] * tT[ 1 ][ 2 ],
                        tT[ 0 ][ 0 ] * tT[ 1 ][ 1 ] - tT[ 0 ][ 1 ] * tT[ 1 ][ 0 ] };
                    const Matrix< real > & tC = tEF.C( 7 + p );
                    EXPECT_NEAR( tC( 0, tCol ) * tNormal[ 0 ] + tC( 1, tCol ) * tNormal[ 1 ]
                               + tC( 2, tCol ) * tNormal[ 2 ],
                               -24.0 * ( m[ c ] * tWedge( j, b ) + m[ b ] * tWedge( j, c ) ), 1e-10 )
                        << "normal curl, element " << e << " function " << j ;
                }
            }
        }
    }

    void
    check_edge_functions( const TwoTets & aTets )
    {
        fem::EF_TET10 tEF[ 2 ];
        for ( uint e = 0; e < 2; ++e )
        {
            tEF[ e ].precompute( points( aTets, e ) );
            tEF[ e ].link( aTets.mElement[ e ] );
        }
        uint tCount = 0 ;
        for ( uint k = 0; k < 6; ++k )
        {
            for ( uint l = 0; l < 6; ++l )
            {
                if ( aTets.mElement[ 0 ]->element()->edge( k ) != aTets.mElement[ 1 ]->element()->edge( l ) ) continue ;
                ++tCount ;
                for ( uint p = 0; p < gNumFacePoints; ++p )
                {
                    real tL[ 4 ], tD[ 4 ], tT[ 2 ][ 3 ];
                    to_element( aTets, 0, gFacePoints[ p ], tL );
                    for ( uint d = 0; d < 2; ++d )
                    {
                        to_element( aTets, 0, gFaceDirections[ d ], tD );
                        aTets.tangent( 0, tL, tD, tT[ d ] );
                    }
                    for ( uint s = 0; s < 2; ++s )
                    {
                        const uint i = aTets.edge_column( 0, k, s );
                        const uint j = aTets.edge_column( 1, l, s );
                        const Matrix< real > & tE0 = tEF[ 0 ].E( 7 + p );
                        const Matrix< real > & tE1 = tEF[ 1 ].E( 7 + p );
                        const Matrix< real > & tC0 = tEF[ 0 ].C( 7 + p );
                        const Matrix< real > & tC1 = tEF[ 1 ].C( 7 + p );
                        real tJump[ 3 ] = { 0.0, 0.0, 0.0 };
                        for ( uint c = 0; c < 3; ++c )
                        {
                            const uint a = ( c + 1 ) % 3 ;
                            const uint b = ( c + 2 ) % 3 ;
                            tJump[ 0 ] += ( tE0( c, i ) - tE1( c, j ) ) * tT[ 0 ][ c ];
                            tJump[ 1 ] += ( tE0( c, i ) - tE1( c, j ) ) * tT[ 1 ][ c ];
                            tJump[ 2 ] += ( tC0( c, i ) - tC1( c, j ) )
                                    * ( tT[ 0 ][ a ] * tT[ 1 ][ b ] - tT[ 0 ][ b ] * tT[ 1 ][ a ] );
                        }
                        for ( const real x : tJump ) EXPECT_NEAR( x, 0.0, 1e-10 ) << "edge " << k << " unknown " << s ;
                    }
                }
            }
        }
        EXPECT_EQ( tCount, 3u );
    }

    /*
     * Unknowns of edge a -> b for the nodal functions of a, b, mid node:
     * ( -5, -1 ) / 6, ( 1, 5 ) / 6, ( 4, -4 ) / 6
     */
    void
    check_gradient( const TwoTets & aTets )
    {
        auto tU = []( const mesh::Node * n )
        {
            return 0.3 + n->x() * ( 1.0 - 0.7 * n->y() ) + 2.0 * n->y() * n->y()
                 - n->z() * ( 0.4 + 1.3 * n->x() - 0.6 * n->z() );
        };

        for ( uint e = 0; e < 2; ++e )
        {
            const mesh::Element * tElement = aTets.mElement[ e ]->element();
            real tQ[ 20 ];
            for ( uint k = 0; k < 6; ++k )
            {
                const mesh::Edge * tEdge = tElement->edge( k );
                const real a = tU( tEdge->node( 0 ) );
                const real b = tU( tEdge->node( 1 ) );
                const real m = tU( tEdge->node( 2 ) );
                tQ[ aTets.edge_column( e, k, 0 ) ] = ( -5.0 * a + b + 4.0 * m ) / 6.0 ;
                tQ[ aTets.edge_column( e, k, 1 ) ] = ( -a + 5.0 * b - 4.0 * m ) / 6.0 ;
            }
            for ( uint f = 0; f < 4; ++f )
            {
                const mesh::Face * tFace = tElement->face( f );
                real u[ 6 ];
                for ( uint i = 0; i < 6; ++i ) u[ i ] = tU( tFace->node( i ) );
                tQ[ 12 + 2 * f ] = ( u[ 0 ] - u[ 2 ] + 4.0 * ( u[ 3 ] - u[ 4 ] ) ) / 6.0 ;
                tQ[ 13 + 2 * f ] = ( u[ 1 ] - u[ 2 ] + 4.0 * ( u[ 3 ] - u[ 5 ] ) ) / 6.0 ;
            }

            fem::EF_TET10 tEF ;
            tEF.precompute( points( aTets, e ) );
            tEF.link( aTets.mElement[ e ] );
            const Matrix< real > & tE = tEF.E( 0 );

            for ( uint d = 0; d < 3; ++d )
            {
                real tD[ 4 ] = { 0.0, 0.0, 0.0, -1.0 };
                tD[ d ] = 1.0 ;
                real tT[ 3 ];
                aTets.tangent( e, gInterior, tD, tT );
                real tSum = 0.0 ;
                for ( uint k = 0; k < 20; ++k )
                {
                    tSum += tQ[ k ] * ( tE( 0, k ) * tT[ 0 ] + tE( 1, k ) * tT[ 1 ] + tE( 2, k ) * tT[ 2 ] );
                }
                EXPECT_NEAR( tSum, aTets.derivative( e, gInterior, tD, tU ), 1e-11 )
                    << "element " << e << " direction " << d ;
            }

            for ( uint i = 0; i < 3; ++i )
            {
                real tCurl = 0.0 ;
                for ( uint k = 0; k < 20; ++k ) tCurl += tEF.C( 0 )( i, k ) * tQ[ k ];
                EXPECT_NEAR( tCurl, 0.0, 1e-10 ) << "curl, element " << e ;
            }
        }
    }

    // G against central differences of E, and C against G, on the neighbour
    void
    check_derivatives( const TwoTets & aTets, const bool aCurved )
    {
        fem::EF_TET10 tEF ;
        tEF.precompute( points( aTets, 1 ) );
        tEF.link( aTets.mElement[ 1 ] );

        const Matrix< real > tG( tEF.G( 0 ) );
        const Matrix< real > tC( tEF.C( 0 ) );

        // exact for the polynomials of the straight element, O( h^2 ) on the curved one
        const real tTol = aCurved ? 1e-6 : 1e-8 ;

        for ( uint d = 0; d < 3; ++d )
        {
            real tD[ 4 ] = { 0.0, 0.0, 0.0, -1.0 };
            for ( uint k = 0; k < 3; ++k ) if ( gParam[ k ] == d ) tD[ k ] = 1.0 ;
            real tT[ 3 ];
            aTets.tangent( 1, gInterior, tD, tT );

            const Matrix< real > tMinus( tEF.E( 1 + 2 * d ) );
            const Matrix< real > tPlus( tEF.E( 2 + 2 * d ) );
            for ( uint k = 12; k < 20; ++k )
            {
                for ( uint c = 0; c < 3; ++c )
                {
                    EXPECT_NEAR( tG( 3 * c, k ) * tT[ 0 ] + tG( 1 + 3 * c, k ) * tT[ 1 ] + tG( 2 + 3 * c, k ) * tT[ 2 ],
                                 ( tPlus( c, k ) - tMinus( c, k ) ) / ( 2.0 * gStep ), tTol )
                        << "direction " << d << " function " << k << " component " << c ;
                }
            }
        }
        for ( uint k = 12; k < 20; ++k )
        {
            EXPECT_NEAR( tC( 0, k ), tG( 7, k ) - tG( 5, k ), 1e-10 );
            EXPECT_NEAR( tC( 1, k ), tG( 2, k ) - tG( 6, k ), 1e-10 );
            EXPECT_NEAR( tC( 2, k ), tG( 3, k ) - tG( 1, k ), 1e-10 );
        }
    }
}

TEST( Tet10FaceConformity, FaceFunctionsAgreeFromBothSides )
{
    for_all_pairs( []( TwoTets & aTets, const bool ) { check_face_functions( aTets ); } );
}

TEST( Tet10FaceConformity, EdgeFunctionsAgreeFromBothSides )
{
    for_all_pairs( []( TwoTets & aTets, const bool ) { check_edge_functions( aTets ); } );
}

TEST( Tet10FaceConformity, OneSetOfUnknownsReproducesAGradient )
{
    for_all_pairs( []( TwoTets & aTets, const bool ) { check_gradient( aTets ); } );
}

TEST( Tet10FaceConformity, DerivativesOfTheNeighbour )
{
    for_all_pairs( []( TwoTets & aTets, const bool aCurved ) { check_derivatives( aTets, aCurved ); } );
}

// a partition can hold the neighbour of a face without its owner
TEST( Tet10FaceConformity, AFaceWithoutOwnerKeepsItsOrientation )
{
    for ( uint r = 1; r < 4; ++r )
    {
        TwoTets tTets( 0, 1, r, false );
        fem::EF_TET10 tEF ;
        tEF.precompute( points( tTets, 1 ) );
        tEF.link( tTets.mElement[ 1 ] );
        const Matrix< real > tExpect( tEF.E( 7 ) );

        // a value left over from the last link() must not pass
        TwoTets tOther( 0, 1, r % 3 + 1, false );
        tEF.link( tOther.mElement[ 1 ] );

        tTets.mShared->set_master( nullptr, BELFEM_UINT_MAX );
        tEF.link( tTets.mElement[ 1 ] );
        const Matrix< real > & tE = tEF.E( 7 );
        for ( uint k = 0; k < 20; ++k )
        {
            for ( uint i = 0; i < 3; ++i ) EXPECT_EQ( tE( i, k ), tExpect( i, k ) );
        }
    }
}
