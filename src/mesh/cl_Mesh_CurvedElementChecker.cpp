/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#include <algorithm>
#include <cmath>
#include <limits>

#include "commtools.hpp"
#include "cl_Element.hpp"
#include "cl_Face.hpp"
#include "cl_Mesh_CurvedElementChecker.hpp"
#include "assert.hpp"
#include "meshtools.hpp"

namespace belfem
{
    namespace mesh
    {
//------------------------------------------------------------------------------

        CurvedElementChecker::CurvedElementChecker(
                const uint aMeshDimension,
                Cell< Block * >   & aBlocks,
                Cell< SideSet * > & aSideSets ) :
                mCommRank( comm_rank() ),
                mMeshDimension( aMeshDimension ),
                mBlocks( aBlocks ),
                mSideSets( aSideSets )
        {
        }

//------------------------------------------------------------------------------

        index_t
        CurvedElementChecker::flag_curved_elements()
        {
            index_t aCount = 0 ;

            // loop over all blocks
            for( Block * tBlock : mBlocks )
            {
                // link the element function
                this->link_check_function( tBlock->element_type() );

                mIsSecondOrder = interpolation_order_numeric( tBlock->element_type() ) == 2 ;

                // get elements on block
                Cell< Element * > & tElements = tBlock->elements() ;

                // loop over all elements
                for( Element * tElement : tElements )
                {
                    if( mIsSecondOrder )
                    {
                        this->compute_tolerance( tElement );
                    }

                    // perform flagging
                    if( ( this->*mFunCheck )( tElement ) )
                    {
                        tElement->set_curved_flag() ;
                        ++aCount ;
                    }
                    else if( mIsSecondOrder )
                    {
                        tElement->unset_curved_flag() ;
                    }
                }
            }

            // loop over all sidesets and flag facets
            for( SideSet * tSideSet : mSideSets )
            {
                // get facets of sideset
                Cell< Facet * > & tFacets = tSideSet->facets() ;

                bool tMasterFlag ;
                bool tSlaveFlag ;

                // loop over all facets
                for( Facet * tFacet : tFacets )
                {
                    // check master
                    if( tFacet->has_master() )
                    {
                        tMasterFlag = tFacet->master()->is_curved() ;
                    }
                    else
                    {
                        tMasterFlag = false ;
                    }

                    // check slave
                    if ( tFacet->has_slave() )
                    {
                        tSlaveFlag = tFacet->slave()->is_curved() ;
                    }
                    else
                    {
                        tSlaveFlag = false ;
                    }

                    if( tMasterFlag || tSlaveFlag )
                    {
                        tFacet->element()->set_curved_flag() ;
                    }
                    else
                    {
                        tFacet->element()->unset_curved_flag() ;
                    }
                }
            }

            // return element counter
            return aCount ;
        }

//------------------------------------------------------------------------------

        void
        CurvedElementChecker::compute_tolerance( const Element * aElement )
        {
            // neighbors of the corners where the volume is measured; a simplex needs only one corner
            static const uint tTri[ 1 ][ 3 ]   = { { 1, 2, 0 } };
            static const uint tQuad[ 4 ][ 3 ]  = { { 1, 3, 0 }, { 2, 0, 1 }, { 3, 1, 2 }, { 0, 2, 3 } };
            static const uint tTet[ 1 ][ 3 ]   = { { 1, 2, 3 } };
            static const uint tPenta[ 6 ][ 3 ] = { { 1, 2, 3 }, { 2, 0, 4 }, { 0, 1, 5 }, { 5, 4, 0 }, { 3, 5, 1 }, { 4, 3, 2 } };
            static const uint tHex[ 8 ][ 3 ]   = { { 1, 3, 4 }, { 2, 0, 5 }, { 3, 1, 6 }, { 0, 2, 7 },
                                                   { 7, 5, 0 }, { 4, 6, 1 }, { 5, 7, 2 }, { 6, 4, 3 } };

            const uint ( * tNeighbors )[ 3 ] = nullptr ;
            uint tNumCorners = 0 ;
            bool tIsSurface = false ;
            switch( geometry_type( aElement->type() ) )
            {
                case GeometryType::TRI   : tNeighbors = tTri ;   tNumCorners = 1 ; tIsSurface = true ; break ;
                case GeometryType::QUAD  : tNeighbors = tQuad ;  tNumCorners = 4 ; tIsSurface = true ; break ;
                case GeometryType::TET   : tNeighbors = tTet ;   tNumCorners = 1 ; break ;
                case GeometryType::PENTA : tNeighbors = tPenta ; tNumCorners = 6 ; break ;
                case GeometryType::HEX   : tNeighbors = tHex ;   tNumCorners = 8 ; break ;
                default :
                {
                    BELFEM_ERROR( false, "No tolerance implemented for this element type" );
                }
            }

            real tSize2 = 0.0 ;
            real tDistance = 0.0 ;
            for( uint i=0; i<3; ++i )
            {
                real tMin = aElement->node( 0 )->x( i );
                real tMax = tMin ;
                for( uint k=1; k<number_of_corner_nodes( aElement->type() ); ++k )
                {
                    tMin = std::min( tMin, aElement->node( k )->x( i ) );
                    tMax = std::max( tMax, aElement->node( k )->x( i ) );
                }
                tSize2 += ( tMax - tMin ) * ( tMax - tMin );
                tDistance = std::max( tDistance, std::max( std::abs( tMin ), std::abs( tMax ) ) );
            }

            // smallest volume at a corner ( area for a surface element )
            real tMeasure = BELFEM_REAL_MAX ;
            for( uint c=0; c<tNumCorners; ++c )
            {
                real tEdge[ 3 ][ 3 ];
                for( uint e=0; e<3; ++e )
                {
                    for( uint i=0; i<3; ++i )
                    {
                        tEdge[ e ][ i ] = aElement->node( tNeighbors[ c ][ e ] )->x( i ) - aElement->node( c )->x( i );
                    }
                }
                const real tNx = tEdge[ 0 ][ 1 ] * tEdge[ 1 ][ 2 ] - tEdge[ 0 ][ 2 ] * tEdge[ 1 ][ 1 ];
                const real tNy = tEdge[ 0 ][ 2 ] * tEdge[ 1 ][ 0 ] - tEdge[ 0 ][ 0 ] * tEdge[ 1 ][ 2 ];
                const real tNz = tEdge[ 0 ][ 0 ] * tEdge[ 1 ][ 1 ] - tEdge[ 0 ][ 1 ] * tEdge[ 1 ][ 0 ];

                tMeasure = std::min( tMeasure, tIsSurface ?
                        std::sqrt( tNx * tNx + tNy * tNy + tNz * tNz ) :
                        std::abs( tNx * tEdge[ 2 ][ 0 ] + tNy * tEdge[ 2 ][ 1 ] + tNz * tEdge[ 2 ][ 2 ] ) );
            }

            const real tAltitude = tSize2 > 0.0 ? tMeasure / ( tIsSurface ? std::sqrt( tSize2 ) : tSize2 ) : 0.0 ;

            const real tRounding = std::numeric_limits< real >::epsilon() * tDistance ;
            const real tLimit    = 1e-9 * tAltitude ;

            // If rounding can hide a bend larger than tLimit, the negative tolerance keeps the element curved.
            mTolerance = tRounding > tLimit ? -1.0 : std::min( 8.0 * tRounding, tLimit );
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_plane() const
        {
            // the corners are in one plane if the two diagonals meet
            const real tAx = mX[ 2 ] - mX[ 0 ], tAy = mY[ 2 ] - mY[ 0 ], tAz = mZ[ 2 ] - mZ[ 0 ];
            const real tBx = mX[ 3 ] - mX[ 1 ], tBy = mY[ 3 ] - mY[ 1 ], tBz = mZ[ 3 ] - mZ[ 1 ];

            const real tNx = tAy * tBz - tAz * tBy ;
            const real tNy = tAz * tBx - tAx * tBz ;
            const real tNz = tAx * tBy - tAy * tBx ;

            return std::abs( ( mX[ 1 ] - mX[ 0 ] ) * tNx + ( mY[ 1 ] - mY[ 0 ] ) * tNy + ( mZ[ 1 ] - mZ[ 0 ] ) * tNz )
                   > mTolerance * std::sqrt( tNx * tNx + tNy * tNy + tNz * tNz );
        }

//------------------------------------------------------------------------------

        void
        CurvedElementChecker::link_check_function( const ElementType aElementType )
        {
            if( mMeshDimension == 2 )
            {
                switch( aElementType )
                {
                    // linear elements
                    case ElementType::LINE2 :
                    case ElementType::TRI3 :
                    case ElementType::QUAD4 :
                    case ElementType::QUAD4TS :
                    {
                        mFunCheck = & CurvedElementChecker::check_linear ;
                        break ;
                    }
                    case ElementType::TRI6 :
                    {
                        mFunCheck = & CurvedElementChecker::check_tri6_2d ;
                        break ;
                    }
                    case ElementType::QUAD8 :
                    {
                        mFunCheck = & CurvedElementChecker::check_quad8_2d ;
                        break ;
                    }
                    case ElementType::QUAD9 :
                    case ElementType::QUAD9TS :
                    {
                        mFunCheck = & CurvedElementChecker::check_quad9_2d ;
                        break ;
                    }
                    default :
                    {
                        BELFEM_ERROR( false, "No check function implemented for this element type" );
                    }
                }
            }
            else if ( mMeshDimension == 3 )
            {
                switch( aElementType )
                {
                    case ElementType::LINE2 :
                    case ElementType::TRI3 :
                    case ElementType::TET4 :
                    case ElementType::HEX8TS :
                    case ElementType::HEX8TB :
                    {
                        mFunCheck = & CurvedElementChecker::check_linear ;
                        break ;
                    }
                    case ElementType::TRI6 :
                    {
                        mFunCheck = & CurvedElementChecker::check_tri6 ;
                        break ;
                    }
                    case ElementType::QUAD4 :
                    case ElementType::QUAD4TS :
                    {
                        mFunCheck = & CurvedElementChecker::check_quad4 ;
                        break ;
                    }
                    case ElementType::QUAD8 :
                    {
                        mFunCheck = & CurvedElementChecker::check_quad8 ;
                        break ;
                    }
                    case ElementType::QUAD9 :
                    {
                        mFunCheck = & CurvedElementChecker::check_quad9 ;
                        break ;
                    }
                    case ElementType::TET10 :
                    {
                        mFunCheck = & CurvedElementChecker::check_tet10 ;
                        break ;
                    }
                    case ElementType::PENTA6 :
                    case ElementType::PENTA6TS :
                    {
                        mFunCheck = & CurvedElementChecker::check_penta6 ;
                        break ;
                    }
                    case ElementType::PENTA15 :
                    {
                        mFunCheck = & CurvedElementChecker::check_penta15 ;
                        break ;
                    }
                    case ElementType::PENTA18 :
                    case ElementType::PENTA18TS :
                    {
                        mFunCheck = & CurvedElementChecker::check_penta18 ;
                        break ;
                    }
                    case ElementType::HEX8 :
                    {
                        mFunCheck = & CurvedElementChecker::check_hex8 ;
                        break ;
                    }
                    case ElementType::HEX20 :
                    {
                        mFunCheck = & CurvedElementChecker::check_hex20 ;
                        break ;
                    }
                    case ElementType::HEX27 :
                    {
                        mFunCheck = & CurvedElementChecker::check_hex27 ;
                        break ;
                    }
                    case ElementType::HEX64 :
                    {
                        mFunCheck = & CurvedElementChecker::check_hex64 ;
                        break ;
                    }
                    default :
                    {
                        BELFEM_ERROR( false, "No check function implemented for this element type" );
                    }
                }
            }
            else
            {
                BELFEM_ERROR( false, "Invalid mesh dimension: %u", ( unsigned int ) mMeshDimension );
            }
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_tri6_2d( Element * aElement )
        {

            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 1 )->x(),
                                      aElement->node( 3 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 4 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->x(),
                                           aElement->node( 0 )->x(),
                                           aElement->node( 5 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                      aElement->node( 1 )->y(),
                                      aElement->node( 3 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 4 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->y(),
                                           aElement->node( 0 )->y(),
                                           aElement->node( 5 )->y() ) )
            {
                return true ;
            }

            return false ;

        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_quad8_2d( Element * aElement )
        {

            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 1 )->x(),
                                      aElement->node( 4 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 5 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->x(),
                                           aElement->node( 3 )->x(),
                                           aElement->node( 6 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->x(),
                                           aElement->node( 0 )->x(),
                                           aElement->node( 7 )->x()) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                      aElement->node( 1 )->y(),
                                      aElement->node( 4 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 5 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->y(),
                                           aElement->node( 3 )->y(),
                                           aElement->node( 6 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->y(),
                                           aElement->node( 0 )->y(),
                                           aElement->node( 7 )->y()) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_quad9_2d( Element * aElement )
        {
            if( this->check_quad8_2d( aElement ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                           aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 3 )->x(),
                                           aElement->node( 8 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                           aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 3 )->y(),
                                           aElement->node( 8 )->y() ) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_tri6( Element * aElement )
        {

            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 1 )->x(),
                                      aElement->node( 3 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 4 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->x(),
                                           aElement->node( 0 )->x(),
                                           aElement->node( 5 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                      aElement->node( 1 )->y(),
                                      aElement->node( 3 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 4 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->y(),
                                           aElement->node( 0 )->y(),
                                           aElement->node( 5 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                      aElement->node( 1 )->z(),
                                      aElement->node( 3 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->z(),
                                           aElement->node( 2 )->z(),
                                           aElement->node( 4 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->z(),
                                           aElement->node( 0 )->z(),
                                           aElement->node( 5 )->z() ) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_quad4( Element * aElement )
        {
            // Check whether corner 3 lies in the plane through corners 0, 1, and 2.

            mX[ 0 ] = aElement->node( 0 )->x();
            mX[ 1 ] = aElement->node( 1 )->x();
            mX[ 2 ] = aElement->node( 2 )->x();
            mX[ 3 ] = aElement->node( 3 )->x();

            mY[ 0 ] = aElement->node( 0 )->y();
            mY[ 1 ] = aElement->node( 1 )->y();
            mY[ 2 ] = aElement->node( 2 )->y();
            mY[ 3 ] = aElement->node( 3 )->y();

            mZ[ 0 ] = aElement->node( 0 )->z();
            mZ[ 1 ] = aElement->node( 1 )->z();
            mZ[ 2 ] = aElement->node( 2 )->z();
            mZ[ 3 ] = aElement->node( 3 )->z();

            if( mIsSecondOrder )
            {
                return this->check_plane();
            }

            // let  a = p1-p0 and b = p2-p0
            // then n = cross( a, b )

            // distance of plane to origin = x * n
            real td = mZ[0] * ( mX[1] * mY[2] - mX[2]*mY[1] )
                      + mZ[1] * ( mX[2] * mY[0] - mX[0] * mY[2] )
                      + mZ[2] * ( mX[0] * mY[1] - mX[1] * mY[0] );

            // expression for point 3
            real tf = mX[0] * ( mZ[3] * ( mY[1] - mY[2] ) + mY[3] * ( mZ[2] - mZ[1]  ) )
                    + mX[1] * ( mZ[3] * ( mY[2] - mY[0] ) + mY[3] *( mZ[0] - mZ[2]  ) )
                    + mX[2] * ( mZ[3] * ( mY[0] - mY[1] ) + mY[3] *( mZ[1] - mZ[0] ) )
                    + mX[3] * ( mY[0] * ( mZ[1] - mZ[2] ) + mY[1] *( mZ[2] - mZ[0] )
                                + mY[2]*( mZ[0] - mZ[1] ) );
            // check if point does not sit on plane
            return std::abs( td - tf ) > mTwoMeshEpsilon ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_quad4_face( Element * aElement, const uint aFaceIndex )
        {
            // Check whether corner 3 lies in the plane through corners 0, 1, and 2.

            aElement->get_corner_nodes_of_facet( aFaceIndex, mNodes );

            // check if point does not sit on plane
            return this->check_quad4_face_sub() ;
        }

        bool
        CurvedElementChecker::check_quad4_face_sub()
        {
            mX[ 0 ] = mNodes( 0 )->x();
            mX[ 1 ] = mNodes( 1 )->x();
            mX[ 2 ] = mNodes( 2 )->x();
            mX[ 3 ] = mNodes( 3 )->x();

            mY[ 0 ] = mNodes( 0 )->y();
            mY[ 1 ] = mNodes( 1 )->y();
            mY[ 2 ] = mNodes( 2 )->y();
            mY[ 3 ] = mNodes( 3 )->y();

            mZ[ 0 ] = mNodes( 0 )->z();
            mZ[ 1 ] = mNodes( 1 )->z();
            mZ[ 2 ] = mNodes( 2 )->z();
            mZ[ 3 ] = mNodes( 3 )->z();

            if( mIsSecondOrder )
            {
                return this->check_plane();
            }

            // let  a = p1-p0 and b = p2-p0
            // then n = cross( a, b )

            // distance of plane to origin = x * n
            real td = mZ[0] * ( mX[1] * mY[2] - mX[2]*mY[1] )
                      + mZ[1] * ( mX[2] * mY[0] - mX[0] * mY[2] )
                      + mZ[2] * ( mX[0] * mY[1] - mX[1] * mY[0] );

            // expression for point 3
            real tf = mX[0] * ( mZ[3] * ( mY[1] - mY[2] ) + mY[3] *( mZ[2] - mZ[1]  ) )
            + mX[1] * ( mZ[3] * ( mY[2] - mY[0] ) + mY[3] *( mZ[0] - mZ[2]  ) )
            + mX[2] * ( mZ[3] * ( mY[0] - mY[1] ) + mY[3] *( mZ[1] - mZ[0] ) )
            + mX[3] * ( mY[0] * ( mZ[1] - mZ[2] ) + mY[1] *( mZ[2] - mZ[0] )
                + mY[2]*( mZ[0] - mZ[1] ) );

            // check if point does not sit on plane
            return std::abs( td - tf ) > mTwoMeshEpsilon ;
        }
//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_quad8( Element * aElement )
        {
            if( this->check_quad4( aElement ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 1 )->x(),
                                      aElement->node( 4 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 5 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->x(),
                                           aElement->node( 3 )->x(),
                                           aElement->node( 6 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->x(),
                                           aElement->node( 0 )->x(),
                                           aElement->node( 7 )->x()) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                      aElement->node( 1 )->y(),
                                      aElement->node( 4 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 5 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->y(),
                                           aElement->node( 3 )->y(),
                                           aElement->node( 6 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->y(),
                                           aElement->node( 0 )->y(),
                                           aElement->node( 7 )->y()) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                      aElement->node( 1 )->z(),
                                      aElement->node( 4 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->z(),
                                           aElement->node( 2 )->z(),
                                           aElement->node( 5 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->z(),
                                           aElement->node( 3 )->z(),
                                           aElement->node( 6 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->z(),
                                           aElement->node( 0 )->z(),
                                           aElement->node( 7 )->z()) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_quad9( Element * aElement )
        {
            if( this->check_quad8( aElement ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                           aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 3 )->x(),
                                           aElement->node( 8 )->x() ) )
            {
                return true ;
            }
            else if( this->check_midpoint( aElement->node( 0 )->y(),
                                           aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 3 )->y(),
                                           aElement->node( 8 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                           aElement->node( 1 )->z(),
                                           aElement->node( 2 )->z(),
                                           aElement->node( 3 )->z(),
                                           aElement->node( 8 )->z() ) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_tet10( Element * aElement )
        {
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 1 )->x(),
                                      aElement->node( 4 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 2 )->x(),
                                      aElement->node( 6 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 3 )->x(),
                                      aElement->node( 7 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                      aElement->node( 2 )->x(),
                                      aElement->node( 5 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                      aElement->node( 3 )->x(),
                                      aElement->node( 8 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->x(),
                                      aElement->node( 3 )->x(),
                                      aElement->node( 9 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                      aElement->node( 1 )->y(),
                                      aElement->node( 4 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                      aElement->node( 2 )->y(),
                                      aElement->node( 6 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                      aElement->node( 3 )->y(),
                                      aElement->node( 7 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                      aElement->node( 2 )->y(),
                                      aElement->node( 5 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                      aElement->node( 3 )->y(),
                                      aElement->node( 8 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->y(),
                                      aElement->node( 3 )->y(),
                                      aElement->node( 9 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                      aElement->node( 1 )->z(),
                                      aElement->node( 4 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                      aElement->node( 2 )->z(),
                                      aElement->node( 6 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                      aElement->node( 3 )->z(),
                                      aElement->node( 7 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->z(),
                                      aElement->node( 2 )->z(),
                                      aElement->node( 5 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->z(),
                                      aElement->node( 3 )->z(),
                                      aElement->node( 8 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->z(),
                                      aElement->node( 3 )->z(),
                                      aElement->node( 9 )->z() ) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_penta6( Element * aElement )
        {
            // note: we need to do this manually since penta6 could be a TS element

            mNodes.set_size( 4, nullptr );

            // face 0
            mNodes( 0 ) = aElement->node( 0 );
            mNodes( 1 ) = aElement->node( 1 );
            mNodes( 2 ) = aElement->node( 4 );
            mNodes( 3 ) = aElement->node( 3 );

            if ( this->check_quad4_face_sub() )
            {
                return true ;
            }

            // face 1
            mNodes( 0 ) = aElement->node( 1 );
            mNodes( 1 ) = aElement->node( 2 );
            mNodes( 2 ) = aElement->node( 5 );
            mNodes( 3 ) = aElement->node( 4 );

            if ( this->check_quad4_face_sub() )
            {
                return true ;
            }

            // face 2
            mNodes( 0 ) = aElement->node( 2 );
            mNodes( 1 ) = aElement->node( 0 );
            mNodes( 2 ) = aElement->node( 3 );
            mNodes( 3 ) = aElement->node( 5 );

            if ( this->check_quad4_face_sub() )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_penta15( Element * aElement )
        {
            if( this->check_penta6( aElement ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                      aElement->node( 1 )->x(),
                                      aElement->node( 6 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 8 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                           aElement->node( 3 )->x(),
                                           aElement->node( 9 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 7 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                           aElement->node( 4 )->x(),
                                           aElement->node( 10 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->x(),
                                           aElement->node( 5 )->x(),
                                           aElement->node( 11 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->x(),
                                           aElement->node( 4 )->x(),
                                           aElement->node( 12 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->x(),
                                           aElement->node( 5 )->x(),
                                           aElement->node( 14 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 4 )->x(),
                                           aElement->node( 5 )->x(),
                                           aElement->node( 13 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                           aElement->node( 1 )->y(),
                                           aElement->node( 6 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 8 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                           aElement->node( 3 )->y(),
                                           aElement->node( 9 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 7 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->y(),
                                           aElement->node( 4 )->y(),
                                           aElement->node( 10 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 2 )->y(),
                                           aElement->node( 5 )->y(),
                                           aElement->node( 11 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->y(),
                                           aElement->node( 4 )->y(),
                                           aElement->node( 12 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->y(),
                                           aElement->node( 5 )->y(),
                                           aElement->node( 14 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 4 )->y(),
                                           aElement->node( 5 )->y(),
                                           aElement->node( 13 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                      aElement->node( 1 )->z(),
                                      aElement->node( 6 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                           aElement->node( 2 )->z(),
                                           aElement->node( 8 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                           aElement->node( 3 )->z(),
                                           aElement->node( 9 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->z(),
                                           aElement->node( 2 )->z(),
                                           aElement->node( 7 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->z(),
                                           aElement->node( 4 )->z(),
                                           aElement->node( 10 )->z() ) )
            {
                return true ;
            }
            else if( this->check_midpoint( aElement->node( 2 )->z(),
                                           aElement->node( 5 )->z(),
                                           aElement->node( 11 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->z(),
                                           aElement->node( 4 )->z(),
                                           aElement->node( 12 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 3 )->z(),
                                           aElement->node( 5 )->z(),
                                           aElement->node( 14 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 4 )->z(),
                                           aElement->node( 5 )->z(),
                                           aElement->node( 13 )->z() ) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_penta18( Element * aElement )
        {
            if( this->check_penta15( aElement ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 4 )->x(),
                                           aElement->node( 5 )->x(),
                                           aElement->node( 16 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->x(),
                                           aElement->node( 2 )->x(),
                                           aElement->node( 3 )->x(),
                                           aElement->node( 5 )->x(),
                                           aElement->node( 17 )->x() ) )
            {
                return true ;
            }

            if( this->check_midpoint( aElement->node( 0 )->x(),
                                           aElement->node( 1 )->x(),
                                           aElement->node( 3 )->x(),
                                           aElement->node( 4 )->x(),
                                           aElement->node( 15 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->y(),
                                           aElement->node( 1 )->y(),
                                           aElement->node( 3 )->y(),
                                           aElement->node( 4 )->y(),
                                           aElement->node( 15 )->y() ) )
            {
                return true ;
            }
            else if( this->check_midpoint( aElement->node( 1 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 4 )->y(),
                                           aElement->node( 5 )->y(),
                                           aElement->node( 16 )->y() ) )
            {
                return true ;
            }
            else if( this->check_midpoint( aElement->node( 0 )->y(),
                                           aElement->node( 2 )->y(),
                                           aElement->node( 3 )->y(),
                                           aElement->node( 5 )->y(),
                                           aElement->node( 17 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                           aElement->node( 1 )->z(),
                                           aElement->node( 3 )->z(),
                                           aElement->node( 4 )->z(),
                                           aElement->node( 15 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 1 )->z(),
                                           aElement->node( 2 )->z(),
                                           aElement->node( 4 )->z(),
                                           aElement->node( 5 )->z(),
                                           aElement->node( 16 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node( 0 )->z(),
                                           aElement->node( 2 )->z(),
                                           aElement->node( 3 )->z(),
                                           aElement->node( 5 )->z(),
                                           aElement->node( 17 )->z() ) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_hex8( Element * aElement )
        {
            for( uint k=0 ; k<6; ++k )
            {
                if( this->check_quad4_face( aElement, k ) )
                {
                    return true ;
                }
            }
            return false ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_hex20( Element * aElement )
        {
            if( this->check_hex8( aElement ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->x(),
                                      aElement->node(  1 )->x(),
                                      aElement->node(  8 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->x(),
                                      aElement->node(  3 )->x(),
                                      aElement->node( 11 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->x(),
                                      aElement->node(  4 )->x(),
                                      aElement->node( 12 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->x(),
                                      aElement->node(  2 )->x(),
                                      aElement->node(  9 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->x(),
                                      aElement->node(  5 )->x(),
                                      aElement->node( 13 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->x(),
                                      aElement->node(  3 )->x(),
                                      aElement->node( 10 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->x(),
                                      aElement->node(  6 )->x(),
                                      aElement->node( 14 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  3 )->x(),
                                      aElement->node(  7 )->x(),
                                      aElement->node( 15 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->x(),
                                      aElement->node(  5 )->x(),
                                      aElement->node( 16 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->x(),
                                      aElement->node(  7 )->x(),
                                      aElement->node( 19 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  5 )->x(),
                                      aElement->node(  6 )->x(),
                                      aElement->node( 17 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  6 )->x(),
                                      aElement->node(  7 )->x(),
                                      aElement->node( 18 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  1 )->y(),
                                      aElement->node(  8 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node( 11 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  4 )->y(),
                                      aElement->node( 12 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->y(),
                                      aElement->node(  2 )->y(),
                                      aElement->node(  9 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node( 13 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node( 10 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node( 14 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  3 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 15 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node( 16 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 19 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  5 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node( 17 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  6 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 18 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  1 )->y(),
                                      aElement->node(  8 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node( 11 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  4 )->y(),
                                      aElement->node( 12 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->y(),
                                      aElement->node(  2 )->y(),
                                      aElement->node(  9 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node( 13 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node( 10 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node( 14 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  3 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 15 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node( 16 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 19 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  5 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node( 17 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  6 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 18 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  1 )->z(),
                                      aElement->node(  8 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node( 11 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  4 )->z(),
                                      aElement->node( 12 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->z(),
                                      aElement->node(  2 )->z(),
                                      aElement->node(  9 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node( 13 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node( 10 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node( 14 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  3 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 15 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node( 16 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 19 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  5 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node( 17 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  6 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 18 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  1 )->z(),
                                      aElement->node(  8 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node( 11 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  4 )->z(),
                                      aElement->node( 12 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->z(),
                                      aElement->node(  2 )->z(),
                                      aElement->node(  9 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node( 13 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node( 10 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node( 14 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  3 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 15 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node( 16 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 19 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  5 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node( 17 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  6 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 18 )->z() ) )
            {
                return true ;
            }

            return false ;
        }

//------------------------------------------------------------------------------


        bool
        CurvedElementChecker::check_hex64( Element * )
        {
            return true ;
        }

//------------------------------------------------------------------------------

        bool
        CurvedElementChecker::check_hex27( Element * aElement )
        {
            if( this->check_hex20( aElement ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->x(),
                                      aElement->node(  1 )->x(),
                                      aElement->node(  4 )->x(),
                                      aElement->node(  5 )->x(),
                                      aElement->node( 25 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->x(),
                                      aElement->node(  2 )->x(),
                                      aElement->node(  5 )->x(),
                                      aElement->node(  6 )->x(),
                                      aElement->node( 24 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->x(),
                                      aElement->node(  3 )->x(),
                                      aElement->node(  6 )->x(),
                                      aElement->node(  7 )->x(),
                                      aElement->node( 26 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->x(),
                                      aElement->node(  3 )->x(),
                                      aElement->node(  4 )->x(),
                                      aElement->node(  7 )->x(),
                                      aElement->node( 23 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->x(),
                                      aElement->node(  1 )->x(),
                                      aElement->node(  2 )->x(),
                                      aElement->node(  3 )->x(),
                                      aElement->node( 21 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->x(),
                                      aElement->node(  5 )->x(),
                                      aElement->node(  6 )->x(),
                                      aElement->node(  7 )->x(),
                                      aElement->node( 22 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->x(),
                                      aElement->node(  1 )->x(),
                                      aElement->node(  2 )->x(),
                                      aElement->node(  3 )->x(),
                                      aElement->node(  4 )->x(),
                                      aElement->node(  5 )->x(),
                                      aElement->node(  6 )->x(),
                                      aElement->node(  7 )->x(),
                                      aElement->node( 20 )->x() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  1 )->y(),
                                      aElement->node(  4 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node( 25 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->y(),
                                      aElement->node(  2 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node( 24 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 26 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node(  4 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 23 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  1 )->y(),
                                      aElement->node(  2 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node( 21 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 22 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->y(),
                                      aElement->node(  1 )->y(),
                                      aElement->node(  2 )->y(),
                                      aElement->node(  3 )->y(),
                                      aElement->node(  4 )->y(),
                                      aElement->node(  5 )->y(),
                                      aElement->node(  6 )->y(),
                                      aElement->node(  7 )->y(),
                                      aElement->node( 20 )->y() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  1 )->z(),
                                      aElement->node(  4 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node( 25 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  1 )->z(),
                                      aElement->node(  2 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node( 24 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  2 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 26 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node(  4 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 23 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  1 )->z(),
                                      aElement->node(  2 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node( 21 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  4 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 22 )->z() ) )
            {
                return true ;
            }
            if( this->check_midpoint( aElement->node(  0 )->z(),
                                      aElement->node(  1 )->z(),
                                      aElement->node(  2 )->z(),
                                      aElement->node(  3 )->z(),
                                      aElement->node(  4 )->z(),
                                      aElement->node(  5 )->z(),
                                      aElement->node(  6 )->z(),
                                      aElement->node(  7 )->z(),
                                      aElement->node( 20 )->z() ) )
            {
                return true ;
            }

            return false;
        }

//------------------------------------------------------------------------------
    }
}