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
 * The inverse element map; the oracle is the mapper's own forward map
 * ( x = sum N_i X_i, evaluate( x ) must return xi ). No kernel is built.
 */

#include <gtest/gtest.h>
#include <cmath>
#include <functional>
#include <memory>
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Node.hpp"
#include "cl_Element.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_ReferenceElement.hpp"
#include "meshtools.hpp"
#include "cl_IF_ElementMapper.hpp"
#include "cl_IF_InterpolationFunctionFactory.hpp"
#include "fn_intpoints.hpp"
#include "en_IntegrationScheme.hpp"

using namespace belfem;

namespace
{
    using Transform = std::function< void( const real aRef[ 3 ], real aX[ 3 ] ) > ;

    /**
     * reference-element nodes moved by aTransform; owns element and nodes
     */
    class MappedElement
    {
        mesh::Element        * mElement = nullptr ;
        Cell< mesh::Node * >   mNodes ;

    public:

        MappedElement( const ElementType aType, const Transform & aTransform )
        {
            mesh::ElementFactory tFactory ;
            std::unique_ptr< mesh::ReferenceElement > tRef(
                    tFactory.create_reference_element( aType ) );

            const uint n = tRef->element()->number_of_nodes() ;
            mElement = tFactory.create_element( aType, 1 );
            mNodes.set_size( n, nullptr );

            for ( uint k = 0; k < n; ++k )
            {
                const real tRefX[ 3 ] = {
                        tRef->element()->node( k )->x(),
                        tRef->element()->node( k )->y(),
                        tRef->element()->node( k )->z() };
                real tX[ 3 ] = { 0.0, 0.0, 0.0 };
                aTransform( tRefX, tX );

                mNodes( k ) = new mesh::Node( k + 1, tX[ 0 ], tX[ 1 ], tX[ 2 ] );
                mElement->insert_node( mNodes( k ), k );
            }
        }

        MappedElement( const MappedElement & ) = delete ;
        MappedElement & operator=( const MappedElement & ) = delete ;

        ~MappedElement()
        {
            delete mElement ;
            for ( mesh::Node * tNode : mNodes )
            {
                delete tNode ;
            }
        }

        mesh::Element *
        element() { return mElement ; }

        void
        forward( fem::ElementMapper & aMapper, const Vector< real > & aXi, Vector< real > & aX )
        {
            const uint n = mElement->number_of_nodes() ;
            const uint d = aX.length() ;
            Vector< real > tN( n, 0.0 );
            aMapper.weights( aXi, tN );

            for ( uint i = 0; i < d; ++i )
            {
                real tSum = 0.0 ;
                for ( uint k = 0; k < n; ++k )
                {
                    tSum += tN( k ) * mNodes( k )->x( i ) ;
                }
                aX( i ) = tSum ;
            }
        }
    };

    void
    identity( const real aRef[ 3 ], real aX[ 3 ] )
    {
        aX[ 0 ] = aRef[ 0 ] ; aX[ 1 ] = aRef[ 1 ] ; aX[ 2 ] = aRef[ 2 ] ;
    }

    // rotation, anisotropic stretch and shift; no axis stays aligned
    void
    affine_2d( const real aRef[ 3 ], real aX[ 3 ] )
    {
        aX[ 0 ] =  1.7 * aRef[ 0 ] + 0.4 * aRef[ 1 ] + 3.0 ;
        aX[ 1 ] = -0.3 * aRef[ 0 ] + 1.2 * aRef[ 1 ] - 1.0 ;
        aX[ 2 ] = 0.0 ;
    }

    void
    affine_3d( const real aRef[ 3 ], real aX[ 3 ] )
    {
        aX[ 0 ] =  1.7 * aRef[ 0 ] + 0.4 * aRef[ 1 ] - 0.2 * aRef[ 2 ] + 3.0 ;
        aX[ 1 ] = -0.3 * aRef[ 0 ] + 1.2 * aRef[ 1 ] + 0.1 * aRef[ 2 ] - 1.0 ;
        aX[ 2 ] =  0.2 * aRef[ 0 ] - 0.1 * aRef[ 1 ] + 0.9 * aRef[ 2 ] + 0.5 ;
    }

    // bilinear non-affine quad: tilted right edge, so xi*eta terms do not vanish
    void
    trapezoid( const real aRef[ 3 ], real aX[ 3 ] )
    {
        aX[ 0 ] = aRef[ 0 ] + 0.3 * aRef[ 0 ] * aRef[ 1 ] + 0.1 * aRef[ 1 ] ;
        aX[ 1 ] = aRef[ 1 ] + 0.2 * aRef[ 0 ] * aRef[ 1 ] ;
        aX[ 2 ] = 0.0 ;
    }

    // a smooth curved distortion; every tested element stays valid
    void
    curved_2d( const real aRef[ 3 ], real aX[ 3 ] )
    {
        aX[ 0 ] = aRef[ 0 ] + 0.08 * aRef[ 1 ] * aRef[ 1 ] ;
        aX[ 1 ] = aRef[ 1 ] + 0.06 * aRef[ 0 ] * aRef[ 0 ] ;
        aX[ 2 ] = 0.0 ;
    }

    void
    curved_3d( const real aRef[ 3 ], real aX[ 3 ] )
    {
        aX[ 0 ] = aRef[ 0 ] + 0.05 * aRef[ 1 ] * aRef[ 2 ] ;
        aX[ 1 ] = aRef[ 1 ] + 0.04 * aRef[ 0 ] * aRef[ 0 ] ;
        aX[ 2 ] = aRef[ 2 ] + 0.03 * aRef[ 0 ] * aRef[ 1 ] ;
    }

    /**
     * round-trip tolerance is absolute in O(1) natural coordinates
     */
    void
    expect_round_trip(
            const ElementType aType,
            const Transform & aTransform,
            const Cell< Vector< real > > & aPoints,
            const real aTolerance )
    {
        MappedElement tElement( aType, aTransform );
        fem::ElementMapper tMapper ;
        tMapper.link( tElement.element() );

        const uint tNatDim = mesh::dimension( aType );
        Vector< real > tX( tNatDim, 0.0 );
        Vector< real > tXi( tNatDim, 0.0 );

        for ( const Vector< real > & tXiRef : aPoints )
        {
            tElement.forward( tMapper, tXiRef, tX );

            ASSERT_TRUE( tMapper.evaluate( tX, tXi ) )
                << "type " << ( int ) aType << ": interior point reported outside" ;

            for ( uint i = 0; i < tNatDim; ++i )
            {
                EXPECT_NEAR( tXi( i ), tXiRef( i ), aTolerance )
                    << "type " << ( int ) aType << " coordinate " << i ;
            }
        }
    }

    Cell< Vector< real > >
    tri_points()
    {
        return { { 0.2, 0.3 }, { 0.6, 0.1 }, { 0.05, 0.85 }, { 1.0 / 3.0, 1.0 / 3.0 } };
    }

    Cell< Vector< real > >
    quad_points()
    {
        return { { 0.0, 0.0 }, { 0.5, -0.4 }, { -0.9, 0.7 }, { 0.3, 0.95 } };
    }

    Cell< Vector< real > >
    tet_points()
    {
        return { { 0.1, 0.2, 0.3 }, { 0.25, 0.25, 0.25 }, { 0.6, 0.1, 0.05 } };
    }

    // 3 interior, 2 on triangular faces, 2 on edges to the apex, 1 on the base, 1 next to a base corner, 1 next to the apex
    Cell< Vector< real > >
    pyra_closed_points()
    {
        return { { 0.0, 0.0, 0.25 }, { 0.3, -0.2, 0.4 }, { -0.5, 0.4, 0.1 },
                 { 0.5, 0.1, 0.5 }, { -0.2, -0.6, 0.4 }, { 0.3, 0.3, 0.7 }, { -0.25, 0.25, 0.75 },
                 { 0.4, 0.6, 0.0 }, { 0.9, -0.9, 0.05 }, { 0.02, -0.01, 0.95 } };
    }

    // where the mesh's reference pyramid of unit volume holds a parametric point; mirrors create_unity_nodes
    void
    pyra_reference_position( const Vector< real > & aXi, real aRef[ 3 ] )
    {
        const real tScale = std::cbrt( 0.75 );
        aRef[ 0 ] = tScale * aXi( 0 );
        aRef[ 1 ] = tScale * aXi( 1 );
        aRef[ 2 ] = tScale * ( aXi( 2 ) - 0.25 );
    }

    // on an affine pyramid the physical point is known without the shape functions
    bool
    inverse_of_affine_pyramid(
            fem::ElementMapper & aMapper,
            const Transform & aTransform,
            const Vector< real > & aXiRef,
            Vector< real > & aXi )
    {
        real tRef[ 3 ] ;
        real tPhys[ 3 ] ;
        pyra_reference_position( aXiRef, tRef );
        aTransform( tRef, tPhys );

        Vector< real > tX( 3 );
        for ( uint i = 0; i < 3; ++i )
        {
            tX( i ) = tPhys[ i ];
        }
        return aMapper.evaluate( tX, aXi );
    }

    // the inverse map finds every node at the parametric position its shape function belongs to
    void
    expect_nodes_at_parametric_positions(
            const ElementType aType,
            const Transform & aTransform,
            const real aTolerance )
    {
        MappedElement tElement( aType, aTransform );
        fem::ElementMapper tMapper ;
        tMapper.link( tElement.element() );

        fem::InterpolationFunctionFactory tFactory ;
        std::unique_ptr< fem::InterpolationFunction > tFunction( tFactory.create_lagrange_function( aType ) );
        Matrix< real > tXiHat ;
        tFunction->param_coords( tXiHat );

        const uint tNatDim = mesh::dimension( aType );
        Vector< real > tX( tNatDim, 0.0 );
        Vector< real > tXi( tNatDim, 0.0 );

        for ( uint k = 0; k < tElement.element()->number_of_nodes(); ++k )
        {
            for ( uint i = 0; i < tNatDim; ++i )
            {
                tX( i ) = tElement.element()->node( k )->x( i );
            }

            ASSERT_TRUE( tMapper.evaluate( tX, tXi ) )
                << "type " << ( int ) aType << ": node " << k << " reported outside" ;

            for ( uint i = 0; i < tNatDim; ++i )
            {
                EXPECT_NEAR( tXi( i ), tXiHat( i, k ), aTolerance )
                    << "type " << ( int ) aType << " node " << k << " coordinate " << i ;
            }
        }
    }

    Cell< Vector< real > >
    hex_points()
    {
        return { { 0.0, 0.0, 0.0 }, { 0.5, -0.4, 0.2 }, { -0.9, 0.7, -0.6 } };
    }

    Cell< Vector< real > >
    pyra_points()
    {
        return { { 0.0, 0.0, 0.25 }, { 0.3, -0.2, 0.4 }, { -0.5, 0.4, 0.1 } };
    }
}

//------------------------------------------------------------------------------

TEST( ElementMapper, Tri3RoundTrip )
{
    expect_round_trip( ElementType::TRI3, identity,  tri_points(), 1e-12 );
    expect_round_trip( ElementType::TRI3, affine_2d, tri_points(), 1e-12 );
}

TEST( ElementMapper, Quad4RoundTripAffineAndTrapezoid )
{
    // the xi*eta == 0 branch, then the quadratic-in-eta branch
    expect_round_trip( ElementType::QUAD4, affine_2d, quad_points(), 1e-12 );
    expect_round_trip( ElementType::QUAD4, trapezoid, quad_points(), 1e-12 );
}

TEST( ElementMapper, Tet4RoundTrip )
{
    expect_round_trip( ElementType::TET4, identity,  tet_points(), 1e-12 );
    expect_round_trip( ElementType::TET4, affine_3d, tet_points(), 1e-12 );
}

TEST( ElementMapper, NewtonRoundTripOnCurvedElements )
{
    // the general path: seeded by the linear inverse for TRI and QUAD,
    // by the centroid for the solids
    expect_round_trip( ElementType::TRI6,  curved_2d, tri_points(),  1e-12 );
    expect_round_trip( ElementType::QUAD9, curved_2d, quad_points(), 1e-12 );
    expect_round_trip( ElementType::HEX8,  curved_3d, hex_points(),  1e-12 );
    expect_round_trip( ElementType::HEX27, curved_3d, hex_points(),  1e-12 );
    expect_round_trip( ElementType::PYRA5, affine_3d, pyra_points(), 1e-12 );
}

//------------------------------------------------------------------------------

TEST( ElementMapper, PyramidRoundTrip )
{
    // curved_3d also warps the base of the PYRA5, so its map is rational, not affine
    for ( const ElementType tType : { ElementType::PYRA5, ElementType::PYRA13, ElementType::PYRA14 } )
    {
        expect_round_trip( tType, identity,  pyra_closed_points(), 1e-12 );
        expect_round_trip( tType, affine_3d, pyra_closed_points(), 1e-12 );
        expect_round_trip( tType, curved_3d, pyra_closed_points(), 1e-10 );
    }
}

TEST( ElementMapper, PyramidInverseOfAnAffineMap )
{
    // the oracle is the affine map itself, not the element's forward map
    for ( const ElementType tType : { ElementType::PYRA5, ElementType::PYRA13, ElementType::PYRA14 } )
    {
        for ( const Transform & tTransform : { Transform( identity ), Transform( affine_3d ) } )
        {
            MappedElement tElement( tType, tTransform );
            fem::ElementMapper tMapper ;
            tMapper.link( tElement.element() );

            Vector< real > tXi( 3 );
            for ( const Vector< real > & tXiRef : pyra_closed_points() )
            {
                ASSERT_TRUE( inverse_of_affine_pyramid( tMapper, tTransform, tXiRef, tXi ) )
                    << "type " << ( int ) tType << ": point of the closed element reported outside" ;

                for ( uint i = 0; i < 3; ++i )
                {
                    EXPECT_NEAR( tXi( i ), tXiRef( i ), 1e-12 )
                        << "type " << ( int ) tType << " coordinate " << i ;
                }
            }
        }
    }
}

TEST( ElementMapper, PyramidAcceptanceBand )
{
    // beyond each of the six bounding planes: 1e-10 is within BELFEM_MESH_EPSILON, 1e-8 is not
    for ( const ElementType tType : { ElementType::PYRA5, ElementType::PYRA13, ElementType::PYRA14 } )
    {
        for ( const Transform & tTransform : { Transform( identity ), Transform( affine_3d ) } )
        {
            MappedElement tElement( tType, tTransform );
            fem::ElementMapper tMapper ;
            tMapper.link( tElement.element() );

            Vector< real > tXi( 3 );
            for ( const real d : { 1e-10, 1e-8 } )
            {
                const Cell< Vector< real > > tBeyond = {
                        { 0.5 + d, 0.1, 0.5 }, { -0.5 - d, 0.1, 0.5 }, { 0.1, 0.5 + d, 0.5 }, { 0.1, -0.5 - d, 0.5 },
                        { 0.4, 0.6, -d }, { 0.0, 0.0, 1.0 + d } };

                for ( const Vector< real > & tXiRef : tBeyond )
                {
                    EXPECT_EQ( inverse_of_affine_pyramid( tMapper, tTransform, tXiRef, tXi ), d < BELFEM_MESH_EPSILON )
                        << "type " << ( int ) tType << ": xi = " << tXiRef( 0 ) << ", eta = " << tXiRef( 1 )
                        << ", zeta = " << tXiRef( 2 ) << ", beyond by " << d ;
                }
            }
        }
    }
}

TEST( ElementMapper, PyramidNodesAreFoundAtTheirParametricPositions )
{
    for ( const ElementType tType : { ElementType::PYRA5, ElementType::PYRA13, ElementType::PYRA14 } )
    {
        expect_nodes_at_parametric_positions( tType, identity,  1e-12 );
        expect_nodes_at_parametric_positions( tType, affine_3d, 1e-12 );
        expect_nodes_at_parametric_positions( tType, curved_3d, 1e-10 );
    }
}

TEST( ElementMapper, PyramidFacetPointsAreFoundOnTheFacet )
{
    // a point placed on a facet by the facet type's own functions lies in the pyramid, at the matching position
    fem::InterpolationFunctionFactory tFactory ;

    for ( const ElementType tType : { ElementType::PYRA5, ElementType::PYRA13, ElementType::PYRA14 } )
    {
        std::unique_ptr< fem::InterpolationFunction > tFunction( tFactory.create_lagrange_function( tType ) );
        Matrix< real > tXiHat ;
        tFunction->param_coords( tXiHat );

        for ( const Transform & tTransform : { Transform( affine_3d ), Transform( curved_3d ) } )
        {
            MappedElement tElement( tType, tTransform );
            mesh::Element * tPyramid = tElement.element();
            fem::ElementMapper tMapper ;
            tMapper.link( tPyramid );

            for ( uint f = 0; f < tPyramid->number_of_facets(); ++f )
            {
                const ElementType tFacetType = mesh::element_type_of_facet( tType, f );
                std::unique_ptr< fem::InterpolationFunction > tFacetFunction(
                        tFactory.create_lagrange_function( tFacetType ) );

                Cell< mesh::Node * > tFacetNodes ;
                tPyramid->get_nodes_of_facet( f, tFacetNodes );

                Vector< real > w ;
                Matrix< real > tPoints ;
                intpoints( IntegrationScheme::GAUSS, mesh::geometry_type( tFacetType ), 5, w, tPoints );

                Matrix< real > tN ;
                Vector< real > tXi( 3 );

                for ( uint p = 0; p < w.length(); ++p )
                {
                    tFacetFunction->N( tPoints.col( p ), tN );

                    Vector< real > tX( 3, 0.0 );
                    Vector< real > tXiExpect( 3, 0.0 );
                    for ( uint k = 0; k < tFacetNodes.size(); ++k )
                    {
                        // position of the facet node in the pyramid
                        uint tIndex = tPyramid->number_of_nodes();
                        for ( uint i = 0; i < tPyramid->number_of_nodes(); ++i )
                        {
                            if ( tPyramid->node( i ) == tFacetNodes( k ) ) tIndex = i ;
                        }
                        ASSERT_LT( tIndex, tPyramid->number_of_nodes() );

                        for ( uint d = 0; d < 3; ++d )
                        {
                            tX( d )        += tN( 0, k ) * tFacetNodes( k )->x( d );
                            tXiExpect( d ) += tN( 0, k ) * tXiHat( d, tIndex );
                        }
                    }

                    ASSERT_TRUE( tMapper.evaluate( tX, tXi ) )
                        << "type " << ( int ) tType << " facet " << f << " point " << p << " reported outside" ;

                    for ( uint d = 0; d < 3; ++d )
                    {
                        EXPECT_NEAR( tXi( d ), tXiExpect( d ), 1e-10 )
                            << "type " << ( int ) tType << " facet " << f << " point " << p << " coordinate " << d ;
                    }
                }
            }
        }
    }
}

TEST( ElementMapper, PyramidOutsidePointsAreRejected )
{
    // below the base, above the apex, beside the base, beside each triangular face, 1e-6 off each face and off the base
    const Cell< Vector< real > > tOutside = {
            { 0.0, 0.0, -0.1 }, { 0.0, 0.0, 1.05 }, { 1.2, 0.0, 0.1 },
            { 0.6, 0.0, 0.5 }, { -0.6, 0.0, 0.5 }, { 0.0, 0.8, 0.3 }, { 0.0, -0.8, 0.3 },
            { 0.500001, 0.1, 0.5 }, { -0.500001, 0.1, 0.5 }, { -0.2, 0.600001, 0.4 }, { -0.2, -0.600001, 0.4 },
            { 0.4, 0.6, -0.000001 } };

    for ( const ElementType tType : { ElementType::PYRA5, ElementType::PYRA13, ElementType::PYRA14 } )
    {
        for ( const Transform & tTransform : { Transform( identity ), Transform( affine_3d ), Transform( curved_3d ) } )
        {
            MappedElement tElement( tType, tTransform );
            fem::ElementMapper tMapper ;
            tMapper.link( tElement.element() );

            Vector< real > tX( 3 );
            Vector< real > tXi( 3 );
            for ( const Vector< real > & tOut : tOutside )
            {
                tElement.forward( tMapper, tOut, tX );
                EXPECT_FALSE( tMapper.evaluate( tX, tXi ) )
                    << "type " << ( int ) tType << ": xi = " << tOut( 0 ) << ", eta = " << tOut( 1 ) << ", zeta = " << tOut( 2 ) ;
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST( ElementMapper, OutsidePointsAreRejected )
{
    Vector< real > tXi ;

    {
        // TRI3: below each leg, and beyond the hypotenuse xi + eta > 1
        MappedElement tElement( ElementType::TRI3, affine_2d );
        fem::ElementMapper tMapper ;
        tMapper.link( tElement.element() );
        tXi.set_size( 2 );

        Vector< real > tX( 2 );
        for ( const Vector< real > & tOut : Cell< Vector< real > >(
                { { 0.6, 0.6 }, { -0.1, 0.5 }, { 0.5, -0.1 } } ) )
        {
            tElement.forward( tMapper, tOut, tX );
            EXPECT_FALSE( tMapper.evaluate( tX, tXi ) )
                << "xi = " << tOut( 0 ) << ", eta = " << tOut( 1 ) ;
        }

        tElement.forward( tMapper, { 0.4, 0.4 }, tX );
        EXPECT_TRUE( tMapper.evaluate( tX, tXi ) );
    }
    {
        // QUAD4 on both branches: |xi| > 1 and |eta| > 1
        for ( const Transform & tTransform : { Transform( identity ), Transform( trapezoid ) } )
        {
            MappedElement tElement( ElementType::QUAD4, tTransform );
            fem::ElementMapper tMapper ;
            tMapper.link( tElement.element() );
            tXi.set_size( 2 );

            Vector< real > tX( 2 );
            for ( const Vector< real > & tOut : Cell< Vector< real > >(
                    { { 1.2, 0.0 }, { -1.2, 0.3 }, { 0.0, 1.2 }, { 0.2, -1.2 } } ) )
            {
                tElement.forward( tMapper, tOut, tX );
                EXPECT_FALSE( tMapper.evaluate( tX, tXi ) )
                    << "xi = " << tOut( 0 ) << ", eta = " << tOut( 1 ) ;
            }
        }
    }
    {
        // PYRA5, general path: the triangular faces, the edges to the apex and the apex are inside, 1e-6 beside a face is not
        MappedElement tElement( ElementType::PYRA5, affine_3d );
        fem::ElementMapper tMapper ;
        tMapper.link( tElement.element() );
        tXi.set_size( 3 );

        Vector< real > tX( 3 );
        for ( const Vector< real > & tOut : Cell< Vector< real > >(
                { { 0.0, 0.0, -0.2 }, { 0.0, 0.0, 1.2 }, { 1.3, 0.0, 0.1 },
                  { 0.8, 0.0, 0.5 }, { 0.0, -0.9, 0.3 }, { -0.6, 0.6, 0.5 },
                  { 0.500001, 0.0, 0.5 }, { -0.500001, 0.2, 0.5 }, { 0.1, 0.700001, 0.3 }, { 0.1, -0.700001, 0.3 } } ) )
        {
            tElement.forward( tMapper, tOut, tX );
            EXPECT_FALSE( tMapper.evaluate( tX, tXi ) )
                << "xi = " << tOut( 0 ) << ", eta = " << tOut( 1 ) << ", zeta = " << tOut( 2 ) ;
        }

        for ( const Vector< real > & tIn : Cell< Vector< real > >(
                { { 0.1, -0.2, 0.3 }, { 0.45, -0.3, 0.5 }, { -0.95, 0.95, 0.0 },
                  { 0.5, 0.0, 0.5 }, { -0.5, 0.2, 0.5 }, { 0.1, 0.7, 0.3 }, { 0.1, -0.7, 0.3 },
                  { 0.5, -0.5, 0.5 }, { 0.0, 0.0, 1.0 } } ) )
        {
            tElement.forward( tMapper, tIn, tX );
            EXPECT_TRUE( tMapper.evaluate( tX, tXi ) )
                << "xi = " << tIn( 0 ) << ", eta = " << tIn( 1 ) << ", zeta = " << tIn( 2 ) ;
        }
    }
}

//------------------------------------------------------------------------------

TEST( ElementMapper, Tri3JacobianSignIsIndependentOfNodeOrder )
{
    // a triangle and its mirror image ( CCW / CW ) map to the same natural coordinates
    auto tMirror = []( const real aRef[ 3 ], real aX[ 3 ] )
    {
        affine_2d( aRef, aX );
        aX[ 0 ] = -aX[ 0 ] ;
    };

    MappedElement tA( ElementType::TRI3, affine_2d );
    MappedElement tB( ElementType::TRI3, tMirror );

    fem::ElementMapper tMapperA ;
    fem::ElementMapper tMapperB ;
    tMapperA.link( tA.element() );
    tMapperB.link( tB.element() );

    Vector< real > tX( 2 );
    Vector< real > tXiA( 2 );
    Vector< real > tXiB( 2 );

    for ( const Vector< real > & tXiRef : tri_points() )
    {
        tA.forward( tMapperA, tXiRef, tX );
        ASSERT_TRUE( tMapperA.evaluate( tX, tXiA ) );

        tX( 0 ) = -tX( 0 ) ;
        ASSERT_TRUE( tMapperB.evaluate( tX, tXiB ) );

        for ( uint i = 0; i < 2; ++i )
        {
            EXPECT_NEAR( tXiA( i ), tXiRef( i ), 1e-12 );
            EXPECT_NEAR( tXiB( i ), tXiRef( i ), 1e-12 );
        }
    }
}

//------------------------------------------------------------------------------

TEST( ElementMapperDebug, NonConvergentNewtonThrows )
{
    // QUAD9 with center node lifted by c = 0.4: y = eta + c ( 1 - xi^2 )( 1 - eta^2 ).
    // On x = 0, y <= c + 1 / ( 4 c ), so ( 0, 3 ) has no preimage; the current
    // behavior is an abort at the iteration cap. It must never return a point
    auto tLifted = []( const real aRef[ 3 ], real aX[ 3 ] )
    {
        const real c = 0.4 ;
        aX[ 0 ] = aRef[ 0 ] ;
        aX[ 1 ] = aRef[ 1 ] + c * ( 1.0 - aRef[ 0 ] * aRef[ 0 ] ) * ( 1.0 - aRef[ 1 ] * aRef[ 1 ] ) ;
        aX[ 2 ] = 0.0 ;
    };

    MappedElement tElement( ElementType::QUAD9, tLifted );
    fem::ElementMapper tMapper ;
    tMapper.link( tElement.element() );

    // must be the iteration cap, not a singular-Jacobian or dimension guard
    Vector< real > tXi( 2 );
    bool tThrown = false ;
    try
    {
        tMapper.evaluate( { 0.0, 3.0 }, tXi );
    }
    catch( const std::runtime_error & aError )
    {
        tThrown = true ;
        EXPECT_NE( std::string( aError.what() ).find( "failed to converge" ), std::string::npos )
            << "message was: " << aError.what() ;
    }
    EXPECT_TRUE( tThrown ) << "returned xi = ( " << tXi( 0 ) << ", " << tXi( 1 ) << " )" ;
}
