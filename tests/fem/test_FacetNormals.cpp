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
#include <string>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_Facet.hpp"
#include "cl_FEM_Calculator.hpp"
#include "cl_FEM_SideSet.hpp"
#include "cl_IF_IntegrationData.hpp"
#include "cl_IF_InterpolationFunctionFactory.hpp"
#include "cl_Matrix.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_Vector.hpp"
#include "fn_det.hpp"
#include "meshtools.hpp"

using namespace belfem;

namespace
{
    // The element is skewed; aBend adds a quadratic displacement.
    void
    place( const Vector< real > & aXi, const real aBend, real * aX )
    {
        const real u = aXi( 0 ), v = aXi( 1 ), w = aXi( 2 );
        aX[ 0 ] = 2.0 * u + 0.3 * v + 0.1 * w + aBend * ( v * w + 0.5 * u * u );
        aX[ 1 ] = 0.1 * u + 5.0 * v + 0.2 * w + aBend * ( u * w - 0.7 * w * w );
        aX[ 2 ] = 0.2 * u + 0.4 * v + 3.0 * w + aBend * ( u * v + 0.3 * v * v );
    }

    // Over a closed surface, the integral of n dS is zero, and that of x.n dS is three times the volume.
    void
    expect_outward_normals( const ElementType aType, const real aBend, const bool aCurvedFlag )
    {
        SCOPED_TRACE( to_string( aType ) + ( aCurvedFlag ? ", flag set" : ", flag cleared" ) );

        fem::InterpolationFunctionFactory tFunctions ;
        std::unique_ptr< fem::InterpolationFunction > tFunction( tFunctions.create_lagrange_function( aType ) );
        Matrix< real > tXi ;
        tFunction->param_coords( tXi );

        Mesh tMesh( 3, 0, true );
        mesh::ElementFactory tFactory ;
        std::unique_ptr< mesh::Element > tElement( tFactory.create_element( aType, 1 ) );
        Matrix< real > tX( tElement->number_of_nodes(), 3 );
        for ( uint k=0; k<tElement->number_of_nodes(); ++k )
        {
            real x[ 3 ];
            place( tXi.col( k ), aBend, x );
            tMesh.nodes().push( new mesh::Node( k + 1, x[ 0 ], x[ 1 ], x[ 2 ] ) );
            tElement->insert_node( tMesh.nodes()( k ), k );
            for ( uint d=0; d<3; ++d ) tX( k, d ) = x[ d ];
        }
        if ( aCurvedFlag ) tElement->set_curved_flag(); else tElement->unset_curved_flag();

        fem::IntegrationData tData( aType, InterpolationType::LAGRANGE );
        tData.populate( 9, IntegrationScheme::GAUSS );
        real tVolume = 0.0 ;
        for ( uint k=0; k<tData.weights().length(); ++k )
        {
            const Matrix< real > tJ( tData.dNdXi( k ) * tX );
            tVolume += tData.weights()( k ) * std::abs( det( tJ ) );
        }

        real tSum[ 3 ] = { 0.0, 0.0, 0.0 };
        real tFlux = 0.0 ;
        for ( uint f=0; f<tElement->number_of_facets(); ++f )
        {
            SCOPED_TRACE( "face " + std::to_string( f ) );
            const ElementType tType = mesh::element_type_of_facet( aType, f );
            fem::SideSet tGroup( tType, aType, aType );
            fem::Calculator tCalc( & tGroup, & tMesh );
            tCalc.initialize_integration( tType, InterpolationType::LAGRANGE );
            tCalc.set_integration_order( 9 );
            tCalc.allocate();

            mesh::Facet tFacet( tFactory.create_element( tType, 10 + f ) );
            tFacet.set_master( tElement.get(), f );
            tFacet.set_slave( tElement.get(), f, 1 );
            tCalc.link( & tFacet );

            fem::IntegrationData tFace( tType, InterpolationType::LAGRANGE );
            tFace.populate( 9, IntegrationScheme::GAUSSCLASSIC );
            const Vector< real > & tWeights = tCalc.master_integration()->weights();
            ASSERT_EQ( tFace.weights().length(), tWeights.length() );

            for ( uint k=0; k<tWeights.length(); ++k )
            {
                // The facet nodes run counterclockwise when viewed from outside.
                const Matrix< real > t( tFace.dNdXi( k ) * tCalc.X() );
                const real g[ 3 ] = { t( 0, 1 ) * t( 1, 2 ) - t( 0, 2 ) * t( 1, 1 ),
                                      t( 0, 2 ) * t( 1, 0 ) - t( 0, 0 ) * t( 1, 2 ),
                                      t( 0, 0 ) * t( 1, 1 ) - t( 0, 1 ) * t( 1, 0 ) };
                const real tArea = std::sqrt( g[ 0 ] * g[ 0 ] + g[ 1 ] * g[ 1 ] + g[ 2 ] * g[ 2 ] );

                const real dS = tCalc.dS( k );
                const Vector< real > n( tCalc.normal( k ) );
                const Matrix< real > x( tCalc.Nm( k ) * tCalc.Xm() );
                EXPECT_NEAR( dS / tArea, 1.0, 1e-12 );
                for ( uint d=0; d<3; ++d )
                {
                    EXPECT_NEAR( n( d ), g[ d ] / tArea, 1e-12 );
                    tSum[ d ] += tWeights( k ) * dS * n( d );
                    tFlux     += tWeights( k ) * dS * n( d ) * x( 0, d );
                }
            }
        }
        for ( uint d=0; d<3; ++d ) EXPECT_NEAR( tSum[ d ], 0.0, 1e-10 );
        EXPECT_NEAR( tFlux / ( 3.0 * tVolume ), 1.0, 1e-10 );
    }

    void
    expect_outward_normals( const ElementType aType )
    {
        expect_outward_normals( aType, 0.0, false );
        expect_outward_normals( aType, 0.0, true );
        expect_outward_normals( aType, 0.1, true );
    }
}

TEST( FacetNormals, Tet10 )   { expect_outward_normals( ElementType::TET10 ); }
TEST( FacetNormals, Penta15 ) { expect_outward_normals( ElementType::PENTA15 ); }
TEST( FacetNormals, Penta18 ) { expect_outward_normals( ElementType::PENTA18 ); }
TEST( FacetNormals, Hex20 )   { expect_outward_normals( ElementType::HEX20 ); }
TEST( FacetNormals, Hex27 )   { expect_outward_normals( ElementType::HEX27 ); }
