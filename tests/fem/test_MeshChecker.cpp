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

#include <memory>

#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_IF_InterpolationFunctionFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_MeshChecker.hpp"
#include "commtools.hpp"
#include "fn_det.hpp"
#include "meshtools.hpp"

using namespace belfem;

class MeshCheckerSwap : public ::testing::TestWithParam< ElementType > {};

TEST_P( MeshCheckerSwap, AFlippedElementHasEveryNodeInPlace )
{
    if ( comm_rank() != 0 ) GTEST_SKIP() << "serial";

    const ElementType tType = GetParam();

    fem::InterpolationFunctionFactory tFunctions ;
    std::unique_ptr< fem::InterpolationFunction > tFunction( tFunctions.create_lagrange_function( tType ) );
    std::unique_ptr< fem::InterpolationFunction > tLinear(
        tFunctions.create_lagrange_function( mesh::linear_element_type( tType ) ) );
    Matrix< real > tXi ;
    tFunction->param_coords( tXi );

    const uint tDim = mesh::dimension( tType );
    Mesh tMesh( tDim, 0, false );
    mesh::ElementFactory tFactory ;
    mesh::Element * tElement = tFactory.create_element( tType, 1 );
    for ( uint k=0; k<tElement->number_of_nodes(); ++k )
    {
        mesh::Node * tNode = new mesh::Node( k + 1, -tXi( 0, k ), tXi( 1, k ), tDim == 3 ? tXi( 2, k ) : 0.0 );
        tMesh.nodes().push( tNode );
        tElement->insert_node( tNode, k );
    }
    tElement->set_block_id( 1 );
    mesh::Block * tBlock = new mesh::Block( 1, 1 );
    tBlock->insert_element( tElement );
    tMesh.blocks().push( tBlock );
    tMesh.finalize();

    MeshChecker tChecker( & tMesh );
    EXPECT_EQ( tChecker.element_count(), 1u );

    Matrix< real > X( tElement->number_of_nodes(), tDim );
    Vector< real > tCenter( tDim, 0.0 );
    for ( uint k=0; k<tElement->number_of_nodes(); ++k )
    {
        for ( uint d=0; d<tDim; ++d )
        {
            X( k, d ) = tElement->node( k )->x( d );
            tCenter( d ) += tXi( d, k ) / tElement->number_of_nodes();
        }
    }

    // not at the nodes: the apex of a pyramid is singular
    Matrix< real > dNdXi ;
    Vector< real > tPoint( tDim );
    for ( uint k=0; k<tElement->number_of_nodes(); ++k )
    {
        for ( uint d=0; d<tDim; ++d ) tPoint( d ) = 0.9 * tXi( d, k ) + 0.1 * tCenter( d );
        tFunction->dNdXi( tPoint, dNdXi );
        Matrix< real > J( dNdXi * X );
        EXPECT_GT( det( J ), 0.0 ) << "near node " << k ;
    }

    // the map is linear, so the corners give the place of every node
    Matrix< real > N ;
    for ( uint k=0; k<tElement->number_of_nodes(); ++k )
    {
        tLinear->N( tXi.col( k ), N );
        for ( uint d=0; d<tDim; ++d )
        {
            real tExpected = 0.0 ;
            for ( uint c=0; c<N.n_cols(); ++c ) tExpected += N( 0, c ) * tElement->node( c )->x( d );
            EXPECT_NEAR( tElement->node( k )->x( d ), tExpected, 1e-12 ) << "node " << k ;
        }
    }
}

// TRI15 and TET35 are missing: mesh::number_of_nodes does not know them
INSTANTIATE_TEST_SUITE_P( VolumeTypes, MeshCheckerSwap, ::testing::Values(
            ElementType::TRI3,   ElementType::TRI6,    ElementType::TRI10,
            ElementType::QUAD4,  ElementType::QUAD8,   ElementType::QUAD9, ElementType::QUAD16,
            ElementType::TET4,   ElementType::TET10,   ElementType::TET20,
            ElementType::PYRA5,  ElementType::PYRA13,  ElementType::PYRA14,
            ElementType::PENTA6, ElementType::PENTA15, ElementType::PENTA18,
            ElementType::HEX8,   ElementType::HEX20,   ElementType::HEX27, ElementType::HEX64 ),
    []( const ::testing::TestParamInfo< ElementType > & aInfo ) { return to_string( aInfo.param ); } );
