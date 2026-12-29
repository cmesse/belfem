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

#include <sstream>

#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_Mesh.hpp"
#include "cl_Vector.hpp"
#include "commtools.hpp"
#include "fn_sum.hpp"
#include "support/periodic_tape.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    // collective: checks that the values of all ranks add up to aExact
    void
    expect_total( const uint aValue, const uint aExact )
    {
        if ( comm_rank() == 0 )
        {
            Vector< uint > tValues ;
            collect( tValues, aValue );
            EXPECT_EQ( sum( tValues ), aExact );
        }
        else
        {
            send( aValue );
        }
    }
}

TEST( Distributor, AMeshWithoutHangingBasesReachesEveryRank )
{
    const uint n = 12 ;
    Mesh tMesh( 2, 0, true );

    if ( comm_rank() == 0 )
    {
        for ( uint j=0; j<=n; ++j )
        {
            for ( uint i=0; i<=n; ++i )
            {
                tMesh.nodes().push( new mesh::Node( tMesh.nodes().size() + 1, i, j ) );
            }
        }

        mesh::ElementFactory tFactory ;
        mesh::Block * tBlock = new mesh::Block( 1, n * n );
        for ( uint j=0; j<n; ++j )
        {
            for ( uint i=0; i<n; ++i )
            {
                mesh::Element * tElement = tFactory.create_element( ElementType::QUAD4, j * n + i + 1 );
                const uint k = j * ( n + 1 ) + i ;
                tElement->insert_node( tMesh.nodes()( k ), 0 );
                tElement->insert_node( tMesh.nodes()( k + 1 ), 1 );
                tElement->insert_node( tMesh.nodes()( k + n + 2 ), 2 );
                tElement->insert_node( tMesh.nodes()( k + n + 1 ), 3 );
                tElement->set_block_id( 1 );
                tMesh.elements().push( tElement );
                tBlock->insert_element( tElement );
            }
        }
        tMesh.blocks().push( tBlock );
        tMesh.finalize();
    }

    fem::KernelParameters tParams( tMesh );
    Vector< id_t > tBlocks( 1, 1 );
    if ( comm_rank() == 0 ) tParams.select_blocks( tBlocks );
    fem::Kernel tKernel( & tParams );

    uint tSum = 0 ;
    for ( mesh::Element * tElement : tKernel.mesh()->elements() )
    {
        if ( tElement->owner() == comm_rank() ) tSum += tElement->id() ;
    }
    EXPECT_GT( tSum, 0u );
    expect_total( tSum, n * n * ( n * n + 1 ) / 2 );
}

TEST( Distributor, ASecondOrderMeshWithFacetsReachesEveryRank )
{
    const uint n = 8 ;
    const uint m = 2 * n + 1 ;
    const uint tNumFacets = 4 * n ;

    // no facet index of this mesh is also a facet ID
    const uint tFirstFacet = 1001 ;

    std::ostringstream tFile ;
    tFile << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << m * m << "\n" ;
    for ( uint k=0; k<m*m; ++k )
    {
        tFile << k + 1 << " " << k % m << " " << k / m << " 0\n" ;
    }
    tFile << "$EndNodes\n$Elements\n" << tNumFacets + n * n << "\n" ;

    // LINE3 on the lower, upper, left and right side
    const uint tStart[ 4 ] = { 1, 2 * n * m + 1, 1, m };
    const uint tStep[ 4 ]  = { 1, 1, m, m };
    for ( uint f=0; f<tNumFacets; ++f )
    {
        const uint d = tStep[ f / n ];
        const uint k = tStart[ f / n ] + 2 * ( f % n ) * d ;
        tFile << tFirstFacet + f << " 8 2 1 1 " << k << " " << k + 2 * d << " " << k + d << "\n" ;
    }

    for ( uint e=0; e<n*n; ++e )
    {
        const uint k = 2 * ( e / n ) * m + 2 * ( e % n ) + 1 ;
        tFile << e + 1 << " 10 2 1 1 "
              << k << " " << k + 2 << " " << k + 2 * m + 2 << " " << k + 2 * m << " "
              << k + 1 << " " << k + m + 2 << " " << k + 2 * m + 1 << " " << k + m << " " << k + m + 1 << "\n" ;
    }
    tFile << "$EndElements\n" ;

    ScratchDir tDir ;
    Mesh tMesh( tDir.write( "box.msh", tFile.str() ) );

    fem::KernelParameters tParams( tMesh );
    Vector< id_t > tIDs( 1, 1 );
    if ( comm_rank() == 0 )
    {
        tParams.select_blocks( tIDs );
        tParams.select_sidesets( tIDs );
    }
    fem::Kernel tKernel( & tParams );

    uint tSum = 0 ;
    for ( mesh::Facet * tFacet : tKernel.mesh()->facets() )
    {
        if ( tFacet->owner() == comm_rank() ) tSum += tFacet->id() ;
    }
    EXPECT_GT( tSum, 0u );
    expect_total( tSum, tNumFacets * tFirstFacet + tNumFacets * ( tNumFacets - 1 ) / 2 );
}
