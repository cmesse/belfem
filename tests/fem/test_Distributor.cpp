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
    // all ranks must call this function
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

TEST( Distributor, OnlyBentSecondOrderElementsAreCurvedOnEveryRank )
{
    const uint n = 8 ;
    const uint m = 2 * n + 1 ;
    const real tBend = 0.1 ;

    // without a bent node, the list of curved elements is empty
    for ( const bool tIsBent : { false, true } )
    {
        SCOPED_TRACE( tIsBent ? "bent" : "straight" );

        // The midpoints of every second lower side and of the diagonal of one cell are displaced.
        const uint tCell   = n * n / 2 + 3 ;
        const uint tCenter = 2 * ( tCell / n ) * m + 2 * ( tCell % n ) + 1 + m + 1 ;

        std::ostringstream tFile ;
        tFile << "$MeshFormat\n2.2 0 8\n$EndMeshFormat\n$Nodes\n" << m * m << "\n" ;
        for ( uint k=0; k<m*m; ++k )
        {
            tFile << k + 1 << " " << k % m << " " << k / m + ( tIsBent && ( ( k < m && k % 4 == 1 ) || k + 1 == tCenter ) ? tBend : 0.0 ) << " 0\n" ;
        }
        tFile << "$EndNodes\n$Elements\n" << n + 2 * n * n << "\n" ;
        for ( uint f=0; f<n; ++f )
        {
            tFile << 1001 + f << " 8 2 1 1 " << 2 * f + 1 << " " << 2 * f + 3 << " " << 2 * f + 2 << "\n" ;
        }
        for ( uint e=0; e<n*n; ++e )
        {
            const uint k = 2 * ( e / n ) * m + 2 * ( e % n ) + 1 ;
            tFile << 2 * e + 1 << " 9 2 1 1 " << k << " " << k + 2 << " " << k + 2 * m + 2 << " "
                  << k + 1 << " " << k + m + 2 << " " << k + m + 1 << "\n" ;
            tFile << 2 * e + 2 << " 9 2 1 1 " << k << " " << k + 2 * m + 2 << " " << k + 2 * m << " "
                  << k + m + 1 << " " << k + 2 * m + 1 << " " << k + m << "\n" ;
        }
        tFile << "$EndElements\n" ;

        ScratchDir tDir ;
        Mesh tMesh( tDir.write( "triangles.msh", tFile.str() ) );

        fem::KernelParameters tParams( tMesh );
        Vector< id_t > tIDs( 1, 1 );
        if ( comm_rank() == 0 )
        {
            tParams.select_blocks( tIDs );
            tParams.select_sidesets( tIDs );
        }
        fem::Kernel tKernel( & tParams );

        // each rank measures its own elements
        const Vector< real > & tAreas = tKernel.mesh()->field_data( "_Volumes" );
        uint tNumCurved[ 2 ] = { 0, 0 };
        for ( mesh::Element * tElement : tKernel.mesh()->elements() )
        {
            const id_t tID = tElement->id();
            const bool tAtSide = tID < 2 * n && tID % 4 == 1 ;
            const bool tBelow  = tID == 2 * tCell + 1 ;
            const bool tAbove  = tID == 2 * tCell + 2 ;
            EXPECT_EQ( tElement->is_curved(), tIsBent && ( tAtSide || tBelow || tAbove ) ) << "element " << tID ;
            tNumCurved[ 0 ] += tElement->is_curved();

            if ( tElement->owner() != comm_rank() ) continue ;
            const real tChange = ! tIsBent ? 0.0 : tBelow ? 1.0 : tAtSide || tAbove ? -1.0 : 0.0 ;
            EXPECT_NEAR( tAreas( tElement->index() ), 2.0 + 4.0 / 3.0 * tBend * tChange, 1e-12 ) << "element " << tID ;
        }
        for ( mesh::Facet * tFacet : tKernel.mesh()->facets() )
        {
            EXPECT_EQ( tFacet->is_curved(), tIsBent && tFacet->id() % 2 == 1 ) << "facet " << tFacet->id();
            tNumCurved[ 1 ] += tFacet->is_curved();
        }

        // the other ranks have to hold curved elements and facets
        for ( const uint tCount : tNumCurved )
        {
            if ( comm_rank() == 0 )
            {
                Vector< uint > tCounts ;
                collect( tCounts, tCount );
                if ( comm_size() > 1 )
                {
                    EXPECT_EQ( sum( tCounts ) > tCount, tIsBent );
                }
            }
            else
            {
                send( tCount );
            }
        }
    }
}
