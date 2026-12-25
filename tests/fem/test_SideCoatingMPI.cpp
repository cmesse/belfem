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
#include "cl_Element.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_ThermalFactory.hpp"
#include "cl_Vector.hpp"
#include "commtools.hpp"
#include "fn_sum.hpp"
#include "support/side_coating.hpp"
#include "support/steady_current.hpp"

using namespace belfem;
using namespace belfem::test;

TEST( SideCoatingMPI, OuterEdgesHaveTheRowOfTheRimOnEveryRank )
{
    // every rank reads its own deck, only rank 0 the mesh
    ScratchDir tDir ;
    tDir.write( "box.msh", box_mesh( 0.0, false ) );
    const std::string tDeck = tDir.write( "input.conf", coated( gDeck ) );

    CoatingGuard tGuard( true );
    fem::MaxwellFactory tFactory( tDeck );
    auto tKernel = tFactory.create_magnetic_kernel();
    fem::DofManager * tField = tKernel->dofmgr();

    uint tNumEdges = 0 ;
    for ( mesh::Block * tBlock : tKernel->mesh()->blocks() )
    {
        if (    tBlock->domain_type() != DomainType::LeftCoating
             && tBlock->domain_type() != DomainType::RightCoating ) continue ;

        const uint tOuter = tBlock->domain_type() == DomainType::RightCoating ? 0 : 1 ;
        for ( mesh::Element * tElement : tBlock->elements() )
        {
            if ( tElement->owner() != comm_rank() ) continue ;

            for ( uint e=tOuter; e<4; e+=2 )
            {
                mesh::Edge * tEdge = tElement->edge( e );
                EXPECT_TRUE( tEdge->is_hanging() ) << "edge " << tEdge->id() ;
                if ( ! tEdge->is_hanging() ) continue ;
                expect_equal( row( tField, tEdge ), row( tField, tEdge->source( 0 ) ), tEdge->id() );
                ++tNumEdges ;
            }
        }
    }

    // the tape is 2 mm wide and centered at x = 0
    for ( mesh::Block * tBlock : tKernel->mesh()->blocks() )
    {
        if ( tBlock->domain_type() != DomainType::Buffer ) continue ;
        for ( mesh::Element * tElement : tBlock->elements() )
        {
            if ( tElement->owner() != comm_rank() ) continue ;
            for ( uint k=0; k<3; ++k )
            {
                mesh::Node * tLower = tElement->node( k );
                mesh::Node * tUpper = tElement->node( k + 3 );
                if ( std::abs( std::abs( tUpper->x() ) - 1e-3 ) < 1e-9 )
                {
                    expect_equal( row( tField, tUpper ), row( tField, tLower ), tUpper->id() );
                }
                else
                {
                    EXPECT_NE( row( tField, tUpper ), row( tField, tLower ) ) << "node " << tUpper->id() ;
                }
            }
        }
    }

    TbulkGuard tBulk ;
    fem::ThermalFactory tThermal( tDeck, tKernel.get() );
    auto tKernel2 = tThermal.create_thermal_kernel();
    for ( mesh::Block * tBlock : tKernel2->mesh()->blocks() )
    {
        if ( tBlock->domain_type() != DomainType::Buffer ) continue ;
        for ( mesh::Element * tElement : tBlock->elements() )
        {
            if ( tElement->owner() != comm_rank() ) continue ;
            for ( uint k=0; k<3; ++k )
            {
                EXPECT_NE( row( tKernel2->dofmgr(), tElement->node( k + 3 ), "T" ),
                           row( tKernel2->dofmgr(), tElement->node( k ), "T" ) ) << "node " << tElement->node( k )->id() ;
            }
        }
    }

    // four layers, eight stations, two outer edges per element
    if ( comm_rank() == 0 )
    {
        Vector< uint > tCounts ;
        collect( tCounts, tNumEdges );
        EXPECT_EQ( sum( tCounts ), 64u );
    }
    else
    {
        send( tNumEdges );
    }
}
