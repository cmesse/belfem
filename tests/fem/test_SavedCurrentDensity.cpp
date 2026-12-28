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
#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "commtools.hpp"
#include "support/side_coating.hpp"
#include "support/steady_current.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    // the ids are those of tape_tri3.msh
    std::string
    flat_deck( std::string aDeck )
    {
        replace( aDeck, "    periodic\n    {\n        source : 1, 2, 4 ;\n        target : 9, 10, 28 ;\n    }\n", "" );
        replace( aDeck, "sidesets : 32 ;", "sidesets : 8 ;" );
        replace( aDeck, "1 : 1 @ 32 ;\n        2 : 41 @ 32 ;", "1 : 8 ;" );
        replace( aDeck, "        output curves : [2] ;\n", "" );
        return aDeck ;
    }

    void
    run( const std::string & aDeck )
    {
        TbulkGuard tBulk ;
        fem::MaxwellFactory tFactory( aDeck );
        auto tKernel = tFactory.create_magnetic_kernel();
        Mesh * tMesh = tKernel->mesh();
        tMesh->field_data( "phi" ).fill( 0.0 );

        auto tControl = tFactory.create_controller();
        auto tIWG = static_cast< fem::IWG_Maxwell * >( tKernel->dofmgr()->iwg() );
        Vector< real > tCurrents( 1, BELFEM_EPS );
        tIWG->set_currents( tCurrents );
        tControl->initialize_timestep();
        tCurrents( 0 ) = tFactory.current_BCs()( 0 )->value();
        tIWG->set_currents( tCurrents );
        tControl->solve_coupled();
        ASSERT_FALSE( tControl->reset() );
        tControl->finalize( true );

        if ( comm_rank() != 0 ) return ;

        const bool tIs3D = tMesh->number_of_dimensions() == 3 ;
        const Vector< real > & tJ = tMesh->field_data( "Jz" );
        uint tNumPairs = 0 ;
        for ( mesh::Block * tBlock : tMesh->thin_shells()( 0 )->blocks() )
        {
            if ( tBlock->domain_type() == DomainType::Buffer ) continue ;
            for ( mesh::Element * tElement : tBlock->elements() )
            {
                for ( uint k = 0; k < ( tIs3D ? 3u : 2u ); ++k )
                {
                    const real tLower = tJ( tElement->node( k )->index() );
                    const real tUpper = tJ( tElement->node( tIs3D ? k + 3 : 3 - k )->index() );
                    ASSERT_GT( std::abs( tLower ), 0.0 );
                    // h is linear through a first-order layer
                    EXPECT_NEAR( tUpper, tLower, 1e-6 * std::abs( tLower ) ) << "element " << tElement->id() ;
                    ++tNumPairs ;
                }
            }
        }
        EXPECT_GT( tNumPairs, 0u );
    }
}

TEST( SavedCurrentDensity, IsUniformThroughALayerBesideABuffer )
{
    const std::string tStack = "    copper : 20 mum ;\n    copper : 2 mum ;\n    buffer : 1 mum ;\n    copper : 20 mum ;\n" ;
    std::string tDeck = gDeck ;
    // A node between two metals averages both, so use one metal on each side.
    replace( tDeck, tStack, "    copper : 20 mum ;\n    buffer : 1 mum ;\n    copper : 10 mum ;\n" );

    for ( const bool tIs3D : { true, false } )
    {
        ScratchDir tDir ;
        if ( comm_rank() == 0 )
        {
            std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + ( tIs3D ? "/periodic_tape_tet4.msh" : "/tape_tri3.msh" ), "box.msh" );
        }
        comm_barrier();
        const std::string tFile = tDir.write( "input.conf", tIs3D ? tDeck : flat_deck( tDeck ) );
        std::filesystem::file_time_type tWritten ;
        for ( const bool tFresh : { true, false } )
        {
            SCOPED_TRACE( std::string( tIs3D ? "3D, " : "2D, " ) + ( tFresh ? "fresh mesh" : "saved mesh" ) );
            run( tFile );
            if ( comm_rank() == 0 )
            {
                if ( tFresh ) tWritten = backdate( "box.bfm" );
                EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;
                std::filesystem::remove( "memdump.hdf5" );
            }
            comm_barrier();
        }
    }
}
