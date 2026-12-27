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

#include "typedefs.hpp"
#include "commtools.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Mesh.hpp"
#include "cl_MeshChecker.hpp"
#include "cl_Node.hpp"
#include "cl_Edge.hpp"
#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "en_SolverEnums.hpp"

using namespace belfem;

// edge 0 of the second TRI6 hangs with reversed direction on edge 0 of the first
TEST( SecondOrderSeeding, EdgesAndFacesKeepRestoredFields )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    Mesh tMesh( 2, 0, false );
    mesh::ElementFactory tFactory ;
    mesh::Block * tBlock = new mesh::Block( 1, 2 );
    tBlock->set_domain_type( DomainType::Conductor );
    const real tX[ 6 ] = { 0.0, 1.0, 0.0, 0.5, 0.5, 0.0 };
    const real tY[ 6 ] = { 0.0, 0.0, 1.0, 0.0, 0.5, 0.5 };
    for ( uint e = 0; e < 2; ++e )
    {
        mesh::Element * tTri = tFactory.create_element( ElementType::TRI6, e + 1 );
        for ( uint k = 0; k < 6; ++k )
        {
            mesh::Node * tNode = new mesh::Node( 6 * e + k + 1, tX[ k ] + 2.0 * e, tY[ k ] );
            tMesh.nodes().push( tNode );
            tTri->insert_node( tNode, k );
        }
        tTri->set_block_id( 1 );
        tMesh.elements().push( tTri );
        tBlock->insert_element( tTri );
    }
    tMesh.blocks().push( tBlock );
    tMesh.finalize();
    { MeshChecker tCheck( & tMesh ); }
    tMesh.unfinalize();
    tMesh.set_connectivity( Connectivity::Compute );
    tMesh.finalize();

    const Vector< id_t > tBlockIDs( 1, 1 );
    tMesh.create_edges( false, tBlockIDs, Vector< id_t >(), false );
    tMesh.create_faces( false, tBlockIDs, Vector< id_t >() );
    mesh::Edge * tSource  = tMesh.elements()( 0 )->edge( 0 );
    mesh::Edge * tHanging = tMesh.elements()( 1 )->edge( 0 );
    Cell< mesh::Basis * > tSources( 1, tSource );
    tHanging->set_sources( tSources, Vector< real >( 1, -1.0 ) );
    tMesh.collect_hanging_basis();

    fem::KernelParameters tParams( & tMesh );
    fem::Kernel tKernel( & tParams );
    fem::IWG_Maxwell * tIWG = new fem::IWG_Maxwell( fem::maxwell::Formulation::HPhi, ModelDimensionality::TwoD, true, false );
    tIWG->set_blocks( tBlockIDs, Cell< DomainType >( 1, DomainType::Conductor ) );
    tKernel.add_equation( tIWG );
    fem::DofManager * tField = tKernel.create_field( tIWG );
    tField->set_solver( gDefaultSolver );
    tField->create_fields( tIWG );

    Vector< real > & tH = tMesh.field_data( "edge_h" );
    Vector< real > & tF = tMesh.field_data( "face_h" );
    ASSERT_EQ( tH.length(), 12u );
    ASSERT_EQ( tF.length(), 4u );
    for ( index_t i = 0; i < tH.length(); ++i ) tH( i ) = 100.0 + i;
    for ( index_t i = 0; i < tF.length(); ++i ) tF( i ) = 150.0 + i;
    for ( uint d = 0; d < 2; ++d )
    {
        tH( 2 * tHanging->index() + d ) = -tH( 2 * tSource->index() + 1 - d );
    }
    const Vector< real > tH0( tH ), tF0( tF );

    tField->initialize( true );
    for ( const bool tRejected : { false, true } )
    {
        SCOPED_TRACE( tRejected ? "after a rejected step" : "after a restart" );
        if ( tRejected )
        {
            for ( fem::Dof * tDof : tField->dofs() ) tDof->value() = -1.0 ;
            tField->seed_dof_values();
        }
        ASSERT_EQ( tField->dofs().size(), 14u );
        for ( fem::Dof * tDof : tField->dofs() )
        {
            const Vector< real > & tValues = tDof->entity_type() == EntityType::EDGE ? tH0 : tF0 ;
            EXPECT_EQ( tDof->value(), tValues( tDof->dof_index_on_field() ) ) << "type " << tDof->type_id();
        }
        tField->publish_fixed_dofs();
        for ( index_t i = 0; i < tH.length(); ++i ) EXPECT_EQ( tH( i ), tH0( i ) ) << "edge value " << i ;
        for ( index_t i = 0; i < tF.length(); ++i ) EXPECT_EQ( tF( i ), tF0( i ) ) << "face value " << i ;
    }
}
