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

#include <string>

#include "typedefs.hpp"
#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_Mesh.hpp"

using namespace belfem ;

namespace
{
    void
    build_book( Mesh & aMesh, const ElementType aType, const uint aNumber )
    {
        mesh::ElementFactory tFactory ;
        auto node = [ & ]( const real x, const real y, const real z )
        {
            aMesh.nodes().push( new mesh::Node( aMesh.nodes().size() + 1, x, y, z ) );
            return aMesh.nodes().last();
        };

        const bool tFlat = aType == ElementType::QUAD4 ;
        mesh::Node * A = node( 0, 0, 0 );
        mesh::Node * B = node( 1, 0, 0 );
        mesh::Node * C = tFlat ? nullptr : node( 0, 0, 1 );
        mesh::Node * D = tFlat ? nullptr : node( 1, 0, 1 );

        mesh::Block * tBlock = new mesh::Block( 1, aNumber );
        for ( uint e=0; e<aNumber; ++e )
        {
            const real y = e == 0 ? 1.0 : -1.0 * e ;
            mesh::Element * tElement = tFactory.create_element( aType, 7 * ( aNumber - e ) );
            Cell< mesh::Node * > tNodes ;
            if ( tFlat && e % 2 == 1 ) tNodes = { node( 1, y, 0 ), node( 0, y, 0 ), A, B };
            else if ( tFlat ) tNodes = { A, B, node( 1, y, 0 ), node( 0, y, 0 ) };
            else         tNodes = { A, B, node( 0, y, 0 ), C, D, node( 0, y, 1 ) };
            for ( uint k=0; k<tNodes.size(); ++k ) tElement->insert_node( tNodes( k ), k );
            tElement->set_block_id( 1 );
            tBlock->insert_element( tElement );
        }
        aMesh.blocks().push( tBlock );
        aMesh.update_element_indices();
    }
}

TEST( MeshNeighbors, AFacetHasAtMostTwoElements )
{
    for ( const ElementType tType : { ElementType::PENTA6, ElementType::QUAD4 } )
    {
        SCOPED_TRACE( to_string( tType ) );
        const uint tDim = tType == ElementType::QUAD4 ? 2 : 3 ;

        Mesh tTwo( tDim, 0, false );
        build_book( tTwo, tType, 2 );
        tTwo.populate_element_neighbors();
        for ( uint e=0; e<2; ++e )
        {
            mesh::Element * tElement = tTwo.blocks()( 0 )->elements()( e );
            mesh::Element * tOther   = tTwo.blocks()( 0 )->elements()( 1 - e );
            const uint tShared = tType == ElementType::QUAD4 && e == 1 ? 2 : 0 ;
            for ( uint f=0; f<tElement->number_of_facets(); ++f )
            {
                EXPECT_EQ( tElement->neighbor( f ), f == tShared ? tOther : nullptr ) << "element " << e << ", facet " << f ;
            }
        }

        Mesh tThree( tDim, 0, false );
        build_book( tThree, tType, 3 );
        std::string tMessage ;
        try
        {
            tThree.populate_element_neighbors();
        }
        catch ( const std::exception & tError )
        {
            tMessage = tError.what();
        }
        EXPECT_NE( tMessage.find( "Elements 21, 14 and 7 meet at one facet" ), std::string::npos ) << tMessage ;
    }
}
