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

#ifndef BELFEM_TEST_SIDE_COATING_HPP
#define BELFEM_TEST_SIDE_COATING_HPP

#include <map>

#include "cl_Edge.hpp"
#include "cl_IWG.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_FEM_DofManager.hpp"
#include "fn_coating_trace.hpp"
#include "periodic_tape.hpp"

namespace belfem
{
namespace test
{
    // the switch is global, restore it even if a test fails
    struct CoatingGuard
    {
        const bool mSaved ;
        explicit CoatingGuard( const bool aTie ) : mSaved( mesh::tie_coating_trace() )
        {
            mesh::tie_coating_trace() = aTie ;
        }
        ~CoatingGuard() { mesh::tie_coating_trace() = mSaved ; }
    };

    inline void
    replace( std::string & aText, const std::string & aOld, const std::string & aNew )
    {
        const size_t tPos = aText.find( aOld );
        if ( tPos == std::string::npos ) throw std::runtime_error( "deck has no " + aOld );
        aText.replace( tPos, aOld.size(), aNew );
    }

    inline std::string
    coated( std::string aDeck )
    {
        replace( aDeck, "        sidesets :", "        edge coating : on ;\n        sidesets :" );
        return aDeck ;
    }

    // the ids are those of periodic_soldered_tapes_tet4.msh
    inline std::string
    soldered_deck()
    {
        std::string aDeck = gDeck ;
        replace( aDeck, "sidesets : 32 ;", "sidesets : -49, 41 ;" );
        replace( aDeck, "blocks : 1, 2 ;\n    }\n", "blocks : 1 ;\n    }\n"
                        "    conductor\n    {\n        blocks : 2 ;\n        material : copper ;\n    }\n" );
        replace( aDeck, "1 : 1 @ 32 ;\n        2 : 41 @ 32 ;",
                        "1 : 2 @ 49 ;\n        2 : 2 @ 41 ;\n        3 : 72 @ 49 ;\n        4 : 72 @ 41 ;" );
        replace( aDeck, "target : 9, 10, 28 ;", "target : 9, 10, 14 ;" );
        replace( aDeck, "source : 1, 2, 4 ;", "source : 1, 2, 3 ;" );
        replace( aDeck, "input curves : [1] ;\n        output curves : [2] ;",
                        "input terminals : [2] ;\n        output terminals : [72] ;" );
        return aDeck ;
    }

    // the ids are those of tape_between_leads_tet4.msh
    inline std::string
    lead_deck( const std::string & aWidth )
    {
        std::string aDeck = gDeck ;
        replace( aDeck, "tolerance : 1e-10 ;", "tolerance : 1e-11 ;" );
        replace( aDeck, "initial timestep : 1 ms ;\n        simulation time : 2 ms ;",
                        "initial timestep : 100 ms ;\n        maximum timestep : 100 ms ;\n        simulation time : 400 ms ;" );
        replace( aDeck, "    copper : 20 mum ;\n    copper : 2 mum ;\n", "    copper : 20 mum ;\n" );
        replace( aDeck, "        sidesets : 32 ;",
                        "        edge coating : on ;\n        edge coating width : " + aWidth + " mum ;\n        sidesets : 84 ;" );
        replace( aDeck, "blocks : 1, 2 ;\n    }\n", "blocks : 1, 2 ;\n    }\n"
                        "    conductor\n    {\n        blocks : 3, 4 ;\n        material : copper ;\n    }\n" );
        replace( aDeck, "1 : 1 @ 32 ;\n        2 : 41 @ 32 ;", "1 : 4 @ 84 ;\n        2 : 111 @ 84 ;" );
        replace( aDeck, "source : 1, 2, 4 ;", "source : 1, 4, 7 ;" );
        replace( aDeck, "target : 9, 10, 28 ;", "target : 11, 26, 24 ;" );
        replace( aDeck, "input curves : [1] ;\n        output curves : [2] ;",
                        "input terminals : 76 ;\n        output terminals : 106 ;" );
        return aDeck ;
    }

    typedef std::map< id_t, real > Row ;

    inline Row
    row( fem::Dof * aDof )
    {
        Row aRow ;
        if ( ! aDof->is_hanging() ) aRow[ aDof->id() ] = 1.0 ;
        for ( uint s=0; s<aDof->number_of_sources(); ++s )
        {
            if ( ! ( std::abs( aDof->weight( s ) ) <= 1e-12 ) ) aRow[ aDof->source( s )->id() ] += aDof->weight( s );
        }
        return aRow ;
    }

    inline Row
    row( fem::DofManager * aField, mesh::Basis * aEdge )
    {
        return row( aField->dof( aField->calculate_dof_id(
            static_cast< mesh::Edge * >( aEdge ), aField->iwg()->doftype( "edge_h" ) ) ) );
    }

    inline Row
    row( fem::DofManager * aField, mesh::Node * aNode, const std::string & aType="phi" )
    {
        return row( aField->dof( aField->calculate_dof_id( aNode, aField->iwg()->doftype( aType ) ) ) );
    }

    inline void
    expect_equal( const Row & aA, const Row & aB, const id_t aEdge )
    {
        ASSERT_EQ( aA.size(), aB.size() ) << "edge " << aEdge ;
        for ( const auto & tEntry : aA )
        {
            ASSERT_EQ( aB.count( tEntry.first ), 1u ) << "edge " << aEdge ;
            EXPECT_NEAR( aB.at( tEntry.first ), tEntry.second, 1e-12 ) << "edge " << aEdge ;
        }
    }
}
}

#endif // BELFEM_TEST_SIDE_COATING_HPP
