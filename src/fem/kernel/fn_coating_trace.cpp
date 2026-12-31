/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#include <cmath>
#include <map>
#include <set>

#include "fn_coating_trace.hpp"
#include "assert.hpp"
#include "fn_entity_type.hpp"
#include "cl_Block.hpp"
#include "cl_Edge.hpp"
#include "cl_Element.hpp"
#include "cl_Facet.hpp"
#include "cl_Node.hpp"
#include "cl_SideSet.hpp"
#include "cl_ThinShell.hpp"

namespace belfem
{
    namespace mesh
    {
        namespace
        {
            typedef std::map< Basis *, real > Row ;

            void
            expand( Basis * aBasis, const real aWeight, Row & aRow )
            {
                if ( ! aBasis->is_hanging() )
                {
                    aRow[ aBasis ] += aWeight ;
                }
                else if (    aBasis->entity_type() == EntityType::EDGE
                          && aBasis->source( 0 )->entity_type() == EntityType::NODE )
                {
                    BELFEM_ERROR( aBasis->number_of_sources() == 2,
                        "edge %lu hangs on %u nodes, expect 2",
                        ( long unsigned int ) aBasis->id(),
                        ( unsigned int ) aBasis->number_of_sources() );

                    // the signs must match DofData::create_dofwise_t_matrices_master
                    expand( aBasis->source( 0 ),  aWeight, aRow );
                    expand( aBasis->source( 1 ), -aWeight, aRow );
                }
                else
                {
                    for ( uint s=0; s<aBasis->number_of_sources(); ++s )
                    {
                        expand( aBasis->source( s ), aWeight * aBasis->weight( s ), aRow );
                    }
                }
            }

            // the outer edges of a HEX8TB are 0 and 2 on a right wall, 1 and 3 on a left one
            uint
            outer_slot( const Block * aBlock )
            {
                return aBlock->domain_type() == DomainType::RightCoating ? 0 : 1 ;
            }
        }

//------------------------------------------------------------------------------

        bool &
        tie_coating_trace()
        {
            static bool aTie = true ;
            return aTie ;
        }

//------------------------------------------------------------------------------

        CoatingTrace
        coating_trace( Mesh * aMesh )
        {
            index_t tNumFree = 0 ;
            index_t tNumTied = 0 ;

            for ( ThinShell * tShell : aMesh->thin_shells() )
            {
                const id_t tBottomLayer = tShell->blocks().first()->id() ;

                // a ghost splits the outer edge between two walls but keeps its nodes
                std::map< std::pair< id_t, id_t >, const Basis * > tRims ;

                for ( Block * tBlock : tShell->side_connector_blocks() )
                {
                    const uint tOuter = outer_slot( tBlock );

                    for ( Element * tElement : tBlock->elements() )
                    {
                        for ( uint e=tOuter; e<4; e+=2 )
                        {
                            const Edge * tEdge = tElement->edge( e );

                            if ( ! tEdge->is_hanging() )
                            {
                                ++tNumFree ;
                                continue ;
                            }

                            const Basis * tRim = tEdge->source( 0 );

                            if (    tEdge->number_of_sources() != 1
                                 || tRim->entity_type() != EntityType::EDGE
                                 || std::abs( tEdge->weight( 0 ) - 1.0 ) > BELFEM_EPSILON )
                            {
                                return CoatingTrace::Other ;
                            }

                            const auto tEntry = tRims.insert( { {
                                tEdge->node( 0 )->id(), tEdge->node( 1 )->id() }, tRim } );

                            if (    tEntry.first->second != tRim
                                 || tElement->edge( tOuter )->source( 0 ) != tRim )
                            {
                                return CoatingTrace::Other ;
                            }
                            ++tNumTied ;
                        }
                    }
                }

                if ( tNumTied == 0 ) continue ;

                for ( SideSet * tSideSet : tShell->side_connector_sidesets() )
                {
                    for ( Facet * tFacet : tSideSet->facets() )
                    {
                        if ( tFacet->master()->block_id() != tBottomLayer ) continue ;

                        // the inner and the outer bottom edge hang on the same rim edge
                        const Edge * tA = tFacet->slave()->edge( 0 );
                        const Edge * tB = tFacet->slave()->edge( 1 );
                        if (    ! tA->is_hanging() || ! tB->is_hanging()
                             || tA->source( 0 ) != tB->source( 0 ) )
                        {
                            return CoatingTrace::Other ;
                        }
                    }
                }
            }

            if ( tNumFree > 0 && tNumTied > 0 ) return CoatingTrace::Other ;

            return tNumTied > 0 ? CoatingTrace::Tied :
                   tNumFree > 0 ? CoatingTrace::Free : CoatingTrace::None ;
        }

//------------------------------------------------------------------------------

        std::pair< index_t, index_t >
        check_coating( Mesh * aMesh, const string & aLabel )
        {
            const CoatingTrace tTrace = coating_trace( aMesh );

            BELFEM_ERROR(
                tTrace == CoatingTrace::None
                || tTrace == ( tie_coating_trace() ? CoatingTrace::Tied : CoatingTrace::Free ),
                "the outer edges of the coating walls in %s are not %s, as this run needs them. "
                "If this is a .bfm or .hdf5 file, it may come from an older version: remove it and "
                "start from the .msh.",
                aLabel.c_str(),
                tie_coating_trace() ? "tied to the rim" : "free" );

            std::pair< index_t, index_t > aCount( 0, 0 );
            if ( tTrace != CoatingTrace::Tied ) return aCount ;

            std::set< Basis * > tCuts ;
            for ( Node * tNode : aMesh->abstract_nodes() )
            {
                tCuts.insert( tNode );
            }

            for ( ThinShell * tShell : aMesh->thin_shells() )
            {
                const id_t tTopLayer = tShell->blocks().last()->id() ;

                for ( SideSet * tSideSet : tShell->side_connector_sidesets() )
                {
                    for ( Facet * tFacet : tSideSet->facets() )
                    {
                        if ( tFacet->master()->block_id() != tTopLayer ) continue ;

                        // the inner top edge follows the top rim, the outer one the bottom rim
                        Edge * tA = tFacet->slave()->edge( 2 );
                        Edge * tB = tFacet->slave()->edge( 3 );

                        Row tValue ;
                        expand( tA, 1.0, tValue );

                        Row tDifference( tValue );
                        expand( tB, -1.0, tDifference );

                        for ( const auto & tEntry : tDifference )
                        {
                            BELFEM_ERROR( std::abs( tEntry.second ) < 1e-9,
                                "the rim near ( %g, %g, %g ) of thin shell %s has two values: the coefficients of its "
                                "bottom and top edge differ, for example by %g for %s %lu. The coating wall needs "
                                "a single value. Check for another tape, a cut or a conductor at this place. To run "
                                "without the wall, set edge coating : off and remove edge coating width; if the deck "
                                "names a .bfm or .hdf5 mesh, rebuild it from the .msh.",
                                tA->node( 0 )->x(), tA->node( 0 )->y(), tA->node( 0 )->z(),
                                tShell->label().c_str(),
                                tEntry.second,
                                to_string( tEntry.first->entity_type() ).c_str(),
                                ( long unsigned int ) tEntry.first->id() );
                        }

                        ++aCount.first ;
                        for ( const auto & tEntry : tValue )
                        {
                            if ( std::abs( tEntry.second ) > 1e-9 && tCuts.count( tEntry.first ) > 0 )
                            {
                                ++aCount.second ;
                                break ;
                            }
                        }
                    }
                }
            }
            return aCount ;
        }

//------------------------------------------------------------------------------
    }
}
