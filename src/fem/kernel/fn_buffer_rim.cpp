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

#include <cstring>
#include <map>
#include <utility>

#include "fn_buffer_rim.hpp"
#include "assert.hpp"
#include "cl_Block.hpp"
#include "cl_DynamicBitset.hpp"
#include "cl_Element.hpp"
#include "cl_Mesh_Periodicity.hpp"
#include "cl_Node.hpp"
#include "cl_ThinShell.hpp"

namespace belfem
{
    namespace mesh
    {
        bool
        has_buffer_layers( Mesh * aMesh )
        {
            for ( ThinShell * tShell : aMesh->thin_shells() )
            {
                for ( Block * tBlock : tShell->blocks() )
                {
                    if ( tBlock->domain_type() == DomainType::Buffer ) return true ;
                }
            }
            return false ;
        }

//------------------------------------------------------------------------------

        RimEdge
        rim_edge( const DomainType aType )
        {
            switch ( aType )
            {
                // on a symmetry plane the tangential component of B vanishes
                case DomainType::Symmetry :
                case DomainType::AirSymmetry :
                case DomainType::BufferSymmetry :
                case DomainType::FerroSymmetry :
                case DomainType::ConductorSymmetry :
                {
                    return RimEdge::Tied ;
                }
                case DomainType::Periodic :
                {
                    return RimEdge::Periodic ;
                }
                case DomainType::Default :
                {
                    return RimEdge::Ignored ;
                }
                default :
                {
                    return RimEdge::Open ;
                }
            }
        }

//------------------------------------------------------------------------------

        const char *
        to_string( const RimEdge aType )
        {
            switch ( aType )
            {
                case RimEdge::Tied :     return "a symmetry plane" ;
                case RimEdge::Open :     return "a plane that is no symmetry plane" ;
                case RimEdge::Periodic : return "a period plane" ;
                case RimEdge::Terminal : return "a plane with a terminal curve" ;
                default :                return "a sideset without a type" ;
            }
        }

//------------------------------------------------------------------------------

        void
        check_rims_over_period( Mesh * aMesh, const Cell< std::pair< Node *, Node * > > & aRims )
        {
            if ( ! aMesh->has_periodicity() ) return ;

            DynamicBitset tIsRim( aMesh->number_of_nodes() );
            for ( const auto & tPair : aRims ) tIsRim.set( tPair.second->index() );

            const Cell< Node * > & tMasters = aMesh->periodicity()->master_nodes();
            const Cell< Node * > & tSlaves  = aMesh->periodicity()->slave_nodes();
            for ( index_t k=0; k<tMasters.size(); ++k )
            {
                BELFEM_ERROR( tIsRim.test( tMasters( k )->index() ) == tIsRim.test( tSlaves( k )->index() ),
                    "The potential step of a buffer layer is tied at one of the nodes %lu and %lu and free "
                    "at the other, but the period ties the two. The planes or edges that the tape meets "
                    "at the two ends of the period differ in kind.",
                    ( long unsigned int ) tMasters( k )->id(),
                    ( long unsigned int ) tSlaves( k )->id() );
            }
        }

//------------------------------------------------------------------------------

        index_t
        close_buffer_rims( Mesh * aMesh, const Cell< std::pair< Node *, Node * > > & aRims )
        {
            // the potential jump of a periodic cap is common to both nodes, so it keeps the tie.
            // The free slave of the cap must stay independent, it determines that jump
            DynamicBitset tIsSlave( aMesh->number_of_nodes() );
            if ( aMesh->has_periodicity() )
            {
                for ( Node * tNode : aMesh->periodicity()->slave_nodes() )
                {
                    tIsSlave.set( tNode->index() );
                }
            }

            index_t aCount = 0 ;

            for ( const auto & tPair : aRims )
            {
                Node * tLower = tPair.first ;
                Node * tUpper = tPair.second ;

                if ( tIsSlave.test( tUpper->index() ) ) continue ;

                BELFEM_ERROR( ! tLower->is_hanging() && ! tUpper->is_hanging(),
                    "buffer rim: node %lu or %lu depends on other nodes already",
                    ( long unsigned int ) tLower->id(),
                    ( long unsigned int ) tUpper->id() );

                tUpper->allocate_source_container( 1 );
                tUpper->add_source( tLower, 1.0 );
                ++aCount ;

                for ( Node * & tPin : aMesh->autopins() )
                {
                    if ( tPin == tUpper ) tPin = tLower ;
                }
            }

            return aCount ;
        }

//------------------------------------------------------------------------------

        uint64_t
        compute_buffer_rim_tag( Mesh * aMesh )
        {
            // FNV-1a
            uint64_t aTag = 0xcbf29ce484222325ULL ;
            auto tHash = [ & ]( const uint64_t aValue )
            {
                for ( uint b=0; b<64; b+=8 )
                {
                    aTag ^= ( aValue >> b ) & 0xffULL ;
                    aTag *= 0x100000001b3ULL ;
                }
            };

            // node id -> source id and bits of the weight; sorted, so the element order is irrelevant
            std::map< id_t, std::pair< id_t, uint64_t > > tTies ;
            bool tHasBuffer = false ;

            for ( ThinShell * tShell : aMesh->thin_shells() )
            {
                for ( Block * tBlock : tShell->blocks() )
                {
                    if ( tBlock->domain_type() != DomainType::Buffer ) continue ;
                    tHasBuffer = true ;
                    tHash( tBlock->id() );

                    for ( Element * tElement : tBlock->elements() )
                    {
                        for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                        {
                            Node * tNode = tElement->node( k );
                            if ( tNode->number_of_sources() != 1 ) continue ;

                            const real tWeight = tNode->weight( 0 );
                            uint64_t tBits = 0 ;
                            std::memcpy( & tBits, & tWeight, sizeof( tBits ) );
                            tTies[ tNode->id() ] = std::make_pair( tNode->source( 0 )->id(), tBits );
                        }
                    }
                }
            }

            if ( ! tHasBuffer ) return 0 ;

            for ( const auto & tTie : tTies )
            {
                tHash( tTie.first );
                tHash( tTie.second.first );
                tHash( tTie.second.second );
            }

            // the k-th current of a run goes to the k-th of these nodes
            for ( Node * tNode : aMesh->abstract_nodes() )
            {
                tHash( tNode->id() );
            }
            return aTag ;
        }
    }
}
