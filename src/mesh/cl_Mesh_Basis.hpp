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

#ifndef BELFEM_CL_MESH_BASIS_HPP
#define BELFEM_CL_MESH_BASIS_HPP

#include <limits>

#include "typedefs.hpp"
#include "cl_Graph_Vertex.hpp"
#include "Mesh_Enums.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"

namespace belfem
{
    namespace mesh
    {
        class Node ;
        class Edge ;
        class Face ;
        class Element ;

        class Basis : public graph::Vertex
        {
            // for hanging basis
            //! cohomology cut trunks stack one source per crossing cut plus
            //! the original, so this counter must hold hundreds; the former
            //! uint8_t wrapped silently on a 464-cut deck
            uint16_t   mNumberOfSources   = 0 ;
            Basis ** mSources           = nullptr ;
            real  *  mWeights      = nullptr ;

            //! dof count, zeroed by allocate_dof_container() and counted up on insert; the array's
            //! liveness is the pointer, never the count. Shared by every dof manager on this mesh.
            uint8_t    mNumberOfDofs = 0 ;
            graph::Vertex ** mDofs = nullptr ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            Basis();

            ~Basis() override ;

            // owns mSources, mWeights and mDofs: a shallow copy would free them twice
            Basis( const Basis & ) = delete ;

            Basis &
            operator=( const Basis & ) = delete ;

            Basis( Basis && ) = delete ;

            Basis &
            operator=( Basis && ) = delete ;

//------------------------------------------------------------------------------

            /**
             * returns the type of this vertex
             */
            virtual EntityType
            entity_type() const ;

//------------------------------------------------------------------------------

            virtual uint
            number_of_nodes() const ;

//------------------------------------------------------------------------------

            virtual uint
            number_of_edges() const ;

//------------------------------------------------------------------------------

            virtual uint
            number_of_faces() const ;

//------------------------------------------------------------------------------

            virtual Node *
            node( const uint aIndex );

//------------------------------------------------------------------------------

            virtual const Node *
            node( const uint aIndex ) const ;

//------------------------------------------------------------------------------

            virtual Edge *
            edge( const uint aIndex );

//------------------------------------------------------------------------------

            virtual const Edge *
            edge( const uint aIndex ) const ;

//------------------------------------------------------------------------------

            virtual Face *
            face( const uint aIndex=0 );

//------------------------------------------------------------------------------

            virtual const Face *
            face( const uint aIndex=0 ) const ;

//------------------------------------------------------------------------------

            virtual uint
            number_of_elements() const ;

//------------------------------------------------------------------------------

            virtual Element *
            element( const uint aIndex );

//------------------------------------------------------------------------------

            bool
            is_hanging() const ;

//------------------------------------------------------------------------------

            uint
            number_of_sources() const ;

//------------------------------------------------------------------------------

            Basis *
            source( const uint aIndex );

//------------------------------------------------------------------------------

            const Basis *
            source( const uint aIndex ) const ;

//------------------------------------------------------------------------------

            Node *
            source_node( const uint aIndex );

//------------------------------------------------------------------------------

            const Node *
            source_node( const uint aIndex ) const ;

//------------------------------------------------------------------------------

            real
            weight( const uint aIndex ) const ;

//------------------------------------------------------------------------------

            void
            set_weight( const uint aIndex, const real aValue );

//------------------------------------------------------------------------------

            /** borrows the source pointers and copies the weights; the basis owns only its arrays
             *  and the weight copy. Same for every set_sources() and insert_dof() overload. */
            void
            set_sources( Cell< Basis * > & aSources, const Vector< real > & aCoefficients );

//------------------------------------------------------------------------------

            void
            set_sources( Cell< Basis * > & aSources, const Cell< real > & aCoefficients );

//------------------------------------------------------------------------------

            void
            set_sources( Cell< Node * > & aSources, const Vector< real > & aCoefficients );

//------------------------------------------------------------------------------

            void
            reset_source_container();

//------------------------------------------------------------------------------

            //! Allocates exactly the number of source slots that subsequent
            //! add_source() calls must append. Capacity is deliberately not
            //! stored on every Basis; callers own this invariant.
            void
            allocate_source_container( uint aNumSources );

//------------------------------------------------------------------------------

            //! Appends one source to the allocation sized by
            //! allocate_source_container().
            void
            add_source( Basis * aSource, const real aWeight=1.0 );

//------------------------------------------------------------------------------

            void
            flag_sources();

//------------------------------------------------------------------------------

            void
            increment_dof_counter();

//------------------------------------------------------------------------------

            void
            allocate_dof_container();

//------------------------------------------------------------------------------

            void
            reset_dof_container();

//------------------------------------------------------------------------------

            void
            insert_dof( graph::Vertex * aDof );

//------------------------------------------------------------------------------

            uint
            number_of_dofs() const ;

//------------------------------------------------------------------------------

            graph::Vertex *
            dof( const uint aIndex );

//------------------------------------------------------------------------------

            //! true if the container holds aDof ( pointer compare ); false when none is allocated
            bool
            holds_dof( const graph::Vertex * aDof ) const ;

//------------------------------------------------------------------------------

            //! true while a container is allocated, whatever its count
            bool
            has_dof_container() const ;

//------------------------------------------------------------------------------
        };

//----------------------------------------------------------------------------

        inline bool
        Basis::is_hanging() const
        {
            return mNumberOfSources > 0 ;
        }

//----------------------------------------------------------------------------

        inline uint
        Basis::number_of_sources() const
        {
            return mNumberOfSources ;
        }


//------------------------------------------------------------------------------

        inline void
        Basis::increment_dof_counter()
        {
            // a wrapped counter would make allocate_dof_container skip its
            // malloc and insert_dof write through an uninitialized pointer
            BELFEM_ERROR( mNumberOfDofs < std::numeric_limits< decltype( mNumberOfDofs ) >::max(),
                          "Dof counter of basis %lu is full ( max %lu )",
                          ( long unsigned int ) this->id(),
                          ( long unsigned int ) std::numeric_limits< decltype( mNumberOfDofs ) >::max() );

            ++mNumberOfDofs ;
        }

//------------------------------------------------------------------------------

        inline void
        Basis::allocate_dof_container()
        {
            if( mNumberOfDofs > 0 )
            {
                // a second dof manager replaces the first one's container; free it
                free( mDofs );
                mDofs = ( graph::Vertex ** ) malloc( mNumberOfDofs * sizeof ( graph::Vertex * ) );
                BELFEM_ERROR( mDofs != nullptr, "Failed to allocate the dof container of basis %lu",
                              ( long unsigned int ) this->id() );
                std::fill( mDofs, mDofs + mNumberOfDofs, nullptr );
                mNumberOfDofs = 0 ;
            }
        }

//------------------------------------------------------------------------------

        inline void
        Basis::reset_dof_container()
        {
            // an allocated but unfilled container must still be freed
            free( mDofs );
            mDofs = nullptr ;
            mNumberOfDofs = 0 ;
        }

//------------------------------------------------------------------------------

        inline void
        Basis::insert_dof( graph::Vertex * aDof )
        {
            BELFEM_ERROR( mNumberOfDofs < std::numeric_limits< decltype( mNumberOfDofs ) >::max(),
                          "Dof counter of basis %lu is full ( max %lu )",
                          ( long unsigned int ) this->id(),
                          ( long unsigned int ) std::numeric_limits< decltype( mNumberOfDofs ) >::max() );

            mDofs[ mNumberOfDofs++ ] = aDof ;
        }

//----------------------------------------------------------------------------

        inline uint
        Basis::number_of_dofs() const
        {
            return mNumberOfDofs ;
        }

//----------------------------------------------------------------------------

        inline graph::Vertex *
        Basis::dof( const uint aIndex )
        {
            BELFEM_ASSERT( aIndex < ( uint ) mNumberOfDofs, "Index %u out of bounds for basis %lu (expect < %u).",
                           ( unsigned int ) aIndex,
                           ( long unsigned int ) this->id(),
                           ( unsigned int ) mNumberOfDofs );

            return mDofs[ aIndex ];
        }

//----------------------------------------------------------------------------

        inline bool
        Basis::holds_dof( const graph::Vertex * aDof ) const
        {
            if ( mDofs != nullptr )
            {
                for ( uint k = 0; k < mNumberOfDofs; ++k )
                {
                    if ( mDofs[ k ] == aDof )
                    {
                        return true ;
                    }
                }
            }
            return false ;
        }

//----------------------------------------------------------------------------

        inline bool
        Basis::has_dof_container() const
        {
            return mDofs != nullptr ;
        }

//----------------------------------------------------------------------------

        inline Basis *
        Basis::source( const uint aIndex )
        {
            BELFEM_ASSERT( aIndex < ( uint ) mNumberOfSources, "Index %u out of bounds for basis %lu (must be < %u).",
                    ( unsigned int ) aIndex,
                    ( long unsigned int ) this->id(),
                    ( unsigned int ) mNumberOfSources );

            return mSources[ aIndex ];
        }

//----------------------------------------------------------------------------

        inline const Basis *
        Basis::source( const uint aIndex ) const
        {
            BELFEM_ASSERT( aIndex < ( uint ) mNumberOfSources, "Index %u out of bounds for basis %lu (must be < %u).",
                           ( unsigned int ) aIndex,
                           ( long unsigned int ) this->id(),
                           ( unsigned int ) mNumberOfSources );

            return mSources[ aIndex ];
        }

//----------------------------------------------------------------------------

        inline real
        Basis::weight( const uint aIndex ) const
        {
            BELFEM_ASSERT( aIndex < mNumberOfSources, "Index %u out of bounds for basis %lu (must be < %u).",
                    ( unsigned int ) aIndex,
                           ( long unsigned int ) this->id(),
                           ( unsigned int ) mNumberOfSources );

            return mWeights[ aIndex ];
        }

//----------------------------------------------------------------------------

        inline void
        Basis::set_weight( const uint aIndex, const real aValue )
        {
            BELFEM_ASSERT( aIndex < ( uint ) mNumberOfSources, "Index %u out of bounds for basis %lu (must be < %u).",
                    ( unsigned int ) aIndex,
                           ( long unsigned int ) this->id(),
                           ( unsigned int ) mNumberOfSources );

            mWeights[ aIndex ] = aValue ;
        }
//----------------------------------------------------------------------------
    }
}
#endif //BELFEM_CL_MESH_BASIS_HPP
