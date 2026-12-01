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

#ifndef CL_INTERFACEPROCESSOR_HPP
#define CL_INTERFACEPROCESSOR_HPP

#include "typedefs.hpp"
#include "cl_Map.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Mesh.hpp"
#include "cl_DynamicBitset.hpp"
#include "cl_Topology.hpp"

namespace belfem
{
    namespace mesh
    {
        // how an interface set ties its duplicates to their originals
        enum class InterfaceTreatment
        {
            TieWeight1,   // default (ferro-air, conductor-air, conductor-ferro): duplicate hangs on its original with weight 1 (viz split only)
            Decouple      // coil-touching: duplicate carries no sources, excluded from the solve
        };

        class InterfaceSet
        {
             Mesh * mMesh ;

             DynamicBitset * mBitset ;

             Cell< Element * > mElements ;
             Map< id_t, Node * > mOriginals ;

             Map< id_t, Node * > mDuplicates ;
             uint mNumberOfSideSets = 0 ;

             InterfaceTreatment mTreatment = InterfaceTreatment::TieWeight1 ;

             // domain type of the master block of the first sideset's first facet
             DomainType mMasterType = DomainType::UNDEFINED ;

//-----------------------------------------------------------------------------
             Cell< SideSet * > mSideSets ;
//-----------------------------------------------------------------------------
        public:
//-----------------------------------------------------------------------------

            InterfaceSet( Mesh * aMesh, const string aBitsetHex );

            ~InterfaceSet();

            void
            increment_sideset_counter();

            void
            allocate_sideset_container();

            void
            add_sideset( SideSet * aSideSet );

            InterfaceTreatment
            treatment() const ;

            DomainType
            master_type() const ;

            // a tie-weight set with conductor masters shares its copies
            bool
            shares_duplicates() const ;

            void
            collect_nodes_and_elements();

            /** takes or allocates each node's copy in aSharedDuplicates ( keyed by id, non-owning ) */
            void
            duplicate_nodes( id_t & aMaxNodeID, Map< id_t, Node * > & aSharedDuplicates );

            void
            relink_elements();

            index_t
            number_of_nodes() const ;

            /** private copies go to aDuplicates; tie-weight sets register originals in aOriginalMap */
            void
            add_duplicates( index_t & aCount, Cell< Node * > & aDuplicates, Map< id_t, Node * > & aOriginalMap );

            Map< id_t, Node * > &
            duplicate_map();

            Map< id_t, Node * > &
            original_map();

        };

        class InterfaceProcessor
        {
            Mesh * mMesh ;
            Topology * mTopology ;

            Cell< Node * > & mAbstractNodes ;

            const uint mNumOriginalSidesets ;
            id_t mMaxNodeID ;

            DynamicBitset mIsAirBlock ;
            DynamicBitset mIsFerroBlock ;

            Map< id_t, index_t > mBlockIndices ;
            Cell< InterfaceSet * > mSets ;

            Map< id_t, InterfaceSet * > mSetsMap ;

            // one conductor-side copy per node, shared by the tie-weight sets with
            // conductor masters; owned by the mesh. Copy ids follow block order, set
            // order and original ids only, never Map iteration order
            Map< id_t, Node * > mSharedDuplicates ;

//-----------------------------------------------------------------------------
        public:
//-----------------------------------------------------------------------------

            InterfaceProcessor(
                Mesh * aMesh,
                Topology * aTopology,
                Cell< Node * > & aAbstractNodes,
                const uint aNumOriginalSideSets,
                const id_t aMaxNodeID );

            ~InterfaceProcessor();

//-----------------------------------------------------------------------------
        private:
//-----------------------------------------------------------------------------

            void
            create_interface_sets();

            // slave exists, not both sides air, one side air or ferro
            bool
            duplicates_at( Facet * aFacet ) const ;

            // refuses mixed master domain types; before any copy is allocated
            void
            refuse_mixed_master_types() const ;

            void
            connect_sidesets_to_interface_sets();

            void
            populate_interface_sets();

            void
            duplicate_nodes();

            void
            pair_cross_set_periodic_duplicates();

            void
            relink_elements();

            void
            add_duplicate_nodes_to_mesh();

            void
            unify_duplicates( Cell< Node * > & aDuplicates );

            bool
            pair_within( InterfaceSet * aSet, InterfaceSet * aOther ) const ;

            // aSet holds a copy of aNode, but no admitted set holds one of aPartner; always refuses
            void
            refuse_unpaired_periodic_copy( InterfaceSet * aSet,
                                           Node * aNode,
                                           Node * aPartner,
                                           InterfaceSet * aOtherType,
                                           InterfaceSet * aOtherTreatment ) const ;

        };

        inline InterfaceTreatment
        InterfaceSet::treatment() const
        {
            return mTreatment ;
        }

        inline DomainType
        InterfaceSet::master_type() const
        {
            return mMasterType ;
        }

        inline bool
        InterfaceSet::shares_duplicates() const
        {
            return mTreatment == InterfaceTreatment::TieWeight1 && mMasterType == DomainType::Conductor ;
        }

        inline Map< id_t, Node * > &
        InterfaceSet::duplicate_map()
        {
            return mDuplicates ;
        }

        inline Map< id_t, Node * > &
        InterfaceSet::original_map()
        {
            return mOriginals ;
        }

    }
}
#endif //CL_INTERFACEPROCESSOR_HPP
