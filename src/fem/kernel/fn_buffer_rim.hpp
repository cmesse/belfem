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

#ifndef BELFEM_FN_BUFFER_RIM_HPP
#define BELFEM_FN_BUFFER_RIM_HPP

#include <utility>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Mesh.hpp"
#include "en_DomainType.hpp"

namespace belfem
{
    namespace mesh
    {
        bool
        has_buffer_layers( Mesh * aMesh );

        // How the rim search reads a boundary edge of a tape on a one-sided sideset: tied on a
        // symmetry plane, open on another plane, periodic on a period plane, ignored on a cut.
        // Terminal: the plane holds terminal curves only. The values are written to the mesh file
        enum class RimEdge : id_t
        {
            Tied     = 0,
            Open     = 1,
            Periodic = 2,
            Ignored  = 3,
            Terminal = 4
        };

        RimEdge
        rim_edge( const DomainType aType );

        //! for messages
        const char *
        to_string( const RimEdge aType );

        /**
         * Ties each upper rim node to the lowest node of its buffer group. An open potential
         * step lets the current bypass the conducting layers.
         * Alves et al. 2022a, Section II.B, exclude the lateral nodes from the duplication.
         *
         * Call once, on rank 0, after setting the periodic dependencies. Periodic slaves are
         * skipped; the nodes of every other pair must be independent. Automatic pins follow
         * the lower node.
         *
         * @return number of new ties
         */
        index_t
        close_buffer_rims( Mesh * aMesh, const Cell< std::pair< Node *, Node * > > & aRims );

        //! A periodic slave takes its step from its master, so the tied stations of the two ends
        //! of a period must be partners. Stops the setup otherwise. Call before close_buffer_rims
        void
        check_rims_over_period( Mesh * aMesh, const Cell< std::pair< Node *, Node * > > & aRims );

        /**
         * Fingerprint of the buffer blocks, of every buffer node with a single source ( with
         * that source and its weight ) and of the abstract nodes in their order; zero without
         * buffer layers. Call on rank 0, before the magnetic setup removes the ties.
         */
        uint64_t
        compute_buffer_rim_tag( Mesh * aMesh );

    }
}

#endif
