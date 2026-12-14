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

#ifndef BELFEM_FN_GRAPH_METIS_HPP
#define BELFEM_FN_GRAPH_METIS_HPP


#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Graph_Vertex.hpp"

namespace belfem
{
    namespace graph
    {
//------------------------------------------------------------------------------

        /**
         * Performs nested dissection ordering with METIS_NodeND to reduce fill-in.
         * The graph is reordered in place. Each vertex's index is its new index, and
         * the graph is sorted by that index. Vertex IDs stay unchanged. Record the
         * original indices before the call if you need the permutation.
         * An empty graph returns immediately. A nonempty graph requires BELFEM_METIS.
         */
        void
        metis_nd( Graph & aGraph );

//------------------------------------------------------------------------------

        /**
         * Performs nested dissection ordering with METIS_NodeNDP. The graph Cell is sorted
         * in place by the new vertex indices. Vertex IDs are unchanged. Record the original
         * indices before the call if you need the permutation.
         * @param aNumPartitions  Number of top-level partitions before nested dissection
         * An empty graph returns immediately. A nonempty graph requires BELFEM_METIS.
         * STRUMPACK documents `--sp_enable_METIS_NodeNDP` as an option for improving orderings.
         */
        void
        metis_ndp( Graph & aGraph, const uint aNumPartitions );

//------------------------------------------------------------------------------

        void
        metis_partition(
            Graph & aGraph,
            const uint aNumPartitions,
            const bool aForceContinuousPartitions = true,
            Vector< proc_t > * aPartitions = nullptr );

//------------------------------------------------------------------------------

        string
        metis_status( const int aStatus );

//------------------------------------------------------------------------------
    }
}

#endif //BELFEM_FN_GRAPH_METIS_HPP
