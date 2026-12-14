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

#ifndef BELFEM_FN_GRAPH_SPFA_HPP
#define BELFEM_FN_GRAPH_SPFA_HPP

#include <cstdint>

#include "typedefs.hpp"
#include "cl_Cell.hpp"

namespace belfem
{
    namespace graph
    {
//------------------------------------------------------------------------------

        /**
         * Feasibility solver for theta(head(a)) - theta(tail(a)) <= weight(a) for every arc a.
         * Uses queue-based Bellman-Ford-Moore with a breadth-first spanning forest warm start.
         * Only off-tree violations need relaxing. Periodic scans of the predecessor graph
         * detect strictly negative cycles as proof of infeasibility.
         *
         * Vertices are addressed by index in [0, aNumVertices). Vertices in no arc stay at
         * theta = 0. The constraints are shift-invariant.
         *
         * @param aTheta          One feasible potential per vertex, valid only on success
         * @param aNegativeCycle  Arc indices of one negative cycle, in cycle order, on failure
         * @return True if the system is feasible, false if a negative cycle exists.
         */
        bool
        spfa_difference_constraints(
                const index_t           aNumVertices,
                const Cell< index_t > & aArcTails,
                const Cell< index_t > & aArcHeads,
                const Cell< int64_t > & aArcWeights,
                Cell< int64_t >       & aTheta,
                Cell< index_t >       & aNegativeCycle );

//------------------------------------------------------------------------------
    }
}
#endif //BELFEM_FN_GRAPH_SPFA_HPP
