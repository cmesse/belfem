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

#ifndef BELFEM_FN_COATING_TRACE_HPP
#define BELFEM_FN_COATING_TRACE_HPP

#include <utility>

#include "typedefs.hpp"
#include "cl_Mesh.hpp"

namespace belfem
{
    namespace mesh
    {
//------------------------------------------------------------------------------

        //! covers all coating walls; mixed or unsupported constraints give Other
        enum class CoatingTrace
        {
            None  = 0,   // no walls
            Free  = 1,
            Tied  = 2,   // each outer edge hangs on the bottom rim edge of its station, weight +1
            Other = 3
        };

        //! True by default, not a deck key. False leaves the outer edges free, for comparisons.
        //! Set the same value on every rank before constructing the factory.
        bool &
        tie_coating_trace();

        CoatingTrace
        coating_trace( Mesh * aMesh );

        /**
         * Call on rank 0 after all edge sources are final. Aborts if the walls disagree with
         * the switch, or if the bottom and top rim edge of a tied wall resolve to other sources.
         *
         * @return the number of tied rim edges, and how many of them hold a cut unknown. The
         *         magnetic kernel removes the cuts from the nodes; the second number is zero then.
         */
        std::pair< index_t, index_t >
        check_coating( Mesh * aMesh, const string & aLabel );

//------------------------------------------------------------------------------
    }
}

#endif //BELFEM_FN_COATING_TRACE_HPP
