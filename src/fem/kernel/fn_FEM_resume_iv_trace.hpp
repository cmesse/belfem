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

#ifndef BELFEM_FN_FEM_RESUME_IV_TRACE_HPP
#define BELFEM_FN_FEM_RESUME_IV_TRACE_HPP

#include "typedefs.hpp"

namespace belfem
{
    namespace fem
    {
        //! significant digits of the trace
        constexpr int gIVTracePrecision = 16 ;

        //! Rank 0 only. Drops rows later than aTime and an unterminated last row. A file with another
        //! header or a row without a time is moved to the first free name aFilename.<n>.
        //! @return true to append, false to start a new file
        bool
        resume_iv_trace(
            const string & aFilename,
            const string & aHeader,
            const real     aTime );
    }
}

#endif // BELFEM_FN_FEM_RESUME_IV_TRACE_HPP
