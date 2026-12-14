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

#ifndef BELFEM_FN_EMBED_PYTHON_GUIDE_HPP
#define BELFEM_FN_EMBED_PYTHON_GUIDE_HPP

#include "typedefs.hpp"

namespace belfem
{
    class HDF5 ;

    namespace material
    {
//------------------------------------------------------------------------------

        /**
         * @brief Copy the Python database reader into a generated table.
         *
         * Stores `python/database/howtoread.py` from `gBelfemDataPath` in group
         * `python`, dataset `howtoread.py`. A missing guide is silently skipped.
         * The caller is responsible for the rank guard. This runs on rank 0 only.
         *
         * @param aFile   Open HDF5 database, positioned at the file root
         * @return        True if the guide was embedded. False if it was skipped.
         */
        bool
        embed_python_guide( HDF5 & aFile );

//------------------------------------------------------------------------------
    }
}
#endif //BELFEM_FN_EMBED_PYTHON_GUIDE_HPP
