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

#ifndef BELFEM_FN_IS_PROCESSED_MESH_HPP
#define BELFEM_FN_IS_PROCESSED_MESH_HPP

#include "typedefs.hpp"
#include "stringtools.hpp"

namespace belfem
{
    namespace mesh
    {
        //! Checks the extension only: .bfm or .hdf5 with any capitalization.
        inline bool
        is_processed_mesh( const string & aPath )
        {
            const string tType = string_to_lower( filetype( aPath ) );
            return tType == "bfm" || tType == "hdf5" ;
        }
    }
}

#endif
