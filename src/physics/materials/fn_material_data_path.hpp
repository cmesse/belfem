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

#ifndef BELFEM_FN_MATERIAL_DATA_PATH_HPP
#define BELFEM_FN_MATERIAL_DATA_PATH_HPP

#include "typedefs.hpp"

namespace belfem
{
    namespace material
    {
        /**
         * Return the material subdirectory of gBelfemDataPath, or an empty string if it is empty.
         * Communicator::set_globals() uses $BELFEM_DATA and falls back to the compiled-in
         * install data directory on an installed tree when the environment is silent.
         */
        string
        data_path();

        /**
         * A local copy in the run directory overrides the shared database. Below data_path(),
         * belfem::search_data_file() tries the same relative path and then the name alone.
         * If nothing is found, aFile is returned unchanged so the opener reports the original name.
         */
        string
        data_file( const string & aFile );

    }
}
#endif //BELFEM_FN_MATERIAL_DATA_PATH_HPP
