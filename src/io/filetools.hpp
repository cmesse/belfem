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

#ifndef BELFEM_FILE_TOOLS_HPP
#define BELFEM_FILE_TOOLS_HPP

#include <cstdio>
#include <fstream>
#include <string>

#include "stringtools.hpp"

//------------------------------------------------------------------------------
namespace belfem
{
//------------------------------------------------------------------------------

    enum class FileMode
    {
        NEW,
        OPEN_RDONLY,
        OPEN_RDONLY_PARALLEL,
        OPEN_RDWR
    };

//------------------------------------------------------------------------------

    /**
     * this function tests if a file exists
     * @param aPath
     * @return
     */
    bool
    file_exists( const std::string & aPath );

//------------------------------------------------------------------------------

    /**
     * this function takes a path and makes it parrallel
     */
    std::string
    make_path_parallel( const std::string & aPath );

//------------------------------------------------------------------------------

    /**
     * Resolve a data file named in an input file. The run directory always wins.
     * Next search below aSubDirectory of the shared data directory, first under the
     * same relative path and then by name alone.
     *
     * If nothing is found, aFile is returned unchanged for diagnostics and plugin
     * resolution through dlopen().
     *
     * Communicator::set_globals() sets gBelfemDataPath from $BELFEM_DATA, with an existing
     * BELFEM_INSTALL_DATADIR as the fallback. The application may also set the root.
     * An empty root skips both fallbacks. An empty aSubDirectory searches the root itself.
     */
    std::string
    search_data_file( const std::string & aFile,
                      const std::string & aSubDirectory );

//------------------------------------------------------------------------------
} /* namespace belfem */
//------------------------------------------------------------------------------
#endif //BELFEM_FILE_TOOLS_HPP
