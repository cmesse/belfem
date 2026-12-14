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

/*
 * Copy and modify this template for your own dynamically loaded sources.
 * Copy UserLibraryTemplate.cmake as CMakeLists.txt and set BELFEM_DIR and the library name.
 * Build with `mkdir build && cd build && cmake .. && make`.
 */

#include <belfem_user_api>

#include "user_table.hpp"

using namespace belfem;

// =============================================================================
// User defined source functions
// =============================================================================
// Define your source function here.

/**
 * @brief Custom current source with interpolation from data file
 * @param t time (s)
 * @return interpolated current value (A)
 */
real my_current(const real t)
{
    // Transport current as measured, tabulated against time in seconds.
    static usermat::Table tTable( "I_vs_t_regular_smooth.txt" ) ;

    return tTable( t ) ;
}

// The loader calls `extern "C" void <SourceName>_init(SourceFunction* source)`.
// `<SourceName>` is the deck's `label`, the second argument to `read_user_defined()`.

extern "C" void MyCurrent_init(SourceFunction* source)
{

    source->set_user_defined(&my_current);

}
