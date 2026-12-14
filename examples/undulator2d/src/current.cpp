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

using namespace belfem;

// =============================================================================
// User defined source functions
// =============================================================================
// Define your source function here.

/**
 * @brief Trapezoidal transport current: ramp up, flat top, ramp down, off.
 * @param t time (s)
 * @return current value (A)
 */
real my_current(const real t)
{
    if (t < 300)
    {
        return 700*t/300 ;
    }
    else if ( t< 600 )
    {
        return 700;
    }
    else if (t < 900)
    {
        return -700*t/300 + 2100 ;
    }
    else
    {
        return 0 ;
    }
}

/**
 * @brief The same waveform with the opposite polarity, for the return legs.
 * @param t time (s)
 * @return current value (A)
 */
real my_current_reverse(const real t)
{
    if (t < 300)
    {
        return -700*t/300 ;
    }
    else if ( t< 600 )
    {
        return -700;
    }
    else if (t < 900)
    {
        return -(-700*t/300 + 2100) ;
    }
    else
    {
        return 0 ;
    }
}

// The loader calls `extern "C" void <SourceName>_init(SourceFunction* source)`.
// `<SourceName>` is the deck's `label`, the second argument to `read_user_defined()`.

extern "C" void MyCurrent_init(SourceFunction* source)
{

    source->set_user_defined(&my_current);

}

extern "C" void MyCurrent_reverse_init(SourceFunction* source)
{

    source->set_user_defined(&my_current_reverse);

}
