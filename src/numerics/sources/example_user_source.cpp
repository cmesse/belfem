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
 * Example user-defined source function for BELFEM.
 * A source function maps time to a scalar excitation (transport current in A
 * or applied flux density in T, depending on the deck). The signature is real (const real t).
 *
 * Copy UserLibraryTemplate.cmake to your directory as CMakeLists.txt.
 * Set BELFEM_DIR and the library name, then run mkdir build && cd build && cmake .. && make.
 *
 * See examples/disk_pulse/src/bgpulse.cpp for an analytic waveform and
 * examples/tape_quench_usermat/src/current.cpp for a measured table.
 */

#include <belfem_user_api>

#include <algorithm>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace belfem;

// =============================================================================
// User defined source functions
// =============================================================================
// Define your source function here.

// The table directory is compiled in from USER_DATA_DIR in UserLibraryTemplate.cmake,
// so the plugin works regardless of the directory the solver is launched from.
// Deriving the path from __FILE__ bakes the source directory into the binary.
#ifndef BELFEM_USER_DATA_DIR
#error "BELFEM_USER_DATA_DIR is not set -- see target_compile_definitions in UserLibraryTemplate.cmake"
#endif

/**
 * @brief Custom current source with interpolation from data file
 * @param t time (s)
 * @return interpolated current value (A)
 * The two-column (time, value) text table is read on the first call and retained
 * while the plugin remains loaded. Arguments outside the sampled range are clamped
 * to the end values.
 */
real my_current(const real t)
{
    // Static state, loaded once. A source function is called on every
    // Newton iteration of every timestep, so re-reading the file here would
    // dominate the run.
    static std::vector<real> time_data;
    static std::vector<real> current_data;
    static bool data_loaded = false;

    if (!data_loaded)
    {
        const std::string filename =
                std::string(BELFEM_USER_DATA_DIR) + "my_source.txt";

        std::ifstream file(filename);

        BELFEM_ERROR(file.is_open(),
                     "user source: cannot open %s", filename.c_str());

        std::string line;
        real time_val, current_val;

        while (std::getline(file, line))
        {
            std::istringstream iss(line);
            if (iss >> time_val >> current_val)
            {
                time_data.push_back(time_val);
                current_data.push_back(current_val);
            }
        }

        file.close();
        data_loaded = true;

        BELFEM_ERROR(!time_data.empty(),
                     "user source: no data loaded from %s", filename.c_str());
    }

    // Handle boundary cases
    if (t <= time_data.front())
    {
        return current_data.front();
    }
    if (t >= time_data.back())
    {
        return current_data.back();
    }

    // Find the interval containing t using binary search
    auto it = std::lower_bound(time_data.begin(), time_data.end(), t);
    size_t idx = std::distance(time_data.begin(), it);

    // Linear interpolation
    real t0 = time_data[idx - 1];
    real t1 = time_data[idx];
    real I0 = current_data[idx - 1];
    real I1 = current_data[idx];

    real alpha = (t - t0) / (t1 - t0);
    return I0 + alpha * (I1 - I0);
}

// When the source is loaded, BELFEM calls extern "C" void <SourceName>_init(SourceFunction*).
// <SourceName> is the deck label passed as the second argument of
// SourceFunction::read_user_defined().
//
// The deck's file path is resolved in this order.
// 1. The path as written, relative to the run directory or absolute.
// 2. The same relative path under gBelfemDataPath/material.
// 3. For a path containing a slash, the file name alone under that directory.
// 4. The path as written is passed to dlopen().
// dlopen() searches $LD_LIBRARY_PATH only for a slashless name.

extern "C" void MyCurrent_init(SourceFunction* source)
{

    source->set_user_defined(&my_current);

}
