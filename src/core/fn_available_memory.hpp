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

#ifndef BELFEM_FN_AVAILABLE_MEMORY_HPP
#define BELFEM_FN_AVAILABLE_MEMORY_HPP

#include <cstddef>

namespace belfem
{
//------------------------------------------------------------------------------

    /**
     * Estimate of available memory in bytes, or 0 when it cannot be established.
     * Linux uses MemAvailable (/proc/meminfo, kB), which includes reclaimable page
     * cache, capped by cgroup headroom through all ancestors. The cgroup files are
     * memory.max and memory.current in v2, memory.limit_in_bytes and
     * memory.usage_in_bytes in v1. A reached or exceeded limit reports 1 byte
     * to keep 0 for unknown. Darwin uses Mach host statistics, free plus inactive
     * pages. Other platforms return 0.
     *
     * Intended for one-off setup queries because it reads system files.
     */
    std::size_t
    available_memory();

//------------------------------------------------------------------------------
}

#endif //BELFEM_FN_AVAILABLE_MEMORY_HPP
