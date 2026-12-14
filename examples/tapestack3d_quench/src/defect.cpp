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
 * The deck loads `src/build/userdefect.so` with `label : MyDefect` under
 * `materials { ybco { defect { ... } } }`.
 * The function returns the critical current density multiplier at (x, y, z, t).
 * A value of 1 means intact. A value of gDepth means fully degraded.
 */

#include <belfem_user_api>
#include "ramps.hpp"

using namespace belfem;

// In tapestack3d.geo, eight tapes at 0.1 mm spacing span y = -0.35 to +0.35 mm.
// The y gate lies halfway between the top tape at +0.35 mm and its neighbor
// at +0.25 mm. The defect is centered away from the periodic end planes
// and leaves both tape edges (|x| = 2 mm) above 99% of their critical current density.

namespace
{
    constexpr real gX0     = 0.0e-3 ;
    constexpr real gZ0     = 5.0e-3 ;

    constexpr real gYGate  = 0.3e-3 ;   // tapes with y > gYGate carry the defect

    constexpr real gRadius = 1.5e-3 ;
    constexpr real gEdge   = 0.3e-3 ;

    constexpr real gDepth  = 0.1 ;      // jc multiplier inside the defect
}

real my_defect( const real x, const real y, const real z, const real t )
{
    if( y < gYGate ) return 1.0 ;       // all tapes below the top one are intact

    const real dx = x - gX0 ;
    const real dz = z - gZ0 ;

    const real r  = std::sqrt( dx * dx + dz * dz );

    // smoothed disk indicator: 0.5 on r = gRadius, ~1 inside, ~0 outside
    const real disk = 0.5 * ( 1.0 - std::erf( ( r - gRadius ) / gEdge ) );

    return 1.0  - ramps::defect_switch( t ) * ( 1.0 - gDepth ) * disk ;
}

// =============================================================================
// DEFECT INITIALIZATION FUNCTION
// =============================================================================
// Called when the defect is loaded. The name must be <label>_init, where
// <label> is the `label` key of the deck's defect block.

extern "C" void MyDefect_init( Material * mat )
{
    mat->set_user_defined_defect( &my_defect );
}
