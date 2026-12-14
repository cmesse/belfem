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
 * Copy and modify this template for your own dynamically loaded defects.
 * Copy UserMaterialTemplate.cmake as CMakeLists.txt and set BELFEM_DIR and the material name.
 * Build with `mkdir build && cd build && cmake .. && make`.
 */

#include <belfem_user_api>

using namespace belfem;

// =============================================================================
// User defined defect functions
// =============================================================================
// Define your defect function here. The first parameter must

// In tape.geo, x runs along the 12.5 mm tape and y runs across its 4 mm width.
// The refined ellipse extends 1.618 mm in x and 1.8 mm in y from its center,
// with tapeResolutionQuench = 0.0438 mm.
// At 77 K the defect reduces the effective critical current from 135 A to 80 A
// against a transport current of 137 A.
// The 2 mm defect exceeds twice the minimum propagating zone of about 0.95 mm.
real my_defect(const real x, const real y, const real z, const real t)
{
    const real depth = 0.1 ;
    const real ax    = 1.0e-3 ;   // 2.0 mm along the tape, > 2x the MPZ
    const real ay    = 0.9e-3 ;   // blocks 1.8 mm of the 4 mm width
    const real w     = 0.2e-3 ;   // erf edge 0.47 mm ~ 10.6 elements

    const real x0 = 0.0 ;
    const real y0 = 0.0 ;

    // Holding off to 20 ms lets the current distribution settle before the defect starts.
    // The current plateau in data/I_vs_t_regular_smooth.txt runs from about 5 to 155 ms.
    // The quintic smoothstep is C2. A cubic ramp's curvature jump costs the fifth-order
    // backward differentiation formula an order.
    const real tOn   = 20.0e-3 ;
    const real tRamp =  5.0e-3 ;

    real s = ( t - tOn ) / tRamp ;
    s = s < 0.0 ? 0.0 : ( s > 1.0 ? 1.0 : s ) ;
    s = s * s * s * ( s * ( 6.0 * s - 15.0 ) + 10.0 ) ;

    // smoothed top hat: ~1 inside, ~0 outside, exactly 0.5 at +-a
    const real bx = 0.5 * ( std::erf( ( x - x0 + ax ) / w )
                          - std::erf( ( x - x0 - ax ) / w ) ) ;
    const real by = 0.5 * ( std::erf( ( y - y0 + ay ) / w )
                          - std::erf( ( y - y0 - ay ) / w ) ) ;

    return 1.0 - s * ( 1.0 - depth ) * bx * by ;

}

// =============================================================================
// DEFECT INITIALIZATION FUNCTION
// =============================================================================
// This function is called when the defect is loaded. The function name
// must be: extern "C" void <DefectName>_init(Material* mat)
// where <DefectName> matches the second argument in read_defect()

extern "C" void MyDefect_init(Material* mat)
{

    mat->set_user_defined_defect(&my_defect);

}
