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
 * The transport current and defect share their timing in ramps.hpp.
 * Set `type : userdefined`, `units : A`, and `label : MyCurrent` in the deck's
 * current boundary condition. Set `file : src/build/userdefect.so`.
 */

#include <belfem_user_api>
#include "ramps.hpp"

using namespace belfem;

real my_current( const real t )
{
    return ramps::current( t );
}

// The name must be <label>_init, where <label> is the `label` key of the
// deck's current block.
extern "C" void MyCurrent_init( SourceFunction * source )
{
    source->set_user_defined( &my_current );
}
