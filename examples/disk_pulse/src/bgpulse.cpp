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
 * Background-field pulse for the disk magnetization experiment. Screening currents keep
 * circulating after the applied field is gone, so the disk stays magnetized.
 * The function returns flux density in tesla (`units : T ;`). BELFEM converts it to
 * the field strength the weak form imposes, H = B/mu0.
 */

#include <belfem_user_api>

#include <cmath>

using namespace belfem;

namespace
{
    const real gB0    = 1.0 ;      // plateau flux density          [ T ]
    const real gTUp   = 0.100 ;    // centre of the rise            [ s ]
    const real gTDown = 0.200 ;    // centre of the fall            [ s ]
    const real gTau   = 0.010 ;    // 10-90% transition ~ 4.4*gTau  [ s ]

    /**
     * logistic step, 0 -> 1, centred on t0
     */
    inline real
    sigmoid( const real t, const real t0, const real tau )
    {
        return 1.0 / ( 1.0 + std::exp( - ( t - t0 ) / tau ) );
    }
}

/**
 * @brief applied background flux density
 * @param t time (s)
 * @return  flux density (T)
 *
 * A finite transition keeps the current density slightly above Jc during the sweep
 * (Iwasa 2009, Sec. 5.2, and Russenschuck 2010, Sec. 16.1).
 * The 10-90% transition takes 44 ms. The plateau reaches 0.9866*B0.
 * The disk keeps a remanent magnetization after the field returns to zero
 * (Iwasa 2009, Eqs. 5.6-5.7, gives -M = Hp/2 for a Bean slab).
 */
real background_pulse( const real t )
{
    return gB0 * (   sigmoid( t, gTUp,   gTau )
                   - sigmoid( t, gTDown, gTau ) );
}

extern "C" void BgPulse_init( SourceFunction * source )
{
    source->set_user_defined( &background_pulse );
}
