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

#include <algorithm>
#include <cmath>

#include "assert.hpp"
#include "cl_GT_TransportPolySutherland.hpp"

namespace belfem
{
    namespace gastables
    {
//------------------------------------------------------------------------------

        TransportPolySutherland::TransportPolySutherland(
                const enum TransportPolyType aType,
                const real aT0,
                const real aRaw0,
                const real aDRaw0 ) :
                TransportPoly( aType, 0.0, aT0, Vector< real >( 1, 0.0 ), TransportPolyKind::SUTHERLAND )
        {
            // checked before any logarithm of it is taken
            BELFEM_ERROR( aT0 > 0.0,
                "the lowest transport interval must start above 0 K, not at %f K", aT0 );

            // slope n = d ln X / d ln T at T0
            mN = aT0 * aDRaw0;

            // S > 0 needs 1/2 < n < 3/2; close to 3/2, S = T0 / ( 3/2 - n ) - T0
            // overflows, and the power law is the limit of the law there
            const bool tSutherland = mN > 0.5 && mN < 1.5 - MaxSlopeGap;
            mS = tSutherland ? aT0 / ( 1.5 - mN ) - aT0 : -1.0;
            mLogBeta = tSutherland ?
                       aRaw0 - 1.5 * std::log( aT0 ) + std::log( aT0 + mS ) :
                       aRaw0 - mN * std::log( aT0 );

            // below the floor the interval is constant (see the class comment)
            mTFloor = std::min( MaxFloor, 0.5 * aT0 );
        }

//------------------------------------------------------------------------------

        real
        TransportPolySutherland::log_law( const real T ) const
        {
            return mS > 0.0 ?
                   mLogBeta + 1.5 * std::log( T ) - std::log( T + mS ) :
                   mLogBeta + mN * std::log( T );
        }

//------------------------------------------------------------------------------

        real
        TransportPolySutherland::rawpoly( const real T ) const
        {
            return this->log_law( T < mTFloor ? mTFloor : T );
        }

//------------------------------------------------------------------------------

        real
        TransportPolySutherland::drawpoly( const real T ) const
        {
            if ( T < mTFloor )
            {
                return 0.0;
            }
            return mS > 0.0 ?
                   1.5 / T - 1.0 / ( T + mS ) :
                   mN / T;
        }

//------------------------------------------------------------------------------

        real
        TransportPolySutherland::ddrawpoly( const real T ) const
        {
            if ( T < mTFloor )
            {
                return 0.0;
            }
            return mS > 0.0 ?
                   -1.5 / ( T * T ) + 1.0 / ( ( T + mS ) * ( T + mS ) ) :
                   -mN / ( T * T );
        }

//------------------------------------------------------------------------------
    } /* namespace gastables */
} /* namespace belfem */
