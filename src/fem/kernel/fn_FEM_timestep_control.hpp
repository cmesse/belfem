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

#ifndef BELFEM_FN_FEM_TIMESTEP_CONTROL_HPP
#define BELFEM_FN_FEM_TIMESTEP_CONTROL_HPP

#include <algorithm>
#include <cmath>
#include <limits>

#include "typedefs.hpp"
#include "cl_Vector.hpp"

namespace belfem
{
    namespace fem
    {
//------------------------------------------------------------------------------

        constexpr real gTimestepRatioMax = 2.0 ;

        //! relative tolerance for times on the save grid and for step counts
        constexpr real gTimestepGridSlack = 1e-6 ;

//------------------------------------------------------------------------------

        /**
         * Growth factor per accepted step. BDF2 to BDF5 lose zero stability at steady ratios of
         * 2.414, 1.618, 1.280 and 1.127 ( Hairer et al. 1993, §III.5, Exercise 2 )
         */
        inline real
        timestep_growth_limit( const uint aOrder )
        {
            return aOrder >= 5 ? 1.1 :
                   aOrder == 4 ? 1.2 :
                   aOrder == 3 ? 1.4 : 1.5 ;
        }

//------------------------------------------------------------------------------

        //! BDF5 is zero stable for all sequences of step ratios up to 1.1044
        constexpr real gBdf5RatioMax = 1.104 ;

        //! a doubled step with the slack of the save grid
        constexpr real gBdf5JumpMax = gTimestepRatioMax * ( 1.0 + 2.0 * gTimestepGridSlack );

        /**
         * A step ratio above gBdf5RatioMax is a jump. It and the next three steps run at orders
         * 2, 3, 4, 4, or 1, 2, 3, 4 if the step is more than doubled.
         * @param aH  preceding steps, newest first; up to aOrder - 1 are read
         */
        inline uint
        bdf5_order_after_jump( const uint aOrder, const real aDeltaTime, const Vector< real > & aH )
        {
            real tStep = aDeltaTime ;
            for ( uint j = 1; j < aOrder; ++j )
            {
                const real tPrevious = aH( j - 1 );
                if ( tStep > gBdf5RatioMax * tPrevious )
                {
                    return tStep > gBdf5JumpMax * tPrevious ? j : std::min( j + 1, 4u );
                }
                tStep = tPrevious ;
            }
            return aOrder ;
        }

//------------------------------------------------------------------------------

        /**
         * The wish grows only after fewer than half of the allowed iterations ( Messe et al. 2023, §4 ).
         * The cap of twice the step taken prevents a row of doublings after a very short step;
         * BDF4 and BDF5 are unstable on such a row.
         */
        inline real
        grow_timestep(
                const real aWish,
                const real aStep,
                const uint aNumIterations,
                const uint aMaxNumIterations,
                const uint aOrder,
                const bool aHold,
                const real aDeltaTimeMax )
        {
            const real tWish = aHold || 2 * aNumIterations >= aMaxNumIterations ?
                aWish : std::min( timestep_growth_limit( aOrder ) * aWish, aDeltaTimeMax );

            return std::min( tWish, gTimestepRatioMax * aStep );
        }

//------------------------------------------------------------------------------

        /**
         * Divides the way to the next save point or the end time into equal steps.
         * They can be shorter than the minimum timestep.
         * @param aLast        last accepted step, NaN if there is none
         * @param aSaveEvery   save interval, 0 if there is no save grid
         */
        inline real
        divide_timestep(
                const real aTime,
                const real aWish,
                const real aLast,
                const real aDeltaTimeMax,
                const real aSaveEvery,
                const real aEndTime )
        {
            real tStep = std::min( aWish, aDeltaTimeMax );
            if ( aLast > 0.0 )
            {
                tStep = std::min( tStep, gTimestepRatioMax * aLast );
            }

            real tTarget = aEndTime ;
            if ( aSaveEvery > 0.0 )
            {
                const real tSavePoint = aSaveEvery
                    * ( std::floor( aTime / aSaveEvery + gTimestepGridSlack ) + 1.0 );

                // a save point within rounding of the end time is the end time
                if ( tSavePoint < aEndTime - gTimestepGridSlack * aSaveEvery )
                {
                    tTarget = tSavePoint ;
                }
            }

            const real tWay = tTarget - aTime ;
            if ( tWay <= 0.0 )
            {
                return tStep ;
            }

            const real tCount = std::ceil( tWay / tStep - gTimestepGridSlack );
            if ( tCount > 1.0 )
            {
                // the count can overflow if no end time is set
                return std::isfinite( tCount ) ? tWay / tCount : tStep ;
            }

            // time + step must not round to a value below the end time, or the run takes one more step
            return aTime + tWay < tTarget ?
                   std::nextafter( tWay, std::numeric_limits< real >::max() ) : tWay ;
        }

//------------------------------------------------------------------------------

        //! the last thermal substep takes the whole rest of the way to the magnetic time
        inline real
        land_substep( const real aTime, const real aTarget, const real aSubstep )
        {
            const real tWay = aTarget - aTime ;

            // the clock resolves such a substep to no better than about 1 %
            const bool tIsLost = aSubstep < 100.0 * std::numeric_limits< real >::epsilon() * aTime ;

            // 1.5: the way is a whole number of substeps up to the rounding of the clock
            return tIsLost || tWay < 1.5 * aSubstep ? tWay : aSubstep ;
        }

//------------------------------------------------------------------------------
    }
}

#endif //BELFEM_FN_FEM_TIMESTEP_CONTROL_HPP
