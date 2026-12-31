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

        //! a doubled step with the slack of the save grid
        constexpr real gBdfJumpMax = gTimestepRatioMax * ( 1.0 + 2.0 * gTimestepGridSlack );

        //! BDF3, 4 and 5 are zero stable for all sequences of step ratios up to 1.6, 1.25 and 1.1044
        inline real
        bdf_ratio_max( const uint aScheme )
        {
            return aScheme == 5 ? 1.104 :
                   aScheme == 4 ? 1.249 : 1.599 ;
        }

        /**
         * A step ratio above bdf_ratio_max is a jump. It and the steps after it run at orders
         * 2, 2 ( BDF3 ), 2, 3, 3 ( BDF4 ), 2, 3, 4, 4 ( BDF5 ), or 1, 2, 3, 4 above gBdfJumpMax.
         * @param aOrder  order the history supports
         * @param aH      preceding steps, newest first; up to aOrder - 1 are read
         */
        inline uint
        bdf_order_after_jump( const uint aScheme, const uint aOrder, const real aDeltaTime, const Vector< real > & aH )
        {
            if ( aScheme < 3 )
            {
                return aOrder ;
            }

            const real tRatioMax = bdf_ratio_max( aScheme );
            real tStep = aDeltaTime ;
            for ( uint j = 1; j < aOrder; ++j )
            {
                const real tPrevious = aH( j - 1 );
                if ( tStep > tRatioMax * tPrevious )
                {
                    return tStep > gBdfJumpMax * tPrevious ? j : std::min( j + 1, aScheme - 1 );
                }
                tStep = tPrevious ;
            }
            return aOrder ;
        }

//------------------------------------------------------------------------------

        //! aAge and aTimeSinceCorner: time from the state and from the corner to the same later time.
        //! The slack covers the rounding of a few steps.
        inline bool
        is_before_corner( const real aAge, const real aTimeSinceCorner )
        {
            return aAge > ( 1.0 + 1e-14 ) * aTimeSinceCorner ;
        }

        /** Highest order, up to aOrder, whose states all lie at or after the last corner of a source.
         * @param aTimeSinceCorner  from the time at which the corner counts as reached to the start of the step
         * @param aH                preceding steps, newest first; up to aOrder - 1 are read */
        inline uint
        bdf_order_after_corner( const uint aOrder, const real aTimeSinceCorner, const Vector< real > & aH )
        {
            real tAge = 0.0 ;
            for ( uint j = 1; j < aOrder; ++j )
            {
                tAge += aH( j - 1 );
                if ( is_before_corner( tAge, aTimeSinceCorner ) )
                {
                    return j ;
                }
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

        inline real
        last_save_point( const real aTime, const real aSaveEvery )
        {
            return std::floor( aTime / aSaveEvery + gTimestepGridSlack );
        }

        //! true for the first state at a save point, false if the step passes it by twice the grid slack or more
        inline bool
        reaches_save_point( const real aStart, const real aEnd, const real aSaveEvery )
        {
            const real tPoint = last_save_point( aEnd, aSaveEvery );

            // twice the slack with which a step to a corner can pass the save point
            return tPoint > last_save_point( aStart, aSaveEvery )
                && aEnd / aSaveEvery - tPoint < 2.0 * gTimestepGridSlack ;
        }

//------------------------------------------------------------------------------

        //! first step after a corner, as a fraction of the wanted step
        constexpr real gCornerStepFraction = 0.1 ;

        /**
         * Divides the way to the next save point, corner of a source or end time into equal steps.
         * They can be shorter than the minimum timestep.
         * @param aLast        last accepted step, NaN if there is none
         * @param aSaveEvery   save interval, 0 if there is no save grid
         * @param aCorner      next corner, BELFEM_INFINITY if there is none
         */
        inline real
        divide_timestep(
                const real aTime,
                const real aWish,
                const real aLast,
                const real aDeltaTimeMax,
                const real aSaveEvery,
                const real aEndTime,
                const real aCorner = BELFEM_INFINITY )
        {
            real tStep = std::min( aWish, aDeltaTimeMax );
            if ( aLast > 0.0 )
            {
                tStep = std::min( tStep, gTimestepRatioMax * aLast );
            }

            real tTarget = aEndTime ;
            if ( aSaveEvery > 0.0 )
            {
                const real tSavePoint = aSaveEvery * ( last_save_point( aTime, aSaveEvery ) + 1.0 );

                // a save point within rounding of the end time is the end time
                if ( tSavePoint < aEndTime - gTimestepGridSlack * aSaveEvery )
                {
                    tTarget = tSavePoint ;
                }
            }

            // a corner and a save point this close together share one step, which must not end before the corner
            const real tSlack = gTimestepGridSlack * ( aSaveEvery > 0.0 ? std::min( tStep, aSaveEvery ) : tStep );
            if ( aCorner < tTarget - tSlack || ( tTarget < aEndTime && aCorner < tTarget + tSlack ) )
            {
                tTarget = aCorner < tTarget - tSlack ? aCorner : std::max( aCorner, tTarget );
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
