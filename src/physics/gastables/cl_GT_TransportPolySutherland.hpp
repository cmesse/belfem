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

#ifndef BELFEM_CL_GT_TRANSPORTPOLYSUTHERLAND_HPP
#define BELFEM_CL_GT_TRANSPORTPOLYSUTHERLAND_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_GT_TransportPoly.hpp"

namespace belfem
{
    namespace gastables
    {
//------------------------------------------------------------------------------
        /**
         * Transport interval below the lowest tabulated one: Sutherland's law
         * (Sutherland 1893), X = beta T^(3/2) / ( T + S ), carried as ln X and
         * matched in value and slope n = d ln X / d ln T at the lower end T0.
         * Its use for conductivity and the C1 fit are choices of this class.
         *
         * Where S is not positive or is huge (n outside 1/2 .. 3/2 - MaxSlopeGap), the power
         * law X = X0 ( T / T0 )^n is used and mS = -1.
         *
         * Below mTFloor the value is frozen: Gas::remix_transport samples from
         * T = 0, where X = 0 would make the mixing rules 0/0.
         */
        class TransportPolySutherland: public TransportPoly
        {
            // ln beta, or ln X0 - n ln T0 for the power-law fallback
            real mLogBeta;

            // Sutherland temperature in K, or -1 for the power-law fallback
            real mS;

            // n = d ln X / d ln T at T0
            real mN;

            // K, min( MaxFloor, T0 / 2 )
            real mTFloor;

            // K, upper bound of mTFloor
            static constexpr real MaxFloor = 1.0;

            // the power law replaces Sutherland for n > 3/2 - MaxSlopeGap
            static constexpr real MaxSlopeGap = 1e-6;

            real
            log_law( const real T ) const;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            /**
             * @param aType      viscosity or conductivity (selects the unit scale)
             * @param aT0        lower end of the lowest tabulated interval, K, > 0
             * @param aRaw0      ln X at aT0 in the units of the tabulated data
             * @param aDRaw0     d ln X / dT at aT0
             */
            TransportPolySutherland(
                    const enum TransportPolyType aType,
                    const real aT0,
                    const real aRaw0,
                    const real aDRaw0 );

//------------------------------------------------------------------------------

            ~TransportPolySutherland() = default;

//------------------------------------------------------------------------------

            real
            rawpoly( const real T ) const;

//------------------------------------------------------------------------------

            real
            drawpoly( const real T ) const;

//------------------------------------------------------------------------------

            real
            ddrawpoly( const real T ) const;

//------------------------------------------------------------------------------

            real
            sutherland_temperature() const;

//------------------------------------------------------------------------------
        };

//------------------------------------------------------------------------------

        inline real
        TransportPolySutherland::sutherland_temperature() const
        {
            return mS;
        }

//------------------------------------------------------------------------------
    } /* namespace gastables */
} /* namespace belfem */
#endif //BELFEM_CL_GT_TRANSPORTPOLYSUTHERLAND_HPP
