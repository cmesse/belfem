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
         * The transport interval below the lowest tabulated one.
         *
         * Sutherland's law (Sutherland 1893),
         *
         *     X = beta T^(3/2) / ( T + S ),
         *
         * carried, like the CEA intervals, as ln X:
         *
         *     ln X = ln beta + 3/2 ln T - ln( T + S ).
         *
         * Sutherland derived it for the viscosity. Using the same form for the
         * thermal conductivity, and fixing beta and S by a C1 match instead of
         * by measurement, are choices of this class, not of the paper: beta and
         * S are matched to the value and the slope n = d ln X / d ln T of the
         * lowest tabulated interval at its lower end T0,
         *
         *     S = T0 / ( 3/2 - n ) - T0,    ln beta = ln X0 - 3/2 ln T0 + ln( T0 + S ).
         *
         * S > 0 needs 1/2 < n < 3/2. Outside that range, and within MaxSlopeGap
         * of 3/2 where S overflows, the interval is the power law
         * X = X0 ( T / T0 )^n, also matched in value and slope; mS then holds
         * the sentinel -1 and the formulas switch to it.
         *
         * Below mTFloor = min( 1 K, T0 / 2 ) the interval holds its value at
         * mTFloor, with zero slope. Both laws give X( 0 ) = 0, but
         * Gas::remix_transport samples the mixture from T = 0 and the mixing
         * rules divide species values by each other: a zero there is 0/0, and
         * the coupled spline solve spreads the NaN to every temperature. The
         * slope therefore steps at mTFloor, far below gTmin = 100 K.
         *
         * The tangent of ln X in T that this class replaces made X an
         * exponential in T that stays near X0 at T -> 0, several times too high
         * well below T0.
         */
        class TransportPolySutherland: public TransportPoly
        {
            // ln beta, or ln X0 - n ln T0 for the power-law fallback
            real mLogBeta;

            // Sutherland temperature in K, or -1 for the power-law fallback
            real mS;

            // slope n = d ln X / d ln T at T0 (used by the fallback)
            real mN;

            // K; below it the interval is constant (see the class comment)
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

            /**
             * Sutherland temperature S in K; -1 if the power-law fallback is used.
             */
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
