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

#ifndef BELFEM_CL_GT_TRANSPORTPOLY_HPP
#define BELFEM_CL_GT_TRANSPORTPOLY_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"

namespace belfem
{
    namespace gastables
    {
        struct TestAccess ;

//------------------------------------------------------------------------------

        enum class TransportPolyType
        {
            VISCOSITY,
            CONDUCTIVITY,
            UNDEFINED
        };

//------------------------------------------------------------------------------

        enum class TransportPolyKind
        {
            DEFAULT,
            CUSTOM,
            GLUE,
            EMPTY,
            SUTHERLAND,
            UNDEFINED
        };
//------------------------------------------------------------------------------

        /**
         * One temperature interval of the transport description of a species.
         * rawpoly() evaluates ln(X) = A ln T + B/T + C/T^2 + D (NASA RP-1311, Eq. (5.1)).
         * eval() converts X from micropoise to Pa s with 1e-7, or from microwatts per
         * centimeter kelvin to W/(m K) with 1e-4, according to mType.
         * @ingroup grp_physics_gastables
         * @see @ref physics_gastables_gastables_usage_guide
         */
        class TransportPoly
        {
//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------
            const TransportPolyType mType;
            const TransportPolyKind mKind ;

            // unit scale
            const real mScale;

            // minimum temperature
            real mTmin;

            // maximum temperature
            real mTmax;

            // coefficients
            const Vector <real> mCoefficients;

            //! the unit tests define this struct; whoever defines it reaches every member
            friend struct TestAccess ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            TransportPoly(
                    const enum TransportPolyType aType,
                    const real aTmin,
                    const real aTmax,
                    const Vector <real> & aCoefficients,
                    const TransportPolyKind aKind = TransportPolyKind::DEFAULT );

            virtual ~TransportPoly() = default;

//------------------------------------------------------------------------------

            virtual real
            rawpoly( const real T ) const;

//------------------------------------------------------------------------------

            virtual real
            drawpoly( const real T ) const;

//------------------------------------------------------------------------------

            virtual real
            ddrawpoly( const real T ) const;

//------------------------------------------------------------------------------

            virtual real
            eval( const real T ) const;

//------------------------------------------------------------------------------

            virtual real
            deval( const real T ) const;

//------------------------------------------------------------------------------

            virtual real
            ddeval( const real T ) const;

//------------------------------------------------------------------------------

            inline const real &
            T_min() const;

//------------------------------------------------------------------------------

            inline const real &
            T_max() const;

//------------------------------------------------------------------------------

            TransportPolyType
            type() const;

//------------------------------------------------------------------------------

            void
            set_T_min( const real aTmin );

//------------------------------------------------------------------------------

            void
            set_T_max( const real aTmax );

//------------------------------------------------------------------------------

            TransportPolyKind
            kind() const ;

//------------------------------------------------------------------------------
        };
//------------------------------------------------------------------------------

        const real &
        TransportPoly::T_min() const
        {
            return mTmin;
        }

//------------------------------------------------------------------------------

        const real &
        TransportPoly::T_max() const
        {
            return mTmax;
        }
//------------------------------------------------------------------------------
        inline TransportPolyType
        TransportPoly::type() const
        {
            return mType;
        }

//------------------------------------------------------------------------------

        inline TransportPolyKind
        TransportPoly::kind() const
        {
            return mKind ;
        }


//------------------------------------------------------------------------------
    } /* namespace gastables */
} /* namespace belfem */
#endif //BELFEM_CL_GT_TRANSPORTPOLY_HPP
