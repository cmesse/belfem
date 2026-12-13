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

#ifndef BELFEM_FN_IF_PYRAMID_COLLAPSE_HPP
#define BELFEM_FN_IF_PYRAMID_COLLAPSE_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"

namespace belfem
{
    namespace fem
    {
//------------------------------------------------------------------------------

        /**
         * the coordinates in which the pyramid functions are polynomials:
         * a = xi / t, b = eta / t, t = 1 - zeta, with |a|, |b| <= 1 in the element.
         *
         * At the apex ( t = 0 ) a and b are set to zero. The functions do not
         * depend on that choice there; their first derivatives do, and take
         * the limit along the axis of the pyramid.
         */
        inline void
        pyramid_collapse( const Vector< real > & aXi, real & aA, real & aB, real & aT )
        {
            aT = 1.0 - aXi( 2 );

            if ( aT != 0.0 )
            {
                aA = aXi( 0 ) / aT ;
                aB = aXi( 1 ) / aT ;
            }
            else
            {
                aA = 0.0 ;
                aB = 0.0 ;
            }
        }

//------------------------------------------------------------------------------
    }
}

#endif //BELFEM_FN_IF_PYRAMID_COLLAPSE_HPP
