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

#ifndef BELFEM_FN_CREATE_GLUE_POLY_HPP
#define BELFEM_FN_CREATE_GLUE_POLY_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "fn_Solve_Small.hpp"
namespace belfem
{
    namespace gastables
    {
        /**
         * this function creates the intermediate polynomials for cea
         */
        inline void
        create_glue_poly(
                const real          & aX,
                const real          & aDeltaX,
                const Vector <real> & aF,
                      Vector <real> & aC )
        {
            // solved in u = x / S and brought back, see create_truss_poly
            constexpr real S = 1024.0;

            const real ua = ( aX - aDeltaX ) / S;
            const real um = aX / S;
            const real ub = ( aX + aDeltaX ) / S;

            // value and slope at the left end, value in the middle, value and
            // slope at the right end
            real M[ 5 ][ 6 ] = {
                { ua*ua*ua*ua,     ua*ua*ua,     ua*ua,    ua,  1.0, aF( 0 ) },
                { 4.0*ua*ua*ua,    3.0*ua*ua,    2.0*ua,   1.0, 0.0, aF( 1 ) * S },
                { um*um*um*um,     um*um*um,     um*um,    um,  1.0, aF( 2 ) },
                { ub*ub*ub*ub,     ub*ub*ub,     ub*ub,    ub,  1.0, aF( 3 ) },
                { 4.0*ub*ub*ub,    3.0*ub*ub,    2.0*ub,   1.0, 0.0, aF( 4 ) * S } };

            real c[ 5 ];
            solve_small< 5 >( M, c );

            aC.set_size( 5 );
            aC( 0 ) = c[ 0 ] / ( S * S * S * S );
            aC( 1 ) = c[ 1 ] / ( S * S * S );
            aC( 2 ) = c[ 2 ] / ( S * S );
            aC( 3 ) = c[ 3 ] / S;
            aC( 4 ) = c[ 4 ];
        }
//------------------------------------------------------------------------------
    } /* namespace gastables */
} /* namespace belfem */

#endif //BELFEM_FN_CREATE_GLUE_POLY_HPP
