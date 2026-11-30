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

#ifndef BELFEM_FN_CREATE_CUBE_HPP
#define BELFEM_FN_CREATE_CUBE_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "fn_Solve_Small.hpp"
namespace belfem
{

    /**
     * create a polynomial so that
     * f = a*x^3 + b*x^2 + c*x + d
     * @tparam T
     * @param aX = { x0, x1 }
     * @param aF = { f0, dfdx0, f1, dfdx1 }
     * @param aC = { a, b, c, d }
     */
    template < typename  T >
    void
    create_truss_poly(
            const Vector< T > & aX,
            const Vector< T > & aF,
                  Vector< T > & aC )
    {
        // the conditions are solved in u = x / S, and the coefficients brought
        // back to x. A closed formula in x loses the digits of ( x / dx )^3 to
        // cancellation; S is a power of two, so the way back is exact
        constexpr real S = 1024.0;

        const real u0 = aX( 0 ) / S;
        const real u1 = aX( 1 ) / S;
        const real e0 = aF( 1 ) * S;
        const real e1 = aF( 3 ) * S;

        real M[ 4 ][ 5 ] = {
            { u0 * u0 * u0,   u0 * u0,  u0,  1.0, ( real ) aF( 0 ) },
            { u1 * u1 * u1,   u1 * u1,  u1,  1.0, ( real ) aF( 2 ) },
            { 3.0 * u0 * u0,  2.0 * u0, 1.0, 0.0, e0 },
            { 3.0 * u1 * u1,  2.0 * u1, 1.0, 0.0, e1 } };

        real c[ 4 ];
        solve_small< 4 >( M, c );

        aC.set_size( 4 );
        aC( 0 ) = c[ 0 ] / ( S * S * S );
        aC( 1 ) = c[ 1 ] / ( S * S );
        aC( 2 ) = c[ 2 ] / S;
        aC( 3 ) = c[ 3 ];
    }
}
#endif //BELFEM_FN_CREATE_CUBE_HPP
