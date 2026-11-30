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

#ifndef BELFEM_FN_SOLVE_SMALL_HPP
#define BELFEM_FN_SOLVE_SMALL_HPP

#include <cmath>
#include <utility>

#include "typedefs.hpp"
#include "assert.hpp"

namespace belfem
{
    /**
     * Gaussian elimination with row pivoting for the few conditions that define
     * a polynomial. Scalar code on the stack: the same operations, and so the
     * same bits, with every linear algebra backend.
     *
     * @param M   the N x N system, right hand side in the last column;
     *            destroyed
     * @param c   solution
     */
    template< int N >
    inline void
    solve_small( real ( & M )[ N ][ N + 1 ], real ( & c )[ N ] )
    {
        for ( int i = 0; i < N; ++i )
        {
            int p = i;
            for ( int r = i + 1; r < N; ++r )
            {
                if ( std::abs( M[ r ][ i ] ) > std::abs( M[ p ][ i ] ) )
                {
                    p = r;
                }
            }
            if ( p != i )
            {
                for ( int j = i; j <= N; ++j )
                {
                    std::swap( M[ i ][ j ], M[ p ][ j ] );
                }
            }

            BELFEM_ASSERT( M[ i ][ i ] != 0.0,
                    "singular polynomial conditions ( coincident points? )" );

            for ( int r = i + 1; r < N; ++r )
            {
                const real l = M[ r ][ i ] / M[ i ][ i ];
                for ( int j = i; j <= N; ++j )
                {
                    M[ r ][ j ] -= l * M[ i ][ j ];
                }
            }
        }

        for ( int i = N - 1; i >= 0; --i )
        {
            real s = M[ i ][ N ];
            for ( int j = i + 1; j < N; ++j )
            {
                s -= M[ i ][ j ] * c[ j ];
            }
            c[ i ] = s / M[ i ][ i ];
        }
    }
}

#endif //BELFEM_FN_SOLVE_SMALL_HPP
