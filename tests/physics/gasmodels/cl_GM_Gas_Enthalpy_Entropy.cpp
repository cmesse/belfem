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

#include <cmath>
#include <algorithm>

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_Gas.hpp"

using namespace belfem;

//------------------------------------------------------------------------------

// dh = T ds along an equilibrium isobar; measured residual 4.8e-6 of s, the same at 0.5 K steps, 2.7e-3 with the old datum
TEST( GASMODELS, Gas_Enthalpy_Entropy_Consistency )
{
    Gas tAir;
    const Vector< real > tFeed( tAir.molar_fractions() );
    Vector< real > tX( tFeed );

    const real p = 1.0e3 ;

    auto tState = [ & ]( const real T, real & h, real & s )
    {
        tX = tFeed ;
        tAir.compute_equilibrium( T, p, tX );
        tAir.remix( tX, true, false );
        h = tAir.h( T, p );
        s = tAir.s( T, p );
    };

    real h0 ;
    real s0 ;
    tState( 400.0, h0, s0 );

    real tHprev = h0 ;
    real tIntegral = 0.0 ;
    real tSmax = std::abs( s0 );

    for ( uint k = 401; k <= 6000; ++k )
    {
        real h ;
        real s ;
        tState( k, h, s );
        tIntegral += ( h - tHprev ) / ( k - 0.5 );
        tHprev = h ;
        tSmax = std::max( tSmax, std::abs( s ) );

        if ( k % 100 == 0 )
        {
            EXPECT_NEAR( tIntegral, s - s0, 1.0e-5 * tSmax ) << k ;
        }
    }
}

//------------------------------------------------------------------------------

// a slow subsonic expansion near 298 K, where the total enthalpy of the standard datum is near zero
TEST( GASMODELS, Expand_Slow_Near_Reference )
{
    Gas tAir;

    const real T1 = 300.0 ;
    const real p1 = 101325.0 ;
    const real u1 = 10.0 ;

    real T2 ;
    real p2 ;
    real u2 ;
    ASSERT_TRUE( tAir.expand( 1.0, T1, p1, u1, 2.0, T2, p2, u2 ) );

    ASSERT_TRUE( std::isfinite( T2 ) && std::isfinite( p2 ) && std::isfinite( u2 ) );
    EXPECT_LT( u2, u1 );
    EXPECT_NEAR( tAir.h( T2, p2 ) + 0.5 * u2 * u2, tAir.h( T1, p1 ) + 0.5 * u1 * u1,
                 1.0e-9 * tAir.cp( T1, p1 ) * T1 );
}

//------------------------------------------------------------------------------

// flow solvers at an inlet total enthalpy of exactly zero: the energy row must not be scaled by it
TEST( GASMODELS, Flow_Zero_Total_Enthalpy )
{
    Gas tAir;
    const real p1 = 1.0e5 ;

    auto tCheck = [ & ]( const real T1, const real u1, const real T2, const real p2, const real u2 )
    {
        ASSERT_TRUE( std::isfinite( T2 ) && std::isfinite( p2 ) && std::isfinite( u2 ) );
        EXPECT_NEAR( tAir.h( T2, p2 ) + 0.5 * u2 * u2, tAir.h( T1, p1 ) + 0.5 * u1 * u1,
                     1.0e-9 * tAir.cp( T1, p1 ) * T1 );
    };

    real T2 ;
    real p2 ;
    real u2 ;

    // subsonic
    const real uS = 10.0 ;
    const real TS = tAir.T_from_h( -0.5 * uS * uS, p1 );
    ASSERT_TRUE( tAir.expand( 1.0, TS, p1, uS, 2.0, T2, p2, u2 ) );
    tCheck( TS, uS, T2, p2, u2 );
    tAir.compress( 2.0, TS, p1, uS, 1.0, T2, p2, u2 );
    tCheck( TS, uS, T2, p2, u2 );

    // supersonic
    const real uP = 350.0 ;
    const real TP = tAir.T_from_h( -0.5 * uP * uP, p1 );
    ASSERT_GT( uP, tAir.c( TP, p1 ) );
    tAir.shock( TP, p1, uP, T2, p2, u2 );
    tCheck( TP, uP, T2, p2, u2 );
    ASSERT_TRUE( tAir.expand( 1.0, TP, p1, uP, 1.2, T2, p2, u2 ) );
    tCheck( TP, uP, T2, p2, u2 );
}
