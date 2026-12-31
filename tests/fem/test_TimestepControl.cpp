/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#include <gtest/gtest.h>
#include <algorithm>
#include <cmath>
#include <limits>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "fn_FEM_timestep_control.hpp"

using namespace belfem;
using namespace belfem::fem;

namespace
{
    constexpr real tNoLimit = 1.0e6 ;

    struct Replay
    {
        real mTime = 0.0 ;
        real mWish ;
        real mLast = BELFEM_QUIET_NAN ;
        real mMax  = tNoLimit ;
        real mSaveEvery = 0.0 ;
        real mEndTime   = tNoLimit ;
        uint mOrder = 1 ;

        real
        step( const uint aNumIterations )
        {
            const real tStep = divide_timestep( mTime, mWish, mLast, mMax, mSaveEvery, mEndTime );
            mTime += tStep ;
            mLast  = tStep ;
            mWish  = grow_timestep( mWish, tStep, aNumIterations, 30, mOrder, false, mMax );
            return tStep ;
        }
    };

    // largest |y| for BDF on y' = 0: initial values 0, ..., 0, 1 spaced by aStart, then aSteps
    real
    bdf_amplification( const uint aOrder, const real aStart, const Cell< real > & aSteps, const bool aLowerAtJumps = false )
    {
        Cell< real > t( aOrder + 1, 0.0 );
        Cell< real > y( aOrder + 1, 0.0 );
        Vector< real > tH( 4, aStart );
        for ( uint k = 0; k < aOrder; ++k )
        {
            t( k ) = k * aStart ;
        }
        y( aOrder - 1 ) = 1.0 ;

        real tMax = 1.0 ;
        for ( const real h : aSteps )
        {
            t( aOrder ) = t( aOrder - 1 ) + h ;

            uint tFirst = 0 ;
            if ( aLowerAtJumps )
            {
                tFirst = aOrder - bdf_order_after_jump( aOrder, aOrder, h, tH );
            }
            for ( uint k = 3; k > 0; --k ) tH( k ) = tH( k - 1 );
            tH( 0 ) = h ;

            // derivative of the Lagrange interpolant at the newest time
            real tSelf = 0.0 ;
            real tRest = 0.0 ;
            for ( uint j = tFirst; j < aOrder; ++j )
            {
                tSelf += 1.0 / ( t( aOrder ) - t( j ) );
                real a = 1.0 / ( t( j ) - t( aOrder ) );
                for ( uint k = tFirst; k < aOrder; ++k )
                {
                    if ( k != j )
                    {
                        a *= ( t( aOrder ) - t( k ) ) / ( t( j ) - t( k ) );
                    }
                }
                tRest += a * y( j );
            }
            y( aOrder ) = -tRest / tSelf ;
            if ( ! std::isfinite( y( aOrder ) ) ) return std::numeric_limits< real >::infinity();
            tMax = std::max( tMax, std::abs( y( aOrder ) ) );

            for ( uint k = 0; k < aOrder; ++k )
            {
                t( k ) = t( k + 1 );
                y( k ) = y( k + 1 );
            }
        }
        return tMax ;
    }

    Cell< real >
    steady_growth( const real aGrowth )
    {
        Cell< real > aSteps( 200, aGrowth );
        for ( uint k = 1; k < 200; ++k )
        {
            aSteps( k ) = aGrowth * aSteps( k - 1 );
        }
        return aSteps ;
    }
}

//------------------------------------------------------------------------------

TEST( TimestepControl, GrowsBelowHalfOfTheAllowedIterations )
{
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 14, 30, 1, false, tNoLimit ), 1.5 );
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 15, 30, 1, false, tNoLimit ), 1.0 );
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 16, 30, 1, false, tNoLimit ), 1.0 );

    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 15, 31, 1, false, tNoLimit ), 1.5 );
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 16, 31, 1, false, tNoLimit ), 1.0 );

    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 0, 30, 1, false, tNoLimit ), 1.5 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, IterationCountNeverShrinksTheWish )
{
    for ( uint tOrder = 1; tOrder <= 5; ++tOrder )
    {
        for ( uint tCount = 0; tCount <= 30; ++tCount )
        {
            EXPECT_GE( grow_timestep( 1.0, 1.0, tCount, 30, tOrder, false, tNoLimit ), 1.0 );
        }
    }
}

//------------------------------------------------------------------------------

TEST( TimestepControl, GrowthFollowsOrderHoldAndMaximum )
{
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 5, 30, 2, false, tNoLimit ), 1.5 );
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 5, 30, 3, false, tNoLimit ), 1.4 );
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 5, 30, 4, false, tNoLimit ), 1.2 );
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 5, 30, 5, false, tNoLimit ), 1.1 );

    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 5, 30, 2, true, tNoLimit ), 1.0 );
    EXPECT_DOUBLE_EQ( grow_timestep( 1.0, 1.0, 5, 30, 2, false, 1.25 ), 1.25 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, SteadyGrowthKeepsBdfStable )
{
    // BDF2 to BDF5 lose zero stability at 2.414, 1.618, 1.280 and 1.127 ( Hairer et al. 1993, §III.5, Exercise 2 )
    for ( uint tOrder = 2; tOrder <= 5; ++tOrder )
    {
        EXPECT_LT( bdf_amplification( tOrder, 1.0, steady_growth( timestep_growth_limit( tOrder ) ) ), 20.0 ) << tOrder ;
    }
    EXPECT_GT( bdf_amplification( 5, 1.0, steady_growth( 1.2 ) ), 1.0e6 );
}

//------------------------------------------------------------------------------

namespace
{
    // order of the step whose ratios to the steps before it are aRatios, newest first
    uint
    order_after( const uint aRampOrder, const Cell< real > & aRatios, const real aUnused = 1.0, const uint aScheme = 5 )
    {
        Vector< real > tH( 4, aUnused );
        real tStep = 1.0 ;
        for ( uint k = 0; k + 1 < aRampOrder; ++k )
        {
            tStep /= k < aRatios.size() ? aRatios( k ) : 1.0 ;
            tH( k ) = tStep ;
        }
        return bdf_order_after_jump( aScheme, aRampOrder, 1.0, tH );
    }
}

TEST( TimestepControl, Bdf5LowersItsOrderAtAJump )
{
    const uint tAfterJump[ 4 ]     = { 2, 3, 4, 4 };
    const uint tAfterHugeJump[ 4 ] = { 1, 2, 3, 4 };

    for ( const real tUnused : { 0.0, 1.0, 1.0e30 } )
    {
        for ( uint tRamp = 1; tRamp <= 5; ++tRamp )
        {
            EXPECT_EQ( order_after( tRamp, { 1.1039, 1.1039, 1.1039, 1.1039 }, tUnused ), tRamp );
            EXPECT_EQ( order_after( tRamp, { 0.02, 1.0, 0.5, 0.02 }, tUnused ), tRamp );

            for ( uint k = 0; k < 4; ++k )
            {
                Cell< real > tRatios( 4, 1.0 );
                for ( const real tJump : { 1.1041, 1.5, 2.0, 2.000002, 2.00001, 4.0, 1.0e6 } )
                {
                    tRatios( k ) = tJump ;
                    const uint tExpected = k + 1 >= tRamp ? tRamp :
                        tJump < 2.00001 ? tAfterJump[ k ] : tAfterHugeJump[ k ];
                    EXPECT_EQ( order_after( tRamp, tRatios, tUnused ), tExpected )
                        << "ramp " << tRamp << ", ratio " << tJump << " at " << k ;
                }
            }
        }
    }

    EXPECT_EQ( order_after( 5, { 1.5, 4.0 } ), 2u );
    EXPECT_EQ( order_after( 5, { 4.0, 1.5 } ), 1u );
    EXPECT_EQ( order_after( 5, { 1.0, 1.5, 4.0 } ), 3u );
    EXPECT_EQ( order_after( 5, { 1.0, 4.0, 1.5 } ), 2u );
    EXPECT_EQ( order_after( 5, { 1.0, 1.0, 4.0, 1.5 } ), 3u );
    EXPECT_EQ( order_after( 5, { 1.5, 1.0, 4.0 } ), 2u );
    EXPECT_EQ( order_after( 5, { 2.0, 2.0, 4.0 } ), 2u );

    const Vector< real > tOnes( 4, 1.0 );
    EXPECT_EQ( bdf_order_after_jump( 5, 5, bdf_ratio_max( 5 ), tOnes ), 5u );
    EXPECT_EQ( bdf_order_after_jump( 5, 5, std::nextafter( bdf_ratio_max( 5 ), 2.0 ), tOnes ), 2u );
    EXPECT_EQ( bdf_order_after_jump( 5, 5, gBdfJumpMax, tOnes ), 2u );
    EXPECT_EQ( bdf_order_after_jump( 5, 5, std::nextafter( gBdfJumpMax, 3.0 ), tOnes ), 1u );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, StepsAfterACornerUseNoOlderState )
{
    Vector< real > tH( 4 );
    tH( 0 ) = 0.375 ; tH( 1 ) = 0.125 ; tH( 2 ) = 0.5 ; tH( 3 ) = 0.25 ;

    for ( uint tOrder = 1; tOrder <= 5; ++tOrder )
    {
        EXPECT_EQ( bdf_order_after_corner( tOrder, BELFEM_INFINITY, tH ), tOrder );

        // ages of the states: sums of the preceding steps
        const real tSince[ 5 ] = { 0.0, 0.375, 0.5, 1.0, 1.25 };
        for ( uint k = 0; k < 5; ++k )
        {
            EXPECT_EQ( bdf_order_after_corner( tOrder, tSince[ k ], tH ), std::min( k + 1, tOrder ) );
            EXPECT_EQ( bdf_order_after_corner( tOrder, tSince[ k ] + 0.0625, tH ), std::min( k + 1, tOrder ) );
            if ( k > 0 )
            {
                EXPECT_EQ( bdf_order_after_corner( tOrder, tSince[ k ] - 1e-9, tH ), std::min( k, tOrder ) );
            }
        }
    }
}

TEST( TimestepControl, ACornerBesideASavePointIsOneTarget )
{
    // tolerance: 1e-6 of the smaller of step and save interval
    EXPECT_EQ( divide_timestep( 0.0, 1.0, BELFEM_QUIET_NAN, 1.0, 1.0, 10.0, 1.0 - 5e-7 ), 1.0 );
    EXPECT_EQ( divide_timestep( 0.0, 1.0, BELFEM_QUIET_NAN, 1.0, 1.0, 10.0, 1.0 + 5e-7 ), 1.0 + 5e-7 );
    EXPECT_EQ( divide_timestep( 0.0, 1.0, BELFEM_QUIET_NAN, 1.0, 1.0, 10.0, 1.0 - 1e-5 ), 1.0 - 1e-5 );
    EXPECT_EQ( divide_timestep( 0.0, 1.0, BELFEM_QUIET_NAN, 1.0, 1.0, 10.0, 1.0 + 1e-5 ), 1.0 );
    EXPECT_EQ( divide_timestep( 0.0, 1.0, BELFEM_QUIET_NAN, 1.0, 0.0,  1.0, 1.0 + 5e-7 ), 1.0 );
    EXPECT_EQ( divide_timestep( 0.0, 10.0, BELFEM_QUIET_NAN, 10.0, 1.0, 10.0, 1.0 + 5e-6 ), 1.0 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, Bdf3AndBdf4LowerTheirOrderAtAJump )
{
    const Cell< Cell< uint > > tAfterJump = { { 2, 2 }, { 2, 3, 3 } };
    const real tBelow[ 2 ] = { 1.5989, 1.2489 };
    const real tAbove[ 2 ] = { 1.5991, 1.2491 };

    for ( uint tScheme = 3; tScheme <= 4; ++tScheme )
    {
        const uint i = tScheme - 3 ;
        for ( const real tUnused : { 0.0, 1.0, 1.0e30 } )
        {
            for ( uint tRamp = 1; tRamp <= tScheme; ++tRamp )
            {
                EXPECT_EQ( order_after( tRamp, Cell< real >( 3, tBelow[ i ] ), tUnused, tScheme ), tRamp );

                for ( uint k = 0; k + 1 < tRamp; ++k )
                {
                    Cell< real > tRatios( 3, 1.0 );
                    for ( const real tJump : { tAbove[ i ], 2.0, 2.000002, 2.00001, 1.0e6 } )
                    {
                        tRatios( k ) = tJump ;
                        EXPECT_EQ( order_after( tRamp, tRatios, tUnused, tScheme ),
                                   tJump < 2.00001 ? tAfterJump( i )( k ) : k + 1 )
                            << "BDF" << tScheme << ", ramp " << tRamp << ", ratio " << tJump << " at " << k ;
                    }
                }
            }
        }
    }

    EXPECT_EQ( order_after( 2, { 1.0e6 }, 1.0, 2 ), 2u );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, Bdf3AndBdf4StayBoundedOnRepeatedJumps )
{
    for ( uint tScheme = 3; tScheme <= 4; ++tScheme )
    {
        for ( const Cell< real > & tWord : Cell< Cell< real > >{
            { 2.0 }, { 4.0 }, { bdf_ratio_max( tScheme ) }, { 2.0, 2.0, 0.5 }, { 2.0, 1.2, 1.2 }, { 1.2, 4.0, 4.0 } } )
        {
            Cell< real > tSteps( 200, 1.0 );
            real tStep = 1.0 ;
            for ( uint k = 0; k < tSteps.size(); ++k )
            {
                tStep *= tWord( k % tWord.size() );
                tSteps( k ) = tStep ;
            }
            EXPECT_LT( bdf_amplification( tScheme, 1.0, tSteps, true ), 5.01 )
                << "BDF" << tScheme << ", " << tWord( 0 ) << ", length " << tWord.size();
        }
        EXPECT_GT( bdf_amplification( tScheme, 1.0, steady_growth( 2.0 ) ), 1.0e6 );
    }
}

//------------------------------------------------------------------------------

TEST( TimestepControl, Bdf5StaysBoundedOnRepeatedJumps )
{
    const Cell< Cell< real > > tWords = {
        { 2.0, 0.605, 2.0, 1.1, 0.605, 2.0, 0.605 },
        { 1.104 }, { 1.5 }, { 4.0 }, { 1.104, 1.104, 1.104, 4.0 }, { 1.104, 4.0, 4.0 },
        { 2.0, 2.0, 4.0 }, { 2.0, 1.104, 1.104, 1.104 } };

    for ( const Cell< real > & tWord : tWords )
    {
        Cell< real > tSteps( 840, 1.0 );
        real tStep = 1.0 ;
        for ( uint k = 0; k < tSteps.size(); ++k )
        {
            tStep *= tWord( k % tWord.size() );
            tSteps( k ) = tStep ;
            if ( tStep > 1.0e250 ) { tSteps.set_size( k + 1 ); break ; }
        }
        EXPECT_LT( bdf_amplification( 5, 1.0, tSteps, true ), 5.0 ) << tWord( 0 ) << ", length " << tWord.size();
        if ( tWord.size() == 7 )
        {
            EXPECT_GT( bdf_amplification( 5, 1.0, tSteps ), 50.0 );
        }
    }
}

//------------------------------------------------------------------------------

TEST( TimestepControl, StepsDivideTheSaveInterval )
{
    Replay tRun ;
    tRun.mWish = 6.0 ;
    tRun.mMax  = 11.0 ;
    tRun.mSaveEvery = 12.0 ;
    tRun.mOrder = 5 ;
    for ( uint k = 0; k < 40; ++k )
    {
        EXPECT_DOUBLE_EQ( tRun.step( 6 ), 6.0 );
    }
}

//------------------------------------------------------------------------------

TEST( TimestepControl, ShortStepIsFollowedByOneDoubling )
{
    Replay tRun ;
    tRun.mTime = 9.0 ;
    tRun.mWish = 10.0 ;
    tRun.mLast = 10.0 ;
    tRun.mSaveEvery = 10.0 ;
    tRun.mOrder = 5 ;

    EXPECT_DOUBLE_EQ( tRun.step( 6 ), 1.0 );
    EXPECT_DOUBLE_EQ( tRun.step( 6 ), 2.0 );
    EXPECT_DOUBLE_EQ( tRun.mWish, 2.2 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, RegrowthFromAShortStepKeepsBdfStable )
{
    for ( uint tOrder = 2; tOrder <= 5; ++tOrder )
    {
        Replay tRun ;
        tRun.mTime = 0.1000001 ;
        tRun.mLast = 1.0e-7 ;
        tRun.mWish = 2.0e-7 ;
        tRun.mMax  = 0.02 ;
        tRun.mSaveEvery = 0.02 ;
        tRun.mEndTime   = 1.0 ;
        tRun.mOrder     = tOrder ;

        Cell< real > tSteps ;
        while ( tRun.mTime < tRun.mEndTime && tSteps.size() < 1000 )
        {
            tSteps.push( tRun.step( 6 ) );
        }
        EXPECT_DOUBLE_EQ( tRun.mTime, 1.0 );
        EXPECT_NEAR( tRun.mLast, 0.02, 1e-9 );
        EXPECT_LT( bdf_amplification( tOrder, 1.0e-7, tSteps ), 100.0 ) << tOrder ;
    }
}

//------------------------------------------------------------------------------

TEST( TimestepControl, RoundingNeitherSplitsNorSkipsAnInterval )
{
    Replay tRun ;
    tRun.mWish = 0.02 ;
    tRun.mSaveEvery = 0.02 ;
    tRun.mEndTime = 2.0 ;
    uint tCount = 0 ;
    while ( tRun.mTime < tRun.mEndTime && tCount < 200 )
    {
        tRun.step( 15 );
        ++tCount ;
    }
    EXPECT_EQ( tCount, 100u );

    // 0.29 / 0.01 rounds below 29
    EXPECT_NEAR( divide_timestep( 0.29, 1.0, BELFEM_QUIET_NAN, 1.0, 0.01, 1.0 ), 0.01, 1e-12 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, EndTimeOffTheSaveGridIsMet )
{
    Replay tRun ;
    tRun.mWish = 0.4 ;
    tRun.mSaveEvery = 0.7 ;
    tRun.mEndTime = 1.0 ;
    EXPECT_DOUBLE_EQ( tRun.step( 15 ), 0.35 );
    EXPECT_DOUBLE_EQ( tRun.step( 15 ), 0.35 );
    EXPECT_DOUBLE_EQ( tRun.step( 15 ), 0.3 );
    EXPECT_DOUBLE_EQ( tRun.mTime, 1.0 );
    EXPECT_GE( tRun.mTime, tRun.mEndTime );

    // 3 x 0.1 rounds above 0.3
    EXPECT_DOUBLE_EQ( 0.2 + divide_timestep( 0.2, 1.0, 0.1, 1.0, 0.1, 0.3 ), 0.3 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, LastStepNeverRoundsBelowTheEndTime )
{
    const real tTime = 0.0055436925042924795 ;
    const real tEnd  = 0.015304240414369131 ;
    ASSERT_LT( tTime + ( tEnd - tTime ), tEnd );
    EXPECT_GE( tTime + divide_timestep( tTime, 1.0, tTime, 1.0, 0.0, tEnd ), tEnd );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, UnsetEndTimeKeepsTheWish )
{
    EXPECT_DOUBLE_EQ( divide_timestep( 0.0, 1.0e-3, BELFEM_QUIET_NAN, 1.0, 0.0, BELFEM_REAL_MAX ), 1.0e-3 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, SubstepsLandOnTheMagneticTime )
{
    struct Case { real mStart ; real mStep ; uint mFactor ; uint mExpected ; };

    // sums below and above the target, a remainder of one clock unit, a substep below the clock's resolution
    for ( const Case & tCase : { Case{ 0.0, 3600.0, 11, 11 }, Case{ 0.0, 3600.0, 14, 14 },
                                 Case{ 3600.0, 1.0e-6, 7, 7 }, Case{ 10.0, 1.0e-8, 8, 8 },
                                 Case{ 3600.0, 5.0e-12, 20, 1 } } )
    {
        SCOPED_TRACE( ::testing::Message() << tCase.mStart << " + " << tCase.mStep << " / " << tCase.mFactor );
        const real tTarget = tCase.mStart + tCase.mStep ;
        real tTime = tCase.mStart ;
        real tSum  = 0.0 ;
        uint tCount = 0 ;
        while ( tTime < tTarget && tCount < 50 )
        {
            const real tStep = land_substep( tTime, tTarget, tCase.mStep / tCase.mFactor );
            tTime += tStep ;
            tSum  += tStep ;
            ++tCount ;
        }
        EXPECT_EQ( tCount, tCase.mExpected );
        EXPECT_EQ( tTime, tTarget );
        EXPECT_NEAR( tSum, tTarget - tCase.mStart, 0.01 * tCase.mStep );
    }
}

//------------------------------------------------------------------------------

TEST( TimestepControl, WishFarAboveTheLastStepIsLimited )
{
    EXPECT_DOUBLE_EQ( divide_timestep( 3.0, 10.0, 1.0, 100.0, 10.0, 1000.0 ), 7.0 / 4.0 );
}

//------------------------------------------------------------------------------

TEST( TimestepControl, FailuresKeepTheRatioAndTheSavePoints )
{
    for ( uint tOrder = 1; tOrder <= 5; ++tOrder )
    {
        Replay tRun ;
        tRun.mWish = 0.37 ;
        tRun.mSaveEvery = 1.0 ;
        tRun.mEndTime = 50.5 ;
        tRun.mOrder = tOrder ;

        uint tSaved = 0 ;
        uint tFailed = 0 ;
        uint tHold = 0 ;
        uint tAttempts = 0 ;
        while ( tRun.mTime < tRun.mEndTime && tAttempts < 100000 )
        {
            ++tAttempts ;
            const real tLimit = 0.2 + 0.15 * std::sin( 0.9 * tRun.mTime );
            const real tStep = divide_timestep( tRun.mTime, tRun.mWish, tRun.mLast,
                                                tRun.mMax, tRun.mSaveEvery, tRun.mEndTime );
            if ( tStep > tLimit )
            {
                tRun.mWish = 0.5 * tStep ;
                tHold = 3 ;
                ++tFailed ;
                continue ;
            }
            if ( tRun.mLast > 0.0 )
            {
                EXPECT_LE( tStep, 2.0 * ( 1.0 + 1e-5 ) * tRun.mLast );
            }
            tRun.mTime += tStep ;
            tRun.mLast = tStep ;
            tSaved += std::abs( tRun.mTime - std::round( tRun.mTime ) ) < 1e-6 ? 1 : 0 ;
            tRun.mWish = grow_timestep( tRun.mWish, tStep, 6, 30, tOrder, tHold > 0, tRun.mMax );
            tHold -= std::min( tHold, 1u );
        }
        EXPECT_EQ( tSaved, 50u );
        EXPECT_GT( tFailed, 5u );
        EXPECT_DOUBLE_EQ( tRun.mTime, tRun.mEndTime );
    }
}
