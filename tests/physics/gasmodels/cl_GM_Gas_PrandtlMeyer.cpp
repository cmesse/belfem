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

// exact characteristic method 08.08.26.
//
// validation of the exact characteristic Prandtl-Meyer method against the
// perfect gas closed form, published tables, the second law, path
// independence and the conservation invariants.
//

#ifndef BELFEM_CL_GM_GAS_PRANDTLMEYER_HPP
#define BELFEM_CL_GM_GAS_PRANDTLMEYER_HPP

#include <gtest/gtest.h>

#include <cmath>

#include "typedefs.hpp"
#include "constants.hpp"

#include "cl_Communicator.hpp"
#include "cl_Gas.hpp"

using namespace belfem;
using namespace belfem::gastables;

//------------------------------------------------------------------------------

// closed form nu( Ma ) of the calorically perfect gas
static real
nu_perfect( const real Ma, const real k )
{
    const real G = std::sqrt( ( k + 1. ) / ( k - 1. ) );
    const real L = std::sqrt( Ma * Ma - 1. );

    return G * std::atan( L / G ) - std::atan( L );
}

//------------------------------------------------------------------------------

// cold air case, where the gas is nearly calorically perfect and the
// classic handbook values apply
TEST( GASMODELS, PrandtlMeyerColdCase )
{
    Gas tAir;

    const real tT1    = 216.65;
    const real tP1    = 19395.0;
    const real tU1    = 2.0 * tAir.c( tT1, tP1 );
    const real tAlpha = 20.0 * constant::deg;

    real tT2;
    real tP2;
    real tU2;
    const real tMa2 = tAir.prandtl_meyer( tT1, tP1, tU1, tAlpha,
                                          tT2, tP2, tU2 );

    EXPECT_NEAR( tMa2, 2.83, 0.01 );
    EXPECT_NEAR( tP2 / tP1, 0.271, 0.01 );
    EXPECT_NEAR( tT2 / tT1, 0.689, 0.01 );
}

//------------------------------------------------------------------------------

// the exact method must reproduce the closed form solution when the gas is
// calorically perfect. argon is monatomic, so the closed form turning angle to
// a target Mach number is exact and the solver has to land on the perfect gas
// isentrope state.
//
// the window is narrow, though: only the tabulated interval from 250 K to
// 1000 K carries cp = 2.5 R exactly. below 250 K the NASA table hands over to a
// fitted low temperature interval whose polynomial overshoots 2.5 R by 7e-6 at
// 200 K, and above 1000 K the next interval carries a3 = 2.500069401 with small
// compensating powers of T. the expansion cools the gas, so the upstream
// temperature and the largest target Mach number are chosen such that the whole
// isentrope stays inside that window
TEST( GASMODELS, PrandtlMeyerPerfectGasLimit )
{
    Gas tArgon( "Ar" );

    const real tT1 = 950.0;
    const real tP1 = 1.0e5;

    const real tMaTargets[ 6 ] = { 1.05, 1.2, 1.5, 2.0, 2.5, 3.0 };

    /* the premise: argon must actually be calorically perfect over the whole
     * sweep, coldest state ( Ma = 3 ) to upstream state. the caloric data is a
     * spline through the tabulated enthalpy, so cp is a spline derivative and
     * carries about 1e-9 of interpolation noise even where the underlying
     * polynomial is constant */
    ASSERT_NEAR( tArgon.cp( 318.0, tP1 ) / tArgon.cp( tT1, tP1 ),
                 1.0, 1.0e-8 );

    const real tK   = tArgon.gamma( tT1, tP1 );
    const real tMa1 = 1.01;
    const real tU1  = tMa1 * tArgon.c( tT1, tP1 );

    const real tNu1 = nu_perfect( tMa1, tK );

    for( uint i = 0; i < 6; ++i )
    {
        const real tMaRef = tMaTargets[ i ];

        // exact perfect gas turning angle to the target Mach number
        const real tAlpha = nu_perfect( tMaRef, tK ) - tNu1;

        real tT2;
        real tP2;
        real tU2;
        const real tMa2 = tArgon.prandtl_meyer( tT1, tP1, tU1, tAlpha,
                                                tT2, tP2, tU2 );

        /* the tolerance follows the caloric noise above: the closed form and
         * the integral see cp values that differ in the last few digits, and
         * near the sonic point the inverse map nu -> T amplifies that */
        EXPECT_NEAR( tMa2, tMaRef, 1.0e-6 );

        // perfect gas isentrope temperature
        const real tTRef = tT1
                * ( 1.0 + 0.5 * ( tK - 1. ) * tMa1 * tMa1 )
                / ( 1.0 + 0.5 * ( tK - 1. ) * tMaRef * tMaRef );

        EXPECT_NEAR( tT2 / tTRef, 1.0, 1.0e-6 );
    }
}

//------------------------------------------------------------------------------

// second law test: expanding and compressing back by the same angle must
// recover the upstream state
TEST( GASMODELS, PrandtlMeyerRoundTrip )
{
    Gas tAir;

    const real tT1    = 1400.0;
    const real tP1    = 1.0e5;
    const real tU1    = 2.0 * tAir.c( tT1, tP1 );
    const real tAlpha = 30.0 * constant::deg;

    real tT2;
    real tP2;
    real tU2;
    tAir.prandtl_meyer( tT1, tP1, tU1, tAlpha, tT2, tP2, tU2 );

    real tT3;
    real tP3;
    real tU3;
    tAir.prandtl_meyer( tT2, tP2, tU2, -tAlpha, tT3, tP3, tU3 );

    EXPECT_NEAR( tT3 / tT1, 1.0, 1.0e-8 );
    EXPECT_NEAR( tP3 / tP1, 1.0, 1.0e-8 );
    EXPECT_NEAR( tU3 / tU1, 1.0, 1.0e-8 );
}

//------------------------------------------------------------------------------

// conservation invariants, checked numerically and not by construction
TEST( GASMODELS, PrandtlMeyerInvariants )
{
    Gas tAir;

    const real tT1    = 1550.0;
    const real tP1    = 1.0e5;
    const real tU1    = 2.0 * tAir.c( tT1, tP1 );
    const real tAlpha = 30.0 * constant::deg;

    real tT2;
    real tP2;
    real tU2;
    tAir.prandtl_meyer( tT1, tP1, tU1, tAlpha, tT2, tP2, tU2 );

    const real tHt1 = tAir.h( tT1, tP1 ) + 0.5 * tU1 * tU1;
    const real tHt2 = tAir.h( tT2, tP2 ) + 0.5 * tU2 * tU2;

    EXPECT_NEAR( tHt2 / tHt1, 1.0, 1.0e-12 );

    EXPECT_NEAR( tAir.s( tT2, tP2 ) / tAir.s( tT1, tP1 ), 1.0, 1.0e-10 );
}

//------------------------------------------------------------------------------

// literature cross-check against NACA TN 2125 ( Noyes, R. N.:
// "Prandtl-Meyer Flow for a Diatomic Gas of Variable Specific Heat",
// NACA Technical Note 2125, Lewis Flight Propulsion Laboratory, June 1950,
// Table I ). Noyes integrates the corner flow of a diatomic gas whose
// vibration is a harmonic oscillator, cp / R = 7/2 + tau^2 e^tau /
// ( e^tau - 1 )^2 with tau = theta / t, and recommends the effective
// vibrational temperature theta = 5450 R for air. his tables start at
// Ma = 1 and carry three to four digits, and the harmonic oscillator
// deviates from the NASA fits by a few tenths of a percent, hence the
// percent level tolerances
TEST( GASMODELS, PrandtlMeyerLiterature )
{
    Gas tAir;

    const real tP1    = 1.0e5;
    const real tTheta = 5450.0 / 1.8;   // Rankine to Kelvin

    // Table I (a), T / theta = 0.3: row alpha =  5 deg to row alpha = 30 deg
    // alpha =  5: Ma = 1.250, p/P = 0.394, t/T = 0.783
    // alpha = 30: Ma = 2.092, p/P = 0.110, t/T = 0.553
    {
        const real tT     = 0.3 * tTheta;
        const real tT1    = 0.783 * tT;
        const real tU1    = 1.250 * tAir.c( tT1, tP1 );
        const real tAlpha = 25.0 * constant::deg;

        real tT2;
        real tP2;
        real tU2;
        const real tMa2 = tAir.prandtl_meyer( tT1, tP1, tU1, tAlpha,
                                              tT2, tP2, tU2 );

        EXPECT_NEAR( tMa2, 2.092, 0.021 );
        EXPECT_NEAR( tT2 / tT1, 0.553 / 0.783, 0.007 );
        EXPECT_NEAR( tP2 / tP1, 0.110 / 0.394, 0.006 );
    }

    // Table I (b), T / theta = 0.6: row alpha =  5 deg to row alpha = 30 deg
    // alpha =  5: Ma = 1.248, p/P = 0.402, t/T = 0.806
    // alpha = 30: Ma = 2.047, p/P = 0.119, t/T = 0.601
    {
        const real tT     = 0.6 * tTheta;
        const real tT1    = 0.806 * tT;
        const real tU1    = 1.248 * tAir.c( tT1, tP1 );
        const real tAlpha = 25.0 * constant::deg;

        real tT2;
        real tP2;
        real tU2;
        const real tMa2 = tAir.prandtl_meyer( tT1, tP1, tU1, tAlpha,
                                              tT2, tP2, tU2 );

        EXPECT_NEAR( tMa2, 2.047, 0.021 );
        EXPECT_NEAR( tT2 / tT1, 0.601 / 0.806, 0.008 );
        EXPECT_NEAR( tP2 / tP1, 0.119 / 0.402, 0.006 );
    }
}

//------------------------------------------------------------------------------

// one turn of alpha and N turns of alpha / N along the same isentrope must
// agree. the retired projection method failed this test in the hot regime,
// because the closed form nu at local gamma is not a state function
TEST( GASMODELS, PrandtlMeyerPathIndependence )
{
    Gas tAir;

    // hot case: stagnation temperature about 2500 K at Ma1 = 2
    const real tT1    = 1550.0;
    const real tP1    = 1.0e5;
    const real tU1    = 2.0 * tAir.c( tT1, tP1 );
    const real tAlpha = 30.0 * constant::deg;

    const uint tN = 30;

    // one turn of 30 deg
    real tT2;
    real tP2;
    real tU2;
    const real tMa2 = tAir.prandtl_meyer( tT1, tP1, tU1, tAlpha,
                                          tT2, tP2, tU2 );

    // thirty turns of 1 deg
    real tT = tT1;
    real tP = tP1;
    real tU = tU1;
    real tMa = 0.0;

    for( uint k = 0; k < tN; ++k )
    {
        real tTn;
        real tPn;
        real tUn;
        tMa = tAir.prandtl_meyer( tT, tP, tU, tAlpha / tN, tTn, tPn, tUn );
        tT = tTn;
        tP = tPn;
        tU = tUn;
    }

    EXPECT_NEAR( tT / tT2, 1.0, 1.0e-8 );
    EXPECT_NEAR( tP / tP2, 1.0, 1.0e-8 );
    EXPECT_NEAR( tU / tU2, 1.0, 1.0e-8 );
    EXPECT_NEAR( tMa / tMa2, 1.0, 1.0e-8 );
}

//------------------------------------------------------------------------------

// dividing streamline of the turbulent erf profile, Eq. K8 of NASA CR
// H-64-008; references from an independent adaptive quadrature
TEST( GASMODELS, KorstDividingVelocity )
{
    Gas tAir;

    EXPECT_NEAR( tAir.korst_dividing_velocity( 0.0 ), 0.6163211068245489, 1.0e-12 );
    EXPECT_NEAR( tAir.korst_dividing_velocity( 0.3 ), 0.6357092695098919, 1.0e-12 );
    EXPECT_NEAR( tAir.korst_dividing_velocity( 0.6 ), 0.6646224443899701, 1.0e-12 );
}

//------------------------------------------------------------------------------

// Korst base pressure against the empirical relation of Beastall and Eggink,
// p_inf / p_b = 1 + Ma1^2 / 4 with Ma1 the stream Mach number at p_b, which
// Hastings, ARC R&M 3401, 1965, §5.1, Eq. 1, Fig. 14, shows to follow Korst
TEST( GASMODELS, BasePressureCorrelation )
{
    Gas tAir;

    const real tT = 300.0;
    const real tP = 1.0e5;
    const real k  = 1.4;

    for( const real tMa : { 2.0, 2.5, 3.0 } )
    {
        // fixed point of the correlation, isentropic expansion of a perfect gas
        const real tP0 = std::pow( 1.0 + 0.5 * ( k - 1.0 ) * tMa * tMa, k / ( k - 1.0 ) );
        real tRatio = 0.3 ;
        for( uint i = 0; i < 200; ++i )
        {
            const real tMa1Sq = 2.0 / ( k - 1.0 ) * ( std::pow( tP0 / tRatio, ( k - 1.0 ) / k ) - 1.0 );
            tRatio = 1.0 / ( 1.0 + 0.25 * tMa1Sq );
        }

        const real tPb = tAir.base_pressure( tT, tP, tMa * tAir.c( tT, tP ) );

        EXPECT_NEAR( tPb / tP / tRatio, 1.0, 0.1 );
    }
}

//------------------------------------------------------------------------------

// supersonic step: conservation with the base pressure, entropy rises, stays supersonic
TEST( GASMODELS, ExpandSupersonicBase )
{
    Gas tAir;

    const real tA1 = 0.825;
    const real tA2 = 1.0;
    const real tT1 = 892.0;
    const real tP1 = 53600.0;
    const real tU1 = 3.5 * tAir.c( tT1, tP1 );

    real tT2;
    real tP2;
    real tU2;
    ASSERT_TRUE( tAir.expand( tA1, tT1, tP1, tU1, tA2, tT2, tP2, tU2 ) );

    const real tPb   = tAir.base_pressure( tT1, tP1, tU1 );
    const real tMass = tAir.rho( tT1, tP1 ) * tU1 * tA1;
    const real tMomentum = tMass * tU1 + tP1 * tA1 + tPb * ( tA2 - tA1 );

    EXPECT_NEAR( tAir.rho( tT2, tP2 ) * tU2 * tA2 / tMass, 1.0, 1.0e-9 );
    EXPECT_NEAR( ( tAir.rho( tT2, tP2 ) * tU2 * tU2 * tA2 + tP2 * tA2 ) / tMomentum, 1.0, 1.0e-9 );
    EXPECT_NEAR( ( tAir.h( tT2, tP2 ) + 0.5 * tU2 * tU2 ) / ( tAir.h( tT1, tP1 ) + 0.5 * tU1 * tU1 ), 1.0, 1.0e-9 );

    EXPECT_GT( tAir.s( tT2, tP2 ), tAir.s( tT1, tP1 ) );
    EXPECT_GT( tU2, tAir.c( tT2, tP2 ) );
    EXPECT_LT( tPb, tP1 );

    // the total pressure loss the usage guide quotes
    real tTt1, tPt1, tTt2, tPt2;
    tAir.total( tT1, tP1, tU1, tTt1, tPt1 );
    tAir.total( tT2, tP2, tU2, tTt2, tPt2 );
    EXPECT_NEAR( tPt2 / tPt1, 0.842, 0.005 );
}

//------------------------------------------------------------------------------

// Korst theory against an independent perfect-gas implementation ( gamma 1.4 )
TEST( GASMODELS, BasePressureKorstPerfectGas )
{
    Gas tAir;

    const real tT = 300.0;
    const real tP = 1.0e5;

    EXPECT_NEAR( tAir.base_pressure( tT, tP, 2.0 * tAir.c( tT, tP ) ) / tP / 0.3467, 1.0, 0.05 );
    EXPECT_NEAR( tAir.base_pressure( tT, tP, 3.0 * tAir.c( tT, tP ) ) / tP / 0.1796, 1.0, 0.05 );
}

//------------------------------------------------------------------------------

// sonic inflow takes the subsonic branch
TEST( GASMODELS, ExpandSonic )
{
    Gas tAir;

    real tT2;
    real tP2;
    real tU2;
    ASSERT_TRUE( tAir.expand( 1.0, 400.0, 1.0e5, tAir.c( 400.0, 1.0e5 ), 1.2, tT2, tP2, tU2 ) );

    EXPECT_LT( tU2, tAir.c( tT2, tP2 ) );
    EXPECT_GT( tAir.s( tT2, tP2 ), tAir.s( 400.0, 1.0e5 ) );
}

//------------------------------------------------------------------------------

// subsonic branch and equal-area return unchanged against the previous release
TEST( GASMODELS, ExpandSubsonicUnchanged )
{
    Gas tAir;

    real tT2;
    real tP2;
    real tU2;

    ASSERT_TRUE( tAir.expand( 1.0, 300.0, 101325.0, 100.0, 2.0, tT2, tP2, tU2 ) );
    EXPECT_NEAR( tT2 / 303.7722142564524, 1.0, 1.0e-13 );
    EXPECT_NEAR( tP2 / 104314.86160613202, 1.0, 1.0e-13 );
    EXPECT_NEAR( tU2 / 49.177587826604757, 1.0, 1.0e-13 );

    const real tU3 = 3.0 * tAir.c( 500.0, 1.0e5 );
    ASSERT_TRUE( tAir.expand( 1.0, 500.0, 1.0e5, tU3, 1.0, tT2, tP2, tU2 ) );
    EXPECT_EQ( tT2, 500.0 );
    EXPECT_EQ( tP2, 1.0e5 );
    EXPECT_EQ( tU2, tU3 );
}

//------------------------------------------------------------------------------

// cases classified by a 1-D root scan of the step balance with the Korst base pressure, air at 300 K and 1e5 Pa
TEST( GASMODELS, ExpandSupersonicNoState )
{
    Gas tAir;

    const real tT1 = 300.0;
    const real tP1 = 1.0e5;
    const real tC1 = tAir.c( tT1, tP1 );

    real tT2;
    real tP2;
    real tU2;

    // the supersonic root lowers the entropy
    real tU = 1.1194 * tC1;
    EXPECT_FALSE( tAir.expand( 1.0, tT1, tP1, tU, 1.5, tT2, tP2, tU2 ) );
    EXPECT_EQ( tT2, tT1 );
    EXPECT_EQ( tP2, tP1 );
    EXPECT_EQ( tU2, tU );

    const real tU0 = tU;
    EXPECT_FALSE( tAir.expand( 1.0, tT1, tP1, tU, 1.5, tT2, tP2, tU ) );
    EXPECT_EQ( tU, tU0 );

    // no supersonic root
    tU = 1.05 * tC1;
    EXPECT_FALSE( tAir.expand( 1.0, tT1, tP1, tU, 3.0, tT2, tP2, tU2 ) );
    EXPECT_EQ( tT2, tT1 );
    EXPECT_EQ( tP2, tP1 );
    EXPECT_EQ( tU2, tU );

    const real tU5 = tU;
    EXPECT_FALSE( tAir.expand( 1.0, tT1, tP1, tU, 3.0, tT2, tP2, tU ) );
    EXPECT_EQ( tU, tU5 );

    tU = 1.1194 * tC1;
    ASSERT_TRUE( tAir.expand( 1.0, tT1, tP1, tU, 1.2, tT2, tP2, tU2 ) );
    EXPECT_GT( tU2, tAir.c( tT2, tP2 ) );

    // admissible: the balance with the base pressure holds to the tolerance of ExpandSupersonicBase
    tU = 1.3 * tC1;
    ASSERT_TRUE( tAir.expand( 1.0, tT1, tP1, tU, 1.5, tT2, tP2, tU2 ) );

    const real tPb   = tAir.base_pressure( tT1, tP1, tU );
    const real tMass = tAir.rho( tT1, tP1 ) * tU;
    const real tMomentum = tMass * tU + tP1 + tPb * 0.5;

    EXPECT_NEAR( tAir.rho( tT2, tP2 ) * tU2 * 1.5 / tMass, 1.0, 1.0e-9 );
    EXPECT_NEAR( ( tAir.rho( tT2, tP2 ) * tU2 * tU2 * 1.5 + tP2 * 1.5 ) / tMomentum, 1.0, 1.0e-9 );
    EXPECT_NEAR( tAir.h( tT2, tP2 ) + 0.5 * tU2 * tU2, tAir.h( tT1, tP1 ) + 0.5 * tU * tU,
                 1.0e-9 * tAir.cp( tT1, tP1 ) * tT1 );
    EXPECT_GT( tU2, tAir.c( tT2, tP2 ) );
    EXPECT_GT( tAir.s( tT2, tP2 ), tAir.s( tT1, tP1 ) );
}

//------------------------------------------------------------------------------

// states without a base pressure: 5 K above the table floor, and a stagnation state beyond the table
TEST( GASMODELS, BasePressureNoState )
{
    Gas tAir;

    const real tP = 1.0e5;

    real tPb;
    real tPhi = 0.0;

    real tT = gastables::gTmin + 5.0;
    real tU = 2.0 * tAir.c( tT, tP );
    EXPECT_FALSE( tAir.base_pressure( tT, tP, tU, tPb, tPhi ) );
    EXPECT_EQ( tPb, tP );
    EXPECT_TRUE( std::isnan( tPhi ) );

    real tT2;
    real tP2;
    real tU2;
    EXPECT_FALSE( tAir.expand( 1.0, tT, tP, tU, 1.2, tT2, tP2, tU2 ) );
    EXPECT_EQ( tT2, tT );
    EXPECT_EQ( tP2, tP );
    EXPECT_EQ( tU2, tU );

    const real tU0 = tU;
    EXPECT_FALSE( tAir.expand( 1.0, tT, tP, tU, 1.2, tT2, tP2, tU ) );
    EXPECT_EQ( tU, tU0 );

    tT = 2500.0;
    tU = 6.0 * tAir.c( tT, tP );
    tPhi = 0.0;
    EXPECT_FALSE( tAir.base_pressure( tT, tP, tU, tPb, tPhi ) );
    EXPECT_EQ( tPb, tP );
    EXPECT_TRUE( std::isnan( tPhi ) );
    EXPECT_FALSE( tAir.expand( 1.0, tT, tP, tU, 1.2, tT2, tP2, tU2 ) );
    EXPECT_EQ( tT2, tT );
    EXPECT_EQ( tP2, tP );
    EXPECT_EQ( tU2, tU );

    // the matching condition is not met down to the floor
    tT = 150.0;
    tU = 3.0 * tAir.c( tT, tP );
    tPhi = 0.0;
    EXPECT_FALSE( tAir.base_pressure( tT, tP, tU, tPb, tPhi ) );
    EXPECT_EQ( tPb, tP );
    EXPECT_TRUE( std::isnan( tPhi ) );
    EXPECT_FALSE( tAir.expand( 1.0, tT, tP, tU, 1.2, tT2, tP2, tU2 ) );
    EXPECT_EQ( tT2, tT );
    EXPECT_EQ( tP2, tP );
    EXPECT_EQ( tU2, tU );
}

//------------------------------------------------------------------------------

// the status overload returns the value of the value overload; a turning flow expands, so p_b < p
TEST( GASMODELS, BasePressureStatusValue )
{
    Gas tAir;

    const real tT = 300.0;
    const real tP = 1.0e5;

    for( real tMa : { 1.05, 1.5, 2.0, 3.0, 5.0 } )
    {
        const real tU = tMa * tAir.c( tT, tP );

        real tPhi0;
        const real tPb0 = tAir.base_pressure( tT, tP, tU, tPhi0 );

        real tPb;
        real tPhi;
        ASSERT_TRUE( tAir.base_pressure( tT, tP, tU, tPb, tPhi ) );
        EXPECT_EQ( tPb, tPb0 );
        EXPECT_EQ( tPhi, tPhi0 );
        EXPECT_GT( tPb, 0.0 );
        EXPECT_LT( tPb, tP );

        // the velocity may be the variable an output is written to
        real tUPhi = tU;
        real tPb1;
        ASSERT_TRUE( tAir.base_pressure( tT, tP, tUPhi, tPb1, tUPhi ) );
        EXPECT_EQ( tPb1, tPb0 );
        EXPECT_EQ( tUPhi, tPhi0 );

        real tUPb = tU;
        real tPhi1;
        ASSERT_TRUE( tAir.base_pressure( tT, tP, tUPb, tUPb, tPhi1 ) );
        EXPECT_EQ( tUPb, tPb0 );
        EXPECT_EQ( tPhi1, tPhi0 );

        real tUOld = tU;
        EXPECT_EQ( tAir.base_pressure( tT, tP, tUOld, tUOld ), tPb0 );
        EXPECT_EQ( tUOld, tPhi0 );
    }
}

#endif //BELFEM_CL_GM_GAS_PRANDTLMEYER_HPP
