/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Thermal expansion and specific heat of the builtin Hastelloy C-276 against measured data.
 */

#include <array>
#include <cmath>

#include <gtest/gtest.h>

#include "cl_Material.hpp"
#include "cl_Material_HastelloyC276.hpp"

using belfem::real ;
using belfem::uint ;

namespace
{
    struct Probe : public belfem::material::HastelloyC276
    {
        using belfem::material::HastelloyC276::alpha_custom ;
        using belfem::material::HastelloyC276::alpha_switch_temperature ;
        using belfem::material::HastelloyC276::cp_custom ;
    };

    // L( T1 ) / L( T0 ) - 1 from the public alpha, trapezoidal rule on steps of at most 0.25 K
    real
    expansion( const Probe & aMaterial, const real T0, const real T1 )
    {
        const uint n  = static_cast< uint >( std::ceil( std::abs( T1 - T0 ) / 0.25 ) ) ;
        const real dT = ( T1 - T0 ) / n ;

        real tSum = 0.5 * ( aMaterial.alpha( T0 ) + aMaterial.alpha( T1 ) ) ;
        for ( uint k = 1; k < n; ++k )
        {
            tSum += aMaterial.alpha( T0 + k * dT ) ;
        }
        return std::expm1( tSum * dT ) ;
    }
}

// Radcliff 2019, C-276 rod, dL/L in percent against 293.15 K; the curve lies within 0.011 of it
TEST( HastelloyExpansion, ContractionFollowsTheDilatometer )
{
    const std::array< std::array< real, 2 >, 19 > tData = { {
        {   4., -0.2391 }, {  10., -0.2382 }, {  15., -0.2372 }, {  20., -0.2360 }, {  30., -0.2329 },
        {  40., -0.2292 }, {  50., -0.2252 }, {  60., -0.2203 }, {  70., -0.2154 }, {  77., -0.2117 },
        {  90., -0.2043 }, { 100., -0.1978 }, { 125., -0.1793 }, { 150., -0.1584 }, { 175., -0.1349 },
        { 200., -0.1044 }, { 225., -0.0770 }, { 250., -0.0474 }, { 273., -0.0191 } } } ;

    const Probe tHastelloy ;

    for ( const auto & tPoint : tData )
    {
        EXPECT_NEAR( 100. * expansion( tHastelloy, 293.15, tPoint[ 0 ] ), tPoint[ 1 ], 0.015 )
            << "dL/L in percent at T = " << tPoint[ 0 ] << " K" ;
    }
}

// 0.194 % ( Clark 1968, Hastelloy C ) and 0.219 % ( Radcliff 2019, C-276 ), widened by about 0.01 %
TEST( HastelloyExpansion, TotalAgreesWithBothMeasurements )
{
    const Probe tHastelloy ;
    const real tTotal = 100. * expansion( tHastelloy, 10., 273. ) ;

    EXPECT_GT( tTotal, 0.185 ) ;
    EXPECT_LT( tTotal, 0.225 ) ;
}

// mean coefficients from 24 °C, Haynes C-276 data sheet; the curve is 9 % high at 100 °C
TEST( HastelloyExpansion, MeanCoefficientFollowsTheDataSheet )
{
    const std::array< std::array< real, 2 >, 6 > tData = { {
        { 100., 11.2e-6 }, { 200., 12.0e-6 }, { 300., 12.7e-6 },
        { 400., 13.1e-6 }, { 500., 13.3e-6 }, { 600., 13.8e-6 } } } ;

    const Probe tHastelloy ;
    const real T0 = 24. + 273.15 ;

    for ( const auto & tPoint : tData )
    {
        const real T1 = tPoint[ 0 ] + 273.15 ;
        EXPECT_NEAR( expansion( tHastelloy, T0, T1 ) / ( T1 - T0 ), tPoint[ 1 ], 0.1 * tPoint[ 1 ] )
            << "mean coefficient 24 to " << tPoint[ 0 ] << " °C" ;
    }
}

TEST( HastelloyExpansion, AlphaIsPositiveAndRisesToRoomTemperature )
{
    const Probe tHastelloy ;

    real tLast = 0.0 ;
    for ( real T = 4.0; T <= 293.0; T += 0.5 )
    {
        const real tAlpha = tHastelloy.alpha( T ) ;
        ASSERT_GT( tAlpha, tLast ) << "alpha at T = " << T << " K" ;
        tLast = tAlpha ;
    }
}

// on the raw law, since the public spline would hide a jump; over 2e-6 K alpha moves by 2e-14
TEST( HastelloyExpansion, TheBranchesMeet )
{
    const Probe tHastelloy ;
    const real tOffset = 1e-6 ;

    for ( const real T : { tHastelloy.alpha_switch_temperature(), 873.15 } )
    {
        ASSERT_GT( T, 200.0 ) ;
        EXPECT_NEAR( tHastelloy.alpha_custom( T - tOffset ), tHastelloy.alpha_custom( T + tOffset ), 1e-12 )
            << "alpha jumps at T = " << T << " K" ;
    }
}

// Lu et al. 2008, read from the replot in Lu et al. 2017 ( arXiv 1704.04275 ), Fig. 3; the curve lies within 3.4 %
TEST( HastelloySpecificHeat, FollowsTheMeasurement )
{
    const std::array< std::array< real, 2 >, 12 > tData = { {
        {  24.70,  12.13 }, {  31.15,  22.29 }, {  39.21,  41.3 }, {  49.47,  72.1 },
        {  62.40, 115.7  }, {  78.70, 168.7  }, {  99.22, 224.0 }, { 125.16, 275.5 },
        { 157.84, 318.7  }, { 199.17, 351.7  }, { 248.80, 378.1 }, { 300.00, 391.9 } } } ;

    const Probe tHastelloy ;

    for ( const auto & tPoint : tData )
    {
        EXPECT_NEAR( tHastelloy.cp( tPoint[ 0 ] ), tPoint[ 1 ], 0.04 * tPoint[ 1 ] )
            << "cp at T = " << tPoint[ 0 ] << " K" ;
    }
}

// the Debye temperature is fitted to this value; 300 K is a knot of the spline
TEST( HastelloySpecificHeat, MeetsTheAnchor )
{
    const Probe tHastelloy ;
    EXPECT_NEAR( tHastelloy.cp( 300.0 ), 392.0, 1e-6 ) ;
}

// a walk over the raw law, across all its pieces; the curvature alone changes the slope by 0.008 per step at most
TEST( HastelloySpecificHeat, ThePiecesMeetInValueAndSlope )
{
    const Probe tHastelloy ;
    const real h = 0.05 ;

    real tSlope = ( tHastelloy.cp_custom( 1.0 + h ) - tHastelloy.cp_custom( 1.0 ) ) / h ;
    for ( uint k = 1; k < 8000; ++k )
    {
        const real T = 1.0 + k * h ;
        const real tNext = ( tHastelloy.cp_custom( T + h ) - tHastelloy.cp_custom( T ) ) / h ;
        ASSERT_NEAR( tNext, tSlope, 0.02 ) << "cp or its slope jumps near T = " << T << " K" ;
        tSlope = tNext ;
    }
}

TEST( HastelloySpecificHeat, RisesWithTemperature )
{
    const Probe tHastelloy ;

    real tLast = tHastelloy.cp( 4.0 ) ;
    ASSERT_GT( tLast, 0.0 ) ;

    // the steepest slope is 3.4 J/(kg K) per kelvin, near 50 K
    for ( real T = 4.5; T <= 1600.0; T += 0.5 )
    {
        const real tCp = tHastelloy.cp( T ) ;
        ASSERT_GT( tCp, tLast ) << "cp at T = " << T << " K" ;
        ASSERT_LT( tCp - tLast, 2.0 ) << "cp jumps at T = " << T << " K" ;
        tLast = tCp ;
    }
}
