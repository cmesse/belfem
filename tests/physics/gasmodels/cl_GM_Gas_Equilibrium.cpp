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
#include <limits>

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "assert.hpp"
#include "constants.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"
#include "cl_Cell.hpp"
#include "fn_gesv.hpp"
#include "fn_sum.hpp"
#include "GT_globals.hpp"
#include "cl_Gas.hpp"
#include "cl_GT_RefGas.hpp"
#include "cl_GT_RefGasFactory.hpp"

using namespace belfem;

/*
 * Equilibrium with condensed species. The expected composition of the fuel-rich
 * state comes from a separate minimisation of the Gibbs energy with the same
 * species list and the NASA polynomials of share/fluid/thermo.inp, written
 * independently of this library.
 */
namespace
{
    const Cell< string > gSpecies = { "CH4", "C2H6", "CO", "CO2", "H2", "H2O", "C(gr)", "O2" };

    const real gT = 587.97;
    const real gP = 1.125e7;

    // methane and oxygen at an oxidiser to fuel mass ratio, no carbon
    Vector< real >
    feed( Gas & aGas, const real aOF )
    {
        Vector< real > tX( aGas.number_of_components(), 0.0 );
        const real tFuel = 1.0 / ( 1.0 + aOF ) / aGas.component( 0 )->data()->M();
        const real tOxidiser = aOF / ( 1.0 + aOF ) / aGas.component( 7 )->data()->M();
        tX( 0 ) = tFuel / ( tFuel + tOxidiser );
        tX( 7 ) = tOxidiser / ( tFuel + tOxidiser );
        return tX;
    }

    // element amounts per element, as ratios to the first
    Vector< real >
    element_ratios( Gas & aGas, const Vector< real > & aX )
    {
        const Matrix< real > & tA = aGas.formation_table();
        Vector< real > tB( tA.n_cols(), 0.0 );
        for ( uint e = 0; e < tA.n_cols(); ++e )
        {
            for ( uint k = 0; k < tA.n_rows(); ++k )
            {
                tB( e ) += tA( k, e ) * aX( k );
            }
        }
        const real tScale = sum( tB );
        tB /= tScale;
        return tB;
    }

    // chemical potentials against multipliers fitted from the gas species here
    void
    check_stationarity( Gas & aGas, const real T, const real p, const Vector< real > & aX,
                        const real aMin = 1e-8 )
    {
        const uint n = aGas.number_of_components();
        const Matrix< real > & tA = aGas.formation_table();
        const uint m = tA.n_cols();

        Vector< real > tMu( n, 0.0 );
        aGas.Gibbs( T, tMu );
        tMu /= constant::Rm * T;

        real tGas = 0.0;
        for ( uint k = 0; k < n; ++k )
        {
            if ( ! aGas.component( k )->is_condensed() )
            {
                tGas += aX( k );
            }
        }
        Vector< real > tFull( tMu );
        for ( uint k = 0; k < n; ++k )
        {
            if ( ! aGas.component( k )->is_condensed() && aX( k ) > aMin )
            {
                tFull( k ) += std::log( p / gastables::gPref * aX( k ) / tGas );
            }
        }

        Matrix< real > tN( m, m, 0.0 );
        Vector< real > tPi( m, 0.0 );
        Vector< int_t > tPivot( m, 0 );
        for ( uint k = 0; k < n; ++k )
        {
            if ( ! aGas.component( k )->is_condensed() && aX( k ) > aMin )
            {
                for ( uint i = 0; i < m; ++i )
                {
                    for ( uint j = 0; j < m; ++j )
                    {
                        tN( i, j ) += tA( k, i ) * tA( k, j );
                    }
                    tPi( i ) += tA( k, i ) * tFull( k );
                }
            }
        }
        gesv( tN, tPi, tPivot );

        for ( uint k = 0; k < n; ++k )
        {
            real tResidual = tFull( k );
            for ( uint e = 0; e < m; ++e )
            {
                tResidual -= tA( k, e ) * tPi( e );
            }

            if ( aGas.component( k )->is_condensed() )
            {
                if ( aX( k ) > 0.0 )
                {
                    EXPECT_NEAR( tResidual, 0.0, 1e-6 ) << "present condensed species " << k;
                }
                else
                {
                    EXPECT_GE( tResidual, -1e-8 ) << "absent condensed species " << k;
                }
            }
            else if ( aX( k ) > aMin )
            {
                EXPECT_NEAR( tResidual, 0.0, 1e-6 ) << "gas species " << k;
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Equilibrium_Condensed_FuelRich )
{
    Vector< real > tZero( gSpecies.size(), 1.0 / gSpecies.size() );
    Gas tGas( gSpecies, tZero );

    Vector< real > tX = feed( tGas, 0.1418 );
    tGas.compute_equilibrium( gT, gP, tX );

    const real tExpected[ 8 ] = { 0.80967956, 0.00004067, 0.00000396, 0.00220307,
                                  0.00712753, 0.11973920, 0.06120600, 0.0 };
    for ( uint k = 0; k < 8; ++k )
    {
        EXPECT_NEAR( tX( k ), tExpected[ k ], 2e-4 ) << "species " << k;
    }

    // the small species relative to their own size
    EXPECT_NEAR( tX( 1 ) / tExpected[ 1 ], 1.0, 1e-2 );
    EXPECT_NEAR( tX( 2 ) / tExpected[ 2 ], 1.0, 1e-2 );

    check_stationarity( tGas, gT, gP, tX );
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Equilibrium_Condensed_Balances )
{
    Vector< real > tStart( gSpecies.size(), 1.0 / gSpecies.size() );
    Gas tGas( gSpecies, tStart );

    const real tT[ 5 ] = { 500.0, 700.0, 900.0, 1200.0, 1500.0 };
    const real tOF[ 5 ] = { 0.1, 0.2, 0.4, 0.7, 1.0 };

    for ( uint c = 0; c < 5; ++c )
    {
        Vector< real > tX = feed( tGas, tOF[ c ] );
        const Vector< real > tBefore = element_ratios( tGas, tX );
        tGas.compute_equilibrium( tT[ c ], gP, tX );
        const Vector< real > tAfter = element_ratios( tGas, tX );

        for ( uint e = 0; e < tBefore.length(); ++e )
        {
            EXPECT_NEAR( tAfter( e ) / tBefore( e ), 1.0, 1e-9 ) << "state " << c;
        }
        EXPECT_NEAR( sum( tX ), 1.0, 1e-12 );
        check_stationarity( tGas, tT[ c ], gP, tX );
    }
}

//------------------------------------------------------------------------------

// the input holds carbon, the oxygen-rich result must not
TEST( GASMODELS, Equilibrium_Condensed_Removal )
{
    const Cell< string > tWith = { "CH4", "CO", "CO2", "H2", "H2O", "O2", "C(gr)" };
    const Cell< string > tWithout = { "CH4", "CO", "CO2", "H2", "H2O", "O2" };

    Vector< real > tA( 7, 0.0 );
    tA( 0 ) = 0.1; tA( 5 ) = 0.8; tA( 6 ) = 0.1;
    Vector< real > tB( 6, 0.0 );
    tB( 0 ) = 0.1; tB( 2 ) = 0.1; tB( 5 ) = 0.7;
    tB /= 0.9;

    Gas tGasA( tWith, tA );
    Gas tGasB( tWithout, tB );

    tGasA.compute_equilibrium( 1500.0, 1.0e6, tA );
    tGasB.compute_equilibrium( 1500.0, 1.0e6, tB );

    EXPECT_EQ( tA( 6 ), 0.0 );
    for ( uint k = 0; k < 6; ++k )
    {
        EXPECT_NEAR( tA( k ), tB( k ), 1e-7 ) << "species " << k;
    }
    check_stationarity( tGasA, 1500.0, 1.0e6, tA );
}

//------------------------------------------------------------------------------

// an all-gas mixture in which the number of moles changes. The mole fractions
// come from a separate minimisation of the Gibbs energy with the same species
// and the NASA polynomials of share/fluid/thermo.inp, written independently of
// this library; the property data of the library differ from a direct
// evaluation of that file by up to some 1e-5 in a mole fraction. R, s, mu,
// lambda and h are values of this library, kept against unintended change
TEST( GASMODELS, Equilibrium_Gas_Reference )
{
    const Cell< string > tSpecies = { "CH4", "CO", "CO2", "H2", "H2O", "O2", "OH", "H" };
    const real tT[ 3 ] = { 900.0, 1800.0, 3200.0 };
    const real tP[ 3 ] = { 1.0e5, 2.0e6, 9.0e6 };
    const real tRefX[ 3 ][ 8 ] = {
        { 3.7255986653e-46, 1.31864175991e-12, 0.299999997357, 6.06000273405e-12, 0.599999977106, 0.0999999903208, 3.52090780701e-08, 2.87953582228e-16 },
        { 7.74173906496e-23, 4.35970754153e-05, 0.299889272994, 2.2822815908e-05, 0.599462187397, 0.0998206598653, 0.000761076799947, 3.83052794357e-07 },
        { 8.76850861222e-13, 0.0485850559924, 0.23713354918, 0.0138998631275, 0.528310417428, 0.113617254691, 0.0549564096468, 0.00349744993358 } };
    const real tRefProps[ 3 ][ 5 ] = {
        { 305.54509943392372, 9099.8740029464007, 3.7333031039427562e-05, 0.071716728397341889, -8453324.9236545376 },
        { 305.61347757896442, 9398.1532000574407, 6.5576971231213777e-05, 0.16553015304968496, -6860246.4536696896 },
        { 320.8169641055585, 10455.023724039222, 0.00010043661747495456, 0.30016873555259199, -2994966.1941262623 } };

    for ( uint c = 0; c < 3; ++c )
    {
        Vector< real > tX( 8, 0.0 );
        tX( 0 ) = 0.3; tX( 5 ) = 0.7;
        Gas tGas( tSpecies, tX );
        const Vector< real > tBefore = element_ratios( tGas, tX );
        tGas.remix_to_equilibrium( tT[ c ], tP[ c ] );

        for ( uint k = 0; k < 8; ++k )
        {
            EXPECT_NEAR( tGas.molar_fractions()( k ), tRefX[ c ][ k ], 5e-6 ) << tSpecies( k ) << " at " << tT[ c ];
        }
        const Vector< real > tAfter = element_ratios( tGas, tGas.molar_fractions() );
        for ( uint e = 0; e < tAfter.length(); ++e )
        {
            EXPECT_NEAR( tAfter( e ), tBefore( e ), 1e-8 );
        }
        // the solver converges on an absolute step, so traces are not stationary
        // to this accuracy
        check_stationarity( tGas, tT[ c ], tP[ c ], tGas.molar_fractions(), 1e-6 );

        EXPECT_NEAR( tGas.R( tT[ c ], tP[ c ] ) / tRefProps[ c ][ 0 ], 1.0, 1e-8 );
        EXPECT_NEAR( tGas.s( tT[ c ], tP[ c ] ) / tRefProps[ c ][ 1 ], 1.0, 1e-8 );
        EXPECT_NEAR( tGas.mu( tT[ c ], tP[ c ] ) / tRefProps[ c ][ 2 ], 1.0, 1e-7 );
        EXPECT_NEAR( tGas.lambda( tT[ c ], tP[ c ] ) / tRefProps[ c ][ 3 ], 1.0, 1e-7 );
        EXPECT_NEAR( tGas.h( tT[ c ], tP[ c ] ) / tRefProps[ c ][ 4 ], 1.0, 1e-8 );
    }
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Equilibrium_Condensed_MixtureProperties )
{
    Vector< real > tStart( gSpecies.size(), 1.0 / gSpecies.size() );
    Gas tGas( gSpecies, tStart );

    Vector< real > tX = feed( tGas, 0.1418 );
    tGas.compute_equilibrium( gT, gP, tX );
    tGas.remix( tX );

    EXPECT_NEAR( tGas.R( gT, gP ), 488.0, 0.2 );
    EXPECT_NEAR( tGas.rho( gT, gP ), 39.20, 0.05 );

    // entropy written out: every species at the reference pressure, the
    // pressure and mixing terms for the gas moles only
    real tGasFraction = 0.0;
    real tMass = 0.0;
    real tEntropy = 0.0;
    for ( uint k = 0; k < gSpecies.size(); ++k )
    {
        const real tM = tGas.component( k )->data()->M();
        Gas tPure( gSpecies( k ), GasModel::IDGAS );
        tMass += tX( k ) * tM;
        tEntropy += tX( k ) * tM * tPure.s( gT, gastables::gPref );
        if ( ! tGas.component( k )->is_condensed() )
        {
            tGasFraction += tX( k );
        }
    }
    real tMixing = 0.0;
    for ( uint k = 0; k < gSpecies.size(); ++k )
    {
        const real y = tX( k ) / tGasFraction;
        if ( ! tGas.component( k )->is_condensed() && y > 1e-9 )
        {
            tMixing += y * std::log( y );
        }
    }
    const real tR = constant::Rm * tGasFraction / tMass;
    tEntropy = tEntropy / tMass - tR * ( std::log( gP / gastables::gPref ) + tMixing );

    EXPECT_NEAR( tGas.M( gT, gP ), tMass, 1e-12 );
    EXPECT_NEAR( tGas.R( gT, gP ), tR, 1e-9 );
    EXPECT_NEAR( tGas.s( gT, gP ) / tEntropy, 1.0, 1e-10 );

    // mass and mole input agree
    const real tByMoles = tGas.R( gT, gP );
    const Vector< real > tY( tGas.mass_fractions() );
    tGas.remix_mass( tY );
    EXPECT_NEAR( tGas.R( gT, gP ) / tByMoles, 1.0, 1e-12 );

    // transport properties are those of the gas without the solid
    const Cell< string > tGasOnly = { "CH4", "C2H6", "CO", "CO2", "H2", "H2O", "O2" };
    const uint tIndex[ 7 ] = { 0, 1, 2, 3, 4, 5, 7 };
    Vector< real > tZ( 7, 0.0 );
    for ( uint k = 0; k < 7; ++k )
    {
        tZ( k ) = tX( tIndex[ k ] ) / tGasFraction;
    }
    Gas tCarrier( tGasOnly, tZ );

    // the transport splines amplify a change of the last digits of a fraction
    // to about 1e-8, which sets the tolerance
    EXPECT_NEAR( tGas.mu( gT, gP ) / tCarrier.mu( gT, gP ), 1.0, 1e-7 );
    EXPECT_NEAR( tGas.lambda( gT, gP ) / tCarrier.lambda( gT, gP ), 1.0, 1e-7 );
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Equilibrium_Condensed_Refusals )
{
    const bool tThrow = assert::throw_on_error();
    assert::set_throw_on_error( true );

    {
        // carbon has no gas species to be carried by
        const Cell< string > tSpecies = { "H2", "H2O", "O2", "C(gr)" };
        Vector< real > tX( 4, 0.25 );
        Gas tGas( tSpecies, tX );
        EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) );
    }
    {
        const Cell< string > tSpecies = { "CH4", "H2", "C(gr)", "C(gr)" };
        Vector< real > tX( 4, 0.25 );
        Gas tGas( tSpecies, tX );
        EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) );
    }
    {
        const Cell< string > tSpecies = { "CH4", "H2", "C(gr)" };
        Vector< real > tX( 3, 1.0 / 3.0 );
        EXPECT_ANY_THROW( Gas( tSpecies, tX, GasModel::SRK ) );
    }

    {
        // charged species together with a condensed one
        // solvable without the ions: only the refusal can stop it
        const Cell< string > tSpecies = { "CH4", "H2", "CO", "O+", "e-", "C(gr)" };
        Vector< real > tX( 6, 1.0 / 6.0 );
        Gas tGas( tSpecies, tX );
        EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) );
    }
    {
        const Cell< string > tSpecies = { "CH4", "H2", "C(gr)" };
        Vector< real > tX( 3, 1.0 / 3.0 );
        Gas tGas( tSpecies, tX );
        EXPECT_ANY_THROW( tGas.compute_equilibrium( 0.0, 1.0e5, tX ) );
        EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, -1.0, tX ) );
    }
    {
        // a trace of oxygen below what can be balanced
        const Cell< string > tSpecies = { "CH4", "H2", "O2", "H2O", "C(gr)" };
        Vector< real > tX( 5, 0.0 );
        tX( 0 ) = 0.5; tX( 1 ) = 0.5; tX( 2 ) = 1.0e-15;
        Gas tGas( tSpecies, tX );
        EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) );
    }

    assert::set_throw_on_error( tThrow );
}

//------------------------------------------------------------------------------

// inputs the solver cannot use are errors, on every path through it
TEST( GASMODELS, Equilibrium_InputRefusals )
{
    const bool tThrow = assert::throw_on_error();
    assert::set_throw_on_error( true );

    const real tNan = std::numeric_limits< real >::quiet_NaN();
    const real tInf = std::numeric_limits< real >::infinity();

    // gas only, with a condensed component, ionised, one component. The last
    // returns its result for any input the checks let through
    const Cell< Cell< string > > tLists = {
        { "N2", "O2", "NO" }, { "CH4", "H2", "C(gr)" }, { "N2", "N", "N+", "e-" }, { "N2" } };

    for ( uint l = 0; l < tLists.size(); ++l )
    {
        const uint n = tLists( l ).size();
        Vector< real > tFeed( n, 0.0 );
        tFeed( 0 ) = 1.0;
        Gas tGas( tLists( l ), tFeed );

        for ( const real tBad : { 0.0, -1.0, tNan, tInf, -tInf } )
        {
            Vector< real > tX( tFeed );
            EXPECT_ANY_THROW( tGas.compute_equilibrium( tBad, 1.0e5, tX ) ) << l << " T " << tBad;
            EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, tBad, tX ) ) << l << " p " << tBad;
        }
        for ( const real tBad : { -2.0e-12, tNan, tInf, -tInf } )
        {
            Vector< real > tX( tFeed );
            tX( n - 1 ) = tBad;
            EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) ) << l << " x " << tBad;
        }
        {
            Vector< real > tX( n, 0.0 );
            EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) ) << l;
        }
        for ( const uint tLength : { n - 1, n + 1 } )
        {
            Vector< real > tX( tLength, 1.0 );
            EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) ) << l << " " << tLength;
        }
        {
            // finite entries whose sum is not
            Vector< real > tX( n, std::numeric_limits< real >::max() );
            if ( n > 1 )
            {
                EXPECT_ANY_THROW( tGas.compute_equilibrium( 1000.0, 1.0e5, tX ) ) << l;
            }
        }
    }

    assert::set_throw_on_error( tThrow );
}

//------------------------------------------------------------------------------

// round-off below zero counts as zero
TEST( GASMODELS, Equilibrium_RoundOffBelowZero )
{
    const Cell< string > tSpecies = { "N2", "O2", "NO", "Ar" };
    Vector< real > tX( 4, 0.0 );
    tX( 0 ) = 0.8; tX( 1 ) = 0.2;
    Gas tGas( tSpecies, tX );

    Vector< real > tA( tX );
    tGas.compute_equilibrium( 2000.0, 1.0e5, tA );

    // the bound itself belongs to the range
    for ( const real tBelow : { -1.0e-13, -1.0e-12 } )
    {
        Vector< real > tB( tX );
        tB( 3 ) = tBelow;
        tGas.compute_equilibrium( 2000.0, 1.0e5, tB );

        EXPECT_EQ( tB( 3 ), 0.0 );
        for ( uint k = 0; k < 4; ++k )
        {
            EXPECT_EQ( tA( k ), tB( k ) ) << k << " " << tBelow;
        }
    }
}

//------------------------------------------------------------------------------

//------------------------------------------------------------------------------

// elements that occur only together among the species taking part give one
// balance; a mixture that cannot react returns its feed
TEST( GASMODELS, Equilibrium_DependentElements )
{
    // lists, and feeds in which carbon is absent or hydrogen and oxygen are
    // bound in water
    const Cell< Cell< string > > tLists = {
        { "N2", "H2O", "CO", "C(gr)" }, { "H2O", "CO2", "C(gr)" }, { "CO2", "N2", "C(gr)" } };
    const real tFeeds[ 3 ][ 4 ] = { { 0.7, 0.3, 0.0, 0.0 }, { 1.0, 0.0, 0.0, 0.0 },
                                    { 0.4, 0.4, 0.2, 0.0 } };

    for ( uint l = 0; l < 3; ++l )
    {
        const uint n = tLists( l ).size();
        Vector< real > tFeed( n, 0.0 );
        for ( uint k = 0; k < n; ++k )
        {
            tFeed( k ) = tFeeds[ l ][ k ];
        }
        Gas tGas( tLists( l ), tFeed );

        for ( const real T : { 400.0, 1500.0, 4000.0 } )
        {
            Vector< real > tX( tFeed );
            tGas.compute_equilibrium( T, 1.0e5, tX );
            for ( uint k = 0; k < n; ++k )
            {
                EXPECT_NEAR( tX( k ), tFeed( k ), 1.0e-10 ) << "list " << l << " species " << k << " at " << T;
            }
        }
    }
}

//------------------------------------------------------------------------------

// the set of balances follows the feed from call to call
TEST( GASMODELS, Equilibrium_DependentAfterIndependent )
{
    const Cell< string > tSpecies = { "N2", "H2O", "CO", "H2", "CO2", "C(gr)" };
    Vector< real > tStart( 6, 1.0 / 6.0 );
    Gas tGas( tSpecies, tStart );

    Vector< real > tAll( 6, 0.0 );
    tAll( 1 ) = 0.5; tAll( 2 ) = 0.5;
    Vector< real > tFirst( tAll );
    tGas.compute_equilibrium( 1200.0, 1.0e5, tFirst );
    EXPECT_GT( tFirst( 3 ), 0.01 );
    const Vector< real > tBefore = element_ratios( tGas, tAll );
    const Vector< real > tAfter = element_ratios( tGas, tFirst );
    for ( uint e = 0; e < tBefore.length(); ++e )
    {
        EXPECT_NEAR( tAfter( e ), tBefore( e ), 1.0e-9 ) << "element " << e;
    }

    // nitrogen alone, then the first feed again
    Vector< real > tOne( 6, 0.0 );
    tOne( 0 ) = 1.0;
    tGas.compute_equilibrium( 1200.0, 1.0e5, tOne );
    EXPECT_EQ( tOne( 0 ), 1.0 );
    for ( uint k = 1; k < 6; ++k )
    {
        EXPECT_EQ( tOne( k ), 0.0 ) << k;
    }

    Vector< real > tAgain( tAll );
    tGas.compute_equilibrium( 1200.0, 1.0e5, tAgain );
    for ( uint k = 0; k < 6; ++k )
    {
        EXPECT_EQ( tAgain( k ), tFirst( k ) ) << k;
    }
}

//------------------------------------------------------------------------------

// a reaction between species with the same element proportions: one balance
// for hydrogen and oxygen, checked against the equilibrium condition written out
TEST( GASMODELS, Equilibrium_DependentReaction )
{
    const Cell< string > tSpecies = { "OH", "H2O2", "Ar", "C(gr)" };
    Vector< real > tStart( 4, 0.25 );
    Gas tGas( tSpecies, tStart );

    for ( const real T : { 1200.0, 1500.0, 2000.0 } )
    {
        for ( const real p : { 1.0e5, 1.0e7 } )
        {
            Vector< real > tX( 4, 0.0 );
            tX( 0 ) = 0.8; tX( 2 ) = 0.2;
            tGas.compute_equilibrium( T, p, tX );

            Vector< real > tG( 4, 0.0 );
            tGas.Gibbs( T, tG );
            tG /= constant::Rm * T;
            const real tDimer = tG( 1 ) + std::log( p / gastables::gPref * tX( 1 ) );
            const real tTwice = 2.0 * ( tG( 0 ) + std::log( p / gastables::gPref * tX( 0 ) ) );

            EXPECT_GT( tX( 0 ), 1.0e-4 ) << T << " " << p;
            EXPECT_GT( tX( 1 ), 1.0e-4 ) << T << " " << p;
            EXPECT_NEAR( tDimer, tTwice, 1.0e-8 ) << T << " " << p;
            // argon against the hydroxyl of both species
            EXPECT_NEAR( tX( 2 ) / ( tX( 0 ) + 2.0 * tX( 1 ) ), 0.25, 1.0e-9 ) << T << " " << p;
            EXPECT_EQ( tX( 3 ), 0.0 );
        }

        // argon alone on the same object, between the states
        Vector< real > tArgon( 4, 0.0 );
        tArgon( 2 ) = 1.0;
        tGas.compute_equilibrium( T, 1.0e5, tArgon );
        EXPECT_EQ( tArgon( 2 ), 1.0 );
    }
}

//------------------------------------------------------------------------------

// dependent lists that cannot be solved are errors that say why
TEST( GASMODELS, Equilibrium_DependentRefusals )
{
    const bool tThrow = assert::throw_on_error();
    assert::set_throw_on_error( true );

    auto tMessage = []( Gas & aGas, const real T, Vector< real > aX )
    {
        try
        {
            aGas.compute_equilibrium( T, 1.0e5, aX );
        }
        catch ( const std::exception & tError )
        {
            return string( tError.what() );
        }
        return string();
    };

    {
        // graphite has no data at 190 K, and the carbon of the feed exceeds
        // what carbon dioxide holds
        const Cell< string > tSpecies = { "CO2", "N2", "C(gr)" };
        Vector< real > tX( 3, 0.0 );
        tX( 0 ) = 0.5; tX( 2 ) = 0.5;
        Gas tGas( tSpecies, tX );
        EXPECT_NE( tMessage( tGas, 190.0, tX ).find( "do not match" ), string::npos );
    }
    {
        // the solver for ionised lists keeps every balance: NO and NO+ hold
        // nitrogen and oxygen one to one
        const Cell< string > tSpecies = { "NO", "NO+", "e-" };
        Vector< real > tX( 3, 0.0 );
        tX( 0 ) = 1.0;
        Gas tGas( tSpecies, tX );
        EXPECT_NE( tMessage( tGas, 8000.0, tX ).find( "fixed proportions" ), string::npos );
    }
    {
        // and solves an independent one
        const Cell< string > tSpecies = { "N2", "N", "N+", "e-" };
        Vector< real > tX( 4, 0.0 );
        tX( 0 ) = 1.0;
        Gas tGas( tSpecies, tX );
        EXPECT_EQ( tMessage( tGas, 12000.0, tX ), string() );
    }

    assert::set_throw_on_error( tThrow );
}

//------------------------------------------------------------------------------

// the gas constant follows the gas moles down to very small amounts
TEST( GASMODELS, Equilibrium_Condensed_LittleGas )
{
    const Cell< string > tSpecies = { "H2", "C(gr)" };
    Vector< real > tX( 2, 0.0 );
    tX( 0 ) = 0.5; tX( 1 ) = 0.5;
    Gas tGas( tSpecies, tX );

    const real tGasMoles[ 3 ] = { 1.0e-3, 5.0e-7, 1.0e-12 };

    for ( real y : tGasMoles )
    {
        tX( 0 ) = y; tX( 1 ) = 1.0 - y;
        tGas.remix( tX );
        const real tR = constant::Rm * y / tGas.M( 1000.0, 1.0e5 );
        EXPECT_NEAR( tGas.R( 1000.0, 1.0e5 ) / tR, 1.0, 1e-9 ) << "gas fraction " << y;
    }
}

//------------------------------------------------------------------------------

// remix_to_equilibrium hands the member fractions to the solver; a condensed
// species outside its data range is not offered
TEST( GASMODELS, Equilibrium_Condensed_Remix )
{
    Vector< real > tStart( gSpecies.size(), 1.0 / gSpecies.size() );
    Gas tGas( gSpecies, tStart );

    Vector< real > tX = feed( tGas, 0.1418 );
    tGas.remix( tX );
    tGas.remix_to_equilibrium( gT, gP );
    tGas.compute_equilibrium( gT, gP, tX );

    for ( uint k = 0; k < gSpecies.size(); ++k )
    {
        EXPECT_NEAR( tGas.molar_fractions()( k ), tX( k ), 1e-9 ) << "species " << k;
    }

    // graphite data start at 200 K
    Vector< real > tCold = feed( tGas, 1.0 );
    tGas.compute_equilibrium( 190.0, 1.0e5, tCold );
    EXPECT_EQ( tCold( 6 ), 0.0 );
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Equilibrium_PhaseField )
{
    gastables::RefGasFactory tFactory;

    const Cell< string > tLabels = { "C(gr)", "O2", "CH4" };
    const bool tExpected[ 3 ] = { true, false, false };

    for ( uint k = 0; k < 3; ++k )
    {
        gastables::RefGas * tGas = tFactory.create_refgas( tLabels( k ) );
        EXPECT_EQ( tGas->is_condensed(), tExpected[ k ] ) << tLabels( k );
        delete tGas;
    }
}
