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

#include <gtest/gtest.h>
#include <cmath>

#include "typedefs.hpp"
#include "cl_Communicator.hpp"
#include "cl_Vector.hpp"
#include "fn_r2.hpp"
#include "fn_linspace.hpp"
#include "GT_globals.hpp"
#include "cl_Gas.hpp"

#include "cl_GM_EoS_Methane.hpp"

using namespace belfem;
using namespace belfem::gastables;
using namespace belfem::gasmodels;

// caloric consistency of the real-gas assembly: dh/dT = cp, ds/dT = cp/T
TEST( GASMODELS, Gas_Caloric_FD )
{
    Cell<string> tSpecies = { "CH4" };
    Vector<real> tMolarFractions = { 1.0 };

    Gas tGas( tSpecies, tMolarFractions, GasModel::SRK );

    const uint tN = 31;
    Vector<real> tT = linspace( 250.0, 800.0, tN );
    const real tP = 1e5;

    Vector<real> tValues( tN );
    Vector<real> tExpect( tN );

    // dh/dT == cp
    for ( uint k = 0; k < tN; ++k )
    {
        tValues( k ) = tGas.cp( tT( k ), tP );
        tExpect( k ) = (   tGas.h( tT( k ) * 1.001, tP )
                         - tGas.h( tT( k ) * 0.999, tP ) )
                       / ( 0.002 * tT( k ) );
    }
    EXPECT_NEAR( r2( tValues, tExpect ), 1.0, 1e-6 );

    // ds/dT == cp/T
    for ( uint k = 0; k < tN; ++k )
    {
        tValues( k ) = tGas.cp( tT( k ), tP ) / tT( k );
        tExpect( k ) = (   tGas.s( tT( k ) * 1.001, tP )
                         - tGas.s( tT( k ) * 0.999, tP ) )
                       / ( 0.002 * tT( k ) );
    }
    EXPECT_NEAR( r2( tValues, tExpect ), 1.0, 1e-6 );
}

// in the low-pressure limit the real-gas sound speed must approach the
// ideal value sqrt( gamma R T ) ( regression gate for the missing cp
// factor in realgas_c, audit finding M5 )
TEST( GASMODELS, Gas_SoundSpeed_IdgasLimit )
{
    Cell<string> tSpecies = { "CH4" };
    Vector<real> tMolarFractions = { 1.0 };

    Gas tGas( tSpecies, tMolarFractions, GasModel::SRK );

    const real tT = 300.0;
    const real tP = 1e3;    // low pressure: departures negligible

    real tC     = tGas.c( tT, tP );
    real tGamma = tGas.gamma( tT, tP );
    real tR     = tGas.R( tT, tP );

    real tExpect = std::sqrt( tGamma * tR * tT );

    EXPECT_NEAR( tC, tExpect, tExpect * 1e-2 );
}

// at the reference pressure the cubic models are documented to reduce to
// the ideal gas model ( comment block above Gas::realgas_cp ); serves as
// the numeric probe for the suspected mSref double-count ( cl_Gas.cpp,
// audit finding M8 ). Enable after adjudication.
TEST( GASMODELS, DISABLED_Gas_Entropy_RefState )
{
    Cell<string> tSpecies = { "N2", "O2" };
    Vector<real> tMix = { 0.79, 0.21 };

    Gas tIdgas( tSpecies, tMix, GasModel::IDGAS );
    Gas tSRK(   tSpecies, tMix, GasModel::SRK );

    const real tT = gastables::gTref;
    const real tP = gastables::gPref;

    real tExpect = tIdgas.s( tT, tP );
    real tValue  = tSRK.s( tT, tP );

    EXPECT_NEAR( tValue, tExpect, std::abs( tExpect ) * 1e-4 );
}

// u = h - p v must hold for the Helmholtz reference offsets
// ( regression gate for the double pv subtraction in
// Helmholtz::set_reference_point, audit finding M9 )
TEST( GASMODELS, Helmholtz_u_Consistency )
{
    Gas tRef( "CH4" );
    EoS_Methane tGas( tRef );

    const real tT = 300.0;
    const real tP = 1e5;

    real tExpect = tGas.h( tT, tP ) - tP * tGas.v( tT, tP );
    real tValue  = tGas.u( tT, tP );

    EXPECT_NEAR( tValue, tExpect, std::abs( tExpect ) * 1e-6 + 1.0 );
}

//------------------------------------------------------------------------------

// the heat spline of a mixture: enthalpy, heat capacity and entropy are
// continuous across the table points and agree with one another
TEST( GASMODELS, Gas_HeatSpline_Derived )
{
    Cell<string> tSpecies = { "N2", "O2", "Ar", "CO2", "H2O" };
    Vector<real> tMolarFractions = { 0.70, 0.18, 0.02, 0.04, 0.06 };

    Gas tGas( tSpecies, tMolarFractions );
    const Spline & tSpline = tGas.heat_spline();

    const real tG[ 4 ] = { 0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363 };
    const real tW[ 4 ] = { 0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763 };

    for ( uint k = 41; k < 2599; ++k )
    {
        const real a = 5.0 * k;
        const real b = a + 5.0;

        ASSERT_NEAR( tSpline.eval( a, k - 1 ) - tSpline.eval( a, k ), 0.0, 1e-12 * 1000.0 * a ) << a;
        ASSERT_NEAR( tSpline.deval( a, k - 1 ) / tSpline.deval( a, k ), 1.0, 1e-9 ) << a;
        ASSERT_NEAR( tSpline.entropy( a, k - 1 ) / tSpline.entropy( a, k ), 1.0, 1e-12 ) << a;

        real tDh = 0.0;
        real tDs = 0.0;
        for ( uint q = 0; q < 8; ++q )
        {
            const real t = ( q < 4 ? -tG[ q ] : tG[ q - 4 ] );
            const real w = tW[ q % 4 ] * 0.5 * ( b - a );
            const real T = 0.5 * ( a + b ) + 0.5 * ( b - a ) * t;
            tDh += w * tSpline.deval( T, k );
            tDs += w * tSpline.deval( T, k ) / T;
        }
        ASSERT_NEAR( ( tSpline.eval( b, k ) - tSpline.eval( a, k ) ) / tDh, 1.0, 1e-9 ) << a;
        ASSERT_NEAR( ( tSpline.entropy( b, k ) - tSpline.entropy( a, k ) ) / tDs, 1.0, 1e-8 ) << a;
    }
}

//------------------------------------------------------------------------------

// the same numbers from every linear algebra backend, inside the joining
// polynomial at 1000 K and far up the table
TEST( GASMODELS, Gas_Mixture_AllBackends )
{
    Cell<string> tSpecies = { "N2", "O2", "Ar", "CO2", "H2O" };
    Vector<real> tMolarFractions = { 0.70, 0.18, 0.02, 0.04, 0.06 };

    Gas tGas( tSpecies, tMolarFractions );

    const real tT[ 5 ] = { 300.0, 998.0, 1003.0, 6000.0, 11000.0 };
    const real tP = 1e5;

    // cp, dcpdT, h, s, mu, lambda
    const real tRef[ 5 ][ 6 ] = {
        { 1020.2804949992729, 0.11448059400495136, -740141.77341200225, 6962.6469353579578, 1.7830759882244459e-05, 0.024904206466671581 },
        { 1179.6005896548643, 0.21494887819644187, 24289.780314829317, 8259.3960954519443, 4.3060501628285274e-05, 0.066821725071916485 },
        { 1180.67257848649, 0.21371393441242464, 30190.465863282559, 8265.2938421755243, 4.3207202430481403e-05, 0.067100521344278075 },
        { 1435.2198166768931, 0.02806522372737752, 6816100.9392186552, 10634.663158825528, 0.00015153579195909168, 0.30473330271259136 },
        { 1754.5694575839357, 0.10316197286327126, 14605560.586416747, 11569.595550389442, 0.00024068529588035112, 0.60090566381923216 } };

    for ( uint c = 0; c < 5; ++c )
    {
        const real tValue[ 6 ] = { tGas.cp( tT[ c ], tP ), tGas.dcpdT( tT[ c ], tP ), tGas.h( tT[ c ], tP ),
                                   tGas.s( tT[ c ], tP ), tGas.mu( tT[ c ], tP ), tGas.lambda( tT[ c ], tP ) };
        for ( uint q = 0; q < 6; ++q )
        {
            EXPECT_NEAR( tValue[ q ] / tRef[ c ][ q ], 1.0, 1e-12 ) << q << " at " << tT[ c ];
        }
    }
}

//------------------------------------------------------------------------------

// the enthalpies of the components, weighted by their mass fractions, are the
// enthalpy of an ideal gas mixture, and each of them integrates its cp
TEST( GASMODELS, Gas_Component_Enthalpy )
{
    Cell<string> tSpecies = { "H2", "O2", "H2O", "H", "N2" };
    Vector<real> tMolarFractions = { 0.20, 0.15, 0.10, 0.05, 0.50 };

    Gas tGas( tSpecies, tMolarFractions );
    const Vector<real> & tY = tGas.mass_fractions();

    const real tP = 1e5;

    for ( real T : { 300.0, 998.0, 1003.0, 2500.0, 5000.0 } )
    {
        real tSum = 0.0;
        for ( uint k = 0; k < tSpecies.size(); ++k )
        {
            const real h = tGas.h( k, T, tP );
            tSum += tY( k ) * h;

            // half a kelvin to either side
            EXPECT_NEAR( ( tGas.h( k, T + 0.5, tP ) - tGas.h( k, T - 0.5, tP ) )
                         / tGas.cp( k, T, tP ), 1.0, 1e-4 )
                    << tSpecies( k ) << " at " << T;
        }

        EXPECT_NEAR( tSum, tGas.h( T, tP ), 1e-6 * tGas.cp( T, tP ) * T ) << T;
    }
}
