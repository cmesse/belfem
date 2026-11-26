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

// The transport interval below the lowest tabulated one: Sutherland's law matched
// in value and slope (cl_GT_TransportPolySutherland). The interval is built from a
// record's 1000-5000 K coefficients alone (share/fluid/trans.inp) and compared with
// the record's own 250-1000 K fit (argon viscosity) and with reference data of the
// NIST Chemistry WebBook, SRD 69, Thermophysical Properties of Fluid Systems, at
// 0.01 MPa (argon and nitrogen conductivity).

#include <cmath>
#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_GT_TransportPoly.hpp"
#include "cl_GT_TransportPolySutherland.hpp"
#include "cl_GT_RefGasFactory.hpp"
#include "cl_GT_RefGas.hpp"

using namespace belfem;
using namespace belfem::gastables;

namespace
{
    // share/fluid/trans.inp, argon viscosity (micropoise)
    const Vector< real > tArgonHot = { 0.69357334, 0.70953943E+02, -0.28386007E+05, 0.14856447E+01 };   // 1000-5000 K
    const Vector< real > tArgonMid = { 0.61205763, -0.67714354E+02, 0.19040660E+03, 0.21588272E+01 };   //  250-1000 K

    // share/fluid/trans.inp, conductivity (microwatt / ( cm K )), 1000-5000 K
    const Vector< real > tArgonHotC    = { 0.69075463, 0.62676058E+02, -0.25667413E+05, 0.12664189E+01 };
    const Vector< real > tNitrogenHotC = { 0.88407146, 0.13357293E+03, -0.11429640E+05, 0.24417019 };
}

//------------------------------------------------------------------------------

TEST( GASTABLES, TransportSutherland_C1_join )
{
    TransportPoly tHot( TransportPolyType::VISCOSITY, 1000.0, 5000.0, tArgonHot );
    TransportPolySutherland tCryo( TransportPolyType::VISCOSITY, 1000.0,
                                   tHot.rawpoly( 1000.0 ), tHot.drawpoly( 1000.0 ) );

    EXPECT_GT( tCryo.sutherland_temperature(), 0.0 );
    EXPECT_NEAR( tCryo.eval( 1000.0 ) / tHot.eval( 1000.0 ), 1.0, 1e-13 );
    EXPECT_NEAR( tCryo.deval( 1000.0 ) / tHot.deval( 1000.0 ), 1.0, 1e-12 );

    // the analytic first and second derivatives against central differences
    const real tH = 1e-3;
    for ( real tT : { 50.0, 300.0, 900.0 } )
    {
        const real tD  = ( tCryo.rawpoly( tT + tH ) - tCryo.rawpoly( tT - tH ) ) / ( 2.0 * tH );
        const real tDD = ( tCryo.drawpoly( tT + tH ) - tCryo.drawpoly( tT - tH ) ) / ( 2.0 * tH );
        EXPECT_NEAR( tCryo.drawpoly( tT ), tD, 1e-8 * std::abs( tD ) );
        EXPECT_NEAR( tCryo.ddrawpoly( tT ), tDD, 1e-5 * std::abs( tDD ) );
    }
}

//------------------------------------------------------------------------------

TEST( GASTABLES, TransportSutherland_argon_validation )
{
    TransportPoly tHot( TransportPolyType::VISCOSITY, 1000.0, 5000.0, tArgonHot );
    TransportPoly tMid( TransportPolyType::VISCOSITY, 250.0, 1000.0, tArgonMid );
    TransportPolySutherland tCryo( TransportPolyType::VISCOSITY, 1000.0,
                                   tHot.rawpoly( 1000.0 ), tHot.drawpoly( 1000.0 ) );

    // Sutherland from the >= 1000 K data alone: within 7 % of the record's own
    // fit at 300 K and 2 % at 500 K
    EXPECT_NEAR( tCryo.eval( 300.0 ) / tMid.eval( 300.0 ), 1.0, 0.07 );
    EXPECT_NEAR( tCryo.eval( 500.0 ) / tMid.eval( 500.0 ), 1.0, 0.02 );

    // falsifier: the former interval, the tangent of ln mu in T, misses by > 40 %
    const real tTangent = tHot.eval( 1000.0 )
            * std::exp( tHot.drawpoly( 1000.0 ) * ( 300.0 - 1000.0 ) );
    EXPECT_GT( tTangent / tMid.eval( 300.0 ), 1.4 );
}

//------------------------------------------------------------------------------

TEST( GASTABLES, TransportSutherland_power_law_fallback )
{
    // a slope n = 0.3 admits no positive Sutherland temperature
    const real tT0 = 500.0;
    const real tN  = 0.3;
    TransportPolySutherland tCryo( TransportPolyType::CONDUCTIVITY, tT0, 2.0, tN / tT0 );

    EXPECT_EQ( tCryo.sutherland_temperature(), -1.0 );
    EXPECT_NEAR( tCryo.rawpoly( tT0 ), 2.0, 1e-14 );
    EXPECT_NEAR( tCryo.drawpoly( tT0 ) * tT0, tN, 1e-14 );
    EXPECT_NEAR( tCryo.rawpoly( 50.0 ) - tCryo.rawpoly( tT0 ), tN * std::log( 50.0 / tT0 ), 1e-12 );
}

//------------------------------------------------------------------------------

TEST( GASTABLES, TransportSutherland_finite_at_zero )
{
    // Gas::remix_transport samples from T = 0 and divides species values by each
    // other: the interval must stay positive and finite there (constant below 1 K)
    TransportPoly tHot( TransportPolyType::VISCOSITY, 1000.0, 5000.0, tArgonHot );
    TransportPolySutherland tCryo( TransportPolyType::VISCOSITY, 1000.0,
                                   tHot.rawpoly( 1000.0 ), tHot.drawpoly( 1000.0 ) );
    EXPECT_GT( tCryo.eval( 0.0 ), 0.0 );
    EXPECT_TRUE( std::isfinite( tCryo.rawpoly( 0.0 ) ) );
    EXPECT_EQ( tCryo.eval( 0.0 ), tCryo.eval( 1.0 ) );
    EXPECT_EQ( tCryo.drawpoly( 0.5 ), 0.0 );
}

//------------------------------------------------------------------------------

TEST( GASTABLES, TransportSutherland_atomic_oxygen )
{
    // atomic oxygen's trans.inp record starts at 1000 K
    RefGasFactory tFactory;
    RefGas * tGas = tFactory.create_refgas( "O" );

    const real tMu  = tGas->mu( 1000.0 );
    const real tLam = tGas->lambda( 1000.0 );

    // continuous at the join
    EXPECT_NEAR( tGas->mu( 999.999 ) / tMu, 1.0, 1e-5 );
    EXPECT_NEAR( tGas->lambda( 999.999 ) / tLam, 1.0, 1e-5 );

    // a dilute gas: mu and lambda fall well below their 1000 K values at low T
    // (the former tangent kept mu(200 K) at 0.52 mu(1000 K))
    EXPECT_LT( tGas->mu( 200.0 ) / tMu, 0.25 );
    EXPECT_GT( tGas->mu( 200.0 ) / tMu, 0.10 );
    EXPECT_LT( tGas->lambda( 200.0 ) / tLam, 0.25 );

    // monatomic gas: lambda = 15/4 R mu / M holds in the data at 1000 K. Below it
    // the ratio is ( T + S_mu ) / ( T + S_lambda ), constant only where the two
    // records have the same slope at 1000 K, as atomic oxygen's nearly do
    const real tRatio1000 = tLam / tMu;
    EXPECT_NEAR( ( tGas->lambda( 300.0 ) / tGas->mu( 300.0 ) ) / tRatio1000, 1.0, 1e-3 );

    delete tGas;
}

//------------------------------------------------------------------------------

TEST( GASTABLES, TransportSutherland_conductivity_vs_NIST )
{
    // NIST WebBook SRD 69 at 0.01 MPa, 300 K: argon 0.0178075, nitrogen 0.0259393 W/(m K)
    TransportPoly tAr( TransportPolyType::CONDUCTIVITY, 1000.0, 5000.0, tArgonHotC );
    TransportPoly tN2( TransportPolyType::CONDUCTIVITY, 1000.0, 5000.0, tNitrogenHotC );
    TransportPolySutherland tArCryo( TransportPolyType::CONDUCTIVITY, 1000.0,
                                     tAr.rawpoly( 1000.0 ), tAr.drawpoly( 1000.0 ) );
    TransportPolySutherland tN2Cryo( TransportPolyType::CONDUCTIVITY, 1000.0,
                                     tN2.rawpoly( 1000.0 ), tN2.drawpoly( 1000.0 ) );

    // monatomic argon within 7 %; polyatomic nitrogen within 18 %: Sutherland's
    // form does not carry the internal-energy part of a polyatomic conductivity
    EXPECT_NEAR( tArCryo.eval( 300.0 ) / 0.0178075, 1.0, 0.07 );
    EXPECT_NEAR( tN2Cryo.eval( 300.0 ) / 0.0259393, 1.0, 0.18 );

    // falsifier: the former tangent of ln lambda in T is > 40 % high for both
    for ( const TransportPoly * tPoly : { &tAr, &tN2 } )
    {
        const real tReference = tPoly == &tAr ? 0.0178075 : 0.0259393;
        const real tTangent = tPoly->eval( 1000.0 )
                * std::exp( tPoly->drawpoly( 1000.0 ) * ( 300.0 - 1000.0 ) );
        EXPECT_GT( tTangent / tReference, 1.4 );
    }
}

//------------------------------------------------------------------------------

TEST( GASTABLES, TransportSutherland_edge_cases )
{
    // a slope just below 3/2 would make S overflow: the power law takes over
    TransportPolySutherland tSteep( TransportPolyType::VISCOSITY, 1000.0, 1.0, ( 1.5 - 1e-9 ) / 1000.0 );
    EXPECT_EQ( tSteep.sutherland_temperature(), -1.0 );
    EXPECT_TRUE( std::isfinite( tSteep.rawpoly( 300.0 ) ) );
    EXPECT_NEAR( tSteep.rawpoly( 1000.0 ), 1.0, 1e-13 );

    // a record that starts below 1 K: the floor moves to T0 / 2, the join stays C1
    TransportPolySutherland tCold( TransportPolyType::VISCOSITY, 0.8, 1.0, 0.7 / 0.8 );
    EXPECT_NEAR( tCold.rawpoly( 0.8 ), 1.0, 1e-13 );
    EXPECT_NEAR( tCold.drawpoly( 0.8 ) * 0.8, 0.7, 1e-13 );
    EXPECT_EQ( tCold.rawpoly( 0.1 ), tCold.rawpoly( 0.4 ) );
}
