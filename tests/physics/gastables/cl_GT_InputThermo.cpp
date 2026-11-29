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

#define protected public
#define private   public
#include "typedefs.hpp"
#include "constants.hpp"
#include "fn_GT_data_path.hpp"
#include "cl_GT_InputThermo.hpp"
#include "cl_GT_RefGas.hpp"
#include "cl_GT_GasData.hpp"
#undef protected
#undef private

using namespace belfem;
using namespace belfem::gastables;

TEST( GASTABLES, input_thermo )
{
    // go two steps up
    string tDataPath = gastables::data_path();

    // open the thermo file
    gastables::InputThermo tThermo( tDataPath + "/thermo.inp" );

    // create a new reference gas
    gastables::RefGas * tGas = new gastables::RefGas( "CF2ClBr" );

    tThermo.read_data( tGas );


    // test composition

    real tEpsilon = 1e-9;

    EXPECT_NEAR( tGas->component_multiplicity("C"),  1.0, tEpsilon );
    EXPECT_NEAR( tGas->component_multiplicity("F"),  2.0, tEpsilon );
    EXPECT_NEAR( tGas->component_multiplicity("Cl"),  1.0, tEpsilon );
    EXPECT_NEAR( tGas->component_multiplicity("Br"),  1.0, tEpsilon );
    EXPECT_NEAR( tGas->component_multiplicity("Xe"),  0.0, tEpsilon );

    // test molar mass
    EXPECT_NEAR( tGas->M(), 0.1653645064, tEpsilon );

    // test formation enthalpy
    EXPECT_NEAR( tGas->reference_formation_enthalpy(), -435.0e3, tEpsilon );

    // test number of polynomials
    EXPECT_EQ( int( tGas->mHeatPolys.size() ), 2 );

    // test coefficients
    EXPECT_NEAR( tGas->mHeatPolys(0)->mCoefficients( 0 ), 2.6966993650e4 , tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mCoefficients( 1 ), -4.67883227e2, tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mCoefficients( 2 ), 5.24480942e0, tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mCoefficients( 3 ), 2.530121349e-2, tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mCoefficients( 4 ), -3.50844352e-5, tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mCoefficients( 5 ), 2.354353958e-8, tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mCoefficients( 6 ), -6.246161130e-12, tEpsilon );

    // test temperature range
    EXPECT_NEAR( tGas->mHeatPolys(0)->mTmin, 200.0, tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mTmax, 1000.0, tEpsilon );

    // test reference parameters
    EXPECT_NEAR( tGas->mHeatPolys(0)->mEnthalpyConstant, -5.198382730e4, tEpsilon );
    EXPECT_NEAR( tGas->mHeatPolys(0)->mEntropyConstant, 8.532887803e-1, tEpsilon );

    delete tGas;
}

//------------------------------------------------------------------------------

// ozone, NIST-JANAF table O-056: the entropy of the two intervals of the record
// meets at 1000 K, and the upper one gives the tabulated value. The data are
// read only, because creating a gas rebuilds the integration constants
TEST( GASTABLES, input_thermo_ozone_entropy )
{
    gastables::InputThermo tThermo( gastables::data_path() + "/thermo.inp" );

    gastables::RefGas tGas( "O3" );

    tThermo.read_data( &tGas );

    ASSERT_GE( int( tGas.mHeatPolys.size() ), 2 );

    const gastables::HeatPoly * tLow  = tGas.mHeatPolys( 0 );
    const gastables::HeatPoly * tHigh = tGas.mHeatPolys( 1 );

    ASSERT_EQ( tLow->mTmax, 1000.0 );
    ASSERT_EQ( tHigh->mTmin, 1000.0 );

    EXPECT_NEAR( tLow->S( 1000.0 ) / constant::Rm,
                 tHigh->S( 1000.0 ) / constant::Rm, 1.0e-4 );

    // J/(mol K) at 2000 K
    EXPECT_NEAR( tHigh->S( 2000.0 ), 336.469, 0.01 );
}

//------------------------------------------------------------------------------

// CH3O2: the 200-1000 K interval against the table of the article the record
// cites ( Tsang and Hampson 1986, J. Phys. Chem. Ref. Data 15, page 1278 ), and
// continuity with the upper interval at 1000 K. The data are read only
TEST( GASTABLES, input_thermo_methylperoxy )
{
    gastables::InputThermo tThermo( gastables::data_path() + "/thermo.inp" );

    gastables::RefGas tGas( "CH3O2" );

    tThermo.read_data( &tGas );

    ASSERT_GE( int( tGas.mHeatPolys.size() ), 2 );

    const gastables::HeatPoly * tLow  = tGas.mHeatPolys( 0 );
    const gastables::HeatPoly * tHigh = tGas.mHeatPolys( 1 );

    ASSERT_EQ( tLow->mTmax, 1000.0 );
    ASSERT_EQ( tHigh->mTmin, 1000.0 );

    // T in K, cp and S in J/(mol K)
    const real tTable[ 4 ][ 3 ] = { { 300.0, 54.693, 262.914 }, { 500.0, 74.551, 295.750 },
                                    { 700.0, 88.697, 323.227 }, { 900.0, 98.742, 346.791 } };

    for ( uint k = 0; k < 4; ++k )
    {
        EXPECT_NEAR( tLow->Cp( tTable[ k ][ 0 ] ), tTable[ k ][ 1 ], 0.3 ) << tTable[ k ][ 0 ];
        EXPECT_NEAR( tLow->S( tTable[ k ][ 0 ] ), tTable[ k ][ 2 ], 0.15 ) << tTable[ k ][ 0 ];
    }

    EXPECT_NEAR( tLow->H( 1000.0 ) / ( constant::Rm * 1000.0 ),
                 tHigh->H( 1000.0 ) / ( constant::Rm * 1000.0 ), 1.0e-4 );
    EXPECT_NEAR( tLow->S( 1000.0 ) / constant::Rm, tHigh->S( 1000.0 ) / constant::Rm, 1.0e-4 );
    EXPECT_NEAR( tLow->Cp( 1000.0 ) / constant::Rm, tHigh->Cp( 1000.0 ) / constant::Rm, 0.03 );
}

