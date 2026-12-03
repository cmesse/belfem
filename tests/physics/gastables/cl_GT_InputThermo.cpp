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

#include "typedefs.hpp"
#include "constants.hpp"
#include "fn_GT_data_path.hpp"
#include "cl_GT_InputThermo.hpp"
#include "cl_GT_RefGas.hpp"
#include "cl_GT_GasData.hpp"
#include "GT_TestAccess.hpp"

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
    EXPECT_EQ( int( TestAccess::heat_polys( *tGas ).size() ), 2 );

    // test coefficients
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::heat_polys( *tGas )(0) )( 0 ), 2.6966993650e4 , tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::heat_polys( *tGas )(0) )( 1 ), -4.67883227e2, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::heat_polys( *tGas )(0) )( 2 ), 5.24480942e0, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::heat_polys( *tGas )(0) )( 3 ), 2.530121349e-2, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::heat_polys( *tGas )(0) )( 4 ), -3.50844352e-5, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::heat_polys( *tGas )(0) )( 5 ), 2.354353958e-8, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::heat_polys( *tGas )(0) )( 6 ), -6.246161130e-12, tEpsilon );

    // test temperature range
    EXPECT_NEAR( TestAccess::heat_polys( *tGas )(0)->T_min(), 200.0, tEpsilon );
    EXPECT_NEAR( TestAccess::heat_polys( *tGas )(0)->T_max(), 1000.0, tEpsilon );

    // test reference parameters
    EXPECT_NEAR( TestAccess::stored_enthalpy_constant( *TestAccess::heat_polys( *tGas )(0) ), -5.198382730e4, tEpsilon );
    EXPECT_NEAR( TestAccess::stored_entropy_constant( *TestAccess::heat_polys( *tGas )(0) ), 8.532887803e-1, tEpsilon );

    delete tGas;
}

//------------------------------------------------------------------------------

// O3: entropy of both intervals meets at 1000 K
TEST( GASTABLES, input_thermo_ozone_entropy )
{
    gastables::InputThermo tThermo( gastables::data_path() + "/thermo.inp" );

    gastables::RefGas tGas( "O3" );

    tThermo.read_data( &tGas );

    ASSERT_GE( int( TestAccess::heat_polys( tGas ).size() ), 2 );

    const gastables::HeatPoly * tLow  = TestAccess::heat_polys( tGas )( 0 );
    const gastables::HeatPoly * tHigh = TestAccess::heat_polys( tGas )( 1 );

    ASSERT_EQ( tLow->T_max(), 1000.0 );
    ASSERT_EQ( tHigh->T_min(), 1000.0 );

    EXPECT_NEAR( tLow->S( 1000.0 ) / constant::Rm,
                 tHigh->S( 1000.0 ) / constant::Rm, 1.0e-4 );

    // NIST-JANAF table O-056, J/(mol K)
    EXPECT_NEAR( tHigh->S( 2000.0 ), 336.469, 0.01 );
}

//------------------------------------------------------------------------------

// CH3O2: Tsang and Hampson 1986, J. Phys. Chem. Ref. Data 15, page 1278
TEST( GASTABLES, input_thermo_methylperoxy )
{
    gastables::InputThermo tThermo( gastables::data_path() + "/thermo.inp" );

    gastables::RefGas tGas( "CH3O2" );

    tThermo.read_data( &tGas );

    ASSERT_GE( int( TestAccess::heat_polys( tGas ).size() ), 2 );

    const gastables::HeatPoly * tLow  = TestAccess::heat_polys( tGas )( 0 );
    const gastables::HeatPoly * tHigh = TestAccess::heat_polys( tGas )( 1 );

    ASSERT_EQ( tLow->T_max(), 1000.0 );
    ASSERT_EQ( tHigh->T_min(), 1000.0 );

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

