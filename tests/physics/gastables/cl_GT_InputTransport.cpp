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
#include "fn_GT_data_path.hpp"
#include "cl_GT_InputTransport.hpp"
#include "cl_GT_RefGas.hpp"
#include "GT_TestAccess.hpp"

using namespace belfem;
using namespace belfem::gastables;

TEST( GASTABLES, input_transport )
{
    // go two steps up
    string tDataPath = gastables::data_path();

    // open the thermo file
    gastables::InputTransport tTransport( tDataPath + "/trans.inp" );

    // create a new reference gas
    gastables::RefGas * tGas = new gastables::RefGas( "CH2Cl2" );

    tTransport.read_data( tGas );

    // test composition
    real tEpsilon = 1e-9;

    // test number of polynomials
    EXPECT_EQ( int( TestAccess::viscosity_polys( *tGas ).size() ), 2 );
    EXPECT_EQ( int( TestAccess::conductivity_polys( *tGas ).size() ), 2 );

    // test coefficients
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::viscosity_polys( *tGas )(0) )( 0 ), 0.57185884e0 , tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::viscosity_polys( *tGas )(0) )( 1 ), -0.34599168e3, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::viscosity_polys( *tGas )(0) )( 2 ),  0.32975791e5, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::viscosity_polys( *tGas )(0) )( 3 ), 0.21786059e1, tEpsilon );

    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::conductivity_polys( *tGas )(0) )( 0 ), 0.25979341E00 , tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::conductivity_polys( *tGas )(0) )( 1 ), -0.10510041e4, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::conductivity_polys( *tGas )(0) )( 2 ),  0.11078850e6, tEpsilon );
    EXPECT_NEAR( TestAccess::coefficients( *TestAccess::conductivity_polys( *tGas )(0) )( 3 ), 0.51956543e1, tEpsilon );


    // test temperature range
    EXPECT_NEAR( TestAccess::viscosity_polys( *tGas )(0)->T_min(), 300.0, tEpsilon );
    EXPECT_NEAR( TestAccess::viscosity_polys( *tGas )(0)->T_max(), 1000.0, tEpsilon );
    EXPECT_NEAR( TestAccess::conductivity_polys( *tGas )(0)->T_min(), 300.0, tEpsilon );
    EXPECT_NEAR( TestAccess::conductivity_polys( *tGas )(0)->T_max(), 1000.0, tEpsilon );
    delete tGas;

}

// fractional range boundaries from trans.inp ( N2 low-temperature polys
// start at 63.7 K ) — regression gate for the Tmin/Tmax window clipping,
// audit finding C12
TEST( GASTABLES, input_transport_fractional_range )
{
    string tDataPath = gastables::data_path();

    gastables::InputTransport tTransport( tDataPath + "/trans.inp" );

    gastables::RefGas * tGas = new gastables::RefGas( "N2" );

    tTransport.read_data( tGas );

    real tEpsilon = 1e-9;

    EXPECT_NEAR( TestAccess::viscosity_polys( *tGas )(0)->T_min(), 63.7, tEpsilon );
    EXPECT_NEAR( TestAccess::conductivity_polys( *tGas )(0)->T_min(), 63.7, tEpsilon );
    EXPECT_NEAR( TestAccess::conductivity_polys( *tGas )(0)->T_max(), 126.1, tEpsilon );

    delete tGas;
}