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

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "assert.hpp"
#include "constants.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"
#include "cl_Cell.hpp"
#include "GT_globals.hpp"
#include "cl_Gas.hpp"
#include "cl_GT_RefGas.hpp"

using namespace belfem;

/*
 * The default gas, standard air. N, NO and O are listed with zero mole fraction
 * so that an equilibrium can dissociate it.
 */
namespace
{
    uint
    species_index( Gas & aGas, const string & aLabel )
    {
        for ( uint k = 0; k < aGas.number_of_components(); ++k )
        {
            if ( aGas.component( k )->label() == aLabel )
            {
                return k;
            }
        }
        BELFEM_ERROR( false, "default air has no species %s", aLabel.c_str() );
        return 0;
    }
}

//------------------------------------------------------------------------------

TEST( GASMODELS, DefaultAir_Species )
{
    Gas tAir;

    ASSERT_EQ( tAir.number_of_components(), 17u );

    const Cell< string > tLast = { "N", "NO", "O" };
    for ( uint k = 0; k < 3; ++k )
    {
        EXPECT_EQ( tAir.component( 14 + k )->label(), tLast( k ) );
        EXPECT_EQ( tAir.molar_fractions()( 14 + k ), 0.0 );
    }
}

//------------------------------------------------------------------------------

// the composition is frozen unless an equilibrium is asked for: species without
// a mole fraction change no property. Reference values: the same mixture with the
// 14 species of non-zero mole fraction only
TEST( GASMODELS, DefaultAir_Frozen )
{
    const real tT[ 3 ] = { 300.0, 1000.0, 6000.0 };
    const real tP[ 3 ] = { 1.0e5, 1.0e7, 1.0e5 };

    // R, cp, h, s, mu, lambda
    const real tRef[ 3 ][ 6 ] = {
        { 287.05793064734706, 1004.8375316487108, 296244.58131957048, 6870.6307690846297,
          1.8550267493526166e-05, 0.026133600195304491 },
        { 287.05793064734706, 1141.0457397269524, 1042285.1981458651, 6814.8297129295706,
          4.3315293326953413e-05, 0.065608544172703523 },
        { 287.05793064734706, 1360.6808665316585, 7514086.8181776144, 10404.319965018869,
          0.00015126598505431463, 0.28408414044876018 } };

    Gas tAir;
    for ( uint c = 0; c < 3; ++c )
    {
        const real T = tT[ c ];
        const real p = tP[ c ];
        EXPECT_NEAR( tAir.R( T, p ) / tRef[ c ][ 0 ], 1.0, 1e-12 );
        EXPECT_NEAR( tAir.cp( T, p ) / tRef[ c ][ 1 ], 1.0, 1e-12 );
        EXPECT_NEAR( tAir.h( T, p ) / tRef[ c ][ 2 ], 1.0, 1e-12 );
        EXPECT_NEAR( tAir.s( T, p ) / tRef[ c ][ 3 ], 1.0, 1e-12 );
        EXPECT_NEAR( tAir.mu( T, p ) / tRef[ c ][ 4 ], 1.0, 1e-12 );
        EXPECT_NEAR( tAir.lambda( T, p ) / tRef[ c ][ 5 ], 1.0, 1e-12 );
    }
}

//------------------------------------------------------------------------------

// species without a mole fraction change no frozen property, to the last bit:
// the default gas against the same mixture without N, NO and O
TEST( GASMODELS, DefaultAir_FrozenEqualsMixtureWithout )
{
    const Cell< string > tSpecies = { "Ar", "CH4", "CO", "CO2", "H2", "He", "Kr",
                                      "N2", "N2O", "Ne", "NO2", "O2", "O3", "Xe" };
    const Vector< real > tX = { 9.34e-3, 2.0e-6, 2.5e-7, 3.14e-4, 5.0e-7, 5.24e-6, 1.14e-6,
                                7.8084e-1, 3.1e-7, 1.818e-5, 2.0e-8, 2.0948e-1, 8.0e-6, 8.7e-8 };

    Gas tAir;
    Gas tWithout( tSpecies, tX );

    for ( uint k = 0; k < tSpecies.size(); ++k )
    {
        ASSERT_EQ( tAir.component( k )->label(), tSpecies( k ) );
        EXPECT_EQ( tAir.molar_fractions()( k ), tWithout.molar_fractions()( k ) ) << tSpecies( k );
    }

    for ( const real p : { 1.0e2, 1.0e5, 1.0e6, 1.0e7 } )
    {
        for ( real T = 100.0; T <= 6000.0; T += 50.0 )
        {
            SCOPED_TRACE( T );
            EXPECT_EQ( tAir.R( T, p ), tWithout.R( T, p ) );
            EXPECT_EQ( tAir.M( T, p ), tWithout.M( T, p ) );
            EXPECT_EQ( tAir.cp( T, p ), tWithout.cp( T, p ) );
            EXPECT_EQ( tAir.cv( T, p ), tWithout.cv( T, p ) );
            EXPECT_EQ( tAir.h( T, p ), tWithout.h( T, p ) );
            EXPECT_EQ( tAir.s( T, p ), tWithout.s( T, p ) );
            EXPECT_EQ( tAir.rho( T, p ), tWithout.rho( T, p ) );
            EXPECT_EQ( tAir.gamma( T, p ), tWithout.gamma( T, p ) );
            EXPECT_EQ( tAir.c( T, p ), tWithout.c( T, p ) );
            EXPECT_EQ( tAir.mu( T, p ), tWithout.mu( T, p ) );
            EXPECT_EQ( tAir.lambda( T, p ), tWithout.lambda( T, p ) );
            EXPECT_EQ( tAir.Pr( T, p ), tWithout.Pr( T, p ) );
        }
    }

    EXPECT_EQ( tAir.T_from_h( tAir.h( 1234.5, 1.0e5 ), 1.0e5 ),
               tWithout.T_from_h( tWithout.h( 1234.5, 1.0e5 ), 1.0e5 ) );
    EXPECT_EQ( tAir.isen_p( 300.0, 1.0e5, 900.0 ), tWithout.isen_p( 300.0, 1.0e5, 900.0 ) );
    EXPECT_EQ( tAir.isen_T( 300.0, 1.0e5, 5.0e5 ), tWithout.isen_T( 300.0, 1.0e5, 5.0e5 ) );
}

//------------------------------------------------------------------------------

// hot air dissociates: element balance, and the equilibrium condition written
// out for the three reactions that form N, O and NO
TEST( GASMODELS, DefaultAir_Dissociates )
{
    const real p = 1.0e5;

    for ( const real T : { 3000.0, 6000.0 } )
    {
        Gas tAir;
        const Vector< real > tStart( tAir.molar_fractions() );

        tAir.remix_to_equilibrium( T, p );
        const Vector< real > tX( tAir.molar_fractions() );

        const uint tN2 = species_index( tAir, "N2" );
        const uint tO2 = species_index( tAir, "O2" );
        const uint tN  = species_index( tAir, "N" );
        const uint tNO = species_index( tAir, "NO" );
        const uint tO  = species_index( tAir, "O" );

        // element amounts, as ratios to argon, which takes part in no reaction
        const Matrix< real > & tA = tAir.formation_table();
        const uint tAr = species_index( tAir, "Ar" );
        for ( uint e = 0; e < tA.n_cols(); ++e )
        {
            real tBefore = 0.0;
            real tAfter = 0.0;
            for ( uint k = 0; k < tA.n_rows(); ++k )
            {
                tBefore += tA( k, e ) * tStart( k );
                tAfter  += tA( k, e ) * tX( k );
            }
            EXPECT_NEAR( tAfter / tX( tAr ), tBefore / tStart( tAr ), 1e-7 * tBefore / tStart( tAr ) + 1e-12 )
                    << "element " << e << " at " << T << " K";
        }

        Vector< real > tG( tAir.number_of_components(), 0.0 );
        tAir.Gibbs( T, tG );
        tG /= constant::Rm * T;

        auto tPotential = [ & ]( const uint k )
        {
            return tG( k ) + std::log( p / gastables::gPref * tX( k ) );
        };

        ASSERT_GT( tX( tO ), 1e-8 );
        ASSERT_GT( tX( tNO ), 1e-8 );
        EXPECT_NEAR( tPotential( tO2 ), 2.0 * tPotential( tO ), 1e-6 ) << T;
        EXPECT_NEAR( tPotential( tN2 ) + tPotential( tO2 ), 2.0 * tPotential( tNO ), 1e-6 ) << T;
        ASSERT_GT( tX( tN ), 1e-8 );
        EXPECT_NEAR( tPotential( tN2 ), 2.0 * tPotential( tN ), 1e-6 ) << T;

        // composition from a separate minimisation of the Gibbs energy (element
        // potentials and total moles) with the formation Gibbs values of this
        // library; R is a value of this library, kept against unintended change
        const uint tRow = T > 5000.0 ? 1 : 0;
        const real tRefX[ 2 ][ 5 ] = {
            { 0.742662389241, 0.161673296806, 1.19874774224e-05, 0.0406698755414, 0.045495020556 },
            { 0.50532812358, 0.000248857807741, 0.168776777067, 0.00787264531993, 0.310409505503 } };
        const real tRefR[ 2 ] = { 293.76090521702929, 377.56749350442681 };
        const uint tIndex[ 5 ] = { tN2, tO2, tN, tNO, tO };
        for ( uint k = 0; k < 5; ++k )
        {
            EXPECT_NEAR( tX( tIndex[ k ] ), tRefX[ tRow ][ k ], 1e-8 ) << tAir.component( tIndex[ k ] )->label() << " at " << T;
        }
        EXPECT_NEAR( tAir.R( T, p ) / tRefR[ tRow ], 1.0, 1e-8 ) << T;

        if ( T > 5000.0 )
        {
            EXPECT_GT( tX( tO ), 0.3 );
            EXPECT_GT( tX( tN ), 0.14 );
            EXPECT_GT( tAir.R( T, p ), 370.0 );
        }
    }
}

//------------------------------------------------------------------------------
