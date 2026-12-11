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
#include <cstdint>
#include <cstring>
#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_Cell.hpp"

#include "cl_Gas.hpp"
#include "cl_GT_RefGas.hpp"
#include "GT_globals.hpp"
#include "GT_TestAccess.hpp"
#include "GM_TestAccess.hpp"

using namespace belfem;

// reference: the same mixture rules over every species; zero terms drop exactly
namespace
{
    // calls aCheck after every composition change
    template< typename Check >
    void
    mixtures( Check aCheck )
    {
        auto tTake = [ & ]( Gas & aGas ) { aCheck( aGas ); };

        {
            // default air: zero fractions and one below the mixture-rule cut
            Gas tGas;
            const Vector< real > tAir( tGas.molar_fractions() );
            const Vector< real > tAirMass( tGas.mass_fractions() );
            tTake( tGas );

            Vector< real > tTwo( tAir.length(), 0.0 );
            tTwo( 7 ) = 0.7;
            tTwo( 11 ) = 0.3;
            tGas.remix( tTwo );
            tTake( tGas );
            tGas.remix_mass( tAirMass );
            tTake( tGas );
            tGas.remix( tTwo );
            tTake( tGas );
        }
        {
            const Cell< string > tSpecies = { "CH4", "H2", "CO", "C(gr)", "Ar" };
            Vector< real > tX( 5, 0.0 );
            tX( 0 ) = 0.3; tX( 1 ) = 0.3; tX( 2 ) = 0.2; tX( 3 ) = 0.2;
            Gas tGas( tSpecies, tX );
            tTake( tGas );
            tX( 0 ) = 0.0; tX( 4 ) = 0.3;
            tGas.remix( tX );
            tTake( tGas );
        }
        {
            const Cell< string > tSpecies = { "N2", "O2", "NO", "H2O", "CO2" };
            Vector< real > tX( 5, 0.0 );
            tX( 3 ) = 1.0;
            Gas tGas( tSpecies, tX );
            tTake( tGas );
        }
        {
            // species without conductivity data
            const Cell< string > tSpecies = { "N2", "O2", "CO2", "H2O" };
            Vector< real > tX( 4, 0.25 );
            Gas tGas( tSpecies, tX );
            gastables::TestAccess::have_conductivity( *tGas.component( 2 ) ) = false;
            tGas.remix( tX );
            tTake( tGas );
            tX( 0 ) = 0.5; tX( 1 ) = 0.0; tX( 2 ) = 0.25;
            tGas.remix( tX );
            tTake( tGas );
            tX( 0 ) = 0.75; tX( 2 ) = 0.0;
            tGas.remix( tX );
            tTake( tGas );
        }
        {
            Gas tGas( "N2" );
            tTake( tGas );
        }
    }

    uint64_t
    bits( const real aValue )
    {
        uint64_t tBits = 0;
        std::memcpy( &tBits, &aValue, sizeof( tBits ) );
        return tBits;
    }
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Transport_SpeciesList )
{
    uint tCalls = 0;

    mixtures( [ & ]( Gas & aGas )
    {
        const Vector< real > & tX = gasmodels::TestAccess::transport_fractions( aGas );
        uint tNext = 0;
        for ( uint k = 0; k < aGas.number_of_components(); ++k )
        {
            if ( tX( k ) != 0.0 )
            {
                ASSERT_LT( tNext, gasmodels::TestAccess::transport_species( aGas ).size() ) << k << " missing after change " << tCalls;
                EXPECT_EQ( gasmodels::TestAccess::transport_species( aGas )( tNext ), k ) << "after change " << tCalls;
                ++tNext;
            }
        }
        EXPECT_EQ( gasmodels::TestAccess::transport_species( aGas ).size(), tNext ) << "after change " << tCalls;
        ++tCalls;
    } );

    EXPECT_EQ( tCalls, 11u );
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Transport_SameBitsAsOverAllSpecies )
{
    uint tCalls = 0;

    mixtures( [ & ]( Gas & aGas )
    {
        const Cell< index_t > tPresent( gasmodels::TestAccess::transport_species( aGas ) );

        Cell< index_t > tAll;
        for ( index_t k = 0; k < aGas.number_of_components(); ++k )
        {
            tAll.push( k );
        }

        for ( uint s = 0; s < gastables::gNumberOfSplinePoints; ++s )
        {
            const real T = gastables::gDeltaT * s;

            real tValue[ 2 ][ 2 ];
            for ( uint l = 0; l < 2; ++l )
            {
                gasmodels::TestAccess::transport_species( aGas ) = l == 0 ? tPresent : tAll;
                gasmodels::TestAccess::work_temperature( aGas ) = BELFEM_REAL_MAX;
                tValue[ l ][ 0 ] = aGas.cea_mu( T );
                tValue[ l ][ 1 ] = aGas.cea_lambda( T );
            }

            ASSERT_TRUE( std::isfinite( tValue[ 1 ][ 0 ] ) && std::isfinite( tValue[ 1 ][ 1 ] ) )
                    << "change " << tCalls << " at " << T;
            ASSERT_EQ( bits( tValue[ 0 ][ 0 ] ), bits( tValue[ 1 ][ 0 ] ) ) << "mu, change " << tCalls << " at " << T;
            ASSERT_EQ( bits( tValue[ 0 ][ 1 ] ), bits( tValue[ 1 ][ 1 ] ) ) << "lambda, change " << tCalls << " at " << T;
        }

        gasmodels::TestAccess::transport_species( aGas ) = tPresent;
        gasmodels::TestAccess::work_temperature( aGas ) = BELFEM_REAL_MAX;
        ++tCalls;
    } );

    EXPECT_EQ( tCalls, 11u );
}

//------------------------------------------------------------------------------

TEST( GASMODELS, Transport_NoConductivityNoInteraction )
{
    const Cell< string > tSpecies = { "N2", "O2", "CO2", "H2O" };
    Vector< real > tX( 4, 0.25 );
    Gas tGas( tSpecies, tX );
    gastables::TestAccess::have_conductivity( *tGas.component( 2 ) ) = false;
    tGas.remix( tX );

    gasmodels::TestAccess::work_temperature( tGas ) = BELFEM_REAL_MAX;
    tGas.cea_lambda( 1000.0 );

    for ( uint k = 0; k < 4; ++k )
    {
        EXPECT_EQ( gasmodels::TestAccess::work_matrix( tGas )( 2, k ), 0.0 ) << k;
        EXPECT_EQ( gasmodels::TestAccess::work_matrix( tGas )( k, 2 ), 0.0 ) << k;
    }
    EXPECT_NE( gasmodels::TestAccess::work_matrix( tGas )( 0, 1 ), 0.0 );
}
