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

#define protected public
#define private   public
#include "cl_Gas.hpp"
#include "cl_GT_RefGas.hpp"
#include "GT_globals.hpp"
#undef protected
#undef private

using namespace belfem;

/*
 * The viscosity and conductivity mixture rules run over the species that are
 * present. The reference is the same rules with every species listed, formed in
 * the same run: leaving out a finite term that is multiplied by zero keeps
 * every bit.
 */
namespace
{
    // mixtures with species present and absent; aCheck is called after every
    // composition change
    template< typename Check >
    void
    mixtures( Check aCheck )
    {
        auto tTake = [ & ]( Gas & aGas ) { aCheck( aGas ); };

        {
            // default air: species at zero, and one below the mixture rules'
            // own cut that still enters the denominators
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
            // a condensed species with a mole fraction beside gases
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
            // one species present
            const Cell< string > tSpecies = { "N2", "O2", "NO", "H2O", "CO2" };
            Vector< real > tX( 5, 0.0 );
            tX( 3 ) = 1.0;
            Gas tGas( tSpecies, tX );
            tTake( tGas );
        }
        {
            // a species with viscosity and no conductivity, present and absent
            const Cell< string > tSpecies = { "N2", "O2", "CO2", "H2O" };
            Vector< real > tX( 4, 0.25 );
            Gas tGas( tSpecies, tX );
            tGas.mComponents( 2 )->mHaveConductivity = false;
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

// the list is exactly the species with a transport fraction that is not zero
TEST( GASMODELS, Transport_SpeciesList )
{
    uint tCalls = 0;

    mixtures( [ & ]( Gas & aGas )
    {
        const Vector< real > & tX = aGas.transport_fractions();
        uint tNext = 0;
        for ( uint k = 0; k < aGas.number_of_components(); ++k )
        {
            if ( tX( k ) != 0.0 )
            {
                ASSERT_LT( tNext, aGas.mTransportSpecies.size() ) << k << " missing after change " << tCalls;
                EXPECT_EQ( aGas.mTransportSpecies( tNext ), k ) << "after change " << tCalls;
                ++tNext;
            }
        }
        EXPECT_EQ( aGas.mTransportSpecies.size(), tNext ) << "after change " << tCalls;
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
        const Cell< index_t > tPresent( aGas.mTransportSpecies );

        Cell< index_t > tAll;
        for ( index_t k = 0; k < aGas.number_of_components(); ++k )
        {
            tAll.push( k );
        }

        // the temperatures of the transport tables
        for ( uint s = 0; s < gastables::gNumberOfSplinePoints; ++s )
        {
            const real T = gastables::gDeltaT * s;

            real tValue[ 2 ][ 2 ];
            for ( uint l = 0; l < 2; ++l )
            {
                aGas.mTransportSpecies = l == 0 ? tPresent : tAll;
                aGas.mWorkTemperature = BELFEM_REAL_MAX;
                tValue[ l ][ 0 ] = aGas.cea_mu( T );
                tValue[ l ][ 1 ] = aGas.cea_lambda( T );
            }

            ASSERT_TRUE( std::isfinite( tValue[ 1 ][ 0 ] ) && std::isfinite( tValue[ 1 ][ 1 ] ) )
                    << "change " << tCalls << " at " << T;
            ASSERT_EQ( bits( tValue[ 0 ][ 0 ] ), bits( tValue[ 1 ][ 0 ] ) ) << "mu, change " << tCalls << " at " << T;
            ASSERT_EQ( bits( tValue[ 0 ][ 1 ] ), bits( tValue[ 1 ][ 1 ] ) ) << "lambda, change " << tCalls << " at " << T;
        }

        aGas.mTransportSpecies = tPresent;
        aGas.mWorkTemperature = BELFEM_REAL_MAX;
        ++tCalls;
    } );

    EXPECT_EQ( tCalls, 11u );
}

//------------------------------------------------------------------------------

// a species without conductivity data takes no part in the conductivity rule
TEST( GASMODELS, Transport_NoConductivityNoInteraction )
{
    const Cell< string > tSpecies = { "N2", "O2", "CO2", "H2O" };
    Vector< real > tX( 4, 0.25 );
    Gas tGas( tSpecies, tX );
    tGas.mComponents( 2 )->mHaveConductivity = false;
    tGas.remix( tX );

    tGas.mWorkTemperature = BELFEM_REAL_MAX;
    tGas.cea_lambda( 1000.0 );

    for ( uint k = 0; k < 4; ++k )
    {
        EXPECT_EQ( tGas.mWorkMatrix( 2, k ), 0.0 ) << k;
        EXPECT_EQ( tGas.mWorkMatrix( k, 2 ), 0.0 ) << k;
    }
    EXPECT_NE( tGas.mWorkMatrix( 0, 1 ), 0.0 );
}
