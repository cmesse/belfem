/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#include <gtest/gtest.h>

#include "commtools.hpp"
#include "support/heated_wire.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    std::string
    write_deck( const ScratchDir & aDir )
    {
        std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/periodic_wire_layers_tet4.msh", "wire.msh" );
        return aDir.write( "input.conf", gHeatedWireDeck );
    }
}

//------------------------------------------------------------------------------

TEST( PeriodicHeat, APeriodHasNoOrigin )
{
    ScratchDir tDir ;
    const std::string tDeck = write_deck( tDir );

    // the heater starts at a period plane, or one layer further
    std::map< std::tuple< long, long, long >, real > tAtPlane, tInside ;
    {
        HeatedWire tRun( tDeck, 0 );
        tRun.run( 5 );
        if ( comm_rank() == 0 ) tAtPlane = tRun.temperatures( 1 );
    }
    {
        HeatedWire tRun( tDeck, 1 );
        tRun.run( 5 );
        if ( comm_rank() == 0 )
        {
            tInside = tRun.temperatures();
            if ( comm_size() > 1 )
            {
                EXPECT_GT( tRun.num_split_pairs(), 0u );
            }
        }
    }

    if ( comm_rank() == 0 )
    {
        real tMin = BELFEM_REAL_MAX, tMax = 0.0 ;
        for ( const auto & tEntry : tInside )
        {
            tMin = std::min( tMin, tEntry.second );
            tMax = std::max( tMax, tEntry.second );
        }
        EXPECT_GT( tMax - tMin, 0.5 );

        expect_same_temperatures( tAtPlane, tInside, 1e-9 );
    }
}

//------------------------------------------------------------------------------

TEST( PeriodicHeat, AResumedRunAgreesWithTheUninterruptedOne )
{
    ScratchDir tDir ;
    const std::string tDeck = write_deck( tDir );
    const std::string tDump = "memdump.hdf5" ;

    std::map< std::tuple< long, long, long >, real > tFull, tResumed ;
    real tVoltage = 0.0 ;
    {
        HeatedWire tRun( tDeck, 0 );
        tRun.run( 3 );
        tRun.control()->save_memdump( tDump );
        tRun.run( 2 );
        if ( comm_rank() == 0 )
        {
            tFull    = tRun.temperatures();
            tVoltage = tRun.voltage();
        }
    }
    {
        HeatedWire tRun( tDeck, 0 );
        tRun.control()->load_memdump( tDump );
        EXPECT_NEAR( tRun.control()->time(), 6e-3, 1e-12 );
        tRun.run( 2 );
        if ( comm_rank() == 0 )
        {
            tResumed = tRun.temperatures();
            EXPECT_GT( tVoltage, 0.0 );
            EXPECT_NEAR( tRun.voltage(), tVoltage, 1e-9 * tVoltage );
        }
    }

    if ( comm_rank() == 0 ) expect_same_temperatures( tResumed, tFull, 1e-9 );
}
