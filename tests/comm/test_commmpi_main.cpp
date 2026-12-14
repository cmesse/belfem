/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Test main for the Tier 2 ( MPI ) comm tests.
 *
 * This file owns gComm and gLog for the Tier 2 binary, following the same
 * convention as every other test_*_main.cpp. test_CommMPI.cpp declares them
 * extern; if both files defined them the split of the old in-source main()
 * would only have moved the duplicate symbol from main to the globals.
 */

#include <cstdlib>

#include <gtest/gtest.h>

#include "cl_Communicator.hpp"
#include "cl_Logger.hpp"
#include "commtools.hpp"
#include "assert.hpp"
#include "tier2_launcher_sentinel.hpp"

belfem::Communicator gComm;
belfem::Logger       gLog( 5 );

// Add_Test.cmake sets BELFEM_TESTRANKS to the registered rank count.
// The sentinel fails on a rank mismatch even when rank-guarded tests skip.

BELFEM_TIER2_LAUNCHER_SENTINEL( 2 )   // tests/comm/CMakeLists.txt registers 2 and 4

// =============================================================================

int
main( int    argc,
      char * argv[] )
{
    gComm.init( argc, argv );

    // CTest captures test errors, so syslog is reserved for production failures.
    // The default reaction throws in debug builds and calls MPI_Abort in release builds.
    // A rank-local throw can strand peers in a matching call until the CTest timeout.
    belfem::assert::set_syslog_on_error( false );

    testing::InitGoogleTest( &argc, argv );

    int aResult = RUN_ALL_TESTS();

    // Reduce the verdict over all ranks. The launcher may report only one exit code.
    aResult = belfem::test::fold_verdict( aResult );

    gComm.finalize();

    return aResult;
}
