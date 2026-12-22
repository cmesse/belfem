/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 */

#include <gtest/gtest.h>

#include "cl_Communicator.hpp"
#include "cl_Logger.hpp"
#include "commtools.hpp"
#include "assert.hpp"
#include "tier2_launcher_sentinel.hpp"

belfem::Communicator gComm;
belfem::Logger       gLog( 5 );

// the smallest rank count in TESTRANKS
BELFEM_TIER2_LAUNCHER_SENTINEL( 2 )

int
main( int    argc,
      char * argv[] )
{
    gComm.init( argc, argv );

    // no throw_on_error: an exception on one rank can block the others in a collective
    belfem::assert::set_syslog_on_error( false );

    testing::InitGoogleTest( &argc, argv );

    int aResult = RUN_ALL_TESTS();

    aResult = belfem::test::fold_verdict( aResult );

    gComm.finalize();
    return aResult;
}
