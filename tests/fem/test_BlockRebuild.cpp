/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * A block must free its last generation of enrichment tables when it dies.
 * A parentless block enriches TRI/TET unconditionally, so no kernel is needed.
 */

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "commtools.hpp"
#include "cl_FEM_Block.hpp"

using namespace belfem;

// run under Valgrind; no leak assertion of its own
TEST( BlockRebuild, EnrichmentTablesAreFreed )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only" ;
    }

    fem::Block * tBlock = new fem::Block( nullptr, ElementType::TRI3 );
    tBlock->initialize_lookup_tables( 4 );
    tBlock->initialize_lookup_tables( 5 );
    EXPECT_NE( tBlock->enrichment_data( 0 ), nullptr );
    delete tBlock ;
}
