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

#include <string>
#include <vector>

#include "typedefs.hpp"
#include "cl_Solver.hpp"
#include "cl_SolverParameters.hpp"
#include "cl_Vector.hpp"
#include "commtools.hpp"
#include "en_SolverEnums.hpp"

using namespace belfem ;

namespace
{
    std::vector< SolverType >
    serial_solvers()
    {
        std::vector< SolverType > aTypes ;
#ifdef BELFEM_SUPERLU
        aTypes.push_back( SolverType::SUPERLU );
#endif
#ifdef BELFEM_SUITESPARSE
        aTypes.push_back( SolverType::UMFPACK );
#endif
#ifdef BELFEM_PARDISO
        aTypes.push_back( SolverType::PARDISO );
#endif
        return aTypes ;
    }
}

TEST( SerialSolverMPI, OneRankCreatesItAlone )
{
    if ( serial_solvers().empty() ) GTEST_SKIP() << "no serial solver in this build" ;

    for ( const SolverType tType : serial_solvers() )
    for ( const proc_t tCreator : { 0, 1 } )
    for ( const bool tWithParameters : { false, true } )
    {
        SCOPED_TRACE( to_string( tType ) + " on rank " + std::to_string( tCreator ) );
        if ( comm_rank() == tCreator )
        {
            if ( tWithParameters ) Solver tSolver{ SolverParameters( tType ) };
            else                   Solver tSolver( tType );
        }

        // these receives would pick up a message left by the constructor
        Vector< uint > tCounts ;
        Vector< real > tValues ;
        if ( comm_rank() == 0 )
        {
            tCounts = { 1, 2, 3, 4, 5 };
            tValues = { 0.5, 1.5 };
            share( tCounts );
            share( tValues );
        }
        else
        {
            receive( tCounts );
            receive( tValues );
        }

        // no fatal check : a rank that leaves the loop would stall the others
        EXPECT_EQ( tCounts.length(), 5u );
        EXPECT_EQ( tValues.length(), 2u );
        for ( uint k=0; k<tCounts.length(); ++k ) EXPECT_EQ( tCounts( k ), k + 1 );
        for ( uint k=0; k<tValues.length(); ++k ) EXPECT_EQ( tValues( k ), 0.5 + k );
    }
}

TEST( SerialSolverMPI, AParallelSolverTakesTheSettingsOfRankZero )
{
    std::vector< SolverType > tTypes ;
#ifdef BELFEM_MUMPS
    tTypes.push_back( SolverType::MUMPS );
#endif
#ifdef BELFEM_STRUMPACK
    tTypes.push_back( SolverType::STRUMPACK );
#endif
#ifdef BELFEM_PETSC
    tTypes.push_back( SolverType::PETSc );
#endif
    if ( tTypes.empty() ) GTEST_SKIP() << "no parallel solver in this build" ;

    for ( const SolverType tType : tTypes )
    {
        SCOPED_TRACE( to_string( tType ) );
        SolverParameters tParameters( tType );
        tParameters.set_max_iterations( 7 + comm_rank() );
        Solver tSolver( tParameters );
        EXPECT_EQ( tSolver.parameters().max_iterations(), 7 );
    }
}
