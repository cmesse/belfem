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

#ifndef BELFEM_MUMPSTOOLS_HPP
#define BELFEM_MUMPSTOOLS_HPP

#include "typedefs.hpp"
#ifdef BELFEM_MUMPS
#ifdef __cplusplus
extern"C" {
#endif

//------------------------------------------------------------------------------

    /**
     * Creates a new MUMPS solver instance
     * @param[out] aSolverID - unique ID of the created solver (1-based)
     * @param[out] aInfo     - INFOG(1) of JOB = -1, or -1000 if a rank has no free slot
     * @param[in]  aHostIsWorking - MUMPS PAR flag (1 = working host, 0 = host not working)
     * @param[in]  aSymmetryMode  - MUMPS SYM flag (0 = unsymmetric, 1 = SPD, 2 = general symmetric)
     */
    void
    mumpstools_create_solver(
            belfem::int_t    & aSolverID,
            belfem::int_t    & aInfo,
            const belfem::int_t & aHostIsWorking,
            const belfem::int_t & aSymmetryMode );

//------------------------------------------------------------------------------

    /**
     * Frees a MUMPS solver instance and releases its resources
     * @param[in]  aSolverID - ID of the solver to free
     * @param[out] aInfo     - MUMPS INFO array (80 elements)
     */
    void
    mumpstools_free_solver(
            belfem::int_t    & aSolverID,
            belfem::int_t    * aInfo );

//------------------------------------------------------------------------------

    /**
     * Number of live solver instances in the shim's registry ( occupancy ).
     * Rank-uniform because create and free are collective.
     * @param[out] aCount - number of occupied slots
     */
    void
    mumpstools_num_solvers( belfem::int_t & aCount );

//------------------------------------------------------------------------------

    /**
     * @param[in]  aIParameters - array of integer parameters (see Parameter enum)
     * @param[in]  aRParameters - array of real parameters (including compression tolerance)
     * @param[in]  aNHRS        - number of right-hand side columns
     * @param[in]  aRowIndices  - coordinate-format row indices (1-based)
     * @param[in]  aColIndices  - coordinate-format column indices (1-based)
     * @param[in]  aValues      - matrix values in coordinate format
     * @param[out] aX           - solution vector (initially copied from aY)
     * @param[in]  aY           - right-hand side vector
     * @param[out] aInfo        - MUMPS INFO array (80 elements, rank-local)
     * @param[out] aInfoG       - MUMPS INFOG array (80 elements, rank-uniform)
     * @param[out] aRInfoG      - MUMPS RINFOG array (20 elements)
     */
    void
    mumpstools_solve(
        const belfem::int_t  * aIParameters,
        const double * aRParameters,
        const belfem::int_t    & aN,
        const belfem::int_t    & aNNZ,
        const belfem::int_t    & aNHRS,
        const belfem::int_t    * aRowIndices,
        const belfem::int_t    * aColIndices,
        const double * aValues,
        double       * aX,
        const double * aY,
        belfem::int_t * aInfo,
        belfem::int_t * aInfoG,
        double        * aRInfoG ) ;

//------------------------------------------------------------------------------
#ifdef __cplusplus
}
#endif
#endif

namespace mumps
{
    enum class Parameter
    {
        SolverID,
        Job,
        MasterRank,
        InfoLevel,
        ErrorAnalysis,
        WorkingHost,
        SymmetryMode,
        SerialReordering,
        ParallelReordering,
        CompressionMode,
        NumRefinementSteps,
        MemoryRelaxation,
        ComputeDeterminant,
        MemoryBudget        // ICNTL(23), MB per process; 0 = not set
    };

//------------------------------------------------------------------------------

    /**
     * what the wrapper does after a workspace failure of the factorization
     */
    enum class WorkspaceAction
    {
        Ladder,   // double ICNTL(14) and repeat the JOB
        Cap,      // hand MUMPS the machine budget as ICNTL(23) and repeat the JOB
        GiveUp    // hand the failure to the soft-fail arms
    };

//------------------------------------------------------------------------------

    /**
     * MUMPS 5.9 User Guide, §2.11 and error list. Workspace errors -9 and -8
     * can still require larger ICNTL(14) with ICNTL(23) set. The send and receive
     * buffer errors -17 and -20 require larger ICNTL(14) even with a cap.
     * Error -19 means ICNTL(23) itself cannot be met.
     *
     * @param aInfoG1        rank-uniform INFOG(1) from factorization
     * @param aRelax         current ICNTL(14) in percent
     * @param aRelaxCeiling  ceiling for ICNTL(14) in percent
     * @param aBudgetSlot    current ICNTL(23) slot (0 = not set)
     * @param aBudgetMB      per-process memory budget in MB (0 = unknown)
     * @param aBoundMB       factorization estimate in MB (0 = unknown), from
     *                       INFOG(16) or INFOG(36) with block low-rank compression
     *
     * For -17 or -20, return Ladder below the ceiling and GiveUp otherwise.
     * For -9 or -8 with slot 0 and a known budget, return Cap if the budget
     * covers the estimate and GiveUp otherwise. With a set slot or unknown
     * budget, return Ladder below the ceiling and GiveUp otherwise.
     * Return GiveUp for all other codes, including -19.
     */
    WorkspaceAction
    next_workspace_action(
            const belfem::int_t aInfoG1,
            const belfem::int_t aRelax,
            const belfem::int_t aRelaxCeiling,
            const belfem::int_t aBudgetSlot,
            const belfem::int_t aBudgetMB,
            const belfem::int_t aBoundMB );

}

#endif //BELFEM_MUMPSTOOLS_HPP
