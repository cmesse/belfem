/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California, through
 * Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 * 
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#ifndef BELFEM_CL_SOLVERPARAMETERS_HPP
#define BELFEM_CL_SOLVERPARAMETERS_HPP
#include "en_SolverEnums.hpp"
#include "cl_Input_Section.hpp"
#include "commtools.hpp"

namespace belfem
{
    /**
     * @brief Configuration for a Solver.
     *
     * @ingroup grp_sparse
     * @see @ref sparse_sparse_usage_guide
     */
    class SolverParameters
    {
        const proc_t     mCommRank ;
        const SolverType mSolverType = gDefaultSolver ;

        // CSR is recommended: STRUMPACK's set_distributed_csr_matrix() is
        // its primary and most-tested MPI interface. The MPIAIJ path
        // (set_MPIAIJ_matrix) causes hangs during distributed multifrontal
        // factorization and lacks upstream C++ test coverage.
        DistributedMatrixType mDistributedMatrixType = DistributedMatrixType::CSR ;

        ReorderingMethod  mReorderingMethod   = ReorderingMethod::AUTOMATIC ;

        CompressionMethod mCompressionMethod  = CompressionMethod::AUTOMATIC ;

        // BLR compression tolerance, consumed ONLY when the deck says
        // compression scheme : blr. One number, two strictnesses:
        // STRUMPACK applies it as a RELATIVE rel_tol, MUMPS as the
        // ABSOLUTE CNTL(7) dropping parameter ( MUMPS 5.7.3 §5.19 ).
        // See src/sparse/doc/solver_memory_and_compression.md §4
        real mCompressionCutoff = 1e-8 ;

        // true once the deck ( or a programmatic caller ) stated a
        // cutoff — distinguishes a chosen trade from the inherited
        // default in the headroom check
        bool mHaveCompressionCutoff = false ;

        // MUMPS only. The per-process working-memory cap in MB is handed to
        // ICNTL(23) before the first factorization. Zero leaves the cap unspecified.
        // The wrapper then measures the machine itself in initialize() (see
        // MUMPS::memory_budget_mb) and applies that number as ICNTL(23) on the first
        // -8 or -9 workspace failure if it meets the factorization estimate.
        // An explicit value wins over that measurement.
        uint mMemoryBudget = 0 ;
        bool mHaveMemoryBudget = false ;

        // STRUMPACK's MC64 permutation prevents exact zero pivots in the coupled h-phi
        // Jacobian that replace_tiny_pivots cannot absorb. In MPI mode STRUMPACK gathers
        // the full matrix on rank 0 once per initialize(). The deck option "matching: off"
        // opts out for cases verified to tolerate it.
        bool mUseMatrixMatching = true ;

        // STRUMPACK uses this flag only with serial METIS. METIS_NodeNDP returns the
        // separator tree, avoiding reconstruction from the elimination tree and the
        // stack-overflow risk of a deep supernodal tree. STRUMPACK declares the
        // undocumented METIS_NodeNDP entry point. The deck option "metis nodendp: false"
        // restores METIS_NodeND if the METIS build does not provide METIS_NodeNDP.
        bool mUseMetisNodeNDP = true ;

        // Only used for PETSc. Additive Schwarz uses ILU(0) by default and reduces to ILU with one
        // block, so serial and parallel runs use the same preconditioner family. The Newton tangent
        // in mt_thermal_h carries the nonsymmetric term ( B'*grad T ) (x) ( dlambda/dT * N ), on
        // which GAMG needs about nine times more iterations than on the symmetric Picard operator (
        // M/dt + K ).
        // GAMG is faster on the Picard operator and can be selected with "preconditioner : gamg".
        Preconditioner    mPreconditioner     = Preconditioner::ASM ;

        // only used for PETSc and STRUMPACK. AUTO resolves to PREONLY behind a
        // direct LU preconditioner and GMRES otherwise ( cl_SolverPETSC.cpp ),
        // which is the correct choice for the non-symmetric Newton tangent
        // above -- a symmetric-only method such as CG must not become the
        // default while that term is in the operator.
        KrylovMethod      mKrylovMethod       = KrylovMethod::AUTO ;

        // Always applied as PETSc KSP rtol and as rel_tol of the outer GMRES in STRUMPACK.
        // A transient solved for an absolute field accepts an error of about rtol * |field| per
        // step.
        // An adiabatic thermal run started at 77 K drifts by 8.6e-5 K in 23 steps at 1e-8 and by
        // 2.6e-7 K at 1e-10, with no message.
        real mRelativeTolerance = 1e-10;

        // Set when the deck or set_relative_tolerance() stated a value.
        // It does not gate mRelativeTolerance ( STRUMPACK always applies it );
        // do not add a guard in strumpacktools. The flag remains in
        // synchronize() so the positional payload keeps its slot ( current
        // width 13, see the history note in synchronize() ).
        bool mHaveRelativeTolerance = false ;

        // STRUMPACK always applies this as the absolute exit test of the outer GMRES. Its library
        // default of 1e-10 stops the solve too early for a nonlinear target of 1e-11 when the
        // right-hand side is small ( ||b|| ~ 1e-2 at transient startup ). PETSc receives it as KSP
        // atol only when the deck states it, and uses PETSC_DEFAULT otherwise.
        real mAbsoluteTolerance = 1e-14 ;

        // true once the deck ( or a programmatic caller ) stated an
        // absolute tolerance. PETSc applies the value only then;
        // STRUMPACK always applies mAbsoluteTolerance, because its
        // library default is the overshoot-lottery defect above.
        bool mHaveAbsoluteTolerance = false ;

        bool mUseInitialGuess = false ;

        // PETSc uses "max iterations" from the linear section as its Krylov budget.
        // Zero keeps the PETSc default of 10000. The nonlinear controller parses its
        // own key of the same name. STRUMPACK's refinement cap is fixed.
        uint mMaxNumIterations = 0 ;

    public:

        SolverParameters( const SolverType aType ) ;

        SolverParameters( const input::Section * aInput );

        SolverParameters( const SolverParameters & aOther );

        SolverParameters(SolverParameters&& aOther) = delete ;
        SolverParameters& operator=(SolverParameters&& aOther) = delete ;

        ~SolverParameters() = default ;

        void
        set_distributed_matrix_type( const DistributedMatrixType aType );

        void
        set_preconditioner( const Preconditioner aPreconditioner );

        void
        set_krylov_method( const KrylovMethod aKrylovMethod );

        void
        set_reordering_method( const ReorderingMethod aReorderingMethod );

        void
        set_compression_method( const CompressionMethod aCompressionMethod );

        void
        set_relative_tolerance( const real aEpsilon );

        void
        set_absolute_tolerance( const real aEpsilon );

        void
        set_use_initial_guess( const bool aUse );

        void
        set_matrix_matching( const bool aUse );

        SolverType
        type() const ;

        DistributedMatrixType
        distributed_matrix_type() const ;

        Preconditioner
        preconditioner() const;

        KrylovMethod
        krylov_method() const;

        ReorderingMethod
        reordering_method() const;

        CompressionMethod
        compression_method() const;

        real
        relative_tolerance() const ;

        real
        absolute_tolerance() const ;

        //! true if the tolerance was stated explicitly rather than
        //! inherited from the class default
        bool
        have_relative_tolerance() const ;

        bool
        have_absolute_tolerance() const ;

        //! deck-stated Krylov iteration budget; 0 = library default
        uint
        max_iterations() const ;

        //! validates > 0; takes int so a negative value is refused, not wrapped
        void
        set_max_iterations( const int aMaxIterations );

        //! validates > 0 and finite — the single check for the deck
        //! parser and programmatic callers alike
        void
        set_compression_cutoff( const real aCutoff );

        //! true if the cutoff was stated rather than inherited
        bool
        have_compression_cutoff() const ;

        real
        compression_cutoff() const ;

        //! validates > 0 — the single check for the deck parser and
        //! programmatic callers alike. Megabytes per process
        void
        set_memory_budget( const uint aMegaBytes );

        //! true if the deck ( or a caller ) stated a budget
        bool
        have_memory_budget() const ;

        //! MB per process; 0 when not stated
        uint
        memory_budget() const ;


        bool
        use_initial_guess() const ;

        bool
        use_matrix_matching() const ;

        bool
        use_metis_nodendp() const ;

        void
        synchronize();

    private:

        SolverType
        get_solver_type_from_input( const input::Section * aInput ) const ;

    };
}
#endif //BELFEM_CL_SOLVERPARAMETERS_HPP