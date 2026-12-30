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

#ifndef BELFEM_CL_SOLVERMUMPS_HPP
#define BELFEM_CL_SOLVERMUMPS_HPP

#include "cl_Cell.hpp"
#include "cl_SolverWrapper.hpp"
#include "cl_SolverParameters.hpp"

namespace belfem
{
    namespace solver
    {

        class MUMPS : public Wrapper
        {
            // parameter object
            const SolverParameters * mParams ;

            // Rank of HOST
            const proc_t mMasterRank ;

            // id of solver
            int_t mSolverID = 0 ;

            // vector containing user parameters
            Vector< int_t >  mIParameters ;
            Vector< real >   mRParameters ;

            // vector containing debug information ( rank-local INFO: a
            // failing rank holds the true code, the others the propagated -1;
            // still read by check_warnings() )
            Vector< int_t >  mInfo ;

            // rank-uniform INFOG: same code and supplementary value on every
            // rank, so the -9 retry ladder and the error arms key on it --
            // a branch taken from mInfo would strand ranks outside the
            // collective call. Vector< int_t > to match its sibling mInfo,
            // not a linear-algebra object
            Vector< int_t >  mInfoG ;

            Vector< real > mRInfoG ;

            // pointer to matrix
            SpMatrix * mMatrix = nullptr ;

            //! size of mMatrix for the error message of free(), which can outlive the matrix
            int_t mNumRows = 0 ;
            int_t mNumNonZeros = 0 ;

            //! While armed, a solve runs JOB 3 against the factors the last successful JOB 5 or 6
            //! built.
            //! Only the master records matrix identity. Workers record mArmed alone because the
            //! distributed solve never reads their local submatrices.
            struct FrozenFactorization
            {
                bool             mArmed    = false ;

                //! true only where mIdentity below is meaningful
                bool             mHaveIdentity = false ;

                const SpMatrix * mSource   = nullptr ;
                index_t          mNumRows  = 0 ;
                index_t          mNumCols  = 0 ;
                index_t          mNumNonZeros = 0 ;
                const real     * mValues   = nullptr ;
                const int_t    * mPointers = nullptr ;
            };

            FrozenFactorization mFrozen ;

            //! Per-process budget in MB, measured once in initialize() before factorization.
            //! ICNTL(23) bounds the total the instance may take. The minimum across ranks
            //! gives every rank the same budget. Zero means some rank could not measure it.
            int_t mMeasuredBudgetMB = 0 ;

            //! A Fortran instance exists in the mumpstools registry and free() owes a JOB = -2.
            //! Successful initialize() sets this flag and free() clears it.
            //! is_initialized() reports Wrapper::mIsInitialized.
            bool mInitialized = false ;

            //! UNSYMMETRIC. It used to default to GeneralSymmetric, which is
            //! MUMPS SYM = 2 -- see the guard in initialize() for why that is
            //! not something BELFEM can honour
            SymmetryMode mSymmetryMode = SymmetryMode::Unsymmetric ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            /** aParams is borrowed and must outlive the wrapper. */
            MUMPS( const SolverParameters * aParams, const proc_t aMasterRank = 0 );

//------------------------------------------------------------------------------

            ~MUMPS() override ;

//------------------------------------------------------------------------------

            //! MUMPS keeps its factors in the saved DMUMPS_STRUC until JOB -2,
            //! so solving against them is a matter of asking for JOB 3
            bool
            supports_factorization_reuse() const override ;

            void
            freeze_factorization( const SpMatrix & aMatrix ) override ;

            void
            unfreeze_factorization() override ;

            bool
            factorization_is_frozen() const override ;

//------------------------------------------------------------------------------
        private:
//------------------------------------------------------------------------------

            //! Collective: rank 0 holds the system, all ranks refuse together.
            void
            check_rhs( const SpMatrix & aMatrix, const index_t aNumRows ) const ;

            //! master only: 0, or a negative code if aMatrix is not the frozen one.
            //! The code travels in place of the JOB. Compares address, sizes, and the value and
            //! pointer arrays: changes of the contents or of the indices alone are not seen.
            int_t
            check_frozen( const SpMatrix & aMatrix ) const ;

            //! all ranks refuse a negative code of check_frozen()
            void
            check_job( const int_t aJob ) const ;

//------------------------------------------------------------------------------

            /**
             * pick the MUMPS JOB for a solve against aMatrix: 3 while frozen,
             * else 6 for a new matrix and 5 for a repeat. Shared by BOTH
             * solve overloads so their policies cannot drift apart.
             */
            int_t
            select_job( SpMatrix & aMatrix );

            /**
             * drop the frozen scope because the factors are no longer
             * trustworthy. Called from both soft-failure paths and free()
             */
            void
            invalidate_factorization();

//------------------------------------------------------------------------------

            /**
             * Both solve overloads use rank-uniform inputs and get the same decision without a
             * collective.
             * On true, aJob is rewritten to 5 and the caller re-enters the collective solve.
             * For -8 and -9, the measured budget can set ICNTL(23) before increasing ICNTL(14).
             * For -17 and -20, only ICNTL(14) increases, up to gMaxMemoryRelaxation. -19 gives up.
             */
            bool
            escalate_workspace( int_t & aJob );

            /**
             * Collective in initialize(). Returns the per-process budget in MB for ICNTL(23).
             * Each rank divides available memory by ranks on its node and live MUMPS instances,
             * then applies the safety factor and a 1 MB floor. The minimum is taken across
             * all ranks. Zero means at least one rank could not measure the budget.
             */
            int_t
            memory_budget_mb();

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------

            /** Collective. A negative INFOG(1) after the memory ladder is flagged
             *  when soft-fail is armed, else aborts. Warnings are reported; the
             *  out-of-range index bit aborts. Both overloads. */
            void
            solve(
                    SpMatrix & aMatrix,
                    Vector< real > & aLHS,
                    Vector< real > & aRHS ) override ;

//------------------------------------------------------------------------------

            void
            solve(
                    SpMatrix & aMatrix,
                    Matrix< real > & aLHS,
                    Matrix< real > & aRHS ) override ;

//------------------------------------------------------------------------------

            void
            free() override ;

//------------------------------------------------------------------------------

            void
            set_reordering(
                    const MumpsSerialReodrdering   aSerial,
                    const MumpsParallelReodrdering aParallel
            );

//------------------------------------------------------------------------------

            void
            set_block_low_ranking(
                    const MumpsBlockLowRanking aBLK,
                    const real            aEpsilon
            );

//------------------------------------------------------------------------------

            void
            set_error_analysis(
                    const MumpsErrorAnalysis aSetting
            );

//------------------------------------------------------------------------------

            /**
             * returns the determinant, if supported by the solver
             * and computation was requested
             */
            real
            get_determinant() const override ;

//------------------------------------------------------------------------------

            /**
            * returns the conditioning number, if supported by the solver
            * and computation was requested
            */
            real
            get_cond1() const override ;

//------------------------------------------------------------------------------

            /**
             * returns the conditioning number, if supported by the solver
             * and computation was requested
            */
            real
            get_cond2() const override ;

//------------------------------------------------------------------------------

            /**
             * RINFOG( 9 ): estimated forward error of the last solve
             */
            real
            get_forward_error() const override ;

//------------------------------------------------------------------------------

            /**
             * RINFOG( 7 ) + RINFOG( 8 ): the componentwise backward error.
             * MUMPS reports it in two halves, split by whether a row's
             * denominator is trustworthy, and they sum
             */
            real
            get_backward_error() const override ;

//------------------------------------------------------------------------------

            /**
             * RINFOG( 8 ) alone: omega2. Zero means COND2's term drops out of
             * the forward error. It does NOT prove MUMPS skipped the COND2
             * estimator -- see the implementation for why the two differ
             */
            real
            get_omega2() const override ;

//------------------------------------------------------------------------------
        protected :
//------------------------------------------------------------------------------

            void
            initialize(
                    SpMatrix & aMatrix,
                    const SymmetryMode aSymmetryMode = SymmetryMode::Unsymmetric,
                    const int_t aNumRhsColumns=1 ) override ;


//------------------------------------------------------------------------------

            string
            error_message(
                    const int_t   * aInfo,
                    const int_t   & aN,
                    const int_t   & aNNZ ) ;

//------------------------------------------------------------------------------

            // decodes a positive INFO(1) warning ( a usable solution is still
            // returned ) into one human-readable line per active warning bit
            void
            warning_message(
                    const int_t    * aInfo,
                    Cell< string > & aWarnings ) ;

//------------------------------------------------------------------------------
        private :
//------------------------------------------------------------------------------

            void
            init_defaults();

//------------------------------------------------------------------------------

            // handles a positive INFO(1) or INFOG(1) after a solve: all ranks raise an error
            // on the out-of-range-index bit ( +1 ). Without it each rank reports its own
            // warnings. NOT used by free(), which is teardown
            void
            check_warnings();

//------------------------------------------------------------------------------

            // rank-0 log line for the soft-fail path, box-styled to match the
            // controller's timestep box, with a compact INFO decode ( the full
            // decode lives in error_message() on the hard path )
            void
            print_soft_fail();

//------------------------------------------------------------------------------
        };
    }
}
#endif //BELFEM_CL_SOLVERMUMPS_HPP
