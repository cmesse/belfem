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
#ifndef CL_FEM_DOFMGR_EIGENVALUES_HPP
#define CL_FEM_DOFMGR_EIGENVALUES_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_Bitset.hpp"
#include "cl_Solver.hpp"
#include "arpacktools.hpp"

namespace belfem
{
    class SpMatrix ;

#ifdef BELFEM_PARPACK
    namespace sparse
    {
        template< typename T > class DistMatrixCSR ;
    }
#endif

    //! The master broadcasts the outcome. Every rank must use it to decide whether
    //! to call run() again. With multiple ranks and no PARPACK, workers' Ritz buffers
    //! are stale (see lambda_real()).
    enum class EigenOutcome
    {
        Ok                  = 0,   //!< a usable value came back
        NotConverged        = 1,   //!< ARPACK ran out of restarts
        NotPositiveDefinite = 2,   //!< shift-invert returned lambda_min <= 0: the ratio is not a condition number
        Complex             = 3,   //!< the winning Ritz value is not real
        Inconsistent        = 4,   //!< shift-invert returned lambda_min > rho, which cannot be
        Infeasible          = 5,   //!< no legal ncv fits the basis budget, or no usable solver
        SolverFailed        = 6    //!< the factorization or a frozen solve failed. NOT
                                   //!< NotConverged ( that is ARPACK's ) and NOT Infeasible
                                   //!< ( that is size/build ) -- conflating them would send
                                   //!< the reader after the wrong cause
    };

    enum class ArpackWhat
    {
        LambaMinMagn = 0,
        LambaMaxMagn = 1,
        LambaMinReal = 2,
        LambaMaxReal = 3,
        LambaMinImag = 4,
        LambaMaxImag = 5
    };

    namespace fem
    {
        class DofManager ;

        namespace dofmgr
        {
            class EigenValues
            {
                const proc_t mCommRank ;
                const proc_t mCommSize ;
                DofManager * mParent ;

                // matrix data
                SpMatrix   * mK = nullptr ;
                SpMatrix   * mM = nullptr ;
                int_t  mN   = 0 ;
                int_t  mNNZ = 0 ;


                // options
                int_t          mNumMinVals   = 1 ;
                int_t          mNumMaxVals   = 1 ;
                int_t          mNumMaxIter   = 300 ;

                // An explicit setter overrides the automatic choice in configure().
                // The explicit subspace size is still clamped to the feasible range.
                bool           mSubspaceSizeExplicit = false ;
                bool           mToleranceExplicit    = false ;
                bool           mNumMaxIterExplicit   = false ;

                // ARPACK accepts a Ritz value when its error bound falls below mEpsilon * |lambda|.
                // The small end is reachable only while mEpsilon > eps_mach * kappa (~1e-16 *
                // kappa).
                // A tolerance of 1e-4 permits condition numbers up to about 1e12 and four digits.
                real           mEpsilon      = 1e-4 ;

                // floor for the Krylov subspace handed to ( p )dnaupd. Remark 4
                // of dnaupd: raising ncv at fixed nev usually REDUCES the total
                // OP*x count, at the price of an n x ncv basis
                int_t          mSubspaceSize = 20 ;

                // Cancellation in lambda_min = sigma - mu gives relative error of about
                // max(tol, eps_mach) * kappa. At tol = 1e-4, the result is noise by kappa ~ 1e4.
                // The folded problem is exterior and can afford a tight tolerance.
                real           mFoldEpsilon  = 1e-10 ;


                // ceiling on the Arnoldi basis, which is n x ncv doubles. When
                // not even the smallest legal ncv fits, the diagnostic reports
                // Infeasible rather than allocating past it
                size_t         mBasisBudget  = 512UL * 1024UL * 1024UL ;

                // output
                Vector< int_t > mInfo ;

                // The signed real and imaginary parts come from the winning slot of the last
                // reduction. The function returns the magnitude of that same Ritz value.
                real            mExtremalReal = BELFEM_QUIET_NAN ;
                real            mExtremalImag = BELFEM_QUIET_NAN ;

                // set once an end of the spectrum is proven out of reach, and
                // never cleared: retrying it every timestep cost 4.7 s per step
                // on tapestack3d and produced nothing. Assigned ONLY from a
                // broadcast outcome -- see EigenOutcome
                bool            mDiagnosticUnavailable = false ;

                // what ended the last compute_conditioning(), for the caller
                // and for the one-time message
                EigenOutcome    mOutcome = EigenOutcome::Ok ;

                // which of the two runs is in flight, for the messages. A
                // failure that does not say whether the plain end or the fold
                // died cannot be acted on
                const char *    mRunLabel = "eigenvalue" ;

                // The caller specifies symmetry. Detecting it requires comparing A with A^T
                // across potentially transposed column blocks (see run_parpack()).
                // The nonsymmetric driver also handles symmetric matrices, at higher cost.
                bool            mSymmetric = false ;

                // ---- shift-invert ( mode 3 ) state -------------------------
                // ARPACK's reverse-communication arrays. Members, not locals:
                // the loop hands them to Fortran across many calls and dseupd
                // requires them untouched between the last step and the
                // extraction, so nothing transient may own them
                Vector< real >  mSiResid ;      // [ n ]
                Vector< real >  mSiBasis ;      // [ n * ncv ], the Lanczos basis
                Vector< real >  mSiWorkD ;      // [ 3 * n ]
                Vector< real >  mSiWorkL ;      // [ ncv * ( ncv + 8 ) ]
                Vector< int_t > mSiIparam ;     // [ 11 ]
                Vector< int_t > mSiIpntr ;      // [ 11 ]
                Vector< real >  mSiLambda ;     // [ nev ], eigenvalues of A

                // right-hand side and solution of one inverse application.
                // Sized once ; the solve writes into them every iteration
                Vector< real >  mSiRhs ;
                Vector< real >  mSiLhs ;

                // dedicated solver for the inverse operator. NOT mSolver,
                // which belongs to compute_lambda_max() and is built from the
                // parent's solver type -- this one is MUMPS specifically,
                // because it is the wrapper that can hold a factorization
                // still and solve against it repeatedly
                Solver *        mShiftInvertSolver = nullptr ;

                // the tolerance the last run was actually given. configure()
                // picks between mEpsilon and mFoldEpsilon and an explicit
                // set_tolerance() overrides both, so recomputing that choice at
                // the point of use duplicates the rule and lets the two drift.
                // Recorded once, read where it is reported
                real            mEffectiveTolerance = BELFEM_QUIET_NAN ;

                // set by a driver when configure() found no legal ncv. It is
                // the difference between "this iterate did not converge", which
                // gets a few strikes, and "no run of this size can ever be
                // attempted", which latches at once -- and a bare NaN cannot
                // tell the two apart. Cleared at the top of every run
                bool            mSubspaceInfeasible = false ;

                // consecutive failures. Every outcome but Infeasible gets a few
                // strikes ( a non-positive iterate may be transient: the Jacobian
                // is rebuilt every step ); Infeasible latches at once because it
                // depends on size and budget, not on the numbers. Every rank
                // counts the same broadcast outcome
                int_t           mFailureCount = 0 ;
                int_t           mMaxFailures  = 3 ;

                // which driver produced the last result. It depends on the
                // rank count AND on the build ( multi-rank without PARPACK
                // still runs ARPACK on the master ), so a caller cannot
                // derive it and has to be told
                string          mBackendLabel = "ARPACK" ;

                // work data
                string          mWhich;
                real mLambdaMax = BELFEM_QUIET_NAN ;

                Vector< real >  mLambdaReal ;
                Vector< real >  mLambdaImag ;

                Vector< real >  mXreal ;
                Vector< real >  mYreal ;
                Vector< real >  mZreal ;

                Vector< real >  mXimag ;
                Vector< real >  mYimag ;
                Vector< real >  mZimag ;

                Vector< cplx >  mX ;
                Vector< cplx >  mY ;
                Vector< cplx >  mZ ;

                bool mMatrixFlag = false ;
                bool mFirstRun = true ;

                Solver * mSolver = nullptr ;

                int_t mOriginalBase = 0 ;

#ifdef BELFEM_PARPACK
                // row-distributed view of the master's Jacobian. The master
                // owns the full matrix ; every other rank holds only its
                // assembly submatrix, so the row blocks PARPACK needs have to
                // be scattered from rank 0
                sparse::DistMatrixCSR< int_t > * mDistMatrix = nullptr ;

                // one-based copies of the distributed pattern. DistMatrixCSR
                // is zero-based by construction ( distribute_values() forces
                // SpMatrixIndexingBase::Cpp on the source ), and its arrays
                // are handed out const, so the shift lives here
                Vector< int_t > mParpackPointers ;
                Vector< int_t > mParpackIndices ;

                // structural fingerprint of the matrix the pattern was built
                // from. NOT reset() -- that runs after every Jacobian
                // computation, so rebuilding there would redistribute the
                // pattern once per Newton iteration
                const SpMatrix * mDistSource = nullptr ;
                int_t mDistNumRows = 0 ;
                int_t mDistNumNonzeros = 0 ;

#endif

//------------------------------------------------------------------------------
            public:
//------------------------------------------------------------------------------

                EigenValues( DofManager * aParent ) ;

                ~EigenValues();

                // EigenValues owns and deletes mSolver, mShiftInvertSolver, mM, and, under
                // PARPACK, mDistMatrix. A copy would free them twice.
                EigenValues( const EigenValues & ) = delete ;
                EigenValues( EigenValues && ) = delete ;
                EigenValues & operator=( const EigenValues & ) = delete ;
                EigenValues & operator=( EigenValues && ) = delete ;

//------------------------------------------------------------------------------

                void
                set_num_minvals( const index_t aNumMinVals );

//------------------------------------------------------------------------------

                void
                set_num_maxvals( const index_t aNumMaxVals );

//------------------------------------------------------------------------------

                /**
                 * Relative accuracy demanded of each Ritz value. The small end of the spectrum
                 * is only reachable above eps_mach * kappa. Non-positive values are rejected
                 * because ARPACK interprets them as machine precision.
                 */
                void
                set_tolerance( const real aTolerance );

                /**
                 * floor for the Krylov subspace. Larger usually means fewer
                 * matrix-vector products but a bigger basis ( n x ncv )
                 */
                void
                set_subspace_size( const index_t aSubspaceSize );

                /**
                 * This sets the restart budget. ARPACK increases nev internally between
                 * restarts, so the number of matrix-vector products per restart varies.
                 * The achieved product count is reported.
                 */
                void
                set_max_iterations( const index_t aNumMaxIter );

                /**
                 * Symmetry is asserted by the caller. An incorrect assertion can give a wrong
                 * answer without a diagnostic. The symmetric driver uses dsaupd / dseupd and
                 * the smaller Lanczos workspace. For a symmetric positive definite matrix,
                 * the spectral ratio is kappa_2.
                 */
                void
                set_symmetric( const bool aSymmetric );

                /**
                 * whether the spectral ratio this object returns may be called
                 * kappa_2. That needs symmetry AND a positive definite
                 * spectrum -- real eigenvalues alone are not enough
                 */
                bool
                is_symmetric() const ;

//------------------------------------------------------------------------------

                real
                compute_conditioning() ;

//------------------------------------------------------------------------------

                real
                compute_lambda_max() ;

//------------------------------------------------------------------------------

                /**
                 * compute the eigenvalues at one end of the spectrum and
                 * return the extremal magnitude found there. how many are
                 * computed is set by set_num_minvals / set_num_maxvals ;
                 * the full set is exposed through lambda_real / lambda_imag
                 */
                real
                compute_smallest_eigenvalues();

                real
                compute_largest_eigenvalues();

//------------------------------------------------------------------------------

                /**
                 * Real and imaginary parts from the last call are valid on every rank in serial
                 * or with PARPACK. With multiple ranks and no PARPACK, only the master has valid
                 * values because only the scalar extremum is broadcast.
                 * The same split applies to number_of_converged_values().
                 */
                const Vector< real > &
                lambda_real() const ;

                const Vector< real > &
                lambda_imag() const ;

                /**
                 * how many of the requested values actually converged
                 */
                int_t
                number_of_converged_values() const ;

                /**
                 * "ARPACK" or "PARPACK", whichever drove the last call
                 */
                const string &
                backend_label() const ;

                /**
                 * how the last compute_conditioning() ended. Identical on every
                 * rank -- it is broadcast before it is stored
                 */
                EigenOutcome
                outcome() const ;

//------------------------------------------------------------------------------

                void
                reset();

//------------------------------------------------------------------------------
            private:
//------------------------------------------------------------------------------

                void
                compute_matrices() ;

                /**
                 * Job 0 is the unfolded interior request ('SM') and gets the larger product
                 * budget. aFolded selects the tight tolerance the cancellation needs.
                 * Returns false when no legal ncv fits mBasisBudget. The diagnostic then
                 * reports Infeasible and skips the run.
                 */
                bool
                configure( const int_t aJob,
                           const bool  aFolded,
                           const int_t aNumEigenValues,
                           int_t     & aSubspaceSize,
                           int_t     & aNumMaxIter,
                           real      & aTolerance ) ;

                /**
                 * aSigma = 0 runs the plain operator, anything else runs the
                 * fold OP = aSigma*I - A. The same value must reach every rank
                 */
                real
                run( const int_t aJob, const real aSigma );

                void
                link_matrix();

                real
                run_arpack( const int_t aJob, const real aSigma );

                real
                run_parpack( const int_t aJob, const real aSigma );

                /**
                 * pick the extremum out of the converged set and remember the
                 * winning slot's signed parts in mExtremalReal / mExtremalImag.
                 * Shared by both drivers so the two cannot drift apart
                 */
                real
                reduce_extremum( const int_t aJob, const int_t aNumConverged );

                /**
                 * store the outcome, count the strike, latch when the end is
                 * proven unreachable, say so once, and hand back a NaN.
                 * aOutcome must already be the SAME on every rank
                 */
                real
                report_unavailable( const int_t aOutcome );

                /**
                 * ARPACK mode 3 uses sigma = 0, so OP = A^-1. An affine shift alone
                 * cannot improve eigenvalue separation.
                 * This call is collective. The master drives ARPACK and broadcasts a
                 * command so every rank enters the solve for each inverse application.
                 * Returns the smallest extracted eigenvalue near zero, which is the
                 * minimum for a positive definite matrix, or NaN with aOutcome set.
                 */
                real
                run_shift_invert( int_t & aOutcome );

                void
                restore_indexing_base();
//------------------------------------------------------------------------------

            };

//------------------------------------------------------------------------------

            inline const Vector< real > &
            EigenValues::lambda_real() const
            {
                return mLambdaReal ;
            }

//------------------------------------------------------------------------------

            inline const Vector< real > &
            EigenValues::lambda_imag() const
            {
                return mLambdaImag ;
            }

//------------------------------------------------------------------------------

            inline int_t
            EigenValues::number_of_converged_values() const
            {
                return mInfo( arpack::gInfoNumConverged ) ;
            }

//------------------------------------------------------------------------------

            inline const string &
            EigenValues::backend_label() const
            {
                return mBackendLabel ;
            }

//------------------------------------------------------------------------------

            inline bool
            EigenValues::is_symmetric() const
            {
                return mSymmetric ;
            }

//------------------------------------------------------------------------------

            inline EigenOutcome
            EigenValues::outcome() const
            {
                return mOutcome ;
            }

//------------------------------------------------------------------------------
        }
    }
}
#endif //CL_FEM_DOFMGR_EIGENVALUES_HPP
