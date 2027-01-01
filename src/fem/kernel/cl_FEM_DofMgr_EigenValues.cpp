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
#include "commtools.hpp"
#include "arpacktools.hpp"
#ifdef BELFEM_PARPACK
#include "parpacktools.hpp"
#include "cl_SolverDistMatrix.hpp"
#endif
#include "cl_FEM_DofMgr_EigenValues.hpp"

#include <random.hpp>

#include "cl_Logger.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Kernel.hpp"
#include "fn_dot.hpp"
#include "fn_norm.hpp"
#include "cl_Timer.hpp"
#include "cl_IWG_Timestep.hpp"

// for the snprintf in report_unavailable
#include <cstdio>

namespace belfem
{

    namespace fem
    {
        namespace dofmgr
        {
//------------------------------------------------------------------------------

            EigenValues::EigenValues( DofManager * aParent ) :
                 mCommRank( comm_rank() ),
                 mCommSize( comm_size() ),
                 mParent( aParent )
            {
                mInfo.set_size( arpack::gNumInfoEntries, 0 );
            }

            EigenValues::~EigenValues()
            {
                if( mSolver != nullptr )
                {
                    delete mSolver ;
                }
                if( mShiftInvertSolver != nullptr )
                {
                    delete mShiftInvertSolver ;
                }
                if( mM != nullptr )
                {
                    delete mM ;
                }
#ifdef BELFEM_PARPACK
                if( mDistMatrix != nullptr )
                {
                    delete mDistMatrix ;
                }
#endif
            }

//------------------------------------------------------------------------------

            void
            EigenValues::link_matrix()
            {
                mK = mParent->system_matrix() ;
                BELFEM_ERROR( mK->n_rows() == mK->n_cols(),
                    "Matrix must be quadratic to compute eigenvalues. ( is %lu x %lu )",
                    ( long unsigned int ) mK->n_rows(),
                    ( long unsigned int ) mK->n_cols() );

                mN   = mK->n_rows() ;
                mNNZ = mK->number_of_nonzeros() ;

                // SpMatrix copies the pattern into zero-based storage, and compute_matrices()
                // only refreshes its values. A same-size pattern with more entries would
                // otherwise be copied into the old, shorter allocation.
                if ( mCommRank == 0 )
                {
                    if( mM == nullptr
                        || ( int_t ) mM->n_cols() != mN
                        || ( int_t ) mM->number_of_nonzeros() != mNNZ )
                    {
                        if( mM != nullptr )
                        {
                            delete mM ;
                        }

                        mM = new SpMatrix(
                            mK->type(),
                            mN, mN,
                            mNNZ,
                            mK->type() == SpMatrixType::CSC ? mK->rows() : mK->cols(),
                            mK->pointers() );
                    }
                }

                // ARPACK is a Fortran library and reads mK's arrays directly,
                // so the base is switched here and put back by
                // restore_indexing_base() at the single exit of run().
                // run_parpack does not depend on this: DistMatrix::create_matrix
                // forces Cpp before the pattern is copied
                mOriginalBase = mK->indexing_base() ;

                if ( mOriginalBase == 0 )
                {
                    mK->set_indexing_base( SpMatrixIndexingBase::Fortran );
                }
                this->set_num_minvals( mNumMinVals );
                this->set_num_maxvals( mNumMaxVals );

            }

//------------------------------------------------------------------------------

            void
            EigenValues::set_num_minvals( const index_t aNumMinVals )
            {
                BELFEM_ERROR( aNumMinVals > 0,
                    "Number of eigenvalues must be positive." );

                mNumMinVals = aNumMinVals ;

                index_t tNumVals = std::max( mNumMinVals, mNumMaxVals ) + 1 ;
                mLambdaReal.set_size( tNumVals );
                mLambdaImag.set_size( tNumVals );

            }

//------------------------------------------------------------------------------

            void
            EigenValues::set_num_maxvals( const index_t aNumMaxVals )
            {
                BELFEM_ERROR( aNumMaxVals > 0,
                    "Number of eigenvalues must be positive." );

                mNumMaxVals = aNumMaxVals ;

                index_t tNumVals = std::max( mNumMinVals, mNumMaxVals ) + 1 ;
                mLambdaReal.set_size( tNumVals );
                mLambdaImag.set_size( tNumVals );
            }

//------------------------------------------------------------------------------

            void
            EigenValues::set_tolerance( const real aTolerance )
            {
                // ARPACK reads tol <= 0 as "use machine precision", which is
                // the one setting guaranteed to be unreachable at the small
                // end of an ill conditioned spectrum
                BELFEM_ERROR( aTolerance > 0.0,
                    "Eigenvalue tolerance must be positive ( is %e ).",
                    ( double ) aTolerance );

                mEpsilon = aTolerance ;
                mToleranceExplicit = true ;
            }

//------------------------------------------------------------------------------

            void
            EigenValues::set_subspace_size( const index_t aSubspaceSize )
            {
                // ARPACK needs ncv - nev >= 2, and nev can still grow through
                // the setters, so only the hard floor is enforced here --
                // ( p )dnaupd reports -3 if the final combination is invalid
                BELFEM_ERROR( aSubspaceSize > 2,
                    "Krylov subspace size must be larger than 2 ( is %lu ).",
                    ( long unsigned int ) aSubspaceSize );

                mSubspaceSize = aSubspaceSize ;
                mSubspaceSizeExplicit = true ;
            }

//------------------------------------------------------------------------------

            void
            EigenValues::set_symmetric( const bool aSymmetric )
            {
                mSymmetric = aSymmetric ;
            }

//------------------------------------------------------------------------------

            void
            EigenValues::set_max_iterations( const index_t aNumMaxIter )
            {
                BELFEM_ERROR( aNumMaxIter > 0,
                    "Number of restart iterations must be positive." );

                mNumMaxIter = aNumMaxIter ;
                mNumMaxIterExplicit = true ;
            }

//------------------------------------------------------------------------------

            bool
            EigenValues::configure(
                    const int_t aJob,
                    const bool  aFolded,
                    const int_t aNumEigenValues,
                    int_t     & aSubspaceSize,
                    int_t     & aNumMaxIter,
                    real      & aTolerance )
            {
                // Both Fortran drivers apply dnaupd remark 4's recommended floor, 2*nev + 1,
                // before allocating. The feasibility check must account for that floor and
                // dnaupd's requirement that ncv - nev >= 2.
                const int_t tSubspaceMin = std::max( aNumEigenValues + 2,
                                                     2 * aNumEigenValues + 1 );

                // what we would like: remark 4 is explicit that raising ncv at
                // fixed nev usually REDUCES the total number of OP*x products,
                // even though each restart costs more
                const int_t tSubspaceWant =
                        std::max( 2 * aNumEigenValues + 20, ( int_t ) 20 );

                // the Arnoldi basis is n x ncv doubles and is the largest
                // object in the algorithm. Both products are formed in a
                // 64-bit type first: int_t may be 32-bit, where 8*n already
                // overflows around n = 2.7e8
                const size_t tRowBytes = 8UL * ( size_t ) mN ;

                int_t tSubspaceCap = mN ;

                if( tRowBytes > 0 )
                {
                    const size_t tFits = mBasisBudget / tRowBytes ;

                    if( ( size_t ) tSubspaceCap > tFits )
                    {
                        tSubspaceCap = ( int_t ) tFits ;
                    }
                }

                // no legal subspace fits the budget, so nothing is attempted --
                // reported rather than silently allocated past
                if( tSubspaceMin > tSubspaceCap )
                {
                    return false ;
                }

                if( mSubspaceSizeExplicit )
                {
                    aSubspaceSize = mSubspaceSize ;

                    // authoritative, but not exempt: an explicit value below
                    // the floor would be raised by the driver anyway ( silently,
                    // so it was never really authoritative ), and one above the
                    // cap would allocate past the basis budget. Clamped here,
                    // where the caller can be told
                    if( aSubspaceSize < tSubspaceMin || aSubspaceSize > tSubspaceCap )
                    {
                        const int_t tClamped =
                                aSubspaceSize < tSubspaceMin ? tSubspaceMin
                                                             : tSubspaceCap ;

                        message( InfoLevel::Verbose,
                            "Krylov subspace %i is not usable at nev = %i, n = %i "
                            "( legal range %i to %i ) - using %i.\n",
                            ( int ) aSubspaceSize,
                            ( int ) aNumEigenValues,
                            ( int ) mN,
                            ( int ) tSubspaceMin,
                            ( int ) tSubspaceCap,
                            ( int ) tClamped );

                        aSubspaceSize = tClamped ;
                    }
                }
                else
                {
                    aSubspaceSize = tSubspaceWant < tSubspaceMin ? tSubspaceMin :
                                    tSubspaceWant > tSubspaceCap ? tSubspaceCap :
                                                                   tSubspaceWant ;
                }

                // maxit caps restarts. ARPACK increases nev internally, so ncv - nev only estimates
                // products per restart. The achieved count comes from gInfoNumOperations.
                // The interior request is the most expensive. The folded request uses a tighter
                // default tolerance (1e-10) than the plain exterior request (1e-4).
                const int_t tProductBudget = aJob == 0 ? 20000 :
                                             aFolded   ? 12000 :
                                                          4000 ;

                if( mNumMaxIterExplicit )
                {
                    aNumMaxIter = mNumMaxIter ;
                }
                else
                {
                    const int_t tDerived = tProductBudget
                            / std::max( ( int_t ) 1, aSubspaceSize - aNumEigenValues );

                    // mNumMaxIter is a FLOOR, not a value to be replaced. The
                    // budget may only ever RAISE the restart cap.
                    //
                    // A budget calibrated at another matrix size must not cut a converging cap.
                    aNumMaxIter = std::max( tDerived, mNumMaxIter );
                }

                // the folded run pays for a cancellation and needs the tight
                // tolerance ; the plain large end does not. An explicit
                // set_tolerance() overrides both -- and because that rule lives
                // here alone, the chosen value is recorded rather than
                // reconstructed by whoever reports it
                aTolerance = mToleranceExplicit ? mEpsilon :
                             aFolded            ? mFoldEpsilon :
                                                  mEpsilon ;

                mEffectiveTolerance = aTolerance ;

                return true ;
            }

//------------------------------------------------------------------------------

            void
            EigenValues::compute_matrices()
            {
                this->link_matrix() ;

                IWG_Timestep * tIwg = reinterpret_cast< IWG_Timestep * > ( mParent->iwg() );

                EulerMethod tMethod = tIwg->method() ;

                tIwg->set_timestepping_method( EulerMethod::MassOnly );
                mParent->compute_jacobian_and_rhs( );

                if( mParent->parent()->is_master() )
                {
                   std::memcpy( mM->data(), mK->data(), mNNZ * sizeof( real ) );
                }

                tIwg->set_timestepping_method( EulerMethod::StiffnessOnly );
                mParent->compute_jacobian_and_rhs();

                // restore timestepping method
                tIwg->set_timestepping_method( tMethod );

            }

//------------------------------------------------------------------------------

            real
            EigenValues::run( const int_t aJob, const real aSigma )
            {
                real aResult = BELFEM_QUIET_NAN ;

                // this run's verdict, not the last one's
                mSubspaceInfeasible = false ;

                // < 2 rather than == 1: a single rank and an uninitialized
                // communicator both take the cheap path, where the matrix is
                // already whole on the calling rank and there is no row map,
                // no scatter and no allgatherv to pay for
                if ( mCommSize < 2 )
                {
                    mBackendLabel = "ARPACK" ;

                    aResult = this->run_arpack( aJob, aSigma );
                }
                else
                {
#ifdef BELFEM_PARPACK
                    // collective: every rank enters and every rank comes back
                    // with the same value
                    mBackendLabel = "PARPACK" ;

                    aResult = this->run_parpack( aJob, aSigma );
#elif defined( BELFEM_ARPACK )
                    // no distributed driver -- the master owns the whole
                    // matrix, so it computes alone and hands the answer round
                    if( mParent->parent()->is_master() )
                    {
                        aResult = this->run_arpack( aJob, aSigma );
                    }
                    comm_barrier();

                    broadcast( aResult );
#else
                    BELFEM_ERROR( false,
                        "Can not compute eigenvalues: BELFEM was built without ARPACK-ng.\n"
                        "                 Reconfigure with USE_ARPACK=ON.\n" );
#endif
                }

                // Restore the indexing base on every return from run(). link_matrix()
                // captures mOriginalBase on every call, so restore it before the next call.
                this->restore_indexing_base();

                return aResult ;
            }

//------------------------------------------------------------------------------

            real
            EigenValues::run_arpack( const int_t aJob, const real aSigma )
            {

                real aResult = BELFEM_QUIET_NAN ;
#ifdef BELFEM_ARPACK
                this->link_matrix();

                mInfo.fill( 0  );

                // job 0 asks for the small end of the spectrum, job 1 for
                // the large one, so the count comes from the matching
                // setter rather than from one shared value
                const int_t tNumEigenValues = aJob == 0 ?
                        mNumMinVals : mNumMaxVals ;

                // ncv, maxit and tol are sized here rather than read off a
                // hardwired member. aSigma != 0 marks the folded run, which
                // needs the tight tolerance
                int_t tSubspaceSize = 0 ;
                int_t tNumMaxIter   = 0 ;
                real  tTolerance    = 0.0 ;

                if( ! this->configure( aJob, aSigma != 0.0, tNumEigenValues,
                                       tSubspaceSize, tNumMaxIter, tTolerance ) )
                {
                    message( InfoLevel::Verbose,
                        "ARPACK-ng: no legal Krylov subspace fits the basis budget at n = %i.\n"
                        "                 The conditioning estimate is not available.\n",
                        ( int ) mN );
                    mSubspaceInfeasible = true ;
                    return BELFEM_QUIET_NAN ;
                }

                // one call site, two drivers. The argument lists and the info
                // layout are identical by design, so only the symbol and the
                // decoders change
                if( mSymmetric )
                {
                    arpack::arpack_symmetric_eigen(
                    &mN,
                    &mNNZ,
                    mK->data(),
                    mK->type() == SpMatrixType::CSC ? mK->rows() : mK->cols(),
                    mK->pointers(),
                    &aJob,
                    &tNumEigenValues,
                    &tSubspaceSize,
                    &tTolerance,
                    &tNumMaxIter,
                    &aSigma,
                    mLambdaReal.data(),
                    mLambdaImag.data(),
                    mInfo.data() ) ;
                }
                else
                {
                arpack::arpack_standard_eigen(
                &mN,
                &mNNZ,
                mK->data(),
                mK->type() == SpMatrixType::CSC ? mK->rows() : mK->cols(),
                mK->pointers(),
                &aJob,
                &tNumEigenValues,
                &tSubspaceSize,
                &tTolerance,
                &tNumMaxIter,
                &aSigma,
                mLambdaReal.data(),
                mLambdaImag.data(),
                mInfo.data() ) ;
                }

                // check error messages. dsaupd and dnaupd do NOT share an
                // error table any more than dnaupd and dneupd do, so the
                // decoder follows the driver that ran
                if( mSymmetric )
                {
                    arpack::check_saupd( mInfo( arpack::gInfoNaupd ) );
                    arpack::check_seupd( mInfo( arpack::gInfoNeupd ) );
                }
                else
                {
                    arpack::check_naupd( mInfo( arpack::gInfoNaupd ) );
                    arpack::check_neupd( mInfo( arpack::gInfoNeupd ) );
                }

                // a non-fatal dnaupd exit still lands here, so the
                // converged count decides whether the value is usable
                const int_t tNumConverged = mInfo( arpack::gInfoNumConverged );


                // non-convergence is an expected algorithmic outcome, not an
                // error: this is a diagnostic, and aborting a production run
                // because a condition number failed to converge turns a
                // recoverable state into a dead job. Same contract as
                // run_parpack -- the caller sees a NaN either way
                if( tNumConverged < tNumEigenValues )
                {
                    message( InfoLevel::Verbose,
                        "ARPACK-ng [ %s ] converged %i of %i in %i restarts\n"
                        "                 ( ncv = %i, %i products, tol %.1e ).\n",
                        mRunLabel,
                        ( int ) tNumConverged,
                        ( int ) tNumEigenValues,
                        ( int ) mInfo( arpack::gInfoNumIterations ),
                        ( int ) mInfo( arpack::gInfoSubspaceSize ),
                        ( int ) mInfo( arpack::gInfoNumOperations ),
                        ( double ) tTolerance );
                    return BELFEM_QUIET_NAN ;
                }

                // dneupd tops out at nev+1 converged values, which is what
                // the lambda buffers are sized for
                BELFEM_ASSERT( tNumConverged <= ( int_t ) mLambdaReal.length(),
                    "ARPACK-ng reported %i converged values, but only %lu fit into the buffer.",
                    ( int ) tNumConverged,
                    ( long unsigned int ) mLambdaReal.length() );

                // dneupd does not promise an ordering the caller can rely
                // on, so the extremum is picked from the converged set
                // rather than read off the first slot
                aResult = this->reduce_extremum( aJob, tNumConverged );
#else
                BELFEM_ERROR( false,
                    "Can not compute eigenvalues: BELFEM was built without ARPACK-ng.\n"
                    "                 Reconfigure with USE_ARPACK=ON.\n" );
#endif
                return aResult ;
            }

 //------------------------------------------------------------------------------

            real
            EigenValues::run_parpack( const int_t aJob, const real aSigma )
            {
                real aResult = BELFEM_QUIET_NAN ;
#ifdef BELFEM_PARPACK

                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
                // COLLECTIVE from here to the end. Every rank must reach
                // every collective in the same order -- one rank returning
                // early hangs the others
                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

                // only the master holds the full matrix ; a worker's
                // system_matrix() is its assembly submatrix, and its n_rows() is a
                // local dof count rather than N
                SpMatrix * tMatrix        = nullptr ;
                int_t      tNumGlobalRows = 0 ;
                int_t      tNumNonzeros   = 0 ;

                if( mParent->parent()->is_master() )
                {
                    this->link_matrix();

                    tMatrix        = mK ;
                    tNumGlobalRows = mN ;
                    tNumNonzeros   = mNNZ ;
                }

                // PARPACK runs one algorithm redundantly on every rank and
                // stays in lockstep only because the ranks take the same
                // branches. Everything it branches on is taken from the
                // broadcast value, never from the local member -- a divergent
                // nev or job changes the trip count inside pdnaupd and hangs
                broadcast( tNumGlobalRows );
                broadcast( tNumNonzeros );

                int_t tJob = aJob ;
                broadcast( tJob );

                int_t tNumEigenValues = tJob == 0 ? mNumMinVals : mNumMaxVals ;
                broadcast( tNumEigenValues );

                // sigma CHANGES THE OPERATOR, so a divergent value would put
                // the ranks on different problems rather than merely on
                // different schedules. It travels with job and nev for the
                // same reason they do
                real tSigma = aSigma ;
                broadcast( tSigma );

                // ncv, maxit and tol are SIZED ON THE MASTER and broadcast.
                // They must not be computed independently per rank: configure()
                // reads mN, which is a global row count on the master and a
                // local dof count on a worker, so the ranks would size
                // different subspaces and part company inside pdnaupd
                int_t tSubspaceSize = 0 ;
                int_t tNumMaxIter   = 0 ;
                real  tTolerance    = 0.0 ;
                int_t tFeasible     = 0 ;

                if( mParent->parent()->is_master() )
                {
                    tFeasible = this->configure( tJob, tSigma != 0.0, tNumEigenValues,
                                                 tSubspaceSize, tNumMaxIter,
                                                 tTolerance ) ? 1 : 0 ;
                }

                broadcast( tFeasible );
                broadcast( tNumMaxIter );
                broadcast( tSubspaceSize );
                broadcast( tTolerance );

                // collective: every rank leaves together or none does
                if( tFeasible == 0 )
                {
                    if( mCommRank == 0 )
                    {
                        message( InfoLevel::Verbose,
                            "PARPACK: no legal Krylov subspace fits the basis budget at n = %i.\n"
                            "                 The conditioning estimate is not available.\n",
                            ( int ) tNumGlobalRows );
                    }

                    // tFeasible was broadcast, so this is uniform
                    mSubspaceInfeasible = true ;
                    return BELFEM_QUIET_NAN ;
                }

                // the lambda buffers carry the same layout everywhere,
                // because pdneupd returns the same values on every rank
                index_t tNumLambda = tNumEigenValues + 1 ;
                if( mLambdaReal.length() < tNumLambda )
                {
                    mLambdaReal.set_size( tNumLambda );
                    mLambdaImag.set_size( tNumLambda );
                }

                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
                // row distribution. The sparsity pattern is scattered only
                // when the structure actually changes -- reset() runs after
                // every Jacobian computation, so it is the wrong hook
                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
                int_t tRebuild = 0 ;

                if( mParent->parent()->is_master() )
                {
                    tRebuild = ( mDistMatrix    == nullptr
                              || mDistSource     != mK
                              || mDistNumRows    != tNumGlobalRows
                              || mDistNumNonzeros != tNumNonzeros ) ? 1 : 0 ;
                }

                // the decision has to be identical everywhere: the rebuild
                // path is collective
                broadcast( tRebuild );

                if( tRebuild == 1 )
                {
                    if( mDistMatrix != nullptr )
                    {
                        delete mDistMatrix ;
                        mDistMatrix = nullptr ;
                    }

                    // The parameters are read during construction only. Except with STRUMPACK,
                    // METIS makes DistMatrix permute the matrix, which costs a second copy.
                    // The permutation is symmetric and preserves the spectrum.
                    SolverParameters tDistParams( mParent->solver()->type() );
                    tDistParams.set_reordering_method( ReorderingMethod::NATURAL );

                    // DistMatrix::create_matrix sets zero-based indexing before the pattern is
                    // copied.
                    // distribute_values() enforces it again on each call. The +1 below converts the
                    // copied pattern to one-based indexing.
                    mDistMatrix = new sparse::DistMatrixCSR< int_t >(
                            &tDistParams, tMatrix );

                    const int_t   tMyRows  = mDistMatrix->n_rows();
                    const int_t * tPtrs    = mDistMatrix->pointers();
                    const int_t * tIndices = mDistMatrix->indices();
                    const int_t   tMyNnz   = tPtrs[ tMyRows ];

                    // DistMatrixCSR hands its arrays out const and builds
                    // them zero-based ; PARPACK wants one-based. Copy once
                    // per structure change, then shift with the vector
                    // operator rather than a loop
                    mParpackPointers.set_size( tMyRows + 1 );
                    std::copy( tPtrs, tPtrs + tMyRows + 1,
                               mParpackPointers.data() );
                    mParpackPointers += 1 ;

                    mParpackIndices.set_size( tMyNnz );
                    std::copy( tIndices, tIndices + tMyNnz,
                               mParpackIndices.data() );
                    mParpackIndices += 1 ;

                    mDistSource       = mK ;
                    mDistNumRows      = tNumGlobalRows ;
                    mDistNumNonzeros  = tNumNonzeros ;
                }

                // collective: rank 0 scatters the values, the others receive
                mDistMatrix->distribute_values( tMatrix );

                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
                // solve
                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
                const int_t tMyRows = mDistMatrix->n_rows();
                const int_t tMyNnz  = mParpackPointers( tMyRows ) - 1 ;

                mInfo.fill( 0 );

                // UMFPACK, SUPERLU, and MUMPS distribute compressed sparse column blocks with row
                // indices. PARPACK sees the transpose, which has the same spectrum. Enabling rvec
                // in parpacktools.f90 would return left eigenvectors of the original matrix.
                // mSymmetric is set at setup and is identical on every rank.
                if( mSymmetric )
                {
                    parpack::parpack_symmetric_eigen(
                            &tMyRows,
                            &tNumGlobalRows,
                            &tMyNnz,
                            mDistMatrix->values(),
                            mParpackIndices.data(),
                            mParpackPointers.data(),
                            &tJob,
                            &tNumEigenValues,
                            &tSubspaceSize,
                            &tTolerance,
                            &tNumMaxIter,
                            &tSigma,
                            mLambdaReal.data(),
                            mLambdaImag.data(),
                            mInfo.data() ) ;
                }
                else
                {
                parpack::parpack_standard_eigen(
                        &tMyRows,
                        &tNumGlobalRows,
                        &tMyNnz,
                        mDistMatrix->values(),
                        mParpackIndices.data(),
                        mParpackPointers.data(),
                        &tJob,
                        &tNumEigenValues,
                        &tSubspaceSize,
                        &tTolerance,
                        &tNumMaxIter,
                        &tSigma,
                        mLambdaReal.data(),
                        mLambdaImag.data(),
                        mInfo.data() ) ;
                }

                // we only print the error on the first proc
                // a crash will cause the whole run to abort
                if ( mCommRank == 0 )
                {
                    if( mSymmetric )
                    {
                        arpack::check_saupd( mInfo( arpack::gInfoNaupd ) );
                        arpack::check_seupd( mInfo( arpack::gInfoNeupd ) );
                    }
                    else
                    {
                        arpack::check_naupd( mInfo( arpack::gInfoNaupd ) );
                        arpack::check_neupd( mInfo( arpack::gInfoNeupd ) );
                    }
                }

                const int_t tNumConverged = mInfo( arpack::gInfoNumConverged );

                // non-convergence is an expected algorithmic outcome, not an
                // error: this is a diagnostic, and aborting a production run
                // because a condition number failed to converge converts a
                // recoverable state into a dead job
                if( tNumConverged < tNumEigenValues )
                {
                    if( mCommRank == 0 )
                    {
                        message( InfoLevel::Verbose,
                            "PARPACK [ %s ] converged %i of %i in %i restarts\n"
                            "                 ( ncv = %i, %i products, tol %.1e ).\n",
                            mRunLabel,
                            ( int ) tNumConverged,
                            ( int ) tNumEigenValues,
                            ( int ) mInfo( arpack::gInfoNumIterations ),
                            ( int ) mInfo( arpack::gInfoSubspaceSize ),
                            ( int ) mInfo( arpack::gInfoNumOperations ),
                            ( double ) tTolerance );
                    }
                    return BELFEM_QUIET_NAN ;
                }

                BELFEM_ASSERT( tNumConverged <= ( int_t ) mLambdaReal.length(),
                    "PARPACK reported %i converged values, but only %lu fit into the buffer.",
                    ( int ) tNumConverged,
                    ( long unsigned int ) mLambdaReal.length() );

                // pdneupd returns the same values on every rank, so this
                // reduction is local and still agrees across ranks
                aResult = this->reduce_extremum( tJob, tNumConverged );
#else
                BELFEM_ERROR( false,
                    "Can not compute eigenvalues in parallel: BELFEM was built without PARPACK.\n"
                    "                 Reconfigure with USE_PARPACK=ON.\n" );
#endif
                return aResult ;
            }

            void
            EigenValues::restore_indexing_base()
            {
                if ( mParent->parent()->is_master() && mOriginalBase == 0 )
                {
                    mK->set_indexing_base( SpMatrixIndexingBase::Cpp );
                }
            }

//------------------------------------------------------------------------------

            real
            EigenValues::reduce_extremum(
                    const int_t aJob,
                    const int_t aNumConverged )
            {
                int_t tWinner = 0 ;

                real tResult = std::sqrt( mLambdaReal( 0 ) * mLambdaReal( 0 )
                    + mLambdaImag( 0 ) * mLambdaImag( 0 ) );

                for( int_t k=1; k<aNumConverged; ++k )
                {
                    real tLambda = std::sqrt( mLambdaReal( k ) * mLambdaReal( k )
                        + mLambdaImag( k ) * mLambdaImag( k ) );

                    if( aJob == 0 ? tLambda < tResult : tLambda > tResult )
                    {
                        tResult = tLambda ;
                        tWinner = k ;
                    }
                }

                // the signed parts come from the slot that WON, not from slot
                // zero and not recomputed: the returned magnitude and the two
                // members must describe one and the same Ritz value, or a
                // guard reads one value while the caller uses another
                mExtremalReal = mLambdaReal( tWinner );
                mExtremalImag = mLambdaImag( tWinner );

                return tResult ;
            }

//------------------------------------------------------------------------------

            real
            EigenValues::compute_smallest_eigenvalues()
            {
                return this->run( 0, 0.0 );
            }

//------------------------------------------------------------------------------

            real
            EigenValues::compute_largest_eigenvalues()
            {
                return this->run( 1, 0.0 );
            }

//------------------------------------------------------------------------------

            real EigenValues::compute_conditioning()
            {
                // An end of the spectrum that has been proven out of reach is
                // not tried again. Retrying it cost 4747 ms PER TIMESTEP on
                // tapestack3d ( n = 97095 ) and produced nothing on any of
                // them. The flag is only ever assigned from a broadcast
                // outcome, so every rank leaves here together
                if( mDiagnosticUnavailable )
                {
                    return BELFEM_QUIET_NAN ;
                }

                if( mMatrixFlag )
                {
                    mParent->compute_jacobian_and_rhs();
                }

                // dneupd hands back an exact zero imaginary part for a real
                // eigenvalue -- it stores a complex pair explicitly -- so this
                // threshold only has to survive roundoff, not resolve anything
                constexpr real tImagTolerance = 1e-8 ;

                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
                // 1. rho = max |lambda|, the plain exterior request. This is
                //    the end Arnoldi is good at: measured 5 restarts / 61
                //    products against 122 / 1231 for the small end
                // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
                mRunLabel = "largest |lambda|" ;

                const real tRho = this->run( 1, 0.0 );

                const int_t tRhoProducts = mInfo( arpack::gInfoNumOperations );

                // Rank 0 computes and broadcasts the outcome. Without PARPACK, only the scalar
                // result is broadcast from the eigensolver, so workers' Ritz buffers are stale.
                int_t tOutcome = ( int_t ) EigenOutcome::Ok ;

                if( mParent->parent()->is_master() )
                {
                    if( std::isnan( tRho ) )
                    {
                        // an infeasible subspace is not a failed iterate: no
                        // run of this size can ever be attempted, so it latches
                        // at once rather than spending its strikes
                        tOutcome = mSubspaceInfeasible ?
                                ( int_t ) EigenOutcome::Infeasible :
                                ( int_t ) EigenOutcome::NotConverged ;
                    }
                    else if( std::abs( mExtremalImag )
                             > tImagTolerance * std::abs( mExtremalReal ) )
                    {
                        // a complex extremal value means the operator is not
                        // the symmetric one this path assumes, and the ratio
                        // would not be kappa_2 even if the small end converged
                        tOutcome = ( int_t ) EigenOutcome::Complex ;
                    }
                }

                broadcast( tOutcome );

                if( tOutcome != ( int_t ) EigenOutcome::Ok )
                {
                    return this->report_unavailable( tOutcome );
                }

                // reported HERE rather than only on full success: when the fold
                // fails, the run used to say nothing at all about the end that
                // worked, so a failing log could not tell anyone what
                // lambda_max was or how cheap the first end is
                if( mCommRank == 0 )
                {
                    message( InfoLevel::Verbose,
                        "%s: lambda_max %.4e ( %i products ).\n",
                        mBackendLabel.c_str(),
                        ( double ) tRho,
                        ( int ) tRhoProducts );
                }

                // Shift-invert improves separation at the small end of the spectrum.
                // A spectral fold preserves ratios of eigenvalue differences.
                mRunLabel = "shift-invert smallest lambda" ;

                real tLambdaMin = this->run_shift_invert( tOutcome );

                // run_shift_invert broadcasts its own outcome, so every rank
                // reaches this branch with the same value
                if( tOutcome == ( int_t ) EigenOutcome::Ok )
                {
                    if( std::isnan( tLambdaMin ) )
                    {
                        tOutcome = ( int_t ) EigenOutcome::NotConverged ;
                    }
                    else if( tLambdaMin <= 0.0 )
                    {
                        // lambda_max / lambda_min is kappa_2 only for a symmetric positive definite
                        // matrix, so a nonpositive lambda_min is reported instead of a ratio.
                        tOutcome = ( int_t ) EigenOutcome::NotPositiveDefinite ;
                    }
                    else if( tLambdaMin > tRho )
                    {
                        // lambda_min <= lambda_max <= rho always
                        tOutcome = ( int_t ) EigenOutcome::Inconsistent ;
                    }
                }

                if( tOutcome != ( int_t ) EigenOutcome::Ok )
                {
                    return this->report_unavailable( tOutcome );
                }

                mOutcome      = EigenOutcome::Ok ;
                mFailureCount = 0 ;

                // lambda_min > 0 has now been PROVEN, so every eigenvalue lies
                // in ( 0, rho ] and lambda_max is rho itself
                const real tKappa = tRho / tLambdaMin ;

                // reporting only, rank 0. message() does not filter by rank --
                // every other message in this file guards it explicitly -- and
                // under PARPACK configure() runs on the master alone, so
                // mEffectiveTolerance is only meaningful here
                if( mCommRank == 0 )
                {
                    // the achieved product count, not a modeled budget: this is
                    // the number that tells anyone re-tuning the heuristic what
                    // the folded end actually costs on THIS matrix
                    message( InfoLevel::Verbose,
                        "%s: lambda_min %.4e ( %i products ), kappa %.3e.\n",
                        mBackendLabel.c_str(),
                        ( double ) tLambdaMin,
                        ( int ) mInfo( arpack::gInfoNumOperations ),
                        ( double ) ( tRho / tLambdaMin ) );

                    // The tolerance used is the one configure() applied, including an explicit
                    // set_tolerance(). The warning marks a resolution-limited estimate.
                    if( tKappa * mEffectiveTolerance > 0.1 )
                    {
                        message( InfoLevel::Verbose,
                            "%s: kappa ~ %.2e is at the resolution limit of the folded\n"
                            "                 estimate ( tol %.1e x kappa ). Read it as an order of magnitude.\n",
                            mBackendLabel.c_str(),
                            ( double ) tKappa,
                            ( double ) mEffectiveTolerance );
                    }
                }

                return tKappa ;
            }

//------------------------------------------------------------------------------

            namespace
            {
                /**
                 * Unfreezes the factorization on scope exit, including when a frozen solve
                 * throws or freeze_factorization() throws on its identity check.
                 */
                class FrozenScopeGuard
                {
                    solver::Wrapper * mWrapper = nullptr ;

                public:

                    FrozenScopeGuard() = default ;

                    ~FrozenScopeGuard()
                    {
                        if( mWrapper != nullptr )
                        {
                            mWrapper->unfreeze_factorization();
                        }
                    }

                    void
                    arm( solver::Wrapper * aWrapper )
                    {
                        mWrapper = aWrapper ;
                    }

                    void
                    release()
                    {
                        mWrapper = nullptr ;
                    }
                };
            }

//------------------------------------------------------------------------------

            real
            EigenValues::run_shift_invert( int_t & aOutcome )
            {
                aOutcome = ( int_t ) EigenOutcome::Ok ;

#if defined( BELFEM_MUMPS ) && defined( BELFEM_ARPACK )
                const bool tIsMaster = mParent->parent()->is_master() ;

                // ---- sizing. Master decides, everyone is told: mN is a
                // global row count on the master and a LOCAL dof count on a
                // worker, so a rank that sized this itself would size a
                // different problem
                int_t tSubspaceSize = 0 ;
                int_t tNumMaxIter   = 0 ;
                real  tTolerance    = 0.0 ;
                int_t tNumRows      = 0 ;
                int_t tFeasible     = 0 ;

                if( tIsMaster )
                {
                    tNumRows  = mN ;
                    tFeasible = this->configure( 1, true, mNumMinVals,
                                                 tSubspaceSize, tNumMaxIter,
                                                 tTolerance ) ? 1 : 0 ;
                }

                broadcast( tFeasible );
                broadcast( tNumRows );
                broadcast( tSubspaceSize );
                broadcast( tNumMaxIter );
                broadcast( tTolerance );

                if( tFeasible == 0 )
                {
                    aOutcome = ( int_t ) EigenOutcome::Infeasible ;
                    return BELFEM_QUIET_NAN ;
                }

                const int_t tNumEigenValues = mNumMinVals ;
                const int_t tLdv            = tNumRows ;
                const int_t tLworkl         = tSubspaceSize * ( tSubspaceSize + 8 ) ;

                // ---- the dedicated solver. Built here rather than reusing
                // mSolver: this one must be MUMPS whatever the field's
                // production solver is, because MUMPS is the wrapper that can
                // freeze a factorization. Every rank builds it -- Solver's
                // constructor and first solve are collective
                if( mShiftInvertSolver == nullptr )
                {
                    mShiftInvertSolver = new Solver( SolverType::MUMPS );

                    // UNSYMMETRIC ( SYM = 0 ), even though the matrix is
                    // symmetric: BELFEM hands MUMPS the FULL matrix, and SYM != 0 would factorize
                    // a different matrix ( src/sparse/doc/sparse_usage_guide.md, "Exploit Symmetry" ).
                    // Do not "optimize" this without first making the caller supply a triangle
                    mShiftInvertSolver->set_symmetry_mode(
                            SymmetryMode::Unsymmetric );
                }

                // Enable soft failure on every rank before any solve so a factorization failure
                // reports SolverFailed and the production solve can continue.
                mShiftInvertSolver->wrapper()->set_soft_fail( true );

                // the latch is sticky by design, so a failure recorded by an
                // earlier call would make every later one look failed
                mShiftInvertSolver->wrapper()->clear_failure();

                // ---- ARPACK state. Master-only storage: a worker never
                // enters the Fortran side
                if( tIsMaster )
                {
                    mSiResid.set_size( tNumRows, 0.0 );
                    mSiBasis.set_size( tLdv * tSubspaceSize, 0.0 );
                    mSiWorkD.set_size( 3 * tNumRows, 0.0 );
                    mSiWorkL.set_size( tLworkl, 0.0 );
                    mSiIparam.set_size( 11, 0 );
                    mSiIpntr.set_size( 11, 0 );
                    mSiLambda.set_size( tNumEigenValues, 0.0 );

                    mSiIparam( 0 ) = 1 ;            // exact shifts, so ido = 3 cannot occur
                    mSiIparam( 2 ) = tNumMaxIter ;  // restart cap
                    mSiIparam( 6 ) = 3 ;            // MODE 3: shift-invert
                }

                // the solve vectors are needed on EVERY rank: the solve is
                // collective and each rank passes its own pair, even though
                // only the master's carry data
                mSiRhs.set_size( tNumRows, 0.0 );
                mSiLhs.set_size( tNumRows, 0.0 );

                // MUMPS ignores worker-side storage, but the collective solve dereferences mK on
                // every rank. SolverData::reset() can invalidate mK on any rank. Workers pass
                // their own assembly submatrix, as in the production solve.
                mK = mParent->system_matrix() ;

                BELFEM_ERROR( mK != nullptr,
                    "EigenValues::run_shift_invert() : system_matrix() returned null - "
                    "the system matrix has been reset and not rebuilt" );

                int_t tIdo   = 0 ;
                int_t tInfo  = 0 ;
                real  tSigma = 0.0 ;   // shift zero: we want the eigenvalues nearest the origin

                // The master broadcasts the command so every rank runs the same sequence of
                // collective solves. tIdo is master-only state.
                constexpr int_t tCmdStop = 0 ;
                constexpr int_t tCmdSolve = 1 ;
                constexpr int_t tCmdCopy = 2 ;

                FrozenScopeGuard tGuard ;
                bool  tFrozen  = false ;
                int_t tCommand = tCmdStop ;

                while( true )
                {
                    if( tIsMaster )
                    {
                        arpack::arpack_si_step(
                                &tIdo,
                                &tNumRows,
                                &tNumEigenValues,
                                &tSubspaceSize,
                                &tTolerance,
                                mSiResid.data(),
                                mSiBasis.data(),
                                &tLdv,
                                mSiIparam.data(),
                                mSiIpntr.data(),
                                mSiWorkD.data(),
                                mSiWorkL.data(),
                                &tLworkl,
                                &tInfo );

                        tCommand = ( tIdo == -1 || tIdo == 1 ) ? tCmdSolve :
                                     tIdo == 2                   ? tCmdCopy  :
                                                                   tCmdStop ;
                    }

                    broadcast( tCommand );

                    if( tCommand == tCmdStop )
                    {
                        break ;
                    }

                    if( tCommand == tCmdCopy )
                    {
                        // ---- ido = 2 is y = B*x, and B is the identity here,
                        // so it reduces to a copy of master-local data. NO
                        // collective: every rank must agree to skip the solve,
                        // which is why this is reached through the broadcast
                        // word and not through tIdo
                        if( tIsMaster )
                        {
                            const int_t tX = mSiIpntr( 0 ) - 1 ;  // ipntr is 1-based
                            const int_t tY = mSiIpntr( 1 ) - 1 ;

                            for( int_t k=0; k<tNumRows; ++k )
                            {
                                mSiWorkD( tY + k ) = mSiWorkD( tX + k );
                            }
                        }

                        continue ;
                    }

                    {
                        // For ido = 1 in mode 3, the operand is B*x in WORKD(ipntr(3)).
                        // See ARPACK-ng 3.9.1, dsaupd.f, IDO = 1.
                        if( tIsMaster )
                        {
                            const int_t tSrc = ( tIdo == 1 ? mSiIpntr( 2 )
                                                           : mSiIpntr( 0 ) ) - 1 ;

                            for( int_t k=0; k<tNumRows; ++k )
                            {
                                mSiRhs( k ) = mSiWorkD( tSrc + k );
                            }
                        }

                        // COLLECTIVE. The first one runs JOB 6 and builds the
                        // factorization ; every later one runs JOB 3 against
                        // it. There is no dummy solve -- the factorizing solve
                        // IS the first operator application
                        mShiftInvertSolver->solve( *mK, mSiLhs, mSiRhs );

                        int_t tSolveFailed =
                                mShiftInvertSolver->wrapper()->failed() ? 1 : 0 ;
                        broadcast( tSolveFailed );

                        if( tSolveFailed == 1 )
                        {
                            aOutcome = ( int_t ) EigenOutcome::SolverFailed ;
                            break ;
                        }

                        // freeze on the way out of the FIRST successful solve,
                        // so every later application reuses these factors
                        if( ! tFrozen )
                        {
                            // guard armed BEFORE the freeze: if
                            // freeze_factorization() throws on its identity
                            // check, the scope must still be dropped on the
                            // way out
                            tGuard.arm( mShiftInvertSolver->wrapper() );

                            mShiftInvertSolver->wrapper()
                                    ->freeze_factorization( *mK );
                            tFrozen = true ;
                        }

                        if( tIsMaster )
                        {
                            const int_t tY = mSiIpntr( 1 ) - 1 ;

                            for( int_t k=0; k<tNumRows; ++k )
                            {
                                mSiWorkD( tY + k ) = mSiLhs( k );
                            }
                        }
                    }
                }

                // ---- the scope ends here, on EVERY path including the
                // failure break above. Nothing below may run a frozen solve
                if( tFrozen )
                {
                    // Release the guard first. If the explicit unfreeze throws, an armed guard
                    // would call unfreeze again during unwinding. A second exception terminates
                    // the process.
                    tGuard.release();
                    mShiftInvertSolver->wrapper()->unfreeze_factorization();
                }

                // ---- extraction and outcome, decided on the master and
                // broadcast before anyone branches on it
                real tLambdaMin = BELFEM_QUIET_NAN ;

                if( aOutcome == ( int_t ) EigenOutcome::Ok )
                {
                    if( tIsMaster )
                    {
                        if( tInfo < 0 )
                        {
                            aOutcome = ( int_t ) EigenOutcome::NotConverged ;
                        }
                        else
                        {
                            int_t tExtractInfo = 0 ;

                            arpack::arpack_si_extract(
                                    &tSigma,
                                    &tNumRows,
                                    &tNumEigenValues,
                                    &tSubspaceSize,
                                    &tTolerance,
                                    mSiResid.data(),
                                    mSiBasis.data(),
                                    &tLdv,
                                    mSiIparam.data(),
                                    mSiIpntr.data(),
                                    mSiWorkD.data(),
                                    mSiWorkL.data(),
                                    &tLworkl,
                                    mSiLambda.data(),
                                    &tExtractInfo );

                            mInfo.fill( 0 );
                            mInfo( arpack::gInfoNaupd )         = tInfo ;
                            mInfo( arpack::gInfoNeupd )         = tExtractInfo ;
                            mInfo( arpack::gInfoNumConverged )  = mSiIparam( 4 ) ;
                            mInfo( arpack::gInfoNumIterations ) = mSiIparam( 2 ) ;
                            mInfo( arpack::gInfoNumOperations ) = mSiIparam( 8 ) ;
                            mInfo( arpack::gInfoSubspaceSize )  = tSubspaceSize ;

                            if( tExtractInfo != 0
                                || mSiIparam( 4 ) < tNumEigenValues )
                            {
                                aOutcome = ( int_t ) EigenOutcome::NotConverged ;
                            }
                            else
                            {
                                // ALREADY eigenvalues of A: dseupd applied
                                // lambda = 1/theta + sigma itself. A
                                // reciprocal here would invert them twice
                                tLambdaMin = mSiLambda( 0 );

                                for( int_t k=1; k<mSiIparam( 4 )
                                             && k<( int_t ) mSiLambda.length(); ++k )
                                {
                                    if( mSiLambda( k ) < tLambdaMin )
                                    {
                                        tLambdaMin = mSiLambda( k );
                                    }
                                }
                            }
                        }
                    }
                }

                broadcast( aOutcome );
                broadcast( tLambdaMin );

                // Keeping the MUMPS instance lets select_job() reuse the analysis (job 5)
                // on the next step for the same matrix. The last factors stay resident until
                // ~EigenValues().

                return tLambdaMin ;
#else
                // needs MUMPS to hold the factorization for repeated solves
                // and ARPACK to drive them
                aOutcome = ( int_t ) EigenOutcome::Infeasible ;
                return BELFEM_QUIET_NAN ;
#endif
            }

//------------------------------------------------------------------------------

            real
            EigenValues::report_unavailable( const int_t aOutcome )
            {
                mOutcome = ( EigenOutcome ) aOutcome ;

                // Immediate latching on a size or basis limit assumes a fixed degree-of-freedom
                // count. If it can change, clear the latch or key it by size. The spectrum can
                // change as the Jacobian is rebuilt, so NotPositiveDefinite gets retries.
                ++mFailureCount ;

                const bool tLatch =
                        mOutcome == EigenOutcome::Infeasible
                     || mFailureCount >= mMaxFailures ;

                if( mCommRank == 0 )
                {
                    // EVERY enumerator gets its own arm, and the default names
                    // the unmatched value instead of reading as a diagnosis.
                    char tUnhandled[ 96 ];
                    std::snprintf( tUnhandled, sizeof( tUnhandled ),
                        "unhandled eigen outcome %i - a missing arm, not a diagnosis",
                        ( int ) mOutcome );

                    const char * tReason =
                        mOutcome == EigenOutcome::NotConverged        ?
                            "ARPACK did not converge the requested value" :
                        mOutcome == EigenOutcome::Complex             ?
                            "the extremal eigenvalue is complex, so the spectral ratio is undefined" :
                        mOutcome == EigenOutcome::NotPositiveDefinite ?
                            // NOT "no spectral fold can reach it": the fold was
                            // retired in favour of shift-invert, which CAN
                            // return a negative lambda_min. What the outcome
                            // now means is that the value came back and was not
                            // positive, so the ratio is not a condition number
                            "the smallest eigenvalue came back non-positive, so the spectrum is not\n"
                            "                 positive definite and the ratio is not a condition number" :
                        mOutcome == EigenOutcome::Inconsistent        ?
                            "the fold returned lambda_min > lambda_max, so the spectrum is not real" :
                        mOutcome == EigenOutcome::Infeasible          ?
                            "no legal Krylov subspace fits the basis budget" :
                        mOutcome == EigenOutcome::SolverFailed        ?
                            // deliberately NOT "the factorization failed":
                            // wrapper()->failed() is raised by a failed or
                            // registry-exhausted CREATE as well as by a failed
                            // factorization or frozen solve, so naming factors
                            // would point at the wrong subsystem a second time
                            "the linear solver behind the shift-invert could not supply an\n"
                            "                 instance or complete a solve" :
                            tUnhandled ;

                    // Both debug executables construct gLog at Detailed, so the reason must be
                    // logged at that level to appear alongside the diagnostic.
                    if( tLatch )
                    {
                        message( InfoLevel::Detailed,
                            "%s: %s.\n"
                            "                 The conditioning diagnostic is switched OFF for the rest of\n"
                            "                 this run rather than retried every timestep.\n",
                            mBackendLabel.c_str(),
                            tReason );
                    }
                    else
                    {
                        message( InfoLevel::Detailed,
                            "%s: %s.\n"
                            "                 No conditioning estimate for this step ( strike %i of %i ).\n",
                            mBackendLabel.c_str(),
                            tReason,
                            ( int ) mFailureCount,
                            ( int ) mMaxFailures );
                    }
                }

                mDiagnosticUnavailable = tLatch ;

                return BELFEM_QUIET_NAN ;
            }

//------------------------------------------------------------------------------

            real
            EigenValues::compute_lambda_max()
            {
                this->compute_matrices();
                mMatrixFlag = true ;

                if( mParent->parent()->is_master() )
                {
                    if( mFirstRun )
                    {
                        mX.set_size( mN );
                        mY.set_size( mN );
                        mZ.set_size( mN );
                        mXreal.set_size( mN );
                        mYreal.set_size( mN );
                        mZreal.set_size( mN );


                        random_seed();
                        for( int_t k=0; k<mN; ++k )
                        {
                            mXreal( k ) = rand();
                        }

                        mK->multiply( mXreal, mYreal );
                        mXreal /= std::sqrt( std::abs( dot( mXreal, mYreal ) ) );

                        mXimag.set_size( mN, 0.0 );
                        mYimag.set_size( mN, 0.0 );
                        mZimag.set_size( mN );

                        for( int_t i=0; i<mN; ++i )
                        {
                            mX( i ) = cplx( mXreal( i ), mXimag( i ) );
                        }

                        mSolver = new Solver( mParent->solver()->type() );
                        mFirstRun = false ;

                    }

                    mLambdaMax = 0 ;
                }
                else
                {
                    if( mFirstRun )
                    {
                        mSolver = new Solver( mParent->solver()->type() );
                        mFirstRun = false ;
                    }
                }


                real tErr = 1.0 ;

                for( int_t k=0; k < mNumMaxIter && tErr > mEpsilon ; ++k )
                {
                    real tNormZi = 0.0 ;
                    if( mParent->parent()->is_master() )
                    {
                        mM->multiply( mXreal, mZreal );



                        if( norm( mXimag ) > BELFEM_EPSILON )
                        {
                            mM->multiply( mXimag, mZimag );
                            tNormZi = norm( mZimag );
                        }
                    }

                    broadcast( tNormZi );

                    mSolver->solve( *mM, mYreal, mZreal );

                    if( tNormZi > BELFEM_EPSILON )
                    {
                        mSolver->solve( *mM, mYimag, mZimag );
                    }
                    else
                    {
                        mYimag.fill( 0.0 );
                    }

                    if( mParent->parent()->is_master() )
                    {
                        mK->multiply( mXreal, mZreal );
                        mK->multiply( mXimag, mZimag ) ;

                        for( int_t i=0; i<mN; ++i )
                        {
                            mY( i ) = cplx( mYreal( i ), mYimag( i ) );
                        }

                        for( int_t i=0; i<mN; ++i )
                        {
                            mZ( i ) = cplx( mZreal( i ), mZimag( i ) );
                        }

                        for( int_t i=0; i<mN; ++i )
                        {
                            mXreal( i ) = std::real( mX( i ) ) ;
                        }
                        for( int_t i=0; i<mN; ++i )
                        {
                            mXimag( i ) = std::imag( mX( i ) ) ;
                        }


                        mK->multiply( mXreal, mYreal );
                        mK->multiply( mXimag, mYimag );

                        mM->multiply( mXreal, mZreal );
                        mM->multiply( mXimag, mZimag );

                        for( int_t i=0; i<mN; ++i )
                        {
                            mY( i ) = std::complex< real >( mYreal( i ), mYimag( i ) );
                        }

                        for( int_t i=0; i<mN; ++i )
                        {
                            mZ( i ) = std::complex< real >( mZreal( i ), mZimag( i ) );
                        }

                        mX = mY / std::sqrt( dot( mX, mZ ) );

                        cplx tLambda = dot( mX, mY ) / dot( mX, mZ );

                        // residual 2-norm; Blaze returns it as a complex with zero
                        // imaginary part, Armadillo as a real
                        const cplx tResidual = norm( mY - tLambda * mZ );
                        tErr = std::abs( tResidual );
                        mLambdaMax = std::abs( tLambda );
                    }

                    comm_barrier();
                    broadcast( tErr );
                    broadcast( mLambdaMax );

                    if( tErr < mEpsilon )
                    {
                        break ;
                    }
                }
                return mLambdaMax ;
            }

//------------------------------------------------------------------------------

            void
            EigenValues::reset()
            {
                mMatrixFlag = false ;
            }

//------------------------------------------------------------------------------
        }
    }
}
