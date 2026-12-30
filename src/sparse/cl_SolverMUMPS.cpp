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

#include <cstdio>

#include "cl_SolverMUMPS.hpp"

#include "mumpstools.hpp"
#include "cl_Communicator.hpp"
#include "cl_Logger.hpp"

#include "commtools.hpp"
#include "fn_available_memory.hpp"

namespace belfem
{
    namespace solver
    {
        namespace
        {
            // ICNTL(14) is workspace relaxation in percent. The cap allows four doublings.
            // The MUMPS guide calls for a larger ICNTL(14) on error -9 even with ICNTL(23) set.
            constexpr int_t gDefaultMemoryRelaxation = 30 ;
            constexpr int_t gMaxMemoryRelaxation     = 480 ;

            // share of the available memory ( per node, per rank, per live
            // instance ) handed to MUMPS as ICNTL(23). The mesh, the other
            // kernel and the page cache all live in the rest
            constexpr double gMemoryBudgetSafety = 0.5 ;

            // the MUMPS shortfall convention for INFO(2)/INFOG(2): a positive
            // value is a count of entries, a negative one is in MILLIONS.
            // Never multiplied back in int_t -- that overflows int32 at
            // 2148 million
            std::string
            missing_entries( const int_t aInfo2 )
            {
                return aInfo2 < 0 ?
                    sprint( "%li million entries", ( long ) -aInfo2 ) :
                    sprint( "%li entries", ( long ) aInfo2 );
            }

            // the same convention for a bare size ( allocation sizes, file
            // sizes in the save/restore arms )
            std::string
            decode_count( const int_t aInfo2 )
            {
                return aInfo2 < 0 ?
                    sprint( "%li million", ( long ) -aInfo2 ) :
                    sprint( "%li", ( long ) aInfo2 );
            }
        }

//------------------------------------------------------------------------------

        MUMPS::MUMPS( const SolverParameters * aParams, const proc_t aMasterRank ) :
            Wrapper( "MUMPS    " , true ),
            mParams( aParams ),
            mMasterRank( aMasterRank )
        {
#ifdef BELFEM_MUMPS
            // allocate user settings
            mIParameters.set_size( 14, 0 );
            mRParameters.set_size( 1, 0.0 );

            // allocate information vectors ( INFO rank-local,
            // INFOG rank-uniform -- see the header ). 80 entries, the
            // library's own width: the BLR memory estimate is INFOG(36)
            mInfo.set_size( 80, 0 );
            mInfoG.set_size( 80, 0 );
            mRInfoG.set_size( 20, 0 );

            this->init_defaults();

#endif
        }

//------------------------------------------------------------------------------

        MUMPS::~MUMPS()
        {
            this->free();
        }

//------------------------------------------------------------------------------

        void
        MUMPS::init_defaults()
        {
#ifdef BELFEM_MUMPS

            // job
            mIParameters( static_cast< index_t >( mumps::Parameter::Job ) ) = -1 ;

            // rank of the Host
            mIParameters( static_cast< index_t >( mumps::Parameter::MasterRank ) ) = ( int_t ) mMasterRank ;

            // Host is working
            mIParameters( static_cast< index_t >( mumps::Parameter::WorkingHost ) ) = 1 ;

            switch ( mParams->reordering_method() )
            {
                // parmetis / ptscotch select what metis / scotch already
                // mean here: the parallel library above the serial one
                case( ReorderingMethod::METIS ):
                case( ReorderingMethod::PARMETIS ):
                {
                    mIParameters( static_cast< index_t >( mumps::Parameter::SerialReordering ) )
                        = static_cast< index_t >( MumpsSerialReodrdering::METIS ) ;
                    mIParameters( static_cast< index_t >( mumps::Parameter::ParallelReordering ) )
                        = static_cast< int_t >( MumpsParallelReodrdering::PARMETIS );
                    break;
                }
                case( ReorderingMethod::SCOTCH ) :
                case( ReorderingMethod::PTSCOTCH ) :
                {
                    mIParameters( static_cast< index_t >( mumps::Parameter::SerialReordering ) )
                        = static_cast< int_t >( MumpsSerialReodrdering::SCOTCH ) ;
                    mIParameters( static_cast< index_t >( mumps::Parameter::ParallelReordering ) )
                        = static_cast< int_t >( MumpsParallelReodrdering::PTSCOTCH );
                    break;
                }
                default:
                {
                    mIParameters( static_cast< index_t >( mumps::Parameter::SerialReordering ) )
                        = static_cast< int_t >( MumpsSerialReodrdering::AUTOMATIC ) ;
                    mIParameters( static_cast< index_t >( mumps::Parameter::ParallelReordering ) )
                        = static_cast< int_t >( MumpsParallelReodrdering::AUTOMATIC ) ;
                }
            }

            //    Determinant         : 0 - no
            //                        : 1 - yes
            mIParameters( static_cast< index_t >( mumps::Parameter::ComputeDeterminant )  ) = 0 ;

            // mumpstools_solve forwards ICNTL(14) only when it is positive.
            // Dynamic pivoting can exhaust the internal work array ( INFO(1) = -9 ).
            mIParameters( static_cast< index_t >( mumps::Parameter::MemoryRelaxation )  )
                = gDefaultMemoryRelaxation ;

            // ICNTL(23): a deck-stated budget caps every factorization from
            // the first one on; unstated, the slot stays 0 and
            // escalate_workspace() fills it from the machine on the first
            // out-of-workspace failure
            mIParameters( static_cast< index_t >( mumps::Parameter::MemoryBudget ) )
                = mParams->have_memory_budget() ?
                    ( int_t ) mParams->memory_budget() : 0 ;

            // Block low-rank compression trades accuracy for memory and requires an explicit
            // request.
            switch ( mParams->compression_method() )
            {
                case( CompressionMethod::BLR ):
                {
                    // ICNTL(35) = Automatic ( 1 ), which MUMPS resolves to
                    // FactorizationAndSolution ( 2 )
                    mIParameters( static_cast< index_t >( mumps::Parameter::CompressionMode  ) )
                        = static_cast< int_t >( MumpsBlockLowRanking::Automatic ) ;
                    break;
                }
                default:
                {
                    mIParameters( static_cast< index_t >( mumps::Parameter::CompressionMode  ) )
                        = static_cast< int_t >( MumpsBlockLowRanking::Off ) ;
                }
            }



            mRParameters( 0 )  = 0.0 ;
#endif
        }

//------------------------------------------------------------------------------

        void
        MUMPS::initialize( SpMatrix & aMatrix,
                const SymmetryMode    aSymmetryMode,
                const int_t aNumRhsColumns )
        {
#ifdef BELFEM_MUMPS
            // refused before a new slot is reserved and mSolverID overwritten
            this->begin_initialize();

            // Solver::solve uses is_initialized() to decide whether to retry creation.
            // Set the parent flag only after creation succeeds so a failed create can be retried.

            // insurance only: the shim always writes the out-arg. But an id
            // must never survive a create that did not happen, because an id
            // that outlives its slot names a slot the first-free scan may
            // since have handed to somebody else
            mSolverID = 0 ;

            // warn if the MPI ranks oversubscribe this node's cores with OpenMP threads
            this->hatch_turtle() ;

            // remember symmetry mode
            // BELFEM supplies the full matrix; MUMPS symmetric modes want one triangle
            // and would silently factorize a different matrix.
            BELFEM_ERROR( aSymmetryMode == SymmetryMode::Unsymmetric,
                "MUMPS symmetry mode %i is not supported: for SYM != 0 MUMPS wants ONE "
                "representative per symmetric coordinate and sums ( i, j ) with ( j, i ), "
                "while BELFEM supplies the full matrix - every off-diagonal would be "
                "counted twice. Use SymmetryMode::Unsymmetric, or add triangle extraction "
                "to this wrapper.",
                ( int ) aSymmetryMode );

            mSymmetryMode = aSymmetryMode ;

            // symmetry mode
            mIParameters( static_cast< index_t >( mumps::Parameter::SymmetryMode )  )
                =  static_cast< int_t >( aSymmetryMode ) ;


            // info level
            mIParameters(  static_cast< index_t >( mumps::Parameter::InfoLevel ) )
                = ( int_t ) gLog.info_level() ;


            // Negative values request a fixed number of refinement steps without a convergence
            // test.
            // Zero disables refinement. Positive values cap refinement with a convergence test.
            // INFO(1) includes warning 8 if the scaled residual criterion is unmet at the cap.
            mIParameters( static_cast< index_t >( mumps::Parameter::NumRefinementSteps ) )
                = aNumRhsColumns == 1 ? 20 : 0 ;


            // CNTL(7) is the block low-rank dropping parameter. MUMPS documents 0.0 as
            // "full precision" ( MUMPS 5.7.3, §5.19 ). The value is inert with compression off.
            mRParameters( 0 ) =
                mParams->compression_method() == CompressionMethod::BLR ?
                    mParams->compression_cutoff() : 0.0 ;

            int_t tInfo ;
            mumpstools_create_solver(
                    mSolverID,
                    tInfo,
                    mIParameters( static_cast< index_t >( mumps::Parameter::WorkingHost ) ),
                    mIParameters( static_cast< index_t >( mumps::Parameter::SymmetryMode ) ) );

            // tInfo reports the JOB = -1 outcome. A positive value is a MUMPS warning.
            // The shim rolls back the slot and returns id -1 on failure. The tInfo check
            // also catches failure if the shim leaves a positive id.
            if( mSolverID <= 0 || tInfo < 0 )
            {
                // On soft failure, the wrapper stays uninitialized so Solver::solve retries
                // creation.
                // The pool is per process. Matching collective create/free calls keep its state
                // aligned.
                // If ranks disagree on exhaustion, only some enter DMUMPS on MPI_COMM_WORLD.
                // The shim owns slot rollback. A stale id could make free() destroy another
                // instance.
                mSolverID = 0 ;

                if( this->soft_fail() )
                {
                    // tInfo is the shim's rank-local INFO(1), or -1000 if the pool is exhausted.
                    // print_soft_fail() reads mInfoG( 0 ), so store this creation status in both
                    // arrays.
                    mInfo.fill( 0 );
                    mInfo( 0 ) = tInfo ;
                    mInfoG.fill( 0 );
                    mInfoG( 0 ) = tInfo ;

                    this->flag_failure() ;
                    this->print_soft_fail() ;
                    return ;
                }

                // -1000 is the shim's own code, not a MUMPS INFO value, and
                // error_message() has no arm for it -- only print_soft_fail()
                // does, which this branch does not reach. Decode it here or a
                // production run ( soft-fail off ) reads a bare -1000
                BELFEM_ERROR( false,
                    "couldn't initialize MUMPS solver: %s ( INFO(1) = %i )",
                    tInfo == -1000 ? "the instance registry had no free slot"
                                   : "the instance creation failed",
                    ( int ) tInfo );
            }

            // the parent's flag is set only now that an instance exists:
            // is_initialized() must never say yes for a wrapper that holds
            // no solver ID
            Wrapper::initialize();

            // mInitialized means that free() owes a Fortran instance a JOB = -2.
            // Set it after Wrapper::initialize() succeeds so an exception leaves both flags false.
            mInitialized = true ;

            // This collective probe runs before factors are allocated. ICNTL(23) bounds
            // the instance's total memory. A later probe would see only the memory left
            // after MUMPS reserved workspace.
            mMeasuredBudgetMB = this->memory_budget_mb();

#endif
        }

//------------------------------------------------------------------------------

        void
        MUMPS::free()
        {
#ifdef BELFEM_MUMPS
            // JOB -2 is what actually releases the factors, so the frozen
            // scope cannot outlive this call. Dropped BEFORE the release, so
            // that a failure inside the teardown cannot leave the scope armed
            // over factors that no longer exist
            this->invalidate_factorization() ;

            if ( mInitialized )
            {
                mumpstools_free_solver( mSolverID, mInfo.data() );

                // check result
                if( mInfo( 0 ) != 0 && mMatrix != nullptr )
                {
                    // INFO(1) < 0 is an error, > 0 is a warning ( see the MUMPS manual ).
                    if( mInfo( 0 ) < 0 && this->rank() == 0 )
                    {
                        std::string tMessage = this->error_message(
                                mInfo.data(),
                                mNumRows,
                                mNumNonZeros );

                        BELFEM_ERROR( false,
                               "MUMPS has thrown the error: %i\n%s",
                                mInfo( 0 ),
                                tMessage.c_str() );
                    }
                    else if( mInfo( 0 ) > 0 )
                    {
                        // Warnings are rank-local, so each rank reports its own.
                        // check_warnings() can abort and mask the failure that caused teardown.
                        // This site stays report-only.
                        Cell< string > tWarnings;
                        this->warning_message( mInfo.data(), tWarnings );

                        for( const string & tWarning : tWarnings )
                        {
                            message( InfoLevel::Minimal,
                                     "MUMPS returned a warning on proc %i ( INFO(1) = %i ): %s",
                                     ( int ) this->rank(),
                                     ( int ) mInfo( 0 ),
                                     tWarning.c_str() );
                        }
                    }
                }

                mInitialized = false ;

                // The first-free scan can reuse this slot. Clear its id so a second free()
                // cannot issue JOB = -2 against another wrapper's instance.
                mSolverID = 0 ;
            }
#endif
            // Keep mMatrix through teardown reporting: only its address is used, the matrix may be gone.
            // Leaving it set would let the next solve reuse an analysis that JOB = -2 destroyed.
            mMatrix = nullptr ;

#ifdef BELFEM_MUMPS
            // Escalation survives later solves on this instance. Reset it even if the instance
            // failed.
            // Without BELFEM_MUMPS, the constructor never sizes mIParameters.
            mIParameters( static_cast< index_t >( mumps::Parameter::MemoryRelaxation )  )
                = gDefaultMemoryRelaxation ;

            // the measured ICNTL(23) cap is per instance for the same
            // reason; a deck-stated one is the deck's and stays
            mIParameters( static_cast< index_t >( mumps::Parameter::MemoryBudget ) )
                = mParams->have_memory_budget() ?
                    ( int_t ) mParams->memory_budget() : 0 ;
#endif

            // the soft-failure latch belongs to the instance being torn down,
            // not to its successor
            this->clear_failure() ;

            // call function from parent, nothing else to be done here
            Wrapper::free();
        }

//------------------------------------------------------------------------------

        bool
        MUMPS::supports_factorization_reuse() const
        {
            return true ;
        }

//------------------------------------------------------------------------------

        void
        MUMPS::freeze_factorization( const SpMatrix & aMatrix )
        {
            // arming without factors is the one mistake that would produce a
            // JOB 3 against nothing. mMatrix is set by a successful master
            // solve and cleared by every failure path, so on the master it is
            // exactly the "we hold valid factors" flag
            BELFEM_ERROR( this->is_initialized(),
                "freeze_factorization(): MUMPS is not initialized - "
                "a factorization must succeed before the frozen scope is armed" );

            mFrozen.mArmed = true ;

            // Only the rank that owns the matrix can describe it. On a worker
            // aMatrix is a local submatrix that the distributed solve never
            // reads ( the shim attaches matrix pointers on the MUMPS master
            // alone ), so recording its shape would describe the wrong object
            // and the later comparison would be meaningless
            if( this->rank() == mMasterRank )
            {
                BELFEM_ERROR( mMatrix == &aMatrix,
                    "freeze_factorization(): the matrix handed in is not the one "
                    "that was factorized - arm the scope immediately after the "
                    "solve that built the factors" );

                mFrozen.mHaveIdentity = true ;
                mFrozen.mSource       = &aMatrix ;
                mFrozen.mNumRows      = aMatrix.n_rows() ;
                mFrozen.mNumCols      = aMatrix.n_cols() ;
                mFrozen.mNumNonZeros  = aMatrix.number_of_nonzeros() ;
                mFrozen.mValues       = aMatrix.data() ;
                mFrozen.mPointers     = aMatrix.pointers() ;
            }
            else
            {
                mFrozen.mHaveIdentity = false ;
            }
        }

//------------------------------------------------------------------------------

        void
        MUMPS::unfreeze_factorization()
        {
            mFrozen = FrozenFactorization() ;
        }

//------------------------------------------------------------------------------

        bool
        MUMPS::factorization_is_frozen() const
        {
            return mFrozen.mArmed ;
        }

//------------------------------------------------------------------------------

        void
        MUMPS::invalidate_factorization()
        {
            // the factors are gone or untrustworthy, so the scope cannot
            // survive even if the caller has not left it yet. Silent: this
            // runs on failure paths that are already reporting
            mFrozen = FrozenFactorization() ;
        }

//------------------------------------------------------------------------------

        bool
        MUMPS::escalate_workspace( int_t & aJob )
        {
            // The MUMPS user guide specifies the same INFOG(1:2) on every rank, so retries are
            // collective.
            //   -9, -8   Real or integer work array too small. Increase ICNTL(14).
            //   -17, -20 MPI send or receive buffer too small. Increase ICNTL(14).
            //   -19      The ICNTL(23) cap cannot be met.
            const int_t tCode = mInfoG( 0 );

            if(    tCode != -9 && tCode != -8 && tCode != -17 && tCode != -20
                && tCode != -19 )
            {
                return false ;
            }

            // a frozen JOB 3 never retries. It also cannot legally raise a
            // -9: workspace exhaustion during the solve phase is -11, and
            // -9 belongs to the factorization -- if it appears here anyway,
            // hand it to the soft-fail arms rather than guessing
            if( aJob != 5 && aJob != 6 )
            {
                return false ;
            }

            const index_t tRelax
                = static_cast< index_t >( mumps::Parameter::MemoryRelaxation ) ;
            const index_t tBudget
                = static_cast< index_t >( mumps::Parameter::MemoryBudget ) ;

            // hang guard: a relaxation below the default cannot come from
            // this class today, but 0 doubled stays 0, the shim's .gt.-0
            // write would never fire, and the ladder would re-enter the
            // collective forever ( audit finding )
            if( mIParameters( tRelax ) < gDefaultMemoryRelaxation )
            {
                return false ;
            }

            // the machine's budget was measured once, in initialize(),
            // before MUMPS held anything; rank-uniform by construction
            const int_t tBudgetMB = mMeasuredBudgetMB ;

            // MUMPS's own estimate of the factorization's working space in
            // MB, from the analysis ( guide sec. 5.12 ): INFOG(16) for
            // full-rank factors, INFOG(36) under BLR ( ICNTL(35) = 1 or 2 ).
            // 0-based here
            const int_t tBlr = mIParameters(
                static_cast< index_t >( mumps::Parameter::CompressionMode ) );
            const int_t tBoundMB = ( tBlr == 1 || tBlr == 2 ) ?
                mInfoG( 35 ) : mInfoG( 15 );

            const mumps::WorkspaceAction tAction = mumps::next_workspace_action(
                    tCode,
                    mIParameters( tRelax ),
                    gMaxMemoryRelaxation,
                    mIParameters( tBudget ),
                    tBudgetMB,
                    tBoundMB );

            // sized for the worst-case decimal widths; the print below
            // clips to the 71-char box field, so the frame cannot be punched
            char tRow[ 128 ];

            switch ( tAction )
            {
                case mumps::WorkspaceAction::Cap :
                {
                    // EVERY rank writes the slot: the shim sets ICNTL(23)
                    // from its local parameter copy, and the value is the
                    // reduced one, so MUMPS reads the same cap everywhere
                    mIParameters( tBudget ) = tBudgetMB ;

                    std::snprintf( tRow, sizeof( tRow ),
                        " MUMPS out of workspace ( %i ): cap ICNTL(23) = %li MB, est. %li MB",
                        ( int ) tCode, ( long ) tBudgetMB, ( long ) tBoundMB );
                    break ;
                }
                case mumps::WorkspaceAction::Ladder :
                {
                    // Keep the higher relaxation for later solves on this instance to avoid
                    // repeating failed factorizations. free() restores the default.
                    mIParameters( tRelax ) *= 2 ;

                    if( mIParameters( tRelax ) > gMaxMemoryRelaxation )
                    {
                        mIParameters( tRelax ) = gMaxMemoryRelaxation ;
                    }

                    std::snprintf( tRow, sizeof( tRow ),
                        " MUMPS out of workspace ( %i ): retrying with ICNTL(14) = %i",
                        ( int ) tCode, ( int ) mIParameters( tRelax ) );
                    break ;
                }
                default :
                {
                    return false ;
                }
            }

            // MUMPS reads ICNTL(14) and ICNTL(23) at factorization, so JOB = 5 reuses the analysis.
            // The shim copies the right-hand side into the solution slot. JOB = 2 would leave it
            // there.
            // If MUMPS rejects JOB = 5 with -3, escalation stops and the failure reaches the
            // caller.
            aJob = 5 ;

            if( this->rank() == 0 )
            {
                // the retry runs INSIDE the caller's log box, so the report
                // is drawn as a box row ( inner width 71, the same field
                // print_soft_fail() writes into ). A bare message here
                // punched a hole through the frame on every escalation
                message( InfoLevel::Minimal, "   │%-71.71s│", tRow );
            }

            return true ;
        }

//------------------------------------------------------------------------------

        int_t
        MUMPS::memory_budget_mb()
        {
            int_t tLocal = 0 ;
#ifdef BELFEM_MUMPS
            const std::size_t tBytes = available_memory();

            int_t tInstances = 0 ;
            mumpstools_num_solvers( tInstances );

            const proc_t tRanksOnNode = gComm.node_size() > 0 ? gComm.node_size() : 1 ;

            if ( tBytes > 0 )
            {
                // MUMPS counts MegaBytes as 10^6 bytes ( guide sec. 5.12 )
                tLocal = ( int_t ) ( gMemoryBudgetSafety * ( double ) tBytes
                                     / ( double ) tRanksOnNode
                                     / ( double ) ( tInstances > 0 ? tInstances : 1 )
                                     / 1.0e6 );

                // a machine that was measured and has nothing left must not
                // round down into "unknown", which would send the retry up
                // the ladder to ask for more ( audit finding ): 1 MB is a
                // known budget that the estimate check turns into give-up
                if ( tLocal < 1 )
                {
                    tLocal = 1 ;
                }
            }
#endif
            // the most constrained rank decides, and a rank that could not
            // measure ( 0 ) pulls everyone to "unknown" -- the ladder --
            // rather than being outvoted into a cap it cannot honour
            int_t tGlobal = 0 ;
            allreduce_min( &tLocal, &tGlobal, 1 );

            return tGlobal ;
        }

//------------------------------------------------------------------------------

        void
        MUMPS::check_rhs( const SpMatrix & aMatrix, const index_t aNumRows ) const
        {
            int tFits = this->rank() != mMasterRank || aNumRows == aMatrix.n_rows() ? 1 : 0 ;
            broadcast( tFits );
            BELFEM_ERROR( tFits == 1, "MUMPS: the number of rows of the right-hand side and of the matrix differ" );
        }

//------------------------------------------------------------------------------

        int_t
        MUMPS::select_job( SpMatrix & aMatrix )
        {
            if( mFrozen.mArmed )
            {
                // The caller must keep matrix values and structure fixed while the factors are
                // frozen.
                // These always-active checks compare identity, shape, and the value and pointer
                // arrays.
                // They cannot detect in-place edits or a reallocation of only the coordinate
                // indices.
                if( mFrozen.mHaveIdentity )
                {
                    BELFEM_ERROR( mFrozen.mSource == &aMatrix,
                        "frozen factorization: solve called with a different matrix "
                        "than the one that was factorized" );

                    BELFEM_ERROR( mFrozen.mNumRows == aMatrix.n_rows()
                               && mFrozen.mNumCols == aMatrix.n_cols()
                               && mFrozen.mNumNonZeros == aMatrix.number_of_nonzeros(),
                        "frozen factorization: the matrix changed shape while frozen "
                        "( was %lu x %lu with %lu nonzeros, is %lu x %lu with %lu )",
                        ( long unsigned int ) mFrozen.mNumRows,
                        ( long unsigned int ) mFrozen.mNumCols,
                        ( long unsigned int ) mFrozen.mNumNonZeros,
                        ( long unsigned int ) aMatrix.n_rows(),
                        ( long unsigned int ) aMatrix.n_cols(),
                        ( long unsigned int ) aMatrix.number_of_nonzeros() );

                    BELFEM_ERROR( mFrozen.mValues == aMatrix.data()
                               && mFrozen.mPointers == aMatrix.pointers(),
                        "frozen factorization: the matrix storage was reallocated "
                        "while frozen" );
                }

                // JOB 3: solve only, against the factors already in the saved
                // DMUMPS_STRUC. They survive any number of JOB 3 calls and are
                // released only by JOB -2
                return 3 ;
            }

            // unfrozen: exactly the policy that was here before, unchanged
            if ( mMatrix != &aMatrix ) // matrix has not been initialized or has changed
            {
                mMatrix = &aMatrix;
                mNumRows = aMatrix.n_rows() ;
                mNumNonZeros = aMatrix.number_of_nonzeros() ;
                return 6 ; // initialize
            }

            return 5 ; // same matrix, just different values
        }

//------------------------------------------------------------------------------

        void
        MUMPS::solve(            SpMatrix & aMatrix,
                           Vector< real > & aLHS,
                           Vector< real > & aRHS )
        {
#ifdef BELFEM_MUMPS

            // This check keeps solver ID 0 out of the Fortran registry in release builds.
            // Returning uniformly relies on the registry staying in lockstep on every rank.
            if( mSolverID <= 0 )
            {
                if( ! this->soft_fail() )
                {
                    BELFEM_ERROR( false,
                        "MUMPS::solve() called without a solver instance ( initialize failed or was never called )" );
                }
                else
                {
                    this->flag_failure() ;
                    return ;
                }
            }

            // make sure that the wrapper has been initialited
            BELFEM_ASSERT( this->is_initialized(),
                "MUMPS has not been initialited" );

            this->check_rhs( aMatrix, aRHS.length() );

            // reset info vectors
            mInfo.fill( 0 );
            mInfoG.fill( 0 );

            if( aLHS.length() != aRHS.length() )
            {
                aLHS.set_size( aRHS.length(), 0.0 );
            }

            int_t tJob = 0 ;

            if( this->rank() == mMasterRank )
            {

                // make sure that all indices have been created
                aMatrix.create_coo_indices() ;

                // make sure that matrix is stored one-based. Restored AFTER
                // the retry ladder below -- restoring between attempts would
                // hand 0-based indices to the retry
                aMatrix.set_indexing_base( SpMatrixIndexingBase::Fortran );

                // shared with the multiple-RHS overload below, so the two
                // cannot drift apart: JOB 3 while the frozen scope is armed,
                // otherwise the unchanged 6-for-new / 5-for-repeat policy
                tJob = this->select_job( aMatrix );

                broadcast( tJob );
            }
            else
            {
                broadcast( tJob );
            }

            // identical on every rank, so set once outside the rank branch
            mIParameters( static_cast< index_t >( mumps::Parameter::SymmetryMode )  )
                =  static_cast< int_t >( mSymmetryMode ) ;

            mIParameters( static_cast< index_t >( mumps::Parameter::SolverID ) ) = mSolverID ;

            // MUMPS raises -9 (-8) when dynamic pivoting outgrows the real (integer) workspace
            // sized from the analysis estimate. The retry uses the machine's budget as ICNTL(23),
            // then raises ICNTL(14). Both controls are read at the start of factorization, so
            // reanalysis is unnecessary (MUMPS User Guide, errors -9 and -8 and Section 2.11).
            // Rank-uniform INFOG lets all ranks leave or re-enter the collective call together.
            while( true )
            {
                mIParameters( static_cast< index_t >( mumps::Parameter::Job ) ) = tJob ;

                if( this->rank() == mMasterRank )
                {
                    // solve the system
                    mumpstools_solve(
                            mIParameters.data(),
                            mRParameters.data(),
                            aMatrix.n_rows(),
                            aMatrix.number_of_nonzeros(),
                            1,
                            aMatrix.rows(),
                            aMatrix.cols(),
                            aMatrix.data(),
                            aLHS.data(),
                            aRHS.data(),
                            mInfo.data(),
                            mInfoG.data(),
                            mRInfoG.data() );
                }
                else
                {
                    // solve the system as slave
                    mumpstools_solve(
                            mIParameters.data(),
                            mRParameters.data(),
                            0,
                            0,
                            1,
                            NULL,
                            NULL,
                            NULL,
                            NULL,
                            NULL,
                            mInfo.data(),
                            mInfoG.data(),
                            mRInfoG.data() );
                }

                if( ! this->escalate_workspace( tJob ) )
                {
                    break ;
                }
            }

            if( this->rank() == mMasterRank )
            {
                // restore C++ indexing for downstream consumers
                aMatrix.set_indexing_base( SpMatrixIndexingBase::Cpp );
            }

            // A positive INFO(1) or INFOG(1) is a warning and MUMPS still returns a solution.
            // The INFOG error code and supplementary value are rank-uniform, so every rank
            // decodes the true failure even when its local INFO reports -1 ("error on rank N").
            if( mInfoG( 0 ) < 0 )
            {
                // Soft failure records and returns uniformly on all ranks because INFOG is
                // rank-uniform.
                // A -9 reaches here after workspace escalation gives up. The next attempt reuses
                // the solver instance with JOB 6.
                if ( this->soft_fail() )
                {
                    this->flag_failure() ;

                    // force a full JOB=6 ( analysis + factorization + solve )
                    // on the next attempt: a failure during analysis leaves
                    // no valid analysis for a JOB=5 reuse
                    mMatrix = nullptr ;

                    // and the factors this failure leaves behind, if any, are
                    // not ones a frozen JOB 3 may solve against
                    this->invalidate_factorization() ;

                    this->print_soft_fail() ;
                    return ;
                }

                std::string tMessage = this->error_message(
                        mInfoG.data(),
                        aMatrix.n_rows(),
                        aMatrix.number_of_nonzeros() );

                BELFEM_ERROR( false,
                       "MUMPS has thrown the error: %i\n%s",
                        mInfoG( 0 ),
                        tMessage.c_str() );
            }
            else if( mInfo( 0 ) > 0 )
            {
                // RANK-LOCAL, unlike the error path above: MUMPS propagates
                // errors ( non-failing ranks see INFO(1) = -1 ), but not
                // warnings, so this must run on every rank. The out-of-range
                // index bit ( +1 ) is escalated to a hard error in there
                this->check_warnings();
            }

#else
            BELFEM_ERROR( false, "We are not linked against MUMPS" );
#endif
        }

//------------------------------------------------------------------------------

        void
        MUMPS::solve(
                SpMatrix & aMatrix,
                Matrix< real > & aLHS,
                Matrix< real > & aRHS )
        {
#ifdef BELFEM_MUMPS

            // same guard as the vector overload: no instance, no Fortran
            // call -- and by the same rule, the silent return is only
            // for a caller that armed soft-fail
            if( mSolverID <= 0 )
            {
                if( ! this->soft_fail() )
                {
                    BELFEM_ERROR( false,
                        "MUMPS::solve() called without a solver instance ( initialize failed or was never called )" );
                }
                else
                {
                    this->flag_failure() ;
                    return ;
                }
            }

            this->check_rhs( aMatrix, aRHS.n_rows() );

            // reset info vectors
            mInfo.fill( 0 );
            mInfoG.fill( 0 );

            // allocate matrix sizes of not set
            if(  aLHS.n_rows() != aRHS.n_rows() || aLHS.n_cols() != aRHS.n_cols() )
            {
                aLHS.set_size( aRHS.n_rows(), aRHS.n_cols(), 0.0 );
            }

            int_t tJob = 0 ;

#ifndef BELFEM_ARMADILLO
            // flattened copies for the Blaze path, hoisted above the retry
            // ladder so a retry does not reallocate or refill them ( the
            // shim re-copies aY into aX on every attempt itself )
            Vector< real > tX;
            Vector< real > tY;
#endif

            if( this->rank() == mMasterRank )
            {
                // make sure that all indices have been created
                aMatrix.create_coo_indices() ;

                // make sure that matrix is stored one-based. Restored AFTER
                // the retry ladder below, as in the vector overload
                aMatrix.set_indexing_base( SpMatrixIndexingBase::Fortran );

                // same selector as the vector overload -- a reuse policy that
                // lived in only one of the two would be a silent inconsistency
                tJob = this->select_job( aMatrix );

                broadcast( tJob );

#ifndef BELFEM_ARMADILLO
                this->mat2vec( aRHS, tY );

                // allocate memory for LHS
                tX.set_size( tY.length() );
#endif
            }
            else
            {
                broadcast( tJob );
            }

            mIParameters( static_cast< index_t >( mumps::Parameter::SolverID ) ) = mSolverID ;

            // same workspace retry as the vector overload -- the policy
            // lives in escalate_workspace() so the two cannot drift apart
            while( true )
            {
                mIParameters( static_cast< index_t >( mumps::Parameter::Job ) ) = tJob ;

                if( this->rank() == mMasterRank )
                {
#ifdef BELFEM_ARMADILLO
                    // solve the system
                    mumpstools_solve(
                            mIParameters.data(),
                            mRParameters.data(),
                            aMatrix.n_rows(),
                            aMatrix.number_of_nonzeros(),
                            aRHS.n_cols(),
                            aMatrix.rows(),
                            aMatrix.cols(),
                            aMatrix.data(),
                            aLHS.data(),
                            aRHS.data(),
                            mInfo.data(),
                            mInfoG.data(),
                            mRInfoG.data() );
#else
                    // solve the system
                    mumpstools_solve(
                            mIParameters.data(),
                            mRParameters.data(),
                            aMatrix.n_rows(),
                            aMatrix.number_of_nonzeros(),
                            aRHS.n_cols(),
                            aMatrix.rows(),
                            aMatrix.cols(),
                            aMatrix.data(),
                            tX.data(),
                            tY.data(),
                            mInfo.data(),
                            mInfoG.data(),
                            mRInfoG.data() );
#endif
                }
                else
                {
                    // solve the system as slave
                    mumpstools_solve(
                            mIParameters.data(),
                            mRParameters.data(),
                            0,
                            0,
                            1,
                            NULL,
                            NULL,
                            NULL,
                            NULL,
                            NULL,
                            mInfo.data(),
                            mInfoG.data(),
                            mRInfoG.data() );
                }

                if( ! this->escalate_workspace( tJob ) )
                {
                    break ;
                }
            }

            if( this->rank() == mMasterRank )
            {
#ifndef BELFEM_ARMADILLO
                // unflatten vector to matrix
                this->vec2mat( tX, aLHS );
#endif
                // restore C++ indexing for downstream consumers
                aMatrix.set_indexing_base( SpMatrixIndexingBase::Cpp );
            }

            // Use rank-uniform INFOG here for the same reason as in the vector overload.
            if( mInfoG( 0 ) < 0 )
            {
                // The same soft-failure contract applies as in the vector overload. All ranks
                // return uniformly, and the next attempt reuses the solver instance with JOB 6.
                if ( this->soft_fail() )
                {
                    this->flag_failure() ;

                    // force a full JOB=6 ( analysis + factorization + solve )
                    // on the next attempt: a failure during analysis leaves
                    // no valid analysis for a JOB=5 reuse
                    mMatrix = nullptr ;

                    // and the factors this failure leaves behind, if any, are
                    // not ones a frozen JOB 3 may solve against
                    this->invalidate_factorization() ;

                    this->print_soft_fail() ;
                    return ;
                }

                std::string tMessage = this->error_message(
                        mInfoG.data(),
                        aMatrix.n_rows(),
                        aMatrix.number_of_nonzeros() );

                BELFEM_ERROR( false,
                       "MUMPS has thrown the error: %i\n%s",
                        mInfoG( 0 ),
                        tMessage.c_str() );
            }
            else if( mInfo( 0 ) > 0 )
            {
                // RANK-LOCAL, unlike the error path above: MUMPS propagates
                // errors ( non-failing ranks see INFO(1) = -1 ), but not
                // warnings, so this must run on every rank. The out-of-range
                // index bit ( +1 ) is escalated to a hard error in there
                this->check_warnings();
            }
#else
            BELFEM_ERROR( false, "We are not linked against MUMPS" );
#endif

        }

//------------------------------------------------------------------------------

        string
        MUMPS::error_message(
                const int_t   * aInfo,
                const int_t   & aN,
                const int_t   & aNNZ )
        {
            // the string containing the error message
            string aMessage;

            switch( aInfo[ 0 ] )
            {
                case 0 :
                {
                    aMessage = "No error.";
                    break;
                }
                case -1 :
                {
                    aMessage = sprint( "An error occurred on processor %i.", aInfo[ 1 ] );
                    break;
                }
                case -2 :
                {
                    aMessage = sprint(
                            "Number of nonzeros NNZ=%i is out of range.",
                            aInfo[ 1 ] );
                    break;
                }
                case -3 :
                {
                    aMessage = "Invalid JOB index passed to MUMPS.";
                    break;
                }
                case -4 :
                {
                    aMessage = sprint(
                            "Error in user-provided permutation array PERM_IN at position %i.",
                            aInfo[ 1 ] );
                    break;
                }
                case -5 :
                {
                    aMessage = sprint(
                            "Problem of real workspace allocation of size %s during analysis.",
                            decode_count( aInfo[ 1 ] ).c_str() );
                    break;
                }
                case -6 :
                {
                    aMessage = sprint( "Matrix is singular in structure %i.", aInfo[ 1 ] );
                    break;
                }
                case -7 :
                {
                    aMessage = sprint(
                            "Problem of integer workspace allocation of size %s.",
                            decode_count( aInfo[ 1 ] ).c_str() );
                    break;
                }
                case -8 :
                {
                    aMessage = "Main internal integer workarray IS too small for factorization.";
                    break;
                }
                case -9 :
                {
                    aMessage = sprint(
                            "Main real/complex workarray S is too small ( missing %s ).",
                            missing_entries( aInfo[ 1 ] ).c_str() );

                    break;
                }
                case -10 :
                {
                    aMessage = "Matrix is singular.";
                    break;
                }
                case -11 :
                {
                    if( aInfo[ 1 ] > 0 )
                    {
                        aMessage = sprint(
                                "Internal real/complex workarray S or LWKUSER is by %i too small for solution.",
                                aInfo[ 1 ] );
                    }
                    else
                    {
                        aMessage =
                                "Internal real/complex workarray S or LWKUSER is too small for solution.";
                    }
                    break;
                }
                case -12 :
                {
                    aMessage = "Internal real/complex workarray S too small for iterative refinement.";
                    break;
                }
                case -13 :
                {
                    aMessage = sprint(
                            "Problem of workspace allocation of size %s.",
                            missing_entries( aInfo[ 1 ] ).c_str() );

                    break;
                }
                case -14 :
                {
                    aMessage = "Internal integer workarray IS too small for solution.";
                    break;
                }
                case -15 :
                {
                    aMessage = "Integer workarray IS too small for iterative refinement and/or error analysis.";
                    break;
                }
                case -16 :
                {
                    aMessage = sprint( "N=%i is out of range.", aInfo[ 1 ] );
                    break;
                }
                case -17 :
                {
                    aMessage = "The internal send buffer that was allocated dynamically by MUMPS on the processor is too small.";
                    break;
                }
                case -18 :
                {
                    aMessage = sprint( "Blocking size for multiple right-hand sides is too large; the suggested maximum is %i.", aInfo[ 1 ] );
                    break;
                }
                case -19 :
                {
                    aMessage = sprint(
                            "Maximum working memory ICNTL(23) is too small for the factorization ( missing %s ).",
                            missing_entries( aInfo[ 1 ] ).c_str() );
                    break;
                }
                case -20 :
                {
                    aMessage = sprint( "The internal reception buffer that was allocated dynamically by MUMPS is too small. Need %i.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -21 :
                {
                    aMessage = "Value of PAR=0 is not allowed because only one processor is available";
                    break;
                }
                case -22 :
                {
                    string tLabel;

                    switch( aInfo[ 1 ] )
                    {
                        case  1 : { tLabel = "IRN or ELTPTR";        break; }
                        case  2 : { tLabel = "JCN or ELTVAR";        break; }
                        case  3 : { tLabel = "PERM_IN";              break; }
                        case  4 : { tLabel = "A or AELT";            break; }
                        case  5 : { tLabel = "ROWSCA";               break; }
                        case  6 : { tLabel = "COLSCA";               break; }
                        case  7 : { tLabel = "RHS";                  break; }
                        case  8 : { tLabel = "LISTVAR_SCHUR";        break; }
                        case  9 : { tLabel = "SCHUR";                break; }
                        case 10 : { tLabel = "RHS_SPARSE";           break; }
                        case 11 : { tLabel = "IRHS_SPARSE";          break; }
                        case 12 : { tLabel = "IRHS_PTR";             break; }
                        case 13 : { tLabel = "ISOL_loc";             break; }
                        case 14 : { tLabel = "SOL_loc";              break; }
                        case 15 : { tLabel = "REDRHS";               break; }
                        case 16 : { tLabel = "IRN_loc, JCN_loc or A_loc"; break; }
                        case 17 : { tLabel = "IRHS_loc";             break; }
                        case 18 : { tLabel = "RHS_loc";              break; }
                        default : { tLabel = "unknown";             break; }
                    }

                    aMessage = sprint( "Pointer array %s is not associated, has insufficient size, or was associated but should not be.",
                                       tLabel.c_str() );

                    break;
                }
                case -23 :
                {
                    aMessage = "MPI was not initialized.";
                    break;
                }
                case -24 :
                {
                    aMessage = sprint( "NELT=%i is out of range.", aInfo[ 1 ] );
                    break;
                }
                case -25 :
                {
                    aMessage = "A problem has occurred in the initialization of the BLACS";
                    break;
                }
                case -26 :
                {
                    aMessage = sprint( "LRHS=%i is out of range.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -27 :
                {
                    aMessage = sprint( "NZ_RHS and IRHS_PTR(NRHS+1)=%i do not match.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -28 :
                {
                    aMessage = sprint( "IRHS_PTR(1)=%i is not equal to 1.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -29 :
                {
                    aMessage = sprint( "LSOL_loc=%i is smaller than %i.",
                                       aInfo[ 1 ],
                                       aInfo[ 22 ] );
                    break;
                }
                case -30 :
                {
                    aMessage = sprint( "SCHUR_LLD=%i is out of range.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -31 :
                {
                    if ( aInfo[ 1 ] > 0 )
                    {
                        aMessage = sprint( "MBLOCK=NBLOCK not fulfilled ( MBLOCK=NBLOCK+%i ).", aInfo[ 1 ] );
                    }
                    else
                    {
                        aMessage = sprint( "MBLOCK=NBLOCK not fulfilled ( MBLOCK=NBLOCK-%i ).", -aInfo[ 1 ] );
                    }
                    break;
                }
                case -32 :
                {
                    aMessage = sprint( "Value NRHS=%i not compatible with user defined setting.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -33 :
                {
                    aMessage = "ICNTL(26) was asked for during solve phase (or during the factorization – see ICNTL(32) ) but the Schur complement was not asked for at the analysis phase (ICNTL(19)).";
                    break;
                }
                case -34 :
                {
                    aMessage = sprint( "LREDRHS=%i is out of range.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -35 :
                {
                    aMessage = "The Schur expansion and reduction phases were called in an invalid order.";
                    break;
                }
                case -36 :
                {
                    aMessage = sprint( "Incompatible values of ICNTL(25)=%i and INFOG(28).",
                                       aInfo[ 1 ] );
                    break;
                }
                case -37 :
                {
                    aMessage = sprint( "Value of ICNTL(25) incompatible with some other parameter. ( INFO(2)=%i)",
                                       aInfo[ 1 ] );
                    break;
                }
                case -38 :
                {
                    aMessage = "Parallel analysis was set but neither PT-SCOTCH or ParMetis were provided.";
                    break;
                }
                case -39 :
                {
                    aMessage = "Incompatible values for ICNTL(28) and ICNTL(5) and/or ICNTL(19) and/or ICNTL(6).";
                    break;
                }
                case -40 :
                {
                    aMessage = "The matrix was indicated to be positive definite but is not";
                    break;
                }
                case -41 :
                {
                    aMessage = "Incompatible value of LWKUSER between factorization and solution phases.";
                    break;
                }
                case -42 :
                {
                    aMessage = sprint( "Forward during factorization was set but the value of NRHS=%i on the host is incorrect",
                                       aInfo[ 1 ] );
                    break;
                }
                case -43 :
                {
                    aMessage = sprint( "Incompatible values of ICNTL(32) and ICNTL(%i).",
                                       aInfo[ 1 ] );
                    break;
                }
                case -44 :
                {
                    aMessage = sprint( "The solve phase (JOB=3) cannot be performed because the factors or part of the factors are not\n"
                                       "available ( ICNTL(31)=%i)", aInfo[ 1 ] );
                    break;
                }
                case -45 :
                {
                    aMessage = sprint( "NRHS=%i must be >0.", aInfo[ 1 ] );
                    break;
                }
                case -46 :
                {
                    aMessage = sprint( "NZ_RHS=%i must be >0.", aInfo[ 1 ] );
                    break;
                }
                case -47 :
                {
                    aMessage = sprint( "Entries of A^(-1) require NRHS=N ( NRHS=%i ).",
                                       aInfo[ 1 ] );
                    break;
                }
                case -48 :
                {
                    aMessage = sprint( "Requested entries of A^(-1) are incompatible with ICNTL(30) and ICNTL(%i).",
                                       aInfo[ 1 ] );
                    break;
                }
                case -49 :
                {
                    aMessage = sprint( "Incorrect value: SIZE_SCHUR=%i", aInfo[ 1 ] );
                    break;
                }
                case -50 :
                {
                    aMessage = "An error occurred while computing the fill-reducing ordering during the analysis phase.";
                    break;
                }
                case -51 :
                {
                    aMessage = sprint( "The linked ordering library cannot handle graphs of size %s ( must be < 2^31-1).",
                                       decode_count( aInfo[ 1 ] ).c_str() );
                    break;
                }
                case -52 :
                {
                    aMessage = "The linked ordering library must have 64-bit default integers";
                    break;
                }
                case -53 :
                {
                    aMessage = "Internal error that could be due to inconsistent input data between two consecutive calls.";
                    break;
                }
                case -54 :
                {
                    aMessage = "BLR compression was requested for the factorization but not for the analysis. Rerun the analysis phase with BLR compression enabled.";
                    break;
                }
                case -55 :
                {
                    if( aInfo[ 1 ] > 0 )
                    {
                        aMessage = sprint( "Distributed right-hand side has a leading dimension LRHS_loc=%i that is too small.",
                                           aInfo[ 1 ] );
                    }
                    else
                    {
                        aMessage = sprint( "Distributed right-hand side has Nloc_RHS=%i nonzero local rows on a non-working host.",
                                           -aInfo[ 1 ] );
                    }
                    break;
                }
                case -56 :
                {
                    aMessage = sprint( "Distributed right-hand side and solution share storage, but LRHS_loc=%i is smaller than LSOL_loc.",
                                       aInfo[ 1 ] );
                    break;
                }
                case -57 :
                {
                    aMessage = sprint( "Error in the user-provided block-format interface ( detail %i ).", aInfo[ 1 ] );
                    break;
                }
                case -58 :
                {
                    aMessage = sprint( "Error in the OpenMP thread setup ( detail %i ).", aInfo[ 1 ] );
                    break;
                }
                case -60 :
                {
                    aMessage = sprint( "Error in the MPI-to-OpenMP feature ( detail %i ).", aInfo[ 1 ] );
                    break;
                }
                case -61 :
                {
                    aMessage = "Error in the MPI-to-OpenMP feature during an affinity-mask operation.";
                    break;
                }
                case -62 :
                {
                    aMessage = "Error in the MPI-to-OpenMP feature during memory allocation.";
                    break;
                }
                case -63 :
                {
                    aMessage = sprint( "The MUMPS configuration file could not be opened ( detail %i ).", aInfo[ 1 ] );
                    break;
                }
                case -64 :
                {
                    aMessage = sprint( "Read error in the MUMPS configuration file at line %i.", aInfo[ 1 ] );
                    break;
                }
                case -65 :
                {
                    aMessage = sprint( "Syntax error in the MUMPS configuration file at line %i.", aInfo[ 1 ] );
                    break;
                }
                case -66 :
                {
                    aMessage = sprint( "A file referenced in the MUMPS configuration file at line %i could not be opened or read.", aInfo[ 1 ] );
                    break;
                }
                case -67 :
                {
                    aMessage = sprint( "Memory allocation failed while reading the MUMPS configuration file at line %i.", aInfo[ 1 ] );
                    break;
                }
                case -69 :
                {
                    aMessage = sprint( "The Fortran INTEGER size does not match MUMPS_INT ( MUMPS_INT is %i bytes ). Rebuild MUMPS with a consistent integer size.", aInfo[ 1 ] );
                    break;
                }
                case -70 :
                {
                    aMessage = "The instance-save file already exists. Delete it or choose a different save path before saving.";
                    break;
                }
                case -71 :
                {
                    aMessage = "Could not create a file needed to save the MUMPS instance.";
                    break;
                }
                case -72 :
                {
                    aMessage = sprint( "Write error while saving the MUMPS instance ( write size %s ).", decode_count( aInfo[ 1 ] ).c_str() );
                    break;
                }
                case -73 :
                {
                    string tLabel;

                    switch( aInfo[ 1 ] )
                    {
                        case 1 : { tLabel = "Fortran version";                       break; }
                        case 2 : { tLabel = "integer size";                          break; }
                        case 3 : { tLabel = "MPI compatibility of the saved instance"; break; }
                        case 4 : { tLabel = "number of MPI processes";               break; }
                        case 5 : { tLabel = "arithmetic";                            break; }
                        case 6 : { tLabel = "symmetry mode SYM";                     break; }
                        case 7 : { tLabel = "host-working mode PAR";                 break; }
                        default : { tLabel = "unknown";                             break; }
                    }

                    aMessage = sprint( "Saved instance is incompatible with the current one ( parameter: %s ).",
                                       tLabel.c_str() );
                    break;
                }
                case -74 :
                {
                    aMessage = sprint( "Could not open the saved-instance file for restore on MPI process %i.", aInfo[ 1 ] );
                    break;
                }
                case -75 :
                {
                    aMessage = sprint( "Read error while restoring the MUMPS instance ( remaining read size %s ).", decode_count( aInfo[ 1 ] ).c_str() );
                    break;
                }
                case -76 :
                {
                    aMessage = sprint( "Could not delete the saved-instance files on MPI process %i.", aInfo[ 1 ] );
                    break;
                }
                case -77 :
                {
                    aMessage = sprint( "The save directory or prefix is invalid ( detail %i ).", aInfo[ 1 ] );
                    break;
                }
                case -78 :
                {
                    aMessage = sprint( "Problem of workspace allocation of size %s during the restore step.", decode_count( aInfo[ 1 ] ).c_str() );
                    break;
                }
                case -79 :
                {
                    aMessage = sprint( "MUMPS could not find a free Fortran file unit ( context %i ).", aInfo[ 1 ] );
                    break;
                }
                case -80 :
                {
                    aMessage = sprint( "The factorization phase was cancelled on user request on MPI process %i.", aInfo[ 1 ] );
                    break;
                }
                case -81 :
                {
                    aMessage = sprint( "The solution phase was cancelled on user request on MPI process %i.", aInfo[ 1 ] );
                    break;
                }
                case -88 :
                {
                    aMessage = sprint( "SCOTCH ordering failed ( SCOTCH error code %i ).", aInfo[ 1 ] );
                    break;
                }
                case -89 :
                {
                    aMessage = sprint( "SCOTCH k-way partitioning failed ( SCOTCH error code %i ). Consider making METIS available to MUMPS.", aInfo[ 1 ] );
                    break;
                }
                case -90 :
                {
                    aMessage = "Error in the out-of-core management. See the MUMPS error output for more information.";
                    break;
                }
                case -800 :
                {
                    aMessage = sprint( "Temporary error specific to this MUMPS release ( detail %i ).", aInfo[ 1 ] );
                    break;
                }
                default :
                {
                    aMessage = sprint( "Unknown MUMPS error ( INFO(1)=%i ).", aInfo[ 0 ] );
                    break;
                }

            }

            return aMessage;
        }
//------------------------------------------------------------------------------

        void
        MUMPS::warning_message(
                const int_t    * aInfo,
                Cell< string > & aWarnings )
        {
            // MUMPS encodes warnings as a sum of bit flags in INFO(1) ( e.g.
            // INFO(1)=6 combines warnings +2 and +4 ), so decode each bit
            // independently and append one line per active warning.
            const int_t tFlags = aInfo[ 0 ];

            // Only warnings +1 and +16 carry a detail in INFO(2), and INFO(2) then
            // belongs to whichever of them was raised last. If both are set we cannot
            // attribute it, so the count is suppressed for those two lines.
            const bool tDetailIsAmbiguous = ( tFlags & 1 ) && ( tFlags & 16 );

            if( tFlags & 1 )
            {
                if( tDetailIsAmbiguous )
                {
                    aWarnings.push(
                            "Indices in IRN or JCN were out of range and were ignored." );
                }
                else
                {
                    aWarnings.push( sprint(
                            "Indices in IRN or JCN were out of range and ignored ( %i faulty entries ).",
                            aInfo[ 1 ] ) );
                }
            }
            if( tFlags & 2 )
            {
                aWarnings.push(
                        "During error analysis the max-norm of the computed solution is close to zero." );
            }
            if( tFlags & 4 )
            {
                aWarnings.push(
                        "Not enough memory to compact the internal workarray at the end of the factorization." );
            }
            if( tFlags & 8 )
            {
                aWarnings.push(
                        "Iterative refinement did not converge within the allowed number of steps." );
            }
            if( tFlags & 16 )
            {
                if( tDetailIsAmbiguous )
                {
                    aWarnings.push(
                            "Rank-revealing: inertia and/or determinant may be inconsistent with the detected singularities." );
                }
                else
                {
                    aWarnings.push( sprint(
                            "Rank-revealing: inertia and/or determinant may be inconsistent with the detected singularities ( deficiency %i ).",
                            aInfo[ 1 ] ) );
                }
            }

            // unknown bits are reported even alongside known ones
            const int_t tUnknown = tFlags & ~static_cast< int_t >( 31 );
            if( tUnknown != 0 )
            {
                aWarnings.push( sprint( "Unknown MUMPS warning bits %i ( INFO(1)=%i ).",
                                        ( int ) tUnknown, ( int ) tFlags ) );
            }
        }

//------------------------------------------------------------------------------

        void
        MUMPS::print_soft_fail()
        {
            if ( this->rank() != 0 ) return ;

            // For solve errors, rank-uniform INFOG preserves the true code on rank 0.
            // The buffer fits the worst-case decimal widths. The print clips the reason
            // to 53 characters in the controller's 71-column box.
            char tReason[ 96 ];
            const int tCode = ( int ) mInfoG( 0 );

            // the workspace arms: reaching them means escalate_workspace()
            // gave up, so the relaxation and the cap printed here are what
            // was in force. The numbers behind the decision go on a second
            // row below, which the 53-char reason field cannot hold
            const bool tWorkspace = tCode == -9 || tCode == -8 || tCode == -19
                                 || tCode == -17 || tCode == -20 ;
            const int_t tRelax = mIParameters(
                static_cast< index_t >( mumps::Parameter::MemoryRelaxation ) );
            const int_t tCap = mIParameters(
                static_cast< index_t >( mumps::Parameter::MemoryBudget ) );

            if ( tCode == -9 || tCode == -8 )
            {
                // three ways to arrive here, and the reason must name the
                // right one ( audit finding: the old text said "exhausted"
                // when the ladder had never been tried )
                const char * tWhat = tCode == -9 ?
                    "out of workspace" : "out of integer workspace" ;

                if ( tCap == 0 && mMeasuredBudgetMB > 0 )
                {
                    // the machine's budget was below MUMPS's estimate: no
                    // cap was set and no rung was climbed
                    std::snprintf( tReason, sizeof( tReason ),
                        "%s, budget %li MB below the estimate",
                        tWhat, ( long ) mMeasuredBudgetMB );
                }
                else if ( tRelax >= gMaxMemoryRelaxation )
                {
                    std::snprintf( tReason, sizeof( tReason ),
                        "%s ( ICNTL(14) = %i exhausted )",
                        tWhat, ( int ) tRelax );
                }
                else
                {
                    std::snprintf( tReason, sizeof( tReason ),
                        "%s ( ICNTL(14) = %i )",
                        tWhat, ( int ) tRelax );
                }
            }
            else if ( tCode == -19 )
            {
                std::snprintf( tReason, sizeof( tReason ),
                    "memory cap ICNTL(23) = %li MB cannot be met",
                    ( long ) tCap );
            }
            else if ( tCode == -17 || tCode == -20 )
            {
                std::snprintf( tReason, sizeof( tReason ),
                    "MPI %s buffer too small ( ICNTL(14) = %i%s )",
                    tCode == -17 ? "send" : "reception", ( int ) tRelax,
                    tRelax >= gMaxMemoryRelaxation ? " exhausted" : "" );
            }
            else if ( tCode == -1 )
            {
                std::snprintf( tReason, sizeof( tReason ),
                    "error on rank %i", ( int ) mInfoG( 1 ) );
            }
            else if ( tCode == -1000 )
            {
                // mumpstools shim code, not a MUMPS INFO value: the instance
                // registry had no free slot for the create
                std::snprintf( tReason, sizeof( tReason ),
                    "solver registry exhausted, no instance created" );
            }
            else
            {
                std::snprintf( tReason, sizeof( tReason ),
                    "error code %i", tCode );
            }

            message( InfoLevel::Minimal,
                "   │ MUMPS soft fail: %-53.53s│", tReason );

            if ( tWorkspace )
            {
                // estimate: INFOG(16), or INFOG(36) under BLR ( 0-based
                // here ); cap: 0 means MUMPS sized from the estimate alone
                const int_t tBlr = mIParameters(
                    static_cast< index_t >( mumps::Parameter::CompressionMode ) );
                const int_t tEstimate = ( tBlr == 1 || tBlr == 2 ) ?
                    mInfoG( 35 ) : mInfoG( 15 );

                char tRow[ 128 ];
                std::snprintf( tRow, sizeof( tRow ),
                    " estimate %li MB, cap %li MB, short by %s",
                    ( long ) tEstimate, ( long ) tCap,
                    missing_entries( mInfoG( 1 ) ).c_str() );

                message( InfoLevel::Minimal, "   │%-71.71s│", tRow );
            }

            // The controller cuts the timestep after a timestepping solve fails. A failed creation
            // in the conditioning diagnostic records SolverFailed and lets the step continue.
            message( InfoLevel::Minimal,
                "   │%-71s│",
                tCode == -1000
                    ? " no instance was created - the caller decides how to proceed"
                    : " handing the step back to the controller ( timestep will be cut )" );
        }

//------------------------------------------------------------------------------

        void
        MUMPS::check_warnings()
        {
            // INFO(1) bit 1 means MUMPS dropped out-of-range entries. Fixed degrees of freedom
            // belong in mDirichletMatrix (free by fixed), so dropped entries are an indexing
            // defect.
            // MUMPS sums warning flags. Bit 8 alone is expected on ill-conditioned superconducting
            // systems.
            // The matrix is centralized on the host (ICNTL(18) = 0), where bit 1 must abort even in
            // release builds. That rank cannot return into another collective with factors for the
            // wrong matrix.
            if( mInfo( 0 ) & 1 )
            {
                // INFO(2) carries the faulty-entry count, but +16 writes INFO(2)
                // as well and the value then belongs to whichever of the two was
                // raised last. If both bits are set the count cannot be
                // attributed, so it is suppressed ( same rule as warning_message )
                const string tDetail = ( mInfo( 0 ) & 16 ) ?
                        string( "" ) :
                        sprint( " ( %i faulty entries )", ( int ) mInfo( 1 ) );

                BELFEM_ERROR( false,
                        "MUMPS ignored out-of-range IRN or JCN entries%s on proc %i ( INFO(1) = %i ):\n"
                        "the factorization is not of the matrix that was assembled.\n"
                        "This is an indexing defect in the assembly, not a numerical condition.",
                        tDetail.c_str(),
                        ( int ) this->rank(),
                        ( int ) mInfo( 0 ) );
            }

            // the surviving warnings are RANK-LOCAL: unlike errors, MUMPS does
            // not propagate them, so reading INFO on rank 0 alone loses every
            // warning raised only on a worker. Each rank reports its own, tagged
            // with the proc it happened on
            Cell< string > tWarnings;
            this->warning_message( mInfo.data(), tWarnings );

            for( const string & tWarning : tWarnings )
            {
                message( InfoLevel::Minimal,
                         "MUMPS returned a warning on proc %i ( INFO(1) = %i ): %s",
                         ( int ) this->rank(),
                         ( int ) mInfo( 0 ),
                         tWarning.c_str() );
            }
        }

//------------------------------------------------------------------------------

        void
        MUMPS::set_reordering(
                const MumpsSerialReodrdering   aSerial,
                const MumpsParallelReodrdering aParallel
        )
        {
            mIParameters( static_cast< index_t > ( mumps::Parameter::SerialReordering ) )
                = static_cast< int_t >( aSerial );
            mIParameters( static_cast< index_t > ( mumps::Parameter::ParallelReordering ) )
                = static_cast< int_t >( aParallel );
        }

//------------------------------------------------------------------------------

        void
        MUMPS::set_block_low_ranking(
                const MumpsBlockLowRanking aBLK,
                const real            aEpsilon
        )
        {
            mIParameters( static_cast< index_t >( mumps::Parameter::CompressionMode) )
                = static_cast< int_t > ( aBLK );
            mRParameters( 0 ) = aEpsilon ;
        }
//------------------------------------------------------------------------------

        void
        MUMPS::set_error_analysis(
                const MumpsErrorAnalysis aSetting )
        {
            mIParameters( static_cast< index_t >( mumps::Parameter::ErrorAnalysis ) )
                = static_cast< int_t >( aSetting );
        }

//------------------------------------------------------------------------------

        real
        MUMPS::get_determinant() const
        {
            return mIParameters( static_cast< index_t >( mumps::Parameter::ComputeDeterminant )) == 0 ?
                   BELFEM_SIGNALING_NAN :
                   mRInfoG( 11 ) ;
        }

//------------------------------------------------------------------------------

        real
        MUMPS::get_cond1() const
        {
            return mIParameters( static_cast< index_t >( mumps::Parameter::ErrorAnalysis ) ) == 1 ?
                   mRInfoG( 9 )  :
                   BELFEM_SIGNALING_NAN ;
        }

//------------------------------------------------------------------------------

        real
        MUMPS::get_cond2() const
        {
            return mIParameters( static_cast< index_t >( mumps::Parameter::ErrorAnalysis ) ) == 1 ?
                   mRInfoG( 10 )  :
                   BELFEM_SIGNALING_NAN ;
        }

//------------------------------------------------------------------------------

        real
        MUMPS::get_forward_error() const
        {
            // RINFOG( 9 ), zero based. Only filled by the FULL error analysis
            // ( ICNTL( 11 ) = 1 ) -- the cheaper setting stops at the backward
            // errors and leaves this one untouched
            return mIParameters( static_cast< index_t >( mumps::Parameter::ErrorAnalysis ) ) == 1 ?
                   mRInfoG( 8 )  :
                   BELFEM_SIGNALING_NAN ;
        }

//------------------------------------------------------------------------------

        real
        MUMPS::get_backward_error() const
        {
            // RINFOG(7) and RINFOG(8) are omega1 and omega2, the Arioli, Demmel and Duff
            // componentwise backward error split by row. The denominator (|A||x| + |b|)_i
            // is padded by ||A_i||_inf * ||x||_inf for rows below the threshold (omega2).
            if( mIParameters( static_cast< index_t >( mumps::Parameter::ErrorAnalysis ) ) != 1 )
            {
                return BELFEM_SIGNALING_NAN ;
            }

            return mRInfoG( 6 ) + mRInfoG( 7 ) ;
        }

//------------------------------------------------------------------------------

        real
        MUMPS::get_omega2() const
        {
            // RINFOG(8) is omega2 in ERX = omega1 * COND1 + omega2 * COND2.
            // If omega2 == 0, COND2 contributes zero even when MUMPS estimated it.
            // COND2 starts at 1.0, which can also be a genuine estimate
            // (dsol_aux.F:891-900,959-964).
            return mIParameters( static_cast< index_t >( mumps::Parameter::ErrorAnalysis ) ) == 1 ?
                   mRInfoG( 7 )  :
                   BELFEM_SIGNALING_NAN ;
        }

//------------------------------------------------------------------------------
    }
}

//------------------------------------------------------------------------------

namespace mumps
{
    WorkspaceAction
    next_workspace_action(
            const belfem::int_t aInfoG1,
            const belfem::int_t aRelax,
            const belfem::int_t aRelaxCeiling,
            const belfem::int_t aBudgetSlot,
            const belfem::int_t aBudgetMB,
            const belfem::int_t aBoundMB )
    {
        // only the factorization's workspace codes are retryable here; -19
        // is the cap itself refusing, and no larger ICNTL(14) fixes that
        if ( aInfoG1 != -9 && aInfoG1 != -8 && aInfoG1 != -17 && aInfoG1 != -20 )
        {
            return WorkspaceAction::GiveUp ;
        }

        // the MPI buffers are sized from ICNTL(14) alone -- first, before
        // the workarrays, once a cap is in place ( guide, ICNTL(23) ) -- so
        // a cap cannot widen them and the rung is the only remedy
        if ( aInfoG1 == -17 || aInfoG1 == -20 )
        {
            return aRelax < aRelaxCeiling ?
                WorkspaceAction::Ladder : WorkspaceAction::GiveUp ;
        }

        // the cap comes first, once: with the slot empty and the machine
        // measured, hand MUMPS everything it may have -- unless MUMPS's own
        // estimate already exceeds it, in which case a ladder rung would
        // only ask for more than the machine holds
        if ( aBudgetSlot == 0 && aBudgetMB > 0 )
        {
            return aBudgetMB >= aBoundMB ?
                WorkspaceAction::Cap : WorkspaceAction::GiveUp ;
        }

        // the ladder behind the cap ( or instead of it when the budget is
        // unknown ): the guide keeps asking for a larger ICNTL(14) on a
        // residual -9 / -8 even with ICNTL(23) set
        return aRelax < aRelaxCeiling ?
            WorkspaceAction::Ladder : WorkspaceAction::GiveUp ;
    }
}
