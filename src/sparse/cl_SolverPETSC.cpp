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

#ifdef BELFEM_PETSC
#include <algorithm>   // for create_indices
#endif
#include "commtools.hpp"
#include "cl_Logger.hpp"

#include "petsctools.hpp"
#include "cl_SolverPETSC.hpp"
#include "st_SolverPetscData.hpp"

namespace belfem
{
    namespace solver
    {
//------------------------------------------------------------------------------

        PETSC::PETSC( const SolverParameters * aParams ) :
                Wrapper( "PETSC    ", true ),
                mParams( aParams )
        {
#ifdef BELFEM_PETSC

            mPreconditioner = mParams->preconditioner() ;
            mKrylovMethod   = mParams->krylov_method() ;
            mEpsilon        = mParams->relative_tolerance() ;

            // use world as default communicator
            mData.mComm = PETSC_COMM_WORLD ;
#endif
        }

//------------------------------------------------------------------------------

        PETSC::~PETSC()
        {
            this->free();
        }

//------------------------------------------------------------------------------

        void
        PETSC::set(
                const Preconditioner aPreconditioner,
                const KrylovMethod   aKrylovMethod,
                const real           aEpsilon )
        {
            mPreconditioner = aPreconditioner ;
            mKrylovMethod   = aKrylovMethod ;
            mEpsilon        = aEpsilon ;
        }

//------------------------------------------------------------------------------

        void
        PETSC::solve(
                SpMatrix      & aMatrix,
                Vector <real> & aLHS,
                Vector <real> & aRHS )
        {
#ifdef BELFEM_PETSC

            // right-hand side, left-hand side, rows, columns, CSR or not, expected size
            Vector< index_t > tInput( 6 );
            if( gComm.rank() == 0 )
            {
                // enforce zero based indexing on matrix
                aMatrix.set_indexing_base( SpMatrixIndexingBase::Cpp );

                tInput( 0 ) = aRHS.length() ;
                tInput( 1 ) = aLHS.length() ;
                tInput( 2 ) = aMatrix.n_rows() ;
                tInput( 3 ) = aMatrix.n_cols() ;
                tInput( 4 ) = aMatrix.type() == SpMatrixType::CSR ? 1 : 0 ;

                // the first solve fixes the size until free()
                tInput( 5 ) = ! this->is_initialized() ? aMatrix.n_rows() :
                    ( mDistMatrix == nullptr ? mData.mVectorIndices.length() : mDistMatrix->size() );
            }

            // every rank judges the input of rank 0, so that all refuse together
            broadcast( tInput );

            BELFEM_ERROR( tInput( 4 ) == 1, "PETSc needs a matrix of type CSR" );

            const index_t tN = tInput( 5 );
            BELFEM_ERROR( tInput( 2 ) == tN && tInput( 3 ) == tN && tInput( 0 ) == tN,
                "PETSc solver expects %lu rows, but the matrix is %lu x %lu and the right-hand side has length %lu",
                ( long unsigned int ) tN,
                ( long unsigned int ) tInput( 2 ),
                ( long unsigned int ) tInput( 3 ),
                ( long unsigned int ) tInput( 0 ) );

            index_t tRhsLength = tInput( 0 );

            // an initial guess is available when the LHS has the RHS length
            bool tHaveLHS = tInput( 0 ) == tInput( 1 );

            // no LHS of matching length: allocate it ( it then cannot serve as initial guess )
            if( ! tHaveLHS )
            {
                aLHS.set_size( tRhsLength, 0.0 );
            }

            // on non-master, also allocate RHS
            if( tRhsLength != aRHS.length() )
            {
                aRHS.set_size( tRhsLength );
            }

            if( ! this->is_initialized() )
            {
                this->initialize( aMatrix );
            }

            // set solver options (must be done AFTER initialization)
            this->set_preconditioner( mPreconditioner );
            this->set_krylovmethod( mKrylovMethod );
            this->set_matrix_ordering( mParams->reordering_method() );

            if( mParams->use_initial_guess() && tHaveLHS )
            {
                this->set_initial_guess_flag( true );
            }
            else
            {
                this->set_initial_guess_flag( false );
            }

            if( this->comm_size() > 1 ) // parallel mode
            {
                mDistMatrix->distribute_values( &aMatrix );

                petsctools_update_matrix( mDistMatrix, mData.mMat );

                if( tHaveLHS )
                {
                    mDistMatrix->distribute_lhs( aLHS );

                    // set local portion of LHS vector
                    petsctools_set_local_vector(
                        mDistMatrix->lhs_vector(),
                        mData.mLHS );
                }
                else
                {
                    // Zero the LHS vector explicitly when no initial guess
                    VecZeroEntries( mData.mLHS );
                }
                mDistMatrix->distribute_rhs( aRHS );

                // set local portion of RHS vector
                petsctools_set_local_vector(
                    mDistMatrix->rhs_vector(),
                    mData.mRHS );
            }
            else  // sequential mode
            {
                this->relink_matrix( aMatrix );

                // use LHS as initial guess
                if( tHaveLHS )
                {
                    petsctools_set_vector( aLHS, mData.mVectorIndices, mData.mLHS );
                }

                petsctools_set_vector( aRHS, mData.mVectorIndices, mData.mRHS );
            }

             // solve the system
            PetscErrorCode tStatus = KSPSolve( mData.mKSP, mData.mRHS, mData.mLHS );

            proc_t tBadProc = 0 ;

            if ( this->rank() > 0 )
            {
                send( tStatus );
                broadcast( tBadProc );
            }
            else
            {
                Vector< PetscErrorCode > tErrors( this->comm_size() );
                collect( tErrors, tStatus );

                for ( proc_t p=0 ; p<this->comm_size() ; ++p )
                {
                    if ( tErrors( p ) != 0 )
                    {
                        tStatus = tErrors( p ) ;
                        tBadProc = p ;
                        break ;
                    }
                }
                broadcast( tBadProc );
            }

            if ( this->rank() == tBadProc )
            {
                BELFEM_ERROR( tStatus == 0,
                           "PETSC has thrown the error %i in function KSPSolve()\n%s",
                            tStatus,
                            petsctools_error_message( tStatus ).c_str() );
            }

            // Krylov convergence is reported through the converged reason. Initialize it in case
            // KSPGetConvergedReason fails, and include that call's status in the collective failure
            // decision so peers cannot be left in a collective.
            KSPConvergedReason tReason = KSP_CONVERGED_ITERATING ;
            PetscErrorCode tReasonStatus =
                KSPGetConvergedReason( mData.mKSP, & tReason );

            PetscInt tNumIterations = 0 ;
            KSPGetIterationNumber( mData.mKSP, & tNumIterations );

            // The controller cuts the timestep, reassembles, and retries these divergence reasons.
            // KSP_DIVERGED_NULL is a GMRES Hessenberg breakdown. Every solve updates the matrix, so
            // the retry rebuilds the preconditioner.
            const bool tSoftReason =
                   ( tReason == KSP_DIVERGED_ITS )
                || ( tReason == KSP_DIVERGED_DTOL )
                || ( tReason == KSP_DIVERGED_NULL )
                || ( tReason == KSP_DIVERGED_BREAKDOWN )
                || ( tReason == KSP_DIVERGED_BREAKDOWN_BICG ) ;

            // Reduce both flags so a failure on any rank stops all ranks before KSPView,
            // collect_lhs, or the barrier. A hard failure on any rank is hard everywhere.
            // In test or debug runs, throwing on one rank can leave its peers in a collective.
            int tVerdict[ 2 ] ;
            tVerdict[ 0 ] = ( tReason < 0 || tReasonStatus != 0 ) ? 1 : 0 ;
            tVerdict[ 1 ] = ( tReasonStatus != 0
                || ( tReason < 0 && ! tSoftReason ) ) ? 1 : 0 ;
            if ( this->comm_size() > 1 )
            {
                int tVerdictGlobal[ 2 ] = { 0, 0 } ;
                allreduce( tVerdict, tVerdictGlobal, 2 );
                tVerdict[ 0 ] = tVerdictGlobal[ 0 ] ;
                tVerdict[ 1 ] = tVerdictGlobal[ 1 ] ;
            }

            if ( tVerdict[ 0 ] != 0 )
            {
                if ( this->soft_fail() && tVerdict[ 1 ] == 0 )
                {
                    this->flag_failure() ;

                    if ( this->rank() == 0 )
                    {
                        // Write directly to cout inside the controller's iteration box, matching
                        // Controller::print_line_magnetic(). message() would prepend its own
                        // decoration.
                        string tText = sprint(
                            "PETSc solve failed softly ( %s after %i iterations )",
                            tReason < 0 ?
                                KSPConvergedReasons[ tReason ] :
                                "divergence on a peer rank",
                            ( int ) tNumIterations );

                        // truncate rather than break the frame if a future
                        // reason string is longer than the box
                        if ( tText.size() > 69 )
                        {
                            tText = tText.substr( 0, 69 );
                        }

                        std::cout << "   │ " << tText
                                  << std::string( 69 - tText.size(), ' ' )
                                  << " │" << std::endl ;
                    }

                    // uniform return: the verdict is Allreduced, so every rank
                    // takes this branch and the skipped collectives below
                    // are skipped everywhere. The caller's field distribute
                    // still runs on every rank — the SolverData master
                    // checks failed() before consuming the solution
                    return ;
                }

                BELFEM_ERROR( false,
                    "PETSc KSPSolve did not converge ( %s after %i iterations%s )",
                    tReason < 0 ?
                        KSPConvergedReasons[ tReason ] :
                        "hard divergence on a peer rank",
                    ( int ) tNumIterations,
                    tReasonStatus != 0 ?
                        ", and KSPGetConvergedReason itself failed" : "" );
            }

            if ( this->rank() == 0 )
            {
                // This fires once per linear solve, so Detailed would drown the timestep boxes.
                // message() prints on every rank, so gate it on the master.
                message( InfoLevel::Verbose,
                    "    PETSc: %s after %i iterations",
                    KSPConvergedReasons[ tReason ],
                    ( int ) tNumIterations );
            }

            if( gLog.info_level() >= 5 )
            {
                KSPView( mData.mKSP, PETSC_VIEWER_STDOUT_WORLD );
            }

            // recover the solution vector
            if( this->comm_size() > 1 ) // parallel mode
            {
                // extract local portion of the solution vector
                petsctools_get_local_vector( mData.mLHS, mDistMatrix->lhs_vector() );

                mDistMatrix->collect_lhs( aLHS );

#if !defined( NDEBUG ) || defined( DEBUG )
                // Diagnostic: Check for NaN in collected solution
                if( gComm.rank() == 0 )
                {
                    for( index_t i = 0; i < aLHS.length(); ++i )
                    {
                        if( std::isnan( aLHS(i) ) || std::isinf( aLHS(i) ) )
                        {
                            fprintf( stderr, "ERROR: NaN or Inf detected in collected LHS at index %lu (value = %e)\n",
                                   (unsigned long)i, aLHS(i) );
                            fprintf( stderr, "       This occurred after PETSc solve in parallel mode.\n" );
                            BELFEM_ERROR( false, "NaN detected in PETSc solution after collection" );
                        }
                    }
                }
#endif
            }
            else
            {
                petsctools_get_vector( mData.mLHS, mData.mVectorIndices, aLHS );
            }
            comm_barrier() ;
#endif
        }

//------------------------------------------------------------------------------

        void
        PETSC::initialize(
                SpMatrix           & aMatrix,
                const SymmetryMode   aSymmetryMode,
                const int_t          aNumRhsColumns )
        {
#ifdef BELFEM_PETSC
            this->begin_initialize();
            this->release();

            this->check_input( aMatrix, aNumRhsColumns );

            BELFEM_ERROR( mParams->distributed_matrix_type() == DistributedMatrixType::AIJ || gComm.size() < 2,
                          "Need AIJ as matrix type for PETSc %s",
                          to_string( mParams->distributed_matrix_type() ).c_str()
                          );

            if ( this->comm_size() > 1 )
            {
                mDistMatrix = new sparse::PETScAIJ( mParams, &aMatrix );

                // CRITICAL: distribute values BEFORE creating PETSc matrix!
                // The DistMatrixAIJ constructor only sets up structure with zero values.
                // We must fill in actual values before PETSc copies them.
                mDistMatrix->distribute_values( &aMatrix );

                petsctools_create_matrix( mDistMatrix, mData.mMat );

                // get local vector size and global offset
                PetscInt tLocalLength = mDistMatrix->n_rows();
                PetscInt tGlobalOffset = mDistMatrix->dist()[ gComm.rank() ];

                // get global size from distributed matrix (aMatrix is only valid on rank 0!)
                PetscInt tGlobalSize = mDistMatrix->size();

                // create vector indices for parallel mode (global indices)
                this->create_indices( tLocalLength, tGlobalOffset );

                petsctools_allocate_vector(
                    mData.mComm,
                    mData.mLHS,
                    tGlobalSize,
                    tLocalLength );

                petsctools_allocate_vector(
                    mData.mComm,
                    mData.mRHS,
                    tGlobalSize,
                    tLocalLength );
            }
            else
            {
                // get size of matrix
                PetscInt tN = aMatrix.n_rows() ;

                this->create_indices( tN );

                petsctools_allocate_vector( mData.mComm, mData.mRHS, tN );

                petsctools_allocate_vector( mData.mComm, mData.mLHS, tN );

                this->link_matrix( aMatrix );
            }

            // create the preconditioner context and the Krylov subspace solver
            this->create_pc_and_ksp() ;

            Wrapper::initialize();
#endif
        }

//------------------------------------------------------------------------------

        void
        PETSC::free()
        {
            this->release();
            Wrapper::free();
        }

//------------------------------------------------------------------------------

        void
        PETSC::release()
        {
#ifdef BELFEM_PETSC
            // no PETSc call without a handle: the destructor can run after PetscFinalize()
            if( mData.mKSP != nullptr )
            {
                KSPDestroy( & mData.mKSP );
                mData.mKSP = nullptr ;
            }
            mData.mPC = nullptr ;

            if( mData.mMat != nullptr )
            {
                MatDestroy( & mData.mMat );
                mData.mMat = nullptr ;
            }
            if( mData.mLHS != nullptr )
            {
                VecDestroy( & mData.mLHS );
                mData.mLHS = nullptr ;
            }
            if( mData.mRHS != nullptr )
            {
                VecDestroy( & mData.mRHS );
                mData.mRHS = nullptr ;
            }

            // last: the PETSc matrix borrows its arrays
            delete mDistMatrix ;
            mDistMatrix = nullptr ;
#endif
        }

//------------------------------------------------------------------------------

        void
        PETSC::create_indices( const PetscInt & aLength, const PetscInt aOffset )
        {
#ifdef BELFEM_PETSC
            mData.mVectorIndices.set_size( aLength );

            std::generate(
                    mData.mVectorIndices.begin(),
                    mData.mVectorIndices.end(),
                    [ n=aOffset-1 ]() mutable { n++; return n; }
                    );
#endif
        }

//------------------------------------------------------------------------------

        void
        PETSC::create_pc_and_ksp()
        {
#ifdef BELFEM_PETSC
            // create the solver
            PetscErrorCode tStatus = KSPCreate( mData.mComm, & mData.mKSP );
            BELFEM_ERROR( tStatus == 0,
                "KSPCreate failed with error %i", ( int ) tStatus );

            tStatus = KSPSetOperators( mData.mKSP, mData.mMat, mData.mMat );
            BELFEM_ERROR( tStatus == 0,
                "KSPSetOperators failed with error %i", ( int ) tStatus );

            tStatus = KSPGetPC( mData.mKSP, & mData.mPC );
            BELFEM_ERROR( tStatus == 0,
                "KSPGetPC failed with error %i", ( int ) tStatus );

            // PETSc's default iteration budget is 10000. A max_it of 0 allows zero iterations.
            // KSPSetFromOptions lets -ksp_max_it override the deck value. The default absolute
            // tolerance (1e-50) is already far below any floor.
            tStatus = KSPSetTolerances(
                    mData.mKSP,
                    mEpsilon,
                    mParams->have_absolute_tolerance() ?
                        ( PetscReal ) mParams->absolute_tolerance() :
                        PETSC_DEFAULT,
                    PETSC_DEFAULT,
                    mParams->max_iterations() > 0 ?
                        ( PetscInt ) mParams->max_iterations() :
                        PETSC_DEFAULT );
            BELFEM_ERROR( tStatus == 0,
                "KSPSetTolerances failed with error %i", ( int ) tStatus );

            tStatus = KSPSetFromOptions( mData.mKSP );
            BELFEM_ERROR( tStatus == 0,
                "KSPSetFromOptions failed with error %i", ( int ) tStatus );
#endif
        }

//------------------------------------------------------------------------------

        void
        PETSC::link_matrix( SpMatrix & aMatrix )
        {
#ifdef BELFEM_PETSC
            aMatrix.set_indexing_base( SpMatrixIndexingBase::Cpp );

            BELFEM_ERROR( this->comm_size() < 2, "PETSC::link_matrix() must not be called in parallel mode");

            PetscErrorCode tStatus = MatCreateSeqAIJWithArrays(
                    mData.mComm,
                    aMatrix.n_rows(),
                    aMatrix.n_cols(),
                    aMatrix.pointers(),
                    aMatrix.indices(),
                    aMatrix.data(),
                    & mData.mMat );

            BELFEM_ERROR( tStatus == 0,
                    "PETSc returned error %i from MatCreateSeqAIJWithArrays(): %s",
                    ( int ) tStatus,
                    petsctools_error_message( tStatus ).c_str() );
#endif
        }

//------------------------------------------------------------------------------

        void
        PETSC::relink_matrix( SpMatrix & aMatrix )
        {
#ifdef BELFEM_PETSC
            // Relinked on every solve: a changed pattern can have the same addresses and sizes
            PetscErrorCode tStatus = MatDestroy( & mData.mMat );

            BELFEM_ERROR( tStatus == 0,
                    "PETSc returned error %i from MatDestroy(): %s",
                    ( int ) tStatus,
                    petsctools_error_message( tStatus ).c_str() );

            this->link_matrix( aMatrix );

            tStatus = KSPSetOperators( mData.mKSP, mData.mMat, mData.mMat );

            BELFEM_ERROR( tStatus == 0,
                    "PETSc returned error %i from KSPSetOperators(): %s",
                    ( int ) tStatus,
                    petsctools_error_message( tStatus ).c_str() );
#endif
        }

//------------------------------------------------------------------------------

        PetscErrorCode
        PETSC::set_preconditioner( const Preconditioner aPreconditioner )
        {
#ifdef BELFEM_PETSC
            PetscErrorCode aStatus = PCSetType( mData.mPC,
                    to_string( aPreconditioner ).c_str() ) ;

            BELFEM_ASSERT( aStatus==0,
                    "PETSc has thrown error %i during PCSetType(): %s",
                    ( int ) aStatus,
                    petsctools_error_message( aStatus ).c_str() );

            // Configure GASM (restricted additive Schwarz) if requested
            if( aPreconditioner == Preconditioner::GASM )
            {
                aStatus = PCASMSetType( mData.mPC, PC_ASM_RESTRICT );
                BELFEM_ASSERT( aStatus==0,
                        "PETSc has thrown error %i during PCASMSetType(): %s",
                        ( int ) aStatus,
                        petsctools_error_message( aStatus ).c_str() );
            }

            //  for direct solver, there is never an initial guess
            if( aPreconditioner == Preconditioner::LU )
            {
                this->set_initial_guess_flag( false );
            }
            else
            {
                this->set_initial_guess_flag( true );
            }

            return aStatus ;
#else
            return 0 ;
#endif
        }

//------------------------------------------------------------------------------

        PetscErrorCode
        PETSC::set_krylovmethod( const KrylovMethod aKrylovMethod )
        {
#ifdef BELFEM_PETSC
            // AUTO is the BELFEM sentinel for "let the wrapper choose". Passing it to
            // KSPSetType returns error 86 because AUTO is not a registered PETSc solver type.
            KrylovMethod tKrylovMethod = aKrylovMethod ;
            if( tKrylovMethod == KrylovMethod::AUTO )
            {
                tKrylovMethod = mPreconditioner == Preconditioner::LU
                    ? KrylovMethod::PREONLY
                    : KrylovMethod::GMRES ;
            }

            PetscErrorCode aStatus = KSPSetType( mData.mKSP,
                    to_string( tKrylovMethod ).c_str() );

            BELFEM_ASSERT( aStatus==0,
                    "PETSc has thrown error %i during KSPSetType(): %s",
                    ( int ) aStatus,
                    petsctools_error_message( aStatus ).c_str() );

            return aStatus ;
#else
            return 0 ;
#endif
        }
//------------------------------------------------------------------------------

        PetscErrorCode
        PETSC::set_initial_guess_flag( const bool aSwitch )
        {
#ifdef BELFEM_PETSC
            PetscErrorCode aStatus ;

            if( aSwitch )
            {
                 aStatus = KSPSetInitialGuessNonzero( mData.mKSP, PETSC_TRUE );
            }
            else
            {
                aStatus = KSPSetInitialGuessNonzero( mData.mKSP, PETSC_FALSE );
            }

            BELFEM_ASSERT( aStatus==0,
                    "PETSc has thrown error %i during KSPSetInitialGuessNonzero(): %s",
                    ( int ) aStatus,
                    petsctools_error_message( aStatus ).c_str() );

            return aStatus ;
#else
            return 0 ;
#endif
        }

//------------------------------------------------------------------------------

        PetscErrorCode
        PETSC::set_matrix_ordering( const ReorderingMethod aReorderingMethod )
        {
#ifdef BELFEM_PETSC
            // Get the factorization preconditioner
            //PC tFactorPC; <- not used
            PetscErrorCode aStatus;

            // Check if we're using a factorization-based preconditioner
            // (LU, ILU, ICC, Cholesky)
            PCType tPCType;
            aStatus = PCGetType( mData.mPC, &tPCType );

            if( aStatus != 0 )
            {
                return aStatus;
            }


            /* https://petsc.org/release/manualpages/MatGraphOperations/MatGetOrdering/
             *  MATORDERINGNATURAL_OR_ND - Nested dissection unless matrix is SBAIJ then it is
             * natural
             *  MATORDERINGNATURAL - Natural
             *  MATORDERINGND - Nested Dissection
             *  MATORDERING1WD - One-way Dissection
             *  MATORDERINGRCM - Reverse Cuthill-McKee
             *  MATORDERINGQMD - Quotient Minimum Degree
             *  MATORDERINGEXTERNAL - Ordering internal to the factorization package
             */
            // Map BELFEM ordering to PETSc ordering
            MatOrderingType tPetscOrdering;
            switch( aReorderingMethod )
            {
                // Natural ordering keeps the free degrees of freedom in the order set by
                // graph::symrcm in cl_FEM_DofMgr_DofData.cpp. A fill-reducing ordering scatters
                // fill away from the diagonal, where ILU(0) discards it.
                case ReorderingMethod::AUTOMATIC:
                case ReorderingMethod::NATURAL:
                case ReorderingMethod::METIS:
                case ReorderingMethod::SCOTCH:
                case ReorderingMethod::PARMETIS:
                case ReorderingMethod::PTSCOTCH:
                {
                    tPetscOrdering = MATORDERINGNATURAL;
                    break;
                }
                default:
                {
                    BELFEM_ERROR( false, "Invalid reordering method for PETSc: %s ",
                        to_string( aReorderingMethod ).c_str() );
                    tPetscOrdering = MATORDERINGEXTERNAL;
                }
            }

            aStatus = PCFactorSetMatOrderingType( mData.mPC, tPetscOrdering );

            BELFEM_ASSERT( aStatus == 0,
                    "PETSc has thrown error %i during PCFactorSetMatOrderingType(): %s",
                    ( int ) aStatus,
                    petsctools_error_message( aStatus ).c_str() );

            return aStatus;
#else
            return 0;
#endif
        }

//------------------------------------------------------------------------------
    }
}
