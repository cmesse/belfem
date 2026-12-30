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

#ifndef BELFEM_CL_SOLVERWRAPPER_HPP
#define BELFEM_CL_SOLVERWRAPPER_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"
#include "cl_SpMatrix.hpp"
#include "en_SolverEnums.hpp"
#include "fn_create_graph_from_matrix.hpp"
#include "cl_Communicator.hpp"

namespace belfem
{
    namespace solver
    {
        /**
         * parent class for solver specific data
         */
        class Wrapper : public CommunicationObject
        {
//------------------------------------------------------------------------------

            // rank of this proc
            const proc_t mCommRank ;

            const proc_t mCommSize ;

            const bool mUsesMPI ;

            // label of this solver type
            const string mLabel ;

            // flag telling if we have been initialized
            bool mIsInitialized = false ;

            //! When enabled, a failed factorization or solve is recorded for the nonlinear
            //! controller, which treats it as a failed trial and cuts the timestep.
            //! MUMPS propagates failures to every rank (INFO(1) = -1 on non-failing ranks).
            //! The STRUMPACK wrapper reduces failures across ranks.
            //! The default is to raise BELFEM_ERROR. UMFPACK, PARDISO, and SuperLU abort
            //! regardless of this setting.
            bool mSoftFail = false ;
            bool mFailed   = false ;

            //! SuperLU only: record a singular matrix as failure instead of aborting.
            //! Separate from mSoftFail, which the controller arms for the field solvers,
            //! where only rank 0 would see the failure of a sequential solver.
            bool mReportSingular = false ;

        protected:

            //! subclass hooks for the soft-fail contract
            bool
            soft_fail() const
            {
                return mSoftFail ;
            }

            bool
            report_singular() const
            {
                return mReportSingular ;
            }

            void
            flag_failure()
            {
                mFailed = true ;
            }

            //! First call of a wrapper's initialize(): refuses a second setup and puts a wrapper that was
            //! freed back on the communicator's list. initialize() without arguments comes last.
            void
            begin_initialize();

            //! Collective, for backends that read the matrix by rows and would solve the transposed
            //! system of a CSC matrix. Needs a square CSR matrix and one right-hand side; only rank 0
            //! holds the matrix, so it decides, and all ranks refuse together.
            void
            check_input( const SpMatrix & aMatrix, const int_t aNumRhsColumns ) const ;

            //! Borrowed; never deleted here.
            SpMatrix * mMatrix = nullptr ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            Wrapper( const string & aLabel, const bool aUsesMPI );

//------------------------------------------------------------------------------

            virtual ~Wrapper();

//------------------------------------------------------------------------------

            const string &
            label() const ;

//------------------------------------------------------------------------------

            /**
             * arm/disarm the soft-fail contract ( see the member note )
             */
            void
            set_soft_fail( const bool aFlag )
            {
                mSoftFail = aFlag ;
            }

            void
            set_report_singular( const bool aFlag )
            {
                mReportSingular = aFlag ;
            }

            /**
             * Sticky soft-failure flag until clear_failure(); disarming does not clear it.
             */
            bool
            failed() const
            {
                return mFailed ;
            }

            /**
             * clear a recorded soft failure before the next solve
             */
            void
            clear_failure()
            {
                mFailed = false ;
            }

//------------------------------------------------------------------------------

            /** Implementers: MPI backends' overrides are collective, no rank-local
             *  early exit; the base aborts. Numerical failures are flagged when soft-fail
             *  is armed ( MUMPS, STRUMPACK, PETSc ); everything else aborts. */
            virtual void
            solve( SpMatrix & aMatrix,
                   Vector <real> & aLHS,
                   Vector <real> & aRHS );

//------------------------------------------------------------------------------

            virtual void
            solve( SpMatrix & aMatrix,
                   Matrix <real> & aLHS,
                   Matrix <real> & aRHS );

//------------------------------------------------------------------------------

            /**
             * true only after a complete setup ( PARDISO: as soon as a setup has started )
             */
            bool
            is_initialized() const ;

//------------------------------------------------------------------------------

            /**
             * returns the communication rank of this proc
             */
            proc_t
            rank() const ;

//------------------------------------------------------------------------------

            /**
             * returns the communication size of this proc
             */
            proc_t
            comm_size() const ;

//------------------------------------------------------------------------------

            bool
            uses_mpi() const ;

//------------------------------------------------------------------------------

        virtual void
        initialize(
                SpMatrix & aMatrix,
                // UNSYMMETRIC, and it must stay identical to the MUMPS override's
                // default: default arguments bind STATICALLY, so a base/derived
                // mismatch would silently change the mode with the static type
                // of the pointer the call goes through
                const SymmetryMode aSymmetryMode = SymmetryMode::Unsymmetric,
                const int_t aNumRhsColumns = 1 );

//------------------------------------------------------------------------------

        void
        free() override;

//------------------------------------------------------------------------------

        /**
         * Determinant of the last factorization; aborts where not computed ( PARDISO too ).
         * Same for the five accessors below.
         */
        virtual real
        get_determinant() const ;

//------------------------------------------------------------------------------

        /**
         * First condition-number estimate, dimensionless.
         */
        virtual real
        get_cond1() const ;

//------------------------------------------------------------------------------

        /**
         * Second condition-number estimate; weights the get_omega2() term.
         */
       virtual real
       get_cond2() const ;

//------------------------------------------------------------------------------

        /**
         * Estimated forward error of the last solve, || dx || / || x ||, if
         * supported by the solver and computation was requested.
         */
        virtual real
        get_forward_error() const ;

//------------------------------------------------------------------------------

        /**
         * componentwise BACKWARD error of the last solve, if supported by the
         * solver and computation was requested: the smallest relative
         * perturbation of A and b for which the computed x is exact.
         * Near machine precision means the solver did its job and any lost
         * accuracy is the matrix's doing, not the factorization's
         */
        virtual real
        get_backward_error() const ;

//------------------------------------------------------------------------------

        /**
         * The second component of the backward error, if supported.
         * When zero, the matching condition number contributes nothing to
         * the forward error bound.
         */
        virtual real
        get_omega2() const ;

//------------------------------------------------------------------------------

        /**
         * true if this wrapper can solve against an EXISTING factorization
         * rather than rebuilding it. Default false: a wrapper that has not
         * implemented the frozen path must never be asked to take it
         */
        virtual bool
        supports_factorization_reuse() const ;

//------------------------------------------------------------------------------

        /**
         * Check supports_factorization_reuse() first. The default implementation throws.
         * Freeze only after a successful solve. Subsequent solves reuse its factorization.
         * Use the same matrix and do no assembly while frozen. The wrapper checks
         * the addresses of the matrix and its value and pointer arrays, and the sizes, even in
         * release builds. Keep the format, pattern, indices, and values unchanged.
         * Only the matrix-owning rank records its identity. Workers record the frozen state.
         * All ranks must freeze and unfreeze at the same point in the code path.
         * Always call unfreeze_factorization(), including on failure.
         */
        virtual void
        freeze_factorization( const SpMatrix & aMatrix );

//------------------------------------------------------------------------------

        /**
         * drop the frozen state and return to ordinary re-factorizing solves.
         * Safe to call when not frozen, so a scope guard can call it
         * unconditionally on the way out
         */
        virtual void
        unfreeze_factorization();

//------------------------------------------------------------------------------

        /**
         * true while the frozen scope is armed
         */
        virtual bool
        factorization_is_frozen() const ;

//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------

            virtual void
            initialize();

//------------------------------------------------------------------------------

            /**
             * Rank zero warns when the requested OpenMP solver threads exceed the physical core
             * budget. With OMP_NUM_THREADS unset, the runtime default can count every hyperthread
             * in its affinity mask. Extra solver threads cannot help element assembly.
             *
             * The budget uses this rank's affinity mask on Linux and machine cores on Apple.
             * Disjoint per-rank slices must fit inside the machine. A shared mask can pass
             * the same test and be treated as slices, suppressing a warning.
             *
             * A Linux mask wider than CPU_SETSIZE yields no budget. With an unknown budget,
             * rank zero warns without a numeric recommendation if OMP_NUM_THREADS is unset
             * and several ranks share the node. The function is a no-op without OpenMP.
             */
            void
            hatch_turtle();

//------------------------------------------------------------------------------

            /** Column-major: column j starts at j * n_rows. mat2vec() sizes aV;
             *  vec2mat() requires aM to be shaped already. */
            void
            mat2vec( const Matrix< real > & aM,
                           Vector< real > & aV );

//------------------------------------------------------------------------------

            void
            vec2mat( const Vector< real > & aV,
                           Matrix< real > & aM );


//------------------------------------------------------------------------------

            /** Borrowed pointer to the caller's matrix; never deleted here. */
            SpMatrix *
            matrix() ;

//------------------------------------------------------------------------------
        };

//------------------------------------------------------------------------------

        inline bool
        Wrapper::is_initialized() const
        {
            return mIsInitialized ;
        }

//------------------------------------------------------------------------------

        inline proc_t
        Wrapper::rank() const
        {
            return mCommRank ;
        }

//------------------------------------------------------------------------------

        inline proc_t
        Wrapper::comm_size() const
        {
            return mCommSize ;
        }

//------------------------------------------------------------------------------

        inline bool Wrapper::uses_mpi() const
        {
            return mUsesMPI ;
        }

//------------------------------------------------------------------------------

        inline SpMatrix *
        Wrapper::matrix()
        {
            return mMatrix ;
        }

//------------------------------------------------------------------------------
    }
}

#endif //BELFEM_CL_SOLVERWRAPPER_HPP
