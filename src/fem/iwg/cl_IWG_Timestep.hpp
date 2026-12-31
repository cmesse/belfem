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

#ifndef BELFEM_CL_IWG_TIMESTEP_HPP
#define BELFEM_CL_IWG_TIMESTEP_HPP


#include "cl_IWG.hpp"
#include "en_SolverEnums.hpp"
#include "cl_TimestepMatrices.hpp"
#include "fn_FEM_timestep_control.hpp"

namespace belfem
{
    namespace fem
    {
        class Element ;

        /**
         * @brief Base class for transient problems.
         *
         * @ingroup grp_fem_iwg
         * @see @ref fem_iwg_iwg_usage_guide
         */
        class IWG_Timestep: public IWG
        {
            friend class BdfCoefficientProbe ;

            EulerMethod mMethod = EulerMethod::BackwardDifference1 ;



            Cell< Cell< Vector< real > * > > mFieldData ;

            real mAlpha = 1.0 ;
            Vector< real > mBeta ;
            Vector< real > mH ;

            // true if BDF coefficients must be recomputed before the next assembly
            bool mCoeffsDirty = true ;

            // savepoint storage: deep copies of the dof fields and the step-size
            // history, so a rejected coupled timestep can restore the state
            // across any number of shift_fields calls ( see make_savepoint )
            Cell< Cell< Vector< real > > > mFieldSnapshot ;
            Vector< real > mHSnapshot ;
            real mDeltaTimeSnapshot = BELFEM_QUIET_NAN ;
            real mHDroppedSnapshot = BELFEM_QUIET_NAN ;
            uint mStepCountSnapshot = 0 ;
            bool mHaveSavepoint = false ;

            // the step size that falls off the end of mH on a shift: the
            // rotation destroys it, but reset_fields must restore it for a
            // BDF5 retry, which reads mH( 3 )
            real mHDropped = BELFEM_QUIET_NAN ;

            // number of timesteps started ( shifted ), drives the startup order ramp
            uint mStepCount = 0 ;

            // order that runs this step, at most mOrder
            uint mOrderActive = 1 ;

            real mTimeSinceCorner = BELFEM_INFINITY ;

            // remember whether the scheme was configured with a stiffness matrix
            bool mHaveStiffness = true ;

            // timestepping pointer as configured by set_timestepping_method
            void
            ( IWG_Timestep:: * mTimestep )(
                    Matrix< real > & aJ,
                    Vector< real > & aRHS );

            void
            ( IWG_Timestep:: * mTimestepActive )(
                    Matrix< real > & aJ,
                    Vector< real > & aRHS ) = nullptr ;

//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------
            //real mDeltaTime = 1.0 ;
            uint mOrder = 1 ;

            TimestepMatrices * mTimeStepMatrices ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            IWG_Timestep( const IwgType aType,
                          const ModelDimensionality aDimensionality,
                          const IwgMode aMode=IwgMode::Iterative,
                          const SymmetryMode aSymmetryMode=SymmetryMode::Unsymmetric,
                          const DofMode      aDofMode=DofMode::AllBlocksEqual,
                          const SideSetDofLinkMode aSideSetDofLinkMode=SideSetDofLinkMode::FacetOnly );


            ~IWG_Timestep() override ;

            // set the timestepping method
            void
            set_timestepping_method( const EulerMethod aMethod, const bool aHaveStiffness = true ) override;

            // return the timestepping method
            EulerMethod
            method() const override;

            uint
            order_active() const;

            // BDF order the UPCOMING assembly will run; ask this, not
            // order_active(), before the step has been assembled
            uint
            order_pending() const;

            // order of the startup ramp alone; the limit of the step growth follows this one,
            // since growth by the limit of a lowered order would be the next jump
            uint
            ramp_order() const;

            /** Limits the order so that the step uses no state from before a corner of a source.
             * Call after shift_fields() and after setting delta_time.
             * @param aTime  time from the last corner to the start of the step, BELFEM_INFINITY if there is none */
            void
            set_time_since_corner( const real aTime );

//------------------------------------------------------------------------------

            void
            compute_jacobian_and_rhs(
                    Element        * aElement,
                    Matrix< real > & aJacobian,
                    Vector< real > & aRHS ) override;

//------------------------------------------------------------------------------

            void
            shift_fields() override;

//------------------------------------------------------------------------------

//------------------------------------------------------------------------------

            /**
             * Call after shift_fields() and after setting delta_time for the upcoming step.
             * compute_jacobian_and_rhs() calls this lazily when the coefficients are dirty.
             */
            void
            compute_bdf_coefficients();

//------------------------------------------------------------------------------

            /**
             * qhist = beta0*q0 - beta1*q1 + beta2*q2 - beta3*q3 + beta4*q4, truncated to
             * mOrderActive.
             * q0 is the previous step, q1 the one before it, and so on. At order <= 1, qhist is q0.
             * mBeta holds positive magnitudes. The alternating signs are applied here.
             * The residual and Newton mass term use the same combination, alpha*q - qhist.
             * @return calculator-owned qswap() scratch buffer for the linked element, usable until
             *         the next call, element link, or other write to qswap()
             */
            const Vector< real > &
            collect_qhist();

//------------------------------------------------------------------------------

            /**
             * Signed weights for dq/dt = ( w0*q + w1*q0 + w2*q1 + ... ) / delta_time, newest state first
             */
            void
            rate_weights( Vector< real > & aWeights );

//------------------------------------------------------------------------------

            void
            reset_fields() override;

//------------------------------------------------------------------------------

            /**
             * Save a deep copy of current and historical degree-of-freedom fields, the step-size
             * history, and the step counter at the start of a timestep, before shift_fields().
             * restore_savepoint() can undo any number of thermal sub-step shifts.
             */
            void
            make_savepoint();

//------------------------------------------------------------------------------

            /**
             * restore the state stored by make_savepoint
             */
            void
            restore_savepoint();

//------------------------------------------------------------------------------

            /**
             * Export mH, the step count capped at the order, and the last completed step size.
             * The first post-restore shift pushes that step size into mH( 0 ).
             * The controller stores the proposed next step separately as delta_time_wish.
             */
            void
            save_history_state(
                Vector< real > & aH,
                uint           & aStepCount,
                real           & aLastDeltaTime ) const ;

//------------------------------------------------------------------------------

            /**
             * Return the degree-of-freedom labels in aParents and their numbered history labels
             * in aHistory, grouped by parent. These history labels are excluded from all_fields.
             * @param aDepth history levels per parent, with zero selecting the full mOrder
             */
            void
            history_field_labels(
                Cell< string > & aParents,
                Cell< string > & aHistory,
                const uint       aDepth = 0 ) const ;

//------------------------------------------------------------------------------

            /**
             * Restore the integrator history. On success, cap mStepCount at mOrder, set mDeltaTime
             * to aLastDeltaTime, and mark the coefficients dirty. The deck supplies mOrder and
             * mMethod.
             * The first shift fills mHDropped from mH( 3 ).
             * @param aH              history of length mH.length(), with finite, nonnegative
             *                        entries
             *                        and the first min( aStepCount - 1, mOrder - 1, 4 ) entries
             * positive
             * @param aStepCount      positive count of started timesteps
             * @param aLastDeltaTime  finite, positive size of the last completed step, not
             *                        clamped to the deck's timestep limits
             * @return false for invalid data, with the integrator state untouched
             */
            bool
            restore_history_state(
                const Vector< real > & aH,
                const uint             aStepCount,
                const real             aLastDeltaTime ) ;

 //------------------------------------------------------------------------------

            TimestepMatrices *
            matrices() override ;

//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------

            /**
             * Write M, K, and f for \f$ M \, \dot q + K \, q = f \f$ into matrices().
             * For Newton, also write dMdX_times_x, dMdX_times_h, dKdX_times_x, and dFdX
             * for assemble_dJdx() to build the Newton correction.
             */
            void
            compute_mkf( Element * aElement) override;

//------------------------------------------------------------------------------

            void
            compute_timestep( Matrix< real > & aJ,
                              Vector< real > & aRHS );

//------------------------------------------------------------------------------

            void
            set_field( DofManagerBase * aField ) override;

//------------------------------------------------------------------------------
        private:
//------------------------------------------------------------------------------

            // Call after setting delta_time for the coming step.
            inline uint
            next_order() const
            {
                const uint tOrder = this->ramp_order() ;
                return std::min( bdf_order_after_jump( mOrder, tOrder, mDeltaTime, mH ),
                                 bdf_order_after_corner( tOrder, mTimeSinceCorner, mH ) );
            }

//------------------------------------------------------------------------------

            void
            create_old_dof_fields();

//------------------------------------------------------------------------------

            void
            static_subfield( Matrix< real > & aM, Vector< real > & aRHS );

//------------------------------------------------------------------------------
            void
            explicit_euler( Matrix< real > & aM, Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            crank_nicolson( Matrix< real > & aM, Vector< real > & aRHS );

//------------------------------------------------------------------------------

            void
            galerkin( Matrix< real > & aM, Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            mass_matrix_only(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );
//------------------------------------------------------------------------------

            void
            stiffness_matrix_only(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf1(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf2(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf3(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf4(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf5(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf1_nok(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf2_nok(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf3_nok(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf4_nok(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            bdf5_nok(
                Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            compute_bdf_coeffs_2();

//------------------------------------------------------------------------------

            void
            compute_bdf_coeffs_3();

//------------------------------------------------------------------------------

            void
            compute_bdf_coeffs_4();

//------------------------------------------------------------------------------

            void
            compute_bdf_coeffs_5();

//------------------------------------------------------------------------------

            void
            derivative( Matrix< real > & aJ,
                Vector< real > & aRHS  );

//------------------------------------------------------------------------------

            void
            euler_no_stiffness( Matrix< real > & aJ,
                                  Vector< real > & aRHS );

//------------------------------------------------------------------------------

            void
            derivative_no_stiffness( Matrix< real > & aJ,
                                  Vector< real > & aRHS );


//------------------------------------------------------------------------------

            uint
            timestepping_order() const override ;

//------------------------------------------------------------------------------
        };

//------------------------------------------------------------------------------

        // return the timestepping method
        inline EulerMethod
        IWG_Timestep::method() const
        {
            return mMethod ;
        }

//------------------------------------------------------------------------------

        inline uint
        IWG_Timestep::order_active() const
        {
            return mOrderActive ;
        }

//------------------------------------------------------------------------------

        // Between shift_fields() and the first assembly, mOrderActive still holds the
        // previous step's order. The timestep header uses order_pending() during this interval.
        inline uint
        IWG_Timestep::order_pending() const
        {
            return mCoeffsDirty ? this->next_order() : mOrderActive ;
        }

//------------------------------------------------------------------------------

        inline void
        IWG_Timestep::set_time_since_corner( const real aTime )
        {
            mTimeSinceCorner = aTime ;
            mCoeffsDirty = true ;
        }

//------------------------------------------------------------------------------

        // BDF-p needs p history states: the first steps run the highest order the history supports
        inline uint
        IWG_Timestep::ramp_order() const
        {
            switch( mMethod )
            {
                case( EulerMethod::BackwardDifference2 ) :
                case( EulerMethod::BackwardDifference3 ) :
                case( EulerMethod::BackwardDifference4 ) :
                case( EulerMethod::BackwardDifference5 ) :
                {
                    return ( mOrder > 1 && mStepCount < mOrder )
                            ? ( mStepCount > 0 ? mStepCount : 1 )
                            : mOrder ;
                }
                default :
                {
                    return 1 ;
                }
            }
        }

//------------------------------------------------------------------------------

        inline uint
        IWG_Timestep::timestepping_order() const
        {
            return mOrder ;
        }

//------------------------------------------------------------------------------
    }
}

#endif //BELFEM_CL_IWG_TIMESTEP_HPP
