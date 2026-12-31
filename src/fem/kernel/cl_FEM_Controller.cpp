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

#include "cl_Logger.hpp"
#include <cstdlib>
#include <string>
#if defined( __GLIBC__ ) && ! defined( __APPLE__ )
#include <malloc.h>          // malloc_trim, see the call in finalize()
#endif

#include <ctime>
#include <cstring>
#include <exception>
#include <fstream>
#include <iomanip>

#include "cl_FEM_Controller.hpp"
#include "fn_FEM_ghost_switch.hpp"
#include "fn_buffer_rim.hpp"
#include "fn_coating_trace.hpp"
#include "fn_FEM_resume_iv_trace.hpp"
#include "fn_FEM_timestep_control.hpp"
#include "cl_Map.hpp"
#include "constants.hpp"
#include "cl_Mesh.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_Calculator.hpp"
#include "cl_IWG_Timestep.hpp"
#include "fn_check_unit.hpp"
#include "fn_max.hpp"
#include "fn_sum.hpp"

#include "cl_Profiler.hpp"

extern belfem::Logger gLog;
namespace belfem
{
    namespace fem
    {
//------------------------------------------------------------------------------

        namespace
        {
            /**
             * The per-step wall-clock stamp dates each summary in an appended log.
             */
            std::string
            wallclock_stamp()
            {
                std::time_t tSystemTime = std::time( NULL );
                std::tm * tCalendarTime = std::localtime( &tSystemTime );

                char tBuffer[ 64 ];
                if ( tCalendarTime == nullptr
                    || std::strftime( tBuffer, sizeof( tBuffer ),
                                      "%a %b %d %I:%M:%S %p %Z %Y",
                                      tCalendarTime ) == 0 )
                {
                    return "" ;
                }
                return std::string( tBuffer );
            }
        }

//------------------------------------------------------------------------------

        Controller::Controller( Kernel * aKernel,  Kernel * aKernel2 ) :
            mCommRank( comm_rank() ),
            mCommSize( comm_size() ),
            mKernel( aKernel ),
            mEquation( reinterpret_cast< IWG_Timestep * >( aKernel->dofmgr()->iwg() ) ),
            mMesh( aKernel->mesh() ),
            mKernel2( aKernel2 ),
            mEquation2( aKernel2 == nullptr ? nullptr : reinterpret_cast< IWG_Timestep * >( aKernel2->dofmgr()->iwg() ) ),
            mMesh2( aKernel2 == nullptr ? nullptr : aKernel2->mesh() ),
            mResidualHistory( mStallWindow )
        {
            // internal restart value for the relaxation, deliberately NOT an
            // input parameter: the divergence-counter reset ( see the AIMD
            // blocks ) jumps back to this value, and exposing it invites
            // configurations that detonate mid-divergence
            mOmega0 = std::min( mOmegaMax, mOmegaPicard );

            mKernel->set_controller( this );
            if ( mKernel2 != nullptr )
            {
                mKernel2->set_controller( this );

                // The two-argument constructor attaches the thermal kernel without calling
                // set_thermal_kernel(). The eigenvalue setup is idempotent.
                this->setup_thermal_eigen();
            }

            mTimer = new Timer();
            mRunningTimeStep = 0 ;

            // set_params() reads the MUMPS error-analysis setting after construction.
            // arm_conditioning_magnetic() enables it for the first solve of each timestep.

            // arm the soft-fail contract: under the controller, a failed
            // factorization ( a singular matrix at a strained iterate, e.g.
            // MUMPS INFOG(1) = -10 at quench ) is a failed trial
            // that cuts the timestep, not a run killer
            if ( mKernel->dofmgr()->solver() != nullptr )
            {
                mKernel->dofmgr()->solver()->wrapper()->set_soft_fail( true );
            }
            if ( mKernel2 != nullptr && mKernel2->dofmgr()->solver() != nullptr )
            {
                mKernel2->dofmgr()->solver()->wrapper()->set_soft_fail( true );
            }

            // need consistent checksums for saving and loading fields
            if ( mMesh2 != nullptr && mCommRank == 0 )
            {
                mMesh2->force_checksum( mMesh->checksum() );
            }
        }

        Controller::~Controller()
        {
            delete mTimer;
        }

        const real &
        Controller::time() const
        {
            return mTime ;
        }

        const real &
        Controller::time_thermal() const
        {
            return mTime2 ;
        }

        bool
        Controller::thermal_is_behind() const
        {
            return mTime2 < mTime ;
        }

        real
        Controller::epsilon() const
        {
            return mEpsilon ;
        }

        uint
        Controller::iteration() const
        {
            return mIteration ;
        }

        void
        Controller::initialize_timestep()
        {
            mTimer->reset();
            mOmegaPicard = mOmega0 ;
            mOmegaNewton = mOmega0 ;
            mOmegaPicard2 = mOmega0 ;
            mOmegaNewton2 = mOmega0 ;
            mJustPicard = false ;
            mJustPicard2 = false ;
            mForceNewton = false ;
            mNewtonEscalated = false ;
            mForceNewton2 = false ;
            mNewtonEscalated2 = false ;
            // Always start a timestep with Picard (Messe et al. 2023 §4).
            // The `mAlgorithm` / `mAlgorithmThermal` fields are preserved as
            // the terminal algorithm the promotion logic (when present) will
            // switch to once the residual is small enough.
            mEquation->set_algorithm( SolverAlgorithm::Picard ) ;
            if ( mEquation2 != nullptr )
            {
                // the thermal equation must not enter a fresh attempt with
                // the algorithm of a failed one ( leaked across retries )
                mEquation2->set_algorithm( SolverAlgorithm::Picard ) ;
            }
            // retry hygiene: these also leaked across attempts
            mThermalFrozen = false ;
            mNumIterationsDiv = 0 ;
            mDivergenceStrikes = 0 ;
            mThermalFlipCount = 0 ;
            mReset = false ;

            mIteration0 = mIteration ;
            mIteration02 = mIteration2 ;
            mIteration = 0 ;
            mIteration2 = 0 ;

            // start the stagnation window fresh for this timestep
            mResidualHistory.clear() ;

            // fresh watchdog trackers for this attempt
            mBestEpsilon  = BELFEM_REAL_MAX ;
            mBestEpsilon2 = BELFEM_REAL_MAX ;
            mWatchdogOmegaPrev  = BELFEM_QUIET_NAN ;
            mWatchdogOmegaPrev2 = BELFEM_QUIET_NAN ;
            mBestEpsilonIteration  = 0 ;
            mBestEpsilonIteration2 = 0 ;

            // a new attempt invalidates the Anderson mixing history
            this->anderson_clear_magnetic() ;
            this->anderson_clear_thermal() ;

            // instrument the first solve of this timestep only; a step that
            // never captures ( frozen thermal, failed first solve ) must
            // print n/a, not the PREVIOUS step's kappa
            mConditionNumbers1.fill( BELFEM_QUIET_NAN );
            mConditionNumbers2.fill( BELFEM_QUIET_NAN );

            this->arm_conditioning_magnetic() ;
            this->arm_conditioning_thermal() ;

            ++mRunningTimeStep ;

            // save point for the thermal state, taken BEFORE any field is
            // touched this step: a rejected timestep restores it across all
            // shifts, including the thermal sub-steps ( see reset_timestep )
            if ( mEquation2 != nullptr )
            {
                mEquation2->make_savepoint() ;
            }

            mEquation->shift_fields() ;
            this->init_history() ;
            mFullMatricesValid = false ;

            mTime0 = mTime ;

            mDeltaTime = this->next_timestep() ;
            mTime += mDeltaTime ;

            mKernel->mesh()->time_stamp() = mTime ;
            mEquation->delta_time() = mDeltaTime ;
            this->limit_order_after_corner( *mEquation, mTime0 );
            mKernel->mesh()->time_step() = mMeshTimeStep ;

            this->shift_circuit() ;

            mKernel->compute_boundary_conditions( mTime ) ;

            if( mKernel2 != nullptr )
            {
                mMesh2->set_time_step( mMeshTimeStep );
                mMesh2->time_stamp() = mTime ;

                // shift BEFORE assigning the new delta_time, so that mH( 0 )
                // records the size of the completed step ( same ordering as
                // the magnetic equation above )
                mEquation2->shift_fields() ;
                mEquation2->delta_time() = mDeltaTime ;
                this->limit_order_after_corner( *mEquation2, mTime0 );
                mKernel2->compute_boundary_conditions( mTime ) ;
            }

            mEpsilon = BELFEM_REAL_MAX ;
            mEpsilonAbs = BELFEM_REAL_MAX ;
            mEpsilon2 = BELFEM_REAL_MAX ;

            if( mCommRank == 0 && gLog.info_level() > 0 )
            {
                this->print_header() ;
            }
            mFirstFlip = true ;
            mFirstFlip2 = true ;
            mNewtonTrustStreak = 0 ;      // MIT-3a: evidence does not cross timesteps

            // re-arm the thermal stagnation exit
            mThermalFlatCount = 0 ;
            mThermalStalled   = false ;
            mEpsilonAbs2      = BELFEM_REAL_MAX ;

            // an accepted step's magnetic-hit-target latch must not leak
            // into the next attempt
            mMagneticHitTarget = false ;
            this->reset_energy_test() ;
        }

        void
        Controller::initialize_magnetic()
        {
            mTimer->reset();
            mOmegaPicard = mOmega0 ;
            mOmegaNewton = mOmega0 ;
            mJustPicard = false ;
            mForceNewton = false ;
            mNewtonEscalated = false ;
            mThermalStalled = false ;
            // Always start a timestep with Picard (Messe et al. 2023 §4).
            mEquation->set_algorithm( SolverAlgorithm::Picard ) ;
            mReset = false ;

            mIteration0 = mIteration ;
            mIteration = 0 ;

            // start the stagnation window fresh for this timestep
            mResidualHistory.clear() ;
            mDivergenceStrikes = 0 ;
            this->reset_energy_test() ;

            // fresh watchdog tracker for this attempt
            mBestEpsilon = BELFEM_REAL_MAX ;
            mWatchdogOmegaPrev = BELFEM_QUIET_NAN ;
            mBestEpsilonIteration = 0 ;

            // a new attempt invalidates the Anderson mixing history
            this->anderson_clear_magnetic() ;

            // instrument the first solve of this timestep only ( stale-kappa
            // hygiene, cf. initialize_timestep )
            mConditionNumbers1.fill( BELFEM_QUIET_NAN );
            this->arm_conditioning_magnetic() ;

            ++mRunningTimeStep;

            // save point for the thermal state: the thermal problem sub-steps
            // several times within this magnetic step, and a rejected step
            // must restore all of them ( see reset_timestep )
            if ( mEquation2 != nullptr )
            {
                mEquation2->make_savepoint() ;
            }

            mEquation->shift_fields() ;
            this->init_history() ;
            mFullMatricesValid = false ;

            mTime0 = mTime ;

            mDeltaTime = this->next_timestep() ;
            mTime += mDeltaTime ;

            mKernel->mesh()->time_stamp() = mTime ;
            mEquation->delta_time() = mDeltaTime ;
            this->limit_order_after_corner( *mEquation, mTime0 );
            mKernel->mesh()->time_step() = mMeshTimeStep ;

            this->shift_circuit() ;

            mKernel->compute_boundary_conditions( mTime ) ;

            mEpsilon = BELFEM_REAL_MAX ;
            mEpsilonAbs = BELFEM_REAL_MAX ;

            if( mCommRank == 0 && gLog.info_level() > 0 )
            {
                this->print_header() ;
            }
            mFirstFlip = true ;
            mNewtonTrustStreak = 0 ;      // MIT-3a

        }

        void
        Controller::initialize_thermal()
        {

            const real tWay = mTime - mTime2 ;
            mDeltaTime2 = land_substep( mTime2, mTime, mDeltaTime / mCouplingFactor );

            mTimer->reset();
            mOmegaPicard2 = mOmega0 ;
            mOmegaNewton2 = mOmega0 ;
            mJustPicard2 = false ;
            mForceNewton2 = false ;
            mNewtonEscalated2 = false ;
            // Always start a timestep with Picard (Messe et al. 2023 §4).
            mEquation2->set_algorithm( SolverAlgorithm::Picard ) ;
            mResetThermal = false ;

            mIteration02 = mIteration2 ;
            mIteration2 = 0 ;

            // every thermal sub-step is a fresh fixed-point problem ( the
            // magnetic state moved ): the mixing history must not carry over
            this->anderson_clear_thermal() ;

            // fresh watchdog tracker for this sub-step
            mBestEpsilon2 = BELFEM_REAL_MAX ;
            mWatchdogOmegaPrev2 = BELFEM_QUIET_NAN ;
            mBestEpsilonIteration2 = 0 ;

            // instrument the first solve of this sub-step only ( stale-kappa
            // hygiene, cf. initialize_timestep )
            mConditionNumbers2.fill( BELFEM_QUIET_NAN ) ;

            this->arm_conditioning_thermal() ;

            // Shift at every thermal sub-step so the BDF history uses the thermal step sizes.
            // reset_thermal() reverses one shift. reset_timestep() restores the savepoint from
            // initialize_timestep() or initialize_magnetic() across all thermal shifts.
            mEquation2->shift_fields() ;

            mTime02 = mTime2 ;

            // equal clocks at the last substep: the driver compares them
            mTime2 = mDeltaTime2 == tWay ? mTime : mTime2 + mDeltaTime2 ;

            mKernel2->mesh()->time_stamp() = mTime2 ;
            mEquation2->delta_time() = mDeltaTime2 ;
            this->limit_order_after_corner( *mEquation2, mTime02 );

            mKernel2->compute_boundary_conditions( mTime2 ) ;

            mEpsilon2 = BELFEM_REAL_MAX ;
            mEpsilonAbs2 = BELFEM_REAL_MAX ;

            mFirstFlip2 = true ;

        }

        void
        Controller::impose_voltage_bcs()
        {
            // Voltage/current boundary conditions are patched onto the RHS on rank 0
            // only, after assembly and before the solve. The current rows always come
            // first and are already fixed ( so they are skipped ); the voltage rows are
            // free and get value*dt added.
            if ( mCommRank == 0 )
            {
                Cell< Dof * > & tAbstractDofs = mKernel->dofmgr()->abstract_dofs();

                // walk the CURRENT conditions first: the factory creates them
                // ahead of the voltage ones, and they are already fixed, so this
                // loop only advances tCount past them to reach the voltage rows
                index_t tCount = 0;
                for (PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions())
                {
                    if(tBC->type()==BoundaryConditionType::Current || tBC->type() == BoundaryConditionType::CircuitCurrent)
                    {
                        BELFEM_ASSERT( tAbstractDofs( tCount )->is_fixed(), "Dof %lu of node %lu is expected to be fixed but is free",
                            ( long unsigned int ) tAbstractDofs( tCount )->id(), ( long unsigned int ) tAbstractDofs( tCount )->node()->id() ) ;

                        ++tCount ; //Current already fixed, we skip it
                    }
                }

                // get the RHS of the system
                Vector< real > & tRHS = mKernel->dofmgr()->rhs_vector() ;

                for (PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions())
                {
                    if(tBC->type()==BoundaryConditionType::Voltage || tBC->type() == BoundaryConditionType::CircuitVoltage)
                    {
                        BELFEM_ASSERT( ! tAbstractDofs( tCount )->is_fixed(), "Dof %lu of node %lu is expected to be free but is fixed",
                            ( long unsigned int ) tAbstractDofs( tCount )->id(), ( long unsigned int ) tAbstractDofs( tCount )->node()->id() ) ;

                        tRHS( tAbstractDofs( tCount++ )->index()) += tBC->value()*mDeltaTime ;
                    }
                }
            }
        }

        bool
        Controller::solve_circuit()
        {
            if ( mCircuit == nullptr )
            {
                return true ;
            }

            // only rank 0 knows the result, and every rank must take the same branch
            int tStatus = static_cast< int >( CircuitStatus::Solved );
            if ( mCommRank == 0 )
            {
                for ( index_t k = 0 ; k < mCircuitDofs.size() ; ++k )
                {
                    mCircuitCurrents( k ) = mCircuitDofs( k )->value() ;
                }

                const CircuitStatus tResult =
                        mCircuit->linearize( mCircuitCurrents, mCircuitVoltages, mCircuitImpedance );

                if ( tResult != CircuitStatus::Failed )
                {
                    for ( index_t k = 0 ; k < mCircuitVoltageBCs.size() ; ++k )
                    {
                        mCircuitVoltageBCs( k )->fix( mCircuitVoltages( k ) );
                    }
                }
                if ( tResult != CircuitStatus::Solved && gLog.info_level() > 0 )
                {
                    const string tLine = sprint( " circuit %s: %s",
                            tResult == CircuitStatus::Failed ? "failed" : "not converged",
                            mCircuit->defect_report().c_str() );
                    std::cout << sprint( "   │%-71.71s│", tLine.c_str() ) << std::endl ;
                }
                tStatus = static_cast< int >( tResult );
            }
            broadcast( tStatus );
            mCircuitStatus = static_cast< CircuitStatus >( tStatus );

            if ( mCircuitStatus == CircuitStatus::Failed )
            {
                // reset_attempt() would keep the unusable state of the circuit
                this->reset_timestep( ResetReason::Circuit );
                return false ;
            }
            return true ;
        }

        void
        Controller::couple_circuit()
        {
            if ( mCircuit == nullptr || mCommRank != 0 )
            {
                return ;
            }

            // the row of pair i holds the load scale * dt * U_i, and dU/dI = -Z
            for ( index_t j = 0 ; j < mCircuitDofs.size() ; ++j )
            {
                for ( index_t i = 0 ; i < mCircuitDofs.size() ; ++i )
                {
                    mCircuitBlock( i, j ) = mCircuitVoltageBCs( i )->scale() * mDeltaTime * mCircuitImpedance( i, j );
                }
            }
            mKernel->dofmgr()->solver_data()->add_dof_coupling( mCircuitDofs, mCircuitBlock );
        }

        void
        Controller::shift_circuit()
        {
            if ( mCircuit == nullptr || mCommRank != 0 )
            {
                return ;
            }

            mCircuit->set_timestep( mDeltaTime );
            mCircuit->shift() ;
            mCircuit->compute_MNA_matrix() ;

            index_t tCount = 0 ;
            for ( PhysicalBoundaryCondition * tBC : mCircuitCurrentBCs )
            {
                tBC->fix( mCircuit->current( tCount++ ) );
            }
        }

        void
        Controller::dump_system_if_requested(
                DofManager * aDofMgr,
                const char * aTag,
                int        & aCount )
        {
            if ( aDofMgr == nullptr ) return ;

            // env-gated assembly dump. Off unless BELFEM_DUMP_SYSTEM is set,
            // so production paths are untouched. Writes the ASSEMBLED system
            // before the solve, which is what the kernel-collapse equivalence
            // check compares.
            if ( std::getenv( "BELFEM_DUMP_SYSTEM" ) == nullptr )
            {
                return ;
            }

            // optional step target, so a LIVE arm and a RESTORE arm can be
            // diffed at the SAME timestep ( BELFEM_DUMP_SYSTEM_STEP=<n> ).
            // <n> counts like the step headers and the warm-restart banner's
            // "next step" line: the value the first assembly after a restart
            // carries. Unset = dump the first four assemblies.
            const char * tWanted = std::getenv( "BELFEM_DUMP_SYSTEM_STEP" );
            bool tStepOk = true ;
            if ( tWanted != nullptr )
            {
                // a mistyped probe must fail loudly, not silently dump
                // nothing ( atoi would fold empty, non-numeric and negative
                // text into a wrong-but-valid step number )
                BELFEM_ERROR( *tWanted != '\0' &&
                    std::strspn( tWanted, "0123456789" ) == std::strlen( tWanted ),
                    "invalid BELFEM_DUMP_SYSTEM_STEP '%s' - expect a plain nonnegative integer",
                    tWanted );

                tStepOk = mRunningTimeStep
                    == ( uint ) std::strtoul( tWanted, nullptr, 10 );
            }

            // one budget PER FIELD. It used to be a single function-local
            // static shared by every path, so whichever field assembled first
            // spent all four dumps and the other never appeared in the output
            if ( aCount < 4 && tStepOk )
            {
                aDofMgr->save_system(
                    "sysdump_" + string( aTag ) + "_"
                        + std::to_string( aCount++ ) + ".hdf5" );
            }
        }

        void
        Controller::anderson_commit_magnetic()
        {
            // only a Picard solve stages a pair; committing during a Newton
            // iterate would advance the counter over an empty history and
            // wrongly suppress the Newton omega growth ( the algorithm state
            // is rank-consistent, so this guard is too )
            if ( mAndersonDepth == 0
                 || mEquation->algorithm() != SolverAlgorithm::Picard ) return ;
            mKernel->dofmgr()->solver_data()->anderson_commit() ;

            // rank-consistent window-fill counter, see the member comment.
            // Upper bound only: a failed mixing solve does not stage ( O3 ),
            // so the counter may over-report — the growth hold then errs on
            // the conservative side, identically on every rank.
            mAndersonCommits = std::min( mAndersonCommits + 1, mAndersonDepth );
        }

        void
        Controller::anderson_discard_magnetic()
        {
            if ( mAndersonDepth == 0 ) return ;
            mKernel->dofmgr()->solver_data()->anderson_discard() ;
        }

        void
        Controller::anderson_clear_magnetic()
        {
            if ( mAndersonDepth == 0 ) return ;
            mKernel->dofmgr()->solver_data()->anderson_clear() ;
            mAndersonCommits = 0 ;
        }

        void
        Controller::anderson_commit_thermal()
        {
            // see anderson_commit_magnetic for the algorithm guard rationale
            if ( mAndersonDepth2 == 0 || mKernel2 == nullptr
                 || mEquation2->algorithm() != SolverAlgorithm::Picard ) return ;
            mKernel2->dofmgr()->solver_data()->anderson_commit() ;
            mAndersonCommits2 = std::min( mAndersonCommits2 + 1, mAndersonDepth2 );
        }

        void
        Controller::anderson_clear_thermal()
        {
            if ( mAndersonDepth2 == 0 || mKernel2 == nullptr ) return ;
            mKernel2->dofmgr()->solver_data()->anderson_clear() ;
            mAndersonCommits2 = 0 ;
        }

//------------------------------------------------------------------------------

        //! format the residual into a fixed 8-character column: plain fixed
        //! point below 10, scientific above. The old min( eps, 9.0 ) clamp
        //! masked blown-up residuals as a stall at 9.000000 ( ts9 trace:
        //! the true residual was 11-23, above the divergence guard )
        static string
        residual_string( const real aEpsilon )
        {
            return aEpsilon < 10.0 ?
                sprint( "%8.6f", aEpsilon ) : sprint( "%8.2e", aEpsilon );
        }

        //! Format the condition number in a six-character cell, for example "1.43e8".
        //! The mantissa loses a digit when the exponent needs two, keeping the footer aligned.
        //! An unavailable condition number is displayed as "n/a".
        static string
        conditioning_string( const real aKappa )
        {
            if ( ! std::isfinite( aKappa ) || aKappa <= 0.0 )
            {
                return "   n/a" ;
            }

            int  tExponent = ( int ) std::floor( std::log10( aKappa ) );
            real tMantissa = aKappa / std::pow( 10.0, ( real ) tExponent );

            // two passes: the rounding depends on the exponent digit count and can carry into
            // the next digit class ( 9.96 under %.1f prints "10.0" )
            uint tPrecision = 0 ;
            for ( uint tPass = 0; tPass < 2; ++tPass )
            {
                tPrecision = ( tExponent >= 0 && tExponent < 10 )   ? 2 :
                             ( tExponent > -10 && tExponent < 100 ) ? 1 : 0 ;
                const real tCarry = tPrecision == 2 ? 9.995 :
                                    tPrecision == 1 ? 9.95  : 9.5 ;
                if ( tMantissa >= tCarry )
                {
                    tMantissa = 1.0 ;
                    ++tExponent ;
                    continue ;
                }
                break ;
            }

            string tValue =
                tPrecision == 2 ? sprint( "%.2fe%d", tMantissa, tExponent ) :
                tPrecision == 1 ? sprint( "%.1fe%d", tMantissa, tExponent ) :
                                  sprint( "%.0fe%d", tMantissa, tExponent );

            return sprint( "%6s", tValue.c_str() );
        }

        bool
        Controller::try_escalate_to_newton()
        {
            // The lagged-conductivity Picard map can stall above mEpsilonSwitch through the
            // electric-field/current-density transition in high-temperature superconductors.
            // The usual promotion (Messe et al. 2023, Eq. 13) then cannot fire. Give the configured
            // Newton tangent one chance at the current step size before reducing it.
            if ( mAlgorithm == SolverAlgorithm::NewtonRaphson
                 && ! mNewtonEscalated
                 && mEquation->algorithm() == SolverAlgorithm::Picard
                 && ! std::isnan( mEpsilon )
                 // Escalation sets mForceNewton, which disables the divergence cut at a residual
                 // of 10. Keep that cut available when Picard is already diverging.
                 && mEpsilon < 1E1 )
            {
                mNewtonEscalated = true ;
                mForceNewton     = true ;
                mJustPicard      = false ;
                mFirstFlip       = false ;
                // MIT-3a: escalation bypasses the normal promotion reset,
                // so the contraction evidence must be cleared here too
                mNewtonTrustStreak = 0 ;

                // Start Newton from the configured relaxation, not the collapsed omega the
                // Picard line search leaves behind ( which would freeze the Newton step ).
                mOmegaNewton = mOmega0 ;
                mEquation->set_algorithm( SolverAlgorithm::NewtonRaphson ) ;

                // the abandoned Picard residuals must not pollute the stall window
                mResidualHistory.clear() ;

                // the algorithm changed: the Anderson history is void
                this->anderson_clear_magnetic() ;

                // restart the watchdog clock: the escalated Newton phase gets
                // a full window to prove itself against the CURRENT residual,
                // not against a stale best from before the breakdown
                mBestEpsilon = mEpsilon ;
                mBestEpsilonIteration = mIteration ;

                if( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    std::cout << sprint( "   │%-71s│",
                        " Picard stalled: escalating to Newton before cutting the timestep" )
                              << std::endl ;
                }
                return true ;
            }
            return false ;
        }

        bool
        Controller::try_escalate_thermal_to_newton()
        {
            // The thermal Picard residual can stall above mEpsilonSwitch2 and never trigger
            // the usual promotion. Give the configured Newton tangent one chance per attempt.
            if ( mAlgorithmThermal == SolverAlgorithm::NewtonRaphson
                 && ! mNewtonEscalated2
                 && mEquation2->algorithm() == SolverAlgorithm::Picard
                 && ! std::isnan( mEpsilon2 )
                 // same guard as the magnetic twin: escalation exists for a
                 // LOW flat floor, not for divergence -- above the 1E1 guard
                 // the timestep must be cut instead, and mForceNewton2 would
                 // disable that exit
                 && mEpsilon2 < 1E1 )
            {
                mNewtonEscalated2 = true ;
                mForceNewton2     = true ;
                mJustPicard2      = false ;
                mFirstFlip2       = false ;

                // start Newton from the configured relaxation, not the omega
                // the flat Picard phase left behind, cf. the magnetic twin
                mOmegaNewton2 = mOmega0 ;
                mEquation2->set_algorithm( SolverAlgorithm::NewtonRaphson ) ;

                // the algorithm changed: the thermal mixing history is void
                this->anderson_clear_thermal() ;

                // restart the thermal watchdog on the CURRENT residual, cf.
                // the magnetic twin
                mBestEpsilon2 = mEpsilon2 ;
                mBestEpsilonIteration2 = mIteration2 ;

                if( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    std::cout << sprint( "   │%-71s│",
                        " thermal Picard is flat: escalating to Newton" )
                              << std::endl ;
                }
                return true ;
            }
            return false ;
        }

        bool
        Controller::watchdog_magnetic( const real aOmega )
        {
            // the spare clause below compares against the omega of the PREVIOUS
            // watchdog call; every return path must refresh it AFTER the test,
            // or one spared iterate blinds the detector for the rest of the
            // attempt.
            const real tOmegaPrev = mWatchdogOmegaPrev ;
            mWatchdogOmegaPrev = aOmega ;

            if ( mEpsilon < mBestEpsilon )
            {
                mBestEpsilon = mEpsilon ;
                mBestEpsilonIteration = mIteration ;
                return false ;
            }
            if ( mWatchdogWindow == 0
                 || mEpsilon <= 10.0 * mRelativeEpsilonTarget
                 || mIteration <= mMinNumIterations
                 || mIteration - mBestEpsilonIteration < mWatchdogWindow )
            {
                return false ;
            }

            // a rising omega is a line search recovering from a backtrack, not a stall: spare
            // the cut. A NaN previous omega ( cold start ) is not a recovery.
            if ( ! std::isnan( tOmegaPrev ) && aOmega > tOmegaPrev )
            {
                return false ;
            }

            if ( mCommRank == 0 && gLog.info_level() > 0 )
            {
                std::cout << sprint( "   │%-71s│",
                    " Watchdog: no residual improvement, cutting the timestep" )
                          << std::endl ;
            }
            return true ;
        }

        bool
        Controller::watchdog_thermal( const real aOmega )
        {
            // mirror of watchdog_magnetic, cf. the comments there
            const real tOmegaPrev = mWatchdogOmegaPrev2 ;
            mWatchdogOmegaPrev2 = aOmega ;

            if ( mEpsilon2 < mBestEpsilon2 )
            {
                mBestEpsilon2 = mEpsilon2 ;
                mBestEpsilonIteration2 = mIteration2 ;
                return false ;
            }
            if ( mWatchdogWindow2 == 0
                 || mEpsilon2 <= 10.0 * mRelativeEpsilonTarget2
                 || mIteration2 <= mMinNumIterations2
                 || mIteration2 - mBestEpsilonIteration2 < mWatchdogWindow2 )
            {
                return false ;
            }
            if ( ! std::isnan( tOmegaPrev ) && aOmega > tOmegaPrev )
            {
                return false ;
            }
            if ( mCommRank == 0 && gLog.info_level() > 0 )
            {
                std::cout << sprint( "   │%-71s│",
                    " Watchdog: no thermal improvement, cutting the timestep" )
                          << std::endl ;
            }
            return true ;
        }

//------------------------------------------------------------------------------

        bool
        Controller::energy_test( const bool aResidualMet )
        {
            // checks in a row without a drop of more than 10 % from the best work
            constexpr uint tFlatLimit = 5 ;

            // margin above the measured round-off of 3e-16 of the scale
            constexpr real tRoundOff = 1e-14 ;

            enum : uint { Pass = 0, Solve = 1, Waive = 2 };
            uint tVerdict = Pass ;

            if ( mCommRank == 0 )
            {
                // after Bathe 2016, §8.4.4, Eq. 8.121, with the state in place of the last increment
                // and the dissipation in place of the first energy
                const real tWork  = mKernel->dofmgr()->residual_work() ;
                const real tLoss  = mDeltaTime * mMesh->global_variable( "dotQ" )->value() ;
                const real tFloor = tRoundOff * mKernel->dofmgr()->residual_work_scale() ;

                const bool tFinite = std::isfinite( tWork ) && std::isfinite( tLoss )
                                  && std::isfinite( tFloor ) ;

                // an unconverged state can have an arbitrarily small nonzero loss
                const bool tMissed = ! tFinite
                    || ( tLoss != 0.0 && tWork > std::max( mEnergyTolerance * tLoss, tFloor ) ) ;

                mEnergyShare  = tFinite && ( tLoss == 0.0 || tWork <= tFloor ) ? 0.0 : tWork / tLoss ;
                mEnergyMissed = tMissed && aResidualMet && mEnergyTolerance > 0.0 ;

                if ( ! aResidualMet || mEquation->algorithm() != mEnergyAlgorithm )
                {
                    mBestEnergyWork  = BELFEM_REAL_MAX ;
                    mEnergyFlatCount = 0 ;
                    mEnergyAlgorithm = mEquation->algorithm() ;
                }

                if ( mEnergyMissed && ! mEnergyWaived )
                {
                    if ( tWork < 0.9 * mBestEnergyWork )
                    {
                        mBestEnergyWork  = tWork ;
                        mEnergyFlatCount = 0 ;
                    }
                    else
                    {
                        ++mEnergyFlatCount ;
                    }
                    tVerdict = mEnergyFlatCount >= tFlatLimit
                            || mNumEnergySolves >= mMaxNumIterations ? Waive : Solve ;
                }
            }
            broadcast( tVerdict );

            if ( tVerdict == Waive )
            {
                mEnergyWaived = true ;
            }
            else if ( tVerdict == Solve )
            {
                if ( ! mHaveCertifiedState )
                {
                    this->keep_certified_state() ;
                }
                if ( mIteration >= mMinNumIterations )
                {
                    ++mNumEnergySolves ;
                }
            }
            return aResidualMet && tVerdict != Solve ;
        }

//------------------------------------------------------------------------------

        void
        Controller::keep_certified_state()
        {
            const auto tKeep = []( DofManager * aField, Cell< Vector< real > > & aFields, Vector< real > & aValues )
            {
                const Cell< string > & tLabels = aField->iwg()->dof_fields() ;
                const Cell< Dof * >  & tDofs   = aField->dofs() ;
                if ( aFields.size() == 0 )
                {
                    aFields.set_size( tLabels.size(), {} );
                    aValues.set_size( tDofs.size() );
                }
                for ( uint k=0; k<tLabels.size(); ++k )
                {
                    aFields( k ) = aField->mesh()->field_data( tLabels( k ) ) ;
                }
                for ( index_t k=0; k<tDofs.size(); ++k )
                {
                    aValues( k ) = tDofs( k )->value() ;
                }
            };

            tKeep( mKernel->dofmgr(), mCertifiedFields, mCertifiedDofValues );
            mCertified.algorithm = mEquation->algorithm() ;
            if ( mKernel2 != nullptr )
            {
                tKeep( mKernel2->dofmgr(), mCertifiedFields2, mCertifiedDofValues2 );
                mCertified.algorithm2 = mEquation2->algorithm() ;
            }
            mCertified.iteration        = mIteration ;
            mCertified.iteration2       = mIteration2 ;
            mCertified.epsilon          = mEpsilon ;
            mCertified.epsilon2         = mEpsilon2 ;
            mCertified.omegaPicard      = mOmegaPicard ;
            mCertified.omegaNewton      = mOmegaNewton ;
            mCertified.omegaPicard2     = mOmegaPicard2 ;
            mCertified.omegaNewton2     = mOmegaNewton2 ;
            mCertified.justPicard       = mJustPicard ;
            mCertified.justPicard2      = mJustPicard2 ;
            mCertified.forceNewton      = mForceNewton ;
            mCertified.forceNewton2     = mForceNewton2 ;
            mCertified.newtonEscalated  = mNewtonEscalated ;
            mCertified.newtonEscalated2 = mNewtonEscalated2 ;
            mCertified.thermalStalled   = mThermalStalled ;
            mCertified.thermalFrozen    = mThermalFrozen ;
            mCertified.firstFlip        = mFirstFlip ;
            mCertified.firstFlip2       = mFirstFlip2 ;
            mCertified.thermalFlipCount = mThermalFlipCount ;
            mCertified.thermalFlatCount = mThermalFlatCount ;
            mCertified.numIterationsDiv = mNumIterationsDiv ;
            mCertified.divergenceStrikes = mDivergenceStrikes ;
            mCertified.epsilonAbs       = mEpsilonAbs ;
            mCertified.epsilonAbs2      = mEpsilonAbs2 ;
            mHaveCertifiedState = true ;
        }

//------------------------------------------------------------------------------

        void
        Controller::reset_attempt( const ResetReason aReason )
        {
            if ( ! mHaveCertifiedState )
            {
                this->reset_timestep( aReason ) ;
                return ;
            }

            if ( mCommRank == 0 && gLog.info_level() > 0 )
            {
                std::cout << sprint( "   │%-71s│",
                    " Extra solves failed, back to the state that met the tolerance" ) << std::endl ;
            }

            const auto tRestore = []( DofManager * aField, const Cell< Vector< real > > & aFields, const Vector< real > & aValues )
            {
                const Cell< string > & tLabels = aField->iwg()->dof_fields() ;
                Cell< Dof * >        & tDofs   = aField->dofs() ;
                for ( uint k=0; k<tLabels.size(); ++k )
                {
                    aField->mesh()->field_data( tLabels( k ) ) = aFields( k ) ;
                }
                for ( index_t k=0; k<tDofs.size(); ++k )
                {
                    tDofs( k )->value() = aValues( k ) ;
                }
            };

            tRestore( mKernel->dofmgr(), mCertifiedFields, mCertifiedDofValues );
            mEquation->set_algorithm( mCertified.algorithm );
            this->anderson_clear_magnetic() ;
            if ( mKernel2 != nullptr )
            {
                tRestore( mKernel2->dofmgr(), mCertifiedFields2, mCertifiedDofValues2 );
                mEquation2->set_algorithm( mCertified.algorithm2 );
                this->anderson_clear_thermal() ;
            }

            // the failed trip may not be counted yet; one solve too many only delays growth
            mNumDiscardedSolves = mIteration - mCertified.iteration + 1 ;
            mIteration        = mCertified.iteration ;
            mIteration2       = mCertified.iteration2 ;
            mEpsilon          = mCertified.epsilon ;
            mEpsilon2         = mCertified.epsilon2 ;
            mOmegaPicard      = mCertified.omegaPicard ;
            mOmegaNewton      = mCertified.omegaNewton ;
            mOmegaPicard2     = mCertified.omegaPicard2 ;
            mOmegaNewton2     = mCertified.omegaNewton2 ;
            mJustPicard       = mCertified.justPicard ;
            mJustPicard2      = mCertified.justPicard2 ;
            mForceNewton      = mCertified.forceNewton ;
            mForceNewton2     = mCertified.forceNewton2 ;
            mNewtonEscalated  = mCertified.newtonEscalated ;
            mNewtonEscalated2 = mCertified.newtonEscalated2 ;
            mThermalStalled   = mCertified.thermalStalled ;
            mThermalFrozen    = mCertified.thermalFrozen ;
            mFirstFlip        = mCertified.firstFlip ;
            mFirstFlip2       = mCertified.firstFlip2 ;
            mThermalFlipCount = mCertified.thermalFlipCount ;
            mThermalFlatCount = mCertified.thermalFlatCount ;
            mNumIterationsDiv = mCertified.numIterationsDiv ;
            mDivergenceStrikes = mCertified.divergenceStrikes ;
            mEpsilonAbs       = mCertified.epsilonAbs ;
            mEpsilonAbs2      = mCertified.epsilonAbs2 ;

            mNewtonTrustStreak     = 0 ;
            mBestEpsilon           = BELFEM_REAL_MAX ;
            mBestEpsilon2          = BELFEM_REAL_MAX ;
            mBestEpsilonIteration  = mIteration ;
            mBestEpsilonIteration2 = mIteration2 ;
            mWatchdogOmegaPrev     = BELFEM_QUIET_NAN ;
            mWatchdogOmegaPrev2    = BELFEM_QUIET_NAN ;
            mMagBodyRanLastTrip    = false ;
            mResidualHistory.clear() ;

            // Allow only one fallback per attempt.
            mHaveCertifiedState = false ;
            mNumEnergySolves    = 0 ;
            mEnergyWaived       = true ;
        }

//------------------------------------------------------------------------------

        void
        Controller::print_energy_warning() const
        {
            if ( mCommRank == 0 && gLog.info_level() > 0 && mEnergyMissed )
            {
                const string tLine = sprint(
                    " WARNING: energy tolerance missed, residual supplies %9.2e of the loss",
                    ( double ) mEnergyShare );
                std::cout << sprint( "   │%-71s│", tLine.c_str() ) << std::endl ;
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::reset_energy_test()
        {
            mEnergyShare        = 0.0 ;
            mBestEnergyWork     = BELFEM_REAL_MAX ;
            mEnergyFlatCount    = 0 ;
            mNumEnergySolves    = 0 ;
            mNumDiscardedSolves = 0 ;
            mEnergyWaived       = false ;
            mEnergyMissed       = false ;
            mHaveCertifiedState = false ;
        }

//------------------------------------------------------------------------------

        bool
        Controller::magnetic_stagnation_forces_reset()
        {
            // Once the window is full and we are still above tolerance, a flat residual
            // ( mean absolute deviation below mStallBand dB over the last mStallWindow
            // steps ) means the iteration is stuck. If Newton has stalled, fall back to
            // Picard for the rest of the timestep ( Messe 2023 hybrid ); if Picard -- the
            // last resort -- has stalled, the timestep is too large and the caller cuts it.
            if ( mResidualHistory.full() && mEpsilon > mRelativeEpsilonTarget )
            {
                real tMean = 0.0 ;
                for ( const real & tValue : mResidualHistory ) tMean += tValue ;
                tMean /= mResidualHistory.size() ;

                real tDeviation = 0.0 ;
                for ( const real & tValue : mResidualHistory ) tDeviation += std::abs( tValue - tMean ) ;
                tDeviation /= mResidualHistory.size() ;

                if ( tDeviation < mStallBand )
                {
                    if ( mEquation->algorithm() == SolverAlgorithm::NewtonRaphson )
                    {
                        // After a normal Newton promotion stalls, halve Picard's own last
                        // relaxation to avoid a rebound. After escalation, that relaxation predates
                        // a Picard breakdown, so use the lower value because this path has no line
                        // search.
                        if ( mForceNewton )
                        {
                            mOmegaPicard = std::max( std::min( mOmegaNewton, mOmegaPicard ), mOmegaMin );
                        }
                        else
                        {
                            mOmegaPicard = std::max( 0.5 * mOmegaPicard, mOmegaMin );
                        }
                        mJustPicard = true ;
                        mForceNewton = false ;
                        mNewtonTrustStreak = 0 ;   // MIT-3a: demotion voids the evidence
                        mEquation->set_algorithm( SolverAlgorithm::Picard ) ;
                        mResidualHistory.clear() ;
                        this->anderson_clear_magnetic() ;
                    }
                    else
                    {
                        // Picard stalled. Try the Newton tangent once before declaring the
                        // timestep too large ( see try_escalate_to_newton ); only if Newton
                        // is unavailable or already spent does the caller cut the timestep.
                        // At the Delta t floor, withhold the cut during a stall-triggered retry so escalation can proceed.
                        if ( mStallSuspended )
                        {
                            this->try_escalate_to_newton() ;
                            return false ;
                        }
                        return ! this->try_escalate_to_newton() ;
                    }
                }
            }
            return false ;
        }

        void
        Controller::solve_coupled()
        {
            // Measure each field's residual at the current state before deciding whether to solve.
            // A converged exit commits the measured state. Thermal stagnation can also permit exit.
            // The driver retries the timestep when mReset is set.
            mTripExit = false ;
            mMagBodyRanLastTrip = true ;

            this->publish_fixed_dofs( mKernel, mMinNumIterations );
            this->publish_fixed_dofs( mKernel2, mMinNumIterations2 );

            while ( true )
            {
                this->iterate_coupled() ;

                if ( mReset || mTripExit )
                {
                    return ;
                }
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::iterate_coupled()
        {
            // backup fields
            const Cell< string > & tFieldLabels = mKernel->dofmgr(  )->iwg()->dof_fields() ;

            Cell< Dof * > & tDofs = mKernel->dofmgr(  )->dofs() ;

            uint tNumFields = tFieldLabels.size();
            index_t tNumDofs = tDofs.size() ;

            if ( mBackupFields.size() == 0 )
            {
                mBackupFields.set_size(  tNumFields, {} );
                mBackupDofValues.set_size( tNumDofs );
            }

            // Picard and Newton handoff (Messe et al. 2023, Eq. 13) carries the relaxation
            // across the switch. A stalled Newton can latch Picard for the rest of the attempt.
            const SolverAlgorithm tAlgorithm0 = mEquation->algorithm() ;

            // Without a magnetic solve on the previous trip, the residual can reflect coupling
            // drift. Promotion would wipe Anderson history and restart the watchdog on that drift.
            if ( mMagBodyRanLastTrip ) {
            // mForceNewton keeps the escalated tangent active above the usual switch threshold.
            // While mJustPicard is latched, attempting promotion would restart the watchdog
            // on every iterate and prevent it from detecting stalled Picard progress.
            if ( mAlgorithm == SolverAlgorithm::NewtonRaphson && ! mJustPicard
                 && ( mForceNewton || ( mEpsilon < mEpsilonSwitch && mIteration > 1 ) ) )
            {
                if ( mEquation->algorithm() == SolverAlgorithm::Picard )
                {
                    // enter Newton damped, but only on the FIRST promotion of
                    // this attempt: the first full step after a promotion
                    // routinely overshoots from a nearly-converged iterate ( the
                    // reproducible it-3 kick, ts34 trace ), while re-damping on
                    // every re-promotion would halve omega.
                    real tDamp = mFirstFlip ? 0.5 : 1.0 ;
                    mOmegaNewton = std::clamp( tDamp * mOmegaPicard, mOmegaMin, mOmegaMax );
                    mFirstFlip = false ;
                    mNewtonTrustStreak = 0 ;   // MIT-3a: a promotion restarts the evidence

                    // Restart the progress watchdog so Newton gets a full window to improve on its
                    // own entry residual.
                    mBestEpsilon = mEpsilon ;
                    mBestEpsilonIteration = mIteration ;
                }
                mEquation->set_algorithm( SolverAlgorithm::NewtonRaphson );
            }
            else
            {
                if ( mEquation->algorithm() == SolverAlgorithm::NewtonRaphson && ! mFirstFlip )
                {
                    mOmegaPicard = std::clamp( mOmegaNewton, mOmegaMin, mOmegaMax );
                    mNewtonTrustStreak = 0 ;   // MIT-3a: ordinary demotion voids it
                }
                mEquation->set_algorithm( SolverAlgorithm::Picard );
            }
            if ( mJustPicard )
            {
                mEquation->set_algorithm( SolverAlgorithm::Picard ) ;
            }
            // the stagnation window must hold samples from a single algorithm only
            if ( mEquation->algorithm() != tAlgorithm0 )
            {
                mResidualHistory.clear() ;
                this->anderson_clear_magnetic() ;
            }
            } // end handoff gate ( mMagBodyRanLastTrip )

            // capture the algorithm that runs THIS iteration's solves: a same-call
            // escalation ( try_escalate_to_newton below ) can flip mEquation to
            // Newton after the solve, which must not re-route the omega store or
            // the trust test in the adaptation tail
            const bool tRanNewton = mEquation->algorithm() == SolverAlgorithm::NewtonRaphson ;
            real & tOmega = tRanNewton ? mOmegaNewton : mOmegaPicard ;
            tOmega = std::clamp( tOmega, mOmegaMin, mOmegaMax ) ;

            // AIMD / line-search reference pair: the PREVIOUS trip's
            // residual, captured before the head can overwrite the member on
            // a skip trip. For Picard the body result equals the head value
            // ( pre-update semantics ), so pairing against the head would
            // compare a number with itself and freeze the omega adaptation
            const real tEpsilonPrev    = mEpsilon ;
            const real tEpsilonAbsPrev = mEpsilonAbs ;

            // line-search trial counter: declared at function scope — the
            // Newton trust streak in the adaptation tail consumes it
            uint tBacktracks = 0 ;

            // thermal relaxation store; selected per algorithm in the gated
            // thermal block below ( set there, consumed by the adaptation
            // at the tail and the print )
            real * tOmega2Ptr = nullptr ;
            real tOmega2 = mEquation2 != nullptr &&
                mEquation2->algorithm() == SolverAlgorithm::NewtonRaphson ?
                    mOmegaNewton2 : mOmegaPicard2 ;

            // Assemble at the committed state and measure its residual for the certified exit.
            // If a magnetic solve is needed, its first trial consumes this assembly.
            mEquation->set_omega( tOmega );

            this->reset_dotQ();
            mKernel->dofmgr()->compute_jacobian_and_rhs();
            this->collect_dotQ();

            this->dump_system_if_requested( mKernel->dofmgr(), "magnetic",
                                            mDumpCountMagnetic );

            if ( ! this->solve_circuit() )
            {
                return ;
            }
            this->impose_voltage_bcs();

            mKernel->dofmgr()->compute_residual();
            this->couple_circuit();

            // rank-uniform after the broadcast inside residual()
            const real tEpsilonHead    = mKernel->dofmgr()->residual( mIteration );
            const real tEpsilonHeadAbs = mKernel->dofmgr()->absolute_residual();

            // a NaN head means the committed state itself is broken — cut
            // the timestep before anything consumes it ( the
            // decision uses the BROADCAST scalar only, never mRhsNorm )
            if ( std::isnan( tEpsilonHead ) )
            {
                this->reset_attempt( ResetReason::NaN ) ;
                return ;
            }

            if ( mCommRank == 0 && gLog.info_level() > 0 )
            {
                this->print_line_magnetic( tEpsilonHead, tOmega );
            }

            const bool tResidualMet = mCircuitStatus == CircuitStatus::Solved
                                   && (   tEpsilonHead    <= mRelativeEpsilonTarget
                                       || tEpsilonHeadAbs <= mAbsoluteEpsilonTarget );
            const bool tConvergedM = this->energy_test( tResidualMet );

            // per-attempt latch for the thermal budget cut: the
            // head measurement is an honest feed — sticky, so the post-body
            // latch below stays as belt and braces
            if ( tResidualMet )
            {
                mMagneticHitTarget = true ;
            }

            // the body runs while the state is uncertified or the deck's
            // minimum body count is unmet. min iterations counts BODY solves:
            // a no-body trip can only certify, never iterate
            const bool tSolveM = ( ! tConvergedM )
                              || mIteration < mMinNumIterations ;

            mMagBodyRanLastTrip = tSolveM ;

            if ( ! tSolveM )
            {
                // the certificate becomes the outer residual: the thermal
                // gate, the stall test and the budget latch all judge the
                // honest committed-state value
                mEpsilon    = tEpsilonHead ;
                mEpsilonAbs = tEpsilonHeadAbs ;
            }

            // ---------- MAGNETIC BODY ----------
            const real tEpsilonAbs0 = tEpsilonAbsPrev ;

            if ( tSolveM )
            {

            // backup fields ( restore target of the Newton line search )
            for ( uint f=0; f<tNumFields; ++f )
            {
                mBackupFields( f ) = mMesh->field_data( tFieldLabels( f ) ) ;
            }
            for ( index_t k=0; k<tNumDofs; ++k )
            {
                mBackupDofValues( k ) = tDofs( k )->value() ;
            }

            // the AIMD / exhausted-restore reference stays the PREVIOUS
            // trip's residual ( today's pairing ); Newton's line search
            // replaces its reference with the fresh pre-update value below
            mEpsilon0 = tEpsilonPrev ;

            // the first trial consumes the HEAD assembly and residual —
            // retrials reassemble at the restored state as before
            bool tFirstTrial = true ;

            bool tRun = true ;

            // Newton uses the current pre-update residual when it is finite and positive.
            // The trial residual tends to that value as omega tends to zero. A reference from
            // the previous assembly can reject every trial regardless of relaxation.
            real tLogEpsilonRef = std::log10( mEpsilon0 ) ;
            real tLogEpsilon ;

            // residual and omega of the previously rejected trial and the count
            // of consecutive flat reject pairs, for the moved-baseline detector
            real tLogEpsilonPrev = BELFEM_QUIET_NAN ;
            real tOmegaTrialPrev = BELFEM_QUIET_NAN ;
            uint tFlatRejects = 0 ;

            while ( tRun )
            {
                mEquation->set_omega( tOmega );

                if ( ! tFirstTrial )
                {
                    this->reset_dotQ();
                    mKernel->dofmgr()->compute_jacobian_and_rhs();
                    this->collect_dotQ();

                    this->dump_system_if_requested( mKernel->dofmgr(), "magnetic",
                                                    mDumpCountMagnetic );

                    // the committed currents are those of the head, so its linearisation still holds
                    this->impose_voltage_bcs();

                    mKernel->dofmgr()->compute_residual();
                    this->couple_circuit();
                }
                tFirstTrial = false ;

                mKernel->dofmgr()->solve_from_residual();

                // a failed factorization ( singular matrix, soft-fail
                // contract ) cannot be cured by relaxation: the matrix is
                // assembled at the ACCEPTED iterate, not the trial, and the
                // fields were not touched. Cut the timestep -- but a
                // persistently singular system must not cut forever
                if ( mKernel->dofmgr()->solve_failed() )
                {
                    BELFEM_ERROR( mHaveCertifiedState || ++mSolverFailCount < 8,
                        "linear solver failed on %u consecutive timestep attempts - the cause is in the solver messages above ( e.g. a singular system, non-convergence, or repeated workspace exhaustion )",
                        ( unsigned int ) mSolverFailCount );
                    this->reset_attempt( ResetReason::SolverFailure ) ;
                    return ;
                }

                mEpsilon = mKernel->dofmgr()->residual( mIteration );
                mEpsilonAbs = mKernel->dofmgr()->absolute_residual();
                tLogEpsilon = std::log10( mEpsilon ) ;

                // Sample the Arioli, Demmel and Duff condition estimates COND1 and COND2 on the
                // first successful magnetic solve and disarm error analysis. This uses the
                // "mumps error analysis" setting and requires MUMPS.
                if ( mIteration == 0 && tBacktracks == 0 )
                {
                    this->capture_conditioning_magnetic() ;
                }

                // honest Newton reference ( see the declaration comment ):
                // the pre-update residual is identical across the trials of
                // one iteration -- every retry reassembles at the restored
                // entry state -- so overwriting it per trial is idempotent
                if ( tRanNewton )
                {
                    const real tEpsPre = mKernel->dofmgr()->pre_update_residual() ;
                    if ( std::isfinite( tEpsPre ) && tEpsPre > 0.0 )
                    {
                        tLogEpsilonRef = std::log10( tEpsPre ) ;
                    }
                }

                // Picard runs without an intra-iterate line search (Messe et al. 2023, §4,
                // Eq. 14). The reported residual measures the entry state. With a frozen
                // assembly, the post-update residual of a plain relaxed Picard step is
                // (1 - omega) * r. The relaxation adjustment damps regression between iterates.
                if ( ! tRanNewton )
                {
                    this->anderson_commit_magnetic() ;
                    tRun = false ;
                }
                // Newton's post-update residual can judge the trial because J != A.
                // The relative cap below +8 dB limits regressions from a deep reference.
                else if ( tLogEpsilon < tLogEpsilonRef + 0.3
                     || ( tLogEpsilon < 0.8 && tLogEpsilon < tLogEpsilonRef + 1.0 ) )
                {
                    // accepted: the staged Anderson pair joins the history
                    this->anderson_commit_magnetic() ;
                    tRun = false ;
                }
                else if ( mKernel2 != nullptr
                          && ! mThermalFrozen
                          && tFlatRejects >= 1
                          && tOmega < 0.6 * tOmegaTrialPrev
                          && std::abs( tLogEpsilon - tLogEpsilonPrev ) < 0.05 )
                {
                    // Near quench a thermal update can shift rho(T), so the reference no longer
                    // fits the same magnetic state. A step overshoot vanishes as omega tends to
                    // zero. A regression that stays flat over two halvings is taken as such a
                    // shift, and the trial is accepted without its Anderson pair.
                    this->anderson_discard_magnetic() ;
                    this->anderson_clear_magnetic() ;

                    // the rescue must also restart the watchdog clock: the
                    // best-residual tracker references the OLD baseline and
                    // would otherwise cut the step the detector just rescued
                    mBestEpsilon = mEpsilon ;
                    mBestEpsilonIteration = mIteration ;

                    tRun = false ;
                }
                else
                {
                    // reject: restore the last accepted iterate ( fields and dof values )
                    for ( uint f=0; f<tNumFields; ++f )
                    {
                        mMesh->field_data( tFieldLabels( f ) )  = mBackupFields( f ) ;
                    }
                    for ( index_t k=0; k<tNumDofs; ++k )
                    {
                        tDofs( k )->value() = mBackupDofValues( k ) ;
                    }

                    // the rejected trial must not enter the mixing history,
                    // and the restored state invalidates what is in it
                    this->anderson_discard_magnetic() ;
                    this->anderson_clear_magnetic() ;

                    ++tBacktracks ;

                    // flat-pair bookkeeping for the moved-baseline detector:
                    // count consecutive rejects whose residual matches the
                    // previous trial within 0.05 decade and whose omega
                    // decreased ( at the mOmegaMin floor the halving is a no-op ).
                    tFlatRejects = ( tBacktracks > 1
                        && tOmega < 0.6 * tOmegaTrialPrev
                        && std::abs( tLogEpsilon - tLogEpsilonPrev ) < 0.05 ) ?
                            tFlatRejects + 1 : 0 ;
                    tLogEpsilonPrev = tLogEpsilon ;
                    tOmegaTrialPrev = tOmega ;

                    // After an exhausted search, latched Picard avoids retrying the same promotion
                    // at a smaller timestep. Escalated Newton is exempt because Picard has already
                    // stalled and falling back would return to the stalled iteration.
                    if ( tBacktracks >= 8 && ! mForceNewton )
                    {
                        mEpsilon = mEpsilon0 ;
                        mEpsilonAbs = tEpsilonAbs0 ;

                        mJustPicard = true ;
                        mNewtonTrustStreak = 0 ;   // MIT-3a
                        mEquation->set_algorithm( SolverAlgorithm::Picard ) ;

                        // resume at half throttle like every other algorithm
                        // switch; the growth rule earns the rest back
                        mOmegaPicard = std::max( 0.5 * mOmegaPicard, mOmegaMin );

                        // the abandoned Newton samples must not pollute the
                        // stall window, and the watchdog judges the Picard
                        // continuation from here, not from the pre-promotion
                        // best
                        mResidualHistory.clear() ;
                        mBestEpsilon = mEpsilon ;
                        mBestEpsilonIteration = mIteration ;

                        if ( mCommRank == 0 && gLog.info_level() > 0 )
                        {
                            std::cout << sprint( "   │%-71s│",
                                " Newton line search exhausted: finishing this timestep on Picard" )
                                      << std::endl ;
                        }

                        tRun = false ;
                    }
                    // A transient early overshoot can recover with damping. A full Newton step
                    // from stalled Picard can overshoot even after the grace period, so escalation
                    // gets the full backtracking budget.
                    else if ( mIteration > mMinNumIterations
                         && ( ( tLogEpsilon > 0.9 && ! mForceNewton ) || tBacktracks >= 8 ) )
                    {
                        this->reset_attempt( ResetReason::LineSearch ) ;
                        return ;
                    }

                    // Within the grace period ( or before the +9 dB threshold ) keep damping.
                    // If the ESCALATED tangent's budget is spent here, stop retrying and accept
                    // the restored last-good iterate ( mEpsilon set to match so the post-loop
                    // bookkeeping stays consistent ) rather than looping forever.
                    else if ( tBacktracks >= 8 )
                    {
                        mEpsilon = mEpsilon0 ;
                        mEpsilonAbs = tEpsilonAbs0 ;
                        tRun = false ;
                    }
                    else
                    {
                        tOmega = std::clamp( 0.5*tOmega, mOmegaMin, mOmegaMax ) ;
                    }
                }
            }

            } // end magnetic body ( tSolveM )

            // Freeze thermal updates to keep an unconverged Joule source from feeding back
            // through rho(T). Use the pending magnetic iteration count to keep an iterate
            // about to be discarded from reaching thermal and charging the shared failure counter.
            const bool tMagneticDoomed = tSolveM
                && ( mIteration + 1 > mMaxNumIterations + mNumEnergySolves
                     || ( ! mForceNewton
                          && ( mEpsilon > 1E1 ? mDivergenceStrikes + 1 : 0 ) >= 3
                          && mIteration + 1 > mMinNumIterations ) ) ;

            // trip flags: did a thermal body run, and was the
            // thermal state co-certified at the committed magnetic state
            bool tSolvedThermal    = false ;
            bool tThermalCertified = false ;

            // a latched stall makes further thermal work pointless — without
            // this clause the stalled floor would keep taking bodies and the
            // no-body exit below could never fire
            const bool tUpdateThermal = mKernel2 != nullptr
                && mEpsilon < mThermalUpdateGate
                && ! tMagneticDoomed
                && ! mThermalStalled ;

            if( tUpdateThermal )
            {
                const SolverAlgorithm tAlgorithmT0 = mEquation2->algorithm() ;

                // Restart on Picard after a freeze because the state moved while thermal was
                // frozen. Escalation keeps Newton running above the switch when Picard has
                // stalled there.
                if ( mAlgorithmThermal == SolverAlgorithm::NewtonRaphson
                     && ! mJustPicard2
                     && ( mForceNewton2
                          || ( mEpsilon2 < mEpsilonSwitch2 && mIteration2 > 1 ) )
                     && ! mThermalFrozen )
                {
                    if ( mEquation2->algorithm() == SolverAlgorithm::Picard )
                    {
                        // damped Newton entry on the first promotion only,
                        // cf. the magnetic flip in iterate_coupled
                        real tDamp2 = mFirstFlip2 ? 0.5 : 1.0 ;
                        mOmegaNewton2 = std::clamp( tDamp2 * mOmegaPicard2, mOmegaMin2, mOmegaMax2 );
                        mFirstFlip2 = false ;

                        // re-anchor the thermal watchdog on the promotion,
                        // cf. the magnetic flip
                        mBestEpsilon2 = mEpsilon2 ;
                        mBestEpsilonIteration2 = mIteration2 ;
                    }
                    mEquation2->set_algorithm( SolverAlgorithm::NewtonRaphson );
                }
                else
                {
                    // The demotion band keeps partition-order roundoff at the promotion threshold
                    // from switching the algorithm back to Picard.
                    const bool tKeepNewton2 =
                           mEquation2->algorithm() == SolverAlgorithm::NewtonRaphson
                        && mAlgorithmThermal == SolverAlgorithm::NewtonRaphson
                        && ! mJustPicard2
                        && ! mThermalFrozen
                        && mEpsilon2 < 10.0 * mEpsilonSwitch2 ;

                    if ( ! tKeepNewton2 )
                    {
                        if ( mEquation2->algorithm() == SolverAlgorithm::NewtonRaphson && ! mFirstFlip2 )
                        {
                            mOmegaPicard2 = std::clamp( mOmegaNewton2, mOmegaMin2, mOmegaMax2 );
                        }
                        mEquation2->set_algorithm( SolverAlgorithm::Picard );
                    }
                }
                if ( mJustPicard2 )
                {
                    mEquation2->set_algorithm( SolverAlgorithm::Picard ) ;
                }
                mThermalFrozen = false ;

                if ( mEquation2->algorithm() != tAlgorithmT0 )
                {
                    // the algorithm changed: the thermal mixing history is void
                    this->anderson_clear_thermal() ;

                    // chatter guard, behind the demotion band above: a
                    // residual that still crosses the band every few iterates
                    // flips the algorithm. The third demotion within one
                    // attempt latches Picard for the rest of it.
                    if ( tAlgorithmT0 == SolverAlgorithm::NewtonRaphson
                         && ++mThermalFlipCount >= 3 )
                    {
                        mJustPicard2 = true ;
                    }
                }

                // bind the relaxation store of the ACTIVE thermal algorithm
                tOmega2Ptr = mEquation2->algorithm() == SolverAlgorithm::Picard ?
                    & mOmegaPicard2 : & mOmegaNewton2 ;
                *tOmega2Ptr = std::clamp( *tOmega2Ptr, mOmegaMin2, mOmegaMax2 ) ;
                mEquation2->set_omega( *tOmega2Ptr );
                tOmega2 = *tOmega2Ptr ;

                mEpsilon20 = mEpsilon2 ;

                // ---------- THERMAL HEAD ----------
                // Gauss-Seidel position preserved: assembled at the CURRENT
                // state after any magnetic body this trip.
                mKernel2->dofmgr()->compute_jacobian_and_rhs();

                this->dump_system_if_requested( mKernel2->dofmgr(), "thermal",
                                                mDumpCountThermal );

                mKernel2->dofmgr()->compute_residual();

                const real tEpsilonTHead    = mKernel2->dofmgr()->residual( mIteration2 );
                const real tEpsilonTHeadAbs = mKernel2->dofmgr()->absolute_residual();

                if ( std::isnan( tEpsilonTHead ) )
                {
                    this->reset_attempt( ResetReason::NaN ) ;
                    return ;
                }

                if ( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    this->print_line_thermal( tEpsilonTHead, tOmega2 );
                }

                const bool tConvergedT = tEpsilonTHead    <= mRelativeEpsilonTarget2
                                      || tEpsilonTHeadAbs <= mAbsoluteEpsilonTarget2 ;

                const bool tSolveT = ( ! tConvergedT )
                                  || mIteration2 < mMinNumIterations2 ;

                if ( ! tSolveT )
                {
                    // co-certificate: thermal measured at the very state the
                    // magnetic head certified this trip
                    mEpsilon2    = tEpsilonTHead ;
                    mEpsilonAbs2 = tEpsilonTHeadAbs ;
                    tThermalCertified = true ;
                }
                else
                {

                tSolvedThermal = true ;

                mKernel2->dofmgr()->solve_from_residual();

                // soft thermal solver failure: cut the timestep
                // ( cf. the magnetic line search above )
                if ( mKernel2->dofmgr()->solve_failed() )
                {
                    BELFEM_ERROR( mHaveCertifiedState || ++mSolverFailCount < 8,
                        "thermal solver failed on %u consecutive timestep attempts - the cause is in the solver messages above ( e.g. a singular system, non-convergence, or repeated workspace exhaustion )",
                        ( unsigned int ) mSolverFailCount );
                    this->reset_attempt( ResetReason::SolverFailure ) ;
                    return ;
                }

                mEpsilon2 = mKernel2->dofmgr()->residual( mIteration2 );
                mEpsilonAbs2 = mKernel2->dofmgr()->absolute_residual();

                // COND1 / COND2 of the thermal system, cf. the magnetic capture above
                if ( mIteration2 == 0 )
                {
                    this->capture_conditioning_thermal() ;
                }

                // thermal stagnation exit: with the magnetic system converged
                // and the thermal residual bit-flat, further iterations change
                // nothing -- the loop would otherwise grind to the iteration
                if ( mCircuitStatus == CircuitStatus::Solved
                     && ( mEpsilon <= mRelativeEpsilonTarget
                          || mEpsilonAbs <= mAbsoluteEpsilonTarget )
                     && mEpsilon2 > mRelativeEpsilonTarget2
                     && std::abs( std::log10( mEpsilon2 )
                                - std::log10( mEpsilon20 ) ) < 0.001 )
                {
                    ++mThermalFlatCount ;

                    // Two flat iterates can indicate that Picard has stalled away from a root.
                    // Try Newton before the stall warning, which still applies if escalation is
                    // unavailable or the residual stays flat.
                    if ( mThermalFlatCount >= 2 )
                    {
                        this->try_escalate_thermal_to_newton() ;
                    }

                    if ( mThermalFlatCount >= 5 && ! mThermalStalled )
                    {
                        mThermalStalled = true ;
                        this->print_thermal_stall_warning() ;
                    }
                }
                else
                {
                    mThermalFlatCount = 0 ;
                }

                // no accept/reject loop on the thermal solve: every iterate
                // is accepted, so the staged pair commits right away
                this->anderson_commit_thermal() ;

                // thermal iterates in lockstep with the magnetic kernel here,
                // so its counter must advance too -- otherwise the tThermalReset
                // guard below compares a frozen mIteration2 == 0 against
                // mMinNumIterations2 and never fires ( reset per timestep in
                // initialize_timestep / reset_timestep )
                ++mIteration2 ;

                // progress watchdog on the thermal residual: catches the slow
                // monotone creep at the relaxation floor ( ts15 ) that never
                // trips the eps2 > 1E1 divergence rule
                if ( this->watchdog_thermal( tOmega2 ) )
                {
                    this->reset_attempt( ResetReason::Watchdog ) ;
                    return ;
                }

                } // end thermal body ( tSolveT )
            }
            else if ( mKernel2 != nullptr )
            {
                // remember the freeze so the next thermal solve restarts
                // on Picard; the state keeps moving while thermal is frozen,
                // so the thermal mixing history dies with the freeze
                if ( ! mThermalFrozen )
                {
                    this->anderson_clear_thermal() ;
                }
                mThermalFrozen = true ;

                // flat evidence must not carry across a freeze: the state
                // moves while thermal is frozen
                mThermalFlatCount = 0 ;
            }

            // a no-body trip whose head(s) met tolerance commits exactly the
            // measured state: magnetic certified above, thermal co-certified
            // this trip, absent, or explicitly accepted at a latched stall
            // ( the stall acceptance is UNCERTIFIED and says so )
            const bool tThermalDone =
                   mKernel2 == nullptr
                || tThermalCertified
                || mThermalStalled ;

            if ( ( ! tSolveM ) && tThermalDone )
            {
                this->print_energy_warning() ;
                if ( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    // same 20/25/24 column geometry as print_header
                    std::cout << "   ├────────────────────┬─────────────────────────┬────────────────────────┤" << std::endl ;
                    if ( mKernel2 != nullptr && mThermalStalled && ! tThermalCertified )
                    {
                        std::cout << sprint( "   │ accepted at stall  │  magnetic : %10.3e  │  thermal : %10.3e  │",
                            mEpsilon, mEpsilon2 ) << std::endl ;
                    }
                    else if ( mKernel2 != nullptr )
                    {
                        std::cout << sprint( "   │ timestep succeeded │  magnetic : %10.3e  │  thermal : %10.3e  │",
                            mEpsilon, mEpsilon2 ) << std::endl ;
                    }
                    else
                    {
                        std::cout << sprint( "   │ timestep succeeded │  magnetic : %10.3e  │  energy  : %10.3e  │",
                            mEpsilon, mEnergyShare ) << std::endl ;
                    }

                    // the section is NOT closed here: print_footer() adds the
                    // physics row to it, which it can only do once finalize()
                    // has run the postprocessor
                    mBoxSectionOpen = true ;
                }
                mTripExit = true ;
                return ;
            }

            // deadlock guard: magnetic certified but thermal
            // neither runnable nor stalled — nothing can advance, and a
            // silent spin here would be the exact silent-failure class
            BELFEM_ERROR( tSolveM || mKernel2 == nullptr
                          || tUpdateThermal || mThermalStalled,
                "coupled loop deadlock: magnetic certified ( eps = %g ) but the thermal update is gated ( thermal update gate = %g ) - review the deck's gate",
                ( double ) mEpsilon,
                ( double ) mThermalUpdateGate );

            if ( tSolveM )
            {
                // increment iteration counter ( a BODY count )
                ++mIteration ;
            }

            if ( tSolveM )
            {
                // remember this residual (in dB) for the stagnation guard
                mResidualHistory.push( 10. * std::log10( mEpsilon ) ) ;
            }

            // The three-strike rule gives Picard time to damp a transient overshoot.
            // Recovering from stalled Picard can take several damped Newton steps to bring
            // the residual below +10 dB, so escalation is exempt from that rule.
            if ( tSolveM )
            {
                mDivergenceStrikes = mEpsilon > 1E1 ? mDivergenceStrikes + 1 : 0 ;
            }
            const bool tMagneticDiverged = ! mForceNewton
                && mDivergenceStrikes >= 3 && mIteration > mMinNumIterations ;
            // a skip trip runs no magnetic body: its counters and residual
            // describe the last body, so magnetic reset verdicts are only
            // rendered on body trips ( the magnetic budget must
            // not burn on idle certification trips )
            const bool tMagneticReset = tSolveM
                && ( mIteration > mMaxNumIterations + mNumEnergySolves
                     || tMagneticDiverged
                     || std::isnan( mEpsilon ) ) ;
            // The thermal budget must allow magnetic convergence even when both counters
            // advance together. Keep the magnetic tolerance latch for this attempt because
            // later thermal updates can perturb a magnetic field that has met its target.
            if ( mCircuitStatus == CircuitStatus::Solved
                 && ( mEpsilon <= mRelativeEpsilonTarget
                      || mEpsilonAbs <= mAbsoluteEpsilonTarget ) )
            {
                mMagneticHitTarget = true ;
            }
            const bool tThermalBudgetSpent = tUpdateThermal
                && mIteration2 > mMaxNumIterations2
                && mMagneticHitTarget
                && mEpsilon2    > mRelativeEpsilonTarget2
                && mEpsilonAbs2 > mAbsoluteEpsilonTarget2
                && ! mThermalStalled
                && mThermalFlatCount == 0 ;
            const bool tThermalReset = mKernel2 != nullptr
                && ( tThermalBudgetSpent
                     || ( mEpsilon2 > 1E1 && mIteration2 > mMinNumIterations2 )
                     || std::isnan( mEpsilon2 ) ) ;
            if( tMagneticReset || tThermalReset )
            {
                // Magnetic Picard breakdown: try the Newton tangent once before cutting Δt.
                // A NaN, an exhausted iteration budget, or a thermal-driven reset cannot be
                // rescued this way, so those fall straight through to reset_timestep().
                if ( tMagneticReset && ! tThermalReset
                     && mIteration <= mMaxNumIterations + mNumEnergySolves
                     && ! std::isnan( mEpsilon )
                     && this->try_escalate_to_newton() )
                {
                    // escalated to Newton; keep iterating this timestep at the current Δt
                }
                else
                {
                    this->reset_attempt( ResetReason::Budget ) ;
                    return;
                }
            }

            // stagnation guard: cut the timestep if Picard has stalled ( Newton falls back
            // to Picard internally; see magnetic_stagnation_forces_reset ).
            // Both guards judge magnetic BODY progress — idle certification
            // trips must neither feed nor trigger them
            if ( tSolveM && this->magnetic_stagnation_forces_reset() )
            {
                this->reset_attempt( ResetReason::Stall ) ;
                return;
            }

            // progress watchdog: no new residual minimum within the window
            // while still far from tolerance ( catches omega-sawtooth limit
            // cycles the flat-band guard cannot see, cf. ts15 )
            if ( tSolveM && this->watchdog_magnetic( tOmega ) )
            {
                this->reset_attempt( ResetReason::Watchdog ) ;
                return;
            }

            // ( the mEpsilonFirst capture that lived here was a write-only
            // relic of the pre-iteration-count timestep controller )
            if ( tSolveM && mIteration > 1 )
            {
                // evaluate the streak after every accepted iterate, not only improving ones, so an
                // accepted wobble breaks it
                if ( tRanNewton
                     && tBacktracks == 0
                     && mEpsilon < 0.5 * mEpsilon0 )
                {
                    ++mNewtonTrustStreak ;
                }
                else
                {
                    mNewtonTrustStreak = 0 ;
                }

                if( mEpsilon < mEpsilon0 )
                {
                    mNumIterationsDiv = 0;
                    // Keep relaxation growth active with Anderson mixing. Repeated decay without
                    // growth can pin omega at the floor and starve the mixed step of its beta*r
                    // term.
                    real tGrowth = mBeta  + mGamma * 2./ constant::pi * std::atan( ( mEpsilon0 - mEpsilon ) / mEpsilon0 ) ;

                    // A single first-trial contraction near a residual floor can be misleading.
                    // Use consecutive contractions to justify geometric recovery of omega.
                    // Distance to target alone cannot distinguish slow recovery from a stall.
                    if ( mNewtonTrustStreak >= 2 )
                    {
                        tGrowth = 2.0 ;
                    }

                    tOmega *= tGrowth ;
                }
                else if ( mEpsilon < ( 1.0 + mOmegaNoiseBand ) * mEpsilon0 )
                {
                    // neutral band: a wobble at the residual noise floor is
                    // not divergence — hold omega and the divergence counter.
                    // Without this, improvement at a floored residual is a
                    // coin flip and the strict-decrease rule collapses omega
                    // to the floor ( see mOmegaNoiseBand )
                }
                else
                {
                    mNumIterationsDiv+=1 ;
                    if (mNumIterationsDiv >= mMaxNumIterationsDiv)
                    {
                        //Reset the relaxation if we are diverging for more than a certain number of iterations
                        tOmega = mOmega0 ;
                    }
                    else
                    {
                        tOmega *= mAlpha ;
                    }
                }
                tOmega = std::max( std::min( tOmega, mOmegaMax ), mOmegaMin );

            }

            // Adapt the relaxation of the thermal algorithm that actually ran, including
            // when the magnetic solve was skipped. A frozen thermal update would use a
            // stale residual pair.
            if ( tSolvedThermal && tOmega2Ptr != nullptr )
            {
                real & tOmegaT = *tOmega2Ptr ;
                if( mEpsilon2 < mEpsilon20 )
                {
                    // growth stays active,
                    // see the magnetic block for the rationale
                    tOmegaT *= mBeta  + mGamma * 2./ constant::pi * std::atan( ( mEpsilon20 - mEpsilon2 ) / mEpsilon20 ) ;
                }
                else if ( mEpsilon2 < ( 1.0 + mOmegaNoiseBand ) * mEpsilon20 )
                {
                    // neutral band, cf. the magnetic block: a converged
                    // thermal residual wobbling on roundoff must not
                    // grind omega2 to the floor
                }
                else
                {
                    tOmegaT *= mAlpha ;
                }
                tOmegaT = std::max( std::min( tOmegaT, mOmegaMax2 ), mOmegaMin2 );
            }
        }

        void
        Controller::solve_magnetic()
        {
            // certified exit, segregated magnetic loop: one call per
            // timestep. Each trip head-measures the committed state; the
            // trip exits certified, resets, or takes exactly one body
            mTripExit = false ;

            this->publish_fixed_dofs( mKernel, mMinNumIterations );

            while ( true )
            {
                this->iterate_magnetic() ;

                if ( mReset || mTripExit )
                {
                    return ;
                }
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::publish_fixed_dofs( Kernel * aKernel, const uint aMinNumIterations )
        {
            // a step with zero required iterations can skip the solve that writes the fixed values
            if ( aKernel != nullptr && aMinNumIterations == 0 )
            {
                aKernel->dofmgr()->publish_fixed_dofs() ;
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::solve_thermal()
        {
            // After reset_thermal(), return to the driver's thermal loop. Its next call to
            // initialize_thermal() computes the retry substep and clears mResetThermal.
            mTripExit = false ;
            this->publish_fixed_dofs( mKernel2, mMinNumIterations2 );

            while ( true )
            {
                this->iterate_thermal() ;

                if ( mReset || mResetThermal || mTripExit )
                {
                    return ;
                }
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::iterate_magnetic()
        {
            // remember the old epsilon value
            mEpsilon0 = mEpsilon ;

            // Picard <-> Newton handoff (Messe et al. 2023, Eq. 13) — see
            // iterate_coupled for the rationale.
            const SolverAlgorithm tAlgorithm0 = mEquation->algorithm() ;
            // mForceNewton ( set by try_escalate_to_newton on a Picard breakdown ) pins the
            // solver to Newton regardless of residual magnitude; the normal promotion still
            // fires on its own once the residual drops below mEpsilonSwitch. The mJustPicard
            // exclusion keeps a latched fallback from re-anchoring the watchdog every
            // iterate, cf. iterate_coupled
            if ( mAlgorithm == SolverAlgorithm::NewtonRaphson && ! mJustPicard
                 && ( mForceNewton || ( mEpsilon < mEpsilonSwitch && mIteration > 1 ) ) )
            {
                if ( mEquation->algorithm() == SolverAlgorithm::Picard )
                {
                    // damped Newton entry on the first promotion only,
                    // cf. iterate_coupled
                    real tDamp = mFirstFlip ? 0.5 : 1.0 ;
                    mOmegaNewton = std::clamp( tDamp * mOmegaPicard, mOmegaMin, mOmegaMax );
                    mFirstFlip = false ;

                    // re-anchor the progress watchdog on the promotion,
                    // cf. iterate_coupled
                    mBestEpsilon = mEpsilon ;
                    mBestEpsilonIteration = mIteration ;
                }
                mEquation->set_algorithm( SolverAlgorithm::NewtonRaphson );
            }
            else
            {
                if ( mEquation->algorithm() == SolverAlgorithm::NewtonRaphson && ! mFirstFlip )
                {
                    mOmegaPicard = std::clamp( mOmegaNewton, mOmegaMin, mOmegaMax );
                    mNewtonTrustStreak = 0 ;   // MIT-3a: ordinary demotion voids it
                }
                mEquation->set_algorithm( SolverAlgorithm::Picard );
            }
            if ( mJustPicard )
            {
                mEquation->set_algorithm( SolverAlgorithm::Picard ) ;
            }
            if ( mEquation->algorithm() != tAlgorithm0 )
            {
                mResidualHistory.clear() ;
                this->anderson_clear_magnetic() ;
            }

            real & tOmega = mEquation->algorithm() == SolverAlgorithm::Picard ? mOmegaPicard : mOmegaNewton ;

            // set relaxation parameters ( clamp BEFORE handing to the
            // equation, like the coupled and thermal paths )
            tOmega = std::clamp( tOmega, mOmegaMin, mOmegaMax ) ;
            mEquation->set_omega( tOmega );

            this->reset_dotQ();
            mKernel->dofmgr()->compute_jacobian_and_rhs();
            this->collect_dotQ();

            this->dump_system_if_requested( mKernel->dofmgr(), "magnetic",
                                            mDumpCountMagnetic );

            if ( ! this->solve_circuit() )
            {
                return ;
            }
            this->impose_voltage_bcs();

            mKernel->dofmgr()->compute_residual();
            this->couple_circuit();

            const real tEpsilonHead    = mKernel->dofmgr()->residual( mIteration );
            const real tEpsilonHeadAbs = mKernel->dofmgr()->absolute_residual();

            if ( std::isnan( tEpsilonHead ) )
            {
                this->reset_attempt( ResetReason::NaN ) ;
                return ;
            }

            if ( mCommRank == 0 && gLog.info_level() > 0 )
            {
                this->print_line_magnetic( tEpsilonHead, tOmega );
            }

            const bool tResidualMet = mCircuitStatus == CircuitStatus::Solved
                                   && (   tEpsilonHead    <= mRelativeEpsilonTarget
                                       || tEpsilonHeadAbs <= mAbsoluteEpsilonTarget );
            const bool tConvergedM = this->energy_test( tResidualMet );

            if ( tConvergedM && mIteration >= mMinNumIterations )
            {
                // certified exit: the committed state is the measured state
                mEpsilon    = tEpsilonHead ;
                mEpsilonAbs = tEpsilonHeadAbs ;

                this->print_energy_warning() ;
                if ( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    // same 20/25/24 column geometry as print_header
                    std::cout << "   ├────────────────────┬─────────────────────────┬────────────────────────┤" << std::endl ;
                    // a magnetic-only deck really is done here; with a
                    // thermal kernel the sub-steps still follow
                    std::cout << sprint( "   │ %-18s │  magnetic : %10.3e  │  energy  : %10.3e  │",
                        mKernel2 == nullptr ? "timestep succeeded"
                                            : "magnetic converged",
                        mEpsilon, mEnergyShare ) << std::endl ;

                    // magnetic-only: the footer follows immediately, so the
                    // section stays open for its physics row. With a thermal
                    // kernel the sub-step boxes come in between and this one
                    // has to be closed now
                    if ( mKernel2 == nullptr )
                    {
                        mBoxSectionOpen = true ;
                    }
                    else
                    {
                        std::cout << "   ├────────────────────┴─────────────────────────┴────────────────────────┤" << std::endl ;
                        mBoxSectionOpen = false ;
                    }
                }
                mTripExit = true ;
                return ;
            }

            // ---------- BODY ( the head assembly is consumed here ) ----------
            mKernel->dofmgr()->solve_from_residual();

            // soft solver failure: cut the timestep ( cf. iterate_coupled )
            if ( mKernel->dofmgr()->solve_failed() )
            {
                BELFEM_ERROR( mHaveCertifiedState || ++mSolverFailCount < 8,
                    "linear solver failed on %u consecutive timestep attempts - the cause is in the solver messages above ( e.g. a singular system, non-convergence, or repeated workspace exhaustion )",
                    ( unsigned int ) mSolverFailCount );
                this->reset_attempt( ResetReason::SolverFailure ) ;
                return ;
            }

            mEpsilon = mKernel->dofmgr()->residual( mIteration );
            mEpsilonAbs = mKernel->dofmgr()->absolute_residual();

            // COND1 / COND2 of the magnetic system, cf. iterate_coupled
            if ( mIteration == 0 )
            {
                this->capture_conditioning_magnetic() ;
            }

            // no accept/reject loop here: every iterate is accepted, so the
            // staged Anderson pair commits right away
            this->anderson_commit_magnetic() ;

            ++mIteration ;

            // remember this residual (in dB) for the stagnation guard
            mResidualHistory.push( 10. * std::log10( mEpsilon ) ) ;

            // persistent divergence rule, cf. iterate_coupled: three
            // consecutive iterates above the bar before the cut. The
            // mForceNewton exemption mirrors the coupled path -- escalation
            // must disable the +10 dB exit or the escalated tangent never
            // gets its damped recovery ( cf. try_escalate_to_newton )
            mDivergenceStrikes = mEpsilon > 1E1 ? mDivergenceStrikes + 1 : 0 ;
            if( mIteration > mMaxNumIterations + mNumEnergySolves || ( ( ! mForceNewton && mDivergenceStrikes >= 3 && mIteration > mMinNumIterations ) || std::isnan( mEpsilon ) ) )
            {
                // Magnetic Picard breakdown: try the Newton tangent once before cutting Δt
                // ( see try_escalate_to_newton ). NaN / exhausted-budget cases fall through.
                if ( mIteration <= mMaxNumIterations + mNumEnergySolves
                     && ! std::isnan( mEpsilon )
                     && this->try_escalate_to_newton() )
                {
                    // escalated to Newton; keep iterating this timestep at the current Δt
                }
                else
                {
                    this->reset_attempt( ResetReason::Budget ) ;
                    return;
                }
            }

            // stagnation guard: cut the timestep if Picard has stalled ( Newton falls back
            // to Picard internally; see magnetic_stagnation_forces_reset ).
            if ( this->magnetic_stagnation_forces_reset() )
            {
                this->reset_attempt( ResetReason::Stall ) ;
                return;
            }

            // progress watchdog: no new residual minimum within the window
            // while still far from tolerance ( catches omega-sawtooth limit
            // cycles the flat-band guard cannot see, cf. ts15 )
            if ( this->watchdog_magnetic( tOmega ) )
            {
                this->reset_attempt( ResetReason::Watchdog ) ;
                return;
            }

            // ( dead mEpsilonFirst write removed )
            if ( mIteration > 1 )
            {
                if( mEpsilon < mEpsilon0 )
                {
                    mNumIterationsDiv = 0;
                    // Keep relaxation growth active with Anderson mixing for the same reason as in
                    // iterate_coupled().
                    tOmega *= mBeta  + mGamma * 2./ constant::pi * std::atan( ( mEpsilon0 - mEpsilon ) / mEpsilon0 ) ;
                }
                else if ( mEpsilon < ( 1.0 + mOmegaNoiseBand ) * mEpsilon0 )
                {
                    // neutral band, cf. iterate_coupled: a noise-floor wobble
                    // holds omega and the divergence counter
                }
                else
                {
                    mNumIterationsDiv+=1 ;
                    if (mNumIterationsDiv >= mMaxNumIterationsDiv)
                    {
                        //Reset the relaxation if we are diverging for more than a certain number of iterations
                        tOmega = mOmega0 ;
                    }
                    else
                    {
                        tOmega *= mAlpha ;
                    }
                }
                tOmega = std::max( std::min( tOmega, mOmegaMax ), mOmegaMin );
            }
        }

        void
        Controller::reset_dotQ()
        {
            mMesh->global_variable( "dotQ" )->value() = 0.0 ;
        }

        void
        Controller::collect_dotQ()
        {
            // collect dotQ from the other procs
            if ( mCommSize > 1 )
            {
                if ( mCommRank == 0 )
                {
                    Vector< real > tDotQ( mCommSize, 0.0 );
                    collect( tDotQ, mMesh->global_variable( "dotQ" )->value() );
                    mMesh->global_variable( "dotQ" )->value() = sum ( tDotQ );
                }
                else
                {
                    send( mMesh->global_variable( "dotQ" )->value() );
                }
                comm_barrier();
            }
        }

        void
        Controller::iterate_thermal()
        {
            // remember the old epsilon value
            mEpsilon20 = mEpsilon2 ;

            // Picard <-> Newton handoff (Messe et al. 2023, Eq. 13) — thermal.
            // (No ShiftRegister stagnation guard on the thermal path yet; see iterate_coupled
            // for the magnetic version.)
            const SolverAlgorithm tAlgorithmT0 = mEquation2->algorithm() ;
            if ( mAlgorithmThermal == SolverAlgorithm::NewtonRaphson && ! mJustPicard2
                 && mEpsilon2 < mEpsilonSwitch2 && mIteration2 > 1 )
            {
                if ( mEquation2->algorithm() == SolverAlgorithm::Picard )
                {
                    // damped Newton entry on the first promotion only,
                    // cf. the magnetic flip in iterate_coupled
                    real tDamp2 = mFirstFlip2 ? 0.5 : 1.0 ;
                    mOmegaNewton2 = std::clamp( tDamp2 * mOmegaPicard2, mOmegaMin2, mOmegaMax2 );
                    mFirstFlip2 = false ;

                    // re-anchor the thermal watchdog on the promotion,
                    // cf. iterate_coupled
                    mBestEpsilon2 = mEpsilon2 ;
                    mBestEpsilonIteration2 = mIteration2 ;
                }
                mEquation2->set_algorithm( SolverAlgorithm::NewtonRaphson );
            }
            else
            {
                if ( mEquation2->algorithm() == SolverAlgorithm::NewtonRaphson && ! mFirstFlip2 )
                {
                    mOmegaPicard2 = std::clamp( mOmegaNewton2, mOmegaMin2, mOmegaMax2 );
                }
                mEquation2->set_algorithm( SolverAlgorithm::Picard );
            }
            if ( mJustPicard2 )
            {
                mEquation2->set_algorithm( SolverAlgorithm::Picard ) ;
            }
            if ( mEquation2->algorithm() != tAlgorithmT0 )
            {
                // the algorithm changed: the thermal mixing history is void
                this->anderson_clear_thermal() ;
            }

            real & tOmega = mEquation2->algorithm() == SolverAlgorithm::Picard ? mOmegaPicard2 : mOmegaNewton2 ;
            tOmega = std::clamp( tOmega, mOmegaMin2, mOmegaMax2 ) ;

            mEquation2->set_omega( tOmega );
            mKernel2->dofmgr()->compute_jacobian_and_rhs();

            this->dump_system_if_requested( mKernel2->dofmgr(), "thermal",
                                            mDumpCountThermal );

            mKernel2->dofmgr()->compute_residual();

            const real tEpsilonTHead    = mKernel2->dofmgr()->residual( mIteration2 );
            const real tEpsilonTHeadAbs = mKernel2->dofmgr()->absolute_residual();

            if ( std::isnan( tEpsilonTHead ) )
            {
                if ( mCouplingFactor > 20.0 )
                {
                    mCouplingFactor = 20 ;
                    this->reset_timestep( ResetReason::NaN ) ;
                }
                else
                {
                    this->reset_thermal() ;
                }
                return ;
            }

            if ( mCommRank == 0 && gLog.info_level() > 0 )
            {
                this->print_line_thermal( tEpsilonTHead, tOmega );
            }

            const bool tConvergedT = tEpsilonTHead    <= mRelativeEpsilonTarget2
                                  || tEpsilonTHeadAbs <= mAbsoluteEpsilonTarget2 ;

            if ( tConvergedT && mIteration2 >= mMinNumIterations2 )
            {
                // certified exit: the committed state is the measured state
                mEpsilon2    = tEpsilonTHead ;
                mEpsilonAbs2 = tEpsilonTHeadAbs ;

                if ( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    // same 20/25/24 column geometry as print_header
                    std::cout << "   ├────────────────────┬─────────────────────────┬────────────────────────┤" << std::endl ;
                    std::cout << sprint( "   │ substep succeeded  │                         │  thermal : %10.3e  │",
                        mEpsilon2 ) << std::endl ;
                    std::cout << "   ├────────────────────┴─────────────────────────┴────────────────────────┤" << std::endl ;
                    mBoxSectionOpen = false ;
                }
                mTripExit = true ;
                return ;
            }

            // ---------- BODY ( the head assembly is consumed here ) ----------
            mKernel2->dofmgr()->solve_from_residual();

            // soft thermal solver failure: mirror the divergence reset logic
            if ( mKernel2->dofmgr()->solve_failed() )
            {
                BELFEM_ERROR( ++mSolverFailCount < 8,
                    "thermal solver failed on %u consecutive timestep attempts - the cause is in the solver messages above ( e.g. a singular system, non-convergence, or repeated workspace exhaustion )",
                    ( unsigned int ) mSolverFailCount );
                if ( mCouplingFactor > 20.0 )
                {
                    mCouplingFactor = 20 ;
                    this->reset_timestep( ResetReason::SolverFailure ) ;
                }
                else
                {
                    this->reset_thermal() ;
                }
                return ;
            }

            mEpsilon2 = mKernel2->dofmgr()->residual( mIteration2 );
            mEpsilonAbs2 = mKernel2->dofmgr()->absolute_residual();

            // COND1 / COND2 of the thermal system, cf. iterate_coupled
            if ( mIteration2 == 0 )
            {
                this->capture_conditioning_thermal() ;
            }

            // no accept/reject loop here: the staged pair commits right away
            this->anderson_commit_thermal() ;

            ++mIteration2 ;

            if( mIteration2 > mMaxNumIterations2 || ((mEpsilon2 > 1E1 && mIteration2 > mMinNumIterations2) || std::isnan( mEpsilon2 ) ) )
            {
                if ( mCouplingFactor > 20.0 )
                {
                    mCouplingFactor = 20 ;
                    this->reset_timestep( ResetReason::Budget ) ;
                }
                else
                {
                    this->reset_thermal() ;
                }
                return;
            }
            // progress watchdog: same consequence as the divergence rule above
            if ( this->watchdog_thermal( tOmega ) )
            {
                if ( mCouplingFactor > 20.0 )
                {
                    mCouplingFactor = 20 ;
                    this->reset_timestep( ResetReason::Watchdog ) ;
                }
                else
                {
                    this->reset_thermal() ;
                }
                return;
            }

            if ( mIteration2 > 2  && std::abs( std::log10(mEpsilon20)-std::log10(mEpsilon2) ) < BELFEM_EPSILON ) //If convergence stagnates, latch to Picard for the rest of the timestep
            {
                mJustPicard2 = true ;
                if ( mEquation2->algorithm() != SolverAlgorithm::Picard )
                {
                    // demoting outside the handoff: the history is void
                    this->anderson_clear_thermal() ;
                }
                mEquation2->set_algorithm( SolverAlgorithm::Picard ) ;
            }

            // ( dead mEpsilonFirst2 write removed )
            if ( mIteration2 > 1 )
            {
                if( mEpsilon2 < mEpsilon20 )
                {
                    mNumIterationsDiv = 0;
                    // growth stays active,
                    // see iterate_coupled for the rationale
                    tOmega *= mBeta  + mGamma * 2./ constant::pi * std::atan( ( mEpsilon20 - mEpsilon2 ) / mEpsilon20 ) ;
                }
                else if ( mEpsilon2 < ( 1.0 + mOmegaNoiseBand ) * mEpsilon20 )
                {
                    // neutral band, cf. iterate_coupled: a noise-floor wobble
                    // holds omega and the divergence counter
                }
                else
                {
                    mNumIterationsDiv+=1 ;
                    if (mNumIterationsDiv >= mMaxNumIterationsDiv)
                    {
                        //Reset the relaxation if we are diverging for more than a certain number of iterations
                        tOmega = mOmega0 ;
                    }
                    else
                    {
                        tOmega *= mAlpha ;
                    }
                }
                tOmega = std::max( std::min( tOmega, mOmegaMax2 ), mOmegaMin2 );
            }
        }

        void Controller::reset_timestep( const ResetReason aReason )
        {
            --mRunningTimeStep ;
            mReset = true ;

            // MIT-3a: a rejected step's Newton contractions are not evidence
            // for the retry -- the retry solves a DIFFERENT problem ( smaller
            // Delta t ), and carrying the streak would let the first
            // qualifying step of the retry double omega immediately
            mNewtonTrustStreak = 0 ;

            // Carry the magnetic under-relaxation into a retry above 0 dB to avoid renewed
            // divergence. The recovery branch grows omega as the residual drops.
            if ( mEpsilon > 1.0 )
            {
                mOmegaPicard = std::max( std::min( mOmegaPicard, mOmegaNewton ), mOmegaMin );
                mOmegaNewton = mOmegaPicard ;
            }
            else
            {
                mOmegaPicard = mOmega0 ;
                mOmegaNewton = mOmega0 ;
            }
            mEquation->reset_fields() ;
            if ( mEquation2 != nullptr )
            {
                mOmegaPicard2 = 1.0 ;
                mOmegaNewton2 = 1.0 ;

                // the thermal equation may have shifted several sub-steps
                // within this magnetic step; reset_fields would only reverse
                // the last one, so restore the step-start savepoint instead
                mEquation2->restore_savepoint() ;
            }

            // Restoring fields leaves the failed iterate in the degrees of freedom, which
            // supply x for the Picard residual r = A*x - b. Seed them from the restored
            // fields so a non-finite iterate cannot carry into the retry.
            mKernel->dofmgr()->seed_dof_values() ;
            if ( mKernel2 != nullptr )
            {
                mKernel2->dofmgr()->seed_dof_values() ;
            }
            mIteration = 0 ;
            mIteration2 = 0 ;

            // re-arm the first-promotion latches: reset_timestep() must be self-contained
            mFirstFlip  = true ;
            mFirstFlip2 = true ;

            // re-arm the thermal stagnation exit
            mThermalFlatCount = 0 ;
            mThermalStalled   = false ;
            mEpsilonAbs       = BELFEM_REAL_MAX ;
            mEpsilonAbs2      = BELFEM_REAL_MAX ;

            // the rejected attempt's magnetic-hit-target evidence does not
            // carry to the retry ( it solves a different problem )
            mMagneticHitTarget = false ;
            this->reset_energy_test() ;

            // the abandoned residuals must not leak into the next attempt
            mResidualHistory.clear() ;
            mDivergenceStrikes = 0 ;

            // neither must the Anderson mixing history and the divergence
            // bookkeeping of the failed attempt
            this->anderson_clear_magnetic() ;
            this->anderson_clear_thermal() ;
            mNumIterationsDiv = 0 ;
            mThermalFlipCount = 0 ;
            mBestEpsilon  = BELFEM_REAL_MAX ;
            mBestEpsilon2 = BELFEM_REAL_MAX ;
            mWatchdogOmegaPrev  = BELFEM_QUIET_NAN ;
            mWatchdogOmegaPrev2 = BELFEM_QUIET_NAN ;
            mBestEpsilonIteration  = 0 ;
            mBestEpsilonIteration2 = 0 ;

            if( mCommRank == 0 && gLog.info_level() > 0 )
            {
                std::cout << "   └───────────────────────────────────────────────────────────────────────┘"<< std::endl ;
            }

            // if the next attempt would not be shorter, raise the iteration budgets instead.
            // The next accepted step restores them
            mTime = mTime0 ;
            // a step can be shorter than the minimum: a rejection must not lengthen it
            mDeltaTimeWish = std::max( 0.5 * mDeltaTime, std::min( mDeltaTimeMin, mDeltaTime ) );
            mIsRetry = true ;
            mCornerRecovery = false ;
            const real tNextStep = this->next_timestep() ;

            // the slack keeps rounding in the division from counting as a shorter step
            if ( tNextStep >= ( 1.0 - gTimestepGridSlack ) * mDeltaTime )
            {
                // the retry count and the budgets must be the same on every rank
                ++mFloorRetries ;

                BELFEM_ERROR( mCircuitStatus == CircuitStatus::Solved
                              || mMaxFloorRetries == 0
                              || mFloorRetries <= mMaxFloorRetries,
                    "the floor retry limit ( %u ) is exhausted: the circuit %s\n"
                    "       at the timestep %.3e s: %s\n"
                    "       Results up to the last save point are on disk.",
                    ( unsigned int ) mMaxFloorRetries,
                    mCircuitStatus == CircuitStatus::Failed ? "could not be solved" : "did not converge",
                    ( double ) tNextStep,
                    mCommRank == 0 && mCircuit != nullptr ? mCircuit->defect_report().c_str() : "see rank 0" );

                BELFEM_ERROR( mMaxFloorRetries == 0
                              || mFloorRetries <= mMaxFloorRetries,
                    "the floor retry limit ( %u ) is exhausted: the timestep stayed\n"
                    "       at %.3e s ( minimum %.3e s ) with the iteration budgets\n"
                    "       raised up to %ux the deck values, and the nonlinear residual\n"
                    "       still does not respond to the timestep size.\n"
                    "       Results up to the last save point are on disk.\n"
                    "       Diagnose with 'compute conditioning : true' in the solver\n"
                    "       section ( a residual floor near kappa * machine epsilon is a\n"
                    "       conditioning limit, not a timestep one ), accept a floored\n"
                    "       residual with 'absolute tolerance' in the nonlinear section,\n"
                    "       or set 'floor retries : 0' to keep retrying indefinitely.",
                    ( unsigned int ) mMaxFloorRetries,
                    ( double ) tNextStep,
                    ( double ) mDeltaTimeMin,
                    ( unsigned int ) mFloorEscalationCap );
                uint tFactor = 1 ;
                for ( uint k = 0; k < mFloorRetries
                                  && tFactor < mFloorEscalationCap; ++k )
                {
                    tFactor *= 2 ;
                }
                mMaxNumIterations  = mMaxNumIterationsDeck  * tFactor ;
                mMaxNumIterations2 = mMaxNumIterations2Deck * tFactor ;
                mWatchdogWindow    = mWatchdogWindowDeck    * tFactor ;
                mWatchdogWindow2   = mWatchdogWindow2Deck   * tFactor ;

                // a raised budget does not help if the stall guard ends the attempt with iterations left
                if ( aReason == ResetReason::Stall )
                {
                    mStallSuspended = true ;
                }

                if ( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    std::cout << "   ┌───────────────────────────────────────────────────────────────────────┐" << std::endl ;
                    std::cout << sprint( "   │%-71s│",
                        " WARNING: the minimum timestep rules out a shorter attempt" ) << std::endl ;
                    string tLine = sprint(
                        " raising the iteration budget to %u ( %u x deck value )",
                        ( unsigned int ) mMaxNumIterations,
                        ( unsigned int ) tFactor );
                    std::cout << sprint( "   │%-71s│", tLine.c_str() ) << std::endl ;

                    tLine = mMaxFloorRetries == 0 ?
                        sprint( " floor retry %u ( no limit set )",
                            ( unsigned int ) mFloorRetries ) :
                        sprint( " floor retry %u of %u before the run stops",
                            ( unsigned int ) mFloorRetries,
                            ( unsigned int ) mMaxFloorRetries );
                    std::cout << sprint( "   │%-71s│", tLine.c_str() ) << std::endl ;
                    if ( aReason == ResetReason::Stall )
                    {
                        std::cout << sprint( "   │%-71s│",
                            " stall guard suspended: it cut the attempt at the floor" ) << std::endl ;
                    }
                    else if ( mStallSuspended )
                    {
                        std::cout << sprint( "   │%-71s│",
                            " stall guard stays suspended for the floor regime" ) << std::endl ;
                    }
                    std::cout << sprint( "   │%-71s│",
                        " hint: an 'absolute tolerance' accepts a floored residual" ) << std::endl ;
                    std::cout << "   └───────────────────────────────────────────────────────────────────────┘" << std::endl ;
                }
            }

            if( mCommRank == 0 && gLog.info_level() > 0 )
            {
                // +1: reset_timestep decremented mRunningTimeStep at entry,
                // so the ATTEMPTED step — the one whose header the reader
                // just saw — is one above the counter here
                // same 20/25/24 column geometry as print_header, so a
                // rejection reads as the twin of the header it follows
                std::cout << "   ┌────────────────────┬─────────────────────────┬────────────────────────┐" << std::endl ;
                std::cout << sprint(
                    "   │ timestep rejected  │  retrying step %6u   │   Δ t = %10.4f ms  │",
                    ( unsigned int ) mRunningTimeStep + 1u,
                    tNextStep * 1000.0 ) << std::endl ;
                std::cout << "   └────────────────────┴─────────────────────────┴────────────────────────┘" << std::endl ;
            }

            mGrowthHold = mGrowthHoldSteps ;

            mTime2 = mTime0 ;
            mTime02 = mTime0 ;

            if( mKernel2 != nullptr )
            {
                mMesh2->time_stamp() = mTime ;
            }

            // circuit state is rank-0-owned ( only rank 0 shifts,
            // solves and allocates mX in compute_MNA_matrix ), so only
            // rank 0 may roll it back -- on the other ranks shift_back()
            // walked into the never-allocated solution vector
            if (mCircuit != nullptr && mCommRank == 0)
            {
                mCircuit->shift_back() ;
            }
        }

        void Controller::reset_thermal()
        {
            mResetThermal = true ;
            mOmegaPicard2 = mOmega0 ;
            mOmegaNewton2 = mOmega0 ;
            mEquation2->reset_fields() ;

            // same hole as reset_timestep: the fields are restored, but the
            // thermal dofs still hold the failed sub-step's last iterate
            if ( mKernel2 != nullptr )
            {
                mKernel2->dofmgr()->seed_dof_values() ;
            }

            // the restored state invalidates the thermal mixing history
            this->anderson_clear_thermal() ;

            mBestEpsilon2 = BELFEM_REAL_MAX ;
            mWatchdogOmegaPrev2 = BELFEM_QUIET_NAN ;
            mBestEpsilonIteration2 = 0 ;

            mIteration2 = 0 ;

            // re-arm the thermal first-promotion latch ( cf. reset_timestep )
            mFirstFlip2 = true ;

            mCouplingFactor *= 2.0 ;

            mTime2 = mTime02 ;

            if( mKernel2 != nullptr )
            {
                mMesh2->time_stamp() = mTime2 ;
            }

        }

        void
        Controller::find_corners( const real aTime, real & aLast, real & aNext ) const
        {
            aLast = -BELFEM_INFINITY ;
            aNext =  BELFEM_INFINITY ;
            if ( mCommRank == 0 )
            {
                if ( mCircuit != nullptr )
                {
                    mCircuit->find_corners( aTime, aLast, aNext );
                }
                for ( Kernel * tKernel : { mKernel, mKernel2 } )
                {
                    if ( tKernel == nullptr ) continue ;
                    for ( PhysicalBoundaryCondition * tCondition : tKernel->boundary_conditions() )
                    {
                        if ( tCondition->function() != nullptr )
                        {
                            tCondition->function()->find_corners( aTime, aLast, aNext );
                        }
                    }
                }
            }
            broadcast( aLast );
            broadcast( aNext );
        }

        void
        Controller::limit_order_after_corner( IWG_Timestep & aEquation, const real aStart )
        {
            real tLast, tNext ;
            this->find_corners( aStart, tLast, tNext );
            aEquation.set_time_since_corner( aStart - tLast );
        }

        real
        Controller::next_timestep()
        {
            mStepEndsOnCorner = false ;
            real aStep = mDeltaTimeWish ;

            if ( mAdaptTimestep )
            {
                real tPrevious = mDeltaTime0 ;
                real tNext = BELFEM_INFINITY ;
                if ( mResolveCorners )
                {
                    this->prepare_corner_step( aStep, tPrevious, tNext );
                }
                aStep = divide_timestep( mTime, aStep, tPrevious, mDeltaTimeMax, mSaveEvery, mSimulationTime, tNext );
                mStepEndsOnCorner = tNext <= mTime + ( 1.0 + gTimestepGridSlack ) * aStep ;
            }

            BELFEM_ERROR( mTime + aStep > mTime,
                "a timestep of %.3e s does not advance the time t = %.3e s",
                ( double ) aStep, ( double ) mTime );

            return aStep ;
        }

        void
        Controller::prepare_corner_step( real & aStep, real & aPrevious, real & aNext )
        {
            const real tWish  = std::min( mDeltaTimeWish, mDeltaTimeMax );
            real tLast ;
            this->find_corners( mTime, tLast, aNext );

            // neither the first step of a cold start nor a retry becomes a short step
            if ( mDeltaTime0 > 0.0 && ! mIsRetry && is_before_corner( mDeltaTime0, mTime - tLast ) )
            {
                mCornerRecovery = true ;
                aStep = std::min( std::max( gCornerStepFraction * tWish, mDeltaTimeMin ), tWish );
                aPrevious = BELFEM_QUIET_NAN ;
            }
        }

        void
        Controller::adjust_timestep()
        {
            auto tNextOrder = []( const IWG_Timestep * aEquation )
            {
                // timestepping_order() is public in IWG and private in IWG_Timestep
                const IWG * tBase = aEquation ;
                return std::min( aEquation->ramp_order() + 1, tBase->timestepping_order() );
            };
            uint tOrder = tNextOrder( mEquation );
            if ( mEquation2 != nullptr )
            {
                tOrder = std::max( tOrder, tNextOrder( mEquation2 ) );
            }

            const uint tNumIterations = mIteration + mNumDiscardedSolves ;
            const real tFullStep = mSaveEvery > 0.0 ? std::min( mDeltaTimeWish, mSaveEvery ) : mDeltaTimeWish ;
            const bool tIsShort = gTimestepRatioMax * mDeltaTime < ( 1.0 - gTimestepGridSlack ) * tFullStep ;
            if ( mCornerRecovery && tIsShort && ( 2 * tNumIterations >= mMaxNumIterations || mThermalStalled ) )
            {
                mDeltaTimeWish = mDeltaTime ;
                mCornerRecovery = false ;
            }
            else if ( ! mStepEndsOnCorner && ! ( mCornerRecovery && tIsShort ) )
            {
                mCornerRecovery = false ;

                // a step accepted on a stalled thermal residual is no evidence that a longer one converges
                mDeltaTimeWish = grow_timestep( mDeltaTimeWish, mDeltaTime, tNumIterations, mMaxNumIterations,
                                                tOrder, mGrowthHold > 0 || mThermalStalled, mDeltaTimeMax );
            }
            mIsRetry = false ;
            if ( mGrowthHold > 0 )
            {
                --mGrowthHold ;
            }

            // mIteration0 is zero after a rejected attempt: the coupling factor stays
            if ( mIteration0 > 0 )
            {
                if ( mIteration2 < mMaxNumIterations2 / 4 )
                {
                    mCouplingFactor = std::ceil( mCouplingFactor / 2 );
                }
                mCouplingFactor = std::max( mCouplingFactor, 1.0 );
            }
        }

        void
        Controller::compute_circuit_current()
        {
            for ( index_t k = 0 ; k < mCircuitDofs.size() ; ++k )
            {
                const real tCurrent = mCircuitDofs( k )->value() ;

                BELFEM_ASSERT( tCurrent == mCircuitCurrents( k ),
                    "terminal pair %lu: the circuit was solved for %.15e A, but the step ends at %.15e A",
                    ( long unsigned int ) k, ( double ) mCircuitCurrents( k ), ( double ) tCurrent );

                mCircuit->set_current_and_voltage( k, tCurrent, mCircuit->voltage( k ) );
            }
        }

        void
        Controller::finalize( const bool aPostProcess )
        {
            mDeltaTime0 = mDeltaTime ;
            mIterationTime = mTimer->stop() ;

            // The MUMPS pair is sampled on the first solve of the timestep.
            // The eigenvalue estimate uses the assembled matrix available at the end of the step.
            if ( mComputeConditioning || mComputeConditioning2 )
            {
                this->compute_conditioning() ;
            }

            // the J/Jc field is written by the Maxwell postprocessor and
            // nowhere else, so the footer must know whether THIS step
            // refreshed it or is about to report the last frame it saw
            mPostProcessed = mKernel->dofmgr()->postprocessors().size() > 0
                          && aPostProcess ;

            if ( mPostProcessed )
            {
                Timer tTimer ;
                mKernel->dofmgr()->postprocess() ;

                mPostprocesingTime = tTimer.stop();
            }

            // terminal currents first, so the row below reports this step's FEM current
            if ( mCircuit != nullptr && mCommRank == 0)
            {
                this->compute_circuit_current() ;

                mCircuit->save_timestep() ;
            }

            {
                Vector< real > & tState = mHistory.push( mDeltaTime );
                if ( mCommRank == 0 )
                {
                    mKernel->dofmgr()->full_lhs( tState );
                }
            }
            this->estimate_time_error() ;

            // not at setup: a restart file without Q gives its number to another global
            if ( ! mMesh->global_variable_exists( "Q" ) )
            {
                mMesh->create_global_variable( "Q", 0.0 );
            }

            // the last assembly can precede the last change of the temperature
            if ( ! mReset && mKernel2 != nullptr )
            {
                this->update_full_matrices( false );
            }

            // only the master has the loss of all ranks
            if ( ! mReset && mCommRank == 0 )
            {
                const real tLoss = mFullMatricesValid ? mFullMatricesLoss : mMesh->global_variable( "dotQ" )->value() ;
                // backward Euler balances the energy with the loss at the end of the step
                mMesh->global_variable( "Q" )->value() += mDeltaTime *
                    ( mEquation->order_pending() == 1 ? tLoss : 0.5 * ( mLastLoss + tLoss ) );
                mLastLoss = tLoss ;
            }

            // a completed timestep clears the consecutive-solver-failure
            // count -- unconditionally, not only when the timestep adapts
            // ( with "adapt timestep : off" the count would otherwise
            // accumulate sporadic failures across the whole run )
            if ( ! mReset )
            {
                mSolverFailCount = 0 ;

                if ( mEnergyMissed )
                {
                    ++mNumEnergyMissedSteps ;
                }

                // an accepted step ends the floor regime: the iteration
                // budgets return to their deck values ( the escalation that
                // raised them lives in reset_timestep )
                if ( mFloorRetries > 0 )
                {
                    mFloorRetries      = 0 ;
                    mStallSuspended    = false ;
                    mMaxNumIterations  = mMaxNumIterationsDeck ;
                    mMaxNumIterations2 = mMaxNumIterations2Deck ;
                    mWatchdogWindow    = mWatchdogWindowDeck ;
                    mWatchdogWindow2   = mWatchdogWindow2Deck ;
                }
            }

            if ( ! mReset && mAdaptTimestep )
            {
                this->adjust_timestep() ;
            }

            // Trim the free heap after an accepted step because glibc arenas retain solve
            // allocations.
            // An immediate retry would only fault the same pages back in.
#if defined( __GLIBC__ ) && ! defined( __APPLE__ )
            if ( ! mReset )
            {
                malloc_trim( 0 );
            }
#endif

            if( mCommRank == 0 && gLog.info_level() > 0 )
            {
                this->print_footer() ;

                if ( ! mReset && mNumEnergyMissedSteps > 0 && mTime >= mSimulationTime )
                {
                    std::cout << sprint( "    WARNING: %lu accepted timesteps missed the energy tolerance of %g",
                        ( long unsigned int ) mNumEnergyMissedSteps,
                        ( double ) mEnergyTolerance ) << std::endl ;
                }

                if ( ! mReset && mTimeErrorTolerance > 0.0 && mTime >= mSimulationTime )
                {
                    if ( this->time_error() > mTimeErrorTolerance )
                    {
                        std::cout << sprint( "    WARNING: the estimated error of the time derivative is %.1f %%. Reduce maximum timestep or use a higher order scheme.\n"
                                             "             The estimate does not see the errors of the circuit, the heating and the solver.",
                            100.0 * this->time_error() ) << std::endl ;
                    }
                    if ( mTimeErrorSums.mNumSkipped > 0.0 )
                    {
                        std::cout << sprint( "    WARNING: %.0f invalid values are left out of the estimated errors over the run.",
                            mTimeErrorSums.mNumSkipped ) << std::endl ;
                    }
                    if ( mTimeErrorSums.mNumAtCorner > 0.0 )
                    {
                        std::cout << sprint( "    The estimated error of the time derivative leaves out %.0f steps near corners of the sources.",
                            mTimeErrorSums.mNumAtCorner ) << std::endl ;
                    }
                }
            }

            // the per-timestep exchange boundary -- everything this
            // step sent must have been consumed by now. This makes finalize
            // collective when assertions are active: every rank must enter it
            comm_drain_check( "Controller::finalize" );
        }

        void
        Controller::compute_conditioning()
        {
            // Each field has its own EigenValues instance. MUMPS supplies the shift-invert solves.
            // An unavailable estimate returns NaN, which the footer shows as n/a.
            mEigenAnalysisTime = 0 ;

            // Slot 0 holds the spectral ratio. capture_conditioning_* writes COND1, COND2 and
            // omega2 to slots 1 through 3 before disarming ICNTL(11). Rereading them here would
            // return NaN.
            // MUMPS COND1 is a componentwise condition estimate for the original system with its
            // actual right-hand side. ICNTL(8) = 77 selects automatic factorization scaling.
            // The error analysis passes identity weights to DMUMPS_SOL_LCOND
            // (MUMPS 5.9.1, dsol_driver.F:6101-6111).
            if ( mComputeConditioning )
            {
                mTimer->reset() ;

                mConditionNumbers1( 0 ) = mKernel->dofmgr()->eigen_values()->compute_conditioning();

                mEigenAnalysisTime += mTimer->stop() ;
            }

            if ( mComputeConditioning2
                 && mKernel2 != nullptr
                 && mKernel2->dofmgr()->solver() != nullptr )
            {
                mTimer->reset() ;

                // mSymmetric is written ONCE, at attach, by
                // setup_thermal_eigen(). If that write is ever lost -- a new
                // attach path that skips the helper, or an EigenValues object
                // rebuilt after attach -- the thermal field silently drops to
                // the nonsymmetric driver. Nothing in the OUTPUT would show
                // it: both drivers converge to the same ratio on a symmetric
                // matrix, so only the flag itself can be checked
                BELFEM_ASSERT( mKernel2->dofmgr()->eigen_values()->is_symmetric(),
                    "thermal EigenValues lost mSymmetric after attach" );

                mConditionNumbers2( 0 ) = mKernel2->dofmgr()->eigen_values()->compute_conditioning();

                mEigenAnalysisTime += mTimer->stop() ;
            }
        }

//------------------------------------------------------------------------------

        /**
         * MUMPS splits the componentwise backward error by row into omega1 and omega2.
         * The forward-error bound is omega1*COND1 + omega2*COND2. An uncaptured value prints as
         * n/a.
         * At omega2 == 0, the term is zero whether COND2 retained its 1.0 initializer
         * (MUMPS 5.9.1, dsol_aux.F:959-964,1017) or was estimated with zero contributions
         * from exceptional rows (TAU == 0 or zero residual, dsol_aux.F:891-900).
         * The internal row flags IW distinguish those cases.
         */
        static bool
        cond2_row_wanted( const real aOmega2 )
        {
            // exact comparison on purpose: MUMPS assigns the literal ZERO and
            // never arithmetic that lands near it, so this detects an
            // untouched initializer, not a small number
            return ! ( std::isfinite( aOmega2 ) && aOmega2 == 0.0 ) ;
        }

//------------------------------------------------------------------------------

        void
        Controller::setup_thermal_eigen()
        {
            if ( mKernel2 == nullptr ) return ;

            // The thermal Jacobian is symmetric by construction. Checking A against A^T would span
            // ranks.
            // Set the flag on every rank at attach, regardless of the diagnostic flags, so the
            // drivers agree.
            // The DofManager owns the EigenValues instance, and resets and matrix relinking
            // preserve the flag.
            mKernel2->dofmgr()->eigen_values()->set_symmetric( true );
        }

        // ----------------------------------------------------------------
        // Diagnostic-configuration warnings, one function per field.
        // Split by field rather than composed into one message because the
        // two fields are validated at DIFFERENT TIMES: the magnetic kernel
        // exists when set_params runs, the thermal one usually does not.
        // ----------------------------------------------------------------

        void
        Controller::check_magnetic_diagnostics()
        {
            if ( mCommRank != 0 || mKernel->dofmgr()->solver() == nullptr ) return ;

            const bool tIsMumps =
                mKernel->dofmgr()->solver()->type() == SolverType::MUMPS ;

            // the eigen estimate without MUMPS: allowed, but expensive and
            // blind at the small end
            if ( mComputeConditioning && ! tIsMumps )
            {
                message( InfoLevel::Minimal,
                    "compute conditioning is on without MUMPS for the magnetic field, which is not\n"
                    "                 recommended. The number comes from an eigenvalue estimate: it costs an\n"
                    "                 extra solve per timestep, and it cannot resolve the small end once\n"
                    "                 |lambda|max/|lambda|min exceeds about tol / eps_mach, where it reports\n"
                    "                 n/a instead.\n" );
            }

            // the error analysis without MUMPS: a silent no-op, hence the key
            // names MUMPS
            if ( mMumpsErrorAnalysis && ! tIsMumps )
            {
                message( InfoLevel::Minimal,
                    "mumps error analysis is on for the magnetic field, whose solver is not MUMPS.\n"
                    "                 The key does nothing there: the Arioli-Demmel-Duff COND1 / COND2 pair\n"
                    "                 comes from MUMPS's own error analysis ( ICNTL(11) ), and no other\n"
                    "                 library in this build supplies it.\n" );
            }
        }

        void
        Controller::check_thermal_diagnostics()
        {
            // Both call sites are collective, so the one-time flag stays rank-identical.
            // set_thermal_kernel may precede set_params. set_params checks again if the kernel is
            // attached.
            if ( mThermalDiagnosticsChecked
                 || mKernel2 == nullptr
                 || ! mParamsSet ) return ;
            mThermalDiagnosticsChecked = true ;

            if ( mCommRank != 0 || mKernel2->dofmgr()->solver() == nullptr ) return ;

            const bool tIsMumps =
                mKernel2->dofmgr()->solver()->type() == SolverType::MUMPS ;

            if ( mComputeConditioning2 && ! tIsMumps )
            {
                message( InfoLevel::Minimal,
                    "compute conditioning is on without MUMPS for the thermal field, which is not\n"
                    "                 recommended. The number comes from an eigenvalue estimate: it costs an\n"
                    "                 extra solve per timestep, and it cannot resolve the small end once\n"
                    "                 |lambda|max/|lambda|min exceeds about tol / eps_mach, where it reports\n"
                    "                 n/a instead.\n" );
            }

            if ( mMumpsErrorAnalysis2 && ! tIsMumps )
            {
                message( InfoLevel::Minimal,
                    "mumps error analysis is on for the thermal field, whose solver is not MUMPS.\n"
                    "                 The key does nothing there: the Arioli-Demmel-Duff COND1 / COND2 pair\n"
                    "                 comes from MUMPS's own error analysis ( ICNTL(11) ), and no other\n"
                    "                 library in this build supplies it.\n" );
            }
        }

        void
        Controller::arm_conditioning_magnetic()
        {
            // re-armed at every initialize_timestep, captured ( and disarmed )
            // on the FIRST solve of the step. A step that never solves -- a
            // certified predictor accept -- simply keeps the arm for the next
            // one, and its footer honestly shows n/a from the per-step reset
            if ( ! mMumpsErrorAnalysis
                 || mKernel->dofmgr()->solver() == nullptr
                 || mKernel->dofmgr()->solver()->type() != SolverType::MUMPS ) return ;

            mKernel->dofmgr()->solver()->set_mumps_error_analysis(
                MumpsErrorAnalysis::Full );
        }

        void
        Controller::arm_conditioning_thermal()
        {
            if ( ! mMumpsErrorAnalysis2 || mKernel2 == nullptr ) return ;

            // NOTHING but MUMPS arming lives here. The thermal eigen driver is
            // selected in setup_thermal_eigen(), once per attachment; do not set it here.
            if ( mKernel2->dofmgr()->solver() == nullptr
                 || mKernel2->dofmgr()->solver()->type() != SolverType::MUMPS ) return ;

            mKernel2->dofmgr()->solver()->set_mumps_error_analysis(
                MumpsErrorAnalysis::Full );
        }

        void
        Controller::capture_conditioning_magnetic()
        {
            if ( ! mMumpsErrorAnalysis
                 || mKernel->dofmgr()->solver() == nullptr
                 || mKernel->dofmgr()->solver()->type() != SolverType::MUMPS ) return ;

            mConditionNumbers1( 1 ) = mKernel->dofmgr()->solver()->wrapper()->get_cond1() ;
            mConditionNumbers1( 2 ) = mKernel->dofmgr()->solver()->wrapper()->get_cond2() ;
            mConditionNumbers1( 3 ) = mKernel->dofmgr()->solver()->wrapper()->get_omega2() ;

            // Sample the first solve because ICNTL(11) = 1 requests residual and omega statistics
            // and adds Hager estimator solves for each nonempty row category (ITMAX = 5).
            // ICNTL(10) separately caps refinement at 20 for one right-hand side
            // (cl_SolverMUMPS.cpp, mumpstools.f90). initialize_timestep re-arms the next step.
            mKernel->dofmgr()->solver()->set_mumps_error_analysis(
                MumpsErrorAnalysis::None );
        }

        void
        Controller::capture_conditioning_thermal()
        {
            if ( ! mMumpsErrorAnalysis2
                 || mKernel2 == nullptr
                 || mKernel2->dofmgr()->solver() == nullptr
                 || mKernel2->dofmgr()->solver()->type() != SolverType::MUMPS ) return ;

            mConditionNumbers2( 1 ) = mKernel2->dofmgr()->solver()->wrapper()->get_cond1() ;
            mConditionNumbers2( 2 ) = mKernel2->dofmgr()->solver()->wrapper()->get_cond2() ;
            mConditionNumbers2( 3 ) = mKernel2->dofmgr()->solver()->wrapper()->get_omega2() ;

            // see the magnetic twin: one sample per timestep, on the first
            // iterate, re-armed by the next initialize_timestep
            mKernel2->dofmgr()->solver()->set_mumps_error_analysis(
                MumpsErrorAnalysis::None );
        }

        void
        Controller::check_iterative_solver_headroom(
                DofManager * aDofMgr,
                const real   aNonlinTol,
                const char * aFieldName ) const
        {
            if ( aDofMgr == nullptr ) return ;

            Solver * tSolver = aDofMgr->solver() ;
            if ( tSolver == nullptr ) return ;

            // Only PETSc is gated: the direct libraries' working pairing is itself lin > nonlin
            // ( class default 1e-10 against a 1e-11 target ), which this gate would refuse. A deck whose
            // STRUMPACK residual crawls instead of dives states a tighter
            // 'relative tolerance' — the expert override, not this gate.
            if ( tSolver->type() != SolverType::PETSc ) return ;

            const real tLinTol = tSolver->parameters().relative_tolerance() ;

            // deck and defaults are parsed identically on every rank, so
            // this either passes or aborts collectively
            BELFEM_ERROR( tLinTol <= aNonlinTol,
                "impossible tolerance pairing for the %s field: the nonlinear loop demands a\n"
                "residual of %g, but its PETSc linear solver stops once it reaches a relative\n"
                "tolerance of %g. An iterative solve delivers no more accuracy than it is asked\n"
                "for, so the nonlinear residual can never fall below the linear tolerance.\n"
                "Tighten 'relative tolerance' in the linear %s section to at least the nonlinear\n"
                "value ( two to three decades below it is recommended ), or relax the nonlinear\n"
                "'tolerance'.",
                aFieldName, aNonlinTol, tLinTol, aFieldName );
        }

        void
        Controller::check_compression_headroom(
                DofManager * aDofMgr,
                const real   aNonlinTol,
                const char * aFieldName ) const
        {
            if ( aDofMgr == nullptr ) return ;
            Solver * tSolver = aDofMgr->solver() ;
            if ( tSolver == nullptr ) return ;

            // only the libraries that actually consume the compression
            // switch — a petsc block carrying a stray blr key compresses
            // nothing and must not earn this warning
            if ( tSolver->type() != SolverType::MUMPS
                 && tSolver->type() != SolverType::STRUMPACK ) return ;

            const SolverParameters & tParams = tSolver->parameters() ;
            if ( tParams.compression_method() != CompressionMethod::BLR )
                return ;

            // Apply the same check to the inherited default and an explicit compression cutoff.
            // A cutoff below the nonlinear tolerance with less than two decades of headroom
            // can trade accuracy for memory. Every rank checks the synchronized parameters.
            const real tCutoff = tParams.compression_cutoff() ;
            if ( tCutoff <= 1e-2 * aNonlinTol ) return ;

            BELFEM_ERROR( tCutoff < aNonlinTol,
                "impossible compression pairing for the %s field: the blr cutoff %g%s is not\n"
                "below the nonlinear tolerance %g. The drop tolerance IS the delivered linear\n"
                "accuracy - the nonlinear loop can never reach its target through a factorization\n"
                "this lossy ( the 2026-07-06 failure class ). State a tighter 'compression\n"
                "cutoff' ( 2-3 decades below the tolerance ), or remove 'compression scheme'.",
                aFieldName,
                tCutoff,
                tParams.have_compression_cutoff() ? "" : " ( the inherited default )",
                aNonlinTol );

            // deliberately UNGUARDED rank-0 print: this is a correctness
            // notice, and -v 0 ( Silent ) must not swallow it the way it
            // swallows the info-gated banners
            if ( mCommRank == 0 )
            {
                std::cout << sprint(
                    "\n    WARNING: %s field combines blr compression ( cutoff %g%s ) with a\n"
                    "    nonlinear tolerance of %g - less than two decades of headroom. The drop\n"
                    "    tolerance IS the delivered linear accuracy: the nonlinear loop may floor\n"
                    "    on the compression, invisibly ( this stalled Newton on 2026-07-06 ).\n"
                    "    State a tighter 'compression cutoff', or remove 'compression scheme'.\n",
                    aFieldName,
                    tCutoff,
                    tParams.have_compression_cutoff() ? "" : ", the inherited default",
                    aNonlinTol ) << std::endl ;
            }
        }

        void
        Controller::print_header()
        {
            // node: do not change the width of this box.
            // it must look good in 80 columns!
            std::cout << std::endl ;
            std::cout <<     "   ┌────────────────────┬─────────────────────────┬────────────────────────┐"<< std::endl ;
            string tScheme ;
            switch ( mTimeStepping )
            {
                case( EulerMethod::BackwardDifference1 ) :
                case( EulerMethod::BackwardDifference2 ) :
                case( EulerMethod::BackwardDifference3 ) :
                case( EulerMethod::BackwardDifference4 ) :
                case( EulerMethod::BackwardDifference5 ) :
                {
                    // order_PENDING, not order_active: the coefficients are
                    // recomputed lazily on the first element of the step, so
                    // at header time order_active() would still be the
                    // previous step's value and the label would lag by one.
                    // The thermal equation may not have been shifted yet.
                    tScheme = sprint( "BDF%u", ( unsigned int ) mEquation->order_pending() );
                    break ;
                }
                case( EulerMethod::ForwardExplicit )     : tScheme = "Explicit" ; break ;
                case( EulerMethod::CrankNicolson )       : tScheme = "CN"       ; break ;
                case( EulerMethod::Galerkin )            : tScheme = "Galerkin" ; break ;
                default                                  : tScheme = "Timestep" ; break ;
            }
            string tFormat = "   │  %-8s %8u │  t : %14.4f ms  │   Δ t = %10.4f ms  │" ;
            string tMessage = sprint( tFormat.c_str(), tScheme.c_str(), mRunningTimeStep, mTime * 1000, mDeltaTime * 1000 );
            std::cout << tMessage << std::endl ;
            std::cout <<     "   ├────────────────────┴─────────────────────────┴────────────────────────┤"<< std::endl ;
        }

        void
        Controller::print_line_magnetic( const real aEpsilon, const real aOmega )
        {
            real dB = 10. * std::log10( aEpsilon );
            string tFormat = "   │ Magnetic" ;
            tFormat += mEquation->algorithm() == SolverAlgorithm::Picard ? " Picard " : " Newton " ;
            tFormat += "%5u, residual %s (%7.2f dB ), relax %7.5f │" ;

            string tMessage = sprint( tFormat.c_str(), mIteration,
                residual_string( aEpsilon ).c_str(), dB, aOmega );

            std::cout << tMessage << std::endl ;
        }

        void
        Controller::print_line_thermal( const real aEpsilon, const real aOmega )
        {
            real dB = 10. * std::log10( aEpsilon );
            string tFormat = "   │ Thermal " ;
            tFormat += mEquation2->algorithm() == SolverAlgorithm::Picard ? " Picard " : " Newton " ;
            tFormat += "%5u, residual %s (%7.2f dB ), relax %7.5f │" ;

            string tMessage = sprint( tFormat.c_str(), mIteration2,
                residual_string( aEpsilon ).c_str(), dB, aOmega );

            std::cout << tMessage << std::endl ;
        }

        void
        Controller::print_thermal_stall_warning()
        {
            if ( mCommRank != 0 || gLog.info_level() == 0 )
            {
                return ;
            }

            // max T on the master rank's partition ( diagnostic only; in
            // parallel the hot spot may live on another rank )
            real tTmax = BELFEM_QUIET_NAN ;
            if ( mMesh2 != nullptr && mMesh2->field_exists( "T" ) )
            {
                const Vector< real > & tT = mMesh2->field_data( "T" );
                tTmax = 0.0 ;
                for ( index_t k=0; k<tT.length(); ++k )
                {
                    tTmax = std::max( tTmax, tT( k ) );
                }
            }

            // smallest material table ceiling among the thermal blocks:
            // T at the ceiling freezes the properties and zeroes the
            // dT-derivatives, which is exactly the bit-flat stall signature
            real tTceil = BELFEM_REAL_MAX ;
            for ( Block * tBlock : mKernel2->dofmgr()->blocks() )
            {
                const Material * tMat = tBlock->material() ;
                if ( tMat != nullptr && tMat->is_constant( MaterialProperty::T_max ) )
                {
                    tTceil = std::min( tTceil,
                        tMat->constant_property( MaterialProperty::T_max ) );
                }
            }

            std::cout << sprint( "   │%-71s│",
                " WARNING: thermal residual stalled; accepting this timestep" )
                << std::endl ;

            string tLine = sprint( " thermal residual %8.2e ( %.2f dB )",
                mEpsilon2, 10. * std::log10( mEpsilon2 ) );
            std::cout << sprint( "   │%-71s│", tLine.c_str() ) << std::endl ;

            if ( ! std::isnan( tTmax ) )
            {
                tLine = sprint( " max T ( master rank ) = %.2f K", tTmax );
                if ( tTceil < BELFEM_REAL_MAX )
                {
                    tLine += sprint( ", material T_max = %.2f K", tTceil );
                }
                std::cout << sprint( "   │%-71s│", tLine.c_str() ) << std::endl ;

                if ( tTceil < BELFEM_REAL_MAX && tTmax >= tTceil )
                {
                    std::cout << sprint( "   │%-71s│",
                        " T is pinned at the material table ceiling ( clamp active )" )
                        << std::endl ;
                }
            }
        }

        real
        Controller::get_Tmax()
        {
            BELFEM_ASSERT( comm_rank() == 0 , "Only root may call Controller::get_Tmax() " );
            return mKernel2 != nullptr ? max( mMesh->field_data( "T" )) : gTbulk ;
        }

        real
        Controller::get_Imax()
        {
            BELFEM_ASSERT( comm_rank() == 0 , "Only root may call Controller::get_Imax() " );
            real Imax = 0 ;
            for ( auto tBC : mKernel->boundary_conditions() )
            {
                Imax = std::max( Imax, std::abs( tBC->value() ));
            }
            return Imax ;
        }

        string
        Controller::excitation_cell()
        {
            BELFEM_ASSERT( comm_rank() == 0 , "Only root may call Controller::excitation_cell() " );

            // The background condition imposes H. Report the deck's flux density B = mu0*H.
            // A voltage condition's value() is in volts. It enters the fallback maximum
            // under the ampere label only when both current and background conditions are absent.
            bool tHaveCurrent = false ;
            bool tHaveBackground = false ;
            real tImax = 0.0 ;
            real tHmax = 0.0 ;
            real tAnyMax = 0.0 ;

            for ( auto tBC : mKernel->boundary_conditions() )
            {
                const real tValue = std::abs( tBC->value() );

                tAnyMax = std::max( tAnyMax, tValue );

                switch ( tBC->type() )
                {
                    case BoundaryConditionType::Current :
                    case BoundaryConditionType::CircuitCurrent :
                    {
                        tHaveCurrent = true ;
                        tImax = std::max( tImax, tValue );
                        break ;
                    }
                    case BoundaryConditionType::Background :
                    {
                        tHaveBackground = true ;
                        tHmax = std::max( tHmax, tValue );
                        break ;
                    }
                    default :
                    {
                        break ;
                    }
                }
            }

            // The 20-character cell uses 8 for the label, 9 for the value and 3 for the unit.
            // The minimum width allows rounding to widen the cell at 100000 A or 1000 T.
            // Printing B keeps typical background fields inside the box.
            if ( tHaveCurrent )
            {
                return sprint( " I_max :%9.3f A ", tImax );
            }
            else if ( tHaveBackground )
            {
                return sprint( " B_max :%9.5f T ", tHmax * constant::mu0 );
            }
            else
            {
                return sprint( " I_max :%9.3f A ", tAnyMax );
            }
        }

//------------------------------------------------------------------------------

        real
        Controller::get_JJCmax()
        {
            BELFEM_ASSERT( comm_rank() == 0 , "Only root may call Controller::get_JJCmax() " );
            if ( mMesh->field_exists( "JJCz" ))
            {

                if ( mMesh->number_of_dimensions() == 2 )
                {
                    mLastJJcMax = max( mMesh->field_data( "JJCz" ) ) ;
                }
                else
                {
                    const Vector< real > & JJCx = mMesh->field_data( "JJCx" );
                    const Vector< real > & JJCy = mMesh->field_data( "JJCy" );
                    const Vector< real > & JJCz = mMesh->field_data( "JJCz" );

                    real val = 0 ;
                    index_t n = mMesh->number_of_nodes() ;
                    for ( index_t k=0; k<n; k++ )
                    {
                        val = std::max( val, JJCx( k ) * JJCx( k ) + JJCy( k ) * JJCy( k ) + JJCz( k ) * JJCz( k )  );
                    }
                    mLastJJcMax = std::sqrt( val ) ;
                }
                return mLastJJcMax ;
            }
            else
            {
                return 0.0 ;
            }
        }

        void
        Controller::print_footer()
        {
            string tFormat ;
            string tMessage ;

            // the physics summary opens the footer: it is printed HERE, after
            // finalize() has run the postprocessor, because J/Jc only exists
            // once that pass has written it. Printed from the iteration loop
            // it would always have been one save behind, and in the segregated
            // case its T_max would have predated the thermal sub-steps
            this->print_physics_stats();

            double timecount = static_cast< double > ( mIterationTime ) * 0.001 ;
            unsigned int minutes = ( uint ) timecount / 60 ;
            unsigned int  seconds = ( uint ) timecount % 60 ;

            const bool tMagneticEigenFailed = mComputeConditioning  && ! std::isfinite( mConditionNumbers1( 0 ) ) ;

            // slot 0 of the THERMAL vector, negated: the banner fires when the
            // thermal EIGEN estimate is missing. Reading the magnetic vector,
            // or reading it unnegated, makes this predicate report the
            // opposite of its own name
            const bool tThermalEigenFailed = mComputeConditioning2
                 && mKernel2 != nullptr
                 && mKernel2->dofmgr()->solver() != nullptr
                 && ! std::isfinite( mConditionNumbers2( 0 ) );

            if ( tMagneticEigenFailed || tThermalEigenFailed )
            {
                // names the EIGEN estimate, not "the conditioning number":
                // when the solver is MUMPS the ADD rows below still carry a
                // perfectly good COND1 / COND2, so a banner claiming the
                // conditioning of this system could not be computed would be
                // false at the moment it is printed
                if ( mKernel->dofmgr()->eigen_values()->backend_label() == "PARPACK" )
                {
                    std::cout << "   │ PARPACK failed to compute the eigenvalue conditioning estimate.       │" << std::endl ;
                }
                else
                {
                    std::cout << "   │ ARPACK failed to compute the eigenvalue conditioning estimate.        │" << std::endl ;
                }
                std::cout << "   ├───────────────────────────────────────────────────────────────────────┤" << std::endl ;
            }

            if ( mComputeConditioning
              || ( mComputeConditioning2
                   && mKernel2 != nullptr
                   && mKernel2->dofmgr()->solver() != nullptr ) )
            {
                // the SUM over the fields that needed an estimate
                tFormat  = "   │                    Time for eigenvalue analysis    :  %12u ms │" ;
                tMessage = sprint( tFormat.c_str(), mEigenAnalysisTime );
                std::cout << tMessage << std::endl ;
            }

            // a saved step can have no postprocessing: the row must report a
            // measurement that was actually taken, and mPostprocesingTime is
            // only written where the postprocessor ran
            if ( mPostProcessed )
            {
                tFormat = "   │                    Time for postprocessing         :  %12u ms │" ;
                tMessage = sprint( tFormat.c_str(), mPostprocesingTime );
                std::cout << tMessage << std::endl ;
            }

            // Each row is gated on ITS OWN diagnostic, and the closing tail
            // is unconditional.
            // The kappa glyph would be TWO BYTES in utf-8, so a %-Ns field
            // would pad by bytes and skew the frame: the label text is
            // written literally and only the fixed-width value is substituted.
            if ( mComputeConditioning )
            {
                // The spectral ratio equals κ₂ for a normal matrix.
                tFormat  = "   │                    |λ|max/|λ|min, Magnetic         :  %12s    │" ;
                tMessage = sprint( tFormat.c_str(),
                    conditioning_string( mConditionNumbers1( 0 ) ).c_str() );
                std::cout << tMessage << std::endl ;
            }

            if ( mMumpsErrorAnalysis
                 && mKernel->dofmgr()->solver() != nullptr
                 && mKernel->dofmgr()->solver()->type() == SolverType::MUMPS )
            {
                tFormat  = "   │                    MUMPS ADD COND1, Magnetic       :  %12s    │" ;
                tMessage = sprint( tFormat.c_str(),
                    conditioning_string( mConditionNumbers1( 1 ) ).c_str() );
                std::cout << tMessage << std::endl ;

                // OMITTED, not printed as n/a, when the second row category
                // is empty: there is no such quantity for this solve, which
                // is a different statement from "we asked and got nothing"
                if ( cond2_row_wanted( mConditionNumbers1( 3 ) ) )
                {
                    tFormat  = "   │                    MUMPS ADD COND2, Magnetic       :  %12s    │" ;
                    tMessage = sprint( tFormat.c_str(),
                        conditioning_string( mConditionNumbers1( 2 ) ).c_str() );
                    std::cout << tMessage << std::endl ;
                }
            }

            if ( mComputeConditioning2 && mKernel2 != nullptr )
            {
                // see the magnetic twin: one label, always the ratio
                tFormat  = "   │                    |λ|max/|λ|min, Thermal          :  %12s    │" ;
                tMessage = sprint( tFormat.c_str(),
                    conditioning_string( mConditionNumbers2( 0 ) ).c_str() );
                std::cout << tMessage << std::endl ;
            }

            if ( mMumpsErrorAnalysis2
                 && mKernel2 != nullptr
                 && mKernel2->dofmgr()->solver() != nullptr
                 && mKernel2->dofmgr()->solver()->type() == SolverType::MUMPS )
            {
                tFormat  = "   │                    MUMPS ADD COND1, Thermal        :  %12s    │" ;
                tMessage = sprint( tFormat.c_str(),
                    conditioning_string( mConditionNumbers2( 1 ) ).c_str() );
                std::cout << tMessage << std::endl ;

                // see the magnetic twin
                if ( cond2_row_wanted( mConditionNumbers2( 3 ) ) )
                {
                    tFormat  = "   │                    MUMPS ADD COND2, Thermal        :  %12s    │" ;
                    tMessage = sprint( tFormat.c_str(),
                        conditioning_string( mConditionNumbers2( 2 ) ).c_str() );
                    std::cout << tMessage << std::endl ;
                }
            }

            if ( mTimeErrorTolerance > 0.0 )
            {
                const auto tRow = []( const char * aLabel, const real aStep, const real aRun )
                {
                    std::cout << sprint( "   │                    %-32s: %5s / %5s %%  │", aLabel,
                        TimeErrorSums::percent( aStep ).c_str(), TimeErrorSums::percent( aRun ).c_str() ) << std::endl ;
                };
                if ( mShowTimeError || ! std::isnan( this->time_error() ) )
                {
                    tRow( "Time error of rate, step / run", mTimeErrorStep, this->time_error() );
                }
            }

            tFormat  = "   │                    Time for timestep iteration     : %6u min %02u s  │" ;
            tMessage = sprint( tFormat.c_str(), minutes, seconds );
            std::cout << tMessage << std::endl ;

            // the stamp gets its own section: a divider separates the
            // measured quantities above from the wall clock below, and it
            // spans the FULL interior instead of a 48-column cell
            std::cout << "   ├───────────────────────────────────────────────────────────────────────┤" << std::endl ;
            std::cout << sprint( "   │                    %-51s│",
                                 wallclock_stamp().c_str() ) << std::endl ;

            std::cout << "   └───────────────────────────────────────────────────────────────────────┘" << std::endl ;
        }

        bool Controller::is_fullycoupled() const
        {
            return mIsFullyCoupled ;
        }

        bool
        Controller::reset() const
        {
            return mReset ;
        }

        void
        Controller::save( const string & aFilename )
        {
            if ( mCommRank == 0 )
            {
                // T_max is the nodal maximum in a coupled run. T_bulk is the configured bulk
                // temperature.
                // A memdump restores globals by name. MaxwellFactory reserves both names for
                // temperature when a boundary condition label would create a mesh global.
                Mesh * tMesh = mKernel->mesh() ;
                const string tName = mKernel2 != nullptr ? "T_max" : "T_bulk" ;

                if ( tMesh->global_variable_exists( tName ) )
                {
                    tMesh->global_variable_data( tName ) = this->get_Tmax() ;
                }
                else
                {
                    tMesh->create_global_variable( tName, this->get_Tmax() );
                }

                tMesh->save( aFilename );
                ++mMeshTimeStep ;
            }
        }

        void
        Controller::create_iv_names()
        {
            BELFEM_ASSERT( mCommRank == 0,
                "Only root may call Controller::create_iv_names()" );

            // Match the abstract degree-of-freedom order used by impose_voltage_bcs():
            // current conditions first, then voltage conditions, each in creation order.
            // A deck section label names its I_/U_ pair. Repeated labels get a running suffix.
            // Unlabeled conditions and generators beyond the last condition use one-based names
            // padded to the number of digits in the degree-of-freedom count.
            Cell< Dof * > & tAbstractDofs = mKernel->dofmgr()->abstract_dofs() ;
            const uint tNumDofs = tAbstractDofs.size() ;

            Cell< PhysicalBoundaryCondition * > tTerminals ;
            for ( PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions() )
            {
                if ( tBC->type() == BoundaryConditionType::Current
                  || tBC->type() == BoundaryConditionType::CircuitCurrent )
                {
                    tTerminals.push( tBC );
                }
            }
            for ( PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions() )
            {
                if ( tBC->type() == BoundaryConditionType::Voltage
                  || tBC->type() == BoundaryConditionType::CircuitVoltage )
                {
                    tTerminals.push( tBC );
                }
            }

            Map< string, uint > tRepeats ;
            for ( PhysicalBoundaryCondition * tBC : tTerminals )
            {
                if ( tBC->label().size() > 0 )
                {
                    tRepeats[ tBC->label() ] = tRepeats.key_exists( tBC->label() ) ?
                            tRepeats( tBC->label() ) + 1 : 1 ;
                }
            }

            const string tFormatI = "I_" + format_with_leading_zeros( tNumDofs );
            const string tFormatU = "U_" + format_with_leading_zeros( tNumDofs );

            mIVNamesI.set_size( tNumDofs, "" );
            mIVNamesU.set_size( tNumDofs, "" );

            Map< string, uint > tSeen ;
            for ( uint k = 0; k < tNumDofs; ++k )
            {
                string tBase ;
                if ( k < tTerminals.size() )
                {
                    // a current row is fixed, a voltage row is free: the
                    // pairing this naming rests on
                    BELFEM_ASSERT( tAbstractDofs( k )->is_fixed() ==
                        ( tTerminals( k )->type() == BoundaryConditionType::Current
                       || tTerminals( k )->type() == BoundaryConditionType::CircuitCurrent ),
                        "Abstract dof %u does not pair with terminal condition %u ( %s )",
                        k, k, to_string( tTerminals( k )->type() ).c_str() );

                    tBase = tTerminals( k )->label() ;

                    if ( tBase.size() > 0 && tRepeats( tBase ) > 1 )
                    {
                        uint tOcc = tSeen.key_exists( tBase ) ? tSeen( tBase ) + 1 : 1 ;
                        tSeen[ tBase ] = tOcc ;
                        tBase += "_" + std::to_string( tOcc );
                    }
                }

                if ( tBase.size() > 0 )
                {
                    mIVNamesI( k ) = "I_" + tBase ;
                    mIVNamesU( k ) = "U_" + tBase ;
                }
                else
                {
                    mIVNamesI( k ) = sprint( tFormatI.c_str(), k + 1 );
                    mIVNamesU( k ) = sprint( tFormatU.c_str(), k + 1 );
                }
            }
        }

        void
        Controller::init_history()
        {
            if ( mHistory.size() == 0 )
            {
                Vector< real > & tState = mHistory.push( 0.0 );
                if ( mCommRank == 0 )
                {
                    mKernel->dofmgr()->full_lhs_from_fields( tState );
                }
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::restore_history( const uint aNumLevels, const Vector< real > & aH, const real aLastDeltaTime )
        {
            mHistory = StepHistory() ;
            for ( uint k = aNumLevels + 1; k-- > 0; )
            {
                Vector< real > & tState = mHistory.push( k == aNumLevels ? 0.0 : k == 0 ? aLastDeltaTime : aH( k - 1 ) );
                if ( mCommRank == 0 )
                {
                    mKernel->dofmgr()->full_lhs_from_fields( tState, k );
                }
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::update_full_matrices( const bool aReport )
        {
            if ( ! mFullMatricesValid )
            {
                // the element kernels accumulate into dotQ
                real & tLoss = mMesh->global_variable( "dotQ" )->value() ;
                const real tPrevious = tLoss ;
                this->reset_dotQ();
                mKernel->dofmgr()->compute_full_matrices( aReport );
                this->collect_dotQ();
                mFullMatricesLoss = tLoss ;
                tLoss = tPrevious ;
                mFullMatricesValid = true ;
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::estimate_time_error()
        {
            mTimeErrorStep = BELFEM_QUIET_NAN ;

            // a rank without elements can still hold the active order of an earlier step
            const uint tOrder = mEquation->order_pending() ;
            mShowTimeError = mTimeErrorTolerance > 0.0 && mHistory.has_defect( tOrder );
            if ( ! mShowTimeError )
            {
                return ;
            }

            // the defect measures the truncation error only where the solution is smooth
            real tLast, tNext ;
            this->find_corners( mTime0, tLast, tNext );
            if ( is_before_corner( mHistory.defect_span( tOrder ), mTime - tLast ) || tNext < mTime - gTimestepGridSlack * mDeltaTime )
            {
                mTimeErrorSums.mNumAtCorner += 1.0 ;
                return ;
            }

            this->update_full_matrices( false );

            if ( mCommRank == 0 )
            {
                SpMatrix & tM = *mKernel->dofmgr()->full_mass() ;

                mHistory.defect( tOrder, mDefect );
                mIncrement = mHistory.state( 0 ) - mHistory.state( 1 );

                mMassTimesVector.set_size( mDefect.length() );
                tM.multiply( mDefect, mMassTimesVector );
                const real tError = squared_norm( mDefect, mMassTimesVector );
                tM.multiply( mIncrement, mMassTimesVector );
                const real tRate = squared_norm( mIncrement, mMassTimesVector );

                mTimeErrorStep = mTimeErrorSums.add_rate( tError, tRate, mDeltaTime );
            }
        }

//------------------------------------------------------------------------------

        real
        Controller::time_error() const
        {
            return TimeErrorSums::ratio( mTimeErrorSums.mError, mTimeErrorSums.mRate );
        }

//------------------------------------------------------------------------------

        void
        Controller::save_IV( const string & aFilename )
        {
            this->update_full_matrices( true );
            mMesh->global_variable( "dotQ" )->value() = mFullMatricesLoss ;

            Vector< real > tWeights ;
            mEquation->rate_weights( tWeights );

            if ( mCommRank == 0 )
            {
                Vector< real > tRate ;
                mHistory.combine( tWeights, tRate );
                tRate /= mDeltaTime0 ;

                // Get the full matrices
                SpMatrix & tM = *mKernel->dofmgr()->full_mass() ;
                SpMatrix & tK = *mKernel->dofmgr()->full_stiffness() ;

                // Compute RHS
                Vector< real > tRHS( tRate.length() ) ;
                tRHS = tM * tRate + tK * mHistory.state( 0 ) ;

                // Get abstract DoFs
                Cell< fem::Dof * > & tAbstractDofs = mKernel->dofmgr()->abstract_dofs() ;

                // one name pair per abstract dof, shared by the csv header and
                // the mesh globals so a column and a global carry the same
                // name. The conditions do not change after setup, so once
                if ( mIVNamesI.size() != tAbstractDofs.size() )
                {
                    this->create_iv_names() ;
                }

                // An empty filename skips the text trace and still refreshes the mesh globals.
                // Open the stream once. A second open() on an open stream sets failbit.
                std::ofstream tFile ;

                if ( aFilename.size() > 0 )
                {
                    string tHeader ;
                    if ( mFirstIVSave )
                    {
                        tHeader = "time" ;
                        for ( uint k = 0; k < tAbstractDofs.size(); ++k )
                        {
                            tHeader += " " + mIVNamesI( k ) + " " + mIVNamesU( k );
                        }
                    }

                    const bool tAppend = ! mFirstIVSave
                        || ( mWarmStarted && resume_iv_trace( aFilename, tHeader, mRestartTime ) );

                    tFile.open( aFilename, tAppend ? std::ios::app : std::ios::trunc );

                    BELFEM_ERROR( tFile.is_open(),
                        "Failed to open IV file %s", aFilename.c_str() );

                    tFile << std::setprecision( gIVTracePrecision );

                    if ( ! tAppend )
                    {
                        tFile << tHeader << std::endl ;
                    }
                    mFirstIVSave = false ;
                }

                if ( tFile.is_open() ) tFile << mTime ;

                uint tCount = 0 ;

                for ( fem::Dof * tDof : tAbstractDofs )
                {
                    index_t tIndex = tDof->is_fixed() ? tDof->index() + mKernel->dofmgr()->solver_data()->my_number_of_free_dofs() : tDof->index() ;

                    real I = tDof->value() ;
                    real U = tRHS( tIndex ) ;

                    const string & Ilabel = mIVNamesI( tCount );
                    const string & Ulabel = mIVNamesU( tCount++ );

                    if ( ! mKernel->mesh()->global_variable_exists( Ilabel ) )
                    {
                        mKernel->mesh()->create_global_variable( Ilabel, I );
                    }
                    else
                    {
                        mKernel->mesh()->global_variable( Ilabel )->value() = I ;
                    }
                    if ( ! mKernel->mesh()->global_variable_exists( Ulabel ) )
                    {
                        mKernel->mesh()->create_global_variable( Ulabel, U );
                    }
                    else
                    {
                        mKernel->mesh()->global_variable( Ulabel )->value() = U ;
                    }

                    if ( tFile.is_open() ) tFile << " " << I << " " << U ;

                }

                if ( tFile.is_open() )
                {
                    tFile << std::endl ;
                    tFile.close();
                }
            }

            comm_barrier() ;
        }

        void
        Controller::set_params( const input::Section * aSection )
        {
            const input::Section * tNonLinear = aSection->section_exists( "nonlinear magnetic" )?
                                                aSection->section( "nonlinear magnetic" ) :
                                                aSection->section( "nonlinear" );

            if ( tNonLinear->key_exists( "tolerance" ) )
            {
                mRelativeEpsilonTarget = tNonLinear->get_real( "tolerance" );
            }
            else if ( tNonLinear->key_exists( "relative tolerance" ) )
            {
                mRelativeEpsilonTarget = tNonLinear->get_real( "relative tolerance" );
            }

            if ( tNonLinear->key_exists( "absolute tolerance" ) )
            {
                mAbsoluteEpsilonTarget = tNonLinear->get_real( "absolute tolerance" );

                // a negative target silently disables the escape ( eps_abs is
                // a norm and always exceeds it ) — reject the misconfiguration
                BELFEM_ERROR( mAbsoluteEpsilonTarget >= 0.0,
                    "absolute tolerance must not be negative" );
            }

            if ( tNonLinear->key_exists( "energy tolerance" ) )
            {
                mEnergyTolerance = tNonLinear->get_real( "energy tolerance" );
                BELFEM_ERROR( mEnergyTolerance >= 0.0,
                    "energy tolerance must not be negative" );
            }

            if ( tNonLinear->key_exists( "tolerance switch" ) )
            {
                mEpsilonSwitch = tNonLinear->get_real( "tolerance switch" );
            }

            if ( tNonLinear->key_exists( "algorithm" ) )
            {
                string tAlg = tNonLinear->get_string( "algorithm" );

                if ( tAlg == "Newton" || tAlg == "Newton-Raphson" )
                {
                    mAlgorithm = SolverAlgorithm::NewtonRaphson ;
                    mEquation->set_algorithm( SolverAlgorithm::NewtonRaphson ) ;
                }
                else if ( tAlg == "Picard" )
                {
                    mAlgorithm = SolverAlgorithm::Picard ;
                    mEquation->set_algorithm( SolverAlgorithm::Picard ) ;
                }
                else
                {
                    BELFEM_ERROR(false, "Unknown solver algorithm, must be Newton or Picard") ;
                }
            }
            else
            {
                mAlgorithm = SolverAlgorithm::Picard ;
                mEquation->set_algorithm( SolverAlgorithm::Picard ) ;
            }

            if ( tNonLinear->key_exists( "max iterations" ) )
            {
                // validate BEFORE the signed value wraps into the uint member
                int tMax = tNonLinear->get_int( "max iterations" );
                BELFEM_ERROR( tMax > 0,
                    "nonlinear: max iterations must be positive ( is %i )", tMax );
                mMaxNumIterations = ( uint ) tMax ;
            }

            if ( tNonLinear->key_exists( "min iterations" ) )
            {
                int tMin = tNonLinear->get_int( "min iterations" );
                BELFEM_ERROR( tMin >= 0,
                    "nonlinear: min iterations must not be negative ( is %i )", tMin );
                mMinNumIterations = ( uint ) tMin ;
            }

            // cross-check after both keys: fires also against the other
            // key's default ( e.g. min : 150 with max unset = default 100 )
            BELFEM_ERROR( mMaxNumIterations >= mMinNumIterations,
                "nonlinear: max iterations ( %u ) must not be smaller than min iterations ( %u )",
                ( unsigned int ) mMaxNumIterations,
                ( unsigned int ) mMinNumIterations );

            if ( tNonLinear->key_exists( "target iterations" ) )
            {
                const int tTarget = tNonLinear->get_int( "target iterations" );
                BELFEM_ERROR( tTarget > 0,
                    "target iterations must be positive ( is %i )", tTarget );

                if ( mCommRank == 0 )
                {
                    message( InfoLevel::Default,
                        "    NOTICE: 'target iterations' has no effect and will be refused in a later release.\n"
                        "            The timestep grows after a step that took fewer than half of 'max iterations'." );
                }
            }

            if ( tNonLinear->key_exists( "max relaxation" ) )
            {
                mOmegaMax = tNonLinear->get_real( "max relaxation" );
            }

            if ( tNonLinear->key_exists( "min relaxation" ) )
            {
                mOmegaMin = tNonLinear->get_real( "min relaxation" );
            }

            if ( tNonLinear->key_exists( "stall window" ) )
            {
                // reject negatives BEFORE the int-to-uint conversion: a
                // negative promoted to uint is huge, so the clamp below
                // cannot catch it
                int tWindow = tNonLinear->get_int( "stall window" );
                BELFEM_ERROR( tWindow >= 0,
                    "nonlinear: stall window must not be negative ( is %i )", tWindow );

                // need at least two samples for a meaningful deviation (and to avoid a
                // zero-capacity register whose full() is trivially true)
                mStallWindow = std::max< uint >( ( uint ) tWindow, 2 );
                mResidualHistory.reserve( mStallWindow );
            }

            if ( tNonLinear->key_exists( "stall tolerance" ) )
            {
                mStallBand = tNonLinear->get_real( "stall tolerance" );
            }

            if ( tNonLinear->key_exists( "anderson depth" ) )
            {
                int tDepth = tNonLinear->get_int( "anderson depth" );
                BELFEM_ERROR( tDepth >= 0 && tDepth <= 8,
                    "anderson depth must be in 0 .. 8 ( is %i )", tDepth );
                mAndersonDepth = ( uint ) tDepth ;
                mKernel->dofmgr()->solver_data()->set_anderson_depth( mAndersonDepth );
            }

            if ( tNonLinear->key_exists( "watchdog window" ) )
            {
                int tWindow = tNonLinear->get_int( "watchdog window" );
                BELFEM_ERROR( tWindow >= 0,
                    "nonlinear: watchdog window must not be negative ( is %i, 0 disables )",
                    tWindow );
                mWatchdogWindow = ( uint ) tWindow ;
            }

            // Maxwell penalty slots are 0 = ghost eta, 1 = ghost k_reg (ohms), 2 = Coulomb gauge
            // chi.
            // set_penalty() sets on rank 0 and broadcasts. Call it on every rank.
            // get_value( key, "-" ) rejects dimensioned values for chi and eta.
            if ( tNonLinear->section_exists( "coulomb gauge penalty" ) )
            {
                const input::Section * tGauge =
                        tNonLinear->section( "coulomb gauge penalty" );

                BELFEM_ERROR( tGauge->key_exists( "chi" ),
                    "coulomb gauge penalty block requires the key 'chi' ( set it or remove the block )" );

                value tChi = tGauge->get_value( "chi", "-" );
                BELFEM_ERROR( tChi.first >= 0.0, "chi must not be negative" );

                mEquation->set_penalty( tChi.first, 2 );
            }
            else
            {
                // no block: gauging is off ( opt-in ); always write it, the IWG default is 1e-4
                mEquation->set_penalty( 0.0, 2 );
            }

            // read_ghost_eta() also controls thin-shell facet creation and the mesh cache tag.
            // It returns -1 for no block, 0 for off, and positive eta for on. A block requires eta.
            // Always write the slot to override the constructor default of 4. With the ghost off,
            // there are no ghost facets to assemble.
            const real tEta = fem::read_ghost_eta( aSection );
            mEquation->set_penalty( tEta > 0.0 ? tEta : 0.0, 0 );

            if ( tEta >= 0.0 )
            {
                const input::Section * tGhost =
                        tNonLinear->section( "nitsche ghost penalty" );

                if ( tGhost->key_exists( "k_reg" ) )
                {
                    if ( tEta > 0.0 )
                    {
                        value tKreg = tGhost->get_value( "k_reg", "Ohm" );

                        // k_reg = 0 is rejected: with mRhoMin = 0 both layer
                        // stiffnesses of an SC-SC ghost facet are exactly zero
                        // and the regularized harmonic mean becomes 0/0
                        BELFEM_ERROR( tKreg.first > 0.0, "k_reg must be positive" );
                        mEquation->set_penalty( tKreg.first, 1 );
                    }
                    else if ( mCommRank == 0 )
                    {
                        // not an error: a deck flipping eta to 0 for a test
                        // should not have to delete its k_reg line
                        message( InfoLevel::Minimal,
                            "nitsche ghost penalty: k_reg is stated but eta is 0 -- the ghost is off "
                            "and k_reg is ignored" );
                    }
                }
            }

            if (aSection->section_exists( "nonlinear thermal" ))
            {
                const input::Section * tNonLinearThermal = aSection->section( "nonlinear thermal" );

                if ( tNonLinearThermal->key_exists( "tolerance" ) )
                {
                    mRelativeEpsilonTarget2 = tNonLinearThermal->get_real( "tolerance" );
                }
                else if ( tNonLinearThermal->key_exists( "relative tolerance" ) )
                {
                    mRelativeEpsilonTarget2 = tNonLinearThermal->get_real( "relative tolerance" );
                }

                if ( tNonLinearThermal->key_exists( "absolute tolerance" ) )
                {
                    mAbsoluteEpsilonTarget2 = tNonLinearThermal->get_real( "absolute tolerance" );

                    // cf. the magnetic twin above
                    BELFEM_ERROR( mAbsoluteEpsilonTarget2 >= 0.0,
                        "thermal absolute tolerance must not be negative" );
                }

                if ( tNonLinearThermal->key_exists( "tolerance switch" ) )
                {
                    mEpsilonSwitch2 = tNonLinearThermal->get_real( "tolerance switch" );
                }

                if ( tNonLinearThermal->key_exists( "update gate" ) )
                {
                    mThermalUpdateGate = tNonLinearThermal->get_real( "update gate" );
                }

                if ( tNonLinearThermal->key_exists( "algorithm" ) )
                {
                    string tAlg = tNonLinearThermal->get_string( "algorithm" );

                    if ( tAlg == "Newton" || tAlg == "Newton-Raphson" )
                    {
                        mAlgorithmThermal = SolverAlgorithm::NewtonRaphson ;
                    }
                    else if ( tAlg == "Picard" )
                    {
                        mAlgorithmThermal =  SolverAlgorithm::Picard  ;
                    }
                    else
                    {
                        BELFEM_ERROR(false, "Unknown solver algorithm, must be Newton or Picard") ;
                    }
                }
                else
                {
                    mAlgorithmThermal =  SolverAlgorithm::Picard  ;
                }

                if ( tNonLinearThermal->key_exists( "max iterations" ) )
                {
                    // validate BEFORE the signed value wraps into the uint member
                    int tMax = tNonLinearThermal->get_int( "max iterations" );
                    BELFEM_ERROR( tMax > 0,
                        "nonlinear thermal: max iterations must be positive ( is %i )", tMax );
                    mMaxNumIterations2 = ( uint ) tMax ;
                }

                if ( tNonLinearThermal->key_exists( "min iterations" ) )
                {
                    int tMin = tNonLinearThermal->get_int( "min iterations" );
                    BELFEM_ERROR( tMin >= 0,
                        "nonlinear thermal: min iterations must not be negative ( is %i )", tMin );
                    mMinNumIterations2 = ( uint ) tMin ;
                }

                // cross-check after both keys: fires also against the other
                // key's default ( see the magnetic mirror above )
                BELFEM_ERROR( mMaxNumIterations2 >= mMinNumIterations2,
                    "nonlinear thermal: max iterations ( %u ) must not be smaller than min iterations ( %u )",
                    ( unsigned int ) mMaxNumIterations2,
                    ( unsigned int ) mMinNumIterations2 );

                if ( tNonLinearThermal->key_exists( "max relaxation" ) )
                {
                    mOmegaMax2 = tNonLinearThermal->get_real( "max relaxation" );
                }

                if ( tNonLinearThermal->key_exists( "min relaxation" ) )
                {
                    mOmegaMin2 = tNonLinearThermal->get_real( "min relaxation" );
                }

                if ( tNonLinearThermal->key_exists( "anderson depth" ) )
                {
                    int tDepth = tNonLinearThermal->get_int( "anderson depth" );
                    BELFEM_ERROR( tDepth >= 0 && tDepth <= 8,
                        "anderson depth must be in 0 .. 8 ( is %i )", tDepth );
                    mAndersonDepth2 = ( uint ) tDepth ;

                    // the thermal kernel may be linked after set_params;
                    // set_thermal_kernel repeats this forward in that case
                    if ( mKernel2 != nullptr )
                    {
                        mKernel2->dofmgr()->solver_data()->set_anderson_depth( mAndersonDepth2 );
                    }
                }

                if ( tNonLinearThermal->key_exists( "watchdog window" ) )
                {
                    int tWindow = tNonLinearThermal->get_int( "watchdog window" );
                    BELFEM_ERROR( tWindow >= 0,
                        "nonlinear thermal: watchdog window must not be negative ( is %i, 0 disables )",
                        tWindow );
                    mWatchdogWindow2 = ( uint ) tWindow ;
                }

                if ( tNonLinearThermal->key_exists( "coupling" ) )
                {
                    string tCoupling = tNonLinearThermal->get_string( "coupling" );

                    if ( tCoupling == "fully coupled" )
                    {
                        mIsFullyCoupled = true ;
                    }
                    else if ( tCoupling == "segregated" )
                    {
                        mIsFullyCoupled = false ;
                        if ( tNonLinearThermal->key_exists( "coupling factor" ) )
                        {
                            // divisor of the thermal timestep ( see the
                            // "initial timestep" parse ): 0 divides by zero,
                            // a negative flips the timestep sign
                            int tFactor = tNonLinearThermal->get_int( "coupling factor" );
                            BELFEM_ERROR( tFactor > 0,
                                "nonlinear thermal: coupling factor must be positive ( is %i )",
                                tFactor );
                            mCouplingFactor = tFactor ;
                        }
                    }
                    else
                    {
                        BELFEM_ERROR(false, "Unknown coupling type, must be fully coupled or segregated") ;
                    }
                }
            }

            const input::Section * tTimestep = aSection->section( "timestep" );
            {
                if ( tTimestep->key_exists( "initial timestep" ) )
                {
                    value tTime = tTimestep->get_value( "initial timestep", "s");
                    mDeltaTime = tTime.first ;
                    mDeltaTime2 = tTime.first/mCouplingFactor ;

                    // remember it — a warm restart keeps a dumped
                    // delta_time only up to this value ( see load_memdump )
                    mDeltaTimeInitial = tTime.first ;
                }
                if ( tTimestep->key_exists( "maximum timestep" ) )
                {
                    value tTime = tTimestep->get_value( "maximum timestep", "s");
                    mDeltaTimeMax = tTime.first ;
                }

                if ( tTimestep->key_exists( "time error tolerance" ) )
                {
                    mTimeErrorTolerance = tTimestep->get_real( "time error tolerance" );
                    BELFEM_ERROR( mTimeErrorTolerance >= 0.0,
                        "timestep: time error tolerance must not be negative ( is %g )",
                        ( double ) mTimeErrorTolerance );
                }

                if ( tTimestep->key_exists( "minimum timestep" ) )
                {
                    value tTime = tTimestep->get_value( "minimum timestep", "s");
                    mDeltaTimeMin = tTime.first ;
                }

                // setup-tier sanity: the controller divides by these and the
                // cut path clamps against them; a NaN or inverted window must
                // fail here, not thousands of timesteps later
                BELFEM_ERROR( mDeltaTime > 0.0,
                    "initial timestep must be set and positive" );
                BELFEM_ERROR( mDeltaTimeMin > 0.0,
                    "minimum timestep must be positive" );
                BELFEM_ERROR( mDeltaTimeMax >= mDeltaTimeMin,
                    "maximum timestep ( %.3e s ) must not be smaller than the minimum ( %.3e s )",
                    ( double ) mDeltaTimeMax, ( double ) mDeltaTimeMin );
                BELFEM_ERROR( mDeltaTime >= mDeltaTimeMin && mDeltaTime <= mDeltaTimeMax,
                    "initial timestep ( %.3e s ) must lie within the minimum/maximum window",
                    ( double ) mDeltaTime );
                mDeltaTimeWish = mDeltaTime ;

                value tSimulationTime = tTimestep->get_value( "simulation time", "s");
                mSimulationTime = tSimulationTime.first ;

                if ( tTimestep->key_exists( "adapt timestep" ) )
                {
                    mAdaptTimestep = tTimestep->get_bool( "adapt timestep" );
                }

                if ( tTimestep->key_exists( "resolve corners" ) )
                {
                    mResolveCorners = tTimestep->get_bool( "resolve corners" );
                    BELFEM_ERROR( mAdaptTimestep || ! mResolveCorners,
                        "timestep: 'resolve corners : true' needs 'adapt timestep : true'" );
                }

                // "scheme" is the preferred key, "method" the legacy alias;
                // without either the default ( bdf1 ) applies
                if ( tTimestep->key_exists( "scheme" ) || tTimestep->key_exists( "method" ) )
                {
                    string tMethod = string_to_lower( tTimestep->key_exists( "scheme" ) ?
                        tTimestep->get_string( "scheme" ) :
                        tTimestep->get_string( "method" ) );

                    if ( tMethod == "bdf1" )
                    {
                        mTimeStepping = EulerMethod::BackwardDifference1 ;
                    }
                    else if ( tMethod == "bdf2" )
                    {
                        mTimeStepping = EulerMethod::BackwardDifference2 ;
                    }
                    else if ( tMethod == "bdf3" )
                    {
                        mTimeStepping = EulerMethod::BackwardDifference3 ;
                    }
                    else if ( tMethod == "bdf4" )
                    {
                        mTimeStepping = EulerMethod::BackwardDifference4 ;
                    }
                    else if ( tMethod == "bdf5" )
                    {
                        mTimeStepping = EulerMethod::BackwardDifference5 ;
                    }
                    else if ( tMethod == "explicit" )
                    {
                        mTimeStepping = EulerMethod::ForwardExplicit ;
                    }
                    else if ( tMethod == "crc" || tMethod == "crank-nicolson" )
                    {
                        mTimeStepping = EulerMethod::CrankNicolson ;
                    }
                    else if ( tMethod == "galerkin" )
                    {
                        mTimeStepping = EulerMethod::Galerkin ;
                    }
                    else
                    {
                        BELFEM_ERROR( false, "unknown time stepping scheme: %s", tMethod.c_str() );
                    }
                }

                // master switch for the Anderson mixing ( opt-in: off by
                // default ). On enables the default depths ( magnetic 3,
                // thermal 1 ) where no explicit per-field depth was given;
                // an explicit depth key always wins, including an explicit
                // 0. Off with an explicit nonzero depth is a contradiction
                if ( tTimestep->key_exists( "anderson stabilization" ) )
                {
                    if ( tTimestep->get_bool( "anderson stabilization" ) )
                    {
                        if ( ! tNonLinear->key_exists( "anderson depth" ) )
                        {
                            mAndersonDepth = 3 ;
                        }
                        if ( ! ( aSection->section_exists( "nonlinear thermal" )
                                 && aSection->section( "nonlinear thermal" )->key_exists( "anderson depth" ) ) )
                        {
                            mAndersonDepth2 = 1 ;
                        }
                    }
                    else
                    {
                        BELFEM_ERROR( ! ( tNonLinear->key_exists( "anderson depth" )
                                          && mAndersonDepth > 0 ),
                            "anderson stabilization : false contradicts anderson depth : %u",
                            ( unsigned int ) mAndersonDepth );

                        if ( aSection->section_exists( "nonlinear thermal" ) )
                        {
                            BELFEM_ERROR( ! ( aSection->section( "nonlinear thermal" )->key_exists( "anderson depth" )
                                              && mAndersonDepth2 > 0 ),
                                "anderson stabilization : false contradicts thermal anderson depth : %u",
                                ( unsigned int ) mAndersonDepth2 );
                        }

                        mAndersonDepth  = 0 ;
                        mAndersonDepth2 = 0 ;
                    }
                }
                if ( tTimestep->key_exists( "save every" ) )
                {
                    string tUnitDef = tTimestep->get_units( "save every" );
                    value tValue = unit_to_si( tUnitDef );
                    BELFEM_ERROR(
                            check_unit( tValue, "s" ),
                            "required unit for the offset of the boundary condition is: s" );
                    mSaveEvery = tTimestep->get_value( "save every", "s").first;
                    BELFEM_ERROR( mSaveEvery > 0.0,
                        "save every must be positive ( is %.3e s ); leave it out to save every step",
                        ( double ) mSaveEvery );
                }
            }

            // Print both opt-in penalties even when off, so the log records what the run used.
            // maxwell::h_ghost couples the thin-shell layer blocks across facets.
            // Chi applies in conductor and thin-shell volumes and in the side connectors.
            if ( mCommRank == 0 )
            {
                const real tEtaP  = mEquation->penalty( 0 );
                const real tKregP = mEquation->penalty( 1 );
                const real tChiP  = mEquation->penalty( 2 );

                string tGhostRow = tEtaP > 0.0 ?
                        sprint( "eta %g, k_reg %g Ohm",
                                ( double ) tEtaP, ( double ) tKregP ) :
                        string( "off" );

                string tGaugeRow = tChiP > 0.0 ?
                        sprint( "chi %g", ( double ) tChiP ) :
                        string( "off" );

                message( InfoLevel::Default,
                    "\n    stabilization penalties :\n"
                    "            * Nitsche ghost ( h-shells )  : %s\n"
                    "            * Coulomb gauge ( h-domains ) : %s",
                    tGhostRow.c_str(),
                    tGaugeRow.c_str() );

                // Anderson is one deck switch driving two depths. The thermal
                // one is only meaningful when the deck has a thermal field,
                // so it is named only then
                string tAndersonRow ;

                if ( mAndersonDepth == 0 && mAndersonDepth2 == 0 )
                {
                    tAndersonRow = "off" ;
                }
                else if ( aSection->section_exists( "nonlinear thermal" ) )
                {
                    tAndersonRow = sprint( "on ( magnetic %u, thermal %u )",
                            ( unsigned int ) mAndersonDepth,
                            ( unsigned int ) mAndersonDepth2 );
                }
                else
                {
                    tAndersonRow = sprint( "on ( depth %u )",
                            ( unsigned int ) mAndersonDepth );
                }

                // ForwardExplicit is the only explicit member of EulerMethod;
                // the BDF family, Crank-Nicolson and Galerkin are all implicit
                message( InfoLevel::Default,
                    "\n    timestepping :\n"
                    "            * %s scheme        : %s\n"
                    "            * Anderson stabilization : %s",
                    mTimeStepping == EulerMethod::ForwardExplicit ? "explicit" : "implicit",
                    to_string( mTimeStepping ).c_str(),
                    tAndersonRow.c_str() );
            }

            // warm-restart policy: opt-out. By default an existing memdump
            // is resumed ( announced by the banner in load_memdump );
            // restart : false ignores it and starts fresh
            if ( tTimestep->key_exists( "restart" ) )
            {
                mAllowRestart = tTimestep->get_bool( "restart" );
            }

            // backstop on the floor escalation; 0 = retry indefinitely
            if ( tTimestep->key_exists( "floor retries" ) )
            {
                int tRetries = tTimestep->get_int( "floor retries" );
                BELFEM_ERROR( tRetries >= 0,
                    "floor retries must not be negative ( is %i )", tRetries );
                mMaxFloorRetries = ( uint ) tRetries ;
            }

            // "compute conditioning" requests the eigenvalue estimate. "mumps error analysis"
            // arms ICNTL(11) around the first solve. The diagnostics are independent.
            // Solver-level values set both fields. The corresponding linear block overrides each
            // field.
            if ( aSection->key_exists( "compute conditioning" ) )
            {
                mComputeConditioning  = aSection->get_bool( "compute conditioning" );
                mComputeConditioning2 = mComputeConditioning ;
            }

            if ( aSection->section_exists( "linear magnetic" )
                 && aSection->section( "linear magnetic" )->key_exists( "compute conditioning" ) )
            {
                mComputeConditioning = aSection->section( "linear magnetic" )
                        ->get_bool( "compute conditioning" );
            }

            if ( aSection->section_exists( "linear thermal" )
                 && aSection->section( "linear thermal" )->key_exists( "compute conditioning" ) )
            {
                mComputeConditioning2 = aSection->section( "linear thermal" )
                        ->get_bool( "compute conditioning" );
            }

            if ( aSection->key_exists( "mumps error analysis" ) )
            {
                mMumpsErrorAnalysis  = aSection->get_bool( "mumps error analysis" );
                mMumpsErrorAnalysis2 = mMumpsErrorAnalysis ;
            }

            if ( aSection->section_exists( "linear magnetic" )
                 && aSection->section( "linear magnetic" )->key_exists( "mumps error analysis" ) )
            {
                mMumpsErrorAnalysis = aSection->section( "linear magnetic" )
                        ->get_bool( "mumps error analysis" );
            }

            if ( aSection->section_exists( "linear thermal" )
                 && aSection->section( "linear thermal" )->key_exists( "mumps error analysis" ) )
            {
                mMumpsErrorAnalysis2 = aSection->section( "linear thermal" )
                        ->get_bool( "mumps error analysis" );
            }

            // Preserve the thermal diagnostic flag when mKernel2 is null.
            // MaxwellFactory::create_controller() parses the flags before set_thermal_kernel() can
            // run.
            mParamsSet = true ;
            this->check_magnetic_diagnostics();

            // The two-argument constructor attaches the thermal kernel before set_params().
            // set_thermal_kernel() checks a later attachment. check_thermal_diagnostics() runs once
            // after both the parameters and the kernel are available.
            if ( mKernel2 != nullptr )
            {
                this->check_thermal_diagnostics();
            }

            // deck-value snapshot of the iteration budgets: the restore
            // targets of the floor escalation ( reset_timestep / finalize )
            mMaxNumIterationsDeck  = mMaxNumIterations ;
            mMaxNumIterations2Deck = mMaxNumIterations2 ;
            mWatchdogWindowDeck    = mWatchdogWindow ;
            mWatchdogWindow2Deck   = mWatchdogWindow2 ;

            // With lockstep counting and an early thermal best near mMinNumIterations2 + 1, cap
            // the window so the watchdog can fire by the magnetic limit. A late best or rising
            // relaxation can still defer the cut. Clamp the deck snapshot so floor retries scale
            // the window and budget together and finalize() restores the clamped value.
            // Test the bound before subtracting to avoid unsigned underflow.
            if ( mIsFullyCoupled && mWatchdogWindow2Deck > 0 )
            {
                const uint tBound =
                    mMaxNumIterationsDeck > mMinNumIterations2 + 1
                    ? mMaxNumIterationsDeck - mMinNumIterations2 - 1
                    : 1 ;
                if ( mWatchdogWindow2Deck > tBound )
                {
                    mWatchdogWindow2Deck = tBound ;
                    mWatchdogWindow2     = tBound ;

                    // a magnetic-only deck also lands here ( fully coupled
                    // is the default and the member is dead without a
                    // thermal kernel ) — only tell the user when the deck
                    // actually has a thermal section
                    if ( mCommRank == 0
                         && aSection->section_exists( "nonlinear thermal" ) )
                    {
                        message( InfoLevel::Default,
                            "\n    thermal watchdog window clamped to %u so it can fire\n"
                            "    before the magnetic iteration ceiling ( %u )",
                            ( unsigned int ) tBound,
                            ( unsigned int ) mMaxNumIterationsDeck );
                    }
                }
            }

            // the depths must reach SolverData even when no anderson key was
            // given ( the opt-in master switch may have filled them );
            // idempotent, and set_thermal_kernel repeats the thermal forward
            // when that kernel links later
            mKernel->dofmgr()->solver_data()->set_anderson_depth( mAndersonDepth );
            if ( mKernel2 != nullptr )
            {
                mKernel2->dofmgr()->solver_data()->set_anderson_depth( mAndersonDepth2 );
            }

            // headroom gate ( see the header ): a nonlinear tolerance the
            // linear solver cannot serve is a config error, caught at setup
            // rather than discovered hours in. Repeated in
            // set_thermal_kernel for a late-linked thermal kernel
            this->check_iterative_solver_headroom(
                mKernel->dofmgr(), mRelativeEpsilonTarget, "magnetic" );
            this->check_compression_headroom(
                mKernel->dofmgr(), mRelativeEpsilonTarget, "magnetic" );
            if ( mKernel2 != nullptr )
            {
                this->check_iterative_solver_headroom(
                    mKernel2->dofmgr(), mRelativeEpsilonTarget2, "thermal" );
                this->check_compression_headroom(
                    mKernel2->dofmgr(), mRelativeEpsilonTarget2, "thermal" );
            }
        }

        void
        Controller::set_thermal_kernel( Kernel * aKernel )
        {
            mKernel2 = aKernel ;
            mMesh2 = aKernel->mesh() ;
            mEquation2 = reinterpret_cast<IWG_Timestep *>(mKernel2->dofmgr()->iwg()) ;
            mEquation2->set_algorithm( mAlgorithmThermal ) ;
            mKernel2->set_controller( this );

            // forward the mixing depth if set_params ran before the thermal
            // kernel was linked ( set_anderson_depth is idempotent )
            if ( mAndersonDepth2 > 0 )
            {
                mKernel2->dofmgr()->solver_data()->set_anderson_depth( mAndersonDepth2 );
            }

            // late-attached thermal kernel: arm the soft-fail contract
            // ( cf. the constructor )
            if ( mKernel2->dofmgr()->solver() != nullptr )
            {
                mKernel2->dofmgr()->solver()->wrapper()->set_soft_fail( true );
            }

            // late-attached thermal kernel: repeat the headroom gate and
            // the compression check that set_params could not run against
            // a null kernel
            this->setup_thermal_eigen();
            this->check_thermal_diagnostics();
            this->check_iterative_solver_headroom(
                mKernel2->dofmgr(), mRelativeEpsilonTarget2, "thermal" );
            this->check_compression_headroom(
                mKernel2->dofmgr(), mRelativeEpsilonTarget2, "thermal" );

            // the thermal kernel never receives a material assignment of its
            // own ( auto_set_materials only works across dof managers of one
            // kernel ): share the maxwell-side material so that phi-type
            // domains ( Buffer, Ferro ) can evaluate density, cp and lambda
            // in T_phi
            for ( Block * tBlock : mKernel2->dofmgr()->blocks() )
            {
                if ( tBlock->material() == nullptr )
                {
                    tBlock->set_material( mKernel->dofmgr()->block( tBlock->id() )->material() );
                }
            }

            // relink the maxwell data helpers on both kernels so that they
            // see the thermal kernel (rebuilds any already-allocated helper)
            for ( Block * tBlock : mKernel->dofmgr()->blocks() )
            {
                if ( tBlock->calculator() != nullptr )
                {
                    tBlock->calculator()->link_maxwell( mKernel, mKernel2 );
                }
            }
            for ( Block * tBlock : mKernel2->dofmgr()->blocks() )
            {
                if ( tBlock->calculator() != nullptr )
                {
                    tBlock->calculator()->link_maxwell( mKernel, mKernel2 );
                }
            }
        }

        real Controller::simulation_time() const
        {
            return mSimulationTime ;
        }

        bool
        Controller::save() const
        {
            // without a save grid, every converged step is stored
            return mSaveEvery == 0.0 || reaches_save_point( mTime0, mTime, mSaveEvery );
        }

        void
        Controller::set_circuit( Circuit * aCircuit )
        {
            BELFEM_ASSERT( mCircuit == nullptr, "Circuit already set" ) ;
            BELFEM_ASSERT( mKernel != nullptr, "Kernel not set");

            mCircuit = aCircuit ;
            mCircuitCurrentBCs.clear();
            mCircuitVoltageBCs.clear();

            for ( PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions() )
            {
                if ( tBC->type() == BoundaryConditionType::CircuitCurrent )
                {
                    mCircuitCurrentBCs.push( tBC );
                }
                else if ( tBC->type() == BoundaryConditionType::CircuitVoltage )
                {
                    mCircuitVoltageBCs.push( tBC );
                }
            }

            // a deck without a circuit passes nullptr, on every rank
            if ( mCircuit == nullptr )
            {
                return ;
            }

            if ( mCommRank == 0 )
            {
                const index_t tNumPairs = mCircuitVoltageBCs.size() ;
                BELFEM_ERROR( tNumPairs == mCircuit->number_of_terminal_pairs(),
                    "%lu circuit voltage conditions for %lu terminal pairs",
                    ( long unsigned int ) tNumPairs,
                    ( long unsigned int ) mCircuit->number_of_terminal_pairs() );

                // the abstract dofs in the order of impose_voltage_bcs()
                index_t tCount = 0 ;
                for ( PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions() )
                {
                    if ( tBC->type() == BoundaryConditionType::Current
                      || tBC->type() == BoundaryConditionType::CircuitCurrent ) ++tCount ;
                }
                mCircuitDofs.clear() ;
                for ( PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions() )
                {
                    if ( tBC->type() == BoundaryConditionType::CircuitVoltage )
                    {
                        BELFEM_ERROR( tCount < mKernel->dofmgr()->abstract_dofs().size(),
                            "circuit terminal pair '%s' has no current in the field problem", tBC->label().c_str() );
                        Dof * tDof = mKernel->dofmgr()->abstract_dofs()( tCount );
                        BELFEM_ERROR( ! tDof->is_fixed(),
                            "the current of circuit terminal pair '%s' is prescribed", tBC->label().c_str() );
                        mCircuitDofs.push( tDof );
                    }
                    if ( tBC->type() == BoundaryConditionType::Voltage
                      || tBC->type() == BoundaryConditionType::CircuitVoltage ) ++tCount ;
                }

                mCircuitCurrents.set_size( tNumPairs, 0.0 );
                mCircuitVoltages.set_size( tNumPairs, 0.0 );
                mCircuitImpedance.set_size( tNumPairs, tNumPairs, 0.0 );
                mCircuitBlock.set_size( tNumPairs, tNumPairs, 0.0 );
            }
        }

        namespace
        {
            //! Master only, after the fields named in aLabels were loaded. Counts the consecutive history levels
            //! that every dof field has with its own length. Returns false if a dof field was not loaded.
            bool
            count_history_levels( const IWG_Timestep * aEquation, DofManager * aDofMgr,
                                  const Cell< string > & aLabels, uint & aNumLevels )
            {
                const auto tLoaded = [ & ]( const string & aLabel )
                {
                    return std::find( aLabels.begin(), aLabels.end(), aLabel ) != aLabels.end() ;
                };

                Cell< string > tParents ;
                Cell< string > tHistory ;
                aEquation->history_field_labels( tParents, tHistory, 1 );

                aNumLevels = aDofMgr->iwg()->timestepping_order() ;
                for ( const string & tParent : tParents )
                {
                    if ( ! tLoaded( tParent ) ) return false ;

                    const index_t tLength = aDofMgr->mesh()->field( tParent )->data().length() ;
                    for ( uint k = 0; k < aNumLevels; ++k )
                    {
                        const string tLabel = tParent + std::to_string( k );
                        if ( ! tLoaded( tLabel ) || aDofMgr->mesh()->field( tLabel )->data().length() != tLength )
                        {
                            aNumLevels = k ;
                        }
                    }
                }
                return true ;
            }

            //! Limits both numbers to the available earlier states. BDF1 can resume without any, but
            //! restore_history_state() requires a positive count.
            void
            limit_step_count( uint & aStepCount, uint & aNumLevels, const uint aOrder,
                              const string & aPath, const char * aEquationName )
            {
                aNumLevels = std::min( aNumLevels, aStepCount );
                BELFEM_ERROR( aNumLevels > 0 || aStepCount == 0 || aOrder < 2,
                    "memdump %s holds no earlier state for the %s equation, but the scheme has order %u",
                    aPath.c_str(), aEquationName, ( unsigned int ) aOrder );
                aStepCount = std::min( aStepCount, std::max( aNumLevels, 1u ) );
            }
        }

//------------------------------------------------------------------------------

        void
        Controller::synchronize_history_fields(
                IWG_Timestep * aEquation,
                DofManager   * aDofMgr,
                const uint     aStepCount,
                const string & aPath,
                const char   * aEquationName )
        {
            // The resumed step shifts before it assembles. It needs pre-shift levels 0..r-1,
            // where r = min(count, order-1). Mid-ramp this is one deeper than the scalar restore's
            // min(count-1, order-1, 4). The depths agree once the ramp saturates.
            // The first shift fills level order-1 from order-2 for orders above one.
            // timestepping_order() uses the base pointer because the IWG_Timestep override is
            // private.
            uint tOrder = aDofMgr->iwg()->timestepping_order() ;
            uint tRequired = std::min( aStepCount,
                                       tOrder > 0 ? tOrder - 1 : 0 );
            if ( tRequired == 0 ) return ;

            // pass only the levels verified below: FieldData::distribute has no empty guard,
            // so a never-filled history level would fault on a parallel restart
            Cell< string > tParents ;
            Cell< string > tHistory ;
            aEquation->history_field_labels( tParents, tHistory, tRequired );
            if ( tHistory.size() == 0 ) return ;

            // Rank 0 holds the loaded levels. All ranks participate in distributing them to the
            // worker history fields, including edge and face strides. Saving needs no collection
            // because the solves update the full solution on rank 0, where the shift builds
            // history.
            aDofMgr->distribute_fields( tHistory );

            for ( const string & tLabel : tParents )
            {
                const index_t tParentLength =
                    aDofMgr->mesh()->field( tLabel )->data().length() ;

                for ( uint s = 0; s < tRequired; ++s )
                {
                    const string tOldLabel = tLabel + std::to_string( s );
                    const index_t tLength =
                        aDofMgr->mesh()->field( tOldLabel )->data().length() ;

                    // a named error here is the difference between this
                    // line and the raw SEGV / bounds throw the first
                    // execution of this path produced: whatever
                    // corrupts a level, THIS names the field and rank
                    BELFEM_ERROR( tLength == tParentLength,
                        "BDF history restore incomplete ( %s ): field '%s' has length %lu on rank %u, expected %lu\n"
                        "( memdump %s promises %u history steps ) - the dump's history is unusable",
                        aEquationName,
                        tOldLabel.c_str(),
                        ( long unsigned int ) tLength,
                        ( unsigned int ) mCommRank,
                        ( long unsigned int ) tParentLength,
                        aPath.c_str(),
                        ( unsigned int ) aStepCount );
                }
            }
        }

        void
        Controller::save_memdump( const string & aPath )
        {
            if ( mCommRank == 0 )
            {

                HDF5 tFile( aPath, FileMode::NEW );

                tFile.create_group( "meta" );
                mMesh->save_meta( tFile.active_group(), mRunningTimeStep );

                // active_group() returns by value, the helper needs an lvalue
                hid_t  tGroup  = tFile.active_group() ;
                herr_t tStatus = 0 ;
                hdf5::save_scalar_to_file( tGroup, "delta_time", mDeltaTime, tStatus );
                hdf5::save_scalar_to_file( tGroup, "delta_time_wish", mDeltaTimeWish, tStatus );

                if ( mMesh->has_periodicity() && mMesh->thin_shells().size() > 0 )
                {
                    hdf5::save_scalar_to_file( tGroup, "periodic_thinshell", ( uint ) 1, tStatus );
                }

                if ( mMesh->has_periodicity() && mEquation2 != nullptr && mEquation2->ties_nodes_over_period() )
                {
                    hdf5::save_scalar_to_file( tGroup, "periodic_temperature", ( uint ) 1, tStatus );
                }

                if ( mesh::has_buffer_layers( mMesh ) )
                {
                    hdf5::save_scalar_to_file( tGroup, "buffer_rim", mMesh->buffer_rim_tag(), tStatus );
                }

                if ( mesh::coating_trace( mMesh ) == mesh::CoatingTrace::Tied )
                {
                    hdf5::save_scalar_to_file( tGroup, "coating_tied", ( uint ) 1, tStatus );
                }

                {
                    // the reader expects five entries; the two zeros are ignored
                    const Vector< real > tSums = { mTimeErrorSums.mError, mTimeErrorSums.mRate, 0.0, 0.0,
                                                   mTimeErrorSums.mNumSkipped };
                    hdf5::save_vector_to_file( tGroup, "time_error_sums", tSums, tStatus );
                    hdf5::save_scalar_to_file( tGroup, "time_error_corners", mTimeErrorSums.mNumAtCorner, tStatus );
                }

                // BDF state lets a warm start resume at full order. bdf_last_dt is the last completed
                // step h_n of each equation.
                {
                    Vector< real > tH ;
                    uint tStepCount ;
                    real tLastDt ;

                    mEquation->save_history_state( tH, tStepCount, tLastDt );
                    hdf5::save_vector_to_file( tGroup, "bdf_h", tH, tStatus );
                    hdf5::save_scalar_to_file( tGroup, "bdf_step_count",
                        static_cast< index_t >( tStepCount ), tStatus );
                    hdf5::save_scalar_to_file( tGroup, "bdf_last_dt", tLastDt, tStatus );

                    if ( mEquation2 != nullptr )
                    {
                        mEquation2->save_history_state( tH, tStepCount, tLastDt );
                        hdf5::save_vector_to_file( tGroup, "bdf_h2", tH, tStatus );
                        hdf5::save_scalar_to_file( tGroup, "bdf_step_count2",
                            static_cast< index_t >( tStepCount ), tStatus );
                        hdf5::save_scalar_to_file( tGroup, "bdf_last_dt2", tLastDt, tStatus );
                    }
                }

                tFile.close_active_group();

                tFile.create_group( "fields" );
                mMesh->save_fields( tFile.active_group() );
                tFile.close_active_group();

                if ( mMesh->number_of_global_variables() > 0 )
                {
                    tFile.create_group( "globals" );
                    mMesh->save_globals( tFile.active_group() );
                    tFile.close_active_group();
                }

                if ( mMesh2 != nullptr )
                {
                    tFile.create_group( "fields2" );

                    mMesh2->save_fields( tFile.active_group() );
                    tFile.close_active_group();

                    if ( mMesh2->number_of_global_variables() > 0 )
                    {
                        tFile.create_group( "globals2" );
                        mMesh2->save_globals( tFile.active_group() );
                        tFile.close_active_group();
                    }
                }

                if ( mCircuit != nullptr )
                {
                    tFile.create_group( "circuit" );
                    mCircuit->save_state( tFile.active_group() );
                    tFile.close_active_group();
                }
                tFile.close();
            }
            comm_barrier();
        }

        void
        Controller::load_memdump( const string & aPath )
        {
            // BDF integrator state from the dump ( flags + payload live
            // outside the rank-0 block: every rank takes the broadcasts )
            uint tHaveBdf = 0, tHaveBdf2 = 0 ;
            Vector< real > tBdfH, tBdfH2 ;
            uint tBdfStepCount = 0, tBdfStepCount2 = 0 ;
            real tBdfLastDt = 0.0, tBdfLastDt2 = 0.0 ;
            uint tNumLevels = 0, tNumLevels2 = 0 ;
            uint tValidSums = 1, tHaveFields = 1, tValidCircuit = 1 ;
            string tCircuitReport ;
            mFullMatricesValid = false ;

            bool tExists = false ;

            if ( mCommRank == 0 )
            {
                tExists = file_exists( aPath );

                // warm restart is opt-OUT: by default an existing dump is
                // resumed ( announced by the banner below ); a deck sets
                // timestep { restart : false ; } to ignore it and start
                // fresh — the dump is then overwritten at the first save
                if ( tExists && ! mAllowRestart )
                {
                    if ( gLog.info_level() > 0 )
                    {
                        std::cout << "   found " << aPath
                            << " — ignoring it ( restart : false ); starting fresh"
                            << std::endl ;
                    }
                    tExists = false ;
                }
                broadcast( tExists );

                if ( tExists )
                {
                    HDF5 tFile( aPath, FileMode::OPEN_RDONLY );
                    tFile.select_group( "meta" );
                    mRunningTimeStep = mMesh->load_meta( tFile.active_group() );

                    hid_t tGroup = tFile.active_group() ;

                    // tying the layers of a periodic thin shell turns edges, so the edge history of a
                    // dump without the key has the wrong sign there; the checksum does not see edges
                    BELFEM_ERROR(
                        ! mMesh->has_periodicity() || mMesh->thin_shells().size() == 0
                        || hdf5::dataset_exists( tGroup, "periodic_thinshell" ),
                        "%s was written without the periodic ties of the thin shell layers and cannot be "
                        "resumed. Delete it, or set restart : false in the timestep section.",
                        aPath.c_str() );

                    // slave history is read as saved; without the periodic temperature tie
                    // it was not the master's
                    BELFEM_ERROR(
                        ! mMesh->has_periodicity() || mEquation2 == nullptr
                        || ! mEquation2->ties_nodes_over_period()
                        || hdf5::dataset_exists( tGroup, "periodic_temperature" ),
                        "%s was written without the periodic tie of the temperature and cannot be "
                        "resumed. Delete it, or set restart : false in the timestep section.",
                        aPath.c_str() );

                    // without the tie, part of the saved current may run along the rim of a buffer
                    if ( mesh::has_buffer_layers( mMesh ) )
                    {
                        BELFEM_ERROR( hdf5::dataset_exists( tGroup, "buffer_rim" ),
                            "%s was written with an open potential step at the rims of the buffer layers and "
                            "cannot be resumed. Delete it, or set restart : false in the timestep section.",
                            aPath.c_str() );

                        herr_t   tStatus = 0 ;
                        uint64_t tTag = 0 ;
                        hdf5::load_scalar_from_file( tGroup, "buffer_rim", tTag, tStatus );
                        BELFEM_ERROR( tTag == mMesh->buffer_rim_tag(),
                            "%s was written with other nodes tied at the rims of the buffer layers and cannot "
                            "be resumed. Check the symmetry planes, delete the file, or set restart : false in "
                            "the timestep section.",
                            aPath.c_str() );
                    }

                    // the mesh checksum excludes the sources of the wall edges
                    {
                        const mesh::CoatingTrace tTrace = mesh::coating_trace( mMesh );

                        BELFEM_ERROR(
                            tTrace == mesh::CoatingTrace::None
                            || tTrace == ( hdf5::dataset_exists( tGroup, "coating_tied" ) ?
                                           mesh::CoatingTrace::Tied : mesh::CoatingTrace::Free ),
                            "the tie of the coating walls recorded in %s does not match the mesh, so the run "
                            "cannot resume from it. It may come from an older version. Delete it, or "
                            "set restart : false in the timestep section.",
                            aPath.c_str() );
                    }

                    // dumps without delta_time_wish hold the next timestep under delta_time
                    const string tLabel = hdf5::dataset_exists( tGroup, "delta_time_wish" ) ?
                                          "delta_time_wish" : "delta_time" ;
                    if ( hdf5::dataset_exists( tGroup, tLabel ) )
                    {
                        herr_t tStatus = 0 ;
                        hdf5::load_scalar_from_file( tGroup, tLabel, mDeltaTimeWish, tStatus );

                        // a corrupt dump must fail here, not propagate a NaN
                        // through the clamp into the time loop
                        BELFEM_ERROR( std::isfinite( mDeltaTimeWish ) && mDeltaTimeWish > 0.0,
                            "corrupt %s in memdump %s", tLabel.c_str(), aPath.c_str() );
                    }

                    mTimeErrorSums = TimeErrorSums() ;
                    if ( hdf5::dataset_exists( tGroup, "time_error_sums" ) )
                    {
                        herr_t tStatus = 0 ;
                        Vector< real > tSums ;
                        try
                        {
                            hdf5::load_vector_from_file( tGroup, "time_error_sums", tSums, tStatus );
                        }
                        catch ( const std::exception & )
                        {
                            // the other ranks wait for the common refusal below
                            tSums.set_size( 0 );
                        }
                        tValidSums = tSums.length() == 5 ;
                        for ( uint k = 0; k < tSums.length(); ++k )
                        {
                            if ( ! std::isfinite( tSums( k ) ) || tSums( k ) < 0.0 ) tValidSums = 0 ;
                        }
                        if ( tValidSums > 0 )
                        {
                            mTimeErrorSums.mError      = tSums( 0 );
                            mTimeErrorSums.mRate       = tSums( 1 );
                            mTimeErrorSums.mNumSkipped = tSums( 4 );
                        }
                    }
                    if ( hdf5::dataset_exists( tGroup, "time_error_corners" ) )
                    {
                        herr_t tStatus = 0 ;
                        real & tNumAtCorner = mTimeErrorSums.mNumAtCorner ;
                        hdf5::load_scalar_from_file( tGroup, "time_error_corners", tNumAtCorner, tStatus );
                        if ( ! std::isfinite( tNumAtCorner ) || tNumAtCorner < 0.0 ) tValidSums = 0 ;
                    }

                    // BDF integrator state ( read here while /meta is open;
                    // broadcast + restore happen after the field synch below )
                    // presence = ALL THREE keys; a partial triple is a
                    // corrupt dump and must fail with a NAMED error here,
                    // not through the generic HDF5 helper downstream
                    {
                        const bool tH  = hdf5::dataset_exists( tGroup, "bdf_h" );
                        const bool tC  = hdf5::dataset_exists( tGroup, "bdf_step_count" );
                        const bool tD  = hdf5::dataset_exists( tGroup, "bdf_last_dt" );

                        BELFEM_ERROR( tH == tC && tC == tD,
                            "incomplete BDF history ( magnetic ) in memdump %s",
                            aPath.c_str() );

                        if ( tH )
                        {
                            herr_t tStatus = 0 ;
                            index_t tCount = 0 ;
                            hdf5::load_vector_from_file( tGroup, "bdf_h", tBdfH, tStatus );
                            hdf5::load_scalar_from_file( tGroup, "bdf_step_count", tCount, tStatus );
                            hdf5::load_scalar_from_file( tGroup, "bdf_last_dt", tBdfLastDt, tStatus );
                            tBdfStepCount = static_cast< uint >( tCount );
                            tHaveBdf = 1 ;
                        }
                    }
                    {
                        const bool tH  = hdf5::dataset_exists( tGroup, "bdf_h2" );
                        const bool tC  = hdf5::dataset_exists( tGroup, "bdf_step_count2" );
                        const bool tD  = hdf5::dataset_exists( tGroup, "bdf_last_dt2" );

                        BELFEM_ERROR( tH == tC && tC == tD,
                            "incomplete BDF history ( thermal ) in memdump %s",
                            aPath.c_str() );

                        if ( tH )
                        {
                            herr_t tStatus = 0 ;
                            index_t tCount = 0 ;
                            hdf5::load_vector_from_file( tGroup, "bdf_h2", tBdfH2, tStatus );
                            hdf5::load_scalar_from_file( tGroup, "bdf_step_count2", tCount, tStatus );
                            hdf5::load_scalar_from_file( tGroup, "bdf_last_dt2", tBdfLastDt2, tStatus );
                            tBdfStepCount2 = static_cast< uint >( tCount );
                            tHaveBdf2 = 1 ;
                        }
                    }

                    tFile.close_active_group();
                    tFile.select_group( "fields" );
                    Cell< string > tLabels, tLabels2 ;
                    {
                        hid_t  tFields = tFile.active_group() ;
                        herr_t tStatus = 0 ;
                        hdf5::load_strings_from_file( tFields, "labels", tLabels, tStatus );
                    }
                    mMesh->load_fields( tFile.active_group() );
                    tFile.close_active_group();

                    if ( hdf5::group_exists( tFile.active_group(), "globals"))
                    {
                        tFile.select_group( "globals" );
                        mMesh->load_globals( tFile.active_group() );
                        mLastLoss = mMesh->global_variable( "dotQ" )->value() ;
                        tFile.close_active_group();
                    }

                    if ( mMesh2 != nullptr && hdf5::group_exists( tFile.active_group(), "fields2"))
                    {
                        tFile.select_group( "fields2" );
                        hid_t  tFields = tFile.active_group() ;
                        herr_t tStatus = 0 ;
                        hdf5::load_strings_from_file( tFields, "labels", tLabels2, tStatus );
                        mMesh2->load_fields( tFile.active_group() );
                        tFile.close_active_group();
                        if ( hdf5::group_exists( tFile.active_group(), "globals2"))
                        {
                            tFile.select_group( "globals2" );
                            mMesh2->load_globals( tFile.active_group() );
                            tFile.close_active_group();
                        }
                    }

                    // on a shared mesh, each group holds the fields of both equations
                    if ( mMesh2 == mMesh )
                    {
                        for ( const string & tLabel : tLabels2 ) tLabels.push( tLabel );
                        tLabels2 = tLabels ;
                    }

                    if ( ! count_history_levels( mEquation, mKernel->dofmgr(), tLabels, tNumLevels )
                         || ( mKernel2 != nullptr
                              && ! count_history_levels( mEquation2, mKernel2->dofmgr(), tLabels2, tNumLevels2 ) ) )
                    {
                        tHaveFields = 0 ;
                    }

                    if ( mCircuit != nullptr )
                    {
                        if ( hdf5::group_exists( tFile.active_group(), "circuit") )
                        {
                            try
                            {
                                tFile.select_group( "circuit" );
                                mCircuit->load_state( tFile.active_group() );
                                tFile.close_active_group();
                            }
                            catch ( const std::exception & tException )
                            {
                                tCircuitReport = tException.what() ;
                                tValidCircuit  = 0 ;
                            }
                        }
                        else
                        {
                            tCircuitReport = "the file has no circuit state" ;
                            tValidCircuit  = 0 ;
                        }
                    }
                    tFile.close();
                }
            }
            else
            {
                broadcast( tExists );
            }
            comm_barrier();

            if ( tExists )
            {
                // no rank may throw before all know all results
                broadcast( tValidSums );
                broadcast( tHaveFields );
                broadcast( tValidCircuit );
                BELFEM_ERROR( tValidSums > 0, "corrupt time_error_sums in memdump %s", aPath.c_str() );
                BELFEM_ERROR( tHaveFields > 0,
                    "memdump %s lacks a field of the solution and cannot be resumed. "
                    "Start fresh with timestep { restart : false ; }.", aPath.c_str() );
                BELFEM_ERROR( tValidCircuit > 0,
                    "the circuit cannot be resumed from memdump %s: %s\n"
                    "       Start fresh with timestep { restart : false ; }.", aPath.c_str(),
                    mCommRank == 0 ? tCircuitReport.c_str() : "see rank 0" );

                broadcast( mKernel->mesh()->time_step() );
                broadcast( mKernel->mesh()->time_stamp() );

                // the dump stores the index of the Exodus frame just written
                // ( the drivers dump right after save() ); resume at the next one
                mMeshTimeStep = mKernel->mesh()->time_step() + 1 ;
                mTime = mKernel->mesh()->time_stamp();

                // slave the thermal clock to the restored magnetic time: a dump
                // is only ever written after the segregated catch-up loop has
                // equalized the two clocks — without this, a
                // segregated warm restart re-integrates thermal from t = 0 and
                // rotates the restored BDF history into garbage
                mTime2 = mTime ;

                broadcast( mRunningTimeStep );
                broadcast( tHaveBdf );
                broadcast( tHaveBdf2 );

                BELFEM_ERROR( tHaveBdf > 0,
                    "memdump %s carries no magnetic BDF history "
                    "( bdf_h / bdf_step_count / bdf_last_dt ). Either the dump "
                    "predates 2026-08-15 or it is truncated; either way it cannot "
                    "be resumed. Start fresh with timestep { restart : false ; }.",
                    aPath.c_str() );

                if ( mEquation2 != nullptr )
                {
                    BELFEM_ERROR( tHaveBdf2 > 0,
                        "memdump %s carries no thermal BDF history "
                        "( bdf_h2 / bdf_step_count2 / bdf_last_dt2 ), but this is a "
                        "coupled run. Either the dump is magnetic-only or it predates "
                        "2026-08-15. Start fresh with timestep { restart : false ; }.",
                        aPath.c_str() );
                }

                // warm-start timestep: rank 0 holds the dumped value ( or the
                // deck initial for older dumps ) — every rank takes this
                // collective, no HDF5 on non-root
                broadcast( mDeltaTimeWish );
                mDeltaTimeWish = std::clamp( mDeltaTimeWish, mDeltaTimeMin, mDeltaTimeMax );

                // cap the RE-ENTRY step at the deck's initial
                // timestep. This is a restart-entry cap, not the normal growth
                // limiter: it prevents the first post-restart solve from
                // initialising at a large dt. Not announced on its own: the
                // WARM RESTART banner below prints the delta t that results
                if ( mDeltaTimeWish > mDeltaTimeInitial )
                {
                    mDeltaTimeWish = mDeltaTimeInitial ;
                }

                // Seed mode preserves restored fields that full initialization would overwrite
                // with fixed degree-of-freedom values. Those values stay stale until the first
                // compute_boundary_conditions() call, which runs before assembly.
                mKernel->dofmgr()->initialize( true );

                // synchronize the fields ( globals stay rank-0-only by
                // design — the dump restored them on the master mesh and
                // no worker code reads them )
                mKernel->dofmgr()->distribute_fields( mKernel->dofmgr()->iwg()->all_fields() );

                // A manager initialized before the load, such as the thermal manager in the
                // factory, needs reseeding for the Picard residual to see the restored fields.
                // A manager just initialized in seed mode already has these values.
                mKernel->dofmgr()->seed_dof_values() ;

                if ( mKernel2 != nullptr )
                {
                    mKernel2->dofmgr()->initialize( true );
                    mKernel2->dofmgr()->distribute_fields( mKernel2->dofmgr()->iwg()->all_fields() );
                    mKernel2->dofmgr()->seed_dof_values() ;
                }

                // a restored state has no valid mixing history ( defensive:
                // the history is never persisted )
                this->anderson_clear_magnetic() ;
                this->anderson_clear_thermal() ;

                // BDF warm start: broadcast the integrator payload and
                // restore it on EVERY rank ( each rank computes its own
                // coefficients ). Present-but-invalid data is a hard error
                // ( delta_time precedent ). The flags were broadcast and
                // REQUIRED above, so the guard here is now structural
                if ( tHaveBdf > 0 )
                {
                    broadcast( tBdfH );
                    broadcast( tBdfStepCount );
                    broadcast( tNumLevels );
                    limit_step_count( tBdfStepCount, tNumLevels, mKernel->dofmgr()->iwg()->timestepping_order(), aPath, "magnetic" );
                    broadcast( tBdfLastDt );

                    // The numbered levels are outside all_fields(), so the earlier distribution
                    // missed them.
                    // Initialization ensures the fields exist. Distribute them and verify their
                    // lengths on every rank before restoring the integrator state.
                    this->synchronize_history_fields( mEquation,
                        mKernel->dofmgr(), tBdfStepCount, aPath,
                        "magnetic" );

                    BELFEM_ERROR( mEquation->restore_history_state(
                            tBdfH, tBdfStepCount, tBdfLastDt ),
                        "invalid BDF history in memdump %s ( magnetic )",
                        aPath.c_str() );

                    this->restore_history( tNumLevels, tBdfH, tBdfLastDt );

                    mDeltaTime0 = tBdfLastDt ;
                    if ( mAdaptTimestep )
                    {
                        mDeltaTimeWish = std::min( mDeltaTimeWish, gTimestepRatioMax * mDeltaTime0 );
                    }
                }
                // flag already broadcast and required above -- re-broadcasting
                // it here would be a second collective against the ranks' one
                if ( tHaveBdf2 > 0 && mEquation2 != nullptr )
                {
                    broadcast( tBdfH2 );
                    broadcast( tBdfStepCount2 );
                    broadcast( tNumLevels2 );
                    limit_step_count( tBdfStepCount2, tNumLevels2, mKernel2->dofmgr()->iwg()->timestepping_order(), aPath, "thermal" );
                    broadcast( tBdfLastDt2 );

                    this->synchronize_history_fields( mEquation2,
                        mKernel2->dofmgr(), tBdfStepCount2, aPath,
                        "thermal" );

                    BELFEM_ERROR( mEquation2->restore_history_state(
                            tBdfH2, tBdfStepCount2, tBdfLastDt2 ),
                        "invalid BDF history in memdump %s ( thermal )",
                        aPath.c_str() );
                }

                // raw cout like the WARM RESTART banner below, and inside
                // the same guard: message( Default ) is silent at Minimal
                // info level, and a cold-start MUST not be silent
                if ( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    if ( tHaveBdf > 0 )
                    {
                        std::cout << sprint(
                            "    warm start resumes the BDF history ( magnetic%s )",
                            ( tHaveBdf2 > 0 && mEquation2 != nullptr ) ? " + thermal" : "" )
                            << std::endl ;

                        // the cold-start arms that used to live here are gone:
                        // both triples are REQUIRED above, so a dump
                        // without them never reaches this banner
                    }
                }

                mWarmStarted = true ;
                mRestartTime = mTime ;

                const real tNextStep = this->next_timestep() ;

                // a warm restart must be VISIBLE: say where the run resumes
                if ( mCommRank == 0 && gLog.info_level() > 0 )
                {
                    std::cout << "   ┌───────────────────────────────────────────────────────────────────────┐" << std::endl ;
                    string tLine = sprint(
                        " WARM RESTART from %s", aPath.c_str() );
                    std::cout << sprint( "   │%-71s│", tLine.c_str() ) << std::endl ;
                    // print the step the first assembly will carry ( the loop
                    // increments mRunningTimeStep before assembling ), so the
                    // banner matches the step headers and is safe to copy into
                    // BELFEM_DUMP_SYSTEM_STEP
                    tLine = sprint(
                        " resuming at t = %.4f ms, next step %u, delta t = %.4f ms",
                        mTime * 1000.0,
                        ( unsigned int ) ( mRunningTimeStep + 1 ),
                        tNextStep * 1000.0 );
                    std::cout << sprint( "   │%-71s│", tLine.c_str() ) << std::endl ;
                    std::cout << "   └───────────────────────────────────────────────────────────────────────┘" << std::endl ;
                }
            }
        }

        void
        Controller::print_physics_stats()
        {
            BELFEM_ASSERT( mCommRank == 0,
                "Only root may call Controller::print_physics_stats() " );

            // same 20/25/24 column geometry as print_header. The divider
            // continues the section the caller left open, or opens a fresh
            // one when the last thing printed was a closed box
            std::cout << ( mBoxSectionOpen ?
                "   ├────────────────────┼─────────────────────────┼────────────────────────┤" :
                "   ├────────────────────┬─────────────────────────┬────────────────────────┤" )
                << std::endl ;

            // the temperature cell says what its number is: T_max is the
            // live maximum of the nodal field in a coupled run, T_bulk the
            // fixed value a magnetic-only run holds its materials at
            // ( get_Tmax returns the one that applies ). The label is
            // right-aligned so the colon sits in the same column either way
            const string tTcell = sprint( "%7s : %10.4f K  ",
                mKernel2 != nullptr ? "T_max" : "T_bulk", this->get_Tmax() );

            if ( ! mMesh->field_exists( "JJCz" ) )
            {
                // no postprocessor has ever written the field: the cell stays
                // EMPTY rather than carrying a zero that would read as a
                // measurement
                std::cout << sprint( "   │%s│                         │%s│",
                    this->excitation_cell().c_str(), tTcell.c_str() ) << std::endl ;
            }
            else if ( mPostProcessed )
            {
                // the postprocessor ran on THIS state, so the field is live
                std::cout << sprint( "   │%s│  J/Jc_max : %10.6f  │%s│",
                    this->excitation_cell().c_str(), this->get_JJCmax(), tTcell.c_str() ) << std::endl ;
            }
            else
            {
                // J/Jc is refreshed only where the postprocessor runs, which
                // is on saved steps. Between two saves the number is the one
                // measured at the last save, and the asterisk says so --
                // recomputing it here would rescan the SAME old field and
                // dress a stale value as a fresh one
                std::cout << sprint( "   │%s│  J/Jc_max : %10.6f ⃰ │%s│",
                    this->excitation_cell().c_str(), mLastJJcMax, tTcell.c_str() ) << std::endl ;
            }

            std::cout << "   ├────────────────────┴─────────────────────────┴────────────────────────┤" << std::endl ;
            mBoxSectionOpen = false ;
        }
    } // namespace fem
}
