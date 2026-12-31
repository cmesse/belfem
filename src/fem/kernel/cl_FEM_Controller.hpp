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
#ifndef CL_FEM_CONTROLLER_HPP
#define CL_FEM_CONTROLLER_HPP
#include "cl_FEM_DofMgr_SolverData.hpp"
#include "typedefs.hpp"
#include "cl_Timer.hpp"
#include "cl_Input_Section.hpp"
#include "cl_Circuit.hpp"
#include "cl_FEM_PhysicalBoundaryCondition.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_ShiftRegister.hpp"
#include "cl_FEM_StepHistory.hpp"

namespace belfem
{
    class Mesh ;

    namespace fem
    {
        class Kernel ;
        class IWG_Timestep ;

        /**
         * @brief Nonlinear iteration controller: relaxation, timestep adaptation and convergence policy.
         *
         * @ingroup grp_fem_kernel
         * @see @ref fem_kernel_nonlinear_controller_theory
         */
        class Controller
        {
            const proc_t   mCommRank ;
            const proc_t   mCommSize ;
            Kernel       * mKernel = nullptr ;
            IWG_Timestep * mEquation = nullptr ;
            Mesh         * mMesh = nullptr ;
            Kernel       * mKernel2   = nullptr ;
            IWG_Timestep * mEquation2 = nullptr ;
            Mesh         * mMesh2     = nullptr ;
            Circuit      * mCircuit   = nullptr ;

            real mTime = 0.0 ;
            real mDeltaTime = BELFEM_QUIET_NAN ;

            //! last accepted step
            real mDeltaTime0 = BELFEM_QUIET_NAN ;

            //! the wish: the timestep the control asks for. The step taken, mDeltaTime, can be shorter
            real mDeltaTimeWish = BELFEM_QUIET_NAN ;

            //! The deck's initial timestep, kept as parsed. It caps the warm restart's re-entry
            //! step even when load_memdump() runs after timestep adaptation.
            real mDeltaTimeInitial = BELFEM_QUIET_NAN ;
            uint mRunningTimeStep = 0 ;
            uint mMeshTimeStep = 1 ;

            real  mTime2 =  0.0 ;
            real  mDeltaTime2 = BELFEM_QUIET_NAN ;

            // - - - - - - begin user settings - - - - - -

            real mAlpha = 0.5 ;
            real mBeta  = 1.1 ;
            real mGamma = 0.4 ;

            uint mMinNumIterations = 2 ;
            uint mMaxNumIterations = 100 ;

            //! Counts consecutive magnetic iterates above +10 dB. Reset per attempt and on any
            //! iterate at or below the threshold. The three-strike cut allows two alpha halvings
            //! to catch a flux-front Picard overshoot (Messe et al. 2023, Eq. 14).
            uint mDivergenceStrikes = 0 ;

            // Above tolerance, a mean absolute deviation below mStallBand over the last
            // mStallWindow residuals in dB triggers the stagnation guard. The band must exceed
            // noise at the residual floor for the guard to fire. The deck key is "stall tolerance".
            uint mStallWindow = 5 ;
            real mStallBand   = 0.2 ; // dB

            // The watchdog looks for a new residual minimum while the residual is above 10 times
            // relative tolerance. It catches relaxation cycles and slow creep at the thermal
            // relaxation floor. Zero disables it. The deck key is "watchdog window".
            uint mWatchdogWindow  = 30 ;
            uint mWatchdogWindow2 = 30 ;

            //! Each field stores the relaxation from its previous watchdog call. Growth signals
            //! line-search recovery and spares the cut. NaN means no history and never spares a
            //! cut.
            //! Attempt boundaries reset this value. Promotion and escalation reset only the
            //! best-residual tracker.
            real mWatchdogOmegaPrev  = BELFEM_QUIET_NAN ;
            real mWatchdogOmegaPrev2 = BELFEM_QUIET_NAN ;

            uint mMinNumIterations2 = 2 ;
            uint mMaxNumIterations2 = 100 ;

            uint mMaxNumIterationsDiv = 10 ; //Number of diverging iterations before resetting the relaxation
            uint mNumIterationsDiv = 0; //Number of diverging iterations
            // "compute conditioning" enables the eigenvalue estimate independently of MUMPS error
            // analysis. The solver section sets both fields. "linear magnetic" and "linear thermal"
            // override their respective field. Those sections fall back to "linear" for solver
            // selection.
            bool mComputeConditioning  = false ; // magnetic; always costs ARPACK
            bool mComputeConditioning2 = false ; // thermal

            // "mumps error analysis" uses the same per-field keys as "compute conditioning".
            // It enables MUMPS ICNTL(11) for COND1, COND2, and omega2 in the footer diagnostics.
            // With any other solver, the key has no effect and triggers a warning.
            bool mMumpsErrorAnalysis  = false ; // magnetic
            bool mMumpsErrorAnalysis2 = false ; // thermal

            // guards check_thermal_diagnostics() against warning twice: both
            // attach paths call it, and a caller can use both
            bool mThermalDiagnosticsChecked = false ;

            // whether set_params has run. The thermal diagnostics must not be
            // judged against the DEFAULT flags, so their check requires both
            // prerequisites -- parsed params AND an attached kernel -- and
            // runs from whichever call arrives second, in any order
            bool mParamsSet = false ;

            //! The relaxation and divergence counter hold if the residual is at least the previous
            //! value but below (1 + band) times it. This keeps noise at the residual floor from
            //! driving the relaxation to mOmegaMin. The default 0.05 is about 0.2 dB.
            real mOmegaNoiseBand = 0.05 ;

            // Counts consecutive first-trial Newton steps with residual below half the previous
            // value. Only iterate_coupled() uses the streak to double relaxation, after two such
            // steps, because one contraction can occur by chance near the residual floor.
            // Reset on timestep start, rejection, promotion, escalation, and demotion on the
            // coupled path. The evidence belongs to one uninterrupted Newton run.
            uint mNewtonTrustStreak = 0 ;

            real mEpsilonSwitch = 1e-4 ; // residual at which Picard hands off to Newton (Messe et al. 2023, Eq. 13)
            real mRelativeEpsilonTarget = 1e-6 ; // relative error criterion
            //! absolute error criteria: DISABLED by default ( 0.0 ) — the raw
            //! ||A x - b|| is dimensional, so a universal default is unit- and
            //! load-scale dependent. Opt in per deck via
            //! "absolute tolerance" in the nonlinear ( thermal ) sections.
            real mAbsoluteEpsilonTarget = 0.0 ;

            //! target ratio of magnetic residual work to step dissipation; 0 disables the test
            real mEnergyTolerance = 1e-3 ;

            real mEpsilonSwitch2 = 1e-3 ; // thermal residual at which Picard hands off to Newton
            real mRelativeEpsilonTarget2 = 1e-6 ; // relative thermal error criterion
            real mAbsoluteEpsilonTarget2 = 0.0 ;  // absolute thermal error criterion ( see above: opt-in )

            //! coupled runs only: skip the thermal update while the magnetic
            //! residual exceeds this gate. Off by default: it turns a divergence spiral into a
            //! limit cycle; a lost state needs a timestep cut ( "update gate", nonlinear thermal ).
            real mThermalUpdateGate = BELFEM_REAL_MAX ;

            //! set while the thermal update is frozen by the gate; forces a
            //! Picard restart on the next thermal solve ( the state moved
            //! while thermal was frozen — a cold Newton start from there
            //! diverges, cf. ts12 ). Inert while the gate is disabled.
            bool mThermalFrozen = false ;

            real mSimulationTime = BELFEM_REAL_MAX ;
            bool mAdaptTimestep = true ;
            real mSaveEvery = 0.0 ;
            
            // - - - - - - end user settings - - - - - -

            real mOmegaNewton = 1.0 ;
            real mOmegaPicard = 1.0 ;
            real mOmegaNewton2 = 1.0 ;
            real mOmegaPicard2 = 1.0 ;
            bool mJustPicard = false ;
            bool mJustPicard2 = false ;

            //! thermal Picard<->Newton demotions within the current attempt;
            //! the third one latches mJustPicard2 ( chatter guard )
            uint mThermalFlipCount = 0 ;

            //! Anderson mixing depths ( 0 = off ), forwarded to the kernels'
            //! SolverData. Opt-in: off by default; enable via
            //! timestep { anderson stabilization : true ; } ( depths 3 / 1 )
            //! or per field with nonlinear { anderson depth : n ; }
            uint mAndersonDepth  = 0 ;
            uint mAndersonDepth2 = 0 ;

            //! committed-pair counters ( = mixing window fill ). Tracked HERE,
            //! not queried from SolverData: the history lives on the master
            //! rank only, and the omega adaptation below must take the same
            //! branch on every rank. Used to suppress the AIMD growth while
            //! Anderson supplies the step direction ( O2 ).
            uint mAndersonCommits  = 0 ;
            uint mAndersonCommits2 = 0 ;

            // A magnetic Picard stall above mEpsilonSwitch can prevent normal promotion.
            // try_escalate_to_newton() gives the configured Newton tangent one chance per
            // attempt. mForceNewton bypasses the promotion threshold while set.
            bool mForceNewton = false ;
            bool mNewtonEscalated = false ;

            // A flat thermal Picard residual above mEpsilonSwitch2 can prevent normal promotion.
            // try_escalate_thermal_to_newton() gives the configured tangent one chance per attempt.
            // initialize_timestep() and initialize_thermal() clear both flags.
            bool mForceNewton2 = false ;
            bool mNewtonEscalated2 = false ;

            SolverAlgorithm mAlgorithm = SolverAlgorithm::Picard ;
            SolverAlgorithm mAlgorithmThermal = SolverAlgorithm::Picard ;
            //! default: BDF1, the validated baseline ( Messe et al. 2023 §4 );
            //! the deck picks another scheme via timestep { scheme : ... ; }
            EulerMethod          mTimeStepping = EulerMethod::BackwardDifference1 ;

            real mOmega0 = BELFEM_QUIET_NAN ;

            real mOmegaMin = 0.001 ;
            real mOmegaMax = 1.0 ;
            real mOmegaMin2 = 0.1 ;
            real mOmegaMax2 = 1.0 ;

            real mTime0 = 0.0 ;
            real mTime02  = 0.0 ;
            Timer * mTimer = nullptr ;

            real mEpsilon  = BELFEM_REAL_MAX ;
            real mEpsilon0 = BELFEM_REAL_MAX ;

            real mEpsilon2 = BELFEM_REAL_MAX ;
            real mEpsilon20 = BELFEM_REAL_MAX ;

            //! absolute thermal residual norm ||A x - b|| of the last solve;
            //! consumed by the absolute-tolerance escape of the certified
            //! exit ( mAbsoluteEpsilonTarget2 was parsed but dead )
            real mEpsilonAbs2 = BELFEM_REAL_MAX ;

            //! absolute magnetic residual norm, the twin of mEpsilonAbs2:
            //! consumed by the certified-exit heads so that a deck-set
            //! "absolute tolerance" in the nonlinear ( magnetic ) section
            //! is used. The default target 0.0 never fires.
            real mEpsilonAbs = BELFEM_REAL_MAX ;

            //! Counts consecutive coupled thermal solves with a nearly flat residual above relative
            //! tolerance while the magnetic field meets either target. A temperature clamp can
            //! produce this behavior (see compute_T_fem()). A latched stall allows the timestep
            //! to end with a warning and without thermal certification.
            uint mThermalFlatCount = 0 ;
            bool mThermalStalled = false ;

            //! Records whether the magnetic field met its relative or absolute target in this
            //! attempt.
            //! Later magnetic excursions leave the thermal budget cut armed.
            //! Reset per attempt in initialize_timestep() and reset_timestep().
            bool mMagneticHitTarget = false ;

            //! energy test, master only; the number of missed steps spans the run
            real mEnergyShare = 0.0 ;
            bool mEnergyMissed = false ;
            real mBestEnergyWork = BELFEM_REAL_MAX ;
            uint mEnergyFlatCount = 0 ;
            SolverAlgorithm mEnergyAlgorithm = SolverAlgorithm::Picard ;
            index_t mNumEnergyMissedSteps = 0 ;

            //! solves made only for the energy test; they do not count against the iteration budget
            uint mNumEnergySolves = 0 ;

            //! the residual alone decides until the next attempt
            bool mEnergyWaived = false ;

            //! solves undone by reset_attempt(); they still count for the timestep growth
            uint mNumDiscardedSolves = 0 ;

            //! first state of the attempt that met the residual target and missed the energy tolerance
            struct CertifiedState
            {
                uint iteration = 0 ;
                uint iteration2 = 0 ;
                real epsilon = BELFEM_REAL_MAX ;
                real epsilon2 = BELFEM_REAL_MAX ;
                real omegaPicard = 1.0 ;
                real omegaNewton = 1.0 ;
                real omegaPicard2 = 1.0 ;
                real omegaNewton2 = 1.0 ;
                SolverAlgorithm algorithm = SolverAlgorithm::Picard ;
                SolverAlgorithm algorithm2 = SolverAlgorithm::Picard ;
                bool justPicard = false ;
                bool justPicard2 = false ;
                bool forceNewton = false ;
                bool forceNewton2 = false ;
                bool newtonEscalated = false ;
                bool newtonEscalated2 = false ;
                bool thermalStalled = false ;
                bool thermalFrozen = false ;
                bool firstFlip = true ;
                bool firstFlip2 = true ;
                uint thermalFlipCount = 0 ;
                uint thermalFlatCount = 0 ;
                uint numIterationsDiv = 0 ;
                uint divergenceStrikes = 0 ;
                real epsilonAbs = BELFEM_REAL_MAX ;
                real epsilonAbs2 = BELFEM_REAL_MAX ;
            };
            CertifiedState mCertified ;
            Cell< Vector< real > > mCertifiedFields ;
            Cell< Vector< real > > mCertifiedFields2 ;
            Vector< real > mCertifiedDofValues ;
            Vector< real > mCertifiedDofValues2 ;
            bool mHaveCertifiedState = false ;

            //! trip flags: whether the previous trip of the
            //! certified-exit loop ran a magnetic body ( gates the
            //! Picard/Newton handoff — an idle certification trip must not
            //! promote ), and whether the current trip ended in a certified
            //! exit ( consumed by solve_* )
            bool mMagBodyRanLastTrip = true ;

            bool mTripExit = false ;

            //! progress-watchdog trackers: best residual of the current
            //! attempt and the iteration it was seen at
            real mBestEpsilon  = BELFEM_REAL_MAX ;
            real mBestEpsilon2 = BELFEM_REAL_MAX ;
            uint mBestEpsilonIteration  = 0 ;
            uint mBestEpsilonIteration2 = 0 ;

            //! consecutive timestep cuts caused by soft solver failures
            //! ( singular matrix ); a persistently singular system must
            //! eventually abort loudly instead of cutting forever. Cleared
            //! in finalize() on every successful timestep.
            uint mSolverFailCount = 0 ;

            //! accepted steps without growth after a rejected attempt; mGrowthHold counts those left
            uint mGrowthHoldSteps = 3 ;
            uint mGrowthHold      = 0 ;

            //! with adaptive steps: land on corners of the sources and continue with short steps
            bool mResolveCorners = true ;

            //! the steps are still short after a corner; mDeltaTimeWish stays as it is
            bool mCornerRecovery = false ;

            bool mStepEndsOnCorner = false ;

            bool mIsRetry = false ;

            //! floor escalation: each cut requested at mDeltaTimeMin doubles the iteration budgets,
            //! up to mFloorEscalationCap x the deck values; reset by the next accepted step
            uint mFloorRetries       = 0 ;
            uint mFloorEscalationCap = 4 ;

            //! Stops with a diagnosis when consecutive floor retries exceed this limit.
            //! Results through the last save point are on disk. Zero allows indefinite retries.
            //! The deck key is "floor retries" in the timestep section.
            uint mMaxFloorRetries = 20 ;

            //! why an attempt was cut, so a floor retry answers the actual failure
            enum class ResetReason
            {
                Stall,          // magnetic stagnation guard
                Watchdog,       // magnetic or thermal progress watchdog
                Budget,         // iteration budget, divergence rule, or a NaN body residual
                LineSearch,     // Newton line search cut
                SolverFailure,  // linear solver reported a failure
                NaN,            // a head residual is NaN
                Circuit         // the circuit solve failed
            };

            //! suspends the stall guard's Picard verdict while a floor retry it caused is in
            //! force; cleared by the next accepted step
            bool mStallSuspended = false ;

            //! deck-configured iteration budgets, the restore targets after
            //! a floor escalation; snapshot taken at the end of set_params
            uint mMaxNumIterationsDeck  = 100 ;
            uint mMaxNumIterations2Deck = 100 ;
            uint mWatchdogWindowDeck    = 30 ;
            uint mWatchdogWindow2Deck   = 30 ;

            //! warm-restart policy ( opt-OUT ): by
            //! default a rerun resumes from an existing memdump -- made
            //! VISIBLE by the warm-restart banner in load_memdump. A deck
            //! sets timestep { restart : false ; } to ignore the dump and
            //! start fresh ( the dump is overwritten at the first save )
            bool mAllowRestart = true ;

            //!
            uint mIteration = 0 ;
            uint mIteration2 = 0 ;
            uint mIterationTime = 0 ;
            uint mIteration0 = 0 ;
            uint mIteration02 = 0 ;
            uint mEigenAnalysisTime = 0 ;
            uint mPostprocesingTime = 0 ;

            //! Reset each timestep so unavailable diagnostics print as n/a in the footer.
            //! "mumps error analysis" samples slots 1-3 on the first solve of each field.
            //! "compute conditioning" independently samples slot 0 from the matrix left assembled
            //! at the end of the step.

            //! Diagnostic only. NaN means unavailable.
            // Slot 0 holds the eigenvalue ratio, which is kappa_2 for the symmetric matrix.
            // Slots 1 and 2 hold MUMPS ADD COND1 and COND2.
            // Slot 3 holds omega2, used to suppress the COND2 row when its term is zero.
            Vector< real > mConditionNumbers1  = { BELFEM_QUIET_NAN, BELFEM_QUIET_NAN, BELFEM_QUIET_NAN, BELFEM_QUIET_NAN };
            Vector< real > mConditionNumbers2  = { BELFEM_QUIET_NAN, BELFEM_QUIET_NAN, BELFEM_QUIET_NAN, BELFEM_QUIET_NAN };

            real mDeltaTimeMax = BELFEM_REAL_MAX ;
            real mDeltaTimeMin = 1e-10 ;
            bool mReset = false ;
            bool mResetThermal = false ;
            bool mFirstFlip = false ;
            bool mFirstFlip2 = false ;

            bool mIsFullyCoupled = true ;
            real mCouplingFactor = 1 ; //Number of thermal time steps within each magnetic time steps


            Cell < PhysicalBoundaryCondition * > mCircuitCurrentBCs ;
            Cell < PhysicalBoundaryCondition * > mCircuitVoltageBCs ;

            //! result of the last solve_circuit(), the same on all ranks; Solved without a circuit
            CircuitStatus mCircuitStatus = CircuitStatus::Solved ;

            //! master only, one entry per terminal pair: the current dofs, the currents and voltages
            //! of the linearisation, its impedance, and the impedance in the units of the matrix rows
            Cell< Dof * >  mCircuitDofs ;
            Vector< real > mCircuitCurrents ;
            Vector< real > mCircuitVoltages ;
            Matrix< real > mCircuitImpedance ;
            Matrix< real > mCircuitBlock ;

            //! only the master stores the states, but all ranks have the same count
            StepHistory mHistory ;

            //! true if both full matrices match the last accepted state
            bool mFullMatricesValid = false ;

            //! loss from the full-matrix assembly: the sum on the master, the local part on workers
            real mFullMatricesLoss = 0.0 ;

            //! ohmic loss at the end of the last accepted step in W, on the master
            real mLastLoss = 0.0 ;

            //! warning limit for the rate error; 0 disables the estimate
            real mTimeErrorTolerance = 0.05 ;

            //! relative value of the last step, NaN if undefined
            real mTimeErrorStep   = BELFEM_QUIET_NAN ;

            //! true if the footer shows the value, even an undefined one
            bool mShowTimeError   = false ;

            //! master only
            TimeErrorSums mTimeErrorSums ;

            Vector< real > mDefect ;
            Vector< real > mIncrement ;
            Vector< real > mMassTimesVector ;

            bool mFirstIVSave = true ;

            //! set by load_memdump; the first save_IV cuts the old trace at mRestartTime
            bool mWarmStarted = false ;
            real mRestartTime = 0.0 ;

            //! names of the I/U pairs save_IV writes, one per abstract dof,
            //! shared by the csv header and the mesh globals ( create_iv_names )
            Cell< string > mIVNamesI ;
            Cell< string > mIVNamesU ;

            // ring buffer of the last mStallWindow residuals (in dB)
            ShiftRegister< real > mResidualHistory ;

            Cell< Vector< real > > mBackupFields ;
            Vector< real > mBackupDofValues ;

            //! last J/Jc maximum seen, refreshed by get_JJCmax()
            real mLastJJcMax = 0. ;

            //! true when a three-column row has been printed and its section
            //! deliberately left OPEN, so the physics row that print_footer()
            //! adds continues it with a "┼" divider instead of opening a
            //! second section under the first
            bool mBoxSectionOpen = false ;

            //! true when the postprocessor ran on the state of the step that
            //! just finished. The J/Jc field is written there and nowhere else,
            //! so this decides whether print_physics_stats() reports a live
            //! number or the last one it saw. Set in finalize().
            bool mPostProcessed = false ;

        public:

            Controller( Kernel * aKernel,  Kernel * aKernel2 = nullptr ) ;

            ~Controller();

            void
            initialize_timestep();

            void
            initialize_magnetic();

            void
            initialize_thermal();

//------------------------------------------------------------------------------

            //! certified-exit loops: one call per timestep, owning
            //! the complete nonlinear iteration; the committed state is
            //! always head-measured before an exit. Drivers retry on reset()
            void
            solve_coupled();

            void
            solve_magnetic();

            void
            solve_thermal();

            //! Collective. Call exactly once per accepted step.
            void
            finalize( const bool aPostProcess = true );

            const real &
            time() const;

            const real &
            time_thermal() const;

            //! segregated runs: true until the thermal substeps have reached time()
            bool
            thermal_is_behind() const;

            real
            epsilon() const ;

            uint
            iteration() const ;


            bool
            is_fullycoupled() const ;

            bool
            reset() const ;

            void
            save( const std::string & aFilename );

            //! Collective. Call after finalize().
            void
            save_IV( const std::string & aFilename );

            /**
             * names the I/U pair of every abstract dof: after the deck label
             * of the terminal condition that drives it, else positional
             * ( rank 0 only, once; see the implementation for the rules )
             */
            void
            create_iv_names();

            void
            set_params( const input::Section * aSection );

            void
            set_thermal_kernel( Kernel * aKernel );

            real
            simulation_time()  const ;

            bool
            save()  const ;

            void
            set_circuit( Circuit * aCircuit );

            Circuit *
            circuit() ;

            Kernel *
            kernel() ;

            Kernel *
            thermal_kernel() ;

            //! Call it only for a step whose frame save( aFilename ) has written:
            //! a restart continues with the frame number after it.
            void
            save_memdump( const string & aPath );

            void
            load_memdump( const string & aPath );

            EulerMethod
            euler_method() const ;

            //! accepted steps of this run that missed the energy tolerance, master only
            index_t
            num_energy_missed_steps() const
            {
                return mNumEnergyMissedSteps ;
            }

            //! Master only. Relative rate error over the run in the mass norm, NaN if undefined.
            real
            time_error() const ;

            //! master only
            const TimeErrorSums &
            time_error_sums() const
            {
                return mTimeErrorSums ;
            }


        private:

            //! Cold start only: stores the initial state.
            //! Call after shift_fields() and before the boundary conditions are applied.
            void
            init_history();

            //! Restores the current state and aNumLevels earlier ones from the mesh fields.
            //! Call before shift_fields().
            void
            restore_history( const uint aNumLevels, const Vector< real > & aH, const real aLastDeltaTime );

            //! Collective. Call before the first assembly; does nothing if aMinNumIterations is positive.
            void
            publish_fixed_dofs( Kernel * aKernel, const uint aMinNumIterations );

            //! Collective. Leaves the mesh global dotQ unchanged.
            void
            update_full_matrices( const bool aReport );

            //! Collective. Call after the accepted state is in the history.
            void
            estimate_time_error();

            // imposes the voltage/current boundary conditions on the RHS ( rank 0 only,
            // after assembly and before the solve ); shared by the magnetic iterate paths
            //! the per-trip bodies and the old outer predicates are
            //! internals of the solve_* loops — the uncertified outer path
            //! must not survive as a callable API

            void
            iterate_coupled();

            void
            iterate_magnetic();

            void
            iterate_thermal();

            void
            impose_voltage_bcs();

            //! Collective. Solves the circuit for the committed terminal currents and sets the voltage
            //! conditions. Returns false if the step was rejected. No-op without a circuit.
            bool
            solve_circuit();

            //! adds the circuit impedance, -dU/dI, to the system; call after compute_residual()
            void
            couple_circuit();

            void
            shift_circuit();

            // env-gated diagnostic dump of the assembled system, shared by both
            // iterate paths; off unless BELFEM_DUMP_SYSTEM is set.
            // aTag names the field in the file name, and aCount is that field's
            // OWN budget -- one shared counter let whichever field assembled
            // first spend all four dumps and starve the other
            void
            dump_system_if_requested( DofManager * aDofMgr,
                                      const char * aTag,
                                      int        & aCount );

            //! per-field dump budgets. Members rather than function-local
            //! statics: a static is shared by every Controller in the process,
            //! which is wrong the moment a second one exists
            int mDumpCountMagnetic = 0 ;
            int mDumpCountThermal  = 0 ;


            //! Collective. Call once per head after collect_dotQ() and compute_residual(), not after
            //! a NaN residual. Returns whether the magnetic state may be accepted.
            bool
            energy_test( const bool aResidualMet );

            void
            keep_certified_state();

            //! Goes back to the saved state and waives the energy test, or resets the timestep if
            //! no state is saved. The caller must leave the iteration.
            void
            reset_attempt( const ResetReason aReason );

            void
            print_energy_warning() const ;

            void
            reset_energy_test();

            // magnetic stagnation guard: if the residual window is flat ( deviation below
            // mStallBand ), Newton falls back to Picard internally; returns true only when
            // Picard itself has stalled, signalling the caller to reset_timestep()
            bool
            magnetic_stagnation_forces_reset();

            // Update the best-residual tracker and return true when the configured window expires
            // above tolerance without a new minimum, subject to the minimum iteration count.
            // Growth in relaxation since the previous call spares the cut during line-search
            // recovery.
            // aOmega must be the post-line-search relaxation that produced the current residual.
            // Escalation or demotion may already have changed the live algorithm and its
            // relaxation.
            bool
            watchdog_magnetic( const real aOmega );

            bool
            watchdog_thermal( const real aOmega );

            // Anderson bookkeeping ( plan §3.2 ): SolverData stages the pair,
            // the controller decides its fate. Helpers keep the commit
            // counters and the per-kernel SolverData in sync; all are cheap
            // no-ops while the respective depth is 0.
            void anderson_commit_magnetic();
            void anderson_discard_magnetic();
            void anderson_clear_magnetic();
            void anderson_commit_thermal();
            void anderson_clear_thermal();

            // When Newton is configured, try its tangent once per attempt before cutting the
            // timestep for a stalled magnetic Picard iteration. Return true if the switch
            // succeeded so the caller can keep iterating at the current timestep.
            bool
            try_escalate_to_newton();

            // Thermal twin: called from the coupled stagnation
            // detector when the thermal Picard residual sits bit-flat above
            // mEpsilonSwitch2 with Newton configured but not running. Returns
            // true if it escalated. At most once per attempt ( mNewtonEscalated2 ).
            bool
            try_escalate_thermal_to_newton();

            void
            reset_timestep( const ResetReason aReason );

            void
            reset_thermal();

            /** Collective. Corners of all sources: magnetic, thermal and in the circuit.
             * @param aLast  time from which the latest corner counts as reached, -BELFEM_INFINITY if there is none
             * @param aNext  earliest corner not reached at aTime, BELFEM_INFINITY if there is none */
            void
            find_corners( const real aTime, real & aLast, real & aNext ) const ;

            //! Collective, returns the same value on every rank
            real
            next_timestep();

            /** Collective. Shortens the first step after a corner. It runs at order 1,
             * so the previous step need not limit its size.
             * @param aNext  next corner, BELFEM_INFINITY if there is none */
            void
            prepare_corner_step( real & aStep, real & aPrevious, real & aNext );

            //! Collective. A corner of either field counts for both, since the step after it can be
            //! many times longer than the one before.
            void
            limit_order_after_corner( IWG_Timestep & aEquation, const real aStart );

            //! call after an accepted step. Can change the coupling factor
            void
            adjust_timestep();

            void
            compute_circuit_current() ;

            void
            compute_conditioning();

            // MUMPS computes its condition estimates during the solve. Arm error analysis for
            // the first solve of each field's timestep or substep and disarm after capture.
            // The first solve gives a comparable sample across steps.
            // All four calls require the field's MUMPS solver and its error-analysis flag.
            // Call on every rank so ICNTL(11) matches across the communicator.
            void
            arm_conditioning_magnetic();

            void
            arm_conditioning_thermal();

            void
            capture_conditioning_magnetic();

            void
            capture_conditioning_thermal();

            //! selects the thermal field's ARPACK driver, once per attach.
            //! Called from BOTH attach paths -- set_thermal_kernel() and the
            //! two-argument constructor -- because either can be the only one
            //! a caller uses. Idempotent, unconditional, and never rank-guarded
            void
            setup_thermal_eigen();

            //! per-field validation of the two diagnostic keys: the eigen
            //! estimate without MUMPS, and the error analysis without MUMPS
            //! ( a silent no-op ). Split by field because the two are
            //! validated at different times -- the magnetic kernel exists at
            //! set_params, the thermal one usually does not
            void
            check_magnetic_diagnostics();

            //! thermal twin, called from BOTH attach paths. One-shot.
            void
            check_thermal_diagnostics();

//-----------------------------------------------------------------------------

            //! At setup, only PETSc errors when the linear relative tolerance exceeds the
            //! nonlinear tolerance (convergence context in Messe et al. 2023, §2.7).
            //! STRUMPACK's outer iteration can converge below its exit threshold, so
            //! this check would reject its working default pairing.
            //! The lossy factorization check is in check_compression_headroom.
            void
            check_iterative_solver_headroom(
                    DofManager * aDofMgr,
                    const real   aNonlinTol,
                    const char * aFieldName ) const ;

//-----------------------------------------------------------------------------

            //! For `blr` on MUMPS or STRUMPACK, the effective cutoff (including the 1e-8
            //! default) must be below the nonlinear tolerance. A cutoff above one hundredth
            //! of that tolerance but below the tolerance warns on rank 0, even with `-v 0`.
            void
            check_compression_headroom(
                    DofManager * aDofMgr,
                    const real   aNonlinTol,
                    const char * aFieldName ) const ;

//-----------------------------------------------------------------------------

            //! Call on all ranks before restore_history_state. Distribute the numbered history
            //! fields to workers and check the required field lengths on every rank.
            //! These fields are excluded from all_fields to avoid per-step synchronization.
            void
            synchronize_history_fields(
                    IWG_Timestep * aEquation,
                    DofManager   * aDofMgr,
                    const uint     aStepCount,
                    const string & aPath,
                    const char   * aEquationName );

            void
            print_header();

            //! prints one field's iteration line: aEpsilon is the residual under the fresh
            //! assembly, aOmega the initial trial relaxation of the next solve
            void
            print_line_magnetic( const real aEpsilon, const real aOmega );

            void
            print_line_thermal( const real aEpsilon, const real aOmega );

            void
            print_footer();

            //! warning box for the thermal stagnation exit: reports the
            //! accepted thermal residual, the master-rank max T and the
            //! smallest material T_max ( the table-clamp diagnostic )
            void
            print_thermal_stall_warning();

            real
            get_Tmax();

            real
            get_Imax();

            /**
             * the leftmost cell of the timestep footer, 20 characters wide so
             * the box geometry survives. A deck driven by a transport current
             * reports that current in amperes; a deck driven only by a
             * background field reports the field as a flux density in TESLA,
             * whatever unit the deck itself used to state it
             */
            string
            excitation_cell();

            real
            get_JJCmax();

            void
            print_physics_stats();

            void
            reset_dotQ();

            void
            collect_dotQ();

        };

        inline
        Circuit *
        Controller::circuit()
        {
            return mCircuit;
        }

        inline
        Kernel *
        Controller::kernel()
        {
            return mKernel;
        }

        inline
        Kernel *
        Controller::thermal_kernel()
        {
            return mKernel2;
        }

        inline
        EulerMethod
        Controller::euler_method() const
        {
            return mTimeStepping;
        }

    }
}

#endif //CL_FEM_CONTROLLER_HPP
