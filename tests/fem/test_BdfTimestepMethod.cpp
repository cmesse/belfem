/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * Unit tests for IWG_Timestep's scheme selection and the BDF startup ramp.
 *
 * The defect this guards is the one the BDF Jacobian work was opened on:
 * compute_bdf_coefficients() was never called, so mAlpha/mBeta stayed NaN and
 * BDF2-5 assembled an all-NaN system.
 *
 * §1-§3 use the public interface only. §2 is not cosmetic: at step zero mH is
 * all zeros, so a ramp that failed to hold the first step at order 1 would
 * walk straight into compute_bdf_coefficients()'s own "Invalid BDF history
 * step size" assert.
 *
 * §4 covers the variable-step coefficient formulas themselves, and needs the
 * BdfCoefficientProbe seam declared in cl_IWG_Timestep.hpp: mAlpha, mBeta, mH
 * and mStepCount are private. The production writers of the step-size history
 * are shift_fields / reset_fields / restore_savepoint ( all needing an
 * initialized DofManager ) plus the validated memdump seam
 * restore_history_state ( needs none — tested in §5 below ). No deck exercises BDF2-5 end to end —
 * it is opt-in, and the deck that would have done it no longer exists
 * so §4 is the only place the
 * coefficient formulas are checked, and §7 the only place the element assembly
 * J = alpha M + h K, b = h f + M ( beta0 q0 - beta1 q1 + ... ) is checked.
 */

#include <gtest/gtest.h>
#include <cmath>
#include <algorithm>
#include <limits>

#include "typedefs.hpp"
#include "en_SolverEnums.hpp"
#include "en_IWGs.hpp"
#include "cl_IWG_Timestep.hpp"
#include "cl_FEM_StepHistory.hpp"
#include <array>
#include <memory>
#include <string>
#include <utility>
#include "commtools.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_Block.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_FEM_DofManager.hpp"

using namespace belfem;
using namespace belfem::fem;

namespace
{
    // IWG_Timestep is concrete and its constructor allocates nothing beyond
    // its own coefficient buffers, so it stands up without a mesh, a kernel
    // or a dof manager. IwgType::UNDEFINED keeps the physics out of it —
    // nothing below assembles anything.
    IWG_Timestep *
    make_iwg()
    {
        return new IWG_Timestep(
            IwgType::UNDEFINED,
            ModelDimensionality::ThreeD );
    }

    const EulerMethod tBdfMethods[ 4 ] =
    {
        EulerMethod::BackwardDifference2,
        EulerMethod::BackwardDifference3,
        EulerMethod::BackwardDifference4,
        EulerMethod::BackwardDifference5
    };
}

// -----------------------------------------------------------------------------
// the coefficient seam
// -----------------------------------------------------------------------------

#include "support/bdf_probe.hpp"

namespace
{
    /**
     * The history has the alternating signs applied by collect_qhist.
     * aDeltaTime is the upcoming step, and aH starts with the preceding step.
     */
    template< typename F >
    belfem::real
    bdf_derivative(
        const belfem::fem::BdfCoefficientProbe & aProbe,
        const uint    aOrder,
        const real    aTn,
        const real    aDeltaTime,
        const real    aH[ 4 ],
        F             aFunction )
    {
        real tSum = aProbe.alpha() * aFunction( aTn );

        real tT = aTn - aDeltaTime ;

        for( uint i = 0; i < aOrder; ++i )
        {
            const real tSign = ( i % 2 == 0 ) ? -1.0 : 1.0 ;

            tSum += tSign * aProbe.beta( i ) * aFunction( tT );

            // aH holds h1..h4, so the last term has no gap left to walk
            if( i + 1 < aOrder )
            {
                tT -= aH[ i ];
            }
        }

        return tSum / aDeltaTime ;
    }
}

// =============================================================================
// §1  scheme selection
// =============================================================================

TEST( BdfTimestep, DefaultMethodIsBdf1 )
{
    // the constructor configures BDF1 itself, so the dispatch pointer is
    // never null even if a driver forgets to choose a scheme
    IWG_Timestep * tIWG = make_iwg();

    EXPECT_EQ( tIWG->method(), EulerMethod::BackwardDifference1 );
    EXPECT_EQ( tIWG->order_active(), 1u );

    delete tIWG ;
}

TEST( BdfTimestep, MethodRoundTrips )
{
    IWG_Timestep * tIWG = make_iwg();

    tIWG->set_timestepping_method( EulerMethod::BackwardDifference1 );
    EXPECT_EQ( tIWG->method(), EulerMethod::BackwardDifference1 );

    for( uint k = 0; k < 4; ++k )
    {
        tIWG->set_timestepping_method( tBdfMethods[ k ] );
        EXPECT_EQ( tIWG->method(), tBdfMethods[ k ] );
    }

    delete tIWG ;
}

// =============================================================================
// §2  startup ramp
// =============================================================================

TEST( BdfTimestep, RampHoldsFirstStepAtOrderOne )
{
    // Before any step has been shifted there is no history: mH is all zeros
    // and only the current state exists. Every BDF-p run must therefore
    // execute its first step at order 1, whatever p is. This is the
    // "never read an unpopulated mH slot" guarantee — without it,
    // compute_bdf_coefficients() reaches its own history-step-size assert.
    IWG_Timestep * tIWG = make_iwg();

    tIWG->delta_time() = 1.0e-3 ;

    for( uint k = 0; k < 4; ++k )
    {
        tIWG->set_timestepping_method( tBdfMethods[ k ] );
        tIWG->compute_bdf_coefficients();

        EXPECT_EQ( tIWG->order_active(), 1u )
            << "BDF" << ( k + 2 ) << " did not start at order 1";
    }

    delete tIWG ;
}

TEST( BdfTimestep, Bdf1IsNotRamped )
{
    // BDF1 has no ramp to run — it is order 1 from the first step and stays
    // there, so its behaviour must not depend on the step counter
    IWG_Timestep * tIWG = make_iwg();

    tIWG->delta_time() = 1.0e-3 ;
    tIWG->set_timestepping_method( EulerMethod::BackwardDifference1 );

    tIWG->compute_bdf_coefficients();
    EXPECT_EQ( tIWG->order_active(), 1u );

    // idempotent: recomputing without a shift changes nothing
    tIWG->compute_bdf_coefficients();
    EXPECT_EQ( tIWG->order_active(), 1u );

    delete tIWG ;
}

TEST( BdfTimestep, NonBdfSchemesSkipCoefficientWork )
{
    // The eigenvalue path switches to MassOnly or StiffnessOnly without carrying over BDF order.
    // delta_time is deliberately left at its default because these branches must work without it.
    IWG_Timestep * tIWG = make_iwg();

    tIWG->set_timestepping_method( EulerMethod::BackwardDifference5 );

    tIWG->set_timestepping_method( EulerMethod::MassOnly );
    tIWG->compute_bdf_coefficients();
    EXPECT_EQ( tIWG->method(), EulerMethod::MassOnly );
    EXPECT_EQ( tIWG->order_active(), 1u );

    tIWG->set_timestepping_method( EulerMethod::StiffnessOnly );
    tIWG->compute_bdf_coefficients();
    EXPECT_EQ( tIWG->method(), EulerMethod::StiffnessOnly );
    EXPECT_EQ( tIWG->order_active(), 1u );

    delete tIWG ;
}

// =============================================================================
// §3  schemes that are parseable but not usable  [debug]
// =============================================================================

// The rejection below is a BELFEM_ERROR, which is always active but does not
// always THROW: it throws under debug and calls error_abort() under release
// (assert.hpp). Catching it is therefore a debug-build test — under NDEBUG it
// would take the whole test binary down with it.
#ifndef NDEBUG

TEST( BdfTimestepDebug, CrankNicolsonAndGalerkinAreRejected )
{
    // Both are accepted by the input parser and then hard-error here, before
    // any dispatch pointer or tangent is built. That is deliberate — the
    // Newton tangent for them is inconsistent at variable dt — and it is why
    // the CN/Galerkin clause of the timestep debt row was struck rather than
    // fixed. This test is what keeps the rejection from being quietly lost.
    IWG_Timestep * tIWG = make_iwg();

    EXPECT_THROW( tIWG->set_timestepping_method( EulerMethod::CrankNicolson ),
                  std::runtime_error );
    EXPECT_THROW( tIWG->set_timestepping_method( EulerMethod::Galerkin ),
                  std::runtime_error );

    delete tIWG ;
}

#endif // NDEBUG

// =============================================================================
// §4  the variable-step coefficient formulas
// =============================================================================

TEST( BdfCoefficients, ConstantStepReducesToTextbook )
{
    // Classical constant-step coefficients ( Hairer & Wanner 1996, Section II.4 ).
    const real tH = 2.5e-4 ;
    const real tHist[ 4 ] = { tH, tH, tH, tH };

    const real tAlpha[ 4 ] = { 3.0 / 2.0, 11.0 / 6.0, 25.0 / 12.0, 137.0 / 60.0 };

    const real tBeta[ 4 ][ 5 ] =
    {
        { 2.0, 1.0 / 2.0, 0.0,       0.0,       0.0       },
        { 3.0, 3.0 / 2.0, 1.0 / 3.0, 0.0,       0.0       },
        { 4.0, 3.0,       4.0 / 3.0, 1.0 / 4.0, 0.0       },
        { 5.0, 5.0,      10.0 / 3.0, 5.0 / 4.0, 1.0 / 5.0 }
    };

    for( uint k = 0; k < 4; ++k )
    {
        IWG_Timestep * tIWG = make_iwg();
        BdfCoefficientProbe tProbe( *tIWG );

        tIWG->set_timestepping_method( tBdfMethods[ k ] );
        tProbe.pose( tH, tHist );
        tIWG->compute_bdf_coefficients();

        const uint tOrder = k + 2 ;

        // past the ramp, the configured order is the one that runs
        EXPECT_EQ( tIWG->order_active(), tOrder );

        EXPECT_NEAR( tProbe.alpha(), tAlpha[ k ], 1e-13 )
            << "BDF" << tOrder << " alpha";

        for( uint i = 0; i < tOrder; ++i )
        {
            EXPECT_NEAR( tProbe.beta( i ), tBeta[ k ][ i ], 1e-13 )
                << "BDF" << tOrder << " beta" << i ;
        }

        delete tIWG ;
    }
}

TEST( BdfCoefficients, VariableStepIsExactOnPolynomials )
{
    // Steps of order 0.1 keep the error on degree p + 1 above roundoff.
    const real tDeltaTime = 0.30 ;
    const real tWide[ 4 ]   = { 0.50, 0.125, 0.80, 0.20 };
    const real tSmooth[ 4 ] = { 0.50, 0.46, 0.80, 0.75 };

    const real tTn = 0.7 ;

    for( uint k = 0; k < 4; ++k )
    {
        const real ( & tHist )[ 4 ] = k > 0 ? tSmooth : tWide ;
        IWG_Timestep * tIWG = make_iwg();
        BdfCoefficientProbe tProbe( *tIWG );

        tIWG->set_timestepping_method( tBdfMethods[ k ] );
        tProbe.pose( tDeltaTime, tHist );
        tIWG->compute_bdf_coefficients();

        const uint tOrder = k + 2 ;
        ASSERT_EQ( tIWG->order_active(), tOrder );

        for( uint d = 0; d <= tOrder; ++d )
        {
            // q( t ) = t^d, so dq/dt at t_n is d * t_n^( d-1 )
            const real tExact = ( d == 0 )
                ? 0.0
                : ( real ) d * std::pow( tTn, ( real ) ( d - 1 ) );

            const real tNumeric = bdf_derivative(
                tProbe, tOrder, tTn, tDeltaTime, tHist,
                [ d ]( const real aT ) { return std::pow( aT, ( real ) d ); } );

            // relative: the sum cancels terms of order q/h, so the absolute
            // error scales with 1/h and a fixed tolerance would be meaningless
            EXPECT_NEAR( tNumeric, tExact, 1e-12 * std::max( 1.0, std::abs( tExact ) ) )
                << "BDF" << tOrder << " is not exact on t^" << d ;
        }

        // ...and it must NOT be exact one degree higher. Without this, the
        // loop above would pass just as happily for a scheme of too HIGH an
        // order — the property "exact up to degree p" is only a fingerprint
        // of BDF-p together with its own negation at p+1.
        {
            const uint d = tOrder + 1 ;

            const real tExact = ( real ) d * std::pow( tTn, ( real ) ( d - 1 ) );

            const real tNumeric = bdf_derivative(
                tProbe, tOrder, tTn, tDeltaTime, tHist,
                [ d ]( const real aT ) { return std::pow( aT, ( real ) d ); } );

            EXPECT_GT( std::abs( tNumeric - tExact ) / std::abs( tExact ), 1e-3 )
                << "BDF" << tOrder << " is exact on t^" << d
                << ", which no scheme of that order can be" ;
        }

        delete tIWG ;
    }
}

TEST( BdfCoefficients, WeightsAndDefectAreExactOnPolynomials )
{
    const EulerMethod tMethods[ 5 ] = { EulerMethod::BackwardDifference1, tBdfMethods[ 0 ], tBdfMethods[ 1 ],
                                        tBdfMethods[ 2 ], tBdfMethods[ 3 ] };
    // newest first
    const real tWide[ 6 ]   = { 0.30, 0.50, 0.125, 0.80, 0.20, 0.40 };
    const real tSmooth[ 6 ] = { 0.30, 0.50, 0.46, 0.80, 0.75, 0.40 };
    const real tTn = 0.7 ;

    for( uint tOrder = 1; tOrder < 6; ++tOrder )
    {
        const real ( & tSteps )[ 6 ] = tOrder > 2 ? tSmooth : tWide ;
        const real tHist[ 4 ] = { tSteps[ 1 ], tSteps[ 2 ], tSteps[ 3 ], tSteps[ 4 ] };
        IWG_Timestep * tIWG = make_iwg();
        BdfCoefficientProbe tProbe( *tIWG );
        tIWG->set_timestepping_method( tMethods[ tOrder - 1 ] );

        for( uint tCount = 1; tCount <= tOrder; ++tCount )
        {
            tProbe.pose( tSteps[ 0 ], tHist, tCount );
            tProbe.mark_dirty();
            Vector< real > tWeights ;
            tIWG->rate_weights( tWeights );
            ASSERT_EQ( tWeights.length(), tCount + 1 );

            for( uint d = 0; d <= tCount + 1; ++d )
            {
                SCOPED_TRACE( ::testing::Message() << "BDF" << tOrder << " step " << tCount << " t^" << d );
                StepHistory tHistory ;
                for( uint k = 7; k-- > 0; )
                {
                    real t = tTn ;
                    for( uint j = 0; j < k; ++j ) t -= tSteps[ j ];
                    tHistory.push( k < 6 ? tSteps[ k ] : 0.0 ) = Vector< real >( 1, std::pow( t, ( real ) d ) );
                }
                const real tExact = d == 0 ? 0.0 : ( real ) d * std::pow( tTn, ( real ) d - 1.0 );

                Vector< real > tRate, tDefect ;
                tHistory.combine( tWeights, tRate );
                ASSERT_TRUE( tHistory.has_defect( tCount ) );
                tHistory.defect( tCount, tDefect );

                const real tScale = 1e-12 * std::max( 1.0, std::abs( tExact ) );
                EXPECT_NEAR( ( tRate( 0 ) + tDefect( 0 ) ) / tSteps[ 0 ], tExact, tScale );
                if( d <= tCount ) EXPECT_NEAR( tDefect( 0 ), 0.0, tScale );
                else              EXPECT_GT( std::abs( tDefect( 0 ) ), 1e-3 );
            }
        }
        delete tIWG ;
    }
}

TEST( BdfCoefficients, RampUsesReducedOrderCoefficients )
{
    // Mid-ramp: a BDF5 run that has taken only two steps must produce BDF2's
    // coefficients, not BDF5's. This is the pairing collect_qhist depends on
    // — it truncates the history to mOrderActive, so an mAlpha computed at
    // the configured order would be contracted against a shorter history and
    // the Jacobian would silently stop being the tangent of its residual.
    const real tH = 1.0e-3 ;
    const real tHist[ 4 ] = { tH, tH, tH, tH };

    IWG_Timestep * tIWG = make_iwg();
    BdfCoefficientProbe tProbe( *tIWG );

    tIWG->set_timestepping_method( EulerMethod::BackwardDifference5 );

    // two steps taken: the ramp runs BDF2
    tProbe.pose( tH, tHist, 2 );
    tIWG->compute_bdf_coefficients();

    EXPECT_EQ( tIWG->order_active(), 2u );
    EXPECT_NEAR( tProbe.alpha(), 3.0 / 2.0, 1e-13 );
    EXPECT_NEAR( tProbe.beta( 0 ), 2.0, 1e-13 );
    EXPECT_NEAR( tProbe.beta( 1 ), 0.5, 1e-13 );

    // four steps taken: BDF4
    tProbe.pose( tH, tHist, 4 );
    tIWG->compute_bdf_coefficients();

    EXPECT_EQ( tIWG->order_active(), 4u );
    EXPECT_NEAR( tProbe.alpha(), 25.0 / 12.0, 1e-13 );

    // five steps taken: the configured order is finally reached
    tProbe.pose( tH, tHist, 5 );
    tIWG->compute_bdf_coefficients();

    EXPECT_EQ( tIWG->order_active(), 5u );
    EXPECT_NEAR( tProbe.alpha(), 137.0 / 60.0, 1e-13 );

    delete tIWG ;
}

TEST( BdfCoefficients, LoweredBdf5IsExactUpToItsOrder )
{
    // step sizes newest first, and the order of the newest step
    const std::pair< std::array< real, 5 >, uint > tCases[ 5 ] = {
        { { 0.30, 0.10, 0.12, 0.11, 0.13 }, 1 }, { { 0.30, 0.20, 0.25, 0.24, 0.23 }, 2 },
        { { 0.30, 0.32, 0.20, 0.25, 0.24 }, 3 }, { { 0.30, 0.32, 0.31, 0.20, 0.25 }, 4 },
        { { 0.30, 0.32, 0.31, 0.30, 0.20 }, 4 } };
    const real tTn = 0.7 ;

    for( const auto & [ tSteps, tOrder ] : tCases )
    {
        std::unique_ptr< IWG_Timestep > tIWG( make_iwg() );
        BdfCoefficientProbe tProbe( *tIWG );
        tIWG->set_timestepping_method( EulerMethod::BackwardDifference5 );
        const real tHist[ 4 ] = { tSteps[ 1 ], tSteps[ 2 ], tSteps[ 3 ], tSteps[ 4 ] };
        tProbe.pose( tSteps[ 0 ], tHist );
        tProbe.mark_dirty();
        EXPECT_EQ( tIWG->order_pending(), tOrder );
        EXPECT_EQ( tIWG->ramp_order(), 5u );
        tIWG->compute_bdf_coefficients();
        ASSERT_EQ( tIWG->order_active(), tOrder );
        Vector< real > tWeights ;
        tIWG->rate_weights( tWeights );
        ASSERT_EQ( tWeights.length(), tOrder + 1 );

        for( uint d = 0; d <= tOrder + 1; ++d )
        {
            const real tExact = d == 0 ? 0.0 : ( real ) d * std::pow( tTn, ( real ) d - 1.0 );
            real tRate = 0.0 ;
            real t = tTn ;
            for( uint k = 0; k <= tOrder; ++k )
            {
                tRate += tWeights( k ) * std::pow( t, ( real ) d ) / tSteps[ 0 ];
                if( k < tOrder ) t -= tSteps[ k ];
            }
            const real tError = std::abs( tRate - tExact );
            if( d <= tOrder ) EXPECT_LT( tError, 1e-12 ) << "BDF" << tOrder << " t^" << d ;
            else              EXPECT_GT( tError, 1e-3 )  << "BDF" << tOrder << " t^" << d ;
        }
    }
}

//------------------------------------------------------------------------------
// §5  Memdump warm start: the ( mH, mStepCount, mDeltaTime ) round-trip
//------------------------------------------------------------------------------

// The resumed process must reach the SAME coefficients as the uninterrupted
// one. The uninterrupted twin runs one more step from a posed full-order
// state; the resumed twin saves that state, restores it into a FRESH object
// ( whose mDeltaTime would otherwise be the ctor 1.0 — the restart poison ),
// applies the shift rotation, and computes. Bitwise agreement required.
TEST( BdfWarmStart, RoundTripMatchesUninterruptedRun )
{
    const real tHist[ 4 ] = { 2.9e-4, 2.7e-4, 3.4e-4, 2.9e-4 };
    const real tLastDt = 2.55e-4 ;   // the just-completed step h_n
    const real tNextDt = 2.75e-4 ;   // the upcoming step h_n+1

    // --- uninterrupted twin -------------------------------------------------
    IWG_Timestep * tA = make_iwg();
    tA->set_timestepping_method( EulerMethod::BackwardDifference5 );
    BdfCoefficientProbe tProbeA( *tA );
    // state right after accepting step n: history h_n-1..h_n-4, the IWG's
    // delta_time still holds h_n ( the controller assigns h_n+1 only after
    // the next shift )
    tProbeA.pose( tLastDt, tHist, 16 );
    tProbeA.shift();                       // start step n+1
    tA->delta_time() = tNextDt ;
    tA->compute_bdf_coefficients();

    // --- resumed twin -------------------------------------------------------
    IWG_Timestep * tB = make_iwg();
    tB->set_timestepping_method( EulerMethod::BackwardDifference5 );
    BdfCoefficientProbe tProbeB( *tB );

    // save from a third object posed like the run at dump time
    IWG_Timestep * tDump = make_iwg();
    tDump->set_timestepping_method( EulerMethod::BackwardDifference5 );
    BdfCoefficientProbe tProbeD( *tDump );
    tProbeD.pose( tLastDt, tHist, 16 );

    Vector< real > tH ;
    uint tCount ;
    real tDt ;
    tDump->save_history_state( tH, tCount, tDt );

    EXPECT_EQ( tDt, tLastDt );             // the P0 quantity travels

    EXPECT_TRUE( tB->restore_history_state( tH, tCount, tDt ) );

    tProbeB.shift();                       // the first post-restore shift
    tB->delta_time() = tNextDt ;
    tB->compute_bdf_coefficients();

    EXPECT_EQ( tProbeB.alpha(), tProbeA.alpha() );
    for ( uint k = 0; k < 5; ++k )
    {
        EXPECT_EQ( tProbeB.beta( k ), tProbeA.beta( k ) );
        EXPECT_EQ( tProbeB.h( k ), tProbeA.h( k ) );
    }
    EXPECT_EQ( tB->order_active(), 5u );

    delete tA ;
    delete tB ;
    delete tDump ;
}

// The validation matrix: everything here must REJECT and leave the
// cold-start ramp untouched — except the spare-slot case, which must pass.
TEST( BdfWarmStart, RestoreValidation )
{
    const real tGood[ 5 ] = { 3.1e-4, 2.7e-4, 3.4e-4, 2.9e-4, 0.0 };

    Vector< real > tH( 5 );
    for ( uint k = 0; k < 5; ++k ) tH( k ) = tGood[ k ] ;

    IWG_Timestep * tIWG = make_iwg();
    tIWG->set_timestepping_method( EulerMethod::BackwardDifference5 );
    BdfCoefficientProbe tProbe( *tIWG );

    // aH( 4 ) == 0 is the NORMAL spare slot: accept
    EXPECT_TRUE( tIWG->restore_history_state( tH, 16, 2.5e-4 ) );

    // step count zero would silently ramp to BDF1 behind a full history
    EXPECT_FALSE( tIWG->restore_history_state( tH, 0, 2.5e-4 ) );

    // the last completed step must be positive and finite
    EXPECT_FALSE( tIWG->restore_history_state( tH, 16, 0.0 ) );
    EXPECT_FALSE( tIWG->restore_history_state( tH, 16, -1.0e-4 ) );
    EXPECT_FALSE( tIWG->restore_history_state( tH, 16,
        std::numeric_limits< real >::quiet_NaN() ) );

    // wrong length
    Vector< real > tShort( 3, 1.0e-4 );
    EXPECT_FALSE( tIWG->restore_history_state( tShort, 16, 2.5e-4 ) );

    // NaN in the history
    Vector< real > tNaN = tH ;
    tNaN( 1 ) = std::numeric_limits< real >::quiet_NaN();
    EXPECT_FALSE( tIWG->restore_history_state( tNaN, 16, 2.5e-4 ) );

    // a REQUIRED slot at zero: BDF5 with step count 16 needs aH( 0..3 ) > 0
    Vector< real > tHole = tH ;
    tHole( 2 ) = 0.0 ;
    EXPECT_FALSE( tIWG->restore_history_state( tHole, 16, 2.5e-4 ) );

    // negative history entry
    Vector< real > tNeg = tH ;
    tNeg( 1 ) = -1.0e-4 ;
    EXPECT_FALSE( tIWG->restore_history_state( tNeg, 16, 2.5e-4 ) );

    // +Inf in the history and in the last step
    Vector< real > tInf = tH ;
    tInf( 0 ) = std::numeric_limits< real >::infinity();
    EXPECT_FALSE( tIWG->restore_history_state( tInf, 16, 2.5e-4 ) );
    EXPECT_FALSE( tIWG->restore_history_state( tH, 16,
        std::numeric_limits< real >::infinity() ) );

    // rejects leave the ramp state untouched, checked for EVERY gate on a
    // fresh object ( step count, last dt, length, NaN entry, required hole )
    IWG_Timestep * tFresh = make_iwg();
    tFresh->set_timestepping_method( EulerMethod::BackwardDifference5 );
    BdfCoefficientProbe tProbeF( *tFresh );
    EXPECT_FALSE( tFresh->restore_history_state( tH, 0, 2.5e-4 ) );
    EXPECT_FALSE( tFresh->restore_history_state( tH, 16, 0.0 ) );
    EXPECT_FALSE( tFresh->restore_history_state( tShort, 16, 2.5e-4 ) );
    EXPECT_FALSE( tFresh->restore_history_state( tNaN, 16, 2.5e-4 ) );
    EXPECT_FALSE( tFresh->restore_history_state( tHole, 16, 2.5e-4 ) );
    EXPECT_EQ( tProbeF.step_count(), 0u );
    EXPECT_EQ( tProbeF.delta_time(), 1.0 );   // the ctor default survives
    for ( uint k = 0; k < 5; ++k )
    {
        EXPECT_EQ( tProbeF.h( k ), 0.0 );
    }

    // a successful restore caps the counter at the configured order ( the
    // ramp saturates there; a huge dumped counter carries no information )
    IWG_Timestep * tCap = make_iwg();
    tCap->set_timestepping_method( EulerMethod::BackwardDifference5 );
    BdfCoefficientProbe tProbeC( *tCap );
    EXPECT_TRUE( tCap->restore_history_state( tH, 100000u, 2.5e-4 ) );
    EXPECT_EQ( tProbeC.step_count(), 5u );
    EXPECT_EQ( tProbeC.delta_time(), 2.5e-4 );

    // non-BDF2-5 methods accept the state harmlessly ( nothing reads mH )
    IWG_Timestep * tEuler = make_iwg();
    tEuler->set_timestepping_method( EulerMethod::BackwardDifference1 );
    EXPECT_TRUE( tEuler->restore_history_state( tH, 16, 2.5e-4 ) );
    tEuler->delta_time() = 3.0e-4 ;
    tEuler->compute_bdf_coefficients();
    BdfCoefficientProbe tProbeE( *tEuler );
    EXPECT_EQ( tProbeE.alpha(), 1.0 );        // BDF1 alpha untouched

    delete tIWG ;
    delete tFresh ;
    delete tCap ;
    delete tEuler ;
}

//------------------------------------------------------------------------------
// §6  shift_fields / reset_fields on a linked field
//------------------------------------------------------------------------------

namespace
{
    /**
     * A Poisson field on a unit square ( two TRI3 ) with a linked DofManager.
     * aMethodFirst sets the scheme before linking the field, otherwise after
     */
    class LinkedPoisson
    {
        public:

            std::unique_ptr< Mesh >                mMesh ;
            std::unique_ptr< KernelParameters >    mParams ;
            std::unique_ptr< Kernel >              mKernel ;
            IWG_Timestep                         * mIWG ;     // owned by the kernel
            DofManager                           * mField ;   // owned by the kernel

            LinkedPoisson( const EulerMethod aMethod, const bool aMethodFirst )
            {
                // must stay false: the Kernel ctor's MeshChecker refuses pre-existing edges
                mMesh.reset( new Mesh( 2, 0, false ) );

                mesh::ElementFactory tFactory ;

                Cell< mesh::Node * > & tNodes = mMesh->nodes();
                tNodes.push( new mesh::Node( 1, 0.0, 0.0 ) );
                tNodes.push( new mesh::Node( 2, 1.0, 0.0 ) );
                tNodes.push( new mesh::Node( 3, 1.0, 1.0 ) );
                tNodes.push( new mesh::Node( 4, 0.0, 1.0 ) );

                mesh::Block * tBlock = new mesh::Block( 1, 2 );
                const uint tTriangles[ 2 ][ 3 ] = { { 0, 1, 2 }, { 0, 2, 3 } };
                for ( uint e = 0; e < 2; ++e )
                {
                    mesh::Element * tTri =
                            tFactory.create_element( ElementType::TRI3, e + 1 );
                    for ( uint k = 0; k < 3; ++k )
                    {
                        tTri->insert_node( tNodes( tTriangles[ e ][ k ] ), k );
                    }
                    tTri->set_block_id( 1 );
                    mMesh->elements().push( tTri );
                    tBlock->insert_element( tTri );
                }
                mMesh->blocks().push( tBlock );
                mMesh->finalize();

                mParams.reset( new KernelParameters( mMesh.get() ) );
                mKernel.reset( new Kernel( mParams.get() ) );

                mIWG = dynamic_cast< IWG_Timestep * >( mKernel->create_equation(
                        IwgType::Poisson, ModelDimensionality::TwoD, { 1 } ) );
                EXPECT_NE( mIWG, nullptr );

                if ( aMethodFirst )
                {
                    mIWG->set_timestepping_method( aMethod );
                }

                mField = mKernel->create_field( mIWG );
                mField->set_solver( gDefaultSolver );

                if ( ! aMethodFirst )
                {
                    mIWG->set_timestepping_method( aMethod );
                }
            }

            LinkedPoisson( const LinkedPoisson & ) = delete ;
            LinkedPoisson( LinkedPoisson && ) = delete ;
            LinkedPoisson & operator=( const LinkedPoisson & ) = delete ;
            LinkedPoisson & operator=( LinkedPoisson && ) = delete ;

            //! "phi" for aLevel < 0, else the history field "phi<aLevel>"
            Vector< real > &
            level( const int aLevel )
            {
                return mMesh->field_data( aLevel < 0 ? std::string( "phi" )
                        : "phi" + std::to_string( aLevel ) );
            }

            //! a distinct value per level and node, level -1 is the current field
            static real
            value( const int aLevel, const index_t aNode )
            {
                return 10.0 * ( aLevel + 2 ) + static_cast< real >( aNode ) ;
            }

            void
            seed( const uint aOrder )
            {
                for ( int l = -1; l < ( int ) aOrder; ++l )
                {
                    Vector< real > & tData = this->level( l );

                    // one value per node; an empty level would pass vacuously
                    EXPECT_EQ( tData.length(), 4u ) << "level " << l ;
                    for ( index_t i = 0; i < tData.length(); ++i )
                    {
                        tData( i ) = value( l, i );
                    }
                }
            }
    };
}

// reset_fields undoes exactly one shift_fields: step-size history ( including
// the dropped slot, BDF5 reads mH( 3 ) ), step counter and last delta time
TEST( BdfFieldReset, ResetUndoesOneShift )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    LinkedPoisson tProblem( EulerMethod::BackwardDifference5, true );
    BdfCoefficientProbe tProbe( *tProblem.mIWG );

    const real tHist[ 4 ] = { 3.1e-4, 2.7e-4, 3.4e-4, 2.9e-4 };
    const real tLastDt = 2.55e-4 ;
    tProbe.pose( tLastDt, tHist, 16 );

    tProblem.mField->initialize();
    tProblem.seed( 5 );

    tProblem.mIWG->shift_fields();

    // the shift itself, so the reset below is not undoing a no-op
    ASSERT_EQ( tProbe.h( 0 ), tLastDt );
    ASSERT_EQ( tProbe.h( 3 ), tHist[ 2 ] );
    ASSERT_EQ( tProbe.step_count(), 17u );

    // the rejected step's iterate stays in the field; the retry shrinks the step
    {
        Vector< real > & tCurrent = tProblem.level( -1 );
        for ( index_t i = 0; i < tCurrent.length(); ++i )
        {
            tCurrent( i ) = -999.0 - static_cast< real >( i ) ;
        }
    }
    tProblem.mIWG->delta_time() = 0.5 * tLastDt ;

    // the failed iteration had assembled; the reset must mark the coefficients stale
    tProbe.mark_assembled();

    tProblem.mIWG->reset_fields();

    EXPECT_TRUE( tProbe.coeffs_dirty() );

    for ( uint k = 0; k < 4; ++k )
    {
        EXPECT_EQ( tProbe.h( k ), tHist[ k ] ) << "mH( " << k << " )" ;
    }
    EXPECT_EQ( tProbe.step_count(), 16u );
    EXPECT_EQ( tProbe.delta_time(), tLastDt );

    // all levels but the oldest ( overwritten by the shift ) are restored
    for ( int l = -1; l < 4; ++l )
    {
        const Vector< real > & tData = tProblem.level( l );
        for ( index_t i = 0; i < tData.length(); ++i )
        {
            EXPECT_EQ( tData( i ), LinkedPoisson::value( l, i ) )
                << "level " << l << ", node " << i ;
        }
    }
}

TEST( BdfFieldReset, LoweredOrdersSurviveResetSavepointAndRestart )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    const Cell< real > tRatios = { 1.0, 1.5, 1.4, 1.2, 1.1, 1.1, 1.1, 1.0, 2.0, 1.0, 1.0, 1.0,
                                   1.0, 2.0, 1.0, 1.5, 1.0, 1.0, 1.0, 1.0, 4.0, 1.0, 1.0, 1.0, 0.1 };
    const Cell< Cell< uint > > tOrders = {
        { 1, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2 },
        { 1, 2, 3, 3, 3, 3, 3, 3, 2, 2, 3, 3, 3, 2, 2, 3, 3, 3, 3, 3, 1, 2, 3, 3, 3 },
        { 1, 2, 2, 3, 3, 4, 4, 4, 2, 3, 3, 4, 4, 2, 3, 2, 3, 3, 4, 4, 1, 2, 3, 4, 4 },
        { 1, 2, 2, 2, 3, 4, 4, 5, 2, 3, 4, 4, 5, 2, 3, 2, 3, 4, 4, 5, 1, 2, 3, 4, 5 } };

    for ( uint tScheme = 0; tScheme < 4; ++tScheme )
    {
        const uint tFull = tScheme + 2 ;
        LinkedPoisson tProblem( tBdfMethods[ tScheme ], true );
        BdfCoefficientProbe tProbe( *tProblem.mIWG );
        tProblem.mField->initialize();
        IWG_Timestep & tIWG = *tProblem.mIWG ;

        real tStep = 1.0e-3 ;
        for ( uint k = 0; k < tRatios.size(); ++k )
        {
            tStep *= tRatios( k );
            const uint tRamp = std::min( k + 1, tFull );
            const uint tExpected = tOrders( tScheme )( k );
            SCOPED_TRACE( ::testing::Message() << "BDF" << tFull << " step " << k );

            tIWG.shift_fields();
            tIWG.delta_time() = 3.0 * tStep ;
            tIWG.compute_bdf_coefficients();
            tProbe.mark_assembled();
            tIWG.reset_fields();

            tIWG.make_savepoint();
            for ( uint j = 0; j < 2; ++j )
            {
                tIWG.shift_fields();
                tIWG.delta_time() = 5.0 * tStep ;
            }
            tIWG.restore_savepoint();

            if ( k > 0 )
            {
                Vector< real > tH ;
                uint tCount = 0 ;
                real tLast = 0.0 ;
                tIWG.save_history_state( tH, tCount, tLast );
                std::unique_ptr< IWG_Timestep > tResumed( make_iwg() );
                tResumed->set_timestepping_method( tBdfMethods[ tScheme ] );
                ASSERT_TRUE( tResumed->restore_history_state( tH, tCount, tLast ) );
                BdfCoefficientProbe( *tResumed ).shift();
                tResumed->delta_time() = tStep ;
                EXPECT_EQ( tResumed->order_pending(), tExpected );
            }

            tIWG.shift_fields();
            tIWG.delta_time() = tStep ;
            EXPECT_EQ( tIWG.order_pending(), tExpected );
            EXPECT_EQ( tIWG.ramp_order(), tRamp );
            tIWG.compute_bdf_coefficients();
            EXPECT_EQ( tIWG.order_active(), tExpected );
            tProbe.mark_assembled();
        }
    }
}

// history levels = order in either call order; shift_fields rotates all of them
TEST( BdfFieldReset, HistoryLevelsEqualTheOrderInEitherCallOrder )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    for ( const bool tMethodFirst : { true, false } )
    {
        LinkedPoisson tProblem( EulerMethod::BackwardDifference3, tMethodFirst );

        Cell< string > tParents ;
        Cell< string > tHistory ;
        tProblem.mIWG->history_field_labels( tParents, tHistory );

        ASSERT_EQ( tParents.size(), 1u );
        ASSERT_EQ( tHistory.size(), 3u ) << "method first: " << tMethodFirst ;
        for ( uint k = 0; k < 3; ++k )
        {
            EXPECT_EQ( tHistory( k ), "phi" + std::to_string( k ) );
            EXPECT_TRUE( tProblem.mMesh->field_exists( tHistory( k ) ) )
                << tHistory( k ) << ", method first: " << tMethodFirst ;
        }

        tProblem.mField->initialize();
        tProblem.seed( 3 );
        tProblem.mIWG->shift_fields();

        // phi -> phi0 -> phi1 -> phi2; the old phi2 falls off
        for ( int l = 0; l < 3; ++l )
        {
            const Vector< real > & tData = tProblem.level( l );
            for ( index_t i = 0; i < tData.length(); ++i )
            {
                EXPECT_EQ( tData( i ), LinkedPoisson::value( l - 1, i ) )
                    << "level " << l << ", node " << i << ", method first: " << tMethodFirst ;
            }
        }
    }
}

// =============================================================================
// §7  the element assembly: J = alpha M + h K, b = h f + M qhist
// =============================================================================
// A test IWG with known synthetic M, K, f, checked against the hand formula
// with the IWG's own coefficients ( §4 checks those ).
namespace
{
    class SyntheticMkfIwg : public IWG_Timestep
    {
        public:
            SyntheticMkfIwg() :
                IWG_Timestep( IwgType::Poisson, ModelDimensionality::TwoD, IwgMode::Direct )
            {
                mNumberOfDofsPerNode = 1 ;
                mNumberOfSpatialDimensions = 2 ;
                mNumberOfDerivativeDimensions = 2 ;
                mDofFields = { "phi" };
                this->initialize();
            }

            //! M( i, j ) = 1 + e + ( i == j ), K( i, j ) = ( i + 1 ) ( j + 1 ) / 10, f( i ) = i + e
            //! with e the element id, so neighbouring elements differ
            static real m( const index_t aElement, const uint i, const uint j )
            {
                return 1.0 + static_cast< real >( aElement ) + ( i == j ? 1.0 : 0.0 );
            }
            static real k( const uint i, const uint j )
            {
                return 0.1 * static_cast< real >( ( i + 1 ) * ( j + 1 ) );
            }
            static real f( const index_t aElement, const uint i )
            {
                return static_cast< real >( i ) + static_cast< real >( aElement );
            }

            void
            compute_mkf( Element * aElement ) override
            {
                mGroup->calculator()->link( aElement );
                const uint tN = aElement->number_of_local_dofs();
                if ( mTimeStepMatrices->M().n_rows() != tN )
                {
                    mTimeStepMatrices->set_flag( MatrixFlag::M );
                    mTimeStepMatrices->set_flag( MatrixFlag::K );
                    mTimeStepMatrices->set_flag( MatrixFlag::F );
                    mTimeStepMatrices->initialize( tN );
                }
                mTimeStepMatrices->reset();
                Matrix< real > & M = mTimeStepMatrices->M();
                Matrix< real > & K = mTimeStepMatrices->K();
                Vector< real > & F = mTimeStepMatrices->f();
                const index_t e = aElement->id();
                for ( uint j = 0; j < tN; ++j )
                {
                    for ( uint i = 0; i < tN; ++i )
                    {
                        M( i, j ) = m( e, i, j );
                        K( i, j ) = k( i, j );
                    }
                    F( j ) = f( e, j );
                }
            }
    };

    //! unit square as two TRI3, one dof field, history seeded per level and node
    class AssemblyProblem
    {
        public:
            std::unique_ptr< Mesh >                mMesh ;
            std::unique_ptr< KernelParameters >    mParams ;
            std::unique_ptr< Kernel >              mKernel ;
            SyntheticMkfIwg                      * mIWG ;     // owned by the kernel
            DofManager                           * mField ;   // owned by the kernel

            explicit
            AssemblyProblem( const EulerMethod aMethod )
            {
                mMesh.reset( new Mesh( 2, 0, false ) );
                mesh::ElementFactory tFactory ;
                Cell< mesh::Node * > & tNodes = mMesh->nodes();
                tNodes.push( new mesh::Node( 1, 0.0, 0.0 ) );
                tNodes.push( new mesh::Node( 2, 1.0, 0.0 ) );
                tNodes.push( new mesh::Node( 3, 1.0, 1.0 ) );
                tNodes.push( new mesh::Node( 4, 0.0, 1.0 ) );
                mesh::Block * tBlock = new mesh::Block( 1, 2 );
                const uint tTriangles[ 2 ][ 3 ] = { { 0, 1, 2 }, { 0, 2, 3 } };
                for ( uint e = 0; e < 2; ++e )
                {
                    mesh::Element * tTri = tFactory.create_element( ElementType::TRI3, e + 1 );
                    for ( uint k = 0; k < 3; ++k )
                    {
                        tTri->insert_node( tNodes( tTriangles[ e ][ k ] ), k );
                    }
                    tTri->set_block_id( 1 );
                    mMesh->elements().push( tTri );
                    tBlock->insert_element( tTri );
                }
                mMesh->blocks().push( tBlock );
                mMesh->finalize();
                mMesh->create_field( "phi" );
                mParams.reset( new KernelParameters( mMesh.get() ) );
                mKernel.reset( new Kernel( mParams.get() ) );
                mIWG = new SyntheticMkfIwg();
                mIWG->select_blocks( { 1 } );
                mKernel->add_equation( mIWG );
                mIWG->set_timestepping_method( aMethod );
                mField = mKernel->create_field( mIWG );
                mField->set_solver( gDefaultSolver );
                mField->initialize();
            }
            AssemblyProblem( const AssemblyProblem & ) = delete ;
            AssemblyProblem( AssemblyProblem && ) = delete ;
            AssemblyProblem & operator=( const AssemblyProblem & ) = delete ;
            AssemblyProblem & operator=( AssemblyProblem && ) = delete ;

            static real
            history_value( const uint aLevel, const index_t aNode )
            {
                return 10.0 * ( aLevel + 1 ) + static_cast< real >( aNode ) ;
            }

            //! plants history_value into phi0 .. phi<aOrder-1>
            void
            seed( const uint aOrder )
            {
                for ( uint s = 0; s < aOrder; ++s )
                {
                    Vector< real > & tData = mMesh->field_data( "phi" + std::to_string( s ) );
                    ASSERT_EQ( tData.length(), 4u ) << "level " << s ;
                    for ( index_t i = 0; i < tData.length(); ++i )
                    {
                        tData( i ) = history_value( s, i );
                    }
                }
            }
    };

    //! assembles every element of block 1 and checks J and b against the hand
    //! formula with the probe's alpha and beta; aOrder is the order expected to run
    void
    expect_bdf_assembly( AssemblyProblem & aProblem, const uint aOrder )
    {
        BdfCoefficientProbe tProbe( *aProblem.mIWG );
        Block * tBlock = aProblem.mField->block( 1 );
        Calculator * tCalc = tBlock->calculator();
        ASSERT_NE( tCalc, nullptr );
        ASSERT_EQ( tBlock->elements().size(), 2u );
        // as DofManager::compute_jacobian_and_rhs does before assembling a block
        aProblem.mIWG->link_to_group( tBlock );
        const real tDt = tProbe.delta_time();
        for ( Element * tElement : tBlock->elements() )
        {
            const uint tN = tElement->number_of_local_dofs();
            ASSERT_EQ( tN, 3u );
            Matrix< real > tJ( tN, tN );
            Vector< real > tB( tN );
            aProblem.mIWG->compute_jacobian_and_rhs( tElement, tJ, tB );
            ASSERT_EQ( aProblem.mIWG->order_active(), aOrder ) << "element " << tElement->id();

            // the calculator is still linked to this element
            const index_t e = tElement->id();
            const real tAlpha = aOrder > 1 ? tProbe.alpha() : 1.0 ;
            for ( uint i = 0; i < tN; ++i )
            {
                real tExpectB = tDt * SyntheticMkfIwg::f( e, i );
                for ( uint j = 0; j < tN; ++j )
                {
                    const real tExpectJ = tAlpha * SyntheticMkfIwg::m( e, i, j ) + tDt * SyntheticMkfIwg::k( i, j );
                    EXPECT_NEAR( tJ( i, j ), tExpectJ, 1e-12 * std::max( 1.0, std::abs( tExpectJ ) ) )
                        << "element " << e << " J( " << i << ", " << j << " )";
                    // b = h f + M qhist, with the unscaled M
                    real tQj = 0.0 ;
                    if ( aOrder > 1 )
                    {
                        for ( uint s = 0; s < aOrder; ++s )
                        {
                            const real tSign = ( s % 2 == 0 ) ? 1.0 : -1.0 ;
                            tQj += tSign * tProbe.beta( s ) * tCalc->qold( s )( j );
                        }
                    }
                    else
                    {
                        tQj = tCalc->qold( 0 )( j );
                    }
                    tExpectB += SyntheticMkfIwg::m( e, i, j ) * tQj ;
                }
                EXPECT_NEAR( tB( i ), tExpectB, 1e-12 * std::max( 1.0, std::abs( tExpectB ) ) )
                    << "element " << e << " b( " << i << " )";
            }
        }
    }
}

TEST( BdfAssembly, Bdf1ToBdf5MatchTheHandFormula )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }
    const EulerMethod tMethods[ 5 ] = {
        EulerMethod::BackwardDifference1,
        EulerMethod::BackwardDifference2,
        EulerMethod::BackwardDifference3,
        EulerMethod::BackwardDifference4,
        EulerMethod::BackwardDifference5 };
    const real tH[ 4 ] = { 0.25, 0.25, 0.25, 0.25 };
    for ( uint p = 1; p <= 5; ++p )
    {
        AssemblyProblem tProblem( tMethods[ p - 1 ] );
        tProblem.seed( p );
        BdfCoefficientProbe tProbe( *tProblem.mIWG );
        // a constant-step history long past the startup ramp
        tProbe.pose( 0.25, tH, 16 );
        tProbe.mark_dirty();
        expect_bdf_assembly( tProblem, p );
    }
}

TEST( BdfAssembly, RampRunsTheOrderTheHistorySupports )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }
    // BDF4 configured, two steps taken: the assembly must be BDF2's
    AssemblyProblem tProblem( EulerMethod::BackwardDifference4 );
    tProblem.seed( 4 );
    BdfCoefficientProbe tProbe( *tProblem.mIWG );
    const real tH[ 4 ] = { 0.25, 0.25, 0.25, 0.25 };
    tProbe.pose( 0.25, tH, 2 );
    tProbe.mark_dirty();
    expect_bdf_assembly( tProblem, 2 );
}

