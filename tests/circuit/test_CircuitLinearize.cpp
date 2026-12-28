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

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <functional>
#include <vector>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Component.hpp"
#include "cl_Diode.hpp"
#include "cl_ElectricalCircuit.hpp"
#include "cl_Matrix.hpp"
#include "cl_SourceFunction.hpp"
#include "cl_Vector.hpp"

#ifdef BELFEM_HDF5
#include "cl_HDF5.hpp"
#endif

using namespace belfem;
using namespace belfem::electronics;

namespace
{
    using Law = std::function< real( real ) >;

    real
    bisect( const Law & aFunction, real aLow, real aHigh )
    {
        for ( uint k = 0; k < 200; ++k )
        {
            const real tMid = 0.5 * ( aLow + aHigh );
            ( aFunction( tMid ) < 0.0 ? aLow : aHigh ) = tMid ;
        }
        return 0.5 * ( aLow + aHigh );
    }

    struct Element
    {
        char mType ; // R: ohm; D: Is, Vt; S: Ic, n, Ec * length
        real mA ;
        real mB = 0.0 ;
        real mC = 0.0 ;

        void
        create( ElectricalCircuit & aCircuit, const index_t aPlus, const index_t aMinus ) const
        {
            if ( mType == 'R' ) aCircuit.create_resistor( mA, aPlus, aMinus, "R" );
            if ( mType == 'D' ) aCircuit.create_diode( mA, mB, aPlus, aMinus, "D" );
            if ( mType == 'S' ) aCircuit.create_superconductor( mA, mB, mC, 1.0, aPlus, aMinus, "S" );
        }

        // reference laws, independent of the element classes
        real
        current( const real aV ) const
        {
            if ( mType == 'R' ) return aV / mA ;
            if ( mType == 'D' ) return mA * std::expm1( aV / mB ) + 1e-12 * aV ;
            const auto tVoltage = [ & ]( const real aI )
            {
                const real x = std::abs( aI ) / mA ;
                return std::copysign( mC * ( std::pow( x, mB ) + 1e-6 * x ), aI ) - aV ;
            };
            return bisect( tVoltage, -1e4, 1e4 );
        }
    };

    // the circuit owns the source
    SourceFunction *
    constant( const real aValue )
    {
        SourceFunction * aSource = new SourceFunction();
        aSource->set_constant( aValue );
        return aSource ;
    }

    void
    start_step( ElectricalCircuit & aCircuit, const real aDeltaTime = 1e-3 )
    {
        aCircuit.set_timestep( aDeltaTime );
        aCircuit.shift();
        aCircuit.compute_MNA_matrix();
    }

    // repeats a pending solve as the field iteration does
    CircuitStatus
    solve( ElectricalCircuit & aCircuit, const Vector< real > & aI, Vector< real > & aU, Matrix< real > & aZ )
    {
        CircuitStatus aStatus = CircuitStatus::Pending ;
        for ( uint k = 0; k < 10 && aStatus == CircuitStatus::Pending; ++k )
        {
            aStatus = aCircuit.linearize( aI, aU, aZ );
        }
        return aStatus ;
    }
}

//------------------------------------------------------------------------------

TEST( CircuitLinearize, ParallelElementsShareTheCurrent )
{
    const Element tDiode{ 'D', 1e-14, 0.026 }, tS20{ 'S', 60.0, 20.0, 1e-4 }, tS40{ 'S', 60.0, 40.0, 1e-4 };
    std::vector< Element > tTen( 10, tDiode );
    tTen.push_back( { 'R', 1.0 } );
    const std::vector< std::vector< Element > > tCases = {
        { tDiode, { 'R', 1.0 } }, { tDiode, { 'R', 1e-3 } }, { { 'D', 1e-33, 0.026 }, { 'R', 10.0 } },
        { tDiode, { 'D', 1e-9, 0.04 }, { 'R', 0.5 } }, { tS20, { 'R', 1e-3 } }, { tS20, { 'R', 0.2 } }, { tS20, tS40 },
        { tS20, tDiode }, tTen };

    for ( uint c = 0; c < tCases.size(); ++c )
    {
        for ( const real tI : { 1e-6, 5.0, 110.0, -5.0, -110.0 } )
        {
            SCOPED_TRACE( ::testing::Message() << "case " << c << ", " << tI << " A" );
            ElectricalCircuit tCircuit( 2 );
            for ( const Element & tElement : tCases[ c ] ) tElement.create( tCircuit, 0, 1 );
            tCircuit.create_terminal_pair( 0, 1, "Z" );
            start_step( tCircuit );

            const auto tVoltage = [ & ]( const real aI )
            {
                return bisect( [ & ]( const real aV )
                {
                    real tSum = -aI ;
                    for ( const Element & tElement : tCases[ c ] ) tSum += tElement.current( aV );
                    return tSum ;
                }, -2000.0, 2000.0 );
            };

            // the pair draws its current from the plus node
            Vector< real > tU ;
            Matrix< real > tZ ;
            ASSERT_EQ( solve( tCircuit, Vector< real >( 1, -tI ), tU, tZ ), CircuitStatus::Solved );
            const real tV = tVoltage( tI );
            const real tH = 1e-3 * std::abs( tI );
            const real tSlope = ( tVoltage( tI + tH ) - tVoltage( tI - tH ) ) / ( 2.0 * tH );

            // the balance is met to 1e-9 of the current, a finite difference to about 1e-4
            EXPECT_NEAR( tU( 0 ), tV, 1e-8 * std::abs( tSlope * tI ) + 1e-9 * std::abs( tV ) + 1e-15 );
            EXPECT_NEAR( tZ( 0, 0 ), tSlope, 2e-3 * tSlope );
            EXPECT_EQ( tU( 0 ), tCircuit.voltage( 0 ) );
            EXPECT_EQ( tCircuit.defect_report(), "" );
        }
    }
}

//------------------------------------------------------------------------------

TEST( CircuitLinearize, ASmallSeriesResistanceIsResolved )
{
    const Element tDiode{ 'D', 1e-14, 0.026 };
    const std::vector< Element > tSeries = { { 'R', 0.0 }, { 'R', 1e-6 }, { 'R', 1.5e-5 }, { 'R', 0.05 }, { 'R', 0.5 },
                                             { 'S', 60.0, 20.0, 1e-4 } };
    for ( uint c = 0; c < tSeries.size(); ++c )
    {
        for ( const bool tDiodeFirst : { true, false } )
        {
            SCOPED_TRACE( ::testing::Message() << "case " << c << ( tDiodeFirst ? ", diode first" : ", diode last" ) );
            ElectricalCircuit tCircuit( 3 );
            ( tDiodeFirst ? tDiode : tSeries[ c ] ).create( tCircuit, 0, 1 );
            ( tDiodeFirst ? tSeries[ c ] : tDiode ).create( tCircuit, 1, 2 );
            tCircuit.create_terminal_pair( 0, 2, "Z" );
            start_step( tCircuit );

            const real tDrop = tSeries[ c ].mType == 'R' ? 2.0 * tSeries[ c ].mA : 1e-4 * ( std::pow( 1.0 / 30.0, 20 ) + 1e-6 / 30.0 );
            Vector< real > tU ;
            Matrix< real > tZ ;
            ASSERT_EQ( solve( tCircuit, Vector< real >( 1, -2.0 ), tU, tZ ), CircuitStatus::Solved );
            EXPECT_NEAR( tU( 0 ), 0.026 * std::log1p( 2.0 / 1e-14 ) + tDrop, 1e-10 );

            // blocked: 5 pA through the leakage of 1e-12 S
            ASSERT_EQ( solve( tCircuit, Vector< real >( 1, 5e-12 ), tU, tZ ), CircuitStatus::Solved );
            EXPECT_NEAR( tU( 0 ), -( 5e-12 - 1e-14 ) / 1e-12, 1e-2 );
        }
    }
}

TEST( CircuitLinearize, AFloatingElementKeepsWeakPathsToGround )
{
    for ( const Element & tLink : { Element{ 'S', 52.4288, 20.0, 1.220703125e-4 }, Element{ 'R', 1e-7 }, Element{ 'R', 1.5e-8 } } )
    {
        SCOPED_TRACE( tLink.mType );
        ElectricalCircuit tCircuit( 3 );
        tCircuit.create_resistor( 1e6, 0, 2, "RA" );
        tCircuit.create_resistor( 1e6, 1, 2, "RB" );
        tLink.create( tCircuit, 0, 1 );
        tCircuit.create_terminal_pair( 0, 2, "ZA" );
        tCircuit.create_terminal_pair( 1, 2, "ZB" );
        start_step( tCircuit );
        Vector< real > tU ;
        Matrix< real > tZ ;
        ASSERT_EQ( solve( tCircuit, Vector< real >( 2, -1e-6 ), tU, tZ ), CircuitStatus::Solved );
        for ( uint k = 0; k < 2; ++k )
        {
            EXPECT_NEAR( tU( k ), 1.0, 1e-8 );
            for ( uint j = 0; j < 2; ++j ) EXPECT_NEAR( tZ( j, k ), 5e5, 1e-2 );
        }
    }
}

TEST( CircuitLinearize, SpecialElementsHaveTheirImpedance )
{
    Vector< real > tU ;
    Matrix< real > tZ ;
    {
        // n = 1 is a resistor of Ec * length / Ic plus the linear term
        ElectricalCircuit tCircuit( 2 );
        tCircuit.create_superconductor( 60.0, 1.0, 1e-4, 1.0, 0, 1, "S" );
        tCircuit.create_terminal_pair( 0, 1, "Z" );
        start_step( tCircuit );
        ASSERT_EQ( solve( tCircuit, Vector< real >( 1, 0.0 ), tU, tZ ), CircuitStatus::Solved );
        EXPECT_NEAR( tZ( 0, 0 ), 1e-4 / 60.0 * ( 1.0 + 1e-6 ), 1e-18 );
    }
    {
        // reference: 1 Ohm in parallel with 1 Ohm - 1 kOhm
        ElectricalCircuit tCircuit( 3 );
        tCircuit.create_resistor( 1.0, 0, 2, "Ra" );
        tCircuit.create_resistor( 1.0, 1, 2, "Rb" );
        tCircuit.create_resistor( -1e3, 0, 1, "Rn" );
        tCircuit.create_terminal_pair( 0, 2, "Z" );
        start_step( tCircuit );
        ASSERT_EQ( solve( tCircuit, Vector< real >( 1, -1.0 ), tU, tZ ), CircuitStatus::Solved );
        EXPECT_NEAR( tZ( 0, 0 ), 999.0 / 998.0, 1e-12 );
        EXPECT_NEAR( tU( 0 ), 999.0 / 998.0, 1e-9 );
    }
    {
        ElectricalCircuit tCircuit( 3 );
        tCircuit.create_voltage_source( constant( 1.0 ), 0, 2, "V1" );
        tCircuit.create_voltage_source( constant( 2.0 ), 1, 2, "V2" );
        tCircuit.create_resistor( -5.0, 0, 1, "Rn" );
        tCircuit.create_terminal_pair( 0, 1, "Z" );
        start_step( tCircuit );
        ASSERT_EQ( solve( tCircuit, Vector< real >( 1, 3.0 ), tU, tZ ), CircuitStatus::Solved );
        EXPECT_NEAR( tU( 0 ), -1.0, 1e-14 );
        EXPECT_NEAR( tCircuit.component( 2 )->get_current(), 0.2, 1e-14 );
    }
    {
        // the voltage of 1e-11 V is close to the rounding of the 1 V at both ends
        ElectricalCircuit tCircuit( 3 );
        tCircuit.create_voltage_source( constant( 1.0 ), 0, 2, "V1" );
        tCircuit.create_resistor( 1e-6, 0, 1, "R" );
        tCircuit.create_terminal_pair( 1, 2, "Z" );
        start_step( tCircuit );
        ASSERT_EQ( solve( tCircuit, Vector< real >( 1, 1e-5 ), tU, tZ ), CircuitStatus::Solved );
        EXPECT_NEAR( tCircuit.component( 1 )->get_current(), 1e-5, 1e-13 );
        EXPECT_NEAR( tZ( 0, 0 ), 1e-6, 1e-15 );
    }
    {
        // reference: Ic ( 1 V / Vc )^( 1 / n ), linear term below 1e-10
        ElectricalCircuit tCircuit( 2 );
        tCircuit.create_voltage_source( constant( 1.0 ), 0, 1, "V1" );
        tCircuit.create_superconductor( 60.0, 40.0, 1e-4, 1.0, 0, 1, "S" );
        start_step( tCircuit );
        ASSERT_EQ( solve( tCircuit, Vector< real >(), tU, tZ ), CircuitStatus::Solved );
        EXPECT_NEAR( tCircuit.component( 1 )->get_current(), 60.0 * std::pow( 1e4, 1.0 / 40.0 ), 1e-7 );
    }
}

TEST( CircuitLinearize, APendingVoltageIncludesTheNextCorrection )
{
    ElectricalCircuit tCircuit( 3 );
    tCircuit.create_voltage_source( constant( 1.0 ), 0, 2, "V1" );
    tCircuit.create_resistor( 1e-3, 0, 1, "R" );
    tCircuit.create_superconductor( 60.0, 40.0, 1e-4, 1.0, 1, 2, "S" );
    tCircuit.create_terminal_pair( 1, 2, "Z" );
    start_step( tCircuit );
    Vector< real > tPending ;
    Vector< real > tU ;
    Matrix< real > tZ ;
    const Vector< real > tNoCurrent( 1, 0.0 );
    ASSERT_EQ( tCircuit.linearize( tNoCurrent, tPending, tZ ), CircuitStatus::Pending );
    ASSERT_EQ( tCircuit.linearize( tNoCurrent, tU, tZ ), CircuitStatus::Solved );
    // the node voltage alone is off by 3.9e-4 V
    EXPECT_NEAR( tPending( 0 ), tU( 0 ), 1e-4 );
}

TEST( CircuitLinearize, TheTangentOfADiodeMissesItsLaw )
{
    ElectricNode tNodes[ 2 ];
    Cell< ElectricNode * > tEnds = { &tNodes[ 0 ], &tNodes[ 1 ] };
    Diode tDiode( 1e-4, 0.026, tEnds );
    const auto tLaw = []( const real aV ) { return 1e-4 * std::expm1( aV / 0.026 ) + 1e-12 * aV ; };
    for ( const real tTangent : { -0.1, 0.0, 0.2 } )
    {
        for ( const real tV : { -0.2, 0.05, 0.3 } )
        {
            tNodes[ 0 ].set_voltage( tTangent );
            tDiode.reset_linearisation();
            tNodes[ 0 ].set_voltage( tV );
            const real tExpect = tLaw( tV ) - tLaw( tTangent ) - tDiode.dIdV() * ( tV - tTangent );
            EXPECT_NEAR( tDiode.law_error(), tExpect, 1e-10 * std::abs( tLaw( tV ) ) + 1e-10 * std::abs( tLaw( tTangent ) ) );
        }
    }
}

TEST( CircuitLinearize, AWeaklyGroundedLoopIsBalancedWithinRounding )
{
    for ( const real tGround : { 1e-3, 1e3, 1e6 } )
    {
        for ( uint k = 1; k <= 40; ++k )
        {
            const real tI = 100.0 * std::sin( 0.5 * M_PI * k / 40.0 );
            ElectricalCircuit tCircuit( 4 );
            tCircuit.create_current_source( constant( tI ), 0, 2, "I" );
            tCircuit.create_resistor( 0.05, 0, 2, "Rd" );
            tCircuit.create_resistor( tGround, 1, 3, "Rg" );
            tCircuit.create_diode( 1e-14, 0.026, 0, 1, "D1" );
            tCircuit.create_diode( 1e-14, 0.026, 1, 2, "D2" );
            tCircuit.create_terminal_pair( 0, 1, "Z1" );
            tCircuit.create_terminal_pair( 1, 2, "Z2" );
            start_step( tCircuit );
            Vector< real > tU ;
            Matrix< real > tZ ;
            const CircuitStatus tStatus = solve( tCircuit, Vector< real >( 2, -0.37 * tI ), tU, tZ );
            ASSERT_EQ( tStatus, CircuitStatus::Solved ) << tGround << " Ohm, " << tI << " A: " << tCircuit.defect_report();
            EXPECT_NEAR( tU( 0 ) + tU( 1 ), -0.05 * 0.63 * tI, 1e-9 * tI );
        }
    }
}

//------------------------------------------------------------------------------

namespace
{
    void
    build_mixed( ElectricalCircuit & aCircuit )
    {
        aCircuit.create_resistor( 0.5, 0, 3, "R1" );
        aCircuit.create_inductor( 1e-3, 1, 0, 1, "L1" );
        aCircuit.create_capacitor( 1e-3, 1, 1, 3, "C1" );
        aCircuit.create_superconductor( 60.0, 20.0, 1e-4, 1.0, 1, 2, "S1" );
        aCircuit.create_diode( 1e-14, 0.026, 2, 3, "D1" );
        aCircuit.create_resistor( 1e-3, 0, 2, "R2" );
        aCircuit.create_terminal_pair( 0, 3, "ZA" );
        aCircuit.create_terminal_pair( 1, 3, "ZB" );
    }

    std::vector< real >
    currents( const ElectricalCircuit & aCircuit )
    {
        std::vector< real > aValues ;
        for ( uint k = 0; k < aCircuit.number_of_components(); ++k )
        {
            aValues.push_back( aCircuit.component( k )->get_current() );
        }
        return aValues ;
    }
}

TEST( CircuitLinearize, TheImpedanceIsTheSlopeOfTheVoltage )
{
    ElectricalCircuit tCircuit( 4 );
    build_mixed( tCircuit );
    start_step( tCircuit );

    const Vector< real > tI = { -40.0, -70.0 };
    Vector< real > tU, tPlus, tMinus ;
    Matrix< real > tZ, tOther ;
    ASSERT_EQ( solve( tCircuit, tI, tU, tZ ), CircuitStatus::Solved );
    EXPECT_GT( std::abs( tZ( 0, 0 ) - tZ( 1, 1 ) ), 1e-6 * tZ( 0, 0 ) );
    for ( uint k = 0; k < 2; ++k )
    {
        const real tH = 1e-3 ;
        Vector< real > tShifted = tI ;
        tShifted( k ) = tI( k ) + tH ;
        ASSERT_EQ( solve( tCircuit, tShifted, tPlus, tOther ), CircuitStatus::Solved );
        tShifted( k ) = tI( k ) - tH ;
        ASSERT_EQ( solve( tCircuit, tShifted, tMinus, tOther ), CircuitStatus::Solved );
        for ( uint j = 0; j < 2; ++j )
        {
            EXPECT_NEAR( tZ( j, k ), -( tPlus( j ) - tMinus( j ) ) / ( 2.0 * tH ), 1e-4 * tZ( 0, 0 ) );
        }
    }
}

TEST( CircuitLinearize, ASingularCircuitIsReported )
{
    ElectricalCircuit tCircuit( 3 );
    tCircuit.create_current_source( constant( 1.0 ), 0, 2, "I1" );
    tCircuit.create_terminal_pair( 0, 2, "Z" );
    tCircuit.create_resistor( 1.0, 1, 2, "R1" );
    start_step( tCircuit );
    Vector< real > tU ;
    Matrix< real > tZ ;
    EXPECT_EQ( tCircuit.linearize( Vector< real >( 1, 0.0 ), tU, tZ ), CircuitStatus::Failed );
    EXPECT_NE( tCircuit.defect_report(), "" );
}

TEST( CircuitLinearize, ACircuitRecoversFromASingularMatrix )
{
    ElectricalCircuit tCircuit( 3 );
    tCircuit.create_current_source( constant( 1.0 ), 0, 2, "I" );
    tCircuit.create_switch( false, 1.5e-3, 0, 1, "S" );
    tCircuit.create_resistor( 2.0, 1, 2, "R" );
    tCircuit.create_terminal_pair( 0, 2, "Z" );
    Vector< real > tU ;
    Matrix< real > tZ ;
    start_step( tCircuit );
    EXPECT_EQ( tCircuit.linearize( Vector< real >( 1, 0.5 ), tU, tZ ), CircuitStatus::Failed );
    tCircuit.shift_back();
    start_step( tCircuit, 2e-3 );
    ASSERT_EQ( solve( tCircuit, Vector< real >( 1, 0.5 ), tU, tZ ), CircuitStatus::Solved );
    EXPECT_NEAR( std::abs( tU( 0 ) ), 3.0, 1e-9 );
    EXPECT_NEAR( tZ( 0, 0 ), 2.0, 1e-12 );
}

TEST( CircuitLinearize, AnInfiniteTerminalVoltageIsAFailure )
{
    ElectricalCircuit tCircuit( 3 );
    tCircuit.create_voltage_source( constant( 1e308 ), 0, 2, "V1" );
    tCircuit.create_voltage_source( constant( -1e308 ), 1, 2, "V2" );
    tCircuit.create_terminal_pair( 0, 1, "Z" );
    start_step( tCircuit );
    Vector< real > tU ;
    Matrix< real > tZ ;
    EXPECT_EQ( solve( tCircuit, Vector< real >( 1, 0.0 ), tU, tZ ), CircuitStatus::Failed );
}

TEST( CircuitLinearize, ARejectedStepRestoresTheClock )
{
    // 330 us - 110 us + 55 us is less than 275 us in double precision
    ElectricalCircuit tCircuit( 2 );
    tCircuit.create_resistor( 1.0, 0, 1, "R" );
    tCircuit.create_switch( false, 0.000275, 0, 1, "S" );
    for ( uint k = 0; k < 3; ++k ) start_step( tCircuit, 0.00011 );
    tCircuit.shift_back();
    EXPECT_FALSE( tCircuit.component( 1 )->is_closed() );
    start_step( tCircuit, 0.000055 );
    EXPECT_TRUE( tCircuit.component( 1 )->is_closed() );
}

TEST( CircuitLinearize, AnElementNeedsTwoNodes )
{
    ElectricalCircuit tCircuit( 2 );
    EXPECT_THROW( tCircuit.create_resistor( 1.0, 1, 1, "R" ), std::runtime_error );
    EXPECT_THROW( tCircuit.create_diode( 1e-14, 0.026, 0, 0, "D" ), std::runtime_error );
    EXPECT_THROW( ElectricalCircuit( 1 ), std::runtime_error );
}

TEST( CircuitLinearize, ARejectedStepRestoresTheElements )
{
    ElectricalCircuit tCircuit( 4 );
    build_mixed( tCircuit );
    Vector< real > tU, tAgain ;
    Matrix< real > tZ ;
    start_step( tCircuit );
    ASSERT_EQ( solve( tCircuit, { -40.0, -70.0 }, tU, tZ ), CircuitStatus::Solved );
    for ( uint k = 0; k < 2; ++k ) tCircuit.set_current_and_voltage( k, k == 0 ? -40.0 : -70.0, tCircuit.voltage( k ) );
    const std::vector< real > tAccepted = currents( tCircuit );

    start_step( tCircuit );
    solve( tCircuit, { 90.0, -200.0 }, tAgain, tZ );
    tCircuit.shift_back();

    const std::vector< real > tRestored = currents( tCircuit );
    for ( uint k = 0; k < tAccepted.size(); ++k )
    {
        EXPECT_NEAR( tRestored[ k ], tAccepted[ k ], 1e-8 * ( 1.0 + std::abs( tAccepted[ k ] ) ) ) << tCircuit.component( k )->get_label();
    }
    EXPECT_EQ( tCircuit.voltage( 0 ), tU( 0 ) );
}

#ifdef BELFEM_HDF5
TEST( CircuitLinearize, ARestartRestoresTheElements )
{
    const std::string tPath = ::testing::TempDir() + "belfem_circuit_linearize.hdf5" ;
    ElectricalCircuit tCircuit( 4 ), tOther( 4 );
    build_mixed( tCircuit );
    build_mixed( tOther );
    Vector< real > tU ;
    Matrix< real > tZ ;
    start_step( tCircuit );
    ASSERT_EQ( solve( tCircuit, { -40.0, -70.0 }, tU, tZ ), CircuitStatus::Solved );
    {
        HDF5 tFile( tPath, FileMode::NEW );
        tFile.create_group( "circuit" );
        tCircuit.save_state( tFile.active_group() );
    }
    {
        HDF5 tFile( tPath, FileMode::OPEN_RDONLY );
        tFile.select_group( "circuit" );
        tOther.load_state( tFile.active_group() );
    }
    std::remove( tPath.c_str() );

    const std::vector< real > tSaved = currents( tCircuit ), tLoaded = currents( tOther );
    for ( uint k = 0; k < tSaved.size(); ++k )
    {
        EXPECT_NEAR( tLoaded[ k ], tSaved[ k ], 1e-8 * ( 1.0 + std::abs( tSaved[ k ] ) ) ) << tCircuit.component( k )->get_label();
    }
}
#endif

TEST( CircuitLinearize, AnExponentBelowOneIsRefused )
{
    ElectricalCircuit tCircuit( 2 );
    EXPECT_THROW( tCircuit.create_superconductor( 60.0, 0.9, 1e-4, 1.0, 0, 1, "S" ), std::runtime_error );
}
