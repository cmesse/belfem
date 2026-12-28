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
#include <memory>
#include <string>
#include <vector>

#include "cl_Circuit.hpp"
#include "cl_ElectricalCircuitFactory.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_DofMgr_SolverData.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_IWG_Timestep.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_SpMatrix.hpp"
#include "cl_ThermalFactory.hpp"
#include "commtools.hpp"
#include "constants.hpp"
#include "support/bar_in_air.hpp"
#include "support/periodic_tape.hpp"
#include "support/side_coating.hpp"
#include "support/steady_current.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    const std::string gSource = "* a source beside the bar\nIs live 0 SIN(0 100 25)\n" ;

    //! in release, the MPI program aborts on an error instead of throwing
    bool
    aborts_on_error()
    {
#ifdef NDEBUG
        return comm_size() > 1 ;
#else
        return false ;
#endif
    }

    //! current that the source delivers into the live node
    real
    delivered( const real aTime )
    {
        return -100.0 * std::sin( 50.0 * constant::pi * aTime );
    }

    //! forwards to a circuit, but can replace the result of its solve
    class StandIn : public Circuit
    {
        Circuit & mCircuit ;
        std::string mReport = "stand-in" ;

    public:

        //! results of the next calls; the last one repeats
        std::vector< CircuitStatus > mScript = { CircuitStatus::Solved };

        explicit StandIn( Circuit & aCircuit ) : mCircuit( aCircuit ) {}

        CircuitStatus
        linearize( const Vector< real > & aI, Vector< real > & aU, Matrix< real > & aZ ) override
        {
            const CircuitStatus aStatus = mScript.front();
            if ( mScript.size() > 1 ) mScript.erase( mScript.begin() );
            const CircuitStatus tTrue = mCircuit.linearize( aI, aU, aZ );
            return aStatus == CircuitStatus::Solved ? tTrue : aStatus ;
        }

        const std::string & defect_report() const override { return mReport ; }
        index_t number_of_terminal_pairs() const override { return mCircuit.number_of_terminal_pairs(); }
        void set_timestep( const real aTimestep ) override { mCircuit.set_timestep( aTimestep ); }
        void set_omega( const real aOmega ) override { mCircuit.set_omega( aOmega ); }
        void compute_jacobian_and_rhs() override { mCircuit.compute_jacobian_and_rhs(); }
        void compute_MNA_matrix() override { mCircuit.compute_MNA_matrix(); }
        void shift() override { mCircuit.shift(); }
        void shift_back() override { mCircuit.shift_back(); }
        void solve() override { mCircuit.solve(); }
        real residual() const override { return mCircuit.residual(); }
        real current( const index_t aIndex ) const override { return mCircuit.current( aIndex ); }
        real voltage( const index_t aIndex ) const override { return mCircuit.voltage( aIndex ); }
        void set_current_and_voltage( const index_t aIndex, const real aI, const real aV ) override { mCircuit.set_current_and_voltage( aIndex, aI, aV ); }
        void save_timestep() override { mCircuit.save_timestep(); }
        void save_state( hid_t aFile ) override { mCircuit.save_state( aFile ); }
        void load_state( hid_t aFile ) override { mCircuit.load_state( aFile ); }
    };
}

//------------------------------------------------------------------------------

TEST( CircuitCoupling, TheFieldFollowsTheLawOfTheElement )
{
    struct Case { const char * mCards ; std::function< real( real ) > mVoltage ; };
    const std::vector< Case > tCases = {
        { "R1 live 0 1m\n", []( const real aI ) { return 1e-3 * aI ; } },
        { "R1 live 0 20m\n", []( const real aI ) { return 0.02 * aI ; } },
        { "* belfem: superconductor S1 n+=live n-=0 Ic=60 n=20 Ec=1e-4 length=1\n",
          []( const real aI ) { return std::copysign( 1e-4 * ( std::pow( std::abs( aI ) / 60.0, 20 ) + 1e-6 * std::abs( aI ) / 60.0 ), aI ); } } };

    for ( const Case & tCase : tCases )
    {
        SCOPED_TRACE( tCase.mCards );
        ScratchDir tDir ;
        copy_bar();
        tDir.write( "drive.cir", gSource + tCase.mCards + ".end\n" );
        Bar tBar( tDir.write( "input.conf", deck( Drive::Circuit, "bdf2", gTight ) ), Drive::Circuit );
        for ( uint k = 0; k < 8; ++k )
        {
            tBar.step();
            if ( comm_rank() != 0 ) continue ;
            // U_z1 comes from the field matrices, not from the circuit
            const real tI = delivered( tBar.control().time() ) - tBar.terminal_current();
            const real tU = tCase.mVoltage( tI );
            EXPECT_NEAR( tBar.global( "U_z1" ), tU, 1e-6 * std::abs( tU ) + 1e-11 ) << "step " << k ;
        }
        EXPECT_EQ( tBar.mNumRejected, 0u );
    }
}

TEST( CircuitCoupling, TheInductorKeepsItsHistory )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", gSource + "L1 live 0 10u\n.end\n" );
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Circuit, "bdf2", gTight ) );
    real tLast = 0.0 ;
    for ( const uint tRun : { 0, 1 } )
    {
        std::unique_ptr< StandIn > tCircuit ;
        Bar tBar( tDeck, Drive::Circuit, Heat::None, 77.0, [ & ]( Circuit * aCircuit )
        {
            tCircuit = std::make_unique< StandIn >( *aCircuit );
            return tCircuit.get();
        } );
        for ( uint k = 0; k < 5; ++k )
        {
            if ( k == 2 ) tCircuit->mScript = { CircuitStatus::Solved, CircuitStatus::Failed, CircuitStatus::Solved };
            tBar.step();
            if ( comm_rank() != 0 ) continue ;
            const real tI = delivered( tBar.control().time() ) - tBar.terminal_current();
            const real tU = 1e-5 * ( tI - tLast ) / tBar.delta_time();
            EXPECT_NEAR( tBar.global( "U_z1" ), tU, 1e-6 * std::abs( tU ) + 1e-11 ) << "run " << tRun << ", step " << k ;
            tLast = tI ;
        }
        EXPECT_EQ( tBar.mNumRejected, 1u );
        tBar.control().save_memdump( "memdump.hdf5" );
    }
}

TEST( CircuitCoupling, ACircuitAtRestIsAccepted )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", "* no drive\nIs live 0 DC 0\nR1 live 0 1m\n.end\n" );
    Bar tBar( tDir.write( "input.conf", deck( Drive::Circuit, "bdf1", gTight ) ), Drive::Circuit );
    for ( uint k = 0; k < 2; ++k ) tBar.step();
    EXPECT_EQ( tBar.mNumRejected, 0u );
    if ( comm_rank() == 0 )
    {
        EXPECT_EQ( tBar.terminal_current(), 0.0 );
    }
}

TEST( CircuitCoupling, ABarWithoutACircuitRestsUntilItIsDriven )
{
    ScratchDir tDir ;
    copy_bar();
    std::string tDeck = deck( Drive::Voltage, "bdf1", gTight );
    replace( tDeck, "type : sine ;", "type : ramp ;\n        offset : 1 ms ;" );
    Bar tBar( tDir.write( "input.conf", tDeck ), Drive::Voltage );
    uint tNumAtRest = 0 ;
    while ( tBar.control().time() < 3e-3 )
    {
        tBar.step();
        if ( comm_rank() != 0 ) continue ;
        EXPECT_TRUE( std::isfinite( tBar.terminal_current() ) && std::isfinite( tBar.imposed() ) );
        tNumAtRest += tBar.imposed() == 0.0 ;
        EXPECT_EQ( tBar.terminal_current() == 0.0, tBar.imposed() == 0.0 ) << tBar.control().time() ;
    }
    EXPECT_EQ( tBar.mNumRejected, 0u );
    if ( comm_rank() == 0 )
    {
        EXPECT_GT( tNumAtRest, 0u );
        EXPECT_NE( tBar.imposed(), 0.0 );
    }
}

TEST( CircuitCoupling, AResidualWithoutALoadIsNotRest )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", deck( Drive::Voltage, "bdf1", gTight ) ), Drive::Voltage );
    const auto tResidual = [ & ]( const real aFirst )
    {
        tBar.equation().set_algorithm( SolverAlgorithm::NewtonRaphson );
        tBar.dofs().compute_jacobian_and_rhs();
        if ( comm_rank() == 0 )
        {
            tBar.dofs().rhs_vector().fill( 0.0 );
            tBar.dofs().rhs_vector()( 0 ) = aFirst ;
        }
        tBar.dofs().compute_residual();
        return tBar.dofs().residual( 1 );
    };

    tBar.start();
    EXPECT_LT( tResidual( 0.0 ), 1e-12 );
#ifdef BELFEM_BLAZE
    // The squared entry underflows, so its norm is zero.
    EXPECT_FALSE( tResidual( 1e-200 ) < 1.0 );
#endif
    EXPECT_TRUE( std::isnan( tResidual( BELFEM_QUIET_NAN ) ) );

    tBar.step();
    tBar.start();
    EXPECT_FALSE( tResidual( 0.0 ) < 1.0 );
}

//------------------------------------------------------------------------------

TEST( CircuitCoupling, TheAddedImpedanceActsLikeASeriesResistor )
{
    ScratchDir tDir ;
    copy_bar();
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Voltage, "bdf1", gTight ) );

    for ( const SolverAlgorithm tAlgorithm : { SolverAlgorithm::Picard, SolverAlgorithm::NewtonRaphson } )
    {
        SCOPED_TRACE( tAlgorithm == SolverAlgorithm::Picard ? "Picard" : "Newton" );
        real tOld = 0.0, tResidual = 0.0 ;

        const auto tSolve = [ & ]( const real aVoltage, const real aImpedance )
        {
            Bar tBar( tDeck, Drive::Voltage, Heat::None, 300.0 );
            for ( uint k = 0; k < 2; ++k ) tBar.step();
            tBar.start();
            if ( comm_rank() == 0 ) tOld = tBar.terminal_current();

            fem::DofManager & tDofs = tBar.dofs();
            tBar.equation().set_algorithm( tAlgorithm );
            tBar.equation().set_omega( 1.0 );
            tDofs.compute_jacobian_and_rhs();
            Cell< fem::Dof * > tTerminal ;
            Matrix< real > tBlock( 1, 1, aImpedance * tBar.delta_time() );
            if ( comm_rank() == 0 )
            {
                tTerminal.push( tDofs.abstract_dofs()( 0 ) );
                tDofs.rhs_vector()( tTerminal( 0 )->index() ) += aVoltage * tBar.delta_time();
            }
            tDofs.compute_residual();
            if ( comm_rank() == 0 && aImpedance > 0.0 )
            {
                tDofs.solver_data()->add_dof_coupling( tTerminal, tBlock );
            }
            tDofs.solve_from_residual();
            tResidual = tDofs.residual( 1 );
            return comm_rank() == 0 ? tBar.terminal_current() : 0.0 ;
        };

        const real tV = 1e-3 ;
        const real tFree  = tSolve( tV, 0.0 );
        const real tTwice = tSolve( 2.0 * tV, 0.0 );
        // I = I_free - G Z ( I - I_old )
        real tG = ( tTwice - tFree ) / tV ;
        broadcast( tG );
        ASSERT_NE( tG, 0.0 );
        const real tZ = 2.0 / tG ;
        const real tExpect = ( tFree + 2.0 * tOld ) / 3.0 ;
        const real tCoupled = tSolve( tV, tZ );
        if ( comm_rank() == 0 )
        {
            EXPECT_NEAR( tCoupled, tExpect, 1e-8 * std::abs( tExpect ) );
        }
        if ( tAlgorithm == SolverAlgorithm::NewtonRaphson )
        {
            EXPECT_LT( tResidual, 1e-6 );
        }
    }
}

TEST( CircuitCoupling, TwoPairsShareACircuitBesideOtherTerminals )
{
    ScratchDir tDir ;
    copy_bar( "four_bars_in_air_tri3.msh" );
    tDir.write( "drive.cir", "* two pairs behind one source\nIs a 0 SIN(0 100 25)\nRa a 0 1m\nRab a b 2m\nRb b 0 5m\n.end\n" );
    std::string tText = deck( Drive::Voltage, "bdf2", gTight );
    const auto tReplace = [ & ]( const std::string & aOld, const std::string & aNew )
    {
        tText.replace( tText.find( aOld ), aOld.size(), aNew );
    };
    tReplace( "blocks : 2 ;", "blocks : 5 ;" );
    tReplace( "blocks : 1 ;", "blocks : 1, 2, 3, 4 ;" );
    tReplace( "    voltage\n    {\n        input terminals : [1] ;", "    voltage\n    {\n        label : V ;\n        input terminals : [2] ;" );
    const std::string tKey = "boundary conditions\n{\n" ;
    tText.insert( tText.find( tKey ) + tKey.size(), "    current\n    {\n        label : I ;\n        input terminals : [1] ;\n"
        "        type : sine ;\n        period : 40 ms ;\n        amplitude : 30 A ;\n    }\n" );
    const auto tPair = []( const std::string & aLabel, const std::string & aNode, const std::string & aTerminal, const std::string & aLength )
    {
        return "        terminal pair\n        {\n            label : " + aLabel + " ;\n            node + : " + aNode
            + " ;\n            node - : 0 ;\n            input terminals : [" + aTerminal + "] ;\n            length : " + aLength + " m ;\n        }\n" ;
    };
    tText += "\ncircuit\n{\n    file : drive.cir ;\n    topology\n    {\n" + tPair( "ZA", "a", "3", "1" ) + tPair( "ZB", "b", "4", "4" ) + "    }\n}\n" ;

    Bar tBar( tDir.write( "input.conf", tText ), Drive::Circuit );
    for ( uint k = 0; k < 6; ++k )
    {
        tBar.step();
        // without the coupling terms between the pairs the iteration needs far more solves
        EXPECT_LE( tBar.control().iteration(), 6u );
        if ( comm_rank() != 0 ) continue ;
        // in 2D, the reported voltage is per metre
        const real tUa = tBar.global( "U_za" ), tUb = 4.0 * tBar.global( "U_zb" ), tShared = ( tUa - tUb ) / 2e-3 ;
        const real tScale = 1e-7 * std::abs( delivered( tBar.control().time() ) );
        EXPECT_NEAR( delivered( tBar.control().time() ) - tBar.global( "I_za" ) - tUa / 1e-3 - tShared, 0.0, tScale );
        EXPECT_NEAR( -tBar.global( "I_zb" ) - tUb / 5e-3 + tShared, 0.0, tScale );
        EXPECT_GT( std::abs( tBar.global( "I_zb" ) ), 0.1 );
    }
}

//------------------------------------------------------------------------------

TEST( CircuitCoupling, AFailedCircuitRejectsTheStepOnAllRanks )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", gSource + "R1 live 0 1m\n.end\n" );
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Circuit, "bdf1", gTight ) );
    for ( const bool tCoupled : { true, false } )
    {
        SCOPED_TRACE( tCoupled ? "coupled" : "magnetic" );
        std::unique_ptr< StandIn > tCircuit ;
        Bar tBar( tDeck, Drive::Circuit, Heat::None, 77.0, [ & ]( Circuit * aCircuit )
        {
            tCircuit = std::make_unique< StandIn >( *aCircuit );
            return tCircuit.get();
        } );
        // only the result on rank 0 counts
        if ( comm_rank() == 0 ) tCircuit->mScript = { CircuitStatus::Solved, CircuitStatus::Failed, CircuitStatus::Solved };
        for ( const bool tFails : { true, false } )
        {
            if ( tCoupled ) tBar.control().initialize_timestep();
            else            tBar.control().initialize_magnetic();
            if ( tCoupled ) tBar.control().solve_coupled();
            else            tBar.control().solve_magnetic();
            EXPECT_EQ( tBar.control().reset(), tFails );
        }
        EXPECT_GT( tBar.control().time(), 0.0 );
    }
}

TEST( CircuitCoupling, AnUnsolvedCircuitIsNotAccepted )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", gSource + "R1 live 0 1m\n.end\n" );
    for ( const std::string tEnergy : { "        energy tolerance : 0 ;\n", "        energy tolerance : 1e-12 ;\n" } )
    {
        const std::string tDeck = tDir.write( "input.conf", deck( Drive::Circuit, "bdf1",
            "        tolerance : 0.5 ;\n        min iterations : 0 ;\n        max iterations : 8 ;\n" + tEnergy ) );
        for ( const Heat tHeat : { Heat::None, Heat::Segregated, Heat::Coupled } )
        {
            SCOPED_TRACE( ::testing::Message() << tEnergy << "heat " << static_cast< int >( tHeat ) );
            std::unique_ptr< StandIn > tCircuit ;
            Bar tBar( tDeck, Drive::Circuit, tHeat, 77.0, [ & ]( Circuit * aCircuit )
            {
                tCircuit = std::make_unique< StandIn >( *aCircuit );
                return tCircuit.get();
            } );
            if ( comm_rank() == 0 ) tCircuit->mScript = { CircuitStatus::Pending };
            tBar.attempt();
            EXPECT_TRUE( tBar.control().reset() );
            if ( comm_rank() == 0 ) tCircuit->mScript = { CircuitStatus::Solved };
            tBar.attempt();
            EXPECT_FALSE( tBar.control().reset() );
        }
    }
}

TEST( CircuitCoupling, ExhaustedRetriesNameTheCircuit )
{
    if ( aborts_on_error() ) GTEST_SKIP();

    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", gSource + "R1 live 0 1m\n.end\n" );
    std::unique_ptr< StandIn > tCircuit ;
    Bar tBar( tDir.write( "input.conf", deck( Drive::Circuit, "bdf1", gTight, false,
        "        minimum timestep : 0.25 ms ;\n        floor retries : 2 ;\n" ) ), Drive::Circuit, Heat::None, 77.0, [ & ]( Circuit * aCircuit )
    {
        tCircuit = std::make_unique< StandIn >( *aCircuit );
        return tCircuit.get();
    } );
    tCircuit->mScript = { CircuitStatus::Failed };
    const std::string tMessage = refusal( [ & ]() { for ( uint k = 0; k < 9; ++k ) tBar.attempt(); } );
    EXPECT_NE( tMessage.find( "the circuit could not be solved" ), std::string::npos ) << tMessage ;
    EXPECT_NE( tMessage.find( comm_rank() == 0 ? "stand-in" : "see rank 0" ), std::string::npos ) << tMessage ;
}

TEST( CircuitCoupling, ARestartWithoutTheStateOfTheCircuitIsRefused )
{
    if ( aborts_on_error() ) GTEST_SKIP();

    struct Case { Drive mDrive ; const char * mSaved ; const char * mReason ; };
    // below 0.1 Ohm the current is an unknown, so the saved vector is one entry shorter
    for ( const Case & tCase : { Case{ Drive::Voltage, "R1 live 0 1m\n", "no circuit state" },
                                 Case{ Drive::Circuit, "R1 live 0 1\n", "does not match the circuit" } } )
    {
        SCOPED_TRACE( tCase.mReason );
        ScratchDir tDir ;
        copy_bar();
        tDir.write( "drive.cir", gSource + tCase.mSaved + ".end\n" );
        {
            Bar tBar( tDir.write( "input.conf", deck( tCase.mDrive, "bdf1", gTight ) ), tCase.mDrive );
            tBar.step();
            tBar.control().save_memdump( "memdump.hdf5" );
        }
        tDir.write( "drive.cir", gSource + "R1 live 0 1m\n.end\n" );
        const std::string tDeck = tDir.write( "input.conf", deck( Drive::Circuit, "bdf1", gTight ) );
        const std::string tMessage = refusal( [ & ]() { Bar tBar( tDeck, Drive::Circuit ); } );
        EXPECT_NE( tMessage.find( "the circuit cannot be resumed" ), std::string::npos ) << tMessage ;
        EXPECT_NE( tMessage.find( comm_rank() == 0 ? tCase.mReason : "see rank 0" ), std::string::npos ) << tMessage ;
    }
}

//------------------------------------------------------------------------------

TEST( CircuitCoupling, OnePairAddsNoMatrixEntry )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", gSource + "R1 live 0 1m\n.end\n" );
    index_t tNumEntries[ 2 ] = { 0, 0 };
    for ( const Drive tDrive : { Drive::Voltage, Drive::Circuit } )
    {
        Bar tBar( tDir.write( "input.conf", deck( tDrive, "bdf1", gTight ) ), tDrive );
        tBar.step();
        if ( comm_rank() == 0 )
        {
            tNumEntries[ tDrive == Drive::Circuit ] =
                tBar.dofs().solver_data()->matrix( fem::dofmgr::MatrixType::System )->number_of_nonzeros();
        }
    }
    EXPECT_EQ( tNumEntries[ 0 ], tNumEntries[ 1 ] );
}
