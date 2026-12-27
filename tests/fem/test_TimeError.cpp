/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iterator>
#include <memory>
#include <string>
#include <vector>

#include "cl_ElectricalCircuitFactory.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_IWG_Timestep.hpp"
#include "cl_MaterialFactory.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_SpMatrix.hpp"
#include "commtools.hpp"
#include "cl_Communicator.hpp"
#include "cl_Logger.hpp"
#include "constants.hpp"
#include "fn_sum.hpp"
#include "fn_max.hpp"
#include "fn_dot.hpp"
#include "cl_ThermalFactory.hpp"
#include "cl_HDF5.hpp"
#include "support/bdf_probe.hpp"
#include "support/periodic_tape.hpp"
#include "support/steady_current.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    enum class Drive { Voltage, Current, Circuit };
    enum class Heat { None, Segregated, Coupled };

    const std::string gCopper = "    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n" ;
    const std::string gYbco   = "    ybco\n    {\n        builtin : ybco ;\n        jc : 1e7 A/m^2 ;\n        n : 15 ;\n"
                                "        ec : 1e-4 V/m ;\n        resistivity type : power-law ;\n    }\n" ;

    std::string
    deck( const Drive aDrive, const std::string & aScheme, const std::string & aNonLinear,
          const bool aSuperconductor = false, const std::string & aTimestep = "" )
    {
        std::string aDeck = "mesh\n{\n    file : bar.msh ;\n    unit : mm ;\n}\n\n"
            "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n"
            "    nonlinear\n    {\n        algorithm : Newton ;\n" + aNonLinear + "    }\n"
            "    timestep\n    {\n        initial timestep : 0.25 ms ;\n        maximum timestep : 2 ms ;\n"
            "        simulation time : 1 s ;\n        scheme : " + aScheme + " ;\n" + aTimestep + "    }\n}\n\n"
            "materials\n{\n" + ( aSuperconductor ? gYbco : gCopper ) + "}\n\n"
            "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
            "topology\n{\n    air\n    {\n        blocks : 2 ;\n    }\n    "
            + ( aSuperconductor ? "superconductor\n    {\n        blocks : 1 ;\n        material : ybco ;\n    }\n"
                                : "conductor\n    {\n        blocks : 1 ;\n        material : copper ;\n    }\n" )
            + "}\n\n" ;

        const std::string tShape = "        type : sine ;\n        period : 40 ms ;\n    }\n}\n" ;
        switch ( aDrive )
        {
            case Drive::Voltage :
                return aDeck + "boundary conditions\n{\n    voltage\n    {\n        input terminals : [1] ;\n"
                       "        length : 1 m ;\n        amplitude : 1 mV ;\n" + tShape ;
            case Drive::Current :
                return aDeck + "boundary conditions\n{\n    current\n    {\n        input terminals : [1] ;\n"
                       "        amplitude : 30 A ;\n" + tShape ;
            default :
                return aDeck + "boundary conditions\n{\n}\n\ncircuit\n{\n    file : drive.cir ;\n    topology\n    {\n"
                       "        terminal pair\n        {\n            label : Z1 ;\n            node + : live ;\n"
                       "            node - : 0 ;\n            input terminals : [1] ;\n            length : 1 m ;\n"
                       "        }\n    }\n}\n" ;
        }
    }

    class Bar
    {
        TbulkGuard                         mTbulkGuard ;
        fem::MaxwellFactory                mFactory ;
        std::unique_ptr< electronics::ElectricalCircuitFactory > mCircuit ;
        std::shared_ptr< fem::Kernel >     mKernel ;
        std::shared_ptr< fem::Controller > mControl ;
        std::unique_ptr< fem::ThermalFactory > mThermalFactory ;
        std::shared_ptr< fem::Kernel >     mThermal ;
        const bool                         mSegregated ;

        void
        set_currents()
        {
            auto tBCs = mFactory.current_BCs();
            Vector< real > tCurrents( tBCs.size(), BELFEM_EPS );
            for ( uint k = 0; k < tBCs.size(); ++k ) tCurrents( k ) = tBCs( k )->value();
            static_cast< fem::IWG_Maxwell * >( mKernel->dofmgr()->iwg() )->set_currents( tCurrents );
        }

    public:

        uint mNumRejected = 0 ;

        Bar( const std::string & aDeck, const Drive aDrive, const Heat aHeat = Heat::None, const real aT = 77.0 ) :
            mFactory( aDeck ), mSegregated( aHeat == Heat::Segregated )
        {
            gTbulk = aT ;
            if ( aDrive == Drive::Circuit )
            {
                mCircuit = std::make_unique< electronics::ElectricalCircuitFactory >( aDeck, mFactory.boundary_conditions() );
            }
            mKernel = mFactory.create_magnetic_kernel();
            mKernel->mesh()->field_data( "phi" ).fill( 0.0 );
            Vector< real > tCurrents( mFactory.current_BCs().size(), BELFEM_EPS );
            static_cast< fem::IWG_Maxwell * >( mKernel->dofmgr()->iwg() )->set_currents( tCurrents );
            mControl = mFactory.create_controller();
            if ( aDrive == Drive::Circuit ) mControl->set_circuit( mCircuit->circuit() );
            if ( aHeat != Heat::None )
            {
                mThermalFactory = std::make_unique< fem::ThermalFactory >( aDeck, mKernel.get() );
                mThermal = mThermalFactory->create_thermal_kernel();
                mThermal->mesh()->field_data( "T" ).fill( gTbulk );
                static_cast< fem::IWG_Timestep * >( mThermal->dofmgr()->iwg() )->set_timestepping_method( mControl->euler_method() );
                mControl->set_thermal_kernel( mThermal.get() );
            }
            mControl->load_memdump( "memdump.hdf5" );
        }

        void
        start()
        {
            if ( mSegregated ) mControl->initialize_magnetic();
            else               mControl->initialize_timestep();
            this->set_currents();
        }

        void
        attempt()
        {
            this->start();
            if ( ! mSegregated )
            {
                mControl->solve_coupled();
                return ;
            }
            mControl->solve_magnetic();
            this->heat();
        }

        void
        heat()
        {
            while ( ! mControl->reset() && std::abs( mControl->time() - mControl->time_thermal() ) > 1e-12 )
            {
                mControl->initialize_thermal();
                mControl->solve_thermal();
            }
        }

        void
        step( const bool aSave = true )
        {
            for ( this->attempt(); mControl->reset(); this->attempt() ) ++mNumRejected ;
            mControl->finalize( aSave );
            if ( aSave ) mControl->save_IV( "" );
        }

        fem::Controller & control() { return *mControl ; }
        fem::DofManager & dofs()    { return *mKernel->dofmgr() ; }
        real delta_time()           { return static_cast< fem::IWG_Timestep * >( mKernel->dofmgr()->iwg() )->delta_time() ; }
        real attempted_time()       { return mKernel->mesh()->time_stamp() ; }
        uint order()                { return static_cast< fem::IWG_Timestep * >( mKernel->dofmgr()->iwg() )->order_active() ; }
        real global( const std::string & aLabel ) { return mKernel->mesh()->global_variable( aLabel )->value() ; }
        real imposed()              { return mKernel->boundary_conditions()( 0 )->value() ; }
        real & loss()               { return mKernel->mesh()->global_variable( "dotQ" )->value() ; }
        fem::IWG_Timestep & equation() { return *static_cast< fem::IWG_Timestep * >( mKernel->dofmgr()->iwg() ) ; }
        fem::Kernel & thermal()     { return *mThermal ; }
        //! Collective. A rank without heated elements keeps an old order.
        uint
        thermal_order()
        {
            uint tOrder = static_cast< fem::IWG_Timestep * >( mThermal->dofmgr()->iwg() )->order_active(), tHighest = 0 ;
            allreduce( &tOrder, &tHighest, 1 );
            return tHighest ;
        }

        real terminal_current()     { return mKernel->dofmgr()->abstract_dofs()( 0 )->value() ; }
    };

    void
    copy_bar()
    {
        if ( comm_rank() == 0 )
        {
            std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/bar_in_air_tri3.msh", "bar.msh" );
        }
        comm_barrier();
    }

    const std::string gTight = "        tolerance : 1e-12 ;\n        energy tolerance : 0 ;\n" ;

    // the coefficients do not depend on the number of ranks, so parallel runs use one scheme
    Cell< const char * >
    schemes()
    {
        if ( comm_size() > 1 ) return { "bdf3" };
        return { "bdf1", "bdf2", "bdf3", "bdf4", "bdf5" };
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, AVoltageDrivenTerminalReportsItsVoltage )
{
    for ( const char * tScheme : schemes() )
    {
        SCOPED_TRACE( tScheme );
        ScratchDir tDir ;
        copy_bar();
        const std::string tDeck = tDir.write( "input.conf", deck( Drive::Voltage, tScheme, gTight , true ) );

        for ( const uint tNumSteps : { 9, 3 } )
        {
            if ( tNumSteps == 3 && tScheme[ 3 ] != '3' && tScheme[ 3 ] != '5' ) continue ;
            SCOPED_TRACE( tNumSteps );
            Bar tBar( tDeck, Drive::Voltage );
            real tFirst = 0.0 ;
            for ( uint k = 0; k < tNumSteps; ++k )
            {
                tBar.step();
                if ( k == 0 ) tFirst = tBar.delta_time();
                if ( comm_rank() == 0 )
                {
                    EXPECT_NEAR( tBar.global( "U_1" ), tBar.imposed(), 1e-8 * std::abs( tBar.imposed() ) ) << "step " << k ;
                }
            }
            if ( tNumSteps == 9 )
            {
                EXPECT_GT( tBar.delta_time(), 1.5 * tFirst );
                EXPECT_EQ( tBar.order(), ( uint ) ( tScheme[ 3 ] - '0' ) );
            }
            tBar.control().save_memdump( "memdump.hdf5" );
        }
    }
}

TEST( TimeError, ARejectedStepLeavesTheVoltageRight )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", deck( Drive::Voltage, "bdf3",
        gTight + "        max iterations : 9 ;\n", true ) ), Drive::Voltage );
    for ( uint k = 0; k < 12; ++k )
    {
        tBar.step();
        if ( comm_rank() == 0 )
        {
            EXPECT_NEAR( tBar.global( "U_1" ), tBar.imposed(), 1e-6 * std::abs( tBar.imposed() ) ) << "step " << k ;
        }
    }
    EXPECT_GT( tBar.mNumRejected, 0u );
}

//------------------------------------------------------------------------------

TEST( TimeError, TheEstimateIsTheChangeToTheNextOrder )
{
    for ( const char * tScheme : schemes() )
    {
        SCOPED_TRACE( tScheme );
        ScratchDir tDir ;
        copy_bar();
        const std::string tDeck = tDir.write( "input.conf", deck( Drive::Current, tScheme, gTight , true ) );

        Cell< Vector< real > > tStates( 1, Vector< real >() );
        Cell< real > tTimes( 1, 0.0 );
        real tError = 0.0, tRate = 0.0 ;

        for ( const bool tRestart : { false, true } )
        {
            SCOPED_TRACE( tRestart ? "restart" : "first run" );
            Bar tBar( tDeck, Drive::Current );
            for ( uint k = 0; k < ( tRestart ? 4 : 8 ); ++k )
            {
                tBar.step();
                if ( comm_rank() != 0 ) continue ;

                Vector< real > tState ;
                tBar.dofs().full_lhs( tState );
                if ( tTimes.size() == 1 ) tStates( 0 ).set_size( tState.length(), 0.0 );
                tStates.push( tState );
                tTimes.push( tBar.control().time() );

                const uint p = tBar.order();
                if ( tStates.size() < p + 2 ) continue ;

                // divided differences ( Hairer et al. 1993, §III.5 )
                const uint n = tStates.size() - 1 ;
                Cell< Vector< real > > tTable ;
                for ( uint j = 0; j < p + 2; ++j ) tTable.push( tStates( n - j ) );
                for ( uint i = 1; i < p + 2; ++i )
                {
                    for ( uint j = 0; j + i < p + 2; ++j )
                    {
                        tTable( j ) = ( tTable( j ) - tTable( j + 1 ) ) / ( tTimes( n - j ) - tTimes( n - j - i ) );
                    }
                }
                real tFactor = 1.0 ;
                for ( uint j = 1; j < p + 1; ++j ) tFactor *= tTimes( n ) - tTimes( n - j );
                const real h = tTimes( n ) - tTimes( n - 1 );
                Vector< real > tDefect( tState.length() );
                tDefect = tFactor * tTable( 0 );
                Vector< real > tDerivative( tState.length() );
                tDerivative = ( tStates( n ) - tStates( n - 1 ) ) / h ;

                SpMatrix & M = *tBar.dofs().full_mass();
                Vector< real > tProduct( tState.length() );
                tProduct = M * tDefect ;
                tError += h * dot( tDefect, tProduct );
                tProduct = M * tDerivative ;
                tRate  += h * dot( tDerivative, tProduct );
            }
            if ( comm_rank() == 0 )
            {
                EXPECT_GT( tError, 0.0 );
                const uint n = tTimes.size() - 1 ;
                const real tRatio = ( tTimes( n ) - tTimes( n - 1 ) ) / ( tTimes( 2 ) - tTimes( 1 ) );
                EXPECT_GT( std::abs( tRatio - 1.0 ), 0.01 );
                EXPECT_NEAR( tBar.control().time_error(), std::sqrt( tError / tRate ), 1e-6 * std::sqrt( tError / tRate ) );
            }
            tBar.control().save_memdump( "memdump.hdf5" );
        }
    }
}

TEST( TimeError, TheEstimateDoesNotDependOnTheSavedSteps )
{
    ScratchDir tDir ;
    copy_bar();
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Current, "bdf3", gTight , true ) );
    const uint tNumSteps = 8 ;
    real tError[ 2 ], tDotQ[ 2 ];
    for ( const bool tSaveAll : { false, true } )
    {
        Bar tBar( tDeck, Drive::Current );
        for ( uint k = 0; k < tNumSteps; ++k ) tBar.step( tSaveAll || k + 1 == tNumSteps );
        if ( comm_rank() == 0 ) tError[ tSaveAll ] = tBar.control().time_error();
        tDotQ[ tSaveAll ]  = tBar.global( "dotQ" );
    }
    if ( comm_rank() == 0 )
    {
        EXPECT_GT( tError[ 1 ], 0.0 );
        EXPECT_NEAR( tError[ 0 ], tError[ 1 ], 1e-9 * tError[ 1 ] );
        EXPECT_GT( tDotQ[ 1 ], 0.0 );
        EXPECT_NEAR( tDotQ[ 0 ], tDotQ[ 1 ], 1e-9 * tDotQ[ 1 ] );
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, TheWarningNamesTheRemedy )
{
    struct Case { const char * mLimit ; bool mWarns ; };
    for ( const Case & tCase : { Case{ "0.001", true }, Case{ "0.9", false }, Case{ "0", false } } )
    {
        SCOPED_TRACE( tCase.mLimit );
        ScratchDir tDir ;
        copy_bar();
        std::string tText = deck( Drive::Current, "bdf1", gTight, true,
                                  std::string( "        time error tolerance : " ) + tCase.mLimit + " ;\n" );
        tText.replace( tText.find( "simulation time : 1 s" ), 21, "simulation time : 2 ms" );
        Bar tBar( tDir.write( "input.conf", tText ), Drive::Current );

        ::testing::internal::CaptureStdout();
        while ( tBar.control().time() < tBar.control().simulation_time() ) tBar.step();
        const std::string tOutput = ::testing::internal::GetCapturedStdout();
        if ( comm_rank() == 0 )
        {
            EXPECT_EQ( tOutput.find( "Reduce maximum timestep or use a higher order scheme" ) != std::string::npos, tCase.mWarns );
            EXPECT_EQ( tOutput.find( "does not see the errors of the circuit" ) != std::string::npos, tCase.mWarns );
            EXPECT_EQ( std::isnan( tBar.control().time_error() ), std::string( tCase.mLimit ) == "0" );
        }
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, TheCircuitLagIsTheChangeOfTheTerminalCurrent )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", "* a current source with an inductor beside the bar\nIs live 0 SIN(0 100 25)\nL1 live 0 10u\n.end\n" );
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Circuit, "bdf1", gTight ) );

    real tLag = 0.0, tTotal = 0.0, tPrevious = 0.0 ;
    for ( const uint tNumSteps : { 5, 3 } )
    {
        Bar tBar( tDeck, Drive::Circuit );
        for ( uint k = 0; k < tNumSteps; ++k )
        {
            tBar.step();
            if ( comm_rank() != 0 ) continue ;
            const real tCurrent = tBar.terminal_current();
            tLag   += tBar.delta_time() * std::pow( tCurrent - tPrevious, 2 );
            tTotal += tBar.delta_time() * tCurrent * tCurrent ;
            tPrevious = tCurrent ;
        }
        if ( comm_rank() == 0 )
        {
            EXPECT_GT( tLag, 0.0 );
            EXPECT_NEAR( tBar.control().circuit_lag(), std::sqrt( tLag / tTotal ), 1e-9 );
        }
        tBar.control().save_memdump( "memdump.hdf5" );
    }
}

TEST( TimeError, AFailedCircuitSolveEndsTheAttempt )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", "* a current source beside a resistor\nIs live 0 SIN(0 100 25)\nR1 live 0 1m\n.end\n" );

    // this circuit cannot converge in one iteration
    Bar tBar( tDir.write( "input.conf", deck( Drive::Circuit, "bdf1",
        gTight + "        min iterations : 0 ;\n        max iterations : 1 ;\n" ) ), Drive::Circuit );
    const auto tMark = -7.0 ;
    for ( const bool tCoupled : { true, false } )
    {
        SCOPED_TRACE( tCoupled ? "coupled" : "magnetic" );
        if ( tCoupled ) tBar.control().initialize_timestep();
        else            tBar.control().initialize_magnetic();
        EXPECT_TRUE( tBar.control().reset() );
        EXPECT_EQ( tBar.control().time(), 0.0 );

        tBar.loss() = tMark ;
        if ( tCoupled ) tBar.control().solve_coupled();
        else            tBar.control().solve_magnetic();
        EXPECT_EQ( tBar.loss(), tMark );
        EXPECT_TRUE( tBar.control().reset() );
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, ASumCountsAStepWithoutChange )
{
    const auto tRun = []( const std::vector< real > & aStates )
    {
        fem::StepHistory tHistory ;
        fem::TimeErrorSums tSums ;
        real tLast = BELFEM_QUIET_NAN ;
        for ( const real tState : aStates )
        {
            tHistory.push( 1.0 ) = Vector< real >( 1, tState );
            if ( ! tHistory.has_defect( 1 ) ) continue ;
            Vector< real > e, d( 1, tHistory.state( 0 )( 0 ) - tHistory.state( 1 )( 0 ) );
            tHistory.defect( 1, e );
            tLast = tSums.add_rate( fem::squared_norm( e, e ), fem::squared_norm( d, d ), 1.0 );
        }
        return std::make_pair( tLast, fem::TimeErrorSums::ratio( tSums.mError, tSums.mRate ) );
    };
    EXPECT_TRUE( std::isnan( tRun( { 0.0, 1.0, 2.0, 2.0 } ).first ) );
    EXPECT_NEAR( tRun( { 0.0, 1.0, 2.0, 2.0 } ).second, 0.5, 1e-15 );
    EXPECT_NEAR( tRun( { 0.0, 1.0, 2.0, 3.0 } ).second, 0.0, 1e-15 );
}

TEST( TimeError, AnInvalidNormIsLeftOutAndCounted )
{
    const Vector< real > x = { 1.0, 1.0 };
    EXPECT_EQ( fem::squared_norm( x, Vector< real >( { 1.0, -1.0 - 4e-15 } ) ), 0.0 );
    EXPECT_TRUE( std::isnan( fem::squared_norm( x, Vector< real >( { 1.0, -1.1 } ) ) ) );
    EXPECT_TRUE( std::isnan( fem::squared_norm( x, Vector< real >( { 1.0, BELFEM_QUIET_NAN } ) ) ) );

    fem::TimeErrorSums tSums ;
    EXPECT_NEAR( tSums.add_rate( 1.0, 4.0, 2.0 ), 0.5, 1e-15 );
    EXPECT_TRUE( std::isnan( tSums.add_rate( BELFEM_QUIET_NAN, 1.0, 1.0 ) ) );
    EXPECT_TRUE( std::isnan( tSums.add_rate( 1.0, BELFEM_QUIET_NAN, 1.0 ) ) );
    EXPECT_EQ( tSums.mNumSkipped, 2.0 );

    EXPECT_TRUE( std::isnan( tSums.add_rate( 1e308, 1.0, 0.1 ) ) );
    EXPECT_TRUE( std::isnan( tSums.add_rate( 1.0, 1e308, 0.1 ) ) );
    EXPECT_TRUE( std::isnan( tSums.add_current( 1e308, 1.0, 10.0 ) ) );
    EXPECT_TRUE( std::isnan( tSums.add_current( 1.0, BELFEM_QUIET_NAN, 1.0 ) ) );
    EXPECT_TRUE( std::isnan( fem::squared_norm( x, Vector< real >( { 1e308, -1.1e308 } ) ) ) );
    EXPECT_EQ( tSums.mNumSkipped, 6.0 );
    EXPECT_EQ( tSums.mError, 0.5 );
    EXPECT_EQ( tSums.mRate, 2.0 );
    EXPECT_EQ( tSums.mLag, 0.0 );
    EXPECT_EQ( tSums.mCurrent, 0.0 );
}

TEST( TimeError, APercentageHasAtMostFiveCharacters )
{
    EXPECT_NEAR( fem::TimeErrorSums::ratio( 1e300, 1e-100 ), 1e200, 1e187 );
    EXPECT_EQ( fem::TimeErrorSums::percent( BELFEM_QUIET_NAN ), "n/a" );
    EXPECT_EQ( fem::TimeErrorSums::percent( 0.012 ), "1.2" );
    EXPECT_EQ( fem::TimeErrorSums::percent( 9.9994 ), "999.9" );
    EXPECT_EQ( fem::TimeErrorSums::percent( 9.9996 ), ">999" );
}

//------------------------------------------------------------------------------

namespace
{
    // aCount and aTime are the number of earlier states and the time of the restart file; both are updated
    void
    check_steps( const std::string & aDeck, const uint aOrder, uint & aCount, real & aTime, const uint aNumSteps )
    {
        Bar tBar( aDeck, Drive::Voltage );
        EXPECT_NEAR( tBar.control().time(), aTime, 1e-12 * aTime );
        aCount = std::min( aCount, aOrder );
        uint tNumStates = aCount + 1 ;
        for ( uint k = 0; k < aNumSteps; ++k )
        {
            const real tBefore = comm_rank() == 0 ? tBar.control().time_error_sums().mRate : 0.0 ;
            tBar.step();
            aCount = std::min( aCount + 1, aOrder );
            ++tNumStates ;
            if ( comm_rank() != 0 ) continue ;
            EXPECT_EQ( tBar.order(), aCount ) << "step " << k ;
            EXPECT_NEAR( tBar.global( "U_1" ), tBar.imposed(), 1e-8 * std::abs( tBar.imposed() ) ) << "step " << k ;
            EXPECT_EQ( tBar.control().time_error_sums().mRate > tBefore, tNumStates > aCount + 1 ) << "step " << k ;
        }
        EXPECT_GT( tBar.control().time(), aTime );
        aTime = tBar.control().time();
        tBar.control().save_memdump( "memdump.hdf5" );
    }
}

TEST( TimeError, ARestartWithAnotherSchemeUsesTheStatesItHas )
{
    // BDF order and number of steps of each run
    typedef std::vector< std::array< uint, 2 > > Chain ;
    for ( const Chain & tChain : { Chain{ { 1, 5 }, { 2, 3 } }, Chain{ { 2, 5 }, { 3, 4 } }, Chain{ { 2, 5 }, { 4, 5 } },
                                   Chain{ { 3, 5 }, { 2, 3 } }, Chain{ { 4, 6 }, { 2, 3 }, { 4, 4 } },
                                   Chain{ { 1, 5 }, { 2, 1 }, { 3, 4 } }, Chain{ { 3, 1 }, { 3, 4 } }, Chain{ { 3, 2 }, { 3, 4 } } } )
    {
        ScratchDir tDir ;
        copy_bar();
        uint tCount = 0 ;
        real tTime  = 0.0 ;
        std::string tName ;
        for ( const auto & tRun : tChain )
        {
            tName += " bdf" + std::to_string( tRun[ 0 ] );
            SCOPED_TRACE( tName );
            const std::string tDeck = tDir.write( "input.conf",
                deck( Drive::Voltage, "bdf" + std::to_string( tRun[ 0 ] ), gTight, true ) );
            check_steps( tDeck, tRun[ 0 ], tCount, tTime, tRun[ 1 ] );
        }
    }
}

namespace
{
    enum class Edit { None, Short, Long, Unlisted };

    // removes a field from the list, but keeps its dataset
    void
    unlist( hid_t aFields, const std::string & aLabel )
    {
        Cell< std::string > tLabels, tNewLabels ;
        herr_t tStatus = 0 ;
        hdf5::load_strings_from_file( aFields, "labels", tLabels, tStatus );
        Cell< uchar > tTypes( tLabels.size(), 0 ), tNewTypes ;
        hdf5::load_array_from_file( aFields, "types", tTypes.data(), tTypes.size(), tStatus );
        for ( index_t k = 0; k < tLabels.size(); ++k )
        {
            if ( tLabels( k ) == aLabel ) continue ;
            tNewLabels.push( tLabels( k ) );
            tNewTypes.push( tTypes( k ) );
        }
        EXPECT_EQ( tNewLabels.size() + 1, tLabels.size() );
        EXPECT_GE( H5Ldelete( aFields, "labels", H5P_DEFAULT ), 0 );
        EXPECT_GE( H5Ldelete( aFields, "types", H5P_DEFAULT ), 0 );
        hdf5::save_strings_to_file( aFields, "labels", tNewLabels, tStatus );
        hdf5::save_array_to_file( aFields, "types", tNewTypes.data(), tNewTypes.size(), tStatus );
    }

    // collective; only the master edits the file
    template< typename F >
    void
    edit_group( const char * aGroup, F && aEdit )
    {
        if ( comm_rank() == 0 )
        {
            hid_t tFile  = H5Fopen( "memdump.hdf5", H5F_ACC_RDWR, H5P_DEFAULT );
            hid_t tGroup = H5Gopen2( tFile, aGroup, H5P_DEFAULT );
            aEdit( tGroup );
            H5Gclose( tGroup );
            H5Fclose( tFile );
        }
        comm_barrier();
    }

    void
    replace_vector( hid_t aGroup, const char * aLabel, const Vector< real > & aValues )
    {
        herr_t tStatus = 0 ;
        EXPECT_GE( H5Ldelete( aGroup, aLabel, H5P_DEFAULT ), 0 );
        hdf5::save_vector_to_file( aGroup, aLabel, aValues, tStatus );
    }
}

TEST( TimeError, OldAndDamagedRestartFilesUseTheStatesTheyHave )
{
    struct Case { uint mFirst ; uint mSecond ; Edit mEdit ; const char * mField ; uint mLevels ; };
    for ( const Case & tCase : { Case{ 2, 2, Edit::None, "", 2 }, Case{ 1, 2, Edit::None, "", 1 }, Case{ 2, 4, Edit::None, "", 2 },
                                 Case{ 2, 2, Edit::Short, "edge_h1", 1 }, Case{ 2, 2, Edit::Long, "edge_h1", 1 },
                                 Case{ 2, 2, Edit::Unlisted, "edge_h1", 1 }, Case{ 2, 2, Edit::Unlisted, "phi1", 1 },
                                 Case{ 2, 3, Edit::Unlisted, "phi1", 1 } } )
    {
        SCOPED_TRACE( ::testing::Message() << "bdf" << tCase.mFirst << " to bdf" << tCase.mSecond
            << ", edit " << static_cast< int >( tCase.mEdit ) << " of " << tCase.mField );
        ScratchDir tDir ;
        copy_bar();
        uint tCount = 0 ;
        real tTime  = 0.0 ;
        check_steps( tDir.write( "input.conf", deck( Drive::Voltage, "bdf" + std::to_string( tCase.mFirst ), gTight, true ) ),
                     tCase.mFirst, tCount, tTime, 6 );

        // older files count all steps and have no sums
        edit_group( "meta", []( hid_t aGroup )
        {
            herr_t tStatus = 0 ;
            EXPECT_GE( H5Ldelete( aGroup, "time_error_sums", H5P_DEFAULT ), 0 );
            EXPECT_GE( H5Ldelete( aGroup, "bdf_step_count", H5P_DEFAULT ), 0 );
            hdf5::save_scalar_to_file( aGroup, "bdf_step_count", ( index_t ) 6, tStatus );
        } );
        if ( tCase.mEdit == Edit::Unlisted )
        {
            edit_group( "fields", [ & ]( hid_t aGroup ) { unlist( aGroup, tCase.mField ); } );
        }
        else if ( tCase.mEdit != Edit::None )
        {
            edit_group( "fields", [ & ]( hid_t aGroup )
            {
                const index_t tLength = hdf5::get_array_size( aGroup, "edge_h" );
                replace_vector( aGroup, tCase.mField, Vector< real >( tCase.mEdit == Edit::Short ? 3 : tLength + 1, 1.0 ) );
            } );
        }
        tCount = tCase.mLevels ;
        check_steps( tDir.write( "input.conf", deck( Drive::Voltage, "bdf" + std::to_string( tCase.mSecond ), gTight, true ) ),
                     tCase.mSecond, tCount, tTime, 4 );
    }
}

TEST( TimeError, ACopyInTheOtherGroupIsEnough )
{
    // each group of a coupled restart file holds the fields of both equations
    for ( const std::array< const char *, 2 > & tCase : { std::array< const char *, 2 >{ "fields", "phi" }, { "fields", "phi0" },
                                                          { "fields2", "T" }, { "fields2", "T0" } } )
    {
        SCOPED_TRACE( std::string( tCase[ 0 ] ) + "/" + tCase[ 1 ] );
        ScratchDir tDir ;
        copy_bar();
        const std::string tDeck = tDir.write( "input.conf", deck( Drive::Voltage, "bdf2", gTight ) );
        {
            Bar tBar( tDeck, Drive::Voltage, Heat::Segregated );
            for ( uint k = 0; k < 3; ++k ) tBar.step();
            tBar.control().save_memdump( "memdump.hdf5" );
        }
        edit_group( tCase[ 0 ], [ & ]( hid_t aGroup ) { unlist( aGroup, tCase[ 1 ] ); } );
        Bar tBar( tDeck, Drive::Voltage, Heat::Segregated );
        tBar.step();
        EXPECT_EQ( tBar.thermal_order(), 2u );
        if ( comm_rank() == 0 )
        {
            EXPECT_EQ( tBar.order(), 2u );
            EXPECT_NEAR( tBar.global( "U_1" ), tBar.imposed(), 1e-6 * std::abs( tBar.imposed() ) );
        }
    }
}

TEST( TimeError, SkippedValuesSurviveARestart )
{
    ScratchDir tDir ;
    copy_bar();
    std::string tText = deck( Drive::Current, "bdf1", gTight, true );
    tText.replace( tText.find( "simulation time : 1 s" ), 21, "simulation time : 2 ms" );
    const std::string tDeck = tDir.write( "input.conf", tText );
    {
        Bar tBar( tDeck, Drive::Current );
        for ( uint k = 0; k < 2; ++k ) tBar.step();
        tBar.control().save_memdump( "memdump.hdf5" );
    }
    edit_group( "meta", []( hid_t aGroup ) { replace_vector( aGroup, "time_error_sums", { 1.0, 1.0, 0.0, 0.0, 2.0 } ); } );
    Bar tBar( tDeck, Drive::Current );
    ::testing::internal::CaptureStdout();
    while ( tBar.control().time() < tBar.control().simulation_time() ) tBar.step();
    const std::string tOutput = ::testing::internal::GetCapturedStdout();
    tBar.control().save_memdump( "memdump.hdf5" );
    if ( comm_rank() == 0 )
    {
        EXPECT_NE( tOutput.find( "2 invalid values are left out" ), std::string::npos );
    }
    edit_group( "meta", []( hid_t aGroup )
    {
        herr_t tStatus = 0 ;
        Vector< real > tSums ;
        hdf5::load_vector_from_file( aGroup, "time_error_sums", tSums, tStatus );
        ASSERT_EQ( tSums.length(), 5u );
        EXPECT_EQ( tSums( 4 ), 2.0 );
    } );
}

TEST( TimeError, TheThermalOrderClimbsAfterARestart )
{
    ScratchDir tDir ;
    copy_bar();
    uint tExpected = 0 ;
    for ( const uint tOrder : { 1, 3, 2 } )
    {
        SCOPED_TRACE( tOrder );
        Bar tBar( tDir.write( "input.conf", deck( Drive::Current, "bdf" + std::to_string( tOrder ), gTight ) ),
                  Drive::Current, Heat::Segregated );
        tExpected = std::min( tExpected, tOrder );
        for ( uint k = 0; k < 4; ++k )
        {
            tBar.step();
            tExpected = std::min( tExpected + 1, tOrder );
            EXPECT_EQ( tBar.thermal_order(), tExpected ) << "step " << k ;
        }
        tBar.control().save_memdump( "memdump.hdf5" );
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, TheEstimateLeavesTheLossAlone )
{
    for ( const Heat tHeat : { Heat::None, Heat::Segregated } )
    {
        SCOPED_TRACE( tHeat == Heat::None ? "magnetic" : "with heat" );
        ScratchDir tDir ;
        copy_bar();
        Bar tBar( tDir.write( "input.conf", deck( Drive::Current, "bdf1", gTight, tHeat == Heat::None ) ), Drive::Current, tHeat );
        for ( uint k = 0; k < 4; ++k ) tBar.step();

        do tBar.attempt(); while ( tBar.control().reset() );
        tBar.loss() = -7.0 ;
        tBar.control().finalize( false );
        EXPECT_EQ( tBar.loss(), -7.0 );
        if ( comm_rank() == 0 )
        {
            EXPECT_GT( tBar.control().time_error(), 0.0 );
            if ( tHeat != Heat::None )
            {
                EXPECT_GT( max( tBar.thermal().mesh()->field_data( "T" ) ), gTbulk );
            }
        }

        for ( uint k = 0; k < 2; ++k )
        {
            tBar.loss() = -7.0 ;
            tBar.control().save_IV( "" );
            const real tSaved = tBar.loss();
            tBar.loss() = 0.0 ;
            tBar.dofs().compute_full_matrices( false );
            Vector< real > tLosses( comm_size(), 0.0 );
            if ( comm_rank() == 0 )
            {
                if ( comm_size() > 1 ) collect( tLosses, tBar.loss() );
                else                   tLosses( 0 ) = tBar.loss();
                EXPECT_GT( tSaved, 0.0 );
                EXPECT_NEAR( tSaved, sum( tLosses ), 1e-12 * tSaved );
            }
            else
            {
                EXPECT_NEAR( tSaved, tBar.loss(), 1e-12 * tSaved );
                send( tBar.loss() );
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, ARankWithoutElementsKnowsTheOrder )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", deck( Drive::Current, "bdf3", gTight, true ) ), Drive::Current );
    tBar.step();
    do tBar.attempt(); while ( tBar.control().reset() );
    if ( comm_rank() + 1 == comm_size() )
    {
        fem::BdfCoefficientProbe( tBar.equation() ).pose_unassembled( 1 );
    }
    tBar.control().finalize( false );
    if ( comm_rank() == 0 )
    {
        EXPECT_TRUE( std::isnan( tBar.control().time_error() ) );
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, AStepWithoutASolveKeepsItsCurrent )
{
    ScratchDir tDir ;
    copy_bar();
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Current, "bdf1",
        "        tolerance : 0.5 ;\n        energy tolerance : 0 ;\n        min iterations : 0 ;\n", true,
        "        adapt timestep : false ;\n" ) );
    std::vector< real > tVoltages ;
    for ( const bool tRestart : { false, true } )
    {
        SCOPED_TRACE( tRestart ? "restart" : "first run" );
        uint tNumUnsolved = 0 ;
        Bar tBar( tDeck, Drive::Current );
        for ( uint k = tRestart ? 12 : 0; k < 16; ++k )
        {
            Vector< real > tState, tFields ;
            tBar.attempt();
            uint tReset = tBar.control().reset(), tAnyReset = 0 ;
            allreduce( &tReset, &tAnyReset, 1 );
            ASSERT_EQ( tAnyReset, 0u );
            if ( comm_rank() == 0 )
            {
                tBar.dofs().full_lhs( tState );
                tBar.dofs().full_lhs_from_fields( tFields );
                real tLargest = 0.0 ;
                for ( index_t i = 0; i < tState.length(); ++i )
                {
                    tLargest = std::max( tLargest, std::abs( tState( i ) - tFields( i ) ) );
                }
                EXPECT_EQ( tLargest, 0.0 ) << "step " << k ;
                if ( tBar.control().iteration() == 0 ) ++tNumUnsolved ;
            }
            tBar.control().finalize( true );
            tBar.control().save_IV( "" );
            if ( comm_rank() == 0 )
            {
                if ( tRestart ) EXPECT_NEAR( tBar.global( "U_1" ), tVoltages[ k ], 1e-9 * std::abs( tVoltages[ k ] ) ) << "step " << k ;
                else            tVoltages.push_back( tBar.global( "U_1" ) );
            }
            if ( ! tRestart && k == 11 ) tBar.control().save_memdump( "memdump.hdf5" );
        }
        if ( comm_rank() == 0 )
        {
            EXPECT_GT( tNumUnsolved, 0u );
        }
    }
}

TEST( TimeError, TheHeatingSeesTheImposedCurrentWithoutASolve )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", deck( Drive::Current, "bdf1",
        "        tolerance : 0.5 ;\n        energy tolerance : 0 ;\n        min iterations : 0 ;\n", false,
        "        adapt timestep : false ;\n" ) ), Drive::Current, Heat::Segregated );
    uint tNumUnsolved = 0 ;
    for ( uint k = 0; k < 12; ++k )
    {
        tBar.start();
        tBar.control().solve_magnetic();
        if ( comm_rank() == 0 )
        {
            Vector< real > tState, tFields ;
            tBar.dofs().full_lhs( tState );
            tBar.dofs().full_lhs_from_fields( tFields );
            for ( index_t i = 0; i < tState.length(); ++i ) EXPECT_EQ( tState( i ), tFields( i ) ) << "step " << k ;
            if ( tBar.control().iteration() == 0 ) ++tNumUnsolved ;
        }
        tBar.heat();
        tBar.control().finalize( false );
    }
    if ( comm_rank() == 0 )
    {
        EXPECT_GT( tNumUnsolved, 0u );
    }
}

TEST( TimeError, AFixedTemperatureReachesAllRanksWithoutASolve )
{
    for ( const Heat tHeat : { Heat::Segregated, Heat::Coupled } )
    {
        SCOPED_TRACE( tHeat == Heat::Coupled ? "coupled" : "segregated" );
        ScratchDir tDir ;
        copy_bar();
        if ( comm_rank() == 0 )
        {
            // nodes inside the bar become named points
            std::ifstream tIn( "bar.msh" );
            std::string tMesh( ( std::istreambuf_iterator< char >( tIn ) ), std::istreambuf_iterator< char >() );
            tIn.close();
            tMesh.replace( tMesh.find( "$Elements\n426" ), 13, "$Elements\n430" );
            tMesh.insert( tMesh.find( "$EndElements" ), "427 15 2 1 1 45\n428 15 2 2 2 46\n429 15 2 3 3 47\n430 15 2 4 4 48\n" );
            std::ofstream( "bar.msh" ) << tMesh ;
        }
        comm_barrier();
        std::string tText = deck( Drive::Current, "bdf1", gTight );
        tText.insert( tText.find( "    timestep\n" ), "    nonlinear thermal\n    {\n        algorithm : Newton ;\n"
            "        tolerance : 1e9 ;\n        min iterations : 0 ;\n    }\n" );
        const std::string tKey = "boundary conditions\n{\n" ;
        tText.insert( tText.find( tKey ) + tKey.size(), "    thermal\n    {\n        gauge\n        {\n"
            "            nodes : 1, 2, 3, 4 ;\n            type : constant ;\n            amplitude : 90 K ;\n        }\n    }\n    maxwell\n    {\n" );
        tText += "}\n" ;
        Bar tBar( tDir.write( "input.conf", tText ), Drive::Current, tHeat );
        tBar.attempt();
        EXPECT_FALSE( tBar.control().reset() );

        fem::DofManager & tDofs = *tBar.thermal().dofmgr();
        Vector< real > tFields ;
        tDofs.full_lhs_from_fields( tFields );
        uint tNumFixed = 0, tMostFixed = 0 ;
        for ( index_t i = 0; i < tFields.length(); ++i )
        {
            if ( tDofs.dofs()( i )->is_fixed() )
            {
                EXPECT_EQ( tFields( i ), 90.0 );
                if ( comm_rank() > 0 || comm_size() == 1 ) ++tNumFixed ;
            }
            else
            {
                EXPECT_EQ( tFields( i ), gTbulk );
            }
        }
        allreduce( &tNumFixed, &tMostFixed, 1 );
        EXPECT_GT( tMostFixed, 0u );
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, TheFooterShowsMissingAndLargeValues )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", "* a current source with an inductor beside the bar\nIs live 0 SIN(0 100 25)\nL1 live 0 10u\n.end\n" );
    for ( const bool tOn : { true, false } )
    {
        SCOPED_TRACE( tOn ? "on" : "off" );
        std::string tText = deck( Drive::Circuit, "bdf1", gTight, true, tOn ? "" : "        time error tolerance : 0 ;\n" );
        tText.replace( tText.find( "simulation time : 1 s" ), 21, "simulation time : 2 ms" );
        Bar tBar( tDir.write( "input.conf", tText ), Drive::Circuit );
        const uint tLevel = gLog.info_level();
        gLog.set_info_level( InfoLevel::Default );
        ::testing::internal::CaptureStdout();
        while ( tBar.control().time() < tBar.control().simulation_time() ) tBar.step();
        const std::string tOutput = ::testing::internal::GetCapturedStdout();
        gLog.set_info_level( tLevel );
        if ( comm_rank() == 0 )
        {
            EXPECT_EQ( tOutput.find( "Circuit current lag, step / run" ) != std::string::npos, tOn );
            EXPECT_EQ( tOutput.find( "the circuit was solved with terminal currents" ) != std::string::npos, tOn );
            EXPECT_EQ( std::isnan( tBar.control().circuit_lag() ), ! tOn );
            EXPECT_EQ( tOutput.find( "Circuit current lag, step / run : 100.0 / 100.0 %" ) != std::string::npos, tOn );
            EXPECT_NE( tBar.terminal_current(), 0.0 );
        }
    }
}

TEST( TimeError, AnUndefinedValueIsShown )
{
    ScratchDir tDir ;
    copy_bar();
    tDir.write( "drive.cir", "* a current source beside a resistor\nIs live 0 SIN(0 100 25)\nR1 live 0 1m\n.end\n" );
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Circuit, "bdf1", gTight ) );

    // a terminal current of zero gives the change no reference; a tiny one after a step gives a large ratio
    struct Case { uint mNumSteps ; real mCurrent ; const char * mRow ; };
    for ( const Case & tCase : { Case{ 0, 0.0, "Circuit current lag, step / run :   n/a /   n/a %" },
                                 Case{ 1, 1e-9, "Circuit current lag, step / run :  >999 / " } } )
    {
        SCOPED_TRACE( tCase.mRow );
        Bar tBar( tDeck, Drive::Circuit );
        for ( uint k = 0; k < tCase.mNumSteps; ++k ) tBar.step();
        tBar.attempt();
        if ( comm_rank() == 0 ) tBar.dofs().abstract_dofs()( 0 )->value() = tCase.mCurrent ;
        const uint tLevel = gLog.info_level();
        gLog.set_info_level( InfoLevel::Default );
        ::testing::internal::CaptureStdout();
        tBar.control().finalize( false );
        const std::string tOutput = ::testing::internal::GetCapturedStdout();
        gLog.set_info_level( tLevel );
        if ( comm_rank() == 0 )
        {
            EXPECT_NE( tOutput.find( tCase.mRow ), std::string::npos );
        }
    }
}

TEST( TimeError, WrongInputIsRefused )
{
    // in release, the MPI program aborts on a refused input
    if ( comm_size() > 1 ) GTEST_SKIP();

    ScratchDir tDir ;
    copy_bar();
    const std::string tNegative = tDir.write( "input.conf", deck( Drive::Current, "bdf1", gTight, true, "        time error tolerance : -0.1 ;\n" ) );
    EXPECT_NE( refusal( [ & ]() { Bar tBar( tNegative, Drive::Current ); } ).find( "time error tolerance must not be negative" ), std::string::npos );

    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Current, "bdf2", gTight, true ) );
    const auto tSave = [ & ]()
    {
        std::filesystem::remove( "memdump.hdf5" );
        Bar tBar( tDeck, Drive::Current );
        for ( uint k = 0; k < 3; ++k ) tBar.step();
        tBar.control().save_memdump( "memdump.hdf5" );
    };
    const auto tLoad = [ & ]() { return refusal( [ & ]() { Bar tBar( tDeck, Drive::Current ); } ); };

    tSave();
    EXPECT_EQ( tLoad(), "" );
    edit_group( "meta", []( hid_t aGroup ) { replace_vector( aGroup, "time_error_sums", { 1.0, 1.0, 0.0, 0.0, -1.0 } ); } );
    EXPECT_NE( tLoad().find( "corrupt time_error_sums" ), std::string::npos );

    tSave();
    edit_group( "meta", []( hid_t aGroup )
    {
        const hsize_t tShape[ 2 ] = { 1, 5 };
        const real tValues[ 5 ] = { 1.0, 1.0, 0.0, 0.0, 0.0 };
        EXPECT_GE( H5Ldelete( aGroup, "time_error_sums", H5P_DEFAULT ), 0 );
        const hid_t tSpace = H5Screate_simple( 2, tShape, nullptr );
        const hid_t tSet   = H5Dcreate2( aGroup, "time_error_sums", H5T_NATIVE_DOUBLE, tSpace, H5P_DEFAULT, H5P_DEFAULT, H5P_DEFAULT );
        EXPECT_GE( H5Dwrite( tSet, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, tValues ), 0 );
        H5Dclose( tSet );
        H5Sclose( tSpace );
    } );
    EXPECT_NE( tLoad().find( "corrupt time_error_sums" ), std::string::npos );

    tSave();
    edit_group( "fields", []( hid_t aGroup ) { unlist( aGroup, "phi" ); } );
    EXPECT_NE( tLoad().find( "lacks a field of the solution" ), std::string::npos );

    tSave();
    edit_group( "fields", []( hid_t aGroup ) { unlist( aGroup, "phi0" ); } );
    EXPECT_NE( tLoad().find( "holds no earlier state" ), std::string::npos );
}

//------------------------------------------------------------------------------

TEST( TimeError, TheVoltageOfAKnownCurrentIsRIPlusLdI )
{
    // the skin depth of copper at 300 K is about 13 mm, the bar is 2 mm wide
    const real tT = 300.0 ;
    MaterialFactory tMaterials ;
    std::unique_ptr< Material > tCopper( tMaterials.create_material( "copper", 50.0, false ) );
    const real tR = tCopper->rho( tT ) / 4e-6 ;

    real tL = 0.0 ;
    {
        ScratchDir tDir ;
        copy_bar();
        Bar tBar( tDir.write( "input.conf", deck( Drive::Voltage, "bdf1", gTight ) ), Drive::Voltage, Heat::None, tT );
        // for a uniform current, the integral of U - R*I over time is L*I
        real tFlux = 0.0, tBefore = 0.0 ;
        for ( uint k = 0; k < 8; ++k )
        {
            tBar.step();
            if ( comm_rank() != 0 ) continue ;
            const real tTime = tBar.control().time();
            tFlux += ( tTime - tBefore ) * ( tBar.imposed() - tR * tBar.terminal_current() );
            tBefore = tTime ;
        }
        if ( comm_rank() == 0 ) tL = tFlux / tBar.terminal_current();
    }

    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", deck( Drive::Current, "bdf3", gTight ) ), Drive::Current, Heat::None, tT );
    const real tOmega = 2.0 * constant::pi / 40e-3 ;
    for ( uint k = 0; k < 30; ++k )
    {
        tBar.step();
        if ( comm_rank() != 0 || k < 4 ) continue ;
        const real tI  = 30.0 * std::sin( tOmega * tBar.control().time() );
        const real tdI = 30.0 * tOmega * std::cos( tOmega * tBar.control().time() );
        EXPECT_NEAR( tBar.global( "I_1" ), tI, 1e-9 );
        EXPECT_NEAR( tBar.global( "U_1" ), tR * tI + tL * tdI, 0.01 * tL * 30.0 * tOmega ) << "step " << k ;
    }
}
