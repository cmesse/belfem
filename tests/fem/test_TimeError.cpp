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
#include "support/bar_in_air.hpp"
#include "support/bdf_probe.hpp"
#include "support/periodic_tape.hpp"
#include "support/steady_current.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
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
    EXPECT_TRUE( std::isnan( fem::squared_norm( x, Vector< real >( { 1e308, -1.1e308 } ) ) ) );
    EXPECT_EQ( tSums.mNumSkipped, 4.0 );
    EXPECT_EQ( tSums.mError, 0.5 );
    EXPECT_EQ( tSums.mRate, 2.0 );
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
            EXPECT_EQ( tBar.equation().ramp_order(), aCount ) << "step " << k ;
            EXPECT_LE( tBar.order(), aCount ) << "step " << k ;
            EXPECT_NEAR( tBar.global( "U_1" ), tBar.imposed(), 1e-8 * std::abs( tBar.imposed() ) ) << "step " << k ;
            EXPECT_EQ( tBar.control().time_error_sums().mRate > tBefore, tNumStates > tBar.order() + 1 ) << "step " << k ;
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

TEST( TimeError, EveryRankLowersTheOrderOfALongerStep )
{
    ScratchDir tDir ;
    copy_bar();
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Current, "bdf5", gTight ) );

    // the steps grow by 1.5, 1.4, 1.2 and then 1.1
    for ( const std::vector< uint > & tRun : { std::vector< uint >{ 1, 2, 2, 2, 3 }, std::vector< uint >{ 4, 4, 5 } } )
    {
        Bar tBar( tDeck, Drive::Current, Heat::Segregated );
        for ( const uint tExpected : tRun )
        {
            ::testing::internal::CaptureStdout();
            tBar.step();
            const std::string tOutput = ::testing::internal::GetCapturedStdout();
            SCOPED_TRACE( tBar.control().time() );
            if ( comm_rank() == 0 )
            {
                EXPECT_NE( tOutput.find( "BDF" + std::to_string( tExpected ) ), std::string::npos );
            }
            EXPECT_EQ( tBar.equation().order_pending(), tExpected );
            fem::IWG_Timestep & tHeat = *static_cast< fem::IWG_Timestep * >( tBar.thermal().dofmgr()->iwg() );
            EXPECT_EQ( tHeat.order_pending(), tExpected );
            fem::BdfCoefficientProbe( tHeat ).pose_unassembled( 9 );
            EXPECT_EQ( tHeat.order_pending(), tExpected );
        }
        tBar.control().save_memdump( "memdump.hdf5" );
    }
}

TEST( TimeError, AVeryShortStepReachesTheThermalEquation )
{
    ScratchDir tDir ;
    copy_bar();
    std::string tText = deck( Drive::Current, "bdf2", gTight, false, "        minimum timestep : 1e-10 ms ;\n" );
    const std::string tKey = "initial timestep : 0.25 ms" ;
    tText.replace( tText.find( tKey ), tKey.size(), "initial timestep : 5e-10 ms" );
    const std::string tDeck = tDir.write( "input.conf", tText );
    for ( uint tRun = 0; tRun < 2; ++tRun )
    {
        Bar tBar( tDeck, Drive::Current, Heat::Segregated );
        tBar.step();
        EXPECT_LT( tBar.delta_time(), 1e-12 );
        EXPECT_EQ( tBar.control().time_thermal(), tBar.control().time() );
        fem::IWG_Timestep & tHeat = *static_cast< fem::IWG_Timestep * >( tBar.thermal().dofmgr()->iwg() );
        EXPECT_EQ( fem::BdfCoefficientProbe( tHeat ).step_count(), tRun + 1 );
        tBar.control().save_memdump( "memdump.hdf5" );
    }
}

TEST( TimeError, ThermalSubstepsHaveTheirOwnOrder )
{
    ScratchDir tDir ;
    copy_bar();
    std::string tText = deck( Drive::Current, "bdf5", gTight );
    const std::string tKey = "    timestep\n" ;
    tText.insert( tText.find( tKey ), "    nonlinear thermal\n    {\n        coupling : segregated ;\n        coupling factor : 4 ;\n    }\n" );
    Bar tBar( tDir.write( "input.conf", tText ), Drive::Current, Heat::Segregated );

    // four substeps for two steps, then two and one; the substep grows by 2.2 twice
    const uint tThermal[ 8 ]  = { 4, 5, 2, 1, 2, 3, 4, 5 };
    const uint tMagnetic[ 8 ] = { 1, 2, 3, 4, 5, 5, 5, 5 };
    real tLast = 0.0 ;
    for ( uint k = 0; k < 8; ++k )
    {
        SCOPED_TRACE( k );
        tBar.step();
        EXPECT_EQ( static_cast< fem::IWG_Timestep * >( tBar.thermal().dofmgr()->iwg() )->order_pending(), tThermal[ k ] );
        EXPECT_EQ( tBar.equation().order_pending(), tMagnetic[ k ] );
        if ( k > 0 )
        {
            EXPECT_NEAR( tBar.delta_time() / tLast, 1.1, 1e-3 );
        }
        tLast = tBar.delta_time();
    }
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

TEST( TimeError, TheLossIsSummedOverAcceptedStepsAndRestarts )
{
    const std::string tNoEstimate = "        time error tolerance : 0 ;\n" ;
    for ( const auto & [ tKeys, tHeat ] : { std::pair< std::string, Heat >{ "", Heat::None }, { tNoEstimate, Heat::None },
                                            { tNoEstimate, Heat::Segregated } } )
    {
        SCOPED_TRACE( ::testing::Message() << tKeys << ( tHeat == Heat::None ? "" : "with heat" ) );
        ScratchDir tDir ;
        copy_bar();
        std::string tText = deck( Drive::Voltage, "bdf3", gTight + ( tHeat == Heat::None ? "        max iterations : 9 ;\n" : "" ), tHeat == Heat::None, tKeys );
        if ( tHeat != Heat::None )
        {
            // the thermal substep must change the resistivity
            tText.replace( tText.find( "amplitude : 1 mV" ), 16, "amplitude : 1 V" );
        }
        const std::string tDeck = tDir.write( "input.conf", tText );
        real tExpected = 0.0 ;
        real tLast = 0.0 ;
        uint tRejected = 0 ;
        for ( const uint tNumSteps : { 12, 4 } )
        {
            Bar tBar( tDeck, Drive::Voltage, tHeat );
            for ( uint k = 0; k < tNumSteps; ++k )
            {
                for ( tBar.attempt(); tBar.control().reset(); tBar.attempt() ) ++tRejected ;
                tBar.control().finalize( true );
                const real tSum = tBar.global( "Q" );
                tBar.control().save_IV( "" );
                const real tLoss = tBar.loss();
                tExpected += tBar.delta_time() * ( tBar.order() == 1 ? tLoss : 0.5 * ( tLast + tLoss ) );
                tLast = tLoss ;
                if ( comm_rank() == 0 )
                {
                    EXPECT_GT( tSum, 0.0 );
                    EXPECT_NEAR( tSum, tExpected, 1e-5 * tExpected ) << "step " << k << " of " << tNumSteps ;
                }
            }
            tBar.control().save_memdump( "memdump.hdf5" );
        }
        if ( tHeat == Heat::None )
        {
            EXPECT_GT( tRejected, 0u );
        }
    }
}

TEST( TimeError, ARestartFileWithoutTheSumOfTheLossStartsAtZero )
{
    ScratchDir tDir ;
    copy_bar();
    const std::string tDeck = tDir.write( "input.conf", deck( Drive::Voltage, "bdf1", gTight, true ) );
    {
        Bar tBar( tDeck, Drive::Voltage );
        for ( uint k = 0; k < 3; ++k ) tBar.step();
        tBar.control().save_IV( "" );
        tBar.control().save_memdump( "memdump.hdf5" );
    }
    // a file without Q, in which its number belongs to another global
    edit_group( "globals", []( hid_t aGroup )
    {
        herr_t tStatus = 0 ;
        Cell< std::string > tLabels ;
        hdf5::load_strings_from_file( aGroup, "labels", tLabels, tStatus );
        uint tCount = 0 ;
        for ( std::string & tLabel : tLabels )
        {
            if ( tLabel == "Q" ) { tLabel = "older" ; ++tCount ; }
        }
        EXPECT_EQ( tCount, 1u );
        EXPECT_GE( H5Ldelete( aGroup, "labels", H5P_DEFAULT ), 0 );
        hdf5::save_strings_to_file( aGroup, "labels", tLabels, tStatus );
    } );
    Bar tBar( tDeck, Drive::Voltage );
    const real tOlder = comm_rank() == 0 ? tBar.global( "older" ) : 0.0 ;
    tBar.step();
    tBar.control().save_IV( "" );
    if ( comm_rank() == 0 )
    {
        EXPECT_NEAR( tBar.global( "Q" ), tBar.delta_time() * tBar.loss(), 1e-5 * tBar.global( "Q" ) );
        EXPECT_EQ( tBar.global( "older" ), tOlder );
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, TheNamesOfTheLossAreReserved )
{
    // in release, the MPI program aborts on a refused input
    if ( comm_size() > 1 ) GTEST_SKIP();

    for ( const std::string tLabel : { "Z1", "Q", "dotQ" } )
    {
        SCOPED_TRACE( tLabel );
        ScratchDir tDir ;
        copy_bar();
        std::string tText = deck( Drive::Circuit, "bdf1", gTight );
        auto tReplace = [ &tText ]( const std::string & aOld, const std::string & aNew )
        {
            const size_t tPos = tText.find( aOld );
            ASSERT_NE( tPos, std::string::npos ) << aOld ;
            tText.replace( tPos, aOld.size(), aNew );
        };
        tReplace( "file : drive.cir ;\n    topology\n    {\n",
                  "number of nodes : 2 ;\n    topology\n    {\n"
                  "        resistor\n        {\n            label : R1 ;\n            node + : 1 ;\n"
                  "            node - : 0 ;\n            value : 1 Ohm ;\n        }\n" );
        tReplace( "node + : live", "node + : 1" );
        tReplace( "label : Z1", "label : " + tLabel );
        const std::string tDeck = tDir.write( "input.conf", tText );
        if ( tLabel == "Z1" ) EXPECT_NO_THROW( Bar( tDeck, Drive::Circuit ) );
        else                  EXPECT_ANY_THROW( Bar( tDeck, Drive::Circuit ) );
    }
}

//------------------------------------------------------------------------------

TEST( TimeError, ACornerLowersTheOrderOfBothFields )
{
    for ( const Heat tHeat : { Heat::Coupled, Heat::Segregated } )
    {
        SCOPED_TRACE( tHeat == Heat::Coupled ? "coupled" : "segregated" );
        ScratchDir tDir ;
        copy_bar();
        std::string tText = deck( Drive::Current, "bdf3", gTight, false, "        adapt timestep : false ;\n" );
        const std::string tSine = "sine ;\n        period : 40 ms ;" ;
        ASSERT_NE( tText.find( tSine ), std::string::npos );
        tText.replace( tText.find( tSine ), tSine.size(), "ramp ;\n        period : 1.5 ms ;\n        offset : 0 ms ;" );
        Bar tBar( tDir.write( "input.conf", tText ), Drive::Current, tHeat );

        // steps of 0.25 ms, the ramp ends with the sixth
        for ( const uint tOrder : { 1, 2, 3, 3, 3, 3, 1, 2, 3, 3 } )
        {
            tBar.step();
            EXPECT_EQ( tBar.order(), tOrder );
            EXPECT_EQ( tBar.thermal_order(), tOrder );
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

TEST( TimeError, TheFooterShowsTheErrorOfTheRate )
{
    // without a source the rate is zero, and the ratio has no reference
    struct Case { const char * mAmplitude ; const char * mLimit ; const char * mRow ; };
    const std::string tLabel = "Time error of rate, step / run" ;
    for ( const Case & tCase : { Case{ "0", "", "  :   n/a /   n/a %" }, Case{ "100", "", "  : " },
                                 Case{ "100", "        time error tolerance : 0 ;\n", nullptr } } )
    {
        SCOPED_TRACE( ::testing::Message() << tCase.mAmplitude << " A" << tCase.mLimit );
        ScratchDir tDir ;
        copy_bar();
        tDir.write( "drive.cir", std::string( "* a current source beside a resistor\nIs live 0 SIN(0 " )
            + tCase.mAmplitude + " 25)\nR1 live 0 1m\n.end\n" );
        Bar tBar( tDir.write( "input.conf", deck( Drive::Circuit, "bdf1", gTight, false, tCase.mLimit ) ), Drive::Circuit );
        const uint tLevel = gLog.info_level();
        gLog.set_info_level( InfoLevel::Default );
        ::testing::internal::CaptureStdout();
        for ( uint k = 0; k < 4; ++k ) tBar.step();
        const std::string tOutput = ::testing::internal::GetCapturedStdout();
        gLog.set_info_level( tLevel );
        if ( comm_rank() == 0 )
        {
            EXPECT_EQ( tOutput.find( tCase.mRow == nullptr ? tLabel : tLabel + tCase.mRow ) != std::string::npos,
                       tCase.mRow != nullptr );
            EXPECT_EQ( tOutput.find( "Circuit current lag" ), std::string::npos );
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

//------------------------------------------------------------------------------

TEST( TimeError, TheRateOfAPiecewiseLinearCurrentIsExactAfterEachCorner )
{
    // steps of 0.25 ms; corners between two steps, on a step and at the start of the triangle's flanks
    const std::pair< const char *, const char * > tShapes[ 3 ] = {
        { "ramp ;\n        period : 2.6 ms ;\n        offset : 0.6 ms ;", "0.6 3.2" },
        { "ramp ;\n        period : 2.5 ms ;\n        offset : 0.5 ms ;", "0.5 3.0" },
        { "triangle ;\n        period : 6 ms ;", "1.5 4.5" } };

    for ( const char * tScheme : schemes() )
    {
        const uint tFull = tScheme[ 3 ] - '0' ;
        for ( const auto & [ tShape, tCorners ] : tShapes )
        {
            SCOPED_TRACE( std::string( tScheme ) + " " + tShape );
            ScratchDir tDir ;
            copy_bar();
            std::string tText = deck( Drive::Current, tScheme, gTight, false, "        adapt timestep : false ;\n" );
            const std::string tSine = "sine ;\n        period : 40 ms ;" ;
            ASSERT_NE( tText.find( tSine ), std::string::npos );
            tText.replace( tText.find( tSine ), tSine.size(), tShape );
            Bar tBar( tDir.write( "input.conf", tText ), Drive::Current );

            const real tFirst  = 1e-3 * std::stod( tCorners );
            const real tSecond = 1e-3 * std::stod( std::string( tCorners ).substr( 4 ) );
            const real h = 0.25e-3 ;
            Cell< real > tCurrent = { 0.0 };
            uint tClean = 0 ;
            uint tNumAtCorner = 0 ;
            for ( uint k = 0; k < 20; ++k )
            {
                tBar.step();
                tCurrent.push( tBar.imposed() );

                const uint p = tBar.order();
                for ( const real tC : { tFirst, tSecond } )
                {
                    if ( k >= p && tC > ( k - p ) * h + 1e-9 && tC < ( k + 1 ) * h - 1e-9 )
                    {
                        ++tNumAtCorner ;
                        break ;
                    }
                }
                EXPECT_EQ( tBar.control().time_error_sums().mNumAtCorner, tNumAtCorner ) << "step " << k ;
                const real tStart = k * h ;
                const real tCorner = tStart > tSecond - 1e-9 ? tSecond : tStart > tFirst - 1e-9 ? tFirst : 0.0 ;
                const uint tSteps  = ( uint ) std::floor( ( tStart - tCorner ) / h + 1e-6 );
                EXPECT_EQ( tBar.order(), std::min( tSteps + 1, tFull ) ) << "step " << k ;

                const bool tHasCorner = ( tStart < tFirst - 1e-9 && tStart + h > tFirst + 1e-9 )
                                     || ( tStart < tSecond - 1e-9 && tStart + h > tSecond + 1e-9 );
                if ( tHasCorner ) continue ;
                Vector< real > tWeights ;
                tBar.equation().rate_weights( tWeights );
                real tRate = 0.0 ;
                for ( uint j = 0; j < tWeights.length(); ++j )
                {
                    tRate += tWeights( j ) * tCurrent( tCurrent.size() - 1 - j );
                }
                EXPECT_NEAR( tRate, tCurrent( k + 1 ) - tCurrent( k ), 1e-10 ) << "step " << k ;
                ++tClean ;
            }
            EXPECT_GE( tClean, 18u );
            EXPECT_GT( tNumAtCorner, 0u );

            tBar.control().save_memdump( "memdump.hdf5" );
            Bar tNext( tDir.write( "input.conf", tText ), Drive::Current );
            if ( comm_rank() == 0 )
            {
                EXPECT_EQ( tNext.control().time_error_sums().mNumAtCorner, tNumAtCorner );
            }
        }
    }
}
