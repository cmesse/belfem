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

/*
 * The tabulated critical-current functions and the tables they accept. Tables store log10 jc and
 * log10 n over T, log10( B / T ) from -2 and theta = 0 .. pi; below Bmin = 10 mT n continues from
 * the table, REBCO jc towards the measured self-field level, bscco jc keeps the clamp.
 * The file compiles to nothing without HDF5.
 */

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <functional>
#include <memory>
#include <string>
#include <unistd.h>

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "constants.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"
#include "cl_Cell.hpp"
#include "cl_Mesh.hpp"
#include "cl_HDF5.hpp"
#include "cl_Database.hpp"
#include "cl_JcFunction_Database.hpp"
#include "cl_MaterialFactory.hpp"

#ifdef BELFEM_HDF5

using belfem::real ;
using belfem::index_t ;
using belfem::material::JcFunction ;

namespace
{
    const real gPi = belfem::constant::pi ;

    // Bmin of every shipped table: 10^-2 T
    const real gBmin = 1e-2 ;

    struct ShippedTable
    {
        const char * mFile ;
        real mTmin ;
        real mTmax ;
    };

    // the first five carry a measured self-field curve; bscco does not
    const ShippedTable gShipped[ 6 ] = {
        { "sp-ap.hdf5",      3.0,  91.0 },
        { "superox.hdf5",    3.0,  91.0 },
        { "fesc.hdf5",       3.0,  91.0 },
        { "fysc.hdf5",       3.0,  91.0 },
        { "sst-1.hdf5",      3.0,  91.0 },
        { "bscco-2223.hdf5", 4.0, 108.0 } };

    const char * gLabels[ 2 ] = { "jc", "n" };

    // largest measured rise between samples: 2.1e-14 in B, 1.2e-14 in T, both roundoff
    const real gMaxRelativeRise = 1e-13 ;

    std::unique_ptr< JcFunction >
    shipped( const std::string & aFile, const std::string & aLabel )
    {
        belfem::MaterialFactory tFactory ;
        return std::unique_ptr< JcFunction >( tFactory.create_jc_function( aFile, aLabel ) );
    }

    //! a scratch HDF5 table ( T, log10 B, theta ) in the JcFunctionDatabase layout, value
    //! aValue( T, log10 B, theta ); aExtra may add groups. Removed on scope exit
    class ScopedTable
    {
        const std::string mPath ;

    public:

        ScopedTable( const std::string & aName,
                     const std::string & aLabel,
                     const belfem::uint aOrder,
                     const belfem::Vector< index_t > & aNumNodes,
                     const belfem::Vector< real > & aStep,
                     const belfem::Vector< real > & aOrigin,
                     const std::function< real( real, real, real ) > & aValue,
                     const std::function< void( belfem::HDF5 & ) > & aExtra = nullptr ) :
            mPath( ::testing::TempDir() + "belfem_test_jctable_" + aName + "_"
                   + std::to_string( ( long ) getpid() ) + ".hdf5" )
        {
            belfem::Mesh tMesh( aOrder, aNumNodes, aStep, aOrigin );

            belfem::Vector< real > & tField = tMesh.create_field( aLabel );

            const bool t3D = aNumNodes.length() == 3 ;
            for ( index_t i = 0; i < aNumNodes( 0 ); ++i )
            {
                for ( index_t j = 0; j < aNumNodes( 1 ); ++j )
                {
                    for ( index_t k = 0; k < ( t3D ? aNumNodes( 2 ) : 1 ); ++k )
                    {
                        belfem::mesh::Node * tNode = t3D ? tMesh.node( i, j, k ) : tMesh.node( i, j );
                        tField( tNode->index() ) = aValue( tNode->x(), tNode->y(), t3D ? tNode->z() : 0.0 );
                    }
                }
            }

            belfem::Database tDatabase( &tMesh, aLabel, false );

            belfem::HDF5 tFile( mPath, belfem::FileMode::NEW );
            tFile.create_group( aLabel );
            tDatabase.save( tFile.active_group() );
            tFile.close_active_group();
            if ( aExtra )
            {
                aExtra( tFile );
            }
            tFile.close();
        }

        ~ScopedTable()
        {
            std::remove( mPath.c_str() );
        }

        const std::string &
        path() const
        {
            return mPath ;
        }
    };

    //! constant order-1 table, T = 4 .. 24 K, log10 B = -2 .. -1, window from aAngleOrigin, width aAngleWidth
    ScopedTable
    window_table( const std::string & aName, const real aAngleOrigin, const real aAngleWidth )
    {
        return ScopedTable( aName, "jc", 1,
            belfem::Vector< index_t >( { 3, 3, 5 } ),
            belfem::Vector< real >( { 10.0, 0.5, aAngleWidth / 4.0 } ),
            belfem::Vector< real >( { 4.0, -2.0, aAngleOrigin } ),
            []( real, real, real ) { return 9.0 ; } );
    }

    //! one HEX27 element, T = 3 .. 5 K ( xi = T - 4 ), log10 B = -2 .. -1, full theta window;
    //! value 9 + ( log10 B + 2 ) aSlope( xi )
    ScopedTable
    face_table( const std::string & aName, const std::function< real( real ) > & aSlope )
    {
        return ScopedTable( aName, "jc", 2,
            belfem::Vector< index_t >( { 3, 3, 3 } ),
            belfem::Vector< real >( { 1.0, 0.5, 0.5 * gPi } ),
            belfem::Vector< real >( { 3.0, -2.0, 0.0 } ),
            [ aSlope ]( real T, real u, real ) { return 9.0 + ( u + 2.0 ) * aSlope( T - 4.0 ); } );
    }
}

// =============================================================================
// tables the reader refuses
// =============================================================================

TEST( JcDatabaseTable, ShippedTablesAreAccepted )
{
    for ( const ShippedTable & tTable : gShipped )
    {
        for ( const char * tLabel : gLabels )
        {
            EXPECT_NO_THROW( shipped( tTable.mFile, tLabel ) ) << tTable.mFile << " " << tLabel ;
        }
    }
}

TEST( JcDatabaseTable, FoldedAngularWindowIsRefused )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // width pi, but [ -pi/2, pi/2 ] cannot serve an unfolded theta > pi/2
    const ScopedTable tTable = window_table( "folded", -0.5 * gPi, gPi );

    EXPECT_THROW( belfem::material::JcFunctionDatabase( tTable.path(), "jc" ),
                  std::runtime_error );
}

TEST( JcDatabaseTable, HalfWindowIsRefused )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // stops at pi/2, short of the required upper bound
    const ScopedTable tTable = window_table( "half", 0.0, 0.5 * gPi );

    EXPECT_THROW( belfem::material::JcFunctionDatabase( tTable.path(), "jc" ),
                  std::runtime_error );
}

TEST( JcDatabaseTable, FullWindowIsAccepted )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // control: [ 0, pi ]
    const ScopedTable tTable = window_table( "full", 0.0, gPi );

    EXPECT_NO_THROW( belfem::material::JcFunctionDatabase( tTable.path(), "jc" ) );
}

TEST( JcDatabaseTable, TwoAxisTableIsRefused )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    const ScopedTable tTable( "twoaxis", "jc", 1,
        belfem::Vector< index_t >( { 3, 3 } ),
        belfem::Vector< real >( { 10.0, 0.5 } ),
        belfem::Vector< real >( { 4.0, -2.0 } ),
        []( real, real, real ) { return 9.0 ; } );

    // the reader's own refusal: in a release build nothing else stops a 2-axis table read out of range
    try
    {
        belfem::material::JcFunctionDatabase tJc( tTable.path(), "jc" );
        ADD_FAILURE() << "a 2-axis table was accepted" ;
    }
    catch ( const std::runtime_error & aError )
    {
        EXPECT_NE( std::string( aError.what() ).find( "needs T, log10 B and theta" ), std::string::npos )
            << aError.what() ;
    }
}

TEST( JcDatabaseTable, TableRisingInsideAnElementIsRefused )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // d log10 jc / d log10 B = 0.1 - ( xi - 0.5 )^2 on the lowest-field face: negative at all three
    // T nodes, +0.1 at xi = 0.5, so a nodal check passes it
    const ScopedTable tTable = face_table( "rising",
        []( const real xi ) { return 0.1 - ( xi - 0.5 ) * ( xi - 0.5 ); } );

    EXPECT_THROW( belfem::material::JcFunctionDatabase( tTable.path(), "jc" ),
                  std::runtime_error );
}

TEST( JcDatabaseTable, TableFallingOnItsFaceIsAccepted )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // control: slope -0.5 + 0.2 xi, negative on the whole face
    const ScopedTable tTable = face_table( "falling",
        []( const real xi ) { return -0.5 + 0.2 * xi ; } );

    EXPECT_NO_THROW( belfem::material::JcFunctionDatabase( tTable.path(), "jc" ) );
}

TEST( JcDatabaseTable, NBelowTheFloorIsRefused )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // n = 1.005 at Bmin is no longer a usable power law; 1.02 is
    const auto tTable = [ ]( const std::string & aName, const real aN )
    {
        return ScopedTable( aName, "n", 1,
            belfem::Vector< index_t >( { 3, 3, 5 } ),
            belfem::Vector< real >( { 10.0, 0.5, 0.25 * gPi } ),
            belfem::Vector< real >( { 4.0, -2.0, 0.0 } ),
            [ aN ]( real, real, real ) { return std::log10( aN ); } );
    };

    const ScopedTable tLow  = tTable( "nlow", 1.005 );
    const ScopedTable tHigh = tTable( "nhigh", 1.02 );

    EXPECT_THROW( belfem::material::JcFunctionDatabase( tLow.path(), "n" ), std::runtime_error );
    EXPECT_NO_THROW( belfem::material::JcFunctionDatabase( tHigh.path(), "n" ) );
}

TEST( JcDatabaseTable, NonFiniteTableIsRefused )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // one NaN node on the lowest-field face: no bound can be certified
    const auto tTable = [ ]( const std::string & aName, const std::string & aLabel )
    {
        return ScopedTable( aName, aLabel, 1,
            belfem::Vector< index_t >( { 3, 3, 5 } ),
            belfem::Vector< real >( { 10.0, 0.5, 0.25 * gPi } ),
            belfem::Vector< real >( { 4.0, -2.0, 0.0 } ),
            []( real T, real u, real ) { return T == 14.0 && u == -2.0 ? BELFEM_QUIET_NAN : 1.0 ; } );
    };

    const ScopedTable tJc = tTable( "nanjc", "jc" );
    const ScopedTable tN  = tTable( "nann", "n" );

    EXPECT_THROW( belfem::material::JcFunctionDatabase( tJc.path(), "jc" ), std::runtime_error );
    EXPECT_THROW( belfem::material::JcFunctionDatabase( tN.path(), "n" ), std::runtime_error );
}

TEST( JcDatabaseTable, AngleSnappedOntoTheWindowHasNoTangent )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // below the accepted window starting at 5e-7 rad, the value is held and the angular tangent is zero
    const real tStart = 5e-7 ;
    const ScopedTable tTable( "snap", "n", 1,
        belfem::Vector< index_t >( { 3, 3, 5 } ),
        belfem::Vector< real >( { 10.0, 0.5, 0.25 * gPi } ),
        belfem::Vector< real >( { 4.0, -2.0, tStart } ),
        []( real, real u, real theta ) { return 1.0 + 0.1 * theta - 0.1 * ( u + 2.0 ); } );

    const belfem::material::JcFunctionDatabase tN( tTable.path(), "n" );

    for ( const real tB : { 0.5 * gBmin, 0.1 } )
    {
        EXPECT_EQ( tN.eval( tB, 1e-7, 10.0 ), tN.eval( tB, 4e-7, 10.0 ) ) << "B = " << tB << " T" ;
        EXPECT_EQ( tN.deval_dbeta( tB, 2.5e-7, 10.0 ), 0.0 ) << "B = " << tB << " T" ;
        EXPECT_GT( tN.deval_dbeta( tB, 0.3, 10.0 ), 0.0 ) << "B = " << tB << " T" ;
    }
}

// =============================================================================
// the continuation on synthetic tables, against closed forms
// =============================================================================

TEST( JcDatabaseTable, NContinuesAsTheParabolaOfItsEdge )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // log10 n = log10 20 - 0.4 ( log10 B + 2 ); the parabola with value, slope at Bmin and zero
    // slope at B = 0 gives n( 0 ) = 24 and n( Bmin / 2 ) = 23
    const ScopedTable tTable( "nparabola", "n", 1,
        belfem::Vector< index_t >( { 3, 3, 5 } ),
        belfem::Vector< real >( { 10.0, 0.5, 0.25 * gPi } ),
        belfem::Vector< real >( { 4.0, -2.0, 0.0 } ),
        []( real, real u, real ) { return std::log10( 20.0 ) - 0.4 * ( u + 2.0 ); } );

    const belfem::material::JcFunctionDatabase tN( tTable.path(), "n" );

    for ( const real tTheta : { 0.0, 0.3, 2.0 } )
    {
        EXPECT_NEAR( tN.eval( 0.0, tTheta, 10.0 ), 24.0, 1e-12 );
        EXPECT_NEAR( tN.eval( 0.5 * gBmin, tTheta, 10.0 ), 23.0, 1e-12 );
        EXPECT_NEAR( tN.deval_dB( 0.0, tTheta, 10.0 ), 0.0, 1e-9 );
        EXPECT_NEAR( tN.deval_dB( 0.5 * gBmin, tTheta, 10.0 ), -0.4 * 20.0 / gBmin * 0.5, 1e-9 );
    }
}

TEST( JcDatabaseTable, JcWithoutAMeasuredCurveKeepsTheClamp )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // no /source rows: below Bmin the edge value with zero field slope, as for bscco
    const ScopedTable tTable = face_table( "clamp",
        []( const real xi ) { return -0.5 + 0.2 * xi ; } );

    const belfem::material::JcFunctionDatabase tJc( tTable.path(), "jc" );

    EXPECT_DOUBLE_EQ( tJc.eval( 0.3 * gBmin, 1.0, 4.2 ), tJc.eval( gBmin, 1.0, 4.2 ) );
    EXPECT_EQ( tJc.deval_dB( 0.3 * gBmin, 1.0, 4.2 ), 0.0 );
}

namespace
{
    //! jc = 10 at Bmin falling as B^-0.1, T = 4 .. 74 K; measured self-field curve 100, 90, 95, 80, 60
    //! at 10, 20, 30, 45, 50 K, calibrated to 60 at 77.5 K ( scale 1 )
    ScopedTable
    measured_table( const std::string & aName )
    {
        return ScopedTable( aName, "jc", 1,
            belfem::Vector< index_t >( { 8, 3, 5 } ),
            belfem::Vector< real >( { 10.0, 0.5, 0.25 * gPi } ),
            belfem::Vector< real >( { 4.0, -2.0, 0.0 } ),
            []( real, real u, real ) { return 1.0 - 0.1 * ( u + 2.0 ); },
            []( belfem::HDF5 & aFile )
            {
                const real tT[ 5 ] = { 10.0, 20.0, 30.0, 45.0, 50.0 };
                const real tIcw[ 5 ] = { 100.0, 90.0, 95.0, 80.0, 60.0 };

                // two angles per temperature, averaged by the reader, and a finite-field row it must ignore
                belfem::Matrix< real > tPoints( 11, 4 );
                for ( index_t k = 0; k < 5; ++k )
                {
                    for ( index_t a = 0; a < 2; ++a )
                    {
                        tPoints( 2 * k + a, 0 ) = tT[ k ] ;
                        tPoints( 2 * k + a, 1 ) = 0.0 ;
                        tPoints( 2 * k + a, 2 ) = a * 0.5 * gPi ;
                        tPoints( 2 * k + a, 3 ) = tIcw[ k ] * ( a == 0 ? 0.999 : 1.001 );
                    }
                }
                tPoints( 10, 0 ) = 20.0 ;
                tPoints( 10, 1 ) = 0.5 ;
                tPoints( 10, 2 ) = 0.0 ;
                tPoints( 10, 3 ) = 1000.0 ;

                aFile.create_group( "source" );
                aFile.save_data( "columns",
                    belfem::Cell< std::string >( { "temperature", "field", "angle", "icw" } ) );
                aFile.save_data( "points", tPoints );
                aFile.close_active_group();

                aFile.create_group( "meta" );
                aFile.save_data( "Icw_77p5K_sf_A_per_m", 60.0 );
                aFile.save_data( "t_eff_m", 1.0 );
                aFile.close_active_group();
            } );
    }
}

TEST( JcDatabaseTable, MeasuredCurveIsProjectedNonIncreasing )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // anchor: running maximum 100, 95, 95, 80, 60; knot slopes -0.5, 0, 0, -16/9 ( weighted harmonic
    // mean ), -4. Hermite on [ 45, 50 ] K gives 71.3889 at 47.5 K, linear outside the knots; the
    // smooth maximum adds less than 1e-5
    const ScopedTable tTable = measured_table( "projected" );
    const belfem::material::JcFunctionDatabase tJc( tTable.path(), "jc" );

    const real tExpected[ 9 ][ 2 ] = {
        {  4.0, 103.0 }, { 10.0, 100.0 }, { 20.0, 95.0 }, { 25.0, 95.0 },
        { 30.0,  95.0 }, { 45.0,  80.0 }, { 47.5, 70.0 + 2.5 - 10.0 / 9.0 },
        { 50.0,  60.0 }, { 54.0,  44.0 } };

    for ( const auto & tPoint : tExpected )
    {
        EXPECT_NEAR( tJc.eval( 0.0, 0.7, tPoint[ 0 ] ), tPoint[ 1 ], 1e-4 ) << "T = " << tPoint[ 0 ] << " K" ;
    }

    real tPrevious = tJc.eval( 0.0, 0.7, 4.0 );
    for ( real T = 4.1; T <= 54.0; T += 0.1 )
    {
        const real tValue = tJc.eval( 0.0, 0.7, T );
        EXPECT_LE( tValue, tPrevious * ( 1.0 + gMaxRelativeRise ) ) << "T = " << T << " K" ;
        tPrevious = tValue ;
    }
}

TEST( JcDatabaseTable, AnchorFallsThroughTheZeroOfTheContinuedCurve )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // beyond 50 K the curve 60 - 4 ( T - 50 ) crosses zero at 65 K; the requirement anchor
    // must keep falling smoothly through the crossing
    const ScopedTable tTable = measured_table( "zero" );
    const belfem::material::JcFunctionDatabase tJc( tTable.path(), "jc" );

    real tPrevious = tJc.eval( 0.0, 0.7, 60.0 );
    for ( real T = 60.01; T <= 70.0; T += 0.01 )
    {
        const real tValue = tJc.eval( 0.0, 0.7, T );
        EXPECT_LE( tValue, tPrevious * ( 1.0 + gMaxRelativeRise ) ) << "T = " << T << " K" ;
        EXPECT_LE( tJc.deval_dT( 0.0, 0.7, T ), 0.0 ) << "T = " << T << " K" ;
        tPrevious = tValue ;
    }
}

TEST( JcDatabaseTable, JcContinuesAsTheQuadraticToItsAnchor )
{
    if ( belfem::comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture";
    }

    // at 10 K: J = 100, V = 10, S = -1 / Bmin, origin slope s0 = -179 / Bmin; the Hermite at
    // Bmin / 2 gives 32.75 with slope ( s0 + S ) / 2 = -90 / Bmin ( it is the quadratic )
    const ScopedTable tTable = measured_table( "quadratic" );
    const belfem::material::JcFunctionDatabase tJc( tTable.path(), "jc" );

    EXPECT_NEAR( tJc.eval( 0.5 * gBmin, 0.7, 10.0 ), 32.75, 1e-4 );
    EXPECT_NEAR( tJc.deval_dB( 0.5 * gBmin, 0.7, 10.0 ) * gBmin, -90.0, 1e-3 );
    EXPECT_NEAR( tJc.deval_dB( 0.0, 0.7, 10.0 ) * gBmin, -179.0, 1e-3 );
}

// =============================================================================
// the contracts on the shipped tables
// =============================================================================

TEST( JcDatabaseTable, NothingRisesWithField )
{
    // B = 0, then a log grid 1 uT .. 10^1.9 T, T every 2 K, theta every 5 degrees
    for ( const ShippedTable & tTable : gShipped )
    {
        for ( const char * tLabel : gLabels )
        {
            const std::unique_ptr< JcFunction > tF = shipped( tTable.mFile, tLabel );

            for ( real T = tTable.mTmin + 0.5; T < tTable.mTmax; T += 2.0 )
            {
                for ( int a = 0; a <= 36; ++a )
                {
                    const real tTheta = gPi * ( real ) a / 36.0 ;
                    real tPrevious = tF->eval( 0.0, tTheta, T );

                    for ( int k = 0; k <= 158; ++k )
                    {
                        const real tB = 1e-6 * std::pow( 10.0, ( real ) k / 20.0 );
                        const real tValue = tF->eval( tB, tTheta, T );

                        EXPECT_LE( ( tValue - tPrevious ) / tPrevious, gMaxRelativeRise )
                                << tTable.mFile << " " << tLabel << ": T = " << T
                                << " K, theta = " << tTheta << ", B = " << tB << " T" ;

                        tPrevious = tValue ;
                    }
                }
            }
        }
    }
}

TEST( JcDatabaseTable, JcDoesNotRiseWithTemperature )
{
    // from below Tmin to beyond Tmax, at fields on both sides of Bmin
    const real tFields[ 7 ] = { 0.0, 0.1 * gBmin, 0.5 * gBmin, 0.99 * gBmin, gBmin, 0.1, 1.0 };

    for ( const ShippedTable & tTable : gShipped )
    {
        const std::unique_ptr< JcFunction > tJc = shipped( tTable.mFile, "jc" );

        for ( const real tB : tFields )
        {
            for ( int a = 0; a <= 36; ++a )
            {
                const real tTheta = gPi * ( real ) a / 36.0 ;
                real tPrevious = tJc->eval( tB, tTheta, 1.9 );

                for ( real T = 2.0; T <= tTable.mTmax + 1.0; T += 0.25 )
                {
                    const real tValue = tJc->eval( tB, tTheta, T );

                    EXPECT_LE( ( tValue - tPrevious ) / tPrevious, gMaxRelativeRise )
                            << tTable.mFile << ": T = " << T << " K, theta = " << tTheta
                            << ", B = " << tB << " T" ;

                    tPrevious = tValue ;
                }
            }
        }
    }
}

TEST( JcDatabaseTable, ContinuationJoinsTheTableC1 )
{
    // value and exact field slope just below Bmin against the table's, relative to value / Bmin;
    // a secant cannot resolve the slope where the table is flat in B
    const real tBelow = gBmin * ( 1.0 - 1e-9 );

    for ( int s = 0; s < 5; ++s )
    {
        for ( const char * tLabel : gLabels )
        {
            const std::unique_ptr< JcFunction > tF = shipped( gShipped[ s ].mFile, tLabel );

            for ( real T = 3.5; T < 91.0; T += 1.0 )
            {
                for ( int a = 0; a <= 36; ++a )
                {
                    const real tTheta = gPi * ( real ) a / 36.0 ;
                    const real tValue = tF->eval( gBmin, tTheta, T );
                    const real tScale = tValue / gBmin ;

                    EXPECT_NEAR( tF->eval( tBelow, tTheta, T ), tValue, 1e-8 * tValue )
                            << gShipped[ s ].mFile << " " << tLabel << ": T = " << T << " K, theta = " << tTheta ;
                    EXPECT_NEAR( tF->deval_dB( tBelow, tTheta, T ), tF->deval_dB( gBmin, tTheta, T ), 1e-6 * tScale )
                            << gShipped[ s ].mFile << " " << tLabel << ": T = " << T << " K, theta = " << tTheta ;
                }
            }
        }
    }
}

TEST( JcDatabaseTable, SelfFieldLevelIsAngleFreeWhereTheCurveDominates )
{
    // at B = 0 the level is measured and angle-free where it clears the requirement by a margin
    // above the smooth maximum's width: sp-ap at 83, 84, 88, 89 K by >= 4 %, excess <= 6e-6
    const std::unique_ptr< JcFunction > tJc = shipped( "sp-ap.hdf5", "jc" );

    for ( const real T : { 83.0, 84.0, 88.0, 89.0 } )
    {
        const real tReference = tJc->eval( 0.0, 0.0, T );

        for ( int a = 1; a <= 36; ++a )
        {
            const real tTheta = gPi * ( real ) a / 36.0 ;
            EXPECT_NEAR( tJc->eval( 0.0, tTheta, T ), tReference, 1e-5 * tReference )
                    << "T = " << T << " K, theta = " << tTheta ;
        }
    }
}

TEST( JcDatabaseTable, TangentsAreTheDerivativesOfTheValue )
{
    // exact derivatives against central differences, below Bmin and inside the table, off element
    // faces and away from Tmin, Tmax; measured agreement 2e-8 of the scale, band 1e-6
    const real tStep[ 3 ] = { 1e-6 * gBmin, 1e-5, 1e-6 };

    for ( const ShippedTable & tTable : gShipped )
    {
        for ( const char * tLabel : gLabels )
        {
            const std::unique_ptr< JcFunction > tF = shipped( tTable.mFile, tLabel );

            for ( real T = tTable.mTmin + 2.7; T < tTable.mTmax - 1.0; T += 6.0 )
            {
                for ( real tDegrees = 3.3; tDegrees < 180.0; tDegrees += 14.0 )
                {
                    for ( const real x : { 0.13, 0.47, 0.81, 2.3, 37.7 } )
                    {
                        const real tTheta = tDegrees * gPi / 180.0 ;
                        const real tB = x * gBmin ;
                        const real tValue = tF->eval( tB, tTheta, T );

                        const real tDB = ( tF->eval( tB + tStep[ 0 ], tTheta, T )
                                         - tF->eval( tB - tStep[ 0 ], tTheta, T ) ) / ( 2.0 * tStep[ 0 ] );
                        const real tDT = ( tF->eval( tB, tTheta, T + tStep[ 1 ] )
                                         - tF->eval( tB, tTheta, T - tStep[ 1 ] ) ) / ( 2.0 * tStep[ 1 ] );
                        const real tDA = ( tF->eval( tB, tTheta + tStep[ 2 ], T )
                                         - tF->eval( tB, tTheta - tStep[ 2 ], T ) ) / ( 2.0 * tStep[ 2 ] );

                        const std::string tWhere = std::string( tTable.mFile ) + " " + tLabel
                                + ": T = " + std::to_string( T ) + " K, theta = " + std::to_string( tDegrees )
                                + " deg, B / Bmin = " + std::to_string( x );

                        EXPECT_NEAR( tF->deval_dB( tB, tTheta, T ), tDB, 1e-6 * tValue / std::min( tB, gBmin ) ) << tWhere ;
                        EXPECT_NEAR( tF->deval_dT( tB, tTheta, T ), tDT, 1e-6 * tValue ) << tWhere ;
                        EXPECT_NEAR( tF->deval_dbeta( tB, tTheta, T ), tDA, 1e-6 * tValue ) << tWhere ;
                    }
                }
            }
        }
    }
}

TEST( JcDatabaseTable, NStaysAPowerLawAtZeroField )
{
    // n( 0 ) >= n( Bmin ) by construction; smallest on the shipped tables 1.29 ( superox near Tc )
    for ( const ShippedTable & tTable : gShipped )
    {
        const std::unique_ptr< JcFunction > tN = shipped( tTable.mFile, "n" );

        for ( real T = tTable.mTmin - 1.0; T <= tTable.mTmax + 1.0; T += 0.5 )
        {
            for ( int a = 0; a <= 36; ++a )
            {
                const real tTheta = gPi * ( real ) a / 36.0 ;
                EXPECT_GT( tN->eval( 0.0, tTheta, T ), 1.01 )
                        << tTable.mFile << ": T = " << T << " K, theta = " << tTheta ;
            }
        }
    }
}

TEST( JcDatabaseTable, BelowTminTheValueIsHeld )
{
    // below Tmin the value is held and the T tangent is zero, on both sides of Bmin
    const struct { const char * mFile ; const char * mLabel ; real mTmin ; } tCases[ 2 ] = {
        { "sp-ap.hdf5", "jc", 3.0 },
        { "bscco-2223.hdf5", "n", 4.0 } };

    for ( const auto & tCase : tCases )
    {
        const std::unique_ptr< JcFunction > tF = shipped( tCase.mFile, tCase.mLabel );

        for ( const real tB : { 0.0, 0.5 * gBmin, 0.1 } )
        {
            for ( const real tTheta : { 0.0, 1.0, 2.5 } )
            {
                EXPECT_EQ( tF->eval( tB, tTheta, 1.9 ), tF->eval( tB, tTheta, tCase.mTmin ) )
                        << tCase.mFile << " " << tCase.mLabel << ": B = " << tB << " T" ;
                EXPECT_EQ( tF->deval_dT( tB, tTheta, 1.9 ), 0.0 )
                        << tCase.mFile << " " << tCase.mLabel << ": B = " << tB << " T" ;
            }
        }
    }
}

#endif // BELFEM_HDF5
