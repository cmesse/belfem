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

/*
 * Material::create_spline( property, dYdX0, dYdX1 ) forwards both end slopes; no production
 * caller passes the end slope. A clamped spline through a cubic with the cubic's own end
 * slopes reproduces it exactly; any other end value perturbs it ( control below ).
 */

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

#include <gtest/gtest.h>

#include "cl_Material_SplineLookupTable.hpp"
#include "cl_Spline.hpp"
#include "cl_SpMatrix.hpp"
#include "cl_Vector.hpp"

namespace
{
    // a cubic with no zero coefficient, positive over [ 0, 40 ]
    const belfem::real tA = 412.7;
    const belfem::real tB = 3.19;
    const belfem::real tC = -0.0417;
    const belfem::real tD = 2.63e-4;

    const belfem::real tTmax = 40.0;

    belfem::real
    cubic( const belfem::real aT )
    {
        return ( ( tD * aT + tC ) * aT + tB ) * aT + tA;
    }

    belfem::real
    dcubic( const belfem::real aT )
    {
        return ( 3.0 * tD * aT + 2.0 * tC ) * aT + tB;
    }

    belfem::real
    ddcubic( const belfem::real aT )
    {
        return 6.0 * tD * aT + 2.0 * tC;
    }

    // raw cp law is the cubic; the default NaN end slope selects a Parabolic end ( the control )
    class CubicLaw : public belfem::material::SplineLookupTable
    {
    public:

        explicit CubicLaw( const belfem::real aEndSlope
                           = std::numeric_limits< belfem::real >::quiet_NaN() )
            : SplineLookupTable( belfem::MaterialType::NonMetal, true )
        {
            this->set_label( "CubicLaw" );
            this->set_constant( belfem::MaterialProperty::T_max, tTmax );
            this->set_have( belfem::MaterialProperty::cp );
            this->create_spline( belfem::MaterialProperty::cp, tB, aEndSlope );
        }

    protected:

        belfem::real
        cp_custom( const belfem::real T ) const override
        {
            return cubic( T );
        }
    };

    // the knots are 4 K apart from 0; none of these sits on one
    const std::array< belfem::real, 5 > tSamples = { 1.3, 7.9, 18.6, 27.1, 38.4 };
}

TEST( SplineLookupTable, ConvenienceOverloadForwardsBothEndSlopes )
{
    const CubicLaw tMaterial( dcubic( tTmax ) );

    for ( const belfem::real tT : tSamples )
    {
        EXPECT_NEAR( tMaterial.cp( tT ), cubic( tT ), 1e-10 * std::abs( cubic( tT ) ) )
                << "T = " << tT;

        EXPECT_NEAR( tMaterial.dcpdT( tT ), dcubic( tT ), 1e-9 * std::abs( dcubic( tT ) ) )
                << "T = " << tT;

        EXPECT_NEAR( tMaterial.d2cpdT2( tT ), ddcubic( tT ), 1e-8 * std::abs( ddcubic( tT ) ) )
                << "T = " << tT;
    }

    EXPECT_NEAR( tMaterial.dcpdT( 0.0 ), tB, 1e-9 * std::abs( tB ) );
    EXPECT_NEAR( tMaterial.dcpdT( tTmax ), dcubic( tTmax ), 1e-9 * std::abs( dcubic( tTmax ) ) );
}

TEST( SplineLookupTable, ParabolicEndIsNotTheCubic )
{
    const CubicLaw tMaterial;

    // must differ, or a dropped forward could not be told from the true slope
    EXPECT_GT( std::abs( tMaterial.dcpdT( tTmax ) - dcubic( tTmax ) ) / std::abs( dcubic( tTmax ) ),
               1e-4 );

    EXPECT_GT( std::abs( tMaterial.cp( 38.4 ) - cubic( 38.4 ) ) / std::abs( cubic( 38.4 ) ),
               1e-6 );

    // the start stays clamped
    EXPECT_NEAR( tMaterial.dcpdT( 0.0 ), tB, 1e-9 * std::abs( tB ) );
}

/*
 * set_spline takes ownership; the default nullptr only refreshes the dispatch, a different
 * spline deletes the stored one. Freeing is not observable here ( needs a memory checker ).
 */
namespace
{
    // natural cubic spline on [ 1, 10 ], 20 points; the caller owns it
    template< typename F >
    belfem::Spline *
    make_spline( F && aFunction )
    {
        const belfem::uint tN = 20 ;
        belfem::Vector< belfem::real > tX( tN );
        belfem::Vector< belfem::real > tY( tN );
        for ( belfem::uint k = 0; k < tN; ++k )
        {
            tX( k ) = 1.0 + 9.0 * k / ( tN - 1 );
            tY( k ) = aFunction( tX( k ) );
        }

        belfem::SpMatrix tHelp ;
        belfem::spline::create_helpmatrix( tN, tX( 1 ) - tX( 0 ), tHelp );

        return new belfem::Spline( tX, tY, tHelp );
    }

    const belfem::real gProbeT = 4.3 ;
}

TEST( SplineLookupTable, SetSplineStoresAndDispatches )
{
    belfem::material::SplineLookupTable tTable( belfem::MaterialType::PureMetal );

    EXPECT_FALSE( tTable.have( belfem::MaterialProperty::cp ) );

    belfem::Spline * tSplineA = make_spline( []( const belfem::real aX ) { return aX * aX ; } );
    tTable.set_spline( belfem::MaterialProperty::cp, tSplineA );

    EXPECT_TRUE( tTable.have( belfem::MaterialProperty::cp ) );
    ASSERT_EQ( tTable.spline( belfem::MaterialProperty::cp ), tSplineA );
    EXPECT_EQ( tTable.cp( gProbeT ), tSplineA->eval( gProbeT ) );
}

TEST( SplineLookupTable, NullRefreshKeepsTheSpline )
{
    belfem::material::SplineLookupTable tTable( belfem::MaterialType::PureMetal );

    belfem::Spline * tSplineA = make_spline( []( const belfem::real aX ) { return aX * aX ; } );
    tTable.set_spline( belfem::MaterialProperty::cp, tSplineA );
    const belfem::real tBefore = tTable.cp( gProbeT );

    tTable.set_spline( belfem::MaterialProperty::cp );

    // checked before any evaluation: a dropped spline would leave a null pointer behind the dispatch
    ASSERT_EQ( tTable.spline( belfem::MaterialProperty::cp ), tSplineA );
    EXPECT_TRUE( tTable.have( belfem::MaterialProperty::cp ) );
    EXPECT_EQ( tTable.cp( gProbeT ), tBefore );
}

TEST( SplineLookupTable, ReplacementTakesOwnership )
{
    belfem::material::SplineLookupTable tTable( belfem::MaterialType::PureMetal );

    belfem::Spline * tSplineA = make_spline( []( const belfem::real aX ) { return aX * aX ; } );
    tTable.set_spline( belfem::MaterialProperty::cp, tSplineA );
    const belfem::real tOld = tTable.cp( gProbeT );

    belfem::Spline * tSplineB = make_spline( []( const belfem::real aX ) { return 3.0 * aX + 1.0 ; } );
    const belfem::real tNew = tSplineB->eval( gProbeT );

    ASSERT_GT( std::abs( tNew - tOld ), 1.0 );

    // tSplineA is deleted by this call and must not be touched again
    tTable.set_spline( belfem::MaterialProperty::cp, tSplineB );

    ASSERT_EQ( tTable.spline( belfem::MaterialProperty::cp ), tSplineB );
    EXPECT_EQ( tTable.cp( gProbeT ), tNew );
}
