/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Value contracts of the builtin materials: public accessors on a half-kelvin grid up to T_max,
 * the raw laws finer, the Magnesia splines between knots, and the Hastelloy rho switch.
 * A measured defect window may be exempted from a sweep and pinned by a DISABLED_ case instead.
 * Not covered: field-dependent overloads, HTS laws, mechanical and expansion properties.
 */

#include <array>
#include <cmath>
#include <string>

#include <gtest/gtest.h>

#include "cl_Material.hpp"
#include "cl_MaterialFactory.hpp"
#include "cl_Material_SplineLookupTable.hpp"
#include "cl_Material_Aluminum.hpp"
#include "cl_Material_Chromium.hpp"
#include "cl_Material_Copper.hpp"
#include "cl_Material_HastelloyC276.hpp"
#include "cl_Material_Indium.hpp"
#include "cl_Material_Iron.hpp"
#include "cl_Material_Lead.hpp"
#include "cl_Material_Magnesia.hpp"
#include "cl_Material_Nickel.hpp"
#include "cl_Material_Silver.hpp"
#include "cl_Material_WhiteTin.hpp"
#include "cl_Material_YBCO.hpp"
#include "cl_Spline.hpp"

using belfem::real ;
using belfem::index_t ;
using belfem::Material ;
using belfem::MaterialFactory ;
using belfem::MaterialProperty ;
using belfem::Spline ;

namespace
{
    // every label the factory builds. The false flag skips only the angle-dependent rho database.
    // Public cp and lambda are splines of the raw laws ( metal cp on 1 K, else 4 K ); a metal's
    // public rho is the raw law, Hastelloy's a spline
    const char * gBuiltinLabels[] = { "copper", "aluminum", "silver", "nickel", "iron",
                                      "chromium", "indium", "lead", "tin",
                                      "hastelloyc276", "magnesia", "ybco" } ;

    // step envelope: |d ln f| <= gEnvelopeExponent * ln( T1 / T0 ) + gEnvelopeOffset above 0.5 K.
    // A project smoothness screen, not a literature bound; a rejection is a ruling for the owner
    const real gEnvelopeExponent = 5.0 ;
    const real gEnvelopeOffset   = 0.01 ;

    const real gPublicStep = 0.5 ;
    const real gRawStep    = 0.05 ;
    const real gKnotStep   = 0.01 ;

    struct PropertySet
    {
        bool mCp ;
        bool mLambda ;
        bool mRho ;
        bool mDebye ;
    };

    // mHave: what have() reports. mRaw: the raw laws the class implements; the base raises an
    // always-active error for the others, so a sweep must never reach them
    struct BuiltinContract
    {
        const char * mLabel ;
        PropertySet  mHave ;
        PropertySet  mRaw ;
    };

    const BuiltinContract gContracts[] = {
        { "copper",        { true, true, true,  true  }, { true, true, true,  true  } },
        { "aluminum",      { true, true, true,  true  }, { true, true, true,  true  } },
        { "silver",        { true, true, true,  true  }, { true, true, true,  true  } },
        { "nickel",        { true, true, true,  true  }, { true, true, true,  true  } },
        { "iron",          { true, true, true,  true  }, { true, true, true,  true  } },
        { "chromium",      { true, true, true,  true  }, { true, true, true,  true  } },
        { "indium",        { true, true, true,  true  }, { true, true, true,  true  } },
        { "lead",          { true, true, true,  true  }, { true, true, true,  true  } },
        { "tin",           { true, true, true,  true  }, { true, true, true,  true  } },
        { "hastelloyc276", { true, true, true,  true  }, { true, true, true,  false } },
        { "magnesia",      { true, true, false, false }, { true, true, false, false } },
        { "ybco",          { true, true, true,  true  }, { true, true, true,  false } },
    } ;

    const BuiltinContract &
    contract( const std::string & aLabel )
    {
        for ( const BuiltinContract & tContract : gContracts )
        {
            if ( aLabel == tContract.mLabel ) return tContract ;
        }
        ADD_FAILURE() << "no contract for label " << aLabel ;
        return gContracts[ 0 ] ;
    }

    // known defects: the window ( 0, mBelow ] is exempted from the enabled sweep of that
    // ( label, surface, property ) and pinned by a DISABLED_ case; mBelow belongs to the window
    enum class Surface
    {
        Public,
        Raw
    };

    struct KnownDefect
    {
        const char * mLabel ;
        Surface      mSurface ;
        const char * mProperty ;
        real         mBelow ;
        const char * mDefect ;
    };

    const std::array< KnownDefect, 0 > gKnownDefects {} ;

    const KnownDefect *
    known_defect( const std::string & aLabel, const Surface aSurface, const std::string & aProperty )
    {
        for ( const KnownDefect & tDefect : gKnownDefects )
        {
            if ( aLabel == tDefect.mLabel && aSurface == tDefect.mSurface && aProperty == tDefect.mProperty )
            {
                return & tDefect ;
            }
        }
        return nullptr ;
    }

    // upper end of the exempted window, 0 if none
    real
    defect_window( const KnownDefect * aDefect )
    {
        return aDefect == nullptr ? 0.0 : aDefect->mBelow ;
    }

    // ( 0, aWindow ]; a window of 0 exempts nothing, so a clean sweep keeps its 0 K point
    bool
    inside_window( const real aT, const real aWindow )
    {
        return aWindow > 0.0 && aT <= aWindow ;
    }

    // record the exempted window even when the test passes
    void
    record_window( const std::string & aWhat, const KnownDefect * aDefect )
    {
        if ( aDefect == nullptr ) return ;

        ::testing::Test::RecordProperty( "exempted_window_" + aWhat,
            "T <= " + std::to_string( aDefect->mBelow ) + " K, " + aDefect->mDefect
            + "; pinned in MaterialValueDefects" ) ;
    }

    // raw laws made public; inherited constructors, so a probe is the object the factory hands out
    template< typename M >
    struct RawProbe : public M
    {
        using M::M ;
        using M::cp_custom ;
        using M::lambda_custom ;
        using M::rho_custom ;
        using M::debye_custom ;
    };

    // the constructor split matches MaterialFactory::create_material
    template< typename F >
    void
    with_raw_probe( const std::string & aLabel, F && aBody )
    {
        using namespace belfem::material ;

        if      ( aLabel == "copper" )        { RawProbe< Copper >        tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "aluminum" )      { RawProbe< Aluminum >      tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "silver" )        { RawProbe< Silver >        tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "nickel" )        { RawProbe< Nickel >        tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "iron" )          { RawProbe< Iron >          tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "chromium" )      { RawProbe< Chromium >      tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "indium" )        { RawProbe< Indium >        tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "lead" )          { RawProbe< Lead >          tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "tin" )           { RawProbe< WhiteTin >      tProbe( 50.0, false ) ; aBody( tProbe ) ; }
        else if ( aLabel == "hastelloyc276" ) { RawProbe< HastelloyC276 > tProbe ;               aBody( tProbe ) ; }
        else if ( aLabel == "magnesia" )      { RawProbe< Magnesia >      tProbe ;               aBody( tProbe ) ; }
        else if ( aLabel == "ybco" )          { RawProbe< YBCO >          tProbe ;               aBody( tProbe ) ; }
        else
        {
            ADD_FAILURE() << "no raw probe for label " << aLabel ;
        }
    }

    struct Offense
    {
        std::size_t mCount = 0 ;
        real        mT     = 0.0 ;
        real        mValue = 0.0 ;

        void
        record( const real aT, const real aValue )
        {
            if ( mCount++ == 0 )
            {
                mT     = aT ;
                mValue = aValue ;
            }
        }
    };

    // finite; >= 0 at 0 K where the laws vanish, > 0 above
    void
    classify( const real aT, const real aValue, Offense & aNonFinite, Offense & aNonPositive )
    {
        if ( ! std::isfinite( aValue ) )
        {
            aNonFinite.record( aT, aValue ) ;
        }
        else if ( aT == 0.0 ? aValue < 0.0 : aValue <= 0.0 )
        {
            aNonPositive.record( aT, aValue ) ;
        }
    }

    void
    expect_none( const Offense & aOffense, const std::string & aWhat, const std::string & aKind )
    {
        EXPECT_EQ( aOffense.mCount, 0u )
            << aWhat << " is " << aKind << " at " << aOffense.mCount
            << " grid points, first at T = " << aOffense.mT << " K with value " << aOffense.mValue ;
    }

    std::size_t
    steps_below( const real aTmax, const real aStep )
    {
        return static_cast< std::size_t >( std::floor( aTmax / aStep + 1e-9 ) ) ;
    }

    // grid 0, aStep, ... plus T_max: finite, >= 0 at 0 K, > 0 above, step envelope from 0.5 K.
    // The exempted window is skipped and the pair chain restarts above it
    template< typename F >
    void
    sweep_public_grid( const std::string & aLabel, const std::string & aProperty,
                       const real aTmax, const KnownDefect * aDefect, F && aValue )
    {
        const std::string tWhat   = aLabel + " " + aProperty ;
        const real        tWindow = defect_window( aDefect ) ;

        Offense tNonFinite ;
        Offense tNonPositive ;

        std::size_t tEnvelopeCount = 0 ;
        real tEnvelopeT      = 0.0 ;
        real tEnvelopeStep   = 0.0 ;
        real tMaxExponent    = 0.0 ;
        real tMaxExponentT   = 0.0 ;

        const std::size_t tNumSteps  = steps_below( aTmax, gPublicStep ) ;
        const bool        tAppend    = static_cast< real >( tNumSteps ) * gPublicStep < aTmax ;
        const std::size_t tNumPoints = tNumSteps + 1 + ( tAppend ? 1 : 0 ) ;

        real tPrevT  = 0.0 ;
        real tPrevLn = 0.0 ;
        bool tPrevOk = false ;

        for ( std::size_t k = 0 ; k < tNumPoints ; ++k )
        {
            const real T = k <= tNumSteps ? static_cast< real >( k ) * gPublicStep : aTmax ;

            if ( inside_window( T, tWindow ) )
            {
                tPrevOk = false ;
                continue ;
            }

            const real f = aValue( T ) ;

            classify( T, f, tNonFinite, tNonPositive ) ;

            const bool tOk = std::isfinite( f ) && f > 0.0 ;

            if ( tOk && tPrevOk && tPrevT >= gPublicStep )
            {
                const real tLogRatio = std::log( T / tPrevT ) ;
                const real tStep     = std::abs( std::log( f ) - tPrevLn ) ;
                const real tExponent = tStep / tLogRatio ;

                if ( tExponent > tMaxExponent )
                {
                    tMaxExponent  = tExponent ;
                    tMaxExponentT = T ;
                }

                if ( tStep > gEnvelopeExponent * tLogRatio + gEnvelopeOffset )
                {
                    if ( tEnvelopeCount++ == 0 )
                    {
                        tEnvelopeT    = T ;
                        tEnvelopeStep = tStep ;
                    }
                }
            }

            tPrevT  = T ;
            tPrevOk = tOk ;
            tPrevLn = tOk ? std::log( f ) : 0.0 ;
        }

        expect_none( tNonFinite, tWhat, "not finite" ) ;
        expect_none( tNonPositive, tWhat, "not positive" ) ;

        EXPECT_EQ( tEnvelopeCount, 0u )
            << tWhat << " exceeds the step envelope on " << tEnvelopeCount
            << " adjacent pairs, first with |d ln f| = " << tEnvelopeStep
            << " on the pair ending at T = " << tEnvelopeT
            << " K; largest local exponent " << tMaxExponent
            << " on the pair ending at T = " << tMaxExponentT << " K" ;

        ::testing::Test::RecordProperty( "max_local_exponent_" + aProperty, std::to_string( tMaxExponent ) ) ;
        ::testing::Test::RecordProperty( "max_local_exponent_" + aProperty + "_T", std::to_string( tMaxExponentT ) ) ;

        record_window( aProperty, aDefect ) ;
    }

    // grid aStep, ... over ( 0, aTmax ] plus T_max: finite and > 0 above the exempted window
    template< typename F >
    void
    sweep_raw_law( const std::string & aLabel, const std::string & aLaw,
                   const real aTmax, const KnownDefect * aDefect, F && aValue )
    {
        const std::string tWhat   = aLabel + " raw " + aLaw ;
        const real        tWindow = defect_window( aDefect ) ;

        Offense tNonFinite ;
        Offense tNonPositive ;

        const std::size_t tNumSteps  = steps_below( aTmax, gRawStep ) ;
        const bool        tAppend    = static_cast< real >( tNumSteps ) * gRawStep < aTmax ;
        const std::size_t tNumPoints = tNumSteps + ( tAppend ? 1 : 0 ) ;

        for ( std::size_t k = 1 ; k <= tNumPoints ; ++k )
        {
            const real T = k <= tNumSteps ? static_cast< real >( k ) * gRawStep : aTmax ;

            if ( inside_window( T, tWindow ) ) continue ;

            classify( T, aValue( T ), tNonFinite, tNonPositive ) ;
        }

        expect_none( tNonFinite, tWhat, "not finite" ) ;
        expect_none( tNonPositive, tWhat, "not positive" ) ;

        record_window( "raw_" + aLaw, aDefect ) ;
    }

    // the linear case included
    std::size_t
    quadratic_roots( const real aA, const real aB, const real aC, real ( & aRoots )[ 2 ] )
    {
        if ( aA == 0.0 )
        {
            if ( aB == 0.0 ) return 0 ;
            aRoots[ 0 ] = -aC / aB ;
            return 1 ;
        }

        const real tDiscriminant = aB * aB - 4.0 * aA * aC ;
        if ( tDiscriminant < 0.0 ) return 0 ;

        const real tRoot = std::sqrt( tDiscriminant ) ;
        aRoots[ 0 ] = ( -aB - tRoot ) / ( 2.0 * aA ) ;
        aRoots[ 1 ] = ( -aB + tRoot ) / ( 2.0 * aA ) ;
        return 2 ;
    }

    // grid over ( 0, aTop ] plus the interior extrema of every cubic piece, all > 0. Coefficients
    // as in Spline::eval ( absolute abscissa ); a root within an ulp of a piece edge may be read
    // on the neighbouring piece, harmless since the spline is continuous
    template< typename F >
    void
    check_spline_positive_below( Spline * aSpline, const std::string & aWhat,
                                 const real aTop, F && aValue )
    {
        ASSERT_NE( aSpline, nullptr ) << aWhat << " has no spline" ;

        Offense tNonFinite ;
        Offense tNonPositive ;

        const std::size_t tNumSteps = steps_below( aTop, gKnotStep ) ;

        for ( std::size_t k = 1 ; k <= tNumSteps ; ++k )
        {
            const real T = static_cast< real >( k ) * gKnotStep ;
            classify( T, aValue( T ), tNonFinite, tNonPositive ) ;
        }

        expect_none( tNonFinite, aWhat, "not finite" ) ;
        expect_none( tNonPositive, aWhat, "not positive" ) ;

        const auto &  tCoefficients = aSpline->coefficients() ;
        const real    tDeltaX       = aSpline->delta_x() ;
        const index_t tNumIntervals = aSpline->n() - 1 ;

        ASSERT_GT( tDeltaX, 0.0 ) << aWhat << " spline spacing" ;

        for ( index_t tCol = 0 ; tCol < tNumIntervals ; ++tCol )
        {
            const real tLo = aSpline->x_min() + static_cast< real >( tCol ) * tDeltaX ;
            const real tHi = tLo + tDeltaX ;

            if ( tLo >= aTop ) break ;

            real tRoots[ 2 ] = { 0.0, 0.0 } ;
            const std::size_t tNumRoots = quadratic_roots( 3.0 * tCoefficients( 0, tCol ),
                                                           2.0 * tCoefficients( 1, tCol ),
                                                                 tCoefficients( 2, tCol ),
                                                           tRoots ) ;

            for ( std::size_t r = 0 ; r < tNumRoots ; ++r )
            {
                const real T = tRoots[ r ] ;
                if ( ! ( T > tLo && T < tHi ) ) continue ;

                const real f = aValue( T ) ;
                EXPECT_TRUE( std::isfinite( f ) && f > 0.0 )
                    << aWhat << " has a non-positive extremum " << f << " at T = " << T
                    << " K inside the piece [ " << tLo << ", " << tHi << " ]" ;
            }
        }
    }

    // coefficients in descending powers
    template< std::size_t N >
    real
    poly( const real ( & aP )[ N ], const real aX )
    {
        real tValue = 0.0 ;
        for ( std::size_t i = 0 ; i < N ; ++i )
        {
            tValue = tValue * aX + aP[ i ] ;
        }
        return tValue ;
    }

    template< std::size_t N >
    real
    dpoly( const real ( & aP )[ N ], const real aX )
    {
        real tValue = 0.0 ;
        for ( std::size_t i = 0 ; i + 1 < N ; ++i )
        {
            tValue = tValue * aX + static_cast< real >( N - 1 - i ) * aP[ i ] ;
        }
        return tValue ;
    }

    template< std::size_t N >
    real
    ddpoly( const real ( & aP )[ N ], const real aX )
    {
        real tValue = 0.0 ;
        for ( std::size_t i = 0 ; i + 2 < N ; ++i )
        {
            tValue = tValue * aX + static_cast< real >( ( N - 1 - i ) * ( N - 2 - i ) ) * aP[ i ] ;
        }
        return tValue ;
    }
}

//------------------------------------------------------------------------------
// the property set of every builtin, as documented
//------------------------------------------------------------------------------

class BuiltinMaterialValues : public ::testing::TestWithParam< const char * > {};

TEST_P( BuiltinMaterialValues, PropertySetIsAsDocumented )
{
    MaterialFactory tFactory ;
    Material * tMaterial = tFactory.create_material( GetParam(), 50.0, false ) ;
    const std::string tLabel = GetParam() ;
    const PropertySet & tHave = contract( tLabel ).mHave ;

    EXPECT_EQ( tHave.mCp,     tMaterial->have( MaterialProperty::cp ) )     << tLabel << " cp" ;
    EXPECT_EQ( tHave.mLambda, tMaterial->have( MaterialProperty::lambda ) ) << tLabel << " lambda" ;
    EXPECT_EQ( tHave.mRho,    tMaterial->have( MaterialProperty::rho ) )    << tLabel << " rho" ;
    EXPECT_EQ( tHave.mDebye,  tMaterial->have( MaterialProperty::debye ) )  << tLabel << " debye" ;

    EXPECT_TRUE( tMaterial->have( MaterialProperty::T_max ) ) << tLabel << " T_max" ;
    EXPECT_GT( tMaterial->constant_property( MaterialProperty::T_max ), 0.0 ) << tLabel << " T_max" ;

    delete tMaterial ;
}

//------------------------------------------------------------------------------
// the public accessors on the half-kelvin grid
//------------------------------------------------------------------------------

TEST_P( BuiltinMaterialValues, CpFiniteAndPositiveOnTheHalfKelvinGrid )
{
    MaterialFactory tFactory ;
    Material * tMaterial = tFactory.create_material( GetParam(), 50.0, false ) ;
    const std::string tLabel = GetParam() ;

    if ( ! tMaterial->have( MaterialProperty::cp ) )
    {
        delete tMaterial ;
        GTEST_SKIP() << tLabel << " has no cp" ;
    }

    sweep_public_grid( tLabel, "cp", tMaterial->constant_property( MaterialProperty::T_max ),
        known_defect( tLabel, Surface::Public, "cp" ),
        [ & ]( real T ){ return tMaterial->cp( T ) ; } ) ;

    delete tMaterial ;
}

TEST_P( BuiltinMaterialValues, LambdaFiniteAndPositiveOnTheHalfKelvinGrid )
{
    MaterialFactory tFactory ;
    Material * tMaterial = tFactory.create_material( GetParam(), 50.0, false ) ;
    const std::string tLabel = GetParam() ;

    if ( ! tMaterial->have( MaterialProperty::lambda ) )
    {
        delete tMaterial ;
        GTEST_SKIP() << tLabel << " has no lambda" ;
    }

    sweep_public_grid( tLabel, "lambda", tMaterial->constant_property( MaterialProperty::T_max ),
        known_defect( tLabel, Surface::Public, "lambda" ),
        [ & ]( real T ){ return tMaterial->lambda( T ) ; } ) ;

    delete tMaterial ;
}

TEST_P( BuiltinMaterialValues, RhoFiniteAndPositiveOnTheHalfKelvinGrid )
{
    MaterialFactory tFactory ;
    Material * tMaterial = tFactory.create_material( GetParam(), 50.0, false ) ;
    const std::string tLabel = GetParam() ;

    if ( ! tMaterial->have( MaterialProperty::rho ) )
    {
        delete tMaterial ;
        GTEST_SKIP() << tLabel << " has no rho" ;
    }

    sweep_public_grid( tLabel, "rho", tMaterial->constant_property( MaterialProperty::T_max ),
        known_defect( tLabel, Surface::Public, "rho" ),
        [ & ]( real T ){ return tMaterial->rho( T ) ; } ) ;

    delete tMaterial ;
}

//------------------------------------------------------------------------------
// the raw laws behind the splines, finite and positive up to T_max
//------------------------------------------------------------------------------

TEST_P( BuiltinMaterialValues, RawLawsFiniteAndPositive )
{
    const std::string tLabel = GetParam() ;
    const PropertySet & tRaw = contract( tLabel ).mRaw ;

    with_raw_probe( tLabel, [ & ]( auto & aProbe )
    {
        const real tTmax = aProbe.constant_property( MaterialProperty::T_max ) ;

        auto tSweep = [ & ]( const bool aPresent, const char * aLaw, auto && aValue )
        {
            if ( ! aPresent ) return ;

            sweep_raw_law( tLabel, aLaw, tTmax, known_defect( tLabel, Surface::Raw, aLaw ), aValue ) ;
        } ;

        tSweep( tRaw.mCp,     "cp",     [ & ]( real T ){ return aProbe.cp_custom( T ) ; } ) ;
        tSweep( tRaw.mLambda, "lambda", [ & ]( real T ){ return aProbe.lambda_custom( T ) ; } ) ;
        tSweep( tRaw.mRho,    "rho",    [ & ]( real T ){ return aProbe.rho_custom( T ) ; } ) ;
        tSweep( tRaw.mDebye,  "debye",  [ & ]( real T ){ return aProbe.debye_custom( T ) ; } ) ;
    } ) ;
}

INSTANTIATE_TEST_SUITE_P(
    Builtin,
    BuiltinMaterialValues,
    ::testing::ValuesIn( gBuiltinLabels ),
    []( const ::testing::TestParamInfo< const char * > & aInfo )
    {
        return std::string( aInfo.param ) ;
    } ) ;

//------------------------------------------------------------------------------
// the Magnesia splines between their knots
//------------------------------------------------------------------------------

// both raw laws vanish at 0 K and rise steeply; cubic pieces between 4 K knots can undershoot
TEST( MagnesiaSplines, MagnesiaLambdaAndCpPositiveBetweenKnots )
{
    RawProbe< belfem::material::Magnesia > tProbe ;

    const real tTop = 20.0 ;

    check_spline_positive_below( tProbe.spline( MaterialProperty::lambda ), "magnesia lambda", tTop,
        [ & ]( real T ){ return tProbe.lambda( T ) ; } ) ;

    check_spline_positive_below( tProbe.spline( MaterialProperty::cp ), "magnesia cp", tTop,
        [ & ]( real T ){ return tProbe.cp( T ) ; } ) ;
}

//------------------------------------------------------------------------------
// the Hastelloy resistivity switch
//------------------------------------------------------------------------------

// the quartic is anchored at T0 = exp( x* ), x* the root of the log-log fit's derivative:
// quartic below T0, fit above, continuous across T0 and x*
TEST( HastelloyResistivity, HastelloyRhoSwitchIsTheLogSpaceRoot )
{
    RawProbe< belfem::material::HastelloyC276 > tProbe ;

    // the class's log-log fit, against Lu 2008 ( 10.1063/1.2899058 )
    const real tFit[ 5 ] = {   1.93174404699903E-04,
                             - 2.21920482428318E-03,
                             + 1.07884809281212E-02,
                             - 2.40374094654130E-02,
                             - 1.35906507676544E+01 } ;

    real tX = 2.373 ;
    real tF = dpoly( tFit, tX ) ;
    belfem::uint tIteration = 0 ;

    while ( std::abs( tF ) > belfem::BELFEM_EPSILON )
    {
        ASSERT_LT( tIteration++, 100u ) << "Newton on the log-space fit does not converge" ;
        tX -= tF / ddpoly( tFit, tX ) ;
        tF  = dpoly( tFit, tX ) ;
    }

    const real tSwitch = std::exp( tX ) ;
    const real tTmax   = tProbe.constant_property( MaterialProperty::T_max ) ;

    ASSERT_TRUE( std::isfinite( tSwitch ) ) ;
    ASSERT_GT( tX, 0.0 ) ;
    ASSERT_LT( tSwitch, tTmax ) ;

    // documented as the branch above 10.73 K
    EXPECT_NEAR( tSwitch, 10.73, 0.01 ) ;

    // low branch: a ( T - T0 )^4 + c ( T - T0 )^2 + rho( T0 ), anchored to the fit's value and
    // slope, so the branches part slowly; the separation is asserted before the comparison
    const real tA      = 2.42719471085423E-13 ;
    const real tC      = 3.69608432119349E-11 ;
    const real tRho0   = std::exp( poly( tFit, tX ) ) ;
    const real tOffset = 0.5 ;
    const real tMatch  = 1e-9 ;

    auto tLowBranch = [ & ]( const real T )
    {
        const real tShift = T - tSwitch ;
        return ( tA * tShift * tShift + tC ) * tShift * tShift + tRho0 ;
    } ;

    auto tLogBranch = [ & ]( const real T )
    {
        return std::exp( poly( tFit, std::log( T ) ) ) ;
    } ;

    for ( real T : { tSwitch - tOffset, tSwitch + tOffset } )
    {
        ASSERT_GT( std::abs( tLowBranch( T ) - tLogBranch( T ) ) / tRho0, tMatch )
            << "the two branches are within the match tolerance at T = " << T
            << " K, so the comparison there decides nothing" ;
    }

    EXPECT_NEAR( tProbe.rho_custom( tSwitch - tOffset ), tLowBranch( tSwitch - tOffset ), tMatch * tRho0 )
        << "hastelloyc276 raw rho at T = " << tSwitch - tOffset
        << " K is not the low-temperature quartic; the served switch is not exp( x* ) = " << tSwitch << " K" ;

    EXPECT_NEAR( tProbe.rho_custom( tSwitch + tOffset ), tLogBranch( tSwitch + tOffset ), tMatch * tRho0 )
        << "hastelloyc276 raw rho at T = " << tSwitch + tOffset
        << " K is not the log-log fit; the served switch is not exp( x* ) = " << tSwitch << " K" ;

    // relative second difference: delta^2 rho'' / rho if smooth, the jump's size otherwise
    const real tDelta = 1e-3 ;

    for ( real T : { tSwitch, tX } )
    {
        const real tCenter = tProbe.rho_custom( T ) ;
        const real tBelow  = tProbe.rho_custom( T - tDelta ) ;
        const real tAbove  = tProbe.rho_custom( T + tDelta ) ;

        ASSERT_TRUE( std::isfinite( tCenter ) && tCenter > 0.0 )
            << "hastelloyc276 raw rho at T = " << T << " K is " << tCenter ;
        ASSERT_TRUE( std::isfinite( tBelow ) && std::isfinite( tAbove ) )
            << "hastelloyc276 raw rho around T = " << T << " K" ;

        const real tKink = std::abs( tAbove - 2.0 * tCenter + tBelow ) / tCenter ;

        EXPECT_LE( tKink, 1e-6 )
            << "hastelloyc276 raw rho has a relative jump of " << tKink
            << " at T = " << T << " K ( x* = " << tX << ", exp( x* ) = " << tSwitch << " )" ;
    }
}

//------------------------------------------------------------------------------
// low-temperature contracts pinned on their own points
//------------------------------------------------------------------------------

// lead cp > 0 at 0.5 to 2 K; the pair ending at 3 K stays in the envelope
TEST( MaterialValueDefects, LeadCpIsPositiveBelowThreeKelvin )
{
    MaterialFactory tFactory ;
    Material * tLead = tFactory.create_material( "lead", 50.0, false ) ;

    for ( real T : { 0.5, 1.0, 1.5, 2.0 } )
    {
        EXPECT_GT( tLead->cp( T ), 0.0 ) << "lead cp at T = " << T << " K" ;
    }

    const real tLower = 2.5 ;
    const real tUpper = 3.0 ;
    const real tStep  = std::abs( std::log( tLead->cp( tUpper ) ) - std::log( tLead->cp( tLower ) ) ) ;

    EXPECT_LE( tStep, gEnvelopeExponent * std::log( tUpper / tLower ) + gEnvelopeOffset )
        << "lead cp |d ln f| = " << tStep << " on the pair ending at T = " << tUpper << " K" ;

    delete tLead ;
}

TEST( MaterialValueDefects, YbcoRawLambdaIsFiniteBelowOneKelvin )
{
    RawProbe< belfem::material::YBCO > tProbe ;

    for ( std::size_t k = 1 ; k <= 20 ; ++k )
    {
        const real T = static_cast< real >( k ) * gRawStep ;
        EXPECT_TRUE( std::isfinite( tProbe.lambda_custom( T ) ) )
            << "ybco raw lambda at T = " << T << " K is " << tProbe.lambda_custom( T ) ;
    }
}

//------------------------------------------------------------------------------
// room-temperature thermal conductivity against the data the fit cites. Disabled: the
// reference values were not read from the cited tables. Built at RRR 50
//------------------------------------------------------------------------------

namespace
{
    // Touloukian et al., Thermophysical Properties of Matter, Vol. 1, pure nickel at 300 K
    constexpr real gNickelLambda300K = 90.7 ;

    // Hust and Lankford 1984, NBSIR 84-3007, at 300 K
    constexpr real gIronLambda300K = 83.2 ;

    constexpr real gLambdaBand = 0.15 ;

    void
    expect_lambda_at_300K( const std::string & aLabel, const real aReference )
    {
        MaterialFactory tFactory ;
        Material * tMaterial = tFactory.create_material( aLabel, 50.0, false ) ;

        const real tModel = tMaterial->lambda( 300.0 ) ;
        const real tDeviation = ( tModel - aReference ) / aReference ;

        EXPECT_LT( std::abs( tDeviation ), gLambdaBand )
            << aLabel << " lambda( 300 K ): model " << tModel << " W/(m K), reference "
            << aReference << " W/(m K), deviation " << 100.0 * tDeviation << " %" ;

        delete tMaterial ;
    }
}

TEST( MaterialValueDefects, DISABLED_NickelLambdaAt300KMatchesTheReference )
{
    expect_lambda_at_300K( "nickel", gNickelLambda300K ) ;
}

TEST( MaterialValueDefects, DISABLED_IronLambdaAt300KMatchesTheReference )
{
    expect_lambda_at_300K( "iron", gIronLambda300K ) ;
}

//------------------------------------------------------------------------------
// the reduced magnetization of nickel, which scales the magnetic resistivity
//------------------------------------------------------------------------------

namespace
{
    struct NickelProbe : public belfem::material::Nickel
    {
        using Nickel::Nickel ;
        using Nickel::compute_mred ;
    };
}

TEST( NickelMagnetization, ReducedMagnetizationMatchesCrangleGoodman )
{
    // fitted to Crangle and Goodman 1971, 10.1098/rspa.1971.0044, Tc = 631 K;
    // m( 600 K ) = 0.47 against the measured 0.45 to 0.50
    const NickelProbe tNickel( 50.0, false ) ;

    const real tTc = tNickel.constant_property( MaterialProperty::Tcurie ) ;

    EXPECT_DOUBLE_EQ( tNickel.compute_mred( 0.0 ), 1.0 ) ;
    EXPECT_NEAR( tNickel.compute_mred( tTc ), 0.0, 1e-12 ) ;
    EXPECT_EQ( tNickel.compute_mred( tTc + 1.0 ), 0.0 ) ;

    // the measured band, and the fitted value inside it
    const real tAt600 = tNickel.compute_mred( 600.0 ) ;
    EXPECT_GE( tAt600, 0.45 ) ;
    EXPECT_LE( tAt600, 0.50 ) ;
    EXPECT_NEAR( tAt600, 0.47, 0.005 ) ;

    real tPrevious = tNickel.compute_mred( 0.0 ) ;
    for ( real T = 10.0; T < tTc; T += 10.0 )
    {
        const real tValue = tNickel.compute_mred( T ) ;
        EXPECT_LE( tValue, tPrevious ) << "T = " << T << " K" ;
        tPrevious = tValue ;
    }
}
