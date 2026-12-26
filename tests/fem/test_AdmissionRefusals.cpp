/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 *
 * The removed 'expk' key is refused by both boundary-condition factories on
 * every source shape. Factories are built from a 'boundary conditions'
 * section without a mesh; on refusal they free what they built.
 *
 * Mu0Band: an h-conductor's constant permeability may differ from mu0 by 1e-6 relative.
 */

#include <gtest/gtest.h>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_InputFile.hpp"
#include "cl_FEM_PhysicalBoundaryCondition.hpp"
#include "cl_MaxwellBoundaryConditionFactory.hpp"
#include "cl_ThermalBoundaryConditionFactory.hpp"
#include "cl_MaxwellFactory.hpp"
#include "constants.hpp"

using namespace belfem;

namespace
{
    // a 'boundary conditions' deck under an absolute temp path, removed on scope exit
    class Deck
    {
        const std::string mPath ;

    public:

        Deck( const std::string & aName, const std::string & aBody ) :
            mPath( ::testing::TempDir() + aName )
        {
            std::ofstream tFile( mPath );
            tFile << "boundary conditions\n{\n" << aBody << "\n}\n";
        }

        Deck( const Deck & ) = delete ;
        Deck( Deck && ) = delete ;
        Deck & operator=( const Deck & ) = delete ;
        Deck & operator=( Deck && ) = delete ;

        ~Deck()
        {
            std::remove( mPath.c_str() );
        }

        const std::string &
        path() const
        {
            return mPath ;
        }
    };

    bool
    contains( const std::string & aText, const std::string & aPart )
    {
        return aText.find( aPart ) != std::string::npos ;
    }

    void
    delete_conditions( Cell< fem::PhysicalBoundaryCondition * > & aConditions )
    {
        for ( fem::PhysicalBoundaryCondition * tBC : aConditions )
        {
            delete tBC ;
        }
        aConditions.clear();
    }

    // the Maxwell factory's refusal message, empty if accepted; only
    // std::runtime_error is caught
    std::string
    maxwell_refusal( const std::string & aName, const std::string & aBody, const uint aNumDimensions = 3 )
    {
        Deck tDeck( aName, aBody );
        InputFile tFile( tDeck.path() );

        try
        {
            fem::MaxwellBoundaryConditionFactory tFactory(
                    tFile.section( "boundary conditions" ), aNumDimensions );
            EXPECT_EQ( tFactory.boundary_conditions().size(), 1u );
            delete_conditions( tFactory.boundary_conditions() );
            return "" ;
        }
        catch ( const std::runtime_error & aError )
        {
            return aError.what();
        }
    }

    // the same for the thermal factory
    std::string
    thermal_refusal( const std::string & aName, const std::string & aBody )
    {
        Deck tDeck( aName, aBody );
        InputFile tFile( tDeck.path() );

        try
        {
            fem::ThermalBoundaryConditionFactory tFactory(
                    tFile.section( "boundary conditions" ) );
            EXPECT_EQ( tFactory.boundary_conditions().size(), 1u );
            delete_conditions( tFactory.boundary_conditions() );
            return "" ;
        }
        catch ( const std::runtime_error & aError )
        {
            return aError.what();
        }
    }

    const char * gExpkRefusal = "no longer accepted" ;

    // one section of type aType on sideset 1. Maxwell cases use a background
    // field: a Maxwell dirichlet section refuses a dimensioned amplitude
    std::string
    bc_section( const std::string & aType,
                const std::string & aShape,
                const bool          aWithExpk )
    {
        return "    " + aType + "\n    {\n        sideset : 1 ;\n" + aShape
             + ( aWithExpk ? "        expk : 99 ;\n" : "" ) + "    }" ;
    }

    std::string
    background( const std::string & aShape, const bool aWithExpk )
    {
        return bc_section( "background",
                           "        direction : 0, 0, 1 ;\n" + aShape, aWithExpk );
    }

    std::string
    dirichlet( const std::string & aShape, const bool aWithExpk )
    {
        return bc_section( "dirichlet", aShape, aWithExpk );
    }

    const std::string gMaxwellSigmoid =
        "        type : sigmoid ;\n        amplitude : 1 A/m ;\n"
        "        period : 1 s ;\n        offset : 0 s ;\n" ;

    const std::string gMaxwellConstant =
        "        type : constant ;\n        amplitude : 1 A/m ;\n" ;

    const std::string gThermalSigmoid =
        "        type : sigmoid ;\n        amplitude : 80 K ;\n"
        "        period : 1 s ;\n        offset : 0 s ;\n" ;

    const std::string gThermalConstant =
        "        type : constant ;\n        amplitude : 80 K ;\n" ;
}

//------------------------------------------------------------------------------
// Maxwell
//------------------------------------------------------------------------------

// refused on every shape, and on a section with no 'type'
TEST( AdmissionRefusals, ExpkOnAMaxwellBcIsRefused )
{
    std::string tMessage = maxwell_refusal( "expk_mx_sigmoid.conf",
                                            background( gMaxwellSigmoid, true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;

    tMessage = maxwell_refusal( "expk_mx_constant.conf",
                                background( gMaxwellConstant, true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;

    tMessage = maxwell_refusal( "expk_mx_untyped.conf", background( "", true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;
}

//------------------------------------------------------------------------------

TEST( AdmissionRefusals, MaxwellBcWithoutExpkStillBuilds )
{
    std::string tMessage = maxwell_refusal( "noexpk_mx_sigmoid.conf",
                                            background( gMaxwellSigmoid, false ) );
    EXPECT_EQ( tMessage, "" );

    tMessage = maxwell_refusal( "noexpk_mx_constant.conf",
                                background( gMaxwellConstant, false ) );
    EXPECT_EQ( tMessage, "" );
}

//------------------------------------------------------------------------------

// the refusal runs over a first condition that already owns its function;
// a leak shows only under valgrind
TEST( AdmissionRefusals, ARefusedSecondMaxwellBcFreesTheFirst )
{
    const std::string tMessage = maxwell_refusal( "expk_mx_second.conf",
        background( gMaxwellConstant, false ) + "\n" + background( gMaxwellSigmoid, true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;
}

//------------------------------------------------------------------------------

TEST( AdmissionRefusals, ABackgroundFieldOutOfThePlaneIsRefusedIn2D )
{
    const std::string tShape = "        type : constant ;\n        amplitude : 1 A/m ;\n" ;
    const std::string tOut   = bc_section( "background", "        direction : 1, 0, 1 ;\n" + tShape, false );
    const std::string tTilt  = bc_section( "background", "        direction : 1, 0, 0.5 ;\n" + tShape, false );
    const std::string tWord  = bc_section( "background", "        direction : 1, x, 0 ;\n" + tShape, false );
    const std::string tIn    = bc_section( "background", "        direction : 1, 1, 0 ;\n" + tShape, false );
    const std::string tShort = bc_section( "background", "        direction : 1, 1 ;\n" + tShape, false );

    std::string tMessage = maxwell_refusal( "bg_out_2d.conf", tOut, 2 );
    EXPECT_TRUE( contains( tMessage, "must lie in the plane" ) ) << tMessage ;
    tMessage = maxwell_refusal( "bg_tilt_2d.conf", tTilt, 2 );
    EXPECT_TRUE( contains( tMessage, "must lie in the plane" ) ) << tMessage ;
    tMessage = maxwell_refusal( "bg_word_2d.conf", tWord, 2 );
    EXPECT_TRUE( contains( tMessage, "is not a finite number" ) ) << tMessage ;
    EXPECT_EQ( maxwell_refusal( "bg_out_3d.conf", tOut, 3 ), "" );
    EXPECT_EQ( maxwell_refusal( "bg_in_2d.conf", tIn, 2 ), "" );
    tMessage = maxwell_refusal( "bg_short_2d.conf", tShort, 2 );
    EXPECT_TRUE( contains( tMessage, "needs three components" ) ) << tMessage ;
}

//------------------------------------------------------------------------------
// thermal
//------------------------------------------------------------------------------

TEST( AdmissionRefusals, ExpkOnAThermalBcIsRefused )
{
    std::string tMessage = thermal_refusal( "expk_th_sigmoid.conf",
                                            dirichlet( gThermalSigmoid, true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;

    tMessage = thermal_refusal( "expk_th_constant.conf",
                                dirichlet( gThermalConstant, true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;

    tMessage = thermal_refusal( "expk_th_untyped.conf", dirichlet( "", true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;
}

//------------------------------------------------------------------------------

TEST( AdmissionRefusals, ThermalBcWithoutExpkStillBuilds )
{
    std::string tMessage = thermal_refusal( "noexpk_th_sigmoid.conf",
                                            dirichlet( gThermalSigmoid, false ) );
    EXPECT_EQ( tMessage, "" );

    tMessage = thermal_refusal( "noexpk_th_constant.conf",
                                dirichlet( gThermalConstant, false ) );
    EXPECT_EQ( tMessage, "" );
}

//------------------------------------------------------------------------------

// the thermal twin of ARefusedSecondMaxwellBcFreesTheFirst
TEST( AdmissionRefusals, ARefusedSecondThermalBcFreesTheFirst )
{
    const std::string tMessage = thermal_refusal( "expk_th_second.conf",
        dirichlet( gThermalConstant, false ) + "\n" + dirichlet( gThermalSigmoid, true ) );
    EXPECT_TRUE( contains( tMessage, gExpkRefusal ) ) << tMessage ;
}

//------------------------------------------------------------------------------

TEST( Mu0Band, RoundedMu0IsAdmittedAndARealSusceptibilityIsNot )
{
    using belfem::fem::MaxwellFactory ;
    const belfem::real tMu0 = belfem::constant::mu0 ;

    EXPECT_TRUE( MaxwellFactory::mu_is_mu0( tMu0 ) );
    EXPECT_TRUE( MaxwellFactory::mu_is_mu0( 4.0e-7 * belfem::constant::pi ) ) << "the pre-2019 exact value" ;
    EXPECT_TRUE( MaxwellFactory::mu_is_mu0( 1.256637e-6 ) ) << "seven significant digits" ;

    EXPECT_FALSE( MaxwellFactory::mu_is_mu0( 1.25664e-6 ) ) << "six significant digits" ;
    EXPECT_FALSE( MaxwellFactory::mu_is_mu0( 1.2566e-6 ) ) << "five significant digits" ;
    EXPECT_FALSE( MaxwellFactory::mu_is_mu0( tMu0 * ( 1.0 - 1.0e-5 ) ) ) << "copper's susceptibility" ;
    EXPECT_FALSE( MaxwellFactory::mu_is_mu0( 1000.0 * tMu0 ) );
    EXPECT_FALSE( MaxwellFactory::mu_is_mu0( BELFEM_QUIET_NAN ) );
}
