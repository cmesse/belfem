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
 * get_id_groups keeps brackets: one bracket is one group, outside a bracket
 * every id ( each member of an a:b range too ) is its own group, so "42:48" is
 * seven groups and "[42:48]" one; each group becomes one condition. get_ids
 * returns one flat list. Both keep deck word order and sort ranges ascending.
 */

#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_InputFile.hpp"

using namespace belfem ;

namespace
{
    // a deck in the test temp directory at an absolute path, removed on scope exit
    struct Deck
    {
        std::string mPath ;

        explicit Deck( const std::string & aBody ) :
            mPath( ::testing::TempDir() + "test_input_section_"
                + ::testing::UnitTest::GetInstance()->current_test_info()->name()
                + ".conf" )
        {
            std::ofstream tFile( mPath );
            tFile << "test\n{\n" << aBody << "}\n" ;
        }

        ~Deck()
        {
            std::remove( mPath.c_str() );
        }
    };

    const std::string gDeckBody =
        "    a : 42:48 ;\n"
        "    b : [42:48] ;\n"
        "    c : 3, 1, [7, 5], 48:42 ;\n"
        "    d : x, 1 ;\n" ;

    void
    expect_groups( const Cell< Cell< id_t > > & aGroups,
                   const Cell< Cell< id_t > > & aExpected )
    {
        ASSERT_EQ( aGroups.size(), aExpected.size() );
        for ( index_t g = 0; g < aGroups.size(); ++g )
        {
            ASSERT_EQ( aGroups( g ).size(), aExpected( g ).size() ) << "group " << g ;
            for ( index_t k = 0; k < aGroups( g ).size(); ++k )
            {
                EXPECT_EQ( aGroups( g )( k ), aExpected( g )( k ) )
                    << "group " << g << ", entry " << k ;
            }
        }
    }

    void
    expect_ids( const Vector< id_t > & aIDs, const Cell< id_t > & aExpected )
    {
        ASSERT_EQ( aIDs.length(), aExpected.size() );
        for ( index_t k = 0; k < aIDs.length(); ++k )
        {
            EXPECT_EQ( aIDs( k ), aExpected( k ) ) << "entry " << k ;
        }
    }

    // requires a std::runtime_error whose what() carries both fragments
    template< typename F >
    void
    expect_refusal( F && aCall,
        const std::string & aFirst, const std::string & aSecond )
    {
        bool tThrown = false ;
        try
        {
            aCall();
        }
        catch( const std::runtime_error & aError )
        {
            tThrown = true ;

            const std::string tMessage( aError.what() );
            EXPECT_NE( tMessage.find( aFirst ), std::string::npos )
                << "message was: " << tMessage ;
            EXPECT_NE( tMessage.find( aSecond ), std::string::npos )
                << "message was: " << tMessage ;
        }
        EXPECT_TRUE( tThrown )
            << "expected a refusal carrying \"" << aFirst
            << "\" and \"" << aSecond << "\"" ;
    }
}

TEST( InputSection, UnbracketedRangeIsOneGroupPerId )
{
    Deck tDeck( gDeckBody );
    InputFile tInput( tDeck.mPath );

    Cell< Cell< id_t > > tGroups ;
    tInput.section( "test" )->get_id_groups( "a", tGroups );

    expect_groups( tGroups, { { 42 }, { 43 }, { 44 }, { 45 }, { 46 }, { 47 }, { 48 } } );
}

TEST( InputSection, BracketedRangeIsOneGroup )
{
    Deck tDeck( gDeckBody );
    InputFile tInput( tDeck.mPath );

    Cell< Cell< id_t > > tGroups ;
    tInput.section( "test" )->get_id_groups( "b", tGroups );

    expect_groups( tGroups, { { 42, 43, 44, 45, 46, 47, 48 } } );
}

TEST( InputSection, GetIdsIgnoresBrackets )
{
    Deck tDeck( gDeckBody );
    InputFile tInput( tDeck.mPath );

    Vector< id_t > tUnbracketed ;
    Vector< id_t > tBracketed ;
    tInput.section( "test" )->get_ids( "a", tUnbracketed );
    tInput.section( "test" )->get_ids( "b", tBracketed );

    expect_ids( tUnbracketed, { 42, 43, 44, 45, 46, 47, 48 } );
    expect_ids( tBracketed,   { 42, 43, 44, 45, 46, 47, 48 } );
}

TEST( InputSection, WordOrderIsKeptAndRangesAreAscending )
{
    Deck tDeck( gDeckBody );
    InputFile tInput( tDeck.mPath );

    Cell< Cell< id_t > > tGroups ;
    tInput.section( "test" )->get_id_groups( "c", tGroups );

    // the bracket keeps its own word order; only a range is sorted
    expect_groups( tGroups,
        { { 3 }, { 1 }, { 7, 5 }, { 42 }, { 43 }, { 44 }, { 45 }, { 46 }, { 47 }, { 48 } } );

    Vector< id_t > tIDs ;
    tInput.section( "test" )->get_ids( "c", tIDs );
    expect_ids( tIDs, { 3, 1, 7, 5, 42, 43, 44, 45, 46, 47, 48 } );
}

TEST( InputSection, NonIntegerIdIsRefused )
{
    Deck tDeck( gDeckBody );
    InputFile tInput( tDeck.mPath );

    const input::Section * tSection = tInput.section( "test" );

    // the bad word comes first: "1, x" would parse as a number with unit x.
    // get_ids names the section type
    expect_refusal( [ & ]()
        {
            Vector< id_t > tIDs ;
            tSection->get_ids( "d", tIDs );
        },
        "Error reading id list in section test", ": x" );

    expect_refusal( [ & ]()
        {
            Cell< Cell< id_t > > tGroups ;
            tSection->get_id_groups( "d", tGroups );
        },
        "Error reading id list", ": x" );
}

TEST( InputSection, TextAfterANumberIsRefusedWhenTheNumberIsRead )
{
    Deck tDeck( "    Phase : 90deg ;\n"
                "    RRR : 2,5 ;\n"
                "    tolerance : 1e-6x ;\n"
                "    order : 2nd ;\n"
                "    load : 50%n ;\n"
                "    direction : 1x, 0, 0 ;\n" );
    InputFile tInput( tDeck.mPath );
    const input::Section * tSection = tInput.section( "test" );

    expect_refusal( [ & ]() { tSection->get_value( "Phase", "rad" ); }, "'Phase'", "'90deg'" );
    expect_refusal( [ & ]() { tSection->get_real( "RRR" ); }, "'RRR' in section ", "'2,5'" );
    expect_refusal( [ & ]() { tSection->get_real( "tolerance" ); }, "->test", "'1e-6x'" );
    expect_refusal( [ & ]() { tSection->get_int( "order" ); }, "'order'", "'2nd'" );
    expect_refusal( [ & ]() { tSection->get_real( "load" ); }, "'load'", "'50%n'" );
    expect_refusal( [ & ]()
        {
            Vector< real > tDirection ;
            tSection->get_reals( "direction", tDirection );
        }, "direction", "'1x'" );
}

TEST( InputSection, TheMessageNamesAllSectionsAndTheSpelling )
{
    Deck tDeck( "    outer : a%n\n    {\n        inner : b\n        {\n            RRR : 2,5 ;\n        }\n    }\n" );
    InputFile tInput( tDeck.mPath );
    const input::Section * tSection = tInput.section( "test" )->section( "outer", "a%n" )->section( "inner", "b" );

    expect_refusal( [ & ]() { tSection->get_real( "RRR" ); },
        "->test->outer:a%n->inner:b : '2,5'", "Write a space before the unit and a point as decimal sign." );
}

TEST( InputSection, NumbersWithASeparateUnitAreRead )
{
    Deck tDeck( "    phase : 90 deg ;\n"
                "    bare : 90 ;\n"
                "    temperature : -196 C ;\n"
                "    thickness : +2.5 mum ;\n" );
    InputFile tInput( tDeck.mPath );
    const input::Section * tSection = tInput.section( "test" );

    EXPECT_NEAR( tSection->get_value( "phase", "rad" ).first, std::acos( 0.0 ), 1e-12 );
    EXPECT_EQ( tSection->get_value( "bare", "rad" ).first, 90.0 );
    EXPECT_NEAR( tSection->get_value( "temperature", "K" ).first, 77.15, 1e-12 );
    EXPECT_NEAR( tSection->get_value( "thickness", "m" ).first, 2.5e-6, 1e-18 );
}

TEST( InputSection, TextThatStartsWithADigitStaysReadableAsText )
{
    Deck tDeck( "    file : 2D_tape.msh ;\n"
                "    ids : 1,2,3 ;\n"
                "    pair : 3 2D ;\n"
                "    signed : 3 -1 ;\n"
                "    point : 3 .5 ;\n"
                "    nan : 3 nan ;\n"
                "    empty : ;\n"
                "    flag ;\n" );
    InputFile tInput( tDeck.mPath );
    const input::Section * tSection = tInput.section( "test" );

    EXPECT_EQ( tSection->get_string( "file" ), "2D_tape.msh" );
    EXPECT_EQ( tSection->get_string( "pair" ), "3 2D" );
    EXPECT_EQ( tSection->get_string( "empty" ), "" );
    EXPECT_TRUE( tSection->get_bool( "flag" ) );
    for ( const char * tKey : { "file", "ids", "pair", "signed", "point", "nan", "empty", "flag" } )
    {
        EXPECT_FALSE( tSection->key_is_real( tKey ) ) << tKey ;
    }

    Vector< id_t > tIDs ;
    tSection->get_ids( "ids", tIDs );
    expect_ids( tIDs, { 1, 2, 3 } );
}

TEST( InputSection, ARepeatedKeyKeepsNothingOfTheFirstValue )
{
    Deck tDeck( "    RRR : 50 ;\n"
                "    RRR : 2,5 ;\n"
                "    n : 2,5 ;\n"
                "    n : 30 ;\n" );
    InputFile tInput( tDeck.mPath );
    const input::Section * tSection = tInput.section( "test" );

    expect_refusal( [ & ]() { tSection->get_real( "RRR" ); }, "'RRR'", "'2,5'" );
    expect_refusal( [ & ]() { tSection->get_value( "RRR", "-" ); }, "'RRR'", "'2,5'" );
    EXPECT_EQ( tSection->get_real( "n" ), 30.0 );
}
