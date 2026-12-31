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
#include <cmath>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>

#include "cl_Element.hpp"
#include "cl_Facet.hpp"
#include "cl_FEM_SideSet.hpp"
#include "cl_Node.hpp"
#include "cl_SideSet.hpp"
#include "support/bar_in_air.hpp"
#include "support/heated_wire.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    const std::string gKey = "boundary conditions\n{\n" ;

    std::string
    with_potential( std::string aDeck, const std::string & aSideSets, const std::string & aFunction )
    {
        return aDeck.insert( aDeck.find( gKey ) + gKey.size(),
            "    dirichlet\n    {\n        sidesets : " + aSideSets + " ;\n        " + aFunction + "\n    }\n" );
    }

    std::string
    with_temperatures( std::string aDeck, const std::string & aConditions )
    {
        aDeck.insert( aDeck.find( gKey ) + gKey.size(), "    thermal\n    {\n" + aConditions + "    }\n    maxwell\n    {\n" );
        return aDeck + "}\n" ;
    }

    std::string
    temperature( const std::string & aSideSet, const std::string & aFunction )
    {
        return "        dirichlet\n        {\n            sideset : " + aSideSet + " ;\n            " + aFunction + "\n        }\n" ;
    }

    const std::string gSine = "type : sine ; period : 8 ms ; amplitude : 10 ;" ;
    const std::string gRamp = "type : ramp ; amplitude : 82 K ; period : 2 ms ; offset : 0 s ;" ;

    // Joule heating is negligible at this current
    std::string
    cooled_bar()
    {
        std::string aDeck = deck( Drive::Current, "bdf1", gTight );
        aDeck.replace( aDeck.find( "amplitude : 30 A" ), 16, "amplitude : 1e-6 A" );
        return with_temperatures( aDeck, temperature( "1", "type : constant ; amplitude : 80 K ;" ) + temperature( "3", gRamp ) );
    }

    real
    ramp( const real aTime )
    {
        return 82.0 * std::min( aTime / 2e-3, 1.0 );
    }

    std::set< mesh::Node * >
    nodes_of( Mesh * aMesh, const std::set< id_t > & aSideSets )
    {
        std::set< mesh::Node * > aNodes ;
        for ( const id_t tID : aSideSets )
        {
            for ( mesh::Facet * tFacet : aMesh->sideset( tID )->facets() )
            {
                for ( uint k = 0; k < tFacet->number_of_nodes(); ++k ) aNodes.insert( tFacet->node( k ) );
            }
        }
        return aNodes ;
    }

    size_t
    num_remote( Mesh * aMesh, const std::set< id_t > & aSideSets )
    {
        std::set< mesh::Node * > tNodes = nodes_of( aMesh, aSideSets );
        for ( const id_t tID : aSideSets )
        {
            for ( mesh::Facet * tFacet : aMesh->sideset( tID )->facets() )
            {
                if ( tFacet->owner() != 0 ) continue ;
                for ( uint k = 0; k < tFacet->number_of_nodes(); ++k ) tNodes.erase( tFacet->node( k ) );
            }
        }
        return tNodes.size();
    }

    // Cut duplicates are excluded because phi jumps by the current across the cut.
    real
    worst( Mesh * aMesh, const std::string & aField, const std::set< id_t > & aSideSets, const real aValue )
    {
        real aWorst = 0.0 ;
        for ( mesh::Node * tNode : nodes_of( aMesh, aSideSets ) )
        {
            if ( aField == "phi" && tNode->is_duplicate() ) continue ;
            const real tDifference = std::abs( aMesh->field_data( aField )( tNode->index() ) - aValue );
            if ( ! std::isfinite( tDifference ) ) return BELFEM_INFINITY ;
            aWorst = std::max( aWorst, tDifference );
        }
        return aWorst ;
    }
}

//------------------------------------------------------------------------------

TEST( DirichletSideSets, AUniformPotentialDoesNotChangeTheField )
{
    const std::set< id_t > tOuter = { 5, 6, 7, 8 };

    for ( const std::string & tExtra : { std::string(), std::string( "        min iterations : 0 ;\n" ) } )
    {
        SCOPED_TRACE( tExtra );
        Vector< real > tH[ 2 ];
        for ( const bool tSine : { false, true } )
        {
            ScratchDir tDir ;
            copy_bar();
            Bar tBar( tDir.write( "input.conf", with_potential( deck( Drive::Current, "bdf2", gTight + tExtra ), "5, 6, 7, 8",
                tSine ? gSine : "type : constant ; amplitude : 0 ;" ) ), Drive::Current );

            for ( const id_t tID : tOuter )
            {
                if ( ! tBar.dofs().sideset_exists( tID ) ) continue ;
                EXPECT_EQ( tBar.dofs().sideset( tID )->domain_type(), DomainType::Dirichlet );
                EXPECT_EQ( tBar.dofs().sideset( tID )->activation_mode(), fem::GroupActivationMode::GeometryOnly );
            }

            for ( uint k = 0; k < 4; ++k )
            {
                tBar.step();
                if ( comm_rank() != 0 ) continue ;
                const real tWanted = tSine ? 10.0 * std::sin( 2.0 * M_PI * tBar.control().time() / 8e-3 ) : 0.0 ;
                EXPECT_LT( worst( tBar.dofs().mesh(), "phi", tOuter, tWanted ), 1e-9 ) << "step " << k ;

                const Vector< real > & tPhi = tBar.dofs().mesh()->field_data( "phi" );
                std::set< mesh::Node * > tFarSide = nodes_of( tBar.dofs().mesh(), tOuter );
                for ( auto tIt = tFarSide.begin(); tIt != tFarSide.end(); ) tIt = ( *tIt )->is_duplicate() ? std::next( tIt ) : tFarSide.erase( tIt );
                EXPECT_GT( tFarSide.size(), 0u );
                EXPECT_NEAR( std::abs( tBar.terminal_current() ), 30.0 * std::sin( 2.0 * M_PI * tBar.control().time() / 40e-3 ), 1e-9 );
                for ( mesh::Node * tNode : tFarSide )
                {
                    const real tJump = tPhi( tNode->index() ) - tPhi( tNode->original()->index() );
                    EXPECT_NEAR( tJump, tBar.terminal_current(), 1e-9 ) << "node " << tNode->id() ;
                }
            }
            if ( comm_rank() == 0 )
            {
                tH[ tSine ] = tBar.dofs().mesh()->field_data( "edge_h" );
                if ( comm_size() > 1 )
                {
                    EXPECT_GT( num_remote( tBar.dofs().mesh(), tOuter ), 0u );
                }
            }
        }
        if ( comm_rank() != 0 ) continue ;

        real tLargest = 0.0, tWorst = 0.0 ;
        EXPECT_EQ( tH[ 0 ].length(), tH[ 1 ].length() );
        for ( index_t i = 0; i < std::min( tH[ 0 ].length(), tH[ 1 ].length() ); ++i )
        {
            tLargest = std::max( tLargest, std::abs( tH[ 0 ]( i ) ) );
            const real tDifference = std::abs( tH[ 1 ]( i ) - tH[ 0 ]( i ) );
            tWorst = std::isfinite( tDifference ) ? std::max( tWorst, tDifference ) : BELFEM_INFINITY ;
        }
        EXPECT_GT( tLargest, 0.0 );
        EXPECT_LT( tWorst, 1e-7 * tLargest );
    }
}

//------------------------------------------------------------------------------

// only the air side of sideset 1 carries the potential
TEST( DirichletSideSets, AnInnerSurfaceHoldsThePotential )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", with_potential( deck( Drive::Current, "bdf1", gTight ), "1", gSine ) ), Drive::Current );
    for ( uint k = 0; k < 2; ++k )
    {
        tBar.step();
        if ( comm_rank() != 0 ) continue ;
        const real tWanted = 10.0 * std::sin( 2.0 * M_PI * tBar.control().time() / 8e-3 );
        uint tCount = 0 ;
        for ( mesh::Node * tNode : tBar.dofs().mesh()->nodes() )
        {
            if ( std::abs( tNode->y() + 1e-3 ) > 1e-9 || std::abs( tNode->x() ) > 1e-3 + 1e-9 || tNode->is_duplicate()
                 || ! tBar.dofs().dof_exists( tBar.dofs().calculate_dof_id( tNode, 0 ) ) ) continue ;
            EXPECT_NEAR( tBar.dofs().mesh()->field_data( "phi" )( tNode->index() ), tWanted, 1e-9 ) << "node " << tNode->id() ;
            ++tCount ;
        }
        EXPECT_EQ( tCount, 5u );
    }
}

//------------------------------------------------------------------------------

TEST( DirichletSideSets, ASymmetryPlaneKeepsItsZero )
{
    ScratchDir tDir ;
    copy_bar();
    std::string tDeck = with_potential( deck( Drive::Current, "bdf1", gTight ), "7", gSine );
    const std::string tTopology = "topology\n{\n" ;
    tDeck.insert( tDeck.find( tTopology ) + tTopology.size(), "    air symmetry\n    {\n        sidesets : 5 ;\n    }\n" );
    Bar tBar( tDir.write( "input.conf", tDeck ), Drive::Current );
    for ( uint k = 0; k < 2; ++k )
    {
        tBar.step();
        if ( comm_rank() != 0 ) continue ;
        EXPECT_LT( worst( tBar.dofs().mesh(), "phi", { 5 }, 0.0 ), 1e-9 );
        EXPECT_LT( worst( tBar.dofs().mesh(), "phi", { 7 }, 10.0 * std::sin( 2.0 * M_PI * tBar.control().time() / 8e-3 ) ), 1e-9 );
    }
}

//------------------------------------------------------------------------------

namespace
{
    std::string
    with_plane( const std::string & aType )
    {
        std::string aDeck = with_potential( deck( Drive::Current, "bdf1", gTight ), "6", gSine );
        const std::string tTopology = "topology\n{\n" ;
        return aDeck.insert( aDeck.find( tTopology ) + tTopology.size(), "    " + aType + "\n    {\n        sidesets : 5 ;\n    }\n" );
    }

    void
    expect_setup_refusal( const std::string & aDeck, const Heat aHeat, const std::string & aText )
    {
        ScratchDir tDir ;
        copy_bar();
        try
        {
            Bar tBar( tDir.write( "input.conf", aDeck ), Drive::Current, aHeat );
            FAIL() << "Setup succeeded. Expected an error containing: " << aText ;
        }
        catch ( const std::runtime_error & aError )
        {
            EXPECT_NE( std::string( aError.what() ).find( aText ), std::string::npos ) << aError.what();
        }
    }
}

// Sidesets 5 and 6 share a corner. Antisymmetry is a natural boundary condition for phi.
TEST( DirichletSideSets, ANaturalConditionGivesWayAtTheCorner )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", with_plane( "air antisymmetry" ) ), Drive::Current );
    tBar.step();
    if ( comm_rank() != 0 ) return ;
    EXPECT_LT( worst( tBar.dofs().mesh(), "phi", { 6 }, 10.0 * std::sin( 2.0 * M_PI * tBar.control().time() / 8e-3 ) ), 1e-9 );
}

TEST( DirichletSideSets, SetupRefusals )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "a setup error aborts all ranks in release builds" ;

    expect_setup_refusal( with_plane( "air symmetry" ), Heat::None, "the symmetry plane on sideset 5 and the Dirichlet condition on sideset 6" );
    expect_setup_refusal( with_temperatures( deck( Drive::Current, "bdf1", gTight ),
        temperature( "7", "type : constant ; amplitude : 80 K ;" ) ), Heat::Coupled, "no facet of sideset 7 has all its nodes" );
    expect_setup_refusal( with_potential( deck( Drive::Current, "bdf1", gTight ), "5, 6@tape", gSine ), Heat::None, "does not support sidesets with @" );

    const std::string tCold = temperature( "1", "type : constant ; amplitude : 80 K ;" );
    expect_setup_refusal( with_temperatures( deck( Drive::Current, "bdf1", gTight ), tCold + temperature( "1", "type : constant ; amplitude : 90 K ;" ) ),
        Heat::Coupled, "sideset 1 ( thermal_dirichlet_1 ) and the Dirichlet condition on sideset 1 ( thermal_dirichlet_2 )" );
    ScratchDir tDir ;
    copy_bar();
    EXPECT_NO_THROW( Bar( tDir.write( "input.conf", with_temperatures( deck( Drive::Current, "bdf1", gTight ),
        tCold + temperature( "1", "type : constant ; amplitude : -193.15 C ;" ) ) ), Drive::Current, Heat::Coupled ) );
}

//------------------------------------------------------------------------------

// The plugin returns 7t + 3.
TEST( DirichletSideSets, AUserFunctionSetsThePotential )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", with_potential( deck( Drive::Current, "bdf1", gTight ), "6",
        "type : userdefined ; file : " BELFEM_TEST_SOURCE_PLUGIN " ; label : TestPluginSource ; units : - ;" ) ), Drive::Current );
    tBar.step();
    if ( comm_rank() != 0 ) return ;
    EXPECT_LT( worst( tBar.dofs().mesh(), "phi", { 6 }, 7.0 * tBar.control().time() + 3.0 ), 1e-9 );
}

TEST( DirichletSideSets, AUserFunctionSetsTheTemperature )
{
    ScratchDir tDir ;
    copy_bar();
    std::string tDeck = deck( Drive::Current, "bdf1", gTight );
    tDeck.replace( tDeck.find( "amplitude : 30 A" ), 16, "amplitude : 1e-6 A" );
    Bar tBar( tDir.write( "input.conf", with_temperatures( tDeck,
        temperature( "1", "type : userdefined ; file : " BELFEM_TEST_SOURCE_PLUGIN " ; label : TestPluginSource ; units : K ;" ) ) ), Drive::Current, Heat::Coupled );
    fem::PhysicalBoundaryCondition * tCondition = tBar.thermal().boundary_conditions()( 0 );
    ASSERT_EQ( tCondition->type(), fem::BoundaryConditionType::Dirichlet );
    tCondition->impose_bc( 0.5 );
    if ( comm_rank() != 0 ) return ;
    EXPECT_EQ( tCondition->dirichlet_dofs().size(), 5u );
    for ( fem::Dof * tDof : tCondition->dirichlet_dofs() ) EXPECT_NEAR( tDof->value(), 6.5, 1e-12 );
}

//------------------------------------------------------------------------------

TEST( DirichletSideSets, TheBarReachesTheLinearProfile )
{
    for ( const Heat tHeat : { Heat::Segregated, Heat::Coupled } )
    {
        SCOPED_TRACE( tHeat == Heat::Segregated ? "segregated" : "coupled" );
        ScratchDir tDir ;
        copy_bar();
        Bar tBar( tDir.write( "input.conf", cooled_bar() ), Drive::Current, tHeat );
        for ( uint k = 0; tBar.control().time() < 24e-3; ++k )
        {
            tBar.step();
            if ( comm_rank() != 0 ) continue ;
            EXPECT_LT( worst( tBar.thermal().mesh(), "T", { 1 }, 80.0 ), 1e-9 ) << "step " << k ;
            EXPECT_LT( worst( tBar.thermal().mesh(), "T", { 3 }, ramp( tBar.control().time() ) ), 1e-9 ) << "step " << k ;
        }
        if ( comm_rank() != 0 ) continue ;

        // The tolerance allows for the temperature dependence of copper's thermal conductivity.
        Mesh * tMesh = tBar.thermal().mesh();
        for ( mesh::Element * tElement : tMesh->block( 1 )->elements() )
        {
            for ( uint k = 0; k < tElement->number_of_nodes(); ++k )
            {
                const mesh::Node * tNode = tElement->node( k );
                EXPECT_NEAR( tMesh->field_data( "T" )( tNode->index() ), 81.0 + 1e3 * tNode->y(), 0.02 ) << "node " << tNode->id();
            }
        }
    }
}

//------------------------------------------------------------------------------

TEST( DirichletSideSets, AResumedRampAgreesWithTheUninterruptedOne )
{
    ScratchDir tDir ;
    copy_bar();
    std::string tText = cooled_bar();
    tText.replace( tText.find( "maximum timestep : 2 ms" ), 23, "maximum timestep : 0.25 ms" );
    const std::string tDeck = tDir.write( "input.conf", tText );

    Vector< real > tFull ;
    real tTime = 0.0 ;
    {
        Bar tBar( tDeck, Drive::Current, Heat::Coupled );
        for ( uint k = 0; k < 3; ++k ) tBar.step();
        EXPECT_LT( tBar.control().time(), 2e-3 );
        tBar.control().save_memdump( "memdump.hdf5" );
        tBar.step();
        tTime = tBar.control().time();
        if ( comm_rank() == 0 ) tFull = tBar.thermal().mesh()->field_data( "T" );
    }
    Bar tBar( tDeck, Drive::Current, Heat::Coupled );
    tBar.step();
    EXPECT_NEAR( tBar.control().time(), tTime, 1e-12 );
    if ( comm_rank() != 0 ) return ;

    EXPECT_LT( worst( tBar.thermal().mesh(), "T", { 3 }, ramp( tBar.control().time() ) ), 1e-9 );
    const Vector< real > & T = tBar.thermal().mesh()->field_data( "T" );
    ASSERT_EQ( T.length(), tFull.length() );
    for ( index_t i = 0; i < T.length(); ++i ) EXPECT_NEAR( T( i ), tFull( i ), 1e-8 );
}

//------------------------------------------------------------------------------

TEST( DirichletSideSets, ARejectedStepLeavesThePotentialRight )
{
    ScratchDir tDir ;
    copy_bar();
    Bar tBar( tDir.write( "input.conf", with_potential( deck( Drive::Voltage, "bdf3",
        gTight + "        max iterations : 6 ;\n", true ), "5, 6, 7, 8", gSine ) ), Drive::Voltage );
    for ( uint k = 0; k < 12; ++k )
    {
        tBar.step();
        if ( comm_rank() != 0 ) continue ;
        EXPECT_LT( worst( tBar.dofs().mesh(), "phi", { 5, 6, 7, 8 }, 10.0 * std::sin( 2.0 * M_PI * tBar.control().time() / 8e-3 ) ), 1e-9 )
            << "step " << k ;
    }
    EXPECT_GT( tBar.mNumRejected, 0u );
}

//------------------------------------------------------------------------------

// Sidesets 1 and 30 are the wire ends on the source and target planes, respectively.
TEST( DirichletSideSets, BothPeriodPlanesHoldTheTemperatureOfOne )
{
    for ( const std::string tCap : { "1", "30" } )
    {
        SCOPED_TRACE( "sideset " + tCap );
        ScratchDir tDir ;
        if ( comm_rank() == 0 )
        {
            std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/periodic_wire_layers_tet4.msh", "wire.msh" );
        }
        comm_barrier();
        HeatedWire tRun( tDir.write( "input.conf", with_temperatures( gHeatedWireDeck,
            temperature( tCap, "type : constant ; amplitude : 85 K ;" ) ) ), 4 );
        tRun.run( 2 );
        if ( comm_rank() != 0 ) continue ;

        uint tNumPlane = 0 ;
        real tLargest = 0.0 ;
        for ( const auto & tEntry : tRun.temperatures() )
        {
            tLargest = std::max( tLargest, std::abs( tEntry.second - 85.0 ) );
            if ( std::get< 2 >( tEntry.first ) != 0 ) continue ;
            EXPECT_NEAR( tEntry.second, 85.0, 1e-9 );
            ++tNumPlane ;
        }
        EXPECT_EQ( tNumPlane, 12u );
        EXPECT_GT( tLargest, 0.1 );
    }
}
