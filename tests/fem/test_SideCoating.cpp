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
#include <chrono>
#include <set>
#include <tuple>

#include "cl_Block.hpp"
#include "cl_Element.hpp"
#include "cl_Facet.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_Material.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_SideSet.hpp"
#include "cl_ThinShell.hpp"
#include "fn_mesh_config_tag.hpp"
#include "cl_FEM_Calculator.hpp"
#include "cl_FEM_Element.hpp"
#include "hdf5_tools.hpp"
#include "support/side_coating.hpp"
#include "support/steady_current.hpp"

#ifdef BELFEM_HDF5

using namespace belfem;
using namespace belfem::test;

namespace
{
    struct Count
    {
        uint mEdges = 0 ;
        uint mRims  = 0 ;   // stations
        uint mCuts  = 0 ;   // stations with a cut unknown
    };

    Count
    check_tied( Mesh * aMesh, fem::DofManager * aField )
    {
        std::set< id_t > tCuts ;
        for ( mesh::Node * tNode : aField->iwg()->abstract_nodes() )
        {
            tCuts.insert( aField->calculate_dof_id( tNode, aField->iwg()->doftype( "phi" ) ) );
        }

        Count aCount ;
        for ( mesh::ThinShell * tShell : aMesh->thin_shells() )
        {
            std::set< mesh::Edge * > tCoveredSides ;
            for ( mesh::Block * tBlock : tShell->side_connector_blocks() )
            {
                const uint tOuter = tBlock->domain_type() == DomainType::RightCoating ? 0 : 1 ;
                for ( mesh::Element * tElement : tBlock->elements() )
                {
                    for ( uint e=tOuter; e<4; e+=2 )
                    {
                        mesh::Edge * tEdge = tElement->edge( e );
                        if ( ! tCoveredSides.insert( tEdge ).second ) continue ;

                        EXPECT_TRUE( tEdge->is_hanging() ) << "edge " << tEdge->id() ;
                        if ( ! tEdge->is_hanging() ) return aCount ;
                        EXPECT_EQ( tEdge->source( 0 )->entity_type(), EntityType::EDGE );
                        if ( tEdge->source( 0 )->entity_type() != EntityType::EDGE ) return aCount ;

                        mesh::Edge * tRim = static_cast< mesh::Edge * >( tEdge->source( 0 ) );
                        expect_equal( row( aField, tEdge ), row( aField, tRim ), tEdge->id() );

                        // 43 um of layers and 20 um of wall; the next station is 1 mm away
                        for ( uint k=0; k<2; ++k )
                        {
                            const mesh::Node * tA = tEdge->node( k );
                            const mesh::Node * tB = tRim->node( k );
                            EXPECT_LT( std::hypot( tA->x() - tB->x(), tA->y() - tB->y(), tA->z() - tB->z() ), 70e-6 )
                                << "edge " << tEdge->id() ;
                        }
                    }
                }
            }
            aCount.mEdges += tCoveredSides.size();

            for ( mesh::SideSet * tSeam : tShell->side_connector_sidesets() )
            {
                for ( mesh::Facet * tFacet : tSeam->facets() )
                {
                    if ( tFacet->master()->block_id() != tShell->blocks().last()->id() ) continue ;

                    const Row tTop = row( aField, tFacet->slave()->edge( 2 ) );
                    expect_equal( tTop, row( aField, tFacet->slave()->edge( 3 ) ), tFacet->id() );

                    ++aCount.mRims ;
                    for ( const auto & tEntry : tTop )
                    {
                        if ( tCuts.count( tEntry.first ) > 0 )
                        {
                            ++aCount.mCuts ;
                            break ;
                        }
                    }
                }
            }
        }
        return aCount ;
    }

    struct CoatedCase
    {
        fem::MaxwellFactory mFactory ;
        std::shared_ptr< fem::Kernel > mKernel ;

        explicit CoatedCase( const std::string & aDeck ) :
            mFactory( aDeck ), mKernel( mFactory.create_magnetic_kernel() ) {}

        Mesh * mesh() { return mFactory.mesh(); }
        Count check() { return check_tied( this->mesh(), mKernel->dofmgr() ); }
    };

    struct Transfer : Steady
    {
        real mRho     = BELFEM_QUIET_NAN ;
        real mLeft    = 0.0 ;                // current in the wall at the lower face of the buffer
        real mRight   = 0.0 ;
    };

    // circulation along +z
    real
    circulation( fem::DofManager * aField, mesh::Edge * aEdge )
    {
        real aValue = 0.0 ;
        for ( const auto & tEntry : row( aField, aEdge ) )
        {
            aValue += tEntry.second * aField->dof( tEntry.first )->value();
        }
        return aEdge->node( 1 )->z() > aEdge->node( 0 )->z() ? aValue : -aValue ;
    }

    // 1 A from the lower to the upper lead, steady
    Transfer
    transfer( const std::string & aDeck )
    {
        fem::MaxwellFactory tFactory( aDeck );
        auto tKernel = tFactory.create_magnetic_kernel();

        Transfer aTransfer ;
        static_cast< Steady & >( aTransfer ) = run_steady( tFactory, tKernel.get() );

        Mesh * tMesh = tKernel->mesh();
        for ( mesh::Block * tBlock : tMesh->thin_shells()( 0 )->side_connector_blocks() )
        {
            const bool tIsRight = tBlock->domain_type() == DomainType::RightCoating ;
            for ( mesh::Element * tElement : tBlock->elements() )
            {
                const id_t tMaster = tMesh->facet( tElement->id() + 1 )->master()->block_id();
                if ( tMesh->block( tMaster )->domain_type() != DomainType::Buffer ) continue ;

                real & tCurrent = tElement->node( 0 )->x() < 0.0 ? aTransfer.mLeft : aTransfer.mRight ;
                tCurrent += circulation( tKernel->dofmgr(), tElement->edge( tIsRight ? 0 : 1 ) )
                          - circulation( tKernel->dofmgr(), tElement->edge( tIsRight ? 1 : 0 ) );
            }
        }
        aTransfer.mRho = tKernel->dofmgr()->block( 3 )->material()->rho( gTbulk );
        return aTransfer ;
    }
}

//------------------------------------------------------------------------------

TEST( SideCoating, OuterEdgesHangOnTheRimByDefault )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    for ( const real tTwist : { 0.0, 0.8 } )
    {
        SCOPED_TRACE( tTwist );
        ScratchDir tDir ;
        tDir.write( "box.msh", box_mesh( tTwist, false ) );
        const std::string tDeck = tDir.write( "input.conf", coated( gDeck ) );

        for ( const bool tFresh : { true, false } )
        {
            SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );

            // with a resolution of one second, the file time can hide a rewrite
            if ( ! tFresh ) backdate( "box.bfm" );
            const auto tWritten = tFresh ? std::filesystem::file_time_type() :
                std::filesystem::last_write_time( "box.bfm" );

            CoatedCase tSetup( tDeck );
            const Count tCount = tSetup.check();
            EXPECT_EQ( tCount.mRims, 8u );
            EXPECT_EQ( tCount.mEdges, gNumLevels * tCount.mRims );

            // a rim without a cut cannot tell the original nodes from the right sources
            EXPECT_EQ( tCount.mCuts, 2u );

            if ( ! tFresh )
            {
                EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten );
            }
        }

        CoatingGuard tGuard( false );
        backdate( "box.bfm" );
        const auto tWritten = std::filesystem::last_write_time( "box.bfm" );
        CoatedCase tSetup( tDeck );
        EXPECT_EQ( mesh::coating_trace( tSetup.mesh() ), mesh::CoatingTrace::Free );
        EXPECT_NE( std::filesystem::last_write_time( "box.bfm" ), tWritten );
    }
}

TEST( SideCoating, WallsAreTiedWithAGhost )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    tDir.write( "box.msh", box_mesh( 0.0, false ) );
    std::string tDeck = coated( gDeck );
    replace( tDeck, "        tolerance : 1e-10 ;\n",
             "        tolerance : 1e-10 ;\n"
             "        nitsche ghost penalty\n        {\n            eta : 4 ;\n            k_reg : 1e-3 Ohm ;\n        }\n" );
    // a ghost splits the interface of two different metals
    replace( tDeck, "copper : 2 mum", "silver : 2 mum" );
    replace( tDeck, "materials\n{\n",
             "materials\n{\n    silver\n    {\n        builtin : silver ;\n        RRR : 10 ;\n    }\n" );
    tDir.write( "input.conf", tDeck );

    CoatingGuard tGuard( true );
    CoatedCase tSetup( "input.conf" );
    const Count tCount = tSetup.check();
    EXPECT_EQ( tCount.mRims, 8u );
    EXPECT_EQ( tCount.mEdges, ( gNumLevels + 1 ) * tCount.mRims );
}

TEST( SideCoating, WallsAreTiedOnSolder )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/periodic_soldered_tapes_tet4.msh", "box.msh" );
    const std::string tDeck = tDir.write( "input.conf", coated( soldered_deck() ) );

    CoatingGuard tGuard( true );
    for ( const bool tFresh : { true, false } )
    {
        SCOPED_TRACE( tFresh ? "fresh mesh" : "saved mesh" );
        CoatedCase tSetup( tDeck );
        mesh::ThinShell * tShell = tSetup.mesh()->thin_shells()( 0 );
        EXPECT_EQ( tShell->side_connector_blocks().size(), 2u );
        EXPECT_EQ( tShell->side_connector_sidesets().size(), 4u );
        for ( mesh::SideSet * tSeam : tShell->side_connector_sidesets() )
        {
            for ( mesh::Facet * tFacet : tSeam->facets() )
            {
                EXPECT_TRUE( tFacet->element()->has_edges() ) << "facet " << tFacet->id() ;
            }
        }

        // four side curves with three elements each
        const Count tCount = tSetup.check();
        EXPECT_EQ( tCount.mRims, 12u );
        EXPECT_EQ( tCount.mEdges, gNumLevels * tCount.mRims );
    }
}

TEST( SideCoating, WrongTiesAreFound )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    tDir.write( "box.msh", box_mesh( 0.0, false ) );
    const std::string tDeck = tDir.write( "input.conf", coated( gDeck ) );
    CoatingGuard tGuard( true );

    CoatedCase tSetup( tDeck );
    Mesh * tMesh = tSetup.mesh();
    auto tCheck = [ & ]() { return refusal( [ & ]() { mesh::check_coating( tMesh, "box" ); } ); };
    EXPECT_EQ( tCheck(), "" );

    mesh::Block * tBlock = tMesh->thin_shells()( 0 )->side_connector_blocks()( 0 );
    const bool tIsRight  = tBlock->domain_type() == DomainType::RightCoating ;
    mesh::Element * tTop  = tBlock->elements().last();
    mesh::Element * tNext = tBlock->elements()( tBlock->elements().size() - 2 );
    mesh::Edge * tOuter = tTop->edge( tIsRight ? 2 : 3 );
    mesh::Edge * tInner = tTop->edge( tIsRight ? 3 : 2 );

    auto tHang = [ & ]( mesh::Edge * aEdge, mesh::Basis * aSource, const real aWeight )
    {
        aEdge->reset_source_container();
        aEdge->allocate_source_container( 1 );
        aEdge->add_source( aSource, aWeight );
    };
    mesh::Basis * tRim = tOuter->source( 0 );

    tHang( tOuter, tNext->edge( tIsRight ? 2 : 3 )->source( 0 ), 1.0 );
    EXPECT_EQ( mesh::coating_trace( tMesh ), mesh::CoatingTrace::Other );
    EXPECT_NE( tCheck().find( "not tied" ), std::string::npos );

    tHang( tOuter, tRim, -1.0 );
    EXPECT_EQ( mesh::coating_trace( tMesh ), mesh::CoatingTrace::Other );

    tOuter->reset_source_container();
    EXPECT_EQ( mesh::coating_trace( tMesh ), mesh::CoatingTrace::Other );

    tHang( tOuter, tRim, 1.0 );
    EXPECT_EQ( tCheck(), "" );
    mesh::Basis * tTopRim = tInner->source( 0 );
    tHang( tInner, tNext->edge( tIsRight ? 3 : 2 )->source( 0 ), 1.0 );
    EXPECT_NE( tCheck().find( "two values" ), std::string::npos );
    tHang( tInner, tTopRim, -1.0 );
    EXPECT_NE( tCheck().find( "two values" ), std::string::npos );

    ASSERT_GT( tMesh->abstract_nodes().size(), 0u );
    tInner->reset_source_container();
    tInner->allocate_source_container( 2 );
    tInner->add_source( tTopRim, 1.0 );
    tInner->add_source( tMesh->abstract_nodes()( 0 ), 1.0 );
    EXPECT_NE( tCheck().find( "two values" ), std::string::npos );

    tHang( tInner, tTopRim, 1.0 );
    EXPECT_EQ( tCheck(), "" );
}

TEST( SideCoating, AnInvalidWeightStaysInTheRow )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    tDir.write( "box.msh", box_mesh( 0.0, false ) );
    CoatingGuard tGuard( true );
    CoatedCase tSetup( tDir.write( "input.conf", coated( gDeck ) ) );

    mesh::Block * tBlock = tSetup.mesh()->thin_shells()( 0 )->side_connector_blocks()( 0 );
    mesh::Edge * tOuter  = tBlock->elements()( 0 )->edge( tBlock->domain_type() == DomainType::RightCoating ? 0 : 1 );
    fem::DofManager * tField = tSetup.mKernel->dofmgr();
    fem::Dof * tDof    = tField->dof( tField->calculate_dof_id( tOuter, tField->iwg()->doftype( "edge_h" ) ) );
    fem::Dof * tSource = tDof->source( 0 );
    tDof->reset_sources();
    tDof->set_source( tSource, BELFEM_QUIET_NAN );
    const Row tRow = row( tField, tOuter );
    ASSERT_EQ( tRow.count( tSource->id() ), 1u );
    EXPECT_TRUE( std::isnan( tRow.at( tSource->id() ) ) );
}

TEST( SideCoating, WallReadsTheFieldOfItsLayer )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    struct Case { std::string mMesh ; std::string mDeck ; };
    std::ifstream tFile( std::string( BELFEM_TEST_MESHES ) + "/periodic_soldered_tapes_tet4.msh" );
    std::ostringstream tSoldered ;
    tSoldered << tFile.rdbuf();
    const Case tCases[] = { { box_mesh( 0.0, false ), coated( gDeck ) }, { box_mesh( 0.0, true ), coated( gDeck ) },
                            { tSoldered.str(), coated( soldered_deck() ) } };

    std::set< std::tuple< bool, bool, uint > > tCoveredSides ;
    TbulkGuard tBulk ;

    for ( const Case & tCase : tCases )
    {
        ScratchDir tDir ;
        tDir.write( "box.msh", tCase.mMesh );
        CoatedCase tSetup( tDir.write( "input.conf", tCase.mDeck ) );
        Mesh * tMesh = tSetup.mesh();
        run_steady( tSetup.mFactory, tSetup.mKernel.get() );

        // reference: h = - grad phi in the buffer, h = omega ( z, 0, -x ) in the conductors [ A/m ]
        const real tLow[ 2 ] = { 300.0, -700.0 };
        const real tUp[ 2 ]  = { -500.0, 200.0 };
        const real tOmega    = 4.0e5 ;

        Vector< real > & tPhi = tMesh->field_data( "phi" );
        Vector< real > & tH   = tMesh->field_data( "edge_h" );
        tPhi.fill( 0.0 );
        tH.fill( 0.0 );

        for ( mesh::ThinShell * tShell : tMesh->thin_shells() )
        {
            for ( mesh::Block * tBlock : tShell->blocks() )
            {
                for ( mesh::Element * tElement : tBlock->elements() )
                {
                    if ( tBlock->domain_type() == DomainType::Buffer )
                    {
                        for ( uint k=0; k<6; ++k )
                        {
                            const mesh::Node * tNode = tElement->node( k );
                            const real * g = k < 3 ? tLow : tUp ;
                            tPhi( tNode->index() ) = 5.0 + g[ 0 ] * tNode->x() + g[ 1 ] * tNode->z() ;
                        }
                        continue ;
                    }
                    for ( uint e=0; e<6; ++e )
                    {
                        const mesh::Edge * tEdge = tElement->edge( e );
                        const mesh::Node * A = tEdge->node( 0 );
                        const mesh::Node * B = tEdge->node( 1 );
                        tH( tEdge->index() ) = 0.5 * tOmega * (
                              ( A->z() + B->z() ) * ( B->x() - A->x() )
                            - ( A->x() + B->x() ) * ( B->z() - A->z() ) );
                    }
                }
            }
        }

        for ( mesh::ThinShell * tShell : tMesh->thin_shells() )
        {
            for ( mesh::Block * tMeshBlock : tShell->side_connector_blocks() )
            {
                fem::Block * tWall = tSetup.mKernel->dofmgr()->block( tMeshBlock->id() );
                fem::Calculator * tCalc = tWall->calculator();
                const bool tIsRight = tMeshBlock->domain_type() == DomainType::RightCoating ;
                const Matrix< real > & tPoints = tCalc->integration()->points();

                for ( fem::Element * tElement : tWall->elements() )
                {
                    const id_t tMaster = tElement->reference()->element()->block_id();
                    const bool tIsBuffer = tMesh->block( tMaster )->domain_type() == DomainType::Buffer ;
                    tCoveredSides.insert( { tIsRight, tIsBuffer, tElement->facet()->index_on_master() } );

                    const mesh::Node * tA = tElement->element()->node( tIsRight ? 3 : 0 );
                    const mesh::Node * tB = tElement->element()->node( tIsRight ? 2 : 1 );

                    tCalc->link( tElement );
                    for ( uint k=0; k<tPoints.n_cols(); ++k )
                    {
                        const real tPsi  = tPoints( 0, k );
                        const real tZeta = tPoints( 2, k );
                        const real tX = 0.5 * ( ( 1.0 - tPsi ) * tA->x() + ( 1.0 + tPsi ) * tB->x() );
                        const real tZ = 0.5 * ( ( 1.0 - tPsi ) * tA->z() + ( 1.0 + tPsi ) * tB->z() );

                        // the normals of both walls are parallel to x
                        const real tExpected = tIsBuffer ?
                            -0.5 * ( ( 1.0 - tZeta ) * tLow[ 0 ] + ( 1.0 + tZeta ) * tUp[ 0 ] ) :
                            tOmega * tZ ;
                        EXPECT_NEAR( tCalc->maxwell()->compute_h( k )( 0 ), tExpected, 1e-6 * tOmega * 1e-3 )
                            << "wall " << tElement->id() << " at x = " << tX << ", z = " << tZ
                            << ( tIsBuffer ? ", buffer" : ", copper" )
                            << ", side " << tElement->facet()->index_on_master() ;
                    }
                }
            }
        }
    }
    EXPECT_EQ( tCoveredSides.size(), 12u );
}

TEST( SideCoating, TransferVoltageAgainstWidth )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/tape_between_leads_tet4.msh", "box.msh" );
    TbulkGuard tBulk ;

    // exact minimum of the bilinear wall energy, 20 / 1 / 20 um, inner values 1, 0, 0, 1, outer free or 1
    struct Case { const char * mWidth ; bool mTie ; real mLoss ; real mCopper ; };
    const Case tCases[] = { {  "5", false, 0.42914747, 0.13824885 }, {  "5", true, 3.03333333, 1.0 },
                            { "10", false, 0.63823529, 0.35294118 }, { "10", true, 1.76666667, 1.0 },
                            { "20", false, 0.81730769, 0.57692308 }, { "20", true, 1.38333333, 1.0 } };

    const real tCurrent = 1.0 ;   // A
    const real tLength  = 1e-3 ;  // m

    // Subtracting the first case cancels the nearly constant voltage across the leads.
    real tOrigin = 0.0 ;
    for ( const Case & tCase : tCases )
    {
        SCOPED_TRACE( std::string( tCase.mWidth ) + ( tCase.mTie ? " um, tied" : " um, free" ) );
        const std::string tDeck = tDir.write( "input.conf", lead_deck( tCase.mWidth ) );
        CoatingGuard tGuard( tCase.mTie );
        const Transfer tResult = transfer( tDeck );

        ASSERT_TRUE( std::isfinite( tResult.mVoltage ) );
        ASSERT_GT( tResult.mRho, 0.0 );
        EXPECT_LT( std::abs( tResult.mDrift ), 1e-6 * tResult.mVoltage );

        // the mesh has no mirror symmetry, so the halves differ slightly
        EXPECT_NEAR( std::abs( tResult.mLeft  ), 0.5 * tCase.mCopper * tCurrent, 5e-3 );
        EXPECT_NEAR( std::abs( tResult.mRight ), 0.5 * tCase.mCopper * tCurrent, 5e-3 );
        EXPECT_NEAR( std::abs( tResult.mLeft - tResult.mRight ), tCase.mCopper * tCurrent, 1e-3 );

        if ( & tCase == tCases )
        {
            tOrigin = tResult.mVoltage ;
            continue ;
        }
        const real tExpected = tResult.mRho * tCurrent / ( 2.0 * tLength ) * ( tCase.mLoss - tCases[ 0 ].mLoss );
        EXPECT_NEAR( tResult.mVoltage - tOrigin, tExpected, 1e-3 * tExpected );
    }
}

TEST( SideCoating, FilesWithAnotherTieAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    for ( const bool tTie : { true, false } )
    {
        SCOPED_TRACE( tTie );
        ScratchDir tDir ;
        tDir.write( "box.msh", box_mesh( 0.0, false ) );
        const std::string tDeck = tDir.write( "input.conf", coated( without_buffer( gDeck ) ) );
        std::string tNamesBfm = coated( without_buffer( gDeck ) );
        tNamesBfm.replace( tNamesBfm.find( "box.msh" ), 7, "box.bfm" );
        const std::string tBfmDeck = tDir.write( "bfm.conf", tNamesBfm );
        {
            CoatingGuard tGuard( tTie );
            fem::MaxwellFactory tFactory( tDeck );
            auto tKernel  = tFactory.create_magnetic_kernel();
            auto tControl = tFactory.create_controller();
            tControl->initialize_timestep();
            tControl->finalize( false );
            tControl->save_memdump( "new.hdf5" );
            EXPECT_EQ( refusal( [ & ]() { tControl->load_memdump( "new.hdf5" ); } ), "" );
            EXPECT_EQ( refusal( [ & ]() { fem::MaxwellFactory tOther( tBfmDeck ); } ), "" );

            hid_t tFile = H5Fopen( "new.hdf5", H5F_ACC_RDWR, H5P_DEFAULT );
            if ( tTie )
            {
                ASSERT_GE( H5Ldelete( tFile, "meta/coating_tied", H5P_DEFAULT ), 0 );
            }
            else
            {
                hid_t  tGroup  = H5Gopen2( tFile, "meta", H5P_DEFAULT );
                herr_t tStatus = 0 ;
                hdf5::save_scalar_to_file( tGroup, "coating_tied", ( uint ) 1, tStatus );
                H5Gclose( tGroup );
            }
            H5Fclose( tFile );
            EXPECT_NE( refusal( [ & ]() { tControl->load_memdump( "new.hdf5" ); } ).find( "tie of the coating walls" ),
                       std::string::npos );
        }
        CoatingGuard tGuard( ! tTie );
        EXPECT_NE( refusal( [ & ]() { fem::MaxwellFactory tOther( tBfmDeck ); } ).find( "coating walls" ),
                   std::string::npos );
    }
}

TEST( SideCoating, DumpsWithAnotherWidthAreRefused )
{
    if ( ! can_run() ) GTEST_SKIP() << "needs MUMPS and one rank" ;

    TbulkGuard tBulk ;
    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/tape_between_leads_tet4.msh", "box.msh" );
    const std::string tDeck = tDir.write( "input.conf", lead_deck( "20" ) );
    {
        fem::MaxwellFactory tFactory( tDeck );
        auto tKernel  = tFactory.create_magnetic_kernel();
        auto tControl = tFactory.create_controller();
        tControl->initialize_timestep();
        tControl->finalize( false );
        tControl->save_memdump( "new.hdf5" );
    }
    auto tRestart = [ & ]( const std::string & aDeck )
    {
        return refusal( [ & ]()
        {
            fem::MaxwellFactory tFactory( aDeck );
            auto tKernel = tFactory.create_magnetic_kernel();
            tFactory.create_controller()->load_memdump( "new.hdf5" );
        } );
    };
    const auto tWritten = backdate( "box.bfm" );
    EXPECT_EQ( tRestart( tDeck ), "" );
    EXPECT_EQ( std::filesystem::last_write_time( "box.bfm" ), tWritten ) << "the mesh was rebuilt" ;
    EXPECT_NE( tRestart( tDir.write( "wide.conf", lead_deck( "40" ) ) ).find( "coating widths" ), std::string::npos );
}

TEST( SideCoating, TheTagNeedsACoatedTape )
{
    ScratchDir tDir ;
    InputFile tBare( tDir.write( "bare.conf", gDeck ) );
    InputFile tCoated( tDir.write( "coated.conf", coated( gDeck ) ) );

    const string tLine = "coating.outer = tied" ;

    const string tBareText = fem::maxwell::mesh_config_text( tBare );
    EXPECT_EQ( tBareText.find( tLine ), string::npos );
    EXPECT_NE( fem::maxwell::mesh_config_text( tCoated ).find( tLine ), string::npos );

    CoatingGuard tGuard( false );
    EXPECT_EQ( fem::maxwell::mesh_config_text( tBare ), tBareText );
    EXPECT_EQ( fem::maxwell::mesh_config_text( tCoated ).find( tLine ), string::npos );
}

#endif // BELFEM_HDF5
