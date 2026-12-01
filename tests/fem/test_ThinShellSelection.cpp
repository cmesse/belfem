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
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "globals.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_Edge.hpp"
#include "cl_Facet.hpp"
#include "cl_Block.hpp"
#include "cl_SideSet.hpp"
#include "cl_ThinShell.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_MeshChecker.hpp"
#include "meshtools.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_DofMgr_BlockData.hpp"
#include "cl_Map.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_Element.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "en_Maxwell_Formulations.hpp"
#include "en_IWGs.hpp"
#include "en_SolverEnums.hpp"
#include "cl_Matrix.hpp"
#include "cl_FEM_SideSet.hpp"
#include "cl_TimestepMatrices.hpp"
#include "support/cl_TS_TestStack.hpp"
#include <memory>
#include "cl_Protoshell.hpp"
#include "cl_ThinShellFactory.hpp"
#include "cl_Material.hpp"
#include "cl_IWG_MaxwellThermal.hpp"

using namespace belfem;

namespace
{
    //! two TS_TestGhostStack constructions side by side; stack s uses blocks
    //! 2s+1, 2s+2, ghost sideset 10(s+1), tape sideset 10(s+1)+1, ghost facet
    //! 100(s+1), tape facet 100(s+1)+1. Optionally the first stack carries a
    //! HEX8TB wall in block 5 with its recovery facet at wall id + 1 in sideset
    //! 12. Serial only: Kernel::partition_mesh is never entered
    class TwoShellStacks
    {
        //! h_ghost falls back to the nodal "T" field when gTbulk is NaN
        struct TbulkGuard
        {
            const real mSaved ;
            TbulkGuard() : mSaved( gTbulk ) { gTbulk = 77.0 ; }
            ~TbulkGuard() { gTbulk = mSaved ; }
        };

        TbulkGuard mTbulkGuard ;

        public:

            Mesh                  * mMesh   = nullptr ;
            fem::KernelParameters * mParams = nullptr ;
            fem::Kernel           * mKernel = nullptr ;
            fem::DofManager       * mField  = nullptr ;   // owned by the kernel
            fem::IWG_Maxwell      * mIWG    = nullptr ;   // owned by the kernel

            mesh::Facet   * mTapeFacet[ 2 ] = { nullptr, nullptr };
            mesh::Element * mLayer[ 2 ][ 2 ] = { { nullptr, nullptr }, { nullptr, nullptr } };

            mesh::Element * mWall          = nullptr ;
            mesh::Facet   * mRecoveryFacet = nullptr ;

            static constexpr id_t sCoatingBlockID     = 5 ;
            static constexpr id_t sRecoverySideSetID  = 12 ;

            enum class Selection
            {
                SecondShell,              //!< blocks 3-4
                AllShells,                //!< blocks 1-4
                AllShellsAndConnector,    //!< blocks 1-4 and the coating block
                SecondShellAndConnector,  //!< the coating block and blocks 3-4, not its layer blocks
                ConnectorOnly             //!< the coating block alone, no layer block, no sideset
            };

//------------------------------------------------------------------------------

            explicit TwoShellStacks( const Selection aSelection, const bool aWithConnector = false )
            {
                const bool tSelectsConnector =
                           aSelection == Selection::AllShellsAndConnector
                        || aSelection == Selection::SecondShellAndConnector
                        || aSelection == Selection::ConnectorOnly ;

                BELFEM_ERROR( aWithConnector || ! tSelectsConnector,
                    "a selection that holds the coating block needs the connector" );

                const real tThickness = 0.1 ;

                // false: the MeshChecker below must run before edges exist
                mMesh = new Mesh( 3, 0, false );

                mesh::ElementFactory tFactory ;

                // triangle footprint, deliberately not equilateral
                const real tX[ 3 ] = { 0.0, 1.3, 0.9 };
                const real tY[ 3 ] = { 0.0, 0.1, 1.1 };

                Cell< mesh::Node * >    & tNodes    = mMesh->nodes();
                Cell< mesh::Element * > & tElements = mMesh->elements();

                id_t tNodeID    = 1 ;
                id_t tElementID = 1 ;

                for ( uint s = 0; s < 2; ++s )
                {
                    const real tOffset = 3.0 * s ;
                    const uint tBase   = tNodes.size();

                    for ( uint r = 0; r < 3; ++r )
                    {
                        for ( uint k = 0; k < 3; ++k )
                        {
                            tNodes.push( new mesh::Node( tNodeID++,
                                    tX[ k ] + tOffset, tY[ k ], tThickness * r ) );
                        }
                    }

                    const id_t tGhostSetID = 10 * ( s + 1 );
                    const id_t tTapeSetID  = tGhostSetID + 1 ;
                    const id_t tGhostFacetID = 100 * ( s + 1 );
                    const id_t tTapeFacetID  = tGhostFacetID + 1 ;

                    mesh::Block * tBlocks[ 2 ] = { nullptr, nullptr };
                    for ( uint l = 0; l < 2; ++l )
                    {
                        tBlocks[ l ] = new mesh::Block( 2 * s + l + 1, 1 );
                        tBlocks[ l ]->set_thickness( tThickness );
                        tBlocks[ l ]->set_domain_type( DomainType::ThinShell );

                        mesh::Element * tPrism =
                                tFactory.create_element( ElementType::PENTA6TS, tElementID++ );
                        for ( uint k = 0; k < 6; ++k )
                        {
                            tPrism->insert_node( tNodes( tBase + 3 * l + k ), k );
                        }
                        tPrism->set_block_id( tBlocks[ l ]->id() );
                        tElements.push( tPrism );
                        tBlocks[ l ]->insert_element( tPrism );
                        mMesh->blocks().push( tBlocks[ l ] );
                        mLayer[ s ][ l ] = tPrism ;
                    }

                    // ghost facet: master = lower prism's top, slave = upper prism's bottom
                    mesh::Element * tSurf = tFactory.create_element( ElementType::TRI3, tGhostFacetID );
                    for ( uint k = 0; k < 3; ++k )
                    {
                        tSurf->insert_node( tNodes( tBase + 3 + k ), k );
                    }
                    mesh::Facet * tGhost = new mesh::Facet( tSurf );
                    tGhost->set_master( mLayer[ s ][ 0 ], mesh::top_facet_index( ElementType::PENTA6TS ) );
                    tGhost->set_slave( mLayer[ s ][ 1 ], mesh::bottom_facet_index( ElementType::PENTA6TS ), 1 );
                    tGhost->set_sideset_id( tGhostSetID );

                    mesh::SideSet * tGhostSet = new mesh::SideSet( tGhostSetID, 1 );
                    tGhostSet->set_domain_type( DomainType::Ghost );
                    tGhostSet->insert_facet( tGhost );
                    mMesh->sidesets().push( tGhostSet );

                    // tape facet: what link_thin_shell_facets hangs on every layer element
                    mesh::Element * tMidSurf = tFactory.create_element( ElementType::TRI3, tTapeFacetID );
                    for ( uint k = 0; k < 3; ++k )
                    {
                        tMidSurf->insert_node( tNodes( tBase + 3 + k ), k );
                    }
                    mesh::Facet * tMid = new mesh::Facet( tMidSurf );
                    tMid->set_sideset_id( tTapeSetID );
                    mesh::SideSet * tTapeSet = new mesh::SideSet( tTapeSetID, 1 );
                    tTapeSet->set_domain_type( DomainType::ThinShell );
                    tTapeSet->insert_facet( tMid );
                    mMesh->sidesets().push( tTapeSet );
                    mTapeFacet[ s ] = tMid ;

                    mesh::ThinShell * tShell = new mesh::ThinShell( tTapeSet, tGhostSet );
                    tShell->blocks().push( tBlocks[ 0 ] );
                    tShell->blocks().push( tBlocks[ 1 ] );
                    {
                        Vector< real > tThicknesses( 2, tThickness );
                        tShell->set_thicknesses( tThicknesses );
                    }
                    mMesh->thin_shells().push( tShell );
                }

                if ( aWithConnector )
                {
                    this->create_side_connector( tFactory, tNodeID, tElementID, tX, tY );
                }

                mMesh->finalize();

                // before edges exist; sets the checker flag so the Kernel ctor skips its run
                {
                    MeshChecker tCheck( mMesh );
                }

                // edge objects in canonical get_nodes_of_edge() order
                {
                    id_t tEdgeID = 1 ;
                    Cell< mesh::Node * > tEdgeNodes ;
                    Cell< mesh::Element * > tElementsWithEdges =
                        { mLayer[ 0 ][ 0 ], mLayer[ 0 ][ 1 ], mLayer[ 1 ][ 0 ], mLayer[ 1 ][ 1 ] };
                    if ( mWall != nullptr )
                    {
                        tElementsWithEdges.push( mWall );
                    }

                    for ( mesh::Element * tElement : tElementsWithEdges )
                    {
                        const uint tNumEdges = tElement->number_of_edges();
                        tElement->allocate_edge_container();
                        for ( uint e = 0; e < tNumEdges; ++e )
                        {
                            tElement->get_nodes_of_edge( e, tEdgeNodes );
                            mesh::Edge * tEdge = new mesh::Edge();
                            tEdge->set_id( tEdgeID++ );
                            tEdge->allocate_node_container( 2 );
                            tEdge->insert_node( tEdgeNodes( 0 ), 0 );
                            tEdge->insert_node( tEdgeNodes( 1 ), 1 );
                            tEdge->set_owner( 0 );
                            tElement->insert_edge( tEdge, e );
                            mMesh->edges().push( tEdge );
                        }
                    }

                    // the wall's two inner longitudinal edges, bottom first; slots 2, 3 empty
                    if ( mWall != nullptr )
                    {
                        mesh::Element * tFace = mRecoveryFacet->element() ;
                        tFace->allocate_edge_container();
                        tFace->insert_edge( mWall->edge( 0 ), 0 );
                        tFace->insert_edge( mWall->edge( 2 ), 1 );
                    }

                    mMesh->finalize_edges();
                }

                mParams = new fem::KernelParameters( mMesh );
                mKernel = new fem::Kernel( mParams );

                mIWG = new fem::IWG_Maxwell(
                        fem::maxwell::Formulation::HPhi,
                        ModelDimensionality::ThreeD,
                        false, false );

                const bool tSelectsFirstShell =
                           aSelection == Selection::AllShells
                        || aSelection == Selection::AllShellsAndConnector ;

                {
                    Cell< id_t > tIDs ;
                    Cell< DomainType > tTypes ;
                    if ( tSelectsFirstShell )
                    {
                        tIDs.push( 1 ); tTypes.push( DomainType::ThinShell );
                        tIDs.push( 2 ); tTypes.push( DomainType::ThinShell );
                    }
                    if ( aSelection != Selection::ConnectorOnly )
                    {
                        tIDs.push( 3 ); tTypes.push( DomainType::ThinShell );
                        tIDs.push( 4 ); tTypes.push( DomainType::ThinShell );
                    }
                    if ( tSelectsConnector )
                    {
                        tIDs.push( sCoatingBlockID ); tTypes.push( DomainType::LeftCoating );
                    }

                    Vector< id_t > tBlockIDs( tIDs.size() );
                    for ( uint k = 0; k < tIDs.size(); ++k )
                    {
                        tBlockIDs( k ) = tIDs( k );
                    }
                    mIWG->set_blocks( tBlockIDs, tTypes );
                }

                if ( aSelection == Selection::ConnectorOnly )
                {
                    mIWG->set_sidesets( Vector< id_t >(), Cell< DomainType >() );
                }
                else if ( tSelectsFirstShell )
                {
                    Vector< id_t > tSideSetIDs( 2 );
                    tSideSetIDs( 0 ) = 10 ; tSideSetIDs( 1 ) = 20 ;
                    Cell< DomainType > tSideSetTypes( 2, DomainType::Ghost );
                    mIWG->set_sidesets( tSideSetIDs, tSideSetTypes );
                }
                else
                {
                    Vector< id_t > tSideSetIDs( 1 );
                    tSideSetIDs( 0 ) = 20 ;
                    Cell< DomainType > tSideSetTypes( 1, DomainType::Ghost );
                    mIWG->set_sidesets( tSideSetIDs, tSideSetTypes );
                }

                mKernel->add_equation( mIWG );
            }

//------------------------------------------------------------------------------

            //! create_field runs BlockData::create_blocks, which links the shell facets
            void
            create_field()
            {
                mField = mKernel->create_field( mIWG );
                mField->create_fields( mField->iwg() );
                mMesh->field_data( "element_rho" ).fill( 1.0e-8 );
                mField->set_solver( gDefaultSolver );
                mField->initialize();
            }

//------------------------------------------------------------------------------

            ~TwoShellStacks()
            {
                // the kernel owns dof manager and equation; the mesh owns the rest
                delete mKernel ;
                delete mParams ;
                delete mMesh ;
            }

            // owning fixture: a copy or a move would double-free
            TwoShellStacks( const TwoShellStacks & ) = delete ;
            TwoShellStacks & operator=( const TwoShellStacks & ) = delete ;
            TwoShellStacks( TwoShellStacks && ) = delete ;
            TwoShellStacks & operator=( TwoShellStacks && ) = delete ;

//------------------------------------------------------------------------------

            const mesh::Facet *
            linked_facet( const id_t aBlockID, const id_t aElementID )
            {
                return mField->block( aBlockID )->element( aElementID )->facet();
            }

//------------------------------------------------------------------------------
        private:
//------------------------------------------------------------------------------

            /**
             * the wall spans tape edge A -> B of the first stack's lower layer.
             * HEX8TB: edges 0 ( 0, 1 ) and 2 ( 4, 5 ) inner, 1 ( 3, 2 ) and 3 ( 7, 6 )
             * outer; xi along B -> A, eta outward, zeta up is right-handed, so the
             * MeshChecker leaves it alone
             */
            void
            create_side_connector(
                    mesh::ElementFactory & aFactory,
                    id_t                 & aNodeID,
                    id_t                 & aElementID,
                    const real           * aX,
                    const real           * aY )
            {
                const real tWidth = 0.05 ;

                const real tDx = aX[ 1 ] - aX[ 0 ];
                const real tDy = aY[ 1 ] - aY[ 0 ];
                const real tLength = std::sqrt( tDx * tDx + tDy * tDy );
                const real tNx =  tDy / tLength ;
                const real tNy = -tDx / tLength ;

                Cell< mesh::Node * > & tNodes = mMesh->nodes();

                // lower prism: 0 = A, 1 = B at z = 0, 3 = A, 4 = B at z = h
                mesh::Element * tPrism = mLayer[ 0 ][ 0 ];

                auto tOuter = [ & ]( mesh::Node * aInner )
                {
                    mesh::Node * tNode = new mesh::Node( aNodeID++,
                            aInner->x() + tWidth * tNx,
                            aInner->y() + tWidth * tNy,
                            aInner->z() );
                    tNodes.push( tNode );
                    return tNode ;
                };

                mesh::Node * tA0 = tPrism->node( 0 );
                mesh::Node * tB0 = tPrism->node( 1 );
                mesh::Node * tA1 = tPrism->node( 3 );
                mesh::Node * tB1 = tPrism->node( 4 );

                mesh::Node * tWallNodes[ 8 ] =
                    { tB0, tA0, tOuter( tA0 ), tOuter( tB0 ),
                      tB1, tA1, tOuter( tA1 ), tOuter( tB1 ) };

                // the linker finds the recovery facet at wall id + 1
                mWall = aFactory.create_element( ElementType::HEX8TB, aElementID++ );
                for ( uint k = 0; k < 8; ++k )
                {
                    mWall->insert_node( tWallNodes[ k ], k );
                }
                mWall->set_block_id( sCoatingBlockID );
                mMesh->elements().push( mWall );

                mesh::Block * tCoating = new mesh::Block( sCoatingBlockID, 1 );
                tCoating->set_thickness( tWidth );
                tCoating->set_domain_type( DomainType::LeftCoating );
                tCoating->insert_element( mWall );
                mMesh->blocks().push( tCoating );

                mesh::Element * tFace = aFactory.create_element( ElementType::QUAD4, aElementID++ );
                mRecoveryFacet = new mesh::Facet( tFace );
                mRecoveryFacet->set_master( tPrism, 0, true );
                mRecoveryFacet->set_slave( mWall, 0 );
                mRecoveryFacet->compute_orientation();
                mRecoveryFacet->set_sideset_id( sRecoverySideSetID );

                mesh::SideSet * tRecovery = new mesh::SideSet( sRecoverySideSetID, 1 );
                tRecovery->hide();
                tRecovery->insert_facet( mRecoveryFacet );

                // finalize() fills the facet map from the mesh sidesets only
                mMesh->sidesets().push( tRecovery );

                mesh::ThinShell * tShell = mMesh->thin_shells()( 0 );
                tShell->side_connector_blocks().push( tCoating );
                tShell->side_connector_sidesets().push( tRecovery );
            }
    };

    // requires a std::runtime_error carrying the literal BELFEM_ERROR text
    template< typename F >
    void
    expect_refusal( F && aCall, const char * aSubstring )
    {
        bool tThrown = false ;
        try
        {
            aCall();
        }
        catch( const std::runtime_error & aError )
        {
            tThrown = true ;
            EXPECT_NE( std::string( aError.what() ).find( aSubstring ), std::string::npos )
                << "message was: " << aError.what();
        }
        EXPECT_TRUE( tThrown ) << "expected a refusal carrying \"" << aSubstring << "\"";
    }
}

//------------------------------------------------------------------------------

// without a kernel: only shells owning a selected block contribute, in
// shell order; count and fill must follow one predicate
TEST( ThinShellSelection, CollectorReturnsSelectedShellsOnly )
{
    TwoShellStacks tStacks( TwoShellStacks::Selection::SecondShell );

    Map< id_t, index_t > tSecondOnly ;
    tSecondOnly[ 3 ] = 0 ;
    tSecondOnly[ 4 ] = 1 ;

    Vector< id_t > tIDs ;
    fem::dofmgr::BlockData::selected_thin_shell_facet_ids( tStacks.mMesh, tSecondOnly, tIDs );
    ASSERT_EQ( tIDs.length(), 1u );
    EXPECT_EQ( tIDs( 0 ), tStacks.mTapeFacet[ 1 ]->id() );

    Map< id_t, index_t > tBoth ;
    tBoth[ 1 ] = 0 ;
    tBoth[ 2 ] = 1 ;
    tBoth[ 3 ] = 2 ;
    tBoth[ 4 ] = 3 ;

    fem::dofmgr::BlockData::selected_thin_shell_facet_ids( tStacks.mMesh, tBoth, tIDs );
    ASSERT_EQ( tIDs.length(), 2u );
    EXPECT_EQ( tIDs( 0 ), tStacks.mTapeFacet[ 0 ]->id() );
    EXPECT_EQ( tIDs( 1 ), tStacks.mTapeFacet[ 1 ]->id() );

    Map< id_t, index_t > tNone ;
    fem::dofmgr::BlockData::selected_thin_shell_facet_ids( tStacks.mMesh, tNone, tIDs );
    EXPECT_EQ( tIDs.length(), 0u );

    Map< id_t, index_t > tOneBlockOfSecond ;
    tOneBlockOfSecond[ 3 ] = 0 ;

    fem::dofmgr::BlockData::selected_thin_shell_facet_ids( tStacks.mMesh, tOneBlockOfSecond, tIDs );
    ASSERT_EQ( tIDs.length(), 1u );
    EXPECT_EQ( tIDs( 0 ), tStacks.mTapeFacet[ 1 ]->id() );
}

//------------------------------------------------------------------------------

// only the second shell is selected: the first is skipped by collector and
// linker, the second linked to its own tape facet
TEST( ThinShellSelection, UnselectedShellIsSkipped )
{
    TwoShellStacks tStacks( TwoShellStacks::Selection::SecondShell );

    ASSERT_NO_THROW( tStacks.create_field() );

    EXPECT_FALSE( tStacks.mField->block_exists( 1 ) );
    EXPECT_FALSE( tStacks.mField->block_exists( 2 ) );
    ASSERT_TRUE( tStacks.mField->block_exists( 3 ) );
    ASSERT_TRUE( tStacks.mField->block_exists( 4 ) );

    EXPECT_EQ( tStacks.linked_facet( 3, 3 ), tStacks.mTapeFacet[ 1 ] );
    EXPECT_EQ( tStacks.linked_facet( 4, 4 ), tStacks.mTapeFacet[ 1 ] );
}

//------------------------------------------------------------------------------

// control: every layer element is linked to its own shell's tape facet
TEST( ThinShellSelection, AllShellsSelectedLinkOwnFacet )
{
    TwoShellStacks tStacks( TwoShellStacks::Selection::AllShells );

    ASSERT_NO_THROW( tStacks.create_field() );

    EXPECT_EQ( tStacks.linked_facet( 1, 1 ), tStacks.mTapeFacet[ 0 ] );
    EXPECT_EQ( tStacks.linked_facet( 2, 2 ), tStacks.mTapeFacet[ 0 ] );
    EXPECT_EQ( tStacks.linked_facet( 3, 3 ), tStacks.mTapeFacet[ 1 ] );
    EXPECT_EQ( tStacks.linked_facet( 4, 4 ), tStacks.mTapeFacet[ 1 ] );
}

//------------------------------------------------------------------------------

// an unselected shell's connector has no fem block and is skipped
TEST( ThinShellSelection, ConnectorOfUnselectedShellIsSkipped )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    TwoShellStacks tStacks( TwoShellStacks::Selection::SecondShell, true );

    ASSERT_NO_THROW( tStacks.create_field() );

    EXPECT_FALSE( tStacks.mField->block_exists( TwoShellStacks::sCoatingBlockID ) );
    EXPECT_FALSE( tStacks.mField->block_exists( 1 ) );
    EXPECT_FALSE( tStacks.mField->block_exists( 2 ) );
    ASSERT_TRUE( tStacks.mField->block_exists( 3 ) );
    ASSERT_TRUE( tStacks.mField->block_exists( 4 ) );

    EXPECT_EQ( tStacks.linked_facet( 3, 3 ), tStacks.mTapeFacet[ 1 ] );
    EXPECT_EQ( tStacks.linked_facet( 4, 4 ), tStacks.mTapeFacet[ 1 ] );
}

//------------------------------------------------------------------------------

// the wall's reference is the layer element its facet's master names
TEST( ThinShellSelection, SelectedConnectorLinksFacetAndReference )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    TwoShellStacks tStacks( TwoShellStacks::Selection::AllShellsAndConnector, true );

    ASSERT_NO_THROW( tStacks.create_field() );

    ASSERT_TRUE( tStacks.mField->block_exists( TwoShellStacks::sCoatingBlockID ) );
    ASSERT_TRUE( tStacks.mField->block_exists( 1 ) );

    fem::Element * tWall = tStacks.mField->block( TwoShellStacks::sCoatingBlockID )
                                         ->element( tStacks.mWall->id() );

    EXPECT_EQ( tWall->facet(), tStacks.mRecoveryFacet );
    EXPECT_EQ( tWall->reference(),
               tStacks.mField->block( 1 )->element( tStacks.mLayer[ 0 ][ 0 ]->id() ) );
    EXPECT_NE( tWall->reference(), nullptr );

    EXPECT_EQ( tStacks.linked_facet( 1, 1 ), tStacks.mTapeFacet[ 0 ] );
    EXPECT_EQ( tStacks.linked_facet( 3, 3 ), tStacks.mTapeFacet[ 1 ] );
}

//------------------------------------------------------------------------------

// without its layer block the wall has no reference element: refused
TEST( ThinShellSelection, ConnectorWithoutItsLayerBlockIsRefused )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    TwoShellStacks tStacks( TwoShellStacks::Selection::SecondShellAndConnector, true );

    expect_refusal( [ & ]() { tStacks.create_field(); },
                    "is selected but the layer block" );

    // reconfiguring must not walk the freed dof manager ( valgrind observes )
    tStacks.mIWG->set_timestepping_method( EulerMethod::BackwardDifference1 );
}

//------------------------------------------------------------------------------

// a connector without any selected layer block is refused as well
TEST( ThinShellSelection, ConnectorOnlyIsRefused )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    TwoShellStacks tStacks( TwoShellStacks::Selection::ConnectorOnly, true );

    expect_refusal( [ & ]() { tStacks.create_field(); },
                    "is selected but the layer block" );

    tStacks.mIWG->set_timestepping_method( EulerMethod::BackwardDifference1 );
}

//------------------------------------------------------------------------------
// a thin-shell layer without resistivity is retagged DomainType::Buffer
// and takes the scalar-phi role of air on a linked group
//------------------------------------------------------------------------------

namespace
{
    //! the element matrices of tri B ( block 2 ) when block 2 carries aTypeB
    void
    tri_b_matrices( const DomainType aTypeB,
                    Matrix< real > & aK, Matrix< real > & aM, Vector< real > & aF )
    {
        fem::test::TS_TestConductorShell2D tShell( DomainType::Air, aTypeB );

        // no Maxwell factory here to copy the domain type onto the fem group
        fem::Block * tBlock = tShell.field()->block( 2 );
        tBlock->set_domain_type( tShell.mesh()->block( 2 )->domain_type() );
        ASSERT_EQ( tBlock->domain_type(), aTypeB );

        fem::IWG_Maxwell * tIWG = tShell.iwg();
        tIWG->link_to_group( tBlock );

        const uint n = tIWG->number_of_dofs_per_element( tBlock );
        Matrix< real > tJ( n, n, 0.0 );
        Vector< real > tRHS( n, 0.0 );
        tIWG->compute_jacobian_and_rhs( tBlock->element( tShell.tri_b()->id() ), tJ, tRHS );

        aK = tIWG->matrices()->K();
        aM = tIWG->matrices()->M();
        aF = tIWG->matrices()->f();
    }
}

TEST( BufferDomain, BufferBlocksTakeThePhiDispatch )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    Matrix< real > tKair, tMair, tKbuf, tMbuf ;
    Vector< real > tFair, tFbuf ;

    tri_b_matrices( DomainType::Air,    tKair, tMair, tFair );
    tri_b_matrices( DomainType::Buffer, tKbuf, tMbuf, tFbuf );

    ASSERT_EQ( tKbuf.n_rows(), tKair.n_rows() );
    ASSERT_EQ( tKbuf.n_cols(), tKair.n_cols() );
    ASSERT_GT( tKair.n_rows(), 0u );

    real tMaxK = 0.0 ;
    for ( uint j = 0; j < tKair.n_cols(); ++j )
    {
        for ( uint i = 0; i < tKair.n_rows(); ++i )
        {
            EXPECT_EQ( tKbuf( i, j ), tKair( i, j ) ) << "K( " << i << ", " << j << " )" ;
            tMaxK = std::max( tMaxK, std::abs( tKair( i, j ) ) );
        }
    }

    real tMaxM = 0.0 ;
    ASSERT_EQ( tMbuf.n_rows(), tMair.n_rows() );
    ASSERT_EQ( tMbuf.n_cols(), tMair.n_cols() );
    for ( uint j = 0; j < tMair.n_cols(); ++j )
    {
        for ( uint i = 0; i < tMair.n_rows(); ++i )
        {
            EXPECT_EQ( tMbuf( i, j ), tMair( i, j ) ) << "M( " << i << ", " << j << " )" ;
            tMaxM = std::max( tMaxM, std::abs( tMair( i, j ) ) );
        }
    }
    EXPECT_GT( std::max( tMaxK, tMaxM ), 0.0 )
        << "all-zero operators would compare equal to anything" ;

    ASSERT_EQ( tFbuf.length(), tFair.length() );
    for ( uint i = 0; i < tFair.length(); ++i )
    {
        EXPECT_EQ( tFbuf( i ), tFair( i ) ) << "f( " << i << " )" ;
    }
}

TEST( BufferDomain, ThermalAcceptsBuffer )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    fem::test::TS_TestConductorShell2D tShell( DomainType::Air, DomainType::Buffer );
    fem::Block * tBlock = tShell.field()->block( 2 );
    tBlock->set_domain_type( tShell.mesh()->block( 2 )->domain_type() );
    ASSERT_EQ( tBlock->domain_type(), DomainType::Buffer );

    // link_to_group refuses, in every build, a group it has no kernel for
    fem::IWG_MaxwellThermal tThermal( ModelDimensionality::TwoD );
    EXPECT_NO_THROW( tThermal.link_to_group( tBlock ) );
}

TEST( BufferDomain, BufferSymmetryLinksAntiSymmetryIsRefused )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    fem::test::TS_TestConductorShell2D tShell( DomainType::Air, DomainType::Buffer );

    // retag the LINE2 tape sideset to reach the buffer boundary dispatch
    fem::SideSet * tSideSet = tShell.field()->sideset( 10 );
    ASSERT_NE( tSideSet, nullptr );
    const DomainType tSaved = tSideSet->domain_type() ;

    tSideSet->set_domain_type( DomainType::BufferSymmetry );
    EXPECT_NO_THROW( tShell.iwg()->link_to_group( tSideSet ) );

    // antisymmetry is refused for the phi side, deliberately, as for air
    for ( const DomainType tType : { DomainType::BufferAntiSymmetry, DomainType::AirAntiSymmetry } )
    {
        tSideSet->set_domain_type( tType );
        bool tThrown = false ;
        try
        {
            tShell.iwg()->link_to_group( tSideSet );
        }
        catch( const std::runtime_error & aError )
        {
            tThrown = true ;
            EXPECT_NE( std::string( aError.what() ).find( "Anti Symmetry" ), std::string::npos )
                << "message was: " << aError.what() ;
        }
        EXPECT_TRUE( tThrown ) << to_string( tType ) ;
    }

    tSideSet->set_domain_type( tSaved );
}

//------------------------------------------------------------------------------
// Buffer if and only if the material declares no resistivity; one source
// per edge node of that block
//------------------------------------------------------------------------------

namespace
{
    class FlagMaterial : public Material
    {
        public:
            explicit FlagMaterial( const bool aHaveRho ) :
                Material( MaterialType::NonMetal )
            {
                this->set_have( MaterialProperty::rho, aHaveRho );
            }
    };

    /**
     * two TRI3 around a tape LINE2 on y = 0 ( sideset 10 ), no cut duplicates;
     * one layer per material
     *
     *        4
     *       / \      B = ( 1, 2, 4 ) above, A = ( 2, 1, 3 ) below
     *      1---2
     *       \ /
     *        3
     */
    class TapeStack
    {
        public:

            std::unique_ptr< Mesh >  mMesh ;
            FlagMaterial             mConductor ;
            FlagMaterial             mStabilizer ;
            FlagMaterial             mInsulator ;
            Map< string, Material * > mMaterials ;
            mesh::ThinShell        * mShell = nullptr ;   // owned by the mesh

            explicit
            TapeStack( const Cell< string > & aMaterials ) :
                mConductor( true ),
                mStabilizer( true ),
                mInsulator( false )
            {
                mMaterials[ "cu" ]     = & mConductor ;
                mMaterials[ "ag" ]     = & mStabilizer ;
                mMaterials[ "buffer" ] = & mInsulator ;
                mMaterials[ "kapton" ] = & mInsulator ;

                mMesh.reset( new Mesh( 2, 0, true ) );

                mesh::ElementFactory tFactory ;

                Cell< mesh::Node * > & tNodes = mMesh->nodes();
                tNodes.push( new mesh::Node( 1, 0.0,  0.0 ) );
                tNodes.push( new mesh::Node( 2, 2.0,  0.0 ) );
                tNodes.push( new mesh::Node( 3, 1.0, -1.0 ) );
                tNodes.push( new mesh::Node( 4, 1.0,  1.0 ) );

                mesh::Block * tBlockA = new mesh::Block( 1, 1 );
                tBlockA->set_domain_type( DomainType::Air );
                mesh::Element * tA = tFactory.create_element( ElementType::TRI3, 1 );
                tA->insert_node( tNodes( 1 ), 0 );
                tA->insert_node( tNodes( 0 ), 1 );
                tA->insert_node( tNodes( 2 ), 2 );
                tA->set_block_id( 1 );
                mMesh->elements().push( tA );
                tBlockA->insert_element( tA );
                mMesh->blocks().push( tBlockA );

                mesh::Block * tBlockB = new mesh::Block( 2, 1 );
                tBlockB->set_domain_type( DomainType::Air );
                mesh::Element * tB = tFactory.create_element( ElementType::TRI3, 2 );
                tB->insert_node( tNodes( 0 ), 0 );
                tB->insert_node( tNodes( 1 ), 1 );
                tB->insert_node( tNodes( 3 ), 2 );
                tB->set_block_id( 2 );
                mMesh->elements().push( tB );
                tBlockB->insert_element( tB );
                mMesh->blocks().push( tBlockB );

                mesh::Element * tLine = tFactory.create_element( ElementType::LINE2, 100 );
                tLine->insert_node( tNodes( 0 ), 0 );
                tLine->insert_node( tNodes( 1 ), 1 );
                mesh::Facet * tFacet = new mesh::Facet( tLine );
                tFacet->set_master( tB, 0 );
                tFacet->set_slave( tA, 0 );
                tFacet->set_sideset_id( 10 );

                mesh::SideSet * tTape = new mesh::SideSet( 10, 1 );
                tTape->insert_facet( tFacet );
                mMesh->sidesets().push( tTape );

                mMesh->finalize();

                Cell< mesh::Node * > tMasterNodes = { tNodes( 0 ), tNodes( 1 ) };
                Cell< mesh::Node * > tSlaveNodes  = { tNodes( 0 ), tNodes( 1 ) };

                Protoshell tProto( 1 );
                tProto.sidesets() = { 10 };
                tProto.materials() = aMaterials ;
                tProto.thicknesses().set_size( aMaterials.size(), 0.01 );

                mesh::ThinShellFactory tShellFactory( mMesh.get(), tMasterNodes, tSlaveNodes, & mMaterials, true );
                mShell = tShellFactory.create( & tProto );
            }
    };
}

TEST( ThinShellSelection, RhoLessLayerIsTaggedBuffer )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    // the rule is the missing resistivity, not the material's name
    TapeStack tStack( { "cu", "kapton", "cu" } );
    ASSERT_NE( tStack.mShell, nullptr );
    ASSERT_EQ( tStack.mShell->blocks().size(), 3u );

    const DomainType tExpected[ 3 ] = { DomainType::ThinShell, DomainType::Buffer, DomainType::ThinShell };
    for ( uint b = 0; b < 3; ++b )
    {
        EXPECT_EQ( tStack.mShell->blocks()( b )->domain_type(), tExpected[ b ] )
            << "layer " << b << ": " << to_string( tStack.mShell->blocks()( b )->domain_type() ) ;
    }
}

TEST( ThinShellSelection, BufferEdgesCarryOneSourcePerNode )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    TapeStack tStack( { "cu", "buffer", "cu" } );
    mesh::Block * tBuffer = tStack.mShell->blocks()( 1 );
    ASSERT_EQ( tBuffer->domain_type(), DomainType::Buffer );
    ASSERT_GT( tBuffer->number_of_elements(), 0u );

    uint tNumEdges = 0 ;
    for ( mesh::Element * tElement : tBuffer->elements() )
    {
        for ( uint e = 0; e < tElement->number_of_edges(); ++e )
        {
            mesh::Edge * tEdge = tElement->edge( e );
            ++tNumEdges ;

            ASSERT_EQ( tEdge->number_of_sources(), tEdge->number_of_nodes() )
                << "edge " << tEdge->id() ;
            for ( uint k = 0; k < tEdge->number_of_nodes(); ++k )
            {
                EXPECT_EQ( tEdge->source( k ), tEdge->node( k ) )
                    << "edge " << tEdge->id() << ", source " << k ;
            }
        }
    }
    EXPECT_GT( tNumEdges, 0u );
}

TEST( ThinShellSelection, NoGhostFacetAcrossABuffer )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    // controls: two and three resistive layers do get their ghost facets
    {
        TapeStack tStack( { "cu", "ag" } );
        EXPECT_NE( tStack.mShell->ghost_id(), gNoID );
        EXPECT_GT( tStack.mShell->ghost_facets().size(), 0u );
    }
    {
        TapeStack tStack( { "cu", "ag", "cu" } );
        EXPECT_NE( tStack.mShell->ghost_id(), gNoID );
        EXPECT_GT( tStack.mShell->ghost_facets().size(), 0u );
    }

    // with a buffer between them, neither interface is a resistive pair
    {
        TapeStack tStack( { "cu", "buffer", "ag" } );
        EXPECT_EQ( tStack.mShell->ghost_id(), gNoID );
    }
}
