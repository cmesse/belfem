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
#include <memory>

#include <cmath>
#include <stdexcept>
#include <string>

#include "typedefs.hpp"
#include "commtools.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_Facet.hpp"
#include "cl_Block.hpp"
#include "cl_SideSet.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_SideSet.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_FEM_PhysicalBoundaryCondition.hpp"
#include "cl_SourceFunction.hpp"
#include "en_IWGs.hpp"
#include "en_SolverEnums.hpp"

using namespace belfem;

namespace
{
    // contract: Dirichlet on a node condensed onto ONE unit-weight source lands
    // on the source ( the alias reconstructs via the T-matrix ). Refused in every
    // build: a non-unit weight, a first fix after initialize(), several sources.
    // A duplicate node keeps the fix on its alias

    constexpr real tDirichletValue = 7.5 ;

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

    //! two unit squares NOT sharing interface nodes; R's interface nodes hang on
    //! L's by single sources by default ( a periodic pair )
    //!
    //!   4---3  6---8      node 5 ( 1, 0 ) hangs on node 2 ( 1, 0 )
    //!   | L |  | R |      node 6 ( 1, 1 ) hangs on node 3 ( 1, 1 )
    //!   1---2  5---7      TRI3 {1,2,3} {1,3,4} {5,7,8} {5,8,6}, all CCW
    //!
    //! sideset 10: top edge of R ( 8 -> 6 ), node 6 condensed onto node 3 outside
    //! it. Sideset 11: left edge of L ( 4 -> 1 ). The fixture imposes nothing.
    class GluedStrip
    {
        public:

            // owners in construction order, so a throwing ctor unwinds in reverse
            std::unique_ptr< Mesh >                   mMesh ;
            std::unique_ptr< fem::KernelParameters >  mParams ;
            std::unique_ptr< fem::Kernel >            mKernel ;
            fem::DofManager        * mField ;

//------------------------------------------------------------------------------

            //! aWeight: weight of node 6 on node 3 ( node 5 hangs on node 2 at 1 ).
            //! aTieToBothCorners: node 6 hangs on nodes 3 and 2 at 0.5 each.
            //! aMarkTieAsDuplicate: node 6 is a one-way duplicate of node 3
            explicit
            GluedStrip( const real aWeight = 1.0,
                        const bool aTieToBothCorners = false,
                        const bool aMarkTieAsDuplicate = false )
            {
                // must stay false: the Kernel ctor's MeshChecker refuses pre-existing edges
                mMesh.reset( new Mesh( 2, 0, false ) );

                mesh::ElementFactory tFactory ;

                Cell< mesh::Node * > & tNodes = mMesh->nodes();
                tNodes.push( new mesh::Node( 1, 0.0, 0.0 ) );
                tNodes.push( new mesh::Node( 2, 1.0, 0.0 ) );
                tNodes.push( new mesh::Node( 3, 1.0, 1.0 ) );
                tNodes.push( new mesh::Node( 4, 0.0, 1.0 ) );
                tNodes.push( new mesh::Node( 5, 1.0, 0.0 ) );
                tNodes.push( new mesh::Node( 6, 1.0, 1.0 ) );
                tNodes.push( new mesh::Node( 7, 2.0, 0.0 ) );
                tNodes.push( new mesh::Node( 8, 2.0, 1.0 ) );

                // links and ties must precede the Kernel, whose ctor collects hanging bases
                if ( aMarkTieAsDuplicate )
                {
                    tNodes( 5 )->set_original( tNodes( 2 ) );
                }

                {
                    Cell< mesh::Node * > tSources = { tNodes( 1 ) };
                    Vector< real >       tWeights( 1, 1.0 );
                    tNodes( 4 )->set_sources( tSources, tWeights );
                }

                if ( aTieToBothCorners )
                {
                    Cell< mesh::Node * > tSources = { tNodes( 2 ), tNodes( 1 ) };
                    Vector< real >       tWeights( 2, 0.5 );
                    tNodes( 5 )->set_sources( tSources, tWeights );
                }
                else
                {
                    Cell< mesh::Node * > tSources = { tNodes( 2 ) };
                    Vector< real >       tWeights( 1, aWeight );
                    tNodes( 5 )->set_sources( tSources, tWeights );
                }

                Cell< mesh::Element * > & tElements = mMesh->elements();

                mesh::Block * tBlock = new mesh::Block( 1, 4 );

                // node triples are indices into tNodes
                const uint tTriangles[ 4 ][ 3 ] = {
                        { 0, 1, 2 },     // ids 1, 2, 3
                        { 0, 2, 3 },     // ids 1, 3, 4 — carries the left edge
                        { 4, 6, 7 },     // ids 5, 7, 8
                        { 4, 7, 5 } };   // ids 5, 8, 6 — carries the top edge

                for ( uint e = 0; e < 4; ++e )
                {
                    mesh::Element * tTri =
                            tFactory.create_element( ElementType::TRI3, e + 1 );
                    for ( uint k = 0; k < 3; ++k )
                    {
                        tTri->insert_node( tNodes( tTriangles[ e ][ k ] ), k );
                    }
                    tTri->set_block_id( 1 );
                    tElements.push( tTri );
                    tBlock->insert_element( tTri );
                }

                mMesh->blocks().push( tBlock );

                // each facet owns its LINE2; do not push it into elements()

                // sideset 10: the top edge of R ( ids 8 -> 6 ) is local
                // edge 1 ( nodes 1 -> 2 ) of triangle 4
                {
                    mesh::Element * tLine =
                            tFactory.create_element( ElementType::LINE2, 101 );
                    tLine->insert_node( tNodes( 7 ), 0 );
                    tLine->insert_node( tNodes( 5 ), 1 );

                    mesh::Facet * tFacet = new mesh::Facet( tLine );
                    tFacet->set_master( tElements( 3 ), 1 );

                    mesh::SideSet * tSideSet = new mesh::SideSet( 10, 1 );
                    tSideSet->insert_facet( tFacet );
                    mMesh->sidesets().push( tSideSet );
                }

                // sideset 11: the left edge of L ( ids 4 -> 1 ) is local
                // edge 2 ( nodes 2 -> 0 ) of triangle 2
                {
                    mesh::Element * tLine =
                            tFactory.create_element( ElementType::LINE2, 102 );
                    tLine->insert_node( tNodes( 3 ), 0 );
                    tLine->insert_node( tNodes( 0 ), 1 );

                    mesh::Facet * tFacet = new mesh::Facet( tLine );
                    tFacet->set_master( tElements( 1 ), 2 );

                    mesh::SideSet * tSideSet = new mesh::SideSet( 11, 1 );
                    tSideSet->insert_facet( tFacet );
                    mMesh->sidesets().push( tSideSet );
                }

                // Sideset 12 is the top edge of the left square.
                {
                    mesh::Element * tLine =
                            tFactory.create_element( ElementType::LINE2, 103 );
                    tLine->insert_node( tNodes( 2 ), 0 );
                    tLine->insert_node( tNodes( 3 ), 1 );

                    mesh::Facet * tFacet = new mesh::Facet( tLine );
                    tFacet->set_master( tElements( 1 ), 1 );

                    mesh::SideSet * tSideSet = new mesh::SideSet( 12, 1 );
                    tSideSet->insert_facet( tFacet );
                    mMesh->sidesets().push( tSideSet );
                }

                // two points a bearing or a gauge can name: 20 on node 7
                // ( a plain dof ) and 21 on node 5 ( the alias of node 2 )
                {
                    mesh::Element * tPoint = tFactory.create_element( ElementType::VERTEX, 20 );
                    tPoint->insert_node( tNodes( 6 ), 0 );
                    mMesh->vertices().push( tPoint );
                    tPoint = tFactory.create_element( ElementType::VERTEX, 21 );
                    tPoint->insert_node( tNodes( 4 ), 0 );
                    mMesh->vertices().push( tPoint );
                }

                mMesh->finalize();

                mParams.reset( new fem::KernelParameters( mMesh.get() ) );
                mKernel.reset( new fem::Kernel( mParams.get() ) );

                fem::IWG * tIWG = mKernel->create_equation(
                        IwgType::Poisson,
                        ModelDimensionality::TwoD,
                        { 1 },
                        { 10, 11 } );

                // create_field resolves the sources, so the alias hangs before initialize()
                mField = mKernel->create_field( tIWG );
                mField->set_solver( gDefaultSolver );
            }

//------------------------------------------------------------------------------

            GluedStrip( const GluedStrip & ) = delete ;
            GluedStrip( GluedStrip && ) = delete ;
            GluedStrip & operator=( const GluedStrip & ) = delete ;
            GluedStrip & operator=( GluedStrip && ) = delete ;

//------------------------------------------------------------------------------

            fem::Dof *
            node_dof( const id_t aNodeID )
            {
                return mField->dof( mField->calculate_dof_id(
                        mMesh->node( aNodeID ), 0 ) );
            }

//------------------------------------------------------------------------------

            void
            impose_top( const real aValue )
            {
                mField->sideset( 10 )->impose_dirichlet( aValue );
            }
    };
}

//------------------------------------------------------------------------------

TEST( DirichletPin, SingleSourcePinFixesTheSource )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    GluedStrip tStrip ;

    fem::Dof * tAlias  = tStrip.node_dof( 6 );
    fem::Dof * tSource = tStrip.node_dof( 3 );

    ASSERT_TRUE( tAlias->is_hanging() );
    ASSERT_EQ( tAlias->number_of_sources(), 1u );
    ASSERT_EQ( tAlias->source( 0 ), tSource );
    EXPECT_EQ( tAlias->weight( 0 ), 1.0 );
    EXPECT_FALSE( tSource->is_fixed() );

    tStrip.impose_top( tDirichletValue );

    // lands on the independent dof; the weight is exactly 1.0, so the value is exact
    EXPECT_TRUE( tSource->is_fixed() );
    EXPECT_EQ( tSource->value(), tDirichletValue );

    // the alias is left to the T-matrix
    EXPECT_FALSE( tAlias->is_fixed() );

    // the ordinary sideset node is fixed as before
    EXPECT_TRUE( tStrip.node_dof( 8 )->is_fixed() );
    EXPECT_EQ( tStrip.node_dof( 8 )->value(), tDirichletValue );

    // nothing else was touched
    for ( const id_t tNodeID : { 1, 2, 4, 5, 7 } )
    {
        EXPECT_FALSE( tStrip.node_dof( tNodeID )->is_fixed() )
            << "node " << tNodeID ;
    }
}

//------------------------------------------------------------------------------

TEST( DirichletPin, NearUnitWeightIsAcceptedExactly )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    // one ulp above unity passes the unit-weight tolerance, and v / w and
    // v * w differ at that level: this is where the division is observable
    const real tWeight = std::nextafter( 1.0, 2.0 );

    GluedStrip tStrip( tWeight );

    fem::Dof * tAlias  = tStrip.node_dof( 6 );
    fem::Dof * tSource = tStrip.node_dof( 3 );

    ASSERT_EQ( tAlias->number_of_sources(), 1u );
    ASSERT_EQ( tAlias->weight( 0 ), tWeight );

    ASSERT_NO_THROW( tStrip.impose_top( tDirichletValue ) );

    EXPECT_TRUE( tSource->is_fixed() );
    EXPECT_EQ( tSource->value(), tDirichletValue / tWeight );
    EXPECT_NE( tSource->value(), tDirichletValue * tWeight );
    EXPECT_FALSE( tAlias->is_fixed() );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, NonUnitWeightIsRefused )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    GluedStrip tStrip( 0.5 );

    fem::Dof * tAlias  = tStrip.node_dof( 6 );
    fem::Dof * tSource = tStrip.node_dof( 3 );

    ASSERT_EQ( tAlias->number_of_sources(), 1u );
    ASSERT_EQ( tAlias->weight( 0 ), 0.5 );

    expect_refusal( [ & ]() { tStrip.impose_top( tDirichletValue ); },
                    "cannot be pinned" );

    // the refusal precedes any fix
    EXPECT_FALSE( tSource->is_fixed() );
    EXPECT_FALSE( tAlias->is_fixed() );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, FirstFlipAfterInitializationIsRefused )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    GluedStrip tStrip ;

    fem::Dof * tSource = tStrip.node_dof( 3 );

    tStrip.mField->initialize();
    ASSERT_TRUE( tStrip.mField->is_initialized() );

    expect_refusal( [ & ]() { tStrip.impose_top( tDirichletValue ); },
                    "after initialization" );

    EXPECT_FALSE( tSource->is_fixed() );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, ReimpositionAfterInitializationIsAccepted )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    GluedStrip tStrip ;

    fem::Dof * tSource = tStrip.node_dof( 3 );

    // the source was fixed before the freeze, so a later imposition only updates it
    tStrip.impose_top( tDirichletValue );
    tStrip.mField->initialize();
    ASSERT_TRUE( tStrip.mField->is_initialized() );

    // a distinct value, so a reimposition that stops writing is caught
    const real tUpdated = 2.0 * tDirichletValue ;

    ASSERT_NO_THROW( tStrip.impose_top( tUpdated ) );

    EXPECT_TRUE( tSource->is_fixed() );
    EXPECT_EQ( tSource->value(), tUpdated );
    EXPECT_FALSE( tStrip.node_dof( 6 )->is_fixed() );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, TwoSourcesAreRefused )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    // a non-duplicate alias on two sources is reconstructed after every solve,
    // so a fix on it would be lost silently: refused
    GluedStrip tStrip( 1.0, true );

    fem::Dof * tAlias = tStrip.node_dof( 6 );

    ASSERT_TRUE( tAlias->is_hanging() );
    ASSERT_EQ( tAlias->number_of_sources(), 2u );

    expect_refusal( [ & ]() { tStrip.impose_top( tDirichletValue ); },
                    "condensed onto 2 sources" );

    EXPECT_FALSE( tStrip.node_dof( 3 )->is_fixed() );
    EXPECT_FALSE( tStrip.node_dof( 2 )->is_fixed() );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, DuplicateWithTwoSourcesKeepsTheAliasFix )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    // a duplicate never reaches the helper: its fix stays inert by design ( it
    // would constrain the sum of the cut currents ). Checks the flag only.
    GluedStrip tStrip( 1.0, true, true );

    ASSERT_TRUE( tStrip.mMesh->node( 6 )->is_duplicate() );

    fem::Dof * tAlias = tStrip.node_dof( 6 );

    ASSERT_TRUE( tAlias->is_hanging() );
    ASSERT_EQ( tAlias->number_of_sources(), 2u );

    ASSERT_NO_THROW( tStrip.impose_top( tDirichletValue ) );

    EXPECT_TRUE( tAlias->is_fixed() );
    EXPECT_EQ( tAlias->value(), tDirichletValue );
    EXPECT_FALSE( tStrip.node_dof( 3 )->is_fixed() );
    EXPECT_FALSE( tStrip.node_dof( 2 )->is_fixed() );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, BearingFirstFlipAfterInitializationIsRefused )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    // the gauge path re-imposes every timestep; a point that no factory
    // fixed before the split would be a first fix after it
    GluedStrip tStrip ;
    ::testing::internal::CaptureStdout();
    tStrip.mField->initialize();
    ::testing::internal::GetCapturedStdout();

    expect_refusal( [ & ]() { tStrip.mField->bearing( 20 )->impose_dirichlet( 1.0 ); },
                    "is free although the system is already initialized" );
    EXPECT_FALSE( tStrip.node_dof( 7 )->is_fixed() );

    // the alias of node 2: the reroute lands on the source, which is free
    expect_refusal( [ & ]() { tStrip.mField->bearing( 21 )->impose_dirichlet( 1.0 ); },
                    "source dof is free although the system is already initialized" );
    EXPECT_FALSE( tStrip.node_dof( 2 )->is_fixed() );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, BearingValueUpdateAfterInitializationIsAccepted )
{
    if ( comm_size() != 1 )
    {
        GTEST_SKIP() << "serial-only fixture" ;
    }

    GluedStrip tStrip ;
    ::testing::internal::CaptureStdout();
    tStrip.mField->bearing( 20 )->impose_dirichlet( 1.0 );
    tStrip.mField->bearing( 21 )->impose_dirichlet( 1.0 );
    ::testing::internal::GetCapturedStdout();

    ASSERT_TRUE( tStrip.node_dof( 7 )->is_fixed() );
    ASSERT_TRUE( tStrip.node_dof( 2 )->is_fixed() ) << "the alias's bearing pins the source" ;
    EXPECT_EQ( tStrip.node_dof( 2 )->value(), 1.0 );

    ::testing::internal::CaptureStdout();
    tStrip.mField->initialize();
    ASSERT_NO_THROW( tStrip.mField->bearing( 20 )->impose_dirichlet( 2.0 ) );
    ASSERT_NO_THROW( tStrip.mField->bearing( 21 )->impose_dirichlet( 2.0 ) );
    ::testing::internal::GetCapturedStdout();

    EXPECT_TRUE( tStrip.node_dof( 7 )->is_fixed() );
    EXPECT_EQ( tStrip.node_dof( 7 )->value(), 2.0 );
    EXPECT_TRUE( tStrip.node_dof( 2 )->is_fixed() );
    EXPECT_EQ( tStrip.node_dof( 2 )->value(), 2.0 );
}

//------------------------------------------------------------------------------

namespace
{
    std::unique_ptr< fem::PhysicalBoundaryCondition >
    condition( fem::DofManager * aField, const Cell< id_t > & aTargets, const real aValue, const real aScale = 1.0,
               const fem::BoundaryConditionType aType = fem::BoundaryConditionType::Dirichlet )
    {
        auto aCondition = std::make_unique< fem::PhysicalBoundaryCondition >( 0 );
        auto tFunction = new SourceFunction ;
        tFunction->set_constant( aValue );
        Vector< id_t > tDomains( aTargets.size() );
        for ( index_t k = 0; k < aTargets.size(); ++k ) tDomains( k ) = aTargets( k );
        aCondition->set_type( aType );
        aCondition->set_function( tFunction );
        aCondition->set_scale( aScale );
        aCondition->set_domains( tDomains );
        aCondition->set_field( aField );
        return aCondition ;
    }
}

//------------------------------------------------------------------------------

TEST( DirichletPin, ConditionPinsTheSourceAndAppliesTheUnit )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    GluedStrip tStrip ;
    auto tCondition = condition( tStrip.mField, { 10 }, 7500.0, 1e-3 );
    fem::link_dirichlet_conditions( { tCondition.get() }, tStrip.mField );
    tStrip.mField->initialize();
    tCondition->impose_bc( 0.0 );

    EXPECT_EQ( tCondition->dirichlet_dofs().size(), 2u );
    for ( const id_t tID : { 3, 8 } )
    {
        EXPECT_TRUE( tStrip.node_dof( tID )->is_fixed() );
        EXPECT_NEAR( tStrip.node_dof( tID )->value(), tDirichletValue, 1e-12 );
    }
    EXPECT_FALSE( tStrip.node_dof( 2 )->is_fixed() );
}

//------------------------------------------------------------------------------

// node 6 is half of node 3, which sideset 12 contains, and half of node 2, which stays free
TEST( DirichletPin, AnInterpolatedDuplicateIsRefused )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    for ( const Cell< id_t > & tSideSets : { Cell< id_t >{ 10 }, Cell< id_t >{ 10, 12 } } )
    {
        GluedStrip tStrip( 1.0, true, true );
        auto tCondition = condition( tStrip.mField, tSideSets, 1.0 );
        expect_refusal( [ & ]() { tCondition->link_dirichlet_dofs(); }, "node 6 on sideset 10 does not follow" );
    }
}

//------------------------------------------------------------------------------

// Sidesets 11 and 12 share node 4. The tie from node 6 to node 3 connects sidesets 10 and 12.
TEST( DirichletPin, ContradictingValuesAreRefused )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    typedef fem::BoundaryConditionType Type ;
    GluedStrip tStrip ;
    fem::DofManager * tField = tStrip.mField ;
    auto tOne    = condition( tField, { 12 }, 1.0 );
    auto tAlso   = condition( tField, { 11 }, 1000.0, 1e-3 );
    auto tCorner = condition( tField, { 11 }, 2.0 );
    auto tClose  = condition( tField, { 11 }, 1.0 + 1e-9 );
    auto tInfinite = condition( tField, { 11 }, BELFEM_INFINITY );
    auto tTied   = condition( tField, { 10 }, 2.0 );
    auto tZero   = condition( tField, { 11 }, 0.0 );
    auto tBearing = condition( tField, { 20 }, 0.0, 1.0, Type::Bearing );
    auto tGauge   = condition( tField, { 20 }, 5.0, 1.0, Type::Gauge );
    auto tRest    = condition( tField, { 20 }, 0.0, 1.0, Type::Gauge );

    EXPECT_NO_THROW( fem::link_dirichlet_conditions( { tOne.get(), tAlso.get() }, tField ) );
    EXPECT_NO_THROW( fem::link_dirichlet_conditions( { tZero.get() }, tField, { 11 } ) );
    EXPECT_NO_THROW( fem::link_dirichlet_conditions( { tBearing.get(), tRest.get() }, tField ) );

    expect_refusal( [ & ]() { fem::link_dirichlet_conditions( { tOne.get(), tCorner.get() }, tField ); },
        "the Dirichlet condition on sideset 12 and the Dirichlet condition on sideset 11 both prescribe the value at node 4" );
    expect_refusal( [ & ]() { fem::link_dirichlet_conditions( { tOne.get(), tClose.get() }, tField ); }, "the value at node 4" );
    expect_refusal( [ & ]() { fem::link_dirichlet_conditions( { tOne.get(), tInfinite.get() }, tField ); }, "the value at node 4" );
    expect_refusal( [ & ]() { fem::link_dirichlet_conditions( { tOne.get(), tTied.get() }, tField ); }, "the value at node 3" );
    expect_refusal( [ & ]() { fem::link_dirichlet_conditions( { tOne.get() }, tField, { 11 } ); },
        "the symmetry plane on sideset 11 and the Dirichlet condition on sideset 12" );
    expect_refusal( [ & ]() { fem::link_dirichlet_conditions( { tBearing.get(), tGauge.get() }, tField ); },
        "the bearing at point 20 and the gauge at point 20" );

    auto tRamp = condition( tField, { 11 }, 1.0 );
    tRamp->function()->set_ramp( 1.0, 1.0 );
    expect_refusal( [ & ]() { fem::link_dirichlet_conditions( { tOne.get(), tRamp.get() }, tField ); }, "the value at node 4" );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, ConditionRefusals )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    GluedStrip tStrip ;
    auto tUnknown = condition( tStrip.mField, { 99 }, 1.0 );
    expect_refusal( [ & ]() { tUnknown->link_dirichlet_dofs(); }, "sideset 99 does not exist" );
    auto tEmpty = condition( tStrip.mField, {}, 1.0 );
    expect_refusal( [ & ]() { tEmpty->link_dirichlet_dofs(); }, "names no sideset" );

    tStrip.mField->initialize();
    auto tLate = condition( tStrip.mField, { 10 }, 1.0 );
    expect_refusal( [ & ]() { tLate->link_dirichlet_dofs(); }, "before the dofs are split" );
}

//------------------------------------------------------------------------------

TEST( DirichletPin, ConditionFixesMidNodes )
{
    if ( comm_size() != 1 ) GTEST_SKIP() << "serial-only fixture" ;

    Mesh tMesh( 2, 0, false );
    mesh::ElementFactory tFactory ;
    const real tX[ 6 ] = { 0.0, 1.0, 0.0, 0.5, 0.5, 0.0 };
    const real tY[ 6 ] = { 0.0, 0.0, 1.0, 0.0, 0.5, 0.5 };
    mesh::Element * tTri = tFactory.create_element( ElementType::TRI6, 1 );
    for ( uint k = 0; k < 6; ++k )
    {
        tMesh.nodes().push( new mesh::Node( k + 1, tX[ k ], tY[ k ] ) );
        tTri->insert_node( tMesh.nodes()( k ), k );
    }
    tTri->set_block_id( 1 );
    tMesh.elements().push( tTri );
    mesh::Block * tBlock = new mesh::Block( 1, 1 );
    tBlock->insert_element( tTri );
    tMesh.blocks().push( tBlock );

    mesh::Element * tLine = tFactory.create_element( ElementType::LINE3, 101 );
    tLine->insert_node( tMesh.nodes()( 0 ), 0 );
    tLine->insert_node( tMesh.nodes()( 1 ), 1 );
    tLine->insert_node( tMesh.nodes()( 3 ), 2 );
    mesh::Facet * tFacet = new mesh::Facet( tLine );
    tFacet->set_master( tTri, 0 );
    mesh::SideSet * tSideSet = new mesh::SideSet( 10, 1 );
    tSideSet->insert_facet( tFacet );
    tMesh.sidesets().push( tSideSet );
    tMesh.finalize();

    fem::KernelParameters tParams( & tMesh );
    fem::Kernel tKernel( & tParams );
    fem::DofManager * tField = tKernel.create_field(
        tKernel.create_equation( IwgType::Poisson, ModelDimensionality::TwoD, { 1 }, { 10 } ) );
    tField->set_solver( gDefaultSolver );

    auto tCondition = condition( tField, { 10 }, 1.0 );
    fem::link_dirichlet_conditions( { tCondition.get() }, tField );
    EXPECT_EQ( tCondition->dirichlet_dofs().size(), 3u );
    for ( const id_t tID : { 1, 2, 4 } )
    {
        EXPECT_TRUE( tField->dof( tField->calculate_dof_id( tMesh.node( tID ), 0 ) )->is_fixed() ) << "node " << tID ;
    }
}
