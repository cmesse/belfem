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

#include <cmath>
#include <memory>
#include <string>

#include "typedefs.hpp"
#include "constants.hpp"
#include "cl_Block.hpp"
#include "cl_Cell.hpp"
#include "cl_Element_Factory.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_Calculator.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Element.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_KernelParameters.hpp"
#include "cl_IF_InterpolationFunctionFactory.hpp"
#include "cl_IWG.hpp"
#include "cl_Matrix.hpp"
#include "cl_Mesh.hpp"
#include "cl_Node.hpp"
#include "cl_Pipette.hpp"
#include "en_IWGs.hpp"
#include "en_SolverEnums.hpp"
#include "fn_det.hpp"
#include "meshtools.hpp"

using namespace belfem;

namespace
{
    // Without aBend, edges are straight and faces plane, but the Jacobian of quads, prisms and hexes varies.
    void
    fill_mesh( Mesh & aMesh, const ElementType aType, const real aBend = 0.0 )
    {
        fem::InterpolationFunctionFactory tFunctions ;
        std::unique_ptr< fem::InterpolationFunction > tFunction( tFunctions.create_lagrange_function( aType ) );
        Matrix< real > tXi ;
        tFunction->param_coords( tXi );

        const GeometryType tShape = mesh::geometry_type( aType );
        const real tTaper = tShape == GeometryType::TRI || tShape == GeometryType::TET ? 0.0 : 0.2 ;

        mesh::ElementFactory tFactory ;
        mesh::Element * tElement = tFactory.create_element( aType, 1 );
        for ( uint k=0; k<tElement->number_of_nodes(); ++k )
        {
            const real u = tXi( 0, k ), v = tXi( 1, k );
            if ( tXi.n_rows() == 2 )
            {
                aMesh.nodes().push( new mesh::Node( k + 1, 3.0 + u * ( 1.0 + tTaper * v ) + 0.1 * v + aBend * v * v, 2.0 + v + 0.3 * u ) );
            }
            else
            {
                const real w = tXi( 2, k ), s = 1.0 + tTaper * w ;
                aMesh.nodes().push( new mesh::Node( k + 1, s * u + 0.1 * w + aBend * v * v, s * ( v + 0.2 * u ), w + 0.3 * u * s ) );
            }
            tElement->insert_node( aMesh.nodes()( k ), k );
        }
        tElement->set_block_id( 1 );
        mesh::Block * tBlock = new mesh::Block( 1, 1 );
        tBlock->insert_element( tElement );
        aMesh.blocks().push( tBlock );
        aMesh.finalize();
    }

    Matrix< real >
    coordinates( Mesh & aMesh )
    {
        Matrix< real > aX( aMesh.nodes().size(), aMesh.number_of_dimensions() );
        for ( uint j=0; j<aX.n_cols(); ++j )
        {
            for ( uint i=0; i<aX.n_rows(); ++i ) aX( i, j ) = aMesh.nodes()( i )->x( j );
        }
        return aX ;
    }

    // A straight element gives the same geometry with either flag, a bent one needs the flag.
    void
    expect_geometry( const ElementType aType, const ModelDimensionality aDimensionality, const real aBend = 0.0 )
    {
        SCOPED_TRACE( to_string( aType ) + ", model " + std::to_string( static_cast< int >( aDimensionality ) ) + ", bend " + std::to_string( aBend ) );
        const uint tDimension = mesh::dimension( aType );

        Mesh tMesh( tDimension, 0, true );
        fill_mesh( tMesh, aType, aBend );
        const Matrix< real > tX( coordinates( tMesh ) );
        fem::KernelParameters tParams( tMesh );
        fem::Kernel tKernel( & tParams );
        fem::DofManager * tField = tKernel.create_field(
            tKernel.create_equation( IwgType::StaticHeatConduction, aDimensionality, { 1 }, {} ) );
        tField->set_solver( gDefaultSolver );
        tField->initialize();

        fem::Block * tBlock = tField->block( 1 );
        fem::Element * tElement = tBlock->elements()( 0 );
        fem::Calculator * tCalc = tBlock->calculator();
        EXPECT_EQ( tElement->element()->is_curved(), aBend != 0.0 );

        const fem::IntegrationData * tTable = tBlock->integration();

        for ( const bool tFlag : { false, true, false } )
        {
            SCOPED_TRACE( tFlag ? "flag set" : "flag cleared" );
            if ( tFlag ) tElement->element()->set_curved_flag(); else tElement->element()->unset_curved_flag();
            tCalc->link( tElement );
            if ( aBend != 0.0 && ! tFlag )
            {
                if ( aType == ElementType::TRI6 || aType == ElementType::TET10 )
                {
                    if ( aDimensionality == ModelDimensionality::TwoD || aDimensionality == ModelDimensionality::ThreeD )
                    {
                        EXPECT_EQ( tCalc->dV( 0 ), tCalc->dV( tTable->weights().length() - 1 ) );
                    }
                }
                continue ;
            }

            for ( uint k=0; k<tTable->weights().length(); ++k )
            {
                const Matrix< real > tJ( tTable->dNdXi( k ) * tX );
                real tWeight = det( tJ );
                if ( aDimensionality == ModelDimensionality::AxSymmX || aDimensionality == ModelDimensionality::AxSymmY )
                {
                    const uint tAxis = aDimensionality == ModelDimensionality::AxSymmX ? 1 : 0 ;
                    real tRadius = 0.0 ;
                    for ( uint i=0; i<tX.n_rows(); ++i ) tRadius += tTable->phi( k )( i ) * tX( i, tAxis );
                    tWeight *= 2.0 * constant::pi * tRadius ;
                }

                EXPECT_NEAR( tCalc->dV( k ) / tWeight, 1.0, 1e-12 ) << "before B, point " << k ;
                const Matrix< real > tB( tCalc->B( k ) );
                const Matrix< real > tDiff( tJ * tB - tTable->dNdXi( k ) );
                for ( uint j=0; j<tDiff.n_cols(); ++j )
                {
                    for ( uint i=0; i<tDimension; ++i ) EXPECT_NEAR( tDiff( i, j ), 0.0, 1e-12 );
                }
                for ( uint j=0; j<tDimension; ++j )
                {
                    for ( uint i=0; i<tDimension; ++i ) EXPECT_NEAR( tCalc->J( k )( i, j ), tJ( i, j ), 1e-12 );
                }
                EXPECT_NEAR( tCalc->dV( k ) / tWeight, 1.0, 1e-12 ) << "after B, point " << k ;
            }
        }
    }

    real
    volume( const ElementType aType, const real aBend )
    {
        fem::IntegrationData tData( aType );
        tData.populate( 6 );
        Mesh tMesh( mesh::dimension( aType ), 0, true );
        fill_mesh( tMesh, aType, aBend );
        const Matrix< real > tX( coordinates( tMesh ) );
        real aVolume = 0.0 ;
        for ( uint k=0; k<tData.weights().length(); ++k )
        {
            aVolume += tData.weights()( k ) * det( Matrix< real >( tData.dNdXi( k ) * tX ) );
        }
        return aVolume ;
    }
}

TEST( CurvedFlag, SurfaceGeometry )
{
    if ( comm_size() > 1 ) GTEST_SKIP() << "serial";
    for ( const real tBend : { 0.0, 0.1 } )
    {
        expect_geometry( ElementType::TRI6, ModelDimensionality::TwoD, tBend );
        expect_geometry( ElementType::TRI6, ModelDimensionality::AxSymmX, tBend );
        expect_geometry( ElementType::TRI6, ModelDimensionality::AxSymmY, tBend );
    }
}

TEST( CurvedFlag, VolumeGeometry )
{
    if ( comm_size() > 1 ) GTEST_SKIP() << "serial";
    for ( const ElementType tType : { ElementType::TET10, ElementType::HEX20, ElementType::HEX27 } )
    {
        expect_geometry( tType, ModelDimensionality::ThreeD );
        expect_geometry( tType, ModelDimensionality::ThreeD, 0.1 );
    }
}

TEST( CurvedFlag, PipetteMeasures )
{
    if ( comm_size() > 1 ) GTEST_SKIP() << "serial";
    mesh::Pipette tReused ;
    for ( const ElementType tType : { ElementType::TET4, ElementType::TRI6, ElementType::QUAD8, ElementType::QUAD9, ElementType::TET10,
                                      ElementType::PENTA15, ElementType::PENTA18, ElementType::HEX20, ElementType::HEX27 } )
    {
        for ( const real tBend : { 0.0, 0.1 } )
        {
            SCOPED_TRACE( to_string( tType ) + ", bend " + std::to_string( tBend ) );
            const real tVolume = volume( tType, tBend );
            Mesh tMesh( mesh::dimension( tType ), 0, true );
            fill_mesh( tMesh, tType, tBend );
            mesh::Element * tElement = tMesh.block( 1 )->elements()( 0 );

            mesh::Pipette tFresh ;
            tFresh.set_element_type( tType );
            tReused.set_element_type( tType );
            for ( const bool tFlag : { false, true } )
            {
                if ( tBend != 0.0 && ! tFlag ) continue ;
                if ( tFlag ) tElement->set_curved_flag(); else tElement->unset_curved_flag();
                EXPECT_NEAR( tFresh.measure( tElement ) / tVolume, 1.0, 1e-12 );
                EXPECT_NEAR( tReused.measure( tElement ) / tVolume, 1.0, 1e-12 );
            }
        }
    }
}
