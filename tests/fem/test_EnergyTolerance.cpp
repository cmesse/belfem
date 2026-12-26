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
#include <filesystem>
#include <memory>
#include <string>

#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_IWG_Timestep.hpp"
#include "cl_Mesh.hpp"
#include "cl_ThermalFactory.hpp"
#include "commtools.hpp"
#include "support/periodic_tape.hpp"
#include "support/steady_current.hpp"

using namespace belfem;
using namespace belfem::test;

namespace
{
    // a superconducting block in air under a field ramp of 1 T/s, steps of at most 10 ms
    std::string
    deck( const std::string & aNonLinear )
    {
        return "mesh\n{\n    file : block.msh ;\n    unit : mm ;\n}\n\n"
               "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n"
               "    nonlinear\n    {\n" + aNonLinear + "    }\n"
               "    timestep\n    {\n        initial timestep : 10 ms ;\n        maximum timestep : 10 ms ;\n"
               "        simulation time : 1 s ;\n    }\n}\n\n"
               "materials\n{\n    ybco\n    {\n        builtin : ybco ;\n        jc : 1e8 A/m^2 ;\n"
               "        n : 25 ;\n        ec : 1e-4 V/m ;\n        resistivity type : power-law ;\n    }\n}\n\n"
               "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
               "topology\n{\n"
               "    superconductor\n    {\n        blocks : 1 ;\n        material : ybco ;\n    }\n"
               "    air\n    {\n        blocks : 2 ;\n    }\n}\n\n"
               "boundary conditions\n{\n    background\n    {\n        sidesets : 7:12 ;\n"
               "        direction : 0, 0, 1 ;\n        type : ramp ;\n        amplitude : 1 T ;\n"
               "        period : 1 s ;\n        offset : 0 s ;\n    }\n}\n" ;
    }

    struct Result
    {
        real loss = 0.0 ;
        real maxExcess = 0.0 ;   // largest ratio of residual work to its default limit
        uint rejected = 0 ;
        index_t missed = 0 ;
    };

    // only rejected is valid on every rank, the rest on rank 0
    Result
    run( const std::string & aNonLinear, const uint aNumSteps, const bool aCoupledLoop = true,
         const bool aHeat = false )
    {
        ScratchDir tDir ;
        std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/block_in_air_tet4.msh", "block.msh" );
        TbulkGuard tGuard ;
        const std::string tDeck = tDir.write( "input.conf", deck( aNonLinear ) );
        fem::MaxwellFactory tFactory( tDeck );
        std::shared_ptr< fem::Kernel > tKernel = tFactory.create_magnetic_kernel();
        tKernel->mesh()->field_data( "phi" ).fill( 0.0 );
        std::shared_ptr< fem::Controller > tControl = tFactory.create_controller();
        std::unique_ptr< fem::ThermalFactory > tThermalFactory ;
        std::shared_ptr< fem::Kernel > tThermal ;
        if ( aHeat )
        {
            tThermalFactory = std::make_unique< fem::ThermalFactory >( tDeck, tKernel.get() );
            tThermal = tThermalFactory->create_thermal_kernel();
            tThermal->mesh()->field_data( "T" ).fill( gTbulk );
            static_cast< fem::IWG_Timestep * >( tThermal->dofmgr()->iwg() )
                ->set_timestepping_method( tControl->euler_method() );
            tControl->set_thermal_kernel( tThermal.get() );
        }
        Vector< real > tCurrents( tFactory.current_BCs().size(), BELFEM_EPS );
        static_cast< fem::IWG_Maxwell * >( tKernel->dofmgr()->iwg() )->set_currents( tCurrents );
        tControl->load_memdump( "memdump.hdf5" );

        Result aResult ;
        for ( uint k=0; k<aNumSteps; ++k )
        {
            const real tStart = tControl->time();
            if ( aCoupledLoop )
            {
                tControl->initialize_timestep();
                tControl->solve_coupled();
            }
            else
            {
                tControl->initialize_magnetic();
                tControl->solve_magnetic();
            }
            if ( tControl->reset() )
            {
                ++aResult.rejected ;
                continue ;
            }

            if ( comm_rank() == 0 )
            {
                // reference for residual_work() from the accepted dof values and the residual
                real tNodes = 0.0, tEdges = 0.0 ;
                for ( fem::Dof * tDof : tKernel->dofmgr()->dofs() )
                {
                    if ( tDof->is_fixed() ) continue ;
                    ( tDof->is_edge() ? tEdges : tNodes )
                        += tDof->value() * tKernel->dofmgr()->rhs_vector()( tDof->index() );
                }
                const real tLoss = ( tControl->time() - tStart )
                                 * tKernel->mesh()->global_variable( "dotQ" )->value();
                aResult.loss += tLoss ;
                const real tWork = std::abs( tNodes ) + std::abs( tEdges );
                const real tScale = tKernel->dofmgr()->residual_work_scale();
                EXPECT_NEAR( tKernel->dofmgr()->residual_work(), tWork, 1e-15 * tScale );
                const real tFloor = 1e-14 * tKernel->dofmgr()->residual_work_scale();
                aResult.maxExcess = std::max( aResult.maxExcess, tWork / std::max( 1e-3 * tLoss, tFloor ) );
            }
            tControl->finalize( aHeat );
        }
        aResult.missed = tControl->num_energy_missed_steps();
        return aResult ;
    }

    const std::string gNewton = "        algorithm : Newton ;\n        max iterations : 40 ;\n" ;
}

//------------------------------------------------------------------------------

TEST( EnergyTolerance, ALooseResidualKeepsTheLoss )
{
    const Result tTight = run( gNewton + "        tolerance : 1e-11 ;\n        energy tolerance : 0 ;\n", 12 );
    const Result tOff   = run( gNewton + "        tolerance : 1e-5 ;\n        energy tolerance : 0 ;\n", 12 );
    const Result tOn    = run( gNewton + "        tolerance : 1e-5 ;\n", 12 );

    EXPECT_EQ( tTight.rejected, 0u );
    EXPECT_EQ( tOff.rejected, 0u );
    EXPECT_EQ( tOn.rejected, 0u );
    if ( comm_rank() == 0 )
    {
        EXPECT_GT( tTight.loss, 0.0 );
        EXPECT_GT( tOff.loss, 10.0 * tTight.loss );
        EXPECT_NEAR( tOn.loss, tTight.loss, 2e-3 * tTight.loss );
        EXPECT_GT( tOff.maxExcess, 500.0 );
        EXPECT_LE( tOn.maxExcess, 1.0 + 1e-9 );
    }
}

//------------------------------------------------------------------------------

TEST( EnergyTolerance, AnUnreachableToleranceIsReported )
{
    // 1e-14 is out of reach for Picard here
    const std::string tKeys = "        algorithm : Picard ;\n        max iterations : 6 ;\n"
                              "        tolerance : 1e-2 ;\n        energy tolerance : 1e-14 ;\n" ;
    for ( const bool tCoupledLoop : { true, false } )
    {
        const Result tRun = run( tKeys, 6, tCoupledLoop );
        EXPECT_EQ( tRun.rejected, 0u );
        if ( comm_rank() == 0 )
        {
            EXPECT_GT( tRun.maxExcess, 1.0 );
            EXPECT_GE( tRun.missed, 1u );
            EXPECT_LE( tRun.missed, 6u );
        }
    }
}

//------------------------------------------------------------------------------

TEST( EnergyTolerance, AFailedAttemptReturnsToTheCertifiedState )
{
    // the second Picard solve raises the residual above the target again
    const std::string tKeys = "        algorithm : Picard ;\n        max iterations : 2 ;\n"
                              "        min iterations : 1 ;\n        tolerance : 1e-7 ;\n" ;
    struct { bool coupledLoop ; bool heat ; } tCases[ 3 ] = { { true, false }, { false, false }, { true, true } };
    for ( const auto & tCase : tCases )
    {
        const Result tOff = run( tKeys + "        energy tolerance : 0 ;\n", 6, tCase.coupledLoop, tCase.heat );
        const Result tOn  = run( tKeys, 6, tCase.coupledLoop, tCase.heat );
        EXPECT_EQ( tOff.rejected, 0u );
        EXPECT_EQ( tOn.rejected, 0u );
        if ( comm_rank() == 0 )
        {
            EXPECT_EQ( tOff.missed, 0u );
            EXPECT_GE( tOn.missed, 1u );
        }
    }
}

//------------------------------------------------------------------------------

TEST( EnergyTolerance, HoldsWithHeat )
{
    const Result tTight = run( gNewton + "        tolerance : 1e-11 ;\n        energy tolerance : 0 ;\n",
                               12, true, true );
    const Result tOn    = run( gNewton + "        tolerance : 1e-5 ;\n", 12, true, true );
    EXPECT_EQ( tTight.rejected, 0u );
    EXPECT_EQ( tOn.rejected, 0u );
    if ( comm_rank() == 0 )
    {
        EXPECT_NEAR( tOn.loss, tTight.loss, 2e-3 * tTight.loss );
        EXPECT_EQ( tOn.missed, 0u );
    }
}

//------------------------------------------------------------------------------

TEST( EnergyTolerance, ABackgroundFieldInThePlaneReachesTheAirIn2D )
{
    std::string tDeck = deck( "        tolerance : 1e-9 ;\n" );
    const auto tReplace = [ & ]( const std::string & aOld, const std::string & aNew )
    {
        ASSERT_NE( tDeck.find( aOld ), std::string::npos );
        tDeck.replace( tDeck.find( aOld ), aOld.size(), aNew );
    };
    tReplace( "7:12", "5:8" );
    tReplace( "0, 0, 1", "0.6, 0.8, 0" );

    ScratchDir tDir ;
    std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/bar_in_air_tri3.msh", "block.msh" );
    TbulkGuard tGuard ;
    fem::MaxwellFactory tFactory( tDir.write( "input.conf", tDeck ) );
    std::shared_ptr< fem::Kernel > tKernel = tFactory.create_magnetic_kernel();
    tKernel->mesh()->field_data( "phi" ).fill( 0.0 );
    std::shared_ptr< fem::Controller > tControl = tFactory.create_controller();
    Vector< real > tCurrents( tFactory.current_BCs().size(), BELFEM_EPS );
    static_cast< fem::IWG_Maxwell * >( tKernel->dofmgr()->iwg() )->set_currents( tCurrents );
    tControl->load_memdump( "memdump.hdf5" );
    tControl->initialize_timestep();
    tControl->solve_coupled();
    ASSERT_FALSE( tControl->reset() );

    if ( comm_rank() == 0 )
    {
        // h = -grad( phi ) from the corners of the air; the bar disturbs it by about (1/10)^2
        const Vector< real > & tPhi = tKernel->mesh()->field_data( "phi" );
        const auto tCorner = [ & ]( const real aX, const real aY )
        {
            for ( mesh::Node * tNode : tKernel->mesh()->nodes() )
            {
                if ( std::abs( tNode->x() - aX ) < 1e-9 && std::abs( tNode->y() - aY ) < 1e-9 )
                {
                    return tPhi( tNode->index() );
                }
            }
            return BELFEM_QUIET_NAN ;
        };
        const real tHx = -( tCorner( 0.01, -0.01 ) - tCorner( -0.01, -0.01 ) ) / 0.02 ;
        const real tHy = -( tCorner( -0.01, 0.01 ) - tCorner( -0.01, -0.01 ) ) / 0.02 ;
        const real tH  = 1e-2 / ( 4e-7 * 3.14159265358979 );
        EXPECT_NEAR( tHx, 0.6 * tH, 0.03 * tH );
        EXPECT_NEAR( tHy, 0.8 * tH, 0.03 * tH );
    }
}
