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

#ifndef BELFEM_TEST_HEATED_WIRE_HPP
#define BELFEM_TEST_HEATED_WIRE_HPP

#include <cmath>
#include <filesystem>
#include <map>
#include <memory>
#include <set>
#include <stdexcept>
#include <string>
#include <tuple>

#include "cl_Block.hpp"
#include "cl_Element.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_IWG_Timestep.hpp"
#include "cl_Material.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_Mesh_Periodicity.hpp"
#include "cl_ThermalFactory.hpp"
#include "periodic_tape.hpp"
#include "steady_current.hpp"

namespace belfem::test
{
    // the deck for the mesh periodic_wire_layers_tet4: a copper wire with 1 A and fixed steps
    inline const char * const gHeatedWireDeck =
        "mesh\n{\n    file : wire.msh ;\n    unit : mm ;\n}\n\n"
        "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n"
        "    nonlinear\n    {\n        tolerance : 1e-10 ;\n    }\n"
        "    timestep\n    {\n        initial timestep : 2 ms ;\n        maximum timestep : 2 ms ;\n"
        "        simulation time : 10 ms ;\n    }\n}\n\n"
        "materials\n{\n"
        "    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n}\n\n"
        "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
        "topology\n{\n"
        "    air\n    {\n        blocks : 2 ;\n    }\n"
        "    conductor\n    {\n        blocks : 1 ;\n        material : copper ;\n    }\n"
        "    periodic\n    {\n        source : 1, 2, 3 ;\n        target : 23, 24, 28 ;\n    }\n}\n\n"
        "boundary conditions\n{\n    current\n    {\n"
        "        input terminals : 1 ;\n        output terminals : 30 ;\n"
        "        type : constant ;\n        amplitude : 1 A ;\n    }\n}\n" ;

    // thickness of a layer and period of the mesh [m]
    inline constexpr real gLayer      = 0.5e-3 ;
    inline constexpr real gWirePeriod = 4.0e-3 ;

    // the heater covers two layers from here on [m]
    inline real gHeaterStart = 0.0 ;

    inline real
    heater( const real, const real, const real z, const real )
    {
        return z > gHeaterStart && z < gHeaterStart + 2.0 * gLayer ? 1e9 : 0.0 ;
    }

    // a coupled run; the material keeps a pointer to heater(), so only one run exists at a time
    class HeatedWire
    {
        TbulkGuard                             mTbulkGuard ;
        fem::MaxwellFactory                    mFactory ;
        std::shared_ptr< fem::Kernel >         mMagnetic ;
        std::shared_ptr< fem::Controller >     mControl ;
        std::unique_ptr< fem::ThermalFactory > mThermalFactory ;
        std::shared_ptr< fem::Kernel >         mThermal ;

        void
        set_current( const real aCurrent )
        {
            Vector< real > tCurrent( 1, aCurrent );
            static_cast< fem::IWG_Maxwell * >( mMagnetic->dofmgr()->iwg() )->set_currents( tCurrent );
        }

    public:

        HeatedWire( const std::string & aDeck, const uint aFirstLayer ) :
            mFactory( aDeck )
        {
            gHeaterStart = aFirstLayer * gLayer ;

            mMagnetic = mFactory.create_magnetic_kernel();
            mMagnetic->mesh()->field_data( "phi" ).fill( 0.0 );
            mMagnetic->material( "copper" )->set_user_defined_heating( heater );
            mControl = mFactory.create_controller();

            mThermalFactory = std::make_unique< fem::ThermalFactory >( aDeck, mMagnetic.get() );
            mThermal = mThermalFactory->create_thermal_kernel();
            mThermal->mesh()->field_data( "T" ).fill( gTbulk );
            static_cast< fem::IWG_Timestep * >( mThermal->dofmgr()->iwg() )
                ->set_timestepping_method( mControl->euler_method() );
            mControl->set_thermal_kernel( mThermal.get() );

            // load_memdump() needs the currents
            this->set_current( BELFEM_EPS );
        }

        void
        run( const uint aNumSteps )
        {
            for ( uint k=0; k<aNumSteps; ++k )
            {
                mControl->initialize_timestep();
                this->set_current( mFactory.current_BCs()( 0 )->value() );
                mControl->solve_coupled();
                if ( mControl->reset() ) throw std::runtime_error( "the timestep was rejected" );
                mControl->finalize( true );
                mControl->save_IV( "" );
            }
        }

        fem::Controller * control() { return mControl.get() ; }

        // rank 0: pairs of the wire whose nodes belong to different ranks
        uint
        num_split_pairs()
        {
            Mesh * tMesh = mThermal->mesh();
            std::set< const mesh::Node * > tWire ;
            for ( mesh::Element * tElement : tMesh->block( 1 )->elements() )
            {
                for ( uint k=0; k<tElement->number_of_nodes(); ++k ) tWire.insert( tElement->node( k ) );
            }

            const Cell< mesh::Node * > & tMasters = tMesh->periodicity()->master_nodes();
            const Cell< mesh::Node * > & tSlaves  = tMesh->periodicity()->slave_nodes();
            uint aCount = 0 ;
            for ( index_t k=0; k<tMasters.size(); ++k )
            {
                if ( tWire.count( tMasters( k ) ) && tMasters( k )->owner() != tSlaves( k )->owner() ) ++aCount ;
            }
            return aCount ;
        }

        real voltage() { return mMagnetic->mesh()->global_variable( "U_1" )->value() ; }

        // rank 0: temperature by x, y and layer plane, for the wire shifted by aShift layers
        std::map< std::tuple< long, long, long >, real >
        temperatures( const uint aShift = 0 )
        {
            std::map< std::tuple< long, long, long >, real > aValues ;
            const Vector< real > & T = mThermal->mesh()->field_data( "T" );
            const long tNumLayers = std::lround( gWirePeriod / gLayer );

            for ( mesh::Element * tElement : mThermal->mesh()->block( 1 )->elements() )
            {
                for ( uint k=0; k<tElement->number_of_nodes(); ++k )
                {
                    const mesh::Node * tNode = tElement->node( k );
                    const long tPlane = std::lround( tNode->z() / gLayer );
                    const auto tKey = std::make_tuple( std::lround( tNode->x() * 1e9 ),
                                                       std::lround( tNode->y() * 1e9 ),
                                                       ( tPlane + aShift ) % tNumLayers );
                    const real tValue = T( tNode->index() );

                    // the nodes of a pair have one key
                    auto tEntry = aValues.emplace( tKey, tValue );
                    EXPECT_EQ( tEntry.first->second, tValue ) << "node " << tNode->id() ;
                }
            }
            return aValues ;
        }
    };

    inline void
    expect_same_temperatures( const std::map< std::tuple< long, long, long >, real > & aA,
                              const std::map< std::tuple< long, long, long >, real > & aB,
                              const real aTolerance )
    {
        ASSERT_GT( aA.size(), 0u );
        ASSERT_EQ( aA.size(), aB.size() );
        real tWorst = 0.0 ;
        for ( const auto & tEntry : aA )
        {
            auto tHit = aB.find( tEntry.first );
            ASSERT_NE( tHit, aB.end() );
            tWorst = std::max( tWorst, std::abs( tHit->second - tEntry.second ) );
        }
        EXPECT_LT( tWorst, aTolerance );
    }
}

#endif //BELFEM_TEST_HEATED_WIRE_HPP
