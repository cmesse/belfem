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

#ifndef BELFEM_TEST_BAR_IN_AIR_HPP
#define BELFEM_TEST_BAR_IN_AIR_HPP

#include <cmath>
#include <filesystem>
#include <functional>
#include <memory>
#include <string>

#include "cl_ElectricalCircuitFactory.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Dof.hpp"
#include "cl_FEM_DofManager.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_IWG_Timestep.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "cl_ThermalFactory.hpp"
#include "commtools.hpp"
#include "periodic_tape.hpp"
#include "steady_current.hpp"

namespace belfem::test
{
    enum class Drive { Voltage, Current, Circuit };
    enum class Heat { None, Segregated, Coupled };

    inline const std::string gCopper = "    copper\n    {\n        builtin : copper ;\n        RRR : 50 ;\n    }\n" ;
    inline const std::string gYbco   = "    ybco\n    {\n        builtin : ybco ;\n        jc : 1e7 A/m^2 ;\n        n : 15 ;\n"
                                "        ec : 1e-4 V/m ;\n        resistivity type : power-law ;\n    }\n" ;

    inline std::string
    deck( const Drive aDrive, const std::string & aScheme, const std::string & aNonLinear,
          const bool aSuperconductor = false, const std::string & aTimestep = "" )
    {
        std::string aDeck = "mesh\n{\n    file : bar.msh ;\n    unit : mm ;\n}\n\n"
            "solver\n{\n    linear\n    {\n        library : mumps ;\n    }\n"
            "    nonlinear\n    {\n        algorithm : Newton ;\n" + aNonLinear + "    }\n"
            "    timestep\n    {\n        initial timestep : 0.25 ms ;\n        maximum timestep : 2 ms ;\n"
            "        simulation time : 1 s ;\n        scheme : " + aScheme + " ;\n" + aTimestep + "    }\n}\n\n"
            "materials\n{\n" + ( aSuperconductor ? gYbco : gCopper ) + "}\n\n"
            "homology\n{\n    algorithm : generalized pellikka ;\n}\n\n"
            "topology\n{\n    air\n    {\n        blocks : 2 ;\n    }\n    "
            + ( aSuperconductor ? "superconductor\n    {\n        blocks : 1 ;\n        material : ybco ;\n    }\n"
                                : "conductor\n    {\n        blocks : 1 ;\n        material : copper ;\n    }\n" )
            + "}\n\n" ;

        const std::string tShape = "        type : sine ;\n        period : 40 ms ;\n    }\n}\n" ;
        switch ( aDrive )
        {
            case Drive::Voltage :
                return aDeck + "boundary conditions\n{\n    voltage\n    {\n        input terminals : [1] ;\n"
                       "        length : 1 m ;\n        amplitude : 1 mV ;\n" + tShape ;
            case Drive::Current :
                return aDeck + "boundary conditions\n{\n    current\n    {\n        input terminals : [1] ;\n"
                       "        amplitude : 30 A ;\n" + tShape ;
            default :
                return aDeck + "boundary conditions\n{\n}\n\ncircuit\n{\n    file : drive.cir ;\n    topology\n    {\n"
                       "        terminal pair\n        {\n            label : Z1 ;\n            node + : live ;\n"
                       "            node - : 0 ;\n            input terminals : [1] ;\n            length : 1 m ;\n"
                       "        }\n    }\n}\n" ;
        }
    }

    class Bar
    {
        TbulkGuard                         mTbulkGuard ;
        fem::MaxwellFactory                mFactory ;
        std::unique_ptr< electronics::ElectricalCircuitFactory > mCircuit ;
        std::shared_ptr< fem::Kernel >     mKernel ;
        std::shared_ptr< fem::Controller > mControl ;
        std::unique_ptr< fem::ThermalFactory > mThermalFactory ;
        std::shared_ptr< fem::Kernel >     mThermal ;
        const bool                         mSegregated ;

        void
        set_currents()
        {
            auto tBCs = mFactory.current_BCs();
            Vector< real > tCurrents( tBCs.size(), BELFEM_EPS );
            for ( uint k = 0; k < tBCs.size(); ++k ) tCurrents( k ) = tBCs( k )->value();
            static_cast< fem::IWG_Maxwell * >( mKernel->dofmgr()->iwg() )->set_currents( tCurrents );
        }

    public:

        uint mNumRejected = 0 ;

        //! aWrap can put a stand-in between the controller and the circuit
        Bar( const std::string & aDeck, const Drive aDrive, const Heat aHeat = Heat::None, const real aT = 77.0,
             const std::function< Circuit * ( Circuit * ) > & aWrap = {} ) :
            mFactory( aDeck ), mSegregated( aHeat == Heat::Segregated )
        {
            gTbulk = aT ;
            if ( aDrive == Drive::Circuit )
            {
                mCircuit = std::make_unique< electronics::ElectricalCircuitFactory >( aDeck, mFactory.boundary_conditions() );
            }
            mKernel = mFactory.create_magnetic_kernel();
            mKernel->mesh()->field_data( "phi" ).fill( 0.0 );
            Vector< real > tCurrents( mFactory.current_BCs().size(), BELFEM_EPS );
            static_cast< fem::IWG_Maxwell * >( mKernel->dofmgr()->iwg() )->set_currents( tCurrents );
            mControl = mFactory.create_controller();
            // like the executable, which passes nullptr for a deck without a circuit
            Circuit * tCircuit = mCircuit ? mCircuit->circuit() : nullptr ;
            mControl->set_circuit( aWrap ? aWrap( tCircuit ) : tCircuit );
            if ( aHeat != Heat::None )
            {
                mThermalFactory = std::make_unique< fem::ThermalFactory >( aDeck, mKernel.get() );
                mThermal = mThermalFactory->create_thermal_kernel();
                mThermal->mesh()->field_data( "T" ).fill( gTbulk );
                static_cast< fem::IWG_Timestep * >( mThermal->dofmgr()->iwg() )->set_timestepping_method( mControl->euler_method() );
                mControl->set_thermal_kernel( mThermal.get() );
            }
            mControl->load_memdump( "memdump.hdf5" );
        }

        void
        start()
        {
            if ( mSegregated ) mControl->initialize_magnetic();
            else               mControl->initialize_timestep();
            this->set_currents();
        }

        void
        attempt()
        {
            this->start();
            if ( ! mSegregated )
            {
                mControl->solve_coupled();
                return ;
            }
            mControl->solve_magnetic();
            this->heat();
        }

        void
        heat()
        {
            while ( ! mControl->reset() && std::abs( mControl->time() - mControl->time_thermal() ) > 1e-12 )
            {
                mControl->initialize_thermal();
                mControl->solve_thermal();
            }
        }

        void
        step( const bool aSave = true )
        {
            for ( this->attempt(); mControl->reset(); this->attempt() ) ++mNumRejected ;
            mControl->finalize( aSave );
            if ( aSave ) mControl->save_IV( "" );
        }

        fem::Controller & control() { return *mControl ; }
        fem::DofManager & dofs()    { return *mKernel->dofmgr() ; }
        real delta_time()           { return static_cast< fem::IWG_Timestep * >( mKernel->dofmgr()->iwg() )->delta_time() ; }
        real attempted_time()       { return mKernel->mesh()->time_stamp() ; }
        uint order()                { return static_cast< fem::IWG_Timestep * >( mKernel->dofmgr()->iwg() )->order_active() ; }
        real global( const std::string & aLabel ) { return mKernel->mesh()->global_variable( aLabel )->value() ; }
        real imposed()              { return mKernel->boundary_conditions()( 0 )->value() ; }
        real & loss()               { return mKernel->mesh()->global_variable( "dotQ" )->value() ; }
        fem::IWG_Timestep & equation() { return *static_cast< fem::IWG_Timestep * >( mKernel->dofmgr()->iwg() ) ; }
        fem::Kernel & thermal()     { return *mThermal ; }
        //! Collective. A rank without heated elements keeps an old order.
        uint
        thermal_order()
        {
            uint tOrder = static_cast< fem::IWG_Timestep * >( mThermal->dofmgr()->iwg() )->order_active(), tHighest = 0 ;
            allreduce( &tOrder, &tHighest, 1 );
            return tHighest ;
        }

        real terminal_current()     { return mKernel->dofmgr()->abstract_dofs()( 0 )->value() ; }
    };

    inline void
    copy_bar( const std::string & aMesh = "bar_in_air_tri3.msh" )
    {
        if ( comm_rank() == 0 )
        {
            std::filesystem::copy_file( std::string( BELFEM_TEST_MESHES ) + "/" + aMesh, "bar.msh" );
        }
        comm_barrier();
    }

    inline const std::string gTight = "        tolerance : 1e-12 ;\n        energy tolerance : 0 ;\n" ;
}

#endif
