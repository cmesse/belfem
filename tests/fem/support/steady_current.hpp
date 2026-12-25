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

#ifndef BELFEM_TEST_STEADY_CURRENT_HPP
#define BELFEM_TEST_STEADY_CURRENT_HPP

#include <stdexcept>

#include "cl_FEM_Controller.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_IWG_Maxwell.hpp"
#include "cl_MaxwellFactory.hpp"
#include "cl_Mesh.hpp"
#include "globals.hpp"

namespace belfem
{
namespace test
{
    struct TbulkGuard
    {
        const real mSaved ;
        TbulkGuard() : mSaved( gTbulk ) { gTbulk = 77.0 ; }
        ~TbulkGuard() { gTbulk = mSaved ; }
    };

    struct Steady
    {
        real mVoltage = BELFEM_QUIET_NAN ;
        real mDrift   = BELFEM_QUIET_NAN ;   // difference of the last two values of U_1
    };

    // needs a current with the voltage U_1, and two steps for a finite drift
    inline Steady
    run_steady( fem::MaxwellFactory & aFactory, fem::Kernel * aKernel )
    {
        aKernel->mesh()->field_data( "phi" ).fill( 0.0 );
        auto tControl = aFactory.create_controller();
        auto tBCs = aFactory.current_BCs();
        auto tIWG = static_cast< fem::IWG_Maxwell * >( aKernel->dofmgr()->iwg() );

        Steady aSteady ;
        Vector< real > tCurrents( tBCs.size(), BELFEM_EPS );
        tIWG->set_currents( tCurrents );

        while ( tControl->time() < tControl->simulation_time() )
        {
            tControl->initialize_timestep();
            for ( uint k=0; k<tBCs.size(); ++k ) tCurrents( k ) = tBCs( k )->value();
            tIWG->set_currents( tCurrents );
            tControl->solve_coupled();
            if ( tControl->reset() ) throw std::runtime_error( "rejected step" );
            tControl->finalize( true );
            tControl->save_IV( "" );

            const real tVoltage = aKernel->mesh()->global_variable( "U_1" )->value();
            aSteady.mDrift   = tVoltage - aSteady.mVoltage ;
            aSteady.mVoltage = tVoltage ;
        }
        return aSteady ;
    }
}
}

#endif
