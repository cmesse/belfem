/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "cl_Communicator.hpp"
#include "cl_Vector.hpp"
#include "constants.hpp"
#include "cl_Gas.hpp"

using namespace belfem;
using namespace belfem::gastables;
using namespace belfem::gasmodels;

/*
 * Helmholtz::set_reference_point() forces h and s of the real fluid to the standard
 * state values of the Chemical Equilibrium with Applications model at 298.15 K and 1 bar.
 * Away from that state, agreement depends on the two models' ideal gas caloric fits.
 */
TEST( GASMODELS, Gas_ReferenceState )
{
    const Cell< string > tSpecies = { "H2", "O2", "N2", "CH4" } ;

    const real p = gastables::gPref ;

    for( uint k = 0; k < tSpecies.size(); ++k )
    {
        Gas tHelmholtz( tSpecies( k ), GasModel::HELMHOLTZ );
        Gas tIdealGas ( tSpecies( k ), GasModel::IDGAS );

//----------------------------------------------------------------------------
// at the reference state itself
//----------------------------------------------------------------------------

        const real T0 = gastables::gTref ;

        EXPECT_NEAR( tHelmholtz.s( T0, p ) / tIdealGas.s( T0, p ), 1.0, 1e-6 );
        EXPECT_NEAR( ( tHelmholtz.h( T0, p ) - tIdealGas.h( T0, p ) ) / ( tIdealGas.cp( T0, p ) * T0 ), 0.0, 1e-6 );

//----------------------------------------------------------------------------
// away from it
//----------------------------------------------------------------------------

        /*
         * 273.15 K at 1 bar. All four fluids are well into the gas phase here,
         * so the real gas departure is small and what remains is the
         * difference between the two caloric representations. Measured worst
         * case over the four is 0.006 % on entropy.
         */
        const real T1 = 273.15 ;

        // measured worst case over the four fluids: 0.006 %
        EXPECT_NEAR( tHelmholtz.s( T1, p ) / tIdealGas.s( T1, p ), 1.0, 1e-4 );

        // enthalpy against cp T, not h, which is near zero at the standard datum; measured worst case 3.2e-4 (CH4)
        EXPECT_NEAR( ( tHelmholtz.h( T1, p ) - tIdealGas.h( T1, p ) ) / ( tIdealGas.cp( T1, p ) * T1 ), 0.0, 5e-4 );

        /*
         * Heat capacity is a looser story and deliberately checked looser: the
         * Helmholtz ideal gas part and the CEA polynomial are independent fits
         * of the same quantity and differ by up to 0.4 % here. That is a real
         * difference between the two models, not an offset that could be
         * removed.
         */
        EXPECT_NEAR( tHelmholtz.cp( T1, p ) / tIdealGas.cp( T1, p ), 1.0, 1e-2 );
    }
}
