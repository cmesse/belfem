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


#ifndef BELFEM_GM_TESTACCESS_HPP
#define BELFEM_GM_TESTACCESS_HPP

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"
#include "cl_Gas.hpp"
#include "cl_GM_EoS_Cubic.hpp"
#include "cl_GM_Helmholtz.hpp"

namespace belfem
{
    namespace gasmodels
    {
        /**
         * the friend the gas model classes declare for the unit tests.
         * every test file of an executable must include this header and no
         * other definition of the struct
         */
        struct TestAccess
        {
            static real
            a( const EoS_Cubic & aEoS, const real aT )
            {
                return aEoS.a( aT );
            }

            static real
            dadT( const EoS_Cubic & aEoS, const real aT )
            {
                return aEoS.dadT( aT );
            }

            //! virtual call: reaches the override of the fluid
            static real
            pi_vap( const Helmholtz & aEoS, const real aT )
            {
                return aEoS.pi_vap( aT );
            }

            static real
            dpvap_dT( const Helmholtz & aEoS, const real aT, const real aPvap, const real aPiVap )
            {
                return aEoS.dpvap_dT( aT, aPvap, aPiVap );
            }

            static const Vector< real > &
            transport_fractions( const Gas & aGas )
            {
                return aGas.transport_fractions();
            }

            static Cell< index_t > &
            transport_species( Gas & aGas )
            {
                return aGas.mTransportSpecies ;
            }

            static real &
            work_temperature( Gas & aGas )
            {
                return aGas.mWorkTemperature ;
            }

            static Matrix< real > &
            work_matrix( Gas & aGas )
            {
                return aGas.mWorkMatrix ;
            }
        };
    }
}
#endif //BELFEM_GM_TESTACCESS_HPP
