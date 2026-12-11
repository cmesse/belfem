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


#ifndef BELFEM_GT_TESTACCESS_HPP
#define BELFEM_GT_TESTACCESS_HPP

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_GT_GasData.hpp"
#include "cl_GT_HeatPoly.hpp"
#include "cl_GT_TransportPoly.hpp"
#include "cl_GT_RefGas.hpp"

namespace belfem
{
    namespace gastables
    {
        /**
         * the friend the gas table classes declare for the unit tests.
         * every test file of an executable must include this header and no
         * other definition of the struct
         */
        struct TestAccess
        {
            static void
            set_label( GasData & aData, const string & aLabel )
            {
                aData.set_label( aLabel );
            }

            static Cell< HeatPoly * > &
            heat_polys( RefGas & aGas )
            {
                return aGas.mHeatPolys ;
            }

            static Cell< TransportPoly * > &
            viscosity_polys( RefGas & aGas )
            {
                return aGas.mViscosityPolys ;
            }

            static Cell< TransportPoly * > &
            conductivity_polys( RefGas & aGas )
            {
                return aGas.mConductivityPolys ;
            }

            static bool &
            have_conductivity( RefGas & aGas )
            {
                return aGas.mHaveConductivity ;
            }

            static const Vector< real > &
            coefficients( const HeatPoly & aPoly )
            {
                return aPoly.mCoefficients ;
            }

            static const Vector< real > &
            coefficients( const TransportPoly & aPoly )
            {
                return aPoly.mCoefficients ;
            }

            //! the member as stored; HeatPoly::enthalpy_constant() returns it times Rm
            static real
            stored_enthalpy_constant( const HeatPoly & aPoly )
            {
                return aPoly.mEnthalpyConstant ;
            }

            //! the member as stored; HeatPoly::entropy_constant() returns it times Rm
            static real
            stored_entropy_constant( const HeatPoly & aPoly )
            {
                return aPoly.mEntropyConstant ;
            }
        };
    }
}
#endif //BELFEM_GT_TESTACCESS_HPP
