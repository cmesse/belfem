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

#ifndef BELFEM_CL_GM_HelmholtzTransport_HPP
#define BELFEM_CL_GM_HelmholtzTransport_HPP

#include "typedefs.hpp"
#include "cl_Gas.hpp"
#include "cl_GT_RefGas.hpp"

#include "cl_GM_EoS.hpp"
#include "cl_GM_Helmholtz.hpp"
namespace belfem
{
    namespace gasmodels
    {
//----------------------------------------------------------------------------

        /**
         * Base class for the transport properties of a Helmholtz fluid.
         * The default mu() and lambda() raise BELFEM_ERROR for a fluid without a
         * transport correlation.
         */
        class HelmholtzTransport
        {
//----------------------------------------------------------------------------
        protected:
//----------------------------------------------------------------------------

            Helmholtz         & mEoS ;

//----------------------------------------------------------------------------
        public:
//----------------------------------------------------------------------------

            HelmholtzTransport( Gas & aParent );

            virtual ~HelmholtzTransport() = default ;

//----------------------------------------------------------------------------

            virtual real
            mu( const real T, const real p ) const;

//----------------------------------------------------------------------------

            virtual real
            lambda( const real T, const real p ) const;

//----------------------------------------------------------------------------
        };

//----------------------------------------------------------------------------
    }
}
#endif //BELFEM_CL_GM_HelmholtzTransport_HPP
