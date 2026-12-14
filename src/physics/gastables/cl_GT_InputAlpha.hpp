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

#ifndef BELFEM_CL_GT_INPUTALPHA_HPP
#define BELFEM_CL_GT_INPUTALPHA_HPP

#include "typedefs.hpp"
#include "cl_Map.hpp"
#include "cl_Ascii.hpp"
#include "cl_GT_GasData.hpp"

namespace belfem
{
    namespace gastables
    {
//------------------------------------------------------------------------------
        // reads the alpha coefficients for a cubic gas
        /**
         * Reader for cubicalpha.inp, the fitted alpha function coefficients of
         * Mahmoodi and Sedigh (DOI 10.1016/j.fluid.2016.12.015).
         * Records are keyed on the Chemical Abstracts Service registry number to join the
         * source tables across different species labels. read_data applies the structural
         * factors of Eq. (14), c1 = 2 C1, c2 = -C2^2, and c3 = (2/3) C3^3.
         *
         * The reader overwrites the GasData critical temperature and pressure with the
         * values of this file so the alpha function and the fitted critical point agree.
         * Without a record, has_cubic() stays false. The cubic model uses the Coquelet
         * correlation only if has_crit() is true, with coefficients from the registry
         * number when available and from the acentric factor otherwise.
         */
        class InputAlpha : public Ascii
        {
            // map to line in buffer
            Map <string, uint> mMap;

//----------------------------------------------------------------------------
        public:
//----------------------------------------------------------------------------

            InputAlpha( const string & aPath );

//----------------------------------------------------------------------------

            ~InputAlpha() = default;

//----------------------------------------------------------------------------

            bool
            entry_exists( GasData * aData );

//----------------------------------------------------------------------------

            void
            read_data( GasData * aData );

//----------------------------------------------------------------------------
        };
//------------------------------------------------------------------------------
    } /* namespace gastables */
} /* namespace belfem */

#endif //BELFEM_CL_GT_INPUTALPHA_HPP
