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

#ifndef BELFEM_FN_SPICE_NUMBER_HPP
#define BELFEM_FN_SPICE_NUMBER_HPP

#include "typedefs.hpp"

namespace belfem
{
    namespace electronics
    {
//-----------------------------------------------------------------------------

        /**
         * Convert one SPICE number token into its SI value.
         *
         * Implements the ngspice manual's "Ngspice scale factors" table and
         * "Letters following a number" rule. An integer or floating-point number
         * may have an integer exponent and a case-insensitive scale factor.
         *
         *   T = 1e12   G = 1e9    Meg = 1e6   K = 1e3    mil = 25.4e-6
         *   m = 1e-3   u = 1e-6   n = 1e-9    p = 1e-12  f = 1e-15  a = 1e-18
         *
         * Longest match wins. Letters after the number or scale factor are ignored.
         * F is the femto scale factor and A is the atto scale factor.
         * Conversion is locale-independent (std::from_chars).
         * BELFEM_ERROR rejects a missing leading number, non-letter suffix characters,
         * and magnitudes outside [DBL_MIN, DBL_MAX] other than exact zero, before or
         * after scaling.
         *
         * @param aToken   one whitespace-free token from a netlist card
         * @return         the value in SI units
         */
        real
        spice_number_to_si( const string & aToken );

//-----------------------------------------------------------------------------
    }
}

#endif //BELFEM_FN_SPICE_NUMBER_HPP
