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

#ifndef BELFEM_MT_THERMAL_H_HPP
#define BELFEM_MT_THERMAL_H_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"

#include "cl_FEM_Element.hpp"
#include "cl_FEM_Calculator.hpp"
#include "cl_TimestepMatrices.hpp"

namespace belfem
{
    namespace fem
    {
        /**
         * Per-point material math is delegated to the thermal-side aCalc->maxwell().
         * Calculator::link links the Maxwell peer element. Constructor-time dispatch covers bulk
         * and thin-shell materials, metals, alloys, superconductors, defects, and piecewise laws.
         * IWG_MaxwellThermal::link_to_group() selects the conductor and thin-shell kernels by
         * solver algorithm.
         *
         * T_h_newton adds dcp/dT with the qhist contraction, the dlambda/dT mixed-operator outer
         * product, and drho/dT quench feedback. B and beta are frozen per thermal solve.
         */
        void
        T_h_picard( Calculator * aCalc, TimestepMatrices * aMatrices );

        void
        T_h_newton( Calculator * aCalc, TimestepMatrices * aMatrices );

    }
}

#endif //BELFEM_MT_THERMAL_H_HPP
