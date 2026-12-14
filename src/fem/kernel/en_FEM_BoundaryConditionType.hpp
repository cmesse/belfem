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

#ifndef BELFEM_EN_FEM_BOUNDARYCONDITIONTYPE_HPP
#define BELFEM_EN_FEM_BOUNDARYCONDITIONTYPE_HPP

#include "typedefs.hpp"

namespace belfem
{
    namespace fem
    {
//-----------------------------------------------------------------------------

        enum class BoundaryConditionType
        {
            Neumann,
            Dirichlet,
            Bearing,
            Gauge,


            Current, //Maxwell Specific
            Voltage, //Maxwell Specific
            CircuitCurrent, //Maxwell Specific
            CircuitVoltage, //Maxwell Specific
            Background, //Maxwell Specific, impose a background field weakly
            BackgroundDirichlet, //Maxwell Specific, impose a background field through phi


            UNDEFINED
        };

//------------------------------------------------------------------------------

        string
        to_string( const BoundaryConditionType aBoundaryConditiontype );

//------------------------------------------------------------------------------

        BoundaryConditionType
        boundary_condition_type( const string & aString );

//------------------------------------------------------------------------------

        /**
         * @return true if the condition publishes its imposed value as a mesh global
         * named after its deck block. Bearing has no evaluated scalar. For the four
         * terminal types, Controller::save_IV writes one current and voltage pair per
         * condition, including the imposed value and its response.
         */
        bool
        has_block_global( const BoundaryConditionType aBoundaryConditionType );

//------------------------------------------------------------------------------

    }
}

#endif //BELFEM_EN_FEM_BOUNDARYCONDITIONTYPE_HPP
