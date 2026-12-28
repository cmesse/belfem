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

#ifndef BELFEM_CL_RESISTOR_HPP
#define BELFEM_CL_RESISTOR_HPP

#include "cl_TwoTerminals.hpp"
#include "Component_Enums.hpp"

namespace belfem
{
    namespace electronics
    {
//-----------------------------------------------------------------------------

        class Resistor : public TwoTerminals
        {
            //! Resistance
            real mValue ;

            //! Below this resistance, in Ohm, the current is an unknown. As a conductance it would
            //! cancel the leakage of a blocked diode at the same node in double precision.
            static constexpr real mSmall = 0.1 ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            Resistor(const real aValue, Cell < ElectricNode* > & aTerminals, string aLabel = "") ;

//------------------------------------------------------------------------------

            ComponentType
            component_type() const override ;

//-----------------------------------------------------------------------------

            void
            compute_current() override ;

//------------------------------------------------------------------------------

            bool
            is_current_controlled() const override
            {
                return mValue >= 0.0 && mValue < mSmall ;
            }

//------------------------------------------------------------------------------

            real
            dVdI() const override ;

//------------------------------------------------------------------------------

            real
            branch_residual() const override ;

//------------------------------------------------------------------------------

            real
            law_error() const override ;

//------------------------------------------------------------------------------

            real
            get_value() const override ;

//------------------------------------------------------------------------------

        };

        inline ComponentType
        Resistor::component_type() const
        {
            return ComponentType::RESISTOR ;
        }

//-----------------------------------------------------------------------------
    }
}

#endif //BELFEM_CL_RESISTOR_HPP
