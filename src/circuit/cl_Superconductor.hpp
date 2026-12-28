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

#ifndef BELFEM_CL_SUPERCONDUCTOR_HPP
#define BELFEM_CL_SUPERCONDUCTOR_HPP

#include "cl_TwoTerminals.hpp"
#include "Component_Enums.hpp"

namespace belfem
{
    namespace electronics
    {
//-----------------------------------------------------------------------------

        class Superconductor : public TwoTerminals
        {
            //! Critical current
            real mIc ;

            //! n parameter
            real mN ;

            //! electric field parameter
            real mEc ;

            //! Length of the superconductor
            real mLength ;

            //! Current at which the law is linearised
            real mIl = 0.0 ;

            //! Resistance in series with the power law, relative to Ec*l/Ic. Keeps elements in
            //! parallel from being singular at zero current.
            static constexpr real mRmin = 1.0e-6 ;

//------------------------------------------------------------------------------

            //! V( i ) = Ec*l * ( ( |i|/Ic )^n + mRmin * |i|/Ic ) * sign( i )
            real
            law( const real aI ) const ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            Superconductor(const real aIc, const real aN, const real aEc, const real aLength, Cell < ElectricNode* > & aTerminals, string aLabel = "") ;

//------------------------------------------------------------------------------

            ComponentType
            component_type() const override ;

//-----------------------------------------------------------------------------

            void
            set_current( const real aCurrent ) override ;

//------------------------------------------------------------------------------

            bool
            is_current_controlled() const override
            {
                return true ;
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

            void
            reset_linearisation() override ;

//------------------------------------------------------------------------------

        };

        inline ComponentType
        Superconductor::component_type() const
        {
            return ComponentType::SUPERCONDUCTOR ;
        }

//-----------------------------------------------------------------------------
    }
}

#endif //BELFEM_CL_SUPERCONDUCTOR_HPP
