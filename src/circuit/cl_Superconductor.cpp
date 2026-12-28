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

#include <algorithm>
#include <cmath>
#include "cl_Superconductor.hpp"
#include "assert.hpp"

namespace belfem
{
    namespace electronics
    {
//----------------------------------------------------------------------------

        Superconductor::Superconductor(const real aIc, const real aN, const real aEc, const real aLength, Cell < ElectricNode* > & aTerminals, string aLabel) :
                TwoTerminals(aTerminals, aLabel), mIc(aIc), mN(aN), mEc(aEc), mLength(aLength)
        {
            BELFEM_ERROR( aIc > 0.0 && aN >= 1.0 && aEc > 0.0 && aLength > 0.0,
                          "superconductor '%s' needs Ic, Ec and length > 0 and n >= 1",
                          aLabel.c_str() );
        }

//----------------------------------------------------------------------------

        real
        Superconductor::law( const real aI ) const
        {
            const real tX = std::abs( aI ) / mIc ;
            return std::copysign( mEc * mLength * ( std::pow( tX, mN ) + mRmin * tX ), aI );
        }

//------------------------------------------------------------------------------

        real
        Superconductor::dVdI() const
        {
            const real tX = std::abs( mIl ) / mIc ;
            return mEc * mLength / mIc * ( mN * std::pow( tX, mN - 1.0 ) + mRmin );
        }

//------------------------------------------------------------------------------

        void
        Superconductor::set_current( const real aCurrent )
        {
            TwoTerminals::set_current( aCurrent );

            // the tangent at a small current overshoots by orders of magnitude
            const real tMax = 2.0 * std::max( mIc, std::abs( mIl ) );
            mIl = std::max( -tMax, std::min( tMax, aCurrent ) );
        }

//------------------------------------------------------------------------------

        real
        Superconductor::branch_residual() const
        {
            return mTerminals[0]->get_voltage()-mTerminals[1]->get_voltage()
                    - this->law( mIl ) - this->dVdI() * ( this->get_current() - mIl );
        }

//------------------------------------------------------------------------------

        real
        Superconductor::law_error() const
        {
            return mTerminals[0]->get_voltage()-mTerminals[1]->get_voltage()
                    - this->law( this->get_current() );
        }

//------------------------------------------------------------------------------

        void
        Superconductor::reset_linearisation()
        {
            mIl = this->get_current() ;
        }

//------------------------------------------------------------------------------
    }
}