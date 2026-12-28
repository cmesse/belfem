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

#include <cmath>
#include "cl_Diode.hpp"

namespace belfem
{
    namespace electronics
    {
//----------------------------------------------------------------------------

        Diode::Diode(const real aIs, const real aVt, Cell < ElectricNode* > & aTerminals, string aLabel) :
                TwoTerminals(aTerminals,aLabel), mIs(aIs), mVt(aVt)
        {}

//----------------------------------------------------------------------------

        real
        Diode::law( const real aV ) const
        {
            return mIs * std::expm1( aV / mVt ) + mGmin * aV ;
        }

//------------------------------------------------------------------------------

        real
        Diode::dIdV() const
        {
            return mIs / mVt * std::exp( mVl / mVt ) + mGmin ;
        }

//------------------------------------------------------------------------------

        void
        Diode::compute_current()
        {
            const real tV = mTerminals[0]->get_voltage()-mTerminals[1]->get_voltage() ;

            // linearise at the voltage that carries the junction current of the old tangent
            const real tE = std::exp( mVl / mVt );
            const real tI = mIs * ( std::expm1( mVl / mVt ) + tE * ( tV - mVl ) / mVt );

            if ( tV <= 0.0 )
            {
                mVl = tV ;
            }
            else
            {
                mVl = tI > 0.0 ? mVt * std::log1p( tI / mIs ) : 0.0 ;
            }

            this->set_current( this->law( mVl ) + this->dIdV() * ( tV - mVl ) );
        }

//------------------------------------------------------------------------------

        real
        Diode::law_error() const
        {
            const real tX = ( mTerminals[0]->get_voltage()-mTerminals[1]->get_voltage() - mVl ) / mVt ;

            // far beyond every tolerance, and exp( tX ) may overflow
            if ( tX > 30.0 )
            {
                return BELFEM_REAL_MAX ;
            }
            return mIs * std::exp( mVl / mVt ) * ( std::expm1( tX ) - tX );
        }

//------------------------------------------------------------------------------

        void
        Diode::reset_linearisation()
        {
            mVl = mTerminals[0]->get_voltage()-mTerminals[1]->get_voltage() ;
        }

//------------------------------------------------------------------------------
    }
}