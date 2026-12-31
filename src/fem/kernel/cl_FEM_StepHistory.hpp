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

#ifndef BELFEM_CL_FEM_STEPHISTORY_HPP
#define BELFEM_CL_FEM_STEPHISTORY_HPP

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>

#include "typedefs.hpp"
#include "assert.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "stringtools.hpp"

namespace belfem
{
    namespace fem
    {
//------------------------------------------------------------------------------

        /**
         * Accepted states and the steps between them, newest first.
         * Workers push empty vectors to keep the same count.
         */
        class StepHistory
        {
            //! BDF5 needs seven states for its defect
            Cell< Vector< real > > mStates = Cell< Vector< real > >( 7, Vector< real >() );

            //! entry k is the interval from state k+1 to state k
            Vector< real > mSteps = Vector< real >( 7, 0.0 );

            uint mCount = 0 ;

            // scratch for defect()
            mutable Vector< real > mSpan ;
            mutable Vector< real > mWeights ;

        public:

            uint
            size() const
            {
                return mCount ;
            }

            const Vector< real > &
            state( const uint aIndex ) const
            {
                BELFEM_ASSERT( aIndex < mCount, "State %u is not in the history", ( unsigned int ) aIndex );
                return mStates( aIndex );
            }

            //! The caller must overwrite the returned slot. aStep is the interval that ends at the new state;
            //! it is ignored for the first state.
            Vector< real > &
            push( const real aStep )
            {
                Vector< real > tSlot = std::move( mStates( mStates.size() - 1 ) );
                for ( uint k = mStates.size() - 1; k > 0; --k )
                {
                    mStates( k ) = std::move( mStates( k - 1 ) );
                    mSteps( k )  = mSteps( k - 1 );
                }
                mStates( 0 ) = std::move( tSlot );
                mSteps( 0 )  = aStep ;
                mCount = std::min( mCount + 1, ( uint ) mStates.size() );
                return mStates( 0 );
            }

//------------------------------------------------------------------------------

            //! the weights follow the order of the states
            void
            combine( const Vector< real > & aWeights, Vector< real > & aResult ) const
            {
                BELFEM_ERROR( aWeights.length() <= mCount, "The time derivative needs %u states, but only %u are stored",
                    ( unsigned int ) aWeights.length(), ( unsigned int ) mCount );

                aResult.set_size( mStates( 0 ).length(), 0.0 );
                for ( uint k = 0; k < aWeights.length(); ++k )
                {
                    aResult += aWeights( k ) * mStates( k );
                }
            }

//------------------------------------------------------------------------------

            //! an order-p defect needs p+2 states
            bool
            has_defect( const uint aOrder ) const
            {
                return mCount > aOrder + 1 ;
            }

            //! time covered by the states of the defect; requires has_defect( aOrder )
            real
            defect_span( const uint aOrder ) const
            {
                real aSpan = 0.0 ;
                for ( uint k = 0; k < aOrder + 1; ++k )
                {
                    aSpan += mSteps( k );
                }
                return aSpan ;
            }

            /**
             * h * ( D_{p+1} - D_p ) q = h / ( t_n - t_{n-p-1} ) * ( q_n - predictor ), h the last step.
             * Hairer et al. 1993, §III.5
             */
            void
            defect( const uint aOrder, Vector< real > & aDefect ) const
            {
                BELFEM_ASSERT( this->has_defect( aOrder ), "Too few states for order %u", ( unsigned int ) aOrder );

                // mSpan( j ) = t_n - t_{n-j}
                mSpan.set_size( aOrder + 2, 0.0 );
                for ( uint j = 1; j < aOrder + 2; ++j )
                {
                    mSpan( j ) = mSpan( j - 1 ) + mSteps( j - 1 );
                }

                mWeights.set_size( aOrder + 2 );
                const real tFactor = mSteps( 0 ) / mSpan( aOrder + 1 );
                mWeights( 0 ) = tFactor ;
                for ( uint j = 1; j < aOrder + 2; ++j )
                {
                    real tLagrange = 1.0 ;
                    for ( uint m = 1; m < aOrder + 2; ++m )
                    {
                        if ( m != j ) tLagrange *= mSpan( m ) / ( mSpan( m ) - mSpan( j ) );
                    }
                    mWeights( j ) = -tFactor * tLagrange ;
                }
                this->combine( mWeights, aDefect );
            }
        };

//------------------------------------------------------------------------------

        //! x * ( M x ) for a positive semidefinite M. Negative round-off becomes zero,
        //! a larger negative or a non-finite product NaN.
        inline real
        squared_norm( const Vector< real > & aX, const Vector< real > & aMx )
        {
            real tValue = 0.0 ;
            real tScale = 0.0 ;
            for ( index_t k = 0; k < aX.length(); ++k )
            {
                const real tTerm = aX( k ) * aMx( k );
                tValue += tTerm ;
                tScale += std::abs( tTerm );
            }
            if ( ! std::isfinite( tValue ) || ! std::isfinite( tScale ) || tValue < -1e-14 * tScale )
            {
                return BELFEM_QUIET_NAN ;
            }
            return std::max( tValue, 0.0 );
        }

//------------------------------------------------------------------------------

        //! Finite time integrals for the root mean square of the rate error.
        struct TimeErrorSums
        {
            real mError   = 0.0 ;
            real mRate    = 0.0 ;

            //! contributions left out because a sum would become non-finite
            real mNumSkipped = 0.0 ;

            //! steps left out because a source corner lies between the states used for their defect
            real mNumAtCorner = 0.0 ;

            //! aError and aRate are squared norms of increments over aStep.
            //! Returns the ratio of the step, NaN if undefined.
            real
            add_rate( const real aError, const real aRate, const real aStep )
            {
                return this->add( mError, mRate, aError / aStep, aRate / aStep );
            }

            static real
            ratio( const real aError, const real aReference )
            {
                return aReference > 0.0 ? std::sqrt( aError ) / std::sqrt( aReference ) : BELFEM_QUIET_NAN ;
            }

            //! a ratio in percent, at most five characters
            static std::string
            percent( const real aRatio )
            {
                return std::isnan( aRatio ) ? "n/a" : aRatio >= 9.9995 ? ">999" : sprint( "%.1f", 100.0 * aRatio );
            }

        private:

            real
            add( real & aErrorSum, real & aReferenceSum, const real aError, const real aReference )
            {
                const real tErrorSum     = aErrorSum + aError ;
                const real tReferenceSum = aReferenceSum + aReference ;
                if ( ! std::isfinite( tErrorSum ) || ! std::isfinite( tReferenceSum ) )
                {
                    mNumSkipped += 1.0 ;
                    return BELFEM_QUIET_NAN ;
                }
                aErrorSum     = tErrorSum ;
                aReferenceSum = tReferenceSum ;
                return ratio( aError, aReference );
            }
        };

//------------------------------------------------------------------------------
    }
}

#endif //BELFEM_CL_FEM_STEPHISTORY_HPP
