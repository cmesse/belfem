/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#ifndef BELFEM_TEST_BDF_PROBE_HPP
#define BELFEM_TEST_BDF_PROBE_HPP

#include "cl_IWG_Timestep.hpp"

namespace belfem
{
    namespace fem
    {
        class BdfCoefficientProbe
        {
            IWG_Timestep & mIWG ;

        public:

            BdfCoefficientProbe( IWG_Timestep & aIWG ) : mIWG( aIWG ) {}

            //! aH holds the four preceding intervals, newest first; aDeltaTime is the upcoming one
            void
            pose(
                const real aDeltaTime,
                const real aH[ 4 ],
                const uint aStepCount = 16 )
            {
                mIWG.delta_time() = aDeltaTime ;
                mIWG.mStepCount   = aStepCount ;

                for( uint k = 0; k < 4; ++k )
                {
                    mIWG.mH( k ) = aH[ k ] ;
                }
            }

            real alpha() const                { return mIWG.mAlpha ; }
            real beta( const uint aK ) const  { return mIWG.mBeta( aK ) ; }

            real h( const uint aK ) const     { return mIWG.mH( aK ) ; }
            uint step_count() const           { return mIWG.mStepCount ; }
            real delta_time() const           { return mIWG.mDeltaTime ; }
            bool coeffs_dirty() const         { return mIWG.mCoeffsDirty ; }

            void mark_assembled()             { mIWG.mCoeffsDirty = false ; }
            void mark_dirty()                 { mIWG.mCoeffsDirty = true ; }

            //! imitates a rank without elements, which keeps its old order
            void
            pose_unassembled( const uint aOldOrder )
            {
                mIWG.mOrderActive = aOldOrder ;
                mIWG.mCoeffsDirty = true ;
            }

            //! rotates the step sizes like shift_fields(), without a DofManager
            void
            shift()
            {
                mIWG.mHDropped = mIWG.mH( 3 );
                mIWG.mH( 3 ) = mIWG.mH( 2 );
                mIWG.mH( 2 ) = mIWG.mH( 1 );
                mIWG.mH( 1 ) = mIWG.mH( 0 );
                mIWG.mH( 0 ) = mIWG.mDeltaTime ;
                ++mIWG.mStepCount ;
                mIWG.mCoeffsDirty = true ;
            }
        };
    }
}

#endif
