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

#ifndef BELFEM_CL_JCFUNCTIONMODIFIEDKIM_HPP
#define BELFEM_CL_JCFUNCTIONMODIFIEDKIM_HPP

#include "cl_JcFunction.hpp"

namespace belfem
{
    namespace material
    {
//------------------------------------------------------------------------------

        /**
         * @brief Modified Kim model for critical current density
         *
         * Jc(B,θ) = Jc0 / [1 + √(k²·sin²(θ) + cos²(θ)) · B/B0]^α.
         * Jc0 is the critical current density at zero field [A/m²].
         * B0 is the characteristic field scale [T].
         * For k < 1, field parallel to the surface normal reduces Jc more than in-plane
         * field. The model is isotropic at k = 1.
         * α controls field dependence (typically 0.5–1.0).
         * θ is the angle between the surface normal and magnetic field [rad].
         * Material takes ownership of assigned functions.
         *
         * Ekin scaling law with angular correction (10.1088/0953-2048/24/6/065024).
         */
        class JcFunctionModifiedKim : public JcFunction
        {
            const real mJc0 ;    //!< Critical current at zero field [A/m²]
            const real mB0 ;     //!< Characteristic field scale [T]
            const real mK2 ;     //!< Anisotropy parameter k² [-]
            const real mAlpha ;  //!< Field dependence exponent α [-]

        public:

            /**
             * @param jc0   Critical current density at zero field [A/m²]
             * @param B0    Characteristic field scale [T]
             * @param k2    Anisotropy parameter k² (dimensionless, typically 0.1–10)
             * @param alpha Field dependence exponent α (typically 0.5–2.0)
             *
             * The model is valid for normB > 0 and all angles.
             *
             * Reference: 10.1088/0953-2048/24/6/065024
             */
            JcFunctionModifiedKim(
                const real jc0,
                const real B0,
                const real k2,
                const real alpha ) :
            mJc0( jc0 ), mB0( B0 ), mK2( k2 ), mAlpha( alpha )
            {
                this->set_dependency( JcParameter::normB );
                this->set_dependency( JcParameter::angleNxB );
            }

            ~JcFunctionModifiedKim() override = default;

            /**
             * @brief Evaluate Jc at given field and angle
             * @param normB Magnetic field magnitude [T]
             * @param angle Angle between surface normal and field [rad]
             * @return Critical current density Jc [A/m²]
             *
             * Evaluates the modified Kim model:
             * Jc = Jc0 / [1 + √(k²·sin²(θ) + cos²(θ)) · B/B0]^α
             *
             * Symmetric about θ = π/2 ( cos² and sin² only ), so an unfolded θ ∈ [0, π] needs no fold.
             */
            real
            eval( const real normB, const real angle  ) const override
            {
                real c = std::cos( angle );
                real c2 = c * c;
                real s2 = 1.0 - c2;

                return mJc0 /
                    std::pow( 1. +
                        std::sqrt( ( mK2 * s2 + c2 ) ) * normB / mB0, mAlpha );

            }

            /**
             * @brief Derivative of eval with respect to the field magnitude, exact
             * @param normB Magnetic field magnitude [T]
             * @param angle Angle between surface normal and field [rad]
             * @param T Temperature [K], unused
             * @return d(Jc)/d|B| [A/m²/T] = -α · Jc · s / ( B0 + s·B ), s = √(k²·sin²(θ) + cos²(θ))
             */
            real
            deval_dB( const real normB, const real angle, const real T ) const override
            {
                real c = std::cos( angle );
                real c2 = c * c;
                real s2 = 1.0 - c2;
                real s = std::sqrt( mK2 * s2 + c2 );
                real jc = mJc0 / std::pow( 1. + s * normB / mB0, mAlpha );

                return -mAlpha * jc * s / ( mB0 + s * normB );
            }
        };
    }
}
#endif //BELFEM_CL_JCFUNCTIONMODIFIEDKIM_HPP