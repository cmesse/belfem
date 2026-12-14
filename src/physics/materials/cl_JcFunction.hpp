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

#ifndef BELFEM_CL_JCFUNCTION_HPP
#define BELFEM_CL_JCFUNCTION_HPP

/**
 * @file cl_JcFunction.hpp
 * @brief Base class hierarchy for critical current density (Jc) and n-value functions
 *
 * Constant values are stored directly in Material.
 */

#include "typedefs.hpp"
#include "cl_Bitset.hpp"

namespace belfem
{
    namespace material
    {
//------------------------------------------------------------------------------

        /**
         * @brief Parameters that Jc (or n) can depend on
         *
         * - normB: Magnitude of magnetic field [T]
         * - angleNxB: Angle between surface normal and field [rad]
         * - T: Temperature [K]
         */
        enum class JcParameter
        {
            normB          = 1,
            angleNxB       = 2,
            T              = 3,
            UNDEFINED      = 4
        };

        typedef Bitset< static_cast< uint >( JcParameter::UNDEFINED ) > JcDependency;

//------------------------------------------------------------------------------

        /**
         * @brief Base class for critical current density (Jc) and n-value functions
         * Jc is in A/m² and the power law exponent n is dimensionless.
         * The default eval() overloads report an error. Derived classes override
         * eval(B, angle, T) if the function depends on T, or eval(B, angle) otherwise.
         * Material selects the overload via depends_on() and owns assigned JcFunction objects.
         * @ingroup grp_physics_materials
         * @see @ref physics_materials_materials_usage_guide
         */
        class JcFunction
        {
        protected:

            JcDependency mDependency ;

        public:

            JcFunction() = default;

            virtual
            ~JcFunction() = default;

            bool
            depends_on( const JcParameter aParameter ) const;

            /**
             * @brief Smallest value this function can return, when known
             * @return min over the table for database-driven functions;
             *         NaN when no cheap bound exists ( analytic laws )
             *
             * Used by Material::set_n_function for a load-time sanity
             * warning on measured n tables that soften toward n = 1.
             */
            virtual real
            min_value() const
            {
                return BELFEM_QUIET_NAN ;
            }

            bool
            is_constant() const ;

            /**
             * @brief Evaluate with field and angle dependence
             * @param normB Magnetic field magnitude [T]
             * @param angle Angle between surface normal and field [rad]
             * @return Jc or n value [A/m²] or [-]
             */
            virtual real
            eval(
                const real normB,
                const real angle
                ) const;

            /**
             * @brief Evaluate with full temperature, field, and angle dependence
             * @param normB Magnetic field magnitude [T]
             * @param angle Angle between surface normal and field [rad]
             * @param T Temperature [K]
             * @return Jc or n value [A/m²] or [-]
             */
            virtual real
            eval(
                const real normB,
                const real angle,
                const real T
                ) const;

            /**
             * @brief Derivative of eval with respect to the field magnitude
             * @param normB Magnetic field magnitude [T]
             * @param angle Angle between surface normal and field [rad]
             * @param T     Temperature [K]
             * @return d(jc)/d|B| [A/m²/T] or d(n)/d|B| [1/T]
             *
             * The base implementation returns 0, which is exact for constant functions.
             * For derived classes without an analytic derivative, 0 omits the field channel
             * in add_rho_field_tangent.
             */
            virtual real
            deval_dB(
                const real normB,
                const real angle,
                const real T
                ) const;

            /**
             * @brief Derivative of eval with respect to the field angle
             * @return d(jc)/dθ [A/m²/rad] or d(n)/dθ [1/rad]
             *
             * The zero-default contract is the same as deval_dB.
             * For high-temperature superconductors, θ is bn_angle, the unfolded
             * field-to-tape-normal angle in [0, π]. The Newton kernel differentiates
             * bj_angle, the field-to-current angle used in the metal Kohler model.
             * Using this derivative in add_rho_field_tangent's beta channel requires
             * the signed derivative dθ/dq of bn_angle.
             */
            virtual real
            deval_dbeta(
                const real normB,
                const real angle,
                const real T
                ) const;

            /**
             * @brief Derivative of eval with respect to temperature
             * @return d(jc)/dT [A/m²/K] or d(n)/dT [1/K]
             *
             * Same zero-default contract as deval_dB.
             */
            virtual real
            deval_dT(
                const real normB,
                const real angle,
                const real T
                ) const;

        protected:

            /**
             * @brief Mark function as depending on a parameter
             * @param aParameter Parameter to add to dependency set
             *
             * Used by derived class constructors to declare which parameters
             * their implementation depends on.
             */
            void
            set_dependency( const JcParameter aParameter );

        };

        inline bool
        JcFunction::depends_on( const JcParameter aParameter ) const
        {
            return mDependency.test( static_cast< uint >( aParameter ) );
        }

        inline bool
        JcFunction::is_constant() const
        {
            return mDependency.count() == 0 ;
        }

    }
}
#endif //BELFEM_CL_JCFUNCTION_HPP