/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California, through
 * Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 * 
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

#ifndef BELFEM_CL_MATERIAL_USERDEFINED_HPP
#define BELFEM_CL_MATERIAL_USERDEFINED_HPP

#include "cl_Material.hpp"

// note: NEVER include cl_Vector.hpp or cl_Matrix.hpp here, or any class that uses it.
//       Doing so would break the API for the user defined materials.

namespace belfem
{
    namespace material
    {
//------------------------------------------------------------------------------

        template < typename T >
        T
        polyval( const std::vector< T > & coeffs, const T x )
        {
            const index_t n = coeffs.size() ;
            T y = coeffs[ 0 ];

            for( index_t k=1; k<n; ++k )
            {
                y *= x;
                y += coeffs[ k ];
            }

            return y;
        }

//------------------------------------------------------------------------------

        template < typename T >
        T
        dpolyval( const std::vector< T > & coeffs, const T x )
        {
            const index_t n = coeffs.size() - 1 ;
            T p = ( T ) n ;
            T dydx = p * coeffs[ 0 ];

            for( index_t k=1; k<n; ++k )
            {
                dydx *= x;
                p -= 1.0 ;
                dydx += p * coeffs[ k ];
            }

            return dydx;
        }

//------------------------------------------------------------------------------

        /**
         * @brief User-defined material loaded from external shared library
         *
         * The library is dynamically loaded at runtime using dlopen (.so on Linux,
         * .dylib on macOS). It must export `extern "C" void <label>_init(Material* mat)`,
         * where `<label>` is the material label provided to the constructor.
         *
         * The initialization function registers custom functions, temperature
         * polynomials, constant properties, or superconducting jc and n functions.
         * Magnetic permeability can be registered as mu(H,T).
         *
         * The shipped `share/belfem/templates/UserMaterialTemplate.cmake` supports both
         * an installed prefix and a source tree. Installed headers include each other
         * by bare name and use `core`, `containers`, and `physics/materials` under
         * `include/belfem`.
         */
        class UserDefinedMaterial : public Material
        {
            void *  mHandle ;  //!< Handle to dynamically loaded library (from dlopen)

            Cell< MatFunc1 * > mUserFunctions ;  //!< Array of single-parameter user functions

            Cell< Cell< real > > mPolynomials ;  //!< Polynomial coefficients for each property

            real ( UserDefinedMaterial::*mMuFunction ) ( const real H, const real T ) const = nullptr ;  //!< Function pointer for mu evaluation

            MatFunc2 * mUserMuFunction = nullptr ;  //!< User-defined mu(H,T) function
            MatFunc3 * mUserRhoFunction = nullptr ;  //!< User-defined rho(T,B,angle) function
            MatFunc3 * mUserLambdaFunction = nullptr ;  //!< User-defined lambda(T,B,angle) function


            public :

                /**
                 * @brief Loads and initializes a user-defined material.
                 * @param aLibraryPath Path to a shared library (.so or .dylib)
                 * @param aLabel       Material label matching the `<aLabel>_init` symbol
                 *
                 * The constructor calls `<aLabel>_init` to configure material properties.
                 * BELFEM_ERROR handles a load failure or a missing initialization symbol.
                 */
                UserDefinedMaterial( const string & aLibraryPath, const string & aLabel ) ;

                /**
                 * @brief Destructor - closes the dynamically loaded library
                 */
                ~UserDefinedMaterial() override;

            /**
             * @brief Set a user-defined function with one dependency (temperature).
             * @param Property   One of E, nu, cp, lambda, rho, alpha, Rp02
             * @param Dependency MaterialDependency::T
             * @param Function   Callback taking the material pointer and temperature
             *
             * BELFEM_ERROR rejects other dependencies and rejects jc and n, which take
             * the field-dependent overloads below.
             */
            void
            set_user_defined_function(
                const MaterialProperty   Property,
                const MaterialDependency Dependency,
                      MatFunc1 * Function ) override ;

            /**
             * @brief Set a user-defined function with two dependencies.
             * @param Property    One of mu, jc, n
             * @param Dependency1 normH for mu, normB for jc and n
             * @param Dependency2 T for mu, angleNxB for jc and n
             * @param Function    Callback taking the material pointer and both dependencies
             *
             * BELFEM_ERROR rejects unsupported property or dependency combinations.
             */
            void
            set_user_defined_function(
                const MaterialProperty   Property,
                const MaterialDependency Dependency1,
                const MaterialDependency Dependency2,
                      MatFunc2 * Function ) override ;

            /**
             * @brief Set a user-defined function with three dependencies.
             * @param Property    One of lambda, rho, jc, n
             * @param Dependency1 T for lambda and rho, normB for jc and n
             * @param Dependency2 normB for lambda and rho, angleNxB for jc and n
             * @param Dependency3 angleBxJ for lambda and rho, T for jc and n
             * @param Function    Callback taking the material pointer and dependencies in order
             *
             * BELFEM_ERROR rejects unsupported property or dependency combinations.
             */
            void
            set_user_defined_function(
                const MaterialProperty   Property,
                const MaterialDependency Dependency1,
                const MaterialDependency Dependency2,
                const MaterialDependency Dependency3,
                      MatFunc3 * Function ) override ;

            /**
             * @brief Set a polynomial function for a material property.
             * @param Property     One of E, nu, cp, lambda, mu, rho, alpha, Rp02
             * @param Coefficients Temperature polynomial coefficients, highest degree first
             *
             * BELFEM_ERROR rejects unsupported properties.
             */
            void
            set_user_defined_polynomial(
                const MaterialProperty Property,
                const Cell< real > & Coefficients ) override;

            void
            set_user_defined_polynomial(
               const MaterialProperty Property,
               const std::vector< real > & Coefficients ) override ;

            /**
             * @brief Evaluate a polynomial function for a given property and temperature.
             * @param Property Property with a nonempty polynomial coefficient vector
             * @param T        Temperature [K]
             */
            real
            evaluate_polynomial(
                const MaterialProperty  Property,
                const real T ) const override ;

            real
            evaluate_derivative_of_polynomial(
                const MaterialProperty  Property,
                const real T ) const override ;

        protected:

            //! @brief Custom Young's modulus evaluation - calls user function
            real
            E_custom(const real T) const override
            {
                return mUserFunctions(  static_cast<size_t>(MaterialProperty::E) )( this, T );
            }

            //! @brief Custom Poisson's ratio evaluation - calls user function
            real
            nu_custom(const real T) const override
            {
                return mUserFunctions( static_cast<size_t>(MaterialProperty::nu))( this, T);
            }

            //! @brief Custom specific heat evaluation - calls user function
            real
            cp_custom(const real T) const override
            {
                return mUserFunctions( static_cast<size_t>(MaterialProperty::cp))( this, T);
            }

            //! @brief Custom thermal conductivity evaluation (temperature only) - calls user function
            real
            lambda_custom( const real T ) const override
            {
                return mUserFunctions( static_cast<size_t>(MaterialProperty::lambda))( this, T);
            }

            //! @brief Custom thermal conductivity evaluation (with field) - calls user function
            real
            lambda_custom(const real T, const real normB, const real angle) const override
            {
                return ( * mUserLambdaFunction ) (this, T, normB, angle );
            }

            //! @brief Custom electrical resistivity evaluation (temperature only) - calls user function
            real
            rho_custom(const real T) const override
            {
                return mUserFunctions( static_cast<size_t>(MaterialProperty::rho))( this, T );
            }

            //! @brief Custom electrical resistivity evaluation (with field) - calls user function
            real
            rho_kohler(const real T, const real normB, const real angle) const override
            {
                return ( * mUserRhoFunction ) (this, T, normB, angle );
            }

            //! @brief Custom thermal expansion coefficient evaluation - calls user function
            real
            alpha_custom(const real T) const override
            {
                return mUserFunctions( static_cast<size_t>(MaterialProperty::alpha))( this, T);
            }

            //! @brief Custom 0.2% proof stress evaluation - calls user function
            real
            Rp02_custom(const real T) const override
            {
                return mUserFunctions( static_cast<size_t>(MaterialProperty::Rp02))( this, T);
            }

            //! @brief Custom magnetic permeability evaluation - dispatches to polynomial or user function
            real
            mu_custom( const real H, const real T ) const override
            {
                return ( this->*mMuFunction )( H, T );
            }

        private:

            //! @brief Evaluate mu using polynomial (ignores H)
            real
            mu_polynomial( const real H, const real T ) const
            {
                return evaluate_polynomial( MaterialProperty::mu, T );
            }

            //! @brief Evaluate mu using user-provided function
            real
            mu_user( const real H, const real T ) const
            {
                return mUserMuFunction( this, H, T );
            }

            void
            set_user_defined_function( const MaterialProperty Property );

        };

//------------------------------------------------------------------------------

        inline real
        UserDefinedMaterial::evaluate_polynomial( const MaterialProperty  Property, const real T ) const
        {
            BELFEM_ASSERT( mPolynomials( static_cast<size_t>(Property) ).size() > 0,
                "return polynomial for %s of %s is not defined",
                to_string( Property ).c_str(),
                this->label().c_str()
            );

            return polyval( mPolynomials( static_cast<size_t>(Property) ).vector_data(), T );
        }

        inline real
        UserDefinedMaterial::evaluate_derivative_of_polynomial( const MaterialProperty  Property, const real T ) const
        {
            BELFEM_ASSERT( mPolynomials( static_cast<size_t>(Property) ).size() > 0,
                "return polynomial for %s of %s is not defined",
                to_string( Property ).c_str(),
                this->label().c_str()
            );

            return dpolyval( mPolynomials( static_cast<size_t>(Property) ).vector_data(), T );
        }

    }
}
#endif //BELFEM_CL_MATERIAL_USERDEFINED_HPP