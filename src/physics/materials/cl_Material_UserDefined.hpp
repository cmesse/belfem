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
         * This class enables users to define custom materials by implementing property
         * functions in a separate shared library (.so on Linux, .dylib on macOS).
         * The library is dynamically loaded at runtime using dlopen.
         *
         * LOADING MECHANISM:
         * The library must contain an initialization function with the signature:
         * @code
         * extern "C" void \<label\>_init(Material* mat);
         * @endcode
         * where \<label\> is the material label provided to the constructor.
         *
         * PROPERTY DEFINITION:
         * Within the init function, users can define material properties using:
         * - set_user_defined_function() - For custom property functions
         * - set_user_defined_polynomial() - For polynomial temperature dependencies
         * - set_constant() - For constant property values
         * - set_jc_function() / set_n_function() - For superconductor properties
         *
         * SUPPORTED PROPERTIES:
         * - Mechanical: E(T), nu(T), Rp02(T), alpha(T)
         * - Thermal: cp(T), lambda(T) or lambda(T,B,angle), rho(T) or rho(T,B,angle)
         * - Magnetic: mu(H,T)
         * - Superconducting: jc(B,angle) or jc(B,angle,T), n(B,angle) or n(B,angle,T)
         *
         * Example user library (mymat.cpp):
         * @code
         * #include "cl_Material.hpp"
         * using namespace belfem;
         *
         * // Custom resistivity function
         * real my_rho(const Material* mat, real T) {
         *     return 1.7e-8 * (1.0 + 0.004 * (T - 293.0));
         * }
         *
         * // Initialization function (must be extern "C")
         * extern "C" void MyAlloy_init(Material* mat) {
         *     // Set constant properties
         *     mat->set_constant(MaterialProperty::E, 200e9);
         *     mat->set_constant(MaterialProperty::nu, 0.3);
         *
         *     // Set custom resistivity function
         *     mat->set_user_defined_function(MaterialProperty::rho,
         *                                     MaterialDependency::T,
         *                                     &my_rho);
         *
         *     // Set polynomial for specific heat: cp = 385 + 0.12*T  (DESCENDING order: T¹, T⁰)
         *     std::vector<real> cp_coeffs = {0.12, 385.0};
         *     mat->set_user_defined_polynomial(MaterialProperty::cp, cp_coeffs);
         * }
         * @endcode
         *
         * Compile as shared library. An installed BELFEM keeps the module
         * layout under include/belfem, and the headers include each other by
         * bare name, so three directories are needed:
         * @code
         * g++ -shared -fPIC mymat.cpp -o libmymat.so \
         *     -I<prefix>/include/belfem/core \
         *     -I<prefix>/include/belfem/containers \
         *     -I<prefix>/include/belfem/physics/materials
         * @endcode
         * The shipped share/belfem/templates/UserMaterialTemplate.cmake does
         * this for both an installed prefix and a source tree.
         *
         * Usage in BELFEM:
         * @code
         * MaterialFactory factory;
         * Material* mat = factory.create_material("libmymat.so", "MyAlloy");
         * @endcode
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