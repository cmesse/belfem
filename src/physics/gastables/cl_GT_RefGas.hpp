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

#ifndef BELFEM_CL_GT_REFGAS_HPP
#define BELFEM_CL_GT_REFGAS_HPP

#include "typedefs.hpp"

#include "cl_Map.hpp"
#include "cl_Cell.hpp"

#include "cl_Spline.hpp"

#include "cl_GT_GasData.hpp"
#include "cl_GT_HeatPoly.hpp"
#include "cl_GT_TransportPoly.hpp"

namespace belfem
{
    namespace gastables
    {

        class InputThermo;
        class InputTransport;
        class RefGasFactory;
        struct TestAccess ;

        /**
         * how a RefGas evaluates its properties
         *
         * POLY   : directly from the piecewise NASA-9 polynomials, exact but
         *          with a linear search for the interval that holds T
         * SPLINE : from cubic splines sampled off those polynomials, which is
         *          what the factory leaves every gas in
         */
        enum class RefGasMode
        {
            POLY      = 0,
            SPLINE    = 1,
            UNDEFINED = 2
        };

        /**
         * A single chemical species with its caloric and transport properties.
         * The NASA-9 formulation (NASA RP-1311) uses seven coefficients for cp/R and two
         * integration constants for H and S per interval. Transport uses
         * ln(X) = A ln T + B/T + C/T^2 + D over its own intervals.
         *
         * RefGasFactory reads the tables, connects intervals with polynomials, and adds
         * cryogenic extrapolation. It synthesizes missing viscosity and conductivity from
         * the Lucas and Chung correlations when caloric and critical data are available.
         *
         * Uppercase caloric accessors are molar and lowercase accessors are mass specific.
         * Temperatures are in K. The object owns its polynomials and holds mData by value.
         * RefGasFactory supplies the data needed for a usable object.
         * @ingroup grp_physics_gastables
         * @see @ref physics_gastables_gastables_usage_guide
         */
        class RefGas
        {
//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------

            // flag telling if this is a noble gas
            const bool mAmNoble;

            GasData mData;

            const string & mLabel;

            // heat polynomials
            Cell< HeatPoly * > mHeatPolys;

            // transport polynomials
            Cell< TransportPoly * > mViscosityPolys;
            Cell< TransportPoly * > mConductivityPolys;

            // flag telling if this gas has thermo data
            bool mHaveThermo = false;

            // flag telling if this gas has viscosity data
            bool mHaveViscosity = false;

            // flag telling if this gas has conductivity data
            bool mHaveConductivity = false;

            // viscosity / conductivity synthesized from critical data into the
            // spline only: the polynomial list holds just the empty placeholder,
            // so POLY mode must read the spline for them
            bool mViscositySynthesized = false;
            bool mConductivitySynthesized = false;

            // CEA phase field not zero
            bool mCondensedFlag = false;

            // range of the data record, without the polynomials finalize_thermo() adds
            real mDataTmin = BELFEM_QUIET_NAN;
            real mDataTmax = BELFEM_QUIET_NAN;

            // flag telling if intermediate polynomials have been calculated
            bool mFinalizedFlag = false;

            bool mHaveComponents = false;

            Spline mHeatSpline;
            Spline mViscositySpline;
            Spline mConductivitySpline;

            real
            ( RefGas:: * mFunctionCp )          ( const real T ) const ;

            real
            ( RefGas:: * mFunctiondCpdT )       ( const real T ) const ;

            real
            ( RefGas:: * mFunctiond2CpdT2 )     ( const real T ) const ;

            real
            ( RefGas:: * mFunctionH )           ( const real T ) const ;

            real
            ( RefGas:: * mFunctionS )           ( const real T ) const ;

            real
            ( RefGas:: * mFunctiondSdT )        ( const real T ) const ;

            real
            ( RefGas:: * mFunctionMu )          ( const real T ) const ;

            real
            ( RefGas:: * mFunctiondMudT )       ( const real T ) const ;

            real
            ( RefGas:: * mFunctiond2MudT2 )     ( const real T ) const ;

            real
            ( RefGas:: * mFunctionLambda )      ( const real T ) const ;

            real
            ( RefGas:: * mFunctiondLambdadT )   ( const real T ) const ;

            real
            ( RefGas:: * mFunctiond2LambdadT2 ) ( const real T ) const ;

            friend InputThermo;
            friend InputTransport;
            friend RefGasFactory;

            //! the unit tests define this struct; whoever defines it reaches every member
            friend struct TestAccess ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            RefGas( const string & aLabel );

//------------------------------------------------------------------------------

            ~RefGas();

//------------------------------------------------------------------------------

            // owns raw polynomial pointers and holds a reference into mData
            RefGas( const RefGas & ) = delete;
            RefGas & operator=( const RefGas & ) = delete;

//------------------------------------------------------------------------------

            inline const string &
            label() const;

//------------------------------------------------------------------------------

            /**
             * return the composition if the element exists
             */
            inline real
            component_multiplicity( const string & aLabel ) const;

//------------------------------------------------------------------------------

            /**
             * molar mass in kg/Mol
             */
            inline const real &
            M() const;

//------------------------------------------------------------------------------

            /**
             * reference formation enthalpy
             */
            inline real
            reference_formation_enthalpy() const;

//------------------------------------------------------------------------------

            inline bool
            is_condensed() const;

//------------------------------------------------------------------------------

            // within 1e-3 K of the data record's range
            inline bool
            in_data_range( const real T ) const;
//------------------------------------------------------------------------------

            /**
             * @name Caloric properties
             * Uppercase is molar and lowercase is mass specific. Cp is in J/(mol K), cp is
             * in J/(kg K), H is in J/mol, and h is in J/kg. Temperature is in K.
             *
             * The factory shifts every interval so that H(298.15 K) is the formation enthalpy
             * from thermo.inp, the datum used by Gas::Gibbs(). Elements in their reference state
             * have H(298.15 K) = 0. A stoichiometric sum of H(T) is the reaction enthalpy at T.
             * Entropy is absolute, anchored on the standard-state entropy of the record.
             * Along an equilibrium isobar of fixed element amounts, dh = T ds.
             *
             * POLY mode uses polynomials. The factory leaves every gas in SPLINE mode, which
             * uses sampled splines except for the second heat-capacity derivative.
             * @{
             */

            real
            Cp( const real T ) const;

//------------------------------------------------------------------------------

            real
            H( const real T ) const;

//------------------------------------------------------------------------------

            real
            S( const real T ) const;

//------------------------------------------------------------------------------

            real
            dSdT( const real T ) const;

//------------------------------------------------------------------------------

            real
            dCpdT( const real T ) const;

//------------------------------------------------------------------------------

            real
            d2CpdT2( const real T ) const;

//------------------------------------------------------------------------------

            real
            cp( const real T ) const;

//------------------------------------------------------------------------------

            real
            h( const real T ) const;

//------------------------------------------------------------------------------

            real
            h_ref() const;

//------------------------------------------------------------------------------

            real
            H_ref() const;

//------------------------------------------------------------------------------

            real
            s( const real T ) const;

//------------------------------------------------------------------------------

            real
            dcpdT( const real T ) const;

//------------------------------------------------------------------------------

            real
            d2cpdT2( const real T ) const;

            /** @} */

//------------------------------------------------------------------------------

            /**
             * @name Transport properties
             * These describe the dilute gas. Dynamic viscosity is in Pa s, thermal conductivity
             * in W/(m K), and temperature in K. The evaluated table fits are converted from
             * micropoise and microwatts per centimeter kelvin.
             * Missing transport properties return zero unless synthesized from caloric and
             * critical data. The gasmodels layer adds pressure dependence.
             * @{
             */

            real
            mu( const real T ) const;

//------------------------------------------------------------------------------

            real
            dmudT( const real T ) const;

//------------------------------------------------------------------------------

            real
            d2mudT2( const real T ) const;

//------------------------------------------------------------------------------

            real
            lambda( const real T ) const;

//------------------------------------------------------------------------------

            real
            dlambdadT( const real T ) const;

//------------------------------------------------------------------------------

            real
            d2lambdadT2( const real T ) const;

            /** @} */

//------------------------------------------------------------------------------

            /**
             * @name Data availability
             * The transport flags also cover synthesized properties. Missing caloric or
             * transport properties return zero in SPLINE mode.
             * @{
             */

            inline bool
            has_thermo() const;

//------------------------------------------------------------------------------

            inline bool
            has_conductivity() const;

//------------------------------------------------------------------------------

            inline bool
            has_viscosity() const;


//------------------------------------------------------------------------------

            inline bool
            has_components() const;

//------------------------------------------------------------------------------

            inline bool
            is_noble() const;

            /** @} */

//------------------------------------------------------------------------------

            /**
             * Rebinds evaluation to polynomials in POLY or sampled splines in SPLINE.
             * Splines avoid the interval search at interpolation accuracy. The factory leaves
             * every gas in SPLINE. Synthesized transport always uses splines, and the second
             * heat-capacity derivative uses polynomials when caloric data are available.
             */
            void
            set_mode( const RefGasMode & aMode );

//------------------------------------------------------------------------------

            /**
             * expose data object
             */
            inline GasData *
            data();

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

            /**
             * expose data object ( const version )
             */
            inline const GasData *
            data() const;


//------------------------------------------------------------------------------

            /**
             * expose heat spline
             */
            inline Spline *
            heat_spline();

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

            /**
             * expose heat spline ( const version )
             */
            inline const Spline *
            heat_spline() const;

//------------------------------------------------------------------------------

            /**
             * expose viscosity spline
             */
            inline Spline *
            viscosity_spline();

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

            /**
             * expose viscosity spline ( const version )
             */
            inline const Spline *
            viscosity_spline() const;

//------------------------------------------------------------------------------

            /**
             * expose conductivity spline
             */
            inline Spline *
            conductivity_spline();

//- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

            /**
             * expose conductivity spline ( const version )
             */
            inline const Spline *
            conductivity_spline() const;

//------------------------------------------------------------------------------


//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------

            /**
             * to be called by RefGasFactory once all polynomials have been read
             */
            void
            finalize();

//------------------------------------------------------------------------------

            void
            create_splines(
                    const Vector< real > & T,
                          SpMatrix       & aHelpMatrix );


//------------------------------------------------------------------------------

            /**
             * to be called by InputThermo
             */
            void
            add_component( const string & aLabel, const real aValue );

//------------------------------------------------------------------------------

            /**
             * set the molar mass
             * @param[in] aMolarMass in kg/Mol, not g/Mol!
             */
            void
            set_molar_mass( const real aMolarMass );

//------------------------------------------------------------------------------

            /**
             * set the formation enthalpy in J/mol
             */
            void
            set_reference_formation_enthalpy( const real aDeltaHf );

//------------------------------------------------------------------------------

            /**
             * set the reference enthalpy in J/mol: the reader stores the record's
             * H(298.15 K) - H(0 K), the factory replaces it with H(298.15 K)
             */
            void
            set_reference_enthalpy( const real aHref );

//------------------------------------------------------------------------------

            void
            set_condensed_flag();


//------------------------------------------------------------------------------

            void
            set_component_flag();

//------------------------------------------------------------------------------

            void
            unset_condensed_flag();

//------------------------------------------------------------------------------

            void
            add_heat_poly( HeatPoly * aHeatPoly );

//------------------------------------------------------------------------------

            void
            add_transport_poly( TransportPoly * aTransportPoly );

//------------------------------------------------------------------------------

            void
            delete_heat_polys();

//------------------------------------------------------------------------------

            void
            delete_transport_polys();

//------------------------------------------------------------------------------

            void
            create_glue_polys_heat( const uint & aNumberOfOriginalPolynomials );

//------------------------------------------------------------------------------

            void
            create_cryo_poly_heat();

//------------------------------------------------------------------------------

            void
            create_hot_poly_heat( const uint & aNumberOfOriginalPolynomials );

//------------------------------------------------------------------------------

            void
            fix_reference_points(  const uint & aStart, const uint & aEnd );

//------------------------------------------------------------------------------

            const HeatPoly *
            find_heat_poly( const real T ) const;

//------------------------------------------------------------------------------

            const TransportPoly *
            find_viscosity_poly( const real T ) const;

//------------------------------------------------------------------------------

            const TransportPoly *
            find_conductivity_poly( const real T ) const;

//------------------------------------------------------------------------------

            void
            finalize_transport();

//------------------------------------------------------------------------------

            void
            create_cryo_poly_transport( Cell< TransportPoly * > & aPolys );

//------------------------------------------------------------------------------

            void
            create_glue_polys_transport(
                    Cell< TransportPoly * > & aPolys,
                    const uint & aNumberOfOriginalPolynomials );

//------------------------------------------------------------------------------

            void
            create_hot_poly_transport( Cell< TransportPoly * > & aPolys,
                                       const uint & aNumberOfOriginalPolynomials );

//------------------------------------------------------------------------------

            void
            finalize_thermo();

//------------------------------------------------------------------------------

            real
            zero( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_Cp( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_dCpdT( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_d2CpdT2( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_H( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_S( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_dSdT( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_Mu( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_dMudT( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_d2MudT2( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_Lambda( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_dLambdadT( const real T ) const;

//------------------------------------------------------------------------------

            real
            poly_d2LambdadT2( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_Cp( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_dCpdT( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_H( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_S( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_dSdT( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_Mu( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_dMudT( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_d2MudT2( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_Lambda( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_dLambdadT( const real T ) const;

//------------------------------------------------------------------------------

            real
            spline_d2LambdadT2( const real T ) const;

//------------------------------------------------------------------------------

            void
            fix_switches();

//------------------------------------------------------------------------------

        };
//------------------------------------------------------------------------------

        const string &
        RefGas::label() const
        {
            return mData.label();
        }

// ------------------------------------------------------------------------------

        GasData *
        RefGas::data()
        {
            return &mData;
        }

// ------------------------------------------------------------------------------

        const GasData *
        RefGas::data() const
        {
            return & mData;
        }

// ------------------------------------------------------------------------------

        real
        RefGas::component_multiplicity( const string & aLabel ) const
        {
           return mData.component_multiplicity( aLabel );
        }

// ------------------------------------------------------------------------------

        bool
        RefGas::is_condensed() const
        {
            return mCondensedFlag;
        }

// ------------------------------------------------------------------------------

        bool
        RefGas::in_data_range( const real T ) const
        {
            return T >= mDataTmin - 1e-3 && T <= mDataTmax + 1e-3;
        }

// ------------------------------------------------------------------------------

        const real &
        RefGas::M() const
        {
            return mData.M();
        }

// ------------------------------------------------------------------------------

        real
        RefGas::reference_formation_enthalpy() const
        {
            return mData.Hf();
        }

// ------------------------------------------------------------------------------

        bool
        RefGas::has_thermo() const
        {
            return mHaveThermo;
        }

//------------------------------------------------------------------------------

        bool
        RefGas::has_conductivity() const
        {
            return mHaveConductivity;
        }

//------------------------------------------------------------------------------

        bool
        RefGas::has_viscosity() const
        {
            return mHaveViscosity ;
        }


//------------------------------------------------------------------------------

        bool
        RefGas::has_components() const
        {
            return mHaveComponents;
        }

//------------------------------------------------------------------------------

        bool
        RefGas::is_noble() const
        {
            return mAmNoble;
        }

//------------------------------------------------------------------------------

        Spline *
        RefGas::heat_spline()
        {
            return & mHeatSpline;
        }

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

        const Spline *
        RefGas::heat_spline() const
        {
            return & mHeatSpline;
        }

//------------------------------------------------------------------------------

        Spline *
        RefGas::viscosity_spline()
        {
            return & mViscositySpline;
        }

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

        const Spline *
        RefGas::viscosity_spline() const
        {
            return & mViscositySpline;
        }

//------------------------------------------------------------------------------

        Spline *
        RefGas::conductivity_spline()
        {
            return & mConductivitySpline;
        }

// - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

        const Spline *
        RefGas::conductivity_spline() const
        {
            return & mConductivitySpline;
        }

//------------------------------------------------------------------------------
    }
}
#endif //BELFEM_CL_GT_THERMO_HPP
