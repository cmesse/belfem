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

#ifndef BELFEM_CL_MATERIAL_NICKEL_HPP
#define BELFEM_CL_MATERIAL_NICKEL_HPP


#include "cl_Material_Ferromagnetic.hpp"
#include "cl_Bezier.hpp"

namespace belfem
{
    namespace material
    {
        /**
         * @brief Nickel ( Ni ), face centered cubic, ferromagnetic
         *
         * Elastic moduli: the quasi-harmonic closure ( Metal::create_mech ) fitted 0-300 K to the
         * saturated ( 10 kOe ) single-crystal constants of Alers, Neighbours and Sato 1960
         * ( 10.1016/0022-3697(60)90125-6, Table 2 ), Hill-averaged; cross-checked against Ledbetter
         * and Reed 1973 ( 10.1063/1.3253127, Table 6 ).
         *
         * Not represented: the Delta-E dip of the DEMAGNETIZED state below the Curie point
         * ( Blanke 1989; Ledbetter and Reed 1973, section 15 ), since BELFEM's nickel parts sit
         * saturated in tesla-level fields; an unmagnetized part near 500 K is served an E about
         * 40 % too stiff. Above 300 K the curve is the quasi-harmonic extrapolation.
         * The thermal expansion Bezier ends at 600 K and is clamped up to T_max.
         */
        class Nickel : public Ferromagnetic
        {
            Bezier * mReducedMagnetization = nullptr ;
            Bezier * mThermalExpansion = nullptr ;
            Vector< real > mThermalExpansionCryo ;

            // debye temperature
            Vector< real > mDebyePoly ;

            Vector< real > mBSKohlerSwitch ;
            Bezier * mKohlerLongBezier = nullptr ;
            Cell< Vector< real > > mKohlerLongPolys ;
            Cell< Vector< real > > mKohlerTransPolys ;

        public:

            Nickel( const real RRR = BELFEM_QUIET_NAN,
                  const bool aBuildTables = true );

            ~Nickel() override;

        protected :

            real
            compute_mred( real T ) const override;

            real
            alpha_custom( const real T ) const override ;

            real
            debye_custom(const real T) const override ;

            real
            kohler( const real B, const real S, const real beta ) const override ;

        private:

            void
            create_magnetization_curve();

            void
            set_constants();

            void
            create_alpha();

            void
            create_cp();

            void
            create_debye_and_rho();

            void
            create_kohler();

        };

        inline real Nickel::compute_mred( real T ) const
        {
            real Tc = this->constant_property( MaterialProperty::Tcurie );
            if ( T  > Tc + BELFEM_EPSILON ) return 0.0 ;
            return mReducedMagnetization->y( T / Tc );
        }

        inline real Nickel::debye_custom( const real T) const
        {
            return polyval( mDebyePoly, T );
        }

    }
}

#endif //BELFEM_CL_MATERIAL_NICKEL_HPP
