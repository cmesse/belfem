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

#ifndef CL_BHCURVE_HPP
#define CL_BHCURVE_HPP
#include "typedefs.hpp"

namespace belfem
{
    namespace material
    {
//------------------------------------------------------------------------------

        /**
         * @brief B-H curve for ferromagnetic materials
         * Use BhSplineCurve for cubic spline interpolation of tabulated data.
         * For fields above saturation, B = μ₀·(H + Msat) and H = ν₀·B − Msat,
         * with Msat = ν₀·Bsat − Hsat in A/m.
         *
         * The HDF5 database has one group per material. Each group stores two serialized
         * cubic splines, "bnur" (ν(B)/ν₀) and "hnur" (μ₀/μ(H)), and the scalars "bsat"
         * and "hsat". The material takes ownership through load_bh_curve().
         * @ingroup grp_physics_materials
         * @see @ref physics_materials_materials_usage_guide
         */
        class BhCurve
        {
//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------
            const proc_t mCommRank ;   //!< MPI rank
            const string mPath ;      //!< path where data file is located
            const string mLabel ;     //!< Material label for error messages



//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            /**
             * @brief Records the database path and group label.
             * @param aPath  path to the HDF5 database file
             * @param aLabel material group name
             */
            BhCurve( const string & aPath, const string & aLabel );

            /**
             * @brief Virtual destructor ( the concrete curve owns and deletes its splines )
             */
            virtual ~BhCurve() = default ;

            /**
             * @brief Reluctivity ν(B) = H/B
             * @param B Magnetic flux density magnitude [T]
             * @return Reluctivity ν [A/(T·m)]
             *
             * For B < Bsat: Uses cubic spline interpolation
             * For B ≥ Bsat: Returns ν₀ - Msat/B (linear + offset)
             */
            virtual real
            nu( const real B ) const;

            /**
             * @brief Permeability μ(H) = B/H
             * @param H Magnetic field intensity magnitude [A/m]
             * @return Permeability μ [T·m/A]
             *
             * For H < Hsat: Uses cubic spline interpolation
             * For H ≥ Hsat: Returns μ₀·(1 + Msat/H)
             */
            virtual real
            mu( const real H ) const ;

            /**
             * @brief Permeability and its derivative with respect to H
             * @param H           magnetic field intensity magnitude [A/m]
             * @param[out] mu     permeability μ(H) [T·m/A]
             * @param[out] dmudH  derivative dμ/dH [T·m²/A²]
             *
             * BhSplineCurve uses spline evaluation and differentiation for H < Hsat.
             * For H ≥ Hsat it uses analytical formulas for the linear regime.
             */
            virtual void
            dmudH( const real H, real & mu, real & dmudH ) const ;

            /**
             * @brief Permeability with its first and second derivative with respect to H
             * @param H Magnetic field intensity magnitude [A/m]
             * @param[out] mu Permeability μ(H) [T·m/A]
             * @param[out] dmudH Derivative dμ/dH [T·m/A²]
             * @param[out] d2mudH2 Second derivative d²μ/dH² [T·m/A³]
             */
            virtual void
            d2mudH2( const real H, real & mu, real & dmudH, real & d2mudH2 ) const ;

            /**
             * @brief Magnetic flux density from field intensity
             * @param H Magnetic field intensity magnitude [A/m]
             * @return Magnetic flux density B [T]
             *
             * Convenience function: B = μ(H) · H
             */
            real
            B( const real H ) const;

            /**
             * @brief Magnetic field intensity from flux density
             * @param B Magnetic flux density magnitude [T]
             * @return Magnetic field intensity H [A/m]
             *
             * Convenience function: H = ν(B) · B
             */
            real
            H( const real B ) const ;

        };

//------------------------------------------------------------------------------

        inline real
        BhCurve::B( const real H ) const
        {
            return this->mu( H ) * H ;
        }

        inline real
        BhCurve::H( const real B ) const
        {
            return this->nu( B ) * B ;
        }

//------------------------------------------------------------------------------
    }
}
#endif //CL_BHCURVE_HPP
