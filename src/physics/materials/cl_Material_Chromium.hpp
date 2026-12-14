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

#ifndef BELFEM_CL_MATERIAL_CHROMIUM_HPP
#define BELFEM_CL_MATERIAL_CHROMIUM_HPP

#include "cl_Material_Metal.hpp"
#include "cl_Bezier.hpp"

namespace belfem
{
    namespace material
    {
//------------------------------------------------------------------------------

        /**
         * @brief Chromium (Cr), body-centered cubic, antiferromagnetic
         * Registered in cl_MaterialFactory as "chromium", "cr".
         * The quasi-harmonic elastic moduli K and G in Metal::create_mech use the
         * cryogenic plateau of Palmer and Lee 1971 (10.1080/14786437108227390)
         * with a constant Poisson ratio of 0.2371.
         * Treat thermal expansion, heat capacity, and elastic constants within roughly
         * 20 K of the 311 K Néel or 123 K spin-flip transition as smoothed.
         * The Grüneisen branch anchors above the dln(C)/dT sign change at 261.8 K
         * and below the Néel point. A refit can trigger the guard in
         * create_low_temperature_alpha().
         */
        class Chromium : public Metal
        {
            Bezier * mThermalExpansion = nullptr ;
            Vector< real > mThermalExpansionCryo ;

            Cell< Bezier * > mDebyeBeziers ;

            Vector< real > mBSKohlerSwitch ;
            Cell< Vector< real > > mKohlerLongPolys ;
            Cell< Vector< real > > mKohlerTransPolys ;

        public:

            Chromium( const real RRR = BELFEM_QUIET_NAN,
                      const bool aBuildTables = true );

            ~Chromium() override ;

            //! Neel temperature ( spin density wave ) [K]
            static constexpr real gTNeel = 311.0 ;

            //! spin flip transition temperature [K]
            static constexpr real gTSpinFlip = 123.0 ;

        protected:

            real
            alpha_custom( const real T ) const override ;

            real debye_custom(const real T) const override ;

            real
            kohler( const real B, const real S, const real beta ) const override ;

        private:

            void
            set_constants();

            void
            create_alpha();

            void
            create_cp();

            void
            create_debye();

            void
            create_kohler();
        };

//------------------------------------------------------------------------------

    }
}
#endif //BELFEM_CL_MATERIAL_CHROMIUM_HPP
