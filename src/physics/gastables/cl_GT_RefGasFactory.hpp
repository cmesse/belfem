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

#ifndef BELFEM_CL_GT_REFGASFACTORY_HPP
#define BELFEM_CL_GT_REFGASFACTORY_HPP

#include "typedefs.hpp"
#include "cl_Vector.hpp"

#include "cl_GT_RefGas.hpp"
#include "fn_GT_data_path.hpp"

namespace belfem
{
    class SpMatrix;

    namespace gastables
    {
        class InputThermo;
        class InputTransport;
        class InputData;
        class InputAlpha;

//------------------------------------------------------------------------------

        /**
         * Builds RefGas objects from the shipped data tables.
         * The factory owns four readers and parses records as species are created.
         * create_refgas connects tabulated intervals, extrapolates below and above them, and
         * synthesizes missing viscosity and conductivity with the Lucas and Chung correlations
         * when caloric and critical data are available.
         *
         * The caller owns and must delete the returned RefGas. The factory may be destroyed first.
         * gastables::data_path() uses $BELFEM_DATA or searches for share/fluid relative
         * to the working directory.
         * @ingroup grp_physics_gastables
         * @see @ref physics_gastables_gastables_usage_guide
         */
        class RefGasFactory
        {
            InputThermo    * mThermo;
            InputTransport * mTransport;
            InputData      * mData;
            InputAlpha     * mAlpha;

            Vector< real >   mTemperatures;
            SpMatrix         mHelpMatrix;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            RefGasFactory( const string aDataPath = gastables::data_path() );

//------------------------------------------------------------------------------

            ~RefGasFactory();

//------------------------------------------------------------------------------

            // owns the four input parsers
            RefGasFactory( const RefGasFactory & ) = delete;
            RefGasFactory & operator=( const RefGasFactory & ) = delete;

//------------------------------------------------------------------------------

            RefGas *
            create_refgas( const string & aLabel );

//------------------------------------------------------------------------------

            void
            create_temperature_steps( Vector< real > & aTemperatureSteps );

//------------------------------------------------------------------------------

            void
            create_helpmatrix( SpMatrix & aHelpMatrix );

//------------------------------------------------------------------------------

            bool
            interaction_viscosity_exists(
                    const string & aA,
                    const string & aB );

//------------------------------------------------------------------------------

            RefGas *
            create_interaction_viscosity( const string & aA, const string & aB );

//------------------------------------------------------------------------------
        };
    }
}
#endif //BELFEM_CL_REFGASFACTORY_HPP
