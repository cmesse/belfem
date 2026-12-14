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

// The bare fixture name resolves through gBelfemDataPath at plugindata/material.
// The fixture links nothing. The test executable exports set_user_defined(),
// following the contract in UserLibraryTemplate.cmake.

#include "cl_SourceFunction.hpp"

using belfem::real;
using belfem::SourceFunction;

namespace
{
    //! a waveform no builtin type produces, so a passing test cannot be
    //! satisfied by the object's default state
    real
    test_plugin_waveform( const real aTime )
    {
        return 7.0 * aTime + 3.0 ;
    }
}

//------------------------------------------------------------------------------

extern "C" void
TestPluginSource_init( SourceFunction * aSource )
{
    aSource->set_user_defined( &test_plugin_waveform );
}

//------------------------------------------------------------------------------
