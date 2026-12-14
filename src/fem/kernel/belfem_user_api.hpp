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

// A user-defined material, defect or source function needs only this header.
// Keep cl_Vector.hpp, cl_Matrix.hpp and classes using them out of the plugin API.
// All headers below compile with neither BELFEM_ARMADILLO nor BELFEM_BLAZE defined.
// The host resolves gTbulk at load time for plugins that instantiate the power laws.

#ifndef BELFEM_USER_API_HPP
#define BELFEM_USER_API_HPP
#include "typedefs.hpp"
#include "constants.hpp"
#include "globals.hpp"
#include "fn_sprint.hpp"
#include "assert.hpp"
#include "cl_Bitset.hpp"
#include "cl_Cell.hpp"
#include "cl_Material.hpp"
#include "cl_Material_UserDefined.hpp"
#include "fn_Material_UserDefinedPolynomials.hpp"
#include "cl_JcFunction.hpp"
#include "cl_JcFunction_UserDefined.hpp"
#include "cl_SourceFunction.hpp"
#include "powerlaws.hpp"
#endif //BELFEM_USER_API_HPP
