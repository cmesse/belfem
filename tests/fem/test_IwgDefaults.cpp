/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 *
 * An IWG subclass that omits the symmetry argument must be Unsymmetric:
 * MUMPS is handed the full matrix. No Maxwell headers: always compiled.
 */

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "cl_IWG.hpp"
#include "en_IWGs.hpp"
#include "en_SolverEnums.hpp"

using namespace belfem;

namespace
{
    // IWG_Custom as the user guide documents it: type and dimensionality only
    class IwgProbe : public fem::IWG
    {
        public:
            IwgProbe() :
                fem::IWG( IwgType::UNDEFINED, ModelDimensionality::TwoD )
            {
            }
    };

    class SymmetricIwgProbe : public fem::IWG
    {
        public:
            SymmetricIwgProbe() :
                fem::IWG( IwgType::UNDEFINED, ModelDimensionality::TwoD,
                          IwgMode::Iterative, SymmetryMode::PositiveDefiniteSymmetric )
            {
            }
    };
}

TEST( IwgDefaults, SubclassOmittingTheArgumentIsUnsymmetric )
{
    IwgProbe tProbe ;
    EXPECT_EQ( tProbe.symmetry_mode(), SymmetryMode::Unsymmetric );
}

TEST( IwgDefaults, ExplicitSymmetricIsHonored )
{
    // an explicit mode checks that the accessor is not constant
    SymmetricIwgProbe tProbe ;
    EXPECT_EQ( tProbe.symmetry_mode(), SymmetryMode::PositiveDefiniteSymmetric );
}
