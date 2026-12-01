/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California,
 * through Lawrence Berkeley National Laboratory (subject to receipt of any
 * required approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 *
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

/*
 * Ownership contracts checked by the compiler: each class below frees raw
 * resources in its destructor, so all four copy and move members must stay
 * deleted. A regression is a compile error. ElectricalCircuit is checked in
 * the circuit suite.
 */

#include <gtest/gtest.h>
#include <type_traits>

#include "typedefs.hpp"
#include "cl_Solver.hpp"
#include "cl_IF_ElementMapper.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_Controller.hpp"
#include "cl_IWG.hpp"
#include "cl_Mesh.hpp"

namespace
{
    template< typename T >
    constexpr bool
    is_pinned_in_place()
    {
        return ! std::is_copy_constructible_v< T >
            && ! std::is_copy_assignable_v< T >
            && ! std::is_move_constructible_v< T >
            && ! std::is_move_assignable_v< T > ;
    }
}

static_assert( is_pinned_in_place< belfem::fem::Kernel >(),
               "Kernel owns dof managers, IWGs, materials and boundary conditions; it must not be copied or moved" );

static_assert( is_pinned_in_place< belfem::Solver >(),
               "Solver owns its wrapper; it must not be copied or moved" );

static_assert( is_pinned_in_place< belfem::fem::ElementMapper >(),
               "ElementMapper owns its interpolation functions; it must not be copied or moved" );

// the clock accessors return references, not copies
static_assert( std::is_same_v< decltype( std::declval< const belfem::fem::Controller & >().time() ),
                               const belfem::real & >,
               "Controller::time() must return a reference" );

static_assert( std::is_same_v< decltype( std::declval< const belfem::fem::Controller & >().time_thermal() ),
                               const belfem::real & >,
               "Controller::time_thermal() must return a reference" );

// the calculator keeps a const reference to the timestep: both sources
// must return a reference, or the member dangles
static_assert( std::is_same_v< decltype( std::declval< belfem::fem::IWG & >().delta_time() ),
                               belfem::real & >,
               "IWG::delta_time() must return a reference" );

static_assert( std::is_same_v< decltype( std::declval< belfem::Mesh & >().time_stamp() ),
                               belfem::real & >,
               "Mesh::time_stamp() must return a reference" );

TEST( Ownership, ContractsHoldAtCompileTime )
{
    // the static_asserts above are the test
    EXPECT_TRUE( is_pinned_in_place< belfem::fem::Kernel >() );
    EXPECT_TRUE( is_pinned_in_place< belfem::Solver >() );
    EXPECT_TRUE( is_pinned_in_place< belfem::fem::ElementMapper >() );
}
