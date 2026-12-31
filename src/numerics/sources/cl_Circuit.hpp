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

#ifndef BELFEM_CL_CIRCUIT_HPP
#define BELFEM_CL_CIRCUIT_HPP
#include "typedefs.hpp"
#include "hdf5_types.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"

namespace belfem
{
    enum class CircuitStatus : int
    {
        Failed  = 0, //!< singular or not finite: the caller must reject the step
        Solved  = 1,
        Pending = 2  //!< not converged: usable for an iterate, not for an accepted step
    };

    class Circuit
    {
        public:

        Circuit() = default ;
        virtual ~Circuit() = default ;

        // Deleting these prevents a subclass that owns allocations from being implicitly
        // copyable. A hand-written copy constructor can still default-initialize this base.
        Circuit( const Circuit & ) = delete ;
        Circuit( Circuit && ) = delete ;
        Circuit & operator=( const Circuit & ) = delete ;
        Circuit & operator=( Circuit && ) = delete ;

        virtual void
        set_timestep( const real aTimestep ) = 0 ;

        virtual void
        set_omega( const real aOmega ) = 0 ;

        virtual void
        compute_jacobian_and_rhs() = 0 ;

        virtual void
        compute_MNA_matrix() = 0 ;

        virtual void
        shift() = 0 ;

        virtual void
        shift_back() = 0 ;

        virtual void
        solve() = 0 ;

        virtual real
        residual() const = 0 ;

        //! Rank 0 only. Solve for the terminal currents aI, counted from node + into the field, and
        //! linearise there: U( aI + dI ) = aU - aZ * dI, U = V+ - V-, aZ in Ohm.
        //! Pending returns the U predicted by the last tangent; after Failed, aU and aZ are not set.
        virtual CircuitStatus
        linearize( const Vector< real > & aI, Vector< real > & aU, Matrix< real > & aZ ) = 0 ;

        virtual index_t
        number_of_terminal_pairs() const = 0 ;

        //! where and by how much the last linearize() missed its tolerance; empty after Solved
        virtual const string &
        defect_report() const = 0 ;

        virtual real
        current( const index_t aIndex ) const = 0 ;

        virtual real
        voltage( const index_t aIndex ) const = 0 ;

        virtual void
        set_current_and_voltage( const index_t aIndex, const real aI, const real aV ) = 0 ;

        //! rank 0 only, see SourceFunction::find_corners
        virtual void
        find_corners( const real aTime, real & aLast, real & aNext ) const
        {}

        virtual void
        save_timestep() = 0 ;

        virtual void
        save_state( hid_t aFile ) = 0 ;

        virtual void
        load_state( hid_t aFile ) = 0 ;

    };
}
#endif // BELFEM_CL_CIRCUIT_HPP
