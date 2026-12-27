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

#ifndef BELFEM_CL_FEM_BOUNDARYCONDITION_HPP
#define BELFEM_CL_FEM_BOUNDARYCONDITION_HPP

#include "cl_InputFile.hpp"
#include "cl_SourceFunction.hpp"
#include "en_FEM_BoundaryConditionType.hpp"

namespace belfem
{
    namespace fem
    {
//-----------------------------------------------------------------------------

        // These pointer-only declarations keep the circuit library off the DofManager
        // include graph. The implementation file includes cl_FEM_DofManager.hpp.
        class DofManager ;
        class Dof ;

//-----------------------------------------------------------------------------

        class PhysicalBoundaryCondition
        {
//-----------------------------------------------------------------------------
        protected :
//-----------------------------------------------------------------------------

            const index_t mIndex ;

            BoundaryConditionType mType ;

            //! Exodus/global-variable name of this condition, assigned by the
            //! creating factory from the input-file group ( section header
            //! label, else type + occurrence ordinal ). Empty = this BC does
            //! not publish a global ( e.g. Bearing, which imposes no scalar )
            string mLabel = "" ;

            SourceFunction * mFunction = nullptr ;

            real mValue = BELFEM_EPS ;

            //Scaling
            real mScale = 1.0 ;

            Vector < real > mDirection = Vector < real >(3,0.0) ;

            unit mUnits;

            //! the deck stated the amplitude as a flux density ( tesla family )
            //! rather than as a field strength, so mScale carries the nu0 = 1/mu0
            //! conversion. Read by MaxwellFactory to warn about a ferro-bounded
            //! sideset, where B = mu0*H does not hold. Explicitly initialised:
            //! mUnits above is NOT, and cannot be used for this
            bool mAmplitudeIsFluxDensity = false ;

            Vector < id_t > mDomains;

            bool mIsThinShell ;

            DofManager * mDofMngr = nullptr;

            Dof * mAbstractDof = nullptr;

            //! Only the master stores these Dirichlet dofs. The dof manager owns them.
            Cell< Dof * > mDirichletDofs ;
            Cell< id_t >  mDirichletSideSets ;

//-----------------------------------------------------------------------------

        public :
//-----------------------------------------------------------------------------

            PhysicalBoundaryCondition( const index_t aIndex ) ;

            ~PhysicalBoundaryCondition() ;

//-----------------------------------------------------------------------------

            index_t
            index() const ;

//-----------------------------------------------------------------------------

            void
            set_function( SourceFunction * aBCFunction ) ;

//-----------------------------------------------------------------------------

            void
            set_direction( real x, real y, real z ) ;

//-----------------------------------------------------------------------------

            void
            set_type( BoundaryConditionType aType ) ;

//-----------------------------------------------------------------------------

            void
            set_units( unit aUnits ) ;

//-----------------------------------------------------------------------------

            void
            set_amplitude_is_flux_density( const bool aFlag ) ;

//-----------------------------------------------------------------------------

            bool
            amplitude_is_flux_density() const ;

//-----------------------------------------------------------------------------

            void
            set_domains( Vector < id_t > aDomains, const bool aIsThinShell = false ) ;

//-----------------------------------------------------------------------------

            void
            set_field( DofManager * aField ) ;

//-----------------------------------------------------------------------------

            void
            set_scale( real aScale ) ;

//-----------------------------------------------------------------------------

            real &
            scale() ;

//-----------------------------------------------------------------------------

            SourceFunction *
            function() ;

//-----------------------------------------------------------------------------

            Vector< id_t > &
            domains() ;

//-----------------------------------------------------------------------------

            BoundaryConditionType
            type() ;

//-----------------------------------------------------------------------------

            bool
            is_thinshell() ;

//-----------------------------------------------------------------------------

            real
            value() ;

//-----------------------------------------------------------------------------

            void
            fix( real aValue ) ;

//-----------------------------------------------------------------------------

            Vector < real > &
            direction() ;

//-----------------------------------------------------------------------------

            unit
            units() ;

//-----------------------------------------------------------------------------

            void
            impose_bc( real aTime ) ;

//-----------------------------------------------------------------------------

            //! Call only for Dirichlet conditions, before the dof manager is initialized.
            //! The initial prescribed value is zero.
            void
            link_dirichlet_dofs() ;

//-----------------------------------------------------------------------------

            const Cell< Dof * > &
            dirichlet_dofs() const ;

//-----------------------------------------------------------------------------

            //! aValue is set only if the function returns true
            bool
            is_constant( real & aValue ) const ;

//-----------------------------------------------------------------------------

            //! the first sideset that led to the dof with the same index in dirichlet_dofs()
            const Cell< id_t > &
            dirichlet_sidesets() const ;

//-----------------------------------------------------------------------------

            //! set the global-variable name ( factories only; empty = no
            //! global is published for this condition )
            void
            set_label( const string & aLabel ) ;

//-----------------------------------------------------------------------------

            const string &
            label() const ;

//-----------------------------------------------------------------------------

            //! Write mValue to the mesh global if the label is set and the variable exists.
            //! The factories create these globals on rank 0 for Exodus and the memory dump.
            //! Calls from impose_bc() on workers or before creation have no effect.
            //! Circuit conditions call this from fix() during the rank-0 circuit solve.
            void
            update_global() ;

//-----------------------------------------------------------------------------
        };

//-----------------------------------------------------------------------------

        //! Call before the dof manager is initialized. Stops if two conditions prescribe
        //! a value at the same node, unless both are equal constants.
        //! aZeroSideSets: mesh sidesets on which the caller fixes the field to zero
        void
        link_dirichlet_conditions(
                const Cell< PhysicalBoundaryCondition * > & aConditions,
                DofManager                                * aField,
                const Cell< id_t >                        & aZeroSideSets = Cell< id_t >() );
    }
}

#endif //BELFEM_CL_FEM_BOUNDARYCONDITION_HPP
