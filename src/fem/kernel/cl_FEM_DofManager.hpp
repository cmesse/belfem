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
#ifndef BELFEM_CL_FEM_DOFMANAGER_HPP
#define BELFEM_CL_FEM_DOFMANAGER_HPP

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Vector.hpp"
#include "cl_Map.hpp"
#include "cl_Mesh.hpp"
#include "cl_IWG.hpp"

#include "cl_FEM_Dof.hpp"
#include "cl_FEM_Bearing.hpp"
#include "cl_FEM_Block.hpp"
#include "cl_FEM_SideSet.hpp"

#include "en_IntegrationScheme.hpp"

#include "cl_FEM_DofManagerBase.hpp"
#include "cl_FEM_DofMgr_Parameters.hpp"
#include "cl_FEM_DofMgr_DofData.hpp"
#include "cl_FEM_DofMgr_BlockData.hpp"
#include "cl_FEM_DofMgr_SideSetData.hpp"
#include "cl_FEM_DofMgr_BearingData.hpp"
#include "cl_FEM_DofMgr_FieldData.hpp"
#include "cl_FEM_DofMgr_SolverData.hpp"
#include "cl_FEM_DofMgr_EigenValues.hpp"

namespace belfem
{
    namespace fem
    {
        class Kernel;
        class Postprocessor ;

        /**
         * @brief Main workhorse: DOF management, assembly coordination and the solver interface.
         *
         * @ingroup grp_fem_kernel
         * @see @ref fem_kernel_dof_manager_usage_guide
         */
        class DofManager : public DofManagerBase
        {
            //! index of this manager on kernel
            const index_t mIndex ;

            //! the parameter object
            dofmgr::Parameters  * mParams ;

            //! data object for DOF handling
            dofmgr::DofData     * mDofData ;

            //! data object for block handling
            dofmgr::BlockData   * mBlockData ;

            //! data object for sideset handling
            dofmgr::SideSetData * mSideSetData ;

            //! data object for bearings
            dofmgr::BearingData * mBearingData ;

            //! data object for fields
            dofmgr::FieldData   * mFieldData ;

            //! data object for solver
            dofmgr::SolverData  * mSolverData ;

            //! data object for eigenvalues
            dofmgr::EigenValues  * mEigenValues ;

            //! flag telling if system has been initialized
            bool mInitializedFlag = false ;

            //! postprocessors ( L2 projections onto secondary fields ).
            //! Pushed in by the factory, owned and deleted by this dof manager
            Cell< Postprocessor * > mPostprocessors ;

            //! flag telling if the matrix has been computed.
            //! this flag will be reset once solve() is called
            bool mJacobianIsUpToDate = false ;

            //! ID-to-element cache, filled by set_equation()
            Map< id_t, Element * > mElementMap ;

            Cell< string > mPostprocessorSourceFields ;
            Cell< string > mPostprocessorTargetFields ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            /**
             * Borrows aParent, which owns this manager; aIndex is its index in the kernel.
             */
            DofManager(
                          Kernel         * aParent,
                    const index_t          aIndex );

//-----------------------------------------------------------------------------

            ~DofManager() override;

//-----------------------------------------------------------------------------

            /**
             * select the equation that is to be solved
             */
             void
             set_equation( IWG * aIWG );

//-----------------------------------------------------------------------------

            /**
             * Prints only on rank aRank. It does not communicate.
             */
             void
             print( const proc_t aRank=0 ) ;

//------------------------------------------------------------------------------

             uint
             sideset_integration_order() const override ;

//------------------------------------------------------------------------------

             uint
             block_integration_order() const override ;

//------------------------------------------------------------------------------

             IntegrationScheme
             integration_scheme() const override ;

//------------------------------------------------------------------------------

             bool
             is_initialized() const override
             {
                 return mInitializedFlag ;
             }

//------------------------------------------------------------------------------

            Dof *
            dof( const id_t aID ) override;

//------------------------------------------------------------------------------

            bool
            dof_exists( const id_t aID ) const override ;

//------------------------------------------------------------------------------

            /**
             * The non-hanging dofs, owned by DofData; pointers are borrowed and invalidated
             * by a reset of the dof data.
             */
            Cell< Dof * > &
            dofs();

//-----------------------------------------------------------------------------

            Bearing *
            bearing( const id_t aID );

//-----------------------------------------------------------------------------

            SideSet *
            sideset( const id_t aID ) override;

//------------------------------------------------------------------------------

            Block *
            block( const id_t aID ) override;

//------------------------------------------------------------------------------

            void
            extract_abstract_dofs_from_mesh() ;

//------------------------------------------------------------------------------

            id_t
            calculate_dof_id( const mesh::Node * aNode , const uint aDofType )  const override;

//------------------------------------------------------------------------------

            id_t
            calculate_dof_id( const mesh::Edge * aEdge , const uint aDofType )  const override;

//------------------------------------------------------------------------------

            id_t
            calculate_dof_id( const mesh::Face * aFace , const uint aDofType )  const;

//------------------------------------------------------------------------------

            id_t
            calculate_dof_id( const mesh::Facet * aFacet , const uint aDofType )  const override;

//-----------------------------------------------------------------------------

            void
            initialize() override;

//-----------------------------------------------------------------------------

            //! seed-mode overload: aSeedFreeDofsOnly = true skips the
            //! fixed-dof dof -> field write during init_dof_values(), so
            //! fields restored before this call ( load_memdump ) survive at
            //! Dirichlet nodes. The zero-arg override above must stay: it
            //! keeps base-pointer callers on full-mode virtual dispatch
            void
            initialize( const bool aSeedFreeDofsOnly );

//------------------------------------------------------------------------------

            void
            zero();

//-----------------------------------------------------------------------------

            /** Collective; the first call initializes the system and voids the stored
             *  eigenvalues. The three compute_* below share this contract. */
            void
            compute_jacobian( const bool aReset=true );

//-----------------------------------------------------------------------------

            void
            compute_rhs( const bool aReset=true );

//-----------------------------------------------------------------------------

            void
            compute_jacobian_and_rhs( const bool aReset=true );

//-----------------------------------------------------------------------------

            void
            compute_full_matrices( const bool aReport = true );

//------------------------------------------------------------------------------

             /**
              * Collective: constructs the solver, then a barrier. Parallel solvers use the settings of rank 0.
              */
            void
            set_solver( const SolverParameters & aParams );

//------------------------------------------------------------------------------

            dofmgr::SolverData *
            solver_data() ;

//------------------------------------------------------------------------------
            /**
             * The solver is borrowed; this manager's solver data owns it.
             */
            Solver *
            solver();

//-----------------------------------------------------------------------------

            /** Collective; consumes the Jacobian: compute_jacobian() must have run since the
             *  last solve ( BELFEM_ERROR otherwise ). */
            void
            solve();

//-----------------------------------------------------------------------------

            //! phase 1 of the two-phase iterative solve: residual
            //! of the committed state under the current assembly, no update
            void
            compute_residual();

//-----------------------------------------------------------------------------

            //! phase 2: linear solve + update consuming compute_residual()'s
            //! result; must be entered on every rank
            void
            solve_from_residual();

//-----------------------------------------------------------------------------

            /** Collective: the convergence measure of iteration aIteration, identical on every
             *  rank; absolute_residual() is the unnormalized norm. */
            real
            residual( const uint aIteration );

//-----------------------------------------------------------------------------

            /**
             * absolute residual norm of the last residual() call
             */
            real
            absolute_residual() const ;

//-----------------------------------------------------------------------------

            //! residual work on the state and its round-off scale, both master only
            real
            residual_work() const ;

            real
            residual_work_scale() const ;

//-----------------------------------------------------------------------------

            /**
             * pre-update residual of the entry state under the current
             * assembly ( Newton iterates only, QUIET_NAN otherwise ) — the
             * honest backtracking reference for the controller's line search
             */
            real
            pre_update_residual() const ;

//-----------------------------------------------------------------------------

            /**
             * fixed-point residual ||G(x)-x|| / ||x|| of the last Anderson
             * update ( REAL_MAX while Anderson is off )
             */
            real
            fixed_point_residual() const ;

//-----------------------------------------------------------------------------

            /**
             * true if the last solve failed softly ( soft-fail contract,
             * see solver::Wrapper ); rank-uniform
             */
            bool
            solve_failed() ;

//-----------------------------------------------------------------------------

            /**
             * Collective gather to the master ( a barrier inside ).
             */
            void
            collect_fields( const Cell< string > & aFieldLabels ) override ;

//-----------------------------------------------------------------------------

            /**
             * Collects one field, with barriers before and after collection.
             */
            void
            collect_field( const string & aFieldLabel ) ;

//-----------------------------------------------------------------------------

            /**
             * Collective inverse of collect_fields(): the master sends, the workers receive.
             */
            void
            distribute_fields( const Cell< string > & aFieldLabels ) override ;

//-----------------------------------------------------------------------------

            /**
             * Collective: a collect, a barrier, then a distribute.
             */
            void
            synchronize_fields( const Cell< string > & aFieldLabels ) override ;

//-----------------------------------------------------------------------------

            /** Collective: loads are assembled and collected; one right-hand side only. */
            void
            compute_volume_loads( const Vector< id_t > & aBlockIDs );

//-----------------------------------------------------------------------------
            /**
             * Block form of the assembled system, x = free dofs, y = fixed dofs:
             *   [ J  -D ] [ x ]   [ f ]
             *   [ E   I ] [ y ] = [ g ]
             * D = -K_fd, so J x = f + D y gives the unknowns and E x + I y = g the reactions.
             * The accessors below borrow the blocks; the next initialize() invalidates them.
             */

            SpMatrix *
            system_matrix() ; // A: Free → Free coupling ( the Picard operator )

//-----------------------------------------------------------------------------

            SpMatrix *
            dirichlet() ;     // D matrix: Free → Fixed (Dirichlet BCs)

//-----------------------------------------------------------------------------

            SpMatrix *
            enforcement() ;   // E matrix: Fixed → Free (enforces constraints, computes forces)

//-----------------------------------------------------------------------------

            SpMatrix *
            imposition() ;    // I matrix: Fixed → Fixed (self-coupling of imposed values)

//-----------------------------------------------------------------------------

            SpMatrix *
            full_mass();

//-----------------------------------------------------------------------------

            SpMatrix *
            full_stiffness();

//-----------------------------------------------------------------------------

            /** Resizes aLHS and fills it in DOF order: free DOFs first, then fixed. */
            void
            full_lhs( Vector< real > & aLHS );

            //! Fixes the nodal dofs of type 0 on the mesh sidesets, or their independent sources, to zero.
            //! Returns each fixed dof once, with the first sideset that led to it.
            //! Call on all ranks before initialize(). Only the master acts.
            void
            fix_nodes_on_sidesets(
                    const Vector< id_t > & aSideSetIDs,
                          Cell< Dof * >  & aDofs,
                          Cell< id_t >   & aDofSideSets );

//------------------------------------------------------------------------------

            //! Collective. Writes the fixed dof values into the fields and recomputes the hanging dofs.
            void
            publish_fixed_dofs();

//------------------------------------------------------------------------------

            //! Same order as full_lhs, read from the fields: after a restart, fixed dofs hold stale values.
            //! aLevel 0 is the current field, level k > 0 the history field k-1.
            void
            full_lhs_from_fields( Vector< real > & aLHS, const uint aLevel = 0 );

//-----------------------------------------------------------------------------

            /** Rank-local entries on the workers, the collected global vector on the master. */
            Vector< real >  &
            rhs_vector();

//------------------------------------------------------------------------------

            real
            rhs_norm();

//------------------------------------------------------------------------------

            void
            load_system( const string & aPath );

//------------------------------------------------------------------------------

            void
            save_system( const string & aPath );

//------------------------------------------------------------------------------

            void
            init_dof_values();

//------------------------------------------------------------------------------

            //! Copy field values into the free degrees of freedom only. Fixed values are
            //! preserved, and the fields are untouched.
            //! Call after initialize() and after the fields have been populated or restored.
            void
            seed_dof_values();

//------------------------------------------------------------------------------

            void
            reset_convection();

//------------------------------------------------------------------------------
#ifdef BELFEM_HDF5

            void
            load_system( HDF5 & aFile );

            void
            save_system( HDF5 & aFile );

#endif
//-----------------------------------------------------------------------------

            bool
            sideset_exists( const id_t & aID ) const override ;

//-----------------------------------------------------------------------------

            bool
            block_exists( const id_t & aID ) const override ;

//-----------------------------------------------------------------------------

            /**
             * check that the fields demanded by the IWG exist on the mesh
             * and create them otherwise
             */
            void
            create_fields( IWG * aIWG );

//-----------------------------------------------------------------------------

            /**
             * Owned by this manager; the container is a view.
             */
             Cell< Postprocessor * > &
             postprocessors();

//-----------------------------------------------------------------------------

            /**
             * Collective: computes the projection matrices; every rank must enter.
             */
             void
             initialize_postprocessors();

//-----------------------------------------------------------------------------

            /**
             * Collective; the projector list must be identical on all ranks.
             */
            void
            postprocess();

//------------------------------------------------------------------------------

            /**
             * The blocks of this manager; owned here, the container is a view.
             */
            Cell< Block * > &
            blocks();

//------------------------------------------------------------------------------

            /**
             * The sidesets of this manager; owned here, the container is a view.
             */
            Cell< SideSet * > &
            sidesets();

//------------------------------------------------------------------------------
            /**
             * return the number of wetted nodes ( nodes on sidesets with a Neumann or Alpha BC )
             * @return
             */
             index_t
             number_of_wetted_nodes() const ;

//------------------------------------------------------------------------------

             void
             disconnect_dofs_from_mesh();

//------------------------------------------------------------------------------

            /**
             * Borrowed from this manager, which owns it.
             */
            dofmgr::EigenValues *
            eigen_values() ;

//------------------------------------------------------------------------------

            /**
             * One element by ID, through the element cache; borrowed.
             */
             Element *
             element( const id_t aID );

             bool
             element_exists( const id_t aID ) const ;

//------------------------------------------------------------------------------

            Cell< Dof * > &
            abstract_dofs();

//-----------------------------------------------------------------------------
        private:
//-----------------------------------------------------------------------------

            void
            reset();

//------------------------------------------------------------------------------

            void
            init_dofs( const bool aSeedFreeDofsOnly );

//------------------------------------------------------------------------------

            void
            init_work();

//------------------------------------------------------------------------------

            void
            init_matrices();

//-----------------------------------------------------------------------------

            void
            compute_rhs_vector();

//-----------------------------------------------------------------------------

            void
            compute_rhs_matrix();

//---------------------------------------------v--------------------------------

            void
            auto_set_materials();

//------------------------------------------------------------------------------

            void
            consolidate_dofs();

//------------------------------------------------------------------------------

            void
            consolidate_dofs( Element * aElement );

//-----------------------------------------------------------------------------

            void
            link_bearings_with_dofs();

//-----------------------------------------------------------------------------

            void
            create_element_map();

//-----------------------------------------------------------------------------
        };

//-----------------------------------------------------------------------------

        inline uint
        DofManager::sideset_integration_order() const
        {
            return mParams->sideset_integration_order() ;
        }

//------------------------------------------------------------------------------

        inline IntegrationScheme
        DofManager::integration_scheme() const
        {
            return mParams->integration_scheme() ;
        }

//------------------------------------------------------------------------------

        inline uint
        DofManager::block_integration_order() const
        {
            return mParams->block_integration_order() ;
        }


//------------------------------------------------------------------------------

        inline Dof *
        DofManager::dof( const id_t aID )
        {
            return mDofData->dof( aID );
        }

//------------------------------------------------------------------------------

        inline Cell< Dof * > &
        DofManager::dofs()
        {
            return mDofData->dofs() ;
        }

//------------------------------------------------------------------------------

        inline id_t
        DofManager::calculate_dof_id( const mesh::Node * aNode , const uint aDofType )  const
        {
            return mDofData->node_dof_id( aNode->id(), aDofType );
        }

//------------------------------------------------------------------------------

        inline id_t
        DofManager::calculate_dof_id( const mesh::Facet * aFacet , const uint aDofType )  const
        {
            return mDofData->lambda_dof_id( aFacet->id(), aDofType );
        }

//------------------------------------------------------------------------------

        inline id_t
        DofManager::calculate_dof_id( const mesh::Edge * aEdge , const uint aDofType ) const
        {
            return mDofData->edge_dof_id( aEdge->id(), aDofType );
        }

//------------------------------------------------------------------------------

        inline id_t
        DofManager::calculate_dof_id( const mesh::Face * aFace , const uint aDofType ) const
        {
            return mDofData->face_dof_id( aFace->id(), aDofType );
        }

//------------------------------------------------------------------------------

        inline Bearing *
        DofManager::bearing( const id_t aID )
        {
            return mBearingData->bearing( aID );
        }

//------------------------------------------------------------------------------

        inline SideSet *
        DofManager::sideset( const id_t aID )
        {
            return mSideSetData->sideset( aID );
        }

//------------------------------------------------------------------------------

        inline Block *
        DofManager::block( const id_t aID )
        {
            return mBlockData->block( aID );
        }

//------------------------------------------------------------------------------

        inline dofmgr::SolverData *
        DofManager::solver_data()
        {
            return mSolverData ;
        }

//------------------------------------------------------------------------------

        inline Solver *
        DofManager::solver()
        {
            return mSolverData->solver() ;
        }

//------------------------------------------------------------------------------

        inline SpMatrix *
        DofManager::system_matrix()
        {
            return mSolverData->system_matrix() ;
        }

//------------------------------------------------------------------------------

        inline SpMatrix *
        DofManager::dirichlet()
        {
            return mSolverData->dirichlet() ;
        }

 //------------------------------------------------------------------------------

        inline SpMatrix *
        DofManager::enforcement()
        {
            return mSolverData->enforcement() ;
        }

//------------------------------------------------------------------------------

        inline SpMatrix *
        DofManager::imposition()
        {
            return mSolverData->imposition() ;
        }

//-----------------------------------------------------------------------------

        inline SpMatrix *
        DofManager::full_mass()
        {
            return mSolverData->matrix( dofmgr::FullMass );
        }

//-----------------------------------------------------------------------------

        inline SpMatrix *
        DofManager::full_stiffness()
        {
            return mSolverData->matrix( dofmgr::FullStiffness );
        }

//------------------------------------------------------------------------------

        inline Vector< real >  &
        DofManager::rhs_vector()
        {
            return mSolverData->rhs_vector() ;
        }

//-----------------------------------------------------------------------------

        inline real
        DofManager::rhs_norm()
        {
            return mSolverData->rhs_norm() ;
        }

//-----------------------------------------------------------------------------

        inline bool
        DofManager::sideset_exists( const id_t & aID ) const
        {
            return mSideSetData->sideset_exists( aID );
        }

//-----------------------------------------------------------------------------

        inline bool
        DofManager::block_exists( const id_t & aID ) const
        {
            return mBlockData->block_exists( aID );
        }

//------------------------------------------------------------------------------

        inline bool
        DofManager::dof_exists( const id_t aID ) const
        {
            return mDofData->dof_exists( aID );
        }

//-----------------------------------------------------------------------------

        /**
         * expose the projector arrays
         */
        inline Cell< Postprocessor * > &
        DofManager::postprocessors()
        {
            return mPostprocessors ;
        }

//------------------------------------------------------------------------------

        inline Cell< Block * > &
        DofManager::blocks()
        {
            return mBlockData->blocks() ;
        }

//------------------------------------------------------------------------------

        inline  Cell< SideSet * > &
        DofManager::sidesets()
        {
            return mSideSetData->sidesets() ;
        }

//------------------------------------------------------------------------------

        inline index_t
        DofManager::number_of_wetted_nodes() const
        {
            return mSideSetData->number_of_wetted_nodes() ;
        }

//------------------------------------------------------------------------------

        inline dofmgr::EigenValues *
        DofManager::eigen_values()
        {
            return mEigenValues ;
        }

        inline Element *
        DofManager::element( const id_t aID )
        {
            return mElementMap( aID );
        }

        inline bool
        DofManager::element_exists( const id_t aID ) const
        {
            return mElementMap.key_exists( aID );
        }
        
//------------------------------------------------------------------------------

        inline Cell< Dof * > &
        DofManager::abstract_dofs()
        {
            return mDofData->abstract_dofs() ;
        }

//-----------------------------------------------------------------------------
    } /* end namespace fem */
} /* end namespace belfem */
#endif //BELFEM_CL_FEM_DOFMANAGER_HPP
