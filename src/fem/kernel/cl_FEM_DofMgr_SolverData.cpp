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
#include <iterator>
#include "commtools.hpp"
#include "cl_Logger.hpp"
#include "cl_FEM_DofMgr_SolverData.hpp"

#include "cl_FEM_DofMgr_DofData.hpp"
#include "cl_FEM_DofMgr_BlockData.hpp"
#include "cl_FEM_DofMgr_SideSetData.hpp"
#include "cl_Mesh.hpp"
#include "cl_FEM_Kernel.hpp"
#include "cl_FEM_DofManager.hpp"
#include "fn_max.hpp"
#include "fn_unique.hpp"
#include "fn_norm.hpp"
#include "fn_FEM_anderson_mixing.hpp"
#include "cl_Timer.hpp"

#include "fn_entity_type.hpp"
#include "fn_matrix_type.hpp"
#include "petsctools.hpp"

namespace belfem
{
    namespace fem
    {
        namespace dofmgr
        {
            string
            to_string( const MatrixType aType )
            {
                switch ( aType )
                {
                    case System : return "System" ;
                    case Jacobian : return "Jacobian" ;
                    case Dirichlet : return "Dirichlet" ;
                    case Enforcement : return "Enforcement" ;
                    case Imposition : return "Imposition" ;
                    case FullMass : return "FullMass" ;
                    case FullStiffness : return "FullStiffness" ;
                    default : return "unknown" ;
                }
            }

//------------------------------------------------------------------------------

            //! The norm is no substitute: squares can underflow, and Armadillo can return zero although an entry is NaN.
            static bool
            is_zero( const Vector< real > & aX )
            {
                for ( index_t k=0; k<aX.length(); ++k )
                {
                    if ( aX( k ) != 0.0 ) return false ;
                }
                return true ;
            }

//------------------------------------------------------------------------------

            SolverData::SolverData( DofManager * aParent, DofData * aDofData ,
                                    BlockData * aBlockData,
                                    SideSetData * aSideSetData ) :
                    mParent( aParent ),
                    mKernel( aParent->parent() ),
                    mDofData( aDofData ),
                    mBlockData( aBlockData ),
                    mSideSetData( aSideSetData ),
                    mCommRank( comm_rank() ),
                    mCommSize( comm_size() ),
                    mDOFs( aDofData->dofs() ),
                    mNumberOfFreeDofs( aDofData->number_of_free_dofs() ),
                    mNumberOfFixedDofs( aDofData->number_of_fixed_dofs() ),
                    mMyNumberOfFreeDofs( aDofData->my_number_of_free_dofs() ),
                    mMyNumberOfFixedDofs( aDofData->my_number_of_fixed_dofs() ),
                    mMyNumberOfHangingDofs( aDofData->my_number_of_hanging_dofs() )
            {

            }

//------------------------------------------------------------------------------

            SolverData::~SolverData()
            {
                this->reset() ;

                if( mSolver != nullptr )
                {
                    delete mSolver ;
                }

                // delete the Anderson history registers if they exist
                if ( mAndersonX != nullptr )
                {
                    delete mAndersonX ;
                    delete mAndersonR ;
                }
            }

//------------------------------------------------------------------------------

            void SolverData::reset()
            {

                if( mSystemMatrix != nullptr )
                {
                    delete mSystemMatrix ;
                    mSystemMatrix = nullptr ;
                }
                if( mEnforcementMatrix != nullptr )
                {
                    delete mEnforcementMatrix ;
                    mEnforcementMatrix = nullptr ;
                }
                if( mDirichletMatrix != nullptr )
                {
                    delete mDirichletMatrix ;
                    mDirichletMatrix = nullptr ;
                }
                if ( mImpositionMatrix != nullptr )
                {
                    delete mImpositionMatrix ;
                    mImpositionMatrix = nullptr ;
                }
                if ( mFullMassMatrix != nullptr )
                {
                    delete mFullMassMatrix ;
                    mFullMassMatrix = nullptr ;
                }
                if ( mFullStiffnessMatrix != nullptr )
                {
                    delete mFullStiffnessMatrix ;
                    mFullStiffnessMatrix = nullptr ;
                }
                if ( mJacobianMatrix != nullptr )
                {
                    delete mJacobianMatrix ;
                    mJacobianMatrix = nullptr ;
                }

                mSystemTable.clear() ;
                mJacobianTable.clear() ;
                mEnforcementTable.clear() ;
                mDirichletTable.clear() ;
                mImpositionTable.clear() ;

                mFullMatrixTable.clear() ;

                this->reset_convection() ;
            }

//------------------------------------------------------------------------------

            void
            SolverData::reset_convection()
            {
                mConvection.fill( 0.0 );
            }

//------------------------------------------------------------------------------

            void
            SolverData::extract_graph_from_mesh( Vector< id_t > & aGraphData )
            {
                // restore factory settings
                this->reset() ;

                // local element-to-dof adjacency
                Vector< id_t > tElementWiseData ;
                this->compute_element_dof_connectivity( tElementWiseData );

                // local dof-to-element adjacency
                Vector< id_t > tDofWiseData ;
                this->compute_dof_element_connectivity( tDofWiseData );

                if( mKernel->number_of_procs() > 1 )
                {
                    Cell< Vector< id_t > > tConnectivities( mKernel->number_of_procs(),
                                                            Vector< id_t >());
                    Vector< id_t > & tConnectivity = mKernel->is_master() ? tConnectivities( 0 ) : aGraphData;
                    this->compute_dof_dof_connectivity( tDofWiseData, tElementWiseData, tConnectivity );

                    comm_barrier();

                    if ( mKernel->is_master() )
                    {
                        collect( tConnectivities );

                        this->unite_dofs( tConnectivities, aGraphData );
                    }
                    else
                    {
                        send( aGraphData );
                    }
                }
                else
                {
                    this->compute_dof_dof_connectivity( tDofWiseData, tElementWiseData, aGraphData );
                }

                if ( mKernel->is_master() )
                {
                    this->link_circuit_dofs( aGraphData );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::link_circuit_dofs( Vector< id_t > & aGraphData )
            {
                // abstract dofs: first the currents, then the voltages
                index_t tCount = 0 ;
                for ( PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions() )
                {
                    if ( tBC->type() == BoundaryConditionType::Current
                      || tBC->type() == BoundaryConditionType::CircuitCurrent ) ++tCount ;
                }

                Map< id_t, index_t > tIsLinked ;
                Cell< id_t > tLinks ;
                for ( PhysicalBoundaryCondition * tBC : mKernel->boundary_conditions() )
                {
                    if ( tBC->type() == BoundaryConditionType::CircuitVoltage )
                    {
                        const id_t tID = mDofData->abstract_dofs()( tCount )->id() ;
                        tIsLinked[ tID ] = tLinks.size() ;
                        tLinks.push( tID );
                    }
                    if ( tBC->type() == BoundaryConditionType::Voltage
                      || tBC->type() == BoundaryConditionType::CircuitVoltage ) ++tCount ;
                }

                const index_t tNumLinks = tLinks.size() ;
                if ( tNumLinks == 0 )
                {
                    return ;
                }

                // populate_graph() removes the duplicates
                Vector< id_t > tGraphData( aGraphData.length() + tNumLinks * tNumLinks );
                const index_t tNumDofs = aGraphData( 0 );
                tGraphData( 0 ) = tNumDofs ;
                index_t tRead     = 1 ;
                index_t tWrite    = 1 ;
                index_t tNumFound = 0 ;
                for ( index_t k = 0 ; k < tNumDofs ; ++k )
                {
                    const id_t    tID     = aGraphData( tRead++ );
                    const index_t tDegree = aGraphData( tRead++ );
                    const bool    tLink   = tIsLinked.key_exists( tID );

                    tGraphData( tWrite++ ) = tID ;
                    tGraphData( tWrite++ ) = tDegree + ( tLink ? tNumLinks : 0 );
                    for ( index_t i = 0 ; i < tDegree ; ++i )
                    {
                        tGraphData( tWrite++ ) = aGraphData( tRead++ );
                    }
                    if ( tLink )
                    {
                        ++tNumFound ;
                        for ( const id_t tOther : tLinks )
                        {
                            tGraphData( tWrite++ ) = tOther ;
                        }
                    }
                }

                BELFEM_ERROR( tNumFound == tNumLinks,
                    "%lu of %lu circuit terminal currents are in the matrix graph",
                    ( long unsigned int ) tNumFound, ( long unsigned int ) tNumLinks );

                aGraphData = tGraphData ;
            }

//------------------------------------------------------------------------------

            void
            SolverData::use_jedi_force( const bool aFlag  )
            {
                mUseJediForce = aFlag ;
            }

//------------------------------------------------------------------------------

            void
            SolverData::use_full_force( const bool aFlag )
            {
                mUseFullForce = aFlag ;
            }

//------------------------------------------------------------------------------

            /**
             * The solver must be initialized. Degrees of freedom must be reordered by
             * reorder_dofs(), and aGraphData must contain complete connectivity.
             * @param aFreeDofs   Free degree-of-freedom vertices with reordered indices 0..n-1
             * @param aFixedDofs  Fixed degree-of-freedom vertices with reordered indices 0..m-1
             *
             * The matrix layout is rows by columns.
             *   Jacobian (J)       n × n  Free-free
             *   Dirichlet (D)      n × m  Free-fixed, negative sign in assembly
             *   Enforcement (E)    m × n  Fixed-free, for reaction forces, if mUseJediForce
             *   Imposition (I)     m × m  Fixed-fixed self-coupling, if mUseJediForce
             *   FullMass (M) and FullStiffness (K)  (n+m) × (n+m), if mUseFullForce
             *
             * The full matrices use combined indices for eigenvalue analysis. Free indices
             * are 0..n-1, and fixed indices are temporarily shifted to n..n+m-1.
             * The System graph must be populated last. The Jacobian shares the System
             * matrix's pointers and indices. A right-hand-side vector or matrix is allocated.
             */
            void
            SolverData::allocate_matrices(
                const Vector< id_t > & aGraphData ,
                Graph & aFreeDofs,
                Graph & aFixedDofs )
            {
                // full-force matrices are opt-in
                if ( mUseFullForce )
                {
                    this->populate_graph( aGraphData, MatrixType::FullMass, aFreeDofs, aFixedDofs );

                    // Temporarily shift fixed DOF indices to combined space
                    for ( graph::Vertex * tVertex : aFixedDofs )
                    {
                        Dof * tDof = reinterpret_cast< Dof * >( tVertex );
                        tDof->set_index( tDof->index() + mNumberOfFreeDofs );
                        tDof->set_my_index( tDof->my_index() + mMyNumberOfFreeDofs );
                    }

                    // Merge graphs into combined graph for full matrices
                    Graph tGraph( mMyNumberOfFreeDofs + mMyNumberOfFixedDofs, nullptr );

                    index_t tCount = 0 ;
                    for ( graph::Vertex * tVertex : aFreeDofs )
                    {
                        tGraph( tCount++ ) = tVertex;
                    }
                    for ( graph::Vertex * tVertex : aFixedDofs )
                    {
                        tGraph( tCount++ ) = tVertex;
                    }

                    index_t n = mNumberOfFreeDofs + mNumberOfFixedDofs ;

                    // Create full mass and stiffness matrices
                    mFullMassMatrix = new SpMatrix( tGraph, SpMatrixType::CSR,
                                                     n, n, false );

                    // matrix shares pointers and indices with full mass matrix
                    mFullStiffnessMatrix = new SpMatrix( mFullMassMatrix );

                    tGraph.clear();

                    // Shift fixed DOF indices back to SEPARATE mode
                    tCount = 0 ;
                    for ( graph::Vertex * tVertex : aFixedDofs )
                    {
                        Dof * tDof = reinterpret_cast< Dof * >( tVertex );
                        tDof->set_index( tDof->index() - mNumberOfFreeDofs );
                        tDof->set_my_index( tDof->my_index() - mMyNumberOfFreeDofs );
                    }
#ifdef DEBUG
                    // Verify all DOF indices are in valid ranges after shift-back
                    for ( graph::Vertex * tVertex : aFreeDofs )
                    {
                        Dof * tDof = reinterpret_cast< Dof * >( tVertex );
                        BELFEM_ASSERT( reinterpret_cast< Dof * >( tVertex )->my_index() < mMyNumberOfFreeDofs,
                            "Free DOF %lu has invalid my_index %lu (should be < %lu) after FullForce allocation on rank %u",
                            (long unsigned int)tDof->id(),
                            (long unsigned int)tDof->my_index(),
                            (long unsigned int)mMyNumberOfFreeDofs,
                            (unsigned int)mCommRank );
                    }

                    for ( graph::Vertex * tVertex : aFixedDofs )
                    {
                        Dof * tDof = reinterpret_cast< Dof * >( tVertex );
                        BELFEM_ASSERT( tDof->my_index() < mMyNumberOfFixedDofs,
                            "Fixed DOF %lu has invalid my_index %lu (should be < %lu) after shift-back on rank %u",
                            (long unsigned int)tDof->id(),
                            (long unsigned int)tDof->my_index(),
                            (long unsigned int)mMyNumberOfFixedDofs,
                            (unsigned int)mCommRank );
                    }

#endif
                }

                this->populate_graph( aGraphData, MatrixType::Dirichlet, aFreeDofs, aFixedDofs , false);

                mDirichletMatrix = new SpMatrix(
                    aFreeDofs,
                    SpMatrixType::CSR,
                    mNumberOfFreeDofs,
                    mNumberOfFixedDofs,
                    false);

                if ( mUseJediForce )
                {
                    this->populate_graph( aGraphData,
                        Enforcement,
                        aFreeDofs,
                        aFixedDofs );

                    mEnforcementMatrix = new SpMatrix(
                        aFixedDofs, SpMatrixType::CSR,
                          mNumberOfFixedDofs,
                          mNumberOfFreeDofs,
                          false );

                    this->populate_graph(
                        aGraphData,
                        MatrixType::Imposition,
                        aFreeDofs,
                        aFixedDofs );

                    mImpositionMatrix = new SpMatrix(
                        aFixedDofs,
                        SpMatrixType::CSR,
                       mNumberOfFixedDofs,
                       mNumberOfFixedDofs,
                       false );
                }

                // J-Matrix must be created last because the dof-dof connectivities remain
                this->populate_graph(
                    aGraphData,
                    System,
                    aFreeDofs,
                    aFixedDofs );

                BELFEM_ASSERT( mSolver != nullptr, "no solver created" );

                mSystemMatrix =  new SpMatrix(
                    aFreeDofs,
                    matrix_type( mSolver->type() ),
                    mNumberOfFreeDofs,
                    mNumberOfFreeDofs,
                    false );

                // jacobian matrix inherits pointers and indices from
                // the system matrix
                mJacobianMatrix =  new SpMatrix( mSystemMatrix );

                // - - - - - - - - - - - - - - - - - - - - - - - - - - -
                // - - - - - - - - - - - - - - - - - - - - - - - - - - -

                if( mParent->iwg()->num_rhs_cols() <= 1 )
                {
                    mRhsVector.set_size( mMyNumberOfFreeDofs, 0.0 );
                    if( mParent->iwg()->has_convection() )
                    {
                        mConvection.set_size( mMyNumberOfFreeDofs, 0.0 );
                    }
                }
                else
                {
                    mRhsMatrix.set_size( mMyNumberOfFreeDofs,
                                         mParent->iwg()->num_rhs_cols(), 0.0 );
                }
            }

 //------------------------------------------------------------------------------

            void
            SolverData::compute_memory()
            {
                const uint tNumSlots = 12 ;
                Vector< size_t > tMyMemory( tNumSlots, 0 );

                // slot 0: mesh
                tMyMemory( 0 ) = mParent->mesh()->memory();

                // slot 1: dof graph
                size_t tCount = 0 ;
                for ( Dof * tDof : mDOFs )
                {
                    tCount += tDof->memory();
                }
                tMyMemory( 1 ) = tCount ;

                // slot 2: dense vectors and matrices
                tCount  = mLhsVector.length()   * sizeof( real );
                tCount += mLhsMatrix.n_rows()   * mLhsMatrix.n_cols() * sizeof( real );
                tCount += mRhsVector.length()   * sizeof( real );
                tCount += mRhsMatrix.n_rows()   * mRhsMatrix.n_cols() * sizeof( real );
                tCount += mFieldValues.length() * sizeof( real );
                tCount += mConvection.length()  * sizeof( real );
                tCount += mVolumeLoads.length() * sizeof( real );
                tMyMemory( 2 ) = tCount ;

                // slot 3: assembly tables
                tCount = 0 ;
                for ( uint i = 0; i < mSystemTable.size(); ++i )
                    tCount += mSystemTable( i ).length() * sizeof( index_t );
                for ( uint i = 0; i < mJacobianTable.size(); ++i )
                    tCount += mJacobianTable( i ).length() * sizeof( index_t );
                for ( uint i = 0; i < mEnforcementTable.size(); ++i )
                    tCount += mEnforcementTable( i ).length() * sizeof( index_t );
                for ( uint i = 0; i < mDirichletTable.size(); ++i )
                    tCount += mDirichletTable( i ).length() * sizeof( index_t );
                for ( uint i = 0; i < mImpositionTable.size(); ++i )
                    tCount += mImpositionTable( i ).length() * sizeof( index_t );
                for ( uint i = 0; i < mFullMatrixTable.size(); ++i )
                    tCount += mFullMatrixTable( i ).length() * sizeof( index_t );
                tMyMemory( 3 ) = tCount ;

                // slot 4: reset buffers
                tCount  = mRhsVector0.length()         * sizeof( real );
                tCount += mRhsMatrix0.n_rows()         * mRhsMatrix0.n_cols() * sizeof( real );
                tCount += mJacobianValues0.length()    * sizeof( real );
                tCount += mDirichletValues0.length()   * sizeof( real );
                tCount += mEnforcementValues0.length() * sizeof( real );
                tCount += mImpositionValues0.length()  * sizeof( real );
                tMyMemory( 4 ) = tCount ;

                // slots 5-11: sparse matrices
                if ( mSystemMatrix != nullptr )
                {
                    tMyMemory( 5 ) = mSystemMatrix->memory();
                }
                if ( mJacobianMatrix != nullptr )
                {
                    tMyMemory( 6 ) = mJacobianMatrix->memory();
                }
                if ( mEnforcementMatrix != nullptr )
                {
                    tMyMemory( 7 ) = mEnforcementMatrix->memory();
                }
                if ( mDirichletMatrix != nullptr )
                {
                    tMyMemory( 8 ) = mDirichletMatrix->memory();
                }
                if ( mImpositionMatrix != nullptr )
                {
                    tMyMemory( 9 ) = mImpositionMatrix->memory();
                }
                if ( mFullMassMatrix != nullptr )
                {
                    tMyMemory( 10 ) = mFullMassMatrix->memory();
                }
                if ( mFullStiffnessMatrix != nullptr )
                {
                    tMyMemory( 11 ) = mFullStiffnessMatrix->memory();
                }
                comm_barrier();

                if ( mCommRank == 0 )
                {
                    Cell< Vector< size_t > > tAllMemory( mCommSize, {} );
                    collect( tAllMemory );

                    for ( proc_t p = 1; p < mCommSize; ++p )
                    {
                        tMyMemory += tAllMemory( p );
                    }

                    Cell< string > tType = { "Mesh           ",
                                             "Dof Graph      ",
                                             "Vectors        ",
                                             "Assembly Tables",
                                             "Reset Buffers  ",
                                             "System         ",
                                             "Jacobian       ",
                                             "Enforcement    ",
                                             "Dirichlet      ",
                                             "Imposition     ",
                                             "FullMass       ",
                                             "FullStiffness  "};

                    // name the dof fields so the report says WHICH system it
                    // belongs to — two kernels print this block back to back,
                    // and unlabeled counts from different runs have been
                    // compared as if they were the same quantity.
                    const Cell< string > & tDofFields = mParent->iwg()->dof_fields() ;
                    string tFieldList ;
                    for ( uint f = 0; f < tDofFields.size() && f < 4; ++f )
                    {
                        if ( f > 0 ) tFieldList += ", " ;
                        tFieldList += tDofFields( f );
                    }
                    if ( tDofFields.size() > 4 ) tFieldList += ", ..." ;

                    message( InfoLevel::Default, "\n    Number of Degrees of Freedom ( %s ): ",
                        tFieldList.c_str() );
                    message( InfoLevel::Default, "            * unknowns   (free)    : %lu",
                        ( long unsigned int ) mNumberOfFreeDofs );
                    message( InfoLevel::Default, "            * prescribed (fixed)   : %lu",
                        ( long unsigned int ) mNumberOfFixedDofs );
                    message( InfoLevel::Default, "            * condensed  (hanging) : %lu",
                        ( long unsigned int ) mDofData->number_of_hanging_dofs() );

                    for ( uint k = 0; k < tNumSlots; ++k )
                    {
                        if ( k == 0 )
                        {
                            message( InfoLevel::Default, "\n    General Memory Needs: " );
                        }
                        if ( k == 5 )
                        {
                            message( InfoLevel::Default, "\n    Matrix Memory Needs: " );
                        }
                        if ( tMyMemory( k ) == 0 ) continue;

                        string tUnit ;
                        long unsigned int tMem ;
                        if ( tMyMemory( k ) < 1048576 )
                        {
                            tMem = tMyMemory( k ) / 1024 ;
                            tUnit = "KiB" ;
                        }
                        else if ( tMyMemory( k ) < 1073741824 )
                        {
                            tMem = tMyMemory( k ) / 1048576 ;
                            tUnit = "MiB" ;
                        }
                        else
                        {
                            tMem = tMyMemory( k ) / 1073741824 ;
                            tUnit = "GiB" ;
                        }

                        message( InfoLevel::Default, "            * %s : %lu %s ", tType( k ).c_str(), tMem, tUnit.c_str() );
                    }
                    message( InfoLevel::Default, "\n" );
                }
                else
                {
                    send( tMyMemory );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::create_assembly_tables()
            {
                const uint tNumMatrices = 6 ;
                if ( mCommRank == 0 )
                {

                    comm_barrier() ;
                    Cell< Cell< Vector< int_t > > > tAllIndices( 2*tNumMatrices, {} ) ;

                    for ( uint k=0; k<2*tNumMatrices; ++k )
                    {
                        comm_barrier() ;
                        Cell< Vector< int_t > > & tTable = tAllIndices( k );
                        tTable.set_size( mCommSize, {} );

                        collect( tTable );
                    }

                    index_t tCount = 0 ;

                    for ( uint m=0; m<tNumMatrices; ++m )
                    {
                        SpMatrix * tMatrix = this->matrix( static_cast< MatrixType >( m ) );

                        // Always consume the rows/cols indices, even if matrix doesn't exist
                        Cell< Vector< int_t > > & tAllRows = tAllIndices( tCount++ );
                        Cell< Vector< int_t > > & tAllCols = tAllIndices( tCount++ );

                        if ( tMatrix == nullptr ) continue ;
                        tMatrix->set_indexing_base( SpMatrixIndexingBase::Cpp );

                        Cell< Vector< index_t > > & tTables = this->tables( static_cast< MatrixType >( m ) );
                        tTables.set_size( mCommSize, {} );

                        for ( proc_t p = 1; p < mCommSize; ++p )
                        {
                            Vector< index_t > & tTable = tTables( p );

                            Vector< int_t > & tRows = tAllRows( p );

                            Vector< int_t > & tCols = tAllCols( p );

                            index_t tNNZ = tRows.length();

                            tTable.set_size( tNNZ );

                            for ( index_t k = 0; k < tNNZ; ++k )
                            {
                                tTable( k ) = tMatrix->index( tRows( k ), tCols( k ) );
                            }
                        }
                    }
                }
                else
                {
                    for ( uint m=0; m<tNumMatrices; ++m )
                    {
                        SpMatrix * tMatrix = this->matrix( static_cast< MatrixType >( m ) );
                        if ( tMatrix != nullptr )
                        {
                            tMatrix->set_indexing_base( SpMatrixIndexingBase::Cpp );
                            tMatrix->create_coo_indices();
                        }
                    }
                    comm_barrier() ;
                    for ( uint m=0; m<tNumMatrices; ++m )
                    {
                        SpMatrix * tMatrix = this->matrix( static_cast< MatrixType >( m ) );

                        if ( tMatrix == nullptr )
                        {
                            int_t tZero = 0;

                            comm_barrier() ;
                            send( tZero );

                            comm_barrier() ;
                            send( tZero );
                        }
                        else
                        {
                            comm_barrier() ;
                            send( tMatrix->rows(), tMatrix->number_of_nonzeros(), 0 );
                            comm_barrier() ;
                            send( tMatrix->cols(), tMatrix->number_of_nonzeros(), 0 );
                        }
                    }
                    for ( uint m=0; m<tNumMatrices; ++m )
                    {
                        SpMatrix * tMatrix = this->matrix( static_cast< MatrixType >( m ) );
                        if ( tMatrix != nullptr )
                        {
                            tMatrix->free_coo_indices();
                        }
                    }
                }
            }

//------------------------------------------------------------------------------

            /**
             * Populates each row DOF's vertex container with column DOF vertices
             * for SpMatrix construction. Each DOF's my_index must be its position
             * in its respective graph. The combined space offsets fixed indices
             * by the free count, including for full matrices.
             *
             * Matrix types (rows × columns)
             *   Jacobian (J)       free × free
             *   Dirichlet (D)      free × fixed, stored with a negative sign
             *   Enforcement (E)    fixed × free, for reaction forces
             *   Imposition (I)     fixed × fixed, for prescribed DOF self-coupling
             *   FullMass (M)       all × all, for eigenvalue analysis
             *   FullStiffness (K)  all × all, for eigenvalue analysis
             *
             * @param aData        complete connectivity from extract_graph_from_mesh(),
             *                     [num_dofs, (dof_id, num_connected, connected_dof_ids...)...]
             * @param aFreeDofs    reordered free DOF vertices (indices 0..n-1)
             * @param aFixedDofs   reordered fixed DOF vertices (indices 0..m-1)
             * @param aLinkToSelf  diagonal connections for matrix allocation (true);
             *                     self-links excluded for METIS/SCOTCH reordering (false)
             */
            void
            SolverData::populate_graph( const Vector< id_t > & aData,
                                        const MatrixType aMatrixType,
                                        Graph                & aFreeDofs,
                                        Graph                & aFixedDofs,
                                        const bool aLinkToSelf )
            {

                bool tRowIsFixed = ( aMatrixType == Enforcement || aMatrixType == Imposition );
                bool tColIsFixed = ( aMatrixType == Dirichlet || aMatrixType == Imposition );

                bool tUseFullMatrix =  aMatrixType == FullMass || aMatrixType == FullStiffness ;

                index_t tPivot = 0 ;

                index_t tMyNumberOfFreeDofs = aFreeDofs.size() ;

                index_t tNumberOfDofs = aData( tPivot++ );

                index_t tNumDofsPerDof ;

                DynamicBitset tBitset( aFreeDofs.size() + aFixedDofs.size() );
                Cell< index_t > tIndices ;

                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    Dof * tA = mDofData->dof( aData( tPivot++ ) );
                    tA->reset_vertex_container();
                    tNumDofsPerDof = aData( tPivot++ );

                    BELFEM_ASSERT( ! tA->is_hanging(), "dofs should not be hanging in graph creation" );

                    if ( tA->is_fixed() == tRowIsFixed || tUseFullMatrix )
                    {
                        tBitset.reset();

                        for( index_t i=0; i<tNumDofsPerDof; ++i )
                        {
                            Dof * tB = mDofData->dof( aData( tPivot++ ) );

                            index_t tOff = tB->is_fixed() ? tMyNumberOfFreeDofs : 0 ;

                            if ( tB->is_fixed() == tColIsFixed || tUseFullMatrix )
                            {
                                tBitset.set( tB->my_index() + tOff );
                            }
                        }

                        // for metis or scotch, a dof must not link to itself!
                        index_t tOff = tA->is_fixed() ? tMyNumberOfFreeDofs : 0 ;
                        if ( ! aLinkToSelf ) tBitset.reset( tA->my_index() + tOff );

                        tBitset.where( tIndices );

                        tA->reset_vertex_container() ;
                        tA->init_vertex_container( tIndices.size() );

                        for ( index_t i : tIndices )
                        {
                            if ( i < tMyNumberOfFreeDofs )
                            {
                                tA->insert_vertex(aFreeDofs(i));
                            }
                            else
                            {
                                tA->insert_vertex(aFixedDofs(i-tMyNumberOfFreeDofs));
                            }
                        }

                        BELFEM_ASSERT( tA->number_of_vertices() == tIndices.size(),
                            "Expected %lu vertices but got %u (MatrixType=%d)",
                            (long unsigned int)tIndices.size(), tA->number_of_vertices(), (int)aMatrixType );
                    }
                    else
                    {
                        tPivot += tNumDofsPerDof ;
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::collect_fields( Cell< mesh::Field * > & aFields )
            {
                IWG * tIWG = mParent->iwg() ;
                BELFEM_ERROR( tIWG != nullptr, "no equation was set" );

                const Cell< string > & tFieldLabels = tIWG->all_fields() ;

                uint tNumFields = tFieldLabels.size() ;

                // count fields ( need to account for multiplicities )
                uint tCount = 0 ;
                for ( uint f = 0; f < tNumFields; ++f )
                {
                    switch ( mParent->mesh()->field( tFieldLabels( f ))->entity_type())
                    {
                        case ( EntityType::EDGE ) :
                        {
                            tCount += tIWG->edge_multiplicity();
                            break;
                        }
                        case ( EntityType::FACE ) :
                        {
                            tCount += tIWG->face_multiplicity();
                            break;
                        }
                        case ( EntityType::FACET ) :
                        {
                            tCount += tIWG->lambda_multiplicity();
                            break;
                        }
                        default :
                        {
                            tCount += 1;
                            break;
                        }
                    }
                }

                aFields.set_size( tCount, nullptr );

                tCount = 0 ;

                for ( uint f = 0; f < tNumFields; ++f )
                {
                    mesh::Field * tField = mParent->mesh()->field( tFieldLabels( f ));

                    uint tMultiplicity;

                    switch ( tField->entity_type())
                    {
                        case ( EntityType::EDGE ) :
                        {
                            tMultiplicity = tIWG->edge_multiplicity();
                            break;
                        }
                        case ( EntityType::FACE ) :
                        {
                            tMultiplicity = tIWG->face_multiplicity();
                            break;
                        }
                        case ( EntityType::FACET ) :
                        {
                            tMultiplicity = tIWG->lambda_multiplicity();
                            break;
                        }
                        default :
                        {
                            tMultiplicity = 1;
                            break;
                        }
                    }

                    for( uint i=0; i<tMultiplicity; ++i )
                    {
                        aFields( tCount++ ) = tField ;
                    }

                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::compute_element_dof_connectivity( Vector< id_t > & aData )
            {
                // payload layout: the number of elements, then per element
                // its id, its number of dofs and the dof indices

                index_t tElemCount = 0 ;

                index_t tCount = 1 ;

                for( Block * tBlock : mBlockData->blocks() )
                {
                    tElemCount += tBlock->number_of_elements();

                    for( Element * tElement : tBlock->elements() )
                    {
                        tCount += tElement->number_of_dofs() + 2 ;
                    }
                }

                for( id_t tID : mParent->iwg()->selected_sidesets() )
                {
                    SideSet * tSideSet = mSideSetData->sideset( tID );

                    if( ! tSideSet->is_active() )
                    {
                        continue ;
                    }

                    tElemCount += tSideSet->number_of_elements();
                    for( Element * tElement : tSideSet->elements() )
                    {
                        tCount += tElement->number_of_dofs() + 2 ;
                    }
                }

                aData.set_size( tCount );

                tCount = 0 ;

                aData( tCount++ ) = tElemCount ;

                for( Block * tBlock : mBlockData->blocks() )
                {
#ifdef DEBUG
                    uint tNumDofsPerElement
                            = mParent->iwg()->number_of_dofs_per_element( tBlock );
#endif
                    for ( Element * tElement: tBlock->elements())
                    {
                        aData( tCount++ ) = tElement->id();
                        aData( tCount++ ) = tElement->number_of_dofs() ;
#ifdef DEBUG
                        BELFEM_ASSERT( tElement->number_of_local_dofs() == tNumDofsPerElement ,
                                      "number of local dofs do not match for element %lu on block %lu  is %lu but expect %lu",
                                      ( long unsigned int ) tElement->id(),
                                      ( long unsigned int ) tBlock->id(),
                                      ( long unsigned int ) tElement->number_of_local_dofs(),
                                      ( long unsigned int ) tNumDofsPerElement );
#endif
                        for ( uint d=0; d<tElement->number_of_dofs(); ++d )
                        {
                            aData( tCount++ ) = tElement->dof( d )->id() ;
                        }
                    }
                }

                for( id_t tID : mParent->iwg()->selected_sidesets() )
                {
                    SideSet * tSideSet = mSideSetData->sideset( tID );

                    if( ! tSideSet->is_active() )
                    {
                        continue ;
                    }
#ifdef DEBUG
                    uint tNumDofsPerElement
                            = mParent->iwg()->number_of_dofs_per_element( tSideSet );
#endif
                    for ( Element * tElement: tSideSet->elements() )
                    {

                        aData( tCount++ ) = tElement->id();
                        aData( tCount++ ) = tElement->number_of_dofs();
#ifdef DEBUG
                        BELFEM_ASSERT( tElement->number_of_local_dofs() == tNumDofsPerElement,
                                      "number of dofs do not match for element %lu ( master: %lu ) on sideset %lu  is %u but expect %u",
                                      ( long unsigned int ) tElement->id(),
                                      ( long unsigned int ) tElement->master()->id(),
                                      ( long unsigned int ) tSideSet->id(),
                                      ( unsigned int ) tElement->number_of_dofs(),
                                      ( unsigned int ) tNumDofsPerElement );
#endif
                        for ( uint d=0; d<tElement->number_of_dofs(); ++d )
                        {
                            aData( tCount++ ) = tElement->dof( d )->id();
                        }
                    }
                }

                BELFEM_ASSERT( tCount == aData.length(), "something went wrong");

            }

//------------------------------------------------------------------------------

            void
            SolverData::compute_dof_element_connectivity( Vector< id_t > & aData )
            {
                index_t tNumberOfDofs = mDOFs.size() ;

                Vector< id_t > tWork( tNumberOfDofs, 0 );

                index_t tCount = 0 ;

                for( Dof * tDof : mDOFs )
                {
                    tDof->set_my_index( tCount++ );
                }

                // payload layout: the number of dofs, then per dof its
                // index, its number of elements and the element ids
                tCount = mDOFs.size() + 1 ;

                for( Block * tBlock : mBlockData->blocks() )
                {
                    for( Element * tElement : tBlock->elements() )
                    {
                        tCount += tElement->number_of_dofs() ;

                        for( uint d=0; d<tElement->number_of_dofs(); ++d )
                        {
                            BELFEM_ASSERT( ! tElement->dof( d )->is_hanging(), "Element %lu on block %lu has a hanging dof that is denoted as real dof: %lu (%s %lu)" ,
                                ( long unsigned int ) tElement->id(),
                                ( long unsigned int ) tElement->element()->block_id(),
                                ( long unsigned int ) tElement->dof( d )->id(),
                                to_string( tElement->dof( d )->entity_type() ).c_str(),
                                ( long unsigned int ) tElement->dof( d )->mesh_basis()->id() );

                            ++tWork( tElement->dof( d )->my_index() ) ;
                        }
                    }
                }

                for( id_t tID : mParent->iwg()->selected_sidesets() )
                {
                    SideSet * tSideSet = mSideSetData->sideset( tID );

                    if( ! tSideSet->is_active() )
                    {
                        continue ;
                    }

                    for( Element * tElement : tSideSet->elements() )
                    {
                        tCount += tElement->number_of_dofs() ;

                        for( uint d=0; d<tElement->number_of_dofs(); ++d )
                        {
                            ++tWork( tElement->dof( d )->my_index() ) ;
                        }
                    }
                }

                aData.set_size( tCount );
                tCount = 0;
                aData( tCount++ ) = tNumberOfDofs ;

                id_t tSwap ;

                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    // tWork(k) contains number of elements
                    aData( tCount++ ) = tWork( k );

                    tSwap = tWork( k );

                    tWork( k ) = tCount ;

                    tCount += tSwap ;
                }

                tCount = 0 ;
                aData( tCount++ ) = mDOFs.size();

                for( Block * tBlock : mBlockData->blocks() )
                {
                    for( Element * tElement : tBlock->elements() )
                    {
                        for( uint d=0; d<tElement->number_of_dofs(); ++d )
                        {
                            aData( tWork( tElement->dof( d )->my_index() )++ ) = tElement->id() ;
                        }
                    }
                }

                for( id_t tID : mParent->iwg()->selected_sidesets() )
                {
                    SideSet * tSideSet = mSideSetData->sideset( tID );

                    if( ! tSideSet->is_active() )
                    {
                        continue ;
                    }

                    for( Element * tElement : tSideSet->elements() )
                    {
                        tCount += tElement->number_of_dofs() ;

                        for( uint d=0; d<tElement->number_of_dofs(); ++d )
                        {
                            aData( tWork( tElement->dof( d )->my_index() )++ )
                                    = tElement->id() ;
                        }
                    }
                }

            }

//------------------------------------------------------------------------------

            void
            SolverData::compute_dof_dof_connectivity(
                    const Vector< id_t > & aDofWiseData,
                    const Vector< id_t > & aElementWiseData,
                    Vector< id_t > & aConnectivity )
            {

                index_t tPivot = 0 ;

                // create a temporary map that keeps track of the element offsets
                Map< id_t, index_t > tOffsets ;

                index_t tNumElems = aElementWiseData( tPivot++ );
                index_t tNumDofs ;

                id_t tElementID ;

                for( index_t e=0; e<tNumElems; ++e )
                {
                    tElementID = aElementWiseData( tPivot++ );

                    tOffsets[ tElementID ] = tPivot ;

                    tNumDofs = aElementWiseData( tPivot++ );

                    tPivot += tNumDofs ;
                }

                tPivot = 0 ;
                index_t tOffset = 0 ;

                index_t tNumberOfDofs = aDofWiseData( tPivot++ );

                Vector< index_t > tCount( tNumberOfDofs, 0 );

                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    tNumElems = aDofWiseData( tPivot++ );

                    for( index_t e=0; e<tNumElems; ++e )
                    {
                        tElementID = aDofWiseData( tPivot++ );

                        tOffset = tOffsets( tElementID );

                        tCount( k ) += aElementWiseData( tOffset++ );
                    }
                }

                Cell< Vector< id_t > > tAllIDs( tNumberOfDofs,
                                                Vector< id_t >() );
                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    tAllIDs( k ).set_size( tCount( k ) );
                }

                tPivot = 1 ;

                index_t j ;

                index_t tMemCount = 1 ;

                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    tNumElems = aDofWiseData( tPivot++ );

                    Vector< index_t > & tIDs = tAllIDs( k );

                    if( tIDs.length() > 0 )
                    {
                        j = 0;

                        for ( index_t e = 0; e < tNumElems; ++e )
                        {
                            tElementID = aDofWiseData( tPivot++ );

                            tOffset = tOffsets( tElementID );

                            tNumDofs = aElementWiseData( tOffset++ );

                            for ( index_t i = 0; i < tNumDofs; ++i )
                            {
                                tIDs( j++ ) = aElementWiseData( tOffset++ );
                            }
                        }
                        BELFEM_ASSERT( j == tCount( k ),"memory error" );

                        unique( tIDs );
                    }
                    tMemCount += 2 + tIDs.length();
                }

                aConnectivity.set_size( tMemCount );
                tPivot = 0 ;
                aConnectivity( tPivot++ ) = tNumberOfDofs ;

                for( index_t k=0; k<tNumberOfDofs; ++k )
                {

                    Vector< id_t > & tIDs = tAllIDs( k );

                    aConnectivity( tPivot++ ) = mDOFs( k )->id() ;

                    tNumDofs = tIDs.length() ;

                    aConnectivity( tPivot++ ) = tIDs.length() ;

                    for( index_t i=0; i<tNumDofs; ++i )
                    {
                        aConnectivity( tPivot++ ) = tIDs( i );
                    }
                }

                BELFEM_ASSERT( tPivot == aConnectivity.length(), "memory error");
            }

//------------------------------------------------------------------------------

            void
            SolverData::unite_dofs(
                    const Cell< Vector<id_t > > & aConnectivities,
                    Vector< id_t > & aConnectivity )
            {
                index_t tNumberOfDofs = mDOFs.size() ;

                // maximum number of dofs, may include multiple entries
                Vector< index_t > tCount( mDOFs.size(), 0 ) ;

                const uint tNumProcs = aConnectivities.size() ;

                index_t tPivot  ;
                index_t tNumDofs = 0 ;

                for ( Dof * tDof : mDOFs )
                {
                    tDof->set_my_index( tNumDofs++ );
                }

                for( uint p=0; p<tNumProcs; ++p )
                {
                    const Vector< id_t > & tData = aConnectivities( p );

                    tPivot = 0 ;

                    index_t tNumberOfDofsPerProc = tData( tPivot++ );
                    for( index_t k=0; k<tNumberOfDofsPerProc; ++k )
                    {
                        Dof * tDof = mDofData->dof( tData( tPivot++ ) );

                        tNumDofs = tData( tPivot++ );

                        tCount( tDof->my_index() ) += tNumDofs ;

                        tPivot += tNumDofs;
                    }
                }

                Cell< Vector< id_t > > tAllIDs( tNumberOfDofs,
                                                Vector< id_t >() );
                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    tAllIDs( k ).set_size( tCount( k ) );
                }
                tCount.fill( 0 );

                for( uint p=0; p<tNumProcs; ++p )
                {
                    const Vector< id_t > & tData = aConnectivities( p );

                    tPivot = 0 ;

                    index_t tNumberOfDofsPerProc = tData( tPivot++ );

                    for( index_t k=0; k<tNumberOfDofsPerProc; ++k )
                    {
                        index_t tIndex = mDofData->dof( tData( tPivot++ ))->my_index() ;

                        Vector< id_t > & tIDs = tAllIDs( tIndex );

                        tNumDofs = tData( tPivot++ );

                        for( index_t i=0; i<tNumDofs; ++i )
                        {
                            tIDs( tCount( tIndex )++ ) = tData( tPivot++ );
                        }

                    }
                }

                tPivot = 2 * tNumberOfDofs + 1 ;

                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    unique( tAllIDs( k ) );
                    tPivot += tAllIDs( k ).length() ;
                }

                aConnectivity.set_size( tPivot );
                tPivot = 0 ;

                aConnectivity( tPivot++ ) = tNumberOfDofs ;

                for( index_t k=0; k<tNumberOfDofs; ++k )
                {
                    Vector< id_t > & tIDs = tAllIDs( k );

                    aConnectivity( tPivot++ ) = mDOFs( k )->id();
                    tNumDofs = tIDs.length() ;

                    aConnectivity( tPivot++ ) = tNumDofs ;

                    for( index_t i=0; i<tNumDofs; ++i )
                    {
                        aConnectivity( tPivot++ ) = tIDs( i );
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::reset_matrices( const bool aFullForce )
            {
                BELFEM_ASSERT( mSystemMatrix != nullptr,
                              "Jacobian Matrix was not initialized");

                if ( aFullForce )
                {
                    if ( mFullMassMatrix != nullptr )
                    {
                        mFullMassMatrix->fill( 0.0 );
                    }
                    if ( mFullStiffnessMatrix != nullptr )
                    {
                        mFullStiffnessMatrix->fill( 0.0 );
                    }
                    return;
                }

                if( mUseResetValues && mParent->parent()->is_master() )
                {
                    std::copy( mSystemValues0.data(),
                               mSystemValues0.data()+mSystemMatrix->number_of_nonzeros(),
                               mSystemMatrix->data() );

                    std::copy( mJacobianValues0.data(),
                               mJacobianValues0.data()+mJacobianMatrix->number_of_nonzeros(),
                               mJacobianMatrix->data() );

                    if ( mEnforcementMatrix != nullptr )
                    {
                        std::copy( mEnforcementValues0.data(),
                                   mEnforcementValues0.data()+mEnforcementMatrix->number_of_nonzeros(),
                                   mEnforcementMatrix->data() );
                    }
                    if( mDirichletMatrix != nullptr )
                    {
                        std::copy( mDirichletValues0.data(),
                                   mDirichletValues0.data()+mDirichletMatrix->number_of_nonzeros(),
                                   mDirichletMatrix->data() );
                    }
                    if ( mImpositionMatrix != nullptr )
                    {
                        std::copy( mImpositionValues0.data(),
                                   mImpositionValues0.data()+mImpositionMatrix->number_of_nonzeros(),
                                   mImpositionMatrix->data() );
                    }
                }
                else
                {
                    mSystemMatrix->fill( 0.0 );
                    mJacobianMatrix->fill( 0.0 );

                    if ( mEnforcementMatrix != nullptr )
                    {
                        mEnforcementMatrix->fill( 0.0 );
                    }
                    if ( mDirichletMatrix != nullptr )
                    {
                        mDirichletMatrix->fill( 0.0 );
                    }

                    if ( mImpositionMatrix != nullptr )
                    {
                        mImpositionMatrix->fill( 0.0 );
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::reset_rhs_vector()
            {
                if( mUseResetValues && mParent->parent()->is_master() &&
                    mRhsVector0.length() > 0 )
                {
                    mRhsVector = mRhsVector0 ;
                }
                else
                {
                    mRhsVector.fill( 0.0 );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::reset_rhs_matrix()
            {
                if( mUseResetValues && mParent->parent()->is_master() &&
                    mRhsMatrix0.n_cols() * mRhsMatrix0.n_rows() > 0 )
                {
                    mRhsMatrix = mRhsMatrix0 ;
                }
                else
                {
                    mRhsMatrix.fill( 0.0 );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::assemble_jacobian(
                    Element * aElement,
                    const Matrix< real > & aJacobian )
            {
                SpMatrix & A       =  *mSystemMatrix;
                SpMatrix & D       =  *mDirichletMatrix;
                SpMatrix & J       =  *mJacobianMatrix;

                uint tN = aElement->number_of_dofs() ;

                // cache dof indices
                Cell< index_t > & idx = mWorkDofIndices ;
                idx.clear();
                for ( uint i = 0; i < tN; ++i )
                {
                    idx.push( aElement->dof( i )->index() );
                }

#if !defined( NDEBUG ) || defined( DEBUG )
                for ( uint i = 0; i < tN; ++i )
                {
                    for ( uint j = 0; j < tN; ++j )
                    {
                        BELFEM_ASSERT( ! std::isnan( aJacobian( i, j ) ),
                            "Detected NaN for Element %lu", ( long unsigned int ) aElement->id() );
                    }
                }
#endif

                for ( uint i = 0; i < tN; ++i )
                {
                    Dof * tRow = aElement->dof( i );
                    if ( !tRow->is_fixed() )
                    {
                        for ( uint j = 0; j < tN; ++j )
                        {
                            Dof * tCol = aElement->dof( j );

                            if ( tCol->is_fixed() )
                            {
                                D( idx( i ), idx( j ) ) -= aJacobian( i, j );
                            }
                            else
                            {
                                // A and J are built with the same sparsity.
                                // hence we only need to compute the position once
                                // and use the raw pointer for accessing
                                // This is equivalent to A( idx( i ), idx( j ) ) += aJacobian( i, j ).
                                index_t tPos = A.index( idx( i ), idx( j  ) );

                                BELFEM_ASSERT( tPos < ( index_t ) A.number_of_nonzeros(),
                                    "entry ( %lu, %lu ) not in sparsity pattern",
                                    ( long unsigned int ) idx( i ),
                                    ( long unsigned int ) idx( j ) );

                                A.data()[ tPos ] += aJacobian( i, j );
                                J.data()[ tPos ] += aJacobian( i, j );

                            }
                        }
                    }
                    else if ( mUseJediForce )
                    {
                        BELFEM_ASSERT( mEnforcementMatrix != nullptr && mImpositionMatrix != nullptr,
                            "E and I are allocated only when use_jedi_force( true ) precedes initialize()" );

                        SpMatrix & E = *mEnforcementMatrix;
                        SpMatrix & I = *mImpositionMatrix;

                        for ( uint j = 0; j < tN; ++j )
                        {
                            Dof * tCol = aElement->dof( j );

                            if ( tCol->is_fixed() )
                            {
                                I( idx( i ), idx( j ) ) += aJacobian( i, j );
                            }
                            else
                            {
                                E( idx( i ), idx( j ) ) += aJacobian( i, j );
                            }
                        }
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::assemble_newton(
                    Element * aElement,
                    const Matrix< real > & adJdx)
            {

                //Add the derivative term to the jacobian
                SpMatrix & J       =  *mJacobianMatrix;

                uint tN = aElement->number_of_dofs() ;

                // cache dof indices
                Cell< index_t > & idx = mWorkDofIndices ;
                idx.clear();
                for ( uint i = 0; i < tN; ++i )
                {
                    idx.push( aElement->dof( i )->index() );
                }

                if ( adJdx.n_cols() > 0 )
                {
                    for ( uint i = 0; i < tN; ++i )
                    {
                        Dof * tRow = aElement->dof( i );
                        if ( !tRow->is_fixed() )
                        {
                            for ( uint j = 0; j < tN; ++j )
                            {
                                Dof * tCol = aElement->dof( j );
                                if ( !tCol->is_fixed() )
                                {
                                    J( idx( i ), idx( j ) ) += adJdx( i, j ) ;
                                }
                            }
                        }
                    }
                }

            }

//------------------------------------------------------------------------------

            void
            SolverData::assemble_full_matrices( Element * aElement,
                   const Matrix< real > & aMass,
                   const Matrix< real > & aStiffness )
            {

                real * M = mFullMassMatrix->data();
                real * K = mFullStiffnessMatrix->data();

                uint tN = aElement->number_of_dofs() ;

                // cache dof indices
                Cell< index_t > & idx = mWorkDofIndices ;
                idx.clear();
                for ( uint i = 0; i < tN; ++i )
                {
                    idx.push( aElement->dof( i )->index() );
                }

                index_t k ;
#ifdef DEBUG
                index_t nnz = mFullMassMatrix->number_of_nonzeros() ;
#endif
                for ( uint i = 0; i < tN; ++i )
                {
                    for ( uint j = 0; j < tN; ++j )
                    {
                        // we compute the index once and use it for both matrices
                        k = mFullMassMatrix->index( idx( i ), idx( j ) );
#ifdef DEBUG
                        BELFEM_ASSERT( k < nnz, "memory error" );
#endif
                        M[ k ] += aMass( i, j );
                        K[ k ] += aStiffness( i, j );
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::assemble_rhs( Element * aElement,
                                     const Vector< real > & aRHS )
            {
                uint tN = aElement->number_of_dofs() ;

                for ( uint i = 0; i < tN; ++i )
                {
                    Dof * tRow = aElement->dof( i );
                    if ( !tRow->is_fixed() )
                    {
                        mRhsVector( tRow->my_index() ) += aRHS( i );
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::assemble_volume_loads( Element * aElement,
                                               const Vector< real > & aRHS )
            {

                uint tN = aElement->number_of_dofs() ;

                for ( uint i = 0; i < tN; ++i )
                {
                    Dof * tRow = aElement->dof( i );
                    if ( !tRow->is_fixed() )
                    {
                        mVolumeLoads( tRow->my_index() ) += aRHS( i );
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::asseble_surface_loads( Element * aElement,
                                               const Vector< real > & aRHS )
            {

                uint tN = aElement->number_of_dofs() ;

                for ( uint i = 0; i < tN; ++i )
                {
                    Dof * tRow = aElement->dof( i );
                    if ( !tRow->is_fixed() )
                    {
                        mConvection( tRow->my_index() ) += aRHS( i );
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::assemble_rhs(
                    Element * aElement,
                    const Matrix< real > & aRHS )
            {
                uint tN = aElement->number_of_dofs() ;
                uint tM = aRHS.n_cols() ;

                for ( uint i = 0; i < tN; ++i )
                {
                    Dof * tRow = aElement->dof( i );
                    if ( !tRow->is_fixed() )
                    {
                        for( uint j=0; j<tM; ++j )
                        {
                            mRhsMatrix( tRow->my_index(), j ) += aRHS( i, j );
                        }
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::collect_matrices( const bool aFullForce )
            {
                // where the historical stray message struck -- catch a leftover
                // BEFORE the innocent size collect below consumes it, and
                // name this boundary instead of an MPI_ERR_TRUNCATE
                comm_drain_check( "SolverData::collect_matrices" );

                comm_barrier() ;

                uint a = aFullForce ? 5 : 0 ;
                uint b = aFullForce ? 7 : 5 ;

                if ( mCommRank == 0 )
                {
                    Cell< Vector< real > > tAllData( mCommSize, {} );

                    for ( uint m=a; m<b; ++m )
                    {
                        MatrixType tType = static_cast< MatrixType >( m );
                        SpMatrix * tMatrix = this->matrix( tType );

                        tAllData.clear() ;
                        tAllData.set_size( mCommSize, {} );
                        comm_barrier() ;
                        collect( tAllData );
                        if ( tMatrix == nullptr ) continue ;
                        const Cell< Vector< index_t > > & tTables = this->tables( tType );

                        for ( proc_t p=1; p<mCommSize; ++p )
                        {
                            Vector< real > & tData = tAllData( p );

                            const Vector< index_t > & tTable = tTables( p );

                            index_t tNNZ = tData.length() ;
                            BELFEM_ASSERT( tTable.length() == tData.length(),
                                   "%s Matrix from proc %u has wrong number of nonzeros ( is %lu, expect %lu )",
                                   to_string( tType ).c_str(),
                                   ( unsigned int ) p,
                                   ( unsigned int ) tData.length(),
                                   ( unsigned int ) tTable.length() );

                            for ( index_t k=0; k<tNNZ; ++k )
                            {
                                tMatrix->data( tTable( k ) ) += tData( k );
                            }
                        }

                    }
                }
                else for ( uint m=a; m<b; ++m )
                {
                    SpMatrix * tMatrix = this->matrix( static_cast< MatrixType >( m ) );
                    comm_barrier() ;
                    if ( tMatrix == nullptr )
                    {
                        int_t tZero = 0 ;
                        send( tZero );
                    }
                    else
                    {
                        send( tMatrix->data(), tMatrix->number_of_nonzeros(), 0 );
                    }

                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::collect_rhs_vector()
            {
                this->collect_vector( mRhsVector );
            }

//------------------------------------------------------------------------------

            void
            SolverData::collect_vector( Vector< real > & aVector )
            {
                comm_barrier() ;

                if ( mCommRank == 0 )
                {
                    Cell< Vector< real > > tAllVectors;
                    collect( tAllVectors );

                    for ( proc_t p = 1; p < mCommSize; ++p )
                    {
                        const Vector< index_t > & tDOFs = mDofData->dof_indices( p );

                        Vector< real > & tVector = tAllVectors( p );

                        // sometimes, the vector may be of zero length
                        // eg, if a proc does not have a wetted surface
                        if ( tVector.length() > 0 )
                        {
                            index_t tNumDOFs = tDOFs.length();

                            index_t tCount = 0 ;

                            for ( index_t i = 0; i < tNumDOFs; ++i )
                            {
                                Dof * tDOF = mDOFs( tDOFs( i ) );

                                if ( !tDOF->is_fixed() )
                                {
                                    aVector( tDOF->index() ) += tVector( tCount++ );
                                }
                            }
                        }
                    }
                }
                else
                {
                    send( aVector );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::collect_rhs_matrix()
            {
                uint tNumCols = mParent->iwg()->num_rhs_cols();

                if ( mCommRank == 0 )
                {
                    Cell< Matrix< real > > tAllRHS;
                    collect( tAllRHS );

                    for ( proc_t p = 1; p < mCommSize; ++p )
                    {
                        const Vector< index_t > & tDOFs = mDofData->dof_indices( p );

                        Matrix< real > & tRHS = tAllRHS( p );

                        index_t tNumDOFs = tDOFs.length();

                        for ( index_t j = 0; j < tNumCols; ++j )
                        {
                            for ( index_t i = 0; i < tNumDOFs; ++i )
                            {
                                Dof * tDOF = mDOFs( tDOFs( i ));

                                if ( !tDOF->is_fixed() )
                                {
                                    mRhsMatrix( tDOF->index(), j ) += tRHS( i, j );
                                }
                            }
                        }
                    }
                }
                else
                {
                    send( mRhsMatrix );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::update_field_values()
            {
                if ( mCommRank == 0 )
                {
                    if ( mFieldValues.length() != mNumberOfFreeDofs )
                    {
                        mFieldValues.set_size( mNumberOfFreeDofs, 0.0 );
                    }

                    for ( Dof * tDof: mDOFs )
                    {
                        if ( !tDof->is_fixed() )
                        {
                            mFieldValues( tDof->index() ) = tDof->value();
                        }
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::set_solver( const SolverParameters & aParams )
            {
                if( mSolver != nullptr )
                {
                    delete mSolver ;
                }

                mSolver = new Solver( aParams );

                mSolver->set_symmetry_mode( mParent->iwg()->symmetry_mode() );

            }

//------------------------------------------------------------------------------

            void
            SolverData::solve()
            {
                IWG * tIWG = mParent->iwg() ;
                BELFEM_ERROR( tIWG != nullptr, "no equation was set" );

                // the iterative vector-RHS path runs through the two-phase
                // split ( certified exit ); this fused entry is the
                // composition, so unrestructured callers keep their contract
                if ( tIWG->mode() == IwgMode::Iterative
                     && tIWG->num_rhs_cols() == 1 )
                {
                    this->compute_residual();
                    this->solve_from_residual();
                    return ;
                }

                // clear a recorded soft failure from the previous solve
                // ( rank-uniform: the flag is local, the recording is
                // replicated by the wrapper )
                BELFEM_ASSERT( mSolver != nullptr, "no solver was set" );
                mSolver->wrapper()->clear_failure() ;

                Cell< mesh::Field * > tFields;

                this->collect_fields( tFields );

                if ( mKernel->is_master() )
                {

                    Timer tTimer;

                    Vector< real > tFixedValues( mNumberOfFixedDofs );

                    index_t tCount = 0;

                    for ( Dof * tDof: mDOFs )
                    {
                        if ( tDof->is_fixed() )
                        {
                            tFixedValues( tCount++ ) = tDof->value();
                        }
                    }

                    if( mConvection.length() > 0 )
                    {
                        mRhsVector += mConvection ;
                    }

                    if( mVolumeLoads.length() > 0 )
                    {
                        mRhsVector += mVolumeLoads ;
                    }

                    if ( mNumberOfFixedDofs != 0 )
                    {
                        BELFEM_ASSERT( tIWG->num_rhs_cols() == 1,
                                      "Can only impose values of RHS is a vector, not a matrix!");

                        mDirichletMatrix->multiply( tFixedValues, mRhsVector, 1.0, 1.0 );
                    }

                    if(  tIWG->num_rhs_cols() == 1 ) // right hand side is vector
                    {
                        mRhsNorm = norm( mRhsVector );
                        mLoadIsZero = is_zero( mRhsVector );

                        switch( tIWG->mode() )
                        {
                            case( IwgMode::Direct ) :
                            {
                                comm_barrier() ;

                                mSolver->solve( *mSystemMatrix, mLhsVector, mRhsVector ) ;
                                if (std::isnan(mRhsNorm))
                                {
                                    std::cout << "# NAN values caught, reseting the time step" << std::endl ;
                                    return  ;
                                }

                                // a soft solver failure must not write the
                                // garbage LHS into dofs/fields ( the contract
                                // is armed on the wrapper, so the Direct path
                                // must gate too )
                                if ( mSolver->wrapper()->failed() )
                                {
                                    return ;
                                }

                                for ( Dof * tDof: mDOFs )
                                {
                                    if ( ! tDof->is_fixed() )
                                    {
                                        tDof->value() = mLhsVector( tDof->index() );
                                    }

                                    tFields( tDof->type_id() )->value(
                                            tDof->dof_index_on_field() ) = tDof->value();
                                }

                                break ;
                            }
                            case( IwgMode::Iterative ) :
                            {
                                // unreachable: intercepted at the top of
                                // solve() and routed through the two-phase
                                // compute_residual / solve_from_residual pair
                                BELFEM_ERROR( false,
                                    "iterative vector-RHS solve must run through the two-phase path" );
                                break ;
                            }
                            default :
                            {
                                BELFEM_ERROR( false, "Undefinded IWG Mode");
                            }
                        } // end IWG mode
                    }
                    else // right hand side is matrix
                    {
                        BELFEM_ASSERT( tIWG->mode() == IwgMode::Direct, "IWG must be direct when rhs is matrix" );

                        const Vector< id_t> & tBlocks = tIWG->selected_blocks();
                        uint tNumDofsPerNode = tIWG->number_of_dofs_per_node( tBlocks( 0 ) );

                        for( uint b=1; b<tBlocks.length(); ++b )
                        {
                            BELFEM_ERROR( tNumDofsPerNode == tIWG->number_of_dofs_per_node( tBlocks( b ) ),
                                         "All selected blocks must have the same number of dofs per node" );
                        }
                        for( id_t b: tBlocks )
                        {
                            BELFEM_ERROR( tIWG->number_of_dofs_per_edge( b ) == 0,
                                         "Edge DOFs not supported if using an RHS matrix" );
                        }
                        // note: this only works for node fields
                        comm_barrier() ;
                        mSolver->solve( *mSystemMatrix, mLhsMatrix, mRhsMatrix );

                        // soft-failure gate, cf. the vector paths above
                        if ( mSolver->wrapper()->failed() )
                        {
                            return ;
                        }

                        uint k = 0;
                        for( index_t j=0; j< tIWG->num_rhs_cols(); ++j )
                        {
                            for ( index_t i = 0; i <  tIWG->number_of_dofs_per_node(); ++i )
                            {
                                mesh::Field * tField = mParent->mesh()->field( tIWG->all_fields()( k++ ) );

                                BELFEM_ERROR( tField->entity_type() == EntityType::NODE,
                                             "RHS matrices require all fields to be nodal but field %s is not a node field.",
                                             tField->label().c_str() );

                                Vector< real > & tData = tField->data();

                                for( mesh::Node *tNode : mParent->mesh()->nodes() )
                                {
                                    Dof * tDOF = mDofData->dof( mDofData->node_dof_id( tNode->id(), i ) );

                                    tDOF->value() = mLhsMatrix( tDOF->index(), j );

                                    tData( tDOF->dof_index_on_field() ) = tDOF->value() ;
                                }

                            }
                        }
                    }

                    this->compute_hanging_dofs( tFields );

                    message( InfoLevel::Verbose, "    ... time for solving system of equations    : %u ms\n",
                             ( unsigned int ) tTimer.stop());
                }
                else if ( mSolver->type() == SolverType::MUMPS ||
                          mSolver->type() == SolverType::STRUMPACK ||
                          mSolver->type() == SolverType::PETSc )
                {

                    // note: it doesn't matter what matrix we pass here because
                    // the solver wrapper redistributes the matrix from the main proc
                    if ( tIWG->num_rhs_cols() == 1 )
                    {
                        comm_barrier() ;

                        mSolver->solve( *mSystemMatrix, mLhsVector, mRhsVector ) ;
                    }
                    else
                    {
                        comm_barrier() ;
                        mSolver->solve( *mSystemMatrix, mLhsMatrix, mRhsMatrix ) ;
                    }

                }
                else
                {
                    comm_barrier() ;
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::compute_residual()
            {
                IWG * tIWG = mParent->iwg() ;
                BELFEM_ERROR( tIWG != nullptr, "no equation was set" );

                BELFEM_ERROR( tIWG->mode() == IwgMode::Iterative
                              && tIWG->num_rhs_cols() == 1,
                    "compute_residual() serves only the iterative vector-RHS path - use solve()" );

                // one-shot per assembly: the load terms below are ADDED into
                // the RHS, so a second pass would double-add them
                BELFEM_ERROR( ! mResidualReady,
                    "compute_residual() called twice on one assembly - reassemble first" );

                this->collect_fields( mCollectedFields );

                if ( mKernel->is_master() )
                {
                    // scrape the fixed-dof values into retained scratch
                    // ( no per-iteration allocation on the solve path )
                    if ( mFixedValuesScratch.length() != mNumberOfFixedDofs )
                    {
                        mFixedValuesScratch.set_size( mNumberOfFixedDofs );
                    }

                    index_t tCount = 0;
                    for ( Dof * tDof: mDOFs )
                    {
                        if ( tDof->is_fixed() )
                        {
                            mFixedValuesScratch( tCount++ ) = tDof->value();
                        }
                    }

                    if( mConvection.length() > 0 )
                    {
                        mRhsVector += mConvection ;
                    }

                    if( mVolumeLoads.length() > 0 )
                    {
                        mRhsVector += mVolumeLoads ;
                    }

                    if ( mNumberOfFixedDofs != 0 )
                    {
                        mDirichletMatrix->multiply( mFixedValuesScratch, mRhsVector, 1.0, 1.0 );
                    }

                    // ||b|| of the load-adjusted right hand side: residual()
                    // keeps reporting ||A x - b|| / ||b||
                    mRhsNorm = norm( mRhsVector );
                    mLoadIsZero = is_zero( mRhsVector );

                    BELFEM_ASSERT( mFieldValues.length() == mRhsVector.length(),
                                  "Length of Field values and RHS vector do not match ( %lu vs. %lu, free dofs: %lu )",
                                  ( long unsigned int ) mFieldValues.length(),
                                  ( long unsigned int ) mRhsVector.length(),
                                  ( long unsigned int ) mNumberOfFreeDofs );

                    mResidualWorkScale = 0.0 ;
                    for ( index_t k=0; k<mNumberOfFreeDofs; ++k )
                    {
                        mResidualWorkScale += std::abs( mFieldValues( k ) * mRhsVector( k ) );
                    }

                    switch( tIWG->algorithm() )
                    {
                        case( SolverAlgorithm::NewtonRaphson ) :
                        {
                            // preserve b DURABLY: the post-update recompute in
                            // solve_from_residual() restores b from here.
                            // mRhsBackup keeps its Picard meaning ( = r ) and
                            // must never carry b
                            if ( mRhsOriginal.length() != mRhsVector.length() )
                            {
                                mRhsOriginal.set_size( mRhsVector.length() );
                            }
                            mRhsOriginal = mRhsVector ;

                            // r = A * x - b of the COMMITTED state
                            mSystemMatrix->multiply( mFieldValues, mRhsVector, 1.0, -1.0 );

                            // pre-update residual of the ENTRY state under the
                            // CURRENT assembly ( honest backtracking reference )
                            mPreUpdateResidual = mRhsNorm > BELFEM_EPS ?
                                norm( mRhsVector ) / mRhsNorm : BELFEM_QUIET_NAN ;

                            break ;
                        }
                        case( SolverAlgorithm::Picard ) :
                        {
                            // no line search on Picard: the reference is unused
                            // and must not go stale ( Newton sets it fresh )
                            mPreUpdateResidual = BELFEM_QUIET_NAN ;

                            // increment form: r = A * x - b ( incremental-
                            // iterative scheme, Bathe 2016 §8.4.1 ). The solve
                            // in phase 2 then runs on A * delta = r
                            mSystemMatrix->multiply( mFieldValues, mRhsVector, 1.0, -1.0 );

                            break ;
                        }
                        default :
                        {
                            BELFEM_ERROR( false, "Unsupported Solve Algorithm");
                        }
                    }

                    // nodal and other work often have opposite signs and would cancel
                    real tNodeWork  = 0.0 ;
                    real tOtherWork = 0.0 ;
                    for ( const Dof * tDof : mDOFs )
                    {
                        if ( ! tDof->is_fixed() )
                        {
                            const index_t k = tDof->index() ;
                            ( tDof->is_node() ? tNodeWork : tOtherWork )
                                += mFieldValues( k ) * mRhsVector( k );
                        }
                    }
                    mResidualWork = std::abs( tNodeWork ) + std::abs( tOtherWork );
                }

                // rank-uniform: every rank flips the handshake, so the
                // one-shot guard and the phase-2 precondition behave
                // identically across the communicator
                mResidualReady = true ;
            }

//------------------------------------------------------------------------------

            void
            SolverData::add_dof_coupling( const Cell< Dof * > & aDofs, const Matrix< real > & aBlock )
            {
                BELFEM_ASSERT( mResidualReady, "add_dof_coupling() without a prior compute_residual()" );

                const bool tIsNewton = mParent->iwg()->algorithm() == SolverAlgorithm::NewtonRaphson ;

                for ( index_t j = 0 ; j < aDofs.size() ; ++j )
                {
                    const index_t tCol = aDofs( j )->index() ;
                    for ( index_t i = 0 ; i < aDofs.size() ; ++i )
                    {
                        const index_t tRow = aDofs( i )->index() ;

                        // in release, a write to a missing entry is lost without a message
                        BELFEM_ERROR( mSystemMatrix->position( tRow, tCol ) < ( int_t ) mSystemMatrix->number_of_nonzeros()
                                      && mJacobianMatrix->position( tRow, tCol ) < ( int_t ) mJacobianMatrix->number_of_nonzeros(),
                            "the matrix has no entry ( %lu, %lu ) for the coupling with the circuit",
                            ( long unsigned int ) tRow, ( long unsigned int ) tCol );

                        ( *mSystemMatrix )( tRow, tCol )   += aBlock( i, j );
                        ( *mJacobianMatrix )( tRow, tCol ) += aBlock( i, j );

                        // the recompute after the Newton update multiplies the changed system matrix
                        if ( tIsNewton )
                        {
                            mRhsOriginal( tRow ) += aBlock( i, j ) * aDofs( j )->value() ;
                        }
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::solve_from_residual()
            {
                IWG * tIWG = mParent->iwg() ;
                BELFEM_ERROR( tIWG != nullptr, "no equation was set" );
                BELFEM_ASSERT( mSolver != nullptr, "no solver was set" );

                // phase-1 handshake: mRhsVector must hold r, not b
                BELFEM_ERROR( mResidualReady,
                    "solve_from_residual() without a prior compute_residual()" );
                mResidualReady = false ;

                // clear a recorded soft failure from the previous solve — a
                // residual-only head exit must never read as solve_failed
                mSolver->wrapper()->clear_failure() ;

                if ( mKernel->is_master() )
                {
                    Timer tTimer;

                    switch( tIWG->algorithm() )
                    {
                        case( SolverAlgorithm::NewtonRaphson ) :
                        {
                            comm_barrier() ;

                            mSolver->solve( *mJacobianMatrix, mLhsVector, mRhsVector ) ;
                            if (std::isnan(mRhsNorm))
                            {
                                std::cout << "# NAN values caught, reseting the time step" << std::endl ;
                                return  ;
                            }

                            // a soft solver failure must not write
                            // the garbage LHS into dofs/fields; the
                            // controller queries solve_failed()
                            if ( mSolver->wrapper()->failed() )
                            {
                                return ;
                            }

                            // the update refreshes mFieldValues alongside the dofs:
                            // the residual recompute below multiplies with it, and
                            // a stale ( assembly-time ) vector would silently report
                            // the PRE-update residual despite the recompute
                            for ( Dof * tDof: mDOFs )
                            {
                                if ( ! tDof->is_fixed() )
                                {
                                    tDof->value() -= tIWG->omega() * mLhsVector( tDof->index() );
                                    mFieldValues( tDof->index() ) = tDof->value() ;
                                }

                                mCollectedFields( tDof->type_id() )->value(
                                        tDof->dof_index_on_field() ) = tDof->value();
                            }

                            // Recompute the residual at the updated iterate with the lagged
                            // operator.
                            // Otherwise the controller's promotion, stagnation guard, and
                            // relaxation decisions run one iteration behind.
                            mRhsVector = mRhsOriginal ;
                            mSystemMatrix->multiply( mFieldValues, mRhsVector, 1.0, -1.0 );

                            break ;
                        }
                        case( SolverAlgorithm::Picard ) :
                        {
                            // preserve r: residual() reads it after the solve
                            mRhsBackup = mRhsVector ;

                            comm_barrier() ;
                            mSolver->solve( *mSystemMatrix, mLhsVector, mRhsVector ) ;
                            if (std::isnan(mRhsNorm))
                            {
                                std::cout << "# NAN values caught, reseting the time step" << std::endl ;
                                return  ;
                            }

                            // a soft solver failure must not write
                            // the garbage LHS into dofs/fields
                            if ( mSolver->wrapper()->failed() )
                            {
                                return ;
                            }

                            if ( mAndersonDepth > 0 )
                            {
                                // Anderson-mixed update ( opt-in )
                                this->anderson_update( tIWG, mCollectedFields );
                            }
                            else
                            {

                            real tOmega = tIWG->omega() ;

                            for ( Dof * tDof: mDOFs )
                            {
                                // update DOF values: x - omega * delta
                                if ( !tDof->is_fixed() )
                                {
                                    tDof->value() -= tOmega * mLhsVector( tDof->index() );
                                }

                                mCollectedFields( tDof->type_id() )->value(
                                        tDof->dof_index_on_field() ) = tDof->value() ;
                            }

                            }

                            // restore the pre-update residual r = A * x - b for residual():
                            // identical content to the recompute the absolute form did here.
                            // mFieldValues is deliberately NOT refreshed: Picard reports
                            // the PRE-update residual ( always-accept semantics, Messe 2023 §4 )
                            mRhsVector = mRhsBackup ;

                            break ;
                        }
                        default :
                        {
                            BELFEM_ERROR( false, "Unsupported Solve Algorithm");
                        }
                    }

                    // hanging dofs follow their sources after every accepted update
                    this->compute_hanging_dofs( mCollectedFields );

                    message( InfoLevel::Verbose, "    ... time for solving system of equations    : %u ms\n",
                             ( unsigned int ) tTimer.stop());
                }
                else if ( mSolver->type() == SolverType::MUMPS ||
                          mSolver->type() == SolverType::STRUMPACK ||
                          mSolver->type() == SolverType::PETSc )
                {
                    comm_barrier() ;

                    // note: it doesn't matter what matrix we pass here because
                    // the solver wrapper redistributes the matrix from the main proc
                    mSolver->solve( *mSystemMatrix, mLhsVector, mRhsVector ) ;
                }
                else
                {
                    comm_barrier() ;
                }
            }

//------------------------------------------------------------------------------

            real
            SolverData::residual( const uint aIteration )
            {
                real aResidual = BELFEM_REAL_MAX ;

                if( mKernel->is_master() )
                {
                    // note that this vector now contains the error r=A*x-b
                    // while the value of mRhsNorm was computed before with the real rhs vector

                    real tRhsNorm = norm( mRhsVector );

                    mAbsoluteResidual = tRhsNorm ;

                    const bool tAtRest = mLoadIsZero && is_zero( mRhsVector );

                    if ( tAtRest && ! mRestReported )
                    {
                        mRestReported = true ;
                        message( InfoLevel::Default,
                            "    Note: the load and the residual of this system are exactly zero" );
                    }

                    aResidual = tAtRest ? BELFEM_EPS : tRhsNorm / mRhsNorm ;

                    if ( mRhsNorm < BELFEM_EPS || tRhsNorm < BELFEM_EPS )
                    {
                        if ( std::abs( aResidual ) < 1. + BELFEM_EPS )
                        {
                            aResidual = BELFEM_EPS;
                        }
                    }

                    /*if( ( aResidual == 0  && aIteration == 0 ) || aResidual > 1E12 || std::isnan( aResidual ) )
                    {

                        mParent->save_system("error.hdf5");

                        BELFEM_ERROR( false,
                                     "ITERATION SCHEME FAILED: R2 = %8.2g \nYOU CAN TRY THE FOLLOWING THINGS: \n    * CHECK YOUR BOUNDARY CONDITIONS\n    * MAKE A BETTER CONDITIONED MESH\n    * USE A DIFFERENT PRECONDITIONER OR A DIRECT SOLVER\n    * DECREASE THE TIMESTEP\n    * DECREASE THE RELAXATION PARAMETER\n", aResidual );
                    }*/
                }

                comm_barrier();

                broadcast( aResidual );
                broadcast( mAbsoluteResidual );
                broadcast( mFixedPointResidual );
                broadcast( mPreUpdateResidual );
                return  aResidual;
            }

//------------------------------------------------------------------------------

            void
            SolverData::remember_initialization_values( const bool aSaveRHS )
            {
                if( aSaveRHS )
                {
                    if ( mRhsVector.length() > 0 )
                    {
                        mRhsVector0 = mRhsVector;
                    }
                    if ( mRhsMatrix.n_cols() * mRhsMatrix.n_rows() > 0 )
                    {
                        mRhsMatrix0 = mRhsMatrix;
                    }
                }

                mSystemValues0.set_size( mSystemMatrix->number_of_nonzeros() );
                std::copy( mSystemMatrix->data(),
                           mSystemMatrix->data() + mSystemMatrix->number_of_nonzeros(),
                           mSystemValues0.data() );

                mJacobianValues0.set_size( mJacobianMatrix->number_of_nonzeros() );
                std::copy( mJacobianMatrix->data(),
                           mJacobianMatrix->data() + mJacobianMatrix->number_of_nonzeros(),
                           mJacobianValues0.data() );
                
                if ( mEnforcementMatrix != nullptr )
                {
                    mEnforcementValues0.set_size( mEnforcementMatrix->number_of_nonzeros() );
                    std::copy( mEnforcementMatrix->data(),
                               mEnforcementMatrix->data() + mEnforcementMatrix->number_of_nonzeros(),
                               mEnforcementValues0.data() );
                }

                if( mDirichletMatrix != nullptr )
                {
                    mDirichletValues0.set_size( mDirichletMatrix->number_of_nonzeros() );
                    std::copy( mDirichletMatrix->data(),
                               mDirichletMatrix->data() + mDirichletMatrix->number_of_nonzeros(),
                               mDirichletValues0.data() );
                }

                if ( mImpositionMatrix != nullptr )
                {
                    mImpositionValues0.set_size( mImpositionMatrix->number_of_nonzeros() );
                    std::copy( mImpositionMatrix->data(),
                               mImpositionMatrix->data() + mImpositionMatrix->number_of_nonzeros(),
                               mImpositionValues0.data() );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::save_system( const string & aPath )
            {
#ifdef BELFEM_HDF5

                if( mParent->parent()->is_master() )
                {

                    HDF5 tFile( aPath, FileMode::NEW );

                    this->save_system( tFile ) ;

                    tFile.close() ;
                }
#endif
            }

//------------------------------------------------------------------------------

            void
            SolverData::load_system( const string & aPath )
            {
#ifdef BELFEM_HDF5

                if( mParent->parent()->is_master() )
                {

                    HDF5 tFile( aPath, FileMode::OPEN_RDONLY );

                    this->load_system( tFile ) ;

                    tFile.close() ;
                }
#endif
            }

//------------------------------------------------------------------------------

#ifdef BELFEM_HDF5
            void
            SolverData::load_system( HDF5 & aFile )
            {
                herr_t tError = 0 ;

                hid_t tGroup = aFile.select_group("Matrix");
                mSystemMatrix->load( tGroup, tError );
                aFile.close_active_group() ;
                if( mRhsVector.length() > 0 )
                {
                    aFile.load_data( "LHS", mLhsVector );
                    aFile.load_data( "RHS", mRhsVector );
                }
                else
                {
                    aFile.load_data( "LHS", mLhsMatrix );
                    aFile.load_data( "RHS", mRhsMatrix );
                }
                if( mConvection.length() > 0 )
                {
                    aFile.load_data( "SurfaceLoads", mConvection );
                }
                if( mVolumeLoads.length() > 0 )
                {
                    aFile.load_data( "VolumeLoads", mVolumeLoads );
                }
                if( mFieldValues.length() > 0 )
                {
                    aFile.load_data( "FieldValues", mFieldValues );
                    for ( Dof * tDof : mDOFs )
                    {
                        if( ! tDof->is_fixed() )
                        {
                            tDof->value() = mFieldValues( tDof->index() );
                        }
                    }
                }
            }

            void
            SolverData::save_system( HDF5 & aFile )
            {
                herr_t tError = 0 ;

                hid_t tGroup = aFile.create_group("Matrix");
                mSystemMatrix->save( tGroup, tError );
                aFile.close_active_group() ;
                if( mRhsVector.length() > 0 )
                {
                    aFile.save_data( "LHS", mLhsVector );
                    aFile.save_data( "RHS", mRhsVector );
                }
                else
                {
                    aFile.save_data( "LHS", mLhsMatrix );
                    aFile.save_data( "RHS", mRhsMatrix );
                }
                if( mConvection.length() > 0 )
                {
                    aFile.save_data( "SurfaceLoads", mConvection );
                }
                if( mVolumeLoads.length() > 0 )
                {
                    aFile.save_data( "VolumeLoads", mVolumeLoads );
                }
                if( mFieldValues.length() > 0 )
                {
                    aFile.save_data( "FieldValues", mFieldValues );
                }
            }

#endif
//------------------------------------------------------------------------------

            void
            SolverData::write_fixed_dofs()
            {
                if ( mParent->is_master() )
                {
                    this->collect_fields( mCollectedFields );
                    for ( Dof * tDof : mDofData->dofs() )
                    {
                        if ( tDof->is_fixed() )
                        {
                            mCollectedFields( tDof->type_id() )->value( tDof->dof_index_on_field() ) = tDof->value() ;
                        }
                    }
                    this->compute_hanging_dofs( mCollectedFields );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::compute_hanging_dofs( Cell< mesh::Field * > & aFields )
            {
                if( mParent->is_master() )
                {
                    for ( Dof * tDof: mDofData->hanging_dofs() )
                    {
                        real tValue = 0.0;
                        for ( uint k = 0; k < tDof->number_of_sources(); ++k )
                        {
                            tValue += tDof->weight( k ) * tDof->source( k )->value();
                        }
                        tDof->value() = tValue;

                        aFields( tDof->type_id() )->value( tDof->dof_index_on_field()) = tValue;
                    }
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::set_anderson_depth( const uint aDepth )
            {
                mAndersonDepth = aDepth ;
                mAndersonStaged = false ;

                // the registers exist only while mixing is active: a
                // ShiftRegister must not be reserved with zero capacity
                if ( mAndersonX != nullptr )
                {
                    delete mAndersonX ;
                    delete mAndersonR ;
                    mAndersonX = nullptr ;
                    mAndersonR = nullptr ;
                }
                if ( aDepth > 0 )
                {
                    mAndersonX = new ShiftRegister< Vector< real > >( aDepth );
                    mAndersonR = new ShiftRegister< Vector< real > >( aDepth );
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::anderson_commit()
            {
                // controller code runs on every rank; only the master holds
                // data. Do NOT branch controller logic on anything computed
                // here — it would diverge across ranks.
                if ( mAndersonDepth == 0 || ! mKernel->is_master() )
                {
                    return ;
                }
                if ( mAndersonStaged )
                {
                    mAndersonX->push( mAndersonXStage );
                    mAndersonR->push( mAndersonRStage );
                    mAndersonStaged = false ;
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::anderson_discard()
            {
                mAndersonStaged = false ;
            }

//------------------------------------------------------------------------------

            void
            SolverData::anderson_clear()
            {
                mAndersonStaged = false ;
                if ( mAndersonX != nullptr )
                {
                    mAndersonX->clear() ;
                    mAndersonR->clear() ;
                }
            }

//------------------------------------------------------------------------------

            void
            SolverData::anderson_update( IWG * aIWG, Cell< mesh::Field * > & aFields )
            {
                // Master only. mFieldValues holds the assembly-time iterate x_k, and mLhsVector
                // holds delta = x_k - G(x_k). The fixed-point residual r = G(x_k) - x_k = -delta
                // lives in the compact free degree-of-freedom space.
                const index_t tN = mFieldValues.length() ;

                if ( mAndersonXNew.length() != tN )
                {
                    mAndersonXStage.set_size( tN );
                    mAndersonRStage.set_size( tN );
                    mAndersonXNew.set_size( tN );
                    mAndersonDeltaR.set_size( tN, mAndersonDepth );
                    mAndersonRhs.set_size( tN );
                    mAndersonGamma.set_size( mAndersonDepth );
                    mAndersonColNorm.set_size( mAndersonDepth );

                    // a changed system size invalidates any old history
                    this->anderson_clear() ;
                }

                // stage the pair BEFORE the update overwrites the dofs
                for ( index_t k = 0; k < tN; ++k )
                {
                    mAndersonXStage( k ) = mFieldValues( k );
                    mAndersonRStage( k ) = -mLhsVector( k );
                }

                // fixed-point residual ||G(x)-x|| / ||x||: the honest
                // per-iterate quality of the Picard map under mixing. The
                // reported epsilon stays the pre-update force residual
                // ( see the write-back below ); rank-uniform after the
                // broadcast in residual()
                real tXNorm = norm( mAndersonXStage );
                real tRNorm = norm( mAndersonRStage );
                mFixedPointResidual = tXNorm > BELFEM_EPS ?
                    tRNorm / tXNorm : tRNorm ;

                // beta = the live relaxation the controller line search
                // manages ( backtracking must damp this step )
                const uint tUsed = anderson_mixing_step(
                    mAndersonXStage,
                    mAndersonRStage,
                    *mAndersonX,
                    *mAndersonR,
                    aIWG->omega(),
                    mAndersonDeltaR,
                    mAndersonRhs,
                    mAndersonWork,
                    mAndersonGamma,
                    mAndersonColNorm,
                    mAndersonXNew );

                // a pair whose difference columns just failed the solve
                // must not re-enter the history ( it would poison the next
                // attempt ); the bootstrap pair of an empty window always
                // stages, otherwise the window could never fill
                mAndersonStaged = ( tUsed > 0 ) || ( mAndersonX->size() == 0 );

                // Keep mFieldValues at the assembly-time iterate. residual() reports the
                // pre-update force residual ||A(x_k) x_k - b(x_k)|| / ||b||, as at depth zero
                // (Messe et al. 2023, Section 4, Eqs. 10–11).
                // The pre-update residual is restored from mRhsBackup after the solve.
                // Multiplying with mRhsVector holding r would compute A x - r = b and pin
                // epsilon at 1. fixed_point_residual() reports per-iterate mixing quality.
                for ( Dof * tDof: mDOFs )
                {
                    if ( ! tDof->is_fixed() )
                    {
                        tDof->value() = mAndersonXNew( tDof->index() );
                    }
                    aFields( tDof->type_id() )->value(
                            tDof->dof_index_on_field() ) = tDof->value() ;
                }
            }

//------------------------------------------------------------------------------
        } /* end namespace dofmgr */
    } /* end namespace fem */
} /* end namespace belfem */
