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

#ifndef CL_ELECTRICALCIRCUIT_HPP
#define CL_ELECTRICALCIRCUIT_HPP

#include "typedefs.hpp"
#include "cl_ElectricNode.hpp"
#include "cl_TwoTerminals.hpp"
#include "cl_FEMTwoTerminals.hpp"
#include "cl_Resistor.hpp"
#include "cl_SourceFunction.hpp"
#include "cl_Cell.hpp"
#include "cl_SpMatrix.hpp"
#include "cl_Vector.hpp"
#include "cl_Solver.hpp"
#include "cl_Circuit.hpp"

namespace belfem
{
    namespace electronics
    {
//-----------------------------------------------------------------------------
        /**
         * @brief The circuit itself: MNA assembly, Jacobian, solve and timestep.
         *
         * @ingroup grp_circuit
         * @see @ref circuit_circuit_usage_guide
         */
        class ElectricalCircuit : public Circuit
        {

            //! Nodes in the circuit
            Cell < ElectricNode * > mNodes ;

            //! Components in the circuit
            Cell < Component * > mComponents ;

            //! Components with unknown currents in the circuit
            Cell < Component * > mComponentsUnknown ;

            //! Components that are solved by a FEM problem
            Cell < FEMTwoTerminals* > mTerminalPairs ;

            //! Vertices in the circuit for matrix
            Cell < graph::Vertex* > mVertices ;

            //! Number of nodes
            uint mNumberOfNodes;

            //! Number of components
            uint mNumberOfComponents = 0;

            //! Number of components with currents as unknown
            uint mNumberOfUnknownCurrents = 0;

            //! Jacobian matrix
            SpMatrix * mJ = nullptr ;

            //! Matrix of the circuit
            SpMatrix * mMNA = nullptr ;

            //! Right-hand side / Newton residual vector
            Vector< real > mRHS;

            real mRHSnorm ;

            //! Solution vector
            Vector< real > mX;

            //! Previous solution
            Vector< real > mPrevX ;

            //! Solver
            Solver mSolver { SolverType::SUPERLU } ;

            //! List of component labels for current output
            Cell< string > mOutputCurrents ;

            //! List of the node voltages for output
            Vector< id_t > mOutputVoltages ;

            //! Output file
            string mOutputFile = "" ;

            //! Time step
            real mDeltaTime ;

            //! Current simulation time
            real mTime = 0.0 ;

            //! time before the last shift(); a subtraction would not restore it exactly
            real mPrevTime = 0.0 ;

            //! Relaxation factor
            real mOmega = 1.0;

            static constexpr uint mMaxPasses = 20 ;

            //! relative tolerance of the node balance and of the element laws
            static constexpr real mTolerance = 1.0e-9 ;

            //! absolute floor of the same, in A or V
            static constexpr real mFloor = 1.0e-15 ;

            //! scratch per node, ground last: tolerance, tolerance with rounding, summed law errors
            Vector< real > mNodeTolerance ;
            Vector< real > mNodeRoundoff ;
            Vector< real > mNodeLawError ;
            Vector< real > mDeltaX ;

            //! residual in the first column, one unit current per terminal pair in the others
            Matrix< real > mPortRhs ;
            Matrix< real > mPortLhs ;

            string mDefectReport = "" ;

//-----------------------------------------------------------------------------
        public:
//-----------------------------------------------------------------------------

            ElectricalCircuit( const uint aNumberOfNodes) ;

            ~ElectricalCircuit() override ;

            // This class owns and deletes every entry of mNodes and mComponents, plus mJ and mMNA.
            // A shallow copy would free the same pointers twice.
            ElectricalCircuit( const ElectricalCircuit & ) = delete ;
            ElectricalCircuit( ElectricalCircuit && ) = delete ;
            ElectricalCircuit & operator=( const ElectricalCircuit & ) = delete ;
            ElectricalCircuit & operator=( ElectricalCircuit && ) = delete ;

//-----------------------------------------------------------------------------

            real
            get_voltage_on_node( const index_t aIndex) const ;

//-----------------------------------------------------------------------------

            real
            get_current_on_component( const index_t aIndex) const ;

//-----------------------------------------------------------------------------

            Component *
            component( const index_t aIndex) const ;

//-----------------------------------------------------------------------------

            Cell < FEMTwoTerminals * > &
            terminal_pairs( ) ;

//-----------------------------------------------------------------------------

            void
            find_corners( const real aTime, real & aLast, real & aNext ) const override
            {
                for ( const Component * tComponent : mComponents )
                {
                    tComponent->find_corners( aTime, aLast, aNext );
                }
            }

//-----------------------------------------------------------------------------

            uint
            number_of_nodes() const ;

//-----------------------------------------------------------------------------

            uint
            number_of_components() const ;

//-----------------------------------------------------------------------------

            void
            set_timestep( const real aDeltaTime ) override ;

//-----------------------------------------------------------------------------

            void
            set_file( const string aFile ) ;

//-----------------------------------------------------------------------------

            void
            set_output_currents( const Cell < string > aCurrents ) ;

//-----------------------------------------------------------------------------

            void
            set_output_voltages( const Vector < id_t > aVoltages ) ;

//-----------------------------------------------------------------------------


            void
            set_omega( const real aOmega ) override ;

//-----------------------------------------------------------------------------

            void
            shift() override ;

//-----------------------------------------------------------------------------

            void
            shift_back() override ;

//-----------------------------------------------------------------------------


            void
            create_resistor( const real aValue, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "") ;

//-----------------------------------------------------------------------------

            void
            create_inductor( const real aValue, const uint aOrder, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "") ;

//-----------------------------------------------------------------------------

            void
            create_capacitor( const real aValue, const uint aOrder, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "") ;

//-----------------------------------------------------------------------------

            void
            create_voltage_source( SourceFunction * aFunction, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "" ) ;

//-----------------------------------------------------------------------------

            void
            create_current_source( SourceFunction * aFunction, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "" ) ;

//-----------------------------------------------------------------------------

            void
            create_switch( const bool aIsClosed , const real aTimeSwitch, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "" ) ;

//-----------------------------------------------------------------------------

            void
            create_diode( const real aIs, const real aVt, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "" ) ;

//-----------------------------------------------------------------------------

            void
            create_superconductor( const real aIc, const real aN, const real aEc, const real aLength, const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "" ) ;

//-----------------------------------------------------------------------------

            void
            create_terminal_pair( const index_t aNIndex1, const index_t aNIndex2, const string aLabel = "" ) ;

//-----------------------------------------------------------------------------

            void
            compute_adjacency() ;

//-----------------------------------------------------------------------------

            /**
             * number of vertices in the adjacency graph handed to the SpMatrix:
             * the non-ground nodes, then one branch vertex per unknown-current
             * component. NOT number_of_nodes(), which counts ground and no
             * branches. Valid as soon as the circuit is built
             */
            uint
            number_of_graph_vertices() const ;

//-----------------------------------------------------------------------------

            /**
             * adjacency-list length of one vertex of that graph, i.e. how many
             * entries it contributes to the sparsity pattern. Zero until
             * compute_adjacency() has filled the graph
             */
            uint
            degree_of_graph_vertex( const index_t aIndex ) const ;

//-----------------------------------------------------------------------------

            void
            compute_jacobian_and_rhs() override ;

//-----------------------------------------------------------------------------

            void
            compute_MNA_matrix() override ;

//-----------------------------------------------------------------------------

            void
            solve() override ;

//-----------------------------------------------------------------------------

            real
            residual() const override ;

//-----------------------------------------------------------------------------

            CircuitStatus
            linearize( const Vector< real > & aI, Vector< real > & aU, Matrix< real > & aZ ) override ;

//-----------------------------------------------------------------------------

            index_t
            number_of_terminal_pairs() const override ;

//-----------------------------------------------------------------------------

            const string &
            defect_report() const override ;

//-----------------------------------------------------------------------------

            void
            save_timestep() override ;

//-----------------------------------------------------------------------------

            void
            init_output_file() ;

//-----------------------------------------------------------------------------

            real
            current( const index_t aIndex ) const override ;

//-----------------------------------------------------------------------------

            real
            voltage( const index_t aIndex ) const override ;

            void
            set_current_and_voltage( const index_t aIndex, const real aI, const real aV ) override ;

//-----------------------------------------------------------------------------

            void
            save_state( hid_t aFile ) override ;

            void
            load_state( hid_t aFile ) override ;

        private:

            void
            update_components();

            void
            push_unknown_current( Component * aComponent );

            Cell< ElectricNode * >
            element_nodes( const index_t aPlus, const index_t aMinus, const string & aLabel ) const ;

            //! voltage difference of a terminal pair in one column of a solution
            real
            port_voltage( const Matrix< real > & aSolution, const index_t aPair, const index_t aColumn ) const ;

            enum class Balance { NotFinite, Missed, WithinRoundoff, Met } ;

            Balance
            check_balance();

            //! false if the matrix is singular
            bool
            newton_step();

//-----------------------------------------------------------------------------
        };

        inline index_t
        ElectricalCircuit::number_of_terminal_pairs() const
        {
            return mTerminalPairs.size() ;
        }

//-----------------------------------------------------------------------------

        inline const string &
        ElectricalCircuit::defect_report() const
        {
            return mDefectReport ;
        }

//-----------------------------------------------------------------------------

        inline real
        ElectricalCircuit::current( const index_t aIndex ) const
        {
            return mTerminalPairs( aIndex )->get_current() ;
        }

//-----------------------------------------------------------------------------

        inline real
        ElectricalCircuit::voltage( const index_t aIndex ) const
        {
            return mTerminalPairs( aIndex )->get_node_plus()->get_voltage()-
                   mTerminalPairs( aIndex )->get_node_minus()->get_voltage() ;
        }

//-----------------------------------------------------------------------------

        inline void
        ElectricalCircuit::set_current_and_voltage( const index_t aIndex, const real aI, const real aV )
        {
            mTerminalPairs( aIndex )->set_IV( aI, aV ) ;
        }
    }
}

#endif //CL_ELECTRICALCIRCUIT_HPP
