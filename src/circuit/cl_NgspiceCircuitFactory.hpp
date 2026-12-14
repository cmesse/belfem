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

#ifndef BELFEM_CL_NGSPICECIRCUITFACTORY_HPP
#define BELFEM_CL_NGSPICECIRCUITFACTORY_HPP

#include <memory>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Map.hpp"
#include "cl_NetlistParser.hpp"

namespace belfem
{
    class SourceFunction;

    namespace electronics
    {
//-----------------------------------------------------------------------------

        class ElectricalCircuit;

//-----------------------------------------------------------------------------

        /**
         * Builds an ElectricalCircuit from a lexed netlist.
         *
         * The ground aliases "0" and "gnd" are one node at the last BELFEM index.
         * A deck must reference ground (ngspice manual, "Ground node").
         * Other nodes pack into 0 .. N-2 in order of first appearance, including
         * directive n+/n- keys. The map is logged at construction. The terminal-pair
         * reader resolves node names through node_index().
         * Components are created in netlist line order, with elements and directives
         * merged by line. This fixes the unknown-current layout for restart.
         * Labels are case-folded instance names.
         *
         * Unsupported cards and parameters raise errors naming the card.
         * R/C/L take exactly one nonzero value, positional or r=/c=/l=. Other keys,
         * including ic=, are refused. The backward differentiation formula order
         * comes from `* belfem: order <instance> <n>` and defaults to 1 (range 1..6).
         * V/I take a bare value or `DC <value>` for a constant source. In
         * `SIN(vo va freq [td theta phase])`, vo/td/theta must be zero or absent.
         * Phase is in degrees and converted to radians. PULSE/PWL/EXP/SFFM/AM are refused.
         * D takes `<model>` referencing `.model <name> d(...)`. Is comes from `is=`
         * (default 1e-14 A per SPICE), and Vt = n * 0.026 V with `n` from the model
         * (default 1). Other model parameters, area factors, and non-d types are refused.
         * Directives are `superconductor <name> n+= n-= Ic= n= Ec= length=`,
         * `switch <name> n+= n-= state=open|closed t_switch=`, and `order <instance> <n>`.
         * Unknown directive kinds or keys are refused.
         *
         * circuit() transfers the ElectricalCircuit to the caller and can be called
         * once. The factory destroys an unclaimed circuit.
         */
        class NgspiceCircuitFactory
        {
            const string            mSource;      // for error messages

            //! unique_ptr for exception safety ( a refusal mid-build must
            //! not leak the half-built circuit ) and so the class is not
            //! copyable -- a raw owning pointer would double-delete on the
            //! implicit copy. One-off setup allocation, allowed smart use
            std::unique_ptr< ElectricalCircuit > mCircuit;

            //! canonical node name ( "gnd" folded onto "0" ) -> BELFEM index
            Map< string, index_t >  mNodeMap;
            uint                    mNumberOfNodes = 0;

//-----------------------------------------------------------------------------
        public:
//-----------------------------------------------------------------------------

            /**
             * build from a lexed netlist
             */
            NgspiceCircuitFactory( const NetlistParser & aNetlist );

            /**
             * convenience: lex the file, then build
             */
            NgspiceCircuitFactory( const string & aPath );

            ~NgspiceCircuitFactory();

//-----------------------------------------------------------------------------

            /**
             * hand the circuit over to the caller, who owns it from here;
             * hard-errors on a second call
             */
            ElectricalCircuit *
            circuit();

            /**
             * resolve a netlist node name ( case-folded; ground aliases
             * "0"/"gnd" allowed ) to its BELFEM index -- the lookup for
             * the deck-side terminal-pair and output readers. Hard-errors
             * on a name the netlist does not contain.
             */
            index_t
            node_index( const string & aName ) const;

            uint
            number_of_nodes() const
            {
                return mNumberOfNodes;
            }

//-----------------------------------------------------------------------------
        private:
//-----------------------------------------------------------------------------

            void
            build( const NetlistParser & aNetlist );

            void
            build_node_map( const NetlistParser & aNetlist );

            //! order directives, checked against the netlist's L/C cards
            void
            collect_orders( const NetlistParser & aNetlist,
                            Map< string, uint > & aOrders ) const;

            void
            create_element( const NetlistElement & aElement,
                            const NetlistParser & aNetlist,
                            const Map< string, uint > & aOrders );

            void
            create_from_directive( const NetlistDirective & aDirective );

            //! the single R/C/L value: positional or keyword, exactly one
            real
            rcl_value( const NetlistElement & aElement,
                       const char * aKeyword ) const;

            //! build the SourceFunction for a V/I card ( the created
            //! source component takes ownership )
            SourceFunction *
            source_function( const NetlistElement & aElement ) const;

            index_t
            node_index_checked( const string & aName,
                                const string & aCard,
                                const index_t aLine ) const;

            //! true if aName is a ground alias ( "0" or "gnd" )
            static bool
            is_ground( const string & aName );

//-----------------------------------------------------------------------------
        };

//-----------------------------------------------------------------------------
    }
}

#endif //BELFEM_CL_NGSPICECIRCUITFACTORY_HPP
