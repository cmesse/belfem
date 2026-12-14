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

#ifndef BELFEM_CL_NETLISTPARSER_HPP
#define BELFEM_CL_NETLISTPARSER_HPP

#include "typedefs.hpp"
#include "cl_Cell.hpp"
#include "cl_Map.hpp"

namespace belfem
{
    namespace electronics
    {
//-----------------------------------------------------------------------------

        /**
         * one element card ( R/C/L/V/I/D ), lexed but not interpreted:
         * all payloads stay strings; numeric conversion and semantic
         * validation are the netlist factory's job
         */
        struct NetlistElement
        {
            //! element letter, case-folded: 'r' 'c' 'l' 'v' 'i' 'd'
            char                    mType = '?';

            //! full instance name, case-folded ( "is", "l1" ) -- becomes
            //! the component label
            string                  mName;

            //! the two node names, case-folded, as written ( "0", "gnd",
            //! "in" ); the ground remap happens in the factory
            Cell< string >          mNodes;

            //! positional tokens after the nodes, case-folded, parentheses
            //! and commas normalized to spaces ( "sin", "0", "500", "10" )
            Cell< string >          mValues;

            //! key=value tokens ( "r" -> "5k", "ic" -> "0" ), case-folded
            Map< string, string >   mKwargs;

            //! 1-based physical line of the card's first line
            index_t                 mLine = 0;

            //! the joined logical card as written, for error reporting
            string                  mCard;
        };

//-----------------------------------------------------------------------------

        /**
         * one .model card ( ".model dmod d( is=1e-14 )" )
         */
        struct NetlistModel
        {
            string                  mName;    // case-folded model name
            string                  mType;    // case-folded type token ( "d" )
            Map< string, string >   mKwargs;
            index_t                 mLine = 0;
            string                  mCard;
        };

//-----------------------------------------------------------------------------

        /**
         * one supported control card ( only ".tran" today; ".end" sets a
         * flag instead of a record )
         */
        struct NetlistControl
        {
            string                  mKeyword; // without the dot ( "tran" )
            Cell< string >          mArgs;
            index_t                 mLine = 0;
            string                  mCard;
        };

//-----------------------------------------------------------------------------

        /**
         * one "* belfem:" extension directive ( plan §5, Option A ):
         * superconductor, timed switch, per-instance BDF order
         */
        struct NetlistDirective
        {
            string                  mKind;    // case-folded ( "order" )
            Cell< string >          mArgs;    // positional tokens
            Map< string, string >   mKwargs;
            index_t                 mLine = 0;
            string                  mCard;
        };

//-----------------------------------------------------------------------------

        /**
         * Lexes an ngspice netlist into the intermediate representation the
         * NgspiceCircuitFactory consumes.
         *
         * The first line is always consumed as the title. Full-line '*' comments and
         * end-of-line comments starting with ';', '$' or token-leading '//' are stripped.
         * PSpice decks that use '$' as an ordinary character are unsupported.
         * Leading '+' continues a card across blank and comment lines. A single-line
         * '* belfem:' directive is recognized before comment stripping, allows whitespace
         * before the colon, and completes the pending card and its continuation chain.
         * Parentheses and commas become spaces. Whitespace around '=' is removed, and
         * identifiers are case-folded. Node names are kept in first-appearance order for
         * restart, including names introduced by a directive's n+/n- keys.
         * End of file or a standalone ".end" terminates the deck. Trailing tokens on
         * ".end" are errors. Lines after ".end" are ignored.
         *
         * Element cards are limited to R, C, L, V, I and D, with at least two nodes.
         * Use "* belfem: switch" for timed switches. Control cards are limited to
         * ".model", ".tran" and ".end". A continuation requires a pending card.
         * These errors report the source, line and card. A deck with no element cards
         * is rejected with a source-only diagnostic. The factory owns card semantics.
         */
        class NetlistParser
        {
            string                    mSource;  // path or "<memory>", for errors
            string                    mTitle;
            Cell< NetlistElement >    mElements;
            Cell< NetlistModel >      mModels;
            Cell< NetlistControl >    mControls;
            Cell< NetlistDirective >  mDirectives;
            Cell< string >            mNodeNames; // first appearance, folded
            bool                      mHasEnd = false;

//-----------------------------------------------------------------------------
        public:
//-----------------------------------------------------------------------------

            /**
             * lex a netlist file from disk
             */
            NetlistParser( const string & aPath );

            /**
             * lex an in-memory netlist ( unit tests ); aLines are the
             * physical lines including the title line
             */
            NetlistParser( const Cell< string > & aLines,
                           const string & aSource = "<memory>" );

            ~NetlistParser() = default;

//-----------------------------------------------------------------------------

            const string &
            title() const
            {
                return mTitle;
            }

            /**
             * the path or "<memory>" label errors are reported under
             */
            const string &
            source() const
            {
                return mSource;
            }

            const Cell< NetlistElement > &
            elements() const
            {
                return mElements;
            }

            const Cell< NetlistModel > &
            models() const
            {
                return mModels;
            }

            const Cell< NetlistControl > &
            controls() const
            {
                return mControls;
            }

            const Cell< NetlistDirective > &
            directives() const
            {
                return mDirectives;
            }

            /**
             * distinct node names in order of first appearance -- the
             * factory's packing order ( ground moves to the last index
             * there, not here )
             */
            const Cell< string > &
            node_names() const
            {
                return mNodeNames;
            }

            /**
             * true if the deck carried an explicit .end
             */
            bool
            has_end() const
            {
                return mHasEnd;
            }

//-----------------------------------------------------------------------------
        private:
//-----------------------------------------------------------------------------

            void
            parse( const Cell< string > & aLines );

            //! strip ';', '$' and token-leading '//' comments from one line
            string
            strip_eol_comment( const string & aLine ) const;

            //! classify and store one joined logical card
            void
            classify_card( const string & aCard,
                           const index_t aLine );

            void
            classify_control_card( const Cell< string > & aTokens,
                                   const string & aCard,
                                   const index_t aLine );

            void
            classify_element_card( const Cell< string > & aTokens,
                                   const string & aCard,
                                   const index_t aLine );

            void
            parse_directive( const string & aPayload,
                             const index_t aLine );

            //! '('/')'/',' to spaces, drop whitespace around '=', fold case,
            //! then whitespace-tokenize
            void
            tokenize( const string & aCard,
                      Cell< string > & aTokens ) const;

            //! split one "key=value" token into aKwargs; hard-errors on a
            //! missing key or value, a second '=' in the value, and a
            //! duplicate key ( last-wins would be silent )
            void
            store_kwarg( const string & aToken,
                         const string & aCard,
                         const index_t aLine,
                         Map< string, string > & aKwargs ) const;

            //! register a node name if it has not appeared yet
            void
            collect_node( const string & aName );

//-----------------------------------------------------------------------------
        };

//-----------------------------------------------------------------------------
    }
}

#endif //BELFEM_CL_NETLISTPARSER_HPP
