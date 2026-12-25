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

#ifndef BELFEM_FN_MESH_CONFIG_TAG_HPP
#define BELFEM_FN_MESH_CONFIG_TAG_HPP

#include <cstdio>
#include <algorithm>
#include <string>

#include "typedefs.hpp"
#include "cl_Cell.hpp"
// cl_Input_Section.hpp declares Vector< id_t > without including it, so this
// header must come first for this file to be includable on its own
#include "cl_Vector.hpp"
#include "stringtools.hpp"
#include "cl_InputFile.hpp"
#include "fn_FEM_ghost_switch.hpp"
#include "fn_coating_trace.hpp"
#include "cl_Input_Section.hpp"

namespace belfem
{
    namespace fem
    {
    namespace maxwell
    {
//------------------------------------------------------------------------------

        /**
         * The mesh configuration tag covers cuts, thin-shell layers, edge-coating walls, and
         * periodicity. Cache reuse also checks Mesh::checksum() for base mesh coordinates and
         * connectivity.
         *
         * Solver settings, timestepping, tolerances, output, and boundary-condition amplitudes
         * can change without invalidating the cache. Terminal IDs feed cut construction.
         * The thin-shell ghost switch (`nonlinear magnetic { nitsche ghost penalty { eta } }`)
         * determines whether layer interfaces carry duplicate degrees of freedom.
         *
         * The tag covers material labels. Adding or removing `rho` inside a material definition
         * can change thin-shell node duplication without changing the tag.
         *
         * FNV-1a over fixed-precision text avoids library-dependent std::hash results,
         * byte order, and rounding differences. The tag must agree for 100 µm and 0.1 mm.
         */

//------------------------------------------------------------------------------

        /**
         * FNV-1a, 64 bit. A defined byte algorithm: identical text yields an
         * identical value on every compiler, library and platform.
         */
        inline uint64_t
        mesh_config_hash( const string & aText )
        {
            uint64_t tHash = 0xcbf29ce484222325ULL ;

            for ( const char tChar : aText )
            {
                tHash ^= static_cast< uint64_t >(
                        static_cast< unsigned char >( tChar ) );
                tHash *= 0x100000001b3ULL ;
            }

            return tHash ;
        }

//------------------------------------------------------------------------------

        namespace config_tag
        {
            /**
             * The whole-word filter keeps ID lists ("1,3,5") and ranges ("1:3") as strings.
             * Passing them to to_real() would stop at the first separator and collapse both to 1.
             */
            inline bool
            looks_numeric( const string & aWord )
            {
                if ( aWord.size() == 0 ) return false ;

                bool tHasDigit = false ;

                for ( const char tChar : aWord )
                {
                    if ( tChar >= '0' && tChar <= '9' )
                    {
                        tHasDigit = true ;
                    }
                    else if ( tChar != '+' && tChar != '-' && tChar != '.'
                           && tChar != 'e' && tChar != 'E' )
                    {
                        return false ;
                    }
                }

                return tHasDigit ;
            }

//------------------------------------------------------------------------------

            /**
             * Canonical form of one input value. A quantity with a unit becomes
             * its SI magnitude, so 100 um and 0.1 mm compare equal; anything else
             * is lower-cased and whitespace-collapsed. Twelve significant digits
             * absorb unit-conversion round-off while still separating any value a
             * user would type.
             */
            inline string
            value_to_canonical( const string & aString )
            {
                Cell< string > tWords = string_to_words( aString );

                if ( tWords.size() == 0 ) return "" ;

                // a number, optionally followed by a unit
                if ( tWords.size() <= 2 && looks_numeric( tWords( 0 ) ) )
                {
                    real tValue = to_real( tWords( 0 ) );

                    if ( tWords.size() == 2 )
                    {
                        // scale into SI; unit_to_si returns 1.0 for anything it
                        // does not recognize, which is the identity we want here
                        tValue *= unit_to_si( tWords( 1 ) ).first ;
                    }

                    char tBuffer[ 32 ];
                    std::snprintf( tBuffer, sizeof( tBuffer ), "%.12g", tValue );
                    return string( tBuffer );
                }

                // not a quantity: join the words so spacing cannot matter
                string tResult = string_to_lower( tWords( 0 ) );
                for ( index_t k = 1 ; k < tWords.size() ; ++k )
                {
                    tResult += " " + string_to_lower( tWords( k ) );
                }

                // fold the boolean spellings onto one form, so "edge coating :
                // on" and "... : true" are one configuration rather than two
                // tags. The NUMERIC spellings are deliberately left alone: "1"
                // is also a perfectly good entity id, and mapping it to "true"
                // would let an id collide with a flag
                if ( tResult == "on" || tResult == "true" || tResult == "yes" )
                {
                    return "true" ;
                }
                if ( tResult == "off" || tResult == "false" || tResult == "no" )
                {
                    return "false" ;
                }

                return tResult ;
            }

//------------------------------------------------------------------------------

            /**
             * Emit every key of a section, then recurse into its subsections.
             * Enumerating keys rather than naming them keeps a newly added
             * topology key inside the tag automatically.
             */
            inline void
            collect_section(
                    const input::Section * aSection,
                    const string         & aPath,
                    Cell< string >       & aLines,
                    const index_t          aIndex = 0 )
            {
                // see collect_terminals: the index keeps same-type siblings apart
                const string tPath = aPath + "/" + string_to_lower( aSection->type() )
                                   + ":" + string_to_lower( aSection->label() )
                                   + "[" + std::to_string( aIndex ) + "]" ;

                for ( index_t k = 0 ; k < aSection->num_keys() ; ++k )
                {
                    const string & tKey = aSection->key( k );

                    aLines.push( tPath + "." + string_to_lower( tKey ) + " = "
                                 + value_to_canonical( aSection->get_string( tKey ) ) );
                }

                for ( index_t k = 0 ; k < aSection->num_sections() ; ++k )
                {
                    collect_section( aSection->section( k ), tPath, aLines, k );
                }
            }

//------------------------------------------------------------------------------

            inline bool
            has_edge_coating( const input::Section * aSection )
            {
                if ( aSection->key_exists( "edge coating" ) && aSection->get_bool( "edge coating" ) )
                {
                    return true ;
                }
                for ( index_t k = 0 ; k < aSection->num_sections() ; ++k )
                {
                    if ( has_edge_coating( aSection->section( k ) ) ) return true ;
                }
                return false ;
            }

//------------------------------------------------------------------------------

            /**
             * Collect the current-injection domains from a section tree. The search covers
             * `boundary conditions/current`, nested `boundary conditions/maxwell`, and
             * `circuit` input curves whose terminal pairs feed the same cut terminal list.
             * Amplitude, period and waveform stay out so excitation can be retuned against a cached
             * mesh.
             */
            inline void
            collect_terminals(
                    const input::Section * aSection,
                    const string         & aPath,
                    Cell< string >       & aLines,
                    const index_t          aIndex = 0 )
            {
                // the index disambiguates same-type siblings: two unlabelled
                // `terminal pair` sections would otherwise share a path, and
                // swapping ids BETWEEN them would leave the line set - and the
                // tag - unchanged. Order sensitivity is the safe trade here:
                // reordering costs a rebuild, a collision would cost a stale mesh
                const string tPath = aPath + "/" + string_to_lower( aSection->type() )
                                   + ":" + string_to_lower( aSection->label() )
                                   + "[" + std::to_string( aIndex ) + "]" ;

                for ( index_t k = 0 ; k < aSection->num_keys() ; ++k )
                {
                    const string tKey = string_to_lower( aSection->key( k ) );

                    // both spellings are in use: helix writes "input terminals",
                    // corc and the circuit decks write "input curves"
                    if ( tKey.find( "terminal" ) == string::npos
                      && tKey.find( "curve" )    == string::npos ) continue ;

                    aLines.push( tPath + "." + tKey + " = "
                                 + value_to_canonical(
                                         aSection->get_string( aSection->key( k ) ) ) );
                }

                for ( index_t k = 0 ; k < aSection->num_sections() ; ++k )
                {
                    collect_terminals( aSection->section( k ), tPath, aLines, k );
                }
            }

//------------------------------------------------------------------------------

            /**
             * The layer stack of one thin shell. Parsed from the raw buffer, not
             * from the key API: read_thin_shell_data() word-splits these lines,
             * so a key-based walk would miss the thicknesses entirely.
             */
            inline void
            collect_layers(
                    const input::Section * aSection,
                    Cell< string >       & aLines )
            {
                const string tPath = "layers:" + string_to_lower( aSection->label() );

                const Cell< string > & tBuffer = aSection->buffer();

                index_t tCount = 0 ;

                for ( index_t k = aSection->start() ; k < aSection->end() ; ++k )
                {
                    Cell< string > tWords = string_to_words( tBuffer( k ) );

                    // material <sep> thickness unit
                    if ( tWords.size() < 4 ) continue ;

                    real tThickness = to_real( tWords( 2 ) )
                                    * unit_to_si( tWords( 3 ) ).first ;

                    char tBuf[ 32 ];
                    std::snprintf( tBuf, sizeof( tBuf ), "%.12g", tThickness );

                    aLines.push( tPath + ".layer[" + std::to_string( tCount ) + "].material = "
                                 + string_to_lower( tWords( 0 ) ) );
                    aLines.push( tPath + ".layer[" + std::to_string( tCount ) + "].thickness = "
                                 + string( tBuf ) );
                    ++tCount ;
                }

                // the layer COUNT is itself mesh-defining: it sets how many layer
                // blocks are built
                aLines.push( tPath + ".count = " + std::to_string( tCount ) );
            }
        }

//------------------------------------------------------------------------------

        /**
         * The canonical text behind the tag. Stored in the .bfm next to the tag
         * so a mismatch can show WHICH setting changed instead of only reporting
         * that two numbers differ.
         *
         * Lines are sorted, so neither the order of sections in the deck nor the
         * iteration order of any container can change the result.
         */
        inline string
        mesh_config_text( const InputFile & aInputFile )
        {
            Cell< string > tLines ;

            // -- topology: domain types, thin shells and their sidesets, edge
            //    coating, periodic source/target, curves
            if ( aInputFile.section_exists( "topology" ) )
            {
                config_tag::collect_section(
                        aInputFile.section( "topology" ), "", tLines );
            }

            // -- homology: the cut algorithm changes the cuts baked into the file
            if ( aInputFile.section_exists( "homology" ) )
            {
                const input::Section * tSection = aInputFile.section( "homology" );

                if ( tSection->key_exists( "algorithm" ) )
                {
                    tLines.push( "homology.algorithm = " + config_tag::value_to_canonical(
                            tSection->get_string( "algorithm" ) ) );
                }
            }

            // -- terminal ids that feed the cuts. Both the boundary-condition
            //    tree and the circuit tree, recursively: a deck can put its
            //    cut-defining ids in either ( examples/tapestack_circuit has them ONLY
            //    under `circuit` ). Amplitudes and waveforms stay out
            if ( aInputFile.section_exists( "boundary conditions" ) )
            {
                config_tag::collect_terminals(
                        aInputFile.section( "boundary conditions" ), "", tLines );
            }

            if ( aInputFile.section_exists( "circuit" ) )
            {
                config_tag::collect_terminals(
                        aInputFile.section( "circuit" ), "", tLines );
            }

            // -- layer stacks, matched to a thin shell by label
            bool tHaveLayers = false ;
            for ( index_t k = 0 ; k < aInputFile.num_sections() ; ++k )
            {
                const input::Section * tSection = aInputFile.section( k );

                if ( string_to_lower( tSection->type() ) == "layers" )
                {
                    tHaveLayers = true ;
                    config_tag::collect_layers( tSection, tLines );
                }
            }

            // -- the ONE solver-section setting that changes the discretization:
            //    whether layer interfaces get duplicate dofs and ghost facets.
            //    A cache without it misses and is rebuilt.
            tLines.push( string( "thinshell.ghost = " )
                         + ( fem::ghost_facets_requested( aInputFile ) ? "on" : "off" ) );

            // -- the layers of a periodic thin shell are tied over the period.
            //    A cache without the line holds free layers and is rebuilt
            if (    tHaveLayers && aInputFile.section_exists( "topology" )
                 && aInputFile.section( "topology" )->section_exists( "periodic" ) )
            {
                tLines.push( "periodic.thinshell = tied" );
            }

            // -- the text does not know which material is a buffer, so every layered deck gets it
            if ( tHaveLayers )
            {
                tLines.push( "buffer.rim = closed" );
            }

            // -- a coated tape without this line has free outer edges
            if (    mesh::tie_coating_trace() && aInputFile.section_exists( "topology" )
                 && config_tag::has_edge_coating( aInputFile.section( "topology" ) ) )
            {
                tLines.push( "coating.outer = tied" );
            }

            // sort so deck order cannot change the tag
            std::sort( tLines.vector_data().begin(), tLines.vector_data().end() );

            string tText ;
            for ( const string & tLine : tLines )
            {
                tText += tLine + "\n" ;
            }

            return tText ;
        }

//------------------------------------------------------------------------------

        /**
         * Convenience: the tag of an input file.
         */
        inline uint64_t
        mesh_config_tag( const InputFile & aInputFile )
        {
            return mesh_config_hash( mesh_config_text( aInputFile ) );
        }

//------------------------------------------------------------------------------
    }
    }
}
#endif //BELFEM_FN_MESH_CONFIG_TAG_HPP
