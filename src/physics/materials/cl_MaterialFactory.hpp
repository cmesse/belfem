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

#ifndef CL_MATERIALFACTORY_HPP
#define CL_MATERIALFACTORY_HPP

#include "cl_Material.hpp"
#include "cl_BhCurve.hpp"
#include "cl_JcFunction.hpp"
#include "cl_Input_Section.hpp"

namespace belfem
{
//------------------------------------------------------------------------------

    /**
     * @brief Factory class for creating material objects and associated property functions
     *
     * The material takes ownership of curves and functions assigned with set_bh_curve(),
     * load_bh_curve(), set_jc_function(), or set_n_function().
     * The create_*() methods only create the objects. Use load_bh_curve() to install
     * a B-H curve for evaluation. set_bh_curve() only stores the pointer.
     * The input-section constructor does this wiring for you.
     * Constant Jc or n values are stored directly in the material.
     *
     * @ingroup grp_physics_materials
     * @see @ref physics_materials_materials_usage_guide
     */
    class MaterialFactory
    {

        Map < string ,Material * > mMaterialsMap ; //the material map, with labels as keys

        // the body of the input-section constructor; the constructor frees
        // the map if it throws
        void
        create_materials( const input::Section * aSection, const bool aBuildTables );
//------------------------------------------------------------------------------
    public:
//------------------------------------------------------------------------------

        MaterialFactory() = default;

        /**
         * @brief Build every material a 'materials' deck section defines
         *
         * @param aBuildTables build the rho database on construction; off writes no database
         *                     to the cwd, the temperature splines are built either way
         */
        MaterialFactory( const input::Section * aSection,
                         const bool aBuildTables = true );

        ~MaterialFactory() = default;

//------------------------------------------------------------------------------

        /**
         * @brief Create a material by label
         *
         * Supported labels (aliases in parentheses):
         * - PureMetal: aluminum (aluminium, al), chromium (cr), iron (ferro, fe),
         *   nickel (ni), copper (cu), silver (ag), indium (in), tin (sn), lead (pb)
         * - LookupAlloy: hastelloyc276 (hastelloy)
         * - HTS: ybco
         * - NonMetal: magnesia (mgo, buffer)
         * - Alloy (typed PureMetal): compositions of the form <Element><percentage>...,
         *   e.g. Sn40Pb60
         *
         * @param aLabel       Case-insensitive material label
         * @param aRRR         Residual resistivity ratio. NaN keeps the built-in default
         *                     where applicable. Compositions require a ratio greater than 1
         *                     in the label or in aRRR.
         * @param aBuildTables Flag to enable field-dependent lookup tables on construction
         * @return Pointer to created material (caller owns the material)
         *
         * An unrecognized label fails with BELFEM_ERROR.
         */
        Material *
        create_material( const string & aLabel,
                         const real aRRR = BELFEM_QUIET_NAN,
                         const bool aBuildTables = true );

//------------------------------------------------------------------------------

        enum class BuiltinKind
        {
            Iron,       //!< an iron alias: iron, ferro, fe
            OtherKnown, //!< any other alias, or an alloy formula of pure metals
            Unknown     //!< a name create_material() cannot resolve to either
        };

        /**
         * @brief Classify a builtin name the way create_material() resolves it ( case-insensitive )
         *
         * An alloy formula is known only if its labels are pure-metal aliases ( at least one ) and
         * the rrr token, so aisi305 is Unknown though create_material() hands it to Alloy.
         */
        static BuiltinKind
        builtin_kind( const string & aName );

        /**
         * @brief Whether a 'builtin' value may stand beside a b-h curve ( case-insensitive )
         *
         * Passes the valueless marker, an iron alias or an unknown name; refuses a known
         * non-iron builtin or pure-metal formula, since the curve always builds an iron.
         */
        static bool
        curve_tolerates_builtin( const string & aValue );

        /**
         * @brief Whether a name is an alias of a builtin pure metal
         *
         * Case-insensitive. An alloy formula is not a pure metal, though create_material()
         * types it PureMetal.
         */
        static bool
        is_pure_metal_label( const string & aLabel );

//------------------------------------------------------------------------------

        void
        print_material_list( std::ostream & aStream );

//------------------------------------------------------------------------------

        /**
         * @brief Create a user-defined material from shared library
         * @param aLibraryPath Library path resolved through material::data_file(), with the run
         *                     directory first and the configured data root's material directory
         * next
         * @param aLabel       Material label in `extern "C" void <aLabel>_init(Material* mat)`
         * @return Caller-owned material
         *
         * Unresolved paths pass unchanged to dlopen, which can search $LD_LIBRARY_PATH for bare
         * names.
         * BELFEM_ERROR is raised if the library cannot be loaded or the init function is missing.
         */
        Material *
        create_material( const string & aLibraryPath, const string & aLabel );

//------------------------------------------------------------------------------

        Map <string, Material *> &
        materials();

//------------------------------------------------------------------------------

        /**
         * @brief Create a B-H curve from file for ferromagnetic materials
         * @param aPath B-H curve data file resolved through material::data_file(), with the run
         *              directory first and the configured data root's material directory next
         * @return Caller-owned curve until ownership transfers through material->load_bh_curve()
         */
        material::BhCurve *
        create_bh_curve( const string & aPath, const string & aLabel );

//------------------------------------------------------------------------------

        /**
         * @brief Create a Jc function using the modified Kim analytical model
         *
         * Creates a critical current density function for superconductors using
         * the modified Kim model. This is an analytical model suitable for
         * quick calculations when experimental data is not available.
         *
         * The modified Kim model expresses Jc as a function of magnetic field.
         *
         * IMPORTANT: This function only CREATES the Jc function. You must manually
         * assign it to a material using material->set_jc_function() or
         * material->set_n_function(). Once assigned, the material takes ownership
         * and will delete the function.
         *
         * @param aJc0 Critical current density at zero field [A/m²]
         * @param aB   Characteristic field scale B0 [T]
         * @param aBc  Anisotropy parameter k² (dimensionless)
         * @param aK   Field-dependence exponent α (dimensionless)
         * @return Pointer to created Jc function (ownership transfers to material upon assignment)
         *
         * Example:
         * @code
         * MaterialFactory factory;
         * Material* ybco = factory.create_material("YBCO");
         *
         * // Create Jc function using modified Kim model
         * real jc0 = 1e9;    // A/m²
         * real B0 = 5.0;     // T
         * real k2 = 0.5;     // anisotropy k², dimensionless
         * real alpha = 2.0;  // exponent
         * material::JcFunction* jc = factory.create_jc_function(jc0, B0, k2, alpha);
         *
         * // Assign to material (material now owns jc)
         * ybco->set_jc_function(jc);
         * @endcode
         */
        material::JcFunction *
        create_jc_function( const real aJc0, const real aB, const real aBc, const real aK );

//------------------------------------------------------------------------------

        /**
         * @brief Create a Jc (or n) function from database file
         * @param aPath  Database for critical current density Jc(B, angle, T) or power law exponent
         *               n(B, angle, T), resolved through material::data_file() in the run directory
         *               first and the configured data root's material directory next
         * @param aLabel Database label ("jc" for Jc, "n" for n)
         * @return Caller-owned function until transfer through set_jc_function() or
         *         set_n_function()
         *
         * For constant Jc or n, store the value directly in the material using set_constant().
         */
        material::JcFunction *
        create_jc_function( const string & aPath, const string & aLabel );

//------------------------------------------------------------------------------

        /**
         * refuse any key or subsection the resolved material shape does not
         * read
         *
         * A material section selects exactly one shape -- a b-h curve, a
         * builtin, or a plugin -- and each shape consumes a different set of
         * keys. Everything else used to be dropped without a word, so a
         * misspelled key, a key belonging to another shape, or a constant
         * that lost to a file all behaved as if the deck had never mentioned
         * them.
         *
         * This is an ALLOW-LIST rather than a record of what happened to be
         * read, because the two are not the same predicate: `RRR` on a ybco
         * IS read here and then dropped by the constructor, so only an
         * explicit per-shape contract catches it.
         *
         * @param aSection   the material section, or one of its subsections
         * @param aLabel     material name, for the error message
         * @param aShape     shape name, for the error message
         * @param aKeys      keys this shape reads
         * @param aSections  subsection types this shape enters
         */
        void
        check_unused_input(
                const input::Section * aSection,
                const string         & aLabel,
                const string         & aShape,
                const Cell< string > & aKeys,
                const Cell< string > & aSections );

//------------------------------------------------------------------------------
    };

    inline Map <string, Material *> &
    MaterialFactory::materials()
    {
        return mMaterialsMap ;
    }

//------------------------------------------------------------------------------
}
#endif //CL_MATERIALFACTORY_HPP
