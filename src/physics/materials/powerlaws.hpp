/*
 * BELFEM -- The Berkeley Lab Finite Element Framework
 * Copyright (c) 2026, The Regents of the University of California, through
 * Lawrence Berkeley National Laboratory (subject to receipt of any required
 * approvals from the U.S. Dept. of Energy).  All rights reserved.
 *
 * Developers: Christian Messe, Gregory Giard
 * 
 * See the top-level LICENSE file for the complete license and disclaimer.
 */

/**
 * \file powerlaws.hpp
 * \brief Inline E–J resistivity models for high-temperature superconducting materials
 *        and their Jacobians.
 *
 * Material::rho_riva() uses the same parallel model as Material::rho_powerlaw(),
 * made total over the full critical current density and exponent table range (Riva 2021).
 *
 * \section powerlaws_refs References
 * - Rhyner 1993, Physica C 212, pp. 292–300 (E–J power law).
 * - C. P. Plummer and J. E. Evetts, IEEE Trans. Magn. 23 (2) (1987), pp. 1179–1182 (n-value).
 * - Messe et al. 2023, 10.1088/1361-6668/acf7f9, Sec. 2.6 (material database) and Sec. 2.7
 *   (convergence strategy).
 */

#ifndef BELFEM_POWERLAWS_HPP
#define BELFEM_POWERLAWS_HPP

#include "cl_Material.hpp"

namespace belfem
{
//------------------------------------------------------------------------------
// Bezier root shared by the piecewise value and its tangents
//------------------------------------------------------------------------------

    inline real
    Material::piecewise_bezier_sqrt( const real a, const real b, const real c )
    {
        real d = b * b + a * c ;

        // coincident knots leave roundoff a few ulps below zero; a NaN passes both tests
        BELFEM_ASSERT( ! ( d < -BELFEM_EPSILON * ( b * b + 1.0 ) ),
            "Piecewise power law: Bezier discriminant %g below the roundoff band", ( double ) d ) ;

        return std::sqrt( d < 0.0 ? 0.0 : d ) ;
    }

    inline real
    Material::piecewise_fixed_slope( const real normJ, const real j1, const real rho1 ) const
    {
        return rho1 * std::pow( normJ / j1, mNff ) ;
    }

//------------------------------------------------------------------------------
// Power-law resistivity model
//------------------------------------------------------------------------------

    inline real
    Material::jc_eval( const real T, const real normB, const real angleNxB ) const
    {
        return ( mJcFunction != nullptr )
            ? ( mJcFunction->depends_on( material::JcParameter::T )
                ? mJcFunction->eval( normB, angleNxB, T )
                : mJcFunction->eval( normB, angleNxB ) )
            : this->constant_property( MaterialProperty::jc ) ;
    }

    inline real
    Material::n_eval_raw( const real T, const real normB, const real angleNxB ) const
    {
        return ( mNFunction != nullptr )
            ? ( mNFunction->depends_on( material::JcParameter::T )
                ? mNFunction->eval( normB, angleNxB, T )
                : mNFunction->eval( normB, angleNxB ) )
            : this->constant_property( MaterialProperty::n ) ;
    }

    inline real
    Material::n_eval( const real T, const real normB, const real angleNxB ) const
    {
        // Ohmic floor: below n = 1 the raw law is sub-ohmic; dn_eval_dB/dT
        // return 0 while the floor binds.
        return std::max( this->n_eval_raw( T, normB, angleNxB ), 1.0 ) ;
    }

    // No function attached: constant value, derivative exactly zero.

    inline real
    Material::djc_eval_dB( const real T, const real normB, const real angleNxB ) const
    {
        return ( mJcFunction != nullptr )
            ? mJcFunction->deval_dB( normB, angleNxB, T )
            : 0.0 ;
    }

    inline real
    Material::dn_eval_dB( const real T, const real normB, const real angleNxB ) const
    {
        if ( mNFunction == nullptr ) return 0.0 ;

        // n_eval clamps at 1; the clamped law is locally constant there
        if ( ! ( this->n_eval_raw( T, normB, angleNxB ) > 1.0 ) ) return 0.0 ;

        return mNFunction->deval_dB( normB, angleNxB, T ) ;
    }

    // A UserDefined function without deval_dT() falls back to 0.0.

    inline real
    Material::djc_eval_dT( const real T, const real normB, const real angleNxB ) const
    {
        return ( mJcFunction != nullptr )
            ? mJcFunction->deval_dT( normB, angleNxB, T )
            : 0.0 ;
    }

    inline real
    Material::dn_eval_dT( const real T, const real normB, const real angleNxB ) const
    {
        if ( mNFunction == nullptr ) return 0.0 ;

        // n_eval clamps at 1; the clamped law is locally constant there
        if ( ! ( this->n_eval_raw( T, normB, angleNxB ) > 1.0 ) ) return 0.0 ;

        return mNFunction->deval_dT( normB, angleNxB, T ) ;
    }

    /**
     * \brief Effective resistivity from the E–J power law (Rhyner 1993),
     *        parallel-combined with the normal-state resistivity.
     *
     * \f[
     *     \rho_{PL}(J) \;=\; \frac{E_c}{J_c}\left(\frac{|J|}{J_c}\right)^{n-1},
     * \f]
     * The critical-field criterion \f$E_c\f$ is typically \f$10^{-4}\f$ V/m.
     * \f[
     *     \rho_{eff}(J) \;=\;
     *       \left(\frac{1}{\rho_n} + \frac{1}{\rho_{PL}}\right)^{-1}.
     * \f]
     * \f$\rho_{PL}\f$ is floored at mRhoMin, which is zero by default. A positive floor
     * requires zeroing the derivative in drho_powerlaw_dJ while the floor binds.
     * \f$J_c\f$ and \f$n\f$ are constants set via Material::set_constant, and
     * \f$\rho_n\f$ is evaluated at the global bulk temperature gTbulk.
     *
     * \param normJ  current-density magnitude \f$|J|\f$ [A/m²]
     * \return       effective electric resistivity [Ω·m]
     *
     * \see Rhyner, Physica C 212 (1993) 292–300.
     * \see Messe et al., Supercond. Sci. Technol. 36 (2023) 114001, Sec. 2.6.
     */
    inline real
    Material::rho_powerlaw( const real normJ  ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

    /**
     * \overload
     * Constant \f$J_c\f$ / \f$n\f$ with spatially-dependent defect modulation
     * \f$J_c \rightarrow J_c \cdot d(x,y,z,t)\f$.
     */
    inline real
    Material::rho_powerlaw( const real normJ, const real x, const real y, const real z, const real t  ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc )*((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

    /**
     * \overload
     * Field-dependent critical current: \f$J_c = J_c(|B|, \angle(n,B))\f$
     * supplied via mJcFunction. \f$n\f$ remains a constant.
     */
    inline real
    Material::rho_powerlaw( const real normJ, const real normB, const real angleNxB  ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;


        BELFEM_ASSERT(
            mJcFunction->depends_on( material::JcParameter::normB ) &&
            mJcFunction->depends_on( material::JcParameter::angleNxB ) &&
            ! mJcFunction->depends_on( material::JcParameter::T ), "wrong powerlaw for material %s", mLabel.c_str() );


        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle)\f$ with spatial defect modulation.
     */
    inline real
    Material::rho_powerlaw( const real normJ, const real normB, const real angleNxB, const real x, const real y, const real z, const real t  ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;


        BELFEM_ASSERT(
            mJcFunction->depends_on( material::JcParameter::normB ) &&
            mJcFunction->depends_on( material::JcParameter::angleNxB ) &&
            ! mJcFunction->depends_on( material::JcParameter::T ), "wrong powerlaw for material %s", mLabel.c_str() );


        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB )*((this->mDefectFunction) (x,y,z,t)) ; ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

    /**
     * \overload
     * Fully field- and temperature-dependent variant:
     * \f$J_c = J_c(|B|, \angle, T)\f$ and \f$n = n(|B|, \angle, T)\f$,
     * both supplied via mJcFunction / mNFunction. \f$\rho_n\f$ is evaluated
     * at the local temperature \p T (not gTbulk).
     */
    inline real
    Material::rho_powerlaw( const real normJ, const real T, const real normB, const real angleNxB  ) const
    {
        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

    /**
     * \overload
     * Fully \f$(|B|, \angle, T)\f$-dependent variant with spatial defect
     * modulation applied to \f$J_c\f$.
     */
    inline real
    Material::rho_powerlaw( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t  ) const
    {
        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

    /**
     * \overload
     * \f$J_c(T)\f$ and \f$n(T)\f$ are obtained from the user-supplied callbacks
     * Material::jc_custom() and Material::n_custom() without going through a JcFunction.
     */
    inline real
    Material::rho_powerlaw( const real normJ, const real T  ) const
    {

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) ;
        real  n = this->n_custom( T ) ;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

    /**
     * \overload
     * Temperature-only custom-callback variant with spatial defect modulation.
     */
    inline real
    Material::rho_powerlaw( const real normJ, const real T, const real x, const real y, const real z, const real t  ) const
    {
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_custom( T ) ;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        return 1.0/((1.0/rhon) + (1.0/rhoPL)) ;
    }

//------------------------------------------------------------------------------
// Three-regime piecewise resistivity model
//------------------------------------------------------------------------------

    /**
     * \brief Three-regime resistivity (power law / flux-flow / normal) with a
     *        Bezier or straight transition in log–log space.
     *
     * The power law is floored at mRhoMin up to \f$J_1 = J_c 10^{2.5/n}\f$, independent of mD.
     * The quadratic Bezier curve connects \f$(\log J_1,\log\rho_1)\f$ to
     * \f$(\log J_3,\log\rho_n)\f$, with middle control point \f$(\log J_2,\log\rho_n)\f$.
     * Here \f$\rho_1\f$ is the floored power-law value at \f$J_1\f$,
     * \f$J_2 = J_1(\rho_n/\rho_1)^{1/(n-1)}\f$, and
     * \f$J_3 = J_1(\rho_n/\rho_1)^{1/N_{ff}}\f$. mNff (default 3) controls the flux-flow slope.
     * Above \f$J_3\f$ or the assumed critical temperature \f$T_{crit}\f$, only \f$\rho_n\f$ is
     * returned.
     * This extension complements the Rhyner power law (Messe et al. 2023, Sec. 2.6).
     *
     * \param normJ  current-density magnitude \f$|J|\f$ [A/m²]
     * \return       effective electric resistivity [Ω·m]
     *
     * \pre  \f$J_c > 0\f$ and \f$n > 1\f$ (checked in debug mode).
     * \pre  The Bezier coefficient \f$a = \log J_1 - 2\log J_2 + \log J_3\f$ must be nonzero
     *       (checked against BELFEM_EPSILON in debug mode for the flux-flow branch).
     *
     * For \f$n - 1 < N_{ff}\f$ the curve would pass \f$J_3\f$ and turn back; the straight line
     * \f$\rho_1 (J/J_1)^{N_{ff}}\f$ between the same end points replaces it.
     */
    inline real
    Material::rho_piecewise( const real normJ  ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) ) // (assumed critical temperature)
        {
            return rhon ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

    /**
     * \overload
     * Constant \f$J_c\f$ / \f$n\f$ with spatially-dependent defect modulation
     * \f$J_c \rightarrow J_c \cdot d(x,y,z,t)\f$.
     */
    inline real
    Material::rho_piecewise( const real normJ, const real x, const real y, const real z, const real t  ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) )
        {
            return rhon ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc )*((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle)\f$ via mJcFunction; \f$n\f$ remains constant.
     */
    inline real
    Material::rho_piecewise( const real normJ, const real normB, const real angleNxB  ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;


        BELFEM_ASSERT(
            mJcFunction->depends_on( material::JcParameter::normB ) &&
            mJcFunction->depends_on( material::JcParameter::angleNxB ) &&
            ! mJcFunction->depends_on( material::JcParameter::T ), "wrong powerlaw for material %s", mLabel.c_str() );

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) )
        {
            return rhon ;
        }


        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle)\f$ with spatial defect modulation.
     */
    inline real
    Material::rho_piecewise( const real normJ, const real normB, const real angleNxB, const real x, const real y, const real z, const real t  ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;


        BELFEM_ASSERT(
            mJcFunction->depends_on( material::JcParameter::normB ) &&
            mJcFunction->depends_on( material::JcParameter::angleNxB ) &&
            ! mJcFunction->depends_on( material::JcParameter::T ), "wrong powerlaw for material %s", mLabel.c_str() );

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) )
        {
            return rhon ;
        }


        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB )*((this->mDefectFunction) (x,y,z,t)) ; ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

    /**
     * \overload
     * Fully \f$(|B|, \angle, T)\f$-dependent variant: both \f$J_c\f$ and
     * \f$n\f$ come from JcFunction objects, and \f$\rho_n\f$ is evaluated at
     * the local temperature \p T.
     */
    inline real
    Material::rho_piecewise( const real normJ, const real T, const real normB, const real angleNxB  ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return rhon ;
        }

        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin);

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

    /**
     * \overload
     * Fully \f$(|B|, \angle, T)\f$-dependent variant with spatial defect
     * modulation applied to \f$J_c\f$.
     */
    inline real
    Material::rho_piecewise( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t  ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) ) // (assumed critical temperature)
        {
            return rhon ;
        }

        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

    /**
     * \overload
     * Temperature-only variant: \f$J_c(T)\f$ and \f$n(T)\f$ from the
     * user-supplied callbacks Material::jc_custom() / Material::n_custom().
     */
    inline real
    Material::rho_piecewise( const real normJ, const real T  ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return rhon ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) ;
        real  n = this->n_custom( T ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

    /**
     * \overload
     * Temperature-only custom-callback variant with spatial defect modulation.
     */
    inline real
    Material::rho_piecewise( const real normJ, const real T, const real x, const real y, const real z, const real t  ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) ) // (assumed critical temperature)
        {
            return rhon ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_custom( T ) ;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        //Power law resistivity
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        //Power-law regime
        real j1 = jc * std::pow(10.0,2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            return rhoPL ;
        }

        //Normal regime
        real j3 = j1 * std::pow((rhon/rho1),1.0/(mNff)) ;
        real rho3 = rhon ;

        if ( normJ > j3 )
        {
            return rhon ;
        }

        //Flux-flow regime
        if ( n - 1.0 < mNff )
        {
            return piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow((rhon/rho1),1.0/(n-1.0)) ;
        real rho2 = rhon ;

        //Bezier control points
        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;

        real a = logj1 - 2.0*logj2 + std::log10(j3) ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tParam = ( b + piecewise_bezier_sqrt( a, b, c ) ) / a ;

        real rhoFF = std::pow(10.0,std::log10(rho1)*(1.0-tParam)*(1.0-tParam) + std::log10(rho2)*2.0*(1.0-tParam)*tParam + std::log10(rho3)*tParam*tParam );

        return rhoFF ;
    }

//------------------------------------------------------------------------------
// Function-backed Jc and n accessors
//------------------------------------------------------------------------------

    /**
     * \brief Direct evaluation of the n-value as a function of \f$|B|\f$,
     *        \f$\angle(n,B)\f$ and \f$T\f$.
     *
     * Used by post-processing and by overloads of rho_powerlaw() / rho_piecewise()
     * that take a JcFunction-supplied \f$n(B,\angle,T)\f$; without one it
     * returns constant_property(MaterialProperty::n).
     */
    inline real
    Material::n( const real normB, const real angleNxB, const real T  ) const
    {
        return ( mNFunction != nullptr )
               ? mNFunction->eval( normB, angleNxB, T )
               : this->constant_property( MaterialProperty::n ) ;
    }

    /**
     * \overload
     * Field-dependent \f$n(|B|, \angle(n,B))\f$ without temperature dependence.
     */
    inline real
    Material::n( const real normB, const real angleNxB  ) const
    {
        return ( mNFunction != nullptr )
               ? mNFunction->eval( normB, angleNxB )
               : this->constant_property( MaterialProperty::n ) ;
    }

    /**
     * \brief Direct evaluation of the critical current density \f$J_c(|B|,\angle(n,B),T)\f$.
     *
     * Used by post-processing. Without a JcFunction it returns
     * constant_property(MaterialProperty::jc).
     * The null test is on the function pointer. have(jc) is also true for a constant.
     */
    inline real
    Material::jc( const real B, const real angleNxB, const real T ) const
    {
        // Constants-fallback: when jc was set as a plain constant via the
        // MaterialFactory constants path, mJcFunction is null but
        // constant_property(jc) is valid. See rho_powerlaw(...) for the
        // matching pattern in the assembly path.
        return ( mJcFunction != nullptr )
               ? mJcFunction->eval( B, angleNxB, T )
               : this->constant_property( MaterialProperty::jc ) ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle(n,B))\f$ without temperature dependence.
     */
    inline real
    Material::jc( const real B, const real angleNxB ) const
    {
        // Constants-fallback (see jc(B,angle,T)): have(jc) is true even for a
        // plain-constant jc, where mJcFunction is null.
        return ( mJcFunction != nullptr )
               ? mJcFunction->eval( B, angleNxB )
               : this->constant_property( MaterialProperty::jc ) ;
    }

    /**
     * \overload
     * Variant with spatial defect modulation
     * \f$J_c \rightarrow J_c \cdot d(x,y,z,t)\f$.
     */
    inline real
    Material::jc( const real B, const real angleNxB, const real T, const real x, const real y, const real z, const real t ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr,
            "Material %s does not have a Jc function", mLabel.c_str() ) ;

        return mJcFunction->eval( B, angleNxB, T )*((this->mDefectFunction) (x,y,z,t)) ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle(n,B))\f$ with spatial defect
     * modulation \f$J_c \rightarrow J_c \cdot d(x,y,z,t)\f$.
     */
    inline real
    Material::jc( const real B, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr,
            "Material %s does not have a Jc function", mLabel.c_str() ) ;

        return mJcFunction->eval( B, angleNxB )*((this->mDefectFunction) (x,y,z,t)) ;
    }


//------------------------------------------------------------------------------
// Power-law resistivity derivatives for Newton-Raphson
//------------------------------------------------------------------------------

    /**
     * \brief Analytic Jacobian \f$d\rho_{eff}/dJ\f$ of the power-law model.
     *
     * \f[
     *     \frac{d\rho_{eff}}{dJ}
     *       \;=\; \frac{d\rho_{PL}/dJ}{(1 + \rho_{PL}/\rho_n)^2}, \qquad
     *     \frac{d\rho_{PL}}{dJ}
     *       \;=\; \frac{E_c}{J_c^{2}}\,(n-1)\,\left(\frac{|J|}{J_c}\right)^{n-2}.
     * \f]
     * For \f$|J| < \f$BELFEM_EPSILON the derivative is taken as zero to avoid the
     * \f$0^{n-2}\f$ singularity when \f$n < 2\f$.
     *
     * Needed to drive the nonlinear residual below \f$10^{-11}\f$ (Messe et al. 2023, Sec. 2.7).
     * This overload assumes constant \f$J_c\f$ and \f$n\f$.
     *
     * \param normJ  current-density magnitude \f$|J|\f$ [A/m²]
     * \return       \f$d\rho_{eff}/dJ\f$ [Ω·m / (A/m²)]
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        // dρ_PL/dJ = (Ec/Jc^n)·(n-1)·J^(n-2)
        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        // dρ/dJ = (ρ²/ρ_PL²)·dρ_PL/dJ
        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

    /**
     * \overload
     * Constant \f$J_c\f$ / \f$n\f$ with spatial defect modulation applied to \f$J_c\f$.
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ, const real x, const real y, const real z, const real t ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        // dρ_PL/dJ = (Ec/Jc^n)·(n-1)·J^(n-2)
        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        // dρ/dJ = (ρ²/ρ_PL²)·dρ_PL/dJ
        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

    /**
     * \overload
     * Temperature-only variant: \f$J_c(T)\f$ and \f$n(T)\f$ from
     * Material::jc_custom() / Material::n_custom().
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ, const real T ) const
    {
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) ;
        real  n = this->n_custom( T ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

    /**
     * \overload
     * Temperature-only custom-callback variant with spatial defect modulation.
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ, const real T, const real x, const real y, const real z, const real t ) const
    {
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_custom( T ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle)\f$ via mJcFunction; \f$n\f$ remains constant.
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ, const real normB, const real angleNxB ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( ! mJcFunction->depends_on( material::JcParameter::T ),
            "wrong powerlaw derivative for material %s", mLabel.c_str() ) ;

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle)\f$ with spatial defect modulation;
     * \f$n\f$ remains constant.
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( gTbulk ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

    /**
     * \overload
     * Fully \f$(|B|, \angle, T)\f$-dependent variant: both \f$J_c\f$ and
     * \f$n\f$ come from JcFunction objects.
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

    /**
     * \overload
     * Fully \f$(|B|, \angle, T)\f$-dependent variant with spatial defect
     * modulation applied to \f$J_c\f$.
     */
    inline real
    Material::drho_powerlaw_dJ( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        real rhon = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin );

        real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );

        return drho_PL_dJ/std::pow((1+rhoPL/rhon),2.0) ;
    }

//------------------------------------------------------------------------------
// Piecewise resistivity derivatives for Newton-Raphson
//------------------------------------------------------------------------------

    /**
     * \brief Jacobian \f$d\rho/dJ\f$ of the three-regime piecewise model.
     * This overload assumes constant \f$J_c\f$ and \f$n\f$.
     * The power-law derivative is unfloored. Above \f$T_{crit}\f$ and in the
     * normal regime the derivative is zero. For \f$|J| < \mathrm{BELFEM\_EPSILON}\f$,
     * the derivative is zero to avoid the singular \f$\log J\f$ term.
     * \param normJ  current-density magnitude \f$|J|\f$ [A/m²]
     * \return       \f$d\rho/dJ\f$ [Ω·m / (A/m²)]
     * \see Messe et al. 2023, Sec. 2.7, for the nonlinear iteration.
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        // Power-law regime thresholds
        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            // Normal regime: constant resistivity
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        // Flux-flow regime: derivative of Bezier curve in log-space
        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;
        real rho2 = rhon ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident knots ( n - 1 == mNff ): the discriminant vanishes at J = j3 and
        // d(rho)/dJ -> mNff rho_n / J; negated comparison so a NaN takes it too.
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        // t parameter from quadratic formula
        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        // Derivative dt/dJ
        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        // Bezier curve: log(ρ) = (1-t)² log(rho1) + 2(1-t)t log(rho2) + t² log(rho3)
        // d(log(ρ))/dt = -2(1-t) log(rho1) + 2(1-2t) log(rho2) + 2t log(rho3)
        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rho2) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        // ρ = 10^(log(ρ))
        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        // dρ/dJ = ρ · ln(10) · d(log(ρ))/dt · dt/dJ
        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

    /**
     * \overload
     * Constant \f$J_c\f$ / \f$n\f$ with spatial defect modulation applied to \f$J_c\f$.
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ, const real x, const real y, const real z, const real t ) const
    {
        BELFEM_ASSERT( this->is_constant( MaterialProperty::jc ), "Material %s does not have a constant jc parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->constant_property( MaterialProperty::jc ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        // Power-law regime thresholds
        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            // Normal regime: constant resistivity
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        // Flux-flow regime: derivative of Bezier curve in log-space
        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;
        real rho2 = rhon ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident-knot limit, see drho_piecewise_dJ( normJ )
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        // t parameter from quadratic formula
        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        // Derivative dt/dJ
        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        // Bezier curve: log(ρ) = (1-t)² log(rho1) + 2(1-t)t log(rho2) + t² log(rho3)
        // d(log(ρ))/dt = -2(1-t) log(rho1) + 2(1-2t) log(rho2) + 2t log(rho3)
        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rho2) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        // ρ = 10^(log(ρ))
        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        // dρ/dJ = ρ · ln(10) · d(log(ρ))/dt · dt/dJ
        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

    /**
     * \overload
     * Temperature-only variant: \f$J_c(T)\f$ and \f$n(T)\f$ from
     * Material::jc_custom() / Material::n_custom().
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ, const real T ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) ;
        real  n = this->n_custom( T ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident-knot limit, see drho_piecewise_dJ( normJ )
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rhon) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

    /**
     * \overload
     * Temperature-only custom-callback variant with spatial defect modulation.
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ, const real T, const real x, const real y, const real z, const real t ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_custom( T ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_custom( T ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident-knot limit, see drho_piecewise_dJ( normJ )
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rhon) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle)\f$ via mJcFunction; \f$n\f$ remains constant.
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ, const real normB, const real angleNxB ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;
        BELFEM_ASSERT( ! mJcFunction->depends_on( material::JcParameter::T ),
            "wrong powerlaw derivative for material %s", mLabel.c_str() ) ;

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB ) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident-knot limit, see drho_piecewise_dJ( normJ )
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rhon) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

    /**
     * \overload
     * Field-dependent \f$J_c(|B|, \angle)\f$ with spatial defect modulation;
     * \f$n\f$ remains constant.
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        BELFEM_ASSERT( mJcFunction != nullptr, "Material %s does not have Jc function", mLabel.c_str() ) ;
        BELFEM_ASSERT( this->is_constant( MaterialProperty::n ),   "Material %s does not have a constant n parameter defined", mLabel.c_str() ) ;

        real rhon = this->rho( gTbulk ) ;

        if ( gTbulk > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = mJcFunction->eval( normB, angleNxB ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->constant_property( MaterialProperty::n ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident-knot limit, see drho_piecewise_dJ( normJ )
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rhon) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

    /**
     * \overload
     * Fully \f$(|B|, \angle, T)\f$-dependent variant: both \f$J_c\f$ and
     * \f$n\f$ come from JcFunction objects.
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ERROR( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident-knot limit, see drho_piecewise_dJ( normJ )
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rhon) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

    /**
     * \overload
     * Fully \f$(|B|, \angle, T)\f$-dependent variant with spatial defect
     * modulation applied to \f$J_c\f$.
     */
    inline real
    Material::drho_piecewise_dJ( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * ((this->mDefectFunction) (x,y,z,t)) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if (normJ < BELFEM_EPSILON) return 0.0;

        BELFEM_ASSERT( jc > 0.0, "Piecewise power law derivative requires jc > 0 (got jc = %g) for material %s", ( double ) jc, mLabel.c_str() ) ;
        BELFEM_ASSERT( n  > 1.0, "Piecewise power law derivative requires n > 1 (got n = %g) for material %s",  ( double ) n,  mLabel.c_str() ) ;

        real j1 = jc * std::pow(10.0, 2.5/n) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin) ;

        if (normJ <= j1)
        {
            real drho_PL_dJ = ( ec / std::pow(jc, 2) ) * ( n - 1.0 ) * std::pow( normJ/jc, n - 2.0 );
            return drho_PL_dJ ;
        }

        real j3 = j1 * std::pow((rhon/rho1), 1.0/(mNff)) ;

        if ( normJ > j3 )
        {
            return 0.0 ;
        }

        if ( n - 1.0 < mNff )
        {
            return mNff * piecewise_fixed_slope( normJ, j1, rho1 ) / normJ ;
        }

        real j2 = j1 * std::pow((rhon/rho1), 1.0/(n-1.0)) ;

        real logj1 = std::log10(j1) ;
        real logj2 = std::log10(j2) ;
        real logj3 = std::log10(j3) ;

        real a = logj1 - 2.0*logj2 + logj3 ;
        real b = logj1 - logj2 ;
        real c = std::log10(normJ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law derivative: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        // coincident-knot limit, see drho_piecewise_dJ( normJ )
        real tDisc = b * b + a * c ;
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) ) return mNff * rhon / normJ ;

        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real dt_dc = 0.5 / tSqrt ;
        real dc_dJ = 1.0 / (normJ * std::log(10.0)) ;
        real dt_dJ = dt_dc * dc_dJ ;

        real logrho1 = std::log10(rho1) ;
        real logrho2 = std::log10(rhon) ;
        real logrho3 = std::log10(rhon) ;

        real dlogrho_dt = -2.0*(1.0-tParam)*logrho1 + 2.0*(1.0-2.0*tParam)*logrho2 + 2.0*tParam*logrho3 ;

        real rho = std::pow(10.0, (1.0-tParam)*(1.0-tParam)*logrho1 + 2.0*(1.0-tParam)*tParam*logrho2 + tParam*tParam*logrho3) ;

        return rho * std::log(10.0) * dlogrho_dt * dt_dJ ;
    }

//------------------------------------------------------------------------------
// Field derivatives of the superconducting resistivity laws.
//     dp0/d|B| = p0·( −(n/jc)·djc/d|B| + ln(J/jc)·dn/d|B| ),  p0 = (ec/jc)·(J/jc)^(n−1)
// drho_powerlaw_dB uses the floored rhoPL in the parallel factor and differentiates
// the unfloored law at fixed J, T, and θ. The derivative is zero for J below BELFEM_EPSILON.
// drho_piecewise_dB returns the raw power-law derivative in the power-law regime.
// The normal regime, T > T_crit, and the Bézier blend return zero, leaving a jump at j1.
// Defect overloads modulate jc and its derivative by the same D(x,y,z,t).
//------------------------------------------------------------------------------

    inline real
    Material::drho_powerlaw_dB( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        real djcdB = this->djc_eval_dB( T, normB, angleNxB ) ;
        real dndB  = this->dn_eval_dB( T, normB, angleNxB ) ;

        if ( djcdB == 0.0 && dndB == 0.0 ) return 0.0 ;

        real rhon  = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        // unfloored law differentiated, cf. drho_powerlaw_dJ
        real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

        real dp0dB = p0 * ( -( n / jc ) * djcdB
                            + std::log( normJ / jc ) * dndB ) ;

        return dp0dB / std::pow( ( 1.0 + rhoPL / rhon ), 2.0 ) ;
    }

    inline real
    Material::drho_powerlaw_dB( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        real ec = this->constant_property( MaterialProperty::ec ) ;

        // defect modulation applies to jc AND its derivative ( product rule
        // with D independent of |B| ); n is not modulated, cf. rho_powerlaw
        real tD    = ( this->mDefectFunction )( x, y, z, t ) ;
        real jc    = this->jc_eval( T, normB, angleNxB ) * tD ;
        real  n    = this->n_eval( T, normB, angleNxB ) ;

        real djcdB = this->djc_eval_dB( T, normB, angleNxB ) * tD ;
        real dndB  = this->dn_eval_dB( T, normB, angleNxB ) ;

        if ( djcdB == 0.0 && dndB == 0.0 ) return 0.0 ;

        real rhon  = this->rho( T ) ;
        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

        real dp0dB = p0 * ( -( n / jc ) * djcdB
                            + std::log( normJ / jc ) * dndB ) ;

        return dp0dB / std::pow( ( 1.0 + rhoPL / rhon ), 2.0 ) ;
    }

    inline real
    Material::drho_piecewise_dB( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        // above T_crit rho_piecewise returns rhon, independent of jc and n
        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        real djcdB = this->djc_eval_dB( T, normB, angleNxB ) ;
        real dndB  = this->dn_eval_dB( T, normB, angleNxB ) ;

        if ( djcdB == 0.0 && dndB == 0.0 ) return 0.0 ;

        // outside the power-law regime: normal regime is exactly 0, the
        // Bézier blend is staged 0 ( see the block comment above )
        real j1 = jc * std::pow( 10.0, 2.5 / n ) ;
        if ( normJ > j1 ) return 0.0 ;

        // power-law regime: rho_piecewise returns the RAW power law here,
        // so the exact derivative carries NO parallel factor
        real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

        return p0 * ( -( n / jc ) * djcdB
                      + std::log( normJ / jc ) * dndB ) ;
    }

    inline real
    Material::drho_piecewise_dB( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;

        real tD    = ( this->mDefectFunction )( x, y, z, t ) ;
        real jc    = this->jc_eval( T, normB, angleNxB ) * tD ;
        real  n    = this->n_eval( T, normB, angleNxB ) ;

        real djcdB = this->djc_eval_dB( T, normB, angleNxB ) * tD ;
        real dndB  = this->dn_eval_dB( T, normB, angleNxB ) ;

        if ( djcdB == 0.0 && dndB == 0.0 ) return 0.0 ;

        real j1 = jc * std::pow( 10.0, 2.5 / n ) ;
        if ( normJ > j1 ) return 0.0 ;

        real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

        return p0 * ( -( n / jc ) * djcdB
                      + std::log( normJ / jc ) * dndB ) ;
    }

//------------------------------------------------------------------------------
// Temperature derivatives of the superconducting resistivity laws.
//     dp0/dT = p0·( −(n/jc)·djc/dT + ln(J/jc)·dn/dT ),  p0 = (ec/jc)·(J/jc)^(n−1)
// With c the parallel combination of a = rho_n and b = p0,
//     ∂c/∂a = ( c/a )²,  ∂c/∂b = 1/(1+b/a)²
// Closed forms avoid the sign-sensitive reconstruction of the intrinsic power-law
// resistivity. The parallel factors use the floored rhoPL and differentiate the unfloored law.
// The normal-state derivative must survive when both djc/dT and dn/dT are zero.
// The Bézier blend differentiates both the control points and the dominant knot motion.
// At the degenerate n−1 == mNff transition, only the frozen-knot part is retained.
// For n−1 < mNff the blend is the straight line, whose derivative does not contain rho_n.
// Jumps at j1 and T_crit are inherited from the residual.
// Defect overloads modulate jc and djc/dT by the same D(x,y,z,t).
//------------------------------------------------------------------------------

    inline real
    Material::drho_powerlaw_dT( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        real djcdT = this->djc_eval_dT( T, normB, angleNxB ) ;
        real dndT  = this->dn_eval_dT( T, normB, angleNxB ) ;

        real rhon  = this->rho( T ) ;
        real dadT  = this->drhodT( T ) ;

        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        // unfloored law differentiated, cf. drho_powerlaw_dB
        real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

        real dp0dT = p0 * ( -( n / jc ) * djcdT
                            + std::log( normJ / jc ) * dndT ) ;

        return dp0dT / std::pow( ( 1.0 + rhoPL / rhon ), 2.0 )
             + dadT * std::pow( rhoPL / ( rhon + rhoPL ), 2.0 ) ;
    }

    inline real
    Material::drho_powerlaw_dT( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        real ec = this->constant_property( MaterialProperty::ec ) ;

        // defect modulation applies to jc AND its derivative ( product rule
        // with D independent of T ); n is not modulated, cf. rho_powerlaw
        real tD    = ( this->mDefectFunction )( x, y, z, t ) ;
        real jc    = this->jc_eval( T, normB, angleNxB ) * tD ;
        real  n    = this->n_eval( T, normB, angleNxB ) ;

        real djcdT = this->djc_eval_dT( T, normB, angleNxB ) * tD ;
        real dndT  = this->dn_eval_dT( T, normB, angleNxB ) ;

        real rhon  = this->rho( T ) ;
        real dadT  = this->drhodT( T ) ;

        real rhoPL = std::max(( ec / jc ) * std::pow( normJ / jc, n - 1 ), mRhoMin ) ;

        real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

        real dp0dT = p0 * ( -( n / jc ) * djcdT
                            + std::log( normJ / jc ) * dndT ) ;

        return dp0dT / std::pow( ( 1.0 + rhoPL / rhon ), 2.0 )
             + dadT * std::pow( rhoPL / ( rhon + rhoPL ), 2.0 ) ;
    }

    inline real
    Material::drho_piecewise_dT( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        real dadT = this->drhodT( T ) ;

        // above T_crit rho_piecewise returns rhon(T) exactly
        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return dadT ;
        }

        // dependency-routed evaluation with constants-fallback ( O1 policy )
        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        real djcdT = this->djc_eval_dT( T, normB, angleNxB ) ;
        real dndT  = this->dn_eval_dT( T, normB, angleNxB ) ;

        // power-law regime: rho_piecewise returns the RAW power law here,
        // so the exact derivative carries NO parallel factor and NO rho_n
        // term ( J < eps is inside this branch: p0 -> 0 for n > 1 )
        real j1 = jc * std::pow( 10.0, 2.5 / n ) ;
        if ( normJ <= j1 )
        {
            if ( normJ < BELFEM_EPSILON ) return 0.0 ;

            real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

            return p0 * ( -( n / jc ) * djcdT
                          + std::log( normJ / jc ) * dndT ) ;
        }

        real rhon = this->rho( T ) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin ) ;

        // normal regime: rho_piecewise returns rhon(T) exactly
        real j3 = j1 * std::pow( rhon / rho1, 1.0 / ( mNff ) ) ;
        if ( normJ > j3 )
        {
            return dadT ;
        }

        if ( n - 1.0 < mNff )
        {
            // rho1 * j1 does not depend on T while the floor is inactive
            real dlnj1dT = djcdT / jc - 2.5 * std::log( 10.0 ) / ( n * n ) * dndT ;
            return -( 1.0 + mNff ) * dlnj1dT * piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        // Bézier blend: full derivative, frozen-knot control points plus knot
        // motion ( dtParam/dT through j1, j2, j3 ); see the header above.
        real j2 = j1 * std::pow( rhon / rho1, 1.0 / ( n - 1.0 ) ) ;

        real logj1 = std::log10( j1 ) ;
        real logj2 = std::log10( j2 ) ;

        real a = logj1 - 2.0 * logj2 + std::log10( j3 ) ;
        real b = logj1 - logj2 ;
        real c = std::log10( normJ ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tDisc  = b * b + a * c ;
        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real rhoFF = std::pow( 10.0,
              std::log10( rho1 ) * ( 1.0 - tParam ) * ( 1.0 - tParam )
            + std::log10( rhon ) * 2.0 * ( 1.0 - tParam ) * tParam
            + std::log10( rhon ) * tParam * tParam ) ;

        // (i) control points move: rho1 = (ec/jc)·10^{2.5(n−1)/n} and rho_n(T)
        real dlnrho1dT = -djcdT / jc + 2.5 * std::log( 10.0 ) / ( n * n ) * dndT ;

        real tFrozen = rhoFF * ( ( 2.0 * tParam - tParam * tParam ) * dadT / rhon
                                 + ( 1.0 - tParam ) * ( 1.0 - tParam ) * dlnrho1dT ) ;

        // Knot motion dominates in this regime. At fixed J, tParam carries a temperature
        // derivative.
        // ln j1 = ln jc + 2.5·ln10/n, hence dln(j1)/dT = −dln(rho1)/dT.
        real dlnj1dT   = -dlnrho1dT ;
        real dlnrhondT = dadT / rhon ;
        real dlnj3dT   = dlnj1dT + ( dlnrhondT - dlnrho1dT ) / mNff ;
        real dlnj2dT   = dlnj1dT + ( dlnrhondT - dlnrho1dT ) / ( n - 1.0 )
                         - dndT / ( ( n - 1.0 ) * ( n - 1.0 ) )
                           * std::log( rhon / rho1 ) ;

        // a, b, c are base-10 logs of the knots: d/dT picks up 1/ln10
        real tInvLn10 = 1.0 / std::log( 10.0 ) ;
        real dA = ( dlnj1dT - 2.0 * dlnj2dT + dlnj3dT ) * tInvLn10 ;
        real dB = ( dlnj1dT - dlnj2dT ) * tInvLn10 ;
        real dC = -dlnj1dT * tInvLn10 ;

        // At J = j3 the discriminant can vanish when n - 1 == mNff, even with nonzero a.
        // The fallback gives the normal-branch derivative at the endpoint and drops a finite
        // knot contribution near it. The negated comparison also takes the fallback for NaN.
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) )
        {
            return tFrozen ;
        }

        real dSdT = ( 2.0 * b * dB + dA * c + a * dC ) / ( 2.0 * tSqrt ) ;
        real dtdT = ( ( dB + dSdT ) - tParam * dA ) / a ;

        // d(rhoFF)/dt at frozen control points: the weight derivatives
        // −2(1−t) on log ρ1 and (2−2t) on log ρ_n collapse to
        // 2(1−t)·ln( ρ_n / ρ1 ) once the ln10 factors cancel
        return tFrozen
             + rhoFF * 2.0 * ( 1.0 - tParam ) * std::log( rhon / rho1 ) * dtdT ;
    }

    inline real
    Material::drho_piecewise_dT( const real normJ, const real T, const real normB, const real angleNxB, const real x, const real y, const real z, const real t ) const
    {
        real dadT = this->drhodT( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return dadT ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;

        // defect modulation applies to jc AND its derivative ( product rule
        // with D independent of T ); n is not modulated, cf. rho_piecewise
        real tD    = ( this->mDefectFunction )( x, y, z, t ) ;
        real jc    = this->jc_eval( T, normB, angleNxB ) * tD ;
        real  n    = this->n_eval( T, normB, angleNxB ) ;

        real djcdT = this->djc_eval_dT( T, normB, angleNxB ) * tD ;
        real dndT  = this->dn_eval_dT( T, normB, angleNxB ) ;

        real j1 = jc * std::pow( 10.0, 2.5 / n ) ;
        if ( normJ <= j1 )
        {
            if ( normJ < BELFEM_EPSILON ) return 0.0 ;

            real p0 = ( ec / jc ) * std::pow( normJ / jc, n - 1 ) ;

            return p0 * ( -( n / jc ) * djcdT
                          + std::log( normJ / jc ) * dndT ) ;
        }

        real rhon = this->rho( T ) ;
        real rho1 = std::max(( ec / jc ) * std::pow( j1 / jc, n - 1 ), mRhoMin ) ;

        real j3 = j1 * std::pow( rhon / rho1, 1.0 / ( mNff ) ) ;
        if ( normJ > j3 )
        {
            return dadT ;
        }

        if ( n - 1.0 < mNff )
        {
            // rho1 * j1 does not depend on T while the floor is inactive
            real dlnj1dT = djcdT / jc - 2.5 * std::log( 10.0 ) / ( n * n ) * dndT ;
            return -( 1.0 + mNff ) * dlnj1dT * piecewise_fixed_slope( normJ, j1, rho1 ) ;
        }

        real j2 = j1 * std::pow( rhon / rho1, 1.0 / ( n - 1.0 ) ) ;

        real logj1 = std::log10( j1 ) ;
        real logj2 = std::log10( j2 ) ;

        real a = logj1 - 2.0 * logj2 + std::log10( j3 ) ;
        real b = logj1 - logj2 ;
        real c = std::log10( normJ ) - logj1 ;

        BELFEM_ASSERT( std::abs( a ) > BELFEM_EPSILON,
            "Piecewise power law: degenerate Bezier transition (|a| = %g) for material %s",
            ( double ) std::abs( a ), mLabel.c_str() ) ;

        real tDisc  = b * b + a * c ;
        real tSqrt  = piecewise_bezier_sqrt( a, b, c ) ;
        real tParam = ( b + tSqrt ) / a ;

        real rhoFF = std::pow( 10.0,
              std::log10( rho1 ) * ( 1.0 - tParam ) * ( 1.0 - tParam )
            + std::log10( rhon ) * 2.0 * ( 1.0 - tParam ) * tParam
            + std::log10( rhon ) * tParam * tParam ) ;

        // (i) control points move: rho1 = (ec/jc)·10^{2.5(n−1)/n} and rho_n(T)
        real dlnrho1dT = -djcdT / jc + 2.5 * std::log( 10.0 ) / ( n * n ) * dndT ;

        real tFrozen = rhoFF * ( ( 2.0 * tParam - tParam * tParam ) * dadT / rhon
                                 + ( 1.0 - tParam ) * ( 1.0 - tParam ) * dlnrho1dT ) ;

        // Knot motion dominates in this regime. At fixed J, tParam carries a temperature
        // derivative.
        // ln j1 = ln jc + 2.5·ln10/n, hence dln(j1)/dT = −dln(rho1)/dT.
        real dlnj1dT   = -dlnrho1dT ;
        real dlnrhondT = dadT / rhon ;
        real dlnj3dT   = dlnj1dT + ( dlnrhondT - dlnrho1dT ) / mNff ;
        real dlnj2dT   = dlnj1dT + ( dlnrhondT - dlnrho1dT ) / ( n - 1.0 )
                         - dndT / ( ( n - 1.0 ) * ( n - 1.0 ) )
                           * std::log( rhon / rho1 ) ;

        // a, b, c are base-10 logs of the knots: d/dT picks up 1/ln10
        real tInvLn10 = 1.0 / std::log( 10.0 ) ;
        real dA = ( dlnj1dT - 2.0 * dlnj2dT + dlnj3dT ) * tInvLn10 ;
        real dB = ( dlnj1dT - dlnj2dT ) * tInvLn10 ;
        real dC = -dlnj1dT * tInvLn10 ;

        // The same vanishing-discriminant fallback applies as in the overload without defect
        // modulation.
        if ( ! ( tDisc > BELFEM_EPSILON * ( b * b + 1.0 ) ) )
        {
            return tFrozen ;
        }

        real dSdT = ( 2.0 * b * dB + dA * c + a * dC ) / ( 2.0 * tSqrt ) ;
        real dtdT = ( ( dB + dSdT ) - tParam * dA ) / a ;

        // d(rhoFF)/dt at frozen control points: the weight derivatives
        // −2(1−t) on log ρ1 and (2−2t) on log ρ_n collapse to
        // 2(1−t)·ln( ρ_n / ρ1 ) once the ln10 factors cancel
        return tFrozen
             + rhoFF * 2.0 * ( 1.0 - tParam ) * std::log( rhon / rho1 ) * dtdT ;
    }

//------------------------------------------------------------------------------
// The Riva law uses the same parallel model as rho_powerlaw (Duron et al. 2004,
// Riva 2021, EPFL thesis 8754, Eq. 5.4). A nonpositive or nonfinite effective jc
// leaves the material fully normal. Past the log10 cap, the parallel combination
// is ρn to machine precision, and the tangents return the normal-branch values.
// n_eval floors n at 1, where ρPL = ec/jc is J-independent and dn_eval_* are zero.
// set_resistivity_law rejects a table or constant with a bound at or below 1.
// BELFEM keeps its mRhoMin floor (zero by default). Riva's additive 1e-17
// regularization (Eq. 5.1 and 5.4) would desynchronize the value and tangent.
// With w = ρn/(ρPL+ρn), ∂ρ/∂ρPL = w² and ∂ρ/∂ρn = (1−w)².
//------------------------------------------------------------------------------

    inline bool
    Material::riva_rho_pl( const real normJ, const real jc, const real n, const real ec, real & rhoPL ) const
    {
        if ( n <= 1.0 )
        {
            // ohmic floor: J-independent resistor. A subnormal jc passes the
            // caller's positivity gate but overflows ec/jc, and a bad deck
            // can set ec <= 0 — an infinite or negative channel resistance
            // takes the fully-normal branch
            rhoPL = ec / jc ;
            return std::isfinite( rhoPL ) && rhoPL >= 0.0 ;
        }
        else if ( normJ < BELFEM_EPSILON )
        {
            rhoPL = mRhoMin ;
        }
        else
        {
            real lg = std::log10( ec / jc )
                    + ( n - 1.0 ) * std::log10( normJ / jc ) ;

            // past this cap 1/ρPL vanishes to machine precision against any
            // physical ρn — the caller takes the fully-normal branch
            // negated NaN-aware comparison: a NaN lg ( NaN n from the
            // table, negative ec, or inf·0 at J == jc with infinite n )
            // must also land here, and NaN fails every ordinary comparison
            if ( ! ( lg <= 250.0 ) )
            {
                return false ;
            }
            rhoPL = std::max( std::pow( 10.0, lg ), mRhoMin ) ;
        }
        return true ;
    }

    inline real
    Material::rho_riva( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return rhon ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) )
        {
            return rhon ;
        }

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return rhon ;
        }

        // parallel combination, branch-stable against a huge ρPL
        return rhoPL > rhon ? rhon  / ( 1.0 + rhon  / rhoPL )
                            : rhoPL / ( 1.0 + rhoPL / rhon  ) ;
    }

    inline real
    Material::drho_riva_dJ( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        // fully-normal fallbacks: ρ = ρn there, which is J-independent
        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) ) return 0.0 ;
        if ( n <= 1.0 ) return 0.0 ;
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return 0.0 ;
        }

        real rhon = this->rho( T ) ;
        real w    = rhon / ( rhoPL + rhon ) ;

        // grouped so each factor stays bounded: w·ρPL ≤ ρn even when ρPL
        // is huge, and w ≤ 1
        return ( w * rhoPL ) * ( w * ( n - 1.0 ) / normJ ) ;
    }

    inline real
    Material::drho_riva_dB( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) ) return 0.0 ;

        // the J < eps early-out is only valid for n > 1 ( rhoPL -> mRhoMin );
        // at the ohmic floor rhoPL = ec/jc is J-independent but still
        // B-dependent through jc, so the tangent must follow the residual
        if ( n > 1.0 && normJ < BELFEM_EPSILON ) return 0.0 ;

        real djcdB = this->djc_eval_dB( T, normB, angleNxB ) ;
        real dndB  = this->dn_eval_dB( T, normB, angleNxB ) ;

        if ( djcdB == 0.0 && dndB == 0.0 ) return 0.0 ;

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return 0.0 ;
        }

        real rhon = this->rho( T ) ;
        real w    = rhon / ( rhoPL + rhon ) ;

        // dρPL/dB = ρPL·( −(n/jc)·djc/dB + ln(J/jc)·dn/dB ); the ln term
        // vanishes with dndB = 0 while the n-floor binds
        // djc/jc grouped as a ratio ( bounded for every real jc source ) so
        // a tiny jc cannot overflow n/jc on its own; weights grouped so each
        // factor stays bounded ( w·ρPL ≤ ρn, w ≤ 1 )
        return ( w * rhoPL ) * ( w * ( -( n * ( djcdB / jc ) )
                                       + ( normJ < BELFEM_EPSILON ? 0.0
                                           : std::log( normJ ) - std::log( jc ) ) * dndB ) ) ;
    }

    inline real
    Material::drho_riva_dT( const real normJ, const real T, const real normB, const real angleNxB ) const
    {
        real dadT = this->drhodT( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return dadT ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        // fully-normal fallbacks: ρ = ρn there, tangent follows it
        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) ) return dadT ;

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return dadT ;
        }

        real djcdT = this->djc_eval_dT( T, normB, angleNxB ) ;
        real dndT  = this->dn_eval_dT( T, normB, angleNxB ) ;

        real rhon = this->rho( T ) ;
        real w    = rhon / ( rhoPL + rhon ) ;
        real v    = rhoPL / ( rhoPL + rhon ) ;

        // dρPL/dT = ρPL·( −(n/jc)·djc/dT + ln(J/jc)·dn/dT ); the ln term is
        // suppressed below BELFEM_EPSILON where ρPL is 0 ( n > 1 ) or
        // J-independent ( n = 1, dndT = 0 under the floor )
        // djc/jc grouped as a ratio and the weights as (w·ρPL)·(w·dln) so
        // no factor can overflow on a tiny-but-finite jc
        real dlnp = ( normJ < BELFEM_EPSILON && n > 1.0 ) ? 0.0 :
            -( n * ( djcdT / jc ) )
                + ( normJ < BELFEM_EPSILON ? 0.0
                    : std::log( normJ ) - std::log( jc ) ) * dndT ;

        return ( w * rhoPL ) * ( w * dlnp ) + v * v * dadT ;
    }

    inline real
    Material::rho_riva( const real normJ, const real T, const real normB, const real angleNxB,
                        const real x, const real y, const real z, const real t ) const
    {
        real rhon = this->rho( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return rhon ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * ( ( this->mDefectFunction )( x, y, z, t ) ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) )
        {
            return rhon ;
        }

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return rhon ;
        }

        return rhoPL > rhon ? rhon  / ( 1.0 + rhon  / rhoPL )
                            : rhoPL / ( 1.0 + rhoPL / rhon  ) ;
    }

    inline real
    Material::drho_riva_dJ( const real normJ, const real T, const real normB, const real angleNxB,
                            const real x, const real y, const real z, const real t ) const
    {
        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * ( ( this->mDefectFunction )( x, y, z, t ) ) ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) ) return 0.0 ;
        if ( n <= 1.0 ) return 0.0 ;
        if ( normJ < BELFEM_EPSILON ) return 0.0 ;

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return 0.0 ;
        }

        real rhon = this->rho( T ) ;
        real w    = rhon / ( rhoPL + rhon ) ;

        // grouped so each factor stays bounded: w·ρPL ≤ ρn even when ρPL
        // is huge, and w ≤ 1
        return ( w * rhoPL ) * ( w * ( n - 1.0 ) / normJ ) ;
    }

    inline real
    Material::drho_riva_dB( const real normJ, const real T, const real normB, const real angleNxB,
                            const real x, const real y, const real z, const real t ) const
    {
        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return 0.0 ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real tD = ( this->mDefectFunction )( x, y, z, t ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * tD ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) ) return 0.0 ;

        // J < eps early-out only for n > 1, cf. the non-defect overload
        if ( n > 1.0 && normJ < BELFEM_EPSILON ) return 0.0 ;

        // defect modulates jc AND its derivative by the same D
        real djcdB = this->djc_eval_dB( T, normB, angleNxB ) * tD ;
        real dndB  = this->dn_eval_dB( T, normB, angleNxB ) ;

        if ( djcdB == 0.0 && dndB == 0.0 ) return 0.0 ;

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return 0.0 ;
        }

        real rhon = this->rho( T ) ;
        real w    = rhon / ( rhoPL + rhon ) ;

        // djc/jc grouped as a ratio ( bounded for every real jc source ) so
        // a tiny jc cannot overflow n/jc on its own; weights grouped so each
        // factor stays bounded ( w·ρPL ≤ ρn, w ≤ 1 )
        return ( w * rhoPL ) * ( w * ( -( n * ( djcdB / jc ) )
                                       + ( normJ < BELFEM_EPSILON ? 0.0
                                           : std::log( normJ ) - std::log( jc ) ) * dndB ) ) ;
    }

    inline real
    Material::drho_riva_dT( const real normJ, const real T, const real normB, const real angleNxB,
                            const real x, const real y, const real z, const real t ) const
    {
        real dadT = this->drhodT( T ) ;

        if ( T > this->constant_property( MaterialProperty::T_crit ) )
        {
            return dadT ;
        }

        real ec = this->constant_property( MaterialProperty::ec ) ;
        real tD = ( this->mDefectFunction )( x, y, z, t ) ;
        real jc = this->jc_eval( T, normB, angleNxB ) * tD ;
        real  n = this->n_eval( T, normB, angleNxB ) ;

        if ( ! ( jc > 0.0 && std::isfinite( jc ) ) ) return dadT ;

        real rhoPL ;
        if ( ! this->riva_rho_pl( normJ, jc, n, ec, rhoPL ) )
        {
            return dadT ;
        }

        // defect modulates jc AND its derivative by the same D
        real djcdT = this->djc_eval_dT( T, normB, angleNxB ) * tD ;
        real dndT  = this->dn_eval_dT( T, normB, angleNxB ) ;

        real rhon = this->rho( T ) ;
        real w    = rhon / ( rhoPL + rhon ) ;
        real v    = rhoPL / ( rhoPL + rhon ) ;

        // djc/jc grouped as a ratio and the weights as (w·ρPL)·(w·dln) so
        // no factor can overflow on a tiny-but-finite jc
        real dlnp = ( normJ < BELFEM_EPSILON && n > 1.0 ) ? 0.0 :
            -( n * ( djcdT / jc ) )
                + ( normJ < BELFEM_EPSILON ? 0.0
                    : std::log( normJ ) - std::log( jc ) ) * dndT ;

        return ( w * rhoPL ) * ( w * dlnp ) + v * v * dadT ;
    }

}
#endif //BELFEM_POWERLAWS_HPP
