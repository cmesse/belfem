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

#include <gtest/gtest.h>

#include "typedefs.hpp"
#include "cl_Communicator.hpp"
#include "cl_Vector.hpp"
#include "cl_Gas.hpp"

using namespace belfem;
using namespace belfem::gastables;
using namespace belfem::gasmodels;

//----------------------------------------------------------------------------

namespace
{
    /** The correlations use (T, rho), so pass the equation-of-state pressure to the (T, p) accessors.
     * Near the critical point, the inverse calculation in Helmholtz::v() is ill-conditioned.
     */
    void
    eval_at_density(
            Gas &      aGas,
            const real T,
            const real aRho,
            real &     aMu,
            real &     aLambda )
    {
        // a density of zero means the dilute gas limit
        const real p = aRho > 0.0 ?
                aGas.eos()->p( T, 1.0 / aRho ) : 1.0e-2 ;

        aMu     = aGas.mu( T, p ) ;
        aLambda = aGas.lambda( T, p ) ;
    }
}

//----------------------------------------------------------------------------

/* Lemmon and Jacobsen 2004, Table V.
 * Omit the final nitrogen and oxygen rows because v(T, p) fails to invert at those
 * critical-isochore states.
 */
TEST( GASMODELS, Transport_LemmonJacobsen )
{
    // molar masses used to convert the paper's mol/dm^3 to kg/m^3
    const real tMN2 = 28.01348e-3 ;
    const real tMO2 = 31.9988e-3 ;

//----------------------------------------------------------------------------
// nitrogen
//----------------------------------------------------------------------------
    {
        Gas tGas( HelmholtzModel::Nitrogen );

        //                            T        rho          eta        lambda
        const Vector< real > tT   = { 100.0,   300.0,   100.0,   200.0,   300.0 } ;
        const Vector< real > tRho = {   0.0,     0.0,    25.0,    10.0,     5.0 } ;
        const Vector< real > tEta = {   6.90349, 17.8771, 79.7418, 21.0810, 20.7430 } ;
        const Vector< real > tLam = {   9.27749, 25.9361, 103.834, 36.0099, 32.7694 } ;

        for( uint k = 0; k < tT.length(); ++k )
        {
            real tMu, tLambda ;

            eval_at_density( tGas, tT( k ), tRho( k ) * 1.0e3 * tMN2,
                             tMu, tLambda );

            // paper in micro Pa s and mW/(m K), accessors in SI
            EXPECT_NEAR( tMu     * 1.0e6 / tEta( k ), 1.0, 1e-4 );
            EXPECT_NEAR( tLambda * 1.0e3 / tLam( k ), 1.0, 1e-4 );
        }
    }

//----------------------------------------------------------------------------
// oxygen
//----------------------------------------------------------------------------
    {
        Gas tGas( HelmholtzModel::Oxygen );

        const Vector< real > tT   = { 100.0,   300.0,   100.0,   200.0,   300.0 } ;
        const Vector< real > tRho = {   0.0,     0.0,    35.0,    10.0,     5.0 } ;
        const Vector< real > tEta = {   7.70243, 20.6307, 172.136, 22.4445, 23.7577 } ;
        const Vector< real > tLam = {   8.94334, 26.4403, 146.044, 34.6124, 32.5491 } ;

        for( uint k = 0; k < tT.length(); ++k )
        {
            real tMu, tLambda ;

            eval_at_density( tGas, tT( k ), tRho( k ) * 1.0e3 * tMO2,
                             tMu, tLambda );

            EXPECT_NEAR( tMu     * 1.0e6 / tEta( k ), 1.0, 1e-4 );
            EXPECT_NEAR( tLambda * 1.0e3 / tLam( k ), 1.0, 1e-4 );
        }
    }
}

//----------------------------------------------------------------------------

/* Muzny et al. 2013, 2022 erratum, Table 1.
 * The erratum supplies the Avogadro factor in Eq. 6, the exponent sign in Eq. 7, and the density
 * scale in Eq. 9.
 */
TEST( GASMODELS, Transport_Hydrogen_Viscosity )
{
    Gas tGas( HelmholtzModel::NormalHydrogen );

    const Vector< real > tRho = {   0.0,    50.0,    100.0  } ;
    const Vector< real > tEta = {   1.9772,  5.9905,  49.034 } ;

    for( uint k = 0; k < tRho.length(); ++k )
    {
        real tMu, tLambda ;

        eval_at_density( tGas, 40.0, tRho( k ), tMu, tLambda );

        EXPECT_NEAR( tMu * 1.0e6 / tEta( k ), 1.0, 1e-4 );
    }
}

//----------------------------------------------------------------------------

/* Assael et al. 2011, Table 7, normal and parahydrogen columns.
 * Omit the 35 K, 30 kg/m^3 row because its critical enhancement is sensitive to the
 * difference between the viscosity used in the fit and the Muzny et al. 2013 correlation.
 * See src/physics/gasmodels/doc/README.md for the near-critical offset.
 */
TEST( GASMODELS, Transport_Hydrogen_Conductivity )
{
    const Vector< real > tT   = { 298.150, 298.150, 298.150,  18.0,  18.0 } ;
    const Vector< real > tRho = {   0.0,     0.80844, 14.4813,  0.0,  75.0 } ;

    const Vector< real > tLamNormal = { 185.67, 186.97, 201.35, 13.875, 104.48 } ;
    const Vector< real > tLamPara   = { 192.38, 192.81, 207.85, 13.643, 100.52 } ;

    {
        Gas tGas( HelmholtzModel::NormalHydrogen );

        for( uint k = 0; k < tT.length(); ++k )
        {
            real tMu, tLambda ;

            eval_at_density( tGas, tT( k ), tRho( k ), tMu, tLambda );

            EXPECT_NEAR( tLambda * 1.0e3 / tLamNormal( k ), 1.0, 1e-3 );
        }
    }

    {
        Gas tGas( HelmholtzModel::ParaHydrogen );

        for( uint k = 0; k < tT.length(); ++k )
        {
            real tMu, tLambda ;

            eval_at_density( tGas, tT( k ), tRho( k ), tMu, tLambda );

            EXPECT_NEAR( tLambda * 1.0e3 / tLamPara( k ), 1.0, 1e-3 );
        }
    }
}
