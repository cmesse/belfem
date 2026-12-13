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

#ifndef BELFEM_CL_IF_PYRA5_HPP
#define BELFEM_CL_IF_PYRA5_HPP


#include "cl_IF_InterpolationFunctionTemplate.hpp"
#include "fn_IF_pyramid_collapse.hpp"

namespace belfem
{
    namespace fem
    {
//------------------------------------------------------------------------------

        template<>
        InterpolationOrder
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 5 >
        ::interpolation_order() const
        {
            return InterpolationOrder::LINEAR;
        }

//------------------------------------------------------------------------------

        template<>
        ElementType
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 5 >
        ::element_type() const
        {
            return ElementType::PYRA5;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 5 >
        ::param_coords( Matrix< real > & aXiHat )  const
        {
            aXiHat.set_size( 3, 5 );

            aXiHat( 0, 0 ) = -1.0;
            aXiHat( 1, 0 ) = -1.0;
            aXiHat( 2, 0 ) =  0.0;

            aXiHat( 0, 1 ) =  1.0;
            aXiHat( 1, 1 ) = -1.0;
            aXiHat( 2, 1 ) =  0.0;

            aXiHat( 0, 2 ) =  1.0;
            aXiHat( 1, 2 ) =  1.0;
            aXiHat( 2, 2 ) =  0.0;

            aXiHat( 0, 3 ) = -1.0;
            aXiHat( 1, 3 ) =  1.0;
            aXiHat( 2, 3 ) =  0.0;

            aXiHat( 0, 4 ) =  0.0;
            aXiHat( 1, 4 ) =  0.0;
            aXiHat( 2, 4 ) =  1.0;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 5 >
        ::N(
                const Vector< real > & aXi,
                Matrix< real > & aN ) const
        {
            // Gillette 2016, eq. (3.1), r = 1: P1 + { xi * eta / t }; TRI3 on the triangular faces, QUAD4 on the base
            real a, b, t ;
            pyramid_collapse( aXi, a, b, t );

            aN.set_size( 1, 5 );

            aN( 0, 0 ) = 0.25 * ( a - 1.0 ) * ( b - 1.0 ) * t ;
            aN( 0, 1 ) = -0.25 * ( a + 1.0 ) * ( b - 1.0 ) * t ;
            aN( 0, 2 ) = 0.25 * ( a + 1.0 ) * ( b + 1.0 ) * t ;
            aN( 0, 3 ) = -0.25 * ( a - 1.0 ) * ( b + 1.0 ) * t ;
            aN( 0, 4 ) = 1.0 - t ;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 5 >
        ::dNdXi(
                const Vector< real > & aXi,
                Matrix< real > & adNdXi ) const
        {
            real a, b, t ;
            pyramid_collapse( aXi, a, b, t );

            adNdXi.set_size( 3, 5 );

            adNdXi( 0, 0 ) = 0.25 * ( b - 1.0 ) ;
            adNdXi( 1, 0 ) = 0.25 * ( a - 1.0 ) ;
            adNdXi( 2, 0 ) = 0.25 * ( a * b - 1.0 ) ;

            adNdXi( 0, 1 ) = -0.25 * ( b - 1.0 ) ;
            adNdXi( 1, 1 ) = -0.25 * ( a + 1.0 ) ;
            adNdXi( 2, 1 ) = -0.25 * ( a * b + 1.0 ) ;

            adNdXi( 0, 2 ) = 0.25 * ( b + 1.0 ) ;
            adNdXi( 1, 2 ) = 0.25 * ( a + 1.0 ) ;
            adNdXi( 2, 2 ) = 0.25 * ( a * b - 1.0 ) ;

            adNdXi( 0, 3 ) = -0.25 * ( b + 1.0 ) ;
            adNdXi( 1, 3 ) = -0.25 * ( a - 1.0 ) ;
            adNdXi( 2, 3 ) = -0.25 * ( a * b + 1.0 ) ;

            adNdXi( 0, 4 ) = 0.0 ;
            adNdXi( 1, 4 ) = 0.0 ;
            adNdXi( 2, 4 ) = 1.0 ;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 5 >
        ::d2NdXi2(
                const Vector< real > & aXi,
                Matrix< real > & ad2NdXi2 ) const
        {
            real a, b, t ;
            pyramid_collapse( aXi, a, b, t );

            BELFEM_ERROR( t != 0.0, "the second derivatives of the pyramid functions are unbounded at the apex" );

            ad2NdXi2.set_size( 6, 5 );

            ad2NdXi2( 0, 0 ) = 0.0 ;
            ad2NdXi2( 1, 0 ) = 0.0 ;
            ad2NdXi2( 2, 0 ) = 0.5 * a * b / t ;
            ad2NdXi2( 3, 0 ) = 0.25 * a / t ;
            ad2NdXi2( 4, 0 ) = 0.25 * b / t ;
            ad2NdXi2( 5, 0 ) = 0.25 / t ;

            ad2NdXi2( 0, 1 ) = 0.0 ;
            ad2NdXi2( 1, 1 ) = 0.0 ;
            ad2NdXi2( 2, 1 ) = -0.5 * a * b / t ;
            ad2NdXi2( 3, 1 ) = -0.25 * a / t ;
            ad2NdXi2( 4, 1 ) = -0.25 * b / t ;
            ad2NdXi2( 5, 1 ) = -0.25 / t ;

            ad2NdXi2( 0, 2 ) = 0.0 ;
            ad2NdXi2( 1, 2 ) = 0.0 ;
            ad2NdXi2( 2, 2 ) = 0.5 * a * b / t ;
            ad2NdXi2( 3, 2 ) = 0.25 * a / t ;
            ad2NdXi2( 4, 2 ) = 0.25 * b / t ;
            ad2NdXi2( 5, 2 ) = 0.25 / t ;

            ad2NdXi2( 0, 3 ) = 0.0 ;
            ad2NdXi2( 1, 3 ) = 0.0 ;
            ad2NdXi2( 2, 3 ) = -0.5 * a * b / t ;
            ad2NdXi2( 3, 3 ) = -0.25 * a / t ;
            ad2NdXi2( 4, 3 ) = -0.25 * b / t ;
            ad2NdXi2( 5, 3 ) = -0.25 / t ;

            ad2NdXi2( 0, 4 ) = 0.0 ;
            ad2NdXi2( 1, 4 ) = 0.0 ;
            ad2NdXi2( 2, 4 ) = 0.0 ;
            ad2NdXi2( 3, 4 ) = 0.0 ;
            ad2NdXi2( 4, 4 ) = 0.0 ;
            ad2NdXi2( 5, 4 ) = 0.0 ;
        }

//------------------------------------------------------------------------------
    }
}


#endif //BELFEM_CL_IF_PYRA5_HPP
