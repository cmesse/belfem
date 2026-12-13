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

#ifndef BELFEM_CL_IF_PYRA14_HPP
#define BELFEM_CL_IF_PYRA14_HPP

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
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 14 >
        ::interpolation_order() const
        {
            return InterpolationOrder::QUADRATIC;
        }

//------------------------------------------------------------------------------

        template<>
        ElementType
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 14 >
        ::element_type() const
        {
            return ElementType::PYRA14;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 14 >
        ::param_coords( Matrix< real > & aXiHat )  const
        {
            aXiHat.set_size( 3, 14 );

            aXiHat( 0,  0 ) = -1.0;
            aXiHat( 1,  0 ) = -1.0;
            aXiHat( 2,  0 ) =  0.0;

            aXiHat( 0,  1 ) =  1.0;
            aXiHat( 1,  1 ) = -1.0;
            aXiHat( 2,  1 ) =  0.0;

            aXiHat( 0,  2 ) =  1.0;
            aXiHat( 1,  2 ) =  1.0;
            aXiHat( 2,  2 ) =  0.0;

            aXiHat( 0,  3 ) = -1.0;
            aXiHat( 1,  3 ) =  1.0;
            aXiHat( 2,  3 ) =  0.0;

            aXiHat( 0,  4 ) =  0.0;
            aXiHat( 1,  4 ) =  0.0;
            aXiHat( 2,  4 ) =  1.0;

            aXiHat( 0,  5 ) =  0.0 ;
            aXiHat( 1,  5 ) = -1.0 ;
            aXiHat( 2,  5 ) =  0.0 ;

            aXiHat( 0,  6 ) =  1.0 ;
            aXiHat( 1,  6 ) =  0.0 ;
            aXiHat( 2,  6 ) =  0.0 ;

            aXiHat( 0,  7 ) =  0.0 ;
            aXiHat( 1,  7 ) =  1.0 ;
            aXiHat( 2,  7 ) =  0.0 ;

            aXiHat( 0,  8 ) = -1.0 ;
            aXiHat( 1,  8 ) =  0.0 ;
            aXiHat( 2,  8 ) =  0.0 ;

            aXiHat( 0,  9 ) = -0.5 ;
            aXiHat( 1,  9 ) = -0.5 ;
            aXiHat( 2,  9 ) =  0.5 ;

            aXiHat( 0, 10 ) =  0.5 ;
            aXiHat( 1, 10 ) = -0.5 ;
            aXiHat( 2, 10 ) =  0.5 ;

            aXiHat( 0, 11 ) =  0.5 ;
            aXiHat( 1, 11 ) =  0.5 ;
            aXiHat( 2, 11 ) =  0.5 ;

            aXiHat( 0, 12 ) = -0.5 ;
            aXiHat( 1, 12 ) =  0.5 ;
            aXiHat( 2, 12 ) =  0.5 ;

            aXiHat( 0, 13 ) =  0.0;
            aXiHat( 1, 13 ) =  0.0;
            aXiHat( 2, 13 ) =  0.0;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 14 >
        ::N(
                const Vector< real > & aXi,
                Matrix< real > & aN ) const
        {
            // Gillette 2016, eq. (3.1), r = 2: the space of PYRA13 and ( xi * eta / t )^2; QUAD9 on the base
            real a, b, t ;
            pyramid_collapse( aXi, a, b, t );

            aN.set_size( 1, 14 );

            aN( 0,  0 ) = 0.25 * ( a - 1.0 ) * ( b - 1.0 ) * t * ( a * b * t + t - 1.0 ) ;
            aN( 0,  1 ) = 0.25 * ( a + 1.0 ) * ( b - 1.0 ) * t * ( a * b * t + 1.0 - t ) ;
            aN( 0,  2 ) = 0.25 * ( a + 1.0 ) * ( b + 1.0 ) * t * ( a * b * t + t - 1.0 ) ;
            aN( 0,  3 ) = 0.25 * ( a - 1.0 ) * ( b + 1.0 ) * t * ( a * b * t + 1.0 - t ) ;
            aN( 0,  4 ) = ( t - 1.0 ) * ( 2.0 * t - 1.0 ) ;
            aN( 0,  5 ) = -0.5 * ( a - 1.0 ) * ( a + 1.0 ) * ( b - 1.0 ) * b * t * t ;
            aN( 0,  6 ) = -0.5 * a * ( a + 1.0 ) * ( b - 1.0 ) * ( b + 1.0 ) * t * t ;
            aN( 0,  7 ) = -0.5 * ( a - 1.0 ) * ( a + 1.0 ) * b * ( b + 1.0 ) * t * t ;
            aN( 0,  8 ) = -0.5 * ( a - 1.0 ) * a * ( b - 1.0 ) * ( b + 1.0 ) * t * t ;
            aN( 0,  9 ) = -( a - 1.0 ) * ( b - 1.0 ) * ( t - 1.0 ) * t ;
            aN( 0, 10 ) = ( a + 1.0 ) * ( b - 1.0 ) * ( t - 1.0 ) * t ;
            aN( 0, 11 ) = -( a + 1.0 ) * ( b + 1.0 ) * ( t - 1.0 ) * t ;
            aN( 0, 12 ) = ( a - 1.0 ) * ( b + 1.0 ) * ( t - 1.0 ) * t ;
            aN( 0, 13 ) = ( a - 1.0 ) * ( a + 1.0 ) * ( b - 1.0 ) * ( b + 1.0 ) * t * t ;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 14 >
        ::dNdXi(
                const Vector< real > & aXi,
                Matrix< real > & adNdXi ) const
        {
            real a, b, t ;
            pyramid_collapse( aXi, a, b, t );

            adNdXi.set_size( 3, 14 );

            adNdXi( 0,  0 ) = 0.25 * ( b - 1.0 ) * ( 2.0 * a * b * t + t - b * t - 1.0 ) ;
            adNdXi( 1,  0 ) = 0.25 * ( a - 1.0 ) * ( 2.0 * a * b * t + t - a * t - 1.0 ) ;
            adNdXi( 2,  0 ) = 0.25 * ( a * b - 1.0 ) * ( 2.0 * a * b * t + 2.0 * t - b * t - a * t - 1.0 ) ;

            adNdXi( 0,  1 ) = 0.25 * ( b - 1.0 ) * ( 2.0 * a * b * t + b * t + 1.0 - t ) ;
            adNdXi( 1,  1 ) = 0.25 * ( a + 1.0 ) * ( 2.0 * a * b * t + 1.0 - a * t - t ) ;
            adNdXi( 2,  1 ) = 0.25 * ( a * b + 1.0 ) * ( 2.0 * a * b * t + b * t + 1.0 - a * t - 2.0 * t ) ;

            adNdXi( 0,  2 ) = 0.25 * ( b + 1.0 ) * ( 2.0 * a * b * t + b * t + t - 1.0 ) ;
            adNdXi( 1,  2 ) = 0.25 * ( a + 1.0 ) * ( 2.0 * a * b * t + a * t + t - 1.0 ) ;
            adNdXi( 2,  2 ) = 0.25 * ( a * b - 1.0 ) * ( 2.0 * a * b * t + b * t + a * t + 2.0 * t - 1.0 ) ;

            adNdXi( 0,  3 ) = 0.25 * ( b + 1.0 ) * ( 2.0 * a * b * t + 1.0 - b * t - t ) ;
            adNdXi( 1,  3 ) = 0.25 * ( a - 1.0 ) * ( 2.0 * a * b * t + a * t + 1.0 - t ) ;
            adNdXi( 2,  3 ) = 0.25 * ( a * b + 1.0 ) * ( 2.0 * a * b * t + a * t + 1.0 - b * t - 2.0 * t ) ;

            adNdXi( 0,  4 ) = 0.0 ;
            adNdXi( 1,  4 ) = 0.0 ;
            adNdXi( 2,  4 ) = 3.0 - 4.0 * t ;

            adNdXi( 0,  5 ) = -a * ( b - 1.0 ) * b * t ;
            adNdXi( 1,  5 ) = -0.5 * ( a - 1.0 ) * ( a + 1.0 ) * ( 2.0 * b - 1.0 ) * t ;
            adNdXi( 2,  5 ) = -0.5 * b * ( 2.0 * a * a * b - a * a - 1.0 ) * t ;

            adNdXi( 0,  6 ) = -0.5 * ( 2.0 * a + 1.0 ) * ( b - 1.0 ) * ( b + 1.0 ) * t ;
            adNdXi( 1,  6 ) = -a * ( a + 1.0 ) * b * t ;
            adNdXi( 2,  6 ) = -0.5 * a * ( 2.0 * a * b * b + b * b + 1.0 ) * t ;

            adNdXi( 0,  7 ) = -a * b * ( b + 1.0 ) * t ;
            adNdXi( 1,  7 ) = -0.5 * ( a - 1.0 ) * ( a + 1.0 ) * ( 2.0 * b + 1.0 ) * t ;
            adNdXi( 2,  7 ) = -0.5 * b * ( 2.0 * a * a * b + a * a + 1.0 ) * t ;

            adNdXi( 0,  8 ) = -0.5 * ( 2.0 * a - 1.0 ) * ( b - 1.0 ) * ( b + 1.0 ) * t ;
            adNdXi( 1,  8 ) = -( a - 1.0 ) * a * b * t ;
            adNdXi( 2,  8 ) = -0.5 * a * ( 2.0 * a * b * b - b * b - 1.0 ) * t ;

            adNdXi( 0,  9 ) = -( b - 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 1,  9 ) = -( a - 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 2,  9 ) = 2.0 * t + a * b - b * t - a * t - 1.0 ;

            adNdXi( 0, 10 ) = ( b - 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 1, 10 ) = ( a + 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 2, 10 ) = a * t + 2.0 * t - b * t - a * b - 1.0 ;

            adNdXi( 0, 11 ) = -( b + 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 1, 11 ) = -( a + 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 2, 11 ) = b * t + a * t + 2.0 * t + a * b - 1.0 ;

            adNdXi( 0, 12 ) = ( b + 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 1, 12 ) = ( a - 1.0 ) * ( t - 1.0 ) ;
            adNdXi( 2, 12 ) = b * t + 2.0 * t - a * t - a * b - 1.0 ;

            adNdXi( 0, 13 ) = 2.0 * a * ( b - 1.0 ) * ( b + 1.0 ) * t ;
            adNdXi( 1, 13 ) = 2.0 * ( a - 1.0 ) * ( a + 1.0 ) * b * t ;
            adNdXi( 2, 13 ) = 2.0 * ( a * b - 1.0 ) * ( a * b + 1.0 ) * t ;
        }

//------------------------------------------------------------------------------

        template<>
        void
        InterpolationFunctionTemplate<
                GeometryType::PYRA, InterpolationType::LAGRANGE, 3, 14 >
        ::d2NdXi2(
                const Vector< real > & aXi,
                Matrix< real > & ad2NdXi2 ) const
        {
            real a, b, t ;
            pyramid_collapse( aXi, a, b, t );

            BELFEM_ERROR( t != 0.0, "the second derivatives of the pyramid functions are unbounded at the apex" );

            ad2NdXi2.set_size( 6, 14 );

            ad2NdXi2( 0,  0 ) = 0.5 * ( b - 1.0 ) * b ;
            ad2NdXi2( 1,  0 ) = 0.5 * ( a - 1.0 ) * a ;
            ad2NdXi2( 2,  0 ) = 0.5 * ( 3.0 * a * a * b * b * t + t - a * b * b * t - a * a * b * t - a * b ) / t ;
            ad2NdXi2( 3,  0 ) = 0.25 * ( 4.0 * a * a * b * t + t - 2.0 * a * b * t - a * a * t - a ) / t ;
            ad2NdXi2( 4,  0 ) = 0.25 * ( 4.0 * a * b * b * t + t - b * b * t - 2.0 * a * b * t - b ) / t ;
            ad2NdXi2( 5,  0 ) = 0.25 * ( 4.0 * a * b * t + 2.0 * t - 2.0 * b * t - 2.0 * a * t - 1.0 ) / t ;

            ad2NdXi2( 0,  1 ) = 0.5 * ( b - 1.0 ) * b ;
            ad2NdXi2( 1,  1 ) = 0.5 * a * ( a + 1.0 ) ;
            ad2NdXi2( 2,  1 ) = 0.5 * ( 3.0 * a * a * b * b * t + a * b * b * t + t + a * b - a * a * b * t ) / t ;
            ad2NdXi2( 3,  1 ) = 0.25 * ( 4.0 * a * a * b * t + 2.0 * a * b * t + t + a - a * a * t ) / t ;
            ad2NdXi2( 4,  1 ) = 0.25 * ( 4.0 * a * b * b * t + b * b * t + b - 2.0 * a * b * t - t ) / t ;
            ad2NdXi2( 5,  1 ) = 0.25 * ( 4.0 * a * b * t + 2.0 * b * t + 1.0 - 2.0 * a * t - 2.0 * t ) / t ;

            ad2NdXi2( 0,  2 ) = 0.5 * b * ( b + 1.0 ) ;
            ad2NdXi2( 1,  2 ) = 0.5 * a * ( a + 1.0 ) ;
            ad2NdXi2( 2,  2 ) = 0.5 * ( 3.0 * a * a * b * b * t + a * b * b * t + a * a * b * t + t - a * b ) / t ;
            ad2NdXi2( 3,  2 ) = 0.25 * ( 4.0 * a * a * b * t + 2.0 * a * b * t + a * a * t - t - a ) / t ;
            ad2NdXi2( 4,  2 ) = 0.25 * ( 4.0 * a * b * b * t + b * b * t + 2.0 * a * b * t - t - b ) / t ;
            ad2NdXi2( 5,  2 ) = 0.25 * ( 4.0 * a * b * t + 2.0 * b * t + 2.0 * a * t + 2.0 * t - 1.0 ) / t ;

            ad2NdXi2( 0,  3 ) = 0.5 * b * ( b + 1.0 ) ;
            ad2NdXi2( 1,  3 ) = 0.5 * ( a - 1.0 ) * a ;
            ad2NdXi2( 2,  3 ) = 0.5 * ( 3.0 * a * a * b * b * t + a * a * b * t + t + a * b - a * b * b * t ) / t ;
            ad2NdXi2( 3,  3 ) = 0.25 * ( 4.0 * a * a * b * t + a * a * t + a - 2.0 * a * b * t - t ) / t ;
            ad2NdXi2( 4,  3 ) = 0.25 * ( 4.0 * a * b * b * t + 2.0 * a * b * t + t + b - b * b * t ) / t ;
            ad2NdXi2( 5,  3 ) = 0.25 * ( 4.0 * a * b * t + 2.0 * a * t + 1.0 - 2.0 * b * t - 2.0 * t ) / t ;

            ad2NdXi2( 0,  4 ) = 0.0 ;
            ad2NdXi2( 1,  4 ) = 0.0 ;
            ad2NdXi2( 2,  4 ) = 4.0 ;
            ad2NdXi2( 3,  4 ) = 0.0 ;
            ad2NdXi2( 4,  4 ) = 0.0 ;
            ad2NdXi2( 5,  4 ) = 0.0 ;

            ad2NdXi2( 0,  5 ) = -( b - 1.0 ) * b ;
            ad2NdXi2( 1,  5 ) = -( a - 1.0 ) * ( a + 1.0 ) ;
            ad2NdXi2( 2,  5 ) = -a * a * b * ( 3.0 * b - 1.0 ) ;
            ad2NdXi2( 3,  5 ) = -0.5 * ( 4.0 * a * a * b - a * a - 1.0 ) ;
            ad2NdXi2( 4,  5 ) = -a * b * ( 2.0 * b - 1.0 ) ;
            ad2NdXi2( 5,  5 ) = -a * ( 2.0 * b - 1.0 ) ;

            ad2NdXi2( 0,  6 ) = -( b - 1.0 ) * ( b + 1.0 ) ;
            ad2NdXi2( 1,  6 ) = -a * ( a + 1.0 ) ;
            ad2NdXi2( 2,  6 ) = -a * ( 3.0 * a + 1.0 ) * b * b ;
            ad2NdXi2( 3,  6 ) = -a * ( 2.0 * a + 1.0 ) * b ;
            ad2NdXi2( 4,  6 ) = -0.5 * ( 4.0 * a * b * b + b * b + 1.0 ) ;
            ad2NdXi2( 5,  6 ) = -( 2.0 * a + 1.0 ) * b ;

            ad2NdXi2( 0,  7 ) = -b * ( b + 1.0 ) ;
            ad2NdXi2( 1,  7 ) = -( a - 1.0 ) * ( a + 1.0 ) ;
            ad2NdXi2( 2,  7 ) = -a * a * b * ( 3.0 * b + 1.0 ) ;
            ad2NdXi2( 3,  7 ) = -0.5 * ( 4.0 * a * a * b + a * a + 1.0 ) ;
            ad2NdXi2( 4,  7 ) = -a * b * ( 2.0 * b + 1.0 ) ;
            ad2NdXi2( 5,  7 ) = -a * ( 2.0 * b + 1.0 ) ;

            ad2NdXi2( 0,  8 ) = -( b - 1.0 ) * ( b + 1.0 ) ;
            ad2NdXi2( 1,  8 ) = -( a - 1.0 ) * a ;
            ad2NdXi2( 2,  8 ) = -a * ( 3.0 * a - 1.0 ) * b * b ;
            ad2NdXi2( 3,  8 ) = -a * ( 2.0 * a - 1.0 ) * b ;
            ad2NdXi2( 4,  8 ) = -0.5 * ( 4.0 * a * b * b - b * b - 1.0 ) ;
            ad2NdXi2( 5,  8 ) = -( 2.0 * a - 1.0 ) * b ;

            ad2NdXi2( 0,  9 ) = 0.0 ;
            ad2NdXi2( 1,  9 ) = 0.0 ;
            ad2NdXi2( 2,  9 ) = -2.0 * ( t - a * b ) / t ;
            ad2NdXi2( 3,  9 ) = -( t - a ) / t ;
            ad2NdXi2( 4,  9 ) = -( t - b ) / t ;
            ad2NdXi2( 5,  9 ) = -( t - 1.0 ) / t ;

            ad2NdXi2( 0, 10 ) = 0.0 ;
            ad2NdXi2( 1, 10 ) = 0.0 ;
            ad2NdXi2( 2, 10 ) = -2.0 * ( t + a * b ) / t ;
            ad2NdXi2( 3, 10 ) = -( t + a ) / t ;
            ad2NdXi2( 4, 10 ) = ( t - b ) / t ;
            ad2NdXi2( 5, 10 ) = ( t - 1.0 ) / t ;

            ad2NdXi2( 0, 11 ) = 0.0 ;
            ad2NdXi2( 1, 11 ) = 0.0 ;
            ad2NdXi2( 2, 11 ) = -2.0 * ( t - a * b ) / t ;
            ad2NdXi2( 3, 11 ) = ( t + a ) / t ;
            ad2NdXi2( 4, 11 ) = ( t + b ) / t ;
            ad2NdXi2( 5, 11 ) = -( t - 1.0 ) / t ;

            ad2NdXi2( 0, 12 ) = 0.0 ;
            ad2NdXi2( 1, 12 ) = 0.0 ;
            ad2NdXi2( 2, 12 ) = -2.0 * ( t + a * b ) / t ;
            ad2NdXi2( 3, 12 ) = ( t - a ) / t ;
            ad2NdXi2( 4, 12 ) = -( t + b ) / t ;
            ad2NdXi2( 5, 12 ) = ( t - 1.0 ) / t ;

            ad2NdXi2( 0, 13 ) = 2.0 * ( b - 1.0 ) * ( b + 1.0 ) ;
            ad2NdXi2( 1, 13 ) = 2.0 * ( a - 1.0 ) * ( a + 1.0 ) ;
            ad2NdXi2( 2, 13 ) = 2.0 * ( 3.0 * a * a * b * b + 1.0 ) ;
            ad2NdXi2( 3, 13 ) = 4.0 * a * a * b ;
            ad2NdXi2( 4, 13 ) = 4.0 * a * b * b ;
            ad2NdXi2( 5, 13 ) = 4.0 * a * b ;
        }

//------------------------------------------------------------------------------
    }
}


#endif //BELFEM_CL_IF_PYRA14_HPP
