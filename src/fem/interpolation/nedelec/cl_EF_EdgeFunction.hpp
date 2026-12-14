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

#ifndef BELFEM_CL_EF_EDGEFUNCTION_HPP
#define BELFEM_CL_EF_EDGEFUNCTION_HPP

#include "typedefs.hpp"
#include "Mesh_Enums.hpp"
#include "cl_Vector.hpp"
#include "cl_Matrix.hpp"
#include "assert.hpp"

namespace belfem
{
    namespace mesh
    {
        class Element ;
    }

    namespace fem
    {
        class Element ;

        /**
         * the edge function base class
         *
         * @ingroup grp_fem_interpolation
         * @see @ref fem_interpolation_nedelec
         */
        class EdgeFunction
        {
//------------------------------------------------------------------------------
        protected:
//------------------------------------------------------------------------------

            //! the Geometry Jacobian (transposed)
            Matrix< real > mJ;

            //! the inverse of the Geometry Jacobian (transposed)
            Matrix< real > mInvJ;

            //! the determinant of the Geometry Jacobian
            real mDetJ = BELFEM_QUIET_NAN ;

            //! the absolute value determinant of the Geometry Jacobian
            real mAbsDetJ = BELFEM_QUIET_NAN ;

            // values for the shape function
            Matrix< real > mE ;

            //! matrix containing the curl for the H-Function
            Matrix< real > mC ;

            //! G( aIndex ) returns a ( d*d ) x nDofs matrix of basis gradients at integration
            //! point aIndex, where d is the spatial dimension and nDofs counts degrees of freedom.
            //! Column e stores grad( w_e ) in column-major order.
            //!     G( i + d*j, e ) = d ( w_e )_j / d x_i
            //! For coefficients q, div h = sum_i G( i + d*i, : ) * q.
            //! Curl must reproduce C() to round-off. In 3D its components are
            //! ( G( 7, : ) - G( 5, : ), G( 2, : ) - G( 6, : ), G( 3, : ) - G( 1, : ) ) * q.
            //! In 2D, curl h = ( G( 2, : ) - G( 1, : ) ) * q.
            //! Subclass constructors size mGrad alongside mE and mC. EF_LINE3 leaves mGrad
            //! and mC unsized pending a gradient contract for its one-dimensional manifold.
            //! The name mGrad avoids shadowing by the subclasses' shape-coefficient matrix mG.
            Matrix< real > mGrad ;

            //! sum of all weights
            real mSumW ;
            uint mNumDofs ;

//------------------------------------------------------------------------------
        public:
//------------------------------------------------------------------------------

            /**
             * trivial constructor
             */
            EdgeFunction() = default;

//------------------------------------------------------------------------------

            /**
             * trivial destructor
             */
            virtual ~EdgeFunction() = default;

//------------------------------------------------------------------------------

            /**
             * links the shape function with the element and precomputes data
             * @param aElement
             */
             virtual void
             link( Element * aElement ) = 0 ;

//------------------------------------------------------------------------------

             /**
              * only needed for higher order elements
              * @param aXi
              */
             virtual void
             precompute( const Matrix< real > & aXi ) = 0 ;

//------------------------------------------------------------------------------

            // compute the edge function
            virtual const Matrix< real > &
            E( const uint aIndex ) ;

//------------------------------------------------------------------------------

            // compute the curl function
            virtual const Matrix< real > &
            C( const uint aIndex = 0 ) = 0 ;

//------------------------------------------------------------------------------

            // compute the gradient operator of the edge function
            // ( layout contract: see the mGrad member documentation )
            virtual const Matrix< real > &
            G( const uint aIndex = 0 ) = 0 ;

//------------------------------------------------------------------------------

            /**
             * returns the current value of the determinant
             */
            real
            det_J() const ;

//------------------------------------------------------------------------------

            /**
             * returns the current value of the determinant
             */
            real
            abs_det_J() const ;

//------------------------------------------------------------------------------

            /**
             * returns the sum of all integration weights
             */
            real
            sum_w() const ;

//------------------------------------------------------------------------------

            /**
             *
             * @return number of dofs for this element
             */
            uint
            ndofs() const ;

//------------------------------------------------------------------------------

            virtual void
            update_nabla( const uint aIndex );

//------------------------------------------------------------------------------
        };
//------------------------------------------------------------------------------

        inline uint
        EdgeFunction::ndofs() const
        {
            return mNumDofs ;
        }

//------------------------------------------------------------------------------

        inline real
        EdgeFunction::sum_w() const
        {
            return mSumW ;
        }

//------------------------------------------------------------------------------

        inline real
        EdgeFunction::det_J() const
        {
            return mDetJ;
        }

//------------------------------------------------------------------------------

        inline real
        EdgeFunction::abs_det_J() const
        {
            return mAbsDetJ ;
        }

//------------------------------------------------------------------------------

        inline const Matrix <real> &
        EdgeFunction::E( const uint aIndex )
        {
            BELFEM_ERROR( false, "Invalid call to edge function");
            return mE;
        }

//------------------------------------------------------------------------------

        inline const Matrix <real> &
        EdgeFunction::C( const uint aIndex )
        {
            BELFEM_ERROR( false, "Invalid call to curl function");
            return mC;
        }

//------------------------------------------------------------------------------

        inline void
        EdgeFunction::update_nabla( const uint aIndex )
        {
            BELFEM_ERROR( false, "Invalid call to update_nabla()");
        }

//------------------------------------------------------------------------------

    } /* end namespace fem */
}  /* end namespace belfem */


#endif //BELFEM_CL_EF_EDGEFUNCTION_HPP
