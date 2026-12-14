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

/**
 * @file
 * @brief Eigenvalues of a general square matrix.
 * @ingroup grp_linalg
 */

/**
 * @fn int_t belfem::eigen( const Matrix<real> & aMatrix, Vector<real> & aValues,
 *                          const bool aAbortOnComplex )
 * @brief Eigenvalues of a general square matrix.
 * @ingroup grp_linalg
 *
 * An eigenvalue counts as complex when the magnitude of its imaginary part exceeds
 * BELFEM_EPSILON. By default, BELFEM_ERROR reports the first such index and its
 * imaginary part. With @p aAbortOnComplex set to false, complex entries are written
 * as BELFEM_QUIET_NAN.
 *
 * @param aMatrix          square matrix
 * @param aValues          eigenvalues in backend order, resized to the matrix order
 * @param aAbortOnComplex  flag for aborting on the first complex eigenvalue (default true)
 * @return the number of eigenvalues found to be complex
 */

/**
 * @fn void belfem::eigen_sym( const Matrix<real> & aMatrix, Vector<real> & aValues )
 * @brief Eigenvalues of a symmetric matrix.
 * @ingroup grp_linalg
 *
 * Both backends compute eigenvalues from the upper triangle. Armadillo may warn about
 * asymmetry before solving.
 *
 * @param aMatrix square, symmetric matrix
 * @param aValues eigenvalues in ascending order, resized to the matrix order
 */

#ifndef BELFEM_FN_EIGEN_HPP
#define BELFEM_FN_EIGEN_HPP

#ifdef BELFEM_ARMADILLO
#include "fn_AR_eigen.hpp"
#elif  BELFEM_BLAZE
#include "fn_BZ_eigen.hpp"
#endif

#endif //BELFEM_FN_EIGEN_HPP
