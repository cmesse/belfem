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
 * @brief Least-squares polynomial fit.
 * @ingroup grp_linalg
 *
 * @p aX and @p aY must have the same length, which must exceed the requested degree.
 * The first and last entry of @p aX must differ to avoid division by zero.
 * With n samples, both backends scale the abscissa by `( n - 1 ) / ( aX(n-1) - aX(0) )`
 * to improve conditioning and then scale the coefficients back.
 *
 * The coefficient vector is resized to degree + 1. `aCoeffs(0)` is the coefficient
 * of the highest power and the last entry is the constant term.
 */

#ifndef BELFEM_FN_POLYFIT_HPP
#define BELFEM_FN_POLYFIT_HPP

#ifdef BELFEM_ARMADILLO
#include "fn_AR_polyfit.hpp"
#elif  BELFEM_BLAZE
#include "fn_BZ_polyfit.hpp"
#endif

#endif //BELFEM_FN_POLYFIT_HPP
