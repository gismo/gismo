/** @file gsAutoDiffEigen.h

    @brief Provides Eigen integration for autodiff types
    
    This file provides Eigen support for autodiff types.
    The Eigen library already provides NumTraits specializations for autodiff types
    when including the appropriate autodiff headers.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst

*/

#pragma once

// This header must be included AFTER gsLinearAlgebra.h to ensure
// Eigen plugins are properly set up before autodiff's eigen.hpp
// files include Eigen/Core.

// Ensure Eigen plugins are defined if not already
#ifndef EIGEN_MATRIXBASE_PLUGIN
#define EIGEN_MATRIXBASE_PLUGIN <gsMatrix/gsMatrixAddons.h>
#endif

#ifndef Eigen
#define Eigen gsEigen
#define GISMO_AUTODIFF_DEFINED_EIGEN
#endif

#include <Eigen/Core>

// Suppress warnings from autodiff library headers
#ifdef __GNUC__
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wparentheses"
#endif

#include <autodiff/forward/real/eigen.hpp>
#include <autodiff/forward/dual/eigen.hpp>
#include <autodiff/reverse/var/eigen.hpp>

#ifdef __GNUC__
#pragma GCC diagnostic pop
#endif

// Eigen's numext::sqrt deduces its return type from the argument. For an
// unevaluated autodiff expression (e.g. residualNorm2 / rhsNorm2 in
// ConjugateGradient) that type is the expression itself, and the lazy
// SqrtExpr returned by autodiff's sqrt cannot convert to it. Evaluate the
// expression into its Dual type first.
namespace Eigen {
namespace internal {

#define GISMO_AUTODIFF_EIGEN_SQRT(TPARAMS, EXPR)                         \
    template<TPARAMS> struct sqrt_retval<EXPR>                          \
    { typedef autodiff::detail::DualType<EXPR> type; };                 \
    template<TPARAMS> struct sqrt_impl<EXPR>                            \
    {                                                                   \
        typedef autodiff::detail::DualType<EXPR> DualT;                 \
        static inline DualT run(const EXPR & x)                         \
        { return DualT(autodiff::detail::sqrt(DualT(x))); }             \
    };

#define GISMO_COMMA ,
GISMO_AUTODIFF_EIGEN_SQRT(typename Op GISMO_COMMA typename R,
                          autodiff::detail::UnaryExpr<Op GISMO_COMMA R>)
GISMO_AUTODIFF_EIGEN_SQRT(typename Op GISMO_COMMA typename L GISMO_COMMA typename R,
                          autodiff::detail::BinaryExpr<Op GISMO_COMMA L GISMO_COMMA R>)
GISMO_AUTODIFF_EIGEN_SQRT(typename Op GISMO_COMMA typename L GISMO_COMMA typename C GISMO_COMMA typename R,
                          autodiff::detail::TernaryExpr<Op GISMO_COMMA L GISMO_COMMA C GISMO_COMMA R>)
#undef GISMO_COMMA
#undef GISMO_AUTODIFF_EIGEN_SQRT

} // namespace internal
} // namespace Eigen

#ifdef GISMO_AUTODIFF_DEFINED_EIGEN
#undef Eigen
#undef GISMO_AUTODIFF_DEFINED_EIGEN
#endif