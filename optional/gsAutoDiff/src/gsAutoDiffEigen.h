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

// Eigen's numext functions (sqrt, abs2) deduce their return type from the
// argument. For an unevaluated autodiff expression (e.g. residualNorm2 /
// rhsNorm2 in ConjugateGradient, or the scaled entries in stable_norm) that
// type is the expression itself, and the lazy expression returned by
// autodiff's operators cannot convert to it. Evaluate the expression into its
// Dual type first.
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
    };                                                                  \
    template<TPARAMS> struct abs2_retval<EXPR>                          \
    { typedef autodiff::detail::DualType<EXPR> type; };                 \
    template<TPARAMS> struct abs2_impl<EXPR>                            \
    {                                                                   \
        typedef autodiff::detail::DualType<EXPR> DualT;                 \
        static inline DualT run(const EXPR & x)                         \
        { const DualT v(x); return DualT(v * v); }                      \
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

// numext::maxi/mini take both arguments as the same type T. Mixing a Dual with
// an unevaluated autodiff expression (e.g. maxi(m_initialShift, RealScalar(2) *
// m_shift) in IncompleteCholesky) makes the deduction fail. Evaluate the
// expression into the Dual type first.
namespace numext {

#define GISMO_AUTODIFF_EIGEN_MINMAX(NAME, CMP)                                \
    template<typename X, typename Y, typename std::enable_if<                 \
        autodiff::detail::isDual<X> && autodiff::detail::isExpr<Y> &&        \
        !std::is_same<X, Y>::value, int>::type = 0>                           \
    EIGEN_ALWAYS_INLINE X NAME(const X & x, const Y & y)                      \
    { const X v(y); return (x CMP v) ? v : x; }                               \
    template<typename X, typename Y, typename std::enable_if<                 \
        !autodiff::detail::isDual<X> && autodiff::detail::isExpr<X> &&       \
        autodiff::detail::isDual<Y>, int>::type = 0>                          \
    EIGEN_ALWAYS_INLINE Y NAME(const X & x, const Y & y)                      \
    { const Y u(x); return (u CMP y) ? y : u; }

GISMO_AUTODIFF_EIGEN_MINMAX(maxi, <)
GISMO_AUTODIFF_EIGEN_MINMAX(mini, >)
#undef GISMO_AUTODIFF_EIGEN_MINMAX

} // namespace numext
} // namespace Eigen

#ifdef GISMO_AUTODIFF_DEFINED_EIGEN
#undef Eigen
#undef GISMO_AUTODIFF_DEFINED_EIGEN
#endif