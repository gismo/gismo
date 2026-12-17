/** @file normalDeriv_expr.h

    @brief Defines the normalDeriv expression

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris
               H.M. Verhelst
*/

#pragma once

#include <gsUtils/gsCombinatorics.h>
#include <gsTensor/gsTensorBasis.h>

namespace gismo
{
namespace internal
{

/// Number of scalar entries per active basis function in the k-th block of
/// gsFuncData::values, for a parametric domain of dimension \a d: the number
/// of distinct partial derivatives of total order \a k, i.e. the number of
/// weak compositions of \a k into \a d non-negative parts.
///
/// values[1] and values[2] are laid out by gsTensorBasis::evalAllDers_into
/// (pure derivatives, then mixed ones) rather than by the general composition
/// walk used for k>=3, hence the two special cases.
inline index_t normalDerivBlockSize(const index_t k, const short_t d)
{
    return 1==k ? d : (2==k ? d*(d+1)/2 : (index_t)numCompositions(k,d));
}

/// Row offset, within the k-th block of gsFuncData::values, of the pure
/// partial derivative @f$ \partial^k / \partial \xi_{dir}^k @f$.
///
/// For k=1,2 the pure derivatives occupy the first \a d rows of their block
/// (see normalDerivBlockSize()), so the offset is simply \a dir. For k>=3 the
/// composition-walk order used by gsTensorBasis::evalAllDers_into is not a
/// closed form in \a dir, so the offset is found by replicating the same walk
/// (firstComposition/nextComposition, gsUtils/gsCombinatorics.h) and counting
/// steps until the pure composition (0,..,k,..,0) with the \a k in slot
/// \a dir is reached. The walk allocates; callers cache the result.
inline index_t normalDerivPureOffset(const index_t k, const short_t d, const short_t dir)
{
    if (k <= 2) return dir;
    gsVector<unsigned> cc;
    firstComposition(static_cast<unsigned>(k), d, cc);
    index_t off = 0;
    do { if ( cc[dir] == static_cast<unsigned>(k) ) return off; ++off; }
    while ( nextComposition(cc) );
    GISMO_ERROR("normalDeriv: pure derivative of order "<<k<<" in direction "<<dir<<" not found");
}

/// Largest absolute off-diagonal entry of a square matrix, without
/// temporaries. Used to assert (debug builds only) that a geometry map's
/// Jacobian is (numerically) diagonal.
template<class Mat>
inline typename Mat::Scalar normalDerivOffDiagMax(const Mat & J)
{
    typename Mat::Scalar m = 0;
    for (index_t j = 0; j != J.cols(); ++j)
        for (index_t i = 0; i != J.rows(); ++i)
            if (i != j) m = math::max(m, math::abs(J(i,j)));
    return m;
}

/// True if the square matrix \a J is diagonal up to the relative tolerance
/// @f$ \max_{i\neq j}|J_{ij}| \le \sqrt{\varepsilon}\,\max_i|J_{ii}| @f$,
/// with @f$ \varepsilon @f$ the machine epsilon of the scalar type.
template<class Mat>
inline bool normalDerivIsDiagonal(const Mat & J)
{
    typedef typename Mat::Scalar Scalar;
    Scalar dmax = 0;
    for (index_t i = 0; i != J.rows(); ++i)
        dmax = math::max(dmax, math::abs(J(i,i)));
    return normalDerivOffDiagMax(J) <= math::sqrt(math::numeric_limits<Scalar>::epsilon()) * dmax;
}

/// True if every piece of \a fs is a tensor B-spline basis
/// (gsTensorBasis<d,T>, d=1..4), whose evalAllDers_into delivers correct
/// derivatives of every order.
template<class T>
inline bool normalDerivTensorSource(const gsFunctionSet<T> & fs)
{
    for (index_t p = 0; p != fs.nPieces(); ++p)
    {
        const gsFunctionSet<T> & pc = fs.piece(p);
        if ( nullptr == dynamic_cast<const gsTensorBasis<1,T>*>(&pc) &&
             nullptr == dynamic_cast<const gsTensorBasis<2,T>*>(&pc) &&
             nullptr == dynamic_cast<const gsTensorBasis<3,T>*>(&pc) &&
             nullptr == dynamic_cast<const gsTensorBasis<4,T>*>(&pc) )
            return false;
    }
    return true;
}

}// namespace internal

namespace expr
{

/**
 * @brief Expression for the pure k-th derivative of a finite element variable
 *        in the +\f$\xi_{dir}\f$ parametric direction, scaled to a physical
 *        derivative under an axis-aligned affine geometry map.
 *
 * Building block of the Hoang et al. (2019, CMAME 344) ghost/skeleton
 * penalty, which needs the jump @f$[\![\partial^k_n u]\!]@f$ on background-
 * mesh faces: for a @f$C^{k-1}@f$ spline of degree @f$k@f$, only the k-th
 * normal derivative can jump across an element face, all lower derivatives
 * being continuous by construction. Concretely,
 * @f[
 *   \mathrm{normalDeriv}(u,G,k)_r = \frac{\partial^k u_r/\partial\xi_{dir}^k}{J(dir,dir)^k},
 *   \qquad dir = \text{G.data().side.direction()},\ J = \text{G.data().jacobian()},
 * @f]
 * i.e. the derivative always taken in the *increasing* \f$\xi_{dir}\f$
 * direction, regardless of which of the two opposite sides of the face is
 * being evaluated. This is deliberate, not an oversight: it is exactly what
 * makes \f$\mathrm{normalDeriv}_{\text{left}} - \mathrm{normalDeriv}_{\text{right}}\f$ the
 * correct face jump for two elements sharing a face (their \c boxSide%s have
 * opposite \c parameter()). Consequently \c normalDeriv only equals the physical
 * outward-normal derivative \f$\partial^k u/\partial n^k\f$ up to a sign: on
 * a side with \c parameter()\c ==false (e.g. west/south) the outward normal
 * points in the *decreasing* \f$\xi_{dir}\f$ direction, so
 * \f$\partial^k u/\partial n^k = (-1)^k\,\mathrm{normalDeriv}(u,G,k)\f$ there, while
 * on a \c parameter()\c ==true side (east/north) the two agree exactly; for
 * even \a k the sign cancels and the two always agree.
 * In debug builds (\c GISMO_ASSERT enabled) \c eval() asserts that the
 * Jacobian @f$J@f$ of \a G is diagonal at every evaluation point, relative to
 * the machine epsilon @f$\varepsilon@f$ of the scalar type:
 * @f$ \max_{i\neq j}|J_{ij}| \le \sqrt{\varepsilon}\,\max_i|J_{ii}| @f$.
 * In Release nothing is checked and the caller is responsible for an
 * axis-aligned map. The assertion only detects off-diagonal entries, i.e.
 * rotated, sheared or otherwise
 * non-axis-aligned maps -- it does \em not test whether \a G is affine.
 * A map whose Jacobian is diagonal at every point but varies in space (a
 * non-uniform axis-aligned reparametrisation @f$ x_i = g_i(\xi_i) @f$ with
 * @f$ g_i @f$ nonlinear) therefore passes. Since \c normalDeriv ignores
 * @f$ \mathrm{hess}(G) @f$ and only divides by @f$ J(dir,dir)^k @f$, such a
 * map is still exact for @f$ k=1 @f$ (@f$ J^{-T} @f$ is diagonal there, so
 * @f$ \partial u/\partial x_{dir} = (\partial u/\partial\xi_{dir})/J(dir,dir) @f$)
 * but wrong for @f$ k\ge2 @f$: e.g. in 1-D
 * @f$ \partial^2u/\partial x^2 = u_{\xi\xi}/x'^2 - u_\xi\,x''/x'^3 @f$, and
 * \c normalDeriv returns only the first term. The caller is responsible for ensuring
 * \a G is axis-aligned affine when @f$ k\ge2 @f$.
 *
 * \c normalDeriv is valid only where a side is set (boundary, interface,
 * skeleton or ghost loops): volume loops and point evaluations (\c assemble,
 * \c assembleJacobian, \c integral/\c max/\c min, \c eval) reject it with a
 * \c GISMO_ENSURE before evaluating, while \c eval() of this expression only
 * asserts.
 *
 * For a scalar source (\c dim()==1, e.g. a pressure space or a plain
 * \c gsFeVariable) the result is the \f$na\times 1\f$ column of per-active-
 * function derivatives. For a \a d-component space (\c dim()==d, e.g. a
 * velocity space built via \c getSpace(basis,d)) the result is instead the
 * block-diagonal \f$(na\cdot d)\times d\f$ matrix with the same \f$na\times 1\f$
 * column repeated once per component in column \a c, rows
 * \f$[c\cdot na,(c+1)\cdot na)\f$, zero elsewhere -- the same layout
 * \c symbol_expr::eval() uses for a space's value expression, so that
 * \c normalDeriv(v,...)\ *\ normalDeriv(v,...).tr() assembles the block-diagonal-per-component
 * matrix a d-component ghost penalty needs.
 *
 * @ingroup Expressions
 * @tparam E The expression type
 */
template<class E>
class normalDeriv_expr : public _expr<normalDeriv_expr<E> >
{
    typename E::Nested_t _u;
    typename gsGeometryMap<typename E::Scalar>::Nested_t _G;
    index_t _k;
    // Layout of the k-th derivative block for the parametric dimension _cd
    // (-1: not yet computed); depends only on (k, d, dir), so it is computed
    // once instead of at every point.
    mutable short_t _cd;
    mutable index_t _bsz;
    mutable index_t _off[4];

public:
    typedef typename E::Scalar Scalar;
    enum {Space = E::Space, ScalarValued = 0, ColBlocks = 0};

    normalDeriv_expr(const E & u, const gsGeometryMap<Scalar> & G, const index_t k)
    : _u(u), _G(G), _k(k), _cd(-1), _bsz(0)
    { GISMO_ENSURE(k >= 1, "normalDeriv: the derivative order must be >= 1 (got "<<k<<")."); }

    mutable gsMatrix<Scalar> res;
    const gsMatrix<Scalar> & eval(const index_t pt) const
    {
        const gsFuncData<Scalar> & fd = _u.data();
        GISMO_ASSERT( 0 != _G.data().side.index(),
                      "normalDeriv: the geometry map has no side set; normalDeriv is only valid "
                      "inside a boundary or face loop." );
        GISMO_ASSERT( _k < (index_t)fd.values.size() && 0 != fd.values[_k].rows(),
                      "normalDeriv: derivatives of order "<<_k<<" not computed" );

        const short_t d   = _u.parDim();
        const short_t dir = _G.data().side.direction();
        if (d != _cd) updateLayout(d);
        const index_t bsz = _bsz;
        const index_t off = (_k <= 2) ? dir : _off[dir];
        const index_t na  = fd.actives.rows();

        // Jt is the Jacobian transposed, J(i,j)==Jt(j,i). It is held by value:
        // gsFuncData::jacobian() returns an Eigen Transpose nesting a temporary
        // view by reference, which dangles when stored.
        const typename gsFuncData<Scalar>::matrixView Jt =
            _G.data().values[1].reshapeCol(pt, _G.data().dim.first, _G.data().dim.second);
        GISMO_ASSERT( internal::normalDerivIsDiagonal(Jt),
                      "normalDeriv: the geometry map's Jacobian is not diagonal (axis-aligned)" );

        const Scalar s = math::pow(Jt(dir,dir), (Scalar)_k);
        const index_t dm = _u.dim();
        res.setZero(na*dm, dm);
        for (index_t c = 0; c != dm; ++c)
            for (index_t i = 0; i != na; ++i)
                res(c*na + i, c) = fd.values[_k](i*bsz + off, pt) / s;
        return res;
    }

    /// Recomputes the cached block layout for parametric dimension \a d
    void updateLayout(const short_t d) const
    {
        GISMO_ASSERT(_k <= 2 || d <= 4, "normalDeriv: k>=3 requires a parametric dimension <= 4");
        _bsz = internal::normalDerivBlockSize(_k, d);
        if (_k >= 3)
            for (short_t r = 0; r != d; ++r)
                _off[r] = internal::normalDerivPureOffset(_k, d, r);
        _cd = d;
    }

    index_t rows() const { return _u.data().actives.rows() * _u.dim(); }
    index_t cols() const { return _u.dim(); }

    index_t cardinality_impl() const { return _u.cardinality_impl(); }

    void parse(gsExprHelper<Scalar> & evList) const
    {
        GISMO_ENSURE( 0 != (int)Space || 1 == _u.dim(),
                      "normalDeriv: a vector-valued source is supported for spaces only; "
                      "a function-backed variable carries its components in the rows "
                      "of gsFuncData::values (actives.rows()==1), which the "
                      "block-diagonal layout cannot express." );

        // k>=3 needs a tensor B-spline basis on every piece, checked once here
        // rather than per point: a THB basis returns order-3 values from
        // evalAllDers_into, but they are wrong, and the generic
        // gsFunctionSet::evalAllDers_into errors for order>2.
        // TODO: lift once gsTHBSplineBasis delivers correct order-3 derivatives.
        GISMO_ENSURE( _k <= 2 || internal::normalDerivTensorSource(_u.source()),
                      "normalDeriv(u,G,k) with k>=3 requires a tensor B-spline basis on every "
                      "patch; hierarchical (THB) bases return wrong order-3 values." );

        evList.add(_u);
        evList.add(_G);
        evList.setNeedsSide();
        _u.data().flags |= NEED_ACTIVE | NEED_VALUE | NEED_DERIV_N;
        _u.data().derivOrder = math::max(_u.data().derivOrder, _k);
        _G.data().flags |= NEED_DERIV;
    }

    const gsFeSpace<Scalar> & rowVar() const {return _u.rowVar();}
    const gsFeSpace<Scalar> & colVar() const {return gsNullExpr<Scalar>::get();}

    void print(std::ostream &os) const
    { os << "normalDeriv("; _u.print(os); os << "," << _k << ")"; }
};

/**
 * @brief Expression for the pure k-th normal derivative of a finite element
 *        solution; see normalDeriv_expr for the definition.
 * @ingroup Expressions
 * @tparam T The expression type
 */
template<class T>
class normalDeriv_expr<gsFeSolution<T> > : public _expr<normalDeriv_expr<gsFeSolution<T> > >
{
protected:
    const gsFeSolution<T> _u;
    typename gsGeometryMap<T>::Nested_t _G;
    index_t _k;
    mutable short_t _cd;
    mutable index_t _bsz;
    mutable index_t _off[4];

public:
    typedef T Scalar;
    enum {Space = 0, ScalarValued = 0, ColBlocks = 0};

    normalDeriv_expr(const gsFeSolution<T> & u, const gsGeometryMap<T> & G, const index_t k)
    : _u(u), _G(G), _k(k), _cd(-1), _bsz(0)
    { GISMO_ENSURE(k >= 1, "normalDeriv: the derivative order must be >= 1 (got "<<k<<")."); }

    mutable gsMatrix<T> res;
    const gsMatrix<T> & eval(const index_t pt) const
    {
        GISMO_ASSERT(_u.check(), "Invalid state in gsFeSolution");
        const gsFuncData<T> & fd = _u.data();
        GISMO_ASSERT( 0 != _G.data().side.index(),
                      "normalDeriv: the geometry map has no side set; normalDeriv is only valid "
                      "inside a boundary or face loop." );
        GISMO_ASSERT( _k < (index_t)fd.values.size() && 0 != fd.values[_k].rows(),
                      "normalDeriv: derivatives of order "<<_k<<" not computed" );

        const gsDofMapper & map = _u.mapper();
        res.setZero(_u.dim(), 1); // scalar, but per component

        const short_t d   = _u.parDim();
        const short_t dir = _G.data().side.direction();
        if (d != _cd) updateLayout(d);
        const index_t bsz = _bsz;
        const index_t off = (_k <= 2) ? dir : _off[dir];

        // Jt is the Jacobian transposed, held by value (see normalDeriv_expr).
        const typename gsFuncData<T>::matrixView Jt =
            _G.data().values[1].reshapeCol(pt, _G.data().dim.first, _G.data().dim.second);
        GISMO_ASSERT( internal::normalDerivIsDiagonal(Jt),
                      "normalDeriv: the geometry map's Jacobian is not diagonal (axis-aligned)" );
        const T s = math::pow(Jt(dir,dir), (T)_k);

        auto & act = fd.actives.col(1 == fd.actives.cols() ? 0:pt );
        for (index_t c = 0; c!= _u.dim(); c++)
            for (index_t i = 0; i!=fd.actives.rows(); ++i)
            {
                const index_t ii = map.index(act[i], fd.patchId, c);
                const T val = fd.values[_k](i*bsz + off, pt) / s;
                if ( map.is_free_index(ii) ) // DoF value is in the solVector
                    res.at(c) += _u.coefs().at(ii) * val;
                else
                    res.at(c) += _u.fixedPart().at( map.global_to_bindex(ii) ) * val;
            }
        return res;
    }

    /// Recomputes the cached block layout for parametric dimension \a d
    void updateLayout(const short_t d) const
    {
        GISMO_ASSERT(_k <= 2 || d <= 4, "normalDeriv: k>=3 requires a parametric dimension <= 4");
        _bsz = internal::normalDerivBlockSize(_k, d);
        if (_k >= 3)
            for (short_t r = 0; r != d; ++r)
                _off[r] = internal::normalDerivPureOffset(_k, d, r);
        _cd = d;
    }

    index_t rows() const { return _u.dim(); }
    index_t cols() const { return 1; }

    void parse(gsExprHelper<Scalar> & evList) const
    {
        // See normalDeriv_expr::parse(): k>=3 needs tensor B-spline pieces.
        GISMO_ENSURE( _k <= 2 || internal::normalDerivTensorSource(_u.space().source()),
                      "normalDeriv(u,G,k) with k>=3 requires a tensor B-spline basis on every "
                      "patch; hierarchical (THB) bases return wrong order-3 values." );

        evList.add(_u.space());
        evList.add(_G);
        evList.setNeedsSide();
        _u.data().flags |= NEED_ACTIVE | NEED_VALUE | NEED_DERIV_N;
        _u.data().derivOrder = math::max(_u.data().derivOrder, _k);
        _G.data().flags |= NEED_DERIV;
    }

    const gsFeSpace<Scalar> & rowVar() const {return gsNullExpr<T>::get();}
    const gsFeSpace<Scalar> & colVar() const {return gsNullExpr<T>::get();}

    void print(std::ostream &os) const { os << "normalDeriv(s," << _k << ")"; }
};

/**
 * @brief Returns the pure k-th derivative of an expression in the
 *        +\f$\xi_{dir}\f$ parametric direction (\a dir taken from \a G's
 *        side), side-independent -- see normalDeriv_expr for the sign relation to
 *        the physical outward-normal derivative.
 * @ingroup Expressions
 * @param u The expression
 * @param G The geometry map (its side determines the direction)
 * @param k The derivative order
 */
template<class E> EIGEN_STRONG_INLINE
normalDeriv_expr<E> normalDeriv(const symbol_expr<E> & u,
                const gsGeometryMap<typename E::Scalar> & G, const index_t k)
{ return normalDeriv_expr<E>(u, G, k); }

/**
 * @brief Returns the pure k-th derivative of a finite element solution in the
 *        +\f$\xi_{dir}\f$ parametric direction (\a dir taken from \a G's
 *        side), side-independent -- see normalDeriv_expr for the sign relation to
 *        the physical outward-normal derivative.
 * @ingroup Expressions
 * @param u The solution
 * @param G The geometry map (its side determines the direction)
 * @param k The derivative order
 */
template<class T> EIGEN_STRONG_INLINE
normalDeriv_expr<gsFeSolution<T> > normalDeriv(const gsFeSolution<T> & u,
                               const gsGeometryMap<T> & G, const index_t k)
{ return normalDeriv_expr<gsFeSolution<T> >(u, G, k); }

}// namespace expr
} // namespace gismo
