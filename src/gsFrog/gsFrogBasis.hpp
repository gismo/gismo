/** @file gsFrogBasis.hpp

    @brief Implementation of gsFrogBasis.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#include <gsAssembler/gsGaussRule.h>
#include <gsMatrix/gsSparseSolver.h>
#include <gsSolver/gsConjugateGradient.h>
#include <gsFrog/gsFrogLoader.hpp>

namespace gismo
{

namespace internal
{

/// Solve the (possibly singular but consistent) normal equations \a M c = \a rhs
/// and return the solution minimizing, over all least-squares solutions, the
/// localized quadratic objective
///     sum_{i not near any EV} c_i^2  +  sum_k sum_{i in E_k} (c_i - mean(E_k))^2,
/// i.e. min c^T Q c with  Q = I - sum_k 1_{E_k} 1_{E_k}^T / |E_k|.
/// \a evDofRanges holds the nEV+1 boundaries of the EV dof sets E_k (template
/// dofs per EV; see gsFrogBasis::evDofRanges). If empty, Q = I and the
/// min-norm solution is returned.
///
/// The constrained problem  min c^T Q c  s.t.  M c = rhs  is solved exactly
/// (no regularization) through its KKT system, introducing one mean variable
/// m_k per EV to keep the system sparse (size 2n+nEV):
///     [ 2I   -2*1_{E_k}  M^T ] [c]   [0  ]
///     [ -2*1_{E_k}^T  2|E_k| 0 ] [m] = [0  ]
///     [ M     0          0    ] [l]   [rhs]
/// The KKT matrix is nonsingular iff no nonzero ker(M) vector is constant on
/// each E_k and zero outside, which holds when the basis has the
/// partition-of-unity property. Solved with one sparse LU factorization.
/// Fallback (exact, dense, for n <= 4000): eigendecomposition of M, then
/// project a particular solution via c* = c_p - N (QN)^+ Q c_p with N an
/// orthonormal basis of ker(M). CG on a Tikhonov-shifted M is the last
/// resort; note that a plain shift (M + eps*I) does NOT select the minimizer
/// numerically, because the ker(M) component of the returned vector is
/// arbitrary rounding-level noise amplified by 1/eps.
template<class T>
gsMatrix<T> gsFrogSolveMinVariance(const gsSparseMatrix<T> & M,
                                   gsVector<T> & rhs,
                                   const std::vector<index_t> & evDofRanges)
{
    const index_t n = rhs.size();
    GISMO_ASSERT(M.rows() == n && M.cols() == n,
                 "gsFrogSolveMinVariance: M must be square of size rhs.");
    GISMO_ASSERT(evDofRanges.empty() || evDofRanges.back() <= n,
                 "gsFrogSolveMinVariance: evDofRanges exceed the dof count.");
    const index_t nEV = evDofRanges.empty() ? 0
                                           : static_cast<index_t>(evDofRanges.size()) - 1;
    // y = Q x with Q = I - sum_k 1_{E_k} 1_{E_k}^T / |E_k|
    auto applyQ = [&](const gsVector<T> & x) -> gsVector<T>
    {
        gsVector<T> y = x;
        for (index_t k = 0; k < nEV; ++k)
        {
            const index_t b = evDofRanges[k], e = evDofRanges[k + 1];
            if (e > b)
                y.segment(b, e - b).array() -= x.segment(b, e - b).sum() / T(e - b);
        }
        return y;
    };

    // (1) exact solve via the sparse KKT system
    index_t nEvDofs = 0;
    for (index_t k = 0; k < nEV; ++k) nEvDofs += evDofRanges[k + 1] - evDofRanges[k];
    const index_t off = n + nEV;   // lambda block offset
    gsSparseEntries<T> trips;
    trips.reserve(2 * M.nonZeros() + 2 * n + 4 * nEvDofs + nEV + 1);
    for (index_t i = 0; i < n; ++i)
        trips.add(i, i, T(2));
    for (index_t k = 0; k < nEV; ++k)
    {
        const index_t b = evDofRanges[k], e = evDofRanges[k + 1];
        trips.add(n + k, n + k, T(2) * T(e - b));
        for (index_t i = b; i < e; ++i)
        {
            trips.add(i, n + k, T(-2));
            trips.add(n + k, i, T(-2));
        }
    }
    for (index_t k = 0; k < M.outerSize(); ++k)
        for (typename gsSparseMatrix<T>::InnerIterator it(M, k); it; ++it)
        {
            trips.add(it.row(), off + it.col(), it.value());  // M^T block
            trips.add(off + it.row(), it.col(), it.value());  // M block
        }
    gsSparseMatrix<T> K(2 * n + nEV, 2 * n + nEV);
    K.setFromTriplets(trips.begin(), trips.end());
    gsVector<T> b = gsVector<T>::Zero(2 * n + nEV);
    b.tail(n) = rhs;

    typename gsSparseSolver<T>::LU slv;
    slv.compute(K);
    if (slv.info() == gsEigen::Success)
    {
        const gsVector<T> z = slv.solve(b);
        return z.head(n);
    }

    // (2) fallback: dense eigendecomposition of M (exact projection with Q)
    if (n <= 4000)
    {
        const gsMatrix<T> Md(M);
        gsEigen::SelfAdjointEigenSolver<gsMatrix<T> > es;
        es.compute(Md);
        if (es.info() == gsEigen::Success)
        {
            const gsVector<T> & ev = es.eigenvalues();   // ascending order
            const gsMatrix<T> & V  = es.eigenvectors();
            const T tol = std::numeric_limits<T>::epsilon() * n *
                          (ev.size() ? ev.maxCoeff() : T(0));
            index_t r = 0;
            while (r < n && ev(n - 1 - r) > tol) ++r;    // r = numerical rank
            gsVector<T> cp = gsVector<T>::Zero(n);       // particular solution
            for (index_t i = n - r; i < n; ++i)
                cp += (V.col(i).dot(rhs) / ev(i)) * V.col(i);
            if (r == n) return cp;
            const gsMatrix<T> N = V.leftCols(n - r);     // orthonormal ker(M) basis
            gsMatrix<T> QN(n, n - r);
            for (index_t j = 0; j < n - r; ++j)
                QN.col(j) = applyQ(N.col(j));
            const gsVector<T> w = QN.colPivHouseholderQr().solve(applyQ(cp));
            return cp - N * w;
        }
    }

    // (3) last resort: CG on a Tikhonov-shifted M (objective NOT guaranteed)
    gsSparseMatrix<T> Ms(M);
    const T maxd = Ms.diagonal().maxCoeff();
    if (maxd > 0)
        for (index_t i = 0; i < n; ++i) Ms.coeffRef(i, i) += 1e-14 * maxd;
    gsConjugateGradient<T> solver(Ms);
    gsOptionList solOpts = gsConjugateGradient<T>::defaultOptions();
    solOpts.setReal("Tolerance", 1e-12);
    solOpts.setInt("MaxIterations", 10000);
    solver.setOptions(solOpts);
    gsMatrix<T> c;
    solver.solve(rhs, c);
    return c;
}

} // namespace internal


template<class T>
void gsFrogBasis<T>::init(MeshConstPtr mesh, const gsSparseMatrix<T> & map)
{
    GISMO_ASSERT(mesh, "gsFrogBasis::init: no mesh.");
    const index_t per = (mesh->degree() + 1) * (mesh->degree() + 1);
    GISMO_ASSERT(map.rows() == mesh->nFaces() * per,
                 "gsFrogBasis::init: map must have nFaces*(p+1)^2 rows (local dofs).");

    m_mesh = mesh;
    m_map  = map;

    // per-face Bezier multi-basis with the mesh topology (edge interfaces)
    std::vector<gsMatrix<T> > zeros(mesh->nFaces(), gsMatrix<T>::Zero(per, 1));
    gsMultiPatch<T> mp = mesh->toMultiPatch(zeros);
    gsMultiBasis<T> mb(mp);

    m_mbasis.init(mb, m_map);
}

template<class T>
void gsFrogBasis<T>::initIdentity(MeshConstPtr mesh)
{
    const index_t per = (mesh->degree() + 1) * (mesh->degree() + 1);
    const index_t n   = mesh->nFaces() * per;
    m_map = gsSparseMatrix<T>(n, n);
    m_map.setIdentity();
    init(mesh, m_map);
}

template<class T>
void gsFrogBasis<T>::loadFromTemplate(MeshConstPtr mesh, const std::string & templateDir, short_t p)
{
    GISMO_ASSERT(mesh, "gsFrogBasis::loadFromTemplate: no mesh.");
    GISMO_ASSERT(mesh->degree() == p,
                 "gsFrogBasis::loadFromTemplate: set the mesh degree to p first (mesh->setDegree(p)).");
    init(mesh, gsFrogBuildCouplingMap<T>(*mesh, templateDir, p, &m_numTemplate, &m_evDofRanges));
}

template<class T>
void gsFrogBasis<T>::loadFromTemplate(MeshConstPtr mesh, const gsFrogTemplate<T> & tmpl, short_t p)
{
    GISMO_ASSERT(mesh->degree() == p,
                 "gsFrogBasis::loadFromTemplate: set the mesh degree to p first (mesh->setDegree(p)).");
    init(mesh, gsFrogBuildCouplingMap<T>(*mesh, tmpl, p, &m_numTemplate, &m_evDofRanges));
}

template<class T>
void gsFrogBasis<T>::loadFromTemplate(MeshConstPtr mesh,
                                      const std::map<index_t, gsFrogTemplate<T> > & templates,
                                      short_t p)
{
    GISMO_ASSERT(mesh->degree() == p,
                 "gsFrogBasis::loadFromTemplate: set the mesh degree to p first (mesh->setDegree(p)).");
    init(mesh, gsFrogBuildCouplingMap<T>(*mesh, templates, p, &m_numTemplate, &m_evDofRanges));
}

template<class T>
gsMultiBasis<T> gsFrogBasis<T>::getMultiBasis() const
{
    typename gsMultiBasis<T>::BasisContainer bases = m_mbasis.getBasesCopy();
    std::vector<patchSide> boundary;
    std::vector<boundaryInterface> interfaces;
    m_mesh->topologyVectors(boundary, interfaces);
    return gsMultiBasis<T>(bases, gsBoxTopology(2, m_mesh->nFaces(), boundary, interfaces));
}

template<class T>
gsFrogSpline<T> gsFrogBasis<T>::makeSpline(const gsVector<T> & globalCoefs) const
{
    GISMO_ASSERT(globalCoefs.size() == size(),
                 "gsFrogBasis::makeSpline: coefficient vector has wrong size.");
    const index_t per = (m_mesh->degree() + 1) * (m_mesh->degree() + 1);
    const gsVector<T> local = m_map * globalCoefs;

    std::vector<gsMatrix<T> > coefs(m_mesh->nFaces());
    index_t off = 0;
    for (index_t f = 0; f < m_mesh->nFaces(); ++f, off += per)
        coefs[f] = gsAsConstMatrix<T>(local.data() + off, per, 1);

    return gsFrogSpline<T>(m_mesh, coefs);
}

template<class T>
gsVector<T> gsFrogBasis<T>::projectToGlobal(const gsFrogSpline<T> & s) const
{
    GISMO_ASSERT(s.mesh().get() == m_mesh.get(),
                 "gsFrogBasis::projectToGlobal: spline lives on a different mesh object.");
    GISMO_ASSERT(s.coefs().size() == m_mesh->nFaces() && s.dim() == 1,
                 "gsFrogBasis::projectToGlobal: need one scalar coef per face.");
    const index_t per = (m_mesh->degree() + 1) * (m_mesh->degree() + 1);
    gsVector<T> local(m_mesh->nFaces() * per);
    index_t off = 0;
    for (index_t f = 0; f < m_mesh->nFaces(); ++f, off += per)
        for (index_t l = 0; l < per; ++l)
            local(off + l) = s.coefs(f)(l, 0);
    // normal equations S^T S c = S^T local (possibly singular by design;
    // gsFrogSolveMinVariance returns the exact min-variance solution)
    gsSparseMatrix<T> M = m_map.transpose() * m_map;
    gsVector<T> rhs = m_map.transpose() * local;   // non-const: the solvers take it by ref
    return internal::gsFrogSolveMinVariance(M, rhs, m_evDofRanges);
}

template<class T>
gsFrogBasis<T> gsFrogBasis<T>::degreeElevate(short_t k) const
{
    typename FrogMesh::Ptr emesh = m_mesh->degreeElevated(k);
    const index_t per  = (m_mesh->degree() + 1) * (m_mesh->degree() + 1);
    const index_t perE = (emesh->degree() + 1) * (emesh->degree() + 1);

    // block-diagonal elevation operator S_elev: per-face Bezier elevation E_f,
    // obtained by elevating the identity control grid of each face
    gsSparseEntries<T> trips;
    index_t off  = 0;   // column offset in old map
    index_t offE = 0;   // row offset in elevated map
    for (index_t f = 0; f < m_mesh->nFaces(); ++f, off += per, offE += perE)
    {
        gsTensorBSpline<2,T> patch = m_mesh->bezierPatch(f, gsMatrix<T>::Identity(per, per));
        patch.degreeElevate(k);
        const gsMatrix<T> E = patch.coefs();      // perE x per: elevating identity gives E_f
        for (index_t a = 0; a < perE; ++a)
            for (index_t b = 0; b < per; ++b)
                if (E(a, b) != T(0))
                    trips.add(offE + a, off + b, E(a, b));
    }
    gsSparseMatrix<T> S_elev(m_mesh->nFaces() * perE, m_mesh->nFaces() * per);
    S_elev.setFromTriplets(trips.begin(), trips.end());

    gsFrogBasis res;
    res.init(emesh, S_elev * m_map);
    res.m_evDofRanges = m_evDofRanges;   // dof indices are unchanged by elevation
    return res;
}

// Defined here because gsFrogBasis must be complete.
namespace internal
{

template<class T, class F>
void gsFrogAssembleLS(const gsFrogMesh<T> & mesh,
                      const gsFrogBasis<T> & basis,
                      const gsMatrix<T> & u, const gsVector<T> & w,
                      F && targetFn,
                      gsSparseMatrix<T> & M,
                      std::vector<gsVector<T> > & rhs)
{
    // Least-squares assembly over all patches: quadrature points u (2 x nq on
    // the unit square) with weights w (nq); per face, targetFn(x) returns the
    // target values at the physical points x (nTargets x nq). Weights include
    // the Jacobian determinant of the current geometry, i.e. physical-space L2.
    // Fills M = sum wq B B^T (nD x nD) and one rhs per target row.
    const index_t nF = mesh.nFaces();
    const index_t nD = basis.size();
    const index_t g  = mesh.geoDim();
    const index_t nq = u.cols();

    gsMultiPatch<T> mp = mesh.toMultiPatch();
    gsSparseEntries<T> trips;
    rhs.clear();
    gsMatrix<T> x, deriv, Bv, b;
    gsMatrix<index_t> act;
    gsVector<T> wq(nq);
    for (index_t k = 0; k < nF; ++k)
    {
        mp.piece(k).eval_into(u, x);        // g x nq physical points
        mp.piece(k).deriv_into(u, deriv);   // (g*2) x nq, row i*2+j = d X_i / d u_j
        basis.mappedBasis().piece(k).active_into(u, act);
        basis.mappedBasis().piece(k).eval_into(u, Bv);
        b = targetFn(x);                    // nTargets x nq
        if (k == 0) rhs.resize(b.rows(), gsVector<T>::Zero(nD));
        for (index_t q = 0; q < nq; ++q)
        {
            gsMatrix<T> J(g, 2);
            for (index_t i = 0; i < g; ++i)
                for (index_t j = 0; j < 2; ++j)
                    J(i, j) = deriv(i * 2 + j, q);
            wq(q) = w(q) * std::sqrt(std::abs((J.transpose() * J).determinant()));
        }
        const index_t nAct = act.rows();
        for (index_t q = 0; q < nq; ++q)
            for (index_t a = 0; a < nAct; ++a)
            {
                const index_t j = act(a, q);
                for (index_t t = 0; t < (index_t)b.rows(); ++t)
                    rhs[t](j) += wq(q) * Bv(a, q) * b(t, q);
                for (index_t a2 = 0; a2 < nAct; ++a2)
                    trips.add(j, act(a2, q), wq(q) * Bv(a, q) * Bv(a2, q));
            }
    }
    M.resize(nD, nD);
    M.setFromTriplets(trips.begin(), trips.end());
}

/// Errors of a coefficient vector \a c at the quadrature points (same setup as
/// gsFrogAssembleLS): fills linf, l2, l2f for targetFn(x) (1 x nq per face).
template<class T, class F>
void gsFrogEvalErrors(const gsFrogMesh<T> & mesh,
                      const gsFrogBasis<T> & basis,
                      const gsMatrix<T> & u, const gsVector<T> & w,
                      F && targetFn,
                      const gsVector<T> & c,
                      T & linf, T & l2, T & l2f)
{
    const index_t g  = mesh.geoDim();
    const index_t nq = u.cols();
    gsMultiPatch<T> mp = mesh.toMultiPatch();
    gsMatrix<T> x, deriv, Bv, b;
    gsMatrix<index_t> act;
    linf = 0; l2 = 0; l2f = 0;
    for (index_t k = 0; k < mesh.nFaces(); ++k)
    {
        mp.piece(k).eval_into(u, x);
        mp.piece(k).deriv_into(u, deriv);
        basis.mappedBasis().piece(k).active_into(u, act);
        basis.mappedBasis().piece(k).eval_into(u, Bv);
        b = targetFn(x);
        for (index_t q = 0; q < nq; ++q)
        {
            gsMatrix<T> J(g, 2);
            for (index_t i = 0; i < g; ++i)
                for (index_t j = 0; j < 2; ++j)
                    J(i, j) = deriv(i * 2 + j, q);
            const T wq = w(q) * std::sqrt(std::abs((J.transpose() * J).determinant()));
            T fit = 0;
            for (index_t a = 0; a < act.rows(); ++a) fit += Bv(a, q) * c(act(a, q));
            const T r = fit - b(0, q);
            linf = std::max(linf, std::abs(r));
            l2  += wq * r * r;
            l2f += wq * b(0, q) * b(0, q);
        }
    }
    l2  = std::sqrt(l2);
    l2f = std::sqrt(l2f);
}

} // namespace internal

// Defined here because gsFrogBasis must be complete.
template<class T>
typename gsFrogMesh<T>::FitResult
gsFrogMesh<T>::addFitDimension(const gsFunction<T> & func,
                               const gsFrogBasis<T> & basis,
                               index_t quPerDir)
{
    GISMO_ASSERT(basis.mesh().get() == this,
                 "gsFrogMesh::addFitDimension: basis lives on a different mesh object.");
    GISMO_ASSERT(quPerDir > 0, "gsFrogMesh::addFitDimension: need quadrature points.");
    const index_t per = (m_degree + 1) * (m_degree + 1);

    // pad the geometry with zero dims up to the function's domain dimension,
    // so that the fit becomes a later dimension
    while (geoDim() < static_cast<index_t>(func.domainDim()))
        addDims(gsMatrix<T>::Zero(per, 1));

    // Gauss-Legendre rule on the unit square (patch parameter domain)
    gsGaussRule<T> qu(gsVector<index_t>::Constant(2, quPerDir));
    gsMatrix<T> u; gsVector<T> w;
    qu.mapTo(gsVector<T>::Zero(2), gsVector<T>::Ones(2), u, w);

    // assemble normal equations M c = rhs for the target func (physical points)
    gsSparseMatrix<T> M;
    std::vector<gsVector<T> > rhs;
    internal::gsFrogAssembleLS<T>(*this, basis, u, w,
        [&func](const gsMatrix<T> & x) { return func.eval(x); }, M, rhs);
    GISMO_ASSERT(rhs.size() == 1, "gsFrogMesh::addFitDimension: expected one target.");

    // M can be singular by design (overcomplete generating systems), but the
    // system is consistent; gsFrogSolveMinVariance returns the exact solution
    // of the localized objective among all least-squares solutions
    gsMatrix<T> c = internal::gsFrogSolveMinVariance(M, rhs[0], basis.evDofRanges());

    T linf, l2, l2f;
    internal::gsFrogEvalErrors<T>(*this, basis, u, w,
        [&func](const gsMatrix<T> & x) { return func.eval(x); }, c, linf, l2, l2f);
    gsInfo << "gsFrogMesh::addFitDimension: L^2 error = " << l2
           << " (relative: " << (l2f > 0 ? l2 / l2f : 0) << ")\n";

    addDims(basis.makeSpline(c));   // fitted values as one more geometry dim
    FitResult res;
    res.linf  = linf;
    res.l2    = l2;
    res.l2rel = (l2f > 0 ? l2 / l2f : T(0));
    res.coefs = c;
    return res;
}

template<class T>
std::vector<typename gsFrogMesh<T>::FitResult>
gsFrogMesh<T>::projectDimsIntoBasis(const gsFrogBasis<T> & basis,
                                    index_t quPerDir,
                                    index_t firstDim,
                                    index_t numDims)
{
    GISMO_ASSERT(basis.mesh().get() == this,
                 "gsFrogMesh::projectDimsIntoBasis: basis lives on a different mesh object.");
    GISMO_ASSERT(quPerDir > 0, "gsFrogMesh::projectDimsIntoBasis: need quadrature points.");
    GISMO_ASSERT(geoDim() > 0, "gsFrogMesh::projectDimsIntoBasis: no geometry stored.");
    const index_t per = (m_degree + 1) * (m_degree + 1);
    const index_t g   = geoDim();
    if (numDims < 0) numDims = g - firstDim;
    GISMO_ASSERT(firstDim >= 0 && firstDim + numDims <= g,
                 "gsFrogMesh::projectDimsIntoBasis: dim range out of bounds.");

    // Gauss-Legendre rule on the unit square (patch parameter domain)
    gsGaussRule<T> qu(gsVector<index_t>::Constant(2, quPerDir));
    gsMatrix<T> u; gsVector<T> w;
    qu.mapTo(gsVector<T>::Zero(2), gsVector<T>::Ones(2), u, w);

    // the targets are the geometry dims themselves: targetFn(x) = x
    gsSparseMatrix<T> M;
    std::vector<gsVector<T> > rhs;
    internal::gsFrogAssembleLS<T>(*this, basis, u, w,
        [](const gsMatrix<T> & x) { return x; }, M, rhs);
    GISMO_ASSERT((index_t)rhs.size() == g, "gsFrogMesh::projectDimsIntoBasis: expected g targets.");

    std::vector<FitResult> res(numDims);
    for (index_t d = 0; d < numDims; ++d)
    {
        gsVector<T> & r = rhs[firstDim + d];
        gsVector<T> c = internal::gsFrogSolveMinVariance(M, r, basis.evDofRanges());
        T linf, l2, l2f;
        const index_t dd = firstDim + d;
        internal::gsFrogEvalErrors<T>(*this, basis, u, w,
            [dd](const gsMatrix<T> & x) { return x.row(dd); }, c, linf, l2, l2f);
        res[d].linf  = linf;
        res[d].l2    = l2;
        res[d].l2rel = (l2f > 0 ? l2 / l2f : T(0));
        res[d].coefs = c;
        gsInfo << "gsFrogMesh::projectDimsIntoBasis: dim " << dd
               << " L^infty error = " << linf << ", L^2 error = " << l2
               << " (relative: " << res[d].l2rel << ")\n";

        // replace the local Bezier coefficients of dim dd by the projected ones
        const gsVector<T> local = basis.map() * c;
        index_t off = 0;
        for (index_t f = 0; f < nFaces(); ++f, off += per)
            for (index_t l = 0; l < per; ++l)
                m_coefs[f](l, dd) = local(off + l);
    }
    return res;
}

} // namespace gismo
