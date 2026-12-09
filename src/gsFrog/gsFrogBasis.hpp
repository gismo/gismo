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
/// (already carrying the eps*I Tikhonov shift, eps = 1e-14*maxdiag) and return
/// the minimum-variance solution: among all least-squares solutions, the one
/// minimizing sum_i (c_i - mean(c))^2 = c^T P c with P = I - 11^T/n.
///
/// Tikhonov selection: solutions of (M + eps*P)c = rhs converge to the
/// minimizer of c^T P c over the solution set. By Sherman-Morrison, with
/// A = M + eps*I (one factorization, two solves u = A^-1 rhs, v = A^-1 1):
///     c = u + (eps/n) * s * v,   s = (1^T u) / (1 - (eps/n)(1^T v)).
/// If the denominator vanishes (degenerate case M*1 = 0, where the variance
/// is invariant along the all-ones direction), fall back to the min-norm
/// solution u. CG is only a fallback if the direct factorization fails.
template<class T>
gsMatrix<T> gsFrogSolveMinVariance(const gsSparseMatrix<T> & M,
                                   gsVector<T> & rhs, T eps)
{
    const index_t n = rhs.size();
    typename gsSparseSolver<T>::SimplicialLDLT slv;
    slv.compute(M);
    if (slv.info() == gsEigen::Success)
    {
        const gsMatrix<T> u = slv.solve(rhs);
        const gsMatrix<T> v = slv.solve(gsVector<T>::Ones(n));
        const T denom = T(1) - (eps / n) * v.sum();
        if (std::abs(denom) > T(1e-6))
        {
            const T s = u.sum() / denom;
            return u + (eps / n) * s * v;
        }
        return u;   // degenerate: variance invariant along 1, use min-norm
    }
    gsConjugateGradient<T> solver(M);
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
    init(mesh, gsFrogBuildCouplingMap<T>(*mesh, templateDir, p, &m_numTemplate));
}

template<class T>
void gsFrogBasis<T>::loadFromTemplate(MeshConstPtr mesh, const gsFrogTemplate<T> & tmpl, short_t p)
{
    GISMO_ASSERT(mesh->degree() == p,
                 "gsFrogBasis::loadFromTemplate: set the mesh degree to p first (mesh->setDegree(p)).");
    init(mesh, gsFrogBuildCouplingMap<T>(*mesh, tmpl, p, &m_numTemplate));
}

template<class T>
void gsFrogBasis<T>::loadFromTemplate(MeshConstPtr mesh,
                                      const std::map<index_t, gsFrogTemplate<T> > & templates,
                                      short_t p)
{
    GISMO_ASSERT(mesh->degree() == p,
                 "gsFrogBasis::loadFromTemplate: set the mesh degree to p first (mesh->setDegree(p)).");
    init(mesh, gsFrogBuildCouplingMap<T>(*mesh, templates, p, &m_numTemplate));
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
    // normal equations S^T S c = S^T local (same Tikhonov shift as the fit)
    gsSparseMatrix<T> M = m_map.transpose() * m_map;
    const T maxd = M.diagonal().maxCoeff();
    if (maxd > 0)
        for (index_t i = 0; i < M.outerSize(); ++i)
            for (typename gsSparseMatrix<T>::InnerIterator it(M, i); it; ++it)
                if (it.row() == it.col()) it.valueRef() += 1e-14 * maxd;
    gsVector<T> rhs = m_map.transpose() * local;   // non-const: the solvers take it by ref
    const T eps = 1e-14 * maxd;
    return internal::gsFrogSolveMinVariance(M, rhs, eps);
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
    return res;
}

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

    gsMultiPatch<T> mp = toMultiPatch();
    const index_t nF = nFaces();
    const index_t nD = basis.size();
    const index_t g  = geoDim();

    // Gauss-Legendre rule on the unit square (patch parameter domain)
    gsGaussRule<T> qu(gsVector<index_t>::Constant(2, quPerDir));
    gsMatrix<T> u; gsVector<T> w;
    qu.mapTo(gsVector<T>::Zero(2), gsVector<T>::Ones(2), u, w);   // u: 2 x nq, w: nq
    const index_t nq = u.cols();

    // assemble normal equations M c = rhs (M may be singular by design when
    // the generating system is overcomplete; the system is consistent)
    gsSparseEntries<T> trips;
    gsVector<T> rhs = gsVector<T>::Zero(nD);   // non-const: solver takes it by ref
    gsMatrix<T> x, deriv, Bv;
    gsMatrix<index_t> act;
    gsVector<T> wq(nq);
    gsMatrix<T> b;
    for (index_t k = 0; k < nF; ++k)
    {
        mp.piece(k).eval_into(u, x);        // g x nq physical points
        mp.piece(k).deriv_into(u, deriv);   // (g*2) x nq, row i*2+j = d X_i / d u_j
        basis.mappedBasis().piece(k).active_into(u, act);  // nAct x nq global dof ids
        basis.mappedBasis().piece(k).eval_into(u, Bv);     // nAct x nq values
        b = func.eval(x);                   // 1 x nq  (x has g = func.domainDim() rows)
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
                rhs(j) += wq(q) * Bv(a, q) * b(0, q);
                for (index_t a2 = 0; a2 < nAct; ++a2)
                    trips.add(j, act(a2, q), wq(q) * Bv(a, q) * Bv(a2, q));
            }
    }
    gsSparseMatrix<T> M(nD, nD);
    M.setFromTriplets(trips.begin(), trips.end());
    // tiny Tikhonov regularization: the coupling map can be rank-deficient by
    // design (overcomplete generating systems), making M singular. The shift
    // must be small enough not to bias the (consistent) solution — a direct
    // factorization with 1e-14*maxdiag reproduces exactly representable
    // functions to round-off; CG is only a fallback if it fails.
    const T maxd = M.diagonal().maxCoeff();
    const T eps = 1e-14 * maxd;
    if (maxd > 0)
        for (index_t i = 0; i < nD; ++i)
            M.coeffRef(i, i) += eps;

    // min-variance coefficient vector among all least-squares solutions
    // (see internal::gsFrogSolveMinVariance)
    gsMatrix<T> c = internal::gsFrogSolveMinVariance(M, rhs, eps);

    // errors at the quadrature points
    T linf = 0, l2 = 0, l2f = 0;
    for (index_t k = 0; k < nF; ++k)
    {
        mp.piece(k).eval_into(u, x);
        mp.piece(k).deriv_into(u, deriv);
        basis.mappedBasis().piece(k).active_into(u, act);
        basis.mappedBasis().piece(k).eval_into(u, Bv);
        b = func.eval(x);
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

} // namespace gismo
