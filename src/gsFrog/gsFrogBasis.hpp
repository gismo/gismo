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
gsVector<T> gsFrogMesh<T>::addFitDimension(const gsFunction<T> & func,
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
    if (maxd > 0)
        for (index_t i = 0; i < nD; ++i)
            M.coeffRef(i, i) += 1e-14 * maxd;

    gsMatrix<T> c;
    typename gsSparseSolver<T>::SimplicialLDLT slv;
    slv.compute(M);
    if (slv.info() == gsEigen::Success)
        c = slv.solve(rhs);
    else
    {
        gsConjugateGradient<T> solver(M);
        gsOptionList solOpts = gsConjugateGradient<T>::defaultOptions();
        solOpts.setReal("Tolerance", 1e-12);
        solOpts.setInt("MaxIterations", 10000);
        solver.setOptions(solOpts);
        solver.solve(rhs, c);
    }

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
    gsVector<T> res(3);
    res(0) = linf;
    res(1) = l2;
    res(2) = (l2f > 0 ? l2 / l2f : T(0));
    return res;
}

template<class T>
gsSparseMatrix<T> gsFrogBasis<T>::computeSubdivisionMatrix(
    const FrogMesh & coarseMesh, const FrogMesh & fineMesh,
    const typename FrogMesh::SubdivisionMap & map,
    const gsFrogBasis & fineBasis, index_t quPerDir, T dropTol)
{
    const short_t p = coarseMesh.degree();
    const index_t per = (p + 1) * (p + 1);
    GISMO_ASSERT(fineMesh.degree() == p && fineMesh.nFaces() == 4 * coarseMesh.nFaces() &&
                 static_cast<index_t>(map.entries.size()) == coarseMesh.nFaces(),
                 "gsFrogBasis::computeSubdivisionMatrix: fineMesh/map are not the subdivision of coarseMesh.");
    GISMO_ASSERT(fineBasis.mesh().get() == &fineMesh,
                 "gsFrogBasis::computeSubdivisionMatrix: fineBasis lives on a different mesh object.");
    GISMO_ASSERT(quPerDir > 0, "gsFrogBasis::computeSubdivisionMatrix: need quadrature points.");

    const std::vector<typename FrogMesh::Vertex> evs = coarseMesh.extraordinaryVertices();
    GISMO_ASSERT(evs.size() == 1,
                 "gsFrogBasis::computeSubdivisionMatrix: expects a single-EV mesh.");
    const typename FrogMesh::Vertex ev = evs[0];
    const index_t v = coarseMesh.valence(ev);

    // EV neighborhoods: coarse inner R rings (matrix cols), fine inner 2R rings
    // (rows), R = template rings of the single-EV coarse mesh. Covering the full
    // neighborhood (no interior cut at a ring boundary) keeps subdivided
    // geometry inside the fine basis space.
    const index_t R = coarseMesh.layoutRings();
    GISMO_ASSERT(R > 0,
                 "gsFrogBasis::computeSubdivisionMatrix: coarse mesh has no single-EV layout "
                 "(use makeSingleEV); cannot determine the ring count.");
    internal::gsFrogEVMap<T> evC, evF;
    evC.build(coarseMesh, ev, R);
    evF.build(fineMesh, ev, 2 * R);
    std::vector<std::array<index_t,3> > cKeys, fKeys;   // lexicographic (s,a,b) order
    for (typename std::map<std::array<index_t,3>, index_t>::iterator kv = evC.patchFace.begin();
         kv != evC.patchFace.end(); ++kv) cKeys.push_back(kv->first);
    for (typename std::map<std::array<index_t,3>, index_t>::iterator kv = evF.patchFace.begin();
         kv != evF.patchFace.end(); ++kv) fKeys.push_back(kv->first);
    const index_t nCols = cKeys.size() * per;   // v*4*per
    const index_t nRows = fKeys.size() * per;   // v*16*per
    std::map<index_t, index_t> cFacePos, fFacePos;  // face -> key position
    for (size_t i = 0; i < cKeys.size(); ++i) cFacePos[evC.patchFace[cKeys[i]]] = i;
    for (size_t i = 0; i < fKeys.size(); ++i) fFacePos[evF.patchFace[fKeys[i]]] = i;
    std::set<index_t> f4;                          // fine 2R-ring face set
    for (size_t i = 0; i < fKeys.size(); ++i) f4.insert(evF.patchFace[fKeys[i]]);

    // fine dofs with support in the 2R-ring neighborhood (columns of S with a
    // nonzero row on an f4 face)
    const gsSparseMatrix<T> & S = fineBasis.map();
    const index_t nD = S.cols();
    std::vector<index_t> selOf(nD, -1);
    std::vector<index_t> sel;
    for (index_t k = 0; k < S.outerSize(); ++k)
        for (typename gsSparseMatrix<T>::InnerIterator it(S, k); it; ++it)
            if (f4.count(it.row() / per) && selOf[it.col()] < 0)
            { selOf[it.col()] = static_cast<index_t>(sel.size()); sel.push_back(it.col()); }
    const index_t nSel = static_cast<index_t>(sel.size());
    GISMO_ASSERT(nSel > 0, "gsFrogBasis::computeSubdivisionMatrix: no fine dofs in the 2R-ring nbhd.");

    // Gauss-Legendre quadrature on the unit square (fine patch parameter domain)
    gsGaussRule<T> qu(gsVector<index_t>::Constant(2, quPerDir));
    gsMatrix<T> u; gsVector<T> w;
    qu.mapTo(gsVector<T>::Zero(2), gsVector<T>::Ones(2), u, w);
    const index_t nq = u.cols();

    // normal equations M x = rhs: columns of the design matrix are the fine
    // dofs (sel), rows the quadrature points; rhs columns are the coarse local
    // Bezier basis functions of the R-ring nbhd (patch frame)
    gsSparseEntries<T> trips;
    gsMatrix<T> rhs = gsMatrix<T>::Zero(nSel, nCols);
    gsMatrix<index_t> act;
    gsMatrix<T> Bv, uvq(2, 1), bern(1, 1);
    const gsTensorBSplineBasis<2,T> bb = fineMesh.bezierBasis();
    for (size_t fi = 0; fi < fKeys.size(); ++fi)
    {
        const index_t g = evF.patchFace[fKeys[fi]];
        fineBasis.mappedBasis().piece(g).active_into(u, act);
        fineBasis.mappedBasis().piece(g).eval_into(u, Bv);
        const std::array<index_t,3> & inv = map.inv[g];   // {oldFace, k, rot}
        const index_t f = inv[0];
        const short_t k = short_t(inv[1]);
        const short_t rot = short_t(inv[2]);
        const T alpha = (k == 1 || k == 2) ? T(1) : T(0);
        const T beta  = (k >= 2) ? T(1) : T(0);
        const index_t cPos = cFacePos[f];
        const index_t rotC = evC.faceRot[f];
        for (index_t q = 0; q < nq; ++q)
        {
            // coarse local parameter of this fine quad point
            T a2, b2;
            internal::frogRotateReal(u(0, q) * p, u(1, q) * p, (4 - rot) % 4, T(p), a2, b2);
            uvq(0, 0) = (alpha + a2 / p) / 2;
            uvq(1, 0) = (beta  + b2 / p) / 2;
            const index_t nAct = act.rows();
            for (index_t a = 0; a < nAct; ++a)
            {
                const index_t ja = selOf[act(a, q)];
                for (index_t a2 = 0; a2 < nAct; ++a2)
                    trips.add(ja, selOf[act(a2, q)], w(q) * Bv(a, q) * Bv(a2, q));
                // coarse local Bezier basis functions of face f at (uc,vc):
                // patch cp (i,j) corresponds to local cp frogTemplateToLocal(i,j,rotC)
                for (index_t i = 0; i <= p; ++i)
                    for (index_t j = 0; j <= p; ++j)
                    {
                        index_t i2, j2;
                        frogTemplateToLocal(i, j, rotC, p, i2, j2);
                        bb.evalSingle_into(frogTensorIndex(i2, j2, p), uvq, bern);
                        rhs(ja, cPos * per + frogTensorIndex(i, j, p)) +=
                            w(q) * Bv(a, q) * bern(0, 0);
                    }
            }
        }
    }
    gsSparseMatrix<T> M(nSel, nSel);
    M.setFromTriplets(trips.begin(), trips.end());
    // tiny Tikhonov shift (the fine basis can be overcomplete near the EV)
    const T maxd = M.diagonal().maxCoeff();
    if (maxd > 0)
        for (index_t i = 0; i < nSel; ++i)
            M.coeffRef(i, i) += 1e-12 * maxd;
    typename gsSparseSolver<T>::SimplicialLDLT slv;
    slv.compute(M);
    gsMatrix<T> X = slv.solve(rhs);   // nSel x nCols
    {
        // relative least-squares residual of the fits (approximation power of
        // the fine basis near the EV for the coarse local Bezier functions)
        gsMatrix<T> resid = M * X - rhs;
        gsInfo << "gsFrogBasis::computeSubdivisionMatrix: LS residual = "
               << resid.norm() / (rhs.norm() > 0 ? rhs.norm() : T(1)) << "\n";
    }

    // matrix = (fine coupling map restricted to the 2R-ring rows, patch frame) * X
    gsSparseEntries<T> s4t;
    for (index_t k = 0; k < S.outerSize(); ++k)
        for (typename gsSparseMatrix<T>::InnerIterator it(S, k); it; ++it)
        {
            const index_t row = it.row(), col = it.col();
            if (f4.count(row / per) == 0) continue;
            const index_t face = row / per;
            const index_t l = row % per;
            const index_t i = l % (p + 1), j = l / (p + 1);
            index_t i2, j2;
            frogTemplateToLocal(i, j, evF.faceRot[face], p, i2, j2);  // local -> patch frame
            s4t.add(fFacePos[face] * per + frogTensorIndex(i2, j2, p), selOf[col], it.value());
        }
    gsSparseMatrix<T> S4(nRows, nSel);
    S4.setFromTriplets(s4t.begin(), s4t.end());
    const gsMatrix<T> Y = S4 * X;   // nRows x nCols dense

    // drop solver-noise entries: keep only |val| > dropTol * max|entry|
    const T maxv = Y.cwiseAbs().maxCoeff();
    gsSparseEntries<T> mt;
    for (index_t a = 0; a < nRows; ++a)
        for (index_t b = 0; b < nCols; ++b)
            if (std::abs(Y(a, b)) > dropTol * maxv)
                mt.add(a, b, Y(a, b));
    gsSparseMatrix<T> res(nRows, nCols);
    res.setFromTriplets(mt.begin(), mt.end());
    return res;
}

} // namespace gismo
