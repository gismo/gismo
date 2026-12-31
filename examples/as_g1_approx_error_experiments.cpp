/** @file as_g1_approx_error_experiments.cpp

    @brief Comprehensive numerical experiments verifying the approximation error
           estimates of Hasanova, S. Takacs, T. Takacs (2026) over planar AS-G1
           multi-patch geometries in G+Smo.

    Supports three approaches on arbitrary (bilinear or curved non-bilinear)
    AS-G1 multi-patch geometries with independent degree p and interior
    smoothness k (1 <= k <= p - 2) via buildAsG1PolynomialMultiBasis:
      - h2proj     : Exact H^2(Omega)-orthogonal best approximation in V_A^1
                     (or V_A^1 \cap H_0^2(Omega) with --homo).
      - biharmonic : Galerkin solution of the first biharmonic problem
                     (Delta^2 u = f, u = g1, d_n u = g2 on dOmega).
      - pi_as      : Explicit 2D scalar Section 3.4 AS-G1 projector Pi_{AS}
                     (exact corner 6-jets + 1D H^2/H^1-Ritz edge projectors +
                      patch-local H^2-Ritz interior projector), including an
                     interface/vertex compatibility check across patches.

    Computes Definition 5 geometric and normalized gluing-data bounds:
      max_i ||(det nabla G^{(i)})^{-1}||_{L^\infty},
      max ||alpha||_{L^\infty}, max ||alpha^{-1}||_{L^\infty}, max ||beta||_{L^\infty}.

    This file is part of the G+Smo library.
*/

#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <gismo.h>
#include <gsModeling/gsAsG1Basis.hpp>
#include <gsModeling/gsAsG1Domain.hpp>

using namespace gismo;
using namespace gismo::expr;

// ====================================================================
// Analytic exact solution container (value, grad, Hess, Lapl, Delta^2 u)
// ====================================================================
template <typename T>
struct ExactSpec
{
    std::string name;
    T x0 = T(0), y0 = T(0);
    T freqA = T(1);
    bool isBubble = false;
    bool isSmooth = true;
    gsBubbleData<T> bubbleData;

    // Evaluate value, physical gradient (2), and physical Hessian (2x2)
    void evalJet(const gsVector<T>& xPhys, T& val, gsVector<T>& grad, gsMatrix<T>& hess) const
    {
        const T x = xPhys(0), y = xPhys(1);
        grad.setZero(2);
        hess.setZero(2, 2);

        if (name == "poly")
        {
            // x^3 + x^2 y - y^3 (exact in P^3, hence in V_A^1 for all p >= 3)
            val = x*x*x + x*x*y - y*y*y;
            grad(0) = T(3)*x*x + T(2)*x*y;
            grad(1) = x*x - T(3)*y*y;
            hess(0, 0) = T(6)*x + T(2)*y;
            hess(0, 1) = T(2)*x;
            hess(1, 0) = T(2)*x;
            hess(1, 1) = -T(6)*y;
        }
        else if (name == "sincos")
        {
            const T pi = T(3.1415926535897932384626433832795);
            const T w = freqA * pi;
            const T sx = std::sin(w * x), cx = std::cos(w * x);
            const T sy = std::sin(w * y), cy = std::cos(w * y);
            val = sx * cy;
            grad(0) =  w * cx * cy;
            grad(1) = -w * sx * sy;
            hess(0, 0) = -w * w * sx * cy;
            hess(0, 1) = -w * w * cx * sy;
            hess(1, 0) = hess(0, 1);
            hess(1, 1) = -w * w * sx * cy;
        }
        else if (name == "r25" || name == "r35")
        {
            const T alpha = (name == "r25") ? T(2.5) : T(3.5);
            const T dx = x - x0, dy = y - y0;
            const T r2 = dx * dx + dy * dy;
            if (r2 < T(1e-30))
            {
                val = T(0);
                return;
            }
            const T r = std::sqrt(r2);
            val = std::pow(r, alpha);
            const T c1 = alpha * std::pow(r, alpha - T(2));
            grad(0) = c1 * dx;
            grad(1) = c1 * dy;
            const T c2 = alpha * (alpha - T(2)) * std::pow(r, alpha - T(4));
            hess(0, 0) = c1 + c2 * dx * dx;
            hess(0, 1) = c2 * dx * dy;
            hess(1, 0) = hess(0, 1);
            hess(1, 1) = c1 + c2 * dy * dy;
        }
        else if (isBubble)
        {
            gsMatrix<T> pt(2, 1);
            pt(0, 0) = x;
            pt(1, 0) = y;
            const gsFunction<T>& fn = bubbleData.field.piece(0);
            gsMatrix<T> v, g, h;
            fn.eval_into(pt, v);
            fn.deriv_into(pt, g);
            fn.deriv2_into(pt, h);
            val = v(0, 0);
            grad(0) = g(0, 0);
            grad(1) = g(1, 0);
            hess(0, 0) = h(0, 0);
            hess(1, 1) = h(1, 0);
            hess(0, 1) = h(2, 0);
            hess(1, 0) = h(2, 0);
        }
        else
        {
            GISMO_ERROR("Unknown exact function: " << name);
        }
    }

    // Build gsFunction wrappers for gsExprAssembler / gsExprEvaluator
    std::unique_ptr<gsFunctionExpr<T>> makeU() const
    {
        if (name == "poly")
            return std::unique_ptr<gsFunctionExpr<T>>(new gsFunctionExpr<T>("x^3 + x^2*y - y^3", 2));
        if (name == "sincos")
        {
            const std::string sa = std::to_string(freqA);
            return std::unique_ptr<gsFunctionExpr<T>>(
                new gsFunctionExpr<T>("sin(" + sa + "*pi*x)*cos(" + sa + "*pi*y)", 2));
        }
        if (name == "r25" || name == "r35")
        {
            const std::string a = (name == "r25") ? "1.25" : "1.75";
            std::ostringstream oss;
            oss << std::setprecision(16)
                << "((x-(" << x0 << "))^2 + (y-(" << y0 << "))^2)^" << a;
            return std::unique_ptr<gsFunctionExpr<T>>(new gsFunctionExpr<T>(oss.str(), 2));
        }
        return nullptr;
    }

    std::unique_ptr<gsFunctionExpr<T>> makeGrad() const
    {
        if (name == "poly")
            return std::unique_ptr<gsFunctionExpr<T>>(
                new gsFunctionExpr<T>("3*x^2 + 2*x*y", "x^2 - 3*y^2", 2));
        if (name == "sincos")
        {
            const std::string sa = std::to_string(freqA);
            return std::unique_ptr<gsFunctionExpr<T>>(
                new gsFunctionExpr<T>(
                    sa + "*pi*cos(" + sa + "*pi*x)*cos(" + sa + "*pi*y)",
                    "-" + sa + "*pi*sin(" + sa + "*pi*x)*sin(" + sa + "*pi*y)", 2));
        }
        if (name == "r25" || name == "r35")
        {
            const std::string al = (name == "r25") ? "2.5" : "3.5";
            const std::string p1 = (name == "r25") ? "0.25" : "0.75";
            std::ostringstream dx, dy, r2;
            dx << std::setprecision(16) << "(x-(" << x0 << "))";
            dy << std::setprecision(16) << "(y-(" << y0 << "))";
            r2 << "(" << dx.str() << "^2 + " << dy.str() << "^2)";
            return std::unique_ptr<gsFunctionExpr<T>>(
                new gsFunctionExpr<T>(
                    al + "*" + r2.str() + "^" + p1 + "*" + dx.str(),
                    al + "*" + r2.str() + "^" + p1 + "*" + dy.str(), 2));
        }
        return nullptr;
    }

    std::unique_ptr<gsFunctionExpr<T>> makeHess() const
    {
        if (name == "poly")
            return std::unique_ptr<gsFunctionExpr<T>>(
                new gsFunctionExpr<T>("6*x + 2*y", "2*x", "2*x", "-6*y", 2));
        if (name == "sincos")
        {
            const std::string sa = std::to_string(freqA);
            const std::string xx = "-" + sa + "^2*pi^2*sin(" + sa + "*pi*x)*cos(" + sa + "*pi*y)";
            const std::string xy = "-" + sa + "^2*pi^2*cos(" + sa + "*pi*x)*sin(" + sa + "*pi*y)";
            return std::unique_ptr<gsFunctionExpr<T>>(new gsFunctionExpr<T>(xx, xy, xy, xx, 2));
        }
        if (name == "r25" || name == "r35")
        {
            const std::string al = (name == "r25") ? "2.5" : "3.5";
            const std::string am2 = (name == "r25") ? "0.5" : "1.5";
            const std::string p1 = (name == "r25") ? "0.25" : "0.75";
            const std::string p2 = (name == "r25") ? "(-0.75)" : "(-0.25)";
            std::ostringstream dx, dy, r2;
            dx << std::setprecision(16) << "(x-(" << x0 << "))";
            dy << std::setprecision(16) << "(y-(" << y0 << "))";
            r2 << "(" << dx.str() << "^2 + " << dy.str() << "^2)";
            const std::string c1 = al + "*" + r2.str() + "^" + p1;
            const std::string c2 = al + "*" + am2 + "*" + r2.str() + "^" + p2;
            const std::string hxx = c1 + " + " + c2 + "*" + dx.str() + "^2";
            const std::string hxy = c2 + "*" + dx.str() + "*" + dy.str();
            const std::string hyy = c1 + " + " + c2 + "*" + dy.str() + "^2";
            return std::unique_ptr<gsFunctionExpr<T>>(new gsFunctionExpr<T>(hxx, hxy, hxy, hyy, 2));
        }
        return nullptr;
    }

    std::unique_ptr<gsFunctionExpr<T>> makeRhs() const
    {
        if (name == "poly")
            return std::unique_ptr<gsFunctionExpr<T>>(new gsFunctionExpr<T>("0", 2));
        if (name == "sincos")
        {
            const std::string sa = std::to_string(freqA);
            return std::unique_ptr<gsFunctionExpr<T>>(
                new gsFunctionExpr<T>(
                    "4*(" + sa + ")^4*pi^4*sin(" + sa + "*pi*x)*cos(" + sa + "*pi*y)", 2));
        }
        if (name == "r25" || name == "r35")
        {
            // Delta^2(r^alpha) = alpha^2 * (alpha-2)^2 * r^{alpha-4}
            const std::string c = (name == "r25") ? "1.5625" : "27.5625"; // (2.5*0.5)^2, (3.5*1.5)^2
            const std::string p2 = (name == "r25") ? "(-0.75)" : "(-0.25)";
            std::ostringstream dx, dy, r2;
            dx << std::setprecision(16) << "(x-(" << x0 << "))";
            dy << std::setprecision(16) << "(y-(" << y0 << "))";
            r2 << "(" << dx.str() << "^2 + " << dy.str() << "^2)";
            return std::unique_ptr<gsFunctionExpr<T>>(
                new gsFunctionExpr<T>(c + "*" + r2.str() + "^" + p2, 2));
        }
        return nullptr;
    }
};

// ====================================================================
// Distorted bilinear two-patch domain Omega_delta
//   Patch 0: (-1,0), (0,0), (-1,1), (delta,1)
//   Patch 1: (0,0),  (1,0), (delta,1), (1,1+delta)
// ====================================================================
template <typename T>
gsMultiPatch<T> makeTwoPatchDistorted(T delta)
{
    gsKnotVector<T> kv(0, 1, 0, 2); // degree 1, no interior knots
    gsTensorBSplineBasis<2, T> b(kv, kv);

    gsMatrix<T> c0(4, 2);
    c0 << T(-1), T(0),
          T(0),  T(0),
          T(-1), T(1),
          delta, T(1);

    gsMatrix<T> c1(4, 2);
    c1 << T(0),  T(0),
          T(1),  T(0),
          delta, T(1),
          T(1),  T(1) + delta;

    gsMultiPatch<T> mp;
    mp.addPatch(gsTensorBSpline<2, T>(b, c0));
    mp.addPatch(gsTensorBSpline<2, T>(b, c1));
    mp.computeTopology();
    return mp;
}

// ====================================================================
// Definition 5 geometric & normalized gluing-data diagnostics
// ====================================================================
template <typename T>
struct GeomStats
{
    T invDetJMax = T(0);
    T alphaMax = T(1);
    T invAlphaMax = T(1);
    T betaMax = T(0);
    T minDetJ = std::numeric_limits<T>::max();
};

template <typename T>
GeomStats<T> computeGeomStats(const gsMultiPatch<T>& mp, const gsMatrix<T>& gd)
{
    GeomStats<T> st;
    // Sample Jacobian determinant densely on each element of every patch
    for (size_t i = 0; i < mp.nPatches(); ++i)
    {
        const gsGeometry<T>& geo = mp.patch(i);
        const gsBasis<T>* bPtr = &geo.basis();
        if (const auto* rBasis = dynamic_cast<const gsRationalBasis<gsTensorBSplineBasis<2, T>>*>(bPtr))
            bPtr = &rBasis->source();
        const gsTensorBSplineBasis<2, T>& tb = dynamic_cast<const gsTensorBSplineBasis<2, T>&>(*bPtr);

        std::vector<T> bu = tb.component(0).knots().breaks();
        std::vector<T> bv = tb.component(1).knots().breaks();

        const index_t ns = 8;
        std::vector<T> pu, pv;
        for (size_t e = 0; e + 1 < bu.size(); ++e)
            for (index_t s = 0; s < ns; ++s)
                pu.push_back(bu[e] + (bu[e + 1] - bu[e]) * (T(s) + T(0.5)) / T(ns));
        for (size_t e = 0; e + 1 < bv.size(); ++e)
            for (index_t s = 0; s < ns; ++s)
                pv.push_back(bv[e] + (bv[e + 1] - bv[e]) * (T(s) + T(0.5)) / T(ns));

        const index_t nPts = static_cast<index_t>(pu.size() * pv.size());
        gsMatrix<T> pts(2, nPts);
        index_t idx = 0;
        for (size_t j = 0; j < pv.size(); ++j)
            for (size_t k = 0; k < pu.size(); ++k, ++idx)
            {
                pts(0, idx) = pu[k];
                pts(1, idx) = pv[j];
            }

        gsMatrix<T> jac = geo.jacobian(pts);
        for (index_t q = 0; q < nPts; ++q)
        {
            const T j00 = jac(0, q), j01 = jac(1, q);
            const T j10 = jac(2, q), j11 = jac(3, q);
            const T det = std::abs(j00 * j11 - j01 * j10);
            st.minDetJ = std::min(st.minDetJ, det);
            if (det > T(1e-15))
                st.invDetJMax = std::max(st.invDetJMax, T(1) / det);
        }
    }

    // Gluing-data bounds across all interfaces (alpha and beta are linear on [0,1])
    for (auto it = mp.iBegin(); it != mp.iEnd(); ++it)
    {
        auto checkSide = [&](const patchSide& ps) {
            const index_t p = ps.patch;
            const index_t c = 4 * (static_cast<index_t>(ps.side()) - 1);
            const T a0 = std::abs(gd(p, c + 0));
            const T a1 = std::abs(gd(p, c + 1));
            const T b0 = std::abs(gd(p, c + 2));
            const T b1 = std::abs(gd(p, c + 3));
            st.alphaMax = std::max(st.alphaMax, std::max(a0, a1));
            const T aMin = std::min(a0, a1);
            if (aMin > T(1e-15))
                st.invAlphaMax = std::max(st.invAlphaMax, T(1) / aMin);
            st.betaMax = std::max(st.betaMax, std::max(b0, b1));
        };
        checkSide(it->first());
        checkSide(it->second());
    }
    return st;
}

// ====================================================================
// Auto-detect the highest-valence interior vertex (or an interface vertex)
// ====================================================================
template <typename T>
struct VertexCluster
{
    T x = 0, y = 0;
    index_t valence = 0;
    bool onBoundary = false;
};

template <typename T>
bool findSingularVertex(const gsMultiPatch<T>& mp, T& x0, T& y0, index_t& bestValence, bool& isInterior)
{
    std::vector<VertexCluster<T>> clusters;

    // Gather boundary vertices coordinates to classify interior vs boundary
    std::vector<gsVector<T>> bndPts;
    for (auto it = mp.bBegin(); it != mp.bEnd(); ++it)
    {
        std::vector<patchCorner> cs;
        it->getContainedCorners(2, cs);
        for (const auto& pc : cs)
        {
            const gsMatrix<T> supp = mp.patch(pc.patch).support();
            gsMatrix<T> uv(2, 1);
            uv(0, 0) = supp(0, (pc.m_index - 1) % 2);
            uv(1, 0) = supp(1, (pc.m_index - 1) / 2);
            bndPts.push_back(mp.patch(pc.patch).eval(uv).col(0));
        }
    }

    const T tol = T(1e-7);
    for (size_t i = 0; i < mp.nPatches(); ++i)
    {
        const gsMatrix<T> supp = mp.patch(i).support();
        for (index_t c = 0; c < 4; ++c)
        {
            gsMatrix<T> uv(2, 1);
            uv(0, 0) = supp(0, c % 2);
            uv(1, 0) = supp(1, c / 2);
            const gsVector<T> p = mp.patch(i).eval(uv).col(0);

            bool found = false;
            for (auto& cl : clusters)
            {
                const T dx = p(0) - cl.x;
                const T dy = p(1) - cl.y;
                if (std::sqrt(dx * dx + dy * dy) < tol)
                {
                    cl.valence += 1;
                    found = true;
                    break;
                }
            }
            if (!found)
            {
                bool onB = false;
                for (const auto& bp : bndPts)
                    if ((p - bp).norm() < tol) { onB = true; break; }
                VertexCluster<T> vc;
                vc.x = p(0); vc.y = p(1); vc.valence = 1; vc.onBoundary = onB;
                clusters.push_back(vc);
            }
        }
    }

    index_t bestIdx = -1;
    // Prefer highest-valence interior vertex; if none, highest-valence interface vertex
    for (size_t i = 0; i < clusters.size(); ++i)
    {
        if (clusters[i].valence < 2) continue;
        if (bestIdx < 0)
        {
            bestIdx = static_cast<index_t>(i);
            continue;
        }
        const auto& cur = clusters[i];
        const auto& best = clusters[bestIdx];
        if (!cur.onBoundary && best.onBoundary)
            bestIdx = static_cast<index_t>(i);
        else if (cur.onBoundary == best.onBoundary)
        {
            // Prefer extraordinary vertex (|v-4| larger), then higher valence
            if (cur.valence > best.valence)
                bestIdx = static_cast<index_t>(i);
        }
    }
    if (bestIdx < 0)
        return false;
    x0 = clusters[bestIdx].x;
    y0 = clusters[bestIdx].y;
    bestValence = clusters[bestIdx].valence;
    isInterior = !clusters[bestIdx].onBoundary;
    return true;
}

// ====================================================================
// Compute physical mesh size h_phys = max element diagonal on all patches
// ====================================================================
template <typename T>
T computePhysicalMeshSize(const gsMultiPatch<T>& mp, const gsMultiBasis<T>& dbasis)
{
    T hPhys = T(0);
    for (size_t i = 0; i < mp.nPatches(); ++i)
    {
        const gsTensorBSplineBasis<2, T>& tb = dynamic_cast<const gsTensorBSplineBasis<2, T>&>(dbasis[i]);
        const std::vector<T> bu = tb.component(0).knots().breaks();
        const std::vector<T> bv = tb.component(1).knots().breaks();
        const gsGeometry<T>& geo = mp.patch(i);
        gsMatrix<T> uv(2, 4);
        for (size_t ei = 0; ei + 1 < bu.size(); ++ei)
            for (size_t ej = 0; ej + 1 < bv.size(); ++ej)
            {
                uv(0, 0) = bu[ei];     uv(1, 0) = bv[ej];
                uv(0, 1) = bu[ei + 1]; uv(1, 1) = bv[ej];
                uv(0, 2) = bu[ei];     uv(1, 2) = bv[ej + 1];
                uv(0, 3) = bu[ei + 1]; uv(1, 3) = bv[ej + 1];
                gsMatrix<T> X = geo.eval(uv);
                hPhys = std::max(hPhys, (X.col(0) - X.col(3)).norm());
                hPhys = std::max(hPhys, (X.col(1) - X.col(2)).norm());
            }
    }
    return hPhys;
}

// ====================================================================
// 2D scalar version of Section 3.4 AS-G1 projector Pi_{AS}
// (adapted directly from computePatchAsG1ProjectionDofs3D in gsAsG1Basis.hpp)
// ====================================================================
template <typename T>
gsVector<T> computePatchAsG1ProjectionDofs2D(
    const gsTensorBSplineBasis<2, T>& tb,
    const gsGeometry<T>& geo,
    const gsMatrix<T>& localGluingRow,
    const gsMatrix<T>& normalsRow,
    const gsArgyrisEmbedding<T>& emb,
    const ExactSpec<T>& exact)
{
    const gsVector<index_t, 13>& sz = emb.sizes;
    const index_t nLoc = emb.matrix.cols();
    gsVector<T> dLoc = gsVector<T>::Zero(nLoc);
    const gsMatrix<T> supp = tb.support();

    // 1. Exact 6-jets at all 4 corners matching collocateCorners (stride == 2)
    for (index_t c = 0; c < 4; ++c)
    {
        gsMatrix<T> pt(2, 1);
        pt(0, 0) = supp(0, c % 2);
        pt(1, 0) = supp(1, c / 2);
        const gsVector<T> xPhys = geo.eval(pt).col(0);

        T val = T(0);
        gsVector<T> gP;
        gsMatrix<T> hP;
        exact.evalJet(xPhys, val, gP, hP);

        const T nx = normalsRow(0, 2 * c + 0);
        const T ny = normalsRow(0, 2 * c + 1);
        gsMatrix<T> Q(2, 2);
        Q(0, 0) = nx; Q(0, 1) = ny;
        Q(1, 0) = ny; Q(1, 1) = -nx; // matches collocateCorners lines 338-341

        const gsVector<T> gLoc = Q.transpose() * gP;
        const gsMatrix<T> hLoc = Q.transpose() * hP * Q;

        const index_t off = sumUntil(sz, 9 + c);
        dLoc(off + 0) = val;
        dLoc(off + 1) = gLoc(0);
        dLoc(off + 2) = gLoc(1);
        dLoc(off + 3) = hLoc(0, 0);
        dLoc(off + 4) = hLoc(1, 1);
        dLoc(off + 5) = hLoc(0, 1);
    }

    // Reconstruct corner-only B-spline control points
    const index_t offC0 = sumUntil(sz, 9);
    const gsVector<T> cCorner = emb.matrix.middleCols(offC0, 24) * dLoc.segment(offC0, 24);

    // Helper: evaluate 2D B-spline and derivatives up to order 2
    auto evalSpline2D = [&](const gsVector<T>& cVec, const gsMatrix<T>& pts,
                            gsVector<T>& v, gsVector<T>& du, gsVector<T>& dv,
                            gsVector<T>& duu, gsVector<T>& dvv, gsVector<T>& duv)
    {
        const index_t N = pts.cols();
        v.setZero(N); du.setZero(N); dv.setZero(N);
        duu.setZero(N); dvv.setZero(N); duv.setZero(N);
        std::vector<gsMatrix<T>> ders;
        tb.evalAllDers_into(pts, 2, ders);
        gsMatrix<index_t> act = tb.active(pts);
        for (index_t q = 0; q < N; ++q)
            for (index_t a = 0; a < act.rows(); ++a)
            {
                const T ca = cVec(act(a, q));
                v(q)   += ca * ders[0](a, q);
                du(q)  += ca * ders[1](2 * a + 0, q);
                dv(q)  += ca * ders[1](2 * a + 1, q);
                duu(q) += ca * ders[2](3 * a + 0, q);
                dvv(q) += ca * ders[2](3 * a + 1, q);
                duv(q) += ca * ders[2](3 * a + 2, q);
            }
    };

    // 2. For each of the 4 sides: 1D H^2-Ritz trace + 1D H^1-Ritz crossing-derivative
    for (boxSide side = boxSide::getFirst(2); side != boxSide::getEnd(2); ++side)
    {
        const index_t sIdx = side.m_index - 1;
        const short_t nDir = side.direction();
        const short_t tDir = 1 - nDir;
        const bool par = side.parameter();
        const T nOutSign = par ? T(1) : T(-1);
        const T sgn = (par == (nDir != 0)) ? T(1) : T(-1);

        const gsBSplineBasis<T> sideBasis = *tb.boundaryBasis(side);
        gsBSplineBasis<T> b0 = sideBasis; b0.elevateContinuity(1); // S_{p, k+1, Z}
        gsBSplineBasis<T> b1 = sideBasis; b1.degreeReduce(1);      // S_{p-1, k, Z}

        const index_t n0 = b0.size(), n1 = b1.size();
        const index_t nIn0 = sz[1 + 2 * sIdx];
        const index_t nIn1 = sz[2 + 2 * sIdx];
        (void)n0; (void)n1;
        GISMO_ASSERT(nIn0 == n0 - 6 && nIn1 == n1 - 4, "Edge space size mismatch.");

        const T ta = sideBasis.support()(0, 0);
        const T tbEnd = sideBasis.support()(0, 1);
        const T invLen = T(1) / (tbEnd - ta);
        const T a0  = localGluingRow(0, 4 * sIdx + 0);
        const T a1  = localGluingRow(0, 4 * sIdx + 1);
        const T b0g = localGluingRow(0, 4 * sIdx + 2);
        const T b1g = localGluingRow(0, 4 * sIdx + 3);
        const T dAlphaDt = (a1 - a0) * invLen;
        const T dBetaDt  = (b1g - b0g) * invLen;

        gsGaussRule<T> rule(sideBasis.degree() + 5);
        gsMatrix<T> qNodes;
        gsVector<T> qWeights;
        rule.mapToAll(sideBasis.knots().breaks(), qNodes, qWeights);
        const index_t nQ = qNodes.cols();

        gsMatrix<T> pts2D(2, nQ);
        pts2D.row(nDir).setConstant(supp(nDir, par ? 1 : 0));
        pts2D.row(tDir) = qNodes.row(0);

        gsMatrix<T> Xq = geo.eval(pts2D);
        gsMatrix<T> gD1 = geo.deriv(pts2D);
        gsMatrix<T> gD2 = geo.deriv2(pts2D);

        gsVector<T> cV, cDu, cDv, cDuu, cDvv, cDuv;
        evalSpline2D(cCorner, pts2D, cV, cDu, cDv, cDuu, cDvv, cDuv);

        gsVector<T> rVal(nQ), rDt(nQ), rDtt(nQ), gVal(nQ), gDt(nQ);
        for (index_t q = 0; q < nQ; ++q)
        {
            const gsVector<T> xPhys = Xq.col(q);
            T uVal = T(0);
            gsVector<T> gP;
            gsMatrix<T> hP;
            exact.evalJet(xPhys, uVal, gP, hP);

            gsVector<T> A1(2), A2(2), Auu(2), Avv(2), Auv(2);
            for (short_t c = 0; c < 2; ++c)
            {
                A1(c)  = gD1(2 * c + 0, q);
                A2(c)  = gD1(2 * c + 1, q);
                Auu(c) = gD2(3 * c + 0, q);
                Avv(c) = gD2(3 * c + 1, q);
                Auv(c) = gD2(3 * c + 2, q);
            }
            const T uDu  = gP.dot(A1);
            const T uDv  = gP.dot(A2);
            const T uDuu = A1.dot(hP * A1) + gP.dot(Auu);
            const T uDvv = A2.dot(hP * A2) + gP.dot(Avv);
            const T uDuv = A1.dot(hP * A2) + gP.dot(Auv);

            const T rv   = uVal - cV(q);
            const T rdu  = uDu  - cDu(q);
            const T rdv  = uDv  - cDv(q);
            const T rduu = uDuu - cDuu(q);
            const T rdvv = uDvv - cDvv(q);
            const T rduv = uDuv - cDuv(q);

            const T rt  = (tDir == 0) ? rdu  : rdv;
            const T rn  = nOutSign * ((nDir == 0) ? rdu : rdv);
            const T rtt = (tDir == 0) ? rduu : rdvv;
            const T rnt = nOutSign * rduv;

            rVal(q) = rv;
            rDt(q)  = rt;
            rDtt(q) = rtt;

            const T sNorm = (qNodes(0, q) - ta) * invLen;
            const T alpha = a0 * (T(1) - sNorm) + a1 * sNorm;
            const T beta  = b0g * (T(1) - sNorm) + b1g * sNorm;
            // Exact identity from collocateBoundaryCrossingDerivative:
            //   d_j . nabla r = (1/alpha) * (n_j . nabla r + sgn * beta * t_j . nabla r)
            // Notice d_j^2 = (1/alpha) * (rn + sgn * beta * rt) -> d/dt gives gDt.
            const T num    = rn + sgn * beta * rt;
            const T dNumDt = rnt + sgn * (dBetaDt * rt + beta * rtt);

            gVal(q) = num / alpha;
            gDt(q)  = (dNumDt * alpha - num * dAlphaDt) / (alpha * alpha);
        }

        // 2a. Level-0 trace projection in S_{p, k+1, Z}^{inner}
        if (nIn0 > 0)
        {
            std::vector<gsMatrix<T>> ders0;
            b0.evalAllDers_into(qNodes, 2, ders0);
            gsMatrix<index_t> act0 = b0.active(qNodes);

            gsMatrix<T> A0 = gsMatrix<T>::Zero(nIn0, nIn0);
            gsVector<T> f0 = gsVector<T>::Zero(nIn0);
            for (index_t q = 0; q < nQ; ++q)
            {
                const T w = qWeights(q);
                for (index_t a = 0; a < act0.rows(); ++a)
                {
                    const index_t ia = act0(a, q) - 3;
                    if (ia < 0 || ia >= nIn0) continue;
                    const T va = ders0[0](a, q), da = ders0[1](a, q), dda = ders0[2](a, q);
                    f0(ia) += w * (va * rVal(q) + da * rDt(q) + dda * rDtt(q));
                    for (index_t b = 0; b < act0.rows(); ++b)
                    {
                        const index_t ib = act0(b, q) - 3;
                        if (ib < 0 || ib >= nIn0) continue;
                        A0(ia, ib) += w * (va * ders0[0](b, q) + da * ders0[1](b, q) + dda * ders0[2](b, q));
                    }
                }
            }
            const index_t off0 = sumUntil(sz, 1 + 2 * sIdx);
            dLoc.segment(off0, nIn0) = A0.ldlt().solve(f0);
        }

        // 2b. Level-1 crossing-derivative projection in S_{p-1, k, Z}^{inner}
        if (nIn1 > 0)
        {
            std::vector<gsMatrix<T>> ders1;
            b1.evalAllDers_into(qNodes, 1, ders1);
            gsMatrix<index_t> act1 = b1.active(qNodes);

            gsMatrix<T> A1 = gsMatrix<T>::Zero(nIn1, nIn1);
            gsVector<T> f1 = gsVector<T>::Zero(nIn1);
            for (index_t q = 0; q < nQ; ++q)
            {
                const T w = qWeights(q);
                for (index_t a = 0; a < act1.rows(); ++a)
                {
                    const index_t ia = act1(a, q) - 2;
                    if (ia < 0 || ia >= nIn1) continue;
                    const T va = ders1[0](a, q), da = ders1[1](a, q);
                    f1(ia) += w * (va * gVal(q) + da * gDt(q));
                    for (index_t b = 0; b < act1.rows(); ++b)
                    {
                        const index_t ib = act1(b, q) - 2;
                        if (ib < 0 || ib >= nIn1) continue;
                        A1(ia, ib) += w * (va * ders1[0](b, q) + da * ders1[1](b, q));
                    }
                }
            }
            const index_t off1 = sumUntil(sz, 2 + 2 * sIdx);
            dLoc.segment(off1, nIn1) = A1.ldlt().solve(f1);
        }
    }

    // 3. Patch-interior H^2-Ritz projection matching paper's Q after skeleton lifting
    if (sz[0] > 0)
    {
        const index_t nInt = sz[0];
        const gsVector<T> cSkel = emb.matrix.rightCols(nLoc - nInt) * dLoc.tail(nLoc - nInt);

        const gsBSplineBasis<T>& bu = tb.component(0);
        const gsBSplineBasis<T>& bv = tb.component(1);
        gsGaussRule<T> ruleU(bu.degree() + 4), ruleV(bv.degree() + 4);
        gsMatrix<T> qu, qv;
        gsVector<T> wu, wv;
        ruleU.mapToAll(bu.knots().breaks(), qu, wu);
        ruleV.mapToAll(bv.knots().breaks(), qv, wv);
        const index_t nQu = qu.cols(), nQv = qv.cols();
        const index_t nQ2 = nQu * nQv;

        gsMatrix<T> pts2D(2, nQ2);
        gsVector<T> w2D(nQ2);
        for (index_t j = 0; j < nQv; ++j)
            for (index_t i = 0; i < nQu; ++i)
            {
                const index_t q = i + j * nQu;
                pts2D(0, q) = qu(0, i);
                pts2D(1, q) = qv(0, j);
                w2D(q) = wu(i) * wv(j);
            }

        gsMatrix<T> Xq = geo.eval(pts2D);
        gsMatrix<T> gD1 = geo.deriv(pts2D);
        gsMatrix<T> gD2 = geo.deriv2(pts2D);
        gsVector<T> sV, sDu, sDv, sDuu, sDvv, sDuv;
        evalSpline2D(cSkel, pts2D, sV, sDu, sDv, sDuu, sDvv, sDuv);

        const std::vector<index_t> intIds = getInteriorDofs(tb);
        std::vector<index_t> bspToInt(tb.size(), -1);
        for (index_t kk = 0; kk < nInt; ++kk)
            bspToInt[intIds[kk]] = kk;

        std::vector<gsMatrix<T>> ders;
        tb.evalAllDers_into(pts2D, 2, ders);
        gsMatrix<index_t> act = tb.active(pts2D);

        gsSparseEntries<T> entries;
        entries.reserve(nQ2 * 25);
        gsVector<T> rhsInt = gsVector<T>::Zero(nInt);

        for (index_t q = 0; q < nQ2; ++q)
        {
            const T w = w2D(q);
            const gsVector<T> xPhys = Xq.col(q);
            T uVal = T(0);
            gsVector<T> gP;
            gsMatrix<T> hP;
            exact.evalJet(xPhys, uVal, gP, hP);

            gsVector<T> A1(2), A2(2), Auu(2), Avv(2), Auv(2);
            for (short_t c = 0; c < 2; ++c)
            {
                A1(c)  = gD1(2 * c + 0, q);
                A2(c)  = gD1(2 * c + 1, q);
                Auu(c) = gD2(3 * c + 0, q);
                Avv(c) = gD2(3 * c + 1, q);
                Auv(c) = gD2(3 * c + 2, q);
            }
            const T rv   = uVal - sV(q);
            const T rdu  = gP.dot(A1) - sDu(q);
            const T rdv  = gP.dot(A2) - sDv(q);
            const T rduu = (A1.dot(hP * A1) + gP.dot(Auu)) - sDuu(q);
            const T rdvv = (A2.dot(hP * A2) + gP.dot(Avv)) - sDvv(q);
            const T rduv = (A1.dot(hP * A2) + gP.dot(Auv)) - sDuv(q);

            for (index_t a = 0; a < act.rows(); ++a)
            {
                const index_t ia = bspToInt[act(a, q)];
                if (ia < 0) continue;
                const T va   = ders[0](a, q);
                const T dua  = ders[1](2 * a + 0, q), dva  = ders[1](2 * a + 1, q);
                const T duua = ders[2](3 * a + 0, q), dvva = ders[2](3 * a + 1, q), duva = ders[2](3 * a + 2, q);

                rhsInt(ia) += w * (va * rv + dua * rdu + dva * rdv
                                   + duua * rduu + dvva * rdvv + T(2) * duva * rduv);
                for (index_t b = 0; b < act.rows(); ++b)
                {
                    const index_t ib = bspToInt[act(b, q)];
                    if (ib < 0) continue;
                    const T vb   = ders[0](b, q);
                    const T dub  = ders[1](2 * b + 0, q), dvb  = ders[1](2 * b + 1, q);
                    const T duub = ders[2](3 * b + 0, q), dvvb = ders[2](3 * b + 1, q), duvb = ders[2](3 * b + 2, q);
                    const T val = w * (va * vb + dua * dub + dva * dvb
                                       + duua * duub + dvva * dvvb + T(2) * duva * duvb);
                    entries.add(ia, ib, val);
                }
            }
        }

        gsSparseMatrix<T> Aint(nInt, nInt);
        Aint.setFrom(entries);
        gsEigen::SimplicialLDLT<gsSparseMatrix<T>> ldlt;
        ldlt.compute(Aint);
        dLoc.head(nInt) = ldlt.solve(rhsInt);
    }

    return dLoc;
}

// ====================================================================
// Evaluate exact L2, H1, H2 errors and norms for a reconstructed solution
// ====================================================================
template <typename T>
void evaluateErrors(
    const gsMultiPatch<T>& mp,
    const gsMultiBasis<T>& dbasis,
    const gsMultiPatch<T>& sol,
    const ExactSpec<T>& exact,
    const gsFunctionExpr<T>* uPtr,
    const gsFunctionExpr<T>* gPtr,
    const gsFunctionExpr<T>* hPtr,
    T& errL2, T& errH1, T& errH2, T& normH2)
{
    gsExprEvaluator<T> ev;
    ev.setIntegrationDomain(dbasis.domain());
    ev.options().setReal("quA", exact.isBubble ? 2.0 : 1.5);
    ev.options().setInt("quB", exact.isBubble ? 4 : 5);

    auto G_map = ev.getMap(mp);
    auto u_sol = ev.getVariable(sol);

    T e0 = 0, e1 = 0, e2 = 0, u0 = 0, u1 = 0, u2 = 0;
    if (exact.isBubble)
    {
        auto u_ex = ev.getVariable(exact.bubbleData.field, G_map);
        e0 = ev.integral((u_sol - u_ex).sqNorm() * meas(G_map));
        e1 = ev.integral((igrad(u_sol, G_map) - igrad(u_ex)).sqNorm() * meas(G_map));
        e2 = ev.integral((ihess(u_sol, G_map) - ihess(u_ex)).sqNorm() * meas(G_map));
        u0 = ev.integral(u_ex.sqNorm() * meas(G_map));
        u1 = ev.integral(igrad(u_ex).sqNorm() * meas(G_map));
        u2 = ev.integral(ihess(u_ex).sqNorm() * meas(G_map));
    }
    else
    {
        auto u_ex = ev.getVariable(*uPtr, G_map);
        auto g_ex = ev.getVariable(*gPtr, G_map);
        auto h_ex = reshape(ev.getVariable(*hPtr, G_map), 2, 2);
        e0 = ev.integral((u_sol - u_ex).sqNorm() * meas(G_map));
        e1 = ev.integral((igrad(u_sol, G_map) - g_ex.tr()).sqNorm() * meas(G_map));
        e2 = ev.integral((ihess(u_sol, G_map) - h_ex).sqNorm() * meas(G_map));
        u0 = ev.integral(u_ex.sqNorm() * meas(G_map));
        u1 = ev.integral(g_ex.sqNorm() * meas(G_map));
        u2 = ev.integral(h_ex.sqNorm() * meas(G_map));
    }
    errL2  = std::sqrt(std::max(T(0), e0));
    errH1  = std::sqrt(std::max(T(0), e0 + e1));
    errH2  = std::sqrt(std::max(T(0), e0 + e1 + e2));
    normH2 = std::sqrt(std::max(T(0), u0 + u1 + u2));
}

// ====================================================================
// Main driver
// ====================================================================
int main(int argc, char* argv[])
{
    using T = real_t;

    std::string geometry("domain2d/2patch/2_patch_rectangle_non_bilinear.xml");
    std::string mode("all");
    std::string exactName("sincos");
    std::string csvPath("");
    std::string geomLabel("");
    std::string outDir("");
    index_t degree = 3;
    index_t smoothness = -1; // -1 => k = p - 2
    index_t minRef = 1;
    index_t maxRef = 3;
    index_t bubbleDeg = 0;
    T freqA = T(1);
    T delta = T(0.25);
    T eps = T(1e-6);
    T margin = T(0.15);
    T x0 = T(0), y0 = T(0);
    bool singVertex = false;
    bool homogeneousBC = false;
    bool plot = false;
    bool plotDomainOnly = false;

    gsCmdLine cmd("AS-G1 approximation error experiments (h2proj, biharmonic, pi_as).");
    cmd.addString("f", "file", "Geometry XML file or 'two_patch_distorted'.", geometry);
    cmd.addString("", "label", "Optional geometry label for CSV output.", geomLabel);
    cmd.addString("", "mode", "Mode: 'h2proj', 'biharmonic', 'pi_as', or 'all'.", mode);
    cmd.addString("", "exact", "Exact solution: 'sincos', 'bubble', 'sin_bubble', 'r25', 'r35', 'poly'.", exactName);
    cmd.addString("", "csv", "Append CSV rows to this file.", csvPath);
    cmd.addString("o", "outDir", "Output directory for ParaView (.pvd/.vtu) files.", outDir);
    cmd.addInt("p", "degree", "Spline degree p >= 3.", degree);
    cmd.addInt("k", "smoothness", "Interior smoothness k (1..p-2; -1 => p-2).", smoothness);
    cmd.addInt("m", "minRef", "Minimum uniform refinement level.", minRef);
    cmd.addInt("r", "maxRef", "Maximum uniform refinement level.", maxRef);
    cmd.addInt("", "bubbleDeg", "Degree/power for bubble exact solution (0 => p+2).", bubbleDeg);
    cmd.addReal("a", "frequency", "Frequency factor for sincos.", freqA);
    cmd.addReal("", "delta", "Distortion parameter for two_patch_distorted.", delta);
    cmd.addReal("e", "eps", "Tolerance for computeGluingData.", eps);
    cmd.addReal("", "margin", "Margin for bubble support.", margin);
    cmd.addReal("", "x0", "Singularity x0 for r25/r35.", x0);
    cmd.addReal("", "y0", "Singularity y0 for r25/r35.", y0);
    cmd.addSwitch("singVertex", "Auto-place r25/r35 singularity at highest-valence interior/interface vertex.", singVertex);
    cmd.addSwitch("homo", "Enforce homogeneous H_0^2(Omega) BCs.", homogeneousBC);
    cmd.addSwitch("plot", "Export ParaView (.pvd/.vtu) files for domain, exact, and solutions at maxRef.", plot);
    cmd.addSwitch("plotDomainOnly", "Export only the geometry domain (.pvd/.vtu) and exit.", plotDomainOnly);

    try {
        cmd.getValues(argc, argv);
    } catch (int rv) {
        return rv;
    }

    if (degree < 3) degree = 3;
    const short_t pDeg = static_cast<short_t>(degree);
    const short_t kReg = (smoothness < 0) ? static_cast<short_t>(pDeg - 2) : static_cast<short_t>(smoothness);
    GISMO_ENSURE(kReg >= 1 && kReg <= pDeg - 2, "Require 1 <= k <= p - 2.");

    if (geomLabel.empty())
    {
        if (geometry == "two_patch_distorted")
        {
            std::ostringstream oss;
            oss << "Omega_d" << std::fixed << std::setprecision(2) << delta;
            geomLabel = oss.str();
        }
        else
        {
            geomLabel = gsFileManager::getBasename(geometry);
        }
    }

    // ---- Load or generate geometry ----
    gsMultiPatch<T> mp;
    if (geometry == "two_patch_distorted")
    {
        mp = makeTwoPatchDistorted<T>(delta);
    }
    else
    {
        typename gsMultiPatch<T>::uPtr mpPtr = gsReadFile<>(geometry);
        GISMO_ENSURE(mpPtr != nullptr, "Cannot read geometry: " << geometry);
        mp = *mpPtr;
        mp.computeTopology();
    }

    // ---- Setup ParaView output directory ----
    std::string outPrefix;
    if (!outDir.empty())
    {
        std::string cur;
        for (size_t i = 0; i < outDir.size(); ++i)
        {
            cur.push_back(outDir[i]);
            if (outDir[i] == '/' && cur.size() > 1)
                gsFileManager::mkdir(cur);
        }
        if (outDir.back() != '/')
        {
            gsFileManager::mkdir(outDir);
            outDir.push_back('/');
        }
        outPrefix = outDir;
    }
    if (plotDomainOnly)
    {
        const std::string domFn = outPrefix + geomLabel + "_domain";
        gsWriteParaview<>(mp, domFn, 1000, true);
        gsInfo << "Exported domain: " << domFn << ".pvd\n";
        return 0;
    }
    const bool doPlot = (plot || !outDir.empty());
    bool wroteDomain = false;
    bool wroteExact = false;

    // ---- Compute gluing data & Definition 5 diagnostics ----
    gsMatrix<T> gd = computeGluingData(mp, eps);
    const GeomStats<T> gst = computeGeomStats(mp, gd);

    // ---- Build exact solution ----
    ExactSpec<T> exact;
    exact.name = exactName;
    exact.freqA = freqA;
    exact.x0 = x0;
    exact.y0 = y0;
    exact.isBubble = (exactName == "bubble" || exactName == "sin_bubble");
    exact.isSmooth = (exactName == "sincos" || exactName == "poly" || exact.isBubble);

    if (singVertex && (exactName == "r25" || exactName == "r35"))
    {
        index_t val = 0;
        bool isInt = false;
        if (findSingularVertex(mp, exact.x0, exact.y0, val, isInt))
        {
            gsInfo << "Auto-placed singularity at (" << exact.x0 << ", " << exact.y0
                   << "), valence=" << val << ", interior=" << (isInt ? "yes" : "no") << "\n";
        }
    }
    if (exact.isBubble)
    {
        homogeneousBC = true;
        const index_t bDeg = (bubbleDeg > 0) ? bubbleDeg : (degree + 2);
        if (exactName == "sin_bubble")
            exact.bubbleData = makeTrigBubble(mp, std::max<index_t>(bDeg, 4), margin);
        else
            exact.bubbleData = makeBSplineBubble(mp, bDeg, margin);
    }

    std::unique_ptr<gsFunctionExpr<T>> uPtr = exact.makeU();
    std::unique_ptr<gsFunctionExpr<T>> gPtr = exact.makeGrad();
    std::unique_ptr<gsFunctionExpr<T>> hPtr = exact.makeHess();
    std::unique_ptr<gsFunctionExpr<T>> rhsPtr = exact.makeRhs();

    // ---- Boundary conditions & corner normals ----
    gsConstantFunction<T> zero;
    gsBoundaryConditions<T> bcFull, bcEmpty;
    for (auto it = mp.bBegin(); it != mp.bEnd(); ++it)
        bcFull.add(it->patch, it->side(), "ValuesAndDerivatives", zero);

    std::vector<std::vector<patchCorner>> bndVerts = getBoundaryVertices(mp, bcFull, "ValuesAndDerivatives");
    gsMatrix<T> normalsForPatches = gsMatrix<T>::Zero(mp.nPatches(), 8);
    cornerConditions ccFull;
    for (size_t i = 0; i < bndVerts.size(); ++i)
    {
        gsVector<T> normal = getOuterNormalDerivative(mp, bndVerts[i]);
        for (size_t j = 0; j < bndVerts[i].size(); ++j)
            normalsForPatches.block(bndVerts[i][j].patch, 2 * (bndVerts[i][j].m_index - 1), 1, 2) = normal.transpose();
        ccFull.push_back(cornerCondition{
            bndVerts[i][0],
            normal.norm() < T(1e-6) ? cornerConditionType::all : cornerConditionType::valuesNormals
        });
    }
    for (size_t i = 0; i < mp.nPatches(); ++i)
        for (index_t j = 0; j < 4; ++j)
            if (normalsForPatches.block(i, 2 * j, 1, 2).norm() < T(1e-6))
            {
                normalsForPatches(i, 2 * j) = T(1);
                normalsForPatches(i, 2 * j + 1) = T(0);
            }

    // ---- Modes to execute ----
    std::vector<std::string> modes;
    if (mode == "all")
        modes = {"h2proj", "biharmonic", "pi_as"};
    else
        modes = {mode};

    gsInfo << "=== " << geomLabel << " (nP=" << mp.nPatches() << ", p=" << pDeg << ", k=" << kReg
           << ", exact=" << exactName << ", homo=" << homogeneousBC << ") ===\n";
    gsInfo << "Def 5 stats: minDetJ=" << gst.minDetJ
           << " invDetJ_max=" << gst.invDetJMax
           << " alpha_max=" << gst.alphaMax
           << " invAlpha_max=" << gst.invAlphaMax
           << " beta_max=" << gst.betaMax << "\n";

    // ---- Prepare CSV output ----
    std::ofstream csv;
    if (!csvPath.empty())
    {
        bool writeHeader = true;
        {
            std::ifstream check(csvPath);
            if (check.good() && check.peek() != std::ifstream::traits_type::eof())
                writeHeader = false;
        }
        csv.open(csvPath, std::ios::app);
        if (writeHeader)
            csv << "geom,mode,exact,homo,p,k,ref,h_Z,h_phys,hZ_le_inv_p1,nDofs,"
                << "inv_detJ_max,alpha_max,inv_alpha_max,beta_max,"
                << "err_L2,err_H1,err_H2,rel_H2,rate_L2,rate_H1,rate_H2,"
                << "pi_compat_err,wall_ms\n";
    }

    // ---- Run each mode across refinements ----
    for (const std::string& mName : modes)
    {
        gsInfo << "\n--- Mode: " << mName << " ---\n";
        gsInfo << std::setw(4) << "ref" << std::setw(10) << "h_Z" << std::setw(10) << "h_phys"
               << std::setw(9) << "nDofs" << std::setw(13) << "err_L2" << std::setw(7) << "rL2"
               << std::setw(13) << "err_H1" << std::setw(7) << "rH1"
               << std::setw(13) << "err_H2" << std::setw(7) << "rH2"
               << std::setw(11) << "rel_H2" << std::setw(10) << "ms" << "\n";

        T prevH = 0, prevL2 = 0, prevH1 = 0, prevH2 = 0;
        for (index_t ref = minRef; ref <= maxRef; ++ref)
        {
            const auto t0 = std::chrono::steady_clock::now();

            gsMultiBasis<T> dbasis = buildAsG1PolynomialMultiBasis(mp, pDeg, kReg, ref);
            T hZ = T(0);
            for (size_t i = 0; i < mp.nPatches(); ++i)
                hZ = std::max(hZ, dbasis[i].getMaxCellLength());
            const T hPhys = computePhysicalMeshSize(mp, dbasis);
            const bool meshCondOk = (hZ <= T(1) / T(pDeg + 1) + T(1e-12));

            // Build per-patch Argyris embeddings (unscaled for clean compatibility check & exactness)
            std::vector<gsArgyrisEmbedding<T>> argBasis;
            gsBlockSparseMatrix<T> argGlobalCreator(mp.nPatches(), mp.nPatches());
            for (size_t i = 0; i < mp.nPatches(); ++i)
            {
                argBasis.push_back(deriveArgyrisBasisEmbedding(
                    dynamic_cast<const gsTensorBSplineBasis<2, T>&>(dbasis[i]),
                    gsMatrix<T>(gd.row(i)),
                    gsMatrix<T>(normalsForPatches.row(i)),
                    mp.patch(i)));
                argGlobalCreator.set(i, i, argBasis[i].matrix);
            }
            gsSparseMatrix<T> argGlobal = argGlobalCreator;

            const bool elimBC = (mName == "biharmonic") || (mName == "h2proj" && homogeneousBC);
            gsDofMapper mapper = elimBC
                ? makeMapperForArgyrisBasis(mp, argBasis, bcFull, ccFull)
                : makeMapperForArgyrisBasis(mp, argBasis, bcEmpty, cornerConditions());

            gsSparseMatrix<T> T_global = argGlobal * asEmbeddingMatrix<T>(mapper.size(), mapper.asVector()).transpose();
            const index_t nFree = mapper.freeSize();
            const index_t nBnd  = mapper.boundarySize();
            gsSparseMatrix<T> T_free = T_global.leftCols(nFree);
            gsSparseMatrix<T> T_bnd  = T_global.rightCols(nBnd);

            gsMatrix<T> solDiscont;
            T compatErr = T(0);
            index_t nDofsReported = nFree;

            if (mName == "pi_as")
            {
                nDofsReported = mapper.size();
                std::vector<gsVector<T>> patchDofs(mp.nPatches());
                for (size_t i = 0; i < mp.nPatches(); ++i)
                {
                    patchDofs[i] = computePatchAsG1ProjectionDofs2D(
                        dynamic_cast<const gsTensorBSplineBasis<2, T>&>(dbasis[i]),
                        mp.patch(i),
                        gsMatrix<T>(gd.row(i)),
                        gsMatrix<T>(normalsForPatches.row(i)),
                        argBasis[i],
                        exact);
                }

                // Scatter to global DOF vector and verify compatibility across ALL shared DOFs
                gsVector<T> dGlobal = gsVector<T>::Zero(mapper.size());
                std::vector<bool> seen(mapper.size(), false);
                for (size_t i = 0; i < mp.nPatches(); ++i)
                {
                    for (index_t loc = 0; loc < patchDofs[i].size(); ++loc)
                    {
                        const index_t gIdx = mapper.index(loc, i);
                        if (!seen[gIdx])
                        {
                            dGlobal(gIdx) = patchDofs[i](loc);
                            seen[gIdx] = true;
                        }
                        else
                        {
                            const T diff = std::abs(dGlobal(gIdx) - patchDofs[i](loc));
                            if (diff > compatErr) compatErr = diff;
                        }
                    }
                }
                solDiscont = T_global * dGlobal;
            }
            else if (mName == "h2proj")
            {
                gsMatrix<T> solBnd;
                if (elimBC && !homogeneousBC && nBnd > 0)
                {
                    gsExprAssembler<T> Ab(1, 1);
                    Ab.setIntegrationDomain(dbasis.domain());
                    Ab.options().setReal("quA", 1.5);
                    Ab.options().setInt("quB", 5);
                    auto Gm = Ab.getMap(mp);
                    auto us = Ab.getSpace(dbasis);
                    auto ue = Ab.getCoeff(*uPtr, Gm);
                    auto ge = Ab.getCoeff(*gPtr, Gm);
                    Ab.initSystem();
                    Ab.assembleBdr(bcFull.get("ValuesAndDerivatives"),
                        us * us.tr() * meas(Gm)
                        + (igrad(us, Gm) * unv(Gm)) * (igrad(us, Gm) * unv(Gm)).tr() * meas(Gm),
                        us * ue * meas(Gm)
                        + (igrad(us, Gm) * unv(Gm)) * (ge.tr() * unv(Gm)) * meas(Gm));
                    gsSparseMatrix<T> Mb = T_bnd.transpose() * Ab.matrix() * T_bnd;
                    gsMatrix<T> Fb = T_bnd.transpose() * Ab.rhs();
                    makeSparseCholeskySolver(Mb)->apply(Fb, solBnd);
                }
                else
                {
                    solBnd.setZero(nBnd, 1);
                }

                gsExprAssembler<T> A(1, 1);
                A.setIntegrationDomain(dbasis.domain());
                A.options().setReal("quA", exact.isBubble ? 2.0 : 1.5);
                A.options().setInt("quB", exact.isBubble ? 4 : 5);
                auto Gm = A.getMap(mp);
                auto us = A.getSpace(dbasis);
                A.initSystem();
                if (exact.isBubble)
                {
                    auto ue = A.getCoeff(exact.bubbleData.field, Gm);
                    A.assemble(
                        (us * us.tr() + igrad(us, Gm) * igrad(us, Gm).tr()
                         + (ihess(us, Gm) % ihess(us, Gm).tr())) * meas(Gm),
                        (us * ue + igrad(us, Gm) * igrad(ue).tr()
                         + (ihess(us, Gm) % ihess(ue))) * meas(Gm));
                }
                else
                {
                    auto ue = A.getCoeff(*uPtr, Gm);
                    auto ge = A.getCoeff(*gPtr, Gm);
                    auto he = reshape(A.getCoeff(*hPtr, Gm), 2, 2);
                    A.assemble(
                        (us * us.tr() + igrad(us, Gm) * igrad(us, Gm).tr()
                         + (ihess(us, Gm) % ihess(us, Gm).tr())) * meas(Gm),
                        (us * ue + igrad(us, Gm) * ge
                         + (ihess(us, Gm) % he)) * meas(Gm));
                }
                gsSparseMatrix<T> Kf = T_free.transpose() * A.matrix() * T_free;
                gsMatrix<T> Ff = (elimBC && !homogeneousBC && nBnd > 0)
                    ? gsMatrix<T>(T_free.transpose() * (A.rhs() - A.matrix() * (T_bnd * solBnd)))
                    : gsMatrix<T>(T_free.transpose() * A.rhs());
                gsMatrix<T> solFree;
                makeSparseCholeskySolver(Kf)->apply(Ff, solFree);
                solDiscont = T_free * solFree;
                if (elimBC && !homogeneousBC && nBnd > 0)
                    solDiscont += T_bnd * solBnd;
            }
            else if (mName == "biharmonic")
            {
                gsMatrix<T> solBnd;
                if (!homogeneousBC && nBnd > 0)
                {
                    gsExprAssembler<T> Ab(1, 1);
                    Ab.setIntegrationDomain(dbasis.domain());
                    Ab.options().setReal("quA", 1.5);
                    Ab.options().setInt("quB", 5);
                    auto Gm = Ab.getMap(mp);
                    auto us = Ab.getSpace(dbasis);
                    auto ue = Ab.getCoeff(*uPtr, Gm);
                    auto ge = Ab.getCoeff(*gPtr, Gm);
                    Ab.initSystem();
                    Ab.assembleBdr(bcFull.get("ValuesAndDerivatives"),
                        us * us.tr() * meas(Gm)
                        + (igrad(us, Gm) * unv(Gm)) * (igrad(us, Gm) * unv(Gm)).tr() * meas(Gm),
                        us * ue * meas(Gm)
                        + (igrad(us, Gm) * unv(Gm)) * (ge.tr() * unv(Gm)) * meas(Gm));
                    gsSparseMatrix<T> Mb = T_bnd.transpose() * Ab.matrix() * T_bnd;
                    gsMatrix<T> Fb = T_bnd.transpose() * Ab.rhs();
                    makeSparseCholeskySolver(Mb)->apply(Fb, solBnd);
                }
                else
                {
                    solBnd.setZero(nBnd, 1);
                }

                gsExprAssembler<T> A(1, 1);
                A.setIntegrationDomain(dbasis.domain());
                A.options().setReal("quA", exact.isBubble ? 2.0 : 1.5);
                A.options().setInt("quB", exact.isBubble ? 4 : 5);
                auto Gm = A.getMap(mp);
                auto us = A.getSpace(dbasis);
                A.initSystem();
                if (exact.isBubble)
                {
                    auto lapEx = A.getCoeff(exact.bubbleData.lapField, Gm);
                    A.assemble(ilapl(us, Gm) * ilapl(us, Gm).tr() * meas(Gm),
                               ilapl(us, Gm) * lapEx * meas(Gm));
                }
                else
                {
                    auto fEx = A.getCoeff(*rhsPtr, Gm);
                    A.assemble(ilapl(us, Gm) * ilapl(us, Gm).tr() * meas(Gm),
                               us * fEx * meas(Gm));
                }
                gsSparseMatrix<T> Kf = T_free.transpose() * A.matrix() * T_free;
                gsMatrix<T> Ff = (!homogeneousBC && nBnd > 0)
                    ? gsMatrix<T>(T_free.transpose() * (A.rhs() - A.matrix() * (T_bnd * solBnd)))
                    : gsMatrix<T>(T_free.transpose() * A.rhs());
                gsMatrix<T> solFree;
                makeSparseCholeskySolver(Kf)->apply(Ff, solFree);
                solDiscont = T_free * solFree;
                if (!homogeneousBC && nBnd > 0)
                    solDiscont += T_bnd * solBnd;
            }
            else
            {
                GISMO_ERROR("Unknown mode: " << mName);
            }

            // Reconstruct multi-patch solution
            gsMultiPatch<T> sol;
            index_t offset = 0;
            for (size_t i = 0; i < mp.nPatches(); ++i)
            {
                const index_t szP = argBasis[i].matrix.rows();
                gsMatrix<T> ci = solDiscont.block(offset, 0, szP, 1);
                offset += szP;
                const gsTensorBSplineBasis<2, T>& tb = dynamic_cast<const gsTensorBSplineBasis<2, T>&>(dbasis[i]);
                sol.addPatch(tb.makeGeometry(give(ci)));
            }

            const auto t1 = std::chrono::steady_clock::now();
            const double wallMs = std::chrono::duration<double, std::milli>(t1 - t0).count();

            // Error evaluation
            T errL2 = 0, errH1 = 0, errH2 = 0, normH2 = 1;
            evaluateErrors(mp, dbasis, sol, exact, uPtr.get(), gPtr.get(), hPtr.get(),
                           errL2, errH1, errH2, normH2);
            const T relH2 = (normH2 > T(0)) ? (errH2 / normH2) : errH2;

            T rL2 = 0, rH1 = 0, rH2 = 0;
            if (ref > minRef && prevH > T(0) && errL2 > T(0) && errH1 > T(0) && errH2 > T(0))
            {
                const T hr = std::log(prevH / hPhys);
                rL2 = std::log(prevL2 / errL2) / hr;
                rH1 = std::log(prevH1 / errH1) / hr;
                rH2 = std::log(prevH2 / errH2) / hr;
            }

            gsInfo << std::setw(4) << ref
                   << std::setw(10) << std::fixed << std::setprecision(4) << hZ
                   << std::setw(10) << std::fixed << std::setprecision(4) << hPhys
                   << std::setw(9) << nDofsReported
                   << std::setw(13) << std::scientific << std::setprecision(3) << errL2;
            if (ref > minRef) gsInfo << std::setw(7) << std::fixed << std::setprecision(2) << rL2;
            else              gsInfo << std::setw(7) << "-";
            gsInfo << std::setw(13) << std::scientific << std::setprecision(3) << errH1;
            if (ref > minRef) gsInfo << std::setw(7) << std::fixed << std::setprecision(2) << rH1;
            else              gsInfo << std::setw(7) << "-";
            gsInfo << std::setw(13) << std::scientific << std::setprecision(3) << errH2;
            if (ref > minRef) gsInfo << std::setw(7) << std::fixed << std::setprecision(2) << rH2;
            else              gsInfo << std::setw(7) << "-";
            gsInfo << std::setw(11) << std::scientific << std::setprecision(3) << relH2
                   << std::setw(10) << std::fixed << std::setprecision(1) << wallMs;
            if (mName == "pi_as")
                gsInfo << "  [compat=" << std::scientific << std::setprecision(2) << compatErr << "]";
            if (!meshCondOk)
                gsInfo << "  [h_Z>1/(p+1)]";
            gsInfo << "\n" << std::flush;

            if (csv.is_open())
            {
                csv << geomLabel << "," << mName << "," << exactName << "," << (homogeneousBC ? 1 : 0)
                    << "," << pDeg << "," << kReg << "," << ref
                    << "," << std::setprecision(8) << hZ << "," << hPhys << "," << (meshCondOk ? 1 : 0)
                    << "," << nDofsReported
                    << "," << gst.invDetJMax << "," << gst.alphaMax << "," << gst.invAlphaMax << "," << gst.betaMax
                    << "," << std::scientific << std::setprecision(8)
                    << errL2 << "," << errH1 << "," << errH2 << "," << relH2
                    << "," << std::fixed << std::setprecision(4)
                    << rL2 << "," << rH1 << "," << rH2
                    << "," << std::scientific << std::setprecision(4) << compatErr
                    << "," << std::fixed << std::setprecision(2) << wallMs << "\n";
                csv.flush();
            }

            prevH = hPhys;
            prevL2 = errL2;
            prevH1 = errH1;
            prevH2 = errH2;

            if (doPlot && ref == maxRef)
            {
                if (!wroteDomain)
                {
                    gsWriteParaview<>(mp, outPrefix + geomLabel + "_domain", 1000, true);
                    wroteDomain = true;
                }
                if (!wroteExact)
                {
                    const std::string exFn = outPrefix + geomLabel + "_" + exactName + "_exact";
                    if (exact.isBubble)
                    {
                        gsField<T> exField(mp, exact.bubbleData.field, false);
                        gsWriteParaview<>(exField, exFn, 1000);
                    }
                    else
                    {
                        gsField<T> exField(mp, *uPtr, false);
                        gsWriteParaview<>(exField, exFn, 1000);
                    }
                    wroteExact = true;
                }
                const std::string solFn = outPrefix + geomLabel + "_" + exactName + "_" + mName
                    + "_p" + std::to_string(pDeg) + "_r" + std::to_string(ref) + "_sol";
                gsField<T> solField(mp, sol);
                gsWriteParaview<>(solField, solFn, 1000);
                gsInfo << "  -> Exported ParaView: " << solFn << ".pvd\n";
            }
        }
    }
    return 0;
}
