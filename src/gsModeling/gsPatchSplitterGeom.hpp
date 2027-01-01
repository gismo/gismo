/** @file gsPatchSplitterGeom.hpp
    @brief 2D geometric primitives, CAD B-spline curve operations, polygon utilities,
           Winslow/Jacobian patch evaluators, and 1D interval slicing for gsPatchSplitter.

    This file is part of the G+Smo library.
    Author(s): F. Hasanova, Antigravity
*/

#pragma once

#include <gsCore/gsLinearAlgebra.h>
#include <gsModeling/gsPlanarDomainGenerator.h>
#include <gsModeling/gsPlanarDomain.h>
#include <gsModeling/gsCoonsPatch.h>
#include <gsNurbs/gsBSpline.h>
#include <gsNurbs/gsTensorBSpline.h>
#include <gsNurbs/gsKnotVector.h>

#include <vector>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <map>
#include <memory>
#include <limits>
#include <utility>

namespace gismo {
namespace internal_splitter {

template <class T>
inline gsPoint2D<T> evalCurvePoint(const gsCurve<T>& curve, T t)
{
    gsMatrix<T> u(1, 1);
    u(0, 0) = t;
    gsMatrix<T> pt;
    curve.eval_into(u, pt);
    return gsPoint2D<T>(pt(0, 0), pt(1, 0));
}

template <class T>
inline gsPoint2D<T> evalCurveDeriv(const gsCurve<T>& curve, T t)
{
    gsMatrix<T> u(1, 1);
    u(0, 0) = t;
    gsMatrix<T> der;
    curve.deriv_into(u, der);
    return gsPoint2D<T>(der(0, 0), der(1, 0));
}

template <class T>
inline gsPoint2D<T> startPoint(const gsCurve<T>& crv)
{
    gsMatrix<T> pr = crv.parameterRange();
    return evalCurvePoint(crv, pr(0, 0));
}

template <class T>
inline gsPoint2D<T> endPoint(const gsCurve<T>& crv)
{
    gsMatrix<T> pr = crv.parameterRange();
    return evalCurvePoint(crv, pr(0, 1));
}

template <class T>
inline gsBSpline<T>* makeStraightBSpline(const gsPoint2D<T>& p0, const gsPoint2D<T>& p1, int degree)
{
    int n = degree + 1;
    gsKnotVector<T> kv(0.0, 1.0, 0, n, 1, degree);
    gsMatrix<T> coefs(n, 2);
    for (int i = 0; i < n; ++i) {
        T t = static_cast<T>(i) / static_cast<T>(degree);
        coefs(i, 0) = (1.0 - t) * p0.x + t * p1.x;
        coefs(i, 1) = (1.0 - t) * p0.y + t * p1.y;
    }
    return new gsBSpline<T>(kv, coefs);
}

template <class T>
inline void safeNormalizeKnotVector01(gsKnotVector<T>& kv)
{
    const short_t d = kv.degree();
    const index_t sz = static_cast<index_t>(kv.size());
    if (d < 0 || sz < 2 * (d + 1)) return;
    const T a = *kv.domainBegin();
    const T b = *kv.domainEnd();
    if (std::abs(a) <= T(1e-14) && std::abs(b - T(1)) <= T(1e-14))
        return;
    const T span = b - a;
    if (span <= T(1e-15)) return;

    std::vector<T> kts;
    kts.reserve(static_cast<size_t>(sz));
    for (short_t m = 0; m < d + 1; ++m)
        kts.push_back(T(0));
    T curVal = T(0);
    int curRun = 0;
    for (index_t j = d + 1; j < sz - (d + 1); ++j) {
        T u = (kv[j] - a) / span;
        u = std::max(T(1e-12), std::min(T(1) - T(1e-12), u));
        if (curRun > 0 && u <= curVal + T(1e-13)) {
            if (curRun >= d) {
                u = std::min(T(1) - T(1e-12), curVal + T(1e-11));
                curVal = u;
                curRun = 1;
            } else {
                u = curVal;
                ++curRun;
            }
        } else {
            curVal = u;
            curRun = 1;
        }
        kts.push_back(u);
    }
    for (short_t m = 0; m < d + 1; ++m)
        kts.push_back(T(1));
    kv = gsKnotVector<T>(kts, d);
}

template <class T>
inline void safeReverseKnotVector01(gsKnotVector<T>& kv)
{
    const short_t d = kv.degree();
    const index_t sz = static_cast<index_t>(kv.size());
    if (d < 0 || sz < 2 * (d + 1)) return;
    const T a = *kv.domainBegin();
    const T b = *kv.domainEnd();
    const T span = std::max(T(1e-15), b - a);

    std::vector<T> kts(static_cast<size_t>(sz), T(0));
    for (short_t m = 0; m < d + 1; ++m)
        kts[m] = T(0);
    T curVal = T(0);
    int curRun = 0;
    for (index_t k = d + 1; k < sz - (d + 1); ++k) {
        T u = (b - kv[sz - 1 - k]) / span;
        u = std::max(T(1e-12), std::min(T(1) - T(1e-12), u));
        if (curRun > 0 && u <= curVal + T(1e-13)) {
            if (curRun >= d) {
                u = std::min(T(1) - T(1e-12), curVal + T(1e-11));
                curVal = u;
                curRun = 1;
            } else {
                u = curVal;
                ++curRun;
            }
        } else {
            curVal = u;
            curRun = 1;
        }
        kts[k] = u;
    }
    for (short_t m = 0; m < d + 1; ++m)
        kts[sz - 1 - m] = T(1);
    kv = gsKnotVector<T>(kts, d);
}

template <class T>
inline void safeReverseTensorBSpline(gsTensorBSpline<2, T>& tb, int dir)
{
    safeReverseKnotVector01(tb.knots(dir));
    const int nu = tb.basis().component(0).size();
    const int nv = tb.basis().component(1).size();
    gsMatrix<T>& cf = tb.coefs();
    if (dir == 0) {
        for (int j = 0; j < nv; ++j) {
            for (int i = 0; i < nu / 2; ++i)
                cf.row(i + j * nu).swap(cf.row((nu - 1 - i) + j * nu));
        }
    } else {
        for (int j = 0; j < nv / 2; ++j) {
            for (int i = 0; i < nu; ++i)
                cf.row(i + j * nu).swap(cf.row(i + (nv - 1 - j) * nu));
        }
    }
}

template <class T>
inline void safeReverseCurve(gsCurve<T>& crv)
{
    if (auto* bsp = dynamic_cast<gsBSpline<T>*>(&crv)) {
        safeReverseKnotVector01(bsp->knots());
        gsMatrix<T> rc = bsp->coefs().colwise().reverse();
        bsp->setCoefs(give(rc));
        return;
    }
    crv.reverse();
}

template <class T>
inline void safeNormalizeKnots01(gsBSpline<T>& bsp)
{
    safeNormalizeKnotVector01(bsp.knots());
}

template <class T>
inline T curveIntegratedTurnRad(const gsBSpline<T>& bsp, int nSamples = 24)
{
    const gsMatrix<T> pr = bsp.parameterRange();
    const T u0 = pr(0, 0), u1 = pr(0, 1);
    gsMatrix<T> uMat(1, nSamples + 1), pts;
    for (int i = 0; i <= nSamples; ++i)
        uMat(0, i) = u0 + (u1 - u0) * (static_cast<T>(i) / static_cast<T>(nSamples));
    bsp.eval_into(uMat, pts);

    T totTurn = T(0);
    gsPoint2D<T> prevTan(0, 0);
    bool hasPrev = false;
    for (int i = 1; i <= nSamples; ++i) {
        T dx = pts(0, i) - pts(0, i - 1);
        T dy = pts(1, i) - pts(1, i - 1);
        T ds = std::hypot(dx, dy);
        if (ds > T(1e-14)) {
            gsPoint2D<T> curTan(dx / ds, dy / ds);
            if (hasPrev) {
                T cr = prevTan.x * curTan.y - prevTan.y * curTan.x;
                T dt = prevTan.x * curTan.x + prevTan.y * curTan.y;
                totTurn += std::abs(std::atan2(cr, dt));
            }
            prevTan = curTan;
            hasPrev = true;
        }
    }
    return totTurn;
}

template <class T>
inline gsBSpline<T>* toClampedBSpline(const gsCurve<T>& curve, int target_degree)
{
    const auto* bsp = dynamic_cast<const gsBSpline<T>*>(&curve);
    if (bsp) {
        auto copy = new gsBSpline<T>(*bsp);
        safeNormalizeKnots01(*copy);
        if (copy->degree() < target_degree) {
            copy->degreeElevate(target_degree - copy->degree());
        }
        return copy;
    }

    int n = target_degree + 1;
    gsMatrix<T> pr = curve.parameterRange();
    T u0 = pr(0, 0);
    T u1 = pr(0, 1);
    gsKnotVector<T> kv(0.0, 1.0, 0, n, 1, target_degree);
    gsMatrix<T> coefs(n, 2);
    for (int i = 0; i < n; ++i) {
        T t = static_cast<T>(i) / static_cast<T>(n - 1);
        T u_val = u0 + t * (u1 - u0);
        auto p = evalCurvePoint(curve, u_val);
        coefs(i, 0) = p.x;
        coefs(i, 1) = p.y;
    }
    return new gsBSpline<T>(kv, coefs);
}

template <class T>
inline void splitBSplineExact(const gsCurve<T>& crv, T t_split, gsBSpline<T>& left, gsBSpline<T>& right)
{
    std::unique_ptr<gsBSpline<T>> bsp(toClampedBSpline(crv, 3));
    bsp->splitAt(t_split, left, right);
    safeNormalizeKnots01(left);
    safeNormalizeKnots01(right);
}

template <class T>
inline T arcLengthSplitParam(const gsCurve<T>& crv, T frac = 0.5, int nSamples = 40)
{
    gsMatrix<T> pr = crv.parameterRange();
    T u0 = pr(0, 0), u1 = pr(0, 1);
    std::vector<T> u(nSamples + 1), s(nSamples + 1, T(0));
    gsMatrix<T> uMat(1, nSamples + 1), valMat;
    for (int i = 0; i <= nSamples; ++i) {
        T ui = u0 + (u1 - u0) * (static_cast<T>(i) / static_cast<T>(nSamples));
        u[i] = ui;
        uMat(0, i) = ui;
    }
    crv.eval_into(uMat, valMat);
    for (int i = 1; i <= nSamples; ++i) {
        T dx = valMat(0, i) - valMat(0, i - 1);
        T dy = valMat(1, i) - valMat(1, i - 1);
        s[i] = s[i - 1] + std::hypot(dx, dy);
    }
    T target = frac * s.back();
    if (s.back() <= 1e-14) return u0 + frac * (u1 - u0);
    for (int i = 1; i <= nSamples; ++i) {
        if (s[i] >= target) {
            T ds = s[i] - s[i - 1];
            T alpha = (ds > 1e-14) ? (target - s[i - 1]) / ds : T(0);
            T uVal = u[i - 1] + alpha * (u[i] - u[i - 1]);
            return (uVal - u0) / (u1 - u0);
        }
    }
    return frac;
}

template <class T>
inline void harmonizeBSplinePair(std::unique_ptr<gsBSpline<T>>& a, std::unique_ptr<gsBSpline<T>>& b)
{
    safeNormalizeKnots01(*a);
    safeNormalizeKnots01(*b);
    int maxDeg = std::max(a->degree(), b->degree());
    if (a->degree() < maxDeg) a->degreeElevate(maxDeg - a->degree());
    if (b->degree() < maxDeg) b->degreeElevate(maxDeg - b->degree());

    const auto& kvA = a->knots();
    const auto& kvB = b->knots();
    if (kvA.size() == kvB.size()) {
        bool same = true;
        for (size_t i = 0; i < kvA.size(); ++i) {
            if (std::abs(kvA[i] - kvB[i]) > T(1e-13)) { same = false; break; }
        }
        if (same) return;
    }

    gsKnotVector<T> kvUnion = kvA.knotUnion(kvB);
    std::vector<T> insA, insB;
    kvUnion.symDifference(kvA, insA);
    kvUnion.symDifference(kvB, insB);
    if (!insA.empty()) a->insertKnots(insA.begin(), insA.end());
    if (!insB.empty()) b->insertKnots(insB.begin(), insB.end());
}

template <class T>
inline gsTensorBSpline<2, T>* makeCoonsPatchFrom4Curves(
    const gsCurve<T>& south,
    const gsCurve<T>& east,
    const gsCurve<T>& north,
    const gsCurve<T>& west,
    int degree)
{
    std::unique_ptr<gsBSpline<T>> s(toClampedBSpline(south, degree));
    std::unique_ptr<gsBSpline<T>> e(toClampedBSpline(east, degree));
    std::unique_ptr<gsBSpline<T>> n(toClampedBSpline(north, degree));
    std::unique_ptr<gsBSpline<T>> w(toClampedBSpline(west, degree));

    harmonizeBSplinePair(s, n);
    harmonizeBSplinePair(w, e);

    const gsKnotVector<T>& kv_u = s->knots();
    const gsKnotVector<T>& kv_v = w->knots();
    int n_u = s->basis().size();
    int n_v = w->basis().size();

    gsMatrix<T> gr_u = kv_u.greville();
    gsMatrix<T> gr_v = kv_v.greville();

    const gsMatrix<T>& cS = s->coefs();
    const gsMatrix<T>& cE = e->coefs();
    const gsMatrix<T>& cN = n->coefs();
    const gsMatrix<T>& cW = w->coefs();

    gsPoint2D<T> P00(cS(0, 0), cS(0, 1));
    gsPoint2D<T> P10(cS(n_u - 1, 0), cS(n_u - 1, 1));
    gsPoint2D<T> P01(cN(0, 0), cN(0, 1));
    gsPoint2D<T> P11(cN(n_u - 1, 0), cN(n_u - 1, 1));

    gsMatrix<T> coefs(n_u * n_v, 2);

    for (int j = 0; j < n_v; ++j) {
        T eta = gr_v(0, j);
        for (int i = 0; i < n_u; ++i) {
            T xi = gr_u(0, i);

            T x_sn = (1.0 - eta) * cS(i, 0) + eta * cN(i, 0);
            T y_sn = (1.0 - eta) * cS(i, 1) + eta * cN(i, 1);

            T x_we = (1.0 - xi) * cW(j, 0) + xi * cE(j, 0);
            T y_we = (1.0 - xi) * cW(j, 1) + xi * cE(j, 1);

            T x_c = (1.0 - xi) * (1.0 - eta) * P00.x +
                    xi * (1.0 - eta) * P10.x +
                    (1.0 - xi) * eta * P01.x +
                    xi * eta * P11.x;
            T y_c = (1.0 - xi) * (1.0 - eta) * P00.y +
                    xi * (1.0 - eta) * P10.y +
                    (1.0 - xi) * eta * P01.y +
                    xi * eta * P11.y;

            int idx = i + j * n_u;
            coefs(idx, 0) = x_sn + x_we - x_c;
            coefs(idx, 1) = y_sn + y_we - y_c;
        }
    }

    return new gsTensorBSpline<2, T>(kv_u, kv_v, coefs);
}

// ============================================================================
// Hole-Free Geometry, Convexity, Jacobian & Intersection Utilities
// ============================================================================

template <class T>
struct CurveSeg {
    std::shared_ptr<gsBSpline<T>> bsp;

    CurveSeg() = default;
    explicit CurveSeg(const gsCurve<T>& crv, int degree) {
        bsp.reset(toClampedBSpline(crv, degree));
    }
    explicit CurveSeg(const gsBSpline<T>& b) {
        bsp = std::make_shared<gsBSpline<T>>(b);
        safeNormalizeKnots01(*bsp);
    }

    gsPoint2D<T> p0() const {
        if (!bsp) return gsPoint2D<T>(0, 0);
        const auto& c = bsp->coefs();
        return gsPoint2D<T>(c(0, 0), c(0, 1));
    }
    gsPoint2D<T> p1() const {
        if (!bsp) return gsPoint2D<T>(0, 0);
        const auto& c = bsp->coefs();
        const auto n = c.rows() - 1;
        return gsPoint2D<T>(c(n, 0), c(n, 1));
    }

    CurveSeg reversed() const {
        CurveSeg r;
        if (!bsp) return r;
        gsKnotVector<T> kv = bsp->knots();
        safeReverseKnotVector01(kv);
        gsMatrix<T> rc = bsp->coefs().colwise().reverse();
        r.bsp = std::make_shared<gsBSpline<T>>(give(kv), give(rc));
        return r;
    }

    std::pair<CurveSeg, CurveSeg> splitArc(T frac = 0.5) const {
        T tSplit = arcLengthSplitParam(*bsp, frac);
        tSplit = std::max(T(0.05), std::min(T(0.95), tSplit));
        gsBSpline<T> left, right;
        bsp->splitAt(tSplit, left, right);
        return {CurveSeg(left), CurveSeg(right)};
    }

    std::pair<CurveSeg, CurveSeg> splitAtParam(T tSplit) const {
        tSplit = std::max(T(1e-4), std::min(T(1) - T(1e-4), tSplit));
        gsBSpline<T> left, right;
        bsp->splitAt(tSplit, left, right);
        return {CurveSeg(left), CurveSeg(right)};
    }

    T closestParam(const gsPoint2D<T>& q) const {
        if (!bsp) return T(0.5);
        const int nS = 40;
        gsMatrix<T> uMat(1, nS + 1), ptsMat;
        for (int i = 0; i <= nS; ++i) {
            uMat(0, i) = static_cast<T>(i) / static_cast<T>(nS);
        }
        bsp->eval_into(uMat, ptsMat);

        T bestU = T(0.5);
        T bestD2 = std::numeric_limits<T>::max();
        for (int i = 0; i <= nS; ++i) {
            T dx = ptsMat(0, i) - q.x, dy = ptsMat(1, i) - q.y;
            T d2 = dx * dx + dy * dy;
            if (d2 < bestD2) { bestD2 = d2; bestU = uMat(0, i); }
        }
        T du = T(1) / static_cast<T>(nS);
        T a = std::max(T(0), bestU - du);
        T b = std::min(T(1), bestU + du);
        const T phi = T(0.6180339887498949);
        gsMatrix<T> uPt(1, 1), ptVal;
        auto evalD2 = [&](T u) -> T {
            uPt(0, 0) = u;
            bsp->eval_into(uPt, ptVal);
            T dx = ptVal(0, 0) - q.x, dy = ptVal(1, 0) - q.y;
            return dx * dx + dy * dy;
        };
        T c1 = b - phi * (b - a), c2 = a + phi * (b - a);
        T f1 = evalD2(c1), f2 = evalD2(c2);
        for (int it = 0; it < 18; ++it) {
            if (f1 < f2) {
                b = c2; c2 = c1; f2 = f1;
                c1 = b - phi * (b - a); f1 = evalD2(c1);
            } else {
                a = c1; c1 = c2; f1 = f2;
                c2 = a + phi * (b - a); f2 = evalD2(c2);
            }
        }
        return T(0.5) * (a + b);
    }
};

template <class T>
inline CurveSeg<T> makeStraightSeg(const gsPoint2D<T>& a, const gsPoint2D<T>& b, int degree)
{
    int n = degree + 1;
    gsKnotVector<T> kv(0.0, 1.0, 0, n, 1, degree);
    gsMatrix<T> coefs(n, 2);
    for (int i = 0; i < n; ++i) {
        T t = static_cast<T>(i) / static_cast<T>(degree);
        coefs(i, 0) = (1.0 - t) * a.x + t * b.x;
        coefs(i, 1) = (1.0 - t) * a.y + t * b.y;
    }
    CurveSeg<T> seg;
    seg.bsp = std::make_shared<gsBSpline<T>>(kv, coefs);
    return seg;
}

template <class T>
inline gsTensorBSpline<2, T>* makeCoonsFromCCWCycle(
    const CurveSeg<T>& e01,
    const CurveSeg<T>& e12,
    const CurveSeg<T>& e23,
    const CurveSeg<T>& e30,
    int degree)
{
    CurveSeg<T> north = e23.reversed();
    CurveSeg<T> west  = e30.reversed();
    return makeCoonsPatchFrom4Curves(*e01.bsp, *e12.bsp, *north.bsp, *west.bsp, degree);
}

template <class T>
inline T cross2(const gsPoint2D<T>& a, const gsPoint2D<T>& b, const gsPoint2D<T>& c)
{
    return (b.x - a.x) * (c.y - a.y) - (b.y - a.y) * (c.x - a.x);
}

template <class T>
inline bool isStrictlyConvexQuad(const gsPoint2D<T> c[4], T* minTriArea2 = nullptr)
{
    int sign = 0;
    T minCr = std::numeric_limits<T>::max();
    for (int i = 0; i < 4; ++i) {
        T cr = cross2(c[i], c[(i + 1) % 4], c[(i + 2) % 4]);
        T acr = std::abs(cr);
        if (acr < minCr) minCr = acr;
        if (acr <= T(1e-8)) {
            if (minTriArea2) *minTriArea2 = minCr;
            return false;
        }
        int s = (cr > 0) ? 1 : -1;
        if (sign == 0) sign = s;
        else if (s != sign) {
            if (minTriArea2) *minTriArea2 = minCr;
            return false;
        }
    }
    if (minTriArea2) *minTriArea2 = minCr;
    return true;
}

template <class T>
inline T computeDomainMinCornerAngleDeg(const gsPlanarDomain<T>& dom)
{
    const T radToDeg = T(180) / T(3.14159265358979323846);
    T minAng = T(180);
    for (int l = 0; l < dom.numLoops(); ++l) {
        const auto& lp = dom.loop(l);
        const int K = lp.size();
        // Compute signed area of loop polygon to determine orientation
        T signedArea2 = T(0);
        {
            std::vector<gsPoint2D<T>> poly;
            poly.reserve(K * 8);
            for (int i = 0; i < K; ++i) {
                const auto& c = lp.curve(i);
                gsMatrix<T> pr = c.parameterRange();
                for (int s = 0; s < 8; ++s) {
                    T t = pr(0, 0) + (pr(0, 1) - pr(0, 0)) * T(s) / T(8);
                    poly.push_back(evalCurvePoint(c, t));
                }
            }
            for (size_t i = 0; i < poly.size(); ++i) {
                size_t j = (i + 1) % poly.size();
                signedArea2 += poly[i].x * poly[j].y - poly[j].x * poly[i].y;
            }
        }
        // Outer loop CCW (area > 0) -> domain on left; Hole loop CW (area < 0) -> domain on left
        const bool domainOnLeft = (l == 0) ? (signedArea2 >= T(0)) : (signedArea2 <= T(0));
        for (int i = 0; i < K; ++i) {
            const auto& prevC = lp.curve((i + K - 1) % K);
            const auto& nextC = lp.curve(i);
            gsMatrix<T> pr0 = prevC.parameterRange(), pr1 = nextC.parameterRange();
            auto din  = evalCurveDeriv(prevC, pr0(0, 1));
            auto dout = evalCurveDeriv(nextC, pr1(0, 0));
            T n1 = std::hypot(din.x, din.y), n2 = std::hypot(dout.x, dout.y);
            if (n1 <= T(1e-14) || n2 <= T(1e-14)) continue;
            T cr = (din.x * dout.y - din.y * dout.x) / (n1 * n2);
            T dt = (din.x * dout.x + din.y * dout.y) / (n1 * n2);
            T turnRad = std::atan2(cr, dt);
            T intAng = domainOnLeft ? (T(180) - turnRad * radToDeg) : (T(180) + turnRad * radToDeg);
            if (intAng > T(1e-3) && intAng < minAng) minAng = intAng;
        }
    }
    return minAng;
}

template <class T>
inline std::vector<gsPoint2D<T>> generateTri1to3CenterCandidates(
    const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C,
    const gsPoint2D<T>& mAB, const gsPoint2D<T>& mBC, const gsPoint2D<T>& mCA,
    gsPoint2D<T>* outO_inc = nullptr, T* outLsum = nullptr)
{
    gsPoint2D<T> O_mid((mAB.x + mBC.x + mCA.x) / T(3), (mAB.y + mBC.y + mCA.y) / T(3));
    gsPoint2D<T> O_tri((A.x + B.x + C.x) / T(3), (A.y + B.y + C.y) / T(3));
    T la = B.dist(C), lb = C.dist(A), lc = A.dist(B), lsum = la + lb + lc;
    gsPoint2D<T> O_inc = (lsum > T(1e-14))
        ? gsPoint2D<T>((la * A.x + lb * B.x + lc * C.x) / lsum,
                       (la * A.y + lb * B.y + lc * C.y) / lsum)
        : O_tri;
    if (outO_inc) *outO_inc = O_inc;
    if (outLsum) *outLsum = lsum;

    std::vector<gsPoint2D<T>> cands = {O_mid, O_tri, O_inc};
    for (int s = 1; s <= 4; ++s) {
        T w = static_cast<T>(s) / T(5);
        cands.emplace_back((T(1) - w) * O_mid.x + w * O_inc.x, (T(1) - w) * O_mid.y + w * O_inc.y);
        cands.emplace_back((T(1) - w) * O_mid.x + w * O_tri.x, (T(1) - w) * O_mid.y + w * O_tri.y);
    }
    const gsPoint2D<T> verts3[3] = {A, B, C};
    const T vWeights[4] = {T(0.12), T(0.24), T(0.36), T(0.48)};
    for (const auto& V : verts3) {
        for (T w : vWeights) {
            cands.emplace_back((T(1) - w) * O_mid.x + w * V.x, (T(1) - w) * O_mid.y + w * V.y);
        }
    }
    return cands;
}

template <class T>
inline bool pickOptimalTri1to3Center(
    const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C,
    const gsPoint2D<T>& mAB, const gsPoint2D<T>& mBC, const gsPoint2D<T>& mCA,
    gsPoint2D<T>& outO)
{
    std::vector<gsPoint2D<T>> cands = generateTri1to3CenterCandidates(A, B, C, mAB, mBC, mCA);

    auto quadAngleMarginDeg = [](const gsPoint2D<T> q[4], T& minAngOut, T& maxAngOut) -> T {
        const T radToDeg = T(180) / T(3.14159265358979323846);
        T mn = T(360), mx = T(0);
        for (int k = 0; k < 4; ++k) {
            const auto& p0 = q[(k + 3) % 4];
            const auto& pk = q[k];
            const auto& p1 = q[(k + 1) % 4];
            T ux = p1.x - pk.x, uy = p1.y - pk.y;
            T vx = p0.x - pk.x, vy = p0.y - pk.y;
            T nu = std::hypot(ux, uy), nv = std::hypot(vx, vy);
            if (nu <= T(1e-14) || nv <= T(1e-14)) { minAngOut = T(0); maxAngOut = T(360); return -T(1); }
            T cr = (ux * vy - uy * vx) / (nu * nv);
            T dt = (ux * vx + uy * vy) / (nu * nv);
            T ang = std::atan2(cr, dt) * radToDeg;
            if (ang <= T(0)) ang += T(360);
            mn = std::min(mn, ang);
            mx = std::max(mx, ang);
        }
        minAngOut = mn;
        maxAngOut = mx;
        return std::min(mn, T(180) - mx);
    };

    bool found = false;
    T bestScore = -T(1e9);
    for (const auto& Oc : cands) {
        gsPoint2D<T> q0[4] = {A, mAB, Oc, mCA};
        gsPoint2D<T> q1[4] = {B, mBC, Oc, mAB};
        gsPoint2D<T> q2[4] = {C, mCA, Oc, mBC};
        if (!isStrictlyConvexQuad(q0) || !isStrictlyConvexQuad(q1) || !isStrictlyConvexQuad(q2))
            continue;
        T mn0, mx0, mn1, mx1, mn2, mx2;
        T e0 = quadAngleMarginDeg(q0, mn0, mx0);
        T e1 = quadAngleMarginDeg(q1, mn1, mx1);
        T e2 = quadAngleMarginDeg(q2, mn2, mx2);
        T minMargin = std::min(e0, std::min(e1, e2));
        T maxA = std::max(mx0, std::max(mx1, mx2));
        T minA = std::min(mn0, std::min(mn1, mn2));
        T sc = minMargin + T(0.15) * minA - T(0.15) * maxA;
        if (!found || sc > bestScore) {
            bestScore = sc;
            outO = Oc;
            found = true;
        }
    }
    return found;
}

template <class T>
inline bool segProperIntersect(const gsPoint2D<T>& a, const gsPoint2D<T>& b,
                               const gsPoint2D<T>& c, const gsPoint2D<T>& d)
{
    T d1 = cross2(a, b, c), d2 = cross2(a, b, d);
    T d3 = cross2(c, d, a), d4 = cross2(c, d, b);
    const T eps = T(1e-9);
    return (((d1 > eps && d2 < -eps) || (d1 < -eps && d2 > eps)) &&
            ((d3 > eps && d4 < -eps) || (d3 < -eps && d4 > eps)));
}

template <class T>
inline bool pointInPolyStrict(const gsPoint2D<T>& p, const std::vector<gsPoint2D<T>>& poly, T tol = T(1e-7))
{
    const int n = static_cast<int>(poly.size());
    if (n < 3) return false;
    T xMin = poly[0].x, xMax = poly[0].x, yMin = poly[0].y, yMax = poly[0].y;
    for (int i = 1; i < n; ++i) {
        if (poly[i].x < xMin) xMin = poly[i].x;
        if (poly[i].x > xMax) xMax = poly[i].x;
        if (poly[i].y < yMin) yMin = poly[i].y;
        if (poly[i].y > yMax) yMax = poly[i].y;
    }
    if (p.x < xMin + tol || p.x > xMax - tol || p.y < yMin + tol || p.y > yMax - tol)
        return false;
    const T tol2 = tol * tol;
    bool inside = false;
    for (int i = 0, j = n - 1; i < n; j = i++) {
        const auto& a = poly[i];
        const auto& b = poly[j];
        if (!(p.x < std::min(a.x, b.x) - tol || p.x > std::max(a.x, b.x) + tol ||
              p.y < std::min(a.y, b.y) - tol || p.y > std::max(a.y, b.y) + tol)) {
            const T dx = b.x - a.x, dy = b.y - a.y;
            const T L2 = dx * dx + dy * dy;
            if (L2 > T(1e-20)) {
                const T t = std::max(T(0), std::min(T(1), ((p.x - a.x) * dx + (p.y - a.y) * dy) / L2));
                const T qx = a.x + t * dx - p.x;
                const T qy = a.y + t * dy - p.y;
                if (qx * qx + qy * qy <= tol2) return false;
            }
        }
        if (((a.y > p.y) != (b.y > p.y)) &&
            (p.x < (b.x - a.x) * (p.y - a.y) / (b.y - a.y + T(1e-30)) + a.x))
        {
            inside = !inside;
        }
    }
    return inside;
}

template <class T>
inline std::vector<gsPoint2D<T>> samplePatchBoundaryPoly(const gsGeometry<T>& patch, int nPerSide = 20)
{
    const int total = 4 * nPerSide;
    std::vector<gsPoint2D<T>> poly(total);
    gsMatrix<T> u(2, total), val;
    int col = 0;
    for (int i = 0; i < nPerSide; ++i) { u(0, col) = static_cast<T>(i) / nPerSide; u(1, col) = T(0); ++col; }
    for (int i = 0; i < nPerSide; ++i) { u(0, col) = T(1); u(1, col) = static_cast<T>(i) / nPerSide; ++col; }
    for (int i = 0; i < nPerSide; ++i) { u(0, col) = T(1) - static_cast<T>(i) / nPerSide; u(1, col) = T(1); ++col; }
    for (int i = 0; i < nPerSide; ++i) { u(0, col) = T(0); u(1, col) = T(1) - static_cast<T>(i) / nPerSide; ++col; }
    patch.eval_into(u, val);
    for (int i = 0; i < total; ++i) {
        poly[i] = gsPoint2D<T>(val(0, i), val(1, i));
    }
    return poly;
}

template <class T>
inline std::vector<gsPoint2D<T>> sampleCurveLoopPoly(const gsCurveLoop<T>& loop, int nPerCurve = 24)
{
    std::vector<gsPoint2D<T>> poly;
    poly.reserve(loop.size() * nPerCurve);
    gsMatrix<T> uMat(1, nPerCurve), valMat;
    for (int c = 0; c < loop.size(); ++c) {
        const auto& crv = loop.curve(c);
        gsMatrix<T> pr = crv.parameterRange();
        T u0 = pr(0, 0), u1 = pr(0, 1);
        for (int i = 0; i < nPerCurve; ++i) {
            uMat(0, i) = u0 + (u1 - u0) * (static_cast<T>(i) / static_cast<T>(nPerCurve));
        }
        crv.eval_into(uMat, valMat);
        for (int i = 0; i < nPerCurve; ++i) {
            poly.push_back(gsPoint2D<T>(valMat(0, i), valMat(1, i)));
        }
    }
    return poly;
}

template <class T>
inline gsPoint2D<T> polygonCentroid(const std::vector<gsPoint2D<T>>& poly)
{
    T a2 = 0, cx = 0, cy = 0;
    int n = static_cast<int>(poly.size());
    for (int i = 0; i < n; ++i) {
        const auto& p = poly[i];
        const auto& q = poly[(i + 1) % n];
        T cr = p.x * q.y - q.x * p.y;
        a2 += cr;
        cx += (p.x + q.x) * cr;
        cy += (p.y + q.y) * cr;
    }
    if (std::abs(a2) > T(1e-12))
        return gsPoint2D<T>(cx / (3 * a2), cy / (3 * a2));
    gsPoint2D<T> avg(0, 0);
    for (const auto& p : poly) { avg.x += p.x; avg.y += p.y; }
    if (n > 0) { avg.x /= n; avg.y /= n; }
    return avg;
}

template <class T>
inline bool isSegmentInsidePoly(const gsPoint2D<T>& a, const gsPoint2D<T>& b,
                                const std::vector<gsPoint2D<T>>& outerPoly)
{
    int m = static_cast<int>(outerPoly.size());
    for (int i = 0; i < m; ++i) {
        if (segProperIntersect(a, b, outerPoly[i], outerPoly[(i + 1) % m]))
            return false;
    }
    for (int k = 1; k <= 3; ++k) {
        T t = T(k) / T(4);
        gsPoint2D<T> mid((1 - t) * a.x + t * b.x, (1 - t) * a.y + t * b.y);
        if (!pointInPolyStrict(mid, outerPoly, T(1e-6)))
            return false;
    }
    return true;
}

template <class T>
struct Basis1DKey {
    short_t deg = 0;
    int modeSamples = 0; // >0: uniform samples, <0: knot-aware (-minAxisPts)
    std::vector<T> knots;

    bool operator<(const Basis1DKey& o) const {
        if (deg != o.deg) return deg < o.deg;
        if (modeSamples != o.modeSamples) return modeSamples < o.modeSamples;
        return knots < o.knots;
    }
};

template <class T>
struct Basis1DMatrices {
    int M = 0;
    int n = 0;
    int k = 0;
    bool isContiguous = false;
    std::vector<int> col0;
    std::vector<T> bBand;
    std::vector<T> dBand;
    gsMatrix<T> B, D, BT, DT;
};

template <class T>
inline bool hasInteriorKnots(const gsBSplineBasis<T>& b1d)
{
    const auto& kv = b1d.knots();
    const size_t sz = kv.size();
    if (sz <= 2) return false;
    const T first = kv[0], last = kv[sz - 1];
    for (size_t i = 1; i + 1 < sz; ++i)
        if (kv[i] > first && kv[i] < last) return true;
    return false;
}

template <class T>
inline std::shared_ptr<const Basis1DMatrices<T>> buildBasis1DMatrices(
    const gsBSplineBasis<T>& b1d, const std::vector<T>& ptsVec)
{
    auto res = std::make_shared<Basis1DMatrices<T>>();
    res->M = static_cast<int>(ptsVec.size());
    res->n = static_cast<int>(b1d.size());
    gsMatrix<T> pts(1, res->M);
    for (int i = 0; i < res->M; ++i) pts(0, i) = ptsVec[i];
    gsMatrix<T> val, der;
    gsMatrix<index_t> act;
    b1d.eval_into(pts, val);
    b1d.deriv_into(pts, der);
    b1d.active_into(pts, act);

    const int k = static_cast<int>(act.rows());
    res->k = k;
    bool contig = (k > 0 && k <= res->n);
    if (k > 0) {
        res->col0.resize(res->M);
        res->bBand.resize(static_cast<size_t>(res->M) * static_cast<size_t>(k));
        res->dBand.resize(static_cast<size_t>(res->M) * static_cast<size_t>(k));
        for (int q = 0; q < res->M; ++q) {
            const int c0 = static_cast<int>(act(0, q));
            res->col0[q] = c0;
            if (c0 < 0 || c0 + k > res->n) contig = false;
            const size_t base = static_cast<size_t>(q) * static_cast<size_t>(k);
            for (int r = 0; r < k; ++r) {
                const int idx = static_cast<int>(act(r, q));
                if (idx != c0 + r) contig = false;
                res->bBand[base + r] = val(r, q);
                res->dBand[base + r] = der(r, q);
            }
        }
    }
    res->isContiguous = contig;
    res->B.setZero(res->M, res->n);
    res->D.setZero(res->M, res->n);
    for (int q = 0; q < res->M; ++q) {
        for (int r = 0; r < k; ++r) {
            const int idx = static_cast<int>(act(r, q));
            res->B(q, idx) = val(r, q);
            res->D(q, idx) = der(r, q);
        }
    }
    res->BT = res->B.transpose();
    res->DT = res->D.transpose();
    return res;
}

template <class T>
inline std::shared_ptr<const Basis1DMatrices<T>> getCachedBasis1DUniform(
    const gsBSplineBasis<T>& b1d, int nSamples)
{
    static thread_local Basis1DKey<T> key;
    key.deg = b1d.degree();
    key.modeSamples = nSamples;
    const auto& kv = b1d.knots();
    key.knots.assign(kv.begin(), kv.end());

    static thread_local std::map<Basis1DKey<T>, std::shared_ptr<const Basis1DMatrices<T>>> cache;
    auto it = cache.find(key);
    if (it != cache.end()) return it->second;

    const T a = *kv.domainBegin();
    const T b = *kv.domainEnd();
    const T h = T(1) / static_cast<T>(nSamples - 1);
    std::vector<T> pts(nSamples);
    for (int i = 0; i < nSamples; ++i)
        pts[i] = a + (static_cast<T>(i) * h) * (b - a);

    auto mats = buildBasis1DMatrices(b1d, pts);
    if (cache.size() >= 512) cache.clear();
    cache.emplace(key, mats);
    return mats;
}

template <class T>
inline std::shared_ptr<const Basis1DMatrices<T>> getCachedBasis1DKnotAware(
    const gsBSplineBasis<T>& b1d, int minAxisPts)
{
    static thread_local Basis1DKey<T> key;
    key.deg = b1d.degree();
    key.modeSamples = -minAxisPts;
    const auto& kv = b1d.knots();
    key.knots.assign(kv.begin(), kv.end());

    static thread_local std::map<Basis1DKey<T>, std::shared_ptr<const Basis1DMatrices<T>>> cache;
    auto it = cache.find(key);
    if (it != cache.end()) return it->second;

    std::vector<T> uniq = kv.unique();
    std::vector<T> dedup;
    if (uniq.size() >= 2) {
        const T a = uniq.front(), b = uniq.back();
        std::vector<T> pts;
        pts.reserve(uniq.size() * 4 + static_cast<size_t>(minAxisPts));
        for (size_t i = 0; i + 1 < uniq.size(); ++i) {
            T u0 = uniq[i], du = uniq[i + 1] - uniq[i];
            pts.push_back(u0);
            pts.push_back(u0 + T(0.05) * du);
            pts.push_back(u0 + T(0.50) * du);
            pts.push_back(u0 + T(0.95) * du);
        }
        pts.push_back(b);
        for (int k = 0; k < minAxisPts; ++k)
            pts.push_back(a + (b - a) * static_cast<T>(k) / static_cast<T>(minAxisPts - 1));
        std::sort(pts.begin(), pts.end());
        dedup.reserve(pts.size());
        const T tol = std::max(T(1e-11), T(1e-9) * (b - a));
        for (T x : pts) {
            if (dedup.empty() || x - dedup.back() > tol)
                dedup.push_back(x);
        }
        if (dedup.size() > 161) {
            std::vector<T> sub;
            sub.reserve(161);
            for (int k = 0; k < 161; ++k)
                sub.push_back(dedup[static_cast<size_t>(k) * (dedup.size() - 1) / 160]);
            dedup.swap(sub);
        }
    }
    if (dedup.size() < 2) return nullptr;

    auto mats = buildBasis1DMatrices(b1d, dedup);
    if (cache.size() >= 512) cache.clear();
    cache.emplace(key, mats);
    return mats;
}

template <class T>
struct TensorGridEval1D
{
    int M = 0, Mu = 0, Mv = 0, nu = 0, nv = 0;
    std::shared_ptr<const Basis1DMatrices<T>> axU, axV;
    T hSq = T(1);
    mutable gsMatrix<T> BuCx, DuCx, BuCy, DuCy, dCx, dCy;
    mutable gsMatrix<T> tmpU, tmpV, Xu, Yu, Xv, Yv, Gxu, Gyu, Gxv, Gyv;

    // Initialize separable evaluation matrices on a knot-aware tensor grid (cached per 1D basis).
    bool initKnotAware(const gsTensorBSpline<2, T>& tp, int minAxisPts = 21)
    {
        const auto& b0 = tp.basis().component(0);
        const auto& b1 = tp.basis().component(1);
        nu = b0.size();
        nv = b1.size();
        if (nu <= 0 || nv <= 0) return false;
        axU = getCachedBasis1DKnotAware(b0, minAxisPts);
        axV = getCachedBasis1DKnotAware(b1, minAxisPts);
        if (!axU || !axV || axU->M < 2 || axV->M < 2) return false;
        Mu = axU->M;
        Mv = axV->M;
        M = std::max(Mu, Mv);
        hSq = T(1) / (static_cast<T>(Mu - 1) * static_cast<T>(Mv - 1));
        return true;
    }

    static T evalMinDetKnotAware(const gsTensorBSpline<2, T>& tp, int minAxisPts = 21)
    {
        static thread_local TensorGridEval1D<T> tgKA;
        static thread_local gsMatrix<T> CxKA, CyKA;
        if (!tgKA.initKnotAware(tp, minAxisPts)) return T(0);
        tgKA.coefsToMatrices(tp.coefs(), CxKA, CyKA);
        T mn = 0, mx = 0;
        tgKA.evalMinMaxDetOnly(CxKA, CyKA, mn, mx);
        return mn;
    }

    bool init(const gsTensorBSpline<2, T>& tp, int nSamples)
    {
        if (nSamples < 2) return false;
        const auto& b0 = tp.basis().component(0);
        const auto& b1 = tp.basis().component(1);
        nu = b0.size();
        nv = b1.size();
        if (nu <= 0 || nv <= 0) return false;
        axU = getCachedBasis1DUniform(b0, nSamples);
        axV = getCachedBasis1DUniform(b1, nSamples);
        if (!axU || !axV) return false;
        M = Mu = Mv = nSamples;
        const T h = T(1) / static_cast<T>(M - 1);
        hSq = h * h;
        return true;
    }

    void coefsToMatrices(const gsMatrix<T>& coefs, gsMatrix<T>& Cx, gsMatrix<T>& Cy) const
    {
        Cx.resize(nu, nv);
        Cy.resize(nu, nv);
        const int total = nu * nv;
        if (coefs.rows() == total && coefs.cols() >= 2) {
            std::memcpy(Cx.data(), coefs.data(), static_cast<size_t>(total) * sizeof(T));
            std::memcpy(Cy.data(), coefs.data() + total, static_cast<size_t>(total) * sizeof(T));
            return;
        }
        for (int j = 0; j < nv; ++j) {
            const int base = j * nu;
            for (int i = 0; i < nu; ++i) {
                Cx(i, j) = coefs(base + i, 0);
                Cy(i, j) = coefs(base + i, 1);
            }
        }
    }

    void computeUStage(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy) const
    {
        BuCx.resize(Mu, nv);
        DuCx.resize(Mu, nv);
        BuCy.resize(Mu, nv);
        DuCy.resize(Mu, nv);
        const int ku = axU->k;
        const int* uCol0 = axU->col0.data();
        const T* uB = axU->bBand.data();
        const T* uD = axU->dBand.data();

        for (int j = 0; j < nv; ++j) {
            const T* cx = Cx.data() + j * nu;
            const T* cy = Cy.data() + j * nu;
            T* bx = BuCx.data() + j * Mu;
            T* dx = DuCx.data() + j * Mu;
            T* by = BuCy.data() + j * Mu;
            T* dy = DuCy.data() + j * Mu;
            if (ku == 4) {
                for (int a = 0; a < Mu; ++a) {
                    const int i0 = uCol0[a];
                    const int o = a * 4;
                    const T b0 = uB[o], b1 = uB[o + 1], b2 = uB[o + 2], b3 = uB[o + 3];
                    const T d0 = uD[o], d1 = uD[o + 1], d2 = uD[o + 2], d3 = uD[o + 3];
                    const T x0 = cx[i0], x1 = cx[i0 + 1], x2 = cx[i0 + 2], x3 = cx[i0 + 3];
                    const T y0 = cy[i0], y1 = cy[i0 + 1], y2 = cy[i0 + 2], y3 = cy[i0 + 3];
                    bx[a] = b0 * x0 + b1 * x1 + b2 * x2 + b3 * x3;
                    dx[a] = d0 * x0 + d1 * x1 + d2 * x2 + d3 * x3;
                    by[a] = b0 * y0 + b1 * y1 + b2 * y2 + b3 * y3;
                    dy[a] = d0 * y0 + d1 * y1 + d2 * y2 + d3 * y3;
                }
            } else {
                for (int a = 0; a < Mu; ++a) {
                    const int i0 = uCol0[a];
                    const int o = a * ku;
                    T sbx = T(0), sdx = T(0), sby = T(0), sdy = T(0);
                    for (int r = 0; r < ku; ++r) {
                        const T br = uB[o + r], dr = uD[o + r];
                        const T xr = cx[i0 + r], yr = cy[i0 + r];
                        sbx += br * xr; sdx += dr * xr;
                        sby += br * yr; sdy += dr * yr;
                    }
                    bx[a] = sbx; dx[a] = sdx; by[a] = sby; dy[a] = sdy;
                }
            }
        }
    }

    void evalDenseDerivs(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy) const
    {
        tmpU.noalias() = axU->D * Cx;
        Xu.noalias()   = tmpU * axV->BT;
        tmpU.noalias() = axU->D * Cy;
        Yu.noalias()   = tmpU * axV->BT;
        tmpV.noalias() = axU->B * Cx;
        Xv.noalias()   = tmpV * axV->DT;
        tmpV.noalias() = axU->B * Cy;
        Yv.noalias()   = tmpV * axV->DT;
    }

    void evalMinMaxDetOnly(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy,
                           T& minDet, T& maxDet) const
    {
        minDet = std::numeric_limits<T>::max();
        maxDet = -std::numeric_limits<T>::max();
        if (axU->isContiguous && axV->isContiguous) {
            computeUStage(Cx, Cy);
            const int kv = axV->k;
            const int* vCol0 = axV->col0.data();
            const T* vB = axV->bBand.data();
            const T* vD = axV->dBand.data();
            for (int b = 0; b < Mv; ++b) {
                const int j0 = vCol0[b];
                const int ov = b * kv;
                if (kv == 4) {
                    const T vb0 = vB[ov], vb1 = vB[ov + 1], vb2 = vB[ov + 2], vb3 = vB[ov + 3];
                    const T vd0 = vD[ov], vd1 = vD[ov + 1], vd2 = vD[ov + 2], vd3 = vD[ov + 3];
                    const T* dx0 = DuCx.data() + j0 * Mu;
                    const T* dx1 = dx0 + Mu; const T* dx2 = dx1 + Mu; const T* dx3 = dx2 + Mu;
                    const T* bx0 = BuCx.data() + j0 * Mu;
                    const T* bx1 = bx0 + Mu; const T* bx2 = bx1 + Mu; const T* bx3 = bx2 + Mu;
                    const T* dy0 = DuCy.data() + j0 * Mu;
                    const T* dy1 = dy0 + Mu; const T* dy2 = dy1 + Mu; const T* dy3 = dy2 + Mu;
                    const T* by0 = BuCy.data() + j0 * Mu;
                    const T* by1 = by0 + Mu; const T* by2 = by1 + Mu; const T* by3 = by2 + Mu;
                    for (int a = 0; a < Mu; ++a) {
                        const T xu = dx0[a] * vb0 + dx1[a] * vb1 + dx2[a] * vb2 + dx3[a] * vb3;
                        const T yu = dy0[a] * vb0 + dy1[a] * vb1 + dy2[a] * vb2 + dy3[a] * vb3;
                        const T xv = bx0[a] * vd0 + bx1[a] * vd1 + bx2[a] * vd2 + bx3[a] * vd3;
                        const T yv = by0[a] * vd0 + by1[a] * vd1 + by2[a] * vd2 + by3[a] * vd3;
                        const T d = xu * yv - yu * xv;
                        if (d < minDet) minDet = d;
                        if (d > maxDet) maxDet = d;
                    }
                } else {
                    const T* dxBase = DuCx.data() + j0 * Mu;
                    const T* bxBase = BuCx.data() + j0 * Mu;
                    const T* dyBase = DuCy.data() + j0 * Mu;
                    const T* byBase = BuCy.data() + j0 * Mu;
                    for (int a = 0; a < Mu; ++a) {
                        T xu = T(0), yu = T(0), xv = T(0), yv = T(0);
                        for (int r = 0; r < kv; ++r) {
                            const int off = r * Mu + a;
                            const T vb = vB[ov + r], vd = vD[ov + r];
                            xu += dxBase[off] * vb;
                            yu += dyBase[off] * vb;
                            xv += bxBase[off] * vd;
                            yv += byBase[off] * vd;
                        }
                        const T d = xu * yv - yu * xv;
                        if (d < minDet) minDet = d;
                        if (d > maxDet) maxDet = d;
                    }
                }
            }
            return;
        }
        evalDenseDerivs(Cx, Cy);
        for (int b = 0; b < Mv; ++b) {
            for (int a = 0; a < Mu; ++a) {
                const T d = Xu(a, b) * Yv(a, b) - Yu(a, b) * Xv(a, b);
                if (d < minDet) minDet = d;
                if (d > maxDet) maxDet = d;
            }
        }
    }

    T evalMinDetOnly(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy) const
    {
        T mn = 0, mx = 0;
        evalMinMaxDetOnly(Cx, Cy, mn, mx);
        return mn;
    }

    void evalWinslow(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy,
                     T& minDet, T& maxDet, T& minAbsDet, T& energy) const
    {
        minDet = std::numeric_limits<T>::max();
        maxDet = -std::numeric_limits<T>::max();
        minAbsDet = std::numeric_limits<T>::max();
        energy = T(0);

        auto accumPoint = [&](T jxi_x, T jxi_y, T jeta_x, T jeta_y) {
            T normSq_xi = jxi_x * jxi_x + jxi_y * jxi_y;
            T normSq_eta = jeta_x * jeta_x + jeta_y * jeta_y;
            T detJ = jxi_x * jeta_y - jxi_y * jeta_x;
            if (detJ < minDet) minDet = detJ;
            if (detJ > maxDet) maxDet = detJ;
            T absDet = std::abs(detJ);
            if (absDet < minAbsDet) minAbsDet = absDet;
            if (absDet > T(1e-12)) {
                T win = (normSq_xi + normSq_eta) / absDet;
                T orth = (absDet / (std::sqrt(normSq_xi * normSq_eta) + T(1e-14))) - T(1);
                energy += (win + orth * orth) * hSq;
            } else {
                energy += T(1e6);
            }
        };

        if (axU->isContiguous && axV->isContiguous) {
            computeUStage(Cx, Cy);
            const int kv = axV->k;
            const int* vCol0 = axV->col0.data();
            const T* vB = axV->bBand.data();
            const T* vD = axV->dBand.data();
            for (int b = 0; b < Mv; ++b) {
                const int j0 = vCol0[b];
                const int ov = b * kv;
                if (kv == 4) {
                    const T vb0 = vB[ov], vb1 = vB[ov + 1], vb2 = vB[ov + 2], vb3 = vB[ov + 3];
                    const T vd0 = vD[ov], vd1 = vD[ov + 1], vd2 = vD[ov + 2], vd3 = vD[ov + 3];
                    const T* dx0 = DuCx.data() + j0 * Mu;
                    const T* dx1 = dx0 + Mu; const T* dx2 = dx1 + Mu; const T* dx3 = dx2 + Mu;
                    const T* bx0 = BuCx.data() + j0 * Mu;
                    const T* bx1 = bx0 + Mu; const T* bx2 = bx1 + Mu; const T* bx3 = bx2 + Mu;
                    const T* dy0 = DuCy.data() + j0 * Mu;
                    const T* dy1 = dy0 + Mu; const T* dy2 = dy1 + Mu; const T* dy3 = dy2 + Mu;
                    const T* by0 = BuCy.data() + j0 * Mu;
                    const T* by1 = by0 + Mu; const T* by2 = by1 + Mu; const T* by3 = by2 + Mu;
                    for (int a = 0; a < Mu; ++a) {
                        accumPoint(
                            dx0[a] * vb0 + dx1[a] * vb1 + dx2[a] * vb2 + dx3[a] * vb3,
                            dy0[a] * vb0 + dy1[a] * vb1 + dy2[a] * vb2 + dy3[a] * vb3,
                            bx0[a] * vd0 + bx1[a] * vd1 + bx2[a] * vd2 + bx3[a] * vd3,
                            by0[a] * vd0 + by1[a] * vd1 + by2[a] * vd2 + by3[a] * vd3);
                    }
                } else {
                    const T* dxBase = DuCx.data() + j0 * Mu;
                    const T* bxBase = BuCx.data() + j0 * Mu;
                    const T* dyBase = DuCy.data() + j0 * Mu;
                    const T* byBase = BuCy.data() + j0 * Mu;
                    for (int a = 0; a < Mu; ++a) {
                        T xu = T(0), yu = T(0), xv = T(0), yv = T(0);
                        for (int r = 0; r < kv; ++r) {
                            const int off = r * Mu + a;
                            const T vb = vB[ov + r], vd = vD[ov + r];
                            xu += dxBase[off] * vb;
                            yu += dyBase[off] * vb;
                            xv += bxBase[off] * vd;
                            yv += byBase[off] * vd;
                        }
                        accumPoint(xu, yu, xv, yv);
                    }
                }
            }
            return;
        }
        evalDenseDerivs(Cx, Cy);
        for (int b = 0; b < Mv; ++b)
            for (int a = 0; a < Mu; ++a)
                accumPoint(Xu(a, b), Yu(a, b), Xv(a, b), Yv(a, b));
    }

    void evalRegularizedWinslowAndGradImpl(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy,
                                           T eps, T& objOut, T& minDetOut, T& maxDetOut,
                                           gsMatrix<T>& gradCoefs,
                                           T areaRef, T areaWeight, T orthoWeight,
                                           bool interiorOnly) const
    {
        const T fourEpsSq = T(4) * eps * eps;
        const T w = hSq;
        const bool useArea = (!interiorOnly && areaWeight > T(0) && areaRef > T(1e-12));
        const bool useOrtho = (!interiorOnly && orthoWeight > T(0));
        const T wCornerOrtho = orthoWeight * T(0.5);
        const T wEdgeOrtho   = orthoWeight / std::max(T(4), static_cast<T>(2 * (Mu + Mv)));

        minDetOut = std::numeric_limits<T>::max();
        maxDetOut = -std::numeric_limits<T>::max();
        objOut = T(0);

        auto evalGradPoint = [&](T xu, T yu, T xv, T yv, bool isEdge, bool isCorner,
                                 T& gxu, T& gyu, T& gxv, T& gyv) {
            const T d = xu * yv - yu * xv;
            if (d < minDetOut) minDetOut = d;
            if (d > maxDetOut) maxDetOut = d;

            const T g11 = xu * xu + yu * yu;
            const T g22 = xv * xv + yv * yv;
            const T sq = std::sqrt(d * d + fourEpsSq);
            const T sqSafe = std::max(sq, T(1e-18));
            const T chi = T(0.5) * (d + sq);
            const T chiSafe = std::max(chi, T(1e-18));
            T f = (g11 + g22) / chiSafe;
            T df_dd = -f / sqSafe;
            if (useArea) {
                const T rA = chiSafe / areaRef;
                const T invRA = areaRef / chiSafe;
                f += areaWeight * (rA + invRA - T(2));
                df_dd += areaWeight * (rA - invRA) / sqSafe;
            }
            objOut += f * w;

            const T twoOverChi = (T(2) * w) / chiSafe;
            const T w_dfd = w * df_dd;
            gxu = twoOverChi * xu + w_dfd * yv;
            gyu = twoOverChi * yu - w_dfd * xv;
            gxv = twoOverChi * xv - w_dfd * yu;
            gyv = twoOverChi * yv + w_dfd * xu;

            if (useOrtho && isEdge) {
                const T wLoc = isCorner ? wCornerOrtho : wEdgeOrtho;
                const T g12 = xu * xv + yu * yv;
                const T denom = g11 * g22 + T(1e-18);
                const T invD = T(1) / denom;
                const T cosSq = g12 * g12 * invD;
                objOut += wLoc * cosSq;
                const T dQ_dg12 = T(2) * wLoc * g12 * invD;
                const T dQ_dg11 = -wLoc * cosSq * g22 * invD;
                const T dQ_dg22 = -wLoc * cosSq * g11 * invD;
                gxu += dQ_dg12 * xv + T(2) * dQ_dg11 * xu;
                gyu += dQ_dg12 * yv + T(2) * dQ_dg11 * yu;
                gxv += dQ_dg12 * xu + T(2) * dQ_dg22 * xv;
                gyv += dQ_dg12 * yu + T(2) * dQ_dg22 * yv;
            }
        };

        evalDenseDerivs(Cx, Cy);
        Gxu.resize(Mu, Mv); Gyu.resize(Mu, Mv); Gxv.resize(Mu, Mv); Gyv.resize(Mu, Mv);
        for (int b = 0; b < Mv; ++b) {
            const bool bEdge = (b == 0 || b == Mv - 1);
            for (int a = 0; a < Mu; ++a) {
                const bool aEdge = (a == 0 || a == Mu - 1);
                T gxu = 0, gyu = 0, gxv = 0, gyv = 0;
                evalGradPoint(Xu(a, b), Yu(a, b), Xv(a, b), Yv(a, b),
                              aEdge || bEdge, aEdge && bEdge, gxu, gyu, gxv, gyv);
                Gxu(a, b) = gxu; Gyu(a, b) = gyu; Gxv(a, b) = gxv; Gyv(a, b) = gyv;
            }
        }
        tmpU.noalias() = axU->DT * Gxu;
        dCx.noalias()  = tmpU * axV->B;
        tmpV.noalias() = axU->BT * Gxv;
        dCx.noalias() += tmpV * axV->D;

        tmpU.noalias() = axU->DT * Gyu;
        dCy.noalias()  = tmpU * axV->B;
        tmpV.noalias() = axU->BT * Gyv;
        dCy.noalias() += tmpV * axV->D;

        if (interiorOnly) {
            gradCoefs.setZero(nu * nv, 2);
            for (int j = 1; j < nv - 1; ++j) {
                const int base = j * nu;
                for (int i = 1; i < nu - 1; ++i) {
                    gradCoefs(base + i, 0) = dCx(i, j);
                    gradCoefs(base + i, 1) = dCy(i, j);
                }
            }
        } else {
            gradCoefs.resize(nu * nv, 2);
            const int total = nu * nv;
            std::memcpy(gradCoefs.data(), dCx.data(), static_cast<size_t>(total) * sizeof(T));
            std::memcpy(gradCoefs.data() + total, dCy.data(), static_cast<size_t>(total) * sizeof(T));
        }
    }

    // Evaluates Escobar/Garanzha-Kaporin regularized Winslow objective and its exact
    // interior control-point gradient wrt coefs (zero on boundary CPs).
    void evalRegularizedWinslowAndGrad(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy,
                                       T eps, T& objOut, T& minDetOut, T& maxDetOut,
                                       gsMatrix<T>& gradCoefs) const
    {
        evalRegularizedWinslowAndGradImpl(Cx, Cy, eps, objOut, minDetOut, maxDetOut,
                                          gradCoefs, T(0), T(0), T(0), true);
    }

    // Objective-only variant of evalRegularizedWinslowAndGradAll for Armijo line search (skips gradient scatter).
    void evalRegularizedWinslowObjOnly(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy,
                                       T eps, T& objOut, T& minDetOut, T& maxDetOut,
                                       T areaRef = T(0), T areaWeight = T(0),
                                       T orthoWeight = T(0)) const
    {
        const T fourEpsSq = T(4) * eps * eps;
        const T w = hSq;
        const bool useArea = (areaWeight > T(0) && areaRef > T(1e-12));
        const bool useOrtho = (orthoWeight > T(0));
        const T wCornerOrtho = orthoWeight * T(0.5);
        const T wEdgeOrtho   = orthoWeight / std::max(T(4), static_cast<T>(2 * (Mu + Mv)));

        minDetOut = std::numeric_limits<T>::max();
        maxDetOut = -std::numeric_limits<T>::max();
        objOut = T(0);

        auto accumObj = [&](T xu, T yu, T xv, T yv, bool isEdge, bool isCorner) {
            const T d = xu * yv - yu * xv;
            if (d < minDetOut) minDetOut = d;
            if (d > maxDetOut) maxDetOut = d;

            const T g11 = xu * xu + yu * yu;
            const T g22 = xv * xv + yv * yv;
            const T sq = std::sqrt(d * d + fourEpsSq);
            const T chi = T(0.5) * (d + sq);
            const T chiSafe = std::max(chi, T(1e-18));
            T f = (g11 + g22) / chiSafe;
            if (useArea) {
                const T rA = chiSafe / areaRef;
                const T invRA = areaRef / chiSafe;
                f += areaWeight * (rA + invRA - T(2));
            }
            objOut += f * w;

            if (useOrtho && isEdge) {
                const T wLoc = isCorner ? wCornerOrtho : wEdgeOrtho;
                const T g12 = xu * xv + yu * yv;
                const T invD = T(1) / (g11 * g22 + T(1e-18));
                objOut += wLoc * (g12 * g12 * invD);
            }
        };

        if (axU->isContiguous && axV->isContiguous) {
            computeUStage(Cx, Cy);
            const int kv = axV->k;
            const int* vCol0 = axV->col0.data();
            const T* vB = axV->bBand.data();
            const T* vD = axV->dBand.data();
            for (int b = 0; b < Mv; ++b) {
                const bool bEdge = (b == 0 || b == Mv - 1);
                const int j0 = vCol0[b];
                const int ov = b * kv;
                if (kv == 4) {
                    const T vb0 = vB[ov], vb1 = vB[ov + 1], vb2 = vB[ov + 2], vb3 = vB[ov + 3];
                    const T vd0 = vD[ov], vd1 = vD[ov + 1], vd2 = vD[ov + 2], vd3 = vD[ov + 3];
                    const T* dx0 = DuCx.data() + j0 * Mu;
                    const T* dx1 = dx0 + Mu; const T* dx2 = dx1 + Mu; const T* dx3 = dx2 + Mu;
                    const T* bx0 = BuCx.data() + j0 * Mu;
                    const T* bx1 = bx0 + Mu; const T* bx2 = bx1 + Mu; const T* bx3 = bx2 + Mu;
                    const T* dy0 = DuCy.data() + j0 * Mu;
                    const T* dy1 = dy0 + Mu; const T* dy2 = dy1 + Mu; const T* dy3 = dy2 + Mu;
                    const T* by0 = BuCy.data() + j0 * Mu;
                    const T* by1 = by0 + Mu; const T* by2 = by1 + Mu; const T* by3 = by2 + Mu;
                    for (int a = 0; a < Mu; ++a) {
                        const bool aEdge = (a == 0 || a == Mu - 1);
                        accumObj(
                            dx0[a] * vb0 + dx1[a] * vb1 + dx2[a] * vb2 + dx3[a] * vb3,
                            dy0[a] * vb0 + dy1[a] * vb1 + dy2[a] * vb2 + dy3[a] * vb3,
                            bx0[a] * vd0 + bx1[a] * vd1 + bx2[a] * vd2 + bx3[a] * vd3,
                            by0[a] * vd0 + by1[a] * vd1 + by2[a] * vd2 + by3[a] * vd3,
                            aEdge || bEdge, aEdge && bEdge);
                    }
                } else {
                    const T* dxBase = DuCx.data() + j0 * Mu;
                    const T* bxBase = BuCx.data() + j0 * Mu;
                    const T* dyBase = DuCy.data() + j0 * Mu;
                    const T* byBase = BuCy.data() + j0 * Mu;
                    for (int a = 0; a < Mu; ++a) {
                        const bool aEdge = (a == 0 || a == Mu - 1);
                        T xu = T(0), yu = T(0), xv = T(0), yv = T(0);
                        for (int r = 0; r < kv; ++r) {
                            const int off = r * Mu + a;
                            const T vb = vB[ov + r], vd = vD[ov + r];
                            xu += dxBase[off] * vb;
                            yu += dyBase[off] * vb;
                            xv += bxBase[off] * vd;
                            yv += byBase[off] * vd;
                        }
                        accumObj(xu, yu, xv, yv, aEdge || bEdge, aEdge && bEdge);
                    }
                }
            }
            return;
        }
        evalDenseDerivs(Cx, Cy);
        for (int b = 0; b < Mv; ++b) {
            const bool bEdge = (b == 0 || b == Mv - 1);
            for (int a = 0; a < Mu; ++a) {
                const bool aEdge = (a == 0 || a == Mu - 1);
                accumObj(Xu(a, b), Yu(a, b), Xv(a, b), Yv(a, b), aEdge || bEdge, aEdge && bEdge);
            }
        }
    }

    // Same regularized Winslow objective, returning exact analytic gradient wrt ALL control points
    // (including boundary/interface sides and corners) for coupled multi-patch interface optimization.
    void evalRegularizedWinslowAndGradAll(const gsMatrix<T>& Cx, const gsMatrix<T>& Cy,
                                          T eps, T& objOut, T& minDetOut, T& maxDetOut,
                                          gsMatrix<T>& gradCoefs,
                                          T areaRef = T(0), T areaWeight = T(0),
                                          T orthoWeight = T(0)) const
    {
        evalRegularizedWinslowAndGradImpl(Cx, Cy, eps, objOut, minDetOut, maxDetOut,
                                          gradCoefs, areaRef, areaWeight, orthoWeight, false);
    }
};

// Solve Greville-weighted 5-point discrete Laplace equation for strictly interior CPs (45 SOR sweeps).
template <class T>
inline void computeHarmonicInteriorCoefs(const gsTensorBSpline<2, T>& tp, gsMatrix<T>& outCoefs)
{
    const int nu = tp.basis().component(0).size();
    const int nv = tp.basis().component(1).size();
    outCoefs = tp.coefs();
    if (nu <= 2 || nv <= 2) return;

    const gsMatrix<T> gr_u = tp.basis().component(0).knots().greville();
    const gsMatrix<T> gr_v = tp.basis().component(1).knots().greville();
    std::vector<T> wL(nu, T(1)), wR(nu, T(1)), wD(nv, T(1)), wU(nv, T(1));
    for (int i = 1; i < nu - 1; ++i) {
        T hL = std::max(T(1e-9), gr_u(0, i) - gr_u(0, i - 1));
        T hR = std::max(T(1e-9), gr_u(0, i + 1) - gr_u(0, i));
        T sum = hL + hR;
        wL[i] = T(2) / (hL * sum);
        wR[i] = T(2) / (hR * sum);
    }
    for (int j = 1; j < nv - 1; ++j) {
        T hD = std::max(T(1e-9), gr_v(0, j) - gr_v(0, j - 1));
        T hU = std::max(T(1e-9), gr_v(0, j + 1) - gr_v(0, j));
        T sum = hD + hU;
        wD[j] = T(2) / (hD * sum);
        wU[j] = T(2) / (hU * sum);
    }

    const T omega = T(1.65);
    const T oneMinusW = T(1) - omega;
    for (int sweep = 0; sweep < 45; ++sweep) {
        for (int j = 1; j < nv - 1; ++j) {
            const T wd = wD[j], wu = wU[j];
            for (int i = 1; i < nu - 1; ++i) {
                const T wl = wL[i], wr = wR[i];
                const T denom = wl + wr + wd + wu;
                const int idx = i + j * nu;
                const T gsX = (wl * outCoefs(idx - 1, 0) + wr * outCoefs(idx + 1, 0) +
                               wd * outCoefs(idx - nu, 0) + wu * outCoefs(idx + nu, 0)) / denom;
                const T gsY = (wl * outCoefs(idx - 1, 1) + wr * outCoefs(idx + 1, 1) +
                               wd * outCoefs(idx - nu, 1) + wu * outCoefs(idx + nu, 1)) / denom;
                outCoefs(idx, 0) = oneMinusW * outCoefs(idx, 0) + omega * gsX;
                outCoefs(idx, 1) = oneMinusW * outCoefs(idx, 1) + omega * gsY;
            }
        }
    }
}

// Forward declaration
template <class T>
inline void evalPatchJacobianAndWinslow(const gsGeometry<T>& patch, int nSamples,
                                        T& minDet, T& maxDet, T& minAbsDet, T& energy);

// Dense Jacobian check using zero-sqrt evalMinDetOnly and cached 1D bases.
// Always evaluates max(minSamples, min(129, 2*maxN+1)), 49x49 (exact 24x24 midpoints),
// and knot-aware 21x21 when interior knots exist.
template <class T>
inline T evalPatchMinDetDense(const gsGeometry<T>& patch, int minSamples = 49)
{
    const auto* tb = dynamic_cast<const gsTensorBSpline<2, T>*>(&patch);
    auto evalMinSingle = [&](int M) -> T {
        if (tb) {
            static thread_local TensorGridEval1D<T> tgDense;
            static thread_local gsMatrix<T> CxDense, CyDense;
            if (tgDense.init(*tb, M)) {
                tgDense.coefsToMatrices(tb->coefs(), CxDense, CyDense);
                return tgDense.evalMinDetOnly(CxDense, CyDense);
            }
        }
        T mn = 0, mx = 0, ma = 0, en = 0;
        evalPatchJacobianAndWinslow(patch, M, mn, mx, ma, en);
        return mn;
    };

    int M = minSamples;
    if (tb) {
        int maxN = std::max(tb->basis().component(0).size(), tb->basis().component(1).size());
        int reqM = 2 * maxN + 1;
        if (reqM > M) M = std::min(129, reqM);
        if ((M % 2) == 0) ++M;
    }
    if (M == 25) M = 49; // 25x25 (k/24) is an exact subset of 49x49 (2k/48)
    T mn = evalMinSingle(M);
    if (M != 49)
        mn = std::min(mn, evalMinSingle(49));
    if (tb && (hasInteriorKnots(tb->basis().component(0)) ||
               hasInteriorKnots(tb->basis().component(1)))) {
        mn = std::min(mn, TensorGridEval1D<T>::evalMinDetKnotAware(*tb, 21));
    }
    return mn;
}

// Fast standalone harmonic + analytic Barzilai-Borwein Winslow repair for a folded gsTensorBSpline<2, T> patch.
template <class T>
inline bool quickHarmonicPatchRepair(gsTensorBSpline<2, T>& tp, T minDetTol = T(1e-8))
{
    const int nu = tp.basis().component(0).size();
    const int nv = tp.basis().component(1).size();
    if (nu <= 2 || nv <= 2) return false;

    TensorGridEval1D<T> tg;
    if (!tg.initKnotAware(tp, 33)) return false;

    gsMatrix<T> origCoefs = tp.coefs(), Cx, Cy;
    TensorGridEval1D<T> tg21;
    bool tg21Ready = false;
    auto evalMinDet21 = [&]() -> T {
        if (!tg21Ready) tg21Ready = tg21.init(tp, 21);
        if (tg21Ready) {
            tg21.coefsToMatrices(tp.coefs(), Cx, Cy);
            return tg21.evalMinDetOnly(Cx, Cy);
        }
        T mn = 0, mx = 0, ma = 0, en = 0;
        evalPatchJacobianAndWinslow(tp, 21, mn, mx, ma, en);
        return mn;
    };
    tg.coefsToMatrices(origCoefs, Cx, Cy);
    T md0 = 0, mx0 = 0;
    tg.evalMinMaxDetOnly(Cx, Cy, md0, mx0);
    if (md0 > minDetTol || mx0 < -minDetTol) return true;

    gsMatrix<T> harmCoefs;
    computeHarmonicInteriorCoefs(tp, harmCoefs);

    gsMatrix<T> bestCoefs = origCoefs;
    T bestMin = md0;
    for (T alpha : {T(0.5), T(0.8), T(1.0)}) {
        gsMatrix<T> cand = (T(1) - alpha) * origCoefs + alpha * harmCoefs;
        tg.coefsToMatrices(cand, Cx, Cy);
        T md = 0, mx = 0;
        tg.evalMinMaxDetOnly(Cx, Cy, md, mx);
        if (md > bestMin) {
            bestMin = md;
            bestCoefs = std::move(cand);
            if (md > minDetTol) {
                tp.setCoefs(bestCoefs);
                if (evalMinDet21() > minDetTol && TensorGridEval1D<T>::evalMinDetKnotAware(tp, 21) > minDetTol)
                    return true;
            }
        }
    }

    // 20-step analytic Barzilai-Borwein regularized-Winslow untangling from bestCoefs
    const T tikW = (std::max(nu, nv) > 20) ? T(1e-5) : T(0);
    auto evalObjOnly = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& mdOut, T& mxOut) -> void {
        tg.coefsToMatrices(x, Cx, Cy);
        tg.evalRegularizedWinslowObjOnly(Cx, Cy, epsVal, objOut, mdOut, mxOut);
        if (tikW > T(0)) {
            T sumSq = T(0);
            for (int j = 1; j < nv - 1; ++j) {
                for (int i = 1; i < nu - 1; ++i) {
                    int idx = i + j * nu;
                    T dx = x(idx, 0) - harmCoefs(idx, 0);
                    T dy = x(idx, 1) - harmCoefs(idx, 1);
                    sumSq += dx * dx + dy * dy;
                }
            }
            objOut += tikW * sumSq;
        }
    };
    auto evalObjGrad = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& mdOut, T& mxOut, gsMatrix<T>& gOut) -> void {
        tg.coefsToMatrices(x, Cx, Cy);
        tg.evalRegularizedWinslowAndGrad(Cx, Cy, epsVal, objOut, mdOut, mxOut, gOut);
        if (tikW > T(0)) {
            T sumSq = T(0);
            for (int j = 1; j < nv - 1; ++j) {
                for (int i = 1; i < nu - 1; ++i) {
                    int idx = i + j * nu;
                    T dx = x(idx, 0) - harmCoefs(idx, 0);
                    T dy = x(idx, 1) - harmCoefs(idx, 1);
                    sumSq += dx * dx + dy * dy;
                    gOut(idx, 0) += T(2) * tikW * dx;
                    gOut(idx, 1) += T(2) * tikW * dy;
                }
            }
            objOut += tikW * sumSq;
        }
    };

    T eps = std::max(T(1.2) * std::max(T(0), -bestMin), T(0.03) * std::max(std::abs(mx0), T(1e-6)));
    gsMatrix<T> xCur = bestCoefs, gCur, xPrev, gPrev;
    T objCur = 0, curMin = bestMin, curMax = mx0;
    evalObjGrad(xCur, eps, objCur, curMin, curMax, gCur);
    T bboxDiag = std::hypot(origCoefs.col(0).maxCoeff() - origCoefs.col(0).minCoeff(),
                            origCoefs.col(1).maxCoeff() - origCoefs.col(1).minCoeff());
    const T maxDisp = std::max(T(1e-5), T(0.15) * bboxDiag / std::max(T(2), static_cast<T>(std::max(nu, nv))));
    bool hasPrev = false;
    for (int it = 0; it < 20; ++it) {
        T gMax = gCur.cwiseAbs().maxCoeff();
        if (gMax <= T(1e-12)) break;
        T step = maxDisp / gMax;
        if (hasPrev) {
            gsMatrix<T> sDiff = xCur - xPrev;
            gsMatrix<T> yDiff = gCur - gPrev;
            T yy = (yDiff.array() * yDiff.array()).sum();
            T sy = (sDiff.array() * yDiff.array()).sum();
            if (yy > T(1e-24) && sy > T(1e-24)) {
                T bbStep = sy / yy;
                if (bbStep * gMax <= maxDisp)
                    step = std::max(T(1e-4) * step, bbStep);
            }
        }
        T slope = -(gCur.array() * gCur.array()).sum();
        bool acc = false;
        gsMatrix<T> xNext;
        T objNext = 0, mdN = 0, mxN = 0;
        for (int ls = 0; ls < 6; ++ls) {
            xNext = xCur - step * gCur;
            evalObjOnly(xNext, eps, objNext, mdN, mxN);
            if (objNext <= objCur + T(1e-4) * step * slope) {
                acc = true;
                break;
            }
            step *= T(0.5);
        }
        if (!acc) break;
        if (mdN > minDetTol) {
            tp.setCoefs(xNext);
            if (evalMinDet21() > minDetTol) return true;
        }
        xPrev = std::move(xCur);
        gPrev = std::move(gCur);
        xCur = std::move(xNext);
        objCur = objNext; curMin = mdN; curMax = mxN;
        hasPrev = true;
        T newEps = std::max(T(1.1) * std::max(T(0), -curMin), T(0.35) * eps);
        if (newEps < T(0.75) * eps) {
            eps = newEps;
            hasPrev = false;
        }
        if (it + 1 < 20)
            evalObjGrad(xCur, eps, objCur, curMin, curMax, gCur);
    }
    if (curMin > md0) tp.setCoefs(xCur);
    else if (bestMin > md0) tp.setCoefs(bestCoefs);
    return (evalMinDet21() > minDetTol);
}

// Count control-net quads whose signed area opposes the patch's overall orientation (or vanishes).
template <class T>
inline int countInvertedControlNetCells(const gsTensorBSpline<2, T>& tp)
{
    const int nu = tp.basis().component(0).size();
    const int nv = tp.basis().component(1).size();
    if (nu < 2 || nv < 2) return 0;
    const gsMatrix<T>& cf = tp.coefs();
    T totalA2 = T(0);
    int nPos = 0, nNeg = 0, nZero = 0;
    for (int j = 0; j < nv - 1; ++j) {
        const int r0 = j * nu;
        const int r1 = r0 + nu;
        for (int i = 0; i < nu - 1; ++i) {
            gsPoint2D<T> a(cf(r0 + i, 0), cf(r0 + i, 1));
            gsPoint2D<T> b(cf(r0 + i + 1, 0), cf(r0 + i + 1, 1));
            gsPoint2D<T> c(cf(r1 + i + 1, 0), cf(r1 + i + 1, 1));
            gsPoint2D<T> d(cf(r1 + i, 0), cf(r1 + i, 1));
            T a2 = cross2(a, b, c) + cross2(a, c, d);
            totalA2 += a2;
            if (a2 > T(0)) ++nPos;
            else if (a2 < T(0)) ++nNeg;
            else ++nZero;
        }
    }
    return ((totalA2 >= T(0)) ? nNeg : nPos) + nZero;
}

// Single-patch Barzilai-Borwein + Armijo regularized Winslow interior polish (boundary CPs fixed).
template <class T>
inline bool polishSinglePatchWinslow(gsTensorBSpline<2, T>& tp, T minDetTol = T(1e-6))
{
    const int nu = tp.basis().component(0).size();
    const int nv = tp.basis().component(1).size();
    if (nu < 3 || nv < 3)
        return evalPatchMinDetDense(tp, 49) > minDetTol;

    const int Mopt = std::max(21, std::min(49, std::max(nu, nv) + 4));
    TensorGridEval1D<T> tgOpt;
    if (!tgOpt.init(tp, Mopt))
        return false;

    const gsMatrix<T> origCoefs = tp.coefs();
    gsMatrix<T> harmCoefs, Cx, Cy;
    computeHarmonicInteriorCoefs(tp, harmCoefs);

    gsMatrix<T> bestCoefs = origCoefs;
    tgOpt.coefsToMatrices(origCoefs, Cx, Cy);
    T bestMin = 0, bestMax = 0, bestAbs = 0, bestEn = 0;
    tgOpt.evalWinslow(Cx, Cy, bestMin, bestMax, bestAbs, bestEn);
    bool bestValid = (bestMin > minDetTol);

    for (T alpha : {T(0.4), T(0.75), T(1.0)}) {
        gsMatrix<T> cand = (T(1) - alpha) * origCoefs + alpha * harmCoefs;
        tgOpt.coefsToMatrices(cand, Cx, Cy);
        T md = 0, mxd = 0, ma = 0, en = 0;
        tgOpt.evalWinslow(Cx, Cy, md, mxd, ma, en);
        bool cValid = (md > minDetTol);
        if ((!bestValid && cValid) ||
            (!bestValid && !cValid && md > bestMin + T(1e-12)) ||
            (bestValid && cValid && en < bestEn)) {
            bestValid = cValid;
            bestMin = md;
            bestMax = mxd;
            bestEn = en;
            bestCoefs = std::move(cand);
        }
    }

    const T tikW = (std::max(nu, nv) > 20) ? T(1e-5) : T(0);
    auto evalWinObjGrad = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& mdOut, T& mxOut, gsMatrix<T>& gOut) -> void {
        tgOpt.coefsToMatrices(x, Cx, Cy);
        tgOpt.evalRegularizedWinslowAndGrad(Cx, Cy, epsVal, objOut, mdOut, mxOut, gOut);
        if (tikW > T(0)) {
            gsMatrix<T> diff = x - harmCoefs;
            T sumSq = T(0);
            for (int j = 1; j < nv - 1; ++j) {
                for (int i = 1; i < nu - 1; ++i) {
                    int idx = i + j * nu;
                    T dx = diff(idx, 0), dy = diff(idx, 1);
                    sumSq += dx * dx + dy * dy;
                    gOut(idx, 0) += T(2) * tikW * dx;
                    gOut(idx, 1) += T(2) * tikW * dy;
                }
            }
            objOut += tikW * sumSq;
        }
    };

    T curMin = bestMin, curMax = bestMax;
    T eps = bestValid
        ? std::max(T(1e-7), T(1e-4) * std::max(T(0), curMax))
        : std::max(T(1.2) * std::max(T(0), -curMin), T(0.03) * std::max(std::abs(curMax), T(1e-6)));

    gsMatrix<T> xCur = bestCoefs, gCur, xPrev, gPrev;
    T objCur = 0;
    evalWinObjGrad(xCur, eps, objCur, curMin, curMax, gCur);

    T bboxDiag = std::hypot(origCoefs.col(0).maxCoeff() - origCoefs.col(0).minCoeff(),
                            origCoefs.col(1).maxCoeff() - origCoefs.col(1).minCoeff());
    const T maxStepDisp = std::max(T(1e-5), T(0.15) * bboxDiag / std::max(T(2), static_cast<T>(std::max(nu, nv))));
    bool hasPrev = false;

    for (int it = 0; it < 24; ++it) {
        T gNorm = gCur.norm();
        if (gNorm <= T(1e-12)) break;

        T gMax = gCur.cwiseAbs().maxCoeff();
        T stepScale = maxStepDisp / std::max(T(1e-14), gMax);
        if (hasPrev) {
            gsMatrix<T> sDiff = xCur - xPrev;
            gsMatrix<T> yDiff = gCur - gPrev;
            T yy = (yDiff.array() * yDiff.array()).sum();
            T sy = (sDiff.array() * yDiff.array()).sum();
            if (yy > T(1e-24) && sy > T(1e-24)) {
                T bbStep = sy / yy;
                if (bbStep * gMax > maxStepDisp)
                    bbStep = stepScale;
                stepScale = std::max(T(1e-4) * stepScale, bbStep);
            }
        }

        T slope = -(gCur.array() * gCur.array()).sum();
        bool accepted = false;
        gsMatrix<T> xNext, gNext;
        T objNext = 0, mdNext = 0, mxdNext = 0;

        T alpha = stepScale;
        for (int ls = 0; ls < 7; ++ls) {
            xNext = xCur - alpha * gCur;
            evalWinObjGrad(xNext, eps, objNext, mdNext, mxdNext, gNext);
            bool okBarrier = (!bestValid) || (mdNext > minDetTol);
            if (okBarrier && objNext <= objCur + T(1e-4) * alpha * slope) {
                accepted = true;
                break;
            }
            alpha *= T(0.5);
        }
        if (!accepted) break;

        xPrev = std::move(xCur);
        gPrev = std::move(gCur);
        xCur = std::move(xNext);
        gCur = std::move(gNext);
        curMin = mdNext;
        curMax = mxdNext;
        objCur = objNext;
        hasPrev = true;

        if (curMin > minDetTol) {
            bestCoefs = xCur;
            if (!bestValid) {
                bestValid = true;
                eps = std::max(T(1e-7), T(1e-4) * std::max(T(0), curMax));
                evalWinObjGrad(xCur, eps, objCur, curMin, curMax, gCur);
                hasPrev = false;
            }
        } else if (!bestValid) {
            if (curMin > bestMin + T(1e-12)) {
                bestMin = curMin;
                bestCoefs = xCur;
            }
            T newEps = std::max(T(1.1) * std::max(T(0), -curMin), T(0.25) * eps);
            if (newEps < T(0.7) * eps) {
                eps = newEps;
                evalWinObjGrad(xCur, eps, objCur, curMin, curMax, gCur);
                hasPrev = false;
            }
        }
    }

    tp.setCoefs(bestCoefs);
    T d49 = evalPatchMinDetDense(tp, 49);
    if (d49 > minDetTol) return true;
    tp.setCoefs(origCoefs);
    return evalPatchMinDetDense(tp, 49) > minDetTol;
}

// Untangle folded strictly-interior CPs (2 <= i <= nu-3, 2 <= j <= nv-3) of an AS-G1 fitted multi-patch
// without touching the outer 2 rings of CPs, preserving exact boundary geometry and G1 gluing residuals.
template <class T>
inline void untangleASG1FreeInteriorCoefs(gsMultiPatch<T>& mp, T minDetTol = T(1e-6))
{
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        auto* tp = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(p));
        if (!tp) continue;
        const int nu = tp->basis().component(0).size();
        const int nv = tp->basis().component(1).size();
        if (nu < 6 || nv < 6) continue;

        T md0 = evalPatchMinDetDense(*tp, 49);
        if (md0 > minDetTol) continue;

        const int M = std::max(49, std::min(97, std::max(nu, nv) + 4));
        TensorGridEval1D<T> tg;
        if (!tg.init(*tp, M)) continue;

        gsMatrix<T> origCoefs = tp->coefs(), harmIso = origCoefs, harmAniso = origCoefs, Cx, Cy;
        {
            const gsMatrix<T> gr_u = tp->basis().component(0).knots().greville();
            const gsMatrix<T> gr_v = tp->basis().component(1).knots().greville();
            std::vector<T> wL(nu, T(1)), wR(nu, T(1)), wD(nv, T(1)), wU(nv, T(1));
            for (int i = 2; i < nu - 2; ++i) {
                T hL = std::max(T(1e-9), gr_u(0, i) - gr_u(0, i - 1));
                T hR = std::max(T(1e-9), gr_u(0, i + 1) - gr_u(0, i));
                T sum = hL + hR;
                wL[i] = T(2) / (hL * sum);
                wR[i] = T(2) / (hR * sum);
            }
            for (int j = 2; j < nv - 2; ++j) {
                T hD = std::max(T(1e-9), gr_v(0, j) - gr_v(0, j - 1));
                T hU = std::max(T(1e-9), gr_v(0, j + 1) - gr_v(0, j));
                T sum = hD + hU;
                wD[j] = T(2) / (hD * sum);
                wU[j] = T(2) / (hU * sum);
            }
            // Estimate mean physical u-width Lu and v-length Lv from outer control-net edges
            T lenS = T(0), lenN = T(0), lenW = T(0), lenE = T(0);
            for (int i = 0; i < nu - 1; ++i) {
                int iS = i, iN = i + (nv - 1) * nu;
                lenS += std::hypot(origCoefs(iS + 1, 0) - origCoefs(iS, 0), origCoefs(iS + 1, 1) - origCoefs(iS, 1));
                lenN += std::hypot(origCoefs(iN + 1, 0) - origCoefs(iN, 0), origCoefs(iN + 1, 1) - origCoefs(iN, 1));
            }
            for (int j = 0; j < nv - 1; ++j) {
                int iW = j * nu, iE = (nu - 1) + j * nu;
                lenW += std::hypot(origCoefs(iW + nu, 0) - origCoefs(iW, 0), origCoefs(iW + nu, 1) - origCoefs(iW, 1));
                lenE += std::hypot(origCoefs(iE + nu, 0) - origCoefs(iE, 0), origCoefs(iE + nu, 1) - origCoefs(iE, 1));
            }
            const T Lu = T(0.5) * (lenS + lenN);
            const T Lv = T(0.5) * (lenW + lenE);
            const T sU = T(1) / std::max(Lu * Lu, T(1e-10));
            const T sV = T(1) / std::max(Lv * Lv, T(1e-10));

            const T omega = T(1.65), oneMinusW = T(1) - omega;
            for (int sweep = 0; sweep < 45; ++sweep) {
                for (int j = 2; j < nv - 2; ++j) {
                    const T wd = wD[j], wu = wU[j];
                    const T wdA = sV * wd, wuA = sV * wu;
                    for (int i = 2; i < nu - 2; ++i) {
                        const T wl = wL[i], wr = wR[i];
                        const T denom = wl + wr + wd + wu;
                        const int idx = i + j * nu;
                        const T gsX = (wl * harmIso(idx - 1, 0) + wr * harmIso(idx + 1, 0) +
                                       wd * harmIso(idx - nu, 0) + wu * harmIso(idx + nu, 0)) / denom;
                        const T gsY = (wl * harmIso(idx - 1, 1) + wr * harmIso(idx + 1, 1) +
                                       wd * harmIso(idx - nu, 1) + wu * harmIso(idx + nu, 1)) / denom;
                        harmIso(idx, 0) = oneMinusW * harmIso(idx, 0) + omega * gsX;
                        harmIso(idx, 1) = oneMinusW * harmIso(idx, 1) + omega * gsY;

                        const T wlA = sU * wl, wrA = sU * wr;
                        const T denomA = wlA + wrA + wdA + wuA;
                        const T gaX = (wlA * harmAniso(idx - 1, 0) + wrA * harmAniso(idx + 1, 0) +
                                       wdA * harmAniso(idx - nu, 0) + wuA * harmAniso(idx + nu, 0)) / denomA;
                        const T gaY = (wlA * harmAniso(idx - 1, 1) + wrA * harmAniso(idx + 1, 1) +
                                       wdA * harmAniso(idx - nu, 1) + wuA * harmAniso(idx + nu, 1)) / denomA;
                        harmAniso(idx, 0) = oneMinusW * harmAniso(idx, 0) + omega * gaX;
                        harmAniso(idx, 1) = oneMinusW * harmAniso(idx, 1) + omega * gaY;
                    }
                }
            }
        }

        auto maskToFreeBox = [&](gsMatrix<T>& mat, const gsMatrix<T>& refOuter) -> void {
            for (int j = 0; j < nv; ++j) {
                for (int i = 0; i < nu; ++i) {
                    if (i < 2 || i >= nu - 2 || j < 2 || j >= nv - 2) {
                        int idx = i + j * nu;
                        mat(idx, 0) = refOuter(idx, 0);
                        mat(idx, 1) = refOuter(idx, 1);
                    }
                }
            }
        };
        auto zeroOuterTwoRings = [&](gsMatrix<T>& g) -> void {
            for (int j = 0; j < nv; ++j) {
                for (int i = 0; i < nu; ++i) {
                    if (i < 2 || i >= nu - 2 || j < 2 || j >= nv - 2) {
                        int idx = i + j * nu;
                        g(idx, 0) = T(0);
                        g(idx, 1) = T(0);
                    }
                }
            }
        };

        gsMatrix<T> bestCoefs = origCoefs;
        tg.coefsToMatrices(origCoefs, Cx, Cy);
        T mdInit = 0, mxInit = 0, maInit = 0, enInit = 0;
        tg.evalWinslow(Cx, Cy, mdInit, mxInit, maInit, enInit);
        T bestMin = mdInit;
        const gsMatrix<T>* harmFree = &harmIso;
        for (const gsMatrix<T>* hPtr : {&harmIso, &harmAniso}) {
            for (T al : {T(0.35), T(0.70), T(1.0)}) {
                gsMatrix<T> cand = (T(1) - al) * origCoefs + al * (*hPtr);
                maskToFreeBox(cand, origCoefs);
                tg.coefsToMatrices(cand, Cx, Cy);
                T md = 0, mx = 0, ma = 0, en = 0;
                tg.evalWinslow(Cx, Cy, md, mx, ma, en);
                if (md > bestMin) {
                    bestMin = md;
                    bestCoefs = std::move(cand);
                    harmFree = hPtr;
                }
            }
        }
        if (bestMin > minDetTol) {
            tp->setCoefs(bestCoefs);
            T vMin = 0, vMax = 0, vAbs = 0, vEn = 0;
            evalPatchJacobianAndWinslow(*tp, 21, vMin, vMax, vAbs, vEn);
            if (vMin > minDetTol) continue;
            tp->setCoefs(origCoefs);
        }

        const T tikW = (std::max(nu, nv) > 20) ? T(1e-5) : T(0);
        auto evalFreeObjGrad = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& mdOut, T& mxOut, gsMatrix<T>& gOut) -> void {
            tg.coefsToMatrices(x, Cx, Cy);
            tg.evalRegularizedWinslowAndGrad(Cx, Cy, epsVal, objOut, mdOut, mxOut, gOut);
            if (tikW > T(0)) {
                gsMatrix<T> diff = x - (*harmFree);
                T sumSq = T(0);
                for (int j = 2; j < nv - 2; ++j) {
                    for (int i = 2; i < nu - 2; ++i) {
                        int idx = i + j * nu;
                        T dx = diff(idx, 0), dy = diff(idx, 1);
                        sumSq += dx * dx + dy * dy;
                        gOut(idx, 0) += T(2) * tikW * dx;
                        gOut(idx, 1) += T(2) * tikW * dy;
                    }
                }
                objOut += tikW * sumSq;
            }
            zeroOuterTwoRings(gOut);
        };

        T eps = std::max(T(1.2) * std::max(T(0), -bestMin), T(0.03) * std::max(std::abs(mxInit), T(1e-6)));
        gsMatrix<T> xCur = bestCoefs, gCur, xPrev, gPrev;
        T objCur = 0, curMin = bestMin, curMax = mxInit;
        evalFreeObjGrad(xCur, eps, objCur, curMin, curMax, gCur);
        T bboxDiag = std::hypot(origCoefs.col(0).maxCoeff() - origCoefs.col(0).minCoeff(),
                                origCoefs.col(1).maxCoeff() - origCoefs.col(1).minCoeff());
        const T maxDisp = std::max(T(1e-5), T(0.15) * bboxDiag / std::max(T(2), static_cast<T>(std::max(nu, nv))));
        bool hasPrev = false;
        for (int it = 0; it < 80; ++it) {
            T gMax = gCur.cwiseAbs().maxCoeff();
            if (gMax <= T(1e-12)) break;
            T step = maxDisp / gMax;
            if (hasPrev) {
                gsMatrix<T> sDiff = xCur - xPrev;
                gsMatrix<T> yDiff = gCur - gPrev;
                T yy = (yDiff.array() * yDiff.array()).sum();
                T sy = (sDiff.array() * yDiff.array()).sum();
                if (yy > T(1e-24) && sy > T(1e-24)) {
                    T bbStep = sy / yy;
                    if (bbStep * gMax <= maxDisp)
                        step = std::max(T(1e-4) * step, bbStep);
                }
            }
            T slope = -(gCur.array() * gCur.array()).sum();
            bool acc = false;
            for (int ls = 0; ls < 6; ++ls) {
                gsMatrix<T> xNext = xCur - step * gCur, gNext;
                T objNext = 0, mdN = 0, mxN = 0;
                evalFreeObjGrad(xNext, eps, objNext, mdN, mxN, gNext);
                if (objNext <= objCur + T(1e-4) * step * slope) {
                    xPrev = std::move(xCur);
                    gPrev = std::move(gCur);
                    xCur = std::move(xNext);
                    gCur = std::move(gNext);
                    objCur = objNext; curMin = mdN; curMax = mxN;
                    hasPrev = true;
                    acc = true;
                    break;
                }
                step *= T(0.5);
            }
            if (!acc) break;
            if (curMin > minDetTol) break;
            T newEps = std::max(T(1.1) * std::max(T(0), -curMin), T(0.35) * eps);
            if (newEps < T(0.75) * eps) {
                eps = newEps;
                evalFreeObjGrad(xCur, eps, objCur, curMin, curMax, gCur);
                hasPrev = false;
            }
        }

        const gsMatrix<T>& chosen = (curMin > bestMin) ? xCur : bestCoefs;
        tp->setCoefs(chosen);
        T md21 = 0, mx21 = 0, ma21 = 0, en21 = 0;
        evalPatchJacobianAndWinslow(*tp, 21, md21, mx21, ma21, en21);
        if (md21 <= md0)
            tp->setCoefs(origCoefs);
    }
}

template <class T>
inline const gsMatrix<T>& getSamplingGrid2D(int nSamples)
{
    static thread_local std::map<int, gsMatrix<T>> cache;
    auto it = cache.find(nSamples);
    if (it != cache.end()) return it->second;

    const T h = T(1) / (nSamples - 1);
    const int N = nSamples * nSamples;
    gsMatrix<T>& grid = cache[nSamples];
    grid.resize(2, N);
    for (int j = 0; j < nSamples; ++j) {
        T eta = j * h;
        for (int i = 0; i < nSamples; ++i) {
            int p = j * nSamples + i;
            grid(0, p) = i * h;
            grid(1, p) = eta;
        }
    }
    return grid;
}

template <class T>
inline void evalPatchJacobianAndWinslow(const gsGeometry<T>& patch, int nSamples,
                                        T& minDet, T& maxDet, T& minAbsDet, T& energy)
{
    if (const auto* tb = dynamic_cast<const gsTensorBSpline<2, T>*>(&patch)) {
        static thread_local TensorGridEval1D<T> tgWin;
        static thread_local gsMatrix<T> CxWin, CyWin;
        if (tgWin.init(*tb, nSamples)) {
            tgWin.coefsToMatrices(tb->coefs(), CxWin, CyWin);
            tgWin.evalWinslow(CxWin, CyWin, minDet, maxDet, minAbsDet, energy);
            return;
        }
    }

    minDet = std::numeric_limits<T>::max();
    maxDet = -std::numeric_limits<T>::max();
    minAbsDet = std::numeric_limits<T>::max();
    energy = T(0);

    const T h = T(1) / (nSamples - 1);
    const int N = nSamples * nSamples;
    const gsMatrix<T>& stdGrid = getSamplingGrid2D<T>(nSamples);

    const gsMatrix<T> supp = patch.support();
    const T u0 = supp(0, 0), u1 = supp(0, 1);
    const T v0 = supp(1, 0), v1 = supp(1, 1);
    const T du = u1 - u0, dv = v1 - v0;

    gsMatrix<T> scaledGrid;
    const gsMatrix<T>* uGridPtr = &stdGrid;
    const bool isUnit = (std::abs(u0) < T(1e-9) && std::abs(u1 - T(1)) < T(1e-9) &&
                         std::abs(v0) < T(1e-9) && std::abs(v1 - T(1)) < T(1e-9));
    if (!isUnit) {
        scaledGrid.resize(2, N);
        for (int p = 0; p < N; ++p) {
            scaledGrid(0, p) = u0 + stdGrid(0, p) * du;
            scaledGrid(1, p) = v0 + stdGrid(1, p) * dv;
        }
        uGridPtr = &scaledGrid;
    }

    gsMatrix<T> J;
    patch.jacobian_into(*uGridPtr, J);

    const T hSq = h * h;
    for (int p = 0; p < N; ++p) {
        int col0 = 2 * p;
        int col1 = col0 + 1;

        T Jxi_x  = J(0, col0), Jxi_y  = J(1, col0);
        T Jeta_x = J(0, col1), Jeta_y = J(1, col1);

        T normSq_xi  = Jxi_x * Jxi_x + Jxi_y * Jxi_y;
        T normSq_eta = Jeta_x * Jeta_x + Jeta_y * Jeta_y;
        T detJ = Jxi_x * Jeta_y - Jxi_y * Jeta_x;

        minDet = std::min(minDet, detJ);
        maxDet = std::max(maxDet, detJ);
        T absDet = std::abs(detJ);
        minAbsDet = std::min(minAbsDet, absDet);

        if (absDet > T(1e-12)) {
            T norm_xi  = std::sqrt(normSq_xi);
            T norm_eta = std::sqrt(normSq_eta);
            T win = (normSq_xi + normSq_eta) / absDet;
            T orth = (absDet / (norm_xi * norm_eta + T(1e-14))) - T(1);
            energy += (win + orth * orth) * hSq;
        } else {
            energy += T(1e6);
        }
    }
}

template <class T>
inline bool isPatchDetSingleSign(const gsGeometry<T>& patch, int nSamples = 21, T tol = T(1e-8),
                                 T* minAbsOut = nullptr)
{
    if (!minAbsOut) {
        if (const auto* tb = dynamic_cast<const gsTensorBSpline<2, T>*>(&patch)) {
            static thread_local TensorGridEval1D<T> tgSign;
            static thread_local gsMatrix<T> CxSign, CySign;
            if (tgSign.init(*tb, nSamples)) {
                tgSign.coefsToMatrices(tb->coefs(), CxSign, CySign);
                T minDet = 0, maxDet = 0;
                tgSign.evalMinMaxDetOnly(CxSign, CySign, minDet, maxDet);
                return (minDet > tol) || (maxDet < -tol);
            }
        }
    }
    T minDet = 0, maxDet = 0, minAbs = 0, energy = 0;
    evalPatchJacobianAndWinslow(patch, nSamples, minDet, maxDet, minAbs, energy);
    if (minAbsOut) *minAbsOut = minAbs;
    return (minDet > tol) || (maxDet < -tol);
}

// Corner Tangent Angle & Aspect Ratio Diagnostics
template <class T>
inline void evalPatchCornerAnglesDeg(const gsGeometry<T>& patch,
                                     T anglesDeg[4],
                                     T& minAngDeg,
                                     T& maxAngDeg,
                                     bool& hasDegenerateCorner)
{
    const gsMatrix<T> supp = patch.support();
    const T u0 = supp(0, 0), u1 = supp(0, 1);
    const T v0 = supp(1, 0), v1 = supp(1, 1);
    const T du = u1 - u0, dv = v1 - v0;

    // Corner order: 0=(u0,v0) SW, 1=(u1,v0) SE, 2=(u1,v1) NE, 3=(u0,v1) NW
    // Inward tangent signs (su, sv) so t1 x t2 = +detJ when detJ > 0
    const T cu[4] = {u0, u1, u1, u0};
    const T cv[4] = {v0, v0, v1, v1};
    const bool t1IsU[4] = {true, false, true, false};
    const T s1[4] = {T(1), T(1), T(-1), T(-1)};
    const T s2[4] = {T(1), T(-1), T(-1), T(1)};

    // Batch evaluate center (col 0) + 4 corners (cols 1..4)
    gsMatrix<T> pts(2, 5), dBatch;
    pts(0, 0) = T(0.5) * (u0 + u1); pts(1, 0) = T(0.5) * (v0 + v1);
    for (int c = 0; c < 4; ++c) {
        pts(0, c + 1) = cu[c];
        pts(1, c + 1) = cv[c];
    }
    patch.deriv_into(pts, dBatch);

    const T detMid = dBatch(0, 0) * dBatch(3, 0) - dBatch(2, 0) * dBatch(1, 0);
    const T orientSign = (detMid >= T(0)) ? T(1) : T(-1);

    minAngDeg = T(360);
    maxAngDeg = T(0);
    hasDegenerateCorner = false;
    const T radToDeg = T(180) / T(3.14159265358979323846);

    for (int c = 0; c < 4; ++c) {
        int col = c + 1;
        T ux = dBatch(0, col), vx = dBatch(1, col);
        T uy = dBatch(2, col), vy = dBatch(3, col);
        T t1x = t1IsU[c] ? s1[c] * ux : s1[c] * vx;
        T t1y = t1IsU[c] ? s1[c] * uy : s1[c] * vy;
        T t2x = t1IsU[c] ? s2[c] * vx : s2[c] * ux;
        T t2y = t1IsU[c] ? s2[c] * vy : s2[c] * uy;

        T n1 = std::hypot(t1x, t1y);
        T n2 = std::hypot(t2x, t2y);

        // If a corner control point collapses (zero tangent), probe slightly inward
        if (n1 < T(1e-10) || n2 < T(1e-10)) {
            const T eps = T(1e-3);
            gsMatrix<T> pt(2, 1), der;
            pt(0, 0) = (cu[c] == u0) ? (u0 + eps * du) : (u1 - eps * du);
            pt(1, 0) = (cv[c] == v0) ? (v0 + eps * dv) : (v1 - eps * dv);
            patch.deriv_into(pt, der);
            ux = der(0, 0); vx = der(1, 0);
            uy = der(2, 0); vy = der(3, 0);
            t1x = t1IsU[c] ? s1[c] * ux : s1[c] * vx;
            t1y = t1IsU[c] ? s1[c] * uy : s1[c] * vy;
            t2x = t1IsU[c] ? s2[c] * vx : s2[c] * ux;
            t2y = t1IsU[c] ? s2[c] * vy : s2[c] * uy;
            n1 = std::hypot(t1x, t1y);
            n2 = std::hypot(t2x, t2y);
        }

        if (n1 < T(1e-12) || n2 < T(1e-12)) {
            anglesDeg[c] = T(180);
            hasDegenerateCorner = true;
        } else {
            const T dot = (t1x * t2x + t1y * t2y) / (n1 * n2);
            const T cr  = orientSign * (t1x * t2y - t1y * t2x) / (n1 * n2);
            T ang = std::atan2(cr, dot) * radToDeg;
            if (ang <= T(-1e-6))
                ang += T(360);
            else if (ang < T(0))
                ang = T(0);
            anglesDeg[c] = ang;
            if (ang > T(175.0) || ang < T(5.0))
                hasDegenerateCorner = true;
        }
        minAngDeg = std::min(minAngDeg, anglesDeg[c]);
        maxAngDeg = std::max(maxAngDeg, anglesDeg[c]);
    }
}

template <class T>
inline void evalPatchLengthsAndAR(const gsGeometry<T>& patch,
                                  T& Lu,
                                  T& Lv,
                                  T& aspectRatio)
{
    const gsMatrix<T> supp = patch.support();
    const T u0 = supp(0, 0), u1 = supp(0, 1);
    const T v0 = supp(1, 0), v1 = supp(1, 1);
    const int nS = 16;

    auto lineArcLen = [&](bool alongU, T fixedFrac) -> T {
        gsMatrix<T> pts(2, nS + 1), vals;
        for (int i = 0; i <= nS; ++i) {
            T t = static_cast<T>(i) / static_cast<T>(nS);
            if (alongU) {
                pts(0, i) = u0 + t * (u1 - u0);
                pts(1, i) = v0 + fixedFrac * (v1 - v0);
            } else {
                pts(0, i) = u0 + fixedFrac * (u1 - u0);
                pts(1, i) = v0 + t * (v1 - v0);
            }
        }
        patch.eval_into(pts, vals);
        T len = T(0);
        for (int i = 0; i < nS; ++i)
            len += std::hypot(vals(0, i + 1) - vals(0, i), vals(1, i + 1) - vals(1, i));
        return len;
    };

    const T fracs[3] = {T(0), T(0.5), T(1)};
    Lu = T(0);
    Lv = T(0);
    for (int k = 0; k < 3; ++k) {
        Lu += lineArcLen(true, fracs[k]);
        Lv += lineArcLen(false, fracs[k]);
    }
    Lu /= T(3);
    Lv /= T(3);

    const T eps = T(1e-12);
    aspectRatio = std::max(Lu / std::max(Lv, eps), Lv / std::max(Lu, eps));
}

// Concatenate consecutive oriented CurveSeg<T> segments into a single exact clamped gsBSpline<T>.
template <class T>
inline std::shared_ptr<gsBSpline<T>> joinCurveSegsExact(
    const std::vector<CurveSeg<T>>& segs, int degree)
{
    if (segs.empty())
        return nullptr;
    if (segs.size() == 1) {
        auto copy = std::make_shared<gsBSpline<T>>(*segs[0].bsp);
        safeNormalizeKnots01(*copy);
        if (copy->degree() < degree)
            copy->degreeElevate(degree - copy->degree());
        return copy;
    }

    int d = degree;
    for (const auto& s : segs)
        d = std::max(d, s.bsp->degree());

    const int K = static_cast<int>(segs.size());
    std::vector<std::unique_ptr<gsBSpline<T>>> pieces(K);
    std::vector<T> lengths(K, T(0));
    T totalLen = T(0);
    gsMatrix<T> u25(1, 25), pts25;
    for (int s = 0; s <= 24; ++s)
        u25(0, s) = static_cast<T>(s) / T(24);
    for (int i = 0; i < K; ++i) {
        pieces[i].reset(new gsBSpline<T>(*segs[i].bsp));
        safeNormalizeKnots01(*pieces[i]);
        if (pieces[i]->degree() < d)
            pieces[i]->degreeElevate(d - pieces[i]->degree());
        pieces[i]->eval_into(u25, pts25);
        T L = T(0);
        for (int s = 1; s <= 24; ++s)
            L += std::hypot(pts25(0, s) - pts25(0, s - 1), pts25(1, s) - pts25(1, s - 1));
        lengths[i] = L;
        totalLen += L;
    }
    const T minFrac = T(1e-3);
    if (totalLen <= T(1e-14)) {
        for (int i = 0; i < K; ++i) lengths[i] = T(1);
        totalLen = static_cast<T>(K);
    } else {
        T adjTotal = T(0);
        for (int i = 0; i < K; ++i) {
            lengths[i] = std::max(lengths[i], minFrac * totalLen);
            adjTotal += lengths[i];
        }
        totalLen = adjTotal;
    }

    std::vector<T> bp(K + 1, T(0));
    for (int i = 0; i < K; ++i)
        bp[i + 1] = bp[i] + lengths[i] / totalLen;
    bp.back() = T(1);

    std::vector<T> allKnots;
    allKnots.reserve(K * (d + 4) + d + 2);
    for (int m = 0; m < d + 1; ++m)
        allKnots.push_back(T(0));

    int totalCoefs = 1;
    for (int i = 0; i < K; ++i) {
        const auto& kv = pieces[i]->knots();
        const T s0 = bp[i], s1 = bp[i + 1];
        const index_t kvSz = static_cast<index_t>(kv.size());
        for (index_t j = d + 1; j < kvSz - (d + 1); ++j) {
            T u = std::max(s0 + T(1e-12), std::min(s1 - T(1e-12), s0 + (s1 - s0) * kv[j]));
            allKnots.push_back(std::max(allKnots.back(), u));
        }
        if (i + 1 < K) {
            for (int m = 0; m < d; ++m)
                allKnots.push_back(s1);
        }
        totalCoefs += static_cast<int>(pieces[i]->coefs().rows()) - 1;
    }
    for (int m = 0; m < d + 1; ++m)
        allKnots.push_back(T(1));

    gsMatrix<T> coefs(totalCoefs, 2);
    coefs.row(0) = pieces[0]->coefs().row(0);
    int rowIdx = 1;
    for (int i = 0; i < K; ++i) {
        const gsMatrix<T>& pc = pieces[i]->coefs();
        const int nr = static_cast<int>(pc.rows());
        for (int r = 1; r < nr - 1; ++r)
            coefs.row(rowIdx++) = pc.row(r);
        if (i + 1 < K) {
            const gsMatrix<T>& nc = pieces[i + 1]->coefs();
            coefs.row(rowIdx++) = T(0.5) * (pc.row(nr - 1) + nc.row(0));
        } else {
            coefs.row(rowIdx++) = pc.row(nr - 1);
        }
    }

    gsKnotVector<T> combinedKv(static_cast<short_t>(d), allKnots.begin(), allKnots.end());
    return std::make_shared<gsBSpline<T>>(combinedKv, coefs);
}

// Smoothly reparametrize a composite or knot-heavy G^1 CAD curve segment onto a clean uniform
// C^{d-1} B-spline with pinned exact endpoints, eliminating C^0 triple knots and sliver spans
// while preserving sharp CAD corners (> smoothAngleDeg) and Hausdorff tolerance.
template <class T>
inline CurveSeg<T> smoothMergedCADCurveSeg(
    const CurveSeg<T>& seg,
    int degree,
    T maxHausdorffTol = T(5e-6),
    T smoothAngleDeg = T(12.0))
{
    if (!seg.bsp) return seg;

    // Fast skip check BEFORE copying/normalizing seg.bsp
    {
        const auto& rawKv = seg.bsp->knots();
        const int dRaw = static_cast<int>(seg.bsp->degree());
        const index_t rawSz = static_cast<index_t>(rawKv.size());
        if (dRaw < 1 || rawSz < 2 * (dRaw + 1)) return seg;
        const T domA = *rawKv.domainBegin();
        const T domB = *rawKv.domainEnd();
        const T domSpan = domB - domA;
        if (domSpan > T(1e-15)) {
            int maxM = 0, runM = 0;
            T minS = T(1), prevV = T(0), lastV = -T(1);
            bool dyad = true;
            for (index_t j = dRaw + 1; j < rawSz - (dRaw + 1); ++j) {
                T u = (rawKv[j] - domA) / domSpan;
                if (u <= T(1e-10) || u >= T(1) - T(1e-10)) continue;
                if (lastV >= T(0) && std::abs(u - lastV) < T(1e-9)) {
                    ++runM;
                } else {
                    if (lastV >= T(0)) {
                        maxM = std::max(maxM, runM);
                        minS = std::min(minS, lastV - prevV);
                        prevV = lastV;
                        T sc = lastV * T(32);
                        if (std::abs(sc - std::round(sc)) > T(1e-4)) dyad = false;
                    }
                    lastV = u;
                    runM = 1;
                }
            }
            if (lastV >= T(0)) {
                maxM = std::max(maxM, runM);
                minS = std::min(minS, lastV - prevV);
                prevV = lastV;
                T sc = lastV * T(32);
                if (std::abs(sc - std::round(sc)) > T(1e-4)) dyad = false;
            }
            minS = std::min(minS, T(1) - prevV);
            if (maxM < dRaw && minS >= T(0.015) && (maxM == 0 || dyad))
                return seg;
        }
    }

    gsBSpline<T> work(*seg.bsp);
    safeNormalizeKnots01(work);
    const int d0 = static_cast<int>(work.degree());
    const auto& kv = work.knots();
    const index_t kvSz = static_cast<index_t>(kv.size());
    if (d0 < 1 || kvSz < 2 * (d0 + 1)) return seg;

    struct KnotRun { T u; int mult; };
    std::vector<KnotRun> intRuns;
    for (index_t j = d0 + 1; j < kvSz - (d0 + 1); ++j) {
        T u = kv[j];
        if (u <= T(1e-10) || u >= T(1) - T(1e-10)) continue;
        if (!intRuns.empty() && std::abs(intRuns.back().u - u) < T(1e-9))
            ++intRuns.back().mult;
        else
            intRuns.push_back({u, 1});
    }

    // Protect real CAD corners: never smooth across a C^0 join with turning angle > smoothAngleDeg
    const T pi = T(3.14159265358979323846);
    const T cosLimit = std::cos(smoothAngleDeg * pi / T(180));
    for (const auto& kr : intRuns) {
        if (kr.mult < d0) continue;
        T epsL = std::min(T(1e-6), T(0.25) * kr.u);
        T epsR = std::min(T(1e-6), T(0.25) * (T(1) - kr.u));
        gsPoint2D<T> dL = evalCurveDeriv(work, std::max(T(0), kr.u - epsL));
        gsPoint2D<T> dR = evalCurveDeriv(work, std::min(T(1), kr.u + epsR));
        T nL = std::hypot(dL.x, dL.y);
        T nR = std::hypot(dR.x, dR.y);
        if (nL < T(1e-12) || nR < T(1e-12))
            return seg;
        T dot = (dL.x * dR.x + dL.y * dR.y) / (nL * nR);
        if (dot < cosLimit)
            return seg;
    }

    // Build dense parameter samples (uniform + flanking interior knots)
    std::vector<T> uSamps;
    const int nUnif = 161;
    uSamps.reserve(nUnif + intRuns.size() * 4);
    for (int i = 0; i < nUnif; ++i)
        uSamps.push_back(static_cast<T>(i) / static_cast<T>(nUnif - 1));
    for (const auto& kr : intRuns) {
        for (T off : {T(-1e-4), T(-1e-5), T(0), T(1e-5), T(1e-4)}) {
            T u = kr.u + off;
            if (u > T(1e-7) && u < T(1) - T(1e-7))
                uSamps.push_back(u);
        }
    }
    std::sort(uSamps.begin(), uSamps.end());
    std::vector<T> uniqU;
    uniqU.reserve(uSamps.size());
    for (T u : uSamps) {
        if (uniqU.empty() || u - uniqU.back() > T(1e-8))
            uniqU.push_back(u);
    }
    const int M = static_cast<int>(uniqU.size());
    if (M < 12) return seg;

    std::vector<gsPoint2D<T>> pts(M);
    std::vector<T> sCum(M, T(0));
    gsMatrix<T> uQuery(1, M), ptsMat;
    for (int k = 0; k < M; ++k) uQuery(0, k) = uniqU[k];
    work.eval_into(uQuery, ptsMat);
    for (int k = 0; k < M; ++k) {
        pts[k] = gsPoint2D<T>(ptsMat(0, k), ptsMat(1, k));
        if (k > 0)
            sCum[k] = sCum[k - 1] + std::hypot(pts[k].x - pts[k - 1].x, pts[k].y - pts[k - 1].y);
    }
    const T totalLen = sCum.back();
    if (!std::isfinite(totalLen) || totalLen <= T(1e-12))
        return seg;

    gsMatrix<T> tRow(1, M);
    for (int k = 0; k < M; ++k)
        tRow(0, k) = sCum[k] / totalLen;
    tRow(0, 0) = T(0);
    tRow(0, M - 1) = T(1);

    const gsPoint2D<T> P0 = seg.p0();
    const gsPoint2D<T> P1 = seg.p1();
    const int dFit = std::max(degree, 3);
    const T minSpeed = T(0.05) * totalLen;

    const T relaxedTol = std::max(maxHausdorffTol, T(2e-5));
    gsMatrix<T> tDer(1, 41), dMat;
    for (int k = 0; k <= 40; ++k)
        tDer(0, k) = static_cast<T>(k) / T(40);
    for (int nSpans : {4, 8, 16, 32}) {
        const T curTol = (nSpans == 32) ? relaxedTol : maxHausdorffTol;
        gsKnotVector<T> kvFit(T(0), T(1), nSpans - 1, dFit + 1, 1, dFit);
        gsBSplineBasis<T> basis(kvFit);
        const int nB = static_cast<int>(basis.size());
        const int nInt = nB - 2;
        if (nInt < 1 || M <= nB) continue;

        gsMatrix<T> bVals;
        gsMatrix<index_t> bAct = basis.active(tRow);
        basis.eval_into(tRow, bVals);

        gsMatrix<T> Bint = gsMatrix<T>::Zero(M, nInt);
        gsMatrix<T> rhs(M, 2);
        for (int k = 0; k < M; ++k) {
            T b0 = T(0), bLast = T(0);
            for (int r = 0; r < bAct.rows(); ++r) {
                int idx = static_cast<int>(bAct(r, k));
                T val = bVals(r, k);
                if (idx == 0) b0 = val;
                else if (idx == nB - 1) bLast = val;
                else Bint(k, idx - 1) = val;
            }
            rhs(k, 0) = pts[k].x - b0 * P0.x - bLast * P1.x;
            rhs(k, 1) = pts[k].y - b0 * P0.y - bLast * P1.y;
        }

        gsMatrix<T> ATA = Bint.transpose() * Bint;
        for (int i = 0; i < nInt; ++i)
            ATA(i, i) += T(1e-10);
        gsMatrix<T> ATb = Bint.transpose() * rhs;
        gsMatrix<T> cInt = ATA.colPivHouseholderQr().solve(ATb);
        if (!cInt.allFinite()) continue;

        gsMatrix<T> coefs(nB, 2);
        coefs(0, 0) = P0.x; coefs(0, 1) = P0.y;
        for (int i = 0; i < nInt; ++i) {
            coefs(i + 1, 0) = cInt(i, 0);
            coefs(i + 1, 1) = cInt(i, 1);
        }
        coefs(nB - 1, 0) = P1.x; coefs(nB - 1, 1) = P1.y;

        // Verify pointwise deviation directly from already-evaluated basis values bAct/bVals!
        T maxErr = T(0);
        for (int k = 0; k < M; ++k) {
            T qx = T(0), qy = T(0);
            for (int r = 0; r < bAct.rows(); ++r) {
                int idx = static_cast<int>(bAct(r, k));
                T val = bVals(r, k);
                qx += val * coefs(idx, 0);
                qy += val * coefs(idx, 1);
            }
            T err = std::hypot(qx - pts[k].x, qy - pts[k].y);
            if (!std::isfinite(err) || err > maxErr) maxErr = err;
            if (maxErr > curTol) break;
        }
        if (maxErr > curTol) continue;

        gsBSpline<T> cand(kvFit, coefs);
        cand.deriv_into(tDer, dMat);
        bool speedOk = true;
        for (int k = 0; k <= 40; ++k) {
            T spd = std::hypot(dMat(0, k), dMat(1, k));
            if (!std::isfinite(spd) || spd <= minSpeed) { speedOk = false; break; }
        }
        if (speedOk)
            return CurveSeg<T>(cand);
    }

    return seg;
}

// Convert a hole gsCurveLoop<T> into an ordered CCW sequence of CurveSeg<T>.
template <class T>
inline std::vector<CurveSeg<T>> orientLoopSegments(const gsCurveLoop<T>& loop, int degree, bool wantCCW = true)
{
    const int K = loop.size();
    std::vector<CurveSeg<T>> segs;
    segs.reserve(K);
    for (int i = 0; i < K; ++i)
        segs.emplace_back(loop.curve(i), degree);

    T area2 = T(0);
    std::vector<gsPoint2D<T>> poly;
    poly.reserve(K * 8);
    for (int i = 0; i < K; ++i) {
        for (int s = 0; s < 8; ++s) {
            T u = static_cast<T>(s) / T(8);
            poly.push_back(evalCurvePoint(*segs[i].bsp, u));
        }
    }
    for (size_t i = 0; i < poly.size(); ++i) {
        size_t j = (i + 1) % poly.size();
        area2 += poly[i].x * poly[j].y - poly[j].x * poly[i].y;
    }
    if ((wantCCW && area2 < T(0)) || (!wantCCW && area2 > T(0))) {
        std::reverse(segs.begin(), segs.end());
        for (auto& s : segs) s = s.reversed();
    }
    return segs;
}

template <class T>
inline bool isHoleSpokeClearOfHole(
    const gsPoint2D<T>& holePt, const gsPoint2D<T>& outerPt,
    const std::vector<gsPoint2D<T>>& holePoly)
{
    const int N = static_cast<int>(holePoly.size());
    if (N < 3) return true;
    // Check midpoint + sample points are strictly outside hole interior
    for (int s = 1; s <= 7; ++s) {
        T t = static_cast<T>(s) / T(8);
        gsPoint2D<T> q((T(1) - t) * holePt.x + t * outerPt.x,
                       (T(1) - t) * holePt.y + t * outerPt.y);
        if (pointInPolyStrict(q, holePoly, T(1e-7)))
            return false;
    }
    for (int i = 0; i < N; ++i) {
        if (segProperIntersect(holePt, outerPt, holePoly[i], holePoly[(i + 1) % N]))
            return false;
    }
    return true;
}

// Compute sharp corner turn angles (degrees) at start of each CCW hole segment.
template <class T>
inline std::vector<T> computeLoopVertexTurnDegs(const std::vector<CurveSeg<T>>& segs)
{
    const int K = static_cast<int>(segs.size());
    const T radToDeg = T(180) / T(3.14159265358979323846);
    std::vector<T> turns(K, T(0));
    for (int i = 0; i < K; ++i) {
        const auto& prevBsp = *segs[(i + K - 1) % K].bsp;
        const auto& nextBsp = *segs[i].bsp;
        auto d0 = evalCurveDeriv(prevBsp, T(1));
        auto d1 = evalCurveDeriv(nextBsp, T(0));
        T n0 = std::hypot(d0.x, d0.y), n1 = std::hypot(d1.x, d1.y);
        if (n0 > T(1e-14) && n1 > T(1e-14)) {
            T cr = (d0.x * d1.y - d0.y * d1.x) / (n0 * n1);
            T dt = (d0.x * d1.x + d0.y * d1.y) / (n0 * n1);
            turns[i] = std::abs(std::atan2(cr, dt)) * radToDeg;
        }
    }
    return turns;
}

// Evaluate quality of 4 candidate Coons patches inside a block ring
template <class T>
inline bool evaluateRingPatches(
    const std::vector<std::unique_ptr<gsGeometry<T>>>& patches,
    const std::vector<gsPoint2D<T>>& holePoly,
    T& scoreOut, T& minDetOut, T& maxAngOut,
    std::string* failReason = nullptr)
{
    minDetOut = T(1e9);
    maxAngOut = T(0);
    T minAng = T(180);
    T totalWin = T(0);
    T maxAR = T(1);
    for (size_t pi = 0; pi < patches.size(); ++pi) {
        const auto& p = patches[pi];
        T mnD = 0, mxD = 0, mnA = 0, en = 0;
        evalPatchJacobianAndWinslow(*p, 21, mnD, mxD, mnA, en);
        // Orientation must be single-sign positive (matching validateMultiPatch 21x21 tol=1e-7)
        if (mnD <= T(2e-7)) {
            if (failReason) *failReason = "p=" + std::to_string(pi) + " mnD=" + std::to_string(mnD) + " mxD=" + std::to_string(mxD);
            return false;
        }
        minDetOut = std::min(minDetOut, mnD);
        totalWin += en;

        // Corner angles and chord aspect ratio of patch
        const T radToDeg = T(180) / T(3.14159265358979323846);
        const gsPoint2D<T> corners[4] = {{0,0}, {1,0}, {1,1}, {0,1}};
        gsPoint2D<T> cPos[4];
        gsMatrix<T> pt(2, 1), jac, cVal;
        for (int c = 0; c < 4; ++c) {
            pt(0, 0) = corners[c].x; pt(1, 0) = corners[c].y;
            p->eval_into(pt, cVal);
            cPos[c] = gsPoint2D<T>(cVal(0, 0), cVal(1, 0));
            p->jacobian_into(pt, jac);
            T xu = jac(0, 0), yu = jac(1, 0), xv = jac(0, 1), yv = jac(1, 1);
            // Adjust signs to interior directions along parameter boundaries
            T sx = (corners[c].x > T(0.5)) ? T(-1) : T(1);
            T sy = (corners[c].y > T(0.5)) ? T(-1) : T(1);
            T ax = sx * xu, ay = sx * yu, bx = sy * xv, by = sy * yv;
            T na = std::hypot(ax, ay), nb = std::hypot(bx, by);
            if (na <= T(1e-12) || nb <= T(1e-12)) {
                if (failReason) *failReason = "p=" + std::to_string(pi) + " c=" + std::to_string(c) + " degenEdge";
                return false;
            }
            T cosA = std::max(T(-1), std::min(T(1), (ax * bx + ay * by) / (na * nb)));
            T ang = std::acos(cosA) * radToDeg;
            minAng = std::min(minAng, ang);
            maxAngOut = std::max(maxAngOut, ang);
        }
        T minEdge = T(1e18), maxEdge = T(0);
        for (int e = 0; e < 4; ++e) {
            T el = std::hypot(cPos[(e + 1) % 4].x - cPos[e].x, cPos[(e + 1) % 4].y - cPos[e].y);
            minEdge = std::min(minEdge, el);
            maxEdge = std::max(maxEdge, el);
        }
        if (minEdge <= T(1e-12)) {
            if (failReason) *failReason = "p=" + std::to_string(pi) + " degenChord";
            return false;
        }
        maxAR = std::max(maxAR, maxEdge / minEdge);

        // Check interior points of patch do not intrude into hole
        gsMatrix<T> uv(2, 1), val;
        for (int r = 1; r <= 3; ++r) {
            for (int c = 1; c <= 3; ++c) {
                uv(0, 0) = T(r) / T(4);
                uv(1, 0) = T(c) / T(4);
                p->eval_into(uv, val);
                if (pointInPolyStrict(gsPoint2D<T>(val(0, 0), val(1, 0)), holePoly, T(1e-7))) {
                    if (failReason) *failReason = "p=" + std::to_string(pi) + " interiorInHole";
                    return false;
                }
            }
        }
    }
    if (minAng < T(4.5) || maxAngOut > T(164.5)) {
        if (failReason) *failReason = "ang=[" + std::to_string(minAng) + "," + std::to_string(maxAngOut) + "]";
        return false;
    }
    if (patches.size() > 4 && maxAR > T(30)) {
        if (failReason) *failReason = "maxAR=" + std::to_string(maxAR);
        return false;
    }
    scoreOut = totalWin + T(200) / std::max(minAng, T(1)) + T(200) / std::max(T(180) - maxAngOut, T(1))
             + (minAng < T(12) ? T(1e4) : T(0)) + (minAng < T(8) ? T(1e5) : T(0))
             + (maxAngOut > T(158) ? T(1e4) : T(0)) + (maxAngOut > T(162) ? T(1e5) : T(0))
             + T(5) * std::max(T(0), maxAR - T(12)) + (maxAR > T(20) ? T(5e3) : T(0));
    return true;
}

template <class T>
inline std::vector<CurveSeg<T>> splitSegMulti(const CurveSeg<T>& seg, const std::vector<T>& ts)
{
    std::vector<CurveSeg<T>> out;
    if (ts.empty()) {
        out.push_back(seg);
        return out;
    }
    CurveSeg<T> rem = seg;
    T prevT = T(0);
    for (size_t i = 0; i < ts.size(); ++i) {
        T t = ts[i];
        T localT = (T(1) - prevT > T(1e-14)) ? (t - prevT) / (T(1) - prevT) : T(0.5);
        localT = std::max(T(1e-4), std::min(T(1) - T(1e-4), localT));
        auto sp = rem.splitAtParam(localT);
        out.push_back(sp.first);
        rem = sp.second;
        prevT = t;
    }
    out.push_back(rem);
    return out;
}

template <class T>
struct SeparatorGrid1D {
    static std::vector<T> findClearCuts(const std::vector<std::pair<T, T>>& intervals, T minGap) {
        if (intervals.empty()) return {};
        auto ivals = intervals;
        std::sort(ivals.begin(), ivals.end());
        std::vector<T> cuts;
        T curMax = ivals[0].second;
        for (size_t i = 1; i < ivals.size(); ++i) {
            if (ivals[i].first > curMax + minGap) {
                cuts.push_back(T(0.5) * (curMax + ivals[i].first));
                curMax = ivals[i].second;
            } else {
                curMax = std::max(curMax, ivals[i].second);
            }
        }
        return cuts;
    }

    static int gridMaxItems(const std::vector<T>& xCuts, const std::vector<T>& yCuts,
                            const std::vector<gsPoint2D<T>>& centers) {
        int nx = static_cast<int>(xCuts.size()) + 1;
        int ny = static_cast<int>(yCuts.size()) + 1;
        std::vector<int> counts(nx * ny, 0);
        int mx = 0;
        for (const auto& c : centers) {
            int ix = static_cast<int>(std::upper_bound(xCuts.begin(), xCuts.end(), c.x) - xCuts.begin());
            int iy = static_cast<int>(std::upper_bound(yCuts.begin(), yCuts.end(), c.y) - yCuts.begin());
            mx = std::max(mx, ++counts[iy * nx + ix]);
        }
        return mx;
    }

    static void pruneRedundantCuts(std::vector<T>& xCuts, std::vector<T>& yCuts,
                                   const std::vector<std::pair<T, T>>& xIvals,
                                   const std::vector<std::pair<T, T>>& yIvals,
                                   const std::vector<gsPoint2D<T>>& centers) {
        if (gridMaxItems(xCuts, {}, centers) <= 1 && !xCuts.empty()) {
            yCuts.clear();
        } else if (gridMaxItems({}, yCuts, centers) <= 1 && !yCuts.empty()) {
            xCuts.clear();
        } else if (gridMaxItems(xCuts, yCuts, centers) <= 1 && (xCuts.size() + yCuts.size() > 1)) {
            auto cutMargin = [&](T val, const std::vector<std::pair<T, T>>& ivals) -> T {
                T mn = T(1e18);
                for (const auto& iv : ivals) {
                    mn = std::min(mn, std::min(std::abs(val - iv.first), std::abs(val - iv.second)));
                }
                return mn;
            };
            while (xCuts.size() + yCuts.size() > 1) {
                bool bestIsX = true;
                int bestIdx = -1;
                T smallestM = T(1e18);
                for (size_t i = 0; i < xCuts.size(); ++i) {
                    std::vector<T> xc = xCuts;
                    xc.erase(xc.begin() + static_cast<long>(i));
                    if ((!xc.empty() || !yCuts.empty()) && gridMaxItems(xc, yCuts, centers) <= 1) {
                        T m = cutMargin(xCuts[i], xIvals);
                        if (m < smallestM) { smallestM = m; bestIsX = true; bestIdx = static_cast<int>(i); }
                    }
                }
                for (size_t i = 0; i < yCuts.size(); ++i) {
                    std::vector<T> yc = yCuts;
                    yc.erase(yc.begin() + static_cast<long>(i));
                    if ((!xCuts.empty() || !yc.empty()) && gridMaxItems(xCuts, yc, centers) <= 1) {
                        T m = cutMargin(yCuts[i], yIvals);
                        if (m < smallestM) { smallestM = m; bestIsX = false; bestIdx = static_cast<int>(i); }
                    }
                }
                if (bestIdx < 0) break;
                if (bestIsX) xCuts.erase(xCuts.begin() + bestIdx);
                else         yCuts.erase(yCuts.begin() + bestIdx);
            }
        }
    }
};

// Evaluate exact corner angles (deg) and min(theta, 180-theta) from 4 CCW boundary CurveSegs.
template <class T>
inline void eval4SegCornerAnglesDeg(
    const CurveSeg<T>& c0, const CurveSeg<T>& c1,
    const CurveSeg<T>& c2, const CurveSeg<T>& c3,
    T& minAngOut, T& maxAngOut, T& effMinOut)
{
    const CurveSeg<T>* cs[4] = {&c0, &c1, &c2, &c3};
    const T radToDeg = T(180) / T(3.14159265358979323846);
    minAngOut = T(360);
    maxAngOut = T(0);
    for (int k = 0; k < 4; ++k) {
        const auto& cOut = *cs[k];
        const auto& cIn  = *cs[(k + 3) % 4];
        gsPoint2D<T> d0 = evalCurveDeriv(*cOut.bsp, T(0));
        gsPoint2D<T> d1 = evalCurveDeriv(*cIn.bsp,  T(1));
        T n0 = std::hypot(d0.x, d0.y), n1 = std::hypot(d1.x, d1.y);
        if (n0 <= T(1e-14) || n1 <= T(1e-14)) {
            minAngOut = T(0); maxAngOut = T(360); effMinOut = T(0); return;
        }
        gsPoint2D<T> tOut(d0.x / n0, d0.y / n0);
        gsPoint2D<T> tBack(-d1.x / n1, -d1.y / n1);
        T cr = tOut.x * tBack.y - tOut.y * tBack.x;
        T dt = tOut.x * tBack.x + tOut.y * tBack.y;
        T ang = std::atan2(cr, dt) * radToDeg;
        if (ang <= T(0)) ang += T(360);
        minAngOut = std::min(minAngOut, ang);
        maxAngOut = std::max(maxAngOut, ang);
    }
    effMinOut = std::min(minAngOut, T(180) - maxAngOut);
}

// Curved-tangent-aware 1-to-3 triangle center selection maximizing min(theta, 180-theta)
template <class T>
inline bool pickOptimalTri1to3CenterCurved(
    const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C,
    const CurveSeg<T>& e01a, const CurveSeg<T>& e01b,
    const CurveSeg<T>& e12a, const CurveSeg<T>& e12b,
    const CurveSeg<T>& e20a, const CurveSeg<T>& e20b,
    bool isBnd01, bool isBnd12, bool isBnd20,
    gsPoint2D<T>& outO)
{
    const gsPoint2D<T> m01 = e01a.p1(), m12 = e12a.p1(), m20 = e20a.p1();
    if (!isBnd01 && !isBnd12 && !isBnd20)
        return pickOptimalTri1to3Center(A, B, C, m01, m12, m20, outO);

    gsPoint2D<T> O_inc;
    T lsum = 0;
    std::vector<gsPoint2D<T>> cands = generateTri1to3CenterCandidates(A, B, C, m01, m12, m20, &O_inc, &lsum);

    auto unitTan = [&](const CurveSeg<T>& seg, T u, bool flip) -> gsPoint2D<T> {
        gsPoint2D<T> d = evalCurveDeriv(*seg.bsp, u);
        T nm = std::hypot(d.x, d.y);
        if (nm <= T(1e-14)) return gsPoint2D<T>(0, 0);
        T sgn = flip ? T(-1) : T(1);
        return gsPoint2D<T>(sgn * d.x / nm, sgn * d.y / nm);
    };

    const gsPoint2D<T> tA0 = unitTan(e01a, T(0), false), tA1 = unitTan(e20b, T(1), true);
    const gsPoint2D<T> tB0 = unitTan(e12a, T(0), false), tB1 = unitTan(e01b, T(1), true);
    const gsPoint2D<T> tC0 = unitTan(e20a, T(0), false), tC1 = unitTan(e12b, T(1), true);
    const gsPoint2D<T> tM01_in = unitTan(e01a, T(1), true), tM01_out = unitTan(e01b, T(0), false);
    const gsPoint2D<T> tM12_in = unitTan(e12a, T(1), true), tM12_out = unitTan(e12b, T(0), false);
    const gsPoint2D<T> tM20_in = unitTan(e20a, T(1), true), tM20_out = unitTan(e20b, T(0), false);
    T avgH = lsum / T(3);
    auto addNormalShoots = [&](const gsPoint2D<T>& mPt, const gsPoint2D<T>& tOut) {
        if (std::hypot(tOut.x, tOut.y) <= T(1e-12)) return;
        gsPoint2D<T> nrm(-tOut.y, tOut.x);
        for (T alpha : {T(0.18), T(0.30), T(0.45)}) {
            gsPoint2D<T> pN(mPt.x + alpha * avgH * nrm.x, mPt.y + alpha * avgH * nrm.y);
            cands.push_back(pN);
            cands.emplace_back(T(0.5) * (pN.x + O_inc.x), T(0.5) * (pN.y + O_inc.y));
        }
    };
    if (isBnd01) addNormalShoots(m01, tM01_out);
    if (isBnd12) addNormalShoots(m12, tM12_out);
    if (isBnd20) addNormalShoots(m20, tM20_out);

    const T radToDeg = T(180) / T(3.14159265358979323846);
    auto angVec = [&](const gsPoint2D<T>& u, const gsPoint2D<T>& v) -> T {
        T nu = std::hypot(u.x, u.y), nv = std::hypot(v.x, v.y);
        if (nu <= T(1e-14) || nv <= T(1e-14)) return T(0);
        T a = std::atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y) * radToDeg;
        if (a <= T(0)) a += T(360);
        return a;
    };
    auto vecDir = [&](const gsPoint2D<T>& P, const gsPoint2D<T>& Q) -> gsPoint2D<T> {
        T dx = Q.x - P.x, dy = Q.y - P.y, nm = std::hypot(dx, dy);
        return (nm > T(1e-14)) ? gsPoint2D<T>(dx / nm, dy / nm) : gsPoint2D<T>(0, 0);
    };

    bool found = false;
    T bestScore = -T(1e9);
    for (const auto& Oc : cands) {
        gsPoint2D<T> q0[4] = {A, m01, Oc, m20};
        gsPoint2D<T> q1[4] = {B, m12, Oc, m01};
        gsPoint2D<T> q2[4] = {C, m20, Oc, m12};
        if (!isStrictlyConvexQuad(q0) || !isStrictlyConvexQuad(q1) || !isStrictlyConvexQuad(q2))
            continue;
        gsPoint2D<T> s01 = vecDir(Oc, m01), ms01(-s01.x, -s01.y);
        gsPoint2D<T> s12 = vecDir(Oc, m12), ms12(-s12.x, -s12.y);
        gsPoint2D<T> s20 = vecDir(Oc, m20), ms20(-s20.x, -s20.y);
        T aVals[12] = {
            angVec(tA0, tA1), angVec(ms01, tM01_in),  angVec(s20, s01), angVec(tM20_out, ms20),
            angVec(tB0, tB1), angVec(ms12, tM12_in),  angVec(s01, s12), angVec(tM01_out, ms01),
            angVec(tC0, tC1), angVec(ms20, tM20_in),  angVec(s12, s20), angVec(tM12_out, ms12)
        };
        T mnA = T(360), mxA = T(0);
        for (T av : aVals) {
            if (av <= T(1e-6) || av >= T(359)) { mnA = T(0); mxA = T(360); break; }
            mnA = std::min(mnA, av);
            mxA = std::max(mxA, av);
        }
        T effMin = std::min(mnA, T(180) - mxA);
        T sc = effMin + T(0.15) * mnA - T(0.15) * mxA;
        if (!found || sc > bestScore) {
            bestScore = sc;
            outO = Oc;
            found = true;
        }
    }
    return found;
}

template <class T>
inline int countDupInterfacePairs(const gsMultiPatch<T>& m)
{
    std::map<std::pair<size_t, size_t>, int> pairCnt;
    for (auto it = m.iBegin(); it != m.iEnd(); ++it) {
        size_t p1 = static_cast<size_t>(it->first().patch);
        size_t p2 = static_cast<size_t>(it->second().patch);
        if (p1 == p2) continue;
        ++pairCnt[{std::min(p1, p2), std::max(p1, p2)}];
    }
    int dups = 0;
    for (const auto& kv : pairCnt)
        if (kv.second >= 2) ++dups;
    return dups;
}

template <class T>
inline void evalMultiPatchAngleBounds(const gsMultiPatch<T>& m, T& outMinA, T& outMaxA)
{
    outMinA = T(360);
    outMaxA = T(0);
    for (size_t p = 0; p < m.nPatches(); ++p) {
        T angs[4], mnA = 0, mxA = 180;
        bool degen = false;
        evalPatchCornerAnglesDeg(m.patch(p), angs, mnA, mxA, degen);
        outMinA = std::min(outMinA, mnA);
        outMaxA = std::max(outMaxA, mxA);
    }
}

template <class T>
inline int repairMultiPatchMicroFolds(gsMultiPatch<T>& m,
                                      bool checkSingleSign21 = false,
                                      std::vector<size_t>* badDetOut = nullptr,
                                      bool* hasSignFlipOut = nullptr)
{
    if (badDetOut) badDetOut->clear();
    if (hasSignFlipOut) *hasSignFlipOut = false;
    int remNeg = 0;
    for (size_t p = 0; p < m.nPatches(); ++p) {
        T d0 = evalPatchMinDetDense(m.patch(p), 49);
        if (d0 <= T(1e-8)) {
            if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&m.patch(p))) {
                gsTensorBSpline<2, T> bk(*tb);
                quickHarmonicPatchRepair(*tb, T(1e-7));
                T d1 = evalPatchMinDetDense(*tb, 49);
                if (d1 < d0) { *tb = bk; d1 = d0; }
                d0 = d1;
            }
        }
        if (badDetOut) {
            const bool singleSign = isPatchDetSingleSign(m.patch(p), 21, T(1e-7));
            if (d0 <= T(1e-8) || (checkSingleSign21 && !singleSign)) ++remNeg;
            if (!singleSign || d0 <= T(1e-8)) {
                badDetOut->push_back(p);
                if (!singleSign && hasSignFlipOut) *hasSignFlipOut = true;
            }
        } else if (checkSingleSign21) {
            if (d0 <= T(1e-8) || !isPatchDetSingleSign(m.patch(p), 21, T(1e-7))) ++remNeg;
        } else {
            if (d0 <= T(1e-8)) ++remNeg;
        }
    }
    return remNeg;
}

} // namespace internal_splitter
} // namespace gismo
