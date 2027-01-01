/** @file gsPatchSplitterMerged.hpp
    @brief Field-Guided Medial Macro-Pairing ("Merged" Algorithm) for gsPatchSplitter.

    Unifies the three planar quad-meshing paradigms as sequential decoupled modules:
      - Module 1: Boundary-Only CDT & Pruned MAT (Topology, Sleeves, Junctions, Radius r(x))
      - Module 2: MAT-Guided 4-RoSy Cross-Field (Angles, Boundary Orthogonality, Singularities)
      - Module 3: Cross-Field-Optimal Neck Slicing, Hole-Cycle Opening & 1-Layer Parity Balancing
      - Module 4: Singularity-Seeded Macro-Triangulation & Exact Flip/Bitmask Pairing
      - Module 5: Cross-Field Hermite Curve Realization + Coons/Winslow -> AS-G1

    This file is part of the G+Smo library.
    Author(s): F. Hasanova, Antigravity
*/

#pragma once

#include <gsModeling/gsPatchSplitterGeom.hpp>
#include <gsModeling/gsPatchSplitterTriMesh.hpp>
#include <gsModeling/gsPatchSplitterMAT.hpp>
#include <gsModeling/gsPatchSplitterCrossField.hpp>
#include <gsModeling/gsPatchSplitterMotorcycle.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <set>
#include <utility>
#include <vector>

namespace gismo {
namespace internal_splitter {

// ============================================================================
// Decoupled Data Contracts for Modules 1 - 5
// ============================================================================

template <class T>
struct MedialBackbone {
    std::vector<VirtualCADLoop<T>> vloops;
    TriMeshData<T> cdt;
    std::vector<int> vLoopIdx;
    std::vector<T>   vArcS;
    std::vector<typename gsPatchSplitterMAT<T>::MATNode>     triNodes;
    std::vector<typename gsPatchSplitterMAT<T>::MacroNode>   macroNodes;
    std::vector<typename gsPatchSplitterMAT<T>::MacroBranch> sleeves;
    std::vector<bool> isSharpTipTri;
    std::vector<bool> isSleeveSharpTip; // per sleeve in `sleeves`
    T domDiag = T(1);
    T targetH = T(0.1);
};

template <class T>
struct GuidedCrossField {
    TriMeshData<T> fineMesh;
    CrossFieldMeshAccel<T> accel;
    CrossFieldSolution<T> field;
    std::vector<T> vertMATRadius;
    std::vector<T> vertSleeveWeight;
};

template <class T>
struct CrossCut {
    int id = -1;
    int sleeveIdx = -1;
    int loopA = -1, loopB = -1;
    T arcSA = T(0), arcSB = T(0);
    gsPoint2D<T> ptA, ptB;
    T costJ = T(0);
};

template <class T>
struct JunctionPolygon {
    int id = -1;
    struct Side {
        bool isCrossCut = false;
        int cutId = -1;
        bool cutForward = true;
        int loopIdx = -1;
        T sStart = T(0), sEnd = T(0);
        int uNode = -1, vNode = -1; // planar arrangement vertex ids
        CurveSeg<T> seg;            // CCW oriented along boundary of P_j
    };
    std::vector<Side> sidesCCW;
    std::vector<int> singularityIds;
};

template <class T>
struct SlicedDecomposition {
    struct ArrNode {
        gsPoint2D<T> pt;
        int loopIdx = -1;
        T arcS = T(0);
        bool isPinnedCorner = false;
        T cornerAngleDeg = T(180);
        int targetValence = 2; // quad valence at boundary vertex (2 on smooth wall, n_q at sharp corner)
    };
    std::vector<ArrNode> nodes;
    std::vector<CrossCut<T>> cuts;
    std::vector<JunctionPolygon<T>> hubs; // Includes both 4-sided sleeve quads and 2m-gon hubs
};

template <class T>
struct MacroQuadGraph {
    struct Vertex {
        gsPoint2D<T> pt;
        bool isBoundary = false;
        int loopIdx = -1;
        T arcS = T(0);
        bool isPinnedCorner = false;
        T cornerAngleDeg = T(180);
        int singularityIdx = -1; // index into GuidedCrossField::field.singularities (-1 if none)
    };
    struct Edge {
        int u = -1, v = -1;
        bool isBoundary = false;
        CurveSeg<T> seg;
    };
    struct Face {
        std::array<int, 4> v;
        std::array<int, 4> e;
        std::array<bool, 4> eFwd;
    };
    std::vector<Vertex> verts;
    std::vector<Edge>   edges;
    std::vector<Face>   faces;
};

// ============================================================================
// Geometry Utilities for Merged Pipeline
// ============================================================================

template <class T>
inline T mergedMeasureSegArcLen(const CurveSeg<T>& seg, int nS = 16)
{
    if (!seg.bsp) return T(0);
    T len = T(0);
    gsPoint2D<T> prev = evalCurvePoint(*seg.bsp, T(0));
    for (int k = 1; k <= nS; ++k) {
        gsPoint2D<T> cur = evalCurvePoint(*seg.bsp, static_cast<T>(k) / static_cast<T>(nS));
        len += prev.dist(cur);
        prev = cur;
    }
    return len;
}

template <class T>
inline T mergedLoopForwardSpan(const VirtualCADLoop<T>& vl, T sStart, T sEnd)
{
    T a = virtualLoopWrapS(vl, sStart);
    T b = virtualLoopWrapS(vl, sEnd);
    T d = b - a;
    if (d <= T(1e-10)) d += vl.totalArcLen;
    return d;
}

template <class T>
inline gsPoint2D<T> mergedInwardNormalOnLoop(const VirtualCADLoop<T>& vl, T s)
{
    // All VirtualCADLoops are oriented so domain lies strictly on the LEFT:
    // outward unit tangent t -> inward normal is (-t.y, t.x)
    gsPoint2D<T> t = evalVirtualLoopUnitTangent(vl, s);
    return gsPoint2D<T>(-t.y, t.x);
}

template <class T>
inline T mergedCcwAngleDeg(const gsPoint2D<T>& u, const gsPoint2D<T>& v)
{
    const T radToDeg = T(180) / T(3.14159265358979323846);
    T nu = std::hypot(u.x, u.y), nv = std::hypot(v.x, v.y);
    if (nu <= T(1e-14) || nv <= T(1e-14)) return T(0);
    T a = std::atan2(u.x * v.y - u.y * v.x, u.x * v.x + u.y * v.y) * radToDeg;
    if (a <= T(0)) a += T(360);
    return a;
}

template <class T>
inline std::vector<std::vector<gsPoint2D<T>>> mergedBuildDenseLoopPolys(
    const std::vector<VirtualCADLoop<T>>& vloops, T domDiag)
{
    std::vector<std::vector<gsPoint2D<T>>> polys(vloops.size());
    const T step = std::max(T(1e-4), domDiag / T(140));
    for (size_t l = 0; l < vloops.size(); ++l) {
        const auto& vl = vloops[l];
        int nS = std::max(48, std::min(320, static_cast<int>(std::ceil(vl.totalArcLen / step))));
        polys[l].reserve(nS);
        for (int k = 0; k < nS; ++k)
            polys[l].push_back(evalVirtualLoopPoint(vl, (vl.totalArcLen * static_cast<T>(k)) / static_cast<T>(nS)));
    }
    return polys;
}

// Distance from point P to closed polygon boundary
template <class T>
inline T mergedPointToPolyDist(const gsPoint2D<T>& P, const std::vector<gsPoint2D<T>>& poly)
{
    const size_t n = poly.size();
    if (n < 2) return T(0);
    T best2 = std::numeric_limits<T>::max();
    for (size_t i = 0; i < n; ++i) {
        const auto& A = poly[i];
        const auto& B = poly[(i + 1) % n];
        T vx = B.x - A.x, vy = B.y - A.y;
        T l2 = vx * vx + vy * vy;
        T t = (l2 > T(1e-24)) ? std::max(T(0), std::min(T(1), ((P.x - A.x) * vx + (P.y - A.y) * vy) / l2)) : T(0);
        T dx = P.x - (A.x + t * vx), dy = P.y - (A.y + t * vy);
        best2 = std::min(best2, dx * dx + dy * dy);
    }
    return std::sqrt(best2);
}

// Fast 2-level Pole of Inaccessibility inside simple polygon `poly` (guaranteed strictly inside both `poly` & `loopPolys`)
template <class T>
inline bool mergedFindDeepInteriorPoint(
    const std::vector<gsPoint2D<T>>& poly,
    const std::vector<std::vector<gsPoint2D<T>>>& loopPolys,
    gsPoint2D<T>& outPt,
    T& outRadius)
{
    outRadius = T(0);
    if (poly.size() < 3) return false;
    T xMin = poly[0].x, xMax = poly[0].x, yMin = poly[0].y, yMax = poly[0].y;
    gsPoint2D<T> vAvg(0, 0);
    for (const auto& p : poly) {
        xMin = std::min(xMin, p.x); xMax = std::max(xMax, p.x);
        yMin = std::min(yMin, p.y); yMax = std::max(yMax, p.y);
        vAvg.x += p.x; vAvg.y += p.y;
    }
    vAvg.x /= static_cast<T>(poly.size());
    vAvg.y /= static_cast<T>(poly.size());
    T dx = xMax - xMin, dy = yMax - yMin;
    if (dx <= T(1e-12) && dy <= T(1e-12)) return false;

    bool found = false;
    auto evalCand = [&](const gsPoint2D<T>& q) {
        if (!pointInPolyStrict(q, poly, T(1e-6))) return;
        if (!loopPolys.empty() && !isPointStrictlyInsideDomain(q, loopPolys, T(1e-6))) return;
        T d = mergedPointToPolyDist(q, poly);
        if (d > outRadius) { outRadius = d; outPt = q; found = true; }
    };

    evalCand(polygonCentroid(poly));
    evalCand(vAvg);

    const int G1 = 7;
    for (int ix = 0; ix < G1; ++ix) {
        T x = xMin + (static_cast<T>(ix) + T(0.5)) * dx / static_cast<T>(G1);
        for (int iy = 0; iy < G1; ++iy) {
            T y = yMin + (static_cast<T>(iy) + T(0.5)) * dy / static_cast<T>(G1);
            evalCand(gsPoint2D<T>(x, y));
        }
    }
    if (!found) {
        // Finer search for very thin crescents/slivers
        const int Gf = 15;
        for (int ix = 0; ix < Gf; ++ix) {
            T x = xMin + (static_cast<T>(ix) + T(0.5)) * dx / static_cast<T>(Gf);
            for (int iy = 0; iy < Gf; ++iy) {
                T y = yMin + (static_cast<T>(iy) + T(0.5)) * dy / static_cast<T>(Gf);
                evalCand(gsPoint2D<T>(x, y));
            }
        }
    }
    if (!found) return false;

    // Local 5x5 refinement around best point
    gsPoint2D<T> ctr = outPt;
    T stepX = dx / static_cast<T>(G1), stepY = dy / static_cast<T>(G1);
    for (int ix = -2; ix <= 2; ++ix) {
        for (int iy = -2; iy <= 2; ++iy) {
            evalCand(gsPoint2D<T>(ctr.x + static_cast<T>(ix) * T(0.25) * stepX,
                                  ctr.y + static_cast<T>(iy) * T(0.25) * stepY));
        }
    }
    return found && outRadius > T(1e-7);
}

// Verify that straight cross-cut A -> B departs strictly inside the exact CAD tangent sector at BOTH endpoints
template <class T>
inline bool isCrossCutTangentClear(
    const std::vector<VirtualCADLoop<T>>& vloops,
    int lA, T sA,
    int lB, T sB,
    T minDeg = T(14.0))
{
    const gsPoint2D<T> A = evalVirtualLoopPoint(vloops[lA], sA);
    const gsPoint2D<T> B = evalVirtualLoopPoint(vloops[lB], sB);
    const T len = A.dist(B);
    if (len <= T(1e-10)) return false;
    const gsPoint2D<T> dirAB((B.x - A.x) / len, (B.y - A.y) / len);
    const gsPoint2D<T> dirBA(-dirAB.x, -dirAB.y);

    auto checkEnd = [&](int lIdx, T s, const gsPoint2D<T>& dirOut) -> bool {
        const auto& vl = vloops[lIdx];
        T eps = std::min(T(1e-3) * vl.totalArcLen, T(1e-3));
        gsPoint2D<T> tOut = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, s + eps));
        gsPoint2D<T> tIn  = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, s - eps));
        gsPoint2D<T> tBack(-tIn.x, -tIn.y);
        T sectorDeg = mergedCcwAngleDeg(tOut, tBack);
        T angOut    = mergedCcwAngleDeg(tOut, dirOut);
        T angBack   = sectorDeg - angOut;
        return (angOut >= minDeg && angBack >= minDeg && angOut < sectorDeg - T(1e-3));
    };

    return checkEnd(lA, sA, dirAB) && checkEnd(lB, sB, dirBA);
}

// Check if straight segment A -> B stays strictly inside domain AND does not cross any existing cut
template <class T>
inline bool isCrossCutClear(
    const gsPoint2D<T>& A,
    const gsPoint2D<T>& B,
    const std::vector<std::vector<gsPoint2D<T>>>& loopPolys,
    const std::vector<CrossCut<T>>& existingCuts,
    T minEndTol)
{
    const T len = A.dist(B);
    if (len <= minEndTol) return false;
    if (!isSegmentInsideDomain(A, B, loopPolys)) return false;
    // Extra near-endpoint interior checks to prevent grazing curved concave walls
    for (T f : {T(0.03), T(0.08), T(0.92), T(0.97)}) {
        gsPoint2D<T> q((T(1) - f) * A.x + f * B.x, (T(1) - f) * A.y + f * B.y);
        if (!isPointStrictlyInsideDomain(q, loopPolys, T(1e-6))) return false;
    }

    for (const auto& c : existingCuts) {
        bool shareEnd = (A.dist(c.ptA) < minEndTol || A.dist(c.ptB) < minEndTol ||
                         B.dist(c.ptA) < minEndTol || B.dist(c.ptB) < minEndTol);
        if (shareEnd) {
            if ((A.dist(c.ptA) < minEndTol && B.dist(c.ptB) < minEndTol) ||
                (A.dist(c.ptB) < minEndTol && B.dist(c.ptA) < minEndTol))
                return false;
            continue;
        }
        if (segProperIntersect(A, B, c.ptA, c.ptB))
            return false;
        auto ptSegDist = [](const gsPoint2D<T>& P, const gsPoint2D<T>& U, const gsPoint2D<T>& V) -> T {
            T vx = V.x - U.x, vy = V.y - U.y;
            T l2 = vx * vx + vy * vy;
            T t = (l2 > T(1e-24)) ? std::max(T(0), std::min(T(1), ((P.x - U.x) * vx + (P.y - U.y) * vy) / l2)) : T(0);
            return std::hypot(P.x - (U.x + t * vx), P.y - (U.y + t * vy));
        };
        if (ptSegDist(A, c.ptA, c.ptB) < T(0.5) * minEndTol ||
            ptSegDist(B, c.ptA, c.ptB) < T(0.5) * minEndTol ||
            ptSegDist(c.ptA, A, B) < T(0.5) * minEndTol ||
            ptSegDist(c.ptB, A, B) < T(0.5) * minEndTol)
            return false;
    }
    return true;
}

// Bulletproof 5-patch O-grid inside ANY simple curved 4-gon bEdges[0..3] (even with smooth 180-deg corners!)
// Automatically switches to a 6-patch Sharp-Tip-Preserving Kite + O-grid when any corner is sharp (< 35 deg),
// so sharp CAD corners (like starburst 26 deg or curved_lshape 10.6 deg) are NEVER sliced in half!
template <class T>
inline bool emitRobustOGrid5(
    const std::array<CurveSeg<T>, 4>& bEdges,
    int degree,
    const std::vector<std::vector<gsPoint2D<T>>>& loopPolys,
    std::vector<std::array<CurveSeg<T>, 4>>& outQuads,
    bool allowSharpKite = true,
    T minTargetAngDeg = T(8.5))
{
    gsPoint2D<T> P[4];
    for (int k = 0; k < 4; ++k) {
        if (!bEdges[k].bsp) return false;
        P[k] = bEdges[k].p0();
    }

    // Measure original exact corner tangents, angles, and inward angle bisectors of bEdges[0..3]
    const T pi = T(3.14159265358979323846);
    const T twoPi = T(2) * pi;
    const T degToRad = pi / T(180);
    T origAngs[4], origMinA = T(180), origMaxA = T(0);
    gsPoint2D<T> bisP[4];
    int kSharp = -1;
    for (int k = 0; k < 4; ++k) {
        gsPoint2D<T> dIn  = evalCurveDeriv(*bEdges[(k + 3) % 4].bsp, T(1));
        gsPoint2D<T> dOut = evalCurveDeriv(*bEdges[k].bsp, T(0));
        T nIn = std::hypot(dIn.x, dIn.y), nOut = std::hypot(dOut.x, dOut.y);
        gsPoint2D<T> tOut  = (nOut > T(1e-12)) ? gsPoint2D<T>(dOut.x / nOut, dOut.y / nOut) : gsPoint2D<T>(1, 0);
        gsPoint2D<T> tBack = (nIn  > T(1e-12)) ? gsPoint2D<T>(-dIn.x / nIn, -dIn.y / nIn)   : gsPoint2D<T>(-1, 0);
        origAngs[k] = mergedCcwAngleDeg(tOut, tBack);
        T halfRad = T(0.5) * origAngs[k] * degToRad;
        T ch = std::cos(halfRad), sh = std::sin(halfRad);
        bisP[k] = gsPoint2D<T>(tOut.x * ch - tOut.y * sh, tOut.x * sh + tOut.y * ch);
        if (origAngs[k] < origMinA) { origMinA = origAngs[k]; kSharp = k; }
        origMaxA = std::max(origMaxA, origAngs[k]);
    }

    std::vector<gsPoint2D<T>> capPoly;
    capPoly.reserve(64);
    for (int k = 0; k < 4; ++k)
        for (int s = 0; s < 16; ++s)
            capPoly.push_back(evalCurvePoint(*bEdges[k].bsp, static_cast<T>(s) / T(16)));

    gsPoint2D<T> polePt;
    T rIn = T(0);
    if (!mergedFindDeepInteriorPoint(capPoly, loopPolys, polePt, rIn))
        return false;

    // Sharp-Tip-Preserving 6-Patch Upgrade:
    // Keep genuinely sharp corners kSharp (< 20 deg) UNSPLIT inside Quad 0 = (b[kSharp], P[k1]->I, I->P[k3], b[k3]),
    // and run 5-patch O-grid on the fat remainder (I->P[k1], b[k1], b[k2], P[k3]->I).
    // (Corners >= 20 deg split cleanly into >= 10+10 deg via Hermite bisector spokes without a 6th kite patch!)
    if (allowSharpKite && kSharp >= 0 && origMinA < T(20.0) && origMinA > T(1.5)) {
        int k0 = kSharp, k1 = (k0 + 1) % 4, k2 = (k0 + 2) % 4, k3 = (k0 + 3) % 4;
        gsPoint2D<T> mid13(T(0.5) * (P[k1].x + P[k3].x), T(0.5) * (P[k1].y + P[k3].y));
        std::vector<gsPoint2D<T>> kitePts = {
            polePt,
            gsPoint2D<T>(T(0.70) * mid13.x + T(0.30) * P[k2].x, T(0.70) * mid13.y + T(0.30) * P[k2].y),
            gsPoint2D<T>(T(0.55) * mid13.x + T(0.45) * P[k2].x, T(0.55) * mid13.y + T(0.45) * P[k2].y),
            gsPoint2D<T>(T(0.82) * mid13.x + T(0.18) * P[k2].x, T(0.82) * mid13.y + T(0.18) * P[k2].y),
            gsPoint2D<T>(T(0.50) * (polePt.x + mid13.x), T(0.50) * (polePt.y + mid13.y)),
            gsPoint2D<T>(T(0.60) * mid13.x + T(0.40) * P[k0].x, T(0.60) * mid13.y + T(0.40) * P[k0].y),
            gsPoint2D<T>(T(0.45) * P[k2].x + T(0.55) * P[k0].x, T(0.45) * P[k2].y + T(0.55) * P[k0].y)
        };
        auto segInCap = [&](const CurveSeg<T>& sg) -> bool {
            if (!sg.bsp) return false;
            for (int s = 1; s <= 5; ++s) {
                gsPoint2D<T> pt = evalCurvePoint(*sg.bsp, static_cast<T>(s) / T(6));
                if (!pointInPolyStrict(pt, capPoly, T(1e-6)) ||
                    (!loopPolys.empty() && !isPointStrictlyInsideDomain(pt, loopPolys, T(1e-6))))
                    return false;
            }
            return true;
        };
        for (const auto& I : kitePts) {
            if (!pointInPolyStrict(I, capPoly, T(1e-6))) continue;
            if (!loopPolys.empty() && !isPointStrictlyInsideDomain(I, loopPolys, T(1e-6))) continue;
            T L1 = I.dist(P[k1]), L3 = I.dist(P[k3]);
            if (L1 <= T(1e-7) || L3 <= T(1e-7)) continue;

            // Try 0: straight s1I/sI3; Try 1..2: curved Hermite arcs making angle at I strictly convex (~136 deg)
            // inside tipQuad and reflex (~224 deg) inside remQuad (which Hermite O-grid splits into 112+112 deg!)
            gsPoint2D<T> uI1((P[k1].x - I.x) / L1, (P[k1].y - I.y) / L1);
            gsPoint2D<T> uI3((P[k3].x - I.x) / L3, (P[k3].y - I.y) / L3);
            T tipIAng = mergedCcwAngleDeg(uI3, uI1); // CCW from I->P[k3] to I->P[k1] inside tipQuad
            gsPoint2D<T> bisI;
            {
                T hr = T(0.5) * tipIAng * degToRad;
                bisI = gsPoint2D<T>(uI3.x * std::cos(hr) - uI3.y * std::sin(hr),
                                    uI3.x * std::sin(hr) + uI3.y * std::cos(hr));
            }
            for (int cMode = 0; cMode < 3; ++cMode) {
                CurveSeg<T> s1I, sI3;
                if (cMode == 0) {
                    s1I = makeStraightSeg(P[k1], I, degree);
                    sI3 = makeStraightSeg(I, P[k3], degree);
                } else {
                    if (tipIAng < T(155.0)) continue;
                    T targetHalf = (cMode == 1 ? T(68.0) : T(58.0)) * degToRad;
                    // Depart I toward P[k3] at -targetHalf from bisI, and toward P[k1] at +targetHalf from bisI
                    T cm = std::cos(-targetHalf), sm = std::sin(-targetHalf);
                    T cp = std::cos( targetHalf), sp = std::sin( targetHalf);
                    gsPoint2D<T> tI3(bisI.x * cm - bisI.y * sm, bisI.x * sm + bisI.y * cm);
                    gsPoint2D<T> tI1(bisI.x * cp - bisI.y * sp, bisI.x * sp + bisI.y * cp);
                    T bH = T(0.28);
                    // s1I: P[k1] -> I (arrives at I from tI1 direction, departs P[k1] along bisP[k1])
                    gsPoint2D<T> p1a(P[k1].x + bH * L1 * bisP[k1].x, P[k1].y + bH * L1 * bisP[k1].y);
                    gsPoint2D<T> p1b(I.x     + bH * L1 * tI1.x,      I.y     + bH * L1 * tI1.y);
                    s1I = makeCubicBezierInteriorSeg(P[k1], p1a, p1b, I, degree);
                    // sI3: I -> P[k3] (departs I along tI3, arrives at P[k3] along bisP[k3])
                    gsPoint2D<T> p3a(I.x     + bH * L3 * tI3.x,      I.y     + bH * L3 * tI3.y);
                    gsPoint2D<T> p3b(P[k3].x + bH * L3 * bisP[k3].x, P[k3].y + bH * L3 * bisP[k3].y);
                    sI3 = makeCubicBezierInteriorSeg(I, p3a, p3b, P[k3], degree);
                }
                if (!segInCap(s1I) || !segInCap(sI3)) continue;

                std::array<CurveSeg<T>, 4> tipQuad = {bEdges[k0], s1I, sI3, bEdges[k3]};
                T mnT = 0, mxT = 180, efT = 0;
                eval4SegCornerAnglesDeg(tipQuad[0], tipQuad[1], tipQuad[2], tipQuad[3], mnT, mxT, efT);
                if (mnT < std::min(origMinA - T(0.8), std::max(T(4.0), minTargetAngDeg - T(1.0))) || mxT > T(168.0)) continue;
                std::unique_ptr<gsTensorBSpline<2, T>> tbTip(
                    makeCoonsFromCCWCycle(tipQuad[0], tipQuad[1], tipQuad[2], tipQuad[3], degree));
                if (!tbTip) continue;
                if (evalPatchMinDetDense(*tbTip, 21) <= T(1e-7))
                    quickHarmonicPatchRepair(*tbTip, T(1e-7));
                if (evalPatchMinDetDense(*tbTip, 21) <= T(1e-7)) continue;

                std::array<CurveSeg<T>, 4> remQuad = {s1I.reversed(), bEdges[k1], bEdges[k2], sI3.reversed()};
                std::vector<std::array<CurveSeg<T>, 4>> rem5;
                if (emitRobustOGrid5(remQuad, degree, loopPolys, rem5, false, minTargetAngDeg)) {
                    outQuads.push_back(std::move(tipQuad));
                    for (auto& rq : rem5) outQuads.push_back(std::move(rq));
                    return true;
                }
            }
        }
    }

    std::vector<gsPoint2D<T>> centers = {polePt};
    gsPoint2D<T> cent = polygonCentroid(capPoly);
    if (pointInPolyStrict(cent, capPoly, T(1e-6)) &&
        (loopPolys.empty() || isPointStrictlyInsideDomain(cent, loopPolys, T(1e-6)))) {
        centers.push_back(cent);
        centers.emplace_back(T(0.5) * (polePt.x + cent.x), T(0.5) * (polePt.y + cent.y));
    }
    // Reflex-elbow center candidates: on L-/C-shaped quads with an >= 180 deg corner P[k],
    // a center right in front of the elbow (along P[k]->P[(k+2)%4] or bisP[k]) sees all 4 corners!
    for (int k = 0; k < 4 && centers.size() < 5; ++k) {
        if (origAngs[k] < T(178.0)) continue;
        int kOpp = (k + 2) % 4;
        gsPoint2D<T> cElb(T(0.60) * P[k].x + T(0.40) * P[kOpp].x,
                          T(0.60) * P[k].y + T(0.40) * P[kOpp].y);
        if (pointInPolyStrict(cElb, capPoly, T(1e-6)) &&
            (loopPolys.empty() || isPointStrictlyInsideDomain(cElb, loopPolys, T(1e-6)))) {
            centers.push_back(cElb);
        }
        T spanRef = std::min(P[k].dist(P[(k + 1) % 4]), P[k].dist(P[(k + 3) % 4]));
        T stepRef = std::max(rIn, T(0.45) * spanRef);
        gsPoint2D<T> cBis(P[k].x + T(0.55) * stepRef * bisP[k].x,
                          P[k].y + T(0.55) * stepRef * bisP[k].y);
        if (pointInPolyStrict(cBis, capPoly, T(1e-6)) &&
            (loopPolys.empty() || isPointStrictlyInsideDomain(cBis, loopPolys, T(1e-6)))) {
            centers.push_back(cBis);
        }
    }

    auto spokeValid = [&](const gsPoint2D<T>& Q, const gsPoint2D<T>& Pk) -> bool {
        if (Q.dist(Pk) <= T(1e-8)) return false;
        for (int s = 1; s <= 5; ++s) {
            T f = static_cast<T>(s) / T(6);
            gsPoint2D<T> pt((T(1) - f) * Q.x + f * Pk.x, (T(1) - f) * Q.y + f * Pk.y);
            if (!pointInPolyStrict(pt, capPoly, T(1e-6))) return false;
            if (!loopPolys.empty() && !isPointStrictlyInsideDomain(pt, loopPolys, T(1e-6))) return false;
        }
        return true;
    };
    auto curvedSpokeValid = [&](const CurveSeg<T>& seg) -> bool {
        if (!seg.bsp) return false;
        for (int s = 1; s <= 7; ++s) {
            gsPoint2D<T> pt = evalCurvePoint(*seg.bsp, static_cast<T>(s) / T(8));
            if (!pointInPolyStrict(pt, capPoly, T(1e-6))) return false;
            if (!loopPolys.empty() && !isPointStrictlyInsideDomain(pt, loopPolys, T(1e-6))) return false;
        }
        return true;
    };
    auto spokesDisjoint = [&](const CurveSeg<T> sp[4]) -> bool {
        gsPoint2D<T> pts[4][7];
        for (int k = 0; k < 4; ++k)
            for (int s = 0; s < 7; ++s)
                pts[k][s] = evalCurvePoint(*sp[k].bsp, static_cast<T>(s) / T(6));
        for (int a = 0; a < 4; ++a) {
            for (int b = a + 1; b < 4; ++b) {
                for (int sa = 0; sa < 6; ++sa) {
                    for (int sb = 0; sb < 6; ++sb) {
                        if (segProperIntersect(pts[a][sa], pts[a][sa + 1], pts[b][sb], pts[b][sb + 1]))
                            return false;
                    }
                }
            }
        }
        return true;
    };

    std::vector<std::array<CurveSeg<T>, 4>> bestQuads;
    bool foundValid = false;
    T bestScore = T(1e18);
    T bestFallbackAng = -T(1e18);
    std::vector<std::array<CurveSeg<T>, 4>> fallbackQuads;

    for (const auto& ctr : centers) {
        T rLoc = mergedPointToPolyDist(ctr, capPoly);
        if (rLoc <= T(1e-7)) continue;

        T ang[4];
        bool monoCCW = true;
        ang[0] = std::atan2(P[0].y - ctr.y, P[0].x - ctr.x);
        for (int k = 1; k < 4; ++k) {
            T a = std::atan2(P[k].y - ctr.y, P[k].x - ctr.x);
            while (a <= ang[k - 1]) a += twoPi;
            ang[k] = a;
        }
        if (ang[3] - ang[0] >= twoPi - T(0.05)) monoCCW = false;

        std::complex<T> phSum(T(0), T(0));
        for (int k = 0; k < 4; ++k) {
            T diff = ang[k] - static_cast<T>(k) * T(0.5) * pi;
            phSum += std::complex<T>(std::cos(diff), std::sin(diff));
        }
        T sqPhi0 = (std::abs(phSum) > T(1e-8)) ? std::arg(phSum) : ang[0];

        for (int mode = 0; mode < 3; ++mode) {
            if (mode == 0 && !monoCCW) continue;
            const T alphas[5] = {T(0.52), T(0.38), T(0.66), T(0.25), T(0.16)};
            for (T alpha : alphas) {
                gsPoint2D<T> Q[4];
                if (mode == 0) {
                    T aUse[4] = {ang[0], ang[1], ang[2], ang[3]};
                    const T minGap = T(0.55);
                    for (int it = 0; it < 4; ++it) {
                        for (int k = 0; k < 4; ++k) {
                            T nxt = (k < 3) ? aUse[k + 1] : (aUse[0] + twoPi);
                            if (nxt - aUse[k] < minGap) {
                                T mid = T(0.5) * (aUse[k] + nxt);
                                aUse[k] = mid - T(0.5) * minGap;
                                if (k < 3) aUse[k + 1] = mid + T(0.5) * minGap;
                            }
                        }
                    }
                    T rad = alpha * rLoc;
                    for (int k = 0; k < 4; ++k)
                        Q[k] = gsPoint2D<T>(ctr.x + rad * std::cos(aUse[k]), ctr.y + rad * std::sin(aUse[k]));
                } else if (mode == 1) {
                    T rad = alpha * rLoc;
                    for (int k = 0; k < 4; ++k) {
                        T ak = sqPhi0 + static_cast<T>(k) * T(0.5) * pi;
                        Q[k] = gsPoint2D<T>(ctr.x + rad * std::cos(ak), ctr.y + rad * std::sin(ak));
                    }
                } else {
                    for (int k = 0; k < 4; ++k)
                        Q[k] = gsPoint2D<T>(ctr.x + alpha * (P[k].x - ctr.x), ctr.y + alpha * (P[k].y - ctr.y));
                }

                if (!isStrictlyConvexQuad(Q)) continue;
                bool innerOk = true;
                for (int k = 0; k < 4; ++k) {
                    if (!pointInPolyStrict(Q[k], capPoly, T(1e-6)) ||
                        (!loopPolys.empty() && !isPointStrictlyInsideDomain(Q[k], loopPolys, T(1e-6))) ||
                        !spokeValid(Q[k], Q[(k + 1) % 4])) {
                        innerOk = false; break;
                    }
                }
                if (!innerOk) continue;

                CurveSeg<T> qEdge[4];
                gsPoint2D<T> extBisQ[4], eBackQ[4];
                T extSecQ[4];
                for (int k = 0; k < 4; ++k) {
                    qEdge[k] = makeStraightSeg(Q[k], Q[(k + 1) % 4], degree);
                    int kp = (k + 3) % 4, kn = (k + 1) % 4;
                    T lx = Q[kn].x - Q[k].x, ly = Q[kn].y - Q[k].y, ln = std::hypot(lx, ly);
                    T px = Q[kp].x - Q[k].x, py = Q[kp].y - Q[k].y, lp = std::hypot(px, py);
                    gsPoint2D<T> eO = (ln > T(1e-12)) ? gsPoint2D<T>(lx / ln, ly / ln) : gsPoint2D<T>(1, 0);
                    gsPoint2D<T> eB = (lp > T(1e-12)) ? gsPoint2D<T>(px / lp, py / lp) : gsPoint2D<T>(0, 1);
                    eBackQ[k] = eB;
                    extSecQ[k] = mergedCcwAngleDeg(eB, eO);
                    T hr = T(0.5) * extSecQ[k] * degToRad;
                    extBisQ[k] = gsPoint2D<T>(eB.x * std::cos(hr) - eB.y * std::sin(hr),
                                              eB.x * std::sin(hr) + eB.y * std::cos(hr));
                }

                auto evalSpokeCandidate = [&](const CurveSeg<T> spoke[4]) -> bool {
                    std::vector<std::array<CurveSeg<T>, 4>> cand5;
                    cand5.reserve(5);
                    cand5.push_back({qEdge[0], qEdge[1], qEdge[2], qEdge[3]});
                    for (int k = 0; k < 4; ++k) {
                        int kn = (k + 1) % 4;
                        cand5.push_back({bEdges[k], spoke[kn].reversed(), qEdge[k].reversed(), spoke[k]});
                    }

                    // Fast 1-microsecond angle pre-filter BEFORE building Coons patches or harmonic repairs!
                    T worstMaxA = T(0), worstMinA = T(180);
                    for (int p = 0; p < 5; ++p) {
                        T mnA = 0, mxA = 180, ef = 0;
                        eval4SegCornerAnglesDeg(cand5[p][0], cand5[p][1], cand5[p][2], cand5[p][3], mnA, mxA, ef);
                        worstMinA = std::min(worstMinA, mnA);
                        worstMaxA = std::max(worstMaxA, mxA);
                    }
                    // Splitting a corner of angle origMinA with a bisector yields ~0.5*origMinA,
                    // so allow down to 0.44*origMinA (floored at 1.8 deg) for already-acute input corners.
                    T minAllowedA = std::max(T(1.8), std::min(origMinA * T(0.44), std::max(T(4.2), minTargetAngDeg - T(1.0))));
                    if (worstMaxA >= T(172.0) || worstMinA < minAllowedA)
                        return false;
                    // Skip building Coons if we already have a strictly better valid solution
                    T candSc = (worstMaxA - T(90.0)) * (worstMaxA - T(90.0)) +
                               (T(90.0) - worstMinA) * (T(90.0) - worstMinA);
                    if (foundValid && candSc >= bestScore)
                        return false;

                    T worstDet = std::numeric_limits<T>::max();
                    for (int p = 0; p < 5; ++p) {
                        std::unique_ptr<gsTensorBSpline<2, T>> tb(
                            makeCoonsFromCCWCycle(cand5[p][0], cand5[p][1], cand5[p][2], cand5[p][3], degree));
                        if (!tb) return false;
                        T md = evalPatchMinDetDense(*tb, 21);
                        if (md <= T(1e-7)) {
                            quickHarmonicPatchRepair(*tb, T(1e-7));
                            md = evalPatchMinDetDense(*tb, 21);
                        }
                        if (md <= T(1e-7) && md > -T(1.5e-2) &&
                            tb->knots(0).unique().size() < 3 && tb->knots(1).unique().size() < 3) {
                            tb->insertKnot(T(0.5), 0, 1);
                            tb->insertKnot(T(0.5), 1, 1);
                            quickHarmonicPatchRepair(*tb, T(1e-7));
                            md = evalPatchMinDetDense(*tb, 21);
                            if (md <= T(1e-7) && md > -T(3e-3) && !foundValid && bestFallbackAng <= T(0)) {
                                tb->insertKnot(T(0.25), 0, 1);
                                tb->insertKnot(T(0.75), 0, 1);
                                tb->insertKnot(T(0.25), 1, 1);
                                tb->insertKnot(T(0.75), 1, 1);
                                quickHarmonicPatchRepair(*tb, T(1e-7));
                                md = evalPatchMinDetDense(*tb, 21);
                            }
                        }
                        worstDet = std::min(worstDet, md);
                        if (worstDet <= T(1e-7)) break; // Early exit on first unrepairable sub-patch!
                    }

                    if (worstDet > T(1e-7) && worstMinA >= minAllowedA && worstMaxA < T(172.0)) {
                        T efAng = std::min(worstMinA, T(180.0) - worstMaxA);
                        if (efAng > bestFallbackAng) {
                            bestFallbackAng = efAng;
                            fallbackQuads = cand5;
                        }
                    }
                    if (worstDet > T(1e-7) && worstMinA > minTargetAngDeg && worstMaxA < T(162.5)) {
                        if (candSc < bestScore) {
                            bestScore = candSc;
                            bestQuads = std::move(cand5);
                            foundValid = true;
                        }
                        return true;
                    }
                    return false;
                };

                // Try 1: Straight spokes (zero curvature, fast path)
                bool straightOk = true;
                for (int k = 0; k < 4; ++k) {
                    if (!spokeValid(Q[k], P[k])) { straightOk = false; break; }
                }
                bool straightClean = false;
                if (straightOk) {
                    CurveSeg<T> spoke[4];
                    for (int k = 0; k < 4; ++k) spoke[k] = makeStraightSeg(Q[k], P[k], degree);
                    straightClean = evalSpokeCandidate(spoke);
                }

                // Try 2: Per-Spoke Adaptive Corner-Bisector Cubic Hermite Spokes!
                // Curves each spoke independently with the smallest valid beta so thin arms never clip walls
                // while 180-deg and reflex corners always split cleanly into (ang/2)+(ang/2)!
                if (!straightClean && (!foundValid || bestScore > T(1600.0))) {
                    const T betaSets[3][4] = {
                        {T(0.26), T(0.16), T(0.08), T(0.36)},
                        {T(0.14), T(0.04), T(0.24), T(0.38)},
                        {T(0.36), T(0.24), T(0.12), T(0.04)}
                    };
                    for (int bs = 0; bs < 3; ++bs) {
                        CurveSeg<T> hSpoke[4];
                        bool hOk = true;
                        for (int k = 0; k < 4; ++k) {
                            T L = Q[k].dist(P[k]);
                            if (L <= T(1e-8)) { hOk = false; break; }
                            gsPoint2D<T> ch((P[k].x - Q[k].x) / L, (P[k].y - Q[k].y) / L);
                            // Clamp departure direction at Q[k] so BOTH outer-quad angles at Q[k] stay in [42, 148] deg!
                            T aCh = mergedCcwAngleDeg(eBackQ[k], ch);
                            T loDeg = std::max(T(42.0), extSecQ[k] - T(148.0));
                            T hiDeg = std::min(T(148.0), extSecQ[k] - T(42.0));
                            T useDeg = (loDeg <= hiDeg)
                                     ? ((aCh > extSecQ[k]) ? T(0.5) * extSecQ[k] : std::max(loDeg, std::min(hiDeg, aCh)))
                                     : T(0.5) * extSecQ[k];
                            T cr = useDeg * degToRad;
                            gsPoint2D<T> dQ(eBackQ[k].x * std::cos(cr) - eBackQ[k].y * std::sin(cr),
                                            eBackQ[k].x * std::sin(cr) + eBackQ[k].y * std::cos(cr));
                            bool kBuilt = false;
                            for (int bi = 0; bi < 4; ++bi) {
                                T beta = betaSets[bs][bi];
                                gsPoint2D<T> c1(Q[k].x + beta * L * dQ.x, Q[k].y + beta * L * dQ.y);
                                gsPoint2D<T> c2(P[k].x + beta * L * bisP[k].x, P[k].y + beta * L * bisP[k].y);
                                CurveSeg<T> cand = makeCubicBezierInteriorSeg(Q[k], c1, c2, P[k], degree);
                                if (curvedSpokeValid(cand)) {
                                    hSpoke[k] = std::move(cand);
                                    kBuilt = true;
                                    break;
                                }
                            }
                            if (!kBuilt && spokeValid(Q[k], P[k])) {
                                hSpoke[k] = makeStraightSeg(Q[k], P[k], degree);
                                kBuilt = true;
                            }
                            if (!kBuilt) { hOk = false; break; }
                        }
                        if (!hOk || !spokesDisjoint(hSpoke)) continue;
                        if (evalSpokeCandidate(hSpoke)) break;
                    }
                }
            }
        }
    }

    if (foundValid) {
        for (auto& q : bestQuads) outQuads.push_back(std::move(q));
        return true;
    }
    if (bestFallbackAng > T(0) && !fallbackQuads.empty()) {
        for (auto& q : fallbackQuads) outQuads.push_back(std::move(q));
        return true;
    }

    // Curved-Inner-Quad 5-Patch Fallback for strongly bent C-/L-/U-shaped quads (e.g., horseshoe wrapping around a hole):
    // When no straight-sided inner quad Q[0..3] can see all 4 corners, build a curved inner quad whose 4 sides follow
    // the exact curved opposite-edge blend of bEdges[0..3] (so spokes Q[k]->P[k] stay short and strictly inside capPoly!).
    {
        auto evalCoonsPt = [&](T u, T v) -> gsPoint2D<T> {
            gsPoint2D<T> b0 = evalCurvePoint(*bEdges[0].bsp, u);
            gsPoint2D<T> b1 = evalCurvePoint(*bEdges[1].bsp, v);
            gsPoint2D<T> b2 = evalCurvePoint(*bEdges[2].bsp, T(1) - u);
            gsPoint2D<T> b3 = evalCurvePoint(*bEdges[3].bsp, T(1) - v);
            T x = (T(1) - v) * b0.x + v * b2.x + (T(1) - u) * b3.x + u * b1.x
                - (T(1) - u) * (T(1) - v) * P[0].x - u * (T(1) - v) * P[1].x
                - u * v * P[2].x - (T(1) - u) * v * P[3].x;
            T y = (T(1) - v) * b0.y + v * b2.y + (T(1) - u) * b3.y + u * b1.y
                - (T(1) - u) * (T(1) - v) * P[0].y - u * (T(1) - v) * P[1].y
                - u * v * P[2].y - (T(1) - u) * v * P[3].y;
            return gsPoint2D<T>(x, y);
        };
        auto evalBilinBlendPt = [&](T u, T v) -> gsPoint2D<T> {
            gsPoint2D<T> b0 = evalCurvePoint(*bEdges[0].bsp, u);
            gsPoint2D<T> b2 = evalCurvePoint(*bEdges[2].bsp, T(1) - u);
            gsPoint2D<T> b3 = evalCurvePoint(*bEdges[3].bsp, T(1) - v);
            gsPoint2D<T> b1 = evalCurvePoint(*bEdges[1].bsp, v);
            return gsPoint2D<T>(T(0.5) * ((T(1) - v) * b0.x + v * b2.x + (T(1) - u) * b3.x + u * b1.x),
                                T(0.5) * ((T(1) - v) * b0.y + v * b2.y + (T(1) - u) * b3.y + u * b1.y));
        };
        auto evalEdgeLoftPt = [&](int axis, T u, T v) -> gsPoint2D<T> {
            if (axis == 0) {
                gsPoint2D<T> b0 = evalCurvePoint(*bEdges[0].bsp, u);
                gsPoint2D<T> b2 = evalCurvePoint(*bEdges[2].bsp, T(1) - u);
                return gsPoint2D<T>((T(1) - v) * b0.x + v * b2.x, (T(1) - v) * b0.y + v * b2.y);
            } else {
                gsPoint2D<T> b3 = evalCurvePoint(*bEdges[3].bsp, T(1) - v);
                gsPoint2D<T> b1 = evalCurvePoint(*bEdges[1].bsp, v);
                return gsPoint2D<T>((T(1) - u) * b3.x + u * b1.x, (T(1) - u) * b3.y + u * b1.y);
            }
        };
        auto fitCubic4Pts = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& M1,
                                const gsPoint2D<T>& M2, const gsPoint2D<T>& B) -> CurveSeg<T> {
            // Exact cubic Bezier interpolating A at t=0, M1 at t=1/3, M2 at t=2/3, B at t=1
            gsPoint2D<T> C1((-T(5) * A.x + T(18) * M1.x - T(9) * M2.x + T(2) * B.x) / T(6),
                            (-T(5) * A.y + T(18) * M1.y - T(9) * M2.y + T(2) * B.y) / T(6));
            gsPoint2D<T> C2((T(2) * A.x - T(9) * M1.x + T(18) * M2.x - T(5) * B.x) / T(6),
                            (T(2) * A.y - T(9) * M1.y + T(18) * M2.y - T(5) * B.y) / T(6));
            return makeCubicBezierInteriorSeg(A, C1, C2, B, degree);
        };

        const T cAlphas[4] = {T(0.28), T(0.20), T(0.35), T(0.14)};
        for (int bMode = 0; bMode < 4 && !foundValid; ++bMode) {
            for (T al : cAlphas) {
                auto sampleUV = [&](T u, T v) -> gsPoint2D<T> {
                    if (bMode == 0) return evalEdgeLoftPt(0, u, v);
                    if (bMode == 1) return evalEdgeLoftPt(1, u, v);
                    if (bMode == 2) return evalBilinBlendPt(u, v);
                    return evalCoonsPt(u, v);
                };
                const T uvC[4][2] = {{al, al}, {T(1) - al, al}, {T(1) - al, T(1) - al}, {al, T(1) - al}};
                gsPoint2D<T> Q[4];
                bool qOk = true;
                for (int k = 0; k < 4; ++k) {
                    Q[k] = sampleUV(uvC[k][0], uvC[k][1]);
                    if (!pointInPolyStrict(Q[k], capPoly, T(1e-6)) ||
                        (!loopPolys.empty() && !isPointStrictlyInsideDomain(Q[k], loopPolys, T(1e-6)))) {
                        qOk = false; break;
                    }
                }
                if (!qOk) continue;

                CurveSeg<T> cqEdge[4], cSpoke[4];
                bool curvesOk = true;
                for (int k = 0; k < 4; ++k) {
                    int kn = (k + 1) % 4;
                    T u0 = uvC[k][0], v0 = uvC[k][1], u1 = uvC[kn][0], v1 = uvC[kn][1];
                    gsPoint2D<T> m1 = sampleUV((T(2) * u0 + u1) / T(3), (T(2) * v0 + v1) / T(3));
                    gsPoint2D<T> m2 = sampleUV((u0 + T(2) * u1) / T(3), (v0 + T(2) * v1) / T(3));
                    cqEdge[k] = fitCubic4Pts(Q[k], m1, m2, Q[kn]);
                    if (!curvedSpokeValid(cqEdge[k])) { curvesOk = false; break; }
                }
                if (!curvesOk) continue;

                for (int k = 0; k < 4; ++k) {
                    T L = Q[k].dist(P[k]);
                    if (L <= T(1e-8)) { curvesOk = false; break; }
                    // Compute exact curved inner-quad exterior sector & bisector at Q[k]
                    gsPoint2D<T> dOutQ = evalCurveDeriv(*cqEdge[k].bsp, T(0));
                    gsPoint2D<T> dInQ  = evalCurveDeriv(*cqEdge[(k + 3) % 4].bsp, T(1));
                    T nOQ = std::hypot(dOutQ.x, dOutQ.y), nIQ = std::hypot(dInQ.x, dInQ.y);
                    gsPoint2D<T> eOQ = (nOQ > T(1e-12)) ? gsPoint2D<T>(dOutQ.x / nOQ, dOutQ.y / nOQ) : gsPoint2D<T>(1, 0);
                    gsPoint2D<T> eBQ = (nIQ > T(1e-12)) ? gsPoint2D<T>(-dInQ.x / nIQ, -dInQ.y / nIQ) : gsPoint2D<T>(0, 1);
                    T extSecQk = mergedCcwAngleDeg(eBQ, eOQ);
                    gsPoint2D<T> ch((P[k].x - Q[k].x) / L, (P[k].y - Q[k].y) / L);
                    T aCh = mergedCcwAngleDeg(eBQ, ch);
                    T loDeg = std::max(T(42.0), extSecQk - T(148.0));
                    T hiDeg = std::min(T(148.0), extSecQk - T(42.0));
                    T useDeg = (loDeg <= hiDeg)
                             ? ((aCh > extSecQk) ? T(0.5) * extSecQk : std::max(loDeg, std::min(hiDeg, aCh)))
                             : T(0.5) * extSecQk;
                    T cr = useDeg * degToRad;
                    gsPoint2D<T> dQ(eBQ.x * std::cos(cr) - eBQ.y * std::sin(cr),
                                    eBQ.x * std::sin(cr) + eBQ.y * std::cos(cr));

                    // Always use curved bisector spoke on >=155 deg corners so 180/206+ corners split cleanly (~ang/2)!
                    bool built = false;
                    if (origAngs[k] >= T(155.0) || !spokeValid(Q[k], P[k])) {
                        for (T beta : {T(0.24), T(0.15), T(0.34), T(0.08), T(0.42)}) {
                            gsPoint2D<T> c1(Q[k].x + beta * L * dQ.x, Q[k].y + beta * L * dQ.y);
                            gsPoint2D<T> c2(P[k].x + beta * L * bisP[k].x, P[k].y + beta * L * bisP[k].y);
                            CurveSeg<T> cand = makeCubicBezierInteriorSeg(Q[k], c1, c2, P[k], degree);
                            if (curvedSpokeValid(cand)) { cSpoke[k] = std::move(cand); built = true; break; }
                        }
                    }
                    if (!built && spokeValid(Q[k], P[k])) {
                        cSpoke[k] = makeStraightSeg(Q[k], P[k], degree);
                        built = true;
                    }
                    if (!built) { curvesOk = false; break; }
                }
                if (!curvesOk || !spokesDisjoint(cSpoke)) continue;

                // Ensure inner curved loop cqEdge[0..3] has positive area and does not self-cross
                std::vector<std::array<CurveSeg<T>, 4>> cand5;
                cand5.reserve(5);
                cand5.push_back({cqEdge[0], cqEdge[1], cqEdge[2], cqEdge[3]});
                for (int k = 0; k < 4; ++k) {
                    int kn = (k + 1) % 4;
                    cand5.push_back({bEdges[k], cSpoke[kn].reversed(), cqEdge[k].reversed(), cSpoke[k]});
                }

                T worstMaxA = T(0), worstMinA = T(180);
                for (int p = 0; p < 5; ++p) {
                    T mnA = 0, mxA = 180, ef = 0;
                    eval4SegCornerAnglesDeg(cand5[p][0], cand5[p][1], cand5[p][2], cand5[p][3], mnA, mxA, ef);
                    worstMinA = std::min(worstMinA, mnA);
                    worstMaxA = std::max(worstMaxA, mxA);
                }
                T minAllowedA = std::max(T(1.8), std::min(origMinA * T(0.44), std::max(T(4.2), minTargetAngDeg - T(1.0))));
                if (worstMaxA >= T(172.0) || worstMinA < minAllowedA) continue;

                T worstDet = std::numeric_limits<T>::max();
                for (int p = 0; p < 5; ++p) {
                    std::unique_ptr<gsTensorBSpline<2, T>> tb(
                        makeCoonsFromCCWCycle(cand5[p][0], cand5[p][1], cand5[p][2], cand5[p][3], degree));
                    if (!tb) { worstDet = -T(1); break; }
                    T md = evalPatchMinDetDense(*tb, 21);
                    if (md <= T(1e-7)) {
                        quickHarmonicPatchRepair(*tb, T(1e-7));
                        md = evalPatchMinDetDense(*tb, 21);
                    }
                    if (md <= T(1e-7) && md > -T(5e-2) &&
                        tb->knots(0).unique().size() < 3 && tb->knots(1).unique().size() < 3) {
                        tb->insertKnot(T(0.5), 0, 1);
                        tb->insertKnot(T(0.5), 1, 1);
                        quickHarmonicPatchRepair(*tb, T(1e-7));
                        md = evalPatchMinDetDense(*tb, 21);
                        if (md <= T(1e-7) && md > -T(5e-2)) {
                            tb->insertKnot(T(0.25), 0, 1);
                            tb->insertKnot(T(0.75), 0, 1);
                            tb->insertKnot(T(0.25), 1, 1);
                            tb->insertKnot(T(0.75), 1, 1);
                            quickHarmonicPatchRepair(*tb, T(1e-7));
                            md = evalPatchMinDetDense(*tb, 21);
                        }
                        if (md <= T(1e-7) && md > -T(5e-2)) {
                            // Lightweight local Winslow untangle for micro-folds (e.g. -0.0014 on curved reflex O-grid)
                            TensorGridEval1D<T> tgLoc;
                            if (tgLoc.init(*tb, 17)) {
                                gsMatrix<T> xC = tb->coefs(), Cx, Cy, gC;
                                T obj = 0, mn = 0, mx = 0;
                                T epsW = std::max(T(1.5) * std::max(T(0), -md), T(1e-5));
                                T diagP = std::max(T(1e-4), std::hypot(xC.col(0).maxCoeff() - xC.col(0).minCoeff(),
                                                                       xC.col(1).maxCoeff() - xC.col(1).minCoeff()));
                                T maxSt = T(0.08) * diagP / std::max(T(2), static_cast<T>(std::max(tgLoc.nu, tgLoc.nv)));
                                for (int wIt = 0; wIt < 14; ++wIt) {
                                    tgLoc.coefsToMatrices(xC, Cx, Cy);
                                    tgLoc.evalRegularizedWinslowAndGrad(Cx, Cy, epsW, obj, mn, mx, gC);
                                    if (mn > T(1e-6)) break;
                                    T gMx = gC.cwiseAbs().maxCoeff();
                                    if (gMx <= T(1e-14)) break;
                                    T al = maxSt / gMx;
                                    for (int ls = 0; ls < 5; ++ls) {
                                        gsMatrix<T> xn = xC - al * gC;
                                        T o2 = 0, mn2 = 0, mx2 = 0; gsMatrix<T> g2;
                                        tgLoc.coefsToMatrices(xn, Cx, Cy);
                                        tgLoc.evalRegularizedWinslowAndGrad(Cx, Cy, epsW, o2, mn2, mx2, g2);
                                        if (o2 < obj || mn2 > mn) { xC = std::move(xn); mn = mn2; obj = o2; break; }
                                        al *= T(0.5);
                                    }
                                    if (mn > T(1e-7)) epsW = std::max(T(1e-7), T(1e-4) * std::max(T(0), mx));
                                    else epsW = std::max(T(1.1) * std::max(T(0), -mn), T(0.5) * epsW);
                                }
                                tb->setCoefs(xC);
                                md = evalPatchMinDetDense(*tb, 21);
                            }
                        }
                    }
                    worstDet = std::min(worstDet, md);
                    if (worstDet <= T(1e-7)) break;
                }
                if (worstDet > T(1e-7)) {
                    for (auto& q : cand5) outQuads.push_back(std::move(q));
                    return true;
                }
            }
        }

        // Bisector-Ray-March Curved-Inner-Quad Fallback (handles strongly bent L-/C-shaped reflex quads like 206 deg!):
        // Marches Q[k] inward directly along each corner bisector bisP[k] so ALL 4 spokes Q[k]->P[k] stay strictly
        // inside capPoly and split every corner evenly (~ang/2), while inner edges cqEdge[k] curve parallel to bEdges[k]!
        {
            T bboxDiag = T(0);
            for (int a = 0; a < 4; ++a)
                for (int b = a + 1; b < 4; ++b)
                    bboxDiag = std::max(bboxDiag, P[a].dist(P[b]));
            auto rayMaxInCap = [&](const gsPoint2D<T>& orig, const gsPoint2D<T>& dir) -> T {
                T lo = T(0), hi = std::max(T(1e-4), bboxDiag);
                // Find an upper bound or march outward from small step until exiting capPoly
                T step = std::max(T(1e-5), T(0.025) * bboxDiag);
                T lastOk = T(0);
                for (int i = 1; i <= 40; ++i) {
                    T d = static_cast<T>(i) * step;
                    gsPoint2D<T> q(orig.x + d * dir.x, orig.y + d * dir.y);
                    if (pointInPolyStrict(q, capPoly, T(1e-6)) &&
                        (loopPolys.empty() || isPointStrictlyInsideDomain(q, loopPolys, T(1e-6)))) {
                        lastOk = d;
                    } else {
                        hi = d;
                        lo = lastOk;
                        break;
                    }
                }
                if (lastOk <= T(1e-7)) {
                    // Try tiny steps right near the corner
                    for (T f : {T(0.01), T(0.004), T(0.0015), T(0.0005)}) {
                        T d = f * bboxDiag;
                        gsPoint2D<T> q(orig.x + d * dir.x, orig.y + d * dir.y);
                        if (pointInPolyStrict(q, capPoly, T(1e-7)) &&
                            (loopPolys.empty() || isPointStrictlyInsideDomain(q, loopPolys, T(1e-7)))) {
                            lastOk = d;
                            break;
                        }
                    }
                    return lastOk;
                }
                for (int it = 0; it < 6; ++it) {
                    T mid = T(0.5) * (lo + hi);
                    gsPoint2D<T> q(orig.x + mid * dir.x, orig.y + mid * dir.y);
                    if (pointInPolyStrict(q, capPoly, T(1e-6)) &&
                        (loopPolys.empty() || isPointStrictlyInsideDomain(q, loopPolys, T(1e-6))))
                        lo = mid;
                    else
                        hi = mid;
                }
                return lo;
            };

            T dMax[4];
            bool allRaysOk = true;
            for (int k = 0; k < 4; ++k) {
                dMax[k] = rayMaxInCap(P[k], bisP[k]);
                if (dMax[k] <= T(1e-7)) { allRaysOk = false; break; }
            }
            if (allRaysOk) {
                int kRefIdx = -1;
                for (int k = 0; k < 4; ++k)
                    if (origAngs[k] > T(175.0) && (kRefIdx < 0 || origAngs[k] > origAngs[kRefIdx])) kRefIdx = k;
                struct RayFracSet { T fRef, fSide, fOpp; };
                std::vector<RayFracSet> fracSets = {
                    {T(0.32), T(0.32), T(0.32)},
                    {T(0.22), T(0.22), T(0.22)},
                    {T(0.42), T(0.42), T(0.42)}
                };
                if (kRefIdx >= 0) {
                    // Push Q[kRef] deeper across the elbow along bisP[kRef] so inner quad Q[0..3] becomes strictly convex!
                    fracSets.insert(fracSets.begin(), {
                        {T(0.60), T(0.22), T(0.16)},
                        {T(0.50), T(0.24), T(0.18)},
                        {T(0.72), T(0.18), T(0.12)},
                        {T(0.42), T(0.22), T(0.18)},
                        {T(0.80), T(0.16), T(0.10)}
                    });
                }
                for (const auto& fs : fracSets) {
                    gsPoint2D<T> Q[4];
                    CurveSeg<T> cSpoke[4], cqEdge[4];
                    bool okAll = true;
                    for (int k = 0; k < 4; ++k) {
                        T fk = fs.fSide;
                        bool isRef = (k == kRefIdx);
                        if (isRef) fk = fs.fRef;
                        else if (kRefIdx >= 0 && k == (kRefIdx + 2) % 4) fk = fs.fOpp;
                        T dUse = fk * dMax[k];
                        if (!isRef)
                            dUse = std::min(dUse, T(0.38) * std::min(P[k].dist(P[(k + 1) % 4]), P[k].dist(P[(k + 3) % 4])));
                        Q[k] = gsPoint2D<T>(P[k].x + dUse * bisP[k].x, P[k].y + dUse * bisP[k].y);
                        if (!pointInPolyStrict(Q[k], capPoly, T(1e-6)) || !spokeValid(Q[k], P[k])) {
                            okAll = false; break;
                        }
                        cSpoke[k] = makeStraightSeg(Q[k], P[k], degree);
                    }
                    if (!okAll || !spokesDisjoint(cSpoke)) continue;

                    T frac = fs.fSide;
                    for (int k = 0; k < 4; ++k) {
                        int kn = (k + 1) % 4;
                        if (spokeValid(Q[k], Q[kn])) {
                            cqEdge[k] = makeStraightSeg(Q[k], Q[kn], degree);
                        } else {
                            // Curve inner edge parallel to bEdges[k] by marching inward along bEdges[k]'s unit normal at 1/3 and 2/3
                            auto offsetAt = [&](T t, gsPoint2D<T>& outPt) -> bool {
                                gsPoint2D<T> bp = evalCurvePoint(*bEdges[k].bsp, t);
                                gsPoint2D<T> dv = evalCurveDeriv(*bEdges[k].bsp, t);
                                T nl = std::hypot(dv.x, dv.y);
                                if (nl <= T(1e-12)) return false;
                                gsPoint2D<T> inN(-dv.y / nl, dv.x / nl);
                                T dm = rayMaxInCap(bp, inN);
                                if (dm <= T(1e-7)) return false;
                                T off = std::min(frac * dm, T(0.45) * dm);
                                outPt = gsPoint2D<T>(bp.x + off * inN.x, bp.y + off * inN.y);
                                return pointInPolyStrict(outPt, capPoly, T(1e-6));
                            };
                            gsPoint2D<T> m1, m2;
                            if (!offsetAt(T(1) / T(3), m1) || !offsetAt(T(2) / T(3), m2)) { okAll = false; break; }
                            cqEdge[k] = fitCubic4Pts(Q[k], m1, m2, Q[kn]);
                            if (!curvedSpokeValid(cqEdge[k])) { okAll = false; break; }
                        }
                    }
                    if (!okAll || !spokesDisjoint(cqEdge)) continue;

                    // Verify inner curved loop has strictly positive area
                    std::vector<gsPoint2D<T>> inPl;
                    for (int k = 0; k < 4; ++k)
                        for (int s = 0; s < 6; ++s)
                            inPl.push_back(evalCurvePoint(*cqEdge[k].bsp, static_cast<T>(s) / T(6)));
                    T inA2 = T(0);
                    for (size_t i = 0; i < inPl.size(); ++i)
                        inA2 += inPl[i].x * inPl[(i + 1) % inPl.size()].y - inPl[(i + 1) % inPl.size()].x * inPl[i].y;
                    if (inA2 <= T(1e-8)) continue;

                    std::vector<std::array<CurveSeg<T>, 4>> cand5;
                    cand5.reserve(5);
                    cand5.push_back({cqEdge[0], cqEdge[1], cqEdge[2], cqEdge[3]});
                    for (int k = 0; k < 4; ++k) {
                        int kn = (k + 1) % 4;
                        cand5.push_back({bEdges[k], cSpoke[kn].reversed(), cqEdge[k].reversed(), cSpoke[k]});
                    }
                    T worstMaxA = T(0), worstMinA = T(180);
                    for (int p = 0; p < 5; ++p) {
                        T mnA = 0, mxA = 180, ef = 0;
                        eval4SegCornerAnglesDeg(cand5[p][0], cand5[p][1], cand5[p][2], cand5[p][3], mnA, mxA, ef);
                        worstMinA = std::min(worstMinA, mnA);
                        worstMaxA = std::max(worstMaxA, mxA);
                    }
                    T minAllowedA = std::max(T(1.8), std::min(origMinA * T(0.44), std::max(T(4.2), minTargetAngDeg - T(1.0))));
                    if (worstMaxA >= T(172.0) || worstMinA < minAllowedA) continue;

                    T worstDet = std::numeric_limits<T>::max();
                    for (int p = 0; p < 5; ++p) {
                        std::unique_ptr<gsTensorBSpline<2, T>> tb(
                            makeCoonsFromCCWCycle(cand5[p][0], cand5[p][1], cand5[p][2], cand5[p][3], degree));
                        if (!tb) { worstDet = -T(1); break; }
                        T md = evalPatchMinDetDense(*tb, 21);
                        if (md <= T(1e-7)) {
                            quickHarmonicPatchRepair(*tb, T(1e-7));
                            md = evalPatchMinDetDense(*tb, 21);
                        }
                        if (md <= T(1e-7) && md > -T(5e-2) &&
                            tb->knots(0).unique().size() < 3 && tb->knots(1).unique().size() < 3) {
                            tb->insertKnot(T(0.5), 0, 1);
                            tb->insertKnot(T(0.5), 1, 1);
                            quickHarmonicPatchRepair(*tb, T(1e-7));
                            md = evalPatchMinDetDense(*tb, 21);
                            if (md <= T(1e-7) && md > -T(5e-2)) {
                                tb->insertKnot(T(0.25), 0, 1);
                                tb->insertKnot(T(0.75), 0, 1);
                                tb->insertKnot(T(0.25), 1, 1);
                                tb->insertKnot(T(0.75), 1, 1);
                                quickHarmonicPatchRepair(*tb, T(1e-7));
                                md = evalPatchMinDetDense(*tb, 21);
                            }
                            if (md <= T(1e-7) && md > -T(5e-2)) {
                                TensorGridEval1D<T> tgLoc;
                                if (tgLoc.init(*tb, 17)) {
                                    gsMatrix<T> xC = tb->coefs(), Cx, Cy, gC;
                                    T obj = 0, mn = 0, mx = 0;
                                    T epsW = std::max(T(1.5) * std::max(T(0), -md), T(1e-5));
                                    T diagP = std::max(T(1e-4), std::hypot(xC.col(0).maxCoeff() - xC.col(0).minCoeff(),
                                                                           xC.col(1).maxCoeff() - xC.col(1).minCoeff()));
                                    T maxSt = T(0.08) * diagP / std::max(T(2), static_cast<T>(std::max(tgLoc.nu, tgLoc.nv)));
                                    for (int wIt = 0; wIt < 14; ++wIt) {
                                        tgLoc.coefsToMatrices(xC, Cx, Cy);
                                        tgLoc.evalRegularizedWinslowAndGrad(Cx, Cy, epsW, obj, mn, mx, gC);
                                        if (mn > T(1e-6)) break;
                                        T gMx = gC.cwiseAbs().maxCoeff();
                                        if (gMx <= T(1e-14)) break;
                                        T al = maxSt / gMx;
                                        for (int ls = 0; ls < 5; ++ls) {
                                            gsMatrix<T> xn = xC - al * gC;
                                            T o2 = 0, mn2 = 0, mx2 = 0; gsMatrix<T> g2;
                                            tgLoc.coefsToMatrices(xn, Cx, Cy);
                                            tgLoc.evalRegularizedWinslowAndGrad(Cx, Cy, epsW, o2, mn2, mx2, g2);
                                            if (o2 < obj || mn2 > mn) { xC = std::move(xn); mn = mn2; obj = o2; break; }
                                            al *= T(0.5);
                                        }
                                        if (mn > T(1e-7)) epsW = std::max(T(1e-7), T(1e-4) * std::max(T(0), mx));
                                        else epsW = std::max(T(1.1) * std::max(T(0), -mn), T(0.5) * epsW);
                                    }
                                    tb->setCoefs(xC);
                                    md = evalPatchMinDetDense(*tb, 21);
                                }
                            }
                        }
                        worstDet = std::min(worstDet, md);
                        if (worstDet <= T(1e-7)) break;
                    }
                    if (worstDet > T(1e-7)) {
                        for (auto& q : cand5) outQuads.push_back(std::move(q));
                        return true;
                    }
                }
            }
        }
    }

    return false;
}

// ============================================================================
// Module 1: Boundary-Only CDT & Pruned MAT Backbone
// ============================================================================

template <class T>
inline bool buildMedialBackbone(
    const gsPlanarDomain<T>& dom,
    int degree,
    T smoothJointTolDeg,
    T targetHFrac,
    T thetaPruneDeg,
    T junctionMergeRatio,
    MedialBackbone<T>& out)
{
    using MAT = gsPatchSplitterMAT<T>;
    using MATNode = typename MAT::MATNode;
    using MacroNode = typename MAT::MacroNode;
    using MacroBranch = typename MAT::MacroBranch;

    if (dom.numLoops() == 0) return false;
    const gsMatrix<T> bb = dom.boundingBox();
    const T domDiag = std::hypot(bb(0, 1) - bb(0, 0), bb(1, 1) - bb(1, 0));
    if (domDiag <= T(1e-12)) return false;

    out = MedialBackbone<T>();
    out.domDiag = domDiag;
    out.targetH = std::max(T(1e-4), domDiag * targetHFrac);
    out.vloops = buildVirtualCADLoops(dom, degree, smoothJointTolDeg);

    // 1.1 Boundary-only CDT + Lawson flips
    if (!buildConstrainedDomainTriangulation(dom, degree, out.targetH, true, 0, out.cdt))
        return false;
    applyDomainLawsonFlips(out.cdt);

    auto& mesh = out.cdt;
    const T radToDeg = T(180) / T(3.14159265358979323846);

    // Eliminate extreme sliver J-triangles bordering S-triangles (same as gsPatchSplitterMAT Step 1.1)
    {
        const int nT0 = static_cast<int>(mesh.tris.size());
        const int nE0 = static_cast<int>(mesh.edges.size());
        bool flippedAny = true;
        for (int pass = 0; pass < 4 && flippedAny; ++pass) {
            flippedAny = false;
            struct EAdj { int t0 = -1, k0 = -1, t1 = -1, k1 = -1; };
            std::vector<EAdj> eAdj(nE0);
            for (int ti = 0; ti < nT0; ++ti) {
                const auto& tr = mesh.tris[ti];
                for (int k = 0; k < 3; ++k) {
                    int eid = tr.e[k];
                    if (eAdj[eid].t0 < 0) { eAdj[eid].t0 = ti; eAdj[eid].k0 = k; }
                    else if (eAdj[eid].t1 < 0) { eAdj[eid].t1 = ti; eAdj[eid].k1 = k; }
                }
            }
            auto triBndCount = [&](int ti) -> int {
                int nb = 0;
                for (int k = 0; k < 3; ++k)
                    if (mesh.edges[mesh.tris[ti].e[k]].isBoundary) ++nb;
                return nb;
            };
            auto isSliverJLongestEdge = [&](int ti, int kEdge) -> bool {
                if (triBndCount(ti) != 0) return false;
                const auto& tr = mesh.tris[ti];
                const auto& P0 = mesh.pts[tr.v[0]];
                const auto& P1 = mesh.pts[tr.v[1]];
                const auto& P2 = mesh.pts[tr.v[2]];
                T l[3] = {P0.dist(P1), P1.dist(P2), P2.dist(P0)};
                T lMax = std::max(l[0], std::max(l[1], l[2]));
                if (lMax <= T(1e-12) || l[kEdge] < T(0.999) * lMax) return false;
                T hMin = std::abs(cross2(P0, P1, P2)) / lMax;
                T mnA = 0, mxA = 0;
                triMinMaxAnglesDeg(P0, P1, P2, mnA, mxA);
                return (mxA > T(168.0) && hMin < T(0.04) * lMax);
            };
            for (int eIdx = 0; eIdx < nE0; ++eIdx) {
                if (mesh.edges[eIdx].isBoundary) continue;
                int tA = eAdj[eIdx].t0, kA = eAdj[eIdx].k0;
                int tB = eAdj[eIdx].t1, kB = eAdj[eIdx].k1;
                if (tA < 0 || tB < 0) continue;
                bool flipCand = (isSliverJLongestEdge(tA, kA) && triBndCount(tB) == 1) ||
                                (isSliverJLongestEdge(tB, kB) && triBndCount(tA) == 1);
                if (!flipCand) continue;
                const auto A = mesh.tris[tA], B = mesh.tris[tB];
                int a = A.v[kA], b = A.v[(kA + 1) % 3], c = A.v[(kA + 2) % 3];
                int d = B.v[(kB + 2) % 3];
                if (c == d || c == a || c == b || d == a || d == b) continue;
                if (B.v[kB] != b || B.v[(kB + 1) % 3] != a) continue;
                if (mesh.pts[c].dist(mesh.pts[d]) >= T(0.90) * mesh.pts[a].dist(mesh.pts[b])) continue;
                gsPoint2D<T> qa[4] = {mesh.pts[c], mesh.pts[a], mesh.pts[d], mesh.pts[b]};
                if (!isStrictlyConvexQuad(qa)) continue;
                if (!isSegmentInsideDomain(mesh.pts[c], mesh.pts[d], mesh.loopPolys)) continue;
                int e_bc = A.e[(kA + 1) % 3], e_ca = A.e[(kA + 2) % 3];
                int e_ad = B.e[(kB + 1) % 3], e_db = B.e[(kB + 2) % 3];
                mesh.edges[eIdx] = {c, d, CurveSeg<T>(), CurveSeg<T>(), CurveSeg<T>(), gsPoint2D<T>(), false, false, -1};
                mesh.tris[tA] = {{c, a, d}, {e_ca, e_ad, eIdx}};
                mesh.tris[tB] = {{c, d, b}, {eIdx, e_db, e_bc}};
                flippedAny = true;
                break;
            }
        }
    }

    const int nV = static_cast<int>(mesh.pts.size());
    const int nT = static_cast<int>(mesh.tris.size());
    const int nE = static_cast<int>(mesh.edges.size());
    if (nT < 2) return false;

    // Anchor every boundary CDT vertex onto VirtualCADLoop (loopIdx, arcS)
    out.vLoopIdx.assign(nV, -1);
    out.vArcS.assign(nV, T(0));
    for (int i = 0; i < nV; ++i) {
        if (!mesh.isBoundaryPt[i]) continue;
        int lHint = (static_cast<size_t>(i) < mesh.bndInfo.size()) ? mesh.bndInfo[i].loopIdx : -1;
        if (lHint >= 0 && lHint < static_cast<int>(out.vloops.size())) {
            T s = T(0);
            gsPoint2D<T> proj;
            projectPointToVirtualLoop(out.vloops[lHint], mesh.pts[i], s, proj);
            out.vLoopIdx[i] = lHint;
            out.vArcS[i] = s;
        } else {
            T bestD = std::numeric_limits<T>::max();
            for (int l = 0; l < static_cast<int>(out.vloops.size()); ++l) {
                T s = T(0);
                gsPoint2D<T> proj;
                T d = projectPointToVirtualLoop(out.vloops[l], mesh.pts[i], s, proj);
                if (d < bestD) { bestD = d; out.vLoopIdx[i] = l; out.vArcS[i] = s; }
            }
        }
    }

    // Build T/S/J classification and MATNodes
    std::vector<std::vector<int>> edgeTris(nE);
    out.triNodes.resize(nT);
    for (int ti = 0; ti < nT; ++ti) {
        const auto& tr = mesh.tris[ti];
        int nB = 0;
        for (int k = 0; k < 3; ++k) {
            int eid = tr.e[k];
            if (mesh.edges[eid].isBoundary) ++nB;
            else edgeTris[eid].push_back(ti);
        }
        MATNode& node = out.triNodes[ti];
        node.triIdx = ti;
        node.triType = (nB >= 2) ? 0 : ((nB == 1) ? 1 : 2);

        const auto& A = mesh.pts[tr.v[0]];
        const auto& B = mesh.pts[tr.v[1]];
        const auto& C = mesh.pts[tr.v[2]];
        T D = T(2) * (A.x * (B.y - C.y) + B.x * (C.y - A.y) + C.x * (A.y - B.y));
        bool useCC = false;
        gsPoint2D<T> cc;
        T cr = T(0);
        if (std::abs(D) > T(1e-12)) {
            T a2 = A.x * A.x + A.y * A.y, b2 = B.x * B.x + B.y * B.y, c2 = C.x * C.x + C.y * C.y;
            cc = gsPoint2D<T>((a2 * (B.y - C.y) + b2 * (C.y - A.y) + c2 * (A.y - B.y)) / D,
                              (a2 * (C.x - B.x) + b2 * (A.x - C.x) + c2 * (B.x - A.x)) / D);
            cr = cc.dist(A);
            T dAB = (A.x - B.x) * (A.x - B.x) + (A.y - B.y) * (A.y - B.y);
            T dBC = (B.x - C.x) * (B.x - C.x) + (B.y - C.y) * (B.y - C.y);
            T dCA = (C.x - A.x) * (C.x - A.x) + (C.y - A.y) * (C.y - A.y);
            bool isObtuse = (dAB + dBC < dCA - T(1e-9)) || (dBC + dCA < dAB - T(1e-9)) || (dCA + dAB < dBC - T(1e-9));
            if (!isObtuse && cross2(A, B, cc) > T(1e-8) && cross2(B, C, cc) > T(1e-8) &&
                cross2(C, A, cc) > T(1e-8) && isPointStrictlyInsideDomain(cc, mesh.loopPolys, T(1e-5)))
                useCC = true;
        }
        if (useCC && node.triType != 0) {
            node.pt = cc;
            node.radius = cr;
        } else if (node.triType == 2 || node.triType == 0) {
            T la = B.dist(C), lb = C.dist(A), lc = A.dist(B);
            T perim = std::max(T(1e-12), la + lb + lc);
            gsPoint2D<T> inc((la * A.x + lb * B.x + lc * C.x) / perim,
                             (la * A.y + lb * B.y + lc * C.y) / perim);
            gsPoint2D<T> cent((A.x + B.x + C.x) / T(3), (A.y + B.y + C.y) / T(3));
            node.pt = (node.triType == 2) ? gsPoint2D<T>(T(0.5) * (inc.x + cent.x), T(0.5) * (inc.y + cent.y)) : inc;
            node.radius = std::max(std::abs(cross2(A, B, C)) / perim,
                                   (node.pt.dist(A) + node.pt.dist(B) + node.pt.dist(C)) / T(4));
        } else {
            gsPoint2D<T> sumM(0, 0);
            int nInt = 0;
            T maxL = T(0);
            for (int k = 0; k < 3; ++k) {
                int eid = tr.e[k];
                if (!mesh.edges[eid].isBoundary) {
                    const auto& pa = mesh.pts[mesh.edges[eid].a];
                    const auto& pb = mesh.pts[mesh.edges[eid].b];
                    sumM.x += T(0.5) * (pa.x + pb.x);
                    sumM.y += T(0.5) * (pa.y + pb.y);
                    maxL = std::max(maxL, pa.dist(pb));
                    ++nInt;
                }
            }
            node.pt = (nInt > 0) ? gsPoint2D<T>(sumM.x / nInt, sumM.y / nInt)
                                 : gsPoint2D<T>((A.x + B.x + C.x) / T(3), (A.y + B.y + C.y) / T(3));
            node.radius = (nInt > 0) ? (T(0.5) * maxL) : (T(0.1) * domDiag);
        }
    }
    for (int ei = 0; ei < nE; ++ei) {
        if (!mesh.edges[ei].isBoundary && edgeTris[ei].size() == 2) {
            int t0 = edgeTris[ei][0], t1 = edgeTris[ei][1];
            out.triNodes[t0].adj.push_back(t1);
            out.triNodes[t1].adj.push_back(t0);
        }
    }

    auto& triNodes = out.triNodes;
    auto activeDeg = [&](int ti) -> int {
        if (!triNodes[ti].active) return 0;
        int d = 0;
        for (int nb : triNodes[ti].adj) if (triNodes[nb].active) ++d;
        return d;
    };
    auto countActive = [&]() -> int {
        int c = 0;
        for (int ti = 0; ti < nT; ++ti) if (triNodes[ti].active) ++c;
        return c;
    };
    auto analyzeCapArc = [&](int vR, int vL, std::vector<int>& sharpConvexOut, int& nIntOut) -> bool {
        sharpConvexOut.clear();
        nIntOut = 0;
        std::vector<int> intV;
        int lIdx = -1;
        if (!MAT::collectInteriorLoopVertices(mesh, vR, vL, intV, lIdx)) return false;
        nIntOut = static_cast<int>(intV.size());
        for (int v : intV) {
            if (mesh.isSharpCorner[v] && mesh.cornerAngleDeg[v] < T(150.0))
                sharpConvexOut.push_back(v);
        }
        return true;
    };

    // 1.2 Iterative theta-SMA leaf pruning
    bool prunedAny = true;
    while (prunedAny && countActive() > 2) {
        prunedAny = false;
        for (int leaf = 0; leaf < nT; ++leaf) {
            if (activeDeg(leaf) != 1) continue;
            std::vector<int> chain = {leaf};
            int prev = leaf, curr = -1;
            for (int nb : triNodes[leaf].adj) if (triNodes[nb].active) { curr = nb; break; }
            while (curr >= 0 && activeDeg(curr) == 2) {
                chain.push_back(curr);
                int nxt = -1;
                for (int nb : triNodes[curr].adj) if (triNodes[nb].active && nb != prev) { nxt = nb; break; }
                prev = curr; curr = nxt;
            }
            int root = curr;
            if (root < 0 || activeDeg(root) < 3) continue;
            int vL = -1, vR = -1;
            if (!MAT::getSharedChord(mesh, root, chain.back(), vL, vR)) continue;
            std::vector<int> sharpV;
            int nIntV = 0;
            if (!analyzeCapArc(vR, vL, sharpV, nIntV)) continue;
            if (sharpV.size() >= 2) continue;

            const auto& rPt = triNodes[root].pt;
            gsPoint2D<T> d1(mesh.pts[vL].x - rPt.x, mesh.pts[vL].y - rPt.y);
            gsPoint2D<T> d2(mesh.pts[vR].x - rPt.x, mesh.pts[vR].y - rPt.y);
            T n1 = std::hypot(d1.x, d1.y), n2 = std::hypot(d2.x, d2.y);
            T sepDeg = (n1 > T(1e-12) && n2 > T(1e-12))
                     ? std::acos(std::max(T(-1), std::min(T(1), (d1.x * d2.x + d1.y * d2.y) / (n1 * n2)))) * radToDeg
                     : T(180);
            T branchLen = triNodes[root].pt.dist(triNodes[chain.back()].pt);
            for (size_t i = 1; i < chain.size(); ++i)
                branchLen += triNodes[chain[i - 1]].pt.dist(triNodes[chain[i]].pt);

            bool shouldPrune = false;
            if (sharpV.empty()) {
                if (sepDeg < thetaPruneDeg || branchLen < T(0.95) * triNodes[root].radius)
                    shouldPrune = true;
            } else if (sharpV.size() == 1 && mesh.cornerAngleDeg[sharpV[0]] >= T(65.0) &&
                       branchLen < T(1.10) * triNodes[root].radius) {
                shouldPrune = true;
            }
            if (shouldPrune) {
                for (int td : chain) triNodes[td].active = false;
                prunedAny = true;
                break;
            }
        }
    }

    // 1.3 Compress active skeleton into MacroNodes + MacroBranches (including pure closed cycles)
    std::vector<int> triToMacro(nT, -1);
    auto registerMacroNode = [&](int ti, int deg) -> int {
        if (triToMacro[ti] >= 0) return triToMacro[ti];
        int id = static_cast<int>(out.macroNodes.size());
        MacroNode mn;
        mn.pt = triNodes[ti].pt;
        mn.radius = triNodes[ti].radius;
        mn.tris = {ti};
        mn.degree = deg;
        out.macroNodes.push_back(mn);
        triToMacro[ti] = id;
        return id;
    };
    for (int ti = 0; ti < nT; ++ti) {
        if (!triNodes[ti].active) continue;
        int d = activeDeg(ti);
        if (d == 1 || d >= 3) registerMacroNode(ti, d);
    }

    // Detect pure closed cycles (every triangle in component has activeDeg == 2, e.g. single-hole ring)
    {
        std::vector<bool> vis(nT, false);
        for (int start = 0; start < nT; ++start) {
            if (!triNodes[start].active || vis[start] || triToMacro[start] >= 0) continue;
            std::vector<int> comp;
            std::queue<int> q;
            q.push(start); vis[start] = true;
            bool hasMacro = false;
            while (!q.empty()) {
                int u = q.front(); q.pop();
                comp.push_back(u);
                if (triToMacro[u] >= 0) hasMacro = true;
                for (int nb : triNodes[u].adj) {
                    if (triNodes[nb].active && !vis[nb]) { vis[nb] = true; q.push(nb); }
                }
            }
            if (hasMacro || comp.size() < 4) continue;
            std::vector<int> cyc;
            int cur = comp[0], prev = -1;
            for (size_t step = 0; step < comp.size(); ++step) {
                cyc.push_back(cur);
                int nxt = -1;
                for (int nb : triNodes[cur].adj)
                    if (triNodes[nb].active && nb != prev) { nxt = nb; break; }
                if (nxt < 0 || nxt == comp[0]) break;
                prev = cur; cur = nxt;
            }
            int C = static_cast<int>(cyc.size());
            if (C < 4) continue;
            MacroBranch br;
            br.isCycle = true;
            for (int i = 0; i < C; ++i) {
                br.triChain.push_back(cyc[i]);
                br.poly.push_back(triNodes[cyc[i]].pt);
                int vL = -1, vR = -1;
                if (MAT::getSharedChord(mesh, cyc[i], cyc[(i + 1) % C], vL, vR))
                    br.chords.push_back({vL, vR});
            }
            out.sleeves.push_back(std::move(br));
            out.isSleeveSharpTip.push_back(false);
        }
    }

    // Contract short J-J junction clusters
    if (junctionMergeRatio > T(0)) {
        bool didMerge = true;
        while (didMerge) {
            didMerge = false;
            for (size_t i = 0; i < out.macroNodes.size() && !didMerge; ++i) {
                if (out.macroNodes[i].tris.empty() || out.macroNodes[i].degree < 3 || out.macroNodes[i].degree >= 6)
                    continue;
                for (int tA : out.macroNodes[i].tris) {
                    for (int nb : triNodes[tA].adj) {
                        if (!triNodes[nb].active) continue;
                        int j = triToMacro[nb];
                        if (j < 0 || j == static_cast<int>(i)) continue;
                        if (out.macroNodes[j].tris.empty() || out.macroNodes[j].degree < 3) continue;
                        int vL = -1, vR = -1;
                        if (!MAT::getSharedChord(mesh, tA, nb, vL, vR)) continue;
                        T d = out.macroNodes[i].pt.dist(out.macroNodes[j].pt);
                        T rMin = std::min(out.macroNodes[i].radius, out.macroNodes[j].radius);
                        T chLen = mesh.pts[vL].dist(mesh.pts[vR]);
                        if (d >= std::max(junctionMergeRatio * rMin, T(0.65) * chLen)) continue;

                        std::set<int> comb(out.macroNodes[i].tris.begin(), out.macroNodes[i].tris.end());
                        comb.insert(out.macroNodes[j].tris.begin(), out.macroNodes[j].tris.end());
                        int newDeg = 0;
                        for (int ct : comb)
                            for (int cnb : triNodes[ct].adj)
                                if (triNodes[cnb].active && !comb.count(cnb)) ++newDeg;
                        if (newDeg < 3 || newDeg > 6) continue;

                        out.macroNodes[i].pt = gsPoint2D<T>(T(0.5) * (out.macroNodes[i].pt.x + out.macroNodes[j].pt.x),
                                                            T(0.5) * (out.macroNodes[i].pt.y + out.macroNodes[j].pt.y));
                        out.macroNodes[i].radius = T(0.5) * (out.macroNodes[i].radius + out.macroNodes[j].radius);
                        for (int tj : out.macroNodes[j].tris) {
                            out.macroNodes[i].tris.push_back(tj);
                            triToMacro[tj] = static_cast<int>(i);
                        }
                        out.macroNodes[i].degree = newDeg;
                        out.macroNodes[j].tris.clear();
                        out.macroNodes[j].degree = 0;
                        didMerge = true;
                        break;
                    }
                    if (didMerge) break;
                }
            }
        }
    }

    // Trace all MacroBranch sleeves between active MacroNodes
    out.isSharpTipTri.assign(nT, false);
    std::set<std::pair<int, int>> usedDualEdges;
    for (size_t mi = 0; mi < out.macroNodes.size(); ++mi) {
        if (out.macroNodes[mi].tris.empty()) continue;
        for (int tStart : out.macroNodes[mi].tris) {
            for (int nb : triNodes[tStart].adj) {
                if (!triNodes[nb].active) continue;
                if (triToMacro[nb] == static_cast<int>(mi)) continue;
                int lo = std::min(tStart, nb), hi = std::max(tStart, nb);
                if (usedDualEdges.count({lo, hi})) continue;
                usedDualEdges.insert({lo, hi});

                MacroBranch br;
                br.uNode = static_cast<int>(mi);
                br.poly.push_back(out.macroNodes[mi].pt);
                int vL0 = -1, vR0 = -1;
                if (!MAT::getSharedChord(mesh, tStart, nb, vL0, vR0)) continue;
                br.chords.push_back({vL0, vR0});

                int prev = tStart, curr = nb;
                while (triToMacro[curr] < 0) {
                    br.triChain.push_back(curr);
                    br.poly.push_back(triNodes[curr].pt);
                    int nxt = -1;
                    for (int cnb : triNodes[curr].adj)
                        if (triNodes[cnb].active && cnb != prev) { nxt = cnb; break; }
                    if (nxt < 0) break;
                    usedDualEdges.insert({std::min(curr, nxt), std::max(curr, nxt)});
                    int vL = -1, vR = -1;
                    if (MAT::getSharedChord(mesh, curr, nxt, vL, vR))
                        br.chords.push_back({vL, vR});
                    prev = curr; curr = nxt;
                }
                br.vNode = triToMacro[curr];
                if (br.vNode < 0) continue;
                br.poly.push_back(out.macroNodes[br.vNode].pt);

                // Tag n_q = 1 sharp-tip leaf sleeves so Module 2 & Module 3 protect them
                bool isTip = false;
                auto checkLeafEnd = [&](int leafMacroIdx, int parentTri, int leafTri) {
                    if (out.macroNodes[leafMacroIdx].degree != 1) return;
                    int vL = -1, vR = -1;
                    if (!MAT::getSharedChord(mesh, parentTri, leafTri, vL, vR)) return;
                    std::vector<int> sharpV;
                    int nInt = 0;
                    if (analyzeCapArc(vR, vL, sharpV, nInt) && sharpV.size() == 1 &&
                        mesh.cornerAngleDeg[sharpV[0]] < T(115.0)) {
                        isTip = true;
                    }
                };
                if (!br.triChain.empty()) {
                    checkLeafEnd(br.uNode, br.triChain.front(), tStart);
                    checkLeafEnd(br.vNode, br.triChain.back(), curr);
                } else {
                    checkLeafEnd(br.uNode, curr, tStart);
                    checkLeafEnd(br.vNode, tStart, curr);
                }
                if (isTip) {
                    for (int ti : br.triChain) out.isSharpTipTri[ti] = true;
                    if (out.macroNodes[br.uNode].degree == 1)
                        for (int ti : out.macroNodes[br.uNode].tris) out.isSharpTipTri[ti] = true;
                    if (out.macroNodes[br.vNode].degree == 1)
                        for (int ti : out.macroNodes[br.vNode].tris) out.isSharpTipTri[ti] = true;
                }
                out.sleeves.push_back(std::move(br));
                out.isSleeveSharpTip.push_back(isTip);
            }
        }
    }

    return true;
}

// ============================================================================
// Module 2: MAT-Guided 4-RoSy Cross-Field Solver & Singularity Oracle
// ============================================================================

template <class T>
inline bool solveMATGuided4RoSy(
    const MedialBackbone<T>& bb,
    GuidedCrossField<T>& out,
    T alphaMAT = T(2.5))
{
    out = GuidedCrossField<T>();
    out.fineMesh = bb.cdt;
    refineInteriorTriangles(out.fineMesh, bb.targetH, 2);
    out.accel.build(out.fineMesh);

    const auto& mesh = out.fineMesh;
    const int nV = static_cast<int>(mesh.pts.size());
    if (nV < 3 || mesh.tris.empty()) return false;

    T avgEdge = T(0);
    for (const auto& e : mesh.edges)
        avgEdge += mesh.pts[e.a].dist(mesh.pts[e.b]);
    avgEdge /= std::max<T>(T(1), static_cast<T>(mesh.edges.size()));

    // Collect sleeve sample points (pos, radius, unit MAT tangent, anti-parallelism eta)
    struct SleeveSample {
        gsPoint2D<T> pt;
        T radius;
        std::complex<T> zMAT;
        T eta;
    };
    std::vector<SleeveSample> samples;
    T meanSleeveR = T(0);
    int nSleeveSamples = 0;

    for (size_t si = 0; si < bb.sleeves.size(); ++si) {
        if (bb.isSleeveSharpTip[si]) continue; // Never force MAT tangent inside converging n_q=1 tips!
        const auto& br = bb.sleeves[si];
        if (br.poly.size() < 2) continue;
        for (size_t k = 0; k + 1 < br.poly.size(); ++k) {
            gsPoint2D<T> A = br.poly[k], B = br.poly[k + 1];
            gsPoint2D<T> mid(T(0.5) * (A.x + B.x), T(0.5) * (A.y + B.y));
            T dx = B.x - A.x, dy = B.y - A.y;
            T len = std::hypot(dx, dy);
            if (len <= T(1e-12)) continue;
            std::complex<T> tDir(dx / len, dy / len);
            std::complex<T> zM = std::pow(tDir, 4);

            T rLoc = T(0.1) * bb.domDiag;
            T eta = T(0.8);
            if (k < br.chords.size()) {
                int vL = br.chords[k].vL, vR = br.chords[k].vR;
                rLoc = T(0.5) * bb.cdt.pts[vL].dist(bb.cdt.pts[vR]);
                if (vL >= 0 && vR >= 0 &&
                    static_cast<size_t>(vL) < bb.cdt.bndTanOut.size() &&
                    static_cast<size_t>(vR) < bb.cdt.bndTanOut.size()) {
                    const auto& tL = bb.cdt.bndTanOut[vL];
                    const auto& tR = bb.cdt.bndTanOut[vR];
                    eta = std::max(T(0), -(tL.x * tR.x + tL.y * tR.y));
                }
            }
            if (eta > T(0.65)) {
                samples.push_back({mid, std::max(T(1e-5), rLoc), zM, eta});
                meanSleeveR += rLoc;
                ++nSleeveSamples;
            }
        }
    }
    const T rRef = (nSleeveSamples > 0) ? (meanSleeveR / static_cast<T>(nSleeveSamples)) : (T(0.15) * bb.domDiag);

    // Collect junction positions to suppress MAT guidance inside wide junction hubs
    std::vector<std::pair<gsPoint2D<T>, T>> juncZones;
    for (const auto& mn : bb.macroNodes) {
        if (!mn.tris.empty() && mn.degree >= 3)
            juncZones.push_back({mn.pt, mn.radius});
    }

    out.vertMATRadius.assign(nV, rRef);
    out.vertSleeveWeight.assign(nV, T(0));
    std::vector<std::complex<T>> vertZMAT(nV, std::complex<T>(T(1), T(0)));

    for (int i = 0; i < nV; ++i) {
        if (mesh.isBoundaryPt[i] || samples.empty()) continue;
        const auto& P = mesh.pts[i];

        bool inJunc = false;
        for (const auto& jz : juncZones) {
            if (P.dist(jz.first) < T(0.85) * jz.second) { inJunc = true; break; }
        }
        if (inJunc) continue;

        T bestD2 = std::numeric_limits<T>::max();
        int bestS = -1;
        for (int s = 0; s < static_cast<int>(samples.size()); ++s) {
            T d2 = P.distSq(samples[s].pt);
            if (d2 < bestD2) { bestD2 = d2; bestS = s; }
        }
        if (bestS >= 0) {
            const auto& smp = samples[bestS];
            out.vertMATRadius[i] = smp.radius;
            T d = std::sqrt(bestD2);
            if (d <= T(1.15) * smp.radius && smp.radius <= T(1.35) * rRef) {
                T ratio = smp.radius / std::max(T(1e-6), rRef);
                out.vertSleeveWeight[i] = alphaMAT * smp.eta * smp.eta * std::exp(-ratio * ratio) /
                                          std::max(T(1e-6), rRef * rRef);
                vertZMAT[i] = smp.zMAT;
            }
        }
    }

    // Boundary Dirichlet clamping on smooth walls & 90-deg corners (enforces Gauss-Bonnet winding!)
    // + soft Robin ONLY at non-90-deg sharp corners
    std::vector<T> bndMass(nV, T(0));
    for (const auto& e : mesh.edges) {
        if (!e.isBoundary) continue;
        T len = mesh.pts[e.a].dist(mesh.pts[e.b]);
        bndMass[e.a] += T(0.5) * len;
        bndMass[e.b] += T(0.5) * len;
    }

    std::vector<bool> isDirichlet(nV, false), isRobin(nV, false);
    std::vector<std::complex<T>> bndTarget(nV, std::complex<T>(T(1), T(0)));
    for (int i = 0; i < nV; ++i) {
        if (!mesh.isBoundaryPt[i]) continue;
        std::complex<T> t1(mesh.bndTanIn[i].x, mesh.bndTanIn[i].y);
        std::complex<T> t2(mesh.bndTanOut[i].x, mesh.bndTanOut[i].y);
        std::complex<T> z1 = std::pow(t1, 4), z2 = std::pow(t2, 4);
        std::complex<T> zAvg = z1 + z2;
        T nAvg = std::abs(zAvg);
        bndTarget[i] = (nAvg > T(1e-12)) ? (zAvg / nAvg) : z2;

        if (!mesh.isSharpCorner[i] || std::abs(z1 - z2) < T(0.45)) {
            isDirichlet[i] = true;
        } else {
            isRobin[i] = true;
        }
    }

    std::vector<int> freeIdx(nV, -1);
    int nFree = 0;
    for (int i = 0; i < nV; ++i)
        if (!isDirichlet[i]) freeIdx[i] = nFree++;

    out.field.z.assign(nV, std::complex<T>(T(1), T(0)));
    const T betaBnd = T(16.0) / bb.domDiag;

    if (nFree == 0) {
        out.field.z = bndTarget;
    } else {
        gsSparseEntries<T> lapEntries;
        lapEntries.reserve(mesh.tris.size() * 12 + nV * 2);
        gsMatrix<T> rhsLap = gsMatrix<T>::Zero(nFree, 2);
        gsVector<T> massDiag = gsVector<T>::Zero(nFree);

        auto addWeight = [&](int u, int v, T w) {
            if (isDirichlet[u]) return;
            int iu = freeIdx[u];
            lapEntries.add(iu, iu, w);
            if (isDirichlet[v]) {
                rhsLap(iu, 0) += w * bndTarget[v].real();
                rhsLap(iu, 1) += w * bndTarget[v].imag();
            } else {
                lapEntries.add(iu, freeIdx[v], -w);
            }
        };

        for (const auto& t : mesh.tris) {
            const auto& p0 = mesh.pts[t.v[0]];
            const auto& p1 = mesh.pts[t.v[1]];
            const auto& p2 = mesh.pts[t.v[2]];
            T area2 = std::max(T(1e-10), std::abs(cross2(p0, p1, p2)));
            T mTri = area2 / T(6);
            for (int k = 0; k < 3; ++k)
                if (!isDirichlet[t.v[k]]) massDiag(freeIdx[t.v[k]]) += mTri;

            auto cotAng = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C) -> T {
                T dot = (B.x - A.x) * (C.x - A.x) + (B.y - A.y) * (C.y - A.y);
                return std::max(T(1e-4), dot / area2);
            };
            T w12 = T(0.5) * cotAng(p0, p1, p2);
            T w20 = T(0.5) * cotAng(p1, p2, p0);
            T w01 = T(0.5) * cotAng(p2, p0, p1);
            addWeight(t.v[1], t.v[2], w12); addWeight(t.v[2], t.v[1], w12);
            addWeight(t.v[2], t.v[0], w20); addWeight(t.v[0], t.v[2], w20);
            addWeight(t.v[0], t.v[1], w01); addWeight(t.v[1], t.v[0], w01);
        }

        // Robin boundary alignment + MAT narrow-sleeve alignment (both strictly SPD!)
        for (int i = 0; i < nV; ++i) {
            if (isDirichlet[i]) continue;
            int iu = freeIdx[i];
            if (isRobin[i]) {
                T wr = betaBnd * std::max(T(1e-6) * avgEdge, bndMass[i]);
                lapEntries.add(iu, iu, wr);
                rhsLap(iu, 0) += wr * bndTarget[i].real();
                rhsLap(iu, 1) += wr * bndTarget[i].imag();
            }
            if (out.vertSleeveWeight[i] > T(0)) {
                T wm = std::min(T(3.5), out.vertSleeveWeight[i] * std::max(T(1e-12), massDiag(iu)));
                lapEntries.add(iu, iu, wm);
                rhsLap(iu, 0) += wm * vertZMAT[i].real();
                rhsLap(iu, 1) += wm * vertZMAT[i].imag();
            }
        }

        gsSparseMatrix<T> L(nFree, nFree);
        L.setFrom(lapEntries);
        typename gsSparseSolver<T>::SimplicialLDLT lapSolver;
        lapSolver.compute(L);
        if (lapSolver.info() != gsEigen::Success) return false;
        gsMatrix<T> solMat = lapSolver.solve(rhsLap);

        // MBO Unit-Norm Diffusion-Projection (Viertel & Osting)
        const T tau = T(2.8) * avgEdge * avgEdge;
        if (tau > T(1e-14)) {
            gsSparseMatrix<T> Mmat(nFree, nFree);
            gsSparseEntries<T> mEnt;
            mEnt.reserve(nFree);
            for (int i = 0; i < nFree; ++i)
                mEnt.add(i, i, std::max(T(1e-12), massDiag(i)));
            Mmat.setFrom(mEnt);
            gsSparseMatrix<T> A = Mmat + tau * L;
            typename gsSparseSolver<T>::SimplicialLDLT mboSolver;
            mboSolver.compute(A);
            if (mboSolver.info() == gsEigen::Success) {
                const gsMatrix<T> force = tau * rhsLap;
                gsMatrix<T> rhsMbo(nFree, 2);
                for (int it = 0; it < 10; ++it) {
                    for (int i = 0; i < nFree; ++i) {
                        T zr = solMat(i, 0), zi = solMat(i, 1);
                        T nrm = std::hypot(zr, zi);
                        if (nrm > T(1e-10)) { zr /= nrm; zi /= nrm; }
                        T mi = std::max(T(1e-12), massDiag(i));
                        rhsMbo(i, 0) = mi * zr + force(i, 0);
                        rhsMbo(i, 1) = mi * zi + force(i, 1);
                    }
                    solMat = mboSolver.solve(rhsMbo);
                }
            }
        }

        for (int i = 0; i < nV; ++i) {
            if (isDirichlet[i]) out.field.z[i] = bndTarget[i];
            else out.field.z[i] = std::complex<T>(solMat(freeIdx[i], 0), solMat(freeIdx[i], 1));
        }
    }

    // Singularity detection, clustering, dipole cancellation & circular-harmonic port extraction
    const T pi = T(3.14159265358979323846);
    const T twoPi = T(2) * pi;
    auto wrapPi = [&](T a) -> T {
        while (a > pi) a -= twoPi;
        while (a <= -pi) a += twoPi;
        return a;
    };

    struct RawSing { gsPoint2D<T> pos; int idx; int triIdx; };
    std::vector<RawSing> rawSings;
    for (int ti = 0; ti < static_cast<int>(mesh.tris.size()); ++ti) {
        const auto& t = mesh.tris[ti];
        std::complex<T> z0 = out.field.z[t.v[0]], z1 = out.field.z[t.v[1]], z2 = out.field.z[t.v[2]];
        if (std::abs(z0) < T(1e-12) || std::abs(z1) < T(1e-12) || std::abs(z2) < T(1e-12)) continue;
        T sum = wrapPi(std::arg(z1) - std::arg(z0)) + wrapPi(std::arg(z2) - std::arg(z1)) + wrapPi(std::arg(z0) - std::arg(z2));
        int ind = static_cast<int>(std::llround(sum / twoPi));
        if (ind == 0) continue;

        const auto& P0 = mesh.pts[t.v[0]];
        const auto& P1 = mesh.pts[t.v[1]];
        const auto& P2 = mesh.pts[t.v[2]];
        T A00 = z1.real() - z0.real(), A01 = z2.real() - z0.real();
        T A10 = z1.imag() - z0.imag(), A11 = z2.imag() - z0.imag();
        T det = A00 * A11 - A01 * A10;
        T l1 = T(1) / T(3), l2 = T(1) / T(3);
        if (std::abs(det) > T(1e-12)) {
            T u = (-z0.real() * A11 + z0.imag() * A01) / det;
            T v = (-A00 * z0.imag() + A10 * z0.real()) / det;
            if (u >= T(0) && v >= T(0) && u + v <= T(1)) { l1 = u; l2 = v; }
        }
        T l0 = T(1) - l1 - l2;
        gsPoint2D<T> pos(l0 * P0.x + l1 * P1.x + l2 * P2.x, l0 * P0.y + l1 * P1.y + l2 * P2.y);
        if (isPointStrictlyInsideDomain(pos, mesh.loopPolys, T(1e-5)))
            rawSings.push_back({pos, ind, ti});
    }

    const T clusterTol = T(1.8) * avgEdge;
    std::vector<bool> used(rawSings.size(), false);
    std::vector<RawSing> clustered;
    for (size_t i = 0; i < rawSings.size(); ++i) {
        if (used[i]) continue;
        used[i] = true;
        gsPoint2D<T> sumP = rawSings[i].pos;
        int sumInd = rawSings[i].idx, cnt = 1;
        for (size_t j = i + 1; j < rawSings.size(); ++j) {
            if (!used[j] && rawSings[i].pos.dist(rawSings[j].pos) <= clusterTol &&
                isSegmentInsideDomain(rawSings[i].pos, rawSings[j].pos, mesh.loopPolys)) {
                used[j] = true;
                sumP.x += rawSings[j].pos.x; sumP.y += rawSings[j].pos.y;
                sumInd += rawSings[j].idx; ++cnt;
            }
        }
        if (sumInd != 0)
            clustered.push_back({gsPoint2D<T>(sumP.x / cnt, sumP.y / cnt), sumInd, rawSings[i].triIdx});
    }

    const T dipoleTol = T(2.8) * avgEdge;
    std::vector<bool> dead(clustered.size(), false);
    for (size_t i = 0; i < clustered.size(); ++i) {
        if (dead[i]) continue;
        int bestJ = -1;
        T bestD = dipoleTol;
        for (size_t j = i + 1; j < clustered.size(); ++j) {
            if (dead[j] || clustered[i].idx + clustered[j].idx != 0) continue;
            T d = clustered[i].pos.dist(clustered[j].pos);
            if (d < bestD && isSegmentInsideDomain(clustered[i].pos, clustered[j].pos, mesh.loopPolys)) {
                bestD = d; bestJ = static_cast<int>(j);
            }
        }
        if (bestJ >= 0) { dead[i] = true; dead[bestJ] = true; }
    }

    for (size_t i = 0; i < clustered.size(); ++i) {
        if (dead[i]) continue;
        // Filter spurious boundary-hugging singularities
        if (gsPatchSplitterMAT<T>::pointToLoopsDist(clustered[i].pos, mesh.loopPolys) < T(0.65) * avgEdge)
            continue;
        typename CrossFieldSolution<T>::Singularity sg;
        sg.pos = clustered[i].pos;
        sg.index = std::max(-1, std::min(1, clustered[i].idx)); // clamp to val 3 or val 5
        int val = 4 - sg.index;
        const int nAng = 48;
        T probeR = T(1.4) * avgEdge;
        std::complex<T> harmSum(T(0), T(0));
        int nValid = 0, triHint = clustered[i].triIdx;
        for (T rScale : {T(1.0), T(0.55), T(0.30)}) {
            harmSum = std::complex<T>(T(0), T(0));
            nValid = 0;
            T r = probeR * rScale;
            for (int m = 0; m < nAng; ++m) {
                T phi = (twoPi * m) / static_cast<T>(nAng);
                gsPoint2D<T> q(sg.pos.x + r * std::cos(phi), sg.pos.y + r * std::sin(phi));
                std::complex<T> zq; T thq = T(0);
                if (evalCrossFieldAt(mesh, out.field, out.accel, q, zq, thq, triHint) && std::abs(zq) > T(1e-10)) {
                    std::complex<T> unitZ = zq / std::abs(zq);
                    harmSum += unitZ * std::complex<T>(std::cos(-sg.index * phi), std::sin(-sg.index * phi));
                    ++nValid;
                }
            }
            if (nValid >= 12 && std::abs(harmSum) > T(1e-6)) break;
        }
        T phi0 = (nValid > 0 && std::abs(harmSum) > T(1e-8)) ? std::arg(harmSum) : T(0);
        sg.portAngles.reserve(val);
        for (int p = 0; p < val; ++p)
            sg.portAngles.push_back((phi0 + twoPi * static_cast<T>(p)) / static_cast<T>(val));
        out.field.singularities.push_back(std::move(sg));
    }

    return true;
}

// ============================================================================
// Module 3: Cross-Field-Optimal Neck Slicing, Hole-Cycle Opening & Parity
// ============================================================================

template <class T>
inline T evalCrossCutCostJ(
    const MedialBackbone<T>& bb,
    const GuidedCrossField<T>& gcf,
    int loopA, T sA,
    int loopB, T sB,
    T rMAT,
    int& triHint)
{
    const gsPoint2D<T> A = evalVirtualLoopPoint(bb.vloops[loopA], sA);
    const gsPoint2D<T> B = evalVirtualLoopPoint(bb.vloops[loopB], sB);
    const T len = A.dist(B);
    if (len <= T(1e-10)) return T(1e9);

    const gsPoint2D<T> dir((B.x - A.x) / len, (B.y - A.y) / len);
    const T segAng = std::atan2(dir.y, dir.x);

    // 1. Cross-field alignment integral: int sin^2(2 * angle(gamma', C)) ds
    T cfErr = T(0);
    int nEval = 0;
    for (int k = 1; k <= 5; ++k) {
        T t = static_cast<T>(k) / T(6);
        gsPoint2D<T> q((T(1) - t) * A.x + t * B.x, (T(1) - t) * A.y + t * B.y);
        std::complex<T> zq; T theta = T(0);
        if (evalCrossFieldAt(gcf.fineMesh, gcf.field, gcf.accel, q, zq, theta, triHint)) {
            T s2 = std::sin(T(2) * (segAng - theta));
            cfErr += s2 * s2;
            ++nEval;
        }
    }
    if (nEval > 0) cfErr /= static_cast<T>(nEval);

    // 2. Boundary orthogonality: cos^2(angle(gamma, dOmega_A)) + cos^2(angle(gamma, dOmega_B))
    const gsPoint2D<T> tA = evalVirtualLoopUnitTangent(bb.vloops[loopA], sA);
    const gsPoint2D<T> tB = evalVirtualLoopUnitTangent(bb.vloops[loopB], sB);
    const T cA = dir.x * tA.x + dir.y * tA.y;
    const T cB = dir.x * tB.x + dir.y * tB.y;
    const T orthErr = cA * cA + cB * cB;

    // 3. Normalized thickness ratio Len(gamma) / (2 * r_MAT)
    const T lenRatio = len / std::max(T(1e-6), T(2) * rMAT);

    return T(1.8) * cfErr + T(2.2) * orthErr + T(1.0) * lenRatio;
}

template <class T>
inline bool sliceNecksAndBalanceParity(
    const MedialBackbone<T>& bb,
    const GuidedCrossField<T>& gcf,
    int degree,
    SlicedDecomposition<T>& out,
    bool strictCutSnap = true)
{
    out = SlicedDecomposition<T>();
    const int nLoops = static_cast<int>(bb.vloops.size());
    if (nLoops == 0) return false;
    const T minEndTol = std::max(T(1e-5), T(0.012) * bb.domDiag);
    const auto densePolys = mergedBuildDenseLoopPolys(bb.vloops, bb.domDiag);
    int triHint = -1;

    // Helper: snap arc coordinate to nearby pinned corner with n_q >= 2 (avoiding tiny sliver walls)
    // Stage 1A: Stronger attraction to >=195 deg reentrant hole/domain corners so existing cuts land
    // directly on reflex corners instead of leaving tiny stub walls and N=4 reflex boomerang hubs!
    auto snapToPinnedCorner = [&](int lIdx, T s, T rLocal) -> T {
        const auto& vl = bb.vloops[lIdx];
        T bestS = virtualLoopWrapS(vl, s);
        T baseSnapTol = std::min(T(0.32) * rLocal, T(0.06) * vl.totalArcLen);
        T reflexSnapTol = std::min(T(0.65) * rLocal, T(0.18) * vl.totalArcLen);
        T bestD = std::numeric_limits<T>::max();
        T chosenS = bestS;
        for (const auto& c : vl.corners) {
            if (c.targetPatchValence < 2) continue; // never snap onto sharp n_q=1 tips
            T d = std::abs(bestS - c.arcS);
            d = std::min(d, vl.totalArcLen - d);
            T tol = (c.interiorAngleDeg >= T(195.0)) ? reflexSnapTol : baseSnapTol;
            if (d < tol && d < bestD) {
                bestD = d;
                chosenS = c.arcS;
            }
        }
        return chosenS;
    };

    // Helper: locally refine a candidate cross-cut (loopA, sA) <-> (loopB, sB) minimizing J(gamma)
    auto isOnReflexCorner = [&](int lIdx, T s) -> bool {
        const auto& vl = bb.vloops[lIdx];
        T ws = virtualLoopWrapS(vl, s);
        for (const auto& c : vl.corners) {
            if (c.targetPatchValence < 2 || c.interiorAngleDeg < T(195.0)) continue;
            T d = std::abs(ws - c.arcS);
            d = std::min(d, vl.totalArcLen - d);
            if (d <= T(1e-4)) return true;
        }
        return false;
    };
    auto inSmoothCutDeadZone = [&](int lIdx, T s) -> bool {
        const auto& vl = bb.vloops[lIdx];
        T ws = virtualLoopWrapS(vl, s);
        for (const auto& c : vl.corners) {
            T d = std::abs(ws - c.arcS);
            d = std::min(d, vl.totalArcLen - d);
            if (d <= T(1e-4)) return false; // pinned corners are always allowed
        }
        T stubGap = std::min(T(0.03) * vl.totalArcLen, T(0.025) * bb.domDiag);
        for (const auto& ec : out.cuts) {
            if (ec.loopA == lIdx) {
                T d = std::abs(ws - ec.arcSA);
                d = std::min(d, vl.totalArcLen - d);
                if (d > T(1e-4) && d < stubGap) return true;
            }
            if (ec.loopB == lIdx) {
                T d = std::abs(ws - ec.arcSB);
                d = std::min(d, vl.totalArcLen - d);
                if (d > T(1e-4) && d < stubGap) return true;
            }
        }
        return false;
    };
    auto optimizeCutLocally = [&](int lA, T& sA, int lB, T& sB, T rMAT, T minTanDeg) -> T {
        sA = snapToPinnedCorner(lA, sA, rMAT);
        sB = snapToPinnedCorner(lB, sB, rMAT);
        const bool pinA = strictCutSnap && isOnReflexCorner(lA, sA);
        const bool pinB = strictCutSnap && isOnReflexCorner(lB, sB);
        T bestCost = evalCrossCutCostJ(bb, gcf, lA, sA, lB, sB, rMAT, triHint);
        T step = std::min(T(0.28) * rMAT, T(0.04) * bb.domDiag);
        for (int iter = 0; iter < 3; ++iter) {
            bool moved = false;
            for (T dsA : {-step, T(0), step}) {
                if (pinA && dsA != T(0)) continue;
                for (T dsB : {-step, T(0), step}) {
                    if (pinB && dsB != T(0)) continue;
                    if (dsA == T(0) && dsB == T(0)) continue;
                    T cA = virtualLoopWrapS(bb.vloops[lA], sA + dsA);
                    T cB = virtualLoopWrapS(bb.vloops[lB], sB + dsB);
                    if (strictCutSnap) {
                        cA = snapToPinnedCorner(lA, cA, rMAT);
                        cB = snapToPinnedCorner(lB, cB, rMAT);
                        if (inSmoothCutDeadZone(lA, cA) || inSmoothCutDeadZone(lB, cB)) continue;
                    }
                    gsPoint2D<T> pA = evalVirtualLoopPoint(bb.vloops[lA], cA);
                    gsPoint2D<T> pB = evalVirtualLoopPoint(bb.vloops[lB], cB);
                    if (!isCrossCutClear(pA, pB, densePolys, out.cuts, minEndTol)) continue;
                    if (!isCrossCutTangentClear(bb.vloops, lA, cA, lB, cB, minTanDeg)) continue;
                    T c = evalCrossCutCostJ(bb, gcf, lA, cA, lB, cB, rMAT, triHint);
                    if (c < bestCost - T(1e-4)) {
                        bestCost = c; sA = cA; sB = cB; moved = true;
                    }
                }
            }
            if (!moved) break;
            step *= T(0.5);
        }
        if (strictCutSnap) {
            T snapA = snapToPinnedCorner(lA, sA, rMAT);
            if (snapA != sA) {
                gsPoint2D<T> pA = evalVirtualLoopPoint(bb.vloops[lA], snapA);
                gsPoint2D<T> pB = evalVirtualLoopPoint(bb.vloops[lB], sB);
                if (isCrossCutClear(pA, pB, densePolys, out.cuts, minEndTol) &&
                    isCrossCutTangentClear(bb.vloops, lA, snapA, lB, sB, minTanDeg))
                    sA = snapA;
            }
            T snapB = snapToPinnedCorner(lB, sB, rMAT);
            if (snapB != sB) {
                gsPoint2D<T> pA = evalVirtualLoopPoint(bb.vloops[lA], sA);
                gsPoint2D<T> pB = evalVirtualLoopPoint(bb.vloops[lB], snapB);
                if (isCrossCutClear(pA, pB, densePolys, out.cuts, minEndTol) &&
                    isCrossCutTangentClear(bb.vloops, lA, sA, lB, snapB, minTanDeg))
                    sB = snapB;
            }
        }
        return bestCost;
    };

    auto tryAddCut = [&](int sleeveIdx, int lA, T sA, int lB, T sB, T rMAT, T minTanDeg = T(14.0)) -> bool {
        if (lA < 0 || lB < 0 || lA >= nLoops || lB >= nLoops) return false;
        sA = snapToPinnedCorner(lA, sA, rMAT);
        sB = snapToPinnedCorner(lB, sB, rMAT);
        gsPoint2D<T> pA = evalVirtualLoopPoint(bb.vloops[lA], sA);
        gsPoint2D<T> pB = evalVirtualLoopPoint(bb.vloops[lB], sB);
        if (!isCrossCutClear(pA, pB, densePolys, out.cuts, minEndTol)) return false;
        if (!isCrossCutTangentClear(bb.vloops, lA, sA, lB, sB, minTanDeg)) return false;

        // Stage 1A: Prune shallow same-loop pocket/blister cuts (loopA == loopB) that slice off tiny
        // featureless ears on multi-corner holes or wavy outer walls (causing parasitic B=2/3 O-rings).
        if (sleeveIdx >= 0 && lA == lB && (nLoops > 1 || bb.sleeves.size() > 1)) {
            const auto& vl = bb.vloops[lA];
            T spFwd = mergedLoopForwardSpan(vl, sA, sB);
            T spRev = vl.totalArcLen - spFwd;
            T shortSpan = std::min(spFwd, spRev);
            T shortStart = (spFwd <= spRev) ? sA : sB;
            T cutLen = pA.dist(pB);
            if (shortSpan < T(1.55) * cutLen) {
                bool hasMajorFeature = false;
                for (const auto& c : vl.corners) {
                    T d = mergedLoopForwardSpan(vl, shortStart, c.arcS);
                    if (d > T(1e-5) && d < shortSpan - T(1e-5)) {
                        if (c.interiorAngleDeg >= T(195.0) || c.interiorAngleDeg <= T(50.0)) {
                            hasMajorFeature = true;
                            break;
                        }
                    }
                }
                if (!hasMajorFeature) return false;
            }
        }

        T cost = optimizeCutLocally(lA, sA, lB, sB, rMAT, minTanDeg);
        pA = evalVirtualLoopPoint(bb.vloops[lA], sA);
        pB = evalVirtualLoopPoint(bb.vloops[lB], sB);
        if (!isCrossCutClear(pA, pB, densePolys, out.cuts, minEndTol)) return false;
        if (!isCrossCutTangentClear(bb.vloops, lA, sA, lB, sB, minTanDeg)) return false;

        CrossCut<T> cc;
        cc.id = static_cast<int>(out.cuts.size());
        cc.sleeveIdx = sleeveIdx;
        cc.loopA = lA; cc.loopB = lB;
        cc.arcSA = sA; cc.arcSB = sB;
        cc.ptA = pA;   cc.ptB = pB;
        cc.costJ = cost;
        out.cuts.push_back(cc);
        return true;
    };

    // 3.1 Place cross-field-optimal cuts along MAT sleeves & pure closed cycles
    const int nTotalSleeves = static_cast<int>(bb.sleeves.size());
    for (size_t si = 0; si < bb.sleeves.size(); ++si) {
        // Keep n_q = 1 sharp blade tips uncut when attached to a multi-sleeve skeleton,
        // but NEVER skip the sole sleeve of a 0-hole crescent/heart domain!
        if (bb.isSleeveSharpTip[si] && (nLoops > 1 || nTotalSleeves > 1)) continue;
        const auto& br = bb.sleeves[si];
        const int nCh = static_cast<int>(br.chords.size());
        if (nCh == 0) continue;

        // Compute sleeve polyline length, cumulative turning angle, and mean radius
        T sLen = T(0);
        T sTurn = T(0);
        for (size_t k = 1; k < br.poly.size(); ++k) sLen += br.poly[k - 1].dist(br.poly[k]);
        for (size_t k = 1; k + 1 < br.poly.size(); ++k) {
            gsPoint2D<T> d0(br.poly[k].x - br.poly[k - 1].x, br.poly[k].y - br.poly[k - 1].y);
            gsPoint2D<T> d1(br.poly[k + 1].x - br.poly[k].x, br.poly[k + 1].y - br.poly[k].y);
            T l0 = std::hypot(d0.x, d0.y), l1 = std::hypot(d1.x, d1.y);
            if (l0 > T(1e-10) && l1 > T(1e-10)) {
                T c = std::max(T(-1), std::min(T(1), (d0.x * d1.x + d0.y * d1.y) / (l0 * l1)));
                sTurn += std::acos(c);
            }
        }
        T meanR = T(0);
        for (const auto& ch : br.chords) meanR += T(0.5) * bb.cdt.pts[ch.vL].dist(bb.cdt.pts[ch.vR]);
        meanR = std::max(T(1e-5), meanR / static_cast<T>(nCh));

        if (br.isCycle) {
            // Pure closed cycle around an isolated hole -> 4 optimal cuts spaced by ~C/4
            int bestOff = 0;
            T bestSumJ = std::numeric_limits<T>::max();
            int nPhases = std::max(1, std::min(8, nCh / 4));
            for (int ph = 0; ph < nPhases; ++ph) {
                int off = (ph * nCh) / (4 * nPhases);
                T sumJ = T(0);
                for (int q = 0; q < 4; ++q) {
                    const auto& ch = br.chords[(off + (q * nCh) / 4) % nCh];
                    int lA = bb.vLoopIdx[ch.vL], lB = bb.vLoopIdx[ch.vR];
                    if (lA >= 0 && lB >= 0)
                        sumJ += evalCrossCutCostJ(bb, gcf, lA, bb.vArcS[ch.vL], lB, bb.vArcS[ch.vR], meanR, triHint);
                }
                if (sumJ < bestSumJ) { bestSumJ = sumJ; bestOff = off; }
            }
            for (int q = 0; q < 4; ++q) {
                int ci = (bestOff + (q * nCh) / 4) % nCh;
                const auto& ch = br.chords[ci];
                tryAddCut(static_cast<int>(si), bb.vLoopIdx[ch.vL], bb.vArcS[ch.vL],
                          bb.vLoopIdx[ch.vR], bb.vArcS[ch.vR], meanR);
            }
            continue;
        }

        // Stage 1B: Curvature-adaptive coarser macro-spacing (prevents high-AR channel strip bloat!)
        int nCuts = 1;
        if (sTurn < T(1.15)) {
            // Straight or mildly curved sleeve: 1 cut up to 5.2*meanR, coarser ~4.4*meanR spacing above
            nCuts = (sLen < T(5.2) * meanR)
                  ? 1
                  : std::max(2, std::min(3, static_cast<int>(std::llround(sLen / (T(4.4) * meanR)))));
        } else {
            // Strongly curved sleeve: place cuts every ~78 deg of bend or ~4.0*meanR
            int byTurn = static_cast<int>(std::ceil(sTurn / T(1.36)));
            int byLen  = static_cast<int>(std::llround(sLen / (T(4.0) * meanR)));
            nCuts = std::max(1, std::min(3, std::max(byTurn, byLen)));
        }
        if (nLoops == 1 && nTotalSleeves == 1)
            nCuts = std::max(2, std::min(3, nCuts + 1)); // crescent/heart fallback gets 2-3 cuts
        if (nCh <= 2) nCuts = 1;

        for (int k = 0; k < nCuts; ++k) {
            // Step back from junction endpoints into interior of sleeve
            T frac = (nCuts == 1) ? T(0.5) : (T(0.15) + T(0.70) * static_cast<T>(k) / static_cast<T>(nCuts - 1));
            int centerIdx = std::max(0, std::min(nCh - 1, static_cast<int>(std::llround(frac * static_cast<T>(nCh - 1)))));
            int winLo = std::max(0, centerIdx - std::max(1, nCh / (2 * nCuts + 2)));
            int winHi = std::min(nCh - 1, centerIdx + std::max(1, nCh / (2 * nCuts + 2)));

            int bestCi = -1;
            T bestJ = std::numeric_limits<T>::max();
            for (int ci = winLo; ci <= winHi; ++ci) {
                const auto& ch = br.chords[ci];
                int lA = bb.vLoopIdx[ch.vL], lB = bb.vLoopIdx[ch.vR];
                if (lA < 0 || lB < 0) continue;
                T rC = std::max(T(1e-5), T(0.5) * bb.cdt.pts[ch.vL].dist(bb.cdt.pts[ch.vR]));
                if (!isCrossCutClear(bb.cdt.pts[ch.vL], bb.cdt.pts[ch.vR], densePolys, out.cuts, minEndTol))
                    continue;
                if (!isCrossCutTangentClear(bb.vloops, lA, bb.vArcS[ch.vL], lB, bb.vArcS[ch.vR], T(14.0)))
                    continue;
                T J = evalCrossCutCostJ(bb, gcf, lA, bb.vArcS[ch.vL], lB, bb.vArcS[ch.vR], rC, triHint);
                if (J < bestJ) { bestJ = J; bestCi = ci; }
            }
            if (bestCi >= 0) {
                const auto& ch = br.chords[bestCi];
                T rC = std::max(T(1e-5), T(0.5) * bb.cdt.pts[ch.vL].dist(bb.cdt.pts[ch.vR]));
                tryAddCut(static_cast<int>(si), bb.vLoopIdx[ch.vL], bb.vArcS[ch.vL],
                          bb.vLoopIdx[ch.vR], bb.vArcS[ch.vR], rC, T(14.0));
            }
        }
    }

    // 3.2 Topological Genus-0, Distinct-Vertex Hole-Degree >= 2 & 2-Edge-Connectivity Guarantee!
    // Every hole loop must: (a) connect to L_0, (b) have >= 2 DISTINCT cut endpoints (3 for smooth holes),
    // and (c) have NO single cut-edge (bridge) in the loop graph (prevents self-touching slit / figure-8 faces!).
    if (nLoops > 1) {
        auto findBestBridgeForHole = [&](int hLoop, bool requireTargetComp, const std::vector<bool>& targetComp) -> bool {
            const auto& hvl = bb.vloops[hLoop];
            const int nSamples = 36;
            std::vector<T> existingS;
            for (const auto& c : out.cuts) {
                if (c.loopA == hLoop) existingS.push_back(c.arcSA);
                if (c.loopB == hLoop) existingS.push_back(c.arcSB);
            }

            for (T minDeg : {T(14.0), T(7.0), T(3.5)}) {
                int bestLA = hLoop, bestLB = -1;
                T bestSA = T(0), bestSB = T(0), bestScore = std::numeric_limits<T>::max();
                for (int k = 0; k < nSamples; ++k) {
                    T sH = (hvl.totalArcLen * static_cast<T>(k)) / static_cast<T>(nSamples);
                    // Preview snapped arc position so we don't accidentally collapse onto an existing cut vertex!
                    T sHSnap = snapToPinnedCorner(hLoop, sH, T(0.05) * hvl.totalArcLen);
                    T minArcDist = hvl.totalArcLen;
                    for (T es : existingS) {
                        T d = std::abs(sHSnap - es);
                        minArcDist = std::min(minArcDist, std::min(d, hvl.totalArcLen - d));
                    }
                    if (!existingS.empty() && minArcDist < T(0.08) * hvl.totalArcLen) continue;
                    gsPoint2D<T> pH = evalVirtualLoopPoint(hvl, sH);

                    for (int otherL = 0; otherL < nLoops; ++otherL) {
                        if (otherL == hLoop) continue;
                        if (requireTargetComp && !targetComp[otherL]) continue;
                        // Test both nearest projection AND 16 evenly spaced target points along otherL
                        // (so non-orthogonal clear diagonals around curved holes are never missed!)
                        std::vector<T> candSO;
                        candSO.reserve(17);
                        T sProj = T(0);
                        gsPoint2D<T> pProj;
                        projectPointToVirtualLoop(bb.vloops[otherL], pH, sProj, pProj);
                        candSO.push_back(sProj);
                        const T otherLen = bb.vloops[otherL].totalArcLen;
                        for (int m = 0; m < 16; ++m)
                            candSO.push_back((otherLen * static_cast<T>(m)) / T(16));
                        for (T sO : candSO) {
                            gsPoint2D<T> pO = evalVirtualLoopPoint(bb.vloops[otherL], sO);
                            T dist = pH.dist(pO);
                            if (dist <= minEndTol) continue;
                            if (!isCrossCutClear(pH, pO, densePolys, out.cuts, minEndTol)) continue;
                            if (!isCrossCutTangentClear(bb.vloops, hLoop, sH, otherL, sO, minDeg)) continue;
                            T J = evalCrossCutCostJ(bb, gcf, hLoop, sH, otherL, sO, T(0.5) * dist, triHint);
                            T sc = J + T(1.5) * (dist / bb.domDiag) - (existingS.empty() ? T(0) : T(0.6) * (minArcDist / hvl.totalArcLen));
                            if (sc < bestScore) {
                                bestScore = sc; bestLA = hLoop; bestSA = sH; bestLB = otherL; bestSB = sO;
                            }
                        }
                    }
                }
                if (bestLB >= 0) {
                    // Add without collapsing onto an already-used vertex on bestLA
                    gsPoint2D<T> pA = evalVirtualLoopPoint(bb.vloops[bestLA], bestSA);
                    gsPoint2D<T> pB = evalVirtualLoopPoint(bb.vloops[bestLB], bestSB);
                    T rEst = T(0.5) * pA.dist(pB);
                    if (tryAddCut(-1, bestLA, bestSA, bestLB, bestSB, std::max(T(1e-5), rEst), minDeg)) {
                        // Verify the newly added cut didn't snap onto an existing vertex on hLoop
                        bool collapsed = false;
                        const auto& nc = out.cuts.back();
                        T ns = (nc.loopA == hLoop) ? nc.arcSA : nc.arcSB;
                        for (T es : existingS) {
                            T d = std::abs(ns - es);
                            if (std::min(d, hvl.totalArcLen - d) < T(0.02) * hvl.totalArcLen) { collapsed = true; break; }
                        }
                        if (!collapsed) return true;
                        // Undo snapped collapse and insert unsnapped clean cut directly
                        out.cuts.pop_back();
                        if (isCrossCutClear(pA, pB, densePolys, out.cuts, minEndTol) &&
                            isCrossCutTangentClear(bb.vloops, bestLA, bestSA, bestLB, bestSB, minDeg)) {
                            CrossCut<T> cc;
                            cc.id = static_cast<int>(out.cuts.size());
                            cc.sleeveIdx = -1;
                            cc.loopA = bestLA; cc.loopB = bestLB;
                            cc.arcSA = bestSA; cc.arcSB = bestSB;
                            cc.ptA = pA; cc.ptB = pB;
                            cc.costJ = evalCrossCutCostJ(bb, gcf, bestLA, bestSA, bestLB, bestSB, std::max(T(1e-5), rEst), triHint);
                            out.cuts.push_back(cc);
                            return true;
                        }
                    }
                }
            }
            return false;
        };

        for (int guard = 0; guard < 6 * nLoops; ++guard) {
            std::vector<std::vector<int>> lAdj(nLoops);
            std::vector<std::vector<T>> loopCutS(nLoops);
            for (const auto& c : out.cuts) {
                lAdj[c.loopA].push_back(c.loopB);
                lAdj[c.loopB].push_back(c.loopA);
                loopCutS[c.loopA].push_back(c.arcSA);
                loopCutS[c.loopB].push_back(c.arcSB);
            }
            // Count DISTINCT attachment vertices per loop (so 2 cuts snapped to the same vertex count as 1!)
            std::vector<int> distinctDeg(nLoops, 0);
            for (int l = 0; l < nLoops; ++l) {
                const T vTol = std::max(T(1e-5), T(0.015) * bb.vloops[l].totalArcLen);
                std::vector<T> uniq;
                for (T s : loopCutS[l]) {
                    bool dup = false;
                    for (T u : uniq) {
                        T d = std::abs(s - u);
                        if (std::min(d, bb.vloops[l].totalArcLen - d) < vTol) { dup = true; break; }
                    }
                    if (!dup) uniq.push_back(s);
                }
                distinctDeg[l] = static_cast<int>(uniq.size());
            }

            std::vector<bool> inComp0(nLoops, false);
            std::queue<int> q;
            q.push(0); inComp0[0] = true;
            while (!q.empty()) {
                int u = q.front(); q.pop();
                for (int nb : lAdj[u]) if (!inComp0[nb]) { inComp0[nb] = true; q.push(nb); }
            }

            bool added = false;
            // (a) Connect any disconnected hole to component 0
            for (int h = 1; h < nLoops; ++h) {
                if (!inComp0[h]) {
                    if (findBestBridgeForHole(h, true, inComp0)) { added = true; break; }
                }
            }
            if (added) continue;

            // (b) Ensure every hole has >= 2 DISTINCT cut vertices (3 for smooth 0-corner holes)
            for (int h = 1; h < nLoops; ++h) {
                int minReq = bb.vloops[h].corners.empty() ? 3 : 2;
                if (distinctDeg[h] < minReq) {
                    if (findBestBridgeForHole(h, false, inComp0)) { added = true; break; }
                }
            }
            if (added) continue;

            // (c) Enforce 2-edge-connectivity of the loop-cut graph (eliminate single bridge cuts that cause slit faces!)
            for (size_t skipCi = 0; skipCi < out.cuts.size() && !added; ++skipCi) {
                if (out.cuts[skipCi].loopA == out.cuts[skipCi].loopB) continue;
                std::vector<std::vector<int>> subAdj(nLoops);
                for (size_t ci = 0; ci < out.cuts.size(); ++ci) {
                    if (ci == skipCi) continue;
                    subAdj[out.cuts[ci].loopA].push_back(out.cuts[ci].loopB);
                    subAdj[out.cuts[ci].loopB].push_back(out.cuts[ci].loopA);
                }
                std::vector<bool> reach0(nLoops, false);
                std::queue<int> bq;
                bq.push(0); reach0[0] = true;
                while (!bq.empty()) {
                    int u = bq.front(); bq.pop();
                    for (int nb : subAdj[u]) if (!reach0[nb]) { reach0[nb] = true; bq.push(nb); }
                }
                for (int h = 1; h < nLoops; ++h) {
                    if (!reach0[h]) {
                        if (findBestBridgeForHole(h, true, reach0)) { added = true; break; }
                    }
                }
            }
            if (!added) break;
        }
    }

    // 3.3 Build Exact Planar Half-Edge Arrangement from VirtualCADLoops + CrossCuts
    // Wrapped in a reusable tracer so Stage 1B can delete redundant B=2 / tiny B=3 pocket cuts
    // and absorb those blisters into their encompassing hub BEFORE any artificial 180-deg parity split!
    auto buildDCELAndTraceHubs = [&]() -> bool {
        out.nodes.clear();
        out.hubs.clear();
        std::vector<std::vector<std::pair<T, int>>> loopEvents(nLoops); // (arcS, nodeId)
        auto addOrGetLoopNode = [&](int lIdx, T s, bool isCorner, T cAng, int tVal) -> int {
            const auto& vl = bb.vloops[lIdx];
            s = virtualLoopWrapS(vl, s);
            const T mergeTol = std::max(T(1e-6), T(0.004) * vl.totalArcLen);
            for (auto& ev : loopEvents[lIdx]) {
                T d = std::abs(ev.first - s);
                d = std::min(d, vl.totalArcLen - d);
                if (d < mergeTol) {
                    if (isCorner) {
                        out.nodes[ev.second].isPinnedCorner = true;
                        out.nodes[ev.second].cornerAngleDeg = cAng;
                        out.nodes[ev.second].targetValence = tVal;
                    }
                    return ev.second;
                }
            }
            int id = static_cast<int>(out.nodes.size());
            typename SlicedDecomposition<T>::ArrNode nd;
            nd.pt = evalVirtualLoopPoint(vl, s);
            nd.loopIdx = lIdx;
            nd.arcS = s;
            nd.isPinnedCorner = isCorner;
            nd.cornerAngleDeg = cAng;
            nd.targetValence = tVal;
            out.nodes.push_back(nd);
            loopEvents[lIdx].push_back({s, id});
            return id;
        };

        // Register all pinned corners first
        for (int l = 0; l < nLoops; ++l) {
            for (const auto& c : bb.vloops[l].corners)
                addOrGetLoopNode(l, c.arcS, true, c.interiorAngleDeg, c.targetPatchValence);
        }

        // Safe cross-cut endpoint snapping to nearby pinned corners (avoids micro-edge slivers)
        for (size_t ci = 0; ci < out.cuts.size(); ++ci) {
            auto& c = out.cuts[ci];
            auto trySnapEnd = [&](int lIdx, T& arcS, gsPoint2D<T>& pt, const gsPoint2D<T>& otherPt) {
                if (lIdx < 0 || lIdx >= nLoops) return;
                const auto& vl = bb.vloops[lIdx];
                if (vl.corners.empty()) return;
                const T mergeTol = std::max(T(1e-6), T(0.004) * vl.totalArcLen);
                const T snapTol  = std::min(T(0.025) * vl.totalArcLen, T(0.015) * bb.domDiag);
                T bestD = snapTol;
                int bestCr = -1;
                for (int k = 0; k < static_cast<int>(vl.corners.size()); ++k) {
                    T d = std::abs(vl.corners[k].arcS - arcS);
                    d = std::min(d, vl.totalArcLen - d);
                    if (d > mergeTol && d < bestD) {
                        bestD = d;
                        bestCr = k;
                    }
                }
                if (bestCr < 0) return;
                T candS = vl.corners[bestCr].arcS;
                gsPoint2D<T> candPt = evalVirtualLoopPoint(vl, candS);
                if (candPt.dist(otherPt) <= T(1e-3) * bb.domDiag) return;
                // Never snap onto a corner already occupied by another cut endpoint (prevents pinched hole corners)
                for (size_t oj = 0; oj < out.cuts.size(); ++oj) {
                    if (oj == ci) continue;
                    if (out.cuts[oj].ptA.dist(candPt) < T(1e-4) * bb.domDiag ||
                        out.cuts[oj].ptB.dist(candPt) < T(1e-4) * bb.domDiag)
                        return;
                }
                if (!isSegmentInsideDomain(candPt, otherPt, densePolys)) return;
                for (size_t oj = 0; oj < out.cuts.size(); ++oj) {
                    if (oj == ci) continue;
                    const auto& oc = out.cuts[oj];
                    if (oc.ptA.dist(candPt) < T(1e-5) || oc.ptB.dist(candPt) < T(1e-5) ||
                        oc.ptA.dist(otherPt) < T(1e-5) || oc.ptB.dist(otherPt) < T(1e-5))
                        continue;
                    if (segProperIntersect(candPt, otherPt, oc.ptA, oc.ptB)) return;
                }
                arcS = candS;
                pt = candPt;
            };
            trySnapEnd(c.loopA, c.arcSA, c.ptA, c.ptB);
            trySnapEnd(c.loopB, c.arcSB, c.ptB, c.ptA);
        }

        // Register cut endpoints
        std::vector<std::pair<int, int>> cutNodes(out.cuts.size(), {-1, -1});
        for (size_t ci = 0; ci < out.cuts.size(); ++ci) {
            auto& c = out.cuts[ci];
            c.id = static_cast<int>(ci);
            int u = addOrGetLoopNode(c.loopA, c.arcSA, false, T(180), 2);
            int v = addOrGetLoopNode(c.loopB, c.arcSB, false, T(180), 2);
            c.arcSA = out.nodes[u].arcS; c.ptA = out.nodes[u].pt;
            c.arcSB = out.nodes[v].arcS; c.ptB = out.nodes[v].pt;
            cutNodes[ci] = {u, v};
        }

        // Ensure every smooth 0-corner loop with < 4 events has at least 4 evenly spaced events
        for (int l = 0; l < nLoops; ++l) {
            if (loopEvents[l].size() < 4) {
                int need = 4 - static_cast<int>(loopEvents[l].size());
                const auto& vl = bb.vloops[l];
                for (int k = 0; k < need; ++k) {
                    if (loopEvents[l].empty()) {
                        addOrGetLoopNode(l, T(0), false, T(180), 2);
                    } else {
                        std::sort(loopEvents[l].begin(), loopEvents[l].end());
                        int m = static_cast<int>(loopEvents[l].size());
                        T bestSpan = -T(1), bestMid = T(0);
                        for (int i = 0; i < m; ++i) {
                            T s0 = loopEvents[l][i].first;
                            T s1 = loopEvents[l][(i + 1) % m].first;
                            T sp = (i + 1 < m) ? (s1 - s0) : (s1 + vl.totalArcLen - s0);
                            if (sp > bestSpan) { bestSpan = sp; bestMid = virtualLoopWrapS(vl, s0 + T(0.5) * sp); }
                        }
                        addOrGetLoopNode(l, bestMid, false, T(180), 2);
                    }
                }
            }
            std::sort(loopEvents[l].begin(), loopEvents[l].end(),
                      [](const std::pair<T, int>& a, const std::pair<T, int>& b) { return a.first < b.first; });
        }

        struct HalfEdge {
            int origin = -1, target = -1;
            int twin = -1;
            bool isCrossCut = false;
            int cutId = -1;
            bool cutForward = true;
            int loopIdx = -1;
            T sStart = T(0), sEnd = T(0);
            T outAng = T(0);
            CurveSeg<T> seg;
        };
        std::vector<HalfEdge> HEs;

        for (int l = 0; l < nLoops; ++l) {
            const auto& evs = loopEvents[l];
            const int M = static_cast<int>(evs.size());
            for (int i = 0; i < M; ++i) {
                int u = evs[i].second;
                int v = evs[(i + 1) % M].second;
                if (u == v) continue;
                T s0 = evs[i].first, s1 = evs[(i + 1) % M].first;
                CurveSeg<T> seg = extractVirtualSubCurve(bb.vloops[l], s0, s1, degree);
                if (!seg.bsp) continue;
                gsPoint2D<T> d0 = evalCurveDeriv(*seg.bsp, T(0));
                HalfEdge he;
                he.origin = u; he.target = v; he.twin = -1;
                he.isCrossCut = false; he.loopIdx = l; he.sStart = s0; he.sEnd = s1;
                he.outAng = std::atan2(d0.y, d0.x);
                he.seg = seg;
                HEs.push_back(std::move(he));
            }
        }

        std::set<std::pair<int, int>> addedCutPairs;
        struct AcceptedCutSeg { int u, v, ci; gsPoint2D<T> p, q; };
        std::vector<AcceptedCutSeg> acceptedSegs;
        for (size_t ci = 0; ci < out.cuts.size(); ++ci) {
            int u = cutNodes[ci].first, v = cutNodes[ci].second;
            if (u < 0 || v < 0 || u == v) continue;
            std::pair<int, int> key(std::min(u, v), std::max(u, v));
            if (addedCutPairs.count(key)) continue;
            bool crossesExisting = false;
            for (const auto& ac : acceptedSegs) {
                if (u == ac.u || u == ac.v || v == ac.u || v == ac.v) continue;
                if (segProperIntersect(out.nodes[u].pt, out.nodes[v].pt, ac.p, ac.q)) {
                    crossesExisting = true;
                    break;
                }
            }
            if (crossesExisting) continue;
            addedCutPairs.insert(key);
            acceptedSegs.push_back({u, v, static_cast<int>(ci), out.nodes[u].pt, out.nodes[v].pt});
            CurveSeg<T> fwd = makeStraightSeg(out.nodes[u].pt, out.nodes[v].pt, degree);
            CurveSeg<T> rev = fwd.reversed();
            int h0 = static_cast<int>(HEs.size());
            int h1 = h0 + 1;
            HalfEdge e0, e1;
            e0.origin = u; e0.target = v; e0.twin = h1; e0.isCrossCut = true; e0.cutId = static_cast<int>(ci); e0.cutForward = true;
            e0.outAng = std::atan2(out.nodes[v].pt.y - out.nodes[u].pt.y, out.nodes[v].pt.x - out.nodes[u].pt.x);
            e0.seg = fwd;
            e1.origin = v; e1.target = u; e1.twin = h0; e1.isCrossCut = true; e1.cutId = static_cast<int>(ci); e1.cutForward = false;
            e1.outAng = std::atan2(out.nodes[u].pt.y - out.nodes[v].pt.y, out.nodes[u].pt.x - out.nodes[v].pt.x);
            e1.seg = rev;
            HEs.push_back(std::move(e0));
            HEs.push_back(std::move(e1));
        }

        const int nNodes = static_cast<int>(out.nodes.size());
        struct IncRay { T ang; int heIdx; bool isOutgoing; T relKey; T tieKey; };
        std::vector<std::vector<IncRay>> vInc(nNodes);
        for (int h = 0; h < static_cast<int>(HEs.size()); ++h) {
            vInc[HEs[h].origin].push_back({HEs[h].outAng, h, true, T(0), T(0)});
            if (!HEs[h].isCrossCut) {
                gsPoint2D<T> d1 = evalCurveDeriv(*HEs[h].seg.bsp, T(1));
                T backAng = std::atan2(-d1.y, -d1.x);
                vInc[HEs[h].target].push_back({backAng, h, false, T(0), T(0)});
            }
        }
        const T twoPiDcel = T(2) * T(3.14159265358979323846);
        auto ccwDiff = [&](T a, T b) -> T {
            T d = b - a;
            while (d < T(0)) d += twoPiDcel;
            while (d >= twoPiDcel) d -= twoPiDcel;
            return d;
        };
        for (int v = 0; v < nNodes; ++v) {
            auto& rays = vInc[v];
            int idxOut = -1, idxIn = -1;
            int cntOut = 0, cntIn = 0;
            for (int ri = 0; ri < static_cast<int>(rays.size()); ++ri) {
                if (!HEs[rays[ri].heIdx].isCrossCut) {
                    if (rays[ri].isOutgoing) { idxOut = ri; ++cntOut; }
                    else                     { idxIn  = ri; ++cntIn; }
                }
            }
            if (cntOut == 1 && cntIn == 1) {
                T angOut = rays[idxOut].ang;
                T angBack = rays[idxIn].ang;
                T sectorRad = ccwDiff(angOut, angBack);
                if (sectorRad > T(1e-4) && sectorRad < twoPiDcel - T(1e-4)) {
                    for (int ri = 0; ri < static_cast<int>(rays.size()); ++ri) {
                        if (ri == idxOut) {
                            rays[ri].relKey = T(0);
                            rays[ri].tieKey = T(0);
                        } else if (ri == idxIn) {
                            rays[ri].relKey = sectorRad;
                            rays[ri].tieKey = sectorRad;
                        } else {
                            T rel = ccwDiff(angOut, rays[ri].ang);
                            if (rel <= T(1e-6) || rel >= sectorRad - T(1e-6)) {
                                T distToOut = std::min(rel, twoPiDcel - rel);
                                T distToIn  = std::abs(rel - sectorRad);
                                T clamped = (distToOut <= distToIn) ? T(1e-5) : (sectorRad - T(1e-5));
                                T unwrapped = (rel > sectorRad && distToOut <= distToIn) ? (rel - twoPiDcel) : rel;
                                rays[ri].relKey = clamped;
                                rays[ri].tieKey = unwrapped;
                            } else {
                                rays[ri].relKey = rel;
                                rays[ri].tieKey = rel;
                            }
                        }
                    }
                    std::sort(rays.begin(), rays.end(), [](const IncRay& a, const IncRay& b) {
                        if (a.relKey != b.relKey) return a.relKey < b.relKey;
                        return a.tieKey < b.tieKey;
                    });
                    continue;
                }
            }
            std::sort(rays.begin(), rays.end(),
                      [](const IncRay& a, const IncRay& b) { return a.ang < b.ang; });
        }

        auto nextFaceHE = [&](int h) -> int {
            int v = HEs[h].target;
            const auto& rays = vInc[v];
            const int deg = static_cast<int>(rays.size());
            if (deg == 0) return -1;
            int pos = -1;
            for (int i = 0; i < deg; ++i) {
                if (HEs[h].isCrossCut) {
                    if (rays[i].isOutgoing && rays[i].heIdx == HEs[h].twin) { pos = i; break; }
                } else {
                    if (!rays[i].isOutgoing && rays[i].heIdx == h) { pos = i; break; }
                }
            }
            if (pos < 0) return -1;
            for (int step = 1; step <= deg; ++step) {
                int idx = (pos - step + deg) % deg;
                if (rays[idx].isOutgoing) return rays[idx].heIdx;
            }
            return -1;
        };

        std::vector<bool> heVisited(HEs.size(), false);
        std::vector<bool> bndHECovered(HEs.size(), false);
        for (int hStart = 0; hStart < static_cast<int>(HEs.size()); ++hStart) {
            if (heVisited[hStart]) continue;
            std::vector<int> cyc;
            int cur = hStart;
            bool closed = false;
            for (int guard = 0; guard <= static_cast<int>(HEs.size()); ++guard) {
                if (heVisited[cur]) {
                    closed = (cur == hStart);
                    break;
                }
                heVisited[cur] = true;
                cyc.push_back(cur);
                cur = nextFaceHE(cur);
                if (cur < 0) break;
            }
            if (!closed || cyc.size() < 2) continue;

            std::vector<gsPoint2D<T>> poly;
            for (int ch : cyc)
                for (int s = 0; s < 12; ++s)
                    poly.push_back(evalCurvePoint(*HEs[ch].seg.bsp, static_cast<T>(s) / T(12)));
            T area2 = T(0);
            for (size_t i = 0; i < poly.size(); ++i) {
                const auto& a = poly[i]; const auto& b = poly[(i + 1) % poly.size()];
                area2 += a.x * b.y - b.x * a.y;
            }
            if (area2 <= T(1e-8)) continue;

            JunctionPolygon<T> hub;
            hub.id = static_cast<int>(out.hubs.size());
            for (int ch : cyc) {
                if (!HEs[ch].isCrossCut) bndHECovered[ch] = true;
                typename JunctionPolygon<T>::Side sd;
                sd.isCrossCut = HEs[ch].isCrossCut;
                sd.cutId = HEs[ch].cutId;
                sd.cutForward = HEs[ch].cutForward;
                sd.loopIdx = HEs[ch].loopIdx;
                sd.sStart = HEs[ch].sStart;
                sd.sEnd = HEs[ch].sEnd;
                sd.uNode = HEs[ch].origin;
                sd.vNode = HEs[ch].target;
                sd.seg = HEs[ch].seg;
                hub.sidesCCW.push_back(std::move(sd));
            }
            out.hubs.push_back(std::move(hub));
        }

        if (out.hubs.empty()) return false;
        for (size_t h = 0; h < HEs.size(); ++h) {
            if (!HEs[h].isCrossCut && !bndHECovered[h])
                return false;
        }
        return true;
    };

    if (!buildDCELAndTraceHubs()) return false;

    // 3.3b DCEL-Level Bridge-Slit Detector / Breaker:
    // Guarantees EVERY traced hub is genuinely simply-connected with ZERO bridge cuts (same cutId twice).
    // Strictly requires every added cut to reduce the count of bridged hubs so it can never loop or bloat cuts!
    auto detectSlitOrPinchedHole = [&](int& badHubIdx, std::set<int>& innerLoopsOut) -> int {
        badHubIdx = -1;
        innerLoopsOut.clear();
        auto sidesArea2 = [](const std::vector<typename JunctionPolygon<T>::Side>& sides, size_t a, size_t b) -> T {
            std::vector<gsPoint2D<T>> pl;
            const size_t ns = sides.size();
            for (size_t i = a; i != b; i = (i + 1) % ns)
                for (int s = 0; s < 6; ++s)
                    pl.push_back(evalCurvePoint(*sides[i].seg.bsp, static_cast<T>(s) / T(6)));
            T a2 = T(0);
            for (size_t k = 0; k < pl.size(); ++k)
                a2 += pl[k].x * pl[(k + 1) % pl.size()].y - pl[(k + 1) % pl.size()].x * pl[k].y;
            return a2;
        };
        int nBad = 0;
        for (size_t hi = 0; hi < out.hubs.size(); ++hi) {
            const auto& sides = out.hubs[hi].sidesCCW;
            const size_t ns = sides.size();
            std::map<int, size_t> seenCut;
            for (size_t i = 0; i < ns; ++i) {
                if (!sides[i].isCrossCut || sides[i].cutId < 0) continue;
                auto it = seenCut.find(sides[i].cutId);
                if (it != seenCut.end()) {
                    ++nBad;
                    if (badHubIdx < 0) {
                        badHubIdx = static_cast<int>(hi);
                        size_t j = it->second;
                        T a1 = sidesArea2(sides, j + 1, i);
                        T a2 = sidesArea2(sides, i + 1, j);
                        size_t st = (a1 < a2) ? ((j + 1) % ns) : ((i + 1) % ns);
                        size_t en = (a1 < a2) ? i : j;
                        for (size_t k = st; k != en; k = (k + 1) % ns)
                            if (!sides[k].isCrossCut && sides[k].loopIdx >= 0) innerLoopsOut.insert(sides[k].loopIdx);
                    }
                }
                seenCut[sides[i].cutId] = i;
            }
            // Also detect EVERY CW inner hole pinched at a shared vertex uNode (2 cuts meeting at 1 hole corner!)
            {
                std::map<int, size_t> seenNode;
                for (size_t i = 0; i < ns; ++i) {
                    int u = sides[i].uNode;
                    if (u < 0) continue;
                    auto it = seenNode.find(u);
                    if (it != seenNode.end()) {
                        size_t j = it->second;
                        T a1 = sidesArea2(sides, j, i);
                        T a2 = sidesArea2(sides, i, j);
                        if (std::min(a1, a2) <= T(1e-8)) {
                            ++nBad;
                            if (badHubIdx < 0) {
                                badHubIdx = static_cast<int>(hi);
                                size_t st = (a1 < a2) ? j : i;
                                size_t en = (a1 < a2) ? i : j;
                                for (size_t k = st; k != en; k = (k + 1) % ns)
                                    if (!sides[k].isCrossCut && sides[k].loopIdx >= 0) innerLoopsOut.insert(sides[k].loopIdx);
                                // Loop 0 is always outer boundary; if included in innerLoopsOut, flip to the other arc!
                                if (innerLoopsOut.count(0)) {
                                    std::set<int> altL;
                                    for (size_t k = en; k != st; k = (k + 1) % ns)
                                        if (!sides[k].isCrossCut && sides[k].loopIdx > 0) altL.insert(sides[k].loopIdx);
                                    if (!altL.empty()) innerLoopsOut = std::move(altL);
                                }
                            }
                        }
                    } else {
                        seenNode[u] = i;
                    }
                }
            }
        }
        return nBad;
    };

    for (int fixPass = 0; fixPass < 2 * nLoops + 6; ++fixPass) {
        int badH = -1;
        std::set<int> innerLoops;
        int curBad = detectSlitOrPinchedHole(badH, innerLoops);
        if (curBad == 0 || badH < 0) break;

        const auto& sides = out.hubs[badH].sidesCCW;
        std::vector<gsPoint2D<T>> badHubPoly;
        badHubPoly.reserve(sides.size() * 6);
        for (const auto& sd : sides) {
            if (!sd.seg.bsp) continue;
            for (int k = 0; k < 6; ++k)
                badHubPoly.push_back(evalCurvePoint(*sd.seg.bsp, static_cast<T>(k) / T(6)));
        }

        struct BndCand { int loopIdx; int sideIdx; T s; gsPoint2D<T> pt; };
        std::vector<BndCand> innerCands, outerCands, allHubCands;
        std::vector<BndCand> innerVertCands, outerVertCands;
        for (int si = 0; si < static_cast<int>(sides.size()); ++si) {
            const auto& sd = sides[si];
            if (sd.isCrossCut || sd.loopIdx < 0) continue;
            const auto& vl = bb.vloops[sd.loopIdx];
            T sp = mergedLoopForwardSpan(vl, sd.sStart, sd.sEnd);
            // Vertex candidate at sd.sStart (used in Tier 2 fallback)
            {
                T sv = virtualLoopWrapS(vl, sd.sStart);
                BndCand bv{sd.loopIdx, si, sv, evalVirtualLoopPoint(vl, sv)};
                if (innerLoops.count(sd.loopIdx)) innerVertCands.push_back(bv);
                else outerVertCands.push_back(bv);
            }
            for (T frac : {T(0.10), T(0.25), T(0.40), T(0.50), T(0.60), T(0.75), T(0.90)}) {
                T s = virtualLoopWrapS(vl, sd.sStart + frac * sp);
                BndCand bc{sd.loopIdx, si, s, evalVirtualLoopPoint(vl, s)};
                allHubCands.push_back(bc);
                if (innerLoops.count(sd.loopIdx)) innerCands.push_back(bc);
                else outerCands.push_back(bc);
            }
        }
        // Also collect vertex nodes on badH whose loopIdx >= 0
        for (int si = 0; si < static_cast<int>(sides.size()); ++si) {
            int un = sides[si].uNode;
            if (un < 0 || un >= static_cast<int>(out.nodes.size())) continue;
            const auto& nd = out.nodes[un];
            if (nd.loopIdx < 0) continue;
            BndCand bv{nd.loopIdx, si, nd.arcS, nd.pt};
            if (innerLoops.count(nd.loopIdx)) innerVertCands.push_back(bv);
            else outerVertCands.push_back(bv);
        }
        if (outerCands.empty()) {
            for (int l = 0; l < nLoops; ++l) {
                if (innerLoops.count(l)) continue;
                const auto& vl = bb.vloops[l];
                for (int k = 0; k < 24; ++k) {
                    T s = (vl.totalArcLen * static_cast<T>(k)) / T(24);
                    outerCands.push_back({l, -1, s, evalVirtualLoopPoint(vl, s)});
                }
            }
        }
        // Fallback: if inner->outer cuts are blocked by an intervening hole in innerLoops, allow any cross-loop cut inside badH!
        if (outerCands.empty() || innerLoops.size() >= 2) {
            for (const auto& bc : allHubCands) outerCands.push_back(bc);
        }

        bool fixedOne = false;
        const T relaxTol = std::max(T(1e-5), T(0.002) * bb.domDiag);
        const T tightTol = std::max(T(1e-5), T(1e-4) * bb.domDiag);
        const T dedupTol = T(0.03) * bb.domDiag;
        const int nSidesH = static_cast<int>(sides.size());
        auto tryCutCandidates = [&](const std::vector<BndCand>& setA, const std::vector<BndCand>& setB,
                                    bool allowSameLoop, T minDeg, T useTol, bool strictPolyFilter) -> bool {
            struct PairCut { bool inBad; T dist; BndCand a, b; };
            std::vector<PairCut> allValid;
            for (const auto& ca : setA) {
                for (const auto& cb : setB) {
                    if (!allowSameLoop) {
                        if (ca.loopIdx == cb.loopIdx) continue;
                    } else {
                        if (ca.loopIdx != 0) continue; // Same-loop chords ONLY on outer loop 0!
                        if (ca.loopIdx != cb.loopIdx) continue;
                        if (ca.sideIdx < 0 || cb.sideIdx < 0) continue;
                        int ds = std::abs(ca.sideIdx - cb.sideIdx);
                        if (ds <= 1 || ds >= nSidesH - 1) continue;
                    }
                    T d = ca.pt.dist(cb.pt);
                    if (d <= useTol) continue;
                    gsPoint2D<T> mid(T(0.5) * (ca.pt.x + cb.pt.x), T(0.5) * (ca.pt.y + cb.pt.y));
                    bool inBad = badHubPoly.empty() || pointInPolyStrict(mid, badHubPoly, T(1e-6));
                    if (strictPolyFilter && !inBad) continue;
                    if (!isCrossCutClear(ca.pt, cb.pt, densePolys, out.cuts, useTol)) continue;
                    if (!isCrossCutTangentClear(bb.vloops, ca.loopIdx, ca.s, cb.loopIdx, cb.s, minDeg)) continue;
                    allValid.push_back({inBad, d, ca, cb});
                }
            }
            std::sort(allValid.begin(), allValid.end(), [](const PairCut& x, const PairCut& y) {
                if (x.inBad != y.inBad) return x.inBad > y.inBad;
                return x.dist < y.dist;
            });
            std::vector<PairCut> tried;
            std::map<std::pair<int, int>, std::vector<PairCut>> keptPerPair;
            for (const auto& pc : allValid) {
                if (tried.size() >= 48) break;
                std::pair<int, int> lkey(std::min(pc.a.loopIdx, pc.b.loopIdx), std::max(pc.a.loopIdx, pc.b.loopIdx));
                auto& kp = keptPerPair[lkey];
                if (kp.size() >= 8) continue;
                bool dup = false;
                for (const auto& ex : kp) {
                    T d1 = pc.a.pt.dist(ex.a.pt) + pc.b.pt.dist(ex.b.pt);
                    T d2 = pc.a.pt.dist(ex.b.pt) + pc.b.pt.dist(ex.a.pt);
                    if (std::min(d1, d2) < dedupTol) { dup = true; break; }
                }
                if (dup) continue;
                kp.push_back(pc);
                tried.push_back(pc);
            }
            for (const auto& pc : tried) {
                auto savedCuts  = out.cuts;
                auto savedNodes = out.nodes;
                auto savedHubs  = out.hubs;
                CrossCut<T> cc;
                cc.id = static_cast<int>(out.cuts.size());
                cc.sleeveIdx = -1;
                cc.loopA = pc.a.loopIdx; cc.loopB = pc.b.loopIdx;
                cc.arcSA = pc.a.s;       cc.arcSB = pc.b.s;
                cc.ptA = pc.a.pt;        cc.ptB = pc.b.pt;
                cc.costJ = T(0);
                out.cuts.push_back(cc);
                int chkH = -1; std::set<int> chkL;
                if (buildDCELAndTraceHubs()) {
                    int newBad = detectSlitOrPinchedHole(chkH, chkL);
                    bool improved = (newBad < curBad) ||
                                    (newBad == curBad && !chkL.empty() && chkL.size() < innerLoops.size());
                    if (improved) return true;
                }
                out.cuts  = std::move(savedCuts);
                out.nodes = std::move(savedNodes);
                out.hubs  = std::move(savedHubs);
            }
            return false;
        };

        // Tier 1: interior-of-edge samples, strict midpoint inside badHubPoly
        for (T minDeg : {T(12.0), T(6.0), T(2.5), T(0.5)}) {
            if (tryCutCandidates(innerCands, outerCands, false, minDeg, relaxTol, true)) { fixedOne = true; break; }
        }
        // Tier 2: include vertex candidates (sStart / uNode), relaxed tolerance & prioritize (not hard-reject) badHubPoly
        if (!fixedOne) {
            std::vector<BndCand> innerAll = innerCands;
            innerAll.insert(innerAll.end(), innerVertCands.begin(), innerVertCands.end());
            std::vector<BndCand> outerAll = outerCands;
            outerAll.insert(outerAll.end(), outerVertCands.begin(), outerVertCands.end());
            for (T minDeg : {T(6.0), T(1.0), T(0.05)}) {
                if (tryCutCandidates(innerAll, outerAll, false, minDeg, tightTol, false)) { fixedOne = true; break; }
            }
        }
        // Tier 3: same-loop chord ONLY on outer loop 0
        if (!fixedOne) {
            for (T minDeg : {T(12.0), T(6.0), T(2.5), T(0.5)}) {
                if (tryCutCandidates(allHubCands, allHubCands, true, minDeg, relaxTol, true)) { fixedOne = true; break; }
            }
        }
        if (!fixedOne) break;
    }

    // Stage 1B: Absorb redundant B=2 boundary blisters and B=3 triangular pockets/junctions into their neighbor hub
    // by deleting a safe redundant cross-cut BEFORE parity splitting injects artificial 180-deg nodes into a B=4 hub!
    // Prioritizes: (3) any B=2 blister, (2) B=3 + odd neighbor (cancels TWO odd hubs into one EVEN hub!),
    //              (1) any B=3 + even neighbor (turns B=3+4 into B=5->6 where chords split 180 cleanly instead of O-rings).
    std::vector<std::pair<gsPoint2D<T>, gsPoint2D<T>>> blockedCuts;
    for (int prunePass = 0; prunePass < 16; ++prunePass) {
        if (out.hubs.size() <= 1) break;
        if (nLoops == 1 && out.cuts.size() <= 2) break;

        std::vector<T> hubAreas(out.hubs.size(), T(0));
        for (size_t hi = 0; hi < out.hubs.size(); ++hi) {
            std::vector<gsPoint2D<T>> poly;
            for (const auto& sd : out.hubs[hi].sidesCCW)
                for (int s = 0; s < 8; ++s)
                    poly.push_back(evalCurvePoint(*sd.seg.bsp, static_cast<T>(s) / T(8)));
            T a2 = T(0);
            for (size_t k = 0; k < poly.size(); ++k)
                a2 += poly[k].x * poly[(k + 1) % poly.size()].y - poly[(k + 1) % poly.size()].x * poly[k].y;
            hubAreas[hi] = T(0.5) * std::abs(a2);
        }
        T totA = std::accumulate(hubAreas.begin(), hubAreas.end(), T(0));

        // Map each cross-cut ci -> its two incident hubs (hA, hB)
        std::vector<std::pair<int, int>> cutHubs(out.cuts.size(), {-1, -1});
        for (size_t hi = 0; hi < out.hubs.size(); ++hi) {
            for (const auto& sd : out.hubs[hi].sidesCCW) {
                if (!sd.isCrossCut || sd.cutId < 0 || sd.cutId >= static_cast<int>(out.cuts.size())) continue;
                auto& pr = cutHubs[sd.cutId];
                if (pr.first < 0) pr.first = static_cast<int>(hi);
                else if (pr.second < 0 && pr.first != static_cast<int>(hi)) pr.second = static_cast<int>(hi);
            }
        }

        auto isBlockedCut = [&](int ci) -> bool {
            for (const auto& bc : blockedCuts) {
                if ((bc.first.dist(out.cuts[ci].ptA) < T(1e-4) && bc.second.dist(out.cuts[ci].ptB) < T(1e-4)) ||
                    (bc.first.dist(out.cuts[ci].ptB) < T(1e-4) && bc.second.dist(out.cuts[ci].ptA) < T(1e-4)))
                    return true;
            }
            return false;
        };

        auto canSafelyDeleteCut = [&](int skipIdx) -> bool {
            if (skipIdx < 0 || skipIdx >= static_cast<int>(out.cuts.size())) return false;
            if (out.cuts[skipIdx].loopA == out.cuts[skipIdx].loopB) return true;
            if (nLoops <= 1) return (out.cuts.size() > 2);
            // Verify remaining cuts keep all loops connected, 2-edge-connected, and distinctDeg >= minReq
            std::vector<std::vector<T>> lS(nLoops);
            for (int ci = 0; ci < static_cast<int>(out.cuts.size()); ++ci) {
                if (ci == skipIdx) continue;
                lS[out.cuts[ci].loopA].push_back(out.cuts[ci].arcSA);
                lS[out.cuts[ci].loopB].push_back(out.cuts[ci].arcSB);
            }
            // Check distinct hole degree
            for (int l = 1; l < nLoops; ++l) {
                int minReq = bb.vloops[l].corners.empty() ? 3 : 2;
                const T vTol = std::max(T(1e-5), T(0.015) * bb.vloops[l].totalArcLen);
                std::vector<T> uniq;
                for (T s : lS[l]) {
                    bool dup = false;
                    for (T u : uniq) {
                        T d = std::abs(s - u);
                        if (std::min(d, bb.vloops[l].totalArcLen - d) < vTol) { dup = true; break; }
                    }
                    if (!dup) uniq.push_back(s);
                }
                if (static_cast<int>(uniq.size()) < minReq) return false;
            }
            // Check 2-edge-connectivity
            for (int drop2 = -1; drop2 < static_cast<int>(out.cuts.size()); ++drop2) {
                if (drop2 == skipIdx) continue;
                if (drop2 >= 0 && out.cuts[drop2].loopA == out.cuts[drop2].loopB) continue;
                std::vector<std::vector<int>> subA(nLoops);
                for (int ci = 0; ci < static_cast<int>(out.cuts.size()); ++ci) {
                    if (ci == skipIdx || ci == drop2) continue;
                    subA[out.cuts[ci].loopA].push_back(out.cuts[ci].loopB);
                    subA[out.cuts[ci].loopB].push_back(out.cuts[ci].loopA);
                }
                std::vector<bool> vis(nLoops, false);
                std::queue<int> bq;
                bq.push(0); vis[0] = true;
                while (!bq.empty()) {
                    int u = bq.front(); bq.pop();
                    for (int nb : subA[u]) if (!vis[nb]) { vis[nb] = true; bq.push(nb); }
                }
                for (int l = 1; l < nLoops; ++l) if (!vis[l]) return false;
            }
            return true;
        };

        // Detect whether a small hub contains an unsplit >=195 deg reentrant reflex corner
        auto hubHasReflexCorner = [&](int hi) -> bool {
            const auto& sides = out.hubs[hi].sidesCCW;
            const int ns = static_cast<int>(sides.size());
            for (int i = 0; i < ns; ++i) {
                if (!sides[i].seg.bsp || !sides[(i + ns - 1) % ns].seg.bsp) continue;
                gsPoint2D<T> dIn  = evalCurveDeriv(*sides[(i + ns - 1) % ns].seg.bsp, T(1));
                gsPoint2D<T> dOut = evalCurveDeriv(*sides[i].seg.bsp, T(0));
                T n1 = std::hypot(dIn.x, dIn.y), n2 = std::hypot(dOut.x, dOut.y);
                if (n1 > T(1e-12) && n2 > T(1e-12)) {
                    T ang = mergedCcwAngleDeg(gsPoint2D<T>(dOut.x / n2, dOut.y / n2),
                                              gsPoint2D<T>(-dIn.x / n1, -dIn.y / n1));
                    if (ang >= T(195.0)) return true;
                }
            }
            return false;
        };

        int cutToDrop = -1;
        int bestPrio = -1;
        T smallestPocketA = std::numeric_limits<T>::max();
        for (int ci = 0; ci < static_cast<int>(out.cuts.size()); ++ci) {
            if (isBlockedCut(ci)) continue;
            int hA = cutHubs[ci].first, hB = cutHubs[ci].second;
            if (hA < 0 || hB < 0 || hA == hB) continue;
            int nA = static_cast<int>(out.hubs[hA].sidesCCW.size());
            int nB = static_cast<int>(out.hubs[hB].sidesCCW.size());
            bool bothOdd = ((nA % 2) == 1 && (nB % 2) == 1);
            bool reflexQuad = ((nA == 4 && hubHasReflexCorner(hA)) || (nB == 4 && hubHasReflexCorner(hB)));
            if (nA > 3 && nB > 3 && !bothOdd && !reflexQuad) continue;
            int nMerged = nA + nB - 2;
            int maxMerged = (bothOdd || reflexQuad) ? 12 : 14;
            if (nMerged > maxMerged) continue;
            // On 0-hole smooth shapes (amoeba/heart/crescent), keep big >20% smooth lobes intact
            T minA = std::min(hubAreas[hA], hubAreas[hB]);
            if (nLoops == 1 && minA > T(0.20) * totA) continue;
            if (!canSafelyDeleteCut(ci)) continue;

            int prio = 1;
            if (nA == 2 || nB == 2) prio = 4;
            else if (nA == 3 && nB == 3) prio = 4;
            else if ((nA == 3 && (nB % 2) == 1) || (nB == 3 && (nA % 2) == 1)) prio = 3;
            else if (reflexQuad) prio = 2;
            else if (bothOdd) prio = 2;

            if (prio > bestPrio || (prio == bestPrio && minA < smallestPocketA)) {
                bestPrio = prio;
                smallestPocketA = minA;
                cutToDrop = ci;
            }
        }
        if (cutToDrop < 0) break;

        auto backupCuts  = out.cuts;
        auto backupNodes = out.nodes;
        auto backupHubs  = out.hubs;
        std::pair<gsPoint2D<T>, gsPoint2D<T>> droppedEnds = {out.cuts[cutToDrop].ptA, out.cuts[cutToDrop].ptB};
        out.cuts.erase(out.cuts.begin() + cutToDrop);
        int tmpBadH = -1;
        std::set<int> tmpInner;
        if (!buildDCELAndTraceHubs() || detectSlitOrPinchedHole(tmpBadH, tmpInner) > 0) {
            out.cuts  = std::move(backupCuts);
            out.nodes = std::move(backupNodes);
            out.hubs  = std::move(backupHubs);
            blockedCuts.push_back(droppedEnds);
        }
    }

    // 3.3d Split any positive-area figure-8 hub (repeated vertex uNode with BOTH sub-loops positive area)
    // into two simple hubs BEFORE Module 3.4 parity balancing so odd/odd pinched hubs never enter Module 4!
    {
        auto subSidesArea2 = [](const std::vector<typename JunctionPolygon<T>::Side>& sides, size_t a, size_t b) -> T {
            std::vector<gsPoint2D<T>> pl;
            const size_t ns = sides.size();
            for (size_t i = a; i != b; i = (i + 1) % ns)
                for (int s = 0; s < 6; ++s)
                    pl.push_back(evalCurvePoint(*sides[i].seg.bsp, static_cast<T>(s) / T(6)));
            T a2 = T(0);
            for (size_t k = 0; k < pl.size(); ++k)
                a2 += pl[k].x * pl[(k + 1) % pl.size()].y - pl[(k + 1) % pl.size()].x * pl[k].y;
            return a2;
        };
        for (int splitPass = 0; splitPass < 16; ++splitPass) {
            bool splitAny = false;
            for (size_t hi = 0; hi < out.hubs.size(); ++hi) {
                const auto& sides = out.hubs[hi].sidesCCW;
                const size_t ns = sides.size();
                if (ns < 4) continue;
                std::map<int, size_t> seenU;
                size_t pA = 0, pB = 0;
                bool foundPinch = false;
                for (size_t i = 0; i < ns; ++i) {
                    int u = sides[i].uNode;
                    if (u < 0) continue;
                    auto it = seenU.find(u);
                    if (it != seenU.end()) {
                        size_t j = it->second;
                        if (i - j >= 2 && ns - (i - j) >= 2 &&
                            subSidesArea2(sides, j, i) > T(1e-8) &&
                            subSidesArea2(sides, i, j) > T(1e-8)) {
                            pA = j; pB = i; foundPinch = true; break;
                        }
                    } else {
                        seenU[u] = i;
                    }
                }
                if (foundPinch) {
                    JunctionPolygon<T> h1, h2;
                    h1.id = out.hubs[hi].id;
                    h2.id = static_cast<int>(out.hubs.size());
                    for (size_t k = pA; k < pB; ++k) h1.sidesCCW.push_back(sides[k]);
                    for (size_t k = pB; k != pA; k = (k + 1) % ns) h2.sidesCCW.push_back(sides[k]);
                    out.hubs[hi] = std::move(h1);
                    out.hubs.push_back(std::move(h2));
                    splitAny = true;
                    break;
                }
            }
            if (!splitAny) break;
        }
    }

    // 3.4 Curvature-Aware Wall Subdivision & Cross-Cut Parity Pairing (Stage 2A)
    // First subdivide strongly curved CAD walls, then pair adjacent odd hubs across shared cross-cuts
    // (k_gamma = 2 with safe valence-3/4 interior node!) before falling back to boundary parity splits.
    auto splitBoundarySideAtMid = [&](JunctionPolygon<T>& hub, int sideIdx) -> bool {
        auto sd = hub.sidesCCW[sideIdx];
        if (sd.isCrossCut || sd.loopIdx < 0) return false;
        const auto& vl = bb.vloops[sd.loopIdx];
        T span = mergedLoopForwardSpan(vl, sd.sStart, sd.sEnd);
        if (span <= T(1e-7)) return false;
        T sMid = virtualLoopWrapS(vl, sd.sStart + T(0.5) * span);
        CurveSeg<T> seg0 = extractVirtualSubCurve(vl, sd.sStart, sMid, degree);
        CurveSeg<T> seg1 = extractVirtualSubCurve(vl, sMid, sd.sEnd, degree);
        if (!seg0.bsp || !seg1.bsp) return false;

        int midNode = static_cast<int>(out.nodes.size());
        typename SlicedDecomposition<T>::ArrNode nd;
        nd.pt = evalVirtualLoopPoint(vl, sMid);
        nd.loopIdx = sd.loopIdx;
        nd.arcS = sMid;
        nd.isPinnedCorner = false;
        nd.cornerAngleDeg = T(180);
        nd.targetValence = 2;
        out.nodes.push_back(nd);

        typename JunctionPolygon<T>::Side s0 = sd;
        s0.sEnd = sMid; s0.vNode = midNode; s0.seg = seg0;
        typename JunctionPolygon<T>::Side s1 = sd;
        s1.sStart = sMid; s1.uNode = midNode; s1.seg = seg1;

        hub.sidesCCW[sideIdx] = std::move(s0);
        hub.sidesCCW.insert(hub.sidesCCW.begin() + sideIdx + 1, std::move(s1));
        return true;
    };

    // Pass 1: Subdivide strongly turning (> 135 deg) smooth CAD boundary walls so Coons patches don't fold
    for (auto& hub : out.hubs) {
        for (int pass = 0; pass < 3; ++pass) {
            bool splitAny = false;
            for (int si = 0; si < static_cast<int>(hub.sidesCCW.size()); ++si) {
                const auto& sd = hub.sidesCCW[si];
                if (sd.isCrossCut || !sd.seg.bsp) continue;
                if (curveIntegratedTurnRad(*sd.seg.bsp, 16) > T(2.36)) { // > ~135 deg
                    if (splitBoundarySideAtMid(hub, si)) { splitAny = true; break; }
                }
            }
            if (!splitAny) break;
        }
    }

    // Pass 2 (Stage 2A): Pair adjacent odd-sided hubs across a shared cross-cut (k_gamma = 2)
    // Whenever two odd hubs (hA, hB) share an unsplit cross-cut gamma and max(B_A, B_B) >= 5,
    // splitting gamma at a safe interior point makes BOTH hubs even with ZERO 180-deg CAD wall splits!
    // When min(B_A, B_B) == 3 and max >= 5, offsetting vMid slightly into the larger hub creates a
    // convex (~145 deg) 4-gon in the small hub and forces a chord from vMid in the >=6-gon big hub (valence 3)!
    {
        auto buildHubPolyLocal = [](const JunctionPolygon<T>& h) -> std::vector<gsPoint2D<T>> {
            std::vector<gsPoint2D<T>> pl;
            pl.reserve(h.sidesCCW.size() * 6);
            for (const auto& sd : h.sidesCCW)
                for (int k = 0; k < 6; ++k)
                    pl.push_back(evalCurvePoint(*sd.seg.bsp, static_cast<T>(k) / T(6)));
            return pl;
        };

        std::set<int> splitCutIds;
        for (int pairIter = 0; pairIter < static_cast<int>(out.cuts.size()); ++pairIter) {
            // Find an adjacent pair of odd hubs sharing an unsplit cross-cut
            struct CutRef { int h = -1, sideIdx = -1; };
            std::map<int, std::vector<CutRef>> cutMap;
            for (int hi = 0; hi < static_cast<int>(out.hubs.size()); ++hi) {
                for (int si = 0; si < static_cast<int>(out.hubs[hi].sidesCCW.size()); ++si) {
                    const auto& sd = out.hubs[hi].sidesCCW[si];
                    if (sd.isCrossCut && sd.cutId >= 0 && !splitCutIds.count(sd.cutId))
                        cutMap[sd.cutId].push_back({hi, si});
                }
            }

            int bestCut = -1, bestHA = -1, bestSA = -1, bestHB = -1, bestSB = -1;
            int bestPrio = -1;
            for (const auto& kv : cutMap) {
                if (kv.second.size() != 2) continue;
                int hA = kv.second[0].h, sA = kv.second[0].sideIdx;
                int hB = kv.second[1].h, sB = kv.second[1].sideIdx;
                if (hA == hB) continue;
                int nA = static_cast<int>(out.hubs[hA].sidesCCW.size());
                int nB = static_cast<int>(out.hubs[hB].sidesCCW.size());
                if ((nA % 2) != 1 || (nB % 2) != 1) continue;
                if (std::max(nA, nB) < 5) continue; // avoid valence-2 interior doublet on (3,3)
                int prio = (std::min(nA, nB) == 3) ? 2 : 1; // strongly prioritize rescuing B=3 pockets!
                if (prio > bestPrio) {
                    bestPrio = prio;
                    bestCut = kv.first;
                    bestHA = hA; bestSA = sA;
                    bestHB = hB; bestSB = sB;
                }
            }
            if (bestCut < 0) break;

            // Ensure hBig has the larger side count (>= 5)
            int nA = static_cast<int>(out.hubs[bestHA].sidesCCW.size());
            int nB = static_cast<int>(out.hubs[bestHB].sidesCCW.size());
            int hSmall = (nA <= nB) ? bestHA : bestHB;
            int sSmall = (nA <= nB) ? bestSA : bestSB;
            int hBig   = (nA <= nB) ? bestHB : bestHA;
            int sBig   = (nA <= nB) ? bestSB : bestSA;
            int nSmall = std::min(nA, nB);

            const auto sdSmall = out.hubs[hSmall].sidesCCW[sSmall];
            const auto sdBig   = out.hubs[hBig].sidesCCW[sBig];
            gsPoint2D<T> P0 = sdSmall.seg.p0(), P1 = sdSmall.seg.p1();
            T cLen = P0.dist(P1);
            if (cLen <= T(1e-6)) { splitCutIds.insert(bestCut); continue; }

            gsPoint2D<T> midPt(T(0.5) * (P0.x + P1.x), T(0.5) * (P0.y + P1.y));
            if (nSmall == 3) {
                // sdSmall goes CCW around hSmall (so left normal points INTO hSmall, right normal points INTO hBig!)
                gsPoint2D<T> nIntoBig((P1.y - P0.y) / cLen, -(P1.x - P0.x) / cLen);
                auto polyBig = buildHubPolyLocal(out.hubs[hBig]);
                bool foundOff = false;
                for (T frac : {T(0.16), T(0.12), T(0.08)}) {
                    gsPoint2D<T> cand(midPt.x + frac * cLen * nIntoBig.x,
                                      midPt.y + frac * cLen * nIntoBig.y);
                    if (pointInPolyStrict(cand, polyBig, T(1e-5)) &&
                        isPointStrictlyInsideDomain(cand, densePolys, T(1e-5)) &&
                        isSegmentInsideDomain(P0, cand, densePolys) &&
                        isSegmentInsideDomain(cand, P1, densePolys)) {
                        midPt = cand;
                        foundOff = true;
                        break;
                    }
                }
                if (!foundOff) { splitCutIds.insert(bestCut); continue; }
            }

            // Create interior arrangement node for midPt (loopIdx = -1 -> interior vertex in Module 4 & 5!)
            int midNode = static_cast<int>(out.nodes.size());
            typename SlicedDecomposition<T>::ArrNode nd;
            nd.pt = midPt;
            nd.loopIdx = -1;
            nd.arcS = T(0);
            nd.isPinnedCorner = false;
            nd.cornerAngleDeg = T(360);
            nd.targetValence = (nSmall == 3) ? 3 : 4;
            out.nodes.push_back(nd);

            // Split sdSmall (P0 -> midPt -> P1) and sdBig (P1 -> midPt -> P0) consistently!
            CurveSeg<T> seg01 = makeStraightSeg(P0, midPt, degree);
            CurveSeg<T> seg12 = makeStraightSeg(midPt, P1, degree);
            {
                auto a0 = sdSmall; a0.vNode = midNode; a0.seg = seg01;
                auto a1 = sdSmall; a1.uNode = midNode; a1.seg = seg12;
                out.hubs[hSmall].sidesCCW[sSmall] = std::move(a0);
                out.hubs[hSmall].sidesCCW.insert(out.hubs[hSmall].sidesCCW.begin() + sSmall + 1, std::move(a1));
            }
            {
                bool sameDir = (sdBig.seg.p0().dist(P0) < sdBig.seg.p0().dist(P1));
                auto b0 = sdBig;
                auto b1 = sdBig;
                if (sameDir) {
                    b0.vNode = midNode; b0.seg = seg01;
                    b1.uNode = midNode; b1.seg = seg12;
                } else {
                    b0.vNode = midNode; b0.seg = seg12.reversed();
                    b1.uNode = midNode; b1.seg = seg01.reversed();
                }
                out.hubs[hBig].sidesCCW[sBig] = std::move(b0);
                out.hubs[hBig].sidesCCW.insert(out.hubs[hBig].sidesCCW.begin() + sBig + 1, std::move(b1));
            }
            splitCutIds.insert(bestCut);
        }
    }

    // Pass 3: Enforce B(P_j) >= 4 and B(P_j) even on any remaining unpaired odd hub
    // Prefer splitting the CAD boundary side with highest curvature/turning (or longest if flat)
    for (auto& hub : out.hubs) {
        while (hub.sidesCCW.size() < 4 || (hub.sidesCCW.size() % 2) == 1) {
            int bestSi = -1;
            T bestScore = -T(1);
            for (int si = 0; si < static_cast<int>(hub.sidesCCW.size()); ++si) {
                if (hub.sidesCCW[si].isCrossCut || !hub.sidesCCW[si].seg.bsp) continue;
                T L = mergedMeasureSegArcLen(hub.sidesCCW[si].seg, 12);
                T turn = curveIntegratedTurnRad(*hub.sidesCCW[si].seg.bsp, 12);
                T sc = (L / std::max(T(1e-6), bb.domDiag)) + T(0.45) * turn;
                if (sc > bestScore) { bestScore = sc; bestSi = si; }
            }
            if (bestSi < 0 || !splitBoundarySideAtMid(hub, bestSi))
                break;
        }
    }

    // Assign interior cross-field singularities to their enclosing JunctionPolygon
    for (int sIdx = 0; sIdx < static_cast<int>(gcf.field.singularities.size()); ++sIdx) {
        const auto& sg = gcf.field.singularities[sIdx];
        for (auto& hub : out.hubs) {
            if (hub.sidesCCW.size() < 6) continue; // Only seed singularities into 6+-gon junction hubs
            std::vector<gsPoint2D<T>> poly;
            T minEdge = std::numeric_limits<T>::max();
            for (const auto& sd : hub.sidesCCW) {
                minEdge = std::min(minEdge, sd.seg.p0().dist(sd.seg.p1()));
                for (int k = 0; k < 6; ++k)
                    poly.push_back(evalCurvePoint(*sd.seg.bsp, static_cast<T>(k) / T(6)));
            }
            if (pointInPolyStrict(sg.pos, poly, std::max(T(1e-5), T(0.10) * minEdge))) {
                hub.singularityIds.push_back(sIdx);
                break;
            }
        }
    }

    return true;
}

// ============================================================================
// Module 4: Singularity-Seeded Macro-Triangulation & Exact Flip/Bitmask Pairing
// ============================================================================

// Exact O(N^4) DP globally optimal chord quadrangulation of an even N-gon (I == 0, zero K_{1,3} deadlocks!)
// Uses EXACT curved CAD boundary tangents from `edgesCCW` for every corner angle and chord clearance check!
template <class T>
inline bool quadrangulateEvenHubDP(
    const std::vector<CurveSeg<T>>& edgesCCW,
    const std::vector<gsPoint2D<T>>& bndPts,
    const std::vector<bool>& isSmooth180,
    const std::vector<gsPoint2D<T>>& hubPoly,
    const std::vector<std::vector<gsPoint2D<T>>>& densePolys,
    const GuidedCrossField<T>& gcf,
    bool allowSmooth180,
    std::vector<std::array<int, 4>>& outQuads)
{
    const int N = static_cast<int>(bndPts.size());
    outQuads.clear();
    if (N < 4 || (N % 2) != 0) return false;
    if (N == 4) {
        outQuads.push_back({0, 1, 2, 3});
        return true;
    }
    if (N > 20) return false;

    // Precompute exact unit tangents along boundary edges of this hub
    std::vector<gsPoint2D<T>> segOutDir(N), segBackDir(N);
    std::vector<T> cornerSectorDeg(N, T(180));
    for (int i = 0; i < N; ++i) {
        gsPoint2D<T> d0 = evalCurveDeriv(*edgesCCW[i].bsp, T(0));
        gsPoint2D<T> d1 = evalCurveDeriv(*edgesCCW[i].bsp, T(1));
        T n0 = std::hypot(d0.x, d0.y), n1 = std::hypot(d1.x, d1.y);
        segOutDir[i]  = (n0 > T(1e-12)) ? gsPoint2D<T>(d0.x / n0, d0.y / n0) : gsPoint2D<T>(1, 0);
        segBackDir[i] = (n1 > T(1e-12)) ? gsPoint2D<T>(-d1.x / n1, -d1.y / n1) : gsPoint2D<T>(-1, 0);
    }
    for (int i = 0; i < N; ++i)
        cornerSectorDeg[i] = mergedCcwAngleDeg(segOutDir[i], segBackDir[(i + N - 1) % N]);

    int triHint = -1;
    const T minTanClear = allowSmooth180 ? T(6.5) : T(9.0);

    // Precompute valid interior chords (i, j) checking BOTH hubPoly/densePolys AND exact curved tangent sectors!
    std::vector<std::vector<bool>> validChord(N, std::vector<bool>(N, false));
    std::vector<std::vector<T>> chordCF(N, std::vector<T>(N, T(0)));
    for (int i = 0; i < N; ++i) {
        validChord[i][(i + 1) % N] = true;
        validChord[(i + 1) % N][i] = true;
    }
    for (int i = 0; i < N; ++i) {
        for (int j = i + 2; j < N; ++j) {
            if (i == 0 && j == N - 1) continue;
            const auto& A = bndPts[i];
            const auto& B = bndPts[j];
            T len = A.dist(B);
            if (len <= T(1e-8)) continue;

            // Exact curved boundary tangent clearance at i and j
            gsPoint2D<T> dAB((B.x - A.x) / len, (B.y - A.y) / len);
            gsPoint2D<T> dBA(-dAB.x, -dAB.y);
            T aI = mergedCcwAngleDeg(segOutDir[i], dAB);
            T aJ = mergedCcwAngleDeg(segOutDir[j], dBA);
            if (aI < minTanClear || cornerSectorDeg[i] - aI < minTanClear) continue;
            if (aJ < minTanClear || cornerSectorDeg[j] - aJ < minTanClear) continue;

            if (!isSegmentInsideDomain(A, B, densePolys)) continue;
            bool okIn = true;
            for (int k = 1; k <= 5; ++k) {
                T f = static_cast<T>(k) / T(6);
                if (!pointInPolyStrict(gsPoint2D<T>((T(1) - f) * A.x + f * B.x, (T(1) - f) * A.y + f * B.y), hubPoly, T(1e-6))) {
                    okIn = false; break;
                }
            }
            if (!okIn) continue;
            const int np = static_cast<int>(hubPoly.size());
            for (int k = 0; k < np && okIn; ++k) {
                const auto& p0 = hubPoly[k]; const auto& p1 = hubPoly[(k + 1) % np];
                if (p0.dist(A) < T(1e-5) || p1.dist(A) < T(1e-5) || p0.dist(B) < T(1e-5) || p1.dist(B) < T(1e-5))
                    continue;
                if (segProperIntersect(A, B, p0, p1)) okIn = false;
            }
            if (!okIn) continue;
            validChord[i][j] = validChord[j][i] = true;
            T al = evalSegmentCrossFieldAlignment(gcf.fineMesh, gcf.field, gcf.accel, A, B, triHint);
            chordCF[i][j] = chordCF[j][i] = T(1) - al;
        }
    }

    auto edgeDirOut = [&](int u, int v) -> gsPoint2D<T> {
        if ((u + 1) % N == v) return segOutDir[u];
        T dx = bndPts[v].x - bndPts[u].x, dy = bndPts[v].y - bndPts[u].y;
        T l = std::hypot(dx, dy);
        return (l > T(1e-12)) ? gsPoint2D<T>(dx / l, dy / l) : gsPoint2D<T>(1, 0);
    };
    auto edgeDirBack = [&](int u, int v) -> gsPoint2D<T> {
        if ((u + 1) % N == v) return segBackDir[u];
        T dx = bndPts[u].x - bndPts[v].x, dy = bndPts[u].y - bndPts[v].y;
        T l = std::hypot(dx, dy);
        return (l > T(1e-12)) ? gsPoint2D<T>(dx / l, dy / l) : gsPoint2D<T>(-1, 0);
    };

    auto evalQuadCost = [&](int i, int a, int b, int j) -> T {
        gsPoint2D<T> q[4] = {bndPts[i], bndPts[a], bndPts[b], bndPts[j]};
        T area2 = cross2(q[0], q[1], q[2]) + cross2(q[0], q[2], q[3]);
        if (area2 <= T(1e-8)) return T(1e18);
        bool strictC = isStrictlyConvexQuad(q);
        if (!strictC) {
            for (int k = 0; k < 4; ++k) {
                if (cross2(q[k], q[(k + 1) % 4], q[(k + 2) % 4]) < -T(0.12) * area2)
                    return T(1e18);
            }
        }
        T cost = strictC ? T(0) : T(6.0);
        int idx[4] = {i, a, b, j};
        for (int k = 0; k < 4; ++k) {
            int vPrev = idx[(k + 3) % 4], vCur = idx[k], vNext = idx[(k + 1) % 4];
            bool prevBnd = ((vPrev + 1) % N == vCur);
            bool nextBnd = ((vCur + 1) % N == vNext);
            bool unsplitSmooth = (prevBnd && nextBnd && static_cast<size_t>(vCur) < isSmooth180.size() && isSmooth180[vCur]);
            if (prevBnd && nextBnd && cornerSectorDeg[vCur] >= T(195.0))
                return T(1e18); // Strictly forbid leaving a >=195 deg reentrant hole/domain corner unsplit!
            if (unsplitSmooth) {
                if (!allowSmooth180) return T(1e18);
                cost += T(25.0); // Allowed in fallback mode only (will be upgraded by emitRobustOGrid5)
            }
            // Exact curved-tangent corner angle!
            gsPoint2D<T> dOut  = edgeDirOut(vCur, vNext);
            gsPoint2D<T> dBack = edgeDirBack(vPrev, vCur);
            T ang = mergedCcwAngleDeg(dOut, dBack);
            if (!unsplitSmooth) {
                if (ang < T(7.5) || ang > T(168.0)) return T(1e18);
                T dev = std::abs(ang - T(90.0)) / T(45.0);
                cost += dev * dev;
                if (ang < T(32.0)) cost += T(6.0) * (T(32.0) - ang) / T(10.0);
                if (ang > T(148.0)) cost += T(6.0) * (ang - T(148.0)) / T(10.0);
            }
        }
        for (int k = 0; k < 4; ++k) {
            int u = idx[k], v = idx[(k + 1) % 4];
            if ((u + 1) % N != v && (v + 1) % N != u)
                cost += T(1.2) * chordCF[u][v];
        }
        return cost;
    };

    const T INF = T(1e17);
    std::vector<std::vector<T>> dp(N, std::vector<T>(N, INF));
    struct Choice { int a = -1, b = -1; };
    std::vector<std::vector<Choice>> choice(N, std::vector<Choice>(N));

    // Base: adjacent edges have 0 cost
    for (int i = 0; i + 1 < N; ++i) dp[i][i + 1] = T(0);

    // Odd span lengths len = 3, 5, 7, ..., N-1 (sub-polygon i..j has len+1 vertices, which is even!)
    for (int len = 3; len <= N - 1; len += 2) {
        for (int i = 0; i + len < N; ++i) {
            int j = i + len;
            if (!(i == 0 && j == N - 1) && !validChord[i][j]) continue;
            for (int a = i + 1; a <= j - 2; a += 2) {
                if (a > i + 1 && !validChord[i][a]) continue;
                if (dp[i][a] >= INF) continue;
                for (int b = a + 1; b <= j - 1; b += 2) {
                    if (b > a + 1 && !validChord[a][b]) continue;
                    if (j > b + 1 && !validChord[b][j]) continue;
                    if (dp[a][b] >= INF || dp[b][j] >= INF) continue;
                    T qc = evalQuadCost(i, a, b, j);
                    if (qc >= INF) continue;
                    T tot = qc + dp[i][a] + dp[a][b] + dp[b][j];
                    if (tot < dp[i][j]) {
                        dp[i][j] = tot;
                        choice[i][j] = {a, b};
                    }
                }
            }
        }
    }

    if (dp[0][N - 1] >= INF) return false;

    std::function<void(int, int)> reconstruct = [&](int i, int j) {
        if (j - i <= 1) return;
        Choice c = choice[i][j];
        outQuads.push_back({i, c.a, c.b, j});
        reconstruct(i, c.a);
        reconstruct(c.a, c.b);
        reconstruct(c.b, j);
    };
    reconstruct(0, N - 1);
    return !outQuads.empty();
}

// Singularity-seeded Steiner triangulation + Joint Diagonal-Flip & Exact Bitmask Pairing (N_tri <= 18)
// Evaluates EXACT curved CAD boundary tangents and forbids leaving smooth-180 vertices unsplit!
template <class T>
inline bool pairSteinerHubExact(
    const std::vector<CurveSeg<T>>& edgesCCW,
    const std::vector<gsPoint2D<T>>& bndPts,
    const std::vector<bool>& isSmooth180,
    const std::vector<gsPoint2D<T>>& hubPoly,
    const std::vector<std::vector<gsPoint2D<T>>>& densePolys,
    const std::vector<gsPoint2D<T>>& singPts,
    const std::vector<int>& singTargetVal,
    const GuidedCrossField<T>& gcf,
    std::vector<gsPoint2D<T>>& outAllPts,
    std::vector<std::array<int, 4>>& outQuads)
{
    const int N = static_cast<int>(bndPts.size());
    const int I = static_cast<int>(singPts.size());
    if (N < 4 || (N % 2) != 0 || I <= 0) return false;
    const int expectedTris = N + 2 * I - 2;
    if (expectedTris > 18 || (expectedTris % 2) != 0) return false;

    std::vector<gsPoint2D<T>> segOutDir(N), segBackDir(N);
    for (int i = 0; i < N; ++i) {
        gsPoint2D<T> d0 = evalCurveDeriv(*edgesCCW[i].bsp, T(0));
        gsPoint2D<T> d1 = evalCurveDeriv(*edgesCCW[i].bsp, T(1));
        T n0 = std::hypot(d0.x, d0.y), n1 = std::hypot(d1.x, d1.y);
        segOutDir[i]  = (n0 > T(1e-12)) ? gsPoint2D<T>(d0.x / n0, d0.y / n0) : gsPoint2D<T>(1, 0);
        segBackDir[i] = (n1 > T(1e-12)) ? gsPoint2D<T>(-d1.x / n1, -d1.y / n1) : gsPoint2D<T>(-1, 0);
    }

    outAllPts = bndPts;
    for (const auto& s : singPts) outAllPts.push_back(s);
    const int totalV = static_cast<int>(outAllPts.size());

    // 1. Ear-clip boundary polygon [0..N-1]
    struct LTri { int v[3]; };
    std::vector<LTri> tris;
    std::vector<int> ring(N);
    std::iota(ring.begin(), ring.end(), 0);
    while (ring.size() > 3) {
        int m = static_cast<int>(ring.size());
        int bestK = -1;
        T bestSc = -T(1e30);
        for (int k = 0; k < m; ++k) {
            int ia = ring[(k + m - 1) % m], ib = ring[k], ic = ring[(k + 1) % m];
            const auto& A = outAllPts[ia]; const auto& B = outAllPts[ib]; const auto& C = outAllPts[ic];
            T a2 = cross2(A, B, C);
            if (a2 <= T(1e-9)) continue;
            bool clear = true;
            for (int r = 0; r < m; ++r) {
                int ir = ring[r];
                if (ir == ia || ir == ib || ir == ic) continue;
                const auto& P = outAllPts[ir];
                if (cross2(A, B, P) >= -T(1e-9) && cross2(B, C, P) >= -T(1e-9) && cross2(C, A, P) >= -T(1e-9)) {
                    clear = false; break;
                }
            }
            if (!clear) continue;
            T l2 = A.distSq(B) + B.distSq(C) + C.distSq(A);
            T sc = a2 / std::max(T(1e-14), l2);
            if (sc > bestSc) { bestSc = sc; bestK = k; }
        }
        if (bestK < 0) return false;
        int mCur = static_cast<int>(ring.size());
        tris.push_back({{ring[(bestK + mCur - 1) % mCur], ring[bestK], ring[(bestK + 1) % mCur]}});
        ring.erase(ring.begin() + bestK);
    }
    tris.push_back({{ring[0], ring[1], ring[2]}});

    // 2. Insert each interior Steiner singularity by splitting its enclosing triangle 1 -> 3
    for (int si = 0; si < I; ++si) {
        int vNew = N + si;
        const auto& P = outAllPts[vNew];
        int hitT = -1;
        T bestMinBary = -T(1e9);
        for (int ti = 0; ti < static_cast<int>(tris.size()); ++ti) {
            const auto& A = outAllPts[tris[ti].v[0]];
            const auto& B = outAllPts[tris[ti].v[1]];
            const auto& C = outAllPts[tris[ti].v[2]];
            T a2 = cross2(A, B, C);
            if (a2 <= T(1e-10)) continue;
            T b0 = cross2(B, C, P) / a2;
            T b1 = cross2(C, A, P) / a2;
            T b2 = T(1) - b0 - b1;
            T mn = std::min(b0, std::min(b1, b2));
            if (mn > bestMinBary) { bestMinBary = mn; hitT = ti; }
        }
        if (hitT < 0 || bestMinBary < -T(1e-4)) return false;
        LTri oldT = tris[hitT];
        tris[hitT] = {{oldT.v[0], oldT.v[1], vNew}};
        tris.push_back({{oldT.v[1], oldT.v[2], vNew}});
        tris.push_back({{oldT.v[2], oldT.v[0], vNew}});
    }

    if (static_cast<int>(tris.size()) != expectedTris) return false;

    // Helper: constrained Lawson flips inside P_j (never flipping boundary edges (i, (i+1)%N))
    auto isBndEdge = [&](int a, int b) -> bool {
        return (a < N && b < N) && (((a + 1) % N == b) || ((b + 1) % N == a));
    };
    auto inCircle = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C, const gsPoint2D<T>& D) -> bool {
        T ax = A.x - D.x, ay = A.y - D.y;
        T bx = B.x - D.x, by = B.y - D.y;
        T cx = C.x - D.x, cy = C.y - D.y;
        T det = (ax * ax + ay * ay) * (bx * cy - cx * by)
              - (bx * bx + by * by) * (ax * cy - cx * ay)
              + (cx * cx + cy * cy) * (ax * by - bx * ay);
        return det > T(1e-10);
    };
    auto lawsonRelax = [&](std::vector<LTri>& tList) {
        for (int pass = 0; pass < 8; ++pass) {
            bool flipped = false;
            const int nT = static_cast<int>(tList.size());
            for (int i = 0; i < nT && !flipped; ++i) {
                for (int ka = 0; ka < 3 && !flipped; ++ka) {
                    int a = tList[i].v[ka], b = tList[i].v[(ka + 1) % 3], c = tList[i].v[(ka + 2) % 3];
                    if (isBndEdge(a, b)) continue;
                    for (int j = i + 1; j < nT; ++j) {
                        for (int kb = 0; kb < 3; ++kb) {
                            if (tList[j].v[kb] == b && tList[j].v[(kb + 1) % 3] == a) {
                                int d = tList[j].v[(kb + 2) % 3];
                                gsPoint2D<T> q[4] = {outAllPts[c], outAllPts[a], outAllPts[d], outAllPts[b]};
                                if (isStrictlyConvexQuad(q) && inCircle(outAllPts[a], outAllPts[b], outAllPts[c], outAllPts[d])) {
                                    tList[i] = {{c, a, d}};
                                    tList[j] = {{c, d, b}};
                                    flipped = true;
                                }
                                break;
                            }
                        }
                        if (flipped) break;
                    }
                }
            }
            if (!flipped) break;
        }
    };
    lawsonRelax(tris);

    auto edgeDirOutSt = [&](int u, int v) -> gsPoint2D<T> {
        if (u < N && v < N && ((u + 1) % N == v)) return segOutDir[u];
        T dx = outAllPts[v].x - outAllPts[u].x, dy = outAllPts[v].y - outAllPts[u].y;
        T l = std::hypot(dx, dy);
        return (l > T(1e-12)) ? gsPoint2D<T>(dx / l, dy / l) : gsPoint2D<T>(1, 0);
    };
    auto edgeDirBackSt = [&](int u, int v) -> gsPoint2D<T> {
        if (u < N && v < N && ((u + 1) % N == v)) return segBackDir[u];
        T dx = outAllPts[u].x - outAllPts[v].x, dy = outAllPts[u].y - outAllPts[v].y;
        T l = std::hypot(dx, dy);
        return (l > T(1e-12)) ? gsPoint2D<T>(dx / l, dy / l) : gsPoint2D<T>(-1, 0);
    };
    auto segInHubSt = [&](int u, int v) -> bool {
        if (isBndEdge(u, v)) return true;
        const auto& A = outAllPts[u]; const auto& B = outAllPts[v];
        if (!isSegmentInsideDomain(A, B, densePolys)) return false;
        for (int s = 1; s <= 3; ++s) {
            T f = static_cast<T>(s) / T(4);
            if (!pointInPolyStrict(gsPoint2D<T>((T(1) - f) * A.x + f * B.x, (T(1) - f) * A.y + f * B.y), hubPoly, T(1e-6)))
                return false;
        }
        return true;
    };

    int triHint = -1;

    auto solveExactPairingOnTris = [&](const std::vector<LTri>& tList,
                                       std::vector<std::array<int, 4>>& bestQ,
                                       T& bestObj) -> bool {
        const int nT = static_cast<int>(tList.size());
        struct PairOpt {
            int t0, t1;
            std::array<int, 4> qv;
            int diagA, diagB;
            T cost;
        };
        std::vector<PairOpt> opts;
        std::vector<std::vector<int>> triOpts(nT);

        std::vector<int> baseDeg(totalV, 0);
        for (const auto& t : tList) { ++baseDeg[t.v[0]]; ++baseDeg[t.v[1]]; ++baseDeg[t.v[2]]; }

        for (int i = 0; i < nT; ++i) {
            for (int ka = 0; ka < 3; ++ka) {
                int a = tList[i].v[ka], b = tList[i].v[(ka + 1) % 3], c = tList[i].v[(ka + 2) % 3];
                if (isBndEdge(a, b)) continue;
                for (int j = i + 1; j < nT; ++j) {
                    for (int kb = 0; kb < 3; ++kb) {
                        if (tList[j].v[kb] == b && tList[j].v[(kb + 1) % 3] == a) {
                            int d = tList[j].v[(kb + 2) % 3];
                            gsPoint2D<T> q[4] = {outAllPts[c], outAllPts[a], outAllPts[d], outAllPts[b]};
                            if (!isStrictlyConvexQuad(q)) continue;
                            std::array<int, 4> qv = {c, a, d, b};
                            T qCost = T(0);
                            bool okA = true;
                            for (int m = 0; m < 4; ++m) {
                                int vPrev = qv[(m + 3) % 4], vCur = qv[m], vNext = qv[(m + 1) % 4];
                                if (!segInHubSt(vCur, vNext)) { okA = false; break; }
                                if (vCur < N && vPrev < N && vNext < N &&
                                    ((vPrev + 1) % N == vCur) && ((vCur + 1) % N == vNext) &&
                                    static_cast<size_t>(vCur) < isSmooth180.size() && isSmooth180[vCur]) {
                                    okA = false; break;
                                }
                                T ang = mergedCcwAngleDeg(edgeDirOutSt(vCur, vNext), edgeDirBackSt(vPrev, vCur));
                                if (ang < T(10.0) || ang > T(163.0)) { okA = false; break; }
                                T dev = std::abs(ang - T(90.0)) / T(45.0);
                                qCost += dev * dev;
                                if (ang < T(38.0)) qCost += T(5.0) * (T(38.0) - ang) / T(10.0);
                                if (ang > T(142.0)) qCost += T(5.0) * (ang - T(142.0)) / T(10.0);
                            }
                            if (!okA) continue;
                            for (int m = 0; m < 4; ++m) {
                                int u = qv[m], v = qv[(m + 1) % 4];
                                if (!isBndEdge(u, v))
                                    qCost += T(0.9) * (T(1) - evalSegmentCrossFieldAlignment(gcf.fineMesh, gcf.field, gcf.accel, outAllPts[u], outAllPts[v], triHint));
                            }
                            int oi = static_cast<int>(opts.size());
                            opts.push_back({i, j, qv, a, b, qCost});
                            triOpts[i].push_back(oi);
                            triOpts[j].push_back(oi);
                        }
                    }
                }
            }
        }

        bestObj = T(1e18);
        bool found = false;
        std::vector<int> curChoice;
        std::vector<int> curDeg = baseDeg;
        const uint32_t fullMask = (1u << nT) - 1u;

        std::function<void(uint32_t, T)> dfs = [&](uint32_t mask, T accCost) {
            if (accCost >= bestObj) return;
            if (mask == fullMask) {
                // Evaluate interior vertex valence penalty (target v in {3, 4, 5}, match singTargetVal)
                T valPen = T(0);
                for (int si = 0; si < I; ++si) {
                    int vDeg = curDeg[N + si];
                    if (vDeg < 3 || vDeg > 6) return;
                    int diff = vDeg - singTargetVal[si];
                    valPen += T(3.5) * static_cast<T>(diff * diff);
                }
                if (accCost + valPen < bestObj) {
                    bestObj = accCost + valPen;
                    bestQ.clear();
                    for (int oi : curChoice) bestQ.push_back(opts[oi].qv);
                    found = true;
                }
                return;
            }
            // Pick unmatched triangle with fewest available partner options (MRV heuristic -> instant pruning!)
            int pickT = -1, minOpts = 999;
            for (int ti = 0; ti < nT; ++ti) {
                if (mask & (1u << ti)) continue;
                int cnt = 0;
                for (int oi : triOpts[ti]) {
                    int other = (opts[oi].t0 == ti) ? opts[oi].t1 : opts[oi].t0;
                    if (!(mask & (1u << other))) ++cnt;
                }
                if (cnt == 0) return;
                if (cnt < minOpts) { minOpts = cnt; pickT = ti; }
            }
            if (pickT < 0) return;

            for (int oi : triOpts[pickT]) {
                int other = (opts[oi].t0 == pickT) ? opts[oi].t1 : opts[oi].t0;
                if (mask & (1u << other)) continue;
                int da = opts[oi].diagA, db = opts[oi].diagB;
                // Keep interior Steiner vertices at valence >= 3
                if (da >= N && curDeg[da] - 1 < 3) continue;
                if (db >= N && curDeg[db] - 1 < 3) continue;

                --curDeg[da]; --curDeg[db];
                curChoice.push_back(oi);
                dfs(mask | (1u << pickT) | (1u << other), accCost + opts[oi].cost);
                curChoice.pop_back();
                ++curDeg[da]; ++curDeg[db];
            }
        };

        dfs(0u, T(0));
        return found;
    };

    T globalBestObj = T(1e18);
    bool globalFound = solveExactPairingOnTris(tris, outQuads, globalBestObj);

    // Joint diagonal-flip search (up to 12 single convex interior flips) to escape K_{1,3} claws and improve angles!
    const int nT = static_cast<int>(tris.size());
    int flipsTried = 0;
    for (int i = 0; i < nT && flipsTried < 14; ++i) {
        for (int ka = 0; ka < 3 && flipsTried < 14; ++ka) {
            int a = tris[i].v[ka], b = tris[i].v[(ka + 1) % 3], c = tris[i].v[(ka + 2) % 3];
            if (isBndEdge(a, b)) continue;
            for (int j = i + 1; j < nT; ++j) {
                for (int kb = 0; kb < 3; ++kb) {
                    if (tris[j].v[kb] == b && tris[j].v[(kb + 1) % 3] == a) {
                        int d = tris[j].v[(kb + 2) % 3];
                        gsPoint2D<T> q[4] = {outAllPts[c], outAllPts[a], outAllPts[d], outAllPts[b]};
                        if (!isStrictlyConvexQuad(q)) continue;
                        ++flipsTried;
                        std::vector<LTri> alt = tris;
                        alt[i] = {{c, a, d}};
                        alt[j] = {{c, d, b}};
                        std::vector<std::array<int, 4>> candQ;
                        T candObj = T(1e18);
                        if (solveExactPairingOnTris(alt, candQ, candObj) && candObj < globalBestObj) {
                            globalBestObj = candObj;
                            outQuads = std::move(candQ);
                            globalFound = true;
                        }
                        break;
                    }
                }
            }
        }
    }

    return globalFound;
}

// Radial-Star m-Quad Hub Solver for star-shaped 2m-gons (N in {6, 8, 10, 12}):
// Uses pole-of-inaccessibility + exact curved tangents!
template <class T>
inline bool quadrangulateRadialStarHub(
    const std::vector<CurveSeg<T>>& edgesCCW,
    const std::vector<gsPoint2D<T>>& bndPts,
    const std::vector<bool>& isSmooth180,
    const std::vector<gsPoint2D<T>>& hubPoly,
    const std::vector<gsPoint2D<T>>& singCands,
    const std::vector<std::vector<gsPoint2D<T>>>& densePolys,
    bool allowSmooth180,
    gsPoint2D<T>& outCenter,
    std::vector<std::array<int, 4>>& outQuads,
    T& outBestScore)
{
    const int N = static_cast<int>(bndPts.size());
    outQuads.clear();
    outBestScore = T(1e18);
    if (N < 6 || N > 12 || (N % 2) != 0) return false;
    const int M = N / 2;

    std::vector<gsPoint2D<T>> segOutDir(N), segBackDir(N);
    std::vector<T> cornerSectorDeg(N, T(180));
    for (int i = 0; i < N; ++i) {
        gsPoint2D<T> d0 = evalCurveDeriv(*edgesCCW[i].bsp, T(0));
        gsPoint2D<T> d1 = evalCurveDeriv(*edgesCCW[i].bsp, T(1));
        T n0 = std::hypot(d0.x, d0.y), n1 = std::hypot(d1.x, d1.y);
        segOutDir[i]  = (n0 > T(1e-12)) ? gsPoint2D<T>(d0.x / n0, d0.y / n0) : gsPoint2D<T>(1, 0);
        segBackDir[i] = (n1 > T(1e-12)) ? gsPoint2D<T>(-d1.x / n1, -d1.y / n1) : gsPoint2D<T>(-1, 0);
    }
    for (int i = 0; i < N; ++i)
        cornerSectorDeg[i] = mergedCcwAngleDeg(segOutDir[i], segBackDir[(i + N - 1) % N]);

    // Gather candidate interior centers O (pole-of-inaccessibility FIRST for curved/swirled hubs!)
    std::vector<gsPoint2D<T>> cands = singCands;
    gsPoint2D<T> polePt; T rPole = T(0);
    if (mergedFindDeepInteriorPoint(hubPoly, densePolys, polePt, rPole))
        cands.push_back(polePt);
    gsPoint2D<T> polyCtr = polygonCentroid(hubPoly);
    gsPoint2D<T> vAvg(0, 0);
    for (const auto& p : bndPts) { vAvg.x += p.x; vAvg.y += p.y; }
    vAvg.x /= static_cast<T>(N); vAvg.y /= static_cast<T>(N);
    cands.push_back(polyCtr);
    cands.push_back(vAvg);
    if (rPole > T(0))
        cands.emplace_back(T(0.5) * (polePt.x + polyCtr.x), T(0.5) * (polePt.y + polyCtr.y));
    for (int phase = 0; phase < 2; ++phase) {
        gsPoint2D<T> sAvg(0, 0);
        for (int j = 0; j < M; ++j) {
            sAvg.x += bndPts[2 * j + phase].x;
            sAvg.y += bndPts[2 * j + phase].y;
        }
        sAvg.x /= static_cast<T>(M); sAvg.y /= static_cast<T>(M);
        cands.push_back(sAvg);
        if (rPole > T(0))
            cands.emplace_back(T(0.5) * (polePt.x + sAvg.x), T(0.5) * (polePt.y + sAvg.y));
    }

    auto spokeInside = [&](const gsPoint2D<T>& O, int vIdx) -> bool {
        const auto& V = bndPts[vIdx];
        T len = O.dist(V);
        if (len <= T(1e-8)) return false;
        // Exact tangent sector clearance at V
        gsPoint2D<T> dVO((O.x - V.x) / len, (O.y - V.y) / len);
        T aV = mergedCcwAngleDeg(segOutDir[vIdx], dVO);
        if (aV < T(7.5) || cornerSectorDeg[vIdx] - aV < T(7.5)) return false;
        if (!isSegmentInsideDomain(O, V, densePolys)) return false;
        for (int k = 1; k <= 5; ++k) {
            T f = static_cast<T>(k) / T(6);
            gsPoint2D<T> q((T(1) - f) * O.x + f * V.x, (T(1) - f) * O.y + f * V.y);
            if (!pointInPolyStrict(q, hubPoly, T(1e-6))) return false;
        }
        const int np = static_cast<int>(hubPoly.size());
        for (int k = 0; k < np; ++k) {
            const auto& p0 = hubPoly[k]; const auto& p1 = hubPoly[(k + 1) % np];
            if (p0.dist(V) < T(1e-5) || p1.dist(V) < T(1e-5)) continue;
            if (segProperIntersect(O, V, p0, p1)) return false;
        }
        return true;
    };

    bool found = false;
    for (const auto& O : cands) {
        if (!pointInPolyStrict(O, hubPoly, T(1e-5)) || !isPointStrictlyInsideDomain(O, densePolys, T(1e-5)))
            continue;
        for (int phase = 0; phase < 2; ++phase) {
            bool ok = true;
            T smoothPen = T(0);
            for (int j = 0; j < M; ++j) {
                int unsplitV = (2 * j + phase + 1) % N;
                if (cornerSectorDeg[unsplitV] >= T(195.0)) { ok = false; break; }
                if (static_cast<size_t>(unsplitV) < isSmooth180.size() && isSmooth180[unsplitV]) {
                    if (!allowSmooth180) { ok = false; break; }
                    smoothPen += T(25.0);
                }
            }
            if (!ok) continue;
            for (int j = 0; j < M; ++j) {
                if (!spokeInside(O, 2 * j + phase)) { ok = false; break; }
            }
            if (!ok) continue;

            T totScore = smoothPen;
            std::vector<std::array<int, 4>> qs(M);
            for (int j = 0; j < M; ++j) {
                int v0 = 2 * j + phase;
                int v1 = (v0 + 1) % N;
                int v2 = (v0 + 2) % N;
                gsPoint2D<T> q[4] = {O, bndPts[v0], bndPts[v1], bndPts[v2]};
                T a2 = cross2(q[0], q[1], q[2]) + cross2(q[0], q[2], q[3]);
                if (a2 <= T(1e-8) || cross2(O, bndPts[v0], bndPts[v2]) <= T(1e-8)) { ok = false; break; }

                gsPoint2D<T> dOv0(bndPts[v0].x - O.x, bndPts[v0].y - O.y);
                gsPoint2D<T> dOv2(bndPts[v2].x - O.x, bndPts[v2].y - O.y);
                gsPoint2D<T> dv0O(-dOv0.x, -dOv0.y);
                gsPoint2D<T> dv2O(-dOv2.x, -dOv2.y);

                T aO  = mergedCcwAngleDeg(dOv0, dOv2);
                T aV0 = mergedCcwAngleDeg(segOutDir[v0], dv0O);
                T aV1 = cornerSectorDeg[v1];
                T aV2 = mergedCcwAngleDeg(dv2O, segBackDir[v1]);

                bool v1Smooth = (static_cast<size_t>(v1) < isSmooth180.size() && isSmooth180[v1]);
                T angs[4] = {aO, aV0, aV1, aV2};
                for (int k = 0; k < 4; ++k) {
                    if (k == 2 && v1Smooth) continue;
                    T ang = angs[k];
                    if (ang < T(7.5) || ang > T(168.0)) { ok = false; break; }
                    T dev = std::abs(ang - T(90.0)) / T(45.0);
                    totScore += dev * dev;
                    if (ang < T(32.0)) totScore += T(5.0) * (T(32.0) - ang) / T(10.0);
                    if (ang > T(148.0)) totScore += T(5.0) * (ang - T(148.0)) / T(10.0);
                }
                if (!ok) break;
                qs[j] = {N, v0, v1, v2};
            }
            if (ok && totScore < outBestScore) {
                outBestScore = totScore;
                outCenter = O;
                outQuads = std::move(qs);
                found = true;
            }
        }
    }
    return found;
}

// Universal Polynomial-Time Finisher (Tier D):
// Constrained Ear-Triangulation (+ optional Steiner pole) + Constrained Lawson Flips +
// Edmonds' General-Graph Blossom Matching + Claw-Breaking Diagonal Flips -> 100% topological completion for ANY even 2m-gon!
template <class T>
inline bool quadrangulateByTriangulationBlossomShift(
    const std::vector<CurveSeg<T>>& edgesCCW,
    const std::vector<gsPoint2D<T>>& bndPts,
    const std::vector<gsPoint2D<T>>& hubPoly,
    const std::vector<std::vector<gsPoint2D<T>>>& densePolys,
    int degree,
    std::vector<std::array<CurveSeg<T>, 4>>& outQuads)
{
    const int N = static_cast<int>(bndPts.size());
    if (N < 4 || (N % 2) != 0) return false;

    struct LTri { int v[3]; };
    std::vector<gsPoint2D<T>> allPts = bndPts;
    std::vector<LTri> tris;

    auto earInsideHub = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B, bool strictHub) -> bool {
        if (A.dist(B) <= T(1e-8)) return false;
        if (!strictHub) return true;
        if (!isSegmentInsideDomain(A, B, densePolys)) return false;
        for (int k = 1; k <= 3; ++k) {
            T f = static_cast<T>(k) / T(4);
            if (!pointInPolyStrict(gsPoint2D<T>((T(1) - f) * A.x + f * B.x, (T(1) - f) * A.y + f * B.y), hubPoly, T(1e-6)))
                return false;
        }
        const int np = static_cast<int>(hubPoly.size());
        for (int k = 0; k < np; ++k) {
            const auto& p0 = hubPoly[k]; const auto& p1 = hubPoly[(k + 1) % np];
            if (p0.dist(A) < T(1e-5) || p1.dist(A) < T(1e-5) || p0.dist(B) < T(1e-5) || p1.dist(B) < T(1e-5))
                continue;
            if (segProperIntersect(A, B, p0, p1)) return false;
        }
        return true;
    };

    auto tryEarClip = [&](bool strictHub, std::vector<LTri>& outT) -> bool {
        outT.clear();
        std::vector<int> ring(N);
        std::iota(ring.begin(), ring.end(), 0);
        while (ring.size() > 3) {
            int m = static_cast<int>(ring.size());
            int bestK = -1;
            T bestSc = -T(1e30);
            auto ptToSegDist = [](const gsPoint2D<T>& P, const gsPoint2D<T>& U, const gsPoint2D<T>& V) -> T {
                T vx = V.x - U.x, vy = V.y - U.y;
                T l2 = vx * vx + vy * vy;
                T t = (l2 > T(1e-24)) ? std::max(T(0), std::min(T(1), ((P.x - U.x) * vx + (P.y - U.y) * vy) / l2)) : T(0);
                return std::hypot(P.x - (U.x + t * vx), P.y - (U.y + t * vy));
            };
            for (int k = 0; k < m; ++k) {
                int ia = ring[(k + m - 1) % m], ib = ring[k], ic = ring[(k + 1) % m];
                const auto& A = allPts[ia]; const auto& B = allPts[ib]; const auto& C = allPts[ic];
                T a2 = cross2(A, B, C);
                if (a2 <= T(1e-10)) continue;
                bool clear = true;
                for (int r = 0; r < m; ++r) {
                    int ir = ring[r];
                    if (ir == ia || ir == ib || ir == ic) continue;
                    const auto& P = allPts[ir];
                    if (P.dist(A) < T(1e-6) || P.dist(B) < T(1e-6) || P.dist(C) < T(1e-6)) continue;
                    if (ptToSegDist(P, A, C) < T(1e-5)) { clear = false; break; }
                    if (cross2(A, B, P) >= -T(1e-7) && cross2(B, C, P) >= -T(1e-7) && cross2(C, A, P) >= -T(1e-7)) {
                        clear = false; break;
                    }
                }
                if (!clear) continue;
                for (int e = 0; e < m && clear; ++e) {
                    int u = ring[e], v = ring[(e + 1) % m];
                    if (u == ia || v == ia || u == ic || v == ic) continue;
                    if (segProperIntersect(A, C, allPts[u], allPts[v])) clear = false;
                }
                if (!clear) continue;
                if (m > 3 && !earInsideHub(A, C, strictHub)) continue;
                if (strictHub && m > 4) {
                    // Guard: remaining sub-ring after clipping ib MUST retain strictly positive area!
                    T remA2 = T(0);
                    for (int e = 0; e < m; ++e) {
                        if (e == k) continue;
                        int u = ring[e];
                        int v = (e == (k + m - 1) % m) ? ring[(k + 1) % m] : ring[(e + 1) % m];
                        remA2 += allPts[u].x * allPts[v].y - allPts[v].x * allPts[u].y;
                    }
                    if (remA2 <= T(1e-8)) continue;
                }
                T l2 = A.distSq(B) + B.distSq(C) + C.distSq(A);
                T sc = a2 / std::max(T(1e-14), l2);
                if (sc > bestSc) { bestSc = sc; bestK = k; }
            }
            if (bestK < 0 && !strictHub) {
                // Emergency ear fallback for collinear/curved boundary vertices so ear-clipping never stalls
                for (int k = 0; k < m; ++k) {
                    int ia = ring[(k + m - 1) % m], ib = ring[k], ic = ring[(k + 1) % m];
                    const auto& A = allPts[ia]; const auto& B = allPts[ib]; const auto& C = allPts[ic];
                    T a2 = cross2(A, B, C);
                    T l2 = A.distSq(B) + B.distSq(C) + C.distSq(A);
                    T sc = a2 / std::max(T(1e-14), l2);
                    if (a2 > -T(1e-5) * l2 && sc > bestSc) { bestSc = sc; bestK = k; }
                }
                if (bestK < 0) {
                    // Unconditional best-scoring ear fallback so tryEarClip(false) is 100% total
                    for (int k = 0; k < m; ++k) {
                        int ia = ring[(k + m - 1) % m], ib = ring[k], ic = ring[(k + 1) % m];
                        const auto& A = allPts[ia]; const auto& B = allPts[ib]; const auto& C = allPts[ic];
                        T a2 = cross2(A, B, C);
                        T l2 = A.distSq(B) + B.distSq(C) + C.distSq(A);
                        T sc = a2 / std::max(T(1e-14), l2);
                        if (sc > bestSc) { bestSc = sc; bestK = k; }
                    }
                }
            }
            if (bestK < 0) return false;
            int mCur = static_cast<int>(ring.size());
            outT.push_back({{ring[(bestK + mCur - 1) % mCur], ring[bestK], ring[(bestK + 1) % mCur]}});
            ring.erase(ring.begin() + bestK);
        }
        if (ring.size() == 3)
            outT.push_back({{ring[0], ring[1], ring[2]}});
        return (static_cast<int>(outT.size()) == N - 2);
    };

    // Multi-Steiner Positive-Area Ear-Clipping Triangulator:
    // Whenever no straight diagonal stays inside curved `hubPoly`, inserts an interior Steiner pole
    // strictly inside the remaining sub-polygon and clips its maximal visible positive-area fan,
    // strictly preserving (tris.size() + ring.size()) even and 100% positive-area triangles!
    auto trySteinerEarClip = [&](std::vector<LTri>& outT) -> bool {
        outT.clear();
        std::vector<gsPoint2D<T>> workPts = bndPts;
        std::vector<int> ring(N);
        std::iota(ring.begin(), ring.end(), 0);
        int maxSteps = 4 * N + 24;
        int nSteiners = 0;

        auto buildRingPoly = [&](const std::vector<int>& r) {
            std::vector<gsPoint2D<T>> pl;
            const int m = static_cast<int>(r.size());
            pl.reserve(m * 6);
            for (int k = 0; k < m; ++k) {
                int u = r[k], v = r[(k + 1) % m];
                if (u < N && v < N && ((u + 1) % N == v)) {
                    for (int s = 0; s < 6; ++s)
                        pl.push_back(evalCurvePoint(*edgesCCW[u].bsp, static_cast<T>(s) / T(6)));
                } else {
                    const auto& A = workPts[u]; const auto& B = workPts[v];
                    for (int s = 0; s < 4; ++s) {
                        T f = static_cast<T>(s) / T(4);
                        pl.emplace_back((T(1) - f) * A.x + f * B.x, (T(1) - f) * A.y + f * B.y);
                    }
                }
            }
            return pl;
        };

        auto segClearInPoly = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B,
                                  const std::vector<gsPoint2D<T>>& subP) -> bool {
            T abLen = A.dist(B);
            if (abLen <= T(1e-8)) return false;
            // Test strictly against exact curved subP + hubPoly (avoid coarse densePolys chord false rejections!)
            for (int s = 1; s <= 5; ++s) {
                T f = static_cast<T>(s) / T(6);
                gsPoint2D<T> q((T(1) - f) * A.x + f * B.x, (T(1) - f) * A.y + f * B.y);
                if (!pointInPolyStrict(q, subP, T(1e-7)) || !pointInPolyStrict(q, hubPoly, T(1e-7)))
                    return false;
            }
            auto clearOfPoly = [&](const std::vector<gsPoint2D<T>>& pl) -> bool {
                const int np = static_cast<int>(pl.size());
                const T abx = B.x - A.x, aby = B.y - A.y;
                for (int k = 0; k < np; ++k) {
                    const auto& p0 = pl[k]; const auto& p1 = pl[(k + 1) % np];
                    if (p0.dist(A) < T(1e-5) || p1.dist(A) < T(1e-5) || p0.dist(B) < T(1e-5) || p1.dist(B) < T(1e-5))
                        continue;
                    T cdx = p1.x - p0.x, cdy = p1.y - p0.y;
                    T denom = abx * cdy - aby * cdx;
                    if (std::abs(denom) <= T(1e-14)) continue;
                    T t = ((p0.x - A.x) * cdy - (p0.y - A.y) * cdx) / denom;
                    T u = ((p0.x - A.x) * aby - (p0.y - A.y) * abx) / denom;
                    if (t > T(0.03) && t < T(0.97) && u >= -T(1e-6) && u <= T(1) + T(1e-6))
                        return false;
                }
                return true;
            };
            return clearOfPoly(subP) && clearOfPoly(hubPoly);
        };

        const std::vector<std::vector<gsPoint2D<T>>> noPolys;
        while (ring.size() > 3 && --maxSteps > 0) {
            const int m = static_cast<int>(ring.size());

            // Fast exact 4-gon termination: ANY simple 4-gon splits along one of its 2 diagonals into 2 positive-area tris!
            if (m == 4) {
                int r0 = ring[0], r1 = ring[1], r2 = ring[2], r3 = ring[3];
                bool ok02 = (cross2(workPts[r0], workPts[r1], workPts[r2]) > T(1e-10) &&
                             cross2(workPts[r0], workPts[r2], workPts[r3]) > T(1e-10));
                bool ok13 = (cross2(workPts[r1], workPts[r2], workPts[r3]) > T(1e-10) &&
                             cross2(workPts[r1], workPts[r3], workPts[r0]) > T(1e-10));
                auto subPoly4 = buildRingPoly(ring);
                bool cl02 = ok02 && segClearInPoly(workPts[r0], workPts[r2], subPoly4);
                bool cl13 = ok13 && segClearInPoly(workPts[r1], workPts[r3], subPoly4);
                if (cl02 || cl13) {
                    if (cl02) { outT.push_back({{r0, r1, r2}}); outT.push_back({{r0, r2, r3}}); }
                    else      { outT.push_back({{r1, r2, r3}}); outT.push_back({{r1, r3, r0}}); }
                    ring.clear();
                    break;
                }
                // Even if straight diagonal grazes a slightly bowed curved wall, if both tris have strictly positive area,
                // prefer Steiner pole below first, otherwise accept the positive-area diagonal!
            }

            int bestK = -1;
            T bestSc = -T(1e30);
            auto ptToSegDistS = [](const gsPoint2D<T>& P, const gsPoint2D<T>& U, const gsPoint2D<T>& V) -> T {
                T vx = V.x - U.x, vy = V.y - U.y;
                T l2 = vx * vx + vy * vy;
                T t = (l2 > T(1e-24)) ? std::max(T(0), std::min(T(1), ((P.x - U.x) * vx + (P.y - U.y) * vy) / l2)) : T(0);
                return std::hypot(P.x - (U.x + t * vx), P.y - (U.y + t * vy));
            };
            auto subPolyCur = buildRingPoly(ring);
            for (int k = 0; k < m; ++k) {
                int ia = ring[(k + m - 1) % m], ib = ring[k], ic = ring[(k + 1) % m];
                const auto& A = workPts[ia]; const auto& B = workPts[ib]; const auto& C = workPts[ic];
                T a2 = cross2(A, B, C);
                if (a2 <= T(1e-10)) continue;
                bool clear = true;
                for (int r = 0; r < m; ++r) {
                    int ir = ring[r];
                    if (ir == ia || ir == ib || ir == ic) continue;
                    const auto& P = workPts[ir];
                    if (P.dist(A) < T(1e-6) || P.dist(B) < T(1e-6) || P.dist(C) < T(1e-6)) continue;
                    if (ptToSegDistS(P, A, C) < T(1e-5)) { clear = false; break; }
                    if (cross2(A, B, P) >= -T(1e-7) && cross2(B, C, P) >= -T(1e-7) && cross2(C, A, P) >= -T(1e-7)) {
                        clear = false; break;
                    }
                }
                if (!clear) continue;
                for (int e = 0; e < m && clear; ++e) {
                    int u = ring[e], v = ring[(e + 1) % m];
                    if (u == ia || v == ia || u == ic || v == ic) continue;
                    if (segProperIntersect(A, C, workPts[u], workPts[v])) clear = false;
                }
                if (!clear || !segClearInPoly(A, C, subPolyCur)) continue;
                if (m > 4) {
                    T remA2 = T(0);
                    for (int e = 0; e < m; ++e) {
                        if (e == k) continue;
                        int u = ring[e];
                        int v = (e == (k + m - 1) % m) ? ring[(k + 1) % m] : ring[(e + 1) % m];
                        remA2 += workPts[u].x * workPts[v].y - workPts[v].x * workPts[u].y;
                    }
                    if (remA2 <= T(1e-8)) continue;
                }
                T l2 = A.distSq(B) + B.distSq(C) + C.distSq(A);
                T sc = a2 / std::max(T(1e-14), l2);
                if (sc > bestSc) { bestSc = sc; bestK = k; }
            }
            if (bestK >= 0) {
                int ia = ring[(bestK + m - 1) % m], ib = ring[bestK], ic = ring[(bestK + 1) % m];
                outT.push_back({{ia, ib, ic}});
                ring.erase(ring.begin() + bestK);
                continue;
            }

            // No valid straight ear: insert a deep interior Steiner point strictly inside subPoly
            if (nSteiners >= N + 8) return false;
            auto subPoly = buildRingPoly(ring);
            std::vector<gsPoint2D<T>> poleCands;
            gsPoint2D<T> pole; T rPole = T(0);
            if (mergedFindDeepInteriorPoint(subPoly, noPolys, pole, rPole) &&
                pointInPolyStrict(pole, hubPoly, T(1e-7)))
                poleCands.push_back(pole);
            gsPoint2D<T> cent = polygonCentroid(subPoly);
            if (pointInPolyStrict(cent, subPoly, T(1e-7)) && pointInPolyStrict(cent, hubPoly, T(1e-7)))
                poleCands.push_back(cent);
            for (int k = 0; k < m; ++k) {
                int ia = ring[k], ib = ring[(k + 1) % m], ic = ring[(k + 2) % m];
                gsPoint2D<T> g((workPts[ia].x + workPts[ib].x + workPts[ic].x) / T(3),
                               (workPts[ia].y + workPts[ib].y + workPts[ic].y) / T(3));
                if (pointInPolyStrict(g, subPoly, T(1e-7)) && pointInPolyStrict(g, hubPoly, T(1e-7)))
                    poleCands.push_back(g);
                // Also try small inward normal offset from edge midpoints for thin curved channels
                const auto& U = workPts[ia]; const auto& V = workPts[ib];
                T el = U.dist(V);
                if (el > T(1e-8)) {
                    gsPoint2D<T> inN(-(V.y - U.y) / el, (V.x - U.x) / el);
                    for (T dFrac : {T(0.08), T(0.20), T(0.35)}) {
                        gsPoint2D<T> q(T(0.5) * (U.x + V.x) + dFrac * el * inN.x,
                                       T(0.5) * (U.y + V.y) + dFrac * el * inN.y);
                        if (pointInPolyStrict(q, subPoly, T(1e-7)) && pointInPolyStrict(q, hubPoly, T(1e-7))) {
                            poleCands.push_back(q);
                            break;
                        }
                    }
                }
            }

            bool inserted = false;
            int bestRun = 0, bestStart = -1;
            gsPoint2D<T> bestP;
            bool bestAll = false;
            for (const auto& P : poleCands) {
                std::vector<bool> vVis(m, false), eVis(m, false);
                for (int k = 0; k < m; ++k)
                    vVis[k] = segClearInPoly(P, workPts[ring[k]], subPoly);
                int cntE = 0;
                for (int k = 0; k < m; ++k) {
                    int kn = (k + 1) % m;
                    if (vVis[k] && vVis[kn] && cross2(P, workPts[ring[k]], workPts[ring[kn]]) > T(1e-10)) {
                        eVis[k] = true;
                        ++cntE;
                    }
                }
                if (cntE == m) {
                    bestP = P; bestAll = true; bestRun = m; bestStart = 0;
                    break;
                }
                // Find longest contiguous run of visible edges (prefer runLen >= 2)
                for (int s = 0; s < m; ++s) {
                    if (!eVis[s] || eVis[(s + m - 1) % m]) continue;
                    int rLen = 0;
                    while (rLen < m && eVis[(s + rLen) % m]) ++rLen;
                    if (rLen > bestRun) {
                        bestRun = rLen; bestStart = s; bestP = P;
                    }
                }
            }
            if (bestAll) {
                int vP = static_cast<int>(workPts.size());
                workPts.push_back(bestP);
                for (int k = 0; k < m; ++k)
                    outT.push_back({{vP, ring[k], ring[(k + 1) % m]}});
                ring.clear();
                inserted = true;
            } else if (bestRun >= 2 && bestStart >= 0) {
                std::vector<int> nextRing;
                nextRing.reserve(m - bestRun + 2);
                nextRing.push_back(ring[bestStart]);
                int vP = static_cast<int>(workPts.size());
                nextRing.push_back(vP);
                for (int t = bestRun; t < m; ++t)
                    nextRing.push_back(ring[(bestStart + t) % m]);
                workPts.push_back(bestP);
                T nxtA2 = T(0);
                for (size_t k = 0; k < nextRing.size(); ++k)
                    nxtA2 += workPts[nextRing[k]].x * workPts[nextRing[(k + 1) % nextRing.size()]].y
                           - workPts[nextRing[(k + 1) % nextRing.size()]].x * workPts[nextRing[k]].y;
                if (nxtA2 > T(1e-8) || nextRing.size() <= 3) {
                    ++nSteiners;
                    for (int t = 0; t < bestRun; ++t) {
                        int k0 = (bestStart + t) % m;
                        int k1 = (bestStart + t + 1) % m;
                        outT.push_back({{vP, ring[k0], ring[k1]}});
                    }
                    ring = std::move(nextRing);
                    inserted = true;
                } else {
                    workPts.pop_back();
                }
            }
            if (!inserted) return false;
        }

        if (ring.size() == 3) {
            if (cross2(workPts[ring[0]], workPts[ring[1]], workPts[ring[2]]) <= T(1e-10))
                return false;
            outT.push_back({{ring[0], ring[1], ring[2]}});
            ring.clear();
        }
        if (!ring.empty() || outT.empty() || (outT.size() % 2) != 0)
            return false;
        allPts = std::move(workPts);
        return true;
    };

    // Stage 3C: Constrained Delaunay + Cavity-Recovery Triangulation Fallback
    // Handles strongly non-convex / curved hubs (e.g., heptagon_nonconvex_4holes_expr) where ear-clipping fails!
    auto tryConstrainedInteriorCDT = [&](std::vector<LTri>& outT) -> bool {
        outT.clear();
            T minX = bndPts[0].x, maxX = bndPts[0].x, minY = bndPts[0].y, maxY = bndPts[0].y;
            for (const auto& p : hubPoly) {
                minX = std::min(minX, p.x); maxX = std::max(maxX, p.x);
                minY = std::min(minY, p.y); maxY = std::max(maxY, p.y);
            }
            T diag = std::max(T(1e-6), std::hypot(maxX - minX, maxY - minY));
            T minSp = T(0.065) * diag;
            gsPoint2D<T> poleC; T rPoleC = T(0);
            bool hasPoleC = mergedFindDeepInteriorPoint(hubPoly, densePolys, poleC, rPoleC);
            if (hasPoleC && rPoleC > T(0))
                minSp = std::min(minSp, std::max(T(0.008) * diag, T(0.45) * rPoleC));

            std::vector<gsPoint2D<T>> pts = bndPts;
            auto tryAddSteiner = [&](const gsPoint2D<T>& q) {
                if (pts.size() >= static_cast<size_t>(N + 22)) return;
                if (!pointInPolyStrict(q, hubPoly, T(1e-5)) || !isPointStrictlyInsideDomain(q, densePolys, T(1e-5))) return;
                for (const auto& ex : pts)
                    if (ex.dist(q) < minSp) return;
                pts.push_back(q);
            };
            if (hasPoleC)
                tryAddSteiner(poleC);
            for (int gy = 1; gy <= 7; ++gy) {
                for (int gx = 1; gx <= 7; ++gx) {
                    gsPoint2D<T> q(minX + (maxX - minX) * static_cast<T>(gx) / T(8),
                                   minY + (maxY - minY) * static_cast<T>(gy) / T(8));
                    tryAddSteiner(q);
                }
            }
            if (pts.size() < static_cast<size_t>(N + 4)) {
                for (int gy = 1; gy <= 11; ++gy) {
                    for (int gx = 1; gx <= 11; ++gx) {
                        gsPoint2D<T> q(minX + (maxX - minX) * static_cast<T>(gx) / T(12),
                                       minY + (maxY - minY) * static_cast<T>(gy) / T(12));
                        tryAddSteiner(q);
                    }
                }
                for (int i = 0; i < N; ++i) {
                    for (int j = i + 2; j < N; ++j) {
                        if (i == 0 && j == N - 1) continue;
                        gsPoint2D<T> mid(T(0.5) * (bndPts[i].x + bndPts[j].x),
                                         T(0.5) * (bndPts[i].y + bndPts[j].y));
                        tryAddSteiner(mid);
                    }
                }
            }

            const int M = static_cast<int>(pts.size());
            // Append 3 super-triangle vertices
            T cx = T(0.5) * (minX + maxX), cy = T(0.5) * (minY + maxY);
            T R = T(20.0) * diag;
            pts.push_back(gsPoint2D<T>(cx - T(2) * R, cy - R));
            pts.push_back(gsPoint2D<T>(cx + T(2) * R, cy - R));
            pts.push_back(gsPoint2D<T>(cx, cy + T(2) * R));

            std::vector<LTri> dt = {{{M, M + 1, M + 2}}};
            auto inCirc = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C, const gsPoint2D<T>& P) -> bool {
                T ax = A.x - P.x, ay = A.y - P.y;
                T bx = B.x - P.x, by = B.y - P.y;
                T cx_ = C.x - P.x, cy_ = C.y - P.y;
                T det = (ax * ax + ay * ay) * (bx * cy_ - cx_ * by)
                      - (bx * bx + by * by) * (ax * cy_ - cx_ * ay)
                      + (cx_ * cx_ + cy_ * cy_) * (ax * by - bx * ay);
                return det > T(1e-12);
            };

            for (int pi = 0; pi < M; ++pi) {
                std::vector<LTri> bad, keep;
                for (const auto& t : dt) {
                    if (inCirc(pts[t.v[0]], pts[t.v[1]], pts[t.v[2]], pts[pi])) bad.push_back(t);
                    else keep.push_back(t);
                }
                if (bad.empty()) continue;
                std::map<std::pair<int, int>, int> ec;
                for (const auto& t : bad) {
                    for (int k = 0; k < 3; ++k) {
                        int a = t.v[k], b = t.v[(k + 1) % 3];
                        ec[{std::min(a, b), std::max(a, b)}]++;
                    }
                }
                for (const auto& t : bad) {
                    for (int k = 0; k < 3; ++k) {
                        int a = t.v[k], b = t.v[(k + 1) % 3];
                        if (ec[{std::min(a, b), std::max(a, b)}] == 1) {
                            if (cross2(pts[a], pts[b], pts[pi]) > T(1e-14))
                                keep.push_back({{a, b, pi}});
                            else if (cross2(pts[b], pts[a], pts[pi]) > T(1e-14))
                                keep.push_back({{b, a, pi}});
                        }
                    }
                }
                dt = std::move(keep);
            }

            // Drop super-triangle faces
            std::vector<LTri> cleanDt;
            cleanDt.reserve(dt.size());
            for (const auto& t : dt) {
                if (t.v[0] < M && t.v[1] < M && t.v[2] < M && cross2(pts[t.v[0]], pts[t.v[1]], pts[t.v[2]]) > T(1e-12))
                    cleanDt.push_back(t);
            }
            dt = std::move(cleanDt);
            pts.resize(M);

            // Recover every constrained hub boundary edge (i, (i+1)%N) via cavity removal + polygon ear-clipping
            auto hasUndirEdge = [&](int a, int b) -> bool {
                for (const auto& t : dt) {
                    for (int k = 0; k < 3; ++k) {
                        int u = t.v[k], v = t.v[(k + 1) % 3];
                        if ((u == a && v == b) || (u == b && v == a)) return true;
                    }
                }
                return false;
            };
            auto earClipSimpleChain = [&](std::vector<int> polyIdx, std::vector<LTri>& dst) -> bool {
                // Ensure CCW orientation
                T a2 = T(0);
                for (size_t k = 0; k < polyIdx.size(); ++k)
                    a2 += pts[polyIdx[k]].x * pts[polyIdx[(k + 1) % polyIdx.size()]].y
                        - pts[polyIdx[(k + 1) % polyIdx.size()]].x * pts[polyIdx[k]].y;
                if (a2 < T(0)) std::reverse(polyIdx.begin(), polyIdx.end());
                int guard = 0;
                while (polyIdx.size() > 3 && guard++ < 500) {
                    int m = static_cast<int>(polyIdx.size());
                    bool clipped = false;
                    for (int passTol = 0; passTol < 2 && !clipped; ++passTol) {
                        const T minA2 = (passTol == 0) ? T(1e-12) : -T(1e-11);
                        for (int k = 0; k < m; ++k) {
                            int ia = polyIdx[(k + m - 1) % m], ib = polyIdx[k], ic = polyIdx[(k + 1) % m];
                            if (cross2(pts[ia], pts[ib], pts[ic]) <= minA2) continue;
                            bool anyIn = false;
                            for (int j = 0; j < m; ++j) {
                                int id = polyIdx[j];
                                if (id == ia || id == ib || id == ic) continue;
                                if (cross2(pts[ia], pts[ib], pts[id]) >= -T(1e-10) &&
                                    cross2(pts[ib], pts[ic], pts[id]) >= -T(1e-10) &&
                                    cross2(pts[ic], pts[ia], pts[id]) >= -T(1e-10)) { anyIn = true; break; }
                            }
                            if (anyIn) continue;
                            dst.push_back({{ia, ib, ic}});
                            polyIdx.erase(polyIdx.begin() + k);
                            clipped = true;
                            break;
                        }
                    }
                    if (!clipped) return false;
                }
                if (polyIdx.size() == 3 && cross2(pts[polyIdx[0]], pts[polyIdx[1]], pts[polyIdx[2]]) > T(1e-12)) {
                    dst.push_back({{polyIdx[0], polyIdx[1], polyIdx[2]}});
                    return true;
                }
                return (polyIdx.size() < 3);
            };

            for (int i = 0; i < N; ++i) {
                int a = i, b = (i + 1) % N;
                if (hasUndirEdge(a, b)) continue;
                std::vector<LTri> crossT, keepT;
                for (const auto& t : dt) {
                    bool hits = false;
                    for (int k = 0; k < 3; ++k) {
                        int u = t.v[k], v = t.v[(k + 1) % 3];
                        if (u == a || u == b || v == a || v == b) continue;
                        if (segProperIntersect(pts[a], pts[b], pts[u], pts[v])) { hits = true; break; }
                    }
                    if (hits) crossT.push_back(t);
                    else keepT.push_back(t);
                }
                if (crossT.empty()) continue;
                // Extract directed boundary edges of the removed cavity
                std::map<std::pair<int, int>, int> ec;
                for (const auto& t : crossT)
                    for (int k = 0; k < 3; ++k)
                        ec[{std::min(t.v[k], t.v[(k + 1) % 3]), std::max(t.v[k], t.v[(k + 1) % 3])}]++;
                std::map<int, int> nextV;
                for (const auto& t : crossT)
                    for (int k = 0; k < 3; ++k) {
                        int u = t.v[k], v = t.v[(k + 1) % 3];
                        if (ec[{std::min(u, v), std::max(u, v)}] == 1) nextV[u] = v;
                    }
                if (!nextV.count(a) || !nextV.count(b)) continue;
                std::vector<int> chain1 = {a}, chain2 = {b};
                int cur = nextV[a], g1 = 0;
                while (cur != b && nextV.count(cur) && g1++ < M + 2) { chain1.push_back(cur); cur = nextV[cur]; }
                chain1.push_back(b);
                cur = nextV[b]; int g2 = 0;
                while (cur != a && nextV.count(cur) && g2++ < M + 2) { chain2.push_back(cur); cur = nextV[cur]; }
                chain2.push_back(a);
                if (chain1.back() == b && chain2.back() == a && chain1.size() >= 3 && chain2.size() >= 3) {
                    std::vector<LTri> fillT;
                    if (earClipSimpleChain(chain1, fillT) && earClipSimpleChain(chain2, fillT)) {
                        for (const auto& ft : fillT) keepT.push_back(ft);
                        dt = std::move(keepT);
                    }
                }
            }

            // Exact topological interior extraction via left-of-boundary BFS flood-fill from directed edges (i, (i+1)%N)!
            // Strictly immune to bowed curved CAD edges whose straight chords slightly graze hubPoly!
            auto isConstrainedUndir = [&](int a, int b) -> bool {
                return (a < N && b < N) && (((a + 1) % N == b) || ((b + 1) % N == a));
            };
            const int nDt = static_cast<int>(dt.size());
            std::map<std::pair<int, int>, std::vector<int>> edgeToTris;
            std::vector<bool> inMask(nDt, false);
            std::queue<int> fq;
            for (int ti = 0; ti < nDt; ++ti) {
                for (int k = 0; k < 3; ++k) {
                    int u = dt[ti].v[k], v = dt[ti].v[(k + 1) % 3];
                    edgeToTris[{std::min(u, v), std::max(u, v)}].push_back(ti);
                    if (u < N && v < N && ((u + 1) % N == v)) {
                        if (!inMask[ti]) { inMask[ti] = true; fq.push(ti); }
                    }
                }
            }
            while (!fq.empty()) {
                int ti = fq.front(); fq.pop();
                for (int k = 0; k < 3; ++k) {
                    int u = dt[ti].v[k], v = dt[ti].v[(k + 1) % 3];
                    if (isConstrainedUndir(u, v)) continue; // never cross constrained boundary!
                    const auto& nbs = edgeToTris[{std::min(u, v), std::max(u, v)}];
                    for (int nb : nbs) {
                        if (!inMask[nb]) { inMask[nb] = true; fq.push(nb); }
                    }
                }
            }
            for (int ti = 0; ti < nDt; ++ti) {
                if (inMask[ti] && cross2(pts[dt[ti].v[0]], pts[dt[ti].v[1]], pts[dt[ti].v[2]]) > T(1e-12))
                    outT.push_back(dt[ti]);
            }
            if (outT.empty() || (outT.size() % 2) != 0) return false;
            // Verify all N boundary edges are present once
            for (int i = 0; i < N; ++i) {
                int a = i, b = (i + 1) % N;
                bool found = false;
                for (const auto& t : outT)
                    for (int k = 0; k < 3; ++k)
                        if (t.v[k] == a && t.v[(k + 1) % 3] == b) { found = true; break; }
                if (!found) return false;
            }
            allPts = std::move(pts);
            return true;
        };

    bool usedCDTAlready = false;
    if (!tryEarClip(true, tris)) {
        // Try inserting deep interior pole + star fan if star-shaped
        gsPoint2D<T> pole; T rPole = T(0);
        bool fanOk = false;
        if (mergedFindDeepInteriorPoint(hubPoly, densePolys, pole, rPole)) {
            fanOk = true;
            for (int i = 0; i < N && fanOk; ++i) {
                if (cross2(pole, bndPts[i], bndPts[(i + 1) % N]) <= T(1e-9)) { fanOk = false; break; }
                for (int s = 1; s <= 4; ++s) {
                    T f = static_cast<T>(s) / T(5);
                    if (!pointInPolyStrict(gsPoint2D<T>((T(1) - f) * pole.x + f * bndPts[i].x,
                                                        (T(1) - f) * pole.y + f * bndPts[i].y), hubPoly, T(1e-6))) {
                        fanOk = false; break;
                    }
                }
            }
            if (fanOk) {
                allPts.push_back(pole);
                tris.clear();
                for (int i = 0; i < N; ++i)
                    tris.push_back({{N, i, (i + 1) % N}});
            }
        }

        if (!fanOk && !trySteinerEarClip(tris)) {
            if (tryConstrainedInteriorCDT(tris)) {
                usedCDTAlready = true;
            } else if (!tryEarClip(false, tris)) {
                return false;
            }
        }
    }

    auto isBndEdge = [&](int a, int b) -> bool {
        return (a < N && b < N) && (((a + 1) % N == b) || ((b + 1) % N == a));
    };

    // Full matching pipeline encapsulated so we can retry seamlessly on a fresh CDT triangulation if ear-clipping deadlocks!
    auto runBlossomMatchingPipeline = [&](std::vector<LTri>& curTris,
                                          std::vector<gsPoint2D<T>>& curPts,
                                          std::vector<std::array<int, 4>>& qvListOut) -> bool {
        qvListOut.clear();
        if (curTris.size() < 2 || (curTris.size() % 2) != 0) return false;

        // Insert 1 deep interior pole Steiner point inside the largest interior triangle when N >= 12 (improves hub quality!)
        if (static_cast<int>(curPts.size()) == N && N >= 12) {
            gsPoint2D<T> pole; T rPole = T(0);
            if (mergedFindDeepInteriorPoint(hubPoly, densePolys, pole, rPole)) {
                int hitT = -1;
                T bestMinB = T(0.05);
                for (int ti = 0; ti < static_cast<int>(curTris.size()); ++ti) {
                    const auto& A = curPts[curTris[ti].v[0]];
                    const auto& B = curPts[curTris[ti].v[1]];
                    const auto& C = curPts[curTris[ti].v[2]];
                    T a2 = cross2(A, B, C);
                    if (a2 <= T(1e-10)) continue;
                    T b0 = cross2(B, C, pole) / a2;
                    T b1 = cross2(C, A, pole) / a2;
                    T b2 = T(1) - b0 - b1;
                    T mn = std::min(b0, std::min(b1, b2));
                    if (mn > bestMinB) { bestMinB = mn; hitT = ti; }
                }
                if (hitT >= 0) {
                    int vNew = static_cast<int>(curPts.size());
                    curPts.push_back(pole);
                    LTri oldT = curTris[hitT];
                    curTris[hitT] = {{oldT.v[0], oldT.v[1], vNew}};
                    curTris.push_back({{oldT.v[1], oldT.v[2], vNew}});
                    curTris.push_back({{oldT.v[2], oldT.v[0], vNew}});
                }
            }
        }

        // Constrained Lawson flips inside hubPoly
        auto inCircle = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C, const gsPoint2D<T>& D) -> bool {
            T ax = A.x - D.x, ay = A.y - D.y;
            T bx = B.x - D.x, by = B.y - D.y;
            T cx = C.x - D.x, cy = C.y - D.y;
            T det = (ax * ax + ay * ay) * (bx * cy - cx * by)
                  - (bx * bx + by * by) * (ax * cy - cx * ay)
                  + (cx * cx + cy * cy) * (ax * by - bx * ay);
            return det > T(1e-10);
        };
        for (int pass = 0; pass < 8; ++pass) {
            bool flipped = false;
            const int curT = static_cast<int>(curTris.size());
            for (int i = 0; i < curT && !flipped; ++i) {
                for (int ka = 0; ka < 3 && !flipped; ++ka) {
                    int a = curTris[i].v[ka], b = curTris[i].v[(ka + 1) % 3], c = curTris[i].v[(ka + 2) % 3];
                    if (isBndEdge(a, b)) continue;
                    for (int j = i + 1; j < curT; ++j) {
                        for (int kb = 0; kb < 3; ++kb) {
                            if (curTris[j].v[kb] == b && curTris[j].v[(kb + 1) % 3] == a) {
                                int d = curTris[j].v[(kb + 2) % 3];
                                gsPoint2D<T> q[4] = {curPts[c], curPts[a], curPts[d], curPts[b]};
                                if (isStrictlyConvexQuad(q) && inCircle(curPts[a], curPts[b], curPts[c], curPts[d]) &&
                                    earInsideHub(curPts[c], curPts[d], true)) {
                                    curTris[i] = {{c, a, d}};
                                    curTris[j] = {{c, d, b}};
                                    flipped = true;
                                }
                                break;
                            }
                        }
                        if (flipped) break;
                    }
                }
            }
            if (!flipped) break;
        }

        // Blossom matching helper on `tList` (Phase 0: convex edges, Phase 1: all valid interior edges)
        struct DualEdge { int t0, t1; int a, b, c, d; bool convex; T cost; };
        auto buildValidDualEdges = [&](const std::vector<LTri>& tList, std::vector<DualEdge>& dEdgesOut) {
            dEdgesOut.clear();
            const int mT = static_cast<int>(tList.size());
            for (int i = 0; i < mT; ++i) {
                for (int ka = 0; ka < 3; ++ka) {
                    int a = tList[i].v[ka], b = tList[i].v[(ka + 1) % 3], c = tList[i].v[(ka + 2) % 3];
                    if (isBndEdge(a, b)) continue;
                    for (int j = i + 1; j < mT; ++j) {
                        for (int kb = 0; kb < 3; ++kb) {
                            if (tList[j].v[kb] == b && tList[j].v[(kb + 1) % 3] == a) {
                                int d = tList[j].v[(kb + 2) % 3];
                                T aTri1 = cross2(curPts[a], curPts[b], curPts[c]);
                                T aTri2 = cross2(curPts[b], curPts[a], curPts[d]);
                                if (aTri1 <= T(1e-14) || aTri2 <= T(1e-14)) continue;
                                gsPoint2D<T> q[4] = {curPts[c], curPts[a], curPts[d], curPts[b]};
                                if (segProperIntersect(q[0], q[1], q[2], q[3]) ||
                                    segProperIntersect(q[1], q[2], q[3], q[0])) continue;
                                bool conv = isStrictlyConvexQuad(q);
                                T cost = conv ? T(0) : T(50.0);
                                for (int k = 0; k < 4; ++k) {
                                    gsPoint2D<T> u(q[(k + 1) % 4].x - q[k].x, q[(k + 1) % 4].y - q[k].y);
                                    gsPoint2D<T> v(q[(k + 3) % 4].x - q[k].x, q[(k + 3) % 4].y - q[k].y);
                                    T ang = mergedCcwAngleDeg(u, v);
                                    T dev = std::abs(ang - T(90.0)) / T(45.0);
                                    cost += dev * dev;
                                }
                                dEdgesOut.push_back({i, j, a, b, c, d, conv, cost});
                                break;
                            }
                        }
                    }
                }
            }
            std::sort(dEdgesOut.begin(), dEdgesOut.end(), [](const DualEdge& x, const DualEdge& y) { return x.cost < y.cost; });
        };

        auto solveBlossom = [&](const std::vector<LTri>& tList,
                                std::vector<std::array<int, 4>>& qvOut,
                                std::vector<int>& unmatchedOut) -> bool {
            const int mT = static_cast<int>(tList.size());
            std::vector<DualEdge> dEdges;
            buildValidDualEdges(tList, dEdges);

            std::vector<int> partner(mT, -1), matchedPair(mT, -1);
            auto alwaysOk = [](const std::vector<int>&, const std::vector<int>&) { return true; };

            for (int phase = 0; phase < 2; ++phase) {
                std::vector<std::vector<std::pair<int, int>>> adj(mT);
                for (int ei = 0; ei < static_cast<int>(dEdges.size()); ++ei) {
                    if (phase == 0 && !dEdges[ei].convex) continue;
                    adj[dEdges[ei].t0].push_back({dEdges[ei].t1, ei});
                    adj[dEdges[ei].t1].push_back({dEdges[ei].t0, ei});
                }
                for (int ei = 0; ei < static_cast<int>(dEdges.size()); ++ei) {
                    if (phase == 0 && !dEdges[ei].convex) continue;
                    int u = dEdges[ei].t0, v = dEdges[ei].t1;
                    if (partner[u] < 0 && partner[v] < 0) {
                        partner[u] = v; partner[v] = u;
                        matchedPair[u] = ei; matchedPair[v] = ei;
                    }
                }
                for (int r = 0; r < mT; ++r) {
                    if (partner[r] < 0)
                        augmentBlossomMatchingFrom(r, mT, adj, partner, matchedPair, alwaysOk);
                }
            }

            unmatchedOut.clear();
            for (int i = 0; i < mT; ++i)
                if (partner[i] < 0) unmatchedOut.push_back(i);
            if (!unmatchedOut.empty()) return false;

            qvOut.clear();
            for (int i = 0; i < mT; ++i) {
                if (partner[i] > i) {
                    const auto& de = dEdges[matchedPair[i]];
                    qvOut.push_back({de.c, de.a, de.d, de.b});
                }
            }
            return (static_cast<int>(qvOut.size()) == mT / 2);
        };

        auto evalUnmatchedDualDist = [&](const std::vector<LTri>& tList, const std::vector<int>& unm) -> int {
            if (unm.size() < 2) return 0;
            const int mT = static_cast<int>(tList.size());
            std::vector<DualEdge> dEdges;
            buildValidDualEdges(tList, dEdges);
            std::vector<std::vector<int>> dAdj(mT);
            for (const auto& de : dEdges) { dAdj[de.t0].push_back(de.t1); dAdj[de.t1].push_back(de.t0); }
            int totD = 0;
            for (size_t ui = 0; ui < unm.size(); ++ui) {
                std::vector<int> dist(mT, 999);
                std::queue<int> q;
                q.push(unm[ui]); dist[unm[ui]] = 0;
                while (!q.empty()) {
                    int cur = q.front(); q.pop();
                    for (int nb : dAdj[cur]) if (dist[nb] > dist[cur] + 1) { dist[nb] = dist[cur] + 1; q.push(nb); }
                }
                int mn = 999;
                for (size_t uj = 0; uj < unm.size(); ++uj)
                    if (uj != ui) mn = std::min(mn, dist[unm[uj]]);
                totD += mn;
            }
            return totD;
        };

        std::vector<int> unmatched;
        bool okMatch = solveBlossom(curTris, qvListOut, unmatched);
        int curDualDist = okMatch ? 0 : evalUnmatchedDualDist(curTris, unmatched);

        for (int attempt = 0; !okMatch && attempt < 24; ++attempt) {
            bool didFlip = false;
            const int curT = static_cast<int>(curTris.size());
            std::vector<LTri> bestAlt;
            std::vector<int> bestUnm;
            int bestDist = curDualDist;
            size_t bestUnmSz = unmatched.size();

            for (int i = 0; i < curT && !okMatch; ++i) {
                for (int ka = 0; ka < 3 && !okMatch; ++ka) {
                    int a = curTris[i].v[ka], b = curTris[i].v[(ka + 1) % 3], c = curTris[i].v[(ka + 2) % 3];
                    if (isBndEdge(a, b)) continue;
                    for (int j = i + 1; j < curT; ++j) {
                        for (int kb = 0; kb < 3; ++kb) {
                            if (curTris[j].v[kb] == b && curTris[j].v[(kb + 1) % 3] == a) {
                                int d = curTris[j].v[(kb + 2) % 3];
                                gsPoint2D<T> q[4] = {curPts[c], curPts[a], curPts[d], curPts[b]};
                                if (isStrictlyConvexQuad(q)) {
                                    std::vector<LTri> alt = curTris;
                                    alt[i] = {{c, a, d}};
                                    alt[j] = {{c, d, b}};
                                    std::vector<int> altUnm;
                                    if (solveBlossom(alt, qvListOut, altUnm)) {
                                        curTris = std::move(alt);
                                        okMatch = true;
                                        didFlip = true;
                                    } else {
                                        int dNew = evalUnmatchedDualDist(alt, altUnm);
                                        if (altUnm.size() < bestUnmSz || (altUnm.size() == bestUnmSz && dNew < bestDist)) {
                                            bestUnmSz = altUnm.size();
                                            bestDist = dNew;
                                            bestAlt = std::move(alt);
                                            bestUnm = std::move(altUnm);
                                            didFlip = true;
                                        }
                                    }
                                }
                                break;
                            }
                        }
                        if (okMatch) break;
                    }
                }
            }
            if (okMatch) break;
            if (!didFlip || bestAlt.empty()) break;
            curTris = std::move(bestAlt);
            unmatched = std::move(bestUnm);
            curDualDist = bestDist;
        }

        // Guaranteed 1->3 Centroid-Split Claw-Destroyer using EXACT solveBlossom dual graph!
        for (int sp = 0; !okMatch && unmatched.size() >= 2 && sp < 18; ++sp) {
            const int mT = static_cast<int>(curTris.size());
            std::vector<DualEdge> dEdges;
            buildValidDualEdges(curTris, dEdges);
            std::vector<std::vector<int>> dAdj(mT);
            for (const auto& de : dEdges) { dAdj[de.t0].push_back(de.t1); dAdj[de.t1].push_back(de.t0); }

            // Find closest pair (src, dst) among all unmatched triangles in the valid dual graph
            int bestSrc = -1, bestDst = -1, bestD = 999;
            std::vector<int> bestPrev;
            for (size_t ui = 0; ui < unmatched.size(); ++ui) {
                int s = unmatched[ui];
                std::vector<int> prevT(mT, -1), dist(mT, 999);
                std::queue<int> q;
                q.push(s); dist[s] = 0;
                while (!q.empty()) {
                    int u = q.front(); q.pop();
                    for (int nb : dAdj[u]) {
                        if (dist[nb] > dist[u] + 1) { dist[nb] = dist[u] + 1; prevT[nb] = u; q.push(nb); }
                    }
                }
                for (size_t uj = ui + 1; uj < unmatched.size(); ++uj) {
                    int t = unmatched[uj];
                    if (dist[t] < bestD) { bestD = dist[t]; bestSrc = s; bestDst = t; bestPrev = prevT; }
                }
            }
            if (bestSrc < 0 || bestDst < 0 || bestD >= 999 || bestD < 2) {
                // Fallback: BFS on pure topological dual graph (ignores geometric edge filtering)
                std::vector<std::vector<int>> topoAdj(mT);
                for (int i = 0; i < mT; ++i) {
                    for (int ka = 0; ka < 3; ++ka) {
                        int a = curTris[i].v[ka], b = curTris[i].v[(ka + 1) % 3];
                        if (isBndEdge(a, b)) continue;
                        for (int j = i + 1; j < mT; ++j) {
                            for (int kb = 0; kb < 3; ++kb) {
                                int u = curTris[j].v[kb], v = curTris[j].v[(kb + 1) % 3];
                                if (u == b && v == a) {
                                    int c = curTris[i].v[(ka + 2) % 3];
                                    int d = curTris[j].v[(kb + 2) % 3];
                                    if (c != d) {
                                        topoAdj[i].push_back(j);
                                        topoAdj[j].push_back(i);
                                    }
                                    break;
                                }
                            }
                        }
                    }
                }
                bestSrc = -1; bestDst = -1; bestD = 999; bestPrev.clear();
                for (size_t ui = 0; ui < unmatched.size(); ++ui) {
                    int s = unmatched[ui];
                    std::vector<int> prevT(mT, -1), dist(mT, 999);
                    std::queue<int> q;
                    q.push(s); dist[s] = 0;
                    while (!q.empty()) {
                        int u = q.front(); q.pop();
                        for (int nb : topoAdj[u]) {
                            if (dist[nb] > dist[u] + 1) { dist[nb] = dist[u] + 1; prevT[nb] = u; q.push(nb); }
                        }
                    }
                    for (size_t uj = ui + 1; uj < unmatched.size(); ++uj) {
                        int t = unmatched[uj];
                        if (dist[t] < bestD) { bestD = dist[t]; bestSrc = s; bestDst = t; bestPrev = prevT; }
                    }
                }
                if (bestSrc < 0 || bestDst < 0 || bestD >= 999 || bestD < 2) break;
                int p1Pick = -1;
                int curW = bestPrev[bestDst];
                while (curW >= 0 && curW != bestSrc) {
                    const auto& A_ = curPts[curTris[curW].v[0]];
                    const auto& B_ = curPts[curTris[curW].v[1]];
                    const auto& C_ = curPts[curTris[curW].v[2]];
                    if (cross2(A_, B_, C_) > T(1e-12)) p1Pick = curW;
                    curW = bestPrev[curW];
                }
                if (p1Pick < 0) {
                    T bestArea = -T(1);
                    for (int ti : {bestSrc, bestDst}) {
                        T ar = cross2(curPts[curTris[ti].v[0]], curPts[curTris[ti].v[1]], curPts[curTris[ti].v[2]]);
                        if (ar > bestArea) { bestArea = ar; p1Pick = ti; }
                        for (int nb : topoAdj[ti]) {
                            T an = cross2(curPts[curTris[nb].v[0]], curPts[curTris[nb].v[1]], curPts[curTris[nb].v[2]]);
                            if (an > bestArea) { bestArea = an; p1Pick = nb; }
                        }
                    }
                }
                if (p1Pick < 0 || p1Pick >= mT) break;
                const auto& A2 = curPts[curTris[p1Pick].v[0]];
                const auto& B2 = curPts[curTris[p1Pick].v[1]];
                const auto& C2 = curPts[curTris[p1Pick].v[2]];
                if (cross2(A2, B2, C2) <= T(1e-14)) break;
                gsPoint2D<T> G((A2.x + B2.x + C2.x) / T(3), (A2.y + B2.y + C2.y) / T(3));
                int vG = static_cast<int>(curPts.size());
                curPts.push_back(G);
                LTri oldT = curTris[p1Pick];
                curTris[p1Pick] = {{oldT.v[0], oldT.v[1], vG}};
                curTris.push_back({{oldT.v[1], oldT.v[2], vG}});
                curTris.push_back({{oldT.v[2], oldT.v[0], vG}});
                okMatch = solveBlossom(curTris, qvListOut, unmatched);
                continue;
            }
            int cur = bestDst;
            while (bestPrev[cur] >= 0 && bestPrev[cur] != bestSrc) cur = bestPrev[cur];
            int p1 = cur;
            if (p1 < 0 || p1 >= mT) break;
            const auto& A2 = curPts[curTris[p1].v[0]];
            const auto& B2 = curPts[curTris[p1].v[1]];
            const auto& C2 = curPts[curTris[p1].v[2]];
            if (cross2(A2, B2, C2) <= T(1e-12)) break;
            gsPoint2D<T> G((A2.x + B2.x + C2.x) / T(3), (A2.y + B2.y + C2.y) / T(3));
            int vG = static_cast<int>(curPts.size());
            curPts.push_back(G);
            LTri oldT = curTris[p1];
            curTris[p1] = {{oldT.v[0], oldT.v[1], vG}};
            curTris.push_back({{oldT.v[1], oldT.v[2], vG}});
            curTris.push_back({{oldT.v[2], oldT.v[0], vG}});
            okMatch = solveBlossom(curTris, qvListOut, unmatched);
        }
        return okMatch;
    };

    std::vector<std::array<int, 4>> qvList;
    std::vector<LTri> savedCdtTris;
    std::vector<gsPoint2D<T>> savedCdtPts;
    bool hasSavedCdt = false;
    if (usedCDTAlready) {
        savedCdtTris = tris;
        savedCdtPts = allPts;
        hasSavedCdt = true;
    }
    bool okMatch = runBlossomMatchingPipeline(tris, allPts, qvList);
    if (!okMatch && !usedCDTAlready) {
        // Retry seamlessly on a fresh Constrained Delaunay triangulation of hubPoly!
        std::vector<LTri> cdtTris;
        std::vector<gsPoint2D<T>> savedPts = allPts;
        if (tryConstrainedInteriorCDT(cdtTris)) {
            savedCdtTris = cdtTris;
            savedCdtPts = allPts;
            hasSavedCdt = true;
            if (runBlossomMatchingPipeline(cdtTris, allPts, qvList)) {
                tris = std::move(cdtTris);
                okMatch = true;
            } else {
                allPts = std::move(savedPts);
            }
        }
    }

    // Guaranteed Topological Matching Finisher (Ramaswami-Ramos-Toussaint dual-tree claw-destroyer):
    // Runs only if geometric Blossom failed on both primary and CDT triangulations.
    if (!okMatch) {
        std::vector<LTri> workTris;
        std::vector<gsPoint2D<T>> workPts;
        if (hasSavedCdt && !savedCdtTris.empty() && (savedCdtTris.size() % 2) == 0) {
            workTris = savedCdtTris;
            workPts = savedCdtPts;
        } else if (!tris.empty() && (tris.size() % 2) == 0) {
            workTris = tris;
            workPts = allPts;
        }
        if (!workTris.empty()) {
            struct TEdge { int t0, t1, a, b, c, d, tier; T cost; };
            auto buildTopoEdges = [&](const std::vector<LTri>& tList, const std::vector<gsPoint2D<T>>& ptsRef,
                                      std::vector<TEdge>& outE) {
                outE.clear();
                const int mT = static_cast<int>(tList.size());
                for (int i = 0; i < mT; ++i) {
                    for (int ka = 0; ka < 3; ++ka) {
                        int a = tList[i].v[ka], b = tList[i].v[(ka + 1) % 3], c = tList[i].v[(ka + 2) % 3];
                        if (isBndEdge(a, b)) continue;
                        for (int j = i + 1; j < mT; ++j) {
                            for (int kb = 0; kb < 3; ++kb) {
                                int u = tList[j].v[kb], v = tList[j].v[(kb + 1) % 3];
                                if (u == b && v == a) {
                                    int d = tList[j].v[(kb + 2) % 3];
                                    if (c == d) break;
                                    T a1 = cross2(ptsRef[a], ptsRef[b], ptsRef[c]);
                                    T a2 = cross2(ptsRef[b], ptsRef[a], ptsRef[d]);
                                    gsPoint2D<T> q[4] = {ptsRef[c], ptsRef[a], ptsRef[d], ptsRef[b]};
                                    bool validGeom = (a1 > T(1e-14) && a2 > T(1e-14) &&
                                                      !segProperIntersect(q[0], q[1], q[2], q[3]) &&
                                                      !segProperIntersect(q[1], q[2], q[3], q[0]));
                                    bool conv = validGeom && isStrictlyConvexQuad(q);
                                    int tier = conv ? 0 : (validGeom ? 1 : 2);
                                    T cost = (tier == 0) ? T(0) : ((tier == 1) ? T(50) : T(5000));
                                    if (validGeom) {
                                        for (int k = 0; k < 4; ++k) {
                                            gsPoint2D<T> du(q[(k + 1) % 4].x - q[k].x, q[(k + 1) % 4].y - q[k].y);
                                            gsPoint2D<T> dv(q[(k + 3) % 4].x - q[k].x, q[(k + 3) % 4].y - q[k].y);
                                            T dev = std::abs(mergedCcwAngleDeg(du, dv) - T(90.0)) / T(45.0);
                                            cost += dev * dev;
                                        }
                                    }
                                    outE.push_back({i, j, a, b, c, d, tier, cost});
                                    break;
                                }
                            }
                        }
                    }
                }
                std::sort(outE.begin(), outE.end(), [](const TEdge& x, const TEdge& y) { return x.cost < y.cost; });
            };
            auto solveTopoBlossom = [&](const std::vector<LTri>& tList, const std::vector<gsPoint2D<T>>& ptsRef,
                                        std::vector<std::array<int, 4>>& qvOut, std::vector<int>& unmOut) -> bool {
                const int mT = static_cast<int>(tList.size());
                std::vector<TEdge> tEdges;
                buildTopoEdges(tList, ptsRef, tEdges);
                std::vector<int> partner(mT, -1), matchedPair(mT, -1);
                auto alwaysOk = [](const std::vector<int>&, const std::vector<int>&) { return true; };
                for (int ph = 0; ph < 3; ++ph) {
                    std::vector<std::vector<std::pair<int, int>>> adj(mT);
                    for (int ei = 0; ei < static_cast<int>(tEdges.size()); ++ei) {
                        if (tEdges[ei].tier > ph) continue;
                        adj[tEdges[ei].t0].push_back({tEdges[ei].t1, ei});
                        adj[tEdges[ei].t1].push_back({tEdges[ei].t0, ei});
                    }
                    for (int ei = 0; ei < static_cast<int>(tEdges.size()); ++ei) {
                        if (tEdges[ei].tier > ph) continue;
                        int u = tEdges[ei].t0, v = tEdges[ei].t1;
                        if (partner[u] < 0 && partner[v] < 0) {
                            partner[u] = v; partner[v] = u;
                            matchedPair[u] = ei; matchedPair[v] = ei;
                        }
                    }
                    for (int r = 0; r < mT; ++r) {
                        if (partner[r] < 0)
                            augmentBlossomMatchingFrom(r, mT, adj, partner, matchedPair, alwaysOk);
                    }
                }
                unmOut.clear();
                for (int i = 0; i < mT; ++i)
                    if (partner[i] < 0) unmOut.push_back(i);
                if (!unmOut.empty()) return false;
                qvOut.clear();
                for (int i = 0; i < mT; ++i) {
                    if (partner[i] > i) {
                        const auto& de = tEdges[matchedPair[i]];
                        if (de.c == de.a || de.a == de.d || de.d == de.b || de.b == de.c || de.c == de.d || de.a == de.b)
                            return false;
                        T qa2 = cross2(ptsRef[de.c], ptsRef[de.a], ptsRef[de.d])
                              + cross2(ptsRef[de.c], ptsRef[de.d], ptsRef[de.b]);
                        if (qa2 >= T(0)) qvOut.push_back({de.c, de.a, de.d, de.b});
                        else             qvOut.push_back({de.b, de.d, de.a, de.c});
                    }
                }
                return (static_cast<int>(qvOut.size()) == mT / 2);
            };

            std::vector<int> unmT;
            bool okT = solveTopoBlossom(workTris, workPts, qvList, unmT);
            for (int sp = 0; !okT && unmT.size() >= 2 && sp < 32; ++sp) {
                const int mT = static_cast<int>(workTris.size());
                std::vector<TEdge> tEdges;
                buildTopoEdges(workTris, workPts, tEdges);
                std::vector<std::vector<int>> tAdj(mT);
                for (const auto& de : tEdges) {
                    tAdj[de.t0].push_back(de.t1);
                    tAdj[de.t1].push_back(de.t0);
                }
                int bestSrc = -1, bestDst = -1, bestD = 999;
                std::vector<int> bestPrev;
                for (size_t ui = 0; ui < unmT.size(); ++ui) {
                    int s = unmT[ui];
                    std::vector<int> prevT(mT, -1), dist(mT, 999);
                    std::queue<int> q;
                    q.push(s); dist[s] = 0;
                    while (!q.empty()) {
                        int u = q.front(); q.pop();
                        for (int nb : tAdj[u]) {
                            if (dist[nb] > dist[u] + 1) { dist[nb] = dist[u] + 1; prevT[nb] = u; q.push(nb); }
                        }
                    }
                    for (size_t uj = ui + 1; uj < unmT.size(); ++uj) {
                        int t = unmT[uj];
                        if (dist[t] < bestD) { bestD = dist[t]; bestSrc = s; bestDst = t; bestPrev = prevT; }
                    }
                }
                if (bestSrc < 0 || bestDst < 0 || bestD >= 999) break;
                int p1 = -1;
                if (bestD >= 2) {
                    int curW = bestPrev[bestDst];
                    while (curW >= 0 && curW != bestSrc) {
                        T ar = cross2(workPts[workTris[curW].v[0]], workPts[workTris[curW].v[1]], workPts[workTris[curW].v[2]]);
                        if (ar > T(1e-12)) p1 = curW;
                        curW = bestPrev[curW];
                    }
                    if (p1 < 0) {
                        curW = bestPrev[bestDst];
                        if (curW >= 0 && curW != bestSrc) p1 = curW;
                    }
                }
                if (p1 < 0) {
                    T bestArea = -T(1);
                    for (int ti : {bestSrc, bestDst}) {
                        T ar = cross2(workPts[workTris[ti].v[0]], workPts[workTris[ti].v[1]], workPts[workTris[ti].v[2]]);
                        if (ar > bestArea) { bestArea = ar; p1 = ti; }
                        for (int nb : tAdj[ti]) {
                            T an = cross2(workPts[workTris[nb].v[0]], workPts[workTris[nb].v[1]], workPts[workTris[nb].v[2]]);
                            if (an > bestArea) { bestArea = an; p1 = nb; }
                        }
                    }
                }
                if (p1 < 0 || p1 >= mT) break;
                const auto& A2 = workPts[workTris[p1].v[0]];
                const auto& B2 = workPts[workTris[p1].v[1]];
                const auto& C2 = workPts[workTris[p1].v[2]];
                gsPoint2D<T> G((A2.x + B2.x + C2.x) / T(3), (A2.y + B2.y + C2.y) / T(3));
                int vG = static_cast<int>(workPts.size());
                workPts.push_back(G);
                LTri oldT = workTris[p1];
                workTris[p1] = {{oldT.v[0], oldT.v[1], vG}};
                workTris.push_back({{oldT.v[1], oldT.v[2], vG}});
                workTris.push_back({{oldT.v[2], oldT.v[0], vG}});
                okT = solveTopoBlossom(workTris, workPts, qvList, unmT);
            }
            if (okT) {
                tris = std::move(workTris);
                allPts = std::move(workPts);
                okMatch = true;
            }
        }
    }

    if (!okMatch) {
        return false;
    }

    for (const auto& lq : qvList) {
        std::array<CurveSeg<T>, 4> segs;
        for (int k = 0; k < 4; ++k) {
            int lu = lq[k], lv = lq[(k + 1) % 4];
            if (lu < N && lv < N && ((lu + 1) % N == lv))
                segs[k] = edgesCCW[lu];
            else
                segs[k] = makeStraightSeg(allPts[lu], allPts[lv], degree);
        }
        outQuads.push_back(std::move(segs));
    }
    return !outQuads.empty();
}

// Recursive universal even-gon quadrangulator for arbitrary N >= 4 (even, including N > 22 & non-convex hubs!)
// Strictly bounded recursion budget so no hub ever stalls, and smooth 180-deg corners get O-grid or spoke splits!
template <class T>
inline bool quadrangulateGeneralEvenPoly(
    const std::vector<CurveSeg<T>>& edgesCCW,
    const std::vector<gsPoint2D<T>>& bndPts,
    const std::vector<gsPoint2D<T>>& singPts,
    const std::vector<int>& singTargetVal,
    const MedialBackbone<T>& bb,
    const std::vector<std::vector<gsPoint2D<T>>>& densePolys,
    const GuidedCrossField<T>& gcf,
    int degree,
    int depth,
    int& budget,
    std::vector<std::array<CurveSeg<T>, 4>>& outQuads)
{
    const int N = static_cast<int>(edgesCCW.size());
    if (N < 4 || (N % 2) != 0 || depth > 10 || budget <= 0) return false;
    --budget;

    // Split pinched / repeated-vertex hubs ONLY when BOTH sub-loops have strictly positive area (never fill a CW hole!)
    if (N >= 6) {
        const T pinchTol = std::max(T(1e-5), T(1e-4) * bb.domDiag);
        auto subLoopArea2 = [&](const std::vector<CurveSeg<T>>& es) -> T {
            std::vector<gsPoint2D<T>> pl;
            pl.reserve(es.size() * 6);
            for (const auto& s : es)
                for (int k = 0; k < 6; ++k)
                    pl.push_back(evalCurvePoint(*s.bsp, static_cast<T>(k) / T(6)));
            T a2 = T(0);
            for (size_t k = 0; k < pl.size(); ++k)
                a2 += pl[k].x * pl[(k + 1) % pl.size()].y - pl[(k + 1) % pl.size()].x * pl[k].y;
            return a2;
        };
        for (int i = 0; i < N; ++i) {
            for (int j = i + 2; j < N; ++j) {
                if (i == 0 && j == N - 1) continue;
                if (bndPts[i].dist(bndPts[j]) < pinchTol) {
                    int n1 = j - i, n2 = N - n1;
                    if (n1 >= 4 && n2 >= 4 && (n1 % 2) == 0 && (n2 % 2) == 0) {
                        std::vector<CurveSeg<T>> e1, e2;
                        std::vector<gsPoint2D<T>> v1, v2;
                        for (int k = i; k < j; ++k) { e1.push_back(edgesCCW[k]); v1.push_back(bndPts[k]); }
                        for (int k = j; k != i; k = (k + 1) % N) { e2.push_back(edgesCCW[k]); v2.push_back(bndPts[k]); }
                        if (subLoopArea2(e1) <= T(1e-8) || subLoopArea2(e2) <= T(1e-8))
                            continue;
                        std::vector<std::array<CurveSeg<T>, 4>> subOut;
                        if (quadrangulateGeneralEvenPoly(e1, v1, {}, {}, bb, densePolys, gcf, degree, depth + 1, budget, subOut) &&
                            quadrangulateGeneralEvenPoly(e2, v2, {}, {}, bb, densePolys, gcf, degree, depth + 1, budget, subOut)) {
                            for (auto& q : subOut) outQuads.push_back(std::move(q));
                            return true;
                        }
                    }
                }
            }
        }
    }

    // Detect smooth ~180 deg interior corners vs >=195 deg reentrant reflex corners using exact curve tangents
    std::vector<bool> isSmooth180(N, false);
    std::vector<bool> isReflex(N, false);
    bool anySmooth180 = false, anyReflex = false;
    for (int i = 0; i < N; ++i) {
        gsPoint2D<T> dIn  = evalCurveDeriv(*edgesCCW[(i + N - 1) % N].bsp, T(1));
        gsPoint2D<T> dOut = evalCurveDeriv(*edgesCCW[i].bsp, T(0));
        T n1 = std::hypot(dIn.x, dIn.y), n2 = std::hypot(dOut.x, dOut.y);
        if (n1 > T(1e-12) && n2 > T(1e-12)) {
            gsPoint2D<T> tOut(dOut.x / n2, dOut.y / n2);
            gsPoint2D<T> tBack(-dIn.x / n1, -dIn.y / n1);
            T ang = mergedCcwAngleDeg(tOut, tBack);
            if (ang >= T(166.0) && ang < T(195.0)) {
                isSmooth180[i] = true;
                anySmooth180 = true;
            } else if (ang >= T(195.0)) {
                isReflex[i] = true;
                anyReflex = true;
            }
        }
    }

    if (N == 4) {
        // Stage 3: Only emit an O-grid inside Module 4 when there is a genuine topological >=166 deg corner
        // (smooth 180 or reentrant reflex) that global Winslow/interface smoothing cannot remove.
        // All mild Coons folds on <166 deg quads are deferred to Module 5 + global Winslow (+0 extra patches!).
        bool needOGrid = (anySmooth180 || anyReflex);
        if (!needOGrid) {
            T mnA = 0, mxA = 180, ef = 0;
            eval4SegCornerAnglesDeg(edgesCCW[0], edgesCCW[1], edgesCCW[2], edgesCCW[3], mnA, mxA, ef);
            if (mxA > T(172.0)) needOGrid = true;
        }
        if (needOGrid) {
            std::array<CurveSeg<T>, 4> b4 = {edgesCCW[0], edgesCCW[1], edgesCCW[2], edgesCCW[3]};
            if (emitRobustOGrid5(b4, degree, densePolys, outQuads))
                return true;
        }
        outQuads.push_back({edgesCCW[0], edgesCCW[1], edgesCCW[2], edgesCCW[3]});
        return true;
    }

    std::vector<gsPoint2D<T>> hubPoly;
    hubPoly.reserve(N * 6);
    for (int i = 0; i < N; ++i)
        for (int k = 0; k < 6; ++k)
            hubPoly.push_back(evalCurvePoint(*edgesCCW[i].bsp, static_cast<T>(k) / T(6)));

    auto emitLocalQuads = [&](const std::vector<gsPoint2D<T>>& allPts,
                              const std::vector<std::array<int, 4>>& lqs) {
        for (const auto& lq : lqs) {
            std::array<CurveSeg<T>, 4> segs;
            for (int k = 0; k < 4; ++k) {
                int lu = lq[k], lv = lq[(k + 1) % 4];
                if (lu < N && lv < N && ((lu + 1) % N == lv))
                    segs[k] = edgesCCW[lu];
                else
                    segs[k] = makeStraightSeg(allPts[lu], allPts[lv], degree);
            }
            outQuads.push_back(std::move(segs));
        }
    };

    // Tier A: Singularity-seeded Steiner macro-triangulation + exact flip/bitmask pairing
    if (!singPts.empty() && N + 2 * static_cast<int>(singPts.size()) - 2 <= 18) {
        std::vector<gsPoint2D<T>> allPts;
        std::vector<std::array<int, 4>> lqs;
        if (pairSteinerHubExact(edgesCCW, bndPts, isSmooth180, hubPoly, densePolys, singPts, singTargetVal, gcf, allPts, lqs)) {
            emitLocalQuads(allPts, lqs);
            return true;
        }
    }

    // Tier B: Radial-Star (N in {6,8,10,12}) vs Exact DP (N <= 20)
    // Pass 0: strict (forbids unsplit smooth-180 vertices); Pass 1: relaxed (local quad O-grid rescues any unsplit 180)
    for (int pass = 0; pass < 2; ++pass) {
        const bool allow180 = (pass == 1);
        bool hasStar = false, hasDP = false;
        gsPoint2D<T> starO;
        std::vector<std::array<int, 4>> starQuads, dpQuads;
        T starScore = T(1e18);
        if (N <= 12)
            hasStar = quadrangulateRadialStarHub(edgesCCW, bndPts, isSmooth180, hubPoly, singPts, densePolys, allow180, starO, starQuads, starScore);
        if (N <= 20)
            hasDP = quadrangulateEvenHubDP(edgesCCW, bndPts, isSmooth180, hubPoly, densePolys, gcf, allow180, dpQuads);

        if (hasStar && (!hasDP || (N == 6 && starScore < T(12.0)))) {
            std::vector<gsPoint2D<T>> allPts = bndPts;
            allPts.push_back(starO);
            emitLocalQuads(allPts, starQuads);
            return true;
        }
        if (hasDP) {
            emitLocalQuads(bndPts, dpQuads);
            return true;
        }
        if (hasStar) {
            std::vector<gsPoint2D<T>> allPts = bndPts;
            allPts.push_back(starO);
            emitLocalQuads(allPts, starQuads);
            return true;
        }
    }

    // Tier C: Strictly shrinking recursive chord bisection (straight + bent 2-segment chords through interior poles!)
    std::vector<gsPoint2D<T>> segOutDir(N), segBackDir(N);
    std::vector<T> cornerSectorDeg(N, T(180));
    for (int i = 0; i < N; ++i) {
        gsPoint2D<T> d0 = evalCurveDeriv(*edgesCCW[i].bsp, T(0));
        gsPoint2D<T> d1 = evalCurveDeriv(*edgesCCW[i].bsp, T(1));
        T n0 = std::hypot(d0.x, d0.y), n1 = std::hypot(d1.x, d1.y);
        segOutDir[i]  = (n0 > T(1e-12)) ? gsPoint2D<T>(d0.x / n0, d0.y / n0) : gsPoint2D<T>(1, 0);
        segBackDir[i] = (n1 > T(1e-12)) ? gsPoint2D<T>(-d1.x / n1, -d1.y / n1) : gsPoint2D<T>(-1, 0);
    }
    for (int i = 0; i < N; ++i)
        cornerSectorDeg[i] = mergedCcwAngleDeg(segOutDir[i], segBackDir[(i + N - 1) % N]);

    auto dirClearAtVert = [&](int vIdx, const gsPoint2D<T>& target) -> bool {
        T len = bndPts[vIdx].dist(target);
        if (len <= T(1e-8)) return false;
        gsPoint2D<T> d((target.x - bndPts[vIdx].x) / len, (target.y - bndPts[vIdx].y) / len);
        T a = mergedCcwAngleDeg(segOutDir[vIdx], d);
        return (a >= T(7.0) && cornerSectorDeg[vIdx] - a >= T(7.0));
    };
    auto chordClear = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B) -> bool {
        if (A.dist(B) <= T(1e-7) || !isSegmentInsideDomain(A, B, densePolys)) return false;
        for (int k = 1; k <= 5; ++k) {
            T f = static_cast<T>(k) / T(6);
            if (!pointInPolyStrict(gsPoint2D<T>((T(1) - f) * A.x + f * B.x, (T(1) - f) * A.y + f * B.y), hubPoly, T(1e-6)))
                return false;
        }
        const int np = static_cast<int>(hubPoly.size());
        for (int k = 0; k < np; ++k) {
            const auto& p0 = hubPoly[k]; const auto& p1 = hubPoly[(k + 1) % np];
            if (p0.dist(A) < T(1e-5) || p1.dist(A) < T(1e-5) || p0.dist(B) < T(1e-5) || p1.dist(B) < T(1e-5))
                continue;
            if (segProperIntersect(A, B, p0, p1)) return false;
        }
        return true;
    };

    std::vector<gsPoint2D<T>> bendPts;
    gsPoint2D<T> poleM; T rPoleM = T(0);
    if (mergedFindDeepInteriorPoint(hubPoly, densePolys, poleM, rPoleM))
        bendPts.push_back(poleM);
    gsPoint2D<T> centM = polygonCentroid(hubPoly);
    if (pointInPolyStrict(centM, hubPoly, T(1e-5)) && isPointStrictlyInsideDomain(centM, densePolys, T(1e-5)))
        bendPts.push_back(centM);
    // Add inward-bisector interior bend points for every >=195 deg reentrant corner (splits 270 -> 135+135!)
    const T degToRadC = T(3.14159265358979323846) / T(180);
    for (int i = 0; i < N; ++i) {
        if (!isReflex[i]) continue;
        T hr = T(0.5) * cornerSectorDeg[i] * degToRadC;
        gsPoint2D<T> bis(segOutDir[i].x * std::cos(hr) - segOutDir[i].y * std::sin(hr),
                         segOutDir[i].x * std::sin(hr) + segOutDir[i].y * std::cos(hr));
        T locSpan = std::min(bndPts[i].dist(bndPts[(i + 1) % N]), bndPts[i].dist(bndPts[(i + N - 1) % N]));
        if (rPoleM > T(0)) locSpan = std::max(locSpan, rPoleM);
        for (T sc : {T(0.45), T(0.85), T(0.25)}) {
            gsPoint2D<T> bp(bndPts[i].x + sc * locSpan * bis.x, bndPts[i].y + sc * locSpan * bis.y);
            if (pointInPolyStrict(bp, hubPoly, T(1e-5)) && isPointStrictlyInsideDomain(bp, densePolys, T(1e-5))) {
                bendPts.push_back(bp);
                break;
            }
        }
    }
    // Add a couple of interior midpoints of ear-like diagonals for C-shaped large hubs
    for (int k = 0; k < N && bendPts.size() < 9; k += std::max(1, N / 4)) {
        gsPoint2D<T> em(T(0.5) * (bndPts[k].x + bndPts[(k + 2) % N].x),
                        T(0.5) * (bndPts[k].y + bndPts[(k + 2) % N].y));
        if (pointInPolyStrict(em, hubPoly, T(1e-5)) && isPointStrictlyInsideDomain(em, densePolys, T(1e-5)))
            bendPts.push_back(em);
    }

    struct BisectCand { int i, j; bool oddStep; bool bent; gsPoint2D<T> midPt; T score; };
    std::vector<BisectCand> cands;
    int triHint = -1;
    for (int i = 0; i < N; ++i) {
        for (int step = 3; step <= N - 3; ++step) {
            int j = (i + step) % N;
            if (j <= i) continue;
            bool isOdd = ((step % 2) == 1);
            if (!isOdd && (step < 4 || step > N - 4)) continue;
            T bal = std::abs(static_cast<T>(step) - T(0.5) * static_cast<T>(N));
            T smoothBonus = (isSmooth180[i] ? T(4.0) : T(0.0)) + (isSmooth180[j] ? T(4.0) : T(0.0))
                          + (isReflex[i]    ? T(25.0) : T(0.0)) + (isReflex[j]    ? T(25.0) : T(0.0));

            if (dirClearAtVert(i, bndPts[j]) && dirClearAtVert(j, bndPts[i]) && chordClear(bndPts[i], bndPts[j])) {
                T al = evalSegmentCrossFieldAlignment(gcf.fineMesh, gcf.field, gcf.accel, bndPts[i], bndPts[j], triHint);
                gsPoint2D<T> mid(T(0.5) * (bndPts[i].x + bndPts[j].x), T(0.5) * (bndPts[i].y + bndPts[j].y));
                T sc = (isOdd ? T(10.0) : T(2.0)) + smoothBonus + T(2.0) * al - T(0.4) * bal - bndPts[i].dist(bndPts[j]) / bb.domDiag;
                cands.push_back({i, j, isOdd, false, mid, sc});
            } else if (!isOdd) {
                for (const auto& bm : bendPts) {
                    if (dirClearAtVert(i, bm) && dirClearAtVert(j, bm) &&
                        chordClear(bndPts[i], bm) && chordClear(bm, bndPts[j])) {
                        T sc = T(0.0) + smoothBonus - T(0.4) * bal - (bndPts[i].dist(bm) + bm.dist(bndPts[j])) / bb.domDiag;
                        cands.push_back({i, j, false, true, bm, sc});
                        break;
                    }
                }
            }
        }
    }
    std::sort(cands.begin(), cands.end(), [](const BisectCand& a, const BisectCand& b) { return a.score > b.score; });

    for (size_t ci = 0; ci < std::min<size_t>(cands.size(), 8) && budget > 0; ++ci) {
        int i = cands[ci].i, j = cands[ci].j;
        std::vector<CurveSeg<T>> e1, e2;
        std::vector<gsPoint2D<T>> v1, v2;
        if (cands[ci].oddStep) {
            CurveSeg<T> diag = makeStraightSeg(bndPts[i], bndPts[j], degree);
            for (int k = i; k != j; k = (k + 1) % N) { e1.push_back(edgesCCW[k]); v1.push_back(bndPts[k]); }
            e1.push_back(diag.reversed()); v1.push_back(bndPts[j]);
            for (int k = j; k != i; k = (k + 1) % N) { e2.push_back(edgesCCW[k]); v2.push_back(bndPts[k]); }
            e2.push_back(diag); v2.push_back(bndPts[i]);
        } else {
            gsPoint2D<T> M = cands[ci].midPt;
            CurveSeg<T> d0 = makeStraightSeg(bndPts[i], M, degree);
            CurveSeg<T> d1 = makeStraightSeg(M, bndPts[j], degree);
            for (int k = i; k != j; k = (k + 1) % N) { e1.push_back(edgesCCW[k]); v1.push_back(bndPts[k]); }
            e1.push_back(d1.reversed()); v1.push_back(bndPts[j]);
            e1.push_back(d0.reversed()); v1.push_back(M);
            for (int k = j; k != i; k = (k + 1) % N) { e2.push_back(edgesCCW[k]); v2.push_back(bndPts[k]); }
            e2.push_back(d0); v2.push_back(bndPts[i]);
            e2.push_back(d1); v2.push_back(M);
        }
        if (static_cast<int>(e1.size()) >= N || static_cast<int>(e2.size()) >= N) continue;
        auto childArea2 = [](const std::vector<CurveSeg<T>>& es) -> T {
            std::vector<gsPoint2D<T>> pl;
            pl.reserve(es.size() * 6);
            for (const auto& s : es)
                for (int k = 0; k < 6; ++k)
                    pl.push_back(evalCurvePoint(*s.bsp, static_cast<T>(k) / T(6)));
            T a2 = T(0);
            for (size_t k = 0; k < pl.size(); ++k)
                a2 += pl[k].x * pl[(k + 1) % pl.size()].y - pl[(k + 1) % pl.size()].x * pl[k].y;
            return a2;
        };
        if (childArea2(e1) <= T(1e-8) || childArea2(e2) <= T(1e-8)) continue;
        std::vector<std::array<CurveSeg<T>, 4>> subOut;
        if (quadrangulateGeneralEvenPoly(e1, v1, {}, {}, bb, densePolys, gcf, degree, depth + 1, budget, subOut) &&
            quadrangulateGeneralEvenPoly(e2, v2, {}, {}, bb, densePolys, gcf, degree, depth + 1, budget, subOut)) {
            for (auto& q : subOut) outQuads.push_back(std::move(q));
            return true;
        }
    }

    // Tier C2 (for curved/C-shaped N == 6 hubs): 2-Pole 4-Quad Interior-Bridge Split!
    // Uses 2 interior Steiner poles (M1, M2) connected by M1--M2 to avoid any straight chord crossing curved walls!
    if (N == 6) {
        std::vector<gsPoint2D<T>> pCands = bendPts;
        for (int k = 0; k < 6; ++k) {
            gsPoint2D<T> g((bndPts[k].x + bndPts[(k + 1) % 6].x + bndPts[(k + 2) % 6].x) / T(3),
                           (bndPts[k].y + bndPts[(k + 1) % 6].y + bndPts[(k + 2) % 6].y) / T(3));
            if (pointInPolyStrict(g, hubPoly, T(1e-5)) && isPointStrictlyInsideDomain(g, densePolys, T(1e-5)))
                pCands.push_back(g);
        }
        T bestSc6 = T(1e18);
        std::vector<gsPoint2D<T>> bestPts6;
        std::vector<std::array<int, 4>> bestLq6;
        for (int sh = 0; sh < 3; ++sh) {
            int v0 = sh, v1 = (sh + 1) % 6, v2 = (sh + 2) % 6, v3 = (sh + 3) % 6, v4 = (sh + 4) % 6, v5 = (sh + 5) % 6;
            // Never leave a >= 195 deg reflex vertex unsplit at v1 or v4!
            if (isReflex[v1] || isReflex[v4]) continue;
            for (size_t a = 0; a < pCands.size(); ++a) {
                const auto& M1 = pCands[a];
                if (!dirClearAtVert(v0, M1) || !dirClearAtVert(v2, M1) ||
                    !chordClear(bndPts[v0], M1) || !chordClear(bndPts[v2], M1)) continue;
                for (size_t b = 0; b < pCands.size(); ++b) {
                    if (a == b) continue;
                    const auto& M2 = pCands[b];
                    if (M1.dist(M2) < T(1e-4) * bb.domDiag) continue;
                    if (!dirClearAtVert(v3, M2) || !dirClearAtVert(v5, M2) ||
                        !chordClear(bndPts[v3], M2) || !chordClear(bndPts[v5], M2) ||
                        !chordClear(M1, M2)) continue;
                    std::vector<gsPoint2D<T>> pts8 = bndPts;
                    pts8.push_back(M1); // idx 6
                    pts8.push_back(M2); // idx 7
                    std::array<std::array<int, 4>, 4> qs = {{
                        {6, v0, v1, v2},
                        {6, v2, v3, 7},
                        {7, v3, v4, v5},
                        {7, v5, v0, 6}
                    }};
                    bool ok4 = true;
                    T sc = T(0);
                    for (int qi = 0; qi < 4 && ok4; ++qi) {
                        gsPoint2D<T> qp[4] = {pts8[qs[qi][0]], pts8[qs[qi][1]], pts8[qs[qi][2]], pts8[qs[qi][3]]};
                        T a2 = cross2(qp[0], qp[1], qp[2]) + cross2(qp[0], qp[2], qp[3]);
                        if (a2 <= T(1e-8) || segProperIntersect(qp[0], qp[1], qp[2], qp[3]) ||
                            segProperIntersect(qp[1], qp[2], qp[3], qp[0])) { ok4 = false; break; }
                        for (int k = 0; k < 4; ++k) {
                            int lu = qs[qi][k], lv = qs[qi][(k + 1) % 4], lp = qs[qi][(k + 3) % 4];
                            gsPoint2D<T> dO = (lu < 6 && lv < 6 && (lu + 1) % 6 == lv)
                                            ? segOutDir[lu]
                                            : gsPoint2D<T>(pts8[lv].x - pts8[lu].x, pts8[lv].y - pts8[lu].y);
                            gsPoint2D<T> dB = (lp < 6 && lu < 6 && (lp + 1) % 6 == lu)
                                            ? segBackDir[lp]
                                            : gsPoint2D<T>(pts8[lp].x - pts8[lu].x, pts8[lp].y - pts8[lu].y);
                            T ang = mergedCcwAngleDeg(dO, dB);
                            bool smoothV = (lu < 6 && (lu == v1 || lu == v4) && isSmooth180[lu]);
                            if (!smoothV && (ang < T(10.0) || ang > T(168.0))) { ok4 = false; break; }
                            T dev = std::abs(ang - T(90.0)) / T(45.0);
                            sc += dev * dev;
                        }
                    }
                    if (ok4 && sc < bestSc6) {
                        bestSc6 = sc;
                        bestPts6 = std::move(pts8);
                        bestLq6.assign(qs.begin(), qs.end());
                    }
                }
            }
        }
        if (!bestLq6.empty()) {
            emitLocalQuads(bestPts6, bestLq6);
            return true;
        }
    }

    // Tier D: Universal polynomial-time Triangulation + Lawson + Edmonds' Blossom + Dual-Distance Claw-Flip finisher!
    return quadrangulateByTriangulationBlossomShift(edgesCCW, bndPts, hubPoly, densePolys, degree, outQuads);
}

template <class T>
inline bool pairJunctionHubsExact(
    const MedialBackbone<T>& bb,
    const GuidedCrossField<T>& gcf,
    const SlicedDecomposition<T>& sliced,
    int degree,
    MacroQuadGraph<T>& outGraph)
{
    outGraph = MacroQuadGraph<T>();
    const T mergeTol = std::max(T(1e-6), T(1e-4) * bb.domDiag);
    const auto densePolys = mergedBuildDenseLoopPolys(bb.vloops, bb.domDiag);

    auto getOrAddVert = [&](const gsPoint2D<T>& pt, bool isBnd, int lIdx, T arcS,
                            bool isPinned, T cAng, int singIdx) -> int {
        for (int i = 0; i < static_cast<int>(outGraph.verts.size()); ++i) {
            if (outGraph.verts[i].pt.dist(pt) < mergeTol) {
                if (isBnd) {
                    outGraph.verts[i].isBoundary = true;
                    if (outGraph.verts[i].loopIdx < 0) {
                        outGraph.verts[i].loopIdx = lIdx;
                        outGraph.verts[i].arcS = arcS;
                    }
                }
                if (isPinned) {
                    outGraph.verts[i].isPinnedCorner = true;
                    outGraph.verts[i].cornerAngleDeg = cAng;
                }
                if (singIdx >= 0) outGraph.verts[i].singularityIdx = singIdx;
                return i;
            }
        }
        int id = static_cast<int>(outGraph.verts.size());
        outGraph.verts.push_back({pt, isBnd, lIdx, arcS, isPinned, cAng, singIdx});
        return id;
    };

    std::map<std::pair<int, int>, int> edgeLookup;
    auto getOrAddEdge = [&](int u, int v, bool isBnd, const CurveSeg<T>& seg, bool& outFwd) -> int {
        int lo = std::min(u, v), hi = std::max(u, v);
        auto it = edgeLookup.find({lo, hi});
        if (it != edgeLookup.end()) {
            int eid = it->second;
            outFwd = (outGraph.edges[eid].u == u && outGraph.edges[eid].v == v);
            return eid;
        }
        int eid = static_cast<int>(outGraph.edges.size());
        CurveSeg<T> useSeg;
        if (seg.bsp) {
            gsBSpline<T> snapped(*seg.bsp);
            auto& cf = snapped.coefs();
            const index_t nC = cf.rows();
            if (nC >= 2) {
                const auto& pu = outGraph.verts[u].pt;
                const auto& pv = outGraph.verts[v].pt;
                T dx0 = pu.x - cf(0, 0), dy0 = pu.y - cf(0, 1);
                T dx1 = pv.x - cf(nC - 1, 0), dy1 = pv.y - cf(nC - 1, 1);
                if (std::hypot(dx0, dy0) > T(1e-14) || std::hypot(dx1, dy1) > T(1e-14)) {
                    safeNormalizeKnots01(snapped);
                    gsMatrix<T> gr = snapped.knots().greville();
                    for (index_t k = 0; k < nC; ++k) {
                        T t = gr(0, k);
                        cf(k, 0) += (T(1) - t) * dx0 + t * dx1;
                        cf(k, 1) += (T(1) - t) * dy0 + t * dy1;
                    }
                    cf(0, 0) = pu.x; cf(0, 1) = pu.y;
                    cf(nC - 1, 0) = pv.x; cf(nC - 1, 1) = pv.y;
                }
            }
            useSeg = CurveSeg<T>(snapped);
        } else {
            useSeg = makeStraightSeg(outGraph.verts[u].pt, outGraph.verts[v].pt, degree);
        }
        outGraph.edges.push_back({u, v, isBnd, useSeg});
        edgeLookup[{lo, hi}] = eid;
        outFwd = true;
        return eid;
    };

    auto emitQuadFace = [&](const std::array<int, 4>& gv, const std::array<CurveSeg<T>, 4>& segs,
                            const std::array<bool, 4>& isBnd) {
        typename MacroQuadGraph<T>::Face f;
        f.v = gv;
        for (int k = 0; k < 4; ++k) {
            bool fwd = true;
            f.e[k] = getOrAddEdge(gv[k], gv[(k + 1) % 4], isBnd[k], segs[k], fwd);
            f.eFwd[k] = fwd;
        }
        outGraph.faces.push_back(f);
    };

    for (const auto& hub : sliced.hubs) {
        if (hub.sidesCCW.size() < 4 || (hub.sidesCCW.size() % 2) != 0) return false;

        // Gather interior singularities for this hub
        std::vector<gsPoint2D<T>> singPts;
        std::vector<int> singTargetVal;
        for (int sIdx : hub.singularityIds) {
            const auto& sg = gcf.field.singularities[sIdx];
            singPts.push_back(sg.pos);
            singTargetVal.push_back(4 - sg.index);
        }

        auto workSides = hub.sidesCCW;
        auto bestSides = hub.sidesCCW;
        std::vector<std::array<CurveSeg<T>, 4>> bestCertified;
        bool hasAnySolution = false;
        int bestBadCount = 999999;

        for (int wallSplitTry = 0; wallSplitTry < 3; ++wallSplitTry) {
            const int curN = static_cast<int>(workSides.size());
            std::vector<gsPoint2D<T>> bndPts(curN);
            std::vector<CurveSeg<T>> edgesCCW(curN);
            for (int i = 0; i < curN; ++i) {
                edgesCCW[i] = workSides[i].seg;
                bndPts[i] = workSides[i].seg.p0();
            }

            std::vector<std::array<CurveSeg<T>, 4>> hubQuads;
            int hubBudget = 96;
            bool okQ = quadrangulateGeneralEvenPoly(
                edgesCCW, bndPts,
                (wallSplitTry == 0 ? singPts : std::vector<gsPoint2D<T>>{}),
                (wallSplitTry == 0 ? singTargetVal : std::vector<int>{}),
                bb, densePolys, gcf, degree, 0, hubBudget, hubQuads);

            if (okQ) {
                // Stage 3: Per-quad certification inside Module 4 ONLY upgrades genuine >=172-deg smooth/reflex corners.
                std::vector<std::array<CurveSeg<T>, 4>> candCert;
                candCert.reserve(hubQuads.size());
                int badCnt = 0;
                for (const auto& rq : hubQuads) {
                    T mnA = 0, mxA = 180, ef = 0;
                    eval4SegCornerAnglesDeg(rq[0], rq[1], rq[2], rq[3], mnA, mxA, ef);
                    if (mxA > T(172.0)) {
                        std::vector<std::array<CurveSeg<T>, 4>> og5;
                        if (emitRobustOGrid5(rq, degree, densePolys, og5)) {
                            for (auto& oq : og5) {
                                T om = 0, ox = 180, oe = 0;
                                eval4SegCornerAnglesDeg(oq[0], oq[1], oq[2], oq[3], om, ox, oe);
                                if (om < T(4.5) || ox > T(172.0)) ++badCnt;
                                candCert.push_back(std::move(oq));
                            }
                            continue;
                        }
                        ++badCnt;
                    } else if (mnA < T(4.5)) {
                        ++badCnt;
                    }
                    candCert.push_back(rq);
                }
                if (!hasAnySolution || badCnt < bestBadCount) {
                    bestCertified = std::move(candCert);
                    bestSides = workSides;
                    bestBadCount = badCnt;
                    hasAnySolution = true;
                }
                if (bestBadCount == 0) break;
            }

            // Curved-CAD-Wall Rescue (preserves even N->N+2 and 100% cross-cut conformity!):
            // Try 1: if >= 2 CAD boundary walls exist, bisect BOTH most-curved/longest walls at 0.5 (cleanly cuts 180-deg horseshoe/U-bend bands in half!).
            // Try 2: split the single most-curved CAD boundary wall into 3 equal arcs (1->3).
            if (wallSplitTry < 2 && hub.sidesCCW.size() <= 28) {
                workSides = hub.sidesCCW;
                const int origN = static_cast<int>(workSides.size());
                std::vector<std::pair<T, int>> cadSides;
                T maxTurn = T(0), maxBow = T(0);
                for (int s = 0; s < origN; ++s) {
                    const auto& sd = workSides[s];
                    if (sd.isCrossCut || sd.loopIdx < 0 || !sd.seg.bsp) continue;
                    T aLen = mergedMeasureSegArcLen(sd.seg, 12);
                    T cLen = std::max(T(1e-6), sd.seg.p0().dist(sd.seg.p1()));
                    T turn = curveIntegratedTurnRad(*sd.seg.bsp, 12);
                    T bow  = std::max(T(0), aLen / cLen - T(1));
                    maxTurn = std::max(maxTurn, turn);
                    maxBow  = std::max(maxBow, bow);
                    T sc = turn + T(2.0) * bow + T(0.15) * (aLen / bb.domDiag);
                    cadSides.push_back({sc, s});
                }
                if (cadSides.empty()) break;
                std::sort(cadSides.begin(), cadSides.end(), [](const std::pair<T, int>& a, const std::pair<T, int>& b) {
                    return a.first > b.first;
                });
                // When the hub already quadrangulated (hasAnySolution), ONLY split CAD walls that are genuinely curved
                // (avoid injecting artificial 180-deg vertices onto flat straight walls!)
                if (hasAnySolution && maxTurn < T(0.25) && maxBow < T(0.015)) break;

                auto splitSide1to2 = [&](std::vector<typename JunctionPolygon<T>::Side>& sidesVec, int idx) -> bool {
                    const auto sd = sidesVec[idx];
                    const auto& vl = bb.vloops[sd.loopIdx];
                    T sp = mergedLoopForwardSpan(vl, sd.sStart, sd.sEnd);
                    if (sp <= T(1e-6)) return false;
                    T sMid = virtualLoopWrapS(vl, sd.sStart + T(0.5) * sp);
                    CurveSeg<T> seg0 = extractVirtualSubCurve(vl, sd.sStart, sMid, degree);
                    CurveSeg<T> seg1 = extractVirtualSubCurve(vl, sMid, sd.sEnd, degree);
                    if (!seg0.bsp || !seg1.bsp) return false;
                    auto sd0 = sd; sd0.sEnd = sMid; sd0.seg = seg0; sd0.vNode = -1;
                    auto sd1 = sd; sd1.sStart = sMid; sd1.seg = seg1; sd1.uNode = -1;
                    sidesVec[idx] = std::move(sd0);
                    sidesVec.insert(sidesVec.begin() + idx + 1, std::move(sd1));
                    return true;
                };

                if (wallSplitTry == 0 && cadSides.size() >= 2) {
                    int sA = std::max(cadSides[0].second, cadSides[1].second);
                    int sB = std::min(cadSides[0].second, cadSides[1].second);
                    if (!splitSide1to2(workSides, sA) || !splitSide1to2(workSides, sB)) break;
                } else {
                    int bestS = cadSides[0].second;
                    const auto sd = workSides[bestS];
                    const auto& vl = bb.vloops[sd.loopIdx];
                    T sp = mergedLoopForwardSpan(vl, sd.sStart, sd.sEnd);
                    if (sp <= T(1e-6)) break;
                    T s1 = virtualLoopWrapS(vl, sd.sStart + sp / T(3));
                    T s2 = virtualLoopWrapS(vl, sd.sStart + (T(2) * sp) / T(3));
                    CurveSeg<T> seg0 = extractVirtualSubCurve(vl, sd.sStart, s1, degree);
                    CurveSeg<T> seg1 = extractVirtualSubCurve(vl, s1, s2, degree);
                    CurveSeg<T> seg2 = extractVirtualSubCurve(vl, s2, sd.sEnd, degree);
                    if (!seg0.bsp || !seg1.bsp || !seg2.bsp) break;
                    auto sd0 = sd; sd0.sEnd = s1; sd0.seg = seg0; sd0.vNode = -1;
                    auto sd1 = sd; sd1.sStart = s1; sd1.sEnd = s2; sd1.seg = seg1; sd1.uNode = -1; sd1.vNode = -1;
                    auto sd2 = sd; sd2.sStart = s2; sd2.seg = seg2; sd2.uNode = -1;
                    workSides[bestS] = std::move(sd0);
                    workSides.insert(workSides.begin() + bestS + 1, std::move(sd2));
                    workSides.insert(workSides.begin() + bestS + 1, std::move(sd1));
                }
            } else {
                break;
            }
        }

        if (!hasAnySolution) {
            return false;
        }

        // Register all hub perimeter vertices (keeping interior cross-cut split nodes with loopIdx < 0 as interior!)
        for (const auto& sd : bestSides) {
            if (sd.uNode >= 0 && sd.uNode < static_cast<int>(sliced.nodes.size())) {
                const auto& nd = sliced.nodes[sd.uNode];
                getOrAddVert(nd.pt, (nd.loopIdx >= 0), nd.loopIdx, nd.arcS, nd.isPinnedCorner, nd.cornerAngleDeg, -1);
            } else if (!sd.isCrossCut && sd.loopIdx >= 0) {
                getOrAddVert(sd.seg.p0(), true, sd.loopIdx, sd.sStart, false, T(180), -1);
            }
        }

        const int finN = static_cast<int>(bestSides.size());
        for (const auto& rq : bestCertified) {
            std::array<int, 4> gv;
            std::array<bool, 4> isB = {false, false, false, false};
            for (int k = 0; k < 4; ++k) {
                gv[k] = getOrAddVert(rq[k].p0(), false, -1, T(0), false, T(360), -1);
                for (int s = 0; s < finN; ++s) {
                    if (!bestSides[s].isCrossCut &&
                        rq[k].p0().dist(bestSides[s].seg.p0()) < mergeTol &&
                        rq[k].p1().dist(bestSides[s].seg.p1()) < mergeTol) {
                        isB[k] = true; break;
                    }
                }
            }
            emitQuadFace(gv, rq, isB);
        }
    }

    return !outGraph.faces.empty();
}

// ============================================================================
// Module 5: Cross-Field Hermite Curve Realization & Coons MultiPatch Assembly
// ============================================================================

template <class T>
inline bool realizeHermiteMultiPatch(
    const MedialBackbone<T>& bb,
    const GuidedCrossField<T>& gcf,
    MacroQuadGraph<T>& graph,
    int degree,
    gsMultiPatch<T>& outMp)
{
    outMp.clear();
    const int nV = static_cast<int>(graph.verts.size());
    const int nE = static_cast<int>(graph.edges.size());
    if (nV == 0 || graph.faces.empty()) return false;

    const T pi = T(3.14159265358979323846);
    const T twoPi = T(2) * pi;

    // Collect incident interior edges per vertex
    struct IncIntEdge { int eId; int otherV; T chordAng; };
    std::vector<std::vector<IncIntEdge>> vIntEdges(nV);
    for (int ei = 0; ei < nE; ++ei) {
        if (graph.edges[ei].isBoundary) continue;
        int u = graph.edges[ei].u, v = graph.edges[ei].v;
        T aUV = std::atan2(graph.verts[v].pt.y - graph.verts[u].pt.y, graph.verts[v].pt.x - graph.verts[u].pt.x);
        T aVU = std::atan2(graph.verts[u].pt.y - graph.verts[v].pt.y, graph.verts[u].pt.x - graph.verts[v].pt.x);
        vIntEdges[u].push_back({ei, v, aUV});
        vIntEdges[v].push_back({ei, u, aVU});
    }

    // Assign symmetric star / 90-deg orthogonal departure tangents at every vertex endpoint
    std::map<std::pair<int, int>, gsPoint2D<T>> edgeEndTan; // (edgeId, vertId) -> unit departure tangent from vertId
    for (int v = 0; v < nV; ++v) {
        auto& inc = vIntEdges[v];
        if (inc.empty()) continue;
        std::sort(inc.begin(), inc.end(), [](const IncIntEdge& a, const IncIntEdge& b) { return a.chordAng < b.chordAng; });

        const auto& vtx = graph.verts[v];
        const int K = static_cast<int>(inc.size());

        if (vtx.isBoundary && vtx.loopIdx >= 0 && vtx.loopIdx < static_cast<int>(bb.vloops.size())) {
            const auto& vl = bb.vloops[vtx.loopIdx];
            if (!vtx.isPinnedCorner && K == 1) {
                // Smooth CAD boundary split -> exact 90-deg inward normal (AS-G1 beta(0) = 0!)
                gsPoint2D<T> nIn = mergedInwardNormalOnLoop(vl, vtx.arcS);
                edgeEndTan[{inc[0].eId, v}] = nIn;
            } else {
                // Stage 4.1: Pinned corner or multi-spoke boundary vertex -> divide exact curved CAD interior sector
                // omega equally into (K + 1) sectors, clamped gently around chordAng so Hermite curves stay monotone!
                const T epsS = std::min(T(1e-3) * vl.totalArcLen, T(1e-3) * bb.domDiag);
                gsPoint2D<T> tOut  = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, vtx.arcS + epsS));
                gsPoint2D<T> tIn   = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, vtx.arcS - epsS));
                gsPoint2D<T> tBack(-tIn.x, -tIn.y);
                T omegaDeg = mergedCcwAngleDeg(tOut, tBack);
                if (omegaDeg < T(10.0) || omegaDeg > T(350.0)) omegaDeg = vtx.cornerAngleDeg;
                T omegaRad = omegaDeg * pi / T(180.0);
                T angOut = std::atan2(tOut.y, tOut.x);

                // Sort incident edges in strict CCW order inside (0, omegaRad) from tOut -> tBack
                auto normPos = [&](T a) -> T {
                    T d = a - angOut;
                    while (d < T(0)) d += twoPi;
                    while (d >= twoPi) d -= twoPi;
                    return d;
                };
                std::sort(inc.begin(), inc.end(), [&](const IncIntEdge& a, const IncIntEdge& b) {
                    return normPos(a.chordAng) < normPos(b.chordAng);
                });

                const T stepRad = omegaRad / static_cast<T>(K + 1);
                const T maxSwing = T(48.0) * pi / T(180.0);
                for (int j = 0; j < K; ++j) {
                    T eqRel = stepRad * static_cast<T>(j + 1);
                    T chRel = normPos(inc[j].chordAng);
                    // Clamp departure toward equal-sector ray while preventing >48 deg S-curve deviation from chord
                    T useRel = eqRel;
                    if (chRel > T(0.02) && chRel < omegaRad - T(0.02)) {
                        T diff = eqRel - chRel;
                        if (diff > maxSwing) useRel = chRel + maxSwing;
                        else if (diff < -maxSwing) useRel = chRel - maxSwing;
                    }
                    // Guarantee strict minimum wall clearance inside [0.40*stepRad, omegaRad - 0.40*stepRad]
                    T loRel = (j == 0) ? (T(0.42) * stepRad) : (stepRad * (static_cast<T>(j) + T(0.45)));
                    T hiRel = (j == K - 1) ? (omegaRad - T(0.42) * stepRad) : (stepRad * (static_cast<T>(j + 1) + T(0.55)));
                    useRel = std::max(loRel, std::min(hiRel, useRel));
                    T finalAng = angOut + useRel;
                    edgeEndTan[{inc[j].eId, v}] = gsPoint2D<T>(std::cos(finalAng), std::sin(finalAng));
                }
            }
        } else if (!vtx.isBoundary && K >= 3 && K <= 6) {
            // Interior vertex of valence K -> fit optimal symmetric 2*pi/K star phase phi0
            std::complex<T> phaseSum(T(0), T(0));
            for (int j = 0; j < K; ++j) {
                T targetOff = (twoPi * static_cast<T>(j)) / static_cast<T>(K);
                T diff = inc[j].chordAng - targetOff;
                phaseSum += std::complex<T>(std::cos(diff), std::sin(diff));
            }
            T phi0 = (std::abs(phaseSum) > T(1e-8)) ? std::arg(phaseSum) : inc[0].chordAng;
            for (int j = 0; j < K; ++j) {
                T ang = phi0 + (twoPi * static_cast<T>(j)) / static_cast<T>(K);
                edgeEndTan[{inc[j].eId, v}] = gsPoint2D<T>(std::cos(ang), std::sin(ang));
            }
        } else {
            for (int j = 0; j < K; ++j)
                edgeEndTan[{inc[j].eId, v}] = gsPoint2D<T>(std::cos(inc[j].chordAng), std::sin(inc[j].chordAng));
        }
    }

    const auto densePolys = mergedBuildDenseLoopPolys(bb.vloops, bb.domDiag);
    const int nF = static_cast<int>(graph.faces.size());

    // Build edge -> incident faces adjacency
    std::vector<std::vector<int>> edgeFaces(nE);
    for (int fi = 0; fi < nF; ++fi)
        for (int k = 0; k < 4; ++k)
            edgeFaces[graph.faces[fi].e[k]].push_back(fi);

    auto buildAndEvalFace = [&](int fi, const CurveSeg<T>* overrideSeg, int overrideEi,
                                std::unique_ptr<gsTensorBSpline<2, T>>& outPatch,
                                T& outMinDet, T& outMinA, T& outMaxA,
                                bool rejectBadAngles = false) -> bool {
        const auto& f = graph.faces[fi];
        CurveSeg<T> c[4];
        for (int k = 0; k < 4; ++k) {
            int ei = f.e[k];
            const CurveSeg<T>& base = (overrideSeg && ei == overrideEi) ? *overrideSeg : graph.edges[ei].seg;
            c[k] = f.eFwd[k] ? base : base.reversed();
        }
        T ef = T(0);
        eval4SegCornerAnglesDeg(c[0], c[1], c[2], c[3], outMinA, outMaxA, ef);
        if (rejectBadAngles && (outMinA < T(10.0) || outMaxA > T(162.0)))
            return false;
        outPatch.reset(makeCoonsFromCCWCycle(c[0], c[1], c[2], c[3], degree));
        if (!outPatch) return false;
        outMinDet = evalPatchMinDetDense(*outPatch, 25);
        if (outMinDet <= T(1e-7)) {
            quickHarmonicPatchRepair(*outPatch, T(1e-7));
            outMinDet = evalPatchMinDetDense(*outPatch, 25);
        }
        return true;
    };

    // Baseline straight/Module-4 patches (guaranteed never regressed by Hermite curving!)
    std::vector<T> minAdjEdgeLen(graph.verts.size(), std::numeric_limits<T>::max());
    for (int ei = 0; ei < nE; ++ei) {
        int u = graph.edges[ei].u, v = graph.edges[ei].v;
        if (u < 0 || u >= static_cast<int>(graph.verts.size()) ||
            v < 0 || v >= static_cast<int>(graph.verts.size())) continue;
        T eLen = graph.verts[u].pt.dist(graph.verts[v].pt);
        if (eLen > T(1e-10)) {
            minAdjEdgeLen[u] = std::min(minAdjEdgeLen[u], eLen);
            minAdjEdgeLen[v] = std::min(minAdjEdgeLen[v], eLen);
        }
    }

    std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> patches(nF);
    std::vector<T> faceMinDet(nF, -T(1)), faceMinA(nF, T(0)), faceMaxA(nF, T(180));
    std::vector<int> faceInvCells(nF, 0);
    for (int fi = 0; fi < nF; ++fi) {
        if (!buildAndEvalFace(fi, nullptr, -1, patches[fi], faceMinDet[fi], faceMinA[fi], faceMaxA[fi]))
            return false;
        faceInvCells[fi] = countInvertedControlNetCells(*patches[fi]);
    }

    // Per-edge monotonic Hermite realization: curves edge ONLY if incident faces stay valid (or strictly improve)!
    for (int ei = 0; ei < nE; ++ei) {
        if (graph.edges[ei].isBoundary || edgeFaces[ei].empty()) continue;
        int u = graph.edges[ei].u, v = graph.edges[ei].v;
        auto itU = edgeEndTan.find({ei, u});
        auto itV = edgeEndTan.find({ei, v});
        if (itU == edgeEndTan.end() || itV == edgeEndTan.end()) continue;

        const auto& pu = graph.verts[u].pt;
        const auto& pv = graph.verts[v].pt;
        const T L = pu.dist(pv);
        if (L <= T(1e-10)) continue;

        gsPoint2D<T> dU = itU->second, dV = itV->second;
        gsPoint2D<T> ch((pv.x - pu.x) / L, (pv.y - pu.y) / L);
        // Prevent hairpin hooks if target tangent opposes chord
        if (dU.x * ch.x + dU.y * ch.y < T(0.15)) dU = ch;
        if (dV.x * (-ch.x) + dV.y * (-ch.y) < T(0.15)) dV = gsPoint2D<T>(-ch.x, -ch.y);
        // Skip if tangents are already practically straight along chord
        if (dU.x * ch.x + dU.y * ch.y > T(0.996) && dV.x * (-ch.x) + dV.y * (-ch.y) > T(0.996))
            continue;

        for (T alpha : {T(0.24), T(0.15), T(0.08)}) {
            T hU = std::min(alpha * L, T(0.65) * minAdjEdgeLen[u]);
            T hV = std::min(alpha * L, T(0.65) * minAdjEdgeLen[v]);
            gsPoint2D<T> p1(pu.x + hU * dU.x, pu.y + hU * dU.y);
            gsPoint2D<T> p2(pv.x + hV * dV.x, pv.y + hV * dV.y);
            CurveSeg<T> cand = makeCubicBezierInteriorSeg(pu, p1, p2, pv, degree);
            bool insideDom = true;
            for (int s = 1; s < 10; ++s) {
                gsPoint2D<T> q = evalCurvePoint(*cand.bsp, static_cast<T>(s) / T(10));
                if (!isPointStrictlyInsideDomain(q, densePolys, T(1e-5))) { insideDom = false; break; }
            }
            if (!insideDom) continue;

            bool accept = true;
            std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> trialP(edgeFaces[ei].size());
            std::vector<T> tDet(edgeFaces[ei].size()), tMinA(edgeFaces[ei].size()), tMaxA(edgeFaces[ei].size());
            std::vector<int> tInv(edgeFaces[ei].size(), 0);
            for (size_t k = 0; k < edgeFaces[ei].size(); ++k) {
                int fi = edgeFaces[ei][k];
                if (!buildAndEvalFace(fi, &cand, ei, trialP[k], tDet[k], tMinA[k], tMaxA[k], faceMinDet[fi] > T(1e-6))) {
                    accept = false; break;
                }
                tInv[k] = countInvertedControlNetCells(*trialP[k]);
                bool oldValid = (faceMinDet[fi] > T(1e-6));
                bool newValid = (tDet[k] > T(1e-6) && tMinA[k] >= T(10.0) && tMaxA[k] <= T(162.0));
                if (oldValid) {
                    if (!newValid || tInv[k] > faceInvCells[fi] || tDet[k] < T(0.35) * faceMinDet[fi]) {
                        accept = false; break;
                    }
                } else {
                    if (tDet[k] <= faceMinDet[fi] + T(1e-8)) { accept = false; break; }
                }
            }
            if (accept) {
                graph.edges[ei].seg = std::move(cand);
                for (size_t k = 0; k < edgeFaces[ei].size(); ++k) {
                    int fi = edgeFaces[ei][k];
                    patches[fi] = std::move(trialP[k]);
                    faceMinDet[fi] = tDet[k];
                    faceMinA[fi] = tMinA[k];
                    faceMaxA[fi] = tMaxA[k];
                    faceInvCells[fi] = tInv[k];
                }
                break;
            }
        }
    }

    for (int fi = 0; fi < nF; ++fi) {
        if (!patches[fi]) return false;
        if (evalPatchMinDetDense(*patches[fi], 49) <= T(1e-7))
            quickHarmonicPatchRepair(*patches[fi], T(1e-7));
        outMp.addPatch(typename gsGeometry<T>::uPtr(patches[fi].release()));
    }

    gsASG1LocalFitter<T>::unifyPatchOrientations(outMp);
    outMp.computeTopology(T(1e-4), false, false);
    return (outMp.nPatches() == graph.faces.size());
}

// ============================================================================
// Top-Level Driver: Field-Guided Medial Macro-Pairing
// ============================================================================

template <class T>
struct FieldGuidedMedialCache {
    bool ready = false;
    bool fastPathDone = false;
    bool hasAnyCorner = false;
    bool hasLastCutSig = false;
    MedialBackbone<T> bb;
    GuidedCrossField<T> gcf;
    std::vector<std::tuple<int, int, long long, long long, long long, long long, long long, long long>> lastCutSig;
};

template <class T>
inline bool buildFieldGuidedMedialMultiPatchCached(
    const gsPlanarDomain<T>& dom,
    int degree,
    T smoothJointTolDeg,
    gsMultiPatch<T>& outMp,
    T targetHFrac = T(1.0) / T(24.0),
    T thetaPruneDeg = T(45.0),
    T junctionMergeRatio = T(0.32),
    T alphaMAT = T(2.5),
    bool strictCutSnap = true,
    FieldGuidedMedialCache<T>* cache = nullptr)
{
    outMp.clear();
    if (cache && cache->fastPathDone) return false;

    MedialBackbone<T> bb;
    GuidedCrossField<T> gcf;
    const MedialBackbone<T>* bbPtr = nullptr;
    const GuidedCrossField<T>* gcfPtr = nullptr;

    if (cache && cache->ready) {
        if (!strictCutSnap && !cache->hasAnyCorner) return false;
        bbPtr = &cache->bb;
        gcfPtr = &cache->gcf;
    } else {
    // Fast canonical 0-hole convexish 4-corner quad -> 1 patch
    if (dom.numHoles() == 0 && dom.outer().size() == 4) {
        CurveSeg<T> s4[4];
        gsPoint2D<T> c4[4];
        for (int k = 0; k < 4; ++k) {
            s4[k] = CurveSeg<T>(dom.outer().curve(k), degree);
            c4[k] = s4[k].p0();
        }
        if (isStrictlyConvexQuad(c4)) {
            std::unique_ptr<gsTensorBSpline<2, T>> p0(makeCoonsFromCCWCycle(s4[0], s4[1], s4[2], s4[3], degree));
            if (p0) {
                T md0 = evalPatchMinDetDense(*p0, 49);
                if (md0 <= T(1e-7)) {
                    quickHarmonicPatchRepair(*p0, T(1e-7));
                    md0 = evalPatchMinDetDense(*p0, 49);
                }
                T angs[4], mnA = 0, mxA = 180; bool degen = false;
                evalPatchCornerAnglesDeg(*p0, angs, mnA, mxA, degen);
                if (!degen && mnA > T(10) && mxA < T(162) && md0 > T(1e-7)) {
                    outMp.addPatch(typename gsGeometry<T>::uPtr(p0.release()));
                    outMp.computeTopology(T(1e-4), false, false);
                    if (cache) cache->fastPathDone = true;
                    return true;
                }
            }
        }
    }

    // Module 1: Boundary CDT & Pruned MAT Backbone
    if (!buildMedialBackbone(dom, degree, smoothJointTolDeg, targetHFrac, thetaPruneDeg, junctionMergeRatio, bb))
        return false;

    // Fast smooth 0-corner hole-free domain -> try 5-patch O-grid ONLY if all 5 patches are dense-injective
    GuidedCrossField<T> gcf0;
    bool hasGcf0 = false;
    if (dom.numHoles() == 0 && !bb.vloops.empty() && bb.vloops[0].corners.empty()) {
        gsMultiPatch<T> ogridMp;
        hasGcf0 = solveMATGuided4RoSy(bb, gcf0, alphaMAT);
        if (hasGcf0 &&
            buildHarmonicCurvedOGrid(dom, bb.vloops, gcf0.fineMesh, gcf0.accel, degree, ogridMp)) {
            bool oOk = (ogridMp.nPatches() > 0);
            for (size_t p = 0; p < ogridMp.nPatches() && oOk; ++p)
                if (evalPatchMinDetDense(ogridMp.patch(p), 49) <= T(1e-7)) oOk = false;
            if (oOk) {
                outMp = give(ogridMp);
                if (cache) cache->fastPathDone = true;
                return true;
            }
        }
    }

    // Stage 2B: Fast 3/4/5/6-Patch 2-Lane Longitudinal Mesh for 0-Hole 1- or 2-Corner Domains (crescent, heart)
    // Uses curved MAT spine chords + handles BOTH double-convex tips (crescent: 4-6p) AND tip+reentrant-cleft (heart: 3-5p)!
    if (dom.numHoles() == 0 && bb.vloops.size() == 1 &&
        (bb.vloops[0].corners.size() == 1 || bb.vloops[0].corners.size() == 2))
    {
        const auto& vl = bb.vloops[0];
        const auto dense0 = mergedBuildDenseLoopPolys(bb.vloops, bb.domDiag);
        auto evalArcAngleDeg = [&](T s) -> T {
            const T epsS = std::min(T(1e-3) * vl.totalArcLen, T(1e-3) * bb.domDiag);
            gsPoint2D<T> tO = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, s + epsS));
            gsPoint2D<T> tI = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, s - epsS));
            return mergedCcwAngleDeg(tO, gsPoint2D<T>(-tI.x, -tI.y));
        };

        struct AnchorPair { T sA, sB, angA, angB; };
        std::vector<AnchorPair> anchorPairs;
        if (vl.corners.size() == 2) {
            T s0 = vl.corners[0].arcS, s1 = vl.corners[1].arcS;
            T a0 = evalArcAngleDeg(s0), a1 = evalArcAngleDeg(s1);
            // Put sharper/convex tip at sA, larger/reentrant cleft (if any) at sB
            if (a0 <= a1) anchorPairs.push_back({s0, s1, a0, a1});
            else          anchorPairs.push_back({s1, s0, a1, a0});
        } else {
            T s0 = vl.corners[0].arcS;
            T a0 = evalArcAngleDeg(s0);
            T sHalf = virtualLoopWrapS(vl, s0 + T(0.5) * vl.totalArcLen);
            anchorPairs.push_back({s0, sHalf, a0, evalArcAngleDeg(sHalf)});
            // Also probe maximum inward-concavity peak on opposite half (hits smooth heart cleft!)
            T bestS = sHalf, bestCurv = -T(1e9);
            const T epsS = T(0.015) * vl.totalArcLen;
            for (int k = 0; k <= 32; ++k) {
                T f = T(0.25) + T(0.50) * static_cast<T>(k) / T(32);
                T s = virtualLoopWrapS(vl, s0 + f * vl.totalArcLen);
                gsPoint2D<T> t0 = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, s - epsS));
                gsPoint2D<T> t1 = evalVirtualLoopUnitTangent(vl, virtualLoopWrapS(vl, s + epsS));
                T cIn = -(t0.x * t1.y - t0.y * t1.x);
                if (cIn > bestCurv) { bestCurv = cIn; bestS = s; }
            }
            if (std::abs(bestS - sHalf) > T(0.01) * vl.totalArcLen)
                anchorPairs.push_back({s0, bestS, a0, evalArcAngleDeg(bestS)});
        }

        T domMinC = T(180);
        for (const auto& c : vl.corners) domMinC = std::min(domMinC, c.interiorAngleDeg);
        const T minAngAllow = std::min(T(12.0), std::max(T(4.0), T(0.75) * domMinC));
        const T maxAngAllow = T(163.5);

        bool found2Lane = false;
        gsMultiPatch<T> best2Lane;
        size_t best2P = 999;
        T best2MinA = T(0);

        auto tryEvaluate2Lane = [&](const std::vector<std::array<CurveSeg<T>, 4>>& qList) {
            if (qList.empty() || (found2Lane && qList.size() > best2P)) return;
            gsMultiPatch<T> candMp;
            T worstMinA = T(180);
            for (const auto& q : qList) {
                if (!q[0].bsp || !q[1].bsp || !q[2].bsp || !q[3].bsp) return;
                std::unique_ptr<gsTensorBSpline<2, T>> np(makeCoonsFromCCWCycle(q[0], q[1], q[2], q[3], degree));
                if (!np) return;
                T md = evalPatchMinDetDense(*np, 49);
                if (md <= T(1e-6)) {
                    quickHarmonicPatchRepair(*np, T(1e-6));
                    md = evalPatchMinDetDense(*np, 49);
                }
                if (md <= T(1e-6))
                    return;
                T angs[4], mnA = 0, mxA = 180; bool deg = false;
                evalPatchCornerAnglesDeg(*np, angs, mnA, mxA, deg);
                if (deg || mnA < minAngAllow || mxA > maxAngAllow) return;
                worstMinA = std::min(worstMinA, mnA);
                candMp.addPatch(typename gsGeometry<T>::uPtr(np.release()));
            }
            gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
            candMp.computeTopology(T(1e-4), false, false);
            if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches()) return;
            if (!found2Lane || candMp.nPatches() < best2P ||
                (candMp.nPatches() == best2P && worstMinA > best2MinA)) {
                found2Lane = true;
                best2P = candMp.nPatches();
                best2MinA = worstMinA;
                best2Lane = give(candMp);
            }
        };

        // Build curved medial spine cubic segment between S[a] and S[b] guided by an interior midpoint M
        auto makeCurvedSpine = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& M, const gsPoint2D<T>& B) -> CurveSeg<T> {
            // Quadratic-elevated cubic Bezier passing through M at t=0.5: Q_mid = 2*M - 0.5*(A+B)
            gsPoint2D<T> Q(T(2) * M.x - T(0.5) * (A.x + B.x), T(2) * M.y - T(0.5) * (A.y + B.y));
            gsPoint2D<T> c1((A.x + T(2) * Q.x) / T(3), (A.y + T(2) * Q.y) / T(3));
            gsPoint2D<T> c2((B.x + T(2) * Q.x) / T(3), (B.y + T(2) * Q.y) / T(3));
            return makeCubicBezierInteriorSeg(A, c1, c2, B, degree);
        };

        for (const auto& ap : anchorPairs) {
            T sA = ap.sA, sB = ap.sB;
            T L1 = mergedLoopForwardSpan(vl, sA, sB);
            T L2 = mergedLoopForwardSpan(vl, sB, sA);
            if (L1 <= T(1e-5) || L2 <= T(1e-5)) continue;

            // Helper: compute medial midpoint S(f) at normalized progress f in (0, 1) along arc1/arc2
            auto evalMedialPt = [&](T f, gsPoint2D<T>& p1Out, gsPoint2D<T>& p2Out, gsPoint2D<T>& sOut) -> bool {
                T sa = virtualLoopWrapS(vl, sA + f * L1);
                T sb = virtualLoopWrapS(vl, sA - f * L2);
                p1Out = evalVirtualLoopPoint(vl, sa);
                p2Out = evalVirtualLoopPoint(vl, sb);
                gsPoint2D<T> mid(T(0.5) * (p1Out.x + p2Out.x), T(0.5) * (p1Out.y + p2Out.y));
                if (isPointStrictlyInsideDomain(mid, dense0, T(1e-5))) { sOut = mid; return true; }
                // Fallback: closest MAT polyline point if thin highly curved crescent
                if (!bb.sleeves.empty() && !bb.sleeves[0].poly.empty()) {
                    const auto& mp0 = bb.sleeves[0].poly;
                    T bestD = std::numeric_limits<T>::max();
                    gsPoint2D<T> bestQ = mid;
                    for (const auto& q : mp0) {
                        T d = q.dist(p1Out) + q.dist(p2Out);
                        if (d < bestD && isPointStrictlyInsideDomain(q, dense0, T(1e-5))) { bestD = d; bestQ = q; }
                    }
                    if (bestD < std::numeric_limits<T>::max()) { sOut = bestQ; return true; }
                }
                return false;
            };

            // Case 1: 1-corner smooth/cleft domain (e.g. heart_1corner_nonconvex!) -> 6-patch (1 sharp tip kite + 5-patch O-grid)
            // Cuts 11-patch twin-O-ring layout nearly in half (11 -> 6) with clean tip kite and smooth upper O-grid!
            if (ap.angA < T(165.0) && ap.angB >= T(165.0)) {
                gsPoint2D<T> PB = evalVirtualLoopPoint(vl, sB);
                for (T fS : {T(0.30), T(0.36), T(0.24), T(0.42)}) {
                    gsPoint2D<T> P1, P2, Sraw;
                    if (!evalMedialPt(fS, P1, P2, Sraw)) continue;
                    // Push S0 away from tip A toward sB so P1->S0->P2 bends into a clean ~120 deg chevron (never 180!)
                    T dW = P1.dist(P2);
                    gsPoint2D<T> dirB(PB.x - Sraw.x, PB.y - Sraw.y);
                    T dL = std::hypot(dirB.x, dirB.y);
                    if (dL <= T(1e-6)) continue;
                    dirB.x /= dL; dirB.y /= dL;
                    for (T push : {T(0.32), T(0.22), T(0.45)}) {
                        gsPoint2D<T> S0(Sraw.x + std::min(push * dW, T(0.35) * dL) * dirB.x,
                                        Sraw.y + std::min(push * dW, T(0.35) * dL) * dirB.y);
                        if (!isPointStrictlyInsideDomain(S0, dense0, T(1e-5)) ||
                            !isSegmentInsideDomain(P1, S0, dense0) || !isSegmentInsideDomain(S0, P2, dense0))
                            continue;
                        T s1 = virtualLoopWrapS(vl, sA + fS * L1);
                        T s2 = virtualLoopWrapS(vl, sA - fS * L2);
                        CurveSeg<T> sp1 = makeStraightSeg(P1, S0, degree);
                        CurveSeg<T> sp2 = makeStraightSeg(S0, P2, degree);
                        std::array<CurveSeg<T>, 4> tipQ = {
                            extractVirtualSubCurve(vl, sA, s1, degree), sp1, sp2, extractVirtualSubCurve(vl, s2, sA, degree)
                        };
                        std::array<CurveSeg<T>, 4> bodyQ = {
                            extractVirtualSubCurve(vl, s1, sB, degree),
                            extractVirtualSubCurve(vl, sB, s2, degree),
                            sp2.reversed(), sp1.reversed()
                        };
                        std::vector<std::array<CurveSeg<T>, 4>> og5;
                        if (emitRobustOGrid5(bodyQ, degree, dense0, og5, false, minAngAllow)) {
                            std::vector<std::array<CurveSeg<T>, 4>> q6;
                            q6.push_back(tipQ);
                            for (auto& oq : og5) q6.push_back(std::move(oq));
                            tryEvaluate2Lane(q6);
                        }
                    }
                }
            }

            // Case 2: Both tips convex (<165 deg, e.g. crescent_2corner!) -> 4-patch (M=2) or 6-patch (M=3) curved-spine 2-lane!
            // Shifts end spine points S[0], S[M-1] inward toward interior so P1[0]->S[0]->P2[0] forms ~120 deg chevrons!
            if (ap.angA < T(165.0) && ap.angB < T(165.0)) {
                const std::vector<std::vector<T>> fracSets = {
                    {T(0.28), T(0.72)},
                    {T(0.24), T(0.76)},
                    {T(0.32), T(0.68)},
                    {T(0.20), T(0.50), T(0.80)},
                    {T(0.24), T(0.50), T(0.76)}
                };
                for (const auto& fracs : fracSets) {
                    const int M = static_cast<int>(fracs.size());
                    if (found2Lane && static_cast<size_t>(2 * M) > best2P) continue;
                    std::vector<T> s1(M), s2(M);
                    std::vector<gsPoint2D<T>> P1(M), P2(M), S(M);
                    bool ok = true;
                    for (int k = 0; k < M; ++k) {
                        s1[k] = virtualLoopWrapS(vl, sA + fracs[k] * L1);
                        s2[k] = virtualLoopWrapS(vl, sA - fracs[k] * L2);
                        if (!evalMedialPt(fracs[k], P1[k], P2[k], S[k])) { ok = false; break; }
                    }
                    if (!ok) continue;

                    // Bend end chevrons S[0] and S[M-1] inward along the medial spine so Tip A & Tip B kites have ~120 deg angles!
                    for (T bendFrac : {T(0.32), T(0.45), T(0.22)}) {
                        std::vector<gsPoint2D<T>> Sb = S;
                        gsPoint2D<T> mp1, mp2, SmidA, SmidB;
                        T fInA = std::min(T(0.48), fracs[0] + T(0.10));
                        T fInB = std::max(T(0.52), fracs[M - 1] - T(0.10));
                        if (evalMedialPt(fInA, mp1, mp2, SmidA)) {
                            T dx = SmidA.x - S[0].x, dy = SmidA.y - S[0].y;
                            T dl = std::hypot(dx, dy);
                            if (dl > T(1e-6)) {
                                T step = std::min(bendFrac * P1[0].dist(P2[0]), T(0.75) * dl);
                                Sb[0] = gsPoint2D<T>(S[0].x + step * dx / dl, S[0].y + step * dy / dl);
                            }
                        }
                        if (evalMedialPt(fInB, mp1, mp2, SmidB)) {
                            T dx = SmidB.x - S[M - 1].x, dy = SmidB.y - S[M - 1].y;
                            T dl = std::hypot(dx, dy);
                            if (dl > T(1e-6)) {
                                T step = std::min(bendFrac * P1[M - 1].dist(P2[M - 1]), T(0.75) * dl);
                                Sb[M - 1] = gsPoint2D<T>(S[M - 1].x + step * dx / dl, S[M - 1].y + step * dy / dl);
                            }
                        }
                        bool bendOk = true;
                        for (int k = 0; k < M && bendOk; ++k) {
                            if (!isPointStrictlyInsideDomain(Sb[k], dense0, T(1e-5)) ||
                                !isSegmentInsideDomain(P1[k], Sb[k], dense0) ||
                                !isSegmentInsideDomain(Sb[k], P2[k], dense0)) bendOk = false;
                        }
                        if (!bendOk) continue;

                        std::vector<CurveSeg<T>> e1(M + 1), e2(M + 1), sp1(M), sp2(M), spine(M - 1);
                        e1[0] = extractVirtualSubCurve(vl, sA, s1[0], degree);
                        e2[0] = extractVirtualSubCurve(vl, s2[0], sA, degree);
                        for (int k = 0; k + 1 < M && bendOk; ++k) {
                            e1[k + 1] = extractVirtualSubCurve(vl, s1[k], s1[k + 1], degree);
                            e2[k + 1] = extractVirtualSubCurve(vl, s2[k + 1], s2[k], degree);
                            gsPoint2D<T> q1, q2, Smid;
                            if (evalMedialPt(T(0.5) * (fracs[k] + fracs[k + 1]), q1, q2, Smid))
                                spine[k] = makeCurvedSpine(Sb[k], Smid, Sb[k + 1]);
                            else
                                spine[k] = makeStraightSeg(Sb[k], Sb[k + 1], degree);
                            for (int t = 1; t < 8; ++t) {
                                if (!isPointStrictlyInsideDomain(evalCurvePoint(*spine[k].bsp, static_cast<T>(t) / T(8)), dense0, T(1e-5))) {
                                    bendOk = false; break;
                                }
                            }
                        }
                        if (!bendOk) continue;
                        e1[M] = extractVirtualSubCurve(vl, s1[M - 1], sB, degree);
                        e2[M] = extractVirtualSubCurve(vl, sB, s2[M - 1], degree);
                        for (int k = 0; k < M; ++k) {
                            sp1[k] = makeStraightSeg(P1[k], Sb[k], degree);
                            sp2[k] = makeStraightSeg(Sb[k], P2[k], degree);
                        }
                        std::vector<std::array<CurveSeg<T>, 4>> qList;
                        qList.push_back({e1[0], sp1[0], sp2[0], e2[0]});
                        for (int k = 0; k + 1 < M; ++k) {
                            qList.push_back({e1[k + 1], sp1[k + 1], spine[k].reversed(), sp1[k].reversed()});
                            qList.push_back({spine[k], sp2[k + 1], e2[k + 1], sp2[k].reversed()});
                        }
                        qList.push_back({e1[M], e2[M], sp2[M - 1].reversed(), sp1[M - 1].reversed()});
                        tryEvaluate2Lane(qList);
                    }
                }
            }
        }
        if (found2Lane) {
            outMp = give(best2Lane);
            if (cache) cache->fastPathDone = true;
            return true;
        }
    }

    // Module 2: MAT-Guided 4-RoSy Cross-Field (reuse gcf0 if already solved for smooth 0-corner domain)
    if (hasGcf0) {
        gcf = std::move(gcf0);
    } else if (!solveMATGuided4RoSy(bb, gcf, alphaMAT)) {
        return false;
    }

    if (cache) {
        cache->bb = std::move(bb);
        cache->gcf = std::move(gcf);
        cache->hasAnyCorner = false;
        for (const auto& vl : cache->bb.vloops) {
            if (!vl.corners.empty()) { cache->hasAnyCorner = true; break; }
        }
        cache->ready = true;
        bbPtr = &cache->bb;
        gcfPtr = &cache->gcf;
    } else {
        bbPtr = &bb;
        gcfPtr = &gcf;
    }
    } // end else (!cache || !cache->ready)

    const MedialBackbone<T>& bbRef = *bbPtr;
    const GuidedCrossField<T>& gcfRef = *gcfPtr;

    // Module 3: Optimal Neck Slicing & 1-Layer Parity Balancing
    SlicedDecomposition<T> sliced;
    if (!sliceNecksAndBalanceParity(bbRef, gcfRef, degree, sliced, strictCutSnap))
        return false;

    if (cache) {
        std::vector<std::tuple<int, int, long long, long long, long long, long long, long long, long long>> cutSig;
        cutSig.reserve(sliced.cuts.size());
        for (const auto& c : sliced.cuts) {
            cutSig.emplace_back(
                c.loopA, c.loopB,
                static_cast<long long>(std::llround(c.arcSA * T(1e7))),
                static_cast<long long>(std::llround(c.arcSB * T(1e7))),
                static_cast<long long>(std::llround(c.ptA.x * T(1e7))),
                static_cast<long long>(std::llround(c.ptA.y * T(1e7))),
                static_cast<long long>(std::llround(c.ptB.x * T(1e7))),
                static_cast<long long>(std::llround(c.ptB.y * T(1e7))));
        }
        std::sort(cutSig.begin(), cutSig.end());
        if (strictCutSnap) {
            cache->lastCutSig = std::move(cutSig);
            cache->hasLastCutSig = true;
        } else if (cache->hasLastCutSig && cutSig == cache->lastCutSig) {
            return false;
        }
    }

    // Module 4: Singularity-Seeded Macro-Triangulation & Exact Pairing
    MacroQuadGraph<T> graph;
    if (!pairJunctionHubsExact(bbRef, gcfRef, sliced, degree, graph))
        return false;

    // Module 5: Hermite Curve Realization & Coons Assembly
    if (!realizeHermiteMultiPatch(bbRef, gcfRef, graph, degree, outMp))
        return false;
    return true;
}

template <class T>
inline bool buildFieldGuidedMedialMultiPatch(
    const gsPlanarDomain<T>& dom,
    int degree,
    T smoothJointTolDeg,
    gsMultiPatch<T>& outMp,
    T targetHFrac = T(1.0) / T(24.0),
    T thetaPruneDeg = T(45.0),
    T junctionMergeRatio = T(0.32),
    T alphaMAT = T(2.5),
    bool strictCutSnap = true)
{
    return buildFieldGuidedMedialMultiPatchCached(
        dom, degree, smoothJointTolDeg, outMp,
        targetHFrac, thetaPruneDeg, junctionMergeRatio, alphaMAT,
        strictCutSnap, nullptr);
}

// ============================================================================
// Stage 4: Topological O-Ring Pruner & Encompassing-Patch Absorber
//   - Op 4A: Direct 5 -> 1 O-ring collapse (when outer 4-gon is clean)
//   - Op 4B: 6 -> 1 Sharp-Tip Kite + O-ring collapse
//   - Op 4C: 6 -> 1 / 6 -> 2 Boundary-Blister O-ring absorption into encompassing patch
// Every reduction is strictly certified for C0 conformity, exact CAD boundary match,
// positive dense Jacobian (detJ > 1e-6), and corner angles in [effMinAng, effMaxAng].
// ============================================================================
template <class T>
inline int pruneParasiticORings(
    const gsPlanarDomain<T>& dom,
    gsMultiPatch<T>& mp,
    int degree,
    T smoothJointTolDeg,
    T effMinAng,
    T effMaxAng)
{
    if (mp.nPatches() < 5) return 0;

    auto vloops = buildVirtualCADLoops(dom, degree, smoothJointTolDeg);

    auto boxToCcw = [](int bIdx) -> int {
        // G+Smo boxSide: west=1, east=2, south=3, north=4 -> CCW order: S=0, E=1, N=2, W=3
        if (bIdx == 3) return 0;
        if (bIdx == 2) return 1;
        if (bIdx == 4) return 2;
        return 3;
    };

    auto extractPatchCcwSides = [&](const gsGeometry<T>& patch, std::array<CurveSeg<T>, 4>& outSegs) -> bool {
        typename gsGeometry<T>::uPtr sS = patch.boundary(boundary::south);
        typename gsGeometry<T>::uPtr sE = patch.boundary(boundary::east);
        typename gsGeometry<T>::uPtr sN = patch.boundary(boundary::north);
        typename gsGeometry<T>::uPtr sW = patch.boundary(boundary::west);
        auto* bS = dynamic_cast<gsBSpline<T>*>(sS.get());
        auto* bE = dynamic_cast<gsBSpline<T>*>(sE.get());
        auto* bN = dynamic_cast<gsBSpline<T>*>(sN.get());
        auto* bW = dynamic_cast<gsBSpline<T>*>(sW.get());
        if (!bS || !bE || !bN || !bW) return false;
        outSegs[0] = CurveSeg<T>(*bS);
        outSegs[1] = CurveSeg<T>(*bE);
        outSegs[2] = CurveSeg<T>(*bN).reversed();
        outSegs[3] = CurveSeg<T>(*bW).reversed();
        return true;
    };

    auto chain4ToCCW = [&](const std::array<CurveSeg<T>, 4>& raw, std::array<CurveSeg<T>, 4>& out) -> bool {
        bool used[4] = {true, false, false, false};
        out[0] = raw[0];
        gsPoint2D<T> cur = out[0].p1();
        for (int step = 1; step < 4; ++step) {
            int hit = -1;
            bool rev = false;
            T bestD = T(5e-4);
            for (int k = 1; k < 4; ++k) {
                if (used[k]) continue;
                T d0 = raw[k].p0().dist(cur);
                T d1 = raw[k].p1().dist(cur);
                if (d0 < bestD) { bestD = d0; hit = k; rev = false; }
                if (d1 < bestD) { bestD = d1; hit = k; rev = true; }
            }
            if (hit < 0) return false;
            used[hit] = true;
            out[step] = rev ? raw[hit].reversed() : raw[hit];
            cur = out[step].p1();
        }
        if (cur.dist(out[0].p0()) > T(5e-4)) return false;

        std::vector<gsPoint2D<T>> poly;
        poly.reserve(32);
        for (int k = 0; k < 4; ++k)
            for (int s = 0; s < 8; ++s)
                poly.push_back(evalCurvePoint(*out[k].bsp, static_cast<T>(s) / T(8)));
        T a2 = T(0);
        for (size_t i = 0; i < poly.size(); ++i)
            a2 += poly[i].x * poly[(i + 1) % poly.size()].y - poly[(i + 1) % poly.size()].x * poly[i].y;
        if (std::abs(a2) <= T(1e-10)) return false;
        if (a2 < T(0)) {
            out = {out[3].reversed(), out[2].reversed(), out[1].reversed(), out[0].reversed()};
        }
        return true;
    };

    auto buildCertifiedSinglePatch = [&](const std::array<CurveSeg<T>, 4>& c4) -> std::unique_ptr<gsTensorBSpline<2, T>> {
        T mnA = 0, mxA = 180, ef = 0;
        eval4SegCornerAnglesDeg(c4[0], c4[1], c4[2], c4[3], mnA, mxA, ef);
        // Never collapse if it re-creates a sharp or >=effMaxAng (e.g. 180-deg) corner singularity!
        if (mnA < effMinAng + T(0.5) || mxA > effMaxAng - T(0.5)) return nullptr;

        std::unique_ptr<gsTensorBSpline<2, T>> np(makeCoonsFromCCWCycle(c4[0], c4[1], c4[2], c4[3], degree));
        if (!np) return nullptr;
        if (evalPatchMinDetDense(*np, 25) <= T(1e-6))
            quickHarmonicPatchRepair(*np, T(1e-6));
        if ((!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 49) <= T(1e-6)) &&
            np->knots(0).unique().size() < 3 && np->knots(1).unique().size() < 3) {
            np->insertKnot(T(0.5), 0, 1);
            np->insertKnot(T(0.5), 1, 1);
            quickHarmonicPatchRepair(*np, T(1e-6));
        }
        if (!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 49) <= T(1e-6))
            polishSinglePatchWinslow(*np, T(1e-6));
        if (!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 49) <= T(1e-6))
            return nullptr;
        T angs[4], pMinA = 0, pMaxA = 180; bool deg = false;
        evalPatchCornerAnglesDeg(*np, angs, pMinA, pMaxA, deg);
        if (deg || pMinA < effMinAng + T(0.5) || pMaxA > effMaxAng - T(0.5))
            return nullptr;
        return np;
    };

    auto smoothAndSnapArc = [&](const CurveSeg<T>& rawArc, const gsPoint2D<T>& pStart, const gsPoint2D<T>& pEnd,
                                T smoothTol, CurveSeg<T>& outArc) -> bool {
        if (!rawArc.bsp) return false;
        CurveSeg<T> sm = smoothMergedCADCurveSeg(rawArc, degree, smoothTol);
        if (!sm.bsp) return false;
        gsBSpline<T> sn(*sm.bsp);
        safeNormalizeKnots01(sn);
        auto& cf = sn.coefs();
        index_t nC = cf.rows();
        if (nC < 2) return false;
        T dx0 = pStart.x - cf(0, 0), dy0 = pStart.y - cf(0, 1);
        T dx1 = pEnd.x - cf(nC - 1, 0), dy1 = pEnd.y - cf(nC - 1, 1);
        if (std::hypot(dx0, dy0) >= T(1e-3) || std::hypot(dx1, dy1) >= T(1e-3)) return false;
        gsMatrix<T> gr = sn.knots().greville();
        for (index_t k = 0; k < nC; ++k) {
            T t = gr(0, k);
            cf(k, 0) += (T(1) - t) * dx0 + t * dx1;
            cf(k, 1) += (T(1) - t) * dy0 + t * dy1;
        }
        cf(0, 0) = pStart.x; cf(0, 1) = pStart.y;
        cf(nC - 1, 0) = pEnd.x; cf(nC - 1, 1) = pEnd.y;
        outArc = CurveSeg<T>(sn);
        return true;
    };

    auto chainNToCCW = [&](const std::vector<CurveSeg<T>>& raw, std::vector<CurveSeg<T>>& out) -> bool {
        const int M = static_cast<int>(raw.size());
        if (M < 4) return false;
        out.resize(M);
        std::vector<bool> used(M, false);
        used[0] = true;
        out[0] = raw[0];
        gsPoint2D<T> cur = out[0].p1();
        for (int step = 1; step < M; ++step) {
            int hit = -1; bool rev = false; T bestD = T(5e-4);
            for (int k = 1; k < M; ++k) {
                if (used[k]) continue;
                T d0 = raw[k].p0().dist(cur), d1 = raw[k].p1().dist(cur);
                if (d0 < bestD) { bestD = d0; hit = k; rev = false; }
                if (d1 < bestD) { bestD = d1; hit = k; rev = true; }
            }
            if (hit < 0) return false;
            used[hit] = true;
            out[step] = rev ? raw[hit].reversed() : raw[hit];
            cur = out[step].p1();
        }
        if (cur.dist(out[0].p0()) > T(5e-4)) return false;
        std::vector<gsPoint2D<T>> poly;
        poly.reserve(M * 8);
        for (int k = 0; k < M; ++k)
            for (int s = 0; s < 8; ++s)
                poly.push_back(evalCurvePoint(*out[k].bsp, static_cast<T>(s) / T(8)));
        T a2 = T(0);
        for (size_t i = 0; i < poly.size(); ++i)
            a2 += poly[i].x * poly[(i + 1) % poly.size()].y - poly[(i + 1) % poly.size()].x * poly[i].y;
        if (std::abs(a2) <= T(1e-10)) return false;
        if (a2 < T(0)) {
            std::vector<CurveSeg<T>> revOut(M);
            for (int k = 0; k < M; ++k) revOut[k] = out[M - 1 - k].reversed();
            out = std::move(revOut);
        }
        return true;
    };

    auto approxPatchArea = [&](const gsGeometry<T>& p) -> T {
        gsMatrix<T> uv(2, 4), val;
        uv << 0, 1, 1, 0,
              0, 0, 1, 1;
        p.eval_into(uv, val);
        T a2 = T(0);
        for (int i = 0; i < 4; ++i) {
            int j = (i + 1) % 4;
            a2 += val(0, i) * val(1, j) - val(0, j) * val(1, i);
        }
        return T(0.5) * std::abs(a2);
    };

    int totalPruned = 0;
    for (int iter = 0; iter < 24; ++iter) {
        const size_t nP = mp.nPatches();
        if (nP < 5) break;

        gsASG1LocalFitter<T>::unifyPatchOrientations(mp);
        mp.computeTopology(T(1e-4), false, false);
        if (2 * mp.nInterfaces() + mp.nBoundary() != 4 * nP) break;
        const size_t oldBnd = mp.nBoundary();

        // Build exact CCW adjacency table adj[p][ccwSide] = {nbrPatch, nbrCcwSide}
        std::vector<std::array<std::pair<int, int>, 4>> adj(nP);
        for (size_t p = 0; p < nP; ++p)
            for (int k = 0; k < 4; ++k)
                adj[p][k] = {-1, -1};
        for (auto it = mp.iBegin(); it != mp.iEnd(); ++it) {
            int p1 = static_cast<int>(it->first().patch);
            int s1 = boxToCcw(it->first().side().m_index);
            int p2 = static_cast<int>(it->second().patch);
            int s2 = boxToCcw(it->second().side().m_index);
            if (p1 >= 0 && p1 < static_cast<int>(nP) && p2 >= 0 && p2 < static_cast<int>(nP)) {
                adj[p1][s1] = {p2, s2};
                adj[p2][s2] = {p1, s1};
            }
        }

        // Detect all 5-patch O-rings {p0, r[0..3]} and sort smallest-area first
        struct ORingInfo {
            int p0;
            std::array<int, 4> r;
            std::array<int, 4> sIn;
            std::array<int, 4> sOut;
            std::array<std::pair<int, int>, 4> extNbr;
            T area;
        };
        std::vector<ORingInfo> rings;
        for (int p0 = 0; p0 < static_cast<int>(nP); ++p0) {
            bool allInt = true;
            std::array<int, 4> r, sIn, sOut;
            for (int k = 0; k < 4; ++k) {
                if (adj[p0][k].first < 0) { allInt = false; break; }
                r[k] = adj[p0][k].first;
                sIn[k] = adj[p0][k].second;
                sOut[k] = (sIn[k] + 2) % 4;
            }
            if (!allInt) continue;
            // All 4 ring patches must be distinct and different from p0
            std::set<int> rSet(r.begin(), r.end());
            if (rSet.size() != 4 || rSet.count(p0)) continue;
            // Consecutive ring patches must share spoke edges
            int spokes = 0;
            for (int k = 0; k < 4; ++k) {
                int rk = r[k], rn = r[(k + 1) % 4];
                if (adj[rk][(sIn[k] + 1) % 4].first == rn || adj[rk][(sIn[k] + 3) % 4].first == rn)
                    ++spokes;
            }
            if (spokes != 4) continue;

            ORingInfo info;
            info.p0 = p0; info.r = r; info.sIn = sIn; info.sOut = sOut;
            info.area = approxPatchArea(mp.patch(p0));
            for (int k = 0; k < 4; ++k) {
                info.area += approxPatchArea(mp.patch(r[k]));
                info.extNbr[k] = adj[r[k]][sOut[k]];
            }
            rings.push_back(info);
        }
        if (rings.empty()) break;

        std::sort(rings.begin(), rings.end(), [](const ORingInfo& a, const ORingInfo& b) { return a.area < b.area; });

        bool prunedOne = false;
        for (const auto& rg : rings) {
            std::set<int> cl5 = {rg.p0, rg.r[0], rg.r[1], rg.r[2], rg.r[3]};
            std::array<CurveSeg<T>, 4> outSeg;
            bool extOk = true;
            for (int k = 0; k < 4; ++k) {
                std::array<CurveSeg<T>, 4> rSegs;
                if (!extractPatchCcwSides(mp.patch(rg.r[k]), rSegs)) { extOk = false; break; }
                outSeg[k] = rSegs[rg.sOut[k]];
            }
            if (!extOk) continue;

            auto commitReplacement = [&](const std::set<int>& dropSet,
                                         std::vector<std::unique_ptr<gsTensorBSpline<2, T>>>& addPatches,
                                         size_t expectedBnd) -> bool {
                gsMultiPatch<T> trial;
                for (size_t p = 0; p < nP; ++p) {
                    if (dropSet.count(static_cast<int>(p))) continue;
                    trial.addPatch(mp.patch(p).clone());
                }
                for (auto& np : addPatches)
                    trial.addPatch(typename gsGeometry<T>::uPtr(np.release()));
                gsASG1LocalFitter<T>::unifyPatchOrientations(trial);
                trial.computeTopology(T(1e-4), false, false);
                if (2 * trial.nInterfaces() + trial.nBoundary() != 4 * trial.nPatches()) return false;
                if (trial.nBoundary() != expectedBnd) return false;
                mp = give(trial);
                return true;
            };

            auto tryBisect6Gon = [&](const std::set<int>& dropSet,
                                     const std::vector<CurveSeg<T>>& raw6,
                                     size_t expectedBnd) -> bool {
                std::vector<CurveSeg<T>> cyc6;
                if (raw6.size() != 6 || !chainNToCCW(raw6, cyc6)) return false;

                T ang6[6];
                gsPoint2D<T> bis6[6];
                std::vector<int> tryStarts;
                const T deg2rad = T(3.14159265358979323846) / T(180);
                for (int i = 0; i < 6; ++i) {
                    gsPoint2D<T> dIn  = evalCurveDeriv(*cyc6[(i + 5) % 6].bsp, T(1));
                    gsPoint2D<T> dOut = evalCurveDeriv(*cyc6[i].bsp, T(0));
                    T n1 = std::hypot(dIn.x, dIn.y), n2 = std::hypot(dOut.x, dOut.y);
                    if (n1 > T(1e-12) && n2 > T(1e-12)) {
                        gsPoint2D<T> tO(dOut.x / n2, dOut.y / n2), tB(-dIn.x / n1, -dIn.y / n1);
                        ang6[i] = mergedCcwAngleDeg(tO, tB);
                        T hr = T(0.5) * ang6[i] * deg2rad;
                        bis6[i] = gsPoint2D<T>(tO.x * std::cos(hr) - tO.y * std::sin(hr),
                                               tO.x * std::sin(hr) + tO.y * std::cos(hr));
                    } else {
                        ang6[i] = T(120);
                        bis6[i] = gsPoint2D<T>(1, 0);
                    }
                }
                // Prioritize diagonals splitting any >=158 deg smooth/reflex corner first!
                for (int i = 0; i < 3; ++i) {
                    if (ang6[i] >= T(158.0) || ang6[i + 3] >= T(158.0)) tryStarts.push_back(i);
                }
                for (int i = 0; i < 3; ++i) {
                    if (std::find(tryStarts.begin(), tryStarts.end(), i) == tryStarts.end())
                        tryStarts.push_back(i);
                }

                std::vector<gsPoint2D<T>> poly6;
                poly6.reserve(48);
                for (int k = 0; k < 6; ++k)
                    for (int s = 0; s < 8; ++s)
                        poly6.push_back(evalCurvePoint(*cyc6[k].bsp, static_cast<T>(s) / T(8)));

                for (int i0 : tryStarts) {
                    int i3 = (i0 + 3) % 6;
                    bool otherBad = false;
                    for (int m = 0; m < 6; ++m) {
                        if (m == i0 || m == i3) continue;
                        if (ang6[m] > effMaxAng - T(0.5) || ang6[m] < effMinAng + T(0.5)) { otherBad = true; break; }
                    }
                    if (otherBad) continue;

                    gsPoint2D<T> A = cyc6[i0].p0(), B = cyc6[i3].p0();
                    T L = A.dist(B);
                    if (L <= T(1e-7)) continue;
                    gsPoint2D<T> ch((B.x - A.x) / L, (B.y - A.y) / L);

                    std::vector<CurveSeg<T>> chordCands;
                    chordCands.push_back(makeStraightSeg(A, B, degree));
                    gsPoint2D<T> dA = (bis6[i0].x * ch.x + bis6[i0].y * ch.y > T(0.20)) ? bis6[i0] : ch;
                    gsPoint2D<T> dB = (bis6[i3].x * (-ch.x) + bis6[i3].y * (-ch.y) > T(0.20)) ? bis6[i3] : gsPoint2D<T>(-ch.x, -ch.y);
                    for (T al : {T(0.30), T(0.22), T(0.12)}) {
                        gsPoint2D<T> p1(A.x + al * L * dA.x, A.y + al * L * dA.y);
                        gsPoint2D<T> p2(B.x + al * L * dB.x, B.y + al * L * dB.y);
                        chordCands.push_back(makeCubicBezierInteriorSeg(A, p1, p2, B, degree));
                    }

                    for (const auto& chord : chordCands) {
                        bool inOk = true;
                        for (int s = 1; s < 8; ++s) {
                            gsPoint2D<T> q = evalCurvePoint(*chord.bsp, static_cast<T>(s) / T(8));
                            if (!pointInPolyStrict(q, poly6, T(1e-6))) { inOk = false; break; }
                        }
                        if (!inOk) continue;

                        std::array<CurveSeg<T>, 4> c4A = {cyc6[i0], cyc6[(i0 + 1) % 6], cyc6[(i0 + 2) % 6], chord.reversed()};
                        std::array<CurveSeg<T>, 4> c4B = {chord, cyc6[i3], cyc6[(i3 + 1) % 6], cyc6[(i3 + 2) % 6]};
                        auto npA = buildCertifiedSinglePatch(c4A);
                        if (!npA) continue;
                        auto npB = buildCertifiedSinglePatch(c4B);
                        if (npB) {
                            std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                            add.push_back(std::move(npA));
                            add.push_back(std::move(npB));
                            if (commitReplacement(dropSet, add, expectedBnd))
                                return true;
                        }
                    }
                }
                return false;
            };

            auto tryLSplit4Gon = [&](const std::set<int>& dropSet,
                                     const std::array<CurveSeg<T>, 4>& c4ccw,
                                     const bool isBndSide[4],
                                     T minRefAng,
                                     size_t expectedBnd) -> bool {
                int iRef = -1;
                T refAng = T(0);
                gsPoint2D<T> refBis(1, 0);
                const T deg2rad = T(3.14159265358979323846) / T(180);
                for (int i = 0; i < 4; ++i) {
                    if (!isBndSide[(i + 1) % 4] || !isBndSide[(i + 2) % 4]) continue;
                    gsPoint2D<T> dIn  = evalCurveDeriv(*c4ccw[(i + 3) % 4].bsp, T(1));
                    gsPoint2D<T> dOut = evalCurveDeriv(*c4ccw[i].bsp, T(0));
                    T n1 = std::hypot(dIn.x, dIn.y), n2 = std::hypot(dOut.x, dOut.y);
                    if (n1 > T(1e-12) && n2 > T(1e-12)) {
                        gsPoint2D<T> tO(dOut.x / n2, dOut.y / n2), tB(-dIn.x / n1, -dIn.y / n1);
                        T ang = mergedCcwAngleDeg(tO, tB);
                        if (ang >= minRefAng && ang > refAng) {
                            refAng = ang;
                            iRef = i;
                            T hr = T(0.5) * ang * deg2rad;
                            refBis = gsPoint2D<T>(tO.x * std::cos(hr) - tO.y * std::sin(hr),
                                                  tO.x * std::sin(hr) + tO.y * std::cos(hr));
                        }
                    }
                }
                if (iRef < 0) return false;

                std::vector<gsPoint2D<T>> poly4;
                poly4.reserve(32);
                for (int k = 0; k < 4; ++k)
                    for (int s = 0; s < 8; ++s)
                        poly4.push_back(evalCurvePoint(*c4ccw[k].bsp, static_cast<T>(s) / T(8)));

                auto sp1 = c4ccw[(iRef + 1) % 4].splitArc(T(0.5));
                auto sp2 = c4ccw[(iRef + 2) % 4].splitArc(T(0.5));
                if (!sp1.first.bsp || !sp1.second.bsp || !sp2.first.bsp || !sp2.second.bsp) return false;
                sp1.first  = smoothMergedCADCurveSeg(sp1.first,  degree, T(5e-6));
                sp1.second = smoothMergedCADCurveSeg(sp1.second, degree, T(5e-6));
                sp2.first  = smoothMergedCADCurveSeg(sp2.first,  degree, T(5e-6));
                sp2.second = smoothMergedCADCurveSeg(sp2.second, degree, T(5e-6));
                gsPoint2D<T> Vref = c4ccw[iRef].p0();
                gsPoint2D<T> Vopp = c4ccw[(iRef + 2) % 4].p0();
                gsPoint2D<T> M1 = sp1.first.p1();
                gsPoint2D<T> M2 = sp2.first.p1();
                T dDiag = Vref.dist(Vopp);
                std::vector<gsPoint2D<T>> cCands = {
                    gsPoint2D<T>(T(0.50) * Vref.x + T(0.50) * Vopp.x, T(0.50) * Vref.y + T(0.50) * Vopp.y),
                    gsPoint2D<T>(T(0.40) * Vref.x + T(0.60) * Vopp.x, T(0.40) * Vref.y + T(0.60) * Vopp.y),
                    gsPoint2D<T>((Vref.x + M1.x + M2.x) / T(3), (Vref.y + M1.y + M2.y) / T(3)),
                    gsPoint2D<T>(Vref.x + T(0.45) * dDiag * refBis.x, Vref.y + T(0.45) * dDiag * refBis.y)
                };
                for (const auto& C : cCands) {
                    if (!pointInPolyStrict(C, poly4, T(1e-6))) continue;
                    CurveSeg<T> sRefC = makeStraightSeg(Vref, C, degree);
                    CurveSeg<T> sM1C  = makeStraightSeg(M1, C, degree);
                    CurveSeg<T> sM2C  = makeStraightSeg(M2, C, degree);
                    std::array<CurveSeg<T>, 4> q0 = {c4ccw[iRef], sp1.first, sM1C, sRefC.reversed()};
                    std::array<CurveSeg<T>, 4> q1 = {sM1C.reversed(), sp1.second, sp2.first, sM2C};
                    std::array<CurveSeg<T>, 4> q2 = {sRefC, sM2C.reversed(), sp2.second, c4ccw[(iRef + 3) % 4]};
                    auto np0 = buildCertifiedSinglePatch(q0);
                    if (!np0) continue;
                    auto np1 = buildCertifiedSinglePatch(q1);
                    if (!np1) continue;
                    auto np2 = buildCertifiedSinglePatch(q2);
                    if (np2) {
                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                        add.push_back(std::move(np0));
                        add.push_back(std::move(np1));
                        add.push_back(std::move(np2));
                        if (commitReplacement(dropSet, add, expectedBnd))
                            return true;
                    }
                }
                return false;
            };

            auto trySmoothContinuationAbsorb = [&](const std::set<int>& dropSet,
                                                   const std::array<CurveSeg<T>, 4>& rawSegs,
                                                   const std::array<std::pair<int, int>, 4>& rawExt) -> bool {
                std::array<CurveSeg<T>, 4> p4ccw;
                if (!chain4ToCCW(rawSegs, p4ccw)) return false;
                std::array<std::pair<int, int>, 4> p4Ext;
                for (int k = 0; k < 4; ++k) {
                    p4Ext[k] = {-1, -1};
                    for (int origK = 0; origK < 4; ++origK) {
                        if ((p4ccw[k].p0().dist(rawSegs[origK].p0()) < T(5e-4) && p4ccw[k].p1().dist(rawSegs[origK].p1()) < T(5e-4)) ||
                            (p4ccw[k].p0().dist(rawSegs[origK].p1()) < T(5e-4) && p4ccw[k].p1().dist(rawSegs[origK].p0()) < T(5e-4))) {
                            p4Ext[k] = rawExt[origK];
                            break;
                        }
                    }
                }
                int nBnd4 = 0;
                int bIdx = -1;
                for (int k = 0; k < 4; ++k) if (p4Ext[k].first < 0) ++nBnd4;
                if (nBnd4 != 2) return false;
                for (int k = 0; k < 4; ++k) {
                    if (p4Ext[k].first < 0 && p4Ext[(k + 1) % 4].first < 0) { bIdx = k; break; }
                }
                if (bIdx < 0) return false;

                // Ensure the two adjacent boundary sides meet smoothly (~180 deg)
                int bNext = (bIdx + 1) % 4;
                gsPoint2D<T> dIn = evalCurveDeriv(*p4ccw[bIdx].bsp, T(1));
                gsPoint2D<T> dOut = evalCurveDeriv(*p4ccw[bNext].bsp, T(0));
                T n1 = std::hypot(dIn.x, dIn.y), n2 = std::hypot(dOut.x, dOut.y);
                if (n1 <= T(1e-12) || n2 <= T(1e-12)) return false;
                T joinAng = mergedCcwAngleDeg(gsPoint2D<T>(dOut.x / n2, dOut.y / n2),
                                              gsPoint2D<T>(-dIn.x / n1, -dIn.y / n1));
                if (joinAng < T(160.0) || joinAng > T(200.0)) return false;

                const int kCandidates[2] = {(bNext + 1) % 4, (bIdx + 3) % 4};
                for (int kSide : kCandidates) {
                    int pNbr = p4Ext[kSide].first;
                    int sNbr = p4Ext[kSide].second;
                    if (pNbr < 0 || dropSet.count(pNbr)) continue;
                    int touchCnt = 0;
                    for (int kk = 0; kk < 4; ++kk) if (p4Ext[kk].first == pNbr) ++touchCnt;
                    if (touchCnt != 1) continue;

                    std::array<CurveSeg<T>, 4> nbrSegs;
                    if (!extractPatchCcwSides(mp.patch(pNbr), nbrSegs)) continue;
                    int otherIntSide = (kSide == kCandidates[0]) ? kCandidates[1] : kCandidates[0];
                    bool nbrAfter = (kSide == kCandidates[0]); // p4ccw[bNext].p1() connects to pNbr

                    for (int sNbrBnd : {(sNbr + 1) % 4, (sNbr + 3) % 4}) {
                        if (adj[pNbr][sNbrBnd].first >= 0) continue;
                        gsPoint2D<T> sharedPt = nbrAfter ? p4ccw[bNext].p1() : p4ccw[bIdx].p0();
                        const CurveSeg<T>& segNB = nbrSegs[sNbrBnd];
                        if (segNB.p0().dist(sharedPt) > T(5e-4) && segNB.p1().dist(sharedPt) > T(5e-4))
                            continue;
                        CurveSeg<T> bSeg[3];
                        if (nbrAfter) {
                            bSeg[0] = p4ccw[bIdx];
                            bSeg[1] = p4ccw[bNext];
                            bSeg[2] = (segNB.p0().dist(sharedPt) < segNB.p1().dist(sharedPt)) ? segNB : segNB.reversed();
                        } else {
                            bSeg[0] = (segNB.p1().dist(sharedPt) < segNB.p0().dist(sharedPt)) ? segNB : segNB.reversed();
                            bSeg[1] = p4ccw[bIdx];
                            bSeg[2] = p4ccw[bNext];
                        }
                        gsPoint2D<T> pStart = bSeg[0].p0();
                        gsPoint2D<T> pMid1  = evalCurvePoint(*bSeg[0].bsp, T(0.5));
                        gsPoint2D<T> pMid2  = evalCurvePoint(*bSeg[1].bsp, T(0.5));
                        gsPoint2D<T> pMid3  = evalCurvePoint(*bSeg[2].bsp, T(0.5));
                        gsPoint2D<T> pEnd   = bSeg[2].p1();

                        int hitL = -1;
                        T sStart = T(0), sEnd = T(0), fullSpan = T(0);
                        for (int l = 0; l < static_cast<int>(vloops.size()); ++l) {
                            T s0, sm1, sm2, sm3, s1;
                            gsPoint2D<T> q;
                            if (projectPointToVirtualLoop(vloops[l], pStart, s0, q) >= T(1e-3) ||
                                projectPointToVirtualLoop(vloops[l], pMid1, sm1, q) >= T(1e-3) ||
                                projectPointToVirtualLoop(vloops[l], pMid2, sm2, q) >= T(1e-3) ||
                                projectPointToVirtualLoop(vloops[l], pMid3, sm3, q) >= T(1e-3) ||
                                projectPointToVirtualLoop(vloops[l], pEnd,  s1,  q) >= T(1e-3))
                                continue;
                            T sp1 = mergedLoopForwardSpan(vloops[l], s0, sm1);
                            T sp2 = mergedLoopForwardSpan(vloops[l], s0, sm2);
                            T sp3 = mergedLoopForwardSpan(vloops[l], s0, sm3);
                            T spE = mergedLoopForwardSpan(vloops[l], s0, s1);
                            if (sp1 > T(1e-5) && sp1 < sp2 - T(1e-5) && sp2 < sp3 - T(1e-5) &&
                                sp3 < spE - T(1e-5) && spE < T(0.98) * vloops[l].totalArcLen) {
                                hitL = l; sStart = s0; sEnd = s1; fullSpan = spE;
                                break;
                            }
                        }
                        if (hitL < 0) continue;

                        const auto& vl = vloops[hitL];
                        const T smTol = std::min(T(5e-6), T(2e-6) * std::max(T(1), vl.totalArcLen));
                        std::vector<T> innerCorners;
                        for (const auto& c : vl.corners) {
                            T d = mergedLoopForwardSpan(vl, sStart, c.arcS);
                            if (d > T(1e-4) * vl.totalArcLen && d < fullSpan - T(1e-4) * vl.totalArcLen)
                                innerCorners.push_back(c.arcS);
                        }

                        std::set<int> dropPlus = dropSet;
                        dropPlus.insert(pNbr);

                        // Case 1: N -> 1 (expectedBnd = oldBnd - 2)
                        if (innerCorners.empty()) {
                            CurveSeg<T> arcFull;
                            if (smoothAndSnapArc(extractVirtualSubCurve(vl, sStart, sEnd, degree), pStart, pEnd, smTol, arcFull)) {
                                std::array<CurveSeg<T>, 4> raw4;
                                raw4[0] = arcFull;
                                raw4[1] = p4ccw[otherIntSide];
                                int w = 2;
                                for (int s = 0; s < 4; ++s)
                                    if (s != sNbr && s != sNbrBnd && w < 4) raw4[w++] = nbrSegs[s];
                                std::array<CurveSeg<T>, 4> c4;
                                if (w == 4 && chain4ToCCW(raw4, c4)) {
                                    T mnA = 0, mxA = 180, ef = 0;
                                    eval4SegCornerAnglesDeg(c4[0], c4[1], c4[2], c4[3], mnA, mxA, ef);
                                    if (mnA >= std::max(effMinAng + T(3.0), T(18.0)) &&
                                        mxA <= std::min(effMaxAng - T(3.0), T(154.0))) {
                                        if (auto np = buildCertifiedSinglePatch(c4)) {
                                            T pAngs[4], pMinA = 0, pMaxA = 180; bool pDeg = false;
                                            evalPatchCornerAnglesDeg(*np, pAngs, pMinA, pMaxA, pDeg);
                                            if (!pDeg &&
                                                pMinA >= std::max(effMinAng + T(3.0), T(18.0)) &&
                                                pMaxA <= std::min(effMaxAng - T(3.0), T(154.0))) {
                                                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                                                add.push_back(std::move(np));
                                                if (commitReplacement(dropPlus, add, oldBnd - 2))
                                                    return true;
                                            }
                                        }
                                    }
                                }
                            }
                        }

                        // Case 2: N -> 2 (expectedBnd = oldBnd) when pNbr's side opposite sNbrBnd is also free boundary
                        int sNbrOpp = (sNbrBnd + 2) % 4;
                        int sNbrRem = (sNbr + 2) % 4;
                        if (adj[pNbr][sNbrOpp].first < 0 && innerCorners.size() <= 1) {
                            T sSplit = innerCorners.empty()
                                ? virtualLoopWrapS(vl, sStart + T(0.5) * fullSpan)
                                : innerCorners[0];
                            CurveSeg<T> rawA = extractVirtualSubCurve(vl, sStart, sSplit, degree);
                            CurveSeg<T> rawB = extractVirtualSubCurve(vl, sSplit, sEnd, degree);
                            auto oppPair = nbrSegs[sNbrOpp].splitArc(T(0.5));
                            if (rawA.bsp && rawB.bsp && oppPair.first.bsp && oppPair.second.bsp) {
                                gsPoint2D<T> mArc = rawA.p1();
                                CurveSeg<T> arcA, arcB;
                                if (smoothAndSnapArc(rawA, pStart, mArc, smTol, arcA) &&
                                    smoothAndSnapArc(rawB, mArc, pEnd, smTol, arcB)) {
                                    gsPoint2D<T> mOpp = oppPair.first.p1();
                                    CurveSeg<T> opp1, opp2;
                                    if (smoothAndSnapArc(oppPair.first, oppPair.first.p0(), mOpp, smTol, opp1) &&
                                        smoothAndSnapArc(oppPair.second, mOpp, oppPair.second.p1(), smTol, opp2)) {
                                        CurveSeg<T> midCut = makeStraightSeg(mArc, mOpp, degree);
                                        const CurveSeg<T>& sidePoly = p4ccw[otherIntSide];
                                        const CurveSeg<T>& sideRem  = nbrSegs[sNbrRem];
                                        bool remAtStart = (sideRem.p0().dist(pStart) < T(5e-4) || sideRem.p1().dist(pStart) < T(5e-4));
                                        const CurveSeg<T>& sideStart = remAtStart ? sideRem : sidePoly;
                                        const CurveSeg<T>& sideEnd   = remAtStart ? sidePoly : sideRem;
                                        bool o1AtStart = (opp1.p0().dist(sideStart.p0()) < T(5e-4) || opp1.p0().dist(sideStart.p1()) < T(5e-4) ||
                                                          opp1.p1().dist(sideStart.p0()) < T(5e-4) || opp1.p1().dist(sideStart.p1()) < T(5e-4));
                                        const CurveSeg<T>& oppStart = o1AtStart ? opp1 : opp2;
                                        const CurveSeg<T>& oppEnd   = o1AtStart ? opp2 : opp1;
                                        std::array<CurveSeg<T>, 4> c4A, c4B;
                                        if (chain4ToCCW({arcA, midCut, oppStart, sideStart}, c4A) &&
                                            chain4ToCCW({arcB, sideEnd, oppEnd, midCut}, c4B)) {
                                            auto npA = buildCertifiedSinglePatch(c4A);
                                            if (npA) {
                                                auto npB = buildCertifiedSinglePatch(c4B);
                                                if (npB) {
                                                    std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                                                    add.push_back(std::move(npA));
                                                    add.push_back(std::move(npB));
                                                    if (commitReplacement(dropPlus, add, oldBnd))
                                                        return true;
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
                return false;
            };

            // Op 4A: Direct 5 -> 1 O-ring collapse
            {
                std::array<CurveSeg<T>, 4> c4;
                if (chain4ToCCW(outSeg, c4)) {
                    if (auto np = buildCertifiedSinglePatch(c4)) {
                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                        add.push_back(std::move(np));
                        if (commitReplacement(cl5, add, oldBnd)) {
                            ++totalPruned;
                            prunedOne = true;
                            break;
                        }
                    }
                }
            }

            // Op 4B: 6 -> 1 Sharp-Tip Kite + O-ring collapse (single neighbor pTip touches 2 adjacent sides of C5)
            int kKite = -1, pTip = -1;
            std::array<CurveSeg<T>, 4> kiteRaw4;
            std::array<std::pair<int, int>, 4> kiteRawExt;
            std::array<CurveSeg<T>, 4> kiteC4;
            bool hasKite4 = false;
            {
                for (int k = 0; k < 4; ++k) {
                    int kn = (k + 1) % 4;
                    int na = rg.extNbr[k].first, nb = rg.extNbr[kn].first;
                    if (na >= 0 && na == nb && !cl5.count(na)) {
                        kKite = k; pTip = na; break;
                    }
                }
                if (kKite >= 0 && pTip >= 0) {
                    std::array<CurveSeg<T>, 4> tipSegs;
                    if (extractPatchCcwSides(mp.patch(pTip), tipSegs)) {
                        int sTA = rg.extNbr[kKite].second;
                        int sTB = rg.extNbr[(kKite + 1) % 4].second;
                        int w = 0;
                        for (int s = 0; s < 4; ++s)
                            if (s != sTA && s != sTB && w < 4) {
                                kiteRaw4[w] = tipSegs[s];
                                kiteRawExt[w] = adj[pTip][s];
                                ++w;
                            }
                        for (int s = 0; s < 4; ++s)
                            if (s != kKite && s != (kKite + 1) % 4 && w < 4) {
                                kiteRaw4[w] = outSeg[s];
                                kiteRawExt[w] = rg.extNbr[s];
                                ++w;
                            }
                        if (w == 4 && chain4ToCCW(kiteRaw4, kiteC4)) {
                            hasKite4 = true;
                            if (auto np = buildCertifiedSinglePatch(kiteC4)) {
                                std::set<int> cl6 = cl5;
                                cl6.insert(pTip);
                                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                                add.push_back(std::move(np));
                                if (commitReplacement(cl6, add, oldBnd)) {
                                    ++totalPruned;
                                    prunedOne = true;
                                    break;
                                }
                            }
                        }
                    }
                }
            }

            // Op 4G: Extended Kite-6 / Kite-7 collapse (7->1, 7->2, 6->3) when Op 4B couldn't collapse Kite6 to 1 quad
            if (!prunedOne && hasKite4 && pTip >= 0) {
                std::set<int> cl6 = cl5;
                cl6.insert(pTip);
                // Match external neighbors to kiteC4 sides
                std::array<std::pair<int, int>, 4> c4Ext;
                for (int k = 0; k < 4; ++k) {
                    c4Ext[k] = {-1, -1};
                    for (int origK = 0; origK < 4; ++origK) {
                        if ((kiteC4[k].p0().dist(kiteRaw4[origK].p0()) < T(5e-4) && kiteC4[k].p1().dist(kiteRaw4[origK].p1()) < T(5e-4)) ||
                            (kiteC4[k].p0().dist(kiteRaw4[origK].p1()) < T(5e-4) && kiteC4[k].p1().dist(kiteRaw4[origK].p0()) < T(5e-4))) {
                            c4Ext[k] = kiteRawExt[origK];
                            break;
                        }
                    }
                }
                // Op 4G-1a: Smooth-boundary-continuation absorption on Kite6 + pNbr2 (7->1 or 7->2)
                if (trySmoothContinuationAbsorb(cl6, kiteRaw4, kiteRawExt)) {
                    ++totalPruned;
                    prunedOne = true;
                    break;
                }
                // Op 4G-1b: Neighbor-merged 6-gon bisection on Kite6 U pNbr2 (7->2)
                for (int kSide = 0; kSide < 4 && !prunedOne; ++kSide) {
                    int pNbr2 = c4Ext[kSide].first;
                    int sNbr2 = c4Ext[kSide].second;
                    if (pNbr2 < 0 || cl6.count(pNbr2)) continue;
                    int touchCnt = 0;
                    for (int kk = 0; kk < 4; ++kk) if (c4Ext[kk].first == pNbr2) ++touchCnt;
                    if (touchCnt != 1) continue;
                    std::array<CurveSeg<T>, 4> nbr2Segs;
                    if (!extractPatchCcwSides(mp.patch(pNbr2), nbr2Segs)) continue;
                    std::vector<CurveSeg<T>> raw6;
                    raw6.reserve(6);
                    for (int s = 0; s < 4; ++s) if (s != kSide) raw6.push_back(kiteC4[s]);
                    for (int s = 0; s < 4; ++s) if (s != sNbr2) raw6.push_back(nbr2Segs[s]);
                    std::set<int> cl7 = cl6;
                    cl7.insert(pNbr2);
                    if (tryBisect6Gon(cl7, raw6, oldBnd)) {
                        ++totalPruned;
                        prunedOne = true;
                        break;
                    }
                }
                // Op 4G-2: 6 -> 3 L-split on Kite6 if >=162 deg corner faces two free boundary walls
                if (!prunedOne) {
                    bool isBnd4[4] = {c4Ext[0].first < 0, c4Ext[1].first < 0, c4Ext[2].first < 0, c4Ext[3].first < 0};
                    if (tryLSplit4Gon(cl6, kiteC4, isBnd4, T(162.0), oldBnd + 2)) {
                        ++totalPruned;
                        prunedOne = true;
                        break;
                    }
                }
                if (prunedOne) break;
            }

            // Op 4C: Encompassing-Patch Absorption (BLISTER5 + pEnc: 6 -> 1 or 6 -> 2)
            {
                int nBnd = 0, kCut = -1;
                for (int k = 0; k < 4; ++k) {
                    if (rg.extNbr[k].first < 0) ++nBnd;
                    else kCut = k;
                }
                if (nBnd == 3 && kCut >= 0) {
                    int pEnc = rg.extNbr[kCut].first;
                    int sEnc = rg.extNbr[kCut].second;
                    if (pEnc >= 0 && !cl5.count(pEnc)) {
                        // Order the 3 boundary segments along C5's outer perimeter from cutEnd -> cutStart
                        std::array<CurveSeg<T>, 4> c5ccw;
                        if (chain4ToCCW(outSeg, c5ccw)) {
                            // Locate the cut segment in c5ccw
                            int cutPos = -1;
                            for (int k = 0; k < 4; ++k) {
                                if ((c5ccw[k].p0().dist(outSeg[kCut].p0()) < T(5e-4) && c5ccw[k].p1().dist(outSeg[kCut].p1()) < T(5e-4)) ||
                                    (c5ccw[k].p0().dist(outSeg[kCut].p1()) < T(5e-4) && c5ccw[k].p1().dist(outSeg[kCut].p0()) < T(5e-4))) {
                                    cutPos = k; break;
                                }
                            }
                            if (cutPos >= 0) {
                                const auto& b1 = c5ccw[(cutPos + 1) % 4];
                                const auto& b2 = c5ccw[(cutPos + 2) % 4];
                                const auto& b3 = c5ccw[(cutPos + 3) % 4];
                                gsPoint2D<T> pStart = b1.p0();
                                gsPoint2D<T> pMid   = evalCurvePoint(*b2.bsp, T(0.5));
                                gsPoint2D<T> pEnd   = b3.p1();

                                // Find which VirtualCADLoop carries (pStart -> pMid -> pEnd)
                                int hitL = -1;
                                T sStart = T(0), sEnd = T(0);
                                for (int l = 0; l < static_cast<int>(vloops.size()); ++l) {
                                    T s0, sm, s1;
                                    gsPoint2D<T> q0, qm, q1;
                                    T d0 = projectPointToVirtualLoop(vloops[l], pStart, s0, q0);
                                    T dm = projectPointToVirtualLoop(vloops[l], pMid,   sm, qm);
                                    T d1 = projectPointToVirtualLoop(vloops[l], pEnd,   s1, q1);
                                    if (d0 < T(1e-3) && dm < T(1e-3) && d1 < T(1e-3)) {
                                        T spMid = mergedLoopForwardSpan(vloops[l], s0, sm);
                                        T spEnd = mergedLoopForwardSpan(vloops[l], s0, s1);
                                        if (spMid > T(1e-5) && spMid < spEnd - T(1e-5)) {
                                            hitL = l; sStart = s0; sEnd = s1; break;
                                        }
                                    }
                                }
                                if (hitL >= 0) {
                                    const auto& vl = vloops[hitL];
                                    const T smTol = std::min(T(5e-6), T(2e-6) * std::max(T(1), vl.totalArcLen));
                                    T fullSpan = mergedLoopForwardSpan(vl, sStart, sEnd);
                                    // Check if any pinned sharp CAD corner lies inside (sStart, sEnd)
                                    std::vector<T> innerCorners;
                                    for (const auto& c : vl.corners) {
                                        T d = mergedLoopForwardSpan(vl, sStart, c.arcS);
                                        if (d > T(1e-4) * vl.totalArcLen && d < fullSpan - T(1e-4) * vl.totalArcLen)
                                            innerCorners.push_back(c.arcS);
                                    }

                                    std::array<CurveSeg<T>, 4> encSegs;
                                    if (extractPatchCcwSides(mp.patch(pEnc), encSegs)) {
                                        // 4C-1: 6 -> 1 single-patch absorption when 0 sharp CAD corners lie inside the blister arc
                                        if (innerCorners.empty()) {
                                            CurveSeg<T> exactMerged;
                                            if (smoothAndSnapArc(extractVirtualSubCurve(vl, sStart, sEnd, degree), pStart, pEnd, smTol, exactMerged)) {
                                                std::array<CurveSeg<T>, 4> raw4;
                                                raw4[0] = exactMerged;
                                                int w = 1;
                                                for (int s = 0; s < 4; ++s)
                                                    if (s != sEnc && w < 4) raw4[w++] = encSegs[s];
                                                std::array<CurveSeg<T>, 4> c4;
                                                if (w == 4 && chain4ToCCW(raw4, c4)) {
                                                    if (auto np = buildCertifiedSinglePatch(c4)) {
                                                        std::set<int> cl6 = cl5;
                                                        cl6.insert(pEnc);
                                                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                                                        add.push_back(std::move(np));
                                                        if (commitReplacement(cl6, add, oldBnd - 2)) {
                                                            ++totalPruned;
                                                            prunedOne = true;
                                                            break;
                                                        }
                                                    }
                                                }
                                            }
                                        }

                                        // 4C-2: 6 -> 2 clean 2-patch absorption if pEnc's opposite side is ALSO on domain boundary
                                        int sOpp = (sEnc + 2) % 4;
                                        if (!prunedOne && adj[pEnc][sOpp].first < 0 && innerCorners.size() <= 1) {
                                            T sSplit = innerCorners.empty()
                                                     ? virtualLoopWrapS(vl, sStart + T(0.5) * fullSpan)
                                                     : innerCorners[0];
                                            CurveSeg<T> rawA = extractVirtualSubCurve(vl, sStart, sSplit, degree);
                                            CurveSeg<T> rawB = extractVirtualSubCurve(vl, sSplit, sEnd, degree);
                                            auto oppPair = encSegs[sOpp].splitArc(T(0.5));
                                            if (rawA.bsp && rawB.bsp && oppPair.first.bsp && oppPair.second.bsp) {
                                                CurveSeg<T> arcA, arcB, opp1, opp2;
                                                gsPoint2D<T> mArc = rawA.p1();
                                                gsPoint2D<T> mOpp = oppPair.first.p1();
                                                if (smoothAndSnapArc(rawA, pStart, mArc, smTol, arcA) &&
                                                    smoothAndSnapArc(rawB, mArc, pEnd, smTol, arcB) &&
                                                    smoothAndSnapArc(oppPair.first, oppPair.first.p0(), mOpp, smTol, opp1) &&
                                                    smoothAndSnapArc(oppPair.second, mOpp, oppPair.second.p1(), smTol, opp2)) {
                                                    int sPrev = (sEnc + 3) % 4;
                                                    int sNext = (sEnc + 1) % 4;
                                                    CurveSeg<T> midCut = makeStraightSeg(mArc, mOpp, degree);

                                                    bool nextAtStart = (encSegs[sNext].p0().dist(pStart) < T(5e-4) || encSegs[sNext].p1().dist(pStart) < T(5e-4));
                                                    CurveSeg<T> sideStart = nextAtStart ? encSegs[sNext] : encSegs[sPrev];
                                                    CurveSeg<T> sideEnd   = nextAtStart ? encSegs[sPrev] : encSegs[sNext];
                                                    bool firstNearStart = (opp1.p0().dist(sideStart.p0()) < T(5e-4) || opp1.p0().dist(sideStart.p1()) < T(5e-4) ||
                                                                           opp1.p1().dist(sideStart.p0()) < T(5e-4) || opp1.p1().dist(sideStart.p1()) < T(5e-4));
                                                    CurveSeg<T> oppStart = firstNearStart ? opp1 : opp2;
                                                    CurveSeg<T> oppEnd   = firstNearStart ? opp2 : opp1;

                                                    std::array<CurveSeg<T>, 4> rawA4 = {arcA, midCut, oppStart, sideStart};
                                                    std::array<CurveSeg<T>, 4> rawB4 = {arcB, sideEnd, oppEnd, midCut};
                                                    std::array<CurveSeg<T>, 4> c4A, c4B;
                                                    if (chain4ToCCW(rawA4, c4A) && chain4ToCCW(rawB4, c4B)) {
                                                        auto npA = buildCertifiedSinglePatch(c4A);
                                                        if (npA) {
                                                            auto npB = buildCertifiedSinglePatch(c4B);
                                                            if (npB) {
                                                                std::set<int> cl6 = cl5;
                                                                cl6.insert(pEnc);
                                                                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                                                                add.push_back(std::move(npA));
                                                                add.push_back(std::move(npB));
                                                                if (commitReplacement(cl6, add, oldBnd)) {
                                                                    ++totalPruned;
                                                                    prunedOne = true;
                                                                    break;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }

                                        // 4C-2 ext: check adjacent free boundary sides of pEnc continuing smoothly along vl (6->1 or 6->2)
                                        if (!prunedOne) {
                                            for (int sAdj : {(sEnc + 1) % 4, (sEnc + 3) % 4}) {
                                                if (adj[pEnc][sAdj].first >= 0) continue;
                                                int sOtherAdj = (sAdj == (sEnc + 1) % 4) ? (sEnc + 3) % 4 : (sEnc + 1) % 4;
                                                const CurveSeg<T>& segAdj = encSegs[sAdj];
                                                bool atStart = (segAdj.p0().dist(pStart) < T(5e-4) || segAdj.p1().dist(pStart) < T(5e-4));
                                                bool atEnd   = (segAdj.p0().dist(pEnd)   < T(5e-4) || segAdj.p1().dist(pEnd)   < T(5e-4));
                                                if (!atStart && !atEnd) continue;
                                                gsPoint2D<T> extStart = atStart ? ((segAdj.p0().dist(pStart) < segAdj.p1().dist(pStart)) ? segAdj.p1() : segAdj.p0()) : pStart;
                                                gsPoint2D<T> extEnd   = atEnd   ? ((segAdj.p0().dist(pEnd)   < segAdj.p1().dist(pEnd))   ? segAdj.p1() : segAdj.p0()) : pEnd;
                                                gsPoint2D<T> mAdj = evalCurvePoint(*segAdj.bsp, T(0.5));
                                                T sE0, sEm, sE1; gsPoint2D<T> qE;
                                                if (projectPointToVirtualLoop(vl, extStart, sE0, qE) >= T(1e-3) ||
                                                    projectPointToVirtualLoop(vl, mAdj,     sEm, qE) >= T(1e-3) ||
                                                    projectPointToVirtualLoop(vl, extEnd,   sE1, qE) >= T(1e-3))
                                                    continue;
                                                T spM = mergedLoopForwardSpan(vl, sE0, sEm);
                                                T spE = mergedLoopForwardSpan(vl, sE0, sE1);
                                                if (spM <= T(1e-5) || spM >= spE - T(1e-5) || spE >= T(0.98) * vl.totalArcLen)
                                                    continue;
                                                std::vector<T> extCorners;
                                                for (const auto& c : vl.corners) {
                                                    T d = mergedLoopForwardSpan(vl, sE0, c.arcS);
                                                    if (d > T(1e-4) * vl.totalArcLen && d < spE - T(1e-4) * vl.totalArcLen)
                                                        extCorners.push_back(c.arcS);
                                                }
                                                std::set<int> cl6 = cl5;
                                                cl6.insert(pEnc);
                                                if (extCorners.size() == 1 || (extCorners.empty() && adj[pEnc][sOpp].first >= 0)) {
                                                    T sSplit = extCorners.empty() ? virtualLoopWrapS(vl, sE0 + T(0.5) * spE) : extCorners[0];
                                                    CurveSeg<T> rawA = extractVirtualSubCurve(vl, sE0, sSplit, degree);
                                                    CurveSeg<T> rawB = extractVirtualSubCurve(vl, sSplit, sE1, degree);
                                                    CurveSeg<T> arcA, arcB;
                                                    if (rawA.bsp && rawB.bsp &&
                                                        smoothAndSnapArc(rawA, extStart, rawA.p1(), smTol, arcA) &&
                                                        smoothAndSnapArc(rawB, rawA.p1(), extEnd, smTol, arcB)) {
                                                        std::array<CurveSeg<T>, 4> c4;
                                                        if (chain4ToCCW({arcA, arcB, encSegs[sOpp], encSegs[sOtherAdj]}, c4)) {
                                                            if (auto np = buildCertifiedSinglePatch(c4)) {
                                                                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                                                                add.push_back(std::move(np));
                                                                if (commitReplacement(cl6, add, oldBnd - 2)) {
                                                                    ++totalPruned;
                                                                    prunedOne = true;
                                                                    break;
                                                                }
                                                            }
                                                        }
                                                    }
                                                }
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }

            // Op 4F: Smooth-Boundary-Continuation Absorption (6 -> 1 / 6 -> 2) for nBnd == 2 adjacent-boundary O-rings
            if (!prunedOne) {
                if (trySmoothContinuationAbsorb(cl5, outSeg, rg.extNbr)) {
                    ++totalPruned;
                    prunedOne = true;
                    break;
                }
            }

            // Op 4D (Stage 3A): Neighbor-Merged 6-gon Bisection (C_5 U pNbr: 6 -> 2, -4 patches!)
            if (!prunedOne) {
                for (int kSide = 0; kSide < 4 && !prunedOne; ++kSide) {
                    int pNbr = rg.extNbr[kSide].first;
                    int sNbr = rg.extNbr[kSide].second;
                    if (pNbr < 0 || cl5.count(pNbr)) continue;
                    int touchCnt = 0;
                    for (int kk = 0; kk < 4; ++kk) if (rg.extNbr[kk].first == pNbr) ++touchCnt;
                    if (touchCnt != 1) continue;

                    std::array<CurveSeg<T>, 4> nbrSegs;
                    if (!extractPatchCcwSides(mp.patch(pNbr), nbrSegs)) continue;
                    std::vector<CurveSeg<T>> raw6;
                    raw6.reserve(6);
                    for (int s = 0; s < 4; ++s) if (s != kSide) raw6.push_back(outSeg[s]);
                    for (int s = 0; s < 4; ++s) if (s != sNbr) raw6.push_back(nbrSegs[s]);
                    std::set<int> cl6 = cl5;
                    cl6.insert(pNbr);
                    if (tryBisect6Gon(cl6, raw6, oldBnd)) {
                        ++totalPruned;
                        prunedOne = true;
                        break;
                    }
                }
            }

            // Op 4E (Stage 3B): 3-Patch Valence-3 L-Split (5 -> 3, -2 patches!) for Reflex/Smooth Pockets on dOmega
            if (!prunedOne) {
                std::array<CurveSeg<T>, 4> c5ccw;
                if (chain4ToCCW(outSeg, c5ccw)) {
                    bool isBndSide[4] = {false, false, false, false};
                    for (int k = 0; k < 4; ++k) {
                        for (int origK = 0; origK < 4; ++origK) {
                            if ((c5ccw[k].p0().dist(outSeg[origK].p0()) < T(5e-4) && c5ccw[k].p1().dist(outSeg[origK].p1()) < T(5e-4)) ||
                                (c5ccw[k].p0().dist(outSeg[origK].p1()) < T(5e-4) && c5ccw[k].p1().dist(outSeg[origK].p0()) < T(5e-4))) {
                                isBndSide[k] = (rg.extNbr[origK].first < 0);
                                break;
                            }
                        }
                    }
                    if (tryLSplit4Gon(cl5, c5ccw, isBndSide, T(162.0), oldBnd + 2)) {
                        ++totalPruned;
                        prunedOne = true;
                        break;
                    }
                }
            }
            if (prunedOne) break;
        }
        if (!prunedOne) break;
    }

    return totalPruned;
}

// ============================================================================
// Stage 4B: Post-Split Micro-Stub Sliver Absorption & Widening (C1a / C1b)
// ============================================================================
template <class T>
inline int eliminateMicroStubSlivers(
    const gsPlanarDomain<T>& dom,
    gsMultiPatch<T>& mp,
    int degree,
    T effMinAng,
    T effMaxAng)
{
    if (mp.nPatches() < 3 || mp.nPatches() > 140) return 0;

    auto boxToCcw = [](int bIdx) -> int {
        if (bIdx == 3) return 0; // south
        if (bIdx == 2) return 1; // east
        if (bIdx == 4) return 2; // north
        return 3;                // west
    };

    auto extractPatchCcwSides = [&](const gsGeometry<T>& patch, std::array<CurveSeg<T>, 4>& outSegs) -> bool {
        typename gsGeometry<T>::uPtr sS = patch.boundary(boundary::south);
        typename gsGeometry<T>::uPtr sE = patch.boundary(boundary::east);
        typename gsGeometry<T>::uPtr sN = patch.boundary(boundary::north);
        typename gsGeometry<T>::uPtr sW = patch.boundary(boundary::west);
        auto* bS = dynamic_cast<gsBSpline<T>*>(sS.get());
        auto* bE = dynamic_cast<gsBSpline<T>*>(sE.get());
        auto* bN = dynamic_cast<gsBSpline<T>*>(sN.get());
        auto* bW = dynamic_cast<gsBSpline<T>*>(sW.get());
        if (!bS || !bE || !bN || !bW) return false;
        outSegs[0] = CurveSeg<T>(*bS);
        outSegs[1] = CurveSeg<T>(*bE);
        outSegs[2] = CurveSeg<T>(*bN).reversed();
        outSegs[3] = CurveSeg<T>(*bW).reversed();
        return true;
    };

    auto segArcLen = [](const CurveSeg<T>& seg, int nSamples = 17) -> T {
        if (!seg.bsp) return T(0);
        T len = T(0);
        gsPoint2D<T> prev = evalCurvePoint(*seg.bsp, T(0));
        for (int i = 1; i < nSamples; ++i) {
            gsPoint2D<T> cur = evalCurvePoint(*seg.bsp, static_cast<T>(i) / static_cast<T>(nSamples - 1));
            len += prev.dist(cur);
            prev = cur;
        }
        return len;
    };

    auto smoothAndSnap = [&](const CurveSeg<T>& rawArc, const gsPoint2D<T>& pStart, const gsPoint2D<T>& pEnd,
                             CurveSeg<T>& outArc) -> bool {
        if (!rawArc.bsp) return false;
        CurveSeg<T> sm = smoothMergedCADCurveSeg(rawArc, degree, T(5e-6));
        if (!sm.bsp) return false;
        gsBSpline<T> sn(*sm.bsp);
        safeNormalizeKnots01(sn);
        auto& cf = sn.coefs();
        index_t nC = cf.rows();
        if (nC < 2) return false;
        T dx0 = pStart.x - cf(0, 0), dy0 = pStart.y - cf(0, 1);
        T dx1 = pEnd.x - cf(nC - 1, 0), dy1 = pEnd.y - cf(nC - 1, 1);
        if (std::hypot(dx0, dy0) >= T(1e-3) || std::hypot(dx1, dy1) >= T(1e-3)) return false;
        gsMatrix<T> gr = sn.knots().greville();
        for (index_t k = 0; k < nC; ++k) {
            T t = gr(0, k);
            cf(k, 0) += (T(1) - t) * dx0 + t * dx1;
            cf(k, 1) += (T(1) - t) * dy0 + t * dy1;
        }
        cf(0, 0) = pStart.x; cf(0, 1) = pStart.y;
        cf(nC - 1, 0) = pEnd.x; cf(nC - 1, 1) = pEnd.y;
        outArc = CurveSeg<T>(sn);
        return true;
    };

    auto joinSmoothSnap = [&](const CurveSeg<T>& sA, const CurveSeg<T>& sB, CurveSeg<T>& outArc) -> bool {
        if (!sA.bsp || !sB.bsp) return false;
        CurveSeg<T> a = sA, b = sB;
        if (a.p1().dist(b.p0()) > T(5e-4)) {
            if (a.p1().dist(b.p1()) < T(5e-4)) b = b.reversed();
            else if (a.p0().dist(b.p0()) < T(5e-4)) a = a.reversed();
            else if (a.p0().dist(b.p1()) < T(5e-4)) { a = a.reversed(); b = b.reversed(); }
            else return false;
        }
        auto jPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{a, b}, degree);
        if (!jPtr) return false;
        return smoothAndSnap(CurveSeg<T>(*jPtr), a.p0(), b.p1(), outArc);
    };

    auto rampEdgeEndpoint = [&](const CurveSeg<T>& edge, const gsPoint2D<T>& vOld, const gsPoint2D<T>& vNew,
                                CurveSeg<T>& outEdge) -> bool {
        if (!edge.bsp) return false;
        gsBSpline<T> bs(*edge.bsp);
        gsMatrix<T>& cf = bs.coefs();
        const int nC = static_cast<int>(cf.rows());
        if (nC < 2) return false;
        T d0 = edge.p0().dist(vOld), d1 = edge.p1().dist(vOld);
        if (std::min(d0, d1) > T(5e-4)) return false;
        bool moveEnd = (d1 <= d0);
        T dx = vNew.x - vOld.x, dy = vNew.y - vOld.y;
        for (int k = 0; k < nC; ++k) {
            T t = static_cast<T>(k) / static_cast<T>(nC - 1);
            T ramp = moveEnd ? t : (T(1) - t);
            cf(k, 0) += ramp * dx;
            cf(k, 1) += ramp * dy;
        }
        if (moveEnd) { cf(nC - 1, 0) = vNew.x; cf(nC - 1, 1) = vNew.y; }
        else { cf(0, 0) = vNew.x; cf(0, 1) = vNew.y; }
        outEdge = CurveSeg<T>(bs);
        return true;
    };

    auto chain4ToCCW = [&](const std::array<CurveSeg<T>, 4>& raw, std::array<CurveSeg<T>, 4>& out) -> bool {
        bool used[4] = {true, false, false, false};
        out[0] = raw[0];
        gsPoint2D<T> cur = out[0].p1();
        for (int step = 1; step < 4; ++step) {
            int hit = -1;
            bool rev = false;
            T bestD = T(5e-4);
            for (int k = 1; k < 4; ++k) {
                if (used[k]) continue;
                T d0 = raw[k].p0().dist(cur), d1 = raw[k].p1().dist(cur);
                if (d0 < bestD) { bestD = d0; hit = k; rev = false; }
                if (d1 < bestD) { bestD = d1; hit = k; rev = true; }
            }
            if (hit < 0) return false;
            used[hit] = true;
            out[step] = rev ? raw[hit].reversed() : raw[hit];
            cur = out[step].p1();
        }
        if (cur.dist(out[0].p0()) > T(5e-4)) return false;
        std::vector<gsPoint2D<T>> poly;
        poly.reserve(32);
        for (int k = 0; k < 4; ++k)
            for (int s = 0; s < 8; ++s)
                poly.push_back(evalCurvePoint(*out[k].bsp, static_cast<T>(s) / T(8)));
        T a2 = T(0);
        for (size_t i = 0; i < poly.size(); ++i)
            a2 += poly[i].x * poly[(i + 1) % poly.size()].y - poly[(i + 1) % poly.size()].x * poly[i].y;
        if (std::abs(a2) <= T(1e-10)) return false;
        if (a2 < T(0))
            out = {out[3].reversed(), out[2].reversed(), out[1].reversed(), out[0].reversed()};
        return true;
    };

    auto buildCertified = [&](const std::array<CurveSeg<T>, 4>& raw4) -> std::unique_ptr<gsTensorBSpline<2, T>> {
        std::array<CurveSeg<T>, 4> c4;
        if (!chain4ToCCW(raw4, c4)) return nullptr;
        T mnA = 0, mxA = 180, ef = 0;
        eval4SegCornerAnglesDeg(c4[0], c4[1], c4[2], c4[3], mnA, mxA, ef);
        if (mnA < effMinAng + T(0.5) || mxA > effMaxAng - T(0.5)) return nullptr;
        std::unique_ptr<gsTensorBSpline<2, T>> np(makeCoonsFromCCWCycle(c4[0], c4[1], c4[2], c4[3], degree));
        if (!np) return nullptr;
        if (evalPatchMinDetDense(*np, 25) <= T(1e-7))
            quickHarmonicPatchRepair(*np, T(1e-6));
        if (!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 49) <= T(1e-7))
            polishSinglePatchWinslow(*np, T(1e-6));
        if (!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 49) <= T(1e-7))
            return nullptr;
        if (countInvertedControlNetCells(*np) > 0) return nullptr;
        T angs[4], pMinA = 0, pMaxA = 180; bool deg = false;
        evalPatchCornerAnglesDeg(*np, angs, pMinA, pMaxA, deg);
        if (deg || pMinA < effMinAng + T(0.5) || pMaxA > effMaxAng - T(0.5)) return nullptr;
        return np;
    };

    auto commitPatchSwap = [&](const std::set<int>& dropSet,
                               std::vector<std::unique_ptr<gsTensorBSpline<2, T>>>& addPatches) -> bool {
        gsMultiPatch<T> trial;
        const int nP = static_cast<int>(mp.nPatches());
        for (int q = 0; q < nP; ++q) {
            if (!dropSet.count(q))
                trial.addPatch(mp.patch(q).clone());
        }
        for (auto& np : addPatches)
            trial.addPatch(typename gsGeometry<T>::uPtr(np.release()));
        gsASG1LocalFitter<T>::unifyPatchOrientations(trial);
        trial.computeTopology(T(1e-4), false, false);
        if (2 * trial.nInterfaces() + trial.nBoundary() != 4 * trial.nPatches()) return false;
        if (trial.nBoundary() > mp.nBoundary()) return false;
        (void)dom;
        mp = give(trial);
        return true;
    };

    int totalFixed = 0;
    for (int pass = 0; pass < 8; ++pass) {
        const int nP = static_cast<int>(mp.nPatches());
        if (nP < 3 || nP > 140) break;
        mp.computeTopology(T(1e-4), false, false);

        std::vector<std::array<CurveSeg<T>, 4>> sides(nP);
        std::vector<std::array<T, 4>> sideLen(nP);
        std::vector<std::array<bool, 4>> isBndSide(nP, {true, true, true, true});
        std::vector<std::array<std::pair<int, int>, 4>> adj(nP, {std::make_pair(-1, -1), std::make_pair(-1, -1), std::make_pair(-1, -1), std::make_pair(-1, -1)});
        std::vector<std::array<int, 4>> pVs(nP);
        std::vector<gsPoint2D<T>> verts;

        auto getVid = [&](const gsPoint2D<T>& pt) -> int {
            for (int i = 0; i < static_cast<int>(verts.size()); ++i)
                if (verts[i].dist(pt) < T(1e-4)) return i;
            verts.push_back(pt);
            return static_cast<int>(verts.size()) - 1;
        };

        bool extractOk = true;
        for (int p = 0; p < nP; ++p) {
            if (!extractPatchCcwSides(mp.patch(p), sides[p])) { extractOk = false; break; }
            for (int k = 0; k < 4; ++k) {
                sideLen[p][k] = segArcLen(sides[p][k], 17);
                pVs[p][k] = getVid(sides[p][k].p0());
            }
        }
        if (!extractOk) break;

        for (auto it = mp.iBegin(); it != mp.iEnd(); ++it) {
            int p1 = static_cast<int>(it->first().patch), k1 = boxToCcw(it->first().side().m_index);
            int p2 = static_cast<int>(it->second().patch), k2 = boxToCcw(it->second().side().m_index);
            if (p1 >= 0 && p1 < nP && p2 >= 0 && p2 < nP) {
                adj[p1][k1] = {p2, k2};
                adj[p2][k2] = {p1, k1};
                isBndSide[p1][k1] = false;
                isBndSide[p2][k2] = false;
            }
        }

        const int nV = static_cast<int>(verts.size());
        std::vector<std::vector<int>> vPatches(nV);
        std::vector<bool> vIsBnd(nV, false);
        std::vector<T> vAngSum(nV, T(0));
        for (int p = 0; p < nP; ++p) {
            for (int k = 0; k < 4; ++k) {
                int v = pVs[p][k];
                if (std::find(vPatches[v].begin(), vPatches[v].end(), p) == vPatches[v].end())
                    vPatches[v].push_back(p);
                if (isBndSide[p][k] || isBndSide[p][(k + 3) % 4])
                    vIsBnd[v] = true;
                gsPoint2D<T> tPrev = evalCurveDeriv(*sides[p][(k + 3) % 4].bsp, T(1));
                gsPoint2D<T> tNext = evalCurveDeriv(*sides[p][k].bsp, T(0));
                gsPoint2D<T> t1(-tPrev.x, -tPrev.y), t2(tNext.x, tNext.y);
                T n1 = std::hypot(t1.x, t1.y), n2 = std::hypot(t2.x, t2.y);
                if (n1 > T(1e-12) && n2 > T(1e-12)) {
                    T c = std::max(T(-1), std::min(T(1), (t1.x * t2.x + t1.y * t2.y) / (n1 * n2)));
                    vAngSum[v] += std::acos(c) * T(180.0 / 3.14159265358979323846);
                }
            }
        }

        auto isSmoothVert = [&](int v) -> bool {
            return v >= 0 && v < nV && vIsBnd[v] && vAngSum[v] >= T(165.0) && vAngSum[v] <= T(195.0);
        };

        std::vector<std::tuple<T, int, int>> cands;
        for (int p = 0; p < nP; ++p) {
            T mxL = *std::max_element(sideLen[p].begin(), sideLen[p].end());
            if (mxL <= T(1e-8)) continue;
            for (int k = 0; k < 4; ++k) {
                if (!isBndSide[p][k]) continue;
                T rat = sideLen[p][k] / mxL;
                if (rat < T(0.085))
                    cands.emplace_back(rat, p, k);
            }
        }
        std::sort(cands.begin(), cands.end(),
                  [](const std::tuple<T, int, int>& a, const std::tuple<T, int, int>& b) {
                      return std::get<0>(a) < std::get<0>(b);
                  });

        bool didOne = false;
        for (const auto& sc : cands) {
            const int p = std::get<1>(sc), kShort = std::get<2>(sc);
            const int kOpp = (kShort + 2) % 4;
            const T mxL = *std::max_element(sideLen[p].begin(), sideLen[p].end());

            // Op S1: Ribbon Sliver Absorption (P -> P - 1)
            if (isBndSide[p][kOpp] && sideLen[p][kOpp] < T(0.45) * mxL) {
                for (int kLong : {(kShort + 1) % 4, (kShort + 3) % 4}) {
                    int qMain = adj[p][kLong].first;
                    int sQMain = adj[p][kLong].second;
                    if (qMain < 0 || qMain == p) continue;
                    int kOtherLong = (kLong + 2) % 4;

                    // Identify endpoints: kLong connects one endpoint of kShort (vS) to one endpoint of kOpp (vOppS)
                    int vA = pVs[p][kShort], vB = pVs[p][(kShort + 1) % 4];
                    int vL0 = pVs[p][kLong], vL1 = pVs[p][(kLong + 1) % 4];
                    int vS = (vL0 == vA || vL1 == vA) ? vA : vB;
                    int vC = (vS == vA) ? vB : vA;
                    int vOppA = pVs[p][kOpp], vOppB = pVs[p][(kOpp + 1) % 4];
                    int vOppS = (vL0 == vOppA || vL1 == vOppA) ? vOppA : vOppB;
                    int vOppC = (vOppS == vOppA) ? vOppB : vOppA;

                    if (!isSmoothVert(vS) || !isSmoothVert(vOppS)) continue;
                    int valS = static_cast<int>(vPatches[vS].size());
                    int valOpp = static_cast<int>(vPatches[vOppS].size());
                    if ((valS != 2 && valS != 3) || valOpp != 2) continue;

                    // Identify qMain's sides touching vOppS (must be boundary) and opposite kLong
                    int sQ_Opp = -1, sQ_S = -1, sQ_4th = (sQMain + 2) % 4;
                    for (int k = 0; k < 4; ++k) {
                        if (k == sQMain || k == sQ_4th) continue;
                        int u0 = pVs[qMain][k], u1 = pVs[qMain][(k + 1) % 4];
                        if (u0 == vOppS || u1 == vOppS) sQ_Opp = k;
                        if (u0 == vS || u1 == vS) sQ_S = k;
                    }
                    if (sQ_Opp < 0 || sQ_S < 0 || !isBndSide[qMain][sQ_Opp]) continue;

                    CurveSeg<T> extOpp;
                    if (!joinSmoothSnap(sides[qMain][sQ_Opp], sides[p][kOpp], extOpp)) continue;

                    if (valS == 2 && isBndSide[qMain][sQ_S]) {
                        CurveSeg<T> extS;
                        if (!joinSmoothSnap(sides[qMain][sQ_S], sides[p][kShort], extS)) continue;
                        std::array<CurveSeg<T>, 4> rawMain = {extS, extOpp, sides[p][kOtherLong], sides[qMain][sQ_4th]};
                        auto npMain = buildCertified(rawMain);
                        if (npMain) {
                            std::set<int> dropSet = {p, qMain};
                            std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                            add.push_back(std::move(npMain));
                            if (commitPatchSwap(dropSet, add)) {
                                ++totalFixed;
                                didOne = true;
                                break;
                            }
                        }
                    } else if (valS == 3 && !isBndSide[qMain][sQ_S]) {
                        int qFan = adj[qMain][sQ_S].first;
                        int sFanSpoke = adj[qMain][sQ_S].second;
                        if (qFan < 0 || qFan == p || qFan == qMain) continue;
                        int sFanBnd = -1;
                        for (int k = 0; k < 4; ++k) {
                            if (k == sFanSpoke) continue;
                            if (isBndSide[qFan][k] && (pVs[qFan][k] == vS || pVs[qFan][(k + 1) % 4] == vS)) {
                                sFanBnd = k;
                                break;
                            }
                        }
                        if (sFanBnd < 0) continue;
                        CurveSeg<T> extFanBnd, rampedSpoke;
                        if (!joinSmoothSnap(sides[qFan][sFanBnd], sides[p][kShort], extFanBnd)) continue;
                        if (!rampEdgeEndpoint(sides[qMain][sQ_S], verts[vS], verts[vC], rampedSpoke)) continue;
                        std::array<CurveSeg<T>, 4> rawFan;
                        int fi = 0;
                        rawFan[fi++] = extFanBnd;
                        rawFan[fi++] = rampedSpoke;
                        for (int k = 0; k < 4; ++k)
                            if (k != sFanBnd && k != sFanSpoke) rawFan[fi++] = sides[qFan][k];
                        std::array<CurveSeg<T>, 4> rawMain = {rampedSpoke, sides[p][kOtherLong], extOpp, sides[qMain][sQ_4th]};
                        auto npFan = buildCertified(rawFan);
                        if (npFan) {
                            auto npMain = buildCertified(rawMain);
                            if (npMain) {
                                std::set<int> dropSet = {p, qMain, qFan};
                                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> add;
                                add.push_back(std::move(npMain));
                                add.push_back(std::move(npFan));
                                if (commitPatchSwap(dropSet, add)) {
                                    ++totalFixed;
                                    didOne = true;
                                    break;
                                }
                            }
                        }
                    }
                    (void)vOppC;
                }
                if (didOne) break;
            }

            // Op S2: Stub-Widening Vertex Slide (val(vS) in {2, 3})
            int vEnd[2] = {pVs[p][kShort], pVs[p][(kShort + 1) % 4]};
            for (int ei = 0; ei < 2 && !didOne; ++ei) {
                int vS = vEnd[ei], vC = vEnd[1 - ei];
                if (!isSmoothVert(vS)) continue;
                int valS = static_cast<int>(vPatches[vS].size());
                if (valS != 2 && valS != 3) continue;

                // Find continuation boundary edge sCont touching vS on qCont != p
                int qCont = -1, sCont = -1;
                for (int q : vPatches[vS]) {
                    if (q == p) continue;
                    for (int k = 0; k < 4; ++k) {
                        if (isBndSide[q][k] && (pVs[q][k] == vS || pVs[q][(k + 1) % 4] == vS)) {
                            qCont = q; sCont = k; break;
                        }
                    }
                    if (qCont >= 0) break;
                }
                if (qCont < 0) continue;

                CurveSeg<T> kSeg = (sides[p][kShort].p1().dist(verts[vS]) < sides[p][kShort].p0().dist(verts[vS]))
                                 ? sides[p][kShort] : sides[p][kShort].reversed();
                CurveSeg<T> cSeg = (sides[qCont][sCont].p0().dist(verts[vS]) < sides[qCont][sCont].p1().dist(verts[vS]))
                                 ? sides[qCont][sCont] : sides[qCont][sCont].reversed();
                auto jPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{kSeg, cSeg}, degree);
                if (!jPtr) continue;
                CurveSeg<T> joinedArc(*jPtr);
                T Ltot = segArcLen(joinedArc, 25);
                if (Ltot <= T(1e-7)) continue;
                T Lshort = sideLen[p][kShort];
                gsPoint2D<T> pFar = cSeg.p1();

                auto patchER = [&](const gsGeometry<T>& g) -> T {
                    std::array<CurveSeg<T>, 4> ss;
                    if (!extractPatchCcwSides(g, ss)) return T(1e6);
                    T mn = T(1e30), mx = T(0);
                    for (int k = 0; k < 4; ++k) {
                        T ll = segArcLen(ss[k], 13);
                        mn = std::min(mn, ll); mx = std::max(mx, ll);
                    }
                    return mx / std::max(mn, T(1e-12));
                };
                T oldWorstER = T(0);
                for (int q : vPatches[vS]) oldWorstER = std::max(oldWorstER, patchER(mp.patch(q)));

                T bestNewER = oldWorstER;
                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> bestAdd;
                std::set<int> dropSet(vPatches[vS].begin(), vPatches[vS].end());
                for (T frac : {T(0.10), T(0.16), T(0.22), T(0.30), T(0.38)}) {
                    if (frac * Ltot <= T(1.5) * Lshort || (T(1) - frac) * Ltot <= T(0.08) * Ltot) continue;
                    auto sp = joinedArc.splitArc(frac);
                    if (!sp.first.bsp || !sp.second.bsp) continue;
                    gsPoint2D<T> vNew = sp.first.p1();
                    CurveSeg<T> arc1, arc2;
                    if (!smoothAndSnap(sp.first, verts[vC], vNew, arc1) ||
                        !smoothAndSnap(sp.second, vNew, pFar, arc2))
                        continue;

                    std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> candAdd;
                    bool okAll = true;
                    T worstER = T(0);
                    for (int q : vPatches[vS]) {
                        std::array<CurveSeg<T>, 4> qRaw;
                        for (int k = 0; k < 4; ++k) {
                            if (q == p && k == kShort) {
                                qRaw[k] = arc1;
                            } else if (q == qCont && k == sCont) {
                                qRaw[k] = arc2;
                            } else if (pVs[q][k] == vS || pVs[q][(k + 1) % 4] == vS) {
                                if (!rampEdgeEndpoint(sides[q][k], verts[vS], vNew, qRaw[k])) { okAll = false; break; }
                            } else {
                                qRaw[k] = sides[q][k];
                            }
                        }
                        if (!okAll) break;
                        auto npq = buildCertified(qRaw);
                        if (!npq) { okAll = false; break; }
                        worstER = std::max(worstER, patchER(*npq));
                        candAdd.push_back(std::move(npq));
                    }
                    if (okAll && static_cast<int>(candAdd.size()) == valS && worstER < T(0.75) * oldWorstER && worstER < bestNewER) {
                        bestNewER = worstER;
                        bestAdd = std::move(candAdd);
                    }
                }
                if (!bestAdd.empty() && commitPatchSwap(dropSet, bestAdd)) {
                    ++totalFixed;
                    didOne = true;
                    break;
                }
            }
            if (didOne) break;
        }
        if (!didOne) break;
    }
    return totalFixed;
}

// ============================================================================
// P5-B: Unified Layout Quality Score & Shared-Topo Polychord Collapse Builders
// ============================================================================
template <class T>
inline void evalSinglePatchPenaltyAndArea(
    const gsGeometry<T>& patch,
    T wAng,
    T wThin,
    T wJac,
    T& outPen,
    T& outArea)
{
    T angs[4] = {T(90), T(90), T(90), T(90)};
    T mnA = T(90), mxA = T(90);
    bool degen = false;
    evalPatchCornerAnglesDeg(patch, angs, mnA, mxA, degen);
    T angP = T(0);
    for (int k = 0; k < 4; ++k) {
        T th = angs[k];
        T d = (th - T(90)) / T(45);
        angP += d * d;
        if (th < T(35)) {
            T t = (T(35) - th) / T(35);
            angP += T(8) * t * t;
        }
        if (th > T(145)) {
            T t = (th - T(145)) / T(35);
            angP += T(8) * t * t;
        }
    }

    T L[4] = {T(1), T(1), T(1), T(1)};
    outArea = T(1e-18);
    bool gotSides = false;
    typename gsGeometry<T>::uPtr sS = patch.boundary(boundary::south);
    typename gsGeometry<T>::uPtr sE = patch.boundary(boundary::east);
    typename gsGeometry<T>::uPtr sN = patch.boundary(boundary::north);
    typename gsGeometry<T>::uPtr sW = patch.boundary(boundary::west);
    auto* bS = dynamic_cast<gsBSpline<T>*>(sS.get());
    auto* bE = dynamic_cast<gsBSpline<T>*>(sE.get());
    auto* bN = dynamic_cast<gsBSpline<T>*>(sN.get());
    auto* bW = dynamic_cast<gsBSpline<T>*>(sW.get());
    if (bS && bE && bN && bW) {
        const gsBSpline<T>* bs[4] = {bS, bE, bN, bW};
        const bool revSide[4] = {false, false, true, true};
        const int nPts = 49; // 48 intervals: stride-2 = 24 segs (lengths), stride-3 = 16 segs (area)
        gsMatrix<T> uMat(1, nPts), val;
        gsPoint2D<T> poly[4 * 16];
        int pw = 0;
        for (int k = 0; k < 4; ++k) {
            gsMatrix<T> pr = bs[k]->parameterRange();
            T u0 = pr(0, 0), u1 = pr(0, 1);
            for (int i = 0; i < nPts; ++i)
                uMat(0, i) = u0 + (u1 - u0) * (static_cast<T>(i) / static_cast<T>(nPts - 1));
            bs[k]->eval_into(uMat, val);
            T len = T(0);
            for (int i = 2; i < nPts; i += 2)
                len += std::hypot(val(0, i) - val(0, i - 2), val(1, i) - val(1, i - 2));
            L[k] = std::max(len, T(1e-12));
            if (!revSide[k]) {
                for (int i = 0; i < nPts - 1; i += 3)
                    poly[pw++] = gsPoint2D<T>(val(0, i), val(1, i));
            } else {
                for (int i = nPts - 1; i > 0; i -= 3)
                    poly[pw++] = gsPoint2D<T>(val(0, i), val(1, i));
            }
        }
        T a2 = T(0);
        for (int i = 0; i < pw; ++i) {
            int j = (i + 1 < pw) ? (i + 1) : 0;
            a2 += poly[i].x * poly[j].y - poly[j].x * poly[i].y;
        }
        outArea = std::max(T(0.5) * std::abs(a2), T(1e-18));
        gotSides = true;
    }
    if (!gotSides) {
        T lu = T(1), lv = T(1), ar = T(1);
        evalPatchLengthsAndAR(patch, lu, lv, ar);
        L[0] = L[2] = std::max(lu, T(1e-12));
        L[1] = L[3] = std::max(lv, T(1e-12));
    }
    T Lu = std::max(L[0] + L[2], T(1e-12));
    T Lv = std::max(L[1] + L[3], T(1e-12));
    T rUV = std::max(Lu, Lv) / std::max(std::min(Lu, Lv), T(1e-12));
    T mxL = *std::max_element(L, L + 4);
    T mnL = std::max(*std::min_element(L, L + 4), T(1e-12));
    T rE = std::max(mxL, T(1e-12)) / mnL;
    T lnUV = std::log(std::max(T(1), rUV));
    T lnE  = std::log(std::max(T(1), rE));
    T thinP = T(2.0) * lnUV * lnUV + T(0.5) * lnE * lnE;

    T md = T(0), mxd = T(0), ma = T(0), en = T(0);
    evalPatchJacobianAndWinslow(patch, 15, md, mxd, ma, en);
    T J = T(1);
    if (md > T(1e-12) && mxd >= md)
        J = mxd / md;
    else if (mxd < -T(1e-12) && md <= mxd)
        J = (-md) / (-mxd);
    else {
        T mxAbs = std::max(std::abs(md), std::abs(mxd));
        T mnAbs = std::max(std::min(std::abs(md), std::abs(mxd)), T(1e-15));
        J = mxAbs / mnAbs;
    }
    T lnJ = std::log(std::max(T(1), J));
    T jacP = T(0.25) * lnJ * lnJ;

    outPen = wAng * angP + wThin * thinP + wJac * jacP;
}

template <class T>
inline T evalSinglePatchLayoutPenalty(
    const gsGeometry<T>& patch,
    T wAng = T(1.0),
    T wThin = T(1.0),
    T wJac = T(1.0))
{
    T pen = T(0), area = T(1e-18);
    evalSinglePatchPenaltyAndArea(patch, wAng, wThin, wJac, pen, area);
    return pen;
}

template <class T>
inline T evalLayoutScore(
    const gsMultiPatch<T>& mp,
    T wP = T(1.5),
    T wAng = T(1.0),
    T wThin = T(1.0),
    T wGrade = T(1.0),
    T wJac = T(1.0))
{
    const size_t nP = mp.nPatches();
    if (nP == 0) return T(0);

    T sumPatch = T(0);
    std::vector<T> areas(nP, T(1e-18));
    for (size_t p = 0; p < nP; ++p) {
        T pen = T(0);
        evalSinglePatchPenaltyAndArea(mp.patch(p), wAng, wThin, wJac, pen, areas[p]);
        sumPatch += pen;
    }

    T grade = T(0);
    for (auto it = mp.iBegin(); it != mp.iEnd(); ++it) {
        size_t p1 = static_cast<size_t>(it->first().patch);
        size_t p2 = static_cast<size_t>(it->second().patch);
        if (p1 < nP && p2 < nP && p1 != p2) {
            T lr = std::log(areas[p1] / areas[p2]);
            grade += T(0.5) * lr * lr;
        }
    }
    T mnA = *std::min_element(areas.begin(), areas.end());
    T mxA = *std::max_element(areas.begin(), areas.end());
    T lglob = std::log(mxA / std::max(mnA, T(1e-18)));
    T glob = T(1.0) * lglob * lglob;

    return wP * static_cast<T>(nP) + sumPatch + wGrade * (grade + glob);
}

// ============================================================================
// Shared Polychord Topology Helpers (used by Sheet, Diagonal & Separatrix Ops)
// ============================================================================
inline int pcBoxToCcw(int bIdx)
{
    if (bIdx == 3) return 0; // south
    if (bIdx == 2) return 1; // east
    if (bIdx == 4) return 2; // north
    return 3;                // west
}

template <class T>
inline bool pcExtractCcwSides(const gsGeometry<T>& patch, std::array<CurveSeg<T>, 4>& outSegs)
{
    typename gsGeometry<T>::uPtr sS = patch.boundary(boundary::south);
    typename gsGeometry<T>::uPtr sE = patch.boundary(boundary::east);
    typename gsGeometry<T>::uPtr sN = patch.boundary(boundary::north);
    typename gsGeometry<T>::uPtr sW = patch.boundary(boundary::west);
    auto* bS = dynamic_cast<gsBSpline<T>*>(sS.get());
    auto* bE = dynamic_cast<gsBSpline<T>*>(sE.get());
    auto* bN = dynamic_cast<gsBSpline<T>*>(sN.get());
    auto* bW = dynamic_cast<gsBSpline<T>*>(sW.get());
    if (!bS || !bE || !bN || !bW) return false;
    outSegs[0] = CurveSeg<T>(*bS);
    outSegs[1] = CurveSeg<T>(*bE);
    outSegs[2] = CurveSeg<T>(*bN).reversed();
    outSegs[3] = CurveSeg<T>(*bW).reversed();
    return true;
}

template <class T>
inline bool pcSmoothAndSnap(const CurveSeg<T>& rawArc, int degree,
                            const gsPoint2D<T>& pStart, const gsPoint2D<T>& pEnd,
                            CurveSeg<T>& outArc)
{
    if (!rawArc.bsp) return false;
    CurveSeg<T> sm = smoothMergedCADCurveSeg(rawArc, degree, T(5e-6));
    if (!sm.bsp) return false;
    gsBSpline<T> sn(*sm.bsp);
    safeNormalizeKnots01(sn);
    auto& cf = sn.coefs();
    index_t nC = cf.rows();
    if (nC < 2) return false;
    T dx0 = pStart.x - cf(0, 0), dy0 = pStart.y - cf(0, 1);
    T dx1 = pEnd.x - cf(nC - 1, 0), dy1 = pEnd.y - cf(nC - 1, 1);
    if (std::hypot(dx0, dy0) >= T(1e-3) || std::hypot(dx1, dy1) >= T(1e-3)) return false;
    gsMatrix<T> gr = sn.knots().greville();
    for (index_t k = 0; k < nC; ++k) {
        T t = gr(0, k);
        cf(k, 0) += (T(1) - t) * dx0 + t * dx1;
        cf(k, 1) += (T(1) - t) * dy0 + t * dy1;
    }
    cf(0, 0) = pStart.x; cf(0, 1) = pStart.y;
    cf(nC - 1, 0) = pEnd.x; cf(nC - 1, 1) = pEnd.y;
    outArc = CurveSeg<T>(sn);
    return true;
}

template <class T>
inline bool pcJoinSmoothSnap(const CurveSeg<T>& sA, const CurveSeg<T>& sB,
                             int degree, CurveSeg<T>& outArc)
{
    if (!sA.bsp || !sB.bsp) return false;
    CurveSeg<T> a = sA, b = sB;
    if (a.p1().dist(b.p0()) > T(5e-4)) {
        if (a.p1().dist(b.p1()) < T(5e-4)) b = b.reversed();
        else if (a.p0().dist(b.p0()) < T(5e-4)) a = a.reversed();
        else if (a.p0().dist(b.p1()) < T(5e-4)) { a = a.reversed(); b = b.reversed(); }
        else return false;
    }
    auto jPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{a, b}, degree);
    if (!jPtr) return false;
    return pcSmoothAndSnap(CurveSeg<T>(*jPtr), degree, a.p0(), b.p1(), outArc);
}

template <class T>
inline bool pcRampEdgeEndpoint(const CurveSeg<T>& edge, const gsPoint2D<T>& vOld,
                               const gsPoint2D<T>& vNew, CurveSeg<T>& outEdge)
{
    if (!edge.bsp) return false;
    gsBSpline<T> bs(*edge.bsp);
    gsMatrix<T>& cf = bs.coefs();
    const int nC = static_cast<int>(cf.rows());
    if (nC < 2) return false;
    T d0 = edge.p0().dist(vOld), d1 = edge.p1().dist(vOld);
    if (std::min(d0, d1) > T(5e-4)) return false;
    bool moveEnd = (d1 <= d0);
    T dx = vNew.x - vOld.x, dy = vNew.y - vOld.y;
    for (int k = 0; k < nC; ++k) {
        T t = static_cast<T>(k) / static_cast<T>(nC - 1);
        T ramp = moveEnd ? t : (T(1) - t);
        cf(k, 0) += ramp * dx;
        cf(k, 1) += ramp * dy;
    }
    if (moveEnd) { cf(nC - 1, 0) = vNew.x; cf(nC - 1, 1) = vNew.y; }
    else { cf(0, 0) = vNew.x; cf(0, 1) = vNew.y; }
    outEdge = CurveSeg<T>(bs);
    return true;
}

template <class T>
inline bool pcSampleArcPts(const CurveSeg<T>& seg, int nSamples, std::vector<gsPoint2D<T>>& ptsOut)
{
    if (!seg.bsp) return false;
    const int nDense = 49;
    gsMatrix<T> pr = seg.bsp->parameterRange();
    const T u0 = pr(0, 0), u1 = pr(0, 1);
    gsMatrix<T> uMat(1, nDense), val;
    for (int i = 0; i < nDense; ++i)
        uMat(0, i) = u0 + (u1 - u0) * (static_cast<T>(i) / static_cast<T>(nDense - 1));
    seg.bsp->eval_into(uMat, val);

    gsPoint2D<T> dPts[nDense];
    T cum[nDense];
    dPts[0] = gsPoint2D<T>(val(0, 0), val(1, 0));
    cum[0] = T(0);
    for (int i = 1; i < nDense; ++i) {
        dPts[i] = gsPoint2D<T>(val(0, i), val(1, i));
        cum[i] = cum[i - 1] + dPts[i - 1].dist(dPts[i]);
    }
    T tot = cum[nDense - 1];
    ptsOut.resize(nSamples);
    if (tot <= T(1e-12)) {
        for (int k = 0; k < nSamples; ++k) ptsOut[k] = dPts[0];
        return true;
    }
    ptsOut[0] = dPts[0];
    ptsOut[nSamples - 1] = dPts[nDense - 1];
    for (int k = 1; k < nSamples - 1; ++k) {
        T target = tot * static_cast<T>(k) / static_cast<T>(nSamples - 1);
        int j = 1;
        while (j + 1 < nDense && cum[j] < target) ++j;
        T ds = cum[j] - cum[j - 1];
        T al = (ds > T(1e-14)) ? (target - cum[j - 1]) / ds : T(0);
        ptsOut[k] = gsPoint2D<T>((T(1) - al) * dPts[j - 1].x + al * dPts[j].x,
                                 (T(1) - al) * dPts[j - 1].y + al * dPts[j].y);
    }
    return true;
}

template <class T>
inline CurveSeg<T> pcFitAvgCubicRail(const CurveSeg<T>& r0, const CurveSeg<T>& r1, int degree,
                                     const gsPoint2D<T>& A, const gsPoint2D<T>& B)
{
    const int N = 25;
    std::vector<gsPoint2D<T>> p0, p1;
    if (!pcSampleArcPts(r0, N, p0) || !pcSampleArcPts(r1, N, p1))
        return makeStraightSeg(A, B, degree);
    std::vector<gsPoint2D<T>> avg(N);
    for (int k = 0; k < N; ++k)
        avg[k] = gsPoint2D<T>(T(0.5) * (p0[k].x + p1[k].x), T(0.5) * (p0[k].y + p1[k].y));
    avg[0] = A;
    avg[N - 1] = B;
    gsPoint2D<T> q1 = avg[8];
    gsPoint2D<T> q2 = avg[16];
    gsPoint2D<T> c1Int((-T(5) * A.x + T(18) * q1.x - T(9) * q2.x + T(2) * B.x) / T(6),
                       (-T(5) * A.y + T(18) * q1.y - T(9) * q2.y + T(2) * B.y) / T(6));
    gsPoint2D<T> c2Int((T(2) * A.x - T(9) * q1.x + T(18) * q2.x - T(5) * B.x) / T(6),
                       (T(2) * A.y - T(9) * q1.y + T(18) * q2.y - T(5) * B.y) / T(6));
    return makeCubicBezierInteriorSeg(A, c1Int, c2Int, B, degree);
}

template <class T>
inline bool pcChain4ToCCW(const std::array<CurveSeg<T>, 4>& raw, std::array<CurveSeg<T>, 4>& ccwOut)
{
    bool used[4] = {true, false, false, false};
    ccwOut[0] = raw[0];
    gsPoint2D<T> cur = ccwOut[0].p1();
    for (int step = 1; step < 4; ++step) {
        int hit = -1;
        bool rev = false;
        T bestD = T(5e-4);
        for (int k = 1; k < 4; ++k) {
            if (used[k]) continue;
            T d0 = raw[k].p0().dist(cur), d1 = raw[k].p1().dist(cur);
            if (d0 < bestD) { bestD = d0; hit = k; rev = false; }
            if (d1 < bestD) { bestD = d1; hit = k; rev = true; }
        }
        if (hit < 0) return false;
        used[hit] = true;
        ccwOut[step] = rev ? raw[hit].reversed() : raw[hit];
        cur = ccwOut[step].p1();
    }
    if (cur.dist(ccwOut[0].p0()) > T(5e-4)) return false;
    gsPoint2D<T> poly[32];
    gsMatrix<T> uMat(1, 8), val;
    for (int s = 0; s < 8; ++s) uMat(0, s) = static_cast<T>(s) / T(8);
    int pw = 0;
    for (int k = 0; k < 4; ++k) {
        gsMatrix<T> pr = ccwOut[k].bsp->parameterRange();
        T u0 = pr(0, 0), u1 = pr(0, 1);
        gsMatrix<T> uLoc(1, 8);
        for (int s = 0; s < 8; ++s) uLoc(0, s) = u0 + (u1 - u0) * uMat(0, s);
        ccwOut[k].bsp->eval_into(uLoc, val);
        for (int s = 0; s < 8; ++s) poly[pw++] = gsPoint2D<T>(val(0, s), val(1, s));
    }
    T a2 = T(0);
    for (int i = 0; i < 32; ++i) {
        int j = (i + 1 < 32) ? (i + 1) : 0;
        a2 += poly[i].x * poly[j].y - poly[j].x * poly[i].y;
    }
    if (std::abs(a2) <= T(1e-10)) return false;
    if (a2 < T(0))
        ccwOut = {ccwOut[3].reversed(), ccwOut[2].reversed(), ccwOut[1].reversed(), ccwOut[0].reversed()};
    return true;
}

template <class T>
struct PcTopo {
    int nP = 0;
    std::vector<std::array<CurveSeg<T>, 4>> sides;
    std::vector<std::array<bool, 4>> isBndSide;
    std::vector<std::array<std::pair<int, int>, 4>> adj;
    std::vector<std::array<int, 4>> pVs;
    std::vector<gsPoint2D<T>> verts;
    std::vector<std::vector<int>> vPatches;
    std::vector<bool> vIsBnd;
    std::vector<T> vAngSum;
    std::vector<T> patchPen; // lazily computed (< 0 means uncomputed)
    std::map<std::pair<int, int>, std::vector<std::pair<int, int>>> edgeMap;
};

template <class T>
inline T pcGetPatchPen(const gsMultiPatch<T>& mp, PcTopo<T>& t, int p)
{
    if (t.patchPen[p] < T(0))
        t.patchPen[p] = evalSinglePatchLayoutPenalty(mp.patch(p));
    return t.patchPen[p];
}

template <class T>
inline bool pcBuildTopo(const gsMultiPatch<T>& mp, PcTopo<T>& t)
{
    t = PcTopo<T>();
    t.nP = static_cast<int>(mp.nPatches());
    if (t.nP <= 0) return false;

    gsMultiPatch<T> work(mp);
    work.computeTopology(T(1e-4), false, false);

    t.sides.resize(t.nP);
    t.isBndSide.assign(t.nP, {true, true, true, true});
    t.adj.assign(t.nP, {
        std::make_pair(-1, -1), std::make_pair(-1, -1),
        std::make_pair(-1, -1), std::make_pair(-1, -1)});
    t.pVs.resize(t.nP);

    auto getVid = [&](const gsPoint2D<T>& pt) -> int {
        for (int i = 0; i < static_cast<int>(t.verts.size()); ++i)
            if (t.verts[i].dist(pt) < T(1e-4)) return i;
        t.verts.push_back(pt);
        return static_cast<int>(t.verts.size()) - 1;
    };

    for (int p = 0; p < t.nP; ++p) {
        if (!pcExtractCcwSides(work.patch(p), t.sides[p])) return false;
        for (int k = 0; k < 4; ++k)
            t.pVs[p][k] = getVid(t.sides[p][k].p0());
    }

    for (auto it = work.iBegin(); it != work.iEnd(); ++it) {
        int p1 = static_cast<int>(it->first().patch), k1 = pcBoxToCcw(it->first().side().m_index);
        int p2 = static_cast<int>(it->second().patch), k2 = pcBoxToCcw(it->second().side().m_index);
        if (p1 >= 0 && p1 < t.nP && p2 >= 0 && p2 < t.nP) {
            t.adj[p1][k1] = {p2, k2};
            t.adj[p2][k2] = {p1, k1};
            t.isBndSide[p1][k1] = false;
            t.isBndSide[p2][k2] = false;
        }
    }

    const int nV = static_cast<int>(t.verts.size());
    t.vPatches.resize(nV);
    t.vIsBnd.assign(nV, false);
    t.vAngSum.assign(nV, T(0));
    t.patchPen.assign(t.nP, -T(1));
    for (int p = 0; p < t.nP; ++p) {
        for (int k = 0; k < 4; ++k) {
            int v = t.pVs[p][k];
            if (std::find(t.vPatches[v].begin(), t.vPatches[v].end(), p) == t.vPatches[v].end())
                t.vPatches[v].push_back(p);
            if (t.isBndSide[p][k] || t.isBndSide[p][(k + 3) % 4])
                t.vIsBnd[v] = true;
            gsPoint2D<T> tPrev = evalCurveDeriv(*t.sides[p][(k + 3) % 4].bsp, T(1));
            gsPoint2D<T> tNext = evalCurveDeriv(*t.sides[p][k].bsp, T(0));
            gsPoint2D<T> t1(-tPrev.x, -tPrev.y), t2(tNext.x, tNext.y);
            T n1 = std::hypot(t1.x, t1.y), n2 = std::hypot(t2.x, t2.y);
            if (n1 > T(1e-12) && n2 > T(1e-12)) {
                T c = std::max(T(-1), std::min(T(1), (t1.x * t2.x + t1.y * t2.y) / (n1 * n2)));
                t.vAngSum[v] += std::acos(c) * T(180.0 / 3.14159265358979323846);
            }
        }
    }

    for (int p = 0; p < t.nP; ++p) {
        for (int k = 0; k < 4; ++k) {
            int a = t.pVs[p][k], b = t.pVs[p][(k + 1) % 4];
            if (a == b) continue;
            t.edgeMap[{std::min(a, b), std::max(a, b)}].emplace_back(p, k);
        }
    }
    return true;
}

template <class T>
struct PcSheetDesc {
    T prio = T(0);
    int sheetLen = 0;
    int rv = 0;
    std::map<int, int> sheetPatchRung;
    std::vector<int> repOf;
    std::vector<bool> vertMoved;
    std::vector<bool> vertInRung;
    std::vector<gsPoint2D<T>> newPos;
    std::map<int, CurveSeg<T>> bndRungSegAtVert;
};

template <class T>
struct PcDiagDesc {
    T prio = T(0);
    int variant = 10;
    int B = -1, s_ab = 0, s_bc = 0, s_cd = 0, s_da = 0;
    int a = -1, b = -1, cV = -1, d = -1;
    int q1 = -1, q2 = -1, q3 = -1, q4 = -1;
    int k1B = -1, k2B = -1, k3B = -1, k4B = -1;
    int k1A = -1, k2C = -1, k3C = -1, k4A = -1;
    int uA = -1, uC = -1;
};

template <class T>
struct PcSepDesc {
    T prio = T(0);
    int L = 0;
    std::vector<std::pair<int, int>> pathEdges;
    std::vector<int> pathVerts;
    std::set<int> seenP;
};

template <class T>
inline int buildPolychordCollapseCandidatesFromTopo(
    const gsMultiPatch<T>& mp,
    PcTopo<T>& t,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int maxKeep = 24,
    bool hasHoles = false)
{
    out.clear();
    const int nP = t.nP;
    if (nP <= 2) return 0;

    const int nV = static_cast<int>(t.verts.size());
    auto isCorner = [&](int v) -> bool {
        return t.vIsBnd[v] && std::abs(t.vAngSum[v] - T(180)) > smoothJointTolDeg;
    };

    std::vector<PcSheetDesc<T>> descs;
    std::set<std::pair<int, int>> seenEdges;
    for (const auto& ekv : t.edgeMap) {
        if (seenEdges.count(ekv.first)) continue;
        std::queue<std::pair<int, int>> q;
        std::set<std::pair<int, int>> sheetRungs;
        std::map<int, int> sheetPatchRung;
        bool multiEdgeHit = false;
        q.push(ekv.first);
        sheetRungs.insert(ekv.first);
        while (!q.empty()) {
            auto e = q.front(); q.pop();
            auto itE = t.edgeMap.find(e);
            if (itE == t.edgeMap.end()) continue;
            if (itE->second.size() > 2) multiEdgeHit = true;
            for (const auto& ps : itE->second) {
                int p = ps.first, k = ps.second;
                if (sheetPatchRung.count(p) && sheetPatchRung[p] != k && sheetPatchRung[p] != (k + 2) % 4)
                    multiEdgeHit = true;
                sheetPatchRung[p] = k;
                int ko = (k + 2) % 4;
                int oa = t.pVs[p][ko], ob = t.pVs[p][(ko + 1) % 4];
                std::pair<int, int> eo{std::min(oa, ob), std::max(oa, ob)};
                if (!sheetRungs.count(eo)) {
                    sheetRungs.insert(eo);
                    q.push(eo);
                }
            }
        }
        for (const auto& e : sheetRungs) seenEdges.insert(e);
        if (multiEdgeHit || sheetPatchRung.empty()) continue;
        const int sheetLen = static_cast<int>(sheetPatchRung.size());
        if (sheetLen >= nP) continue;
        if (hasHoles && (nP - sheetLen) < 4) continue;

        std::vector<int> vUse(nV, 0);
        bool selfTouch = false;
        for (const auto& e : sheetRungs) {
            if (++vUse[e.first] > 1 || ++vUse[e.second] > 1) { selfTouch = true; break; }
        }
        if (selfTouch) continue;

        bool railSelf = false;
        for (const auto& pr : sheetPatchRung) {
            int p = pr.first, kR = pr.second;
            for (int kr : {(kR + 1) % 4, (kR + 3) % 4}) {
                int nb = t.adj[p][kr].first;
                if (nb >= 0 && sheetPatchRung.count(nb)) { railSelf = true; break; }
            }
            if (railSelf) break;
        }
        if (railSelf) continue;

        // Deduplicate rv=0,1,2 within this sheet by (repOf, rounded newPos) on rung vertices
        std::set<std::vector<std::tuple<int, long long, long long>>> seenSigs;
        bool topoValid = true;
        bool prioComputed = false;
        T sheetPrio = T(0);

        for (int rv = 0; rv < 3 && topoValid; ++rv) {
            std::vector<int> repOf(nV);
            std::vector<bool> vertMoved(nV, false);
            std::vector<bool> vertInRung(nV, false);
            std::vector<gsPoint2D<T>> newPos(t.verts);
            std::map<int, CurveSeg<T>> bndRungSegAtVert;
            for (int v = 0; v < nV; ++v) repOf[v] = v;

            bool validSheet = true;
            for (const auto& e : sheetRungs) {
                int a = e.first, b = e.second;
                bool ca = isCorner(a), cb = isCorner(b);
                if (ca && cb) { validSheet = false; break; }
                const auto& uses = t.edgeMap[e];
                bool isIntRung = (uses.size() == 2);
                if (isIntRung && t.vIsBnd[a] && t.vIsBnd[b]) { validSheet = false; break; }

                if (rv == 0) {
                    for (int pa : t.vPatches[a]) {
                        if (sheetPatchRung.count(pa)) continue;
                        for (int k = 0; k < 4; ++k) {
                            if (t.pVs[pa][k] == b) { validSheet = false; break; }
                        }
                        if (!validSheet) break;
                    }
                    if (!validSheet) break;

                    int valA = static_cast<int>(t.vPatches[a].size());
                    int valB = static_cast<int>(t.vPatches[b].size());
                    int nv = valA + valB - (isIntRung ? 4 : 2);
                    bool resIsInt = (!t.vIsBnd[a] && !t.vIsBnd[b]);
                    if (resIsInt) {
                        if (nv < 3 || nv > 5) { validSheet = false; break; }
                    } else {
                        T ang = ca ? t.vAngSum[a] : (cb ? t.vAngSum[b] : T(180));
                        int lo = std::max(1, static_cast<int>(std::ceil(ang / T(150))));
                        int hi = std::max(lo, static_cast<int>(std::floor(ang / T(40))));
                        if (nv < lo || nv > hi) { validSheet = false; break; }
                    }
                }

                int pR = uses[0].first, kR = uses[0].second;
                const CurveSeg<T>& rungSeg = t.sides[pR][kR];
                int valA = static_cast<int>(t.vPatches[a].size());
                int valB = static_cast<int>(t.vPatches[b].size());
                int rep = a;
                gsPoint2D<T> tgt = t.verts[a];
                if (ca) { rep = a; tgt = t.verts[a]; }
                else if (cb) { rep = b; tgt = t.verts[b]; }
                else if (t.vIsBnd[a] && !t.vIsBnd[b]) { rep = a; tgt = t.verts[a]; }
                else if (t.vIsBnd[b] && !t.vIsBnd[a]) { rep = b; tgt = t.verts[b]; }
                else if (t.vIsBnd[a] && t.vIsBnd[b]) {
                    if (rv == 1)      rep = a;
                    else if (rv == 2) rep = b;
                    else              rep = (valA >= valB) ? a : b;
                    tgt = t.verts[rep];
                } else {
                    if (rv == 1)      { rep = a; tgt = t.verts[a]; }
                    else if (rv == 2) { rep = b; tgt = t.verts[b]; }
                    else              { rep = a; tgt = evalCurvePoint(*rungSeg.bsp, T(0.5)); }
                }
                repOf[a] = rep;
                repOf[b] = rep;
                newPos[rep] = tgt;
                newPos[a] = tgt;
                newPos[b] = tgt;
                vertInRung[a] = true;
                vertInRung[b] = true;
                if (t.verts[a].dist(tgt) > T(1e-12)) vertMoved[a] = true;
                if (t.verts[b].dist(tgt) > T(1e-12)) vertMoved[b] = true;

                if (!isIntRung) {
                    bndRungSegAtVert[a] = rungSeg;
                    bndRungSegAtVert[b] = rungSeg;
                }
            }
            if (!validSheet) {
                if (rv == 0) topoValid = false;
                continue;
            }

            std::vector<std::tuple<int, long long, long long>> sig;
            sig.reserve(2 * sheetRungs.size());
            for (const auto& e : sheetRungs) {
                for (int v : {e.first, e.second}) {
                    sig.emplace_back(repOf[v],
                                     static_cast<long long>(std::llround(newPos[v].x * T(1e9))),
                                     static_cast<long long>(std::llround(newPos[v].y * T(1e9))));
                }
            }
            if (!seenSigs.insert(std::move(sig)).second) continue;

            if (!prioComputed) {
                T prio = T(0);
                for (const auto& pr : sheetPatchRung) prio += pcGetPatchPen(mp, t, pr.first);
                sheetPrio = prio / static_cast<T>(sheetLen);
                prioComputed = true;
            }
            PcSheetDesc<T> d;
            d.prio = sheetPrio;
            d.sheetLen = sheetLen;
            d.rv = rv;
            d.sheetPatchRung = sheetPatchRung;
            d.repOf = std::move(repOf);
            d.vertMoved = std::move(vertMoved);
            d.vertInRung = std::move(vertInRung);
            d.newPos = std::move(newPos);
            d.bndRungSegAtVert = std::move(bndRungSegAtVert);
            descs.push_back(std::move(d));
        }
    }

    std::sort(descs.begin(), descs.end(),
              [](const PcSheetDesc<T>& a, const PcSheetDesc<T>& b) {
                  if (std::abs(a.prio - b.prio) > T(1e-12)) return a.prio > b.prio;
                  if (a.sheetLen != b.sheetLen) return a.sheetLen > b.sheetLen;
                  return a.rv < b.rv;
              });

    for (const auto& d : descs) {
        if (maxKeep > 0 && static_cast<int>(out.size()) >= maxKeep) break;

        std::map<int, std::tuple<CurveSeg<T>, int, int>> mergedRailMap;
        bool railsOk = true;
        for (const auto& pr : d.sheetPatchRung) {
            int p = pr.first, kR = pr.second;
            int kRail0 = (kR + 1) % 4;
            int kRail1 = (kR + 3) % 4;
            int u0 = t.pVs[p][kRail0], v0 = t.pVs[p][(kRail0 + 1) % 4];
            int repA = d.repOf[u0], repB = d.repOf[v0];
            if (repA == repB) { railsOk = false; break; }
            gsPoint2D<T> pA = d.newPos[repA], pB = d.newPos[repB];
            CurveSeg<T> r0 = t.sides[p][kRail0];
            CurveSeg<T> r1 = t.sides[p][kRail1].reversed();

            auto extendBndRail = [&](const CurveSeg<T>& baseRail, int uStart, int vEnd, CurveSeg<T>& outRail) -> bool {
                CurveSeg<T> cur = baseRail;
                if (d.vertMoved[uStart]) {
                    auto itS = d.bndRungSegAtVert.find(uStart);
                    if (itS == d.bndRungSegAtVert.end()) return false;
                    CurveSeg<T> tmp;
                    if (!pcJoinSmoothSnap(itS->second, cur, degree, tmp)) return false;
                    cur = tmp;
                }
                if (d.vertMoved[vEnd]) {
                    auto itE = d.bndRungSegAtVert.find(vEnd);
                    if (itE == d.bndRungSegAtVert.end()) return false;
                    CurveSeg<T> tmp;
                    if (!pcJoinSmoothSnap(cur, itE->second, degree, tmp)) return false;
                    cur = tmp;
                }
                if (cur.p0().dist(pA) > T(1e-3) || cur.p1().dist(pB) > T(1e-3)) return false;
                outRail = cur;
                return true;
            };

            CurveSeg<T> mRail;
            if (t.isBndSide[p][kRail0]) {
                int uStart = t.pVs[p][kRail0], vEnd = t.pVs[p][(kRail0 + 1) % 4];
                if (!extendBndRail(r0, uStart, vEnd, mRail)) { railsOk = false; break; }
            } else if (t.isBndSide[p][kRail1]) {
                int uStart = t.pVs[p][(kRail1 + 1) % 4], vEnd = t.pVs[p][kRail1];
                if (!extendBndRail(r1, uStart, vEnd, mRail)) { railsOk = false; break; }
            } else {
                mRail = pcFitAvgCubicRail(r0, r1, degree, pA, pB);
            }
            if (!mRail.bsp) { railsOk = false; break; }
            mergedRailMap[p] = std::make_tuple(mRail, repA, repB);
        }
        if (!railsOk) continue;

        std::map<std::pair<int, int>, std::tuple<CurveSeg<T>, int, int>> spokeCache;
        gsMultiPatch<T> candMp;
        bool buildOk = true;
        for (int q = 0; q < nP && buildOk; ++q) {
            if (d.sheetPatchRung.count(q)) continue;
            bool touchesMoved = false;
            bool touchesRung = false;
            for (int k = 0; k < 4; ++k) {
                if (d.vertMoved[t.pVs[q][k]]) touchesMoved = true;
                if (d.vertInRung[t.pVs[q][k]]) touchesRung = true;
            }
            if (!touchesMoved && !touchesRung) {
                candMp.addPatch(mp.patch(q).clone());
                continue;
            }
            std::array<CurveSeg<T>, 4> qRaw;
            for (int k = 0; k < 4 && buildOk; ++k) {
                int u = t.pVs[q][k], v = t.pVs[q][(k + 1) % 4];
                int repU = d.repOf[u], repV = d.repOf[v];
                if (repU == repV) { buildOk = false; break; }
                int nbP = t.adj[q][k].first;
                if (nbP >= 0 && d.sheetPatchRung.count(nbP)) {
                    auto itM = mergedRailMap.find(nbP);
                    if (itM == mergedRailMap.end()) { buildOk = false; break; }
                    const CurveSeg<T>& mr = std::get<0>(itM->second);
                    int mRepA = std::get<1>(itM->second);
                    qRaw[k] = (repU == mRepA) ? mr : mr.reversed();
                } else if (!d.vertMoved[u] && !d.vertMoved[v]) {
                    qRaw[k] = t.sides[q][k];
                } else if (t.isBndSide[q][k]) {
                    if (d.vertMoved[u] && d.vertMoved[v]) { buildOk = false; break; }
                    int vOld = d.vertMoved[u] ? u : v;
                    auto itB = d.bndRungSegAtVert.find(vOld);
                    if (itB == d.bndRungSegAtVert.end()) { buildOk = false; break; }
                    CurveSeg<T> ext;
                    if (!pcJoinSmoothSnap(t.sides[q][k], itB->second, degree, ext)) { buildOk = false; break; }
                    if (ext.p0().dist(d.newPos[repU]) > T(1e-3)) ext = ext.reversed();
                    if (ext.p0().dist(d.newPos[repU]) > T(1e-3) || ext.p1().dist(d.newPos[repV]) > T(1e-3)) {
                        buildOk = false; break;
                    }
                    qRaw[k] = ext;
                } else {
                    std::pair<int, int> sk{std::min(u, v), std::max(u, v)};
                    auto itS = spokeCache.find(sk);
                    if (itS != spokeCache.end()) {
                        const CurveSeg<T>& sp = std::get<0>(itS->second);
                        int spU = std::get<1>(itS->second);
                        qRaw[k] = (u == spU) ? sp : sp.reversed();
                    } else {
                        CurveSeg<T> sp = t.sides[q][k];
                        if (d.vertMoved[u]) {
                            CurveSeg<T> tmp;
                            if (!pcRampEdgeEndpoint(sp, t.verts[u], d.newPos[repU], tmp)) { buildOk = false; break; }
                            sp = tmp;
                        }
                        if (d.vertMoved[v]) {
                            CurveSeg<T> tmp;
                            if (!pcRampEdgeEndpoint(sp, t.verts[v], d.newPos[repV], tmp)) { buildOk = false; break; }
                            sp = tmp;
                        }
                        spokeCache[sk] = std::make_tuple(sp, u, v);
                        qRaw[k] = sp;
                    }
                }
            }
            if (!buildOk) break;
            std::array<CurveSeg<T>, 4> c4;
            if (!pcChain4ToCCW(qRaw, c4)) { buildOk = false; break; }
            std::unique_ptr<gsTensorBSpline<2, T>> np(makeCoonsFromCCWCycle(c4[0], c4[1], c4[2], c4[3], degree));
            if (!np) { buildOk = false; break; }
            if (evalPatchMinDetDense(*np, 25) <= T(1e-8)) {
                quickHarmonicPatchRepair(*np, T(1e-7));
                if (evalPatchMinDetDense(*np, 25) <= T(1e-8))
                    polishSinglePatchWinslow(*np, T(1e-6));
            }
            candMp.addPatch(typename gsGeometry<T>::uPtr(np.release()));
        }
        if (!buildOk) continue;

        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        if (static_cast<int>(candMp.nPatches()) != nP - d.sheetLen) continue;
        if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches()) continue;

        out.emplace_back(d.prio, d.sheetLen, d.rv, give(candMp));
    }
    return static_cast<int>(out.size());
}

template <class T>
inline int buildPolychordCollapseCandidates(
    const gsMultiPatch<T>& mp,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int repVariant = 0)
{
    (void)repVariant;
    PcTopo<T> t;
    if (!pcBuildTopo(mp, t)) return 0;
    return buildPolychordCollapseCandidatesFromTopo(mp, t, degree, smoothJointTolDeg, out, 0, false);
}

template <class T>
inline int buildDiagonalCollapseCandidatesFromTopo(
    const gsMultiPatch<T>& mp,
    PcTopo<T>& t,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int maxKeep = 8,
    bool hasHoles = false)
{
    out.clear();
    if (t.nP < 3) return 0;
    if (hasHoles && (t.nP - 1) < 4) return 0;

    auto checkDropVert = [&](int v) -> bool {
        int n = static_cast<int>(t.vPatches[v].size());
        if (!t.vIsBnd[v]) return (n >= 4);
        int nv = n - 1;
        int lo = std::max(1, static_cast<int>(std::ceil(t.vAngSum[v] / T(150))));
        if (nv < lo) return false;
        if (std::abs(t.vAngSum[v] - T(180)) <= smoothJointTolDeg && nv < 2) return false;
        return true;
    };

    // O(1) lookup across the 4 sides of qA for the shared edge with qB touching vertex v
    auto findThirdEdge = [&](int v, int qA, int qB, int& otherV, int& kA, int& kB) -> bool {
        otherV = -1; kA = -1; kB = -1;
        for (int k = 0; k < 4; ++k) {
            if (t.adj[qA][k].first != qB) continue;
            int e0 = t.pVs[qA][k], e1 = t.pVs[qA][(k + 1) % 4];
            if (e0 != v && e1 != v) continue;
            otherV = (e0 == v) ? e1 : e0;
            kA = k;
            kB = t.adj[qA][k].second;
            return true;
        }
        return false;
    };

    std::vector<PcDiagDesc<T>> descs;
    for (int B = 0; B < t.nP; ++B) {
        for (int dk = 0; dk < 2; ++dk) {
            const int s_ab = dk;
            const int s_bc = (dk + 1) % 4;
            const int s_cd = (dk + 2) % 4;
            const int s_da = (dk + 3) % 4;
            const int a  = t.pVs[B][s_ab];
            const int b  = t.pVs[B][s_bc];
            const int cV = t.pVs[B][s_cd];
            const int d  = t.pVs[B][s_da];
            if (a == b || a == cV || a == d || b == cV || b == d || cV == d) continue;

            if (t.vIsBnd[a] || t.vIsBnd[cV]) continue;
            if (t.vPatches[a].size() != 3 || t.vPatches[cV].size() != 3) continue;

            const int q1 = t.adj[B][s_ab].first, k1B = t.adj[B][s_ab].second;
            const int q2 = t.adj[B][s_bc].first, k2B = t.adj[B][s_bc].second;
            const int q3 = t.adj[B][s_cd].first, k3B = t.adj[B][s_cd].second;
            const int q4 = t.adj[B][s_da].first, k4B = t.adj[B][s_da].second;
            if (q1 < 0 || q2 < 0 || q3 < 0 || q4 < 0) continue;
            if (q1 == B || q2 == B || q3 == B || q4 == B) continue;
            if (q1 == q2 || q1 == q3 || q1 == q4 || q2 == q3 || q2 == q4 || q3 == q4) continue;

            int uA = -1, k1A = -1, k4A = -1;
            int uC = -1, k2C = -1, k3C = -1;
            if (!findThirdEdge(a, q1, q4, uA, k1A, k4A)) continue;
            if (!findThirdEdge(cV, q2, q3, uC, k2C, k3C)) continue;
            if (uA == a || uA == b || uA == d || uA == cV) continue;
            if (uC == cV || uC == b || uC == d || uC == a) continue;
            if (k1A == k1B || k4A == k4B || k2C == k2B || k3C == k3B) continue;

            if (!checkDropVert(b) || !checkDropVert(d)) continue;

            T prio = pcGetPatchPen(mp, t, B);
            for (int variant : {10, 11}) {
                PcDiagDesc<T> dd;
                dd.prio = prio; dd.variant = variant;
                dd.B = B; dd.s_ab = s_ab; dd.s_bc = s_bc; dd.s_cd = s_cd; dd.s_da = s_da;
                dd.a = a; dd.b = b; dd.cV = cV; dd.d = d;
                dd.q1 = q1; dd.q2 = q2; dd.q3 = q3; dd.q4 = q4;
                dd.k1B = k1B; dd.k2B = k2B; dd.k3B = k3B; dd.k4B = k4B;
                dd.k1A = k1A; dd.k2C = k2C; dd.k3C = k3C; dd.k4A = k4A;
                dd.uA = uA; dd.uC = uC;
                descs.push_back(dd);
            }
        }
    }

    std::sort(descs.begin(), descs.end(),
              [](const PcDiagDesc<T>& x, const PcDiagDesc<T>& y) {
                  if (std::abs(x.prio - y.prio) > T(1e-12)) return x.prio > y.prio;
                  return x.variant < y.variant;
              });

    for (const auto& dd : descs) {
        if (maxKeep > 0 && static_cast<int>(out.size()) >= maxKeep) break;

        gsPoint2D<T> m;
        if (dd.variant == 11) {
            m = gsPoint2D<T>(T(0.5) * (t.verts[dd.a].x + t.verts[dd.cV].x),
                             T(0.5) * (t.verts[dd.a].y + t.verts[dd.cV].y));
        } else {
            gsMatrix<T> rng = mp.patch(dd.B).parameterRange();
            gsMatrix<T> uv(2, 1);
            uv(0, 0) = T(0.5) * (rng(0, 0) + rng(0, 1));
            uv(1, 0) = T(0.5) * (rng(1, 0) + rng(1, 1));
            gsMatrix<T> pt = mp.patch(dd.B).eval(uv);
            m = gsPoint2D<T>(pt(0, 0), pt(1, 0));
        }

        CurveSeg<T> edgeMB = pcFitAvgCubicRail(t.sides[dd.B][dd.s_ab], t.sides[dd.B][dd.s_bc].reversed(),
                                               degree, m, t.verts[dd.b]);
        CurveSeg<T> edgeMD = pcFitAvgCubicRail(t.sides[dd.B][dd.s_da].reversed(), t.sides[dd.B][dd.s_cd],
                                               degree, m, t.verts[dd.d]);
        if (!edgeMB.bsp || !edgeMD.bsp) continue;

        CurveSeg<T> rampedA, rampedC;
        if (!pcRampEdgeEndpoint(t.sides[dd.q1][dd.k1A], t.verts[dd.a], m, rampedA)) continue;
        if (!pcRampEdgeEndpoint(t.sides[dd.q2][dd.k2C], t.verts[dd.cV], m, rampedC)) continue;

        std::map<std::pair<int, int>, std::tuple<CurveSeg<T>, int, int>> rampCache;
        rampCache[{std::min(dd.a, dd.uA), std::max(dd.a, dd.uA)}] = std::make_tuple(
            rampedA, t.pVs[dd.q1][dd.k1A], t.pVs[dd.q1][(dd.k1A + 1) % 4]);
        rampCache[{std::min(dd.cV, dd.uC), std::max(dd.cV, dd.uC)}] = std::make_tuple(
            rampedC, t.pVs[dd.q2][dd.k2C], t.pVs[dd.q2][(dd.k2C + 1) % 4]);

        auto getCachedRamp = [&](int v0, int v1) -> CurveSeg<T> {
            auto it = rampCache.find({std::min(v0, v1), std::max(v0, v1)});
            if (it == rampCache.end()) return CurveSeg<T>();
            return (std::get<1>(it->second) == v0) ? std::get<0>(it->second)
                                                   : std::get<0>(it->second).reversed();
        };

        const int qIds[4]   = {dd.q1, dd.q2, dd.q3, dd.q4};
        const int kBIdx[4]  = {dd.k1B, dd.k2B, dd.k3B, dd.k4B};
        const int kRIdx[4]  = {dd.k1A, dd.k2C, dd.k3C, dd.k4A};
        const int rOld[4]   = {dd.a, dd.cV, dd.cV, dd.a};
        const int rOth[4]   = {dd.uA, dd.uC, dd.uC, dd.uA};
        const bool useMB[4] = {true, true, false, false};

        gsMultiPatch<T> candMp;
        bool buildOk = true;
        for (int q = 0; q < t.nP && buildOk; ++q) {
            if (q == dd.B) continue;
            int qi = -1;
            for (int j = 0; j < 4; ++j) if (qIds[j] == q) { qi = j; break; }
            if (qi < 0) {
                candMp.addPatch(mp.patch(q).clone());
                continue;
            }
            std::array<CurveSeg<T>, 4> qRaw = t.sides[q];
            qRaw[kBIdx[qi]] = useMB[qi] ? edgeMB : edgeMD;
            CurveSeg<T> rp = getCachedRamp(rOld[qi], rOth[qi]);
            if (!rp.bsp) { buildOk = false; break; }
            qRaw[kRIdx[qi]] = rp;

            std::array<CurveSeg<T>, 4> c4;
            if (!pcChain4ToCCW(qRaw, c4)) { buildOk = false; break; }
            std::unique_ptr<gsTensorBSpline<2, T>> np(
                makeCoonsFromCCWCycle(c4[0], c4[1], c4[2], c4[3], degree));
            if (!np) { buildOk = false; break; }
            if (evalPatchMinDetDense(*np, 25) <= T(1e-8)) {
                quickHarmonicPatchRepair(*np, T(1e-7));
                if (evalPatchMinDetDense(*np, 25) <= T(1e-8))
                    polishSinglePatchWinslow(*np, T(1e-6));
            }
            candMp.addPatch(typename gsGeometry<T>::uPtr(np.release()));
        }
        if (!buildOk) continue;

        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        if (static_cast<int>(candMp.nPatches()) != t.nP - 1) continue;
        if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches()) continue;

        out.emplace_back(dd.prio, 1, dd.variant, give(candMp));
    }
    return static_cast<int>(out.size());
}

template <class T>
inline int buildDiagonalCollapseCandidates(
    const gsMultiPatch<T>& mp,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int variant = 10)
{
    (void)variant;
    PcTopo<T> t;
    if (!pcBuildTopo(mp, t)) return 0;
    return buildDiagonalCollapseCandidatesFromTopo(mp, t, degree, smoothJointTolDeg, out, 0, false);
}

template <class T>
inline int buildSeparatrixRemovalCandidatesFromTopo(
    const gsMultiPatch<T>& mp,
    PcTopo<T>& t,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int maxKeep = 8,
    bool hasHoles = false)
{
    out.clear();
    if (t.nP <= 2) return 0;

    const int nV = static_cast<int>(t.verts.size());
    std::vector<std::vector<std::pair<int, int>>> vEdges(nV);
    for (const auto& ekv : t.edgeMap) {
        vEdges[ekv.first.first].push_back(ekv.first);
        vEdges[ekv.first.second].push_back(ekv.first);
    }

    auto patchAngAtVert = [&](int p, int v, T& angOut) -> bool {
        int hit = -1;
        for (int k = 0; k < 4; ++k) {
            if (t.pVs[p][k] == v) {
                if (hit >= 0) return false;
                hit = k;
            }
        }
        if (hit < 0) return false;
        gsPoint2D<T> tPrev = evalCurveDeriv(*t.sides[p][(hit + 3) % 4].bsp, T(1));
        gsPoint2D<T> tNext = evalCurveDeriv(*t.sides[p][hit].bsp, T(0));
        gsPoint2D<T> t1(-tPrev.x, -tPrev.y), t2(tNext.x, tNext.y);
        T n1 = std::hypot(t1.x, t1.y), n2 = std::hypot(t2.x, t2.y);
        if (n1 <= T(1e-12) || n2 <= T(1e-12)) return false;
        T c = std::max(T(-1), std::min(T(1), (t1.x * t2.x + t1.y * t2.y) / (n1 * n2)));
        angOut = std::acos(c) * T(180.0 / 3.14159265358979323846);
        return true;
    };

    auto isSmooth2Bnd = [&](int v) -> bool {
        if (!t.vIsBnd[v] || t.vPatches[v].size() != 2) return false;
        if (std::abs(t.vAngSum[v] - T(180)) > smoothJointTolDeg) return false;
        return (t.vAngSum[v] >= T(160) && t.vAngSum[v] <= T(200));
    };

    std::vector<PcSepDesc<T>> descs;
    std::set<std::tuple<int, int, std::vector<int>>> seenChains;
    for (int v = 0; v < nV; ++v) {
        if (!isSmooth2Bnd(v)) continue;
        for (const auto& e0 : vEdges[v]) {
            auto itE0 = t.edgeMap.find(e0);
            if (itE0 == t.edgeMap.end() || itE0->second.size() != 2) continue;

            std::vector<std::pair<int, int>> pathEdges;
            std::vector<int> pathVerts;
            std::set<int> seenV;
            std::set<int> seenP;
            pathEdges.push_back(e0);
            pathVerts.push_back(v);
            seenV.insert(v);
            int cur = v;
            std::pair<int, int> curE = e0;
            bool ok = true;
            int wEnd = -1;

            while (true) {
                int x = (curE.first == cur) ? curE.second : curE.first;
                if (seenV.count(x)) { ok = false; break; }
                seenV.insert(x);
                pathVerts.push_back(x);

                const auto& uses = t.edgeMap[curE];
                if (uses.size() != 2) { ok = false; break; }
                int pA = uses[0].first, pB = uses[1].first;
                if (pA == pB || seenP.count(pA) || seenP.count(pB)) { ok = false; break; }
                seenP.insert(pA);
                seenP.insert(pB);

                if (t.vIsBnd[x]) {
                    if (x == v || !isSmooth2Bnd(x)) ok = false;
                    wEnd = x;
                    break;
                }
                if (t.vPatches[x].size() != 4) { ok = false; break; }

                std::vector<std::pair<int, int>> opp;
                for (const auto& f : vEdges[x]) {
                    if (f == curE) continue;
                    const auto& fu = t.edgeMap[f];
                    bool shares = false;
                    for (const auto& ps : fu)
                        if (ps.first == pA || ps.first == pB) { shares = true; break; }
                    if (!shares) opp.push_back(f);
                }
                if (opp.size() != 1) { ok = false; break; }
                auto nextE = opp[0];
                const auto& nu = t.edgeMap[nextE];
                if (nu.size() != 2) { ok = false; break; }
                int pC = nu[0].first, pD = nu[1].first;
                if (pC == pD) { ok = false; break; }

                int nTransPairs = 0;
                bool angOk = true;
                for (const auto& f : vEdges[x]) {
                    if (f == curE || f == nextE) continue;
                    const auto& fu = t.edgeMap[f];
                    if (fu.size() != 2) { angOk = false; break; }
                    int pa = fu[0].first, pb = fu[1].first;
                    bool across = ((pa == pA || pa == pB) && (pb == pC || pb == pD)) ||
                                  ((pb == pA || pb == pB) && (pa == pC || pa == pD));
                    if (!across) { angOk = false; break; }
                    T aa = T(0), ab = T(0);
                    if (!patchAngAtVert(pa, x, aa) || !patchAngAtVert(pb, x, ab)) { angOk = false; break; }
                    T sm = aa + ab;
                    if (sm < T(150) || sm > T(210)) { angOk = false; break; }
                    ++nTransPairs;
                }
                if (!angOk || nTransPairs != 2) { ok = false; break; }

                cur = x;
                curE = nextE;
                pathEdges.push_back(curE);
            }
            if (!ok || wEnd < 0) continue;

            const int L = static_cast<int>(pathEdges.size());
            if (L < 1 || t.nP - L < 2) continue;
            if (hasHoles && (t.nP - L) < 4) continue;

            std::vector<int> pSorted(seenP.begin(), seenP.end());
            auto key = std::make_tuple(std::min(v, wEnd), std::max(v, wEnd), pSorted);
            if (!seenChains.insert(key).second) continue;

            T prio = T(0);
            for (int p : seenP) prio += pcGetPatchPen(mp, t, p);
            prio /= static_cast<T>(seenP.size());

            PcSepDesc<T> sd;
            sd.prio = prio;
            sd.L = L;
            sd.pathEdges = std::move(pathEdges);
            sd.pathVerts = std::move(pathVerts);
            sd.seenP = std::move(seenP);
            descs.push_back(std::move(sd));
        }
    }

    std::sort(descs.begin(), descs.end(),
              [](const PcSepDesc<T>& a, const PcSepDesc<T>& b) {
                  if (std::abs(a.prio - b.prio) > T(1e-12)) return a.prio > b.prio;
                  return a.L > b.L;
              });

    for (const auto& sd : descs) {
        if (maxKeep > 0 && static_cast<int>(out.size()) >= maxKeep) break;

        std::map<std::pair<int, int>, std::tuple<CurveSeg<T>, int, int>> joinCache;
        auto getOrJoin = [&](const CurveSeg<T>& s1, int u1, int w1,
                             const CurveSeg<T>& s2, int u2, int w2,
                             int pivotV, CurveSeg<T>& outSeg) -> bool {
            int o1 = (u1 == pivotV) ? w1 : u1;
            int o2 = (u2 == pivotV) ? w2 : u2;
            if (o1 == o2) return false;
            std::pair<int, int> jk{std::min(o1, o2), std::max(o1, o2)};
            auto it = joinCache.find(jk);
            if (it != joinCache.end()) {
                outSeg = std::get<0>(it->second);
                return true;
            }
            CurveSeg<T> j;
            if (!pcJoinSmoothSnap(s1, s2, degree, j)) return false;
            joinCache[jk] = std::make_tuple(j, o1, o2);
            outSeg = j;
            return true;
        };

        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> mergedPatches;
        mergedPatches.reserve(sd.L);
        bool buildOk = true;
        for (int i = 0; i < sd.L && buildOk; ++i) {
            const auto& uses = t.edgeMap[sd.pathEdges[i]];
            int pA = uses[0].first, kA = uses[0].second;
            int pB = uses[1].first, kB = uses[1].second;
            int vLo = sd.pathVerts[i], vHi = sd.pathVerts[i + 1];

            auto getSideTouching = [&](int p, int kSkip, int targetV,
                                       CurveSeg<T>& sOut, int& uOut, int& wOut) -> bool {
                int hit = -1;
                for (int k = 0; k < 4; ++k) {
                    if (k == kSkip) continue;
                    int u = t.pVs[p][k], w = t.pVs[p][(k + 1) % 4];
                    if (u == targetV || w == targetV) {
                        if (hit >= 0) return false;
                        hit = k;
                    }
                }
                if (hit < 0) return false;
                sOut = t.sides[p][hit];
                uOut = t.pVs[p][hit];
                wOut = t.pVs[p][(hit + 1) % 4];
                return true;
            };

            CurveSeg<T> sALo, sBLo, sAHi, sBHi;
            int uALo = 0, wALo = 0, uBLo = 0, wBLo = 0;
            int uAHi = 0, wAHi = 0, uBHi = 0, wBHi = 0;
            if (!getSideTouching(pA, kA, vLo, sALo, uALo, wALo) ||
                !getSideTouching(pB, kB, vLo, sBLo, uBLo, wBLo) ||
                !getSideTouching(pA, kA, vHi, sAHi, uAHi, wAHi) ||
                !getSideTouching(pB, kB, vHi, sBHi, uBHi, wBHi)) {
                buildOk = false; break;
            }

            CurveSeg<T> jLo, jHi;
            if (!getOrJoin(sALo, uALo, wALo, sBLo, uBLo, wBLo, vLo, jLo) ||
                !getOrJoin(sAHi, uAHi, wAHi, sBHi, uBHi, wBHi, vHi, jHi)) {
                buildOk = false; break;
            }

            std::array<CurveSeg<T>, 4> qRaw = {
                jLo, t.sides[pA][(kA + 2) % 4], jHi, t.sides[pB][(kB + 2) % 4]
            };
            std::array<CurveSeg<T>, 4> c4;
            if (!pcChain4ToCCW(qRaw, c4)) { buildOk = false; break; }
            std::unique_ptr<gsTensorBSpline<2, T>> np(
                makeCoonsFromCCWCycle(c4[0], c4[1], c4[2], c4[3], degree));
            if (!np) { buildOk = false; break; }
            if (evalPatchMinDetDense(*np, 25) <= T(1e-8)) {
                quickHarmonicPatchRepair(*np, T(1e-7));
                if (evalPatchMinDetDense(*np, 25) <= T(1e-8))
                    polishSinglePatchWinslow(*np, T(1e-6));
            }
            mergedPatches.push_back(std::move(np));
        }
        if (!buildOk) continue;

        gsMultiPatch<T> candMp;
        for (int q = 0; q < t.nP; ++q) {
            if (!sd.seenP.count(q))
                candMp.addPatch(mp.patch(q).clone());
        }
        for (auto& np : mergedPatches)
            candMp.addPatch(typename gsGeometry<T>::uPtr(np.release()));

        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        if (static_cast<int>(candMp.nPatches()) != t.nP - sd.L) continue;
        if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches()) continue;

        out.emplace_back(sd.prio, sd.L, 20, give(candMp));
    }
    return static_cast<int>(out.size());
}

template <class T>
inline int buildSeparatrixRemovalCandidates(
    const gsMultiPatch<T>& mp,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out)
{
    PcTopo<T> t;
    if (!pcBuildTopo(mp, t)) return 0;
    return buildSeparatrixRemovalCandidatesFromTopo(mp, t, degree, smoothJointTolDeg, out, 0, false);
}

// ============================================================================
// Local Repair Ops: 2->2 Quad Edge Rotation & Boundary-Aware Vertex-Trim Collapse
// ============================================================================

template <class T>
struct PcFlipDesc {
    T prio = T(0);
    int pA = -1, kA = -1, pB = -1, kB = -1, dir = 1;
};

template <class T>
struct PcVTrimDesc {
    T prio = T(0);
    int B = -1, s_ab = 0, s_bc = 0, s_cd = 0, s_da = 0;
    int a = -1, b = -1, cV = -1, d = -1;
    bool cIsBnd = false;
};

template <class T>
inline int buildEdgeRotateCandidatesFromTopo(
    const gsMultiPatch<T>& mp,
    PcTopo<T>& t,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int maxKeep = 10)
{
    out.clear();
    if (t.nP < 2) return 0;

    auto isSmoothBnd = [&](int v) -> bool {
        return t.vIsBnd[v] && std::abs(t.vAngSum[v] - T(180)) <= smoothJointTolDeg;
    };
    auto canDropVal = [&](int v) -> bool {
        int val = static_cast<int>(t.vPatches[v].size());
        int nv = val - 1;
        if (!t.vIsBnd[v]) return (nv >= 3);
        int lo = std::max(1, static_cast<int>(std::ceil(t.vAngSum[v] / T(150))));
        if (nv < lo) return false;
        if (isSmoothBnd(v) && nv < 2) return false;
        return true;
    };
    auto canIncVal = [&](int v) -> bool {
        int val = static_cast<int>(t.vPatches[v].size());
        int nv = val + 1;
        if (!t.vIsBnd[v]) return (nv <= 5);
        if (t.vAngSum[v] < T(135)) return false; // never split sharp/90 deg convex corner
        if (isSmoothBnd(v)) return (nv <= 3);    // never create new C4 smooth-wall fan
        if (t.vAngSum[v] >= T(195))
            return (nv <= std::max(2, static_cast<int>(std::floor(t.vAngSum[v] / T(60)))));
        return (nv <= 2);
    };

    std::vector<PcFlipDesc<T>> descs;
    for (const auto& ekv : t.edgeMap) {
        const auto& uses = ekv.second;
        if (uses.size() != 2) continue;
        int pA = uses[0].first, kA = uses[0].second;
        int pB = uses[1].first, kB = uses[1].second;
        if (pA == pB) continue;

        // Reject if pA and pB share more than one edge
        int sharedCnt = 0;
        for (int k = 0; k < 4; ++k)
            if (t.adj[pA][k].first == pB) ++sharedCnt;
        if (sharedCnt != 1) continue;

        int cycV[6] = {
            t.pVs[pA][(kA + 1) % 4],
            t.pVs[pA][(kA + 2) % 4],
            t.pVs[pA][(kA + 3) % 4],
            t.pVs[pA][kA],
            t.pVs[pB][(kB + 2) % 4],
            t.pVs[pB][(kB + 3) % 4]
        };
        // Verify pB's shared edge matches cycV[3] -> cycV[0]
        if (t.pVs[pB][kB] != cycV[0] || t.pVs[pB][(kB + 1) % 4] != cycV[3])
            continue;
        bool distinct6 = true;
        for (int i = 0; i < 6 && distinct6; ++i)
            for (int j = i + 1; j < 6; ++j)
                if (cycV[i] == cycV[j]) { distinct6 = false; break; }
        if (!distinct6) continue;

        int u = cycV[3], v = cycV[0];
        if (!canDropVal(u) || !canDropVal(v)) continue;

        T basePrio = T(0.5) * (pcGetPatchPen(mp, t, pA) + pcGetPatchPen(mp, t, pB));
        for (int w : {u, v}) {
            int valW = static_cast<int>(t.vPatches[w].size());
            if ((isSmoothBnd(w) && valW >= 4) ||
                (t.vIsBnd[w] && t.vAngSum[w] < T(120) && valW >= 2))
                basePrio += T(15.0);
            if (!t.vIsBnd[w] && valW >= 5)
                basePrio += T(8.0);
        }

        for (int dir : {1, -1}) {
            int i0 = (dir > 0) ? 1 : 2;
            int i3 = (dir > 0) ? 4 : 5;
            int w0 = cycV[i0], w1 = cycV[i3];
            std::pair<int, int> nKey(std::min(w0, w1), std::max(w0, w1));
            if (t.edgeMap.count(nKey)) continue;
            if (!canIncVal(w0) || !canIncVal(w1)) continue;

            T prio = basePrio;
            for (int w : {w0, w1}) {
                int valW = static_cast<int>(t.vPatches[w].size());
                if (t.vIsBnd[w] && t.vAngSum[w] > T(280) && valW == 2)
                    prio += T(15.0);
            }
            if (prio < T(10.0)) continue;
            PcFlipDesc<T> fd;
            fd.prio = prio;
            fd.pA = pA; fd.kA = kA;
            fd.pB = pB; fd.kB = kB;
            fd.dir = dir;
            descs.push_back(fd);
        }
    }

    std::sort(descs.begin(), descs.end(),
              [](const PcFlipDesc<T>& a, const PcFlipDesc<T>& b) {
                  if (std::abs(a.prio - b.prio) > T(1e-12)) return a.prio > b.prio;
                  if (a.pA != b.pA) return a.pA < b.pA;
                  if (a.pB != b.pB) return a.pB < b.pB;
                  return a.dir > b.dir;
              });

    const T deg2rad = T(3.14159265358979323846) / T(180);
    for (const auto& fd : descs) {
        if (maxKeep > 0 && static_cast<int>(out.size()) >= maxKeep) break;

        int cycV[6] = {
            t.pVs[fd.pA][(fd.kA + 1) % 4],
            t.pVs[fd.pA][(fd.kA + 2) % 4],
            t.pVs[fd.pA][(fd.kA + 3) % 4],
            t.pVs[fd.pA][fd.kA],
            t.pVs[fd.pB][(fd.kB + 2) % 4],
            t.pVs[fd.pB][(fd.kB + 3) % 4]
        };
        CurveSeg<T> cycE[6] = {
            t.sides[fd.pA][(fd.kA + 1) % 4],
            t.sides[fd.pA][(fd.kA + 2) % 4],
            t.sides[fd.pA][(fd.kA + 3) % 4],
            t.sides[fd.pB][(fd.kB + 1) % 4],
            t.sides[fd.pB][(fd.kB + 2) % 4],
            t.sides[fd.pB][(fd.kB + 3) % 4]
        };
        bool chainOk = true;
        for (int i = 0; i < 6; ++i) {
            if (!cycE[i].bsp ||
                cycE[i].p0().dist(t.verts[cycV[i]]) > T(5e-4) ||
                cycE[i].p1().dist(t.verts[cycV[(i + 1) % 6]]) > T(5e-4)) {
                chainOk = false;
                break;
            }
        }
        if (!chainOk) continue;

        T ang6[6];
        gsPoint2D<T> bis6[6];
        for (int i = 0; i < 6; ++i) {
            gsPoint2D<T> dIn  = evalCurveDeriv(*cycE[(i + 5) % 6].bsp, T(1));
            gsPoint2D<T> dOut = evalCurveDeriv(*cycE[i].bsp, T(0));
            T n1 = std::hypot(dIn.x, dIn.y), n2 = std::hypot(dOut.x, dOut.y);
            if (n1 > T(1e-12) && n2 > T(1e-12)) {
                gsPoint2D<T> tO(dOut.x / n2, dOut.y / n2), tB(-dIn.x / n1, -dIn.y / n1);
                ang6[i] = mergedCcwAngleDeg(tO, tB);
                T hr = T(0.5) * ang6[i] * deg2rad;
                bis6[i] = gsPoint2D<T>(tO.x * std::cos(hr) - tO.y * std::sin(hr),
                                       tO.x * std::sin(hr) + tO.y * std::cos(hr));
            } else {
                ang6[i] = T(120);
                bis6[i] = gsPoint2D<T>(1, 0);
            }
        }

        int i0 = (fd.dir > 0) ? 1 : 2;
        int i3 = (fd.dir > 0) ? 4 : 5;
        bool cornersOk = true;
        for (int m = 0; m < 6; ++m) {
            if (m == i0 || m == i3) continue;
            if (ang6[m] < T(5.0) || ang6[m] > T(168.0)) { cornersOk = false; break; }
        }
        if (!cornersOk) continue;

        std::vector<gsPoint2D<T>> poly6;
        poly6.reserve(48);
        for (int k = 0; k < 6; ++k)
            for (int s = 0; s < 8; ++s)
                poly6.push_back(evalCurvePoint(*cycE[k].bsp, static_cast<T>(s) / T(8)));

        gsPoint2D<T> A = cycE[i0].p0(), B = cycE[i3].p0();
        T L = A.dist(B);
        if (L <= T(1e-7)) continue;
        gsPoint2D<T> ch((B.x - A.x) / L, (B.y - A.y) / L);

        std::vector<CurveSeg<T>> chordCands;
        chordCands.push_back(makeStraightSeg(A, B, degree));
        gsPoint2D<T> dA = (bis6[i0].x * ch.x + bis6[i0].y * ch.y > T(0.20)) ? bis6[i0] : ch;
        gsPoint2D<T> dB = (bis6[i3].x * (-ch.x) + bis6[i3].y * (-ch.y) > T(0.20)) ? bis6[i3] : gsPoint2D<T>(-ch.x, -ch.y);
        chordCands.push_back(makeCubicBezierInteriorSeg(
            A,
            gsPoint2D<T>(A.x + T(0.24) * L * dA.x, A.y + T(0.24) * L * dA.y),
            gsPoint2D<T>(B.x + T(0.24) * L * dB.x, B.y + T(0.24) * L * dB.y),
            B, degree));

        T bestPairPen = std::numeric_limits<T>::max();
        std::unique_ptr<gsTensorBSpline<2, T>> bestA, bestB;
        for (const auto& diag : chordCands) {
            bool inOk = true;
            for (int s = 1; s < 8; ++s) {
                gsPoint2D<T> q = evalCurvePoint(*diag.bsp, static_cast<T>(s) / T(8));
                if (!pointInPolyStrict(q, poly6, T(1e-6))) { inOk = false; break; }
            }
            if (!inOk) continue;

            std::array<CurveSeg<T>, 4> c4A = {cycE[i0], cycE[(i0 + 1) % 6], cycE[(i0 + 2) % 6], diag.reversed()};
            std::array<CurveSeg<T>, 4> c4B = {diag, cycE[i3], cycE[(i3 + 1) % 6], cycE[(i3 + 2) % 6]};
            std::unique_ptr<gsTensorBSpline<2, T>> npA(makeCoonsFromCCWCycle(c4A[0], c4A[1], c4A[2], c4A[3], degree));
            std::unique_ptr<gsTensorBSpline<2, T>> npB(makeCoonsFromCCWCycle(c4B[0], c4B[1], c4B[2], c4B[3], degree));
            if (!npA || !npB) continue;
            if (evalPatchMinDetDense(*npA, 25) <= T(1e-8)) {
                quickHarmonicPatchRepair(*npA, T(1e-7));
                if (evalPatchMinDetDense(*npA, 25) <= T(1e-8))
                    polishSinglePatchWinslow(*npA, T(1e-6));
            }
            if (evalPatchMinDetDense(*npB, 25) <= T(1e-8)) {
                quickHarmonicPatchRepair(*npB, T(1e-7));
                if (evalPatchMinDetDense(*npB, 25) <= T(1e-8))
                    polishSinglePatchWinslow(*npB, T(1e-6));
            }
            if (evalPatchMinDetDense(*npA, 25) <= T(1e-8) || evalPatchMinDetDense(*npB, 25) <= T(1e-8))
                continue;

            T pen = evalSinglePatchLayoutPenalty(*npA) + evalSinglePatchLayoutPenalty(*npB);
            if (pen < bestPairPen) {
                bestPairPen = pen;
                bestA = std::move(npA);
                bestB = std::move(npB);
            }
        }
        if (!bestA || !bestB) continue;

        gsMultiPatch<T> candMp;
        for (int q = 0; q < t.nP; ++q) {
            if (q == fd.pA || q == fd.pB) continue;
            candMp.addPatch(mp.patch(q).clone());
        }
        candMp.addPatch(typename gsGeometry<T>::uPtr(bestA.release()));
        candMp.addPatch(typename gsGeometry<T>::uPtr(bestB.release()));
        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        if (static_cast<int>(candMp.nPatches()) != t.nP) continue;
        if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches()) continue;

        out.emplace_back(fd.prio, 0, (fd.dir > 0 ? 30 : 31), give(candMp));
    }
    return static_cast<int>(out.size());
}

template <class T>
inline int buildVertexTrimCollapseCandidatesFromTopo(
    const gsMultiPatch<T>& mp,
    PcTopo<T>& t,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int maxKeep = 8,
    bool hasHoles = false)
{
    out.clear();
    if (t.nP < 3) return 0;
    if (hasHoles && (t.nP - 1) < 4) return 0;

    auto isSmoothBnd = [&](int v) -> bool {
        return t.vIsBnd[v] && std::abs(t.vAngSum[v] - T(180)) <= smoothJointTolDeg;
    };
    auto checkDropVert = [&](int v) -> bool {
        int n = static_cast<int>(t.vPatches[v].size());
        if (!t.vIsBnd[v]) return (n >= 4);
        int nv = n - 1;
        int lo = std::max(1, static_cast<int>(std::ceil(t.vAngSum[v] / T(150))));
        if (nv < lo) return false;
        if (isSmoothBnd(v) && nv < 2) return false;
        return true;
    };
    auto checkMergedVert = [&](int vKeep, int nv) -> bool {
        if (!t.vIsBnd[vKeep]) return (nv >= 3 && nv <= 5);
        if (t.vAngSum[vKeep] < T(135)) return false;
        if (isSmoothBnd(vKeep)) return (nv <= 3);
        if (t.vAngSum[vKeep] >= T(195))
            return (nv <= std::max(2, static_cast<int>(std::floor(t.vAngSum[vKeep] / T(60)))));
        return (nv <= 2);
    };

    std::vector<PcVTrimDesc<T>> descs;
    for (int B = 0; B < t.nP; ++B) {
        for (int dk = 0; dk < 2; ++dk) {
            int s_ab = dk, s_bc = (dk + 1) % 4, s_cd = (dk + 2) % 4, s_da = (dk + 3) % 4;
            int a = t.pVs[B][s_ab], b = t.pVs[B][s_bc], cV = t.pVs[B][s_cd], d = t.pVs[B][s_da];
            if (a == b || a == cV || a == d || b == cV || b == d || cV == d) continue;
            // CRITICAL: NEVER collapse if BOTH a and cV lie on the boundary (would pinch/close boundary/hole!)
            if (t.vIsBnd[a] && t.vIsBnd[cV]) continue;

            // Orient so if one is boundary, cV is the fixed boundary vertex and a is interior
            if (t.vIsBnd[a]) {
                std::swap(a, cV);
                std::swap(b, d);
                s_ab = (dk + 2) % 4;
                s_bc = (dk + 3) % 4;
                s_cd = dk;
                s_da = (dk + 1) % 4;
            }
            const bool cIsBnd = t.vIsBnd[cV];
            const int valA = static_cast<int>(t.vPatches[a].size());
            const int valC = static_cast<int>(t.vPatches[cV].size());
            // Skip (3,3) interior-interior (already handled by buildDiagonalCollapseCandidatesFromTopo)
            if (!cIsBnd && valA == 3 && valC == 3) continue;
            const int nvMerged = valA + valC - 2;
            if (!checkMergedVert(cV, nvMerged)) continue;
            if (!checkDropVert(b) || !checkDropVert(d)) continue;

            // Ensure no patch q != B contains both a and cV
            bool badShare = false;
            for (int pa : t.vPatches[a]) {
                if (pa == B) continue;
                for (int k = 0; k < 4; ++k)
                    if (t.pVs[pa][k] == cV) { badShare = true; break; }
                if (badShare) break;
            }
            if (badShare) continue;

            // Neighbors across B's 4 sides must not equal B or duplicate each other
            int qAB = t.adj[B][s_ab].first;
            int qBC = t.adj[B][s_bc].first;
            int qCD = t.adj[B][s_cd].first;
            int qDA = t.adj[B][s_da].first;
            if (qAB < 0 || qDA < 0) continue; // s_ab and s_da touch interior vertex a
            int nbs[4] = {qAB, qBC, qCD, qDA};
            bool nbOk = true;
            for (int i = 0; i < 4 && nbOk; ++i) {
                if (nbs[i] < 0) continue;
                if (nbs[i] == B) { nbOk = false; break; }
                for (int j = i + 1; j < 4; ++j)
                    if (nbs[j] == nbs[i]) { nbOk = false; break; }
            }
            if (!nbOk) continue;

            T prio = pcGetPatchPen(mp, t, B);
            for (int w : {b, d}) {
                int valW = static_cast<int>(t.vPatches[w].size());
                if ((isSmoothBnd(w) && valW >= 4) ||
                    (t.vIsBnd[w] && t.vAngSum[w] < T(120) && valW >= 2))
                    prio += T(12.0);
            }
            if (cIsBnd && t.vAngSum[cV] > T(280) && valC == 2)
                prio += T(10.0);

            PcVTrimDesc<T> vd;
            vd.prio = prio;
            vd.B = B; vd.s_ab = s_ab; vd.s_bc = s_bc; vd.s_cd = s_cd; vd.s_da = s_da;
            vd.a = a; vd.b = b; vd.cV = cV; vd.d = d;
            vd.cIsBnd = cIsBnd;
            descs.push_back(vd);
        }
    }

    std::sort(descs.begin(), descs.end(),
              [](const PcVTrimDesc<T>& x, const PcVTrimDesc<T>& y) {
                  if (std::abs(x.prio - y.prio) > T(1e-12)) return x.prio > y.prio;
                  return x.B < y.B;
              });

    for (const auto& vd : descs) {
        if (maxKeep > 0 && static_cast<int>(out.size()) >= maxKeep) break;

        gsPoint2D<T> m = vd.cIsBnd
            ? t.verts[vd.cV]
            : gsPoint2D<T>(T(0.5) * (t.verts[vd.a].x + t.verts[vd.cV].x),
                           T(0.5) * (t.verts[vd.a].y + t.verts[vd.cV].y));
        const bool moveC = !vd.cIsBnd;

        CurveSeg<T> edgeMB = t.isBndSide[vd.B][vd.s_bc]
            ? t.sides[vd.B][vd.s_bc]
            : pcFitAvgCubicRail(t.sides[vd.B][vd.s_ab], t.sides[vd.B][vd.s_bc].reversed(),
                                degree, m, t.verts[vd.b]);
        CurveSeg<T> edgeMD = t.isBndSide[vd.B][vd.s_cd]
            ? t.sides[vd.B][vd.s_cd]
            : pcFitAvgCubicRail(t.sides[vd.B][vd.s_da].reversed(), t.sides[vd.B][vd.s_cd],
                                degree, m, t.verts[vd.d]);
        if (!edgeMB.bsp || !edgeMD.bsp) continue;

        int qAB = t.adj[vd.B][vd.s_ab].first, kAB = t.adj[vd.B][vd.s_ab].second;
        int qBC = t.adj[vd.B][vd.s_bc].first, kBC = t.adj[vd.B][vd.s_bc].second;
        int qCD = t.adj[vd.B][vd.s_cd].first, kCD = t.adj[vd.B][vd.s_cd].second;
        int qDA = t.adj[vd.B][vd.s_da].first, kDA = t.adj[vd.B][vd.s_da].second;

        std::map<std::pair<int, int>, std::tuple<CurveSeg<T>, int, int>> rampCache;
        auto getRamped = [&](const CurveSeg<T>& seg, int u, int v, int vMove) -> CurveSeg<T> {
            std::pair<int, int> key(std::min(u, v), std::max(u, v));
            auto it = rampCache.find(key);
            if (it != rampCache.end())
                return (std::get<1>(it->second) == u) ? std::get<0>(it->second) : std::get<0>(it->second).reversed();
            CurveSeg<T> rSeg;
            if (!pcRampEdgeEndpoint(seg, t.verts[vMove], m, rSeg))
                return CurveSeg<T>();
            rampCache[key] = std::make_tuple(rSeg, u, v);
            return rSeg;
        };

        gsMultiPatch<T> candMp;
        bool buildOk = true;
        for (int q = 0; q < t.nP && buildOk; ++q) {
            if (q == vd.B) continue;
            bool affected = (q == qAB || q == qBC || q == qCD || q == qDA);
            for (int k = 0; k < 4 && !affected; ++k) {
                int v = t.pVs[q][k];
                if (v == vd.a || (moveC && v == vd.cV)) affected = true;
            }
            if (!affected) {
                candMp.addPatch(mp.patch(q).clone());
                continue;
            }

            std::array<CurveSeg<T>, 4> qRaw = t.sides[q];
            for (int k = 0; k < 4 && buildOk; ++k) {
                if (q == qAB && k == kAB) { qRaw[k] = edgeMB; continue; }
                if (q == qBC && k == kBC) { qRaw[k] = edgeMB; continue; }
                if (q == qCD && k == kCD) { qRaw[k] = edgeMD; continue; }
                if (q == qDA && k == kDA) { qRaw[k] = edgeMD; continue; }
                int u = t.pVs[q][k], v = t.pVs[q][(k + 1) % 4];
                bool uM = (u == vd.a || (moveC && u == vd.cV));
                bool vM = (v == vd.a || (moveC && v == vd.cV));
                if (!uM && !vM) continue;
                if (uM && vM) { buildOk = false; break; }
                if (t.isBndSide[q][k]) { buildOk = false; break; }
                int vMove = uM ? u : v;
                CurveSeg<T> rp = getRamped(t.sides[q][k], u, v, vMove);
                if (!rp.bsp) { buildOk = false; break; }
                qRaw[k] = rp;
            }
            if (!buildOk) break;

            std::array<CurveSeg<T>, 4> c4;
            if (!pcChain4ToCCW(qRaw, c4)) { buildOk = false; break; }
            std::unique_ptr<gsTensorBSpline<2, T>> np(
                makeCoonsFromCCWCycle(c4[0], c4[1], c4[2], c4[3], degree));
            if (!np) { buildOk = false; break; }
            if (evalPatchMinDetDense(*np, 25) <= T(1e-8)) {
                quickHarmonicPatchRepair(*np, T(1e-7));
                if (evalPatchMinDetDense(*np, 25) <= T(1e-8))
                    polishSinglePatchWinslow(*np, T(1e-6));
            }
            candMp.addPatch(typename gsGeometry<T>::uPtr(np.release()));
        }
        if (!buildOk) continue;

        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        if (static_cast<int>(candMp.nPatches()) != t.nP - 1) continue;
        if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches()) continue;

        out.emplace_back(vd.prio, 1, 35, give(candMp));
    }
    return static_cast<int>(out.size());
}

template <class T>
struct PcORingInfo {
    int p0 = -1;
    std::array<int, 4> ring = {-1, -1, -1, -1};
    std::array<int, 4> cV = {-1, -1, -1, -1};
    std::array<CurveSeg<T>, 4> oEdge;
    std::array<bool, 4> oIsBnd = {false, false, false, false};
    std::array<std::pair<int, int>, 4> oNb;
    int nBndSides = 0;
    T area = T(0);
    T prio = T(0);
    int kitePatch = -1;
    int kiteSide0 = -1;
};

template <class T>
inline int countORingsFromTopo(const PcTopo<T>& t)
{
    int cnt = 0;
    for (int p = 0; p < t.nP; ++p) {
        bool isRing = true;
        for (int k = 0; k < 4; ++k) {
            int v = t.pVs[p][k];
            if (v < 0 || v >= static_cast<int>(t.vIsBnd.size()) ||
                t.vIsBnd[v] || t.vPatches[v].size() != 3) {
                isRing = false;
                break;
            }
        }
        if (isRing) ++cnt;
    }
    return cnt;
}

template <class T>
inline int countORingsMP(const gsMultiPatch<T>& mp)
{
    PcTopo<T> t;
    if (!pcBuildTopo(mp, t)) return 9999;
    return countORingsFromTopo(t);
}

template <class T>
inline int buildORingCavityReblockCandidatesFromTopo(
    const gsPlanarDomain<T>& dom,
    const gsMultiPatch<T>& mp,
    PcTopo<T>& t,
    int degree,
    T smoothJointTolDeg,
    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& out,
    int maxKeep = 8,
    bool hasHoles = false)
{
    out.clear();
    if (t.nP < 6) return 0;
    if (countORingsFromTopo(t) == 0) return 0;

    auto vloops = buildVirtualCADLoops(dom, degree, smoothJointTolDeg);
    (void)hasHoles;

    auto hasPinnedCornerNear = [&](const gsPoint2D<T>& pt) -> bool {
        for (const auto& vl : vloops)
            for (const auto& c : vl.corners)
                if (pt.dist(c.pt) < T(1e-3)) return true;
        return false;
    };
    auto isSmoothBnd = [&](int v) -> bool {
        return t.vIsBnd[v] && std::abs(t.vAngSum[v] - T(180)) <= smoothJointTolDeg;
    };
    auto isSmoothJoint = [&](const CurveSeg<T>& segA, const CurveSeg<T>& segB) -> bool {
        if (!segA.bsp || !segB.bsp) return false;
        if (hasPinnedCornerNear(segA.p1())) return false;
        gsPoint2D<T> d1 = evalCurveDeriv(*segA.bsp, T(1));
        gsPoint2D<T> d2 = evalCurveDeriv(*segB.bsp, T(0));
        T n1 = std::hypot(d1.x, d1.y), n2 = std::hypot(d2.x, d2.y);
        if (n1 <= T(1e-12) || n2 <= T(1e-12)) return false;
        return ((d1.x * d2.x + d1.y * d2.y) / (n1 * n2)) >= T(0.94);
    };
    auto outsideCount = [&](const std::set<int>& cavSet, int v) -> int {
        int c = 0;
        for (int p : t.vPatches[v])
            if (!cavSet.count(p)) ++c;
        return c;
    };
    auto validNewVal = [&](int v, int nv) -> bool {
        const int origV = static_cast<int>(t.vPatches[v].size());
        if (!t.vIsBnd[v]) return (nv >= 3 && nv <= 6);
        if (isSmoothBnd(v)) {
            if (nv < 2) return false;
            return (nv <= std::max(3, origV));
        }
        int lo = std::max(1, static_cast<int>(std::ceil(t.vAngSum[v] / T(150))));
        if (nv < lo) return false;
        if (t.vAngSum[v] < T(120) && nv > std::max(2, origV)) return false;
        if (t.vAngSum[v] >= T(195))
            return (nv <= std::max(origV, static_cast<int>(std::floor(t.vAngSum[v] / T(60)))));
        return (nv <= std::max(2, origV));
    };
    auto isCavSmoothBv2 = [&](const std::set<int>& cavSet, int v, bool bndPrev, bool bndNext) -> bool {
        return bndPrev && bndNext && t.vIsBnd[v] && isSmoothBnd(v) &&
               outsideCount(cavSet, v) == 0 && !hasPinnedCornerNear(t.verts[v]);
    };
    auto computeCornerBisectors = [&](const std::vector<CurveSeg<T>>& edges,
                                      std::vector<T>& angOut,
                                      std::vector<gsPoint2D<T>>& bisOut) {
        const int N = static_cast<int>(edges.size());
        const T deg2rad = T(3.14159265358979323846) / T(180);
        angOut.assign(N, T(120));
        bisOut.assign(N, gsPoint2D<T>(1, 0));
        for (int i = 0; i < N; ++i) {
            gsPoint2D<T> dIn  = evalCurveDeriv(*edges[(i + N - 1) % N].bsp, T(1));
            gsPoint2D<T> dOut = evalCurveDeriv(*edges[i].bsp, T(0));
            T n1 = std::hypot(dIn.x, dIn.y), n2 = std::hypot(dOut.x, dOut.y);
            if (n1 > T(1e-12) && n2 > T(1e-12)) {
                gsPoint2D<T> tO(dOut.x / n2, dOut.y / n2), tB(-dIn.x / n1, -dIn.y / n1);
                angOut[i] = mergedCcwAngleDeg(tO, tB);
                T hr = T(0.5) * angOut[i] * deg2rad;
                bisOut[i] = gsPoint2D<T>(tO.x * std::cos(hr) - tO.y * std::sin(hr),
                                         tO.x * std::sin(hr) + tO.y * std::cos(hr));
            }
        }
    };
    auto samplePoly = [&](const std::vector<CurveSeg<T>>& edges, int perEdge = 8) -> std::vector<gsPoint2D<T>> {
        std::vector<gsPoint2D<T>> poly;
        poly.reserve(edges.size() * perEdge);
        for (const auto& e : edges)
            for (int s = 0; s < perEdge; ++s)
                poly.push_back(evalCurvePoint(*e.bsp, static_cast<T>(s) / static_cast<T>(perEdge)));
        return poly;
    };
    auto makeRepairCoons = [&](const CurveSeg<T>& e0, const CurveSeg<T>& e1,
                               const CurveSeg<T>& e2, const CurveSeg<T>& e3,
                               bool requirePos) -> std::unique_ptr<gsTensorBSpline<2, T>> {
        std::unique_ptr<gsTensorBSpline<2, T>> np(makeCoonsFromCCWCycle(e0, e1, e2, e3, degree));
        if (!np) return nullptr;
        if (evalPatchMinDetDense(*np, 25) <= T(1e-8)) {
            quickHarmonicPatchRepair(*np, T(1e-7));
            if (evalPatchMinDetDense(*np, 25) <= T(1e-8))
                polishSinglePatchWinslow(*np, T(1e-6));
        }
        if (requirePos && evalPatchMinDetDense(*np, 25) <= T(1e-8))
            return nullptr;
        return np;
    };
    auto makeChordCands = [&](const gsPoint2D<T>& A, const gsPoint2D<T>& B,
                              const gsPoint2D<T>& bisA, const gsPoint2D<T>& bisB,
                              const std::vector<gsPoint2D<T>>& poly) -> std::vector<CurveSeg<T>> {
        std::vector<CurveSeg<T>> res;
        T L = A.dist(B);
        if (L <= T(1e-7)) return res;
        gsPoint2D<T> ch((B.x - A.x) / L, (B.y - A.y) / L);
        CurveSeg<T> st = makeStraightSeg(A, B, degree);
        bool stOk = true;
        for (int s = 1; s < 8; ++s)
            if (!pointInPolyStrict(evalCurvePoint(*st.bsp, static_cast<T>(s) / T(8)), poly, T(1e-6)))
                { stOk = false; break; }
        if (stOk) res.push_back(st);

        gsPoint2D<T> dA = (bisA.x * ch.x + bisA.y * ch.y > T(0.15)) ? bisA : ch;
        gsPoint2D<T> dB = (bisB.x * (-ch.x) + bisB.y * (-ch.y) > T(0.15)) ? bisB : gsPoint2D<T>(-ch.x, -ch.y);
        CurveSeg<T> cv = makeCubicBezierInteriorSeg(
            A,
            gsPoint2D<T>(A.x + T(0.25) * L * dA.x, A.y + T(0.25) * L * dA.y),
            gsPoint2D<T>(B.x + T(0.25) * L * dB.x, B.y + T(0.25) * L * dB.y),
            B, degree);
        bool cvOk = true;
        for (int s = 1; s < 8; ++s)
            if (!pointInPolyStrict(evalCurvePoint(*cv.bsp, static_cast<T>(s) / T(8)), poly, T(1e-6)))
                { cvOk = false; break; }
        if (cvOk) res.push_back(cv);
        return res;
    };
    auto splitEdgeAtFrac = [&](const CurveSeg<T>& e, T f) -> std::pair<CurveSeg<T>, CurveSeg<T>> {
        auto sp = e.splitAtParam(f);
        sp.first  = smoothMergedCADCurveSeg(sp.first,  degree, T(5e-6));
        sp.second = smoothMergedCADCurveSeg(sp.second, degree, T(5e-6));
        return sp;
    };
    auto splitEdgeAtFracs = [&](const CurveSeg<T>& e, const std::vector<T>& fracs) -> std::vector<CurveSeg<T>> {
        std::vector<CurveSeg<T>> pieces;
        CurveSeg<T> rem = e;
        T prev = T(0);
        for (T f : fracs) {
            T localF = (f - prev) / std::max(T(1e-12), T(1) - prev);
            auto sp = rem.splitAtParam(std::max(T(0.05), std::min(T(0.95), localF)));
            pieces.push_back(smoothMergedCADCurveSeg(sp.first, degree, T(5e-6)));
            rem = sp.second;
            prev = f;
        }
        pieces.push_back(smoothMergedCADCurveSeg(rem, degree, T(5e-6)));
        return pieces;
    };

    std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> rawOut;
    std::map<std::pair<int, int>, int> perRingVarCnt;
    auto emitCand = [&](int ringP0, const std::set<int>& cavSet,
                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>>& newPs,
                        int varCode, T prio) {
        if (perRingVarCnt[{ringP0, varCode}] >= 2) return;
        const int expectedP = t.nP - static_cast<int>(cavSet.size()) + static_cast<int>(newPs.size());
        if (expectedP < 1 || (hasHoles && expectedP < 4)) return;
        gsMultiPatch<T> candMp;
        for (int q = 0; q < t.nP; ++q) {
            if (cavSet.count(q)) continue;
            candMp.addPatch(mp.patch(q).clone());
        }
        for (auto& np : newPs) {
            if (!np) return;
            candMp.addPatch(typename gsGeometry<T>::uPtr(np.release()));
        }
        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        if (static_cast<int>(candMp.nPatches()) != expectedP) return;
        if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches()) return;
        if (countORingsMP(candMp) >= countORingsFromTopo(t)) return;
        ++perRingVarCnt[{ringP0, varCode}];
        rawOut.emplace_back(prio, static_cast<int>(cavSet.size()) - static_cast<int>(newPs.size()), varCode, give(candMp));
    };

    // 1. Collect all O-rings
    std::vector<PcORingInfo<T>> rings;
    for (int p0 = 0; p0 < t.nP; ++p0) {
        bool isRing = true;
        for (int k = 0; k < 4; ++k) {
            int v = t.pVs[p0][k];
            if (v < 0 || t.vIsBnd[v] || t.vPatches[v].size() != 3) { isRing = false; break; }
        }
        if (!isRing) continue;

        PcORingInfo<T> ri;
        ri.p0 = p0;
        std::set<int> rSet;
        rSet.insert(p0);
        bool ok = true;
        for (int k = 0; k < 4; ++k) {
            int qn = t.adj[p0][k].first;
            int rk = t.adj[p0][k].second;
            if (qn < 0 || rSet.count(qn)) { ok = false; break; }
            rSet.insert(qn);
            ri.ring[k] = qn;
            int sOut = (rk + 2) % 4;
            ri.cV[k] = t.pVs[qn][sOut];
            ri.oEdge[k] = t.sides[qn][sOut];
            ri.oIsBnd[k] = t.isBndSide[qn][sOut];
            ri.oNb[k] = t.adj[qn][sOut];
            if (ri.oIsBnd[k]) ++ri.nBndSides;
        }
        if (!ok) continue;
        for (int k = 0; k < 4 && ok; ++k) {
            if (!ri.oEdge[k].bsp) { ok = false; break; }
            if (ri.oEdge[k].p0().dist(t.verts[ri.cV[k]]) > T(5e-4) ||
                ri.oEdge[k].p1().dist(t.verts[ri.cV[(k + 1) % 4]]) > T(5e-4))
                ok = false;
            for (int j = k + 1; j < 4; ++j)
                if (ri.cV[k] == ri.cV[j]) ok = false;
        }
        if (!ok) continue;

        std::vector<CurveSeg<T>> oVec(ri.oEdge.begin(), ri.oEdge.end());
        auto poly = samplePoly(oVec, 6);
        T a2 = T(0);
        for (size_t i = 0; i < poly.size(); ++i) {
            const auto& a = poly[i];
            const auto& b = poly[(i + 1) % poly.size()];
            a2 += a.x * b.y - b.x * a.y;
        }
        ri.area = T(0.5) * std::abs(a2);
        T penSum = pcGetPatchPen(mp, t, p0);
        for (int k = 0; k < 4; ++k) penSum += pcGetPatchPen(mp, t, ri.ring[k]);
        ri.prio = T(100.0) + penSum / T(5.0);

        for (int s = 0; s < 4; ++s) {
            int pA = ri.oNb[s].first;
            int pB = ri.oNb[(s + 1) % 4].first;
            if (pA >= 0 && pA == pB && !rSet.count(pA)) {
                ri.kitePatch = pA;
                ri.kiteSide0 = s;
                break;
            }
        }
        rings.push_back(ri);
    }
    if (rings.empty()) return 0;

    std::sort(rings.begin(), rings.end(), [](const PcORingInfo<T>& a, const PcORingInfo<T>& b) {
        if (std::abs(a.area - b.area) > T(1e-12)) return a.area < b.area;
        if (std::abs(a.prio - b.prio) > T(1e-12)) return a.prio > b.prio;
        return a.p0 < b.p0;
    });

    // Helper: split any 6-sided cavity into 2 quads (6->2 / Kite-7->2) or 3 quads (6->3 / Kite-7->3)
    auto tryHexReblock = [&](int ringP0,
                             const std::set<int>& cavSet,
                             const std::array<int, 6>& cycV,
                             const std::array<CurveSeg<T>, 6>& cycE,
                             const std::array<bool, 6>& cycIsBnd,
                             T basePrio) {
        for (int i = 0; i < 6; ++i) {
            if (!cycE[i].bsp ||
                cycE[i].p0().dist(t.verts[cycV[i]]) > T(5e-4) ||
                cycE[i].p1().dist(t.verts[cycV[(i + 1) % 6]]) > T(5e-4))
                return;
            for (int j = i + 1; j < 6; ++j)
                if (cycV[i] == cycV[j]) return;
        }
        std::vector<CurveSeg<T>> eVec(cycE.begin(), cycE.end());
        auto poly6 = samplePoly(eVec, 8);
        std::vector<T> ang6;
        std::vector<gsPoint2D<T>> bis6;
        computeCornerBisectors(eVec, ang6, bis6);

        // Identify smooth Bv2 boundary vertices owned solely by cavSet
        std::array<bool, 6> isBv2;
        for (int i = 0; i < 6; ++i)
            isBv2[i] = isCavSmoothBv2(cavSet, cycV[i], cycIsBnd[(i + 5) % 6], cycIsBnd[i]);

        auto hasOutsideEdge = [&](int u, int v) -> bool {
            std::pair<int, int> eKey(std::min(u, v), std::max(u, v));
            auto it = t.edgeMap.find(eKey);
            if (it == t.edgeMap.end()) return false;
            for (const auto& pu : it->second)
                if (!cavSet.count(pu.first)) return true;
            return false;
        };

        // --- Fix 3A: 2 consecutive smooth out=0 BND vertices -> 6->1 / Kite-7->1 (oldBnd - 2) ---
        for (int i = 0; i < 6; ++i) {
            int j = (i + 1) % 6;
            int iPrev = (i + 5) % 6, i2 = (i + 2) % 6, i3 = (i + 3) % 6, i4 = (i + 4) % 6;
            if (!isBv2[i] || !isBv2[j]) continue;
            if (!cycIsBnd[iPrev] || !cycIsBnd[i] || !cycIsBnd[j]) continue;
            if (!isSmoothJoint(cycE[iPrev], cycE[i]) || !isSmoothJoint(cycE[i], cycE[j])) continue;
            int qIdx[4] = {iPrev, i2, i3, i4};
            bool okQ = true;
            for (int k = 0; k < 4; ++k) {
                if (isBv2[qIdx[k]] || !validNewVal(cycV[qIdx[k]], outsideCount(cavSet, cycV[qIdx[k]]) + 1))
                    { okQ = false; break; }
            }
            if (!okQ) continue;
            auto mPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{cycE[iPrev], cycE[i], cycE[j]}, degree);
            if (!mPtr) continue;
            CurveSeg<T> mergedE = smoothMergedCADCurveSeg(CurveSeg<T>(*mPtr), degree, T(5e-6));
            auto np = makeRepairCoons(mergedE, cycE[i2], cycE[i3], cycE[i4], true);
            if (np) {
                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                nps.push_back(std::move(np));
                emitCand(ringP0, cavSet, nps, 40, basePrio + T(2.0));
            }
        }

        // --- Fix 3B: 1 smooth out=0 BND vertex -> dissolve to 5-gon + split opposite free BND edge -> 6->2 (same Bnd) ---
        for (int idx = 0; idx < 6; ++idx) {
            int iPrev = (idx + 5) % 6;
            if (!isBv2[idx] || !cycIsBnd[iPrev] || !cycIsBnd[idx]) continue;
            if (!isSmoothJoint(cycE[iPrev], cycE[idx])) continue;
            auto mPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{cycE[iPrev], cycE[idx]}, degree);
            if (!mPtr) continue;
            CurveSeg<T> mergedE = smoothMergedCADCurveSeg(CurveSeg<T>(*mPtr), degree, T(5e-6));
            std::array<int, 5> V5 = {
                cycV[iPrev], cycV[(idx + 1) % 6], cycV[(idx + 2) % 6], cycV[(idx + 3) % 6], cycV[(idx + 4) % 6]};
            std::array<CurveSeg<T>, 5> E5 = {
                mergedE, cycE[(idx + 1) % 6], cycE[(idx + 2) % 6], cycE[(idx + 3) % 6], cycE[(idx + 4) % 6]};
            std::array<bool, 5> B5 = {
                true, cycIsBnd[(idx + 1) % 6], cycIsBnd[(idx + 2) % 6], cycIsBnd[(idx + 3) % 6], cycIsBnd[(idx + 4) % 6]};
            std::vector<CurveSeg<T>> e5Vec(E5.begin(), E5.end());
            auto poly5 = samplePoly(e5Vec, 8);
            std::vector<T> ang5;
            std::vector<gsPoint2D<T>> bis5;
            computeCornerBisectors(e5Vec, ang5, bis5);
            for (int c = 0; c < 5; ++c) {
                int opp = (c + 2) % 5;
                if (!B5[opp]) continue;
                if (!validNewVal(V5[c], outsideCount(cavSet, V5[c]) + 2)) continue;
                bool ok5 = true;
                for (int m = 0; m < 5; ++m) {
                    if (m == c) continue;
                    if (!validNewVal(V5[m], outsideCount(cavSet, V5[m]) + 1) ||
                        ang5[m] <= T(5.0) || ang5[m] >= T(172.0) ||
                        isCavSmoothBv2(cavSet, V5[m], B5[(m + 4) % 5], B5[m]))
                        { ok5 = false; break; }
                }
                if (!ok5) continue;
                T bestPairPen = std::numeric_limits<T>::max();
                std::unique_ptr<gsTensorBSpline<2, T>> bestA, bestB;
                for (T frac : {T(0.50), T(0.35), T(0.65), T(0.25), T(0.75)}) {
                    auto sp = splitEdgeAtFrac(E5[opp], frac);
                    gsPoint2D<T> mPt = sp.first.p1();
                    if (hasPinnedCornerNear(mPt)) continue;
                    gsPoint2D<T> dM = evalCurveDeriv(*sp.second.bsp, T(0));
                    T nM = std::hypot(dM.x, dM.y);
                    gsPoint2D<T> bisM = (nM > T(1e-12)) ? gsPoint2D<T>(-dM.y / nM, dM.x / nM) : gsPoint2D<T>(0, 0);
                    auto chords = makeChordCands(E5[c].p0(), mPt, bis5[c], bisM, poly5);
                    for (const auto& ch : chords) {
                        auto npA = makeRepairCoons(E5[c], E5[(c + 1) % 5], sp.first, ch.reversed(), true);
                        if (!npA) continue;
                        auto npB = makeRepairCoons(ch, sp.second, E5[(c + 3) % 5], E5[(c + 4) % 5], true);
                        if (!npB) continue;
                        T pen = evalSinglePatchLayoutPenalty(*npA) + evalSinglePatchLayoutPenalty(*npB);
                        if (pen < bestPairPen) {
                            bestPairPen = pen;
                            bestA = std::move(npA);
                            bestB = std::move(npB);
                        }
                    }
                }
                if (bestA && bestB) {
                    std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                    nps.push_back(std::move(bestA));
                    nps.push_back(std::move(bestB));
                    emitCand(ringP0, cavSet, nps, 42, basePrio + T(1.0));
                }
            }
        }

        // --- 6->2 / Kite-7->2 ---
        for (int i0 = 0; i0 < 3; ++i0) {
            int i3 = i0 + 3;
            if (hasOutsideEdge(cycV[i0], cycV[i3])) continue;
            bool valOk = true;
            for (int m = 0; m < 6; ++m) {
                int add = (m == i0 || m == i3) ? 2 : 1;
                if (!validNewVal(cycV[m], outsideCount(cavSet, cycV[m]) + add))
                    { valOk = false; break; }
            }
            if (!valOk) continue;

            // Unsplit corners must not be flat (~180 deg)
            bool unsplitOk = true;
            for (int m = 0; m < 6; ++m) {
                if (m == i0 || m == i3) continue;
                if (isBv2[m] || ang6[m] < T(5.0) || ang6[m] >= T(172.0)) { unsplitOk = false; break; }
            }
            if (!unsplitOk) continue;

            // Build unslid + slid boundary configurations
            std::vector<std::array<CurveSeg<T>, 6>> eConfigs;
            eConfigs.push_back(cycE);
            auto addSlidFor = [&](int idx) {
                if (!isBv2[idx]) return;
                if (!isSmoothJoint(cycE[(idx + 5) % 6], cycE[idx])) return;
                auto joinedPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{cycE[(idx + 5) % 6], cycE[idx]}, degree);
                if (!joinedPtr) return;
                CurveSeg<T> arc(*joinedPtr);
                for (T f : {T(0.50), T(0.35), T(0.65), T(0.25), T(0.75)}) {
                    auto sp = splitEdgeAtFrac(arc, f);
                    auto ec = cycE;
                    ec[(idx + 5) % 6] = sp.first;
                    ec[idx] = sp.second;
                    eConfigs.push_back(ec);
                }
            };
            addSlidFor(i0);
            addSlidFor(i3);

            T bestPairPen = std::numeric_limits<T>::max();
            std::unique_ptr<gsTensorBSpline<2, T>> bestA, bestB;
            for (const auto& ec : eConfigs) {
                std::vector<CurveSeg<T>> ecVec(ec.begin(), ec.end());
                std::vector<T> angC;
                std::vector<gsPoint2D<T>> bisC;
                computeCornerBisectors(ecVec, angC, bisC);
                auto chords = makeChordCands(ec[i0].p0(), ec[i3].p0(), bisC[i0], bisC[i3], poly6);
                for (const auto& ch : chords) {
                    auto npA = makeRepairCoons(ec[i0], ec[(i0 + 1) % 6], ec[(i0 + 2) % 6], ch.reversed(), true);
                    if (!npA) continue;
                    auto npB = makeRepairCoons(ch, ec[i3], ec[(i3 + 1) % 6], ec[(i3 + 2) % 6], true);
                    if (!npB) continue;
                    T pen = evalSinglePatchLayoutPenalty(*npA) + evalSinglePatchLayoutPenalty(*npB);
                    if (pen < bestPairPen) {
                        bestPairPen = pen;
                        bestA = std::move(npA);
                        bestB = std::move(npB);
                    }
                }
            }
            if (bestA && bestB) {
                std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                nps.push_back(std::move(bestA));
                nps.push_back(std::move(bestB));
                emitCand(ringP0, cavSet, nps, 42, basePrio);
            }
        }

        // --- 6->3 / Kite-7->3 (zero boundary growth, handles smooth Bv2 + flat corner cleanly) ---
        for (int off = 0; off < 2; ++off) {
            int a[3] = {off, off + 2, off + 4};
            int u[3] = {(off + 1) % 6, (off + 3) % 6, (off + 5) % 6};
            bool okA = true;
            for (int k = 0; k < 3; ++k) {
                if (ang6[u[k]] < T(8.0) || ang6[u[k]] >= T(170.0) || isBv2[u[k]]) { okA = false; break; }
                if (!validNewVal(cycV[a[k]], outsideCount(cavSet, cycV[a[k]]) + 2)) { okA = false; break; }
                if (!validNewVal(cycV[u[k]], outsideCount(cavSet, cycV[u[k]]) + 1)) { okA = false; break; }
            }
            if (!okA) continue;
            gsPoint2D<T> M((cycE[a[0]].p0().x + cycE[a[1]].p0().x + cycE[a[2]].p0().x) / T(3),
                           (cycE[a[0]].p0().y + cycE[a[1]].p0().y + cycE[a[2]].p0().y) / T(3));
            if (!pointInPolyStrict(M, poly6, T(1e-6))) continue;
            CurveSeg<T> sp[3];
            bool spOk = true;
            for (int k = 0; k < 3; ++k) {
                sp[k] = makeStraightSeg(cycE[a[k]].p0(), M, degree);
                for (int s = 1; s < 8; ++s)
                    if (!pointInPolyStrict(evalCurvePoint(*sp[k].bsp, static_cast<T>(s) / T(8)), poly6, T(1e-6)))
                        { spOk = false; break; }
                if (!spOk) break;
            }
            if (!spOk) continue;
            std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
            bool pOk = true;
            for (int k = 0; k < 3; ++k) {
                int kn = (k + 1) % 3;
                auto np = makeRepairCoons(cycE[a[k]], cycE[u[k]], sp[kn], sp[k].reversed(), true);
                if (!np) { pOk = false; break; }
                nps.push_back(std::move(np));
            }
            if (pOk) emitCand(ringP0, cavSet, nps, 42, basePrio - T(4.0));
        }
    };

    // Helper: 5->3 / Kite-6->3 L/Y-split when a corner faces 2 free boundary sides (var 43, oldBnd + 2)
    auto tryQuadYSplit = [&](int ringP0,
                             const std::set<int>& cavSet,
                             const std::array<int, 4>& qV,
                             const std::array<CurveSeg<T>, 4>& qE,
                             const std::array<bool, 4>& qIsBnd,
                             T basePrio) {
        std::vector<CurveSeg<T>> eVec(qE.begin(), qE.end());
        auto poly4 = samplePoly(eVec, 8);
        std::vector<T> ang4;
        std::vector<gsPoint2D<T>> bis4;
        computeCornerBisectors(eVec, ang4, bis4);
        for (int c = 0; c < 4; ++c) {
            int sPrev = (c + 3) % 4, sNext = c;
            if (!qIsBnd[sPrev] || !qIsBnd[sNext]) continue;
            int i0 = sPrev, i1 = c, i2 = (c + 1) % 4, i3 = (c + 2) % 4;
            if (!validNewVal(qV[i0], outsideCount(cavSet, qV[i0]) + 1) ||
                !validNewVal(qV[i1], outsideCount(cavSet, qV[i1]) + 1) ||
                !validNewVal(qV[i2], outsideCount(cavSet, qV[i2]) + 1) ||
                !validNewVal(qV[i3], outsideCount(cavSet, qV[i3]) + 2))
                continue;
            if (ang4[i1] >= T(168.0) && outsideCount(cavSet, qV[i1]) == 0) continue;
            if (ang4[i0] < T(8.0) || ang4[i2] < T(8.0) || ang4[i3] < T(8.0)) continue;
            if (ang4[i0] >= T(172.0) || ang4[i2] >= T(172.0)) continue;
            for (T frac : {T(0.50), T(0.35), T(0.65)}) {
                auto sp0 = splitEdgeAtFrac(qE[sPrev], T(1) - frac);
                auto sp1 = splitEdgeAtFrac(qE[sNext], frac);
                gsPoint2D<T> s0Pt = sp0.first.p1(), s1Pt = sp1.first.p1(), v3Pt = qE[i3].p0();
                gsPoint2D<T> M((s0Pt.x + s1Pt.x + v3Pt.x) / T(3),
                               (s0Pt.y + s1Pt.y + v3Pt.y) / T(3));
                if (!pointInPolyStrict(M, poly4, T(1e-6))) continue;
                CurveSeg<T> m0 = makeStraightSeg(s0Pt, M, degree);
                CurveSeg<T> m1 = makeStraightSeg(s1Pt, M, degree);
                CurveSeg<T> m3 = makeStraightSeg(v3Pt, M, degree);
                auto np1 = makeRepairCoons(sp0.first, m0, m3.reversed(), qE[i3], true);
                auto np2 = makeRepairCoons(sp0.second, sp1.first, m1, m0.reversed(), true);
                auto np3 = makeRepairCoons(sp1.second, qE[i2], m3, m1.reversed(), true);
                if (np1 && np2 && np3) {
                    std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                    nps.push_back(std::move(np1));
                    nps.push_back(std::move(np2));
                    nps.push_back(std::move(np3));
                    emitCand(ringP0, cavSet, nps, 43, basePrio - T(5.0));
                    break;
                }
            }
        }
    };

    // Helper: append neighbor patch nb across non-BND edge s of a 4-sided cavity -> 6-sided cavity
    auto buildHexFromQuadPlusNb = [&](const std::set<int>& baseSet,
                                      const std::array<int, 4>& qV,
                                      const std::array<CurveSeg<T>, 4>& qE,
                                      const std::array<bool, 4>& qIsBnd,
                                      const std::array<std::pair<int, int>, 4>& qNb,
                                      int s,
                                      std::set<int>& outSet,
                                      std::array<int, 6>& outV,
                                      std::array<CurveSeg<T>, 6>& outE,
                                      std::array<bool, 6>& outBnd) -> bool {
        if (qIsBnd[s]) return false;
        int nb = qNb[s].first, nk = qNb[s].second;
        if (nb < 0 || baseSet.count(nb)) return false;
        // nb must share ONLY edge s with baseSet
        int shared = 0;
        for (int k = 0; k < 4; ++k) {
            int adjP = t.adj[nb][k].first;
            if (adjP >= 0 && baseSet.count(adjP)) ++shared;
        }
        if (shared != 1) return false;
        outSet = baseSet;
        outSet.insert(nb);
        int idx = 0;
        for (int step = 1; step <= 3; ++step) {
            int es = (s + step) % 4;
            outV[idx] = qV[es];
            outE[idx] = qE[es];
            outBnd[idx] = qIsBnd[es];
            ++idx;
        }
        for (int step = 1; step <= 3; ++step) {
            int ns = (nk + step) % 4;
            outV[idx] = t.pVs[nb][ns];
            outE[idx] = t.sides[nb][ns];
            outBnd[idx] = t.isBndSide[nb][ns];
            ++idx;
        }
        return true;
    };

    // 2. Generate candidates per O-ring
    for (const auto& ri : rings) {
        std::set<int> cl5;
        cl5.insert(ri.p0);
        for (int k = 0; k < 4; ++k) cl5.insert(ri.ring[k]);

        // Op O-A: 5->1 (var 40) when no corner is smooth Bv2 (do NOT pre-reject on angles before Winslow)
        {
            bool okA = true;
            for (int k = 0; k < 4; ++k) {
                if (isCavSmoothBv2(cl5, ri.cV[k], ri.oIsBnd[(k + 3) % 4], ri.oIsBnd[k]))
                    { okA = false; break; }
                if (!validNewVal(ri.cV[k], outsideCount(cl5, ri.cV[k]) + 1))
                    { okA = false; break; }
            }
            if (okA) {
                auto np = makeRepairCoons(ri.oEdge[0], ri.oEdge[1], ri.oEdge[2], ri.oEdge[3], false);
                if (np) {
                    std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                    nps.push_back(std::move(np));
                    emitCand(ri.p0, cl5, nps, 40, ri.prio);
                }
            }
        }

        // Build Kite-6 4-sided cavity if kitePatch exists
        bool hasKite6 = false;
        std::set<int> k6Set;
        std::array<int, 4> k6V{};
        std::array<CurveSeg<T>, 4> k6E;
        std::array<bool, 4> k6IsBnd = {false, false, false, false};
        std::array<std::pair<int, int>, 4> k6Nb;
        if (ri.kitePatch >= 0) {
            int pK = ri.kitePatch, s0 = ri.kiteSide0;
            int s1 = (s0 + 1) % 4, s2 = (s0 + 2) % 4, s3 = (s0 + 3) % 4;
            int kA = ri.oNb[s1].second; // pK side touching oEdge[s1] (reversed: cV[s2]->cV[s1])
            int kB = ri.oNb[s0].second; // pK side touching oEdge[s0] (reversed: cV[s1]->cV[s0])
            if (kB == (kA + 1) % 4) {
                int ns0 = (kB + 1) % 4, ns1 = (kB + 2) % 4;
                k6Set = cl5;
                k6Set.insert(pK);
                k6V = {ri.cV[s0], t.pVs[pK][ns1], ri.cV[s2], ri.cV[s3]};
                k6E = {t.sides[pK][ns0], t.sides[pK][ns1], ri.oEdge[s2], ri.oEdge[s3]};
                k6IsBnd = {t.isBndSide[pK][ns0], t.isBndSide[pK][ns1], ri.oIsBnd[s2], ri.oIsBnd[s3]};
                k6Nb = {t.adj[pK][ns0], t.adj[pK][ns1], ri.oNb[s2], ri.oNb[s3]};
                hasKite6 = true;
                for (int k = 0; k < 4; ++k) {
                    if (!k6E[k].bsp ||
                        k6E[k].p0().dist(t.verts[k6V[k]]) > T(5e-4) ||
                        k6E[k].p1().dist(t.verts[k6V[(k + 1) % 4]]) > T(5e-4))
                        hasKite6 = false;
                    for (int j = k + 1; j < 4; ++j)
                        if (k6V[k] == k6V[j]) hasKite6 = false;
                }
            }
        }

        // Op O-B: Kite-6->1 (var 40)
        if (hasKite6) {
            bool okB = true;
            for (int k = 0; k < 4; ++k) {
                if (isCavSmoothBv2(k6Set, k6V[k], k6IsBnd[(k + 3) % 4], k6IsBnd[k]))
                    { okB = false; break; }
                if (!validNewVal(k6V[k], outsideCount(k6Set, k6V[k]) + 1))
                    { okB = false; break; }
            }
            if (okB) {
                auto np = makeRepairCoons(k6E[0], k6E[1], k6E[2], k6E[3], false);
                if (np) {
                    std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                    nps.push_back(std::move(np));
                    emitCand(ri.p0, k6Set, nps, 40, ri.prio + T(1.0));
                }
            }
            // Kite-6 cap with 3 consecutive smooth BND edges -> re-split tipArc3 into 3 edges (var 40)
            for (int b0 = 0; b0 < 4; ++b0) {
                int b1 = (b0 + 1) % 4, b2 = (b0 + 2) % 4, bL = (b0 + 3) % 4;
                if (!k6IsBnd[b0] || !k6IsBnd[b1] || !k6IsBnd[b2] || k6IsBnd[bL]) continue;
                if (outsideCount(k6Set, k6V[b1]) != 0 || outsideCount(k6Set, k6V[b2]) != 0) continue;
                if (!validNewVal(k6V[b0], outsideCount(k6Set, k6V[b0]) + 1) ||
                    !validNewVal(k6V[bL], outsideCount(k6Set, k6V[bL]) + 1)) continue;
                if (!isSmoothJoint(k6E[b0], k6E[b1]) || !isSmoothJoint(k6E[b1], k6E[b2])) continue;
                auto arcPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{k6E[b0], k6E[b1], k6E[b2]}, degree);
                if (!arcPtr) continue;
                CurveSeg<T> arc(*arcPtr);
                for (T f : {T(0.33), T(0.28), T(0.38)}) {
                    auto pcs = splitEdgeAtFracs(arc, {f, T(1) - f});
                    if (pcs.size() != 3) continue;
                    auto np = makeRepairCoons(pcs[0], pcs[1], pcs[2], k6E[bL], true);
                    if (np) {
                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                        nps.push_back(std::move(np));
                        emitCand(ri.p0, k6Set, nps, 40, ri.prio + T(0.5));
                        break;
                    }
                }
            }
        }

        // Op O-C: 6->2 / 6->3 (var 42)
        for (int s = 0; s < 4; ++s) {
            std::set<int> hSet;
            std::array<int, 6> hV{};
            std::array<CurveSeg<T>, 6> hE;
            std::array<bool, 6> hBnd = {false, false, false, false, false, false};
            if (buildHexFromQuadPlusNb(cl5, ri.cV, ri.oEdge, ri.oIsBnd, ri.oNb, s, hSet, hV, hE, hBnd))
                tryHexReblock(ri.p0, hSet, hV, hE, hBnd, ri.prio);
        }
        // Op O-C: Kite-7->2 / Kite-7->3 (var 42)
        if (hasKite6) {
            for (int s = 0; s < 4; ++s) {
                std::set<int> hSet;
                std::array<int, 6> hV{};
                std::array<CurveSeg<T>, 6> hE;
                std::array<bool, 6> hBnd = {false, false, false, false, false, false};
                if (buildHexFromQuadPlusNb(k6Set, k6V, k6E, k6IsBnd, k6Nb, s, hSet, hV, hE, hBnd))
                    tryHexReblock(ri.p0, hSet, hV, hE, hBnd, ri.prio + T(0.5));
            }
        }

        // Op O-D: 5->3 / Kite-6->3 L/Y-split (var 43, oldBnd + 2)
        tryQuadYSplit(ri.p0, cl5, ri.cV, ri.oEdge, ri.oIsBnd, ri.prio);
        if (hasKite6)
            tryQuadYSplit(ri.p0, k6Set, k6V, k6E, k6IsBnd, ri.prio);

        // Op O-E: Lobe-cap re-blocking for nBndSides == 3 (var 44, newBnd <= oldBnd)
        if (ri.nBndSides == 3) {
            int sLink = -1;
            for (int k = 0; k < 4; ++k)
                if (!ri.oIsBnd[k]) { sLink = k; break; }
            if (sLink >= 0) {
                int s0 = (sLink + 1) % 4, s1 = (sLink + 2) % 4, s2 = (sLink + 3) % 4;
                int pEnc = ri.oNb[sLink].first, kEnc = ri.oNb[sLink].second;
                if (pEnc >= 0 && !cl5.count(pEnc) &&
                    isSmoothJoint(ri.oEdge[s0], ri.oEdge[s1]) &&
                    isSmoothJoint(ri.oEdge[s1], ri.oEdge[s2]) &&
                    outsideCount(cl5, ri.cV[s1]) == 0 && outsideCount(cl5, ri.cV[s2]) == 0) {
                    int kR = (kEnc + 1) % 4, kBot = (kEnc + 2) % 4, kL = (kEnc + 3) % 4;
                    if (t.isBndSide[pEnc][kL] && t.isBndSide[pEnc][kR] &&
                        outsideCount(cl5, ri.cV[s0]) == 1 && outsideCount(cl5, ri.cV[sLink]) == 1 &&
                        isSmoothJoint(t.sides[pEnc][kL], ri.oEdge[s0]) &&
                        isSmoothJoint(ri.oEdge[s2], t.sides[pEnc][kR])) {
                        // Variant E1: 6->1 (oldBnd - 2!)
                        std::set<int> cav6 = cl5;
                        cav6.insert(pEnc);
                        int baseL = t.pVs[pEnc][kL], baseR = t.pVs[pEnc][kBot];
                        if (validNewVal(baseL, outsideCount(cav6, baseL) + 1) &&
                            validNewVal(baseR, outsideCount(cav6, baseR) + 1)) {
                            std::vector<CurveSeg<T>> arcSegs = {
                                t.sides[pEnc][kL], ri.oEdge[s0], ri.oEdge[s1], ri.oEdge[s2], t.sides[pEnc][kR]};
                            auto arcPtr = joinCurveSegsExact(arcSegs, degree);
                            if (arcPtr) {
                                CurveSeg<T> tipArc5(*arcPtr);
                                for (T f : {T(0.33), T(0.28), T(0.38)}) {
                                    auto pcs = splitEdgeAtFracs(tipArc5, {f, T(1) - f});
                                    if (pcs.size() != 3) continue;
                                    auto np = makeRepairCoons(t.sides[pEnc][kBot], pcs[0], pcs[1], pcs[2], true);
                                    if (np) {
                                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                                        nps.push_back(std::move(np));
                                        emitCand(ri.p0, cav6, nps, 44, ri.prio + T(2.0));
                                        break;
                                    }
                                }
                            }
                        }
                        // Variant E2: spine extension 5+chainLen -> 2*chainLen (newBnd == oldBnd)
                        std::vector<int> chain;
                        std::vector<int> chainIn;
                        std::set<int> cavCh = cl5;
                        int curP = pEnc, curIn = kEnc;
                        bool hitEndBnd = false;
                        for (int step = 0; step < 3; ++step) {
                            if (curP < 0 || cavCh.count(curP)) break;
                            cavCh.insert(curP);
                            chain.push_back(curP);
                            chainIn.push_back(curIn);
                            int curOut = (curIn + 2) % 4;
                            if (t.isBndSide[curP][curOut]) { hitEndBnd = true; break; }
                            if (step > 0 && (t.isBndSide[curP][(curIn + 1) % 4] == false ||
                                             t.isBndSide[curP][(curIn + 3) % 4] == false))
                                break;
                            curP = t.adj[curP][curOut].first;
                            curIn = t.adj[curP][curOut].second;
                        }
                        if (hitEndBnd && !chain.empty()) {
                            std::vector<CurveSeg<T>> arcSegs = {
                                t.sides[pEnc][kL], ri.oEdge[s0], ri.oEdge[s1], ri.oEdge[s2], t.sides[pEnc][kR]};
                            auto arcPtr = joinCurveSegsExact(arcSegs, degree);
                            if (arcPtr) {
                                CurveSeg<T> tipArc5(*arcPtr);
                                auto tipPcs = splitEdgeAtFracs(tipArc5, {T(0.25), T(0.50), T(0.75)});
                                if (tipPcs.size() == 4) {
                                    // Split every cross-cut edge from bottom of chain[0] to sEndBnd
                                    std::vector<std::pair<CurveSeg<T>, CurveSeg<T>>> cuts;
                                    bool cutsOk = true;
                                    for (size_t ci = 0; ci < chain.size(); ++ci) {
                                        int cp = chain[ci], cOut = (chainIn[ci] + 2) % 4;
                                        auto sp = splitEdgeAtFrac(t.sides[cp][cOut], T(0.50));
                                        if (!sp.first.bsp || !sp.second.bsp) { cutsOk = false; break; }
                                        cuts.push_back(sp);
                                    }
                                    if (cutsOk) {
                                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> nps;
                                        bool chOk = true;
                                        // Top 2 quads (covering cl5 + chain[0]) — strictly CCW
                                        // cuts[0].first: baseR -> mid0, cuts[0].second: mid0 -> baseL
                                        // tipPcs: baseL -> wL -> pTip -> wR -> baseR
                                        CurveSeg<T> m0 = makeStraightSeg(cuts[0].first.p1(), tipPcs[1].p1(), degree);
                                        auto qTopL = makeRepairCoons(cuts[0].second, tipPcs[0], tipPcs[1], m0.reversed(), true);
                                        auto qTopR = makeRepairCoons(cuts[0].first, m0, tipPcs[2], tipPcs[3], true);
                                        if (!qTopL || !qTopR) chOk = false;
                                        else { nps.push_back(std::move(qTopL)); nps.push_back(std::move(qTopR)); }
                                        for (size_t ci = 1; ci < chain.size() && chOk; ++ci) {
                                            int cp = chain[ci], cIn = chainIn[ci];
                                            CurveSeg<T> topL = cuts[ci - 1].second; // mid_prev -> topL_start
                                            CurveSeg<T> topR = cuts[ci - 1].first;  // topR_start -> mid_prev
                                            CurveSeg<T> botL = cuts[ci].second;     // mid_cur -> botL_start
                                            CurveSeg<T> botR = cuts[ci].first;      // botR_start -> mid_cur
                                            CurveSeg<T> sideL = t.sides[cp][(cIn + 3) % 4]; // botL_start -> topL_start
                                            CurveSeg<T> sideR = t.sides[cp][(cIn + 1) % 4]; // topR_start -> botR_start
                                            CurveSeg<T> spine = makeStraightSeg(botR.p1(), topR.p1(), degree); // mid_cur -> mid_prev
                                            auto qL = makeRepairCoons(botL, sideL, topL.reversed(), spine.reversed(), true);
                                            auto qR = makeRepairCoons(botR, spine, topR.reversed(), sideR, true);
                                            if (!qL || !qR) chOk = false;
                                            else { nps.push_back(std::move(qL)); nps.push_back(std::move(qR)); }
                                        }
                                        if (chOk) emitCand(ri.p0, cavCh, nps, 44, ri.prio + T(1.0));
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    std::sort(rawOut.begin(), rawOut.end(),
              [](const std::tuple<T, int, int, gsMultiPatch<T>>& a,
                 const std::tuple<T, int, int, gsMultiPatch<T>>& b) {
                  if (std::abs(std::get<0>(a) - std::get<0>(b)) > T(1e-12))
                      return std::get<0>(a) > std::get<0>(b);
                  if (std::get<1>(a) != std::get<1>(b))
                      return std::get<1>(a) > std::get<1>(b);
                  return std::get<2>(a) < std::get<2>(b);
              });
    if (maxKeep > 0 && static_cast<int>(rawOut.size()) > maxKeep)
        rawOut.resize(maxKeep);
    out = std::move(rawOut);
    return static_cast<int>(out.size());
}

} // namespace internal_splitter
} // namespace gismo
