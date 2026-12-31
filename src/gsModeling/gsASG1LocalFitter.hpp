/** @file gsASG1LocalFitter.hpp
    @brief Implementation of local AS-G1 multi-patch spline surface fitter.
    Based on: Farahat, Kapl, Kosmac, Vitrih (2024), Computers and Mathematics with Applications 168, 46-57.
*/

#pragma once

#include <gsModeling/gsASG1LocalFitter.h>
#include <gsAssembler/gsGaussRule.h>
#include <gsMatrix/gsSparseSolver.h>
#include <iostream>
#include <iomanip>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>

namespace gismo
{

template <class T>
typename gsASG1LocalFitter<T>::SideInfo gsASG1LocalFitter<T>::getSideInfo(boxSide s)
{
    SideInfo si;
    si.nDir = s.direction();
    si.tDir = 1 - si.nDir;
    si.par = s.parameter();
    si.nSign = si.par ? T(-1) : T(1);
    return si;
}

template <class T>
void gsASG1LocalFitter<T>::mapInterfaceParam(const patchSide& ps, bool reversed, T xi,
                                             T& u, T& v, T& tSign)
{
    SideInfo si = getSideInfo(ps.side());
    T t = reversed ? (T(1) - xi) : xi;
    tSign = reversed ? T(-1) : T(1);
    if (si.nDir == 0) {
        u = si.par ? T(1) : T(0);
        v = t;
    } else {
        u = t;
        v = si.par ? T(1) : T(0);
    }
}

template <class T>
void gsASG1LocalFitter<T>::evalSTangAndNorm(const gsGeometry<T>& patch, const patchSide& ps,
                                          bool reversed, T xi,
                                          gsVector<T>& nVec, gsVector<T>& tVec)
{
    T u, v, tSign;
    mapInterfaceParam(ps, reversed, xi, u, v, tSign);
    SideInfo si = getSideInfo(ps.side());

    gsMatrix<T> pt(2, 1);
    pt << u, v;
    gsMatrix<T> d = patch.deriv(pt);
    gsVector<T> du(2), dv(2);
    du << d(0, 0), d(2, 0);
    dv << d(1, 0), d(3, 0);

    if (si.nDir == 0) {
        nVec = si.nSign * du;
        tVec = tSign * dv;
    } else {
        nVec = si.nSign * dv;
        tVec = tSign * du;
    }
}

template <class T>
gsSparseMatrix<T> gsASG1LocalFitter<T>::collocationMatrix(const gsBSplineBasis<T> &basis,
                                                         const gsMatrix<T> &pts,
                                                         index_t derivative)
{
    gsMatrix<T> vals;
    if (derivative == 0)
        vals = basis.eval(pts);
    else if (derivative == 1)
        vals = basis.deriv(pts);
    else if (derivative == 2)
        vals = basis.deriv2(pts);
    else
        GISMO_ERROR("Invalid derivative order.");

    gsMatrix<index_t> idx = basis.active(pts);
    gsSparseEntries<T> entries;
    entries.reserve(vals.rows() * vals.cols());
    for (int i = 0; i < vals.cols(); ++i)
        for (int j = 0; j < vals.rows(); ++j)
            entries.add(i, idx(j, i), vals(j, i));
    gsSparseMatrix<T> C(pts.cols(), basis.size());
    C.setFrom(entries);
    return C;
}

template <class T>
gsASG1LocalFitter<T>::gsASG1LocalFitter(const gsMultiPatch<T>& target_surface,
                                       short_t degree,
                                       short_t regularity,
                                       index_t num_inner_knots)
    : m_target(target_surface),
      m_p(degree),
      m_r(regularity),
      m_k(num_inner_knots),
      m_sigma(T(1) / (degree * (num_inner_knots + 1))),
      m_max_res_a(T(0)),
      m_max_res_b(T(0))
{
    GISMO_ASSERT(m_p >= 3, "Degree p must be >= 3.");
    GISMO_ASSERT(m_r >= 1 && m_r <= m_p - 2, "Regularity r must satisfy 1 <= r <= p - 2.");
    GISMO_ASSERT(m_k >= (5 - m_p + (m_p - m_r - 2)) / (m_p - m_r - 1), "Insufficient inner knots.");

    m_kv = gsKnotVector<T>(T(0), T(1), m_k, m_p + 1, m_p - m_r);
    gsBSplineBasis<T> b1D(m_kv);
    m_n = b1D.size();
    m_n2 = m_n * m_n;

    index_t nP = m_target.nPatches();
    m_patchCP.resize(nP, gsMatrix<T>::Zero(m_n2, 2));
    m_patchCP_fixed.resize(nP, std::vector<bool>(m_n2, false));
}

template <class T>
std::vector<typename gsASG1LocalFitter<T>::OrderedVertexPatch>
gsASG1LocalFitter<T>::orderVertexPatches(const std::vector<patchCorner>& cornerList) const
{
    int val = cornerList.size();
    if (val == 1) {
        std::vector<patchSide> sides;
        cornerList[0].getContainingSides(2, sides);
        OrderedVertexPatch ovp;
        ovp.pc = cornerList[0];
        ovp.side_prev = sides[0]; ovp.is_boundary_prev = true;
        ovp.side_next = sides[1]; ovp.is_boundary_next = true;
        ovp.dir_prev = getSideInfo(sides[0].side()).tDir;
        ovp.dir_next = getSideInfo(sides[1].side()).tDir;
        bool u_par = (ovp.pc.m_index - 1) & 1;
        bool v_par = ((ovp.pc.m_index - 1) >> 1) & 1;
        ovp.sign_prev = (ovp.dir_prev == 0) ? (u_par ? T(-1) : T(1)) : (v_par ? T(-1) : T(1));
        ovp.sign_next = (ovp.dir_next == 0) ? (u_par ? T(-1) : T(1)) : (v_par ? T(-1) : T(1));
        return {ovp};
    }

    std::map<std::pair<int, int>, patchSide> ifMap;
    for (auto it = m_target.iBegin(); it != m_target.iEnd(); ++it) {
        ifMap[{it->first().patch, it->first().side().m_index}] = it->second();
        ifMap[{it->second().patch, it->second().side().m_index}] = it->first();
    }

    struct Node {
        patchCorner pc;
        patchSide s0, s1;
        int neighbor0, neighbor1;
    };
    std::vector<Node> nodes(val);
    for (int i = 0; i < val; ++i) {
        nodes[i].pc = cornerList[i];
        std::vector<patchSide> sides;
        cornerList[i].getContainingSides(2, sides);
        nodes[i].s0 = sides[0];
        nodes[i].s1 = sides[1];
        nodes[i].neighbor0 = -1;
        nodes[i].neighbor1 = -1;

        auto it0 = ifMap.find({sides[0].patch, sides[0].side().m_index});
        if (it0 != ifMap.end()) {
            for (int j = 0; j < val; ++j) {
                if (j != i && cornerList[j].patch == it0->second.patch) {
                    nodes[i].neighbor0 = j;
                    break;
                }
            }
        }
        auto it1 = ifMap.find({sides[1].patch, sides[1].side().m_index});
        if (it1 != ifMap.end()) {
            for (int j = 0; j < val; ++j) {
                if (j != i && cornerList[j].patch == it1->second.patch) {
                    nodes[i].neighbor1 = j;
                    break;
                }
            }
        }
    }

    int startIdx = 0;
    bool is_boundary_vertex = false;
    for (int i = 0; i < val; ++i) {
        if (nodes[i].neighbor0 == -1 || nodes[i].neighbor1 == -1) {
            startIdx = i;
            is_boundary_vertex = true;
            break;
        }
    }

    std::vector<int> chain;
    std::vector<bool> visited(val, false);
    int curr = startIdx;
    chain.push_back(curr);
    visited[curr] = true;

    int lastSideUsed = -1;
    if (is_boundary_vertex) {
        lastSideUsed = (nodes[curr].neighbor0 == -1) ? 0 : 1;
    }

    for (int step = 1; step < val; ++step) {
        int next = -1;
        int nextSideUsed = -1;
        if (lastSideUsed == 0) {
            next = nodes[curr].neighbor1;
            nextSideUsed = 1;
        } else if (lastSideUsed == 1) {
            next = nodes[curr].neighbor0;
            nextSideUsed = 0;
        } else {
            if (nodes[curr].neighbor0 != -1 && !visited[nodes[curr].neighbor0]) {
                next = nodes[curr].neighbor0;
                nextSideUsed = 0;
            } else if (nodes[curr].neighbor1 != -1 && !visited[nodes[curr].neighbor1]) {
                next = nodes[curr].neighbor1;
                nextSideUsed = 1;
            }
        }

        if (next == -1 || visited[next]) break;
        chain.push_back(next);
        visited[next] = true;

        if (nodes[next].neighbor0 == curr)
            lastSideUsed = 0;
        else if (nodes[next].neighbor1 == curr)
            lastSideUsed = 1;
        else
            lastSideUsed = -1;

        curr = next;
    }

    if ((int)chain.size() < val) {
        for (int i = 0; i < val; ++i)
            if (!visited[i]) chain.push_back(i);
    }

    std::vector<OrderedVertexPatch> ordered(val);
    for (int i = 0; i < val; ++i) {
        int idx = chain[i];
        ordered[i].pc = nodes[idx].pc;
        std::vector<patchSide> sides;
        nodes[idx].pc.getContainingSides(2, sides);

        if (i == 0 && is_boundary_vertex) {
            if (nodes[idx].neighbor0 == -1) {
                ordered[i].side_prev = nodes[idx].s0;
                ordered[i].side_next = nodes[idx].s1;
                ordered[i].is_boundary_prev = true;
                ordered[i].is_boundary_next = (nodes[idx].neighbor1 == -1);
            } else {
                ordered[i].side_prev = nodes[idx].s1;
                ordered[i].side_next = nodes[idx].s0;
                ordered[i].is_boundary_prev = true;
                ordered[i].is_boundary_next = (nodes[idx].neighbor0 == -1);
            }
        } else {
            int prevIdx = chain[(i - 1 + val) % val];
            if (nodes[idx].neighbor0 == prevIdx) {
                ordered[i].side_prev = nodes[idx].s0;
                ordered[i].side_next = nodes[idx].s1;
                ordered[i].is_boundary_prev = false;
                ordered[i].is_boundary_next = (nodes[idx].neighbor1 == -1);
            } else {
                ordered[i].side_prev = nodes[idx].s1;
                ordered[i].side_next = nodes[idx].s0;
                ordered[i].is_boundary_prev = false;
                ordered[i].is_boundary_next = (nodes[idx].neighbor0 == -1);
            }
        }

        ordered[i].dir_prev = getSideInfo(ordered[i].side_prev.side()).tDir;
        ordered[i].dir_next = getSideInfo(ordered[i].side_next.side()).tDir;

        bool u_par = (ordered[i].pc.m_index - 1) & 1;
        bool v_par = ((ordered[i].pc.m_index - 1) >> 1) & 1;
        ordered[i].sign_prev = (ordered[i].dir_prev == 0) ? (u_par ? T(-1) : T(1)) : (v_par ? T(-1) : T(1));
        ordered[i].sign_next = (ordered[i].dir_next == 0) ? (u_par ? T(-1) : T(1)) : (v_par ? T(-1) : T(1));
    }

    return ordered;
}

template <class T>
void gsASG1LocalFitter<T>::step0_computeGluingFunctions()
{
    index_t nI = m_target.nInterfaces();
    m_gluing.resize(nI);

    auto det2D = [](const gsVector<T>& a, const gsVector<T>& b) -> T {
        return a(0) * b(1) - a(1) * b(0);
    };

    auto computeEndpointGluing = [&](const gsVector<T>& n1, const gsVector<T>& t1,
                                     const gsVector<T>& n2, const gsVector<T>& t2,
                                     T& a1Out, T& a2Out, T& b1Out, T& b2Out) {
        T d1 = det2D(n1, t1);
        T d2 = det2D(n2, t2);
        T a1_raw = std::max(std::abs(d1), T(1e-12));
        T a2_raw = std::max(std::abs(d2), T(1e-12));
        if (d1 * d2 < T(0)) {
            T s1 = (d1 >= T(0)) ? T(1) : T(-1);
            T C = s1 * det2D(n1, n2);
            T denom = a1_raw * a1_raw + a2_raw * a2_raw;
            b1Out = C * a2_raw / denom;
            b2Out = C * a1_raw / denom;
        } else {
            T t1sq = std::max(t1.squaredNorm(), T(1e-24));
            T t2sq = std::max(t2.squaredNorm(), T(1e-24));
            b1Out = n1.dot(t1) / t1sq;
            b2Out = n2.dot(t2) / t2sq;
        }
        T scale = T(2) / (a1_raw + a2_raw);
        a1Out = a1_raw * scale;
        a2Out = a2_raw * scale;
    };

    index_t interfIdx = 0;
    for (auto it = m_target.iBegin(); it != m_target.iEnd(); ++it, ++interfIdx) {
        const boundaryInterface& bi = *it;
        m_gluing[interfIdx].ps1 = bi.first();
        m_gluing[interfIdx].ps2 = bi.second();

        SideInfo si1 = getSideInfo(bi.first().side());
        bool flipped = !bi.dirOrientation(bi.first(), si1.tDir);
        m_gluing[interfIdx].reversed1 = false;
        m_gluing[interfIdx].reversed2 = flipped;

        gsVector<T> n1_0, t1_0, n1_1, t1_1;
        gsVector<T> n2_0, t2_0, n2_1, t2_1;

        evalSTangAndNorm(m_target.patch(bi.first().patch), bi.first(), false, T(0), n1_0, t1_0);
        evalSTangAndNorm(m_target.patch(bi.first().patch), bi.first(), false, T(1), n1_1, t1_1);
        evalSTangAndNorm(m_target.patch(bi.second().patch), bi.second(), flipped, T(0), n2_0, t2_0);
        evalSTangAndNorm(m_target.patch(bi.second().patch), bi.second(), flipped, T(1), n2_1, t2_1);

        computeEndpointGluing(n1_0, t1_0, n2_0, t2_0,
                              m_gluing[interfIdx].a0_1, m_gluing[interfIdx].a0_2,
                              m_gluing[interfIdx].b0_1, m_gluing[interfIdx].b0_2);
        computeEndpointGluing(n1_1, t1_1, n2_1, t2_1,
                              m_gluing[interfIdx].a1_1, m_gluing[interfIdx].a1_2,
                              m_gluing[interfIdx].b1_1, m_gluing[interfIdx].b1_2);

        T u0, v0, ts0, u1, v1, ts1;
        mapInterfaceParam(bi.first(), false, T(0), u0, v0, ts0);
        mapInterfaceParam(bi.first(), false, T(1), u1, v1, ts1);
        gsMatrix<T> pt0(2, 1), pt1(2, 1);
        pt0 << u0, v0;
        pt1 << u1, v1;
        m_gluing[interfIdx].P0 = m_target.patch(bi.first().patch).eval(pt0);
        m_gluing[interfIdx].P1 = m_target.patch(bi.first().patch).eval(pt1);
    }

    // Even-valence near-orthogonal interior vertex compatibility projection:
    // enforces the exact 2-equation alternating-sum compatibility condition R_V = 0
    // by minimally adjusting far-endpoint (a, b) with high protection on multi-patch
    // boundary fans and odd-valence interior vertices.
    const auto& vertices = m_target.topology().vertices();
    const int nVerts = static_cast<int>(vertices.size());
    std::vector<gsVector<T>> vPos(nVerts);
    std::vector<int> vVal(nVerts, 0);
    std::vector<bool> vIsInterior(nVerts, false);
    std::vector<bool> isEvenOrthoInt(nVerts, false);
    std::vector<std::vector<OrderedVertexPatch>> vOrd(nVerts);
    for (int vId = 0; vId < nVerts; ++vId) {
        vOrd[vId] = orderVertexPatches(vertices[vId]);
        const auto& ord = vOrd[vId];
        vVal[vId] = static_cast<int>(ord.size());
        if (ord.empty()) continue;
        int p0 = ord[0].pc.patch;
        bool u_par0 = (ord[0].pc.m_index - 1) & 1;
        bool v_par0 = ((ord[0].pc.m_index - 1) >> 1) & 1;
        gsMatrix<T> ptCorner(2, 1);
        ptCorner << (u_par0 ? T(1) : T(0)), (v_par0 ? T(1) : T(0));
        vPos[vId] = m_target.patch(p0).eval(ptCorner);
        bool allInt = (vVal[vId] >= 2);
        for (const auto& o : ord)
            if (o.is_boundary_prev || o.is_boundary_next) { allInt = false; break; }
        vIsInterior[vId] = allInt;
        if (allInt && vVal[vId] >= 4 && (vVal[vId] % 2 == 0))
            isEvenOrthoInt[vId] = true;
    }

    auto findVert = [&](const gsVector<T>& P) -> int {
        int best = -1;
        T bestD = T(1e-4);
        for (int vId = 0; vId < nVerts; ++vId) {
            if (vPos[vId].size() != 2) continue;
            T d = (vPos[vId] - P).norm();
            if (d < bestD) { bestD = d; best = vId; }
        }
        return best;
    };

    std::vector<int> ifV0(nI, -1), ifV1(nI, -1);
    std::map<std::pair<int, int>, int> sideToIf;
    for (index_t m = 0; m < nI; ++m) {
        const auto& gd = m_gluing[m];
        sideToIf[{static_cast<int>(gd.ps1.patch), static_cast<int>(gd.ps1.side().m_index)}] = static_cast<int>(m);
        sideToIf[{static_cast<int>(gd.ps2.patch), static_cast<int>(gd.ps2.side().m_index)}] = static_cast<int>(m);
        ifV0[m] = findVert(gd.P0);
        ifV1[m] = findVert(gd.P1);
        if (ifV0[m] >= 0 && isEvenOrthoInt[ifV0[m]]) {
            if (std::max(std::abs(gd.b0_1), std::abs(gd.b0_2)) >= T(0.15))
                isEvenOrthoInt[ifV0[m]] = false;
        }
        if (ifV1[m] >= 0 && isEvenOrthoInt[ifV1[m]]) {
            if (std::max(std::abs(gd.b1_1), std::abs(gd.b1_2)) >= T(0.15))
                isEvenOrthoInt[ifV1[m]] = false;
        }
    }

    // Guard against Winslow-compressed interface speed |t| blowing up |b| at unconstrained Bv2 corners:
    // scaling (b1, b2) by 1/s leaves (a1, a2) invariant and corresponds to uniformizing |t| -> s*|t|.
    for (index_t m = 0; m < nI; ++m) {
        auto& gd = m_gluing[m];
        auto clampBv2B = [](T& b1, T& b2) {
            T bMax = std::max(std::abs(b1), std::abs(b2));
            if (bMax > T(0.85)) {
                T sc = std::max(T(0.40), T(0.85) / bMax);
                b1 *= sc;
                b2 *= sc;
            }
        };
        if (ifV0[m] >= 0 && !vIsInterior[ifV0[m]] && vVal[ifV0[m]] <= 2)
            clampBv2B(gd.b0_1, gd.b0_2);
        if (ifV1[m] >= 0 && !vIsInterior[ifV1[m]] && vVal[ifV1[m]] <= 2)
            clampBv2B(gd.b1_1, gd.b1_2);
    }

    // Zero b on interfaces connecting two even-valence near-orthogonal interior vertices
    for (index_t m = 0; m < nI; ++m) {
        auto& gd = m_gluing[m];
        int v0 = ifV0[m], v1 = ifV1[m];
        if (v0 < 0 || v1 < 0) continue;
        if (isEvenOrthoInt[v0] && isEvenOrthoInt[v1]) {
            gd.b0_1 = T(0); gd.b1_1 = T(0);
            gd.b0_2 = T(0); gd.b1_2 = T(0);
        }
    }

    std::vector<T> origB0_1(nI), origB1_1(nI), origB0_2(nI), origB1_2(nI);
    for (index_t m = 0; m < nI; ++m) {
        origB0_1[m] = m_gluing[m].b0_1;
        origB1_1[m] = m_gluing[m].b1_1;
        origB0_2[m] = m_gluing[m].b0_2;
        origB1_2[m] = m_gluing[m].b1_2;
    }

    const bool asg1Dbg = (std::getenv("GISMO_ASG1_DEBUG") != nullptr);
    const T pi = T(3.14159265358979323846);
    struct IncEdgeCompat {
        int m;
        bool atStart;
        bool nextIsSide1;
        int farV;
        T signJ;
        T bSign;
        T sJ;
        gsVector<T> tOut;
        gsVector<T> nNext;
        gsVector<T> f1J;
        T wB, wA, wL, wG;
        bool isProtected;
    };

    auto evalEdgeContrib = [&](const IncEdgeCompat& ie, gsVector<T>& outR,
                               gsVector<T>& outColB, gsVector<T>& outColA,
                               gsVector<T>& outColL, gsVector<T>& outColG,
                               T& a0n, T& a0p, T& a1n, T& a1p,
                               T& b0n_o, T& b0p_o, T& b1n_o, T& b1p_o) {
        const auto& gd = m_gluing[ie.m];
        if (ie.atStart) {
            if (ie.nextIsSide1) {
                a0n = gd.a0_1; a0p = gd.a0_2; a1n = gd.a1_1; a1p = gd.a1_2;
                b0n_o = ie.bSign * gd.b0_1; b0p_o = ie.bSign * gd.b0_2;
                b1n_o = ie.bSign * gd.b1_1; b1p_o = ie.bSign * gd.b1_2;
            } else {
                a0n = gd.a0_2; a0p = gd.a0_1; a1n = gd.a1_2; a1p = gd.a1_1;
                b0n_o = ie.bSign * gd.b0_2; b0p_o = ie.bSign * gd.b0_1;
                b1n_o = ie.bSign * gd.b1_2; b1p_o = ie.bSign * gd.b1_1;
            }
        } else {
            if (ie.nextIsSide1) {
                a0n = gd.a1_1; a0p = gd.a1_2; a1n = gd.a0_1; a1p = gd.a0_2;
                b0n_o = ie.bSign * gd.b1_1; b0p_o = ie.bSign * gd.b1_2;
                b1n_o = ie.bSign * gd.b0_1; b1p_o = ie.bSign * gd.b0_2;
            } else {
                a0n = gd.a1_2; a0p = gd.a1_1; a1n = gd.a0_2; a1p = gd.a0_1;
                b0n_o = ie.bSign * gd.b1_2; b0p_o = ie.bSign * gd.b1_1;
                b1n_o = ie.bSign * gd.b0_2; b1p_o = ie.bSign * gd.b0_1;
            }
        }
        T Bp = (b1n_o - b0n_o) / a0n + (b1p_o - b0p_o) / a0p;
        T Ap = (a1n - a0n) / a0n - (a1p - a0p) / a0p;
        outR = (ie.signJ * ie.sJ) * (Bp * ie.tOut + Ap * ie.f1J);
        T denom1 = std::max(a1n * a1n + a1p * a1p, T(1e-12));
        outColB = (ie.signJ * ie.sJ * ((a1p / a0n + a1n / a0p) / denom1)) * ie.tOut;
        outColA = (ie.signJ * ie.sJ * (T(1) / a0n + T(1) / a0p)) * ie.f1J;
        T invScaleDiff = a1n / a0n - a1p / a0p;
        outColL = (ie.signJ * ie.sJ * invScaleDiff) * ie.f1J;
        outColG = (ie.signJ * ie.sJ * invScaleDiff) * ie.tOut;
    };

    const int maxGsPass = 8;
    for (int gsPass = 0; gsPass < maxGsPass; ++gsPass) {
        for (int vId = 0; vId < nVerts; ++vId) {
            if (!isEvenOrthoInt[vId]) continue;
            const auto& ord = vOrd[vId];
            const int val = vVal[vId];
            if (val < 4 || (val % 2) != 0) continue;

            std::vector<IncEdgeCompat> edges;
            edges.reserve(val);
            bool validStar = true;
            for (int j = 0; j < val; ++j) {
                auto itIf = sideToIf.find({static_cast<int>(ord[j].pc.patch),
                                           static_cast<int>(ord[j].side_prev.side().m_index)});
                if (itIf == sideToIf.end()) { validStar = false; break; }
                int m = itIf->second;
                if (ifV0[m] < 0 || ifV1[m] < 0 || ifV0[m] == ifV1[m]) { validStar = false; break; }
                const auto& gd = m_gluing[m];
                IncEdgeCompat ie;
                ie.m = m;
                ie.atStart = (ifV0[m] == vId);
                ie.farV = ie.atStart ? ifV1[m] : ifV0[m];
                ie.nextIsSide1 = (gd.ps1.patch == ord[j].pc.patch &&
                                  gd.ps1.side() == ord[j].side_prev.side());
                ie.signJ = (j % 2 == 0) ? T(1) : T(-1);
                ie.bSign = ie.atStart ? T(1) : T(-1);

                gsVector<T> nNext, tIf;
                T xiNear = ie.atStart ? T(0) : T(1);
                if (ie.nextIsSide1)
                    evalSTangAndNorm(m_target.patch(gd.ps1.patch), gd.ps1, false, xiNear, nNext, tIf);
                else
                    evalSTangAndNorm(m_target.patch(gd.ps2.patch), gd.ps2, gd.reversed2, xiNear, nNext, tIf);

                ie.tOut = ie.bSign * tIf;
                ie.nNext = nNext;
                T Dj = std::max(std::abs(det2D(nNext, ie.tOut)), T(1e-12));
                T a0n = ie.atStart ? (ie.nextIsSide1 ? gd.a0_1 : gd.a0_2)
                                   : (ie.nextIsSide1 ? gd.a1_1 : gd.a1_2);
                T b0n_o = ie.bSign * (ie.atStart ? (ie.nextIsSide1 ? gd.b0_1 : gd.b0_2)
                                                 : (ie.nextIsSide1 ? gd.b1_1 : gd.b1_2));
                ie.sJ = a0n / Dj;
                ie.f1J = (nNext - b0n_o * ie.tOut) / std::max(a0n, T(1e-12));

                bool farIsSmoothBnd = false;
                if (!vIsInterior[ie.farV] && vVal[ie.farV] <= 2) {
                    T xiFar = ie.atStart ? T(1) : T(0);
                    gsVector<T> n1Far, t1Far, n2Far, t2Far;
                    evalSTangAndNorm(m_target.patch(gd.ps1.patch), gd.ps1, false, xiFar, n1Far, t1Far);
                    evalSTangAndNorm(m_target.patch(gd.ps2.patch), gd.ps2, gd.reversed2, xiFar, n2Far, t2Far);
                    T l1 = n1Far.norm(), l2 = n2Far.norm();
                    if (l1 > T(1e-12) && l2 > T(1e-12) && (n1Far.dot(n2Far) / (l1 * l2)) < T(-0.82))
                        farIsSmoothBnd = true;
                }
                if (!vIsInterior[ie.farV] && vVal[ie.farV] <= 2 && !farIsSmoothBnd) {
                    ie.wB = T(2.0); ie.wA = T(2.0); ie.wL = T(0.0); ie.wG = T(0.0);
                    ie.isProtected = false;
                } else {
                    ie.wB = T(0.0); ie.wA = T(0.0); ie.wL = T(1.0);
                    ie.wG = isEvenOrthoInt[ie.farV] ? T(0.0) : T(1.0);
                    ie.isProtected = true;
                }
                edges.push_back(ie);
            }
            if (!validStar || static_cast<int>(edges.size()) != val) continue;

            std::vector<GluingData> edgeBackup(val);
            for (int j = 0; j < val; ++j)
                edgeBackup[j] = m_gluing[edges[j].m];

            T resBefore = T(0), resAfter = T(0);
            for (int iter = 0; iter < 20; ++iter) {
                gsVector<T> Rv = gsVector<T>::Zero(2);
                gsMatrix<T> H = gsMatrix<T>::Zero(2, 2);
                std::vector<gsVector<T>> colB(val), colA(val), colL(val), colG(val);
                std::vector<T> a0n(val), a0p(val), a1n(val), a1p(val);
                std::vector<T> b0n_o(val), b0p_o(val), b1n_o(val), b1p_o(val);

                for (int j = 0; j < val; ++j) {
                    gsVector<T> rj;
                    evalEdgeContrib(edges[j], rj, colB[j], colA[j], colL[j], colG[j],
                                    a0n[j], a0p[j], a1n[j], a1p[j],
                                    b0n_o[j], b0p_o[j], b1n_o[j], b1p_o[j]);
                    Rv += rj;
                    H += edges[j].wB * (colB[j] * colB[j].transpose());
                    H += edges[j].wA * (colA[j] * colA[j].transpose());
                    H += edges[j].wL * (colL[j] * colL[j].transpose());
                    H += edges[j].wG * (colG[j] * colG[j].transpose());
                }
                T rNorm = Rv.norm();
                if (iter == 0) resBefore = rNorm;
                resAfter = rNorm;
                if (rNorm < T(1e-11)) break;

                H(0, 0) += T(1e-14);
                H(1, 1) += T(1e-14);
                gsVector<T> mu = H.colPivHouseholderQr().solve(-Rv);
                if (!mu.allFinite()) break;

                for (int j = 0; j < val; ++j) {
                    const auto& ie = edges[j];
                    T newA1n = a1n[j], newA1p = a1p[j];
                    T newB1n_o = b1n_o[j], newB1p_o = b1p_o[j];

                    if (!ie.isProtected) {
                        T dB = ie.wB * colB[j].dot(mu);
                        T dA = ie.wA * colA[j].dot(mu);
                        T denom1 = std::max(a1n[j] * a1n[j] + a1p[j] * a1p[j], T(1e-12));
                        newB1n_o = std::max(T(-0.65), std::min(T(0.65), b1n_o[j] + dB * (a1p[j] / denom1)));
                        newB1p_o = std::max(T(-0.65), std::min(T(0.65), b1p_o[j] + dB * (a1n[j] / denom1)));
                        newA1n = std::max(T(0.35), std::min(T(1.65), a1n[j] + dA));
                        newA1p = T(2) - newA1n;
                        newA1p = std::max(T(0.35), std::min(T(1.65), newA1p));
                        newA1n = T(2) - newA1p;
                    } else {
                        T dL = std::max(T(-0.5), std::min(T(0.5), ie.wL * colL[j].dot(mu)));
                        T fac = std::exp(dL);
                        newA1n = a1n[j] * fac;
                        newA1p = a1p[j] * fac;
                        T sumA = newA1n + newA1p;
                        if (sumA > T(1e-12)) {
                            if (sumA < T(0.30)) { T s = T(0.30) / sumA; newA1n *= s; newA1p *= s; }
                            else if (sumA > T(8.0)) { T s = T(8.0) / sumA; newA1n *= s; newA1p *= s; }
                        }
                        if (ie.wG > T(0)) {
                            const T bMaxG = (!vIsInterior[ie.farV] && vVal[ie.farV] <= 2) ? T(1.2) : T(4.0);
                            T gUse = ie.wG * colG[j].dot(mu);
                            if (a1n[j] > T(1e-12)) {
                                gUse = std::max((-bMaxG - b1n_o[j]) / a1n[j],
                                                std::min((bMaxG - b1n_o[j]) / a1n[j], gUse));
                            }
                            if (a1p[j] > T(1e-12)) {
                                gUse = std::max((b1p_o[j] - bMaxG) / a1p[j],
                                                std::min((b1p_o[j] + bMaxG) / a1p[j], gUse));
                            }
                            newB1n_o = b1n_o[j] + gUse * a1n[j];
                            newB1p_o = b1p_o[j] - gUse * a1p[j];
                        }
                    }

                    T newB1n = ie.bSign * newB1n_o;
                    T newB1p = ie.bSign * newB1p_o;

                    auto& gd = m_gluing[ie.m];
                    if (!ie.isProtected) {
                        T o1n = ie.atStart ? (ie.nextIsSide1 ? origB1_1[ie.m] : origB1_2[ie.m])
                                           : (ie.nextIsSide1 ? origB0_1[ie.m] : origB0_2[ie.m]);
                        T o1p = ie.atStart ? (ie.nextIsSide1 ? origB1_2[ie.m] : origB1_1[ie.m])
                                           : (ie.nextIsSide1 ? origB0_2[ie.m] : origB0_1[ie.m]);
                        newB1n = o1n + std::max(T(-0.50), std::min(T(0.50), newB1n - o1n));
                        newB1p = o1p + std::max(T(-0.50), std::min(T(0.50), newB1p - o1p));
                    }

                    if (ie.atStart) {
                        if (ie.nextIsSide1) {
                            gd.a1_1 = newA1n; gd.a1_2 = newA1p;
                            gd.b1_1 = newB1n; gd.b1_2 = newB1p;
                        } else {
                            gd.a1_2 = newA1n; gd.a1_1 = newA1p;
                            gd.b1_2 = newB1n; gd.b1_1 = newB1p;
                        }
                    } else {
                        if (ie.nextIsSide1) {
                            gd.a0_1 = newA1n; gd.a0_2 = newA1p;
                            gd.b0_1 = newB1n; gd.b0_2 = newB1p;
                        } else {
                            gd.a0_2 = newA1n; gd.a0_1 = newA1p;
                            gd.b0_2 = newB1n; gd.b0_1 = newB1p;
                        }
                    }
                }
            }

            // Re-evaluate final residual after last update
            {
                gsVector<T> RvEnd = gsVector<T>::Zero(2);
                for (int j = 0; j < val; ++j) {
                    gsVector<T> rj, cB, cA, cL, cG;
                    T a0n, a0p, a1n, a1p, b0no, b0po, b1no, b1po;
                    evalEdgeContrib(edges[j], rj, cB, cA, cL, cG,
                                    a0n, a0p, a1n, a1p, b0no, b0po, b1no, b1po);
                    RvEnd += rj;
                }
                resAfter = RvEnd.norm();
            }

            if (gsPass < maxGsPass - 1) {
                if (resAfter > resBefore + T(1e-12)) {
                    for (int j = 0; j < val; ++j)
                        m_gluing[edges[j].m] = edgeBackup[j];
                } else if (asg1Dbg && gsPass == 0) {
                    std::cerr << "[ASG1] vId=" << vId << " val=" << val
                              << " ||R_V||: " << resBefore << " -> " << resAfter << "\n";
                }
            } else if (resAfter > T(1e-4)) {
                // Restore all incident edges untouched, then apply a gently bent tangent star at V
                for (int j = 0; j < val; ++j)
                    m_gluing[edges[j].m] = edgeBackup[j];

                T chosenDeg = T(7.0);
                std::vector<gsVector<T>> tRot(val);
                auto buildRot = [&](T magDeg, std::vector<gsVector<T>>& outRot) {
                    outRot.resize(val);
                    for (int j = 0; j < val; ++j) {
                        T deltaDeg = ((j % 4 == 0 || j % 4 == 3) ? magDeg : -magDeg);
                        T delta = deltaDeg * pi / T(180.0);
                        T cs = std::cos(delta), sn = std::sin(delta);
                        const auto& t0 = edges[j].tOut;
                        gsVector<T> tr(2);
                        tr << cs * t0(0) - sn * t0(1), sn * t0(0) + cs * t0(1);
                        outRot[j] = tr;
                    }
                };
                bool picked = false;
                for (T tryDeg : {T(3.0), T(5.0), T(7.0)}) {
                    std::vector<gsVector<T>> candRot;
                    buildRot(tryDeg, candRot);
                    bool signOk = true;
                    for (int j = 0; j < val; ++j) {
                        T dOrig = det2D(edges[j].nNext, edges[j].tOut);
                        T dNew = det2D(candRot[(j + 1) % val], candRot[j]);
                        if (std::abs(dNew) <= T(1e-8) || dOrig * dNew <= T(0)) {
                            signOk = false;
                            break;
                        }
                    }
                    if (signOk) {
                        chosenDeg = tryDeg;
                        tRot = std::move(candRot);
                        picked = true;
                        break;
                    }
                }
                if (!picked) {
                    chosenDeg = T(7.0);
                    buildRot(chosenDeg, tRot);
                }
                for (int j = 0; j < val; ++j) {
                    const auto& ie = edges[j];
                    gsVector<T> nNextRot = tRot[(j + 1) % val];
                    gsVector<T> nPrevRot = tRot[(j - 1 + val) % val];
                    T a0nNew, a0pNew, b0nONew, b0pONew;
                    computeEndpointGluing(nNextRot, tRot[j], nPrevRot, tRot[j],
                                          a0nNew, a0pNew, b0nONew, b0pONew);
                    T b0nNew = ie.bSign * b0nONew;
                    T b0pNew = ie.bSign * b0pONew;
                    auto& gd = m_gluing[ie.m];
                    if (ie.atStart) {
                        if (ie.nextIsSide1) {
                            gd.a0_1 = a0nNew; gd.a0_2 = a0pNew;
                            gd.b0_1 = b0nNew; gd.b0_2 = b0pNew;
                        } else {
                            gd.a0_2 = a0nNew; gd.a0_1 = a0pNew;
                            gd.b0_2 = b0nNew; gd.b0_1 = b0pNew;
                        }
                    } else {
                        if (ie.nextIsSide1) {
                            gd.a1_1 = a0nNew; gd.a1_2 = a0pNew;
                            gd.b1_1 = b0nNew; gd.b1_2 = b0pNew;
                        } else {
                            gd.a1_2 = a0nNew; gd.a1_1 = a0pNew;
                            gd.b1_2 = b0nNew; gd.b1_1 = b0pNew;
                        }
                    }
                }
                isEvenOrthoInt[vId] = false;
                if (asg1Dbg) {
                    std::cerr << "[ASG1] vId=" << vId << " fallback bent-star unlock (deg="
                              << chosenDeg << ", safe ||R_V||=" << resAfter << ")\n";
                }
            } else if (asg1Dbg) {
                std::cerr << "[ASG1] vId=" << vId << " val=" << val
                          << " final ||R_V||: " << resBefore << " -> " << resAfter << "\n";
            }
        }
    }
}

template <class T>
void gsASG1LocalFitter<T>::step1_solveVertexProblems()
{
    auto getGlobalCPIndex = [&](boxCorner corner, int iu, int iv) -> int {
        bool u_par = (corner.m_index - 1) & 1;
        bool v_par = ((corner.m_index - 1) >> 1) & 1;
        int i = (u_par == 0) ? iu : (m_n - 1 - iu);
        int j = (v_par == 0) ? iv : (m_n - 1 - iv);
        return i + j * m_n;
    };

    const auto& vertices = m_target.topology().vertices();
    int nVerts = vertices.size();

    struct VertexResult {
        std::vector<OrderedVertexPatch> ord;
        gsVector<T> x_v;
        gsVector<T> sol_x;
        gsVector<T> sol_y;
        bool valid;
    };
    std::vector<VertexResult> vResults(nVerts);

    #pragma omp parallel for schedule(dynamic)
    for (int vId = 0; vId < nVerts; ++vId) {
        auto ord = orderVertexPatches(vertices[vId]);
        int val = ord.size();
        vResults[vId].ord = ord;
        vResults[vId].valid = false;

        int p0 = ord[0].pc.patch;
        bool u_par0 = (ord[0].pc.m_index - 1) & 1;
        bool v_par0 = ((ord[0].pc.m_index - 1) >> 1) & 1;
        gsMatrix<T> ptCorner(2, 1);
        ptCorner << (u_par0 ? T(1) : T(0)), (v_par0 ? T(1) : T(0));
        vResults[vId].x_v = m_target.patch(p0).eval(ptCorner);

        if (val == 1) {
            vResults[vId].valid = true;
            continue;
        }

        int nVars = val * 5;
        gsMatrix<T> H(nVars, nVars); H.setZero();
        gsVector<T> f_x(nVars), f_y(nVars);
        f_x.setZero(); f_y.setZero();

        for (int j = 0; j < val; ++j) {
            int pId = ord[j].pc.patch;
            boxCorner c = ord[j].pc.corner();
            bool u_par = (c.m_index - 1) & 1;
            bool v_par = ((c.m_index - 1) >> 1) & 1;
            gsMatrix<T> ptC(2, 1);
            ptC << (u_par ? T(1) : T(0)), (v_par ? T(1) : T(0));
            gsMatrix<T> dS = m_target.patch(pId).deriv(ptC);
            gsMatrix<T> d2S = m_target.patch(pId).deriv2(ptC);

            gsVector<T> S_du(2), S_dv(2), S_duu(2), S_dvv(2), S_duv(2);
            S_du << dS(0,0), dS(2,0);
            S_dv << dS(1,0), dS(3,0);
            S_duu << d2S(0,0), d2S(3,0);
            S_duv << d2S(1,0), d2S(4,0);
            S_dvv << d2S(2,0), d2S(5,0);

            gsVector<T> S_d1(2), S_d2(2), S_d11(2), S_d22(2), S_d12(2);
            S_d1  = (ord[j].dir_prev == 0) ? ord[j].sign_prev * S_du : ord[j].sign_prev * S_dv;
            S_d2  = (ord[j].dir_next == 0) ? ord[j].sign_next * S_du : ord[j].sign_next * S_dv;
            S_d11 = (ord[j].dir_prev == 0) ? S_duu : S_dvv;
            S_d22 = (ord[j].dir_next == 0) ? S_duu : S_dvv;
            S_d12 = ord[j].sign_prev * ord[j].sign_next * S_duv;

            // Clamp second derivatives so sliver knot spans cannot shoot spikes outside the domain.
            T tanScale = std::max(S_d1.norm(), S_d2.norm());
            T maxD2 = T(6.0) * std::max(tanScale, T(1e-6));
            auto clampVec = [&](gsVector<T>& v) {
                T nrm = v.norm();
                if (!std::isfinite(nrm) || nrm > maxD2) {
                    if (std::isfinite(nrm) && nrm > T(1e-14))
                        v *= (maxD2 / nrm);
                    else
                        v.setZero();
                }
            };
            clampVec(S_d11); clampVec(S_d22); clampVec(S_d12);

            int base = j * 5;
            T s1 = T(m_p) * T(m_k + 1);
            T s2 = T(m_p) * T(m_p - 1) * T(m_k + 1) * T(m_k + 1);
            T s1Sq = s1 * s1;
            T c1 = m_sigma * s1Sq;
            T c2 = m_sigma * m_sigma * (s2 * s2);
            T c12 = m_sigma * m_sigma * (s1Sq * s1Sq);

            gsVector<T> t1 = S_d1 / s1;
            gsVector<T> t2 = S_d2 / s1;
            gsVector<T> t11 = S_d11 / s2;
            gsVector<T> t22 = S_d22 / s2;
            gsVector<T> t12 = S_d12 / s1Sq;

            H(base + 0, base + 0) += T(2) * c1;
            f_x(base + 0) += T(2) * c1 * t1(0);
            f_y(base + 0) += T(2) * c1 * t1(1);

            H(base + 2, base + 2) += T(2) * c1;
            f_x(base + 2) += T(2) * c1 * t2(0);
            f_y(base + 2) += T(2) * c1 * t2(1);

            H(base + 0, base + 0) += T(2) * c2 * T(4);
            H(base + 1, base + 1) += T(2) * c2 * T(1);
            H(base + 0, base + 1) -= T(2) * c2 * T(2);
            H(base + 1, base + 0) -= T(2) * c2 * T(2);
            f_x(base + 0) -= T(2) * c2 * T(2) * t11(0);
            f_y(base + 0) -= T(2) * c2 * T(2) * t11(1);
            f_x(base + 1) += T(2) * c2 * T(1) * t11(0);
            f_y(base + 1) += T(2) * c2 * T(1) * t11(1);

            H(base + 2, base + 2) += T(2) * c2 * T(4);
            H(base + 3, base + 3) += T(2) * c2 * T(1);
            H(base + 2, base + 3) -= T(2) * c2 * T(2);
            H(base + 3, base + 2) -= T(2) * c2 * T(2);
            f_x(base + 2) -= T(2) * c2 * T(2) * t22(0);
            f_y(base + 2) -= T(2) * c2 * T(2) * t22(1);
            f_x(base + 3) += T(2) * c2 * T(1) * t22(0);
            f_y(base + 3) += T(2) * c2 * T(1) * t22(1);

            H(base + 0, base + 0) += T(2) * c12;
            H(base + 2, base + 2) += T(2) * c12;
            H(base + 4, base + 4) += T(2) * c12;
            H(base + 0, base + 2) += T(2) * c12;
            H(base + 2, base + 0) += T(2) * c12;
            H(base + 0, base + 4) -= T(2) * c12;
            H(base + 4, base + 0) -= T(2) * c12;
            H(base + 2, base + 4) -= T(2) * c12;
            H(base + 4, base + 2) -= T(2) * c12;
            f_x(base + 0) -= T(2) * c12 * t12(0);
            f_y(base + 0) -= T(2) * c12 * t12(1);
            f_x(base + 2) -= T(2) * c12 * t12(0);
            f_y(base + 2) -= T(2) * c12 * t12(1);
            f_x(base + 4) += T(2) * c12 * t12(0);
            f_y(base + 4) += T(2) * c12 * t12(1);
        }

        int numInterf = val - (ord[0].is_boundary_prev ? 1 : 0);
        std::vector<std::vector<std::pair<int, T>>> C_list;

        for (int j = 0; j < numInterf; ++j) {
            int j_next = (j + 1) % val;
            int bj = j * 5;
            int bnext = j_next * 5;

            // 1. Tangent 1st deriv matching
            C_list.push_back({ {bj + 2, T(1)}, {bnext + 0, T(-1)} });

            // 2. Tangent 2nd deriv matching
            C_list.push_back({ {bj + 3, T(1)}, {bnext + 1, T(-1)} });

            // 3. Transversal derivative matching
            T aj = T(1), anext = T(1), bj_coeff = T(0), bnext_coeff = T(0);
            for (const auto& gd : m_gluing) {
                if ((gd.ps1.patch == ord[j].pc.patch && gd.ps1.side().m_index == ord[j].side_next.side().m_index) ||
                    (gd.ps2.patch == ord[j].pc.patch && gd.ps2.side().m_index == ord[j].side_next.side().m_index))
                {
                    T d0 = (vResults[vId].x_v - gd.P0).norm();
                    T d1 = (vResults[vId].x_v - gd.P1).norm();
                    int xi_v = (d0 < d1) ? 0 : 1;
                    T sign_factor = (xi_v == 0) ? T(1) : T(-1);

                    if (gd.ps1.patch == ord[j].pc.patch) {
                        aj = (xi_v == 0) ? gd.a0_1 : gd.a1_1;
                        bj_coeff = sign_factor * ((xi_v == 0) ? gd.b0_1 : gd.b1_1);
                        anext = (xi_v == 0) ? gd.a0_2 : gd.a1_2;
                        bnext_coeff = sign_factor * ((xi_v == 0) ? gd.b0_2 : gd.b1_2);
                    } else {
                        aj = (xi_v == 0) ? gd.a0_2 : gd.a1_2;
                        bj_coeff = sign_factor * ((xi_v == 0) ? gd.b0_2 : gd.b1_2);
                        anext = (xi_v == 0) ? gd.a0_1 : gd.a1_1;
                        bnext_coeff = sign_factor * ((xi_v == 0) ? gd.b0_1 : gd.b1_1);
                    }
                    break;
                }
            }

            std::vector<std::pair<int, T>> r3;
            r3.push_back({bj + 0, T(1) / aj});
            r3.push_back({bj + 2, -bj_coeff / aj});
            r3.push_back({bnext + 2, T(1) / anext});
            r3.push_back({bnext + 0, -bnext_coeff / anext});
            C_list.push_back(r3);
        }

        int numC = C_list.size();
        gsEigen::Matrix<T, gsEigen::Dynamic, gsEigen::Dynamic> C_v(numC, nVars);
        C_v.setZero();
        for (int c = 0; c < numC; ++c) {
            for (const auto& item : C_list[c])
                C_v(c, item.first) += item.second;
            T rowNorm = C_v.row(c).norm();
            if (rowNorm > T(1e-14))
                C_v.row(c) /= rowNorm;
        }

        // Closed interior vertex loops (and near-degenerate boundary fans) induce
        // exact rank deficiency (2 redundant rows in 2D); solve the SPD QP on ker(C_v).
        gsEigen::JacobiSVD<gsEigen::Matrix<T, gsEigen::Dynamic, gsEigen::Dynamic>> svdC(C_v, gsEigen::ComputeFullV);
        const auto& sv = svdC.singularValues();
        int rankC = 0;
        if (sv.size() > 0 && sv(0) > T(0)) {
            const T svTol = std::max(T(1e-10) * sv(0), T(1e-12));
            while (rankC < sv.size() && sv(rankC) > svTol)
                ++rankC;
        }
        int nullDim = nVars - rankC;
        if (nullDim > 0) {
            gsMatrix<T> Z(svdC.matrixV().rightCols(nullDim));
            gsMatrix<T> Hred = Z.transpose() * H * Z;
            gsEigen::FullPivLU<gsMatrix<T>> lu(Hred);
            if (lu.isInvertible()) {
                vResults[vId].sol_x = Z * lu.solve(Z.transpose() * f_x);
                vResults[vId].sol_y = Z * lu.solve(Z.transpose() * f_y);
                vResults[vId].valid = true;
            }
        }
    }

    // Apply solved vertex positions and derivatives to m_patchCP
    for (int vId = 0; vId < nVerts; ++vId) {
        const auto& ord = vResults[vId].ord;
        int val = ord.size();
        const gsVector<T>& x_v = vResults[vId].x_v;

        for (int j = 0; j < val; ++j) {
            int pId = ord[j].pc.patch;
            int idx00 = getGlobalCPIndex(ord[j].pc.corner(), 0, 0);
            m_patchCP[pId].row(idx00) = x_v.transpose();
            m_patchCP_fixed[pId][idx00] = true;
        }

        if (!vResults[vId].valid || val == 1) continue;

        const gsVector<T>& sol_x = vResults[vId].sol_x;
        const gsVector<T>& sol_y = vResults[vId].sol_y;

        for (int j = 0; j < val; ++j) {
            int pId = ord[j].pc.patch;
            boxCorner c = ord[j].pc.corner();
            int base = j * 5;

            auto setCP = [&](int i_prev, int i_next, T x, T y) {
                int iu = (ord[j].dir_prev == 0) ? i_prev : i_next;
                int iv = (ord[j].dir_prev == 0) ? i_next : i_prev;
                int gIdx = getGlobalCPIndex(c, iu, iv);
                m_patchCP[pId](gIdx, 0) = x;
                m_patchCP[pId](gIdx, 1) = y;
                m_patchCP_fixed[pId][gIdx] = true;
            };

            setCP(1, 0, x_v(0) + sol_x(base + 0), x_v(1) + sol_y(base + 0));
            setCP(2, 0, x_v(0) + sol_x(base + 1), x_v(1) + sol_y(base + 1));
            setCP(0, 1, x_v(0) + sol_x(base + 2), x_v(1) + sol_y(base + 2));
            setCP(0, 2, x_v(0) + sol_x(base + 3), x_v(1) + sol_y(base + 3));
            setCP(1, 1, x_v(0) + sol_x(base + 4), x_v(1) + sol_y(base + 4));
        }
    }
}

template <class T>
void gsASG1LocalFitter<T>::step2_solveInterfaceProblems()
{
    index_t nI = m_target.nInterfaces();

    gsBSplineBasis<T> basis(m_kv);
    gsGaussRule<T> quad1D(m_p + 3);
    gsMatrix<T> qNodes;
    gsVector<T> qWeights;
    quad1D.mapToAll(m_kv.breaks(), qNodes, qWeights);
    int nQ = qNodes.cols();

    gsSparseMatrix<T> B_1D = collocationMatrix(basis, qNodes, 0);
    gsSparseMatrix<T> D_1D = collocationMatrix(basis, qNodes, 1);
    gsMatrix<T> W_1D = qWeights.asDiagonal();
    gsMatrix<T> M1 = B_1D.transpose() * W_1D * B_1D;
    gsMatrix<T> K1 = D_1D.transpose() * W_1D * D_1D;

    const T s1 = T(m_p) * T(m_k + 1);
    const T s1Sq = s1 * s1;
    gsMatrix<T> H_r0_r0 = T(2) * (M1 + m_sigma * K1 + s1Sq * m_sigma * M1);
    gsMatrix<T> H_r1_r1 = T(2) * (s1Sq * m_sigma * M1);
    gsMatrix<T> H_r0_r1 = -T(2) * (s1Sq * m_sigma * M1);

    gsMatrix<T> greville(1, m_n);
    for (int i = 0; i < m_n; ++i) {
        T sum = 0;
        for (int d = 1; d <= m_p; ++d) sum += m_kv[i + d];
        greville(0, i) = sum / m_p;
    }
    gsMatrix<T> B_greville = gsMatrix<T>(collocationMatrix(basis, greville, 0));
    gsMatrix<T> D_greville = gsMatrix<T>(collocationMatrix(basis, greville, 1));

    gsKnotVector<T> kv0(T(0), T(1), m_k, m_p + 1, m_p - (m_r + 1));
    gsBSplineBasis<T> basis0(kv0);
    int n0 = basis0.size();

    gsKnotVector<T> kv1(T(0), T(1), m_k, (m_p - 1) + 1, (m_p - 1) - m_r);
    gsBSplineBasis<T> basis1(kv1);
    int n1 = basis1.size();

    gsMatrix<T> B0_greville = gsMatrix<T>(collocationMatrix(basis0, greville, 0));
    gsMatrix<T> B1_greville = gsMatrix<T>(collocationMatrix(basis1, greville, 0));

    auto getEdgeCPIndex = [&](const patchSide& ps, int layer, int tIdx) -> int {
        SideInfo si = getSideInfo(ps.side());
        int iu = (si.nDir == 0) ? (si.par ? (m_n - 1 - layer) : layer) : tIdx;
        int iv = (si.nDir == 1) ? (si.par ? (m_n - 1 - layer) : layer) : tIdx;
        return iu + iv * m_n;
    };

    for (int m = 0; m < nI; ++m) {
        const auto& gd = m_gluing[m];
        int p1 = gd.ps1.patch;
        int p2 = gd.ps2.patch;

        const T aScale = std::max(std::max(gd.a0_1, gd.a1_1), std::max(gd.a0_2, gd.a1_2));
        const T safeAScale = (aScale > T(1e-12)) ? aScale : T(1e-12);

        gsMatrix<T> ptsS1(2, nQ), ptsS2(2, nQ);
        for (int q = 0; q < nQ; ++q) {
            T xi = qNodes(0, q);
            T u1, v1, tSign1, u2, v2, tSign2;
            mapInterfaceParam(gd.ps1, gd.reversed1, xi, u1, v1, tSign1);
            mapInterfaceParam(gd.ps2, gd.reversed2, xi, u2, v2, tSign2);
            ptsS1(0, q) = u1; ptsS1(1, q) = v1;
            ptsS2(0, q) = u2; ptsS2(1, q) = v2;
        }

        gsMatrix<T> evalS1 = m_target.patch(p1).eval(ptsS1);
        gsMatrix<T> S_bdr(2, nQ), S_tan(2, nQ), S_norm(2, nQ);
        for (int q = 0; q < nQ; ++q) {
            S_bdr.col(q) = evalS1.col(q);
            gsVector<T> nVec, tVec;
            evalSTangAndNorm(m_target.patch(p1), gd.ps1, gd.reversed1, qNodes(0, q), nVec, tVec);
            S_norm.col(q) = nVec;
            S_tan.col(q) = tVec;
        }

        std::vector<int> free_r0_1, free_r1_1, free_r0_2, free_r1_2;
        for (int j = 3; j <= m_n - 4; ++j) free_r0_1.push_back(j);
        for (int j = 2; j <= m_n - 3; ++j) free_r1_1.push_back(j);
        for (int j = 3; j <= m_n - 4; ++j) free_r0_2.push_back(j);
        for (int j = 2; j <= m_n - 3; ++j) free_r1_2.push_back(j);

        int nf_r0_1 = free_r0_1.size();
        int nf_r1_1 = free_r1_1.size();
        int nf_r0_2 = free_r0_2.size();
        int nf_r1_2 = free_r1_2.size();

        int off_r0_1 = 0;
        int off_r1_1 = off_r0_1 + nf_r0_1;
        int off_r0_2 = off_r1_1 + nf_r1_1;
        int off_r1_2 = off_r0_2 + nf_r0_2;
        int off_d0_aux = off_r1_2 + nf_r1_2;
        int off_d1_aux = off_d0_aux + n0;
        int nVars = off_d1_aux + n1;

        gsMatrix<T> H_int(nVars, nVars); H_int.setZero();
        gsVector<T> f_x(nVars), f_y(nVars);
        f_x.setZero(); f_y.setZero();

        gsVector<T> rhs_full_r0_x = T(2) * (B_1D.transpose() * W_1D * S_bdr.row(0).transpose() +
                                            m_sigma * D_1D.transpose() * W_1D * S_tan.row(0).transpose() -
                                            s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(0).transpose());
        gsVector<T> rhs_full_r0_y = T(2) * (B_1D.transpose() * W_1D * S_bdr.row(1).transpose() +
                                            m_sigma * D_1D.transpose() * W_1D * S_tan.row(1).transpose() -
                                            s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(1).transpose());
        gsVector<T> rhs_full_r1_x = T(2) * (s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(0).transpose());
        gsVector<T> rhs_full_r1_y = T(2) * (s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(1).transpose());

        for (int j = 0; j < m_n; ++j) {
            int gIdx0 = getEdgeCPIndex(gd.ps1, 0, gd.reversed1 ? (m_n - 1 - j) : j);
            int gIdx1 = getEdgeCPIndex(gd.ps1, 1, gd.reversed1 ? (m_n - 1 - j) : j);
            if (m_patchCP_fixed[p1][gIdx0]) {
                rhs_full_r0_x -= H_r0_r0.col(j) * m_patchCP[p1](gIdx0, 0);
                rhs_full_r0_y -= H_r0_r0.col(j) * m_patchCP[p1](gIdx0, 1);
                rhs_full_r1_x -= H_r0_r1.row(j).transpose() * m_patchCP[p1](gIdx0, 0);
                rhs_full_r1_y -= H_r0_r1.row(j).transpose() * m_patchCP[p1](gIdx0, 1);
            }
            if (m_patchCP_fixed[p1][gIdx1]) {
                rhs_full_r0_x -= H_r0_r1.col(j) * m_patchCP[p1](gIdx1, 0);
                rhs_full_r0_y -= H_r0_r1.col(j) * m_patchCP[p1](gIdx1, 1);
                rhs_full_r1_x -= H_r1_r1.col(j) * m_patchCP[p1](gIdx1, 0);
                rhs_full_r1_y -= H_r1_r1.col(j) * m_patchCP[p1](gIdx1, 1);
            }
        }

        for (int a = 0; a < nf_r0_1; ++a) {
            int ja = free_r0_1[a];
            f_x(off_r0_1 + a) = rhs_full_r0_x(ja);
            f_y(off_r0_1 + a) = rhs_full_r0_y(ja);
            for (int b = 0; b < nf_r0_1; ++b) H_int(off_r0_1 + a, off_r0_1 + b) = H_r0_r0(ja, free_r0_1[b]);
            for (int b = 0; b < nf_r1_1; ++b) {
                int jb = free_r1_1[b];
                H_int(off_r0_1 + a, off_r1_1 + b) = H_r0_r1(ja, jb);
                H_int(off_r1_1 + b, off_r0_1 + a) = H_r0_r1(ja, jb);
            }
        }
        for (int a = 0; a < nf_r1_1; ++a) {
            int ja = free_r1_1[a];
            f_x(off_r1_1 + a) = rhs_full_r1_x(ja);
            f_y(off_r1_1 + a) = rhs_full_r1_y(ja);
            for (int b = 0; b < nf_r1_1; ++b) H_int(off_r1_1 + a, off_r1_1 + b) = H_r1_r1(ja, free_r1_1[b]);
        }

        gsMatrix<T> S_bdr2(2, nQ), S_tan2(2, nQ), S_norm2(2, nQ);
        gsMatrix<T> evalS2 = m_target.patch(p2).eval(ptsS2);
        for (int q = 0; q < nQ; ++q) {
            S_bdr2.col(q) = evalS2.col(q);
            gsVector<T> nVec2, tVec2;
            evalSTangAndNorm(m_target.patch(p2), gd.ps2, gd.reversed2, qNodes(0, q), nVec2, tVec2);
            S_norm2.col(q) = nVec2;
            S_tan2.col(q) = tVec2;
        }

        gsVector<T> rhs_full_r0_2_x = T(2) * (B_1D.transpose() * W_1D * S_bdr2.row(0).transpose() +
                                              m_sigma * D_1D.transpose() * W_1D * S_tan2.row(0).transpose() -
                                              s1 * m_sigma * B_1D.transpose() * W_1D * S_norm2.row(0).transpose());
        gsVector<T> rhs_full_r0_2_y = T(2) * (B_1D.transpose() * W_1D * S_bdr2.row(1).transpose() +
                                              m_sigma * D_1D.transpose() * W_1D * S_tan2.row(1).transpose() -
                                              s1 * m_sigma * B_1D.transpose() * W_1D * S_norm2.row(1).transpose());
        gsVector<T> rhs_full_r1_2_x = T(2) * (s1 * m_sigma * B_1D.transpose() * W_1D * S_norm2.row(0).transpose());
        gsVector<T> rhs_full_r1_2_y = T(2) * (s1 * m_sigma * B_1D.transpose() * W_1D * S_norm2.row(1).transpose());

        for (int j = 0; j < m_n; ++j) {
            int gIdx0 = getEdgeCPIndex(gd.ps2, 0, gd.reversed2 ? (m_n - 1 - j) : j);
            int gIdx1 = getEdgeCPIndex(gd.ps2, 1, gd.reversed2 ? (m_n - 1 - j) : j);
            if (m_patchCP_fixed[p2][gIdx0]) {
                rhs_full_r0_2_x -= H_r0_r0.col(j) * m_patchCP[p2](gIdx0, 0);
                rhs_full_r0_2_y -= H_r0_r0.col(j) * m_patchCP[p2](gIdx0, 1);
                rhs_full_r1_2_x -= H_r0_r1.row(j).transpose() * m_patchCP[p2](gIdx0, 0);
                rhs_full_r1_2_y -= H_r0_r1.row(j).transpose() * m_patchCP[p2](gIdx0, 1);
            }
            if (m_patchCP_fixed[p2][gIdx1]) {
                rhs_full_r0_2_x -= H_r0_r1.col(j) * m_patchCP[p2](gIdx1, 0);
                rhs_full_r0_2_y -= H_r0_r1.col(j) * m_patchCP[p2](gIdx1, 1);
                rhs_full_r1_2_x -= H_r1_r1.col(j) * m_patchCP[p2](gIdx1, 0);
                rhs_full_r1_2_y -= H_r1_r1.col(j) * m_patchCP[p2](gIdx1, 1);
            }
        }

        for (int a = 0; a < nf_r0_2; ++a) {
            int ja = free_r0_2[a];
            f_x(off_r0_2 + a) = rhs_full_r0_2_x(ja);
            f_y(off_r0_2 + a) = rhs_full_r0_2_y(ja);
            for (int b = 0; b < nf_r0_2; ++b) H_int(off_r0_2 + a, off_r0_2 + b) = H_r0_r0(ja, free_r0_2[b]);
            for (int b = 0; b < nf_r1_2; ++b) {
                int jb = free_r1_2[b];
                H_int(off_r0_2 + a, off_r1_2 + b) = H_r0_r1(ja, jb);
                H_int(off_r1_2 + b, off_r0_2 + a) = H_r0_r1(ja, jb);
            }
        }
        for (int a = 0; a < nf_r1_2; ++a) {
            int ja = free_r1_2[a];
            f_x(off_r1_2 + a) = rhs_full_r1_2_x(ja);
            f_y(off_r1_2 + a) = rhs_full_r1_2_y(ja);
            for (int b = 0; b < nf_r1_2; ++b) H_int(off_r1_2 + a, off_r1_2 + b) = H_r1_r1(ja, free_r1_2[b]);
        }

        int numC = 2 * m_n + nf_r0_2 + nf_r1_2;
        gsMatrix<T> C_int(numC, nVars); C_int.setZero();
        gsVector<T> g_int_x(numC), g_int_y(numC);
        g_int_x.setZero(); g_int_y.setZero();

        int c_row = 0;
        // Constraint A: Patch 1 boundary match (j = 0..m_n-1)
        for (int j = 0; j < m_n; ++j) {
            T fixed_x = 0, fixed_y = 0;
            for (int i = 0; i < m_n; ++i) {
                int gIdx = getEdgeCPIndex(gd.ps1, 0, gd.reversed1 ? (m_n - 1 - i) : i);
                if (m_patchCP_fixed[p1][gIdx]) {
                    fixed_x += B_greville(j, i) * m_patchCP[p1](gIdx, 0);
                    fixed_y += B_greville(j, i) * m_patchCP[p1](gIdx, 1);
                } else {
                    auto it = std::find(free_r0_1.begin(), free_r0_1.end(), i);
                    if (it != free_r0_1.end()) {
                        int pos = off_r0_1 + std::distance(free_r0_1.begin(), it);
                        C_int(c_row, pos) = B_greville(j, i);
                    }
                }
            }
            for (int l = 0; l < n0; ++l) C_int(c_row, off_d0_aux + l) = -B0_greville(j, l);
            g_int_x(c_row) = -fixed_x;
            g_int_y(c_row) = -fixed_y;
            c_row++;
        }

        // Constraint B: Patch 1 transversal match (j = 0..m_n-1)
        for (int j = 0; j < m_n; ++j) {
            T xi = greville(0, j);
            T a1 = gd.alpha1(xi);
            T b1 = gd.beta1(xi);
            T fixed_x = 0, fixed_y = 0;

            for (int i = 0; i < m_n; ++i) {
                T coeff_0 = -b1 * D_greville(j, i) - s1 * B_greville(j, i);
                T coeff_1 = s1 * B_greville(j, i);

                int gIdx0 = getEdgeCPIndex(gd.ps1, 0, gd.reversed1 ? (m_n - 1 - i) : i);
                int gIdx1 = getEdgeCPIndex(gd.ps1, 1, gd.reversed1 ? (m_n - 1 - i) : i);

                if (m_patchCP_fixed[p1][gIdx0]) {
                    fixed_x += coeff_0 * m_patchCP[p1](gIdx0, 0);
                    fixed_y += coeff_0 * m_patchCP[p1](gIdx0, 1);
                } else {
                    auto it = std::find(free_r0_1.begin(), free_r0_1.end(), i);
                    if (it != free_r0_1.end()) {
                        int pos = off_r0_1 + std::distance(free_r0_1.begin(), it);
                        C_int(c_row, pos) = coeff_0;
                    }
                }

                if (m_patchCP_fixed[p1][gIdx1]) {
                    fixed_x += coeff_1 * m_patchCP[p1](gIdx1, 0);
                    fixed_y += coeff_1 * m_patchCP[p1](gIdx1, 1);
                } else {
                    auto it = std::find(free_r1_1.begin(), free_r1_1.end(), i);
                    if (it != free_r1_1.end()) {
                        int pos = off_r1_1 + std::distance(free_r1_1.begin(), it);
                        C_int(c_row, pos) = coeff_1;
                    }
                }
            }

            for (int l = 0; l < n1; ++l) C_int(c_row, off_d1_aux + l) = -(a1 / safeAScale) * B1_greville(j, l);
            g_int_x(c_row) = -fixed_x;
            g_int_y(c_row) = -fixed_y;
            c_row++;
        }

        // Constraint C: Patch 2 boundary match (j = 3..m_n-4)
        for (int j = 3; j <= m_n - 4; ++j) {
            T fixed_x = 0, fixed_y = 0;
            for (int i = 0; i < m_n; ++i) {
                int gIdx = getEdgeCPIndex(gd.ps2, 0, gd.reversed2 ? (m_n - 1 - i) : i);
                if (m_patchCP_fixed[p2][gIdx]) {
                    fixed_x += B_greville(j, i) * m_patchCP[p2](gIdx, 0);
                    fixed_y += B_greville(j, i) * m_patchCP[p2](gIdx, 1);
                } else {
                    auto it = std::find(free_r0_2.begin(), free_r0_2.end(), i);
                    if (it != free_r0_2.end()) {
                        int pos = off_r0_2 + std::distance(free_r0_2.begin(), it);
                        C_int(c_row, pos) = B_greville(j, i);
                    }
                }
            }
            for (int l = 0; l < n0; ++l) C_int(c_row, off_d0_aux + l) = -B0_greville(j, l);
            g_int_x(c_row) = -fixed_x;
            g_int_y(c_row) = -fixed_y;
            c_row++;
        }

        // Constraint D: Patch 2 transversal match (j = 2..m_n-3)
        for (int j = 2; j <= m_n - 3; ++j) {
            T xi = greville(0, j);
            T a2 = gd.alpha2(xi);
            T b2 = gd.beta2(xi);
            T fixed_x = 0, fixed_y = 0;

            for (int i = 0; i < m_n; ++i) {
                T coeff_0 = s1 * B_greville(j, i) + b2 * D_greville(j, i);
                T coeff_1 = -s1 * B_greville(j, i);

                int gIdx0 = getEdgeCPIndex(gd.ps2, 0, gd.reversed2 ? (m_n - 1 - i) : i);
                int gIdx1 = getEdgeCPIndex(gd.ps2, 1, gd.reversed2 ? (m_n - 1 - i) : i);

                if (m_patchCP_fixed[p2][gIdx0]) {
                    fixed_x += coeff_0 * m_patchCP[p2](gIdx0, 0);
                    fixed_y += coeff_0 * m_patchCP[p2](gIdx0, 1);
                } else {
                    auto it = std::find(free_r0_2.begin(), free_r0_2.end(), i);
                    if (it != free_r0_2.end()) {
                        int pos = off_r0_2 + std::distance(free_r0_2.begin(), it);
                        C_int(c_row, pos) = coeff_0;
                    }
                }

                if (m_patchCP_fixed[p2][gIdx1]) {
                    fixed_x += coeff_1 * m_patchCP[p2](gIdx1, 0);
                    fixed_y += coeff_1 * m_patchCP[p2](gIdx1, 1);
                } else {
                    auto it = std::find(free_r1_2.begin(), free_r1_2.end(), i);
                    if (it != free_r1_2.end()) {
                        int pos = off_r1_2 + std::distance(free_r1_2.begin(), it);
                        C_int(c_row, pos) = coeff_1;
                    }
                }
            }

            for (int l = 0; l < n1; ++l) C_int(c_row, off_d1_aux + l) = -(a2 / safeAScale) * B1_greville(j, l);
            g_int_x(c_row) = -fixed_x;
            g_int_y(c_row) = -fixed_y;
            c_row++;
        }

        gsMatrix<T> KKT(nVars + numC, nVars + numC); KKT.setZero();
        KKT.block(0, 0, nVars, nVars) = H_int;
        KKT.block(0, nVars, nVars, numC) = C_int.transpose();
        KKT.block(nVars, 0, numC, nVars) = C_int;

        gsVector<T> rhs_kkt_x(nVars + numC), rhs_kkt_y(nVars + numC);
        rhs_kkt_x.head(nVars) = f_x;
        rhs_kkt_y.head(nVars) = f_y;
        rhs_kkt_x.tail(numC) = g_int_x;
        rhs_kkt_y.tail(numC) = g_int_y;

        gsEigen::FullPivLU<gsMatrix<T>> lu(KKT);
        if (!lu.isInvertible()) {
            std::cerr << "gsASG1LocalFitter: Warning: Interface " << m << " KKT not invertible!\n";
            continue;
        }
        gsVector<T> sol_x = lu.solve(rhs_kkt_x);
        gsVector<T> sol_y = lu.solve(rhs_kkt_y);

        for (int a = 0; a < nf_r0_1; ++a) {
            int j = free_r0_1[a];
            int gIdx = getEdgeCPIndex(gd.ps1, 0, gd.reversed1 ? (m_n - 1 - j) : j);
            m_patchCP[p1](gIdx, 0) = sol_x(off_r0_1 + a);
            m_patchCP[p1](gIdx, 1) = sol_y(off_r0_1 + a);
            m_patchCP_fixed[p1][gIdx] = true;
        }
        for (int a = 0; a < nf_r1_1; ++a) {
            int j = free_r1_1[a];
            int gIdx = getEdgeCPIndex(gd.ps1, 1, gd.reversed1 ? (m_n - 1 - j) : j);
            m_patchCP[p1](gIdx, 0) = sol_x(off_r1_1 + a);
            m_patchCP[p1](gIdx, 1) = sol_y(off_r1_1 + a);
            m_patchCP_fixed[p1][gIdx] = true;
        }
        for (int a = 0; a < nf_r0_2; ++a) {
            int j = free_r0_2[a];
            int gIdx = getEdgeCPIndex(gd.ps2, 0, gd.reversed2 ? (m_n - 1 - j) : j);
            m_patchCP[p2](gIdx, 0) = sol_x(off_r0_2 + a);
            m_patchCP[p2](gIdx, 1) = sol_y(off_r0_2 + a);
            m_patchCP_fixed[p2][gIdx] = true;
        }
        for (int a = 0; a < nf_r1_2; ++a) {
            int j = free_r1_2[a];
            int gIdx = getEdgeCPIndex(gd.ps2, 1, gd.reversed2 ? (m_n - 1 - j) : j);
            m_patchCP[p2](gIdx, 0) = sol_x(off_r1_2 + a);
            m_patchCP[p2](gIdx, 1) = sol_y(off_r1_2 + a);
            m_patchCP_fixed[p2][gIdx] = true;
        }
    }
}

template <class T>
void gsASG1LocalFitter<T>::step2b_solveBoundaryEdges()
{
    const auto& bdrSides = m_target.boundaries();
    int nB = bdrSides.size();

    gsBSplineBasis<T> basis(m_kv);
    gsGaussRule<T> quad1D(m_p + 3);
    gsMatrix<T> qNodes;
    gsVector<T> qWeights;
    quad1D.mapToAll(m_kv.breaks(), qNodes, qWeights);
    int nQ = qNodes.cols();

    gsSparseMatrix<T> B_1D = collocationMatrix(basis, qNodes, 0);
    gsSparseMatrix<T> D_1D = collocationMatrix(basis, qNodes, 1);
    gsMatrix<T> W_1D = qWeights.asDiagonal();
    gsMatrix<T> M1 = B_1D.transpose() * W_1D * B_1D;
    gsMatrix<T> K1 = D_1D.transpose() * W_1D * D_1D;

    const T s1 = T(m_p) * T(m_k + 1);
    const T s1Sq = s1 * s1;
    gsMatrix<T> H_r0_r0 = T(2) * (M1 + m_sigma * K1 + s1Sq * m_sigma * M1);
    gsMatrix<T> H_r1_r1 = T(2) * (s1Sq * m_sigma * M1);
    gsMatrix<T> H_r0_r1 = -T(2) * (s1Sq * m_sigma * M1);

    auto getEdgeCPIndex = [&](const patchSide& ps, int layer, int tIdx) -> int {
        SideInfo si = getSideInfo(ps.side());
        int iu = (si.nDir == 0) ? (si.par ? (m_n - 1 - layer) : layer) : tIdx;
        int iv = (si.nDir == 1) ? (si.par ? (m_n - 1 - layer) : layer) : tIdx;
        return iu + iv * m_n;
    };

    for (int b = 0; b < nB; ++b) {
        const patchSide& ps = bdrSides[b];
        int pId = ps.patch;

        gsMatrix<T> ptsS(2, nQ);
        for (int q = 0; q < nQ; ++q) {
            T xi = qNodes(0, q);
            T u, v, ts;
            mapInterfaceParam(ps, false, xi, u, v, ts);
            ptsS(0, q) = u; ptsS(1, q) = v;
        }
        gsMatrix<T> evalS = m_target.patch(pId).eval(ptsS);
        gsMatrix<T> S_bdr(2, nQ), S_tan(2, nQ), S_norm(2, nQ);
        for (int q = 0; q < nQ; ++q) {
            S_bdr.col(q) = evalS.col(q);
            gsVector<T> nVec, tVec;
            evalSTangAndNorm(m_target.patch(pId), ps, false, qNodes(0, q), nVec, tVec);
            S_norm.col(q) = nVec;
            S_tan.col(q) = tVec;
        }

        std::vector<int> free_r0, free_r1;
        for (int j = 0; j < m_n; ++j) {
            int gIdx0 = getEdgeCPIndex(ps, 0, j);
            int gIdx1 = getEdgeCPIndex(ps, 1, j);
            if (!m_patchCP_fixed[pId][gIdx0]) free_r0.push_back(j);
            if (!m_patchCP_fixed[pId][gIdx1]) free_r1.push_back(j);
        }

        int nf0 = free_r0.size();
        int nf1 = free_r1.size();
        int nFree = nf0 + nf1;
        if (nFree == 0) continue;

        gsVector<T> rhs_full_r0_x = T(2) * (B_1D.transpose() * W_1D * S_bdr.row(0).transpose() +
                                            m_sigma * D_1D.transpose() * W_1D * S_tan.row(0).transpose() -
                                            s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(0).transpose());
        gsVector<T> rhs_full_r0_y = T(2) * (B_1D.transpose() * W_1D * S_bdr.row(1).transpose() +
                                            m_sigma * D_1D.transpose() * W_1D * S_tan.row(1).transpose() -
                                            s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(1).transpose());
        gsVector<T> rhs_full_r1_x = T(2) * (s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(0).transpose());
        gsVector<T> rhs_full_r1_y = T(2) * (s1 * m_sigma * B_1D.transpose() * W_1D * S_norm.row(1).transpose());

        for (int j = 0; j < m_n; ++j) {
            int gIdx0 = getEdgeCPIndex(ps, 0, j);
            int gIdx1 = getEdgeCPIndex(ps, 1, j);
            if (m_patchCP_fixed[pId][gIdx0]) {
                rhs_full_r0_x -= H_r0_r0.col(j) * m_patchCP[pId](gIdx0, 0);
                rhs_full_r0_y -= H_r0_r0.col(j) * m_patchCP[pId](gIdx0, 1);
                rhs_full_r1_x -= H_r0_r1.row(j).transpose() * m_patchCP[pId](gIdx0, 0);
                rhs_full_r1_y -= H_r0_r1.row(j).transpose() * m_patchCP[pId](gIdx0, 1);
            }
            if (m_patchCP_fixed[pId][gIdx1]) {
                rhs_full_r0_x -= H_r0_r1.col(j) * m_patchCP[pId](gIdx1, 0);
                rhs_full_r0_y -= H_r0_r1.col(j) * m_patchCP[pId](gIdx1, 1);
                rhs_full_r1_x -= H_r1_r1.col(j) * m_patchCP[pId](gIdx1, 0);
                rhs_full_r1_y -= H_r1_r1.col(j) * m_patchCP[pId](gIdx1, 1);
            }
        }

        gsMatrix<T> H_bdr(nFree, nFree); H_bdr.setZero();
        gsVector<T> rhs_x(nFree), rhs_y(nFree);
        for (int a = 0; a < nf0; ++a) {
            int ja = free_r0[a];
            rhs_x(a) = rhs_full_r0_x(ja);
            rhs_y(a) = rhs_full_r0_y(ja);
            for (int c = 0; c < nf0; ++c) H_bdr(a, c) = H_r0_r0(ja, free_r0[c]);
            for (int c = 0; c < nf1; ++c) {
                H_bdr(a, nf0 + c) = H_r0_r1(ja, free_r1[c]);
                H_bdr(nf0 + c, a) = H_r0_r1(ja, free_r1[c]);
            }
        }
        for (int a = 0; a < nf1; ++a) {
            int ja = free_r1[a];
            rhs_x(nf0 + a) = rhs_full_r1_x(ja);
            rhs_y(nf0 + a) = rhs_full_r1_y(ja);
            for (int c = 0; c < nf1; ++c) H_bdr(nf0 + a, nf0 + c) = H_r1_r1(ja, free_r1[c]);
        }

        gsEigen::FullPivLU<gsMatrix<T>> lu(H_bdr);
        if (lu.isInvertible()) {
            gsVector<T> sol_x = lu.solve(rhs_x);
            gsVector<T> sol_y = lu.solve(rhs_y);
            for (int a = 0; a < nf0; ++a) {
                int j = free_r0[a];
                int gIdx = getEdgeCPIndex(ps, 0, j);
                m_patchCP[pId](gIdx, 0) = sol_x(a);
                m_patchCP[pId](gIdx, 1) = sol_y(a);
                m_patchCP_fixed[pId][gIdx] = true;
            }
            for (int a = 0; a < nf1; ++a) {
                int j = free_r1[a];
                int gIdx = getEdgeCPIndex(ps, 1, j);
                m_patchCP[pId](gIdx, 0) = sol_x(nf0 + a);
                m_patchCP[pId](gIdx, 1) = sol_y(nf0 + a);
                m_patchCP_fixed[pId][gIdx] = true;
            }
        }
    }
}

template <class T>
void gsASG1LocalFitter<T>::step3_solvePatchInteriors()
{
    index_t nP = m_target.nPatches();

    gsBSplineBasis<T> basis(m_kv);
    gsGaussRule<T> quad1D(m_p + 3);
    gsMatrix<T> qNodes;
    gsVector<T> qWeights;
    quad1D.mapToAll(m_kv.breaks(), qNodes, qWeights);
    int nQ = qNodes.cols();

    gsSparseMatrix<T> B_1D = collocationMatrix(basis, qNodes, 0);
    gsSparseMatrix<T> D_1D = collocationMatrix(basis, qNodes, 1);
    gsMatrix<T> W_1D = qWeights.asDiagonal();
    gsMatrix<T> M1 = B_1D.transpose() * W_1D * B_1D;
    gsMatrix<T> K1 = D_1D.transpose() * W_1D * D_1D;

    gsMatrix<T> A_2D(m_n2, m_n2);
    for (int j1 = 0; j1 < m_n; ++j1)
        for (int i1 = 0; i1 < m_n; ++i1) {
            int I = i1 + j1 * m_n;
            for (int j2 = 0; j2 < m_n; ++j2)
                for (int i2 = 0; i2 < m_n; ++i2) {
                    int J = i2 + j2 * m_n;
                    A_2D(I, J) = M1(i1, i2) * M1(j1, j2) +
                                 m_sigma * (K1(i1, i2) * M1(j1, j2) + M1(i1, i2) * K1(j1, j2));
                }
        }

    int nQ2 = nQ * nQ;
    gsMatrix<T> qNodes2D(2, nQ2);
    gsVector<T> qWeights2D(nQ2);
    for (int j = 0; j < nQ; ++j)
        for (int i = 0; i < nQ; ++i) {
            int idx = i + j * nQ;
            qNodes2D(0, idx) = qNodes(0, i);
            qNodes2D(1, idx) = qNodes(0, j);
            qWeights2D(idx) = qWeights(i) * qWeights(j);
        }

    #pragma omp parallel for schedule(dynamic)
    for (int pId = 0; pId < nP; ++pId) {
        gsMatrix<T> evalS = m_target.patch(pId).eval(qNodes2D);
        gsMatrix<T> derivS = m_target.patch(pId).deriv(qNodes2D);

        gsVector<T> b_x(m_n2), b_y(m_n2);
        b_x.setZero(); b_y.setZero();

        for (int j = 0; j < m_n; ++j) {
            for (int i = 0; i < m_n; ++i) {
                int I = i + j * m_n;
                T val_x = 0, val_y = 0;
                for (int qj = 0; qj < nQ; ++qj) {
                    T Bj_v = B_1D.coeff(qj, j);
                    T Dj_v = D_1D.coeff(qj, j);
                    for (int qi = 0; qi < nQ; ++qi) {
                        int qIdx = qi + qj * nQ;
                        T w = qWeights2D(qIdx);
                        T Bi_u = B_1D.coeff(qi, i);
                        T Di_u = D_1D.coeff(qi, i);

                        T B_val = Bi_u * Bj_v;
                        T Du_val = Di_u * Bj_v;
                        T Dv_val = Bi_u * Dj_v;

                        T sx = evalS(0, qIdx);
                        T sy = evalS(1, qIdx);
                        T dsx_du = derivS(0, qIdx);
                        T dsy_du = derivS(2, qIdx);
                        T dsx_dv = derivS(1, qIdx);
                        T dsy_dv = derivS(3, qIdx);

                        val_x += w * (sx * B_val + m_sigma * (dsx_du * Du_val + dsx_dv * Dv_val));
                        val_y += w * (sy * B_val + m_sigma * (dsy_du * Du_val + dsy_dv * Dv_val));
                    }
                }
                b_x(I) = val_x;
                b_y(I) = val_y;
            }
        }

        std::vector<int> free_idx, fixed_idx;
        for (int i = 0; i < m_n2; ++i) {
            if (m_patchCP_fixed[pId][i])
                fixed_idx.push_back(i);
            else
                free_idx.push_back(i);
        }

        int nFree = free_idx.size();
        int nFixed = fixed_idx.size();

        if (nFree > 0) {
            gsMatrix<T> A_ff(nFree, nFree);
            gsMatrix<T> A_fc(nFree, nFixed);
            gsVector<T> rhs_ff_x(nFree), rhs_ff_y(nFree);
            gsVector<T> d_fixed_x(nFixed), d_fixed_y(nFixed);

            for (int a = 0; a < nFixed; ++a) {
                d_fixed_x(a) = m_patchCP[pId](fixed_idx[a], 0);
                d_fixed_y(a) = m_patchCP[pId](fixed_idx[a], 1);
            }

            for (int a = 0; a < nFree; ++a) {
                int ia = free_idx[a];
                rhs_ff_x(a) = b_x(ia);
                rhs_ff_y(a) = b_y(ia);
                for (int b = 0; b < nFree; ++b) A_ff(a, b) = A_2D(ia, free_idx[b]);
                for (int b = 0; b < nFixed; ++b) A_fc(a, b) = A_2D(ia, fixed_idx[b]);
            }

            rhs_ff_x -= A_fc * d_fixed_x;
            rhs_ff_y -= A_fc * d_fixed_y;

            gsEigen::FullPivLU<gsMatrix<T>> lu(A_ff);
            gsVector<T> sol_x = lu.solve(rhs_ff_x);
            gsVector<T> sol_y = lu.solve(rhs_ff_y);

            for (int a = 0; a < nFree; ++a) {
                int ia = free_idx[a];
                m_patchCP[pId](ia, 0) = sol_x(a);
                m_patchCP[pId](ia, 1) = sol_y(a);
                m_patchCP_fixed[pId][ia] = true;
            }
        }
    }
}

template <class T>
void gsASG1LocalFitter<T>::fit()
{
    if (m_mode == FittingMode::Global) {
        fitGlobal();
    } else {
        fitLocal();
    }
}

template <class T>
void gsASG1LocalFitter<T>::fitLocal()
{
    // Step 0: Precompute linear gluing functions
    step0_computeGluingFunctions();

    // Step 1: Vertex quadratic minimization
    step1_solveVertexProblems();

    // Step 2: Interface quadratic minimization
    step2_solveInterfaceProblems();

    // Step 2b: Boundary edge minimization
    step2b_solveBoundaryEdges();

    // Step 3: Patch interior minimization
    step3_solvePatchInteriors();

    // Build output gsMultiPatch
    index_t nP = m_target.nPatches();
    m_result.clear();
    for (int pId = 0; pId < nP; ++pId) {
        gsTensorBSplineBasis<2, T> tBasis(m_kv, m_kv);
        typename gsGeometry<T>::uPtr patchGeom(new gsTensorBSpline<2, T>(tBasis, m_patchCP[pId]));
        m_result.addPatch(give(patchGeom));
    }
    for (size_t b = 0; b < m_target.boundaries().size(); ++b)
        m_result.addBoundary(m_target.boundaries()[b]);
    for (auto it = m_target.iBegin(); it != m_target.iEnd(); ++it)
        m_result.addInterface(*it);

    m_result.computeTopology();
}

template <class T>
void gsASG1LocalFitter<T>::fitGlobal()
{
    // Step 0: Precompute linear gluing functions
    step0_computeGluingFunctions();

    index_t nP = m_target.nPatches();
    index_t nI = m_target.nInterfaces();

    // Patch basis: S^{p, r}_k
    gsBSplineBasis<T> bbasis_p(m_kv);
    gsTensorBSplineBasis<2, T> tbasis(m_kv, m_kv);
    index_t m_n = bbasis_p.size();
    index_t nCP = tbasis.size();

    // Auxiliary f0 basis: S^{p, r+1}_k
    gsKnotVector<T> kv_0(T(0), T(1), m_k, m_p + 1, m_p - (m_r + 1), m_p);
    gsBSplineBasis<T> bbasis_0(kv_0);
    index_t n0 = bbasis_0.size();

    // Auxiliary f1 basis: S^{p-1, r}_k
    gsKnotVector<T> kv_1(T(0), T(1), m_k, (m_p - 1) + 1, (m_p - 1) - m_r, m_p - 1);
    gsBSplineBasis<T> bbasis_1(kv_1);
    index_t n1 = bbasis_1.size();

    T sigma = m_sigma;

    // 1D Gauss quadrature
    gsGaussRule<T> grule(m_p + 3);
    gsMatrix<T> qNodes1D;
    gsVector<T> qWeights1D;
    grule.mapToAll(m_kv.breaks(), qNodes1D, qWeights1D);
    int nQ1 = qNodes1D.cols();

    gsMatrix<T> B_val1D(nQ1, m_n), D_val1D(nQ1, m_n);
    B_val1D.setZero(); D_val1D.setZero();
    for (int q = 0; q < nQ1; ++q) {
        gsMatrix<T> pt(1, 1);
        pt(0, 0) = qNodes1D(0, q);
        gsMatrix<T> val = bbasis_p.eval(pt);
        gsMatrix<T> der = bbasis_p.deriv(pt);
        gsMatrix<index_t> act = bbasis_p.active(pt);
        for (int i = 0; i < act.rows(); ++i) {
            B_val1D(q, act(i, 0)) = val(i, 0);
            D_val1D(q, act(i, 0)) = der(i, 0);
        }
    }

    gsMatrix<T> W1D = qWeights1D.asDiagonal();
    gsMatrix<T> M1D = B_val1D.transpose() * W1D * B_val1D;
    gsMatrix<T> K1D = D_val1D.transpose() * W1D * D_val1D;

    gsMatrix<T> Q(nCP, nCP); Q.setZero();
    for (int iv1 = 0; iv1 < m_n; ++iv1) {
        for (int iu1 = 0; iu1 < m_n; ++iu1) {
            int a = iu1 + iv1 * m_n;
            for (int iv2 = 0; iv2 < m_n; ++iv2) {
                for (int iu2 = 0; iu2 < m_n; ++iu2) {
                    int b = iu2 + iv2 * m_n;
                    T val_m = M1D(iu1, iu2) * M1D(iv1, iv2);
                    T val_ku = K1D(iu1, iu2) * M1D(iv1, iv2);
                    T val_kv = M1D(iu1, iu2) * K1D(iv1, iv2);
                    Q(a, b) = val_m + sigma * (val_ku + val_kv);
                }
            }
        }
    }

    int nQ2 = nQ1 * nQ1;
    gsMatrix<T> pts2(2, nQ2);
    gsVector<T> w2(nQ2);
    for (int iv = 0; iv < nQ1; ++iv) {
        for (int iu = 0; iu < nQ1; ++iu) {
            int q = iu + iv * nQ1;
            pts2(0, q) = qNodes1D(0, iu);
            pts2(1, q) = qNodes1D(0, iv);
            w2(q) = qWeights1D(iu) * qWeights1D(iv);
        }
    }

    // Patch-scale normalization so large patches cannot overwhelm tiny neighbors near interfaces
    std::vector<gsMatrix<T>> valSAll(nP), derSAll(nP);
    std::vector<T> patchArea(nP, T(0));
    T sumArea = T(0);
    for (index_t p_idx = 0; p_idx < nP; ++p_idx) {
        valSAll[p_idx] = m_target.patch(p_idx).eval(pts2);
        derSAll[p_idx] = m_target.patch(p_idx).deriv(pts2);
        const auto& derS = derSAll[p_idx];
        T aP = T(0);
        for (int q = 0; q < nQ2; ++q) {
            T det = derS(0, q) * derS(3, q) - derS(2, q) * derS(1, q);
            aP += w2(q) * std::abs(det);
        }
        patchArea[p_idx] = aP;
        sumArea += aP;
    }
    T meanArea = (nP > 0 && sumArea > T(0)) ? (sumArea / static_cast<T>(nP)) : T(1);
    std::vector<T> wPatch(nP, T(1));
    for (index_t p_idx = 0; p_idx < nP; ++p_idx) {
        T denom = std::max(patchArea[p_idx], T(1e-6) * meanArea);
        wPatch[p_idx] = std::max(T(0.25), std::min(T(25.0), meanArea / denom));
    }

    index_t nVar = nP * nCP + nI * (n0 + n1);
    gsSparseEntries<T> kktEntries;
    kktEntries.reserve(static_cast<size_t>(nP) * nCP * std::min<index_t>(nCP, 49) + static_cast<size_t>(nI) * m_n * 32);
    for (index_t p_idx = 0; p_idx < nP; ++p_idx) {
        int off = static_cast<int>(p_idx * nCP);
        T wp = wPatch[p_idx];
        for (int a = 0; a < nCP; ++a)
            for (int b = 0; b < nCP; ++b)
                if (std::abs(Q(a, b)) > T(1e-15))
                    kktEntries.add(off + a, off + b, wp * Q(a, b));
    }

    gsVector<T> F_x(nVar), F_y(nVar);
    F_x.setZero(); F_y.setZero();

    for (index_t p_idx = 0; p_idx < nP; ++p_idx) {
        const gsMatrix<T>& valS = valSAll[p_idx];
        const gsMatrix<T>& derS = derSAll[p_idx];
        const T wp = wPatch[p_idx];
        int off = p_idx * nCP;

        for (int iv = 0; iv < nQ1; ++iv) {
            for (int iu = 0; iu < nQ1; ++iu) {
                int q = iu + iv * nQ1;
                T w = wp * w2(q);
                T sx = valS(0, q), sy = valS(1, q);
                T du_sx = derS(0, q), du_sy = derS(2, q);
                T dv_sx = derS(1, q), dv_sy = derS(3, q);

                for (int jv = 0; jv < m_n; ++jv) {
                    T bv = B_val1D(iv, jv);
                    T dv_b = D_val1D(iv, jv);
                    for (int ju = 0; ju < m_n; ++ju) {
                        T bu = B_val1D(iu, ju);
                        T du_b = D_val1D(iu, ju);
                        int a = off + (ju + jv * m_n);

                        T phi = bu * bv;
                        T dphi_u = du_b * bv;
                        T dphi_v = bu * dv_b;

                        F_x(a) += w * (sx * phi + sigma * (du_sx * dphi_u + dv_sx * dphi_v));
                        F_y(a) += w * (sy * phi + sigma * (du_sy * dphi_u + dv_sy * dphi_v));
                    }
                }
            }
        }
    }

    auto getCPIdx = [&](short_t nDir, int nIdx, int tIdx) -> int {
        return (nDir == 0) ? (nIdx + tIdx * m_n) : (tIdx + nIdx * m_n);
    };

    // Anchor exterior domain boundaries (L2 position only) so global AS-G1 preserves corners & curves.
    const T wBndGlob = T(500);
    gsMatrix<T> M1_bnd = wBndGlob * M1D;
    for (const auto& bs : m_target.boundaries()) {
        index_t p_idx = bs.patch;
        T wp = wPatch[p_idx];
        SideInfo si = getSideInfo(bs.side());
        int nBnd = si.par ? (m_n - 1) : 0;
        int off = p_idx * nCP;

        gsMatrix<T> ptsB(2, nQ1);
        ptsB.row(si.nDir).setConstant(si.par ? T(1) : T(0));
        ptsB.row(si.tDir) = qNodes1D.row(0);
        gsMatrix<T> valB = m_target.patch(p_idx).eval(ptsB);

        for (int j1 = 0; j1 < m_n; ++j1) {
            int a1 = off + getCPIdx(si.nDir, nBnd, j1);
            for (int j2 = 0; j2 < m_n; ++j2) {
                int a2 = off + getCPIdx(si.nDir, nBnd, j2);
                if (std::abs(M1_bnd(j1, j2)) > T(1e-15))
                    kktEntries.add(a1, a2, wp * M1_bnd(j1, j2));
            }
            T fx_b = 0, fy_b = 0;
            for (int q = 0; q < nQ1; ++q) {
                fx_b += qWeights1D(q) * valB(0, q) * B_val1D(q, j1);
                fy_b += qWeights1D(q) * valB(1, q) * B_val1D(q, j1);
            }
            F_x(a1) += wp * wBndGlob * fx_b;
            F_y(a1) += wp * wBndGlob * fy_b;
        }
    }

    gsMatrix<T> greville = bbasis_p.anchors();
    std::vector<std::vector<std::pair<int, T>>> constr_rows;

    int if_idx = 0;
    for (auto it = m_target.iBegin(); it != m_target.iEnd(); ++it, ++if_idx) {
        const auto& bi = *it;
        const auto& gd = m_gluing[if_idx];
        patchSide ps1 = bi.first();
        patchSide ps2 = bi.second();
        bool reversed2 = gd.reversed2;

        short_t nDir1 = ps1.direction();
        short_t nDir2 = ps2.direction();

        int bndIdx1 = ps1.parameter() ? (m_n - 1) : 0;
        int inIdx1  = ps1.parameter() ? (m_n - 2) : 1;
        int bndIdx2 = ps2.parameter() ? (m_n - 1) : 0;
        int inIdx2  = ps2.parameter() ? (m_n - 2) : 1;

        T dn_scale1 = m_p / (ps1.parameter() ? (m_kv[m_n + m_p] - m_kv[m_n - 1]) : (m_kv[m_p + 1] - m_kv[1]));
        T dn_scale2 = m_p / (ps2.parameter() ? (m_kv[m_n + m_p] - m_kv[m_n - 1]) : (m_kv[m_p + 1] - m_kv[1]));

        int f0_offset = nP * nCP + if_idx * (n0 + n1);
        int f1_offset = f0_offset + n0;

        int p1_off = ps1.patch * nCP;
        int p2_off = ps2.patch * nCP;

        for (int j = 0; j < m_n; ++j) {
            T xi = greville(0, j);

            gsMatrix<T> pt_xi(1, 1); pt_xi(0, 0) = xi;
            gsMatrix<T> v_p1 = bbasis_p.eval(pt_xi);
            gsMatrix<index_t> act_p1 = bbasis_p.active(pt_xi);

            T xi2 = reversed2 ? (T(1) - xi) : xi;
            gsMatrix<T> pt_xi2(1, 1); pt_xi2(0, 0) = xi2;
            gsMatrix<T> v_p2 = bbasis_p.eval(pt_xi2);
            gsMatrix<index_t> act_p2 = bbasis_p.active(pt_xi2);

            gsMatrix<T> v_0 = bbasis_0.eval(pt_xi);
            gsMatrix<T> d_0 = bbasis_0.deriv(pt_xi);
            gsMatrix<index_t> act_0 = bbasis_0.active(pt_xi);

            gsMatrix<T> v_1 = bbasis_1.eval(pt_xi);
            gsMatrix<index_t> act_1 = bbasis_1.active(pt_xi);

            // Constraint 1: f0^(m, m1)(xi) - f0^(m)(xi) = 0
            std::vector<std::pair<int, T>> r1;
            for (int i = 0; i < act_p1.rows(); ++i) {
                int tIdx1 = act_p1(i, 0);
                int a1 = p1_off + getCPIdx(nDir1, bndIdx1, tIdx1);
                r1.push_back({a1, v_p1(i, 0)});
            }
            for (int i = 0; i < act_0.rows(); ++i) {
                int idx0 = act_0(i, 0);
                r1.push_back({f0_offset + idx0, -v_0(i, 0)});
            }
            constr_rows.push_back(r1);

            // Constraint 2: f0^(m, m2)(xi2) - f0^(m)(xi) = 0
            std::vector<std::pair<int, T>> r2;
            for (int i = 0; i < act_p2.rows(); ++i) {
                int tIdx2 = act_p2(i, 0);
                int a2 = p2_off + getCPIdx(nDir2, bndIdx2, tIdx2);
                r2.push_back({a2, v_p2(i, 0)});
            }
            for (int i = 0; i < act_0.rows(); ++i) {
                int idx0 = act_0(i, 0);
                r2.push_back({f0_offset + idx0, -v_0(i, 0)});
            }
            constr_rows.push_back(r2);

            // Gluing functions at xi
            T a1 = gd.alpha1(xi);
            T a2 = gd.alpha2(xi);
            T b1 = gd.beta1(xi);
            T b2 = gd.beta2(xi);

            // Constraint 3: d_in1 - b1 (f0)' - a1 f1 = 0
            std::vector<std::pair<int, T>> r3;
            for (int i = 0; i < act_p1.rows(); ++i) {
                int tIdx1 = act_p1(i, 0);
                int a1_bnd = p1_off + getCPIdx(nDir1, bndIdx1, tIdx1);
                int a1_in  = p1_off + getCPIdx(nDir1, inIdx1,  tIdx1);
                r3.push_back({a1_bnd, -dn_scale1 * v_p1(i, 0)});
                r3.push_back({a1_in,   dn_scale1 * v_p1(i, 0)});
            }
            for (int i = 0; i < act_0.rows(); ++i) {
                int idx0 = act_0(i, 0);
                r3.push_back({f0_offset + idx0, -b1 * d_0(i, 0)});
            }
            for (int i = 0; i < act_1.rows(); ++i) {
                int idx1 = act_1(i, 0);
                r3.push_back({f1_offset + idx1, -a1 * v_1(i, 0)});
            }
            constr_rows.push_back(r3);

            // Constraint 4: d_in2 - b2 (f0)' + a2 f1 = 0
            std::vector<std::pair<int, T>> r4;
            for (int i = 0; i < act_p2.rows(); ++i) {
                int tIdx2 = act_p2(i, 0);
                int a2_bnd = p2_off + getCPIdx(nDir2, bndIdx2, tIdx2);
                int a2_in  = p2_off + getCPIdx(nDir2, inIdx2,  tIdx2);
                r4.push_back({a2_bnd, -dn_scale2 * v_p2(i, 0)});
                r4.push_back({a2_in,   dn_scale2 * v_p2(i, 0)});
            }
            for (int i = 0; i < act_0.rows(); ++i) {
                int idx0 = act_0(i, 0);
                r4.push_back({f0_offset + idx0, -b2 * d_0(i, 0)});
            }
            for (int i = 0; i < act_1.rows(); ++i) {
                int idx1 = act_1(i, 0);
                r4.push_back({f1_offset + idx1, a2 * v_1(i, 0)});
            }
            constr_rows.push_back(r4);
        }
    }

    int numC = static_cast<int>(constr_rows.size());
    int nTot = static_cast<int>(nVar) + numC;
    const index_t nPatchVars = nP * nCP;
    const index_t nAuxVars = nVar - nPatchVars;

    T qDiagScale = Q.diagonal().mean();
    if (!std::isfinite(qDiagScale) || qDiagScale <= T(1e-12)) qDiagScale = T(1);

    gsSparseEntries<T> cEntries;
    cEntries.reserve(static_cast<size_t>(numC) * 12);
    for (int c = 0; c < numC; ++c) {
        for (const auto& item : constr_rows[c]) {
            if (std::abs(item.second) <= T(1e-15)) continue;
            kktEntries.add(static_cast<int>(nVar) + c, item.first, item.second);
            kktEntries.add(item.first, static_cast<int>(nVar) + c, item.second);
            cEntries.add(c, item.first, item.second);
        }
    }

    gsSparseMatrix<T> C_sp(numC, nVar);
    C_sp.setFrom(cEntries);
    C_sp.makeCompressed();

    auto solveWithReg = [&](T epsAux, T epsC, gsVector<T>& x_x, gsVector<T>& x_y) -> bool {
        gsSparseEntries<T> fullEntries = kktEntries;
        for (index_t i = nPatchVars; i < nVar; ++i)
            fullEntries.add(static_cast<int>(i), static_cast<int>(i), epsAux);
        for (int c = 0; c < numC; ++c)
            fullEntries.add(static_cast<int>(nVar) + c, static_cast<int>(nVar) + c, -epsC);

        gsSparseMatrix<T> KKT_sp(nTot, nTot);
        KKT_sp.setFrom(fullEntries);
        KKT_sp.makeCompressed();

        typename gsSparseSolver<T>::LU lu;
        lu.compute(KKT_sp);
        if (lu.info() != gsEigen::Success)
            return false;

        x_x = gsVector<T>::Zero(nVar);
        x_y = gsVector<T>::Zero(nVar);
        gsVector<T> lam_x = gsVector<T>::Zero(numC);
        gsVector<T> lam_y = gsVector<T>::Zero(numC);

        for (int iter = 0; iter < 4; ++iter) {
            gsVector<T> rhs_x = gsVector<T>::Zero(nTot);
            gsVector<T> rhs_y = gsVector<T>::Zero(nTot);
            rhs_x.head(nVar) = F_x;
            rhs_y.head(nVar) = F_y;
            if (nAuxVars > 0) {
                rhs_x.segment(nPatchVars, nAuxVars) += epsAux * x_x.tail(nAuxVars);
                rhs_y.segment(nPatchVars, nAuxVars) += epsAux * x_y.tail(nAuxVars);
            }
            rhs_x.tail(numC) = -epsC * lam_x;
            rhs_y.tail(numC) = -epsC * lam_y;

            gsVector<T> sol_x = lu.solve(rhs_x);
            gsVector<T> sol_y = lu.solve(rhs_y);
            if (lu.info() != gsEigen::Success)
                return false;

            x_x = sol_x.head(nVar); lam_x = sol_x.tail(numC);
            x_y = sol_y.head(nVar); lam_y = sol_y.tail(numC);
            T cRes = std::max((C_sp * x_x).template lpNorm<gsEigen::Infinity>(),
                              (C_sp * x_y).template lpNorm<gsEigen::Infinity>());
            if (cRes < T(1e-13)) break;
        }
        return true;
    };

    gsVector<T> sol_x, sol_y;
    if (!solveWithReg(T(1e-11) * qDiagScale, T(1e-10) * qDiagScale, sol_x, sol_y)) {
        if (!solveWithReg(T(1e-9) * qDiagScale, T(1e-8) * qDiagScale, sol_x, sol_y)) {
            sol_x = gsVector<T>::Zero(nVar);
            sol_y = gsVector<T>::Zero(nVar);
            gsWarn << "gsASG1LocalFitter::fitGlobal: SparseLU factorization failed.\n";
        }
    }

    m_result.clear();
    for (index_t p_idx = 0; p_idx < nP; ++p_idx) {
        gsMatrix<T> cp(nCP, 2);
        for (int a = 0; a < nCP; ++a) {
            cp(a, 0) = sol_x(p_idx * nCP + a);
            cp(a, 1) = sol_y(p_idx * nCP + a);
        }
        m_patchCP[p_idx] = cp;
        gsTensorBSplineBasis<2, T> tBasis(m_kv, m_kv);
        typename gsGeometry<T>::uPtr patchGeom(new gsTensorBSpline<2, T>(tBasis, cp));
        m_result.addPatch(give(patchGeom));
    }

    for (size_t b = 0; b < m_target.boundaries().size(); ++b)
        m_result.addBoundary(m_target.boundaries()[b]);
    for (auto it = m_target.iBegin(); it != m_target.iEnd(); ++it)
        m_result.addInterface(*it);

    m_result.computeTopology();
}

template <class T>
bool gsASG1LocalFitter<T>::checkASG1(T eps) const
{
    m_max_res_a = T(0);
    m_max_res_b = T(0);
    bool all_valid = true;

    for (auto it = m_result.iBegin(); it != m_result.iEnd(); ++it) {
        auto S_samp = sampleInterface(m_result, *it, 5);
        if (S_samp.D1.minCoeff() * S_samp.D1.maxCoeff() <= 0 ||
            S_samp.D2.minCoeff() * S_samp.D2.maxCoeff() <= 0) {
            all_valid = false;
            continue;
        }
        const bool sameSign = (S_samp.D1.minCoeff() * S_samp.D2.minCoeff() > 0);
        if (sameSign) S_samp.D1 = -S_samp.D1;

        index_t N = S_samp.size();
        gsMatrix<T> Phi(N, 4);
        gsVector<T> p0 = T(1) - S_samp.nodes.row(0).array();
        gsVector<T> p1 = S_samp.nodes.row(0).array();
        Phi.col(0) = p0.cwiseProduct(S_samp.D2);
        Phi.col(1) = p1.cwiseProduct(S_samp.D2);
        Phi.col(2) = p0.cwiseProduct(S_samp.D1);
        Phi.col(3) = p1.cwiseProduct(S_samp.D1);
        gsMatrix<T> G = Phi.transpose() * S_samp.weights.asDiagonal() * Phi;
        const T tikh = T(1e-10) * G.diagonal().cwiseAbs().maxCoeff();
        G(0,0) += tikh; G(1,1) += tikh; G(0,1) -= tikh; G(1,0) -= tikh;
        G(2,2) += tikh; G(3,3) += tikh; G(2,3) -= tikh; G(3,2) -= tikh;
        gsVector<T> c(4); c.setConstant(T(0.5));
        gsMatrix<T> K(5,5); K.setZero();
        K.block(0,0,4,4) = T(2) * G;
        K.block(0,4,4,1) = c;
        K.block(4,0,1,4) = c.transpose();
        gsVector<T> r(5); r.setZero(); r(4) = 1;
        gsVector<T> alpha = K.fullPivLu().solve(r).head(4);
        T res_a = S_samp.integrate((Phi * alpha).array().square());

        gsMatrix<T> Psi = Phi;
        Psi.rightCols(2) *= -1;
        gsMatrix<T> H = Psi.transpose() * S_samp.weights.asDiagonal() * Psi;
        gsVector<T> d = Psi.transpose() * S_samp.weights.asDiagonal() * S_samp.D3;
        const T tikhB = T(1e-10) * H.diagonal().cwiseAbs().maxCoeff();
        H(0,0) += tikhB; H(2,2) += tikhB; H(0,2) -= tikhB; H(2,0) -= tikhB;
        H(1,1) += tikhB; H(3,3) += tikhB; H(1,3) -= tikhB; H(3,1) -= tikhB;
        gsVector<T> e(4);
        {
            gsVector<T> alpha1 = alpha[0] * p0 + alpha[1] * p1;
            gsVector<T> alpha2 = alpha[2] * p0 + alpha[3] * p1;
            e(0) =  S_samp.integrate(alpha1.cwiseProduct(p0));
            e(1) =  S_samp.integrate(alpha1.cwiseProduct(p1));
            e(2) = -S_samp.integrate(alpha2.cwiseProduct(p0));
            e(3) = -S_samp.integrate(alpha2.cwiseProduct(p1));
        }
        gsMatrix<T> Kb(5,5); Kb.setZero();
        Kb.block(0,0,4,4) = T(2) * H;
        Kb.block(0,4,4,1) = e;
        Kb.block(4,0,1,4) = e.transpose();
        gsVector<T> rb(5); rb.head(4) = T(2) * d; rb(4) = 0;
        gsVector<T> beta = Kb.fullPivLu().solve(rb).head(4);
        T res_b = S_samp.integrate((Psi * beta - S_samp.D3).array().square());

        m_max_res_a = std::max(m_max_res_a, res_a);
        m_max_res_b = std::max(m_max_res_b, res_b);
        if (res_a > eps || res_b > eps) all_valid = false;
    }

    return all_valid;
}

template <class T>
bool gsASG1LocalFitter<T>::unifyPatchOrientations(gsMultiPatch<T>& mp)
{
    int flippedCount = 0;
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        auto& geom = mp.patch(p);
        // Compute mean Jacobian determinant
        T sumDet = 0;
        int count = 0;
        for (int i = 0; i <= 2; ++i) {
            for (int j = 0; j <= 2; ++j) {
                gsVector<T> u(2);
                u << i * T(0.5), j * T(0.5);
                gsMatrix<T> jac;
                geom.jacobian_into(u, jac);
                T detJ = jac(0, 0) * jac(1, 1) - jac(0, 1) * jac(1, 0);
                sumDet += detJ;
                count++;
            }
        }
        T meanDet = sumDet / count;
        if (meanDet < T(0)) {
            // Flip u-direction of patch
            auto* bsp = dynamic_cast<gsTensorBSpline<2, T>*>(&geom);
            if (bsp) {
                int nu = bsp->basis().size(0);
                int nv = bsp->basis().size(1);
                gsMatrix<T> coefs = bsp->coefs();
                gsMatrix<T> new_coefs = coefs;
                for (int i = 0; i < nu; ++i) {
                    for (int j = 0; j < nv; ++j) {
                        new_coefs.row(j * nu + (nu - 1 - i)) = coefs.row(j * nu + i);
                    }
                }
                bsp->setCoefs(new_coefs);
                flippedCount++;
            } else {
                auto* nurbs = dynamic_cast<gsTensorNurbs<2, T>*>(&geom);
                if (nurbs) {
                    int nu = nurbs->basis().size(0);
                    int nv = nurbs->basis().size(1);
                    gsMatrix<T> coefs = nurbs->coefs();
                    gsMatrix<T> weights = nurbs->weights();
                    gsMatrix<T> new_coefs = coefs;
                    gsMatrix<T> new_weights = weights;
                    for (int i = 0; i < nu; ++i) {
                        for (int j = 0; j < nv; ++j) {
                            int old_idx = j * nu + i;
                            int new_idx = j * nu + (nu - 1 - i);
                            new_coefs.row(new_idx) = coefs.row(old_idx);
                            new_weights(new_idx, 0) = weights(old_idx, 0);
                        }
                    }
                    nurbs->setCoefs(new_coefs);
                    nurbs->weights() = new_weights;
                    flippedCount++;
                }
            }
        }
    }
    if (flippedCount > 0) {
        mp.computeTopology();
    }
    return flippedCount > 0;
}

} // namespace gismo

