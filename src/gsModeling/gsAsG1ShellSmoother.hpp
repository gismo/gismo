/** @file gsAsG1ShellSmoother.hpp

    @brief 3-component multi-patch and geometric multigrid smoothers & domain
           decomposition preconditioners for Kirchhoff-Love shells on AS-G1
           surfaces (Hasanova, S. Takacs, T. Takacs 2026).

    Implements:
      - gsNodalBlockGaussSeidelOp      ("nodal_gs")   : 3x3 nodal block GS removing A_3 tilt locking
      - gsAsG1ShellSkeletonSmootherOp  ("ring1")      : Nodal GS + 3-component Ring-1 skeleton Cholesky
      - gsAsG1ShellBlockSmootherOp     ("line_ring1") : 3-component u-strip / v-strip / Ring-1 LDLT
      - gsAsG1ShellScmsSmootherOp      ("scms" / "scms_hybrid"):
            O(p N_h) h- and p-robust tangent-normal frame SCMS (2nd-order membrane + 4th-order bending)
            + r_p = p + 1 overlapping 3-component skeleton Schwarz (matching Lemma 10 O(ph) support)
      - gsAsG1ShellPatchSchwarzPrecOp  ("schwarz")    : Single-level parallel Patch-Interior + Skeleton PCG

    This file is part of the G+Smoother / G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <gsModeling/gsAsG1Smoother.hpp>
#include <gsCore/gsDofMapper.h>
#include <gsCore/gsMultiBasis.h>
#include <gsCore/gsMultiPatch.h>
#include <gsSolver/gsPreconditioner.h>

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

namespace gismo {

namespace shell_internal {

/// Group free global DOFs across components c in {0, 1, 2} that share the same
/// scalar AS-G1 basis node (patch, localArgyrisCol).
template <class T>
std::vector<std::vector<index_t>> collectNodalDofGroups(
    const std::vector<gsArgyrisEmbedding<T>>& argBasis,
    const gsDofMapper& mapper,
    index_t nComp = 3)
{
    const index_t nFree = mapper.freeSize();
    std::vector<bool> visited(nFree, false);
    std::vector<std::vector<index_t>> groups;
    groups.reserve(static_cast<size_t>(nFree / std::max<index_t>(nComp, 1) + 1));

    for (size_t p = 0; p < argBasis.size(); ++p)
    {
        const index_t nLoc = argBasis[p].matrix.cols();
        for (index_t loc = 0; loc < nLoc; ++loc)
        {
            // Check if any component at this scalar node is free and unvisited
            bool anyUnvisited = false;
            std::vector<index_t> grp;
            grp.reserve(nComp);
            for (index_t c = 0; c < nComp; ++c)
            {
                if (mapper.is_free(loc, static_cast<index_t>(p), c))
                {
                    const index_t g = mapper.index(loc, static_cast<index_t>(p), c);
                    if (g >= 0 && g < nFree)
                    {
                        if (!visited[g])
                            anyUnvisited = true;
                        grp.push_back(g);
                    }
                }
            }
            if (anyUnvisited && !grp.empty())
            {
                std::vector<index_t> fresh;
                fresh.reserve(grp.size());
                for (index_t g : grp)
                {
                    if (!visited[g])
                    {
                        visited[g] = true;
                        fresh.push_back(g);
                    }
                }
                if (!fresh.empty())
                    groups.push_back(std::move(fresh));
            }
        }
    }
    return groups;
}

/// Collect 3-component free DOFs on the AS-G1 skeleton + r_p interior boundary rings,
/// ordered node-by-node across components (u_x, u_y, u_z) for minimal Cholesky fill-in.
template <class T>
std::vector<index_t> collectShellCoupledStripDofs(
    const gsMultiPatch<T>& mp,
    const gsMultiBasis<T>& dbasis,
    const std::vector<gsArgyrisEmbedding<T>>& argBasis,
    const gsDofMapper& mapper,
    index_t r_p = 1,
    bool includeOuterBoundaryRing = true,
    index_t nComp = 3)
{
    const index_t nFree = mapper.freeSize();
    std::vector<bool> inSet(nFree, false);
    std::vector<index_t> dofs;

    auto addNode = [&](index_t patch, index_t localCol) {
        for (index_t c = 0; c < nComp; ++c)
        {
            if (mapper.is_free(localCol, patch, c))
            {
                const index_t g = mapper.index(localCol, patch, c);
                if (g >= 0 && g < nFree && !inSet[g])
                {
                    inSet[g] = true;
                    dofs.push_back(g);
                }
            }
        }
    };

    // Determine which sides of each patch are interfaces
    const size_t nP = mp.nPatches();
    std::vector<std::array<bool, 4>> isInterfaceSide(nP, {false, false, false, false});
    for (auto it = mp.iBegin(); it != mp.iEnd(); ++it)
    {
        isInterfaceSide[it->first().patch][it->first().m_index - 1] = true;
        isInterfaceSide[it->second().patch][it->second().m_index - 1] = true;
    }

    for (size_t p = 0; p < nP; ++p)
    {
        const gsVector<index_t, 13>& sz = argBasis[p].sizes;
        const index_t nInt = sz[0];
        const index_t nCols = argBasis[p].matrix.cols();

        // 1. All non-interior Argyris DOFs (edges level-0, level-1, and corners)
        for (index_t col = nInt; col < nCols; ++col)
            addNode(static_cast<index_t>(p), col);

        // 2. Interior boundary rings within distance r_p of interfaces (or all sides)
        //    (r_p == 0 disables rings; r_p < 0 selects the default p + 1 overlapping ring width)
        if (r_p == 0 || nInt == 0)
            continue;

        const gsTensorBSplineBasis<2, T>& tb =
            dynamic_cast<const gsTensorBSplineBasis<2, T>&>(dbasis[p]);
        const index_t nu = tb.component(0).size();
        const index_t nv = tb.component(1).size();
        const index_t mu = nu - 4;
        const index_t mv = nv - 4;
        if (mu <= 0 || mv <= 0 || mu * mv != nInt)
            continue;

        const index_t effRp = (r_p < 0) ? (std::max(tb.degree(0), tb.degree(1)) + 1) : r_p;
        const bool west  = includeOuterBoundaryRing || isInterfaceSide[p][0];
        const bool east  = includeOuterBoundaryRing || isInterfaceSide[p][1];
        const bool south = includeOuterBoundaryRing || isInterfaceSide[p][2];
        const bool north = includeOuterBoundaryRing || isInterfaceSide[p][3];

        for (index_t j = 0; j < mv; ++j)
        {
            for (index_t i = 0; i < mu; ++i)
            {
                const bool nearSide =
                    (west  && i < effRp) ||
                    (east  && i >= mu - effRp) ||
                    (south && j < effRp) ||
                    (north && j >= mv - effRp);
                if (nearSide)
                    addNode(static_cast<index_t>(p), i + j * mu);
            }
        }
    }
    return dofs;
}

/// Sample mean tangent-normal orthonormal frame R_p = [e1, e2, n_mean] in SO(3)
/// and mean metric factors (detMean, invA11Mean, invA22Mean) on a 3D surface patch.
template <class T>
struct ShellPatchGeometryInfo
{
    gsMatrix<T, 3, 3> R; // columns: e1, e2, nMean (R^T R = I)
    T detMean = T(1);
    T invA11Mean = T(1);
    T invA22Mean = T(1);
    T invA11SqMean = T(1);
    T invA22SqMean = T(1);
    T curvFrobSqMean = T(0); // mean ||A^{-1} B||_F^2 (membrane-curvature coupling on normal mode)
};

template <class T>
ShellPatchGeometryInfo<T> sampleShellPatchGeometry(const gsGeometry<T>& geo, index_t nSamples = 4)
{
    ShellPatchGeometryInfo<T> info;
    const gsMatrix<T> supp = geo.support();
    gsMatrix<T> pts(2, nSamples * nSamples);
    for (index_t j = 0; j < nSamples; ++j)
        for (index_t i = 0; i < nSamples; ++i)
        {
            const T tu = (T(i) + T(0.5)) / T(nSamples);
            const T tv = (T(j) + T(0.5)) / T(nSamples);
            pts(0, i + j * nSamples) = supp(0, 0) + tu * (supp(0, 1) - supp(0, 0));
            pts(1, i + j * nSamples) = supp(1, 0) + tv * (supp(1, 1) - supp(1, 0));
        }

    gsMatrix<T> d1 = geo.deriv(pts);
    gsMatrix<T> d2 = geo.deriv2(pts);
    gsVector<T, 3> avgN = gsVector<T, 3>::Zero();
    gsVector<T, 3> avgA1 = gsVector<T, 3>::Zero();
    T sumDet = 0, sumA11 = 0, sumA22 = 0, sumA11Sq = 0, sumA22Sq = 0, sumCurv2 = 0;
    index_t valid = 0;

    for (index_t q = 0; q < pts.cols(); ++q)
    {
        gsVector<T, 3> A1, A2, A11, A22, A12;
        for (int c = 0; c < 3; ++c)
        {
            A1(c)  = d1(2 * c + 0, q);
            A2(c)  = d1(2 * c + 1, q);
            A11(c) = d2(3 * c + 0, q);
            A22(c) = d2(3 * c + 1, q);
            A12(c) = d2(3 * c + 2, q);
        }
        const T a11 = A1.squaredNorm();
        const T a22 = A2.squaredNorm();
        const T a12 = A1.dot(A2);
        const T detA = a11 * a22 - a12 * a12;
        if (detA <= T(1e-24)) continue;

        const T dS = std::sqrt(detA);
        const gsVector<T, 3> n = A1.cross(A2) / dS;
        avgN += n;
        avgA1 += A1 / std::max(A1.norm(), T(1e-15));
        const T inv11 = a22 / detA;
        const T inv22 = a11 / detA;
        const T inv12 = -a12 / detA;

        // Second fundamental form B_{alpha beta} = A_{alpha,beta} . n and ||A^{-1} B||_F^2
        const T b11 = A11.dot(n), b22 = A22.dot(n), b12 = A12.dot(n);
        const T m00 = inv11 * b11 + inv12 * b12;
        const T m01 = inv11 * b12 + inv12 * b22;
        const T m10 = inv12 * b11 + inv22 * b12;
        const T m11 = inv12 * b12 + inv22 * b22;
        const T curvFrob2 = m00 * m00 + T(2) * m01 * m10 + m11 * m11;

        sumDet   += dS;
        sumA11   += inv11;
        sumA22   += inv22;
        sumA11Sq += inv11 * inv11;
        sumA22Sq += inv22 * inv22;
        sumCurv2 += curvFrob2;
        ++valid;
    }

    if (valid > 0)
    {
        info.detMean        = sumDet / T(valid);
        info.invA11Mean     = sumA11 / T(valid);
        info.invA22Mean     = sumA22 / T(valid);
        info.invA11SqMean   = sumA11Sq / T(valid);
        info.invA22SqMean   = sumA22Sq / T(valid);
        info.curvFrobSqMean = sumCurv2 / T(valid);
    }

    gsVector<T, 3> nMean;
    if (avgN.norm() > T(1e-12))
        nMean = avgN.normalized();
    else
        nMean << T(0), T(0), T(1);
    gsVector<T, 3> e1 = avgA1 - avgA1.dot(nMean) * nMean;
    if (e1.norm() < T(1e-8))
    {
        gsVector<T, 3> trial;
        if (std::abs(nMean(0)) < T(0.9))
            trial << T(1), T(0), T(0);
        else
            trial << T(0), T(1), T(0);
        e1 = trial - trial.dot(nMean) * nMean;
    }
    e1.normalize();
    gsVector<T, 3> e2 = nMean.cross(e1).normalized();
    info.R.col(0) = e1;
    info.R.col(1) = e2;
    info.R.col(2) = nMean;
    return info;
}

/// Single-pass symmetric assembly of 1D clamped interior mass M0, 2nd-order stiffness K0,
/// and 4th-order biharmonic stiffness B0 on S^0_{p,k,Z} (indices 2..n-3).
template <class T>
void assembleUnivariateInteriorShellOperators(const gsBSplineBasis<T>& b1d,
                                              gsSparseMatrix<T>& M0,
                                              gsSparseMatrix<T>& K0,
                                              gsSparseMatrix<T>& B0,
                                              T& hMin)
{
    const index_t n = b1d.size();
    const index_t m = std::max<index_t>(0, n - 4);
    const short_t deg = b1d.degree();
    std::vector<T> uknots;
    hMin = internal::computeMinKnotSpan(b1d, uknots);

    M0.resize(m, m);
    K0.resize(m, m);
    B0.resize(m, m);
    if (m <= 0) return;

    gsGaussRule<T> rule(deg + 2);
    gsMatrix<T> qNodes;
    gsVector<T> qWeights;
    std::vector<gsMatrix<T>> ders;
    gsMatrix<index_t> act;

    const size_t estEntries = static_cast<size_t>(m) * static_cast<size_t>(2 * deg + 1);
    gsSparseEntries<T> eM, eK, eB;
    eM.reserve(estEntries);
    eK.reserve(estEntries);
    eB.reserve(estEntries);

    for (size_t s = 0; s + 1 < uknots.size(); ++s)
    {
        rule.mapTo(uknots[s], uknots[s + 1], qNodes, qWeights);
        b1d.evalAllDers_into(qNodes, 2, ders);
        b1d.active_into(qNodes.col(0), act);

        const index_t nAct = act.rows();
        const index_t nQ = qWeights.rows();
        for (index_t a = 0; a < nAct; ++a)
        {
            const index_t ia = act(a, 0) - 2;
            if (ia < 0 || ia >= m) continue;
            for (index_t b = a; b < nAct; ++b)
            {
                const index_t ib = act(b, 0) - 2;
                if (ib < 0 || ib >= m) continue;
                T mv = T(0), kv = T(0), bv = T(0);
                for (index_t q = 0; q < nQ; ++q)
                {
                    const T w = qWeights(q, 0);
                    mv += w * ders[0](a, q) * ders[0](b, q);
                    kv += w * ders[1](a, q) * ders[1](b, q);
                    bv += w * ders[2](a, q) * ders[2](b, q);
                }
                eM.add(ia, ib, mv);
                eK.add(ia, ib, kv);
                eB.add(ia, ib, bv);
                if (b != a)
                {
                    eM.add(ib, ia, mv);
                    eK.add(ib, ia, kv);
                    eB.add(ib, ia, bv);
                }
            }
        }
    }
    M0.setFrom(eM);
    K0.setFrom(eK);
    B0.setFrom(eB);
}

/// Evaluate smooth local tangent-normal orthonormal frames R_k = [e1, e2, n] in SO(3)
/// at all (mu x mv) interior Greville abscissae of a 3D surface patch (flat 9*mu*mv array).
template <class T>
void computeLocalGrevilleFrames(const gsGeometry<T>& geo,
                                const gsTensorBSplineBasis<2, T>& tb,
                                const gsMatrix<T, 3, 3>& fallbackR,
                                std::vector<T>& framesOut)
{
    const gsBSplineBasis<T>& bu = tb.component(0);
    const gsBSplineBasis<T>& bv = tb.component(1);
    const index_t mu = bu.size() - 4;
    const index_t mv = bv.size() - 4;
    const index_t n = mu * mv;
    framesOut.resize(static_cast<size_t>(9 * n));
    if (n <= 0) return;

    const gsMatrix<T> ancU = bu.anchors();
    const gsMatrix<T> ancV = bv.anchors();
    gsMatrix<T> pts(2, n);
    for (index_t j = 0; j < mv; ++j)
        for (index_t i = 0; i < mu; ++i)
        {
            const index_t k = i + j * mu;
            pts(0, k) = ancU(0, i + 2);
            pts(1, k) = ancV(0, j + 2);
        }

    const gsMatrix<T> d1 = geo.deriv(pts);
    for (index_t k = 0; k < n; ++k)
    {
        gsVector<T, 3> A1, A2;
        for (int c = 0; c < 3; ++c)
        {
            A1(c) = d1(2 * c + 0, k);
            A2(c) = d1(2 * c + 1, k);
        }
        gsVector<T, 3> nVec = A1.cross(A2);
        const T nNorm = nVec.norm();
        const T a1Norm = A1.norm();
        T* dst = framesOut.data() + 9 * k;
        if (nNorm > T(1e-14) && a1Norm > T(1e-14))
        {
            nVec /= nNorm;
            const gsVector<T, 3> e1 = A1 / a1Norm;
            const gsVector<T, 3> e2 = nVec.cross(e1).normalized();
            dst[0] = e1(0);   dst[1] = e1(1);   dst[2] = e1(2);
            dst[3] = e2(0);   dst[4] = e2(1);   dst[5] = e2(2);
            dst[6] = nVec(0); dst[7] = nVec(1); dst[8] = nVec(2);
        }
        else
        {
            for (int c = 0; c < 3; ++c)
                for (int r = 0; r < 3; ++r)
                    dst[3 * c + r] = fallbackR(r, c);
        }
    }
}

/// Check whether distinct 3-component patch interior DOF sets have zero mutual coupling in compressed A.
template <class T>
bool areShellPatchInteriorsDecoupled(const gsSparseMatrix<T>& A,
                                     const std::vector<std::vector<index_t>>& dofSets)
{
    if (dofSets.size() <= 1) return true;
    GISMO_ASSERT(A.isCompressed(), "areShellPatchInteriorsDecoupled requires compressed A.");
    typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;

    std::vector<int> owner(A.rows(), -1);
    for (size_t p = 0; p < dofSets.size(); ++p)
        for (index_t dof : dofSets[p])
            if (dof >= 0)
            {
                if (owner[dof] >= 0 && owner[dof] != static_cast<int>(p))
                    return false;
                owner[dof] = static_cast<int>(p);
            }

    const StorageIndex* outer = A.outerIndexPtr();
    const StorageIndex* inner = A.innerIndexPtr();
    for (size_t p = 0; p < dofSets.size(); ++p)
    {
        const int pid = static_cast<int>(p);
        for (index_t row : dofSets[p])
        {
            if (row < 0) continue;
            for (StorageIndex k = outer[row], end = outer[row + 1]; k < end; ++k)
            {
                const int colOwner = owner[inner[k]];
                if (colOwner >= 0 && colOwner != pid)
                    return false;
            }
        }
    }
    return true;
}

/// Estimate lambda_max(M0^{-1} K0) via banded Cholesky power iteration.
template <class T>
T estimate1DMaxEig(const internal::BandedSPDCholesky<T>& cholM,
                   const gsSparseMatrix<T>& K)
{
    const index_t n = cholM.size();
    if (n <= 0) return T(1);
    gsVector<T> v(n);
    for (index_t i = 0; i < n; ++i)
        v(i) = std::sin(T(i + 1) * T(1.37)) + T(0.5) * std::cos(T(i + 1) * T(0.73));
    v.normalize();
    T lamMax = T(1), prev = T(0);
    gsVector<T> Kv(n);
    gsMatrix<T> w(n, 1);
    for (int it = 0; it < 20; ++it)
    {
        Kv.noalias() = K * v;
        const T vKv = v.dot(Kv);
        if (vKv <= T(1e-30)) break;
        w.col(0) = Kv;
        cholM.solveLeftInPlace(w);
        const T wKv = w.col(0).dot(Kv);
        const T lam = (wKv > T(0)) ? (wKv / vKv) : T(0);
        if (lam > T(0)) lamMax = lam;
        const T wn = w.col(0).norm();
        if (wn <= T(1e-30)) break;
        v = w.col(0) / wn;
        if (it >= 5 && prev > T(0) && std::abs(lamMax - prev) <= T(1e-4) * lamMax)
            break;
        prev = lamMax;
    }
    return T(1.02) * lamMax;
}

} // namespace shell_internal

// ====================================================================
// 1. 3x3 Nodal Block Gauss-Seidel Smoother (A-symmetric step / stepT)
// ====================================================================
template <class T>
class gsNodalBlockGaussSeidelOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::unique_ptr<gsNodalBlockGaussSeidelOp> uPtr;

    gsNodalBlockGaussSeidelOp(const gsSparseMatrix<T>& mat,
                              const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                              const gsDofMapper& mapper,
                              index_t nComp = 3)
        : m_matHolder(mat)
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        const auto groups = shell_internal::collectNodalDofGroups(argBasis, mapper, nComp);
        m_blocks.reserve(groups.size());

        typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;
        const StorageIndex* outer = A.outerIndexPtr();
        const StorageIndex* inner = A.innerIndexPtr();
        const T* vals = A.valuePtr();

        for (const auto& grp : groups)
        {
            NodalBlock blk;
            blk.sz = static_cast<int>(grp.size());
            for (int a = 0; a < blk.sz; ++a)
                blk.dofs[a] = grp[a];

            // Extract small dense symmetric diagonal block (1x1, 2x2, or 3x3) and invert
            gsMatrix<T> D(blk.sz, blk.sz);
            D.setZero();
            for (int a = 0; a < blk.sz; ++a)
            {
                const index_t row = blk.dofs[a];
                for (StorageIndex k = outer[row], end = outer[row + 1]; k < end; ++k)
                {
                    const index_t col = inner[k];
                    for (int b = 0; b < blk.sz; ++b)
                        if (col == blk.dofs[b])
                            D(a, b) = vals[k];
                }
            }
            for (int a = 0; a < blk.sz; ++a)
                if (std::abs(D(a, a)) < T(1e-30))
                    D(a, a) = T(1);

            gsMatrix<T> Dinv = D.ldlt().solve(gsMatrix<T>::Identity(blk.sz, blk.sz));
            for (int a = 0; a < blk.sz; ++a)
                for (int b = 0; b < blk.sz; ++b)
                    blk.invD[a * 3 + b] = Dinv(a, b);
            m_blocks.push_back(blk);
        }
    }

    static uPtr make(const gsSparseMatrix<T>& mat,
                     const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                     const gsDofMapper& mapper,
                     index_t nComp = 3)
    {
        return uPtr(new gsNodalBlockGaussSeidelOp(mat, argBasis, mapper, nComp));
    }

    void step(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        const index_t ncols = rhs.cols();
        for (size_t b = 0; b < m_blocks.size(); ++b)
            relaxBlock(A, m_blocks[b], rhs, x, ncols);
    }

    void stepT(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        const index_t ncols = rhs.cols();
        for (size_t b = m_blocks.size(); b-- > 0;)
            relaxBlock(A, m_blocks[b], rhs, x, ncols);
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    struct NodalBlock
    {
        int sz = 0;
        index_t dofs[3] = {-1, -1, -1};
        T invD[9] = {0};
    };

    static inline void relaxBlock(const gsSparseMatrix<T>& A,
                                  const NodalBlock& blk,
                                  const gsMatrix<T>& rhs,
                                  gsMatrix<T>& x,
                                  index_t ncols)
    {
        typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;
        const StorageIndex* outer = A.outerIndexPtr();
        const StorageIndex* inner = A.innerIndexPtr();
        const T* vals = A.valuePtr();
        const index_t nRows = rhs.rows();

        if (blk.sz == 3)
        {
            const index_t d0 = blk.dofs[0], d1 = blk.dofs[1], d2 = blk.dofs[2];
            const StorageIndex s0 = outer[d0], e0 = outer[d0 + 1];
            const StorageIndex s1 = outer[d1], e1 = outer[d1 + 1];
            const StorageIndex s2 = outer[d2], e2 = outer[d2 + 1];
            const T* invD = blk.invD;

            for (index_t col = 0; col < ncols; ++col)
            {
                const T* rPtr = rhs.data() + col * nRows;
                T* xPtr = x.data() + col * nRows;
                T r0 = rPtr[d0], r1 = rPtr[d1], r2 = rPtr[d2];
                for (StorageIndex k = s0; k < e0; ++k) r0 -= vals[k] * xPtr[inner[k]];
                for (StorageIndex k = s1; k < e1; ++k) r1 -= vals[k] * xPtr[inner[k]];
                for (StorageIndex k = s2; k < e2; ++k) r2 -= vals[k] * xPtr[inner[k]];

                xPtr[d0] += invD[0] * r0 + invD[1] * r1 + invD[2] * r2;
                xPtr[d1] += invD[3] * r0 + invD[4] * r1 + invD[5] * r2;
                xPtr[d2] += invD[6] * r0 + invD[7] * r1 + invD[8] * r2;
            }
            return;
        }

        for (index_t col = 0; col < ncols; ++col)
        {
            const T* rPtr = rhs.data() + col * nRows;
            T* xPtr = x.data() + col * nRows;
            T res[3] = {0, 0, 0};
            for (int a = 0; a < blk.sz; ++a)
            {
                const index_t row = blk.dofs[a];
                T acc = rPtr[row];
                for (StorageIndex k = outer[row], end = outer[row + 1]; k < end; ++k)
                    acc -= vals[k] * xPtr[inner[k]];
                res[a] = acc;
            }
            for (int a = 0; a < blk.sz; ++a)
            {
                T upd = T(0);
                for (int c = 0; c < blk.sz; ++c)
                    upd += blk.invD[a * 3 + c] * res[c];
                xPtr[blk.dofs[a]] += upd;
            }
        }
    }

    internal::CompressedMatrixHolder<T> m_matHolder;
    std::vector<NodalBlock> m_blocks;
};

// ====================================================================
// 2. Ring-1 Skeleton + 3x3 Nodal GS Smoother ("ring1")
// ====================================================================
template <class T>
class gsAsG1ShellSkeletonSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::unique_ptr<gsAsG1ShellSkeletonSmootherOp> uPtr;

    gsAsG1ShellSkeletonSmootherOp(const gsSparseMatrix<T>& mat,
                                  const gsMultiPatch<T>& mp,
                                  const gsMultiBasis<T>& dbasis,
                                  const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                                  const gsDofMapper& mapper,
                                  index_t r_p = 1)
        : m_matHolder(mat)
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        m_nodalGs = gsNodalBlockGaussSeidelOp<T>::make(A, argBasis, mapper, 3);
        std::vector<index_t> globToLoc(A.rows(), -1);
        const std::vector<index_t> skelDofs =
            shell_internal::collectShellCoupledStripDofs(mp, dbasis, argBasis, mapper, r_p, true, 3);
        m_skeleton.init(A, skelDofs, globToLoc, 48);
    }

    static uPtr make(const gsSparseMatrix<T>& mat,
                     const gsMultiPatch<T>& mp,
                     const gsMultiBasis<T>& dbasis,
                     const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                     const gsDofMapper& mapper,
                     index_t r_p = 1)
    {
        return uPtr(new gsAsG1ShellSkeletonSmootherOp(mat, mp, dbasis, argBasis, mapper, r_p));
    }

    void step(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        m_nodalGs->step(rhs, x);
        m_skeleton.relax(m_matHolder.mat(), rhs, x);
    }

    void stepT(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        m_skeleton.relax(m_matHolder.mat(), rhs, x, internal::isExactlyZero(x));
        m_nodalGs->stepT(rhs, x);
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    internal::CompressedMatrixHolder<T> m_matHolder;
    typename gsNodalBlockGaussSeidelOp<T>::uPtr m_nodalGs;
    internal::SubspaceCholeskyBlock<T> m_skeleton;
};

// ====================================================================
// 3. 3-Component Line + Ring-1 Multiplicative Block Smoother ("line_ring1")
// ====================================================================
template <class T>
class gsAsG1ShellBlockSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::unique_ptr<gsAsG1ShellBlockSmootherOp> uPtr;

    gsAsG1ShellBlockSmootherOp(const gsSparseMatrix<T>& mat,
                               const gsMultiPatch<T>& mp,
                               const gsMultiBasis<T>& dbasis,
                               const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                               const gsDofMapper& mapper,
                               index_t r_p = 1)
        : m_matHolder(mat)
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        std::vector<index_t> globToLoc(A.rows(), -1);
        const index_t nFree = A.rows();

        // 1. Interior u-lines and v-lines (node-interleaved across c = 0, 1, 2)
        for (size_t p = 0; p < mp.nPatches(); ++p)
        {
            const gsTensorBSplineBasis<2, T>& tb =
                dynamic_cast<const gsTensorBSplineBasis<2, T>&>(dbasis[p]);
            const index_t mu = tb.component(0).size() - 4;
            const index_t mv = tb.component(1).size() - 4;
            if (mu <= 0 || mv <= 0 || mu * mv != argBasis[p].sizes[0])
                continue;

            // u-lines (fixed j)
            for (index_t j = 0; j < mv; ++j)
            {
                std::vector<index_t> line;
                line.reserve(3 * mu);
                for (index_t i = 0; i < mu; ++i)
                    for (index_t c = 0; c < 3; ++c)
                        if (mapper.is_free(i + j * mu, static_cast<index_t>(p), c))
                        {
                            const index_t g = mapper.index(i + j * mu, static_cast<index_t>(p), c);
                            if (g >= 0 && g < nFree) line.push_back(g);
                        }
                internal::SubspaceCholeskyBlock<T> blk;
                if (blk.init(A, line, globToLoc, 36))
                    m_blocks.push_back(std::move(blk));
            }

            // v-lines (fixed i)
            for (index_t i = 0; i < mu; ++i)
            {
                std::vector<index_t> line;
                line.reserve(3 * mv);
                for (index_t j = 0; j < mv; ++j)
                    for (index_t c = 0; c < 3; ++c)
                        if (mapper.is_free(i + j * mu, static_cast<index_t>(p), c))
                        {
                            const index_t g = mapper.index(i + j * mu, static_cast<index_t>(p), c);
                            if (g >= 0 && g < nFree) line.push_back(g);
                        }
                internal::SubspaceCholeskyBlock<T> blk;
                if (blk.init(A, line, globToLoc, 36))
                    m_blocks.push_back(std::move(blk));
            }
        }

        // 2. Coupled 3-component Ring-1 / Strip skeleton block
        const std::vector<index_t> skelDofs =
            shell_internal::collectShellCoupledStripDofs(mp, dbasis, argBasis, mapper, r_p, true, 3);
        internal::SubspaceCholeskyBlock<T> skelBlk;
        if (skelBlk.init(A, skelDofs, globToLoc, 64))
            m_blocks.push_back(std::move(skelBlk));
    }

    static uPtr make(const gsSparseMatrix<T>& mat,
                     const gsMultiPatch<T>& mp,
                     const gsMultiBasis<T>& dbasis,
                     const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                     const gsDofMapper& mapper,
                     index_t r_p = 1)
    {
        return uPtr(new gsAsG1ShellBlockSmootherOp(mat, mp, dbasis, argBasis, mapper, r_p));
    }

    void step(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        bool xZero = internal::isExactlyZero(x);
        for (size_t i = 0; i < m_blocks.size(); ++i)
        {
            m_blocks[i].relax(A, rhs, x, xZero);
            xZero = false;
        }
    }

    void stepT(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        bool xZero = internal::isExactlyZero(x);
        for (size_t i = m_blocks.size(); i-- > 0;)
        {
            m_blocks[i].relax(A, rhs, x, xZero);
            xZero = false;
        }
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    internal::CompressedMatrixHolder<T> m_matHolder;
    std::vector<internal::SubspaceCholeskyBlock<T>> m_blocks;
};

// ====================================================================
// 4. O(p N_h) h- and p-Robust Local Tangent-Normal Odd-Deriv S0 SCMS
//    + r_p = p+1 Skeleton Smoother ("scms" / "scms_hybrid")
// ====================================================================
template <class T>
class gsAsG1ShellScmsSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::unique_ptr<gsAsG1ShellScmsSmootherOp> uPtr;

    gsAsG1ShellScmsSmootherOp(const gsSparseMatrix<T>& mat,
                              const gsMultiPatch<T>& mp,
                              const gsMultiBasis<T>& dbasis,
                              const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                              const gsDofMapper& mapper,
                              T E, T nu, T thickness,
                              index_t r_p = -1,
                              bool useNodalGS = true)
        : m_matHolder(mat), m_useNodalGS(useNodalGS)
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        if (m_useNodalGS)
            m_nodalGs = gsNodalBlockGaussSeidelOp<T>::make(A, argBasis, mapper, 3);

        // Default overlapping strip width r_p = p + 1 matching O(ph) Hermite support & S^0 \ S_0 complement
        index_t maxDeg = 3;
        for (size_t p = 0; p < mp.nPatches(); ++p)
            maxDeg = std::max<index_t>(maxDeg, std::max(dbasis[p].degree(0), dbasis[p].degree(1)));
        const index_t effRp = (r_p < 0) ? (maxDeg + 1) : r_p;

        std::vector<index_t> globToLoc(A.rows(), -1);
        const std::vector<index_t> skelDofs =
            shell_internal::collectShellCoupledStripDofs(mp, dbasis, argBasis, mapper, effRp, true, 3);
        m_skeleton.init(A, skelDofs, globToLoc, 64);

        const T memFac  = E * thickness / (T(1) - nu * nu);
        const T bendFac = E * thickness * thickness * thickness / (T(12) * (T(1) - nu * nu));

        // Cache 1D S_0 bases, banded Cholesky factors, and membrane/bending spectral bounds across patches
        std::vector<std::pair<internal::UnivariateBasisKey<T>, std::shared_ptr<Univariate1D>>> cache1D;
        auto get1D = [&](const gsBSplineBasis<T>& b1d) -> std::shared_ptr<Univariate1D> {
            const auto key = internal::UnivariateBasisKey<T>::fromBasis(b1d);
            for (const auto& kv : cache1D)
                if (kv.first == key)
                    return kv.second;
            auto u = std::make_shared<Univariate1D>();
            build1DMembraneBending(b1d, *u);
            cache1D.emplace_back(key, u);
            return u;
        };

        // Build per-patch O(p m_1 m_2) locally rotated odd-derivative S_0 SCMS blocks
        m_patches.reserve(mp.nPatches());
        std::vector<std::vector<index_t>> patchDofSets;
        patchDofSets.reserve(mp.nPatches());
        PatchWorkspace calibWs;

        for (size_t p = 0; p < mp.nPatches(); ++p)
        {
            const gsTensorBSplineBasis<2, T>& tb =
                dynamic_cast<const gsTensorBSplineBasis<2, T>&>(dbasis[p]);
            const index_t mu = tb.component(0).size() - 4;
            const index_t mv = tb.component(1).size() - 4;
            if (mu <= 0 || mv <= 0 || mu * mv != argBasis[p].sizes[0])
                continue;

            PatchShellSCMS ps;
            ps.mu = mu;
            ps.mv = mv;
            ps.nInt = mu * mv;
            ps.dofs.resize(3 * ps.nInt, -1);
            bool anyFree = false;
            for (index_t k = 0; k < ps.nInt; ++k)
            {
                for (index_t c = 0; c < 3; ++c)
                {
                    if (mapper.is_free(k, static_cast<index_t>(p), c))
                    {
                        ps.dofs[c * ps.nInt + k] = mapper.index(k, static_cast<index_t>(p), c);
                        anyFree = true;
                    }
                }
            }
            if (!anyFree) continue;

            const auto gInfo = shell_internal::sampleShellPatchGeometry(mp.patch(p), 4);
            shell_internal::computeLocalGrevilleFrames(mp.patch(p), tb, gInfo.R, ps.Rloc);

            ps.u1 = get1D(tb.component(0));
            ps.u2 = get1D(tb.component(1));

            const T cMem1  = memFac  * gInfo.detMean * gInfo.invA11Mean;
            const T cMem2  = memFac  * gInfo.detMean * gInfo.invA22Mean;
            const T cBend1 = bendFac * gInfo.detMean * gInfo.invA11SqMean;
            const T cBend2 = bendFac * gInfo.detMean * gInfo.invA22SqMean;
            const T cCurv  = memFac  * gInfo.detMean * gInfo.curvFrobSqMean;

            ps.invMemSig  = T(1) / std::max(cMem1 * ps.u1->sigMem + cMem2 * ps.u2->sigMem, T(1e-30));
            ps.invBendSig = T(1) / std::max(cBend1 * ps.u1->sigBend + cBend2 * ps.u2->sigBend + cCurv, T(1e-30));

            // Calibrate global patch damping factor scale so lambda_max(M_p^{-1} A_pp) <= 0.95
            gsSparseMatrix<T> A_pp = internal::extractSymmetricSubmatrix(A, ps.dofs, globToLoc, 48);
            ps.scale = calibratePatchScale(ps, A_pp, calibWs);

            m_totalInteriorDofs += 3 * ps.nInt;
            patchDofSets.push_back(ps.dofs);
            m_patches.push_back(std::move(ps));
        }

        m_patchesDecoupled = shell_internal::areShellPatchInteriorsDecoupled(A, patchDofSets);
        size_t nWs = 1;
#ifdef _OPENMP
        if (m_patchesDecoupled && m_patches.size() > 1)
            nWs = std::min<size_t>(static_cast<size_t>(omp_get_max_threads()), m_patches.size());
#endif
        m_workspaces.resize(nWs);
    }

    static uPtr make(const gsSparseMatrix<T>& mat,
                     const gsMultiPatch<T>& mp,
                     const gsMultiBasis<T>& dbasis,
                     const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                     const gsDofMapper& mapper,
                     T E, T nu, T thickness,
                     index_t r_p = -1,
                     bool useNodalGS = true)
    {
        return uPtr(new gsAsG1ShellScmsSmootherOp(
            mat, mp, dbasis, argBasis, mapper, E, nu, thickness, r_p, useNodalGS));
    }

    void step(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        if (m_useNodalGS)
            m_nodalGs->step(rhs, x);

        const bool xZero0 = internal::isExactlyZero(x);
        internal::forEachPatch(
            m_patches.size(), m_patchesDecoupled, m_totalInteriorDofs, m_workspaces.size(), /*reverse=*/false,
            [&](size_t p, bool isFirstInSerial, size_t tid) {
                relaxPatch(m_patches[p], rhs, x, xZero0 && isFirstInSerial, m_workspaces[tid]);
            });

        m_skeleton.relax(m_matHolder.mat(), rhs, x);
    }

    void stepT(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        m_skeleton.relax(m_matHolder.mat(), rhs, x, internal::isExactlyZero(x));

        const bool xZero0 = internal::isExactlyZero(x);
        internal::forEachPatch(
            m_patches.size(), m_patchesDecoupled, m_totalInteriorDofs, m_workspaces.size(), /*reverse=*/true,
            [&](size_t p, bool isFirstInSerial, size_t tid) {
                relaxPatch(m_patches[p], rhs, x, xZero0 && isFirstInSerial, m_workspaces[tid]);
            });

        if (m_useNodalGS)
            m_nodalGs->stepT(rhs, x);
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    struct Univariate1D
    {
        internal::UnivariateS0<T> s0;
        T sigMem = T(1);
        T sigBend = T(1);
    };

    struct PatchShellSCMS
    {
        index_t mu = 0, mv = 0, nInt = 0;
        std::vector<index_t> dofs; // 3 * nInt (comp * nInt + k)
        std::vector<T> Rloc;       // 9 * nInt local orthonormal frames [e1, e2, n] at Greville nodes
        std::shared_ptr<Univariate1D> u1, u2;
        T invMemSig = T(1);
        T invBendSig = T(1);
        T scale = T(1);
    };

    struct PatchWorkspace
    {
        gsVector<T> rLoc, yLoc;
        gsMatrix<T> C0, C1, C2;
        gsMatrix<T> E0, E1, E2;
        gsMatrix<T> T0, W00, U0;
    };

    static void build1DMembraneBending(const gsBSplineBasis<T>& b1d, Univariate1D& out)
    {
        gsSparseMatrix<T> M0, K0, B0;
        T hMin = T(1);
        shell_internal::assembleUnivariateInteriorShellOperators(b1d, M0, K0, B0, hMin);
        internal::buildUnivariateS0(b1d, M0, hMin, out.s0);

        if (out.s0.n0 <= 0)
        {
            out.sigMem = T(1);
            out.sigBend = T(1);
            return;
        }
        if (out.s0.P0.isIdentity())
        {
            out.sigMem  = shell_internal::estimate1DMaxEig(out.s0.cholM00, K0);
            out.sigBend = shell_internal::estimate1DMaxEig(out.s0.cholM00, B0);
        }
        else
        {
            const gsSparseMatrix<T> P0sp = out.s0.P0.toSparseMatrix();
            const gsSparseMatrix<T> K00 = P0sp.transpose() * K0 * P0sp;
            const gsSparseMatrix<T> B00 = P0sp.transpose() * B0 * P0sp;
            out.sigMem  = shell_internal::estimate1DMaxEig(out.s0.cholM00, K00);
            out.sigBend = shell_internal::estimate1DMaxEig(out.s0.cholM00, B00);
        }
    }

    /// Apply unscaled locally-rotated S_0 x S_0 patch-interior SCMS: y = M_p^{-1} r (zero heap allocations).
    static void applyPatchPrecond(const PatchShellSCMS& ps,
                                  const gsVector<T>& rLoc,
                                  gsVector<T>& yLoc,
                                  PatchWorkspace& ws)
    {
        const index_t mu = ps.mu, mv = ps.mv, n = ps.nInt;
        yLoc.resize(3 * n);
        ws.C0.resize(mu, mv);
        ws.C1.resize(mu, mv);
        ws.C2.resize(mu, mv);
        ws.E0.resize(mu, mv);
        ws.E1.resize(mu, mv);
        ws.E2.resize(mu, mv);

        const T* r0Ptr = rLoc.data();
        const T* r1Ptr = r0Ptr + n;
        const T* r2Ptr = r1Ptr + n;
        const T* Rptr = ps.Rloc.data();
        T* c0Ptr = ws.C0.data();
        T* c1Ptr = ws.C1.data();
        T* c2Ptr = ws.C2.data();

        // Rotate residual into local Greville tangent-normal frame: r_rot = R_k^T * r_k
        for (index_t k = 0; k < n; ++k)
        {
            const T rx = r0Ptr[k], ry = r1Ptr[k], rz = r2Ptr[k];
            const T* Rk = Rptr + 9 * k;
            c0Ptr[k] = Rk[0] * rx + Rk[1] * ry + Rk[2] * rz;
            c1Ptr[k] = Rk[3] * rx + Rk[4] * ry + Rk[5] * rz;
            c2Ptr[k] = Rk[6] * rx + Rk[7] * ry + Rk[8] * rz;
        }

        // Apply O(p * mu * mv) pure Kronecker mass inverse on S_0 x S_0 with membrane/bending scaling
        internal::applyUnscaledS00Mass(ps.u1->s0, ps.u2->s0, ws.C0, ws.E0, ws.T0, ws.W00, ws.U0);
        internal::applyUnscaledS00Mass(ps.u1->s0, ps.u2->s0, ws.C1, ws.E1, ws.T0, ws.W00, ws.U0);
        internal::applyUnscaledS00Mass(ps.u1->s0, ps.u2->s0, ws.C2, ws.E2, ws.T0, ws.W00, ws.U0);

        const T sMem = ps.invMemSig;
        const T sBend = ps.invBendSig;
        const T* e0Ptr = ws.E0.data();
        const T* e1Ptr = ws.E1.data();
        const T* e2Ptr = ws.E2.data();
        T* y0Ptr = yLoc.data();
        T* y1Ptr = y0Ptr + n;
        T* y2Ptr = y1Ptr + n;

        // Rotate back to Cartesian coordinates: y_k = R_k * y_rot
        for (index_t k = 0; k < n; ++k)
        {
            const T y0 = sMem * e0Ptr[k];
            const T y1 = sMem * e1Ptr[k];
            const T y2 = sBend * e2Ptr[k];
            const T* Rk = Rptr + 9 * k;
            y0Ptr[k] = Rk[0] * y0 + Rk[3] * y1 + Rk[6] * y2;
            y1Ptr[k] = Rk[1] * y0 + Rk[4] * y1 + Rk[7] * y2;
            y2Ptr[k] = Rk[2] * y0 + Rk[5] * y1 + Rk[8] * y2;
        }
    }

    static T calibratePatchScale(const PatchShellSCMS& ps,
                                 const gsSparseMatrix<T>& A_pp,
                                 PatchWorkspace& ws)
    {
        const index_t m = A_pp.rows();
        if (m == 0) return T(1);
        gsVector<T> v(m), Av(m), w(m);
        for (index_t i = 0; i < m; ++i)
            v(i) = std::sin(T(i + 1) * T(1.13)) + T(0.3) * std::cos(T(i + 1) * T(0.47));
        v.normalize();
        T lamMax = T(1), prev = T(0);
        for (int it = 0; it < 20; ++it)
        {
            Av.noalias() = A_pp * v;
            const T vAv = v.dot(Av);
            if (vAv <= T(1e-30)) break;
            applyPatchPrecond(ps, Av, w, ws);
            const T wAv = w.dot(Av);
            const T lam = (wAv > T(0)) ? (wAv / vAv) : T(0);
            if (lam > T(0)) lamMax = lam;
            const T wn = w.norm();
            if (wn <= T(1e-30)) break;
            v = w / wn;
            if (it >= 5 && prev > T(0) && std::abs(lamMax - prev) <= T(1e-3) * lamMax)
                break;
            prev = lamMax;
        }
        return (lamMax > T(1e-12)) ? (T(0.95) / lamMax) : T(1);
    }

    void relaxPatch(const PatchShellSCMS& ps,
                    const gsMatrix<T>& rhs,
                    gsMatrix<T>& x,
                    bool xZero,
                    PatchWorkspace& ws) const
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;
        const StorageIndex* outer = xZero ? nullptr : A.outerIndexPtr();
        const StorageIndex* inner = xZero ? nullptr : A.innerIndexPtr();
        const T* vals = xZero ? nullptr : A.valuePtr();

        const index_t m = static_cast<index_t>(ps.dofs.size());
        const index_t* dofsPtr = ps.dofs.data();
        const index_t nRows = rhs.rows();
        ws.rLoc.resize(m);
        ws.yLoc.resize(m);
        T* rLocPtr = ws.rLoc.data();

        for (index_t col = 0; col < rhs.cols(); ++col)
        {
            const T* rPtr = rhs.data() + col * nRows;
            T* xPtr = x.data() + col * nRows;
            if (xZero)
            {
                for (index_t k = 0; k < m; ++k)
                {
                    const index_t row = dofsPtr[k];
                    rLocPtr[k] = (row >= 0) ? rPtr[row] : T(0);
                }
            }
            else
            {
                for (index_t k = 0; k < m; ++k)
                {
                    const index_t row = dofsPtr[k];
                    if (row < 0) { rLocPtr[k] = T(0); continue; }
                    T acc = rPtr[row];
                    for (StorageIndex nz = outer[row], end = outer[row + 1]; nz < end; ++nz)
                        acc -= vals[nz] * xPtr[inner[nz]];
                    rLocPtr[k] = acc;
                }
            }

            applyPatchPrecond(ps, ws.rLoc, ws.yLoc, ws);

            const T sc = ps.scale;
            const T* yLocPtr = ws.yLoc.data();
            for (index_t k = 0; k < m; ++k)
                if (dofsPtr[k] >= 0)
                    xPtr[dofsPtr[k]] += sc * yLocPtr[k];
        }
    }

    internal::CompressedMatrixHolder<T> m_matHolder;
    bool m_useNodalGS;
    bool m_patchesDecoupled = true;
    index_t m_totalInteriorDofs = 0;
    typename gsNodalBlockGaussSeidelOp<T>::uPtr m_nodalGs;
    internal::SubspaceCholeskyBlock<T> m_skeleton;
    std::vector<PatchShellSCMS> m_patches;
    mutable std::vector<PatchWorkspace> m_workspaces;
};

// ====================================================================
// 5. Single-Level Multi-Patch Overlapping Patch-Interior + Skeleton
//    Domain Decomposition Preconditioner ("schwarz", SPD for PCG)
// ====================================================================
template <class T>
class gsAsG1ShellPatchSchwarzPrecOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::unique_ptr<gsAsG1ShellPatchSchwarzPrecOp> uPtr;

    gsAsG1ShellPatchSchwarzPrecOp(const gsSparseMatrix<T>& mat,
                                  const gsMultiPatch<T>& mp,
                                  const gsMultiBasis<T>& dbasis,
                                  const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                                  const gsDofMapper& mapper,
                                  index_t r_p = -1)
        : m_matHolder(mat)
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        const index_t nFree = A.rows();
        std::vector<index_t> globToLoc(nFree, -1);

        // 1. Decoupled patch-interior 3-component exact sparse Cholesky blocks (parallelizable!)
        std::vector<std::vector<index_t>> patchDofSets;
        patchDofSets.reserve(mp.nPatches());
        for (size_t p = 0; p < mp.nPatches(); ++p)
        {
            const index_t nInt = argBasis[p].sizes[0];
            if (nInt <= 0) continue;
            std::vector<index_t> pDofs;
            pDofs.reserve(3 * nInt);
            for (index_t k = 0; k < nInt; ++k)
                for (index_t c = 0; c < 3; ++c)
                    if (mapper.is_free(k, static_cast<index_t>(p), c))
                    {
                        const index_t g = mapper.index(k, static_cast<index_t>(p), c);
                        if (g >= 0 && g < nFree) pDofs.push_back(g);
                    }
            internal::SubspaceCholeskyBlock<T> blk;
            if (blk.init(A, pDofs, globToLoc, 48))
            {
                m_totalInteriorDofs += blk.size();
                patchDofSets.push_back(blk.dofs());
                m_patchInteriors.push_back(std::move(blk));
            }
        }
        m_patchesDecoupled = shell_internal::areShellPatchInteriorsDecoupled(A, patchDofSets);

        // 2. Overlapping 3-component skeleton block (r_p = p + 1 by default)
        index_t maxDeg = 3;
        for (size_t p = 0; p < mp.nPatches(); ++p)
            maxDeg = std::max<index_t>(maxDeg, std::max(dbasis[p].degree(0), dbasis[p].degree(1)));
        const index_t effRp = (r_p < 0) ? (maxDeg + 1) : r_p;

        const std::vector<index_t> skelDofs =
            shell_internal::collectShellCoupledStripDofs(mp, dbasis, argBasis, mapper, effRp, true, 3);
        m_skeleton.init(A, skelDofs, globToLoc, 64);
    }

    static uPtr make(const gsSparseMatrix<T>& mat,
                     const gsMultiPatch<T>& mp,
                     const gsMultiBasis<T>& dbasis,
                     const std::vector<gsArgyrisEmbedding<T>>& argBasis,
                     const gsDofMapper& mapper,
                     index_t r_p = -1)
    {
        return uPtr(new gsAsG1ShellPatchSchwarzPrecOp(mat, mp, dbasis, argBasis, mapper, r_p));
    }

    // Symmetric multiplicative preconditioner: interiors -> skeleton -> interiors (exact SPD!)
    void apply(const gsMatrix<T>& input, gsMatrix<T>& x) const override
    {
        x.setZero(input.rows(), input.cols());
        step(input, x);
        stepT(input, x);
    }

    void step(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        const bool xZero0 = internal::isExactlyZero(x);
        internal::forEachPatch(
            m_patchInteriors.size(), m_patchesDecoupled, m_totalInteriorDofs, m_patchInteriors.size(), /*reverse=*/false,
            [&](size_t p, bool isFirstInSerial, size_t) {
                m_patchInteriors[p].relax(A, rhs, x, xZero0 && isFirstInSerial);
            });
        m_skeleton.relax(A, rhs, x);
    }

    void stepT(const gsMatrix<T>& rhs, gsMatrix<T>& x) const override
    {
        const gsSparseMatrix<T>& A = m_matHolder.mat();
        m_skeleton.relax(A, rhs, x, internal::isExactlyZero(x));
        const bool xZero0 = internal::isExactlyZero(x);
        internal::forEachPatch(
            m_patchInteriors.size(), m_patchesDecoupled, m_totalInteriorDofs, m_patchInteriors.size(), /*reverse=*/true,
            [&](size_t p, bool isFirstInSerial, size_t) {
                m_patchInteriors[p].relax(A, rhs, x, xZero0 && isFirstInSerial);
            });
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    internal::CompressedMatrixHolder<T> m_matHolder;
    bool m_patchesDecoupled = true;
    index_t m_totalInteriorDofs = 0;
    std::vector<internal::SubspaceCholeskyBlock<T>> m_patchInteriors;
    internal::SubspaceCholeskyBlock<T> m_skeleton;
};

} // namespace gismo
