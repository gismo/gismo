/** @file gsAsG1ExperimentalSmoothers.hpp

    @brief Experimental and research-verification smoothers for AS-G1 biharmonic multigrid.

    Separated from <gsModeling/gsAsG1Smoother.hpp> so experimental comparison smoothers do not
    clutter the production Point Gauss-Seidel and SCMS implementation. Reuses all shared
    sparse/banded/patch primitives from <gsModeling/gsAsG1Smoother.hpp>.

    Provides:
      1. gsAsG1SkeletonSmootherOp   : Point Gauss-Seidel + Coupled Ring-1 skeleton Cholesky.
      2. gsAsG1BlockSmootherOp      : Multiplicative block Gauss-Seidel (alternating interior
                                      line strips + Coupled Ring-1 skeleton).
      3. gsAsG1FastDiagSmootherOp   : Patch-interior Fast Diagonalization + Ring-1 skeleton
                                      (with optional Point Gauss-Seidel hybrid sweep).
      4. gsAsG1ScmsL2OrthSmootherOp : Exact Theorem 5 L2(Omega_hat)-orthogonal non-overlapping
                                      SCMS + dense-patch-block A_skel^perp Cholesky solver.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): F. Hasanova, S. Takacs
*/

#pragma once

#include <gsModeling/gsAsG1Smoother.hpp>

namespace gismo
{

namespace internal
{

/// Assemble 1D clamped interior mass M0 and optionally 2nd-derivative biharmonic B0
/// and/or full n x n mass Mfull, using symmetric upper-triangle quadrature.
template <class T>
void assemble1DExtendedOperators(const gsBSplineBasis<T> &b1d,
                                 gsSparseMatrix<T> &M0,
                                 T &hMin,
                                 gsSparseMatrix<T> *B0 = nullptr,
                                 gsSparseMatrix<T> *Mfull = nullptr)
{
    const index_t n = b1d.size();
    const index_t m = std::max<index_t>(0, n - 4);
    const short_t deg = b1d.degree();
    std::vector<T> uknots;
    hMin = computeMinKnotSpan(b1d, uknots);

    gsSparseEntries<T> seM0, seB0, seMfull;
    seM0.reserve(m * (2 * deg + 1));
    if (B0)    seB0.reserve(m * (2 * deg + 1));
    if (Mfull) seMfull.reserve(n * (2 * deg + 1));

    gsGaussRule<T> quRule(deg + 1);
    gsMatrix<T> quNodes, ev0;
    std::vector<gsMatrix<T>> evDers;
    gsVector<T> quWeights;
    gsMatrix<index_t> actives;

    for (size_t k = 0; k + 1 < uknots.size(); ++k)
    {
        quRule.mapTo(uknots[k], uknots[k + 1], quNodes, quWeights);
        if (B0)
            b1d.evalAllDers_into(quNodes, 2, evDers);
        else
            b1d.eval_into(quNodes, ev0);
        const gsMatrix<T> &valMat = B0 ? evDers[0] : ev0;
        b1d.active_into(quNodes.col(0), actives);

        const index_t nAct = actives.rows();
        const index_t nQ = quWeights.rows();
        for (index_t r = 0; r < nAct; ++r)
        {
            const index_t ar = actives(r, 0), ir = ar - 2;
            const bool rInt = (ir >= 0 && ir < m);
            if (!rInt && !Mfull)
                continue;
            for (index_t c = r; c < nAct; ++c)
            {
                const index_t ac = actives(c, 0), ic = ac - 2;
                const bool cInt = (ic >= 0 && ic < m);
                if ((!rInt || !cInt) && !Mfull)
                    continue;

                T mVal = T(0), bVal = T(0);
                for (index_t q = 0; q < nQ; ++q)
                {
                    const T w = quWeights(q, 0);
                    mVal += w * valMat(r, q) * valMat(c, q);
                    if (B0 && rInt && cInt)
                        bVal += w * evDers[2](r, q) * evDers[2](c, q);
                }
                if (rInt && cInt)
                {
                    seM0.add(ir, ic, mVal);
                    if (c != r) seM0.add(ic, ir, mVal);
                    if (B0)
                    {
                        seB0.add(ir, ic, bVal);
                        if (c != r) seB0.add(ic, ir, bVal);
                    }
                }
                if (Mfull)
                {
                    seMfull.add(ar, ac, mVal);
                    if (c != r) seMfull.add(ac, ar, mVal);
                }
            }
        }
    }

    M0.resize(m, m);
    M0.setFrom(seM0);
    if (B0)
    {
        B0->resize(m, m);
        B0->setFrom(seB0);
    }
    if (Mfull)
    {
        Mfull->resize(n, n);
        Mfull->setFrom(seMfull);
    }
}

} // namespace internal

// ============================================================================
// Experimental Block Collectors
// ============================================================================

/// Fixed 2-layer interior strip (r_p = 4, Coupled Ring-1 skeleton) used by experimental smoothers.
template <class T>
std::vector<index_t> collectCoupledRing1Dofs(
    const gsMultiPatch<T> &mp,
    const gsMultiBasis<T> &dbasis,
    const std::vector<gsArgyrisEmbedding<T>> &argBasis,
    const gsDofMapper &mapper,
    bool includeOuterBoundaryRing = true)
{
    return collectCoupledStripDofs(mp, dbasis, argBasis, mapper, 4, includeOuterBoundaryRing);
}

/**
 * @brief Build overlapping/paired 1D patch-interior strip blocks (u-lines and v-lines)
 *        followed by the Coupled Ring-1 skeleton block for alternating line-block smoothing.
 */
template <class T>
std::vector<std::vector<index_t>> collectInteriorLineAndRing1Blocks(
    const gsMultiPatch<T> &mp,
    const gsMultiBasis<T> &dbasis,
    const std::vector<gsArgyrisEmbedding<T>> &argBasis,
    const gsDofMapper &mapper,
    index_t stripWidth = 2,
    index_t stripStep = 2,
    bool includeOuterBoundaryRing = true)
{
    std::vector<std::vector<index_t>> uBlocks, vBlocks;

    for (size_t p = 0; p < mp.nPatches(); ++p)
    {
        const gsTensorBSplineBasis<2, T> &tb =
            dynamic_cast<const gsTensorBSplineBasis<2, T> &>(dbasis[p]);
        const internal::PatchInteriorGrid grid =
            internal::extractPatchInteriorGrid(tb, argBasis[p], mapper, p);
        if (!grid.hasFree)
            continue;

        const index_t m1 = grid.m1, m2 = grid.m2;
        const index_t w2 = std::min(stripWidth, m2);
        for (index_t j = 0, lastJ0 = -1; j < m2; j += stripStep)
        {
            const index_t j0 = std::min(j, m2 - w2);
            if (j0 == lastJ0) continue;
            lastJ0 = j0;
            std::vector<index_t> blk;
            blk.reserve(m1 * w2);
            for (index_t jj = j0; jj < j0 + w2; ++jj)
                for (index_t ii = 0; ii < m1; ++ii)
                    if (grid.dofs[ii + m1 * jj] >= 0)
                        blk.push_back(grid.dofs[ii + m1 * jj]);
            if (!blk.empty())
                uBlocks.push_back(std::move(blk));
        }

        const index_t w1 = std::min(stripWidth, m1);
        for (index_t i = 0, lastI0 = -1; i < m1; i += stripStep)
        {
            const index_t i0 = std::min(i, m1 - w1);
            if (i0 == lastI0) continue;
            lastI0 = i0;
            std::vector<index_t> blk;
            blk.reserve(w1 * m2);
            for (index_t ii = i0; ii < i0 + w1; ++ii)
                for (index_t jj = 0; jj < m2; ++jj)
                    if (grid.dofs[ii + m1 * jj] >= 0)
                        blk.push_back(grid.dofs[ii + m1 * jj]);
            if (!blk.empty())
                vBlocks.push_back(std::move(blk));
        }
    }

    std::vector<std::vector<index_t>> blocks;
    blocks.reserve(uBlocks.size() + vBlocks.size() + 1);
    for (auto &b : uBlocks) blocks.push_back(std::move(b));
    for (auto &b : vBlocks) blocks.push_back(std::move(b));

    std::vector<index_t> ring1 = collectCoupledRing1Dofs(
        mp, dbasis, argBasis, mapper, includeOuterBoundaryRing);
    if (!ring1.empty())
        blocks.push_back(std::move(ring1));
    return blocks;
}

// ============================================================================
// Experimental Smoother Operators
// ============================================================================

/**
 * @brief Multiplicative Point Gauss-Seidel + Coupled Skeleton Ring-1 Subspace Smoother.
 */
template <class T>
class gsAsG1SkeletonSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::shared_ptr<gsAsG1SkeletonSmootherOp> Ptr;
    typedef memory::unique_ptr<gsAsG1SkeletonSmootherOp> uPtr;
    typedef gsPreconditionerOp<T> Base;

    gsAsG1SkeletonSmootherOp(const gsSparseMatrix<T> &mat,
                             const std::vector<index_t> &skeletonDofs)
        : m_matHolder(mat)
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        m_pgs.init(A);
        std::vector<index_t> globToLoc(A.rows(), -1);
        m_skeleton.init(A, skeletonDofs, globToLoc, 24);
    }

    template <typename... Args>
    static uPtr make(Args &&...args)
    {
        return uPtr(new gsAsG1SkeletonSmootherOp(std::forward<Args>(args)...));
    }

    void relaxSkeleton(const gsMatrix<T> &rhs, gsMatrix<T> &x) const
    {
        m_skeleton.relax(m_matHolder.mat(), rhs, x);
    }

    void step(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        m_pgs.stepForward(A, rhs, x, internal::isExactlyZero(x));
        m_skeleton.relax(A, rhs, x);
    }

    void stepT(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const bool xZero0 = internal::isExactlyZero(x);
        m_skeleton.relax(A, rhs, x, xZero0);
        m_pgs.stepBackward(A, rhs, x, xZero0 && m_skeleton.empty());
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    internal::CompressedMatrixHolder<T> m_matHolder;
    internal::PointGaussSeidelSmoother<T> m_pgs;
    internal::SubspaceCholeskyBlock<T> m_skeleton;
};

/**
 * @brief Multiplicative Block Gauss-Seidel Smoother with Exact Block Cholesky Solves.
 */
template <class T>
class gsAsG1BlockSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::shared_ptr<gsAsG1BlockSmootherOp> Ptr;
    typedef memory::unique_ptr<gsAsG1BlockSmootherOp> uPtr;
    typedef gsPreconditionerOp<T> Base;

    gsAsG1BlockSmootherOp(const gsSparseMatrix<T> &mat,
                          const std::vector<std::vector<index_t>> &blocks)
        : m_matHolder(mat)
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        std::vector<index_t> globToLoc(A.rows(), -1);
        m_blocks.reserve(blocks.size());
        for (const auto &rawDofs : blocks)
        {
            internal::SubspaceCholeskyBlock<T> blk;
            if (blk.init(A, rawDofs, globToLoc, 16))
                m_blocks.push_back(std::move(blk));
        }
    }

    template <typename... Args>
    static uPtr make(Args &&...args)
    {
        return uPtr(new gsAsG1BlockSmootherOp(std::forward<Args>(args)...));
    }

    void relaxBlock(size_t b, const gsMatrix<T> &rhs, gsMatrix<T> &x) const
    {
        m_blocks[b].relax(m_matHolder.mat(), rhs, x);
    }

    void step(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const bool xZero0 = internal::isExactlyZero(x);
        for (size_t b = 0; b < m_blocks.size(); ++b)
            m_blocks[b].relax(A, rhs, x, xZero0 && b == 0);
    }

    void stepT(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const bool xZero0 = internal::isExactlyZero(x);
        for (size_t b = m_blocks.size(); b-- > 0;)
            m_blocks[b].relax(A, rhs, x, xZero0 && b + 1 == m_blocks.size());
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    internal::CompressedMatrixHolder<T> m_matHolder;
    std::vector<internal::SubspaceCholeskyBlock<T>> m_blocks;
};

/**
 * @brief Patch-Interior Fast Diagonalization (FD) + Coupled Ring-1 Skeleton Smoother.
 */
template <class T>
class gsAsG1FastDiagSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::shared_ptr<gsAsG1FastDiagSmootherOp> Ptr;
    typedef memory::unique_ptr<gsAsG1FastDiagSmootherOp> uPtr;
    typedef gsPreconditionerOp<T> Base;

    gsAsG1FastDiagSmootherOp(const gsSparseMatrix<T> &mat,
                             const gsMultiPatch<T> &mp,
                             const gsMultiBasis<T> &dbasis,
                             const std::vector<gsArgyrisEmbedding<T>> &argBasis,
                             const gsDofMapper &mapper,
                             T beta = T(0),
                             bool usePointGS = true,
                             bool includeOuterBoundaryRing = true)
        : m_matHolder(mat), m_usePointGS(usePointGS)
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        if (m_usePointGS)
            m_pgs.init(A);

        std::vector<index_t> globToLoc(A.rows(), -1);
        const std::vector<index_t> skelDofs = collectCoupledRing1Dofs(
            mp, dbasis, argBasis, mapper, includeOuterBoundaryRing);
        m_skeleton.init(A, skelDofs, globToLoc, 24);

        std::vector<std::pair<internal::UnivariateBasisKey<T>, std::shared_ptr<UnivariateFD>>> fdCache;
        auto getUnivariateFD = [&](const gsBSplineBasis<T> &b1d) -> std::shared_ptr<UnivariateFD> {
            const auto key = internal::UnivariateBasisKey<T>::fromBasis(b1d);
            for (const auto &entry : fdCache)
                if (entry.first == key)
                    return entry.second;

            auto u = std::make_shared<UnivariateFD>();
            gsSparseMatrix<T> M_sp, B_sp;
            T hMin = T(1);
            internal::assemble1DExtendedOperators<T>(b1d, M_sp, hMin, &B_sp, nullptr);
            const gsMatrix<T> M_int = M_sp.toDense();
            const gsMatrix<T> B_int = B_sp.toDense();
            typename gsMatrix<T>::GenSelfAdjEigenSolver ges(B_int, M_int, gsEigen::ComputeEigenvectors);
            u->Q = ges.eigenvectors();
            u->lam = ges.eigenvalues().cwiseMax(T(0));
            fdCache.emplace_back(key, u);
            return u;
        };

        m_patches.reserve(mp.nPatches());
        m_totalInteriorDofs = 0;
        for (size_t p = 0; p < mp.nPatches(); ++p)
        {
            const gsTensorBSplineBasis<2, T> &tb =
                dynamic_cast<const gsTensorBSplineBasis<2, T> &>(dbasis[p]);
            PatchFD fd;
            fd.grid = internal::extractPatchInteriorGrid(tb, argBasis[p], mapper, p);
            if (!fd.grid.hasFree)
                continue;

            fd.u1 = getUnivariateFD(tb.component(0));
            fd.u2 = getUnivariateFD(tb.component(1));
            m_totalInteriorDofs += fd.grid.m1 * fd.grid.m2;

            const internal::PatchMetric<T> pm = internal::samplePatchMetric(mp.patch(p), 3);
            const T c0 = beta * pm.detMean;

            fd.invDiag.resize(fd.grid.m1, fd.grid.m2);
            for (index_t b = 0; b < fd.grid.m2; ++b)
            {
                const T s2 = std::sqrt(pm.c2 * fd.u2->lam(b));
                for (index_t a = 0; a < fd.grid.m1; ++a)
                {
                    const T s1 = std::sqrt(pm.c1 * fd.u1->lam(a));
                    const T denom = (s1 + s2) * (s1 + s2) + c0;
                    fd.invDiag(a, b) = (denom > T(0)) ? (T(1) / denom) : T(0);
                }
            }

            const gsSparseMatrix<T> A_pp =
                internal::extractSymmetricSubmatrix(A, fd.grid.dofs, globToLoc, 25);
            Workspace ws;
            const T scale = internal::calibratePatchOperatorScale(
                A_pp, fd.grid,
                [&](const gsMatrix<T> &R, gsMatrix<T> &E) { applyPatchFD(fd, R, E, ws); },
                T(0.90), /*maxIter=*/12);
            fd.invDiag *= scale;
            m_patches.push_back(std::move(fd));
        }

        std::vector<const internal::PatchInteriorGrid *> gridPtrs;
        gridPtrs.reserve(m_patches.size());
        for (const auto &fd : m_patches)
            gridPtrs.push_back(&fd.grid);
        m_patchesDecoupled = internal::arePatchInteriorsDecoupled(A, gridPtrs);

#ifdef _OPENMP
        m_workspaces.resize(static_cast<size_t>(std::max(1, omp_get_max_threads())));
#else
        m_workspaces.resize(1);
#endif
    }

    template <typename... Args>
    static uPtr make(Args &&...args)
    {
        return uPtr(new gsAsG1FastDiagSmootherOp(std::forward<Args>(args)...));
    }

    void step(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const bool xZero0 = internal::isExactlyZero(x);
        if (m_usePointGS)
            m_pgs.stepForward(A, rhs, x, xZero0);

        const bool xZeroPatch = !m_usePointGS && xZero0;
        internal::forEachPatch(
            m_patches.size(), m_patchesDecoupled, m_totalInteriorDofs, m_workspaces.size(), false,
            [&](size_t p, bool first, size_t tid) { relaxPatch(p, rhs, x, xZeroPatch && first, tid); });

        m_skeleton.relax(A, rhs, x);
    }

    void stepT(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const bool xZero0 = internal::isExactlyZero(x);
        m_skeleton.relax(A, rhs, x, xZero0);

        const bool xZeroPatch = xZero0 && m_skeleton.empty();
        internal::forEachPatch(
            m_patches.size(), m_patchesDecoupled, m_totalInteriorDofs, m_workspaces.size(), true,
            [&](size_t p, bool first, size_t tid) { relaxPatch(p, rhs, x, xZeroPatch && first, tid); });

        if (m_usePointGS)
            m_pgs.stepBackward(A, rhs, x, false);
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    struct UnivariateFD { gsMatrix<T> Q; gsVector<T> lam; };
    struct PatchFD
    {
        internal::PatchInteriorGrid grid;
        std::shared_ptr<UnivariateFD> u1, u2;
        gsMatrix<T> invDiag;
    };
    struct Workspace { gsMatrix<T> R_mat, T_mat, Z_mat, E_mat; };

    static void applyPatchFD(const PatchFD &fd, const gsMatrix<T> &R_mat, gsMatrix<T> &E_mat, Workspace &ws)
    {
        ws.T_mat.noalias() = fd.u1->Q.transpose() * R_mat;
        ws.Z_mat.noalias() = ws.T_mat * fd.u2->Q;
        ws.Z_mat.array() *= fd.invDiag.array();
        ws.T_mat.noalias() = fd.u1->Q * ws.Z_mat;
        E_mat.noalias() = ws.T_mat * fd.u2->Q.transpose();
    }

    void relaxPatch(size_t pIdx, const gsMatrix<T> &rhs, gsMatrix<T> &x, bool xIsZero, size_t tid) const
    {
        Workspace &ws = m_workspaces[tid];
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const PatchFD &fd = m_patches[pIdx];
        ws.R_mat.resize(fd.grid.m1, fd.grid.m2);
        ws.E_mat.resize(fd.grid.m1, fd.grid.m2);
        for (index_t col = 0; col < rhs.cols(); ++col)
        {
            internal::gatherPatchResidual(A, fd.grid, rhs, x, col, xIsZero, ws.R_mat);
            applyPatchFD(fd, ws.R_mat, ws.E_mat, ws);
            internal::scatterPatchCorrection(fd.grid, ws.E_mat, T(1), col, x);
        }
    }

    internal::CompressedMatrixHolder<T> m_matHolder;
    bool m_usePointGS;
    bool m_patchesDecoupled = true;
    index_t m_totalInteriorDofs = 0;
    internal::PointGaussSeidelSmoother<T> m_pgs;
    internal::SubspaceCholeskyBlock<T> m_skeleton;
    std::vector<PatchFD> m_patches;
    mutable std::vector<Workspace> m_workspaces;
};

/**
 * @brief Exact Theorem 5 L2(Omega_hat)-Orthogonal Non-Overlapping SCMS Smoother.
 *
 * Implements Eq. (60)-(61) verbatim:
 *   V_h^{AS-G1} = (bigoplus_i V_{h,00}^{(i)}) (+) V_h^{skel,perp}
 * with exact Galerkin skeleton matrix A_skel^perp = (I_skel^perp)^T A_h I_skel^perp and
 * zero-allocation implicit O(p N_h) applications of I_skel^perp and (I_skel^perp)^T.
 * Kept separate from gsAsG1ScmsSmootherOp because A_skel^perp has O(p^3 N_h^{3/2}) setup cost.
 */
template <class T>
class gsAsG1ScmsL2OrthSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::shared_ptr<gsAsG1ScmsL2OrthSmootherOp> Ptr;
    typedef memory::unique_ptr<gsAsG1ScmsL2OrthSmootherOp> uPtr;
    typedef gsPreconditionerOp<T> Base;

    gsAsG1ScmsL2OrthSmootherOp(const gsSparseMatrix<T> &mat,
                               const gsMultiPatch<T> &mp,
                               const gsMultiBasis<T> &dbasis,
                               const std::vector<gsArgyrisEmbedding<T>> &argBasis,
                               const gsDofMapper &mapper,
                               T beta = T(0),
                               bool additive = false,
                               bool calibrateByPowerMethod = true,
                               bool usePointGS = false,
                               T multSafetyFactor = T(1.50))
        : m_matHolder(mat), m_additive(additive), m_usePointGS(usePointGS)
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        if (m_usePointGS)
            m_pgs.init(A);

        std::vector<index_t> globToLoc(A.rows(), -1);

        // 1. Build cached 1D S_0 bases + P_perp + Mcross = P_0^T M_full[2:n-2, 0:n]
        std::vector<std::pair<internal::UnivariateBasisKey<T>, std::shared_ptr<UnivariateL2>>> uCache;
        auto getUnivariate = [&](const gsBSplineBasis<T> &b1d) -> std::shared_ptr<UnivariateL2> {
            const auto key = internal::UnivariateBasisKey<T>::fromBasis(b1d);
            for (const auto &entry : uCache)
                if (entry.first == key)
                    return entry.second;

            auto u = std::make_shared<UnivariateL2>();
            gsSparseMatrix<T> M0, Mfull;
            T hMin = T(1);
            internal::assemble1DExtendedOperators<T>(b1d, M0, hMin, nullptr, &Mfull);
            internal::buildUnivariateS0(b1d, M0, hMin, u->s0, &u->Pperp);

            if (u->s0.n0 > 0)
            {
                gsSparseEntries<T> seStrip;
                seStrip.reserve(Mfull.nonZeros());
                for (index_t col = 0; col < u->s0.n; ++col)
                    for (typename gsSparseMatrix<T>::InnerIterator it(Mfull, col); it; ++it)
                    {
                        const index_t ir = it.row() - 2;
                        if (ir >= 0 && ir < u->s0.m)
                            seStrip.add(ir, col, it.value());
                    }
                gsSparseMatrix<T> Mstrip(u->s0.m, u->s0.n);
                Mstrip.setFrom(seStrip);
                if (u->s0.P0.isIdentity())
                    u->Mcross = std::move(Mstrip);
                else
                    u->Mcross = u->s0.P0.toSparseMatrix().transpose() * Mstrip;
                u->Mcross.makeCompressed();
                u->McrossT = u->Mcross.transpose();
                u->McrossT.makeCompressed();
            }
            else
            {
                u->Mcross.resize(0, u->s0.n);
                u->McrossT.resize(u->s0.n, 0);
            }
            uCache.emplace_back(key, u);
            return u;
        };

        // 2. Build patch S_00 blocks and retain A_pp once for both calibration and A_skel^perp
        m_patches.reserve(mp.nPatches());
        std::vector<gsSparseMatrix<T>> patchApp;
        patchApp.reserve(mp.nPatches());
        m_totalInteriorDofs = 0;
        const T safetyFactor = m_additive ? T(0.92) : multSafetyFactor;

        for (size_t p = 0; p < mp.nPatches(); ++p)
        {
            const gsTensorBSplineBasis<2, T> &tb =
                dynamic_cast<const gsTensorBSplineBasis<2, T> &>(dbasis[p]);
            PatchData pd;
            pd.patchIdx = p;
            pd.grid = internal::extractPatchInteriorGrid(tb, argBasis[p], mapper, p);
            if (!pd.grid.hasFree)
                continue;

            pd.u1 = getUnivariate(tb.component(0));
            pd.u2 = getUnivariate(tb.component(1));
            m_totalInteriorDofs += pd.grid.m1 * pd.grid.m2;

            gsSparseMatrix<T> A_pp;
            if (pd.u1->s0.n0 > 0 && pd.u2->s0.n0 > 0)
            {
                A_pp = internal::extractSymmetricSubmatrix(A, pd.grid.dofs, globToLoc, 25);
                if (calibrateByPowerMethod)
                {
                    Workspace ws;
                    pd.scale = internal::calibratePatchOperatorScale(
                        A_pp, pd.grid,
                        [&](const gsMatrix<T> &R, gsMatrix<T> &E) {
                            internal::applyUnscaledS00Mass(pd.u1->s0, pd.u2->s0, R, E, ws.T0, ws.W00, ws.U0);
                        },
                        safetyFactor, /*maxIter=*/20);
                }
                else
                {
                    const internal::PatchMetric<T> pm = internal::samplePatchMetric(mp.patch(p), 4);
                    const T sigma12 = T(2) * (pd.u1->s0.analyticSigma + pd.u2->s0.analyticSigma);
                    const T denom = pm.cBarG * sigma12 + beta * pm.detMean;
                    pd.scale = (denom > T(0)) ? (T(1) / denom) : T(1);
                }
            }
            else
            {
                pd.scale = T(0);
            }

            m_patches.push_back(std::move(pd));
            patchApp.push_back(std::move(A_pp));
        }

        // 3. Build exact L2-orthogonal skeleton basis I_skel^perp and factorize A_skel^perp
        initL2OrthSkeleton(argBasis, mapper, patchApp, globToLoc);

        std::vector<const internal::PatchInteriorGrid *> gridPtrs;
        gridPtrs.reserve(m_patches.size());
        for (const auto &pd : m_patches)
            gridPtrs.push_back(&pd.grid);
        m_patchesDecoupled = internal::arePatchInteriorsDecoupled(A, gridPtrs);

#ifdef _OPENMP
        m_workspaces.resize(static_cast<size_t>(std::max(1, omp_get_max_threads())));
#else
        m_workspaces.resize(1);
#endif
    }

    template <typename... Args>
    static uPtr make(Args &&...args)
    {
        return uPtr(new gsAsG1ScmsL2OrthSmootherOp(std::forward<Args>(args)...));
    }

    void step(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        if (m_additive)
        {
            if (m_usePointGS)
                m_pgs.stepForward(A, rhs, x, internal::isExactlyZero(x));
            stepAdditive(rhs, x);
            if (m_usePointGS)
                m_pgs.stepBackward(A, rhs, x, false);
            return;
        }

        const bool xZero0 = internal::isExactlyZero(x);
        if (m_usePointGS)
            m_pgs.stepForward(A, rhs, x, xZero0);

        const bool xZeroPatch = !m_usePointGS && xZero0;
        internal::forEachPatch(
            m_patches.size(), m_patchesDecoupled, m_totalInteriorDofs, m_workspaces.size(), false,
            [&](size_t p, bool first, size_t tid) { applyPatch(p, rhs, x, xZeroPatch && first, T(1), tid); });

        relaxSkeleton(rhs, x, false);
    }

    void stepT(const gsMatrix<T> &rhs, gsMatrix<T> &x) const override
    {
        if (m_additive)
        {
            step(rhs, x);
            return;
        }

        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const bool xZero0 = internal::isExactlyZero(x);
        const bool skelEmpty = !m_skelSolver || m_nSkel == 0;
        relaxSkeleton(rhs, x, xZero0);

        const bool xZeroPatch = xZero0 && skelEmpty;
        internal::forEachPatch(
            m_patches.size(), m_patchesDecoupled, m_totalInteriorDofs, m_workspaces.size(), true,
            [&](size_t p, bool first, size_t tid) { applyPatch(p, rhs, x, xZeroPatch && first, T(1), tid); });

        if (m_usePointGS)
            m_pgs.stepBackward(A, rhs, x, false);
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override { return makeMatrixOp(m_matHolder.mat()); }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    typedef gsEigen::SimplicialLDLT<gsSparseMatrix<T>> EigenLDLT;

    struct UnivariateL2
    {
        internal::UnivariateS0<T> s0;
        gsSparseMatrix<T> Pperp;
        gsSparseMatrix<T> Mcross, McrossT;
    };

    struct PatchData
    {
        size_t patchIdx = 0;
        internal::PatchInteriorGrid grid;
        std::shared_ptr<UnivariateL2> u1, u2;
        T scale = T(1);
        gsSparseMatrix<T> E_free;          // (n1 * n2) x nFreeLoc
        std::vector<index_t> freeGlobDofs; // size nFreeLoc
    };

    struct Workspace
    {
        gsMatrix<T> R_mat, E_mat, T0, W00, U0;
        gsMatrix<T> V_hat, tmp;
    };

    /// Project a full tensor B-spline matrix V_hat (n1 x n2) onto S_00: W = Q_00(V_hat) (m1 x m2).
    static void projectBsplineToS00(const UnivariateL2 &u1,
                                    const UnivariateL2 &u2,
                                    const gsMatrix<T> &V_hat,
                                    gsMatrix<T> &W,
                                    Workspace &ws)
    {
        ws.tmp.resize(u1.s0.n0, u2.s0.n);
        ws.tmp.noalias() = u1.Mcross * V_hat;
        ws.W00.resize(u1.s0.n0, u2.s0.n0);
        ws.W00.noalias() = ws.tmp * u2.McrossT;
        u1.s0.cholM00.solveLeftInPlace(ws.W00);
        u2.s0.cholM00.solveRightInPlace(ws.W00);
        if (u1.s0.P0.isIdentity() && u2.s0.P0.isIdentity())
        {
            W = ws.W00;
            return;
        }
        u1.s0.P0.applyLeft(ws.W00, ws.U0);
        u2.s0.P0.applyTransposeRight(ws.U0, W);
    }

    void initL2OrthSkeleton(const std::vector<gsArgyrisEmbedding<T>> &argBasis,
                            const gsDofMapper &mapper,
                            const std::vector<gsSparseMatrix<T>> &patchApp,
                            std::vector<index_t> &globToLoc)
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const index_t nFree = A.rows();

        std::vector<bool> isPatchInt(static_cast<size_t>(nFree), false);
        for (const auto &pd : m_patches)
            for (index_t dof : pd.grid.dofs)
                if (dof >= 0)
                    isPatchInt[static_cast<size_t>(dof)] = true;

        std::vector<index_t> evColOfDof(static_cast<size_t>(nFree), -1);
        index_t nEV = 0;
        gsSparseEntries<T> seIloc;
        seIloc.reserve(nFree * 2);
        for (index_t g = 0; g < nFree; ++g)
            if (!isPatchInt[static_cast<size_t>(g)])
            {
                evColOfDof[static_cast<size_t>(g)] = nEV;
                seIloc.add(g, nEV++, T(1));
            }

        index_t nextCol = nEV;
        std::vector<std::vector<index_t>> patchSkelCols(m_patches.size());

        for (size_t idx = 0; idx < m_patches.size(); ++idx)
        {
            PatchData &pd = m_patches[idx];
            const size_t p = pd.patchIdx;
            const index_t nInt = argBasis[p].sizes[0];
            const index_t nLocal = argBasis[p].matrix.cols();
            const index_t nFull = argBasis[p].matrix.rows();

            gsSparseEntries<T> seE;
            seE.reserve(argBasis[p].matrix.nonZeros());
            std::vector<index_t> seenEV;
            for (index_t loc = 0; loc < nLocal; ++loc)
            {
                if (!mapper.is_free(loc, p))
                    continue;
                const index_t g = mapper.index(loc, p);
                const index_t colIdx = static_cast<index_t>(pd.freeGlobDofs.size());
                pd.freeGlobDofs.push_back(g);
                for (typename gsSparseMatrix<T>::InnerIterator it(argBasis[p].matrix, loc); it; ++it)
                    seE.add(it.row(), colIdx, it.value());
                if (loc >= nInt && evColOfDof[static_cast<size_t>(g)] >= 0)
                    seenEV.push_back(evColOfDof[static_cast<size_t>(g)]);
            }
            pd.E_free.resize(nFull, static_cast<index_t>(pd.freeGlobDofs.size()));
            pd.E_free.setFrom(seE);
            pd.E_free.makeCompressed();

            std::sort(seenEV.begin(), seenEV.end());
            seenEV.erase(std::unique(seenEV.begin(), seenEV.end()), seenEV.end());
            patchSkelCols[idx] = std::move(seenEV);

            const UnivariateL2 &u1 = *pd.u1, &u2 = *pd.u2;
            if (u1.s0.nPerp > 0 || u2.s0.nPerp > 0)
            {
                const gsSparseMatrix<T> P0_1 = u1.s0.P0.toSparseMatrix();
                const gsSparseMatrix<T> P0_2 = u2.s0.P0.toSparseMatrix();
                const index_t m1 = pd.grid.m1;

                auto addTensorCols = [&](const gsSparseMatrix<T> &A1, const gsSparseMatrix<T> &A2) {
                    for (index_t c2 = 0; c2 < A2.cols(); ++c2)
                        for (index_t c1 = 0; c1 < A1.cols(); ++c1)
                        {
                            bool hasNnz = false;
                            for (typename gsSparseMatrix<T>::InnerIterator it2(A2, c2); it2; ++it2)
                                for (typename gsSparseMatrix<T>::InnerIterator it1(A1, c1); it1; ++it1)
                                {
                                    const index_t g = pd.grid.dofs[it1.row() + m1 * it2.row()];
                                    if (g >= 0)
                                    {
                                        seIloc.add(g, nextCol, it1.value() * it2.value());
                                        hasNnz = true;
                                    }
                                }
                            if (hasNnz)
                                patchSkelCols[idx].push_back(nextCol++);
                        }
                };
                addTensorCols(P0_1, u2.Pperp);
                addTensorCols(u1.Pperp, P0_2);
                addTensorCols(u1.Pperp, u2.Pperp);
            }
        }

        m_nSkel = nextCol;
        if (m_nSkel == 0)
            return;

        m_Iloc.resize(nFree, m_nSkel);
        m_Iloc.setFrom(seIloc);
        m_Iloc.makeCompressed();
        m_IlocT = m_Iloc.transpose();
        m_IlocT.makeCompressed();

        const gsSparseMatrix<T> AI_loc = A * m_Iloc;
        const gsSparseMatrix<T> A_loc = m_IlocT * AI_loc;

        gsSparseEntries<T> seSkel;
        seSkel.reserve(A_loc.nonZeros() * 4);
        for (index_t c = 0; c < A_loc.cols(); ++c)
            for (typename gsSparseMatrix<T>::InnerIterator it(A_loc, c); it; ++it)
                seSkel.add(it.row(), c, it.value());

        // Linked-list O(1) global-DOF -> local E_free column lookup per patch
        std::vector<index_t> headCol(static_cast<size_t>(nFree), -1);
        Workspace ws;

        for (size_t idx = 0; idx < m_patches.size(); ++idx)
        {
            const PatchData &pd = m_patches[idx];
            const UnivariateL2 &u1 = *pd.u1, &u2 = *pd.u2;
            const std::vector<index_t> &skCols = patchSkelCols[idx];
            const index_t kp = static_cast<index_t>(skCols.size());
            if (kp == 0 || u1.s0.n0 <= 0 || u2.s0.n0 <= 0)
                continue;

            const index_t m1 = pd.grid.m1, m2 = pd.grid.m2, nPatch = m1 * m2;
            std::vector<index_t> nextLocCol(pd.freeGlobDofs.size(), -1);
            for (size_t lc = 0; lc < pd.freeGlobDofs.size(); ++lc)
            {
                const index_t g = pd.freeGlobDofs[lc];
                nextLocCol[lc] = headCol[static_cast<size_t>(g)];
                headCol[static_cast<size_t>(g)] = static_cast<index_t>(lc);
            }

            gsMatrix<T> C_p(nPatch, kp);
            ws.V_hat.resize(u1.s0.n, u2.s0.n);
            ws.E_mat.resize(m1, m2);

            for (index_t j = 0; j < kp; ++j)
            {
                ws.V_hat.setZero();
                T *vPtr = ws.V_hat.data();
                for (typename gsSparseMatrix<T>::InnerIterator it(m_Iloc, skCols[j]); it; ++it)
                {
                    const T coeff = it.value();
                    for (index_t lc = headCol[static_cast<size_t>(it.row())]; lc >= 0; lc = nextLocCol[static_cast<size_t>(lc)])
                        for (typename gsSparseMatrix<T>::InnerIterator eit(pd.E_free, lc); eit; ++eit)
                            vPtr[eit.row()] += coeff * eit.value();
                }

                projectBsplineToS00(u1, u2, ws.V_hat, ws.E_mat, ws);
                T *cCol = C_p.data() + j * nPatch;
                const T *wPtr = ws.E_mat.data();
                for (index_t i = 0; i < nPatch; ++i)
                    cCol[i] = (pd.grid.dofs[i] >= 0) ? (-wPtr[i]) : T(0);
            }

            for (index_t g : pd.freeGlobDofs)
                headCol[static_cast<size_t>(g)] = -1;

            for (index_t i = 0; i < nPatch; ++i)
                if (pd.grid.dofs[i] >= 0)
                    globToLoc[pd.grid.dofs[i]] = i;

            gsMatrix<T> B_p(nPatch, kp);
            B_p.setZero();
            for (index_t j = 0; j < kp; ++j)
                for (typename gsSparseMatrix<T>::InnerIterator it(AI_loc, skCols[j]); it; ++it)
                {
                    const index_t locRow = globToLoc[it.row()];
                    if (locRow >= 0)
                        B_p(locRow, j) = it.value();
                }
            for (index_t dof : pd.grid.dofs)
                if (dof >= 0)
                    globToLoc[dof] = -1;

            const gsMatrix<T> B_t_C = B_p.transpose() * C_p;
            gsMatrix<T> Delta_p = B_t_C + B_t_C.transpose();
            Delta_p.noalias() += C_p.transpose() * (patchApp[idx] * C_p);

            for (index_t c = 0; c < kp; ++c)
                for (index_t r = 0; r < kp; ++r)
                    if (std::abs(Delta_p(r, c)) > T(1e-16))
                        seSkel.add(skCols[r], skCols[c], Delta_p(r, c));
        }

        gsSparseMatrix<T> A_skel_perp(m_nSkel, m_nSkel);
        A_skel_perp.setFrom(seSkel);
        m_skelSolver.reset(new EigenLDLT());
        m_skelSolver->compute(A_skel_perp);
        if (m_skelSolver->info() != gsEigen::Success)
        {
            gsWarn << "gsAsG1ScmsL2OrthSmootherOp: skeleton Cholesky failed (size="
                   << m_nSkel << "); disabling skeleton block.\n";
            m_skelSolver.reset();
        }
    }

    void applyPatch(size_t pIdx,
                    const gsMatrix<T> &src,
                    gsMatrix<T> &x,
                    bool xIsZero,
                    T weightScale,
                    size_t tid) const
    {
        const PatchData &pd = m_patches[pIdx];
        if (pd.scale == T(0))
            return;
        Workspace &ws = m_workspaces[tid];
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        ws.R_mat.resize(pd.grid.m1, pd.grid.m2);
        ws.E_mat.resize(pd.grid.m1, pd.grid.m2);
        const T w = weightScale * pd.scale;
        for (index_t col = 0; col < src.cols(); ++col)
        {
            internal::gatherPatchResidual(A, pd.grid, src, x, col, xIsZero, ws.R_mat);
            internal::applyUnscaledS00Mass(pd.u1->s0, pd.u2->s0, ws.R_mat, ws.E_mat, ws.T0, ws.W00, ws.U0);
            internal::scatterPatchCorrection(pd.grid, ws.E_mat, w, col, x);
        }
    }

    void applyPerpT(const gsMatrix<T> &r, gsMatrix<T> &ySkel) const
    {
        const index_t nFree = r.rows(), ncols = r.cols();
        m_globBuf = r;
        Workspace &ws = m_workspaces[0];

        for (const PatchData &pd : m_patches)
        {
            const UnivariateL2 &u1 = *pd.u1, &u2 = *pd.u2;
            if (u1.s0.n0 <= 0 || u2.s0.n0 <= 0)
                continue;

            ws.R_mat.resize(pd.grid.m1, pd.grid.m2);
            ws.tmp.resize(u1.s0.n, u2.s0.n0);
            ws.V_hat.resize(u1.s0.n, u2.s0.n);

            for (index_t col = 0; col < ncols; ++col)
            {
                internal::gatherPatchResidual(m_matHolder.mat(), pd.grid, r, r, col, /*xIsZero=*/true, ws.R_mat);
                gsMatrix<T> &Z = (u1.s0.P0.isIdentity() && u2.s0.P0.isIdentity()) ? ws.R_mat : ws.W00;
                if (!(u1.s0.P0.isIdentity() && u2.s0.P0.isIdentity()))
                {
                    u1.s0.P0.applyTransposeLeft(ws.R_mat, ws.T0);
                    u2.s0.P0.applyRight(ws.T0, ws.W00);
                }
                u1.s0.cholM00.solveLeftInPlace(Z);
                u2.s0.cholM00.solveRightInPlace(Z);
                ws.tmp.noalias() = u1.McrossT * Z;
                ws.V_hat.noalias() = ws.tmp * u2.Mcross;

                const T *wPtr = ws.V_hat.data();
                T *gCol = m_globBuf.data() + col * nFree;
                const index_t nFreeLoc = static_cast<index_t>(pd.freeGlobDofs.size());
                for (index_t lc = 0; lc < nFreeLoc; ++lc)
                {
                    T acc = T(0);
                    for (typename gsSparseMatrix<T>::InnerIterator it(pd.E_free, lc); it; ++it)
                        acc += it.value() * wPtr[it.row()];
                    gCol[pd.freeGlobDofs[lc]] -= acc;
                }
            }
        }

        ySkel.resize(m_nSkel, ncols);
        ySkel.noalias() = m_IlocT * m_globBuf;
    }

    void applyPerpAdd(const gsMatrix<T> &eSkel, gsMatrix<T> &x, T weight) const
    {
        const index_t nFree = x.rows(), ncols = eSkel.cols();
        m_globBuf.resize(nFree, ncols);
        m_globBuf.noalias() = m_Iloc * eSkel;
        x.noalias() += weight * m_globBuf;
        Workspace &ws = m_workspaces[0];

        for (const PatchData &pd : m_patches)
        {
            const UnivariateL2 &u1 = *pd.u1, &u2 = *pd.u2;
            if (u1.s0.n0 <= 0 || u2.s0.n0 <= 0)
                continue;

            ws.V_hat.resize(u1.s0.n, u2.s0.n);
            ws.E_mat.resize(pd.grid.m1, pd.grid.m2);

            for (index_t col = 0; col < ncols; ++col)
            {
                ws.V_hat.setZero();
                T *vPtr = ws.V_hat.data();
                const T *uCol = m_globBuf.data() + col * nFree;
                const index_t nFreeLoc = static_cast<index_t>(pd.freeGlobDofs.size());
                for (index_t lc = 0; lc < nFreeLoc; ++lc)
                {
                    const T coeff = uCol[pd.freeGlobDofs[lc]];
                    if (coeff == T(0))
                        continue;
                    for (typename gsSparseMatrix<T>::InnerIterator it(pd.E_free, lc); it; ++it)
                        vPtr[it.row()] += coeff * it.value();
                }

                projectBsplineToS00(u1, u2, ws.V_hat, ws.E_mat, ws);
                internal::scatterPatchCorrection(pd.grid, ws.E_mat, -weight, col, x);
            }
        }
    }

    void relaxSkeleton(const gsMatrix<T> &rhs, gsMatrix<T> &x, bool xIsZero) const
    {
        if (!m_skelSolver || m_nSkel == 0)
            return;
        const gsMatrix<T> *rPtr = &rhs;
        if (!xIsZero)
        {
            m_resBuf.resize(rhs.rows(), rhs.cols());
            m_resBuf.noalias() = rhs - m_matHolder.mat() * x;
            rPtr = &m_resBuf;
        }
        applyPerpT(*rPtr, m_rSub);
        m_eSub = m_skelSolver->solve(m_rSub);
        applyPerpAdd(m_eSub, x, T(1));
    }

    void stepAdditive(const gsMatrix<T> &rhs, gsMatrix<T> &x) const
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        const gsMatrix<T> *rPtr = &rhs;
        if (!internal::isExactlyZero(x))
        {
            m_resBuf.resize(rhs.rows(), rhs.cols());
            m_resBuf.noalias() = rhs - A * x;
            rPtr = &m_resBuf;
        }
        const gsMatrix<T> &r = *rPtr;

        internal::forEachPatch(
            m_patches.size(), /*decoupled=*/true, m_totalInteriorDofs, m_workspaces.size(), false,
            [&](size_t p, bool, size_t tid) { applyPatch(p, r, x, /*xIsZero=*/true, T(0.5), tid); });

        if (m_skelSolver && m_nSkel > 0)
        {
            applyPerpT(r, m_rSub);
            m_eSub = m_skelSolver->solve(m_rSub);
            applyPerpAdd(m_eSub, x, T(0.5));
        }
    }

    internal::CompressedMatrixHolder<T> m_matHolder;
    bool m_additive;
    bool m_usePointGS;
    bool m_patchesDecoupled = true;
    index_t m_totalInteriorDofs = 0;
    internal::PointGaussSeidelSmoother<T> m_pgs;
    std::vector<PatchData> m_patches;
    mutable std::vector<Workspace> m_workspaces;
    mutable gsMatrix<T> m_resBuf;

    index_t m_nSkel = 0;
    gsSparseMatrix<T> m_Iloc, m_IlocT;
    std::unique_ptr<EigenLDLT> m_skelSolver;
    mutable gsMatrix<T> m_globBuf, m_rSub, m_eSub;
};

} // namespace gismo
