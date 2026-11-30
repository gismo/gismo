/** @file gsAsG1Smoother.hpp

    @brief Production O(p N_h) smoothers for AS-G1 multi-patch biharmonic multigrid solvers.

    Provides the shared sparse/banded/patch smoothing primitives and the production
    p-robust Subspace-Corrected Mass Smoother (SCMS) + hybrid Point Gauss-Seidel smoother
    based on the scaled-norm L2-orthogonal odd-derivative S_0 splitting (Section 5):
      - gsAsG1ScmsSmootherOp : Single pure Kronecker mass block on S_0 x S_0 + sparse
                               exact skeleton Cholesky, with multiplicative, additive,
                               analytical, and fast branchless Point Gauss-Seidel hybrid modes.

    Experimental / comparison smoothers (ring1, line_ring1, fd_ring1, and exact dense-block
    Theorem 5 L2-orthogonal skeleton SCMS) live in <gsModeling/gsAsG1ExperimentalSmoothers.hpp>.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): F. Hasanova, S. Takacs
*/

#pragma once

#include <algorithm>
#include <cmath>
#include <memory>
#include <utility>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <gsAssembler/gsGaussRule.h>
#include <gsCore/gsLinearAlgebra.h>
#include <gsModeling/gsAsG1Basis.hpp>
#include <gsSolver/gsPreconditioner.h>

namespace gismo
{

// ============================================================================
// Section 1: Shared Internal Linear-Algebra, Banded, and Patch Primitives
// ============================================================================
namespace internal
{

/// Zero-copy holder for a compressed ColMajor sparse matrix.
/// Borrows `mat` directly when already compressed; allocates a compressed copy only if needed.
template <class T>
class CompressedMatrixHolder
{
public:
    explicit CompressedMatrixHolder(const gsSparseMatrix<T> &mat)
    {
        if (mat.isCompressed())
        {
            m_ptr = &mat;
        }
        else
        {
            m_owned.reset(new gsSparseMatrix<T>(mat));
            m_owned->makeCompressed();
            m_ptr = m_owned.get();
        }
    }

    CompressedMatrixHolder(const CompressedMatrixHolder &) = delete;
    CompressedMatrixHolder &operator=(const CompressedMatrixHolder &) = delete;

    const gsSparseMatrix<T> &mat() const { return *m_ptr; }

private:
    std::unique_ptr<gsSparseMatrix<T>> m_owned;
    const gsSparseMatrix<T> *m_ptr;
};

/// Fast O(1)-on-nonzero check to detect identically zero iterates (e.g. coarse-grid pre-smooth).
template <class T>
inline bool isExactlyZero(const gsMatrix<T> &x)
{
    const T *ptr = x.data();
    const index_t n = x.size();
    for (index_t i = 0; i < n; ++i)
        if (ptr[i] != T(0))
            return false;
    return true;
}

/// Extract principal submatrix A(dofs, dofs) from a symmetric compressed ColMajor matrix A.
/// Entries with dofs[i] < 0 are skipped (yielding zero rows/cols when preserving a grid layout).
/// `globToLoc` must have size >= A.rows(), initialized to -1, and is restored to -1 on exit.
template <class T>
gsSparseMatrix<T> extractSymmetricSubmatrix(
    const gsSparseMatrix<T> &A,
    const std::vector<index_t> &dofs,
    std::vector<index_t> &globToLoc,
    index_t estNnzPerRow = 25)
{
    GISMO_ASSERT(A.isCompressed(), "extractSymmetricSubmatrix requires a compressed matrix.");
    typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;

    const index_t k = static_cast<index_t>(dofs.size());
    for (index_t i = 0; i < k; ++i)
        if (dofs[i] >= 0)
            globToLoc[dofs[i]] = i;

    const StorageIndex *outer = A.outerIndexPtr();
    const StorageIndex *inner = A.innerIndexPtr();
    const T *val = A.valuePtr();

    gsSparseEntries<T> se;
    se.reserve(k * estNnzPerRow);
    for (index_t i = 0; i < k; ++i)
    {
        const index_t row = dofs[i];
        if (row < 0)
            continue;
        const StorageIndex end = outer[row + 1];
        for (StorageIndex p = outer[row]; p < end; ++p)
        {
            const index_t j = globToLoc[inner[p]];
            if (j >= 0)
                se.add(i, j, val[p]);
        }
    }

    for (index_t idx : dofs)
        if (idx >= 0)
            globToLoc[idx] = -1;

    gsSparseMatrix<T> A_sub(k, k);
    A_sub.setFrom(se);
    return A_sub;
}

/// Exact sparse Cholesky correction block on an arbitrary subset of free DOFs.
template <class T>
class SubspaceCholeskyBlock
{
public:
    typedef gsEigen::SimplicialLDLT<gsSparseMatrix<T>> EigenLDLT;

    SubspaceCholeskyBlock() = default;

    bool init(const gsSparseMatrix<T> &A,
              const std::vector<index_t> &rawDofs,
              std::vector<index_t> &globToLoc,
              index_t estNnzPerRow = 24)
    {
        const index_t nFree = A.rows();
        m_dofs.clear();
        m_dofs.reserve(rawDofs.size());
        for (index_t idx : rawDofs)
        {
            if (idx >= 0 && idx < nFree && globToLoc[idx] < 0)
            {
                globToLoc[idx] = 1;
                m_dofs.push_back(idx);
            }
        }
        for (index_t idx : m_dofs)
            globToLoc[idx] = -1;

        if (m_dofs.empty())
            return false;

        const gsSparseMatrix<T> A_sub =
            extractSymmetricSubmatrix(A, m_dofs, globToLoc, estNnzPerRow);
        m_solver.reset(new EigenLDLT());
        m_solver->compute(A_sub);
        if (m_solver->info() != gsEigen::Success)
        {
            gsWarn << "SubspaceCholeskyBlock: SimplicialLDLT factorization failed (size="
                   << m_dofs.size() << "); disabling block.\n";
            m_solver.reset();
            m_dofs.clear();
            return false;
        }
        return true;
    }

    bool empty() const { return !m_solver || m_dofs.empty(); }
    index_t size() const { return static_cast<index_t>(m_dofs.size()); }
    const std::vector<index_t> &dofs() const { return m_dofs; }

    /// Multiplicative subspace correction: x_S += A_SS^{-1} (rhs - A x)_S.
    void relax(const gsSparseMatrix<T> &A,
               const gsMatrix<T> &rhs,
               gsMatrix<T> &x,
               bool xIsZero = false) const
    {
        applyBlock(&A, rhs, x, xIsZero, T(1));
    }

    /// Additive subspace correction from a precomputed global residual r: x_S += weight * A_SS^{-1} r_S.
    void applyAdditive(const gsMatrix<T> &r, gsMatrix<T> &x, T weight) const
    {
        applyBlock(nullptr, r, x, /*xIsZero=*/true, weight);
    }

private:
    void applyBlock(const gsSparseMatrix<T> *A,
                    const gsMatrix<T> &src,
                    gsMatrix<T> &x,
                    bool xIsZero,
                    T weight) const
    {
        if (empty())
            return;

        GISMO_ASSERT(xIsZero || (A && A->isCompressed()),
                     "SubspaceCholeskyBlock::applyBlock requires compressed A.");
        typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;

        const index_t k = static_cast<index_t>(m_dofs.size());
        const index_t n = src.rows();
        const index_t ncols = src.cols();
        m_rSub.resize(k, ncols);
        m_eSub.resize(k, ncols);

        const index_t *dofsPtr = m_dofs.data();
        const StorageIndex *outer = xIsZero ? nullptr : A->outerIndexPtr();
        const StorageIndex *inner = xIsZero ? nullptr : A->innerIndexPtr();
        const T *val = xIsZero ? nullptr : A->valuePtr();

        for (index_t c = 0; c < ncols; ++c)
        {
            const T *srcCol = src.data() + c * n;
            const T *xCol = x.data() + c * n;
            T *rCol = m_rSub.data() + c * k;
            if (xIsZero)
            {
                for (index_t i = 0; i < k; ++i)
                    rCol[i] = srcCol[dofsPtr[i]];
            }
            else
            {
                for (index_t i = 0; i < k; ++i)
                {
                    const index_t row = dofsPtr[i];
                    T acc = srcCol[row];
                    const StorageIndex end = outer[row + 1];
                    for (StorageIndex p = outer[row]; p < end; ++p)
                        acc -= val[p] * xCol[inner[p]];
                    rCol[i] = acc;
                }
            }
        }

        m_eSub = m_solver->solve(m_rSub);

        for (index_t c = 0; c < ncols; ++c)
        {
            T *xCol = x.data() + c * n;
            const T *eCol = m_eSub.data() + c * k;
            if (weight == T(1))
                for (index_t i = 0; i < k; ++i) xCol[dofsPtr[i]] += eCol[i];
            else
                for (index_t i = 0; i < k; ++i) xCol[dofsPtr[i]] += weight * eCol[i];
        }
    }

    std::vector<index_t> m_dofs;
    std::unique_ptr<EigenLDLT> m_solver;
    mutable gsMatrix<T> m_rSub;
    mutable gsMatrix<T> m_eSub;
};

/// Fast, multi-RHS, reference-free Point Gauss-Seidel smoother for symmetric compressed
/// ColMajor sparse matrices. Caches reciprocal diagonals and diagonal positions for branchless
/// CSC sweeps with a zero-initial-iterate triangular half-sweep fast path.
template <class T>
class PointGaussSeidelSmoother
{
public:
    typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;

    PointGaussSeidelSmoother() : m_sortedTri(false) {}

    void init(const gsSparseMatrix<T> &A)
    {
        GISMO_ASSERT(A.rows() == A.cols() && A.isCompressed(),
                     "PointGaussSeidelSmoother requires a square compressed matrix.");

        const index_t n = A.rows();
        m_invDiag.resize(n);
        m_diagPos.assign(static_cast<size_t>(n), StorageIndex(-1));
        m_sortedTri = (n > 0);

        const StorageIndex *outer = A.outerIndexPtr();
        const StorageIndex *inner = A.innerIndexPtr();
        const T *val = A.valuePtr();

        for (index_t i = 0; i < n; ++i)
        {
            StorageIndex prev = StorageIndex(-1);
            T d = T(0);
            bool foundDiag = false;
            for (StorageIndex k = outer[i], end = outer[i + 1]; k < end; ++k)
            {
                const StorageIndex j = inner[k];
                if (j <= prev)
                    m_sortedTri = false;
                prev = j;
                if (static_cast<index_t>(j) == i)
                {
                    d = val[k];
                    m_diagPos[static_cast<size_t>(i)] = k;
                    foundDiag = true;
                }
            }
            if (!foundDiag)
                m_sortedTri = false;

            if (std::abs(d) > T(1e-30))
                m_invDiag(i) = T(1) / d;
            else
            {
                m_invDiag(i) = T(0);
                gsWarn << "PointGaussSeidelSmoother: zero or near-zero diagonal at row " << i << ".\n";
            }
        }
    }

    void stepForward(const gsSparseMatrix<T> &A,
                     const gsMatrix<T> &rhs,
                     gsMatrix<T> &x,
                     bool xIsZero = false) const
    {
        if (xIsZero && m_sortedTri) stepSweep<true, true>(A, rhs, x);
        else                        stepSweep<true, false>(A, rhs, x);
    }

    void stepBackward(const gsSparseMatrix<T> &A,
                      const gsMatrix<T> &rhs,
                      gsMatrix<T> &x,
                      bool xIsZero = false) const
    {
        if (xIsZero && m_sortedTri) stepSweep<false, true>(A, rhs, x);
        else                        stepSweep<false, false>(A, rhs, x);
    }

private:
    template <bool Forward, bool TriFast>
    void stepSweep(const gsSparseMatrix<T> &A,
                   const gsMatrix<T> &rhs,
                   gsMatrix<T> &x) const
    {
        const index_t n = A.rows();
        const index_t ncols = rhs.cols();
        if (n == 0 || ncols == 0)
            return;

        const StorageIndex *outer = A.outerIndexPtr();
        const StorageIndex *inner = A.innerIndexPtr();
        const T *val = A.valuePtr();
        const T *invD = m_invDiag.data();
        const StorageIndex *dpos = m_diagPos.data();

        for (index_t c = 0; c < ncols; ++c)
        {
            const T *f = rhs.data() + c * n;
            T *xp = x.data() + c * n;

            auto relaxRow = [&](index_t i) {
                const StorageIndex k0 = TriFast ? (Forward ? outer[i] : (dpos[i] + 1)) : outer[i];
                const StorageIndex k1 = TriFast ? (Forward ? dpos[i]  : outer[i + 1])  : outer[i + 1];
                T sum = T(0);
                for (StorageIndex k = k0; k < k1; ++k)
                    sum += val[k] * xp[inner[k]];
                const T delta = (f[i] - sum) * invD[i];
                if (TriFast) xp[i] = delta;
                else         xp[i] += delta;
            };

            if (Forward)
                for (index_t i = 0; i < n; ++i) relaxRow(i);
            else
                for (index_t i = n - 1; i >= 0; --i) relaxRow(i);
        }
    }

    gsVector<T> m_invDiag;
    std::vector<StorageIndex> m_diagPos;
    bool m_sortedTri;
};

/// Narrow-banded SPD Cholesky solver (A = L L^T) stored in flat column-major band layout.
///   - solveLeftInPlace(X)  computes X <- (L L^T)^{-1} X in O(bw * rows * cols).
///   - solveRightInPlace(X) computes X <- X (L L^T)^{-1} in O(bw * rows * cols)
///     directly along contiguous columns of column-major X (zero transposes).
template <class T>
class BandedSPDCholesky
{
public:
    BandedSPDCholesky() : m_n(0), m_bw(0) {}

    void compute(const gsSparseMatrix<T> &A)
    {
        m_n = A.rows();
        if (m_n == 0)
        {
            m_bw = 0;
            m_L.resize(0, 0);
            m_invDiag.resize(0);
            return;
        }

        m_bw = 0;
        for (index_t col = 0; col < m_n; ++col)
            for (typename gsSparseMatrix<T>::InnerIterator it(A, col); it; ++it)
                if (it.row() >= col)
                    m_bw = std::max(m_bw, it.row() - col);

        const index_t stride = m_bw + 1;
        m_L.setZero(stride, m_n);
        m_invDiag.resize(m_n);

        for (index_t col = 0; col < m_n; ++col)
            for (typename gsSparseMatrix<T>::InnerIterator it(A, col); it; ++it)
                if (it.row() >= col)
                    m_L(it.row() - col, col) = it.value();

        // Right-looking banded Cholesky (LAPACK dpbtrf)
        T *Ldata = m_L.data();
        for (index_t j = 0; j < m_n; ++j)
        {
            T *colJ = Ldata + j * stride;
            T diag = colJ[0];
            if (!(diag > T(1e-30)))
            {
                gsWarn << "BandedSPDCholesky: non-positive or NaN pivot (" << diag
                       << ") at index " << j << "; clamping to 1e-30.\n";
                diag = T(1e-30);
            }
            const T ljj = std::sqrt(diag);
            const T invLjj = T(1) / ljj;
            colJ[0] = ljj;
            m_invDiag(j) = invLjj;

            const index_t len = std::min(m_bw, m_n - 1 - j);
            for (index_t k = 1; k <= len; ++k)
                colJ[k] *= invLjj;

            for (index_t c = 1; c <= len; ++c)
            {
                const T ljc = colJ[c];
                if (ljc == T(0))
                    continue;
                T *colTarget = Ldata + (j + c) * stride;
                const index_t rem = len - c;
                for (index_t d = 0; d <= rem; ++d)
                    colTarget[d] -= ljc * colJ[c + d];
            }
        }
    }

    index_t size() const { return m_n; }
    index_t bandwidth() const { return m_bw; }

    /// In-place left solve: X <- (L L^T)^{-1} X for column-major X (m_n x ncols).
    void solveLeftInPlace(gsMatrix<T> &X) const
    {
        if (m_n == 0 || X.cols() == 0)
            return;

        const index_t stride = m_bw + 1;
        const T *Ldata = m_L.data();
        const T *invD = m_invDiag.data();
        const index_t ncols = X.cols();

        for (index_t col = 0; col < ncols; ++col)
        {
            T *x = X.data() + col * m_n;
            for (index_t j = 0; j < m_n; ++j)
            {
                const T yj = x[j] * invD[j];
                x[j] = yj;
                const index_t len = std::min(m_bw, m_n - 1 - j);
                const T *lcol = Ldata + j * stride;
                for (index_t k = 1; k <= len; ++k)
                    x[j + k] -= lcol[k] * yj;
            }
            for (index_t j = m_n - 1; j >= 0; --j)
            {
                T sum = x[j];
                const index_t len = std::min(m_bw, m_n - 1 - j);
                const T *lcol = Ldata + j * stride;
                for (index_t k = 1; k <= len; ++k)
                    sum -= lcol[k] * x[j + k];
                x[j] = sum * invD[j];
            }
        }
    }

    /// In-place right solve: X <- X (L L^T)^{-1} for column-major X (nrows x m_n).
    void solveRightInPlace(gsMatrix<T> &X) const
    {
        if (m_n == 0 || X.rows() == 0)
            return;

        const index_t stride = m_bw + 1;
        const T *Ldata = m_L.data();
        const T *invD = m_invDiag.data();

        for (index_t i = 0; i < m_n; ++i)
        {
            X.col(i) *= invD[i];
            const index_t len = std::min(m_bw, m_n - 1 - i);
            const T *lcol = Ldata + i * stride;
            for (index_t k = 1; k <= len; ++k)
                X.col(i + k).noalias() -= lcol[k] * X.col(i);
        }
        for (index_t j = m_n - 1; j >= 0; --j)
        {
            const index_t len = std::min(m_bw, m_n - 1 - j);
            const T *lcol = Ldata + j * stride;
            for (index_t k = 1; k <= len; ++k)
                X.col(j).noalias() -= lcol[k] * X.col(j + k);
            X.col(j) *= invD[j];
        }
    }

private:
    index_t m_n;
    index_t m_bw;
    gsMatrix<T> m_L;
    gsVector<T> m_invDiag;
};

/// Structured representation of the localized 1D nullspace basis P_0 (m x n0) of S_0:
///   - Identity  (p = 3, 4)     : P_0 = I_m (O(1) pass-through).
///   - BlockDiag (m >= 2 * k_b) : diag(V_L, I_{nMid}, V_R) with tiny dense corner GEMMs.
///   - Dense     (coarse mesh)  : small dense GEMM (m < 2 * k_b).
template <class T>
class StructuredNullspaceBasis
{
public:
    enum class Mode { Identity, BlockDiag, Dense };

    StructuredNullspaceBasis()
        : m_mode(Mode::Identity), m_m(0), m_n0(0), m_kb(0), m_kNull(0), m_nMid(0)
    {}

    void setIdentity(index_t m)
    {
        m_mode = Mode::Identity;
        m_m = m_n0 = m;
        m_kb = m_kNull = m_nMid = 0;
        m_VL.resize(0, 0);
        m_VR.resize(0, 0);
        m_dense.resize(0, 0);
    }

    void setBlockDiag(index_t m, index_t kb, const gsMatrix<T> &VL, const gsMatrix<T> &VR)
    {
        m_mode = Mode::BlockDiag;
        m_m = m;
        m_kb = kb;
        m_kNull = VL.cols();
        m_nMid = m - 2 * kb;
        m_n0 = 2 * m_kNull + m_nMid;
        m_VL = VL;
        m_VR = VR;
        m_dense.resize(0, 0);
    }

    void setDense(const gsMatrix<T> &P0_dense)
    {
        m_mode = Mode::Dense;
        m_m = P0_dense.rows();
        m_n0 = P0_dense.cols();
        m_kb = m_kNull = m_nMid = 0;
        m_VL.resize(0, 0);
        m_VR.resize(0, 0);
        m_dense = P0_dense;
    }

    bool isIdentity() const { return m_mode == Mode::Identity; }
    index_t rows() const { return m_m; }
    index_t cols() const { return m_n0; }

    /// Build sparse representation once during setup for M_{00} = P_0^T M_0 P_0.
    gsSparseMatrix<T> toSparseMatrix() const
    {
        if (m_mode == Mode::Dense)
            return m_dense.sparseView(T(1), T(1e-14));

        gsSparseEntries<T> se;
        if (m_mode == Mode::Identity)
        {
            se.reserve(m_m);
            for (index_t i = 0; i < m_m; ++i)
                se.add(i, i, T(1));
        }
        else
        {
            se.reserve(2 * m_kb * m_kNull + m_nMid);
            for (index_t c = 0; c < m_kNull; ++c)
                for (index_t r = 0; r < m_kb; ++r)
                {
                    if (std::abs(m_VL(r, c)) > T(1e-14))
                        se.add(r, c, m_VL(r, c));
                    if (std::abs(m_VR(r, c)) > T(1e-14))
                        se.add(m_m - m_kb + r, m_kNull + m_nMid + c, m_VR(r, c));
                }
            for (index_t i = 0; i < m_nMid; ++i)
                se.add(m_kb + i, m_kNull + i, T(1));
        }
        gsSparseMatrix<T> Q(m_m, m_n0);
        Q.setFrom(se);
        return Q;
    }

    void applyTransposeLeft(const gsMatrix<T> &R, gsMatrix<T> &out) const { applyRows<true>(R, out); }
    void applyLeft(const gsMatrix<T> &W, gsMatrix<T> &out) const          { applyRows<false>(W, out); }
    void applyRight(const gsMatrix<T> &M, gsMatrix<T> &out) const         { applyCols<false>(M, out); }
    void applyTransposeRight(const gsMatrix<T> &U, gsMatrix<T> &out) const{ applyCols<true>(U, out); }

private:
    template <bool Transpose>
    void applyRows(const gsMatrix<T> &in, gsMatrix<T> &out) const
    {
        if (m_mode == Mode::Identity)
        {
            out = in;
            return;
        }
        const index_t outRows = Transpose ? m_n0 : m_m;
        out.resize(outRows, in.cols());
        if (m_mode == Mode::BlockDiag)
        {
            const index_t inBlk  = Transpose ? m_kb : m_kNull;
            const index_t outBlk = Transpose ? m_kNull : m_kb;
            if (m_kNull > 0)
            {
                if (Transpose)
                {
                    out.topRows(outBlk).noalias()    = m_VL.transpose() * in.topRows(inBlk);
                    out.bottomRows(outBlk).noalias() = m_VR.transpose() * in.bottomRows(inBlk);
                }
                else
                {
                    out.topRows(outBlk).noalias()    = m_VL * in.topRows(inBlk);
                    out.bottomRows(outBlk).noalias() = m_VR * in.bottomRows(inBlk);
                }
            }
            else if (!Transpose)
            {
                out.topRows(outBlk).setZero();
                out.bottomRows(outBlk).setZero();
            }
            if (m_nMid > 0)
                out.middleRows(outBlk, m_nMid) = in.middleRows(inBlk, m_nMid);
        }
        else if (Transpose)
            out.noalias() = m_dense.transpose() * in;
        else
            out.noalias() = m_dense * in;
    }

    template <bool Transpose>
    void applyCols(const gsMatrix<T> &in, gsMatrix<T> &out) const
    {
        if (m_mode == Mode::Identity)
        {
            out = in;
            return;
        }
        const index_t outCols = Transpose ? m_m : m_n0;
        out.resize(in.rows(), outCols);
        if (m_mode == Mode::BlockDiag)
        {
            const index_t inBlk  = Transpose ? m_kNull : m_kb;
            const index_t outBlk = Transpose ? m_kb : m_kNull;
            if (m_kNull > 0)
            {
                if (Transpose)
                {
                    out.leftCols(outBlk).noalias()  = in.leftCols(inBlk) * m_VL.transpose();
                    out.rightCols(outBlk).noalias() = in.rightCols(inBlk) * m_VR.transpose();
                }
                else
                {
                    out.leftCols(outBlk).noalias()  = in.leftCols(inBlk) * m_VL;
                    out.rightCols(outBlk).noalias() = in.rightCols(inBlk) * m_VR;
                }
            }
            else if (Transpose)
            {
                out.leftCols(outBlk).setZero();
                out.rightCols(outBlk).setZero();
            }
            if (m_nMid > 0)
                out.middleCols(outBlk, m_nMid) = in.middleCols(inBlk, m_nMid);
        }
        else if (Transpose)
            out.noalias() = in * m_dense.transpose();
        else
            out.noalias() = in * m_dense;
    }

    Mode m_mode;
    index_t m_m, m_n0, m_kb, m_kNull, m_nMid;
    gsMatrix<T> m_VL, m_VR;
    gsMatrix<T> m_dense;
};

/// Descriptor for a patch's clamped interior (m1 x m2) tensor B-spline DOF grid.
struct PatchInteriorGrid
{
    index_t m1 = 0;
    index_t m2 = 0;
    bool hasFree = false;
    bool allFree = false;
    std::vector<index_t> dofs; // column-major: dofs[l1 + m1 * l2], -1 if constrained
};

/// Build a patch's clamped interior DOF grid in O(m1 * m2).
template <class T>
PatchInteriorGrid extractPatchInteriorGrid(
    const gsTensorBSplineBasis<2, T> &tb,
    const gsArgyrisEmbedding<T> &emb,
    const gsDofMapper &mapper,
    size_t patchIdx)
{
    PatchInteriorGrid grid;
    const index_t nInt = emb.sizes[0];
    const index_t n1 = tb.component(0).size();
    const index_t n2 = tb.component(1).size();
    const index_t m1 = n1 - 4;
    const index_t m2 = n2 - 4;
    if (nInt <= 0 || m1 <= 0 || m2 <= 0)
        return grid;

    grid.m1 = m1;
    grid.m2 = m2;
    const index_t nPatch = m1 * m2;
    grid.dofs.assign(nPatch, -1);

    index_t nFreeCount = 0;
    if (nInt == nPatch)
    {
        for (index_t loc = 0; loc < nPatch; ++loc)
            if (mapper.is_free(loc, patchIdx))
            {
                grid.dofs[loc] = mapper.index(loc, patchIdx);
                ++nFreeCount;
            }
    }
    else
    {
        const std::vector<index_t> intDofs = getInteriorDofs(tb);
        for (index_t loc = 0; loc < nInt; ++loc)
        {
            if (!mapper.is_free(loc, patchIdx))
                continue;
            const index_t tensorIdx = intDofs[loc];
            const index_t l1 = (tensorIdx % n1) - 2;
            const index_t l2 = (tensorIdx / n1) - 2;
            if (l1 >= 0 && l1 < m1 && l2 >= 0 && l2 < m2)
            {
                grid.dofs[l1 + m1 * l2] = mapper.index(loc, patchIdx);
                ++nFreeCount;
            }
        }
    }

    grid.hasFree = (nFreeCount > 0);
    grid.allFree = (nFreeCount == nPatch);
    return grid;
}

/// Cache key identifying a univariate B-spline basis (degree + knot sequence).
template <class T>
struct UnivariateBasisKey
{
    short_t degree;
    std::vector<T> knots;

    static UnivariateBasisKey fromBasis(const gsBSplineBasis<T> &b1d)
    {
        UnivariateBasisKey key;
        key.degree = b1d.degree();
        key.knots.assign(b1d.knots().begin(), b1d.knots().end());
        return key;
    }

    bool operator==(const UnivariateBasisKey &other) const
    {
        if (degree != other.degree || knots.size() != other.knots.size())
            return false;
        for (size_t i = 0; i < knots.size(); ++i)
        {
            const T scale = std::max(T(1), std::abs(knots[i]));
            if (std::abs(knots[i] - other.knots[i]) > T(1e-13) * scale)
                return false;
        }
        return true;
    }
};

/// Compute unique knots and minimum positive knot span hMin of a 1D B-spline basis.
template <class T>
inline T computeMinKnotSpan(const gsBSplineBasis<T> &b1d, std::vector<T> &uknots)
{
    uknots = b1d.knots().unique();
    T hMin = (uknots.size() >= 2) ? (uknots[1] - uknots[0]) : T(1);
    for (size_t k = 1; k + 1 < uknots.size(); ++k)
    {
        const T span = uknots[k + 1] - uknots[k];
        if (span > T(0) && span < hMin)
            hMin = span;
    }
    return (hMin > T(0)) ? hMin : T(1);
}

/// Assemble 1D clamped interior mass M0 (m x m, m = n - 4) exploiting matrix symmetry
/// (upper-triangle quadrature only) and using function values without derivatives.
template <class T>
void assemble1DClampedMass(const gsBSplineBasis<T> &b1d, gsSparseMatrix<T> &M0, T &hMin)
{
    const index_t m = std::max<index_t>(0, b1d.size() - 4);
    const short_t deg = b1d.degree();
    std::vector<T> uknots;
    hMin = computeMinKnotSpan(b1d, uknots);

    gsSparseEntries<T> seM0;
    seM0.reserve(m * (2 * deg + 1));

    gsGaussRule<T> quRule(deg + 1);
    gsMatrix<T> quNodes, ev;
    gsVector<T> quWeights;
    gsMatrix<index_t> actives;

    for (size_t k = 0; k + 1 < uknots.size(); ++k)
    {
        quRule.mapTo(uknots[k], uknots[k + 1], quNodes, quWeights);
        b1d.eval_into(quNodes, ev);
        b1d.active_into(quNodes.col(0), actives);

        const index_t nAct = actives.rows();
        const index_t nQ = quWeights.rows();
        for (index_t r = 0; r < nAct; ++r)
        {
            const index_t ir = actives(r, 0) - 2;
            if (ir < 0 || ir >= m)
                continue;
            for (index_t c = r; c < nAct; ++c)
            {
                const index_t ic = actives(c, 0) - 2;
                if (ic < 0 || ic >= m)
                    continue;
                T mVal = T(0);
                for (index_t q = 0; q < nQ; ++q)
                    mVal += quWeights(q, 0) * ev(r, q) * ev(c, q);
                seM0.add(ir, ic, mVal);
                if (c != r)
                    seM0.add(ic, ir, mVal);
            }
        }
    }

    M0.resize(m, m);
    M0.setFrom(seM0);
}

/// Univariate odd-derivative constrained subspace S_0 subset S^0 = S cap H_0^2(0,1) (Section 5.1).
template <class T>
struct UnivariateS0
{
    index_t n = 0;                            // full 1D B-spline dimension
    index_t m = 0;                            // clamped interior dimension n - 4
    index_t n0 = 0;                           // dim(S_0)
    index_t nPerp = 0;                        // dim(S_perp) = m - n0
    T hMin = T(1);
    T analyticSigma = T(2520);                // 2520 / hMin^4 (Lemma 3)
    StructuredNullspaceBasis<T> P0;           // m x n0 localized basis of S_0
    BandedSPDCholesky<T> cholM00;             // narrow-banded Cholesky of M_{00} = P_0^T M_0 P_0
};

/// Build the univariate S_0 basis P_0 and banded Cholesky factor of M_{00} = P_0^T M_0 P_0.
/// Optionally outputs the orthogonal complement P_perp (m x nPerp) when `PperpOut != nullptr`.
template <class T>
void buildUnivariateS0(const gsBSplineBasis<T> &b1d,
                       const gsSparseMatrix<T> &M0,
                       T hMin,
                       UnivariateS0<T> &out,
                       gsSparseMatrix<T> *PperpOut = nullptr)
{
    const short_t deg = b1d.degree();
    const index_t n = b1d.size();
    const index_t m = std::max<index_t>(0, n - 4);
    out.n = n;
    out.m = m;
    out.hMin = hMin;
    out.analyticSigma = T(2520) / (hMin * hMin * hMin * hMin);

    if (m <= 0)
    {
        out.n0 = out.nPerp = 0;
        if (PperpOut) PperpOut->resize(0, 0);
        return;
    }

    // Odd boundary derivatives inside S^0: r in {3, 5, ..., 2*ncTilde + 1} <= p - 2
    const index_t ncTilde = std::max<index_t>(0, (static_cast<index_t>(deg) - 3) / 2);
    if (ncTilde == 0)
    {
        // p = 3 and p = 4: R_p = {0, 1}, so S_0 = S^0 (zero constraints, zero SVD)
        out.n0 = m;
        out.nPerp = 0;
        out.P0.setIdentity(m);
        out.cholM00.compute(M0);
        if (PperpOut) PperpOut->resize(m, 0);
        return;
    }

    // Evaluate odd derivatives r = 3, 5, ..., rMax on hMin-scaled knots for high-p stability
    const index_t rMax = 2 * ncTilde + 1;
    const index_t kb = rMax - 1; // exact support width in S^0: {B_2, ..., B_{rMax}}

    const std::vector<T> uknots = b1d.knots().unique();
    const T uMin = uknots.front();
    std::vector<T> scaledKnots;
    scaledKnots.reserve(b1d.knots().size());
    for (typename gsKnotVector<T>::const_iterator it = b1d.knots().begin();
         it != b1d.knots().end(); ++it)
        scaledKnots.push_back((*it - uMin) / hMin);

    gsKnotVector<T> kvScaled(deg, scaledKnots.begin(), scaledKnots.end());
    gsBSplineBasis<T> bScaled(kvScaled);

    gsMatrix<T> endPts(1, 2);
    endPts(0, 0) = T(0);
    endPts(0, 1) = (uknots.back() - uMin) / hMin;
    std::vector<gsMatrix<T>> evEnd;
    gsMatrix<index_t> actEnd;
    bScaled.evalAllDers_into(endPts, static_cast<int>(rMax), evEnd);
    bScaled.active_into(endPts, actEnd);

    if (m >= 2 * kb)
    {
        gsMatrix<T> C_L(ncTilde, kb), C_R(ncTilde, kb);
        C_L.setZero();
        C_R.setZero();

        for (index_t l = 0; l < ncTilde; ++l)
        {
            const index_t der = 2 * l + 3;
            for (index_t r = 0; r < actEnd.rows(); ++r)
            {
                const index_t irL = actEnd(r, 0) - 2;
                if (irL >= 0 && irL < kb)
                    C_L(l, irL) = evEnd[der](r, 0);
                const index_t irR = actEnd(r, 1) - 2;
                if (irR >= m - kb && irR < m)
                    C_R(l, irR - (m - kb)) = evEnd[der](r, 1);
            }
            const T nL = C_L.row(l).norm();
            if (nL > T(0)) C_L.row(l) /= nL;
            const T nR = C_R.row(l).norm();
            if (nR > T(0)) C_R.row(l) /= nR;
        }

        const gsMatrix<T> V_L = C_L.jacobiSvd(gsEigen::ComputeFullV).matrixV();
        const gsMatrix<T> V_R = C_R.jacobiSvd(gsEigen::ComputeFullV).matrixV();
        const index_t kNull = kb - ncTilde;
        out.P0.setBlockDiag(m, kb, V_L.rightCols(kNull), V_R.rightCols(kNull));
        out.n0 = out.P0.cols();
        out.nPerp = 2 * ncTilde;

        if (PperpOut)
        {
            gsSparseEntries<T> sePerp;
            sePerp.reserve(2 * kb * ncTilde);
            for (index_t c = 0; c < ncTilde; ++c)
                for (index_t r = 0; r < kb; ++r)
                {
                    if (std::abs(V_L(r, c)) > T(1e-14))
                        sePerp.add(r, c, V_L(r, c));
                    if (std::abs(V_R(r, c)) > T(1e-14))
                        sePerp.add(m - kb + r, ncTilde + c, V_R(r, c));
                }
            PperpOut->resize(m, out.nPerp);
            PperpOut->setFrom(sePerp);
            PperpOut->makeCompressed();
        }
    }
    else
    {
        // Coarse-mesh fallback (m < 2 * kb)
        gsMatrix<T> C_raw(2 * ncTilde, m);
        C_raw.setZero();
        index_t nRows = 0;
        gsVector<T> rowVec(m);
        for (index_t l = 0; l < ncTilde; ++l)
        {
            const index_t der = 2 * l + 3;
            for (int side = 0; side < 2; ++side)
            {
                rowVec.setZero();
                for (index_t r = 0; r < actEnd.rows(); ++r)
                {
                    const index_t ir = actEnd(r, side) - 2;
                    if (ir >= 0 && ir < m)
                        rowVec(ir) = evEnd[der](r, side);
                }
                const T rn = rowVec.norm();
                if (rn > T(1e-14))
                    C_raw.row(nRows++) = (rowVec / rn).transpose();
            }
        }
        C_raw.conservativeResize(nRows, m);

        auto svd = C_raw.jacobiSvd(gsEigen::ComputeFullV);
        const gsVector<T> sv = svd.singularValues();
        index_t rk = 0;
        if (sv.size() > 0 && sv(0) > T(0))
            for (index_t i = 0; i < sv.size(); ++i)
                if (sv(i) > T(1e-10) * sv(0))
                    ++rk;

        out.n0 = m - rk;
        out.nPerp = rk;
        out.P0.setDense(svd.matrixV().rightCols(out.n0));
        if (PperpOut)
        {
            *PperpOut = svd.matrixV().leftCols(rk).sparseView(T(1), T(1e-14));
            PperpOut->makeCompressed();
        }
    }

    if (out.n0 > 0)
    {
        const gsSparseMatrix<T> P0_sp = out.P0.toSparseMatrix();
        const gsSparseMatrix<T> M00 = P0_sp.transpose() * M0 * P0_sp;
        out.cholM00.compute(M00);
    }
}

/// Apply single-block pure Kronecker mass inverse on S_0 x S_0 with zero heap allocations.
template <class T>
void applyUnscaledS00Mass(const UnivariateS0<T> &u1,
                          const UnivariateS0<T> &u2,
                          const gsMatrix<T> &R_mat,
                          gsMatrix<T> &E_mat,
                          gsMatrix<T> &T0,
                          gsMatrix<T> &W00,
                          gsMatrix<T> &U0)
{
    if (u1.n0 <= 0 || u2.n0 <= 0)
    {
        E_mat.setZero(u1.m, u2.m);
        return;
    }
    if (u1.P0.isIdentity() && u2.P0.isIdentity())
    {
        E_mat = R_mat;
        u1.cholM00.solveLeftInPlace(E_mat);
        u2.cholM00.solveRightInPlace(E_mat);
        return;
    }
    u1.P0.applyTransposeLeft(R_mat, T0);
    u2.P0.applyRight(T0, W00);
    u1.cholM00.solveLeftInPlace(W00);
    u2.cholM00.solveRightInPlace(W00);
    u1.P0.applyLeft(W00, U0);
    u2.P0.applyTransposeRight(U0, E_mat);
}

/// Summary of patch physical pullback metric sampled on an nSample x nSample midpoint grid.
template <class T>
struct PatchMetric
{
    T c1 = T(1);
    T c2 = T(1);
    T detMean = T(1);
    T cBarG = T(1);
};

/// Vectorized batch evaluation of patch Jacobian pullback metric coefficients.
template <class T>
PatchMetric<T> samplePatchMetric(const gsGeometry<T> &geo, int nSample = 4)
{
    const gsMatrix<T> pr = geo.parameterRange();
    const index_t nPts = nSample * nSample;
    gsMatrix<T> pts(2, nPts);
    index_t idx = 0;
    for (int sy = 0; sy < nSample; ++sy)
    {
        const T v = pr(1, 0) + (T(sy) + T(0.5)) / T(nSample) * (pr(1, 1) - pr(1, 0));
        for (int sx = 0; sx < nSample; ++sx)
        {
            pts(0, idx) = pr(0, 0) + (T(sx) + T(0.5)) / T(nSample) * (pr(0, 1) - pr(0, 0));
            pts(1, idx) = v;
            ++idx;
        }
    }

    gsMatrix<T> Jall;
    geo.jacobian_into(pts, Jall);

    T sumC1 = T(0), sumC2 = T(0), sumDet = T(0), maxBound = T(0);
    for (index_t k = 0; k < nPts; ++k)
    {
        const T j00 = Jall(0, 2 * k),     j01 = Jall(0, 2 * k + 1);
        const T j10 = Jall(1, 2 * k),     j11 = Jall(1, 2 * k + 1);
        const T g00 = j00 * j00 + j10 * j10;
        const T g01 = j00 * j01 + j10 * j11;
        const T g11 = j01 * j01 + j11 * j11;
        const T detG = std::max(g00 * g11 - g01 * g01, T(1e-30));
        const T absDetJ = std::sqrt(detG);
        const T invDetG = T(1) / detG;
        const T ginv11 = g11 * invDetG;
        const T ginv12 = -g01 * invDetG;
        const T ginv22 = g00 * invDetG;

        sumC1 += absDetJ * ginv11 * ginv11;
        sumC2 += absDetJ * ginv22 * ginv22;
        sumDet += absDetJ;
        maxBound = std::max(maxBound, absDetJ * (ginv11 * ginv11 + T(2) * ginv12 * ginv12 + ginv22 * ginv22));
    }

    PatchMetric<T> pm;
    const T invN = T(1) / T(nPts);
    pm.detMean = sumDet * invN;
    pm.cBarG = std::max(maxBound, T(1e-12));
    pm.c1 = std::max(sumC1 * invN, T(1e-12));
    pm.c2 = std::max(sumC2 * invN, T(1e-12));
    return pm;
}

/// Calibrate damping factor `safetyFactor / lambda_max(L^{-1} A_pp)` via single-SpMV
/// A_pp-inner-product power iteration with early relative convergence stopping.
template <class T, class ApplyOpFn>
T calibratePatchOperatorScale(const gsSparseMatrix<T> &A_pp,
                              const PatchInteriorGrid &grid,
                              ApplyOpFn &&applyOp,
                              T safetyFactor,
                              int maxIter = 20,
                              T relTol = T(1e-3))
{
    const index_t m1 = grid.m1, m2 = grid.m2;
    const index_t nPatch = m1 * m2;

    gsVector<T> v(nPatch);
    for (index_t i = 0; i < nPatch; ++i)
        v(i) = (grid.dofs[i] >= 0)
            ? (std::sin(T(i + 1) * T(1.37)) + T(0.5) * std::cos(T(i + 1) * T(0.23)))
            : T(0);

    gsVector<T> Av = A_pp * v;
    const T vAv = v.dot(Av);
    if (vAv <= T(1e-30))
        return T(1);

    const T invInit = T(1) / std::sqrt(vAv);
    v *= invInit;
    Av *= invInit;

    T lamMax = T(1), prevLam = T(0);
    gsMatrix<T> R_mat(m1, m2), E_mat(m1, m2);
    gsVector<T> z(nPatch), Az(nPatch);

    for (int iter = 0; iter < maxIter; ++iter)
    {
        std::copy(Av.data(), Av.data() + nPatch, R_mat.data());
        applyOp(R_mat, E_mat);
        std::copy(E_mat.data(), E_mat.data() + nPatch, z.data());
        if (!grid.allFree)
            for (index_t i = 0; i < nPatch; ++i)
                if (grid.dofs[i] < 0)
                    z(i) = T(0);

        const T zAv = z.dot(Av);
        if (zAv > T(0))
            lamMax = zAv;

        if (iter >= 4 && prevLam > T(0) && std::abs(lamMax - prevLam) <= relTol * lamMax)
            break;
        prevLam = lamMax;

        Az.noalias() = A_pp * z;
        const T zAz = z.dot(Az);
        if (zAz <= T(1e-30))
            break;
        const T invNorm = T(1) / std::sqrt(zAz);
        v.noalias() = invNorm * z;
        Av.noalias() = invNorm * Az;
    }

    return (lamMax > T(1e-12)) ? (safetyFactor / lamMax) : T(1);
}

/// Gather a patch interior's residual (rhs - A * x) into column-major R_mat (m1 x m2).
/// Requires compressed ColMajor symmetric A. When xIsZero == true, gathers rhs directly.
template <class T>
void gatherPatchResidual(const gsSparseMatrix<T> &A,
                         const PatchInteriorGrid &grid,
                         const gsMatrix<T> &rhs,
                         const gsMatrix<T> &x,
                         index_t col,
                         bool xIsZero,
                         gsMatrix<T> &R_mat)
{
    GISMO_ASSERT(xIsZero || A.isCompressed(), "gatherPatchResidual requires compressed A.");
    typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;

    const index_t nPatch = grid.m1 * grid.m2;
    const index_t nRows = rhs.rows();
    const T *rhsCol = rhs.data() + col * nRows;
    const T *xCol = x.data() + col * nRows;
    T *rPtr = R_mat.data();
    const index_t *dofs = grid.dofs.data();

    if (xIsZero)
    {
        if (grid.allFree)
            for (index_t i = 0; i < nPatch; ++i) rPtr[i] = rhsCol[dofs[i]];
        else
            for (index_t i = 0; i < nPatch; ++i) rPtr[i] = (dofs[i] >= 0) ? rhsCol[dofs[i]] : T(0);
        return;
    }

    const StorageIndex *outer = A.outerIndexPtr();
    const StorageIndex *inner = A.innerIndexPtr();
    const T *val = A.valuePtr();

    if (grid.allFree)
    {
        for (index_t i = 0; i < nPatch; ++i)
        {
            const index_t row = dofs[i];
            T acc = rhsCol[row];
            for (StorageIndex k = outer[row], end = outer[row + 1]; k < end; ++k)
                acc -= val[k] * xCol[inner[k]];
            rPtr[i] = acc;
        }
    }
    else
    {
        for (index_t i = 0; i < nPatch; ++i)
        {
            const index_t row = dofs[i];
            if (row < 0)
            {
                rPtr[i] = T(0);
                continue;
            }
            T acc = rhsCol[row];
            for (StorageIndex k = outer[row], end = outer[row + 1]; k < end; ++k)
                acc -= val[k] * xCol[inner[k]];
            rPtr[i] = acc;
        }
    }
}

/// Scatter a weighted patch correction x[dof] += weight * E_mat[i].
template <class T>
void scatterPatchCorrection(const PatchInteriorGrid &grid,
                            const gsMatrix<T> &E_mat,
                            T weight,
                            index_t col,
                            gsMatrix<T> &x)
{
    const index_t nPatch = grid.m1 * grid.m2;
    T *xCol = x.data() + col * x.rows();
    const T *ePtr = E_mat.data();
    const index_t *dofs = grid.dofs.data();

    if (grid.allFree)
    {
        if (weight == T(1))
            for (index_t i = 0; i < nPatch; ++i) xCol[dofs[i]] += ePtr[i];
        else
            for (index_t i = 0; i < nPatch; ++i) xCol[dofs[i]] += weight * ePtr[i];
    }
    else
    {
        for (index_t i = 0; i < nPatch; ++i)
            if (dofs[i] >= 0)
                xCol[dofs[i]] += weight * ePtr[i];
    }
}

/// Check whether distinct patch interior DOF sets have zero mutual coupling in compressed A.
template <class T>
bool arePatchInteriorsDecoupled(const gsSparseMatrix<T> &A,
                                const std::vector<const PatchInteriorGrid *> &grids)
{
    if (grids.size() <= 1)
        return true;

    GISMO_ASSERT(A.isCompressed(), "arePatchInteriorsDecoupled requires compressed A.");
    typedef typename gsSparseMatrix<T>::StorageIndex StorageIndex;

    std::vector<int> owner(A.rows(), -1);
    for (size_t p = 0; p < grids.size(); ++p)
        for (index_t dof : grids[p]->dofs)
            if (dof >= 0)
            {
                if (owner[dof] >= 0 && owner[dof] != static_cast<int>(p))
                    return false;
                owner[dof] = static_cast<int>(p);
            }

    const StorageIndex *outer = A.outerIndexPtr();
    const StorageIndex *inner = A.innerIndexPtr();
    for (size_t p = 0; p < grids.size(); ++p)
    {
        const int pid = static_cast<int>(p);
        for (index_t row : grids[p]->dofs)
        {
            if (row < 0)
                continue;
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

/// Thread-safe OpenMP / sequential patch dispatch shared across patch-based smoothers.
/// Caps threads by `min(omp_get_max_threads(), nPatches, maxWorkspaceThreads)` and only enables
/// threading when `totalInteriorDofs >= 4000` to avoid small-grid barrier overhead.
template <class Fn>
inline void forEachPatch(size_t nPatches,
                         bool decoupled,
                         index_t totalInteriorDofs,
                         size_t maxWorkspaceThreads,
                         bool reverse,
                         Fn &&fn)
{
    if (nPatches == 0)
        return;
#ifdef _OPENMP
    if (decoupled && nPatches > 1 && totalInteriorDofs >= 4000 && maxWorkspaceThreads > 1)
    {
        const int nThreads = std::min<int>(
            omp_get_max_threads(),
            static_cast<int>(std::min(nPatches, maxWorkspaceThreads)));
#pragma omp parallel for schedule(static) num_threads(nThreads)
        for (index_t p = 0; p < static_cast<index_t>(nPatches); ++p)
            fn(static_cast<size_t>(p), /*isFirstInSerial=*/true, static_cast<size_t>(omp_get_thread_num()));
        return;
    }
#else
    (void)totalInteriorDofs;
    (void)maxWorkspaceThreads;
#endif
    if (!reverse)
    {
        for (size_t p = 0; p < nPatches; ++p)
            fn(p, decoupled || p == 0, size_t(0));
    }
    else
    {
        for (size_t p = nPatches; p-- > 0;)
            fn(p, decoupled || p + 1 == nPatches, size_t(0));
    }
}

} // namespace internal

// ============================================================================
// Section 2: Public Skeleton Strip Collectors
// ============================================================================

/**
 * @brief Collect global free DOF indices on the AS-G1 interface/vertex skeleton
 *        augmented with a boundary strip of interior B-splines per patch side.
 *
 * @param r_p  Total B-spline strip index width per patch side:
 *             - r_p == -1 (default): exact boundary-supported B-spline strip
 *               r_d = max(4, p_d) covering {B_0, ..., B_{p_d - 1}} (Section 5.3).
 *             - r_p == -2: legacy p + 1 boundary strip.
 *             - r_p == -3: minimal constraint strip max(4, 2*floor((p_d-3)/2) + 2).
 *             - r_p == 2:  minimal spanning non-overlapping strip 2 + 2*floor((p_d-3)/2)
 *               (= 2 for p=3,4; 4 for p=5,6; 6 for p=7,8; covers S_perp so smoother is SPD).
 *             - r_p >= 3:  explicit custom strip width.
 */
template <class T>
std::vector<index_t> collectCoupledStripDofs(
    const gsMultiPatch<T> &mp,
    const gsMultiBasis<T> &dbasis,
    const std::vector<gsArgyrisEmbedding<T>> &argBasis,
    const gsDofMapper &mapper,
    index_t r_p = -1,
    bool includeOuterBoundaryRing = true)
{
    auto resolveStrip = [](short_t deg, index_t rp) -> index_t {
        const index_t ncTilde = std::max<index_t>(0, (static_cast<index_t>(deg) - 3) / 2);
        const index_t minSpanning = 2 + 2 * ncTilde;
        if (rp == 2)
            return minSpanning;
        if (rp > 2)
            return rp;
        if (rp == -2)
            return static_cast<index_t>(deg) + 1;
        if (rp == -3)
            return std::max<index_t>(4, minSpanning);
        return std::max<index_t>(4, static_cast<index_t>(deg));
    };

    const size_t nPatches = mp.nPatches();
    const index_t nFree = mapper.freeSize();
    std::vector<bool> inSkeleton(nFree, false);

    std::vector<bool> sideActive(nPatches * 5, includeOuterBoundaryRing);
    if (!includeOuterBoundaryRing)
    {
        for (auto it = mp.iBegin(); it != mp.iEnd(); ++it)
        {
            sideActive[static_cast<size_t>(it->first().patch)  * 5 + it->first().m_index]  = true;
            sideActive[static_cast<size_t>(it->second().patch) * 5 + it->second().m_index] = true;
        }
    }

    for (size_t p = 0; p < nPatches; ++p)
    {
        const index_t nInt = argBasis[p].sizes[0];
        const index_t nLocal = argBasis[p].matrix.cols();
        const gsTensorBSplineBasis<2, T> &tb =
            dynamic_cast<const gsTensorBSplineBasis<2, T> &>(dbasis[p]);
        const index_t n1 = tb.component(0).size();
        const index_t n2 = tb.component(1).size();
        const index_t r1 = resolveStrip(tb.degree(0), r_p);
        const index_t r2 = resolveStrip(tb.degree(1), r_p);

        const bool actW = sideActive[p * 5 + 1], actE = sideActive[p * 5 + 2];
        const bool actS = sideActive[p * 5 + 3], actN = sideActive[p * 5 + 4];

        if (nInt > 0 && (r1 > 2 || r2 > 2))
        {
            const internal::PatchInteriorGrid grid =
                internal::extractPatchInteriorGrid(tb, argBasis[p], mapper, p);
            for (index_t l2 = 0; l2 < grid.m2; ++l2)
            {
                const index_t i2 = l2 + 2;
                const bool inY = ((i2 < r2) && actS) || ((i2 >= n2 - r2) && actN);
                for (index_t l1 = 0; l1 < grid.m1; ++l1)
                {
                    const index_t g = grid.dofs[l1 + grid.m1 * l2];
                    if (g < 0)
                        continue;
                    const index_t i1 = l1 + 2;
                    if (inY || ((i1 < r1) && actW) || ((i1 >= n1 - r1) && actE))
                        inSkeleton[g] = true;
                }
            }
        }

        for (index_t loc = nInt; loc < nLocal; ++loc)
            if (mapper.is_free(loc, p))
                inSkeleton[mapper.index(loc, p)] = true;
    }

    std::vector<index_t> result;
    result.reserve(nFree / 4);
    for (index_t i = 0; i < nFree; ++i)
        if (inSkeleton[i])
            result.push_back(i);
    return result;
}

// ============================================================================
// Section 3: Production SCMS & Hybrid Point Gauss-Seidel Smoother
// ============================================================================

/**
 * @brief O(p N_h) h- and p-robust Subspace-Corrected Mass Smoother (SCMS) + Sparse
 *        Skeleton Schwarz Smoother for multi-patch AS-G1 biharmonic discretizations (Section 5).
 *
 * Patch interior: single pure Kronecker mass block on S_0 x S_0 where
 *   S_0 = { s in S_{p,p-2,h}(0,1) : s^{(r)}(0) = s^{(r)}(1) = 0, r in R_p },
 *   R_p = {0} U { 2*l + 1 : 2*l + 1 <= p - 2 }.
 *   - p = 3, 4 : S_0 = S^0 (P_0 = I, zero constraints/SVDs).
 *   - p >= 5   : n_c_tilde = floor((p-3)/2) odd derivatives on k_b = 2*n_c_tilde B-splines/end.
 *
 * Modes:
 *   - Multiplicative (additive = false):
 *       step : [fwd Point GS ->] patch S_00 mass -> sparse skeleton Cholesky
 *       stepT: sparse skeleton Cholesky -> patch S_00 mass [-> bwd Point GS]
 *   - Hybrid (usePointGS = true): wraps SCMS + skeleton in fast branchless Point GS sweeps.
 *   - Additive (additive = true, Theorem 5 / Eq. (61)):
 *       x <- x + 0.5 * (sum_i scale_i I_{00}^{(i)} (M_{00}^{(i)})^{-1} (I_{00}^{(i)})^T r
 *                       + I_skel A_skel^{-1} I_skel^T r).
 */
template <class T>
class gsAsG1ScmsSmootherOp GISMO_FINAL : public gsPreconditionerOp<T>
{
public:
    typedef memory::shared_ptr<gsAsG1ScmsSmootherOp> Ptr;
    typedef memory::unique_ptr<gsAsG1ScmsSmootherOp> uPtr;
    typedef gsPreconditionerOp<T> Base;

    gsAsG1ScmsSmootherOp(const gsSparseMatrix<T> &mat,
                         const gsMultiPatch<T> &mp,
                         const gsMultiBasis<T> &dbasis,
                         const std::vector<gsArgyrisEmbedding<T>> &argBasis,
                         const gsDofMapper &mapper,
                         T beta = T(0),
                         index_t r_p = -1,
                         bool additive = false,
                         bool calibrateByPowerMethod = true,
                         bool includeOuterBoundaryRing = true,
                         bool usePointGS = false,
                         T multSafetyFactor = T(1.50))
        : m_matHolder(mat),
          m_additive(additive),
          m_usePointGS(usePointGS)
    {
        const gsSparseMatrix<T> &A = m_matHolder.mat();

        if (m_usePointGS)
            m_pgs.init(A);

        std::vector<index_t> globToLoc(A.rows(), -1);

        // 1. Setup sparse boundary-strip skeleton Cholesky solver
        const std::vector<index_t> skelDofs = collectCoupledStripDofs(
            mp, dbasis, argBasis, mapper, r_p, includeOuterBoundaryRing);
        m_skeleton.init(A, skelDofs, globToLoc, 32);

        // 2. Setup O(p N_h^{(i)}) pure Kronecker mass smoother on each patch interior S_0 x S_0
        std::vector<std::pair<internal::UnivariateBasisKey<T>, std::shared_ptr<UnivariateS0>>> uCache;
        auto getUnivariateS0 = [&](const gsBSplineBasis<T> &b1d) -> std::shared_ptr<UnivariateS0> {
            const auto key = internal::UnivariateBasisKey<T>::fromBasis(b1d);
            for (const auto &entry : uCache)
                if (entry.first == key)
                    return entry.second;

            auto u = std::make_shared<UnivariateS0>();
            gsSparseMatrix<T> M0;
            T hMin = T(1);
            internal::assemble1DClampedMass(b1d, M0, hMin);
            internal::buildUnivariateS0(b1d, M0, hMin, *u);
            uCache.emplace_back(key, u);
            return u;
        };

        m_patches.reserve(mp.nPatches());
        m_totalInteriorDofs = 0;
        const T safetyFactor = m_additive ? T(0.92) : multSafetyFactor;

        for (size_t p = 0; p < mp.nPatches(); ++p)
        {
            const gsTensorBSplineBasis<2, T> &tb =
                dynamic_cast<const gsTensorBSplineBasis<2, T> &>(dbasis[p]);
            PatchS00 scms;
            scms.grid = internal::extractPatchInteriorGrid(tb, argBasis[p], mapper, p);
            if (!scms.grid.hasFree)
                continue;

            scms.u1 = getUnivariateS0(tb.component(0));
            scms.u2 = getUnivariateS0(tb.component(1));
            m_totalInteriorDofs += scms.grid.m1 * scms.grid.m2;

            if (scms.u1->n0 > 0 && scms.u2->n0 > 0)
            {
                if (calibrateByPowerMethod)
                {
                    const gsSparseMatrix<T> A_pp =
                        internal::extractSymmetricSubmatrix(A, scms.grid.dofs, globToLoc, 25);
                    Workspace ws;
                    scms.scale = internal::calibratePatchOperatorScale(
                        A_pp, scms.grid,
                        [&](const gsMatrix<T> &R, gsMatrix<T> &E) {
                            internal::applyUnscaledS00Mass(*scms.u1, *scms.u2, R, E, ws.T0, ws.W00, ws.U0);
                        },
                        safetyFactor, /*maxIter=*/20);
                }
                else
                {
                    // Exact analytical bound from Section 5.3 / Eq. (58)
                    const internal::PatchMetric<T> pm = internal::samplePatchMetric(mp.patch(p), 4);
                    const T sigma12 = T(2) * (scms.u1->analyticSigma + scms.u2->analyticSigma);
                    const T denom = pm.cBarG * sigma12 + beta * pm.detMean;
                    scms.scale = (denom > T(0)) ? (T(1) / denom) : T(1);
                }
            }
            else
            {
                scms.scale = T(0);
            }

            m_patches.push_back(std::move(scms));
        }

        std::vector<const internal::PatchInteriorGrid *> gridPtrs;
        gridPtrs.reserve(m_patches.size());
        for (const auto &scms : m_patches)
            gridPtrs.push_back(&scms.grid);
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
        return uPtr(new gsAsG1ScmsSmootherOp(std::forward<Args>(args)...));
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

        m_skeleton.relax(A, rhs, x);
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
        m_skeleton.relax(A, rhs, x, xZero0);

        const bool xZeroPatch = xZero0 && m_skeleton.empty();
        internal::forEachPatch(
            m_patches.size(), m_patchesDecoupled, m_totalInteriorDofs, m_workspaces.size(), true,
            [&](size_t p, bool first, size_t tid) { applyPatch(p, rhs, x, xZeroPatch && first, T(1), tid); });

        if (m_usePointGS)
            m_pgs.stepBackward(A, rhs, x, false);
    }

    typename gsLinearOperator<T>::Ptr underlyingOp() const override
    {
        return makeMatrixOp(m_matHolder.mat());
    }
    index_t rows() const override { return m_matHolder.mat().rows(); }
    index_t cols() const override { return m_matHolder.mat().cols(); }

private:
    typedef internal::UnivariateS0<T> UnivariateS0;

    struct PatchS00
    {
        internal::PatchInteriorGrid grid;
        std::shared_ptr<UnivariateS0> u1, u2;
        T scale = T(1);
    };

    struct Workspace
    {
        gsMatrix<T> R_mat, E_mat, T0, W00, U0;
    };

    void applyPatch(size_t pIdx,
                    const gsMatrix<T> &src,
                    gsMatrix<T> &x,
                    bool xIsZero,
                    T weightScale,
                    size_t tid) const
    {
        const PatchS00 &scms = m_patches[pIdx];
        if (scms.scale == T(0))
            return;
        Workspace &ws = m_workspaces[tid];
        const gsSparseMatrix<T> &A = m_matHolder.mat();
        ws.R_mat.resize(scms.grid.m1, scms.grid.m2);
        ws.E_mat.resize(scms.grid.m1, scms.grid.m2);
        const T w = weightScale * scms.scale;

        for (index_t col = 0; col < src.cols(); ++col)
        {
            internal::gatherPatchResidual(A, scms.grid, src, x, col, xIsZero, ws.R_mat);
            internal::applyUnscaledS00Mass(*scms.u1, *scms.u2, ws.R_mat, ws.E_mat, ws.T0, ws.W00, ws.U0);
            internal::scatterPatchCorrection(scms.grid, ws.E_mat, w, col, x);
        }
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

        m_skeleton.applyAdditive(r, x, T(0.5));
    }

    internal::CompressedMatrixHolder<T> m_matHolder;
    bool m_additive;
    bool m_usePointGS;
    bool m_patchesDecoupled = true;
    index_t m_totalInteriorDofs = 0;
    internal::PointGaussSeidelSmoother<T> m_pgs;
    internal::SubspaceCholeskyBlock<T> m_skeleton;
    std::vector<PatchS00> m_patches;
    mutable std::vector<Workspace> m_workspaces;
    mutable gsMatrix<T> m_resBuf;
};

} // namespace gismo
