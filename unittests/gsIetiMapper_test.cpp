/** @file gsIetiMapper_test.cpp

    @brief Tests for the patch list of gsIetiMapper

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): R. Goswami
*/

#include "gismo_unittest.h"
#include <gsAssembler/gsDofMapperCreator.h>

#include <sstream>

using namespace gismo;

namespace
{

// 2x2 bilinear squares. Patch 0 is the lower left, then up, then the next
// column: 0 and 3 share no edge, 1 and 2 are the other diagonal.
typedef gsSparseMatrix<real_t, RowMajor> JumpMatrix;

struct MuteOutput
{
    MuteOutput() : m_cerr(std::cerr.rdbuf(m_sink.rdbuf()))
    { UnitTest::deactivate_output(); }
    ~MuteOutput()
    { UnitTest::reactivate_output(); std::cerr.rdbuf(m_cerr); }
private:
    std::ostringstream m_sink;
    std::streambuf * m_cerr;
};

void initMapper(gsIetiMapper<real_t>& mapper, const gsMultiBasis<real_t>& mb,
                const gsDofMapper& dm)
{
    gsMatrix<real_t> fixed(dm.boundarySize(), 1);
    fixed.setZero();
    mapper.init(mb, dm, fixed);
}

template<class Mat>
bool sameEntries(const Mat& A, const Mat& B)
{
    if (A.rows() != B.rows() || A.cols() != B.cols() || A.nonZeros() != B.nonZeros())
        return false;
    for (index_t o=0; o<A.outerSize(); ++o)
    {
        typename Mat::InnerIterator ia(A, o), ib(B, o);
        for (; ia && ib; ++ia, ++ib)
            if (ia.row()!=ib.row() || ia.col()!=ib.col() || ia.value()!=ib.value())
                return false;
        if (static_cast<bool>(ia) || static_cast<bool>(ib))
            return false;
    }
    return true;
}

bool sameVector(const gsSparseVector<real_t>& A, const gsSparseVector<real_t>& B)
{
    if (A.size()!=B.size() || A.nonZeros()!=B.nonZeros())
        return false;
    gsSparseVector<real_t>::InnerIterator ia(A), ib(B);
    for (; ia && ib; ++ia, ++ib)
        if (ia.index()!=ib.index() || ia.value()!=ib.value())
            return false;
    return !ia && !ib;
}

void addJump(gsIetiSystem<real_t>& system, JumpMatrix jump)
{
    const index_t n = jump.cols();
    gsSparseMatrix<real_t> A(n, n);
    A.setIdentity();
    gsMatrix<real_t> rhs(n, 1);
    rhs.setZero();
    system.addSubdomain(jump.moveToPtr(), makeMatrixOp(A.moveToPtr()), give(rhs));
}

void addJump(gsScaledDirichletPrec<real_t>& prec, JumpMatrix jump)
{
    const index_t n = jump.cols();
    gsSparseMatrix<real_t> S(n, n);
    S.setIdentity();
    prec.addSubdomain(jump.moveToPtr(), makeMatrixOp(S.moveToPtr()));
}

void addPrimalJump(gsPrimalSystem<real_t>& primal, const JumpMatrix& jump)
{
    const index_t n = jump.cols();
    gsSparseMatrix<real_t> A(n, n);
    A.setIdentity();
    gsMatrix<real_t> rhs(n, 1);
    rhs.setZero();
    gsSparseMatrix<real_t> basis(n, primal.nPrimalDofs());
    primal.addContribution(jump, A, rhs, give(basis));
}

} // namespace

SUITE(gsIetiMapper_test)
{

// A subset stores the full jump matrix on the listed patches and a matrix
// with no rows on the others. The multiplier count is the count of the full
// problem, also when the first patch is outside the list. Edge averages use
// the same primal numbering. An index outside the patch range throws, and a
// zero-row jump matrix is rejected by gsIetiSystem, gsScaledDirichletPrec
// and gsPrimalSystem.
TEST(patch_subset)
{
    gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 2, 1.0);
    gsMultiBasis<real_t> mb(mp);
    const gsDofMapper dm = createMapper(mb, 1, true, true);
    const index_t nPatches = static_cast<index_t>(mp.nPatches());
    CHECK_EQUAL(4, nPatches);

    const std::vector<index_t> subset = {1, 2};
    std::vector<char> kept(nPatches, 0);
    for (size_t i=0; i<subset.size(); ++i)
        kept[subset[i]] = 1;

    gsIetiMapper<real_t> full, sub;
    initMapper(full, mb, dm);
    initMapper(sub, mb, dm);
    full.interfaceAveragesAsPrimals(mp, 1);
    sub.interfaceAveragesAsPrimals(mp, 1, subset);
    full.computeJumpMatrices(true, false);
    sub.computeJumpMatrices(true, false, subset);

    CHECK(full.nLagrangeMultipliers() > 0);
    CHECK_EQUAL(full.nLagrangeMultipliers(), sub.nLagrangeMultipliers());
    CHECK(sub.nLagrangeMultipliers() != sub.jumpMatrix(0).rows());
    CHECK(full.nPrimalDofs() > 0);
    CHECK_EQUAL(full.nPrimalDofs(), sub.nPrimalDofs());

    for (index_t k=0; k<nPatches; ++k)
    {
        CHECK_EQUAL(full.jumpMatrix(k).cols(), sub.jumpMatrix(k).cols());
        CHECK_EQUAL(sub.dofMapperLocal(k).freeSize(), sub.jumpMatrix(k).cols());
        if (kept[k])
        {
            CHECK(sub.jumpMatrix(k).rows() > 0);
            CHECK(sameEntries(full.jumpMatrix(k), sub.jumpMatrix(k)));
            CHECK(full.primalDofIndices(k) == sub.primalDofIndices(k));
            CHECK(!sub.primalDofIndices(k).empty());
            CHECK_EQUAL(full.primalConstraints(k).size(), sub.primalConstraints(k).size());
            for (size_t c=0; c<sub.primalConstraints(k).size(); ++c)
                CHECK(sameVector(full.primalConstraints(k)[c], sub.primalConstraints(k)[c]));
        }
        else
        {
            CHECK_EQUAL(0, sub.jumpMatrix(k).rows());
            CHECK(sub.primalConstraints(k).empty());
            CHECK(sub.primalDofIndices(k).empty());
            CHECK(!full.primalDofIndices(k).empty());
        }
    }

    gsIetiSystem<real_t> system;
    addJump(system, sub.jumpMatrix(1));
    gsScaledDirichletPrec<real_t> prec;
    addJump(prec, sub.jumpMatrix(1));
    gsPrimalSystem<real_t> primal(sub.nPrimalDofs());
    addPrimalJump(primal, sub.jumpMatrix(1));
    gsPrimalSystem<real_t> primalZero(0);
    addPrimalJump(primalZero, sub.jumpMatrix(0));
    {
        MuteOutput mute;
        CHECK_THROW(addJump(system, sub.jumpMatrix(0)), std::runtime_error);
        CHECK_THROW(addJump(prec, sub.jumpMatrix(0)), std::runtime_error);
        CHECK_THROW(addPrimalJump(primal, sub.jumpMatrix(0)), std::runtime_error);
        CHECK_THROW(addPrimalJump(primalZero, sub.jumpMatrix(1)), std::runtime_error);
    }

    const std::vector<index_t> negative(1, -1);
    const std::vector<index_t> past(1, nPatches);
    {
        MuteOutput mute;
        gsIetiMapper<real_t> mapper;
        initMapper(mapper, mb, dm);
        CHECK_THROW(mapper.computeJumpMatrices(true, false, negative), std::runtime_error);
        initMapper(mapper, mb, dm);
        CHECK_THROW(mapper.computeJumpMatrices(true, false, past), std::runtime_error);
        initMapper(mapper, mb, dm);
        CHECK_THROW(mapper.interfaceAveragesAsPrimals(mp, 1, negative), std::runtime_error);
        initMapper(mapper, mb, dm);
        CHECK_THROW(mapper.interfaceAveragesAsPrimals(mp, 1, past), std::runtime_error);
    }
}

} // SUITE(gsIetiMapper_test)
