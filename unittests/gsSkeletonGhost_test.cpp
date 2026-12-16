/** @file gsSkeletonGhost_test.cpp

    @brief Tests for skeleton/ghost face iteration.

    Covers the skeleton and ghost face sets of tensor domains and the guards that
    reject domains without a skeleton concept.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
*/

#include "gismo_unittest.h"

using namespace gismo;

SUITE(gsSkeletonGhost_test)
{

// Tensor grids: closed-form counts and per-face invariants
TEST(Skeleton_UntrimmedCount_2D)
{
    gsKnotVector<real_t> kvx(0.0, 1.0, 3, 2);   // 4 elements, h = 0.25
    gsKnotVector<real_t> kvy(0.0, 1.0, 2, 2);   // 3 elements, h = 1/3
    gsTensorBSplineBasis<2,real_t> tbs(kvx, kvy);
    gsDomain<real_t>::Ptr dom = tbs.domain();   // non-owning: tbs must outlive dom

    CHECK_EQUAL((size_t)17, dom->numSkeletonFaces());   // (N-1)*M + N*(M-1) = 9 + 8

    gsDomain<real_t>::iterator endIt = dom->endSkeleton();
    size_t visited = 0;
    real_t total = 0.0;
    index_t prevDir = 0;
    size_t first = 0, second = 0;
    for (gsDomain<real_t>::iterator it = dom->beginSkeleton(); it < endIt; ++it)
    {
        // Element ids and signs live on the face iterator behind the wrapper.
        const gsDomainFaceIterator<real_t> & f =
            static_cast<const gsDomainFaceIterator<real_t>&>(*it);
        if (0 == visited) first = f.leftElementId();
        if (1 == visited) second = f.leftElementId();
        ++visited;

        // (d-1)-measure of the face: the product of the extents in every
        // direction except the face normal, in which the box is degenerate.
        const index_t dir = it.side().direction();
        const gsVector<real_t> lc = it.lowerCorner();
        const gsVector<real_t> uc = it.upperCorner();
        real_t faceMeasure = 1.0;
        for (index_t j = 0; j != lc.rows(); ++j)
            if (j != dir) faceMeasure *= uc[j] - lc[j];
        total += faceMeasure;

        CHECK(dir >= prevDir);
        prevDir = dir;

        CHECK_CLOSE(0.0, (it.upperCorner()-it.lowerCorner())[dir], 1e-14);
        CHECK(it.side().parameter());

        const real_t hExpect = (0==dir) ? 0.25 : 1.0/3.0;
        CHECK_CLOSE(hExpect, it.getPerpendicularCellSize(), 1e-12);
        CHECK_CLOSE(hExpect, it.getPerpendicularCellSizeRight(), 1e-12);

        const size_t strideExpect = (0==dir) ? 1 : 4;
        CHECK_EQUAL(strideExpect, f.rightElementId() - f.leftElementId());

        CHECK_EQUAL(-1, f.leftSign());
        CHECK_EQUAL(-1, f.rightSign());
    }
    CHECK_EQUAL((size_t)17, visited);
    CHECK_CLOSE(5.0, total, 1e-12);          // 9*(1/3) + 8*(1/4)
    CHECK_EQUAL((size_t)0, first);
    CHECK_EQUAL((size_t)1, second);          // component 0 fastest, not the transposed 0,4

    CHECK_EQUAL((size_t)0, dom->numGhostFaces());
    gsDomain<real_t>::iterator endGhost = dom->endGhost();
    size_t nGhost = 0;
    for (gsDomain<real_t>::iterator it = dom->beginGhost(); it < endGhost; ++it) ++nGhost;
    CHECK_EQUAL((size_t)0, nGhost);
}

TEST(Skeleton_UntrimmedCount_3D)
{
    // On a uniform N^3 grid (N = 3) the skeleton has a closed-form size and
    // every face has known invariants: faces come direction by direction, the
    // box is degenerate in the normal direction, both adjacent cells have size
    // h = 1/N, the neighbour ids differ by N^dir, the signs are interior, and
    // the total area is 6 (54 faces of area h^2). An untrimmed domain has no
    // cut cells, hence no ghost faces. All expected values follow from the grid.
    gsKnotVector<real_t> kv(0.0, 1.0, 2, 2);    // 3 elements per direction, h = 1/3
    gsTensorBSplineBasis<3,real_t> tbs(kv, kv, kv);
    gsDomain<real_t>::Ptr dom = tbs.domain();

    CHECK_EQUAL((size_t)54, dom->numSkeletonFaces());   // d*N^(d-1)*(N-1) = 3*9*2

    gsDomain<real_t>::iterator endIt = dom->endSkeleton();
    size_t visited = 0;
    real_t total = 0.0;
    index_t prevDir = 0;
    const real_t h = 1.0/3.0;
    for (gsDomain<real_t>::iterator it = dom->beginSkeleton(); it < endIt; ++it)
    {
        const gsDomainFaceIterator<real_t> & f =
            static_cast<const gsDomainFaceIterator<real_t>&>(*it);
        ++visited;

        // (d-1)-measure of the face: the product of the extents in every
        // direction except the face normal, in which the box is degenerate.
        const index_t dir = it.side().direction();
        const gsVector<real_t> lc = it.lowerCorner();
        const gsVector<real_t> uc = it.upperCorner();
        real_t faceMeasure = 1.0;
        for (index_t j = 0; j != lc.rows(); ++j)
            if (j != dir) faceMeasure *= uc[j] - lc[j];
        total += faceMeasure;

        CHECK(dir >= prevDir);
        prevDir = dir;

        // Both corners read the same break in the normal direction, so the
        // extent is exactly 0 and 1e-14 is only a safety margin.
        CHECK_CLOSE(0.0, (it.upperCorner()-it.lowerCorner())[dir], 1e-14);
        CHECK(it.side().parameter());
        // Each cell size is a difference of two knots k/3: round-off O(eps),
        // so 1e-12 is a loose bound.
        CHECK_CLOSE(h, it.getPerpendicularCellSize(), 1e-12);
        CHECK_CLOSE(h, it.getPerpendicularCellSizeRight(), 1e-12);

        const size_t strideExpect = (0==dir) ? 1 : ((1==dir) ? 3 : 9);
        CHECK_EQUAL(strideExpect, f.rightElementId() - f.leftElementId());

        CHECK_EQUAL(-1, f.leftSign());
        CHECK_EQUAL(-1, f.rightSign());
    }
    CHECK_EQUAL((size_t)54, visited);
    CHECK_CLOSE(6.0, total, 1e-12);          // 54 * (1/3)^2; summing 54 terms gives round-off O(54*eps), far below 1e-12

    CHECK_EQUAL((size_t)0, dom->numGhostFaces());
}

TEST(BaseDomain_NoSkeletonConcept_Throws)
{
    // Skeleton and ghost faces exist only on tensor domains of dimension >= 2;
    // the hierarchical and the 1D knot-vector domains inherit the throwing base.
    gsKnotVector<real_t> kv2(0,1,3,3);
    gsTensorBSplineBasis<2,real_t> tb(kv2,kv2);
    gsTHBSplineBasis<2,real_t> thb(tb);
    gsDomain<real_t>::Ptr hd = thb.domain();
    const gsHDomain<2,real_t> * hdp = dynamic_cast<const gsHDomain<2,real_t>*>(hd.get());
    CHECK(nullptr != hdp);

    gsKnotVector<real_t> kv(0,1,3,2);
    gsBSplineBasis<real_t> b1(kv);
    gsDomain<real_t>::Ptr kd = b1.domain();
    CHECK(nullptr != dynamic_cast<const gsKnotVector<real_t>*>(kd.get()));

    CHECK_THROW(hd->numSkeletonFaces(), std::runtime_error);
    CHECK_THROW(hd->numGhostFaces(), std::runtime_error);
    CHECK_THROW(kd->numSkeletonFaces(), std::runtime_error);
    CHECK_THROW(kd->numGhostFaces(), std::runtime_error);
}

} // SUITE(gsSkeletonGhost_test)
