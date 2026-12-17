/** @file gsHTensorLevelRefine_test.cpp

    @brief Tests level-based refine/unrefine for hierarchical tensor bases.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H. Verhelst
**/

#include "gismo_unittest.h"

using namespace gismo;

namespace {

gsTHBSplineBasis<2> makeBasis()
{
    gsKnotVector<> kv(0, 1, 3, 3); // degree 2, 3 interior knots
    gsTensorBSplineBasis<2> tens(kv, kv);
    return gsTHBSplineBasis<2>(tens);
}

index_t minLeafLevel(const gsHTensorBasis<2> & basis)
{
    index_t minLvl = basis.maxLevel();
    for (auto leafIt = basis.tree().beginLeafIterator(); leafIt.good(); leafIt.next())
        minLvl = math::min(minLvl, static_cast<index_t>(leafIt.level()));
    return minLvl;
}

index_t maxLeafLevel(const gsHTensorBasis<2> & basis)
{
    index_t maxLvl = 0;
    for (auto leafIt = basis.tree().beginLeafIterator(); leafIt.good(); leafIt.next())
        maxLvl = math::max(maxLvl, static_cast<index_t>(leafIt.level()));
    return maxLvl;
}

} // namespace

SUITE(gsHTensorLevelRefine_test)
{
    TEST(refineToLevel_raises_coarse_leaves)
    {
        gsTHBSplineBasis<2> basis = makeBasis();
        CHECK_EQUAL(0, maxLeafLevel(basis));

        basis.refineToLevel(2);
        CHECK(minLeafLevel(basis) >= 2);
        CHECK(maxLeafLevel(basis) >= 2);
        CHECK(basis.size() > 0);
    }

    TEST(unrefineToLevel_lowers_fine_leaves)
    {
        gsTHBSplineBasis<2> basis = makeBasis();
        basis.refineToLevel(2);
        CHECK(maxLeafLevel(basis) >= 2);

        basis.unrefineToLevel(1);
        CHECK(maxLeafLevel(basis) <= 1);
        CHECK(basis.size() > 0);
    }

    TEST(refineCoarsest_and_unrefineFinest)
    {
        gsTHBSplineBasis<2> basis = makeBasis();
        const index_t size0 = basis.size();

        basis.refineCoarsestLevel();
        CHECK(maxLeafLevel(basis) >= 1);
        CHECK(basis.size() > size0);

        basis.unrefineFinestLevel();
        CHECK(maxLeafLevel(basis) == 0);
    }

    TEST(refineToLevel_withTransfer_dimensions)
    {
        gsTHBSplineBasis<2> basis = makeBasis();
        const index_t nCoarse = basis.size();

        gsSparseMatrix<real_t, RowMajor> transfer;
        basis.refineToLevel_withTransfer(1, transfer);

        CHECK_EQUAL(nCoarse, transfer.cols());
        CHECK_EQUAL(basis.size(), transfer.rows());
        CHECK(transfer.nonZeros() > 0);
    }

    TEST(unrefineToLevel_withTransfer_dimensions)
    {
        gsTHBSplineBasis<2> basis = makeBasis();
        basis.refineToLevel(2);
        const index_t nFine = basis.size();

        gsSparseMatrix<real_t, RowMajor> transfer;
        basis.unrefineToLevel_withTransfer(1, transfer);

        CHECK_EQUAL(basis.size(), transfer.cols());
        CHECK_EQUAL(nFine, transfer.rows());
        CHECK(transfer.nonZeros() > 0);
    }

    TEST(refineToLevel_withCoefs_preserves_geometry)
    {
        gsTHBSplineBasis<2> basis = makeBasis();
        gsMatrix<> coefs = gsMatrix<>::Random(basis.size(), 2);

        gsTHBSpline<2> geom(basis, coefs);
        gsMatrix<> pts(2, 5);
        pts << 0.1, 0.3, 0.5, 0.7, 0.9,
               0.2, 0.4, 0.6, 0.8, 0.1;
        gsMatrix<> vals0;
        geom.eval_into(pts, vals0);

        gsTHBSplineBasis<2> basisRef = basis;
        gsMatrix<> coefsRef = coefs;
        basisRef.refineToLevel_withCoefs(1, coefsRef);
        gsTHBSpline<2> geomRef(basisRef, coefsRef);
        gsMatrix<> vals1;
        geomRef.eval_into(pts, vals1);

        CHECK((vals0 - vals1).array().abs().maxCoeff() < 1e-10);
    }

    // Refining boxes of a geometry on two levels, as an adaptive loop does:
    // the coefficients are transferred and the geometry stays the same. In a
    // build with extra instances (e.g. gsAutoDiff) this failed with
    // std::bad_alloc while lvl_coef was not a template.
    TEST(refineElements_withCoefs_preserves_geometry)
    {
        gsTHBSplineBasis<2> basis = makeBasis();
        gsMatrix<> coefs = gsMatrix<>::Random(basis.size(), 2);

        gsTHBSpline<2> geom(basis, coefs);
        gsMatrix<> pts(2, 5);
        pts << 0.1, 0.3, 0.5, 0.7, 0.9,
               0.2, 0.4, 0.6, 0.8, 0.1;
        gsMatrix<> vals0;
        geom.eval_into(pts, vals0);

        std::vector<index_t> boxes(5);
        boxes[0] = 1; boxes[1] = 0; boxes[2] = 0; boxes[3] = 4; boxes[4] = 4;
        geom.refineElements(boxes);
        boxes[0] = 2; boxes[1] = 0; boxes[2] = 0; boxes[3] = 4; boxes[4] = 4;
        geom.refineElements(boxes);
        CHECK_EQUAL(2, (index_t)geom.basis().maxLevel());

        gsMatrix<> vals1;
        geom.eval_into(pts, vals1);
        CHECK((vals0 - vals1).array().abs().maxCoeff() < 1e-10);
    }

    // Property: a copy of a THB volume or boundary iterator visits the same
    // remaining elements (lower corner and patch index) as a fresh sweep, both
    // when the original walks on and is destroyed (part A) and when the
    // original stays alive and moves into another leaf (part B). Part B fails
    // on every run for a copy whose mesh-line iterators point into the
    // original's break storage: the original's move into a leaf with no more
    // breaks overwrites that storage in place, so the copy reads the new
    // leaf's knots. Each part runs for the volume sweep (case 0) and for one
    // boundary side (case 1).
    // Expected values: the reference sweeps, made by operator++ only. The
    // expected patch index 1 in part A comes from mb.domain(), a
    // gsCompositeDomain whose constructor tags piece i with patch index i;
    // subdomain(1) is piece 1.
    // Tolerance 1e-14: both corners are knot values read from the same knot
    // vectors, hence equal exactly; a wrong element differs by at least the
    // smallest element width (1/4 in part A, 1/8 in part B), so the tolerance
    // only separates the two.
    TEST(hdomain_iterator_copies)
    {
        // Part A: two THB patches side by side; patch 1 is refined along its
        // west side. Copy partway through the sweep of patch 1, destroy the
        // original after it has walked to the end.
        gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1, 1.0);
        gsMultiBasis<real_t> mbT(mp);
        mbT.degreeElevate(1);
        mbT.uniformRefine(1);
        gsMultiBasis<real_t> mb;
        for (size_t p = 0; p != mbT.nBases(); ++p)
            mb.addBasis(new gsTHBSplineBasis<2, real_t>(
                static_cast<const gsTensorBSplineBasis<2, real_t> &>(mbT.basis(p))));
        mb.setTopology(mp.topology());
        std::vector<index_t> boxA = {1, 0, 0, 2, 4};
        mb.basis(1).refineElements(boxA);
        typename gsDomain<real_t>::Ptr sub = mb.domain()->subdomain(1);

        for (index_t c = 0; c != 2; ++c)
        {
            gsDomainIteratorWrapper<real_t> it  = (0 == c ? sub->beginAll() : sub->beginBdr(boundary::west));
            const gsDomainIteratorWrapper<real_t> end = (0 == c ? sub->endAll() : sub->endBdr(boundary::west));

            ++it;
            gsDomainIteratorWrapper<real_t> copy(it);
            std::vector<std::pair<gsVector<real_t>, index_t> > ref;
            {
                gsDomainIteratorWrapper<real_t> orig(give(it));
                for (; orig != end; ++orig)
                    ref.emplace_back(orig.lowerCorner(), orig.patchIndex());
            }
            std::vector<std::pair<gsVector<real_t>, index_t> > got;
            for (; copy != end; ++copy)
                got.emplace_back(copy.lowerCorner(), copy.patchIndex());

            CHECK(ref.size() > 1);
            CHECK_EQUAL(ref.size(), got.size());
            for (size_t i = 0; i != math::min(ref.size(), got.size()); ++i)
            {
                CHECK((ref[i].first - got[i].first).norm() < 1e-14);
                CHECK_EQUAL(1, got[i].second);
            }
        }

        // Part B: THB patch on [0,1]^2, degree 2, whose east half is refined:
        // x in [1/2,1] is level 1 (4x8 elements of width 1/8), x in [0,1/2]
        // stays level 0 (2x4 elements of width 1/4). The leaf iterator visits
        // the right child of a split first, so the refined (east) leaf comes
        // first and a sweep leaves it for the coarser leaf, whose mesh lines
        // are fewer than those of the refined leaf. The original is kept
        // alive and moved into the coarse leaf; on the south side the refined
        // leaf (4 elements, lower corner x = 5/8 at offset 1) comes before
        // the coarse one.
        gsTHBSplineBasis<2> east = makeBasis();
        std::vector<index_t> boxB = {1, 4, 0, 8, 8};
        east.refineElements(boxB);
        typename gsDomain<real_t>::Ptr dom = east.domain();

        for (index_t c = 0; c != 2; ++c)
        {
            // Two independent begin iterators of the same sweep: the
            // reference is the sweep of fresh after one increment.
            gsDomainIteratorWrapper<real_t> fresh = (0 == c ? dom->beginAll() : dom->beginBdr(boundary::south));
            gsDomainIteratorWrapper<real_t> it    = (0 == c ? dom->beginAll() : dom->beginBdr(boundary::south));
            const gsDomainIteratorWrapper<real_t> end = (0 == c ? dom->endAll() : dom->endBdr(boundary::south));

            ++fresh;
            std::vector<std::pair<gsVector<real_t>, index_t> > ref;
            for (; fresh != end; ++fresh)
                ref.emplace_back(fresh.lowerCorner(), fresh.patchIndex());

            ++it;
            gsDomainIteratorWrapper<real_t> copy(it);

            // The copy sits in a level-1 element (x-width 1/8, exact binary
            // fraction; the 1/16 margin only separates 1/8 from the level-0
            // width 1/4).
            CHECK(math::abs(copy.upperCorner()[0] - copy.lowerCorner()[0] - 0.125) < 1.0 / 16);
            // Move the original until it is in a level-0 element (x-width
            // 1/4, compared against the midpoint 3/16 of the two widths).
            while (it != end && it.upperCorner()[0] - it.lowerCorner()[0] < 3.0 / 16)
                ++it;
            CHECK(it != end);

            std::vector<std::pair<gsVector<real_t>, index_t> > got;
            for (; copy != end; ++copy)
                got.emplace_back(copy.lowerCorner(), copy.patchIndex());

            CHECK(ref.size() > 1);
            CHECK_EQUAL(ref.size(), got.size());
            for (size_t i = 0; i != math::min(ref.size(), got.size()); ++i)
            {
                CHECK((ref[i].first - got[i].first).norm() < 1e-14);
                CHECK_EQUAL(ref[i].second, got[i].second);
            }
        }
    }
}
