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

    // Part A: unrefineToLevel(0) over two levels. The level-2 region
    // {2,0,0,6,6} has upper corner 6 in 16 x 16 level-2 elements: even but not
    // a multiple of 2^2 = 4. The covering level-0 box reaches
    // ceil(6/4) = 2, i.e. [0,0.5]^2, which contains the whole region. The reference is
    // the plain level-0 tensor basis: 4 x 4 elements, (4+2)^2 = 36 functions.
    // Part B: after uniformRefine_withCoefs the geometry lies in the coarsened
    // space, so uniformCoarsen_withCoefs must give back the original basis,
    // coefficients and geometry up to round-off. Level-0 leaves are present
    // (outside [0,0.5]^2) and all corners are even, so the hierarchy is
    // reproducible after coarsening.
    TEST(unrefineToLevel_twoLevels_and_uniformCoarsen_withCoefs)
    {
        // Part A
        gsTHBSplineBasis<2> basis = makeBasis();
        basis.refineElements({2, 0, 0, 6, 6});
        CHECK_EQUAL(2, maxLeafLevel(basis));
        CHECK(basis.size() > 36);

        // The case under test must survive in the tree: a level-2 leaf whose
        // upper corner is even but not divisible by 4.
        bool evenNotMult4 = false;
        for (auto it = basis.tree().beginLeafIterator(); it.good(); it.next())
            if (it.level() == 2)
                for (index_t j = 0; j < 2; ++j)
                {
                    const index_t u = it.upperCorner()[j];
                    if (u % 2 == 0 && u % 4 != 0)
                        evenNotMult4 = true;
                }
        CHECK(evenNotMult4);

        basis.unrefineToLevel(0);
        CHECK_EQUAL(0, maxLeafLevel(basis));
        CHECK_EQUAL(36, basis.size());
        CHECK_EQUAL(16, basis.numElements());

        // Part B
        gsTHBSplineBasis<2> hb = makeBasis();
        hb.refineElements({1, 0, 0, 4, 4});
        const index_t n0 = hb.size();
        const size_t nel0 = hb.numElements();

        // Deterministic, non-constant coefficients.
        gsMatrix<real_t> coefs0(n0, 2);
        for (index_t i = 0; i < n0; ++i)
        {
            coefs0(i, 0) = std::sin(0.7 * i) + 0.01 * i;
            coefs0(i, 1) = std::cos(1.3 * i);
        }

        gsMatrix<> pts(2, 5);
        pts << 0.1, 0.3, 0.5, 0.7, 0.9,
               0.2, 0.4, 0.6, 0.8, 0.1;
        gsMatrix<> vals0;
        gsTHBSpline<2>(hb, coefs0).eval_into(pts, vals0);

        gsTHBSplineBasis<2> rb = hb;
        gsMatrix<real_t> c = coefs0;
        rb.uniformRefine_withCoefs(c);
        CHECK(rb.size() > n0);
        CHECK_EQUAL(rb.size(), c.rows());

        rb.uniformCoarsen_withCoefs(c);
        CHECK_EQUAL(n0, rb.size());
        CHECK_EQUAL(nel0, rb.numElements());
        CHECK_EQUAL(1, maxLeafLevel(rb));
        CHECK_EQUAL(0, minLeafLevel(rb));

        // 1e-10: round-off of a sparse QR solve on O(1) coefficients, as in
        // the geometry-preservation tests above. Same basis, same ordering.
        CHECK((c - coefs0).cwiseAbs().maxCoeff() < 1e-10);

        gsMatrix<> vals1;
        gsTHBSpline<2>(rb, c).eval_into(pts, vals1);
        CHECK((vals0 - vals1).array().abs().maxCoeff() < 1e-10);
    }
}
