/** @file gsHDomain_test.cpp

    @brief Tests the element iterators and element lookups of THB-spline
    domains: patch index and side of the iterators in a multi-basis,
    gsHDomain::elementIndex, adjacentVolumeLocalId() of boundary elements,
    strided boundary sweeps (it += n), and numElementsBdr() under
    anisotropic manual levels.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): Hugo Verhelst
**/

#include "gismo_unittest.h"

SUITE(gsHDomain_test)
{
    typedef gsDomain<real_t>::iterator domIt;

    /// Two unrefined THB patches, degree 1, one element each, both
    /// parameterised on [0,1]^2: patch 0 is the unit square, patch 1 is
    /// [1,3]x[0,1].
    gsMultiBasis<real_t> twoUnrefinedTHB()
    {
        gsKnotVector<real_t> kv(0, 1, 0, 2);                 // degree 1, one element
        gsTensorBSplineBasis<2, real_t> tb(kv, kv);
        gsMatrix<real_t> c0(4, 2), c1(4, 2);
        c0 << 0, 0,  1, 0,  0, 1,  1, 1;
        c1 << 1, 0,  3, 0,  1, 1,  3, 1;
        gsMultiPatch<real_t> mp;
        mp.addPatch(gsTensorBSpline<2, real_t>(tb, c0));
        mp.addPatch(gsTensorBSpline<2, real_t>(tb, c1));
        mp.computeTopology();
        gsMultiBasis<real_t> mb;
        for (size_t p = 0; p != mp.nPatches(); ++p)
            mb.addBasis(new gsTHBSplineBasis<2, real_t>(mp.basis(p)));
        mb.setTopology(mp.topology());
        return mb;
    }

    /// Patch indices of all elements from \a it up to \a end.
    std::vector<index_t> patchIndices(domIt it, const domIt & end)
    {
        std::vector<index_t> result;
        for (; it != end; ++it)
            result.push_back(it.patchIndex());
        return result;
    }

    /// The four sides of a 2D patch in the order of their boxSide indices
    /// (west = 1, east = 2, south = 3, north = 4, see gsBoundary.h).
    const boxSide sides[4] = {boundary::west, boundary::east,
                              boundary::south, boundary::north};

    // Volume iteration of a THB domain reports the index of the patch it
    // belongs to, per patch and through the composite domain of the
    // multi-basis. The expected indices are the positions of the bases in
    // the fixture (0 and 1); each patch has one element.
    TEST(beginAll_patch_index)
    {
        gsMultiBasis<real_t> mb = twoUnrefinedTHB();
        gsDomain<real_t>::Ptr dom = mb.domain();

        for (index_t k = 0; k != 2; ++k)
        {
            gsDomain<real_t>::Ptr sub = dom->subdomain(k);
            CHECK_EQUAL(1, sub->numElements());
            std::vector<index_t> pi = patchIndices(sub->beginAll(), sub->endAll());
            CHECK_EQUAL(1, pi.size());
            if (1 == pi.size())
                CHECK_EQUAL(k, pi[0]);
        }

        // The composite visits the pieces in patch order.
        std::vector<index_t> pi = patchIndices(dom->beginAll(), dom->endAll());
        CHECK_EQUAL(2, pi.size());
        if (2 == pi.size())
        {
            CHECK_EQUAL(0, pi[0]);
            CHECK_EQUAL(1, pi[1]);
        }
    }

    // Boundary iteration of a THB domain reports the index of its patch on
    // every side. A one-element patch has exactly one element on each side.
    TEST(beginBdr_patch_index)
    {
        gsMultiBasis<real_t> mb = twoUnrefinedTHB();
        gsDomain<real_t>::Ptr dom = mb.domain();

        for (index_t k = 0; k != 2; ++k)
        {
            gsDomain<real_t>::Ptr sub = dom->subdomain(k);
            for (index_t s = 0; s != 4; ++s)
            {
                std::vector<index_t> pi =
                    patchIndices(sub->beginBdr(sides[s]), sub->endBdr(sides[s]));
                CHECK_EQUAL(1, pi.size());
                if (1 == pi.size())
                    CHECK_EQUAL(k, pi[0]);
            }
        }
    }

    // Boundary iteration reports the side it iterates. The expected values
    // 1, 2, 3, 4 are the boxSide indices of west, east, south, north.
    TEST(beginBdr_side)
    {
        gsMultiBasis<real_t> mb = twoUnrefinedTHB();
        gsDomain<real_t>::Ptr dom = mb.domain();
        const index_t expected[4] = {1, 2, 3, 4};

        for (index_t k = 0; k != 2; ++k)
        {
            gsDomain<real_t>::Ptr sub = dom->subdomain(k);
            for (index_t s = 0; s != 4; ++s)
            {
                std::vector<index_t> got;
                const domIt end = sub->endBdr(sides[s]);
                for (domIt it = sub->beginBdr(sides[s]); it != end; ++it)
                    got.push_back(it.side().index());
                CHECK_EQUAL(1, got.size());
                if (1 == got.size())
                    CHECK_EQUAL(expected[s], got[0]);
            }
        }
    }

    /// 2D THB patch, degree 1, 4x4 level-0 elements (knots 0, 1/4, .., 1),
    /// automatic levels. Refined on [0,1/4]^2 to level 1, on [0,1/8]^2 to
    /// level 2 and on [1/2,1]x[1/4,1/2] to level 1. All coordinates are
    /// exact binary fractions. Elements: 13 + 11 + 4 = 28.
    gsTHBSplineBasis<2, real_t> refinedTHB2d()
    {
        gsKnotVector<real_t> kv(0, 1, 3, 2);
        gsTHBSplineBasis<2, real_t> basis(gsTensorBSplineBasis<2, real_t>(kv, kv));
        basis.refineElements({1, 0,0, 2,2,   2, 0,0, 2,2,   1, 4,2, 8,4});
        return basis;
    }

    /// 2D THB patch with manual levels: level 0 has knots 0, 1/4, .., 1 and
    /// level 1 adds 3/8 and 7/8 in both directions. The boxes are given in
    /// diadic indices (level 1: 0,2,3,4,6,7,8 for the knots 0, 1/4, 3/8,
    /// 1/2, 3/4, 7/8, 1) and lie on knot lines. [1/4,1/2]^2 splits into 4
    /// cells, [3/4,1]x[0,1/4] into 2 (split at 7/8 in x only), so the leaves
    /// are not dyadic. Elements: 16 - 2 + 4 + 2 = 20.
    gsTHBSplineBasis<2, real_t> refinedTHB2dManual()
    {
        gsKnotVector<real_t> kv0(0, 1, 3, 2), kv1 = kv0;
        kv1.insert(0.375);
        kv1.insert(0.875);
        gsTHBSplineBasis<2, real_t> basis(gsTensorBSplineBasis<2, real_t>(kv0, kv0), true);
        basis.addLevel(gsTensorBSplineBasis<2, real_t>(kv1, kv1));
        basis.refineElements({1, 2,2, 4,4,   1, 6,0, 8,2});
        return basis;
    }

    /// 3D THB patch, degree 1, 2x2x2 level-0 elements, automatic levels,
    /// refined on [0,1/2]^3 to level 1, on [0,1/4]^3 to level 2 and on
    /// [1/2,1]x[0,1/2]x[1/2,1] to level 1. Elements: 6 + 15 + 8 = 29.
    gsTHBSplineBasis<3, real_t> refinedTHB3d()
    {
        gsKnotVector<real_t> kv(0, 1, 1, 2);
        gsTHBSplineBasis<3, real_t> basis(gsTensorBSplineBasis<3, real_t>(kv, kv, kv));
        basis.refineElements({1, 0,0,0, 2,2,2,   2, 0,0,0, 2,2,2,   1, 2,0,2, 4,2,4});
        return basis;
    }

    /// 3D THB patch with manual levels: level 0 has knots 0, 1/2, 1, level
    /// 1 adds 1/4 in every direction (diadic indices 0, 1, 2, 4). [0,1/2]^3
    /// splits into 8 level-1 cells; [1/2,1]^3 has no new knot and is one
    /// level-1 cell. Elements: 8 - 2 + 8 + 1 = 15.
    gsTHBSplineBasis<3, real_t> refinedTHB3dManual()
    {
        gsKnotVector<real_t> kv0(0, 1, 1, 2), kv1 = kv0;
        kv1.insert(0.25);
        gsTHBSplineBasis<3, real_t> basis(gsTensorBSplineBasis<3, real_t>(kv0, kv0, kv0), true);
        basis.addLevel(gsTensorBSplineBasis<3, real_t>(kv1, kv1, kv1));
        basis.refineElements({1, 0,0,0, 2,2,2,   1, 2,2,2, 4,4,4});
        return basis;
    }

    /// 2D THB patch with anisotropic manual levels: level 0 has knots 0,
    /// 1/4, .., 1 in both directions; level 1 adds 3/8 in x only and 5/8 in
    /// y only, so the level-1 dyadic indices are 0,2,3,4,6,8 in x and
    /// 0,2,4,5,6,8 in y. [1/4,1/2]x[0,1/4] splits at x = 3/8 into 2 cells,
    /// [0,1/4]x[1/2,3/4] at y = 5/8 into 2 cells. Elements: 16 - 2 + 4 = 18.
    gsTHBSplineBasis<2, real_t> refinedTHB2dManualAniso()
    {
        gsKnotVector<real_t> kv0(0, 1, 3, 2), kvx = kv0, kvy = kv0;
        kvx.insert(0.375);
        kvy.insert(0.625);
        gsTHBSplineBasis<2, real_t> basis(gsTensorBSplineBasis<2, real_t>(kv0, kv0), true);
        basis.addLevel(gsTensorBSplineBasis<2, real_t>(kvx, kvy));
        basis.refineElements({1, 2,0, 4,2,   1, 0,4, 2,6});
        return basis;
    }

    /// The beginAll() id of the element of \a dom whose lower corner equals
    /// \a corner exactly, or -1 if there is none.
    index_t idWithLowerCorner(const gsDomain<real_t>::Ptr & dom,
                              const gsVector<real_t> & corner)
    {
        index_t result = -1;
        const domIt end = dom->endAll();
        for (domIt it = dom->beginAll(); it != end; ++it)
            if ((it.lowerCorner() - corner).isZero(0))
                result = it.id();
        return result;
    }

    /// The beginAll() ids of all elements of \a dom whose closed box
    /// contains \a c.
    std::vector<index_t> idsContaining(const gsDomain<real_t>::Ptr & dom,
                                       const gsVector<real_t> & c)
    {
        std::vector<index_t> result;
        const domIt end = dom->endAll();
        for (domIt it = dom->beginAll(); it != end; ++it)
            if ((it.lowerCorner().array() <= c.array()).all() &&
                (c.array() <= it.upperCorner().array()).all())
                result.push_back(it.id());
        return result;
    }

    // elementIndex(0, centre of element k) must return k for every element
    // k of beginAll(), i.e. the leaf order of the lookup equals the
    // iteration order. Checked on four refined patches (2D/3D, automatic and
    // manual levels). The expected ids are the iterator's own ids, the
    // element counts are derived by hand from the refinement boxes (see the
    // fixtures).
    TEST(elementIndex_leaf_order)
    {
        gsTHBSplineBasis<2, real_t> b0 = refinedTHB2d();
        gsTHBSplineBasis<2, real_t> b1 = refinedTHB2dManual();
        gsTHBSplineBasis<3, real_t> b2 = refinedTHB3d();
        gsTHBSplineBasis<3, real_t> b3 = refinedTHB3dManual();
        gsDomain<real_t>::Ptr doms[4] = {b0.domain(), b1.domain(),
                                         b2.domain(), b3.domain()};
        const index_t counts[4] = {28, 20, 29, 15};

        for (index_t f = 0; f != 4; ++f)
        {
            // The domain reports the hand-counted number of elements.
            CHECK_EQUAL(counts[f], doms[f]->numElements());

            // Walk to the iterator's own end; lookup of each centre.
            std::vector<index_t> expected, got;
            const domIt end = doms[f]->endAll();
            for (domIt it = doms[f]->beginAll(); it != end; ++it)
            {
                expected.push_back(it.id());
                got.push_back(doms[f]->elementIndex(0, it.centerPoint()));
            }

            // Every element was visited and each centre maps to its own id.
            CHECK_EQUAL(counts[f], got.size());
            if (static_cast<size_t>(counts[f]) == got.size())
                CHECK_ARRAY_EQUAL(expected, got, counts[f]);
        }
    }

    // A point on a refinement edge belongs to the cell whose lower corner
    // it lies on (cells are half-open [lower, upper)). Expected ids are the
    // ids of the elements with the literal lower corners given below.
    TEST(elementIndex_refinement_edge)
    {
        gsTHBSplineBasis<2, real_t> basis = refinedTHB2d();
        gsDomain<real_t>::Ptr dom = basis.domain();
        gsVector<real_t> p(2), corner(2);

        // On x = 1/2 between level-0 element [1/4,1/2]^2 and the level-1
        // region: the owner is the finer cell on the upper side in x.
        p << 0.5, 0.375;
        corner << 0.5, 0.375;
        index_t owner = idWithLowerCorner(dom, corner);
        CHECK(owner != -1);
        CHECK_EQUAL(owner, dom->elementIndex(0, p));

        // On x = 1/8 between the level-2 region and the level-1 cell
        // [1/8,1/4]x[0,1/8]: the owner is the coarser cell above in x.
        p << 0.125, 0.0625;
        corner << 0.125, 0;
        owner = idWithLowerCorner(dom, corner);
        CHECK(owner != -1);
        CHECK_EQUAL(owner, dom->elementIndex(0, p));

        // The same in direction 1, on y = 1/8.
        p << 0.0625, 0.125;
        corner << 0, 0.125;
        owner = idWithLowerCorner(dom, corner);
        CHECK(owner != -1);
        CHECK_EQUAL(owner, dom->elementIndex(0, p));
    }

    // A coordinate at the upper end of the patch is clamped into the last
    // cell in that direction, while the other coordinates stay half-open.
    TEST(elementIndex_upper_end)
    {
        gsTHBSplineBasis<2, real_t> basis2 = refinedTHB2d();
        gsTHBSplineBasis<3, real_t> basis3 = refinedTHB3d();
        gsDomain<real_t>::Ptr dom2 = basis2.domain();
        gsDomain<real_t>::Ptr dom3 = basis3.domain();
        gsVector<real_t> p(2), corner(2), p3(3), corner3(3);

        // The upper right corner (1,1) lies in the level-0 cell [3/4,1]^2.
        p << 1, 1;
        corner << 0.75, 0.75;
        index_t owner = idWithLowerCorner(dom2, corner);
        CHECK(owner != -1);
        CHECK_EQUAL(owner, dom2->elementIndex(0, p));

        // x = 1 is clamped into the level-1 cell [7/8,1], y = 3/8 stays
        // half-open and selects the cell [3/8,1/2].
        p << 1, 0.375;
        corner << 0.875, 0.375;
        owner = idWithLowerCorner(dom2, corner);
        CHECK(owner != -1);
        CHECK_EQUAL(owner, dom2->elementIndex(0, p));

        // The upper corner (1,1,1) of the 3D patch lies in the level-0 cell
        // [1/2,1]^3.
        p3 << 1, 1, 1;
        corner3 << 0.5, 0.5, 0.5;
        owner = idWithLowerCorner(dom3, corner3);
        CHECK(owner != -1);
        CHECK_EQUAL(owner, dom3->elementIndex(0, p3));
    }

    // For every boundary element on every side, adjacentVolumeLocalId()
    // equals the beginAll() id of the one volume element whose closed box
    // contains the centre of the boundary face (the centre of a face lies
    // in the face of exactly one volume element). Covered: all four
    // fixtures, which have the same knots in every direction.
    TEST(adjacentVolumeLocalId_brute_force)
    {
        gsTHBSplineBasis<2, real_t> b0 = refinedTHB2d();
        gsTHBSplineBasis<2, real_t> b1 = refinedTHB2dManual();
        gsTHBSplineBasis<3, real_t> b2 = refinedTHB3d();
        gsTHBSplineBasis<3, real_t> b3 = refinedTHB3dManual();
        gsDomain<real_t>::Ptr doms[4] = {b0.domain(), b1.domain(),
                                         b2.domain(), b3.domain()};
        const index_t nSides[4] = {4, 4, 6, 6};
        const boxSide allSides[6] = {boundary::west, boundary::east,
                                     boundary::south, boundary::north,
                                     boundary::front, boundary::back};
        // Boundary elements per side (west, east, south, north, front,
        // back), counted by hand from the refinement boxes of the fixtures.
        const index_t bdrCounts[4][6] = {{6, 5, 6, 4}, {4, 4, 5, 4},
                                         {10, 7, 13, 4, 10, 7}, {7, 4, 7, 4, 7, 4}};

        for (index_t f = 0; f != 4; ++f)
            for (index_t s = 0; s != nSides[f]; ++s)
            {
                // Visit all boundary elements of this side to the
                // iterator's own end.
                index_t visited = 0;
                const domIt end = doms[f]->endBdr(allSides[s]);
                for (domIt it = doms[f]->beginBdr(allSides[s]); it != end; ++it)
                {
                    ++visited;
                    const std::vector<index_t> ids =
                        idsContaining(doms[f], it.centerPoint());
                    CHECK_EQUAL(1, ids.size());
                    if (1 == ids.size())
                        CHECK_EQUAL(ids[0], it.adjacentVolumeLocalId());
                }
                // The loop above is not vacuous.
                CHECK(visited > 0);
                // The loop stops at endBdr(), so this pins numElementsBdr(),
                // not where the iterator itself would stop.
                CHECK_EQUAL(bdrCounts[f][s], visited);
            }
    }

    // numElementsBdr() on a THB domain whose manual levels insert different
    // knots in x and in y (refinedTHB2dManualAniso). The expected counts
    // 5, 4, 5, 4 for west, east, south, north follow from the fixture's
    // doxygen: every side has four level-0 cells, and on west and south one
    // of them is replaced by the two cells of a split level-1 box (y = 5/8
    // on west, x = 3/8 on south). Each count is also compared
    // with the number of beginAll() elements whose closed box touches the
    // side (all corners are binary fractions, so the comparisons are
    // exact); that reference does not use numElementsBdr().
    TEST(numElementsBdr_anisotropic_manual_levels)
    {
        gsTHBSplineBasis<2, real_t> basis = refinedTHB2dManualAniso();
        gsDomain<real_t>::Ptr dom = basis.domain();
        const index_t expected[4] = {5, 4, 5, 4};

        // Guard: the fixture is the 18-element mesh described above.
        CHECK_EQUAL(18, dom->numElements());

        // Elements of beginAll() touching each side, in the order of sides[].
        index_t touching[4] = {0, 0, 0, 0};
        const domIt end = dom->endAll();
        for (domIt it = dom->beginAll(); it != end; ++it)
        {
            touching[0] += (it.lowerCorner()[0] == 0);
            touching[1] += (it.upperCorner()[0] == 1);
            touching[2] += (it.lowerCorner()[1] == 0);
            touching[3] += (it.upperCorner()[1] == 1);
        }

        // One CHECK per side, so that a failure names its side by line.
        CHECK_EQUAL(expected[0], dom->numElementsBdr(sides[0]));   // west
        CHECK_EQUAL(expected[1], dom->numElementsBdr(sides[1]));   // east
        CHECK_EQUAL(expected[2], dom->numElementsBdr(sides[2]));   // south
        CHECK_EQUAL(expected[3], dom->numElementsBdr(sides[3]));   // north
        CHECK_EQUAL(expected[0], touching[0]);   // west
        CHECK_EQUAL(expected[1], touching[1]);   // east
        CHECK_EQUAL(expected[2], touching[2]);   // south
        CHECK_EQUAL(expected[3], touching[3]);   // north
    }

    /// A boundary element as seen by the ++ sweep.
    struct BdrElement
    {
        gsVector<real_t> lower, upper;
        index_t adj;   // adjacentVolumeLocalId()
    };

    /// The boundary elements of side \a s of \a dom, in ++ order up to endBdr(s).
    std::vector<BdrElement> plusPlusSweep(const gsDomain<real_t>::Ptr & dom, boxSide s)
    {
        std::vector<BdrElement> result;
        const domIt end = dom->endBdr(s);
        for (domIt it = dom->beginBdr(s); it < end; ++it)
        {
            BdrElement e = {it.lowerCorner(), it.upperCorner(),
                            it.adjacentVolumeLocalId()};
            result.push_back(e);
        }
        return result;
    }

    // A strided sweep "it += tid; it < end; it += n" (the OpenMP form of
    // gsAssembler::apply) must visit at id k the k-th element of the ++
    // sweep, for n = 1..4 and every tid < n, and over all tid it must visit
    // every boundary element once. The reference is the ++ sweep of the same
    // side; the wrapper's id is only the position key into it (it is
    // arithmetic whatever the step did), so the element is identified by
    // adjacentVolumeLocalId() and the corners. Covered: all four fixtures.
    TEST(beginBdr_strided_sweep)
    {
        gsTHBSplineBasis<2, real_t> b0 = refinedTHB2d();
        gsTHBSplineBasis<2, real_t> b1 = refinedTHB2dManual();
        gsTHBSplineBasis<3, real_t> b2 = refinedTHB3d();
        gsTHBSplineBasis<3, real_t> b3 = refinedTHB3dManual();
        gsDomain<real_t>::Ptr doms[4] = {b0.domain(), b1.domain(),
                                         b2.domain(), b3.domain()};
        const index_t nSides[4] = {4, 4, 6, 6};
        const boxSide allSides[6] = {boundary::west, boundary::east,
                                     boundary::south, boundary::north,
                                     boundary::front, boundary::back};

        for (index_t f = 0; f != 4; ++f)
            for (index_t s = 0; s != nSides[f]; ++s)
            {
                // Reference: the ++ sweep, and its adjacent volume ids sorted.
                const std::vector<BdrElement> ref = plusPlusSweep(doms[f], allSides[s]);
                std::vector<index_t> refAdj;
                for (size_t k = 0; k != ref.size(); ++k)
                    refAdj.push_back(ref[k].adj);
                std::sort(refAdj.begin(), refAdj.end());

                const domIt end = doms[f]->endBdr(allSides[s]);
                for (index_t n = 1; n <= 4; ++n)
                {
                    std::vector<index_t> visited;
                    for (index_t tid = 0; tid != n; ++tid)
                    {
                        domIt it = doms[f]->beginBdr(allSides[s]);
                        for (it += tid; it < end; it += n)
                        {
                            // The element at id k is the k-th of the ++ sweep.
                            const BdrElement & e = ref[it.id()];
                            const index_t adj = it.adjacentVolumeLocalId();
                            visited.push_back(adj);
                            CHECK_EQUAL(e.adj, adj);
                            // Corners only once adj matches: the corners of
                            // an exhausted iterator lie past its mesh lines.
                            if (e.adj == adj)
                            {
                                CHECK((it.lowerCorner() - e.lower).isZero(0));
                                CHECK((it.upperCorner() - e.upper).isZero(0));
                            }
                        }
                    }

                    // All tid together visited each boundary element once:
                    // the adjacent volume ids of one side are distinct, so
                    // the sorted visits equal the sorted reference.
                    std::sort(visited.begin(), visited.end());
                    CHECK_ARRAY_EQUAL(refAdj, visited, refAdj.size());
                }
            }
    }

    // "it += 0" keeps the element; one stride from the first boundary
    // element to the last lands on it; past the end, reset() restarts the
    // sweep. The reference is the ++ sweep of the same side; elements are
    // identified by adjacentVolumeLocalId() and the corners.
    TEST(beginBdr_stride_zero_and_last)
    {
        gsTHBSplineBasis<2, real_t> b0 = refinedTHB2d();
        gsTHBSplineBasis<2, real_t> b1 = refinedTHB2dManual();
        gsTHBSplineBasis<3, real_t> b2 = refinedTHB3d();
        gsTHBSplineBasis<3, real_t> b3 = refinedTHB3dManual();
        gsDomain<real_t>::Ptr doms[4] = {b0.domain(), b1.domain(),
                                         b2.domain(), b3.domain()};
        const index_t nSides[4] = {4, 4, 6, 6};
        const boxSide allSides[6] = {boundary::west, boundary::east,
                                     boundary::south, boundary::north,
                                     boundary::front, boundary::back};

        for (index_t f = 0; f != 4; ++f)
            for (index_t s = 0; s != nSides[f]; ++s)
            {
                const std::vector<BdrElement> ref = plusPlusSweep(doms[f], allSides[s]);
                const index_t N = ref.size();
                CHECK(N >= 4);

                // A zero stride stays on the first element, and again on the second.
                domIt it = doms[f]->beginBdr(allSides[s]);
                it += 0;
                CHECK_EQUAL(ref[0].adj, it.adjacentVolumeLocalId());
                ++it;
                it += 0;
                CHECK_EQUAL(ref[1].adj, it.adjacentVolumeLocalId());

                // One stride of N-1 from the first element lands on the last.
                domIt last = doms[f]->beginBdr(allSides[s]);
                last += N - 1;
                CHECK_EQUAL(ref[N-1].adj, last.adjacentVolumeLocalId());
                if (ref[N-1].adj == last.adjacentVolumeLocalId())
                {
                    CHECK((last.lowerCorner() - ref[N-1].lower).isZero(0));
                    CHECK((last.upperCorner() - ref[N-1].upper).isZero(0));
                }

                // A stride past the end, then reset(), is the first element again.
                last += 3;
                last.reset();
                CHECK_EQUAL(ref[0].adj, last.adjacentVolumeLocalId());
                if (ref[0].adj == last.adjacentVolumeLocalId())
                    CHECK((last.lowerCorner() - ref[0].lower).isZero(0));
            }
    }
}
