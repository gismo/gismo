/** @file gsHDomain_test.cpp

    @brief Tests hierarchical domain iterators: the patch index and the
    side they report, and copies of them; and the element lookups of THB
    domains: elementIndex (leaf order, points on refinement edges, the
    upper end of the patch) and adjacentVolumeLocalId.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
**/

#include "gismo_unittest.h"

using namespace gismo;

SUITE(gsHDomain_test)
{
    TEST(HierarchicalDomainIteratorsKeepPatchIndex)
    {
        const auto square = gsNurbsCreator<>::BSplineSquare();
        const gsTHBSpline<2> hierarchical(*square);
        const auto domain = hierarchical.basis().domain();
        const index_t patch = 1;
        domain->setPatchIndex(patch);

        CHECK_EQUAL(patch, domain->beginAll().patchIndex());
        CHECK_EQUAL(patch, domain->beginBdr(boundary::west).patchIndex());
    }

    TEST(CompositeTHBDomainPreservesPatchIndicesWhenIteratingAndCopying)
    {
        const auto squares = gsNurbsCreator<>::BSplineSquareGrid(2, 1, 1.);
        gsMultiPatch<> geometry;
        for (size_t p = 0; p < squares.nPatches(); ++p)
        {
            const auto& square = dynamic_cast<const gsTensorBSpline<2>&>(squares.patch(p));
            gsTHBSpline<2> patch(square);
            patch.uniformRefine();
            geometry.addPatch(patch);
        }
        geometry.computeTopology();

        const auto domain = geometry.domain();
        const auto second = domain->subdomain(1);
        const size_t firstCount = domain->subdomain(0)->numElements();
        size_t count = 0;
        for (auto it = domain->beginAll(), end = domain->endAll(); it != end; ++it, ++count)
            CHECK_EQUAL(count < firstCount ? 0 : 1, it.patchIndex());
        CHECK_EQUAL(firstCount + second->numElements(), count);

        // The copies outlive their source wrappers and can still advance.
        const auto copySecondElement = [&]()
        {
            auto it = domain->beginAll();
            it += static_cast<index_t>(firstCount);
            return gsDomainIteratorWrapper<real_t>(it);
        };
        auto copy = copySecondElement();
        auto expected = second->beginAll();
        CHECK_EQUAL(1, copy.patchIndex());
        CHECK((copy.lowerCorner() - expected.lowerCorner()).norm() < EPSILON);
        ++copy;
        ++expected;
        CHECK_EQUAL(1, copy.patchIndex());
        CHECK((copy.upperCorner() - expected.upperCorner()).norm() < EPSILON);

        const auto copySecondBoundary = [&]()
        {
            auto it = second->beginBdr(boundary::west);
            return gsDomainIteratorWrapper<real_t>(it);
        };
        auto boundaryCopy = copySecondBoundary();
        auto expectedBoundary = second->beginBdr(boundary::west);
        CHECK_EQUAL(1, boundaryCopy.patchIndex());
        CHECK((boundaryCopy.lowerCorner() - expectedBoundary.lowerCorner()).norm() < EPSILON);
        ++boundaryCopy;
        ++expectedBoundary;
        CHECK_EQUAL(1, boundaryCopy.patchIndex());
        CHECK((boundaryCopy.upperCorner() - expectedBoundary.upperCorner()).norm() < EPSILON);
    }

    typedef gsDomain<real_t>::iterator domIt;

    namespace
    {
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

    /// The four sides of a 2D patch in the order of their boxSide indices
    /// (west = 1, east = 2, south = 3, north = 4, see gsBoundary.h).
    const boxSide sides[4] = {boundary::west, boundary::east,
                              boundary::south, boundary::north};
    } // namespace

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

    namespace
    {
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
    } // namespace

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
            }
    }
}
