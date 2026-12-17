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

    // Boundary iteration reports the side it iterates. Two unrefined THB
    // patches (degree 1, one element each, parameterised on [0,1]^2) form a
    // composite domain; every patch has exactly one boundary element per side.
    // The expected values 1, 2, 3, 4 are the boxSide indices of west, east,
    // south, north (see gsBoundary.h).
    TEST(beginBdr_side)
    {
        typedef gsDomain<real_t>::iterator domIt;

        // Patch 0 is the unit square, patch 1 is [1,3]x[0,1].
        gsKnotVector<real_t> kv(0, 1, 0, 2);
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
        gsDomain<real_t>::Ptr dom = mb.domain();

        const boxSide sides[4] = {boundary::west, boundary::east,
                                  boundary::south, boundary::north};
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


    // elementIndex(0, centre of element k) must return k for every element
    // k of beginAll(), i.e. the leaf order of the lookup equals the
    // iteration order; and for every boundary element on every side,
    // adjacentVolumeLocalId() equals the beginAll() id of the one volume
    // element whose closed box contains the centre of the boundary face (the
    // centre of a face lies in the face of exactly one volume element).
    // Checked on four refined THB patches (2D/3D, automatic and manual
    // levels) with the same knots in every direction. The expected ids are
    // the iterator's own ids; the element counts are derived by hand from the
    // refinement boxes noted at each patch.
    TEST(elementIndex_leaf_order_and_adjacentVolumeLocalId)
    {
        typedef gsDomain<real_t>::iterator domIt;

        // 2D, degree 1, 4x4 level-0 elements (knots 0, 1/4, .., 1),
        // automatic levels. Refined on [0,1/4]^2 to level 1, on [0,1/8]^2 to
        // level 2 and on [1/2,1]x[1/4,1/2] to level 1. All coordinates are
        // exact binary fractions. Elements: 13 + 11 + 4 = 28.
        gsKnotVector<real_t> kv2(0, 1, 3, 2);
        gsTHBSplineBasis<2, real_t> b0(gsTensorBSplineBasis<2, real_t>(kv2, kv2));
        b0.refineElements({1, 0,0, 2,2,   2, 0,0, 2,2,   1, 4,2, 8,4});

        // 2D with manual levels: level 0 has knots 0, 1/4, .., 1 and level 1
        // adds 3/8 and 7/8 in both directions. The boxes are given in dyadic
        // indices (level 1: 0,2,3,4,6,7,8 for the knots 0, 1/4, 3/8, 1/2,
        // 3/4, 7/8, 1) and lie on knot lines. [1/4,1/2]^2 splits into 4
        // cells, [3/4,1]x[0,1/4] into 2 (split at 7/8 in x only), so the
        // leaves are not dyadic. Elements: 16 - 2 + 4 + 2 = 20.
        gsKnotVector<real_t> kvm0(0, 1, 3, 2), kvm1 = kvm0;
        kvm1.insert(0.375);
        kvm1.insert(0.875);
        gsTHBSplineBasis<2, real_t> b1(gsTensorBSplineBasis<2, real_t>(kvm0, kvm0), true);
        b1.addLevel(gsTensorBSplineBasis<2, real_t>(kvm1, kvm1));
        b1.refineElements({1, 2,2, 4,4,   1, 6,0, 8,2});

        // 3D, degree 1, 2x2x2 level-0 elements, automatic levels. Refined on
        // [0,1/2]^3 to level 1, on [0,1/4]^3 to level 2 and on
        // [1/2,1]x[0,1/2]x[1/2,1] to level 1. Elements: 6 + 15 + 8 = 29.
        gsKnotVector<real_t> kv3(0, 1, 1, 2);
        gsTHBSplineBasis<3, real_t> b2(gsTensorBSplineBasis<3, real_t>(kv3, kv3, kv3));
        b2.refineElements({1, 0,0,0, 2,2,2,   2, 0,0,0, 2,2,2,   1, 2,0,2, 4,2,4});

        // 3D with manual levels: level 0 has knots 0, 1/2, 1, level 1 adds
        // 1/4 in every direction (dyadic indices 0, 1, 2, 4). [0,1/2]^3
        // splits into 8 level-1 cells; [1/2,1]^3 has no new knot and is one
        // level-1 cell. Elements: 8 - 2 + 8 + 1 = 15.
        gsKnotVector<real_t> kvn0(0, 1, 1, 2), kvn1 = kvn0;
        kvn1.insert(0.25);
        gsTHBSplineBasis<3, real_t> b3(gsTensorBSplineBasis<3, real_t>(kvn0, kvn0, kvn0), true);
        b3.addLevel(gsTensorBSplineBasis<3, real_t>(kvn1, kvn1, kvn1));
        b3.refineElements({1, 0,0,0, 2,2,2,   1, 2,2,2, 4,4,4});

        gsDomain<real_t>::Ptr doms[4] = {b0.domain(), b1.domain(),
                                         b2.domain(), b3.domain()};
        const index_t counts[4] = {28, 20, 29, 15};
        const index_t nSides[4] = {4, 4, 6, 6};
        const boxSide allSides[6] = {boundary::west, boundary::east,
                                     boundary::south, boundary::north,
                                     boundary::front, boundary::back};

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

            for (index_t s = 0; s != nSides[f]; ++s)
            {
                // Visit all boundary elements of this side to the
                // iterator's own end.
                index_t visited = 0;
                const domIt bend = doms[f]->endBdr(allSides[s]);
                for (domIt it = doms[f]->beginBdr(allSides[s]); it != bend; ++it)
                {
                    ++visited;

                    // The ids of all volume elements whose closed box
                    // contains the face centre: exactly one is expected.
                    const gsVector<real_t> c = it.centerPoint();
                    std::vector<index_t> ids;
                    for (domIt vit = doms[f]->beginAll(); vit != end; ++vit)
                        if ((vit.lowerCorner().array() <= c.array()).all() &&
                            (c.array() <= vit.upperCorner().array()).all())
                            ids.push_back(vit.id());
                    CHECK_EQUAL(1, ids.size());
                    if (1 == ids.size())
                        CHECK_EQUAL(ids[0], it.adjacentVolumeLocalId());
                }
                // The loop above is not vacuous.
                CHECK(visited > 0);
            }
        }
    }

    // A point on a refinement edge belongs to the cell whose lower corner
    // it lies on (cells are half-open [lower, upper)). Expected ids are the
    // ids of the elements with the literal lower corners given below. The
    // patch is the 2D automatic-level THB patch of the test above
    // (degree 1, 4x4 level-0 elements, level 1 on [0,1/4]^2 and [1/2,1]x[1/4,1/2], level 2 on [0,1/8]^2).
    TEST(elementIndex_refinement_edge)
    {
        typedef gsDomain<real_t>::iterator domIt;

        gsKnotVector<real_t> kv(0, 1, 3, 2);
        gsTHBSplineBasis<2, real_t> basis(gsTensorBSplineBasis<2, real_t>(kv, kv));
        basis.refineElements({1, 0,0, 2,2,   2, 0,0, 2,2,   1, 4,2, 8,4});
        gsDomain<real_t>::Ptr dom = basis.domain();

        // Point p and lower corner of the cell that must own it.
        gsVector<real_t> p[3], corner[3];
        for (index_t k = 0; k != 3; ++k)
        {
            p[k].resize(2);
            corner[k].resize(2);
        }
        // On x = 1/2 between level-0 element [1/4,1/2]^2 and the level-1
        // region: the owner is the finer cell on the upper side in x.
        p[0] << 0.5, 0.375;
        corner[0] << 0.5, 0.375;
        // On x = 1/8 between the level-2 region and the level-1 cell
        // [1/8,1/4]x[0,1/8]: the owner is the coarser cell above in x.
        p[1] << 0.125, 0.0625;
        corner[1] << 0.125, 0;
        // The same in direction 1, on y = 1/8.
        p[2] << 0.0625, 0.125;
        corner[2] << 0, 0.125;

        for (index_t k = 0; k != 3; ++k)
        {
            // The beginAll() id of the element whose lower corner equals
            // the literal corner exactly, or -1 if there is none.
            index_t owner = -1;
            const domIt end = dom->endAll();
            for (domIt it = dom->beginAll(); it != end; ++it)
                if ((it.lowerCorner() - corner[k]).isZero(0))
                    owner = it.id();
            CHECK(owner != -1);
            CHECK_EQUAL(owner, dom->elementIndex(0, p[k]));
        }
    }

    // A coordinate at the upper end of the patch is clamped into the last
    // cell in that direction, while the other coordinates stay half-open.
    // Patches: the 2D automatic-level THB patch of the tests above and the 3D
    // automatic-level one (degree 1, 2x2x2 level-0 elements).
    TEST(elementIndex_upper_end)
    {
        typedef gsDomain<real_t>::iterator domIt;

        gsKnotVector<real_t> kv2(0, 1, 3, 2);
        gsTHBSplineBasis<2, real_t> basis2(gsTensorBSplineBasis<2, real_t>(kv2, kv2));
        basis2.refineElements({1, 0,0, 2,2,   2, 0,0, 2,2,   1, 4,2, 8,4});
        gsKnotVector<real_t> kv3(0, 1, 1, 2);
        gsTHBSplineBasis<3, real_t> basis3(gsTensorBSplineBasis<3, real_t>(kv3, kv3, kv3));
        basis3.refineElements({1, 0,0,0, 2,2,2,   2, 0,0,0, 2,2,2,   1, 2,0,2, 4,2,4});
        gsDomain<real_t>::Ptr dom2 = basis2.domain();
        gsDomain<real_t>::Ptr dom3 = basis3.domain();

        gsDomain<real_t>::Ptr doms[3] = {dom2, dom2, dom3};
        gsVector<real_t> p[3], corner[3];
        const index_t dims[3] = {2, 2, 3};
        for (index_t k = 0; k != 3; ++k)
        {
            p[k].resize(dims[k]);
            corner[k].resize(dims[k]);
        }
        // The upper right corner (1,1) lies in the level-0 cell [3/4,1]^2.
        p[0] << 1, 1;
        corner[0] << 0.75, 0.75;
        // x = 1 is clamped into the level-1 cell [7/8,1], y = 3/8 stays
        // half-open and selects the cell [3/8,1/2].
        p[1] << 1, 0.375;
        corner[1] << 0.875, 0.375;
        // The upper corner (1,1,1) of the 3D patch lies in the level-0 cell
        // [1/2,1]^3.
        p[2] << 1, 1, 1;
        corner[2] << 0.5, 0.5, 0.5;

        for (index_t k = 0; k != 3; ++k)
        {
            // The beginAll() id of the element whose lower corner equals
            // the literal corner exactly, or -1 if there is none.
            index_t owner = -1;
            const domIt end = doms[k]->endAll();
            for (domIt it = doms[k]->beginAll(); it != end; ++it)
                if ((it.lowerCorner() - corner[k]).isZero(0))
                    owner = it.id();
            CHECK(owner != -1);
            CHECK_EQUAL(owner, doms[k]->elementIndex(0, p[k]));
        }
    }
}
