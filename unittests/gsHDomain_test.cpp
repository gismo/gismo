/** @file gsHDomain_test.cpp

    @brief Tests hierarchical domain iterators: the patch index and the
    side they report, and copies of them.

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
}
