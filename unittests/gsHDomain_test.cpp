/** @file gsHDomain_test.cpp

    @brief Tests hierarchical domain iterators.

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
}
