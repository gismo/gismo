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
}
