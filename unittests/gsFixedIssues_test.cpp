/** @file gsFixedIssues_test.cpp

    @brief Unit tests for solved issues on github.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author: D. Mokris

**/

#include "gismo_unittest.h"

using namespace gismo;

SUITE(gsFixedIssues_test)
{
    TEST(issue_672)
    {
        typedef index_t domain_index_type;
        gsKnotVector<real_t> uKnots(0, 1, 127, 3);
        gsKnotVector<real_t> vKnots(0, 1, 15, 3);
        gsTensorBSplineBasis<2, real_t> tensBasis(uKnots, vKnots);
        gsTHBSplineBasis<2> thbBasis(tensBasis);

        unsigned indexLevel = thbBasis.tree().getIndexLevel();
        gsVector<domain_index_type, 2> upp = thbBasis.tree().upperCorner();
        domain_index_type max = std::numeric_limits<domain_index_type>::max();

        // Check upp against under- and overflow
        CHECK(upp[0] >  0);
        CHECK(upp[0] <= max);
        CHECK(upp[0] == (128 << indexLevel));

        CHECK(upp[1] >  0);
        CHECK(upp[1] <= max);
        CHECK(upp[1] == (16 << indexLevel));
    }

    // gsTensorDomainIterator::index() is the lexicographic element index per
    // direction, direction 0 running fastest
    TEST(TensorDomainIteratorIndex)
    {
        gsKnotVector<real_t> kvx(0.0, 1.0, 2, 2);   // 3 elements
        gsKnotVector<real_t> kvy(0.0, 1.0, 1, 2);   // 2 elements
        gsTensorBSplineBasis<2,real_t> tbs(kvx, kvy);
        gsDomain<real_t>::Ptr dom = tbs.domain();   // non-owning: tbs must outlive dom

        gsDomain<real_t>::iterator it    = dom->beginAll();
        gsDomain<real_t>::iterator endIt = dom->endAll();
        unsigned k = 0;
        for (; it < endIt; ++it, ++k)
        {
            const gsTensorDomainIterator<real_t,2> * tit =
                dynamic_cast<const gsTensorDomainIterator<real_t,2>*>(&*it);
            CHECK(nullptr != tit);
            if (!tit) break;
            const gsVector<unsigned,2> idx = tit->index();
            CHECK_EQUAL(k % 3, idx[0]);
            CHECK_EQUAL(k / 3, idx[1]);
        }
        CHECK_EQUAL(6u, k);
    }
}
