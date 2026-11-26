/** @file gsHDomain_test.cpp

    @brief Tests the patch index and the side reported by the element
    iterators of THB-spline domains in a multi-basis.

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
}
