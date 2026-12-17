/** @file gsTensorDomainBoundaryIterator_test.cpp

    @brief Tests copying (clone) of the boundary iterator of tensor-product domains.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H. Verhelst
**/

#include "gismo_unittest.h"

SUITE(gsTensorDomainBoundaryIterator_test)
{
    typedef gsDomain<real_t>::Ptr domPtr;
    typedef gsDomainIteratorWrapper<real_t> iter;

    // Test 1: a copy of a tensor boundary iterator made after one increment
    // visits the same remaining elements as a fresh sweep advanced once.
    // Expected values: the reference sweep, which uses only operator++ and never
    // a copy, so it does not depend on clone(). For every element the sweep
    // records everything observable: id, side index, adjacentVolumeLocalId,
    // lower and upper corner, and the quadrature nodes and weights mapped to the
    // element (one node in the direction normal to the side, so each boundary
    // element maps to a face). Both sweeps do identical arithmetic on the same
    // knots, hence bitwise equality.
    // Cases: all four sides of the 4x2 domain, so both par = 0 (west, south) and
    // par = 1 (east, north) are exercised; west and east have 2 elements, so one
    // is left after the copy point, south and north have 4, so three are left.
    // Sides 3 and 4 of the 2x3x4 domain: the fixed direction is 1, a middle
    // direction, so the loops over the directions above and below the fixed one
    // are both non-empty; each face has 2 x 4 = 8 elements, so seven are left
    // after the copy point (minRemaining = 2 is only a lower bound).
    TEST(clone_matches_fresh_sweep)
    {
        // Degree-1 knot vectors on [0,1] with 4, 2, 2, 3, 4 uniform elements.
        gsTensorBSplineBasis<2, real_t> b2(gsKnotVector<real_t>(0, 1, 3, 2),
                                           gsKnotVector<real_t>(0, 1, 1, 2));
        gsTensorBSplineBasis<3, real_t> b3(gsKnotVector<real_t>(0, 1, 1, 2),
                                           gsKnotVector<real_t>(0, 1, 2, 2),
                                           gsKnotVector<real_t>(0, 1, 3, 2));
        domPtr doms[6] = { b2.domain(), b2.domain(), b2.domain(), b2.domain(),
                           b3.domain(), b3.domain() };
        const index_t sides[6]        = { 1, 2, 3, 4, 3, 4 };
        const size_t  minRemaining[6] = { 1, 1, 3, 3, 2, 2 };

        for (index_t c = 0; c < 6; ++c)
        {
            domPtr dom = doms[c];
            const boxSide side(sides[c]);
            const gsGaussRule<real_t> qr(*dom, 1.0, 1, side.direction());

            // Reference sweep after one increment, and the sweep of a copy
            // taken at the same position; the loop body records an element.
            std::vector<std::vector<real_t> > seq[2];
            for (index_t w = 0; w < 2; ++w)
            {
                iter it = dom->beginBdr(side);
                ++it;
                memory::unique_ptr<iter> cp;
                if (1 == w)
                    cp.reset(new iter(it));
                iter & cur = (0 == w ? it : *cp);
                for (; cur != dom->endBdr(side); ++cur)
                {
                    std::vector<real_t> r;
                    r.push_back(static_cast<real_t>(cur.id()));
                    r.push_back(static_cast<real_t>(cur.side().index()));
                    r.push_back(static_cast<real_t>(cur.adjacentVolumeLocalId()));

                    const gsVector<real_t> lo = cur.lowerCorner(), up = cur.upperCorner();
                    r.insert(r.end(), lo.data(), lo.data() + lo.size());
                    r.insert(r.end(), up.data(), up.data() + up.size());

                    gsMatrix<real_t> nodes;
                    gsVector<real_t> weights;
                    qr.mapTo(lo, up, nodes, weights);
                    r.insert(r.end(), nodes.data(), nodes.data() + nodes.size());
                    r.insert(r.end(), weights.data(), weights.data() + weights.size());
                    seq[w].push_back(r);
                }
            }

            // The sweep must not be empty for the comparison to mean anything.
            CHECK(seq[0].size() >= minRemaining[c]);
            CHECK_EQUAL(seq[0].size(), seq[1].size());
            for (size_t e = 0; e < math::min(seq[0].size(), seq[1].size()); ++e)
            {
                CHECK_EQUAL(seq[0][e].size(), seq[1][e].size());
                CHECK(seq[0][e] == seq[1][e]);
            }
        }
    }

    // Test 2: literal anchor. The south side (side 3) of the 4x2 domain has the
    // adjacent volume ids {0,1,2,3}; after one increment the copy yields {1,2,3}.
    // The literals are element ids: the domain numbers its elements with direction
    // 0 fastest, so the south row (j = 0) is the elements 0, 1, 2, 3.
    TEST(clone_2d_south_literal)
    {
        gsTensorBSplineBasis<2, real_t> b(gsKnotVector<real_t>(0, 1, 3, 2),
                                          gsKnotVector<real_t>(0, 1, 1, 2));
        domPtr dom = b.domain();
        const boxSide side(3);

        // The copy is taken after one increment, so the element 0 is behind it.
        iter it = dom->beginBdr(side);
        ++it;
        iter c(it);

        // Record: the id of the adjacent volume element of each element the copy
        // visits.
        std::vector<index_t> got;
        for (; c != dom->endBdr(side); ++c)
            got.push_back(c.adjacentVolumeLocalId());

        // Check: the elements 1, 2, 3 are left, in this order.
        const std::vector<index_t> expected = { 1, 2, 3 };
        CHECK_EQUAL(expected.size(), got.size());
        CHECK_ARRAY_EQUAL(expected, got, math::min(expected.size(), got.size()));
    }

    // Test 3: independence. Right after the copy the original is advanced to the
    // end of the sweep: the copy keeps its id and corners. Then the original is
    // destroyed: the copy still yields the full remaining sequence, equal to the
    // reference sweep after one increment (only operator++, no copy).
    TEST(clone_independent_of_original)
    {
        gsTensorBSplineBasis<2, real_t> b(gsKnotVector<real_t>(0, 1, 3, 2),
                                          gsKnotVector<real_t>(0, 1, 1, 2));
        domPtr dom = b.domain();
        const boxSide side(3);
        const gsGaussRule<real_t> qr(*dom, 1.0, 1, side.direction());

        // Reference: ids, side index, adjacent volume id, corners and mapped
        // quadrature nodes of the sweep after one increment, recorded without
        // copying the iterator; nRef counts the elements visited.
        std::vector<real_t> ref, got;
        index_t nRef = 0;
        {
            iter r = dom->beginBdr(side);
            ++r;
            for (; r != dom->endBdr(side); ++r)
            {
                const gsVector<real_t> lo = r.lowerCorner(), up = r.upperCorner();
                gsMatrix<real_t> nodes;
                gsVector<real_t> weights;
                qr.mapTo(lo, up, nodes, weights);
                ++nRef;
                ref.push_back(static_cast<real_t>(r.id()));
                ref.push_back(static_cast<real_t>(r.side().index()));
                ref.push_back(static_cast<real_t>(r.adjacentVolumeLocalId()));
                ref.insert(ref.end(), lo.data(), lo.data() + lo.size());
                ref.insert(ref.end(), up.data(), up.data() + up.size());
                ref.insert(ref.end(), nodes.data(), nodes.data() + nodes.size());
                ref.insert(ref.end(), weights.data(), weights.data() + weights.size());
            }
        }

        memory::unique_ptr<iter> orig(new iter(dom->beginBdr(side)));
        ++(*orig);
        iter c(*orig);

        const size_t id = c.id();
        const gsVector<real_t> lo0 = c.lowerCorner(), up0 = c.upperCorner();

        // Advance the original to the end of its sweep.
        while (*orig != dom->endBdr(side))
            ++(*orig);

        CHECK_EQUAL(id, c.id());
        // Exact by construction: lo0 and up0 were read from this same copy
        // before the original advanced, so a copy that does not share state
        // with the original recomputes the same values from the same knots.
        CHECK(lo0 == c.lowerCorner());
        CHECK(up0 == c.upperCorner());

        // Destroy the original; the copy must not depend on it.
        orig.reset();

        for (; c != dom->endBdr(side); ++c)
        {
            const gsVector<real_t> lo = c.lowerCorner(), up = c.upperCorner();
            gsMatrix<real_t> nodes;
            gsVector<real_t> weights;
            qr.mapTo(lo, up, nodes, weights);
            got.push_back(static_cast<real_t>(c.id()));
            got.push_back(static_cast<real_t>(c.side().index()));
            got.push_back(static_cast<real_t>(c.adjacentVolumeLocalId()));
            got.insert(got.end(), lo.data(), lo.data() + lo.size());
            got.insert(got.end(), up.data(), up.data() + up.size());
            got.insert(got.end(), nodes.data(), nodes.data() + nodes.size());
            got.insert(got.end(), weights.data(), weights.data() + weights.size());
        }
        // The south side of the 4x2 domain has 4 elements; three remain after one increment.
        CHECK_EQUAL(3, nRef);
        // Exact by construction: the reference sweep and the copy's walk do
        // identical arithmetic on the same knots: bitwise equality.
        CHECK(ref == got);
    }
}
