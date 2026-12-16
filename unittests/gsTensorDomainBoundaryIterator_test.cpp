/** @file gsTensorDomainBoundaryIterator_test.cpp

    @brief Tests copying (clone) of the boundary iterator of tensor-product domains.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H. Verhelst
**/

#include "gismo_unittest.h"

#include <memory>

SUITE(gsTensorDomainBoundaryIterator_test)
{
    typedef gsDomain<real_t>::Ptr domPtr;
    typedef gsDomainIteratorWrapper<real_t> iter;

    namespace
    {
    /// Degree-1 knot vector on [0,1] with \a n uniform elements.
    gsKnotVector<real_t> unitKnots(index_t n)
    {
        return gsKnotVector<real_t>(0, 1, n - 1, 2);
    }

    /// Everything observable about the element an iterator points to,
    /// flattened to numbers: id, side index, adjacentVolumeLocalId, lower and
    /// upper corner, and the quadrature nodes and weights mapped to the element
    /// (one node in the direction normal to the side).
    std::vector<real_t> record(const iter & it, const gsGaussRule<real_t> & qr)
    {
        std::vector<real_t> r;
        r.push_back(static_cast<real_t>(it.id()));
        r.push_back(static_cast<real_t>(it.side().index()));
        r.push_back(static_cast<real_t>(it.adjacentVolumeLocalId()));

        const gsVector<real_t> lo = it.lowerCorner(), up = it.upperCorner();
        r.insert(r.end(), lo.data(), lo.data() + lo.size());
        r.insert(r.end(), up.data(), up.data() + up.size());

        gsMatrix<real_t> nodes;
        gsVector<real_t> weights;
        qr.mapTo(lo, up, nodes, weights);
        r.insert(r.end(), nodes.data(), nodes.data() + nodes.size());
        r.insert(r.end(), weights.data(), weights.data() + weights.size());
        return r;
    }

    /// Records of all elements from the current position of \a it up to the
    /// end of the sweep over \a side. The iterator is advanced in place (a
    /// by-value parameter would copy it, i.e. call clone()).
    std::vector<std::vector<real_t> > walk(iter & it, const domPtr & dom,
                                           const boxSide & side,
                                           const gsGaussRule<real_t> & qr)
    {
        std::vector<std::vector<real_t> > seq;
        for (; it != dom->endBdr(side); ++it)
            seq.push_back(record(it, qr));
        return seq;
    }

    /// Records the elements a fresh sweep over \a side visits after \a k
    /// increments. Only operator++ is used, never a copy, so the reference
    /// does not depend on clone().
    std::vector<std::vector<real_t> > reference(const domPtr & dom,
                                                const boxSide & side, index_t k,
                                                const gsGaussRule<real_t> & qr)
    {
        iter it = dom->beginBdr(side);
        for (index_t i = 0; i < k; ++i)
            ++it;
        return walk(it, dom, side, qr);
    }

    /// Checks that a copy of the iterator on \a side, taken after \a k
    /// increments, visits exactly the elements of the reference sweep, of
    /// which at least \a minRemaining must be left after the copy point.
    void checkSide(const domPtr & dom, const boxSide & side, index_t k,
                   size_t minRemaining)
    {
        // One node normal to the side, so each boundary element maps to a face.
        const gsGaussRule<real_t> qr(*dom, 1.0, 1, side.direction());

        const std::vector<std::vector<real_t> > ref = reference(dom, side, k, qr);

        iter it = dom->beginBdr(side);
        for (index_t i = 0; i < k; ++i)
            ++it;
        iter c(it);
        const std::vector<std::vector<real_t> > got = walk(c, dom, side, qr);

        // The sweep must not be empty for the comparison to mean anything.
        CHECK(ref.size() >= minRemaining);
        CHECK_EQUAL(ref.size(), got.size());
        for (size_t e = 0; e < std::min(ref.size(), got.size()); ++e)
        {
            CHECK_EQUAL(ref[e].size(), got[e].size());
            // Both sweeps do identical arithmetic on the same knots: bitwise equality.
            CHECK(ref[e] == got[e]);
        }
    }
    } // namespace

    // Test 1: a copy of a tensor boundary iterator made after one increment
    // visits the same remaining elements as a fresh sweep advanced once.
    // Expected values: the reference sweep, which uses only operator++. All four
    // sides of the 4x2 domain are covered, so both par = 0 (west, south) and
    // par = 1 (east, north) are exercised. West and east have 2 elements, so one
    // is left after the copy point; south and north have 4, so three are left.
    TEST(clone_2d_all_sides)
    {
        gsTensorBSplineBasis<2, real_t> b(unitKnots(4), unitKnots(2));
        domPtr dom = b.domain();
        for (index_t s = 1; s <= 4; ++s)
            checkSide(dom, boxSide(s), 1, s <= 2 ? 1 : 3);
    }

    // Test 2: the same on the 2x3x4 domain, sides 3 and 4 (south, north). The
    // fixed direction is 1, a middle direction, so the loops over the directions
    // above and below the fixed one are both non-empty.
    TEST(clone_3d_middle_direction)
    {
        gsTensorBSplineBasis<3, real_t> b(unitKnots(2), unitKnots(3), unitKnots(4));
        domPtr dom = b.domain();
        checkSide(dom, boxSide(3), 1, 2);
        checkSide(dom, boxSide(4), 1, 2);
    }

    // Test 3: literal anchor. The south side (side 3) of the 4x2 domain has the
    // adjacent volume ids {0,1,2,3}; after one increment the copy yields {1,2,3}.
    // The literals are element ids: the domain numbers its elements with direction
    // 0 fastest, so the south row (j = 0) is the elements 0, 1, 2, 3.
    TEST(clone_2d_south_literal)
    {
        gsTensorBSplineBasis<2, real_t> b(unitKnots(4), unitKnots(2));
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
        CHECK_ARRAY_EQUAL(expected, got, std::min(expected.size(), got.size()));
    }

    // Test 4: independence. Right after the copy the original is advanced to the
    // end of the sweep: the copy keeps its id and corners. Then the original is
    // destroyed: the copy still yields the full remaining sequence, equal to the
    // reference sweep after one increment.
    TEST(clone_independent_of_original)
    {
        gsTensorBSplineBasis<2, real_t> b(unitKnots(4), unitKnots(2));
        domPtr dom = b.domain();
        const boxSide side(3);
        const gsGaussRule<real_t> qr(*dom, 1.0, 1, side.direction());
        const std::vector<std::vector<real_t> > ref = reference(dom, side, 1, qr);

        std::unique_ptr<iter> orig(new iter(dom->beginBdr(side)));
        ++(*orig);
        iter c(*orig);

        const size_t id = c.id();
        const gsVector<real_t> lo = c.lowerCorner(), up = c.upperCorner();

        // Advance the original to the end of its sweep.
        while (*orig != dom->endBdr(side))
            ++(*orig);

        CHECK_EQUAL(id, c.id());
        // Exact by construction: lo and up were read from this same copy
        // before the original advanced, so a copy that does not share state
        // with the original recomputes the same values from the same knots.
        CHECK(lo == c.lowerCorner());
        CHECK(up == c.upperCorner());

        // Destroy the original; the copy must not depend on it.
        orig.reset();

        const std::vector<std::vector<real_t> > got = walk(c, dom, side, qr);
        CHECK(ref.size() >= 3);
        // Exact by construction: the reference sweep and the copy's walk do
        // identical arithmetic on the same knots: bitwise equality.
        CHECK(ref == got);
    }
}
