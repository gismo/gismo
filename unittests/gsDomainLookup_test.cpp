/** @file gsDomainLookup_test.cpp

    @brief Tests the element lookups of the domain classes: point location
    (elementIndex), the local-to-global element id (globalElementId) and the
    volume element adjacent to a boundary face (adjacentVolumeLocalId).

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): Hugo Verhelst
**/

#include "gismo_unittest.h"

#include <gsDomain/gsCompositeDomain.h>

SUITE(gsDomainLookup_test)
{
    typedef gsDomain<real_t>::Ptr domPtr;

    /// A domain that overrides none of the lookups, so that the defaults of
    /// gsDomain are in effect.
    class gsNoLookupDomain : public gsDomain<real_t>
    {
    public:
        iterator beginAll() const override { return this->endAll(); }
        size_t numElements() const override { return 0; }
        short_t dim() const override { return 1; }
    };

    // Test 1: gsKnotVector::elementIndex is uFind(u).uIndex(). Knots
    // {0,0,0,1/4,1/2,1/2,1,1,1} have the three elements [0,1/4), [1/4,1/2),
    // [1/2,1]. Expected values: a point on an interior knot belongs to the
    // element on its right (half-open cells), the doubled knot 1/2 does not
    // create an empty element, and the upper end 1 is clamped into the last
    // element. All knots are dyadic, so the comparisons are exact.
    TEST(knot_vector_element_index)
    {
        std::vector<real_t> knots = { 0, 0, 0, 0.25, 0.5, 0.5, 1, 1, 1 };
        gsKnotVector<real_t> kv(knots, 2);
        CHECK_EQUAL(3u, kv.numElements());

        // call through the virtual interface of gsDomain
        const gsDomain<real_t> & dom = kv;
        gsVector<real_t> u(1);

        const real_t pts[] = { 0, 0.1, 0.25, 0.4, 0.5, 0.75, 1 };
        const index_t ids[] = { 0, 0, 1, 1, 2, 2, 2 };
        for (index_t k = 0; k != 7; ++k)
        {
            u << pts[k];
            CHECK_EQUAL(ids[k], dom.elementIndex(0, u));
        }
        // the patch argument is ignored by a single-piece domain
        u << 0.4;
        CHECK_EQUAL(index_t(1), kv.elementIndex(5, u));
    }

    // Test 2: gsTensorDomain::elementIndex on 4x2 elements. The id is
    // i + 4j (direction 0 fastest), where i and j are the element indices in
    // x and y. Expected values: (a) the id that a beginAll() sweep assigns to
    // each element, looked up at the element centre; (b) hand-computed
    // literals, with half-open cells (0.25 is in element i = 1, 0.5 in j = 1)
    // and the upper corner (1,1) clamped into the last element, id 7;
    // (c) a tensor domain does not override globalElementId, so it is the
    // identity.
    TEST(tensor_2d_element_index)
    {
        // Degree 1 with 4 and 2 uniform elements on [0,1] (n elements: n-1 single interior knots, end knots of multiplicity 2).
        gsTensorBSplineBasis<2, real_t> b(gsKnotVector<real_t>(0, 1, 3, 2),
                                          gsKnotVector<real_t>(0, 1, 1, 2));
        domPtr dom = b.domain();
        gsVector<real_t> p(2);

        // (a) Every element's centre maps back to the id beginAll() gives it; 4*2 = 8 elements.
        index_t count = 0;
        for (auto it = dom->beginAll(); it != dom->endAll(); ++it, ++count)
        {
            p = (it.lowerCorner() + it.upperCorner()) / 2;
            CHECK_EQUAL((index_t)it.id(), dom->elementIndex(0, p));
        }
        CHECK_EQUAL(8, count);

        // (b) Hand-computed ids i + 4j, points on knots and the domain corners included.
        const real_t xy[7][2] = { {0, 0}, {0.25, 0}, {0.3, 0.5}, {0.9, 0.2}, {1, 1}, {1, 0}, {0, 1} };
        const index_t xyIds[7] = { 0, 1, 5, 3, 7, 3, 4 };
        for (index_t k = 0; k != 7; ++k)
        {
            p << xy[k][0], xy[k][1];
            CHECK_EQUAL(xyIds[k], dom->elementIndex(0, p));
        }

        // (c) Identity default of globalElementId on a single-piece domain.
        for (index_t k = 0; k != 8; ++k)
            CHECK_EQUAL(k,dom->globalElementId(0, k));
    }

    // Test 3: the same for 2x3x4 elements, with distinct counts so that a
    // wrong stride shows. The id is i + 2(j + 3k). Expected values: (a) the
    // beginAll() ids at the element centres; (b) hand-computed literals, among
    // them the upper corner (1,1,1) with id 23 and the point y = 0.5, which
    // lies in the second y-element [1/3,2/3).
    TEST(tensor_3d_element_index)
    {
        // Degree 1 with 2, 3 and 4 uniform elements on [0,1] in the three directions.
        gsTensorBSplineBasis<3, real_t> b(gsKnotVector<real_t>(0, 1, 1, 2),
                                          gsKnotVector<real_t>(0, 1, 2, 2),
                                          gsKnotVector<real_t>(0, 1, 3, 2));
        domPtr dom = b.domain();
        gsVector<real_t> p(3);

        // (a) Every element's centre maps back to its beginAll() id; 2*3*4 = 24 elements.
        index_t count = 0;
        for (auto it = dom->beginAll(); it != dom->endAll(); ++it, ++count)
        {
            p = (it.lowerCorner() + it.upperCorner()) / 2;
            CHECK_EQUAL((index_t)it.id(), dom->elementIndex(0, p));
        }
        CHECK_EQUAL(24, count);

        // (b) Hand-computed ids i + 2(j + 3k), the corners (0,0,0), (1,1,0) and (1,1,1) included.
        const real_t xyz[6][3] = { {0, 0, 0}, {1, 1, 1}, {0.75, 0, 0}, {0, 0.5, 0}, {0, 0, 0.25}, {1, 1, 0} };
        const index_t xyzIds[6] = { 0, 23, 1, 2, 6, 5 };
        for (index_t k = 0; k != 6; ++k)
        {
            p << xyz[k][0], xyz[k][1], xyz[k][2];
            CHECK_EQUAL(xyzIds[k], dom->elementIndex(0, p));
        }
    }

    // Test 4: adjacentVolumeLocalId on the faces of the 4x2 domain. The
    // boundary sweep runs over the remaining direction. Expected values: the
    // beginAll() ids i + 4j of the volume elements next to each face, in sweep
    // order: west (side 1) is i = 0, east (2) is i = 3, south (3) is j = 0,
    // north (4) is j = 1.
    TEST(tensor_2d_adjacent_volume)
    {
        gsTensorBSplineBasis<2, real_t> b(gsKnotVector<real_t>(0, 1, 3, 2),
                                          gsKnotVector<real_t>(0, 1, 1, 2));
        domPtr dom = b.domain();

        // Expected ids per side 1..4 (west, east, south, north), in sweep order.
        const std::vector<index_t> expected[4] = {
            { 0, 4 }, { 3, 7 }, { 0, 1, 2, 3 }, { 4, 5, 6, 7 } };

        // Collect the ids along each side; compare the length, then the sequence.
        for (index_t s = 1; s <= 4; ++s)
        {
            std::vector<index_t> got;
            for (auto it = dom->beginBdr(boxSide(s)); it != dom->endBdr(boxSide(s)); ++it)
                got.push_back(it.adjacentVolumeLocalId());
            CHECK_EQUAL(expected[s - 1].size(), got.size());
            CHECK_ARRAY_EQUAL(expected[s - 1], got, std::min(expected[s - 1].size(), got.size()));
        }
    }

    // Test 5: adjacentVolumeLocalId on all six sides of the 2x3x4 domain.
    // Expected values: the face counts (west/east 3*4, south/north 2*4,
    // front/back 2*3), and for every face the beginAll() id of the volume
    // element whose closed box contains the face centre. The face centre lies
    // on the boundary of exactly one volume element, because in the two
    // tangential directions it is the centre of an element and in the normal
    // direction it is the domain end 0 or 1; the match is found by brute
    // force over the beginAll() sweep and its uniqueness is asserted.
    TEST(tensor_3d_adjacent_volume)
    {
        gsTensorBSplineBasis<3, real_t> b(gsKnotVector<real_t>(0, 1, 1, 2),
                                          gsKnotVector<real_t>(0, 1, 2, 2),
                                          gsKnotVector<real_t>(0, 1, 3, 2));
        domPtr dom = b.domain();

        // Tolerance for comparing the face centre with element corners that stem from the same knots.
        const real_t cornerTol = 10 * math::limits::epsilon();

        // Expected face counts per side 1..6: the product of the two tangential element counts.
        const index_t faces[6] ={ 12, 12, 8, 8, 6, 6 };
        for (index_t s = 1; s <= 6; ++s)
        {
            index_t nFaces = 0;
            for (auto it = dom->beginBdr(boxSide(s)); it != dom->endBdr(boxSide(s)); ++it, ++nFaces)
            {
                // Oracle: the unique beginAll() element whose closed box contains the face centre.
                const gsVector<real_t> c = (it.lowerCorner() + it.upperCorner()) / 2;
                index_t matches = 0, owner = -1;
                for (auto v = dom->beginAll(); v != dom->endAll(); ++v)
                {
                    const gsVector<real_t> lo = v.lowerCorner(), up = v.upperCorner();
                    bool inside = true;
                    for (index_t d = 0; d != 3; ++d)
                        inside = inside && lo[d] - cornerTol <= c[d] && c[d] <= up[d] + cornerTol;
                    if (inside)
                    {
                        ++matches;
                        owner = v.id();
                    }
                }
                CHECK_EQUAL(1, matches);
                CHECK_EQUAL(owner, it.adjacentVolumeLocalId());
            }
            CHECK_EQUAL(faces[s - 1], nFaces);
        }
    }

    // Test 6: gsCompositeDomain::globalElementId and elementIndex. The global
    // id is the number of elements on the preceding pieces plus the local id.
    // Expected values: (a) the running id of beginAll() for every element,
    // from both lookups; (b) literals from the offsets 0 (piece 0, 2 elements)
    // and 2 (piece 1, 8 elements), with the piece-local ids of test 2 for
    // piece 1 (0.25,0.5 is local element 5, (1,1) the last, local 7);
    // (c) the same round trip for a composite built from a multibasis, whose
    // constructor builds the offsets separately.
    TEST(composite_global_id)
    {
        // Two tensor pieces on [0,1]^2 (2x1 and 4x2 elements) tagged 0 and 1; the pieces refer to their bases.
        gsTensorBSplineBasis<2, real_t> b0(gsKnotVector<real_t>(0, 1, 1, 2),
                                           gsKnotVector<real_t>(0, 1, 0, 2));
        gsTensorBSplineBasis<2, real_t> b1(gsKnotVector<real_t>(0, 1, 3, 2),
                                           gsKnotVector<real_t>(0, 1, 1, 2));
        std::vector<domPtr> pieces;
        pieces.push_back(b0.domain());
        pieces.push_back(b1.domain());
        pieces[0]->setPatchIndex(0);
        pieces[1]->setPatchIndex(1);
        gsCompositeDomain<real_t> dom(pieces);
        gsVector<real_t> p(2);

        // (a) Round trip on the list constructor: for every element the global id from (patch, local id) and the
        // id looked up at the element centre both equal the running id of the sweep; 2 + 8 = 10 elements.
        index_t count = 0;
        for (auto it = dom.beginAll(); it != dom.endAll(); ++it, ++count)
        {
            p = (it.lowerCorner() + it.upperCorner()) / 2;
            CHECK_EQUAL((index_t)it.id(),
                        dom.globalElementId(it.patchIndex(), it.localId()));
            CHECK_EQUAL((index_t)it.id(), dom.elementIndex(it.patchIndex(), p));
        }
        CHECK_EQUAL(10, count);

        // (b) Literals from the offsets 0 and 2; piece-1 local ids as in test 2.
        CHECK_EQUAL(0, dom.globalElementId(0, 0));
        CHECK_EQUAL(1, dom.globalElementId(0, 1));
        CHECK_EQUAL(2, dom.globalElementId(1, 0));
        CHECK_EQUAL(9, dom.globalElementId(1, 7));
        p << 0.5, 0;
        CHECK_EQUAL(1, dom.elementIndex(0, p));
        p << 0.25, 0.5;
        CHECK_EQUAL(7, dom.elementIndex(1, p));
        p << 1, 1;
        CHECK_EQUAL(9, dom.elementIndex(1, p));

        // (c) Round trip on the multibasis constructor, which builds its offsets separately.
        gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1);
        gsMultiBasis<real_t> mb(mp);
        mb.uniformRefine();
        gsCompositeDomain<real_t> mdom(mb);
        index_t mcount = 0;
        for (auto it = mdom.beginAll(); it != mdom.endAll(); ++it, ++mcount)
        {
            p = (it.lowerCorner() + it.upperCorner()) / 2;
            CHECK_EQUAL((index_t)it.id(),
                        mdom.globalElementId(it.patchIndex(), it.localId()));
            CHECK_EQUAL((index_t)it.id(), mdom.elementIndex(it.patchIndex(), p));
        }
        CHECK_EQUAL((index_t)mdom.numElements(), mcount);
        CHECK(mdom.numElements() > 2);
    }

    // Test 7: the defaults. A domain without overrides has no point lookup
    // (-1) and an identity local-to-global map, whatever the patch. Iterators
    // that do not override adjacentVolumeLocalId, here the beginAll() sweep of
    // a tensor domain, report -1.
    TEST(base_defaults)
    {
        // gsDomain defaults on a domain without overrides: no point lookup, identity id map.
        gsNoLookupDomain none;
        gsVector<real_t> p(2);
        p << 0.5, 0.5;
        CHECK_EQUAL(-1, none.elementIndex(0, p));
        CHECK_EQUAL(7, none.globalElementId(3, 7));
        CHECK_EQUAL(0, none.globalElementId(0, 0));

        gsTensorBSplineBasis<2, real_t> b(gsKnotVector<real_t>(0, 1, 3, 2),
                                          gsKnotVector<real_t>(0, 1, 1, 2));
        domPtr dom = b.domain();
        // gsDomainIterator default on a volume iterator: -1 for all 8 elements.
        index_t count = 0;
        for (auto it = dom->beginAll(); it != dom->endAll(); ++it, ++count)
            CHECK_EQUAL(-1,it.adjacentVolumeLocalId());
        CHECK_EQUAL(8, count);
    }

    // Test 8: a composite with empty pieces in front, in the middle and at the
    // end: {empty, 2 elements, empty, 8 elements, empty}. The offsets are
    // 0,0,2,2,10,10 (equal consecutive entries for an empty piece). Expected
    // values: the sweep skips the empty pieces and visits 2 + 8 elements with
    // the running ids 0..9; the literals use the offsets 0 (patch 1) and 2
    // (patch 3) and the piece-local ids of test 6.
    TEST(composite_empty_pieces)
    {
        // Pieces {empty, b0, empty, b1, empty}, each tagged with its list position, the patch argument of the lookups.

        gsTensorBSplineBasis<2, real_t> b0(gsKnotVector<real_t>(0, 1, 1, 2),
                                           gsKnotVector<real_t>(0, 1, 0, 2));
        gsTensorBSplineBasis<2, real_t> b1(gsKnotVector<real_t>(0, 1, 3, 2),
                                           gsKnotVector<real_t>(0, 1, 1, 2));
        std::vector<domPtr> pieces = { domPtr(new gsNoLookupDomain), b0.domain(),
                                       domPtr(new gsNoLookupDomain), b1.domain(),
                                       domPtr(new gsNoLookupDomain) };
        for (size_t k = 0; k != pieces.size(); ++k)
            pieces[k]->setPatchIndex(k);
        gsCompositeDomain<real_t> dom(pieces);
        gsVector<real_t> p(2);

        // The sweep skips the three empty pieces (2 + 8 = 10 elements, ids 0..9); the literals use offsets 0 and 2.
        index_t count = 0;
        for (auto it = dom.beginAll(); it != dom.endAll(); ++it, ++count)
        {
            p = (it.lowerCorner() + it.upperCorner()) / 2;
            CHECK_EQUAL((index_t)it.id(),
                        dom.globalElementId(it.patchIndex(), it.localId()));
            CHECK_EQUAL((index_t)it.id(), dom.elementIndex(it.patchIndex(), p));
        }
        CHECK_EQUAL(10, count);
        CHECK_EQUAL(0, dom.globalElementId(1, 0));
        CHECK_EQUAL(1, dom.globalElementId(1, 1));
        CHECK_EQUAL(2, dom.globalElementId(3, 0));
        CHECK_EQUAL(9, dom.globalElementId(3, 7));
        p << 0.5, 0;
        CHECK_EQUAL(1, dom.elementIndex(1, p));
        p << 0.25, 0.5;
        CHECK_EQUAL(7, dom.elementIndex(3, p));
        p << 1, 1;
        CHECK_EQUAL(9, dom.elementIndex(3, p));
    }

    // Test 9: the multipatch constructor. BSplineSquareGrid(2,1) gives two
    // patches on [0,1]^2 with one element each; uniformRefine makes it 2x2
    // elements per patch (local id i + 2j), so the offsets are 0,4,8. Expected
    // values: 8 elements in the sweep, piece i tagged i, and hand-computed
    // literals: patch 1 starts at 4, (0.75,0.25) is local element 1,
    // (0.25,0.75) is local element 2 on patch 1 (global 4 + 2 = 6) and the
    // upper corner (1,1) clamps into the last element (global 7).
    TEST(composite_multipatch)
    {
        // Two patches refined to 2x2 elements each; mp outlives dom, whose pieces refer to its bases.
        gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1);
        mp.uniformRefine();
        gsCompositeDomain<real_t> dom(mp);
        gsVector<real_t> p(2);

        // Round trip over both patches, the constructor's tag of piece 1, then the hand-computed literals.
        index_t count = 0;
        for (auto it = dom.beginAll(); it != dom.endAll(); ++it, ++count)
        {
            p = (it.lowerCorner() + it.upperCorner()) / 2;
            CHECK_EQUAL((index_t)it.id(),
                        dom.globalElementId(it.patchIndex(), it.localId()));
            CHECK_EQUAL((index_t)it.id(), dom.elementIndex(it.patchIndex(), p));
        }
        CHECK_EQUAL(8, count);
        CHECK_EQUAL(1, dom.subdomain(1)->patchIndex());
        CHECK_EQUAL(4, dom.globalElementId(1, 0));
        CHECK_EQUAL(7, dom.globalElementId(1, 3));
        p << 0.75, 0.25;
        CHECK_EQUAL(1, dom.elementIndex(0, p));
        p << 0.25, 0.75;
        CHECK_EQUAL(6, dom.elementIndex(1, p));
        p << 1, 1;
        CHECK_EQUAL(7, dom.elementIndex(1, p));
    }

    // Test 10: a piece that keeps the gsDomain default elementIndex (no
    // lookup) gives -1, and the composite passes the -1 through instead of
    // mapping it to a global id. The no-lookup piece also has 0 elements, but
    // that is not what is tested: the composite returns -1 before it looks at
    // the piece's size. Expected values: -1 on the no-lookup piece 1; the
    // control on piece 0 (2x1 elements, (0.5,0) in element 1, offset 0) is 1.
    TEST(composite_no_lookup_piece)
    {
        // The two pieces of test 6, with piece 1 replaced by a no-lookup domain under the same tag.
        gsTensorBSplineBasis<2, real_t> b0(gsKnotVector<real_t>(0, 1, 1, 2),
                                           gsKnotVector<real_t>(0, 1, 0, 2));
        std::vector<domPtr> pieces;
        pieces.push_back(b0.domain());
        pieces.push_back(domPtr(new gsNoLookupDomain));
        pieces[0]->setPatchIndex(0);
        pieces[1]->setPatchIndex(1);
        gsCompositeDomain<real_t> dom(pieces);
        gsVector<real_t> p(2);

        // The no-lookup piece gives -1 and the composite passes it through; piece 0 still maps (0.5,0) to element 1.
        p << 0.5, 0.5;
        CHECK_EQUAL(-1, dom.elementIndex(1, p));
        p << 0.5, 0;
        CHECK_EQUAL(1,  dom.elementIndex(0, p));
    }

}
