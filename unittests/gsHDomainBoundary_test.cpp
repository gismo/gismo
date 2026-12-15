/** @file gsHDomainBoundary_test.cpp

    @brief Tests the boundary elements of THB-spline domains: strided
    boundary sweeps (it += n) and numElementsBdr() under anisotropic
    manual levels.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
**/

#include "gismo_unittest.h"

SUITE(gsHDomainBoundary_test)
{
    typedef gsDomain<real_t>::iterator domIt;

    // A strided sweep "it += tid; it < end; it += n" (the OpenMP form of
    // gsAssembler::apply) over a boundary side that spans several leaves
    // must visit, at id k, the k-th element of the ++ sweep of the same
    // side, for n = 1..4 and every start offset tid < n; over all tid it
    // must visit every boundary element exactly once. The reference is the
    // ++ sweep (corners recorded per element), and the iterator id is only
    // the position key into it. The number of boundary elements per side is
    // pinned by bdrCounts and, independently of the boundary iterators,
    // compared with the number of beginAll() elements whose closed box
    // touches the side (all corners are binary fractions, so the
    // comparisons are exact).
    //
    // Fixtures (all coordinates are binary fractions):
    //  0: 2D, degree 1, 4x4 level-0 cells, automatic levels, level 1 on
    //     [0,1/4]^2 and on [1/2,1]x[1/4,1/2], level 2 on [0,1/8]^2.
    //     West (x = 0): two level-2 cells, one level-1 cell [1/8,1/4], three
    //     level-0 cells = 6. East: four rows, the row y in [1/4,1/2] holds
    //     two level-1 cells instead of one = 5. South: as west = 6.
    //     North: four level-0 cells = 4.
    //  1: 2D, manual levels, level 1 adds knots 3/8 and 7/8 in both
    //     directions; [1/4,1/2]^2 splits into 4 cells and [3/4,1]x[0,1/4]
    //     into 2. West = 4 (untouched), east = 4 (the split cell lies in
    //     y in [0,1/4] and is cut only in x), south = 5 (the cell
    //     [3/4,1]x[0,1/4] is cut in x), north = 4.
    //  2: 3D, degree 1, 2x2x2 level-0 cells, automatic levels, level 1 on
    //     [0,1/2]^3 and on [1/2,1]x[0,1/2]x[1/2,1], level 2 on [0,1/4]^3.
    //     West: quadrant [0,1/2]^2 holds 3 level-1 + 4 level-2 cells = 7,
    //     plus three level-0 cells = 10; the other sides follow likewise
    //     and are confirmed by the touching count.
    //  3: 3D, manual levels, level 1 adds knot 1/4 in every direction;
    //     [0,1/2]^3 splits into 8 cells, [1/2,1]^3 is one cell. A side at 0
    //     meets one split quadrant (4 cells) and three level-0 cells = 7; a
    //     side at 1 meets the one cell of [1/2,1]^3 and three level-0 cells
    //     = 4.
    TEST(beginBdr_strided_sweep)
    {
        // Fixture 0: 2D THB basis with automatic levels, 4x4 level-0 cells,
        // refined to level 1 on two boxes and to level 2 on [0,1/8]^2.
        gsKnotVector<real_t> kv2(0, 1, 3, 2);
        gsTHBSplineBasis<2, real_t> b0(gsTensorBSplineBasis<2, real_t>(kv2, kv2));
        b0.refineElements({1, 0,0, 2,2,   2, 0,0, 2,2,   1, 4,2, 8,4});

        // Fixture 1: 2D THB basis with manual levels; level 1 adds the knots
        // 3/8 and 7/8 in both directions, and two boxes are refined to it.
        gsKnotVector<real_t> kv1(0, 1, 3, 2), kv1fine = kv1;
        kv1fine.insert(0.375);
        kv1fine.insert(0.875);
        gsTHBSplineBasis<2, real_t> b1(gsTensorBSplineBasis<2, real_t>(kv1, kv1), true);
        b1.addLevel(gsTensorBSplineBasis<2, real_t>(kv1fine, kv1fine));
        b1.refineElements({1, 2,2, 4,4,   1, 6,0, 8,2});

        // Fixture 2: 3D THB basis with automatic levels, 2x2x2 level-0
        // cells, refined to level 1 on two boxes and to level 2 on [0,1/4]^3.
        gsKnotVector<real_t> kv3(0, 1, 1, 2);
        gsTHBSplineBasis<3, real_t> b2(gsTensorBSplineBasis<3, real_t>(kv3, kv3, kv3));
        b2.refineElements({1, 0,0,0, 2,2,2,   2, 0,0,0, 2,2,2,   1, 2,0,2, 4,2,4});

        // Fixture 3: 3D THB basis with manual levels; level 1 adds the knot
        // 1/4 in every direction, and [0,1/2]^3 and [1/2,1]^3 are refined to it.
        gsKnotVector<real_t> kv4(0, 1, 1, 2), kv4fine = kv4;
        kv4fine.insert(0.25);
        gsTHBSplineBasis<3, real_t> b3(gsTensorBSplineBasis<3, real_t>(kv4, kv4, kv4), true);
        b3.addLevel(gsTensorBSplineBasis<3, real_t>(kv4fine, kv4fine, kv4fine));
        b3.refineElements({1, 0,0,0, 2,2,2,   1, 2,2,2, 4,4,4});

        // The four fixtures are swept side by side: 4 sides in 2D, 6 in 3D.
        gsDomain<real_t>::Ptr doms[4] = {b0.domain(), b1.domain(),
                                         b2.domain(), b3.domain()};
        const index_t nSides[4] = {4, 4, 6, 6};
        const boxSide allSides[6] = {boundary::west, boundary::east,
                                     boundary::south, boundary::north,
                                     boundary::front, boundary::back};
        // Boundary elements per side (west, east, south, north, front, back).
        const index_t bdrCounts[4][6] = {{6, 5, 6, 4}, {4, 4, 5, 4},
                                         {10, 7, 13, 4, 10, 7}, {7, 4, 7, 4, 7, 4}};

        // Every side f, s of every fixture.
        for (index_t f = 0; f != 4; ++f)
        {
            for (index_t s = 0; s != nSides[f]; ++s)
            {
                // Reference: the ++ sweep, with the corners of each element.
                std::vector<gsVector<real_t> > refLow, refUp;
                const domIt end = doms[f]->endBdr(allSides[s]);
                for (domIt it = doms[f]->beginBdr(allSides[s]); it < end; ++it)
                {
                    refLow.push_back(it.lowerCorner());
                    refUp.push_back(it.upperCorner());
                }
                const index_t N = refLow.size();

                // Pinned count, and the independent touching count: elements
                // of beginAll() whose lower (west, south, front) or upper
                // (east, north, back) corner lies on the side.
                CHECK_EQUAL(bdrCounts[f][s], N);
                CHECK_EQUAL(N, (index_t)doms[f]->numElementsBdr(allSides[s]));
                const index_t dir = s / 2;
                index_t touching = 0;
                const domIt endAll = doms[f]->endAll();
                for (domIt it = doms[f]->beginAll(); it != endAll; ++it)
                    touching += (s % 2 == 0) ? (it.lowerCorner()[dir] == 0)
                                             : (it.upperCorner()[dir] == 1);
                CHECK_EQUAL(touching, N);
                // The largest stride n = 4 starts at offsets tid = 0..3;
                // N >= 4 makes every such start land on an element, so no
                // strided pass below starts past the end.
                CHECK(N >= 4);

                for (index_t n = 1; n <= 4; ++n)
                {
                    for (index_t tid = 0; tid != n; ++tid)
                    {
                        domIt it = doms[f]->beginBdr(allSides[s]);
                        for (it += tid; it < end; it += n)
                        {
                            const index_t k = it.id();
                            // The strided step lands on position tid + j*n.
                            // refLow/refUp are bitwise copies of the corners
                            // recorded by the ++ sweep above, taken from the
                            // same knot values, so tolerance 0 is exact.
                            CHECK((it.lowerCorner() - refLow[k]).isZero(0));
                            CHECK((it.upperCorner() - refUp[k]).isZero(0));
                        }
                    }
                }
            }
        }
    }

    // "it += 0" keeps the element; one stride from the first boundary
    // element to the last lands on it; past the end, reset() restarts the
    // sweep. The reference is the ++ sweep of the same side (corners
    // recorded per element). Fixtures as in beginBdr_strided_sweep (2D with
    // automatic levels, 3D with manual levels).
    TEST(beginBdr_stride_zero_and_last)
    {
        // 2D THB basis with automatic levels (fixture 0 of
        // beginBdr_strided_sweep): 4x4 level-0 cells, three refined boxes.
        gsKnotVector<real_t> kv2(0, 1, 3, 2);
        gsTHBSplineBasis<2, real_t> b0(gsTensorBSplineBasis<2, real_t>(kv2, kv2));
        b0.refineElements({1, 0,0, 2,2,   2, 0,0, 2,2,   1, 4,2, 8,4});

        // 3D THB basis with manual levels (fixture 3 of beginBdr_strided_sweep):
        // level 1 adds the knot 1/4 in every direction and two boxes use it.
        gsKnotVector<real_t> kv4(0, 1, 1, 2), kv4fine = kv4;
        kv4fine.insert(0.25);
        gsTHBSplineBasis<3, real_t> b3(gsTensorBSplineBasis<3, real_t>(kv4, kv4, kv4), true);
        b3.addLevel(gsTensorBSplineBasis<3, real_t>(kv4fine, kv4fine, kv4fine));
        b3.refineElements({1, 0,0,0, 2,2,2,   1, 2,2,2, 4,4,4});

        // The two fixtures are swept side by side: 4 sides in 2D, 6 in 3D.
        gsDomain<real_t>::Ptr doms[2] = {b0.domain(), b3.domain()};
        const index_t nSides[2] = {4, 6};
        const boxSide allSides[6] = {boundary::west, boundary::east,
                                     boundary::south, boundary::north,
                                     boundary::front, boundary::back};

        for (index_t f = 0; f != 2; ++f)
            for (index_t s = 0; s != nSides[f]; ++s)
            {
                // Reference: the ++ sweep, with the corners of each element.
                std::vector<gsVector<real_t> > refLow, refUp;
                const domIt end = doms[f]->endBdr(allSides[s]);
                for (domIt it = doms[f]->beginBdr(allSides[s]); it < end; ++it)
                {
                    refLow.push_back(it.lowerCorner());
                    refUp.push_back(it.upperCorner());
                }
                const index_t N = refLow.size();
                // The first, second and last (N-1) element compared below
                // are distinct positions only for N >= 3.
                CHECK(N >= 3);

                // A zero stride stays on the first element, and again on the
                // second. refLow/refUp are bitwise copies of the corners
                // recorded by the ++ sweep above, taken from the same knot
                // values, so tolerance 0 is exact in all comparisons below.
                domIt it = doms[f]->beginBdr(allSides[s]);
                it += 0;
                CHECK((it.lowerCorner() - refLow[0]).isZero(0));
                CHECK((it.upperCorner() - refUp[0]).isZero(0));
                ++it;
                it += 0;
                CHECK((it.lowerCorner() - refLow[1]).isZero(0));
                CHECK((it.upperCorner() - refUp[1]).isZero(0));

                // One stride of N-1 from the first element lands on the last.
                domIt last = doms[f]->beginBdr(allSides[s]);
                last += N - 1;
                CHECK((last.lowerCorner() - refLow[N-1]).isZero(0));
                CHECK((last.upperCorner() - refUp[N-1]).isZero(0));

                // A stride past the end, then reset(), is the first element again.
                last += 3;
                last.reset();
                CHECK((last.lowerCorner() - refLow[0]).isZero(0));
                CHECK((last.upperCorner() - refUp[0]).isZero(0));
            }
    }

    // numElementsBdr() on a THB domain whose manual levels insert different
    // knots in x and in y. Level 0 has knots 0, 1/4, .., 1 in both
    // directions; level 1 adds 3/8 in x only and 5/8 in y only (level-1
    // dyadic indices 0,2,3,4,6,8 in x and 0,2,4,5,6,8 in y). The box
    // [1/4,1/2]x[0,1/4] splits at x = 3/8 into 2 cells, [0,1/4]x[1/2,3/4]
    // at y = 5/8 into 2 cells, so there are 16 - 2 + 4 = 18 elements. The
    // expected counts 5, 4, 5, 4 for west, east, south, north: every side
    // has four level-0 cells, and on west and south one of them is replaced
    // by the two cells of a split level-1 box (y = 5/8 on west, x = 3/8 on
    // south). Each count is also compared with the number of beginAll()
    // elements whose closed box touches the side (all corners are binary
    // fractions, so the comparisons are exact); that reference does not use
    // numElementsBdr().
    TEST(numElementsBdr_anisotropic_manual_levels)
    {
        // Level 0: 4x4 cells; level 1 inserts 3/8 in x and 5/8 in y. The two
        // refined boxes, in level-1 dyadic indices, are [1/4,1/2]x[0,1/4]
        // and [0,1/4]x[1/2,3/4].
        gsKnotVector<real_t> kv0(0, 1, 3, 2), kvx = kv0, kvy = kv0;
        kvx.insert(0.375);
        kvy.insert(0.625);
        gsTHBSplineBasis<2, real_t> basis(gsTensorBSplineBasis<2, real_t>(kv0, kv0), true);
        basis.addLevel(gsTensorBSplineBasis<2, real_t>(kvx, kvy));
        basis.refineElements({1, 2,0, 4,2,   1, 0,4, 2,6});
        gsDomain<real_t>::Ptr dom = basis.domain();

        const boxSide sides[4] = {boundary::west, boundary::east,
                                  boundary::south, boundary::north};
        // Derived in the comment above the TEST: four level-0 cells per side,
        // one of them split in two on west and south.
        const index_t expected[4] = {5, 4, 5, 4};

        // Guard: the fixture is the 18-element mesh described above.
        CHECK_EQUAL(18, (index_t)dom->numElements());

        // Elements of beginAll() touching each side, in the order of sides[].
        index_t touching[4] = {0, 0, 0, 0};
        const domIt end = dom->endAll();
        for (domIt it = dom->beginAll(); it != end; ++it)
        {
            touching[0] += (it.lowerCorner()[0] == 0);
            touching[1] += (it.upperCorner()[0] == 1);
            touching[2] += (it.lowerCorner()[1] == 0);
            touching[3] += (it.upperCorner()[1] == 1);
        }

        // One CHECK per side, so that a failure names its side by line.
        CHECK_EQUAL(expected[0], (index_t)dom->numElementsBdr(sides[0]));   // west
        CHECK_EQUAL(expected[1], (index_t)dom->numElementsBdr(sides[1]));   // east
        CHECK_EQUAL(expected[2], (index_t)dom->numElementsBdr(sides[2]));   // south
        CHECK_EQUAL(expected[3], (index_t)dom->numElementsBdr(sides[3]));   // north
        CHECK_EQUAL(expected[0], touching[0]);   // west
        CHECK_EQUAL(expected[1], touching[1]);   // east
        CHECK_EQUAL(expected[2], touching[2]);   // south
        CHECK_EQUAL(expected[3], touching[3]);   // north
    }
}
