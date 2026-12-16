/** @file gsHTree_test.cpp

    @brief Tests for gsHTree and the hierarchical (THB) bases built on it:
    leaf view, side queries, merge, polylines, index-level scaling, XML
    round trips, refinement/unrefinement, conversion and interface repair.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H. Verhelst
**/

#include "gismo_unittest.h"

#include <cstdio>

using namespace gismo;

typedef gsHTree<2>        tree2;
typedef tree2::point      point2;

SUITE(gsHTree_test)
{
    TEST(LeafViewMatchesGlobalData)
    {
        // Level-1 box [2,2]-[6,6] and the nested level-2 box [6,6]-[10,10]
        point2 upp, lo0, hi0;
        upp << 8, 8;
        tree2 t(upp);
        lo0 << 2, 2; hi0 << 6, 6;
        t.insertBox(lo0, hi0, 1);
        lo0 << 6, 6; hi0 << 10, 10;
        t.insertBox(lo0, hi0, 2);
        const tree2 & ct = t;

        // Every leaf: level-local corners agree with the global corners of
        // the raw data and lie inside the grid of the leaf's level.
        bool okT = true;
        point2 g;
        for (auto it = t.beginLeafIterator(); it.good(); it.next())
        {
            const unsigned lvl = static_cast<unsigned>(it.level());
            t.local2globalIndex(it.lowerCorner(), lvl, g);
            okT = okT && (g == it.data().lowerCorner());
            t.local2globalIndex(it.upperCorner(), lvl, g);
            okT = okT && (g == it.data().upperCorner());
            okT = okT && (it.level() == it.data().level());
            for (short_t k = 0; k < 2; ++k)
            {
                okT = okT && it.lowerCorner()[k] >= 0;
                okT = okT && it.upperCorner()[k] <= (index_t(8) << lvl);
            }
        }
        CHECK(okT);

        bool okC = true;
        for (tree2::const_literator it = ct.beginLeafIterator(); it.good(); it.next())
        {
            const unsigned lvl = static_cast<unsigned>(it.level());
            ct.local2globalIndex(it.lowerCorner(), lvl, g);
            okC = okC && (g == it.data().lowerCorner());
            ct.local2globalIndex(it.upperCorner(), lvl, g);
            okC = okC && (g == it.data().upperCorner());
            okC = okC && (it.level() == it.data().level());
            for (short_t k = 0; k < 2; ++k)
            {
                okC = okC && it.lowerCorner()[k] >= 0;
                okC = okC && it.upperCorner()[k] <= (index_t(8) << lvl);
            }
        }
        CHECK(okC);

        // The level-2 leaves cover exactly the box [6,6]-[10,10].
        index_t lo[2] = { std::numeric_limits<index_t>::max(), std::numeric_limits<index_t>::max() };
        index_t up[2] = { 0, 0 };
        index_t area = 0;
        for (tree2::const_literator it = ct.beginLeafIterator(); it.good(); it.next())
        {
            if (it.level() != 2) continue;
            const point2 l = it.lowerCorner(), u = it.upperCorner();
            for (short_t k = 0; k < 2; ++k)
            {
                lo[k] = (std::min)(lo[k], l[k]);
                up[k] = (std::max)(up[k], u[k]);
            }
            area += (u[0] - l[0]) * (u[1] - l[1]);
        }
        CHECK_EQUAL(6, lo[0]);
        CHECK_EQUAL(6, lo[1]);
        CHECK_EQUAL(10, up[0]);
        CHECK_EQUAL(10, up[1]);
        CHECK_EQUAL(16, area);
    }

    TEST(GetBoxesOnSideMatchesBruteForce)
    {
        point2 upp, lo, hi;
        upp << 8, 8;
        tree2 t(upp);
        lo << 2, 2; hi << 6, 6;
        t.insertBox(lo, hi, 1);
        lo << 6, 6; hi << 10, 10;
        t.insertBox(lo, hi, 2);
        lo << 0, 0; hi << 4, 16;
        t.insertBox(lo, hi, 1);
        lo << 24, 0; hi << 32, 8;
        t.insertBox(lo, hi, 2);

        gsMatrix<index_t> a1, a2;
        gsVector<index_t> al;
        t.getBoxes(a1, a2, al);
        const unsigned shift = t.getIndexLevel() - t.getMaxInsLevel();

        const boundary::side sides[4] = { boundary::west, boundary::east, boundary::south, boundary::north };
        for (int si = 0; si < 4; ++si)
        {
            const boundary::side s = sides[si];
            const short_t q = (s - 1) / 2;
            gsMatrix<index_t> b1, b2;
            gsVector<index_t> bl;
            t.getBoxesOnSide(s, b1, b2, bl);

            std::vector<index_t> rows;
            for (index_t i = 0; i < al.size(); ++i)
            {
                const bool touches = (s % 2 == 1) ? (a1(i, q) == 0)
                    : ((a2(i, q) << shift) == t.upperCorner()[q]);
                if (touches) rows.push_back(i);
            }
            CHECK(!rows.empty());
            CHECK_EQUAL(rows.size(), static_cast<size_t>(bl.size()));
            if (rows.size() == static_cast<size_t>(bl.size()))
                for (size_t r = 0; r < rows.size(); ++r)
                {
                    CHECK_EQUAL(al[rows[r]], bl[r]);
                    for (short_t k = 0; k < 2; ++k)
                    {
                        CHECK_EQUAL(a1(rows[r], k), b1(r, k));
                        CHECK_EQUAL(a2(rows[r], k), b2(r, k));
                    }
                }
        }

        // Level along side s, sampled on the cells of the level-F grid (F not
        // below getMaxInsLevel()). Cells not covered by any side box keep -1.
        auto sideProfile = [&t](boxSide s, unsigned F) -> std::vector<int>
        {
            gsMatrix<index_t> b1, b2;
            gsVector<index_t> lvl;
            t.getBoxesOnSide(s, b1, b2, lvl);
            const unsigned M = t.getMaxInsLevel();
            const short_t q = 1 - s.direction();
            const index_t n = t.upperCorner()[q] >> (t.getIndexLevel() - F);
            std::vector<int> p(static_cast<size_t>(n), -1);
            for (index_t i = 0; i < lvl.size(); ++i)
            {
                const index_t l = b1(i, q) << (F - M), h = b2(i, q) << (F - M);
                for (index_t c = l; c < h && c < n; ++c)
                    p[static_cast<size_t>(c)] = static_cast<int>(lvl[i]);
            }
            return p;
        };

        // Independent expectation on the 32 cells of the level-2 grid.
        const unsigned F = 2;
        std::vector<int> west(32, 1), east(32, 0), south(32, 0), north(32, 0);
        std::fill(east.begin(), east.begin() + 8, 2);
        std::fill(south.begin(), south.begin() + 8, 1);
        std::fill(south.begin() + 24, south.begin() + 32, 2);
        std::fill(north.begin(), north.begin() + 8, 1);
        const std::vector<int> pw = sideProfile(boundary::west, F);
        const std::vector<int> pe = sideProfile(boundary::east, F);
        const std::vector<int> ps = sideProfile(boundary::south, F);
        const std::vector<int> pn = sideProfile(boundary::north, F);
        CHECK(std::find(pw.begin(), pw.end(), -1) == pw.end()
              && std::find(pe.begin(), pe.end(), -1) == pe.end()
              && std::find(ps.begin(), ps.end(), -1) == ps.end()
              && std::find(pn.begin(), pn.end(), -1) == pn.end());
        CHECK(west == pw);
        CHECK(east == pe);
        CHECK(south == ps);
        CHECK(north == pn);
    }

    TEST(MergeEqualsBothRefinements)
    {
        // Level of every unit cell of the level-L grid, row by row. Two trees
        // describe the same hierarchical mesh iff these maps agree for an L not
        // below either maximal level; the kd-splits, and hence getBoxes(), may
        // differ.
        auto levelMap = [](const tree2 & t, unsigned L) -> std::vector<int>
        {
            const unsigned s = t.getIndexLevel() - L;
            const index_t nx = t.upperCorner()[0] >> s, ny = t.upperCorner()[1] >> s;
            std::vector<int> m;
            m.reserve(static_cast<size_t>(nx * ny));
            point2 l, h;
            for (index_t j = 0; j < ny; ++j)
                for (index_t i = 0; i < nx; ++i)
                {
                    l << i, j;
                    h << i + 1, j + 1;
                    m.push_back(t.query4(l, h, static_cast<int>(L)));
                }
            return m;
        };

        point2 upp, lo, hi;
        upp << 8, 8;
        tree2 A(upp), B(upp), C(upp);
        lo << 2, 2; hi << 6, 6;
        A.insertBox(lo, hi, 1);
        C.insertBox(lo, hi, 1);
        lo << 16, 16; hi << 24, 24;
        B.insertBox(lo, hi, 2);
        C.insertBox(lo, hi, 2);
        lo << 4, 4; hi << 8, 8;
        B.insertBox(lo, hi, 1);
        C.insertBox(lo, hi, 1);

        const std::vector<int> mapA = levelMap(A, 2), mapB = levelMap(B, 2);
        const tree2 r = tree2::merge(A, B);

        CHECK_EQUAL(C.getMaxInsLevel(), r.getMaxInsLevel());
        CHECK(levelMap(C, 2) == levelMap(r, 2));
        CHECK(mapA == levelMap(A, 2));
        CHECK(mapB == levelMap(B, 2));
    }

    TEST(PolylinesOneBox)
    {
        typedef std::vector<index_t> seg;
        point2 upp, lo, hi;
        upp << 8, 8;
        tree2 t(upp);

        // a segment is {x1,y1,x2,y2}
        const index_t full[4][4] = { {0,0,0,8}, {0,0,8,0}, {0,8,8,8}, {8,0,8,8} };
        std::vector<seg> expected(4);
        for (int i = 0; i < 4; ++i) expected[i].assign(full[i], full[i] + 4);

        std::vector<std::vector<std::vector<std::vector<index_t> > > > res = t.getPolylines();
        CHECK_EQUAL(1u, res.size());
        if (res.size() == 1 && res[0].size() == 1)
        {
            CHECK_EQUAL(4u, res[0][0].size());
            std::vector<seg> s = res[0][0];
            std::sort(s.begin(), s.end());
            CHECK(expected == s);
        }
        else
            CHECK(false);

        lo << 2, 2; hi << 6, 6;
        t.insertBox(lo, hi, 1);
        const index_t box[4][4] = { {2,2,2,6}, {2,2,6,2}, {2,6,6,6}, {6,2,6,6} };
        for (int i = 0; i < 4; ++i) expected[i].assign(box[i], box[i] + 4);

        res = t.getPolylines();
        CHECK_EQUAL(2u, res.size());
        if (res.size() == 2 && res[1].size() == 1)
        {
            CHECK_EQUAL(4u, res[1][0].size());
            std::vector<seg> s = res[1][0];
            std::sort(s.begin(), s.end());
            CHECK(expected == s);
        }
        else
            CHECK(false);
    }

    TEST(MultiplyDivideByTwo)
    {
        // A leaf is {level, lo0, lo1, up0, up1}; sorted for order-independent
        // comparison, in level-local indices.
        typedef std::array<index_t, 5> leaf;
        auto leafList = [](const tree2 & tr) -> std::vector<leaf>
        {
            std::vector<leaf> r;
            for (tree2::const_literator it = tr.beginLeafIterator(); it.good(); it.next())
            {
                const point2 l = it.lowerCorner(), u = it.upperCorner();
                const leaf c = {{ static_cast<index_t>(it.level()), l[0], l[1], u[0], u[1] }};
                r.push_back(c);
            }
            std::sort(r.begin(), r.end());
            return r;
        };

        point2 upp, lo, hi;
        upp << 8, 8;
        tree2 t(upp);
        lo << 2, 2; hi << 6, 6;
        t.insertBox(lo, hi, 1);
        lo << 6, 6; hi << 10, 10;
        t.insertBox(lo, hi, 2);

        const tree2 copy(t);
        const point2 upp0 = copy.upperCorner();
        const std::vector<leaf> ref = leafList(copy);

        t.multiplyByTwo();
        CHECK(t.upperCorner() == 2 * upp0);
        CHECK_EQUAL(copy.getMaxInsLevel(), t.getMaxInsLevel());
        std::vector<leaf> doubled = ref;
        for (size_t i = 0; i < doubled.size(); ++i)
            for (size_t k = 1; k < 5; ++k)
                doubled[i][k] *= 2;
        CHECK(doubled == leafList(t));

        t.divideByTwo();
        CHECK(upp0 == t.upperCorner());
        CHECK(ref == leafList(t));
    }

    TEST(MovedFromTreeIsWalkable)
    {
        auto numLeaves = [](const tree2 & tr) -> size_t
        {
            size_t n = 0;
            for (tree2::const_literator it = tr.beginLeafIterator(); it.good(); it.next())
                ++n;
            return n;
        };

        point2 upp, lo, hi;
        upp << 8, 8;
        tree2 nested(upp);
        lo << 2, 2; hi << 6, 6;
        nested.insertBox(lo, hi, 1);
        lo << 6, 6; hi << 10, 10;
        nested.insertBox(lo, hi, 2);

        tree2 a(nested);
        const size_t nLeaves = numLeaves(a);
        CHECK(nLeaves > 1);

        tree2 b(give(a));
        CHECK_EQUAL(nLeaves, numLeaves(b));

        // the moved-from tree has no leaves but can be walked, re-assigned and destroyed
        CHECK_EQUAL(0u, numLeaves(a));
        a = tree2(nested);
        CHECK_EQUAL(nLeaves, numLeaves(a));

        tree2 c(nested);
        tree2 d;
        d = give(c);
        CHECK_EQUAL(0u, numLeaves(c));
        CHECK_EQUAL(nLeaves, numLeaves(d));
        c = d;
        CHECK_EQUAL(nLeaves, numLeaves(c));

        // Degree 2 tensor basis with 8 x 8 elements
        gsKnotVector<real_t> kv(0, 1, 7, 3);
        gsTHBSplineBasis<2> b1((gsTensorBSplineBasis<2, real_t>(kv, kv)));
        b1.refineElements({1, 2, 2, 6, 6});
        const index_t n1 = b1.size();
        gsTHBSplineBasis<2> b2;
        b2 = give(b1);
        CHECK_EQUAL(n1, b2.size());
        CHECK_EQUAL(0u, numLeaves(b1.tree()));
        b1 = gsTHBSplineBasis<2>(gsTensorBSplineBasis<2, real_t>(kv, kv));
        CHECK_EQUAL((gsTensorBSplineBasis<2, real_t>(kv, kv).size()), b1.size());
    }

    TEST(UniformRefineMultiLevel)
    {
        // Sorted getBoxes() output {level, lo0, lo1, up0, up1} (corners in the
        // index space of getMaxInsLevel()).
        typedef std::array<index_t, 5> box;
        auto boxSignatures = [](const tree2 & t) -> std::vector<box>
        {
            gsMatrix<index_t> b1, b2;
            gsVector<index_t> lvl;
            t.getBoxes(b1, b2, lvl);
            std::vector<box> r;
            for (index_t i = 0; i < lvl.size(); ++i)
            {
                const box c = {{ lvl[i], b1(i, 0), b1(i, 1), b2(i, 0), b2(i, 1) }};
                r.push_back(c);
            }
            std::sort(r.begin(), r.end());
            return r;
        };

        // Degree 2 tensor basis with 8 x 8 elements
        gsKnotVector<real_t> kv(0, 1, 7, 3);
        gsTHBSplineBasis<2> b((gsTensorBSplineBasis<2, real_t>(kv, kv)));
        b.refineElements({1, 2, 2, 6, 6, 2, 6, 6, 10, 10});
        const std::vector<box> before = boxSignatures(b.tree());
        const size_t nel = b.numElements();
        const index_t maxLevel = b.maxLevel();
        CHECK(before.size() > 1);

        b.uniformRefine();
        const std::vector<box> after = boxSignatures(b.tree());
        CHECK_EQUAL(maxLevel, b.maxLevel());
        CHECK_EQUAL(4 * nel, b.numElements());
        CHECK_EQUAL(before.size(), after.size());
        std::vector<box> doubled = before;
        for (size_t i = 0; i < doubled.size(); ++i)
            for (size_t k = 1; k < 5; ++k)
                doubled[i][k] *= 2;
        std::sort(doubled.begin(), doubled.end());
        CHECK(doubled == after);

        b.uniformCoarsen();
        CHECK(before == boxSignatures(b.tree()));
        CHECK_EQUAL(nel, b.numElements());
        CHECK_EQUAL(maxLevel, b.maxLevel());
    }

    TEST(XmlRoundTrip)
    {
        typedef std::array<index_t, 5> box;
        auto boxSignatures = [](const tree2 & t) -> std::vector<box>
        {
            gsMatrix<index_t> b1, b2;
            gsVector<index_t> lvl;
            t.getBoxes(b1, b2, lvl);
            std::vector<box> r;
            for (index_t i = 0; i < lvl.size(); ++i)
            {
                const box c = {{ lvl[i], b1(i, 0), b1(i, 1), b2(i, 0), b2(i, 1) }};
                r.push_back(c);
            }
            std::sort(r.begin(), r.end());
            return r;
        };
        auto levelMap = [](const tree2 & t, unsigned L) -> std::vector<int>
        {
            const unsigned s = t.getIndexLevel() - L;
            const index_t nx = t.upperCorner()[0] >> s, ny = t.upperCorner()[1] >> s;
            std::vector<int> m;
            m.reserve(static_cast<size_t>(nx * ny));
            point2 l, h;
            for (index_t j = 0; j < ny; ++j)
                for (index_t i = 0; i < nx; ++i)
                {
                    l << i, j;
                    h << i + 1, j + 1;
                    m.push_back(t.query4(l, h, static_cast<int>(L)));
                }
            return m;
        };

        // 2 x 100 deterministic points in (0,1)^2
        gsMatrix<real_t> pts(2, 100);
        for (index_t k = 0; k < 100; ++k)
        {
            const real_t a = 0.6180339887498949 * (k + 1);
            const real_t b = 0.4142135623730951 * (k + 1);
            pts(0, k) = a - std::floor(a);
            pts(1, k) = b - std::floor(b);
        }

        // Degree 2 tensor basis with 8 x 8 elements
        gsKnotVector<real_t> kv(0, 1, 7, 3);

        // (a) three levels
        {
            gsTHBSplineBasis<2> b((gsTensorBSplineBasis<2, real_t>(kv, kv)));
            b.refineElements({1, 2, 2, 6, 6, 2, 6, 6, 10, 10});
            gsMatrix<real_t> coefs(b.size(), 2);
            for (index_t i = 0; i < b.size(); ++i)
            {
                coefs(i, 0) = std::sin(0.7 * i) + i * 0.01;
                coefs(i, 1) = std::cos(1.3 * i);
            }
            gsTHBSpline<2> g(b, coefs);
            const std::string path = gsFileManager::getTempPath() + "/gsHTree_test_a.xml";
            gsFileData<> fw;
            fw.setFloatPrecision(17);
            fw << g;
            fw.dump(path);
            gsFileData<> fr(path);
            gsTHBSpline<2>::uPtr r = fr.getFirst< gsTHBSpline<2> >();
            std::remove(path.c_str());

            CHECK(r.get() != NULL);
            if (r.get() != NULL)
            {
                const unsigned L = g.basis().maxLevel();
                const gsMatrix<real_t> ge = g.eval(pts), re = r->eval(pts);
                CHECK_EQUAL(g.basis().maxLevel(), r->basis().maxLevel());
                CHECK_EQUAL(g.basis().size(), r->basis().size());
                CHECK(levelMap(g.basis().tree(), L) == levelMap(r->basis().tree(), L));
                CHECK(ge.rows() == re.rows() && ge.cols() == re.cols()
                      && (ge - re).cwiseAbs().maxCoeff() <= 1e-14);
                // getBoxes() of a re-inserted tree need not split identically
                CHECK(boxSignatures(g.basis().tree()) == boxSignatures(r->basis().tree()));
            }
        }

        // (b) the written boxes carry level-local indices
        {
            gsTHBSplineBasis<2> b((gsTensorBSplineBasis<2, real_t>(kv, kv)));
            b.refineElements({1, 2, 2, 6, 6});
            internal::gsXmlTree data;
            internal::gsXmlNode * nd = internal::gsXml< gsTHBSplineBasis<2, real_t> >::put(b, data);
            CHECK(nd != NULL);
            index_t lo[2] = { std::numeric_limits<index_t>::max(), std::numeric_limits<index_t>::max() };
            index_t up[2] = { 0, 0 };
            index_t area = 0;
            int nBoxes = 0;
            bool inRange = true;
            for (internal::gsXmlNode * bx = nd->first_node("box"); bx; bx = bx->next_sibling("box"))
            {
                const int L = atoi(bx->first_attribute("level")->value());
                std::istringstream ss(bx->value());
                index_t c[4];
                for (int k = 0; k < 4; ++k) ss >> c[k];
                inRange = inRange && c[0] >= 0 && c[0] < c[2] && c[2] <= (index_t(8) << L)
                                  && c[1] >= 0 && c[1] < c[3] && c[3] <= (index_t(8) << L);
                CHECK_EQUAL(1, L);
                lo[0] = (std::min)(lo[0], c[0]); lo[1] = (std::min)(lo[1], c[1]);
                up[0] = (std::max)(up[0], c[2]); up[1] = (std::max)(up[1], c[3]);
                area += (c[2] - c[0]) * (c[3] - c[1]);
                ++nBoxes;
            }
            CHECK(nBoxes > 0);
            CHECK(inRange);
            CHECK_EQUAL(2, lo[0]);
            CHECK_EQUAL(2, lo[1]);
            CHECK_EQUAL(6, up[0]);
            CHECK_EQUAL(6, up[1]);
            CHECK_EQUAL(16, area);
        }

        // (c) a data-file geometry with geoDim 3
        {
            gsFileData<> fd("surfaces/thbs_face_3levels.xml");
            gsTHBSpline<2>::uPtr g = fd.getFirst< gsTHBSpline<2> >();
            CHECK(g.get() != NULL);
            if (g.get() != NULL)
            {
                const std::string path = gsFileManager::getTempPath() + "/gsHTree_test_c.xml";
                gsFileData<> fw;
                fw.setFloatPrecision(17);
                fw << *g;
                fw.dump(path);
                gsFileData<> fr(path);
                gsTHBSpline<2>::uPtr r = fr.getFirst< gsTHBSpline<2> >();
                std::remove(path.c_str());

                CHECK(r.get() != NULL);
                if (r.get() != NULL)
                {
                    gsMatrix<real_t> supp = g->support();
                    gsMatrix<real_t> p = pts;
                    for (index_t k = 0; k < p.cols(); ++k)
                        for (index_t i = 0; i < 2; ++i)
                            p(i, k) = supp(i, 0) + (supp(i, 1) - supp(i, 0)) * p(i, k);

                    const unsigned L = g->basis().maxLevel();
                    const gsMatrix<real_t> ge = g->eval(p), re = r->eval(p);
                    CHECK_EQUAL(3, g->geoDim());
                    CHECK_EQUAL(g->basis().maxLevel(), r->basis().maxLevel());
                    CHECK_EQUAL(g->basis().size(), r->basis().size());
                    CHECK(levelMap(g->basis().tree(), L) == levelMap(r->basis().tree(), L));
                    CHECK(ge.rows() == re.rows() && ge.cols() == re.cols()
                          && (ge - re).cwiseAbs().maxCoeff() <= 1e-14);
                    CHECK(boxSignatures(g->basis().tree()) == boxSignatures(r->basis().tree()));
                }
            }
        }
    }

    TEST(RefineUnrefineIdentity)
    {
        auto levelMap = [](const tree2 & t, unsigned L) -> std::vector<int>
        {
            const unsigned s = t.getIndexLevel() - L;
            const index_t nx = t.upperCorner()[0] >> s, ny = t.upperCorner()[1] >> s;
            std::vector<int> m;
            m.reserve(static_cast<size_t>(nx * ny));
            point2 l, h;
            for (index_t j = 0; j < ny; ++j)
                for (index_t i = 0; i < nx; ++i)
                {
                    l << i, j;
                    h << i + 1, j + 1;
                    m.push_back(t.query4(l, h, static_cast<int>(L)));
                }
            return m;
        };

        gsMatrix<real_t> pts(2, 100);
        for (index_t k = 0; k < 100; ++k)
        {
            const real_t a = 0.6180339887498949 * (k + 1);
            const real_t b = 0.4142135623730951 * (k + 1);
            pts(0, k) = a - std::floor(a);
            pts(1, k) = b - std::floor(b);
        }

        // Degree 2 tensor basis with 8 x 8 elements
        gsKnotVector<real_t> kv(0, 1, 7, 3);
        const gsTHBSplineBasis<2> fresh((gsTensorBSplineBasis<2, real_t>(kv, kv)));
        const gsMatrix<real_t> freshEval = fresh.eval(pts);

        // (a) a single refinement is undone completely
        {
            gsTHBSplineBasis<2> b((gsTensorBSplineBasis<2, real_t>(kv, kv)));
            b.refineElements({1, 2, 2, 6, 6});
            CHECK_EQUAL(1, b.maxLevel());
            b.unrefineElements({0, 1, 1, 3, 3});
            CHECK_EQUAL(0, b.maxLevel());
            CHECK_EQUAL(0u, b.tree().getMaxInsLevel());
            CHECK_EQUAL(1, b.tree().leafSize());
            CHECK_EQUAL(fresh.size(), b.size());
            const gsMatrix<real_t> e = b.eval(pts);
            CHECK(freshEval.rows() == e.rows() && freshEval.cols() == e.cols()
                  && (freshEval - e).cwiseAbs().maxCoeff() <= 1e-14);
        }

        // (b) nested refinements are undone level by level
        {
            gsTHBSplineBasis<2> ref1((gsTensorBSplineBasis<2, real_t>(kv, kv)));
            ref1.refineElements({1, 2, 2, 6, 6});
            const gsMatrix<real_t> ref1Eval = ref1.eval(pts);
            gsTHBSplineBasis<2> b((gsTensorBSplineBasis<2, real_t>(kv, kv)));
            b.refineElements({1, 2, 2, 6, 6});
            b.refineElements({2, 6, 6, 10, 10});
            CHECK_EQUAL(2, b.maxLevel());
            b.unrefineElements({1, 3, 3, 5, 5});
            CHECK_EQUAL(1, b.maxLevel());
            CHECK(levelMap(ref1.tree(), 1) == levelMap(b.tree(), 1));
            CHECK_EQUAL(ref1.size(), b.size());
            gsMatrix<real_t> e = b.eval(pts);
            CHECK(ref1Eval.rows() == e.rows() && ref1Eval.cols() == e.cols()
                  && (ref1Eval - e).cwiseAbs().maxCoeff() <= 1e-14);

            b.unrefineElements({0, 1, 1, 3, 3});
            CHECK_EQUAL(0, b.maxLevel());
            CHECK_EQUAL(fresh.size(), b.size());
            e = b.eval(pts);
            CHECK(freshEval.rows() == e.rows() && freshEval.cols() == e.cols()
                  && (freshEval - e).cwiseAbs().maxCoeff() <= 1e-14);
        }
    }

    TEST(UniformRefineCoarsenWithCoefsKeepGeometry)
    {
        typedef std::array<index_t, 5> box;
        auto boxSignatures = [](const tree2 & t) -> std::vector<box>
        {
            gsMatrix<index_t> b1, b2;
            gsVector<index_t> lvl;
            t.getBoxes(b1, b2, lvl);
            std::vector<box> r;
            for (index_t i = 0; i < lvl.size(); ++i)
            {
                const box c = {{ lvl[i], b1(i, 0), b1(i, 1), b2(i, 0), b2(i, 1) }};
                r.push_back(c);
            }
            std::sort(r.begin(), r.end());
            return r;
        };

        gsMatrix<real_t> pts(2, 100);
        for (index_t k = 0; k < 100; ++k)
        {
            const real_t a = 0.6180339887498949 * (k + 1);
            const real_t b = 0.4142135623730951 * (k + 1);
            pts(0, k) = a - std::floor(a);
            pts(1, k) = b - std::floor(b);
        }

        // Degree 2 tensor basis with 8 x 8 elements
        gsKnotVector<real_t> kv(0, 1, 7, 3);
        gsTHBSplineBasis<2> b((gsTensorBSplineBasis<2, real_t>(kv, kv)));
        b.refineElements({1, 2, 2, 6, 6});
        gsMatrix<real_t> coefs(b.size(), 2);
        for (index_t i = 0; i < b.size(); ++i)
        {
            coefs(i, 0) = std::sin(0.7 * i) + i * 0.01;
            coefs(i, 1) = std::cos(1.3 * i);
        }
        const gsTHBSpline<2> G(b, coefs);
        const gsMatrix<real_t> ref = G.eval(pts);
        const std::vector<box> sig = boxSignatures(G.basis().tree());

        gsTHBSpline<2> copy(G);
        copy.basis().uniformRefine_withCoefs(copy.coefs());
        gsMatrix<real_t> e = copy.eval(pts);
        CHECK_EQUAL(copy.basis().size(), copy.coefs().rows());
        CHECK(copy.basis().size() > G.basis().size());
        CHECK(ref.rows() == e.rows() && ref.cols() == e.cols()
              && (ref - e).cwiseAbs().maxCoeff() <= 1e-10);

        copy.basis().uniformCoarsen_withCoefs(copy.coefs());
        e = copy.eval(pts);
        CHECK_EQUAL(G.basis().size(), copy.coefs().rows());
        CHECK(ref.rows() == e.rows() && ref.cols() == e.cols()
              && (ref - e).cwiseAbs().maxCoeff() <= 1e-10);
        CHECK(sig == boxSignatures(copy.basis().tree()));
    }

    TEST(ConvertToBSpline)
    {
        gsMatrix<real_t> pts(2, 100);
        for (index_t k = 0; k < 100; ++k)
        {
            const real_t a = 0.6180339887498949 * (k + 1);
            const real_t b = 0.4142135623730951 * (k + 1);
            pts(0, k) = a - std::floor(a);
            pts(1, k) = b - std::floor(b);
        }

        // Degree 2 tensor basis with 8 x 8 elements
        gsKnotVector<real_t> kv(0, 1, 7, 3);
        gsTHBSplineBasis<2> b((gsTensorBSplineBasis<2, real_t>(kv, kv)));
        b.refineElements({1, 2, 2, 6, 6});
        gsMatrix<real_t> coefs(b.size(), 2);
        for (index_t i = 0; i < b.size(); ++i)
        {
            coefs(i, 0) = std::sin(0.7 * i) + i * 0.01;
            coefs(i, 1) = std::cos(1.3 * i);
        }
        const gsTHBSpline<2> G(b, coefs);
        const gsMatrix<real_t> ref = G.eval(pts);

        gsTHBSpline<2> copy(G);
        gsTensorBSpline<2, real_t> tb;
        copy.convertToBSpline(tb);
        const gsMatrix<real_t> e = tb.eval(pts);
        CHECK(tb.basis().size() > G.basis().size());
        CHECK(ref.rows() == e.rows() && ref.cols() == e.cols()
              && (ref - e).cwiseAbs().maxCoeff() <= 1e-10);
    }

    TEST(RepairInterfaceTwoPatches)
    {
        // Level along side s, sampled on the cells of the level-F grid (F not
        // below getMaxInsLevel()). Cells not covered by any side box keep -1.
        auto sideProfile = [](const tree2 & t, boxSide s, unsigned F) -> std::vector<int>
        {
            gsMatrix<index_t> b1, b2;
            gsVector<index_t> lvl;
            t.getBoxesOnSide(s, b1, b2, lvl);
            const unsigned M = t.getMaxInsLevel();
            const short_t q = 1 - s.direction();
            const index_t n = t.upperCorner()[q] >> (t.getIndexLevel() - F);
            std::vector<int> p(static_cast<size_t>(n), -1);
            for (index_t i = 0; i < lvl.size(); ++i)
            {
                const index_t l = b1(i, q) << (F - M), h = b2(i, q) << (F - M);
                for (index_t c = l; c < h && c < n; ++c)
                    p[static_cast<size_t>(c)] = static_cast<int>(lvl[i]);
            }
            return p;
        };

        // (a) two 4 x 4 patches sharing the side x = 1
        {
            gsKnotVector<real_t> kv(0, 1, 3, 3);
            gsTHBSplineBasis<2> basis((gsTensorBSplineBasis<2, real_t>(kv, kv)));
            gsMatrix<real_t> c0 = basis.anchors().transpose();
            gsMatrix<real_t> c1 = c0;
            c1.col(0).array() += 1;

            gsMultiPatch<real_t> mp;
            mp.addPatch(gsTHBSpline<2>(basis, c0));
            mp.addPatch(gsTHBSpline<2>(basis, c1));
            mp.computeTopology();
            CHECK_EQUAL(1u, mp.interfaces().size());
            const boundaryInterface bi = mp.interfaces().front();

            mp.patch(0).basis().refineElements_withCoefs(mp.patch(0).coefs(), {1, 6, 0, 8, 4});

            const unsigned F = 1;

            // multi-basis path, on bases that still have the mismatch
            gsMultiBasis<real_t> mb(mp);
            CHECK(mb.repairInterface(bi));
            CHECK(!mb.repairInterface(bi));
            const tree2 & mt1 = static_cast<const gsHTensorBasis<2, real_t> &>(
                mb.basis(bi.first().patch)).tree();
            const tree2 & mt2 = static_cast<const gsHTensorBasis<2, real_t> &>(
                mb.basis(bi.second().patch)).tree();
            CHECK(sideProfile(mt1, bi.first().side(), F)
                  == sideProfile(mt2, bi.second().side(), F));

            // multi-patch path
            CHECK(mp.repairInterface(bi));
            CHECK(!mp.repairInterface(bi));
            const tree2 & t1 = static_cast<const gsHTensorBasis<2, real_t> &>(
                mp.patch(bi.first().patch).basis()).tree();
            const tree2 & t2 = static_cast<const gsHTensorBasis<2, real_t> &>(
                mp.patch(bi.second().patch).basis()).tree();
            const std::vector<int> p1 = sideProfile(t1, bi.first().side(), F);
            const std::vector<int> p2 = sideProfile(t2, bi.second().side(), F);
            CHECK(std::find(p1.begin(), p1.end(), -1) == p1.end());
            CHECK(p1 == p2);
            CHECK(std::find(p1.begin(), p1.end(), 1) != p1.end());
        }

        // (b) three patches of an L-shape
        {
            gsMultiPatch<real_t> mp;
            gsReadFile<>("planar/lshape2d_3patches_thb.xml", mp);
            CHECK_EQUAL(3u, mp.nPatches());
            mp.patch(0).basis().refineElements_withCoefs(mp.patch(0).coefs(), {2, 0, 0, 1, 1});

            const std::vector<boundaryInterface> & ifs = mp.interfaces();
            const boundaryInterface * west0 = NULL;
            for (size_t i = 0; i < ifs.size(); ++i)
                if ((ifs[i].first().patch == 0 && ifs[i].first().side() == boundary::west)
                    || (ifs[i].second().patch == 0 && ifs[i].second().side() == boundary::west))
                    west0 = &ifs[i];
            CHECK(west0 != NULL);
            if (west0 != NULL)
            {
                const boundaryInterface it = *west0;
                CHECK(mp.repairInterface(it));
                CHECK(!mp.repairInterface(it));
            }

            mp.repairInterfaces();
            for (size_t i = 0; i < ifs.size(); ++i)
            {
                const boundaryInterface bi = ifs[i];
                CHECK(!mp.repairInterface(bi));
                const tree2 & t1 = static_cast<const gsHTensorBasis<2, real_t> &>(
                    mp.patch(bi.first().patch).basis()).tree();
                const tree2 & t2 = static_cast<const gsHTensorBasis<2, real_t> &>(
                    mp.patch(bi.second().patch).basis()).tree();
                const unsigned F = (std::max)(t1.getMaxInsLevel(), t2.getMaxInsLevel());
                const std::vector<int> p1 = sideProfile(t1, bi.first().side(), F);
                const std::vector<int> p2 = sideProfile(t2, bi.second().side(), F);
                CHECK(std::find(p1.begin(), p1.end(), -1) == p1.end());
                CHECK(p1 == p2);
            }
        }
    }
}
