/** @file gsCompositeDomain_test.cpp

    @brief Tests the element iteration of gsCompositeDomain, with and
    without pieces that contain no elements.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): Hugo Verhelst
**/

#include "gismo_unittest.h"

#include <gsDomain/gsCompositeDomain.h>
#include <algorithm>
#include <tuple>

SUITE(gsCompositeDomain_test)
{
    typedef gsDomain<real_t>::Ptr domPtr;

    namespace
    {
    /// A piece without elements (a fully empty patch of a multipatch).
    class gsEmptyDomain : public gsDomain<real_t>
    {
    public:
        iterator beginAll() const override { return this->endAll(); }
        size_t numElements() const override { return 0; }
        short_t dim() const override { return 2; }
    };

    /// Piece index, within-piece index and corners of one element.
    struct Elem
    {
        index_t patch;
        size_t  local;
        gsVector<real_t> lo, up;
    };

    /// Tolerance for comparing corner coordinates that stem from the same knots.
    real_t cornerTol() { return 10 * math::limits::epsilon(); }

    bool sameCorners(const gsVector<real_t> & a, const gsVector<real_t> & b)
    {
        return a.size() == b.size() && (a - b).norm() <= cornerTol();
    }

    /// Test set-up: pieces plus the reference list of their elements.
    ///
    /// Piece i is the square [i,i+1]^2 with (nx,ny) elements, tagged with
    /// patch index i, so that the corners identify the piece; (0,0) gives an
    /// empty piece. The reference list is the concatenation of the pieces' own
    /// sweeps (each piece iterated on its own, without the composite).
    struct Layout
    {
        std::vector<memory::shared_ptr<gsTensorBSplineBasis<2, real_t> > > bases;
        std::vector<domPtr> pieces;
        std::vector<Elem>   ref;
        std::vector<size_t> offset;  ///< first global id of every piece

        explicit Layout(const std::vector<std::pair<int,int> > & cnt)
        {
            for (size_t i = 0; i != cnt.size(); ++i)
            {
                domPtr p;
                if (0 == cnt[i].first)
                    p = memory::make_shared(new gsEmptyDomain());
                else
                {
                    // degree 1: nx-1 interior knots give nx elements
                    gsKnotVector<real_t> kx(real_t(i), real_t(i + 1), cnt[i].first - 1, 2);
                    gsKnotVector<real_t> ky(real_t(i), real_t(i + 1), cnt[i].second - 1, 2);
                    // the domain refers to its basis, which must outlive it
                    bases.push_back(memory::make_shared(
                        new gsTensorBSplineBasis<2, real_t>(kx, ky)));
                    p = bases.back()->domain();
                }
                p->setPatchIndex(i);
                pieces.push_back(p);

                offset.push_back(ref.size());
                size_t loc = 0;
                for (auto it = p->beginAll(); it != p->endAll(); ++it, ++loc)
                {
                    Elem e = { (index_t)i, loc, it.lowerCorner(), it.upperCorner() };
                    ref.push_back(e);
                }
            }
        }
    };

    /// Element counts (nx,ny), (0,0) = empty piece.
    typedef std::vector<std::pair<int,int> > Cnt;

    Cnt cnt(std::initializer_list<std::pair<int,int> > l) { return Cnt(l); }

    const std::pair<int,int> E(0,0);   // empty piece
    const std::pair<int,int> A(2,1);   // 2 elements
    const std::pair<int,int> B(1,3);   // 3 elements
    const std::pair<int,int> C(2,2);   // 4 elements
    const std::pair<int,int> S(1,1);   // 1 element

    /// Checks that the state of iterator \a it is element \a k of the reference.
    void checkAt(const gsDomainIteratorWrapper<real_t> & it, const std::vector<Elem> & ref,
                 size_t k, const std::string & what)
    {
        CHECK_EQUAL(k, it.id());
        CHECK_EQUAL(ref[k].patch, it.patchIndex());
        // the tag equals the piece position in every layout used here
        CHECK_EQUAL(ref[k].patch, it.subdomainIndex());
        CHECK_EQUAL(ref[k].local, (size_t)it.localId());
        CHECK_EQUAL(true, sameCorners(ref[k].lo, it.lowerCorner()));
        CHECK_EQUAL(true, sameCorners(ref[k].up, it.upperCorner()));
        if (!sameCorners(ref[k].lo, it.lowerCorner()))
            gsInfo << "mismatch in " << what << " at element " << k << "\n";
    }

    /// Full sweep with ++ and metadata check at every step.
    void checkSweep(const Layout & L, const std::string & what)
    {
        gsCompositeDomain<real_t> dom(L.pieces);

        // numElements() is the sum over pieces, nPieces() counts empty pieces
        CHECK_EQUAL(L.ref.size(), dom.numElements());
        CHECK_EQUAL(L.pieces.size(), dom.nPieces());
        for (size_t k = 0; k != L.pieces.size(); ++k)
            CHECK(dom.subdomain(k).get() == L.pieces[k].get());

        size_t n = 0;
        real_t area = 0;
        for (auto it = dom.beginAll(); it != dom.endAll(); ++it, ++n)
        {
            if (n >= L.ref.size()) break; // guards ref[n]; a wrong element count is reported by the numElements() check above
            checkAt(it, L.ref, n, what);
            area += (it.upperCorner() - it.lowerCorner()).prod();
        }
        CHECK_EQUAL(L.ref.size(), n);

        // Independent oracle: every non-empty piece is a unit square tiled by
        // its elements, so the element areas sum to the number of non-empty pieces.
        size_t nonEmpty = 0;
        for (size_t k = 0; k != L.pieces.size(); ++k)
            nonEmpty += (L.pieces[k]->numElements() > 0);
        // Tolerance: a sum of at most a dozen element areas, each rounded once
        // from knot differences, is exact up to a few eps per term.
        CHECK_CLOSE((real_t)nonEmpty, area, 100 * math::limits::epsilon());
    }
    } // namespace

    // Case 1: without empty pieces the iteration is the concatenation of the
    // pieces' own sweeps. Expected values: ids 0..n-1 (running count), local
    // ids 0..m_k-1 and patch tags from the construction, corners from the
    // pieces' own iterators, and unit area per piece.
    TEST(no_empty_piece)
    {
        Layout L(cnt({A, B, C}));
        checkSweep(L, "A,B,C");
        CHECK_EQUAL(9u, L.ref.size());
    }

    // Case 1, multibasis constructor: a 2x1 grid of patches, refined once so
    // that each patch has several elements. Oracle: the concatenation of the
    // patch bases' own domain sweeps, with patch/subdomain index i and the
    // piece-local index taken from the construction. At every step id() is
    // the running index, localId() the index inside the patch, and the corners
    // equal the patch sweep's; nPieces(), numElements() and topology() (the
    // multibasis' own) are checked as well.
    TEST(no_empty_piece_multibasis)
    {
        gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1);
        gsMultiBasis<real_t> mb(mp);
        mb.uniformRefine();

        std::vector<Elem> ref;
        for (size_t i = 0; i != mb.nBases(); ++i)
        {
            domPtr p = mb.basis(i).domain(); // refers to the basis inside mb
            size_t loc = 0;
            for (auto it = p->beginAll(); it != p->endAll(); ++it, ++loc)
            {
                Elem e = { (index_t)i, loc, it.lowerCorner(), it.upperCorner() };
                ref.push_back(e);
            }
        }

        gsCompositeDomain<real_t> dom(mb);
        CHECK_EQUAL(2u, dom.nPieces());
        CHECK(ref.size() > 2);
        CHECK_EQUAL(ref.size(), dom.numElements());

        size_t n = 0;
        for (auto it = dom.beginAll(); it != dom.endAll(); ++it, ++n)
        {
            if (n >= ref.size()) break; // guards ref[n]; a wrong count is reported above
            checkAt(it, ref, n, "multibasis");
        }
        CHECK_EQUAL(ref.size(), n);
        CHECK(&dom.topology() == &mb.topology());
    }

    // Case 2: empty pieces first, in the middle, last, and consecutive. The
    // sweep must visit exactly the elements of the non-empty pieces in order
    // (reference: the pieces' own sweeps).
    TEST(empty_pieces_sweep)
    {
        checkSweep(Layout(cnt({E, A, B})),       "E,A,B");
        checkSweep(Layout(cnt({A, E, B})),       "A,E,B");
        checkSweep(Layout(cnt({A, B, E})),       "A,B,E");
        checkSweep(Layout(cnt({A, E, E, B})),    "A,E,E,B");
        checkSweep(Layout(cnt({E, E, A, E, E})), "E,E,A,E,E");
    }

    // Case 3: an all-empty composite has no elements; beginAll() equals
    // endAll() (both at id 0) and a range-for visits nothing.
    TEST(all_empty)
    {
        const Cnt layouts[] = { cnt({E}), cnt({E, E, E}) };
        for (const Cnt & c : layouts)
        {
            Layout L(c);
            gsCompositeDomain<real_t> dom(L.pieces);
            CHECK_EQUAL(0u, dom.numElements());
            CHECK_EQUAL(c.size(), dom.nPieces());
            CHECK(dom.beginAll() == dom.endAll());
            size_t visited = 0;
            for (auto & e : dom.allElements())
            {
                GISMO_UNUSED(e);
                ++visited;
            }
            CHECK_EQUAL(0u, visited);
        }
    }

    namespace
    {
    /// Seeking checks on one layout.
    void checkSeek(const Cnt & c)
    {
        Layout L(c);
        gsCompositeDomain<real_t> dom(L.pieces);
        const size_t n = L.ref.size();

        // beginAll() += k lands on element k
        for (size_t k = 0; k != n; ++k)
        {
            auto it = dom.beginAll();
            it += k;
            checkAt(it, L.ref, k, "seek");
        }
        // += n is the end, also with trailing empty pieces; += 0 on an
        // empty composite is already the end
        auto it = dom.beginAll();
        it += n;
        CHECK(it == dom.endAll());
        CHECK_EQUAL(n, it.id());

        // two-step seeks agree with the single seek
        for (size_t s = 0; s <= n; ++s)
            for (size_t k = 0; s + k <= n; ++k)
            {
                auto two = dom.beginAll();
                two += s;
                two += k;
                if (s + k < n)
                    checkAt(two, L.ref, s + k, "two-step seek");
                else
                    CHECK(two == dom.endAll());
            }
    }
    } // namespace

    // Case 4: seeking over layouts with empty pieces in every position
    // (reference: the pieces' own sweeps; end position id == numElements).
    TEST(seeking)
    {
        checkSeek(cnt({A, B, C}));
        checkSeek(cnt({E, A, B}));
        checkSeek(cnt({A, E, B}));
        checkSeek(cnt({A, B, E}));
        checkSeek(cnt({A, E, E, B, E, E}));
        checkSeek(cnt({E}));
        checkSeek(cnt({E, E}));
    }

    namespace
    {
    /// Visits every element of \a dom from inside a parallel region via
    /// allElements() and returns the merged list (patch, lowerCorner) sorted.
    std::vector<std::tuple<index_t,real_t,real_t> >
    threadedSweep(const gsCompositeDomain<real_t> & dom)
    {
        typedef std::tuple<index_t,real_t,real_t> Key;
        std::vector<Key> all;
#ifdef _OPENMP
#   pragma omp parallel num_threads(4)
#endif
        {
            std::vector<Key> mine;
            for (auto & e : dom.allElements())
            {
                gsVector<real_t> lo = e.lowerCorner();
                mine.push_back(Key(e.patchIndex(), lo[0], lo[1]));
            }
#ifdef _OPENMP
#   pragma omp critical
#endif
            all.insert(all.end(), mine.begin(), mine.end());
        }
        std::sort(all.begin(), all.end());
        return all;
    }

    void checkThreaded(const Cnt & c)
    {
        Layout L(c);
        gsCompositeDomain<real_t> dom(L.pieces);

        std::vector<std::tuple<index_t,real_t,real_t> > ref, got = threadedSweep(dom);
        for (size_t k = 0; k != L.ref.size(); ++k)
            ref.push_back(std::make_tuple(L.ref[k].patch, L.ref[k].lo[0], L.ref[k].lo[1]));
        std::sort(ref.begin(), ref.end());

        // every element exactly once: same multiset as the reference
        CHECK_EQUAL(ref.size(), got.size());
        for (size_t k = 0; k != std::min(ref.size(), got.size()); ++k)
        {
            CHECK_EQUAL(std::get<0>(ref[k]), std::get<0>(got[k]));
            CHECK_CLOSE(std::get<1>(ref[k]), std::get<1>(got[k]), cornerTol());
            CHECK_CLOSE(std::get<2>(ref[k]), std::get<2>(got[k]), cornerTol());
        }
    }
    } // namespace

    // Case 5: threads each sweep their chunk of allElements() (chunk start =
    // beginAll() += chunk_start); the union must be every element once.
    // Four threads on a composite with empty pieces, and on one with fewer
    // elements (2) than threads, where some threads get no work. No exception
    // may escape from inside the parallel region.
    TEST(threaded_sweep)
    {
        checkThreaded(cnt({E, A, E, B, C, E}));
        checkThreaded(cnt({A, B, C}));
        checkThreaded(cnt({E, S, E, S, E}));
    }

    // Case 6: a composite built from a domain list has no topology; topology()
    // must throw (GISMO_ENSURE, active in every build) instead of
    // dereferencing a null topology pointer.
    TEST(domain_list_has_no_topology)
    {
        Layout L(cnt({A, B}));
        gsCompositeDomain<real_t> dom(L.pieces);
        CHECK_THROW(dom.topology(), std::exception);
    }

}
