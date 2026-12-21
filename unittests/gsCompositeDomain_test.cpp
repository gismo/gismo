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

SUITE(gsCompositeDomain_test)
{
    /// A piece without elements (a fully empty patch of a multipatch).
    class gsEmptyDomain : public gsDomain<real_t>
    {
    public:
        iterator beginAll() const override { return this->endAll(); }
        size_t numElements() const override { return 0; }
        short_t dim() const override { return 2; }
    };

    // Iteration over composites made from a list of pieces, for piece layouts
    // with empty pieces first, in the middle, last and consecutive, with no
    // empty piece, and with only empty pieces. A layout is a string with one
    // letter per piece: E = empty, A = 2x1 elements, B = 1x3, C = 2x2,
    // S = 1x1 (elements in x times y). Piece i is the square [i,i+1]^2,
    // tagged with patch index i, so that its corners identify the piece.
    // The reference is the concatenation of the pieces' own sweeps (each
    // piece iterated on its own, without the composite): ids 0..n-1 (running
    // count), local ids 0..m_k-1 and patch tags from the construction, and
    // corners from the pieces' own iterators. Checked per layout:
    // - counts: numElements() is the sum over pieces, nPieces() counts the
    //   empty pieces, subdomain(k) is piece k;
    // - ++ sweep: the metadata of every step equals the reference, the
    //   element areas sum to the number of non-empty pieces (each is a unit
    //   square tiled by its elements, an oracle independent of the
    //   reference), and beginAll() == endAll() for an all-empty composite;
    // - seeking: beginAll() += k lands on element k, += n is the end (also
    //   with trailing empty pieces) and two successive seeks agree with the
    //   single seek;
    // - threads each sweep allElements() and the union is every element
    //   once (also with fewer elements than threads, where some threads get
    //   no work); no exception may escape the parallel region;
    // - a composite built from a domain list has no topology: topology()
    //   must throw (GISMO_ENSURE, active in every build) instead of
    //   dereferencing a null topology pointer.
    TEST(piece_layouts)
    {
        // Tolerance for comparing corner coordinates that stem from the same knots.
        const real_t tol = 10 * math::limits::epsilon();
        const std::string kinds("EABCS");
        const index_t nxOf[] = {0, 2, 1, 2, 1};
        const index_t nyOf[] = {0, 1, 3, 2, 1};
        const char * layouts[] = {"ABC", "EAB", "AEB", "ABE", "AEEB", "EEAEE",
                                  "AEEBEE", "EAEBCE", "ESESE", "AB",
                                  "E", "EE", "EEE"};

        for (const char * lay : layouts)
        {
            const std::string name(lay);
            std::vector<memory::shared_ptr<gsTensorBSplineBasis<2, real_t> > > bases;
            std::vector<gsDomain<real_t>::Ptr> pieces;
            std::vector<index_t> refPatch;
            std::vector<size_t> refLocal;
            std::vector<gsVector<real_t> > refLo, refUp;
            size_t nonEmpty = 0;
            index_t nExpected = 0;
            for (size_t i = 0; i != name.size(); ++i)
            {
                const size_t kind = kinds.find(name[i]);
                gsDomain<real_t>::Ptr p;
                if (0 == kind)
                    p = memory::make_shared(new gsEmptyDomain());
                else
                {
                    // degree 1: nx-1 interior knots give nx elements
                    gsKnotVector<real_t> kx(real_t(i), real_t(i + 1), nxOf[kind] - 1, 2);
                    gsKnotVector<real_t> ky(real_t(i), real_t(i + 1), nyOf[kind] - 1, 2);
                    // the domain refers to its basis, which must outlive it
                    bases.push_back(memory::make_shared(
                        new gsTensorBSplineBasis<2, real_t>(kx, ky)));
                    p = bases.back()->domain();
                    ++nonEmpty;
                    nExpected += nxOf[kind] * nyOf[kind];
                }
                p->setPatchIndex(i);
                pieces.push_back(p);

                size_t loc = 0;
                for (auto it = p->beginAll(); it != p->endAll(); ++it, ++loc)
                {
                    refPatch.push_back((index_t)i);
                    refLocal.push_back(loc);
                    refLo.push_back(it.lowerCorner());
                    refUp.push_back(it.upperCorner());
                }
            }
            const size_t n = refPatch.size();
            // Hand count from the layout letters: A = 2, B = 3, C = 4, S = 1 elements, E = none.
            CHECK_EQUAL(nExpected, (index_t)n);

            gsCompositeDomain<real_t> dom(pieces);
            CHECK_EQUAL(n, dom.numElements());
            CHECK_EQUAL(pieces.size(), dom.nPieces());
            for (size_t k = 0; k != pieces.size(); ++k)
                CHECK(dom.subdomain(k).get() == pieces[k].get());

            // Iterators to compare with the reference, and the element
            // index each one must be at.
            std::vector<gsDomainIteratorWrapper<real_t> > probes;
            std::vector<size_t> expect;

            // ++ sweep; the iterator state at every step is kept for the
            // metadata check below.
            size_t cnt = 0;
            real_t area = 0;
            for (auto it = dom.beginAll(); it != dom.endAll(); ++it, ++cnt)
            {
                if (cnt >= n) break; // guards the reference; a wrong count is reported below
                probes.push_back(it);
                expect.push_back(cnt);
                area += (it.upperCorner() - it.lowerCorner()).prod();
            }
            CHECK_EQUAL(n, cnt);
            // Tolerance: a sum of at most a dozen element areas, each rounded
            // once from knot differences, is exact up to a few eps per term.
            CHECK_CLOSE((real_t)nonEmpty, area, 100 * math::limits::epsilon());
            CHECK_EQUAL(0 == n, dom.beginAll() == dom.endAll());

            // range-for visits every element once (nothing if all pieces are empty)
            size_t visited = 0;
            for (auto & e : dom.allElements())
            {
                GISMO_UNUSED(e);
                ++visited;
            }
            CHECK_EQUAL(n, visited);

            // beginAll() += k lands on element k
            for (size_t k = 0; k != n; ++k)
            {
                auto it = dom.beginAll();
                it += k;
                probes.push_back(it);
                expect.push_back(k);
            }
            // += n is the end, also with trailing empty pieces; += 0 on an
            // empty composite is already the end
            auto endIt = dom.beginAll();
            endIt += n;
            CHECK(endIt == dom.endAll());
            CHECK_EQUAL(n, endIt.id());

            // two-step seeks agree with the single seek
            for (size_t s = 0; s <= n; ++s)
                for (size_t k = 0; s + k <= n; ++k)
                {
                    auto two = dom.beginAll();
                    two += s;
                    two += k;
                    if (s + k < n)
                    {
                        probes.push_back(two);
                        expect.push_back(s + k);
                    }
                    else
                        CHECK(two == dom.endAll());
                }

            // Metadata of every collected iterator against the reference.
            // The patch tag equals the piece position in every layout used here.
            for (size_t p = 0; p != probes.size(); ++p)
            {
                const gsDomainIteratorWrapper<real_t> & it = probes[p];
                const size_t k = expect[p];
                CHECK_EQUAL(k, it.id());
                CHECK_EQUAL(refPatch[k], it.patchIndex());
                CHECK_EQUAL(refPatch[k], it.subdomainIndex());
                CHECK_EQUAL(refLocal[k], (size_t)it.localId());
                const bool sameLo = (refLo[k] - it.lowerCorner()).norm() <= tol;
                const bool sameUp = (refUp[k] - it.upperCorner()).norm() <= tol;
                CHECK(sameLo);
                CHECK(sameUp);
                if (!sameLo || !sameUp)
                    gsInfo << "mismatch in layout " << name << " at element " << k << "\n";
            }

            // Each thread sweeps its chunk of allElements() (chunk start =
            // beginAll() += chunk_start); the merged (patch, lower corner)
            // list, sorted, must equal the sorted reference.
            typedef std::tuple<index_t, real_t, real_t> Key;
            std::vector<Key> got, ref;
#ifdef _OPENMP
#           pragma omp parallel num_threads(4)
#endif
            {
                std::vector<Key> mine;
                for (auto & e : dom.allElements())
                {
                    gsVector<real_t> lo = e.lowerCorner();
                    mine.push_back(Key(e.patchIndex(), lo[0], lo[1]));
                }
#ifdef _OPENMP
#               pragma omp critical
#endif
                got.insert(got.end(), mine.begin(), mine.end());
            }
            std::sort(got.begin(), got.end());
            for (size_t k = 0; k != n; ++k)
                ref.push_back(Key(refPatch[k], refLo[k][0], refLo[k][1]));
            std::sort(ref.begin(), ref.end());

            CHECK_EQUAL(ref.size(), got.size());
            for (size_t k = 0; k != math::min(ref.size(), got.size()); ++k)
            {
                CHECK_EQUAL(std::get<0>(ref[k]), std::get<0>(got[k]));
                CHECK_CLOSE(std::get<1>(ref[k]), std::get<1>(got[k]), tol);
                CHECK_CLOSE(std::get<2>(ref[k]), std::get<2>(got[k]), tol);
            }

            CHECK_THROW(dom.topology(), std::exception);
        }
    }

    // Composite built from a multibasis: a 2x1 grid of patches, refined once
    // so that each patch has several elements. Oracle: the concatenation of
    // the patch bases' own domain sweeps, with patch/subdomain index i and the
    // piece-local index taken from the construction. At every step id() is
    // the running index, localId() the index inside the patch, and the corners
    // equal the patch sweep's; nPieces(), numElements() and topology() (the
    // multibasis' own) are checked as well.
    TEST(no_empty_piece_multibasis)
    {
        // Tolerance for comparing corner coordinates that stem from the same knots.
        const real_t tol = 10 * math::limits::epsilon();
        gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1);
        gsMultiBasis<real_t> mb(mp);
        mb.uniformRefine();

        std::vector<index_t> refPatch;
        std::vector<size_t> refLocal;
        std::vector<gsVector<real_t> > refLo, refUp;
        for (size_t i = 0; i != mb.nBases(); ++i)
        {
            gsDomain<real_t>::Ptr p = mb.basis(i).domain(); // refers to the basis inside mb
            size_t loc = 0;
            for (auto it = p->beginAll(); it != p->endAll(); ++it, ++loc)
            {
                refPatch.push_back((index_t)i);
                refLocal.push_back(loc);
                refLo.push_back(it.lowerCorner());
                refUp.push_back(it.upperCorner());
            }
        }

        gsCompositeDomain<real_t> dom(mb);
        CHECK_EQUAL(2u, dom.nPieces());
        CHECK(refPatch.size() > 2);
        CHECK_EQUAL(refPatch.size(), dom.numElements());

        size_t n = 0;
        for (auto it = dom.beginAll(); it != dom.endAll(); ++it, ++n)
        {
            if (n >= refPatch.size()) break; // guards the reference; a wrong count is reported above
            CHECK_EQUAL(n, it.id());
            CHECK_EQUAL(refPatch[n], it.patchIndex());
            CHECK_EQUAL(refPatch[n], it.subdomainIndex());
            CHECK_EQUAL(refLocal[n], (size_t)it.localId());
            CHECK((refLo[n] - it.lowerCorner()).norm() <= tol);
            CHECK((refUp[n] - it.upperCorner()).norm() <= tol);
        }
        CHECK_EQUAL(refPatch.size(), n);
        CHECK(&dom.topology() == &mb.topology());
    }

}
