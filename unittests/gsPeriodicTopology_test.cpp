/** @file gsPeriodicTopology_test.cpp

    @brief Multipatch and multibasis topology of periodic patches: the two
    sides of a periodic direction are excluded from boundaries and
    interfaces and the bookkeeping survives copies, swaps and patch changes.

    Author(s): Hugo Verhelst

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
**/

#include "gismo_unittest.h"
#include "gsPeriodicTestUtils.h"

using namespace gismo::periodic_test;

namespace {

typedef gsMultiPatch<real_t> MP;
typedef gsMultiBasis<real_t> MB;

/// Periodic cylinder (cos theta, sin theta, z0 + z), periodic in direction 0, 4 x NNP functions.
TG cyl(real_t z0)
{
    const PeriodDesc d = caseC2u(2, 4);
    gsMatrix<real_t> c(d.n() * NNP, 3);
    for (index_t ip = 0; ip != d.n(); ++ip)
        for (index_t iq = 0; iq != NNP; ++iq)
            c.row(gidx(0, ip, iq, d.n(), NNP)) << math::cos(2 * PI * real_t(ip) / real_t(d.n())),
                math::sin(2 * PI * real_t(ip) / real_t(d.n())), z0 + real_t(iq) / real_t(NNP - 1);
    return TG(makeTB(d, 0), c);
}

/// Non-periodic patch far away from every cylinder.
TG flatPatch()
{
    gsMatrix<real_t> c(NNP * NNP, 3);
    for (index_t k = 0; k != NNP * NNP; ++k) c.row(k) << real_t(k % NNP) / 4 + 10, real_t(k / NNP) / 4, 0;
    return TG(npKnots(), npKnots(), c);
}

bool excl(const gsBoxTopology & t, index_t p, boundary::side s) { return t.isExcluded(patchSide(p, s)); }

/// The topology t has nb boundaries, ni interfaces and nx excluded sides and, if complete, every side is an interface half, a
/// boundary or excluded (checkConsistency warns on stderr otherwise).
void checkCounts(const gsBoxTopology & t, size_t nb, size_t ni, size_t nx, const std::string & w, bool complete = true)
{
    eq(t.nBoundary(), nb, w + " boundaries");
    eq(t.nInterfaces(), ni, w + " interfaces");
    eq(t.nExcluded(), nx, w + " excluded sides");
    if (!complete) return;
    eq(t.nBoxes() * 2 * t.dim(), (size_t)(2 * t.nInterfaces() + t.nBoundary() + t.nExcluded()), w + " side count");
    t.checkConsistency();
}

} // namespace

SUITE(gsPeriodicTopology_test)
{

// isPeriodic(dir) is true exactly in the periodic direction.  A periodic cylinder has only its clamped sides as boundaries, no interface,
// and excludes its periodic sides (also after computeTopology and with explicit lists, which drop the periodic sides).
TEST(topo_multipatch_construction)
{
    const PeriodDesc d = caseC2u(2, 4);
    const TB t0 = makeTB(d, 0), t1 = makeTB(d, 1), flat(npKnots(), npKnots());
    const gsBasis<real_t> * b[] = {&t0, &t1, &flat};
    const bool expected[3][2] = {{true, false}, {false, true}, {false, false}};
    for (index_t i = 0; i != 3; ++i)
        for (index_t dir = 0; dir != 2; ++dir)
            eq(b[i]->isPeriodic(dir), expected[i][dir], "basis " + std::to_string(i) + " direction " + std::to_string(dir));
    eq(static_cast<const gsBasis<real_t> &>(convert(d)).isPeriodic(0), true, "1D basis");
    MP mp(cyl(0));
    checkCounts(mp, 2, 0, 2, "constructor");
    eq(mp.isBoundary(0, boxSide(boundary::south)) && mp.isBoundary(0, boxSide(boundary::north)), true, "clamped sides are boundaries");
    eq(mp.isBoundary(0, boxSide(boundary::west)) || mp.isBoundary(0, boxSide(boundary::east)), false, "periodic sides are no boundaries");
    mp.computeTopology();
    checkCounts(mp, 2, 0, 2, "computeTopology");
    MP::PatchContainer pc;
    pc.push_back(cyl(0).clone().release());
    std::vector<patchSide> bnd;
    bnd.push_back(patchSide(0, boundary::west));  bnd.push_back(patchSide(0, boundary::south));
    bnd.push_back(patchSide(0, boundary::east));  bnd.push_back(patchSide(0, boundary::north));
    std::vector<boundaryInterface> ifc(1, boundaryInterface(patchSide(0, boundary::west), patchSide(0, boundary::east), static_cast<short_t>(2)));
    checkCounts(MP(pc, bnd, ifc), 2, 0, 2, "explicit lists");
}

// The excluded sides follow setPatch (after resize, replacing a periodic by a flat
// patch and back), removePatch (no stale entries), setPeriodic on a patch that was
// added closed, and copy, move, assignment, swap and clearing.
TEST(topo_multipatch_changes)
{
    MP mr;
    mr.addPatch(flatPatch());
    mr.resize(2);
    mr.setPatch(0, cyl(0).clone());
    eq(mr.nExcluded(), 2, "setPatch after resize");
    eq(excl(mr, 0, boundary::west) && excl(mr, 0, boundary::east), true, "setPatch excluded sides");
    mr.setPatch(0, flatPatch().clone());
    eq(mr.nExcluded(), 0, "setPatch flat");
    mr.setPatch(1, cyl(0).clone());
    mr.setPatch(0, cyl(0).clone());
    eq(mr.nExcluded(), 4, "two cylinders");
    MP rp;
    rp.addPatch(flatPatch());
    rp.addPatch(cyl(5));
    rp.removePatch(1);
    rp.computeTopology();
    eq(rp.nExcluded() + rp.excludedSides().size(), 0, "removePatch leaves no excluded side");
    eq(rp.nBoundary(), 4, "removePatch boundaries of the flat patch");
    const PeriodDesc d = caseC2u(2, 4);
    MP mc;
    mc.addPatch(TG(stretchedKV(d), npKnots(), expandTG(cyl(0).coefs(), d, 0)));
    static_cast<TG &>(mc.patch(0)).setPeriodic(0);
    mc.computeTopology();
    checkCounts(mc, 2, 0, 2, "setPeriodic then computeTopology");
    MP a(cyl(0)), b(flatPatch());
    a.swap(b);
    eq(a.nExcluded(), 0, "swap, flat patch");
    eq(b.nExcluded(), 2, "swap, cylinder");
    const MP copied(b);
    MP src(cyl(0)), assigned;
    const MP moved(give(src));
    assigned = b;
    eq(copied.nExcluded() == 2 && moved.nExcluded() == 2 && assigned.nExcluded() == 2, true, "copy, move, assignment");
    gsBoxTopology t = b.topology();
    t.clearTopology();
    checkCounts(t, 0, 0, 2, "clearTopology", false);
    t.clearAll();
    eq(t.nExcluded(), 0, "clearAll");
}

// Two cylinders stacked along the axis share one interface and the interface
// map takes points of one patch to the same points of the other.
TEST(topo_stacked_cylinders)
{
    MP mp;
    mp.addPatch(cyl(0));
    mp.addPatch(cyl(1));
    mp.computeTopology();
    checkCounts(mp, 2, 1, 4, "stacked cylinders");
    if (1 != mp.nInterfaces()) return;
    const boundaryInterface bi = mp.interfaces()[0];
    const gsGeometry<real_t> & g1 = mp.patch(bi.first().patch), & g2 = mp.patch(bi.second().patch);
    const gsAffineFunction<real_t> af(bi.dirMap(), bi.dirOrientation(), g1.support(), g2.support());
    const real_t ts[] = {0.1, 0.3, 0.7};
    for (index_t i = 0; i != 3; ++i)
    {
        gsMatrix<real_t> u(2, 1);
        u(bi.first().direction(), 0) = bi.first().parameter() ? real_t(1) : real_t(0);
        u(1 - bi.first().direction(), 0) = ts[i];
        checkMatClose(g2.eval(af.eval(u)), g1.eval(u), "interface point " + std::to_string(i));
    }
}

// A multibasis from a periodic basis, addBasis, a basis list with topology or explicit lists, or a multipatch excludes the periodic sides;
// stale exclusions are dropped for flat bases; the side count adds up for a curve too.
TEST(topo_multibasis)
{
    const TB tb = makeTB(caseC2u(2, 4), 0), flat(npKnots(), npKnots());
    checkCounts(MB(tb).topology(), 2, 0, 2, "from a basis");
    MB mb;
    mb.addBasis(tb.clone());
    mb.addBasis(tb.clone().release());
    mb.addBasis(flat.clone());
    checkCounts(mb.topology(), 0, 0, 4, "addBasis", false);
    eq(excl(mb.topology(), 0, boundary::west) && excl(mb.topology(), 0, boundary::east) &&
       excl(mb.topology(), 1, boundary::west) && excl(mb.topology(), 1, boundary::east), true, "periodic sides excluded");
    eq(excl(mb.topology(), 2, boundary::west) || excl(mb.topology(), 2, boundary::east) ||
       excl(mb.topology(), 2, boundary::south) || excl(mb.topology(), 2, boundary::north), false, "flat basis has none");
    gsBoxTopology t4(2, 1), stale(2, 1);
    t4.addAutoBoundaries();
    stale.excludeDirection(0, 0);
    stale.addAutoBoundaries();
    eq(stale.nExcluded(), 2, "stale topology");
    MB::BasisContainer bc(1, tb.clone().release()), bl(1, tb.clone().release()), fb(1, flat.clone().release());
    checkCounts(MB(bc, t4).topology(), 2, 0, 2, "basis list with a topology");
    eq(MB(fb, stale).topology().nExcluded(), 0, "stale excluded sides of a flat basis");
    std::vector<patchSide> bnd;
    bnd.push_back(patchSide(0, boundary::west));
    bnd.push_back(patchSide(0, boundary::north));
    std::vector<boundaryInterface> ifc;
    ifc.push_back(boundaryInterface(patchSide(0, boundary::west), patchSide(0, boundary::east), static_cast<short_t>(2)));
    const MB listed(bl, bnd, ifc);
    checkCounts(listed.topology(), 1, 0, 2, "basis list with explicit lists", false);
    eq(listed.topology().isBoundary(patchSide(0, boundary::north)), true, "north kept as boundary");
    const MP cylinder(cyl(0)), curve(makeCurve(caseC2u(2, 4), crvCoefs(caseC2u(2, 4))));
    checkCounts(MB(cylinder).topology(), 2, 0, 2, "from a multipatch");
    checkCounts(curve, 0, 0, 2, "curve");
}

// A NURBS basis over a periodic tensor basis reports the periodic direction, and a NURBS cylinder has no boundary or interface on its periodic sides.
TEST(topo_nurbs_periodic)
{
    const PeriodDesc d = caseC2u(2, 4);
    for (index_t dir = 0; dir != 2; ++dir)
    {
        const gsTensorNurbsBasis<2, real_t> nb(makeTB(d, dir));
        eq(nb.isPeriodic(dir), true, "periodic direction " + std::to_string(dir));
        eq(nb.isPeriodic(1 - dir), false, "clamped direction " + std::to_string(1 - dir));
    }
    const TG c = cyl(0);
    const gsTensorNurbs<2, real_t> g(gsTensorNurbsBasis<2, real_t>(c.basis()), c.coefs());
    MP mp(g);
    checkCounts(mp, 2, 0, 2, "NURBS cylinder");
    eq(mp.isBoundary(0, boxSide(boundary::west)) || mp.isBoundary(0, boxSide(boundary::east)), false, "periodic sides are no boundaries");
}

}
