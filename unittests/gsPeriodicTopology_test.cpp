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

SUITE(gsPeriodicTopology_test)
{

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

/// Planar annulus r0 <= r <= r1 over the periodic tensor basis of d: periodic angle in direction 0, NNP radial functions.
TG annulus(const PeriodDesc & d, real_t r0, real_t r1)
{
    const index_t n = d.n();
    gsMatrix<real_t> c(n * NNP, 2);
    for (index_t ip = 0; ip != n; ++ip)
        for (index_t iq = 0; iq != NNP; ++iq)
        {
            const real_t r = r0 + (r1 - r0) * real_t(iq) / real_t(NNP - 1);
            c.row(gidx(0, ip, iq, n, NNP)) << r * math::cos(2 * PI * real_t(ip) / real_t(n)),
                                              r * math::sin(2 * PI * real_t(ip) / real_t(n));
        }
    return TG(makeTB(d, 0), c);
}

/// Two stacked annuli, the inner one on 1 <= r <= 1.5, the outer on 1.5 <= r <= 2 and, if reversed, with its angle direction
/// reversed. The interface is given explicitly, so that the orientation flag is not detected from the geometry.
MP twoAnnuli(const PeriodDesc & d, bool reversed)
{
    TG outer = annulus(d, 1.5, 2.0);
    if (reversed) outer.reverse(0);
    std::vector<gsGeometry<real_t>*> pc;
    pc.push_back(annulus(d, 1.0, 1.5).clone().release());
    pc.push_back(outer.clone().release());
    std::vector<patchSide> bnd;
    bnd.push_back(patchSide(0, boundary::south));
    bnd.push_back(patchSide(1, boundary::north));
    std::vector<boundaryInterface> ifc;
    ifc.push_back(boundaryInterface(patchSide(0, boundary::north), patchSide(1, boundary::south), !reversed));
    return MP(pc, bnd, ifc);
}

/// The interface bi couples n function pairs of its two patches whose control points coincide.
void checkCoupled(const MP & mp, const boundaryInterface & bi, index_t n, const std::string & w)
{
    gsMatrix<index_t> b1, b2;
    const gsGeometry<real_t> & g1 = mp.patch(bi.first().patch), & g2 = mp.patch(bi.second().patch);
    g1.basis().matchWith(bi, g2.basis(), b1, b2);
    eq(b1.size(), n, w + " functions on the first side");
    eq(b2.size(), n, w + " functions on the second side");
    if (b1.size() != n || b2.size() != n) return;
    real_t dist = 0;
    for (index_t k = 0; k != n; ++k)
        dist = (std::max)(dist, (g1.coef(b1(k)) - g2.coef(b2(k))).norm());
    // The radii are at most 2, so the roundoff of a coupled pair is a few TOL_VAL.
    if (!(dist <= 2 * TOL_VAL)) fail(w + ": coupled control points are " + num(dist) + " apart");
}

/// L2 error of the Poisson problem with the harmonic solution x + 2xy as Dirichlet data on the boundary of mp, after nref uniform refinements.
real_t poissonError(const MP & mp, index_t nref)
{
    MB mb(mp);
    for (index_t r = 0; r < nref; ++r) mb.uniformRefine();
    gsFunctionExpr<real_t> g("x + 2*x*y", 2), zero("0", 2);
    gsBoundaryConditions<real_t> bc;
    for (MP::const_biterator it = mp.bBegin(); it != mp.bEnd(); ++it)
        bc.addCondition(*it, condition_type::dirichlet, &g);
    bc.setGeoMap(mp);
    gsExprAssembler<real_t> A(1, 1);
    A.setIntegrationElements(mb);
    gsExprEvaluator<real_t> ev(A);
    auto G = A.getMap(mp);
    auto u = A.getSpace(mb);
    auto ff = A.getCoeff(zero, G);
    u.setup(bc, dirichlet::l2Projection, 0);
    A.initSystem();
    A.assemble(igrad(u, G) * igrad(u, G).tr() * meas(G), u * ff * meas(G));
    gsSparseSolver<real_t>::LU solver;
    solver.compute(A.matrix());
    gsMatrix<real_t> x = solver.solve(A.rhs());
    auto s = A.getSolution(u, x);
    auto gex = ev.getVariable(g, G);
    return math::sqrt(ev.integral((s - gex).sqNorm() * meas(G)));
}

} // namespace

// isPeriodic(dir) is true exactly in the periodic direction.  A periodic cylinder has only its clamped sides as boundaries, no interface,
// and excludes its periodic sides (also after computeTopology and with explicit lists, which drop the periodic sides).
TEST(topo_multipatch_construction)
{
    const PeriodDesc d = caseC2u(2, 4);
    const TB t0 = makeTB(d, 0), t1 = makeTB(d, 1), flat(npKnots(), npKnots());
    const gsBasis<real_t> * b[] = {&t0, &t1, &flat};
    // Rows: the bases periodic in direction 0, periodic in direction 1 and non-periodic; columns: the directions.
    const bool expected[3][2] = {{true, false}, {false, true}, {false, false}};
    for (index_t i = 0; i != 3; ++i)
        for (index_t dir = 0; dir != 2; ++dir)
            eq(b[i]->isPeriodic(dir), expected[i][dir], "basis " + std::to_string(i) + " direction " + std::to_string(dir));
    eq(static_cast<const gsBasis<real_t> &>(convert(d)).isPeriodic(0), true, "1D basis");
    // Constructor: the clamped sides south and north are the 2 boundaries, west and east are the 2 excluded sides, and there is no
    // interface; computeTopology must give the same counts.
    MP mp(cyl(0));
    checkCounts(mp, 2, 0, 2, "constructor");
    eq(mp.isBoundary(0, boxSide(boundary::south)) && mp.isBoundary(0, boxSide(boundary::north)), true, "clamped sides are boundaries");
    eq(mp.isBoundary(0, boxSide(boundary::west)) || mp.isBoundary(0, boxSide(boundary::east)), false, "periodic sides are no boundaries");
    mp.computeTopology();
    checkCounts(mp, 2, 0, 2, "computeTopology");
    // Explicit lists name the periodic sides west and east as a boundary and as a self-interface on purpose; the constructor must
    // drop them and leave the 2 clamped boundaries and the 2 excluded sides.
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
    // setPatch: after resize, replacing a flat patch by a cylinder and back, and filling two slots; each periodic patch excludes 2 sides.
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
    // removePatch: removing the cylinder must not leave its excluded sides behind; the flat patch keeps its 4 boundaries.
    MP rp;
    rp.addPatch(flatPatch());
    rp.addPatch(cyl(5));
    rp.removePatch(1);
    rp.computeTopology();
    eq(rp.nExcluded() + rp.excludedSides().size(), 0, "removePatch leaves no excluded side");
    eq(rp.nBoundary(), 4, "removePatch boundaries of the flat patch");
    // setPeriodic on a patch that was added in its stored n+m-slice (non-periodic) form: after computeTopology its periodic sides are excluded.
    const PeriodDesc d = caseC2u(2, 4);
    MP mc;
    mc.addPatch(TG(stretchedKV(d), npKnots(), expandTG(cyl(0).coefs(), d, 0)));
    static_cast<TG &>(mc.patch(0)).setPeriodic(0);
    mc.computeTopology();
    checkCounts(mc, 2, 0, 2, "setPeriodic then computeTopology");
    // swap: the excluded sides travel with their patches.
    MP a(cyl(0)), b(flatPatch());
    a.swap(b);
    eq(a.nExcluded(), 0, "swap, flat patch");
    eq(b.nExcluded(), 2, "swap, cylinder");
    // Copy, move and assignment of the cylinder multipatch carry the 2 excluded sides.
    const MP copied(b);
    MP src(cyl(0)), assigned;
    const MP moved(give(src));
    assigned = b;
    eq(copied.nExcluded() == 2 && moved.nExcluded() == 2 && assigned.nExcluded() == 2, true, "copy, move, assignment");
    // Clearing: clearTopology drops boundaries and interfaces but keeps the exclusions; clearAll drops those too.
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
    // Topology: of the 4 clamped sides 2 are boundaries and 2 form the interface; the 4 periodic sides are excluded.
    MP mp;
    mp.addPatch(cyl(0));
    mp.addPatch(cyl(1));
    mp.computeTopology();
    checkCounts(mp, 2, 1, 4, "stacked cylinders");
    if (1 != mp.nInterfaces()) return;
    // Interface map: a point on the first side at parameter ts[i] along the interface maps to the same physical point on the second side.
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
    // addBasis: the two periodic bases exclude their west and east sides, the flat one excludes none (the topology is not yet complete).
    MB mb;
    mb.addBasis(tb.clone());
    mb.addBasis(tb.clone().release());
    mb.addBasis(flat.clone());
    checkCounts(mb.topology(), 0, 0, 4, "addBasis", false);
    eq(excl(mb.topology(), 0, boundary::west) && excl(mb.topology(), 0, boundary::east) &&
       excl(mb.topology(), 1, boundary::west) && excl(mb.topology(), 1, boundary::east), true, "periodic sides excluded");
    eq(excl(mb.topology(), 2, boundary::west) || excl(mb.topology(), 2, boundary::east) ||
       excl(mb.topology(), 2, boundary::south) || excl(mb.topology(), 2, boundary::north), false, "flat basis has none");
    // A stale topology: t4 has all four sides as boundaries; `stale` has direction 0 excluded, which a flat basis must not inherit.
    gsBoxTopology t4(2, 1), stale(2, 1);
    t4.addAutoBoundaries();
    stale.excludeDirection(0, 0);
    stale.addAutoBoundaries();
    eq(stale.nExcluded(), 2, "stale topology");
    MB::BasisContainer bc(1, tb.clone().release()), bl(1, tb.clone().release()), fb(1, flat.clone().release());
    checkCounts(MB(bc, t4).topology(), 2, 0, 2, "basis list with a topology");
    eq(MB(fb, stale).topology().nExcluded(), 0, "stale excluded sides of a flat basis");
    // Explicit lists naming the periodic side west as a boundary and west-east as an interface: the periodic sides are dropped from
    // both lists, north stays a boundary.
    std::vector<patchSide> bnd;
    bnd.push_back(patchSide(0, boundary::west));
    bnd.push_back(patchSide(0, boundary::north));
    std::vector<boundaryInterface> ifc;
    ifc.push_back(boundaryInterface(patchSide(0, boundary::west), patchSide(0, boundary::east), static_cast<short_t>(2)));
    const MB listed(bl, bnd, ifc);
    checkCounts(listed.topology(), 1, 0, 2, "basis list with explicit lists", false);
    eq(listed.topology().isBoundary(patchSide(0, boundary::north)), true, "north kept as boundary");
    // A multibasis from the cylinder multipatch has the counts of the basis itself; a multipatch holding a periodic curve has no
    // boundary and no interface, its two ends are the 2 excluded sides.
    const MP cylinder(cyl(0)), curve(makeCurve(caseC2u(2, 4), crvCoefs(caseC2u(2, 4))));
    checkCounts(MB(cylinder).topology(), 2, 0, 2, "from a multipatch");
    checkCounts(curve, 0, 0, 2, "curve");
}

// A NURBS basis over a periodic tensor basis reports the periodic direction, and a NURBS cylinder has no boundary or interface on its periodic
// sides.  With unit weights the NURBS cylinder is the B-spline cylinder: its values equal those of the B-spline geometry on a point grid.
TEST(topo_nurbs_periodic)
{
    // Basis: the NURBS basis reports exactly the direction of the underlying periodic tensor basis as periodic.
    const PeriodDesc d = caseC2u(2, 4);
    for (index_t dir = 0; dir != 2; ++dir)
    {
        const gsTensorNurbsBasis<2, real_t> nb(makeTB(d, dir));
        eq(nb.isPeriodic(dir), true, "periodic direction " + std::to_string(dir));
        eq(nb.isPeriodic(1 - dir), false, "clamped direction " + std::to_string(1 - dir));
    }
    // Geometry: the NURBS cylinder over the cylinder's basis (all weights one) has the same topology as the B-spline cylinder c.
    const TG c = cyl(0);
    const gsTensorNurbs<2, real_t> g(gsTensorNurbsBasis<2, real_t>(c.basis()), c.coefs());
    MP mp(g);
    checkCounts(mp, 2, 0, 2, "NURBS cylinder");
    eq(mp.isBoundary(0, boxSide(boundary::west)) || mp.isBoundary(0, boxSide(boundary::east)), false, "periodic sides are no boundaries");
    // With unit weights the denominator of the rational basis is the sum of the B-spline basis functions, which is 1, so g and c
    // coincide.  The grid includes both ends of the periodic direction.
    const gsMatrix<real_t> U = gsPointGrid(c.support(), 200);
    checkMatClose(g.eval(U), c.eval(U), "NURBS cylinder with unit weights");
}

// Across an interface of two annuli the coupled control points coincide, from either side, whether the angle of the second patch is
// aligned with the first or reversed. n = 12 with m = 3 = p (caseC2u) and with m = 2 != p (all knots doubled).
TEST(topo_matchwith_reversed_periodic)
{
    const PeriodDesc ds[] = {caseC2u(3, 12), caseC1c(3, 6, 2)};
    const index_t expectedM[] = {3, 2};
    for (index_t id = 0; id != 2; ++id)
        for (index_t rev = 0; rev != 2; ++rev)
        {
            const bool reversed = (1 == rev);
            const std::string w = ds[id].tag + (reversed ? " reversed" : " aligned");
            const MP mp = twoAnnuli(ds[id], reversed);
            eq(static_cast<const TB &>(mp.patch(0).basis()).component(0).numCrossingFunctions(), expectedM[id], w + " crossing functions");
            if (1 != mp.nInterfaces())
            {
                eq(mp.nInterfaces(), 1, w + " interfaces");
                continue;
            }
            // The two sides of the interface: the coupled control points seen from patch 0 and, with the interface reversed, from patch 1.
            checkCoupled(mp, mp.interfaces()[0], ds[id].n(), w + ", from patch 0");
            checkCoupled(mp, boundaryInterface(patchSide(1, boundary::south), patchSide(0, boundary::north), !reversed),
                         ds[id].n(), w + ", from patch 1");
        }
}

// Poisson on two annuli with a harmonic solution: the reversed second patch spans the same space on the same domain, so its error
// equals the aligned one at every refinement level, and the aligned error converges with a factor of at least 3 per refinement.
TEST(topo_matchwith_reversed_poisson)
{
    const PeriodDesc d = caseC2u(3, 12);
    const MP aligned = twoAnnuli(d, false), reversed = twoAnnuli(d, true);
    real_t e[2] = {0, 0};
    for (index_t nref = 1; nref <= 2; ++nref)
    {
        e[nref - 1] = poissonError(aligned, nref);
        const real_t er = poissonError(reversed, nref);
        const std::string w = "refinement " + std::to_string(nref);
        // The two systems differ by a permutation of the unknowns, so the errors differ by solver and quadrature roundoff, amplified
        // by the cancellation in s - g at these small errors: relative differences up to about 1e-11 are observed. TOL_APPROX bounds it.
        if (!(math::abs(er - e[nref - 1]) <= TOL_APPROX * e[nref - 1]))
            fail(w + ": reversed error " + num(er) + " differs from the aligned error " + num(e[nref - 1]));
    }
    // Cubic splines converge at order 4 in L2, a ratio near 16 per uniform refinement (15 observed here). 3 is a loose lower bound
    // that a first-order defect at the interface (ratio 1.86 for the reversed patch without the periodic remap) does not reach.
    if (!(e[1] * 3 <= e[0])) fail("aligned error " + num(e[0]) + " -> " + num(e[1]) + " drops by less than a factor 3");
}

}
