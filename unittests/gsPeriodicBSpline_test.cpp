/** @file gsPeriodicBSpline_test.cpp

    @brief Periodic B-spline curves, tensor bases and tensor geometries (one periodic direction, the others clamped) and their XML
    round trips.  Expected values come from period descriptions and non-periodic reference bases (gsPeriodicTestUtils.h): sums of
    the index-aligned reference functions with the coefficients of the n reduced rows.

    Author(s): Hugo Verhelst

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
**/

#include "gismo_unittest.h"
#include "gsPeriodicTestUtils.h"

#include <cstdio>
#include <fstream>
#include <iomanip>

using namespace gismo::periodic_test;

SUITE(gsPeriodicBSpline_test)
{

namespace {

typedef const PeriodDesc &         PD;
typedef std::function<void(Crv &)> COp;
typedef std::function<void(TG &)>  GOp;

/// c is periodic with n basis functions and n coefficient rows.
bool checkCrv(const Crv & c, PD d, const std::string & w)
{
    eq(c.isPeriodic(), true, w + " periodic");
    eq(c.basis().size(), d.n(), w + " basis size");
    eq(c.coefs().rows(), d.n(), w + " coefficient rows");
    return c.isPeriodic() && c.basis().size() == d.n() && c.coefs().rows() == d.n();
}

/// Values (der = 0) or derivative of order der of c against the reference of the reduced rows cn.
void checkCrvVsRef(const Crv & c, PD d, const gsMatrix<real_t> & cn, const std::string & w, int der = 0)
{
    const gsMatrix<real_t> U = samplePoints(d);
    gsMatrix<real_t> r;
    if (0 == der) c.eval_into(U, r); else if (1 == der) c.deriv_into(U, r); else c.deriv2_into(U, r);
    checkMatClose(r, curveRef(d, cn, U, der), w + " order " + std::to_string(der), 0 == der ? TOL_VAL : TOL_DER);
}

/// A curve row: periodic curve of d, op, then the periodic curve of dp.  Exact
/// operations keep the values; approximate ones interpolate the old curve at
/// the anchors of the new basis, within the 1e-10 of TOL_APPROX.
struct CRow
{
    PeriodDesc d;
    std::string label;
    COp op;
    PeriodDesc dp;
    bool approx;
    CRow(PD d0, const std::string & l, const COp & o, PD dp0, bool a = false) : d(d0), label(l), op(o), dp(dp0), approx(a) {}
};

void runCrv(const CRow & r)
{
    const std::string w = r.d.tag + " " + r.label;
    const gsMatrix<real_t> cn = crvCoefs(r.d);
    Crv c = makeCurve(r.d, cn);
    if (!checkCrv(c, r.d, w + " before")) return;
    try { r.op(c); }
    catch (std::exception & e) { return fail(w + ": operation threw: " + e.what()); }
    if (!checkCrv(c, r.dp, w)) return;
    eq(c.degree(), r.dp.p, w + " degree");
    eq(c.basis().numCrossingFunctions(), r.dp.m(), w + " crossing functions");
    gsMatrix<real_t> got;
    const gsMatrix<real_t> U = r.approx ? c.basis().anchors() : samplePoints(r.dp);
    c.eval_into(U, got);
    if (!r.approx) checkKnots(knotsOf(c.knots()), stretchedKnots(r.dp), r.dp.scale(), w + " knots");
    checkMatClose(got, curveRef(r.d, cn, U), w + (r.approx ? " anchors" : " values"), r.approx ? TOL_APPROX : TOL_VAL);
}

/// n*NNP reduced rows of a generic planar surface.
gsMatrix<real_t> tgCoefs(PD d, int dir)
{
    gsMatrix<real_t> c(d.n() * NNP, 2);
    for (index_t ip = 0; ip != d.n(); ++ip)
        for (index_t iq = 0; iq != NNP; ++iq)
        {
            const real_t th = 2 * PI * real_t(ip) / real_t(d.n());
            c.row(gidx(dir, ip, iq, d.n(), NNP)) << math::cos(th) + real_t(0.1) * ip * ip + real_t(0.3) * iq,
                                                   math::sin(th) - real_t(0.05) * ip + real_t(0.2) * iq * iq;
        }
    return c;
}

/// 2 x npts tensor grid: the sample points of d along the periodic direction,
/// seven values along the clamped direction on [0,1].
gsMatrix<real_t> tgPoints(PD d, int dir)
{
    const gsMatrix<real_t> P = samplePoints(d);
    const real_t v[] = {0, 0.1, 0.25, 0.375, 0.5, 0.8, 1};
    gsMatrix<real_t> U(2, P.cols() * 7);
    for (index_t k = 0; k != U.cols(); ++k)
    {
        U(dir, k) = P(0, k % P.cols());
        U(1 - dir, k) = v[k / P.cols()];
    }
    return U;
}

/// All n*nnp basis function values: product of the folded R1 values of the
/// periodic direction and the values of the clamped basis on knots np.
gsMatrix<real_t> tbRef(PD d, int dir, const gsMatrix<real_t> & U, const KV & np)
{
    const gsMatrix<real_t> Bp = r1Dense(d, U.row(dir));
    const Basis npb(np);
    const gsMatrix<real_t> Bn = denseEval(npb, U.row(1 - dir), npb.size(), 0, 0);
    gsMatrix<real_t> out(d.n() * npb.size(), U.cols());
    for (index_t pt = 0; pt != U.cols(); ++pt)
        for (index_t ip = 0; ip != d.n(); ++ip)
            for (index_t iq = 0; iq != npb.size(); ++iq) out(gidx(dir, ip, iq, d.n(), npb.size()), pt) = Bp(ip, pt) * Bn(iq, pt);
    return out;
}

gsMatrix<real_t> tgRef(PD d, int dir, const gsMatrix<real_t> & cn, const gsMatrix<real_t> & U)
{
    return cn.transpose() * tbRef(d, dir, U, npKnots());
}

TG makeTG(PD d, int dir, const gsMatrix<real_t> & cn) { return TG(makeTB(d, dir), cn); }

/// b is periodic in direction dir with nper*nnp functions.
bool checkTB(const TB & b, int dir, index_t nper, index_t nnp, const std::string & w)
{
    eq(b.isPeriodic(), true, w + " periodic");
    eq(b.periodicDirection(), dir, w + " periodic direction");
    eq(b.size(), nper * nnp, w + " size");
    return b.isPeriodic() && b.periodicDirection() == dir && b.size() == nper * nnp;
}

bool checkTG(const TG & g, int dir, index_t nper, index_t nnp, const std::string & w)
{
    const bool ok = checkTB(g.basis(), dir, nper, nnp, w);
    eq(g.coefs().rows(), nper * nnp, w + " coefficient rows");
    return ok && g.coefs().rows() == nper * nnp;
}

void checkTGVsRef(const TG & g, PD d, int dir, const gsMatrix<real_t> & cn, const gsMatrix<real_t> & U,
                  const std::string & w, real_t tol = TOL_VAL)
{
    checkMatClose(g.eval(U), tgRef(d, dir, cn, U), w + " values", tol);
}

/// A tensor-geometry row: op on the periodic geometry of d gives the periodic geometry of dp (nnp functions along the clamped direction).
/// Exact operations keep the geometry.  Approximate ones (dd >= 0: degree change along dd, degree degDD afterwards) interpolate it on the
/// iso-lines through the anchors of the new 1D basis of direction dd.
void runTG(PD d, int dir, const std::string & label, const GOp & op, PD dp, index_t nnp, int dd = -1, short_t degDD = 0)
{
    const std::string w = d.tag + " D" + std::to_string(dir) + " " + label;
    const gsMatrix<real_t> cn = tgCoefs(d, dir);
    TG g = makeTG(d, dir, cn);
    if (!checkTG(g, dir, d.n(), NNP, w + " before")) return;
    try { op(g); }
    catch (std::exception & e) { return fail(w + ": operation threw: " + e.what()); }
    if (!checkTG(g, dir, dp.n(), nnp, w)) return;
    eq(g.basis().degree(dir), dp.p, w + " degree");
    checkKnots(knotsOf(g.basis().knots(dir)), stretchedKnots(dp), dp.scale(), w + " knots");
    if (dd < 0) return checkTGVsRef(g, d, dir, cn, tgPoints(dp, dir), w);
    eq(g.basis().degree(dd), degDD, w + " degree along the changed direction");
    const gsMatrix<real_t> A = g.basis().component(dd).anchors();
    gsMatrix<real_t> other = samplePoints(d), U(2, 0);
    if (dd == dir) other = (gsMatrix<real_t>(1, 6) << 0, 0.1, 0.25, 0.5, 0.8, 1).finished();
    U.resize(2, A.cols() * other.cols());
    for (index_t k = 0; k != U.cols(); ++k)
    {
        U(dd, k) = A(0, k / other.cols());
        U(1 - dd, k) = other(0, k % other.cols());
    }
    checkTGVsRef(g, d, dir, cn, U, w + " anchor lines", TOL_APPROX);
}

/// refineCoeff(i) of g keeps the geometry (values at U), the reduced row count and the periodicity, and leaves the periodic direction dir
/// with exactly the stretched knots of the description dp.  The knots are compared in full, so a missing or an extra inserted knot fails.
/// A function that crosses the seam consists of pieces at both ends of [a,b] and reports the hull [a,b] as its support, so refining it
/// inserts a knot into every element; a support reported on one side only would leave elements out and the knots would differ.
template<class G>
void checkRefineCoeff(G & g, int dir, index_t i, PD dp, const gsMatrix<real_t> & U, const std::string & w)
{
    const gsMatrix<real_t> before = g.eval(U);
    g.refineCoeff(i);
    eq(g.coefs().rows(), g.basis().size(), w + " reduced coefficient rows");
    eq(g.basis().isPeriodic(), true, w + " still periodic");
    checkMatClose(g.eval(U), before, w + " geometry unchanged");
    checkKnots(knotsOf(g.basis().knots(dir)), stretchedKnots(dp), dp.scale(), w + " knots");
}

/// Reads the first T of the xml file at path and removes the file.
template<class T>
memory::unique_ptr<T> readBack(const std::string & path)
{
    gsFileData<> in(path);
    memory::unique_ptr<T> r = in.getFirst<T>();
    std::remove(path.c_str());
    return r;
}

/// Writes obj to a temporary file and reads it back as T.
template<class T>
memory::unique_ptr<T> roundTrip(const T & obj, const std::string & name)
{
    const std::string path = gsFileManager::getTempPath() + "/gsPeriodicBSpline_test_" + name + ".xml";
    { gsFileData<> fd; fd << obj; fd.save(path); }
    return readBack<T>(path);
}

/// Reads the first T of an xml text through a temporary file.
template<class T>
memory::unique_ptr<T> readText(const std::string & text, const std::string & name)
{
    const std::string path = gsFileManager::getTempPath() + "/gsPeriodicBSpline_test_" + name + ".xml";
    { std::ofstream f(path.c_str()); f << text; }
    return readBack<T>(path);
}

/// Knots of the clamped unwrapped curve of d: (p+1)*a, the period knots after the seam, (p+1)*b.
std::vector<real_t> clampedKnots(PD d)
{
    std::vector<real_t> t;
    pushMult(t, d.a, d.p + 1);
    t.insert(t.end(), d.s.begin() + d.mu(), d.s.end());
    pushMult(t, d.b, d.p + 1);
    return t;
}

/// samplePoints(d) followed by 50 uniform points of [a,b].
gsMatrix<real_t> clampPoints(PD d)
{
    const gsMatrix<real_t> P = samplePoints(d), G = gsPointGrid<real_t>(d.a, d.b, 50);
    gsMatrix<real_t> U(1, P.cols() + G.cols());
    U << P, G;
    return U;
}

/// g.setPeriodic(restore) either gives a periodic geometry with the values v0 at U, or throws std::runtime_error
/// and leaves g as it was.  Returns true if periodicity was restored.
template<class G, class F>
bool restoreOrRefuse(G & g, F restore, const gsMatrix<real_t> & U, const gsMatrix<real_t> & v0, const std::string & w)
{
    const G before(g);
    try { restore(g); }
    catch (std::runtime_error &)
    {
        if (!sameState(before, g)) fail(w + ": a refused setPeriodic(true) changed the geometry");
        return false;
    }
    eq(g.basis().isPeriodic(), true, w + " restored periodic");
    checkMatClose(g.eval(U), v0, w + " restored values");
    return true;
}

} // namespace

// Every route to a periodic curve (knot-vector constructor with n+m expanded or n reduced rows, basis constructor, setPeriodic on stored n+m
// rows, a periodic knot vector with flag false) stores n rows and equals the reference sum of the n reduced rows, also in the derivatives of orders
// 1 and 2; coord, controlNet and unwrapping see the n (n+m) rows.  Rows that disagree with their twins and a multiplicity above the degree are refused;
// the from-scratch constructors give the uniform curves; a closed clamped curve of 5 rows becomes periodic with the same values.
TEST(crv_constructors_and_queries)
{
    const PeriodDesc cases[] = {caseC2u(2, 4), caseC3n()};
    for (index_t i = 0; i != 2; ++i)
    {
        const PeriodDesc & d = cases[i];
        const gsMatrix<real_t> cn = crvCoefs(d), ex = expandRows(cn, d.n(), d.m()), U = samplePoints(d);
        // The five routes: stretched knots with n+m rows and flag, with n rows and flag, basis constructor, stored curve made periodic
        // afterwards, and a periodic knot vector with the flag false.
        Crv stored(stretchedKV(d), ex);
        eq(stored.isPeriodic(), false, d.tag + " stored curve flag");
        stored.setPeriodic();
        const Crv routes[] = {Crv(stretchedKV(d), ex, true), Crv(stretchedKV(d), cn, true), Crv(convert(d), cn), stored, Crv(convertKV(d), cn, false)};
        for (index_t r = 0; r != 5; ++r)
            if (checkCrv(routes[r], d, d.tag + " route " + std::to_string(r)))
                for (index_t k = 0; k != 3; ++k) checkCrvVsRef(routes[r], d, cn, d.tag + " route " + std::to_string(r), k);
        // Queries see the n reduced rows; unwrapping gives the n+m stored ones.
        Crv c = routes[0];
        const gsGeometry<real_t>::uPtr c0 = c.coord(0);
        eq(c0->coefs().rows(), d.n(), d.tag + " coord rows");
        checkMatClose(c0->eval(U), curveRef(d, cn, U).topRows(1), d.tag + " coord values");
        gsMesh<real_t> m;
        c.controlNet(m);
        eq((index_t)m.numVertices(), d.n(), d.tag + " control net vertices");
        c.setPeriodic(false);
        eq(c.isPeriodic() || c.basis().size() != d.n() + d.m() || c.coefs().rows() != d.n() + d.m(), false, d.tag + " unwrapped");
    }
    // 1e-3 puts one ghost row off its twin, far above the 100 eps max|c| that the reduction allows.
    const PeriodDesc d = caseC2u(2, 4);
    gsMatrix<real_t> bad = expandRows(crvCoefs(d), d.n(), d.m());
    bad(d.n(), 0) += 1e-3;
    CHECK_THROW((void)Crv(stretchedKV(d), bad, true), std::runtime_error);
    // 12 = (3+1)*3 rows for 3 interior knots of multiplicity 3, which exceeds the degree p = 2.
    const gsMatrix<real_t> rnd = gsMatrix<real_t>::Random(12, 2);
    CHECK_THROW((void)Crv(real_t(0), real_t(1), 3u, 2, rnd, 3u, true), std::runtime_error);
    // From-scratch constructors give the uniform curves.
    const std::vector<PeriodDesc> c1c = uniformCases(true);
    for (size_t i = 0; i != c1c.size(); ++i)
    {
        const gsMatrix<real_t> cn = crvCoefs(c1c[i]);
        const Crv c(real_t(0), real_t(1), (unsigned)(c1c[i].n() - 1), c1c[i].p, cn, 1, true);
        if (checkCrv(c, c1c[i], c1c[i].tag)) checkCrvVsRef(c, c1c[i], cn, c1c[i].tag);
    }
    // A closed clamped curve (first and last of its n+1 rows equal) becomes periodic with the same values.
    const PeriodDesc dk = caseC1k(2, 4);
    gsMatrix<real_t> closed(dk.n() + 1, 2);
    closed << crvCoefs(dk), crvCoefs(dk).row(0);
    const Crv c0(KV(dk.a, dk.b, 3u, dk.p + 1, 1, dk.p), closed);
    Crv c = c0;
    c.setPeriodic();
    gsMatrix<real_t> got, ref;
    const gsMatrix<real_t> U = samplePoints(dk);
    c.eval_into(U, got);
    c0.eval_into(U, ref);
    if (checkCrv(c, dk, "clamped conversion")) checkMatClose(got, ref, "clamped conversion values");
}

// Exact operations keep the curve and give the expected periodic basis; approximate degree changes interpolate the old curve at the new
// anchors; seam or far knots, no room for a higher degree and a degree reduction that breaks the seam are refused.
TEST(crv_ops)
{
    const PeriodDesc u = caseC2u(2, 4), n3 = caseC3n(), i4 = caseC4i(), o4 = caseC4o(), u8 = caseC2u(2, 8), e2 = caseE2();
    // The row table: exact operations keep the values; the trailing `true` of a row marks an approximate operation that is checked at
    // the new anchors instead.
    std::vector<CRow> rows;
    const PeriodDesc refined[] = {u, n3, i4, o4, caseC2u(3, 4)};
    for (index_t i = 0; i != 5; ++i)
        rows.push_back(CRow(refined[i], "uniformRefine", [](Crv & c) { c.uniformRefine(); }, opUniformRefine(refined[i], 1, 1)));
    const real_t xs[] = {0.125, 0.25, 1.125, 3.5}, ys[] = {0.125, 0.25, 0.125, 3.5};
    const PeriodDesc ds[] = {u, n3, u, o4};
    for (index_t i = 0; i != 4; ++i)
    {
        const real_t x = xs[i];
        rows.push_back(CRow(ds[i], "insertKnot " + std::to_string(x), [=](Crv & c) { c.insertKnot(x); }, opInsert(ds[i], ys[i])));
        if (i < 2)
            rows.push_back(CRow(ds[i], "insertKnots " + std::to_string(x), [=](Crv & c) { std::vector<real_t> v(1, x); c.insertKnots(v.begin(), v.end()); },
                                opInsert(ds[i], ys[i])));
    }
    rows.push_back(CRow(u, "degreeElevate", [](Crv & c) { c.degreeElevate((short_t)1); }, opDegreeElevate(u, 1)));
    rows.push_back(CRow(n3, "degreeElevate", [](Crv & c) { c.degreeElevate((short_t)1); }, opDegreeElevate(n3, 1)));
    rows.push_back(CRow(u8, "degreeIncrease", [](Crv & c) { c.degreeIncrease((short_t)1); }, opDegreeIncrease(u8, 1), true));
    rows.push_back(CRow(u, "degreeDecrease", [](Crv & c) { c.degreeDecrease((short_t)1); }, opDegreeDecrease(u, 1), true));
    rows.push_back(CRow(e2, "degreeReduce", [](Crv & c) { c.degreeReduce((short_t)1); }, opDegreeReduce(e2, 1), true));
    for (size_t i = 0; i != rows.size(); ++i) runCrv(rows[i]);
    // Refusals: seam knots and a knot more than a period away, a degree reduction that breaks the seam, and a degree increase of a
    // curve with n = p+1 (no room).
    Crv c = makeCurve(u, crvCoefs(u)), c3 = makeCurve(caseC2u(3, 4), crvCoefs(caseC2u(3, 4)));
    const real_t seams[] = {u.a, u.b, u.a - real_t(1.5) * u.L()};
    for (index_t i = 0; i != 3; ++i)
    {
        const real_t x = seams[i];
        refuse(c, [=](Crv & y) { y.insertKnot(x); }, "insertKnot " + std::to_string(x));
        refuse(c, [=](Crv & y) { std::vector<real_t> v(1, x); y.insertKnots(v.begin(), v.end()); }, "insertKnots " + std::to_string(x));
    }
    refuse(c, [](Crv & y) { y.degreeReduce((short_t)1); }, "degreeReduce");
    refuse(c3, [](Crv & y) { y.degreeIncrease((short_t)1); }, "degreeIncrease");

    // A non-periodic curve still takes the Boehm insertion and keeps its shape.
    const KV nk = npKnots();
    Crv np(Basis(nk), gsMatrix<real_t>::Random(nk.size() - nk.degree() - 1, 2));
    const gsMatrix<real_t> P = gsVector<real_t>::LinSpaced(21, 0, 1).transpose(), before = np.eval(P);
    np.insertKnot(real_t(0.375));
    eq(np.coefs().rows(), (index_t)(nk.size() - nk.degree()), "non-periodic insertKnot coefficient rows");
    checkMatClose(np.eval(P), before, "non-periodic insertKnot values");
}

// On a non-dyadic period the value of a ghost knot reduced by one shift differs from its twin by round-off.  insertKnot of a ghost value
// raises the multiplicity of its twin and keeps the curve; b+L, a-L and values within the seam tolerance are refused.
TEST(crv_insertKnot_ghost_twin)
{
    const PeriodDesc d = caseND();
    const std::vector<real_t> t = stretchedKnots(d);
    // The two left and two right ghost knots of caseND; each is inserted as itself and must act on its twin in [a,b).
    const index_t ghosts[] = {0, 1, d.n() + d.p + 1, d.n() + d.p + 2};
    for (index_t i = 0; i != 4; ++i)
    {
        const index_t g = ghosts[i];
        const real_t x = t[g], twin = d.s[floorMod(g - d.m(), d.n())];
        runCrv(CRow(d, "insertKnot ghost t[" + std::to_string(g) + "]", [=](Crv & c) { c.insertKnot(x); }, opInsert(d, twin)));
    }
    // tol is the seam tolerance; tol/2 lies within it, so a value that close to a or b counts as the seam and is refused, like b+L and a-L.
    const real_t tol = 100 * math::limits::epsilon() * d.scale();
    const real_t bad[] = {d.b + d.L(), d.a - d.L(), d.a + tol / 2, d.b + tol / 2};
    for (index_t i = 0; i != 4; ++i)
    {
        Crv c = makeCurve(d, crvCoefs(d));
        const real_t x = bad[i];
        refuse(c, [=](Crv & y) { y.insertKnot(x); }, "ND insertKnot " + num(x));
    }
}

// reverse() keeps the parameter range and reflects the curve; the basis
// interpolates its anchors: interpolateAtAnchors reproduces the given values.
TEST(crv_reverse_and_interpolation)
{
    // reverse(): the reversed curve at u equals the original at the reflected parameter a+b-u.
    const PeriodDesc cases[] = {caseC2u(2, 4), caseC3n()};
    for (index_t i = 0; i != 2; ++i)
    {
        const PeriodDesc & d = cases[i];
        const gsMatrix<real_t> cn = crvCoefs(d), U = samplePoints(d);
        Crv c = makeCurve(d, cn);
        c.reverse();
        if (!checkCrv(c, d, d.tag + " reversed")) continue;
        const gsMatrix<real_t> pr = c.parameterRange();
        checkNear(pr(0, 0), d.a, d.scale(), d.tag + " range start");
        checkNear(pr(0, 1), d.b, d.scale(), d.tag + " range end");
        gsMatrix<real_t> Ur = U, got;
        for (index_t k = 0; k != U.cols(); ++k) Ur(0, k) = d.a + d.b - U(0, k);
        c.eval_into(U, got);
        checkMatClose(got, curveRef(d, cn, Ur), d.tag + " reflected values");
    }
    // Interpolation: the values of the reference curve at the anchors are reproduced by interpolateAtAnchors.
    const PeriodDesc d = caseC2u(2, 4);
    const Basis b = convert(d);
    const gsMatrix<real_t> A = b.anchors(), vals = curveRef(d, crvCoefs(d), A);
    const gsGeometry<real_t>::uPtr g = b.interpolateAtAnchors(vals);
    const Crv * pc = dynamic_cast<const Crv *>(g.get());
    eq(NULL != pc, true, "interpolateAtAnchors returns a B-spline curve");
    if (pc && checkCrv(*pc, d, "interpolateAtAnchors"))
    {
        gsMatrix<real_t> got;
        pc->eval_into(A, got);
        checkMatClose(got, vals, "interpolation at the anchors", TOL_APPROX);
    }
}

// Corner, split, merge and intersection routines have no meaning for a periodic
// curve, tensor geometry or tensor basis and throw without changing it.
TEST(refused_features)
{
    const PeriodDesc d = caseC2u(2, 4);
    Crv c = makeCurve(d, crvCoefs(d)), other = c, l, r;
    const gsMatrix<real_t> v = crvCoefs(d).row(0).transpose();
    // Curve: corner, segment, split, Bezier, merge and intersection routines are refused.
    gsVector<index_t, 1> curr;
    refuse(c, [&](Crv & x) { (void)x.isPatchCorner(v); }, "curve isPatchCorner");
    refuse(c, [&](Crv & x) { x.findCorner(v, curr); }, "curve findCorner");
    refuse(c, [&](Crv & x) { x.setOriginCorner(v); }, "curve setOriginCorner");
    refuse(c, [&](Crv & x) { x.setFurthestCorner(v); }, "curve setFurthestCorner");
    refuse(c, [](Crv & x) { x.segmentFromTo(0.25, 0.75); }, "curve segmentFromTo");
    refuse(c, [&](Crv & x) { x.splitAt(0.5, l, r); }, "curve splitAt");
    refuse(c, [](Crv & x) { x.toBezier(); }, "curve toBezier");
    refuse(c, [&](Crv & x) { x.merge(&other); }, "curve merge");
    refuse(c, [&](Crv & x) { x.intersect(other); }, "curve intersect");
    // Tensor geometry: the corner routines and the splitting routines (uniformSplit, splitAtMult) are refused.
    const gsMatrix<real_t> cn = tgCoefs(d, 0), vg = cn.row(0).transpose();
    TG g = makeTG(d, 0, cn);
    gsVector<index_t, 2> curr2;
    refuse(g, [&](TG & x) { (void)x.isPatchCorner(vg); }, "tensor isPatchCorner");
    refuse(g, [&](TG & x) { x.findCorner(vg, curr2); }, "tensor findCorner");
    refuse(g, [&](TG & x) { x.setOriginCorner(vg); }, "tensor setOriginCorner");
    refuse(g, [&](TG & x) { x.setFurthestCorner(vg); }, "tensor setFurthestCorner");
    refuse(g, [](TG & x) { std::vector<gsGeometry<real_t>*> s = x.uniformSplit(0); freeAll(s); }, "uniformSplit(0)");
    refuse(g, [](TG & x) { std::vector<gsGeometry<real_t>*> s = x.uniformSplit(-1); freeAll(s); }, "uniformSplit(-1)");
    refuse(g, [](TG & x) { std::vector<gsGeometry<real_t>*> s = x.splitAtMult(1, 0); freeAll(s); }, "splitAtMult");
    // The four-corner constructor with a periodic direction, and Basis::create of a periodic knot vector, are refused.
    gsMatrix<real_t> corner(4, 3);
    corner << 0, 0, 0, 1, 0, 0, 1, 1, 0, 0, 1, 0;
    KV kp = convertKV(d);
    CHECK_THROW(TG(corner, kp, npKnots()), std::runtime_error);
    CHECK_THROW(TG(corner, npKnots(), kp), std::runtime_error);
    CHECK_THROW(Basis::create(kp, 2), std::runtime_error);
}

// For both periodic directions: (p+1)^2 active functions, product reference values, allBoundary of the clamped sides only, refused
// boundaryOffset and functionAtCorner, perCoefs, swapDirections, copy and swap carrying the flag; a default basis is not periodic.
TEST(tb_queries_and_swap)
{
    const PeriodDesc d = caseC2u(2, 4);
    const TB none;
    eq(none.isPeriodic(), false, "default constructed");
    eq(none.periodicDirection(), -1, "default constructed periodic direction");
    for (index_t dir = 0; dir != 2; ++dir)
    {
        const std::string w = "D" + std::to_string(dir);
        TB tb = makeTB(d, dir);
        const TB copy(tb);
        checkTB(copy, dir, d.n(), NNP, w + " copy");
        const gsMatrix<real_t> U = tgPoints(d, dir);
        gsMatrix<index_t> act;
        tb.active_into(U, act);
        // 9 = (p+1)^2 active functions of a biquadratic tensor basis.
        eq(act.rows(), 9, w + " active functions");
        checkMatClose(denseEval(tb, U, d.n() * NNP, 0, 0), tbRef(d, dir, U, npKnots()), w + " values");
        // allBoundary holds only the two clamped sides: the first and last clamped function of every periodic slice.
        std::vector<index_t> expected, got;
        for (index_t ip = 0; ip != d.n(); ++ip)
        {
            expected.push_back(gidx(dir, ip, 0, d.n(), NNP));
            expected.push_back(gidx(dir, ip, NNP - 1, d.n(), NNP));
        }
        const gsMatrix<index_t> ab = tb.allBoundary();
        got.assign(ab.data(), ab.data() + ab.size());
        std::sort(expected.begin(), expected.end());
        std::sort(got.begin(), got.end());
        eq(got == expected, true, w + " allBoundary");
        // The periodic sides have no boundary: offsets of the periodic sides and corner functions throw.
        refuse(tb, [=](TB & x) { (void)x.boundaryOffset(boxSide(0 == dir ? boundary::west : boundary::south), 0); }, w + " boundaryOffset low");
        refuse(tb, [=](TB & x) { (void)x.boundaryOffset(boxSide(0 == dir ? boundary::east : boundary::north), 0); }, w + " boundaryOffset high");
        refuse(tb, [](TB & x) { (void)x.functionAtCorner(boxCorner::getFirst(2)); }, w + " functionAtCorner first");
        refuse(tb, [](TB & x) { (void)x.functionAtCorner(boxCorner::getLast(2)); }, w + " functionAtCorner last");
        // perCoefs: the row values are distinct (100 ip + iq + .5, 7 ip - iq), so a row mixed up with another shows; ghost slices
        // take the values of their twin slices j < m.
        const index_t n = d.n(), m = d.m();
        gsMatrix<real_t> in((n + m) * NNP, 2);
        for (index_t ip = 0; ip != n + m; ++ip)
            for (index_t iq = 0; iq != NNP; ++iq) in.row(gidx(dir, ip, iq, n + m, NNP)) << 100 * ip + iq + real_t(0.5), 7 * ip - iq;
        gsMatrix<real_t> twinned = in;
        for (index_t j = 0; j != m; ++j)
            for (index_t iq = 0; iq != NNP; ++iq) twinned.row(gidx(dir, n + j, iq, n + m, NNP)) = in.row(gidx(dir, j, iq, n + m, NNP));
        checkMatClose(tb.perCoefs(in, (short_t)dir), twinned, w + " perCoefs");
        // swapDirections moves the periodic direction to 1-dir and the values follow the swapped points.
        tb.swapDirections(0, 1);
        if (checkTB(tb, 1 - dir, d.n(), NNP, w + " swapDirections"))
            checkMatClose(denseEval(tb, tgPoints(d, 1 - dir), d.n() * NNP, 0, 0), tbRef(d, 1 - dir, tgPoints(d, 1 - dir), npKnots()),
                          w + " swapped values");
    }
    // swap exchanges the periodic basis with a clamped one, flag included.
    TB tb = makeTB(d, 0), other(npKnots(), npKnots());
    tb.swap(other);
    checkTB(other, 0, d.n(), NNP, "swap, received");
    eq(tb.isPeriodic() || tb.size() != NNP * NNP, false, "swap, handed over the clamped basis");
}

// Uniform refinement and the transfers (refine_withTransfer, refine_withCoefs, uniformRefine_withCoefs) keep the geometry; a seam knot is
// refused and nothing changes.
TEST(tb_refine)
{
    // Uniform refinement: the clamped direction gains the knots .125, .375, .75 (npRefined), the periodic one is refined as described by dp.
    const PeriodDesc d = caseC2u(2, 4), dp = opUniformRefine(d, 1, 1), dq = opInsert(opInsert(d, .125), .625);
    const KV npRefined(std::vector<real_t>{0, 0, 0, 0.125, 0.25, 0.375, 0.5, 0.75, 1, 1, 1}, 2);
    for (index_t dir = 0; dir != 2; ++dir)
    {
        const std::string w = "D" + std::to_string(dir);
        TB tb = makeTB(d, dir);
        tb.uniformRefine();
        if (checkTB(tb, dir, dp.n(), NNP + 3, w + " uniformRefine"))
        {
            const gsMatrix<real_t> U = tgPoints(dp, dir);
            checkMatClose(denseEval(tb, U, tb.size(), 0, 0), tbRef(dp, dir, U, npRefined), w + " uniformRefine values");
        }

        // 1/8 and 5/8 in the periodic direction, 3/4 in the clamped one.
        std::vector<std::vector<real_t> > kk(2), seam(2);
        kk[dir] = std::vector<real_t>{0.125, 0.625};
        kk[1 - dir] = seam[1 - dir] = std::vector<real_t>(1, 0.75);
        seam[dir] = std::vector<real_t>(1, 0);
        const gsMatrix<real_t> cn = tgCoefs(d, dir), U = tgPoints(dq, dir);
        TB tt = makeTB(d, dir), tc = makeTB(d, dir), ts = makeTB(d, dir);
        SpM T, T3 = SpM(3, 3);
        T3.setIdentity();
        gsMatrix<real_t> c = cn, cs = cn;
        tt.refine_withTransfer(T, kk);
        tc.refine_withCoefs(c, kk);
        if (checkTB(tt, dir, dq.n(), 6, w + " refine_withTransfer"))
        {
            checkKnots(knotsOf(tt.knots(dir)), stretchedKnots(dq), 1, w + " transfer knots");
            eq(T.cols(), d.n() * NNP, w + " transfer columns");
            checkMatClose(TG(tt, T * cn).eval(U), tgRef(d, dir, cn, U), w + " transfer values");
        }
        if (checkTB(tc, dir, dq.n(), 6, w + " refine_withCoefs") && c.rows() == dq.n() * 6)
            checkMatClose(TG(tc, c).eval(U), tgRef(d, dir, cn, U), w + " refine_withCoefs values");
        refuse(ts, [&](TB & x) { x.refine_withTransfer(T3, seam); }, w + " refine_withTransfer seam");
        refuse(ts, [&](TB & x) { x.refine_withCoefs(cs, seam); }, w + " refine_withCoefs seam");
        // Tolerance 0: a refused call must not write its arguments.
        checkMatClose(cs, cn, w + " coefficients kept", 0);
        checkMatClose(gsMatrix<real_t>(T3.toDense()), gsMatrix<real_t>::Identity(3, 3), w + " transfer kept", 0);

        // insertKnot in the clamped direction adds one function per periodic slice.
        TB tk = makeTB(d, dir);
        tk.insertKnot(real_t(0.75), 1 - dir);
        eq(tk.size(), d.n() * (NNP + 1), w + " insertKnot in the clamped direction");
        eq(tk.knots(dir).isPeriodic(), true, w + " insertKnot keeps the periodic direction");
    }
    // uniformRefine_withCoefs along direction 1 only: the periodic direction is refined uniformly, the clamped one keeps its knots.
    const gsMatrix<real_t> cn = tgCoefs(d, 1), U = tgPoints(dp, 1);
    TB tb = makeTB(d, 1);
    gsMatrix<real_t> c = cn;
    tb.uniformRefine_withCoefs(c, 1, 1, 1);
    if (checkTB(tb, 1, dp.n(), NNP, "uniformRefine_withCoefs along 1") && c.rows() == dp.n() * NNP)
    {
        // Exact comparison: direction 0 is never written, and both sides are built from the same literals.
        eq(tb.knots(0) == npKnots(), true, "uniformRefine_withCoefs leaves the clamped direction");
        checkMatClose(TG(tb, c).eval(U), tgRef(d, 1, cn, U), "uniformRefine_withCoefs values");
    }
}

// Refining by boxes in a periodic direction takes the midpoints of the spans inside [a,b] only: the box [-0.9, 1.9] reaches past both
// ends of the period and refines it uniformly (a ghost span gives no knot, so no multiplicity is raised and no near-twin knot appears),
// while the clamped direction gets one knot.  The geometry is unchanged.
TEST(tb_refine_boxes_periodic)
{
    const PeriodDesc cases[] = {caseC2u(2, 4), caseBox052()};
    for (index_t ic = 0; ic != 2; ++ic)
        for (index_t dir = 0; dir != 2; ++dir)
        {
            const PeriodDesc & d = cases[ic], dp = opUniformRefine(d, 1, 1);
            const std::string w = d.tag + " D" + std::to_string(dir);
            gsMatrix<real_t> boxes(2, 2);
            // In the clamped direction .6 to .9 contains only the midpoint .75 of the span [.5,1] of npKnots(); the midpoints .125 and
            // .375 of the other spans lie outside.
            boxes(dir, 0) = -0.9;   boxes(dir, 1) = 1.9;
            boxes(1 - dir, 0) = 0.6; boxes(1 - dir, 1) = 0.9;
            TB tb = makeTB(d, dir);
            const gsMatrix<real_t> cn = tgCoefs(d, dir), U = tgPoints(dp, dir);
            gsMatrix<real_t> c = cn;
            tb.refine_withCoefs(c, boxes);
            if (!checkTB(tb, dir, dp.n(), NNP + 1, w)) continue;
            checkKnots(knotsOf(tb.knots(dir)), stretchedKnots(dp), dp.scale(), w + " periodic knots");
            checkMatClose(TG(tb, c).eval(U), tgRef(d, dir, cn, U), w + " values");
        }
}

// setPeriodic on ghost slices, the basis constructor and localRep equal the product reference; refinement, knot insertion and degree
// elevation of the periodic direction keep the geometry and give the expected basis.
TEST(tg_construct_and_ops_exact)
{
    const PeriodDesc d = caseC2u(2, 4);
    for (index_t dir = 0; dir != 2; ++dir)
    {
        const std::string w = "D" + std::to_string(dir);
        const gsMatrix<real_t> cn = tgCoefs(d, dir), U = tgPoints(d, dir), ex = expandTG(cn, d, dir);
        // Two routes to the periodic patch: a stored n+m-slice patch made periodic, and the periodic basis constructor.
        TG g = (0 == dir) ? TG(stretchedKV(d), npKnots(), ex) : TG(npKnots(), stretchedKV(d), ex);
        g.setPeriodic(dir);
        const TG fromBasis = makeTG(d, dir, cn);
        const TG * gs[] = {&g, &fromBasis};
        for (index_t r = 0; r != 2; ++r)
            if (checkTG(*gs[r], dir, d.n(), NNP, w + " route " + std::to_string(r)))
                checkTGVsRef(*gs[r], d, dir, cn, U, w + " route " + std::to_string(r));
        // localRep at a single point is the local polynomial piece; evaluated at that point it equals the reference value.
        for (index_t k = 0; k != U.cols(); ++k)
        {
            const gsMatrix<real_t> uk = U.col(k);
            checkMatClose(fromBasis.localRep(uk)->eval(uk), tgRef(d, dir, cn, uk), w + " localRep at column " + std::to_string(k));
        }
        // Exact operations keep the geometry: uniform refinement adds 3 clamped functions (NNP + 3).
        runTG(d, dir, "uniformRefine", [](TG & t) { t.uniformRefine(); }, opUniformRefine(d, 1, 1), NNP + 3);
    }
    runTG(d, 0, "insertKnot", [](TG & t) { t.insertKnot(0.125, 0); }, opInsert(d, 0.125), NNP);
    runTG(d, 0, "degreeElevate", [](TG & t) { t.degreeElevate((short_t)1, (short_t)0); }, opDegreeElevate(d, 1), NNP);
}

// Approximate degree changes of the periodic or the clamped direction interpolate the old geometry on the anchor iso-lines; degreeIncrease in
// all directions (-1) raises both degrees.  Degree changes without room for a periodic space and setPeriodic on a bad direction, mismatching
// ghost slices, a second periodic direction or too few functions are refused; setPeriodic on a periodic direction is idempotent.
TEST(tg_ops_approx)
{
    const PeriodDesc u8 = caseC2u(2, 8), u = caseC2u(2, 4), e2 = caseE2(), up = opDegreeIncrease(u8, 1), dn = opDegreeDecrease(u, 1);
    // The trailing runTG arguments are the number of clamped functions afterwards, the direction whose degree changed and its new degree.
    runTG(u8, 0, "degreeIncrease along 0", [](TG & g) { g.degreeIncrease((short_t)1, (short_t)0); }, up, NNP, 0, 3);
    runTG(u8, 1, "degreeIncrease along 1", [](TG & g) { g.degreeIncrease((short_t)1, (short_t)1); }, up, NNP, 1, 3);
    runTG(u, 0, "degreeIncrease along 1", [](TG & g) { g.degreeIncrease((short_t)1, (short_t)1); }, u, 6, 1, 3);
    runTG(u, 0, "degreeDecrease along 0", [](TG & g) { g.degreeDecrease((short_t)1, (short_t)0); }, dn, NNP, 0, 1);
    runTG(u, 1, "degreeDecrease along 1", [](TG & g) { g.degreeDecrease((short_t)1, (short_t)1); }, dn, NNP, 1, 1);
    runTG(e2, 0, "degreeReduce along 0", [](TG & g) { g.degreeReduce((short_t)1, (short_t)0); }, opDegreeReduce(e2, 1), NNP, 0, 2);
    // Direction -1 raises the degree in both directions; the new geometry interpolates the old one on the tensor grid of both anchor sets.
    const gsMatrix<real_t> cn = tgCoefs(u8, 0);
    TG g = makeTG(u8, 0, cn);
    g.degreeIncrease((short_t)1, (short_t)-1);
    eq(g.basis().degree(0) == 3 && g.basis().degree(1) == 3, true, "degrees after degreeIncrease in all directions");
    if (checkTG(g, 0, up.n(), 6, "degreeIncrease in all directions"))
    {
        const gsMatrix<real_t> A0 = g.basis().component(0).anchors(), A1 = g.basis().component(1).anchors();
        gsMatrix<real_t> U(2, A0.cols() * A1.cols());
        for (index_t k = 0; k != U.cols(); ++k)
        {
            U(0, k) = A0(0, k / A1.cols());
            U(1, k) = A1(0, k % A1.cols());
        }
        checkTGVsRef(g, u8, 0, cn, U, "degreeIncrease in all directions", TOL_APPROX);
    }
    // Refusals: no room for a higher degree (d3 has n = p+1 already), a degree reduction that breaks the seam (g2), a direction out of
    // range, ghost slices off their twins, a second periodic direction and too few functions (d5, n < p+1).
    const PeriodDesc d = caseC2u(2, 4), d3 = caseC2u(3, 4), d5 = caseC5a();
    TG g3 = makeTG(d3, 0, tgCoefs(d3, 0)), g3b = makeTG(d3, 1, tgCoefs(d3, 1)), g2 = makeTG(d, 0, tgCoefs(d, 0));
    refuse(g3, [](TG & g) { g.degreeIncrease((short_t)1, (short_t)0); }, "degreeIncrease");
    refuse(g3b, [](TG & g) { g.degreeIncrease((short_t)1, (short_t)-1); }, "degreeIncrease in all directions");
    refuse(g2, [](TG & g) { g.degreeReduce((short_t)1, (short_t)0); }, "degreeReduce");
    TG ghost(stretchedKV(d), npKnots(), expandTG(tgCoefs(d, 0), d, 0)), small(stretchedKV(d5), npKnots(), expandTG(tgCoefs(d5, 0), d5, 0));
    refuse(ghost, [](TG & g) { g.setPeriodic(2); }, "setPeriodic(2)");
    refuse(ghost, [](TG & g) { g.setPeriodic(-1); }, "setPeriodic(-1)");
    for (index_t dir = 0; dir != 2; ++dir)
    {
        // 1e-3 puts one ghost slice row off its twin, far above the 100 eps max|c| that the reduction allows.
        gsMatrix<real_t> ex = expandTG(tgCoefs(d, dir), d, dir);
        ex.row(gidx(dir, d.n(), 0, d.n() + d.m(), NNP)).array() += real_t(1e-3);
        TG bad = (0 == dir) ? TG(stretchedKV(d), npKnots(), ex) : TG(npKnots(), stretchedKV(d), ex);
        refuse(bad, [=](TG & g) { g.setPeriodic(dir); }, "ghost slice differs from its twin, D" + std::to_string(dir));
    }
    refuse(g2, [](TG & g) { g.setPeriodic(1); }, "second periodic direction");
    refuse(small, [](TG & g) { g.setPeriodic(0); }, "too few functions");
    // Idempotence: setPeriodic on an already periodic direction changes nothing.
    const TG before = g2;
    g2.setPeriodic(0);
    eq(sameState(before, g2), true, "setPeriodic on a periodic direction");
}

// reverse reflects the periodic parameter range and the geometry (the clamped direction on [0,1]); swapDirections swaps the arguments; slice at a
// clamped parameter gives a periodic curve, at a periodic parameter a non-periodic curve of the clamped direction; splitAt in the periodic
// direction is refused and in the clamped one keeps both halves periodic.
TEST(tg_reverse_swap_slice_split)
{
    const PeriodDesc d = caseC2u(2, 4);
    // reverse(rdir): the point u in direction rdir maps to a+b-u (periodic) or 1-u (clamped), so the reversed geometry at U equals the
    // reference at the reflected points.
    for (index_t dir = 0; dir != 2; ++dir)
        for (index_t rdir = 0; rdir != 2; ++rdir)
        {
            const std::string w = "D" + std::to_string(dir) + " reverse " + std::to_string(rdir);
            const gsMatrix<real_t> cn = tgCoefs(d, dir), U = tgPoints(d, dir);
            TG r = makeTG(d, dir, cn);
            r.reverse((unsigned)rdir);
            gsMatrix<real_t> Ur = U;
            for (index_t k = 0; k != U.cols(); ++k) Ur(rdir, k) = (rdir == dir ? d.a + d.b : 1) - U(rdir, k);
            checkNear(r.parameterRange()(dir, 0), d.a, d.scale(), w + " range start");
            checkNear(r.parameterRange()(dir, 1), d.b, d.scale(), w + " range end");
            if (checkTG(r, dir, d.n(), NNP, w)) checkMatClose(r.eval(U), tgRef(d, dir, cn, Ur), w + " values");
        }
    // swapDirections(0,1): the geometry at swapped points equals the original at the original points; the periodic direction becomes 1.
    const gsMatrix<real_t> cn = tgCoefs(d, 0), U = tgPoints(d, 0), P = samplePoints(d);
    TG g = makeTG(d, 0, cn);
    g.swapDirections(0, 1);
    gsMatrix<real_t> Us(2, U.cols()), got, V(1, 7), X(2, P.cols()), Y(2, 7);
    Us << U.row(1), U.row(0);
    if (checkTG(g, 1, d.n(), NNP, "swapDirections")) checkMatClose(g.eval(Us), tgRef(d, 0, cn, U), "swapDirections values");
    X << P, gsMatrix<real_t>::Constant(1, P.cols(), 0.375);
    V << 0, 0.1, 0.25, 0.4, 0.5, 0.8, 1;
    Y << gsMatrix<real_t>::Constant(1, 7, 0.375), V;
    // slice: fixing the clamped parameter (direction 1) leaves a periodic curve along direction 0, fixing the periodic parameter
    // (direction 0) a non-periodic curve along direction 1; both equal the tensor reference on the fixed line (X, Y).
    const TG g0 = makeTG(d, 0, cn);
    Crv crv;
    g0.slice(1, real_t(0.375), crv);
    crv.eval_into(P, got);
    if (checkCrv(crv, d, "slice at a clamped parameter")) checkMatClose(got, tgRef(d, 0, cn, X), "slice at a clamped parameter values");
    g0.slice(0, real_t(0.375), crv);
    crv.eval_into(V, got);
    eq(crv.isPeriodic() || crv.coefs().rows() != NNP, false, "slice at a periodic parameter");
    checkMatClose(got, tgRef(d, 0, cn, Y), "slice at a periodic parameter values");
    // splitAt: refused in the periodic direction; in the clamped direction at .5 both halves stay periodic in direction 0 and agree
    // with the reference on their halves of the clamped parameter (points at .25 and .75).
    TG gm = g0, l, r;
    refuse(gm, [&](TG & x) { x.splitAt(0, real_t(0.5), l, r); }, "splitAt periodic direction");
    gm.splitAt(1, real_t(0.5), l, r);
    eq(l.basis().isPeriodic() && r.basis().isPeriodic() && 0 == l.basis().periodicDirection() && 0 == r.basis().periodicDirection(), true,
       "halves are periodic in direction 0");
    X.row(1).setConstant(0.25);
    checkMatClose(l.eval(X), tgRef(d, 0, cn, X), "left half values");
    X.row(1).setConstant(0.75);
    checkMatClose(r.eval(X), tgRef(d, 0, cn, X), "right half values");
}

// Slices of a 3D geometry periodic in direction 1: the periodic direction is kept (and renumbered) unless it is the fixed one, and the slice
// equals the geometry itself on the fixed parameter (the seam values 0 and 1 are the same plane).  This is the only check of the renumbering
// of periodicDirection.
TEST(tg_slice_3d)
{
    const PeriodDesc d = caseC2u(2, 4);
    gsTensorBSplineBasis<3, real_t> tb(npKnots(), stretchedKV(d), npKnots());
    tb.setPeriodic(1);
    // Coefficients of sin, cos of different frequencies and a ramp: no symmetry that would hide a wrong index.
    gsMatrix<real_t> cn(d.n() * NNP * NNP, 3);
    for (index_t i = 0; i != cn.rows(); ++i) cn.row(i) << math::sin(real_t(0.7) * i), math::cos(real_t(0.3) * i * i), real_t(0.01) * i;
    const gsTensorBSpline<3, real_t> g(tb, cn);
    eq(g.basis().periodicDirection(), 1, "periodic direction of the 3D basis");
    // Columns: fixed direction, its parameter, the parameter on the full geometry that the slice must match (the seam value 1 is the plane
    // 0), the periodic direction of the slice (-1: not periodic) and its coefficient rows (4 periodic functions times NNP, or NNP^2).
    struct Slice { index_t fixed; real_t par, uRef; int perDir; index_t rows; };
    const Slice slices[] = {{0, 0.375, 0.375, 0, 4 * NNP}, {2, 0.375, 0.375, 1, 4 * NNP}, {1, 0.375, 0.375, -1, NNP * NNP},
                            {1, 0, 0, -1, NNP * NNP}, {1, 1, 0, -1, NNP * NNP}};
    for (index_t i = 0; i != 5; ++i)
    {
        const std::string w = "slice " + std::to_string(i);
        TG sl;
        g.slice(slices[i].fixed, slices[i].par, sl);
        eq(sl.basis().isPeriodic() ? sl.basis().periodicDirection() : -1, slices[i].perDir, w + " periodic direction");
        eq(sl.coefs().rows(), slices[i].rows, w + " rows");
        // Scattered points of the slice's two free directions (coprime strides over 20 values), lifted to the 3D parameter.
        gsMatrix<real_t> V(2, 20), U3(3, 20);
        for (index_t k = 0; k != 20; ++k)
        {
            V(0, k) = real_t((7 * k) % 20) / 19;
            V(1, k) = real_t((11 * k + 3) % 20) / 19;
            for (index_t j = 0, q = 0; j != 3; ++j) U3(j, k) = (j == slices[i].fixed) ? slices[i].uRef : V(q++, k);
        }
        checkMatClose(sl.eval(V), g.eval(U3), w + " values");
    }
}

// Basis, curve and tensor geometry (periodic in either direction) survive an XML round trip: flag, sizes, stretched knots and values.  Files
// without a periodic attribute (older files) are read as non-periodic, the n+m+p+1 stretched knots and the n+m coefficient rows kept as stored.
TEST(xml_round_trips)
{
    const PeriodDesc d = caseC2u(2, 4), cases[] = {d, caseC3n()};
    // Bases: flag, size, stretched knots and values against folded R1 after the round trip.
    for (index_t i = 0; i != 2; ++i)
    {
        const memory::unique_ptr<Basis> r = roundTrip(convert(cases[i]), "basis" + std::to_string(i));
        eq(r && r->isPeriodic() && r->size() == cases[i].n(), true, cases[i].tag + " basis read as periodic");
        if (r)
        {
            checkKnots(knotsOf(r->knots()), stretchedKnots(cases[i]), cases[i].scale(), cases[i].tag + " basis knots");
            checkBasisVsR1(*r, cases[i], cases[i].tag);
        }
    }
    // Curve: the same, with the values against the reference sum of the reduced rows.
    const gsMatrix<real_t> cn = crvCoefs(d);
    const memory::unique_ptr<Crv> rc = roundTrip(makeCurve(d, cn), "curve");
    eq(rc && checkCrv(*rc, d, "curve"), true, "curve read as periodic");
    if (rc)
    {
        checkKnots(knotsOf(rc->knots()), stretchedKnots(d), d.scale(), "curve knots");
        checkCrvVsRef(*rc, d, cn, "curve");
    }
    // Tensor geometry periodic in either direction; the clamped direction keeps the knots of npKnots().
    for (index_t dir = 0; dir != 2; ++dir)
    {
        const gsMatrix<real_t> tn = tgCoefs(d, dir);
        const memory::unique_ptr<TG> rg = roundTrip(makeTG(d, dir, tn), "tensor" + std::to_string(dir));
        eq(rg && checkTG(*rg, dir, d.n(), NNP, "tensor"), true, "tensor read as periodic");
        if (rg)
        {
            checkKnots(knotsOf(rg->basis().knots(dir)), stretchedKnots(d), d.scale(), "tensor knots");
            checkKnots(knotsOf(rg->basis().knots(1 - dir)), knotsOf(npKnots()), 1, "tensor clamped knots");
            checkTGVsRef(*rg, d, dir, tn, tgPoints(d, dir), "tensor D" + std::to_string(dir));
        }
    }
    // Files without the periodic attribute: hand-written XML holding the n+m+p+1 stretched knots and the n+m coefficient rows of d.
    const std::string knots = "<Basis type=\"BSplineBasis\"><KnotVector degree=\"2\">-0.5 -0.25 0 0.25 0.5 0.75 1 1.25 1.5</KnotVector></Basis>\n";
    std::ostringstream curve;
    const gsMatrix<real_t> ex = expandRows(cn, d.n(), d.m());
    curve << std::setprecision(17) << "<xml><Geometry type=\"BSpline\">" << knots << "<coefs geoDim=\"2\">\n";
    for (index_t i = 0; i != ex.rows(); ++i) curve << ex(i, 0) << " " << ex(i, 1) << "\n";
    curve << "</coefs></Geometry></xml>\n";
    const memory::unique_ptr<Basis> b = readText<Basis>("<xml>" + knots + "</xml>\n", "noAttrBasis");
    const memory::unique_ptr<Crv> c = readText<Crv>(curve.str(), "noAttrCurve");
    eq(b && c && !b->isPeriodic() && !c->isPeriodic() && b->size() == d.n() + d.m() && c->coefs().rows() == d.n() + d.m(), true, "legacy files keep n+m, not periodic");
    if (b && c)
    {
        checkKnots(knotsOf(b->knots()), stretchedKnots(d), d.scale(), "legacy basis knots");
        checkCrvVsRef(*c, d, cn, "legacy curve");
    }
}

// degreeElevate(2) of a uniform p=6, N=32 curve reproduces the curve to 1000 eps relative to the largest value, on 2001 samples: the
// bound of testDegreeElevateAccuracy in gsRefinement_test.cpp.
TEST(crv_degreeElevate_accuracy)
{
    const PeriodDesc d = caseC2u(6, 32), dp = opDegreeElevate(d, 2);
    gsMatrix<real_t> cn(32, 2);
    for (index_t j = 0; j != 32; ++j)
        cn.row(j) << math::cos(2 * PI * real_t(j) / 32) + real_t(0.25) * math::sin(real_t(7 * j + 1)),
                     math::sin(2 * PI * real_t(j) / 32) + real_t(0.25) * math::cos(real_t(3 * j));
    Crv c = makeCurve(d, cn);
    c.degreeElevate((short_t)2);
    if (!checkCrv(c, dp, "elevated")) return;
    checkKnots(knotsOf(c.knots()), stretchedKnots(dp), 1, "elevated knots");
    gsMatrix<real_t> U(1, 2001), got;
    for (index_t k = 0; k != 2001; ++k) U(0, k) = d.a + real_t(k) * d.L() / real_t(2000);
    c.eval_into(U, got);
    checkMatClose(got, curveRef(d, cn, U), "elevated curve", 1000 * math::limits::epsilon());
}

// A tensor patch given with n+m slices (ghost slice n+j equal to slice j) in the periodic direction, by basis or by knot vectors, equals the
// one given with n slices in coefficients and values.  A ghost slice that differs from its twin and a row count that is neither n nor n+m
// slices throw.
TEST(tg_stretched_coefs_constructor)
{
    const PeriodDesc d = caseC2u(2, 4);
    const index_t n = d.n(), m = d.m();
    for (index_t dir = 0; dir != 2; ++dir)
    {
        const std::string w = "D" + std::to_string(dir);
        const gsMatrix<real_t> cn = tgCoefs(d, dir), ex = expandTG(cn, d, dir), U = tgPoints(d, dir);
        const TB tb = makeTB(d, dir);
        const TG reduced(tb, cn), stretched(tb, ex);
        const TG byKnots = (0 == dir) ? TG(convertKV(d), npKnots(), ex) : TG(npKnots(), convertKV(d), ex);
        // Equal geometry: both stretched routes (basis and knot-vector constructor) must equal the reduced one.  The coefficients are
        // compared with tolerance 0 because the reduction copies rows.
        const TG * gs[] = {&stretched, &byKnots};
        for (index_t r = 0; r != 2; ++r)
        {
            const std::string wr = w + (r ? " knot-vector constructor" : " basis constructor");
            checkMatClose(gs[r]->coefs(), reduced.coefs(), wr + " coefficients", 0);
            checkMatClose(gs[r]->eval(U), reduced.eval(U), wr + " values");
        }
        // 1e-3 puts one ghost slice row off its twin, far above the 100 eps max|c| that the reduction allows.
        gsMatrix<real_t> bad = ex;
        bad.row(gidx(dir, n, 0, n + m, NNP)).array() += real_t(1e-3);
        CHECK_THROW(TG(tb, bad), std::runtime_error);
        CHECK_THROW(TG(tb, cn.topRows(cn.rows() - 1)), std::runtime_error);
        CHECK_THROW(TG(tb, ex.topRows(ex.rows() - 1)), std::runtime_error);
        // The knot-vector constructor allocates the basis before it checks the coefficients, so the throw path must release it.
        if (0 == dir)
        {
            CHECK_THROW((void)TG(convertKV(d), npKnots(), bad), std::runtime_error);
            CHECK_THROW((void)TG(convertKV(d), npKnots(), gsMatrix<real_t>(ex.topRows(ex.rows() - 1))), std::runtime_error);
        }
        else
        {
            CHECK_THROW((void)TG(npKnots(), convertKV(d), bad), std::runtime_error);
            CHECK_THROW((void)TG(npKnots(), convertKV(d), gsMatrix<real_t>(ex.topRows(ex.rows() - 1))), std::runtime_error);
        }
    }
}

// Two periodic directions are refused on every route, each time by the two-direction guard only: construction from two periodic knot
// vectors (with a row count valid for two periodic directions), geometry setPeriodic on a consistent geometry periodic in direction 0
// (which stays unchanged), and a component made periodic afterwards, after which a degree increase and the construction of a geometry
// with as many rows as the basis has functions throw.
TEST(tg_two_periodic_directions_refused)
{
    const PeriodDesc d = caseC2u(2, 4);
    // Construction from two periodic knot vectors.
    CHECK_THROW((void)TG(convertKV(d), convertKV(d), gsMatrix<real_t>::Zero(d.n() * d.n(), 2)), std::runtime_error);

    // A consistent geometry periodic in direction 0 refuses to become periodic in direction 1 as well.
    TB tb(stretchedKV(d), stretchedKV(d));
    tb.setPeriodic(0);
    TG g(tb, gsMatrix<real_t>::Zero(d.n() * (d.n() + d.m()), 2));
    refuse(g, [](TG & x) { x.setPeriodic(1); }, "setPeriodic(1) on a geometry periodic in 0");

    // A component made periodic behind the back of the basis; the coefficients are trimmed so that only the guard can refuse.
    g.basis().component(1).setPeriodic();
    g.coefs().conservativeResize(g.basis().size(), gsEigen::NoChange);
    CHECK_THROW(g.degreeIncrease((short_t)1, (short_t)0), std::runtime_error);
    CHECK_THROW((void)TG(g.basis(), gsMatrix<real_t>::Zero(d.n() * d.n(), 2)), std::runtime_error);
}

// The one-dimensional geometry reduces its coefficients through the basis: n rows are kept, n+m rows lose the ghost rows when these equal
// their twins, a ghost row that differs and any other row count throw; a non-periodic basis keeps all rows.
TEST(tg1_reduceCoefs_periodicDirection)
{
    typedef gsTensorBSpline<1, real_t> TG1;
    const PeriodDesc d = caseC2u(2, 4);
    const Basis b = convert(d);
    const gsMatrix<real_t> cn = crvCoefs(d), ex = expandRows(cn, d.n(), d.m());

    // n rows: kept as they are.  Tolerance 0 here and below: rows are copied, so both geometries hold the same coefficients.
    const TG1 g(b, cn);
    checkMatClose(g.coefs(), cn, "n rows kept", 0);
    eq(g.basis().periodicDirection(), 0, "geometry basis periodic direction");
    eq(b.periodicDirection(), 0, "basis periodic direction");

    // n+m rows: only the ghost rows are dropped, so the geometry is the n-row one.
    const TG1 gx(b, ex);
    checkMatClose(gx.coefs(), cn, "n+m rows reduced", 0);
    checkMatClose(gx.eval(samplePoints(d)), g.eval(samplePoints(d)), "values of the n+m row geometry", 0);

    // A ghost row off its twin and a wrong row count are refused.
    gsMatrix<real_t> bad = ex;
    bad(d.n(), 0) += real_t(1e-3);
    CHECK_THROW((void)TG1(b, bad), std::runtime_error);
    CHECK_THROW((void)TG1(b, gsMatrix<real_t>::Zero(d.n() + d.m() + 1, 2)), std::runtime_error);

    // A non-periodic basis reports no periodic direction and keeps all rows.
    const Basis np(stretchedKV(d));
    eq(np.periodicDirection(), -1, "non-periodic direction");
    const TG1 gnp(np, gsMatrix<real_t>::Zero(np.size(), 2));
    eq(gnp.coefs().rows(), np.size(), "non-periodic rows kept");
}

// refineCoeff(i) refines the elements of the support of function i and nothing else, keeping the n reduced rows and the geometry, for a
// degree-3 curve with six elements and for a tensor patch periodic in direction 0.  The functions 0, 1, 2 cross the seam: they consist of
// pieces at both ends of [a,b] and report the hull [a,b] as support, so all six elements are refined; a one-sided support would leave
// elements out and the knots would differ.  The functions 3, 4, 5 do not cross the seam and refine only the elements i-3 .. i of their own
// knot span [t_i, t_{i+4}].  The expected knots are those of the description with the element midpoints (2e+1)/12 inserted.
TEST(refineCoeff_seam_crossing)
{
    const PeriodDesc d = caseC2u(3, 6);
    for (index_t i = 0; i != 6; ++i)
    {
        // Element range of function i: all six if it crosses the seam (i < m), else i-m .. i-m+p.
        const index_t first = (i < d.m()) ? 0 : i - d.m(), last = (i < d.m()) ? 5 : i - d.m() + d.p;
        PeriodDesc dp = d;
        for (index_t e = first; e <= last; ++e) dp = opInsert(dp, real_t(2 * e + 1) / 12);
        const std::string w = "function " + std::to_string(i);
        Crv c = makeCurve(d, crvCoefs(d));
        checkRefineCoeff(c, 0, i, dp, samplePoints(dp), w + " curve");
        // Coefficient i < n of the tensor patch is function i of direction 0 times function 0 of npKnots(), whose support [0, .25] gains
        // exactly the knot .125 in the clamped direction.
        TG g = makeTG(d, 0, tgCoefs(d, 0));
        checkRefineCoeff(g, 0, i, dp, tgPoints(dp, 0), w + " tensor");
        const KV npRefined(std::vector<real_t>{0, 0, 0, 0.125, 0.25, 0.5, 1, 1, 1}, 2);
        checkKnots(knotsOf(g.basis().knots(1)), knotsOf(npRefined), 1, w + " tensor clamped knots");
    }
}

// setPeriodic(false) on a periodic curve gives the clamped open curve: n+m rows on (p+1)*a, period knots after the seam, (p+1)*b, the same values
// at the sample points and a 50-point grid, first and last control point equal to the old C(a); a second call changes nothing.  The clamped curve
// then refines uniformly and by an inserted knot next to b with unchanged values, and setPeriodic(true) gives back the periodic curve with the same values.
TEST(crv_unperiodic_clamps)
{
    const PeriodDesc cases[] = {caseC2u(2, 4), caseC3n(), caseC4i(), caseE2(), caseC1k(2, 4)};
    for (index_t i = 0; i != 5; ++i)
    {
        const PeriodDesc & d = cases[i];
        const gsMatrix<real_t> U = clampPoints(d);
        Crv c = makeCurve(d, crvCoefs(d));
        const gsMatrix<real_t> v0 = c.eval(U), endA = c.eval(pointMat(d.a)).transpose();

        // Unwrap and clamp: flag, knots, row count, domain, values and end control points.
        c.setPeriodic(false);
        eq(c.isPeriodic(), false, d.tag + " unwrapped flag");
        eq(c.basis().knots().isOpen(), true, d.tag + " clamped");
        eq(c.coefs().rows(), d.n() + d.m(), d.tag + " rows");
        checkKnots(knotsOf(c.knots()), clampedKnots(d), d.scale(), d.tag + " clamped knots");
        checkNear(c.domainStart(), d.a, d.scale(), d.tag + " domain start");
        checkNear(c.domainEnd(), d.b, d.scale(), d.tag + " domain end");
        checkMatClose(c.eval(U), v0, d.tag + " unwrapped values");
        checkMatClose(c.coefs().topRows(1), endA, d.tag + " first control point");
        checkMatClose(c.coefs().bottomRows(1), endA, d.tag + " last control point");
        const Crv once(c);
        c.setPeriodic(false);
        eq(sameState(once, c), true, d.tag + " second unwrap is a no-op");

        // The clamped curve refines and the periodic curve is recovered.
        Crv r(c);
        r.uniformRefine();
        checkMatClose(r.eval(U), v0, d.tag + " refined values");
        eq(restoreOrRefuse(r, [](Crv & g) { g.setPeriodic(true); }, U, v0, d.tag + " refined"), true, d.tag + " refined restored");
        Crv k(c);
        k.insertKnot(d.b - d.L() / 64);
        checkMatClose(k.eval(U), v0, d.tag + " inserted values");
        eq(restoreOrRefuse(k, [](Crv & g) { g.setPeriodic(true); }, U, v0, d.tag + " inserted"), true, d.tag + " inserted restored");
        eq(restoreOrRefuse(c, [](Crv & g) { g.setPeriodic(true); }, U, v0, d.tag + " plain"), true, d.tag + " plain restored");
    }
}

// The same for a tensor patch periodic in direction 0 or 1: setPeriodic(dir, false) clamps that direction (n+m slices), leaves the other
// direction's knots alone and keeps the values; the clamped patch refines uniformly and setPeriodic(dir) gives back the periodic patch.
// On a non-periodic direction the call changes nothing and a direction out of range throws.
TEST(tg_unperiodic_clamps)
{
    const PeriodDesc cases[] = {caseC2u(2, 4), caseE2()};
    for (index_t i = 0; i != 2; ++i)
    for (index_t id = 0; id != 2; ++id)
    {
        const int dir = static_cast<int>(id);
        const PeriodDesc & d = cases[i];
        const std::string w = d.tag + " D" + std::to_string(dir);
        const gsMatrix<real_t> U = tgPoints(d, dir);
        TG g = makeTG(d, dir, tgCoefs(d, dir));
        const gsMatrix<real_t> v0 = g.eval(U);

        // Unwrap and clamp the periodic direction only.
        g.setPeriodic(dir, false);
        eq(g.basis().periodicDirection(), -1, w + " unwrapped direction");
        eq(g.knots(dir).isOpen(), true, w + " clamped");
        checkKnots(knotsOf(g.knots(dir)), clampedKnots(d), d.scale(), w + " clamped knots");
        checkKnots(knotsOf(g.knots(1 - dir)), knotsOf(npKnots()), 1, w + " other direction knots");
        eq(g.coefs().rows(), (d.n() + d.m()) * NNP, w + " coefficient rows");
        checkMatClose(g.eval(U), v0, w + " unwrapped values");

        // No-ops and refusals.
        const TG once(g);
        g.setPeriodic(dir, false);
        g.setPeriodic(1 - dir, false);
        eq(sameState(once, g), true, w + " unwrap of a non-periodic direction is a no-op");
        CHECK_THROW(g.setPeriodic(2, false), std::runtime_error);
        CHECK_THROW(g.setPeriodic(-1, false), std::runtime_error);

        // Refinement and conversion back.
        TG r(g);
        r.uniformRefine();
        checkMatClose(r.eval(U), v0, w + " refined values");
        eq(restoreOrRefuse(r, [=](TG & t) { t.setPeriodic(dir); }, U, v0, w + " refined"), true, w + " refined restored");
        eq(restoreOrRefuse(g, [=](TG & t) { t.setPeriodic(dir); }, U, v0, w + " plain"), true, w + " plain restored");
    }
}

namespace {

/// Selected when G::setPeriodic accepts the single argument of type Arg.
template<class G, class Arg>
auto takesPeriodicArg(int) -> decltype(std::declval<G &>().setPeriodic(std::declval<Arg>()), std::true_type());
template<class G, class Arg>
std::false_type takesPeriodicArg(...);

} // namespace

// setPeriodic of a tensor patch or tensor basis takes a direction of any integer type, and a single bool does not compile: false would
// mean direction 0. A curve has no direction argument, so there bool is the flag.
TEST(tg_setPeriodic_refuses_bool)
{
    // Refused: a bool on patches and bases.
    CHECK(!decltype(takesPeriodicArg<TG, bool>(0))::value);
    CHECK((!decltype(takesPeriodicArg<gsTensorBSpline<3, real_t>, bool>(0))::value));
    CHECK(!decltype(takesPeriodicArg<TB, bool>(0))::value);

    // Accepted: integer directions.
    CHECK(decltype(takesPeriodicArg<TB, int>(0))::value);
    CHECK(decltype(takesPeriodicArg<TB, size_t>(0))::value);
    CHECK(decltype(takesPeriodicArg<TG, int>(0))::value);
    CHECK(decltype(takesPeriodicArg<TG, short_t>(0))::value);
    CHECK(decltype(takesPeriodicArg<TG, index_t>(0))::value);
    CHECK(decltype(takesPeriodicArg<TG, size_t>(0))::value);
    CHECK(decltype(takesPeriodicArg<TG, long long>(0))::value);

    // Accepted: the flag of a curve.
    CHECK(decltype(takesPeriodicArg<Crv, bool>(0))::value);
}

// Refinement of a tensor basis with explicit knots is all or nothing: a knot outside the domain of a non-periodic direction is refused
// and leaves every direction, the coefficients and the transfer unchanged, also when the other direction has a valid knot, whichever of
// the two is periodic or neither is.
TEST(tb_refused_knots_change_nothing)
{
    const PeriodDesc d = caseC2u(2, 4);
    const real_t outside[] = {-0.5, 1.5}; // npKnots() has the domain [0,1]
    for (index_t pd = -1; pd != 2; ++pd)
    for (index_t k = 0; k != 2; ++k)
    {
        const std::string w = "periodic direction " + std::to_string(pd) + " knot " + std::to_string(outside[k]);
        // Basis periodic in direction pd (-1: in none), distinct coefficient rows and a transfer that is not the size of the result.
        TB tb = -1 == pd ? TB(npKnots(), npKnots()) : makeTB(d, pd);
        gsMatrix<real_t> c(tb.size(), 2);
        for (index_t r = 0; r != c.rows(); ++r) c.row(r) << real_t(r), real_t(r % 3);
        const gsMatrix<real_t> c0 = c;
        gsSparseMatrix<real_t, RowMajor> T(3, 3);
        T.setIdentity();

        // A valid knot in one direction, a refused one in a non-periodic direction np.
        const index_t np = 0 == pd ? 1 : 0;
        std::vector<std::vector<real_t> > kn(2, std::vector<real_t>(1, d.a + d.L() / 64));
        kn[np][0] = outside[k];
        refuse(tb, [&](TB & y) { y.refine_withTransfer(T, kn); }, w + " refine_withTransfer");
        refuse(tb, [&](TB & y) { y.refine_withCoefs(c, kn); }, w + " refine_withCoefs");

        // Tolerance 0: a refused call must not write its output.
        checkMatClose(c, c0, w + " coefficients kept", 0);
        eq(T.rows(), (index_t)3, w + " transfer kept");
        if (-1 != pd) continue;

        // Without a periodic direction, the refused knot may also come after a valid one.
        kn[0][0] = 0.1;
        kn[1][0] = outside[k];
        refuse(tb, [&](TB & y) { y.refine_withTransfer(T, kn); }, w + " refine_withTransfer, second direction");
        refuse(tb, [&](TB & y) { y.refine_withCoefs(c, kn); }, w + " refine_withCoefs, second direction");
        checkMatClose(c, c0, w + " coefficients kept, second direction", 0);
    }
}

// A knot 1e-15 from the seam, p = 2 on [0,1]: the midpoint of its span lies within the seam tolerance, so refinement with coefficients
// is refused. The patch must be unchanged whichever direction is the periodic one, so that basis and coefficients still match.
TEST(tg_refused_refinement_changes_nothing)
{
    const std::vector<std::vector<real_t> > near = {{0, 0, 0, 1e-15, 0.5, 1, 1, 1}, {0, 0, 0, 0.5, 1 - 1e-15, 1, 1, 1}};
    for (size_t i = 0; i != near.size(); ++i)
    for (index_t dir = 0; dir != 2; ++dir)
    {
        KV kv(near[i], 2);
        kv.setPeriodic(true);
        // Patch with the near-seam direction first or second; any distinct coefficient rows will do.
        const TB tb = 0 == dir ? TB(kv, npKnots()) : TB(npKnots(), kv);
        gsMatrix<real_t> c(tb.size(), 2);
        for (index_t r = 0; r != c.rows(); ++r) c.row(r) << real_t(r), real_t(r % 3);
        TG g(tb, c);

        // The refusal keeps knots and coefficients.
        const std::string w = "case " + std::to_string(i) + " D" + std::to_string(dir);
        refuse(g, [](TG & x) { x.uniformRefine(); }, w + " uniformRefine");
        eq(g.coefs().rows(), g.basis().size(), w + " rows match the basis");
    }
}

}
