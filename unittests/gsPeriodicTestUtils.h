/** @file gsPeriodicTestUtils.h

    @brief Reference helpers for the periodic B-spline unit tests.

    Expected values are built from a period description (degree, domain, breakpoints with multiplicity), never from the object under
    test.  A comparison helper reports one failure per call, naming the label, the offending entry and both values.

    Author(s): Hugo Verhelst

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
**/

#pragma once

#include "gismo_unittest.h"

#include <algorithm>
#include <functional>
#include <sstream>
#include <string>
#include <vector>

namespace gismo {
namespace periodic_test {

typedef gsKnotVector<real_t>             KV;
typedef gsBSplineBasis<real_t>           Basis;
typedef gsBSpline<real_t>                Crv;
typedef gsTensorBSplineBasis<2, real_t>  TB;
typedef gsTensorBSpline<2, real_t>       TG;
typedef gsSparseMatrix<real_t, RowMajor> SpM;

// Tolerances in units of the machine epsilon of real_t (the double values in brackets).
/// Values: sums of at most p+1 basis values of magnitude one (1e-12).
const real_t TOL_VAL  = 4500 * math::limits::epsilon();
/// Derivatives up to order p, relative to the largest entry (1e-11).
const real_t TOL_DER  = 45000 * math::limits::epsilon();
/// Knots, relative to the period scale (1e-14); the library accepts seam deviations up to 100 eps of it.
const real_t TOL_KNOT = 45 * math::limits::epsilon();
/// Approximate operations (degree reduction and the like) interpolate to this relative accuracy (1e-10).
const real_t TOL_APPROX = 450000 * math::limits::epsilon();

// ---------------------------------------------------------------------
// Reporting and comparison
// ---------------------------------------------------------------------

inline void fail(const std::string & msg)
{
    UnitTest::CurrentTest::Results()->OnTestFailure(*UnitTest::CurrentTest::Details(), msg.c_str());
}

/// Reports a failure naming what, got and expected unless got == exp.
template<class T, class U>
void eq(const T & got, const U & exp, const std::string & what)
{
    if (!(got == exp))
    {
        std::ostringstream os;
        os.precision(12);
        os << what << ": got " << got << ", expected " << exp;
        fail(os.str());
    }
}

inline std::string num(real_t v)
{
    std::ostringstream os;
    os.precision(12);
    os << v;
    return os.str();
}

/// Entrywise |got-expected| <= tolFactor*max(1,max|expected|); one failure per call.
inline void checkMatClose(const gsMatrix<real_t> & got, const gsMatrix<real_t> & exp,
                          const std::string & label, real_t tolFactor = TOL_VAL)
{
    if (got.rows() != exp.rows() || got.cols() != exp.cols() || 0 == exp.size())
        return fail(label + ": shape " + std::to_string(got.rows()) + "x" + std::to_string(got.cols()) +
                    " vs " + std::to_string(exp.rows()) + "x" + std::to_string(exp.cols()));
    const real_t tol = tolFactor * (std::max)(real_t(1), exp.cwiseAbs().maxCoeff());
    for (index_t c = 0; c != exp.cols(); ++c)
        for (index_t r = 0; r != exp.rows(); ++r)
            if (!(math::abs(got(r, c) - exp(r, c)) <= tol))
                return fail(label + ": entry (" + std::to_string(r) + "," + std::to_string(c) + ") got " +
                            num(got(r, c)) + ", expected " + num(exp(r, c)) + ", tolerance " + num(tol));
}

/// Sizes equal and entries within TOL_KNOT*scale.
inline void checkKnots(const std::vector<real_t> & got, const std::vector<real_t> & exp, real_t scale,
                       const std::string & label)
{
    eq(got.size(), exp.size(), label + " number of knots");
    for (size_t i = 0; i != (std::min)(got.size(), exp.size()); ++i)
        if (!(math::abs(got[i] - exp[i]) <= TOL_KNOT * scale)) return eq(got[i], exp[i], label + " knot " + std::to_string(i));
}

inline void checkNear(real_t got, real_t exp, real_t scale, const std::string & label)
{
    if (!(math::abs(got - exp) <= TOL_KNOT * scale)) eq(got, exp, label);
}

inline gsMatrix<real_t> pointMat(real_t x) { return gsMatrix<real_t>::Constant(1, 1, x); }
inline std::vector<real_t> knotsOf(const KV & kv) { return std::vector<real_t>(kv.begin(), kv.end()); }

// ---------------------------------------------------------------------
// Period description and the stretched-knot generator
// ---------------------------------------------------------------------

struct PeriodDesc
{
    std::string         tag;
    short_t             p;
    real_t              a, b;
    std::vector<real_t> s; ///< breakpoints of [a,b) with multiplicity, s[0]==a
    index_t n()  const { return (index_t)s.size(); }
    index_t mu() const { return (index_t)std::count(s.begin(), s.end(), a); }
    index_t m()  const { return p + 1 - mu(); }
    real_t  L()  const { return b - a; }
    real_t  scale() const { return (std::max)((std::max)(math::abs(a), math::abs(b)), L()); }
};

/// A periodic basis exists iff 1 <= mu <= p and n >= p+1.
inline bool constructible(const PeriodDesc & d) { return d.mu() >= 1 && d.mu() <= d.p && d.n() >= d.p + 1; }
inline index_t floorMod(index_t q, index_t n) { return ((q % n) + n) % n; }

/// Stretched knots t_k = s[(k-m) mod n] + L*floor((k-m)/n), k=0..n+m+p; the copies of b are stored as b.
inline std::vector<real_t> stretchedKnots(const PeriodDesc & d)
{
    const index_t n = d.n(), m = d.m(), p = d.p;
    std::vector<real_t> t(n + m + p + 1);
    for (index_t k = 0; k <= n + m + p; ++k)
    {
        const index_t q = k - m, r = floorMod(q, n), f = (q - r) / n;
        t[k] = (f == 1 && d.s[r] == d.a) ? d.b : d.s[r] + d.L() * f;
    }
    return t;
}

inline KV stretchedKV(const PeriodDesc & d) { return KV(stretchedKnots(d), d.p); }

/// Periodic knot vector of d.
inline KV convertKV(const PeriodDesc & d) { KV kv = stretchedKV(d); kv.setPeriodic(true); return kv; }

/// Periodic basis of d on its stretched knots.
inline Basis convert(const PeriodDesc & d) { Basis b(stretchedKV(d)); b.setPeriodic(); return b; }

inline std::vector<real_t> uniqueSorted(std::vector<real_t> v)
{
    std::sort(v.begin(), v.end());
    std::vector<real_t> r;
    for (size_t i = 0; i != v.size(); ++i)
        if (r.empty() || v[i] > r.back()) r.push_back(v[i]);
    return r;
}

/// Unique breakpoints of [a,b], b included.
inline std::vector<real_t> breakpoints(const PeriodDesc & d)
{
    std::vector<real_t> br(d.s.begin(), d.s.end());
    br.push_back(d.b);
    return uniqueSorted(br);
}

/// Periodic basis from the clamped knot vector of d (one span per unique breakpoint).
inline Basis clampedConv(const PeriodDesc & d)
{
    Basis b(KV(d.a, d.b, (unsigned)(breakpoints(d).size() - 2), d.p + 1, 1, d.p));
    b.setPeriodic();
    return b;
}

// ---------------------------------------------------------------------
// Reference basis R1: non-periodic B-splines on the stretched knots, folded modulo n
// ---------------------------------------------------------------------

inline Basis makeR1(const PeriodDesc & d) { return Basis(stretchedKV(d)); }

/// Dense evaluation (nRows x u.cols()) of derivative order der, summing the
/// active functions of B into row (fold>0 ? index mod fold : index).
inline gsMatrix<real_t> denseEval(const gsBasis<real_t> & B, const gsMatrix<real_t> & u, index_t nRows,
                                  index_t fold, int der)
{
    gsMatrix<real_t> vals;
    gsMatrix<index_t> act;
    std::vector<gsMatrix<real_t> > all;
    if (0 == der) B.eval_into(u, vals);
    else if (1 == der) B.deriv_into(u, vals);
    else if (2 == der) B.deriv2_into(u, vals);
    else
    {
        B.evalAllDers_into(u, der, all);
        vals = all[der];
    }
    B.active_into(u, act);
    gsMatrix<real_t> out = gsMatrix<real_t>::Zero(nRows, u.cols());
    for (index_t c = 0; c != act.cols(); ++c)
        for (index_t r = 0; r != act.rows(); ++r)
        {
            const index_t idx = fold > 0 ? floorMod(act(r, c), fold) : act(r, c);
            bool repeated = false;
            for (index_t r2 = 0; fold <= 0 && r2 != r; ++r2) repeated = repeated || act(r2, c) == act(r, c);
            if (idx < 0 || idx >= nRows || repeated)
            {
                fail("denseEval: active index " + std::to_string(act(r, c)) + " outside [0,n) or repeated in its column");
                return out;
            }
            out(idx, c) += vals(r, c);
        }
    return out;
}

/// Folded R1 values (der-th derivative) of the description at U.
inline gsMatrix<real_t> r1Dense(const PeriodDesc & d, const gsMatrix<real_t> & U, int der = 0)
{
    return denseEval(makeR1(d), U, d.n(), d.n(), der);
}

/// Sample points of [a,b] (1 x npts): p+1 Gauss points per span, the breakpoints of d, and points approaching both ends.
inline gsMatrix<real_t> samplePoints(const PeriodDesc & d)
{
    const std::vector<real_t> br = breakpoints(d);
    gsGaussRule<real_t> gr(d.p + 1);
    gsMatrix<real_t> nodes;
    gsVector<real_t> w;
    gr.mapToAll(br, nodes, w);
    std::vector<real_t> pts(nodes.data(), nodes.data() + nodes.size());
    pts.insert(pts.end(), br.begin(), br.end());
    const real_t h = (std::min)(br[1] - br[0], br[br.size() - 1] - br[br.size() - 2]);
    for (index_t k = 4; k <= 8; ++k)
    {
        pts.push_back(d.a + h / real_t(1 << k));
        pts.push_back(d.b - h / real_t(1 << k));
    }
    gsMatrix<real_t> U(1, pts.size());
    for (size_t i = 0; i != pts.size(); ++i) U(0, i) = pts[i];
    return U;
}

/// The basis (fold 0, d.n() rows) against folded R1 at samplePoints(d), derivative order der.
inline void checkBasisVsR1(const gsBasis<real_t> & b, const PeriodDesc & d, const std::string & label, int der = 0)
{
    const gsMatrix<real_t> U = samplePoints(d);
    checkMatClose(denseEval(b, U, d.n(), 0, der), r1Dense(d, U, der), label + " order " + std::to_string(der),
                  0 == der ? TOL_VAL : TOL_DER);
}

// ---------------------------------------------------------------------
// Refusals: the operation throws std::runtime_error and leaves the object as it was
// ---------------------------------------------------------------------

inline bool sameState(const KV & a, const KV & b) { return a == b && a.numCrossingFunctions() == b.numCrossingFunctions(); }

inline bool sameState(const Basis & a, const Basis & b)
{
    return knotsOf(a.knots()) == knotsOf(b.knots()) && a.size() == b.size() && a.degree() == b.degree() &&
           a.isPeriodic() == b.isPeriodic();
}

inline bool sameState(const Crv & a, const Crv & b) { return sameState(a.basis(), b.basis()) && a.coefs() == b.coefs(); }

inline bool sameState(const TB & a, const TB & b)
{
    return a.knots(0) == b.knots(0) && a.knots(1) == b.knots(1) && a.size() == b.size() &&
           a.degree(0) == b.degree(0) && a.degree(1) == b.degree(1) && a.periodicDirection() == b.periodicDirection();
}

inline bool sameState(const TG & a, const TG & b) { return sameState(a.basis(), b.basis()) && a.coefs() == b.coefs(); }

/// op(obj) must throw std::runtime_error and leave obj equal to its copy from before.
template<class T, class F>
void refuse(T & obj, F op, const std::string & label)
{
    const T before(obj);
    bool threw = false;
    try { op(obj); }
    catch (std::runtime_error &) { threw = true; }
    catch (std::exception & e) { return fail(label + ": threw a different type: " + e.what()); }
    if (!threw) fail(label + ": did not throw");
    if (!sameState(before, obj)) fail(label + ": the refused operation changed the object");
}

// ---------------------------------------------------------------------
// Operations on period descriptions (expected results of mutations)
// ---------------------------------------------------------------------

inline void pushMult(std::vector<real_t> & s, real_t x, index_t mult) { for (index_t i = 0; i < mult; ++i) s.push_back(x); }
inline PeriodDesc opInsert(PeriodDesc d, real_t x) { d.s.push_back(x); std::sort(d.s.begin(), d.s.end()); return d; }

inline PeriodDesc opRemove(PeriodDesc d, real_t x)
{
    std::vector<real_t>::iterator it = std::find(d.s.begin(), d.s.end(), x);
    if (it != d.s.end()) d.s.erase(it);
    return d;
}

/// d with the multiplicity of every breakpoint replaced by f(isSeam, mult).
inline PeriodDesc opMult(PeriodDesc d, const std::function<index_t(bool, index_t)> & f)
{
    std::vector<real_t> s, u = uniqueSorted(d.s);
    for (size_t j = 0; j != u.size(); ++j) pushMult(s, u[j], f(u[j] == d.a, std::count(d.s.begin(), d.s.end(), u[j])));
    d.s = s;
    return d;
}

inline PeriodDesc opUniformRefine(PeriodDesc d, index_t numKnots, index_t mul)
{
    const std::vector<real_t> ub = breakpoints(d);
    for (size_t i = 0; i + 1 < ub.size(); ++i)
        for (index_t j = 1; j <= numKnots; ++j) pushMult(d.s, ub[i] + (ub[i + 1] - ub[i]) * real_t(j) / real_t(numKnots + 1), mul);
    std::sort(d.s.begin(), d.s.end());
    return d;
}

inline PeriodDesc opDegreeIncrease(PeriodDesc d, index_t i) { d.p = d.p + (short_t)i; return d; }
inline PeriodDesc opDegreeDecrease(PeriodDesc d, index_t i) { d.p = d.p - (short_t)i; return d; }

inline PeriodDesc opDegreeElevate(PeriodDesc d, index_t i)
{
    return opDegreeIncrease(opMult(d, [=](bool, index_t m) { return m + i; }), i);
}

/// Multiplicity lowered by i, but never below one at the seam.
inline PeriodDesc opElevateContinuity(PeriodDesc d, index_t i)
{
    return opMult(d, [=](bool seam, index_t m) { return (std::max)(index_t(seam), m - i); });
}

inline PeriodDesc opDegreeReduce(PeriodDesc d, index_t i) { return opDegreeDecrease(opElevateContinuity(d, i), i); }

inline PeriodDesc opReduceContinuity(PeriodDesc d, index_t i)
{
    const index_t p = d.p;
    return opMult(d, [=](bool seam, index_t m) { return (std::min)(seam ? p : p + 1, m + i); });
}

/// Removes every other unique inner breakpoint (all its copies), starting with the first.
inline PeriodDesc opCoarsen(PeriodDesc d)
{
    std::vector<real_t> inner, s;
    const std::vector<real_t> u = uniqueSorted(d.s);
    for (size_t j = 1; j < u.size(); j += 2)
        inner.push_back(u[j]);
    for (size_t j = 0; j != d.s.size(); ++j)
        if (std::find(inner.begin(), inner.end(), d.s[j]) == inner.end())
            s.push_back(d.s[j]);
    d.s = s;
    return d;
}

inline PeriodDesc opReverse(PeriodDesc d)
{
    std::vector<real_t> s, rest;
    pushMult(s, d.a, d.mu());
    for (size_t j = 0; j != d.s.size(); ++j)
        if (d.s[j] != d.a) rest.push_back(d.a + d.b - d.s[j]);
    std::sort(rest.begin(), rest.end());
    s.insert(s.end(), rest.begin(), rest.end());
    d.s = s;
    return d;
}

// ---------------------------------------------------------------------
// Cases
// ---------------------------------------------------------------------

inline PeriodDesc mkDesc(const std::string & tag, short_t p, real_t a, real_t b, const std::vector<real_t> & s)
{
    PeriodDesc d;
    d.tag = tag; d.p = p; d.a = a; d.b = b; d.s = s;
    return d;
}

inline std::string tagPN(const std::string & prefix, int p, index_t N)
{
    return prefix + "P" + std::to_string(p) + "N" + std::to_string(N);
}

/// From-scratch constructor: breakpoints i/N on [0,1) with multiplicity mult.
inline PeriodDesc caseC1c(short_t p, index_t N, index_t mult = 1)
{
    std::vector<real_t> s;
    for (index_t i = 0; i != N; ++i) pushMult(s, real_t(i) / real_t(N), mult);
    return mkDesc(tagPN("C1c", p, N) + (1 == mult ? "" : "M" + std::to_string(mult)), p, 0, 1, s);
}

/// Uniform description of a conversion of stretched knots.
inline PeriodDesc caseC2u(short_t p, index_t N)
{
    PeriodDesc d = caseC1c(p, N);
    d.tag = tagPN("C2u", p, N);
    return d;
}

inline PeriodDesc caseC2a() { return mkDesc("C2a", 2, -1, 2.5, {-1, -.125, .75, 1.625}); }
inline PeriodDesc caseC3n() { return mkDesc("C3n", 2, 0, 4, {0, .5, 1.5, 2, 3, 3.5}); }
inline PeriodDesc caseC3y() { return mkDesc("C3y", 2, 0, 4, {0, .5, 1.5, 2.5, 3, 3.5}); }
inline PeriodDesc caseC4i() { return mkDesc("C4i", 2, 0, 4, {0, 1, 1, 2, 3}); }
inline PeriodDesc caseC4o() { return mkDesc("C4o", 2, 0, 6, {0, 1, 2, 3, 3, 4, 5}); }
inline PeriodDesc caseE2()  { return mkDesc("E2", 3, 0, 1, {0, 0, .25, .25, .5, .5, .75, .75}); }
/// Too few functions for a periodic basis.
inline PeriodDesc caseC5a() { return mkDesc("C5a", 3, 0, 1, {0, .5}); }
inline PeriodDesc caseC5b() { return mkDesc("C5b", 3, 0, 3, {0, 1, 2}); }

/// Non-dyadic period [.1,.8): L = b-a is not exactly representable, so a ghost knot s+L reduced by one shift of -L may differ from s by
/// round-off (p = 2, 7 elements, m = 2).  Its ghost knots are t[0], t[1] (left) and t[10], t[11] (right).
inline PeriodDesc caseND()
{
    return mkDesc("ND", 2, real_t(.1), real_t(.8), {real_t(.1), real_t(.2), real_t(.3), real_t(.4), real_t(.5), real_t(.6), real_t(.7)});
}

/// Unequal spans and a double knot at the seam (mu = 2, m = 1): the midpoints of the spans are .065, .25, .54, .855.
inline PeriodDesc caseBox052() { return mkDesc("Box052", 2, 0, 1, {0, 0, .13, .37, .71}); }

/// Conversion of a clamped knot vector on [0,L] with N spans: p copies of 0 followed by L*i/N, i=1..N-1.
inline PeriodDesc caseC1k(short_t p, index_t N, real_t L = 1)
{
    std::vector<real_t> s(p, real_t(0));
    for (index_t i = 1; i != N; ++i) s.push_back(L * real_t(i) / real_t(N));
    return mkDesc(tagPN("C1k", p, N) + (1 == L ? "" : "L" + std::to_string((int)L)), p, 0, L, s);
}

/// The uniform families (p,N) in {1,2,3}x{4,8} and (4,8): C2u, or C1c (from-scratch constructor) if fromScratch.
inline std::vector<PeriodDesc> uniformCases(bool fromScratch)
{
    std::vector<PeriodDesc> c;
    const int pn[7][2] = {{1, 4}, {2, 4}, {3, 4}, {1, 8}, {2, 8}, {3, 8}, {4, 8}};
    for (index_t i = 0; i != 7; ++i)
        c.push_back(fromScratch ? caseC1c((short_t)pn[i][0], pn[i][1]) : caseC2u((short_t)pn[i][0], pn[i][1]));
    return c;
}

inline std::vector<PeriodDesc> constructibleCases()
{
    std::vector<PeriodDesc> c = uniformCases(false);
    const PeriodDesc more[] = {caseC2a(), caseC3n(), caseC3y(), caseC4i(), caseC4o(), caseE2()};
    c.insert(c.end(), more, more + 6);
    return c;
}

inline std::vector<PeriodDesc> c1kCases()
{
    std::vector<PeriodDesc> c;
    for (short_t p = 1; p <= 4; ++p)
    {
        c.push_back(caseC1k(p, 4)); c.push_back(caseC1k(p, 8)); c.push_back(caseC1k(p, 4, 4));
    }
    return c;
}

/// Non-periodic clamped quadratic knots on [0,.25,.5,.75,1].
inline KV c6Knots() { return KV(std::vector<real_t>{0, 0, 0, .25, .5, .75, 1, 1, 1}, 2); }

// ---------------------------------------------------------------------
// Curves and tensor products: n reduced rows, one clamped direction
// ---------------------------------------------------------------------

const real_t  PI  = 3.14159265358979323846;
/// Number of functions of the clamped, non-periodic direction of the tensor cases.
const index_t NNP = 5;

/// Clamped quadratic knot vector of the non-periodic direction, NNP functions.
inline KV npKnots() { return KV(std::vector<real_t>{0, 0, 0, 0.25, 0.5, 1, 1, 1}, 2); }

/// n reduced rows of a generic closed planar curve.
inline gsMatrix<real_t> crvCoefs(const PeriodDesc & d)
{
    gsMatrix<real_t> c(d.n(), 2);
    for (index_t j = 0; j != d.n(); ++j)
        c.row(j) << math::cos(2 * PI * real_t(j) / real_t(d.n())) + real_t(0.1) * j * j,
                    math::sin(2 * PI * real_t(j) / real_t(d.n())) - real_t(0.05) * j;
    return c;
}

/// Rows 0..n-1 of cn followed by m ghost rows, row n+j equal to row j.
inline gsMatrix<real_t> expandRows(const gsMatrix<real_t> & cn, index_t n, index_t m)
{
    gsMatrix<real_t> e(n + m, cn.cols());
    for (index_t i = 0; i != n + m; ++i) e.row(i) = cn.row(i % n);
    return e;
}

/// Reference: x(u) = sum_i c_{i mod n} B^{R1}_i(u), geoDim x npts, der-th derivative.
inline gsMatrix<real_t> curveRef(const PeriodDesc & d, const gsMatrix<real_t> & cn, const gsMatrix<real_t> & U,
                                 int der = 0)
{
    return cn.transpose() * r1Dense(d, U, der);
}

/// Periodic curve on the stretched knots of d with the n reduced rows cn.
inline Crv makeCurve(const PeriodDesc & d, const gsMatrix<real_t> & cn) { return Crv(convert(d), cn); }

/// Direction 0 runs fastest: periodic direction 0 gives iper + inp*nper, periodic direction 1 gives inp + iper*nnp.
inline index_t gidx(int dir, index_t iper, index_t inp, index_t nper, index_t nnp)
{
    return 0 == dir ? iper + inp * nper : inp + iper * nnp;
}

/// Periodic tensor basis of d, periodic in direction dir, clamped npKnots() otherwise.
inline TB makeTB(const PeriodDesc & d, int dir)
{
    TB tb = (0 == dir) ? TB(stretchedKV(d), npKnots()) : TB(npKnots(), stretchedKV(d));
    tb.setPeriodic(dir);
    return tb;
}

/// (n+m) slices along the periodic direction, ghost slice n+j equal to slice j.
inline gsMatrix<real_t> expandTG(const gsMatrix<real_t> & cn, const PeriodDesc & d, int dir)
{
    const index_t n = d.n(), m = d.m();
    gsMatrix<real_t> e((n + m) * NNP, cn.cols());
    for (index_t ip = 0; ip != n + m; ++ip)
        for (index_t iq = 0; iq != NNP; ++iq) e.row(gidx(dir, ip, iq, n + m, NNP)) = cn.row(gidx(dir, ip % n, iq, n, NNP));
    return e;
}

} // namespace periodic_test
} // namespace gismo
