/** @file gsPeriodicKnotVector_test.cpp

    @brief Public behaviour of periodic one-dimensional knot vectors.

    A periodic gsKnotVector stores the stretched knots of a period description (degree, domain [a,b], breakpoints of [a,b) with
    multiplicity).  Expected values come from such descriptions (gsPeriodicTestUtils.h), never from the vector under test; the
    "unchanged" checks compare an object with its own earlier copy.

    Author(s): Hugo Verhelst

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
**/

#include "gismo_unittest.h"
#include "gsPeriodicTestUtils.h"
#include <gsIO/gsBase64.h>

#include <cmath>
#include <iomanip>
#include <iterator>
#include <memory>

using namespace gismo::periodic_test;

SUITE(gsPeriodicKnotVector_test)
{

namespace {

typedef std::function<void(KV &)> KOp;
typedef const PeriodDesc &        PD;

/// kv is the periodic knot vector of d: flag, m, n, period, degree, size,
/// stretched knots, a and (bit-exactly) b.
void checkKv(const KV & kv, PD d, const std::string & w)
{
    if (!kv.isPeriodic()) return fail(w + ": not periodic");
    eq(kv.numCrossingFunctions(), d.m(), w + " crossing functions");
    eq(kv.periodicSize(), d.n(), w + " periodic size");
    checkNear(kv.period(), d.L(), d.scale(), w + " period");
    eq(kv.degree(), d.p, w + " degree");
    eq(kv.size(), (size_t)(d.n() + d.m() + d.p + 1), w + " size");
    checkKnots(knotsOf(kv), stretchedKnots(d), d.scale(), w + " knots");
    eq(*kv.domainBegin(), d.a, w + " domain start");
    eq(*kv.domainEnd(), d.b, w + " domain end (bit-exact)");
}

/// A mutation row: convert d, apply op; the result is the periodic vector of
/// dp, or a refusal that leaves the vector unchanged (refused, or dp not
/// constructible).  after() runs on success.
struct Row
{
    PeriodDesc d;
    std::string label;
    KOp op;
    PeriodDesc dp;
    bool refused;
    std::function<void()> after;
    Row(PD d0, const std::string & l, const KOp & o, PD dp0, bool r = false) : d(d0), label(l), op(o), dp(dp0), refused(r) {}
};

void runRow(const Row & r)
{
    const std::string w = r.d.tag + " " + r.label;
    KV kv = convertKV(r.d);
    checkKv(kv, r.d, w + " before");
    if (r.refused || !constructible(r.dp)) return refuse(kv, r.op, w);
    try { r.op(kv); }
    catch (std::exception & e) { return fail(w + ": operation threw: " + e.what()); }
    checkKv(kv, r.dp, w);
    if (r.after) r.after();
}

std::vector<PeriodDesc> fourCases() { return {caseC2u(2, 4), caseC3n(), caseC4i(), caseC4o()}; }

PeriodDesc shifted(PeriodDesc d, real_t x)
{
    d.a += x; d.b += x;
    for (size_t i = 0; i != d.s.size(); ++i) d.s[i] += x;
    return d;
}

/// x moved into the period [a,b).
real_t reduceTo(real_t x, PD d) { return x - d.L() * math::floor((x - d.a) / d.L()); }
typedef std::function<void(KV &, PD)> DOp;
typedef std::function<PeriodDesc(PD)> Expect;

/// One row per case of cs: op(kv, d) against the description expect(d).
void each(std::vector<Row> & v, const std::vector<PeriodDesc> & cs, const std::string & label, const DOp & op,
          const Expect & expect)
{
    for (size_t i = 0; i != cs.size(); ++i)
    {
        const PeriodDesc d = cs[i];
        v.push_back(Row(d, label, [=](KV & k) { op(k, d); }, expect(d)));
    }
}

/// Accepted mutations: each acts on the period part and regenerates the ghost knots.
std::vector<Row> acceptedRows()
{
    std::vector<Row> v;
    std::vector<PeriodDesc> five = fourCases();
    five.push_back(caseE2());
    const std::vector<PeriodDesc> four = fourCases();
    const PeriodDesc u = four[0], n3 = four[1], i4 = four[2], o4 = four[3];

    // insert(x, mult): inside the period, wrapped from outside [a,b], multiplicity 2.
    struct Ins { PeriodDesc d; real_t x; index_t mult; };
    const Ins ins[] = {{u, .125, 1}, {u, .625, 1}, {n3, .25, 1}, {i4, .5, 1}, {o4, 1.5, 1}, {n3, 2.5, 1}, {i4, 1.5, 1},
                       {o4, 2.5, 1}, {u, -.875, 1}, {u, 1.125, 1}, {n3, -3.75, 1}, {n3, 4.25, 1}, {i4, -3.5, 1},
                       {i4, 4.5, 1}, {o4, -4.5, 1}, {o4, 7.5, 1}, {u, .375, 2}, {n3, 2.5, 2}, {i4, 2.5, 2}, {o4, 2.5, 2}};
    for (size_t i = 0; i != sizeof(ins) / sizeof(ins[0]); ++i)
    {
        PeriodDesc dp = ins[i].d;
        for (index_t k = 0; k != ins[i].mult; ++k) dp = opInsert(dp, reduceTo(ins[i].x, ins[i].d));
        const real_t x = ins[i].x;
        const index_t mult = ins[i].mult;
        v.push_back(Row(ins[i].d, "insert " + std::to_string(x) + " x" + std::to_string(mult), [=](KV & k) { k.insert(x, mult); }, dp));
    }
    // A sorted batch {window, outside, wrap} per case: iterator and vector overloads.
    const std::vector<std::vector<real_t> > batch = {{.125, .625, 1.125}, {-3.75, .25, 2.5}, {.5, 1.5, 4.5}, {-4.5, 1.5, 2.5}};
    for (size_t i = 0; i != four.size(); ++i)
    {
        PeriodDesc dp = four[i];
        for (size_t j = 0; j != batch[i].size(); ++j) dp = opInsert(dp, reduceTo(batch[i][j], four[i]));
        const std::vector<real_t> x = batch[i];
        v.push_back(Row(four[i], "insert batch", [=](KV & k) { if (i % 2) k.insert(x, 1); else k.insert(x.begin(), x.end()); }, dp));
    }
    // remove(x) and remove(iterator) of one copy, also from a wrapped position.
    struct Rem { PeriodDesc d; real_t x; };
    const Rem rem[] = {{u, .5}, {n3, .5}, {n3, 2}, {i4, 1}, {i4, 2}, {o4, 3}, {o4, 1}};
    for (size_t i = 0; i != sizeof(rem) / sizeof(rem[0]); ++i)
    {
        const real_t x = rem[i].x;
        v.push_back(Row(rem[i].d, "remove " + std::to_string(x), [=](KV & k)
        {
            if (i % 2) k.remove(std::lower_bound(k.ubegin(), k.uend(), x), 1); else k.remove(x, 1);
        }, opRemove(rem[i].d, x)));
    }
    for (index_t mul = 1; mul <= 2; ++mul)
        each(v, four, "uniformRefine mul " + std::to_string(mul), [=](KV & k, PD) { k.uniformRefine(1, mul); },
             [=](PD d) { return opUniformRefine(d, 1, mul); });
    // refineSpans: index_t container, unsigned vector, iterator range.
    struct Spans { PeriodDesc d; index_t e0, e1; real_t x0, x1; };
    const Spans sp[] = {{u, 0, 3, .125, .875}, {n3, 0, 5, .25, 3.75}, {i4, 0, 3, .5, 3.5}, {o4, 0, 5, .5, 5.5}};
    for (size_t i = 0; i != 4; ++i)
    {
        const Spans s = sp[i];
        v.push_back(Row(s.d, "refineSpans", [=](KV & k)
        {
            std::vector<unsigned> idx;
            idx.push_back((unsigned)s.e0); idx.push_back((unsigned)s.e1);
            KV::multContainer midx;
            midx.push_back(s.e0); midx.push_back(s.e1);
            if (i % 2) k.refineSpans(idx, 1); else k.refineSpans(midx, 1);
        }, opInsert(opInsert(s.d, s.x0), s.x1)));
    }
    v.push_back(Row(n3, "refineSpans iterators", [](KV & k) { std::vector<index_t> e(1, 0); k.refineSpans(e.begin(), e.end(), 3); },
                    opInsert(opInsert(opInsert(n3, .125), .25), .375)));
    each(v, four, "degreeElevate", [](KV & k, PD) { k.degreeElevate((short_t)1); }, [](PD d) { return opDegreeElevate(d, 1); });
    each(v, four, "degreeIncrease", [](KV & k, PD) { k.degreeIncrease(1); }, [](PD d) { return opDegreeIncrease(d, 1); });
    each(v, five, "degreeReduce", [](KV & k, PD) { k.degreeReduce((short_t)1); }, [](PD d) { return opDegreeReduce(d, 1); });
    each(v, four, "degreeDecrease", [](KV & k, PD) { k.degreeDecrease(1); }, [](PD d) { return opDegreeDecrease(d, 1); });
    // Interior multiplicities are capped at the new degree; the seam keeps its own.
    each(v, four, "degreeDecrease interior", [](KV & k, PD) { k.degreeDecrease(1, true); }, [](PD d)
    {
        return opMult(opDegreeDecrease(d, 1), [=](bool seam, index_t m) { return seam ? m : (std::min)(m, index_t(d.p - 1)); });
    });
    for (index_t bnd = 0; bnd != 2; ++bnd)
    {
        const std::string b = bnd ? " boundary" : " interior";
        each(v, four, "increaseMultiplicity" + b, [=](KV & k, PD) { k.increaseMultiplicity(1, 0 != bnd); },
             [](PD d) { return opReduceContinuity(d, 1); });
        each(v, five, "reduceMultiplicity" + b, [=](KV & k, PD) { k.reduceMultiplicity(1, 0 != bnd); },
             [](PD d) { return opElevateContinuity(d, 1); });
    }
    each(v, four, "set_degree p+1", [](KV & k, PD d) { k.set_degree((short_t)(d.p + 1)); }, [](PD d) { return opDegreeIncrease(d, 1); });
    each(v, four, "set_degree p-1", [](KV & k, PD d) { k.set_degree((short_t)(d.p - 1)); }, [](PD d) { return opDegreeDecrease(d, 1); });
    each(v, four, "reverse", [](KV & k, PD) { k.reverse(); }, [](PD d) { return opReverse(d); });
    // Affine maps of the domain: x -> -2 + 2(x-a), a shift, and addConstant from a start knot.
    each(v, four, "affineTransformTo", [](KV & k, PD d) { k.affineTransformTo(-2, -2 + 2 * d.L()); }, [](PD d)
    {
        PeriodDesc e = d;
        for (size_t j = 0; j != e.s.size(); ++j) e.s[j] = -2 + 2 * (d.s[j] - d.a);
        e.a = -2; e.b = -2 + 2 * d.L();
        return e;
    });
    each(v, four, "transform", [](KV & k, PD d) { k.transform(d.a + .5, d.b + .5); }, [](PD d) { return shifted(d, .5); });
    each(v, four, "addConstant", [](KV & k, PD) { k.addConstant(real_t(.5)); }, [](PD d) { return shifted(d, .5); });
    each(v, four, "addConstant from first knot", [](KV & k, PD d) { k.addConstant(stretchedKnots(d)[0], real_t(.5)); },
         [](PD d) { return shifted(d, .5); });
    return v;
}

/// Mutations that must be refused with the vector left unchanged, also where the
/// description of the result would be constructible.
std::vector<Row> refusedRows()
{
    std::vector<Row> v;
    std::vector<PeriodDesc> cs = fourCases();
    cs.push_back(caseND());
    for (size_t i = 0; i != cs.size(); ++i)
    {
        const PeriodDesc d = cs[i];
        const real_t a = d.a, b = d.b, L = d.L(), tol = 100 * math::limits::epsilon() * d.scale();
        const real_t xs[] = {a, b, a - L, b + L, a - real_t(1.5) * L, b + real_t(1.5) * L,
                             a + tol / 2, a - tol / 2, b - tol / 2, b + tol / 2};
        for (index_t j = 0; j != 10; ++j)
        {
            const real_t x = xs[j];
            v.push_back(Row(d, "insert " + std::string(j < 4 ? "seam " : j < 6 ? "far " : "near seam ") + std::to_string(j) + " (" + num(x) + ")",
                            [=](KV & k) { k.insert(x); }, d, true));
        }
        v.push_back(Row(d, "set_degree(0)", [](KV & k) { k.set_degree(0); }, d, true));
        v.push_back(Row(d, "addConstant from a", [=](KV & k) { k.addConstant(a, real_t(.5)); }, d, true));
    }
    const PeriodDesc n3 = caseC3n(), e2 = caseE2(), u3 = caseC2u(3, 4), u1 = caseC2u(1, 4), i4 = caseC4i();
    const std::vector<real_t> pair = {.25, 4}, one(1, real_t(2.5));
    v.push_back(Row(n3, "insert {.25, 4} atomic", [=](KV & k) { k.insert(pair.begin(), pair.end()); }, n3, true));
    v.push_back(Row(n3, "remove 0", [](KV & k) { k.remove(real_t(0), 1); }, n3, true));
    v.push_back(Row(n3, "remove 4", [](KV & k) { k.remove(real_t(4), 1); }, n3, true));
    v.push_back(Row(e2, "remove 0", [](KV & k) { k.remove(real_t(0), 1); }, e2, true));
    v.push_back(Row(u3, "remove .25 leaves n < p+1", [](KV & k) { k.remove(real_t(.25), 1); }, u3, true));
    v.push_back(Row(u3, "degreeIncrease", [](KV & k) { k.degreeIncrease(1); }, u3, true));
    v.push_back(Row(u1, "degreeDecrease", [](KV & k) { k.degreeDecrease(1); }, u1, true));
    // Multiplicity 1 would become 2+2 = 4 > p+1 = 3.
    v.push_back(Row(i4, "insert 1 x2", [](KV & k) { k.insert(real_t(1), (index_t)2); }, i4, true));
    // Raw surgery on the stored stretched knots.
    v.push_back(Row(n3, "trimLeft", [](KV & k) { k.trimLeft(1); }, n3, true));
    v.push_back(Row(n3, "trimRight", [](KV & k) { k.trimRight(1); }, n3, true));
    v.push_back(Row(n3, "append", [=](KV & k) { k.append(one.begin(), one.end()); }, n3, true));
    v.push_back(Row(n3, "erase", [](KV & k) { k.erase(0, 1); }, n3, true));
    return v;
}

/// Removes, on a fresh copy of base, each unique knot of the stretched vector
/// (ghosts included) through its iterator.  The knot acts on its twin in
/// [a,b): a seam twin is refused, any other twin loses one copy, as in d.
void sweepRemove(const KV & base, PD d, const std::string & w)
{
    checkKv(base, d, w + " before");
    for (index_t i = 0; i != static_cast<index_t>(base.uend() - base.ubegin()); ++i)
    {
        KV kv = base;
        const real_t v = *(kv.ubegin() + i), r = reduceTo(v, d);
        const std::string who = w + " i=" + std::to_string(i) + " v=" + std::to_string(v);
        std::vector<real_t> cand = uniqueSorted(d.s);
        cand.push_back(d.b);
        const std::vector<real_t>::const_iterator twin = std::find_if(cand.begin(), cand.end(),
            [&](real_t c) { return math::abs(c - r) <= TOL_KNOT * d.scale(); });
        if (twin == cand.end())
            fail(who + ": twin is no period knot");
        // Exact comparison: *twin is an element of cand, which holds d.a and d.b themselves.
        else if (*twin == d.a || *twin == d.b)
            refuse(kv, [=](KV & k) { k.remove(k.ubegin() + i, 1); }, who);
        else
        {
            kv.remove(kv.ubegin() + i, 1);
            checkKv(kv, opRemove(d, *twin), who);
        }
    }
}

/// Smallest span between two distinct knots of [a,b] of kv.
real_t minDomainSpan(const KV & kv)
{
    const std::vector<real_t> u = kv.unique();
    real_t h = *kv.domainEnd() - *kv.domainBegin();
    for (size_t i = 1; i != u.size(); ++i)
        if (u[i - 1] >= *kv.domainBegin() && u[i] <= *kv.domainEnd()) h = (std::min)(h, u[i] - u[i - 1]);
    return h;
}

/// Reads the KnotVector element in xml into kv (the route of gsFileData,
/// without the file); throws what the reader throws.
void kvFromXml(const std::string & xml, KV & kv)
{
    std::vector<char> buf(xml.begin(), xml.end());
    buf.push_back('\0');
    internal::gsXmlTree data;
    data.parse<0>(&buf[0]);
    internal::gsXml<KV>::get_into(data.first_node("KnotVector"), kv);
}

/// <KnotVector degree=".." [periodic="1"]> with an ascii knot list.
std::string kvListXml(const std::vector<real_t> & t, int degree, bool periodic)
{
    std::ostringstream os;
    os << std::setprecision(17) << "<KnotVector degree=\"" << degree << "\"" << (periodic ? " periodic=\"1\"" : "") << ">";
    for (size_t i = 0; i != t.size(); ++i) os << t[i] << " ";
    return os.str() + "</KnotVector>";
}

/// Periodic knot vector from a clamped knot list.
KV periodicFromRaw(const std::vector<real_t> & k, short_t p)
{
    KV kv(k, p);
    kv.setPeriodic();
    return kv;
}

} // namespace

// setPeriodic (both overloads, repeated, unwrapped and rewrapped) gives the stretched knots of every constructible description and of
// the from-scratch uniform family; the clamped conversion has n = N+p-1 functions and m = 1.
TEST(kv_convert)
{
    std::vector<PeriodDesc> cases = constructibleCases(), c1c = uniformCases(true);
    cases.insert(cases.end(), c1c.begin(), c1c.end());
    cases.push_back(caseC1c(3, 4, 2));
    // Per case: both setPeriodic overloads on the raw stretched vector must give the vector of the description d; then unwrap and rewrap.
    for (size_t i = 0; i != cases.size(); ++i)
    {
        const PeriodDesc & d = cases[i];
        KV kv = stretchedKV(d), kv0 = stretchedKV(d);
        eq(kv.isPeriodic(), false, d.tag + " flag before conversion");
        kv0.setPeriodic();
        checkKv(kv0, d, d.tag + " setPeriodic()");
        kv.setPeriodic(true);
        checkKv(kv, d, d.tag + " setPeriodic(true)");
        const std::vector<real_t> knots = knotsOf(kv);
        kv.setPeriodic(true);
        // Exact comparison: kv is compared with its own earlier copy, and a second setPeriodic returns early without touching the knots.
        eq(knotsOf(kv) == knots, true, d.tag + " knots unchanged by a second setPeriodic");
        kv.setPeriodic(false);
        eq(kv.isPeriodic(), false, d.tag + " flag after unwrap");
        eq(kv.numCrossingFunctions(), 0, d.tag + " crossing functions after unwrap");
        // Exact comparison: setPeriodic(false) only drops the flag, and the conversion stored s[r] + q*L with q in {-1,0,1}, the same
        // formula on the same operands as stretchedKnots.
        eq(kv == stretchedKV(d), true, d.tag + " unwrapped equals the raw stretched vector");
        kv.setPeriodic(true);
        checkKv(kv, d, d.tag + " rewrapped");
    }
    // Clamped knots with N spans: the p+1 copies of a become p, hence m = 1 and n = N+p-1.
    const std::vector<PeriodDesc> c1k = c1kCases();
    for (size_t i = 0; i != c1k.size(); ++i)
    {
        const index_t N = (index_t)breakpoints(c1k[i]).size() - 1;
        KV kv(c1k[i].a, c1k[i].b, (unsigned)(N - 1), c1k[i].p + 1, 1, c1k[i].p);
        kv.setPeriodic(true);
        checkKv(kv, c1k[i], c1k[i].tag);
        eq(kv.numCrossingFunctions(), 1, c1k[i].tag + " crossing functions");
        eq(kv.periodicSize(), N + c1k[i].p - 1, c1k[i].tag + " periodic size");
    }
}

// Knot lists that are no stretched knots of a periodic space are refused and left untouched.  The seam tolerance is 100 eps max(|a|,|b|,L),
// 2.2e-8 here: a deviation of 1e-9 in a ghost knot is regenerated, 1e-7 and 1e-4 are refused.  Clamped ends at random values give m = 1.
TEST(kv_setPeriodic_refused_and_tolerance)
{
    std::vector<std::pair<std::string, KV> > bad;
    // C3x: the ghost knots are not translates of the period knots by L.
    bad.push_back(std::make_pair("C3x", KV(std::vector<real_t>{-1.5, -.5, 0, .5, 1.5, 2, 3, 3.5, 4, 4.5, 5.5}, 2)));
    // S31: the seam knot has multiplicity 2 at a and 1 at b.
    bad.push_back(std::make_pair("S31", KV(std::vector<real_t>{-1, 0, 0, 1, 2, 3, 4, 5, 6}, 2)));
    // C1kP3N1, C5a, C5b and C2uP4N4 have n < p+1 periodic functions.
    bad.push_back(std::make_pair("C1kP3N1", KV(real_t(0), real_t(1), 0u, 4, 1, 3)));
    bad.push_back(std::make_pair("C5a", stretchedKV(caseC5a())));
    bad.push_back(std::make_pair("C5b", stretchedKV(caseC5b())));
    bad.push_back(std::make_pair("C2uP4N4", stretchedKV(caseC2u(4, 4))));
    for (size_t i = 0; i != bad.size(); ++i) refuse(bad[i].second, [](KV & k) { k.setPeriodic(true); }, bad[i].first);
    // Period [1e6, 1e6+1]: the seam tolerance 100 eps * 1e6 is 2.2e-8 in double, so a first-knot offset of 1e-9 lies below it (the knot is
    // regenerated), 1e-7 and 1e-4 lie above it (refused).
    std::vector<real_t> s;
    for (index_t i = 0; i != 4; ++i) s.push_back(1e6 + real_t(i) / 4);
    const PeriodDesc e6 = mkDesc("E6", 2, 1e6, 1e6 + 1, s);
    const real_t offsets[] = {1e-9, 1e-7, 1e-4};
    for (index_t i = 0; i != 3; ++i)
    {
        std::vector<real_t> t = stretchedKnots(e6);
        t[0] += offsets[i];
        KV kv(t, 2);
        if (0 == i)
        {
            kv.setPeriodic(true);
            checkKv(kv, e6, "delta 1e-9");
        }
        else refuse(kv, [](KV & k) { k.setPeriodic(true); }, "delta " + std::to_string(offsets[i]));
    }
    // Clamped knots at non-dyadic ends: m = 1; nextafter(b) lies within the seam tolerance of b, so inserting it is refused.
    const real_t a = -7.312715117751976, b = 1.1631479142509775, mid = (a + b) / 2;
    KV kv = periodicFromRaw({a, a, a, mid, b, b, b}, 2);
    eq(kv.periodicSize(), 3, "random clamped periodic size");
    eq(kv.numCrossingFunctions(), 1, "random clamped crossing functions");
    refuse(kv, [=](KV & q) { q.insert(std::nextafter(b, real_t(-1e300))); }, "insert nextafter(b)");
    const size_t size0 = kv.size();
    kv.insert(real_t(0));
    eq(kv.periodicSize(), 4, "periodic size after insert");
    eq(kv.size(), size0 + 1, "size after insert");
}

// Every mutation rebuilds the periodic vector of the expected description (rows from the description algebra); a result that is not
// constructible is refused instead.  coarsen(1,1) also returns the removed knots.
TEST(kv_ops_accepted)
{
    // The mutation table: each row is checked against the description algebra by runRow.
    const std::vector<Row> rows = acceptedRows();
    for (size_t i = 0; i != rows.size(); ++i) runRow(rows[i]);
    // coarsen(1,1) must return the knots that the coarsened description lacks, i.e. the set difference of the two descriptions' knots.
    std::vector<PeriodDesc> cases = fourCases();
    cases.push_back(caseC2u(2, 8));
    for (size_t i = 0; i != cases.size(); ++i)
    {
        const PeriodDesc d = cases[i], dp = opCoarsen(d);
        std::shared_ptr<std::vector<real_t> > got(new std::vector<real_t>());
        std::vector<real_t> removed;
        std::set_difference(d.s.begin(), d.s.end(), dp.s.begin(), dp.s.end(), std::back_inserter(removed));
        Row r(d, "coarsen", [got](KV & k) { *got = k.coarsen(1, 1); }, dp);
        r.after = [=]() { checkKnots(*got, removed, d.scale(), d.tag + " removed knots"); };
        runRow(r);
    }
}

// remove(iterator) on every unique knot, ghosts included, on clamped input
// (p=3 and the double-seam case E2); two copies of .5 are removed at once.
TEST(kv_remove_every_iterator)
{
    const PeriodDesc d = mkDesc("ClampedP3", 3, 0, 1, {0, 0, 0, .25, .5, .5, .875});
    const KV base = periodicFromRaw({0, 0, 0, 0, .25, .5, .5, .875, 1, 1, 1, 1}, 3);
    sweepRemove(base, d, d.tag);
    sweepRemove(convertKV(caseE2()), caseE2(), "E2");
    KV kv = base;
    kv.remove(std::lower_bound(kv.ubegin(), kv.uend(), real_t(.5)), 2);
    checkKv(kv, opRemove(opRemove(d, .5), .5), "remove two copies of .5");
}

// A vector holding a knot within the seam tolerance of a (or of b): the shifted values a-L and b+L land on the seam and are refused, as are
// values beyond them, even though a knot of the vector lies there; the right ghost of the near-a knot still raises its multiplicity.
TEST(kv_near_seam_knot_shifted_values)
{
    // eps = 1e-15 is a few ulps of 1 and lies inside the seam tolerance 100 eps = 2.2e-14 of the unit period.
    const real_t eps = 1e-15;
    KV nearA = periodicFromRaw({0, 0, 0, eps, .5, 1, 1, 1}, 2), nearB = periodicFromRaw({0, 0, 0, .5, 1 - eps, 1, 1, 1}, 2);
    refuse(nearA, [](KV & k) { k.insert(real_t(-1)); }, "near a: insert a-L");
    refuse(nearA, [=](KV & k) { k.insert(-1 - eps); }, "near a: insert a-L-1e-15");
    refuse(nearA, [](KV & k) { k.remove(real_t(-1), 1); }, "near a: remove a-L");
    refuse(nearB, [](KV & k) { k.insert(real_t(2)); }, "near b: insert b+L");
    refuse(nearB, [=](KV & k) { k.insert(2 + eps); }, "near b: insert b+L+1e-15");
    const index_t before = nearA.multiplicity(eps);
    nearA.insert(nearA.last());
    eq(nearA.multiplicity(eps), before + 1, "near a: right ghost of the near-a knot raises its multiplicity");
}

// On a non-dyadic period the translates a-L and b+L round to a value inside (a,b) next to the seam.  With a knot a few ulps from the seam
// they must still be refused (insert and remove), as must b + 1 ulp and -1 ulp on the unit period.  Every stored ghost knot, in
// particular the ghost of the near-seam knot, is still accepted as its twin: the size grows by one and the element count is unchanged.
TEST(kv_near_seam_knot_non_dyadic_translates)
{
    const real_t ends[4][2] = {{-3, 4.2}, {.3, 1.1}, {.1, .8}, {2.9, 7.3}};
    // nearA holds a knot a + tol/10, nearB a knot b - tol/10; index 0,1 use nearA, 2,3 use nearB.
    for (index_t i = 0; i != 4; ++i)
    {
        const real_t a = ends[i][0], b = ends[i][1];
        const real_t tol = 100 * std::numeric_limits<real_t>::epsilon() * (std::max)((std::max)(math::abs(a), math::abs(b)), b - a);
        const real_t mid = (a + b) / 2;
        KV kv = (i < 2) ? periodicFromRaw({a, a, a, a + tol / 10, mid, b, b, b}, 2)
                              : periodicFromRaw({a, a, a, mid, b - tol / 10, b, b, b}, 2);
        const std::string w = "[" + std::to_string(a) + "," + std::to_string(b) + "] " + (i < 2 ? "near a" : "near b");
        // The seam translates are computed from the stored period, not from literals.
        const real_t L = *kv.domainEnd() - *kv.domainBegin();
        const real_t am = *kv.domainBegin() - L, bp = *kv.domainEnd() + L;
        const real_t x = (i < 2) ? am : bp;
        refuse(kv, [=](KV & k) { k.insert(x); }, w + ": insert seam translate");
        refuse(kv, [=](KV & k) { k.remove(x, 1); }, w + ": remove seam translate");
        // Stored ghosts are accepted onto their twin.
        for (KV::const_iterator it = kv.begin(); it != kv.end(); ++it)
        {
            if (*it >= a && *it <= b) continue;
            KV c = kv;
            try { c.insert(*it); }
            catch (std::exception & e) { fail(w + ": stored ghost refused: " + e.what()); continue; }
            eq(c.size(), kv.size() + 1, w + ": stored ghost raises the multiplicity of its twin");
            eq(c.numElements(), kv.numElements(), w + ": stored ghost adds no element");
        }
    }
    // One ulp from the seam on the unit period, with the near-seam knot on the opposite side of the refused value.
    const real_t eps = 1e-15, ulp = std::numeric_limits<real_t>::epsilon();
    KV nearA = periodicFromRaw({0, 0, 0, eps, .5, 1, 1, 1}, 2), nearB = periodicFromRaw({0, 0, 0, .5, 1 - eps, 1, 1, 1}, 2);
    refuse(nearA, [=](KV & k) { k.insert(1 + ulp); }, "near a: insert b + 1 ulp");
    refuse(nearB, [=](KV & k) { k.insert(-ulp); }, "near b: insert a - 1 ulp");
}

// Degenerate calls leave a periodic vector unchanged (multiplicity 0, empty list, a non-knot); negative multiplicity, seam and far knots,
// too small n and raw surgery throw std::runtime_error and leave it unchanged.
TEST(kv_degenerate_and_refused)
{
    KV kv = periodicFromRaw({0, 0, 0, .1, .5, .9, 1, 1, 1}, 2);
    const KV s0 = kv;
    // Multiplicity 0 inserts nothing, even for the seam knots 0 and 1 and the far value 7.
    const real_t xs[] = {0, 1, 7};
    for (index_t i = 0; i != 3; ++i)
    {
        kv.insert(std::vector<real_t>(1, xs[i]), 0);
        eq(sameState(s0, kv), true, "insert multiplicity 0 of " + std::to_string(xs[i]));
    }
    kv.insert(std::vector<real_t>(), 0);
    eq(sameState(s0, kv), true, "insert of an empty list");
    // A negative multiplicity is refused for a seam value (0) and for an interior one (.3).
    for (index_t i = 0; i != 2; ++i)
        refuse(kv, [=](KV & k) { k.insert(std::vector<real_t>(1, i * real_t(0.3)), -1); }, "insert multiplicity -1");
    // .25 is no knot of C3n, so there is nothing to remove.
    KV c3 = convertKV(caseC3n());
    const KV c0 = c3;
    c3.remove(real_t(.25), 1);
    eq(sameState(c0, c3), true, "remove of a value that is no knot");
    // The refused rows: seam, far and near-seam values, atomic lists and raw surgery, each leaving the vector unchanged.
    const std::vector<Row> rows = refusedRows();
    for (size_t i = 0; i != rows.size(); ++i) runRow(rows[i]);
}

// On a non-dyadic period the ghost knots s+L are stored rounded, so one shift by -+L does not return exactly s.  Inserting or removing the
// value of a ghost knot (single value, iterator range, container) acts on its twin in [a,b): the multiplicity of the twin changes, no
// near-twin knot appears and the number of elements stays 7 (insert) or 6 (remove).
TEST(kv_ghost_twin_insert_remove)
{
    const PeriodDesc d = caseND();
    const std::vector<real_t> t = stretchedKnots(d);
    // The two left and the two right ghost knots of caseND: t[0], t[1], t[10], t[11].
    const index_t ghosts[] = {0, 1, d.n() + d.p + 1, d.n() + d.p + 2};
    for (index_t i = 0; i != 4; ++i)
    {
        const index_t g = ghosts[i];
        const real_t x = t[g], twin = d.s[floorMod(g - d.m(), d.n())];
        const std::string w = "ghost t[" + std::to_string(g) + "]";
        const std::vector<real_t> one(1, x);
        runRow(Row(d, w + " insert", [=](KV & k) { k.insert(x); }, opInsert(d, twin)));
        runRow(Row(d, w + " insert range", [=](KV & k) { k.insert(one.begin(), one.end()); }, opInsert(d, twin)));
        runRow(Row(d, w + " insert container", [=](KV & k) { k.insert(one, 1); }, opInsert(d, twin)));
        runRow(Row(d, w + " remove", [=](KV & k) { k.remove(x, 1); }, opRemove(d, twin)));
        KV kv = convertKV(d);
        kv.insert(x);
        eq(kv.numElements(), (size_t)d.n(), w + " number of elements after insert");
        eq(minDomainSpan(kv) >= TOL_KNOT * d.scale(), true, w + " no near-twin knot after insert");
        KV kr = convertKV(d);
        kr.remove(x, 1);
        eq(kr.numElements(), (size_t)(d.n() - 1), w + " number of elements after remove");
    }
}

// On a periodic vector getUniformRefinementKnots gives the knots of the elements of [a,b] only, one per element and knot per span, all
// inside (a,b); inserting them into a basis gives the knots and coefficients of uniformRefine_withCoefs (19 knots on ND, not 23).
TEST(kv_uniform_refinement_knots_periodic)
{
    const PeriodDesc cases[] = {caseND(), caseC2u(2, 4), caseC3n()};
    for (index_t i = 0; i != 3; ++i)
        for (index_t mul = 1; mul <= 2; ++mul)
        {
            const PeriodDesc & d = cases[i];
            const std::string w = d.tag + " mult " + std::to_string(mul);
            const KV kv = convertKV(d);
            // One new knot per element and multiplicity step, all strictly inside (a,b).
            KV::knotContainer nk;
            kv.getUniformRefinementKnots(1, nk, mul);
            const size_t elements = breakpoints(d).size() - 1;
            eq(nk.size(), elements * mul, w + " number of refinement knots");
            for (size_t j = 0; j != nk.size(); ++j)
                eq(nk[j] > d.a && nk[j] < d.b, true, w + " knot " + std::to_string(j) + " inside (a,b)");
            // Two routes to the same refined basis: inserting nk, and uniformRefine_withCoefs.
            Basis bk = convert(d), bu = convert(d);
            gsMatrix<real_t> ck = crvCoefs(d), cu = ck;
            bk.refine_withCoefs(ck, nk);
            bu.uniformRefine_withCoefs(cu, 1, mul);
            // Exact comparison: uniformRefine_withCoefs calls getUniformRefinementKnots and refine_withCoefs itself, so both routes run
            // identical operations on identical input.
            eq(knotsOf(bk.knots()) == knotsOf(bu.knots()), true, w + " knots of refine_withCoefs and uniformRefine_withCoefs");
            checkMatClose(ck, cu, w + " coefficients", TOL_VAL);
            // 19 = n' + m + p + 1 with n' = 7 + 7 = 14 periodic functions after refinement, m = 2, p = 2.
            if (0 == i && 1 == mul)
                eq(bk.knots().size(), (size_t)19, w + " number of stored knots");
        }
}

// KnotVector elements read like setPeriodic: mode="uniform" with csize = n+m gives the clamped conversion (6 for p=2, N=4; 7 for p=3,
// N=4), a periodic knot list the stretched knots of its description, base64 float64 lists the same in both spellings of the format.  A
// csize that is too small, degree 0 and a seam off by more than the tolerance (list and base64) are refused with the vector unchanged;
// the same bad list without periodic="1" is read as given.
TEST(kv_xml)
{
    const PeriodDesc c2 = caseC2u(2, 4), c3 = caseC3n();
    std::vector<real_t> t = stretchedKnots(c3), bad = stretchedKnots(c2);
    bad[0] = real_t(-0.45);
    const std::string head = "<KnotVector degree=\"2\" periodic=\"1\" format=\"", tail = "</KnotVector>";
    const std::string uni = "<KnotVector degree=\"2\" mode=\"uniform\" csize=\"6\" periodic=\"1\">" + tail;
    // Accepted rows: uniform p=2 and p=3 (clamped conversions), an ascii list, and base64 in both spellings of the format.
    const std::string rows[] = {uni, "<KnotVector degree=\"3\" mode=\"uniform\" csize=\"7\" periodic=\"1\">" + tail,
                                kvListXml(stretchedKnots(c2), 2, true),
                                head + "b64float64\">" + Base64::Encode(std::vector<double>(t.begin(), t.end())) + tail,
                                head + "B64Float64\">" + Base64::Encode(std::vector<double>(t.begin(), t.end())) + tail};
    const PeriodDesc expected[] = {caseC1k(2, 4), caseC1k(3, 4), c2, c3, c3};
    for (index_t i = 0; i != 5; ++i)
    {
        KV kv;
        kvFromXml(rows[i], kv);
        checkKv(kv, expected[i], "row " + std::to_string(i));
    }
    // Refused rows: csize 3 is too small for a periodic space of degree 2; degree 0; a list whose first ghost knot is off by .05
    // (bad[0] = -.45 against -.5); a base64 list whose first knot is off by .25.
    t[0] += real_t(.25);
    const std::string refused[] = {"<KnotVector degree=\"2\" mode=\"uniform\" csize=\"3\" periodic=\"1\">" + tail,
                                   "<KnotVector degree=\"0\" periodic=\"1\">0 0.5 1" + tail, kvListXml(bad, 2, true),
                                   head + "b64float64\">" + Base64::Encode(std::vector<double>(t.begin(), t.end())) + tail};
    for (index_t i = 0; i != 4; ++i)
    {
        KV kv = convertKV(c3);
        refuse(kv, [&](KV & k) { kvFromXml(refused[i], k); }, "refused row " + std::to_string(i));
    }
    // Without the periodic flag the same bad list is an ordinary knot vector and is read as given.
    KV plain;
    kvFromXml(kvListXml(bad, 2, false), plain);
    eq(plain.isPeriodic(), false, "bad seam without the flag");
    checkKnots(knotsOf(plain), bad, 1, "bad seam without the flag, knots");
}



// greville in all its forms equals the one of the raw stretched vector (the non-periodic code path) and leaves the periodic vector as it was.
// Without clamping, entry k is the mean of the knots t[k+1..k+p] of the stretched vector.
TEST(kv_greville)
{
    const PeriodDesc cases[] = {caseC2u(2, 4), caseC3n()};
    for (index_t i = 0; i != 2; ++i)
    {
        const PeriodDesc & d = cases[i];
        const KV per = convertKV(d), twin = stretchedKV(d);
        gsMatrix<real_t> g1, t1, g0, t0;
        per.greville_into(g1, true);  twin.greville_into(t1, true);
        per.greville_into(g0, false); twin.greville_into(t0, false);
        eq(per.greville().cols(), d.n() + d.m(), d.tag + " number of points");
        checkMatClose(per.greville(), twin.greville(), d.tag + " greville()");
        checkMatClose(g1, t1, d.tag + " greville_into(true)");
        checkMatClose(g0, t0, d.tag + " greville_into(false)");
        // Reference independent of the class: the mean of the p knots after the first, computed from the description's knots.  The
        // breakpoints are simple, so no coinciding points are shifted apart.
        const std::vector<real_t> t = stretchedKnots(d);
        gsMatrix<real_t> e(1, d.n() + d.m());
        for (index_t k = 0; k != d.n() + d.m(); ++k)
        {
            real_t sum = 0;
            for (index_t j = 1; j <= d.p; ++j) sum += t[k + j];
            e(0, k) = sum / d.p;
        }
        checkMatClose(g0, e, d.tag + " unclamped points are knot means");
        for (index_t k = 0; k != d.n() + d.m(); ++k)
            checkNear(per.grevilleOf(k), twin.grevilleOf(k), d.scale(), d.tag + " grevilleOf " + std::to_string(k));
        checkKv(per, d, d.tag + " after greville");
    }
}

// init* resets the flag and m, giving the vector of a fresh one; raw constructors are not periodic; 6 quadratic functions on [0,1] have
// n = 6 and period 1.
TEST(kv_flag_reset)
{
    // The six init overloads (uniform, clamped, graded; each with and without explicit ends).
    std::vector<KOp> inits;
    inits.push_back([](KV & k) { k.initUniform(real_t(0), real_t(1), 3u, 3u, 1u, (short_t)2); });
    inits.push_back([](KV & k) { k.initUniform(5u, 3u, 1u, (short_t)2); });
    inits.push_back([](KV & k) { k.initClamped(2, 4u, 1u); });
    inits.push_back([](KV & k) { k.initClamped(real_t(0), real_t(1), 2, 3u, 1u); });
    inits.push_back([](KV & k) { k.initGraded(5u, 2, real_t(0.5), 1u); });
    inits.push_back([](KV & k) { k.initGraded(real_t(0), real_t(1), 3u, 2, real_t(0.5), 1u); });
    for (size_t i = 0; i != inits.size(); ++i)
    {
        KV kv = convertKV(caseC3n()), ref;
        inits[i](kv);
        inits[i](ref);
        const std::string w = "init " + std::to_string(i);
        eq(kv.isPeriodic(), false, w + " flag");
        eq(kv.numCrossingFunctions(), 0, w + " crossing functions");
        // Exact comparison: both vectors come from the same init call with the same arguments.
        eq(kv == ref, true, w + " equals a fresh vector");
    }
    // Constructors from raw knots and the default constructor never set the periodic state.
    const KV fromKnots(knotsOf(convertKV(caseC3n())), 2), empty;
    eq(fromKnots.isPeriodic() || empty.isPeriodic() || fromKnots.numCrossingFunctions() != 0, false, "raw constructors");
    const KV c6 = c6Knots();
    eq(c6.isPeriodic(), false, "c6 flag");
    eq(c6.periodicSize(), 6, "c6 periodic size");
    checkNear(c6.period(), 1, 1, "c6 period");
}

// Copy, assignment, clone, move and swap carry the periodic data, and
// operator== compares the flag.
TEST(kv_value_semantics)
{
    const PeriodDesc d = caseC3n();
    const KV src = convertKV(d), raw = stretchedKV(d);   // equal knots, different flag
    // One object per way of transferring src: copy construction, copy assignment, clone, move construction, move assignment and swap;
    // the targets of assignment and swap start as the non-periodic c6 vector, so a missed transfer of the periodic data shows.
    const KV copy(src);
    KV assigned = c6Knots(), s1 = convertKV(d), s2 = convertKV(d), p = convertKV(d), q = c6Knots();
    assigned = src;
    const memory::unique_ptr<KV> cloned(src.clone());
    const KV moved(give(s1));
    KV moveAssigned = c6Knots();
    moveAssigned = give(s2);
    p.swap(q);
    checkKv(copy, d, "copy constructor");
    checkKv(assigned, d, "copy assignment");
    checkKv(*cloned, d, "clone");
    checkKv(moved, d, "move constructor");
    checkKv(moveAssigned, d, "move assignment");
    checkKv(q, d, "swap");
    // operator== compares the periodic flag as well as the knots: src and raw have equal knots but differ in the flag.
    eq(p == c6Knots() && !p.isPeriodic(), true, "swap hands over the non-periodic vector");
    eq(copy == src && assigned == src && *cloned == src && moved == moveAssigned, true, "copies compare equal");
    eq(src == raw, false, "periodic vector equals the raw vector");
    eq(src != raw, true, "operator!= compares the flag");
}

}
