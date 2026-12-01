/** @file gsPeriodicBSplineBasis_test.cpp

    @brief Public behaviour of one-dimensional periodic B-spline bases: construction, evaluation, supports, refused boundary
    operations, refinement and degree changes, internals (ghost knots, trueSize, twin, coefficient helpers) and coefficient
    transfers.  Expected values come from period descriptions and non-periodic reference bases (gsPeriodicTestUtils.h).

    Author(s): Hugo Verhelst

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
**/

#include "gismo_unittest.h"
#include "gsPeriodicTestUtils.h"

using namespace gismo::periodic_test;

SUITE(gsPeriodicBSplineBasis_test)
{

namespace {

typedef std::function<void(Basis &)> Op;
typedef const PeriodDesc &           PD;

/// b is the periodic basis of d: n functions, m crossing functions, degree and
/// stretched knots of d.  False if the sizes are off, so callers skip the values.
bool checkBasis(const Basis & b, PD d, const std::string & w)
{
    eq(b.isPeriodic(), true, w + " periodic");
    eq(b.size(), d.n(), w + " size");
    eq(b.numCrossingFunctions(), d.m(), w + " crossing functions");
    eq(b.degree(), d.p, w + " degree");
    checkKnots(knotsOf(b.knots()), stretchedKnots(d), d.scale(), w + " knots");
    return b.isPeriodic() && b.size() == d.n();
}

/// Contract of a periodic basis of d: sizes, knots, values and derivatives of
/// orders 1..max(2,p) against folded R1 (denseEval also checks that the active
/// functions are distinct and in range), numActive, trueSize and domain.
void checkContract(const Basis & b, PD d, const std::string & w)
{
    if (!checkBasis(b, d, w)) return;
    for (index_t k = 0; k <= (std::max)(2, (int)d.p); ++k) checkBasisVsR1(b, d, w, k);
    eq(b.numActive(), d.p + 1, w + " numActive");
    eq(b.trueSize(), d.n() + d.m(), w + " trueSize");
    checkNear(b.domainStart(), d.a, d.scale(), w + " domain start");
    checkNear(b.domainEnd(), d.b, d.scale(), w + " domain end");
}

/// A basis row: convert d, apply op, expect the periodic basis of dp (sizes,
/// stretched knots and values) or, for the refused rows, a refusal that
/// leaves the basis unchanged.
struct Row
{
    PeriodDesc d;
    std::string label;
    Op op;
    PeriodDesc dp;
    bool refused;
    Row(PD d0, const std::string & l, const Op & o, PD dp0) : d(d0), label(l), op(o), dp(dp0), refused(false) {}
    Row(PD d0, const std::string & l, const Op & o) : d(d0), label(l), op(o), dp(d0), refused(true) {}
};

void runRow(const Row & r)
{
    const std::string w = r.d.tag + " " + r.label;
    Basis b = convert(r.d);
    if (!checkBasis(b, r.d, w + " before")) return;
    if (r.refused) return refuse(b, r.op, w);
    try { r.op(b); }
    catch (std::exception & e) { return fail(w + ": operation threw: " + e.what()); }
    if (!checkBasis(b, r.dp, w)) return;
    const gsMatrix<real_t> U = samplePoints(r.dp);
    checkMatClose(denseEval(b, U, r.dp.n(), 0, 0), r1Dense(r.dp, U), w + " values");
}

/// d with every reduced knot inserted.
PeriodDesc insertedAll(PeriodDesc d, const std::vector<real_t> & reduced)
{
    for (size_t i = 0; i != reduced.size(); ++i) d = opInsert(d, reduced[i]);
    return d;
}

/// T is dp.n() x d.n() and the curves of cn on d and of T*cn on dp coincide.
void checkTransfer(PD d, PD dp, const SpM & T, const std::string & w)
{
    eq(T.rows(), dp.n(), w + " rows");
    eq(T.cols(), d.n(), w + " columns");
    if (T.rows() != dp.n() || T.cols() != d.n()) return;
    const gsMatrix<real_t> cn = crvCoefs(d), cp = T * cn, U = samplePoints(dp);
    checkMatClose(curveRef(dp, cp, U), curveRef(d, cn, U), w + " curve");
}

/// A 3x3 identity as output matrix: a refused transfer must leave it as it was.
SpM identity3() { SpM T(3, 3); T.setIdentity(); return T; }

void checkIdentity3(const SpM & T, const std::string & w)
{
    // Tolerance 0: the output matrix must be untouched, not merely close to the identity.
    checkMatClose(gsMatrix<real_t>(T.toDense()), gsMatrix<real_t>::Identity(3, 3), w + " output kept", 0);
}

} // namespace

// Oracle anchors: the stretched-knot generator reproduces hand-computed knot lists, and folded R1 of the uniform quadratic case the
// hand-computed B-spline values (at u=1/8 the weights 1/8, 3/4, 1/8).
TEST(oracle_literals)
{
    struct Lit { PeriodDesc d; std::vector<real_t> t; };
    // Hand-written stretched knot lists of each description: the ghost knots are the period knots shifted by -L and +L.
    const Lit lits[] = {
        {caseC2u(2, 4), {-.5, -.25, 0, .25, .5, .75, 1, 1.25, 1.5}},
        {caseC3n(), {-1, -.5, 0, .5, 1.5, 2, 3, 3.5, 4, 4.5, 5.5}},
        {caseC4i(), {-2, -1, 0, 1, 1, 2, 3, 4, 5, 5}},
        {caseC4o(), {-2, -1, 0, 1, 2, 3, 3, 4, 5, 6, 7, 8}},
        {caseE2(), {-.25, -.25, 0, 0, .25, .25, .5, .5, .75, .75, 1, 1, 1.25, 1.25}},
        {caseC1k(2, 4, 4), {-1, 0, 0, 1, 2, 3, 4, 4, 5}},
        {mkDesc("seam multiplicity 2", 2, 0, 4, {0, 0, 1, 2, 3}), {-1, 0, 0, 1, 2, 3, 4, 4, 5}}};
    for (index_t i = 0; i != 7; ++i) checkKnots(stretchedKnots(lits[i].d), lits[i].t, lits[i].d.scale(), lits[i].d.tag);
    // E holds the four quadratic B-splines (rows) of the uniform N=4 space at u = 1/4 (a knot: values 1/2, 1/2) and at u = 1/8 and 7/8
    // (weights 1/8, 3/4, 1/8 of the three active functions).
    gsMatrix<real_t> U(1, 3), E(4, 3);
    U << 0.25, 0.125, 0.875;
    E << 0,    0.125, 0.75,
         0.5,  0.75,  0.125,
         0.5,  0.125, 0,
         0,    0,     0.125;
    checkMatClose(r1Dense(caseC2u(2, 4), U), E, "R1 of C2uP2N4");
}

// Every route to a periodic basis (conversion of stretched or clamped knots, flag and int overloads, from-scratch constructor, repeated
// setPeriodic) gives the contract of its description: sizes, ghost knots, values and derivatives, active functions, domain.
TEST(basis_periodic_contract)
{
    const std::vector<PeriodDesc> cs = constructibleCases(), c1c = uniformCases(true), c1k = c1kCases();
    // Conversion of the stretched knots, once and twice.
    for (size_t i = 0; i != cs.size(); ++i)
    {
        Basis twice = convert(cs[i]);
        twice.setPeriodic();
        checkContract(convert(cs[i]), cs[i], cs[i].tag + " setPeriodic");
        checkContract(twice, cs[i], cs[i].tag + " setPeriodic twice");
    }
    // From-scratch constructor: n-1 simple interior knots, i.e. n elements, on [0,1], degree p.
    for (size_t i = 0; i != c1c.size(); ++i)
        checkContract(Basis(0.0, 1.0, (unsigned)(c1c[i].n() - 1), (int)c1c[i].p, 1u, true), c1c[i], c1c[i].tag + " ctor");
    // The same constructor with interior multiplicity 2.
    checkContract(Basis(0.0, 1.0, 3u, 3, 2u, true), caseC1c(3, 4, 2), "C1cP3N4M2 ctor");
    // Conversion of clamped knots (m = 1).
    for (size_t i = 0; i != c1k.size(); ++i) checkContract(clampedConv(c1k[i]), c1k[i], c1k[i].tag + " clamped conversion");
    // Constructor taking the knot vector and the flag.
    checkContract(Basis(stretchedKV(caseC3n()), true), caseC3n(), "C3n flag constructor");
    // The int overload of setPeriodic (direction 0).
    Basis viaInt(stretchedKV(caseC2u(2, 4)));
    viaInt.setPeriodic(0);
    checkContract(viaInt, caseC2u(2, 4), "C2uP2N4 setPeriodic(0)");
}

// Constructor arguments and knot lists that cannot give a periodic basis are refused (basis unchanged); outside the domain every
// function is zero and the evaluation still returns a column per point.
TEST(basis_construction_refused)
{
    // n = 4 functions with degree 4: fewer than p+1 = 5.
    CHECK_THROW((void)Basis(0.0, 1.0, 3u, 4, 1u, true), std::runtime_error);
    // Interior multiplicity 3 exceeds the degree p = 2.
    CHECK_THROW((void)Basis(0.0, 1.0, 3u, 2, 3u, true), std::runtime_error);
    // Reversed interval.
    CHECK_THROW((void)Basis(real_t(1), real_t(0), 3u, 2, 1u, true), std::runtime_error);
    // Empty interval.
    CHECK_THROW((void)Basis(real_t(0), real_t(0), 3u, 2, 1u, true), std::runtime_error);
    // Control: the same arguments with valid data build the periodic basis of C1cP2N4.
    const Basis ok(real_t(0), real_t(1), 3u, 2, 1u, true);
    eq(ok.isPeriodic() && ok.size() == caseC1c(2, 4).n(), true, "valid arguments");
    // Knot lists that are no stretched knots of a periodic space (C3x: ghosts not translates by L; C5a: n < p+1).
    Basis c3x(KV(std::vector<real_t>{-1.5, -.5, 0, .5, 1.5, 2, 3, 3.5, 4, 4.5, 5.5}, 2)), c5a(stretchedKV(caseC5a()));
    refuse(c3x, [](Basis & x) { x.setPeriodic(); }, "C3x");
    refuse(c5a, [](Basis & x) { x.setPeriodic(); }, "C5a");
    // Points outside [0,1]: every function vanishes there.
    gsMatrix<real_t> u(1, 2), vals;
    u << -0.1, 1.1;
    convert(caseC2u(2, 4)).eval_into(u, vals);
    checkMatClose(vals, gsMatrix<real_t>::Zero(vals.rows(), vals.cols()), "values outside [0,1]");
}

// The anchors of a periodic basis on [0.1,0.7] (n=5, p=3) lie in [a,b) and are
// the Greville abscissae of the stretched knots folded into the domain.
TEST(basis_anchors_seam_in_domain)
{
    const Basis b(real_t(0.1), real_t(0.7), 4u, 3, 1u, true);
    const gsMatrix<real_t> A = b.anchors();
    eq(A.cols(), 5, "number of anchors");
    // Greville abscissae of the stretched knots: .1 + .12 (j-1) for function j; the first, -.02, lies left of a and folds to .58.
    const real_t e[] = {0.58, 0.1, 0.22, 0.34, 0.46};
    for (index_t j = 0; j != (std::min)((index_t)5, A.cols()); ++j)
    {
        gsMatrix<real_t> r;
        b.anchor_into(j, r);
        checkNear(A(0, j), e[j], 0.7, "anchor " + std::to_string(j));
        checkNear(r(0, 0), e[j], 0.7, "anchor_into " + std::to_string(j));
        eq(A(0, j) >= real_t(0.1) && A(0, j) < real_t(0.7), true, "anchor " + std::to_string(j) + " in [a,b)");
    }
}

// The single-function routines equal the row of folded R1, also across the seam.  Non-periodic regression: the first function of the
// clamped quadratic basis on [0,.25,.5,.75,1] is (1-4x)^2 on [0,.25] (value .36, derivative -4.8 at .1, zero at .9 and at the end).
TEST(basis_single_function_routines)
{
    const PeriodDesc d = caseC2u(2, 4);
    const Basis b = convert(d);
    const gsMatrix<real_t> U = samplePoints(d);
    // Reference rows: values and first two derivatives of every function from folded R1, orders 0, 1, 2.
    gsMatrix<real_t> ref[3], r;
    for (index_t k = 0; k != 3; ++k) ref[k] = r1Dense(d, U, k);
    for (index_t i = 0; i != d.n(); ++i)
    {
        const std::string w = "function " + std::to_string(i);
        b.evalSingle_into(i, U, r);
        checkMatClose(r, ref[0].row(i), w + " evalSingle");
        b.evalDerSingle_into(i, U, 1, r);
        checkMatClose(r, ref[1].row(i), w + " evalDerSingle", TOL_DER);
        b.derivSingle_into(i, U, r);
        checkMatClose(r, ref[1].row(i), w + " derivSingle", TOL_DER);
        b.deriv2Single_into(i, U, r);
        checkMatClose(r, ref[2].row(i), w + " deriv2Single", TOL_DER);
        b.evalAllDersSingle_into(i, U, 2, r);
        for (index_t k = 0; k != 3; ++k)
            checkMatClose(r.row(k), ref[k].row(i), w + " evalAllDersSingle order " + std::to_string(k), 0 == k ? TOL_VAL : TOL_DER);
    }
    // Non-periodic regression with hand values of f(x) = (1-4x)^2 on [0,.25]: f(.1) = .36 and f'(.1) = -8(1-4x) = -4.8; the function
    // is zero at .9 and at the end point 1.
    const Basis c6(c6Knots());
    gsMatrix<real_t> u(1, 3), e(1, 3), all, eAll(2, 3);
    u << 0.9, 0.1, 1.0;
    e << 0, -4.8, 0;
    eAll << 0, 0.36, 0,
            0, -4.8, 0;
    c6.evalDerSingle_into(0, u, 1, r);
    checkMatClose(r, e, "non-periodic evalDerSingle", TOL_DER);
    c6.evalAllDersSingle_into(0, u, 1, all);
    checkMatClose(all, eAll, "non-periodic evalAllDersSingle", TOL_DER);
}

// isActive, support, elementSupport_into and elementInSupportOf agree with folded R1: crossing functions (j < m) support the whole domain,
// the others the span of their stretched knots clipped to [a,b].
TEST(basis_supports)
{
    const PeriodDesc d = caseC2u(2, 4);
    const Basis b = convert(d), r1 = makeR1(d);
    const std::vector<real_t> t = stretchedKnots(d);
    // Sample points: the four element midpoints and points approaching b from the left by h/2^k (h = .25).
    std::vector<real_t> us;
    for (index_t i = 0; i != 4; ++i) us.push_back((i + 0.5) / 4);
    for (index_t k = 4; k <= 8; ++k) us.push_back(1 - 0.25 / real_t(1 << k));
    for (index_t j = 0; j != d.n(); ++j)
    {
        const std::string w = "function " + std::to_string(j);
        gsMatrix<real_t> e(1, 2);
        gsMatrix<index_t, 1, 2> es, esRef;
        // A crossing function has the hull [a,b] as support, i.e. the element range (0, 4) of all four elements; the others have
        // their knot span clipped to [a,b], with the element range taken from the reference basis.
        if (j < d.m())
        {
            e << d.a, d.b;
            esRef << 0, 4;
        }
        else
        {
            e << (std::max)(d.a, t[j]), (std::min)(d.b, t[j + d.p + 1]);
            r1.elementSupport_into(j, esRef);
        }
        checkMatClose(b.support(j), e, w + " support");
        b.elementSupport_into(j, es);
        eq(es(0, 0) == esRef(0, 0) && es(0, 1) == esRef(0, 1), true, w + " element support");
        const gsMatrix<real_t> el = b.elementInSupportOf(j);
        eq(r1Dense(d, pointMat(0.5 * (el(0, 0) + el(0, 1))))(j, 0) > TOL_KNOT, true, w + " element midpoint inside the support");
        // TOL_KNOT separates a zero function from the smallest positive sampled value of a function, about 7.6e-6 (half the square of
        // 2^-8, from the last sample point 1 - .25/2^8).
        for (size_t c = 0; c != us.size(); ++c)
        {
            gsVector<real_t> uv(1);
            uv << us[c];
            eq(b.isActive(j, uv), r1Dense(d, pointMat(us[c]))(j, 0) > TOL_KNOT, w + " isActive at " + std::to_string(us[c]));
        }
    }
}

// A periodic basis has no boundary: boundaryOffset, functionAtCorner, boundaryBasis and matchWith (either side periodic) throw; the
// non-periodic basis still matches with the five-argument matchWith.
TEST(basis_boundary_ops_refused)
{
    Basis b = convert(caseC2u(2, 4)), c6(c6Knots());
    const Basis c6b(c6Knots()), per = b;
    eq(b.allBoundary().size(), 0, "allBoundary");
    // Every boundary operation of the periodic basis throws and leaves it unchanged.
    refuse(b, [](Basis & x) { x.boundaryOffset(boundary::west, 0); }, "boundaryOffset west");
    refuse(b, [](Basis & x) { x.boundaryOffset(boundary::east, 0); }, "boundaryOffset east");
    refuse(b, [](Basis & x) { x.functionAtCorner(boxCorner(1)); }, "functionAtCorner 1");
    refuse(b, [](Basis & x) { x.functionAtCorner(boxCorner(2)); }, "functionAtCorner 2");
    refuse(b, [](Basis & x) { x.boundaryBasis(boundary::west); }, "boundaryBasis");
    boundaryInterface bi(patchSide(0, boundary::east), patchSide(1, boundary::west), static_cast<short_t>(1));
    gsMatrix<index_t> bt, bo;
    refuse(b, [&](Basis & x) { x.matchWith(bi, c6, bt, bo); }, "matchWith periodic this");
    refuse(c6, [&](Basis & x) { x.matchWith(bi, per, bt, bo); }, "matchWith periodic other");
    refuse(b, [&](Basis & x) { x.matchWith(bi, c6, bt, bo, 0); }, "matchWith five arguments");
    // Control: the five-argument matchWith between two clamped bases succeeds, so the refusals above come from the periodic side.
    c6.matchWith(bi, c6b, bt, bo, 0);
}

// twin(i) pairs the crossing functions among the n+m stored ones; perCoefs overwrites ghost rows with their twins, expandCoefs appends
// them to n reduced rows, trimCoefs drops them.
TEST(basis_twin_and_coefs_helpers)
{
    const PeriodDesc d = caseC2u(2, 4);
    const Basis b = convert(d);
    const index_t n = d.n(), m = d.m();
    // Twin pairs: crossing function i < m pairs with i + n, the ghost i >= n with i - n, every other function with itself.
    for (index_t i = 0; i != n + m; ++i) eq(b.twin(i), i < m ? i + n : (i >= n ? i - n : i), "twin of " + std::to_string(i));
    eq(b.twin(b.size()), 0, "twin of size()");
    // Row r of `full` is (r+1, 10(r+1)), so every row is distinct; `ghosted` repeats the rows of the twins, `reduced` keeps n rows.
    gsMatrix<real_t> reduced(n, 2), ghosted(n + m, 2), full(n + m, 2);
    for (index_t r = 0; r != n + m; ++r)
    {
        full.row(r) << r + 1, 10 * (r + 1);
        ghosted.row(r) << (r % n) + 1, 10 * ((r % n) + 1);
        if (r < n) reduced.row(r) = full.row(r);
    }
    gsMatrix<real_t> expanded = reduced, trimmed = ghosted;
    b.expandCoefs(expanded);
    b.trimCoefs(trimmed);
    checkMatClose(b.perCoefs(full), ghosted, "perCoefs");
    checkMatClose(expanded, ghosted, "expandCoefs");
    checkMatClose(trimmed, reduced, "trimCoefs");
}

// Basis-level setPeriodic(false) only drops the flag: the knots stay the raw stretched knots (not clamped), the basis has n+m functions, and
// setPeriodic(true) restores the original periodic basis.
TEST(basis_unwrap_keeps_stretched_knots)
{
    const PeriodDesc cases[] = {caseC2u(2, 4), caseC3n(), caseE2()};
    for (index_t i = 0; i != 3; ++i)
    {
        const PeriodDesc & d = cases[i];
        const Basis orig = convert(d);
        Basis b(orig);
        b.setPeriodic(false);
        eq(b.isPeriodic(), false, d.tag + " unwrapped flag");
        eq(b.size(), d.n() + d.m(), d.tag + " unwrapped size");
        eq(b.knots().isOpen(), false, d.tag + " unwrapped is not clamped");
        checkKnots(knotsOf(b.knots()), stretchedKnots(d), d.scale(), d.tag + " unwrapped knots");
        b.setPeriodic(true);
        // Exact comparison: the round trip regenerates the knots from the unchanged period part.
        eq(sameState(b, orig), true, d.tag + " round trip restores the basis");
    }
}

// Each refinement or degree operation gives the periodic basis of the expected description (sizes, ghost knots, values against folded R1);
// seam knots, far knots, multiplicity above p+1 and operations leaving no valid periodic space throw and leave the basis unchanged.  Also: hand-computed
// ghost knots after inserting .25 (insertKnot and direct knot edit); reverse() reflects domain and functions: function j at u is R1 function (m-1-j)
// mod n at a+b-u, and equals the R1 functions of the reversed description.
TEST(refine_table)
{
    const PeriodDesc u = caseC2u(2, 4), n3 = caseC3n(), i4 = caseC4i(), o4 = caseC4o(), e2 = caseE2(), u8 = caseC2u(2, 8);
    std::vector<Row> v;
    // Accepted rows: each operation against the description that the algebra of gsPeriodicTestUtils.h gives for the result.
    v.push_back(Row(u, "uniformRefine", [](Basis & b) { b.uniformRefine(1, 1); }, opUniformRefine(u, 1, 1)));
    v.push_back(Row(u, "uniformRefine mul 2", [](Basis & b) { b.uniformRefine(1, 2); }, opUniformRefine(u, 1, 2)));
    v.push_back(Row(n3, "uniformRefine", [](Basis & b) { b.uniformRefine(1, 1); }, opUniformRefine(n3, 1, 1)));
    v.push_back(Row(i4, "uniformRefine", [](Basis & b) { b.uniformRefine(1, 1); }, opUniformRefine(i4, 1, 1)));
    // insertKnot: interior, in the left and right window of ghost knots, from below a and above b (wrapped).
    const real_t kn[][2] = {{2.5, 2.5}, {.25, .25}, {3.75, 3.75}, {-3.75, .25}, {4.25, .25}};
    for (index_t i = 0; i != 5; ++i)
    {
        const real_t x = kn[i][0];
        v.push_back(Row(n3, "insertKnot " + std::to_string(x), [=](Basis & b) { b.insertKnot(x); }, opInsert(n3, kn[i][1])));
    }
    v.push_back(Row(o4, "insertKnot 3.5", [](Basis & b) { b.insertKnot(3.5); }, opInsert(o4, 3.5)));
    v.push_back(Row(n3, "insertKnots", [](Basis & b) { b.insertKnots(std::vector<std::vector<real_t> >(1, std::vector<real_t>{0.25, 2.5})); },
                    opInsert(opInsert(n3, 0.25), 2.5)));
    v.push_back(Row(n3, "refineElements", [](Basis & b) { b.refineElements(std::vector<index_t>(1, 0)); }, opInsert(n3, 0.25)));
    v.push_back(Row(n3, "knots().insert", [](Basis & b) { b.knots().insert(0.25); }, opInsert(n3, 0.25)));
    v.push_back(Row(n3, "removeKnot 2", [](Basis & b) { b.removeKnot(2.0); }, opRemove(n3, 2.0)));
    v.push_back(Row(n3, "removeKnot .5", [](Basis & b) { b.removeKnot(0.5); }, opRemove(n3, 0.5)));
    v.push_back(Row(i4, "removeKnot 1", [](Basis & b) { b.removeKnot(1.0); }, opRemove(i4, 1.0)));
    v.push_back(Row(u, "degreeElevate", [](Basis & b) { b.degreeElevate((short_t)1); }, opDegreeElevate(u, 1)));
    v.push_back(Row(n3, "degreeElevate", [](Basis & b) { b.degreeElevate((short_t)1); }, opDegreeElevate(n3, 1)));
    v.push_back(Row(u, "degreeIncrease", [](Basis & b) { b.degreeIncrease((short_t)1); }, opDegreeIncrease(u, 1)));
    v.push_back(Row(e2, "degreeReduce", [](Basis & b) { b.degreeReduce((short_t)1); }, opDegreeReduce(e2, 1)));
    v.push_back(Row(u, "degreeDecrease", [](Basis & b) { b.degreeDecrease((short_t)1); }, opDegreeDecrease(u, 1)));
    v.push_back(Row(e2, "elevateContinuity", [](Basis & b) { b.elevateContinuity(1); }, opElevateContinuity(e2, 1)));
    v.push_back(Row(u, "reduceContinuity", [](Basis & b) { b.reduceContinuity(1); }, opReduceContinuity(u, 1)));
    v.push_back(Row(u8, "uniformCoarsen", [](Basis & b) { b.uniformCoarsen(1); }, opCoarsen(u8)));
    // Refusals: seam knots, far knots, multiplicity above p+1, ...
    const real_t seam[] = {0, 4, -4, 8, -4.5, 8.5};
    for (index_t i = 0; i != 6; ++i)
    {
        const real_t x = seam[i];
        v.push_back(Row(n3, "refused insertKnot " + std::to_string(x), [=](Basis & b) { b.insertKnot(x); }));
    }
    const PeriodDesc u3 = caseC2u(3, 4), u1 = caseC2u(1, 4);
    const Basis other = convert(u1);
    v.push_back(Row(n3, "refused insertKnot 2 x3", [](Basis & b) { b.insertKnot(2.0, 3); }));
    v.push_back(Row(n3, "refused removeKnot 0", [](Basis & b) { b.removeKnot(0.0); }));
    v.push_back(Row(e2, "refused removeKnot 0", [](Basis & b) { b.removeKnot(0.0); }));
    v.push_back(Row(u3, "refused removeKnot .25", [](Basis & b) { b.removeKnot(0.25); }));
    v.push_back(Row(u3, "refused degreeIncrease", [](Basis & b) { b.degreeIncrease((short_t)1); }));
    v.push_back(Row(u, "refused degreeReduce", [](Basis & b) { b.degreeReduce((short_t)1); }));
    v.push_back(Row(u1, "refused degreeDecrease", [](Basis & b) { b.degreeDecrease((short_t)1); }));
    v.push_back(Row(u, "refused elevateContinuity", [](Basis & b) { b.elevateContinuity(1); }));
    v.push_back(Row(u, "refused uniformCoarsen", [](Basis & b) { b.uniformCoarsen(1); }));
    v.push_back(Row(u, "refused refine_k with another degree", [other](Basis & b) { b.refine_k(other, 1); }));
    for (size_t i = 0; i != v.size(); ++i) runRow(v[i]);
    // Ghost knots of C3n after inserting .25, written out by hand (period 4: the knot .25 reappears as 4.25 on the right and the
    // left ghosts -1, -.5 are unchanged); insertKnot and a direct edit of the knot vector must give the same list.
    const PeriodDesc d = caseC3n(), dp = opInsert(d, 0.25);
    const std::vector<real_t> expected = {-1, -.5, 0, .25, .5, 1.5, 2, 3, 3.5, 4, 4.25, 4.5};
    Basis a = convert(d), b = convert(d);
    a.insertKnot(0.25);
    b.knots().insert(0.25);
    eq(a.numCrossingFunctions() == dp.m() && b.numCrossingFunctions() == dp.m(), true, "crossing functions after insertion");
    checkKnots(knotsOf(a.knots()), expected, d.scale(), "insertKnot");
    checkKnots(knotsOf(b.knots()), expected, d.scale(), "knots().insert");
    // reverse(): the domain is kept, function j at u equals R1 function (m-1-j) mod n at a+b-u, and the values equal those of the
    // reversed description.
    const PeriodDesc cases[] = {caseC3n(), caseC2u(2, 4)};
    for (index_t i = 0; i != 2; ++i)
    {
        const PeriodDesc & c = cases[i], dr = opReverse(c);
        Basis r = convert(c);
        r.reverse();
        if (!checkBasis(r, dr, c.tag + " reversed")) continue;
        checkNear(r.domainStart(), c.a, c.scale(), c.tag + " domain start");
        checkNear(r.domainEnd(), c.b, c.scale(), c.tag + " domain end");
        const gsMatrix<real_t> U = samplePoints(c);
        gsMatrix<real_t> Ur = U, expectedValues(c.n(), U.cols());
        for (index_t k = 0; k != U.cols(); ++k) Ur(0, k) = c.a + c.b - U(0, k);
        const gsMatrix<real_t> got = denseEval(r, U, c.n(), 0, 0), ref = r1Dense(c, Ur);
        for (index_t j = 0; j != c.n(); ++j) expectedValues.row(j) = ref.row(floorMod(c.m() - 1 - j, c.n()));
        checkMatClose(got, expectedValues, c.tag + " reflected values");
        checkMatClose(got, r1Dense(dr, U), c.tag + " values of the reversed description");
    }
}

// refine_withTransfer and refine_withCoefs with explicit knot lists (inside, wrapped, repeated, beyond the ghost window), uniformRefine_withCoefs
// (also multiplicity 2), uniformRefine_withTransfer and uniformCoarsen_withTransfer give the basis of the expected description, and the
// transfers and coefficients describe the curve of the old basis.
TEST(transfer_refine_explicit)
{
    // Columns: description, inserted knots, the same knots reduced into [a,b) (what the expected description inserts).
    struct Entry { PeriodDesc d; std::vector<real_t> v, reduced; };
    const Entry rows[] = {
        {caseC3n(), {0.25, 2.5, 4.25}, {.25, 2.5, .25}},      {caseC4i(), {-3.5, 0.5, 2.5}, {.5, .5, 2.5}},
        {caseC4o(), {1.5, 2.5, 3, 7.5}, {1.5, 2.5, 3, 1.5}}, {caseE2(), {0.125, 1.375}, {.125, .375}},
        {caseC2u(3, 4), {0.125, 1.625}, {.125, .625}},        {caseC2u(5, 8), {-0.4375, 0.0625}, {.5625, .0625}}};
    for (index_t i = 0; i != 6; ++i)
    {
        const PeriodDesc & d = rows[i].d, dp = insertedAll(d, rows[i].reduced);
        const std::string w = d.tag + " refine_with";
        Basis bt = convert(d), bc = convert(d);
        SpM T;
        bt.refine_withTransfer(T, rows[i].v);
        checkBasis(bt, dp, w + "Transfer");
        checkTransfer(d, dp, T, w + "Transfer");
        const gsMatrix<real_t> cn = crvCoefs(d), U = samplePoints(dp);
        gsMatrix<real_t> c = cn;
        bc.refine_withCoefs(c, rows[i].v);
        checkBasis(bc, dp, w + "Coefs");
        eq(c.rows(), dp.n(), w + "Coefs rows");
        if (c.rows() == dp.n())
        {
            checkMatClose(curveRef(dp, c, U), curveRef(d, cn, U), w + "Coefs curve");
            checkMatClose(c, T * cn, w + " coefficients of both routes agree");
        }
    }
    // uniformRefine_withCoefs for a description and a knot multiplicity, against the refined description and the curve of the old basis.
    struct MulEntry { PeriodDesc d; index_t mul; };
    const MulEntry coefs[] = {{caseC3n(), 1}, {caseC2u(3, 4), 1}, {caseC3n(), 2}};
    for (index_t i = 0; i != 3; ++i)
    {
        const PeriodDesc & d = coefs[i].d, dp = opUniformRefine(d, 1, coefs[i].mul);
        const std::string w = d.tag + " uniformRefine_withCoefs x" + std::to_string(coefs[i].mul);
        Basis b = convert(d);
        const gsMatrix<real_t> cn = crvCoefs(d), U = samplePoints(dp);
        gsMatrix<real_t> c = cn;
        b.uniformRefine_withCoefs(c, 1, coefs[i].mul);
        checkBasis(b, dp, w);
        eq(c.rows(), dp.n(), w + " rows");
        if (c.rows() == dp.n()) checkMatClose(curveRef(dp, c, U), curveRef(d, cn, U), w + " curve");
    }
    // Refine/coarsen pair: the uniform refinement transfer of one description and the coarsening transfer of another, each checked
    // through the curve it must preserve.
    const PeriodDesc refined[] = {caseC4o(), caseC2u(5, 8)}, coarsened[] = {caseC2u(2, 8), caseC4o()};
    for (index_t i = 0; i != 2; ++i)
    {
        const PeriodDesc & d = refined[i], dp = opUniformRefine(d, 1, 1), & e = coarsened[i], dc = opCoarsen(e);
        Basis b = convert(d), c = convert(e);
        SpM T, Tc;
        b.uniformRefine_withTransfer(T, 1, 1);
        c.uniformCoarsen_withTransfer(Tc, 1);
        checkBasis(b, dp, d.tag + " uniformRefine_withTransfer");
        checkTransfer(d, dp, T, d.tag + " uniformRefine_withTransfer");
        checkBasis(c, dc, e.tag + " uniformCoarsen_withTransfer");
        eq(Tc.rows(), e.n(), e.tag + " coarsen transfer rows");
        eq(Tc.cols(), dc.n(), e.tag + " coarsen transfer columns");
        if (Tc.rows() == e.n() && Tc.cols() == dc.n())
        {
            const gsMatrix<real_t> cc = crvCoefs(dc), cf = Tc * cc, U = samplePoints(e);
            checkMatClose(curveRef(e, cf, U), curveRef(dc, cc, U), e.tag + " coarsen transfer curve");
        }
    }
}

// Refused transfers (seam knots and images, repeated knots, non-reduced coefficients, coarsening a coarse basis) throw, keep the basis and
// leave the output matrices untouched.
TEST(transfer_refused)
{
    const PeriodDesc d = caseC3n();
    // Per entry (period [0,4], p = 2): the seam knots 0 and 4; the seam translates -4 and 8; values more than a period away (10, -6);
    // three more copies of the knot 2, so the multiplicity 1+3 exceeds p+1 = 3; an acceptable knot together with the seam (the call is
    // atomic: nothing is applied).
    const std::vector<std::vector<real_t> > bad = {{0}, {4}, {-4}, {8}, {10}, {-6}, {2, 2, 2}, {0.25, 4}};
    for (size_t i = 0; i != bad.size(); ++i)
    {
        Basis b = convert(d);
        SpM T = identity3();
        refuse(b, [&](Basis & y) { y.refine_withTransfer(T, bad[i]); }, "refine_withTransfer " + std::to_string(i));
        checkIdentity3(T, "refine_withTransfer " + std::to_string(i));
    }
    // refine_withCoefs: i = 0 passes n+m rows instead of the n reduced ones, i = 1 a valid reduced matrix with the seam knot 0.
    for (index_t i = 0; i != 2; ++i)
    {
        Basis b = convert(d);
        const std::vector<real_t> v(1, i ? real_t(0) : real_t(0.25));
        gsMatrix<real_t> c = i ? crvCoefs(d) : expandRows(crvCoefs(d), d.n(), d.m());
        const gsMatrix<real_t> c0 = c;
        refuse(b, [&](Basis & y) { y.refine_withCoefs(c, v); }, "refine_withCoefs " + std::to_string(i));
        // Tolerance 0: a refused call must not write the coefficient matrix.
        checkMatClose(c, c0, "refine_withCoefs " + std::to_string(i) + " coefficients kept", 0);
    }
    Basis b = convert(caseC2u(2, 4));
    SpM T = identity3();
    refuse(b, [&](Basis & y) { y.uniformCoarsen_withTransfer(T, 1); }, "uniformCoarsen_withTransfer");
    checkIdentity3(T, "uniformCoarsen_withTransfer");
}

// A knot 1e-15 from the seam, p = 2 on [0,1]: the coefficient-free uniform refinement and coarsening accept its span, those with a
// transfer matrix refuse the midpoint. A refusal leaves the univariate basis, every direction of a tensor basis and the transfer unchanged.
TEST(near_seam_transfer_refused)
{
    const std::vector<std::vector<real_t> > near = {{0, 0, 0, 1e-15, 0.5, 1, 1, 1}, {0, 0, 0, 0.5, 1 - 1e-15, 1, 1, 1}};
    for (size_t i = 0; i != near.size(); ++i)
    {
        const std::string w = "case " + std::to_string(i);
        KV kv(near[i], 2);
        kv.setPeriodic(true);
        SpM T = identity3();

        // Univariate. The period holds 4 knots (seam of multiplicity 2, two interior), so 4 functions; refinement adds the 3 midpoints.
        Basis b(kv);
        refuse(b, [&](Basis & y) { y.uniformRefine_withTransfer(T); }, w + " uniformRefine_withTransfer");
        b.uniformRefine();
        eq(b.size(), (index_t)7, w + " refined size");
        refuse(b, [&](Basis & y) { y.uniformCoarsen_withTransfer(T); }, w + " uniformCoarsen_withTransfer");
        b.uniformCoarsen();
        eq(b.size(), (index_t)4, w + " coarsened size");

        // Tensor basis with the near-seam direction first and second.
        for (index_t dir = 0; dir != 2; ++dir)
        {
            const std::string wd = w + " D" + std::to_string(dir);
            TB tb = 0 == dir ? TB(kv, npKnots()) : TB(npKnots(), kv);
            refuse(tb, [&](TB & y) { y.uniformRefine_withTransfer(T); }, wd + " tensor uniformRefine_withTransfer");
            tb.uniformRefine();
            refuse(tb, [&](TB & y) { y.uniformCoarsen_withTransfer(T); }, wd + " tensor uniformCoarsen_withTransfer");
        }
        checkIdentity3(T, w + " transfer kept");
    }
}

// The raw stretched knots of an unwrapped basis are not clamped. Refinement with coefficients or a transfer accepts knots in the domain
// [a,b] and refuses any knot outside it, so also the uniform refinement, which inserts a knot in every span; basis and coefficients are kept.
TEST(basis_unwrapped_refinement_range)
{
    const PeriodDesc cases[] = {caseC2u(2, 4), caseC3n(), caseE2()};
    for (index_t i = 0; i != 3; ++i)
    {
        const PeriodDesc & d = cases[i];
        Basis b = convert(d);
        b.setPeriodic(false);
        gsMatrix<real_t> c = expandRows(crvCoefs(d), d.n(), d.m());
        const gsMatrix<real_t> c0 = c;
        SpM T = identity3();
        refuse(b, [&](Basis & y) { y.uniformRefine_withCoefs(c); }, d.tag + " uniformRefine_withCoefs");
        refuse(b, [&](Basis & y) { y.uniformRefine_withTransfer(T); }, d.tag + " uniformRefine_withTransfer");
        const real_t outside[] = {d.a - d.L() / 64, d.b + d.L() / 64};
        for (index_t k = 0; k != 2; ++k)
        {
            const std::vector<real_t> v(1, outside[k]);
            refuse(b, [&](Basis & y) { y.refine_withCoefs(c, v); }, d.tag + " knot outside " + std::to_string(k));
        }
        // Tolerance 0: a refused call must not write the coefficient matrix.
        checkMatClose(c, c0, d.tag + " coefficients kept", 0);
        checkIdentity3(T, d.tag + " transfer kept");

        // A knot of the domain keeps the function.
        const gsMatrix<real_t> U = samplePoints(d), v0 = b.evalFunc(U, c);
        b.refine_withCoefs(c, std::vector<real_t>(1, d.a + d.L() / 64));
        eq(b.size(), d.n() + d.m() + 1, d.tag + " refined size");
        checkMatClose(b.evalFunc(U, c), v0, d.tag + " refined values");
    }
}

// On a non-dyadic period the value of a ghost knot reduced by one shift differs from its twin by round-off.  refine_withCoefs and
// refine_withTransfer insert the ghost value as its twin (the knots equal those of the twin insertion exactly and the transfer describes
// the same space as the regenerated basis); b+L, a-L and values within the seam tolerance are refused with the coefficients kept.
TEST(refine_ghost_twin)
{
    const PeriodDesc d = caseND();
    const std::vector<real_t> t = stretchedKnots(d);
    // The two left and two right ghost knots of caseND; each is inserted once as itself and once as its twin in [a,b).
    const index_t ghosts[] = {0, 1, d.n() + d.p + 1, d.n() + d.p + 2};
    for (index_t i = 0; i != 4; ++i)
    {
        const index_t g = ghosts[i];
        const real_t x = t[g], twin = d.s[floorMod(g - d.m(), d.n())];
        const PeriodDesc dp = opInsert(d, twin);
        const std::string w = "ND ghost t[" + std::to_string(g) + "]";
        Basis bg = convert(d), bt = convert(d), bw = convert(d);
        gsMatrix<real_t> cg = crvCoefs(d), ct = cg;
        bg.refine_withCoefs(cg, std::vector<real_t>(1, x));
        bt.refine_withCoefs(ct, std::vector<real_t>(1, twin));
        checkBasis(bg, dp, w + " refine_withCoefs");
        // Exact comparison: the ghost value is snapped onto the stored twin, so both runs insert the same number.
        eq(knotsOf(bg.knots()) == knotsOf(bt.knots()), true, w + " knots equal those of the twin insertion");
        checkMatClose(cg, ct, w + " coefficients equal those of the twin insertion", TOL_VAL);
        SpM T;
        bw.refine_withTransfer(T, std::vector<real_t>(1, x));
        checkBasis(bw, dp, w + " refine_withTransfer");
        checkTransfer(d, dp, T, w + " refine_withTransfer");
    }
    // tol is the seam tolerance; tol/2 lies within it, so a value that close to a or b counts as the seam and is refused, like b+L and a-L.
    const real_t tol = 100 * math::limits::epsilon() * d.scale();
    const real_t bad[] = {d.b + d.L(), d.a - d.L(), d.a + tol / 2, d.b + tol / 2};
    for (index_t i = 0; i != 4; ++i)
    {
        Basis b = convert(d);
        gsMatrix<real_t> c = crvCoefs(d);
        const gsMatrix<real_t> c0 = c;
        const std::vector<real_t> v(1, bad[i]);
        refuse(b, [&](Basis & y) { y.refine_withCoefs(c, v); }, "ND refine_withCoefs " + num(bad[i]));
        // Tolerance 0: a refused call must not write the coefficient matrix.
        checkMatClose(c, c0, "ND refine_withCoefs " + num(bad[i]) + " coefficients kept", 0);
        SpM T = identity3();
        refuse(b, [&](Basis & y) { y.refine_withTransfer(T, v); }, "ND refine_withTransfer " + num(bad[i]));
        checkIdentity3(T, "ND refine_withTransfer " + num(bad[i]));
    }
}

// Refining by boxes in a periodic direction takes the midpoints of the spans inside [a,b] only.  A box reaching past [a,b] is clipped
// to it: [-0.9, 1.9] refines uniformly (no knot of a ghost span is inserted or wrapped, so no near-twin knot appears) and [-0.2, 0.2]
// inserts only the midpoint .065 of the first span.
TEST(refine_boxes_periodic)
{
    const PeriodDesc d = caseBox052();
    // The two boxes; the expected results are the uniform refinement and the insertion of .065, the midpoint of the first span, which
    // is the smallest span .13 of the basis.  Halving it gives the smallest span .065 that the span check below allows.
    const real_t lo[] = {-0.9, -0.2}, hi[] = {1.9, 0.2};
    const PeriodDesc dps[] = {opUniformRefine(d, 1, 1), opInsert(d, real_t(0.065))};
    for (index_t i = 0; i != 2; ++i)
    {
        const PeriodDesc & dp = dps[i];
        const std::string w = d.tag + " box [" + num(lo[i]) + "," + num(hi[i]) + "]";
        Basis b = convert(d);
        const gsMatrix<real_t> cn = crvCoefs(d);
        gsMatrix<real_t> c = cn, boxes(1, 2);
        boxes << lo[i], hi[i];
        b.refine_withCoefs(c, boxes);
        if (!checkBasis(b, dp, w)) continue;
        const std::vector<real_t> u = b.knots().unique();
        real_t h = u.back() - u.front();
        for (size_t j = 1; j != u.size(); ++j) h = (std::min)(h, u[j] - u[j - 1]);
        eq(h >= real_t(0.065) - TOL_KNOT, true, w + " smallest unique span");
        const gsMatrix<real_t> U = samplePoints(dp);
        checkMatClose(curveRef(dp, c, U), curveRef(d, cn, U), w + " curve");
    }
}

// setPeriodic(dir) of a 1D basis accepts only direction 0 and throws for another, leaving the basis non-periodic.
TEST(basis_setPeriodic_direction)
{
    Basis b(stretchedKV(caseC2u(2, 4)));
    CHECK_THROW(b.setPeriodic(1), std::runtime_error);
    eq(b.isPeriodic(), false, "after the refused setPeriodic(1)");
    b.setPeriodic(0);
    eq(b.isPeriodic(), true, "setPeriodic(0)");
}

// A hierarchical basis is built from a non-periodic tensor basis but throws for one with a periodic direction.
TEST(thb_periodic_level_refused)
{
    const TB flat(npKnots(), npKnots());
    CHECK_THROW(gsTHBSplineBasis<2>(makeTB(caseC2u(2, 4), 0)), std::runtime_error);
    CHECK_THROW(gsTHBSplineBasis<2>(makeTB(caseC2u(2, 4), 1)), std::runtime_error);
    gsTHBSplineBasis<2> ok(flat);
    eq(ok.size(), flat.size(), "non-periodic level basis");
}

// The manual-levels constructor of a hierarchical basis refuses a periodic level basis in two and in one dimension, and builds a
// non-periodic one.
TEST(thb_manual_levels_periodic_refused)
{
    const TB flat(npKnots(), npKnots());
    CHECK_THROW(gsTHBSplineBasis<2>(makeTB(caseC2u(2, 4), 0), true), std::runtime_error);
    CHECK_THROW(gsTHBSplineBasis<2>(makeTB(caseC2u(2, 4), 1), true), std::runtime_error);
    CHECK_THROW(gsTHBSplineBasis<1>(convert(caseC2u(2, 4)), true), std::runtime_error);
    gsTHBSplineBasis<2> ok(flat, true);
    eq(ok.size(), flat.size(), "non-periodic manual level basis");
}

// addLevel refuses a periodic next level and leaves the hierarchy unchanged; a non-periodic next level with the same knots is
// accepted.  The first level is clamped on [a,b] of the period, whose end points are knots of the periodic level too.
TEST(thb_addLevel_periodic_refused)
{
    const PeriodDesc d = caseC2u(2, 4);
    const TB flat(KV(d.a, d.b, 0, d.p + 1), npKnots());
    gsTHBSplineBasis<2> thb(flat, true);
    const index_t sizeBefore = thb.size();
    CHECK_THROW(thb.addLevel(makeTB(d, 0)), std::runtime_error);
    eq(thb.size(), sizeBefore, "size after refused addLevel");

    // The refused level was not stored: the next accepted one becomes level 1.
    thb.addLevel(flat);
    eq(thb.tensorLevel(1).isPeriodic(), false, "level 1 after refused and accepted addLevel");
    eq(thb.tensorLevel(1).size(), flat.size(), "size of level 1");
}

// Every constructor of a tensor B-spline basis, and of a tensor geometry, throws for two periodic knot vectors or components; a
// pointer vector handed to the constructor is emptied, since the basis owns (and frees) its components; setPeriodic of the second
// direction is refused and leaves the basis unchanged.
TEST(tb_two_periodic_directions_refused)
{
    const PeriodDesc d = caseC2u(2, 4);
    // Routes taking knot vectors and component bases by value or pointer.
    CHECK_THROW((void)TB(convertKV(d), convertKV(d)), std::runtime_error);
    CHECK_THROW((void)TB(std::vector<KV>{convertKV(d), convertKV(d)}), std::runtime_error);
    CHECK_THROW((void)TB(new Basis(convertKV(d)), new Basis(convertKV(d))), std::runtime_error);

    // Pointer-vector routes: the basis owns its components, so a refused construction empties the vector it was given.
    std::vector<Basis*> bb{new Basis(convertKV(d)), new Basis(convertKV(d))};
    CHECK_THROW((void)TB(bb), std::runtime_error);
    eq(bb.size(), (size_t)0, "pointer vector emptied");

    std::vector<gsBasis<real_t>*> gb{new Basis(convertKV(d)), new Basis(convertKV(d))};
    CHECK_THROW((void)TB(gb), std::runtime_error);
    eq(gb.size(), (size_t)0, "gsBasis pointer vector emptied");

    TB tb = makeTB(d, 0);
    refuse(tb, [](TB & x) { x.setPeriodic(1); }, "setPeriodic(1) on a basis periodic in 0");

    CHECK_THROW((void)TG(convertKV(d), convertKV(d), gsMatrix<real_t>::Zero(d.n() * d.n(), 2)), std::runtime_error);
}

// A basis made periodic in both directions through its components prints without throwing and names the state, whereas
// periodicDirection() and the construction of a multi-basis from it throw.
TEST(tb_two_periodic_components_print_multibasis)
{
    const PeriodDesc d = caseC2u(2, 4);
    TB tb(stretchedKV(d), stretchedKV(d));
    tb.component(0).setPeriodic();
    tb.component(1).setPeriodic();
    std::ostringstream os;
    CHECK_THROW(tb.periodicDirection(), std::runtime_error);
    tb.print(os);
    CHECK(os.str().find("more than one direction") != std::string::npos);
    CHECK_THROW((void)gsMultiBasis<real_t>(tb), std::runtime_error);
}

}
