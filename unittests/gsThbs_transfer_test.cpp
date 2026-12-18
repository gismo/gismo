/** @file gsThbs_transfer_test.cpp

    @brief Tests the degree change of hierarchical (THB, HB, rational THB)
    geometries by quasi-interpolation, the slice of a THB geometry, and the
    coincident-site and non-finite-site checks of gsBasis::interpolateData.

    Exactness argument of the hierarchical tests: a quasi-interpolant that is
    a projector onto the target space reproduces a geometry that already lies
    in that space up to round-off. For THB and rational THB bases the
    hierarchical quasi-interpolant is such a projector (H. Speleers, C. Manni,
    "Effortless quasi-interpolation in hierarchical spaces", Numer. Math. 132
    (2016) 155-184). For HB bases the level-by-level scheme is a projector by
    the argument in the doxygen of gsQuasiInterpolate::localHBLevels, which is
    derived there and claims no literature reference. The tensor-product
    controls give their own argument in their comments. The reference is always
    a copy of the geometry taken before the transfer, never the smooth map the
    coefficients were sampled from.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): Hugo Verhelst
 **/

#include "gismo_unittest.h"

SUITE(gsThbs_transfer_test)
{
    // Basis sizes below follow one hand count: base mesh of 4x4 elements,
    // [0,1/2]^2 refined once; size = (level-0 tensor functions) - (level-0
    // functions with support inside [0,1/2]^2) + (level-1 functions with
    // support inside [0,1/2]^2), counted per direction and squared.

    // degreeElevate keeps the smoothness (the knot multiplicities grow with the
    // degree), so the elevated THB space contains the old one and the transfer
    // is a projection of a function that already lies in the target space.
    TEST(thb_degreeElevate_reproduces)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Identity plus a smooth bump, sampled by quasi-interpolation.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, map, coefs);
        gsTHBSpline<2,real_t> geo(basis, coefs);

        // Reference: the geometry itself, evaluated on a 50x50 grid.
        const gsTHBSpline<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        geo.degreeElevate();
        geo.eval_into(pts, v1);

        // The transfer really happened: degree 3 with doubled interior knots has
        // 10^2 - 4^2 + 8^2 = 148 functions (level-0 tensor count, minus the 4^2
        // inside [0,1/2]^2, plus the 8^2 level-1 ones inside it).
        CHECK_EQUAL(148, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the local solves (observed 3e-15 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // degreeReduce is the converse of degreeElevate (it removes the extra knot
    // multiplicity), so elevate-then-reduce returns to the original space, which
    // contains the geometry; the THB quasi-interpolant is a projector onto it.
    TEST(thb_elevateThenReduce_reproduces)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Smooth map sampled by quasi-interpolation into the original space.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, map, coefs);
        gsTHBSpline<2,real_t> geo(basis, coefs);

        // Reference: the geometry before the transfers, on a 50x50 grid.
        const gsTHBSpline<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Elevation: 10^2 - 4^2 + 8^2 = 148 functions of degree 3.
        geo.degreeElevate();
        CHECK_EQUAL(148, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));

        // Reduction: back to 6^2 - 2^2 + 4^2 = 48 functions of degree 2.
        geo.degreeReduce();
        CHECK_EQUAL(48, geo.basis().size());
        CHECK_EQUAL(2, geo.basis().degree(0));
        CHECK_EQUAL(2, geo.basis().degree(1));
        geo.eval_into(pts, v1);

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the two local solves (observed 2.6e-15 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // degreeIncrease raises the smoothness along with the degree, so the new
    // space in general does not contain the old geometry and the transfer is a
    // genuine quasi-interpolant: bounded but not exact. At degree 3 with C^2
    // (simple knots) the hierarchical anchors of two levels coincide, which
    // makes anchor collocation singular; interpolateData must refuse such sites.
    TEST(thb_degreeIncrease_bounded_collocationRefused)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Smooth map sampled by quasi-interpolation into the C^1 quadratic space.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, map, coefs);
        gsTHBSpline<2,real_t> geo(basis, coefs);

        // Reference: the geometry before the transfer, on a 50x50 grid.
        const gsTHBSpline<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Transfer: degree increase (C^1 quadratic to C^2 cubic), evaluated on the same grid.
        geo.degreeIncrease();
        geo.eval_into(pts, v1);

        // Size of the degree-3, C^2 hierarchical space on this mesh:
        // 7^2 - 2^2 + 4^2 = 61 (level-0 tensor count, minus the 2^2 level-0
        // functions inside [0,1/2]^2, plus the 4^2 level-1 ones inside it).
        CHECK_EQUAL(61, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));
        CHECK(geo.coefs().allFinite());

        // Bound: pointwise Euclidean deviation below 1e-2 of the diagonal D of
        // the geometry's bounding box. The deviation is the
        // quasi-interpolation error of the C^1 quadratic geometry in the C^2 cubic
        // space; measured 1.04e-2 against 1e-2 D = 1.41e-2 (D = 1.415).
        // std::max drops a NaN distance, so the bound below needs finite values.
        CHECK(v1.allFinite());
        const real_t D = (v0.rowwise().maxCoeff() - v0.rowwise().minCoeff()).norm();
        real_t maxDist = 0.0;
        for (index_t j = 0; j < v0.cols(); ++j)
            maxDist = (std::max)(maxDist, (v1.col(j) - v0.col(j)).norm());
        CHECK(maxDist <= 1e-2 * D);

        // Anchor collocation on the increased basis: evaluate the old geometry
        // at the anchors; the anchors contain coincident pairs between levels.
        const gsBasis<real_t> & b = geo.basis();
        gsMatrix<real_t> an = b.anchors(), vals;
        g0.eval_into(an, vals);
        // Guard against the throw coming from a size check instead of the
        // coincidence check: the data and sites must be consistent.
        CHECK_EQUAL(b.size(), an.cols());
        CHECK_EQUAL(an.cols(), vals.cols());
        CHECK_EQUAL(2, an.rows());
        // GISMO_ERROR throws std::runtime_error in every build type.
        CHECK_THROW(b.interpolateData(vals, an), std::runtime_error);
    }

    // The same exactness argument for the hierarchical B-spline basis without
    // truncation.
    TEST(hb_degreeElevate_reproduces)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once; no truncation.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t,false> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Smooth map sampled by the level-by-level HB quasi-interpolant.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, map, coefs);
        gsTHBSpline<2,real_t,false> geo(basis, coefs);

        // Reference: the geometry before the transfer, on a 50x50 grid.
        const gsTHBSpline<2,real_t,false> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Transfer: degree elevation by quasi-interpolation, evaluated on the same grid.
        geo.degreeElevate();
        geo.eval_into(pts, v1);

        // Same index sets as the THB basis: 10^2 - 4^2 + 8^2 = 148, degree 3.
        CHECK_EQUAL(148, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the local solves (observed 4.5e-15 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // degreeIncrease on the non-truncated basis: the cubic C^2 space does not
    // contain the quadratic C^1 geometry, so the transfer is bounded, not exact.
    TEST(hb_degreeIncrease_bounded)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once; no truncation.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t,false> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Smooth map sampled by the level-by-level HB quasi-interpolant.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, map, coefs);
        gsTHBSpline<2,real_t,false> geo(basis, coefs);

        // Reference: the geometry before the transfer, on a 50x50 grid.
        const gsTHBSpline<2,real_t,false> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Transfer: degree increase (C^1 quadratic to C^2 cubic), evaluated on the same grid.
        geo.degreeIncrease();
        geo.eval_into(pts, v1);

        // Degree-3, C^2 space: 7^2 - 2^2 + 4^2 = 61 functions.
        CHECK_EQUAL(61, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));
        CHECK(geo.coefs().allFinite());

        // Bound: pointwise Euclidean deviation below 1e-2 of the diagonal D of
        // the geometry's bounding box; measured 1.04e-2 against
        // 1e-2 D = 1.41e-2 (D = 1.415).
        CHECK(v1.allFinite());
        const real_t D = (v0.rowwise().maxCoeff() - v0.rowwise().minCoeff()).norm();
        real_t maxDist = 0.0;
        for (index_t j = 0; j < v0.cols(); ++j)
            maxDist = (std::max)(maxDist, (v1.col(j) - v0.col(j)).norm());
        CHECK(maxDist <= 1e-2 * D);
    }

    // Rational THB: the quasi-interpolant of the rational basis reproduces a
    // rational geometry lying in the elevated rational space (weights are
    // quasi-interpolated together with the weighted coefficients).
    TEST(rationalTHB_degreeElevate_reproduces)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Positive, non-constant weights in [1, 2].
        gsMatrix<real_t> w(basis.size(), 1);
        for (index_t i = 0; i < w.rows(); ++i)
            w(i,0) = 1.0 + 0.5 * (i % 3);
        gsRationalTHBSplineBasis<2,real_t> rb(basis.clone().release(), w);

        // Smooth map sampled by quasi-interpolation of the rational basis.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(rb, map, coefs);
        gsRationalTHBSpline<2,real_t> geo(rb, coefs);

        // Reference: the geometry before the transfer, on a 50x50 grid.
        const gsRationalTHBSpline<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Transfer: degree elevation by quasi-interpolation, evaluated on the same grid.
        geo.degreeElevate();
        geo.eval_into(pts, v1);

        // The rational basis shares the THB index sets: 148 functions, degree 3.
        CHECK_EQUAL(148, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the local solves for coefficients and weights (observed 6.9e-15).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // degreeElevate raises the knot multiplicity with the degree and
    // degreeDecrease lowers only the degree, so elevate-then-decrease lands in
    // a larger rational space that still contains the original geometry. The
    // source basis of the rational basis must follow the decreased degree,
    // otherwise the weights and the source basis disagree.
    TEST(rationalTHB_elevateThenDecrease_reproduces)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Positive, non-constant weights in [1, 2].
        gsMatrix<real_t> w(basis.size(), 1);
        for (index_t i = 0; i < w.rows(); ++i)
            w(i,0) = 1.0 + 0.5 * (i % 3);
        gsRationalTHBSplineBasis<2,real_t> rb(basis.clone().release(), w);

        // Smooth map sampled by quasi-interpolation of the rational basis.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(rb, map, coefs);
        gsRationalTHBSpline<2,real_t> geo(rb, coefs);

        // Reference: the geometry before the transfers, on a 50x50 grid.
        const gsRationalTHBSpline<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Elevation: 10^2 - 4^2 + 8^2 = 148 functions of degree 3.
        geo.degreeElevate();
        CHECK_EQUAL(148, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));

        // Decrease keeps the doubled knots: 9^2 - 4^2 + 8^2 = 129 functions of
        // degree 2, a space strictly larger than the original 48.
        geo.degreeDecrease();
        CHECK_EQUAL(129, geo.basis().size());
        CHECK_EQUAL(2, geo.basis().degree(0));
        CHECK_EQUAL(2, geo.basis().degree(1));
        geo.eval_into(pts, v1);

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the two local solves (observed 1.9e-15 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // degreeReduce of the rational THB geometry is the converse of
    // degreeElevate, so elevate-then-reduce returns to the original rational
    // space, which contains the geometry.
    TEST(rationalTHB_elevateThenReduce_reproduces)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Positive, non-constant weights in [1, 2].
        gsMatrix<real_t> w(basis.size(), 1);
        for (index_t i = 0; i < w.rows(); ++i)
            w(i,0) = 1.0 + 0.5 * (i % 3);
        gsRationalTHBSplineBasis<2,real_t> rb(basis.clone().release(), w);

        // Smooth map sampled by quasi-interpolation of the rational basis.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(rb, map, coefs);
        gsRationalTHBSpline<2,real_t> geo(rb, coefs);

        // Reference: the geometry before the transfers, on a 50x50 grid.
        const gsRationalTHBSpline<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Elevation: 10^2 - 4^2 + 8^2 = 148 functions of degree 3.
        geo.degreeElevate();
        CHECK_EQUAL(148, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));

        // Reduction: back to 6^2 - 2^2 + 4^2 = 48 functions of degree 2.
        geo.degreeReduce();
        CHECK_EQUAL(48, geo.basis().size());
        CHECK_EQUAL(2, geo.basis().degree(0));
        CHECK_EQUAL(2, geo.basis().degree(1));
        geo.eval_into(pts, v1);

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the two local solves (observed 7.2e-15 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // degreeIncrease of a rational THB geometry: the cubic C^2 space does not
    // contain the quadratic C^1 geometry, so the transfer is bounded, not
    // exact. The weights are chosen smooth (linear in the first anchor
    // coordinate): a degree increase raises the continuity, so rough weights
    // are not in the target space and are themselves changed (by up to 74 % of
    // their range for w_i = 1 + 0.5 (i % 3)), as the doxygen of the override
    // warns.
    TEST(rationalTHB_degreeIncrease_bounded)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        // Positive smooth weights w_i = 1 + 0.25 x_i in [1, 1.25], x_i the
        // first coordinate of the anchor of function i.
        const gsMatrix<real_t> anchors = basis.anchors();
        gsMatrix<real_t> w(basis.size(), 1);
        for (index_t i = 0; i < w.rows(); ++i)
            w(i,0) = 1.0 + 0.25 * anchors(0,i);
        gsRationalTHBSplineBasis<2,real_t> rb(basis.clone().release(), w);

        // Smooth map sampled by quasi-interpolation of the rational basis.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(rb, map, coefs);
        gsRationalTHBSpline<2,real_t> geo(rb, coefs);

        // Reference: the geometry before the transfer, on a 50x50 grid.
        const gsRationalTHBSpline<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Transfer: degree increase (C^1 quadratic to C^2 cubic), evaluated on the same grid.
        geo.degreeIncrease();
        geo.eval_into(pts, v1);

        // Degree-3, C^2 space: 7^2 - 2^2 + 4^2 = 61 functions.
        CHECK_EQUAL(61, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));
        CHECK(geo.coefs().allFinite());
        CHECK(geo.basis().weights().allFinite());

        // Bound: pointwise Euclidean deviation below 1e-2 of the diagonal D of
        // the geometry's bounding box, the bound of the non-rational THB and
        // HB tests (there 1.04e-2 against 1e-2 D = 1.41e-2); measured 1.24e-2
        // here.
        CHECK(v1.allFinite());
        const real_t D = (v0.rowwise().maxCoeff() - v0.rowwise().minCoeff()).norm();
        real_t maxDist = 0.0;
        for (index_t j = 0; j < v0.cols(); ++j)
            maxDist = (std::max)(maxDist, (v1.col(j) - v0.col(j)).norm());
        CHECK(maxDist <= 1e-2 * D);
    }

    // The slice of a THB geometry is a quasi-interpolant in the 1D slice
    // basis; the restriction of a 2D THB function to a line lies in that
    // space, so the slice reproduces the geometry on the line. The basis is
    // degree-increased first (cubic, simple knots): on the line y = 0.3 inside
    // the refined band the level-0 and level-1 cubic Greville points coincide
    // at x = 0.25, which makes anchor collocation of the slice singular, while
    // quasi-interpolation is unaffected.
    TEST(thb_slice_matchesGeometry)
    {
        // Degree 2, 4x4 elements, lower-left quarter refined once, then
        // degree-increased to the cubic C^2 space.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);
        basis.degreeIncrease();

        // Smooth map sampled by quasi-interpolation into the cubic space.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, map, coefs);
        gsTHBSpline<2,real_t> geo(basis, coefs);

        // Slice at fixed second parameter y = 0.3; the slice coordinate is x.
        gsTHBSpline<1,real_t> sl;
        geo.slice(1, 0.3, sl);

        // 50 points on the line, lifted to (t, 0.3) for the 2D geometry.
        gsMatrix<real_t> t = gsPointGrid(real_t(0), real_t(1), 50);
        gsMatrix<real_t> P(2, t.cols());
        P.row(0) = t.row(0);
        P.row(1).setConstant(0.3);
        gsMatrix<real_t> v0, v1;
        geo.eval_into(P, v0);
        sl.eval_into(t, v1);

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the 1D slice quasi-interpolant (observed 3.2e-15 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_EQUAL(v0.rows(), v1.rows());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // Control: tensor-product anchors are distinct, so interpolateData must not
    // throw, and interpolating the values of a geometry at its own anchors
    // (unisolvent collocation) returns that geometry.
    TEST(tensor_interpolateData_control)
    {
        // Degree 2, 4x4 elements, tensor-product basis without refinement.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);

        // Smooth map sampled by quasi-interpolation.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(tb, map, coefs);
        gsTensorBSpline<2,real_t> g(tb, coefs);

        // Collocate the geometry at its own anchors.
        gsMatrix<real_t> an = tb.anchors(), vals;
        g.eval_into(an, vals);
        gsGeometry<real_t>::uPtr h = tb.interpolateData(vals, an);

        // Compare the collocated geometry with g on a 50x50 grid.
        gsMatrix<real_t> supp = g.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g.eval_into(pts, v0);
        h->eval_into(pts, v1);

        // Exact in exact arithmetic (the collocation matrix is nonsingular and
        // g lies in the space); 1e-10 leaves several orders over the round-off of
        // the collocation solve (observed 4.4e-16 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }

    // A NaN coordinate in the sites is refused with an error rather than fed
    // to the coincidence check or the solver.
    TEST(interpolateData_nonFiniteSite_refused)
    {
        // Degree 2, 4x4 elements, tensor basis: its anchors are unisolvent, so
        // the only defect in the sites below is the injected NaN.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);

        // Anchors as sites with zero data; the first coordinate of the middle
        // anchor is replaced by NaN.
        gsMatrix<real_t> an = tb.anchors();
        gsMatrix<real_t> vals = gsMatrix<real_t>::Zero(1, tb.size());
        an(0, an.cols() / 2) = std::numeric_limits<real_t>::quiet_NaN();

        // The size checks below only rule out a size-check throw; they do not
        // prove the throw comes from the finiteness check.
        CHECK_EQUAL(tb.size(), an.cols());
        CHECK_EQUAL(tb.size(), vals.cols());
        CHECK_EQUAL(2, an.rows());
        CHECK_THROW(tb.interpolateData(vals, an), std::runtime_error);
    }

    // Tensor NURBS control for the shared gsRationalBasis::degreeDecrease:
    // elevation keeps the tensor space nested, so elevate-then-decrease returns
    // a rational space containing the original geometry. Its source basis must
    // follow the decreased degree.
    TEST(nurbs_elevateThenDecrease_reproduces)
    {
        // Degree 2, 4x4 elements, tensor-product basis without refinement.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);

        // Positive, non-constant weights in [1, 2].
        gsMatrix<real_t> w(tb.size(), 1);
        for (index_t i = 0; i < w.rows(); ++i)
            w(i,0) = 1.0 + 0.5 * (i % 3);
        gsTensorNurbsBasis<2,real_t> nb(tb.clone().release(), w);

        // Smooth map sampled by quasi-interpolation of the rational basis.
        gsFunctionExpr<real_t> map("x + 0.1*sin(pi*x)*sin(pi*y)",
                                   "y - 0.1*sin(pi*x)*sin(pi*y)", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(nb, map, coefs);
        gsTensorNurbs<2,real_t> geo(nb, coefs);

        // Reference: the geometry before the transfers, on a 50x50 grid.
        const gsTensorNurbs<2,real_t> g0 = geo;
        gsMatrix<real_t> supp = geo.basis().support();
        gsVector<real_t> lo = supp.col(0), up = supp.col(1);
        gsMatrix<real_t> pts = uniformPointGrid(lo, up, 2500);
        gsMatrix<real_t> v0, v1;
        g0.eval_into(pts, v0);

        // Elevation: 6^2 = 36 functions become 10^2 = 100 of degree 3.
        geo.degreeElevate();
        CHECK_EQUAL(100, geo.basis().size());
        CHECK_EQUAL(3, geo.basis().degree(0));
        CHECK_EQUAL(3, geo.basis().degree(1));

        // Decrease keeps the doubled knots: 9^2 = 81 functions of degree 2.
        geo.degreeDecrease();
        CHECK_EQUAL(81, geo.basis().size());
        CHECK_EQUAL(2, geo.basis().degree(0));
        CHECK_EQUAL(2, geo.basis().degree(1));
        geo.eval_into(pts, v1);

        // Exact in exact arithmetic; 1e-10 is several orders above the round-off
        // of the two transfers (observed 1.1e-15 here).
        CHECK_EQUAL(v0.cols(), v1.cols());
        CHECK_CLOSE(0.0, (v1 - v0).cwiseAbs().maxCoeff(), 1e-10);
    }
}
