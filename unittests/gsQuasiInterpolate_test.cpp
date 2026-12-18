/** @file gsQuasiInterpolate_test.cpp

    @brief Tests the quasi-interpolation schemes in gsQuasiInterpolate.

    Covered methods (each identified by a test-name prefix):
      * taylor_*      : localTaylor / Taylor / Taylor2D (Taylor QI). The
                        tensor-product Taylor QI Q_{p,p} reproduces every
                        spline in its tensor B-spline space (Lyche-Morken
                        Thm 8.5). Verified by exact polynomial reproduction
                        (order-<=2 regime, gsFunctionExpr) and by exact
                        reproduction of an arbitrary tensor B-spline geometry
                        in 2D/3D (needs mixed partials to order d*p, which
                        spline geometries provide but gsFunctionExpr does not).
      * intpl_*       : localIntpl  (local interpolation QI)
      * l2_*          : localL2     (local L2-projection QI)
      * schoenberg_*  : Schoenberg  (variation-diminishing, reproduces affine)
      * evalbased_*   : EvalBased   (evaluation-based, 1D)

    Run only the Taylor tests with:  ./unittests taylor_

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H. Verhelst
 **/

#include "gismo_unittest.h"

SUITE(gsQuasiInterpolate_test)
{
    // Reproduction is exact in exact arithmetic; the sampled-L2 metric
    // accumulates per-point roundoff (~1e-8 over the sample grid), so the
    // tolerance is set well below any genuine defect (stride/aliasing bugs
    // produce O(1e-1) errors).
    const real_t tol = 1e-6;

    // L2-type sampled error between two functions over the spline's domain.
    real_t sampleError(const gsFunction<real_t> & fun, const gsGeometry<real_t> & spl)
    {
        gsGridIterator<real_t,CUBE> pt(spl.support(), 15);
        real_t error = 0;
        for (; pt; ++pt)
            error += (fun.eval(*pt) - spl.eval(*pt)).squaredNorm();
        return math::sqrt(error);
    }

    // Build a geometry from coefs and measure its distance to fun.
    real_t errVsFun(const gsBasis<real_t> & basis, const gsFunction<real_t> & fun,
                    gsMatrix<real_t> & coefs)
    {
        gsGeometry<real_t>::uPtr geo = basis.makeGeometry(give(coefs));
        return sampleError(fun, *geo);
    }

    // Deterministic, varied control points (n x targetDim).
    gsMatrix<real_t> makeCoefs(index_t n, index_t targetDim)
    {
        gsMatrix<real_t> c(n, targetDim);
        for (index_t i = 0; i!=n; ++i)
            for (index_t j = 0; j!=targetDim; ++j)
                c(i,j) = std::sin(0.7*i + 1.3*j) + 0.15*i - 0.4*j;
        return c;
    }

    // ================================ Taylor ================================

    // 1D deg 2: reproduce constants, linears, quadratics (a gsBSplineBasis is a
    // gsTensorBSplineBasis<1>, exercising the d=1 path of localTaylor).
    TEST(taylor_reproduction_1D)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsBSplineBasis<real_t> basis(kv);

        gsFunctionExpr<real_t> f1("1",         1);
        gsFunctionExpr<real_t> f2("2*x - 1",   1);
        gsFunctionExpr<real_t> f3("x^2 - 3*x", 1);

        for (const gsFunctionExpr<real_t>* f : {&f1,&f2,&f3})
        {
            gsMatrix<real_t> coefs;
            gsQuasiInterpolate<real_t>::localTaylor(basis, *f, basis.degree(0), coefs);
            CHECK_CLOSE(0.0, errVsFun(basis, *f, coefs), tol);
        }
    }

    // 2D deg 1: reproduce the full bilinear space {1,x,y,x*y}. The mixed term
    // x*y (order-2 derivative) is exactly what the old aliased code and the
    // targetDim stride bug got wrong; here total order = 2, so an analytic
    // gsFunctionExpr can supply the needed derivatives. Scalar and vector.
    TEST(taylor_reproduction_2D_bilinear)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 2); // deg 1
        gsTensorBSplineBasis<2,real_t> basis(kv, kv);

        gsFunctionExpr<real_t> fxy  ("x*y", 2);
        gsFunctionExpr<real_t> ffull("1 - 2*x + 3*y + 4*x*y", 2);
        gsFunctionExpr<real_t> fvec ("x*y", "1 - x + 2*y - 3*x*y", 2);

        for (const gsFunctionExpr<real_t>* f : {&fxy,&ffull,&fvec})
        {
            gsMatrix<real_t> coefs;
            gsQuasiInterpolate<real_t>::localTaylor(basis, *f, basis.degree(0), coefs);
            CHECK_CLOSE(0.0, errVsFun(basis, *f, coefs), tol);
        }
    }

    // 2D deg 2: reproduce an arbitrary tensor B-spline (needs mixed partials up
    // to order 4, incl. the terms the old code aliased). Scalar and vector.
    TEST(taylor_reproduction_2D_spline)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 4, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> basis(kv, kv);

        for (index_t td : {1, 3})
        {
            gsMatrix<real_t> coefs = makeCoefs(basis.size(), td);
            gsTensorBSpline<2,real_t> g(basis, coefs);
            gsMatrix<real_t> qcoefs;
            gsQuasiInterpolate<real_t>::localTaylor(basis, g, basis.degree(0), qcoefs);
            CHECK_CLOSE(0.0, (qcoefs - coefs).cwiseAbs().maxCoeff(), tol);
        }
    }

    // 3D deg 2: reproduce an arbitrary tensor B-spline. Needs mixed partials up
    // to order 6 and exercises the order-3+ composition-order extraction in
    // derivRow (the (1,1,1)-type partials).
    TEST(taylor_reproduction_3D_spline)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 2, 3); // deg 2
        gsTensorBSplineBasis<3,real_t> basis(kv, kv, kv);

        for (index_t td : {1, 3})
        {
            gsMatrix<real_t> coefs = makeCoefs(basis.size(), td);
            gsTensorBSpline<3,real_t> g(basis, coefs);
            gsMatrix<real_t> qcoefs;
            gsQuasiInterpolate<real_t>::localTaylor(basis, g, basis.degree(0), qcoefs);
            CHECK_CLOSE(0.0, (qcoefs - coefs).cwiseAbs().maxCoeff(), tol);
        }
    }

    // Whole-basis 1D Taylor (the dedicated Taylor(...) overload): reproduce a
    // quadratic on a deg-2 basis.
    TEST(taylor_1D_wholebasis)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsBSplineBasis<real_t> basis(kv);

        gsFunctionExpr<real_t> f("x^2 - 3*x + 1", 1);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::Taylor(basis, f, basis.degree(0), coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }

    // Taylor2D, which delegates to the dimension-independent localTaylor,
    // reproduces an arbitrary 2D tensor B-spline.
    TEST(taylor2d_reproduction_spline)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 4, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> basis(kv, kv);

        gsMatrix<real_t> coefs = makeCoefs(basis.size(), 1);
        gsTensorBSpline<2,real_t> g(basis, coefs);
        gsMatrix<real_t> qcoefs;
        gsQuasiInterpolate<real_t>::Taylor2D(basis, g, basis.degree(0), qcoefs);
        CHECK_CLOSE(0.0, (qcoefs - coefs).cwiseAbs().maxCoeff(), tol);
    }

    // Taylor QI is defined for tensor B-spline bases only: the bulk and the
    // per-index localTaylor on a THB basis and the 1-D Taylor wrapper on a 2-D
    // basis must throw. The per-index localIntpl and localL2 on a non-truncated
    // hierarchical (HB) basis must throw too (a coefficient needs all coarser
    // levels); that guard is a type check, so the HB basis is unrefined.
    // Nothing is evaluated (every call throws first), so there is no numerical
    // expectation or tolerance.
    TEST(rejects_unsupported)
    {
        // A THB basis refined in [0,1/2]^2, the data x*y and the Taylor order r = 2.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsTHBSplineBasis<2,real_t> thb(tb);
        gsMatrix<real_t> box(2,2);
        box << 0.0, 0.5, 0.0, 0.5;
        thb.refine(box);

        gsFunctionExpr<real_t> f("x*y", 2);
        const index_t r = 2;
        gsMatrix<real_t> coefs;
        // Bulk Taylor QI on a THB basis.
        CHECK_THROW(gsQuasiInterpolate<real_t>::localTaylor(thb, f, r, coefs), std::runtime_error);
        // The same through the gsBasis overload, one coefficient index.
        CHECK_THROW(gsQuasiInterpolate<real_t>::localTaylor(static_cast<const gsBasis<real_t>&>(thb), f, r, index_t(0)), std::runtime_error);
        // The 1-D Taylor wrapper applied to a 2-D basis.
        CHECK_THROW(gsQuasiInterpolate<real_t>::Taylor(tb, f, r, coefs), std::runtime_error);

        // Non-truncated hierarchical basis, unrefined (the guard is a type check).
        gsHBSplineBasis<2,real_t> hb(tb);
        // Per-index local interpolation and local L2 QI on the HB basis.
        CHECK_THROW(gsQuasiInterpolate<real_t>::localIntpl(static_cast<const gsBasis<real_t>&>(hb), f, index_t(0)), std::runtime_error);
        CHECK_THROW(gsQuasiInterpolate<real_t>::localL2(static_cast<const gsBasis<real_t>&>(hb), f, index_t(0)), std::runtime_error);
    }

    // The bulk localIntpl and localL2 on a refined HB basis reproduce a
    // function of the HB space: the coefficients come back to rounding level.
    // The quasi-interpolants are projectors onto the HB space, so a function
    // that already lies in it is reproduced exactly in exact arithmetic.
    TEST(hb_reproduction)
    {
        // 2-D degree-2 HB basis, three levels: [0,1/2]^2 is refined once, then
        // the nested [0,1/4]^2 again. The level-2 coefficients need the sum of
        // the contributions of both coarser levels, which two levels cannot test.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsHBSplineBasis<2,real_t> hb(tb);
        gsMatrix<real_t> box(2,2);
        box << 0.0, 0.5, 0.0, 0.5;
        hb.refine(box);
        gsMatrix<real_t> box2(2,2);
        box2 << 0.0, 0.25, 0.0, 0.25;
        hb.refine(box2);
        CHECK_EQUAL(2, (index_t)hb.maxLevel());

        // Deterministic, varied coefficients; the geometry lies in the HB space
        // by construction, so it is its own reference.
        gsMatrix<real_t> coefs = makeCoefs(hb.size(), 1);
        gsHBSpline<2,real_t> g(hb, coefs);

        // Exact in exact arithmetic; 1e-10 leaves about three orders over the
        // round-off of the local solves (observed 5.3e-14 for localIntpl,
        // 1.4e-13 for localL2).
        gsMatrix<real_t> qcoefs;
        gsQuasiInterpolate<real_t>::localIntpl(hb, g, qcoefs);
        CHECK_CLOSE(0.0, (qcoefs - coefs).cwiseAbs().maxCoeff(), 1e-10);
        gsQuasiInterpolate<real_t>::localL2(hb, g, qcoefs);
        CHECK_CLOSE(0.0, (qcoefs - coefs).cwiseAbs().maxCoeff(), 1e-10);
    }

    // A refinement box given by element indices whose bounds are not level-0
    // grid lines: the hierarchy stores the box as a union of coarser cells, so
    // the level-1 region is still a union of level-0 cells and the level-by-level
    // projector reproduces the HB space. The check also covers refineElements.
    TEST(hb_reproduction_unalignedBox)
    {
        // Degree 2, 8x8 elements. The level-1 box {1, 1,1, 11,11} is the region
        // [1/16, 11/16]^2 in level-1 knot-line indices (spacing 1/16).
        gsKnotVector<real_t> kv(0.0, 1.0, 7, 3);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsHBSplineBasis<2,real_t> hb(tb);
        hb.refineElements({1, 1,1, 11,11});
        CHECK_EQUAL(1, (index_t)hb.maxLevel());

        // The tree rounds the box outwards to the level-0 cells [0,3/4]^2:
        // 10^2 level-0 functions, minus the 6^2 with support inside [0,3/4]^2,
        // plus the 12^2 level-1 functions with support inside it.
        CHECK_EQUAL(10*10 - 6*6 + 12*12, hb.size());

        // Deterministic, varied coefficients; the geometry lies in the HB space
        // by construction, so it is its own reference.
        gsMatrix<real_t> coefs = makeCoefs(hb.size(), 1);
        gsHBSpline<2,real_t> g(hb, coefs);

        // Exact in exact arithmetic; 1e-10 leaves two to three orders over
        // the round-off of the local solves (observed 8.5e-14 for localIntpl,
        // 4.8e-13 for localL2).
        gsMatrix<real_t> qcoefs;
        gsQuasiInterpolate<real_t>::localIntpl(hb, g, qcoefs);
        CHECK_CLOSE(0.0, (qcoefs - coefs).cwiseAbs().maxCoeff(), 1e-10);
        gsQuasiInterpolate<real_t>::localL2(hb, g, qcoefs);
        CHECK_CLOSE(0.0, (qcoefs - coefs).cwiseAbs().maxCoeff(), 1e-10);
    }

    // The bulk localL2 needs degree >= 1 (Gauss-Lobatto nodes): a degree-0
    // direction throws. Nothing is evaluated.
    TEST(hb_l2_degree0_throws)
    {
        // Unrefined HB basis, degree 0 in x and degree 2 in y, and a function
        // to project; the degree check fires before any evaluation.
        gsKnotVector<real_t> kv0(0.0, 1.0, 3, 1); // degree 0
        gsKnotVector<real_t> kv2(0.0, 1.0, 3, 3); // degree 2
        gsTensorBSplineBasis<2,real_t> tb(kv0, kv2);
        gsHBSplineBasis<2,real_t> hb(tb);
        gsFunctionExpr<real_t> f("x*y", 2);
        gsMatrix<real_t> coefs;
        CHECK_THROW(gsQuasiInterpolate<real_t>::localL2(hb, f, coefs), std::runtime_error);
    }

    // ============================= localIntpl ==============================

    // Local interpolation reproduces polynomials up to the basis degree.
    TEST(intpl_reproduction_2D)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> basis(kv, kv);

        gsFunctionExpr<real_t> f("1 + x - 2*y + 3*x*y + x^2 - y^2", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, f, coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }

    TEST(intpl_reproduction_THB)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        gsFunctionExpr<real_t> f("1 + x - 2*y + 3*x*y + x^2 - y^2", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localIntpl(basis, f, coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }

    // localIntpl is a projector on THB spaces (Speleers & Manni, Numer. Math. 132
    // (2016) 155-184): it returns the coefficients of a spline; checked on a corner
    // THB, its mixed-level west boundary basis and a strip THB. Tolerance 1e-11:
    // round-off of one small dense (p+1)^d solve per coefficient (about 7e-13 here).
    TEST(intpl_projector_THB)
    {
        // Cubic 4x4-element tensor basis on the unit square; 'corner' is refined in
        // [0,1/2]^2, 'strip' in [0,1/8]x[0,1] (a full-height strip one level finer
        // along the west side); 'west' is the boundary basis of 'corner' on the west side.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 4); // deg 3, 4 elements
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsTHBSplineBasis<2,real_t> corner(tb), strip(tb);
        gsMatrix<real_t> box(2,2);
        box << 0.0, 0.5, 0.0, 0.5;
        corner.refine(box);
        box << 0.0, 0.125, 0.0, 1.0;
        strip.refine(box);
        gsBasis<real_t>::uPtr west = corner.boundaryBasis(boundary::west);
        // Premise: the corner refinement reaches the west side, so its boundary basis is
        // mixed-level; otherwise it would be the plain tensor case.
        CHECK(west->size() > tb.boundaryBasis(boundary::west)->size());

        const gsBasis<real_t> * bases[3] = { &corner, west.get(), &strip };
        for (index_t b = 0; b != 3; ++b)
        {
            // A spline of basis b with distinct coefficients sin(0.7 i + 0.3) is quasi-interpolated
            // and compared coefficient-wise with the data.
            gsMatrix<real_t> c(bases[b]->size(), 1), res;
            for (index_t i = 0; i != c.rows(); ++i)
                c(i,0) = math::sin(0.7*(real_t)i + 0.3);
            gsGeometry<real_t>::uPtr f = bases[b]->makeGeometry(c);
            gsQuasiInterpolate<real_t>::localIntpl(*bases[b], *f, res);
            CHECK_CLOSE(0.0, (res - c).cwiseAbs().maxCoeff(), 1e-11);
        }
    }

    // ============================== localL2 ================================

    // Local L2 projection reproduces polynomials up to the basis degree.
    TEST(l2_reproduction_2D)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> basis(kv, kv);

        gsFunctionExpr<real_t> f("1 + x - 2*y + 3*x*y + x^2 - y^2", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localL2(basis, f, coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }

    TEST(l2_reproduction_THB)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> tbasis(kv, kv);
        gsTHBSplineBasis<2,real_t> basis(tbasis);
        gsMatrix<real_t> box(2,2);
        box.col(0) << 0.0, 0.0;
        box.col(1) << 0.5, 0.5;
        basis.refine(box);

        gsFunctionExpr<real_t> f("1 + x - 2*y + 3*x*y + x^2 - y^2", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::localL2(basis, f, coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }

    // localL2 on a rational THB basis with genuine weights reproduces a spline of
    // the basis coefficient-wise, in 2-D and on its west boundary basis. Tolerance
    // 1e-8: the Gram system's condition number is the square of the collocation
    // matrix's (round-off about 3.5e-11 here, at p=3).
    TEST(l2_projector_rationalTHB)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 4); // deg 3, 4 elements
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsTHBSplineBasis<2,real_t> thb(tb);
        // Cubic 4x4-element basis on the unit square, THB-refined in [0,1/2]^2.
        gsMatrix<real_t> box(2,2);
        box << 0.0, 0.5, 0.0, 0.5;
        thb.refine(box);
        // Weights 1.25 + 0.75 sin(1.3 i + 0.1), so in [0.5, 2].
        gsMatrix<real_t> w(thb.size(), 1);
        for (index_t i = 0; i != w.rows(); ++i)
            w(i,0) = 1.25 + 0.75*math::sin(1.3*(real_t)i + 0.1);
        // Premise: the weights are genuinely non-constant (constant weights reduce the rational
        // basis to the polynomial THB basis, which would test the rational path only trivially).
        // The formula bounds the spread by 1.5; 0.5 is a third of that and far from the constant case 0.
        CHECK(w.maxCoeff() - w.minCoeff() > 0.5);
        gsRationalTHBSplineBasis<2,real_t> rb(thb.clone().release(), w);
        gsBasis<real_t>::uPtr west = rb.boundaryBasis(boundary::west);

        const gsBasis<real_t> * bases[2] = { &rb, west.get() };
        for (index_t b = 0; b != 2; ++b)
        {
            // A spline of basis b with distinct coefficients sin(0.7 i + 0.3) is projected
            // and compared coefficient-wise with the data.
            gsMatrix<real_t> c(bases[b]->size(), 1), res;
            for (index_t i = 0; i != c.rows(); ++i)
                c(i,0) = math::sin(0.7*(real_t)i + 0.3);
            gsGeometry<real_t>::uPtr f = bases[b]->makeGeometry(c);
            gsQuasiInterpolate<real_t>::localL2(*bases[b], *f, res);
            CHECK_CLOSE(0.0, (res - c).cwiseAbs().maxCoeff(), 1e-8);
        }
    }

    // ============================= Schoenberg ==============================

    // Variation-diminishing spline approximation reproduces affine functions.
    TEST(schoenberg_reproduction_affine)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3); // deg 2
        gsTensorBSplineBasis<2,real_t> basis(kv, kv);

        gsFunctionExpr<real_t> f("1 + 2*x - 3*y", 2);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::Schoenberg(basis, f, coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }

    // ============================== EvalBased ==============================

    // Evaluation-based QI (1D). Special-case (deg 1/2/3) and general formulas
    // both reproduce polynomials up to the basis degree.
    TEST(evalbased_reproduction_1D_special)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 4, 3); // deg 2
        gsBSplineBasis<real_t> basis(kv);

        gsFunctionExpr<real_t> f("x^2 - 3*x + 1", 1);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::EvalBased(basis, f, true, coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }

    TEST(evalbased_reproduction_1D_general)
    {
        gsKnotVector<real_t> kv(0.0, 1.0, 4, 3); // deg 2
        gsBSplineBasis<real_t> basis(kv);

        gsFunctionExpr<real_t> f("x^2 - 3*x + 1", 1);
        gsMatrix<real_t> coefs;
        gsQuasiInterpolate<real_t>::EvalBased(basis, f, false, coefs);
        CHECK_CLOSE(0.0, errVsFun(basis, f, coefs), tol);
    }
}
