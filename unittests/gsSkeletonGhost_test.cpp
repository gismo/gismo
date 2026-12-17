/** @file gsSkeletonGhost_test.cpp

    @brief Tests for skeleton/ghost face iteration and the normalDeriv(u,G,k)
    expression.

    Covers the skeleton and ghost face sets of tensor domains, the guards that
    reject domains without a skeleton concept, and normalDeriv on boundary
    faces.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
*/

#include "gismo_unittest.h"

using namespace gismo;

SUITE(gsSkeletonGhost_test)
{

// Tensor grids: closed-form counts and per-face invariants
TEST(Skeleton_UntrimmedCount_2D)
{
    gsKnotVector<real_t> kvx(0.0, 1.0, 3, 2);   // 4 elements, h = 0.25
    gsKnotVector<real_t> kvy(0.0, 1.0, 2, 2);   // 3 elements, h = 1/3
    gsTensorBSplineBasis<2,real_t> tbs(kvx, kvy);
    gsDomain<real_t>::Ptr dom = tbs.domain();   // non-owning: tbs must outlive dom

    CHECK_EQUAL((size_t)17, dom->numSkeletonFaces());   // (N-1)*M + N*(M-1) = 9 + 8

    gsDomain<real_t>::iterator endIt = dom->endSkeleton();
    size_t visited = 0;
    real_t total = 0.0;
    index_t prevDir = 0;
    size_t first = 0, second = 0;
    for (gsDomain<real_t>::iterator it = dom->beginSkeleton(); it < endIt; ++it)
    {
        // Element ids and signs live on the face iterator behind the wrapper.
        const gsDomainFaceIterator<real_t> & f =
            static_cast<const gsDomainFaceIterator<real_t>&>(*it);
        if (0 == visited) first = f.leftElementId();
        if (1 == visited) second = f.leftElementId();
        ++visited;

        // (d-1)-measure of the face: the product of the extents in every
        // direction except the face normal, in which the box is degenerate.
        const index_t dir = it.side().direction();
        const gsVector<real_t> lc = it.lowerCorner();
        const gsVector<real_t> uc = it.upperCorner();
        real_t faceMeasure = 1.0;
        for (index_t j = 0; j != lc.rows(); ++j)
            if (j != dir) faceMeasure *= uc[j] - lc[j];
        total += faceMeasure;

        CHECK(dir >= prevDir);
        prevDir = dir;

        CHECK_CLOSE(0.0, (it.upperCorner()-it.lowerCorner())[dir], 1e-14);
        CHECK(it.side().parameter());

        const real_t hExpect = (0==dir) ? 0.25 : 1.0/3.0;
        CHECK_CLOSE(hExpect, it.getPerpendicularCellSize(), 1e-12);
        CHECK_CLOSE(hExpect, it.getPerpendicularCellSizeRight(), 1e-12);

        const size_t strideExpect = (0==dir) ? 1 : 4;
        CHECK_EQUAL(strideExpect, f.rightElementId() - f.leftElementId());

        CHECK_EQUAL(-1, f.leftSign());
        CHECK_EQUAL(-1, f.rightSign());
    }
    CHECK_EQUAL((size_t)17, visited);
    CHECK_CLOSE(5.0, total, 1e-12);          // 9*(1/3) + 8*(1/4)
    CHECK_EQUAL((size_t)0, first);
    CHECK_EQUAL((size_t)1, second);          // component 0 fastest, not the transposed 0,4

    CHECK_EQUAL((size_t)0, dom->numGhostFaces());
    gsDomain<real_t>::iterator endGhost = dom->endGhost();
    size_t nGhost = 0;
    for (gsDomain<real_t>::iterator it = dom->beginGhost(); it < endGhost; ++it) ++nGhost;
    CHECK_EQUAL((size_t)0, nGhost);
}

TEST(Skeleton_UntrimmedCount_3D)
{
    gsKnotVector<real_t> kv(0.0, 1.0, 2, 2);    // 3 elements per direction, h = 1/3
    gsTensorBSplineBasis<3,real_t> tbs(kv, kv, kv);
    gsDomain<real_t>::Ptr dom = tbs.domain();

    CHECK_EQUAL((size_t)54, dom->numSkeletonFaces());   // d*N^(d-1)*(N-1) = 3*9*2

    gsDomain<real_t>::iterator endIt = dom->endSkeleton();
    size_t visited = 0;
    real_t total = 0.0;
    index_t prevDir = 0;
    const real_t h = 1.0/3.0;
    for (gsDomain<real_t>::iterator it = dom->beginSkeleton(); it < endIt; ++it)
    {
        const gsDomainFaceIterator<real_t> & f =
            static_cast<const gsDomainFaceIterator<real_t>&>(*it);
        ++visited;

        // (d-1)-measure of the face: the product of the extents in every
        // direction except the face normal, in which the box is degenerate.
        const index_t dir = it.side().direction();
        const gsVector<real_t> lc = it.lowerCorner();
        const gsVector<real_t> uc = it.upperCorner();
        real_t faceMeasure = 1.0;
        for (index_t j = 0; j != lc.rows(); ++j)
            if (j != dir) faceMeasure *= uc[j] - lc[j];
        total += faceMeasure;

        CHECK(dir >= prevDir);
        prevDir = dir;

        CHECK_CLOSE(0.0, (it.upperCorner()-it.lowerCorner())[dir], 1e-14);
        CHECK(it.side().parameter());
        CHECK_CLOSE(h, it.getPerpendicularCellSize(), 1e-12);
        CHECK_CLOSE(h, it.getPerpendicularCellSizeRight(), 1e-12);

        const size_t strideExpect = (0==dir) ? 1 : ((1==dir) ? 3 : 9);
        CHECK_EQUAL(strideExpect, f.rightElementId() - f.leftElementId());

        CHECK_EQUAL(-1, f.leftSign());
        CHECK_EQUAL(-1, f.rightSign());
    }
    CHECK_EQUAL((size_t)54, visited);
    CHECK_CLOSE(6.0, total, 1e-12);          // 54 * (1/3)^2

    CHECK_EQUAL((size_t)0, dom->numGhostFaces());
}

TEST(BaseDomain_NoSkeletonConcept_Throws)
{
    // Skeleton and ghost faces exist only on tensor domains of dimension >= 2;
    // the hierarchical and the 1D knot-vector domains inherit the throwing base.
    gsKnotVector<real_t> kv2(0,1,3,3);
    gsTensorBSplineBasis<2,real_t> tb(kv2,kv2);
    gsTHBSplineBasis<2,real_t> thb(tb);
    gsDomain<real_t>::Ptr hd = thb.domain();
    const gsHDomain<2,real_t> * hdp = dynamic_cast<const gsHDomain<2,real_t>*>(hd.get());
    CHECK(nullptr != hdp);

    gsKnotVector<real_t> kv(0,1,3,2);
    gsBSplineBasis<real_t> b1(kv);
    gsDomain<real_t>::Ptr kd = b1.domain();
    CHECK(nullptr != dynamic_cast<const gsKnotVector<real_t>*>(kd.get()));

    CHECK_THROW(hd->numSkeletonFaces(), std::runtime_error);
    CHECK_THROW(hd->numGhostFaces(), std::runtime_error);
    CHECK_THROW(kd->numSkeletonFaces(), std::runtime_error);
    CHECK_THROW(kd->numGhostFaces(), std::runtime_error);
}

// normalDeriv(u,G,k) on the four sides of an axis-aligned, anisotropically
// scaled map: scaling by J(dir,dir)^k, orientation and orders k >= 3
TEST(NormalDeriv_BoundarySides_AnisotropicMap)
{
    // [0,2] x [0,1]: J = diag(2,1). normalDeriv is the derivative in the
    // increasing xi_dir direction on every side, divided by J(dir,dir)^k, so it
    // equals d^k u/dx_dir^k; the outward normal derivative is (-1)^k times that
    // on west and south.
    gsMultiPatch<real_t> mp(*gsNurbsCreator<real_t>::BSplineRectangle(0, 0, 2, 1));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(2);      // degree 3: represents a cubic exactly
    dbasis.uniformRefine(1);      // 2 x 2 elements
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();

    // Interpolant of the physical cubic
    //   u = x^3 + 2x^2y + 3xy^2 + 4y^3 + 5xy + 6x + 7y.
    // No dof is eliminated (empty BCs), so anchor order is dof order.
    const gsBasis<real_t> & b = dbasis.basis(0);
    CHECK_EQUAL(b.size(), A.numDofs());
    gsFunctionExpr<real_t> poly("x^3 + 2*x^2*y + 3*x*y^2 + 4*y^3 + 5*x*y + 6*x + 7*y", 2);
    gsMatrix<real_t> vals;
    poly.eval_into(mp.patch(0).eval(b.anchors()), vals);
    memory::unique_ptr< gsGeometry<real_t> > gpoly = b.interpolateAtAnchors(vals);
    gsMatrix<real_t> coefs = gpoly->coefs();
    auto sol = A.getSolution(u, coefs);

    gsExprEvaluator<real_t> ev(A);                  // shares A's gsExprHelper

    // Exact side integrals of d^k u/dx_dir^k with respect to the parametric
    // measure of the side (eta = y on west/east, xi = x/2 on south/north).
    // u_x  = 3x^2 + 4xy + 3y^2 + 5y + 6,   u_xx = 6x + 4y,   u_xxx = 6,
    // u_y  = 2x^2 + 6xy + 12y^2 + 5x + 7,  u_yy = 6x + 24y,  u_yyy = 24.
    // E.g. west, k=1: int_0^1 u_x(0,y) dy = int_0^1 (3y^2 + 5y + 6) dy = 9.5;
    // south, k=1: int_0^1 u_y(2xi,0) dxi = int_0^1 (8xi^2 + 10xi + 7) dxi = 44/3.
    const boundary::side sides[4] = { boundary::west, boundary::east,
                                      boundary::south, boundary::north };
    const real_t expected[4][3] = {          // columns: k = 1, 2, 3
        {  9.5,       2.0,  6.0 },           // west,  x = 0
        { 25.5,      14.0,  6.0 },           // east,  x = 2
        { 44.0/3.0,   6.0, 24.0 },           // south, y = 0
        { 98.0/3.0,  30.0, 24.0 } };         // north, y = 1
    for (int si = 0; si != 4; ++si)
        for (index_t k = 1; k <= 3; ++k)
        {
            gsExprEvaluator<real_t>::bContainer side(1, patchSide(0, sides[si]));
            CHECK_CLOSE(expected[si][k-1],
                        ev.integralBdr(normalDeriv(sol, G, k).val(), side), 1e-10);
        }
}

// The Jacobian guard of normalDeriv on a boundary loop
TEST(NormalDeriv_RejectsRotatedMap_Boundary)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    mp.patch(0).rotate(0.3);
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(1);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    gsMatrix<real_t> coefs = gsMatrix<real_t>::Ones(A.numDofs(), 1);
    auto sol = A.getSolution(u, coefs);
    gsExprEvaluator<real_t> ev(A);
    gsExprEvaluator<real_t>::bContainer east(1, patchSide(0, boundary::east));

    // GISMO_ENSURE throws a fixed message and streams the failed condition to
    // std::cerr, so the captured text tells that the Jacobian guard fired.
    std::ostringstream cerrBuf;
    std::streambuf * cerrOld = std::cerr.rdbuf(cerrBuf.rdbuf());
    CHECK_THROW(ev.integralBdr(normalDeriv(sol, G, 1).val(), east), std::runtime_error);
    std::cerr.rdbuf(cerrOld);
    CHECK(std::string::npos != cerrBuf.str().find("normalDeriv_offDiagMax"));
}

} // SUITE(gsSkeletonGhost_test)
