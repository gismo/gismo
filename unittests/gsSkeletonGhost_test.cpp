/** @file gsSkeletonGhost_test.cpp

    @brief Tests for skeleton/ghost face iteration, the normalDeriv(u,G,k)
    expression, face assembly/integration and the two-sided jump()/avg()
    symbols.

    Covers skeleton/ghost iteration and integration, normalDeriv(u,G,k), face
    assembly (also into one block of a multi-block system), the two-sided
    jump()/avg() symbols and the guards that reject them outside a face loop.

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
    // On a uniform N^3 grid (N = 3) the skeleton has a closed-form size and
    // every face has known invariants: faces come direction by direction, the
    // box is degenerate in the normal direction, both adjacent cells have size
    // h = 1/N, the neighbour ids differ by N^dir, the signs are interior, and
    // the total area is 6 (54 faces of area h^2). An untrimmed domain has no
    // cut cells, hence no ghost faces. All expected values follow from the grid.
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

        // Both corners read the same break in the normal direction, so the
        // extent is exactly 0 and 1e-14 is only a safety margin.
        CHECK_CLOSE(0.0, (it.upperCorner()-it.lowerCorner())[dir], 1e-14);
        CHECK(it.side().parameter());
        // Each cell size is a difference of two knots k/3: round-off O(eps),
        // so 1e-12 is a loose bound.
        CHECK_CLOSE(h, it.getPerpendicularCellSize(), 1e-12);
        CHECK_CLOSE(h, it.getPerpendicularCellSizeRight(), 1e-12);

        const size_t strideExpect = (0==dir) ? 1 : ((1==dir) ? 3 : 9);
        CHECK_EQUAL(strideExpect, f.rightElementId() - f.leftElementId());

        CHECK_EQUAL(-1, f.leftSign());
        CHECK_EQUAL(-1, f.rightSign());
    }
    CHECK_EQUAL((size_t)54, visited);
    CHECK_CLOSE(6.0, total, 1e-12);          // 54 * (1/3)^2; summing 54 terms gives round-off O(54*eps), far below 1e-12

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
    for (index_t si = 0; si != 4; ++si)
        for (index_t k = 1; k <= 3; ++k)
        {
            gsExprEvaluator<real_t>::bContainer side(1, patchSide(0, sides[si]));
            CHECK_CLOSE(expected[si][k-1],
                        ev.integralBdr(normalDeriv(sol, G, k).val(), side), 1e-10);
        }
}

// normalDeriv of order k >= 3 accepts only tensor B-spline pieces, because
// gsTHBSplineBasis::evalAllDers_into returns wrong order-3 values. Every piece
// of the basis is checked, so a THB basis behind a tensor piece 0 is rejected
// when the expression is parsed, both for a space and for a solution.
TEST(NormalDeriv_RejectsOrder3_OnNonTensorLaterPiece)
{
    // Two disjoint unit squares, hence no interface to match: piece 0 carries a
    // tensor B-spline basis, piece 1 a one-level THB basis.
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,2,0));
    mp.computeTopology();
    std::vector<gsBasis<real_t>*> bases;
    bases.push_back(mp.basis(0).clone().release());
    bases.push_back(new gsTHBSplineBasis<2,real_t>(mp.basis(1)));
    gsMultiBasis<real_t> dbasis(bases, mp);     // takes ownership of the bases
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();

    // GISMO_ENSURE throws a fixed message and streams the failure text to
    // std::cerr. The capture is needed to tell the order guard apart from the
    // check before the assembly loop, "normalDeriv() is only valid in a
    // boundary, interface or face loop", which also rejects a volume assemble().
    std::ostringstream cerrBuf;
    std::streambuf * cerrOld = std::cerr.rdbuf(cerrBuf.rdbuf());
    CHECK_THROW(A.assemble(normalDeriv(u, G, 3) * normalDeriv(u, G, 3).tr()),
                std::runtime_error);
    std::cerr.rdbuf(cerrOld);
    CHECK(std::string::npos != cerrBuf.str().find(
              "requires a tensor B-spline basis on every patch"));

    // The solution form has its own parse(); the coefficient values are
    // irrelevant since the guard fires before any evaluation.
    gsMatrix<real_t> coefs = gsMatrix<real_t>::Ones(A.numDofs(), 1);
    auto sol = A.getSolution(u, coefs);
    gsExprEvaluator<real_t> ev(A);
    gsExprEvaluator<real_t>::bContainer east(1, patchSide(0, boundary::east));
    cerrBuf.str("");
    cerrOld = std::cerr.rdbuf(cerrBuf.rdbuf());
    CHECK_THROW(ev.integralBdr(normalDeriv(sol, G, 3).val(), east), std::runtime_error);
    std::cerr.rdbuf(cerrOld);
    CHECK(std::string::npos != cerrBuf.str().find(
              "requires a tensor B-spline basis on every patch"));
}

// gsExprEvaluator: face measure and normal orientation. On the identity map
// with 4 x 4 elements (h = 1/4) the face integrals below are known in closed
// form from the grid.
TEST(Evaluator_FaceMeasureAndNormal)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);                // 4 x 4 elements, J = I

    gsExprEvaluator<real_t> ev;
    ev.setIntegrationElements(dbasis);
    ev.getVariable(dbasis);                       // registers the basis degree
    auto G = ev.getMap(mp);

    gsFunctionExpr<real_t> ex("1", "0", 2);       // named local (outlives ev)
    auto c = ev.getVariable(ex);

    // 3 interior knot lines per direction, 4 faces on each, 2 directions: 24
    // faces of length 1/4, total 6. 1e-12 is a round-off margin over 24 face
    // terms. nValues() counts the elementwise() entries, one per face.
    CHECK_CLOSE(6.0, ev.integralSkeleton( nv(G.left()).norm() ), 1e-12);
    CHECK_EQUAL((size_t)24, ev.nValues());

    // c = (1,0): c.n is 1 on the 12 faces normal to x and 0 on the 12 normal
    // to y, hence 12 * 1/4 = 3. The positive sign says nv(G.left()) points in
    // the increasing parameter direction. Tolerance as above.
    CHECK_CLOSE(3.0, ev.integralSkeleton( (c.tr()*nv(G.left())).val() ), 1e-12);

    // A tensor domain has no ghost faces: the sum is empty, hence exactly 0
    // and 1e-14 is only a safety margin.
    CHECK_CLOSE(0.0, ev.integralGhost( nv(G.left()).norm() ), 1e-14);
}

// normalDeriv(u,G,k) against igrad*n and n^T*ihess*n
TEST(NormalDeriv1_EqualsIgradNormal_Assembled)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    // matrix 1: normalDeriv(.,.,1), all four terms with plus signs
    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    CHECK_EQUAL(25, A.numDofs());                       // 5 x 5 degree-1 functions

    auto dL = normalDeriv(u.left(),  G.left(),  1);
    auto dR = normalDeriv(u.right(), G.right(), 1);
    A.assembleSkeleton( dL*dL.tr(), dL*dR.tr(), dR*dL.tr(), dR*dR.tr() );
    gsSparseMatrix<real_t> MnormalDeriv = A.matrix();

    // matrix 2, fresh assembler: igrad(.,.)*nv(G.left()), same all-plus pattern
    gsExprAssembler<real_t> B(1,1);
    B.setIntegrationElements(dbasis); auto G2 = B.getMap(mp);
    auto v = B.getSpace(dbasis); v.setup(bc, dirichlet::interpolation, 0);
    B.initSystem();

    auto gL = igrad(v.left(),  G2.left())  * nv(G2.left());
    auto gR = igrad(v.right(), G2.right()) * nv(G2.left());     // nv(G2.left()) for both sides
    B.assembleSkeleton( gL*gL.tr(), gL*gR.tr(), gR*gL.tr(), gR*gR.tr() );
    gsSparseMatrix<real_t> Mig = B.matrix();

    // 1e-3 is a non-vacuity floor. On the identity map J = I and nv(G.left())
    // is the unit vector of the increasing xi_dir direction, so both matrices
    // are equal in exact arithmetic; the difference is round-off only and 1e-10
    // relative is a loose bound.
    CHECK(Mig.norm() > 1e-3);
    CHECK((MnormalDeriv - Mig).norm() < 1e-10 * Mig.norm());
}

// On the identity map normalDeriv(.,.,k) along a face normal n equals
// igrad*n for k = 1 and n^T*ihess*n for k = 2; these two are the references,
// compared in the squared L2 norm over the skeleton.
TEST(NormalDeriv2_EqualsNormalHessian_OnFace)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(1);    // before refining: keeps C^1 across interior knots
    dbasis.uniformRefine(3);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();

    gsMatrix<real_t> coefs(A.numDofs(), 1);
    for (index_t i = 0; i != A.numDofs(); ++i)
        coefs(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto sol = A.getSolution(u, coefs);

    gsExprEvaluator<real_t> ev(A);                 // shares A's gsExprHelper

    auto d1 = normalDeriv(sol, G.left(), 1).val();
    auto d2 = normalDeriv(sol, G.left(), 2).val();
    auto r1 = (igrad(sol,G.left())*nv(G.left())).val();
    auto r2 = (nv(G.left()).tr() * ihess(sol,G.left()) * nv(G.left())).val();

    const real_t n1 = ev.integralSkeleton( r1*r1 );
    const real_t e1 = ev.integralSkeleton( (d1-r1)*(d1-r1) );
    const real_t n2 = ev.integralSkeleton( r2*r2 );
    const real_t e2 = ev.integralSkeleton( (d2-r2)*(d2-r2) );

    // One value per face: 24 interior faces on 4 x 4 elements. The floors 1e-6
    // lie far below n1 and n2, which for coefficient differences of order one
    // and h = 1/4 are many orders of magnitude larger. e and n are squared
    // norms, so e < 1e-10*n bounds the relative L2 difference by 1e-5, well
    // above round-off.
    CHECK_EQUAL((size_t)24, ev.nValues());
    CHECK(n1 > 1e-6);              // non-vacuity: the k=1 oracle itself is non-trivial
    CHECK(e1 < 1e-10 * n1);
    CHECK(n2 > 1e-6);              // non-vacuity: the k=2 oracle itself is non-trivial
    CHECK(e2 < 1e-10 * n2);
}

TEST(NormalDeriv3_ThirdDerivative_3D_Dir1)
{
    // The test is 3D and singles out direction()==1 faces because a 2D k=3
    // test covers nothing: there the pure-derivative compositions (3,0) and
    // (0,3) are the first and last entries of the composition walk, i.e. both
    // endpoints of the order-3 block of evalAllDers_into, which almost any
    // indexing bug gets right by accident. Only in 3D does dir=1 reach the
    // strictly interior composition (0,3,0) of the 10 compositions of order 3.
    const index_t N = 8;
    const index_t k = 3;
    const index_t pad = k+1;
    const real_t h = 1.0/(real_t)N;

    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineCube(1,0,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(2);      // degree 3, elevate before refining
    dbasis.uniformRefine(N-1);    // N elements per direction
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    CHECK_EQUAL(3, dbasis.basis(0).degree(0));
    CHECK_EQUAL(3, dbasis.basis(0).degree(1));
    CHECK_EQUAL(3, dbasis.basis(0).degree(2));

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();

    const gsBasis<real_t> & b = dbasis.basis(0);
    CHECK_EQUAL(b.size(), A.numDofs());

    const gsTensorBSplineBasis<3,real_t> & tb =
        static_cast<const gsTensorBSplineBasis<3,real_t>&>(dbasis.basis(0));

    // y-only layout: s(x,y,z) = s_1D(y) by partition of unity in x and z, so
    // d^3_x s = d^3_z s = 0 identically and only direction()==1 faces carry
    // anything.
    // 1D coefficients: sin-sequence on [pad, n-pad), zero on the first and last
    // pad entries. The zero padding is what makes the closed form below exact,
    // since it keeps every coefficient involved in the interior, uniform-spacing
    // region.
    std::vector<real_t> a((size_t)tb.size(1), 0.0);
    for (index_t i = pad; i < tb.size(1) - pad; ++i)
        a[i] = math::sin(1.7*(real_t)i + 0.3);
    gsMatrix<real_t> coefs(A.numDofs(), 1);
    for (index_t i = 0; i != tb.size(0); ++i)
        for (index_t j = 0; j != tb.size(1); ++j)
            for (index_t l = 0; l != tb.size(2); ++l)
                coefs(tb.index(i,j,l), 0) = a[j];
    auto sol = A.getSolution(u, coefs);

    // Random coefficients give a genuinely nonzero 3rd normal-derivative jump
    // (the space is only C^2), so the vanishing checks below cannot pass on a
    // silent zero.
    gsMatrix<real_t> coefsRandom(A.numDofs(), 1);
    for (index_t i = 0; i != A.numDofs(); ++i)
        coefsRandom(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto solRandom = A.getSolution(u, coefsRandom);

    gsFunctionExpr<real_t> poly("y^3 + x*y^2 + z^3", 3);
    gsMatrix<real_t> vals;
    poly.eval_into(b.anchors(), vals);
    memory::unique_ptr< gsGeometry<real_t> > gpoly = b.interpolateAtAnchors(vals);
    gsMatrix<real_t> coefsPoly = gpoly->coefs();
    auto solPoly = A.getSolution(u, coefsPoly);

    gsExprEvaluator<real_t> ev(A);

    // Element values Delta^3 a_m/h^3 of d^3_y s on the two sides of the knot
    // plane y = j0*h.
    const index_t j0 = 5;
    const real_t expL = (a[j0+2] - 3.0*a[j0+1] + 3.0*a[j0] - a[j0-1]) / (h*h*h);  // element j0-1
    const real_t expR = (a[j0+3] - 3.0*a[j0+2] + 3.0*a[j0+1] - a[j0]) / (h*h*h);  // element j0
    CHECK(math::abs(expL) > 1e-3);
    CHECK(math::abs(expR) > 1e-3);

    // normalDeriv itself, per face, zipped against the domain the evaluator's face
    // loop walks: the patch's subdomain is the same stored object each call.
    ev.integralSkeleton( normalDeriv(sol.left(), G.left(), 3).val() );
    const gsDomain<real_t>::Ptr domPtr = A.domain().subdomain(0);
    const gsDomain<real_t> & dom = *domPtr;
    gsDomain<real_t>::iterator endIt = dom.endSkeleton();
    size_t i = 0, countDir1 = 0;
    for (gsDomain<real_t>::iterator it = dom.beginSkeleton(); it < endIt; ++it, ++i)
    {
        if (1 != it.side().direction())
            // Identically zero by construction (d^3_x s = d^3_z s = 0).
            CHECK(math::abs(ev.elementwise()[i]) < 1e-12*math::abs(expL)*h*h);
        else
        {
            const gsVector<real_t> lc = it.lowerCorner();
            const gsVector<real_t> uc = it.upperCorner();
            if (math::abs(lc[1] - j0*h) < 1e-12)
            {
                // (d-1)-measure of the face: the extents in every direction
                // except the face normal, in which the box is degenerate.
                real_t faceMeasure = 1.0;
                for (index_t j = 0; j != lc.rows(); ++j)
                    if (1 != j) faceMeasure *= uc[j] - lc[j];
                CHECK_CLOSE(expL, ev.elementwise()[i]/faceMeasure, 1e-8*math::abs(expL));
                ++countDir1;
            }
        }
    }
    CHECK_EQUAL(ev.elementwise().size(), i);
    CHECK_EQUAL((size_t)(N*N), countDir1);

    // Closed form over the whole skeleton. The (N*h)^(d-1) factor is a knot
    // plane's area in 3D, (N*h)^2 = 1, not a knot line's length.
    // For a uniform clamped degree-k B-spline s(x)=sum a_i B_i(x), s^{(k)} is
    // piecewise constant with element value Delta^k a_m/h^k, so the jump across
    // the interior knot x=j*h is Delta^{k+1} a_{j-1}/h^k. ref is that jump
    // squared, summed over the N-1 interior knot planes, times the area
    // (N*h)^2 of one plane.
    std::vector<real_t> delta = a;
    for (index_t m = 0; m <= k; ++m)
    {
        for (size_t q = 0; q + 1 < delta.size(); ++q) delta[q] = delta[q+1] - delta[q];
        delta.pop_back();
    }
    real_t ref = 0.0;
    for (index_t j = 1; j != N; ++j)
    {
        const real_t v = delta[j-1] / math::pow(h, k);
        ref += v*v;
    }
    ref *= math::pow(N*h, 2);
    CHECK(ref > 1e-3);
    const real_t J = ev.integralSkeleton(
          normalDeriv(sol.jump(), G.left(), k) * normalDeriv(sol.jump(), G.left(), k) );
    CHECK(math::abs(J - ref) < 1e-10*ref);

    // A global cubic has no 3rd normal-derivative jump. The integrand is a
    // square, so the whole-skeleton bound controls every face.
    const real_t Jrandom = ev.integralSkeleton(
          normalDeriv(solRandom.jump(), G.left(), k) * normalDeriv(solRandom.jump(), G.left(), k) );
    CHECK(Jrandom > 1e-3);

    const real_t Jpoly = ev.integralSkeleton(
          normalDeriv(solPoly.jump(), G.left(), k) * normalDeriv(solPoly.jump(), G.left(), k) );
    CHECK(math::abs(Jpoly) < 1e-10*Jrandom);
}

// normalDeriv differentiates across the side set by a boundary, interface or
// face loop. A volume loop or a point evaluation sets none, so the entry points
// reject it before evaluating, and in assemble/integral before their OpenMP
// region.
TEST(NormalDeriv_VolumeLoop_Throws)
{
    // GISMO_ERROR/GISMO_ENSURE throw std::runtime_error with a fixed message and
    // stream the actual message and condition to std::cerr, so the captured text
    // is the only way to tell which check fired. Returns true iff f threw a
    // std::runtime_error and the captured text contains needle; any other
    // exception propagates.
    auto throwsWithCerr = [](const std::function<void()> & f, const std::string & needle) -> bool
    {
        std::ostringstream buf;
        std::streambuf * old = std::cerr.rdbuf(buf.rdbuf());
        bool threw = false;
        try { f(); }
        catch (const std::runtime_error &) { threw = true; }
        catch (...) { std::cerr.rdbuf(old); throw; }
        std::cerr.rdbuf(old);
        return threw && std::string::npos != buf.str().find(needle);
    };

    // Unit square, degree 1, refined 3 times; no boundary conditions, so every
    // dof is free.
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    // The volume assembly of a normalDeriv form is rejected.
    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    auto dn = normalDeriv(u, G, 1);
    CHECK(throwsWithCerr([&]{ A.assemble(dn*dn.tr()); }, "gsExprAssembler: normalDeriv()"));

    // The solution path, on a fresh assembler: a throw may leave A's shared
    // gsExprHelper half-initialised. The sine coefficients are non-zero and
    // irregular.
    gsExprAssembler<real_t> B(1,1);
    B.setIntegrationElements(dbasis); auto Gb = B.getMap(mp);
    auto v  = B.getSpace(dbasis); v.setup(bc, dirichlet::interpolation, 0);
    B.initSystem();
    gsMatrix<real_t> coefs(B.numDofs(), 1);
    for (index_t i = 0; i != B.numDofs(); ++i)
        coefs(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto sol = B.getSolution(v, coefs);
    gsExprEvaluator<real_t> ev(B);

    // A volume reduction and a point evaluation set no side either.
    CHECK(throwsWithCerr([&]{ ev.integral(normalDeriv(sol, Gb, 1).sqNorm()); },
                         "gsExprEvaluator: normalDeriv()"));
    gsVector<real_t> pt(2); pt << 0.5, 0.5;
    CHECK(throwsWithCerr([&]{ ev.eval(normalDeriv(sol, Gb, 1).sqNorm(), pt, 0); },
                         "gsExprEvaluator: normalDeriv()"));

    // A boundary loop sets the side, so the same expression evaluates there.
    // The integral is positive because the irregular non-zero coefficients
    // give a derivative that does not vanish on the east side.
    gsExprEvaluator<real_t>::bContainer east(1, patchSide(0, boundary::east));
    CHECK(ev.integralBdr(normalDeriv(sol, Gb, 1).sqNorm(), east) > 0);
}

// gsExprAssembler::assembleSkeleton and the pattern pass
TEST(AssembleSkeleton_JumpForm_Deg1)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    CHECK_EQUAL(25, A.numDofs());

    auto dL = normalDeriv(u.left(),  G.left(),  1);
    auto dR = normalDeriv(u.right(), G.right(), 1);
    A.assembleSkeleton( dL*dL.tr(), -dL*dR.tr(), -dR*dL.tr(), dR*dR.tr() );
    const gsSparseMatrix<real_t> & M = A.matrix();

    // Degree-1 splines are C^0, so the normal derivative genuinely jumps.
    // This also proves that two distinct sides were evaluated: if left and
    // right resolved to the same data, all four terms would cancel.
    CHECK(M.norm() > 1e-3);
    CHECK((M - gsSparseMatrix<real_t>(M.transpose())).norm() < 1e-12);

    // Polynomial kernel: a global degree-<=1 function has a continuous normal
    // derivative. No dof is eliminated (empty BCs), so anchor order is dof order.
    gsMatrix<real_t> anch = dbasis.basis(0).anchors();      // 2 x 25
    gsMatrix<real_t> c1 = gsMatrix<real_t>::Ones(25,1);
    gsMatrix<real_t> cx = anch.row(0).transpose();
    gsMatrix<real_t> cy = anch.row(1).transpose();
    CHECK((M*c1).norm() < 1e-10);
    CHECK((M*cx).norm() < 1e-10);
    CHECK((M*cy).norm() < 1e-10);

    // Cross-element band: with 5 functions per direction and x fastest,
    // functions 0 and 2 have supports [0,0.25] and [0.25,0.75] and share no
    // element, yet the face at x=0.25 couples them. Functions 0 and 3 are
    // coupled by no face at all.
    CHECK(math::abs(M.coeff(0,2)) > 1e-6);      // cross block present
    CHECK_CLOSE(0.0, M.coeff(0,3), 1e-14);      // pattern is not simply dense
}

// A tensor domain has no ghost faces, so the ghost passes must add nothing:
// the sparsity pattern and the matrix stay as the volume assembly left them.
// The same face form on the skeleton, which does have faces, changes both.
TEST(AssembleGhost_TensorDomain_LeavesSystemUnchanged)
{
    // Unit square, 4 x 4 elements, degree 1, no dof eliminated.
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    // Premise of the test: the domain has no ghost face.
    const gsDomain<real_t>::Ptr dom = dbasis.basis(0).domain();
    CHECK_EQUAL((size_t)0, dom->numGhostFaces());

    // A mass matrix gives a non-empty matrix and pattern to compare against.
    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    A.assemble(u*u.tr());
    const gsSparseMatrix<real_t> M0 = A.matrix();
    const gsVector<index_t> pat0 = A.fiberMatrix().nonZerosPerFiber();

    // The pattern passes only insert entries, so equal per-column counts mean
    // an identical pattern.
    auto dJ = normalDeriv(u.jump(), G.left(), 1);
    A.computePatternGhost(dJ*dJ.tr());
    CHECK(pat0 == A.fiberMatrix().nonZerosPerFiber());

    // Exact compare: without a ghost face no value is added to any entry, so
    // the matrix is bitwise the one before.
    A.assembleGhost(dJ*dJ.tr());
    CHECK_EQUAL((real_t)0, (A.matrix() - M0).norm());
    CHECK_EQUAL(M0.nonZeros(), A.matrix().nonZeros());

    // Non-vacuity: these observations do see a face pass. The face at x=0.25
    // couples functions 0 and 2, which share no element, so the skeleton
    // pattern is larger than the volume one; the k=1 jump of a C^0 basis is
    // non-zero, so the matrix changes by far more than the floor 1e-3.
    A.computePatternSkeleton(dJ*dJ.tr());
    A.assembleSkeleton(dJ*dJ.tr());
    CHECK(A.fiberMatrix().nonZeros() > pat0.sum());
    CHECK((A.matrix() - M0).norm() > 1e-3);
}

// gsFeSolution::right() must route to the mirrored (right) side of a face
TEST(SolutionRight_RoutesToMirror)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(1);    // before refining: keeps C^1 across interior knots
    dbasis.uniformRefine(3);                  // 4 x 4 elements, C^1
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();

    const gsBasis<real_t> & b = dbasis.basis(0);
    CHECK_EQUAL(b.size(), A.numDofs());            // anchor order == dof order (empty BCs)

    gsMatrix<real_t> coefsRandom(A.numDofs(), 1);
    for (index_t i = 0; i != A.numDofs(); ++i)
        coefsRandom(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto solRandom = A.getSolution(u, coefsRandom);

    // Interpolant of the global quadratic x^2+x*y: continuous 2nd normal
    // derivative across every face, hence a zero-jump oracle.
    gsFunctionExpr<real_t> poly("x^2 + x*y", 2);
    gsMatrix<real_t> vals;
    poly.eval_into(b.anchors(), vals);
    memory::unique_ptr< gsGeometry<real_t> > gpoly = b.interpolateAtAnchors(vals);
    gsMatrix<real_t> coefsPoly = gpoly->coefs();
    auto solPoly = A.getSolution(u, coefsPoly);

    gsExprEvaluator<real_t> ev(A);                  // shares A's gsExprHelper

    // Four-term jump [[.]]^2 = LL - LR - RL + RR, evaluated on the solution.
    // If .right() silently re-evaluated the left side, every term would
    // resolve to the same data and the sum would cancel to exactly 0.
    const real_t Jrandom = ev.integralSkeleton(
          normalDeriv(solRandom.left(), G.left(), 2)*normalDeriv(solRandom.left(), G.left(), 2)
        - normalDeriv(solRandom.left(), G.left(), 2)*normalDeriv(solRandom.right(),G.right(),2)
        - normalDeriv(solRandom.right(),G.right(),2)*normalDeriv(solRandom.left(), G.left(), 2)
        + normalDeriv(solRandom.right(),G.right(),2)*normalDeriv(solRandom.right(),G.right(),2) );

    const real_t Jpoly = ev.integralSkeleton(
          normalDeriv(solPoly.left(), G.left(), 2)*normalDeriv(solPoly.left(), G.left(), 2)
        - normalDeriv(solPoly.left(), G.left(), 2)*normalDeriv(solPoly.right(),G.right(),2)
        - normalDeriv(solPoly.right(),G.right(),2)*normalDeriv(solPoly.left(), G.left(), 2)
        + normalDeriv(solPoly.right(),G.right(),2)*normalDeriv(solPoly.right(),G.right(),2) );

    CHECK(Jrandom > 1e-6);                  // non-vacuity: the jump is genuinely nonzero
    CHECK(math::abs(Jpoly) < 1e-10 * Jrandom);   // a global quadratic has no 2nd normal-derivative jump

    // Tie the solution path to the space path: the same four-term form
    // assembled as a bilinear form on u reproduces Jrandom as c^T*M*c.
    auto dL = normalDeriv(u.left(),  G.left(),  2);
    auto dR = normalDeriv(u.right(), G.right(), 2);
    A.assembleSkeleton( dL*dL.tr(), -dL*dR.tr(), -dR*dL.tr(), dR*dR.tr() );
    const gsSparseMatrix<real_t> & M = A.matrix();

    const real_t quadForm = (coefsRandom.transpose()*(M*coefsRandom)).value();
    CHECK(math::abs(quadForm - Jrandom) < 1e-9 * math::abs(Jrandom));
}

// u.jump() / u.avg(): stacked two-sided symbols vs. the four-term forms
TEST(Jump_MatchesFourTerm_Deg2)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(1);    // before refining: keeps C^1 across interior knots
    dbasis.uniformRefine(3);                  // 4 x 4 elements, C^1
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    CHECK_EQUAL(dbasis.basis(0).size(), A.numDofs());          // anchor order == dof order
    auto dL = normalDeriv(u.left(),  G.left(),  2);
    auto dR = normalDeriv(u.right(), G.right(), 2);
    A.assembleSkeleton( dL*dL.tr(), -dL*dR.tr(), -dR*dL.tr(), dR*dR.tr() );
    gsSparseMatrix<real_t> Mref = A.matrix();

    gsExprAssembler<real_t> B(1,1);
    B.setIntegrationElements(dbasis); auto G2 = B.getMap(mp);
    auto v  = B.getSpace(dbasis); v.setup(bc, dirichlet::interpolation, 0);
    B.initSystem();
    auto dJ = normalDeriv(v.jump(), G2.left(), 2);
    B.computePatternSkeleton( dJ*dJ.tr() );
    B.assembleSkeleton( dJ*dJ.tr() );
    gsSparseMatrix<real_t> Mj = B.matrix();

    // Both matrices hold the same face integrals in exact arithmetic, so they
    // differ by round-off only; 1e-12 relative leaves a wide margin above it.
    // The form dJ*dJ^T is symmetric, so the same margin bounds the asymmetry
    // of Mj.
    // If the derivative order did not reach the stacked entry and the second
    // derivative came back as zeros, Mj.norm() would collapse.
    CHECK(Mref.norm() > 1e-3);
    CHECK((Mj-Mref).norm() < 1e-12 * Mref.norm());
    CHECK((Mj - gsSparseMatrix<real_t>(Mj.transpose())).norm() < 1e-12 * Mj.norm());
}

// The stacked avg() form equals 1/4 of the four-term form with all signs plus,
// which is assembled from .left()/.right() and serves as the reference.
TEST(Avg_MatchesFourTerm)
{
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);                  // 4 x 4 elements
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    // reference: the all-plus four-term form LL+LR+RL+RR
    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    auto dL = normalDeriv(u.left(),  G.left(),  1);
    auto dR = normalDeriv(u.right(), G.right(), 1);
    A.assembleSkeleton( dL*dL.tr(), dL*dR.tr(), dR*dL.tr(), dR*dR.tr() );
    gsSparseMatrix<real_t> Mall = A.matrix();

    gsExprAssembler<real_t> B(1,1);
    B.setIntegrationElements(dbasis); auto G2 = B.getMap(mp);
    auto v  = B.getSpace(dbasis); v.setup(bc, dirichlet::interpolation, 0);
    B.initSystem();
    auto aJ = normalDeriv(v.avg(), G2.left(), 1);
    B.assembleSkeleton( aJ*aJ.tr() );
    gsSparseMatrix<real_t> Mavg = B.matrix();

    // avg scales both halves by 1/2, so the outer product carries 1/4 on
    // every one of the four blocks: a missing 1/2 shows up as a factor-4
    // discrepancy, not as noise.
    gsSparseMatrix<real_t> Mq = Mall;
    Mq *= 0.25;
    // 1e-3 is a non-vacuity floor for the reference. The two sides are equal in
    // exact arithmetic, so 1e-12 relative is a margin for round-off only.
    CHECK(Mall.norm() > 1e-3);
    CHECK((Mavg - Mq).norm() < 1e-12 * Mall.norm());
}

TEST(JumpAvg_SignConvention)
{
    // No squared-jump oracle can see a sign flip ((L-R)^2 == (R-L)^2), so the
    // convention jump = left-right, avg = (left+right)/2 needs its own test.
    // The evaluator path on a solution involves no scatter and is exact to
    // machine precision; sol.right() is verified by SolutionRight_RoutesToMirror.
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(1);    // before refining: keeps C^1 across interior knots
    dbasis.uniformRefine(3);                  // 4 x 4 elements, C^1
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();

    gsMatrix<real_t> coefsRandom(A.numDofs(), 1);
    for (index_t i = 0; i != A.numDofs(); ++i)
        coefsRandom(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto sol = A.getSolution(u, coefsRandom);

    gsExprEvaluator<real_t> ev(A);                  // shares A's gsExprHelper

    const real_t Jsq = ev.integralSkeleton(
          normalDeriv(sol.jump(), G.left(), 2) * normalDeriv(sol.jump(), G.left(), 2) );
    CHECK(Jsq > 1e-6);                       // non-vacuity of the scale

    const real_t resJ = ev.integralSkeleton(
          ( normalDeriv(sol.jump(),  G.left(),  2)
          - normalDeriv(sol.left(),  G.left(),  2)
          + normalDeriv(sol.right(), G.right(), 2) )
        * ( normalDeriv(sol.jump(),  G.left(),  2)
          - normalDeriv(sol.left(),  G.left(),  2)
          + normalDeriv(sol.right(), G.right(), 2) ) );
    CHECK(resJ < 1e-12 * Jsq);               // jump == left - right

    const real_t Asq = ev.integralSkeleton(
          normalDeriv(sol.avg(), G.left(), 2) * normalDeriv(sol.avg(), G.left(), 2) );
    CHECK(Asq > 1e-6);

    // 2*avg - left - right == 0; a flipped/unscaled avg gives 4*Asq here.
    const real_t resA = ev.integralSkeleton(
          ( normalDeriv(sol.avg(),   G.left(),  2) + normalDeriv(sol.avg(),  G.left(),  2)
          - normalDeriv(sol.left(),  G.left(),  2) - normalDeriv(sol.right(), G.right(), 2) )
        * ( normalDeriv(sol.avg(),   G.left(),  2) + normalDeriv(sol.avg(),  G.left(),  2)
          - normalDeriv(sol.left(),  G.left(),  2) - normalDeriv(sol.right(), G.right(), 2) ) );
    CHECK(resA < 1e-12 * Asq);
}

TEST(ValueJump_IsOfOrderFaceShift)
{
    // With the faceShift, k-th derivative jumps are exact but jumps of values
    // carry an O(faceShift) error, because the quadrature points sit inside
    // the two elements rather than on the face. The face loop shifts the
    // left/right quadrature points in the parameter direction and the map
    // here is the identity, h_L = h_R = h, so for a C^1 solution
    //   [[u]] = u_L - u_R = -(s*h_L + s*h_R)*du/dn + O(s^2)
    //   int_skel [[u]]^2 ~= 4*s^2*h^2*int_skel(du/dn)^2
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(1);    // before refining: keeps C^1 across interior knots
    dbasis.uniformRefine(3);                  // 4 x 4 elements, h = 0.25
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis); auto G = A.getMap(mp);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();

    gsMatrix<real_t> coefsRandom(A.numDofs(), 1);
    for (index_t i = 0; i != A.numDofs(); ++i)
        coefsRandom(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto sol = A.getSolution(u, coefsRandom);

    gsExprEvaluator<real_t> ev(A);
    const real_t h = 0.25;

    // The oracle: the left-side normal derivative, squared, over the skeleton.
    const real_t n1 = ev.integralSkeleton(
          (igrad(sol,G.left())*nv(G.left())).val() * (igrad(sol,G.left())*nv(G.left())).val() );
    CHECK(n1 > 1e-6);

    // (a) value jump is tiny at the default shift.
    const real_t J0 = ev.integralSkeleton( sol.jump()*sol.jump() );
    CHECK(J0 < 1e-8);

    // (b) the average reproduces the one-sided value to O(s). This must run
    // before the faceShift is widened below: at s = 1e-3 the avg-vs-left
    // agreement degrades to O(2*s*h*u'/u) ~ 5e-4 and 1e-4 would fail.
    const real_t Aavg  = ev.integralSkeleton( sol.avg()*sol.avg()  );
    const real_t Aleft = ev.integralSkeleton( sol.left()*sol.left() );
    CHECK(Aleft > 1e-6);
    CHECK(math::abs(Aavg - Aleft) < 1e-4 * Aleft);

    // (c) the O(s) law, measured where round-off cannot reach it.
    const real_t s = 1e-3;
    ev.options().setReal("faceShift", s);
    const real_t J1 = ev.integralSkeleton( sol.jump()*sol.jump() );
    const real_t pred = 4.0*s*s*h*h*n1;
    CHECK_CLOSE(1.0, J1/pred, 0.05);          // absolute prediction, 5%
    CHECK_CLOSE(1.0e6, J1/J0, 0.05e6);        // quadratic scaling in s: (1e-3/1e-6)^2

    // GISMO_ERROR/GISMO_ENSURE throw std::runtime_error with a fixed message and
    // stream the actual message and condition to std::cerr, so the captured text
    // is the only way to tell which check fired. Returns true iff f threw a
    // std::runtime_error and the captured text contains needle; any other
    // exception propagates.
    auto throwsWithCerr = [](const std::function<void()> & f, const std::string & needle) -> bool
    {
        std::ostringstream buf;
        std::streambuf * old = std::cerr.rdbuf(buf.rdbuf());
        bool threw = false;
        try { f(); }
        catch (const std::runtime_error &) { threw = true; }
        catch (...) { std::cerr.rdbuf(old); throw; }
        std::cerr.rdbuf(old);
        return threw && std::string::npos != buf.str().find(needle);
    };

    // (d) shifts outside (0,1), or too small/close to the far knot line to
    // move the points in floating point, are rejected.
    const std::string rangeMsg = "faceShift must lie in (0,1)";
    ev.options().setReal("faceShift", 0.0);
    CHECK(throwsWithCerr([&]{ ev.integralSkeleton( sol.jump()*sol.jump() ); }, rangeMsg));
    ev.options().setReal("faceShift", 1.0);
    CHECK(throwsWithCerr([&]{ ev.integralSkeleton( sol.jump()*sol.jump() ); }, rangeMsg));
    ev.options().setReal("faceShift", 1e-17);
    CHECK(throwsWithCerr([&]{ ev.integralSkeleton( sol.jump()*sol.jump() ); },
                         "below the floating-point resolution"));
    ev.options().setReal("faceShift", std::nextafter((real_t)1, (real_t)0));
    CHECK(throwsWithCerr([&]{ ev.integralSkeleton( sol.jump()*sol.jump() ); },
                         "opposite knot line"));
    ev.options().setReal("faceShift", 1e-6);
}

// jump()/avg() outside a two-sided loop
TEST(Jump_OneSidedLoop_Throws)
{
    // GISMO_ERROR/GISMO_ENSURE throw std::runtime_error with a fixed message and
    // stream the actual message and condition to std::cerr, so the captured text
    // is the only way to tell which check fired. Returns true iff f threw a
    // std::runtime_error and the captured text contains needle; any other
    // exception propagates.
    auto throwsWithCerr = [](const std::function<void()> & f, const std::string & needle) -> bool
    {
        std::ostringstream buf;
        std::streambuf * old = std::cerr.rdbuf(buf.rdbuf());
        bool threw = false;
        try { f(); }
        catch (const std::runtime_error &) { threw = true; }
        catch (...) { std::cerr.rdbuf(old); throw; }
        std::cerr.rdbuf(old);
        return threw && std::string::npos != buf.str().find(needle);
    };

    // jump()/avg() are only defined on a skeleton/ghost face. Outside such a
    // loop they must throw catchably, and the guarded entry points reject
    // them before their OpenMP region (an exception cannot leave one). Each
    // check gets its own stderr capture so one entry point's message cannot
    // satisfy another's.
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    // assemble(): the pattern pass would otherwise run inside the guarded
    // call, so it is done up front and the guard alone decides the outcome.
    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    A.computePattern(u*u.tr());
    CHECK(throwsWithCerr([&]{ A.assemble(u.jump()*u.jump().tr()); },
                         "gsExprAssembler: jump()/avg()"));

    gsExprAssembler<real_t> B(1,1);
    B.setIntegrationElements(dbasis);
    auto v = B.getSpace(dbasis); v.setup(bc, dirichlet::interpolation, 0);
    B.initSystem();
    gsMatrix<real_t> coefsB(B.numDofs(), 1);
    for (index_t i = 0; i != B.numDofs(); ++i)
        coefsB(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto s = B.getSolution(v, coefsB);
    CHECK(throwsWithCerr([&]{ B.assembleJacobian(v*s.jump(), s); },
                         "gsExprAssembler: jump()/avg()"));

    // The six public evaluator reductions.
    gsExprAssembler<real_t> C(1,1);
    C.setIntegrationElements(dbasis);
    auto w = C.getSpace(dbasis); w.setup(bc, dirichlet::interpolation, 0);
    C.initSystem();
    gsMatrix<real_t> coefsC(C.numDofs(), 1);
    for (index_t i = 0; i != C.numDofs(); ++i)
        coefsC(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto sc = C.getSolution(w, coefsC);
    gsExprEvaluator<real_t> ev(C);
    const std::string evMsg = "gsExprEvaluator: jump()/avg()";
    CHECK(throwsWithCerr([&]{ ev.integral(sc.jump()); },     evMsg));
    CHECK(throwsWithCerr([&]{ ev.integralElWise(sc.jump()); }, evMsg));
    CHECK(throwsWithCerr([&]{ ev.max(sc.jump()); },          evMsg));
    CHECK(throwsWithCerr([&]{ ev.maxElWise(sc.jump()); },    evMsg));
    CHECK(throwsWithCerr([&]{ ev.min(sc.jump()); },          evMsg));
    CHECK(throwsWithCerr([&]{ ev.minElWise(sc.jump()); },    evMsg));

    // Like the reductions, the serial point evaluation rejects the symbol before
    // evaluating.
    gsVector<real_t> pt(2); pt << 0.5, 0.5;
    CHECK(throwsWithCerr([&]{ ev.eval(sc.jump()*sc.jump(), pt, 0); }, evMsg));

    // A boundary loop is one-sided as well.
    gsExprEvaluator<real_t>::bContainer east(1, patchSide(0, boundary::east));
    CHECK(throwsWithCerr([&]{ ev.integralBdr(sc.jump(), east); }, evMsg));
}

// Multi-block scatter
TEST(MultiBlock_SkeletonScatter_HonoursBlockOffset)
{
    // Every space's gsDofMapper is shifted once, at initSystem(); the scatter
    // loop then reads the row/column indices straight off that mapper.
    // Assembling on space 1 only and comparing against a standalone
    // single-block assembly of the identical expression therefore isolates
    // the mapper shift: the face loop is serial and visits faces in a fixed
    // order, so the two local matrices are bit-identical and an exact
    // comparison is valid.
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.uniformRefine(3);                  // 4 x 4 elements, degree 1
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    // Standalone reference: one scalar space, block (0,0) of a 1x1 system.
    gsExprAssembler<real_t> B(1,1);
    B.setIntegrationElements(dbasis); auto Gb = B.getMap(mp);
    auto v  = B.getSpace(dbasis); v.setup(bc, dirichlet::interpolation, 0);
    B.initSystem();
    const index_t n = B.numDofs();
    CHECK_EQUAL(dbasis.basis(0).size(), n);
    auto dJb = normalDeriv(v.jump(), Gb.left(), 1);
    B.computePatternSkeleton( dJb*dJb.tr() );
    B.assembleSkeleton( dJb*dJb.tr() );
    const gsMatrix<real_t> Dref = B.matrix().toDense();
    const real_t refMax = Dref.cwiseAbs().maxCoeff();
    CHECK(refMax > 1e-6);                                    // non-vacuity

    // Two-block system: identical expression, assembled on space 1 only.
    gsExprAssembler<real_t> A(2,2);
    A.setIntegrationElements(dbasis); auto G  = A.getMap(mp);
    auto u0 = A.getSpace(dbasis, 1, 0);
    auto u1 = A.getSpace(dbasis, 1, 1); u0.setup(bc, dirichlet::interpolation, 0);
    u1.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    CHECK_EQUAL(2*n, A.numDofs());
    CHECK_EQUAL(n, u1.mapper().firstIndex());
    auto dJ = normalDeriv(u1.jump(), G.left(), 1);
    A.computePatternSkeleton( dJ*dJ.tr() );
    A.assembleSkeleton( dJ*dJ.tr() );
    const gsMatrix<real_t> D2 = A.matrix().toDense();

    // cwiseAbs().maxCoeff() catches every entry, not just the aggregate
    // Frobenius scale, and ignores the structural zeros of the pattern pass.
    const real_t diag11Max = (D2.block(n,n,n,n) - Dref).cwiseAbs().maxCoeff();
    const real_t diag00Max = D2.block(0,0,n,n).cwiseAbs().maxCoeff();
    const real_t off01Max  = D2.block(0,n,n,n).cwiseAbs().maxCoeff();
    const real_t off10Max  = D2.block(n,0,n,n).cwiseAbs().maxCoeff();
    CHECK_EQUAL(0.0, diag11Max);
    CHECK_EQUAL(0.0, diag00Max);
    CHECK_EQUAL(0.0, off01Max);
    CHECK_EQUAL(0.0, off10Max);
}

// A face call leaves no two-sided state behind
TEST(FaceThenVolume_SameInstance)
{
    // GISMO_ERROR/GISMO_ENSURE throw std::runtime_error with a fixed message and
    // stream the actual message and condition to std::cerr, so the captured text
    // is the only way to tell which check fired. Returns true iff f threw a
    // std::runtime_error and the captured text contains needle; any other
    // exception propagates.
    auto throwsWithCerr = [](const std::function<void()> & f, const std::string & needle) -> bool
    {
        std::ostringstream buf;
        std::streambuf * old = std::cerr.rdbuf(buf.rdbuf());
        bool threw = false;
        try { f(); }
        catch (const std::runtime_error &) { threw = true; }
        catch (...) { std::cerr.rdbuf(old); throw; }
        std::cerr.rdbuf(old);
        return threw && std::string::npos != buf.str().find(needle);
    };

    // A one-sided call after a face call on the same instance must not trip
    // the two-sided guards: a face call leaves no two-sided registration
    // behind.
    gsMultiPatch<real_t> mp;
    mp.addPatch(gsNurbsCreator<real_t>::BSplineSquare(1,0,0));
    gsMultiBasis<real_t> dbasis(mp);
    dbasis.degreeElevate(1);    // before refining: keeps C^1 across interior knots
    dbasis.uniformRefine(3);
    gsBoundaryConditions<real_t> bc; bc.setGeoMap(mp);

    gsExprAssembler<real_t> A(1,1);
    A.setIntegrationElements(dbasis);
    auto u = A.getSpace(dbasis); u.setup(bc, dirichlet::interpolation, 0);
    A.initSystem();
    gsMatrix<real_t> coefs(A.numDofs(), 1);
    for (index_t i = 0; i != A.numDofs(); ++i)
        coefs(i,0) = math::sin(1.7*(real_t)i + 0.3);
    auto sol = A.getSolution(u, coefs);
    gsExprEvaluator<real_t> ev(A);

    const real_t Js = ev.integralSkeleton( sol.jump()*sol.jump() );
    CHECK(Js >= 0);
    real_t I = 0;
    CHECK(!throwsWithCerr([&]{ I = ev.integral(sol*sol); }, "jump()/avg()"));
    CHECK(I > 0);

    gsMultiBasis<real_t> dbasis1(mp);
    dbasis1.uniformRefine(3);
    gsExprAssembler<real_t> B(1,1);
    B.setIntegrationElements(dbasis1); auto G = B.getMap(mp);
    auto v = B.getSpace(dbasis1); v.setup(bc, dirichlet::interpolation, 0);
    B.initSystem();
    auto dJ = normalDeriv(v.jump(), G.left(), 1);
    B.assembleSkeleton( dJ*dJ.tr() );
    B.initSystem();
    CHECK(!throwsWithCerr([&]{ B.assemble(v*v.tr()); }, "jump()/avg()"));
    CHECK(B.matrix().norm() > 0);
}

} // SUITE(gsSkeletonGhost_test)
