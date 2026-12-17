/** @file gsDirichletValues_test.cpp

    @brief Tests for strongly imposed Dirichlet values.

    Coverage per basis:
    - plain THB: legacy assembler with quasiInterpolation (legacy_thb_poisson);
      expression assembler with interpolation of homogeneous data only, and the
      rejections of non-homogeneous data and of invalid configurations (throws);
    - rational THB: expression assembler with quasiInterpolation
      (rationalTHB_trace_nonUnitDomain_vector);
    - NURBS: expression assembler with interpolation and quasiInterpolation
      (nurbs_curvedPatch_physicalTrace);
    - 1-D B-spline: expression l2Projection end values (l2Projection_1d_endValues);
    - 1-D THB: the end-point rule for expression interpolation and quasiInterpolation, and
      expression l2Projection (oneDim_endPoint_rule); legacy interpolation,
      quasiInterpolation and l2Projection (legacy_oneDim_endPoint);
    - 1-D unclamped B-spline: rejection by expression interpolation and quasiInterpolation
      (oneDim_endPoint_rule);
    - two-patch tensor B-splines with a single spline as data on patch 1:
      expression interpolation and quasiInterpolation, and legacy
      quasiInterpolation (nurbs_curvedPatch_physicalTrace).
    The prescribed values for the trace of a spline of the space are compared with
    its coefficients (legacy_thb_poisson instead measures the pointwise error of
    the discrete solution); invalid configurations must throw.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
*/

#include "gismo_unittest.h"

SUITE(gsDirichletValues_test)
{

    // Property: quasiInterpolation reproduces the parametric trace of a 2-component rational
    // THB spline (genuine weights, non-unit domain) coefficient-wise; component r of the dofs
    // comes from component r of the data. Reference: the trace of sum_i c_i w_i T_i / W
    // has the coefficients c_i. Tolerance 1e-11: round-off of the local solves.
    TEST(rationalTHB_trace_nonUnitDomain_vector)
    {
        // Cubic basis on [0,4]^2 (unit knot spans), refined in [2,4]^2 and then
        // in [3,4]^2 so that the east and north boundary bases are of mixed level.
        gsKnotVector<real_t> kv(0.0, 4.0, 3, 4);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsTHBSplineBasis<2,real_t> thb(tb);
        gsMultiPatch<real_t> mp;
        mp.addPatch( gsTensorBSpline<2,real_t>(tb, tb.anchors().transpose()) );
        gsMatrix<real_t> box(2,2);
        box << 2, 4,
               2, 4;
        thb.refine(box);
        box << 3, 4,
               3, 4;
        thb.refine(box);

        // Weights 1.25 + 0.75 sin(1.3 i + 0.1) in [0.5,2].
        gsRationalTHBSplineBasis<2,real_t> rthb(thb);
        gsMatrix<real_t> W(thb.size(), 1);
        for (index_t i = 0; i != W.rows(); ++i)
            W(i,0) = 1.25 + 0.75 * math::sin(1.3 * (real_t)i + 0.1);
        rthb.setWeights(W);

        // Premise: the refinement reaches the east side, otherwise the boundary
        // basis would be a plain tensor basis and the hierarchical code path
        // would not be exercised.
        CHECK( rthb.boundaryBasis(boundary::east)->size()
               > tb.boundaryBasis(boundary::east)->size() );

        // Distinct columns, so that a swap of components is visible.
        gsMatrix<real_t> pc(rthb.size(), 2);
        for (index_t i = 0; i != pc.rows(); ++i)
        {
            pc(i,0) = math::sin(0.7 * (real_t)i + 0.3);
            pc(i,1) = math::cos(1.1 * (real_t)i + 0.5);
        }
        gsGeometry<real_t>::uPtr spline = rthb.makeGeometry(pc);

        // Parametric data on all four sides, applied to both components.
        gsBoundaryConditions<real_t> bc;
        bc.setGeoMap(mp);
        for (boxSide s = boxSide::getFirst(2); s < boxSide::getEnd(2); ++s)
            bc.addCondition(0, s, condition_type::dirichlet, *spline, 0, true, -1);

        // A 2-component expression-assembler space on the rational THB basis; its Dirichlet
        // dofs are computed by quasiInterpolation.
        gsMultiBasis<real_t> mbR(rthb);
        gsExprAssembler<real_t> A(1,1);
        A.setIntegrationElements(mbR);
        gsExprAssembler<real_t>::space u = A.getSpace(mbR, 2, 0);
        u.setup(bc, dirichlet::quasiInterpolation, 0);

        // Every dof of every boundary function, both components, equals the
        // coefficient of the data spline.
        index_t nCompared = 0;
        for (boxSide s = boxSide::getFirst(2); s < boxSide::getEnd(2); ++s)
        {
            const gsMatrix<index_t> idx = rthb.boundary(s);
            for (index_t l = 0; l != idx.rows(); ++l)
                for (index_t r = 0; r != 2; ++r)
                {
                    const real_t dof = u.fixedPart().at( u.mapper().bindex(idx(l,0), 0, r) );
                    CHECK_CLOSE(pc(idx(l,0), r), dof, 1e-11);
                    ++nCompared;
                }
        }
        // Guards against a vacuous pass: empty boundary index lists would make the loop
        // above compare nothing.
        CHECK( nCompared > 0 );
    }

    // Property: physical 2-component data on a curved NURBS patch with genuine weights is
    // evaluated at the mapped points, and component r is taken from data column r, by both
    // interpolation and quasiInterpolation. Reference: for affine g, g o G = sum_i g(cp_i) w_i B_i / W
    // (affine invariance and partition of unity of the rational basis), so g(cp_i) are the exact
    // dofs. Tolerances: 1e-8 for interpolation (iterative BiCGSTAB-ILUT solve in
    // gsBasis::interpolateData), 1e-11 for the direct local solves of quasiInterpolation.
    //
    // Property: a single spline (one gsGeometry, one piece) serving as parametric data on
    // patch 1 of a two-patch problem is reproduced by expression interpolation, expression
    // quasiInterpolation and legacy quasiInterpolation. Reference: the trace of a spline of
    // the space has that spline's coefficients. Tolerances as above (legacy quasiInterpolation
    // runs the same local solves as the expression one: 1e-11).
    TEST(nurbs_curvedPatch_physicalTrace)
    {
        // Quarter annulus (degree 1x2, weights not all one), refined together
        // with its coefficients and weights, so that cp matches the unknown's basis.
        gsMultiPatch<real_t> mp( *gsNurbsCreator<real_t>::NurbsQuarterAnnulus(1,2) );
        mp.uniformRefine();
        gsMultiBasis<real_t> mb(mp);
        const gsMatrix<real_t> & cp = mp.patch(0).coefs();
        // The dofs are indexed through the NURBS basis's boundary(s), so the test needs the
        // concrete type; the early return keeps a failed cast from dereferencing null.
        const gsTensorNurbsBasis<2,real_t> * nurbs =
            dynamic_cast<const gsTensorNurbsBasis<2,real_t>*>(&mb.basis(0));
        CHECK( nurbs != nullptr );
        if (nurbs == nullptr) return;
        // Premise: the basis is genuinely rational (with all weights 1 it is a polynomial basis
        // and the rational evaluation is not exercised). NurbsQuarterAnnulus has middle-row weights
        // 1/sqrt(2) in the degree-2 direction; one uniform refinement turns the row 1, 1/sqrt(2), 1
        // into 1, (1+1/sqrt(2))/2, (1+1/sqrt(2))/2, 1, so max|w-1| = (1-1/sqrt(2))/2 = 0.146.
        // 1e-3 is two orders of magnitude below that and only rejects an all-ones weight vector.
        CHECK( (nurbs->weights().array() - 1).abs().maxCoeff() > 1e-3 );

        // Two distinct, non-proportional affine components of physical data.
        gsFunctionExpr<real_t> g("1 + 2*x - 3*y", "-2 + x + 4*y", 2);
        gsBoundaryConditions<real_t> bc;
        bc.setGeoMap(mp);
        for (boxSide s = boxSide::getFirst(2); s < boxSide::getEnd(2); ++s)
            bc.addCondition(0, s, condition_type::dirichlet, &g, 0, false, -1);

        // The two methods under test and their tolerances (origins in the header above).
        const dirichlet::values methods[2] = { dirichlet::interpolation,
                                               dirichlet::quasiInterpolation };
        const real_t tols[2] = { 1e-8, 1e-11 };
        for (index_t m = 0; m != 2; ++m)
        {
            // A fresh assembler and 2-component space per method; the Dirichlet dofs are
            // computed by methods[m].
            gsExprAssembler<real_t> A(1,1);
            A.setIntegrationElements(mb);
            gsExprAssembler<real_t>::space u = A.getSpace(mb, 2, 0);
            u.setup(bc, methods[m], 0);

            // Every dof of every boundary function, both components, equals the value of the
            // affine data at the control point (the reference of the header above).
            index_t nCompared = 0;
            for (boxSide s = boxSide::getFirst(2); s < boxSide::getEnd(2); ++s)
            {
                const gsMatrix<index_t> idx = nurbs->boundary(s);
                for (index_t l = 0; l != idx.rows(); ++l)
                {
                    const index_t i = idx(l,0);
                    CHECK_CLOSE(1 + 2*cp(i,0) - 3*cp(i,1),
                                u.fixedPart().at( u.mapper().bindex(i, 0, 0) ), tols[m]);
                    CHECK_CLOSE(-2 + cp(i,0) + 4*cp(i,1),
                                u.fixedPart().at( u.mapper().bindex(i, 0, 1) ), tols[m]);
                    ++nCompared;
                }
            }
            // Guards against a vacuous pass: empty boundary index lists would make the loop
            // above compare nothing.
            CHECK( nCompared > 0 );
        }

        // Two unit squares side by side: patch 0 is [0,1]x[0,1], patch 1 is [1,2]x[0,1], and
        // the west side of patch 1 is the interface. Degree 2 with two elements per direction,
        // so the east side has interior dofs.
        gsMultiPatch<real_t> mp2 = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1);
        gsMultiBasis<real_t> mb2(mp2);
        mb2.degreeElevate();
        mb2.uniformRefine();

        // Data: one spline of patch 1's space. It is a single gsGeometry, not a multipatch, so
        // it has exactly one piece and is used on patch 1 only; it is parametric, so no
        // geometry map is needed. Dirichlet data is set on patch 1 east only, not on the interface.
        gsMatrix<real_t> c(mb2.basis(1).size(), 1);
        for (index_t i = 0; i != c.rows(); ++i)
            c(i,0) = math::sin(0.7*(real_t)i + 0.3);
        gsGeometry<real_t>::uPtr d = mb2.basis(1).makeGeometry(c);
        gsBoundaryConditions<real_t> bc2;
        bc2.addCondition(1, boundary::east, condition_type::dirichlet, *d, 0, true);
        const gsMatrix<index_t> east = mb2.basis(1).boundary(boundary::east);

        // Expression assembler, both methods: the trace of a spline of the space has that
        // spline's coefficients, so every east dof of patch 1 equals the coefficient of d
        // (tolerances as above).
        for (index_t m = 0; m != 2; ++m)
        {
            gsExprAssembler<real_t> A(1,1);
            A.setIntegrationElements(mb2);
            gsExprAssembler<real_t>::space u = A.getSpace(mb2, 1, 0);
            u.setup(bc2, methods[m], 0);
            for (index_t l = 0; l != east.rows(); ++l)
                CHECK_CLOSE(c(east(l,0),0),
                            u.fixedPart().at( u.mapper().bindex(east(l,0), 1, 0) ), tols[m]);
        }

        // Legacy assembler with quasiInterpolation: the Dirichlet dofs are computed in assemble()
        // and indexed through the system's column mapper; the same local solves give 1e-11.
        gsFunctionExpr<real_t> f0("0", 2);
        gsPoissonAssembler<real_t> PA(mp2, mb2, bc2, f0);
        PA.options().setInt("DirichletValues", dirichlet::quasiInterpolation);
        PA.refresh();
        PA.assemble();
        for (index_t l = 0; l != east.rows(); ++l)
            CHECK_CLOSE(c(east(l,0),0),
                        PA.fixedDofs()( PA.system().colMapper(0).bindex(east(l,0), 1), 0 ), 1e-11);
    }

    // Property: the legacy assembler solves Poisson exactly on a THB patch with
    // quasiInterpolation, and its default method (interpolation) throws on THB.
    // Reference: u = 1 + y - 2y^2 + y^3, source 4 - 6y, u in the THB space. Tolerance 1e-10:
    // solver and quadrature round-off.
    TEST(legacy_thb_poisson)
    {
        // Cubic 4x4-element tensor basis on the unit square (identity map), THB-refined in
        // [0,1/2]^2, so the west and south boundary bases are mixed-level. The cubic g lies in
        // the space, which is what makes the discrete solution exact.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 4);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsTHBSplineBasis<2,real_t> thb(tb);
        gsMultiPatch<real_t> mp;
        mp.addPatch( gsTensorBSpline<2,real_t>(tb, tb.anchors().transpose()) );
        gsMatrix<real_t> box(2,2);
        box << 0, 0.5, 0, 0.5;
        thb.refine(box);
        gsMultiBasis<real_t> mb(thb);
        mb.setTopology(mp);

        // Exact solution g as Dirichlet data on all four sides, and its source f = -g''.
        gsFunctionExpr<real_t> g("1 + y - 2*y^2 + y^3", 2);
        const gsFunctionExpr<real_t> f("4 - 6*y", 2);
        gsBoundaryConditions<real_t> bc;
        for (boxSide s = boxSide::getFirst(2); s < boxSide::getEnd(2); ++s)
            bc.addCondition(0, s, condition_type::dirichlet, &g);
        bc.setGeoMap(mp);

        // The Dirichlet dofs are computed in assemble(), where the default
        // method rejects the hierarchical basis.
        gsPoissonAssembler<real_t> PD(mp, mb, bc, f);
        CHECK_THROW( PD.assemble(), std::runtime_error );

        gsPoissonAssembler<real_t> PA(mp, mb, bc, f);
        PA.options().setInt("DirichletValues", dirichlet::quasiInterpolation);
        PA.refresh();
        PA.assemble();
        // The system is symmetric positive definite: solve it directly and assemble the
        // solution, Dirichlet dofs included, as a multipatch.
        gsSparseSolver<real_t>::SimplicialLDLT solver;
        solver.compute( PA.matrix() );
        const gsMatrix<real_t> solVector = solver.solve( PA.rhs() );
        gsMultiPatch<real_t> sol;
        PA.constructSolution(solVector, sol);

        // Exact solution on an 11x11 grid (identity map: parameter = physical point).
        const index_t n = 11;
        gsMatrix<real_t> pts(2, n*n);
        for (index_t i = 0; i != n; ++i)
            for (index_t j = 0; j != n; ++j)
            {
                pts(0, i*n+j) = (real_t)i / (n-1);
                pts(1, i*n+j) = (real_t)j / (n-1);
            }
        const real_t maxErr = (sol.patch(0).eval(pts) - g.eval(pts)).cwiseAbs().maxCoeff();
        CHECK_CLOSE(0.0, maxErr, 1e-10);
    }

    // Property: invalid configurations throw, each carrying exactly one defect, and the
    // valid twin of (b) does not: interpolation of homogeneous data on the same THB basis
    // is accepted and writes exact zeros. The only comparison (the zero check) is exact, so
    // there is no tolerance. Cases and their passing twins:
    //  (a) physical data without a geometry map; twin: nurbs_curvedPatch_physicalTrace (its
    //      quasiInterpolation run: expression-path QI with physical data and a map);
    //  (b) interpolation on a THB basis, data scalar and map present; twin:
    //      nurbs_curvedPatch_physicalTrace (interpolation on NURBS), and the homogeneous
    //      case below (same THB basis and method, no boundary basis needed);
    //  (c) 3-component data for a 2-component unknown, map present, for interpolation and QI;
    //      twin: nurbs_curvedPatch_physicalTrace (2-component physical data). The setup requires
    //      the data's target dimension to equal the unknown's dimension exactly when no
    //      component is given, so too many components is rejected as well as too few.
    TEST(throws)
    {
        // One patch, its tensor basis and a THB basis refined in [0,1/2]^2 over it, both
        // multibases with the patch's topology.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 4);
        gsTensorBSplineBasis<2,real_t> tb(kv, kv);
        gsTHBSplineBasis<2,real_t> thb(tb);
        gsMultiPatch<real_t> mp;
        mp.addPatch( gsTensorBSpline<2,real_t>(tb, tb.anchors().transpose()) );
        gsMatrix<real_t> box(2,2);
        box << 0, 0.5, 0, 0.5;
        thb.refine(box);
        gsMultiBasis<real_t> mbTb(tb), mbThb(thb);
        mbTb.setTopology(mp);
        mbThb.setTopology(mp);

        // Scalar data g1 for a scalar space and 3-component data g3 for a 2-component space.
        gsFunctionExpr<real_t> g1("1 + 2*x + 3*y", 2);
        gsFunctionExpr<real_t> g3("x", "y", "x*y", 2);

        // (a) physical data, no geoMap, matching dimensions.
        gsBoundaryConditions<real_t> bcNoMap;
        bcNoMap.addCondition(0, boundary::west, condition_type::dirichlet, &g1, 0, false, -1);
        // (b) scalar data and (c) 3-component data, with geoMap.
        gsBoundaryConditions<real_t> bc1, bc3;
        bc1.setGeoMap(mp);
        bc3.setGeoMap(mp);
        bc1.addCondition(0, boundary::west, condition_type::dirichlet, &g1, 0, false, -1);
        bc3.addCondition(0, boundary::west, condition_type::dirichlet, &g3, 0, false, -1);

        // A scalar space on the THB basis and 2-component spaces on the tensor and THB bases.
        gsExprAssembler<real_t> A1(1,1), A2(1,1), A3(1,1);
        A1.setIntegrationElements(mbThb);
        A2.setIntegrationElements(mbTb);
        A3.setIntegrationElements(mbThb);
        gsExprAssembler<real_t>::space uScalarThb = A1.getSpace(mbThb, 1, 0);
        gsExprAssembler<real_t>::space uVecTb  = A2.getSpace(mbTb, 2, 0);
        gsExprAssembler<real_t>::space uVecThb = A3.getSpace(mbThb, 2, 0);

        CHECK_THROW( uScalarThb.setup(bcNoMap, dirichlet::quasiInterpolation, 0), std::runtime_error ); // (a)
        CHECK_THROW( uScalarThb.setup(bc1, dirichlet::interpolation, 0), std::runtime_error );          // (b)
        CHECK_THROW( uVecTb.setup(bc3, dirichlet::interpolation, 0), std::runtime_error );              // (c), interpolation
        CHECK_THROW( uVecThb.setup(bc3, dirichlet::quasiInterpolation, 0), std::runtime_error );        // (c), QI

        // Passing twin of (b): homogeneous data (null function) needs no boundary basis, so
        // interpolation accepts the THB basis and no geometry map is needed. A fresh assembler
        // and space keep the throwing setups above out of it. An exception escaping setup()
        // fails the test, so the call itself is the no-throw check.
        gsBoundaryConditions<real_t> bc0;
        for (boxSide s = boxSide::getFirst(2); s < boxSide::getEnd(2); ++s)
            bc0.addCondition(0, s, condition_type::dirichlet, NULL);
        gsExprAssembler<real_t> A0(1,1);
        A0.setIntegrationElements(mbThb);
        gsExprAssembler<real_t>::space u0 = A0.getSpace(mbThb, 1, 0);
        u0.setup(bc0, dirichlet::interpolation, 0);
        // Premise: there are Dirichlet dofs to check.
        CHECK( u0.mapper().boundarySize() > 0 );
        // Homogeneous data writes exact zeros into every eliminated dof.
        CHECK( u0.fixedPart().rows() == u0.mapper().boundarySize() );
        CHECK( u0.fixedPart().isZero(0) );
    }

    // Property: the expression l2 projection on a 1-D B-spline patch gives the data value at
    // both ends, parametric and physical. Reference: 2 + 3x lies in the space; with the
    // geometry x = 1 + 2 xi the end values are 2, 5 (parametric) and 5, 11 (physical).
    // Tolerance 1e-12 relative: each side contributes one dof with a 1x1 positive boundary
    // mass block, so the system is diagonal and the solve is exact up to round-off.
    TEST(l2Projection_1d_endValues)
    {
        // Quadratic B-spline basis on [0,1], clamped ends, four elements.
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsBSplineBasis<real_t> bs(kv);

        // Geometry x = 1 + 2 xi on [0,1].
        gsKnotVector<real_t> lkv(0.0, 1.0, 0, 2);
        gsBSplineBasis<real_t> lb(lkv);
        gsMatrix<real_t> c(2,1);
        c << 1, 3;
        gsMultiPatch<real_t> mp;
        mp.addPatch( gsBSpline<real_t>(lb, c) );
        gsFunctionExpr<real_t> g("2+3*x", 1);

        // Index of the end function on each side; its fixed dof is checked below.
        const index_t w = bs.boundary(boundary::west)(0,0);
        const index_t e = bs.boundary(boundary::east)(0,0);
        // Physical (param = 0) and parametric (param = 1) data on both sides, dofs by l2Projection; each end dof must equal the data at its end point.
        for (index_t param = 0; param != 2; ++param)
        {
            gsBoundaryConditions<real_t> bc;
            bc.setGeoMap(mp);
            bc.addCondition(0, boundary::west, condition_type::dirichlet, &g, 0, param != 0, -1);
            bc.addCondition(0, boundary::east, condition_type::dirichlet, &g, 0, param != 0, -1);

            gsMultiBasis<real_t> mb(bs);
            gsExprAssembler<real_t> A(1,1);
            A.setIntegrationElements(mb);
            gsExprAssembler<real_t>::space u = A.getSpace(mb, 1, 0);
            u.setup(bc, dirichlet::l2Projection, 0);

            const real_t expW = param ? 2.0 : 5.0;
            const real_t expE = param ? 5.0 : 11.0;
            CHECK_CLOSE(expW, u.fixedPart().at( u.mapper().bindex(w, 0, 0) ), 1e-12 * expW);
            CHECK_CLOSE(expE, u.fixedPart().at( u.mapper().bindex(e, 0, 0) ), 1e-12 * expE);
        }
    }

    // Property: on a 1-D THB basis refined at both ends, interpolation, quasiInterpolation and
    // l2Projection give the data value at each end point, parametric and physical; interpolation
    // and quasiInterpolation reject an unclamped basis. Reference: a clamped end function is 1
    // at its end point, so the dof is cos(x)+x^2 at x = 0, 1 (parametric) or at the geometry
    // coefficient of the end function (physical). Interpolation and quasiInterpolation get it
    // from the end-point rule, l2Projection from the point quadrature on the degenerate
    // boundary element. Tolerance: 1e-13 absolute for interpolation and quasiInterpolation, one
    // data evaluation; 1e-12 relative for l2Projection, whose 1-D boundary mass system is
    // diagonal (one dof per side) and solved exactly up to round-off. The expected values lie
    // between 1 and about 25, away from zero.
    TEST(oneDim_endPoint_rule)
    {
        // Quadratic 4-element B-spline basis, THB refined on [0,0.25] and [0.75,1].
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsBSplineBasis<real_t> bs(kv);
        gsTHBSplineBasis<1,real_t> thb(bs);
        gsMatrix<real_t> box(1,2);
        box << 0.0, 0.25;
        thb.refine(box);
        box << 0.75, 1.0;
        thb.refine(box);

        // Premise: both end functions belong to level 1.
        const index_t w = thb.boundary(boundary::west)(0,0);
        const index_t e = thb.boundary(boundary::east)(0,0);
        CHECK_EQUAL( 1, thb.levelOf(w) );
        CHECK_EQUAL( 1, thb.levelOf(e) );

        // Geometry with coefficients 2 + 3 anchors.
        const gsMatrix<real_t> coefs = (2 + 3 * thb.anchors().array()).matrix().transpose();
        gsMultiPatch<real_t> mp;
        mp.addPatch( thb.makeGeometry(coefs) );
        const real_t cw = coefs(w,0), ce = coefs(e,0);

        // Dirichlet data cos(x)+x^2 and the three expression methods under test.
        gsFunctionExpr<real_t> g("cos(x)+x^2", 1);
        const index_t methods[3] = { dirichlet::interpolation,       // 101
                                     dirichlet::quasiInterpolation,  // 104
                                     dirichlet::l2Projection };      // 102
        // Each method with physical (param = 0) and parametric (param = 1) data on both sides; each end dof must equal the data at x = cw, ce (physical) or x = 0, 1 (parametric).
        for (index_t param = 0; param != 2; ++param)
            for (index_t m = 0; m != 3; ++m)
            {
                gsBoundaryConditions<real_t> bc;
                bc.setGeoMap(mp);
                bc.addCondition(0, boundary::west, condition_type::dirichlet, &g, 0, param != 0, -1);
                bc.addCondition(0, boundary::east, condition_type::dirichlet, &g, 0, param != 0, -1);

                gsMultiBasis<real_t> mb(thb);
                gsExprAssembler<real_t> A(1,1);
                A.setIntegrationElements(mb);
                gsExprAssembler<real_t>::space u = A.getSpace(mb, 1, 0);
                u.setup(bc, methods[m], 0);

                const real_t expW = param ? math::cos(0.0) + 0.0 : math::cos(cw) + cw*cw;
                const real_t expE = param ? math::cos(1.0) + 1.0 : math::cos(ce) + ce*ce;
                const bool l2 = methods[m] == dirichlet::l2Projection;
                const real_t tolW = l2 ? 1e-12 * math::abs(expW) : 1e-13;
                const real_t tolE = l2 ? 1e-12 * math::abs(expE) : 1e-13;
                CHECK_CLOSE(expW, u.fixedPart().at( u.mapper().bindex(w, 0, 0) ), tolW);
                CHECK_CLOSE(expE, u.fixedPart().at( u.mapper().bindex(e, 0, 0) ), tolE);
            }

        // Unclamped quadratic basis (end multiplicity 1): its end function is not 1 at the end
        // point, so the end-point rule must refuse it. The only defect is the unclamped basis;
        // the clamped loop above is the passing twin. The parametric condition needs no
        // geometry map here. l2Projection is not tested: it has no clamping check, and on this
        // map-less condition it would throw for the missing map instead.
        gsKnotVector<real_t> kvU(0.0, 1.0, 5, 1, 1, 2);
        gsBSplineBasis<real_t> ub(kvU);
        gsMultiBasis<real_t> mbU(ub);
        gsBoundaryConditions<real_t> bcU;
        bcU.addCondition(0, boundary::west, condition_type::dirichlet, &g, 0, true, -1);
        gsExprAssembler<real_t> AU(1,1);
        AU.setIntegrationElements(mbU);
        gsExprAssembler<real_t>::space uU = AU.getSpace(mbU, 1, 0);
        CHECK_THROW( uU.setup(bcU, dirichlet::interpolation, 0), std::runtime_error );
        CHECK_THROW( uU.setup(bcU, dirichlet::quasiInterpolation, 0), std::runtime_error );
    }

    // Property: the legacy assembler gives the data value at each end point of a 1-D THB patch
    // for interpolation, quasiInterpolation and l2Projection, parametric and physical.
    // Its interpolation run is the only unit test that reaches the 1-D branch of the legacy
    // computeDirichletDofsIntpl. Reference and tolerances as in oneDim_endPoint_rule: the end dof
    // is cos(x)+x^2 at the end point (1e-13 absolute for interpolation and quasiInterpolation,
    // one data evaluation; 1e-12 relative for l2Projection, diagonal 1-D boundary mass system).
    TEST(legacy_oneDim_endPoint)
    {
        // The THB basis of oneDim_endPoint_rule: quadratic, four elements, refined on [0,0.25] and [0.75,1].
        gsKnotVector<real_t> kv(0.0, 1.0, 3, 3);
        gsBSplineBasis<real_t> bs(kv);
        gsTHBSplineBasis<1,real_t> thb(bs);
        gsMatrix<real_t> box(1,2);
        box << 0.0, 0.25;
        thb.refine(box);
        box << 0.75, 1.0;
        thb.refine(box);

        // End functions and the geometry 2 + 3 anchors; cw, ce are its values at the end points.
        const index_t w = thb.boundary(boundary::west)(0,0);
        const index_t e = thb.boundary(boundary::east)(0,0);
        const gsMatrix<real_t> coefs = (2 + 3 * thb.anchors().array()).matrix().transpose();
        gsMultiPatch<real_t> mp;
        mp.addPatch( thb.makeGeometry(coefs) );
        const real_t cw = coefs(w,0), ce = coefs(e,0);

        // Dirichlet data cos(x)+x^2, zero source, and the three legacy methods under test.
        gsFunctionExpr<real_t> g("cos(x)+x^2", 1);
        const gsFunctionExpr<real_t> f("0", 1);
        const index_t methods[3] = { dirichlet::interpolation,       // 101: computeDirichletDofsIntpl, 1-D branch
                                     dirichlet::quasiInterpolation,  // 104: computeDirichletDofsQuasiIntpl
                                     dirichlet::l2Projection };      // 102: computeDirichletDofsL2Proj
        // Each method with physical (param = 0) and parametric (param = 1) data on both sides; assemble() computes the fixed dofs, and each end dof must equal the data at its end point.
        for (index_t param = 0; param != 2; ++param)
            for (index_t m = 0; m != 3; ++m)
            {
                gsBoundaryConditions<real_t> bc;
                bc.setGeoMap(mp);
                bc.addCondition(0, boundary::west, condition_type::dirichlet, &g, 0, param != 0, -1);
                bc.addCondition(0, boundary::east, condition_type::dirichlet, &g, 0, param != 0, -1);
                gsMultiBasis<real_t> mb(thb);

                gsPoissonAssembler<real_t> pa(mp, mb, bc, f);
                pa.options().setInt("DirichletValues", methods[m]);
                pa.refresh();
                pa.assemble();

                const real_t expW = param ? math::cos(0.0) + 0.0 : math::cos(cw) + cw*cw;
                const real_t expE = param ? math::cos(1.0) + 1.0 : math::cos(ce) + ce*ce;
                const bool l2 = methods[m] == dirichlet::l2Projection;
                const real_t tolW = l2 ? 1e-12 * math::abs(expW) : 1e-13;
                const real_t tolE = l2 ? 1e-12 * math::abs(expE) : 1e-13;
                CHECK_CLOSE(expW, pa.fixedDofs(0)( pa.system().colMapper(0).bindex(w, 0, 0), 0 ), tolW);
                CHECK_CLOSE(expE, pa.fixedDofs(0)( pa.system().colMapper(0).bindex(e, 0, 0), 0 ), tolE);
            }
    }

}
