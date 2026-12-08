/** @file gsPreconditioner_test.cpp

    @brief Tests for various preconditioners for Poisson problems.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): J. Sogn, S. Takacs
*/

#include "gismo_unittest.h"
#include <gsSolver/gsSolverUtils.h>
#include <sstream>

using namespace gismo;

void runPreconditionerTest( index_t testcase )
{
    // Define Geometry
    gsMultiPatch<> mp( *gsNurbsCreator<>::NurbsQuarterAnnulus() );

    // Create mulibasis
    gsMultiBasis<> mb(mp);

    // Refine multibais
    const index_t numRefine = 4;
    for (int i = 0; i < numRefine; ++i)
        mb.uniformRefine();

    // Define Boundary conditions
    gsConstantFunction<> one(1,mp.geoDim());
    gsBoundaryConditions<> bc;
    bc.addCondition( boundary::west,  condition_type::neumann,   &one );
    bc.addCondition( boundary::east,  condition_type::neumann,   &one );
    bc.addCondition( boundary::south, condition_type::neumann,   &one );
    bc.addCondition( boundary::north, condition_type::dirichlet, &one );

    // Initilize Assembler and assemble
    gsOptionList opt = gsAssembler<>::defaultOptions();
    gsPoissonAssembler<> assembler(
        mp,
        mb,
        bc,
        one,
        (dirichlet::strategy) opt.getInt("DirichletStrategy"),
        (iFace::strategy) opt.getInt("InterfaceStrategy")
        );

    assembler.assemble();
    gsSparseMatrix<> mat = assembler.matrix();
    gsMatrix<> rhs = assembler.rhs();
    gsMatrix<> sol;
    sol.setRandom(rhs.rows(), rhs.cols());

    if (testcase==0)
    {
        gsConjugateGradient<> solver(mat, makeJacobiOp(mat));
        solver.setTolerance( 1.e-8 );
        solver.setMaxIterations( 110 );
        solver.solve(rhs,sol);
        CHECK ( solver.error() <= solver.tolerance() );
    }
    else if (testcase==1)
    {
        gsConjugateGradient<> solver(mat, makeSymmetricGaussSeidelOp(mat));
        solver.setTolerance( 1.e-8 );
        solver.setMaxIterations( 35 );
        solver.solve(rhs,sol);
        CHECK ( solver.error() <= solver.tolerance() );
    }
    else if (testcase==2)
    {
        gsConjugateGradient<> solver(mat, gsPatchPreconditionersCreator<>::fastDiagonalizationOp(mb[0],bc));
        solver.setTolerance( 1.e-8 );
        solver.setMaxIterations( 35 );
        solver.solve(rhs,sol);
        CHECK ( solver.error() <= solver.tolerance() );
    }
    else if (testcase==3)
    {
        const real_t h = mb[0].getMinCellLength();
        gsGenericAssembler<> gAssembler(mp,mb,opt,&bc);
        mat += (1/(h*h)) * gAssembler.assembleMass();
        gsConjugateGradient<> solver(mat, gsPatchPreconditionersCreator<>::subspaceCorrectedMassSmootherOp(mb[0],bc));
        solver.setTolerance( 1.e-8 );
        solver.setMaxIterations( 50 );
        solver.solve(rhs,sol);
        CHECK ( solver.error() <= solver.tolerance() );
    }
}


SUITE(gsPreconditioner_test)
{

    TEST(gsJacobiPreconditioner_test)
    {
        runPreconditionerTest(0);
    }
    TEST(gsSymmetricGaussSeidelPreconditioner_test)
    {
        runPreconditionerTest(1);
    }
    TEST(gsFastDiagonalizationPreconditioner_test)
    {
        runPreconditionerTest(2);
    }
    TEST(gsSubspaceCorrectedMassPreconditioner_test)
    {
        runPreconditionerTest(3);
    }

    TEST(gsFastDiagonalizationAnisotropic_test)
    {
        // Define Geometry
        gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineCube(1) );

        // Create multibasis with different sizes in the directions
        gsMultiBasis<> mb(mp);
        mb.setDegree(3);
        mb.uniformRefine();
        dynamic_cast< gsTensorBSplineBasis<3>& >(mb[0]).component(1).uniformRefine();

        // Define Boundary conditions
        gsConstantFunction<> one(1,mp.geoDim());
        gsBoundaryConditions<> bc;
        bc.addCondition( boundary::west, condition_type::dirichlet, &one );
        bc.addCondition( boundary::back, condition_type::dirichlet, &one );

        gsOptionList opt = gsAssembler<>::defaultOptions();
        gsVector<> beta(3);
        beta << 0.7, 3, 11;
        const real_t alpha = 0.25;

        // Reference: Kronecker sum of the univariate matrices
        std::vector< gsSparseMatrix<> > M(3), S(3);
        for (index_t k=0; k!=3; ++k)
        {
            gsBoundaryConditions<> bc1;
            if (k==0) bc1.addCondition( boundary::west, condition_type::dirichlet, &one );
            if (k==2) bc1.addCondition( boundary::east, condition_type::dirichlet, &one );
            M[k] = gsPatchPreconditionersCreator<>::massMatrix(mb[0].component(k),bc1,opt);
            S[k] = gsPatchPreconditionersCreator<>::stiffnessMatrix(mb[0].component(k),bc1,opt,0,1);
        }
        gsSparseMatrix<> mat = beta[0] * M[2].kron(M[1]).kron(S[0]);
        mat += beta[1] * M[2].kron(S[1]).kron(M[0]);
        mat += beta[2] * S[2].kron(M[1]).kron(M[0]);
        mat += alpha * M[2].kron(M[1]).kron(M[0]);

        gsLinearOperator<>::Ptr fd = gsPatchPreconditionersCreator<>::fastDiagonalizationOp(mb[0],bc,opt,alpha,beta);

        gsMatrix<> x, y, z;
        x.setRandom(mat.rows(),2);
        y = mat * x;
        fd->apply(y,z);
        CHECK ( (z-x).norm() <= 1.e-10 * x.norm() );
    }

    TEST(gsFastDiagonalizationElasticity_test)
    {
        const real_t lambda = 0.5769, mu = 0.3846; // Young's modulus 1, Poisson's ratio 0.3

        for (index_t testcase=0; testcase!=2; ++testcase)
        {
            // Define Geometry: unit square or a box with aspect ratio 8
            gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineSquare(1) );
            if (testcase==1) mp.patch(0).coefs().col(0) *= 8;
            mp.computeTopology();

            // Create multibasis
            gsMultiBasis<> mb(mp,true);
            mb.setDegree(3);
            for (index_t i=0; i!=4; ++i)
                mb.uniformRefine();

            // Define Boundary conditions: clamped on one side
            gsConstantFunction<> zero(gsVector<>::Zero(2),2);
            gsBoundaryConditions<> bc;
            bc.addCondition( 0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            bc.setGeoMap(mp);

            // Assemble
            gsExprAssembler<> assembler(1,1);
            assembler.setIntegrationDomain(mb.domain());
            gsExprAssembler<>::geometryMap G = assembler.getMap(mp);
            gsExprAssembler<>::space u = assembler.getSpace(mb,2);
            u.setup(bc, dirichlet::l2Projection, 0);
            assembler.initSystem();
            auto jac = ijac(u,G);
            assembler.assemble(
                lambda * idiv(u,G) * idiv(u,G).tr() * meas(G)
                + mu * ( (jac.cwisetr() + jac) % jac.tr() ) * meas(G)
            );
            const gsSparseMatrix<>& mat = assembler.matrix();

            gsMatrix<> rhs, sol;
            rhs.setRandom(mat.rows(),1);
            sol.setZero(mat.rows(),1);

            gsOptionList opt = gsAssembler<>::defaultOptions();
            gsConjugateGradient<> solver(mat,
                gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(mb[0],bc,opt,lambda,mu,&mp.patch(0)));
            solver.setTolerance( 1.e-8 );
            solver.setMaxIterations( testcase==0 ? 40 : 60 );
            solver.solve(rhs,sol);
            CHECK ( solver.error() <= solver.tolerance() );
        }
    }

    TEST(gsFastDiagonalizationGeometry_test)
    {
        // On a box with a different grading in each direction, the matrix
        // |det J| J^{-1} J^{-T} is diagonal and its entries are products of
        // univariate functions. So, the operator with the geometry has to
        // be the inverse of the assembled stiffness matrix.
        for (index_t dim=2; dim!=4; ++dim)
        {
            // Define Geometry
            gsMultiPatch<> mp;
            if (dim==2) mp.addPatch( *gsNurbsCreator<>::BSplineSquare(1) );
            else        mp.addPatch( *gsNurbsCreator<>::BSplineCube(1) );
            mp.patch(0).degreeElevate(1);
            gsMatrix<>& coefs = mp.patch(0).coefs();
            coefs.col(0) = coefs.col(0).array().square().matrix();
            coefs.col(1) = ( 0.5 * (coefs.col(1).array() + coefs.col(1).array().square()) ).matrix();
            if (dim==3) coefs.col(2) *= 3;
            mp.computeTopology();

            // Create multibasis
            gsMultiBasis<> mb(mp,true);
            mb.setDegree(3);
            for (index_t i=0; i!=5-dim; ++i)
                mb.uniformRefine();

            // Define Boundary conditions
            gsConstantFunction<> zero(0,mp.geoDim());
            gsBoundaryConditions<> bc;
            bc.addCondition( 0, boundary::west,  condition_type::dirichlet, &zero );
            bc.addCondition( 0, boundary::north, condition_type::dirichlet, &zero );
            bc.setGeoMap(mp);

            // Assemble
            gsExprAssembler<> assembler(1,1);
            assembler.setIntegrationDomain(mb.domain());
            gsExprAssembler<>::geometryMap G = assembler.getMap(mp);
            gsExprAssembler<>::space u = assembler.getSpace(mb);
            u.setup(bc, dirichlet::l2Projection, 0);
            assembler.initSystem();
            assembler.assemble( igrad(u,G) * igrad(u,G).tr() * meas(G) );
            const gsSparseMatrix<>& mat = assembler.matrix();

            gsOptionList opt = gsAssembler<>::defaultOptions();
            gsLinearOperator<>::Ptr fd = gsPatchPreconditionersCreator<>::fastDiagonalizationOp(mb[0],mp.patch(0),bc,opt);

            gsMatrix<> x, y, z;
            x.setRandom(mat.rows(),2);
            y = mat * x;
            fd->apply(y,z);
            CHECK ( (z-x).norm() <= 1.e-8 * x.norm() );
        }
    }

    TEST(gsFastDiagonalizationElasticityAnnulus_test)
    {
        const real_t lambda = 0.5769, mu = 0.3846; // Young's modulus 1, Poisson's ratio 0.3

        // Define Geometry: the Jacobian varies along both directions
        gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineFatQuarterAnnulus(1,2) );
        mp.computeTopology();

        // Create multibasis
        gsMultiBasis<> mb(mp,true);
        mb.setDegree(3);
        for (index_t i=0; i!=4; ++i)
            mb.uniformRefine();

        // Define Boundary conditions: clamped on the inner arc
        gsConstantFunction<> zero(gsVector<>::Zero(2),2);
        gsBoundaryConditions<> bc;
        bc.addCondition( 0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
        bc.setGeoMap(mp);

        // Assemble
        gsExprAssembler<> assembler(1,1);
        assembler.setIntegrationDomain(mb.domain());
        gsExprAssembler<>::geometryMap G = assembler.getMap(mp);
        gsExprAssembler<>::space u = assembler.getSpace(mb,2);
        u.setup(bc, dirichlet::l2Projection, 0);
        assembler.initSystem();
        auto jac = ijac(u,G);
        assembler.assemble(
            lambda * idiv(u,G) * idiv(u,G).tr() * meas(G)
            + mu * ( (jac.cwisetr() + jac) % jac.tr() ) * meas(G)
        );
        const gsSparseMatrix<>& mat = assembler.matrix();

        gsMatrix<> rhs, sol;
        rhs.setRandom(mat.rows(),1);
        sol.setZero(mat.rows(),1);

        // One scaling factor per direction does not reach the tolerance
        // within this number of iterations
        gsOptionList opt = gsAssembler<>::defaultOptions();
        gsConjugateGradient<> solver(mat,
            gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(mb[0],bc,opt,lambda,mu,&mp.patch(0)));
        solver.setTolerance( 1.e-8 );
        solver.setMaxIterations( 35 );
        solver.solve(rhs,sol);
        CHECK ( solver.error() <= solver.tolerance() );
    }

    // A component with no Dirichlet side makes its block singular when
    // alpha is zero. The call fails. A positive mass shift keeps the
    // operator finite and SPD, with and without a geometry.
    TEST(gsFastDiagonalizationElasticitySingular_test)
    {
        const real_t lambda = 0.5769, mu = 0.3846;
        gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineSquare(1) );
        gsMultiBasis<> mb(mp,true);
        mb.setDegree(2);
        gsOptionList opt = gsAssembler<>::defaultOptions();
        gsBoundaryConditions<> none;
        std::vector< gsBoundaryConditions<> > per(2);
        gsConstantFunction<> zero(0.0,2);

        // GISMO_ENSURE prints to std::cerr before it throws.
        struct MuteOutput
        {
            MuteOutput() : m_cerr(std::cerr.rdbuf(m_sink.rdbuf()))
            { UnitTest::deactivate_output(); }
            ~MuteOutput()
            { UnitTest::reactivate_output(); std::cerr.rdbuf(m_cerr); }
            std::ostringstream m_sink;
            std::streambuf * m_cerr;
        };
        {
            MuteOutput mute;
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], none, opt, lambda, mu), std::runtime_error );
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], per, opt, lambda, mu, NULL, real_t(0)), std::runtime_error );
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], none, opt, lambda, mu, &mp.patch(0)), std::runtime_error );
            gsBoundaryConditions<> ux;
            ux.addCondition(0, boundary::west, condition_type::dirichlet, &zero, 0, false, 0);
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], ux, opt, lambda, mu), std::runtime_error );
            // Conditions on a non-zero patch are rejected, even with alpha > 0
            // or when patch 0 also has conditions.
            std::vector< gsBoundaryConditions<> > on1(2);
            on1[0].addCondition(1, boundary::west, condition_type::dirichlet, &zero, 0, false, 0);
            on1[1].addCondition(1, boundary::west, condition_type::dirichlet, &zero, 0, false, 1);
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], on1, opt, lambda, mu, NULL, real_t(0)), std::runtime_error );
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], on1, opt, lambda, mu, NULL, real_t(1)), std::runtime_error );
            gsBoundaryConditions<> multi;
            multi.addCondition(0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1);
            multi.addCondition(1, boundary::south, condition_type::dirichlet, &zero, 0, false, 1);
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], multi, opt, lambda, mu), std::runtime_error );
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], multi, opt, lambda, mu, NULL, real_t(1)), std::runtime_error );
            CHECK_THROW( gsPatchPreconditionersCreator<>::fastDiagonalizationOp(
                mb[0], mp.patch(0), multi, opt), std::runtime_error );
            gsVector<> beta(2);
            beta << 1, 1;
            CHECK_THROW( gsPatchPreconditionersCreator<>::fastDiagonalizationOp(
                mb[0], multi, opt, real_t(1), beta), std::runtime_error );

            // Negative mass shift alpha is rejected.
            gsBoundaryConditions<> valid;
            valid.addCondition(0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1);
            CHECK_THROW( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], valid, opt, lambda, mu, NULL, real_t(-1)), std::runtime_error );
            CHECK_THROW( gsPatchPreconditionersCreator<>::fastDiagonalizationOp(
                mb[0], valid, opt, real_t(-1), beta), std::runtime_error );
        }

        // Extracting a single patch from a multipatch set preserves component
        // indices (e.g. a roller side on component 1 only).
        {
            gsBoundaryConditions<> mpBc, p1Bc, directBc;
            mpBc.addCondition(0, boundary::east, condition_type::dirichlet, &zero, 0, false, -1);
            mpBc.addCondition(1, boundary::west, condition_type::dirichlet, &zero, 0, false, 0);
            mpBc.addCondition(1, boundary::south, condition_type::dirichlet, &zero, 0, false, 1);
            mpBc.getConditionsForPatch(1, p1Bc);

            directBc.addCondition(0, boundary::west, condition_type::dirichlet, &zero, 0, false, 0);
            directBc.addCondition(0, boundary::south, condition_type::dirichlet, &zero, 0, false, 1);

            gsLinearOperator<>::uPtr op1 = gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], p1Bc, opt, lambda, mu);
            gsLinearOperator<>::uPtr op0 = gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], directBc, opt, lambda, mu);
            CHECK_EQUAL( op0->rows(), op1->rows() );
            gsMatrix<> x, y0, y1;
            x.setRandom(op0->cols(), 1);
            op0->apply(x, y0);
            op1->apply(x, y1);
            CHECK ( (y0 - y1).norm() <= 1.e-12 * y0.norm() );
        }

        gsBoundaryConditions<> clamped;
        clamped.addCondition(0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1);
        CHECK ( gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
            mb[0], clamped, opt, lambda, mu)->rows() > 0 );

        const real_t alpha = 1;
        gsLinearOperator<>::uPtr ops[2] = {
            gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], none, opt, lambda, mu, NULL, alpha),
            gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(
                mb[0], per, opt, lambda, mu, &mp.patch(0), alpha)
        };
        for (int i=0; i!=2; ++i)
        {
            gsMatrix<> dense;
            ops[i]->toMatrix(dense);
            CHECK ( dense.array().isFinite().all() );
            CHECK ( dense.cwiseAbs().maxCoeff() < real_t(1e8) );
            CHECK ( (dense-dense.transpose()).norm() <= 1.e-8 * dense.norm() );
            typename gsMatrix<>::SelfAdjEigenSolver eig(dense);
            CHECK ( eig.info() == gsEigen::Success );
            CHECK ( eig.eigenvalues().minCoeff() > 0 );
        }
    }

    TEST(gsLowRankElasticity_test)
    {
        // The low rank matrix and operator against the matrix that
        // gsExprAssembler assembles element by element with the same
        // quadrature rule: a quarter annulus in 2D and a cube with moved
        // interior control points in 3D, whose coefficients are not products
        // of univariate functions
        const real_t lambda = 0.5769, mu = 0.3846; // Young's modulus 1, Poisson's ratio 0.3
        for (index_t dim=2; dim!=4; ++dim)
        {
            gsMultiPatch<> mp;
            if (dim==2)
                mp.addPatch( *gsNurbsCreator<>::BSplineFatQuarterAnnulus(1,2) );
            else
            {
                mp.addPatch( *gsNurbsCreator<>::BSplineCube(1) );
                mp.patch(0).degreeElevate(1);
                mp.patch(0).uniformRefine();
                gsMatrix<>& coefs = mp.patch(0).coefs();
                // the control point in the middle of the 4x4x4 net
                const index_t mid = 1 + 4 * (1 + 4 * 1);
                coefs(mid,0) += 0.1;
                coefs(mid,1) -= 0.05;
                coefs(mid,2) += 0.08;
            }
            mp.computeTopology();

            gsMultiBasis<> mb(mp,true);
            mb.setDegree(2);
            for (index_t i=0; i!=4-dim; ++i)
                mb.uniformRefine();

            gsConstantFunction<> zero(gsVector<>::Zero(dim),dim), zero1(0,dim);
            gsBoundaryConditions<> bc;
            bc.addCondition( 0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            bc.addCondition( 0, boundary::south, condition_type::dirichlet, &zero1, 0, false, 1 );
            bc.setGeoMap(mp);

            gsExprAssembler<> assembler(1,1);
            assembler.setIntegrationDomain(mb.domain());
            gsExprAssembler<>::geometryMap G = assembler.getMap(mp);
            gsExprAssembler<>::space u = assembler.getSpace(mb,dim);
            u.setup(bc, dirichlet::l2Projection, 0);
            assembler.initSystem();
            auto jac = ijac(u,G);
            assembler.assemble(
                lambda * idiv(u,G) * idiv(u,G).tr() * meas(G)
                + mu * ( (jac.cwisetr() + jac) % jac.tr() ) * meas(G)
            );
            const gsSparseMatrix<>& mat = assembler.matrix();
            const gsOptionList& opt = assembler.options();

            // All singular values kept: the same matrix up to rounding
            const gsSparseMatrix<> full = gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mb[0], mp.patch(0), bc, opt, lambda, mu, 1.e-14);
            CHECK ( full.rows() == mat.rows() && full.cols() == mat.cols() );
            CHECK ( (full - mat).norm() <= 1.e-12 * mat.norm() );

            // Truncated: the error follows the tolerance
            const gsSparseMatrix<> trunc = gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mb[0], mp.patch(0), bc, opt, lambda, mu, 1.e-6);
            CHECK ( (trunc - mat).norm() <= 1.e-5 * mat.norm() );

            // Matrix-free operator
            gsLinearOperator<>::Ptr op = gsPatchPreconditionersCreator<>::elasticityLowRankOp(
                mb[0], mp.patch(0), bc, opt, lambda, mu, 1.e-14);
            CHECK ( op->rows() == mat.rows() && op->cols() == mat.cols() );
            gsMatrix<> x, y;
            x.setRandom(mat.rows(),2);
            op->apply(x,y);
            CHECK ( (y - mat * x).norm() <= 1.e-12 * (mat * x).norm() );

            // CG with the operator and the fast diagonalization
            gsMatrix<> rhs, sol;
            rhs.setRandom(mat.rows(),1);
            sol.setZero(mat.rows(),1);
            gsConjugateGradient<> solver(op,
                gsPatchPreconditionersCreator<>::elasticityFastDiagonalizationOp(mb[0],bc,opt,lambda,mu,&mp.patch(0)));
            solver.setTolerance( 1.e-8 );
            solver.setMaxIterations( 60 );
            solver.solve(rhs,sol);
            CHECK ( solver.error() <= solver.tolerance() );
        }

        // Constant Jacobian: all ranks are one, so a loose tolerance is exact
        {
            gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineCube(1) );
            mp.patch(0).coefs().col(0) *= 3;
            mp.computeTopology();
            gsMultiBasis<> mb(mp,true);
            mb.setDegree(2);
            mb.uniformRefine();
            gsConstantFunction<> zero(gsVector<>::Zero(3),3);
            gsBoundaryConditions<> bc;
            bc.addCondition( 0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            bc.setGeoMap(mp);
            gsExprAssembler<> assembler(1,1);
            assembler.setIntegrationDomain(mb.domain());
            gsExprAssembler<>::geometryMap G = assembler.getMap(mp);
            gsExprAssembler<>::space u = assembler.getSpace(mb,3);
            u.setup(bc, dirichlet::l2Projection, 0);
            assembler.initSystem();
            auto jac = ijac(u,G);
            assembler.assemble(
                lambda * idiv(u,G) * idiv(u,G).tr() * meas(G)
                + mu * ( (jac.cwisetr() + jac) % jac.tr() ) * meas(G)
            );
            const gsSparseMatrix<>& mat = assembler.matrix();
            const gsSparseMatrix<> lr = gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mb[0], mp.patch(0), bc, assembler.options(), lambda, mu, 1.e-2);
            CHECK ( (lr - mat).norm() <= 1.e-12 * mat.norm() );
        }

        // Boundary conditions must refer to patch 0 (matching the rest of
        // gsPatchPreconditionersCreator); extracting a patch with
        // getConditionsForPatch preserves component-wise roller conditions.
        // One layer is removed only for elimination, and open knots are
        // required only along directions that carry a Dirichlet side.
        {
            gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineSquare() );
            mp.computeTopology();
            gsMultiBasis<> mb(mp,true);
            mb.setDegree(2);
            gsConstantFunction<> zero(gsVector<>::Zero(2),2), zero1(0,2);
            gsBoundaryConditions<> bc0, bc1, mpBc, p1Bc, directRoller, bcFree;
            bc0.addCondition( 0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            bc1.addCondition( 1, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            mpBc.addCondition( 0, boundary::east, condition_type::dirichlet, &zero, 0, false, -1 );
            mpBc.addCondition( 1, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            mpBc.addCondition( 1, boundary::south, condition_type::dirichlet, &zero1, 0, false, 1 );
            mpBc.getConditionsForPatch( 1, p1Bc );
            directRoller.addCondition( 0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            directRoller.addCondition( 0, boundary::south, condition_type::dirichlet, &zero1, 0, false, 1 );

            gsOptionList opt = gsAssembler<>::defaultOptions();
            const gsSparseMatrix<> mRollerDirect = gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mb[0], mp.patch(0), directRoller, opt, lambda, mu, 1.e-8);
            const gsSparseMatrix<> mRollerPatch = gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mb[0], mp.patch(0), p1Bc, opt, lambda, mu, 1.e-8);
            const gsSparseMatrix<> m0 = gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mb[0], mp.patch(0), bc0, opt, lambda, mu, 1.e-8);
            const gsSparseMatrix<> mFree = gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mb[0], mp.patch(0), bcFree, opt, lambda, mu, 1.e-8);
            CHECK_EQUAL( mRollerDirect.rows(), mRollerPatch.rows() );
            CHECK ( (mRollerDirect - mRollerPatch).norm() <= 1.e-12 * mRollerDirect.norm() );
            CHECK ( mRollerDirect.rows() < m0.rows() );
            CHECK ( mFree.rows() > m0.rows() );

            struct MuteOutput
            {
                MuteOutput() : m_cerr(std::cerr.rdbuf(m_sink.rdbuf()))
                { UnitTest::deactivate_output(); }
                ~MuteOutput()
                { UnitTest::reactivate_output(); std::cerr.rdbuf(m_cerr); }
                std::ostringstream m_sink;
                std::streambuf * m_cerr;
            };
            {
                MuteOutput mute;
                CHECK_THROW ( gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                    mb[0], mp.patch(0), bc1, opt, lambda, mu, 1.e-8), std::runtime_error );
                CHECK_THROW ( gsPatchPreconditionersCreator<>::elasticityLowRankOp(
                    mb[0], mp.patch(0), bc1, opt, lambda, mu, 1.e-8), std::runtime_error );
                CHECK_THROW ( gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                    mb[0], mp.patch(0), mpBc, opt, lambda, mu, 1.e-8), std::runtime_error );

                gsOptionList nitsche = opt;
                nitsche.setInt("DirichletStrategy", dirichlet::nitsche);
                CHECK_THROW ( gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                    mb[0], mp.patch(0), bc0, nitsche, lambda, mu, 1.e-8), std::runtime_error );
            }

            // Non-open knot vector in direction 0, open in direction 1:
            // allowed without Dirichlet on direction 0, rejected with it.
            gsKnotVector<real_t> kvNonOpen(0.0, 1.0, 4, 1, 1, 2);
            gsKnotVector<real_t> kvOpen(0.0, 1.0, 2, 3, 1, 2);
            gsTensorBSplineBasis<2,real_t> mixedBasis(kvNonOpen, kvOpen);
            CHECK ( !mixedBasis.component(0).knots().isOpen() );
            CHECK ( mixedBasis.component(1).knots().isOpen() );

            gsBoundaryConditions<> dirOnOpen, dirOnNonOpen;
            dirOnOpen.addCondition( 0, boundary::south, condition_type::dirichlet, &zero, 0, false, -1 );
            dirOnNonOpen.addCondition( 0, boundary::west, condition_type::dirichlet, &zero, 0, false, -1 );
            CHECK ( gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mixedBasis, mp.patch(0), bcFree, opt, lambda, mu, 1.e-8).rows() > 0 );
            CHECK ( gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                mixedBasis, mp.patch(0), dirOnOpen, opt, lambda, mu, 1.e-8).rows() > 0 );
            {
                MuteOutput mute;
                CHECK_THROW ( gsPatchPreconditionersCreator<>::elasticityLowRankMatrix(
                    mixedBasis, mp.patch(0), dirOnNonOpen, opt, lambda, mu, 1.e-8), std::runtime_error );
            }
        }
    }

    TEST(gsPatchPreconditioner_stiff_test)
    {
        // Define Geometry
        gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineSquare() );

        // Create mulibasis
        gsMultiBasis<> mb(mp);

        // Refine multibasis
        mb.uniformRefine();
        dynamic_cast< gsTensorBSplineBasis<2>& >(mb[0]).component(0).uniformRefine();

        // Set degree
        mb[0].setDegreePreservingMultiplicity(3);

        // Define Boundary conditions
        gsConstantFunction<> one(1,mp.geoDim());
        gsBoundaryConditions<> bc;
        bc.addCondition( boundary::west,  condition_type::neumann,   &one );
        bc.addCondition( boundary::east,  condition_type::neumann,   &one );
        bc.addCondition( boundary::south, condition_type::neumann,   &one );
        bc.addCondition( boundary::north, condition_type::dirichlet, &one );

        // Initilize Assembler and assemble
        gsOptionList opt = gsAssembler<>::defaultOptions();
        gsPoissonAssembler<> assembler(
            mp,
            mb,
            bc,
            one,
            (dirichlet::strategy) opt.getInt("DirichletStrategy"),
            (iFace::strategy) opt.getInt("InterfaceStrategy")
            );
        assembler.assemble();
        const gsSparseMatrix<>& stiff0 = assembler.matrix();

        // Get stiffness matrix from gsPatchPreconditionersCreator
        gsSparseMatrix<> stiff1 = gsPatchPreconditionersCreator<>::stiffnessMatrix(mb[0],bc,opt);
        CHECK ( (stiff1-stiff0 ).norm() < 1/(real_t)(10000) );

        // Get stiffness matrix operator from gsPatchPreconditionersCreator
        gsMatrix<> stiff2;
        gsPatchPreconditionersCreator<>::stiffnessMatrixOp(mb[0],bc,opt)->toMatrix(stiff2);
        CHECK ( (stiff2-stiff0 ).norm() < 1/(real_t)(10000) );

        // Get inverse of stiffness matrix from gsPatchPreconditionersCreator
        gsLinearOperator<>::Ptr stiffInv = gsPatchPreconditionersCreator<>::fastDiagonalizationOp(mb[0],bc,opt);
        gsMatrix<> result;
        stiffInv->apply(stiff0,result);
        for (index_t i=0; i<result.rows(); ++i) result(i,i)-=1;
        CHECK ( result.norm() < 1/(real_t)(10000) );
    }

    TEST(gsPatchPreconditioner_mass_test)
    {
        // Define Geometry
        gsMultiPatch<> mp( *gsNurbsCreator<>::BSplineSquare() );

        // Create mulibasis
        gsMultiBasis<> mb(mp);

        // Refine multibasis
        mb.uniformRefine();
        dynamic_cast< gsTensorBSplineBasis<2>& >(mb[0]).component(0).uniformRefine();

        // Set degree
        mb[0].setDegreePreservingMultiplicity(3);

        // Define Boundary conditions
        gsConstantFunction<> one(1,mp.geoDim());
        gsBoundaryConditions<> bc;
        bc.addCondition( boundary::west,  condition_type::neumann,   &one );
        bc.addCondition( boundary::east,  condition_type::neumann,   &one );
        bc.addCondition( boundary::south, condition_type::neumann,   &one );
        bc.addCondition( boundary::north, condition_type::dirichlet, &one );

        // Initilize Assembler and assemble
        gsOptionList opt = gsAssembler<>::defaultOptions();
        gsGenericAssembler<> assembler(
            mp,
            mb,
            opt,
            &bc
            );
        gsSparseMatrix<> mass0 = assembler.assembleMass();


        // Get mass matrix from gsPatchPreconditionersCreator
        gsSparseMatrix<> mass1 = gsPatchPreconditionersCreator<>::massMatrix(mb[0],bc,opt);
        CHECK ( ( mass0-mass1 ).norm() < 1/(real_t)(10000) );

        // Get mass matrix operator from gsPatchPreconditionersCreator
        gsMatrix<> mass2;
        gsPatchPreconditionersCreator<>::massMatrixOp(mb[0],bc,opt)->toMatrix(mass2);
        CHECK ( ( mass0-mass2 ).norm() < 1/(real_t)(10000) );

        // Get inverse of mass matrix from gsPatchPreconditionersCreator
        gsLinearOperator<>::Ptr massInv = gsPatchPreconditionersCreator<>::massMatrixInvOp(mb[0],bc,opt);
        gsMatrix<> result;
        massInv->apply(mass0,result);
        for (index_t i=0; i<result.rows(); ++i) result(i,i)-=1;
        CHECK ( result.norm() < 1/(real_t)(10000) );
    }

    TEST(gsAdditiveOp_test)
    {
        gsSparseMatrix<real_t,RowMajor> t1(3,2);
        t1(0,0)=1;
        t1(1,1)=1;
        gsSparseMatrix<real_t,RowMajor> t2(3,1);
        t2(2,0)=1;

        std::vector< gsSparseMatrix<real_t,RowMajor> > t;
        t.reserve(2);
        t.push_back(t1);
        t.push_back(t2);

        gsMatrix<> o1(2,2);
        o1 << 1,0,   0,2;

        gsMatrix<> o2(1,1);
        o2 << 3;

        std::vector< gsLinearOperator<>::Ptr > o;
        o.reserve(2);
        o.push_back(makeMatrixOp(o1));
        o.push_back(makeMatrixOp(o2));

        gsMatrix<> in(3,1);
        in << 9,8,7;
        gsMatrix<> out(3,1);
        out << 9,16,21;

        {
            gsSumOp<> s;
            for (size_t i=0; i<t.size(); ++i)
            s.addOperator(
                gsProductOp<>::make(
                    makeMatrixOp(t[i].transpose()),
                    o[i],
                    makeMatrixOp(t[i])
                )
            );
            gsMatrix<> res;
            s.apply( in, res );
            CHECK ( (res-out).norm() < 1/(real_t)(10000) );
        }

        {
            gsAdditiveOp<> a(t,o);
            gsMatrix<> res;
            a.apply( in, res );
            CHECK ( (res-out).norm() < 1/(real_t)(10000) );
        }
    }


}
