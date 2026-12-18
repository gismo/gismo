/** @file gsGeometry_test.cpp

    @brief Tsting gsGeometry

    == BASIC REFERENCE ==
         - TEST(NAME_OF_TEST) { body_of_test }
         - TEST_FIXTURE(NAME_OF_FIXTURE,NAME_OF_TEST){ body_of_test }

    == CHECK MACRO REFERENCE ==
         - CHECK(EXPR);
         - CHECK_EQUAL(EXPECTED,ACTUAL);
         - CHECK_CLOSE(EXPECTED,ACTUAL,EPSILON);
         - CHECK_ARRAY_EQUAL(EXPECTED,ACTUAL,LENGTH);
         - CHECK_ARRAY_CLOSE(EXPECTED,ACTUAL,LENGTH,EPSILON);
         - CHECK_ARRAY2D_EQUAL(EXPECTED,ACTUAL,ROWCOUNT,COLCOUNT);
         - CHECK_ARRAY2D_CLOSE(EXPECTED,ACTUAL,ROWCOUNT,COLCOUNT,EPSILON);
         - CHECK_THROW(EXPR,EXCEPTION_TYPE_EXPECTED);

    == TIME CONSTRAINTS ==
         - UNITTEST_TIME_CONSTRAINT(TIME_IN_MILLISECONDS);
         - UNITTEST_TIME_CONSTRAINT_EXEMPT();

    == MORE INFO ==
         See: https://unittest-cpp.github.io/

    Author(s): A. Mantzaflaris,  H. Weiner
 **/

#include "gismo_unittest.h"       // Brings in G+Smo and the UnitTest++ framework

SUITE(gsGeometry_test)                 // The suite should have the same name as the file
{
    TEST(recoverPoints)
    {
        gsGeometry<>::uPtr g = gsReadFile<>("surfaces/simple.xml");
        gsMatrix<> uv = gsPointGrid<>(g->support(), 5);
        gsMatrix<> xyz = g->eval(uv);
        gsMatrix<> puv, pxy = xyz;
        g->recoverPoints(pxy, puv, 2, 1e-8);
        CHECK(  (puv-uv ).norm() < 1e-6 );
        CHECK(  (pxy-xyz).norm() < 1e-6 );
    }

    TEST(rotate2D)
    {
        gsGeometry<>::uPtr g = gsNurbsCreator<>::BSplineSquare();
        gsMatrix<> orig = g->coefs();
        g->rotate(EIGEN_PI / 2);
        // 90-degree CCW rotation around origin: (x, y) -> (-y, x)
        for (index_t i = 0; i < orig.rows(); ++i)
        {
            CHECK_CLOSE(g->coefs()(i, 0), -orig(i, 1), EPSILON);
            CHECK_CLOSE(g->coefs()(i, 1),  orig(i, 0), EPSILON);
        }
    }

    TEST(rotate3D)
    {
        gsGeometry<>::uPtr g = gsNurbsCreator<>::BSplineCube();
        gsMatrix<> orig = g->coefs();
        gsVector<real_t, 3> axis;
        axis << 1, 0, 0;
        g->rotate(EIGEN_PI / 2, axis);
        // 90-degree rotation around X-axis: (x, y, z) -> (x, -z, y)
        for (index_t i = 0; i < orig.rows(); ++i)
        {
            CHECK_CLOSE(g->coefs()(i, 0),  orig(i, 0), EPSILON);
            CHECK_CLOSE(g->coefs()(i, 1), -orig(i, 2), EPSILON);
            CHECK_CLOSE(g->coefs()(i, 2),  orig(i, 1), EPSILON);
        }
    }

    // closestPointTo converges with either minimizer (Newton, or L-BFGS with HLBFGS).
    TEST(closestPointTo_converges)
    {
        gsGeometry<>::uPtr sq = gsNurbsCreator<>::BSplineSquare();
        gsVector<> pt(2), res(2);
        pt << 0.3, 0.6;

        res << 0.1, 0.1;
        sq->closestPointTo(pt, res, 1e-6, true, 100, 0.5);
        CHECK_CLOSE(0.0, (res - pt).norm(), 1e-10);
    }

    // max_loop and damping_factor of the Newton iteration, which does not
    // depend on HLBFGS. On the identity map the Jacobian is I: one step damped by 0.5 (0.755 at iteration 1) stops
    // 0.245*||pt-x0|| ~ 0.13 short; 100 steps converge to pt.
    TEST(newtonRaphson_maxIter_damping)
    {
        gsGeometry<>::uPtr sq = gsNurbsCreator<>::BSplineSquare();
        gsVector<> pt(2), arg(2);
        pt << 0.3, 0.6;

        arg << 0.1, 0.1;
        sq->newtonRaphson(pt, arg, true, 1e-12, 1, 0.5);
        CHECK((arg - pt).norm() > 1e-2);

        arg << 0.1, 0.1;
        sq->newtonRaphson(pt, arg, true, 1e-12, 100, 0.5);
        CHECK_CLOSE(0.0, (arg - pt).norm(), 1e-10);
    }

}
