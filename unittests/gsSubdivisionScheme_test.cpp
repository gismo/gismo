/** @file gsSubdivisionScheme_test.cpp

    @brief Tests the subdivision schemes for gsSurfMesh: Doo-Sabin, Loop and
    Catmull-Clark, with their options, limit points, normals and tangents.

    Three kinds of checks are used:

      - known values: small meshes for which the result can be computed by hand.

      - invariance: a subdivision step does not change the limit surface.
        Therefore the limit points and normals must be the same before and after
        a step. This tests the limits and the subdivision rules together.

      - general properties: moving the mesh moves the result, a flat mesh stays
        flat, the tangents are perpendicular to the normal.

    All the meshes are constructed in this file.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): D. Tolis
**/

#include "gismo_unittest.h"

SUITE(gsSubdivisionScheme_test)
{

typedef gsSurfMesh<real_t>          Mesh;
typedef gsSurfMesh<real_t>::Point   Point;
typedef gsSurfMesh<real_t>::Vertex  Vertex;
typedef gsSurfMesh<real_t>::Face    Face;
typedef std::vector<Point>          Points;

const real_t tol = 1e-12;

//---------------------------------------------------------------------------
// Meshes
//---------------------------------------------------------------------------

// Closed quad mesh: cube with vertices (+-1,+-1,+-1), normals point outwards
inline Mesh cube()
{
    Mesh m;
    m.add_vertex(Point(-1,-1,-1)); m.add_vertex(Point( 1,-1,-1));
    m.add_vertex(Point( 1, 1,-1)); m.add_vertex(Point(-1, 1,-1));
    m.add_vertex(Point(-1,-1, 1)); m.add_vertex(Point( 1,-1, 1));
    m.add_vertex(Point( 1, 1, 1)); m.add_vertex(Point(-1, 1, 1));

    m.add_quad(Vertex(0), Vertex(3), Vertex(2), Vertex(1));
    m.add_quad(Vertex(4), Vertex(5), Vertex(6), Vertex(7));
    m.add_quad(Vertex(0), Vertex(1), Vertex(5), Vertex(4));
    m.add_quad(Vertex(1), Vertex(2), Vertex(6), Vertex(5));
    m.add_quad(Vertex(2), Vertex(3), Vertex(7), Vertex(6));
    m.add_quad(Vertex(3), Vertex(0), Vertex(4), Vertex(7));
    return m;
}

// Closed triangle mesh: vertices at distance 1 on the axes
inline Mesh octahedron()
{
    Mesh m;
    m.add_vertex(Point(1,0,0)); m.add_vertex(Point(-1,0,0));
    m.add_vertex(Point(0,1,0)); m.add_vertex(Point(0,-1,0));
    m.add_vertex(Point(0,0,1)); m.add_vertex(Point(0,0,-1));

    m.add_triangle(Vertex(0), Vertex(2), Vertex(4));
    m.add_triangle(Vertex(2), Vertex(1), Vertex(4));
    m.add_triangle(Vertex(1), Vertex(3), Vertex(4));
    m.add_triangle(Vertex(3), Vertex(0), Vertex(4));
    m.add_triangle(Vertex(2), Vertex(0), Vertex(5));
    m.add_triangle(Vertex(1), Vertex(2), Vertex(5));
    m.add_triangle(Vertex(3), Vertex(1), Vertex(5));
    m.add_triangle(Vertex(0), Vertex(3), Vertex(5));
    return m;
}

// Adds a quad, or the two triangles (a,b,c) and (a,c,d)
inline void addCell(Mesh & m, index_t a, index_t b, index_t c, index_t d, bool triangles)
{
    if (triangles)
    {
        m.add_triangle(Vertex(a), Vertex(b), Vertex(c));
        m.add_triangle(Vertex(a), Vertex(c), Vertex(d));
    }
    else
        m.add_quad(Vertex(a), Vertex(b), Vertex(c), Vertex(d));
}

// Flat mesh with boundary: the square [0,n]x[0,n] with n x n unit cells.
// Vertex (i,j) has the id j*(n+1)+i. For triangles, the direction of the
// diagonal alternates, so that the valences are different.
inline Mesh grid(index_t n, bool triangles)
{
    Mesh m;
    for (index_t j = 0; j <= n; ++j)
        for (index_t i = 0; i <= n; ++i)
            m.add_vertex(Point(i, j, 0));

    for (index_t j = 0; j < n; ++j)
        for (index_t i = 0; i < n; ++i)
        {
            const index_t a = j * (n + 1) + i, b = a + 1, d = a + n + 1, c = d + 1;
            if ((i + j) % 2 == 0)
                addCell(m, a, b, c, d, triangles); // diagonal a-c
            else
                addCell(m, b, c, d, a, triangles); // diagonal b-d
        }
    return m;
}

// Flat mesh with a concave corner at vertex 4 = (1,1), three unit cells
//
//    6---7
//    |   |
//    3---4---5
//    |   |   |
//    0---1---2
inline Mesh lShape(bool triangles)
{
    Mesh m;
    m.add_vertex(Point(0,0,0)); m.add_vertex(Point(1,0,0)); m.add_vertex(Point(2,0,0));
    m.add_vertex(Point(0,1,0)); m.add_vertex(Point(1,1,0)); m.add_vertex(Point(2,1,0));
    m.add_vertex(Point(0,2,0)); m.add_vertex(Point(1,2,0));
    addCell(m, 0, 1, 4, 3, triangles);
    addCell(m, 1, 2, 5, 4, triangles);
    addCell(m, 3, 4, 7, 6, triangles);
    return m;
}

// Curved version of a mesh, without symmetries that could hide an error
inline Mesh bend(Mesh m)
{
    for (auto v : m.vertices())
    {
        Point & p = m.position(v);
        p[2] += 0.1 * p[0] * p[0] + 0.2 * p[0] * p[1] - 0.15 * p[1];
    }
    return m;
}


//---------------------------------------------------------------------------
// Helper functions
//---------------------------------------------------------------------------

// Largest distance between a[i] and b[i + shift]
inline real_t maxDistance(const Points & a, const Points & b, size_t shift = 0)
{
    GISMO_ENSURE(a.size() + shift <= b.size(), "Too few points to compare.");
    real_t d = 0;
    for (size_t i = 0; i != a.size(); ++i)
        d = math::max(d, (a[i] - b[i + shift]).norm());
    return d;
}

// Distance of the point p to the closest vertex of the mesh
inline real_t distanceToMesh(const Mesh & m, const Point & p)
{
    real_t d = (m.position(Vertex(0)) - p).norm();
    for (auto v : m.vertices())
        d = math::min(d, (m.position(v) - p).norm());
    return d;
}

// Checks that all normals have length 1, and that the tangents have length 1
// and span the plane perpendicular to the normal, with the right orientation
inline real_t frameError(const Points & nrm, const Points & t1, const Points & t2)
{
    real_t e = 0;
    for (size_t i = 0; i != nrm.size(); ++i)
    {
        e = math::max(e, math::abs(nrm[i].norm() - 1));
        e = math::max(e, math::abs(t1[i].norm() - 1));
        e = math::max(e, math::abs(t2[i].norm() - 1));
        e = math::max(e, (t1[i].cross(t2[i]).normalized() - nrm[i]).norm());
    }
    return e;
}

// Subdivides a mesh and a moved copy of it, and compares the results
inline real_t translationError(gsSubdivisionScheme<real_t> & scheme, const Mesh & m)
{
    const Point shift(10, -20, 30);
    Mesh a(m), b(m);
    for (auto v : b.vertices())
        b.position(v) += shift;

    scheme.assign(&a);
    scheme.subdivide(2);
    scheme.assign(&b);
    scheme.subdivide(2);

    for (auto v : a.vertices())
        a.position(v) += shift;
    return maxDistance(a.pointsVec(), b.pointsVec());
}

// Doo-Sabin: number of faces that are created by the vertices of the mesh.
// They come first, so the face f continues as the face (this number + f)
inline size_t numVertexFaces(const Mesh & m)
{
    size_t count = 0;
    for (auto v : m.vertices())
    {
        index_t faces = 0;
        for (auto h : m.halfedges(v))
            if (!m.is_boundary(h)) ++faces;
        if (faces > 2) ++count;
    }
    return count;
}


//---------------------------------------------------------------------------
// All schemes
//---------------------------------------------------------------------------

TEST(DefaultOptions)
{
    gsDooSabin<real_t> ds;
    CHECK_EQUAL(0, ds.options().getInt("ds.boundaryMask"));
    CHECK( ds.options().getSwitch("normalize") );

    gsLoop<real_t> loop;
    CHECK_EQUAL(1, loop.options().getInt("loop.maskType"));
    CHECK_EQUAL(0, loop.options().getInt("loop.boundaryMask"));
    CHECK_CLOSE(110.0, loop.options().getReal("loop.cornerAngle"), tol);
    CHECK( loop.options().getSwitch("normalize") );

    gsCatmullClark<real_t> cc;
    CHECK( cc.options().getSwitch("normalize") );
}

// subdivide(0) does nothing, and subdivide(2) is the same as two single steps
TEST(NumberOfSteps)
{
    const Mesh input = bend(grid(2, false));

    Mesh a(input), b(input);
    gsDooSabin<real_t> schemeA(&a), schemeB(&b);

    schemeA.subdivide(0);
    CHECK_EQUAL(input.n_vertices(), a.n_vertices());
    CHECK_CLOSE(0.0, maxDistance(b.pointsVec(), a.pointsVec()), tol);

    schemeA.subdivide(2);
    schemeB.subdivide(1);
    schemeB.subdivide(1);
    CHECK_EQUAL(b.n_vertices(), a.n_vertices());
    CHECK_EQUAL(b.n_faces(), a.n_faces());
    CHECK_CLOSE(0.0, maxDistance(b.pointsVec(), a.pointsVec()), tol);
}

// The weights of every rule must sum to 1. Otherwise the result depends on the
// position of the mesh in space
TEST(TranslationInvariance)
{
    for (index_t boundary = 0; boundary != 2; ++boundary)
    {
        gsDooSabin<real_t> ds;
        ds.options().setInt("ds.boundaryMask", boundary);
        CHECK_CLOSE(0.0, translationError(ds, bend(cube())), 1e-10);
        CHECK_CLOSE(0.0, translationError(ds, bend(grid(3, false))), 1e-10);
        CHECK_CLOSE(0.0, translationError(ds, bend(grid(3, true))), 1e-10);
        CHECK_CLOSE(0.0, translationError(ds, lShape(false)), 1e-10);

        for (index_t mask = 0; mask != 2; ++mask)
        {
            gsLoop<real_t> loop;
            loop.options().setInt("loop.maskType", mask);
            loop.options().setInt("loop.boundaryMask", boundary);
            CHECK_CLOSE(0.0, translationError(loop, bend(octahedron())), 1e-10);
            CHECK_CLOSE(0.0, translationError(loop, bend(grid(3, true))), 1e-10);
            CHECK_CLOSE(0.0, translationError(loop, lShape(true)), 1e-10);
        }
    }

    gsCatmullClark<real_t> cc;
    CHECK_CLOSE(0.0, translationError(cc, bend(cube())), 1e-10);
    CHECK_CLOSE(0.0, translationError(cc, bend(grid(3, false))), 1e-10);
}


//---------------------------------------------------------------------------
// Doo-Sabin
//---------------------------------------------------------------------------

TEST(DooSabin_Cube)
{
    Mesh m = cube();
    gsDooSabin<real_t> scheme(&m);
    scheme.subdivide(1);

    // one vertex per halfedge; one face per vertex, face and edge
    CHECK_EQUAL(24u, m.n_vertices());
    CHECK_EQUAL(48u, m.n_edges());
    CHECK_EQUAL(26u, m.n_faces());

    // the new vertices are (+-1, +-0.5, +-0.5) and its permutations
    for (auto v : m.vertices())
    {
        const Point p = m.position(v).cwiseAbs();
        CHECK_CLOSE(1.0, p.maxCoeff(), tol);
        CHECK_CLOSE(0.5, p.minCoeff(), tol);
        CHECK_CLOSE(2.0, p.sum(), tol);
    }
}

TEST(DooSabin_BoundaryMask)
{
    // Chaikin: the square keeps its size and its corners
    Mesh m = grid(2, false);
    gsDooSabin<real_t> scheme(&m);
    scheme.options().setInt("ds.boundaryMask", 0);
    scheme.subdivide(1);
    CHECK_EQUAL(16u, m.n_vertices());
    CHECK_EQUAL(9u, m.n_faces());
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(0,0,0)), tol);
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(2,0,0)), tol);
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(2,2,0)), tol);
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(0,2,0)), tol);
    // new points on the boundary edge from (0,0) to (1,0)
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(0.75,0,0)), tol);

    // Trimmed: the square shrinks to [0.25,1.75]x[0.25,1.75]
    m = grid(2, false);
    scheme.options().setInt("ds.boundaryMask", 1);
    scheme.subdivide(1);
    CHECK_EQUAL(16u, m.n_vertices());
    CHECK_EQUAL(9u, m.n_faces());
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(0.25,0.25,0)), tol);
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(1.75,1.75,0)), tol);
    for (auto v : m.vertices())
    {
        CHECK( m.position(v)[0] > 0.25 - tol && m.position(v)[0] < 1.75 + tol );
        CHECK( m.position(v)[1] > 0.25 - tol && m.position(v)[1] < 1.75 + tol );
    }
}

// The concave corner (1,1) belongs to three faces. The face in the middle has
// no boundary edge there, so it must use the regular mask
TEST(DooSabin_BoundaryVertexWithThreeFaces)
{
    Mesh m = lShape(false);
    gsDooSabin<real_t> scheme(&m);
    scheme.subdivide(1);

    CHECK_EQUAL(12u, m.n_vertices());
    CHECK_EQUAL(6u, m.n_faces());
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(0.75,0.75,0)), tol); // regular mask
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(1.25,1,0)), tol);    // Chaikin
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(1,1.25,0)), tol);    // Chaikin
}

TEST(DooSabin_LimitValues)
{
    // Cube: the limit point of a face is its center, which here is also the
    // outward normal
    Mesh c = cube();
    gsDooSabin<real_t> scheme(&c);
    auto climits  = scheme.face_limits();
    auto cnormals = scheme.face_normal_limits();
    for (auto f : c.faces())
    {
        CHECK_CLOSE(0.0, (climits[f]  - c.face_barycenter(f)).norm(), tol);
        CHECK_CLOSE(0.0, (cnormals[f] - c.face_barycenter(f)).norm(), tol);
    }

    // Flat square with 3x3 faces
    Mesh m = grid(3, false);
    scheme.assign(&m);
    auto limits = scheme.face_limits();
    CHECK_CLOSE(0.0, (limits[Face(0)] - Point(0,0,0)).norm(), tol);     // corner
    CHECK_CLOSE(0.0, (limits[Face(1)] - Point(1.5,0,0)).norm(), tol);   // boundary edge
    CHECK_CLOSE(0.0, (limits[Face(4)] - Point(1.5,1.5,0)).norm(), tol); // interior

    // Trimmed: always the center of the face
    scheme.options().setInt("ds.boundaryMask", 1);
    limits = scheme.face_limits();
    CHECK_CLOSE(0.0, (limits[Face(0)] - Point(0.5,0.5,0)).norm(), tol);
    CHECK_CLOSE(0.0, (limits[Face(1)] - Point(1.5,0.5,0)).norm(), tol);
    CHECK_CLOSE(0.0, (limits[Face(4)] - Point(1.5,1.5,0)).norm(), tol);

    // The normals of a flat mesh, with both options
    for (index_t boundary = 0; boundary != 2; ++boundary)
    {
        scheme.options().setInt("ds.boundaryMask", boundary);
        auto normals = scheme.face_normal_limits();
        for (auto f : m.faces())
            CHECK_CLOSE(0.0, (normals[f] - Point(0,0,1)).norm(), tol);
    }
}

TEST(DooSabin_LimitsInvariance)
{
    const Mesh meshes[] = { bend(cube()), bend(grid(3, false)) };

    for (const Mesh & input : meshes)
        for (index_t boundary = 0; boundary != 2; ++boundary)
        {
            Mesh m(input);
            gsDooSabin<real_t> scheme(&m);
            scheme.options().setInt("ds.boundaryMask", boundary);

            // Copies, because the step replaces the mesh and its properties
            const Points limits  = scheme.face_limits().vector();
            const Points normals = scheme.face_normal_limits().vector();
            const Points tan1    = scheme.face_tangent_limits().vector();
            const Points tan2    = m.get_face_property<Point>("f:tanvec2").vector();
            CHECK_CLOSE(0.0, frameError(normals, tan1, tan2), tol);

            const size_t first = numVertexFaces(m);
            scheme.subdivide(1);
            CHECK_CLOSE(0.0, maxDistance(limits,  scheme.face_limits().vector(), first), tol);
            CHECK_CLOSE(0.0, maxDistance(normals, scheme.face_normal_limits().vector(), first), tol);
        }
}

TEST(DooSabin_NormalizeOff)
{
    Mesh m = bend(grid(3, false));
    gsDooSabin<real_t> scheme(&m);
    const Points unit = scheme.face_normal_limits().vector();

    scheme.options().setSwitch("normalize", false);
    auto normals = scheme.face_normal_limits("f:rawnormal");
    auto tan1    = scheme.face_tangent_limits("f:rawtan");
    auto tan2    = m.get_face_property<Point>("f:rawtan2");
    real_t lengthDiff = 0;
    for (auto f : m.faces())
    {
        CHECK_CLOSE(0.0, (normals[f] - tan1[f].cross(tan2[f])).norm(), tol);
        CHECK_CLOSE(0.0, (normals[f].normalized() - unit[f.idx()]).norm(), tol);
        lengthDiff = math::max(lengthDiff, math::abs(normals[f].norm() - 1));
    }
    CHECK( lengthDiff > 0.01 ); // the length was really kept
}


//---------------------------------------------------------------------------
// Loop
//---------------------------------------------------------------------------

TEST(Loop_MaskType)
{
    const real_t vertex[] = { 0.625, 0.515625 };  // position after one step
    const real_t limit[]  = { 0.5,   24.0 / 55 }; // limit position

    for (index_t mask = 0; mask != 2; ++mask)
    {
        Mesh m = octahedron();
        gsLoop<real_t> scheme(&m);
        scheme.options().setInt("loop.maskType", mask);

        auto limits  = scheme.vertex_limits();
        auto normals = scheme.vertex_normal_limits();
        for (auto v : m.vertices())
        {
            CHECK_CLOSE(0.0, (limits[v] - limit[mask] * m.position(v)).norm(), tol);
            CHECK_CLOSE(0.0, (normals[v] - m.position(v)).norm(), tol);
        }

        scheme.subdivide(1);
        CHECK_EQUAL(18u, m.n_vertices());
        CHECK_EQUAL(48u, m.n_edges());
        CHECK_EQUAL(32u, m.n_faces());
        CHECK_CLOSE(0.0, (m.position(Vertex(0)) - Point(vertex[mask],0,0)).norm(), tol);
        CHECK_CLOSE(0.0, distanceToMesh(m, Point(0.375,0.375,0)), tol); // edge point
    }
}

// Faces that are not triangles are triangulated in the first step
TEST(Loop_QuadMesh)
{
    Mesh m = cube();
    gsLoop<real_t> scheme(&m);
    CHECK_THROW(scheme.vertex_limits(),         std::runtime_error);
    CHECK_THROW(scheme.vertex_normal_limits(),  std::runtime_error);
    CHECK_THROW(scheme.vertex_tangent_limits(), std::runtime_error);

    scheme.subdivide(1);
    CHECK( m.is_triangle_mesh() );
    CHECK_EQUAL(26u, m.n_vertices()); // 8 vertices + 18 edges
    CHECK_EQUAL(48u, m.n_faces());    // 4 * 12 triangles

    // the limits must not replace the positions
    CHECK_THROW(scheme.vertex_limits("v:point"), std::runtime_error);
}

TEST(Loop_BoundaryMask)
{
    // Unit square with a diagonal
    const Mesh square = grid(1, true);

    // All corners are rounded
    Mesh m(square);
    gsLoop<real_t> scheme(&m);
    auto limits = scheme.vertex_limits();
    CHECK_CLOSE(0.0, (limits[Vertex(0)] - Point(1./6, 1./6, 0)).norm(), tol);
    CHECK_CLOSE(0.0, (limits[Vertex(3)] - Point(5./6, 5./6, 0)).norm(), tol);
    scheme.subdivide(1);
    CHECK_CLOSE(0.0, (m.position(Vertex(0)) - Point(0.125,0.125,0)).norm(), tol);
    CHECK_CLOSE(0.0, (m.position(Vertex(1)) - Point(0.875,0.125,0)).norm(), tol);
    CHECK_CLOSE(0.0, (m.position(Vertex(2)) - Point(0.125,0.875,0)).norm(), tol);
    CHECK_CLOSE(0.0, (m.position(Vertex(3)) - Point(0.875,0.875,0)).norm(), tol);

    // The corners are kept, also after several steps
    m = square;
    scheme.options().setInt("loop.boundaryMask", 1);
    limits = scheme.vertex_limits();
    for (auto v : square.vertices())
        CHECK_CLOSE(0.0, (limits[v] - square.position(v)).norm(), tol);
    scheme.subdivide(3);
    for (auto v : square.vertices())
        CHECK_CLOSE(0.0, (m.position(v) - square.position(v)).norm(), tol);
}

TEST(Loop_CornerAngle)
{
    // The angles of the square are 90 degrees, so with 80 there are no corners
    Mesh m = grid(1, true);
    gsLoop<real_t> scheme(&m);
    scheme.options().setInt("loop.boundaryMask", 1);
    scheme.options().setReal("loop.cornerAngle", 80);
    scheme.subdivide(1);
    CHECK_CLOSE(0.0, (m.position(Vertex(0)) - Point(0.125,0.125,0)).norm(), tol);
}

// The user can choose the corners with the property "v:corner"
TEST(Loop_CornersOfTheUser)
{
    Mesh m = grid(1, true);
    auto corner = m.add_vertex_property<bool>("v:corner", false);
    corner[Vertex(1)] = true;

    gsLoop<real_t> scheme(&m);
    scheme.options().setInt("loop.boundaryMask", 1);
    scheme.subdivide(1);
    CHECK_CLOSE(0.0, (m.position(Vertex(0)) - Point(0.125,0.125,0)).norm(), tol);
    CHECK_CLOSE(0.0, (m.position(Vertex(1)) - Point(1,0,0)).norm(), tol);

    // the corners are passed to the new mesh
    corner = m.get_vertex_property<bool>("v:corner");
    CHECK( corner );
    if (corner)
        for (auto v : m.vertices())
            CHECK_EQUAL(v == Vertex(1), (bool)corner[v]);
}

// All normals of a flat mesh are equal, also at the concave corner
TEST(Loop_ConcaveCorner)
{
    for (index_t boundary = 0; boundary != 2; ++boundary)
    {
        Mesh m = lShape(true);
        gsLoop<real_t> scheme(&m);
        scheme.options().setInt("loop.boundaryMask", boundary);
        auto normals = scheme.vertex_normal_limits();
        for (auto v : m.vertices())
            CHECK_CLOSE(0.0, (normals[v] - Point(0,0,1)).norm(), tol);
    }
}

TEST(Loop_LimitsInvariance)
{
    const Mesh meshes[] = { bend(octahedron()), bend(grid(3, true)) };

    for (const Mesh & input : meshes)
        for (index_t mask = 0; mask != 2; ++mask)
            for (index_t boundary = 0; boundary != 2; ++boundary)
            {
                Mesh m(input);
                gsLoop<real_t> scheme(&m);
                scheme.options().setInt("loop.maskType", mask);
                scheme.options().setInt("loop.boundaryMask", boundary);

                // Copies, because the step replaces the mesh and its properties
                const Points limits  = scheme.vertex_limits().vector();
                const Points normals = scheme.vertex_normal_limits().vector();
                const Points tan1    = scheme.vertex_tangent_limits().vector();
                const Points tan2    = m.get_vertex_property<Point>("v:tanvec2").vector();
                CHECK_CLOSE(0.0, frameError(normals, tan1, tan2), tol);

                // the old vertices keep their ids
                scheme.subdivide(1);
                CHECK_CLOSE(0.0, maxDistance(limits,  scheme.vertex_limits().vector()), tol);
                CHECK_CLOSE(0.0, maxDistance(normals, scheme.vertex_normal_limits().vector()), tol);
            }
}

TEST(Loop_NormalizeOff)
{
    Mesh m = bend(grid(3, true));
    gsLoop<real_t> scheme(&m);
    const Points unit = scheme.vertex_normal_limits().vector();

    scheme.options().setSwitch("normalize", false);
    auto normals = scheme.vertex_normal_limits("v:rawnormal");
    auto tan1    = scheme.vertex_tangent_limits("v:rawtan");
    auto tan2    = m.get_vertex_property<Point>("v:rawtan2");
    real_t lengthDiff = 0;
    for (auto v : m.vertices())
    {
        CHECK_CLOSE(0.0, (normals[v] - tan1[v].cross(tan2[v])).norm(), tol);
        CHECK_CLOSE(0.0, (normals[v].normalized() - unit[v.idx()]).norm(), tol);
        lengthDiff = math::max(lengthDiff, math::abs(normals[v].norm() - 1));
    }
    CHECK( lengthDiff > 0.01 ); // the length was really kept
}


//---------------------------------------------------------------------------
// Catmull-Clark (quad meshes, and the limits of interior vertices)
//---------------------------------------------------------------------------

TEST(CatmullClark_Cube)
{
    Mesh m = cube();
    gsCatmullClark<real_t> scheme(&m);
    scheme.subdivide(1);
    CHECK_EQUAL(26u, m.n_vertices());
    CHECK_EQUAL(48u, m.n_edges());
    CHECK_EQUAL(24u, m.n_faces());
    CHECK( m.is_quad_mesh() );

    CHECK_CLOSE(0.0, (m.position(Vertex(6)) - Point(5./9, 5./9, 5./9)).norm(), tol);
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(0.75,0.75,0)), tol); // edge point
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(1,0,0)), tol);       // face point

    // the static function does the same
    Mesh m2 = cube();
    gsCatmullClark<real_t>::apply(m2);
    CHECK_CLOSE(0.0, maxDistance(m.pointsVec(), m2.pointsVec()), tol);
}

// The boundary is a cubic B-spline curve, and vertices with valence 2 are kept
TEST(CatmullClark_Boundary)
{
    Mesh m = grid(2, false);
    m.position(Vertex(1)) = Point(1,0,1);
    gsCatmullClark<real_t> scheme(&m);
    scheme.subdivide(1);
    CHECK_EQUAL(25u, m.n_vertices());
    CHECK_EQUAL(16u, m.n_faces());
    CHECK_CLOSE(0.0, (m.position(Vertex(0)) - Point(0,0,0)).norm(), tol);
    CHECK_CLOSE(0.0, (m.position(Vertex(1)) - Point(1,0,0.75)).norm(), tol);
    CHECK_CLOSE(0.0, (m.position(Vertex(2)) - Point(2,0,0)).norm(), tol);
    CHECK_CLOSE(0.0, distanceToMesh(m, Point(0.5,0,0.5)), tol); // edge point
}

TEST(CatmullClark_LimitValues)
{
    Mesh m = cube();
    gsCatmullClark<real_t> scheme(&m);
    auto limits  = scheme.vertex_limits();
    auto normals = scheme.vertex_normal_limits();
    for (auto v : m.vertices())
    {
        CHECK_CLOSE(0.0, (limits[v] - 0.5 * m.position(v)).norm(), tol);
        CHECK_CLOSE(0.0, (normals[v] - m.position(v).normalized()).norm(), tol);
    }
}

TEST(CatmullClark_LimitsInvariance)
{
    Mesh m = bend(cube());
    gsCatmullClark<real_t> scheme(&m);
    const Points limits  = scheme.vertex_limits("v:limit0").vector();
    const Points normals = scheme.vertex_normal_limits("v:normal0").vector();
    const Points tan1    = scheme.vertex_tangent_limits("v:tanvec0").vector();
    for (size_t i = 0; i != normals.size(); ++i)
    {
        CHECK_CLOSE(1.0, normals[i].norm(), tol);
        CHECK_CLOSE(1.0, tan1[i].norm(), tol);
        CHECK_CLOSE(0.0, normals[i].dot(tan1[i]), tol);
    }

    // This scheme works on the same mesh, so the old properties still exist and
    // the new ones need another name. The old vertices keep their ids
    scheme.subdivide(1);
    CHECK_CLOSE(0.0, maxDistance(limits,  scheme.vertex_limits("v:limit1").vector()), tol);
    CHECK_CLOSE(0.0, maxDistance(normals, scheme.vertex_normal_limits("v:normal1").vector()), tol);
}

TEST(CatmullClark_NormalizeOff)
{
    Mesh m = bend(cube());
    gsCatmullClark<real_t> scheme(&m);
    const Points unitNormals  = scheme.vertex_normal_limits("v:normal0").vector();
    const Points unitTangents = scheme.vertex_tangent_limits("v:tanvec0").vector();

    scheme.options().setSwitch("normalize", false);
    auto normals  = scheme.vertex_normal_limits("v:normal1");
    auto tangents = scheme.vertex_tangent_limits("v:tanvec1");
    real_t lengthDiff = 0;
    for (auto v : m.vertices())
    {
        CHECK_CLOSE(0.0, (normals[v].normalized()  - unitNormals[v.idx()]).norm(), tol);
        CHECK_CLOSE(0.0, (tangents[v].normalized() - unitTangents[v.idx()]).norm(), tol);
        lengthDiff = math::max(lengthDiff, math::abs(normals[v].norm() - 1));
    }
    CHECK( lengthDiff > 0.01 ); // the length was really kept
}

} // SUITE
