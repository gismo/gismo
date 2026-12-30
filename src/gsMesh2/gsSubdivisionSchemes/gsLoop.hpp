/** @file gsLoop.hpp

    @brief Loop subdivision on a triangular mesh.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris, D. Tolis
*/

#pragma once

#include <gsMesh2/gsSubdivisionSchemes/gsLoop.h>
#include <gsMesh2/gsSurfMesh.h>

namespace gismo
{

template <class Scalar>
void gsLoop<Scalar>::subdivide_impl()
{
    
    typedef typename gsSurfMesh<Scalar>::Vertex Vertex;
    typedef typename gsSurfMesh<Scalar>::Edge Edge;

    gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    const index_t mask = this->m_options.askInt("loop.maskType", 1);

    // Triangulate the current mesh, in order to have a pure triangle mesh
    for (auto f : mesh.faces())
        if (mesh.valence(f) > 3)
            mesh.triangulate(f);

    // Corners: detected only once, and then passed to the next subdivision steps
    auto corner = corner_property();
    const bool keepCorners = corner;

    const index_t nv = mesh.n_vertices();
    const index_t ne = mesh.n_edges();
    const index_t nf = mesh.n_faces();

    // New vertices: vertex v keeps its id, and edge e creates vertex nv + e
    gsSurfMesh<Scalar> nm;
    nm.reserve(nv + ne, 2 * ne + 3 * nf, 4 * nf);
    for (index_t i = 0; i < nv + ne; ++i)
        nm.add_vertex(Point(0, 0, 0));

    if (keepCorners)
    {
        auto newCorner = nm.template add_vertex_property<bool>("v:corner", false);
        for (index_t i = 0; i < nv; ++i)
            newCorner[Vertex(i)] = corner[Vertex(i)];
    }

#   pragma omp parallel for default(shared)
    for (index_t i = 0; i < nv; ++i)
    {
        const Vertex v(i);
        if (keepCorners && corner[v])
            nm.position(v) = mesh.position(v);
        else
            nm.position(v) = vertex_point(v, mask);
    }

#   pragma omp parallel for default(shared)
    for (index_t i = 0; i < ne; ++i)
        nm.position(Vertex(nv + i)) = edge_point(Edge(i));

    // New faces: face f creates the faces 4f (middle) and 4f+1,...,4f+3 (corners)
    for (auto f : mesh.faces())
    {
        const Halfedge h0 = mesh.halfedge(f);
        const Halfedge h1 = mesh.next_halfedge(h0);
        const Halfedge h2 = mesh.next_halfedge(h1);

        const Vertex e0(nv + mesh.edge(h0).idx());
        const Vertex e1(nv + mesh.edge(h1).idx());
        const Vertex e2(nv + mesh.edge(h2).idx());

        nm.add_triangle(e0, e1, e2);
        nm.add_triangle(mesh.from_vertex(h0), e0, e2);
        nm.add_triangle(mesh.from_vertex(h1), e1, e0);
        nm.add_triangle(mesh.from_vertex(h2), e2, e1);
    }

    mesh = std::move(nm);
}

template <class Scalar>
typename gsSurfMesh<Scalar>::Point
gsLoop<Scalar>::vertex_point(typename gsSurfMesh<Scalar>::Vertex v, index_t mask) const
{

    const gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    const Point p = mesh.position(v);

    if (mesh.is_isolated(v))
        return p;

    if (mesh.is_boundary(v))
    {
        // The halfedge of a boundary vertex is always on the boundary, so the
        // two neighbours along the boundary are found directly
        const Halfedge h = mesh.halfedge(v);
        return (6 * p + mesh.position(mesh.to_vertex(h))
                      + mesh.position(mesh.from_vertex(mesh.prev_halfedge(h)))) / 8;
    }

    // Interior vertex: sum of the neighbours and valence in one loop
    Point sum;
    sum.setZero();
    index_t n = 0;
    for (auto h : mesh.halfedges(v))
    {
        sum += mesh.position(mesh.to_vertex(h));
        ++n;
    }

    const Scalar a = neighbour_weight(n, mask); // weight of each neighbor

    return (1 - n * a) * p + a * sum;
}

template <class Scalar>
typename gsSurfMesh<Scalar>::Point
gsLoop<Scalar>::edge_point(typename gsSurfMesh<Scalar>::Edge e) const
{
    const gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    const Halfedge h = mesh.halfedge(e, 0);
    const Point ends = mesh.position(mesh.from_vertex(h)) + mesh.position(mesh.to_vertex(h));

    if (mesh.is_boundary(e))
        return ends / 2;

    // Opposite vertices of the two triangles
    const Halfedge o = mesh.opposite_halfedge(h);
    return (3 * ends + mesh.position(mesh.to_vertex(mesh.next_halfedge(h)))
                     + mesh.position(mesh.to_vertex(mesh.next_halfedge(o)))) / 8;
}

template <class Scalar>
bool gsLoop<Scalar>::is_corner(typename gsSurfMesh<Scalar>::Vertex v, Scalar cosAngle) const
{
    const gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    if (mesh.is_isolated(v) || !mesh.is_boundary(v))
        return false;

    // Directions of the two boundary edges
    const Halfedge h = mesh.halfedge(v);
    const Point a = mesh.position(mesh.to_vertex(h)) - mesh.position(v);
    const Point b = mesh.position(mesh.from_vertex(mesh.prev_halfedge(h))) - mesh.position(v);
    return a.dot(b) > cosAngle * a.norm() * b.norm();
}

template <class Scalar>
Scalar gsLoop<Scalar>::neighbour_weight(index_t n, index_t mask) const
{
    if (n == 6)    // regular vertex (same for both masks)
        return (Scalar)1 / 16;
    if (n == 3)    // same for both masks
        return (Scalar)3 / 16;
    if (mask == 0) // simplified mask (Warren, Weimer 2002)
        return (Scalar)3 / (8 * n);
    // original mask (Loop 1987)
    const Scalar c = 0.375 + 0.25 * math::cos(2 * EIGEN_PI / n);
    return (0.625 - c * c) / n;
}

template <class Scalar>
typename gsSurfMesh<Scalar>::template Vertex_property<bool>
gsLoop<Scalar>::corner_property()
{
    gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    typename gsSurfMesh<Scalar>::template Vertex_property<bool> corner;
    if (this->m_options.askInt("loop.boundaryMask", 0) != 1)
        return corner; // invalid: all corners are rounded

    corner = mesh.template get_vertex_property<bool>("v:corner");
    if (!corner)
    {
        const Scalar angle    = this->m_options.askReal("loop.cornerAngle", 110);
        const Scalar cosAngle = math::cos(angle * EIGEN_PI / 180);
        corner = mesh.template add_vertex_property<bool>("v:corner", false);
        for (auto v : mesh.vertices())
            corner[v] = is_corner(v, cosAngle);
    }
    return corner;
}

template <class Scalar>
typename gsSurfMesh<Scalar>::template Vertex_property<typename gsSurfMesh<Scalar>::Point>
gsLoop<Scalar>::vertex_limits(std::string label)
{
    typedef typename gsSurfMesh<Scalar>::Vertex Vertex;

    gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    GISMO_ENSURE(mesh.is_triangle_mesh(), "Loop limits need a triangle mesh.");
    GISMO_ENSURE(label != "v:point", "The limits cannot overwrite the vertex positions.");

    const index_t mask = this->m_options.askInt("loop.maskType", 1);
    auto corner = corner_property();
    auto limits = mesh.template vertex_property<Point>(label, Point(0, 0, 0));

    const index_t nv = mesh.n_vertices();
#   pragma omp parallel for default(shared)
    for (index_t i = 0; i < nv; ++i)
    {
        const Vertex v(i);
        const Point p = mesh.position(v);

        if (mesh.is_isolated(v) || (corner && corner[v]))
            limits[v] = p;
        else if (mesh.is_boundary(v)) // cubic B-spline curve
        {
            const Halfedge h = mesh.halfedge(v);
            limits[v] = (4 * p + mesh.position(mesh.to_vertex(h))
                               + mesh.position(mesh.from_vertex(mesh.prev_halfedge(h)))) / 6;
        }
        else
        {
            Point sum;
            sum.setZero();
            index_t n = 0;
            for (auto h : mesh.halfedges(v))
            {
                sum += mesh.position(mesh.to_vertex(h));
                ++n;
            }
            const Scalar a = neighbour_weight(n, mask);
            limits[v] = (3 * p + 8 * a * sum) / (3 + 8 * n * a);
        }
    }
    return limits;
}

template <class Scalar>
typename gsSurfMesh<Scalar>::template Vertex_property<typename gsSurfMesh<Scalar>::Point>
gsLoop<Scalar>::vertex_normal_limits(std::string label)
{
    typedef typename gsSurfMesh<Scalar>::Vertex Vertex;

    gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    GISMO_ENSURE(mesh.is_triangle_mesh(), "Loop limits need a triangle mesh.");

    const bool normalize = this->m_options.askSwitch("normalize");
    auto corner = corner_property();
    auto limits = mesh.template vertex_property<Point>(label, Point(0, 0, 0));

    const index_t nv = mesh.n_vertices();
#   pragma omp parallel for default(shared)
    for (index_t i = 0; i < nv; ++i)
    {
        const Vertex v(i);
        Point t1, t2;
        vertex_limit_plane(v, corner && corner[v], t1, t2);
        Point nrm = t1.cross(t2);
        if (normalize)
            nrm.normalize();
        limits[v] = nrm;
    }
    return limits;
}

template <class Scalar>
void gsLoop<Scalar>::vertex_limit_plane(typename gsSurfMesh<Scalar>::Vertex v, bool corner,
                                        Point& t1, Point& t2) const
{
    const gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    t1.setZero();
    t2.setZero();
    if (mesh.is_isolated(v))
        return;

    const index_t n = mesh.valence(v);
    Halfedge h = mesh.halfedge(v);

    if (!mesh.is_boundary(v))
    {
        for (index_t i = 0; i < n; ++i)
        {
            const Point q = mesh.position(mesh.to_vertex(h));
            t1 += math::cos(2 * i * EIGEN_PI / n) * q;
            t2 += math::sin(2 * i * EIGEN_PI / n) * q;
            h = mesh.ccw_rotated_halfedge(h);
        }
        return;
    }

    // Boundary: first and last neighbour in counter-clockwise order
    const Point p = mesh.position(v);
    const Point a = mesh.position(mesh.from_vertex(mesh.prev_halfedge(h))) - p;
    const Point b = mesh.position(mesh.to_vertex(h)) - p;

    t1 = a - b;      // along the boundary
    if (n == 2)      // one triangle
        t2 = a + b;
    else             // eigenvector of the largest eigenvalue across the boundary
    {
        const Scalar theta = EIGEN_PI / (n - 1);
        const Scalar c = math::cos(theta);
        const Scalar s = math::sin(theta);
        t2 = ((s - (1 + c) / s) / (1 + 2 * c)) * (a + b);

        h = mesh.ccw_rotated_halfedge(mesh.ccw_rotated_halfedge(h)); // second neighbour
        for (index_t j = 1; j < n - 1; ++j)
        {
            t2 += math::sin(j * theta) * (mesh.position(mesh.to_vertex(h)) - p);
            h = mesh.ccw_rotated_halfedge(h);
        }
    }

    if (corner)
    {
        // The two boundary edges, unless they are parallel. At a concave corner
        // they are swapped, to keep the orientation of the surface
        const Point e = a.cross(b);
        if (e.norm() > 1e-8 * a.norm() * b.norm())
        {
            const bool concave = e.dot(t1.cross(t2)) < 0;
            t1 = concave ? b : a;
            t2 = concave ? a : b;
        }
    }
}

template <class Scalar>
typename gsSurfMesh<Scalar>::template Vertex_property<typename gsSurfMesh<Scalar>::Point>
gsLoop<Scalar>::vertex_tangent_limits(std::string label)
{
    typedef typename gsSurfMesh<Scalar>::Vertex Vertex;

    gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    GISMO_ENSURE(mesh.is_triangle_mesh(), "Loop limits need a triangle mesh.");

    const bool normalize = this->m_options.askSwitch("normalize");
    auto corner = corner_property();
    auto tangents1 = mesh.template vertex_property<Point>(label, Point(0, 0, 0));
    auto tangents2 = mesh.template vertex_property<Point>(label + "2", Point(0, 0, 0));

    const index_t nv = mesh.n_vertices();
#   pragma omp parallel for default(shared)
    for (index_t i = 0; i < nv; ++i)
    {
        const Vertex v(i);
        Point t1, t2;
        vertex_limit_plane(v, corner && corner[v], t1, t2);
        if (normalize)
        {
            t1.normalize();
            t2.normalize();
        }
        tangents1[v] = t1;
        tangents2[v] = t2;
    }
    return tangents1;
}

} // namespace gismo
