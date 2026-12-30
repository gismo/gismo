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
    typedef typename gsSurfMesh<Scalar>::Point Point;
    typedef typename gsSurfMesh<Scalar>::Vertex Vertex;
    typedef typename gsSurfMesh<Scalar>::Edge Edge;
    typedef typename gsSurfMesh<Scalar>::Halfedge Halfedge;

    gsSurfMesh<Scalar>& mesh = *this->m_mesh;
    const index_t mask = this->m_options.askInt("loop.maskType", 1);

    // Triangulate the current mesh, in order to have a pure triangle mesh
    for (auto f : mesh.faces())
        if (mesh.valence(f) > 3)
            mesh.triangulate(f);

    // Corners: detected only once, and then passed to the next subdivision steps
    const bool keepCorners = this->m_options.askInt("loop.boundaryMask", 0) == 1;
    typename gsSurfMesh<Scalar>::template Vertex_property<bool> corner;
    if (keepCorners)
    {
        corner = mesh.template get_vertex_property<bool>("v:corner");
        if (!corner)
        {
            const Scalar angle    = this->m_options.askReal("loop.cornerAngle", 110);
            const Scalar cosAngle = math::cos(angle * EIGEN_PI / 180);
            corner = mesh.template add_vertex_property<bool>("v:corner", false);
            for (auto v : mesh.vertices())
                corner[v] = is_corner(v, cosAngle);
        }
    }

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
    typedef typename gsSurfMesh<Scalar>::Point Point;
    typedef typename gsSurfMesh<Scalar>::Halfedge Halfedge;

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

    Scalar a; // weight of each neighbour
    if (n == 6)         // regular vertex (same for both masks)
        a = (Scalar)1 / 16;
    else if (n == 3)    // same for both masks
        a = (Scalar)3 / 16;
    else if (mask == 0) // simplified mask (Warren, Weimer 2002)
        a = (Scalar)3 / (8 * n);
    else // original mask (Loop 1987)
    {
        const Scalar c = 0.375 + 0.25 * math::cos(2 * EIGEN_PI / n);
        a = (0.625 - c * c) / n;
    }

    return (1 - n * a) * p + a * sum;
}

template <class Scalar>
typename gsSurfMesh<Scalar>::Point
gsLoop<Scalar>::edge_point(typename gsSurfMesh<Scalar>::Edge e) const
{
    typedef typename gsSurfMesh<Scalar>::Point Point;
    typedef typename gsSurfMesh<Scalar>::Halfedge Halfedge;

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

} // namespace gismo
