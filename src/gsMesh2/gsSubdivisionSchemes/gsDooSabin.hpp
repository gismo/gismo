/** @file gsDooSabin.hpp

    @brief Doo-Sabin subdivision on a  mesh.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris, D. Tolis, L. Mussmaecher
*/

#pragma once

#include <gsMesh2/gsSubdivisionSchemes/gsDooSabin.h>
#include <gsMesh2/gsSurfMesh.h>

namespace gismo
{

template <class Scalar>
void gsDooSabin<Scalar>::subdivide_impl()
{
    typedef typename gsSurfMesh<Scalar>::Vertex Vertex;
    typedef typename gsSurfMesh<Scalar>::Face Face;
    typedef typename gsSurfMesh<Scalar>::Halfedge Halfedge;

    index_t option = this->m_options.askInt("ds.boundaryMask");

    // New Mesh instance
    gsSurfMesh<Scalar> new_mesh;

    new_mesh.reserve(2 * this->m_mesh->n_edges(),
                     2 * (this->m_mesh->n_vertices() + this->m_mesh->n_faces() + this->m_mesh->n_edges()),
                     this->m_mesh->n_vertices() + this->m_mesh->n_faces() + this->m_mesh->n_edges());

    // Make a map to identify the new vertices
    std::map<Halfedge, Vertex> Map;

    // Create the vertices images and assign them to a halfedge
    for (auto he : this->m_mesh->halfedges()) // for all halfedges
    {
        if (!this->m_mesh->is_boundary(he))
        {
            if (option > 0) // trimmed cases (option = 1).
            {
                Map[he] = new_mesh.add_vertex(ds_image_point_calc(he));
            }
            else // Chaikin boundary (option = 0)
            {
                Map[he] = new_mesh.add_vertex(ds_image_point_calc_interpolation(he));
            }
        }
    }

    std::vector<Vertex> ffv;
    // For all vertices create V-faces
    for (auto v : this->m_mesh->vertices())
    {
        ffv.clear();
        for (auto he : this->m_mesh->halfedges(v))
        {
            if (!this->m_mesh->is_boundary(he))
            {
                ffv.push_back(Map[he]);
            }
        }

        if (ffv.size() <= 2) // boundary vertex with 1 or 2 faces: no V-face
            continue;

        new_mesh.add_face(ffv); // V-face
    }

    // For all faces create F-Faces
    for (auto f : this->m_mesh->faces())
    {
        ffv.clear();
        for (auto he : this->m_mesh->halfedges(f))
            ffv.push_back(Map[he]);
        new_mesh.add_face(ffv); // F-face
    }

    Halfedge h;
    // For all non-boundary edges create E-Faces
    for (auto ee : this->m_mesh->edges())
    {
        if (!(this->m_mesh->is_boundary(ee)))
        {
            ffv.clear();
            h = this->m_mesh->halfedge(ee, 0);
            ffv.push_back(Map[h]);
            h = this->m_mesh->cw_rotated_halfedge(h);
            ffv.push_back(Map[h]);
            h = this->m_mesh->prev_halfedge(h);
            ffv.push_back(Map[h]);
            h = this->m_mesh->cw_rotated_halfedge(h);
            ffv.push_back(Map[h]);
            new_mesh.add_face(ffv); // E-face
        }
    }

    *this->m_mesh = std::move(new_mesh);
}

template <class Scalar>
typename gsSurfMesh<Scalar>::Point
gsDooSabin<Scalar>::ds_image_point_calc_interpolation(Halfedge hf)
{
    typedef typename gsSurfMesh<Scalar>::Vertex Vertex;

    const Vertex   oldv = this->m_mesh->from_vertex(hf);
    const Halfedge hp   = this->m_mesh->prev_halfedge(hf);

    // The two edges of this face that meet at oldv
    const bool outBoundary = this->m_mesh->touches_boundary(hf); // oldv -> next
    const bool inBoundary  = this->m_mesh->touches_boundary(hp); // prev -> oldv

    // Corner (oldv belongs to one face only): the position is kept
    if (outBoundary && inBoundary)
        return this->m_mesh->position(oldv);

    // One boundary edge: Chaikin rule along that edge
    if (outBoundary)
        return 0.75 * this->m_mesh->position(oldv)
             + 0.25 * this->m_mesh->position(this->m_mesh->to_vertex(hf));
    if (inBoundary)
        return 0.75 * this->m_mesh->position(oldv)
             + 0.25 * this->m_mesh->position(this->m_mesh->from_vertex(hp));

    // No boundary edge at oldv in this face (interior vertex, or middle
    // face of a boundary vertex): regular Doo-Sabin mask
    return ds_image_point_calc(hf);
}


template <class Scalar>
typename gsSurfMesh<Scalar>::Point
gsDooSabin<Scalar>::ds_image_point_calc(Halfedge hf)
{
    unsigned int face_valence{ this->m_mesh->valence(this->m_mesh->face(hf)) };

    Point coords;
    coords.setZero();

    int tempj = 0;
    Scalar val = 0.0;
    // Coefficient of the first (current) vertex (i=j case)
    val = (Scalar)(face_valence + 5) / (4 * face_valence);
    coords += val * this->m_mesh->position(this->m_mesh->from_vertex(hf));
    Scalar sum_val = val;
    Halfedge next_he = this->m_mesh->next_halfedge(hf);

    // Creating the mask (image vertex coefficients) by looping to the number
    // of halfedges until I reach the initial half-edge (case i!=j).
    while (next_he != hf)
    {
        tempj++;
        val = (3 + 2 * math::cos(2.0 * EIGEN_PI * (0 - tempj) / face_valence)) / (4 * face_valence);
        coords += val * this->m_mesh->position(this->m_mesh->from_vertex(next_he));
        next_he = this->m_mesh->next_halfedge(next_he);
        sum_val += val;

    }

    return coords;

}

template <class Scalar>
typename gsSurfMesh<Scalar>::template Face_property<typename gsSurfMesh<Scalar>::Point>
gsDooSabin<Scalar>::face_limits(std::string label)
{
    const bool trimmed = this->m_options.askInt("ds.boundaryMask") > 0;
    auto limits = this->m_mesh->template face_property<Point>(label, Point(0, 0, 0));

#   pragma omp parallel for default(shared)
    for (auto fit = this->m_mesh->faces_begin(); fit < this->m_mesh->faces_end(); ++fit)
    {
        // Fixed points of the face: corners and midpoints of single boundary edges
        Point sum;
        sum.setZero();
        index_t k = 0;

        if (!trimmed)
        {
            for (auto h : this->m_mesh->halfedges(*fit))
            {
                if (!this->m_mesh->touches_boundary(h))
                    continue;

                if (this->m_mesh->touches_boundary(this->m_mesh->next_halfedge(h)))
                {
                    // Corner between h and the next boundary edge
                    sum += this->m_mesh->position(this->m_mesh->to_vertex(h));
                    ++k;
                }
                else if (!this->m_mesh->touches_boundary(this->m_mesh->prev_halfedge(h)))
                {
                    // Single boundary edge: its midpoint is fixed (Chaikin)
                    sum += 0.5 * (this->m_mesh->position(this->m_mesh->from_vertex(h)) +
                                  this->m_mesh->position(this->m_mesh->to_vertex(h)));
                    ++k;
                }
            }
        }

        if (k > 0)
            limits[*fit] = sum / (real_t)(k);
        else // Interior face or trimmed boundary
            limits[*fit] = this->m_mesh->face_barycenter(*fit);
    }

    return limits;
}

template <class Scalar>
typename gsSurfMesh<Scalar>::template Face_property<typename gsSurfMesh<Scalar>::Point>
gsDooSabin<Scalar>::face_normal_limits(std::string label)
{
    const bool normalize = this->m_options.askSwitch("normalize");
    const bool trimmed   = this->m_options.askInt("ds.boundaryMask") > 0;
    auto points = this->m_mesh->points();
    auto limits = this->m_mesh->template face_property<Point>(label, Point(0, 0, 0));

#   pragma omp parallel for default(shared)
    for (auto fit = this->m_mesh->faces_begin(); fit < this->m_mesh->faces_end(); ++fit)
    {
        Point t1, t2;
        face_limit_plane(*fit, trimmed, t1, t2);
        Point nrm = t1.cross(t2);
        if (normalize)
            nrm.normalize();
        limits[*fit] = nrm;
    }

    return limits;
}

template <class Scalar>
typename gsSurfMesh<Scalar>::template Face_property<typename gsSurfMesh<Scalar>::Point>
gsDooSabin<Scalar>::face_tangent_limits(std::string label)
{
    const bool normalize = this->m_options.askSwitch("normalize");
    const bool trimmed   = this->m_options.askInt("ds.boundaryMask") > 0;
    auto tangents1 = this->m_mesh->template face_property<Point>(label, Point(0, 0, 0));
    auto tangents2 = this->m_mesh->template face_property<Point>(label + "2", Point(0, 0, 0));

#   pragma omp parallel for default(shared)
    for (auto fit = this->m_mesh->faces_begin(); fit < this->m_mesh->faces_end(); ++fit)
    {
        Point t1, t2;
        face_limit_plane(*fit, trimmed, t1, t2);
        if (normalize)
        {
            t1.normalize();
            t2.normalize();
        }
        tangents1[*fit] = t1;
        tangents2[*fit] = t2;
    }
    return tangents1;
}

template <class Scalar>
void gsDooSabin<Scalar>::face_limit_plane(typename gsSurfMesh<Scalar>::Face f, bool trimmed,
                                          Point& t1, Point& t2)
{
    auto points = this->m_mesh->points();
    const index_t n = this->m_mesh->valence(f);
    // Find the fixed points of the face (see face_limits)

    Halfedge hb;
    bool corner = false;
    index_t k = 0;
    if (!trimmed)
    {
        for (auto h : this->m_mesh->halfedges(f))
        {
            if (!this->m_mesh->touches_boundary(h))
                continue;
            if (this->m_mesh->touches_boundary(this->m_mesh->next_halfedge(h)))
            {
                hb = h; corner = true; ++k;
            }
            else if (!this->m_mesh->touches_boundary(this->m_mesh->prev_halfedge(h)))
            {
                hb = h; corner = false; ++k;
            }
        }
    }

    // Limit tangents: eigenvectors of the subdivision matrix of the face
    t1.setZero();
    t2.setZero();

    if (k == 1 && corner) // corner: directions of the two boundary edges
    {
        const Point c = points[this->m_mesh->to_vertex(hb)];
        t1 = points[this->m_mesh->to_vertex(this->m_mesh->next_halfedge(hb))] - c;
        t2 = points[this->m_mesh->from_vertex(hb)] - c;
    }
    else if (k == 1) // single boundary edge p0 -> p1
    {
        const Point p0 = points[this->m_mesh->from_vertex(hb)];
        const Point p1 = points[this->m_mesh->to_vertex(hb)];
        const Point m  = 0.5 * (p0 + p1);

        const Scalar c   = math::cos(EIGEN_PI / n);
        const Scalar c1  = -2 * c;
        const Scalar c2  = (Scalar)(n) / 2 - 2 * c * c;
        const Scalar tr  = 3 * (n - 2) + 2 * c2;
        const Scalar det = 6 * ((n - 2) * c2 - c1 * c1);
        const Scalar nu  = (tr + math::sqrt(tr * tr - 4 * det)) / 2;
        const Scalar beta = (nu - 3 * (n - 2)) / (3 * c1);

        t1 = p1 - p0;
        Halfedge h = this->m_mesh->next_halfedge(this->m_mesh->next_halfedge(hb));
        for (index_t i = 2; i < n; ++i)
        {
            const Scalar w = 1 + beta * math::cos((2 * i - 1) * EIGEN_PI / n);
            t2 += w * (points[this->m_mesh->from_vertex(h)] - m);
            h = this->m_mesh->next_halfedge(h);
        }
    }
    else // interior face, trimmed boundary or several fixed points
    {
        index_t i = 0;
        for (auto h : this->m_mesh->halfedges(f))
        {
            t1 += math::cos(2 * i * EIGEN_PI / n) * points[this->m_mesh->from_vertex(h)];
            t2 += math::sin(2 * i * EIGEN_PI / n) * points[this->m_mesh->from_vertex(h)];
            ++i;
        }
    }
}


} // namespace gismo
