/** @file gsLoop.h

    @brief Loop subdivision on a triangular  mesh.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris, D. Tolis, L. Mussmaecher
*/

#pragma once

#include <gsMesh2/gsSubdivisionScheme.h>

namespace gismo
{

/// class for subdivision schemes in polygonal meshes.
template <class Scalar=real_t>
class GISMO_EXPORT gsLoop : public gsSubdivisionScheme<Scalar>
{

public:

    typedef gsSubdivisionScheme<Scalar> Base;
    typedef typename gsSurfMesh<Scalar>::Point Point;
    typedef typename gsSurfMesh<Scalar>::Halfedge Halfedge;

public: // Constructors

    /// \brief Constructor with a mesh to target.
    ///
    /// Constructor that accepts a mesh to be targeted by this constructor.
    /// Creates the 'loop.maskType' option and initializes it with value `1`.
    ///
    /// loop.maskType:
    ///  * 0 - Simplified Loop's scheme. (cf. book Warren, Weimer 2002)
    ///
    ///  * 1 - Original Loop's scheme.  (cf. book Loop 1987)
    ///
    /// loop.boundaryMask:
    ///  * 0 - All corners are rounded.
    ///
    ///  * 1 - The corners keep their position. They are the vertices marked in
    ///        the vertex property "v:corner". If it does not exist, it is
    ///        created using the angle `loop.cornerAngle`.
    ///
    explicit gsLoop(gsSurfMesh<Scalar>* mesh = nullptr) : gsSubdivisionScheme<Scalar>()
    {
        this->m_options.addInt("loop.maskType", "Option for mask in Loop subdivision scheme",1);
        this->m_options.addInt("loop.boundaryMask", "Option for the boundary corners in Loop subdivision scheme",0);
        this->m_options.addReal("loop.cornerAngle", "Boundary vertices with a smaller angle (degrees) are corners",110);
        this->assign(mesh);
    }

public:
    void subdivide_impl() GISMO_OVERRIDE;


public:
    /// \brief Compute vertex limit positions.
    ///
    /// The limit of an interior vertex is a weighted average of the vertex and
    /// its neighbours. A boundary vertex uses only its two neighbours along the
    /// boundary, and a corner that is kept is its own limit.
    ///
    /// The mesh must be a triangle mesh.
    ///
    /// \param label Name of the vertex property; existing values are overwritten.
    typename gsSurfMesh<Scalar>::template Vertex_property<Point>
    vertex_limits(std::string label = "v:limit");

    /// \brief Compute vertex limit normals.
    ///
    /// The normal is the cross product of two limit tangents, which are given
    /// by the eigenvectors of the subdivision matrix around the vertex:
    ///
    ///  * Interior vertex: two directions given by all its neighbours.
    ///
    ///  * Boundary vertex: the direction along the boundary, and a direction
    ///    that points into the surface.
    ///
    ///  * Corner that is kept: the directions of its two boundary edges.
    ///
    /// The normals are exact for interior vertices, for boundary vertices with
    /// up to 5 triangles, and for kept corners with up to 2 triangles. In the
    /// other cases the limit normal is not unique.
    ///
    /// The normals follow the orientation of the faces, and
    /// have unit length if the option `normalize` is true (default).
    /// The mesh must be a triangle mesh.
    ///
    /// \param label Name of the vertex property; existing values are overwritten.
    typename gsSurfMesh<Scalar>::template Vertex_property<Point>
    vertex_normal_limits(std::string label = "v:normal");

    /// \brief Compute vertex limit tangents.
    ///
    /// Computes two directions that span the limit tangent plane of each vertex.
    /// The first one is returned, and the second one is stored in the vertex
    /// property with the same label followed by "2". Their cross product has
    /// the direction of the limit normal (see vertex_normal_limits), but in
    /// general they are not perpendicular to each other.
    ///
    ///  * Boundary vertex: the first tangent follows the boundary, and the
    ///    second one points into the surface.
    ///
    ///  * Corner that is kept: the directions of its two boundary edges.
    ///
    ///  * Interior vertex: they depend on the first neighbour of the vertex.
    ///
    /// The tangents have unit length if the option `normalize` is true (default).
    /// The mesh must be a triangle mesh.
    ///
    /// \param label Name of the first vertex property; existing values are
    /// overwritten.
    typename gsSurfMesh<Scalar>::template Vertex_property<Point>
    vertex_tangent_limits(std::string label = "v:tanvec");

private: // Helper functions

    /// \brief returns point derived from vertex \a v masks
    ///
    /// \param v Considered vertex.
    /// \param mask Used mask type.
    Point vertex_point(typename gsSurfMesh<Scalar>::Vertex v, index_t mask) const;

    /// \brief returns point derived from edge \a e mask
    ///
    /// \param e Considered edge.
    Point edge_point(typename gsSurfMesh<Scalar>::Edge e) const;

    /// \brief returns true if \a v is a corner of the boundary.
    ///
    /// \param v        Considered vertex.
    /// \param cosAngle Cosine of the largest angle that counts as a corner.
    bool is_corner(typename gsSurfMesh<Scalar>::Vertex v, Scalar cosAngle) const;

    /// \brief Returns the weight of each neighbour for an interior vertex.
    ///
    /// \param n    Valence of the vertex.
    /// \param mask Used mask type.
    Scalar neighbour_weight(index_t n, index_t mask) const;

    /// \brief Returns the property with the corners that are kept.
    ///
    /// The corners are detected if the property does not exist. The returned
    /// property is invalid if all corners are rounded.
    typename gsSurfMesh<Scalar>::template Vertex_property<bool> corner_property();

    /// \brief Computes two directions that span the limit tangent plane.
    ///
    /// \param v      Considered vertex.
    /// \param corner True if the vertex is a corner that is kept.
    /// \param t1     First tangent (output).
    /// \param t2     Second tangent (output), such that t1 x t2 is the normal.
    void vertex_limit_plane(typename gsSurfMesh<Scalar>::Vertex v, bool corner,
                            Point& t1, Point& t2) const;

};//namespace internal

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsLoop.hpp)
#endif
