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


};//namespace internal

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsLoop.hpp)
#endif
