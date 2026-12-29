/** @file gsDooSabin.h

    @brief Doo-Sabin subdivision scheme for polygonal meshes.
    
    Dual scheme generalizing uniform biquadratic B-splines
    (D. Doo, M. Sabin 1978). Every vertex, face and interior edge of the mesh
    creates a new V-, F- and E-face, respectively. A boundary vertex creates
    a V-face only if it belongs to at least 3 faces.
    
    The mesh is rebuilt at every step, so user-defined properties are lost.

    Author(s): A. Mantzaflaris, D. Tolis, L. Mussmaecher
*/

#pragma once

#include <gsMesh2/gsSubdivisionScheme.h>

namespace gismo
{

/// class for subdivision schemes in polygonal meshes.
template <class Scalar=real_t>
class GISMO_EXPORT gsDooSabin : public gsSubdivisionScheme<Scalar>
{
public:
    typedef gsSubdivisionScheme<Scalar> Base;
    typedef typename gsSurfMesh<Scalar>::Point Point;
    typedef typename gsSurfMesh<Scalar>::Halfedge Halfedge;

public: // Constructors

    /// \brief Constructor with a mesh to target.
    ///
    /// Creates the option `ds.boundaryMask` (default `0`), which sets the
    /// boundary treatment:
    ///
    ///  * 0 - Chaikin rule (Chaikin 1974) along the boundary edges. Corners,
    ///        i.e. vertices that belong to one face only, are interpolated. 
    ///
    ///  * 1 - Trimmed boundary: the regular Doo-Sabin mask is used everywhere,
    ///        so the boundary shrinks at every step.
    ///
    /// Properties of the implementation (step k to k+1):
    ///
    ///     1. Each non-boundary halfedge creates one new vertex, so the number of
    ///     new vertices is 2*(#edges) - (#boundary edges).
    ///     
    ///    2. In a closed mesh, the new vertex has the
    ///     same id as its halfedge.
    ///
    ///     3. If all vertices have valence >= 3, the new faces are
    ///     ordered as V-, F- and E-faces: vertex v, face f and edge e create
    ///     the faces v, nV + f and nV + nF + e respectively. When we have boundary vertices,
    ///     the counting is slightly modified since in the boundary we are not having necessery 
    ///     V-faces for regular boundary and corner.  
    explicit gsDooSabin(gsSurfMesh<Scalar>* mesh = nullptr) : gsSubdivisionScheme<Scalar>()
    {
        this->m_options.addInt("ds.boundaryMask", "Option for boundary masks in Doo-Sabin subdivision scheme",0);
        this->assign(mesh);
    }

public:
    void subdivide_impl() GISMO_OVERRIDE;

    /// Compute face limit positions
    typename gsSurfMesh<Scalar>::template Face_property<Point> face_limits(std::string label = "f:limit");

    /// Compute face limit normals
    typename gsSurfMesh<Scalar>::template Face_property<Point> face_normal_limits(std::string label = "f:normal");

    /// Compute face limit tangent
    typename gsSurfMesh<Scalar>::template Face_property<Point> face_tangent_limits(std::string label = "f:tanvec")
    {GISMO_NO_IMPLEMENTATION}



private: // Helper functions

    /// \brief Image of a vertex in a face, using the regular Doo-Sabin mask.
    ///
    /// \param hf Halfedge of the face, starting at the vertex, whose image will be computed.
    Point ds_image_point_calc(Halfedge hf);

    /// \brief Image of a vertex in a face, with the Chaikin rule on the boundary.
    ///
    /// A vertex has one image in each of its faces, and the rule is chosen
    /// separately for each face. It depends on how many of the two edges of
    /// the face that meet at the vertex are boundary edges. 
    /// So we have the following cases:
    ///  
    ///  * 0 - regular Doo-Sabin mask.
    ///
    ///  * 1 - Chaikin rule along the boundary edge,
    ///
    ///  * 2 - corner: the position is kept,
    ///
    /// Hence, for a boundary vertex the images are computed as follows:
    ///
    ///  * valence 2 (one face): corner, case 2.
    ///
    ///  * valence 3 (two faces): case 1 in both faces.
    ///
    ///  * valence >= 4 (three or more faces): case 1 in the first and the last
    ///    face, which contain the boundary edges of the vertex, and case 0 in
    ///    the faces between them, which have no boundary edge at the vertex.
    ///
    /// For an interior vertex, case 0 applies in all faces.
    ///
    /// \param hf Halfedge of the face, starting at the vertex.
    Point ds_image_point_calc_interpolation(Halfedge hf);
}; // class gsDooSabin

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsDooSabin.hpp)
#endif
