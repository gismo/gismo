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

    /// \brief Compute face limit positions.
    ///
    /// The limit is the barycenter of the face, except for faces with boundary
    /// edges when `ds.boundaryMask` is 0. The limit of these faces is given by
    /// their fixed points, i.e. the points that keep their position at every
    /// subdivision step:
    ///
    ///  * the corners (both edges of the face at the vertex are boundary edges),
    ///
    ///  * the midpoints of single boundary edges (both neighbouring edges in
    ///    the face are interior).
    ///
    /// With one fixed point, the face shrinks to it. With more, the face does
    /// not shrink to a point, and the average of the fixed points is returned.
    ///
    /// \param label Name of the face property; existing values are overwritten.
    typename gsSurfMesh<Scalar>::template Face_property<Point> face_limits(std::string label = "f:limit");

    /// \brief Compute face limit normals.
    ///
    /// The normal is the cross product of two limit tangents of the face. These
    /// are the directions that dominate when the face shrinks to its limit
    /// point, and are given by the eigenvectors of its subdivision matrix.
    ///
    /// For interior faces, and for all faces when `ds.boundaryMask` is 1, the
    /// eigenvectors of the regular Doo-Sabin mask are used. 
    ///
    /// When `ds.boundaryMask` is 0, the tangents of a face with boundary edges depend
    /// on its fixed points (see face_limits):
    ///
    ///  * Single boundary edge: the direction of the edge, and a weighted
    ///    average of the directions from its midpoint to the other vertices.
    ///
    ///  * Corner: the directions of the two boundary edges at the corner.
    ///
    ///  * Several fixed points: the limit normal is not unique, and the rule of
    ///    the interior faces is used.
    ///
    /// The normals are exact, except for faces with several fixed points and for
    /// corners of faces with more than valence = 6, which have no unique normal.
    ///
    /// The normals follow the orientation of the faces, and
    /// have unit length if the option `normalize` is true (default).
    ///
    /// \param label Name of the face property; existing values are overwritten.
    typename gsSurfMesh<Scalar>::template Face_property<Point> face_normal_limits(std::string label = "f:normal");

    /// \brief Compute face limit tangents.
    ///
    /// Computes two directions that span the limit tangent plane of each face.
    /// The first one is returned, and the second one is stored in the face
    /// property with the same label followed by "2". Their cross product has
    /// the direction of the limit normal, but in general they are not
    /// perpendicular to each other.
    ///
    /// For faces with boundary edges when `ds.boundaryMask` is 0:
    ///
    ///  * Single boundary edge: the first tangent is the direction of the edge,
    ///    and the second one points into the face.
    ///
    ///  * Corner: the directions of the two boundary edges at the corner.
    ///
    /// In all other cases, they depend on the first vertex of the face.
    ///
    /// The tangents have unit length if the option `normalize` is true (default).
    ///
    /// \param label Name of the first face property; existing values are
    /// overwritten.
    typename gsSurfMesh<Scalar>::template Face_property<Point> face_tangent_limits(std::string label = "f:tanvec");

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

    void face_limit_plane(typename gsSurfMesh<Scalar>::Face f, bool trimmed, Point& t1, Point& t2);

                                          
}; // class gsDooSabin

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsDooSabin.hpp)
#endif
