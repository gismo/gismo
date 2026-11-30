/** @file gsFrogMesh.h

    @brief Quad mesh with a global bidegree, carrying FROG-spline topology.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <gsMesh2/gsSurfMesh.h>
#include <gsCore/gsBoxTopology.h>
#include <gsCore/gsMultiPatch.h>
#include <gsNurbs/gsKnotVector.h>
#include <gsNurbs/gsTensorBSpline.h>

namespace gismo
{

/**
    @brief Quad mesh with a global bidegree (p,q) for FROG splines.

    A FROG spline lives on a mesh of quadrangular faces; every face carries a
    tensor-product Bezier patch of the same bidegree (p,q) on the whole mesh.
    This class bundles the combinatorial mesh (gsSurfMesh) with the bidegree
    and provides the topological glue (edge interfaces / boundary sides) that
    G+Smo assemblers expect from a gsMultiPatch / gsMultiBasis.

    Convention: the four corners of a face f are the to_vertex() of its four
    halfedges in counter-clockwise order (next_halfedge), starting from
    mesh.halfedge(f). Local side k (k=0..3) is the edge from corner k to
    corner k+1 and corresponds to boxSide south, east, north, west for
    k=0..3, i.e. corner 0 sits at parameter (0,0) of the face's Bezier patch.

    \ingroup Frog
*/
template<class T>
class gsFrogMesh
{
public:
    typedef gsSurfMesh<T> Mesh;
    typedef typename Mesh::Vertex   Vertex;
    typedef typename Mesh::Halfedge Halfedge;
    typedef typename Mesh::Face     Face;
    typedef typename Mesh::Edge     Edge;

    typedef memory::shared_ptr<gsFrogMesh>       Ptr;
    typedef memory::shared_ptr<const gsFrogMesh> ConstPtr;

    gsFrogMesh() : m_degU(0), m_degV(0) { }

    gsFrogMesh(const Mesh & mesh, short_t degU, short_t degV)
        : m_mesh(mesh), m_degU(degU), m_degV(degV) { checkQuads(); }

    const Mesh & mesh() const { return m_mesh; }
    Mesh &       mesh()       { return m_mesh; }

    /// Bidegree: degree(0)=p (u-direction), degree(1)=q (v-direction)
    short_t degree(short_t dir) const { return dir == 0 ? m_degU : m_degV; }
    void setDegree(short_t p, short_t q) { m_degU = p; m_degV = q; }

    /// Mesh with the same combinatorics but bidegree elevated by k in both directions
    Ptr degreeElevated(short_t k = 1) const
    { return Ptr(new gsFrogMesh<T>(m_mesh, m_degU + k, m_degV + k)); }

    index_t nFaces() const    { return static_cast<index_t>(m_mesh.n_faces()); }
    index_t nVertices() const { return static_cast<index_t>(m_mesh.n_vertices()); }

    /// true if v lies on the mesh boundary
    bool isBoundaryVertex(Vertex v) const { return m_mesh.is_boundary(v); }

    /// Number of edges at vertex v (4 = regular vertex, otherwise extraordinary)
    index_t valence(Vertex v) const { return static_cast<index_t>(m_mesh.valence(v)); }

    /// Extraordinary vertices: interior vertices with valence != 4
    /// (boundary vertices are not extraordinary)
    std::vector<Vertex> extraordinaryVertices() const
    {
        std::vector<Vertex> res;
        for (typename Mesh::Vertex_iterator it = m_mesh.vertices_begin();
             it != m_mesh.vertices_end(); ++it)
            if (!isBoundaryVertex(*it) && valence(*it) != 4) res.push_back(*it);
        return res;
    }

    /// Check that any two extraordinary vertices are at least \a minDist edges
    /// apart (BFS distance in the edge graph). Throws (GISMO_ASSERT) otherwise.
    /// The FROG loader uses minDist = 4 (see gsFrogBuildCouplingMap).
    void checkEVSeparation(index_t minDist = 4) const;

    /// Faces around vertex \a v in counter-clockwise order (one per incident edge)
    std::vector<Face> facesAround(Vertex v) const;

    /// Abstract single-EV disk mesh matching the template layout: \a valence
    /// sectors, each a \a rings x \a rings grid of quads (total
    /// valence*rings*rings faces); patch (s,a,b) of a FROG template is exactly
    /// face (s,a,b) here, with the wedge identification (s,0,x) ~ (s+1,x,0)
    /// and the center vertex shared by all sectors. Vertex positions are left
    /// at the origin (the mesh is combinatorial). Bidegree (p,q) can be set
    /// directly here (default 0,0 = unset).
    static gsFrogMesh makeSingleEV(index_t valence, index_t rings, short_t p = 0, short_t q = 0);

    /// Local side k (0..3) of face f as a halfedge: side k is the edge from
    /// corner k to corner k+1 (corner k = from_vertex of side k). Note that
    /// gsSurfMesh stores halfedge(f) = the *last* added edge (v_{n-1}->v_0),
    /// so we start from next_halfedge(halfedge(f)).
    Halfedge halfedgeOfSide(Face f, short_t k) const
    {
        Halfedge h = m_mesh.next_halfedge(m_mesh.halfedge(f)); // v0 -> v1
        for (short_t i = 0; i < k; ++i) h = m_mesh.next_halfedge(h);
        return h;
    }

    /// Local side index (0..3) of halfedge h within face f (-1 if not on f);
    /// consistent with halfedgeOfSide (side k = edge corner k -> corner k+1)
    short_t sideOfHalfedge(Face f, Halfedge h) const
    {
        Halfedge g = m_mesh.next_halfedge(m_mesh.halfedge(f)); // side 0
        for (short_t k = 0; k < 4; ++k)
        {
            if (g == h) return k;
            g = m_mesh.next_halfedge(g);
        }
        return -1;
    }

    /// Map local side k (0..3) to the boxSide of the face's unit-square patch
    static boxSide sideToBoxSide(short_t k)
    {
        static const boxSide sides[4] =
            { boxSide(boundary::south), boxSide(boundary::east),
              boxSide(boundary::north), boxSide(boundary::west) };
        return sides[k];
    }

    /// Clamped single-span knot vector [0^(deg+1), 1^(deg+1)] of a Bezier patch
    static gsKnotVector<T> bezierKnotVector(short_t deg)
    { return gsKnotVector<T>(T(0), T(1), 0, deg + 1, 1, deg); }

    /// Tensor-product Bezier basis of bidegree (p,q) on the unit square
    gsTensorBSplineBasis<2,T> bezierBasis() const
    { return gsTensorBSplineBasis<2,T>(bezierKnotVector(m_degU), bezierKnotVector(m_degV)); }

    /// Tensor-product Bezier patch on face \a face with control grid \a coefs
    /// (coefs: (p+1)(q+1) x dim, G+Smo geometry convention; grid index (i,j)
    /// corresponds to local parameter (i/p, j/q))
    gsTensorBSpline<2,T> bezierPatch(index_t face, const gsMatrix<T> & coefs) const
    { return gsTensorBSpline<2,T>(bezierBasis(), coefs); }

    /// Boundary sides and edge interfaces of the mesh, in G+Smo topology format.
    /// Interior edges become (conforming) interfaces between the two adjacent
    /// faces; mesh boundary edges become boundary sides.
    void topologyVectors(std::vector<patchSide> & boundary,
                         std::vector<boundaryInterface> & interfaces) const;

    /// C^-1 multi-patch of per-face Bezier patches with edge interfaces.
    /// This is the natural geometry map for IGA on a FROG domain, and is also
    /// what gets written to Paraview/XML.
    gsMultiPatch<T> toMultiPatch(const std::vector<gsMatrix<T> > & faceCoefs) const;

private:
    void checkQuads() const
    {
        for (typename Mesh::Face_iterator it = m_mesh.faces_begin();
             it != m_mesh.faces_end(); ++it)
        {
            index_t n = 0;
            const Halfedge start = m_mesh.halfedge(*it);
            Halfedge h = start;
            do { ++n; h = m_mesh.next_halfedge(h); } while (h != start);
            GISMO_ASSERT(n == 4, "gsFrogMesh requires a mesh of quadrangular faces (face "
                           << it->idx() << " has " << n << " edges).");
        }
    }

    Mesh   m_mesh;
    short_t m_degU, m_degV;
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include <gsFrog/gsFrogMesh.hpp>
#endif
