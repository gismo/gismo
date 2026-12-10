/** @file gsFrogMesh.h

    @brief Quad mesh with a global degree, carrying FROG-spline topology.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <array>
#include <map>
#include <vector>
#include <gsMesh2/gsSurfMesh.h>
#include <gsCore/gsBoxTopology.h>
#include <gsCore/gsMultiPatch.h>
#include <gsMatrix/gsSparseMatrix.h>
#include <gsNurbs/gsKnotVector.h>
#include <gsNurbs/gsTensorBSpline.h>

namespace gismo
{

template<class T> class gsFrogSpline;
template<class T> class gsFrogBasis;
template<class T> class gsParaviewCollection;


/**
    @brief Quad mesh with a global degree p for FROG splines.

    A FROG spline lives on a mesh of quadrangular faces; every face carries a
    tensor-product Bezier patch of the same degree p on the whole mesh.
    This class bundles the combinatorial mesh (gsSurfMesh) with the degree
    and provides the topological glue (edge interfaces / boundary sides) that
    G+Smo assemblers expect from a gsMultiPatch / gsMultiBasis.

    The mesh may additionally carry a geometry: one (p+1)^2 x geoDim control
    grid per face (empty by default, i.e. purely combinatorial). The number of
    geometry dimensions geoDim can be extended at runtime, e.g. by appending
    a matrix of coefficients, a FROG spline (element of a gsFrogBasis), or the
    geometry stored in a G+Smo XML file (see addDims / addDimsFromFile).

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

    gsFrogMesh() : m_degree(0) { }

    gsFrogMesh(const Mesh & mesh, short_t degree)
        : m_mesh(mesh), m_degree(degree) { checkQuads(); }

    const Mesh & mesh() const { return m_mesh; }
    Mesh &       mesh()       { return m_mesh; }

    /// Global degree p (same in both tensor directions)
    short_t degree() const { return m_degree; }
    void setDegree(short_t p) { m_degree = p; }

    /// Mesh with the same combinatorics but degree elevated by k; a stored
    /// geometry is elevated as well (same function, larger control grids)
    Ptr degreeElevated(short_t k = 1) const
    {
        Ptr res(new gsFrogMesh<T>(m_mesh, m_degree + k));
        res->m_layoutValence = m_layoutValence;
        res->m_layoutRings   = m_layoutRings;
        if (!m_coefs.empty())
        {
            std::vector<gsMatrix<T> > ec(nFaces());
            for (index_t f = 0; f < nFaces(); ++f)
            {
                gsTensorBSpline<2,T> patch = bezierPatch(f, m_coefs[f]);
                patch.degreeElevate(k);
                ec[f] = patch.coefs();
            }
            res->setCoefs(ec);
        }
        return res;
    }

    // ---- geometry storage (per-face control grids, variable geoDim) ----

    /// Number of geometry dimensions currently stored (0 = combinatorial only)
    index_t geoDim() const { return m_coefs.empty() ? 0 : static_cast<index_t>(m_coefs[0].cols()); }

    /// Per-face control grids ((p+1)^2 x geoDim); empty if no geometry stored
    const std::vector<gsMatrix<T> > & coefs() const { return m_coefs; }
    const gsMatrix<T> & coefs(index_t f) const { return m_coefs[f]; }
    gsMatrix<T> &       coefs(index_t f)       { return m_coefs[f]; }

    /// Set the per-face control grids (all faces, same geoDim = coefs[0].cols())
    void setCoefs(const std::vector<gsMatrix<T> > & coefs);

    /// Append \a extra as new geometry dimensions: extra[f] is the
    /// (p+1)^2 x k block added to face f (all faces, same k). If no geometry
    /// is stored yet, the storage is created (geoDim becomes k).
    void addDims(const std::vector<gsMatrix<T> > & extra);

    /// Append the single (p+1)^2 x k matrix \a block as new dimensions to every face
    void addDims(const gsMatrix<T> & block);

    /// Append the coefficients of the FROG spline \a s (an element of a
    /// gsFrogBasis on this mesh) as new geometry dimensions
    void addDims(const gsFrogSpline<T> & s);

    /// Remove the last \a k geometry dimensions
    void dropDims(index_t k = 1);

    /// Load a G+Smo XML file with one TensorBSpline2 geometry per face,
    /// labeled "patch_s_a_b" or "surface_s_a_b" (single-EV layout, see
    /// makeSingleEV), and append its coefficient columns as new geometry
    /// dimensions. Patches are mapped onto mesh faces with the same alignment
    /// rotation as the coupling-map loader (gsFrogBuildCouplingMap), so file
    /// geometry and basis functions share the mesh-local frame. Returns the
    /// number of dimensions added (the geoDim of the file's geometries).
    /// The file is read with gismo's gsXml loaders.
    /// If \a rings > 0, only the patches (s,a,b) with a,b < \a rings are loaded
    /// (the inner window; the remaining faces get zero coefs) — requires
    /// layoutRings() >= rings and the file to contain the whole window.
    /// (Defined in gsFrogLoader.hpp.)
    index_t addDimsFromFile(const std::string & fn, index_t rings = 0);

    /// Fill the geometry with the piecewise-linear interpolation of the mesh's
    /// vertex positions: each face gets the degree-p tensor-product Bezier
    /// control grid that interpolates its four corners (the exact degree-p
    /// representation of the linear geometry). geoDim becomes 3
    /// (gsSurfMesh points are 3D). Requires degree() > 0.
    void setLinearGeometry();

    /// Load a mesh file with gismo's mesh IO and wrap it as a gsFrogMesh of
    /// degree \a p with linear geometry (setLinearGeometry):
    /// .xml files via gsFileData/gsXml (a stored gsSurfMesh),
    /// .off/.obj/.stl via gsSurfMesh::read. The file is resolved via
    /// gsFileManager (data dir first, then as given).
    static gsFrogMesh fromMeshFile(const std::string & fn, short_t p);

    /// Synthetic single-EV disk mesh (makeSingleEV) of valence \a valence and
    /// degree \a p with R rings (R read from full-v<valence>p<p>.xml in
    /// \a frogDir), with the reference configuration
    /// <refDir>/refconfig-v<valence>p<p>.xml loaded as the first two geometry
    /// dims (x/y) via addDimsFromFile. Basis construction is left to the
    /// caller. (Defined in gsFrogLoader.hpp.)
    static gsFrogMesh makeSyntheticEV(index_t valence, short_t p,
                                     const std::string & frogDir,
                                     const std::string & refDir);

    /// Output of addFitDimension.
    struct FitResult
    {
        T linf = 0;           ///< L^infty error at the quadrature points
        T l2 = 0;             ///< L^2 error (absolute)
        T l2rel = 0;          ///< L^2 error (relative to the function)
        gsVector<T> coefs;    ///< global basis coefficients of the fit
    };

    /// Fit \a func (a function of the physical coordinates, e.g. a
    /// gsFunctionExpr in x/y/z) in \a basis on this mesh by least squares over
    /// \a quPerDir Gauss-Legendre points per direction on each patch.
    /// Quadrature is done in parameter space (patches are unit squares) with
    /// weights times the Jacobian determinant of the geometry map, i.e. a
    /// physical-space L2 fit; \a func is evaluated at the physical points.
    /// If func.domainDim() > geoDim(), zero dims are appended first, so the
    /// fit becomes a later dimension. The fitted control values are appended
    /// as one more geometry dimension. Returns the errors at the quadrature
    /// points (linf, l2, l2rel) and the global basis coefficients of the fit.
    /// Among all least-squares coefficient vectors (the generating system may
    /// be overcomplete, making the normal equations singular), the one
    /// minimizing the localized objective is returned: c_i^2 for dofs not
    /// near an EV, (c_i - mean)^2 per EV for the template dofs of that EV
    /// (see gsFrogBasis::evDofRanges); the fitted function is the same either way.
    /// (Defined in gsFrogBasis.hpp.)
    FitResult addFitDimension(const gsFunction<T> & func,
                              const gsFrogBasis<T> & basis,
                              index_t quPerDir);

    /// L2-project the geometry dimensions [firstDim, firstDim+numDims) of
    /// this mesh into the FROG space given by \a basis (isogeometric setup:
    /// the physical domain itself becomes a FROG spline). Quadrature as in
    /// addFitDimension: Gauss-Legendre in parameter space, weights times the
    /// Jacobian determinant of the *current* geometry, i.e. the projection
    /// is taken w.r.t. the current domain. The local Bezier coefficients of
    /// each projected dim are replaced in place by the projected ones (S c).
    /// Returns one FitResult per projected dim (errors at the quadrature
    /// points and the global coefficients). If numDims < 0, all dims from
    /// firstDim on are projected. (Defined in gsFrogBasis.hpp.)
    std::vector<FitResult> projectDimsIntoBasis(const gsFrogBasis<T> & basis,
                                                index_t quPerDir,
                                                index_t firstDim = 0,
                                                index_t numDims = -1);

    // ---- ParaView export ----

    /// Add one timestep of the stored geometry to the ParaView collection
    /// \a pc (time value \a time). Dimension rule: the first min(geoDim,3)
    /// dimensions are written as the geometry (one .vts per patch), every
    /// further dimension d (3 <= d < geoDim) as a scalar point-data field
    /// "dim<d>" on that geometry (ParaView heatmap).
    /// If \a pcNet is non-null, the control nets of the geometry part are
    /// written to that collection: one .vtp per patch, files
    /// <netDir>/<netTag>_cnet<k>.vtp, registered via addPart.
    void addParaviewTimeStep(gsParaviewCollection<T> & pc, T time,
                             gsParaviewCollection<T> * pcNet = nullptr,
                             const std::string & netDir = "",
                             const std::string & netTag = "") const;

    /// Write the stored geometry as a single-timestep ParaView collection
    /// (same dimension rule as addParaviewTimeStep).
    void writeParaview(const std::string & fn) const;

    /// Add one timestep of the stored geometry (first min(geoDim,3) dims)
    /// plus the exact pointwise absolute error |func - s| of the scalar FROG
    /// spline \a s (e.g. the fit from addFitDimension) as a scalar point-data
    /// field \a fieldName to the collection \a pc (time value \a time).
    /// The field is evaluated at the same points as the exported geometry,
    /// so the written values are the true errors at those points.
    /// (Defined in gsFrogMesh.hpp.)
    void addParaviewErrorTimeStep(gsParaviewCollection<T> & pc, T time,
                                  const gsFunction<T> & func,
                                  const gsFrogSpline<T> & s,
                                  const std::string & fieldName = "error") const;

    /// Write the stored geometry (first min(geoDim,3) dims) plus the error
    /// field |func - s| as a single-timestep ParaView collection
    /// (see addParaviewErrorTimeStep). (Defined in gsFrogMesh.hpp.)
    void writeParaviewError(const std::string & fn,
                            const gsFunction<T> & func,
                            const gsFrogSpline<T> & s,
                            const std::string & fieldName = "error") const;

    /// Write a cloud of global-DOF coefficient vectors as a .vtp point cloud
    /// (writes <fn>.vtp). \a dofCoefs has one row per global DOF; the first
    /// min(cols,3) columns become the point coordinates, every further column
    /// d a scalar point-data field "dim<d>" (same dimension rule as
    /// addParaviewTimeStep). (Defined in gsFrogMesh.hpp.)
    static void writeDofCloudParaview(const gsMatrix<T> & dofCoefs,
                                      const std::string & fn);

    /// Single-EV layout of a mesh created by makeSingleEV: valence and rings
    /// (0 if the mesh was not created by makeSingleEV)
    index_t layoutValence() const { return m_layoutValence; }
    index_t layoutRings()   const { return m_layoutRings; }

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
    /// at the origin (the mesh is combinatorial). The degree p can be set
    /// directly here (default 0 = unset).
    static gsFrogMesh makeSingleEV(index_t valence, index_t rings, short_t p = 0);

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

    /// Tensor-product Bezier basis of degree (p,p) on the unit square
    gsTensorBSplineBasis<2,T> bezierBasis() const
    { return gsTensorBSplineBasis<2,T>(bezierKnotVector(m_degree), bezierKnotVector(m_degree)); }

    /// Tensor-product Bezier patch on face \a face with control grid \a coefs
    /// (coefs: (p+1)^2 x dim, G+Smo geometry convention; grid index (i,j)
    /// corresponds to local parameter (i/p, j/p))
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

    /// Multi-patch of the stored geometry (requires geoDim() > 0)
    gsMultiPatch<T> toMultiPatch() const
    {
        GISMO_ASSERT(!m_coefs.empty(), "gsFrogMesh::toMultiPatch: no geometry stored (geoDim=0).");
        return toMultiPatch(m_coefs);
    }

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
            GISMO_ENSURE(n == 4, "gsFrogMesh requires a mesh of quadrangular faces (face "
                           << it->idx() << " has " << n << " edges).");
        }
    }

    Mesh   m_mesh;
    short_t m_degree;
    std::vector<gsMatrix<T> > m_coefs;      // per-face geometry, empty = none
    index_t m_layoutValence = 0;            // single-EV layout (makeSingleEV)
    index_t m_layoutRings   = 0;
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include <gsFrog/gsFrogMesh.hpp>
#endif
