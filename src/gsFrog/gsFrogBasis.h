/** @file gsFrogBasis.h

    @brief A basis of FROG splines on a quad mesh (coupling map over per-face
    Bezier patches).

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <gsFrog/gsFrogSpline.h>
#include <gsFrog/gsFrogLoader.h>
#include <gsMSplines/gsMappedBasis.h>

namespace gismo
{

/**
    @brief Basis of FROG splines on a gsFrogMesh.

    A FROG basis on a quad mesh with degree p is a sparse coupling map
    (local-to-global, G+Smo gsWeightMapper convention)

        S : R^{ nFaces * (p+1)^2 }  x  R^{ nDofs }  ->  R,

    i.e. S(i_local, j_global) is the weight of per-face Bezier coefficient
    i_local in global basis function j_global.
    Smoothness across edges is encoded entirely in S: the identity map gives
    the C^-1 space (independent Bezier patch per face); sharing edge/vertex
    control points in S gives C^0, C^1, ... spaces. Mixed C^1/G^1 surfaces are
    obtained by choosing S on the geometry spline and the solution basis
    independently.

    The class wraps gsMappedBasis<2,T> over the per-face Bezier multi-basis
    (with edge interfaces), so the basis drops into the standard G+Smo
    machinery: gsMultiBasis / gsExprAssembler / gsExprEvaluator / gsFitting /
    gsOptProblem.

    The basis is constructed in place from a mesh and a map; loading from file
    (gsFileData XML: gsSurfMesh + degree + sparse map) will be added later.

    \ingroup Frog
*/
template<class T>
class gsFrogBasis
{
public:
    typedef gsFrogMesh<T> FrogMesh;
    typedef typename FrogMesh::ConstPtr MeshConstPtr;

    gsFrogBasis() { }

    /// C^-1 basis on \a mesh: identity coupling map (one dof per local Bezier coefficient)
    explicit gsFrogBasis(MeshConstPtr mesh) { initIdentity(mesh); }

    /// In-place construction from a mesh and a coupling map S
    /// (S.rows() must equal nFaces*(p+1)^2 local dofs; S.cols() = global dofs)
    void init(MeshConstPtr mesh, const gsSparseMatrix<T> & map);

    /// C^-1 basis: S = identity
    void initIdentity(MeshConstPtr mesh);

    /// Load a FROG basis from a template directory (e.g. "frog/systems/lagrange"):
    /// mesh degree must already be set to p (mesh->setDegree(p)); builds the
    /// coupling map with EV neighborhoods from full-v<valence>p<p>.xml and the
    /// regular C1 stencil elsewhere, then init(mesh, S). See gsFrogBuildCouplingMap.
    void loadFromTemplate(MeshConstPtr mesh, const std::string & templateDir, short_t p);

    /// Build the basis from an already-loaded template (no file I/O); every EV
    /// of the mesh must have valence == tmpl.valence(). Same coupling map as the
    /// directory-based overload, then init(mesh, S).
    void loadFromTemplate(MeshConstPtr mesh, const gsFrogTemplate<T> & tmpl, short_t p);

    /// Build the basis from already-loaded templates, one per EV valence.
    void loadFromTemplate(MeshConstPtr mesh,
                          const std::map<index_t, gsFrogTemplate<T> > & templates, short_t p);

    /// Number of leading basis functions that come from the template files
    /// (the generating-system functions, in file order per EV); valid after
    /// loadFromTemplate. Use makeSpline(e_f) with f < numTemplateFunctions()
    /// to get the f-th generating-system function as a gsFrogSpline.
    index_t numTemplateFunctions() const { return m_numTemplate; }

    MeshConstPtr mesh() const { return m_mesh; }

    /// Number of global dofs (basis functions)
    index_t size() const { return m_mbasis.size(); }

    /// Number of local (per-face Bezier) coefficients, i.e. map().rows()
    index_t numLocal() const { return m_map.rows(); }

    /// The coupling map S (global dofs -> per-face Bezier coefficients)
    const gsSparseMatrix<T> & map() const { return m_map; }

    /// The underlying evaluable mapped basis (gsMSplines)
    const gsMappedBasis<2,T> & mappedBasis() const { return m_mbasis; }

    /// Per-face bases (gsMappedSingleBasis) inside a gsMultiBasis with the mesh
    /// topology (edge interfaces included). Note: for assembling with
    /// gsExprAssembler, create the trial/test space from mappedBasis()
    /// (A.getSpace(basis.mappedBasis()); u.setup();) so that the global dof
    /// count is used; use a plain per-face Bezier gsMultiBasis (e.g. from
    /// mesh->toMultiPatch(...)) for setIntegrationElements. This accessor is
    /// meant for topology/interface queries.
    gsMultiBasis<T> getMultiBasis() const;

    /// Global dof vector -> scalar FROG spline (S applied, split per face)
    gsFrogSpline<T> makeSpline(const gsVector<T> & globalCoefs) const;

    /// Whole-mesh degree elevation p -> p+k: the Bezier multi-basis is
    /// elevated and S is composed with the block-diagonal per-face elevation
    /// operators (basis functions are unchanged as functions).
    gsFrogBasis degreeElevate(short_t k = 1) const;

    /// Compute the EV subdivision matrix for a single-EV coarse mesh (R =
    /// layoutRings, e.g. from makeSingleEV) and its combinatorial subdivision
    /// \a fineMesh (face map \a map), using the fine basis \a fineBasis
    /// (loadFromTemplate on \a fineMesh). Returns the highly rectangular
    /// local-to-local matrix with
    ///   rows = fine local Bezier coefs of the faces within 2R rings of the EV,
    ///   cols = coarse local Bezier coefs of the faces within the inner R rings,
    /// both in the EV-map patch ordering (s,a,b) (lexicographic) and patch
    /// frame (cp (0,0) toward the EV), cp index i + (p+1)*j.
    /// Each column is computed by sampling the corresponding coarse local
    /// Bezier basis function at (\a quPerDir)^2 Gauss-Legendre points per fine
    /// patch of the 2R-ring neighborhood (coarse parameter point via the
    /// combinatorial fine->coarse map) and least-squares fitting it in the
    /// fine basis restricted to dofs with support in that neighborhood; the
    /// fitted fine global coefs are then mapped to fine local coefs via the
    /// fine coupling map. Entries with |val| <= \a dropTol * max|entry| are
    /// dropped (solver noise). (Defined in gsFrogBasis.hpp.)
    static gsSparseMatrix<T> computeSubdivisionMatrix(
        const FrogMesh & coarseMesh, const FrogMesh & fineMesh,
        const typename FrogMesh::SubdivisionMap & map,
        const gsFrogBasis & fineBasis, index_t quPerDir,
        T dropTol = 1e-9);

private:
    MeshConstPtr        m_mesh;
    gsSparseMatrix<T>   m_map;      // coupling map S
    gsMappedBasis<2,T>  m_mbasis;   // evaluable basis over the Bezier multi-basis
    index_t             m_numTemplate = 0; // leading dofs from the template files
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include <gsFrog/gsFrogBasis.hpp>
#endif
