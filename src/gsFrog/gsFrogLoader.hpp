/** @file gsFrogLoader.hpp

    @brief Implementation of the FROG coupling-map builder.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <map>
#include <set>
#include <queue>
#include <cmath>
#include <array>
#include <vector>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <gsIO/gsFileManager.h>
#include <gsIO/gsFileData.h>
#include <gsFrog/gsFrogSpline.h>

namespace gismo
{

namespace internal
{

/// corner k of face f (k=0..3, ccw) as a vertex
template<class T>
typename gsFrogMesh<T>::Vertex frogCorner(const gsFrogMesh<T> & mesh,
                                          typename gsFrogMesh<T>::Face f, short_t k)
{
    typedef typename gsFrogMesh<T>::Halfedge Halfedge;
    const Halfedge h = mesh.halfedgeOfSide(f, k);
    return mesh.mesh().to_vertex(mesh.mesh().opposite_halfedge(h)); // from_vertex(h)
}

/// neighbor face across local side k of f (invalid Face if boundary)
template<class T>
typename gsFrogMesh<T>::Face frogNeighbor(const gsFrogMesh<T> & mesh,
                                          typename gsFrogMesh<T>::Face f, short_t k)
{
    typedef typename gsFrogMesh<T>::Halfedge Halfedge;
    const Halfedge h = mesh.halfedgeOfSide(f, k);
    return mesh.mesh().face(mesh.mesh().opposite_halfedge(h));
}

/**
    @brief EV neighborhood: patch coordinate map and per-face alignment.

    For an extraordinary vertex e with sectors (ccw faces around e):
    patch (s,a,b) = face reached from sector face s by crossing a times the
    aligned "(x,0)" side (local side 0 after alignment) and b times the
    aligned "(0,x)" side (local side 3 after alignment). Alignment rotates
    each face so that its corner nearest to e becomes local corner 0
    (cp (0,0) toward the EV).
*/
template<class T>
struct gsFrogEVMap
{
    typedef gsFrogMesh<T> FrogMesh;
    typedef typename FrogMesh::Face Face;

    index_t valence, rings;
    std::vector<Face> sectorFaces;                    // s -> face (s,0,0)
    std::map<index_t, index_t> faceRot;               // face idx -> alignment rotation r
    std::map<std::array<index_t,3>, index_t> patchFace; // (s,a,b) -> face idx
    std::set<index_t> coveredFaces;                   // all faces within the neighborhood (R rings)
    std::set<index_t> coreFaces;                      // inner R-1 rings only: faces that get NO regular dofs
                                                      // (template functions cover all functions with support
                                                      //  there, incl. ones leading in the outermost ring)

    void build(const FrogMesh & mesh, typename FrogMesh::Vertex ev, index_t R)
    {
        rings = R;
        valence = mesh.valence(ev);
        sectorFaces = mesh.facesAround(ev);
        GISMO_ASSERT(index_t(sectorFaces.size()) == valence, "gsFrogEVMap: bad sector count");

        // BFS vertex distances from ev (edge graph)
        std::map<index_t, index_t> vdist;
        std::queue<typename FrogMesh::Vertex> q;
        vdist[ev.idx()] = 0; q.push(ev);
        while (!q.empty())
        {
            const typename FrogMesh::Vertex v = q.front(); q.pop();
            typename FrogMesh::Halfedge h = mesh.mesh().halfedge(v);
            if (!h.is_valid()) continue;
            const typename FrogMesh::Halfedge start = h;
            do
            {
                const typename FrogMesh::Vertex w = mesh.mesh().to_vertex(h);
                if (vdist.find(w.idx()) == vdist.end()) { vdist[w.idx()] = vdist[v.idx()] + 1; q.push(w); }
                h = mesh.mesh().cw_rotated_halfedge(h);
            } while (h.is_valid() && h != start);
        }

        // alignment per covered face: corner nearest to ev becomes local corner 0
        auto alignOf = [&](Face f) -> index_t
        {
            index_t best = 0, bestd = vdist[frogCorner(mesh, f, 0).idx()];
            for (short_t k = 1; k < 4; ++k)
            {
                const index_t d = vdist[frogCorner(mesh, f, k).idx()];
                if (d < bestd) { bestd = d; best = k; }
            }
            return best;
        };

        // BFS over patch coordinates per sector: (s,a,b) reached from sector face s
        // by crossing a times the aligned "(x,0)" side and b times the aligned
        // "(0,x)" side; aligned side 0 = mesh side r, aligned side 3 = mesh side (r+3)%4
        patchFace.clear(); coveredFaces.clear(); faceRot.clear();
        for (index_t s = 0; s < valence; ++s)
        {
            std::queue<std::pair<index_t, std::array<index_t,3> > > todo; // (faceIdx, coord)
            std::set<std::array<index_t,3> > seen;
            todo.push(std::make_pair(sectorFaces[s].idx(), std::array<index_t,3>{s, 0, 0}));
            seen.insert(std::array<index_t,3>{s, 0, 0});
            while (!todo.empty())
            {
                auto cur = todo.front(); todo.pop();
                const index_t fIdx = cur.first;
                const std::array<index_t,3> coord = cur.second;
                const index_t ss = coord[0], a = coord[1], b = coord[2];
                patchFace[coord] = fIdx;
                coveredFaces.insert(fIdx);
                if (a + 1 < R && b + 1 < R)   // inner R-1 rings: max(a,b) <= R-2
                    coreFaces.insert(fIdx);
                if (faceRot.find(fIdx) == faceRot.end())
                    faceRot[fIdx] = alignOf(Face(fIdx));
                const Face f(fIdx);
                const index_t r = faceRot[fIdx];
                if (a + 1 < R)
                {
                    const Face g = frogNeighbor(mesh, f, short_t((r + 1) % 4));
                    if (g.is_valid())
                    {
                        const std::array<index_t,3> c2 = std::array<index_t,3>{ss, a + 1, b};
                        if (seen.insert(c2).second) todo.push(std::make_pair(g.idx(), c2));
                    }
                }
                if (b + 1 < R)
                {
                    const Face g = frogNeighbor(mesh, f, short_t((r + 2) % 4));
                    if (g.is_valid())
                    {
                        const std::array<index_t,3> c2 = std::array<index_t,3>{ss, a, b + 1};
                        if (seen.insert(c2).second) todo.push(std::make_pair(g.idx(), c2));
                    }
                }
            }
        }
    }
};

/// Control point (i,j) on local side k of a face at edge parameter t (0..p,
/// measured along the side-k halfedge, i.e. from corner k to corner k+1)
inline void frogEdgeCp(short_t side, index_t t, short_t p, index_t & i, index_t & j)
{
    switch (side)
    {
        case 0:  i = t;     j = 0; break;  // south: v0->v1
        case 1:  i = p;     j = t; break;  // east:  v1->v2
        case 2:  i = p - t; j = p; break;  // north: v2->v3
        default: i = 0;     j = p - t; break; // west: v3->v0
    }
}

/// Control point at corner k of a face
inline void frogCornerCp(short_t k, short_t p, index_t & i, index_t & j)
{ frogEdgeCp(k, 0, p, i, j); }

/// Standard C1 stencil of the basis function attached to inner control point
/// (i,j) of face F: 1 central, 1/2 along an edge, 1/4 near a vertex, as a tensor
/// product over the two grid directions, written on the neighboring patches too.
/// Appends (faceIdx*per + localCp, value) to entries.
///
/// Crossings use the mesh halfedges directly: the cp at edge parameter t on side
/// k of F (halfedge h) is at parameter p-t on the opposite halfedge, hence at
/// edgeCp(sideOfHalfedge(nf, oh), p-t) on the neighbor nf.
template<class T>
void frogRegularStencil(const gsFrogMesh<T> & mesh, index_t F, index_t i, index_t j,
                        short_t p, index_t per,
                        std::map<index_t, T> & entries)
{
    typedef typename gsFrogMesh<T>::Face Face;
    typedef typename gsFrogMesh<T>::Halfedge Halfedge;
    typedef typename gsFrogMesh<T>::Vertex Vertex;
    Face f(F);

    // crossing helper: from face g across side k at edge parameter t.
    // Returns false if boundary. Writes the cp on the neighbor into (ci,cj).
    auto cross = [&](Face g, short_t k, index_t t, index_t & ci, index_t & cj) -> Face
    {
        const Halfedge h  = mesh.halfedgeOfSide(g, k);
        const Halfedge oh = mesh.mesh().opposite_halfedge(h);
        const Face nf = mesh.mesh().face(oh);
        if (!nf.is_valid()) return Face();
        const short_t k2 = mesh.sideOfHalfedge(nf, oh);
        frogEdgeCp(k2, p - t, p, ci, cj);
        return nf;
    };
    auto add = [&](Face g, index_t ci, index_t cj, T w)
    {
        if (!g.is_valid()) return;
        entries[g.idx() * per + frogTensorIndex(ci, cj, p)] += w;
    };

    // central
    add(f, i, j, T(1));

    // u-direction edge (i adjacent to west side 3 if i==1, east side 1 if i==p-1)
    const bool uLo = (i == 1), uHi = (i == p - 1);
    short_t ku = 0; index_t tu = 0;
    if (uLo)      { ku = 3; tu = p - j; }   // cp (0,j) = edgeCp(3, p-j)
    else if (uHi) { ku = 1; tu = j; }       // cp (p,j) = edgeCp(1, j)
    if (uLo || uHi)
    {
        index_t ei, ej; frogEdgeCp(ku, tu, p, ei, ej);
        index_t ci, cj; Face nf = cross(f, ku, tu, ci, cj);
        // boundary edge cps are their own dofs (weight 1, added by the caller):
        // inner stencils do not write into them
        if (nf.is_valid()) { add(f, ei, ej, T(0.5)); add(nf, ci, cj, T(0.5)); }
    }

    // v-direction edge (j adjacent to south side 0 if j==1, north side 2 if j==p-1)
    const bool vLo = (j == 1), vHi = (j == p - 1);
    short_t kv = 0; index_t tv = 0;
    if (vLo)      { kv = 0; tv = i; }       // cp (i,0) = edgeCp(0, i)
    else if (vHi) { kv = 2; tv = p - i; }   // cp (i,p) = edgeCp(2, p-i)
    if (vLo || vHi)
    {
        index_t ei, ej; frogEdgeCp(kv, tv, p, ei, ej);
        index_t ci, cj; Face nf = cross(f, kv, tv, ci, cj);
        // boundary edge cps are their own dofs (weight 1, added by the caller):
        // inner stencils do not write into them
        if (nf.is_valid()) { add(f, ei, ej, T(0.5)); add(nf, ci, cj, T(0.5)); }
    }

    // corner (both directions adjacent to an edge): distribute weight 1/m over
    // the m faces around the corner vertex. Boundary vertices are their own
    // dofs (added by the caller), so their corner cps are skipped here.
    if ((uLo || uHi) && (vLo || vHi))
    {
        // corner k of a face: 0:(0,0) 1:(p,0) 2:(p,p) 3:(0,p)
        const short_t kc = uHi ? (vHi ? 2 : 1) : (vHi ? 3 : 0);
        const Vertex v = frogCorner(mesh, f, kc);
        if (mesh.isBoundaryVertex(v)) return;   // boundary vertex dof handles it
        const std::vector<Face> around = mesh.facesAround(v);
        GISMO_ASSERT(!around.empty(), "frogRegularStencil: no faces around corner vertex");
        const T wc = T(1) / T(around.size());
        for (size_t d = 0; d < around.size(); ++d)
        {
            const Face df = around[d];
            for (short_t k2 = 0; k2 < 4; ++k2)
                if (frogCorner(mesh, df, k2).idx() == v.idx())
                {
                    index_t ci, cj; frogCornerCp(k2, p, ci, cj);
                    add(df, ci, cj, wc);
                    break;
                }
        }
    }
}

} // namespace internal

namespace internal
{

// Core builder: templates are given per EV valence (already loaded, no file I/O).
template<class T>
gsSparseMatrix<T> gsFrogBuildCouplingMapCore(const gsFrogMesh<T> & mesh,
                                             const std::map<index_t, gsFrogTemplate<T> > & templates,
                                             short_t p,
                                             index_t * numTemplateDofs)
{
    typedef gsFrogMesh<T> FrogMesh;
    const index_t nF = mesh.nFaces();
    const index_t per = (p + 1) * (p + 1);
    const index_t nLocal = nF * per;

    // EVs must be at least 4 edges apart. (The template functions that differ
    // from the regular C1 stencil all have their support in the inner R-1
    // rings around the EV, so with separation >= 4 the EV cores stay
    // face-disjoint; this is asserted explicitly below.)
    mesh.checkEVSeparation(4);

    typedef std::vector<std::pair<index_t, T> > Sig;
    std::vector<std::map<index_t, T> > columns;          // per dof: local -> val
    std::map<Sig, index_t> templateSig2dof;              // template columns (within their EV neighborhood)

    std::set<index_t> evFaces;      // core faces (inner R-1 rings): no regular dofs
    std::set<index_t> evNbrFaces;   // all faces in any EV neighborhood (R rings)
    std::vector<std::set<index_t> > evNbrs;               // per-EV neighborhood face sets (for overlapping nbrs)
    std::vector<std::map<Sig, index_t> > evTemplateSigs; // per-EV template column signatures

    // (1) EV neighborhoods
    const std::vector<typename FrogMesh::Vertex> evs = mesh.extraordinaryVertices();
    for (size_t e = 0; e < evs.size(); ++e)
    {
        const index_t v = mesh.valence(evs[e]);
        GISMO_ASSERT(templates.find(v) != templates.end(),
                     "gsFrogBuildCouplingMap: no template given for EV valence " << v);
        const gsFrogTemplate<T> & tmpl = templates.at(v);
        const index_t R = tmpl.rings();

        internal::gsFrogEVMap<T> evmap;
        evmap.build(mesh, evs[e], R);
        for (std::set<index_t>::iterator it = evmap.coreFaces.begin();
             it != evmap.coreFaces.end(); ++it)
        {
            GISMO_ASSERT(evFaces.count(*it) == 0,
                "gsFrogBuildCouplingMap: face " << *it << " lies in the EV core (inner "
                << R-1 << " rings) of two extraordinary vertices; EVs too close.");
            evFaces.insert(*it);
        }
        for (std::set<index_t>::iterator it = evmap.coveredFaces.begin();
             it != evmap.coveredFaces.end(); ++it)
            evNbrFaces.insert(*it);
        evNbrs.push_back(evmap.coveredFaces);
        evTemplateSigs.push_back(std::map<Sig, index_t>());

        for (index_t f = 0; f < tmpl.numFunctions(); ++f)
        {
            std::map<index_t, T> col;
            for (index_t s = 0; s < v; ++s)
                for (index_t a = 0; a < R; ++a)
                    for (index_t b = 0; b < R; ++b)
                    {
                        const std::array<index_t,3> key = std::array<index_t,3>{s, a, b};
                        auto pf = evmap.patchFace.find(key);
                        GISMO_ASSERT(pf != evmap.patchFace.end(),
                                     "gsFrogBuildCouplingMap: patch (s,a,b) not mapped (mesh too small around EV?).");
                        const index_t face = pf->second;
                        const index_t r = evmap.faceRot[face];
                        for (index_t i = 0; i <= p; ++i)
                            for (index_t j = 0; j <= p; ++j)
                            {
                                index_t i2, j2;
                                frogTemplateToLocal(i, j, r, p, i2, j2);
                                const index_t local = face * per + frogTensorIndex(i2, j2, p);
                                const T val = tmpl.coef(f, s, a, b, i, j);
                                if (val != T(0))
                                    col[local] = val;   // collision => wrap overlap; values must agree
                            }
                    }
            // Load ALL functions of the generating system, in file order,
            // even if some are linearly dependent (for some valences the
            // files are overcomplete): the symmetries of the generating
            // system are to be retained. Note this makes the coupling map
            // rank-deficient by design (see gsFrogLoader.h).
            const index_t dof = index_t(columns.size());
            columns.push_back(col);
            Sig sig(col.begin(), col.end());
            templateSig2dof[sig] = dof;
            evTemplateSigs.back()[sig] = dof;
        }
    }
    if (numTemplateDofs)
        *numTemplateDofs = static_cast<index_t>(columns.size()); // template dofs come first

    // (2) regular region: all faces outside the EV cores get (p-1)^2 inner dofs
    //     with the C1 stencil. A stencil whose restriction to an EV neighborhood
    //     coincides with a template function is the transition function: it reuses
    //     that template dof, and only its entries outside the neighborhood are
    //     merged into the template column.
    for (index_t F = 0; F < nF; ++F)
    {
        if (evFaces.count(F)) continue;
        for (index_t i = 1; i < p; ++i)
            for (index_t j = 1; j < p; ++j)
            {
                std::map<index_t, T> col;
                internal::frogRegularStencil(mesh, F, i, j, p, per, col);
                std::map<index_t, T> colIn, colOut;
                for (typename std::map<index_t, T>::iterator it = col.begin();
                     it != col.end(); ++it)
                {
                    if (evNbrFaces.count(it->first / per)) colIn[it->first] = it->second;
                    else colOut[it->first] = it->second;
                }
                if (!colIn.empty())
                {
                    Sig sig(colIn.begin(), colIn.end());
                    typename std::map<Sig, index_t>::iterator
                        it = templateSig2dof.find(sig);
                    index_t matchedDof = (it != templateSig2dof.end()) ? it->second : -1;
                    if (matchedDof < 0)
                    {
                        // overlapping EV neighborhoods: try each EV's neighborhood
                        // separately (a transition function of EV e has no support
                        // outside e's neighborhood)
                        for (size_t ei = 0; ei < evNbrs.size() && matchedDof < 0; ++ei)
                        {
                            std::map<index_t, T> colInEi;
                            for (typename std::map<index_t, T>::iterator c = col.begin();
                                 c != col.end(); ++c)
                                if (evNbrs[ei].count(c->first / per))
                                    colInEi[c->first] = c->second;
                            if (colInEi.empty()) continue;
                            Sig sigEi(colInEi.begin(), colInEi.end());
                            typename std::map<Sig, index_t>::iterator itEi =
                                evTemplateSigs[ei].find(sigEi);
                            if (itEi != evTemplateSigs[ei].end())
                                matchedDof = itEi->second;
                        }
                    }
                    if (matchedDof >= 0)
                    {
                        // transition function: identical to a template function on
                        // the EV neighborhood; merge the outside part into it
                        std::map<index_t, T> & tcol = columns[matchedDof];
                        for (typename std::map<index_t, T>::iterator o = colOut.begin();
                             o != colOut.end(); ++o)
                        {
                            typename std::map<index_t, T>::iterator ex = tcol.find(o->first);
                            if (ex != tcol.end())
                                GISMO_ASSERT(ex->second == o->second,
                                    "gsFrogBuildCouplingMap: conflicting values merging stencil into template dof.");
                            else
                                tcol[o->first] = o->second;
                        }
                        continue;
                    }
                    // no template match: pure regular dof (may still sit on a
                    // ring-(R-1) face of an EV neighborhood)
                }
                columns.push_back(col);
            }
    }

    // (2b) boundary dofs: the inner control points of boundary edges and the
    //      corner cps at boundary vertices are their own dofs (weight 1 on each
    //      incident face's cp), so the basis is a partition of unity also on
    //      the boundary. Inner stencils do not write into these cps.
    {
        typedef typename FrogMesh::Halfedge Halfedge;
        typedef typename FrogMesh::Face Face;
        for (index_t F = 0; F < nF; ++F)
        {
            const Face f(F);
            for (short_t k = 0; k < 4; ++k)
            {
                const Halfedge h = mesh.halfedgeOfSide(f, k);
                if (mesh.mesh().face(mesh.mesh().opposite_halfedge(h)).is_valid())
                    continue;   // interior side
                for (index_t t = 1; t < p; ++t)
                {
                    index_t ci, cj;
                    frogEdgeCp(k, t, p, ci, cj);
                    std::map<index_t, T> col;
                    col[F * per + frogTensorIndex(ci, cj, p)] = T(1);
                    columns.push_back(col);
                }
            }
        }
        // boundary vertex corner cps: one dof per boundary vertex, weight 1 on
        // the corner cp of every incident face
        for (typename FrogMesh::Mesh::Vertex_iterator vit = mesh.mesh().vertices_begin();
             vit != mesh.mesh().vertices_end(); ++vit)
        {
            if (!mesh.isBoundaryVertex(*vit)) continue;
            std::map<index_t, T> col;
            const std::vector<Face> around = mesh.facesAround(*vit);
            for (size_t d = 0; d < around.size(); ++d)
            {
                const Face df = around[d];
                for (short_t k2 = 0; k2 < 4; ++k2)
                    if (frogCorner(mesh, df, k2).idx() == vit->idx())
                    {
                        index_t ci, cj;
                        frogCornerCp(k2, p, ci, cj);
                        col[df.idx() * per + frogTensorIndex(ci, cj, p)] = T(1);
                        break;
                    }
            }
            GISMO_ASSERT(!col.empty(), "gsFrogBuildCouplingMap: empty boundary vertex dof");
            columns.push_back(col);
        }
    }

    // (3) assemble sparse map (rows = local, cols = dofs)
    gsSparseEntries<T> trips;
    for (size_t d = 0; d < columns.size(); ++d)
        for (typename std::map<index_t, T>::iterator it = columns[d].begin();
             it != columns[d].end(); ++it)
            trips.add(it->first, index_t(d), it->second);
    gsSparseMatrix<T> S(nLocal, index_t(columns.size()));
    S.setFromTriplets(trips.begin(), trips.end());
    return S;
}

} // namespace internal

/// Build the coupling map from a single already-loaded template; every EV of
/// the mesh must have valence == tmpl.valence().
template<class T>
gsSparseMatrix<T> gsFrogBuildCouplingMap(const gsFrogMesh<T> & mesh,
                                         const gsFrogTemplate<T> & tmpl,
                                         short_t p,
                                         index_t * numTemplateDofs)
{
    std::map<index_t, gsFrogTemplate<T> > templates;
    templates[tmpl.valence()] = tmpl;
    return internal::gsFrogBuildCouplingMapCore(mesh, templates, p, numTemplateDofs);
}

/// Build the coupling map from already-loaded templates, one per EV valence.
template<class T>
gsSparseMatrix<T> gsFrogBuildCouplingMap(const gsFrogMesh<T> & mesh,
                                         const std::map<index_t, gsFrogTemplate<T> > & templates,
                                         short_t p,
                                         index_t * numTemplateDofs)
{
    return internal::gsFrogBuildCouplingMapCore(mesh, templates, p, numTemplateDofs);
}

/// Build the coupling map from a template directory: loads
/// full-v<valence>p<p>.xml per EV valence (once each), then builds.
template<class T>
gsSparseMatrix<T> gsFrogBuildCouplingMap(const gsFrogMesh<T> & mesh,
                                         const std::string & templateDir,
                                         short_t p,
                                         index_t * numTemplateDofs)
{
    std::map<index_t, gsFrogTemplate<T> > templates;
    const std::vector<typename gsFrogMesh<T>::Vertex> evs = mesh.extraordinaryVertices();
    for (size_t e = 0; e < evs.size(); ++e)
    {
        const index_t v = mesh.valence(evs[e]);
        if (templates.find(v) == templates.end())
            templates[v].load(templateDir, v, p);
    }
    return internal::gsFrogBuildCouplingMapCore(mesh, templates, p, numTemplateDofs);
}

// Defined here (not in gsFrogMesh.hpp) because it needs internal::gsFrogEVMap
// to map file patches onto mesh faces with the same alignment rotation that
// the coupling-map loader uses, so that file geometry and basis functions live
// in the same mesh-local frame.
template<class T>
index_t gsFrogMesh<T>::addDimsFromFile(const std::string & fn)
{
    GISMO_ASSERT(m_layoutValence > 0 && m_layoutRings > 0,
                 "gsFrogMesh::addDimsFromFile: mesh has no single-EV layout (use makeSingleEV); "
                 "for other meshes use setCoefs/addDims with per-face blocks.");
    const std::vector<Vertex> evs = extraordinaryVertices();
    GISMO_ASSERT(evs.size() == 1 && valence(evs[0]) == m_layoutValence,
                 "gsFrogMesh::addDimsFromFile: mesh is not a single-EV mesh of the layout valence.");

    std::string path = gsFileManager::findInDataDir(fn);
    if (path.empty()) path = gsFileManager::find(fn);
    if (path.empty() && gsFileManager::fileExists(fn)) path = fn;
    GISMO_ASSERT(!path.empty(), "gsFrogMesh::addDimsFromFile: cannot find " << fn);

    // parse with gismo's bundled rapidxml (same as gsFileData::readGismoXmlStream)
    std::ifstream file(path.c_str(), std::ios::in);
    GISMO_ASSERT(!file.fail(), "gsFrogMesh::addDimsFromFile: cannot open " << path);
    std::vector<char> buffer((std::istreambuf_iterator<char>(file)),
                              std::istreambuf_iterator<char>());
    buffer.push_back('\0');
    internal::gsXmlTree doc;
    doc.parse<0>(&buffer[0]);
    internal::gsXmlNode * root = doc.last_node("xml");
    GISMO_ASSERT(root, "gsFrogMesh::addDimsFromFile: no <xml> root in " << path);

    // patch (s,a,b) -> mesh face, with the same alignment rotation as the loader
    internal::gsFrogEVMap<T> evmap;
    evmap.build(*this, evs[0], m_layoutRings);

    const index_t per = (m_degree + 1) * (m_degree + 1);
    std::map<std::array<index_t,3>, gsMatrix<T> > patches;   // template-frame coefs
    index_t geoDim = -1;
    for (internal::gsXmlNode * node = root->first_node("Geometry");
         node; node = node->next_sibling("Geometry"))
    {
        const internal::gsXmlAttribute * aType = node->first_attribute("type");
        if (!aType || std::string(aType->value()) != "TensorBSpline2") continue;
        const internal::gsXmlAttribute * aLabel = node->first_attribute("label");
        GISMO_ASSERT(aLabel, "gsFrogMesh::addDimsFromFile: Geometry without label in " << path);
        int si = -1, ai = -1, bi = -1;
        // NB: sscanf must not sit inside GISMO_ASSERT (compiled out under NDEBUG)
        int nParsed = std::sscanf(aLabel->value(), "patch_%d_%d_%d", &si, &ai, &bi);
        if (nParsed != 3)
            nParsed = std::sscanf(aLabel->value(), "surface_%d_%d_%d", &si, &ai, &bi);
        GISMO_ASSERT(nParsed == 3, "gsFrogMesh::addDimsFromFile: unexpected label '"
                     << aLabel->value() << "' in " << path << " (need patch_s_a_b or surface_s_a_b).");
        const std::array<index_t,3> key = std::array<index_t,3>{index_t(si), index_t(ai), index_t(bi)};
        GISMO_ASSERT(evmap.patchFace.find(key) != evmap.patchFace.end(),
                     "gsFrogMesh::addDimsFromFile: patch " << aLabel->value()
                     << " not in the single-EV neighborhood of " << path);

        memory::unique_ptr<gsGeometry<T> > geo( internal::gsXml<gsGeometry<T> >::get(node) );
        GISMO_ASSERT(geo, "gsFrogMesh::addDimsFromFile: failed to decode geometry in " << path);
        GISMO_ASSERT(geo->coefs().rows() == per,
                     "gsFrogMesh::addDimsFromFile: patch " << aLabel->value()
                     << " must have (p+1)^2 coefficient rows.");
        if (geoDim < 0) geoDim = geo->coefs().cols();
        GISMO_ASSERT(geo->coefs().cols() == geoDim,
                     "gsFrogMesh::addDimsFromFile: inconsistent geoDim in " << path);
        patches[key] = geo->coefs();
    }
    GISMO_ASSERT(!patches.empty(), "gsFrogMesh::addDimsFromFile: no patches found in " << path);
    GISMO_ASSERT(static_cast<index_t>(patches.size()) == nFaces(),
                 "gsFrogMesh::addDimsFromFile: file has " << patches.size()
                 << " patches but the mesh has " << nFaces() << " faces.");

    // template frame -> mesh-local frame (same mapping as gsFrogBuildCouplingMap)
    std::vector<gsMatrix<T> > extra(nFaces(), gsMatrix<T>::Zero(per, geoDim));
    for (auto & kv : patches)
    {
        const index_t face = evmap.patchFace[kv.first];
        const index_t r = evmap.faceRot[face];
        for (index_t i = 0; i <= m_degree; ++i)
            for (index_t j = 0; j <= m_degree; ++j)
            {
                index_t i2, j2;
                frogTemplateToLocal(i, j, r, m_degree, i2, j2);
                extra[face].row(frogTensorIndex(i2, j2, m_degree)) = kv.second.row(frogTensorIndex(i, j, m_degree));
            }
    }
    addDims(extra);
    return geoDim;
}

template<class T>
gsFrogMesh<T> gsFrogMesh<T>::makeSyntheticEV(index_t valence, short_t p,
                                             const std::string & frogDir,
                                             const std::string & refDir)
{
    gsFrogTemplate<T> tmpl;
    tmpl.load(frogDir, valence, p);
    gsFrogMesh res = makeSingleEV(tmpl.valence(), tmpl.rings(), p);
    const std::string refFn = refDir + "/refconfig-v" + std::to_string(tmpl.valence())
                            + "p" + std::to_string(p) + ".xml";
    std::string refPath = gsFileManager::findInDataDir(refFn);
    if (refPath.empty()) refPath = gsFileManager::find(refFn);
    if (refPath.empty() && gsFileManager::fileExists(refFn)) refPath = refFn;
    GISMO_ASSERT(!refPath.empty(), "gsFrogMesh::makeSyntheticEV: cannot find " << refFn);
    res.addDimsFromFile(refPath);
    return res;
}

// ---------------------------------------------------------------------
// Uniform subdivision
// ---------------------------------------------------------------------

namespace internal
{

/// deCasteljau split of one degree-p tensor Bezier grid at the mid in both
/// directions. nets[k] (k=0..3) = subpatch at old corner k, in the OLD face's
/// local frame: subpatch at corner k covers the old parameter square
/// [alpha/2,(alpha+1)/2] x [beta/2,(beta+1)/2] with alpha = (k==1||k==2),
/// beta = (k>=2); its local cp (a,b) sits at old parameter
/// ((alpha + a/p)/2, (beta + b/p)/2).
template<class T>
void frogBezierSplit(const gsMatrix<T> & coefs, short_t p, gsMatrix<T> nets[4])
{
    const index_t dim = coefs.cols();
    const index_t per = (p + 1) * (p + 1);
    // split along direction 0 (index i) for each j -> half[h], h = u-half
    gsMatrix<T> half[2];
    for (int h = 0; h < 2; ++h)
    {
        half[h].resize(per, dim);
        for (index_t j = 0; j <= p; ++j)
        {
            // deCasteljau triangle of the 1D polygon c[i] = coefs.row(i + (p+1)*j):
            // lvl[k].row(i) = b_i^k; left coefs l_i = b_0^i, right r_i = b_{p-i}^i
            std::vector<gsMatrix<T> > lvl(p + 1, gsMatrix<T>::Zero(p + 1, dim));
            for (index_t i = 0; i <= p; ++i) lvl[0].row(i) = coefs.row(i + (p + 1) * j);
            for (index_t k = 1; k <= p; ++k)
                for (index_t i = 0; i + k <= p; ++i)
                    lvl[k].row(i) = 0.5 * (lvl[k - 1].row(i) + lvl[k - 1].row(i + 1));
            for (index_t i = 0; i <= p; ++i)
                half[h].row(i + (p + 1) * j) = (h == 0 ? lvl[i].row(0) : lvl[p - i].row(i));
        }
    }
    // split each half along direction 1 (index j) for each i
    for (int h = 0; h < 2; ++h)
        for (int h2 = 0; h2 < 2; ++h2)
        {
            const short_t k = short_t(h ? (h2 ? 2 : 1) : (h2 ? 3 : 0)); // corner order
            nets[k].resize(per, dim);
            for (index_t i = 0; i <= p; ++i)
            {
                std::vector<gsMatrix<T> > lvl(p + 1, gsMatrix<T>::Zero(p + 1, dim));
                for (index_t j = 0; j <= p; ++j) lvl[0].row(j) = half[h].row(i + (p + 1) * j);
                for (index_t kk = 1; kk <= p; ++kk)
                    for (index_t j = 0; j + kk <= p; ++j)
                        lvl[kk].row(j) = 0.5 * (lvl[kk - 1].row(j) + lvl[kk - 1].row(j + 1));
                for (index_t j = 0; j <= p; ++j)
                    nets[k].row(i + (p + 1) * j) = (h2 == 0 ? lvl[j].row(0) : lvl[p - j].row(j));
            }
        }
}

/// continuous version of frogRotate (for parameter values a,b in [0,p])
template<class T>
inline void frogRotateReal(T a, T b, index_t r, T p, T & oa, T & ob)
{
    switch (r % 4)
    {
        case 0:  oa = a;     ob = b;     break;
        case 1:  oa = p - b; ob = a;     break;
        case 2:  oa = p - a; ob = p - b; break;
        default: oa = b;     ob = p - a; break;
    }
}

} // namespace internal

template<class T>
typename gsFrogMesh<T>::SubdivisionMap
gsFrogMesh<T>::buildSubdivisionMap(const gsFrogMesh & coarse, const gsFrogMesh & fine)
{
    typedef typename gsFrogMesh<T>::Vertex   Vertex;
    typedef typename gsFrogMesh<T>::Halfedge Halfedge;
    typedef typename gsFrogMesh<T>::Edge     Edge;
    typedef typename gsFrogMesh<T>::Face     Face;

    const index_t nF = coarse.nFaces();
    GISMO_ASSERT(fine.nFaces() == 4 * nF,
                 "gsFrogMesh::buildSubdivisionMap: fine mesh is not a quad_split of the coarse mesh.");

    SubdivisionMap map;
    map.entries.resize(nF);
    map.inv.assign(fine.nFaces(), std::array<index_t,3>{{index_t(-1), index_t(-1), index_t(-1)}});

    // per old face: 4 corners, 4 edge midpoints, 1 face center
    std::vector<std::array<Vertex,4> > crn(nF);
    std::vector<std::array<Vertex,4> > mid(nF);
    std::vector<Vertex>               ctr(nF);
    std::map<index_t, index_t> centerOwner;   // center vertex idx -> old face idx
    for (index_t f = 0; f < nF; ++f)
    {
        const Face F(f);
        for (short_t k = 0; k < 4; ++k)
            crn[f][k] = coarse.mesh().from_vertex(coarse.halfedgeOfSide(F, k));
        for (short_t k = 0; k < 4; ++k)
        {
            const Edge e = coarse.mesh().edge(coarse.halfedgeOfSide(F, k));
            // midpoint of e in the fine mesh: the vertex on e that is not an old corner
            const Halfedge h0 = fine.mesh().halfedge(e, 0);
            const Halfedge h1 = fine.mesh().halfedge(e, 1);
            Vertex cand[4] = { fine.mesh().from_vertex(h0), fine.mesh().to_vertex(h0),
                               fine.mesh().from_vertex(h1), fine.mesh().to_vertex(h1) };
            Vertex m;
            for (int c = 0; c < 4; ++c)
                if (cand[c] != crn[f][k] && cand[c] != crn[f][(k + 1) % 4]) { m = cand[c]; break; }
            GISMO_ASSERT(m.is_valid(), "buildSubdivisionMap: no midpoint found on edge of face " << f);
            mid[f][k] = m;
        }
        // face center: the vertex of fine face f (index kept by quad_split) that is
        // neither a corner nor an edge midpoint of the old face
        std::set<index_t> known;
        for (short_t k = 0; k < 4; ++k) { known.insert(crn[f][k].idx()); known.insert(mid[f][k].idx()); }
        Vertex o;
        for (Vertex vit : fine.mesh().vertices(Face(f)))
            if (known.count(vit.idx()) == 0) { o = vit; break; }
        GISMO_ASSERT(o.is_valid(), "buildSubdivisionMap: no face center found for face " << f);
        ctr[f] = o;
        centerOwner[o.idx()] = f;
    }

    // assign each fine face to its old face via the face-center vertex
    for (index_t g = 0; g < fine.nFaces(); ++g)
    {
        const Face G(g);
        index_t f = -1;
        for (Vertex vit : fine.mesh().vertices(G))
            if (centerOwner.count(vit.idx())) { f = centerOwner[vit.idx()]; break; }
        GISMO_ASSERT(f >= 0, "buildSubdivisionMap: fine face " << g << " has no center vertex.");

        Vertex v[4];
        for (short_t j = 0; j < 4; ++j)
            v[j] = fine.mesh().from_vertex(fine.halfedgeOfSide(G, j));

        // k = old corner contained in this subface
        short_t k = -1;
        for (short_t kk = 0; kk < 4; ++kk)
            for (short_t j = 0; j < 4; ++j)
                if (v[j] == crn[f][kk]) { k = kk; break; }
        GISMO_ASSERT(k >= 0, "buildSubdivisionMap: subface " << g << " contains no old corner.");

        // subpatch corner 0 (old param (alpha/2, beta/2)) vertex:
        // k=0 -> corner 0, k=1 -> mid of side 0, k=2 -> center, k=3 -> mid of side 3
        const Vertex w = (k == 0 ? crn[f][0] : k == 1 ? mid[f][0] : k == 2 ? ctr[f] : mid[f][3]);
        short_t rot = -1;
        for (short_t j = 0; j < 4; ++j)
            if (v[j] == w) { rot = j; break; }
        GISMO_ASSERT(rot >= 0, "buildSubdivisionMap: no rotation found for subface " << g);

        map.entries[f][k].face = g;
        map.entries[f][k].rot  = rot;
        map.inv[g] = std::array<index_t,3>{{f, index_t(k), index_t(rot)}};
    }
    for (index_t f = 0; f < nF; ++f)
        for (short_t k = 0; k < 4; ++k)
            GISMO_ASSERT(map.entries[f][k].face < fine.nFaces(),
                         "buildSubdivisionMap: old face " << f << " misses subface at corner " << k);
    return map;
}

template<class T>
std::vector<gsMatrix<T> > gsFrogMesh<T>::subdivideCoefs(const gsFrogMesh & fineMesh,
    const std::vector<gsMatrix<T> > & coefs, const SubdivisionMap & map,
    const std::map<index_t, gsMatrix<T> > & mats) const
{
    typedef typename gsFrogMesh<T>::Vertex Vertex;
    const short_t p = m_degree;
    const index_t per = (p + 1) * (p + 1);
    const index_t nF  = nFaces();
    GISMO_ASSERT(static_cast<index_t>(coefs.size()) == nF &&
                 static_cast<index_t>(map.entries.size()) == nF &&
                 fineMesh.nFaces() == 4 * nF && fineMesh.degree() == p,
                 "gsFrogMesh::subdivideCoefs: inconsistent mesh/coefs/map.");
    const index_t dim = coefs[0].cols();

    // (1) plain deCasteljau per face, everywhere
    std::vector<gsMatrix<T> > fine(fineMesh.nFaces(), gsMatrix<T>::Zero(per, dim));
    gsMatrix<T> nets[4];
    for (index_t f = 0; f < nF; ++f)
    {
        internal::frogBezierSplit(coefs[f], p, nets);
        for (short_t k = 0; k < 4; ++k)
        {
            const index_t g = map.entries[f][k].face;
            const index_t r = map.entries[f][k].rot;
            for (index_t a = 0; a <= p; ++a)
                for (index_t b = 0; b <= p; ++b)
                {
                    index_t a2, b2;
                    frogRotate(a, b, (4 - r) % 4, p, a2, b2);
                    fine[g].row(frogTensorIndex(a, b, p)) = nets[k].row(frogTensorIndex(a2, b2, p));
                }
        }
    }

    // (2) EV override: inner cR coarse rings -> inner 2*cR fine rings via the
    //     subdivision matrices (rows/cols in EV-map patch frame); the ring
    //     counts are derived from the matrix dimensions
    if (!mats.empty())
    {
        const std::vector<Vertex> evs = extraordinaryVertices();
        for (size_t e = 0; e < evs.size(); ++e)
        {
            const index_t v = valence(evs[e]);
            typename std::map<index_t, gsMatrix<T> >::const_iterator it = mats.find(v);
            GISMO_ASSERT(it != mats.end(),
                         "gsFrogMesh::subdivideCoefs: no subdivision matrix for EV valence " << v);
            const gsMatrix<T> & M = it->second;
            const index_t cR = static_cast<index_t>(std::sqrt(double(M.cols()) / (v * per)) + 0.5);
            const index_t fR = static_cast<index_t>(std::sqrt(double(M.rows()) / (v * per)) + 0.5);
            GISMO_ASSERT(v * cR * cR * per == M.cols() && v * fR * fR * per == M.rows() &&
                         fR == 2 * cR,
                         "gsFrogMesh::subdivideCoefs: subdivision matrix for valence " << v
                         << " has size " << M.rows() << "x" << M.cols()
                         << ", expected (v*(2cR)^2*per) x (v*cR^2*per)");

            internal::gsFrogEVMap<T> evC, evF;
            evC.build(*this, evs[e], cR);
            evF.build(fineMesh, evs[e], fR);
            std::vector<std::array<index_t,3> > cKeys, fKeys;
            for (typename std::map<std::array<index_t,3>, index_t>::iterator kv = evC.patchFace.begin();
                 kv != evC.patchFace.end(); ++kv) cKeys.push_back(kv->first);
            for (typename std::map<std::array<index_t,3>, index_t>::iterator kv = evF.patchFace.begin();
                 kv != evF.patchFace.end(); ++kv) fKeys.push_back(kv->first);
            const index_t nCols = cKeys.size() * per;
            const index_t nRows = fKeys.size() * per;
            GISMO_ASSERT(M.rows() == nRows && M.cols() == nCols,
                         "gsFrogMesh::subdivideCoefs: subdivision matrix for valence " << v
                         << " has size " << M.rows() << "x" << M.cols()
                         << ", expected " << nRows << "x" << nCols);

            // columns: coarse local coefs of the cR-ring nbhd, patch frame
            gsMatrix<T> cvec(nCols, dim);
            for (size_t ci = 0; ci < cKeys.size(); ++ci)
            {
                const index_t face = evC.patchFace[cKeys[ci]];
                const index_t r = evC.faceRot[face];
                for (index_t i = 0; i <= p; ++i)
                    for (index_t j = 0; j <= p; ++j)
                    {
                        index_t i2, j2;
                        frogTemplateToLocal(i, j, r, p, i2, j2); // patch (i,j) -> local (i2,j2)
                        cvec.row(ci * per + frogTensorIndex(i, j, p)) =
                            coefs[face].row(frogTensorIndex(i2, j2, p));
                    }
            }
            const gsMatrix<T> fvec = M * cvec;
            for (size_t fi = 0; fi < fKeys.size(); ++fi)
            {
                const index_t face = evF.patchFace[fKeys[fi]];
                const index_t r = evF.faceRot[face];
                for (index_t i = 0; i <= p; ++i)
                    for (index_t j = 0; j <= p; ++j)
                    {
                        index_t i2, j2;
                        frogTemplateToLocal(i, j, r, p, i2, j2);
                        fine[face].row(frogTensorIndex(i2, j2, p)) =
                            fvec.row(fi * per + frogTensorIndex(i, j, p));
                    }
            }
        }
    }
    return fine;
}

template<class T>
typename gsFrogMesh<T>::Ptr
gsFrogMesh<T>::subdivide(const std::map<index_t, gsMatrix<T> > & mats,
                         SubdivisionMap * mapOut) const
{
    Mesh fineMesh = m_mesh;
    fineMesh.quad_split();
    Ptr res(new gsFrogMesh(fineMesh, m_degree));
    res->m_layoutValence = m_layoutValence;
    res->m_layoutRings   = 2 * m_layoutRings;
    SubdivisionMap map = buildSubdivisionMap(*this, *res);
    if (!m_coefs.empty())
        res->setCoefs(subdivideCoefs(*res, m_coefs, map, mats));
    if (mapOut) *mapOut = map;
    return res;
}

template<class T>
gsFrogSpline<T> gsFrogSpline<T>::subdivide(MeshConstPtr fineMesh,
    const typename FrogMesh::SubdivisionMap & map,
    const std::map<index_t, gsMatrix<T> > & mats) const
{
    GISMO_ASSERT(fineMesh && m_mesh && fineMesh->degree() == m_mesh->degree() &&
                 fineMesh->nFaces() == 4 * m_mesh->nFaces(),
                 "gsFrogSpline::subdivide: fineMesh is not the subdivision of this spline's mesh.");
    gsFrogSpline res(fineMesh, m_dim);
    res.m_coefs = m_mesh->subdivideCoefs(*fineMesh, m_coefs, map, mats);
    return res;
}

// ---- subdivision matrix files ----

template<class T>
void gsFrogSaveSubdivisionMatrix(const std::string & fn,
                                 const gsMatrix<T> & M,
                                 index_t valence, short_t p, index_t rings)
{
    gsFileData<T> data;
    data.setFloatPrecision(17);
    data.addString("valence = " + std::to_string(valence), "valence");
    data.addString("degree = " + std::to_string(p), "degree");
    data.addString("rings = " + std::to_string(rings), "rings");
    data.add(M);
    data.save(fn, true);   // compressed: writes <fn>.gz
}

template<class T>
gsMatrix<T> gsFrogLoadSubdivisionMatrix(const std::string & dir,
                                        index_t valence, short_t p)
{
    const std::string base = dir + "/subdiv-v" + std::to_string(valence) + "p"
                           + std::to_string(p) + ".xml";
    std::string path = gsFileManager::findInDataDir(base + ".gz");
    if (path.empty()) path = gsFileManager::find(base + ".gz");
    if (path.empty() && gsFileManager::fileExists(base + ".gz")) path = base + ".gz";
    if (path.empty()) path = gsFileManager::findInDataDir(base);
    if (path.empty()) path = gsFileManager::find(base);
    if (path.empty() && gsFileManager::fileExists(base)) path = base;
    GISMO_ASSERT(!path.empty(), "gsFrogLoadSubdivisionMatrix: cannot find " << base << "[.gz]");
    gsFileData<T> data(path);
    memory::unique_ptr<gsMatrix<T> > M = data.template getFirst<gsMatrix<T> >();
    GISMO_ASSERT(M, "gsFrogLoadSubdivisionMatrix: no Matrix node in " << path);
    return *M;
}

template<class T>
std::map<index_t, gsMatrix<T> >
gsFrogLoadSubdivisionMatrices(const std::string & dir, const gsFrogMesh<T> & mesh)
{
    std::map<index_t, gsMatrix<T> > res;
    const std::vector<typename gsFrogMesh<T>::Vertex> evs = mesh.extraordinaryVertices();
    for (size_t e = 0; e < evs.size(); ++e)
    {
        const index_t v = mesh.valence(evs[e]);
        if (res.find(v) == res.end())
            res[v] = gsFrogLoadSubdivisionMatrix<T>(dir, v, mesh.degree());
    }
    return res;
}

} // namespace gismo
