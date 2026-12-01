/** @file gsFrogMesh.hpp

    @brief Implementation of gsFrogMesh.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#include <queue>
#include <map>
#include <cstdio>
#include <fstream>
#include <iterator>
#include <gsIO/gsFileManager.h>
#include <gsIO/gsXml.h>

namespace gismo
{

// ---- geometry storage ----

template<class T>
void gsFrogMesh<T>::setCoefs(const std::vector<gsMatrix<T> > & coefs)
{
    const index_t nF = nFaces();
    const index_t per = (m_degree + 1) * (m_degree + 1);
    GISMO_ASSERT(static_cast<index_t>(coefs.size()) == nF,
                 "gsFrogMesh::setCoefs: need one coefficient grid per face.");
    GISMO_ASSERT(!coefs.empty(), "gsFrogMesh::setCoefs: empty coefficient list.");
    const index_t g = coefs[0].cols();
    for (index_t f = 0; f < nF; ++f)
        GISMO_ASSERT(coefs[f].rows() == per && coefs[f].cols() == g,
                     "gsFrogMesh::setCoefs: grid of face " << f << " must be (p+1)^2 x geoDim.");
    m_coefs = coefs;
}

template<class T>
void gsFrogMesh<T>::addDims(const std::vector<gsMatrix<T> > & extra)
{
    const index_t nF = nFaces();
    const index_t per = (m_degree + 1) * (m_degree + 1);
    GISMO_ASSERT(static_cast<index_t>(extra.size()) == nF,
                 "gsFrogMesh::addDims: need one coefficient block per face.");
    GISMO_ASSERT(!extra.empty(), "gsFrogMesh::addDims: empty coefficient list.");
    const index_t k = extra[0].cols();
    GISMO_ASSERT(k > 0, "gsFrogMesh::addDims: cannot add zero dimensions.");
    for (index_t f = 0; f < nF; ++f)
        GISMO_ASSERT(extra[f].rows() == per && extra[f].cols() == k,
                     "gsFrogMesh::addDims: block of face " << f << " must be (p+1)^2 x k.");
    if (m_coefs.empty())
        m_coefs.assign(nF, gsMatrix<T>(per, 0));
    for (index_t f = 0; f < nF; ++f)
    {
        gsMatrix<T> res(per, m_coefs[f].cols() + k);
        res.leftCols(m_coefs[f].cols()) = m_coefs[f];
        res.rightCols(k) = extra[f];
        m_coefs[f] = res;
    }
}

template<class T>
void gsFrogMesh<T>::addDims(const gsMatrix<T> & block)
{
    const index_t nF = nFaces();
    const index_t per = (m_degree + 1) * (m_degree + 1);
    GISMO_ASSERT(block.rows() == per,
                 "gsFrogMesh::addDims: block must have (p+1)^2 rows.");
    std::vector<gsMatrix<T> > extra(nF, block);
    addDims(extra);
}

template<class T>
void gsFrogMesh<T>::dropDims(index_t k)
{
    GISMO_ASSERT(!m_coefs.empty(), "gsFrogMesh::dropDims: no geometry stored.");
    GISMO_ASSERT(k <= static_cast<index_t>(m_coefs[0].cols()),
                 "gsFrogMesh::dropDims: cannot drop more dims than geoDim.");
    const index_t per = (m_degree + 1) * (m_degree + 1);
    const index_t g = m_coefs[0].cols() - k;
    for (index_t f = 0; f < nFaces(); ++f)
    {
        gsMatrix<T> res(per, g);
        res = m_coefs[f].leftCols(g);
        m_coefs[f] = res;
    }
    if (g == 0) m_coefs.clear();
}

template<class T>
index_t gsFrogMesh<T>::addDimsFromFile(const std::string & fn)
{
    GISMO_ASSERT(m_layoutValence > 0 && m_layoutRings > 0,
                 "gsFrogMesh::addDimsFromFile: mesh has no single-EV layout (use makeSingleEV); "
                 "for other meshes use setCoefs/addDims with per-face blocks.");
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

    const index_t per = (m_degree + 1) * (m_degree + 1);
    const index_t R2 = m_layoutRings * m_layoutRings;
    std::map<std::array<index_t,3>, gsMatrix<T> > patches;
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
        const index_t s = si, a = ai, b = bi;
        GISMO_ASSERT(s < m_layoutValence && a < m_layoutRings && b < m_layoutRings,
                     "gsFrogMesh::addDimsFromFile: patch index out of range in " << path);

        memory::unique_ptr<gsGeometry<T> > geo( internal::gsXml<gsGeometry<T> >::get(node) );
        GISMO_ASSERT(geo, "gsFrogMesh::addDimsFromFile: failed to decode geometry in " << path);
        GISMO_ASSERT(geo->coefs().rows() == per,
                     "gsFrogMesh::addDimsFromFile: patch " << aLabel->value()
                     << " must have (p+1)^2 coefficient rows.");
        if (geoDim < 0) geoDim = geo->coefs().cols();
        GISMO_ASSERT(geo->coefs().cols() == geoDim,
                     "gsFrogMesh::addDimsFromFile: inconsistent geoDim in " << path);
        patches[std::array<index_t,3>{s, a, b}] = geo->coefs();
    }
    GISMO_ASSERT(!patches.empty(), "gsFrogMesh::addDimsFromFile: no patches found in " << path);
    GISMO_ASSERT(static_cast<index_t>(patches.size()) == nFaces(),
                 "gsFrogMesh::addDimsFromFile: file has " << patches.size()
                 << " patches but the mesh has " << nFaces() << " faces.");

    std::vector<gsMatrix<T> > extra(nFaces(), gsMatrix<T>::Zero(per, geoDim));
    for (auto & kv : patches)
        extra[kv.first[0] * R2 + kv.first[1] * m_layoutRings + kv.first[2]] = kv.second;
    addDims(extra);
    return geoDim;
}


template<class T>
void gsFrogMesh<T>::topologyVectors(std::vector<patchSide> & boundary,
                                    std::vector<boundaryInterface> & interfaces) const
{
    boundary.clear();
    interfaces.clear();

    for (typename Mesh::Face_iterator it = m_mesh.faces_begin();
         it != m_mesh.faces_end(); ++it)
    {
        const Face f = *it;
        const index_t i = f.idx();
        for (short_t k = 0; k < 4; ++k)
        {
            const Halfedge h  = halfedgeOfSide(f, k);
            const Halfedge oh = m_mesh.opposite_halfedge(h);
            const Face nf = m_mesh.face(oh);
            if (nf.is_valid())
            {
                // interior edge: add the interface once (i < j)
                const index_t j = nf.idx();
                if (i < j)
                {
                    const short_t k2 = sideOfHalfedge(nf, oh);
                    // orientation of the transverse direction: same iff both
                    // halfedges point to the same vertex
                    const bool o1 = (m_mesh.to_vertex(h) == m_mesh.to_vertex(oh));
                    interfaces.push_back(boundaryInterface(
                        patchSide(i, sideToBoxSide(k)),
                        patchSide(j, sideToBoxSide(k2)), o1));
                }
            }
            else
            {
                boundary.push_back(patchSide(i, sideToBoxSide(k)));
            }
        }
    }
}

template<class T>
gsMultiPatch<T> gsFrogMesh<T>::toMultiPatch(const std::vector<gsMatrix<T> > & faceCoefs) const
{
    const index_t nF = nFaces();
    GISMO_ASSERT(static_cast<index_t>(faceCoefs.size()) == nF,
                 "gsFrogMesh::toMultiPatch: need one coefficient grid per face.");

    typename gsMultiPatch<T>::PatchContainer patches;
    patches.reserve(nF);
    for (index_t i = 0; i < nF; ++i)
    {
        GISMO_ASSERT(faceCoefs[i].rows() == (m_degree + 1) * (m_degree + 1),
                     "gsFrogMesh::toMultiPatch: coefficient grid of face " << i
                     << " must have (p+1)^2 rows.");
        patches.push_back(new gsTensorBSpline<2,T>(bezierPatch(i, faceCoefs[i])));
    }

    std::vector<patchSide> boundary;
    std::vector<boundaryInterface> interfaces;
    topologyVectors(boundary, interfaces);

    return gsMultiPatch<T>(patches, boundary, interfaces);
}

} // namespace gismo

namespace gismo
{

template<class T>
void gsFrogMesh<T>::checkEVSeparation(index_t minDist) const
{
    const std::vector<Vertex> evs = extraordinaryVertices();
    // BFS from each EV over the edge graph (vertex adjacency)
    for (size_t i = 0; i < evs.size(); ++i)
    {
        std::map<index_t, index_t> dist;
        std::queue<Vertex> q;
        dist[evs[i].idx()] = 0;
        q.push(evs[i]);
        while (!q.empty())
        {
            const Vertex v = q.front(); q.pop();
            Halfedge h = m_mesh.halfedge(v);
            if (!h.is_valid()) continue;
            const Halfedge start = h;
            do
            {
                const Vertex w = m_mesh.to_vertex(h);
                if (dist.find(w.idx()) == dist.end())
                {
                    dist[w.idx()] = dist[v.idx()] + 1;
                    q.push(w);
                }
                h = m_mesh.cw_rotated_halfedge(h);
            } while (h.is_valid() && h != start);
        }
        for (size_t j = i + 1; j < evs.size(); ++j)
        {
            auto it = dist.find(evs[j].idx());
            GISMO_ASSERT(it != dist.end() && it->second >= minDist,
                "gsFrogMesh: extraordinary vertices " << evs[i].idx() << " and " << evs[j].idx()
                << " are only " << (it == dist.end() ? -1 : it->second)
                << " edges apart (need >= " << minDist << ").");
        }
    }
}

template<class T>
std::vector<typename gsFrogMesh<T>::Face>
gsFrogMesh<T>::facesAround(Vertex v) const
{
    std::vector<Face> res;
    Halfedge h = m_mesh.halfedge(v);
    if (!h.is_valid()) return res;
    const Halfedge start = h;
    do
    {
        const Face f = m_mesh.face(h);
        if (f.is_valid()) res.push_back(f);
        h = m_mesh.ccw_rotated_halfedge(h);
    } while (h.is_valid() && h != start);
    return res;
}

template<class T>
gsFrogMesh<T> gsFrogMesh<T>::makeSingleEV(index_t valence, index_t rings, short_t p)
{
    // Combinatorial disk matching the template layout: v sectors, each an
    // rings x rings grid of quads; patch (s,a,b) of the template is exactly
    // face (s,a,b) here. Grid point (s,a,b), 0<=s<v, 0<=a,b<=rings, with
    // identifications (s,0,0) = center for all s, and (s,0,b) ~ (s-1,v? no: (s-1, rings, b))
    // for b >= 1 (shared wedge edge between sector s-1 and s).
    Mesh sm;
    typedef typename Mesh::Vertex V;
    typedef typename Mesh::Point  P;

    const V center = sm.add_vertex(P(0, 0, 0));   // abstract: no positions
    std::map<std::array<index_t,3>, V> pt;
    // wedge boundary between sector s and s+1 (EV-Indexing-Scheme.md):
    // the (0,x) side of sector s equals the (x,0) side of sector s+1,
    // i.e. grid point (s,0,b) ~ (s+1,b,0); (s,0,0) is the EV for all s.
    auto Pof = [&](index_t s, index_t a, index_t b) -> V
    {
        if (a == 0 && b == 0) return center;
        if (a == 0) { index_t nb = b; s = (s + 1) % valence; a = nb; b = 0; }  // (s,0,b) ~ (s+1,b,0)
        const std::array<index_t,3> key = std::array<index_t,3>{s, a, b};
        auto it = pt.find(key);
        if (it != pt.end()) return it->second;
        const V vv = sm.add_vertex(P(0, 0, 0));
        pt[key] = vv;
        return vv;
    };
    for (index_t s = 0; s < valence; ++s)
        for (index_t a = 0; a < rings; ++a)
            for (index_t b = 0; b < rings; ++b)
                sm.add_face(std::vector<V>{ Pof(s, a, b), Pof(s, a+1, b),
                                            Pof(s, a+1, b+1), Pof(s, a, b+1) });

    gsFrogMesh<T> res(sm, p);
    res.m_layoutValence = valence;
    res.m_layoutRings   = rings;
    return res;
}

} // namespace gismo
