/** @file gsFrogMesh.hpp

    @brief Implementation of gsFrogMesh.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#include <queue>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <map>
#include <algorithm>
#include <gsIO/gsFileData.h>
#include <gsIO/gsFileManager.h>
#include <gsIO/gsParaviewCollection.h>
#include <gsIO/gsWriteParaview.h>
#include <gsCore/gsField.h>
#include <gsCore/gsFunction.h>

namespace gismo
{

namespace internal
{

/// Per-patch function g(u) = | func(X(u)) - s(u) | in parametric coordinates:
/// \a func is evaluated at the physical point X(u) of the geometry patch
/// \a geo, \a s is a scalar Bezier patch on the same face. Used to export the
/// exact pointwise fit error as a ParaView scalar field.
template<class T>
class gsFrogAbsErrorFn : public gsFunction<T>
{
public:
    gsFrogAbsErrorFn(const gsGeometry<T> & geo, const gsFunction<T> & func,
                     const gsTensorBSpline<2,T> & s)
        : m_geo(&geo), m_func(&func), m_spline(s) { }

    void eval_into(const gsMatrix<T> & u, gsMatrix<T> & res) const override
    {
        gsMatrix<T> x;
        m_geo->eval_into(u, x);                 // g3 x n physical points
        const index_t fd = m_func->domainDim();
        const index_t gx = std::min<index_t>(fd, x.rows());
        gsMatrix<T> xp(fd, x.cols());
        xp.topRows(gx) = x.topRows(gx);
        if (fd > x.rows()) xp.bottomRows(fd - x.rows()).setZero(); // zero-padded dims, as in addFitDimension
        const gsMatrix<T> fv = m_func->eval(xp); // 1 x n
        gsMatrix<T> sv;
        m_spline.eval_into(u, sv);               // 1 x n
        res = (fv - sv).cwiseAbs();
    }

    short_t domainDim() const override { return 2; }

    /// Parameter domain of the face's Bezier patch (unit square)
    gsMatrix<T> support() const override { return m_geo->support(); }

private:
    const gsGeometry<T> * m_geo;
    const gsFunction<T> * m_func;
    gsTensorBSpline<2,T>  m_spline;
};

/// Piecewise function set holding one gsFrogAbsErrorFn per face.
template<class T>
class gsFrogAbsErrorFnSet : public gsFunctionSet<T>
{
public:
    void add(const gsGeometry<T> & geo, const gsFunction<T> & func,
             const gsTensorBSpline<2,T> & s)
    { m_fns.push_back(gsFrogAbsErrorFn<T>(geo, func, s)); }

    const gsFunctionSet<T> & piece(const index_t i) const override
    { return m_fns[i]; }
    index_t nPieces() const override { return static_cast<index_t>(m_fns.size()); }
    short_t domainDim() const override { return 2; }
    gsMatrix<T> support() const override
    { return m_fns.empty() ? gsMatrix<T>() : m_fns[0].support(); }

private:
    std::vector<gsFrogAbsErrorFn<T> > m_fns;
};

} // namespace internal


template<class T>
void gsFrogMesh<T>::setLinearGeometry()
{
    GISMO_ASSERT(m_degree > 0, "gsFrogMesh::setLinearGeometry: set the degree first.");
    const index_t nF = nFaces();
    const index_t per = (m_degree + 1) * (m_degree + 1);
    m_coefs.assign(nF, gsMatrix<T>(per, 3));
    for (typename Mesh::Face_iterator it = m_mesh.faces_begin();
         it != m_mesh.faces_end(); ++it)
    {
        const Face f = *it;
        // corner k of the face (ccw) and its position; the local Bezier grid
        // index (i,j) corresponds to parameter (i/p, j/p), corner 0 at (0,0)
        gsMatrix<T,3,1> c[4];
        for (short_t k = 0; k < 4; ++k)
            c[k] = m_mesh.position(m_mesh.from_vertex(halfedgeOfSide(f, k)));
        gsMatrix<T> & grid = m_coefs[f.idx()];
        for (index_t i = 0; i <= m_degree; ++i)
            for (index_t j = 0; j <= m_degree; ++j)
            {
                const T u = T(i) / T(m_degree), v = T(j) / T(m_degree);
                grid.row(i + (m_degree + 1) * j) =
                    (1 - u) * (1 - v) * c[0] + u * (1 - v) * c[1]
                  + u * v * c[2] + (1 - u) * v * c[3];
            }
    }
}

template<class T>
gsFrogMesh<T> gsFrogMesh<T>::fromMeshFile(const std::string & fn, short_t p)
{
    std::string path = gsFileManager::findInDataDir(fn);
    if (path.empty()) path = gsFileManager::find(fn);
    if (path.empty() && gsFileManager::fileExists(fn)) path = fn;
    GISMO_ASSERT(!path.empty(), "gsFrogMesh::fromMeshFile: cannot find " << fn);

    Mesh sm;
    bool ok = false;
    std::string ext = gsFileManager::getExtension(path);
    std::transform(ext.begin(), ext.end(), ext.begin(), ::tolower);
    if (ext == "xml")
    {
        gsFileData<T> fd(path);
        if (fd.template hasAny<gsSurfMesh<T> >())
        {
            memory::unique_ptr<gsSurfMesh<T> > sp = fd.template getAnyFirst<gsSurfMesh<T> >();
            GISMO_ASSERT(sp, "gsFrogMesh::fromMeshFile: empty gsSurfMesh in " << path);
            sm = *sp;
            ok = true;
        }
    }
    else
        ok = sm.read(path);   // off/obj/stl via gsSurfMesh::read
    GISMO_ASSERT(ok, "gsFrogMesh::fromMeshFile: could not read a gsSurfMesh from " << path);

    gsFrogMesh res(sm, p);
    res.setLinearGeometry();
    return res;
}

// ---- ParaView export ----

template<class T>
void gsFrogMesh<T>::addParaviewTimeStep(gsParaviewCollection<T> & pc, T time,
                                        gsParaviewCollection<T> * pcNet,
                                        const std::string & netDir,
                                        const std::string & netTag) const
{
    GISMO_ASSERT(!m_coefs.empty(), "gsFrogMesh::addParaviewTimeStep: no geometry stored (geoDim=0).");
    const index_t nF = nFaces();
    const index_t g  = geoDim();
    const index_t g3 = std::min<index_t>(g, 3);

    // geometry part: first g3 dims
    std::vector<gsMatrix<T> > geoCoefs(nF);
    for (index_t f = 0; f < nF; ++f)
        geoCoefs[f] = m_coefs[f].leftCols(g3);
    gsMultiPatch<T> mp = toMultiPatch(geoCoefs);

    pc.newTimeStep(mp, time);
    // remaining dims as scalar point-data fields
    for (index_t d = 3; d < g; ++d)
    {
        std::vector<gsMatrix<T> > fcoefs(nF);
        for (index_t f = 0; f < nF; ++f)
            fcoefs[f] = m_coefs[f].col(d);
        gsMultiPatch<T> funMp = toMultiPatch(fcoefs);
        // NB: gsField stores a non-owning pointer to funMp, which must
        // outlive the addField call (it is a local here, so it does)
        gsField<T> field(mp, funMp);
        pc.addField(field, "dim" + std::to_string(d));
    }
    pc.saveTimeStep();

    if (pcNet)
    {
        const std::string netBase = gsFileManager::getFilename(netDir);
        for (index_t k = 0; k < nF; ++k)
        {
            const std::string fn = netTag + "_cnet" + std::to_string(k);
            writeSingleControlNet(mp.piece(k), netDir + "/" + fn);  // writes fn + ".vtp"
            pcNet->addPart("./" + netBase + "/" + fn + ".vtp", time,
                           "Control Net" + std::to_string(k));
        }
    }
}

template<class T>
void gsFrogMesh<T>::writeParaview(const std::string & fn) const
{
    gsParaviewCollection<T> pc(fn);
    addParaviewTimeStep(pc, 0);
    pc.save();
}

template<class T>
void gsFrogMesh<T>::addParaviewErrorTimeStep(gsParaviewCollection<T> & pc, T time,
                                             const gsFunction<T> & func,
                                             const gsFrogSpline<T> & s,
                                             const std::string & fieldName) const
{
    GISMO_ASSERT(!m_coefs.empty(), "gsFrogMesh::addParaviewErrorTimeStep: no geometry stored (geoDim=0).");
    GISMO_ASSERT(s.mesh().get() == this,
                 "gsFrogMesh::addParaviewErrorTimeStep: spline lives on a different mesh object.");
    GISMO_ASSERT(s.dim() == 1,
                 "gsFrogMesh::addParaviewErrorTimeStep: need a scalar spline.");
    const index_t nF = nFaces();
    const index_t g3 = std::min<index_t>(geoDim(), 3);

    // geometry part: first g3 dims
    std::vector<gsMatrix<T> > geoCoefs(nF);
    for (index_t f = 0; f < nF; ++f)
        geoCoefs[f] = m_coefs[f].leftCols(g3);
    gsMultiPatch<T> mp = toMultiPatch(geoCoefs);

    pc.newTimeStep(mp, time);

    // exact |func - s| at the exported points, as a parametric field per face.
    // NB: gsField stores non-owning pointers to mp and fns, which must outlive
    // the addField call (they are locals here, so they do)
    internal::gsFrogAbsErrorFnSet<T> fns;
    for (index_t f = 0; f < nF; ++f)
        fns.add(mp.piece(f), func, bezierPatch(f, s.coefs(f)));
    gsField<T> field(mp, fns, true);
    pc.addField(field, fieldName);

    pc.saveTimeStep();
}

template<class T>
void gsFrogMesh<T>::writeParaviewError(const std::string & fn,
                                       const gsFunction<T> & func,
                                       const gsFrogSpline<T> & s,
                                       const std::string & fieldName) const
{
    gsParaviewCollection<T> pc(fn);
    addParaviewErrorTimeStep(pc, 0, func, s, fieldName);
    pc.save();
}

template<class T>
void gsFrogMesh<T>::writeDofCloudParaview(const gsMatrix<T> & dofCoefs,
                                          const std::string & fn)
{
    GISMO_ASSERT(dofCoefs.rows() > 0 && dofCoefs.cols() > 0,
                 "gsFrogMesh::writeDofCloudParaview: empty dof coefficient matrix.");
    const index_t nD = dofCoefs.rows();
    const index_t g  = dofCoefs.cols();
    const index_t g3 = std::min<index_t>(g, 3);

    std::ostringstream out;
    out << std::setprecision(17);
    out << "<?xml version=\"1.0\"?>\n"
        << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
        << "  <PolyData>\n"
        << "    <Piece NumberOfPoints=\"" << nD << "\" NumberOfVerts=\"" << nD
        << "\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n"
        << "      <Points>\n"
        << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (index_t j = 0; j < nD; ++j)
    {
        for (index_t d = 0; d < 3; ++d)
            out << (d < g3 ? dofCoefs(j, d) : T(0)) << (d < 2 ? " " : "\n");
    }
    out << "        </DataArray>\n"
        << "      </Points>\n"
        << "      <Verts>\n"
        << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
    for (index_t j = 0; j < nD; ++j) out << j << "\n";
    out << "        </DataArray>\n"
        << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
    for (index_t j = 1; j <= nD; ++j) out << j << "\n";
    out << "        </DataArray>\n"
        << "      </Verts>\n";
    if (g > 3)
    {
        out << "      <PointData>\n";
        for (index_t d = 3; d < g; ++d)
        {
            out << "        <DataArray type=\"Float64\" Name=\"dim" << d
                << "\" format=\"ascii\">\n";
            for (index_t j = 0; j < nD; ++j) out << dofCoefs(j, d) << "\n";
            out << "        </DataArray>\n";
        }
        out << "      </PointData>\n";
    }
    out << "    </Piece>\n"
        << "  </PolyData>\n"
        << "</VTKFile>\n";

    std::ofstream file((fn + ".vtp").c_str());
    GISMO_ASSERT(file.good(), "gsFrogMesh::writeDofCloudParaview: cannot write " << fn << ".vtp");
    file << out.str();
}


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

// NB: addDimsFromFile is defined in gsFrogLoader.hpp, because it uses
// internal::gsFrogEVMap to map file patches onto mesh faces with the same
// alignment rotation as the coupling-map loader (frame consistency).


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
