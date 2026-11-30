/** @file gsFrogTemplate.hpp

    @brief Implementation of gsFrogTemplate.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#include <gsIO/gsFileManager.h>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <vector>

namespace gismo
{

template<class T>
void gsFrogTemplate<T>::load(const std::string & dir, index_t valence, short_t degree)
{
    m_valence = valence;
    m_degree  = degree;

    const std::string fn = dir + "/full-v" + std::to_string(valence)
                             + "p" + std::to_string(degree) + ".xml";
    std::string path = gsFileManager::findInDataDir(fn);   // relative to GISMO_DATA_DIR
    if ( path.empty() ) path = gsFileManager::find(fn);    // search paths / as given
    if ( path.empty() && gsFileManager::fileExists(fn) ) path = fn;
    GISMO_ASSERT(!path.empty(), "gsFrogTemplate: cannot find template file " << fn
                 << " (searched given path, data dir and search paths).");

    // parse with gismo's bundled rapidxml (same as gsFileData::readGismoXmlStream),
    // decode objects with gismo's gsXml loaders
    std::ifstream file(path.c_str(), std::ios::in);
    GISMO_ASSERT(!file.fail(), "gsFrogTemplate: cannot open " << path);
    std::vector<char> buffer((std::istreambuf_iterator<char>(file)),
                              std::istreambuf_iterator<char>());
    buffer.push_back('\0');
    internal::gsXmlTree doc;
    doc.parse<0>(&buffer[0]);
    internal::gsXmlNode * root = doc.last_node("xml");  // last: <?xml?> declaration is also named "xml"
    GISMO_ASSERT(root, "gsFrogTemplate: no <xml> root in " << path);

    // iterate all TensorBSpline2 geometries in file order; group by id attribute
    std::map<index_t, std::map<std::array<index_t,3>, gsVector<T> > > fns;
    long long patchCount = 0;
    for (internal::gsXmlNode * node = root->first_node("Geometry");
         node; node = node->next_sibling("Geometry"))
    {
        const internal::gsXmlAttribute * aType = node->first_attribute("type");
        if (!aType || std::string(aType->value()) != "TensorBSpline2") continue;
        const internal::gsXmlAttribute * aId    = node->first_attribute("id");
        const internal::gsXmlAttribute * aLabel = node->first_attribute("label");
        GISMO_ASSERT(aId && aLabel, "gsFrogTemplate: Geometry node without id/label in " << path);
        const index_t f = static_cast<index_t>(std::atoi(aId->value()));

        int si = -1, ai = -1, bi = -1;
        // NB: do not put the sscanf call inside GISMO_ASSERT — under NDEBUG the
        // assert condition is not evaluated and the indices would stay -1
        const int nParsed = std::sscanf(aLabel->value(), "patch_%d_%d_%d", &si, &ai, &bi);
        GISMO_ASSERT(nParsed == 3,
                     "gsFrogTemplate: unexpected label '" << aLabel->value() << "' in " << path);
        const index_t s = si, a = ai, b = bi;

        memory::unique_ptr<gsGeometry<T> > geo( internal::gsXml<gsGeometry<T> >::get(node) );
        GISMO_ASSERT(geo, "gsFrogTemplate: failed to decode geometry in " << path);
        GISMO_ASSERT(geo->coefs().cols() == 1 && geo->coefs().rows() == (degree + 1) * (degree + 1),
                     "gsFrogTemplate: patch " << aLabel->value() << " must have (p+1)^2 scalar coefs.");

        fns[f][std::array<index_t,3>{s, a, b}] = geo->coefs().col(0);
        ++patchCount;
    }
    GISMO_ASSERT(!fns.empty(), "gsFrogTemplate: no patches found in " << path);

    // R = rings, from patches per function = v * R^2
    const index_t perFn = static_cast<index_t>(patchCount) / static_cast<index_t>(fns.size());
    GISMO_ASSERT(perFn * static_cast<index_t>(fns.size()) == patchCount,
                 "gsFrogTemplate: ragged functions in " << path << " (patches=" << patchCount
                 << " functions=" << fns.size() << ")");
    GISMO_ASSERT(perFn % valence == 0, "gsFrogTemplate: patches per function not divisible by valence.");
    const index_t r2 = perFn / valence;
    m_rings = static_cast<index_t>(std::sqrt(double(r2)) + 0.5);
    GISMO_ASSERT(m_rings * m_rings == r2, "gsFrogTemplate: patches per function is not v*R^2.");

    // store as dense [numFn][v][R][R]
    typedef std::vector<gsVector<T> > PatchRow;
    typedef std::vector<PatchRow> PatchSector;
    typedef std::vector<PatchSector> PatchFn;
    m_fns.assign(fns.size(), PatchFn(valence, PatchSector(m_rings, PatchRow(m_rings,
        gsVector<T>::Zero((degree + 1) * (degree + 1))))));
    for (auto it = fns.begin(); it != fns.end(); ++it)
    {
        const index_t f = it->first;
        for (auto pv = it->second.begin(); pv != it->second.end(); ++pv)
        {
            const index_t s = pv->first[0], a = pv->first[1], b = pv->first[2];
            GISMO_ASSERT(s < valence && a < m_rings && b < m_rings,
                         "gsFrogTemplate: patch index out of range in " << path);
            m_fns[f][s][a][b] = pv->second;
        }
    }
    gsInfo << "gsFrogTemplate: loaded " << path << ": v=" << m_valence << " p=" << m_degree
           << " R=" << m_rings << " functions=" << m_fns.size() << "\n";
}

} // namespace gismo
