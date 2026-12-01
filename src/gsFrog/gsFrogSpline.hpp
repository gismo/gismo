/** @file gsFrogSpline.hpp

    @brief Implementation of gsFrogSpline.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

namespace gismo
{

template<class T>
gsFrogSpline<T> gsFrogSpline<T>::degreeElevate(short_t k) const
{
    GISMO_ASSERT(m_mesh, "gsFrogSpline::degreeElevate: no mesh.");
    typename FrogMesh::Ptr emesh = m_mesh->degreeElevated(k);

    gsFrogSpline res;
    res.m_mesh = emesh;
    res.m_dim  = m_dim;
    res.m_coefs.resize(nFaces());
    for (index_t f = 0; f < nFaces(); ++f)
    {
        gsTensorBSpline<2,T> patch = m_mesh->bezierPatch(f, m_coefs[f]);
        patch.degreeElevate(k);          // elevates all directions, keeps the function
        res.m_coefs[f] = patch.coefs();
    }
    return res;
}

// defined here because gsFrogSpline must be complete
template<class T>
void gsFrogMesh<T>::addDims(const gsFrogSpline<T> & s)
{
    GISMO_ASSERT(s.mesh().get() == this,
                 "gsFrogMesh::addDims: spline lives on a different mesh object.");
    GISMO_ASSERT(s.nFaces() == nFaces() && s.mesh()->degree() == m_degree,
                 "gsFrogMesh::addDims: spline mesh/degree mismatch.");
    addDims(s.coefs());
}

} // namespace gismo
