/** @file gsFrogSpline.h

    @brief A FROG spline: quad mesh + per-face tensor-product Bezier patches.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <gsFrog/gsFrogMesh.h>

namespace gismo
{

/**
    @brief One FROG spline on a gsFrogMesh.

    A FROG spline is a quad mesh with a global degree p together with one
    tensor-product Bezier control grid per face: grid f has size
    dim x (p+1)^2, where dim is the target dimension (dim=1 for a scalar
    FROG spline, dim=2/3 when the spline itself is the geometry/domain).

    Smoothness across edges is NOT stored here; a priori the spline is C^-1
    (the per-face patches are independent). Smoothness is a property of the
    basis (the coupling map), see gsFrogBasis.

    FROG splines on the same mesh (same gsFrogMesh object and degree) form a
    vector space: linear combinations are componentwise on the face grids.

    \ingroup Frog
*/
template<class T>
class gsFrogSpline
{
public:
    typedef gsFrogMesh<T> FrogMesh;
    typedef typename FrogMesh::ConstPtr MeshConstPtr;

    gsFrogSpline() : m_dim(0) { }

    /// Zero spline of target dimension \a dim on \a mesh
    gsFrogSpline(MeshConstPtr mesh, short_t dim) { init(mesh, dim); }

    /// Spline from per-face control grids (dim taken from the grids)
    gsFrogSpline(MeshConstPtr mesh, const std::vector<gsMatrix<T> > & coefs)
        : m_mesh(mesh), m_coefs(coefs)
    {
        GISMO_ASSERT(!coefs.empty(), "gsFrogSpline: empty coefficient list.");
        m_dim = coefs[0].cols();
        check();
    }

    void init(MeshConstPtr mesh, short_t dim)
    {
        m_mesh = mesh;
        m_dim  = dim;
        const index_t per = (mesh->degree() + 1) * (mesh->degree() + 1);
        m_coefs.assign(mesh->nFaces(), gsMatrix<T>::Zero(per, dim));
    }

    MeshConstPtr mesh() const { return m_mesh; }
    short_t dim() const { return m_dim; }
    index_t nFaces() const { return static_cast<index_t>(m_coefs.size()); }

    const std::vector<gsMatrix<T> > & coefs() const { return m_coefs; }
    const gsMatrix<T> & coefs(index_t f) const { return m_coefs[f]; }
    gsMatrix<T> &       coefs(index_t f)       { return m_coefs[f]; }

    /// true if both splines live on the same mesh with the same degree and dim
    bool sameMesh(const gsFrogSpline & other) const
    { return m_mesh == other.m_mesh && m_dim == other.m_dim && nFaces() == other.nFaces(); }

    // ---- linear structure (same mesh required) ----

    gsFrogSpline operator+(const gsFrogSpline & o) const
    {
        GISMO_ASSERT(sameMesh(o), "gsFrogSpline: addition requires the same mesh and degree.");
        gsFrogSpline res(m_mesh, m_coefs);
        for (index_t f = 0; f < nFaces(); ++f) res.m_coefs[f] += o.m_coefs[f];
        return res;
    }

    gsFrogSpline operator-(const gsFrogSpline & o) const
    {
        GISMO_ASSERT(sameMesh(o), "gsFrogSpline: subtraction requires the same mesh and degree.");
        gsFrogSpline res(m_mesh, m_coefs);
        for (index_t f = 0; f < nFaces(); ++f) res.m_coefs[f] -= o.m_coefs[f];
        return res;
    }

    gsFrogSpline operator*(T s) const
    {
        gsFrogSpline res(m_mesh, m_coefs);
        for (index_t f = 0; f < nFaces(); ++f) res.m_coefs[f] *= s;
        return res;
    }

    friend gsFrogSpline operator*(T s, const gsFrogSpline & o) { return o * s; }

    gsFrogSpline & operator+=(const gsFrogSpline & o)
    { *this = *this + o; return *this; }

    gsFrogSpline & operator-=(const gsFrogSpline & o)
    { *this = *this - o; return *this; }

    gsFrogSpline & operator*=(T s)
    { *this = *this * s; return *this; }

    // ---- evaluation on a face (tensor Bezier) ----

    void eval_into(index_t face, const gsMatrix<T> & uv, gsMatrix<T> & res) const
    { m_mesh->bezierPatch(face, m_coefs[face]).eval_into(uv, res); }

    void deriv_into(index_t face, const gsMatrix<T> & uv, gsMatrix<T> & res) const
    { m_mesh->bezierPatch(face, m_coefs[face]).deriv_into(uv, res); }

    void deriv2_into(index_t face, const gsMatrix<T> & uv, gsMatrix<T> & res) const
    { m_mesh->bezierPatch(face, m_coefs[face]).deriv2_into(uv, res); }

    gsMatrix<T> eval(index_t face, const gsMatrix<T> & uv) const
    { gsMatrix<T> res; eval_into(face, uv, res); return res; }

    // ---- geometry role: C^-1 multi-patch of the per-face patches ----

    gsMultiPatch<T> toMultiPatch() const { return m_mesh->toMultiPatch(m_coefs); }

    // ---- whole-mesh degree elevation p -> p+k ----

    gsFrogSpline degreeElevate(short_t k = 1) const;

    // ---- uniform subdivision onto a subdivided mesh ----

    /// Subdivide this spline onto \a fineMesh (the combinatorial subdivision of
    /// this spline's mesh, see gsFrogMesh::subdivide) using the face map \a map
    /// and the EV subdivision matrices \a subdivMats (same rule as
    /// gsFrogMesh::subdivideCoefs: deCasteljau per face outside the inner 2
    /// rings of each EV, matrix application inside).
    /// (Defined in gsFrogLoader.hpp.)
    gsFrogSpline subdivide(MeshConstPtr fineMesh,
                           const typename FrogMesh::SubdivisionMap & map,
                           const std::map<index_t, gsSparseMatrix<T> > & subdivMats) const;

private:
    void check() const
    {
        GISMO_ASSERT(m_mesh, "gsFrogSpline: no mesh.");
        GISMO_ASSERT(static_cast<index_t>(m_coefs.size()) == m_mesh->nFaces(),
                     "gsFrogSpline: need one coefficient grid per face.");
        const index_t per = (m_mesh->degree() + 1) * (m_mesh->degree() + 1);
        for (index_t f = 0; f < nFaces(); ++f)
        {
            GISMO_ASSERT(m_coefs[f].rows() == per && m_coefs[f].cols() == m_dim,
                         "gsFrogSpline: grid of face " << f << " has wrong size.");
        }
    }

    MeshConstPtr             m_mesh;
    short_t                  m_dim;
    std::vector<gsMatrix<T> > m_coefs;   // per face: (p+1)^2 x dim (geometry convention)
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include <gsFrog/gsFrogSpline.hpp>
#endif
