/** @file gsFrogTemplate.h

    @brief Loader for FROG EV template files (full-v<valence>p<degree>.xml).

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <gsIO/gsFileData.h>
#include <gsIO/gsXml.h>
#include <gsNurbs/gsTensorBSpline.h>

namespace gismo
{

/**
    @brief One FROG extraordinary-vertex template system, parsed from
    `full-v<v>p<p>.xml` in a template directory (e.g. filedata/frog/systems/lagrange).

    File layout (standard G+Smo XML, read with gsFileData/gsXml): one
    `<Geometry type="TensorBSpline2" id="f" label="patch_s_a_b">` per patch,
    grouped by function id f (file order = id order). Each geometry is a
    degree-p Bezier patch with geoDim=1 and (p+1)^2 coefficients, i.e. the
    Bezier control values of basis function f on patch (sector s, a, b) of the
    v*R^2 patch neighborhood (R rings) around an EV of valence v.

    Index layout follows filedata/frog/EV-Indexing-Scheme.md:
    (sector, patch-a, patch-b, cp-i, cp-j); cp (0,0) points toward the EV.
    Control-point index inside a patch uses the gsTensorBasis convention
    index(i,j) = i + (p+1)*j.

    \ingroup Frog
*/
template<class T>
class gsFrogTemplate
{
public:
    gsFrogTemplate() : m_valence(0), m_degree(0), m_rings(0) { }

    /// Load `<dir>/full-v<valence>p<degree>.xml` (dir resolved via gsFileManager,
    /// so both plain paths and paths relative to the gismo data dir work).
    void load(const std::string & dir, index_t valence, short_t degree);

    index_t valence() const { return m_valence; }
    short_t degree() const { return m_degree; }
    index_t rings()   const { return m_rings; }

    /// Number of basis functions (= number of distinct ids in the file)
    index_t numFunctions() const { return static_cast<index_t>(m_fns.size()); }

    /// Bezier control values of function \a f on patch (s,a,b), indexed by
    /// tensor index(i,j) = i + (p+1)*j
    const gsVector<T> & coefs(index_t f, index_t s, index_t a, index_t b) const
    { return m_fns[f][s][a][b]; }

    /// Raw coefficient of function f, patch (s,a,b), control point (i,j)
    T coef(index_t f, index_t s, index_t a, index_t b, index_t i, index_t j) const
    { return m_fns[f][s][a][b](i + (m_degree + 1) * j); }

private:
    index_t m_valence;
    short_t m_degree;
    index_t m_rings;
    // m_fns[f][s][a][b] = control values (size (p+1)^2) of function f on patch (s,a,b)
    std::vector<std::vector<std::vector<std::vector<gsVector<T> > > > > m_fns;
};

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include <gsFrog/gsFrogTemplate.hpp>
#endif
