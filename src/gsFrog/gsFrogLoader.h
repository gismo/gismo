/** @file gsFrogLoader.h

    @brief Loading of FROG bases: build the coupling map S from a quad mesh,
    a template directory and a degree.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#pragma once

#include <gsFrog/gsFrogMesh.h>
#include <gsFrog/gsFrogTemplate.h>
#include <map>

namespace gismo
{

/// Tensor index of control point (i,j) in a degree-p patch: index(i,j) = i + (p+1)*j
inline index_t frogTensorIndex(index_t i, index_t j, short_t p)
{ return i + (p + 1) * j; }

/// Rotate grid index (i,j) by r corners counter-clockwise (r in 0..3), degree p
inline void frogRotate(index_t i, index_t j, index_t r, short_t p, index_t & oi, index_t & oj)
{
    switch (r % 4)
    {
        case 0: oi = i;     oj = j;     break;
        case 1: oi = p - j; oj = i;     break;   // corner r becomes local corner 0
        case 2: oi = p - i; oj = p - j; break;
        default: oi = j;    oj = p - i; break;
    }
}

/// Map a template control point (i,j) of a patch with alignment rotation r to
/// the face-local control point (oi,oj). Per EV-Indexing-Scheme.md the
/// within-patch FIRST index runs radially (patch b-direction) and the SECOND
/// tangentially (patch a-direction), while face-local u runs along side 0
/// (patch a-direction): hence the swap, composed with the rotation r.
inline void frogTemplateToLocal(index_t i, index_t j, index_t r, short_t p,
                                index_t & oi, index_t & oj)
{ frogRotate(j, i, r, p, oi, oj); }

/**
    @brief Build the FROG coupling map S (local-to-global) for a mesh.

    Rows: nFaces*(p+1)^2 local Bezier coefficients. Columns: global dofs.

    Strategy:
    - Every extraordinary vertex (interior, valence != 4) gets its R-ring
      neighborhood (R from the template) from
      `<templateDir>/full-v<valence>p<p>.xml`: ALL functions of the
      generating system are loaded, one dof per function id, in file order.
      Note that for some valences the files are overcomplete (linearly
      dependent functions), so the coupling map is rank-deficient by design;
      this retains the symmetries of the generating system. Patch (s,a,b)
      maps to a mesh face by crossing,
      within the sector, a times the "(x,0)" side and b times the "(0,x)"
      side (EV-Indexing-Scheme.md); each patch grid is dihedrally aligned so
      cp (0,0) points toward the EV (within-patch first index = radial).
      Only the inner R-1 rings are EV-core faces: they receive no regular
      dofs, because the template functions cover all functions with support
      there (including those leading in the outermost ring R-1).
    - All other faces (including the outermost ring R-1 of each EV
      neighborhood) are regular: each inner control point (p-1)^2 per face is
      one dof, with the standard C1 stencil values (1 central, 1/2 along an
      edge, 1/4 near a vertex) written on the neighboring patches as well.
      A regular stencil whose column restricted to an EV neighborhood
      coincides with a template function is the transition function: it
      reuses that template dof and only its entries outside the neighborhood
      are merged into the template column. With overlapping neighborhoods
      (possible when EVs are only 4 edges apart), the match is attempted per
      EV neighborhood; the EV cores (inner R-1 rings) must stay face-disjoint
      (asserted during construction).
    - EVs must be at least 4 edges apart (mesh.checkEVSeparation(4)). All
      template functions that differ from the regular C1 stencil have their
      support in the inner R-1 rings around their EV, so separation >= 4
      keeps the cores disjoint.

    \note Boundary (open meshes): the inner control points of a boundary edge
    are their own dofs (weight 1 on the incident face's cp); the two of them
    adjacent to the edge's endpoints additionally write 1/2 into that vertex's
    corner cp on every incident face, unless the vertex is a corner vertex of
    the outline (valence 2), which keeps its own weight-1 dof. Inner stencils
    do not write into boundary edge/corner cps. Hence the basis is C1 up to the
    boundary and IS a partition of unity also there (at a smooth boundary
    vertex the corner cps receive 1/2 + 1/2 = 1; all row sums 1).

    If \a numTemplateDofs is given, it receives the number of leading dofs
    that come from the template files (the generating-system functions, in
    file order per EV).

    If \a evDofRanges is given, it receives nEV+1 entries: the template dofs
    of EV e are the leading dofs [r[e], r[e+1]) of the coupling map (EVs in
    the order of gsFrogMesh::extraordinaryVertices, functions in file order).

    \ingroup Frog
*/
template<class T>
gsSparseMatrix<T> gsFrogBuildCouplingMap(const gsFrogMesh<T> & mesh,
                                         const std::string & templateDir,
                                         short_t p,
                                         index_t * numTemplateDofs = nullptr,
                                         std::vector<index_t> * evDofRanges = nullptr);

/// Same, but from an already-loaded template (no file I/O); every EV of the
/// mesh must have valence == tmpl.valence().
template<class T>
gsSparseMatrix<T> gsFrogBuildCouplingMap(const gsFrogMesh<T> & mesh,
                                         const gsFrogTemplate<T> & tmpl,
                                         short_t p,
                                         index_t * numTemplateDofs = nullptr,
                                         std::vector<index_t> * evDofRanges = nullptr);

/// Same, but from already-loaded templates, one per EV valence (no file I/O).
template<class T>
gsSparseMatrix<T> gsFrogBuildCouplingMap(const gsFrogMesh<T> & mesh,
                                         const std::map<index_t, gsFrogTemplate<T> > & templates,
                                         short_t p,
                                         index_t * numTemplateDofs = nullptr,
                                         std::vector<index_t> * evDofRanges = nullptr);

} // namespace gismo

#ifndef GISMO_BUILD_LIB
#include <gsFrog/gsFrogLoader.hpp>
#endif
