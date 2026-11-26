/** @file gsTensorDomain.h

    @brief Iterator over the elements of a tensor-structured grid

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): C. Hofreither, A. Mantzaflaris
*/

#pragma once

#include <gsDomain/gsDomain.h>
#include <gsNurbs/gsKnotVector.h>

namespace gismo
{
// Documentation in gsDomainIterator.h
// Class which enables iteration over all elements of a tensor product parameter domain

/**
 * @brief Re-implements gsDomainIterator for iteration over all elements of a <b>tensor product</b> parameter domain.\n
 * <em>See gsDomainIterator for more detailed documentation and an example of the typical use!!!</em>
 *
 * \ingroup Tensor
 */

template<class T, int D>
class gsTensorDomain : public gsDomain<T>
{
private:
    typedef gsDomainIteratorWrapper<T> domainIter;
    typedef typename gsKnotVector<T>::const_uiterator knotIter;

public: // constructors

    gsTensorDomain(const std::vector<typename gsDomain<T>::Ptr> & KVs)
    :
    m_knotVectors(give(KVs))
    {
        GISMO_ASSERT(KVs.size() == D, "Number of domains must match the dimension of the domain.");
    }

public: // iterators

    virtual domainIter beginAll() const override
    {
        return domainIter(new gsTensorDomainIterator<T,D>(*this));
    }

    domainIter beginBdr(const boxSide bs) const override
    { return domainIter(new gsTensorDomainBoundaryIterator<T,D,knotIter>(*this, bs)); }

public: // more members

    // Look at gsBasis class for a description
    size_t numElements() const override
    {
        size_t nElem = 1;
        for (short_t dim = 0; dim < D; ++dim)
            nElem *= m_knotVectors[dim]->numElements();
        return nElem;
    }

        // Look at gsBasis class for a description
    size_t numElementsBdr(boxSide const & s = boundary::none) const override
    {
        if(s==boundary::none)
        {
            GISMO_NO_IMPLEMENTATION
        }

        const short_t dir =  s.direction();
        size_t nElem = 1;
        for (short_t dim = 0; dim < D; ++dim)
        {
            if(dim == dir)
                continue;
            nElem *= m_knotVectors[dim]->numElements();
        }
        return nElem;
    }

    short_t degree(short_t i) const override
    {
        return m_knotVectors[i]->degree();
    }

    short_t dim() const override { return D; }

    /// @brief Returns the id of the element containing \a u, in the order of
    /// beginAll() (direction 0 runs fastest).
    ///
    /// The id combines the per-direction knot interval indices of the component
    /// domains; \a patch is ignored. Cells are half-open and the upper end of the
    /// domain maps to the last cell, as in gsKnotVector::elementIndex. The
    /// component domains must be knot vectors (asserted in debug builds). Cost
    /// O(sum_i log n_i), n_i being the number of unique knots in direction i.
    index_t elementIndex(index_t patch, const gsVector<T>& u) const override
    {
        GISMO_UNUSED(patch);
        GISMO_ASSERT(u.size()==D, "gsTensorDomain::elementIndex: point dimension mismatch.");
        index_t result = 0, stride = 1;
        for (short_t i = 0; i < D; ++i)
        {
            GISMO_ASSERT(nullptr != dynamic_cast<const gsKnotVector<T>*>(m_knotVectors[i].get()),
                         "gsTensorDomain::elementIndex: component "<<i<<" is not a knot vector.");
            const gsKnotVector<T> & kv = static_cast<const gsKnotVector<T>&>(*m_knotVectors[i]);
            result += stride * static_cast<index_t>(kv.uFind(u[i]).uIndex());
            stride *= static_cast<index_t>(kv.numElements());
        }
        return result;
    }

    gsMatrix<T> boundingBox() const override
    {
        gsMatrix<T> result(D, 2);
        for (short_t i = 0; i < D; ++i)
            result.row(i) = m_knotVectors[i]->boundingBox();
        return result;
    }

    virtual gsMesh<T> mesh() const override
    {
        // gsMesh<T> mesh;
        // mesh.setDimension(d);
        // mesh.setBasis(m_basis);
        // return mesh;
        GISMO_NO_IMPLEMENTATION
    }

// Specific for gsTensorDomain
public:

    typename gsDomain<T>::Ptr component(index_t i) const override
    {
        return m_knotVectors[i];
    }

protected:
    // NOTE: change vector to array?
    std::vector< typename gsDomain<T>::Ptr> m_knotVectors;

};

} // namespace gismo
