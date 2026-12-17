/** @file gsDomainContainer.h

    @brief Container for multiple domains.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst, A. Mantzaflaris
*/

#pragma once

#include <gsDomain/gsDomain.h>
#include <gsDomain/gsDomainIterator.h>

#include <gsUtils/gsCombinatorics.h>

#include <gsAssembler/gsGaussRule.h>

namespace gismo
{

template<class T> class gsCompositeDomain;

/**
   @brief A domain typically coming from a multipatch basis/geometry


   patchIndex() : The index of the patch where we are at
   subdomainIndex() : The index of the subdomain where we are at
   id(): The global element index of the current element
   localId(): The index of the current element in its containing subdomain

   Subdomains without elements are stepped over: except at the end position,
   the iterator only ever rests on an element of a non-empty subdomain.

   
   side(): The index of side where this element lies (if applicable)
 */
template <class T>
class gsCompositeDomainIterator : public gsDomainIterator<T>
{
    typedef gsDomainIterator<T> Base;
    typedef typename gsDomain<T>::Ptr domainPtr;
    typedef std::vector<domainPtr> domainContainer;
    typedef typename gsDomainIterator<T>::uPtr domainIter;

    domainContainer m_domains;
    std::vector<size_t> m_numElOffset; //offsets
    gsDomainIteratorWrapper<T> m_cur;

    index_t m_sid; //< Composite (sub-domain) id

public:
    explicit gsCompositeDomainIterator(index_t _id = 0) : Base(_id) { }

    gsCompositeDomainIterator(domainContainer _dom)
    : Base(), m_domains(give(_dom))
    {
        GISMO_ASSERT(!m_domains.empty(), "Empty..");
        m_numElOffset.reserve(m_domains.size()+1);
        m_numElOffset.push_back(0);
        m_sid = 0;
        for( auto & sd : m_domains )
        {
            m_numElOffset.push_back(m_numElOffset.back()+sd->numElements());
        }
        // Start on the first piece that has elements; an all-empty composite
        // stays on the first piece and is never dereferenced.
        size_t first = 0;
        while (first < m_domains.size() && m_numElOffset[first+1] == m_numElOffset[first])
            ++first;
        if (first < m_domains.size())
            m_sid = first;
        m_cur = m_domains[m_sid]->beginAll();
    }

    gsCompositeDomainIterator(const gsCompositeDomainIterator & other) = default;
    domainIter clone() const override { return domainIter(new gsCompositeDomainIterator(*this)); }

    virtual ~gsCompositeDomainIterator() { }

    
    index_t subdomainIndex() const override { return m_sid; }

    virtual size_t localId() const { return m_cur.id(); }

    index_t patchIndex() const override { return m_cur.patchIndex(); }
    
private:

    void next() override
    {
        // previous
        //note: we cannot rely on this->id()
        //if (m_cur.id() + 1 == m_numEl[m_sid+1]-m_numEl[m_sid])

        if ( this->id() + 1 == m_numElOffset[m_sid+1])
        {
            ++m_sid;
            // pieces without elements have equal consecutive offsets
            while ((size_t)m_sid<m_domains.size() && m_numElOffset[m_sid+1] == m_numElOffset[m_sid])
                ++m_sid;
            if ((size_t)m_sid<m_domains.size())
            {
                m_cur = m_domains[m_sid]->beginAll();
            }
            else
                return;
        }
        else
            ++m_cur;
        return;
    }

    /// \brief Proceeds to the next element (skipping \p increment elements).
    void next(index_t increment) override
    {
        const size_t pos = this->id() + increment;
        if ( pos < m_numElOffset[m_sid+1])
        {
            m_cur += increment;
            return;
        }

        //note: could end at min( --m_numElOffset.end(), m_numElOffset.begin() + increment)
        // With equal consecutive offsets (empty pieces), upper_bound - 1 is the
        // last piece starting at or before pos, i.e. the non-empty one containing
        // pos when pos < numElements(); at the end position it may be a trailing
        // empty piece, which is not entered.
        auto it = --std::upper_bound(m_numElOffset.begin()+m_sid, --m_numElOffset.end(), pos);
        m_sid = it - m_numElOffset.begin();
        if (m_numElOffset[m_sid+1] == m_numElOffset[m_sid])
            return;
        m_cur  = m_domains[m_sid]->beginAll();
        m_cur +=  pos - m_numElOffset[m_sid];
        return;
    }

    virtual gsVector<T> lowerCorner() const override
    { return m_cur.lowerCorner(); }

    virtual gsVector<T> upperCorner() const override
    { return m_cur.upperCorner(); }

}; // class gsCompositeDomainIterator

/**
   @brief A domain made of one piece per patch of a multi-patch basis or
   geometry, or of a list of domains.

   Elements are numbered piece by piece, in the order of beginAll(). The
   pieces refer to the knot vectors or THB trees of the bases they came
   from, so beginAll() and numElements() follow a later refinement of those
   bases. The per-piece element offsets used by elementIndex() and
   globalElementId() are computed once, at construction: build a new
   composite after refining the bases. In debug builds both lookups assert
   that the total element count is still the one seen at construction, which
   catches any refinement that changes it.
*/
template<class T>
class gsCompositeDomain : public gsDomain<T>
{
private:
    typedef gsDomain<T> Base;
    typedef typename Base::Ptr Ptr;
    typedef typename Base::iterator iterator;
    typedef std::vector<Ptr> domainContainer;

    domainContainer m_domains;

    const gsBoxTopology * m_topology;

    // Entry k is the number of elements in pieces 0..k-1 (size nPieces()+1), the
    // offsets gsCompositeDomainIterator builds. Computed once at construction so
    // the lookups are read-only (safe in parallel regions); empty pieces give
    // equal consecutive entries.
    std::vector<size_t> m_numElOffset;

    void buildNumElOffset()
    {
        m_numElOffset.assign(1, 0);
        for (const Ptr & sd : m_domains)
            m_numElOffset.push_back(m_numElOffset.back() + sd->numElements());
    }

public:

    /** @brief Constructor from a \ref gsMultiBasis.
     *
     * @param multiBasis The multiBasis from which the domains are extracted.
     */
    //gsCompositeDomain(const gsFunctionSet<T> & multiBasis)
    gsCompositeDomain(const gsMultiBasis<T> & multiBasis)
    : Base(), m_domains(multiBasis.nPieces()), m_topology(&multiBasis.topology())
    {
        for (index_t i = 0; i != multiBasis.nPieces(); ++i)
        {
            m_domains[i] = multiBasis.basis(i).domain();
            m_domains[i]->setPatchIndex(i);
        }
        buildNumElOffset();
    }

    /** @brief Constructor from a \ref gsMultipatch.
     *
     * @param mp The multipatch from which the domains are extracted.
     */
    //gsCompositeDomain(const gsFunctionSet<T> & multiBasis)
    gsCompositeDomain(const gsMultiPatch<T> & mp)
    : Base(), m_domains(mp.nPieces()), m_topology(&mp.topology())
    {
        for (index_t i = 0; i != mp.nPieces(); ++i)
        {
            m_domains[i] = mp.patch(i).basis().domain();
            m_domains[i]->setPatchIndex(i);
        }
        buildNumElOffset();
    }

    /** @brief Constructor from a list of domains.
     *
     * The caller is responsible for tagging patch indices on the supplied
     * domains via setPatchIndex(); untagged domains default to patchIndex()==0.
     * The composite has no topology: topology() throws.
     */
    gsCompositeDomain(domainContainer domains)
    : Base(), m_domains(give(domains)), m_topology(nullptr)
    {
        buildNumElOffset();
    }

    // void insert(Ptr other);

    Ptr subdomain(index_t k) const override { return m_domains[k]; }

    // returns the index of the first element on subdomain \a k in the global numbering
    //size_t offset(size_t k) const;

    size_t nPieces() const override { return m_domains.size(); }

    const domainContainer & subdomains() const { return m_domains;}

    iterator beginAll() const  override { return iterator(new gsCompositeDomainIterator<T>(m_domains)); }

    /// See \ref gsDomain.h for documentation.
    size_t numElements() const override
    {
        size_t sz = 0;
        for (size_t i = 0; i < m_domains.size(); ++i)
            sz += m_domains[i]->numElements();
        return sz;
    }

    /** @brief Degree (maximum) of the domain
    */
    short_t degree(short_t i = 0) const override
    {
        GISMO_ASSERT(m_domains.size(), "Empty composite domain.");
        short_t result = m_domains[0]->degree(i);
        for (size_t p = 0; p < m_domains.size(); ++p)
            if (m_domains[p]->degree(i) > result )
                result = m_domains[p]->degree(i);
        return result;
    }

    /// See \ref gsDomain.h for documentation.
    short_t dim() const override { return m_domains.front()->dim(); }

    /// @brief Returns the global element id (in the order of beginAll()) of the
    /// element of piece \a patch that contains \a u.
    ///
    /// @param patch Position k of the piece in subdomains(). It equals
    ///              patchIndex() for the multibasis and multipatch constructors;
    ///              for the list constructor it is the position in the list,
    ///              whatever patch index the caller tagged.
    /// @param u     Parameter point of the piece, see gsDomain::elementIndex.
    ///
    /// @returns The piece's own elementIndex(0,u) shifted by the piece offset, or
    /// -1 if the piece provides no lookup. Cost: that of the piece's lookup plus
    /// O(1) in release builds; debug builds also recount the elements of every
    /// piece.
    index_t elementIndex(index_t patch, const gsVector<T>& u) const override
    {
        GISMO_ASSERT(m_numElOffset.back() == numElements(),
                     "gsCompositeDomain: the pieces were refined after the composite was built; "
                     "build a new composite after refining.");
        GISMO_ASSERT(patch>=0 && static_cast<size_t>(patch)<m_domains.size(),
                     "Patch index "<<patch<<" out of range.");
        const index_t local = m_domains[patch]->elementIndex(0, u);
        if (local < 0) return -1;
        return globalElementId(patch, local);
    }

    /// @brief Converts the local element id \a localId on piece \a patch into the
    /// global id in the order of beginAll(): the offset of the piece plus
    /// \a localId.
    ///
    /// \a localId must lie in [0, subdomain(patch)->numElements()) (asserted in
    /// debug builds). The piece offsets are a snapshot taken at construction, so
    /// the composite does not see later refinement of its pieces. On a composite
    /// built from per-piece subsets the local id is the position inside that
    /// piece's subset, so the result is an id of this composite, not of a parent
    /// domain. Debug builds assert that the pieces still hold numElements()
    /// elements in total. Cost O(1) in release builds; debug builds recount the
    /// elements of every piece.
    /// The offsets are built in each constructor with one numElements() call per
    /// piece, the same work gsCompositeDomainIterator's constructor does on every
    /// beginAll().
    index_t globalElementId(index_t patch, index_t localId) const override
    {
        GISMO_ASSERT(m_numElOffset.back() == numElements(),
                     "gsCompositeDomain: the pieces were refined after the composite was built; "
                     "build a new composite after refining.");
        GISMO_ASSERT(patch>=0 && static_cast<size_t>(patch)<m_domains.size(),
                     "Patch index "<<patch<<" out of range.");
        GISMO_ASSERT(localId>=0 && static_cast<size_t>(localId) <
                     m_numElOffset[patch+1] - m_numElOffset[patch],
                     "Local element id "<<localId<<" out of range on piece "<<patch<<".");
        return static_cast<index_t>(m_numElOffset[patch]) + localId;
    }

    /// See \ref gsDomain.h for documentation.
    gsMatrix<T> boundingBox() const override
    {
        GISMO_NO_IMPLEMENTATION;
    }

    /// See \ref gsDomain.h for documentation.
    virtual gsMesh<T> mesh() const override
    {
        // gsMesh<T> mesh;
        // mesh.setDimension(d);
        // mesh.setBasis(m_basis);
        // return mesh;
        GISMO_NO_IMPLEMENTATION;
    }

    /// See \ref gsDomain.h for documentation.
    std::ostream &print(std::ostream &os) const override
    {
        os << "Domain container with " << m_domains.size() << " domains.";
        return os;
    }

    /// Topology of the multipatch the composite was built from; not available
    /// for a composite built from a list of domains.
    const gsBoxTopology & topology() const
    {
        GISMO_ENSURE(nullptr != m_topology,
                     "A gsCompositeDomain built from a list of domains has no topology.");
        return *m_topology;
    }

}; // class gsCompositeDomain


} // namespace gismo
