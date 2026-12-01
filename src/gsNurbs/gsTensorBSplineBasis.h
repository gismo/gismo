/** @file gsTensorBSplineBasis.h

    @brief Provides declaration of TensorBSplineBasis abstract interface.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris
*/


#pragma once

#include <gsTensor/gsTensorBasis.h>
#include <gsNurbs/gsBSplineBasis.h>
#include <gsNurbs/gsTensorBSpline.h>

namespace gismo
{

/**
    @brief A tensor product B-spline basis.

    \tparam T coefficient type
    \tparam d dimension of the parameter domain
    \tparam KnotVectorType type of the knot-vector

# Periodic direction #

At most one component may be periodic (see gsKnotVector for the notation
n, m, [a,b]). periodicDirection() returns its index, or -1. It is
recomputed from the components on every call, so it follows component
edits and swapDirections(). Every constructor throws std::runtime_error
when more than one component is periodic. A component made periodic
afterwards through component(i) still makes periodicDirection(), and
every member that calls it, throw. Periodicity in two directions is not
supported.

In the periodic direction pd:
 + indices fold modulo size(pd) (active_into(), elementActive_into());
   active_cwise() keeps the raw stretched index box;
 + the two sides of pd are neither boundary nor interface. allBoundary()
   omits them. boundaryOffset(), boundaryBasis(), matchWith() (through
   boundaryOffset()) and functionAtCorner() throw on them. isPeriodic(pd)
   is true;
 + across an interface that reverses pd, matchWith() pairs function j with
   function (m-1-j) mod n of the reflected side, n = size(pd) and
   m = numCrossingFunctions(), the map of gsBSpline::reverse();
 + elementSupport() is clipped to [a,b];
 + coefficients hold n reduced slices in pd (perCoefs() converts from the
   n+m ghost layout);
 + refine_withTransfer() and refine_withCoefs() refine pd through the exact
   1D transfer of the component; a refusal in any direction leaves the
   basis unchanged.

    \ingroup basis
    \ingroup Nurbs
*/

template<short_t d, class T>
class gsTensorBSplineBasis : public gsTensorBasis<d,T>
{
public:
    typedef gsKnotVector<T> KnotVectorType;

    /// Base type
    typedef gsTensorBasis<d,T> Base;

    /// Family type
    typedef gsBSplineBasis<T>  Family_t;

    typedef gsTensorBSplineBasis Self_t;

    /// Coordinate basis type
    typedef gsBSplineBasis<T> CoordinateBasis;
    typedef CoordinateBasis                  Basis_t;

    /// Coefficient type
    typedef T Scalar_t;

    /// Associated Boundary basis type
    typedef typename gsBSplineTraits<d,T>::Geometry GeometryType;

    /// Associated Boundary basis type
    typedef typename gsBSplineTraits<d-1,T>::Basis BoundaryBasisType;

    typedef typename Base::iterator        iterator;
    typedef typename Base::const_iterator  const_iterator;

    /// Smart pointer for gsTensorBSplineBasis
    typedef memory::shared_ptr< Self_t > Ptr;

    /// Smart pointer for gsTensorBSplineBasis
    typedef memory::unique_ptr< Self_t > uPtr;

public:

    /// \brief Default constructor
    gsTensorBSplineBasis() : Base()
    {
        for(short_t i = 0; i!=d; ++i)
            this->m_bases[i] = new Basis_t();
    }

    void swap(gsTensorBSplineBasis & other)
    {
        this->Base::swap(static_cast<Base&>(other));
    }

#if !EIGEN_HAS_RVALUE_REFERENCES
    gsTensorBSplineBasis & operator=(gsTensorBSplineBasis other)
    { gsTensorBSplineBasis::swap(other); return *this;}
// #else // defined implicitly
//     gsTensorBSplineBasis(gsTensorBSplineBasis && other) : Base(give(other)) { }
//     gsTensorBSplineBasis(const gsTensorBSplineBasis &  other) : Base(other) { }
//     gsTensorBSplineBasis & operator=(gsTensorBSplineBasis&& other)
//     { return (gsTensorBSplineBasis &)Base::operator=(give(other)); }
//     gsTensorBSplineBasis & operator=(const gsTensorBSplineBasis& other)
//     { return (gsTensorBSplineBasis &)Base::operator=(other); }
#endif

    /**
        \brief Constructs a d-dimensional tensor product B-spline basis
               from exactly d knot-vectors.
    */
    template<typename... U,
             typename util::enable_if<(sizeof...(U)==d), int>::type = 0>
    gsTensorBSplineBasis( gsKnotVector<U>... KV )
    {
        std::vector<KnotVectorType> knotVectors{ KnotVectorType(give(KV))... };
        initFromKnotVectors(give(knotVectors));
    }

    explicit gsTensorBSplineBasis(std::vector<KnotVectorType> KV)
    { initFromKnotVectors(give(KV)); }

    template<typename... B,
             typename util::enable_if<(sizeof...(B)==d), int>::type = 0>
    gsTensorBSplineBasis( B*... bb ) : Base()
    {
        Basis_t * bases[d] = { bb... };
        for(short_t i = 0; i != d; ++i)
            this->m_bases[i] = bases[i];
        (void)periodicDirection();
    }

    explicit gsTensorBSplineBasis(std::vector< gsBasis<T>*> & bb );

    explicit gsTensorBSplineBasis(std::vector< Basis_t*> & bb );

#ifdef __DOXYGEN__
    /// \brief Returns the boundary basis for side s.
    typename gsBSplineTraits<static_cast<short_t>(d-1),T>::Basis::uPtr boundaryBasis(boxSide const & s);
#endif
    /// On a periodic basis the sides of the periodic direction are not
    /// boundaries: asking for one raises std::runtime_error.
    GISMO_UPTR_FUNCTION_DEF(BoundaryBasisType, boundaryBasis, boxSide const &) override
    {
        if (static_cast<int>(n1.direction()) == periodicDirection())
            GISMO_ERROR("gsTensorBSplineBasis::boundaryBasis: the periodic direction has no boundary.");
        std::vector<gsBasis<T>*> rr;
        this->getComponentsForSide(n1,rr);
        return BoundaryBasisType::New(rr);
    }

    GISMO_CLONE_FUNCTION(gsTensorBSplineBasis)

    static Self_t * New(std::vector<gsBasis<T>*> & bb )
    { return new Self_t(bb); }

    static Self_t * New(std::vector<Basis_t*> & bb )
    { return new Self_t(bb); }

    static uPtr make(std::vector<gsBasis<T>*> & bb )
    { return uPtr( new Self_t(bb) ); }

    static uPtr make(std::vector<Basis_t*> & bb )
    { return uPtr( new Self_t(bb) ); }

public:

    KnotVectorType & knots (int i)
    { return Self_t::component(i).knots(); }

    const KnotVectorType & knots (int i) const
    { return Self_t::component(i).knots(); }

    // knot \a k of direction \a i
    T knot(int i, int k) const
    { return Self_t::component(i).knots()[k]; }


    const Basis_t & component(short_t dir) const override
    {
        return static_cast<const Basis_t &>(Base::component(dir));
    }

    Basis_t & component(short_t dir) override
    {
        return static_cast<Basis_t &>(Base::component(dir));
    }

    /// @brief Active functions at the points \a u.
    ///
    /// On a periodic basis the index of the periodic direction is folded
    /// modulo size(pd): function j of that direction is the sum of its
    /// stretched copies j, j+n, ..., so the indices are unique and lie in
    /// [0, size()). Cost O(npts (p+1)^d) as for a non-periodic basis, which
    /// does not evaluate a modulo.
    void active_into(const gsMatrix<T> & u, gsMatrix<index_t>& result) const override;

    /// Returns a box with the coordinate-wise active functions
    ///
    /// On a periodic basis the box is in raw stretched indices of the
    /// periodic direction pd (the upper corner may exceed size(pd)-1),
    /// because folded indices do not form a box; callers that index
    /// coefficients must reduce modulo size(pd) themselves.
    /// \param u evaluation points
    /// \param low lower left corner of the box
    /// \param upp upper right corner of the box
    void active_cwise(const gsMatrix<T> & u, gsVector<index_t,d>& low,
                      gsVector<index_t,d>& upp ) const;

    /// Prints the object as a string.
    std::ostream &print(std::ostream &os) const override
    {
        os << "TensorBSplineBasis: dim=" << this->dim()<< ", size="<< this->size() <<".";
        // Reads the components directly: periodicDirection() throws on the
        // unsupported state this function must still be able to print.
        short_t nPer = 0, pd = -1;
        for ( short_t i = 0; i!=d; ++i )
            if ( Self_t::component(i).isPeriodic() )
            {
                ++nPer;
                pd = i;
            }
        if ( 1 == nPer )
            os << "Periodic in " << pd << "-th direction.\n";
        else if ( nPer > 1 )
            os << "Periodic in more than one direction (not supported).\n";
        for ( short_t i = 0; i!=d; ++i )
            os << "\n  Direction "<< i <<": "<< Self_t::component(i).knots() <<" ";
        os << "\n";
        return os;
    }

    //
    // param other parent/reference mesh determining the smoothness at the inner knots.
    // param i number of k-refinement steps to perform

    /// \brief Perform k-refinement coordinate-wise, in all directions.
    ///
    /// \copydetails gsBSplineBasis::refine_k
    void k_refine(Self_t & other, int const & i = 1)
    {
        for (short_t j = 0; j < d; ++j)
            Self_t::component(j).refine_k(other.component(j), i);
    }

    /// \brief p-refinement (essentially degree elevation in all
    /// directions)
    void refine_p(int const & i = 1)
    {
        for (short_t j = 0; j < d; ++j)
            Self_t::component(j).refine_p(i);
    }

    /// \brief Uniform h-refinement (placing \a i new knots inside
    /// each knot-span, for all directions
    void refine_h(int const & i = 1)
    {
        for (short_t j = 0; j < d; ++j)
            Self_t::component(j).refine_h(i);
    }

    /**
     * \brief Takes a vector of coordinate wise knot values and
     * inserts these values to the basis.
     *
     * Also constructs and returns
     * the transfer matrix that transfers coefficients to the new
     * basis.
     *
     * In a periodic direction the coefficients and the transfer act on the n
     * reduced slices and that direction is refined by the exact 1D transfer
     * of its component. A knot that a direction refuses (on the seam, see
     * gsKnotVector::insert(), or outside the domain of a non-periodic
     * direction) throws std::runtime_error and leaves the basis and
     * \a transfer unchanged.
     *
     * \param[out]  transfer Transfer matrix
     * \param[in] refineKnots Coordinate-wise knot values to be inserted,
     * sorted in every non-periodic direction
     */
    void refine_withTransfer(gsSparseMatrix<T,RowMajor> & transfer, const std::vector< std::vector<T> >& refineKnots);
    void refine_withTransfer(gsSparseMatrix<T,RowMajor> & transfer, gsMatrix<T> const & boxes)
    {
        this->refine_withTransfer(transfer,this->_boxToKnots(boxes));
    }

    /**
     * \brief Takes a vector of coordinate wise knot values and
     * inserts these values to the basis.
     *
     * Also takes the old coefficients and changes them to reflect the new coefficients.
     *
     * In a periodic direction the coefficients and the transfer act on the n
     * reduced slices and that direction is refined by the exact 1D transfer
     * of its component. A knot that a direction refuses (as in
     * refine_withTransfer()) throws std::runtime_error and leaves the basis
     * and \a coefs unchanged.
     *
     * \param[out]  coefs new coefficients
     * \param refineKnots Coordinate-wise knot values to be inserted,
     * sorted in every non-periodic direction
     *
     * \todo rename to insertKnots_withCoefs
     */
    void refine_withCoefs(gsMatrix<T> & coefs,const std::vector< std::vector<T> >& refineKnots);
    void refine_withCoefs(gsMatrix<T> & coefs, gsMatrix<T> const & boxes) override
    {
        this->refine_withCoefs(coefs,this->_boxToKnots(boxes));
    }

    /// Inserts the knot \em knot with multiplicity \em mult in the knot
    /// vector of direction \a dir.
    void insertKnot(T knot, index_t dir, int mult=1)
    { Self_t::component(dir).insertKnot( knot, mult); }

    /// Removes the knot \em knot with multiplicity \em mult in the knot
    /// vector of direction \a dir.
    void removeKnot(T knot, index_t dir, int mult=1)
    { Self_t::component(dir).removeKnot( knot, mult); }

    /**
     * \brief Takes a vector of coordinate wise knot values and
     * inserts these values to the basis.
     *
     * \param refineKnots Coordinate-wise knot values to be inserted
     */
    void insertKnots(const std::vector< std::vector<T> >& refineKnots)
    {
        GISMO_ASSERT( refineKnots.size() == d, "refineKnots vector has wrong size" );
        for (short_t j = 0; j < d; ++j) // refine basis in each direction
            this->knots(j).insert(refineKnots[j]);
    }

    /** \brief Refinement of the tensor basis on the area defined by \em boxes.
     *
     * Applies "local" refinement within the tensor-product structure of
     * gsTensorBSplineBasis. The areas for refinement are specified in \em boxes.\n
     * \em boxes is a gsMatrix of size <em>d</em> x <em>(2*N)</em>, where\n
     * \em d is the dimension of the parameter domain and\n
     * \em N is the number of refinement boxes.\n
     * \n
     * Every two successive columns in \em boxes correspond to the coordinates
     * of the lower and upper corners of one refinement box, respectively (see example below).
     * Note that a new knot will be inserted in every knot span contained in this area.
     * If some of the given boxes overlap, the refinement will only be done once.
     *
     * <b>Example</b>, let
     * \verbatim
     d = 2
     knotvector1 = knotvector2 = [ 0 0 0  0.25  0.5  0.75  1 1 1 ]

     boxes = [ 0.25  0.75  0     0.5 ]
     [ 0     0.25  0.75  1   ]
     \endverbatim
     * The areas
     * <em>[ 0.25, 0.75 ] x [ 0, 0.25 ]</em> and
     * <em>[ 0, 0.5 ] x [ 0.75, 1 ]</em> will be refined. The knots \em 0.125, \em 0.375, and \em 0.625 will
     * be inserted in \em knotvector1, and the knots \em 0.125 and \em 0.875 in \em knotvector2.
     *
     * \param[in] boxes gsMatrix of size <em>d</em> x <em>(2*N)</em>;
     * specifies areas for refinement.\n
     * See above for details and format.
     * \param[in] refExt is ignored
     *
     * \remarks NOTE This function directly modifies the basis (by inserting
     * knots in the underlying univariate B-spline bases).
     *
     * \ingroup Nurbs
     *
     *    \note: the \a refExt parameter is ignored in this implementation
     */
    void refine( gsMatrix<T> const & boxes, int refExt = 0) override;

    GISMO_MAKE_GEOMETRY_NEW

    /// \brief Reduces spline continuity (in all directions) at
    /// interior knots by \a i
    void reduceContinuity(int const & i = 1) override
    {
        for (short_t j = 0; j < d; ++j)
            Self_t::component(j).reduceContinuity(i);
    }

    /// \brief Returns span (element) indices of the beginning and end
    /// of the support of the i-th basis function.
    ///
    /// Each direction uses the univariate rule, so along a periodic
    /// direction the result is clipped to the domain [a,b] (the hull of the
    /// support of a crossing function) and never contains ghost spans.
    template <int _Rows>
    void elementSupport_into(const index_t i, gsMatrix<index_t, _Rows, 2> & result) const
    {
        gsMatrix<index_t,1,2> tmp;
        const gsVector<index_t, d> ti = this->tensorIndex(i);

        for (short_t dim = 0; dim < d; ++dim)
        {
            Self_t::component(dim).elementSupport_into(ti[dim], tmp);
            result.row(dim) = tmp;
        }
    }

    /// \brief Returns span (element) indices of the beginning and end
    /// of the support of the i-th basis function.
    gsMatrix<index_t, d, 2> elementSupport(const index_t & i) const
    {
        gsMatrix<index_t, d, 2> result(d, 2);
        elementSupport_into(i, result);
        return result;
    }

    /// \brief Returns the indices of active basis functions in the
    /// given input element box
    ///
    /// On a periodic basis the element indices are domain-relative and the
    /// indices of the periodic direction are folded modulo size(pd).
    template <int _Rows>
    void elementActive_into(const gsMatrix<index_t,_Rows,2> & box,
                             gsMatrix<index_t> & result) const
    {
        GISMO_ASSERT( box.rows() == static_cast<index_t>(d), "Invalid input box");
        gsMatrix<index_t,d,2> tmp;

        gsVector<index_t,d> str;
        this->stride_cwise(str);

        const int pd = periodicDirection();
        if (-1 == pd)
        {
            for (short_t dm = 0; dm != d; ++dm)
            {
                tmp(dm,0) = Self_t::component(dm).knots().lastKnotIndex (box(dm,0)) - this->degree(dm);
                tmp(dm,1) = Self_t::component(dm).knots().firstKnotIndex(box(dm,1)) - 1;
            }

            const gsVector<index_t,d> sz = tmp.col(1)- tmp.col(0) + gsVector<index_t,d>::Ones();

            result = gsVector<index_t>::LinSpaced(sz[0], tmp(0,0), tmp(0,1));
            for (short_t dm = 1; dm != d; ++dm)
                result = result.replicate(1,sz[dm]) +
                    gsVector<index_t>::Constant(result.rows(), str[dm] )
                    * gsVector<index_t>::LinSpaced(sz[dm], tmp(dm,0), tmp(dm,1))
                    .transpose();
            return;
        }

        // One index vector per direction. Element indices count from the
        // domain start a, the knot indices from the first ghost knot.
        std::vector< gsVector<index_t> > idx(d);
        for (short_t dm = 0; dm != d; ++dm)
        {
            const gsKnotVector<T> & kv = Self_t::component(dm).knots();
            if (dm != pd)
            {
                const index_t lo = kv.lastKnotIndex (box(dm,0)) - this->degree(dm);
                const index_t hi = kv.firstKnotIndex(box(dm,1)) - 1;
                idx[dm] = gsVector<index_t>::LinSpaced(hi-lo+1, lo, hi);
            }
            else
            {
                const index_t sh = kv.domainUBegin() - kv.ubegin();
                const index_t lo = kv.lastKnotIndex (box(dm,0)+sh) - this->degree(dm);
                const index_t hi = kv.firstKnotIndex(box(dm,1)+sh) - 1;
                const index_t n  = this->size(dm);
                if (hi-lo+1 >= n)
                    idx[dm] = gsVector<index_t>::LinSpaced(n, 0, n-1);
                else
                {
                    idx[dm].resize(hi-lo+1);
                    for (index_t k = 0; k != idx[dm].size(); ++k)
                        idx[dm][k] = (lo+k) % n;
                }
            }
        }

        result = idx[0];
        for (short_t dm = 1; dm != d; ++dm)
            result = result.replicate(1,idx[dm].size()) +
                gsVector<index_t>::Constant(result.rows(), str[dm] )
                * idx[dm].transpose();
    }

    template <int _Rows>
    gsMatrix<T> elementDom(const gsMatrix<index_t,_Rows,2> & box) const
    {
        GISMO_ASSERT( box.rows() == static_cast<index_t>(d), "Invalid input box");
        gsMatrix<T> rvo;
        rvo.resize(d,2);
        for (short_t dm = 0; dm != d; ++dm)
        {
            rvo(dm,0) = Self_t::component(dm).knots().uValue(box(dm,0));
            rvo(dm,1) = Self_t::component(dm).knots().uValue(box(dm,1));
        }
        return rvo;
    }

    /// Index of the periodic direction, or -1 if no component is periodic.
    ///
    /// Derived from the components' knot vectors on every call (O(d)), so it
    /// follows component edits and swapDirections. At most one periodic
    /// direction is supported; two raise GISMO_ENSURE.
    int periodicDirection() const
    {
        int pd = -1;
        for (short_t i = 0; i != d; ++i)
            if (Self_t::component(i).isPeriodic())
            {
                GISMO_ENSURE(-1 == pd, "gsTensorBSplineBasis: periodicity in more than one direction is not supported.");
                pd = i;
            }
        return pd;
    }

    /// Tells, whether there is a coordinate direction in which the basis is periodic.
    bool isPeriodic() const { return -1 != periodicDirection(); }

    /// Tells, whether the basis is periodic in direction \a dir.
    /// Raises GISMO_ENSURE if more than one direction is periodic.
    bool isPeriodic(short_t dir) const override
    {
        GISMO_ASSERT(dir >= 0 && dir < d, "Invalid direction");
        return static_cast<int>(dir) == periodicDirection();
    }

    /// Makes the \a dir -th component periodic.
    ///
    /// Returns without change if \a dir is already periodic. Throws
    /// std::runtime_error, leaving the basis unchanged, if another
    /// direction is periodic (checked here) or if the knots of \a dir do
    /// not admit a periodic basis (refused by the 1D component's
    /// setPeriodic).
    void setPeriodic( const int dir )
    {
        GISMO_ENSURE(dir >= 0 && dir < d, "Invalid direction");
        const int pd = periodicDirection();
        if (pd == dir) return;
        GISMO_ENSURE(-1 == pd, "gsTensorBSplineBasis::setPeriodic: the basis is already periodic in another direction.");
        Self_t::component(dir).setPeriodic(true);
    }

    /// Deleted: setPeriodic(false) would convert false to direction 0 and
    /// make it periodic. Only an argument of type bool selects this
    /// overload, so every integer type still converts to the direction.
    template<class B, typename util::enable_if<std::is_same<B,bool>::value, int>::type = 0>
    void setPeriodic( B ) = delete;

    /// Sets the coefficients so that the resulting TensorBSpline is periodic in direction dir.
    ///
    /// Ghost-layout helper: input and output have trueSize() = n+m slices in
    /// \a dir (m = numCrossingFunctions()), and ghost slice n+j takes slice j.
    /// Reduced storage has n slices and needs no such copy. Cost O(rows*cols).
    gsMatrix<T> perCoefs( const gsMatrix<T>& originalCoefs, short_t dir ) const
    {
        gsMatrix<T> result = originalCoefs;
        const index_t m = Self_t::component(dir).numCrossingFunctions();
        if (0 == m) return result;
        gsVector<index_t,d> sz;
        this->size_cwise(sz);
        const index_t n = sz[dir];
        sz[dir] = n + m;
        GISMO_ENSURE(originalCoefs.rows() == sz.prod(), "perCoefs expects trueSize() slices in direction dir");
        index_t str = 1;
        for (short_t k = 0; k < dir; ++k) str *= sz[k];   // stride of dir in the expanded layout
        for (index_t r = 0; r != result.rows(); ++r)
            if ((r / str) % (n + m) >= n)
                result.row(r) = originalCoefs.row(r - n * str);
        return result;
    }

    /// @brief Coefficients on this basis, reduced to size() rows if the basis is periodic.
    ///
    /// Non-periodic basis, or size() rows: \a coefs is returned unchanged. With a
    /// periodic direction pd and the stretched layout, n+m slices in pd (n = size(pd),
    /// m = numCrossingFunctions()) and the other directions unchanged, the ghost
    /// slices n+j must equal their twins j within 100*eps*max|coefs| and are then
    /// dropped; GISMO_ENSURE otherwise. Any other row count: GISMO_ENSURE.
    /// Cost O(rows*cols).
    gsMatrix<T> reduceCoefs( gsMatrix<T> coefs ) const
    {
        const int pd = periodicDirection();
        gsVector<index_t,d> sz;
        this->size_cwise(sz);
        if (-1 == pd || coefs.rows() == sz.prod())
            return coefs;

        const index_t n = sz[pd];
        const index_t m = Self_t::component(pd).numCrossingFunctions();
        const index_t nOth = sz.prod() / n;
        GISMO_ENSURE(coefs.rows() == nOth * (n + m),
                     "gsTensorBSplineBasis: a basis with " << sz.prod() << " functions, periodic in direction " << pd
                     << " with " << m << " crossing functions, needs " << sz.prod() << " or " << nOth * (n + m)
                     << " coefficient rows, got " << coefs.rows() << ".");

        index_t str = 1;
        for (short_t k = 0; k < pd; ++k) str *= sz[k];   // stride of pd in the stretched layout
        // See gsTensorBSplineBasis<1,T>::reduceCoefs() for the constant and the scale.
        const T tol = 100 * std::numeric_limits<T>::epsilon() * (0 == coefs.size() ? T(0) : coefs.cwiseAbs().maxCoeff());
        gsMatrix<T> result(sz.prod(), coefs.cols());
        index_t k = 0;
        for (index_t r = 0; r != coefs.rows(); ++r)
        {
            if ((r / str) % (n + m) < n)
                result.row(k++) = coefs.row(r);
            else
                GISMO_ENSURE((coefs.row(r) - coefs.row(r - n * str)).cwiseAbs().maxCoeff() <= tol,
                             "gsTensorBSplineBasis: ghost coefficient row " << r << " differs from its twin row "
                             << r - n * str << ".");
        }
        return result;
    }

    /// Indices of the boundary functions. The sides of a periodic direction are not boundaries
    /// and are omitted.
    gsMatrix<index_t> allBoundary() const override;

    /// Raises std::runtime_error for a side of the periodic direction.
    gsMatrix<index_t> boundaryOffset(boxSide const & s, index_t offset) const override;

    using Base::matchWith;

    /// Matches the boundary functions of this basis on bi.first() with those of \a other on bi.second(), as gsTensorBasis::matchWith().
    ///
    /// Along a tangential direction pd of the interface in which this basis is periodic and which the interface reverses
    /// (<tt>bi.dirOrientation()[pd]</tt> is false), function j is paired with function (m-1-j) mod n of \a other, where
    /// n = size(pd) and m = numCrossingFunctions() of the component. This is the map that gsBSpline::reverse() applies to the
    /// coefficients, and the plain reflection j -> n-1-j would be off by a cyclic shift of m. In every other case the result is
    /// that of gsTensorBasis::matchWith().
    ///
    /// Both sides must carry the knot vectors of each other, reflected across the interface; a seam that is rotated against the
    /// seam of the other side is not an index map and is not handled.
    /// Raises std::runtime_error if the first side is a side of the periodic direction.
    void matchWith(const boundaryInterface & bi, const gsBasis<T> & other,
                   gsMatrix<index_t> & bndThis, gsMatrix<index_t> & bndOther, index_t offset) const override;

    /// Raises std::runtime_error on a periodic basis, where every corner touches a periodic side.
    index_t functionAtCorner(boxCorner const & c) const override;

private:

    void initFromKnotVectors(std::vector<KnotVectorType> KV)
    {
        GISMO_ENSURE(d == KV.size(), "Invalid number of knot-vectors given." );
        for(short_t i = 0; i!=d; ++i)
            this->m_bases[i] = new Basis_t( give(KV[i]) );
        (void)periodicDirection();
    }

    /// For each knot span, check if its midpoint is
    /// contained in any of the refinement boxes and returns
    /// The mid-point of that span
    ///
    /// In a periodic direction only the spans inside [a,b] are tested and
    /// the ghost spans are skipped, so a box reaching past [a,b] is clipped
    /// to [a,b]; it is not wrapped around the period.
    std::vector<std::vector<T>> _boxToKnots(gsMatrix<T> const & boxes);

};

#ifdef GISMO_WITH_PYBIND11

    /**
     * @brief Initializes the Python wrapper for the class: gsTensorBSplineBasis
     */
    template <short_t d>
    void pybind11_init_gsTensorBSplineBasis(pybind11::module &m);

    /**
     * @brief Initializes the Python wrapper for the factory constructor of gsTensorBSplineBasis
     */
    void pybind11_init_gsTensorBSplineBasis_factory(pybind11::module &m);


#endif // GISMO_WITH_PYBIND11

} // namespace gismo


// *****************************************************************
#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsTensorBSplineBasis.hpp)
/*
#else
#ifdef gsTensorBSplineBasis_EXPORT
#include GISMO_HPP_HEADER(gsTensorBSplineBasis.hpp)
#undef  EXTERN_CLASS_TEMPLATE
#define EXTERN_CLASS_TEMPLATE CLASS_TEMPLATE_INST
#endif
namespace gismo
{
EXTERN_CLASS_TEMPLATE gsTensorBSplineBasis<2,real_t>;
EXTERN_CLASS_TEMPLATE gsTensorBSplineBasis<3,real_t>;
EXTERN_CLASS_TEMPLATE gsTensorBSplineBasis<4,real_t>;
}
*/
#endif
// *****************************************************************
