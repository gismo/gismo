/** @file gsTensorBSplineBasis.hpp

    @brief Provides declaration of tensor-product B-spline basis class.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris
*/

#pragma once

#include <gsCore/gsTemplateTools.h>
#include <gsTensor/gsTensorTools.h>
#include <gsNurbs/gsTensorBSplineBasis.h>
#include <gsNurbs/gsKnotVector.h>
#include <gsNurbs/gsBoehm.h>

#include <set>

#include <gsIO/gsXml.h>
#include <gsIO/gsXmlGenericUtils.hpp>


namespace gismo
{

template<short_t d, class T>
gsTensorBSplineBasis<d,T>::gsTensorBSplineBasis(std::vector<typename gsTensorBSplineBasis<d,T>::Basis_t*> & bb )
: Base( castVectorPtr<gsBasis<T> >(bb).data() )
{
    GISMO_ASSERT( checkVectorPtrCast<Basis_t>(bb), "Invalid vector of basis pointers.");
    GISMO_ENSURE( d == bb.size(), "Wrong d in the constructor of gsTensorBSplineBasis." );
    bb.clear();
    // The base owns the components from here on; checking after bb.clear()
    // keeps the caller's vector free of pointers the base frees on a throw.
    (void)periodicDirection();
}

template<short_t d, class T>
gsTensorBSplineBasis<d,T>::gsTensorBSplineBasis(std::vector<gsBasis<T>*> & bb )
: Base(bb.data())
{
    GISMO_ENSURE( d == bb.size(), "Wrong d in the constructor of gsTensorBSplineBasis." );
    bb.clear();
    (void)periodicDirection();
}

template<short_t d, class T>
void gsTensorBSplineBasis<d,T>::
active_cwise(const gsMatrix<T> & u,
             gsVector<index_t,d>& low,
             gsVector<index_t,d>& upp ) const
{
    for (index_t j = 0; j < u.cols(); ++j)
    {
        for (short_t i = 0; i < d; ++i)
        {
            low[i] = component(i).firstActive( u(i,j) );
            upp[i] = low[i] + component(i).degree();
        }
    }
}

template<short_t d, class T>
void gsTensorBSplineBasis<d,T>::
refine_withTransfer(gsSparseMatrix<T,RowMajor> & transfer,
                    const std::vector< std::vector<T> >& refineKnots)
{
    GISMO_ASSERT( refineKnots.size() == d, "refineKnots vector has wrong size" );
    gsSparseMatrix<T,RowMajor> B[d];
    (void)periodicDirection(); // throws on two periodic directions

    // Refine a copy and obtain the univariate transfer matrices: a component
    // may refuse a knot, which must leave all of them unchanged.
    gsTensorBSplineBasis tmp(*this);
    for (short_t i = 0; i < d; ++i)
        tmp.component(i).refine_withTransfer( B[i], refineKnots[i] );

    tensorCombineTransferMatrices<d, T>( B, transfer );

    // Swapping the contents keeps references to the components valid
    for (short_t i = 0; i < d; ++i)
        this->component(i).swap( tmp.component(i) );
}

template<short_t d, class T>
void gsTensorBSplineBasis<d,T>::
refine_withCoefs(gsMatrix<T> & coefs,const std::vector< std::vector<T> >& refineKnots)
{
    GISMO_ASSERT( refineKnots.size() == d, "refineKnots vector has wrong size" );
    gsVector<unsigned> strides(d);

    // On copies: a direction may refuse a knot, which must leave the basis
    // and coefs unchanged.
    gsTensorBSplineBasis tmp(*this);
    gsMatrix<T> c(coefs);

    const int pd = periodicDirection();
    if (-1 != pd && refineKnots[pd].size()>0)
    {
        // Pad-and-fold transfer of the univariate basis (n' x n on reduced rows).
        gsVector<index_t,d> sz;
        tmp.size_cwise(sz);
        gsSparseMatrix<T,RowMajor> tr;
        tmp.component(pd).refine_withTransfer(tr, refineKnots[pd]);
        const index_t nc = c.cols();
        swapTensorDirection(0, pd, sz, c);
        c.resize(sz[0], nc * sz.template tail<static_cast<short_t>(d-1)>().prod());
        c = tr * c;
        sz[0] = c.rows();
        c.resize(sz.prod(), nc);
        swapTensorDirection(0, pd, sz, c);
    }

    for (unsigned i = 0; i < d; ++i)
    {
        if (static_cast<int>(i) != pd && refineKnots[i].size()>0)
        {
            for (short_t j = 0; j < d; ++j) // strides after the preceding refinements
                strides[j]=tmp.stride(j);
            gsTensorBoehmRefine(tmp.component(i).knots(), c, i, strides,
                                refineKnots[i].begin(), refineKnots[i].end(), true);
        }
    }

    // Swapping the contents keeps references to the components valid
    for (short_t i = 0; i < d; ++i)
        this->component(i).swap( tmp.component(i) );
    coefs.swap(c);
}


template<short_t d, class T>
std::vector<std::vector<T>> gsTensorBSplineBasis<d,T>::_boxToKnots(gsMatrix<T> const & boxes)
{
    std::vector<std::vector<T>> result(d);
    GISMO_ASSERT( boxes.rows() == this->dim() ,
                  "Number of rows of refinement boxes must equal dimension of parameter space.");
    GISMO_ASSERT( boxes.cols() % 2 == 0,
                  "Refinement boxes must have even number of columns.");

    const T tol = 0.000000001;

    // for each coordinate direction of the parameter domain:
    for( short_t di = 0; di < this->dim(); di++)
    {

        // for simplicity, get the corresponding knot vector.
        KnotVectorType kold_di = Self_t::component(di).knots();

        // vector of flags for refining knotspans
        std::vector<bool> flagInsertKt( kold_di.size(), false);

        // This is a very crude and unelegant test, but
        // conveniently straightforward to implement (and maybe to):
        // For each knot span, check if its midpoint is
        // contained in any of the refinement boxes.
        // If yes, set the corresponding flag to 1.
        for( size_t i=1; i < kold_di.size(); i++ ) // loop over spans
            if( kold_di[i]-kold_di[i-1] > tol)  // check for empty spans
            {
                const T midpt = (kold_di[i] + kold_di[i-1])/(T)(2); // midpoint of knot span
                // a periodic direction refines the spans of [a,b] only
                if ( kold_di.isPeriodic() &&
                     !( *kold_di.domainBegin() < midpt && midpt < *kold_di.domainEnd() ) )
                    continue;
                for( index_t j=0; j < boxes.cols(); j+=2 )        // loop over all boxes
                {
                    // if the box contains the midpoint, mark it
                    flagInsertKt[i] = boxes(di,j) < midpt && midpt < boxes(di,j+1);
                }
            }

        // now, with the flags set, loop over all knots spans and
        // insert midpoint in each knot span which is marked for refinement.
        for( size_t i=1; i < kold_di.size(); i++ )
            if( flagInsertKt[i] )
            {
                T midpt = (kold_di[i] + kold_di[i-1])/(T)(2);
                result[di].push_back(midpt);
                // Self_t::component(di).insertKnot( midpt );
            }
    } // for( int di )
    return result;
}

template<short_t d, class T>
void gsTensorBSplineBasis<d,T>::refine(gsMatrix<T> const & boxes, int)
{
    // Note: refExt parameter is ignored
    std::vector<std::vector<T>> knots = this->_boxToKnots(boxes);
    for( short_t di = 0; di < d; di++)
        for( size_t i=0; i < knots[di].size(); i++ )
            Self_t::component(di).insertKnot(knots[di][i]);

} // refine()


/*
 * NB:
 * This implementation assumes that the component bases implement the firstActive() / numActive() protocol.
 * In particular, their active basis functions must always be continuous intervals.
 * This is the case for all current component bases, so we only keep this version for now.
 * Above, commented out, is the generic version which is quite a bit slower.
 */
template<short_t d, class T>
void gsTensorBSplineBasis<d,T>::
active_into(const gsMatrix<T> & u, gsMatrix<index_t>& result) const
{
    GISMO_ASSERT( u.rows() == static_cast<index_t>(d), "Invalid point dimension: "<<u.rows()<<", expected "<< d);

    unsigned firstAct[d];
    gsVector<unsigned, d> v, size;

    // count active functions in each tensor direction
    unsigned numAct = 1;
    for (unsigned i = 0; i < d; ++i)
    {
        size[i] = component(i).numActive();
        numAct *= size[i];
    }

    result.resize( numAct, u.cols() );

    const int pd = periodicDirection();

    // Fill with active bases indices
    if (-1 == pd)
    {
        for (index_t j = 0; j < u.cols(); ++j)
        {
            // get the active basis indices for the component bases at u(:,j)
            for (short_t i = 0; i < d; ++i)
            {
                firstAct[i] = component(i).firstActive( u(i,j) );
            }

            // iterate over all tensor product active functions
            unsigned r = 0;
            v.setZero();
            do
            {
                index_t gidx = firstAct[d-1] + v(d-1);    //compute global index in the tensor product
                for ( short_t i=d-2; i>=0; --i )
                    gidx = gidx * this->size(i) + firstAct[i] + v(i);

                result(r, j) = gidx;
                ++r ;
            } while (nextLexicographic(v, size));
        }
        return;
    }

    // Periodic direction: fold the stretched index modulo n.
    const index_t npd = this->size(pd);
    for (index_t j = 0; j < u.cols(); ++j)
    {
        for (short_t i = 0; i < d; ++i)
            firstAct[i] = component(i).firstActive( u(i,j) );

        unsigned r = 0;
        v.setZero();
        do
        {
            index_t gidx = firstAct[d-1] + v(d-1);
            if (d-1 == pd) gidx %= npd;
            for ( short_t i=d-2; i>=0; --i )
            {
                index_t gi = firstAct[i] + v(i);
                if (i == pd) gi %= npd;
                gidx = gidx * this->size(i) + gi;
            }

            result(r, j) = gidx;
            ++r ;
        } while (nextLexicographic(v, size));
    }
}


template<short_t d, class T>
gsMatrix<index_t> gsTensorBSplineBasis<d,T>::allBoundary() const
{
    const int pd = periodicDirection();
    if (-1 == pd)
        return Base::allBoundary();

    gsMatrix<index_t> bd;
    std::set<index_t> bdofs;
    for (short_t k = 0; k != d; ++k)
    {
        if (k == pd) continue;
        bd = this->coefSlice(k, 0);
        for (index_t i = 0; i < bd.size(); ++i)
            bdofs.insert( bd(i) );

        bd = this->coefSlice(k, this->size(k) - 1);
        for (index_t i = 0; i < bd.size(); ++i)
            bdofs.insert( bd(i) );
    }
    return makeMatrix<index_t>(bdofs.begin(), static_cast<index_t>(bdofs.size()), 1 );
}

template<short_t d, class T>
gsMatrix<index_t> gsTensorBSplineBasis<d,T>::
boundaryOffset(boxSide const & s, index_t offset) const
{
    if (static_cast<int>(s.direction()) == periodicDirection())
        GISMO_ERROR("gsTensorBSplineBasis::boundaryOffset: the periodic direction has no boundary.");
    return Base::boundaryOffset(s, offset);
}

template<short_t d, class T>
void gsTensorBSplineBasis<d,T>::
matchWith(const boundaryInterface & bi, const gsBasis<T> & other,
          gsMatrix<index_t> & bndThis, gsMatrix<index_t> & bndOther, index_t offset) const
{
    Base::matchWith(bi, other, bndThis, bndOther, offset);

    const int pd = periodicDirection();
    if (-1 == pd || static_cast<int>(bi.first().direction()) == pd || bi.dirOrientation()[pd] ||
        bndThis.size() <= 1 || nullptr == dynamic_cast<const gsTensorBasis<d,T>*>(&other))
        return;

    // After the generic flip j -> n-1-j the slot that must hold function (m-1-j) mod n of the pd axis holds t = n-1-j,
    // and (m-1-j) mod n = (t+m) mod n since 0 <= t < n and 0 < m < n. The correction acts on the values of bndThis, so
    // it does not depend on the axis permutation applied by the generic code. Complexity O(d) per boundary function.
    const index_t n = this->component(pd).size();
    const index_t m = this->component(pd).numCrossingFunctions();
    for (index_t k = 0; k != bndThis.size(); ++k)
    {
        gsVector<index_t, d> t = this->tensorIndex(bndThis(k));
        t[pd] = (t[pd] + m) % n;
        bndThis(k) = this->index(t);
    }
}

template<short_t d, class T>
index_t gsTensorBSplineBasis<d,T>::functionAtCorner(boxCorner const & c) const
{
    if (isPeriodic())
        GISMO_ERROR("gsTensorBSplineBasis::functionAtCorner: a periodic basis has no corner functions.");
    return Base::functionAtCorner(c);
}


namespace internal
{

/// @brief Get a TensorBSplineBasis from XML data
template<short_t d, class T>
class gsXml< gsTensorBSplineBasis<d,T> >
{
private:
    gsXml() { }
    typedef gsTensorBSplineBasis<d,T> Object;
public:
    GSXML_COMMON_FUNCTIONS(Object);
    static std::string tag () { return "Basis"; }
    static std::string type () { return "TensorBSplineBasis"+to_string(d); }

    static Object * get (gsXmlNode * node)
    {
        if (d>1)
        {
            GISMO_ASSERT( ( !strcmp( node->name(),"Basis") )
                          &&  ( !strcmp(node->first_attribute("type")->value(),
                                        internal::gsXml<Object>::type().c_str() ) ),
                          "Something is wrong with the XML data: There should be a node with a "
                          <<internal::gsXml<Object>::type().c_str()<<" Basis.");
        }
        else
        {
            GISMO_ASSERT( ( !strcmp( node->name(),"Basis") )
                          &&  ( !strcmp(node->first_attribute("type")->value(),
                                        internal::gsXml<Object>::type().c_str())
                                ||  !strcmp(node->first_attribute("type")->value(), "BSplineBasis") ),
                          "Something is wrong with the XML data: There should be a node with a "
                          <<internal::gsXml<Object>::type().c_str()<<" Basis.");
        }

        return getTensorBasisFromXml<Object >( node );
    }

    static gsXmlNode * put (const Object & obj,
                            gsXmlTree & data )
    {
        return putTensorBasisToXml<Object >(obj,data);
    }
    GSXML_GET_INTO(Object);
};

} // internal

} // gismo

