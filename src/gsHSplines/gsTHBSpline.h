/** @file gsTHBSpline.h

    @brief Provides declaration of THBSplineBasis class.

    This file is part of the G+Smo library.
    
    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): G. Kiss, A. Mantzaflaris, J. Speh
*/

#pragma once

#include <gsCore/gsLinearAlgebra.h>
#include <gsHSplines/gsTHBSplineBasis.h>
#include <gsCore/gsForwardDeclarations.h>

namespace gismo
{

/** \brief
    A truncated hierarchical B-Spline function, in \em d dimensions.

    This is the geometry type associated with gsTHBSplineBasis.

    R^d -> R

    \tparam T is the coefficient type

    \ingroup geometry
    \ingroup HSplines
*/

template<short_t d, class T, bool Trunc>
class gsTHBSpline : public gsGeoTraits<d,T>::GeometryBase
{
public:
    typedef gsTHBSplineBasis<d,T,Trunc> Basis;

    typedef typename Basis::tensorBasis tensorBasis;

    typedef typename gsGeoTraits<d,T>::GeometryBase Base;

    /// Shared pointer for gsTHBSpline
    typedef memory::shared_ptr< gsTHBSpline > Ptr;

    /// Unique pointer for gsTHBSpline
    typedef memory::unique_ptr< gsTHBSpline > uPtr;

    typedef typename
    util::conditional<d==1, gsConstantFunction<T>, gsTHBSpline<static_cast<short_t>(d-1),T>
                      >::type BoundaryGeometryType;

    typedef typename gsTHBSplineBasis<d,T,Trunc>::BoundaryBasisType BoundaryBasisType;

public:

    /// Default empty constructor
    gsTHBSpline() { }

    /// Construct THB-Spline by basis functions and coefficient matrix
    gsTHBSpline( const Basis & basis, const gsMatrix<T> & coefs ) :
    Base( basis, coefs ) 
    { }

    /// Construct THB-Spline by basis functions and coefficient matrix
    gsTHBSpline( const Basis& basis, gsMatrix<T> & coefs ) :
        Base( basis, coefs )
    { }

    /// Construct B-Spline from a Tensor B-Spline
    explicit gsTHBSpline( const gsTensorBSpline<d,T> & tbsp )
    {
        this->m_basis = new Basis( tbsp.basis() );
        this->m_coefs = tbsp.coefs();
    }

    GISMO_CLONE_FUNCTION(gsTHBSpline)

    GISMO_BASIS_ACCESSORS

public:


// ************************************************
//  Other member functions
// ************************************************
public:
    /** \brief Return the list of B-spline patches to represent a THB-spline geometry

    \param[out] b1 bottom left corners of the box (vector of indices with respect to the gsCompactKnotVector of the highest possible level)
    \param[out] b2 top right corners of the box (vector of indices with respect to the gsCompactKnotVector of the highest possible level)
    \param[out] level levels of the boxes (level[i]: level of the i-th box,)
    */
    void getBsplinePatches(gsMatrix<index_t>& b1, gsMatrix<index_t>& b2, gsVector<index_t>& level) const;
    //\param[out] bpatches list of B-spline patches associated with the boxes
    //void getBsplinePatches(gsMatrix<index_t>& b1, gsMatrix<index_t>& b2, gsVector<index_t>& level, std::vector< gsTensorBSpline<2> > & bpatches) const;

    /// Refines the whole domain to the finest level present in the mesh. Returns the refined geometry as result.
    // void convertToBSpline( gsTensorBSpline<d,T,gsCompactKnotVector<T> >& result );

    /// Refines the whole domain to the finest level present in the mesh. Returns the refined geometry as result.
    void convertToBSpline( gsTensorBSpline<d,T>& result );

    /// Increase multiplicity of knot-value \a knotValue in level \a lvl and direction \a dir by \a mult
    void increaseMultiplicity(index_t lvl, int dir, T knotValue, int mult = 1);


// private:

    ///get B-spline control points on a given box of a certain level by refining eveywhere
    // void getBsplinePatchGlobal(gsVector<index_t> b1, gsVector<index_t> b2, unsigned l, gsTensorBSpline<2> geo) const;
    
    ///function for getBsplinePatchGlobal
    // void globalRefinement(int level)const;
    
    ///initialization of cmatrix
    // void initialize_cmatrix(int col, int c_level) const;

    ///convert the coefficient matrix mat in the given direction to a column of the control points matrix
    // void return_cp_1D(const gsMatrix<T> & mat, int direction, gsMatrix<T>& cp)const;

public:

    /// Elevates the degree by \a i in direction \a dir (all directions
    /// if \a dir = -1). The geometry is reproduced exactly, because the
    /// elevated space contains the old one. The coefficients come from the
    /// hierarchical quasi-interpolant (Speleers & Manni, Numer. Math. 132
    /// (2016) 155-184) for THB bases; HB bases use the level-by-level scheme
    /// of gsQuasiInterpolate::levelwiseHB_impl. Cost O(n (p+1)^{3d}) for n
    /// functions of the elevated degree p: per function a (p+1)^d local
    /// evaluation and a dense LU solve. The operator is local; for HB the
    /// levels are processed in sequence.
    void degreeElevate(short_t const i = 1, short_t const dir = -1) override;

    /// Reduces the degree by \a i in direction \a dir (all directions
    /// if \a dir = -1). The result is the quasi-interpolant of the
    /// geometry in the lower-degree space, an approximation.
    void degreeReduce(short_t const i = 1, short_t const dir = -1) override;

    /// Increases the degree by \a i in direction \a dir (all directions
    /// if \a dir = -1), raising the smoothness with it. Because of the
    /// raised smoothness the new space in general does not contain the old
    /// geometry, so the result is a quasi-interpolant of it; it is exact
    /// only when the geometry already has the higher smoothness.
    void degreeIncrease(short_t const i = 1, short_t const dir = -1) override;

    /// Decreases the degree by \a i in direction \a dir (all directions
    /// if \a dir = -1). The result is the quasi-interpolant of the
    /// geometry in the lower-degree space, an approximation.
    void degreeDecrease(short_t const i = 1, short_t const dir = -1) override;

    /// Constructs an isoparametric slice of this THBSpline by fixing
    /// \a par in direction \a dir_fixed. The resulting THBSpline has
    /// one less dimension and is given back in \a result. For d>1 the
    /// slice is the quasi-interpolant of the restricted geometry.
    void slice(index_t dir_fixed,T par,BoundaryGeometryType & result) const;

}; // class gsTHBSpline

#ifdef GISMO_WITH_PYBIND11

  /**
   * @brief Initializes the Python wrapper for the class: gsTHBSpline
   */
  template <short_t d, bool Trunc>
  void pybind11_init_gsTHBSpline(pybind11::module &m);

    /**
     * @brief Initializes the Python wrapper for factory constructors of gsTHBSpline and gsHBSpline
     */
    void pybind11_init_gsTHBSpline_factory(pybind11::module &m);

#endif // GISMO_WITH_PYBIND11

} // namespace gismo


#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsTHBSpline.hpp)
#endif
