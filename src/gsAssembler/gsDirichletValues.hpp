/** @file gsDirichletValues.hpp

    @brief Definitions of the quasi-interpolation of Dirichlet values.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris, H.M. Verhelst
*/

#pragma once

#include <gsCore/gsGeometrySlice.h>
#include <gsCore/gsComposedFunction.h>
#include <gsUtils/gsQuasiInterpolate.h>
#include <gsHSplines/gsTHBSplineBasis.h>

namespace gismo {

namespace internal {

template<class T>
bool dirichletQuasiInterpolationSupported(const gsBasis<T> & basis)
{
    const gsBasis<T> & src = basis.source();
    return dynamic_cast<const gsTensorBSplineBasis<1,T>*>(&src)      ||
           dynamic_cast<const gsTensorBSplineBasis<2,T>*>(&src)      ||
           dynamic_cast<const gsTensorBSplineBasis<3,T>*>(&src)      ||
           dynamic_cast<const gsTensorBSplineBasis<4,T>*>(&src)      ||
           dynamic_cast<const gsTHBSplineBasis<1,T,true>*>(&src)     ||
           dynamic_cast<const gsTHBSplineBasis<2,T,true>*>(&src)     ||
           dynamic_cast<const gsTHBSplineBasis<3,T,true>*>(&src);
}

template<class T>
void ensureDirichletQuasiInterpolationSupported(const gsBasis<T> & basis, const index_t patch)
{
    GISMO_ENSURE(dirichletQuasiInterpolationSupported(basis),
                 "Dirichlet quasi-interpolation is not implemented for the basis of patch "
                 << patch << " (supported: tensor-product B-spline, NURBS, THB and rational THB of dimension 1, 2 or 3). "
                 "Use `dirichlet::l2Projection` instead.");
}

template<class T>
void ensureDirichletGeoMap(const gsBoundaryConditions<T> & bc)
{
    GISMO_ENSURE(bc.hasGeoMap(), "gsDirichletValues: a Dirichlet condition given in "
                 "physical coordinates needs the geometry map, but the boundary "
                 "conditions carry none; call bc.setGeoMap(...).");
}

template<class T>
void dirichletSideQuasiInterpolation(const gsBasis<T> & basis,
                                     const boxSide side,
                                     const gsFunction<T> & fun,
                                     const gsFunction<T> * geo,
                                     gsMatrix<T> & coefs)
{
    // gsQuasiInterpolate::localIntpl runs an OpenMP parallel loop, where an exception terminates the process: all checks come first.
    GISMO_ENSURE(dirichletQuasiInterpolationSupported(basis),
                 "Dirichlet quasi-interpolation is not implemented for this basis (supported: tensor-product B-spline, NURBS, THB and rational THB of dimension 1, 2 or 3). Use `dirichlet::l2Projection` instead.");
    const short_t d = basis.domainDim();
    if ( nullptr == geo )
    {
        GISMO_ENSURE(fun.domainDim() == d, "Parametric Dirichlet function has domain dimension "
                     << fun.domainDim() << ", but the patch has parametric dimension " << d << ".");
    }
    else
    {
        GISMO_ENSURE(geo->domainDim() == d, "Geometry map has domain dimension "
                     << geo->domainDim() << ", but the patch has parametric dimension " << d << ".");
        GISMO_ENSURE(fun.domainDim() == geo->targetDim(), "Dirichlet function has domain dimension "
                     << fun.domainDim() << ", but the geometry map has target dimension "
                     << geo->targetDim() << ".");
    }

    if ( 1 == d )
    {
        // End-point rule, see the doxygen above.
        const gsMatrix<index_t> bnd = basis.boundary(side);
        GISMO_ENSURE(1 == bnd.size(), "Boundary of side " << side << " of a 1-D patch has "
                     << bnd.size() << " functions, but exactly one is expected.");
        gsMatrix<T> pt(1,1);
        pt(0,0) = basis.support()(0, side.parameter() ? 1 : 0);
        // The end function of an open knot vector is 1 at the end point up to round-off
        const T endPointTol = (T)1000 * std::numeric_limits<T>::epsilon();
        GISMO_ENSURE(math::abs(basis.evalSingle(bnd(0,0), pt)(0,0) - (T)1) <= endPointTol,
                     "Dirichlet values on a 1-D patch need an open (clamped) knot vector: the end "
                     "function is not 1 at the end point.");
        coefs = (nullptr == geo ? fun.eval(pt) : fun.eval(geo->eval(pt))).transpose();   // 1 x targetDim
        return;
    }

    const index_t dir = side.direction();
    const T par = basis.support()(dir, side.parameter() ? 1 : 0);
    typename gsBasis<T>::uPtr h = basis.boundaryBasis(side);
    GISMO_ENSURE(basis.boundary(side).size() == h->size(),
                 "Boundary basis of side " << side << " has " << h->size()
                 << " functions, but the patch has " << basis.boundary(side).size() << " on it.");

    // Non-owning: onSide and data only point to fun, geo and each other, all alive here.
    const gsGeometrySlice<T> onSide(nullptr == geo ? &fun : geo, dir, par);
    if ( nullptr == geo )
        gsQuasiInterpolate<T>::localIntpl(*h, onSide, coefs);
    else
    {
        const gsComposedFunction<T> data(&onSide, &fun);
        gsQuasiInterpolate<T>::localIntpl(*h, data, coefs);
    }
}

template<class T>
void dirichletSideQuasiInterpolationDofs(const expr::gsFeSpace<T> & u,
                                         const gsBoundaryConditions<T> & bc,
                                         const boundary_condition<T> & cond,
                                         gsMatrix<T> & fixedDofs)
{
    const index_t k = cond.patch();
    const gsBasis<T> & basis = u.source().basis(k);
    const index_t com = cond.unkComponent();
    const gsMatrix<index_t> boundary = basis.boundary(cond.side());

    if ( cond.isHomogeneous() )
    {
        for (index_t r = 0; r!=u.dim(); ++r)
        {
            if (com!=-1 && r!=com) continue;
            for (index_t l=0; l!= boundary.size(); ++l)
                fixedDofs.at( u.mapper().bindex(boundary.at(l), k, r) ) = 0;
        }
        return;
    }

    // Data of patch k as documented at dirichlet::values.
    const index_t nPc = cond.function()->nPieces();
    GISMO_ENSURE(1 == nPc || k < nPc, "Dirichlet data has " << nPc
                 << " pieces, but patch " << k << " was requested.");
    const gsFunctionSet<T> & data = cond.function()->piece(1 == nPc ? 0 : k);
    const gsFunction<T> * fun = dynamic_cast<const gsFunction<T>*>( &data );
    GISMO_ENSURE(nullptr != fun, "Dirichlet data on patch " << k << " is not a gsFunction.");

    GISMO_ENSURE(fun->targetDim() == (-1==com ? u.dim() : 1),
                 "Dirichlet function has target dimension " << fun->targetDim()
                 << ", but " << (-1==com ? u.dim() : 1) << " is expected.");

    const gsFunction<T> * geo = nullptr;
    if ( !cond.parametric() )
    {
        ensureDirichletGeoMap(bc);
        geo = dynamic_cast<const gsFunction<T>*>( &bc.geoMap().piece(k) );
        GISMO_ENSURE(nullptr != geo, "The geometry map of patch " << k << " is not a gsFunction.");
    }

    gsMatrix<T> coefs;
    dirichletSideQuasiInterpolation(basis, cond.side(), *fun, geo, coefs);

    for (index_t r = 0; r!=u.dim(); ++r)
    {
        if (com!=-1 && r!=com) continue;
        const index_t cc = (-1==com ? r : 0);
        for (index_t l=0; l!= boundary.size(); ++l)
            fixedDofs.at( u.mapper().bindex(boundary.at(l), k, r) ) = coefs(l, cc);
    }
}

} // namespace internal

template<class T>
void gsDirichletValuesByQuasiInterpolation(const expr::gsFeSpace<T> & u,
                                           const gsBoundaryConditions<T> & bc)
{
    gsMatrix<T> & fixedDofs = const_cast<expr::gsFeSpace<T>&>(u).fixedPart();
    fixedDofs.setZero(u.mapper().boundarySize(), 1 );

    typedef gsBoundaryConditions<T> bcList;
    for ( typename bcList::const_iterator it =  bc.begin("Dirichlet");
          it != bc.end("Dirichlet") ; ++it )
    {
        if( it->unknown()!=u.id() || it->isHomogeneous() ) continue;
        internal::ensureDirichletQuasiInterpolationSupported(u.source().basis(it->patch()), it->patch());
    }

    for ( typename bcList::const_iterator it =  bc.begin("Dirichlet");
          it != bc.end("Dirichlet") ; ++it )
    {
        if( it->unknown()!=u.id() ) continue;
        internal::dirichletSideQuasiInterpolationDofs(u, bc, *it, fixedDofs);
    }
}

} // namespace gismo
