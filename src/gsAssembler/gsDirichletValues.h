/** @file gsDirichletValues.h

    @brief The functions compute Dirichlet degrees of freedom using various methods.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris, H.M. Verhelst
*/

#pragma once

#include <gsUtils/gsPointGrid.h>
#include <gsCore/gsDofMapper.h>
#include <gsAssembler/gsAssemblerOptions.h>
#include <gsPde/gsBoundaryConditions.h>
#include <gsTensor/gsTensorBasis.h>

namespace gismo {

namespace expr
{
template<class T> class gsFeSpace;
};

namespace internal {

/// @brief Whether dirichlet::quasiInterpolation applies to \a basis.
///
/// - Tensor-product B-spline bases gsTensorBSplineBasis<d,T>, d = 1..4, and rational
///   bases over one (NURBS), through basis.source().
/// - Truncated hierarchical B-splines (THB) and rational THB of parametric dimension 1, 2 or 3,
///   through basis.source(). The boundary slice of a hierarchical basis goes through
///   gsHTree::getBoxesInLevelIndex, which supports only d = 2, 3; it is not needed for d = 1,
///   where a side is a point. With Q^l a local interpolant
///   reproducing the level-l tensor space and supported in one level-l element of
///   \f$\Omega^l\setminus\Omega^{l+1}\f$,
///   \f$Q(f)=\sum_l\sum_{i\in I_l}\lambda_{i,l}(f)\,T_{i,l}\f$ reproduces the
///   THB space (preservation of coefficients),
///   see H. Speleers, C. Manni, Numer. Math. 132 (2016) 155-184.
///
/// Non-truncated hierarchical (HB) bases, rational HB, mapped bases and any other
/// basis are excluded. The boundary basis is quasi-interpolated, and
/// every listed type has a boundaryBasis of a listed type.
/// On a one-dimensional patch dirichletSideQuasiInterpolation applies the end-point rule
/// and does not use the boundary basis.
template<class T>
bool dirichletQuasiInterpolationSupported(const gsBasis<T> & basis);

/// Throws unless dirichletQuasiInterpolationSupported(\a basis); \a patch names the patch in the message.
template<class T>
void ensureDirichletQuasiInterpolationSupported(const gsBasis<T> & basis, const index_t patch);

/// Throws unless \a bc carries a geometry map, needed by Dirichlet conditions in physical coordinates.
template<class T>
void ensureDirichletGeoMap(const gsBoundaryConditions<T> & bc);

/// @brief Coefficients of the quasi-interpolant of Dirichlet data on side
/// \a side of the basis \a basis, see dirichlet::quasiInterpolation.
///
/// The data on the side is \a fun (parametric condition, \a geo == nullptr) or
/// \a fun composed with the geometry map \a geo (condition in physical
/// coordinates).
///
/// End-point rule (parametric dimension d = 1), shared by dirichlet::interpolation and
/// dirichlet::quasiInterpolation: the side is an end point. With an open (clamped) knot
/// vector exactly one function is non-zero there, and it equals 1. Its coefficient is
/// therefore the data value at the end point: \a fun at the end point for a parametric
/// condition, \a fun at \a geo(end point) for a condition in physical coordinates.
/// A basis that is not open at the end point throws.
///
/// @param[out] coefs basis.boundary(side).size() x fun.targetDim(); row l is
/// the coefficient of the patch function basis.boundary(side)(l).
///
/// For d >= 2, \a fun (and \a geo) are evaluated concurrently inside the OpenMP loop
/// of gsQuasiInterpolate::localIntpl, so they must be thread-safe. The end-point rule
/// evaluates serially.
///
/// For d >= 2 the cost is O(n (p+1)^{3(d-1)}) for n side functions of degree p (one dense
/// (p+1)^{d-1} LU per function), OpenMP-parallel over the functions.
/// Evaluations of gsFunctionExpr data are serialized (named critical section
/// gsFunctionExpr_run in gsFunctionExpr::eval_into); the local solves still
/// run in parallel.
template<class T>
void dirichletSideQuasiInterpolation(const gsBasis<T> & basis,
                                     const boxSide side,
                                     const gsFunction<T> & fun,
                                     const gsFunction<T> * geo,
                                     gsMatrix<T> & coefs);

/// @brief Quasi-interpolation of the Dirichlet condition \a cond of \a u; writes the
/// entries of \a fixedDofs belonging to the dofs on cond.side(), see
/// dirichlet::quasiInterpolation.
/// A homogeneous condition is zero-filled before any basis-specific call, so only a
/// non-homogeneous one needs a basis that passed dirichletQuasiInterpolationSupported;
/// the caller checks that.
template<class T>
void dirichletSideQuasiInterpolationDofs(const expr::gsFeSpace<T> & u,
                                         const gsBoundaryConditions<T> & bc,
                                         const boundary_condition<T> & cond,
                                         gsMatrix<T> & fixedDofs);

} // namespace internal

/// @brief Computes the Dirichlet dofs of \a u (its fixedPart()) by the method
/// \a dir_values (a dirichlet::values) and applies the corner values of \a bc.
/// The data of a condition without a component must have target dimension u.dim(), that of a
/// condition on one component target dimension 1: dirichlet::interpolation and
/// dirichlet::quasiInterpolation raise an error otherwise (dirichlet::l2Projection checks it in
/// debug builds only).
/// \param sameElement asserts that each boundary quadrature batch lies in a single Bezier element of
/// the geometry map; passing false evaluates the map per point. Read from no option list.
/// Applies to the \c dirichlet::l2Projection branch only: \c dirichlet::interpolation and
/// \c dirichlet::quasiInterpolation do not evaluate the geometry map this way and ignore the argument.
template<class T>
void gsDirichletValues(
    const gsBoundaryConditions<T> & bc,
    const index_t dir_values,
    const expr::gsFeSpace<T> & u,
    const bool sameElement = true)
{
    if ( bc.container("Dirichlet").empty() && bc.cornerValues().empty()) return;

    const gsDofMapper & mapper = u.mapper();
    gsMatrix<T> & fixedDofs = const_cast<expr::gsFeSpace<T>&>(u).fixedPart();
    fixedDofs.setZero(u.mapper().boundarySize(), 1 );

    switch ( dir_values )
    {
    case dirichlet::homogeneous :
    case dirichlet::user :
        // If we have a homogeneous problem then fill with zeros
        break;
    case dirichlet::interpolation:
        gsDirichletValuesByTPInterpolation(u,bc);
        break;
    case dirichlet::quasiInterpolation:
        gsDirichletValuesByQuasiInterpolation(u,bc);
        break;
    case dirichlet::l2Projection:
        gsDirichletValuesByL2Projection(u, bc, sameElement);
        break;
    default:
        GISMO_ERROR("Something went wrong with Dirichlet values: "<< dir_values);
    }

     // Corner values -- todo
    for ( typename gsBoundaryConditions<T>::const_citerator it = bc.cornerBegin(); it != bc.cornerEnd(); ++it )
    {
        if(it->unknown!=-1 && it->unknown != u.id())
            continue;

        const int k = it->patch;
        const gsBasis<T> & basis = u.source().basis(k);
        const int i  = basis.functionAtCorner(it->corner);
        const index_t com = it->component;

        for (index_t r = 0; r!=u.dim(); ++r)
        {
            if (com!=-1 && r!=com) continue;
            const int ii = mapper.bindex( i , k, r );
            fixedDofs.at(ii) = it->value;
        }
    }
}

/// @brief Computes the Dirichlet dofs of \a u by interpolation at the anchors of the
/// boundary bases; the semantics are those of dirichlet::interpolation.
template<class T>
void gsDirichletValuesByTPInterpolation(const expr::gsFeSpace<T> & u,
                                        const gsBoundaryConditions<T> & bc)
{
    const index_t parDim = u.source().domainDim();

    std::vector< gsVector<T> > rr;
    gsMatrix<index_t> boundary;
    gsVector<T> b(1);
    gsMatrix<T> fpts, tmp;

    gsMatrix<T> & fixedDofs = const_cast<expr::gsFeSpace<T>&>(u).fixedPart();
    fixedDofs.setZero(u.mapper().boundarySize(), 1 );

    // Iterate over all patch-sides with Boundary conditions
    typedef gsBoundaryConditions<T> bcList;
    for ( typename bcList::const_iterator it =  bc.begin("Dirichlet");
          it != bc.end("Dirichlet") ; ++it )
    {
        if( it->unknown()!=u.id() ) continue;

        const index_t com = it->unkComponent();

        const int k = it->patch();
        const gsBasis<T> & basis = u.source().basis(k);

        // Get dofs on this boundary
        boundary = basis.boundary(it->side());

        // A homogeneous condition fills the side dofs with zeros, on any basis
        if ( it->isHomogeneous() )
        {
            for (index_t r = 0; r!=u.dim(); ++r)
            {
                if (com!=-1 && r!=com) continue;
                for (index_t i=0; i!= boundary.size(); ++i)
                    fixedDofs.at( u.mapper().bindex( boundary.at(i) , k, r ) ) = 0;
            }
            continue;
        }

        // A 1-D side is an end point: end-point rule of internal::dirichletSideQuasiInterpolation
        if ( 1 == basis.domainDim() )
        {
            internal::dirichletSideQuasiInterpolationDofs(u, bc, *it, fixedDofs);
            continue;
        }

        GISMO_ENSURE((dynamic_cast<const gsTensorBasis<1,T>*>(&basis.source()) ||
                      dynamic_cast<const gsTensorBasis<2,T>*>(&basis.source()) ||
                      dynamic_cast<const gsTensorBasis<3,T>*>(&basis.source()) ||
                      dynamic_cast<const gsTensorBasis<4,T>*>(&basis.source())   ),
                      "Dirichlet interpolation only implemented for tensor bases. Use `dirichlet::quasiInterpolation` (hierarchical bases) or `dirichlet::l2Projection` instead.");

        // Get the side information
        const int dir = it->side().direction( );
        const index_t param = (it->side().parameter() ? 1 : 0);

        // Get basis on the boundary
        typename gsBasis<T>::uPtr h = basis.boundaryBasis(it->side());

        // Data of patch k as documented at dirichlet::values.
        const index_t nPc = it->function()->nPieces();
        GISMO_ENSURE(1 == nPc || k < nPc, "Dirichlet data has " << nPc
                     << " pieces, but patch " << k << " was requested.");
        const gsFunctionSet<T> & data = it->function()->piece(1 == nPc ? 0 : k);

        for (index_t r = 0; r!=u.dim(); ++r)
        {
            if (com!=-1 && r!=com) continue;

            GISMO_ENSURE(data.targetDim() == (-1==com ? u.dim() : 1),
                         "Dirichlet function has target dimension " << data.targetDim()
                         << ", but " << (-1==com ? u.dim() : 1) << " is expected.");

            // Compute grid of points on the face ("face anchors")
            rr.clear();
            rr.reserve( parDim );

            for ( int i=0; i < parDim; ++i)
            {
                if ( i==dir )
                {
                    b[0] = ( basis.component(i).support() ) (0, param);
                    rr.push_back(b);
                }
                else
                {
                    rr.push_back( basis.component(i).anchors().transpose() );
                }
            }

            // Compute dirichlet values
            if ( it->parametric() )
                fpts = data.eval( gsPointGrid<T>( rr ) );
            else
            {
                internal::ensureDirichletGeoMap(bc);
                const gsFunctionSet<T> & gmap = bc.geoMap();
                fpts = data.eval(  gmap.piece(it->patch()).eval(  gsPointGrid<T>( rr ) )  );
            }

            // Interpolate dirichlet boundary
            typename gsGeometry<T>::uPtr geo = h->interpolateAtAnchors(fpts);
            const gsMatrix<T> & dVals = geo->coefs();

            // Save corresponding boundary dofs
            const index_t cc = (-1==com ? r : 0);
            for (index_t l=0; l!= boundary.size(); ++l)
            {
                const int ii = u.mapper().bindex( boundary.at(l) , k, r );
                fixedDofs.at(ii) = dVals(l, cc);
            }
        }
    }
}

/// @brief Computes the Dirichlet dofs of \a u (its fixedPart()) for dirichlet::quasiInterpolation.
///
/// Per Dirichlet side of \a u, the side data is quasi-interpolated in the boundary basis
/// (internal::dirichletSideQuasiInterpolation), see dirichlet::quasiInterpolation.
/// Throws if a non-homogeneous Dirichlet side of \a u lies on a patch with an unsupported basis
/// (use dirichlet::l2Projection); the support of all such patches is checked before any dof is
/// written. Homogeneous sides are set to zero on any basis.
template<class T>
void gsDirichletValuesByQuasiInterpolation(const expr::gsFeSpace<T> & u,
                                           const gsBoundaryConditions<T> & bc);

// Not called and used, todo
template<class T> void
gsDirichletValuesInterpolationTP(const expr::gsFeSpace<T> & u,
                                 const boundary_condition<T> & bc,
                                 gsMatrix<index_t> & boundary,
                                 gsMatrix<T> & values)
{
    const index_t parDim = u.source().domainDim();

    const gsFunctionSet<T> & gmap = bc.geoMap();
    std::vector< gsVector<T> > rr;

    gsVector<T> b(1);
    gsMatrix<T> fpts, tmp;

    gsMatrix<T> & fixedDofs = const_cast<expr::gsFeSpace<T>&>(u).fixedPart();

    if( bc.unknown()!=u.id() ) { boundary.clear(); values.clear(); return; }

    const int k = bc.patch();
    const gsBasis<T> & basis = u.source().basis(k);

    // Get dofs on this boundary
    boundary = basis.boundary(bc.side());

    // If the condition is homogeneous then fill with zeros
    if ( bc.isHomogeneous() )
    {
        const index_t com = bc.unkComponent();
        values.setZero(boundary.size(), (-1==com ? u.dim():1) );
        return;
    }

    // Get the side information
    int dir = bc.side().direction( );
    index_t param = (bc.side().parameter() ? 1 : 0);

    // Compute grid of points on the face ("face anchors")
    rr.clear();
    rr.reserve( parDim );

    for ( int i=0; i < parDim; ++i)
    {
        if ( i==dir )
        {
            b[0] = ( basis.component(i).support() ) (0, param);
            rr.push_back(b);
        }
        else
        {
            rr.push_back( basis.component(i).anchors().transpose() );
        }
    }

    // GISMO_ASSERT(bc.function()->targetDim() == u.dim(),
    //              "Given Dirichlet boundary function does not match problem dimension."
    //              <<bc.function()->targetDim()<<" != "<<u.dim()<<"\n");

    // Compute dirichlet values
    if ( bc.parametric() )
        fpts = bc.function()->eval( gsPointGrid<T>( rr ) );
    else
    {
        const gsFunctionSet<T> & gmap = bc.geoMap();
        fpts = bc.function()->eval(  gmap.piece(bc.patch()).eval(  gsPointGrid<T>( rr ) )  );
    }

    /*
      if ( fpts.rows() != u.dim() )
      {
      // assume scalar
      tmp.resize(u.dim(), fpts.cols());
      tmp.setZero();
      gsDebugVar(!dir);
      tmp.row(!dir) = (param ? 1 : -1) * fpts; // normal !
      fpts.swap(tmp);
      }
    */

    // Interpolate dirichlet boundary
    typename gsBasis<T>::uPtr h = basis.boundaryBasis(bc.side());
    typename gsGeometry<T>::uPtr geo = h->interpolateAtAnchors(fpts);
    values = give( geo->coefs() );
}


/// \param sameElement asserts that each boundary quadrature batch lies in a single Bezier element of
/// the geometry map; passing false evaluates the map per point. Read from no option list.
template<class T>
void gsDirichletValuesByL2Projection( const expr::gsFeSpace<T> & u,
                                      const gsBoundaryConditions<T> & bc,
                                      const bool sameElement = true)
{
    const gsDofMapper & mapper = u.mapper();
    gsMatrix<T> & fixedDofs = const_cast<expr::gsFeSpace<T>& >(u).fixedPart();

    // Set up matrix, right-hand-side and solution vector/matrix for
    // the L2-projection
    gsSparseEntries<T> projMatEntries;
    gsMatrix<T>        globProjRhs;
    globProjRhs.setZero(u.mapper().boundarySize(), 1 );

    // Temporaries
    gsVector<T> quWeights;
    gsMatrix<T> basisVals, rhsVals;
    gsMatrix<index_t> globIdxAct, globBasisAct;

    unsigned mapFlags = NEED_MEASURE;
    if (sameElement) mapFlags |= SAME_ELEMENT;
    gsMapData<T> md(mapFlags);

    // eltBdryFcts stores the row in basisVals/globIdxAct, i.e.,
    // something like a "element-wise index"
    std::vector<index_t> eltBdryFcts;

    //const gsMultiPatch<T> & mp = static_cast<const gsMultiPatch<T> &>(gmap);

    // Iterate over all patch-sides with Dirichlet-boundary conditions
    typedef gsBoundaryConditions<T> bcList;
    for (typename bcList::const_iterator iter = bc.begin("Dirichlet");
         iter != bc.end("Dirichlet"); ++iter)
    {
        const int unk = iter->unknown();
        if(unk != u.id()) continue;

        GISMO_ENSURE(bc.hasGeoMap(), "gsDirichletValuesByL2Projection: the boundary conditions "
                     "carry no geometry map, which the projection needs for the boundary "
                     "measure; call bc.setGeoMap(...).");
        const gsFunctionSet<T> & gmap = bc.geoMap();

        const index_t com = iter->unkComponent();
        const int patchIdx   = iter->patch();
        const gsBasis<T> & basis = u.source().basis(patchIdx);
        const gsFunction<T> & patch = gmap.function(patchIdx);

        // Set up quadrature to degree+1 Gauss points per direction,
        // all lying on iter->side() except from the direction which
        // is NOT along the element
        gsGaussRule<T> bdQuRule(basis, (T)1, 1, iter->side().direction());

        // Create the iterator along the given part boundary.
        typename gsBasis<T>::domainIter bdrIter    = basis.domain()->beginBdr(iter->side());
        typename gsBasis<T>::domainIter bdrIterEnd = basis.domain()->endBdr(iter->side());

        for (; bdrIter<bdrIterEnd; ++bdrIter)
        {
            bdQuRule.mapTo(bdrIter.lowerCorner(), bdrIter.upperCorner(),
                           md.points, quWeights);

            patch.computeMap(md);

            // Indices involved here:
            // --- Local index:
            // Index of the basis function/DOF on the patch.
            // Does not take into account any boundary or interface conditions.
            // --- Global Index:
            // Each DOF has a unique global index that runs over all patches.
            // This global index includes a re-ordering such that all eliminated
            // DOFs come at the end.
            // The global index also takes care of glued interface, i.e., corresponding
            // DOFs on different patches will have the same global index, if they are
            // glued together.
            // --- Boundary Index (actually, it's a "Dirichlet Boundary Index"):
            // The eliminated DOFs, which come last in the global indexing,
            // have their own numbering starting from zero.

            // Get the global indices (second line) of the local
            // active basis (first line) functions/DOFs:
            basis.active_into(md.points.col(0), globBasisAct);

            // Compute the basis function values because they don't
            // depend on the component
            basis.eval_into(md.points, basisVals);

            for (index_t r = 0; r!=u.dim(); ++r)
            {
                if (com!=-1 && r!=com) continue;

                mapper.localToGlobal(globBasisAct, patchIdx, globIdxAct,r);

                // Out of the active functions/DOFs on this element, collect all those
                // which correspond to a boundary DOF.
                // This is checked by calling mapper.is_boundary_index( global Index )

                // eltBdryFcts stores the row in basisVals/globIdxAct, i.e.,
                // something like a "element-wise index"
                eltBdryFcts.clear();
                eltBdryFcts.reserve(mapper.boundarySize());
                for (index_t i = 0; i < globIdxAct.rows(); i++)
                {
                    if (mapper.is_boundary_index(globIdxAct.at(i)))
                    {
                        eltBdryFcts.push_back(i);
                    }
                }

                // the values of the boundary condition are stored
                // to rhsVals. Here, "rhs" refers to the right-hand-side
                // of the L2-projection, not of the PDE.

                // if the component is not specified and the function evaluates
                // for all target dimensions simultaneous, rhsValues does not
                // need to be updated
                if ((com != -1) || (r == 0))
                {
                  // If the condition is homogeneous then fill with zeros
                  if (iter->isHomogeneous())
                  {
                    rhsVals.setZero((com==-1) ? u.dim() : 1, md.points.size());
                  }
                  else
                  {
                    if (iter->parametric())
                      rhsVals =
                          iter->function()->piece(patchIdx).eval(md.points);
                    else
                      rhsVals = iter->function()->piece(patchIdx).eval(
                          gmap.piece(patchIdx).eval(md.points));
                  }
                }

                GISMO_ASSERT((com!=-1) || rhsVals.rows() == u.dim(),
                    "If no component is specified for Dirichlet boundary, "
                    "target dimension must match field dimension.");
                GISMO_ASSERT((com==-1) || rhsVals.rows() == 1,
                    "If the component is specified for Dirichlet boundary, "
                    "then a scalar function is expected.");

                // Do the actual assembly:
                for (index_t k = 0; k < md.points.cols(); k++)
                {
                    const T weight_k = quWeights[k] * md.measure(k);

                    // Only run through the active boundary functions on the element:
                    for (size_t i0 = 0; i0 < eltBdryFcts.size(); i0++)
                    {
                        // Each active boundary function/DOF in eltBdryFcts has...
                        // ...the above-mentioned "element-wise index"
                        const index_t i = eltBdryFcts[i0];
                        // ...the boundary index.
                        const index_t ii = mapper.global_to_bindex(globIdxAct.at(i));

                        for (size_t j0 = 0; j0 < eltBdryFcts.size(); j0++)
                        {
                            const index_t j = eltBdryFcts[j0];
                            const index_t jj = mapper.global_to_bindex(globIdxAct.at(j));

                            // Use the "element-wise index" to get the needed
                            // function value.
                            // Use the boundary index to put the value in the proper
                            // place in the global projection matrix.
                            projMatEntries.add(ii, jj, weight_k * basisVals(i, k) * basisVals(j, k));
                        } // for j

                        globProjRhs.at(ii) += weight_k * basisVals(i, k) * rhsVals( (-1==com?r:0) ,k);
                        //globProjRhs.at(ii) += weight_k * basisVals(i, k) * rhsVals(r ,k);

                    } // for i
                } // for k
            }// for r
        } // bdrIter
    } // boundaryConditions-Iterator

    gsSparseMatrix<T> globProjMat(mapper.boundarySize(), mapper.boundarySize());
    globProjMat.setFrom(projMatEntries);
    globProjMat.makeCompressed();

    // Solve the linear system:
    // The position in the solution vector already corresponds to the
    // numbering by the boundary index. Hence, we can simply take them
    // for the values of the eliminated Dirichlet DOFs.
#ifdef GISMO_WITH_PARDISO
    typename gsSparseSolver<T>::PardisoLU solver;
#else
    typename gsSparseSolver<T>::CGDiagonal solver;
#endif
    fixedDofs = solver.compute(globProjMat).solve(globProjRhs);
} // computeDirichletDofsL2Proj



}; // namespace gismo

#include GISMO_HPP_HEADER(gsDirichletValues.hpp)
