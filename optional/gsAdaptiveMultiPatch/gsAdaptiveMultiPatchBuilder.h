/** @file gsAdaptiveMultiPatchBuilder.h

    @brief Provides generic routines for adaptive refinement.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): M. BAHARI
*/

#ifndef GS_ADAPTIVE_MULTIPATCH_BUILDER_H
#define GS_ADAPTIVE_MULTIPATCH_BUILDER_H

#include <gsCore/gsFunctionExpr.h>
#include <gsCore/gsMultiBasis.h>
#include <gsCore/gsMultiPatch.h>
#include <gsPde/gsBoundaryConditions.h>
#include <gsSolver/gsLinearOperator.h>

namespace gismo
{

class GISMO_EXPORT gsAdaptiveMultiPatchBuilder
{
public:

    /** @brief gsAdaptiveMultiPatchBuilder: Main constructor of the r-refinement class
    *
    * For multiple patches, all moving maps use the same normalized tensor
    * B-spline basis, taken from patch 0 after the requested refinement and
    * degree changes. This is separate from the input geometry and PDE bases.
    * The input topology must describe conforming interfaces whose trace bases
    * match in tangential degree and knot vector after applying the interface's
    * coordinate orientation (including supported permutations and reversals).
    * Nonmatching interfaces and T-junctions are outside the supported scope.
    * Shared 2D edges use the mean of the two density magnitudes in matching
    * edge coordinates.
    * The 3D moving solver also requires clamped, nonperiodic bases.
    *
    * @param mapping initial geometry mapping, with arbitrary finite parameter boxes
    * @param numRefine number of uniform refinement steps to perform on the basis before solving
    * @param maxIter maximum number of iterations for the Picard loop
    * @param IntensityMAE intensity of the density function for the Monge-Ampere problem
    * @param numReduce number of degree reduction steps to perform on the basis before solving
    * @param numElevate number of degree elevation steps for the moving mesh basis, used when numReduce is zero
    * @param exactGeo if true, boundaries are not adapted (only interfaces) and the MMPDE solver is used even for a single patch; collocation then restores the exact boundary control points
    */
    // Constructor for one patch compoosition mapping
    gsAdaptiveMultiPatchBuilder(const gsMultiPatch<> mapping,
                                index_t numRefine   = 0,
                                index_t maxIter     = 100,
                                real_t IntensityMAE = 9.0,
                                index_t numReduce   = 0,
                                index_t numElevate  = 0,
                                bool exactGeo       = false);

    // Optimal Monge-Ampere (or moving mesh) mapping [0,1]^d -> [0,1]^d.
    mutable gsMultiPatch<> MAmapping;

    // A_p : [0,1]^d -> the original parameter box of patch p.
    const gsMultiPatch<> & parameterConversion() const { return m_parameterConversion; }

    // F_p o A_p, represented exactly by reparameterizing a copy of the input.
    // Use this geometry with MAmapping for direct composition and evaluation.
    const gsMultiPatch<> & normalizedGeometry() const { return initial_mapping; }

    // ... containes error values over elements, which considered piecewise density function vector
    mutable gismo::gsMatrix<> errorVector;

    // m_maxIter: max iterations, in moving mesh we want to change max iteration since we start with adaptive mapping
    index_t m_maxIter;

    // m_mae: tolerance for the Picard loop in the moving mesh solver
    real_t tolMAE = 1e-8;

    // degees of freedom used in the computation
    int DoFs;
public:
    // Method to perform uniform refinement on the basis
    void uniformRefine(const index_t numRefine = 1);

    // Project f o F_p o A_p into the unit-domain moving mesh spline space.
    gsMultiPatch<> buildAnalyticDensity(const gsFunctionExpr<> &f) const;

    // Build a density on unit parameter boxes. Supply one flag per element of
    // Hbasis in patch order, and one basis per geometry patch.
    gsMultiPatch<> buildDensity(const gsMultiBasis<> Hbasis, const  std::vector<bool> elMarked, const index_t setRhogrid = 0, const  index_t setRhoZero = 0) const;

    //-----------------------------------------
    //  functions to build mapping from density
    //-----------------------------------------
    // Reuse MAmapping when available and perform at most m_maxIter Picard updates.
    // True means a candidate passed the numerical checks and was stored, even
    // if the updates stopped at m_maxIter without meeting tolMAE. The log reports
    // the stopping reason, final residual (if updated), and sampled Jacobian range.
    // On a failed Jacobian check or invalid Picard radicand, return false and
    // leave MAmapping unchanged. Positive samples do not certify invertibility.
    bool buildMultiPatch(const gsMultiPatch<> &density) const;

    /// True if the latest build accepted a map after reaching tolMAE.
    /// False before the first build, after rejection, and after zero updates.
    bool lastConverged() const { return m_lastConverged; }

    //---------------------------------------------------------------------------------
    //  functions to project the composition of Initial mapping and moving mesh mapping
    //---------------------------------------------------------------------------------
    // computes the projection of a composition and return a MultiPatch object :: Collocation
    gsMultiPatch<> buildColCompMultiPatch() const;

    // Minimize squared value error + gradientWeight * squared reference-gradient error.
    // Keep collocated boundary traces and enforce C0 continuity at matching interfaces.
    gsMultiPatch<> buildH1CompMultiPatch(const real_t gradientWeight = 1., const real_t quadValue = 2.) const;

    //----------------------------------------
    // Useful functions for moving mesh
    //----------------------------------------
    // ... assemble the mass matrix for a given basis in one dimension
    gsSparseMatrix<> assembleMass(const gsBasis<>& basis) const;

    // ... assemble the stiffness matrix for a given basis in one dimension
    gsSparseMatrix<> assembleStiffness(const gsBasis<>& basis) const;

    // ... apply dirichlet by elimination
    void eliminateDirichlet1D(const gsBoundaryConditions<>& bc, const gsOptionList& opt, gsSparseMatrix<> & result) const;

    // Project control points following normal direction at the boundaries for square domain for moving mesh mapping
    void setBoundaryControlPointsAlongNormal(gsMultiPatch<>& Psi) const;


    // Transfer a scalar density using the shared mapping/density basis.
    void assemble_rhsvector_2d(const gsBasis<>& basis,
                           const gsMatrix<>& vector_mp, const gsMatrix<>& vector_un,
                           gsMatrix<>& rhs) const;
    void assemble_rhsvector_3d(const gsBasis<>& basis,
                           const gsMatrix<>& vector_mp, const gsMatrix<>& vector_un,
                           gsMatrix<>& rhs) const;

private:
    void rebuildPoissonOperators();
    // Multipatch version of buildMultiPatch (one mapping of the unit square per patch)
    bool buildMultiPatchMMPDE(const gsMultiPatch<> &density) const;
    // Hierarchical 3D sweep: shared edges, shared faces, then volume interiors.
    bool buildMultiPatchMMPDE3D(const gsMultiPatch<> &density) const;

    gsMultiBasis<> m_basis;
    //... Identity mapping in square to itself
    gsMultiPatch<> identity_mp;
    gsMultiPatch<> m_parameterConversion;
    // The normalized input geometry F_p o A_p; coefficients and weights are preserved.
    gsMultiPatch<> initial_mapping;
    real_t m_IntensityMAE;
    bool m_exactGeo;
    mutable bool m_lastConverged = false;
    gsFunctionExpr<> neumann_id;
    gsBoundaryConditions<> bc_mae;
    gsLinearOperator<>::Ptr m_neumannPoisson, m_massInverse, m_dirichletPoisson;
public:
    // Composition bases on [0,1]^d.
    gsMultiBasis<> mapping_basis;
};

} // namespace gismo

#endif // GS_ADAPTIVE_MULTIPATCH_BUILDER_H
