/** @file gsBarrierCore.h

    @brief This software facilitates the creation of analysis-suitable
    parameterizations from given boundary representations. Serving as a
    reference implementation, it embodies the methods and concepts detailed
    in Ye Ji's doctoral research. Here, optimization-based (barrier, penalty)
    methods and PDE-based methods are provided. Please refer to the
    implementation for the relevant references.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): Ye Ji, H.M. Verhelst
*/

#pragma once


#include <gsUtils/gsStopwatch.h>
#include <gsCore/gsLinearAlgebra.h>
#include <gsCore/gsBasis.h>

#include <gsExpressions/gsExprHelper.h>
#include <gsAssembler/gsExprEvaluator.h>
#include <gsAssembler/gsExprAssembler.h>
#include <gsSolver/gsGMRes.h>
#include <iomanip>
#include <limits>
#include <sstream>
#include <gsSolver/gsConjugateGradient.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#include <gsNurbs/gsBSplineBasis.h>
#include <gsNurbs/gsTensorBSplineBasis.h>


#ifdef gsHLBFGS_ENABLED
#include <gsHLBFGS/gsHLBFGS.h>
#endif


namespace gismo {
/**
 * \brief Computes a patch parametrization given a set of boundary geometries.
 * Parametrization is not guaranteed to be non-singular. Works for planar surfaces and volumes.
 *
 * \tparam d domain dimension
 * \tparam T Coefficient type
 * \ingroup Modeling
 */

/// Convert the free control points of a multi-patch into a vector
template<typename T = real_t>
gsVector<T> convertMultiPatchToFreeVector(const gsMultiPatch<T> &mp,
                                          const gsDofMapper &mapper) {
  gsVector<T> freeVec(mapper.freeSize());

  for (size_t iptch = 0; iptch != mp.nPatches(); iptch++) {
    for (index_t idim = 0; idim != mp.targetDim(); idim++) {
      for (size_t idof = 0; idof != mapper.patchSize(iptch, idim); idof++)
        // if it is possible to just loop over the free index
        // since this function is called very often during optimization
        if (mapper.is_free(idof, iptch, idim)) {
          index_t idx = mapper.index(idof, iptch, idim);
          freeVec(idx) = mp.patch(iptch).coefs()(idof, idim);
        }
    }
  }
  return freeVec;
}

/// Convert free control points from a vector into a multi-patch
template<typename T = real_t>
void convertFreeVectorToMultiPatch(const gsVector<T> &gsFreeVec,
                                   const gsDofMapper &mapper,
                                   gsMultiPatch<T> &mp) {
  for (size_t iptch = 0; iptch != mp.nPatches(); iptch++) {
    for (index_t idim = 0; idim != mp.targetDim(); idim++) {
      for (size_t idof = 0; idof != mapper.patchSize(iptch, idim); idof++)
        // if it is possible to just loop over the free index
        // since this function is called very often during optimization
        if (mapper.is_free(idof, iptch, idim)) {
          index_t idx = mapper.index(idof, iptch, idim);
          mp.patch(iptch).coefs()(idof, idim) = gsFreeVec(idx);
        }
    }
  }
}

/// helper function to set optimizer options
#ifdef gsHLBFGS_ENABLED
template<typename T>
void setOptimizerOptions(gsHLBFGS<T> &optimizer, const gsOptionList &options) {
  optimizer.options().setInt("MaxIterations",
                             options.askInt("qi_MaxIterations", 1e4));
  optimizer.options().setReal("MinGradLen",
                              options.askReal("qi_MinGradientLength", 1e-4));
  optimizer.options().setReal("MinStepLen",
                              options.askReal("qi_MinStepLength", 1e-4));
  optimizer.options().setInt("Verbose", options.askInt("Verbose", 0));
}
#endif

/// helper function to verbose log
inline void verboseLog(const std::string &message, const index_t &verbose) {
  if (verbose > 0) { gsInfo << message << "\n"; }
}

template<short_t d, typename T> class gsRegularizedStage;

/// gsBarrierCore
template<short_t d, typename T= real_t>
class gsBarrierCore
{
  friend class gsRegularizedStage<d, T>;

 private:
  typedef typename gsExprAssembler<T>::geometryMap geometryMap;
  typedef typename gsExprAssembler<T>::space space;
  typedef typename gsExprAssembler<T>::solution solution;

 public:
  /// Values of the option PDE.LinearSolver: linear solvers of the regularized
  /// PDE-based method and of the H2 stage of volumes
  struct LinearSolver {
    enum { Automatic = 0, Direct = 1, Iterative = 2 };
  };

  /// Values of the option PDE.Preconditioner: preconditioner of GMRES (and of
  /// CG in the energy minimization: NodalAMG, incomplete Cholesky for
  /// BlockGaussSeidelLU)
  struct Preconditioner {
    enum { Automatic = 0, BlockGaussSeidelLU = 1, NodalAMG = 2,
           BlockGaussSeidelAMG = 3 };
  };

  /// Values of the option PDE.EnergyForm (see garanzhaEnergyDerivatives)
  struct EnergyForm {
    enum { Conformal = 0, InverseDirichlet = 1 };
  };

  /// Values of the option PDE.EnergyHessian (see garanzhaEnergyDerivatives)
  struct EnergyHessian {
    enum { Automatic = -1, GaussNewton = 0, Exact = 1, ProjectedNewton = 2 };
  };

  /// Values of the option PDE.H1Form
  struct H1Form {
    enum { Original = 0, WeakLaplace = 1 };
  };

  /// construct analysis-suitable parameterization
  static gsMultiPatch<T> compute(const gsMultiPatch<T> &mp,
                                 const gsDofMapper &mapper,
                                 const gsOptionList &options);

  /// Compute the area of the computational domain
  static T computeArea(const gsMultiPatch<T> &mp);

  /// Default options
  static gsOptionList defaultOptions();

  /// Default options of the (regularized) PDE-based method, without the
  /// prefix of their group: defaultOptions() holds them as PDE.<name>
  static gsOptionList defaultPDEOptions();

  /// \a options completed by the default values of the options PDE.<name>
  /// that it does not contain
  static gsOptionList withPDEDefaults(const gsOptionList &options);

  /// Coordinate component of every free unknown (blocks of the block
  /// Gauss-Seidel preconditioner)
  static std::vector<index_t> componentOfDofs(const gsMultiPatch<T> &mp,
                                              const gsDofMapper &mapper);

  /// Control point (node) of every free unknown: the free unknowns of one
  /// control point, also of one shared by several patches, get the same
  /// node number (numbers 0, 1, ...; for the algebraic multigrid method)
  static std::vector<index_t> nodeOfDofs(const gsMultiPatch<T> &mp,
                                         const gsDofMapper &mapper);

  /// True if some free unknown belongs to more than one patch (free
  /// interfaces)
  static bool couplesPatches(const gsMultiPatch<T> &mp,
                             const gsDofMapper &mapper);

  /// Copy of \a mp whose parameter domains are rescaled so that the
  /// parametric length of every patch edge is the mean physical length of
  /// its chord: the edges connected through interfaces and opposite patch
  /// edges. Adjacent patches then have equal parametric lengths along their
  /// interfaces and the parametric lengths follow the physical ones. Only
  /// the knot vectors of tensor-product B-spline patches change.
  static gsMultiPatch<T> chordScaled(const gsMultiPatch<T> &mp);

 private:
  /// Barrier function-based method
  static gsMultiPatch<T> computeBarrierPatch(const gsMultiPatch<T> &mp,
                                             const gsDofMapper &mapper,
                                             const gsOptionList &options);

  /// Penalty function-based method (1)
  static gsMultiPatch<T> computePenaltyPatch(const gsMultiPatch<T> &mp,
                                             const gsDofMapper &mapper,
                                             const gsOptionList &options);

  /// Penalty function-based method (2)
  static gsMultiPatch<T> computePenaltyPatch2(const gsMultiPatch<T> &mp,
                                              const gsDofMapper &mapper,
                                              const gsOptionList &options);

  /// PDE-based methods, including H2 and H1
  static gsMultiPatch<T> computePDEPatch(const gsMultiPatch<T> &mp,
                                         const gsDofMapper &mapper,
                                         const gsOptionList &options);

  /// variational harmonic method
  static gsMultiPatch<T> computeVHPatch(const gsMultiPatch<T> &mp,
                                        const gsDofMapper &mapper,
                                        const gsOptionList &options);

  /// PDE-based method with free interfaces: chord-scaled parameter domains
  /// and minimization of the regularized energy (see PDE.FreeInterfaceEnergy)
  static gsMultiPatch<T> computePDEPatchFreeInterfaces(const gsMultiPatch<T> &mp,
                                                       const gsDofMapper &mapper,
                                                       const gsOptionList &options);

  /// PDE-based method, original planar implementation (PDE.Garanzha = 0):
  /// H2 discretization, then planarH1Stage
  static gsMultiPatch<T> computePDEPatchPlanar(const gsMultiPatch<T> &mp,
                                               const gsDofMapper &mapper,
                                               const gsOptionList &options);

  /// Original (unregularized) planar H1 discretization, from \a x
  static gsVector<T> planarH1Stage(const gsMultiPatch<T> &mp,
                                   const gsDofMapper &mapper,
                                   const gsVector<T> &x,
                                   const gsOptionList &options);

  /// PDE-based method, dimension-independent implementation (used for
  /// volumes, and for planar domains with Garanzha's regularization): H2
  /// discretization of the elliptic grid generation equations (element-wise
  /// assembly), followed by computeRegularizedH1()
  static gsMultiPatch<T> computePDEPatchGeneric(const gsMultiPatch<T> &mp,
                                                const gsDofMapper &mapper,
                                                const gsOptionList &options);

  /**
   * @brief Robust second stage of the PDE-based method (planar domains and
   * volumes), based on Garanzha's regularization
   * chi(D,eps) = (D + sqrt(D^2 + eps^2))/2 of the Jacobian determinant D.
   *
   * 1. If the given parameterization is folded, it is untangled by minimizing
   *    the regularized Winslow functional int |J|^2 / chi(det J, eps)^(2/d).
   * 2. The H1 discretization is solved with 1/det J replaced by
   *    1/chi(det J, eps), using steps that keep the parameterization unfolded.
   *
   * @param[in]  mp       Multipatch (already scaled to the unit box)
   * @param[in]  mapper   DoF mapper of the free control points
   * @param[in]  x        Free control points to start from (H2 solution)
   * @param[in]  options  Options
   *
   * @return     The free control points of the result
   */
  static gsVector<T> computeRegularizedH1(const gsMultiPatch<T> &mp,
                                          const gsDofMapper &mapper,
                                          gsVector<T> x,
                                          const gsOptionList &options);

  /// One pass of computeRegularizedH1(): untangling (if needed) and the
  /// regularized H1 stage, with \a extraNodes additional Gauss-Lobatto
  /// nodes per direction in the elements (see gsRegularizedPDEAssembler).
  /// If \a negatives is given, it receives the number of check points with
  /// det(J) <= 0 of every element of the result.
  static gsVector<T> regularizedStage(const gsMultiPatch<T> &mp,
                                      const gsDofMapper &mapper,
                                      gsVector<T> x,
                                      const gsOptionList &options,
                                      const std::vector<index_t> &extraNodes,
                                      std::vector<index_t> *negatives);

  /// Value of preAAParam::linearSolver for GMRES in the H2 or H1 stage
  /// (option PDE.Preconditioner)
  static int gmresPreconditioner(const gsOptionList &options, bool h2Stage);

  /// Use iterative linear solvers for a problem with this many unknowns?
  static bool useIterativeSolver(const index_t numDofs,
                                 const gsOptionList &options);

 protected:
  /**
   * @brief      Computes the area of a multipatch representing a full domain
   *
   * @param[in]  mp    Multipatch with interior
   *
   * @return     The area.
   */
  static T computeAreaInterior(const gsMultiPatch<T> &mp);

  /**
   * @brief      Computes the area of a multipatch representing boundary curves
   *
   * @param[in]  mp    Boundary curves
   *
   * @return     The area.
   */
  static T computeAreaBoundary(const gsMultiPatch<T> &mp);

 private:
  static void foldoverElimination(const gsMultiPatch<T> &mp,
                                  const gsDofMapper &mapper,
                                  gsVector<T> &initialGuessVector,
                                  const T &scaledArea,
                                  const gsOptionList &options);

  static void qualityImprovement(const gsMultiPatch<T> &mp,
                                 const gsDofMapper &mapper,
                                 gsVector<T> &initialGuessVector,
                                 const T &scaledArea,
                                 const gsOptionList &options);
};

#ifdef gsHLBFGS_ENABLED
template<short_t d, typename T = real_t>
class gsObjFoldoverFree : public gsOptProblem<T> {

 private:
  typedef typename gsExprAssembler<T>::geometryMap geometryMap;
  typedef typename gsExprAssembler<T>::space space;
  typedef typename gsExprAssembler<T>::solution solution;

 public:
  gsObjFoldoverFree(const gsMultiPatch<T> &patches, gsDofMapper mapper);

  /// Evaluates the objective function at the given point u.
  T evalObj(const gsAsConstVector<T> &u) const override;

  /// Computes the gradient of the objective function at the given point u
  // and stores it in result.
  void gradObj_into(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const override;

  void setDelta(const T &delta) { m_eps = delta; };

  /// Returns the options list for the class instance.
  gsOptionList options() { return m_options; }

  /// Sets the default options for the class instance.
  void defaultOptions();

  /// Adds the given options to the class instance's options.
  void addOptions(const gsOptionList &options);

  /// Applies the current options to the class instance.
  void applyOptions(const gsOptionList &options);

 protected:
  mutable gsMultiPatch<T> m_mp;
  const gsDofMapper m_mapper;
  const gsMultiBasis<T> m_mb;

  mutable gsExprEvaluator<T> m_evaluator;
  mutable gsExprAssembler<T> m_assembler;

  gsOptionList m_options;

  T m_eps = T (1e-2);
};

template<short_t d, typename T>
class gsObjQualityImprovePt : public gsOptProblem<T> {
 private:
  typedef typename gsExprAssembler<T>::geometryMap geometryMap;
  typedef typename gsExprAssembler<T>::space space;
  typedef typename gsExprAssembler<T>::solution solution;

 public:
  gsObjQualityImprovePt(const gsMultiPatch<T> &patches, gsDofMapper mapper);

  /// Evaluates the objective function at the given point u.
  T evalObj(const gsAsConstVector<T> &u) const override;

  /// Computes the gradient of the objective function at the given point u
  // and stores it in result.
  void gradObj_into(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const override;

  /// Returns the options list for the class instance.
  gsOptionList options() { return m_options; }

  /// Sets the default options for the class instance.
  void defaultOptions();

  /// Adds the given options to the class instance's options.
  void addOptions(const gsOptionList &options);

  /// Applies the current options to the class instance.
  void applyOptions(const gsOptionList &options);

 private:
  template<short_t _d>
  typename std::enable_if<_d == 2, T>::type
  evalObj_impl(const gsAsConstVector<T> &u) const;

  template<short_t _d>
  typename std::enable_if<_d == 3, T>::type
  evalObj_impl(const gsAsConstVector<T> &u) const;

  template<short_t _d>
  typename std::enable_if<_d != 2 && _d != 3, T>::type
  evalObj_impl(const gsAsConstVector<T> &u) const {
    GISMO_ERROR("The dimension of target domain should be 2 or 3.");
  }

  template<short_t _d>
  typename std::enable_if<_d == 2, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d == 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d != 2 && _d != 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const {
    GISMO_ERROR("The dimension of target domain should be 2 or 3.");
  }

 protected:
  mutable gsMultiPatch<T> m_mp;
  const gsDofMapper m_mapper;
  const gsMultiBasis<T> m_mb;

  mutable gsExprEvaluator<T> m_evaluator;
  mutable gsExprAssembler<T> m_assembler;

  gsOptionList m_options;

  T m_lambda1 = 1.0, m_lambda2 = 1.0;
};

template<short_t d, typename T>
class gsObjVHPt : public gsOptProblem<T> {
 private:
  typedef typename gsExprAssembler<T>::geometryMap geometryMap;
  typedef typename gsExprAssembler<T>::space space;
  typedef typename gsExprAssembler<T>::solution solution;

 public:
  gsObjVHPt(const gsMultiPatch<T> &patches,
            gsDofMapper mapper);

  T evalObj(const gsAsConstVector<T> &u) const GISMO_FINAL;

  void gradObj2_into(const gsAsConstVector<T> &u,
                     gsAsVector<T> &result) const;

  gsOptionList &options() { return m_options; }

  void setEps(T tol) { m_eps = tol; }

  void defaultOptions();

  void addOptions(const gsOptionList &options);

  void applyOptions(const gsOptionList &options);

 private:
  template<short_t _d>
  typename std::enable_if<_d == 2, T>::type
  evalObj_impl(const gsAsConstVector<T> &u) const;

  template<short_t _d>
  typename std::enable_if<_d == 3, T>::type
  evalObj_impl(const gsAsConstVector<T> &u) const;

  template<short_t _d>
  typename std::enable_if<_d != 2 && _d != 3, T>::type
  evalObj_impl(
      const gsAsConstVector<T> &u) const {GISMO_NO_IMPLEMENTATION; }

  template<short_t _d>
  typename std::enable_if<_d == 2, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d == 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d != 2 && _d != 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const {GISMO_NO_IMPLEMENTATION; }

 protected:
  mutable gsMultiPatch<T> m_mp;
  const gsDofMapper m_mapper;
  const gsMultiBasis<T> m_mb;

  mutable gsExprEvaluator<T> m_evaluator;
  mutable gsExprAssembler<T> m_assembler;

  gsOptionList m_options;

  T m_lambda1, m_lambda2, m_eps = 4e-4; // 4e-4
};

template<short_t d, typename T>
class gsObjPenaltyPt : public gsOptProblem<T> {
 private:
  typedef typename gsExprAssembler<T>::geometryMap geometryMap;
  typedef typename gsExprAssembler<T>::space space;
  typedef typename gsExprAssembler<T>::solution solution;

 public:
  gsObjPenaltyPt(const gsMultiPatch<T> &patches,
                 gsDofMapper mapper);

  T evalObj(const gsAsConstVector<T> &u) const GISMO_FINAL;

  void gradObj_into(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const GISMO_FINAL;

  gsOptionList &options() { return m_options; }

  void setEps(T tol) { m_eps = tol; }

  void defaultOptions();

  void addOptions(const gsOptionList &options);

  void applyOptions(const gsOptionList &options);

 private:

  template<short_t _d>
  typename std::enable_if<_d == 2, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d == 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d != 2 && _d != 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const {GISMO_NO_IMPLEMENTATION; }

 protected:
  mutable gsMultiPatch<T> m_mp;
  const gsDofMapper m_mapper;
  const gsMultiBasis<T> m_mb;

  mutable gsExprEvaluator<T> m_evaluator;
  mutable gsExprAssembler<T> m_assembler;

  gsOptionList m_options;

  T m_lambda1, m_lambda2, m_eps = 1e-4; // 4e-4
};

template<short_t d, typename T>
class gsObjPenaltyPt2 : public gsOptProblem<T> {
 private:
  typedef typename gsExprAssembler<T>::geometryMap geometryMap;
  typedef typename gsExprAssembler<T>::space space;
  typedef typename gsExprAssembler<T>::solution solution;

 public:
  gsObjPenaltyPt2(const gsMultiPatch<T> &patches,
                  gsDofMapper mapper);

  T evalObj(const gsAsConstVector<T> &u) const GISMO_FINAL;

  void gradObj_into(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  void setEps(T tol) { m_eps = tol; }

  gsOptionList &options() { return m_options; }

  void defaultOptions();

  void addOptions(const gsOptionList &options);

  void applyOptions(const gsOptionList &options);

 private:
  template<short_t _d>
  typename std::enable_if<_d == 2, T>::type
  evalObj_impl(const gsAsConstVector<T> &u) const;

  template<short_t _d>
  typename std::enable_if<_d == 3, T>::type
  evalObj_impl(const gsAsConstVector<T> &u) const;

  template<short_t _d>
  typename std::enable_if<_d != 2 && _d != 3, T>::type
  evalObj_impl(
      const gsAsConstVector<T> &u) const {GISMO_NO_IMPLEMENTATION; }

  template<short_t _d>
  typename std::enable_if<_d == 2, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d == 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const;

  template<short_t _d>
  typename std::enable_if<_d != 2 && _d != 3, T>::type
  gradObj_into_impl(const gsAsConstVector<T> &u,
                    gsAsVector<T> &result) const {GISMO_NO_IMPLEMENTATION; }

 protected:
  mutable gsMultiPatch<T> m_mp;
  const gsDofMapper m_mapper;
  const gsMultiBasis<T> m_mb;

  mutable gsExprEvaluator<T> m_evaluator;
  mutable gsExprAssembler<T> m_assembler;

  gsOptionList m_options;

  T m_lambda1 = 1.0, m_lambda2 = 1.0, m_eps = 1e-3;
};
#endif

///
/// Parameters to control the preconditioned Anderson Acceleration algorithm
///
template <typename Scalar = real_t>
class preAAParam {
 public:
  ///
  /// Depth: The number of previous iterates used for Andreson Acceleration.
  /// Typically in application @ref m is small, say <= 10.
  /// There is usually little advantage in large @ref m.
  /// The default value is \c 5.
  /// Large values result in excessive computing time.
  ///
  index_t m;
  ///
  /// Absolute tolerance for convergence test.
  /// This parameter determines the absolute accuracy \f$\epsilon_{abs}\f$
  /// with which the solution is to be found. A minimization terminates when
  /// \f$||F|| < \epsilon_{abs}\f$, where \f$||\cdot||\f$ denotes the
  /// Euclidean (L2) norm. The default value is \c 1e-5.
  ///
  Scalar epsilon;
  ///
  /// Relative tolerance for convergence test.
  /// This parameter determines the relative accuracy \f$\epsilon_{rel}\f$
  /// with which the solution is to be found. A minimization terminates when
  /// \f$||F|| < \max\{\epsilon_{abs}, \epsilon_{rel}||x||\}\f$,
  /// where \f$||\cdot||\f$ denotes the Euclidean (L2) norm.
  /// The default value is \c 1e-5.
  ///
  Scalar epsilon_rel;
  ///
  /// The maximum number of iterations.
  /// The iteration process is terminated when the iteration count exceeds
  /// this parameter. Setting this parameter to zero continues an iteration
  /// process until a convergence or error. The default value is \c 0.
  ///
  index_t max_iterations;
  ///
  /// The step to update the preconditioner.
  /// update the preconditioner every updatePreconditionerStep step
  ///
  index_t updatePreconditionerStep;
  ///
  ///
  /// Use preconditioning or not?
  ///
  bool usePreconditioning;
  ///
  /// Linear solver for the preconditioner: 0: sparse LU (default),
  /// 1: GMRES with a block Gauss-Seidel preconditioner (blocks given by
  /// @ref blocks, solved by sparse LU), 2: GMRES with the algebraic
  /// multigrid preconditioner NodalAMG (nodes given by @ref nodes, components
  /// by @ref blocks), 3: GMRES with block Gauss-Seidel whose diagonal blocks
  /// are approximated by NodalAMG. If GMRES does not converge within
  /// @ref innerMaxIterations, sparse LU is used for the rest of the solve.
  ///
  index_t linearSolver;
  /// Values of @ref linearSolver
  enum { SparseLU = 0, BlockGaussSeidelLU = 1, NodalAMG = 2,
         BlockGaussSeidelAMG = 3 };
  ///
  /// Relative tolerance of the iterative linear solver
  ///
  Scalar innerTolerance;
  ///
  /// Max. number of iterations of the iterative linear solver per solve
  ///
  index_t innerMaxIterations;
  ///
  /// A solution of the iterative linear solver is accepted if its true
  /// relative residual is below this bound (gismo's GMRES is left
  /// preconditioned, so its own criterion refers to the preconditioned
  /// residual). The fixed point of the iteration does not depend on the
  /// accuracy of the linear solves, only its convergence speed does.
  ///
  Scalar innerAcceptance;
  ///
  /// Block (e.g. coordinate component) of each unknown, for linearSolver
  /// 1, 2 and 3
  ///
  std::vector<index_t> blocks;
  ///
  /// Node (control point) of each unknown, for linearSolver 2
  ///
  std::vector<index_t> nodes;
  ///
  /// Safeguard against divergence (0: off): if the residual norm exceeds
  /// safeguardFactor times the smallest one so far, the iteration returns to
  /// the iterate with the smallest residual and restarts there with a fresh
  /// preconditioner and a halved (damped) plain step. The damping is relaxed
  /// again whenever the residual reaches a new minimum.
  ///
  Scalar safeguardFactor;

 public:
  ///
  /// Constructor for preAA parameters.
  /// Default values for parameters will be set when the object is created.
  ///
  preAAParam() {
    // clang-format off
    m = 5;
    epsilon = Scalar(1e-5);
    epsilon_rel = Scalar(1e-5);
    max_iterations = 100;
    updatePreconditionerStep = 10;
    usePreconditioning = false;
    linearSolver = SparseLU;
    innerTolerance = Scalar(1e-8);
    innerAcceptance = Scalar(1e-4);
    innerMaxIterations = 100;
    safeguardFactor = 0;
    // clang-format on
  }

  ///
  /// Checking the validity of preconditioned AA parameters.
  /// An `std::invalid_argument` exception will be thrown if some parameter
  /// is invalid.
  ///
  inline void check_param() const 
  {
    GISMO_ENSURE(m >= 0, "'m' must be non-negative");
    GISMO_ENSURE(epsilon >= 0, "'epsilon' must be non-negative");
    GISMO_ENSURE(epsilon_rel >= 0, "'epsilon_rel' must be non-negative");
    GISMO_ENSURE(max_iterations >= 0, "'max_iterations' must be non-negative");
  }
};

namespace preAApp {

/// @brief Algebraic multigrid preconditioner for systems whose unknowns
/// are grouped in nodes (here: the coordinates of one control point).
///
/// Aggregation-based AMG: the nodes are aggregated on the graph of strong
/// couplings between nodes (Frobenius norms of the node blocks), the
/// prolongation interpolates each component by a constant on every aggregate
/// (unsmoothed by default; optionally smoothed by one damped block Jacobi
/// step), the coarse matrices are Galerkin products R A P with R = P^T, and
/// the smoother is the nodal block Gauss-Seidel method (forward before,
/// backward after the coarse grid correction), which inverts the coupling of
/// all components of a node exactly. Unlike a partition of the unknowns by
/// coordinate component, nodal blocks are invariant under rotations of the
/// physical coordinates. One cycle is applied per call; meant as a
/// preconditioner of GMRES. The matrix need not be symmetric.
///
/// Cost, for n unknowns, nnz nonzeros and node blocks of size b: set-up
/// O(nnz) per level for the aggregation and O(n b^2) for the inverses of
/// the diagonal blocks, plus the sparse products R A P and the dense LU of
/// the coarsest level (at most 4 coarseSize unknowns). The coarsening stops
/// unless an aggregation reduces the nodes by at least 10%, so the levels
/// shrink geometrically and the total is a multiple of the finest level
/// given by operatorComplexity(). One cycle costs O(nnz) per level and sweep.
template<typename Scalar = real_t>
class NodalAMG : public gsLinearOperator<Scalar> {
 public:
  /// Row-major sparse matrix (the smoother traverses rows)
  typedef gsEigen::SparseMatrix<Scalar, gsEigen::RowMajor, index_t> RowMatrix;
  /// Column vector
  typedef gsEigen::Matrix<Scalar, gsEigen::Dynamic, 1> Vector;
  /// Dense matrix (node blocks, coarsest level)
  typedef gsEigen::Matrix<Scalar, gsEigen::Dynamic, gsEigen::Dynamic> Dense;

  /// Parameters of the method
  struct Settings {
    /// Strength threshold: node J is strongly coupled to node I if
    /// |A_IJ| > theta * sqrt(|A_II| |A_JJ|) (Frobenius norms of the blocks)
    Scalar theta = Scalar(0.08);
    /// Block Gauss-Seidel sweeps before / after the coarse grid correction
    index_t preSweeps = 2, postSweeps = 2;
    /// The coarsening stops at this many unknowns (dense LU below)
    index_t coarseSize = 400;
    /// Maximal number of levels
    index_t maxLevels = 10;
    /// Smooth the prolongation (smoothed aggregation)
    bool smoothProlongation = false;
  };

  /// Parameters of the method (before compute())
  Settings &settings() { return m_settings; }
  /// Parameters of the method
  const Settings &settings() const { return m_settings; }

  /// Empty preconditioner: call setNodes() and compute() before use
  NodalAMG() {}

  /// Sets the node and the component of every unknown (the unknowns of one
  /// node should have different components)
  void setNodes(const std::vector<index_t> &nodes,
                const std::vector<index_t> &components);

  /// Builds the hierarchy for the matrix \a mat
  template<typename MatType>
  NodalAMG &compute(const MatType &mat);

  /// NumericalIssue if a diagonal block or the coarsest matrix is singular
  gsEigen::ComputationInfo info() const { return m_info; }

  /// Number of levels of the hierarchy
  index_t numLevels() const { return m_levels.size(); }

  /// Sum of the nonzeros of all levels relative to the finest level
  Scalar operatorComplexity() const;

  /// gsLinearOperator interface: one cycle with zero initial guess
  /// (after compute())
  void apply(const gsMatrix<Scalar> &input, gsMatrix<Scalar> &x) const;
  /// Number of unknowns
  index_t rows() const { return m_perm.size(); }
  /// Number of unknowns
  index_t cols() const { return m_perm.size(); }

 private:
  struct Level {
    RowMatrix A, P, R;
    /// unknowns of node I: nodePtr[I], ..., nodePtr[I+1]-1
    std::vector<index_t> nodePtr;
    /// component of every unknown
    std::vector<index_t> comp;
    /// inverses of the diagonal node blocks (row-major, packed)
    std::vector<Scalar> dinv;
    std::vector<index_t> dinvPtr;
  };

  /// Inverts the diagonal node blocks (diagonal inverse for singular blocks)
  bool blockDiagonalInverse(Level &L) const;

  /// Greedy aggregation of the nodes on the (symmetrized) graph of strong
  /// couplings; returns the number of aggregates
  index_t aggregate(const Level &L, std::vector<index_t> &agg) const;

  /// Prolongation: every component is interpolated by a constant on each
  /// aggregate (columns normalized); \a C receives the nodes and components
  /// of the coarse level
  RowMatrix prolongation(const Level &L, const std::vector<index_t> &agg,
                         const index_t numAgg, Level &C) const;

  /// One sweep of the nodal block Gauss-Seidel method
  void smooth(const Level &L, const Vector &b, Vector &x, const bool forward) const;

  /// V-cycle on level l with zero initial guess
  void cycle(const size_t l, const Vector &b, Vector &x) const;

  std::vector<index_t> m_perm, m_inv, m_nodePtr0, m_comp0;
  Settings m_settings;
  std::vector<Level> m_levels;
  gsEigen::PartialPivLU<Dense> m_coarseLU;
  bool m_coarseDirect = true;
  gsEigen::ComputationInfo m_info = gsEigen::Success;
};

/// @brief Block Gauss-Seidel preconditioner: the block lower triangle of a
/// matrix, for a given partition of the unknowns into blocks (e.g.
/// coordinate components), applied by forward block substitution. The
/// diagonal blocks are solved by sparse LU factorizations or, if
/// \a amgBlocks, approximated by one cycle of the algebraic multigrid method
/// NodalAMG (scalar nodes), which is much cheaper to set up for large 3D
/// problems.
///
/// Cost: the set-up of the sparse LU factorizations of the diagonal blocks
/// grows superlinearly with the block size (fill-in; for volumes the
/// dominating cost), that of the AMG blocks is O(nnz) (see NodalAMG). An
/// application costs one solve per diagonal block plus one product with the
/// strictly lower block triangle.
template<typename Scalar = real_t>
class BlockGaussSeidel : public gsLinearOperator<Scalar> {
 public:
  /// Column-major sparse matrix (blocks)
  typedef gsEigen::SparseMatrix<Scalar, 0, index_t> SparseMatrix;

  /// \a amgBlocks: approximate the diagonal blocks by NodalAMG instead of
  /// solving them by sparse LU; call setBlocks() and compute() before use
  explicit BlockGaussSeidel(const bool amgBlocks = false)
      : m_amgBlocks(amgBlocks) {}

  /// Sets the block of every unknown (non-negative block ids)
  void setBlocks(const std::vector<index_t> &blocks);

  /// Parameters of the NodalAMG of the diagonal blocks (\a amgBlocks),
  /// to be set before compute()
  typename NodalAMG<Scalar>::Settings &amgSettings() { return m_amgSettings; }
  /// Parameters of the NodalAMG of the diagonal blocks
  const typename NodalAMG<Scalar>::Settings &amgSettings() const { return m_amgSettings; }

  /// Extracts the block lower triangle of \a mat and factorizes (or sets up
  /// the AMG of) its diagonal blocks
  template<typename MatType>
  BlockGaussSeidel &compute(const MatType &mat);

  /// Forward block substitution (after compute())
  template<typename Rhs>
  gsVector<Scalar> solve(const gsEigen::MatrixBase<Rhs> &rhs) const;

  /// Failure of a factorization of a diagonal block, if any
  gsEigen::ComputationInfo info() const { return m_info; }

  /// gsLinearOperator interface (for gismo's iterative solvers)
  void apply(const gsMatrix<Scalar> &input, gsMatrix<Scalar> &x) const;
  /// Number of unknowns
  index_t rows() const { return m_blockOf.size(); }
  /// Number of unknowns
  index_t cols() const { return m_blockOf.size(); }

 private:
  std::vector<index_t> m_blockOf, m_local;
  std::vector<std::vector<index_t> > m_members;
  std::vector<std::vector<SparseMatrix> > m_lower;
  std::vector<memory::shared_ptr<gsEigen::SparseLU<SparseMatrix> > > m_lu;
  std::vector<memory::shared_ptr<NodalAMG<Scalar> > > m_amg;
  typename NodalAMG<Scalar>::Settings m_amgSettings;
  bool m_amgBlocks;
  bool m_computed = false;
  gsEigen::ComputationInfo m_info = gsEigen::Success;
};

/// @brief Anderson acceleration solver and its (preconditioned) variants
///
/// \ingroup Solver
template<typename Scalar = real_t>
class AndersonAcceleration {
 public:
  typedef std::function<gsSparseMatrix<Scalar>(gsVector<Scalar> const &)> Jacobian_t;
  typedef std::function<gsVector<Scalar>(gsVector<Scalar> const &)> Residual_t;
  /// Step filter: given the current iterate and a proposed new iterate, it
  /// may shorten the step (by modifying the proposal in place). Returns false
  /// if no admissible step exists.
  typedef std::function<bool(gsVector<Scalar> const &, gsVector<Scalar> &)> StepFilter_t;

  /// Solver with the parameters \a param (checked)
  explicit AndersonAcceleration(const preAAParam<Scalar> &param) :
      m_param(param) {
    checkParam();
  }

  /// Performs the (preconditioned) Anderson acceleration iteration for the
  /// residual \a F from \a u0; \a Jacobian gives the preconditioner (if
  /// preAAParam::usePreconditioning). Returns the last iterate.
  const gsVector<Scalar> &compute(const gsVector<Scalar> &u0, const Residual_t &F,
                                  const Jacobian_t &Jacobian);

  /// Prints the parameters and the residual norm of every iteration (default)
  inline void enableIterationInfoPrinting() { m_printInfo = true; }
  /// Prints nothing
  inline void disableIterationInfoPrinting() { m_printInfo = false; }

  /// Sets a filter that is applied to every step (e.g. a line search)
  inline void setStepFilter(const StepFilter_t &filter) { m_stepFilter = filter; }

  /// True if the residual norm dropped below the tolerance
  inline bool converged() const { return m_currResidualNorm < m_param.epsilon; }

  /// True if the iteration stopped early: the step filter rejected all
  /// steps, or the divergence safeguard halved the damping below 1/1024
  inline bool stalled() const { return m_stalled; }

  /// Number of iterations performed
  inline index_t iterations() const { return m_iter; }

  /// Norm of the last evaluated residual
  inline Scalar residualNorm() const { return m_currResidualNorm; }

  /// Number of preconditioner (Jacobian) updates
  inline index_t preconditionerUpdates() const { return m_numPreconditionerUpdates; }

  /// Number of restarts after a rejected accelerated step
  inline index_t restarts() const { return m_numRestarts; }

  /// Wall time (s) spent in assembling and factorizing the preconditioner
  inline double preconditionerTime() const { return m_timePreconditioner; }

  /// Wall time (s) spent in evaluating the residual
  inline double residualTime() const { return m_timeResidual; }

  /// Wall time (s) spent in solving with the preconditioner
  inline double solveTime() const { return m_timeSolve; }

  /// Total number of iterations of the iterative linear solver (GMRES)
  inline index_t innerIterations() const { return m_numInnerIterations; }

  /// Number of fall-backs from the iterative linear solver to sparse LU
  inline index_t innerFallbacks() const { return m_numFallbacks; }

  /// Number of iterates rejected by the safeguard
  inline index_t rejections() const { return m_numRejections; }

 private:
  /// Resets the state and the statistics, allocates the history and sets up
  /// the preconditioner objects
  void initialize(const gsVector<Scalar> &u0);

  inline void checkParam() {
    m_param.check_param();
  }

  /// Prints the parameters
  void printSolverInfo();

  /// Moves to the proposed iterate, subject to the step filter (if any).
  /// Returns false if the proposal is rejected; the iterate is then unchanged.
  bool acceptStep(const gsVector<Scalar> &proposal);

  /// Iterations 1, 2, ...: Picard iteration if the depth m is 0, Anderson
  /// acceleration otherwise
  void startIteration(const Residual_t &F, const Jacobian_t &Jacobian);

  /// (Preconditioned) fixed point iteration x <- G(x)
  void performPicardIteration(const Residual_t &F, const Jacobian_t &Jacobian);

  /// Anderson acceleration with restarts (rejected steps) and the
  /// divergence safeguard
  void performAAIteration(const Residual_t &F, const Jacobian_t &Jacobian);

  /// update fixed point function
  void updateG(const Residual_t &F, const Jacobian_t &Jacobian);

  /// update fixed point function with preconditioning
  void updateGWithPreconditioning(const Residual_t &F,
                                  const Jacobian_t &Jacobian);

  /// update fixed point function without preconditioning
  void updateGWithoutPreconditioning(const Residual_t &F);

  /// Prints the residual norm of the current iteration
  void printIterationInfo();

  /// Completes the newest differences of F and G (scaled by |dF|)
  void updatePrevdFAndPrevdG();

  /// update the coefficients \f$ alpha_i \f$ by solving a Least-Square problem
  void updateAlpha();

  /// update the solution; returns false if the step filter rejects the step
  bool updateSolution();

  /// Moves to the next column of the history
  void updateColumnIndices();

  inline void trackIterationInfo() {
    if (m_trackResidualNorm) { m_residualList.push_back(m_currResidualNorm); }
  }

  // Linear solver for the Least-Square problem
  gsEigen::FullPivLU<gsMatrix<Scalar>> m_linearSolver;
  // Parameters
  const preAAParam<Scalar> m_param;
  index_t m_dim = -1;
  // Iteration
  index_t m_iter = 0;
  // Iterations since the last (re)start; equals m_iter if no restart occurred
  index_t m_sinceRestart = 0;
  index_t m_mk = 0;
  index_t m_columnIndex = 0;
  // Residual
  Scalar m_currResidualNorm = std::numeric_limits<Scalar>::infinity();
  // Solution
  gsVector<Scalar> m_solution;
  gsVector<Scalar> m_currentF;
  gsVector<Scalar> m_currentG;
  // Anderson extrapolation
  gsMatrix<Scalar> m_prevdG;
  gsMatrix<Scalar> m_prevdF;
  gsMatrix<Scalar> m_normalEquationMatrix;
  gsVector<Scalar> m_alpha;
  gsVector<Scalar> m_scaledF;
  // Preconditioning
  gsSparseMatrix<Scalar> m_preconditioner;
  gsEigen::SparseLU<gsSparseMatrix<Scalar>> m_linearSolverPreconditioning;
  memory::shared_ptr<BlockGaussSeidel<Scalar> > m_blockPreconditioner;
  memory::shared_ptr<NodalAMG<Scalar> > m_amgPreconditioner;
  memory::unique_ptr<gsGMRes<Scalar> > m_iterativeSolver;
  bool m_useLU = true;
  // the iterative solver failed once: sparse LU for the rest of the solve
  bool m_iterativeFailed = false;
  // Optional step filter (line search) and its status
  StepFilter_t m_stepFilter;
  bool m_stalled = false;
  // Statistics
  index_t m_numPreconditionerUpdates = 0;
  index_t m_numRestarts = 0;
  index_t m_numInnerIterations = 0;
  index_t m_numFallbacks = 0;
  // Safeguard
  index_t m_numRejections = 0;
  Scalar m_bestNorm = 0, m_damping = 1;
  gsVector<Scalar> m_bestSolution;
  double m_timePreconditioner = 0, m_timeResidual = 0, m_timeSolve = 0;
  // Print information
  bool m_printInfo = true;

  // track residual norm history
  bool m_trackResidualNorm = false;
  std::vector<Scalar> m_residualList;

  const Scalar EPSILON = 1e-14;
};

}

}// namespace gismo

#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsBarrierCore.hpp)
#endif
