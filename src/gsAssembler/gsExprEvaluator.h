/** @file gsExprEvaluator.h

    @brief Generic expressions evaluator

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris
*/

#pragma once

#include <gsIO/gsParaviewCollection.h>
#include <fstream>
#include <gsDomain/gsDomain.h>
#include <gsAssembler/gsQuadrature.h>
#include <gsExpressions/gsExprHelper.h>
#include <gsDomain/gsCompositeDomain.h>
#include <gsAssembler/gsRemapInterface.h>
#include <gsAssembler/gsCPPInterface.h>
//#include <gsIO/gsWriteParaview.h>

namespace gismo
{

/**
   \brief Generic evaluator of isogeometric expressions

   The expressions may be scalar ot vector-valued. Computed quatities
   can be global or element.wise.

   Note the following will not return correct result (return value is a reference):
   gsInfo << "Eval:"<< ev.eval(a) + ev.eval(b) <<"\n";
   Use the evaluator once at a time.

*/
template<class T>
class gsExprEvaluator
{
private:
    typename gsExprHelper<T>::Ptr m_exprdata;

private:
    std::vector<T> m_elWise;
    std::vector<T> m_points;
    index_t        m_pointDim;
    T              m_value;

    gsOptionList m_options;

public:
    typedef typename gsBoundaryConditions<T>::bcRefList   bcRefList;

    typedef std::vector< boundaryInterface > intContainer;
    typedef std::vector< patchSide > bContainer;

    typedef typename gsExprHelper<T>::element     element;
    typedef typename gsExprHelper<T>::geometryMap geometryMap;
    typedef typename gsExprHelper<T>::variable    variable;

    typedef typename gsFunction<T>::uPtr ifacemap;

    typedef typename gsQuadRule<T>::uPtr QuadratureRulePtr;

    /**
     * @brief Factory for an opt-in custom quadrature rule.
     *
     * Called with the subdomain of patch @a patch of the integration domain,
     * the evaluator options, the patch index, and @a fixedDirection: -1 for
     * volume integration, the fixed parametric direction for boundary and
     * interface integration. It is called once per patch (volume) -- once per
     * element if the switch SameQuadrature is set to false --, per
     * boundary side or per interface, and in compute_impl() once per OpenMP
     * thread, so it must return a fresh, non-null rule and, when OpenMP is
     * enabled, be safe to call concurrently. A rule whose mapTo() yields zero
     * nodes on an element makes the evaluator skip that element; overriding
     * gsQuadRule::mapTo() permits element-dependent rules. A skipped element
     * contributes nothing to value(), and its elementwise() entry is the
     * identity of the reduction: 0 for the integral, the largest representable
     * value for the minimum, the lowest representable value for the maximum.
     *
     * The factory is never used by integralSkeleton() or integralGhost():
     * face integrals always use a plain Gauss rule.
     */
    typedef std::function<QuadratureRulePtr(const gsDomain<T>  & domain,
                                             const gsOptionList & options,
                                             index_t              patch,
                                             short_t              fixedDirection)>
        QuadratureFactory;

private:
    QuadratureFactory m_quadratureFactory;

public:

    gsExprEvaluator() : m_exprdata(gsExprHelper<T>::make()),
    m_pointDim(0), m_options(defaultOptions()) { }

    gsExprEvaluator(typename gsExprHelper<T>::Ptr env)
    : m_exprdata(env), m_pointDim(0), m_value(-1), m_options(defaultOptions())
    { }

    //gsExprEvaluator(typename gsExprHelper<T> env)

    gsExprEvaluator(const gsExprAssembler<T> & o)
    : m_exprdata(o.exprData()), m_pointDim(0), m_options(o.options()) // use same exprData as o and copy options from o
    { }

    static gsOptionList defaultOptions()
    {
        gsOptionList opt;
        opt.addReal("quA", "Number of quadrature points: quA*deg + quB", 1.0  );
        opt.addInt ("quB", "Number of quadrature points: quA*deg + quB", 1    );
        opt.addInt ("numPoints", "Number of sampling points for plotting", 3000 );
        opt.addSwitch("elements", "Include the element mesh in plot (when applicable)", false);
        opt.addSwitch("flipSide", "Flip side of interface where evaluation is performed.", false);
        opt.addReal("faceShift", "Fraction of the perpendicular cell size by which face "
                    "quadrature points are moved into the neighbouring elements, in (0,1)", 1e-6);
        //opt.addSwitch("plot.cnet", "Include the control net in plot (when applicable)", false);
        return opt;
    }

    gsOptionList & options() {return m_options;}

    /// @brief Installs a custom quadrature-rule factory.
    ///
    /// Passing an empty factory restores the standard option-driven
    /// quadrature. The factory is invoked only when a new rule is needed, never
    /// in a quadrature-point loop.
    void setQuadratureFactory(QuadratureFactory factory)
    { m_quadratureFactory = give(factory); }

    /// @brief Restores the standard gsQuadrature/options-based rules.
    void clearQuadratureFactory()
    { m_quadratureFactory = QuadratureFactory(); }

    /// @brief Returns whether a custom quadrature factory is installed.
    bool hasCustomQuadrature() const
    { return static_cast<bool>(m_quadratureFactory); }

public:

    /// Returns the last computed value
    T value() const { return m_value; }

    /// The number of lastly computed values
    size_t nValues() const { return m_elWise.size(); }

    /// Returns an std::vector containing the last computed values per element.
    /// After integralElWise(), minElWise() or maxElWise() it is indexed by
    /// element id, and an element skipped for a zero-node quadrature rule holds
    /// the identity of the reduction: 0 for the integral, the largest
    /// representable value for the minimum, the lowest representable value for
    /// the maximum.
    const std::vector<T> & elementwise() const { return m_elWise; }

    /// Physical points of the last evalAtInterface() call, one per column
    gsAsConstMatrix<T> allPoints() const
    {
        return gsAsConstMatrix<T>(m_points, m_pointDim,
                                  m_pointDim ? static_cast<index_t>(m_points.size()) / m_pointDim : 0);
    }

    /// Returns a vector containing the last computed values per element.
    gsAsConstVector<T> allValues() const { return gsAsConstVector<T>(m_elWise); }

    /// Returns the last computed values per element, resized as a matrix
    gsAsConstMatrix<T> allValues(index_t nR, index_t nC) const
    { return gsAsConstMatrix<T>(m_elWise, nR, nC); }

    /// \brief Sets the domain of integration.
    /// \warning Must be called before any computation is requested
    void setIntegrationElements(const gsMultiBasis<T> & mesh)
    { m_exprdata->setDomain(mesh.domain()); } // @hverhelst TODO

    /// \brief Sets the domain of integration.
    /// \warning Must be called before any computation is requested
    void setIntegrationDomain(typename gsDomain<T>::Ptr domain)
    { m_exprdata->setDomain(give(domain)); } // @hverhelst TODO

    const typename gsExprHelper<T>::Ptr exprData() const { return m_exprdata; }

    /// Registers \a mp as an isogeometric geometry map and return a handle to it
    geometryMap getMap(const gsMultiPatch<T> & mp) //conv->tmp->error
    { return m_exprdata->getMap(mp); }

    /// Registers \a g as an isogeometric geometry map and return a handle to it
    geometryMap getMap(const gsFunctionSet<T> & gm)
    { return m_exprdata->getMap(gm); }

    /// Registers \a func as a variable and returns a handle to it
    variable getVariable(const gsFunctionSet<T> & func, index_t dim = 1)
    { return m_exprdata->getVar(func, dim); }

    /// Registers \a func as a variable defined on \a G and returns a handle to it
    expr::gsComposition<T> getVariable(const gsFunctionSet<T> & func, geometryMap G)
    { return m_exprdata->getVar(func, G); }

    /// Returns a handle to an isogeometric element
    element getElement() { return m_exprdata->getElement(); }

    /// Calculates the square root of the lastly computed quantities (eg. integrals)
    void calcSqrt()
    {
        gsAsVector<T> en(m_elWise);
        en.array() = en.array().sqrt();
        m_value = math::sqrt(m_value);
    }

    /// Calculates the \a p-th root of the lastly computed quantities (eg. integrals)
    void calcRoot(const index_t p)
    {
        gsAsVector<T> en(m_elWise);
        en.array() = en.array().pow(static_cast<T>(1)/p);
        m_value = math::pow(m_value, static_cast<T>(1)/p );
    }

public:

    /// Calculates the integral of the expression \a expr on the whole integration domain
    template<class E>
    T integral(const expr::_expr<E> & expr)
    { return compute_impl<E,false,plus_op>(expr); }

    /// Calculates the integral of the expression \a expr on each element
    template<class E>
    T integralElWise(const expr::_expr<E> & expr)
    { return compute_impl<E,true,plus_op>(expr); }

    // overloads for scalars
    T integral(const T & val) { return integral<T>(val); }
    T integralElWise(const T & val) { return integralElWise<T>(val); }

    /// Calculates the integral of the expression \a expr on the
    /// boundary of the integration domain
    template<class E> // note: integralBdrElWise not offered
    T integralBdr(const expr::_expr<E> & expr)
    {
        if ((dynamic_cast<const gsCompositeDomain<T>*>(&m_exprdata->domain())))
            return computeBdr_impl<E,plus_op>(expr, static_cast<const gsCompositeDomain<T> & >(m_exprdata->domain()).topology().boundaries());
        else
            return (T)0;
    }

    /// Calculates the integral of the expression \a expr on the
    /// boundaries contained in \a bdrlist
    template<class E> // note: integralBdrElWise not offered
    T integralBdr(const expr::_expr<E> & expr, const bContainer & bdrlist)
    { return computeBdr_impl<E,plus_op>(expr,bdrlist); }

    /// Calculates the integral of the expression \a expr on the
    /// boundaries contained in \a BCs taking into account boundary functions
    template<class E> // note: integralBdrElWise not offered
    T integralBdrBc(const bcRefList & BCs, const expr::_expr<E> & expr)
    { return computeBdrBc_impl<E,plus_op>(BCs,expr); }

    /// Calculates the integral of the expression \a expr on the
    /// interfaces of the (multi-basis) integration domain
    template<class E> // note: elementwise integral not offered
    T integralInterface(const expr::_expr<E> & expr)
    {
        if (const gsCompositeDomain<T> * cdomain = dynamic_cast<const gsCompositeDomain<T>*>(&m_exprdata->domain()))
            return computeInterface_impl<E,plus_op>(expr, cdomain->topology().interfaces());
        else
            return (T)0;
    }

    /// Calculates the integral of the expression \a expr on the
    /// interfaces \a iFaces of the integration domain
    template<class E> // note: elementwise integral not offered
    T integralInterface(const expr::_expr<E> & expr, const intContainer & iFaces)
    { return computeInterface_impl<E,plus_op>(expr, iFaces); }

    /// Calculates the integral of \a expr over the skeleton faces of the
    /// integration domain (all interior faces between two active elements of
    /// the same patch). \a expr is evaluated one-sidedly on both faces of a
    /// jump term via \c .left()/.right(); see \c gsExprAssembler::assembleSkeleton
    /// for the shift and normal conventions this shares.
    ///
    /// Face integrals always use a plain Gauss rule, sized by the options
    /// quA/quB from the patch domain, and ignore any custom quadrature factory.
    ///
    /// Only domains with a skeleton concept are supported: 1-D bases and THB
    /// bases have none, so the call throws.
    /// @note One \c elementwise() entry is pushed per face (not per patch, unlike
    /// \c integralInterface()).
    template<class E> // note: elementwise integral not offered
    T integralSkeleton(const expr::_expr<E> & expr)
    { return computeFaces_impl<E,plus_op>(expr, false); }

    /// Calculates the integral of \a expr over the ghost faces of the
    /// integration domain (the stabilization face set of ghost-penalty
    /// methods, cf. \c gsDomain::beginGhost()). Same evaluation and shift
    /// conventions as \c integralSkeleton().
    /// @note One \c elementwise() entry is pushed per face.
    template<class E> // note: elementwise integral not offered
    T integralGhost(const expr::_expr<E> & expr)
    { return computeFaces_impl<E,plus_op>(expr, true); }

    /// Calculates the maximum value of the expression \a expr by
    /// sampling over a finite number of points
    template<class E>
    T max(const expr::_expr<E> & expr)
    { return compute_impl<E,false,max_op>(expr); }

    /// Calculates the maximum value of the expression \a expr by
    /// on each element by sampling over a finite number of points
    template<class E>
    T maxElWise(const expr::_expr<E> & expr)
    { return compute_impl<E,true,max_op>(expr); }

    /// Calculates the maximum of the expression \a expr on the
    /// interfaces of the (multi-basis) integration domain
    template<class E> // note: elementwise integral not offered
    T maxInterface(const expr::_expr<E> & expr)
    {
        if (const gsCompositeDomain<T> * cdomain = dynamic_cast<const gsCompositeDomain<T>*>(&m_exprdata->domain()))
            return computeInterface_impl<E,max_op>(expr, cdomain->topology().interfaces());
        else
            return (T)0;
    }
    /// Calculates the maximum of the expression \a expr on the
    /// interfaces of the (multi-basis) integration domain
    template<class E> // note: elementwise integral not offered
    T maxInterface(const expr::_expr<E> & expr, const intContainer & iFaces)
    { return computeInterface_impl<E,max_op>(expr, iFaces); }

    /// Calculates the minimum of the expression \a expr on the
    /// interfaces of the (multi-basis) integration domain
    template<class E> // note: elementwise integral not offered
    T minInterface(const expr::_expr<E> & expr)
    {
        if (const gsCompositeDomain<T> * cdomain = dynamic_cast<const gsCompositeDomain<T>*>(&m_exprdata->domain()))
            return computeInterface_impl<E,min_op>(expr, cdomain->topology().interfaces());
        else
            return (T)0;
    }

    /// Calculates the minimum of the expression \a expr on the
    /// interfaces of the (multi-basis) integration domain
    template<class E> // note: elementwise integral not offered
    T minInterface(const expr::_expr<E> & expr, const intContainer & iFaces)
    { return computeInterface_impl<E,min_op>(expr, iFaces); }

    /// Calculates the minimum value of the expression \a expr by
    /// sampling over a finite number of points
    template<class E>
    T min(const expr::_expr<E> & expr)
    { return compute_impl<E,false,min_op>(expr); }

    /// Calculates the minimum value of the expression \a expr
    /// on each element by sampling over a finite number of points
    template<class E>
    T minElWise(const expr::_expr<E> & expr)
    { return compute_impl<E,true,min_op>(expr); }

    /// Computes values of the expression \a expr
    /// at the grid points \a git of patch \a patchId
#ifdef __DOXYGEN__
    template<class E> void
#else
    template<class E, int mode, short_t d>
    typename util::enable_if<E::ScalarValued,void>::type
#endif
    eval(const expr::_expr<E> & expr,
         gsGridIterator<T,mode,d> & git,
         const index_t patchInd = 0);

    template<class E, int mode, short_t d>
    typename util::enable_if<!E::ScalarValued,void>::type
    eval(const expr::_expr<E> & expr,
              gsGridIterator<T,mode,d> & git,
              const index_t patchInd = 0);

    /// Computes value of the expression \a testExpr
    /// at the point \a pt of patch \a patchId
    template<class E>
#ifdef __DOXYGEN__
    gsAsConstMatrix<T>
#else
    typename util::enable_if<E::ScalarValued,gsAsConstMatrix<T> >::type
#endif
    eval(const expr::_expr<E> & testExpr, const gsVector<T> & pt,
         const index_t patchInd = 0);

    template<class E>
    typename util::enable_if<!E::ScalarValued,gsAsConstMatrix<T> >::type
    eval(const expr::_expr<E> & testExpr, const gsVector<T> & pt,
         const index_t patchInd = 0);

    template<class E>
#ifdef __DOXYGEN__
    gsAsConstMatrix<T>
#else
    typename util::enable_if<E::ScalarValued,gsAsConstMatrix<T> >::type
#endif
    evalIfc(const expr::_expr<E> & testExpr, const gsVector<T> & pt,
            const boundaryInterface & ifc);

    template<class E>
    typename util::enable_if<!E::ScalarValued,gsAsConstMatrix<T> >::type
    evalIfc(const expr::_expr<E> & testExpr, const gsVector<T> & pt,
            const boundaryInterface & ifc);

    template<class E>
    typename util::enable_if<!E::ScalarValued,void>::type
    evalAtInterface(const expr::_expr<E> & expr, geometryMap G, const intContainer & iFaces);
        
    template<class E>
#ifdef __DOXYGEN__
    gsAsConstMatrix<T>
#else
    typename util::enable_if<E::ScalarValued,gsAsConstMatrix<T> >::type
#endif
    evalBdr(const expr::_expr<E> & testExpr, const gsVector<T> & pt,
            const patchSide & ps);

    template<class E>
    typename util::enable_if<!E::ScalarValued,gsAsConstMatrix<T> >::type
    evalBdr(const expr::_expr<E> & testExpr, const gsVector<T> & pt,
            const patchSide & ps);
   
    /// Computes value of the expression \a expr at the point \a pt of
    /// patch \a patchId, and displays the result
    template<class E> void
    testEval(const expr::_expr<E> & expr,
             const gsVector<T> & pt, const index_t patchInd = 0)
    {
        expr.print(gsInfo);
        gsInfo << "Result:\n"<< eval(expr,pt,patchInd) <<"\n";
    }

    void info() const { m_exprdata->print(); }

    // Interpolates the expression \a expr over the isogeometric domain \a G
    template<class E> void interpolate(const expr::_expr<E> &)
    {
        GISMO_NO_IMPLEMENTATION
        // for all patches
        //   get anchors of patch
        //   evaluate expr
        //   solve system
        //   add to multipatch
        // return multipatch
    }

    ///\brief Creates a paraview file named \a fn containing valies of the
    //( expression \a expr over the isogeometric domain \a G.
    ///
    /// Plotting properties are controlled by entries in the options
    // template<class E>
    // void writeParaview(const expr::_expr<E> & expr, const gsMatrix<T> & uv,
    //                    geometryMap G, std::string const & fn)
    // { writeParaview_impl<E,true>(expr,uv,G,fn); }

    ///\brief Creates a paraview file named \a fn containing values of the
    /// expression \a expr over the isogeometric domain \a G.
    ///
    /// @deprecated Use gsParaviewCollection(fn,this).newTimeStep/addField/saveTimeStep/save instead.
    template<class E>
    GISMO_DEPRECATED
    void writeParaview(const expr::_expr<E> & expr,
                       geometryMap G, std::string const & fn)
    {
        const gsMultiPatch<T> & mp =
            static_cast<const gsMultiPatch<T>&>(G.source());
        gsParaviewCollection<T> pc(fn, *this);
        const index_t npts = m_options.getInt("numPoints");
        const bool plotElements = m_options.getSwitch("elements");
        pc.options().setInt("numPoints", npts);
        pc.options().setSwitch("elements", plotElements);
        pc.newTimeStep(mp);
        pc.addField(expr, "value");
        pc.saveTimeStep();
        pc.save();
    }

    ///\brief Creates a paraview file named \a fn containing values of the
    /// expression \a expr over the parametric domain.
    ///
    /// @deprecated Use gsParaviewCollection(fn,this).newTimeStep/addField/saveTimeStep/save instead.
    template<class E>
    GISMO_DEPRECATED
    void writeParaview(const expr::_expr<E> & expr,
                       std::string const & fn)
    {
        writeParaview(expr, m_exprdata->getMap(), fn);
    }

private:

    /// Returns the quadrature rule for \a patch: the installed factory's rule
    /// if there is one, otherwise the option-driven gsQuadrature rule.
    /// \a fixedDirection is -1 for volume integration.
    QuadratureRulePtr makeQuadratureRule(index_t patch,
                                         short_t fixedDirection = -1) const
    {
        const typename gsDomain<T>::Ptr dom = m_exprdata->domain().subdomain(patch);
        if (m_quadratureFactory)
        {
            QuadratureRulePtr rule =
                m_quadratureFactory(*dom, m_options, patch, fixedDirection);
            GISMO_ENSURE(rule,
                         "Custom quadrature factory returned a null rule for patch "
                         << patch << ".");
            return rule;
        }
        return gsQuadrature::getPtr(*dom, m_options, fixedDirection);
    }

    template<class E, bool storeElWise, class _op>
    T compute_impl(const expr::_expr<E> & expr);

    template<class E, class _op>
    T computeBdr_impl(const expr::_expr<E> & expr, const bContainer & bdrlist);

    template<class E, class _op>
    T computeBdrBc_impl(const bcRefList & BCs, const expr::_expr<E> & expr);

    template<class E, class _op>
    T computeInterface_impl(const expr::_expr<E> & expr, const intContainer & iFaces);

    template<class E, class _op>
    T computeFaces_impl(const expr::_expr<E> & expr, bool ghost);

    template<class E>
    void computeGrid_impl(const expr::_expr<E> & expr, const index_t patchInd);

    struct plus_op
    {
        static inline T init() { return 0; }
        static inline void acc(const T contrib, const T w, T & res)
        { res += w * contrib; }

        static inline void acc_global(const T contrib, T & res)
        {
            if_autodiff_use_critical(contrib, res);
        }
    private:
        // For autodiff types: use critical section
        template<typename U, typename std::enable_if<gismo::is_autodiff_type<U>::value, int>::type = 0>
        static inline void if_autodiff_use_critical(const U contrib, U & res)
        {
#           pragma omp critical (gsExprEvaluator_plus_acc_global)
            res += contrib;
        }
        // For standard types: use atomic operation
        template<typename U, typename std::enable_if<!gismo::is_autodiff_type<U>::value, int>::type = 0>
        static inline void if_autodiff_use_critical(const U contrib, U & res)
        {
#           pragma omp atomic update
            res += contrib;
        }
    };
    struct min_op
    {
        static inline T init()
        {
            GISMO_STATIC_ASSERT(std::numeric_limits<T>::is_specialized,
            "std::numeric_limits is not specialised for T, so the reduction would be seeded with T() instead of the extreme value.");
            return math::numeric_limits<T>::max();
        }
        static inline void acc (const T contrib, const T, T & res)
        {res = math::min(contrib, res);	}
        static inline void acc_global(const T contrib, T & res)
        {
#           pragma omp critical (gsExprEvaluator_min_acc_global)
            res = math::min(contrib, res);
        }

    };
    struct max_op
    {
        static inline T init()
        {
            GISMO_STATIC_ASSERT(std::numeric_limits<T>::is_specialized,
            "std::numeric_limits is not specialised for T, so the reduction would be seeded with T() instead of the extreme value.");
            return math::numeric_limits<T>::lowest();
        }
        static inline void acc (const T contrib, const T, T & res)
        { res = math::max(contrib, res); }
        static inline void acc_global(const T contrib, T & res)
        {
#           pragma omp critical (gsExprEvaluator_max_acc_global)
            res = math::max(contrib, res);
        }
    };

};

// Samples an expression on a CUBE grid per patch, returns one <DataArray> string per patch.
// Relocated from gsParaviewUtils.h so that Utils no longer depends on gsExprEvaluator; the
// bridge lives here, where gsExprEvaluator<> is a complete type. Forward-declared (with
// defaults) in gsParaviewDataSet.h for use by gsParaviewDataSet::addField(expr).
template <class E, class T>
std::vector<std::string> toParaview(const expr::_expr<E>& expr,
                               gsExprEvaluator<T>& evaltr,
                               unsigned nPts, unsigned precision,
                               std::string label, const bool& export_base64)
{
    std::vector<std::string> out;
    const index_t n = evaltr.exprData()->domain().nPieces();
    gsMatrix<T> evaluated_values, bounding_box_dimensions;
    for (index_t i = 0; i != n; ++i) {
        bounding_box_dimensions = evaltr.exprData()->domain().subdomain(i)->boundingBox();
        gsGridIterator<T, CUBE> grid_iterator(bounding_box_dimensions, nPts);
        evaltr.eval(expr, grid_iterator, i);
        evaluated_values = evaltr.allValues(
            evaltr.elementwise().size() / grid_iterator.numPoints(), grid_iterator.numPoints());
        GISMO_ASSERT(evaluated_values.rows() <= 3, "The expression can be scalar or have at most 3 components.");
        if (evaluated_values.rows() == 2)
            evaluated_values.conservativeResizeLike(gsMatrix<T>::Zero(3, evaluated_values.cols()));
        out.push_back(toDataArray(evaluated_values, {{"Name", label}}, precision, export_base64));
    }
    return out;
}

template<class T>
template<class E, bool storeElWise, class _op>
T gsExprEvaluator<T>::compute_impl(const expr::_expr<E> & expr)
{
    m_value = _op::init();
    m_elWise.clear();
    if ( storeElWise )
        m_elWise.resize(m_exprdata->domain().numElements(), _op::init());

    // Optimization for the case when the quadrature rule is the same for all patches
    bool changeQuadrature = !m_options.askSwitch("SameQuadrature",true);

    {   // jump()/avg() and normalDeriv() are rejected here, before the OpenMP
        // region below (an exception cannot leave it); precompute() and
        // normalDeriv's eval() only assert.
        auto chk = expr.val();
        m_exprdata->parse(chk);
        GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                     "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
        GISMO_ENSURE(!m_exprdata->needsSide(), "gsExprEvaluator: normalDeriv() is only "
                     "valid in a boundary, interface or face loop.");
    }

#pragma omp parallel
{
#ifdef _OPENMP
        T thValue = _op::init();
#endif
        auto _arg = expr.val();
        m_exprdata->parse(_arg);
        if (m_options.askSwitch("SameElement",true)) m_exprdata->activateFlags(SAME_ELEMENT);

        // Computed value on element
        T elVal;

        typename gsQuadRule<T>::uPtr QuRule;
        index_t QuPatch = -1;

        for ( auto & elem : m_exprdata->domain().allElements() )
        {
            if (changeQuadrature || QuPatch!=elem.patchIndex())
            {
                QuPatch = elem.patchIndex();
                QuRule = makeQuadratureRule(QuPatch);
            }

            // Map the Quadrature rule to the element
            QuRule->mapTo( elem.lowerCorner(), elem.upperCorner(),
                        m_exprdata->points(), m_exprdata->weights());

            if (m_exprdata->points().cols()==0)
                continue;

            m_exprdata->precompute(QuPatch);

            // Compute on element
            elVal = _op::init();
            for (index_t k = 0; k != m_exprdata->weights().rows(); ++k) // loop over quad. nodes
                _op::acc(_arg.eval(k), m_exprdata->weights()[k], elVal);
            _op::acc(elVal, (T)1,
#ifdef _OPENMP
            thValue);
#else
            m_value);
#endif
            if ( storeElWise )
            {
                m_elWise[elem.id()] = elVal;
            }
        }
#ifdef _OPENMP
    _op::acc_global(thValue, m_value);
#endif
}//omp parallel
    return m_value;
}

template<class T>
template<class E, class _op>
T gsExprEvaluator<T>::computeBdr_impl(const expr::_expr<E> & expr,
                                      const bContainer & bdrlist)
{
    // GISMO_ASSERT( expr.isScalar(),
    //               "Expecting scalar expression instead of "
    //               <<expr.cols()<<" x "<<expr.rows() );

    //expr.print(gsInfo);

    typename gsQuadRule<T>::uPtr QuRule;  // Quadrature rule
    auto _arg = expr.val();
    m_exprdata->parse(_arg);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    if (m_options.askSwitch("SameElement",true)) m_exprdata->activateFlags(SAME_ELEMENT);

    // Computed value
    T elVal;
    m_value = _op::init();
    m_elWise.clear();
    for (typename gsBoxTopology::const_biterator bit = //!! not multipatch!
             bdrlist.begin(); bit != bdrlist.end(); ++bit)
    {
        // Quadrature rule
        QuRule = makeQuadratureRule(bit->patch, bit->direction());

        // Initialize domain element iterator for current patch
        typename gsBasis<T>::domainIter domIt =  // add patchInd to domainiter ?
            m_exprdata->domain().subdomain(bit->patch)->beginBdr(bit->side());
        typename gsBasis<T>::domainIter domItEnd =  // add patchInd to domainiter ?
            m_exprdata->domain().subdomain(bit->patch)->endBdr(bit->side());

        // Start iteration over elements
        for (; domIt<domItEnd; ++domIt )
        {
            // Map the Quadrature rule to the element
            QuRule->mapTo( domIt.lowerCorner(), domIt.upperCorner(),
                           m_exprdata->points(), m_exprdata->weights());

            if (m_exprdata->points().cols()==0)
                continue;

            // Perform required pre-computations on the quadrature nodes
            m_exprdata->precompute(bit->patch, bit->side() );

            // Compute on element
            elVal = _op::init();
            for (index_t k = 0; k != m_exprdata->weights().rows(); ++k) // for all quadrature nodes
                _op::acc(_arg.eval(k), m_exprdata->weights()[k], elVal);

            _op::acc(elVal, 1, m_value);
            //if ( storeElWise ) m_elWise.push_back( elVal );
        }
    }

    return m_value;
}

template<class T>
template<class E, class _op>
T gsExprEvaluator<T>::computeBdrBc_impl(const bcRefList & BCs,
                                      const expr::_expr<E> & expr)
{
    // GISMO_ASSERT( expr.isScalar(),
    //               "Expecting scalar expression instead of "
    //               <<expr.cols()<<" x "<<expr.rows() );

    //expr.print(gsInfo);

    if ( BCs.empty() ) return 0;
    m_exprdata->setMutSource(*BCs.front().get().function()); //initialize once

    typename gsQuadRule<T>::uPtr QuRule; // Quadrature rule
    auto _arg = expr.val();
    m_exprdata->parse(_arg);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    if (m_options.askSwitch("SameElement",true)) m_exprdata->activateFlags(SAME_ELEMENT);

    // Computed value
    T elVal;
    m_value = _op::init();
    m_elWise.clear();

    for (typename bcRefList::const_iterator iit = BCs.begin(); iit!= BCs.end(); ++iit)
    {
        const boundary_condition<T> * it = &iit->get();

        // Quadrature rule
        QuRule = makeQuadratureRule(it->patch(), it->side().direction());

        // Update boundary function source
        m_exprdata->setMutSource(*it->function());

        // Initialize domain element iterator
        typename gsBasis<T>::domainIter domIt =  // add patchInd to domainiter ?
            m_exprdata->domain().subdomain(it->patch())->beginBdr(it->side());
        typename gsBasis<T>::domainIter domItEnd =  // add patchInd to domainiter ?
            m_exprdata->domain().subdomain(it->patch())->endBdr(it->side());

        // Start iteration over elements
        for (; domIt<domItEnd; ++domIt )
        {
            // Map the Quadrature rule to the element
            QuRule->mapTo( domIt.lowerCorner(), domIt.upperCorner(),
                          m_exprdata->points(), m_exprdata->weights());

            if (m_exprdata->points().cols()==0)
                continue;

            // Perform required pre-computations on the quadrature nodes
            m_exprdata->precompute(it->patch(), it->side() );

            // Compute on element
            elVal = _op::init();
            for (index_t k = 0; k != m_exprdata->weights().rows(); ++k) // for all quadrature nodes
                _op::acc(_arg.eval(k), m_exprdata->weights()[k], elVal);

            _op::acc(elVal, 1, m_value);
            //if ( storeElWise ) m_elWise.push_back( elVal );
        }
    }
    return m_value;
}

template<class T>
template<class E, class _op>
T gsExprEvaluator<T>::computeInterface_impl(const expr::_expr<E> & expr, const intContainer & iFaces)
{
    auto arg_tpl = expr.val();
    m_exprdata->parse(arg_tpl);
    if (m_options.askSwitch("SameElement",true)) m_exprdata->activateFlags(SAME_ELEMENT);

    typename gsQuadRule<T>::uPtr QuRule;
    // Computed value
    T elVal;
    m_value = _op::init();
    //if ( storeElWise )
    m_elWise.reserve(iFaces.size());
    m_elWise.clear();

    ifacemap interfaceMap;
    for (typename gsBoxTopology::const_iiterator iit =
             iFaces.begin(); iit != iFaces.end(); ++iit)
    {
        const boundaryInterface & iFace = *iit;
        GISMO_ENSURE(!m_exprdata->hasTwoSided() || iFace.first().patch == iFace.second().patch,
                     "gsExprEvaluator: jump()/avg() require both sides of an interface on the same patch.");
        const index_t patch1 = iFace.first().patch;
        const index_t patch2 = iFace.second().patch;

        if (iFace.type() == interaction::conforming)
            interfaceMap = gsAffineFunction<T>::make( iFace.dirMap(), iFace.dirOrientation(),
                                                      m_exprdata->domain().subdomain(patch1)->boundingBox(),
                                                      m_exprdata->domain().subdomain(patch2)->boundingBox() );
        else
            interfaceMap = gsCPPInterface<T>::make(m_exprdata->multiPatch(), iFace);

        //gsRemapInterface<T> interfaceMap(m_exprdata->multiPatch(),
        //                                 m_exprdata->multiBasis(),
        //                                 *iit);//,opt

        // Quadrature rule
        QuRule = makeQuadratureRule(patch1, iFace.first().side().direction());

        // Initialize domain element iterator
        typename gsBasis<T>::domainIter domIt =
            m_exprdata->domain().subdomain(patch1)->beginBdr(iFace.first().side());
        typename gsBasis<T>::domainIter domItEnd =
            m_exprdata->domain().subdomain(patch1)->endBdr(iFace.first().side());

        // Start iteration over elements
        elVal = _op::init();
        for (; domIt<domItEnd; ++domIt)
        {
            // Map the Quadrature rule to the element
            QuRule->mapTo( domIt.lowerCorner(), domIt.upperCorner(),
                           m_exprdata->points(), m_exprdata->weights());

            if (m_exprdata->points().cols()==0)
                continue;

            interfaceMap->eval_into(m_exprdata->points(), m_exprdata->pointsIfc());

            // Perform required pre-computations on the quadrature nodes
            m_exprdata->precompute(iFace);

            // Compute on element
            for (index_t k = 0; k != m_exprdata->weights().rows(); ++k) // loop over qu-nodes
            {
                _op::acc(arg_tpl.eval(k), m_exprdata->weights()[k], elVal);
            }
        }
        _op::acc(elVal, 1, m_value);
        //if ( storeElWise )
            m_elWise.push_back( elVal );
    }

    return m_value;
}


// Shared body of integralSkeleton()/integralGhost(): the structure of
// computeInterface_impl(), looping over the skeleton/ghost faces instead of
// the patch interfaces, with the same shift invariant as
// gsExprAssembler::assembleSkeleton() (see internal::shiftFacePoints). One
// elementwise() entry is pushed per face.
template<class T>
template<class E, class _op>
T gsExprEvaluator<T>::computeFaces_impl(const expr::_expr<E> & expr, bool ghost)
{
    const T shift = internal::faceShift<T>(m_options);

    auto arg_tpl = expr.val();
    m_exprdata->parse(arg_tpl);
    if (m_options.askSwitch("SameElement",true)) m_exprdata->activateFlags(SAME_ELEMENT);

    std::vector<typename gsQuadRule<T>::uPtr> rules;
    std::vector<boundaryInterface>            faceIfc;

    T elVal;
    m_value = _op::init();
    m_elWise.clear();

    const index_t np = m_exprdata->domain().nPieces();
    for (index_t p = 0; p != np; ++p)
    {
        const typename gsDomain<T>::Ptr dom = m_exprdata->domain().subdomain(p);
        if (0 == (ghost ? dom->numGhostFaces() : dom->numSkeletonFaces())) continue;
        internal::makeFaceRules(*dom, m_options, p, rules, faceIfc);

        typename gsDomain<T>::iterator       it    = ghost ? dom->beginGhost() : dom->beginSkeleton();
        const typename gsDomain<T>::iterator itEnd = ghost ? dom->endGhost()   : dom->endSkeleton();

        for (; it < itEnd; ++it)
        {
            const short_t dir = it.side().direction();

            rules[dir]->mapTo(it.lowerCorner(), it.upperCorner(),
                              m_exprdata->points(), m_exprdata->weights());
            internal::shiftFacePoints(*m_exprdata, it, shift);
            m_exprdata->precompute(faceIfc[dir]);

            elVal = _op::init();
            for (index_t k = 0; k != m_exprdata->weights().rows(); ++k)
                _op::acc(arg_tpl.eval(k), m_exprdata->weights()[k], elVal);
            _op::acc(elVal, 1, m_value);
            m_elWise.push_back( elVal );
        }
    }

    return m_value;
}

template<class T>
template<class E, int mode, short_t d>
typename util::enable_if<E::ScalarValued,void>::type
gsExprEvaluator<T>::eval(const expr::_expr<E> & expr,
                         gsGridIterator<T,mode,d> & git,
                         const index_t patchInd)
{ // to remove
    // bug: fails due to gsFeVariable::rows() before evaluation
    // GISMO_ASSERT( expr.isScalar(), "Expecting scalar");

    auto _arg = expr.val();
    m_exprdata->parse(_arg);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    GISMO_ENSURE(!m_exprdata->needsSide(), "gsExprEvaluator: normalDeriv() is only "
                 "valid in a boundary, interface or face loop.");
    m_elWise.clear();
    m_elWise.reserve(git.numPoints());

    for( git.reset(); git; ++git )
    {
        m_exprdata->points() = *git;
        m_exprdata->precompute(patchInd);
        m_elWise.push_back( _arg.eval(0) );

        // equivalent:
        //m_elWise.push_back( m_exprdata->eval(expr).value() );

    }
    m_value = m_elWise.back(); // not used
}

template<class T>
template<class E, int mode, short_t d>
typename util::enable_if<!E::ScalarValued,void>::type
gsExprEvaluator<T>::eval(const expr::_expr<E> & expr,
                         gsGridIterator<T,mode,d> & git,
                         const index_t patchInd)
{
    // bug: fails due to gsFeVariable::rows() before evaluation
    // GISMO_ASSERT( expr.isScalar(), "Expecting scalar");

    m_exprdata->parse(expr);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    GISMO_ENSURE(!m_exprdata->needsSide(), "gsExprEvaluator: normalDeriv() is only "
                 "valid in a boundary, interface or face loop.");
    m_elWise.clear();
    m_elWise.reserve(git.numPoints());
    gsMatrix<T> tmp;
    for( git.reset(); git; ++git )
    {
        m_exprdata->points() = *git; // ..
        m_exprdata->precompute(patchInd);
        // m_exprdata->eval_into(expr, tmp);
        tmp = expr.eval(0);
        m_elWise.insert(m_elWise.end(), tmp.data(), tmp.data()+tmp.size());
    }
    m_value = 0; // not used
}


template<class T>
template<class E>
typename util::enable_if<!E::ScalarValued,void>::type
gsExprEvaluator<T>::evalAtInterface(const expr::_expr<E> & expr, geometryMap G, const intContainer & iFaces)
{
    m_exprdata->parse(expr);
    //if (m_options.askSwitch("SameElement",true)) m_exprdata->activateFlags(SAME_ELEMENT);

    typename gsQuadRule<T>::uPtr QuRule;
    // Computed value

    m_elWise.reserve(iFaces.size());
    m_elWise.clear();
    m_points.clear();
    m_pointDim = G.source().targetDim();
    gsMatrix<T> gg, tmp;
        
    ifacemap interfaceMap;
    for (typename gsBoxTopology::const_iiterator iit =
             iFaces.begin(); iit != iFaces.end(); ++iit)
    {
        const boundaryInterface & iFace = *iit;
        GISMO_ENSURE(!m_exprdata->hasTwoSided() || iFace.first().patch == iFace.second().patch,
                     "gsExprEvaluator: jump()/avg() require both sides of an interface on the same patch.");
        const index_t patch1 = iFace.first().patch;
        const index_t patch2 = iFace.second().patch;

        if (iFace.type() == interaction::conforming)
            interfaceMap = gsAffineFunction<T>::make( iFace.dirMap(), iFace.dirOrientation(),
                                                      m_exprdata->domain().subdomain(patch1)->boundingBox(),
                                                      m_exprdata->domain().subdomain(patch2)->boundingBox() );
        else
            interfaceMap = gsCPPInterface<T>::make(m_exprdata->multiPatch(), iFace);

        // Quadrature rule
        QuRule = makeQuadratureRule(patch1, iFace.first().side().direction());

        // Initialize domain element iterator
        typename gsBasis<T>::domainIter domIt =
            m_exprdata->domain().subdomain(patch1)->beginBdr(iFace.first().side());
        typename gsBasis<T>::domainIter domItEnd =
            m_exprdata->domain().subdomain(patch1)->endBdr(iFace.first().side());

        // Start iteration over elements
        for (; domIt<domItEnd; ++domIt)
        {
            // Map the Quadrature rule to the element
            QuRule->mapTo( domIt.lowerCorner(), domIt.upperCorner(),
                           m_exprdata->points(), m_exprdata->weights());

            if (m_exprdata->points().cols()==0)
                continue;

            interfaceMap->eval_into(m_exprdata->points(), m_exprdata->pointsIfc());

            gg = G.source().piece(patch1).eval(m_exprdata->points() );
                            
            m_points.insert(m_points.end(), gg.data(), gg.data()+gg.size() );

            // Perform required pre-computations on the quadrature nodes
            m_exprdata->precompute(iFace);
        
            // Compute on element
            for (index_t k = 0; k != m_exprdata->weights().rows(); ++k) // loop over qu-nodes
            {
                tmp = expr.eval(k);
                m_elWise.insert(m_elWise.end(), tmp.data(), tmp.data()+tmp.size());
            }
        }
    }
}


template<class T>
template<class E>
typename util::enable_if<E::ScalarValued,gsAsConstMatrix<T> >::type
gsExprEvaluator<T>::eval(const expr::_expr<E> & expr, const gsVector<T> & pt,
                         const index_t patchInd)
{
    auto _arg = expr.val();
    m_exprdata->parse(_arg);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    GISMO_ENSURE(!m_exprdata->needsSide(), "gsExprEvaluator: normalDeriv() is only "
                 "valid in a boundary, interface or face loop.");
    m_elWise.clear();
    m_exprdata->points() = pt;
    m_exprdata->precompute(patchInd);

    // expr.printDetail(gsInfo); //

    m_value = _arg.eval(0);
    return gsAsConstMatrix<T>(&m_value,1,1);
}

template<class T>
template<class E>
typename util::enable_if<!E::ScalarValued,gsAsConstMatrix<T> >::type
gsExprEvaluator<T>::eval(const expr::_expr<E> & expr, const gsVector<T> & pt,
                         const index_t patchInd)
{
    m_exprdata->parse(expr);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    GISMO_ENSURE(!m_exprdata->needsSide(), "gsExprEvaluator: normalDeriv() is only "
                 "valid in a boundary, interface or face loop.");
    m_exprdata->points() = pt;
    m_exprdata->precompute(patchInd);

    // expr.printDetail(gsInfo); //after precompute

    gsMatrix<T> tmp = expr.eval(0);
    // const index_t r = expr.rows();
    // const index_t c = expr.cols();
    // gsInfo <<"tmp - "<< tmp.dim() <<" rc - "<< r <<", "<<c<<"\n";
    const index_t r = tmp.rows();
    const index_t c = tmp.cols();
    m_elWise.resize(r*c);
    gsAsMatrix<T>(m_elWise, r, c) = tmp; //expr.eval(0);
    return gsAsConstMatrix<T>(m_elWise, r, c);
}

// template<class T>
// template<class E, bool gmap>
// void gsExprEvaluator<T>::writeParaview_impl(const expr::_expr<E> & expr,
//                                             geometryMap G,
//                                             std::string const & fn)
//     {
//         m_exprdata->parse(expr);

//         //if false, embed topology ?
//         const index_t n = m_exprdata->multiBasis().nBases();
//         gsParaviewCollection collection(fn);
//         std::string fileName;

//         gsMatrix<T> pts, vals, ab;

//         const bool mesh = m_options.askSwitch("elements");

//         for ( index_t i=0; i != n; ++i )
//         {
//             fileName = fn + util::to_string(i);
//             unsigned nPts = m_options.askInt("numPoints", 1000);
//             ab = m_exprdata->multiBasis().piece(i).support();
//             gsGridIterator<T,CUBE> pt(ab, nPts);
//             eval(expr, pt, i);
//             nPts = pt.numPoints();
//             vals = allValues(m_elWise.size()/nPts, nPts);

//             if (gmap) // Forward the points ?
//             {
//                 eval(G, pt, i);
//                 pts = allValues(m_elWise.size()/nPts, nPts);
//             }

//             gsWriteParaviewTPgrid( gmap ? pts : pt.toMatrix(), // parameters
//                                   vals,
//                                   pt.numPointsCwise(), fileName );
//             collection.addPart(fileName + ".vts");

//             if ( mesh )
//             {
//                 fileName+= "_mesh";
//                 gsMesh<T> msh(m_exprdata->multiBasis().basis(i), 2);
//                 static_cast<const gsGeometry<T>&>(G.source().piece(i)).evaluateMesh(msh);
//                 gsWriteParaview(msh, fileName, false);
//                 collection.addPart(fileName+ ".vtp");
//             }
//         }
//         collection.save();
//     }



// This is a copy of the above (commented out ) function, which has parts
// of gsParaviewCollection pasted in it. In this way the inclusion of
// gsParaviewCollection.h is prevented. This is a temporary modification.
template<class T>
template<class E>
typename util::enable_if<E::ScalarValued,gsAsConstMatrix<T> >::type
gsExprEvaluator<T>::evalIfc(const expr::_expr<E> & expr, const gsVector<T> & pt,
                            const boundaryInterface & ifc)
{
    auto _arg = expr.val();
    m_exprdata->parse(_arg);
    m_elWise.clear();

    const bool flipSide = m_options.askSwitch("flipSide", false);
    const boundaryInterface & iFace =  flipSide ? ifc.getInverse() : ifc;
    GISMO_ENSURE(!m_exprdata->hasTwoSided() || iFace.first().patch == iFace.second().patch,
                 "gsExprEvaluator: jump()/avg() require both sides of an interface on the same patch.");

    const index_t patch1 = iFace.first().patch;
    const index_t patch2 = iFace.second().patch;

    ifacemap interfaceMap;
    if (iFace.type() == interaction::conforming)
        interfaceMap = gsAffineFunction<T>::make( iFace.dirMap(), iFace.dirOrientation(),
                                                  m_exprdata->domain().subdomain(patch1)->boundingBox(),
                                                  m_exprdata->domain().subdomain(patch2)->boundingBox() );
    else
        interfaceMap = gsCPPInterface<T>::make(m_exprdata->multiPatch(), iFace);

    m_exprdata->points() = pt;
    interfaceMap->eval_into(m_exprdata->points(), m_exprdata->pointsIfc());
    m_exprdata->precompute(iFace);

    // expr.printDetail(gsInfo); //

    m_value = _arg.eval(0);
    return gsAsConstMatrix<T>(&m_value,1,1);
}

template<class T>
template<class E>
typename util::enable_if<!E::ScalarValued,gsAsConstMatrix<T> >::type
gsExprEvaluator<T>::evalIfc(const expr::_expr<E> & expr, const gsVector<T> & pt,
                            const boundaryInterface & ifc)
{
    m_exprdata->parse(expr);

    const bool flipSide = m_options.askSwitch("flipSide", false);
    const boundaryInterface & iFace =  flipSide ? ifc.getInverse() : ifc;
    GISMO_ENSURE(!m_exprdata->hasTwoSided() || iFace.first().patch == iFace.second().patch,
                 "gsExprEvaluator: jump()/avg() require both sides of an interface on the same patch.");

    const index_t patch1 = iFace.first().patch;
    const index_t patch2 = iFace.second().patch;

    ifacemap interfaceMap;
    if (iFace.type() == interaction::conforming)
        interfaceMap = gsAffineFunction<T>::make( iFace.dirMap(), iFace.dirOrientation(),
                                                  m_exprdata->domain().subdomain(patch1)->boundingBox(),
                                                  m_exprdata->domain().subdomain(patch2)->boundingBox() );
    else
        interfaceMap = gsCPPInterface<T>::make(m_exprdata->multiPatch(), iFace);

    m_exprdata->points() = pt;
    interfaceMap->eval_into(m_exprdata->points(), m_exprdata->pointsIfc());

    m_exprdata->precompute(iFace);

    // expr.printDetail(gsInfo); //after precompute

    gsMatrix<T> tmp = expr.eval(0);
    // const index_t r = expr.rows();
    // const index_t c = expr.cols();
    // gsInfo <<"tmp - "<< tmp.dim() <<" rc - "<< r <<", "<<c<<"\n";
    const index_t r = tmp.rows();
    const index_t c = tmp.cols();
    m_elWise.resize(r*c);
    gsAsMatrix<T>(m_elWise, r, c) = tmp; //expr.eval(0);
    return gsAsConstMatrix<T>(m_elWise, r, c);
}

// This is a copy of the above (commented out ) function, which has parts
// of gsParaviewCollection pasted in it. In this way the inclusion of
// gsParaviewCollection.h is prevented. This is a temporary modification.
template<class T>
template<class E>
typename util::enable_if<E::ScalarValued,gsAsConstMatrix<T> >::type
gsExprEvaluator<T>::evalBdr(const expr::_expr<E> & expr, const gsVector<T> & pt,
                            const patchSide & ps)
{
    GISMO_ASSERT(pt(ps.side().direction())==ps.side().parameter(),"Point "<<pt.transpose()<<" is not on boundary "<<ps.side());
    auto _arg = expr.val();
    m_exprdata->parse(_arg);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    m_elWise.clear();

    m_exprdata->points() = pt;
    m_exprdata->precompute(ps.patch, ps.side());

    m_value = _arg.eval(0);
    return gsAsConstMatrix<T>(&m_value,1,1);
}

template<class T>
template<class E>
typename util::enable_if<!E::ScalarValued,gsAsConstMatrix<T> >::type
gsExprEvaluator<T>::evalBdr(const expr::_expr<E> & expr, const gsVector<T> & pt,
                            const patchSide & ps)
{
    GISMO_ASSERT(pt(ps.side().direction())==ps.side().parameter(),"Point "<<pt.transpose()<<" is not on boundary "<<ps.side());
    m_exprdata->parse(expr);
    GISMO_ENSURE(!m_exprdata->hasTwoSided(), "gsExprEvaluator: jump()/avg() "
                 "symbols are only valid in a face loop (integralSkeleton/integralGhost).");
    m_exprdata->points() = pt;
    m_exprdata->precompute(ps.patch, ps.side());

    gsMatrix<T> tmp = expr.eval(0);
    const index_t r = tmp.rows();
    const index_t c = tmp.cols();
    m_elWise.resize(r*c);
    gsAsMatrix<T>(m_elWise, r, c) = tmp; //expr.eval(0);
    return gsAsConstMatrix<T>(m_elWise, r, c);
}

} //namespace gismo
