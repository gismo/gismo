/** @file gsAdaptiveMultiPatchBuilder.cpp

    @brief Provides generic routines for adaptive refinement.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): M. BAHARI
*/

#include <gismo.h>  // Include necessary GISMO headers
#include "gsAdaptiveMultiPatchBuilder.h"
#include <gsSolver/gsPatchPreconditionersCreator.h>

#include <queue>
#include <exception>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace gismo
{

typedef gsExprAssembler<>::geometryMap geometryMap;
typedef gsExprAssembler<>::variable    variable;
typedef gsExprAssembler<>::space       space;
typedef gsExprAssembler<>::solution    solution;

namespace {
struct SampledJacobianRange
{
    real_t minimum = std::numeric_limits<real_t>::max();
    real_t maximum = std::numeric_limits<real_t>::lowest();
};

const char* picardStopReason(index_t updates, bool converged)
{
    if (updates == 0)
        return "no Picard updates requested";
    return converged ? "converged" : "update limit reached without meeting tolerance";
}

// Check the square computational map, not the physical geometry it composes
// with. Sample each element, including its boundary, to cover small spans as
// well as large ones. This is a rejection test, not a certificate.
bool checkSampledJacobian(const gsMultiPatch<>& map, SampledJacobianRange& range)
{
    range = SampledJacobianRange();
    if (map.empty())
    {
        gsWarn << "Moving map rejected: no patches.\n";
        return false;
    }
    for (size_t p = 0; p < map.nPatches(); ++p)
    {
        const gsGeometry<>& patch = map.patch(p);
        const index_t dim = patch.parDim();
        if ((dim != 2 && dim != 3) || patch.targetDim() != dim || !patch.coefs().allFinite())
        {
            gsWarn << "Moving map rejected: invalid dimensions or nonfinite coefficients on patch " << p << ".\n";
            return false;
        }
        const auto domain = patch.basis().domain();
        const auto end = domain->endAll();
        const gsVector<index_t> counts = gsVector<index_t>::Constant(dim, 5);
        gsMatrix<> box(dim,2), jacobians;
        for (auto el = domain->beginAll(); el != end; ++el)
        {
            box.col(0) = el.lowerCorner();
            box.col(1) = el.upperCorner();
            const gsMatrix<> points = gsGridIterator<real_t,CUBE>(box, counts).toMatrix();
            patch.jacobian_into(points, jacobians);
            for (index_t q = 0; q < points.cols(); ++q)
            {
                const real_t det = jacobians.middleCols(dim*q,dim).determinant();
                if (!math::isfinite(det) || det <= 0.)
                {
                    gsWarn << "Moving map rejected: sampled det(DPsi) = " << det
                           << " on patch " << p << ".\n";
                    return false;
                }
                range.minimum = std::min(range.minimum, det);
                range.maximum = std::max(range.maximum, det);
            }
        }
    }
    return true;
}

// An affine change of knot coordinates leaves coefficients, rational weights,
// hierarchy indices and truncation coefficients unchanged. Include every stored
// level, since later refinement can use levels above the currently active ones.
template <short_t d>
bool normalizeParameterBasis(gsBasis<>& basis)
{
    if (auto* tensor = dynamic_cast<gsTensorBSplineBasis<d>*>(&basis))
    {
        for (index_t dir = 0; dir < d; ++dir)
            if (tensor->component(dir).domainStart() != 0.
                || tensor->component(dir).domainEnd() != 1.)
                tensor->knots(dir).affineTransformTo(0., 1.);
        return true;
    }
    if (auto* hierarchy = dynamic_cast<gsHTensorBasis<d>*>(&basis))
    {
        for (auto* level : hierarchy->getBases())
            normalizeParameterBasis<d>(*level);
        return true;
    }
    return false;
}

// Lower-dimensional traces have settled before entering this loop. Each task
// owns one patch's coefficients; all factorizations and quadrature are read-only.
index_t interiorWorkers(const index_t patches)
{
#ifdef _OPENMP
    if (!omp_in_parallel())
        return std::min<index_t>(patches, omp_get_max_threads());
#endif
    return 1;
}

template <class Update>
real_t updatePatchInteriors(const index_t patches, const index_t workers, const Update& update)
{
#ifdef _OPENMP
    if (workers > 1 && !omp_in_parallel())
    {
        real_t residual = 0.;
        std::vector<std::exception_ptr> failures(patches);
        #pragma omp parallel for schedule(static) num_threads(workers) reduction(max:residual)
        for (index_t p = 0; p < patches; ++p)
        {
            try
            {
                residual = std::max(residual, update(p, omp_get_thread_num()));
            }
            catch (...)
            {
                // Exceptions must not escape an OpenMP structured block.
                failures[p] = std::current_exception();
            }
        }
        for (const auto& failure : failures)
            if (failure)
                std::rethrow_exception(failure);
        return residual;
    }
#else
    (void)workers;
#endif
    real_t residual = 0.;
    for (index_t p = 0; p < patches; ++p)
        residual = std::max(residual, update(p, 0));
    return residual;
}

// Transfer the density to the uniform mesh using
// rhs_i = integral rho(xi) B_i(Psi(xi)) |det(DPsi(xi))| dxi.
template <short_t d>
void assembleDensityRhs(const gsBasis<>& basis, const gsMatrix<>& mappingCoefs,
                        const gsMatrix<>& densityCoefs, gsMatrix<>& rhs)
{
    GISMO_ENSURE(basis.dim() == d && mappingCoefs.rows() == basis.size()
                 && mappingCoefs.cols() == d && densityCoefs.rows() == basis.size()
                 && densityCoefs.cols() == 1,
                 "Mapping and scalar density must use the same basis.");
    rhs.setZero(basis.size(), 1);

    // Use the library quadrature and basis evaluators in both 2D and 3D.
    gsGaussRule<> rule(basis, 2., 1);
    gsFuncData<> source(NEED_VALUE | NEED_DERIV | NEED_ACTIVE | SAME_ELEMENT);
    gsFuncData<> target(NEED_VALUE | NEED_ACTIVE);
    gsMatrix<> points, coefficients, values;
    gsVector<> weights;
    gsMatrix<real_t, d, d> jacobian;

    const auto domain = basis.domain();
    for (auto it = domain->beginAll(); it < domain->endAll(); ++it)
    {
        rule.mapTo(it.lowerCorner(), it.upperCorner(), points, weights);

        // Cache source values and derivatives once for the whole element.
        // The mapping and density share these basis values and active indices.
        basis.compute(points, source);
        const index_t numActive = source.actives.rows();
        coefficients.resize(numActive, d + 1);
        for (index_t a = 0; a < numActive; ++a)
        {
            const index_t i = source.actives(a, 0);
            coefficients.row(a).head(d) = mappingCoefs.row(i);
            coefficients(a, d) = densityCoefs(i);
        }
        values.noalias() = coefficients.transpose() * source.values[0];

        // Mapped points can cross knot spans, so do not use SAME_ELEMENT here.
        // Only values are needed at the image points, not derivatives.
        basis.compute(values.topRows(d), target);
        for (index_t q = 0; q < points.cols(); ++q)
        {
            jacobian.noalias() = coefficients.leftCols(d).transpose()
                               * source.deriv(q).transpose();
            const real_t weight = weights(q) * math::abs(jacobian.determinant())
                                * values(d, q);

            // Scatter serially: different source elements may update the same dof.
            for (index_t a = 0; a < target.actives.rows(); ++a)
                rhs(target.actives(a, q)) += weight * target.values[0](a, q);
        }
    }
}

// The moving bases are on unit boxes. Reversing coefficients represents a
// reflected trace exactly when the second knot sequence reflects to the first.
template <short_t d>
void checkInterfaceTrace(const gsTensorBSplineBasis<d>& basis, const boundaryInterface& interface)
{
    const patchSide first = interface.first(), second = interface.second();
    const real_t knotTolerance = std::max(real_t(1e-12),
                                          real_t(4)*std::numeric_limits<real_t>::epsilon());
    for (index_t dir = 0; dir < d; ++dir)
    {
        if (dir == first.direction())
            continue;
        const index_t mapped = interface.dirMap(first, dir);
        GISMO_ENSURE(mapped >= 0 && mapped < d && mapped != second.direction(),
                     "MMPDE requires an interface map between tangential directions.");
        const auto& from = basis.knots(dir);
        const auto& to = basis.knots(mapped);
        GISMO_ENSURE(basis.degree(dir) == basis.degree(mapped)
                     && basis.component(dir).size() == basis.component(mapped).size()
                     && from.size() == to.size(),
                     "MMPDE requires matching interface trace bases.");
        const bool aligned = interface.dirOrientation(first, dir);
        for (index_t i = 0; i < static_cast<index_t>(from.size()); ++i)
        {
            const real_t knot = aligned ? to[i] : 1.-to[to.size()-1-i];
            GISMO_ENSURE(math::abs(from[i]-knot) < knotTolerance,
                         "MMPDE requires matching oriented interface knot vectors.");
        }
    }
}

// Average the magnitudes of both monitor traces on a shared edge, expressed
// in the first side's coordinates. Exterior edges use their own monitor.
class EdgeMonitor : public gsFunction<real_t>
{
public:
    EdgeMonitor(const gsMultiPatch<>& density, patchSide side, const boundaryInterface* interface)
        : m_density(density), m_side(side), m_interface(interface) { }

    short_t domainDim() const override { return 1; }
    short_t targetDim() const override { return 1; }

    void eval_into(const gsMatrix<>& u, gsMatrix<>& result) const override
    {
        gsMatrix<> points(2, u.cols());
        const index_t tangent = 1-m_side.direction();
        points.row(tangent) = u.row(0);
        points.row(m_side.direction()).setConstant(m_side.parameter());
        m_density.patch(m_side.patch).eval_into(points, result);
        result = result.cwiseAbs();
        if (m_interface)
        {
            const patchSide other = m_interface->second();
            const index_t mapped = 1-other.direction();
            points.row(other.direction()).setConstant(other.parameter());
            points.row(mapped) = u.row(0);
            if (!m_interface->dirOrientation(m_side, tangent))
                points.row(mapped).array() = 1.-points.row(mapped).array();
            gsMatrix<> values;
            m_density.patch(other.patch).eval_into(points, values);
            result = (result + values.cwiseAbs()) * real_t(0.5);
        }
    }
private:
    const gsMultiPatch<>& m_density;
    const patchSide m_side;
    const boundaryInterface* m_interface;
};

// A trace of a volume monitor in the free coordinates of an edge or face.
class VolumeTraceDensity : public gsFunction<real_t>
{
public:
    VolumeTraceDensity(const gsFunction<>& density, const std::vector<index_t>& directions,
                       const std::array<index_t,3>& fixed)
        : m_density(density), m_directions(directions), m_fixed(fixed) { }
    short_t domainDim() const { return static_cast<short_t>(m_directions.size()); }
    short_t targetDim() const { return 1; }
    void eval_into(const gsMatrix<>& points, gsMatrix<>& result) const
    {
        gsMatrix<> embedded(3, points.cols());
        for (index_t d = 0; d < 3; ++d)
            embedded.row(d).setConstant(m_fixed[d]);
        for (size_t d = 0; d < m_directions.size(); ++d)
            embedded.row(m_directions[d]) = points.row(d);
        m_density.eval_into(embedded, result);
    }
private:
    const gsFunction<>& m_density;
    std::vector<index_t> m_directions;
    std::array<index_t,3> m_fixed;
};

struct MMPDEMonitorScale
{
    real_t a = 0., b = 1., C = 6.;
    MMPDEMonitorScale() = default;
    MMPDEMonitorScale(real_t lo, real_t hi, real_t intensity)
    {
        if (hi-lo >= 1e-5 && intensity > 1.)
        {
            a = (intensity-1.)/(hi-lo);
            b = 1.-a*lo;
        }
        // The fixed margin keeps 1 - scaledMonitor/C positive at the
        // sampled monitor maximum and provides room for between-sample peaks.
        C = a*hi+b+5.;
    }
};

gsLinearOperator<>::uPtr makeDirichletPoissonOp(const gsBasis<>& basis, const gsOptionList& options)
{
    // A tensor basis with a boundary-only direction has no interior solve.
    for (index_t d = 0; d < basis.dim(); ++d)
        if (basis.component(d).size() <= 2)
            return gsLinearOperator<>::uPtr();

    gsBoundaryConditions<> bc;
    gsFunctionExpr<> zero("0", basis.dim());
    for (index_t s = 1; s <= 2*basis.dim(); ++s)
        bc.addCondition(0, boxSide(s), condition_type::dirichlet, &zero);
    return gsPatchPreconditionersCreator<>::fastDiagonalizationOp(basis, bc, options);
}

// Constant Poisson operator and quadrature shared by all entities of one shape.
// Free dofs retain tensor lexicographic order, as required by fast diagonalization.
class MMPDEEntitySolver
{
    struct Element
    {
        gsMatrix<> points;
        gsVector<> weights;
    };
public:
    // Interior workers retain their assembly buffers across patches and sweeps.
    struct Workspace
    {
        gsMatrix<> rhs, local, mapped, values, gradient, contribution, freeRhs, next, change;
        gsVector<> residualSquared;
        gsFuncData<> data;
        Workspace() : data(NEED_VALUE | NEED_DERIV | NEED_ACTIVE | SAME_ELEMENT) { }
    };

    explicit MMPDEEntitySolver(const gsBasis<>& basis, real_t quadratureFactor = 2.,
        gsLinearOperator<>::Ptr poisson = gsLinearOperator<>::Ptr())
        : m_basis(basis), m_poisson(give(poisson))
    {
        std::vector<index_t> freeIndex(basis.size(), -1);
        for (index_t i = 0; i < basis.size(); ++i)
        {
            index_t remainder = i;
            bool boundary = false;
            for (index_t d = 0; d < basis.dim(); ++d)
            {
                const index_t size = basis.component(d).size();
                const index_t j = remainder % size;
                remainder /= size;
                boundary = boundary || j == 0 || j == size-1;
            }
            if (!boundary)
            {
                freeIndex[i] = static_cast<index_t>(m_free.size());
                m_free.push_back(i);
            }
        }
        gsExprAssembler<> A(1,1);
        A.setIntegrationDomain(basis.domain());
        auto u = A.getSpace(basis);
        A.initSystem();
        A.assemble(grad(u)*grad(u).tr());
        gsSparseEntries<> ff, fb;
        for (index_t col = 0; col < A.matrix().outerSize(); ++col)
            for (gsSparseMatrix<>::InnerIterator it(A.matrix(), col); it; ++it)
                if (freeIndex[it.row()] >= 0)
                {
                    if (freeIndex[it.col()] >= 0)
                        ff.add(freeIndex[it.row()], freeIndex[it.col()], it.value());
                    else
                        fb.add(freeIndex[it.row()], it.col(), it.value());
                }
        m_lifting.resize(m_free.size(), basis.size());
        m_lifting.setFrom(fb);
        if (!m_free.empty())
        {
            if (basis.dim() == 1)
            {
                gsSparseMatrix<> K(m_free.size(), m_free.size());
                K.setFrom(ff);
                m_edgeSolver.compute(K);
                GISMO_ENSURE(m_edgeSolver.info() == gsEigen::Success, "Edge Poisson factorization failed.");
            }
            else if (!m_poisson)
                m_poisson = makeDirichletPoissonOp(basis, A.options());
        }
        gsGaussRule<> rule(basis, quadratureFactor, 1);
        const auto domain = basis.domain();
        for (auto it = domain->beginAll(); it < domain->endAll(); ++it)
        {
            m_elements.emplace_back();
            Element& e = m_elements.back();
            rule.mapTo(it.lowerCorner(), it.upperCorner(), e.points, e.weights);
        }
    }

    std::pair<real_t,real_t> range(const gsFunction<>& density) const
    {
        gsMatrix<> values;
        density.eval_into(m_basis.anchors(), values);
        real_t lo = values.cwiseAbs().minCoeff(), hi = values.cwiseAbs().maxCoeff();
        for (const auto& e : m_elements)
        {
            density.eval_into(e.points, values);
            lo = std::min(lo, values.cwiseAbs().minCoeff());
            hi = std::max(hi, values.cwiseAbs().maxCoeff());
        }
        return std::make_pair(lo, hi);
    }

    // One Picard step for all coordinates, with a common frozen monitor.
    // Boundary coefficients already contain this sweep's lower-dimensional updates.
    real_t update(gsMatrix<>& coefficients, const gsFunction<>& density,
                  const MMPDEMonitorScale& scale, bool maxCoordinateResidual = false) const
    {
        Workspace workspace;
        return update(coefficients, density, scale, workspace, maxCoordinateResidual);
    }

    real_t update(gsMatrix<>& coefficients, const gsFunction<>& density,
                  const MMPDEMonitorScale& scale, Workspace& workspace,
                  bool maxCoordinateResidual = false) const
    {
        if (m_free.empty())
            return 0.;
        gsMatrix<>& rhs = workspace.rhs;
        rhs.setZero(m_basis.size(), coefficients.cols());
        gsMatrix<>& local = workspace.local;
        gsMatrix<>& mapped = workspace.mapped;
        gsMatrix<>& values = workspace.values;
        gsMatrix<>& gradient = workspace.gradient;
        gsMatrix<>& contribution = workspace.contribution;
        gsFuncData<>& data = workspace.data;
        for (const auto& e : m_elements)
        {
            m_basis.compute(e.points, data);
            local.resize(data.actives.rows(), coefficients.cols());
            for (index_t a = 0; a < local.rows(); ++a)
                local.row(a) = coefficients.row(data.actives(a,0));
            mapped.noalias() = local.transpose()*data.values[0];
            density.eval_into(mapped, values);
            for (index_t q = 0; q < e.points.cols(); ++q)
            {
                gradient.noalias() = data.deriv(q)*local;
                contribution.noalias() = data.deriv(q).transpose()*gradient;
                contribution *= e.weights(q)*(1.-(scale.a*math::abs(values(0,q))+scale.b)/scale.C);
                for (index_t a = 0; a < local.rows(); ++a)
                    rhs.row(data.actives(a,0)) += contribution.row(a);
            }
        }
        gsMatrix<>& freeRhs = workspace.freeRhs;
        freeRhs.resize(m_free.size(), coefficients.cols());
        for (size_t i = 0; i < m_free.size(); ++i)
            freeRhs.row(i) = rhs.row(m_free[i]);
        freeRhs.noalias() -= m_lifting*coefficients;
        gsMatrix<>& next = workspace.next;
        next = coefficients;
        for (index_t d = 0; d < coefficients.cols(); ++d)
        {
            gsMatrix<> solved;
            if (m_basis.dim() == 1)
            {
                solved = m_edgeSolver.solve(freeRhs.col(d));
                GISMO_ENSURE(m_edgeSolver.info() == gsEigen::Success, "Edge Poisson solve failed.");
            }
            else
                m_poisson->apply(freeRhs.col(d), solved);
            GISMO_ENSURE(solved.allFinite(), "Nonfinite MMPDE coordinate update.");
            for (size_t i = 0; i < m_free.size(); ++i)
                next(m_free[i], d) = solved(i);
        }
        gsMatrix<>& change = workspace.change;
        change = next-coefficients;
        gsVector<>& residualSquared = workspace.residualSquared;
        residualSquared.setZero(coefficients.cols());
        for (const auto& e : m_elements)
        {
            m_basis.compute(e.points, data);
            local.resize(data.actives.rows(), change.cols());
            for (index_t a = 0; a < local.rows(); ++a)
                local.row(a) = change.row(data.actives(a,0));
            mapped.noalias() = local.transpose()*data.values[0];
            residualSquared.noalias() += mapped.cwiseProduct(mapped)*e.weights;
        }
        coefficients.swap(next);
        return math::sqrt(maxCoordinateResidual ? residualSquared.maxCoeff() : residualSquared.sum());
    }
private:
    const gsBasis<>& m_basis;
    std::vector<index_t> m_free;
    gsSparseMatrix<> m_lifting;
    mutable gsSparseSolver<>::SimplicialLDLT m_edgeSolver;
    gsLinearOperator<>::Ptr m_poisson;
    std::vector<Element> m_elements;
};
}


//+++++++++++++++++++++++++++
// Constructor implementation
gsAdaptiveMultiPatchBuilder::gsAdaptiveMultiPatchBuilder(const gsMultiPatch<> mapping,
                            index_t numRefine,
                            index_t maxIter,
                            real_t IntensityMAE,
                            index_t numReduce,
                            index_t numElevate,
                            bool exactGeo)
{
    gsInfo<<"\n <>r-refinement ";
    gsInfo<<"\n";
    gsInfo<<"\n";
    if (exactGeo)
        gsInfo << "Exact geometry is used for the boundary of the domain.\n";
    else{
        gsInfo << "Exact geometry is NOT used for the boundary of the domain.\n";
        gsInfo << "/*/*/*/*/*/*/*/*/*/*/Important:::: Use exactGeo = tue to keep the exact boundary!\n";
    }
    gsInfo<<"for more accuracy refine: DoFs > 10^3\n";
    gsInfo<<"\n";
    GISMO_ENSURE(mapping.nPatches() > 0 && (mapping.dim() == 2 || mapping.dim() == 3),
                 "Moving mesh construction requires a nonempty 2D or 3D parameter domain.");

    // All computational coordinates are in [0,1]^d. Store A_p explicitly and
    // represent F_p o A_p exactly by normalizing only a copy's knot coordinates.
    gsMultiPatch<> mp;
    if (mapping.dim() == 2)
        mp.addPatch(gsNurbsCreator<>::BSplineRectangle(0., 0., 1., 1.));
    else
        mp.addPatch(gsNurbsCreator<>::BSplineCube(1., 0., 0., 0.));
    mp.computeTopology();
    this->initial_mapping= mapping;
    for (size_t p = 0; p < mapping.nPatches(); ++p)
    {
        const gsMatrix<> bounds = mapping.basis(p).support();
        GISMO_ENSURE(bounds.rows() == mapping.dim() && bounds.cols() == 2
                     && bounds.allFinite() && (bounds.col(1)-bounds.col(0)).minCoeff() > 0.,
                     "Each input patch must have a finite, nondegenerate parameter box.");
        auto conversion = mp.patch(0).clone();
        for (index_t dir = 0; dir < mapping.dim(); ++dir)
            conversion->coefs().col(dir).array() = bounds(dir,0)
                + (bounds(dir,1)-bounds(dir,0))*conversion->coefs().col(dir).array();
        m_parameterConversion.addPatch(give(conversion));

        gsBasis<>& source = initial_mapping.patch(p).basis().source();
        const bool normalized = mapping.dim() == 2
            ? normalizeParameterBasis<2>(source) : normalizeParameterBasis<3>(source);
        GISMO_ENSURE(normalized,
                     "MAE requires a tensor B-spline or hierarchical tensor basis in 2D or 3D.");
    }
    // basis function for the composition
    gsMultiBasis<> compositionBasis(initial_mapping, false);
    //-------------------------------------------------------------------------------------
    // MAE needs tensor B-splines; for a hierarchy, start from its level-0 grid.
    gsMultiBasis<> dbasis;
    for (size_t p = 0; p < mapping.nPatches(); ++p)
    {
        const gsBasis<> & basis = initial_mapping.basis(p).source(); // Remove rational weights.
        if (const auto * h = dynamic_cast<const gsHTensorBasis<2> *>(&basis))
            dbasis.addBasis(h->tensorLevel(0).clone());
        else if (const auto * h = dynamic_cast<const gsHTensorBasis<3> *>(&basis))
            dbasis.addBasis(h->tensorLevel(0).clone());
        else
        {
            GISMO_ENSURE(dynamic_cast<const gsTensorBSplineBasis<2> *>(&basis)
                         || dynamic_cast<const gsTensorBSplineBasis<3> *>(&basis),
                         "MAE requires a tensor B-spline or hierarchical tensor basis in 2D or 3D.");
            dbasis.addBasis(basis.clone());
        }
    }
    dbasis.setTopology(mapping.topology());
    //... refine basis for convergence
    for(index_t i = 0; i < numRefine; ++i)
    {
        dbasis.uniformRefine();
        compositionBasis.uniformRefine();
    }
    // Reduce degree if possible while maintaining minimum degree of 1
    if (numReduce > 0){
        const index_t reduceDegree = std::min<index_t>(dbasis.degree()-1, numReduce);
        dbasis.degreeDecrease(reduceDegree);
    }
    else if (numElevate > 0){
        // Elevate degree if possible
        dbasis.degreeElevate(numElevate);
    }
    // All patches share one topology-free basis on the unit square (the geometry may glue sides, e.g. closed surfaces)
    if (mapping.nPatches() > 1 || exactGeo)
        dbasis = gsMultiBasis<>(dbasis.basis(0));

    // Store input parameters
    this->m_basis        = dbasis;
    this->mapping_basis  = compositionBasis;
    this->m_maxIter      = maxIter;
    this->m_IntensityMAE = IntensityMAE;
    this->m_exactGeo     = exactGeo;
    this->DoFs           = m_basis.size() * mapping.nPatches();

    gsInfo << "nb patches " << mapping.nPatches() << " Using B-splines of degree " << dbasis.degree() << " DoFs ";

    //--------------------------------------------------
    // Parametric identity on the unit square/cube, independent of the input boxes.
    neumann_id = gsFunctionExpr<>("x","y",2);
    if (dbasis.dim() == 3){
        neumann_id = gsFunctionExpr<>("x","y","z",3);
    }
    this->identity_mp    = mp;

    //--------------------------------------------------
    // Initialize boundary conditions for Monge-Ampere solver
    this->bc_mae.setGeoMap(identity_mp);
    for ( gsMultiPatch<>::const_biterator
            bit = identity_mp.bBegin(); bit != identity_mp.bEnd(); ++bit)
    {
        this->bc_mae.addCondition( *bit, condition_type::neumann, &neumann_id );
    }

    rebuildPoissonOperators();
    gsInfo<<this->DoFs <<"<> \n";
}

void gsAdaptiveMultiPatchBuilder::rebuildPoissonOperators()
{
    const gsBasis<>& basis = m_basis.basis(0);
    gsExprAssembler<> assembler(1,1);
    const gsOptionList& options = assembler.options();
    m_neumannPoisson = gsPatchPreconditionersCreator<>::fastDiagonalizationOp(basis, bc_mae, options, 1e-6);
    m_massInverse = gsPatchPreconditionersCreator<>::massMatrixInvOp(basis, bc_mae, options);
    m_dirichletPoisson = makeDirichletPoissonOp(basis, options);
}


/** \brief Refine every basis uniformly.
 * \param bnumRefine Number of Uniform h-refinement times.
 */
void gsAdaptiveMultiPatchBuilder::uniformRefine(const index_t numRefine)
{
    //--------------------------------------------------
    //refine basis and mapping (as we update mapping coefs/the basis)
    for( index_t i=0; i< numRefine; ++i){
    this->m_basis.uniformRefine();
    this->MAmapping.uniformRefine();
    }

    //------------
    // update DoFs
    this->DoFs      = m_basis.size() * initial_mapping.nPatches();

    rebuildPoissonOperators();
    gsInfo << "<>"<< this->DoFs <<" DoFs after uniRefine <>\n";
}


/** \brief Build and return a density as a MultiPatch object from analytical function
 * \remark (we avoid three compositions (r o F o Psi) here to be r o Psi)
 * \remark In the multipatch case one density patch (on the unit square) is built per geometry patch.
 * \param f density function defined on the physical domaine.
 */
gsMultiPatch<> gsAdaptiveMultiPatchBuilder::buildAnalyticDensity(const gsFunctionExpr<>   &f) const
{
    gsInfo<<"<>density function: ";

    if (this->initial_mapping.nPatches() > 1)
    {
        // Global L2 projection with C0 coupling at the interfaces: the density is continuous across patches
        gsMultiBasis<>::BasisContainer bases;
        for (size_t n = 0; n < this->initial_mapping.nPatches(); ++n)
            bases.push_back(this->m_basis.basis(0).clone().release());
        gsMultiBasis<> mb(bases, this->initial_mapping);

        gsExprAssembler<> Ag(1,1);
        Ag.options().setSwitch("SameElement",false);
        Ag.setIntegrationElements(mb);
        space ug = Ag.getSpace(mb);
        gsBoundaryConditions<> bcEmpty;
        ug.setup(bcEmpty, dirichlet::l2Projection, 0);
        geometryMap Gg = Ag.getMap(this->initial_mapping);
        auto fg        = Ag.getCoeff(f, Gg);
        Ag.initSystem();
        Ag.assemble(ug * ug.tr(), ug * fg.val());

        gsMatrix<> densityVec = gsSparseSolver<>::CGDiagonal().compute(Ag.matrix()).solve(Ag.rhs());
        solution density_sol  = Ag.getSolution(ug, densityVec);
        gsMultiPatch<> density;
        density_sol.extract(density);
        gsInfo<< densityVec.maxCoeff()<< "/"<<densityVec.minCoeff()<<" <>\n";
        return density;
    }

    //! Assemnbler
    gsExprAssembler<> A(1,1);

    // Elements used for numerical integration
    A.setIntegrationElements(this->m_basis);

    //.. Evaluator
    gsExprEvaluator<> ev(A);

    // Set the discretization space
    space u             = A.getSpace(this->m_basis);

    // Solution vector and solution variable
    gsMatrix<> densityVector;
    solution density_sol = A.getSolution(u, densityVector);
    gsMultiPatch<> density;

    for (size_t n = 0; n < this->initial_mapping.nPatches(); ++n)
    {
        // Set the Target geometry map
        geometryMap GLeft   = A.getMap(this->initial_mapping.patch(n));

        // Set the source term with respect to target geometry
        auto ff             = A.getCoeff(f, GLeft);

        //u.setup(bc_mae, dirichlet::l2Projection, 0);
        A.initSystem();
        A.assemble(u* ff.val()); //rhs vector

        // prjection L2 of the composition
        m_massInverse->apply(A.rhs(), densityVector);

        // save density funcrtion as multipatch
        gsMultiPatch<> density_n;
        density_sol.extract(density_n);
        density.addPatch(density_n.patch(0));
        gsInfo<< densityVector.maxCoeff()<< "/"<<densityVector.minCoeff()<<" ";
    }
    gsInfo<<"<>\n";
    return  density;
}


/**
 * \brief Build and return a density as a MultiPatch object from a solution vector using local h-refinement strategies.
 *
 * \remark We construct a new basis for the density function in order to control the mesh distribution over the computational domain.
 * If a given density is defined on an adaptive mesh, it must first be projected to a uniform mesh
 * since the initial mapping will be used in the composition.  (r o F o Psi) to (r o F)
 * \param Hbasis Basis functions where the PDE solution is defined.
 * \param elMarked Vector containing the marked elements.
 * \param setRhogrid If 0, the density is reset to zero before adding the error distribution; otherwise, the error is accumulated.
 * \param setRhoZero Density initialization flag: if 0, the density is set to zero; otherwise, it is set to a user-defined value (fixed here to 0.75).
 */
gsMultiPatch<> gsAdaptiveMultiPatchBuilder::buildDensity(const gsMultiBasis<> Hbasis, const  std::vector<bool> elMarked, const index_t setRhogrid, const index_t setRhoZero) const
{
    gsInfo<<"<>density function";

    // ... basis_0 of degree 0 to represent error as a piecewise constant function
    const size_t nP = this->initial_mapping.nPatches();
    GISMO_ENSURE(Hbasis.nBases() == nP, "One marking basis per geometry patch is required.");
    GISMO_ENSURE(elMarked.size() == Hbasis.totalElements(),
                 "One marking flag per element is required.");
    // one unit-square basis per patch, not coupled across interfaces (piecewise constants are discontinuous)
    gsMultiBasis<>::BasisContainer bases0;
    for (size_t pn=0; pn < nP; ++pn)
        bases0.push_back(identity_mp.basis(0).clone().release());
    gsMultiBasis<> basis_0(bases0, gsBoxTopology(identity_mp.domainDim(), nP));
    basis_0.uniformRefine(setRhogrid);
    while (basis_0.basis(0).size() <= std::min<index_t>( this->m_basis.basis(0).size(), Hbasis.size()/static_cast<index_t>(nP))) // refine until having enough resolution for error representation
        basis_0.uniformRefine();

    // ... We want each element to be reprensted by one basis for all patches
    for (size_t pn=0; pn < nP; ++pn )
    {
    for( index_t i_dir=0; i_dir<basis_0.dim(); ++i_dir){
       basis_0.basis(pn).degreeDecrease(basis_0.basis(pn).degree(i_dir),i_dir);
       }
    }
    gsInfo << " Using degree "<< basis_0.basis(0).size() <<"DoFs for Piecewise Cst rho";
    // ...
    gsExprAssembler<> A_0(1,1);
    // Elements used for numerical integration
    A_0.setIntegrationElements(basis_0);
    // Set the discretization space
    space u_0          = A_0.getSpace(basis_0);
    A_0.initSystem();

    gsInfo << "~";
    const index_t numCoeffs = A_0.rhs().rows();
    this->errorVector.setZero(numCoeffs, 1);
    gsVector<> ElmAccuNmb = gsVector<>::Ones(numCoeffs);
    solution error_sol = A_0.getSolution(u_0, errorVector);

    //------------------------------------------------------
    // piecewise density construction from error distribution
    // globalCount: counter for the current global element index
    size_t globalCount = 0;
    const index_t nDofs0 = basis_0.basis(0).size();
    for (size_t pn=0; pn < nP; ++pn )// for all patches
    {
        // for all elements in patch pn
        typename gsBasis<>::domainIter domIt =  // add patchInd to domainiter ?
            Hbasis.basis(pn).domain()->beginAll();
        typename gsBasis<>::domainIter domItEnd =  // add patchInd to domainiter ?
            Hbasis.basis(pn).domain()->endAll();
        for (; domIt<domItEnd; ++domIt )
        {
            if( elMarked[ globalCount++ ] ){ // refine this element ?
                // dof index in the basis_0 (patches are stored one after another)
                auto gIndex = static_cast<index_t>(pn)*nDofs0 + basis_0.basis(pn).elementIndex(domIt.centerPoint());
                if (setRhoZero==0){
                    // add the error value to the density function
                    this->errorVector( gIndex) = 0.75;
                }
                else {
                    // accumulate the error value to the density function
                    this->errorVector( gIndex)  += pow(0.75, ElmAccuNmb( gIndex));//G series: sum = 3
                    ElmAccuNmb( gIndex) += 1.;
                }
            }
        }
    }
    //  End error as a function
    gsMultiPatch<> error_ml;
    error_sol.extract(error_ml);

    //------------------------------------------------------------------------
    // smoothing part of the error: we project density into more regular space
    //------------------------------------------------------------------------

    //! [Problem setup]
    gsExprAssembler<> A(1,1);
    // Elements used for numerical integration
    A.setIntegrationElements(this->m_basis);
    A.options().setSwitch("SameElement",false);

    // Set the discretization space
    space u             = A.getSpace(this->m_basis);
    // Solution vector and solution variable
    gsMatrix<> densityVector;
    solution density_sol = A.getSolution(u, densityVector);
    gsMultiPatch<> density;

    for (size_t pn=0; pn < nP; ++pn)
    {
    A.initSystem();

    auto rho             = A.getCoeff(error_ml.patch(pn));
    A.assemble(u * rho); //rhs vector
    //... density function in this case is in adaptive mesh means r o F o Psi
    m_massInverse->apply(A.rhs(), densityVector);
    gsInfo << ".";

    if (!MAmapping.empty()){
    //-------------------------------------------------------------------------------------------------
    // If a given density is defined on an adaptive mesh, it must first be projected to a uniform mesh
    // since the initial mapping will be used in the composition.  (r o F o Psi) to (r o F)
    //-------------------------------------------------------------------------------------------------

    // Use the actual shared basis; the MAE/MMPDE mapping need not be a NURBS.
    const gsBasis<>& basis = MAmapping.patch(pn).basis();
    gsMatrix<> rhsVector;
    if (basis.dim() == 2)
        assemble_rhsvector_2d(basis, MAmapping.patch(pn).coefs(), densityVector, rhsVector);
    else
        assemble_rhsvector_3d(basis, MAmapping.patch(pn).coefs(), densityVector, rhsVector);
    m_massInverse->apply(rhsVector, densityVector);
    gsInfo << ".";
    }
    gsInfo <<densityVector.minCoeff()<<"/"<<densityVector.maxCoeff() << ".";
    gsMultiPatch<> density_n;
    density_sol.extract(density_n);
    density.addPatch(density_n.patch(0));
    }
    gsInfo<<"<>\n";
    return  density;
}

/**
 * \brief Build a Monge–Ampère mapping from a density function and store it in MAmapping.
 *
 * \remark We solve iteratively the regularized Monge–Ampère equation
 * \f[ -\Delta \psi + 10^{-6}\psi = \left( \det(\nabla^2 \psi) - \rho(\psi) \right)^{1/d},  \f]
 * using a Picard iterative scheme.
 *
 * \param density Density function defined on the computational domain
 *                (otherwise the composition must be projected).
 * \return Whether a candidate passed the numerical checks and was stored.
 */
bool gsAdaptiveMultiPatchBuilder::buildMultiPatch(const gsMultiPatch<> &density) const
{
    m_lastConverged = false;
    GISMO_ENSURE(m_maxIter >= 0, "Picard update budget must be nonnegative.");
    SampledJacobianRange jacobian;
    if (m_maxIter > 0 && !MAmapping.empty() && !checkSampledJacobian(MAmapping, jacobian))
        return false;
    if (this->m_exactGeo || this->initial_mapping.nPatches() > 1)
        return this->m_basis.dim() == 3 ? buildMultiPatchMMPDE3D(density)
                                        : buildMultiPatchMMPDE(density);

    // Target mapping
    gsMultiPatch<> Psi;
    gsInfo<<"<> Picard iterations";

    // initialize timing
    double slv_time(0);
    gsStopwatch timer;
    timer.restart();

    //! [Problem setup] Assembler
    gsExprAssembler<> A(1,1);
    A.options().setSwitch("SameElement",false);

    // Elements used for numerical integration
    A.setIntegrationElements(this->m_basis);
    gsExprEvaluator<> ev(A);

    // Set the geometry map
    geometryMap G    = A.getMap(identity_mp);

    // Set the discretization space
    space u          = A.getSpace(this->m_basis);

    // Set pow for BFO method dim in parameteric domain
    auto IGdim       = G.domainDim();

    // Set factor for BFO method
    auto gammaMAE    = factorial(G.domainDim());

    // Solution vector and solution variable
    gsMatrix<> solVector;
    solution u_sol   = A.getSolution(u, solVector);

    // Solution vector and solution for projecting each direction of mapping
    gsMatrix<> vsolVector;
    solution v_sol   = A.getSolution(u, vsolVector);

    // ---- manipulation of density function ----
    auto rho         = A.getCoeff(density);
    auto empldensity = (ev.max(abs(rho.val()))-ev.min(abs(rho.val())));
    real_t  int_uh_0 = 0.;
    real_t  int_uh_1 = 1.;

    if (empldensity < 1e-5|| this->m_IntensityMAE <= 1. )
    {
        gsInfo << " rho = 1.~~";
    }
    else{
        int_uh_0     = (this->m_IntensityMAE-1.)/empldensity;
        int_uh_1     = (ev.max(abs(rho.val()))-this->m_IntensityMAE*ev.min(abs(rho.val())))/empldensity;
    }
    real_t maxrho    = ev.max(int_uh_0*abs(rho.val()) + int_uh_1);
    // ......... End initialization for density.........

    // Initialize the system :  identity mapping as initial guess
    A.initSystem();

    // Compute the Neumann terms defined on physical space
    auto g_N         = A.getBdrFunction(G);

    //.. for compatibility: induced from laplace with pure Neumann boundary conditions
    auto Neumann_Int = ev.integralBdrBc(bc_mae.get("Neumann"), g_N.tr() * nv(G) );

    //... nromalisation of density function
    auto CoeffDensity= ev.integral((int_uh_0*abs(rho.val()) + int_uh_1));

    //... Compute the system matrix and right-hand side Monge-Ampere eqaution
    auto ExprMAE     = pow(pow(IGdim,IGdim)-gammaMAE+gammaMAE * CoeffDensity/(int_uh_0*abs(rho.val()) + int_uh_1), 1./IGdim);

    // compute conductivity coefficient : related to pure numann bd conditions
    auto CoeffCond   = Neumann_Int/ev.integral(ExprMAE);

    //Assemble rhs vector pof MAE-BFO method
    A.assemble(u*  CoeffCond * (-1.)*ExprMAE);

    // Compute the Neumann terms defined on physical space
    A.assembleBdr(bc_mae.get("Neumann"), u * g_N.tr() * nv(G) );

    gsInfo<< "." <<std::flush;// Assemblying done
    m_neumannPoisson->apply(A.rhs(), solVector);
    gsInfo<< "." <<std::flush; // Linear solving done

    if(MAmapping.empty()){

        // Initial guess for the gradient of potential function
        A.initSystem(IGdim);
        // Obtain control points for the gradient of Psi
        A.assemble(u * grad(u_sol));
        timer.restart();
        m_massInverse->apply(A.rhs().col(0), vsolVector);
        slv_time        += timer.stop();
        v_sol.extract(Psi);
        for(index_t Mp=0; Mp<identity_mp.dim(); ++Mp){
            gsMultiPatch<> PsiPsitp_temp;
            timer.restart();
            m_massInverse->apply(A.rhs().col(Mp), vsolVector);
            slv_time        += timer.stop();
            v_sol.extract(PsiPsitp_temp);
            Psi.embed(Mp+1);
            Psi.patch(0).coefs().col(Mp) = PsiPsitp_temp.patch(0).coefs().col(0);
        }
    // // ... correct boundary
    setBoundaryControlPointsAlongNormal(Psi);
    }
    else
        Psi = MAmapping;

    // Picard loop
    auto  sv0 = solVector;
    solution u_lsol = A.getSolution(u, sv0);
    index_t updates = 0;
    bool converged = false;
    while (updates < m_maxIter)
    {
        std::cout << "\r" << std::string(20,' ') << "\r<> Picard Iteration: " << updates + 1 << std::flush;

        //.. geometry map under update
        geometryMap PP    = A.getMap(Psi);

        //... density in new optimized mesh
        const auto mappedRho = A.getCoeff(density, PP);

        // Initialize the system
        A.initSystem();

        // The 2D expression is nonnegative for a symmetric Hessian and a
        // positive monitor. The projected map's Jacobian need not be symmetric.
        const auto radicand = pow(div(PP).val(), IGdim) - gammaMAE*jac(PP).det()
                            + gammaMAE*CoeffDensity/(int_uh_0*abs(mappedRho.val()) + int_uh_1);
        const real_t minimumRadicand = ev.min(radicand);
        if (!math::isfinite(minimumRadicand) || minimumRadicand < 0.)
        {
            gsWarn << "Monge-Ampere Picard update rejected: minimum sampled radicand = "
                   << minimumRadicand << ".\n";
            return false;
        }
        const auto picardRoot = pow(radicand, 1./IGdim);
        const real_t IntegDensity = ev.integral(picardRoot);
        if (!math::isfinite(IntegDensity) || IntegDensity <= 0.)
        {
            gsWarn << "Monge-Ampere Picard update rejected: invalid radicand normalization.\n";
            return false;
        }
        CoeffCond = Neumann_Int/IntegDensity;

        // Update rhs of MAE-BFO method
        A.assemble(u * CoeffCond * (-1.) * picardRoot);//rhs vector

        // Compute the Neumann terms defined on physical space
        A.assembleBdr(bc_mae.get("Neumann"), u * g_N.tr() * nv(G) );

        // gsInfo<< " ." <<std::flush;// Assemblying done
        m_neumannPoisson->apply(A.rhs(), solVector);

        // ... compute error and residual
        auto l2Res        = math::sqrt(ev.integral( ( grad(u_sol)-grad(u_lsol)).sqNorm()  ));
        sv0               = solVector;

        A.initSystem(IGdim);
        // Apply this Picard update before testing convergence or the iteration limit.
        A.assemble(u * grad(u_sol));
        for(index_t Mp=0; Mp<identity_mp.dim(); ++Mp){
            gsMultiPatch<> PsiPsitp_temp;
            timer.restart();
            m_massInverse->apply(A.rhs().col(Mp), vsolVector);
            slv_time  += timer.stop();
            v_sol.extract(PsiPsitp_temp);
            Psi.patch(0).coefs().col(Mp) = PsiPsitp_temp.patch(0).coefs().col(0);
        }
        setBoundaryControlPointsAlongNormal(Psi);

        ++updates;
        converged = l2Res < tolMAE;
        if (converged || updates == m_maxIter)
        {
            auto L2MAE = math::sqrt(ev.integral( pow( 1. - (int_uh_0*abs(mappedRho.val()) + int_uh_1)*jac(PP).det()/CoeffDensity,2) ));
            gsInfo << ". L2_res: " << std::scientific << l2Res
                   << ". L2_err: " << L2MAE << ". max(rho): " << maxrho;
            break;
        }
    }
    if (!checkSampledJacobian(Psi, jacobian))
        return false;
    Psi.computeTopology();
    this->MAmapping = give(Psi);
    m_lastConverged = converged;
    timer.stop();
    gsInfo << ". Niter: " << updates << ". Map accepted (" << picardStopReason(updates, converged) << ")"
           << ". min(Jac): " << std::scientific << jacobian.minimum
           << ". max(Jac): " << jacobian.maximum << ". CPU-time: " << slv_time << "<>\n";
    return true;
}

/**
 * \brief Multipatch version of buildMultiPatch(): one adaptive mapping of the unit square per patch.
 *
 * \remark Each Picard sweep updates the 1D edge mappings once, synchronizes shared interfaces,
 * then updates the 2D interiors using the current edges as Dirichlet data.
 * Each coordinate of the mapping solves a Poisson-type problem weighted by the (scaled) density, with Picard iterations.
 * \param density One density patch (on the unit square) per geometry patch.
 */
bool gsAdaptiveMultiPatchBuilder::buildMultiPatchMMPDE(const gsMultiPatch<> &density) const
{
    const index_t nP = this->initial_mapping.nPatches();
    GISMO_ENSURE(static_cast<index_t>(density.nPatches()) == nP, "One density patch per geometry patch is required.");
    const bool reuseMapping = !MAmapping.empty();
    GISMO_ENSURE(!reuseMapping || static_cast<index_t>(MAmapping.nPatches()) == nP,
                 "Previous mapping must have one patch per geometry patch.");
    const auto* tensor = dynamic_cast<const gsTensorBSplineBasis<2>*>(&m_basis.basis(0));
    GISMO_ENSURE(tensor, "2D MMPDE requires a tensor B-spline basis.");
    const auto& B = *tensor;

    // Each shared edge is solved in the first side's coordinates, then copied.
    // Validate the traces before allocating or updating any edge coefficients.
    std::vector<std::array<const boundaryInterface*,4> > firstInterface(nP);
    std::vector<std::array<bool,4> > isSecond(nP), adaptEdge(nP);
    for (const auto& interface : initial_mapping.interfaces())
    {
        checkInterfaceTrace(B, interface);
        const patchSide first = interface.first(), second = interface.second();
        firstInterface[first.patch][first.index()-1] = &interface;
        isSecond[second.patch][second.index()-1] = true;
    }

    gsInfo<<"<> Multipatch Picard iterations";

    gsStopwatch timer;

    gsExprAssembler<> A(1,1);
    A.options().setSwitch("SameElement",false);
    A.setIntegrationElements(this->m_basis);
    gsExprEvaluator<> ev(A);
    geometryMap G = A.getMap(identity_mp);
    // ---- scaling of the density to the range [1, m_IntensityMAE] over all patches ----
    real_t rmax = std::numeric_limits<real_t>::lowest();
    real_t rmin = std::numeric_limits<real_t>::max();
    for (index_t n = 0; n < nP; ++n)
    {
        auto r = A.getCoeff(density.patch(n), G);
        rmax   = std::max<real_t>(rmax, ev.max(abs(r.val())));
        rmin   = std::min<real_t>(rmin, ev.min(abs(r.val())));
    }
    const gsMatrix<> bsup = B.support();
    const gsMatrix<> grid = B.anchors();
    const gsMatrix<> idCoefs = B.interpolateData(grid, grid)->coefs();

    // Start edges and interiors from the same mapping.
    gsMultiPatch<> Psi;
    if (reuseMapping)
        Psi = MAmapping;
    else
        for (index_t n = 0; n < nP; ++n)
            Psi.addPatch(B.makeGeometry(idCoefs));
    for (index_t n = 0; n < nP; ++n)
        GISMO_ENSURE(Psi.patch(n).coefsSize() == B.size(),
                     "Previous mapping must use the current moving mesh basis.");

    std::vector<std::array<gsMatrix<>,4> > edge(nP);
    std::vector<std::array<MMPDEMonitorScale,4> > edgeScale(nP);
    for (index_t n = 0; n < nP; ++n)
        for (index_t s = 1; s <= 4; ++s)
        {
            const index_t dir = (s <= 2) ? 1 : 0;
            const gsMatrix<index_t> bnd = B.boundary(boxSide(s));
            const auto* interface = firstInterface[n][s-1];
            const bool fixed = m_exactGeo && !interface && !isSecond[n][s-1];
            edge[n][s-1].resize(bnd.size(), 1);
            for (index_t i = 0; i < bnd.size(); ++i)
                edge[n][s-1](i) = fixed ? idCoefs(bnd(i), dir)
                                        : Psi.patch(n).coefs()(bnd(i), dir);
            adaptEdge[n][s-1] = !fixed && !isSecond[n][s-1];
            if (!adaptEdge[n][s-1])
                continue;

            // Density is fixed during this call, so edge scaling is computed once.
            const EdgeMonitor rho(density, patchSide(n, boxSide(s)), interface);
            const gsBasis<>& b1 = B.component(dir);
            gsMatrix<> values;
            rho.eval_into(gsPointGrid<real_t>(bsup(dir,0), bsup(dir,1), 20*b1.size()), values);
            edgeScale[n][s-1] = MMPDEMonitorScale(values.minCoeff(), values.maxCoeff(), m_IntensityMAE);
        }

    // The two edge stiffness matrices and solvers are reused in every sweep.
    std::array<gsSparseMatrix<>,2> edgeK, edgeKff;
    std::array<gsSparseSolver<>::CGDiagonal,2> edgeSolver;
    for (index_t dir = 0; dir < 2; ++dir)
    {
        const index_t size = B.component(dir).size();
        edgeK[dir] = assembleStiffness(B.component(dir));
        edgeKff[dir] = edgeK[dir].block(1, 1, size-2, size-2);
        edgeSolver[dir].compute(edgeKff[dir]);
        edgeSolver[dir].setTolerance(1e-14);
    }

    // Perform exactly one 1D Picard update from the current edge coefficients.
    auto updateEdge = [&](const index_t n, const index_t s) -> real_t
    {
        const index_t dir = (s <= 2) ? 1 : 0;
        const gsBasis<>& b1 = B.component(dir);
        const index_t size = b1.size();
        gsMatrix<>& c = edge[n][s-1];
        const auto& scale = edgeScale[n][s-1];
        const EdgeMonitor rho(density, patchSide(n, boxSide(s)), firstInterface[n][s-1]);
        gsGeometry<>::uPtr phi = b1.makeGeometry(c);

        gsExprAssembler<> A1(1,1);
        A1.setIntegrationDomain(b1.domain());
        A1.options().setSwitch("SameElement",false);
        space u1 = A1.getSpace(b1);
        solution u_sol = A1.getSolution(u1, c);
        geometryMap PP = A1.getMap(*phi);
        auto frho = A1.getCoeff(rho, PP);
        A1.initSystem();
        A1.assemble(grad(u1) * (1.-(scale.a*frho.val()+scale.b)/scale.C) * grad(u_sol).tr());

        gsMatrix<> rhs(size-2, 1);
        for (index_t i = 1; i < size-1; ++i)
            rhs(i-1) = A1.rhs()(i) - edgeK[dir].coeff(i,0)*bsup(dir,0)
                                  - edgeK[dir].coeff(i,size-1)*bsup(dir,1);
        gsMatrix<> next(size, 1);
        next(0) = bsup(dir,0);
        next(size-1) = bsup(dir,1);
        next.block(1, 0, size-2, 1) = edgeSolver[dir].solve(rhs);
        const real_t change = (next-c).norm();
        c = next;
        return change;
    };

    // Match the expression assembler's original p+1 Gauss rule and coordinate-
    // wise residual, while keeping all interior assembly buffers local to a task.
    MMPDEEntitySolver interiorSolver(B, A.options().getReal("quA"), m_dirichletPoisson);
    std::vector<MMPDEEntitySolver::Workspace> interiorWorkspace(interiorWorkers(nP));
    const MMPDEMonitorScale interiorScale(rmin, rmax, m_IntensityMAE);

    real_t res = 0., edgeRes = 0.;
    index_t ip = 0;
    bool converged = false;
    while (ip < m_maxIter)
    {
        // 1. Move each independent edge once.
        edgeRes = 0.;
        for (index_t n = 0; n < nP; ++n)
            for (index_t s = 1; s <= 4; ++s)
                if (adaptEdge[n][s-1])
                    edgeRes = std::max(edgeRes, updateEdge(n, s));

        // 2. Give both sides of an interface the same edge distribution.
        for (const auto& interface : initial_mapping.interfaces())
        {
            const patchSide fir = interface.first(), sec = interface.second();
            const index_t dir = 1-fir.direction();
            const gsMatrix<> & cf = edge[fir.patch][fir.index()-1];
            if (interface.dirOrientation(fir, dir))
                edge[sec.patch][sec.index()-1] = cf;
            else
                edge[sec.patch][sec.index()-1] = (bsup(dir,0)+bsup(dir,1)) - cf.colwise().reverse().array();
        }

        // 3. Refresh Dirichlet data and the boundary of the current mapping.
        for (index_t n = 0; n < nP; ++n)
            for (index_t s = 1; s <= 4; ++s)
            {
                const index_t dir = (s <= 2) ? 1 : 0;
                const real_t normal = bsup(1-dir, (s % 2 == 1) ? 0 : 1);
                const gsMatrix<index_t> bnd = B.boundary(boxSide(s));
                for (index_t i = 0; i < bnd.size(); ++i)
                {
                    Psi.patch(n).coefs()(bnd(i), 0) = (dir == 0) ? edge[n][s-1](i) : normal;
                    Psi.patch(n).coefs()(bnd(i), 1) = (dir == 1) ? edge[n][s-1](i) : normal;
                }
            }

        // 4. Move each interior once; stop only when edges and interiors settle.
        res = updatePatchInteriors(nP, interiorWorkspace.size(), [&](index_t n, index_t worker)
        {
            return interiorSolver.update(Psi.patch(n).coefs(), density.patch(n), interiorScale,
                                         interiorWorkspace[worker], true);
        });
        ++ip;
        converged = std::max(res, edgeRes) < tolMAE;
        if (converged)
            break;
    }

    SampledJacobianRange jacobian;
    if (!checkSampledJacobian(Psi, jacobian))
        return false;
    Psi.interfaces() = this->initial_mapping.interfaces();
    Psi.boundaries() = this->initial_mapping.boundaries();
    this->MAmapping = give(Psi);
    m_lastConverged = converged;
    gsInfo << ". Niter: " << ip << ". Map accepted (" << picardStopReason(ip, converged) << ")";
    if (ip > 0)
        gsInfo << ". L2_res: " << std::scientific << res << ". edge_res: " << edgeRes;
    gsInfo << ". min(Jac): " << std::scientific << jacobian.minimum
           << ". max(Jac): " << jacobian.maximum << ". CPU-time: " << timer.stop() << "<>\n";
    return true;
}


/**
 * \brief One hierarchical Picard sweep updates 1D edges, 2D faces, then 3D interiors.
 * Shared entities are solved once in an owner's coordinates and copied with the
 * interface's signed coordinate permutation. Exterior traces stay at identity
 * when exactGeo is requested, including edges incident to an exterior face.
 */
bool gsAdaptiveMultiPatchBuilder::buildMultiPatchMMPDE3D(const gsMultiPatch<> &density) const
{
    const auto* tensor = dynamic_cast<const gsTensorBSplineBasis<3>*>(&m_basis.basis(0));
    GISMO_ENSURE(tensor, "3D MMPDE requires a tensor B-spline basis.");
    const auto& B = *tensor;
    const index_t nP = initial_mapping.nPatches();
    GISMO_ENSURE(static_cast<index_t>(density.nPatches()) == nP,
                 "One density patch per geometry patch is required.");
    const gsMatrix<> support = B.support();
    std::array<index_t,3> sizes;
    for (index_t d = 0; d < 3; ++d)
    {
        sizes[d] = B.component(d).size();
        GISMO_ENSURE(math::abs(support(d,0)) < 1e-12 && math::abs(support(d,1)-1.) < 1e-12,
                     "3D MMPDE requires the unit cube as parameter domain.");
        GISMO_ENSURE(B.degree(d) >= 1 && !B.component(d).isPeriodic(),
                     "3D MMPDE requires nonperiodic B-splines of degree at least one.");
        const auto& knots = B.knots(d);
        for (index_t i = 0; i <= B.degree(d); ++i)
            GISMO_ENSURE(knots[i] == 0. && knots[knots.size()-1-i] == 1.,
                         "3D MMPDE requires clamped knot vectors.");
    }
    const gsMatrix<> anchors = B.anchors();
    const gsMatrix<> identity = B.interpolateData(anchors, anchors)->coefs();
    gsMultiPatch<> Psi;
    if (MAmapping.empty())
        for (index_t p = 0; p < nP; ++p)
            Psi.addPatch(B.makeGeometry(identity));
    else
        Psi = MAmapping;
    GISMO_ENSURE(static_cast<index_t>(Psi.nPatches()) == nP,
                 "Previous mapping must have one patch per geometry patch.");
    for (index_t p = 0; p < nP; ++p)
    {
        GISMO_ENSURE(Psi.patch(p).parDim() == 3 && Psi.patch(p).targetDim() == 3
                     && Psi.patch(p).coefsSize() == B.size(),
                     "Previous mapping must use the current 3D moving mesh basis.");
        const auto* previousBasis = dynamic_cast<const gsTensorBSplineBasis<3>*>(&Psi.patch(p).basis());
        GISMO_ENSURE(previousBasis, "Previous mapping must use a tensor B-spline basis.");
        for (index_t d = 0; d < 3; ++d)
            GISMO_ENSURE(previousBasis->knots(d) == B.knots(d), "Previous moving mesh knot vectors changed.");
        GISMO_ENSURE(density.patch(p).domainDim() == 3 && density.patch(p).targetDim() == 1,
                     "3D MMPDE requires scalar volume densities.");
    }

    auto flatIndex = [&](const std::array<index_t,3>& ijk)
    { return ijk[0]+sizes[0]*(ijk[1]+sizes[1]*ijk[2]); };
    struct Edge
    {
        index_t patch, direction;
        std::array<index_t,3> fixed;
        std::vector<index_t> indices;
        bool fixedGeometry = false;
    };
    std::vector<std::array<bool,6> > interfaceFace(nP), secondFace(nP);
    for (const auto& face : initial_mapping.interfaces())
    {
        checkInterfaceTrace(B, face);
        interfaceFace[face.first().patch][face.first().index()-1] = true;
        interfaceFace[face.second().patch][face.second().index()-1] = true;
        secondFace[face.second().patch][face.second().index()-1] = true;
    }
    std::vector<Edge> edges;
    for (index_t p = 0; p < nP; ++p)
        for (index_t dir = 0; dir < 3; ++dir)
            for (index_t mask = 0; mask < 4; ++mask)
            {
                Edge edge;
                edge.patch = p;
                edge.direction = dir;
                edge.fixed.fill(0);
                index_t bit = 0;
                std::array<index_t,3> ijk;
                for (index_t d = 0; d < 3; ++d)
                    if (d != dir)
                    {
                        edge.fixed[d] = (mask >> bit++) & 1;
                        ijk[d] = edge.fixed[d]*(sizes[d]-1);
                        edge.fixedGeometry = edge.fixedGeometry ||
                            (m_exactGeo && !interfaceFace[p][2*d+edge.fixed[d]]);
                    }
                for (index_t i = 0; i < sizes[dir]; ++i)
                {
                    ijk[dir] = i;
                    edge.indices.push_back(flatIndex(ijk));
                }
                edges.push_back(edge);
            }

    // Connected components include every copy of an edge, even at multi-patch junctions.
    std::vector<std::vector<std::pair<index_t,bool> > > neighbors(edges.size());
    for (const auto& face : initial_mapping.interfaces())
    {
        const patchSide first = face.first(), second = face.second();
        for (index_t i = 12*first.patch; i < 12*(first.patch+1); ++i)
        {
            const Edge& edge = edges[i];
            if (edge.direction == first.direction()
                || edge.fixed[first.direction()] != static_cast<index_t>(first.parameter()))
                continue;
            const index_t dir = face.dirMap(first, edge.direction);
            std::array<index_t,3> fixed;
            fixed[second.direction()] = second.parameter();
            for (index_t d = 0; d < 3; ++d)
                if (d != first.direction() && d != edge.direction)
                    fixed[face.dirMap(first,d)] = face.dirOrientation(first,d) ? edge.fixed[d] : 1-edge.fixed[d];
            index_t mask = 0, bit = 0;
            for (index_t d = 0; d < 3; ++d)
                if (d != dir)
                    mask |= fixed[d] << bit++;
            const index_t j = 12*second.patch+4*dir+mask;
            const bool reversed = !face.dirOrientation(first, edge.direction);
            neighbors[i].emplace_back(j, reversed);
            neighbors[j].emplace_back(i, reversed);
        }
    }
    std::vector<std::vector<std::pair<index_t,bool> > > edgeGroups;
    std::vector<index_t> orientation(edges.size(), -1);
    for (index_t i = 0; i < static_cast<index_t>(edges.size()); ++i)
    {
        if (orientation[i] >= 0)
            continue;
        edgeGroups.emplace_back();
        std::queue<index_t> pending;
        pending.push(i);
        orientation[i] = 0;
        while (!pending.empty())
        {
            const index_t current = pending.front();
            pending.pop();
            edgeGroups.back().emplace_back(current, orientation[current] != 0);
            for (const auto& next : neighbors[current])
            {
                const index_t sign = orientation[current] ^ static_cast<index_t>(next.second);
                if (orientation[next.first] < 0)
                {
                    orientation[next.first] = sign;
                    pending.push(next.first);
                }
                else
                    GISMO_ENSURE(orientation[next.first] == sign, "Inconsistent shared-edge orientations.");
            }
        }
    }

    std::array<std::unique_ptr<MMPDEEntitySolver>,3> edgeSolver, faceSolver;
    std::array<gsBasis<>::uPtr,3> faceBasis;
    for (index_t d = 0; d < 3; ++d)
    {
        edgeSolver[d].reset(new MMPDEEntitySolver(B.component(d)));
        faceBasis[d] = B.boundaryBasis(boxSide(2*d+1));
        faceSolver[d].reset(new MMPDEEntitySolver(*faceBasis[d]));
    }
    MMPDEEntitySolver volumeSolver(B, 2., m_dirichletPoisson);
    std::vector<MMPDEEntitySolver::Workspace> interiorWorkspace(interiorWorkers(nP));
    std::vector<MMPDEMonitorScale> edgeScale, faceScale;
    for (const auto& group : edgeGroups)
    {
        const Edge& owner = edges[group.front().first];
        VolumeTraceDensity rho(density.patch(owner.patch), {owner.direction}, owner.fixed);
        const auto range = edgeSolver[owner.direction]->range(rho);
        edgeScale.emplace_back(range.first, range.second, m_IntensityMAE);
    }
    real_t lo = std::numeric_limits<real_t>::max(), hi = std::numeric_limits<real_t>::lowest();
    for (index_t p = 0; p < nP; ++p)
    {
        const auto range = volumeSolver.range(density.patch(p));
        lo = std::min(lo, range.first);
        hi = std::max(hi, range.second);
        for (index_t s = 0; s < 6; ++s)
        {
            const index_t normal = s/2;
            std::vector<index_t> directions;
            for (index_t d = 0; d < 3; ++d)
                if (d != normal) directions.push_back(d);
            std::array<index_t,3> fixed = {{0,0,0}};
            fixed[normal] = s%2;
            VolumeTraceDensity rho(density.patch(p), directions, fixed);
            const auto faceRange = faceSolver[normal]->range(rho);
            faceScale.emplace_back(faceRange.first, faceRange.second, m_IntensityMAE);
        }
    }
    const MMPDEMonitorScale volumeScale(lo, hi, m_IntensityMAE);
    gsStopwatch timer;
    timer.restart();
    real_t edgeRes = 0., faceRes = 0., volumeRes = 0.;
    index_t iteration = 0;
    bool converged = false;
    for (; iteration < m_maxIter; )
    {
        // 1. One update per global edge; fixed exterior geometry wins at junctions.
        edgeRes = 0.;
        for (size_t g = 0; g < edgeGroups.size(); ++g)
        {
            const auto& group = edgeGroups[g];
            const Edge& owner = edges[group.front().first];
            bool fixed = false;
            for (const auto& member : group)
                fixed = fixed || edges[member.first].fixedGeometry;
            gsMatrix<> c(owner.indices.size(), 1);
            for (size_t i = 0; i < owner.indices.size(); ++i)
                c(i) = (fixed ? identity : Psi.patch(owner.patch).coefs())(owner.indices[i], owner.direction);
            c(0) = 0.;
            c(c.rows()-1) = 1.;
            if (!fixed)
            {
                VolumeTraceDensity rho(density.patch(owner.patch), {owner.direction}, owner.fixed);
                edgeRes = std::max(edgeRes, edgeSolver[owner.direction]->update(c, rho, edgeScale[g]));
            }
            for (const auto& member : group)
            {
                const Edge& edge = edges[member.first];
                for (size_t i = 0; i < edge.indices.size(); ++i)
                {
                    Psi.patch(edge.patch).coefs().row(edge.indices[i]) = identity.row(edge.indices[i]);
                    Psi.patch(edge.patch).coefs()(edge.indices[i], edge.direction) =
                        member.second ? 1.-c(c.rows()-1-i) : c(i);
                }
            }
        }

        // 2. One face update with this sweep's edges as Dirichlet data.
        faceRes = 0.;
        for (index_t p = 0; p < nP; ++p)
            for (index_t s = 0; s < 6; ++s)
            {
                if (secondFace[p][s])
                    continue;
                const index_t normal = s/2;
                const gsMatrix<index_t> indices = B.boundary(boxSide(s+1));
                if (m_exactGeo && !interfaceFace[p][s])
                {
                    for (index_t i = 0; i < indices.size(); ++i)
                        Psi.patch(p).coefs().row(indices(i)) = identity.row(indices(i));
                    continue;
                }
                std::vector<index_t> directions;
                for (index_t d = 0; d < 3; ++d)
                    if (d != normal) directions.push_back(d);
                gsMatrix<> c(indices.size(), 2);
                for (index_t i = 0; i < indices.size(); ++i)
                    for (index_t d = 0; d < 2; ++d)
                        c(i,d) = Psi.patch(p).coefs()(indices(i), directions[d]);
                std::array<index_t,3> fixed = {{0,0,0}};
                fixed[normal] = s%2;
                VolumeTraceDensity rho(density.patch(p), directions, fixed);
                faceRes = std::max(faceRes, faceSolver[normal]->update(c, rho, faceScale[6*p+s]));
                for (index_t i = 0; i < indices.size(); ++i)
                {
                    Psi.patch(p).coefs()(indices(i), normal) = s%2;
                    for (index_t d = 0; d < 2; ++d)
                        Psi.patch(p).coefs()(indices(i), directions[d]) = c(i,d);
                }
            }
        for (const auto& face : initial_mapping.interfaces())
        {
            const patchSide first = face.first(), second = face.second();
            const gsMatrix<index_t> indices = B.boundary(first.side());
            // Snapshot supports interfaces between two sides of the same patch.
            const gsMatrix<> source = Psi.patch(first.patch).coefs();
            for (index_t i = 0; i < indices.size(); ++i)
            {
                index_t remainder = indices(i);
                std::array<index_t,3> target;
                gsVector<> value(3);
                target[second.direction()] = second.parameter()*(sizes[second.direction()]-1);
                value(second.direction()) = second.parameter();
                for (index_t d = 0; d < 3; ++d)
                {
                    const index_t j = remainder % sizes[d];
                    remainder /= sizes[d];
                    if (d == first.direction()) continue;
                    const index_t mapped = face.dirMap(first,d);
                    const bool same = face.dirOrientation(first,d);
                    target[mapped] = same ? j : sizes[mapped]-1-j;
                    value(mapped) = same ? source(indices(i),d) : 1.-source(indices(i),d);
                }
                Psi.patch(second.patch).coefs().row(flatIndex(target)) = value.transpose();
            }
        }

        // 3. Three coordinate solves per volume, with all six faces fixed.
        volumeRes = updatePatchInteriors(nP, interiorWorkspace.size(), [&](index_t p, index_t worker)
        {
            return volumeSolver.update(Psi.patch(p).coefs(), density.patch(p), volumeScale,
                                       interiorWorkspace[worker]);
        });
        ++iteration;
        converged = std::max(edgeRes, std::max(faceRes, volumeRes)) < tolMAE;
        if (converged)
            break;
    }
    SampledJacobianRange jacobian;
    if (!checkSampledJacobian(Psi, jacobian))
        return false;
    Psi.interfaces() = initial_mapping.interfaces();
    Psi.boundaries() = initial_mapping.boundaries();
    MAmapping = give(Psi);
    m_lastConverged = converged;
    gsInfo << "<> 3D MMPDE Niter: " << iteration << ". Map accepted (" << picardStopReason(iteration, converged) << ")";
    if (iteration > 0)
        gsInfo << ". L2_res: " << std::scientific << volumeRes
               << ". edge_res: " << edgeRes << ". face_res: " << faceRes;
    gsInfo << ". min(Jac): " << std::scientific << jacobian.minimum
           << ". max(Jac): " << jacobian.maximum << ". CPU-time: " << timer.stop() << "<>\n";
    return true;
}

/**
 * \brief computes the projection of a composition and return a MultiPatch object :: Collocation
 *
 */
gsMultiPatch<> gsAdaptiveMultiPatchBuilder::buildColCompMultiPatch() const
{

    gsInfo<<"<Col> computes composition";

    gsMultiPatch<> Psi;
    double slv_time(0);
    gsStopwatch timer;
    timer.restart();

    for (size_t n = 0; n < this->initial_mapping.nPatches(); ++n)
    {
        const gsMatrix<> initialGrid = mapping_basis.basis(n).anchors();
        // Evaluate f at the Greville points
        gsMatrix<> intervalues         = this->MAmapping.patch(n).eval(initialGrid);
        intervalues                    = intervalues.cwiseMax(0).cwiseMin(1);
        gsMatrix<> finalValues         = this->initial_mapping.patch(n).eval(intervalues);
        gsGeometry<>::uPtr interpolant = mapping_basis.basis(n).interpolateData(finalValues, initialGrid);
        if (this->m_exactGeo)
        {
            // Refine the initial patch until it has as many coefficients as the interpolant, then copy its boundary
            gsGeometry<>::uPtr exact = this->initial_mapping.patch(n).clone();
            GISMO_ENSURE(exact->parDim() == interpolant->parDim(), "Exact geometry and interpolant must have the same parametric dimension.");
            // Preserve the initial degree in every direction; only h-refine below.
            for (index_t d = 0; d < exact->parDim(); ++d)
                GISMO_ENSURE(exact->basis().degree(d) == interpolant->basis().degree(d),
                             "exactGeo: composition must keep the initial degree in direction " << d << ".");
            while (exact->coefsSize() < interpolant->coefsSize())
                exact->uniformRefine();
            if (exact->coefsSize() == interpolant->coefsSize())
            {
                for (gsMultiPatch<>::const_biterator bit = this->initial_mapping.bBegin(); bit != this->initial_mapping.bEnd(); ++bit)
                {
                    if (static_cast<size_t>(bit->patch) != n)
                        continue;
                    const gsMatrix<index_t> bnd = interpolant->basis().boundary(bit->side());
                    for (index_t i = 0; i < bnd.size(); ++i)
                        interpolant->coefs().row(bnd(i)) = exact->coefs().row(bnd(i));
                }
            }
            else
                gsWarn << "exactGeo: refined initial patch " << n << " does not match the basis, boundary not corrected.\n";
        }
        // extract the mapping
        Psi.addPatch(give(interpolant));
    }
    if (this->initial_mapping.nPatches() == 1)
        Psi.computeTopology();
    else
    {
        Psi.interfaces() = this->initial_mapping.interfaces();
        Psi.boundaries() = this->initial_mapping.boundaries();
        Psi.computeTopology();
    }
    //...
    slv_time += timer.stop();
    timer.stop();
    gsInfo<<" CPU-time "<< slv_time   <<"<>\n";
    return Psi;
};

gsMultiPatch<> gsAdaptiveMultiPatchBuilder::buildH1CompMultiPatch(const real_t gradientWeight, const real_t quadValue) const
{
    GISMO_ENSURE(math::isfinite(gradientWeight) && gradientWeight >= 0., "Gradient weight must be finite and non-negative.");
    GISMO_ENSURE(math::isfinite(quadValue) && quadValue > 0., "Quadrature factor must be finite and positive.");

    // Keep the boundary traces, including the existing exactGeo correction.
    gsMultiPatch<> Psi = buildColCompMultiPatch();
    gsBoundaryConditions<> bc;
    for (auto bit = initial_mapping.bBegin(); bit != initial_mapping.bEnd(); ++bit)
        bc.addCondition(*bit, condition_type::dirichlet, nullptr);

    // Each physical coordinate solves (M + alpha K)c = b_value + alpha b_gradient.
    for (index_t c = 0; c < initial_mapping.geoDim(); ++c)
    {
        gsMultiPatch<> target;
        for (size_t p = 0; p < initial_mapping.nPatches(); ++p)
        {
            target.addPatch(gsComposedGeometry<>(MAmapping.patch(p), initial_mapping.patch(p)));
            target.patch(p).coefs() = initial_mapping.patch(p).coefs().col(c);
        }

        gsExprAssembler<> A(1,1);
        A.options().setReal("quA", quadValue);
        A.options().setSwitch("SameElement", false); // Psi may cross knot spans of F.
        A.setIntegrationElements(mapping_basis);
        auto v = A.getSpace(mapping_basis);
        auto f = A.getCoeff(target); // Includes D(F o Psi) through the chain rule.
        v.setup(bc, dirichlet::user, 0);
        const auto & mapper = v.mapper();
        for (size_t p = 0; p < Psi.nPatches(); ++p)
            for (index_t i = 0; i < Psi.basis(p).size(); ++i)
                if (mapper.is_boundary(i, p))
                    v.fixedPart()(mapper.bindex(i, p)) = Psi.patch(p).coefs()(i, c);

        A.initSystem();
        if (A.numDofs() == 0)
            continue;
        A.assemble(v * v.tr() + gradientWeight * grad(v) * grad(v).tr(),
                   v * f + gradientWeight * grad(v) * grad(f).tr());
        gsSparseSolver<>::SimplicialLDLT h1Solver;
        h1Solver.compute(A.matrix());
        GISMO_ENSURE(h1Solver.info() == gsEigen::Success, "H1 composition factorization failed.");
        gsMatrix<> coefficients = h1Solver.solve(A.rhs());
        GISMO_ENSURE(h1Solver.info() == gsEigen::Success && coefficients.allFinite(), "H1 composition solve failed.");
        auto approximation = A.getSolution(v, coefficients);
        for (size_t p = 0; p < Psi.nPatches(); ++p)
        {
            gsMatrix<> values;
            approximation.extract(values, p);
            Psi.patch(p).coefs().col(c) = values.col(0);
        }
    }
    gsInfo << "<H1> composition gradient weight = " << gradientWeight << "\n";
    return Psi;
}


//........................................................................
//........... useful functions for moving meshes B-spline basis ..........
//........................................................................
// Stiffness matrix of a (1D) basis
gsSparseMatrix<> gsAdaptiveMultiPatchBuilder::assembleStiffness(const gsBasis<>& basis) const
{
    gsExprAssembler<> stiff(1,1);
    stiff.setIntegrationDomain(basis.domain());
    typename gsExprAssembler<>::space u = stiff.getSpace(basis);
    stiff.initMatrix();
    stiff.assemble( grad(u) * grad(u).tr() );
    gsSparseMatrix<> result;
    stiff.matrix_into(result);
    return result;
}

gsSparseMatrix<> gsAdaptiveMultiPatchBuilder::assembleMass(const gsBasis<>& basis) const
{
    gsExprAssembler<> mass(1,1);
    mass.setIntegrationDomain(basis.domain());
    typename gsExprAssembler<>::space u = mass.getSpace(basis);
    mass.initMatrix();
    mass.assemble( u * u.tr() );
    gsSparseMatrix<> result;
    mass.matrix_into(result);
    return result;
}

void gsAdaptiveMultiPatchBuilder::eliminateDirichlet1D(const gsBoundaryConditions<>& bc,
                          const gsOptionList& opt, gsSparseMatrix<> & result) const
{
    dirichlet::strategy ds = (dirichlet::strategy)opt.askInt("DirichletStrategy",dirichlet::elimination);
    if (ds == dirichlet::elimination)
    {
        patchSide west(0,boundary::west), east(0,boundary::east);
        index_t i = 0;
        if (bc.getConditionFromSide( west ) && bc.getConditionFromSide( west )->type() == condition_type::dirichlet ) i += 1;
        if (bc.getConditionFromSide( east ) && bc.getConditionFromSide( east )->type() == condition_type::dirichlet ) i += 2;
        if (i%2 + i/2 >= result.rows() || i%2 + i/2 >= result.cols())
            result.resize(0,0);
        else switch ( i )
             {
             case 0: break;
             case 1: result = result.block( 1, 1, result.rows()-1, result.cols()-1 ); break;
             case 2: result = result.block( 0, 0, result.rows()-1, result.cols()-1 ); break;
             case 3: result = result.block( 1, 1, result.rows()-2, result.cols()-2 ); break;
             }
    }
    else
        GISMO_ERROR("Unknown Dirichlet strategy.");
}

// Project control points following  normal direction at the boundaries for square domain (Exact square recovery after refinement)
void gsAdaptiveMultiPatchBuilder::setBoundaryControlPointsAlongNormal(gsMultiPatch<>& Psi) const
{
    // normal Projection of control points (exact geometry)
    for (size_t boxNumber = 0; boxNumber < identity_mp.nPatches(); ++boxNumber)
    {
        #pragma omp parallel for
        for (index_t dim = 0; dim < Psi.dim(); ++dim){
            index_t bndIter = 2 * dim + 1;
            real_t lVal    = identity_mp.patch(boxNumber).coef( identity_mp.patch(boxNumber).basis().boundary(bndIter).at(0) ).array()[dim];
            // x=0 control points be like (0,:) in this case
            for (int i_x =0; i_x < Psi.patch(boxNumber).basis().boundary(bndIter).size(); ++i_x)
            {
                Psi.patch(boxNumber).coef( Psi.patch(boxNumber).basis().boundary(bndIter).at(i_x) ).array()[dim] = lVal;
            }
            bndIter ++;
            real_t hVal    = identity_mp.patch(boxNumber).coef( identity_mp.patch(boxNumber).basis().boundary(bndIter).at(0) ).array()[dim];
            // x=1 control points be like (1,:) in this case
            for (int i_x =0; i_x < Psi.patch(boxNumber).basis().boundary(bndIter).size(); ++i_x)
            {
            Psi.patch(boxNumber).coef( Psi.patch(boxNumber).basis().boundary(bndIter).at(i_x) ).array()[dim] = hVal;
            }
            bndIter ++;
        }
    }
}

// Both routines use the same assembly; only the Jacobian dimension differs.
void gsAdaptiveMultiPatchBuilder::assemble_rhsvector_2d(const gsBasis<>& basis,
                           const gsMatrix<>& vector_mp, const gsMatrix<>& vector_un,
                           gsMatrix<>& rhs) const
{
    assembleDensityRhs<2>(basis, vector_mp, vector_un, rhs);
}

void gsAdaptiveMultiPatchBuilder::assemble_rhsvector_3d(const gsBasis<>& basis,
                           const gsMatrix<>& vector_mp, const gsMatrix<>& vector_un,
                           gsMatrix<>& rhs) const
{
    assembleDensityRhs<3>(basis, vector_mp, vector_un, rhs);
}

} // namespace gismo
