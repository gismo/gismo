/** @file fischerkolmogrov_torus_mms_immersed.cpp

    @brief Convergence study (method of manufactured solutions) of the
           Fisher-Kolmogorov equation on the IMMERSED solid torus.
           Counterpart: fischerkolmogrov_torus_mms_bodyfitted.cpp.

    The discretization is exactly the one of
    fischerkolmogrov_torus_example_immersed.cpp (background box [0,1]^3,
    tensor B-splines of degree 1+e, Omega = {phi < 0} with the exact torus
    signed distance, Gauss rule on interior cells, Algoim octree rule on cut
    cells, 1e-10 background regularization, generalized-alpha, Newton). Only
    the problem differs: a source f is added so that a chosen smooth function
    u_ex is the exact solution,

        du/dt - div(D grad u) - rho u (1 - u) = f   in Omega x (0,T]
        D grad u . n = 0                            on dOmega
        u(x,0) = u_ex(x,0)

    with the SAME u_ex, f and parameters as the body-fitted MMS example:

        u_ex(x,t) = c0 + c1 g(t) cos(pi s / r) cos(m phi),   g(t) = 1 - t/(2T)
        s   = distance to the core circle,  phi = toroidal angle

    D grad u_ex . n = 0 exactly on the torus surface, so the natural (zero
    flux) condition of the immersed weak form is the right one and no
    boundary integral over the cut surface is needed. See the body-fitted MMS
    file for the details (time linearity, consistent initial rate, source at
    t_{n+alpha_f}).

    The errors are integrated with the cut-cell quadrature of the solver, i.e.
    over the same Omega_h as the weak form (|Omega_h| - |Omega| is printed).

    OUTPUT, per background level (-r rmin..rmax; h = L / 2^r mm):
      <out>/convergence.csv  one row per level (same columns as the body-fitted one)
      <out>/errors_r<k>.csv  the errors at every time step of level k

    ./build/bin/fischerkolmogrov_torus_mms_immersed --rmin 3 --rmax 6 -o 00_mms_im

    Memory: the basis cache grows ~4-5x per level (about 0.9 GB at r = 5,
    4+ GB at r = 6 with quadDepth 2).

    Author(s): L. Venta-Viñuela
*/
#include <gismo.h>
#include <gsAlgoim/gsAlgoimRule.h>
#include <gsAlgoim/gsAlgoimAdaptiveRule.h>

#include <iomanip>
#include <map>
#include <sstream>
#include <vector>

using namespace gismo;

// =============================================================================
// LINEAR SOLVER (as in fischerkolmogrov_torus_example_immersed.cpp)
// =============================================================================
template <class Solver, class T>
index_t fkSolveCG(Solver & solver, const char * name,
                  const gsSparseMatrix<T> & K, const gsMatrix<T> & b, gsMatrix<T> & x,
                  index_t maxIt, T tol)
{
    solver.setMaxIterations(maxIt);
    solver.setTolerance(tol);
    solver.compute(K);
    GISMO_ENSURE(solver.info()==gsEigen::Success, name<<": the preconditioner setup failed.");
    x = solver.solve(b);
    GISMO_ENSURE(solver.info()==gsEigen::Success,
                 name<<" did not converge: "<<solver.iterations()<<"/"<<maxIt<<" iteration(s), "
                 "error = "<<solver.error()<<" > "<<tol<<". Raise --cgMaxIt or --cgTol, or use "
                 "--solver cgic / direct.");
    return solver.iterations();
}

template <class T>
index_t fkSolveLinear(const std::string & linSolver,
                      const gsSparseMatrix<T> & K, const gsMatrix<T> & b, gsMatrix<T> & x,
                      index_t maxIt, T tol)
{
    typedef gsEigen::SparseMatrix<T,0,index_t> EigenMat;
    if (linSolver=="cgic")
    {
        gsEigen::ConjugateGradient<EigenMat, gsEigen::Lower|gsEigen::Upper,
                                   gsEigen::IncompleteCholesky<T,gsEigen::Lower,
                                            gsEigen::AMDOrdering<index_t> > > solver;
        return fkSolveCG(solver,"CG (incomplete Cholesky)",K,b,x,maxIt,tol);
    }
    else if (linSolver=="cgdiag")
    {
        gsEigen::ConjugateGradient<EigenMat, gsEigen::Lower|gsEigen::Upper,
                                   gsEigen::DiagonalPreconditioner<T> > solver;
        return fkSolveCG(solver,"CG (diagonal)",K,b,x,maxIt,tol);
    }
    GISMO_ENSURE(linSolver=="direct","Unknown linear solver \""<<linSolver<<"\" (cgdiag|cgic|direct)");
#ifdef GISMO_WITH_PARDISO
    typename gsSparseSolver<T>::PardisoLDLT solver;
#else
    typename gsSparseSolver<T>::SimplicialLDLT solver;
#endif
    solver.compute(K);
    GISMO_ENSURE(solver.info()==gsEigen::Success,"Factorisation of the FK matrix failed.");
    x = solver.solve(b);
    return 1;
}

// =============================================================================
// GEOMETRY: exact signed distance of the solid torus (box units)
// =============================================================================
struct torusParams
{
    real_t R  = 0.30;
    real_t r  = 0.15;
    real_t cx = 0.5, cy = 0.5, cz = 0.5;
};

template <class T>
class gsTorusLevelSet : public gsFunction<T>
{
public:
    GISMO_CLONE_FUNCTION(gsTorusLevelSet)
    explicit gsTorusLevelSet(const torusParams & tp) : m_tp(tp)
    {
        m_bbox.resize(3, 2);
        m_bbox.col(0).setZero();
        m_bbox.col(1).setOnes();
    }
    short_t     domainDim() const override { return 3; }
    short_t     targetDim() const override { return 1; }
    gsMatrix<T> support()   const override { return m_bbox; }
    void eval_into(const gsMatrix<T> & u, gsMatrix<T> & result) const override
    {
        result.resize(1, u.cols());
        for (index_t i = 0; i != u.cols(); ++i)
        {
            const T dx = u(0,i) - m_tp.cx, dy = u(1,i) - m_tp.cy, dz = u(2,i) - m_tp.cz;
            const T q  = math::sqrt(dx*dx + dy*dy) - m_tp.R;
            result(0,i) = math::sqrt(q*q + dz*dz) - m_tp.r;
        }
    }
    void deriv_into(const gsMatrix<T> & u, gsMatrix<T> & result) const override
    {
        const T eps = 1e-14;
        result.resize(3, u.cols());
        for (index_t i = 0; i != u.cols(); ++i)
        {
            const T dx = u(0,i) - m_tp.cx, dy = u(1,i) - m_tp.cy, dz = u(2,i) - m_tp.cz;
            const T rh = math::sqrt(dx*dx + dy*dy);
            const T q  = rh - m_tp.R;
            const T d  = math::sqrt(q*q + dz*dz);
            if (d < eps) { result.col(i).setZero(); continue; }
            const T fr = (rh < eps) ? (T)0 : q / (d * rh);
            result(0,i) = fr * dx;
            result(1,i) = fr * dy;
            result(2,i) = dz / d;
        }
    }
    std::ostream & print(std::ostream & os) const override
    { os << "Signed distance of a solid torus (R=" << m_tp.R << ", r=" << m_tp.r << ")"; return os; }
private:
    torusParams m_tp;
    gsMatrix<T> m_bbox;
};

// =============================================================================
// MANUFACTURED SOLUTION (box units; identical in the body-fitted MMS example)
// =============================================================================
template <class T>
struct fkMMS
{
    torusParams tp;
    T c0 = 0.5, c1 = 0.4;
    T m  = 2;
    T Tend = 1;
    T D = 0, rho = 0;  // BOX units
    T time = 0;

    T g()  const { return 1.0 - 0.5 * time / Tend; }
    T dg() const { return -0.5 / Tend; }
    static T sinc(T x) { return math::abs(x) < 1e-4 ? 1.0 - x*x/6.0 : math::sin(x)/x; }

    struct Pt { T dx, dy, dz, rxy, q, s, ph; };
    Pt geo(const gsMatrix<T> & x, index_t i) const
    {
        Pt p;
        p.dx  = x(0,i) - tp.cx; p.dy = x(1,i) - tp.cy; p.dz = x(2,i) - tp.cz;
        p.rxy = math::sqrt(p.dx*p.dx + p.dy*p.dy);
        p.q   = p.rxy - tp.R;
        p.s   = math::sqrt(p.q*p.q + p.dz*p.dz);
        p.ph  = math::atan2(p.dy, p.dx);
        return p;
    }
    T value(const gsMatrix<T> & x, index_t i) const
    {
        const Pt p = geo(x, i);
        const T k = EIGEN_PI / tp.r;
        return c0 + c1 * g() * math::cos(k*p.s) * math::cos(m*p.ph);
    }
    void grad(const gsMatrix<T> & x, index_t i, T out[3]) const
    {
        const Pt p = geo(x, i);
        const T k   = EIGEN_PI / tp.r;
        const T psi = math::cos(k*p.s);
        const T S1  = -k*k * sinc(k*p.s);
        const T Phi = math::cos(m*p.ph), dPhi = -m * math::sin(m*p.ph);
        const T a   = c1 * g();
        out[0] = a * ( S1 * p.q * p.dx / p.rxy * Phi - psi * dPhi * p.dy / (p.rxy*p.rxy) );
        out[1] = a * ( S1 * p.q * p.dy / p.rxy * Phi + psi * dPhi * p.dx / (p.rxy*p.rxy) );
        out[2] = a * ( S1 * p.dz * Phi );
    }
    T laplacian(const gsMatrix<T> & x, index_t i) const
    {
        const Pt p = geo(x, i);
        const T k   = EIGEN_PI / tp.r;
        const T psi = math::cos(k*p.s);
        const T d2  = -k*k * psi;
        const T S1  = -k*k * sinc(k*p.s);
        const T Phi = math::cos(m*p.ph);
        return c1 * g() * ( Phi * (d2 + S1 + S1 * p.q / p.rxy) - m*m * psi * Phi / (p.rxy*p.rxy) );
    }
    T source(const gsMatrix<T> & x, index_t i) const
    {
        const Pt p = geo(x, i);
        const T k  = EIGEN_PI / tp.r;
        const T ut = c1 * dg() * math::cos(k*p.s) * math::cos(m*p.ph);
        const T u  = value(x, i);
        return ut - D * laplacian(x, i) - rho * u * (1.0 - u);
    }
};

// =============================================================================
// IMMERSED QUADRATURE BLOCK (as in fischerkolmogrov_torus_example_immersed.cpp)
// =============================================================================
template <class T>
struct fkQuadBlock
{
    gsMatrix<T>          pts;   // dim x nq
    gsVector<T>          wts;   // nq
    gsMatrix<index_t>    act;   // na x nq
    gsMatrix<index_t>    loc;   // na x nq
    std::vector<index_t> glob;  // nu
    gsMatrix<T>          bv;    // na x nq
    gsMatrix<T>          bd;    // (na*dim) x nq
};

template <class T>
void fkBuildBlock(const gsBasis<T> & basis, const gsMatrix<T> & pts, const gsVector<T> & wts,
                  fkQuadBlock<T> & b)
{
    b.pts = pts;
    b.wts = wts;
    basis.active_into(pts, b.act);
    basis.eval_into  (pts, b.bv);
    basis.deriv_into (pts, b.bd);
    b.glob.clear();
    b.loc.resize(b.act.rows(), b.act.cols());
    std::map<index_t,index_t> slot;
    for (index_t q = 0; q != b.act.cols(); ++q)
        for (index_t i = 0; i != b.act.rows(); ++i)
        {
            const std::pair<std::map<index_t,index_t>::iterator,bool> ins =
                slot.insert(std::make_pair(b.act(i,q), (index_t)b.glob.size()));
            if (ins.second) b.glob.push_back(b.act(i,q));
            b.loc(i,q) = ins.first->second;
        }
}

struct fcmParams
{
    index_t     degElevate   = 1;
    index_t     quadDepth    = 2;
    std::string indicator    = "integralChange";
    real_t      indicatorTol = 1e-2;
};

// =============================================================================
// RESULT OF ONE LEVEL (same fields as the body-fitted MMS example)
// =============================================================================
struct mmsResult
{
    index_t level = 0, dofs = 0, elements = 0, quadPts = 0;
    index_t dofsTotal = 0, cutCells = 0;
    real_t  h = 0;
    real_t  eL2 = 0, eH1 = 0, eL2abs = 0, eH1abs = 0, eL2max = 0, eL2ic = 0;
    real_t  volRelErr = 0;
    index_t newtonIts = 0, linIts = 0;
    real_t  time = 0;
};

// =============================================================================
// SOLVER FOR ONE BACKGROUND LEVEL
// =============================================================================
template <class T>
mmsResult solveLevel(const gsFunction<T> & phi, fkMMS<T> & mms, const fcmParams & fcm,
                     index_t numRefine, T dt, index_t maxSteps,
                     T rho_inf, T newtonTol, T newtonAbsTol, T Lmm, T volExactBox,
                     const std::string & linSolver, index_t cgMaxIt, T cgTol,
                     const std::string & out)
{
    const short_t dim = 3;
    gsStopwatch sw;
    mmsResult res;
    res.level = numRefine;
    res.h     = Lmm / math::pow((T)2, (T)numRefine);

    // ---- background basis
    gsMultiPatch<T> mp(*gsNurbsCreator<T>::BSplineCube((T)1));
    gsMultiBasis<T> dbasis(mp, true);
    dbasis.setDegree(dbasis.maxCwiseDegree() + fcm.degElevate);
    for (index_t r = 0; r != numRefine; ++r) dbasis.basis(0).uniformRefine();
    gsTensorBSplineBasis<dim,T> * tbs = dynamic_cast<gsTensorBSplineBasis<dim,T>*>(&dbasis.basis(0));
    GISMO_ENSURE(tbs, "Expected a tensor B-spline background basis.");
    const index_t deg   = dbasis.maxCwiseDegree();
    const index_t nDofs = tbs->size();

    // ---- immersed quadrature
    gsImplicitTrimmedDomain<dim,T> tr_domain(phi, *tbs);
    gsGaussRule<T> gauss(gsVector<index_t>::Constant(dim, deg + 1));
    gsOptionList qopt = gsAlgoimAdaptiveRule<T>::defaultOptions();
    qopt.setInt   ("maxDepth",     fcm.quadDepth);
    qopt.setInt   ("nFallback",    4);
    qopt.setString("indicator",    fcm.indicator);
    qopt.setReal  ("indicatorTol", fcm.indicatorTol);
    gsAlgoimAdaptiveRule<T> volumeRule(phi, *tbs, qopt);

    std::vector<fkQuadBlock<T> > blocks;
    gsMatrix<T> qpts;
    gsVector<T> qwts;
    index_t nInt = 0;
    for (auto it = tr_domain.beginInterior(); it != tr_domain.template end<InteriorSign>(); ++it)
    {
        gauss.mapTo(it.lowerCorner(), it.upperCorner(), qpts, qwts);
        ++nInt;
        if (qpts.cols() == 0) continue;
        blocks.push_back(fkQuadBlock<T>());
        fkBuildBlock(*tbs, qpts, qwts, blocks.back());
        res.quadPts += qpts.cols();
    }
    for (auto it = tr_domain.beginBdr(boundary::none); it != tr_domain.endBdr(boundary::none); ++it)
    {
        volumeRule.mapTo(it.lowerCorner(), it.upperCorner(), qpts, qwts);
        ++res.cutCells;
        if (qpts.cols() == 0) continue;
        blocks.push_back(fkQuadBlock<T>());
        fkBuildBlock(*tbs, qpts, qwts, blocks.back());
        res.quadPts += qpts.cols();
    }
    res.elements = nInt + res.cutCells;

    T volH = 0;
    for (size_t e = 0; e != blocks.size(); ++e) volH += blocks[e].wts.sum();
    res.volRelErr = math::abs(volH - volExactBox) / volExactBox;

    {
        std::vector<bool> touched(nDofs, false);
        for (size_t e = 0; e != blocks.size(); ++e)
            for (size_t i = 0; i != blocks[e].glob.size(); ++i) touched[blocks[e].glob[i]] = true;
        for (index_t i = 0; i != nDofs; ++i) res.dofs += touched[i];
    }
    res.dofsTotal = nDofs;
    gsInfo << "  immersed quadrature: " << nInt << " interior + " << res.cutCells << " cut cells, "
           << res.quadPts << " points, |Omega_h| rel. error " << res.volRelErr
           << ", active DoFs " << res.dofs << " of " << nDofs << "\n";

    // ---- generalized alpha
    const T alpha_m = 0.5 * (3.0 - rho_inf) / (1.0 + rho_inf);
    const T alpha_f = 1.0 / (1.0 + rho_inf);
    const T gamma   = 0.5 + alpha_m - alpha_f;
    const T D = mms.D, rho = mms.rho;

    auto scatter = [](const fkQuadBlock<T> & b, const gsMatrix<T> & Ke, gsSparseEntries<T> & trip)
    {
        const index_t nu = (index_t)b.glob.size();
        for (index_t i = 0; i != nu; ++i)
            for (index_t j = 0; j != nu; ++j)
                if ((T)0 != Ke(i,j)) trip.add(b.glob[i], b.glob[j], Ke(i,j));
    };

    // cm * M + ck * K over a block, scaled by coeff
    auto addMK = [&](const fkQuadBlock<T> & b, T coeff, T cm, T ck, gsSparseEntries<T> & trip)
    {
        const index_t na = b.act.rows(), nu = (index_t)b.glob.size();
        gsMatrix<T> Ke = gsMatrix<T>::Zero(nu, nu);
        for (index_t q = 0; q != b.pts.cols(); ++q)
        {
            const T wq = b.wts[q] * coeff;
            for (index_t i = 0; i != na; ++i)
                for (index_t j = 0; j != na; ++j)
                {
                    T gg = 0;
                    for (short_t d = 0; d != dim; ++d) gg += b.bd(i*dim+d,q) * b.bd(j*dim+d,q);
                    Ke(b.loc(i,q), b.loc(j,q)) += wq * (cm * b.bv(i,q) * b.bv(j,q) + ck * gg);
                }
        }
        scatter(b, Ke, trip);
    };

    // matrix cm M + ck K over Omega + the 1e-10 background regularization
    auto buildMatrix = [&](T cm, T ck)
    {
        gsSparseEntries<T> trip;
        for (size_t e = 0; e != blocks.size(); ++e) addMK(blocks[e], (T)1, cm, ck, trip);
        fkQuadBlock<T> bg;
        for (auto it = tbs->domain()->beginAll(); it != tbs->domain()->endAll(); ++it)
        {
            gauss.mapTo(it.lowerCorner(), it.upperCorner(), qpts, qwts);
            fkBuildBlock(*tbs, qpts, qwts, bg);
            addMK(bg, (T)1e-10, cm, ck, trip);
        }
        gsSparseMatrix<T> K(nDofs, nDofs);
        K.setFrom(trip);
        return K;
    };

    // source at all quadrature points, at the current mms.time
    std::vector<gsVector<T> > fq(blocks.size());
    auto evalSource = [&]()
    {
        for (size_t e = 0; e != blocks.size(); ++e)
        {
            fq[e].resize(blocks[e].pts.cols());
            for (index_t q = 0; q != blocks[e].pts.cols(); ++q) fq[e][q] = mms.source(blocks[e].pts, q);
        }
    };

    // residual  \int w dN + D grad w.grad N - rho w N(1-N) - w f,  and the reaction tangent
    auto assembleFK = [&](const gsMatrix<T> & Na, const gsMatrix<T> & dNa,
                          gsMatrix<T> & Q, gsSparseEntries<T> * trip)
    {
        Q.setZero(nDofs, 1);
        gsVector<T> gN(dim);
        for (size_t e = 0; e != blocks.size(); ++e)
        {
            const fkQuadBlock<T> & b = blocks[e];
            const index_t na = b.act.rows(), nu = (index_t)b.glob.size();
            gsVector<T> Fe = gsVector<T>::Zero(nu);
            gsMatrix<T> Ke;
            if (trip) Ke.setZero(nu, nu);
            for (index_t q = 0; q != b.pts.cols(); ++q)
            {
                T Nv = 0, dNv = 0;
                gN.setZero();
                for (index_t i = 0; i != na; ++i)
                {
                    const index_t gi = b.act(i,q);
                    Nv  += b.bv(i,q) * Na (gi,0);
                    dNv += b.bv(i,q) * dNa(gi,0);
                    for (short_t d = 0; d != dim; ++d) gN[d] += b.bd(i*dim+d,q) * Na(gi,0);
                }
                const T wq = b.wts[q];
                for (index_t i = 0; i != na; ++i)
                {
                    T gg = 0;
                    for (short_t d = 0; d != dim; ++d) gg += b.bd(i*dim+d,q) * gN[d];
                    Fe[b.loc(i,q)] += wq * ( b.bv(i,q) * dNv + D * gg
                                           - rho * b.bv(i,q) * Nv * (1.0 - Nv)
                                           - b.bv(i,q) * fq[e][q] );
                }
                if (trip)
                {
                    const T cf = wq * (-alpha_f*gamma*dt) * rho * (1.0 - 2.0*Nv);
                    for (index_t i = 0; i != na; ++i)
                        for (index_t j = 0; j != na; ++j)
                            Ke(b.loc(i,q), b.loc(j,q)) += cf * b.bv(i,q) * b.bv(j,q);
                }
            }
            for (index_t i = 0; i != nu; ++i) Q(b.glob[i],0) += Fe[i];
            if (trip) scatter(b, Ke, *trip);
        }
    };

    // errors on the immersed quadrature (absolute and the norms of u_ex)
    T normL2 = 0, normH1 = 0;
    auto errors = [&](const gsMatrix<T> & c, T & eL2, T & eH1)
    {
        T e2 = 0, g2 = 0, n2 = 0, h2 = 0, gr[3];
        for (size_t e = 0; e != blocks.size(); ++e)
        {
            const fkQuadBlock<T> & b = blocks[e];
            for (index_t q = 0; q != b.pts.cols(); ++q)
            {
                T Nv = 0, gN[3] = {0, 0, 0};
                for (index_t i = 0; i != b.act.rows(); ++i)
                {
                    const T ci = c(b.act(i,q),0);
                    Nv += b.bv(i,q) * ci;
                    for (short_t d = 0; d != dim; ++d) gN[d] += b.bd(i*dim+d,q) * ci;
                }
                const T u = mms.value(b.pts, q);
                mms.grad(b.pts, q, gr);
                const T wq = b.wts[q];
                e2 += wq * (Nv - u) * (Nv - u);
                n2 += wq * u * u;
                for (short_t d = 0; d != dim; ++d)
                {
                    g2 += wq * (gN[d] - gr[d]) * (gN[d] - gr[d]);
                    h2 += wq * gr[d] * gr[d];
                }
            }
        }
        eL2 = math::sqrt(e2); eH1 = math::sqrt(g2);
        normL2 = math::sqrt(n2); normH1 = math::sqrt(h2);
    };

    // ---- initial condition: L2 projection of u_ex(.,0) over Omega
    mms.time = 0;
    const gsSparseMatrix<T> M = buildMatrix(1, 0);
    gsMatrix<T> Nold, dNold, Nnew, dNnew, dNupdate, Q;
    {
        gsMatrix<T> rhs = gsMatrix<T>::Zero(nDofs, 1);
        for (size_t e = 0; e != blocks.size(); ++e)
        {
            const fkQuadBlock<T> & b = blocks[e];
            for (index_t q = 0; q != b.pts.cols(); ++q)
            {
                const T fv = b.wts[q] * mms.value(b.pts, q);
                for (index_t i = 0; i != b.act.rows(); ++i) rhs(b.act(i,q),0) += fv * b.bv(i,q);
            }
        }
        fkSolveLinear<T>(linSolver, M, rhs, Nold, cgMaxIt, cgTol);
    }
    T eL2, eH1;
    errors(Nold, eL2, eH1);
    res.eL2ic = eL2 / normL2;

    // ---- consistent initial rate: M dN0 = -(residual with dN = 0, N = N0, t = 0)
    {
        evalSource();
        gsMatrix<T> zero = gsMatrix<T>::Zero(nDofs, 1);
        assembleFK(Nold, zero, Q, NULL);
        gsMatrix<T> rhs0 = -Q;
        fkSolveLinear<T>(linSolver, M, rhs0, dNold, cgMaxIt, cgTol);
    }

    const gsSparseMatrix<T> K_const = buildMatrix(alpha_m, alpha_f * gamma * dt * D);
    gsSparseMatrix<T> K;

    std::ofstream ef((out + "/errors_r" + util::to_string(numRefine) + ".csv").c_str());
    ef << std::setprecision(12) << "TimeStep,Time,eL2_rel,eH1_rel,eL2,eH1,NewtonIts\n"
       << 0 << "," << 0 << "," << res.eL2ic << "," << eH1 / normH1 << "," << eL2 << "," << eH1 << ",0\n";

    // ---- time loop
    const index_t maxIt = 50;
    for (index_t step = 0; step < maxSteps; ++step)
    {
        Nnew  = Nold;
        dNnew = (gamma - 1.0) / gamma * dNold;
        mms.time = (step + alpha_f) * dt;
        evalSource();

        T res0 = 0, resNorm = 0;
        index_t its = maxIt;
        for (index_t it = 0; it < maxIt; ++it)
        {
            const gsMatrix<T> Na  = Nold  + alpha_f * (Nnew  - Nold);
            const gsMatrix<T> dNa = dNold + alpha_m * (dNnew - dNold);
            gsSparseEntries<T> trip;
            assembleFK(Na, dNa, Q, &trip);
            resNorm = Q.norm();
            if (it == 0) res0 = resNorm;
            if (it > 0 && (resNorm < newtonTol * res0 || resNorm < newtonAbsTol)) { its = it; break; }

            K.resize(nDofs, nDofs);
            K.setFrom(trip);
            K += K_const;
            gsMatrix<T> rhs = -Q;
            res.linIts += fkSolveLinear<T>(linSolver, K, rhs, dNupdate, cgMaxIt, cgTol);
            dNnew += dNupdate;
            Nnew.noalias() += (gamma * dt) * dNupdate;
        }
        if (its == maxIt)
            gsWarn << "Newton did not converge (|Q| = " << resNorm << ", |Q0| = " << res0 << ").\n";
        res.newtonIts += its;
        Nold  = Nnew;
        dNold = dNnew;

        mms.time = (step + 1) * dt;
        errors(Nold, eL2, eH1);
        res.eL2max = math::max(res.eL2max, eL2 / normL2);
        ef << step+1 << "," << (step+1)*dt << "," << eL2 / normL2 << "," << eH1 / normH1
           << "," << eL2 << "," << eH1 << "," << its << "\n";
    }
    res.eL2abs = eL2;  res.eH1abs = eH1;
    res.eL2 = eL2 / normL2;
    res.eH1 = eH1 / normH1;
    res.time = sw.stop();
    return res;
}

// =============================================================================
// MAIN
// =============================================================================
int main(int argc, char *argv[])
{
    torusParams tp;
    fcmParams   fcm;
    real_t D = 1.0, rho = 0.1, L = 50;
    real_t dt = 0.1;
    index_t maxSteps = 10;
    index_t rmin = 3, rmax = 5;
    real_t  rho_inf = 0.5, newtonTol = 1e-9, newtonAbsTol = 1e-12;
    real_t  c0 = 0.5, c1 = 0.4, m = 2;
    std::string linSolver = "cgdiag", out = "00_mms_im";
    index_t cgMaxIt = 50000;
    real_t  cgTol   = 1e-12;

    gsCmdLine cmd("Fisher-Kolmogorov MMS convergence study on the IMMERSED solid torus");
    cmd.addReal("D", "diffusivity", "Diffusivity D [mm^2/day]", D);
    cmd.addReal("p", "rho", "Proliferation rate rho [1/day]", rho);
    cmd.addReal("L", "length", "Physical length of one box unit [mm]", L);
    cmd.addReal("t", "dt", "Time step [day]", dt);
    cmd.addInt ("N", "Nsteps", "Number of time steps (T = dt N)", maxSteps);
    cmd.addInt ("", "rmin", "Coarsest background refinement level", rmin);
    cmd.addInt ("", "rmax", "Finest background refinement level", rmax);
    cmd.addReal("", "rhoInf", "Generalized-alpha spectral radius", rho_inf);
    cmd.addReal("", "newtonTol", "Newton tolerance, relative to the first residual", newtonTol);
    cmd.addReal("", "newtonAbsTol", "Absolute Newton tolerance (floor set by the CG tolerance)", newtonAbsTol);
    cmd.addReal("", "c0", "u_ex = c0 + c1 g(t) cos(pi s/r) cos(m phi)", c0);
    cmd.addReal("", "c1", "amplitude c1 of u_ex", c1);
    cmd.addReal("", "m", "toroidal wave number m of u_ex (integer)", m);
    cmd.addString("", "solver", "Linear solver: cgdiag | cgic | direct", linSolver);
    cmd.addInt   ("", "cgMaxIt", "Max CG iterations", cgMaxIt);
    cmd.addReal  ("", "cgTol", "CG tolerance (relative)", cgTol);
    cmd.addString("o", "output", "Output directory", out);
    cmd.addReal("", "torusR", "Major radius [box units]", tp.R);
    cmd.addReal("", "torusr", "Tube radius [box units]", tp.r);
    cmd.addInt ("e", "degreeElevation", "Degree elevation of the linear background basis; 1 = quadratic", fcm.degElevate);
    cmd.addInt ("", "quadDepth", "Octree depth of the cut-cell quadrature", fcm.quadDepth);
    cmd.addString("", "indicator", "Adaptive indicator: uniform, fallback or integralChange", fcm.indicator);
    cmd.addReal("", "indicatorTol", "integralChange acceptance tolerance", fcm.indicatorTol);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    GISMO_ENSURE(tp.r > 0 && tp.R > tp.r, "Need R > r > 0 for a torus.");
    gsTorusLevelSet<real_t> phi(tp);
    const real_t volExactBox = 2.0 * EIGEN_PI * EIGEN_PI * tp.R * tp.r * tp.r;

    fkMMS<real_t> mms;
    mms.tp = tp; mms.c0 = c0; mms.c1 = c1; mms.m = m;
    mms.Tend = dt * maxSteps;
    mms.D    = D / (L * L);
    mms.rho  = rho;
    {
        const real_t k = EIGEN_PI / tp.r;
        gsInfo << "MMS: u = " << c0 << " + " << c1 << " (1 - t/(2T)) cos(pi s/r) cos(" << m
               << " phi), T = " << mms.Tend << " day\n"
               << "  |du/dt| ~ " << 0.5 * c1 / mms.Tend << ",  |D Lap u| ~ " << mms.D * k * k * c1
               << ",  |rho u(1-u)| ~ " << 0.25 * rho << "  [1/day]\n";
    }

    gsFileManager::mkdir(out);
    std::vector<mmsResult> R;
    for (index_t r = rmin; r <= rmax; ++r)
    {
        gsInfo << "---- level r = " << r << " ----\n";
        R.push_back(solveLevel<real_t>(phi, mms, fcm, r, dt, maxSteps, rho_inf, newtonTol, newtonAbsTol, L,
                                       volExactBox, linSolver, cgMaxIt, cgTol, out));
        const mmsResult & s = R.back();
        gsInfo << "  DoFs " << s.dofs << ", h " << s.h << " mm, eL2 " << s.eL2 << ", eH1 "
               << s.eH1 << ", eL2(IC) " << s.eL2ic << ", " << s.time << " s\n";
    }

    std::ofstream cf((out + "/convergence.csv").c_str());
    cf << std::setprecision(12)
       << "method,level,refTor,h_mm,DoFs,elements,quadPts,eL2_rel,eH1_rel,eL2,eH1,eL2max_rel,"
          "eL2_IC_rel,rate_L2,rate_H1,newtonIts,linIts,time_s,DoFs_total,cut_cells,vol_relerr\n";
    gsInfo << "\n  r      h[mm]     DoFs      eL2_rel   rate     eH1_rel   rate  eL2max_rel\n";
    for (size_t i = 0; i != R.size(); ++i)
    {
        real_t rL2 = 0, rH1 = 0;
        if (i > 0)
        {
            const real_t lh = math::log(R[i-1].h / R[i].h);
            rL2 = math::log(R[i-1].eL2 / R[i].eL2) / lh;
            rH1 = math::log(R[i-1].eH1 / R[i].eH1) / lh;
        }
        gsInfo << std::setw(3) << R[i].level << std::setw(11) << std::setprecision(4) << R[i].h
               << std::setw(9) << R[i].dofs << std::scientific << std::setw(13) << R[i].eL2
               << std::fixed << std::setw(7) << std::setprecision(2) << rL2
               << std::scientific << std::setw(12) << std::setprecision(4) << R[i].eH1
               << std::fixed << std::setw(7) << std::setprecision(2) << rH1
               << std::scientific << std::setw(12) << std::setprecision(4) << R[i].eL2max
               << std::defaultfloat << "\n";
        cf << "immersed," << R[i].level << ",0," << R[i].h << "," << R[i].dofs << ","
           << R[i].elements << "," << R[i].quadPts << "," << R[i].eL2 << "," << R[i].eH1 << ","
           << R[i].eL2abs << "," << R[i].eH1abs << "," << R[i].eL2max << "," << R[i].eL2ic << ","
           << (i ? std::to_string(rL2) : "") << "," << (i ? std::to_string(rH1) : "") << ","
           << R[i].newtonIts << "," << R[i].linIts << "," << R[i].time << ","
           << R[i].dofsTotal << "," << R[i].cutCells << "," << R[i].volRelErr << "\n";
    }
    gsInfo << "Expected for p = 2: rate_L2 -> 3, rate_H1 -> 2 (if the cut-cell quadrature is accurate enough).\n"
           << "Written: " << out << "/convergence.csv\n";
    return EXIT_SUCCESS;
}
