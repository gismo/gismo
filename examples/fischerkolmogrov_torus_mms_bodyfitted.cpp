/** @file fischerkolmogrov_torus_mms_bodyfitted.cpp

    @brief Convergence study (method of manufactured solutions) of the
           Fisher-Kolmogorov equation on the BODY-FITTED solid torus.
           Counterpart: fischerkolmogrov_torus_mms_immersed.cpp.

    The discretization is exactly the one of
    fischerkolmogrov_torus_example_bodyfitted.cpp (exact single-patch NURBS
    torus, quadratic C1 basis, periodic seam, generalized-alpha, Newton). Only
    the problem differs: a source f is added so that a chosen smooth function
    u is the exact solution,

        du/dt - div(D grad u) - rho u (1 - u) = f   in Omega x (0,T]
        D grad u . n = 0                            on dOmega
        u(x,0) = u_ex(x,0)

    MANUFACTURED SOLUTION (box units, torus centre c, axis z)
        rho_xy = sqrt((x-cx)^2 + (y-cy)^2)        distance to the torus axis
        s      = sqrt((rho_xy-R)^2 + (z-cz)^2)    distance to the core circle
        phi    = atan2(y-cy, x-cx)                toroidal angle

        u_ex(x,t) = c0 + c1 g(t) cos(pi s / r) cos(m phi),   g(t) = 1 - t/(2T)

      - d/ds cos(pi s/r) = 0 at s = r and grad(phi) is tangent to the torus
        surface, so D grad u_ex . n = 0 EXACTLY on the torus: the zero-flux
        condition of the FK model is kept, and the immersed code needs no
        boundary integral (its natural condition is the right one).
      - cos(pi s/r) is an even function of s, i.e. smooth on the core circle.
      - u_ex is LINEAR in time: the time-integration error is then of the order
        dt^2 times the spatial error, so the measured error is the spatial one.
      - c0 = 0.5, c1 = 0.4: u_ex in [0.1, 0.9], the reaction term is active.
      - Laplacian in toroidal coordinates (s, theta, phi), for f(s, phi):
          Lap f = f_ss + f_s/s + f_s (rho_xy-R)/(s rho_xy) + f_phiphi/rho_xy^2

    The source is evaluated at t_{n+alpha_f}, as the residual of the
    generalized-alpha method. The initial rate dN_0 is the consistent one,
    M dN_0 = F(0) - K N_0 + R(N_0), so no start-up transient pollutes the error.

    OUTPUT, per refinement level (-r rmin..rmax, plus --refTor in w):
      relative errors at t = T:  ||u_h - u||_L2 / ||u||_L2,
                                 |u_h - u|_H1 / |u|_H1,
      the max over the time steps of the relative L2 error, and the observed
      orders between levels (vs the largest element edge h, mm).
      <out>/convergence.csv  one row per level (same columns as the immersed one)
      <out>/errors_r<k>.csv  the errors at every time step of level k

    Physical units as in the FK examples (mm, day; 1 box unit = L mm). The
    defaults make diffusion, reaction and du/dt of the same order, so all
    three terms of the operator are tested; the paper values can be given
    with -D 1.26e-3 -p 1.86e-3 (then the problem is mass dominated).

    ./build/bin/fischerkolmogrov_torus_mms_bodyfitted --rmin 1 --rmax 4 --refTor 1 \
        -o 00_mms_bf

    Author(s): L. Venta-Viñuela
*/
#include <gismo.h>
#include <iomanip>
#include <sstream>

using namespace gismo;

// =============================================================================
// LINEAR SOLVER (as in fischerkolmogrov_torus_example_bodyfitted.cpp)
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
// GEOMETRY: exact single-patch NURBS solid torus (as in the FK torus example)
// =============================================================================
struct torusParams
{
    real_t R  = 0.30; // major radius
    real_t r  = 0.15; // minor (tube) radius
    real_t cx = 0.5, cy = 0.5, cz = 0.5; // centre; axis parallel to z
};

template <class T>
gsMultiPatch<T> makeTorus(const torusParams & tp)
{
    GISMO_ENSURE(tp.r > 0 && tp.R > tp.r, "Need R > r > 0 for a torus.");
    typename gsNurbsCreator<T>::TensorNurbs2Ptr disk = gsNurbsCreator<T>::NurbsDisk(1, 0, 0);
    typename gsNurbsCreator<T>::NurbsPtr        circ = gsNurbsCreator<T>::NurbsCircle(1, 0, 0);
    const gsMatrix<T> & Cd = disk->coefs();
    const gsMatrix<T> & Wd = disk->weights();
    const gsMatrix<T> & Cc = circ->coefs();
    const gsMatrix<T> & Wc = circ->weights();
    const index_t nd = Cd.rows(), nc = Cc.rows();
    gsMatrix<T> coefs(nd * nc, 3), wts(nd * nc, 1);
    for (index_t k = 0; k != nc; ++k)
        for (index_t i = 0; i != nd; ++i)
        {
            const index_t g   = i + nd * k;
            const T       rho = tp.R + tp.r * Cd(i, 0);
            coefs(g, 0) = tp.cx + rho * Cc(k, 0);
            coefs(g, 1) = tp.cy + rho * Cc(k, 1);
            coefs(g, 2) = tp.cz + tp.r * Cd(i, 1);
            wts(g, 0)   = Wd(i, 0) * Wc(k, 0);
        }
    gsTensorNurbs<3, T> torus(disk->knots(0), disk->knots(1), circ->knots(),
                              give(coefs), give(wts));
    gsMultiPatch<T> mp;
    mp.addPatch(torus);
    mp.addAutoBoundaries();
    return mp;
}

// =============================================================================
// MANUFACTURED SOLUTION (box units; identical in the immersed MMS example)
//   u = c0 + c1 g(t) psi(s) Phi(phi),  psi = cos(k s), k = pi/r,
//   Phi = cos(m phi),  g = 1 - t/(2 T)
// =============================================================================
template <class T>
struct fkMMS
{
    torusParams tp;
    T c0 = 0.5, c1 = 0.4;
    T m  = 2;          // toroidal wave number (integer)
    T Tend = 1;        // horizon T [day]
    T D = 0, rho = 0;  // BOX units
    T time = 0;        // current time [day]

    T g()  const { return 1.0 - 0.5 * time / Tend; }
    T dg() const { return -0.5 / Tend; }

    // sin(x)/x, stable near 0
    static T sinc(T x) { return math::abs(x) < 1e-4 ? 1.0 - x*x/6.0 : math::sin(x)/x; }

    // geometric quantities at x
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
        const T S1  = -k*k * sinc(k*p.s);           // psi'(s)/s
        const T Phi = math::cos(m*p.ph), dPhi = -m * math::sin(m*p.ph);
        const T a   = c1 * g();
        // psi' grad s = S1 (q dx/rxy, q dy/rxy, dz);  grad phi = (-dy, dx, 0)/rxy^2
        out[0] = a * ( S1 * p.q * p.dx / p.rxy * Phi - psi * dPhi * p.dy / (p.rxy*p.rxy) );
        out[1] = a * ( S1 * p.q * p.dy / p.rxy * Phi + psi * dPhi * p.dx / (p.rxy*p.rxy) );
        out[2] = a * ( S1 * p.dz * Phi );
    }

    T laplacian(const gsMatrix<T> & x, index_t i) const
    {
        const Pt p = geo(x, i);
        const T k   = EIGEN_PI / tp.r;
        const T psi = math::cos(k*p.s);
        const T d2  = -k*k * psi;                   // psi''
        const T S1  = -k*k * sinc(k*p.s);           // psi'/s
        const T Phi = math::cos(m*p.ph);
        return c1 * g() * ( Phi * (d2 + S1 + S1 * p.q / p.rxy) - m*m * psi * Phi / (p.rxy*p.rxy) );
    }

    // f = du/dt - D Lap u - rho u (1-u)
    T source(const gsMatrix<T> & x, index_t i) const
    {
        const Pt p = geo(x, i);
        const T k  = EIGEN_PI / tp.r;
        const T ut = c1 * dg() * math::cos(k*p.s) * math::cos(m*p.ph);
        const T u  = value(x, i);
        return ut - D * laplacian(x, i) - rho * u * (1.0 - u);
    }
};

// gsFunction wrappers: what = 0 -> u_ex (value + gradient), 1 -> source f
template <class T>
class fkMMSFunction : public gsFunction<T>
{
public:
    GISMO_CLONE_FUNCTION(fkMMSFunction)
    fkMMSFunction(const fkMMS<T> & mms, int what) : m_mms(&mms), m_what(what) { }
    short_t domainDim() const override { return 3; }
    short_t targetDim() const override { return 1; }
    void eval_into(const gsMatrix<T> & u, gsMatrix<T> & res) const override
    {
        res.resize(1, u.cols());
        for (index_t i = 0; i != u.cols(); ++i)
            res(0,i) = (m_what == 0) ? m_mms->value(u, i) : m_mms->source(u, i);
    }
    void deriv_into(const gsMatrix<T> & u, gsMatrix<T> & res) const override
    {
        GISMO_ENSURE(m_what == 0, "Only the exact solution has a gradient.");
        res.resize(3, u.cols());
        T gr[3];
        for (index_t i = 0; i != u.cols(); ++i)
        {
            m_mms->grad(u, i, gr);
            res(0,i) = gr[0]; res(1,i) = gr[1]; res(2,i) = gr[2];
        }
    }
    std::ostream & print(std::ostream & os) const override
    { os << (m_what == 0 ? "FK MMS exact solution" : "FK MMS source"); return os; }
private:
    const fkMMS<T> * m_mms; // shared: its time is changed by the solver
    int m_what;
};

// =============================================================================
// RESULT OF ONE LEVEL
// =============================================================================
struct mmsResult
{
    index_t level = 0, dofs = 0, elements = 0, quadPts = 0;
    real_t  h = 0;                  // longest element edge [mm]
    real_t  eL2 = 0, eH1 = 0;       // relative errors at t = T
    real_t  eL2abs = 0, eH1abs = 0; // absolute errors at t = T (box units)
    real_t  eL2max = 0;             // max over the steps of the relative L2 error
    real_t  eL2ic = 0;              // relative L2 error of the projected IC
    index_t newtonIts = 0, linIts = 0;
    real_t  time = 0;
};

// =============================================================================
// SOLVER FOR ONE REFINEMENT LEVEL
// =============================================================================
template <class T>
mmsResult solveLevel(const gsMultiPatch<T> & mp, fkMMS<T> & mms,
                     index_t numRefine, index_t refTor, T dt, index_t maxSteps,
                     T rho_inf, T newtonTol, T newtonAbsTol, T Lmm,
                     const std::string & linSolver, index_t cgMaxIt, T cgTol,
                     const std::string & out)
{
    gsStopwatch sw;
    mmsResult res;
    res.level = numRefine;

    // ---- C1 quadratic basis with a periodic seam (as in the FK torus example)
    gsMultiBasis<T> dbasis(mp, true);
    gsTensorBSplineBasis<3,T> * tb = dynamic_cast<gsTensorBSplineBasis<3,T>*>(&dbasis.basis(0));
    GISMO_ENSURE(tb, "Expected a tensor B-spline solution basis.");
    tb->knots(2).reduceMultiplicity(1);
    for (index_t r = 0; r != numRefine; ++r) dbasis.basis(0).uniformRefine();
    for (index_t r = 0; r != refTor;    ++r) dbasis.basis(0).uniformRefine(1, 1, 2);

    std::vector<std::pair<index_t,index_t> > periodicPairs;
    {
        const short_t pw  = tb->degree(2);
        const index_t nEl = tb->knots(2).numElements();
        const T h = 1.0 / nEl;
        GISMO_ENSURE(static_cast<index_t>(tb->knots(2).size()) == nEl + 2*pw + 1,
                     "Periodic w-basis needs single interior knots.");
        std::vector<T> kw;
        for (index_t i = -pw; i <= nEl + pw; ++i) kw.push_back(i * h);
        tb->knots(2) = gsKnotVector<T>(kw, pw);
        const index_t nu = tb->component(0).size(), nv = tb->component(1).size();
        for (index_t j = 0; j != pw; ++j)
            for (index_t b = 0; b != nv; ++b)
                for (index_t a = 0; a != nu; ++a)
                    periodicPairs.push_back(std::make_pair(tb->index(a, b, j),
                                                           tb->index(a, b, nEl + j)));
    }
    res.elements = tb->numElements();

    // ---- physical element size: longest mapped edge (as in the FK example)
    {
        gsMatrix<T> c(3, 8), x;
        for (auto it = tb->domain()->beginAll(); it < tb->domain()->endAll(); ++it)
        {
            const gsVector<T> lo = it.lowerCorner(), up = it.upperCorner();
            for (index_t k = 0; k != 8; ++k)
                for (index_t d = 0; d != 3; ++d)
                    c(d, k) = ((k >> d) & 1) ? up[d] : lo[d];
            mp.patch(0).eval_into(c, x);
            for (index_t k = 0; k != 8; ++k)
                for (index_t d = 0; d != 3; ++d)
                    if (!((k >> d) & 1))
                        res.h = math::max(res.h, (T)((x.col(k) - x.col(k | (1 << d))).norm() * Lmm));
        }
    }

    // ---- generalized alpha
    const T alpha_m = 0.5 * (3.0 - rho_inf) / (1.0 + rho_inf);
    const T alpha_f = 1.0 / (1.0 + rho_inf);
    const T gamma   = 0.5 + alpha_m - alpha_f;
    const T D = mms.D, rho = mms.rho;

    // ---- assembler
    gsExprAssembler<T> A(1, 1);
    A.setIntegrationElements(dbasis);
    typedef typename gsExprAssembler<T>::geometryMap geometryMap;
    typedef typename gsExprAssembler<T>::space       space;
    typedef typename gsExprAssembler<T>::solution    solution;
    geometryMap G = A.getMap(mp);
    space       w = A.getSpace(dbasis);

    gsMatrix<T> Nnew, dNnew, Nold, dNold, dNupdate, Q;
    gsMultiPatch<T> mp_nold, mp_dnold;
    auto nold  = A.getCoeff(mp_nold);
    auto dnold = A.getCoeff(mp_dnold);
    solution nnew_sol  = A.getSolution(w, Nnew);
    solution dnnew_sol = A.getSolution(w, dNnew);
    gsConstantFunction<T> af_fun(alpha_f, 3), am_fun(alpha_m, 3);
    auto af = A.getCoeff(af_fun);
    auto am = A.getCoeff(am_fun);

    fkMMSFunction<T> uFun(mms, 0), fFun(mms, 1);
    auto uex  = A.getCoeff(uFun, G);
    auto fsrc = A.getCoeff(fFun, G);

    auto N     = nold  + af * (nnew_sol - nold);
    auto dN    = dnold + am * (dnnew_sol - dnold);
    auto gradN = igrad(nold, G) + af * (igrad(nnew_sol, G) - igrad(nold, G));

    // \int w dN + D grad(w).grad(N) - rho w N(1-N) - w f = 0
    auto residual = w * dN + D * igrad(w, G) * gradN.tr()
                  + (-rho) * w * N.val() * (1.0 - N.val())
                  - w * fsrc;

    gsBoundaryConditions<T> bc; // none: zero flux is natural (and exact for u_ex)
    bc.setGeoMap(mp);
    w.setup(bc, dirichlet::l2Projection, 0);
    {
        gsDofMapper pmap(dbasis);
        for (size_t k = 0; k != periodicPairs.size(); ++k)
            pmap.matchDof(0, periodicPairs[k].first, 0, periodicPairs[k].second);
        pmap.finalize();
        w.setupMapper(give(pmap));
    }
    A.initSystem();
    res.dofs    = A.numDofs();
    res.quadPts = gsQuadrature::get(dbasis.basis(0), A.options()).numNodes() * tb->numElements();

    // error evaluator: one extra Gauss point per direction
    gsExprEvaluator<T> ev(A);
    ev.options().update(A.options(), gsOptionList::addIfUnknown);
    ev.options().setInt("quB", 2);
    T normL2 = 0, normH1 = 0;
    auto errors = [&](T & eL2, T & eH1)
    {
        eL2    = math::sqrt(ev.integral((nnew_sol - uex).sqNorm() * meas(G)));
        eH1    = math::sqrt(ev.integral((igrad(nnew_sol, G) - igrad(uex)).sqNorm() * meas(G)));
        normL2 = math::sqrt(ev.integral(uex.sqNorm() * meas(G)));
        normH1 = math::sqrt(ev.integral(igrad(uex).sqNorm() * meas(G)));
    };

    // ---- initial condition: L2 projection of u_ex(.,0) over Omega
    mms.time = 0;
    {
        A.assemble(w * w.tr() * meas(G), w * uex * meas(G));
        fkSolveLinear<T>(linSolver, A.matrix(), A.rhs(), Nold, cgMaxIt, cgTol);
    }
    gsMatrix<T> coefs;
    {
        solution s0 = A.getSolution(w, Nold);
        s0.extract(coefs, 0);
    }
    mp_nold.addPatch(dbasis.basis(0).makeGeometry(coefs));
    mp_dnold.addPatch(dbasis.basis(0).makeGeometry(gsMatrix<T>::Zero(dbasis.basis(0).size(),1)));
    Nnew = Nold;
    T eL2, eH1;
    errors(eL2, eH1);
    res.eL2ic = eL2 / normL2;

    // ---- consistent initial rate:  M dN0 = -(residual with dN = 0, N = N0, t = 0)
    {
        dNnew.setZero(A.numDofs(), 1); // dN = 0 in the residual, N = N0 (Nnew = Nold)
        A.initSystem();
        A.assemble(residual * meas(G));
        Q = A.rhs();
        A.initSystem();
        A.assemble(w * w.tr() * meas(G));
        gsSparseMatrix<T> Ms = A.giveMatrix();
        gsMatrix<T> rhs0 = -Q;
        fkSolveLinear<T>(linSolver, Ms, rhs0, dNold, cgMaxIt, cgTol);
        dNnew = dNold;
        dnnew_sol.extract(mp_dnold);
    }

    // ---- constant part of the tangent
    A.initSystem();
    A.assemble(meas(G) * (w * w.tr() * alpha_m +
               (alpha_f * gamma * dt) * (D * igrad(w, G) * igrad(w, G).tr())));
    gsSparseMatrix<T> K_const = A.giveMatrix(), K;

    std::ofstream ef((out + "/errors_r" + util::to_string(numRefine) + ".csv").c_str());
    ef << std::setprecision(12) << "TimeStep,Time,eL2_rel,eH1_rel,eL2,eH1,NewtonIts\n"
       << 0 << "," << 0 << "," << res.eL2ic << "," << eH1 / normH1 << "," << eL2 << "," << eH1 << ",0\n";

    // ---- time loop
    const index_t maxIt = 50;
    for (index_t step = 0; step < maxSteps; ++step)
    {
        Nnew  = Nold;
        dNnew = (gamma - 1.0) / gamma * dNold;
        mms.time = (step + alpha_f) * dt; // the residual lives at t_{n+alpha_f}

        T res0 = 0, resNorm = 0;
        index_t its = maxIt;
        for (index_t it = 0; it < maxIt; ++it)
        {
            A.initMatrix();
            A.clearRhs();
            A.assemble(residual * meas(G));
            Q = A.rhs();
            resNorm = Q.norm();
            if (it == 0) res0 = resNorm;
            if (it > 0 && (resNorm < newtonTol * res0 || resNorm < newtonAbsTol)) { its = it; break; }

            A.initMatrix();
            A.assemble(meas(G) * (-alpha_f * gamma * dt) * (rho * w * (1.0 - 2.0 * N.val()) * w.tr()));
            K = A.giveMatrix();
            K += K_const;
            gsMatrix<T> rhs = -Q;
            res.linIts += fkSolveLinear<T>(linSolver, K, rhs, dNupdate, cgMaxIt, cgTol);
            dNnew += dNupdate;
            Nnew.noalias() += (gamma * dt) * dNupdate;
        }
        if (its == maxIt)
            gsWarn << "Newton did not converge (|Q| = " << resNorm << ", |Q0| = " << res0 << ").\n";
        res.newtonIts += its;

        nnew_sol.extract(mp_nold);
        dnnew_sol.extract(mp_dnold);
        Nold  = Nnew;
        dNold = dNnew;

        mms.time = (step + 1) * dt;
        errors(eL2, eH1);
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
    real_t D = 1.0, rho = 0.1, L = 50; // mm^2/day, 1/day, mm per box unit
    real_t dt = 0.1;
    index_t maxSteps = 10;
    index_t rmin = 1, rmax = 3, refTor = 1;
    real_t  rho_inf = 0.5, newtonTol = 1e-9, newtonAbsTol = 1e-12;
    real_t  c0 = 0.5, c1 = 0.4, m = 2;
    std::string linSolver = "cgdiag", out = "00_mms_bf";
    index_t cgMaxIt = 50000;
    real_t  cgTol   = 1e-12;

    gsCmdLine cmd("Fisher-Kolmogorov MMS convergence study on the BODY-FITTED solid torus");
    cmd.addReal("D", "diffusivity", "Diffusivity D [mm^2/day]", D);
    cmd.addReal("p", "rho", "Proliferation rate rho [1/day]", rho);
    cmd.addReal("L", "length", "Physical length of one box unit [mm]", L);
    cmd.addReal("t", "dt", "Time step [day]", dt);
    cmd.addInt ("N", "Nsteps", "Number of time steps (T = dt N)", maxSteps);
    cmd.addInt ("", "rmin", "Coarsest uniform refinement level", rmin);
    cmd.addInt ("", "rmax", "Finest uniform refinement level", rmax);
    cmd.addInt ("", "refTor", "Extra refinements in the toroidal direction (every level)", refTor);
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
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    gsMultiPatch<> mp = makeTorus<real_t>(tp);

    fkMMS<real_t> mms;
    mms.tp = tp; mms.c0 = c0; mms.c1 = c1; mms.m = m;
    mms.Tend = dt * maxSteps;
    mms.D    = D / (L * L); // box units
    mms.rho  = rho;

    {   // balance of the three terms of the operator (typical magnitudes)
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
        gsInfo << "---- level r = " << r << " (refTor " << refTor << ") ----\n";
        R.push_back(solveLevel<real_t>(mp, mms, r, refTor, dt, maxSteps, rho_inf, newtonTol, newtonAbsTol, L,
                                       linSolver, cgMaxIt, cgTol, out));
        const mmsResult & s = R.back();
        gsInfo << "  DoFs " << s.dofs << ", h " << s.h << " mm, eL2 " << s.eL2 << ", eH1 "
               << s.eH1 << ", eL2(IC) " << s.eL2ic << ", " << s.time << " s\n";
    }

    // ---- table with observed orders, and the csv
    std::ofstream cf((out + "/convergence.csv").c_str());
    cf << std::setprecision(12)
       << "method,level,refTor,h_mm,DoFs,elements,quadPts,eL2_rel,eH1_rel,eL2,eH1,eL2max_rel,"
          "eL2_IC_rel,rate_L2,rate_H1,newtonIts,linIts,time_s\n";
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
        cf << "bodyfitted," << R[i].level << "," << refTor << "," << R[i].h << "," << R[i].dofs << ","
           << R[i].elements << "," << R[i].quadPts << "," << R[i].eL2 << "," << R[i].eH1 << ","
           << R[i].eL2abs << "," << R[i].eH1abs << "," << R[i].eL2max << "," << R[i].eL2ic << ","
           << (i ? std::to_string(rL2) : "") << "," << (i ? std::to_string(rH1) : "") << ","
           << R[i].newtonIts << "," << R[i].linIts << "," << R[i].time << "\n";
    }
    gsInfo << "Expected for p = 2: rate_L2 -> 3, rate_H1 -> 2.\n"
           << "Written: " << out << "/convergence.csv\n";
    return EXIT_SUCCESS;
}
