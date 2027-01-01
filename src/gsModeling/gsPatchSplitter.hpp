/** @file gsPatchSplitter.hpp
    @brief Implementation of gsPatchSplitter<T>: Planar Quadrilateral Domain Decomposition.

    Decomposes 2D planar domains (gsPlanarDomain) into conforming multi-patch
    tensor B-spline geometries (gsMultiPatch) suitable for isogeometric analysis
    and downstream AS-G1 reparametrization (gsASG1LocalFitter / gsAsG1GeometryGenerator).

    Key Properties & Implemented Pipeline:
    1. Exact CAD boundary preservation: outer boundary curves (and hole curves)
       are retained verbatim or subdivided via exact B-spline splitting (splitAt)
       and knot harmonization without perturbing boundary control points.
    2. Hole-free decomposition: evaluates structural quad layouts (convex 1-patch
       preservation, O-grid, ribbon, reflex L-cut, star fans/kites, comb spine-teeth)
       and triangulation-based 1-to-3 Catmull-Clark quadification fallback, selecting
       the lowest-cost valid candidate by patch count and distortion energy.
    3. Domains with holes: quad-ring and block-ring decomposition templates for
       single-hole and supported multi-hole topologies.
    4. Parameterization & validation: Coons blending with interior-only, barrier-guarded
       smoothing; checks conformity, exact boundary match, per-patch nonzero
       single-sign Jacobian determinant, strictly convex patch corners, and absence
       of self-intersections or patch overlaps.

    This file is part of the G+Smo library.
    Author(s): F. Hasanova, Antigravity
*/

#pragma once

#include <gsModeling/gsPatchSplitter.h>
#include <gsModeling/gsPlanarDomainGenerator.h>
#include <gsModeling/gsPatchSplitterGeom.hpp>
#include <gsModeling/gsPatchSplitterTriMesh.hpp>
#include <gsModeling/gsPatchSplitterTemplates.hpp>
#include <gsModeling/gsPatchSplitterMAT.hpp>
#include <gsModeling/gsPatchSplitterPolychord.hpp>
#include <gsModeling/gsPatchSplitterCrossField.hpp>
#include <gsModeling/gsPatchSplitterMotorcycle.hpp>
#include <gsModeling/gsPatchSplitterMerged.hpp>
#include <gsModeling/gsASG1LocalFitter.h>
#include <gsModeling/gsCoonsPatch.h>
#include <array>
#include <gsNurbs/gsBSpline.h>
#include <gsNurbs/gsTensorBSpline.h>
#include <gsNurbs/gsKnotVector.h>
#include <gsIO/gsReadFile.h>
#include <gsIO/gsWriteParaview.h>
#include <gsMatrix/gsSparseMatrix.h>
#include <gsMatrix/gsSparseSolver.h>

#include <vector>
#include <cmath>
#include <algorithm>
#include <map>
#include <set>
#include <iostream>
#include <iomanip>
#include <limits>
#include <memory>

namespace gismo {

// ============================================================================
// Constructor & Ingestion
// ============================================================================

template <class T>
gsOptionList gsPatchSplitter<T>::defaultOptions()
{
    gsOptionList opt;
    opt.addInt("Strategy", "0: Auto/Hybrid, 1: CrossField, 2: ConcaveCut/MAT, 3: Template, 4: PolychordOnly, 5: FieldGuidedMedialPairing", 0);
    opt.addReal("TargetAspectRatio", "Target patch aspect ratio Lu/Lv", 1.0);
    opt.addReal("MaxAspectRatio", "Preferred maximum patch aspect ratio", 2.0);
    opt.addReal("PatchCountWeight", "Penalty weight per patch in polychord optimization", 0.18);
    opt.addReal("AngleThresholdDeg", "Boundary corner angle above which corner is split", 135.0);
    opt.addReal("MinCornerAngleDeg", "Minimum admissible patch corner tangent angle (deg)", 12.0);
    opt.addReal("MaxCornerAngleDeg", "Maximum admissible patch corner tangent angle (deg)", 155.0);
    opt.addReal("StripCollapseRatio", "Relative distance to snap parallel separatrices", 0.25);
    opt.addReal("SmoothJointTolDeg", "Boundary angle deviation from 180 deg below which CAD curve joints are treated as smooth G1", 22.0);
    opt.addReal("TMeshARWeight", "Aspect-ratio regularization weight in T-mesh integer quantization (multigrid-friendly)", 0.35);
    opt.addInt("Degree", "Target B-spline degree (>= 3 for ArgyrisSplines)", 3);
    opt.addInt("Regularity", "Target spline regularity r (1 <= r <= p - 2)", 1);
    opt.addInt("MinKnotSpans", "Minimum knot spans per patch direction (>= 3 for ArgyrisSplines)", 3);
    opt.addInt("MaxPatches", "Maximum admissible patch count for macro-patch decomposition", 140);
    opt.addSwitch("EnablePolychordSplitting", "Run global polychord aspect-ratio optimization in compute()", true);
    opt.addSwitch("ApplyASG1Fitting", "Run gsASG1LocalFitter in formatForArgyris()", false);
    opt.addInt("ParameterizationMethod", "0: Coons + Spring + Winslow, 1: Coons + gsBarrierPatch (if enabled)", 0);
    opt.addSwitch("PolychordCollapse", "Run polychord sheet collapse with re-optimization in postProcessSplit()", true);
    opt.addInt("PolychordCollapseMaxTrials", "Maximum collapse trials per domain", 150);
    opt.addReal("PolychordCollapseMaxSeconds", "Wall-time budget (s) for polychord collapse per domain", 180.0);
    opt.addReal("LayoutScorePatchW", "Layout score patch-count weight", 1.5);
    opt.addReal("LayoutScoreAngleW", "Layout score corner-angle weight", 1.0);
    opt.addReal("LayoutScoreThinW", "Layout score thinness/aspect weight", 1.0);
    opt.addReal("LayoutScoreGradeW", "Layout score grading weight", 1.0);
    opt.addReal("LayoutScoreJacW", "Layout score Jacobian-ratio weight", 1.0);
    opt.addSwitch("DiagonalCollapse", "Run interior valence-3 pair diagonal collapse in simplifyLayoutByPolychordCollapse()", true);
    opt.addSwitch("SeparatrixRemoval", "Run smooth wall-to-wall separatrix removal in simplifyLayoutByPolychordCollapse()", true);
    opt.addSwitch("EdgeRotate", "Run local 2->2 quad edge rotation in simplifyLayoutByPolychordCollapse()", true);
    opt.addSwitch("VertexTrimCollapse", "Run boundary-aware vertex-trim diagonal collapse in simplifyLayoutByPolychordCollapse()", true);
    opt.addSwitch("ORingCavityReblock", "Run generalized local O-ring cavity re-blocking in simplifyLayoutByPolychordCollapse()", true);
    opt.addInt("CollapseCheckPerOp", "Max diagonal/separatrix candidates evaluated per round", 8);
    opt.addInt("CandidatePoolSize", "Number of top pool alternatives evaluated with collapse (0 disables)", 4);
    opt.addReal("CandidatePoolCollapseSeconds", "Per-alternative collapse wall-time budget (s)", 40.0);
    opt.addReal("CandidatePoolMaxSeconds", "Total pool evaluation wall-time budget (s)", 150.0);
    return opt;
}

template <class T>
gsPatchSplitter<T>::gsPatchSplitter()
    : m_options(defaultOptions())
{
}

template <class T>
gsPatchSplitter<T>::gsPatchSplitter(const gsPlanarDomain<T>& domain)
    : m_domain(domain),
      m_hasDomain(true),
      m_options(defaultOptions())
{
}

template <class T>
gsPatchSplitter<T>::gsPatchSplitter(const gsMultiPatch<T>& inputMp)
    : m_inputMp(inputMp),
      m_hasInputMp(true),
      m_options(defaultOptions())
{
}

template <class T>
void gsPatchSplitter<T>::setDomain(const gsPlanarDomain<T>& domain)
{
    m_domain = domain;
    m_hasDomain = true;
    m_hasInputMp = false;
    m_didDomainReblock = false;
    m_cachedDomainMinCornerAngle = -1;
    m_bestCandidate = SplittingCandidate();
    m_candidatePool.clear();
    m_poolCollapsed = false;
}

template <class T>
void gsPatchSplitter<T>::setMultiPatch(const gsMultiPatch<T>& inputMp)
{
    m_inputMp = inputMp;
    m_hasInputMp = true;
    m_didDomainReblock = false;
    m_bestCandidate = SplittingCandidate();
    m_candidatePool.clear();
    m_poolCollapsed = false;
}

template <class T>
void gsPatchSplitter<T>::loadDomainFromXml(const std::string& xml_file)
{
    gsReadFile<T> rf(xml_file);
    memory::unique_ptr<gsPlanarDomain<T>> pDom = rf;
    if (pDom) {
        m_domain = *pDom;
        m_hasDomain = true;
        m_hasInputMp = false;
        m_didDomainReblock = false;
        m_cachedDomainMinCornerAngle = -1;
        m_bestCandidate = SplittingCandidate();
        m_candidatePool.clear();
        m_poolCollapsed = false;
    } else {
        GISMO_ERROR("XML file " << xml_file << " does not contain a gsPlanarDomain.");
    }
}

template <class T>
void gsPatchSplitter<T>::setStrategy(Strategy strategy)
{
    m_strategy = strategy;
    m_options.setInt("Strategy", static_cast<int>(strategy));
}

template <class T>
void gsPatchSplitter<T>::setDegree(int degree)
{
    m_degree = std::max(1, degree);
    m_options.setInt("Degree", m_degree);
}

template <class T>
void gsPatchSplitter<T>::setWeights(T weightPatches, T weightDistortion)
{
    m_weightPatches = weightPatches;
    m_weightDistortion = weightDistortion;
}

template <class T>
T gsPatchSplitter<T>::getDomainMinCornerAngleDeg() const
{
    if (m_cachedDomainMinCornerAngle < 0 && m_hasDomain) {
        m_cachedDomainMinCornerAngle = internal_splitter::computeDomainMinCornerAngleDeg(m_domain);
    }
    return (m_cachedDomainMinCornerAngle >= 0) ? m_cachedDomainMinCornerAngle : T(90);
}

// ============================================================================
// Approach 1: Boundary-Aligned 4-RoSy Harmonic Cross-Field Decomposition
// ============================================================================

template <class T>
typename gsPatchSplitter<T>::SplittingCandidate
gsPatchSplitter<T>::computeCrossFieldSplitting(int extBestP)
{
    using namespace internal_splitter;
    SplittingCandidate bestCand;
    bestCand.methodUsed = "HarmonicCrossField";
    bestCand.isValid = false;

    if (m_domain.numLoops() == 0) return bestCand;

    const gsMatrix<T> bbox = m_domain.boundingBox();
    const T diag = std::hypot(bbox(0, 1) - bbox(0, 0), bbox(1, 1) - bbox(1, 0));
    if (diag <= T(1e-12)) return bestCand;

    const T domMinAng = getDomainMinCornerAngleDeg();
    const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
    const T effMinAng = (m_domain.numHoles() > 0)
                      ? std::min(minAngTol, std::max(T(4.0), minAngTol - T(4.0)))
                      : std::min(minAngTol, std::max(T(4.0), minAngTol - T(3.5)));
    const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
    const T effMaxAng = std::max(maxAngTol, T(164.9));
    const int maxPatchesCap = std::max(1, static_cast<int>(m_options.getInt("MaxPatches")));
    const int cfCap = (extBestP > 0)
                    ? std::min(maxPatchesCap, extBestP + std::max(14, extBestP / 3))
                    : maxPatchesCap;
    const int cfPreCap = (extBestP > 0) ? (cfCap + 24) : (maxPatchesCap + 80);
    const T stripRatio = static_cast<T>(m_options.getReal("StripCollapseRatio"));
    const T angThresh  = static_cast<T>(m_options.getReal("AngleThresholdDeg"));
    const T smoothJointTol = static_cast<T>(m_options.getReal("SmoothJointTolDeg"));
    const T tmeshARWeight  = static_cast<T>(m_options.getReal("TMeshARWeight"));

    // Stage 0: Virtual G1-Consolidated CAD Boundary Loops
    std::vector<VirtualCADLoop<T>> vloops = buildVirtualCADLoops(m_domain, m_degree, smoothJointTol);

    // Stage 1: Solve Curvature-Regularized Robin MBO 4-RoSy Cross-Field ONCE on the background FEM mesh
    const T targetH = diag / ((m_domain.numHoles() >= 4) ? T(26) : T(22));
    TriMeshData<T> fineMesh;
    if (!buildConstrainedDomainTriangulation(m_domain, m_degree, targetH, true, 0, fineMesh))
        return bestCand;
    applyDomainLawsonFlips(fineMesh);
    refineInteriorTriangles(fineMesh, targetH, 2);

    CrossFieldMeshAccel<T> accel;
    accel.build(fineMesh);
    CrossFieldSolution<T> cf = solveRegularized4RoSy(fineMesh, vloops, &accel);

    auto repairMicroFolds = [&](gsMultiPatch<T>& mpFix) -> int {
        int remNeg = 0;
        for (size_t p = 0; p < mpFix.nPatches(); ++p) {
            T d0 = evalPatchMinDetDense(mpFix.patch(p), 49);
            if (d0 <= T(1e-8)) {
                if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&mpFix.patch(p))) {
                    gsTensorBSpline<2, T> bk(*tb);
                    quickHarmonicPatchRepair(*tb, T(1e-7));
                    T d1 = evalPatchMinDetDense(*tb, 49);
                    if (d1 < d0) { *tb = bk; d1 = d0; }
                    if (d1 <= T(1e-8)) {
                        try {
                            gsMultiPatch<T> bndC;
                            bndC.addPatch(tb->boundary(boundary::south));
                            bndC.addPatch(tb->boundary(boundary::east));
                            bndC.addPatch(tb->boundary(boundary::north));
                            bndC.addPatch(tb->boundary(boundary::west));
                            gsSpringPatch<T> sp(bndC);
                            const gsGeometry<T>& res = sp.compute();
                            if (const auto* sTb = dynamic_cast<const gsTensorBSpline<2, T>*>(&res)) {
                                T d2 = evalPatchMinDetDense(*sTb, 49);
                                if (d2 > d1) { *tb = *sTb; d1 = d2; }
                            }
                        } catch (...) {}
                    }
                    d0 = d1;
                }
                if (d0 <= T(1e-8)) ++remNeg;
            }
        }
        return remNeg;
    };
    auto scoreCand = [&](const SplittingCandidate& c) -> T {
        std::vector<std::vector<patchCorner>> evs;
        c.multiPatch.topology().getEVs(evs, false);
        T maxER = evalMultiPatchMaxEdgeRatio(c.multiPatch);
        T ratioPen = (maxER > T(5.0)) ? T(1.5) * (maxER - T(5.0)) : T(0);
        T angPen = ((c.maxCornerAngleDeg > T(146.0)) ? T(0.35) * (c.maxCornerAngleDeg - T(146.0)) : T(0))
                 + ((c.minCornerAngleDeg < T(22.0))  ? T(0.60) * (T(22.0) - c.minCornerAngleDeg) : T(0));
        T detPen = (c.minJacobianDet < T(1e-4)) ? T(6.0) : T(0);
        T globalBonus = (c.numPatches <= 32) ? -T(2.5) : T(0);
        return m_weightPatches * static_cast<T>(c.numPatches)
             + m_weightDistortion * c.distortionEnergy
             + T(0.25) * static_cast<T>(evs.size())
             + ratioPen + angPen + detPen + globalBonus;
    };

    const int compactTarget = (m_domain.numHoles() == 0) ? 6
                            : (m_domain.numHoles() == 1 ? 6 : std::max(12, 5 * m_domain.numHoles() + 4));
    std::set<std::tuple<int, long long, long long>> seenCfPool;
    auto evaluateAndRegister = [&](gsMultiPatch<T>& candMp, const std::string& label) -> bool {
        if (candMp.nPatches() == 0 || static_cast<int>(candMp.nPatches()) > cfPreCap)
            return false;
        // Skip expensive relaxation if we already have a much smaller well-conditioned candidate
        if (bestCand.isValid && static_cast<int>(candMp.nPatches()) > bestCand.numPatches + 12 &&
            bestCand.minJacobianDet > T(2e-4) && bestCand.maxCornerAngleDeg <= T(150.0))
            return false;

        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        if (2 * candMp.nInterfaces() + candMp.nBoundary() != 4 * candMp.nPatches())
            return false;

        auto checkConforming = [](gsMultiPatch<T>& m) -> bool {
            m.computeTopology(T(1e-4), false, false);
            return (2 * m.nInterfaces() + m.nBoundary() == 4 * m.nPatches());
        };

        int curNeg = repairMicroFolds(candMp);

        // 1. Pre-reduction interior-vertex smoothing + bad-corner angle relaxation (on clean low-knot curves)
        if (candMp.nPatches() >= 2 && candMp.nPatches() <= 160) {
            gsMultiPatch<T> preV(candMp);
            int negBefore = curNeg;
            relaxInteriorVertices(candMp, 5);
            relaxBadCornerAngles(candMp, effMinAng, effMaxAng, 2);
            int negAfter = repairMicroFolds(candMp);
            if (!checkConforming(candMp) || negAfter > negBefore) {
                candMp = give(preV);
                curNeg = negBefore;
            } else {
                curNeg = negAfter;
            }
        }

        // 2. Single-pass Polychord dual-sheet strip collapse (NO repeated harmonizeMultiPatchKnots blow-up!)
        if (candMp.nPatches() > 2) {
            int negBefore = curNeg;
            gsMultiPatch<T> redMp(candMp);
            if (reducePolychordStrips(redMp) && redMp.nPatches() > 0 && redMp.nPatches() < candMp.nPatches()) {
                redMp.computeTopology(T(1e-4), false, false);
                int negAfter = repairMicroFolds(redMp);
                if (checkConforming(redMp) && negAfter <= negBefore) {
                    candMp = give(redMp);
                    curNeg = negAfter;
                }
            }
        }

        if (static_cast<int>(candMp.nPatches()) > cfCap)
            return false;

        // 3. Post-reduction interior-vertex smoothing, corner-angle rescue, and Winslow + coupled relaxation
        if (candMp.nPatches() >= 2) {
            gsMultiPatch<T> preV(candMp);
            int negBefore = curNeg;
            relaxInteriorVertices(candMp, 5);
            relaxBadCornerAngles(candMp, effMinAng, effMaxAng, 3);
            int negAfter = repairMicroFolds(candMp);
            if (!checkConforming(candMp) || negAfter > negBefore) {
                candMp = give(preV);
                curNeg = negBefore;
            } else {
                curNeg = negAfter;
            }
        }
        {
            gsMultiPatch<T> preWin(candMp);
            int negBefore = curNeg;
            optimizeWinslowBarrier(candMp);
            int negAfter = repairMicroFolds(candMp);
            if (!checkConforming(candMp) || negAfter > negBefore) {
                candMp = give(preWin);
                curNeg = negBefore;
            } else {
                curNeg = negAfter;
            }
        }
        if (candMp.nPatches() >= 2 && candMp.nPatches() <= 140) {
            gsMultiPatch<T> preCpl(candMp);
            int negBefore = curNeg;
            optimizeCoupledInterfacesAndInteriors(candMp, T(1e-7), 22, true);
            int negAfter = repairMicroFolds(candMp);
            if (!checkConforming(candMp) || negAfter > negBefore) {
                candMp = give(preCpl);
                curNeg = negBefore;
            } else {
                curNeg = negAfter;
            }
        }
        if (candMp.nPatches() >= 2) {
            gsMultiPatch<T> preAng(candMp);
            int negBefore = curNeg;
            relaxBadCornerAngles(candMp, effMinAng, effMaxAng, 3);
            int negAfter = repairMicroFolds(candMp);
            if (!checkConforming(candMp) || negAfter > negBefore) {
                candMp = give(preAng);
                curNeg = negBefore;
            } else {
                curNeg = negAfter;
            }
        }

        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-4), false, false);
        curNeg = repairMicroFolds(candMp);

        // 4. Symmetric 3-span interior-DOF rescue for strongly curved low-patch layouts (e.g. amoeba P=5/24)
        //    where 1-span cubic interiors (only 2x2 interior coefs) lack freedom to untangle curved lobes!
        if (curNeg > 0 && candMp.nPatches() <= 64) {
            gsMultiPatch<T> refMp(candMp);
            const int negPre = curNeg;
            for (size_t p = 0; p < refMp.nPatches(); ++p) {
                if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&refMp.patch(p))) {
                    safeNormalizeKnotVector01(tb->knots(0));
                    safeNormalizeKnotVector01(tb->knots(1));
                    for (int d = 0; d < 2; ++d) {
                        if (tb->knots(d).unique().size() < 4) {
                            tb->insertKnot(T(1) / T(3), d, 1);
                            tb->insertKnot(T(2) / T(3), d, 1);
                        }
                    }
                }
            }
            harmonizeMultiPatchKnots(refMp);
            repairMicroFolds(refMp);
            optimizeWinslowBarrier(refMp);
            gsASG1LocalFitter<T>::unifyPatchOrientations(refMp);
            int negAfter = repairMicroFolds(refMp);
            if (refMp.nPatches() >= 2) {
                optimizeCoupledInterfacesAndInteriors(refMp, T(1e-7), 18, true);
                gsASG1LocalFitter<T>::unifyPatchOrientations(refMp);
                negAfter = repairMicroFolds(refMp);
            }
            if (checkConforming(refMp) && negAfter < negPre) {
                candMp = give(refMp);
                curNeg = negAfter;
            }
        }


        std::string vErr;
        if (!validateMultiPatch(m_domain, candMp, T(1e-4), &vErr, effMinAng, effMaxAng))
            return false;
        if (curNeg > 0)
            return false;

        T minDet = 0, minA = 0, maxA = 180;
        T energy = evaluateDistortionEnergy(candMp, &minDet, &minA, &maxA);
        if (minDet <= T(1e-8) || maxA > effMaxAng)
            return false;

        SplittingCandidate cand;
        cand.multiPatch = give(candMp);
        cand.numPatches = static_cast<int>(cand.multiPatch.nPatches());
        cand.minJacobianDet = minDet;
        cand.distortionEnergy = energy;
        cand.minCornerAngleDeg = minA;
        cand.maxCornerAngleDeg = maxA;
        cand.methodUsed = label.empty() ? "HarmonicCrossField" : label;
        cand.isValid = true;

        auto cfPoolKey = std::make_tuple(
            cand.numPatches,
            static_cast<long long>(std::llround(cand.minJacobianDet * T(1e9))),
            static_cast<long long>(std::llround(cand.minCornerAngleDeg * T(1e3))));
        if (seenCfPool.insert(cfPoolKey).second)
            m_candidatePool.push_back(cand);

        if (!bestCand.isValid || scoreCand(cand) < scoreCand(bestCand))
            bestCand = give(cand);

        T bestER = evalMultiPatchMaxEdgeRatio(bestCand.multiPatch);
        return (bestCand.isValid && bestCand.numPatches <= compactTarget &&
                bestCand.maxCornerAngleDeg <= T(146.0) && bestCand.minCornerAngleDeg >= T(22.0) &&
                bestER <= T(5.5));
    };

    // Stage 2A: Poisson-Torsion Curved 5-Patch O-Grid for smooth 0-corner hole-free domains (e.g. circle, amoeba)
    if (m_domain.numHoles() == 0 && !vloops.empty() && vloops[0].corners.empty()) {
        gsMultiPatch<T> ogridMp;
        bool builtO = buildHarmonicCurvedOGrid(m_domain, vloops, fineMesh, accel, m_degree, ogridMp);
        if (builtO) {
            if (evaluateAndRegister(ogridMp, "HarmonicCrossField"))
                return bestCand;
        }
    }

    // Stage 2B + Stage 3 (Primary Engine 1): Simultaneous Motorcycle T-Mesh + Native Integer Quantization
    for (int reflexMode : {0, 1}) {
        TMeshGraph<T> tmesh;
        bool builtT = buildSimultaneousMotorcycleTMesh(
            m_domain, vloops, fineMesh, cf, accel, m_degree, reflexMode, tmesh);
        if (!builtT) continue;
        bool quantOk = quantizeTMeshMinimalPatches(tmesh, tmeshARWeight, cfCap);
        if (!quantOk) continue;

        gsMultiPatch<T> motoMp;
        if (emitQuantizedTMeshPatches(tmesh, vloops, m_degree, motoMp)) {
            if (evaluateAndRegister(motoMp, "HarmonicCrossField"))
                return bestCand;
        }
    }

    // Engine 1b (Legacy fallback): MBO Curved-Streamline Separatrix Arrangement + Corridor Merging + Local Even-Gon Splitting
    {
        gsMultiPatch<T> sepMp;
        std::string label;
        if (buildCrossFieldSeparatrixFromSolved(
                m_domain, fineMesh, cf, accel, m_degree, stripRatio, angThresh, cfCap, sepMp, label)) {
            if (evaluateAndRegister(sepMp, label))
                return bestCand;
        }
    }

    // Engine 2: MBO Cross-Field-Aligned Coarse Blossom-Quad + Dual-Path Zipper + Curved Cross-Field Interior Edges
    runCrossFieldBlossomQuadEngine(
        m_domain, fineMesh, cf, accel, m_degree, minAngTol, maxAngTol, cfCap, evaluateAndRegister);

    return bestCand;
}

// ============================================================================
// Hole-Free Structural & Triangulation-Quad Decomposition Helpers
// ============================================================================

template <class T>
typename gsPatchSplitter<T>::SplittingCandidate
gsPatchSplitter<T>::computeHoleFreeStructuralSplitting()
{
    using namespace internal_splitter;

    SplittingCandidate bestCand;
    bestCand.methodUsed = "MedialAxisSkeleton";
    bestCand.isValid = false;

    const auto& outer = m_domain.outer();
    const int K = outer.size();
    if (K == 0) return bestCand;

    std::vector<CurveSeg<T>> origSegs;
    origSegs.reserve(K);
    for (int i = 0; i < K; ++i)
        origSegs.emplace_back(outer.curve(i), m_degree);

    std::vector<gsPoint2D<T>> outerPoly = sampleCurveLoopPoly(outer, 24);
    gsPoint2D<T> centroid = polygonCentroid(outerPoly);

    // Analyze outer vertices & sharp/reflex angles
    std::vector<gsPoint2D<T>> verts(K);
    std::vector<bool> isSharp(K, false), isReflex(K, false);
    int nSharp = 0, nReflex = 0;
    for (int i = 0; i < K; ++i) {
        verts[i] = origSegs[i].p0();
        const auto& prevBsp = *origSegs[(i + K - 1) % K].bsp;
        const auto& nextBsp = *origSegs[i].bsp;
        auto din  = evalCurveDeriv(prevBsp, T(1));
        auto dout = evalCurveDeriv(nextBsp, T(0));
        T n1 = std::hypot(din.x, din.y), n2 = std::hypot(dout.x, dout.y);
        if (n1 > 1e-14 && n2 > 1e-14) {
            T cr = (din.x * dout.y - din.y * dout.x) / (n1 * n2);
            T dt = (din.x * dout.x + din.y * dout.y) / (n1 * n2);
            T ang = std::atan2(cr, dt); // CCW: >0 convex turn, <0 reflex turn
            if (std::abs(ang) > T(0.10)) { // > ~5.7 deg
                isSharp[i] = true;
                ++nSharp;
                if (ang < -T(0.10)) {
                    isReflex[i] = true;
                    ++nReflex;
                }
            }
        }
    }

    auto tryFinalize = [&](gsMultiPatch<T>& mp, const std::string& label, SplittingCandidate& out) -> bool {
        if (mp.nPatches() == 0) return false;
        optimizeWinslowBarrier(mp);
        mp.computeTopology(T(1e-5), false, false);
        const T domMinAng = getDomainMinCornerAngleDeg();
        const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
        const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
        if (!validateMultiPatch(m_domain, mp, T(1e-5), nullptr, minAngTol, maxAngTol)) return false;
        T minDet = 0, minA = 0, maxA = 180;
        T energy = evaluateDistortionEnergy(mp, &minDet, &minA, &maxA);
        out.multiPatch = mp;
        out.numPatches = static_cast<int>(mp.nPatches());
        out.minJacobianDet = minDet;
        out.distortionEnergy = energy;
        out.minCornerAngleDeg = minA;
        out.maxCornerAngleDeg = maxA;
        out.methodUsed = label;
        out.isValid = true;
        return true;
    };

    auto registerIfBetter = [&](const SplittingCandidate& cand) {
        if (!cand.isValid) return;
        if (!bestCand.isValid) { bestCand = cand; return; }
        T qNew = m_weightPatches * cand.numPatches + m_weightDistortion * cand.distortionEnergy;
        T qOld = m_weightPatches * bestCand.numPatches + m_weightDistortion * bestCand.distortionEnergy;
        if (qNew < qOld) bestCand = cand;
    };

    // ------------------------------------------------------------------------
    // 1. Single-patch check: "convexish" 4-curve hole-free quad -> 1 patch
    //    (A quad is convexish iff no corner lies in the convex hull of the other 3,
    //     which is equivalent to isStrictlyConvexQuad(c4); also allow convex domain
    //     corner angles up to ~174 deg with Winslow/refined-CP untangling for S-ducts.)
    // ------------------------------------------------------------------------
    if (K == 4) {
        gsPoint2D<T> c4[4] = {verts[0], verts[1], verts[2], verts[3]};
        if (isStrictlyConvexQuad(c4)) {
            const T radToDeg = T(180) / T(3.14159265358979323846);
            T domMinC = T(180), domMaxC = T(0);
            for (int i = 0; i < 4; ++i) {
                auto dPrev = internal_splitter::evalCurveDeriv(*origSegs[(i + 3) % 4].bsp, T(1));
                auto dCurr = internal_splitter::evalCurveDeriv(*origSegs[i].bsp, T(0));
                T nP = std::hypot(dPrev.x, dPrev.y), nC = std::hypot(dCurr.x, dCurr.y);
                if (nP > T(1e-12) && nC > T(1e-12)) {
                    T ux = -dPrev.x / nP, uy = -dPrev.y / nP;
                    T vx = dCurr.x / nC, vy = dCurr.y / nC;
                    T ang = std::atan2(vx * uy - vy * ux, ux * vx + uy * vy) * radToDeg;
                    if (ang <= T(0)) ang += T(360);
                    domMinC = std::min(domMinC, ang);
                    domMaxC = std::max(domMaxC, ang);
                }
            }
            if (domMinC > T(3) && domMaxC < T(174)) {
                const T localMinAng = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinC);
                const T localMaxAng = std::max(static_cast<T>(m_options.getReal("MaxCornerAngleDeg")), std::min(T(175), domMaxC + T(4)));
                for (int rLevel = 0; rLevel <= 2; ++rLevel) {
                    gsMultiPatch<T> mp;
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(origSegs[0], origSegs[1], origSegs[2], origSegs[3], m_degree)));
                    if (rLevel > 0) {
                        if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(0)))
                            tb->uniformRefine(rLevel);
                    }
                    optimizeWinslowBarrier(mp);
                    mp.computeTopology(T(1e-5), false, false);
                    if (validateMultiPatch(m_domain, mp, T(1e-5), nullptr, localMinAng, localMaxAng)) {
                        T minDet = 0, minA = 0, maxA = 180;
                        T energy = evaluateDistortionEnergy(mp, &minDet, &minA, &maxA);
                        SplittingCandidate cand;
                        cand.multiPatch = give(mp);
                        cand.numPatches = 1;
                        cand.minJacobianDet = minDet;
                        cand.distortionEnergy = energy;
                        cand.minCornerAngleDeg = minA;
                        cand.maxCornerAngleDeg = maxA;
                        cand.methodUsed = "SingleConvexQuad";
                        cand.isValid = true;
                        return cand;
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // 2. O-Grid (5 patches): ideal for 1-corner / 2-corner shapes & 4-station shapes
    // ------------------------------------------------------------------------
    {
        std::vector<CurveSeg<T>> bEdges;
        if (K == 1) {
            auto sHalf = origSegs[0].splitArc(T(0.5));
            auto sQ1   = sHalf.first.splitArc(T(0.5));
            auto sQ2   = sHalf.second.splitArc(T(0.5));
            bEdges = {sQ1.first, sQ1.second, sQ2.first, sQ2.second};
        } else if (K == 2) {
            auto s0 = origSegs[0].splitArc(T(0.5));
            auto s1 = origSegs[1].splitArc(T(0.5));
            bEdges = {s0.first, s0.second, s1.first, s1.second};
        } else if (K == 4) {
            bEdges = origSegs;
        }

        if (bEdges.size() == 4) {
            gsPoint2D<T> P[4];
            for (int k = 0; k < 4; ++k) P[k] = bEdges[k].p0();
            gsPoint2D<T> pAvg((P[0].x + P[1].x + P[2].x + P[3].x) * T(0.25),
                              (P[0].y + P[1].y + P[2].y + P[3].y) * T(0.25));

            std::vector<gsPoint2D<T>> centers = {centroid, pAvg};
            // Also test shifting center away from any reflex station (e.g. heart cleft)
            for (int k = 0; k < 4; ++k) {
                gsPoint2D<T> opp = P[(k + 2) % 4];
                centers.emplace_back(T(0.75) * pAvg.x + T(0.25) * opp.x,
                                     T(0.75) * pAvg.y + T(0.25) * opp.y);
            }

            T alphas[3] = {T(0.45), T(0.35), T(0.55)};
            for (const auto& ctr : centers) {
                if (!pointInPolyStrict(ctr, outerPoly, T(1e-5))) continue;
                for (T alpha : alphas) {
                    gsPoint2D<T> Q[4];
                    bool qInside = true;
                    for (int k = 0; k < 4; ++k) {
                        Q[k] = gsPoint2D<T>(ctr.x + alpha * (P[k].x - ctr.x),
                                            ctr.y + alpha * (P[k].y - ctr.y));
                        if (!pointInPolyStrict(Q[k], outerPoly, T(1e-5))) { qInside = false; break; }
                    }
                    if (!qInside || !isStrictlyConvexQuad(Q)) continue;

                    CurveSeg<T> qEdge[4], spoke[4];
                    for (int k = 0; k < 4; ++k) {
                        qEdge[k] = makeStraightSeg(Q[k], Q[(k + 1) % 4], m_degree);
                        spoke[k] = makeStraightSeg(Q[k], P[k], m_degree);
                    }

                    gsMultiPatch<T> mp;
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(qEdge[0], qEdge[1], qEdge[2], qEdge[3], m_degree)));
                    for (int k = 0; k < 4; ++k) {
                        int kn = (k + 1) % 4;
                        mp.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(qEdge[k], spoke[kn], bEdges[k].reversed(), spoke[k].reversed(), m_degree)));
                    }

                    SplittingCandidate cand;
                    if (tryFinalize(mp, "MedialOGrid", cand)) {
                        registerIfBetter(cand);
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // 3. Generalized Ribbon / Spine Decomposition (for 2-curve crescents/lenses)
    // ------------------------------------------------------------------------
    if (K == 2) {
        int mSegsList[2] = {3, 4};
        T tipShifts[2] = {T(0.18), T(0.28)};
        for (int mSegs : mSegsList) {
            std::vector<CurveSeg<T>> botSegs(mSegs), topSegs(mSegs);
            CurveSeg<T> rem0 = origSegs[0];
            CurveSeg<T> rem1 = origSegs[1].reversed(); // Both run V0 -> V1
            for (int s = 0; s < mSegs - 1; ++s) {
                T frac = T(1) / T(mSegs - s);
                auto sp0 = rem0.splitArc(frac);
                botSegs[s] = sp0.first; rem0 = sp0.second;
                auto sp1 = rem1.splitArc(frac);
                topSegs[s] = sp1.first; rem1 = sp1.second;
            }
            botSegs[mSegs - 1] = rem0;
            topSegs[mSegs - 1] = rem1;

            int nMid = mSegs - 1;
            for (T delta : tipShifts) {
                std::vector<gsPoint2D<T>> M(nMid);
                for (int i = 0; i < nMid; ++i) {
                    auto pb = botSegs[i].p1();
                    auto pt = topSegs[i].p1();
                    M[i] = gsPoint2D<T>(T(0.5) * (pb.x + pt.x), T(0.5) * (pb.y + pt.y));
                }
                if (nMid >= 2) {
                    gsPoint2D<T> M0_orig = M[0], Mlast_orig = M[nMid - 1];
                    M[0]        = gsPoint2D<T>((1 - delta) * M0_orig.x + delta * M[1].x,
                                               (1 - delta) * M0_orig.y + delta * M[1].y);
                    M[nMid - 1] = gsPoint2D<T>((1 - delta) * Mlast_orig.x + delta * M[nMid - 2].x,
                                               (1 - delta) * Mlast_orig.y + delta * M[nMid - 2].y);
                }

                std::vector<CurveSeg<T>> bSpoke(nMid), tSpoke(nMid), spine(nMid - 1);
                for (int i = 0; i < nMid; ++i) {
                    bSpoke[i] = makeStraightSeg(botSegs[i].p1(), M[i], m_degree);
                    tSpoke[i] = makeStraightSeg(M[i], topSegs[i].p1(), m_degree);
                }
                for (int i = 0; i < nMid - 1; ++i)
                    spine[i] = makeStraightSeg(M[i], M[i + 1], m_degree);

                gsMultiPatch<T> mp;
                // Left tip kite: (V0, B1, M0, T1)
                mp.addPatch(typename gsGeometry<T>::uPtr(
                    makeCoonsFromCCWCycle(botSegs[0], bSpoke[0], tSpoke[0], topSegs[0].reversed(), m_degree)));
                // Middle pairs
                for (int i = 0; i < nMid - 1; ++i) {
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(botSegs[i + 1], bSpoke[i + 1], spine[i].reversed(), bSpoke[i].reversed(), m_degree)));
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(spine[i], tSpoke[i + 1], topSegs[i + 1].reversed(), tSpoke[i].reversed(), m_degree)));
                }
                // Right tip kite: (M_last, B_last, V1, T_last)
                mp.addPatch(typename gsGeometry<T>::uPtr(
                    makeCoonsFromCCWCycle(bSpoke[nMid - 1].reversed(), botSegs[mSegs - 1],
                                          topSegs[mSegs - 1].reversed(), tSpoke[nMid - 1].reversed(), m_degree)));

                SplittingCandidate cand;
                if (tryFinalize(mp, "MedialRibbon", cand)) {
                    registerIfBetter(cand);
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // 3b. Curved Channel / Serpentine Ribbon Decomposition (for K == 4 ducts)
    //     Splits along opposite boundary curves into M stations, bisecting any
    //     obtuse (> 140 deg) corners cleanly with Catmull-Clark edge halving.
    // ------------------------------------------------------------------------
    if (K == 4) {
        std::vector<gsPoint2D<T>> densePoly = sampleCurveLoopPoly(outer, 96);
        auto segStrictlyInsideDense = [&](const gsPoint2D<T>& a, const gsPoint2D<T>& b) -> bool {
            const int np = static_cast<int>(densePoly.size());
            const T abx = b.x - a.x, aby = b.y - a.y;
            for (int i = 0; i < np; ++i) {
                const auto& c = densePoly[i];
                const auto& d = densePoly[(i + 1) % np];
                const T cdx = d.x - c.x, cdy = d.y - c.y;
                const T denom = abx * cdy - aby * cdx;
                if (std::abs(denom) <= T(1e-14)) continue;
                const T t = ((c.x - a.x) * cdy - (c.y - a.y) * cdx) / denom;
                const T u = ((c.x - a.x) * aby - (c.y - a.y) * abx) / denom;
                if (t > T(0.015) && t < T(0.985) && u >= -T(1e-6) && u <= T(1) + T(1e-6))
                    return false;
            }
            const T sampleT[5] = {T(0.1), T(0.25), T(0.5), T(0.75), T(0.9)};
            for (T t : sampleT) {
                gsPoint2D<T> mid((T(1) - t) * a.x + t * b.x, (T(1) - t) * a.y + t * b.y);
                if (!pointInPolyStrict(mid, densePoly, T(1e-6))) return false;
            }
            return true;
        };

        auto emitTri1to3 = [&](gsMultiPatch<T>& mp,
                               const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C,
                               const CurveSeg<T>& eAB0, const CurveSeg<T>& eAB1, const gsPoint2D<T>& mAB,
                               const CurveSeg<T>& eBC0, const CurveSeg<T>& eBC1, const gsPoint2D<T>& mBC,
                               const CurveSeg<T>& eCA0, const CurveSeg<T>& eCA1, const gsPoint2D<T>& mCA) -> bool
        {
            gsPoint2D<T> O_mid((mAB.x + mBC.x + mCA.x) / T(3), (mAB.y + mBC.y + mCA.y) / T(3));
            gsPoint2D<T> O_tri((A.x + B.x + C.x) / T(3), (A.y + B.y + C.y) / T(3));
            auto check3 = [&](const gsPoint2D<T>& Oc) -> bool {
                gsPoint2D<T> q0[4] = {A, mAB, Oc, mCA};
                gsPoint2D<T> q1[4] = {B, mBC, Oc, mAB};
                gsPoint2D<T> q2[4] = {C, mCA, Oc, mBC};
                return isStrictlyConvexQuad(q0) && isStrictlyConvexQuad(q1) && isStrictlyConvexQuad(q2);
            };
            gsPoint2D<T> O = O_mid;
            if (!check3(O)) {
                if (check3(O_tri)) O = O_tri;
                else return false;
            }
            auto s0 = makeStraightSeg(O, mAB, m_degree);
            auto s1 = makeStraightSeg(O, mBC, m_degree);
            auto s2 = makeStraightSeg(O, mCA, m_degree);
            mp.addPatch(typename gsGeometry<T>::uPtr(makeCoonsFromCCWCycle(eAB0, s0.reversed(), s2, eCA1, m_degree)));
            mp.addPatch(typename gsGeometry<T>::uPtr(makeCoonsFromCCWCycle(eBC0, s1.reversed(), s0, eAB1, m_degree)));
            mp.addPatch(typename gsGeometry<T>::uPtr(makeCoonsFromCCWCycle(eCA0, s2.reversed(), s1, eBC1, m_degree)));
            return true;
        };

        for (int base = 0; base < 2; ++base) {
            CurveSeg<T> botSeg   = origSegs[base];
            CurveSeg<T> rightSeg = origSegs[(base + 1) % 4];
            CurveSeg<T> topSeg   = origSegs[(base + 2) % 4].reversed(); // L[M] -> R[M]
            CurveSeg<T> leftSeg  = origSegs[(base + 3) % 4].reversed(); // L[0] -> L[M]

            const int mVals[4] = {4, 6, 8, 10};
            for (int mIdx = 0; mIdx < 4; ++mIdx) {
                const int M = mVals[mIdx];
                std::vector<CurveSeg<T>> lSegs(M), rSegs(M);
                {
                    CurveSeg<T> remL = leftSeg, remR = rightSeg;
                    for (int j = 0; j < M - 1; ++j) {
                        T frac = T(1) / static_cast<T>(M - j);
                        auto spL = remL.splitArc(frac);
                        auto spR = remR.splitArc(frac);
                        lSegs[j] = spL.first;  remL = spL.second;
                        rSegs[j] = spR.first;  remR = spR.second;
                    }
                    lSegs[M - 1] = remL;
                    rSegs[M - 1] = remR;
                }

                std::vector<gsPoint2D<T>> Lpts(M + 1), Rpts(M + 1);
                std::vector<CurveSeg<T>> hSegs(M + 1);
                Lpts[0] = botSeg.p0(); Rpts[0] = botSeg.p1(); hSegs[0] = botSeg;
                Lpts[M] = topSeg.p0(); Rpts[M] = topSeg.p1(); hSegs[M] = topSeg;

                bool cutsValid = true;
                for (int j = 1; j < M; ++j) {
                    Lpts[j] = lSegs[j].p0();
                    Rpts[j] = rSegs[j].p0();
                    if (!segStrictlyInsideDense(Lpts[j], Rpts[j])) {
                        cutsValid = false;
                        break;
                    }
                    hSegs[j] = makeStraightSeg(Lpts[j], Rpts[j], m_degree);
                }
                if (!cutsValid) continue;

                // Option A: Direct M-quad channel strip
                {
                    gsMultiPatch<T> mpA;
                    for (int j = 0; j < M; ++j) {
                        mpA.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(hSegs[j], rSegs[j], hSegs[j + 1].reversed(), lSegs[j].reversed(), m_degree)));
                    }
                    SplittingCandidate candA;
                    if (tryFinalize(mpA, "CurvedChannelStrip", candA))
                        registerIfBetter(candA);
                }

                // Option B: Conforming diagonal split of obtuse (> 140 deg) end/strip quads + Catmull-Clark midpoint quadification
                std::vector<CurveSeg<T>> h0(M + 1), h1(M + 1), l0(M), l1(M), r0(M), r1(M);
                std::vector<gsPoint2D<T>> hm(M + 1), lm(M), rm(M);
                for (int j = 0; j <= M; ++j) {
                    auto sp = hSegs[j].splitArc(T(0.5));
                    h0[j] = sp.first; h1[j] = sp.second; hm[j] = h0[j].p1();
                }
                for (int j = 0; j < M; ++j) {
                    auto spL = lSegs[j].splitArc(T(0.5));
                    auto spR = rSegs[j].splitArc(T(0.5));
                    l0[j] = spL.first; l1[j] = spL.second; lm[j] = l0[j].p1();
                    r0[j] = spR.first; r1[j] = spR.second; rm[j] = r0[j].p1();
                }

                gsMultiPatch<T> mpB;
                bool okB = true;
                for (int j = 0; j < M && okB; ++j) {
                    std::unique_ptr<gsTensorBSpline<2, T>> testP(
                        makeCoonsFromCCWCycle(hSegs[j], rSegs[j], hSegs[j + 1].reversed(), lSegs[j].reversed(), m_degree));
                    T angs[4], minA = 0, maxA = 180;
                    bool degen = false;
                    evalPatchCornerAnglesDeg(*testP, angs, minA, maxA, degen);

                    gsPoint2D<T> P[4] = {Lpts[j], Rpts[j], Rpts[j + 1], Lpts[j + 1]};
                    int bestObtuse = -1;
                    T worstA = T(140);
                    for (int c = 0; c < 4; ++c) {
                        if (angs[c] > worstA) { worstA = angs[c]; bestObtuse = c; }
                    }

                    if (bestObtuse >= 0 && !degen) {
                        if (bestObtuse == 1 || bestObtuse == 3) {
                            // Diagonal P1 -> P3
                            if (!segStrictlyInsideDense(P[1], P[3])) { okB = false; break; }
                            auto dSeg = makeStraightSeg(P[1], P[3], m_degree);
                            auto dSp  = dSeg.splitArc(T(0.5));
                            gsPoint2D<T> dm = dSp.first.p1();
                            if (!emitTri1to3(mpB, P[0], P[1], P[3],
                                             h0[j], h1[j], hm[j],
                                             dSp.first, dSp.second, dm,
                                             l1[j].reversed(), l0[j].reversed(), lm[j]) ||
                                !emitTri1to3(mpB, P[1], P[2], P[3],
                                             r0[j], r1[j], rm[j],
                                             h1[j + 1].reversed(), h0[j + 1].reversed(), hm[j + 1],
                                             dSp.second.reversed(), dSp.first.reversed(), dm)) {
                                okB = false;
                            }
                        } else {
                            // Diagonal P0 -> P2
                            if (!segStrictlyInsideDense(P[0], P[2])) { okB = false; break; }
                            auto dSeg = makeStraightSeg(P[0], P[2], m_degree);
                            auto dSp  = dSeg.splitArc(T(0.5));
                            gsPoint2D<T> dm = dSp.first.p1();
                            if (!emitTri1to3(mpB, P[0], P[1], P[2],
                                             h0[j], h1[j], hm[j],
                                             r0[j], r1[j], rm[j],
                                             dSp.second.reversed(), dSp.first.reversed(), dm) ||
                                !emitTri1to3(mpB, P[0], P[2], P[3],
                                             dSp.first, dSp.second, dm,
                                             h1[j + 1].reversed(), h0[j + 1].reversed(), hm[j + 1],
                                             l1[j].reversed(), l0[j].reversed(), lm[j])) {
                                okB = false;
                            }
                        }
                    } else {
                        gsPoint2D<T> qCorners[4] = {Lpts[j], Rpts[j], Rpts[j + 1], Lpts[j + 1]};
                        if (!isStrictlyConvexQuad(qCorners)) { okB = false; break; }
                        gsPoint2D<T> O((hm[j].x + rm[j].x + hm[j + 1].x + lm[j].x) * T(0.25),
                                       (hm[j].y + rm[j].y + hm[j + 1].y + lm[j].y) * T(0.25));
                        auto sBot   = makeStraightSeg(O, hm[j], m_degree);
                        auto sRight = makeStraightSeg(O, rm[j], m_degree);
                        auto sTop   = makeStraightSeg(O, hm[j + 1], m_degree);
                        auto sLeft  = makeStraightSeg(O, lm[j], m_degree);
                        mpB.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(h0[j], sBot.reversed(), sLeft, l0[j].reversed(), m_degree)));
                        mpB.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(h1[j], r0[j], sRight.reversed(), sBot, m_degree)));
                        mpB.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(sRight, r1[j], h1[j + 1].reversed(), sTop.reversed(), m_degree)));
                        mpB.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(sLeft.reversed(), sTop, h0[j + 1].reversed(), l1[j].reversed(), m_degree)));
                    }
                }
                if (okB && mpB.nPatches() > 0) {
                    SplittingCandidate candB;
                    if (tryFinalize(mpB, "CurvedChannelSplit", candB))
                        registerIfBetter(candB);
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // 3c. Single-Reflex Dart / Boomerang Decomposition (K == 4, nReflex == 1)
    //     Splits edges incident to opposite corner opp=(r+2)%4 at frac t,
    //     creating Quad(opp, mA, Vr, mB) + 2 Triangles, then 1-step Catmull-Clark -> 10 quads.
    // ------------------------------------------------------------------------
    if (K == 4 && nReflex == 1) {
        int r = -1;
        for (int i = 0; i < 4; ++i) if (isReflex[i]) { r = i; break; }
        if (r >= 0) {
            int opp = (r + 2) % 4;
            int v1  = (opp + 1) % 4;
            int v3  = (r + 1) % 4;
            const CurveSeg<T>& segOA = origSegs[opp];     // opp -> v1
            const CurveSeg<T>& seg1r = origSegs[v1];      // v1  -> Vr
            const CurveSeg<T>& segr3 = origSegs[r];       // Vr  -> v3
            const CurveSeg<T>& seg3O = origSegs[v3];      // v3  -> opp

            std::vector<gsPoint2D<T>> densePoly = sampleCurveLoopPoly(outer, 48);
            const T fracs[4] = {T(0.50), T(0.35), T(0.45), T(0.25)};
            for (T frac : fracs) {
                auto spA = segOA.splitArc(frac);          // opp -> mA -> v1
                auto spB = seg3O.splitArc(T(1) - frac);   // v3  -> mB -> opp
                gsPoint2D<T> mA = spA.first.p1();
                gsPoint2D<T> mB = spB.first.p1();
                gsPoint2D<T> Vr = verts[r];
                gsPoint2D<T> Vopp = verts[opp];
                gsPoint2D<T> V1 = verts[v1];
                gsPoint2D<T> V3 = verts[v3];

                if (!isSegmentInsidePoly(mA, Vr, densePoly) || !isSegmentInsidePoly(mB, Vr, densePoly)) continue;

                auto cA = makeStraightSeg(mA, Vr, m_degree);
                auto cB = makeStraightSeg(mB, Vr, m_degree);
                auto spEA0 = spA.first.splitArc(T(0.5));
                auto spEA1 = spA.second.splitArc(T(0.5));
                auto sp1r  = seg1r.splitArc(T(0.5));
                auto spr3  = segr3.splitArc(T(0.5));
                auto spEB0 = spB.first.splitArc(T(0.5));
                auto spEB1 = spB.second.splitArc(T(0.5));
                auto spCA  = cA.splitArc(T(0.5));
                auto spCB  = cB.splitArc(T(0.5));

                auto m_eA0 = spEA0.first.p1(), m_eA1 = spEA1.first.p1();
                auto m_1r  = sp1r.first.p1(),  m_r3  = spr3.first.p1();
                auto m_eB0 = spEB0.first.p1(), m_eB1 = spEB1.first.p1();
                auto m_cA  = spCA.first.p1(),  m_cB  = spCB.first.p1();

                auto addTri1to3 = [&](gsMultiPatch<T>& mpOut,
                                      const gsPoint2D<T>& A, const gsPoint2D<T>& B, const gsPoint2D<T>& C,
                                      const CurveSeg<T>& eAB0, const CurveSeg<T>& eAB1, const gsPoint2D<T>& mAB,
                                      const CurveSeg<T>& eBC0, const CurveSeg<T>& eBC1, const gsPoint2D<T>& mBC,
                                      const CurveSeg<T>& eCA0, const CurveSeg<T>& eCA1, const gsPoint2D<T>& mCA) -> bool
                {
                    gsPoint2D<T> O;
                    if (!internal_splitter::pickOptimalTri1to3Center(A, B, C, mAB, mBC, mCA, O))
                        return false;
                    auto s0 = makeStraightSeg(O, mAB, m_degree);
                    auto s1 = makeStraightSeg(O, mBC, m_degree);
                    auto s2 = makeStraightSeg(O, mCA, m_degree);
                    mpOut.addPatch(typename gsGeometry<T>::uPtr(makeCoonsFromCCWCycle(eAB0, s0.reversed(), s2, eCA1, m_degree)));
                    mpOut.addPatch(typename gsGeometry<T>::uPtr(makeCoonsFromCCWCycle(eBC0, s1.reversed(), s0, eAB1, m_degree)));
                    mpOut.addPatch(typename gsGeometry<T>::uPtr(makeCoonsFromCCWCycle(eCA0, s2.reversed(), s1, eBC1, m_degree)));
                    return true;
                };

                // First try 4-triangle split (diagonal Vopp -> Vr) into 12 quads
                if (isSegmentInsidePoly(Vopp, Vr, densePoly)) {
                    auto cDiag = makeStraightSeg(Vopp, Vr, m_degree);
                    auto spDiag = cDiag.splitArc(T(0.5));
                    auto m_diag = spDiag.first.p1();
                    gsMultiPatch<T> mp12;
                    bool ok4 =
                        addTri1to3(mp12, Vopp, mA, Vr,
                                   spEA0.first, spEA0.second, m_eA0,
                                   spCA.first, spCA.second, m_cA,
                                   spDiag.second.reversed(), spDiag.first.reversed(), m_diag) &&
                        addTri1to3(mp12, Vopp, Vr, mB,
                                   spDiag.first, spDiag.second, m_diag,
                                   spCB.second.reversed(), spCB.first.reversed(), m_cB,
                                   spEB1.first, spEB1.second, m_eB1) &&
                        addTri1to3(mp12, mA, V1, Vr,
                                   spEA1.first, spEA1.second, m_eA1,
                                   sp1r.first, sp1r.second, m_1r,
                                   spCA.second.reversed(), spCA.first.reversed(), m_cA) &&
                        addTri1to3(mp12, Vr, V3, mB,
                                   spr3.first, spr3.second, m_r3,
                                   spEB0.first, spEB0.second, m_eB0,
                                   spCB.first, spCB.second, m_cB);
                    if (ok4) {
                        SplittingCandidate cand12;
                        if (tryFinalize(mp12, "DartSplit12", cand12))
                            registerIfBetter(cand12);
                    }
                }

                gsPoint2D<T> qCorners[4] = {Vopp, mA, Vr, mB};
                if (!isStrictlyConvexQuad(qCorners)) continue;

                gsMultiPatch<T> mpD;
                gsPoint2D<T> Oq((m_eA0.x + m_cA.x + m_cB.x + m_eB1.x) * T(0.25),
                                (m_eA0.y + m_cA.y + m_cB.y + m_eB1.y) * T(0.25));
                auto qS0 = makeStraightSeg(Oq, m_eA0, m_degree);
                auto qS1 = makeStraightSeg(Oq, m_cA, m_degree);
                auto qS2 = makeStraightSeg(Oq, m_cB, m_degree);
                auto qS3 = makeStraightSeg(Oq, m_eB1, m_degree);
                mpD.addPatch(typename gsGeometry<T>::uPtr(
                    makeCoonsFromCCWCycle(spEA0.first, qS0.reversed(), qS3, spEB1.second, m_degree)));
                mpD.addPatch(typename gsGeometry<T>::uPtr(
                    makeCoonsFromCCWCycle(spEA0.second, spCA.first, qS1.reversed(), qS0, m_degree)));
                mpD.addPatch(typename gsGeometry<T>::uPtr(
                    makeCoonsFromCCWCycle(qS1, spCA.second, spCB.second.reversed(), qS2.reversed(), m_degree)));
                mpD.addPatch(typename gsGeometry<T>::uPtr(
                    makeCoonsFromCCWCycle(qS3.reversed(), qS2, spCB.first.reversed(), spEB1.first, m_degree)));

                bool okTriA = addTri1to3(mpD, mA, V1, Vr,
                                         spEA1.first, spEA1.second, m_eA1,
                                         sp1r.first, sp1r.second, m_1r,
                                         spCA.second.reversed(), spCA.first.reversed(), m_cA);
                bool okTriB = addTri1to3(mpD, Vr, V3, mB,
                                         spr3.first, spr3.second, m_r3,
                                         spEB0.first, spEB0.second, m_eB0,
                                         spCB.first, spCB.second, m_cB);
                if (okTriA && okTriB) {
                    SplittingCandidate candD;
                    if (tryFinalize(mpD, "DartSplit10", candD))
                        registerIfBetter(candD);
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // 4. L-Shape Single-Reflex Cut (3 patches, generalized to any reflex index)
    // ------------------------------------------------------------------------
    if (K == 6 && nReflex == 1) {
        int r = -1;
        for (int i = 0; i < K; ++i) if (isReflex[i]) { r = i; break; }
        if (r >= 0) {
            int eA = (r + 2) % 6;
            int eB = (r + 3) % 6;
            auto spA = origSegs[eA].splitArc(T(0.5));
            auto spB = origSegs[eB].splitArc(T(0.5));
            gsPoint2D<T> Vr = verts[r];
            auto cutA = makeStraightSeg(spA.first.p1(), Vr, m_degree);
            auto cutB = makeStraightSeg(spB.first.p1(), Vr, m_degree);

            gsMultiPatch<T> mp;
            // Corner block: (V_{eB+0.5}, V_{r+4}, V_r, V_{eA+0.5}) -> wait trace edges cleanly:
            // spB.first ends at mB; spB.second starts at mB and ends at V_{eB+1}=V_{r+4}
            mp.addPatch(typename gsGeometry<T>::uPtr(
                makeCoonsFromCCWCycle(spB.second, origSegs[(r + 4) % 6], origSegs[(r + 5) % 6], cutB.reversed(), m_degree)));
            // Second arm block: (mA, cutA, cutB_rev, spB.first) -> wait mB -> mA:
            mp.addPatch(typename gsGeometry<T>::uPtr(
                makeCoonsFromCCWCycle(spB.first, cutB, cutA.reversed(), spA.second, m_degree)));
            // Wait check cycle order: spA.second (mA->V_{eA+1}=mB? No, eB=eA+1! So spA.second ends at V_{eB}=start of spB.first!):
            // Corner at mB: spB.first (V_{eB} -> mB), cutB (mB -> Vr), cutA.reversed() (Vr -> mA), spA.second (mA -> V_{eB})! That IS CCW!
            // Third block: (V_r, origSegs[r], origSegs[(r+1)%6], spA.first, cutA):
            mp.addPatch(typename gsGeometry<T>::uPtr(
                makeCoonsFromCCWCycle(origSegs[r], origSegs[(r + 1) % 6], spA.first, cutA, m_degree)));

            SplittingCandidate cand;
            if (tryFinalize(mp, "ReflexCut3Patch", cand)) {
                registerIfBetter(cand);
            }
        }
    }

    // ------------------------------------------------------------------------
    // 5a. Alternating Star Kites (K even >= 6, K/2 patches, spokes to reflex vertices)
    // ------------------------------------------------------------------------
    if (K >= 6 && (K % 2 == 0) && nReflex == K / 2 && pointInPolyStrict(centroid, outerPoly, T(1e-5))) {
        int startIdx = isReflex[0] ? 0 : 1;
        bool altOk = true;
        for (int i = 0; i < K; ++i) {
            bool expectRef = ((i % 2) == startIdx);
            if (isReflex[i] != expectRef) { altOk = false; break; }
        }
        if (altOk) {
            std::vector<CurveSeg<T>> spokes(K / 2);
            for (int j = 0; j < K / 2; ++j) {
                int vIdx = (startIdx + 2 * j) % K;
                spokes[j] = makeStraightSeg(centroid, verts[vIdx], m_degree);
            }
            gsMultiPatch<T> mp;
            for (int j = 0; j < K / 2; ++j) {
                int jn = (j + 1) % (K / 2);
                int e0 = (startIdx + 2 * j) % K;
                int e1 = (e0 + 1) % K;
                mp.addPatch(typename gsGeometry<T>::uPtr(
                    makeCoonsFromCCWCycle(spokes[j], origSegs[e0], origSegs[e1], spokes[jn].reversed(), m_degree)));
            }
            SplittingCandidate cand;
            if (tryFinalize(mp, "AlternatingStarKites", cand)) {
                registerIfBetter(cand);
            }
        }
    }

    // ------------------------------------------------------------------------
    // 5b. Centroid-to-Midpoint Star Fan (K patches, for 0-reflex star domains)
    // ------------------------------------------------------------------------
    if (K >= 3 && nReflex == 0 && pointInPolyStrict(centroid, outerPoly, T(1e-5))) {
        std::vector<CurveSeg<T>> h0(K), h1(K), spokes(K);
        for (int i = 0; i < K; ++i) {
            auto sp = origSegs[i].splitArc(T(0.5));
            h0[i] = sp.first;
            h1[i] = sp.second;
            spokes[i] = makeStraightSeg(centroid, h0[i].p1(), m_degree);
        }
        gsMultiPatch<T> mp;
        for (int i = 0; i < K; ++i) {
            int iprev = (i + K - 1) % K;
            mp.addPatch(typename gsGeometry<T>::uPtr(
                makeCoonsFromCCWCycle(spokes[iprev], h1[iprev], h0[i], spokes[i].reversed(), m_degree)));
        }
        SplittingCandidate cand;
        if (tryFinalize(mp, "CentroidStarFan", cand)) {
            registerIfBetter(cand);
        }
    }

    // ------------------------------------------------------------------------
    // 5c. Generalized Reflex-Sector Star Kite Decomposition
    //     Connects an interior center C to all reflex vertices; sectors of
    //     length s=1,2 become single kite quads, and longer sectors subdivide
    //     via interior spokes to boundary edge midpoints (e.g. 7-star -> 4 quads).
    // ------------------------------------------------------------------------
    if (nReflex >= 2) {
        std::vector<int> rIdx;
        for (int i = 0; i < K; ++i) {
            if (isReflex[i]) rIdx.push_back(i);
        }
        gsPoint2D<T> rAvg(0, 0);
        for (int ri : rIdx) {
            rAvg.x += verts[ri].x;
            rAvg.y += verts[ri].y;
        }
        rAvg.x /= static_cast<T>(rIdx.size());
        rAvg.y /= static_cast<T>(rIdx.size());

        std::vector<gsPoint2D<T>> starCenters = {rAvg, centroid};
        for (const auto& ctr : starCenters) {
            if (!pointInPolyStrict(ctr, outerPoly, T(1e-5))) continue;

            gsMultiPatch<T> mp;
            bool okStar = true;
            std::vector<CurveSeg<T>> rSpokes(rIdx.size());
            for (size_t a = 0; a < rIdx.size(); ++a) {
                if (!isSegmentInsidePoly(ctr, verts[rIdx[a]], outerPoly)) {
                    okStar = false;
                    break;
                }
                rSpokes[a] = makeStraightSeg(ctr, verts[rIdx[a]], m_degree);
            }
            if (!okStar) continue;

            for (size_t a = 0; a < rIdx.size() && okStar; ++a) {
                size_t b = (a + 1) % rIdx.size();
                int rA = rIdx[a];
                int rB = rIdx[b];
                int span = (rB - rA + K) % K;
                if (span == 0) span = K;

                if (span == 1) {
                    auto sp = origSegs[rA].splitArc(T(0.5));
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(rSpokes[a], sp.first, sp.second, rSpokes[b].reversed(), m_degree)));
                } else if (span == 2) {
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(rSpokes[a], origSegs[rA], origSegs[(rA + 1) % K], rSpokes[b].reversed(), m_degree)));
                } else {
                    // Walk sector in 2-edge steps; if 3 edges remain at end, split middle edge.
                    int pos = 0;
                    CurveSeg<T> curSpoke = rSpokes[a];
                    while (span - pos > 3) {
                        int e0 = (rA + pos) % K;
                        int e1 = (rA + pos + 1) % K;
                        int vNext = (rA + pos + 2) % K;
                        if (!isSegmentInsidePoly(ctr, verts[vNext], outerPoly)) {
                            okStar = false;
                            break;
                        }
                        CurveSeg<T> nextSpoke = makeStraightSeg(ctr, verts[vNext], m_degree);
                        mp.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(curSpoke, origSegs[e0], origSegs[e1], nextSpoke.reversed(), m_degree)));
                        curSpoke = nextSpoke;
                        pos += 2;
                    }
                    if (!okStar) break;
                    int rem = span - pos;
                    if (rem == 2) {
                        int e0 = (rA + pos) % K;
                        int e1 = (rA + pos + 1) % K;
                        mp.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(curSpoke, origSegs[e0], origSegs[e1], rSpokes[b].reversed(), m_degree)));
                    } else if (rem == 3) {
                        int e0 = (rA + pos) % K;
                        int e1 = (rA + pos + 1) % K;
                        int e2 = (rA + pos + 2) % K;
                        auto spMid = origSegs[e1].splitArc(T(0.5));
                        gsPoint2D<T> mPt = spMid.first.p1();
                        if (!isSegmentInsidePoly(ctr, mPt, outerPoly)) {
                            okStar = false;
                            break;
                        }
                        CurveSeg<T> mSpoke = makeStraightSeg(ctr, mPt, m_degree);
                        mp.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(curSpoke, origSegs[e0], spMid.first, mSpoke.reversed(), m_degree)));
                        mp.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(mSpoke, spMid.second, origSegs[e2], rSpokes[b].reversed(), m_degree)));
                    } else {
                        okStar = false;
                    }
                }
            }
            if (!okStar) continue;

            SplittingCandidate cand;
            if (tryFinalize(mp, "ReflexStarKites", cand)) {
                registerIfBetter(cand);
            }
        }
    }

    // ------------------------------------------------------------------------
    // 6. Comb / Fingered-Channel Spine Decomposition
    //    Detects T-tooth comb domains (K = 4*T, T >= 2) and tries both:
    //    (a) 3T - 3 conforming patches (diagonal end teeth -> 9 patches for T=4)
    //    (b) 3T - 1 conforming patches (orthogonal grid -> 11 patches for T=4)
    // ------------------------------------------------------------------------
    if (K >= 8 && (K % 4 == 0) && nReflex == 2 * (K / 4 - 1)) {
        const int Tcnt = K / 4;
        for (int kBot = 0; kBot < K; ++kBot) {
            auto idxOf = [&](int off) -> int { return (kBot + off) % K; };
            bool patOk = !isReflex[idxOf(0)] && !isReflex[idxOf(1)] &&
                         !isReflex[idxOf(2)] && !isReflex[idxOf(3)];
            for (int m = 0; m < Tcnt - 1 && patOk; ++m) {
                int baseOff = 4 + 4 * m;
                if (!isReflex[idxOf(baseOff)] || !isReflex[idxOf(baseOff + 1)] ||
                    isReflex[idxOf(baseOff + 2)] || isReflex[idxOf(baseOff + 3)]) {
                    patOk = false;
                }
            }
            if (!patOk) continue;

            // Collect valley floor points ordered right-to-left (R[t], L[t] for t = 0..Tcnt-2)
            // and split parameters along bottom curve eBot = origSegs[kBot] (ordered ascending left-to-right).
            const CurveSeg<T>& eBot = origSegs[idxOf(0)];
            const CurveSeg<T>& eR   = origSegs[idxOf(1)];
            const CurveSeg<T>& eL   = origSegs[idxOf(K - 1)];

            std::vector<gsPoint2D<T>> rPts(Tcnt - 1), lPts(Tcnt - 1);
            std::vector<T> rParams(Tcnt - 1), lParams(Tcnt - 1);
            for (int t = 0; t < Tcnt - 1; ++t) {
                rPts[t] = verts[idxOf(4 + 4 * t)];
                lPts[t] = verts[idxOf(5 + 4 * t)];
                rParams[t] = eBot.closestParam(rPts[t]);
                lParams[t] = eBot.closestParam(lPts[t]);
            }

            // Build ordered valley vertices left-to-right: L_{T-2}, R_{T-2}, ..., L_0, R_0
            std::vector<gsPoint2D<T>> topNodes;
            std::vector<T> botSplitU;
            for (int t = Tcnt - 2; t >= 0; --t) {
                topNodes.push_back(lPts[t]);
                botSplitU.push_back(lParams[t]);
                topNodes.push_back(rPts[t]);
                botSplitU.push_back(rParams[t]);
            }

            bool monoU = !botSplitU.empty() && botSplitU.front() > T(0.02) && botSplitU.back() < T(0.98);
            for (size_t i = 1; i < botSplitU.size() && monoU; ++i) {
                if (botSplitU[i] <= botSplitU[i - 1] + T(0.02)) monoU = false;
            }
            if (!monoU) continue;

            auto splitMulti = [&](const CurveSeg<T>& crv, const std::vector<T>& us) -> std::vector<CurveSeg<T>> {
                std::vector<CurveSeg<T>> segs;
                CurveSeg<T> rem = crv;
                T prevU = T(0);
                for (T u : us) {
                    T localU = (u - prevU) / std::max(T(1e-9), T(1) - prevU);
                    auto sp = rem.splitAtParam(localU);
                    segs.push_back(sp.first);
                    rem = sp.second;
                    prevU = u;
                }
                segs.push_back(rem);
                return segs;
            };

            // (a) Diagonal-end comb decomposition: 3*Tcnt - 3 patches (no side splits)
            {
                std::vector<T> innerU;
                for (size_t i = 1; i + 1 < botSplitU.size(); ++i)
                    innerU.push_back(botSplitU[i]);
                auto botSegs9 = splitMulti(eBot, innerU); // size = 2*Tcnt - 3

                bool diagOk = true;
                gsPoint2D<T> vBotL = verts[idxOf(0)];
                gsPoint2D<T> vBotR = verts[idxOf(1)];
                if (!isSegmentInsidePoly(vBotL, topNodes.front(), outerPoly) ||
                    !isSegmentInsidePoly(topNodes.back(), vBotR, outerPoly)) {
                    diagOk = false;
                }
                for (size_t i = 1; i + 1 < topNodes.size() && diagOk; ++i) {
                    if (!isSegmentInsidePoly(botSegs9[i - 1].p1(), topNodes[i], outerPoly))
                        diagOk = false;
                }

                if (diagOk) {
                    gsMultiPatch<T> mp;
                    CurveSeg<T> diagL = makeStraightSeg(vBotL, topNodes.front(), m_degree);
                    CurveSeg<T> diagR = makeStraightSeg(topNodes.back(), vBotR, m_degree);

                    // Leftmost tooth (t = Tcnt - 1) and rightmost tooth (t = 0)
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(diagL, origSegs[idxOf(K - 3)], origSegs[idxOf(K - 2)], eL, m_degree)));
                    mp.addPatch(typename gsGeometry<T>::uPtr(
                        makeCoonsFromCCWCycle(diagR, eR, origSegs[idxOf(2)], origSegs[idxOf(3)], m_degree)));

                    // Tooth bases left-to-right between topNodes[2*j-1] (= R_{...}) and topNodes[2*j] (= L_{...})
                    int nMidTop = static_cast<int>(topNodes.size()) - 1; // 2*Tcnt - 3
                    std::vector<CurveSeg<T>> spineTop(nMidTop);
                    for (int m = 0; m < nMidTop; ++m) {
                        if (m % 2 == 0) {
                            // Valley floor right-to-left index: gapIdx = (Tcnt - 2) - m/2
                            int gapIdx = (Tcnt - 2) - m / 2;
                            spineTop[m] = origSegs[idxOf(4 + 4 * gapIdx)].reversed();
                        } else {
                            // Middle tooth base across inner tooth t = (Tcnt - 1) - (m + 1)/2
                            int toothIdx = (Tcnt - 1) - (m + 1) / 2;
                            spineTop[m] = makeStraightSeg(topNodes[m], topNodes[m + 1], m_degree);
                            int eDropR = idxOf(3 + 4 * toothIdx);
                            int eTop   = idxOf(2 + 4 * toothIdx);
                            int eRiseL = idxOf(5 + 4 * (toothIdx - 1));
                            mp.addPatch(typename gsGeometry<T>::uPtr(
                                makeCoonsFromCCWCycle(spineTop[m], origSegs[eRiseL], origSegs[eTop], origSegs[eDropR], m_degree)));
                        }
                    }

                    // Spine quads left-to-right (m = 0 .. nMidTop - 1)
                    std::vector<CurveSeg<T>> pillars(nMidTop + 1);
                    pillars[0] = diagL.reversed();
                    for (int m = 1; m < nMidTop; ++m)
                        pillars[m] = makeStraightSeg(botSegs9[m - 1].p1(), topNodes[m], m_degree);
                    pillars[nMidTop] = diagR;

                    for (int m = 0; m < nMidTop; ++m) {
                        mp.addPatch(typename gsGeometry<T>::uPtr(
                            makeCoonsFromCCWCycle(botSegs9[m], pillars[m + 1], spineTop[m].reversed(), pillars[m].reversed(), m_degree)));
                    }

                    SplittingCandidate cand;
                    if (tryFinalize(mp, "CombDiagonal", cand)) {
                        registerIfBetter(cand);
                    }
                }
            }

            // (b) Orthogonal-spine comb decomposition: 3*Tcnt - 1 patches
            {
                T uL = eL.closestParam(topNodes.front());
                T uR = eR.closestParam(topNodes.back());
                if (uL > T(0.05) && uL < T(0.95) && uR > T(0.05) && uR < T(0.95)) {
                    auto spL = eL.splitAtParam(uL); // spL.first: v(K-1)->midL, spL.second: midL->v(0)
                    auto spR = eR.splitAtParam(uR); // spR.first: v(1)->midR, spR.second: midR->v(2)
                    auto botSegs11 = splitMulti(eBot, botSplitU); // size = 2*Tcnt - 1

                    gsPoint2D<T> midL = spL.first.p1();
                    gsPoint2D<T> midR = spR.first.p1();

                    std::vector<gsPoint2D<T>> allTopNodes;
                    allTopNodes.push_back(midL);
                    allTopNodes.insert(allTopNodes.end(), topNodes.begin(), topNodes.end());
                    allTopNodes.push_back(midR);

                    int nCols = 2 * Tcnt - 1;
                    bool gridOk = isSegmentInsidePoly(midL, topNodes.front(), outerPoly) &&
                                  isSegmentInsidePoly(topNodes.back(), midR, outerPoly);
                    for (int m = 1; m < nCols && gridOk; ++m) {
                        if (!isSegmentInsidePoly(botSegs11[m - 1].p1(), allTopNodes[m], outerPoly))
                            gridOk = false;
                    }

                    if (gridOk) {
                        gsMultiPatch<T> mp;
                        std::vector<CurveSeg<T>> spineTop(nCols);
                        for (int m = 0; m < nCols; ++m) {
                            if (m % 2 == 1) {
                                int gapIdx = (Tcnt - 2) - (m - 1) / 2;
                                spineTop[m] = origSegs[idxOf(4 + 4 * gapIdx)].reversed();
                            } else {
                                spineTop[m] = makeStraightSeg(allTopNodes[m], allTopNodes[m + 1], m_degree);
                                int toothIdx = (Tcnt - 1) - m / 2;
                                if (toothIdx == Tcnt - 1) {
                                    mp.addPatch(typename gsGeometry<T>::uPtr(
                                        makeCoonsFromCCWCycle(spineTop[m], origSegs[idxOf(K - 3)], origSegs[idxOf(K - 2)], spL.first, m_degree)));
                                } else if (toothIdx == 0) {
                                    mp.addPatch(typename gsGeometry<T>::uPtr(
                                        makeCoonsFromCCWCycle(spineTop[m], spR.second, origSegs[idxOf(2)], origSegs[idxOf(3)], m_degree)));
                                } else {
                                    int eDropR = idxOf(3 + 4 * toothIdx);
                                    int eTop   = idxOf(2 + 4 * toothIdx);
                                    int eRiseL = idxOf(5 + 4 * (toothIdx - 1));
                                    mp.addPatch(typename gsGeometry<T>::uPtr(
                                        makeCoonsFromCCWCycle(spineTop[m], origSegs[eRiseL], origSegs[eTop], origSegs[eDropR], m_degree)));
                                }
                            }
                        }

                        std::vector<CurveSeg<T>> pillars(nCols + 1);
                        pillars[0] = spL.second.reversed();
                        for (int m = 1; m < nCols; ++m)
                            pillars[m] = makeStraightSeg(botSegs11[m - 1].p1(), allTopNodes[m], m_degree);
                        pillars[nCols] = spR.first;

                        for (int m = 0; m < nCols; ++m) {
                            mp.addPatch(typename gsGeometry<T>::uPtr(
                                makeCoonsFromCCWCycle(botSegs11[m], pillars[m + 1], spineTop[m].reversed(), pillars[m].reversed(), m_degree)));
                        }

                        SplittingCandidate cand;
                        if (tryFinalize(mp, "CombOrthogonal", cand)) {
                            registerIfBetter(cand);
                        }
                    }
                }
            }
            break;
        }
    }

    if (!bestCand.isValid || nSharp <= 2 || bestCand.numPatches > 10) {
        const T domMinAng = getDomainMinCornerAngleDeg();
        const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
        const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
        if (!bestCand.isValid || nSharp <= 2) {
            gsMultiPatch<T> offsetMp;
            if (internal_splitter::buildSmoothOffsetOGrid(m_domain, m_degree, offsetMp, minAngTol, std::max(maxAngTol, T(164.9)))) {
                SplittingCandidate candO;
                if (tryFinalize(offsetMp, "SmoothOffsetOGrid", candO))
                    registerIfBetter(candO);
            }
        }
        if (!bestCand.isValid || bestCand.numPatches > 10) {
            gsMultiPatch<T> recMp;
            std::string recLabel;
            if (internal_splitter::computeRecursiveCellSplitting(
                    m_domain, m_degree, m_weightPatches, m_weightDistortion,
                    minAngTol, std::max(maxAngTol, T(164.9)), recMp, recLabel)) {
                SplittingCandidate candR;
                if (tryFinalize(recMp, recLabel, candR))
                    registerIfBetter(candR);
            }
        }
    }

    return bestCand;
}

// ============================================================================
// Approach 2: Medial Axis Transform (MAT) Skeleton Decomposition
// ============================================================================

template <class T>
typename gsPatchSplitter<T>::SplittingCandidate
gsPatchSplitter<T>::computeMedialAxisSplitting()
{
    using namespace internal_splitter;
    SplittingCandidate bestCand;
    bestCand.methodUsed = "MedialAxisTransform";
    bestCand.isValid = false;

    if (m_domain.numLoops() == 0) return bestCand;

    const T domMinAng = getDomainMinCornerAngleDeg();
    const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
    const T minHoleAngTol = (m_domain.numHoles() > 0)
                          ? std::min(minAngTol, std::max(T(4.0), minAngTol - T(4.0)))
                          : std::min(minAngTol, std::max(T(4.0), minAngTol - T(3.5)));
    const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
    const T effMaxAng = std::max(maxAngTol, T(164.9));
    const int maxPatchesCap = std::max(1, static_cast<int>(m_options.getInt("MaxPatches")));

    struct MATConfig { T hFrac; T pruneDeg; T juncMerge; };
    const MATConfig configs[6] = {
        {T(1.0) / T(14.0), T(54.0), T(0.68)},
        {T(1.0) / T(20.0), T(48.0), T(0.55)},
        {T(1.0) / T(12.0), T(58.0), T(0.75)},
        {T(1.0) / T(16.0), T(50.0), T(0.60)},
        {T(1.0) / T(22.0), T(45.0), T(0.45)},
        {T(1.0) / T(28.0), T(38.0), T(0.40)}
    };

    for (int ci = 0; ci < 6; ++ci) {
        gsMultiPatch<T> matMp;
        if (!gsPatchSplitterMAT<T>::buildMATMultiPatch(
                m_domain, m_degree, matMp, configs[ci].hFrac, configs[ci].pruneDeg, configs[ci].juncMerge))
            continue;
        if (matMp.nPatches() == 0) continue;

        gsASG1LocalFitter<T>::unifyPatchOrientations(matMp);
        matMp.computeTopology(T(1e-4), false, false);

        int curNeg = repairMultiPatchMicroFolds(matMp, false);

        // 1. Untangle interior CPs and curve shared MAT interfaces + slide boundary footpoints first
        //    (monotonic dense-injectivity rollback guards so coarse 17x17 grids never fold a valid multi-span patch!)
        {
            gsMultiPatch<T> preWin(matMp);
            int negBefore = curNeg;
            optimizeWinslowBarrier(matMp);
            int negAfter = repairMultiPatchMicroFolds(matMp, false);
            if (negAfter > negBefore) {
                matMp = give(preWin);
            } else {
                curNeg = negAfter;
            }
        }
        if (matMp.nPatches() >= 2) {
            gsMultiPatch<T> preCpl(matMp);
            int negBefore = curNeg;
            optimizeCoupledInterfacesAndInteriors(matMp, T(1e-7), 24, true);
            int negAfter = repairMultiPatchMicroFolds(matMp, false);
            if (negAfter > negBefore) {
                matMp = give(preCpl);
            } else {
                curNeg = negAfter;
            }
        }

        // 2. Collapse redundant 2-wide medial centerlines & short slivers (aspect-ratio guarded, up to 2 passes)
        for (int rPass = 0; rPass < 2 && matMp.nPatches() > 2; ++rPass) {
            int negBefore = curNeg;
            gsMultiPatch<T> redMp(matMp);
            if (reducePolychordStrips(redMp) && redMp.nPatches() > 0 && redMp.nPatches() < matMp.nPatches()) {
                redMp.computeTopology(T(1e-4), false, false);
                int negRed = repairMultiPatchMicroFolds(redMp, false);
                {
                    gsMultiPatch<T> preRedOpt(redMp);
                    optimizeWinslowBarrier(redMp);
                    if (redMp.nPatches() >= 2)
                        optimizeCoupledInterfacesAndInteriors(redMp, T(1e-7), 18, true);
                    int negAfterOpt = repairMultiPatchMicroFolds(redMp, false);
                    if (negAfterOpt > negRed)
                        redMp = give(preRedOpt);
                    else
                        negRed = negAfterOpt;
                }
                if (negRed <= negBefore) {
                    matMp = give(redMp);
                    curNeg = negRed;
                } else {
                    break;
                }
            } else {
                break;
            }
        }

        // 3. Final dense certification
        gsASG1LocalFitter<T>::unifyPatchOrientations(matMp);
        matMp.computeTopology(T(1e-4), false, false);
        repairMultiPatchMicroFolds(matMp, false);
        if (static_cast<int>(matMp.nPatches()) > maxPatchesCap)
            continue;

        std::string vErr;
        if (validateMultiPatch(m_domain, matMp, T(1e-4), &vErr, minHoleAngTol, effMaxAng)) {
            bool denseOk = true;
            for (size_t p = 0; p < matMp.nPatches(); ++p) {
                if (evalPatchMinDetDense(matMp.patch(p), 49) <= T(1e-8)) {
                    denseOk = false;
                    break;
                }
            }
            if (!denseOk) continue;

            SplittingCandidate cand;
            cand.numPatches = static_cast<int>(matMp.nPatches());
            cand.distortionEnergy = evaluateDistortionEnergy(matMp, &cand.minJacobianDet,
                                                             &cand.minCornerAngleDeg, &cand.maxCornerAngleDeg);
            cand.isValid = (cand.minJacobianDet > T(1e-8) && cand.maxCornerAngleDeg <= effMaxAng &&
                            cand.numPatches <= maxPatchesCap);
            if (cand.isValid) {
                cand.multiPatch = give(matMp);
                cand.methodUsed = "MedialAxisTransform";
                if (!bestCand.isValid ||
                    (m_weightPatches * cand.numPatches + m_weightDistortion * cand.distortionEnergy <
                     m_weightPatches * bestCand.numPatches + m_weightDistortion * bestCand.distortionEnergy)) {
                    bestCand = give(cand);
                }
                if (bestCand.isValid && bestCand.numPatches <= std::max(12, 6 * m_domain.numHoles() + 4))
                    break;
            }
        }
    }
    return bestCand;
}

// ============================================================================
// Approach 4: Field-Guided Medial Macro-Pairing ("Merged" 5-Module Algorithm)
// ============================================================================

template <class T>
typename gsPatchSplitter<T>::SplittingCandidate
gsPatchSplitter<T>::computeFieldGuidedMedialSplitting()
{
    using namespace internal_splitter;
    SplittingCandidate bestCand;
    T bestAreaRat = std::numeric_limits<T>::max();
    T bestMaxER = std::numeric_limits<T>::max();
    T bestMaxJrat = std::numeric_limits<T>::max();
    int bestORings = 1000000;
    auto approxQuadAreaMP = [](const gsGeometry<T>& p) -> T {
        gsMatrix<T> uv(2, 4), val;
        uv << T(0), T(1), T(1), T(0),
              T(0), T(0), T(1), T(1);
        p.eval_into(uv, val);
        T a2 = T(0);
        for (int i = 0; i < 4; ++i) {
            int j = (i + 1) % 4;
            a2 += val(0, i) * val(1, j) - val(0, j) * val(1, i);
        }
        return T(0.5) * std::abs(a2);
    };
    auto computeAreaRatioAndORings = [&](const gsMultiPatch<T>& m, T& outARat, int& outORings) {
        const size_t nP = m.nPatches();
        T mnA = std::numeric_limits<T>::max(), mxA = T(0);
        for (size_t p = 0; p < nP; ++p) {
            T a = approxQuadAreaMP(m.patch(p));
            if (a > T(1e-12)) { mnA = std::min(mnA, a); mxA = std::max(mxA, a); }
        }
        outARat = (mxA > T(0) && mnA < std::numeric_limits<T>::max() / T(2)) ? (mxA / mnA) : T(1e6);
        outORings = 0;
        if (nP < 5) return;
        auto boxToCcw = [](int bIdx) -> int {
            if (bIdx == 3) return 0;
            if (bIdx == 2) return 1;
            if (bIdx == 4) return 2;
            return 3;
        };
        std::vector<std::array<std::pair<int, int>, 4>> adj(nP);
        for (size_t p = 0; p < nP; ++p)
            for (int k = 0; k < 4; ++k) adj[p][k] = {-1, -1};
        for (auto it = m.iBegin(); it != m.iEnd(); ++it) {
            int p1 = static_cast<int>(it->first().patch), s1 = boxToCcw(it->first().side().m_index);
            int p2 = static_cast<int>(it->second().patch), s2 = boxToCcw(it->second().side().m_index);
            if (p1 >= 0 && p1 < static_cast<int>(nP) && p2 >= 0 && p2 < static_cast<int>(nP)) {
                adj[p1][s1] = {p2, s2};
                adj[p2][s2] = {p1, s1};
            }
        }
        for (int p0 = 0; p0 < static_cast<int>(nP); ++p0) {
            bool allInt = true;
            std::array<int, 4> r, sIn;
            for (int k = 0; k < 4; ++k) {
                if (adj[p0][k].first < 0) { allInt = false; break; }
                r[k] = adj[p0][k].first; sIn[k] = adj[p0][k].second;
            }
            if (!allInt) continue;
            std::set<int> rSet(r.begin(), r.end());
            if (rSet.size() != 4 || rSet.count(p0)) continue;
            int spokes = 0;
            for (int k = 0; k < 4; ++k) {
                int rk = r[k], rn = r[(k + 1) % 4];
                if (adj[rk][(sIn[k] + 1) % 4].first == rn || adj[rk][(sIn[k] + 3) % 4].first == rn)
                    ++spokes;
            }
            if (spokes == 4) ++outORings;
        }
    };
    auto computeMaxJrat = [&](const gsMultiPatch<T>& m) -> T {
        T maxJR = T(1);
        for (size_t p = 0; p < m.nPatches(); ++p) {
            T md = 0, mxd = 0, ma = 0, en = 0;
            evalPatchJacobianAndWinslow(m.patch(p), 15, md, mxd, ma, en);
            if (md > T(1e-12) && mxd > md) maxJR = std::max(maxJR, mxd / md);
            else if (mxd < -T(1e-12) && md < mxd) maxJR = std::max(maxJR, (-md) / (-mxd));
        }
        return maxJR;
    };
    auto candScore = [&](const SplittingCandidate& c, T aRat, int nO, T maxER, T maxJrat) -> T {
        T s = m_weightPatches * c.numPatches + m_weightDistortion * c.distortionEnergy;
        s += T(1.5) * static_cast<T>(nO);
        s += T(2.0) * std::log(std::max(T(1), aRat / T(15)));
        if (maxER > T(12))   s += T(2.5) * std::log(maxER / T(12));
        if (maxJrat > T(60)) s += T(2.0) * std::log(maxJrat / T(60));
        if (c.maxCornerAngleDeg > T(148)) s += T(0.30) * (c.maxCornerAngleDeg - T(148));
        if (c.minCornerAngleDeg < T(18))  s += T(0.40) * (T(18) - c.minCornerAngleDeg);
        if (c.minJacobianDet < T(1e-5)) s += T(10.0);
        if (aRat > T(500))  s += T(10.0);
        if (aRat > T(2000)) s += T(10.0);
        return s;
    };
    bestCand.methodUsed = "FieldGuidedMedialPairing";
    bestCand.isValid = false;

    if (m_domain.numLoops() == 0) return bestCand;

    const T domMinAng = getDomainMinCornerAngleDeg();
    const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
    const T effMinAng = (m_domain.numHoles() > 0)
                      ? std::min(minAngTol, std::max(T(4.0), minAngTol - T(4.0)))
                      : std::min(minAngTol, std::max(T(4.0), minAngTol - T(3.5)));
    const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
    const T effMaxAng = std::max(maxAngTol, T(164.9));
    const int maxPatchesCap = std::max(1, static_cast<int>(m_options.getInt("MaxPatches")));
    const T smoothJointTol = static_cast<T>(m_options.getReal("SmoothJointTolDeg"));

    auto repairMicroFolds = [&](gsMultiPatch<T>& mpFix) -> int {
        return repairMultiPatchMicroFolds(mpFix, true);
    };
    auto checkConforming = [](gsMultiPatch<T>& m, size_t maxAllowedBnd = std::numeric_limits<size_t>::max()) -> bool {
        m.computeTopology(T(1e-4), false, false);
        if (2 * m.nInterfaces() + m.nBoundary() != 4 * m.nPatches()) return false;
        if (m.nBoundary() > maxAllowedBnd) return false;
        return true;
    };

    struct MergedCfg { T hFrac; T thetaPrune; T jMerge; T alphaMAT; };
    const MergedCfg configs[4] = {
        {T(1.0) / T(24.0), T(45.0), T(0.32), T(2.0)},
        {T(1.0) / T(30.0), T(38.0), T(0.28), T(1.2)},
        {T(1.0) / T(18.0), T(52.0), T(0.45), T(2.8)},
        {T(1.0) / T(36.0), T(34.0), T(0.55), T(1.5)}
    };

    const int compactCapSnap = std::max(10, 5 * m_domain.numHoles() + 6);
    FieldGuidedMedialCache<T> cfgCaches[4];
    for (int snapPass = 0; snapPass < 2; ++snapPass) {
        if (snapPass == 1 && bestCand.isValid &&
            bestORings == 0 && bestAreaRat <= T(60.0) &&
            bestMaxER <= T(12.0) && bestMaxJrat <= T(120.0) &&
            bestCand.minCornerAngleDeg >= T(20.0) &&
            bestCand.numPatches <= compactCapSnap + 8)
            break;
        const bool strictCutSnap = (snapPass == 0);
        for (int ci = 0; ci < 4; ++ci) {
            gsMultiPatch<T> mp;
            if (!buildFieldGuidedMedialMultiPatchCached(
                    m_domain, m_degree, smoothJointTol, mp,
                    configs[ci].hFrac, configs[ci].thetaPrune, configs[ci].jMerge, configs[ci].alphaMAT,
                    strictCutSnap, &cfgCaches[ci]))
                continue;
        if (mp.nPatches() == 0 || static_cast<int>(mp.nPatches()) > maxPatchesCap + 40)
            continue;

        gsASG1LocalFitter<T>::unifyPatchOrientations(mp);
        if (!checkConforming(mp))
            continue;
        harmonizeMultiPatchKnots(mp);
        const size_t initBndSides = mp.nBoundary();
        int curNeg = repairMicroFolds(mp);

        // 1. Interior vertex smoothing + corner-angle relaxation
        if (mp.nPatches() >= 2 && mp.nPatches() <= 160) {
            gsMultiPatch<T> preV(mp);
            int negB = curNeg;
            size_t bndB = mp.nBoundary();
            relaxInteriorVertices(mp, 5);
            relaxBadCornerAngles(mp, effMinAng, effMaxAng, 3);
            int negA = repairMicroFolds(mp);
            if (!checkConforming(mp, bndB) || negA > negB) {
                mp = give(preV);
                curNeg = negB;
            } else {
                curNeg = negA;
            }
        }

        // 2. Winslow barrier + Coupled moving-interface Winslow + CAD boundary split sliding
        {
            gsMultiPatch<T> preW(mp);
            int negB = curNeg;
            size_t bndB = mp.nBoundary();
            optimizeWinslowBarrier(mp);
            int negA = repairMicroFolds(mp);
            if (!checkConforming(mp, bndB) || negA > negB) {
                mp = give(preW);
                curNeg = negB;
            } else {
                curNeg = negA;
            }
        }
        if (mp.nPatches() >= 2 && mp.nPatches() <= 140) {
            gsMultiPatch<T> preC(mp);
            int negB = curNeg;
            size_t bndB = mp.nBoundary();
            bool hasSkewed = false;
            for (size_t p = 0; p < mp.nPatches(); ++p) {
                T angs[4], mnA = 0, mxA = 180; bool deg = false;
                evalPatchCornerAnglesDeg(mp.patch(p), angs, mnA, mxA, deg);
                if (deg || mnA < T(30.0) || mxA > T(140.0)) { hasSkewed = true; break; }
            }
            optimizeCoupledInterfacesAndInteriors(mp, T(1e-7), hasSkewed ? 36 : 24, true);
            int negA = repairMicroFolds(mp);
            if (!checkConforming(mp, bndB) || negA > negB) {
                mp = give(preC);
                curNeg = negB;
            } else {
                curNeg = negA;
            }
        }

        // 2b. Polychord strip collapse (up to 2 passes) with knot harmonization & post-relaxation
        for (int rPass = 0; rPass < 2 && mp.nPatches() > 2; ++rPass) {
            int negB = curNeg;
            size_t bndB = mp.nBoundary();
            gsMultiPatch<T> redMp(mp);
            if (reducePolychordStrips(redMp) && redMp.nPatches() > 0 && redMp.nPatches() < mp.nPatches()) {
                redMp.computeTopology(T(1e-4), false, false);
                harmonizeMultiPatchKnots(redMp);
                int negR = repairMicroFolds(redMp);
                {
                    gsMultiPatch<T> preR(redMp);
                    size_t bndR = redMp.nBoundary();
                    optimizeWinslowBarrier(redMp);
                    if (redMp.nPatches() >= 2 && redMp.nPatches() <= 140)
                        optimizeCoupledInterfacesAndInteriors(redMp, T(1e-7), 16, true);
                    int negRA = repairMicroFolds(redMp);
                    if (!checkConforming(redMp, bndR) || negRA > negR) {
                        redMp = give(preR);
                    } else {
                        negR = negRA;
                    }
                }
                if (checkConforming(redMp, bndB) && negR <= negB) {
                    mp = give(redMp);
                    curNeg = negR;
                } else {
                    break;
                }
            } else {
                break;
            }
        }

        // 2c. Final corner-angle & interior-vertex polishing + Stage 4 Topological O-Ring Pruning & Absorption!
        if (mp.nPatches() >= 2 && mp.nPatches() <= 160) {
            gsMultiPatch<T> preP(mp);
            int negB = curNeg;
            size_t bndB = mp.nBoundary();
            relaxInteriorVertices(mp, 5);
            relaxBadCornerAngles(mp, effMinAng, effMaxAng, 6);
            int negA = repairMicroFolds(mp);
            if (!checkConforming(mp, bndB) || negA > negB) {
                mp = give(preP);
                curNeg = negB;
            } else {
                curNeg = negA;
            }
        }
        if (mp.nPatches() >= 5) {
            gsMultiPatch<T> prePrune(mp);
            int negB = curNeg;
            int nPruned = pruneParasiticORings(m_domain, mp, m_degree, smoothJointTol, effMinAng, effMaxAng);
            if (nPruned > 0) {
                size_t prunedBnd = mp.nBoundary();
                harmonizeMultiPatchKnots(mp);
                repairMicroFolds(mp);
                if (mp.nPatches() >= 2 && mp.nPatches() <= 140)
                    optimizeCoupledInterfacesAndInteriors(mp, T(1e-7), 18, true);
                relaxInteriorVertices(mp, 4);
                relaxBadCornerAngles(mp, effMinAng, effMaxAng, 5);
                int negA = repairMicroFolds(mp);
                if (!checkConforming(mp, prunedBnd) || negA > negB ||
                    !verifyBoundaryMatch(m_domain, mp, T(1e-4))) {
                    mp = give(prePrune);
                    curNeg = negB;
                } else {
                    curNeg = negA;
                    if (mp.nPatches() > 2) {
                        int negS = curNeg;
                        size_t bndS = mp.nBoundary();
                        gsMultiPatch<T> redMp(mp);
                        if (reducePolychordStrips(redMp) && redMp.nPatches() > 0 && redMp.nPatches() < mp.nPatches()) {
                            redMp.computeTopology(T(1e-4), false, false);
                            harmonizeMultiPatchKnots(redMp);
                            repairMicroFolds(redMp);
                            if (redMp.nPatches() >= 2 && redMp.nPatches() <= 140)
                                optimizeCoupledInterfacesAndInteriors(redMp, T(1e-7), 14, true);
                            int negSA = repairMicroFolds(redMp);
                            if (checkConforming(redMp, bndS) && negSA <= negS) {
                                mp = give(redMp);
                                curNeg = negSA;
                            }
                        }
                    }
                }
            }
        }
        (void)initBndSides;

        // 2c-b. Stage 4B: Post-split micro-stub sliver absorption & widening (C1a / C1b)
        if (mp.nPatches() >= 3 && mp.nPatches() <= 140) {
            gsMultiPatch<T> preStub(mp);
            int negBeforeStub = curNeg;
            int nStubFixed = eliminateMicroStubSlivers(m_domain, mp, m_degree, effMinAng, effMaxAng);
            if (nStubFixed > 0) {
                harmonizeMultiPatchKnots(mp);
                repairMicroFolds(mp);
                if (mp.nPatches() >= 2 && mp.nPatches() <= 140)
                    optimizeCoupledInterfacesAndInteriors(mp, T(1e-7), 14, true);
                int negA = repairMicroFolds(mp);
                if (!checkConforming(mp) || negA > negBeforeStub ||
                    !verifyBoundaryMatch(m_domain, mp, T(1e-4))) {
                    mp = give(preStub);
                    curNeg = negBeforeStub;
                } else {
                    curNeg = negA;
                }
            }
        }

        // 2d. Targeted Local 1-to-5 O-Grid / Sharp-Kite Rescue ONLY on the 1..14 individual stubborn patches
        //     that remain folded (matching validateMultiPatch's exact 1e-7 threshold!) or have out-of-bounds angles.
        const std::vector<std::vector<gsPoint2D<T>>> emptyPolys;
        int totalReplaced2d = 0;
        for (int oRound = 0; oRound < 2; ++oRound) {
            auto collectBad = [&](const gsMultiPatch<T>& m, std::vector<size_t>& badOut, int& nNegOut, int& nAngOut) {
                badOut.clear(); nNegOut = 0; nAngOut = 0;
                for (size_t p = 0; p < m.nPatches(); ++p) {
                    bool isNeg = (!isPatchDetSingleSign(m.patch(p), 21, T(1e-7)) ||
                                  evalPatchMinDetDense(m.patch(p), 49) <= T(1e-8));
                    T angs[4], mnA = 0, mxA = 180; bool deg = false;
                    evalPatchCornerAnglesDeg(m.patch(p), angs, mnA, mxA, deg);
                    bool isBadA = (deg || mxA > effMaxAng || mnA < effMinAng);
                    if (isNeg) ++nNegOut;
                    if (isBadA) ++nAngOut;
                    if (isNeg || isBadA) badOut.push_back(p);
                }
            };

            std::vector<size_t> badIds;
            int oldNeg = 0, oldAng = 0;
            collectBad(mp, badIds, oldNeg, oldAng);
            if (badIds.empty() || badIds.size() > 14) break;
            if (static_cast<int>(mp.nPatches() + 5 * badIds.size()) > maxPatchesCap) break;

            T sumAreas2d = T(0);
            for (size_t p = 0; p < mp.nPatches(); ++p)
                sumAreas2d += approxQuadAreaMP(mp.patch(p));
            const T meanArea2d = (mp.nPatches() > 0) ? (sumAreas2d / static_cast<T>(mp.nPatches())) : T(0);

            std::set<size_t> badSet(badIds.begin(), badIds.end());
            gsMultiPatch<T> trialMp;
            int nReplaced = 0;
            for (size_t p = 0; p < mp.nPatches(); ++p) {
                if (!badSet.count(p)) {
                    trialMp.addPatch(mp.patch(p).clone());
                    continue;
                }
                bool isNegP = (!isPatchDetSingleSign(mp.patch(p), 21, T(1e-7)) ||
                               evalPatchMinDetDense(mp.patch(p), 49) <= T(1e-8));
                typename gsGeometry<T>::uPtr sS = mp.patch(p).boundary(boundary::south);
                typename gsGeometry<T>::uPtr sE = mp.patch(p).boundary(boundary::east);
                typename gsGeometry<T>::uPtr sN = mp.patch(p).boundary(boundary::north);
                typename gsGeometry<T>::uPtr sW = mp.patch(p).boundary(boundary::west);
                auto* bS = dynamic_cast<gsBSpline<T>*>(sS.get());
                auto* bE = dynamic_cast<gsBSpline<T>*>(sE.get());
                auto* bN = dynamic_cast<gsBSpline<T>*>(sN.get());
                auto* bW = dynamic_cast<gsBSpline<T>*>(sW.get());
                bool didSub = false;
                if (bS && bE && bN && bW) {
                    std::array<CurveSeg<T>, 4> b4 = {
                        CurveSeg<T>(*bS), CurveSeg<T>(*bE),
                        CurveSeg<T>(*bN).reversed(), CurveSeg<T>(*bW).reversed()
                    };
                    std::vector<gsPoint2D<T>> poly;
                    poly.reserve(64);
                    for (int k = 0; k < 4; ++k)
                        for (int s = 0; s < 16; ++s)
                            poly.push_back(evalCurvePoint(*b4[k].bsp, static_cast<T>(s) / T(16)));
                    T area2 = T(0);
                    for (size_t i = 0; i < poly.size(); ++i)
                        area2 += poly[i].x * poly[(i + 1) % poly.size()].y - poly[(i + 1) % poly.size()].x * poly[i].y;
                    if (area2 < T(0)) {
                        b4 = {b4[3].reversed(), b4[2].reversed(), b4[1].reversed(), b4[0].reversed()};
                    }
                    // Use exact patch boundary `capPoly` (emptyPolys avoids false rejections from coarse CAD polygonization!)
                    std::vector<std::array<CurveSeg<T>, 4>> ogQuads;
                    bool ogRes = emitRobustOGrid5(b4, m_degree, emptyPolys, ogQuads, true, std::max(T(4.5), effMinAng));
                    if (ogRes) {
                        std::vector<std::unique_ptr<gsTensorBSpline<2, T>>> built;
                        bool allOk = !ogQuads.empty();
                        for (const auto& oq : ogQuads) {
                            std::unique_ptr<gsTensorBSpline<2, T>> np(
                                makeCoonsFromCCWCycle(oq[0], oq[1], oq[2], oq[3], m_degree));
                            if (!np) { allOk = false; break; }
                            if (evalPatchMinDetDense(*np, 25) <= T(1e-7))
                                quickHarmonicPatchRepair(*np, T(1e-7));
                            if ((!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 25) <= T(1e-8)) &&
                                np->knots(0).unique().size() < 3 && np->knots(1).unique().size() < 3) {
                                np->insertKnot(T(0.5), 0, 1);
                                np->insertKnot(T(0.5), 1, 1);
                                quickHarmonicPatchRepair(*np, T(1e-7));
                                if (!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 25) <= T(1e-8)) {
                                    np->insertKnot(T(0.25), 0, 1);
                                    np->insertKnot(T(0.75), 0, 1);
                                    np->insertKnot(T(0.25), 1, 1);
                                    np->insertKnot(T(0.75), 1, 1);
                                    quickHarmonicPatchRepair(*np, T(1e-7));
                                }
                                if (!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 25) <= T(1e-8)) {
                                    gsMultiPatch<T> tmpO;
                                    tmpO.addPatch(np->clone());
                                    if (optimizeWinslowBarrier(tmpO, T(1e-7))) {
                                        if (auto* fx = dynamic_cast<gsTensorBSpline<2, T>*>(&tmpO.patch(0)))
                                            *np = *fx;
                                    }
                                }
                            }
                            if (!isPatchDetSingleSign(*np, 21, T(1e-7)) || evalPatchMinDetDense(*np, 49) <= T(1e-8)) {
                                allOk = false; break;
                            }
                            if (!isNegP && meanArea2d > T(0) && approxQuadAreaMP(*np) < T(0.002) * meanArea2d) {
                                allOk = false; break;
                            }
                            built.push_back(std::move(np));
                        }
                        if (allOk) {
                            for (auto& np : built)
                                trialMp.addPatch(typename gsGeometry<T>::uPtr(np.release()));
                            didSub = true;
                            ++nReplaced;
                        }
                    }
                }
                if (!didSub)
                    trialMp.addPatch(mp.patch(p).clone());
            }
            if (nReplaced == 0)
                break;

            size_t preBnd2d = mp.nBoundary();
            gsASG1LocalFitter<T>::unifyPatchOrientations(trialMp);
            if (!checkConforming(trialMp, preBnd2d)) break;
            harmonizeMultiPatchKnots(trialMp);
            int nPre = repairMicroFolds(trialMp);
            {
                gsMultiPatch<T> preO(trialMp);
                optimizeWinslowBarrier(trialMp);
                relaxInteriorVertices(trialMp, 5);
                relaxBadCornerAngles(trialMp, effMinAng, effMaxAng, 8);
                int nPost = repairMicroFolds(trialMp);
                if (!checkConforming(trialMp, preBnd2d) || nPost > nPre)
                    trialMp = give(preO);
            }
            std::vector<size_t> newBad;
            int newNeg = 0, newAng = 0;
            collectBad(trialMp, newBad, newNeg, newAng);
            if (checkConforming(trialMp, preBnd2d) &&
                (newNeg < oldNeg || (newNeg == oldNeg && newAng < oldAng))) {
                mp = give(trialMp);
                curNeg = newNeg;
                totalReplaced2d += nReplaced;
                if (newNeg == 0 && newAng == 0) break;
            } else {
                break;
            }
        }
        if (totalReplaced2d > 0 && mp.nPatches() >= 5) {
            gsMultiPatch<T> prePrune2(mp);
            int negB2 = curNeg;
            int nPruned2 = pruneParasiticORings(m_domain, mp, m_degree, smoothJointTol, effMinAng, effMaxAng);
            if (nPruned2 > 0) {
                size_t prunedBnd2 = mp.nBoundary();
                harmonizeMultiPatchKnots(mp);
                repairMicroFolds(mp);
                if (mp.nPatches() >= 2 && mp.nPatches() <= 140)
                    optimizeCoupledInterfacesAndInteriors(mp, T(1e-7), 18, true);
                relaxInteriorVertices(mp, 4);
                relaxBadCornerAngles(mp, effMinAng, effMaxAng, 5);
                int negA2 = repairMicroFolds(mp);
                if (!checkConforming(mp, prunedBnd2) || negA2 > negB2 ||
                    !verifyBoundaryMatch(m_domain, mp, T(1e-4))) {
                    mp = give(prePrune2);
                    curNeg = negB2;
                } else {
                    curNeg = negA2;
                }
            }
        }

        // 3. Optional interior DOF rescue for strongly curved macro-patches (up to 140 patches)
        if (curNeg > 0 && mp.nPatches() <= 140) {
            gsMultiPatch<T> refMp(mp);
            int negPre = curNeg;
            size_t bndPre3 = mp.nBoundary();
            for (size_t p = 0; p < refMp.nPatches(); ++p) {
                if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&refMp.patch(p))) {
                    safeNormalizeKnotVector01(tb->knots(0));
                    safeNormalizeKnotVector01(tb->knots(1));
                    for (int d = 0; d < 2; ++d) {
                        if (tb->knots(d).unique().size() < 4) {
                            tb->insertKnot(T(1) / T(3), d, 1);
                            tb->insertKnot(T(2) / T(3), d, 1);
                        }
                    }
                }
            }
            harmonizeMultiPatchKnots(refMp);
            repairMicroFolds(refMp);
            optimizeWinslowBarrier(refMp);
            gsASG1LocalFitter<T>::unifyPatchOrientations(refMp);
            int negAfter = repairMicroFolds(refMp);
            if (refMp.nPatches() >= 2) {
                optimizeCoupledInterfacesAndInteriors(refMp, T(1e-7), 18, true);
                relaxInteriorVertices(refMp, 5);
                relaxBadCornerAngles(refMp, effMinAng, effMaxAng, 10);
                gsASG1LocalFitter<T>::unifyPatchOrientations(refMp);
                negAfter = repairMicroFolds(refMp);
            }
            if (checkConforming(refMp, bndPre3) && negAfter < negPre) {
                mp = give(refMp);
                curNeg = negAfter;
            }
        }

        gsASG1LocalFitter<T>::unifyPatchOrientations(mp);
        mp.computeTopology(T(1e-4), false, false);
        curNeg = repairMicroFolds(mp);
        if (static_cast<int>(mp.nPatches()) > maxPatchesCap) continue;

        std::string vErr;
        if (!validateMultiPatch(m_domain, mp, T(1e-4), &vErr, effMinAng, effMaxAng)) {
            // Targeted extra corner-angle polish if all patches are dense-positive and only a corner angle missed!
            if (curNeg == 0 && vErr.find("corner tangent angle") != std::string::npos &&
                mp.nPatches() >= 2 && mp.nPatches() <= 160) {
                gsMultiPatch<T> polMp(mp);
                relaxInteriorVertices(polMp, 6);
                relaxBadCornerAngles(polMp, effMinAng, effMaxAng, 10);
                int negPol = repairMicroFolds(polMp);
                if (checkConforming(polMp) && negPol == 0) {
                    std::string vErr2;
                    if (validateMultiPatch(m_domain, polMp, T(1e-4), &vErr2, effMinAng, effMaxAng)) {
                        mp = give(polMp);
                        curNeg = 0;
                        vErr.clear();
                    } else {
                        vErr = vErr2;
                    }
                }
            }
            if (!vErr.empty())
                continue;
        }
        if (curNeg > 0)
            continue;

        T minDet = 0, minA = 0, maxA = 180;
        T energy = evaluateDistortionEnergy(mp, &minDet, &minA, &maxA);
        if (minDet <= T(1e-8) || maxA > effMaxAng) continue;

        SplittingCandidate cand;
        cand.multiPatch = give(mp);
        cand.numPatches = static_cast<int>(cand.multiPatch.nPatches());
        cand.minJacobianDet = minDet;
        cand.distortionEnergy = energy;
        cand.minCornerAngleDeg = minA;
        cand.maxCornerAngleDeg = maxA;
        cand.methodUsed = "FieldGuidedMedialPairing";
        cand.isValid = true;

        T candAreaRat = T(1);
        int candORings = 0;
        computeAreaRatioAndORings(cand.multiPatch, candAreaRat, candORings);
        T candMaxER = evalMultiPatchMaxEdgeRatio(cand.multiPatch);
        T candMaxJrat = computeMaxJrat(cand.multiPatch);

        m_candidatePool.push_back(cand);

        if (!bestCand.isValid ||
            candScore(cand, candAreaRat, candORings, candMaxER, candMaxJrat) <
            candScore(bestCand, bestAreaRat, bestORings, bestMaxER, bestMaxJrat)) {
            bestCand = give(cand);
            bestAreaRat = candAreaRat;
            bestORings = candORings;
            bestMaxER = candMaxER;
            bestMaxJrat = candMaxJrat;
        }

        // Early exit if already compact, O-ring-free, well-graded, and well-conditioned
        int compactCap = std::max(10, 5 * m_domain.numHoles() + 6);
        if (bestCand.isValid && bestCand.numPatches <= compactCap &&
            bestORings == 0 && bestAreaRat <= T(25.0) && bestMaxER <= T(12.0) &&
            bestCand.maxCornerAngleDeg <= T(148.0) && bestCand.minCornerAngleDeg >= T(20.0))
            break;
        }
    }

    return bestCand;
}

template <class T>
typename gsPatchSplitter<T>::SplittingCandidate
gsPatchSplitter<T>::computeMultiHoleStructuralTemplates()
{
    SplittingCandidate candidate;
    candidate.methodUsed = "TemplateDecomposition";
    candidate.isValid = false;

    if (m_domain.numLoops() <= 1) {
        return candidate;
    }

    const auto& outer = m_domain.outer();
    int nHoles = m_domain.numHoles();
    int nOuterCurves = outer.size();

    const T domMinAng = getDomainMinCornerAngleDeg();
    const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
    const T minHoleAngTol = std::min(minAngTol, T(4.0));
    const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
    auto tryFinalizeHole = [&](SplittingCandidate& cand) -> bool {
        if (cand.multiPatch.nPatches() == 0) return false;
        cand.multiPatch.computeTopology(T(1e-4), false, false);
        optimizeWinslowBarrier(cand.multiPatch);
        gsASG1LocalFitter<T>::unifyPatchOrientations(cand.multiPatch);
        std::string vErr;
        if (!validateMultiPatch(m_domain, cand.multiPatch, T(1e-4), &vErr, minHoleAngTol, std::max(maxAngTol, T(164.9)))) {
            cand.multiPatch.clear();
            cand.isValid = false;
            return false;
        }
        T minPos20 = std::numeric_limits<T>::max();
        for (size_t p = 0; p < cand.multiPatch.nPatches(); ++p) {
            T pMin = 0, pMax = 0, pAbs = 0, pEn = 0;
            internal_splitter::evalPatchJacobianAndWinslow(cand.multiPatch.patch(p), 20, pMin, pMax, pAbs, pEn);
            minPos20 = std::min(minPos20, pMin);
        }
        cand.numPatches = static_cast<int>(cand.multiPatch.nPatches());
        cand.distortionEnergy = evaluateDistortionEnergy(cand.multiPatch, &cand.minJacobianDet,
                                                         &cand.minCornerAngleDeg, &cand.maxCornerAngleDeg);
        cand.isValid = (minPos20 > T(1e-8) && cand.minJacobianDet > T(1e-8) && cand.maxCornerAngleDeg < std::max(maxAngTol, T(164.9)));
        if (!cand.isValid) {
            cand.multiPatch.clear();
            return false;
        }
        return true;
    };

    using internal_splitter::CurveSeg;
    std::vector<CurveSeg<T>> oCCW = internal_splitter::orientLoopSegments(outer, m_degree, true);

    auto addBlockCCW = [&](const CurveSeg<T>& e01, const CurveSeg<T>& e12,
                           const CurveSeg<T>& e23, const CurveSeg<T>& e30,
                           const std::vector<const gsCurveLoop<T>*>& blockHoles) -> bool {
        return internal_splitter::build4SidedMultiHoleGrid(
            e01, e12, e23.reversed(), e30.reversed(), blockHoles, candidate.multiPatch, m_degree);
    };

    // ------------------------------------------------------------------------
    // Case 2: 4 Outer Curves, Any Number of Holes (1, 2, 3, ..., N)
    // ------------------------------------------------------------------------
    if (nOuterCurves == 4) {
        if (nHoles == 1 && m_domain.loop(1).size() == 4) {
            internal_splitter::buildQuadRingByProximity(outer, m_domain.loop(1), candidate.multiPatch, m_degree);
            if (tryFinalizeHole(candidate)) return candidate;
        }
        std::vector<const gsCurveLoop<T>*> allHoles;
        for (int h = 0; h < nHoles; ++h) allHoles.push_back(&m_domain.loop(h + 1));
        for (int rot = 0; rot < 2; ++rot) {
            candidate.multiPatch.clear();
            if (addBlockCCW(oCCW[rot], oCCW[(rot+1)%4], oCCW[(rot+2)%4], oCCW[(rot+3)%4], allHoles)) {
                if (tryFinalizeHole(candidate)) return candidate;
            }
        }
        if (nHoles >= 2) {
            candidate.multiPatch.clear();
            if (internal_splitter::build4SidedInnerAxisGrid(oCCW, allHoles, candidate.multiPatch, m_degree)) {
                if (tryFinalizeHole(candidate)) return candidate;
            }
        }
        candidate.multiPatch.clear();
    }

    // Generalized rotation-invariant recursive cell decomposition (handles arbitrary convex/non-convex polygons,
    // rotated/bent/swirled shapes, and 1..N holes without axis-aligned hardcoded templates).
    // Includes Phase 3 per-cell hybrid leaf fallback: keeps sibling 4-patch hole rings and meshes
    // only a failing leaf cell with a conforming zero-cut-split sub-domain triangulation.
    {
        gsMultiPatch<T> recMp;
        std::string recLabel;
        if (internal_splitter::computeRecursiveCellSplitting<T>(
                m_domain, m_degree, m_weightPatches, m_weightDistortion,
                minHoleAngTol, std::max(maxAngTol, T(164.9)), recMp, recLabel, nullptr)) {
            candidate.multiPatch = give(recMp);
            candidate.methodUsed = recLabel.empty() ? std::string("RecursiveCellTemplate") : recLabel;
            if (tryFinalizeHole(candidate)) return candidate;
            candidate.multiPatch.clear();
        }
    }

    return candidate;
}

// ============================================================================
// Approach 3: Topological Preset Template Decomposition
// ============================================================================

template <class T>
typename gsPatchSplitter<T>::SplittingCandidate
gsPatchSplitter<T>::computeTemplateSplitting()
{
    SplittingCandidate candidate;
    candidate.methodUsed = "TemplateDecomposition";
    candidate.isValid = false;

    if (m_domain.numLoops() == 0) {
        return candidate;
    }

    if (m_domain.numHoles() == 0) {
        candidate = computeHoleFreeStructuralSplitting();
    } else {
        candidate = computeMultiHoleStructuralTemplates();
    }
    if (candidate.isValid) {
        if (candidate.methodUsed.empty() || candidate.methodUsed == "MedialAxisSkeleton")
            candidate.methodUsed = "TemplateDecomposition";
    }
    return candidate;
}

// ============================================================================
// Mode A Helpers (Existing gsMultiPatch<T> -> Coarse Conforming Layout)
// ============================================================================

template <class T>
bool gsPatchSplitter<T>::extractPlanarDomainFromMultiPatch(const gsMultiPatch<T>& mp, gsPlanarDomain<T>& outDom)
{
    using namespace internal_splitter;
    if (mp.nPatches() == 0) return false;

    gsMultiPatch<T> mpCopy(mp);
    mpCopy.computeTopology(T(1e-4), false, false);

    struct BndEdge {
        std::unique_ptr<gsCurve<T>> crv;
        gsPoint2D<T> p0, p1;
        bool used = false;
    };
    std::vector<BndEdge> edges;
    for (auto it = mpCopy.bBegin(); it != mpCopy.bEnd(); ++it) {
        auto g = mpCopy.patch(it->patch).boundary(it->side());
        std::unique_ptr<gsCurve<T>> crv(dynamic_cast<gsCurve<T>*>(g.release()));
        if (!crv) return false;
        gsPoint2D<T> a = startPoint(*crv);
        gsPoint2D<T> b = endPoint(*crv);
        edges.push_back({std::move(crv), a, b, false});
    }
    if (edges.empty()) return false;

    gsMatrix<T> bbox;
    mpCopy.boundingBox(bbox);
    const T diag = std::hypot(bbox(0, 1) - bbox(0, 0), bbox(1, 1) - bbox(1, 0));
    const T tol = std::max(T(1e-6), T(1e-4) * diag);

    std::vector<std::unique_ptr<gsCurveLoop<T>>> loops;
    std::vector<T> loopAreas;

    for (size_t s = 0; s < edges.size(); ++s) {
        if (edges[s].used) continue;
        edges[s].used = true;
        std::vector<gsCurve<T>*> crvs;
        crvs.push_back(edges[s].crv->clone().release());
        gsPoint2D<T> head = edges[s].p0;
        gsPoint2D<T> tail = edges[s].p1;

        while (tail.dist(head) > tol) {
            int best = -1;
            bool rev = false;
            T bestD = tol * T(10);
            for (size_t k = 0; k < edges.size(); ++k) {
                if (edges[k].used) continue;
                T d0 = tail.dist(edges[k].p0);
                T d1 = tail.dist(edges[k].p1);
                if (d0 < bestD) { bestD = d0; best = static_cast<int>(k); rev = false; }
                if (d1 < bestD) { bestD = d1; best = static_cast<int>(k); rev = true; }
            }
            if (best < 0) break;
            edges[best].used = true;
            std::unique_ptr<gsCurve<T>> c(edges[best].crv->clone().release());
            if (rev) {
                safeReverseCurve(*c);
                tail = edges[best].p0;
            } else {
                tail = edges[best].p1;
            }
            crvs.push_back(c.release());
        }
        auto lp = std::unique_ptr<gsCurveLoop<T>>(new gsCurveLoop<T>(crvs));
        auto poly = sampleCurveLoopPoly(*lp, 20);
        T area2 = T(0);
        for (size_t i = 0; i < poly.size(); ++i) {
            const auto& p = poly[i];
            const auto& q = poly[(i + 1) % poly.size()];
            area2 += p.x * q.y - q.x * p.y;
        }
        loopAreas.push_back(std::abs(area2) * T(0.5));
        loops.push_back(std::move(lp));
    }

    if (loops.empty()) return false;
    size_t outerIdx = 0;
    for (size_t i = 1; i < loops.size(); ++i)
        if (loopAreas[i] > loopAreas[outerIdx]) outerIdx = i;

    outDom = gsPlanarDomain<T>(loops[outerIdx].release());
    for (size_t i = 0; i < loops.size(); ++i) {
        if (i == outerIdx) continue;
        outDom.insertHole(loops[i].release());
    }
    return true;
}

template <class T>
bool gsPatchSplitter<T>::splitDegenerateSinglePatchOGrid(const gsMultiPatch<T>& inMp, gsMultiPatch<T>& outMp) const
{
    using namespace internal_splitter;
    if (inMp.nPatches() != 1) return false;

    const auto& p0 = inMp.patch(0);
    std::unique_ptr<gsCurve<T>> cS(dynamic_cast<gsCurve<T>*>(p0.boundary(boundary::south).release()));
    std::unique_ptr<gsCurve<T>> cE(dynamic_cast<gsCurve<T>*>(p0.boundary(boundary::east).release()));
    std::unique_ptr<gsCurve<T>> cN(dynamic_cast<gsCurve<T>*>(p0.boundary(boundary::north).release()));
    std::unique_ptr<gsCurve<T>> cW(dynamic_cast<gsCurve<T>*>(p0.boundary(boundary::west).release()));
    if (!cS || !cE || !cN || !cW) return false;
    safeReverseCurve(*cN);
    safeReverseCurve(*cW);

    int deg = std::max(m_degree, m_options.getInt("Degree"));
    std::vector<CurveSeg<T>> bEdges = {
        CurveSeg<T>(*cS, deg),
        CurveSeg<T>(*cE, deg),
        CurveSeg<T>(*cN, deg),
        CurveSeg<T>(*cW, deg)
    };

    // Ensure CCW ordering of bEdges
    gsPoint2D<T> P[4];
    for (int k = 0; k < 4; ++k) P[k] = bEdges[k].p0();
    std::vector<gsPoint2D<T>> poly;
    for (int k = 0; k < 4; ++k) {
        for (int s = 0; s < 16; ++s) {
            T u = static_cast<T>(s) / T(16);
            poly.push_back(evalCurvePoint(*bEdges[k].bsp, u));
        }
    }
    T area2 = T(0);
    for (size_t i = 0; i < poly.size(); ++i) {
        const auto& a = poly[i];
        const auto& b = poly[(i + 1) % poly.size()];
        area2 += a.x * b.y - b.x * a.y;
    }
    if (area2 < T(0)) {
        std::reverse(bEdges.begin(), bEdges.end());
        for (auto& e : bEdges) e = e.reversed();
        for (int k = 0; k < 4; ++k) P[k] = bEdges[k].p0();
        std::reverse(poly.begin(), poly.end());
    }

    gsPoint2D<T> ctr = polygonCentroid(poly);
    if (!pointInPolyStrict(ctr, poly, T(1e-5))) {
        ctr = gsPoint2D<T>((P[0].x + P[1].x + P[2].x + P[3].x) * T(0.25),
                           (P[0].y + P[1].y + P[2].y + P[3].y) * T(0.25));
    }

    T bestEnergy = std::numeric_limits<T>::max();
    gsMultiPatch<T> bestMp;
    const T alphas[3] = {T(0.45), T(0.35), T(0.55)};
    const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));

    for (T alpha : alphas) {
        gsPoint2D<T> Q[4];
        bool ok = true;
        for (int k = 0; k < 4; ++k) {
            Q[k] = gsPoint2D<T>(ctr.x + alpha * (P[k].x - ctr.x),
                                ctr.y + alpha * (P[k].y - ctr.y));
            if (!pointInPolyStrict(Q[k], poly, T(1e-5))) { ok = false; break; }
        }
        if (!ok || !isStrictlyConvexQuad(Q)) continue;

        CurveSeg<T> qEdge[4], spoke[4];
        for (int k = 0; k < 4; ++k) {
            qEdge[k] = makeStraightSeg(Q[k], Q[(k + 1) % 4], deg);
            spoke[k] = makeStraightSeg(Q[k], P[k], deg);
        }

        gsMultiPatch<T> candMp;
        candMp.addPatch(typename gsGeometry<T>::uPtr(
            makeCoonsFromCCWCycle(qEdge[0], qEdge[1], qEdge[2], qEdge[3], deg)));
        for (int k = 0; k < 4; ++k) {
            int kn = (k + 1) % 4;
            candMp.addPatch(typename gsGeometry<T>::uPtr(
                makeCoonsFromCCWCycle(qEdge[k], spoke[kn], bEdges[k].reversed(), spoke[k].reversed(), deg)));
        }

        gsASG1LocalFitter<T>::unifyPatchOrientations(candMp);
        candMp.computeTopology(T(1e-5), false, false);
        optimizeWinslowBarrier(candMp);
        candMp.computeTopology(T(1e-5), false, false);
        T minDet = 0, minA = 0, maxA = 180;
        T energy = evaluateDistortionEnergy(candMp, &minDet, &minA, &maxA);
        if (minDet > T(1e-7) && maxA <= maxAngTol && energy < bestEnergy) {
            bestEnergy = energy;
            bestMp = give(candMp);
        }
    }

    if (bestMp.nPatches() == 5) {
        outMp = give(bestMp);
        return true;
    }
    return false;
}

template <class T>
typename gsPatchSplitter<T>::SplittingCandidate
gsPatchSplitter<T>::computeModeACoarseLayout()
{
    using namespace internal_splitter;
    SplittingCandidate cand;
    cand.methodUsed = "ModeAPolychord";
    if (m_inputMp.nPatches() == 0) return cand;

    gsMultiPatch<T> mp(m_inputMp);
    gsASG1LocalFitter<T>::unifyPatchOrientations(mp);
    mp.computeTopology(T(1e-4), false, false);

    const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
    const T minAngTol = static_cast<T>(m_options.getReal("MinCornerAngleDeg"));
    bool hasDegenerateCorners = false;
    bool hasReflexCorners = false;
    bool hasBadJacobian = false;

    for (size_t p = 0; p < mp.nPatches(); ++p) {
        T pMinDet = 0, pMaxDet = 0, pMinAbs = 0, pEn = 0;
        evalPatchJacobianAndWinslow(mp.patch(p), 17, pMinDet, pMaxDet, pMinAbs, pEn);
        if (pMinDet <= T(1e-7) && pMaxDet >= -T(1e-7))
            hasBadJacobian = true;

        T angs[4], minA = 0, maxA = 180;
        bool degen = false;
        evalPatchCornerAnglesDeg(mp.patch(p), angs, minA, maxA, degen);
        if (degen || maxA > maxAngTol || minA < minAngTol)
            hasDegenerateCorners = true;
        if (maxA >= T(200))
            hasReflexCorners = true;
    }

    // 1. Single patch with ~180 deg smooth corners (e.g. 1-patch disk/ellipse) -> 5-patch O-grid
    if (mp.nPatches() == 1 && (hasDegenerateCorners || hasBadJacobian) && !hasReflexCorners) {
        gsMultiPatch<T> ogridMp;
        if (splitDegenerateSinglePatchOGrid(mp, ogridMp)) {
            cand.multiPatch = give(ogridMp);
            cand.numPatches = static_cast<int>(cand.multiPatch.nPatches());
            cand.distortionEnergy = evaluateDistortionEnergy(cand.multiPatch, &cand.minJacobianDet,
                                                             &cand.minCornerAngleDeg, &cand.maxCornerAngleDeg);
            cand.methodUsed = "ModeAButterflyOGrid";
            cand.isValid = (cand.minJacobianDet > T(1e-8));
            return cand;
        }
    }

    // 2. If degenerate/reflex/invalid corners remain, extract planar domain and re-split via Mode B
    if (hasDegenerateCorners || hasReflexCorners || hasBadJacobian) {
        gsPlanarDomain<T> extractedDom;
        if (extractPlanarDomainFromMultiPatch(mp, extractedDom)) {
            m_domain = extractedDom;
            m_hasDomain = true;
            m_didDomainReblock = true;
            if (computeSplitting()) {
                return m_bestCandidate;
            }
        }
    }

    // 3. Otherwise keep existing conforming coarse topology for polychord optimization
    cand.multiPatch = give(mp);
    cand.numPatches = static_cast<int>(cand.multiPatch.nPatches());
    cand.distortionEnergy = evaluateDistortionEnergy(cand.multiPatch, &cand.minJacobianDet,
                                                     &cand.minCornerAngleDeg, &cand.maxCornerAngleDeg);
    cand.isValid = (cand.numPatches > 0 && cand.minJacobianDet > T(1e-8));
    return cand;
}

// ============================================================================
// Automated Winner-Selection Metric, Full 4-Stage Pipeline & Execution
// ============================================================================

template <class T>
gsMultiPatch<T> gsPatchSplitter<T>::compute()
{
    m_degree = std::max(1, m_options.getInt("Degree"));
    int stratOpt = m_options.getInt("Strategy");
    if (stratOpt >= 0 && stratOpt <= 5)
        m_strategy = static_cast<Strategy>(stratOpt);

    // Stage 1: Coarse Conforming Quad Layout (Mode A or Mode B)
    if (m_hasInputMp && m_inputMp.nPatches() > 0 && (!m_hasDomain || m_strategy == Strategy::PolychordOnly)) {
        m_bestCandidate = computeModeACoarseLayout();
    } else if (m_hasDomain && m_domain.numLoops() > 0) {
        computeSplitting();
    } else if (m_hasInputMp && m_inputMp.nPatches() > 0) {
        m_bestCandidate = computeModeACoarseLayout();
    } else {
        m_bestCandidate = SplittingCandidate();
        return gsMultiPatch<T>();
    }

    if (m_bestCandidate.multiPatch.nPatches() == 0)
        return m_bestCandidate.multiPatch;

    gsMultiPatch<T> workMp = m_bestCandidate.multiPatch;

    // Stage 2a: Dual-Sheet / Polychord Strip Reduction (Mode B or Mode A->B reblocking, aiming for minimal patch count)
    // Guarded by dense 49x49 Jacobian check so Stage 2a never degrades a certified Stage 1 layout.
    const bool isDomainModeB = m_hasDomain && (!m_hasInputMp || m_didDomainReblock);
    if (isDomainModeB && workMp.nPatches() > 2) {
        bool stage1DenseOk = true;
        for (size_t p = 0; p < workMp.nPatches(); ++p) {
            if (internal_splitter::evalPatchMinDetDense(workMp.patch(p), 49) <= T(1e-8)) {
                stage1DenseOk = false; break;
            }
        }
        gsMultiPatch<T> preStripMp;
        if (stage1DenseOk) preStripMp = workMp;
        reducePolychordStrips(workMp);
        if (stage1DenseOk) {
            bool brokeStrip = false;
            for (size_t p = 0; p < workMp.nPatches(); ++p) {
                if (internal_splitter::evalPatchMinDetDense(workMp.patch(p), 49) <= T(1e-8)) {
                    brokeStrip = true; break;
                }
            }
            if (brokeStrip) workMp = give(preStripMp);
        }
    }

    // Stage 2b: Global Polychord Aspect-Ratio Optimization (zero hanging nodes)
    // Skip re-splitting Mode B multipatches when already a minimal single quad or >= 4 patches
    // (preserves minimal 4-patch annuli and 5-patch butterfly O-grids).
    const bool keepModeBCoarse =
        isDomainModeB &&
        ((m_domain.numHoles() == 0 && m_domain.outer().size() == 4 && workMp.nPatches() == 1) ||
         workMp.nPatches() >= 4);
    if (m_options.getSwitch("EnablePolychordSplitting") && !keepModeBCoarse) {
        bool preSplitDenseOk = true;
        for (size_t p = 0; p < workMp.nPatches(); ++p) {
            T mn20 = 0, mx20 = 0, ma20 = 0, en20 = 0;
            internal_splitter::evalPatchJacobianAndWinslow(workMp.patch(p), 20, mn20, mx20, ma20, en20);
            if (internal_splitter::evalPatchMinDetDense(workMp.patch(p), 49) <= T(1e-8) || mn20 <= T(1e-8)) {
                preSplitDenseOk = false; break;
            }
        }
        gsMultiPatch<T> preSplitMp;
        if (preSplitDenseOk) preSplitMp = workMp;
        optimizePolychordSplits(workMp);
        if (preSplitDenseOk) {
            bool brokeSplit = false;
            for (size_t p = 0; p < workMp.nPatches(); ++p) {
                T mn20 = 0, mx20 = 0, ma20 = 0, en20 = 0;
                internal_splitter::evalPatchJacobianAndWinslow(workMp.patch(p), 20, mn20, mx20, ma20, en20);
                if (internal_splitter::evalPatchMinDetDense(workMp.patch(p), 49) <= T(1e-8) || mn20 <= T(1e-8)) {
                    brokeSplit = true; break;
                }
            }
            if (brokeSplit) workMp = give(preSplitMp);
        }
    }

    // Stage 3: Knot Harmonization, Relaxation & Bijective Parameterization
    relaxAndParameterize(workMp, true);

    // Stage 4: ArgyrisSplines Post-Processing & Verification
    formatForArgyris(workMp);

    // Update cached candidate metrics
    m_bestCandidate.multiPatch = workMp;
    m_bestCandidate.numPatches = static_cast<int>(workMp.nPatches());
    m_bestCandidate.distortionEnergy = evaluateDistortionEnergy(
        workMp, &m_bestCandidate.minJacobianDet,
        &m_bestCandidate.minCornerAngleDeg, &m_bestCandidate.maxCornerAngleDeg);
    m_bestCandidate.isValid = (m_bestCandidate.numPatches > 0 && m_bestCandidate.minJacobianDet > T(1e-9));

    return m_bestCandidate.multiPatch;
}

template <class T>
bool gsPatchSplitter<T>::computeSplitting()
{
    m_candidatePool.clear();
    m_poolCollapsed = false;

    if (m_hasInputMp && !m_hasDomain) {
        m_bestCandidate = computeModeACoarseLayout();
        if (m_bestCandidate.multiPatch.nPatches() > 0)
            ensureExactBoundaryConformity(m_bestCandidate.multiPatch);
        return m_bestCandidate.isValid;
    }

    if (m_strategy == Strategy::PolychordOnly && m_hasInputMp) {
        m_bestCandidate = computeModeACoarseLayout();
        if (m_bestCandidate.isValid) {
            optimizePolychordSplits(m_bestCandidate.multiPatch);
            relaxAndParameterize(m_bestCandidate.multiPatch, true);
            m_bestCandidate.numPatches = static_cast<int>(m_bestCandidate.multiPatch.nPatches());
        }
        return m_bestCandidate.isValid;
    }

    if (m_strategy == Strategy::FieldGuidedMedialPairing) {
        m_bestCandidate = computeFieldGuidedMedialSplitting();
    } else if (m_strategy == Strategy::HarmonicCrossField) {
        m_bestCandidate = computeCrossFieldSplitting();
        if (!m_bestCandidate.isValid) {
            m_bestCandidate = computeMedialAxisSplitting();
        }
    } else if (m_strategy == Strategy::MedialAxisSkeleton) {
        m_bestCandidate = computeMedialAxisSplitting();
        if (!m_bestCandidate.isValid) {
            m_bestCandidate = computeTemplateSplitting();
        }
    } else if (m_strategy == Strategy::TemplateDecomposition) {
        m_bestCandidate = computeTemplateSplitting();
    } else {
        // Strategy::AutomaticBest:
        // Staged cascade: fast structural/recursive templates first with early-exit on compact layouts,
        // falling back to MAT / Cross-Field / Merged / CDT triangulation only if needed.
        SplittingCandidate cfCand;
        SplittingCandidate matCand;
        SplittingCandidate mergedCand;
        SplittingCandidate tmplCand;

        const int nHoles = m_domain.numHoles();

        // Fast-path: convexish 4-corner hole-free quad -> keep as 1 patch cleanly
        if (nHoles == 0 && m_domain.outer().size() == 4) {
            matCand = computeMedialAxisSplitting();
            if (matCand.isValid && matCand.numPatches == 1) {
                m_bestCandidate = matCand;
                return true;
            }
        }

        if (nHoles > 0) {
            mergedCand = computeFieldGuidedMedialSplitting();
            const int cfBudgetP = mergedCand.isValid ? mergedCand.numPatches : -1;
            cfCand = computeCrossFieldSplitting(cfBudgetP);
            if (!mergedCand.isValid && !cfCand.isValid) {
                matCand = computeMedialAxisSplitting();
                if (matCand.isValid && matCand.numPatches > 0)
                    m_candidatePool.push_back(matCand);
            }
        } else {
            tmplCand = computeHoleFreeStructuralSplitting();
            if (tmplCand.isValid && tmplCand.numPatches > 0)
                m_candidatePool.push_back(tmplCand);
            bool haveCompact =
                (tmplCand.isValid && tmplCand.numPatches <= 6 && tmplCand.maxCornerAngleDeg <= T(150.0));
            if (!haveCompact && !matCand.isValid) {
                matCand = computeMedialAxisSplitting();
                if (matCand.isValid && matCand.numPatches > 0)
                    m_candidatePool.push_back(matCand);
                haveCompact =
                    (matCand.isValid && matCand.numPatches <= 6 && matCand.maxCornerAngleDeg <= T(150.0));
            }
            if (!haveCompact) {
                mergedCand = computeFieldGuidedMedialSplitting();
                const int cfBudgetP = mergedCand.isValid ? mergedCand.numPatches : -1;
                cfCand = computeCrossFieldSplitting(cfBudgetP);
            }
        }

        const int maxPatchesCap = std::max(1, static_cast<int>(m_options.getInt("MaxPatches")));
        std::vector<SplittingCandidate> validPool;
        if (mergedCand.isValid && mergedCand.numPatches > 0 && mergedCand.numPatches <= maxPatchesCap) validPool.push_back(mergedCand);
        if (cfCand.isValid && cfCand.numPatches > 0 && cfCand.numPatches <= maxPatchesCap) validPool.push_back(cfCand);
        if (matCand.isValid && matCand.numPatches > 0 && matCand.numPatches <= maxPatchesCap) validPool.push_back(matCand);
        if (tmplCand.isValid && tmplCand.numPatches > 0 && tmplCand.numPatches <= maxPatchesCap) validPool.push_back(tmplCand);

        if (validPool.empty()) {
            m_bestCandidate = mergedCand.numPatches > 0 ? mergedCand
                            : (matCand.numPatches > 0 ? matCand : (cfCand.numPatches > 0 ? cfCand : tmplCand));
            return false;
        }

        const bool preferSingleQuad = (m_domain.numHoles() == 0 && m_domain.outer().size() == 4);
        auto computeQ = [this](const SplittingCandidate& c) -> T {
            std::vector<std::vector<patchCorner>> evs;
            c.multiPatch.topology().getEVs(evs, false);
            int nEV = static_cast<int>(evs.size());
            T angPen = (c.maxCornerAngleDeg > T(145.0)) ? T(0.1) * (c.maxCornerAngleDeg - T(145.0)) : T(0);
            T maxJrat = T(1);
            for (size_t p = 0; p < c.multiPatch.nPatches(); ++p) {
                T md = 0, mxd = 0, ma = 0, en = 0;
                internal_splitter::evalPatchJacobianAndWinslow(c.multiPatch.patch(p), 15, md, mxd, ma, en);
                if (md > T(1e-12) && mxd > md) maxJrat = std::max(maxJrat, mxd / md);
                else if (mxd < -T(1e-12) && md < mxd) maxJrat = std::max(maxJrat, (-md) / (-mxd));
            }
            T jratPen = (maxJrat > T(50)) ? T(3.0) * std::log(maxJrat / T(50)) : T(0);
            return m_weightPatches * c.numPatches
                 + m_weightDistortion * c.distortionEnergy
                 + T(0.25) * nEV
                 + angPen
                 + jratPen;
        };

        std::sort(validPool.begin(), validPool.end(),
                  [&](const SplittingCandidate& a, const SplittingCandidate& b) {
                      if (preferSingleQuad && (a.numPatches == 1) != (b.numPatches == 1))
                          return a.numPatches == 1;
                      return computeQ(a) < computeQ(b);
                  });

        m_bestCandidate = validPool.front();

        const int poolSize = static_cast<int>(m_options.getInt("CandidatePoolSize"));
        if (poolSize > 0 && m_hasDomain && !m_hasInputMp && m_candidatePool.size() > 1) {
            const auto tPoolStart = std::chrono::steady_clock::now();
            const T wP     = static_cast<T>(m_options.getReal("LayoutScorePatchW"));
            const T wAng   = static_cast<T>(m_options.getReal("LayoutScoreAngleW"));
            const T wThin  = static_cast<T>(m_options.getReal("LayoutScoreThinW"));
            const T wGrade = static_cast<T>(m_options.getReal("LayoutScoreGradeW"));
            const T wJac   = static_cast<T>(m_options.getReal("LayoutScoreJacW"));
            const double fullCollapseSec = static_cast<double>(m_options.getReal("PolychordCollapseMaxSeconds"));
            const double altCollapseSec  = static_cast<double>(m_options.getReal("CandidatePoolCollapseSeconds"));
            const double poolMaxSec      = static_cast<double>(m_options.getReal("CandidatePoolMaxSeconds"));

            const T domMinAng = getDomainMinCornerAngleDeg();
            const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
            const T effMinAng = (m_domain.numHoles() > 0)
                              ? std::min(minAngTol, std::max(T(4.0), minAngTol - T(4.0)))
                              : std::min(minAngTol, std::max(T(4.0), minAngTol - T(3.5)));
            const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
            const T effMaxAng = std::max(maxAngTol, T(164.9));

            // 1. Baseline first (with full collapse budget)
            gsMultiPatch<T> baseMp(m_bestCandidate.multiPatch);
            ensureExactBoundaryConformity(baseMp);
            lightPostProcess(baseMp, fullCollapseSec);
            baseMp.computeTopology(T(1e-4), false, false);
            const T S0 = internal_splitter::evalLayoutScore(baseMp, wP, wAng, wThin, wGrade, wJac);
            const int baseDupPairs = internal_splitter::countDupInterfacePairs(baseMp);

            // 2. Dedupe & rank alternatives by raw layout score
            auto keyOf = [](const SplittingCandidate& c) {
                return std::make_tuple(
                    c.numPatches,
                    static_cast<long long>(std::llround(c.minJacobianDet * T(1e9))),
                    static_cast<long long>(std::llround(c.minCornerAngleDeg * T(1e3))),
                    static_cast<long long>(std::llround(c.maxCornerAngleDeg * T(1e3))));
            };
            std::set<std::tuple<int, long long, long long, long long>> seenKeys;
            seenKeys.insert(keyOf(m_bestCandidate));

            std::vector<std::pair<T, size_t>> ranked;
            for (size_t idx = 0; idx < m_candidatePool.size(); ++idx) {
                const auto& c = m_candidatePool[idx];
                if (!c.isValid || c.numPatches <= 0 || c.numPatches > maxPatchesCap) continue;
                if (!seenKeys.insert(keyOf(c)).second) continue;
                gsMultiPatch<T> tmp(c.multiPatch);
                tmp.computeTopology(T(1e-4), false, false);
                T rawS = internal_splitter::evalLayoutScore(tmp, wP, wAng, wThin, wGrade, wJac);
                ranked.emplace_back(rawS, idx);
            }
            std::sort(ranked.begin(), ranked.end(),
                      [](const std::pair<T, size_t>& a, const std::pair<T, size_t>& b) {
                          return a.first < b.first;
                      });
            const size_t nTry = std::min<size_t>(static_cast<size_t>(poolSize), ranked.size());

            // 3. Evaluate top alternatives within poolMaxSec
            gsMultiPatch<T> bestMp(baseMp);
            T bestS = S0;
            std::string bestMethod = m_bestCandidate.methodUsed;
            bool altWon = false;
            int nEval = 0;
            const bool smallHoleFree = (m_domain.numHoles() == 0 && baseMp.nPatches() <= 10);

            for (size_t ri = 0; ri < nTry; ++ri) {
                double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - tPoolStart).count();
                if (elapsed >= poolMaxSec) break;

                const T rawS = ranked[ri].first;
                const T refS = smallHoleFree ? S0 : bestS;
                const T maxRatio = smallHoleFree ? T(1.45) : T(1.22);
                if (rawS > maxRatio * refS) break; // ranked is sorted ascending by rawS
                const size_t idx = ranked[ri].second;
                const auto& altCand = m_candidatePool[idx];

                gsMultiPatch<T> altMp(altCand.multiPatch);
                ensureExactBoundaryConformity(altMp);
                const double remBudget = std::min(altCollapseSec, std::max(5.0, poolMaxSec - elapsed));
                lightPostProcess(altMp, remBudget);
                gsASG1LocalFitter<T>::unifyPatchOrientations(altMp);
                altMp.computeTopology(T(1e-4), false, false);
                ++nEval;

                bool ok = (altMp.nPatches() > 0 &&
                           2 * altMp.nInterfaces() + altMp.nBoundary() == 4 * altMp.nPatches());
                if (!ok) continue;

                T altS = internal_splitter::evalLayoutScore(altMp, wP, wAng, wThin, wGrade, wJac);
                T reqGain = altWon ? T(0.0) : T(1.0);
                if (altMp.nPatches() > bestMp.nPatches())
                    reqGain = std::max(reqGain, T(1.5) * static_cast<T>(altMp.nPatches() - bestMp.nPatches()));
                if (altS >= bestS - reqGain) continue;

                if (baseDupPairs == 0 && internal_splitter::countDupInterfacePairs(altMp) > 0)
                    continue;
                for (size_t p = 0; p < altMp.nPatches(); ++p) {
                    if (!internal_splitter::isPatchDetSingleSign(altMp.patch(p), 21, T(1e-7)) ||
                        internal_splitter::evalPatchMinDetDense(altMp.patch(p), 49) <= T(1e-8)) {
                        ok = false;
                        break;
                    }
                }
                std::string vErr;
                if (ok && !validateMultiPatch(m_domain, altMp, T(1e-4), &vErr, effMinAng, effMaxAng))
                    ok = false;
                if (ok && m_degree >= 3) {
                    gsASG1LocalFitter<T> chkFit(altMp, 3, 1, 2);
                    chkFit.setMode(gsASG1LocalFitter<T>::FittingMode::Global);
                    chkFit.fit();
                    if (!chkFit.checkASG1(T(1e-4))) {
                        ok = false;
                    } else {
                        gsMultiPatch<T> fitRes = chkFit.result();
                        T fMinDet = std::numeric_limits<T>::max();
                        for (size_t p = 0; p < fitRes.nPatches(); ++p)
                            fMinDet = std::min(fMinDet, internal_splitter::evalPatchMinDetDense(fitRes.patch(p), 25));
                        if (fMinDet <= T(1e-8)) {
                            internal_splitter::untangleASG1FreeInteriorCoefs(fitRes, T(1e-6));
                            fMinDet = std::numeric_limits<T>::max();
                            for (size_t p = 0; p < fitRes.nPatches(); ++p)
                                fMinDet = std::min(fMinDet, internal_splitter::evalPatchMinDetDense(fitRes.patch(p), 25));
                        }
                        if (fMinDet <= T(1e-8))
                            ok = false;
                    }
                }

                if (ok) {
                    bestS = altS;
                    bestMp = give(altMp);
                    bestMethod = altCand.methodUsed + "+Pool";
                    altWon = true;
                }
            }

            // 4. Commit winner
            m_bestCandidate.multiPatch = give(bestMp);
            m_bestCandidate.numPatches = static_cast<int>(m_bestCandidate.multiPatch.nPatches());
            m_bestCandidate.distortionEnergy = evaluateDistortionEnergy(
                m_bestCandidate.multiPatch,
                &m_bestCandidate.minJacobianDet,
                &m_bestCandidate.minCornerAngleDeg,
                &m_bestCandidate.maxCornerAngleDeg);
            m_bestCandidate.methodUsed = bestMethod;
            m_bestCandidate.isValid = true;
            m_poolCollapsed = true;
            (void)S0;
            (void)nEval;
        }
    }

    if (!m_poolCollapsed && m_bestCandidate.multiPatch.nPatches() > 0) {
        ensureExactBoundaryConformity(m_bestCandidate.multiPatch);
    }

    return m_bestCandidate.isValid;
}

// ============================================================================
// Optimization & Quality Evaluation (Winslow Barrier Functional)
// ============================================================================

template <class T>
T gsPatchSplitter<T>::evaluateDistortionEnergy(const gsMultiPatch<T>& mp, T* minDetOut,
                                               T* minAngleOut, T* maxAngleOut) const
{
    if (mp.nPatches() == 0) {
        if (minDetOut) *minDetOut = T(0);
        if (minAngleOut) *minAngleOut = T(0);
        if (maxAngleOut) *maxAngleOut = T(180);
        return T(1e30);
    }

    T totalEnergy = 0.0;
    T globalMinAbsDet = std::numeric_limits<T>::max();
    T globalMinAng = T(360);
    T globalMaxAng = T(0);
    bool allSingleSign = true;

    for (size_t p = 0; p < mp.nPatches(); ++p) {
        T pMinDet = 0, pMaxDet = 0, pMinAbs = 0, pEnergy = 0;
        internal_splitter::evalPatchJacobianAndWinslow(mp.patch(p), 17, pMinDet, pMaxDet, pMinAbs, pEnergy);

        bool pSingleSign = (pMinDet > T(1e-10)) || (pMaxDet < -T(1e-10));
        if (!pSingleSign) {
            allSingleSign = false;
            pEnergy += T(1e6);
        }
        if (pMinAbs < globalMinAbsDet) globalMinAbsDet = pMinAbs;

        T angs[4], pMinA = 0, pMaxA = 180;
        bool degen = false;
        internal_splitter::evalPatchCornerAnglesDeg(mp.patch(p), angs, pMinA, pMaxA, degen);
        globalMinAng = std::min(globalMinAng, pMinA);
        globalMaxAng = std::max(globalMaxAng, pMaxA);

        T angPen = T(0);
        for (int k = 0; k < 4; ++k) {
            T a = angs[k];
            if (a < T(35))  angPen += ((T(35) - a) / T(10)) * ((T(35) - a) / T(10));
            if (a > T(140)) angPen += ((a - T(140)) / T(10)) * ((a - T(140)) / T(10));
        }
        if (degen) angPen += T(1e4);

        totalEnergy += pEnergy + T(5.0) * angPen;
    }

    if (minDetOut) *minDetOut = allSingleSign ? globalMinAbsDet : -globalMinAbsDet;
    if (minAngleOut) *minAngleOut = globalMinAng;
    if (maxAngleOut) *maxAngleOut = globalMaxAng;
    return totalEnergy;
}

template <class T>
bool gsPatchSplitter<T>::optimizeWinslowBarrier(gsMultiPatch<T>& mp, T minDetThreshold) const
{
    if (mp.nPatches() == 0) return false;

    bool allOk = true;
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        auto* tp = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(p));
        if (!tp) continue;

        T minDet = 0, maxDet = 0, minAbs = 0, curEnergy = 0;
        internal_splitter::evalPatchJacobianAndWinslow(*tp, 21, minDet, maxDet, minAbs, curEnergy);

        // If patch is uniformly negative everywhere, flip parameter orientation without altering geometry
        if (maxDet < -minDetThreshold) {
            internal_splitter::safeReverseTensorBSpline(*tp, 0);
            internal_splitter::evalPatchJacobianAndWinslow(*tp, 21, minDet, maxDet, minAbs, curEnergy);
        }

        const int n_u = tp->basis().size(0);
        const int n_v = tp->basis().size(1);
        gsMatrix<T>& coefs = tp->coefs();
        bool valid = (minDet > minDetThreshold) || (maxDet < -minDetThreshold);
        if (n_u <= 2 || n_v <= 2) {
            if (!valid) allOk = false;
            continue;
        }
        // Skip expensive BB optimization on patches that are already injective and near-isometric
        if (valid && minDet > minDetThreshold && curEnergy <= T(2.45)) {
            continue;
        }

        const int Mopt = std::max(21, std::min(96, std::max(n_u, n_v) + 4));
        internal_splitter::TensorGridEval1D<T> tgOpt;
        if (!tgOpt.init(*tp, Mopt)) {
            if (!valid) allOk = false;
            continue;
        }

        const gsMatrix<T> origCoefs = coefs;
        gsMatrix<T> harmCoefs;
        internal_splitter::computeHarmonicInteriorCoefs(*tp, harmCoefs);

        // Build corner-bilinear interior net for emergency recovery
        gsMatrix<T> bilCoefs = origCoefs;
        {
            gsPoint2D<T> P00(origCoefs(0, 0), origCoefs(0, 1));
            gsPoint2D<T> P10(origCoefs(n_u - 1, 0), origCoefs(n_u - 1, 1));
            gsPoint2D<T> P01(origCoefs((n_v - 1) * n_u, 0), origCoefs((n_v - 1) * n_u, 1));
            gsPoint2D<T> P11(origCoefs(n_u - 1 + (n_v - 1) * n_u, 0), origCoefs(n_u - 1 + (n_v - 1) * n_u, 1));
            gsMatrix<T> gr_u = tp->basis().knots(0).greville();
            gsMatrix<T> gr_v = tp->basis().knots(1).greville();
            for (int j = 1; j < n_v - 1; ++j) {
                T eta = gr_v(0, j);
                for (int i = 1; i < n_u - 1; ++i) {
                    T xi = gr_u(0, i);
                    int idx = i + j * n_u;
                    bilCoefs(idx, 0) = (1 - xi) * (1 - eta) * P00.x + xi * (1 - eta) * P10.x +
                                       (1 - xi) * eta * P01.x + xi * eta * P11.x;
                    bilCoefs(idx, 1) = (1 - xi) * (1 - eta) * P00.y + xi * (1 - eta) * P10.y +
                                       (1 - xi) * eta * P01.y + xi * eta * P11.y;
                }
            }
        }

        // Fast candidate selection on Mopt x Mopt: origCoefs vs Greville-Harmonic blends (and bilinear recovery if still folded)
        gsMatrix<T> bestCoefs = origCoefs, Cx, Cy;
        tgOpt.coefsToMatrices(origCoefs, Cx, Cy);
        T bestMin = 0, bestMax = 0, bestAbs = 0, bestEn = 0;
        tgOpt.evalWinslow(Cx, Cy, bestMin, bestMax, bestAbs, bestEn);
        bool bestValid = (bestMin > minDetThreshold);

        auto tryBlend = [&](const gsMatrix<T>& A, const gsMatrix<T>& B, T alpha) {
            gsMatrix<T> cand = (T(1) - alpha) * A + alpha * B;
            tgOpt.coefsToMatrices(cand, Cx, Cy);
            T md = 0, mxd = 0, ma = 0, en = 0;
            tgOpt.evalWinslow(Cx, Cy, md, mxd, ma, en);
            bool cValid = (md > minDetThreshold);
            if ((!bestValid && cValid) ||
                (!bestValid && !cValid && md > bestMin + T(1e-12)) ||
                (bestValid && cValid && en < bestEn)) {
                bestValid = cValid;
                bestMin = md;
                bestMax = mxd;
                bestEn = en;
                bestCoefs = std::move(cand);
            }
        };

        for (T alpha : {T(0.4), T(0.75), T(1.0)})
            tryBlend(origCoefs, harmCoefs, alpha);
        if (!bestValid) {
            for (T beta : {T(0.35), T(0.7), T(1.0)})
                tryBlend(harmCoefs, bilCoefs, beta);
        }

        // Analytic-gradient Barzilai-Borwein + Armijo line-search minimizing regularized Winslow energy
        const T tikW = (std::max(n_u, n_v) > 20) ? T(1e-5) : T(0);
        auto evalWinObjOnly = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& mdOut, T& mxOut) -> void {
            tgOpt.coefsToMatrices(x, Cx, Cy);
            tgOpt.evalRegularizedWinslowObjOnly(Cx, Cy, epsVal, objOut, mdOut, mxOut);
            if (tikW > T(0)) {
                T sumSq = T(0);
                for (int j = 1; j < n_v - 1; ++j) {
                    for (int i = 1; i < n_u - 1; ++i) {
                        int idx = i + j * n_u;
                        T dx = x(idx, 0) - harmCoefs(idx, 0);
                        T dy = x(idx, 1) - harmCoefs(idx, 1);
                        sumSq += dx * dx + dy * dy;
                    }
                }
                objOut += tikW * sumSq;
            }
        };
        auto evalWinObjGrad = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& mdOut, T& mxOut, gsMatrix<T>& gOut) -> void {
            tgOpt.coefsToMatrices(x, Cx, Cy);
            tgOpt.evalRegularizedWinslowAndGrad(Cx, Cy, epsVal, objOut, mdOut, mxOut, gOut);
            if (tikW > T(0)) {
                T sumSq = T(0);
                for (int j = 1; j < n_v - 1; ++j) {
                    for (int i = 1; i < n_u - 1; ++i) {
                        int idx = i + j * n_u;
                        T dx = x(idx, 0) - harmCoefs(idx, 0);
                        T dy = x(idx, 1) - harmCoefs(idx, 1);
                        sumSq += dx * dx + dy * dy;
                        gOut(idx, 0) += T(2) * tikW * dx;
                        gOut(idx, 1) += T(2) * tikW * dy;
                    }
                }
                objOut += tikW * sumSq;
            }
        };

        T curMin = bestMin, curMax = bestMax;
        T eps = bestValid
            ? std::max(T(1e-7), T(1e-4) * std::max(T(0), curMax))
            : std::max(T(1.2) * std::max(T(0), -curMin), T(0.03) * std::max(std::abs(curMax), T(1e-6)));

        gsMatrix<T> xCur = bestCoefs, gCur, xPrev, gPrev;
        T objCur = 0;
        evalWinObjGrad(xCur, eps, objCur, curMin, curMax, gCur);

        // Estimate characteristic patch scale for safe initial step normalization
        T bboxDiag = std::hypot(origCoefs.col(0).maxCoeff() - origCoefs.col(0).minCoeff(),
                                origCoefs.col(1).maxCoeff() - origCoefs.col(1).minCoeff());
        const T maxStepDisp = std::max(T(1e-5), T(0.15) * bboxDiag / std::max(T(2), static_cast<T>(std::max(n_u, n_v))));
        const int maxIters = bestValid ? 8 : 24;
        bool hasPrev = false;

        for (int it = 0; it < maxIters; ++it) {
            T gNorm = gCur.norm();
            if (gNorm <= T(1e-12)) break;

            T stepScale = maxStepDisp / std::max(T(1e-14), gCur.cwiseAbs().maxCoeff());
            if (hasPrev) {
                gsMatrix<T> sDiff = xCur - xPrev;
                gsMatrix<T> yDiff = gCur - gPrev;
                T yy = (yDiff.array() * yDiff.array()).sum();
                T sy = (sDiff.array() * yDiff.array()).sum();
                if (yy > T(1e-24) && sy > T(1e-24)) {
                    T bbStep = sy / yy;
                    T bbDisp = bbStep * gCur.cwiseAbs().maxCoeff();
                    if (bbDisp > maxStepDisp)
                        bbStep = stepScale;
                    stepScale = std::max(T(1e-4) * stepScale, bbStep);
                }
            }

            T slope = -(gCur.array() * gCur.array()).sum();
            bool accepted = false;
            gsMatrix<T> xNext;
            T objNext = 0, mdNext = 0, mxdNext = 0;

            T alpha = stepScale;
            for (int ls = 0; ls < 7; ++ls) {
                xNext = xCur - alpha * gCur;
                evalWinObjOnly(xNext, eps, objNext, mdNext, mxdNext);
                bool okBarrier = (!bestValid) || (mdNext > minDetThreshold);
                if (okBarrier && objNext <= objCur + T(1e-4) * alpha * slope) {
                    accepted = true;
                    break;
                }
                alpha *= T(0.5);
            }
            if (!accepted) break;

            xPrev = std::move(xCur);
            gPrev = std::move(gCur);
            xCur = std::move(xNext);
            curMin = mdNext;
            curMax = mxdNext;
            objCur = objNext;
            hasPrev = true;

            if (curMin > minDetThreshold) {
                bestCoefs = xCur;
                if (!bestValid) {
                    bestValid = true;
                    eps = std::max(T(1e-7), T(1e-4) * std::max(T(0), curMax));
                    hasPrev = false;
                }
            } else if (!bestValid) {
                if (curMin > bestMin + T(1e-12)) {
                    bestMin = curMin;
                    bestCoefs = xCur;
                }
                T newEps = std::max(T(1.1) * std::max(T(0), -curMin), T(0.25) * eps);
                if (newEps < T(0.7) * eps) {
                    eps = newEps;
                    hasPrev = false;
                }
            }
            if (it + 1 < maxIters)
                evalWinObjGrad(xCur, eps, objCur, curMin, curMax, gCur);
        }

        // Certify on 21x21; keep optimized coefs if valid (or if orig wasn't valid and we improved minDet)
        coefs = bestCoefs;
        internal_splitter::evalPatchJacobianAndWinslow(*tp, 21, minDet, maxDet, minAbs, curEnergy);
        valid = (minDet > minDetThreshold) || (maxDet < -minDetThreshold);
        if (!valid) {
            // Fall back to origCoefs only if orig was actually better on 21x21
            tp->setCoefs(origCoefs);
            T oMin = 0, oMax = 0, oAbs = 0, oEn = 0;
            internal_splitter::evalPatchJacobianAndWinslow(*tp, 21, oMin, oMax, oAbs, oEn);
            bool oValid = (oMin > minDetThreshold) || (oMax < -minDetThreshold);
            if (!oValid && minDet > oMin) {
                tp->setCoefs(bestCoefs);
            } else {
                valid = oValid;
            }
        }

        if (!valid) allOk = false;
    }

    mp.computeTopology(T(1e-5));
    return allOk;
}

template <class T>
bool gsPatchSplitter<T>::optimizeCoupledInterfacesAndInteriors(
    gsMultiPatch<T>& mp,
    T minDetThreshold,
    int maxIters,
    bool slideBoundarySplits,
    bool fullBoundaryPolish) const
{
    using namespace internal_splitter;
    const int nP = static_cast<int>(mp.nPatches());
    if (nP < 2) return optimizeWinslowBarrier(mp, minDetThreshold);

    gsMultiPatch<T> origMp(mp);
    gsASG1LocalFitter<T>::unifyPatchOrientations(mp);
    harmonizeMultiPatchKnots(mp);
    mp.computeTopology(T(1e-4), false, false);

    // Collect TensorBSpline pointers and dimensions
    std::vector<gsTensorBSpline<2, T>*> tbs(nP, nullptr);
    std::vector<int> nu(nP, 0), nv(nP, 0), pOff(nP + 1, 0);
    for (int p = 0; p < nP; ++p) {
        tbs[p] = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(p));
        if (!tbs[p]) { mp = give(origMp); return false; }
        nu[p] = tbs[p]->basis().size(0);
        nv[p] = tbs[p]->basis().size(1);
        pOff[p + 1] = pOff[p] + nu[p] * nv[p];
    }
    const int totalLocal = pOff[nP];
    if (totalLocal == 0) { mp = give(origMp); return false; }

    // Helper: local CP index along side s (west=0, east=1, south=2, north=3) at slot k
    auto sideCount = [&](int p, int s) -> int { return (s < 2) ? nv[p] : nu[p]; };
    auto sideCP = [&](int p, int s, int k) -> int {
        if (s == 0) return pOff[p] + 0 + k * nu[p];
        if (s == 1) return pOff[p] + (nu[p] - 1) + k * nu[p];
        if (s == 2) return pOff[p] + k + 0 * nu[p];
        return pOff[p] + k + (nv[p] - 1) * nu[p];
    };
    auto cpPos = [&](int localIdx) -> gsPoint2D<T> {
        int p = static_cast<int>(std::upper_bound(pOff.begin(), pOff.end(), localIdx) - pOff.begin()) - 1;
        int loc = localIdx - pOff[p];
        return gsPoint2D<T>(tbs[p]->coefs()(loc, 0), tbs[p]->coefs()(loc, 1));
    };

    // Union-Find linking shared interface CPs across patches for exact C0 conformity
    std::vector<int> uf(totalLocal);
    for (int i = 0; i < totalLocal; ++i) uf[i] = i;
    std::function<int(int)> ufFind = [&](int x) -> int {
        return (uf[x] == x) ? x : (uf[x] = ufFind(uf[x]));
    };
    auto ufUnion = [&](int a, int b) {
        a = ufFind(a); b = ufFind(b);
        if (a != b) uf[b] = a;
    };

    std::vector<std::vector<int>> ifcChains; // ordered global local-rep indices along each interface
    for (auto it = mp.iBegin(); it != mp.iEnd(); ++it) {
        const auto& ps1 = it->first();
        const auto& ps2 = it->second();
        int p1 = static_cast<int>(ps1.patch), s1 = ps1.side().m_index - 1;
        int p2 = static_cast<int>(ps2.patch), s2 = ps2.side().m_index - 1;
        int n1 = sideCount(p1, s1), n2 = sideCount(p2, s2);
        if (n1 != n2 || n1 < 2) continue;
        gsPoint2D<T> a0 = cpPos(sideCP(p1, s1, 0)), a1 = cpPos(sideCP(p1, s1, n1 - 1));
        gsPoint2D<T> b0 = cpPos(sideCP(p2, s2, 0)), b1 = cpPos(sideCP(p2, s2, n2 - 1));
        bool flipped = (a0.dist(b1) + a1.dist(b0)) < (a0.dist(b0) + a1.dist(b1));
        if ((flipped ? (a0.dist(b1) + a1.dist(b0)) : (a0.dist(b0) + a1.dist(b1))) > T(1e-3))
            continue;
        std::vector<int> chain(n1);
        for (int k = 0; k < n1; ++k) {
            int idx1 = sideCP(p1, s1, k);
            int idx2 = sideCP(p2, s2, flipped ? (n1 - 1 - k) : k);
            ufUnion(idx1, idx2);
            chain[k] = idx1;
        }
        ifcChains.push_back(std::move(chain));
    }

    // Compact global DOF ids and mark all domain-boundary CPs as fixed
    std::vector<int> rootToDof(totalLocal, -1);
    int nDof = 0;
    for (int i = 0; i < totalLocal; ++i) {
        int r = ufFind(i);
        if (rootToDof[r] < 0) rootToDof[r] = nDof++;
    }
    std::vector<int> localToDof(totalLocal);
    std::vector<bool> dofFixed(nDof, false);
    gsMatrix<T> xDof(nDof, 2);
    xDof.setZero();
    std::vector<int> dofCount(nDof, 0);
    for (int p = 0; p < nP; ++p) {
        const auto& cf = tbs[p]->coefs();
        for (int loc = 0; loc < nu[p] * nv[p]; ++loc) {
            int d = rootToDof[ufFind(pOff[p] + loc)];
            localToDof[pOff[p] + loc] = d;
            xDof(d, 0) += cf(loc, 0);
            xDof(d, 1) += cf(loc, 1);
            ++dofCount[d];
        }
        for (int s = 0; s < 4; ++s) {
            boxSide bs = static_cast<boxSide>(s + 1);
            if (!mp.isInterface(patchSide(p, bs))) {
                int ns = sideCount(p, s);
                for (int k = 0; k < ns; ++k)
                    dofFixed[localToDof[sideCP(p, s, k)]] = true;
            }
        }
    }
    for (int d = 0; d < nDof; ++d) {
        if (dofCount[d] > 0) { xDof(d, 0) /= dofCount[d]; xDof(d, 1) /= dofCount[d]; }
    }

    // Convert interface chains into global DOF id sequences for smoothness regularization
    std::vector<std::vector<int>> ifcDofChains;
    ifcDofChains.reserve(ifcChains.size());
    for (const auto& ch : ifcChains) {
        std::vector<int> dch(ch.size());
        for (size_t k = 0; k < ch.size(); ++k) dch[k] = localToDof[ch[k]];
        ifcDofChains.push_back(std::move(dch));
    }

    // Precompute 1D evaluation matrices and initial patch area targets (prevents scale-collapse!)
    std::vector<TensorGridEval1D<T>> tgs(nP);
    std::vector<T> patchAreaRef(nP, T(1));
    T sumPosArea = T(0);
    int nPosArea = 0;
    for (int p = 0; p < nP; ++p) {
        int Mopt = std::max(17, std::min(33, std::max(nu[p], nv[p]) + 4));
        if (!tgs[p].init(*tbs[p], Mopt)) { mp = give(origMp); return false; }
        T pMn = 0, pMx = 0, pMa = 0, pEn = 0;
        evalPatchJacobianAndWinslow(*tbs[p], 13, pMn, pMx, pMa, pEn);
        patchAreaRef[p] = std::max(pMa, T(0));
        if (pMa > T(1e-12)) { sumPosArea += pMa; ++nPosArea; }
    }
    const T meanPatchArea = (nPosArea > 0) ? (sumPosArea / static_cast<T>(nPosArea)) : T(1);
    const T minTargetArea = std::max(T(1e-8), T(0.20) * meanPatchArea);
    for (int p = 0; p < nP; ++p)
        patchAreaRef[p] = std::max(patchAreaRef[p], minTargetArea);

    // Neighbor-equalized log-space area grading (reduces extreme inter-patch Jacobian jumps for MG)
    std::vector<std::vector<int>> pAdj(nP);
    for (auto it = mp.iBegin(); it != mp.iEnd(); ++it) {
        int p1 = static_cast<int>(it->first().patch);
        int p2 = static_cast<int>(it->second().patch);
        if (p1 >= 0 && p1 < nP && p2 >= 0 && p2 < nP && p1 != p2) {
            pAdj[p1].push_back(p2);
            pAdj[p2].push_back(p1);
        }
    }
    for (int pass = 0; pass < 2; ++pass) {
        std::vector<T> nextRef = patchAreaRef;
        for (int p = 0; p < nP; ++p) {
            if (pAdj[p].empty()) continue;
            T sumLog = T(0);
            for (int nb : pAdj[p])
                sumLog += std::log(std::max(patchAreaRef[nb], T(1e-12)));
            T meanNbrLog = sumLog / static_cast<T>(pAdj[p].size());
            nextRef[p] = std::exp(T(0.65) * std::log(std::max(patchAreaRef[p], T(1e-12))) + T(0.35) * meanNbrLog);
        }
        patchAreaRef = std::move(nextRef);
    }

    // Precompute initial chord lengths squared per interface chain for scale-invariant fairness
    std::vector<T> ifcChordSq(ifcDofChains.size(), T(1));
    for (size_t ci = 0; ci < ifcDofChains.size(); ++ci) {
        const auto& ch = ifcDofChains[ci];
        if (ch.size() >= 2) {
            T dx = xDof(ch.back(), 0) - xDof(ch.front(), 0);
            T dy = xDof(ch.back(), 1) - xDof(ch.front(), 1);
            ifcChordSq[ci] = std::max(dx * dx + dy * dy, T(1e-12));
        }
    }

    auto scatterToPatches = [&](const gsMatrix<T>& x) {
        for (int p = 0; p < nP; ++p) {
            gsMatrix<T>& cf = tbs[p]->coefs();
            for (int loc = 0; loc < nu[p] * nv[p]; ++loc) {
                int d = localToDof[pOff[p] + loc];
                cf(loc, 0) = x(d, 0);
                cf(loc, 1) = x(d, 1);
            }
        }
    };

    gsMultiPatch<T> baseMp(mp);
    auto denseMinOf = [](const gsMultiPatch<T>& m) -> T {
        T gMin = std::numeric_limits<T>::max();
        for (size_t p = 0; p < m.nPatches(); ++p)
            gMin = std::min(gMin, evalPatchMinDetDense(m.patch(p), 49));
        return gMin;
    };
    auto angleBoundsOf = [](const gsMultiPatch<T>& m, T& minA, T& maxA) {
        minA = T(180); maxA = T(0);
        for (size_t p = 0; p < m.nPatches(); ++p) {
            T angs[4], mn = 0, mx = 180; bool deg = false;
            evalPatchCornerAnglesDeg(m.patch(p), angs, mn, mx, deg);
            if (deg) { minA = T(0); maxA = T(180); return; }
            minA = std::min(minA, mn);
            maxA = std::max(maxA, mx);
        }
    };
    const T dOrig = denseMinOf(origMp);
    T oMinA = T(180), oMaxA = T(0);
    if (dOrig > minDetThreshold)
        angleBoundsOf(origMp, oMinA, oMaxA);

    for (int attempt = 0; attempt < 2; ++attempt) {
        if (attempt == 1) {
            mp = give(baseMp);
            for (int p = 0; p < nP; ++p)
                tbs[p] = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(p));
        }

    const T lamArea  = T(0.35);
    const T lamBend  = (attempt == 0) ? T(0.24) : T(0.05);
    const T lamOrtho = (attempt == 0) ? T(0.14) : T(0.22);
    gsMatrix<T> Cx, Cy, pGrad, pCoefs;
    auto evalGlobalObjOnly = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& gMinDet, T& gMaxDet) {
        objOut = T(0);
        gMinDet = std::numeric_limits<T>::max();
        gMaxDet = -std::numeric_limits<T>::max();

        for (int p = 0; p < nP; ++p) {
            const int sz = nu[p] * nv[p];
            pCoefs.resize(sz, 2);
            for (int loc = 0; loc < sz; ++loc) {
                int d = localToDof[pOff[p] + loc];
                pCoefs(loc, 0) = x(d, 0);
                pCoefs(loc, 1) = x(d, 1);
            }
            tgs[p].coefsToMatrices(pCoefs, Cx, Cy);
            T pObj = 0, pMn = 0, pMx = 0;
            tgs[p].evalRegularizedWinslowObjOnly(Cx, Cy, epsVal, pObj, pMn, pMx, patchAreaRef[p], lamArea, lamOrtho);
            objOut += pObj;
            if (pMn < gMinDet) gMinDet = pMn;
            if (pMx > gMaxDet) gMaxDet = pMx;
        }

        for (size_t ci = 0; ci < ifcDofChains.size(); ++ci) {
            const auto& ch = ifcDofChains[ci];
            const int nc = static_cast<int>(ch.size());
            if (nc < 3) continue;
            T wB = lamBend / (ifcChordSq[ci] * static_cast<T>(nc - 2));
            for (int k = 1; k + 1 < nc; ++k) {
                int dm = ch[k - 1], d0 = ch[k], dp = ch[k + 1];
                T rx = x(dm, 0) - T(2) * x(d0, 0) + x(dp, 0);
                T ry = x(dm, 1) - T(2) * x(d0, 1) + x(dp, 1);
                objOut += wB * (rx * rx + ry * ry);
            }
        }
    };
    auto evalGlobalObjGrad = [&](const gsMatrix<T>& x, T epsVal, T& objOut, T& gMinDet, T& gMaxDet, gsMatrix<T>& gOut) {
        objOut = T(0);
        gMinDet = std::numeric_limits<T>::max();
        gMaxDet = -std::numeric_limits<T>::max();
        gOut.setZero(nDof, 2);

        for (int p = 0; p < nP; ++p) {
            const int sz = nu[p] * nv[p];
            pCoefs.resize(sz, 2);
            for (int loc = 0; loc < sz; ++loc) {
                int d = localToDof[pOff[p] + loc];
                pCoefs(loc, 0) = x(d, 0);
                pCoefs(loc, 1) = x(d, 1);
            }
            tgs[p].coefsToMatrices(pCoefs, Cx, Cy);
            T pObj = 0, pMn = 0, pMx = 0;
            tgs[p].evalRegularizedWinslowAndGradAll(Cx, Cy, epsVal, pObj, pMn, pMx, pGrad, patchAreaRef[p], lamArea, lamOrtho);
            objOut += pObj;
            if (pMn < gMinDet) gMinDet = pMn;
            if (pMx > gMaxDet) gMaxDet = pMx;
            for (int loc = 0; loc < sz; ++loc) {
                int d = localToDof[pOff[p] + loc];
                if (!dofFixed[d]) {
                    gOut(d, 0) += pGrad(loc, 0);
                    gOut(d, 1) += pGrad(loc, 1);
                }
            }
        }

        // Scale-invariant discrete second-difference fairness regularizer along every curved interior interface
        for (size_t ci = 0; ci < ifcDofChains.size(); ++ci) {
            const auto& ch = ifcDofChains[ci];
            const int nc = static_cast<int>(ch.size());
            if (nc < 3) continue;
            T wB = lamBend / (ifcChordSq[ci] * static_cast<T>(nc - 2));
            for (int k = 1; k + 1 < nc; ++k) {
                int dm = ch[k - 1], d0 = ch[k], dp = ch[k + 1];
                T rx = x(dm, 0) - T(2) * x(d0, 0) + x(dp, 0);
                T ry = x(dm, 1) - T(2) * x(d0, 1) + x(dp, 1);
                objOut += wB * (rx * rx + ry * ry);
                if (!dofFixed[dm]) { gOut(dm, 0) += T(2) * wB * rx; gOut(dm, 1) += T(2) * wB * ry; }
                if (!dofFixed[d0]) { gOut(d0, 0) -= T(4) * wB * rx; gOut(d0, 1) -= T(4) * wB * ry; }
                if (!dofFixed[dp]) { gOut(dp, 0) += T(2) * wB * rx; gOut(dp, 1) += T(2) * wB * ry; }
            }
        }
    };

    T curObj = 0, curMin = 0, curMax = 0;
    gsMatrix<T> gCur, xPrev, gPrev;
    evalGlobalObjOnly(xDof, T(1e-6), curObj, curMin, curMax);

    bool initValid = (curMin > minDetThreshold);
    T eps = initValid
        ? std::max(T(1e-7), T(1e-4) * std::max(T(0), curMax))
        : std::max(T(1.2) * std::max(T(0), -curMin), T(0.03) * std::max(std::abs(curMax), T(1e-6)));
    evalGlobalObjGrad(xDof, eps, curObj, curMin, curMax, gCur);

    gsMatrix<T> xCur = xDof, bestX = xDof;
    bool bestValid = initValid;
    T bestMin = curMin, bestObj = curObj;

    T bboxDiag = std::hypot(xDof.col(0).maxCoeff() - xDof.col(0).minCoeff(),
                            xDof.col(1).maxCoeff() - xDof.col(1).minCoeff());
    const T maxDisp = std::max(T(1e-5), T(0.08) * bboxDiag / std::max(T(3), std::sqrt(static_cast<T>(nP))));
    bool hasPrev = false;

    for (int it = 0; it < maxIters; ++it) {
        T gMax = gCur.cwiseAbs().maxCoeff();
        if (gMax <= T(1e-12)) break;
        T stepScale = maxDisp / gMax;
        if (hasPrev) {
            gsMatrix<T> sDiff = xCur - xPrev;
            gsMatrix<T> yDiff = gCur - gPrev;
            T yy = (yDiff.array() * yDiff.array()).sum();
            T sy = (sDiff.array() * yDiff.array()).sum();
            if (yy > T(1e-24) && sy > T(1e-24)) {
                T bbStep = sy / yy;
                if (bbStep * gMax <= maxDisp)
                    stepScale = std::max(T(1e-4) * stepScale, bbStep);
            }
        }

        T slope = -(gCur.array() * gCur.array()).sum();
        bool accepted = false;
        gsMatrix<T> xNext, gNext;
        T objNext = 0, mdNext = 0, mxNext = 0;
        T alpha = stepScale;
        for (int ls = 0; ls < 7; ++ls) {
            xNext = xCur - alpha * gCur;
            evalGlobalObjOnly(xNext, eps, objNext, mdNext, mxNext);
            bool okBarrier = (!bestValid) || (mdNext > minDetThreshold);
            if (okBarrier && objNext <= curObj + T(1e-4) * alpha * slope) {
                accepted = true;
                break;
            }
            alpha *= T(0.5);
        }
        if (!accepted) break;
        evalGlobalObjGrad(xNext, eps, objNext, mdNext, mxNext, gNext);

        xPrev = std::move(xCur); gPrev = std::move(gCur);
        xCur = std::move(xNext); gCur = std::move(gNext);
        curObj = objNext; curMin = mdNext; curMax = mxNext;
        hasPrev = true;

        if (curMin > minDetThreshold) {
            if (!bestValid || curObj < bestObj) {
                bestX = xCur;
                bestObj = curObj;
                bestMin = curMin;
            }
            if (!bestValid) {
                bestValid = true;
                eps = std::max(T(1e-7), T(1e-4) * std::max(T(0), curMax));
                evalGlobalObjGrad(xCur, eps, curObj, curMin, curMax, gCur);
                hasPrev = false;
            }
        } else if (!bestValid) {
            if (curMin > bestMin + T(1e-12)) {
                bestMin = curMin;
                bestX = xCur;
            }
            T newEps = std::max(T(1.1) * std::max(T(0), -curMin), T(0.25) * eps);
            if (newEps < T(0.7) * eps) {
                eps = newEps;
                evalGlobalObjGrad(xCur, eps, curObj, curMin, curMax, gCur);
                hasPrev = false;
            }
        }
    }

    scatterToPatches(bestX);

    // Phase 1B: Exact CAD Boundary Split-Parameter Sliding (1D u_b along smooth CAD curves)
    // Slides smooth 2-patch (and 3/4-patch) boundary split points along the exact joined CAD B-spline via splitAt,
    // optimizing composite Winslow + layout + smooth-wall orthogonality objective, then re-polishes interiors.
    if (slideBoundarySplits && m_hasDomain && m_domain.numLoops() > 0 && bestValid) {
        const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * getDomainMinCornerAngleDeg());
        const T maxAngTol = std::max(static_cast<T>(m_options.getReal("MaxCornerAngleDeg")), T(164.2));
        auto extractSide = [&](const gsTensorBSpline<2, T>& tb, int sIdx) -> CurveSeg<T> {
            typename gsGeometry<T>::uPtr b = tb.boundary(static_cast<boxSide>(sIdx + 1));
            auto* bsp = dynamic_cast<gsBSpline<T>*>(b.get());
            return bsp ? CurveSeg<T>(*bsp) : CurveSeg<T>();
        };
        auto evalSlidePatchObj = [&](const gsTensorBSpline<2, T>& tb, const gsPoint2D<T>& vPt, bool isSmoothAtV) -> T {
            T mn = 0, mx = 0, ma = 0, en = 0;
            evalPatchJacobianAndWinslow(tb, 15, mn, mx, ma, en);
            T pen = evalSinglePatchLayoutPenalty(tb);
            T orthPen = T(0);
            if (isSmoothAtV) {
                T angs[4], mnA = 90, mxA = 90; bool dg = false;
                evalPatchCornerAnglesDeg(tb, angs, mnA, mxA, dg);
                const T uvC[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
                gsMatrix<T> rng = tb.parameterRange();
                gsMatrix<T> par(2, 1), val;
                for (int k = 0; k < 4; ++k) {
                    par(0, 0) = rng(0, 0) + uvC[k][0] * (rng(0, 1) - rng(0, 0));
                    par(1, 0) = rng(1, 0) + uvC[k][1] * (rng(1, 1) - rng(1, 0));
                    tb.eval_into(par, val);
                    if (std::hypot(val(0, 0) - vPt.x, val(1, 0) - vPt.y) < T(1e-3)) {
                        T th = angs[k];
                        if (th < T(55)) { T d = (T(55) - th) / T(25); orthPen += T(3.0) * d * d; }
                        if (th > T(125)) { T d = (th - T(125)) / T(25); orthPen += T(3.0) * d * d; }
                    }
                }
            }
            return T(0.25) * en + pen + orthPen;
        };
        bool anySlidGlobal = false;
        for (int sweep = 0; sweep < 2; ++sweep) {
            mp.computeTopology(T(1e-4), false, false);
            bool anySlid = false;
            struct SlideIfc { int p1, s1, p2, s2; T skew; };
            std::vector<SlideIfc> ifcList;
            for (auto it = mp.iBegin(); it != mp.iEnd(); ++it) {
                int p1 = static_cast<int>(it->first().patch), s1 = it->first().side().m_index - 1;
                int p2 = static_cast<int>(it->second().patch), s2 = it->second().side().m_index - 1;
                if (p1 == p2) continue;
                T a1[4], mn1 = 90, mx1 = 90, a2[4], mn2 = 90, mx2 = 90; bool d1 = false, d2 = false;
                evalPatchCornerAnglesDeg(mp.patch(p1), a1, mn1, mx1, d1);
                evalPatchCornerAnglesDeg(mp.patch(p2), a2, mn2, mx2, d2);
                T sk = std::max(std::max(T(90) - mn1, mx1 - T(90)), std::max(T(90) - mn2, mx2 - T(90)));
                ifcList.push_back({p1, s1, p2, s2, sk});
            }
            std::sort(ifcList.begin(), ifcList.end(), [](const SlideIfc& a, const SlideIfc& b) { return a.skew > b.skew; });

            int triedVerts = 0;
            for (const auto& item : ifcList) {
                if (triedVerts >= 32) break;
                if (item.skew < T(10.0)) continue;
                int p1 = item.p1, s1 = item.s1, p2 = item.p2, s2 = item.s2;
                auto* tb1 = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(p1));
                auto* tb2 = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(p2));
                if (!tb1 || !tb2) continue;

                // Transverse sides of p1 and p2 meeting at the endpoints of this shared interface
                int tr1[2] = {(s1 < 2) ? 2 : 0, (s1 < 2) ? 3 : 1};
                int tr2[2] = {(s2 < 2) ? 2 : 0, (s2 < 2) ? 3 : 1};

                for (int eEnd = 0; eEnd < 2 && triedVerts < 32; ++eEnd) {
                    int bS1 = tr1[eEnd];
                    if (mp.isInterface(patchSide(p1, static_cast<boxSide>(bS1 + 1)))) continue;
                    CurveSeg<T> segB1 = extractSide(*tb1, bS1);
                    CurveSeg<T> segIfc = extractSide(*tb1, s1);
                    if (!segB1.bsp || !segIfc.bsp) continue;
                    // Identify the corner vertex V shared by side s1 and boundary side bS1
                    gsPoint2D<T> V = (segB1.p0().dist(segIfc.p0()) < T(1e-4) || segB1.p0().dist(segIfc.p1()) < T(1e-4))
                                   ? segB1.p0() : segB1.p1();
                    // Find matching boundary side bS2 on p2 touching V
                    int bS2 = -1;
                    CurveSeg<T> segB2;
                    for (int c2 = 0; c2 < 2; ++c2) {
                        int candS2 = tr2[c2];
                        if (mp.isInterface(patchSide(p2, static_cast<boxSide>(candS2 + 1)))) continue;
                        CurveSeg<T> cs2 = extractSide(*tb2, candS2);
                        if (cs2.bsp && (cs2.p0().dist(V) < T(1e-4) || cs2.p1().dist(V) < T(1e-4))) {
                            bS2 = candS2; segB2 = cs2; break;
                        }
                    }
                    if (bS2 < 0) continue;

                    // Orient segB1 -> V -> segB2 continuously along the CAD boundary
                    CurveSeg<T> b1ToV = (segB1.p1().dist(V) < segB1.p0().dist(V)) ? segB1 : segB1.reversed();
                    CurveSeg<T> b2FromV = (segB2.p0().dist(V) < segB2.p1().dist(V)) ? segB2 : segB2.reversed();
                    gsPoint2D<T> tIn = evalCurveDeriv(*b1ToV.bsp, T(1));
                    gsPoint2D<T> tOut = evalCurveDeriv(*b2FromV.bsp, T(0));
                    T nIn = std::hypot(tIn.x, tIn.y), nOut = std::hypot(tOut.x, tOut.y);
                    if (nIn <= T(1e-12) || nOut <= T(1e-12)) continue;
                    // Only slide smooth split vertices (cos > 0.96 => collinear within ~16 deg, never sharp corners!)
                    if ((tIn.x * tOut.x + tIn.y * tOut.y) / (nIn * nOut) < T(0.96)) continue;

                    // Ensure ONLY p1 and p2 touch V (clean valence-2 boundary split vertex)
                    int incP = 0;
                    for (int q = 0; q < nP; ++q) {
                        const auto& qcf = mp.patch(q).coefs();
                        int qnu = dynamic_cast<const gsTensorBSpline<2, T>*>(&mp.patch(q))->basis().size(0);
                        int qnv = dynamic_cast<const gsTensorBSpline<2, T>*>(&mp.patch(q))->basis().size(1);
                        int cIdx[4] = {0, qnu - 1, qnu * qnv - 1, (qnv - 1) * qnu};
                        for (int ck : cIdx) {
                            if (std::hypot(qcf(ck, 0) - V.x, qcf(ck, 1) - V.y) < T(1e-4)) { ++incP; break; }
                        }
                    }
                    if (incP != 2) continue;

                    auto joinedPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{b1ToV, b2FromV}, m_degree);
                    if (!joinedPtr) continue;
                    CurveSeg<T> joinedArc(*joinedPtr);
                    T u0 = joinedArc.closestParam(V);
                    if (u0 < T(0.002) || u0 > T(0.998)) continue;
                    ++triedVerts;

                    // Measure current composite objective and local angle bounds on p1 + p2
                    T baseObj = evalSlidePatchObj(*tb1, V, true) + evalSlidePatchObj(*tb2, V, true);
                    T angB1[4], curMin1 = 90, curMax1 = 90, angB2[4], curMin2 = 90, curMax2 = 90;
                    bool dgB1 = false, dgB2 = false;
                    evalPatchCornerAnglesDeg(*tb1, angB1, curMin1, curMax1, dgB1);
                    evalPatchCornerAnglesDeg(*tb2, angB2, curMin2, curMax2, dgB2);
                    const T curPairMin = std::min(curMin1, curMin2);
                    const T curPairMax = std::max(curMax1, curMax2);
                    const T pairMinFloor = (curPairMin >= minAngTol) ? minAngTol : curPairMin;
                    const T pairMaxCeil  = (curPairMax <= maxAngTol) ? maxAngTol : curPairMax;

                    // Extract the remaining 3 untouched sides of p1 and p2
                    auto getOrientPatch = [&](const gsTensorBSpline<2, T>& tb, int ifcSide, int bndSide,
                                              CurveSeg<T>& outOppIfc, CurveSeg<T>& outOppBnd) {
                        int oppIfc = (ifcSide ^ 1);
                        int oppBnd = (bndSide ^ 1);
                        outOppIfc = extractSide(tb, oppIfc);
                        outOppBnd = extractSide(tb, oppBnd);
                    };
                    CurveSeg<T> p1OppIfc, p1OppBnd, p2OppIfc, p2OppBnd;
                    getOrientPatch(*tb1, s1, bS1, p1OppIfc, p1OppBnd);
                    getOrientPatch(*tb2, s2, bS2, p2OppIfc, p2OppBnd);
                    // Other endpoint W of the shared interface (opposite V)
                    gsPoint2D<T> W = (segIfc.p0().dist(V) < segIfc.p1().dist(V)) ? segIfc.p1() : segIfc.p0();
                    CurveSeg<T> ifcWtoV = (segIfc.p0().dist(W) < segIfc.p1().dist(W)) ? segIfc : segIfc.reversed();

                    std::vector<T> uTries;
                    for (T du : {T(-0.16), T(-0.08), T(-0.04), T(0.04), T(0.08), T(0.16)})
                        uTries.push_back(std::max(T(0.06), std::min(T(0.94), u0 + du)));
                    if (u0 < T(0.15)) {
                        uTries.push_back(T(0.18)); uTries.push_back(T(0.28)); uTries.push_back(T(0.38));
                    } else if (u0 > T(0.85)) {
                        uTries.push_back(T(0.82)); uTries.push_back(T(0.72)); uTries.push_back(T(0.62));
                    }

                    T bestSlideObj = baseObj;
                    std::unique_ptr<gsTensorBSpline<2, T>> bestP1, bestP2;
                    for (T uTry : uTries) {
                        if (std::abs(uTry - u0) < T(0.015)) continue;
                        auto spArc = joinedArc.splitAtParam(uTry);
                        T minSegLen = std::min(spArc.first.p0().dist(spArc.first.p1()),
                                               spArc.second.p0().dist(spArc.second.p1()));
                        if (minSegLen < T(0.010) * bboxDiag) continue;
                        spArc.first  = smoothMergedCADCurveSeg(spArc.first,  m_degree, T(5e-6));
                        spArc.second = smoothMergedCADCurveSeg(spArc.second, m_degree, T(5e-6));
                        gsPoint2D<T> Vnew = spArc.first.p1();

                        // Smoothly shift shared interface endpoint V -> Vnew using linear ramp of CPs (preserves curvature!)
                        gsBSpline<T> newIfcBsp(*ifcWtoV.bsp);
                        gsMatrix<T>& icf = newIfcBsp.coefs();
                        const int nic = icf.rows();
                        T dx = Vnew.x - V.x, dy = Vnew.y - V.y;
                        for (int k = 1; k < nic; ++k) {
                            T ramp = static_cast<T>(k) / static_cast<T>(nic - 1);
                            icf(k, 0) += ramp * dx;
                            icf(k, 1) += ramp * dy;
                        }
                        CurveSeg<T> newIfc(newIfcBsp); // W -> Vnew

                        // Rebuild p1 and p2 as conforming Coons patches from their 4 exact sides
                        auto buildRebuiltPatch = [&](const CurveSeg<T>& bSide, const CurveSeg<T>& oppIfc,
                                                     const CurveSeg<T>& oppBnd, const CurveSeg<T>& ifcSeg) -> std::unique_ptr<gsTensorBSpline<2, T>> {
                            CurveSeg<T> c0 = bSide;
                            gsPoint2D<T> cur = c0.p1();
                            auto pickNext = [&](const CurveSeg<T>& a, const CurveSeg<T>& b, const CurveSeg<T>& c,
                                                bool& uA, bool& uB, bool& uC, CurveSeg<T>& out) -> bool {
                                const CurveSeg<T>* arr[3] = {&a, &b, &c};
                                bool* used[3] = {&uA, &uB, &uC};
                                for (int k = 0; k < 3; ++k) {
                                    if (*used[k]) continue;
                                    if (arr[k]->p0().dist(cur) < T(1e-3)) { *used[k] = true; out = *arr[k]; cur = out.p1(); return true; }
                                    if (arr[k]->p1().dist(cur) < T(1e-3)) { *used[k] = true; out = arr[k]->reversed(); cur = out.p1(); return true; }
                                }
                                return false;
                            };
                            bool uA = false, uB = false, uC = false;
                            CurveSeg<T> c1, c2, c3;
                            if (!pickNext(ifcSeg, oppBnd, oppIfc, uA, uB, uC, c1) ||
                                !pickNext(ifcSeg, oppBnd, oppIfc, uA, uB, uC, c2) ||
                                !pickNext(ifcSeg, oppBnd, oppIfc, uA, uB, uC, c3) ||
                                cur.dist(c0.p0()) > T(1e-3))
                                return nullptr;
                            gsPoint2D<T> cc[4] = {c0.p0(), c1.p0(), c2.p0(), c3.p0()};
                            T ar2 = cross2(cc[0], cc[1], cc[2]) + cross2(cc[0], cc[2], cc[3]);
                            gsTensorBSpline<2, T>* raw = (ar2 >= T(0))
                                ? makeCoonsFromCCWCycle(c0, c1, c2, c3, m_degree)
                                : makeCoonsFromCCWCycle(c3.reversed(), c2.reversed(), c1.reversed(), c0.reversed(), m_degree);
                            if (!raw) return nullptr;
                            std::unique_ptr<gsTensorBSpline<2, T>> ptr(raw);
                            T mdSlide = evalPatchMinDetDense(*ptr, 49);
                            if (mdSlide <= minDetThreshold) {
                                quickHarmonicPatchRepair(*ptr, std::max(minDetThreshold, T(1e-7)));
                                mdSlide = evalPatchMinDetDense(*ptr, 49);
                            }
                            if (mdSlide <= minDetThreshold && mdSlide > -T(0.05)) {
                                gsMultiPatch<T> tmpOne;
                                tmpOne.addPatch(ptr->clone());
                                if (optimizeWinslowBarrier(tmpOne, std::max(minDetThreshold, T(1e-7)))) {
                                    if (auto* fx = dynamic_cast<gsTensorBSpline<2, T>*>(&tmpOne.patch(0))) {
                                        *ptr = *fx;
                                        mdSlide = evalPatchMinDetDense(*ptr, 49);
                                    }
                                }
                            }
                            if (mdSlide <= minDetThreshold) return nullptr;
                            return ptr;
                        };

                        auto np1 = buildRebuiltPatch(spArc.first, p1OppIfc, p1OppBnd, newIfc);
                        if (!np1) continue;

                        T angs[4], mnA1 = 0, mxA1 = 180, mnA2 = 0, mxA2 = 180; bool deg1 = false, deg2 = false;
                        evalPatchCornerAnglesDeg(*np1, angs, mnA1, mxA1, deg1);
                        if (deg1 || mnA1 < pairMinFloor || mxA1 > pairMaxCeil) continue;

                        auto np2 = buildRebuiltPatch(spArc.second, p2OppIfc, p2OppBnd, newIfc);
                        if (!np2) continue;

                        evalPatchCornerAnglesDeg(*np2, angs, mnA2, mxA2, deg2);
                        if (deg2 || mnA2 < pairMinFloor || mxA2 > pairMaxCeil) continue;

                        T newObj = evalSlidePatchObj(*np1, Vnew, true) + evalSlidePatchObj(*np2, Vnew, true);
                        if (newObj < bestSlideObj * T(0.985)) {
                            bestSlideObj = newObj;
                            bestP1 = std::move(np1);
                            bestP2 = std::move(np2);
                        }
                    }
                    if (bestP1 && bestP2) {
                        *tb1 = *bestP1;
                        *tb2 = *bestP2;
                        anySlid = true;
                        anySlidGlobal = true;
                        break;
                    }
                }
            }
            if (!anySlid) break;
        }

        // Extend sliding to smooth Bv3 / Bv4 boundary vertices (up to 12 highest-skew vertices, nP <= 80)
        if (fullBoundaryPolish && nP <= 80) {
            PcTopo<T> sTopo;
            if (pcBuildTopo(mp, sTopo)) {
                const int nVs = static_cast<int>(sTopo.verts.size());
                std::vector<std::pair<T, int>> bvCands;
                for (int v = 0; v < nVs; ++v) {
                    if (!sTopo.vIsBnd[v]) continue;
                    int val = static_cast<int>(sTopo.vPatches[v].size());
                    if (val != 3 && val != 4) continue;
                    if (sTopo.vAngSum[v] < T(164.0) || sTopo.vAngSum[v] > T(196.0)) continue;
                    T maxSk = T(0);
                    for (int q : sTopo.vPatches[v]) {
                        T qa[4], qmn = 90, qmx = 90; bool qdg = false;
                        evalPatchCornerAnglesDeg(mp.patch(q), qa, qmn, qmx, qdg);
                        maxSk = std::max(maxSk, std::max(T(90) - qmn, qmx - T(90)));
                    }
                    if (maxSk >= T(10.0)) bvCands.emplace_back(maxSk, v);
                }
                std::sort(bvCands.begin(), bvCands.end(),
                          [](const std::pair<T, int>& a, const std::pair<T, int>& b) { return a.first > b.first; });
                const int maxBv = std::min<int>(12, static_cast<int>(bvCands.size()));
                for (int bi = 0; bi < maxBv; ++bi) {
                    int v = bvCands[bi].second;
                    const gsPoint2D<T> V = sTopo.verts[v];
                    // Find the 2 boundary sides incident to v
                    std::vector<std::tuple<int, int, CurveSeg<T>>> bInc;
                    for (int q : sTopo.vPatches[v]) {
                        for (int k = 0; k < 4; ++k) {
                            if (!sTopo.isBndSide[q][k]) continue;
                            if (sTopo.pVs[q][k] == v || sTopo.pVs[q][(k + 1) % 4] == v)
                                bInc.emplace_back(q, k, sTopo.sides[q][k]);
                        }
                    }
                    if (bInc.size() != 2) continue;
                    int qB1 = std::get<0>(bInc[0]), kB1 = std::get<1>(bInc[0]);
                    int qB2 = std::get<0>(bInc[1]), kB2 = std::get<1>(bInc[1]);
                    if (qB1 == qB2) continue;
                    CurveSeg<T> sB1 = std::get<2>(bInc[0]), sB2 = std::get<2>(bInc[1]);
                    CurveSeg<T> b1ToV = (sB1.p1().dist(V) < sB1.p0().dist(V)) ? sB1 : sB1.reversed();
                    CurveSeg<T> b2FromV = (sB2.p0().dist(V) < sB2.p1().dist(V)) ? sB2 : sB2.reversed();
                    gsPoint2D<T> tIn = evalCurveDeriv(*b1ToV.bsp, T(1));
                    gsPoint2D<T> tOut = evalCurveDeriv(*b2FromV.bsp, T(0));
                    T nIn = std::hypot(tIn.x, tIn.y), nOut = std::hypot(tOut.x, tOut.y);
                    if (nIn <= T(1e-12) || nOut <= T(1e-12)) continue;
                    if ((tIn.x * tOut.x + tIn.y * tOut.y) / (nIn * nOut) < T(0.96)) continue;

                    auto joinedPtr = joinCurveSegsExact(std::vector<CurveSeg<T>>{b1ToV, b2FromV}, m_degree);
                    if (!joinedPtr) continue;
                    CurveSeg<T> joinedArc(*joinedPtr);
                    T u0 = joinedArc.closestParam(V);
                    if (u0 < T(0.002) || u0 > T(0.998)) continue;

                    T baseObj = T(0), grpMin = T(180), grpMax = T(0);
                    for (int q : sTopo.vPatches[v]) {
                        auto* tbq = dynamic_cast<const gsTensorBSpline<2, T>*>(&mp.patch(q));
                        if (!tbq) { baseObj = -T(1); break; }
                        baseObj += evalSlidePatchObj(*tbq, V, true);
                        T qa[4], qmn = 90, qmx = 90; bool qdg = false;
                        evalPatchCornerAnglesDeg(*tbq, qa, qmn, qmx, qdg);
                        grpMin = std::min(grpMin, qmn);
                        grpMax = std::max(grpMax, qmx);
                    }
                    if (baseObj <= T(0)) continue;
                    const T grpMinFloor = (grpMin >= minAngTol) ? minAngTol : grpMin;
                    const T grpMaxCeil  = (grpMax <= maxAngTol) ? maxAngTol : grpMax;

                    std::vector<T> uTries;
                    for (T du : {T(-0.14), T(-0.07), T(0.07), T(0.14)})
                        uTries.push_back(std::max(T(0.06), std::min(T(0.94), u0 + du)));
                    if (u0 < T(0.15)) { uTries.push_back(T(0.20)); uTries.push_back(T(0.30)); }
                    else if (u0 > T(0.85)) { uTries.push_back(T(0.80)); uTries.push_back(T(0.70)); }

                    T bestObj = baseObj;
                    std::vector<std::pair<int, std::unique_ptr<gsTensorBSpline<2, T>>>> bestPatches;
                    for (T uTry : uTries) {
                        if (std::abs(uTry - u0) < T(0.015)) continue;
                        auto spArc = joinedArc.splitAtParam(uTry);
                        T minSegLen = std::min(spArc.first.p0().dist(spArc.first.p1()),
                                               spArc.second.p0().dist(spArc.second.p1()));
                        if (minSegLen < T(0.010) * bboxDiag) continue;
                        spArc.first  = smoothMergedCADCurveSeg(spArc.first,  m_degree, T(5e-6));
                        spArc.second = smoothMergedCADCurveSeg(spArc.second, m_degree, T(5e-6));
                        gsPoint2D<T> Vnew = spArc.first.p1();

                        std::map<std::pair<int, int>, std::tuple<CurveSeg<T>, int, int>> rampCache;
                        std::vector<std::pair<int, std::unique_ptr<gsTensorBSpline<2, T>>>> trialPatches;
                        bool okAll = true;
                        T trialObj = T(0);
                        for (int q : sTopo.vPatches[v]) {
                            std::array<CurveSeg<T>, 4> qRaw = sTopo.sides[q];
                            for (int k = 0; k < 4 && okAll; ++k) {
                                if (q == qB1 && k == kB1) { qRaw[k] = spArc.first; continue; }
                                if (q == qB2 && k == kB2) { qRaw[k] = spArc.second; continue; }
                                int u = sTopo.pVs[q][k], w = sTopo.pVs[q][(k + 1) % 4];
                                if (u != v && w != v) continue;
                                if (sTopo.isBndSide[q][k]) { okAll = false; break; }
                                std::pair<int, int> eKey(std::min(u, w), std::max(u, w));
                                auto itR = rampCache.find(eKey);
                                if (itR != rampCache.end()) {
                                    qRaw[k] = (std::get<1>(itR->second) == u) ? std::get<0>(itR->second) : std::get<0>(itR->second).reversed();
                                } else {
                                    CurveSeg<T> rp;
                                    if (!pcRampEdgeEndpoint(sTopo.sides[q][k], V, Vnew, rp)) { okAll = false; break; }
                                    rampCache[eKey] = std::make_tuple(rp, u, w);
                                    qRaw[k] = rp;
                                }
                            }
                            if (!okAll) break;
                            std::array<CurveSeg<T>, 4> c4;
                            if (!pcChain4ToCCW(qRaw, c4)) { okAll = false; break; }
                            std::unique_ptr<gsTensorBSpline<2, T>> npq(
                                makeCoonsFromCCWCycle(c4[0], c4[1], c4[2], c4[3], m_degree));
                            if (!npq) { okAll = false; break; }
                            T mdQ = evalPatchMinDetDense(*npq, 49);
                            if (mdQ <= minDetThreshold) {
                                quickHarmonicPatchRepair(*npq, std::max(minDetThreshold, T(1e-7)));
                                mdQ = evalPatchMinDetDense(*npq, 49);
                            }
                            if (mdQ <= minDetThreshold && mdQ > -T(0.05)) {
                                gsMultiPatch<T> tmpOne;
                                tmpOne.addPatch(npq->clone());
                                if (optimizeWinslowBarrier(tmpOne, std::max(minDetThreshold, T(1e-7)))) {
                                    if (auto* fx = dynamic_cast<gsTensorBSpline<2, T>*>(&tmpOne.patch(0))) {
                                        *npq = *fx;
                                        mdQ = evalPatchMinDetDense(*npq, 49);
                                    }
                                }
                            }
                            if (mdQ <= minDetThreshold) { okAll = false; break; }
                            T qa[4], qmn = 90, qmx = 90; bool qdg = false;
                            evalPatchCornerAnglesDeg(*npq, qa, qmn, qmx, qdg);
                            if (qdg || qmn < grpMinFloor || qmx > grpMaxCeil) { okAll = false; break; }
                            trialObj += evalSlidePatchObj(*npq, Vnew, true);
                            trialPatches.emplace_back(q, std::move(npq));
                        }
                        if (okAll && trialObj < bestObj * T(0.985)) {
                            bestObj = trialObj;
                            bestPatches = std::move(trialPatches);
                        }
                    }
                    if (!bestPatches.empty()) {
                        for (auto& qp : bestPatches) {
                            if (auto* tbq = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(qp.first)))
                                *tbq = *qp.second;
                        }
                        anySlidGlobal = true;
                        // Refresh topology before next multi-valence vertex
                        if (bi + 1 < maxBv && !pcBuildTopo(mp, sTopo)) break;
                    }
                }
            }
        }
        harmonizeMultiPatchKnots(mp);
        if (fullBoundaryPolish && anySlidGlobal) {
            optimizeCoupledInterfacesAndInteriors(mp, minDetThreshold, 6, false, false);
        }
    }

    gsASG1LocalFitter<T>::unifyPatchOrientations(mp);
    mp.computeTopology(T(1e-4), false, false);

    // Fast exit if rescue optimization failed to achieve positive Jacobian on optimization grid
    if (!bestValid && !initValid) {
        continue;
    }

    // Final safety rollback: never degrade a previously dense-injective multipatch or crush minDet / angles
    T dNew = denseMinOf(mp);
    bool topoValid = (2 * mp.nInterfaces() + mp.nBoundary() == 4 * mp.nPatches());
    bool reject = !topoValid ||
                  (dOrig > minDetThreshold && dNew < T(0.92) * dOrig) ||
                  (dOrig <= minDetThreshold && dNew < dOrig);
    if (!reject && dOrig > minDetThreshold) {
        T nMinA = 180, nMaxA = 0;
        angleBoundsOf(mp, nMinA, nMaxA);
        if ((oMinA >= T(15) && nMinA < T(0.90) * oMinA) ||
            (oMaxA <= T(165) && nMaxA > std::max(T(165), oMaxA + T(2)))) {
            reject = true;
        }
    }
    if (!reject && (!m_hasDomain || verifyBoundaryMatch(m_domain, mp, T(1e-4)))) {
        return (dNew > minDetThreshold);
    }

    } // end attempt loop

    mp = give(origMp);
    return (dOrig > minDetThreshold);
}

template <class T>
void gsPatchSplitter<T>::ensureExactBoundaryConformity(gsMultiPatch<T>& mp)
{
    if (mp.nPatches() > 0) {
        mp.computeTopology(T(1e-5));
    }
}

// ============================================================================
// Diagnostics & Validation
// ============================================================================

template <class T>
bool gsPatchSplitter<T>::isConforming() const
{
    const auto& mp = m_bestCandidate.multiPatch;
    if (mp.nPatches() == 0) return false;
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        if (mp.patch(p).domainDim() != 2) return false;
    }
    gsMatrix<T> uMat(1, 1), pt1, pt2;
    for (const auto& ifc : mp.interfaces()) {
        auto b1 = mp.patch(ifc.first().patch).boundary(ifc.first().side());
        auto b2 = mp.patch(ifc.second().patch).boundary(ifc.second().side());
        gsMatrix<T> pr1 = b1->parameterRange(), pr2 = b2->parameterRange();
        uMat(0, 0) = T(0.5) * (pr1(0, 0) + pr1(0, 1));
        b1->eval_into(uMat, pt1);
        uMat(0, 0) = T(0.5) * (pr2(0, 0) + pr2(0, 1));
        b2->eval_into(uMat, pt2);
        if (std::hypot(pt1(0, 0) - pt2(0, 0), pt1(1, 0) - pt2(1, 0)) > T(1e-4))
            return false;
    }
    return true;
}

template <class T>
bool gsPatchSplitter<T>::checkJacobians(T* min_det) const
{
    const auto& mp = m_bestCandidate.multiPatch;
    if (mp.nPatches() == 0) {
        if (min_det) *min_det = T(0);
        return false;
    }
    T mAbs = std::numeric_limits<T>::max();
    bool ok = true;
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        T pAbs = 0;
        if (!internal_splitter::isPatchDetSingleSign(mp.patch(p), 21, T(1e-7), &pAbs))
            ok = false;
        if (pAbs < mAbs) mAbs = pAbs;
    }
    if (min_det) *min_det = ok ? mAbs : -mAbs;
    return ok;
}

template <class T>
bool gsPatchSplitter<T>::checkPatchCornersConvex(T* min_tri_area2) const
{
    const auto& mp = m_bestCandidate.multiPatch;
    if (mp.nPatches() == 0) return false;
    T worst = std::numeric_limits<T>::max();
    bool ok = true;
    gsMatrix<T> u(2, 1), val;
    const T uv[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        gsPoint2D<T> c[4];
        for (int k = 0; k < 4; ++k) {
            u(0, 0) = uv[k][0]; u(1, 0) = uv[k][1];
            mp.patch(p).eval_into(u, val);
            c[k] = gsPoint2D<T>(val(0, 0), val(1, 0));
        }
        T triA = 0;
        if (!internal_splitter::isStrictlyConvexQuad(c, &triA)) ok = false;
        if (triA < worst) worst = triA;
    }
    if (min_tri_area2) *min_tri_area2 = worst;
    return ok;
}

template <class T>
bool gsPatchSplitter<T>::checkNoSelfIntersections() const
{
    const auto& mp = m_bestCandidate.multiPatch;
    size_t nP = mp.nPatches();
    if (nP == 0) return false;

    struct PatchAABB { T xMin, xMax, yMin, yMax; };
    std::vector<PatchAABB> boxes(nP);
    std::vector<std::vector<gsPoint2D<T>>> polys(nP);

    int globalNSide = 24;
    for (size_t p = 0; p < nP; ++p) {
        if (const auto* tb = dynamic_cast<const gsTensorBSpline<2, T>*>(&mp.patch(p)))
            globalNSide = std::max(globalNSide, std::min(64, 2 * std::max<int>(tb->basis().component(0).size(), tb->basis().component(1).size())));
    }

    for (size_t p = 0; p < nP; ++p) {
        polys[p] = internal_splitter::samplePatchBoundaryPoly(mp.patch(p), globalNSide);
        T xMin = std::numeric_limits<T>::max(), xMax = -std::numeric_limits<T>::max();
        T yMin = std::numeric_limits<T>::max(), yMax = -std::numeric_limits<T>::max();
        for (const auto& pt : polys[p]) {
            xMin = std::min(xMin, pt.x); xMax = std::max(xMax, pt.x);
            yMin = std::min(yMin, pt.y); yMax = std::max(yMax, pt.y);
        }
        boxes[p] = {xMin - T(1e-7), xMax + T(1e-7), yMin - T(1e-7), yMax + T(1e-7)};

        int m = static_cast<int>(polys[p].size());
        for (int i = 0; i < m; ++i) {
            for (int j = i + 2; j < m; ++j) {
                if (i == 0 && j == m - 1) continue;
                if (internal_splitter::segProperIntersect(polys[p][i], polys[p][(i + 1) % m],
                                                          polys[p][j], polys[p][(j + 1) % m]))
                    return false;
            }
        }
    }

    gsMatrix<T> u(2, 9), val;
    const T pts[3] = {T(0.25), T(0.5), T(0.75)};
    int col = 0;
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            u(0, col) = pts[a]; u(1, col) = pts[b];
            ++col;
        }
    }
    std::vector<std::vector<gsPoint2D<T>>> innerPts(nP, std::vector<gsPoint2D<T>>(9));
    for (size_t p = 0; p < nP; ++p) {
        mp.patch(p).eval_into(u, val);
        for (int k = 0; k < 9; ++k) {
            innerPts[p][k] = gsPoint2D<T>(val(0, k), val(1, k));
        }
    }

    for (size_t p = 0; p < nP; ++p) {
        for (size_t q = p + 1; q < nP; ++q) {
            if (boxes[p].xMax < boxes[q].xMin || boxes[p].xMin > boxes[q].xMax ||
                boxes[p].yMax < boxes[q].yMin || boxes[p].yMin > boxes[q].yMax)
                continue;

            int mp1 = static_cast<int>(polys[p].size());
            int mq1 = static_cast<int>(polys[q].size());
            bool sharedSide[4][4] = {{false}};
            for (int sp = 0; sp < 4; ++sp) {
                const auto& p0 = polys[p][sp * globalNSide];
                const auto& pm = polys[p][sp * globalNSide + globalNSide / 2];
                const auto& p1 = polys[p][((sp + 1) % 4) * globalNSide];
                for (int sq = 0; sq < 4; ++sq) {
                    const auto& q0 = polys[q][sq * globalNSide];
                    const auto& qm = polys[q][sq * globalNSide + globalNSide / 2];
                    const auto& q1 = polys[q][((sq + 1) % 4) * globalNSide];
                    if (((p0.dist(q0) < T(1e-4) && p1.dist(q1) < T(1e-4)) ||
                         (p0.dist(q1) < T(1e-4) && p1.dist(q0) < T(1e-4))) &&
                        pm.dist(qm) < T(1e-4)) {
                        sharedSide[sp][sq] = true;
                    }
                }
            }
            for (int i = 0; i < mp1; ++i) {
                const int sp = i / globalNSide;
                const auto& A = polys[p][i];
                const auto& B = polys[p][(i + 1) % mp1];
                for (int j = 0; j < mq1; ++j) {
                    if (sharedSide[sp][j / globalNSide]) continue;
                    const auto& C = polys[q][j];
                    const auto& D = polys[q][(j + 1) % mq1];
                    if (A.dist(C) < T(1e-5) || A.dist(D) < T(1e-5) ||
                        B.dist(C) < T(1e-5) || B.dist(D) < T(1e-5))
                        continue;
                    if (internal_splitter::segProperIntersect(A, B, C, D))
                        return false;
                }
            }
            for (int k = 0; k < 9; ++k) {
                if (internal_splitter::pointInPolyStrict(innerPts[p][k], polys[q]))
                    return false;
            }
        }
    }
    return true;
}

template <class T>
bool gsPatchSplitter<T>::validateMultiPatch(
    const gsPlanarDomain<T>& dom,
    const gsMultiPatch<T>& mp,
    T bdrTol,
    std::string* reason,
    T minAngleDeg,
    T maxAngleDeg)
{
    if (mp.nPatches() == 0) {
        if (reason) *reason = "empty multipatch";
        return false;
    }

    const bool hasTopo = (mp.nInterfaces() > 0 || mp.nBoundary() > 0) &&
                         (2 * mp.nInterfaces() + mp.nBoundary() == 4 * mp.nPatches());
    gsMultiPatch<T> mpTopo;
    if (!hasTopo) {
        mpTopo = mp;
        mpTopo.computeTopology(std::max(T(1e-4), bdrTol), false, false);
        if (2 * mpTopo.nInterfaces() + mpTopo.nBoundary() != 4 * mpTopo.nPatches()) {
            if (reason) *reason = "non-conforming topology (hanging nodes or unmatched sides)";
            return false;
        }
    }

    if (!verifyBoundaryMatch(dom, mp, bdrTol)) {
        if (reason) *reason = "boundary mismatch";
        return false;
    }

    size_t nP = mp.nPatches();
    int globalNSide = 24;
    for (size_t p2 = 0; p2 < nP; ++p2) {
        if (const auto* tb2 = dynamic_cast<const gsTensorBSpline<2, T>*>(&mp.patch(p2)))
            globalNSide = std::max(globalNSide, std::min(64, 2 * std::max<int>(tb2->basis().component(0).size(), tb2->basis().component(1).size())));
    }
    struct PatchAABB { T xMin, xMax, yMin, yMax; };
    auto aabbOverlap = [](const PatchAABB& a, const PatchAABB& b) -> bool {
        return !(a.xMax < b.xMin || b.xMax < a.xMin || a.yMax < b.yMin || b.yMax < a.yMin);
    };
    auto ptDistSq = [](const gsPoint2D<T>& a, const gsPoint2D<T>& b) -> T {
        const T dx = a.x - b.x, dy = a.y - b.y;
        return dx * dx + dy * dy;
    };

    std::vector<std::vector<gsPoint2D<T>>> polys(nP);
    std::vector<PatchAABB> boxes(nP);
    std::vector<std::vector<PatchAABB>> segBoxes(nP);
    std::vector<std::array<PatchAABB, 4>> sideBoxes(nP);

    for (size_t p = 0; p < nP; ++p) {
        if (!internal_splitter::isPatchDetSingleSign(mp.patch(p), 21, T(1e-7))) {
            if (reason) *reason = "detJ zero or sign flip within patch";
            return false;
        }
        polys[p] = internal_splitter::samplePatchBoundaryPoly(mp.patch(p), globalNSide);
        const int perSide = static_cast<int>(polys[p].size()) / 4;
        gsPoint2D<T> c[4];
        for (int k = 0; k < 4; ++k)
            c[k] = polys[p][k * perSide];
        for (int k = 0; k < 4; ++k) {
            int kn = (k + 1) % 4;
            if (ptDistSq(c[kn], c[k]) < T(1e-16)) {
                if (reason) *reason = "non-convex or degenerate quad corners";
                return false;
            }
        }
        T angs[4], minA = 0, maxA = 180;
        bool degen = false;
        internal_splitter::evalPatchCornerAnglesDeg(mp.patch(p), angs, minA, maxA, degen);
        if (degen || minA < minAngleDeg || maxA > maxAngleDeg) {
            if (reason) {
                std::ostringstream ss;
                ss << "corner tangent angle out of bounds on patch " << p 
                   << " (degen=" << degen << " minA=" << minA << " maxA=" << maxA 
                   << " bounds=[" << minAngleDeg << "," << maxAngleDeg << "])";
                *reason = ss.str();
            }
            return false;
        }
        // Only apply straight-chord corner convexity to patches with near-linear boundaries
        // (curved spokes / curved hole arcs can validly curve past straight-chord collinearity).
        T maxEdgeDev = 0;
        {
            for (int k = 0; k < 4 && perSide > 1; ++k) {
                const gsPoint2D<T>& A = c[k];
                const gsPoint2D<T>& B = c[(k + 1) % 4];
                T len = std::hypot(B.x - A.x, B.y - A.y);
                if (len <= T(1e-12)) continue;
                for (int s = 1; s < perSide; ++s) {
                    const gsPoint2D<T>& q = polys[p][k * perSide + s];
                    T dist = std::abs((B.x - A.x) * (q.y - A.y) - (B.y - A.y) * (q.x - A.x)) / len;
                    maxEdgeDev = std::max(maxEdgeDev, dist);
                }
            }
        }
        if (maxEdgeDev < T(1e-4) && !internal_splitter::isStrictlyConvexQuad(c)) {
            if (reason) *reason = "non-convex or degenerate quad corners";
            return false;
        }
        const int m = static_cast<int>(polys[p].size());
        auto& sB = segBoxes[p];
        sB.resize(m);
        T xMinP = std::numeric_limits<T>::max(), xMaxP = -std::numeric_limits<T>::max();
        T yMinP = std::numeric_limits<T>::max(), yMaxP = -std::numeric_limits<T>::max();
        for (int s = 0; s < 4; ++s) {
            sideBoxes[p][s] = {std::numeric_limits<T>::max(), -std::numeric_limits<T>::max(),
                               std::numeric_limits<T>::max(), -std::numeric_limits<T>::max()};
        }
        for (int i = 0; i < m; ++i) {
            const auto& Ai = polys[p][i];
            const auto& Bi = polys[p][(i + 1) % m];
            const PatchAABB sb = {
                std::min(Ai.x, Bi.x) - T(1e-12), std::max(Ai.x, Bi.x) + T(1e-12),
                std::min(Ai.y, Bi.y) - T(1e-12), std::max(Ai.y, Bi.y) + T(1e-12)
            };
            sB[i] = sb;
            xMinP = std::min(xMinP, Ai.x); xMaxP = std::max(xMaxP, Ai.x);
            yMinP = std::min(yMinP, Ai.y); yMaxP = std::max(yMaxP, Ai.y);
            if (perSide > 0 && 4 * perSide == m) {
                auto& sd = sideBoxes[p][i / perSide];
                sd.xMin = std::min(sd.xMin, sb.xMin); sd.xMax = std::max(sd.xMax, sb.xMax);
                sd.yMin = std::min(sd.yMin, sb.yMin); sd.yMax = std::max(sd.yMax, sb.yMax);
            }
        }
        boxes[p] = {xMinP - T(1e-7), xMaxP + T(1e-7), yMinP - T(1e-7), yMaxP + T(1e-7)};

        for (int i = 0; i < m; ++i) {
            const auto& bi = sB[i];
            const auto& Ai = polys[p][i];
            const auto& Bi = polys[p][(i + 1) % m];
            for (int j = i + 2; j < m; ++j) {
                if (i == 0 && j == m - 1) continue;
                if (!aabbOverlap(bi, sB[j])) continue;
                if (internal_splitter::segProperIntersect(Ai, Bi,
                                                          polys[p][j], polys[p][(j + 1) % m])) {
                    if (reason) *reason = "patch boundary self-intersection";
                    return false;
                }
            }
        }
    }

    gsMatrix<T> uInner(2, 9), valInner;
    const T pts[3] = {T(0.25), T(0.5), T(0.75)};
    int colIn = 0;
    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            uInner(0, colIn) = pts[a]; uInner(1, colIn) = pts[b];
            ++colIn;
        }
    }
    std::vector<std::vector<gsPoint2D<T>>> innerPts(nP, std::vector<gsPoint2D<T>>(9));
    for (size_t p = 0; p < nP; ++p) {
        mp.patch(p).eval_into(uInner, valInner);
        for (int k = 0; k < 9; ++k) {
            innerPts[p][k] = gsPoint2D<T>(valInner(0, k), valInner(1, k));
        }
    }

    for (size_t p = 0; p < nP; ++p) {
        for (size_t q = p + 1; q < nP; ++q) {
            if (!aabbOverlap(boxes[p], boxes[q]))
                continue;

            int mp1 = static_cast<int>(polys[p].size());
            int mq1 = static_cast<int>(polys[q].size());
            const int perP = mp1 / 4;
            const int perQ = mq1 / 4;
            bool sharedSide[4][4] = {{false}};
            if (perP > 0 && perQ > 0) {
                for (int sp = 0; sp < 4; ++sp) {
                    const auto& p0 = polys[p][sp * perP];
                    const auto& pm = polys[p][sp * perP + perP / 2];
                    const auto& p1 = polys[p][((sp + 1) % 4) * perP];
                    for (int sq = 0; sq < 4; ++sq) {
                        const auto& q0 = polys[q][sq * perQ];
                        const auto& qm = polys[q][sq * perQ + perQ / 2];
                        const auto& q1 = polys[q][((sq + 1) % 4) * perQ];
                        if (((ptDistSq(p0, q0) < T(1e-8) && ptDistSq(p1, q1) < T(1e-8)) ||
                             (ptDistSq(p0, q1) < T(1e-8) && ptDistSq(p1, q0) < T(1e-8))) &&
                            ptDistSq(pm, qm) < T(1e-8)) {
                            sharedSide[sp][sq] = true;
                        }
                    }
                }
            }
            if (perP > 0 && perQ > 0 && 4 * perP == mp1 && 4 * perQ == mq1) {
                for (int sp = 0; sp < 4; ++sp) {
                    const int iBeg = sp * perP, iEnd = iBeg + perP;
                    for (int sq = 0; sq < 4; ++sq) {
                        if (sharedSide[sp][sq]) continue;
                        if (!aabbOverlap(sideBoxes[p][sp], sideBoxes[q][sq])) continue;
                        const auto& qSideBox = sideBoxes[q][sq];
                        const int jBeg = sq * perQ, jEnd = jBeg + perQ;
                        for (int i = iBeg; i < iEnd; ++i) {
                            const auto& bi = segBoxes[p][i];
                            if (!aabbOverlap(bi, qSideBox)) continue;
                            const auto& A = polys[p][i];
                            const auto& B = polys[p][(i + 1) % mp1];
                            for (int j = jBeg; j < jEnd; ++j) {
                                if (!aabbOverlap(bi, segBoxes[q][j])) continue;
                                const auto& C = polys[q][j];
                                const auto& D = polys[q][(j + 1) % mq1];
                                if (ptDistSq(A, C) < T(1e-10) || ptDistSq(A, D) < T(1e-10) ||
                                    ptDistSq(B, C) < T(1e-10) || ptDistSq(B, D) < T(1e-10)) {
                                    continue;
                                }
                                if (internal_splitter::segProperIntersect(A, B, C, D)) {
                                    if (reason) *reason = "cross-patch boundary intersection";
                                    return false;
                                }
                            }
                        }
                    }
                }
            } else {
                for (int i = 0; i < mp1; ++i) {
                    const auto& bi = segBoxes[p][i];
                    const auto& A = polys[p][i];
                    const auto& B = polys[p][(i + 1) % mp1];
                    for (int j = 0; j < mq1; ++j) {
                        if (!aabbOverlap(bi, segBoxes[q][j])) continue;
                        const auto& C = polys[q][j];
                        const auto& D = polys[q][(j + 1) % mq1];
                        if (ptDistSq(A, C) < T(1e-10) || ptDistSq(A, D) < T(1e-10) ||
                            ptDistSq(B, C) < T(1e-10) || ptDistSq(B, D) < T(1e-10)) {
                            continue;
                        }
                        if (internal_splitter::segProperIntersect(A, B, C, D)) {
                            if (reason) *reason = "cross-patch boundary intersection";
                            return false;
                        }
                    }
                }
            }
            const auto& bq = boxes[q];
            for (int k = 0; k < 9; ++k) {
                const auto& pt = innerPts[p][k];
                if (pt.x < bq.xMin || pt.x > bq.xMax || pt.y < bq.yMin || pt.y > bq.yMax)
                    continue;
                if (internal_splitter::pointInPolyStrict(pt, polys[q])) {
                    if (reason) *reason = "patch overlap";
                    return false;
                }
            }
        }
    }

    return true;
}

template <class T>
bool gsPatchSplitter<T>::verifyBoundaryMatch(T tol, T* maxDistOut) const
{
    return verifyBoundaryMatch(m_domain, m_bestCandidate.multiPatch, tol, maxDistOut);
}

template <class T>
bool gsPatchSplitter<T>::verifyBoundaryMatch(
    const gsPlanarDomain<T>& dom,
    const gsMultiPatch<T>& mp,
    T tol,
    T* maxDistOut)
{
    if (mp.nPatches() == 0) return false;

    // 1. Collect all original domain curves
    std::vector<const gsGeometry<T>*> origCurves;
    const auto& outer = dom.outer();
    for (int i = 0; i < outer.size(); ++i) {
        origCurves.push_back(&outer.curve(i));
    }
    for (int h = 0; h < dom.numHoles(); ++h) {
        const auto& hole = dom.loop(h + 1);
        for (int j = 0; j < hole.size(); ++j) {
            origCurves.push_back(&hole.curve(j));
        }
    }

    // 2. Collect all MultiPatch exterior boundary curves
    std::vector<typename gsGeometry<T>::uPtr> mpBdrCurves;
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        for (int s = 1; s <= 4; ++s) {
            boxSide side = static_cast<boxSide>(s);
            if (!mp.isInterface(patchSide(p, side))) {
                mpBdrCurves.push_back(mp.patch(p).boundary(side));
            }
        }
    }

    // Pre-sample curves once for fast closest-bracket lookup, then refine continuously via golden-section search
    struct SampledCurve {
        const gsGeometry<T>* crv;
        T u0, u1;
        std::vector<T> u, x, y;
        T xMin, xMax, yMin, yMax;
    };
    auto buildSampled = [](const gsGeometry<T>* crv, int nSeg = 40) -> SampledCurve {
        SampledCurve sc;
        sc.crv = crv;
        gsMatrix<T> pr = crv->parameterRange();
        sc.u0 = pr(0, 0); sc.u1 = pr(0, 1);
        sc.u.resize(nSeg + 1);
        sc.x.resize(nSeg + 1);
        sc.y.resize(nSeg + 1);
        gsMatrix<T> uMat(1, nSeg + 1), val;
        for (int i = 0; i <= nSeg; ++i) {
            T ui = sc.u0 + (sc.u1 - sc.u0) * (static_cast<T>(i) / static_cast<T>(nSeg));
            sc.u[i] = ui;
            uMat(0, i) = ui;
        }
        crv->eval_into(uMat, val);
        sc.xMin = std::numeric_limits<T>::max();
        sc.xMax = -std::numeric_limits<T>::max();
        sc.yMin = std::numeric_limits<T>::max();
        sc.yMax = -std::numeric_limits<T>::max();
        for (int i = 0; i <= nSeg; ++i) {
            sc.x[i] = val(0, i);
            sc.y[i] = val(1, i);
            sc.xMin = std::min(sc.xMin, sc.x[i]);
            sc.xMax = std::max(sc.xMax, sc.x[i]);
            sc.yMin = std::min(sc.yMin, sc.y[i]);
            sc.yMax = std::max(sc.yMax, sc.y[i]);
        }
        return sc;
    };

    std::vector<SampledCurve> origSampled, mpSampled;
    origSampled.reserve(origCurves.size());
    for (const auto* c : origCurves) origSampled.push_back(buildSampled(c));
    mpSampled.reserve(mpBdrCurves.size());
    for (const auto& c : mpBdrCurves) mpSampled.push_back(buildSampled(c.get()));

    auto aabbDistSq = [](T px, T py, const SampledCurve& sc) -> T {
        T dx = (px < sc.xMin) ? (sc.xMin - px) : ((px > sc.xMax) ? (px - sc.xMax) : T(0));
        T dy = (py < sc.yMin) ? (sc.yMin - py) : ((py > sc.yMax) ? (py - sc.yMax) : T(0));
        return dx * dx + dy * dy;
    };

    auto pointToCurvesDist = [&](T px, T py, const std::vector<SampledCurve>& targetCurves) -> T {
        T bestPolyD2 = std::numeric_limits<T>::max();
        int bestC = -1;
        int bestSeg = -1;

        for (size_t c = 0; c < targetCurves.size(); ++c) {
            const auto& sc = targetCurves[c];
            if (aabbDistSq(px, py, sc) >= bestPolyD2) continue;

            int nSeg = static_cast<int>(sc.u.size()) - 1;
            for (int i = 0; i < nSeg; ++i) {
                T ax = sc.x[i], ay = sc.y[i];
                T dx = sc.x[i + 1] - ax, dy = sc.y[i + 1] - ay;
                T L2 = dx * dx + dy * dy;
                T t = (L2 > T(1e-24)) ? std::max(T(0), std::min(T(1), ((px - ax) * dx + (py - ay) * dy) / L2)) : T(0);
                T qx = ax + t * dx - px, qy = ay + t * dy - py;
                T d2 = qx * qx + qy * qy;
                if (d2 < bestPolyD2) {
                    bestPolyD2 = d2;
                    bestC = static_cast<int>(c);
                    bestSeg = i;
                }
            }
        }

        if (bestC < 0) return std::numeric_limits<T>::max();
        if (maxDistOut == nullptr && bestPolyD2 <= tol * tol)
            return std::sqrt(bestPolyD2);

        // Refine on best curve via golden-section search
        const auto& sc = targetCurves[bestC];
        int nSeg = static_cast<int>(sc.u.size()) - 1;
        T du = (sc.u1 - sc.u0) / static_cast<T>(nSeg);
        T a = std::max(sc.u0, sc.u[bestSeg] - T(0.5) * du);
        T b = std::min(sc.u1, sc.u[bestSeg + 1] + T(0.5) * du);
        const T phi = T(0.6180339887498949);
        gsMatrix<T> uMat(1, 1), val;
        auto evalD2 = [&](T u) -> T {
            uMat(0, 0) = u;
            sc.crv->eval_into(uMat, val);
            T dx = val(0, 0) - px, dy = val(1, 0) - py;
            return dx * dx + dy * dy;
        };
        T c1 = b - phi * (b - a), c2 = a + phi * (b - a);
        T f1 = evalD2(c1), f2 = evalD2(c2);
        for (int iter = 0; iter < 18; ++iter) {
            if (f1 < f2) {
                b = c2; c2 = c1; f2 = f1;
                c1 = b - phi * (b - a); f1 = evalD2(c1);
            } else {
                a = c1; c1 = c2; f1 = f2;
                c2 = a + phi * (b - a); f2 = evalD2(c2);
            }
        }
        T bestFinal = std::min(bestPolyD2, std::min(f1, f2));
        return std::sqrt(bestFinal);
    };

    T maxDist = 0;

    // Forward check: every original boundary curve point must match MultiPatch boundary
    for (const auto& oSc : origSampled) {
        for (size_t i = 0; i < oSc.u.size(); ++i) {
            T d = pointToCurvesDist(oSc.x[i], oSc.y[i], mpSampled);
            if (d > maxDist) {
                maxDist = d;
                if (maxDistOut == nullptr && maxDist > tol) return false;
            }
        }
    }

    // Backward check: every MultiPatch boundary point must match original domain curves
    for (const auto& bSc : mpSampled) {
        for (size_t i = 0; i < bSc.u.size(); ++i) {
            T d = pointToCurvesDist(bSc.x[i], bSc.y[i], origSampled);
            if (d > maxDist) {
                maxDist = d;
                if (maxDistOut == nullptr && maxDist > tol) return false;
            }
        }
    }

    if (maxDistOut) *maxDistOut = maxDist;
    return (maxDist <= tol);
}

template <class T>
std::vector<int> gsPatchSplitter<T>::getVertexValences() const
{
    return analyzeQuality(m_bestCandidate.multiPatch).intValences;
}

// ============================================================================
// Export & Downstream Interface
// ============================================================================

template <class T>
const gsMultiPatch<T>& gsPatchSplitter<T>::getMultiPatch() const
{
    return m_bestCandidate.multiPatch;
}

template <class T>
gsMultiPatch<T> gsPatchSplitter<T>::getBilinearSkeleton() const
{
    gsMultiPatch<T> skeleton;
    const auto& mp = m_bestCandidate.multiPatch;

    gsKnotVector<T> kv_u(0.0, 1.0, 0, 2, 1, 1);
    gsKnotVector<T> kv_v(0.0, 1.0, 0, 2, 1, 1);

    for (size_t p = 0; p < mp.nPatches(); ++p) {
        const auto* tp = dynamic_cast<const gsTensorBSpline<2, T>*>(&mp.patch(p));
        if (!tp) continue;
        int nu = tp->basis().size(0);
        int nv = tp->basis().size(1);
        const auto& c = tp->coefs();

        gsMatrix<T> corner_coefs(4, 2);
        corner_coefs.row(0) = c.row(0);
        corner_coefs.row(1) = c.row(nu - 1);
        corner_coefs.row(2) = c.row((nv - 1) * nu);
        corner_coefs.row(3) = c.row(nu - 1 + (nv - 1) * nu);

        skeleton.addPatch(typename gsGeometry<T>::uPtr(
            new gsTensorBSpline<2, T>(kv_u, kv_v, corner_coefs)));
    }

    skeleton.computeTopology();
    return skeleton;
}

template <class T>
void gsPatchSplitter<T>::configureAsG1Generator(gsAsG1GeometryGenerator<T>& generator) const
{
    const auto& mp = m_bestCandidate.multiPatch;
    if (mp.nPatches() == 0) return;

    int V = static_cast<int>(mp.nPatches());
    generator.setValence(V);
    generator.setDegree(m_degree);

    std::vector<gsVector<T>> corners;
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        const auto* tp = dynamic_cast<const gsTensorBSpline<2, T>*>(&mp.patch(p));
        if (!tp) continue;
        int nu = tp->basis().size(0);
        const auto& c = tp->coefs();
        gsVector<T> pt(2);
        pt << c(nu - 1, 0), c(nu - 1, 1);
        corners.push_back(pt);
    }

    generator.setBoundaryCorners(corners);
    generator.setUseVirtualParallelogram(true);
}

// ============================================================================
// P5-B: Polychord Sheet Collapse with Re-Optimization & Unified Layout Score
// ============================================================================
template <class T>
bool gsPatchSplitter<T>::simplifyLayoutByPolychordCollapse(gsMultiPatch<T>& mp)
{
    using namespace internal_splitter;
    if (!m_hasDomain || mp.nPatches() <= 2) return false;

    const bool doDiag  = m_options.getSwitch("DiagonalCollapse");
    const bool doSep   = m_options.getSwitch("SeparatrixRemoval");
    const bool doRot   = m_options.getSwitch("EdgeRotate");
    const bool doVTrim = m_options.getSwitch("VertexTrimCollapse");
    const bool doORing = m_options.getSwitch("ORingCavityReblock");
    const bool hasHoles = (m_domain.numHoles() > 0);
    const int checkPerOp = std::max(0, static_cast<int>(m_options.getInt("CollapseCheckPerOp")));
    const T wP     = static_cast<T>(m_options.getReal("LayoutScorePatchW"));
    const T wAng   = static_cast<T>(m_options.getReal("LayoutScoreAngleW"));
    const T wThin  = static_cast<T>(m_options.getReal("LayoutScoreThinW"));
    const T wGrade = static_cast<T>(m_options.getReal("LayoutScoreGradeW"));
    const T wJac   = static_cast<T>(m_options.getReal("LayoutScoreJacW"));
    const T smoothJointTol = static_cast<T>(m_options.getReal("SmoothJointTolDeg"));

    const T domMinAng = getDomainMinCornerAngleDeg();
    const T minAngTol = std::min(static_cast<T>(m_options.getReal("MinCornerAngleDeg")), T(0.85) * domMinAng);
    const T effMinAng = (m_domain.numHoles() > 0)
                      ? std::min(minAngTol, std::max(T(4.0), minAngTol - T(4.0)))
                      : std::min(minAngTol, std::max(T(4.0), minAngTol - T(3.5)));
    const T maxAngTol = static_cast<T>(m_options.getReal("MaxCornerAngleDeg"));
    const T effMaxAng = std::max(maxAngTol, T(164.9));

    auto evalAngleBounds = [](const gsMultiPatch<T>& m, T& outMinA, T& outMaxA) {
        evalMultiPatchAngleBounds(m, outMinA, outMaxA);
    };
    auto repairMicroFolds = [](gsMultiPatch<T>& m,
                               std::vector<size_t>* badDetOut = nullptr,
                               bool* hasSignFlipOut = nullptr) -> int {
        return repairMultiPatchMicroFolds(m, false, badDetOut, hasSignFlipOut);
    };

    const size_t initP = mp.nPatches();
    const auto tStart = std::chrono::steady_clock::now();
    const int maxTrials = std::max(0, static_cast<int>(m_options.getInt("PolychordCollapseMaxTrials")));
    const double maxSec = static_cast<double>(m_options.getReal("PolychordCollapseMaxSeconds"));
    T curScore = evalLayoutScore(mp, wP, wAng, wThin, wGrade, wJac);
    int nAccepted = 0, nTrials = 0;
    int rotRoundsUsed = 0;
    const int maxRotRounds = 4;
    auto sortCandTuple = [](std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& vec) {
        std::sort(vec.begin(), vec.end(),
                  [](const std::tuple<T, int, int, gsMultiPatch<T>>& a,
                     const std::tuple<T, int, int, gsMultiPatch<T>>& b) {
                      if (std::abs(std::get<0>(a) - std::get<0>(b)) > T(1e-12))
                          return std::get<0>(a) > std::get<0>(b);
                      if (std::get<1>(a) != std::get<1>(b))
                          return std::get<1>(a) > std::get<1>(b);
                      return std::get<2>(a) < std::get<2>(b);
                  });
    };

    while (nTrials < maxTrials && mp.nPatches() > 2) {
        double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count();
        if (elapsed >= maxSec) break;

        mp.computeTopology(T(1e-4), false, false);
        const size_t oldBnd = mp.nBoundary();
        const size_t oldP = mp.nPatches();
        const int oldDupPairs = countDupInterfacePairs(mp);
        T oldMinA = T(0), oldMaxA = T(180);
        evalAngleBounds(mp, oldMinA, oldMaxA);
        const T minAFloor = (oldMinA >= T(25.0)) ? T(25.0) : (oldMinA - T(1.0));
        const T maxACeil  = std::max(oldMaxA, T(150.0)) + T(1.5);

        PcTopo<T> topo;
        if (!pcBuildTopo(mp, topo)) break;
        const int oldORings = countORingsFromTopo(topo);

        std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> oringCands;
        if (doORing && oldORings > 0 && checkPerOp > 0) {
            const int maxORing = std::max(checkPerOp, 10);
            buildORingCavityReblockCandidatesFromTopo(
                m_domain, mp, topo, m_degree, smoothJointTol, oringCands, maxORing, hasHoles);
            sortCandTuple(oringCands);
            if (static_cast<int>(oringCands.size()) > maxORing) oringCands.resize(maxORing);
        }

        std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> sheetCands;
        buildPolychordCollapseCandidatesFromTopo(mp, topo, m_degree, smoothJointTol, sheetCands, 24, hasHoles);
        sortCandTuple(sheetCands);
        if (sheetCands.size() > 24) sheetCands.resize(24);

        std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> diagCands;
        if (doDiag && checkPerOp > 0) {
            buildDiagonalCollapseCandidatesFromTopo(mp, topo, m_degree, smoothJointTol, diagCands, checkPerOp, hasHoles);
            sortCandTuple(diagCands);
            if (static_cast<int>(diagCands.size()) > checkPerOp) diagCands.resize(checkPerOp);
        }

        std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> sepCands;
        if (doSep && checkPerOp > 0) {
            buildSeparatrixRemovalCandidatesFromTopo(mp, topo, m_degree, smoothJointTol, sepCands, checkPerOp, hasHoles);
            sortCandTuple(sepCands);
            if (static_cast<int>(sepCands.size()) > checkPerOp) sepCands.resize(checkPerOp);
        }

        std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> vtrimCands;
        if (doVTrim && checkPerOp > 0) {
            const int maxVTrim = std::min(checkPerOp, 4);
            buildVertexTrimCollapseCandidatesFromTopo(mp, topo, m_degree, smoothJointTol, vtrimCands, maxVTrim, hasHoles);
            sortCandTuple(vtrimCands);
            if (static_cast<int>(vtrimCands.size()) > maxVTrim) vtrimCands.resize(maxVTrim);
        }

        std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> cands;
        cands.reserve(oringCands.size() + sheetCands.size() + diagCands.size() + sepCands.size() + vtrimCands.size());
        for (auto& item : oringCands) cands.push_back(give(item));
        for (auto& item : sheetCands) cands.push_back(give(item));
        for (auto& item : diagCands)  cands.push_back(give(item));
        for (auto& item : sepCands)   cands.push_back(give(item));
        for (auto& item : vtrimCands) cands.push_back(give(item));

        bool hasBest = false;
        T bestScore = curScore - T(0.25);
        gsMultiPatch<T> bestMp;

        auto evalCandList = [&](std::vector<std::tuple<T, int, int, gsMultiPatch<T>>>& list) {
            const size_t nCheck = list.size();
            for (size_t ci = 0; ci < nCheck && nTrials < maxTrials; ++ci) {
                elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() - tStart).count();
                if (elapsed >= maxSec) break;
                ++nTrials;

                const int candVar = std::get<2>(list[ci]);
                const size_t maxAllowedBnd = (candVar == 43) ? (oldBnd + 2) : oldBnd;
                gsMultiPatch<T> c = give(std::get<3>(list[ci]));

                // Cheap topological rejections before expensive harmonization/relaxation/Winslow/coupled solves
                if (2 * c.nInterfaces() + c.nBoundary() != 4 * c.nPatches() || c.nBoundary() > maxAllowedBnd)
                    continue;
                if (hasHoles && c.nPatches() < 4 && c.nPatches() < oldP)
                    continue;
                if (countDupInterfacePairs(c) > oldDupPairs)
                    continue;

                harmonizeMultiPatchKnots(c);
                int negPre = repairMicroFolds(c);
                if (c.nPatches() >= 2)
                    relaxInteriorVertices(c, 8);
                if (negPre > 0)
                    repairMicroFolds(c);
                optimizeWinslowBarrier(c);
                if (c.nPatches() >= 2 && c.nPatches() <= 140)
                    optimizeCoupledInterfacesAndInteriors(c, T(1e-7), 18, true);
                relaxInteriorVertices(c, 4);
                relaxBadCornerAngles(c, effMinAng, effMaxAng, 6);

                std::vector<size_t> badDet;
                bool hasSignFlip = false;
                repairMicroFolds(c, &badDet, &hasSignFlip);
                if (badDet.size() > 3 && hasSignFlip)
                    continue;

                // Targeted knot-insertion + harmonic/Winslow rescue when 1..3 patches remain folded
                if (!badDet.empty() && badDet.size() <= 3) {
                    for (size_t p : badDet) {
                        if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&c.patch(p))) {
                            for (int d = 0; d < 2; ++d)
                                if (tb->knots(d).unique().size() < 3)
                                    tb->insertKnot(T(0.5), d, 1);
                            quickHarmonicPatchRepair(*tb, T(1e-7));
                            polishSinglePatchWinslow(*tb, T(1e-6));
                        }
                    }
                    harmonizeMultiPatchKnots(c);
                    if (c.nPatches() >= 2 && c.nPatches() <= 140)
                        optimizeCoupledInterfacesAndInteriors(c, T(1e-7), 12, true);
                    repairMicroFolds(c, &badDet, &hasSignFlip);
                }

                bool flipped = gsASG1LocalFitter<T>::unifyPatchOrientations(c);
                c.computeTopology(T(1e-4), false, false);

                if (2 * c.nInterfaces() + c.nBoundary() != 4 * c.nPatches() || c.nBoundary() > maxAllowedBnd)
                    continue;
                if (hasHoles && c.nPatches() < 4 && c.nPatches() < oldP)
                    continue;
                if (countDupInterfacePairs(c) > oldDupPairs)
                    continue;
                if (flipped || !badDet.empty()) {
                    bool posOk = true;
                    for (size_t p = 0; p < c.nPatches(); ++p) {
                        if (!isPatchDetSingleSign(c.patch(p), 21, T(1e-7)) ||
                            evalPatchMinDetDense(c.patch(p), 49) <= T(1e-8)) {
                            posOk = false;
                            break;
                        }
                    }
                    if (!posOk)
                        continue;
                }

                T cMinA = T(0), cMaxA = T(180);
                evalAngleBounds(c, cMinA, cMaxA);
                if (cMinA < minAFloor || cMaxA > maxACeil)
                    continue;
                T cScore = evalLayoutScore(c, wP, wAng, wThin, wGrade, wJac);
                const bool isORingCand = (candVar >= 40 && candVar <= 44);
                if (isORingCand && countORingsMP(c) >= oldORings)
                    continue;
                const T reqDrop = isORingCand ? T(0.10) : T(0.25);
                if (cScore >= curScore - reqDrop || (hasBest && cScore >= bestScore))
                    continue;
                std::string vErr;
                if (!validateMultiPatch(m_domain, c, T(1e-4), &vErr, effMinAng, effMaxAng))
                    continue;

                hasBest = true;
                bestScore = cScore;
                bestMp = give(c);
            }
        };

        if (!cands.empty())
            evalCandList(cands);

        if (!hasBest && doRot && checkPerOp > 0 && rotRoundsUsed < maxRotRounds) {
            std::vector<std::tuple<T, int, int, gsMultiPatch<T>>> rotCands;
            const int maxRot = std::min(checkPerOp, 6);
            buildEdgeRotateCandidatesFromTopo(mp, topo, m_degree, smoothJointTol, rotCands, maxRot);
            sortCandTuple(rotCands);
            if (static_cast<int>(rotCands.size()) > maxRot) rotCands.resize(maxRot);
            if (!rotCands.empty()) {
                ++rotRoundsUsed;
                evalCandList(rotCands);
            }
        }
        if (!hasBest) break;
        mp = give(bestMp);
        curScore = bestScore;
        ++nAccepted;
    }

    (void)initP;
    return (nAccepted > 0);
}

template <class T>
bool gsPatchSplitter<T>::lightPostProcess(gsMultiPatch<T>& mp, double collapseMaxSec)
{
    if (mp.nPatches() == 0) return false;
    bool changed = false;

    auto multiPatchMinDetDense = [](const gsMultiPatch<T>& m) -> T {
        T gMin = std::numeric_limits<T>::max();
        for (size_t p = 0; p < m.nPatches(); ++p)
            gMin = std::min(gMin, internal_splitter::evalPatchMinDetDense(m.patch(p), 49));
        return gMin;
    };

    if (m_hasDomain && !m_hasInputMp && mp.nPatches() > 2) {
        gsMultiPatch<T> cand(mp);
        if (reducePolychordStrips(cand) && cand.nPatches() < mp.nPatches()) {
            gsASG1LocalFitter<T>::unifyPatchOrientations(cand);
            cand.computeTopology(T(1e-4), false, false);
            for (size_t p = 0; p < cand.nPatches(); ++p) {
                if (internal_splitter::evalPatchMinDetDense(cand.patch(p), 49) <= T(1e-8)) {
                    if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&cand.patch(p)))
                        internal_splitter::quickHarmonicPatchRepair(*tb, T(1e-7));
                }
            }
            T minDet = multiPatchMinDetDense(cand);
            T maxBdrDist = 0;
            bool bdrOk = verifyBoundaryMatch(m_domain, cand, T(1e-4), &maxBdrDist);
            if (minDet > T(1e-8) && bdrOk) {
                mp = give(cand);
                changed = true;
            }
        }
    }

    if (m_hasDomain && !m_hasInputMp && m_options.getSwitch("PolychordCollapse") && mp.nPatches() > 2) {
        const T oldMaxSec = static_cast<T>(m_options.getReal("PolychordCollapseMaxSeconds"));
        m_options.setReal("PolychordCollapseMaxSeconds", static_cast<T>(collapseMaxSec));
        const bool didCollapse = simplifyLayoutByPolychordCollapse(mp);
        m_options.setReal("PolychordCollapseMaxSeconds", oldMaxSec);
        if (didCollapse)
            changed = true;
    }

    return changed;
}

template <class T>
bool gsPatchSplitter<T>::postProcessSplit(gsMultiPatch<T>& mp)
{
    if (mp.nPatches() == 0) return false;
    bool changed = false;

    auto multiPatchMinDetDense = [](const gsMultiPatch<T>& m) -> T {
        T gMin = std::numeric_limits<T>::max();
        for (size_t p = 0; p < m.nPatches(); ++p)
            gMin = std::min(gMin, internal_splitter::evalPatchMinDetDense(m.patch(p), 49));
        return gMin;
    };

    if (!m_poolCollapsed) {
        if (lightPostProcess(mp, static_cast<double>(m_options.getReal("PolychordCollapseMaxSeconds"))))
            changed = true;
    }

    gsMultiPatch<T> preOpt(mp);
    T preMinDet = multiPatchMinDetDense(preOpt);

    // Phase 1: Jointly optimize curved interior interfaces, 2D interior vertices, and CAD boundary splits
    if (mp.nPatches() >= 2) {
        gsMultiPatch<T> cCand(mp);
        if (optimizeCoupledInterfacesAndInteriors(cCand, T(1e-7), 24, true, true)) {
            T cMinDet = multiPatchMinDetDense(cCand);
            T maxBdrDist = 0;
            bool bdrOk = (!m_hasDomain) || verifyBoundaryMatch(m_domain, cCand, T(1e-4), &maxBdrDist);
            if (bdrOk && ((preMinDet > T(1e-8) && cMinDet >= T(0.92) * preMinDet) ||
                          (preMinDet <= T(1e-8) && cMinDet > preMinDet))) {
                mp = give(cCand);
                changed = true;
            }
        }
    }

    // Repair any patch with a hidden micro-fold on the dense 49x49 grid
    for (size_t p = 0; p < mp.nPatches(); ++p) {
        T pMin = internal_splitter::evalPatchMinDetDense(mp.patch(p), 49);
        if (pMin <= T(1e-7)) {
            if (auto* tb = dynamic_cast<gsTensorBSpline<2, T>*>(&mp.patch(p))) {
                gsMatrix<T> saveC = tb->coefs();
                internal_splitter::quickHarmonicPatchRepair(*tb, T(1e-7));
                T pAfter = internal_splitter::evalPatchMinDetDense(*tb, 49);
                if (pAfter < pMin)
                    tb->coefs() = saveC;
                else if (pAfter > pMin)
                    changed = true;
            }
        }
    }

    gsASG1LocalFitter<T>::unifyPatchOrientations(mp);
    mp.computeTopology(T(1e-4), false, false);
    T postMinDet = multiPatchMinDetDense(mp);
    if (preMinDet > T(1e-8) && postMinDet <= T(1e-8)) {
        mp = give(preOpt);
    }
    return changed;
}

template <class T>
void gsPatchSplitter<T>::exportParaviewMultiPatch(const gsMultiPatch<T>& mp,
                                                  const std::string& filename_prefix,
                                                  unsigned samplesPerEdge,
                                                  bool exportKnots)
{
    const size_t nP = mp.nPatches();
    if (nP == 0) return;

    gsMultiPatch<T> workMp(mp);
    workMp.computeTopology(T(1e-4), false, false);

    // Map (patch, side) -> true if exterior/hole domain boundary
    std::set<std::pair<int, int>> domainBoundarySides;
    for (auto it = workMp.bBegin(); it != workMp.bEnd(); ++it) {
        domainBoundarySides.insert({static_cast<int>(it->patch), static_cast<int>(it->side().index())});
    }

    // Choose smooth adaptive sampling per edge
    unsigned baseSegs = 24;
    if (samplesPerEdge > 0) {
        baseSegs = std::max(8u, std::min(64u, samplesPerEdge));
    } else if (nP > 150) {
        baseSegs = 12;
    } else if (nP > 64) {
        baseSegs = 16;
    } else if (nP > 24) {
        baseSegs = 20;
    }

    std::vector<unsigned> patchNu(nP, baseSegs), patchNv(nP, baseSegs);
    if (samplesPerEdge == 0) {
        auto edgeNeedsBoost = [](const gsGeometry<T>& patch, bool alongU, T fixedParam) -> bool {
            gsMatrix<T> ab = patch.parameterRange();
            T u0 = ab(0, 0), u1 = ab(0, 1), v0 = ab(1, 0), v1 = ab(1, 1);
            const int M = 9;
            gsMatrix<T> uv(2, M);
            for (int k = 0; k < M; ++k) {
                T s = static_cast<T>(k) / static_cast<T>(M - 1);
                if (alongU) {
                    uv(0, k) = u0 + s * (u1 - u0);
                    uv(1, k) = v0 + fixedParam * (v1 - v0);
                } else {
                    uv(0, k) = u0 + fixedParam * (u1 - u0);
                    uv(1, k) = v0 + s * (v1 - v0);
                }
            }
            gsMatrix<T> pts = patch.eval(uv);
            T x0 = pts(0, 0), y0 = pts(1, 0);
            T x1 = pts(0, M - 1), y1 = pts(1, M - 1);
            T chord = std::hypot(x1 - x0, y1 - y0);
            if (chord <= T(1e-12)) return false;
            T maxDev = T(0);
            for (int k = 1; k < M - 1; ++k) {
                T dx = pts(0, k) - x0, dy = pts(1, k) - y0;
                T dist = std::abs(dx * (y1 - y0) - dy * (x1 - x0)) / chord;
                if (dist > maxDev) maxDev = dist;
            }
            return (maxDev > T(4e-3) * chord);
        };
        for (size_t p = 0; p < nP; ++p) {
            const auto& patch = workMp.patch(p);
            if (edgeNeedsBoost(patch, true, T(0)) || edgeNeedsBoost(patch, true, T(1)))
                patchNu[p] = std::max(patchNu[p], 20u);
            if (edgeNeedsBoost(patch, false, T(0)) || edgeNeedsBoost(patch, false, T(1)))
                patchNv[p] = std::max(patchNv[p], 20u);
        }
    }

    // 1. Build merged VTU UnstructuredGrid of smooth quads with PatchID, JacobianDet, ScaledJacobian
    std::vector<T> ptCoords;
    std::vector<int> quadConn;
    std::vector<int> cellPatchId;
    std::vector<T> cellDetJ;
    std::vector<T> cellScaledJ;

    // 2. Build merged VTP PolyData of smooth patch boundary polylines
    std::vector<T> bndCoords;
    std::vector<std::vector<int>> bndLines;
    std::vector<int> bndPatchId;
    std::vector<int> bndIsDomain;

    size_t estPts = 0, estCells = 0;
    for (size_t p = 0; p < nP; ++p) {
        estPts += (patchNu[p] + 1) * (patchNv[p] + 1);
        estCells += patchNu[p] * patchNv[p];
    }
    ptCoords.reserve(estPts * 3);
    quadConn.reserve(estCells * 4);
    cellPatchId.reserve(estCells);
    cellDetJ.reserve(estCells);
    cellScaledJ.reserve(estCells);

    for (size_t p = 0; p < nP; ++p) {
        const auto& patch = workMp.patch(p);
        const unsigned nu = patchNu[p];
        const unsigned nv = patchNv[p];
        const unsigned nx = nu + 1;
        const unsigned ny = nv + 1;

        gsMatrix<T> ab = patch.parameterRange();
        T u0 = ab(0, 0), u1 = ab(0, 1);
        T v0 = ab(1, 0), v1 = ab(1, 1);

        gsMatrix<T> uv(2, nx * ny);
        for (unsigned j = 0; j < ny; ++j) {
            T v = v0 + (v1 - v0) * static_cast<T>(j) / static_cast<T>(nv);
            for (unsigned i = 0; i < nx; ++i) {
                T u = u0 + (u1 - u0) * static_cast<T>(i) / static_cast<T>(nu);
                uv(0, i + j * nx) = u;
                uv(1, i + j * nx) = v;
            }
        }
        gsMatrix<T> evalPts = patch.eval(uv);
        const int gDim = static_cast<int>(evalPts.rows());
        const int basePt = static_cast<int>(ptCoords.size() / 3);
        for (index_t k = 0; k < evalPts.cols(); ++k) {
            ptCoords.push_back(evalPts(0, k));
            ptCoords.push_back(gDim > 1 ? evalPts(1, k) : T(0));
            ptCoords.push_back(gDim > 2 ? evalPts(2, k) : T(0));
        }

        // Evaluate Jacobians at cell midpoints
        gsMatrix<T> uvMid(2, nu * nv);
        for (unsigned j = 0; j < nv; ++j) {
            T vm = v0 + (v1 - v0) * (static_cast<T>(j) + T(0.5)) / static_cast<T>(nv);
            for (unsigned i = 0; i < nu; ++i) {
                T um = u0 + (u1 - u0) * (static_cast<T>(i) + T(0.5)) / static_cast<T>(nu);
                uvMid(0, i + j * nu) = um;
                uvMid(1, i + j * nu) = vm;
            }
        }
        gsMatrix<T> jacAll = patch.jacobian(uvMid);

        for (unsigned j = 0; j < nv; ++j) {
            for (unsigned i = 0; i < nu; ++i) {
                int c00 = basePt + static_cast<int>(i + j * nx);
                int c10 = basePt + static_cast<int>((i + 1) + j * nx);
                int c11 = basePt + static_cast<int>((i + 1) + (j + 1) * nx);
                int c01 = basePt + static_cast<int>(i + (j + 1) * nx);
                quadConn.push_back(c00);
                quadConn.push_back(c10);
                quadConn.push_back(c11);
                quadConn.push_back(c01);

                const index_t cid = static_cast<index_t>(i + j * nu);
                T j00 = jacAll(0, 2 * cid);
                T j01 = jacAll(0, 2 * cid + 1);
                T j10 = jacAll(1, 2 * cid);
                T j11 = jacAll(1, 2 * cid + 1);
                T det = j00 * j11 - j10 * j01;
                T n1 = std::hypot(j00, j10);
                T n2 = std::hypot(j01, j11);
                T sj = (n1 * n2 > T(1e-18)) ? (det / (n1 * n2)) : T(0);

                cellPatchId.push_back(static_cast<int>(p));
                cellDetJ.push_back(det);
                cellScaledJ.push_back(sj);
            }
        }

        // Extract the 4 exact boundary polylines using the identical grid points
        auto pushBndPolyline = [&](const std::vector<index_t>& localIdx, boxSide side) {
            std::vector<int> line;
            line.reserve(localIdx.size());
            for (index_t k : localIdx) {
                int idx = static_cast<int>(bndCoords.size() / 3);
                bndCoords.push_back(evalPts(0, k));
                bndCoords.push_back(gDim > 1 ? evalPts(1, k) : T(0));
                bndCoords.push_back(gDim > 2 ? evalPts(2, k) : T(0));
                line.push_back(idx);
            }
            bndLines.push_back(std::move(line));
            bndPatchId.push_back(static_cast<int>(p));
            int isDom = domainBoundarySides.count({static_cast<int>(p), static_cast<int>(side.index())}) ? 1 : 0;
            bndIsDomain.push_back(isDom);
        };

        std::vector<index_t> southIdx(nx), northIdx(nx), westIdx(ny), eastIdx(ny);
        for (unsigned i = 0; i < nx; ++i) {
            southIdx[i] = static_cast<index_t>(i);
            northIdx[i] = static_cast<index_t>(i + nv * nx);
        }
        for (unsigned j = 0; j < ny; ++j) {
            westIdx[j] = static_cast<index_t>(j * nx);
            eastIdx[j] = static_cast<index_t>(nu + j * nx);
        }
        pushBndPolyline(southIdx, boundary::south);
        pushBndPolyline(eastIdx,  boundary::east);
        pushBndPolyline(northIdx, boundary::north);
        pushBndPolyline(westIdx,  boundary::west);
    }

    const std::string dir  = gsFileManager::getPath(filename_prefix);
    const std::string stem = gsFileManager::getBasename(filename_prefix);
    if (!dir.empty()) gsFileManager::mkdir(dir);

    const std::string vtuPath = filename_prefix + "_patches.vtu";
    const std::string vtpPath = filename_prefix + "_boundaries.vtp";
    const std::string pvdPath = filename_prefix + ".pvd";

    // Write <prefix>_patches.vtu
    {
        const size_t numPts = ptCoords.size() / 3;
        const size_t numCells = cellPatchId.size();
        std::ofstream f(vtuPath.c_str());
        f << std::fixed << std::setprecision(12);
        f << "<?xml version=\"1.0\"?>\n"
          << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
          << "  <UnstructuredGrid>\n"
          << "    <Piece NumberOfPoints=\"" << numPts << "\" NumberOfCells=\"" << numCells << "\">\n"
          << "      <Points>\n"
          << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (size_t i = 0; i < numPts; ++i)
            f << ptCoords[3 * i] << " " << ptCoords[3 * i + 1] << " " << ptCoords[3 * i + 2] << "\n";
        f << "        </DataArray>\n"
          << "      </Points>\n"
          << "      <Cells>\n"
          << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
        for (size_t c = 0; c < numCells; ++c)
            f << quadConn[4 * c] << " " << quadConn[4 * c + 1] << " "
              << quadConn[4 * c + 2] << " " << quadConn[4 * c + 3] << "\n";
        f << "        </DataArray>\n"
          << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
        for (size_t c = 1; c <= numCells; ++c)
            f << (4 * c) << ((c % 16 == 0) ? "\n" : " ");
        f << "\n        </DataArray>\n"
          << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
        for (size_t c = 0; c < numCells; ++c)
            f << "9" << (((c + 1) % 32 == 0) ? "\n" : " ");
        f << "\n        </DataArray>\n"
          << "      </Cells>\n"
          << "      <CellData Scalars=\"PatchID\">\n"
          << "        <DataArray type=\"Int32\" Name=\"PatchID\" format=\"ascii\">\n";
        for (size_t c = 0; c < numCells; ++c)
            f << cellPatchId[c] << (((c + 1) % 32 == 0) ? "\n" : " ");
        f << "\n        </DataArray>\n"
          << "        <DataArray type=\"Float64\" Name=\"JacobianDet\" format=\"ascii\">\n";
        for (size_t c = 0; c < numCells; ++c)
            f << cellDetJ[c] << (((c + 1) % 8 == 0) ? "\n" : " ");
        f << "\n        </DataArray>\n"
          << "        <DataArray type=\"Float64\" Name=\"ScaledJacobian\" format=\"ascii\">\n";
        for (size_t c = 0; c < numCells; ++c)
            f << cellScaledJ[c] << (((c + 1) % 8 == 0) ? "\n" : " ");
        f << "\n        </DataArray>\n"
          << "      </CellData>\n"
          << "    </Piece>\n"
          << "  </UnstructuredGrid>\n"
          << "</VTKFile>\n";
    }

    // Write <prefix>_boundaries.vtp
    {
        const size_t numPts = bndCoords.size() / 3;
        const size_t numLines = bndLines.size();
        std::ofstream f(vtpPath.c_str());
        f << std::fixed << std::setprecision(12);
        f << "<?xml version=\"1.0\"?>\n"
          << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
          << "  <PolyData>\n"
          << "    <Piece NumberOfPoints=\"" << numPts << "\" NumberOfVerts=\"0\" NumberOfLines=\""
          << numLines << "\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n"
          << "      <Points>\n"
          << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (size_t i = 0; i < numPts; ++i)
            f << bndCoords[3 * i] << " " << bndCoords[3 * i + 1] << " " << bndCoords[3 * i + 2] << "\n";
        f << "        </DataArray>\n"
          << "      </Points>\n"
          << "      <Lines>\n"
          << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
        for (const auto& line : bndLines) {
            for (int v : line) f << v << " ";
            f << "\n";
        }
        f << "        </DataArray>\n"
          << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
        size_t off = 0;
        for (size_t i = 0; i < numLines; ++i) {
            off += bndLines[i].size();
            f << off << (((i + 1) % 16 == 0) ? "\n" : " ");
        }
        f << "\n        </DataArray>\n"
          << "      </Lines>\n"
          << "      <CellData Scalars=\"IsDomainBoundary\">\n"
          << "        <DataArray type=\"Int32\" Name=\"IsDomainBoundary\" format=\"ascii\">\n";
        for (size_t i = 0; i < numLines; ++i)
            f << bndIsDomain[i] << (((i + 1) % 32 == 0) ? "\n" : " ");
        f << "\n        </DataArray>\n"
          << "        <DataArray type=\"Int32\" Name=\"PatchID\" format=\"ascii\">\n";
        for (size_t i = 0; i < numLines; ++i)
            f << bndPatchId[i] << (((i + 1) % 32 == 0) ? "\n" : " ");
        f << "\n        </DataArray>\n"
          << "      </CellData>\n"
          << "    </Piece>\n"
          << "  </PolyData>\n"
          << "</VTKFile>\n";
    }

    // Optional standalone IGA knot mesh (<prefix>_knots.vtp) — not added to .pvd by default to keep ParaView view uncluttered
    if (exportKnots) {
        std::vector<T> kCoords;
        std::vector<std::vector<int>> kLines;
        for (size_t p = 0; p < nP; ++p) {
            const auto* tb = dynamic_cast<const gsTensorBSpline<2, T>*>(&workMp.patch(p));
            if (!tb) continue;
            auto uKnots = tb->knots(0).unique();
            auto vKnots = tb->knots(1).unique();
            const unsigned nSamples = 16;
            T u0 = uKnots.front(), u1 = uKnots.back();
            T v0 = vKnots.front(), v1 = vKnots.back();
            for (size_t iu = 1; iu + 1 < uKnots.size(); ++iu) {
                gsMatrix<T> uv(2, nSamples + 1);
                for (unsigned k = 0; k <= nSamples; ++k) {
                    uv(0, k) = uKnots[iu];
                    uv(1, k) = v0 + (v1 - v0) * static_cast<T>(k) / static_cast<T>(nSamples);
                }
                gsMatrix<T> ev = tb->eval(uv);
                std::vector<int> ln;
                ln.reserve(nSamples + 1);
                for (unsigned k = 0; k <= nSamples; ++k) {
                    int idx = static_cast<int>(kCoords.size() / 3);
                    kCoords.push_back(ev(0, k));
                    kCoords.push_back(ev.rows() > 1 ? ev(1, k) : T(0));
                    kCoords.push_back(ev.rows() > 2 ? ev(2, k) : T(0));
                    ln.push_back(idx);
                }
                kLines.push_back(std::move(ln));
            }
            for (size_t iv = 1; iv + 1 < vKnots.size(); ++iv) {
                gsMatrix<T> uv(2, nSamples + 1);
                for (unsigned k = 0; k <= nSamples; ++k) {
                    uv(0, k) = u0 + (u1 - u0) * static_cast<T>(k) / static_cast<T>(nSamples);
                    uv(1, k) = vKnots[iv];
                }
                gsMatrix<T> ev = tb->eval(uv);
                std::vector<int> ln;
                ln.reserve(nSamples + 1);
                for (unsigned k = 0; k <= nSamples; ++k) {
                    int idx = static_cast<int>(kCoords.size() / 3);
                    kCoords.push_back(ev(0, k));
                    kCoords.push_back(ev.rows() > 1 ? ev(1, k) : T(0));
                    kCoords.push_back(ev.rows() > 2 ? ev(2, k) : T(0));
                    ln.push_back(idx);
                }
                kLines.push_back(std::move(ln));
            }
        }
        const std::string knotsPath = filename_prefix + "_knots.vtp";
        const size_t numPts = kCoords.size() / 3;
        const size_t numLines = kLines.size();
        std::ofstream f(knotsPath.c_str());
        f << std::fixed << std::setprecision(12);
        f << "<?xml version=\"1.0\"?>\n"
          << "<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
          << "  <PolyData>\n"
          << "    <Piece NumberOfPoints=\"" << numPts << "\" NumberOfVerts=\"0\" NumberOfLines=\""
          << numLines << "\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n"
          << "      <Points>\n"
          << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (size_t i = 0; i < numPts; ++i)
            f << kCoords[3 * i] << " " << kCoords[3 * i + 1] << " " << kCoords[3 * i + 2] << "\n";
        f << "        </DataArray>\n"
          << "      </Points>\n"
          << "      <Lines>\n"
          << "        <DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
        for (const auto& line : kLines) {
            for (int v : line) f << v << " ";
            f << "\n";
        }
        f << "        </DataArray>\n"
          << "        <DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
        size_t off = 0;
        for (size_t i = 0; i < numLines; ++i) {
            off += kLines[i].size();
            f << off << (((i + 1) % 16 == 0) ? "\n" : " ");
        }
        f << "\n        </DataArray>\n"
          << "      </Lines>\n"
          << "    </Piece>\n"
          << "  </PolyData>\n"
          << "</VTKFile>\n";
    }

    // Write clean ParaView Collection <prefix>.pvd with explicit timestep, group, name, part
    {
        std::ofstream pvd(pvdPath.c_str());
        pvd << "<?xml version=\"1.0\"?>\n"
            << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
            << "  <Collection>\n"
            << "    <DataSet timestep=\"0\" group=\"patches\" name=\"Patches\" part=\"0\" file=\"" << stem << "_patches.vtu\"/>\n"
            << "    <DataSet timestep=\"0\" group=\"patch_boundaries\" name=\"PatchBoundaries\" part=\"1\" file=\"" << stem << "_boundaries.vtp\"/>\n"
            << "  </Collection>\n"
            << "</VTKFile>\n";
    }
}

template <class T>
void gsPatchSplitter<T>::exportParaview(const std::string& filename_prefix, unsigned npts) const
{
    if (m_bestCandidate.multiPatch.nPatches() > 0) {
        unsigned edgeSamples = (npts == 900) ? 0u : static_cast<unsigned>(std::max(8.0, std::round(std::sqrt(static_cast<double>(npts)))));
        exportParaviewMultiPatch(m_bestCandidate.multiPatch, filename_prefix, edgeSamples, false);
    }
}

} // namespace gismo
