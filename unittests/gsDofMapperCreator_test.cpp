/** @file gsDofMapperCreator_test.cpp

    @brief Tests for gismo::createMapper (gsAssembler/gsDofMapperCreator.h)

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): M.M. Hodzelmans
**/

#include "gismo_unittest.h"
#include <gsAssembler/gsDofMapperCreator.h>
#include <gsMSplines/gsMappedBasis.h>

using namespace gismo;

namespace {

// 2 unit squares side by side, one interface (patch0 east <-> patch1 west).
// Degree elevated + refined so that the interface carries several dofs.
gsMultiBasis<real_t> twoPatchBasis()
{
    gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1, 1.0);
    gsMultiBasis<real_t> mb(mp);
    mb.degreeElevate(1);   // bilinear -> biquadratic
    mb.uniformRefine(3);
    return mb;
}

// Replays the conforming loop of createMapper: number of identified dof pairs
// over all (non-contact) interfaces of the given topology.
index_t countMatchedPairs(const gsMultiBasis<real_t> & mb, const gsBoxTopology & topology)
{
    index_t nMatched = 0;
    gsMatrix<index_t> b1, b2;
    for (gsBoxTopology::const_iiterator it = topology.iBegin(); it != topology.iEnd(); ++it)
    {
        if (it->type() == interaction::contact) continue;
        const gsBasis<real_t> & basis1 = mb.basis(it->first().patch);
        const gsBasis<real_t> & basis2 = mb.basis(it->second().patch);
        basis1.matchWith(*it, basis2, b1, b2);
        nMatched += b1.rows();
    }
    return nMatched;
}

} // anonymous namespace


SUITE(gsDofMapperCreator_test)
{

// 1. Single gsBasis, several components: plain identity mapper.
TEST(single_basis)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();
    const gsBasis<real_t> & b = mb.basis(0);

    gsDofMapper m = createMapper(b, 2);
    m.finalize();

    CHECK_EQUAL(1u, (unsigned)m.numPatches());
    CHECK_EQUAL(static_cast<index_t>(b.size()*2), m.size());
    CHECK_EQUAL(m.size(), m.freeSize());
    CHECK_EQUAL(0, m.boundarySize());
    CHECK_EQUAL(0, m.coupledSize());
    CHECK(m.isPermutation());

    // Parity with the surviving gsDofMapper constructor
    gsVector<index_t> sz(1);
    sz[0] = b.size();
    gsDofMapper ref(sz, 2);
    ref.finalize();

    CHECK_EQUAL(ref.size()        , m.size()        );
    CHECK_EQUAL(ref.freeSize()    , m.freeSize()    );
    CHECK_EQUAL(ref.boundarySize(), m.boundarySize());
    CHECK_EQUAL((unsigned)ref.numPatches(), (unsigned)m.numPatches());
}

// 2. Multipatch, conforming == false: nothing is identified.
TEST(multipatch_nonconforming)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();

    gsDofMapper m = createMapper(mb, 1, /*conforming=*/false, /*finalize=*/true);

    CHECK_EQUAL(static_cast<index_t>(mb.totalSize()), m.size());
    CHECK_EQUAL(0, m.coupledSize());
}

// 3. Multipatch, conforming == true: exactly the matchWith pairs are identified.
TEST(multipatch_conforming)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();

    const index_t nMatched = countMatchedPairs(mb, mb.topology());
    CHECK(nMatched > 0);

    gsDofMapper m = createMapper(mb, 1, /*conforming=*/true, /*finalize=*/true);

    CHECK_EQUAL(static_cast<index_t>(mb.totalSize()) - nMatched, m.size());
    CHECK(m.size() < static_cast<index_t>(mb.totalSize()));
    CHECK(m.coupledSize() > 0);
}

// 4. The finalize flag (the semantics that differed between the removed
//    gsDofMapper constructors and the removed gsMultiBasis::getMapper).
TEST(finalize_flag)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();

    gsDofMapper mUnfinal = createMapper(mb, 1, true, /*finalize=*/false);
    gsDofMapper mFinal   = createMapper(mb, 1, true, /*finalize=*/true );

    CHECK(!mUnfinal.isFinalized());
    CHECK( mFinal  .isFinalized());

    mUnfinal.finalize();
    CHECK(mUnfinal.isFinalized());
    CHECK_EQUAL(mFinal.size()    , mUnfinal.size()    );
    CHECK_EQUAL(mFinal.freeSize(), mUnfinal.freeSize());
}

// 5. Dirichlet boundary conditions are eliminated.
TEST(dirichlet_elimination)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();

    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west, condition_type::dirichlet, &g);

    gsDofMapper m = createMapper(mb, bc, 1, 0, /*conforming=*/true, /*finalize=*/true);

    const index_t nb = mb.basis(0).boundary(boundary::west).rows();
    CHECK(nb > 0);
    CHECK_EQUAL(nb, m.boundarySize());
    CHECK_EQUAL(m.size() - m.boundarySize(), m.freeSize());
}

// 6. Contact interfaces must NOT be glued by the conforming loop.
TEST(contact_interface_skipped)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();
    CHECK_EQUAL(1u, (unsigned)mb.topology().nInterfaces());

    const boundaryInterface bi0 = *mb.topology().iBegin();

    // (a) contact interface: nothing may be identified
    gsBoxTopology topoContact(2, static_cast<index_t>(mb.nBases()));
    boundaryInterface biContact = bi0;
    biContact.setAsContact();
    topoContact.addInterface(biContact);
    topoContact.addAutoBoundaries();

    gsDofMapper mContact = createMapper(mb, topoContact, 1, /*conforming=*/true, /*finalize=*/true);
    CHECK_EQUAL(static_cast<index_t>(mb.totalSize()), mContact.size());
    CHECK_EQUAL(0, mContact.coupledSize());

    // (b) control: the very same topology with a conforming interface DOES shrink
    gsBoxTopology topoConf(2, static_cast<index_t>(mb.nBases()));
    topoConf.addInterface(bi0);
    topoConf.addAutoBoundaries();

    gsDofMapper mConf = createMapper(mb, topoConf, 1, /*conforming=*/true, /*finalize=*/true);
    CHECK(mConf.size() < static_cast<index_t>(mb.totalSize()));
    CHECK_EQUAL(static_cast<index_t>(mb.totalSize()) - countMatchedPairs(mb, topoConf),
                mConf.size());
    CHECK(mConf.coupledSize() > 0);
}

// 7. The strategy-enum overload agrees with the boolean form, and drops the
//    boundary conditions for any non-elimination strategy.
TEST(strategy_overload_parity)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();

    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west, condition_type::dirichlet, &g);

    gsDofMapper mElim = createMapper(mb, bc, dirichlet::elimination, iFace::glue, 1, 0, true);
    gsDofMapper mBool = createMapper(mb, bc, 1, 0, /*conforming=*/true, /*finalize=*/true);

    CHECK_EQUAL(mBool.size()        , mElim.size()        );
    CHECK_EQUAL(mBool.freeSize()    , mElim.freeSize()    );
    CHECK_EQUAL(mBool.boundarySize(), mElim.boundarySize());
    CHECK(mElim.boundarySize() > 0); // the bc is really there in this branch

    // Non-elimination strategy: the bc is ignored entirely
    gsDofMapper mNitsche = createMapper(mb, bc, dirichlet::nitsche, iFace::glue, 1, 0, true);
    gsDofMapper mFree    = createMapper(mb, 1, /*conforming=*/true, /*finalize=*/true);

    CHECK_EQUAL(0, mNitsche.boundarySize());
    CHECK_EQUAL(mFree.size()    , mNitsche.size()    );
    CHECK_EQUAL(mFree.freeSize(), mNitsche.freeSize());
}

// 8. unk == -1: all unknown indices are affected by Dirichlet conditions.
TEST(unknown_minus_one)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();
    const index_t nbWest = mb.basis(0).boundary(boundary::west).rows();

    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;

    // Set Dirichlet on patch 0, west boundary for unk=1 (not 0)
    bc.addCondition(0, boundary::west, condition_type::dirichlet, &g, 1);

    // unk == 0: must skip the condition (unknown 0 is not matched)
    gsDofMapper m0 = createMapper(mb, bc, 1, 0, false, true);
    CHECK_EQUAL(0, m0.boundarySize());

    // Add a second condition for unk=3
    bc.addCondition(0, boundary::east, condition_type::dirichlet, &g, 3);
    const index_t nbEast = mb.basis(0).boundary(boundary::east).rows();

    // unk == 1: only eliminates unk=1 (west)
    gsDofMapper m1 = createMapper(mb, bc, 1, 1, false, true);
    CHECK_EQUAL(nbWest, m1.boundarySize());

    // unk == -1: eliminates ALL unknowns (both west and east)
    gsDofMapper mAll = createMapper(mb, bc, 1, -1, false, true);
    CHECK_EQUAL(nbWest + nbEast, mAll.boundarySize());
}

// 8b. Corner conditions with unknown == -1 are a wildcard: they must be
// eliminated regardless of the requested unk, while a corner condition with
// an explicit, different unknown must still be skipped.
TEST(corner_wildcard_unknown)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();
    gsBoundaryConditions<real_t> bc;

    // Wildcard corner (unknown == -1): matches any requested unk.
    bc.addCornerValue(boundary::southwest, 0.5, 0, -1);
    // Explicit unknown == 1 corner: must be skipped when unk == 0.
    bc.addCornerValue(boundary::northwest, 0.5, 0, 1);

    gsDofMapper m0 = createMapper(mb, bc, 1, 0, false, true);
    CHECK_EQUAL(1, m0.boundarySize()); // only the wildcard corner

    gsDofMapper m1 = createMapper(mb, bc, 1, 1, false, true);
    CHECK_EQUAL(2, m1.boundarySize()); // wildcard + explicit unk==1 corner
}

// 9. Multipatch with multiple components: conforming matching per component.
TEST(multipatch_multicomponent_conforming)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();
    const index_t nMatchedSingle = countMatchedPairs(mb, mb.topology());
    CHECK(nMatchedSingle > 0);

    gsDofMapper m = createMapper(mb, 3, true, true);

    CHECK_EQUAL(3 * (static_cast<index_t>(mb.totalSize()) - nMatchedSingle), m.size());
    CHECK_EQUAL(3u, (unsigned)m.componentsSize());
    CHECK(m.coupledSize() > 0);
    // The coupling is replicated per component
    CHECK_EQUAL(3 * nMatchedSingle, m.coupledSize());
}

// 10. gsMappedBasis with Dirichlet BCs exercises the setIdentity path.
TEST(mapped_basis_with_bcs)
{
    auto geom = gsNurbsCreator<real_t>::BSplineSquare(2);
    gsMultiBasis<real_t> mb(geom->basis());
    mb.basis(0).uniformRefine(2);
    const index_t sz = mb.basis(0).size();

    // Create a trivial (identity) mapped basis
    gsSparseMatrix<real_t> ident(sz, sz);
    ident.setIdentity();
    gsMappedBasis<2, real_t> mapB(mb, ident);

    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west, condition_type::dirichlet, &g);

    gsDofMapper m = createMapper(mapB, bc, 1, 0, false, true);

    CHECK_EQUAL(static_cast<index_t>(sz), m.size());
    const index_t nb = mb.basis(0).boundary(boundary::west).rows();
    CHECK_EQUAL(nb, m.boundarySize());
    CHECK_EQUAL(m.size() - m.boundarySize(), m.freeSize());
}

// 11. Primary 7-arg overload called directly with all arguments.
TEST(primary_7arg_overload)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();

    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west, condition_type::dirichlet, &g);

    gsDofMapper m = createMapper(mb, mb.topology(), bc, /*nComp=*/1, /*unk=*/0,
                                 /*conforming=*/true, /*finalize=*/true);

    const index_t nMatched = countMatchedPairs(mb, mb.topology());
    const index_t nb       = mb.basis(0).boundary(boundary::west).rows();
    CHECK(nMatched > 0);
    CHECK(nb       > 0);
    CHECK_EQUAL(static_cast<index_t>(mb.totalSize()) - nMatched, m.size());
    CHECK_EQUAL(nb, m.boundarySize());
    CHECK_EQUAL(m.size() - m.boundarySize(), m.freeSize());
    CHECK(m.coupledSize() > 0);
}

// Regression guard for the defect this refactor fixed.
//
// gsMultiBasis::getMapper(bool conforming, index_t nComp, ...) used to discard its
// `conforming` argument and always build gsDofMapper(*this, topology(), nComp), i.e.
// always glued. So a caller asking for iFace::dg silently got conforming interfaces.
// createMapper must honour conforming = (is == iFace::glue) in BOTH branches.
//
// Without this test the suite cannot distinguish the fix from the bug: every other
// strategy-overload assertion uses iFace::glue, where both behaviours agree.
TEST(strategy_overload_honours_interface_strategy)
{
    gsMultiBasis<real_t> mb = twoPatchBasis();

    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west, condition_type::dirichlet, &g);

    // Non-elimination branch (the one that carried the bug): dg must NOT glue.
    gsDofMapper dgFree   = createMapper(mb, bc, dirichlet::nitsche, iFace::dg  , 1, 0, true);
    gsDofMapper glueFree = createMapper(mb, bc, dirichlet::nitsche, iFace::glue, 1, 0, true);

    CHECK_EQUAL(static_cast<index_t>(mb.totalSize()), dgFree.size());
    CHECK(glueFree.size() < dgFree.size());          // glue really does identify dofs
    CHECK_EQUAL(0, dgFree.coupledSize());            // and dg really does not

    // Elimination branch: dg must not glue either, but the Dirichlet dofs still go.
    gsDofMapper dgElim   = createMapper(mb, bc, dirichlet::elimination, iFace::dg  , 1, 0, true);
    gsDofMapper glueElim = createMapper(mb, bc, dirichlet::elimination, iFace::glue, 1, 0, true);

    CHECK_EQUAL(glueElim.boundarySize(), dgElim.boundarySize());
    CHECK(glueElim.size() < dgElim.size());
    CHECK_EQUAL(0, dgElim.coupledSize());
}

// 12. Per-component bases: component 0 is bilinear (3x3 = 9 dofs per patch),
// component 1 biquadratic (4x4 = 16 per patch). Each component must be
// numbered exactly like the scalar mapper of its own basis.
TEST(per_component_bases)
{
    gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1, 1.0);
    gsMultiBasis<real_t> bP(mp);
    bP.uniformRefine(1);
    gsMultiBasis<real_t> bQ(mp);
    bQ.degreeElevate(1);
    bQ.uniformRefine(1);
    CHECK_EQUAL(9,  bP.basis(0).size());
    CHECK_EQUAL(9,  bP.basis(1).size());
    CHECK_EQUAL(16, bQ.basis(0).size());
    CHECK_EQUAL(16, bQ.basis(1).size());

    // Dirichlet on patch 0 west and patch 1 north, plus a corner value on the
    // north-east corner of patch 0, which lies on neither Dirichlet side
    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west,  condition_type::dirichlet, &g);
    bc.addCondition(1, boundary::north, condition_type::dirichlet, &g);
    bc.addCornerValue(boundary::northeast, 0.0, 0, 0, -1);

    std::vector<const gsFunctionSet<real_t>*> bases;
    bases.push_back(&bP);
    bases.push_back(&bQ);
    gsDofMapper rag = createMapper(bases, bP.topology(), bc, 0, /*conforming=*/false, /*finalize=*/true);

    // Eliminated: 3 + 3 + 1 = 7 of 18 for bP, 4 + 4 + 1 = 9 of 32 for bQ
    const index_t wantSize[2] = {18, 32};
    const index_t wantFree[2] = {11, 23};
    for (index_t c = 0; c < 2; ++c)
    {
        gsDofMapper ref = createMapper(*bases[c], bP.topology(), bc, /*nComp=*/1, /*unk=*/0,
                                       /*conforming=*/false, /*finalize=*/true);
        CHECK_EQUAL(wantSize[c], rag.size(c));
        CHECK_EQUAL(wantFree[c], rag.freeSize(c));
        CHECK_EQUAL(ref.size(), rag.size(c));
        CHECK_EQUAL(ref.freeSize(), rag.freeSize(c));
        for (index_t k = 0; k < 2; ++k)
            for (index_t i = 0; i < bases[c]->basis(k).size(); ++i)
                CHECK_EQUAL(ref.is_boundary(i,k,0), rag.is_boundary(i,k,c));
    }

    // The same pointer in every component reproduces the uniform overload. This comparison guards
    // only the delegation of the uniform overload to the list overload (the uniform overload
    // forwards nComp copies of the pointer); the list overload itself is checked independently
    // against the scalar references earlier in this test (the conforming == false path; the
    // conforming == true path is covered by per_component_bases_conforming).
    std::vector<const gsFunctionSet<real_t>*> same(2, &bQ);
    gsDofMapper viaList = createMapper(same, bQ.topology(), bc, 0, /*conforming=*/true, /*finalize=*/true);
    gsDofMapper viaUniform = createMapper(bQ, bQ.topology(), bc, /*nComp=*/2, 0, true, true);
    CHECK(viaList.asVector(0) == viaUniform.asVector(0));
    CHECK(viaList.asVector(1) == viaUniform.asVector(1));
    CHECK_EQUAL(viaUniform.size(), viaList.size());
    CHECK_EQUAL(viaUniform.freeSize(), viaList.freeSize());
    CHECK_EQUAL(viaUniform.boundarySize(), viaList.boundarySize());
    CHECK_EQUAL(viaUniform.coupledSize(), viaList.coupledSize());
}

// 12b. The same per-component comparison with conforming == true. The two
// bases have different interface matches (bilinear: 3 dofs on the interface of
// the two patches, biquadratic: 4), so each component must run its own
// matchWith() instead of reusing the one of the previous component.
// The oracle is the scalar mapper of each basis, built with conforming == true.
TEST(per_component_bases_conforming)
{
    gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1, 1.0);
    gsMultiBasis<real_t> bP(mp);
    bP.uniformRefine(1);
    gsMultiBasis<real_t> bQ(mp);
    bQ.degreeElevate(1);
    bQ.uniformRefine(1);

    // Same conditions as in per_component_bases: Dirichlet on patch 0 west and patch 1 north, and a
    // corner value at the north-east corner of patch 0
    gsFunctionExpr<real_t> g("0", 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west,  condition_type::dirichlet, &g);
    bc.addCondition(1, boundary::north, condition_type::dirichlet, &g);
    bc.addCornerValue(boundary::northeast, 0.0, 0, 0, -1);

    std::vector<const gsFunctionSet<real_t>*> bases;
    bases.push_back(&bP);
    bases.push_back(&bQ);
    gsDofMapper rag = createMapper(bases, bP.topology(), bc, 0, /*conforming=*/true, /*finalize=*/true);

    // Hand count. Component 0 (bilinear): 2 x 9 = 18 dofs, the 3 interface dofs are identified pairwise,
    // leaving 15. Eliminated: 3 on patch 0 west and 3 on patch 1 north; the corner of patch 0 is the
    // identified twin of the north-west corner of patch 1, already on the north side. So 6 eliminated
    // and 9 free. Component 1 (biquadratic): 2 x 16 = 32, minus 4 identified = 28, eliminated
    // 4 + 4 = 8, free 20.
    const index_t wantSize[2] = {15, 28};
    const index_t wantFree[2] = {9, 20};
    for (index_t c = 0; c < 2; ++c)
    {
        gsDofMapper ref = createMapper(*bases[c], bP.topology(), bc, /*nComp=*/1, /*unk=*/0,
                                       /*conforming=*/true, /*finalize=*/true);
        CHECK_EQUAL(wantSize[c], rag.size(c));
        CHECK_EQUAL(wantFree[c], rag.freeSize(c));
        CHECK_EQUAL(ref.size(), rag.size(c));
        CHECK_EQUAL(ref.freeSize(), rag.freeSize(c));
        // Dof by dof: eliminated and coupled flags agree, and a free dof has the index of the scalar
        // mapper moved by the number of free dofs of the preceding components
        for (index_t k = 0; k < 2; ++k)
            for (index_t i = 0; i < bases[c]->basis(k).size(); ++i)
            {
                CHECK_EQUAL(ref.is_boundary(i,k,0), rag.is_boundary(i,k,c));
                CHECK_EQUAL(ref.is_coupled(i,k,0), rag.is_coupled(i,k,c));
                if (ref.is_free(i,k,0) && rag.is_free(i,k,c))
                    CHECK_EQUAL(ref.index(i,k,0), rag.index(i,k,c) - rag.firstIndex(c));
            }
    }
}

// 13. A mapper whose component sizes do not match the space's basis is
// rejected in every build, even when its total size equals nComp * basis size.
TEST(setupMapper_rejects_ragged_mapper)
{
    gsMultiPatch<> patches = gsNurbsCreator<>::BSplineSquareGrid(1,1,1);
    gsMultiBasis<> mb(patches);
    mb.uniformRefine();
    CHECK_EQUAL(9, mb.basis(0).size());
    gsExprAssembler<> A(1, 1);
    A.setIntegrationElements(mb);
    auto u = A.getSpace(mb, 2);

    gsMatrix<index_t> R(1,2);
    R << 8, 10;
    gsDofMapper rag(R);
    rag.finalize();
    CHECK_EQUAL(18, (index_t)rag.mapSize());
    CHECK_THROW(u.setupMapper(rag), std::runtime_error);

    R << 9, 9;
    gsDofMapper ok(R);
    ok.finalize();
    u.setupMapper(ok);
}

// 14. The per-component createMapper rejects a null basis in any component,
// including component 0.
TEST(per_component_createMapper_rejects_null_basis)
{
    gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(1, 1, 1.0);
    gsMultiBasis<real_t> mb(mp);
    gsBoundaryConditions<real_t> bc;

    std::vector<const gsFunctionSet<real_t>*> nullFirst;
    nullFirst.push_back(nullptr);
    nullFirst.push_back(&mb);
    CHECK_THROW(createMapper(nullFirst, mb.topology(), bc, 0, false), std::runtime_error);

    std::vector<const gsFunctionSet<real_t>*> onlyNull(1, nullptr);
    CHECK_THROW(createMapper(onlyNull, mb.topology(), bc, 0, false), std::runtime_error);
}


// 15. Pins the numbering of a glued two-patch mapper with Dirichlet sides,
// two components, to literal global indices.
TEST(two_patch_numbering_literal)
{
    // Bilinear, 3 x 3 dofs per patch; patch 0 east is glued to patch 1 west
    gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1, 1.0);
    gsMultiBasis<real_t> mb(mp);
    mb.uniformRefine();
    // Dirichlet on patch 0 west in component 0 only, and on patch 1 north in both
    gsConstantFunction<real_t> zero(0.0, 2);
    gsBoundaryConditions<real_t> bc;
    bc.addCondition(0, boundary::west , condition_type::dirichlet, &zero, 0, false, 0);
    bc.addCondition(1, boundary::north, condition_type::dirichlet, &zero, 0, false, -1);
    gsDofMapper m = createMapper(mb, bc, /*nComp=*/2, /*unk=*/0, /*conforming=*/true, /*finalize=*/true);

    // Local dofs of patch 0, then patch 1, per component
    gsVector<index_t> want0(18), want1(18);
    want0 << 21,  0,  7, 22,  1,  8, 23,  2, 24,   7,  3,  4,  8,  5,  6, 24, 25, 26;
    want1 <<  9, 10, 19, 11, 12, 20, 13, 14, 27,  19, 15, 16, 20, 17, 18, 27, 28, 29;
    CHECK(m.asVector(0) == want0);
    CHECK(m.asVector(1) == want1);
}

}
