/** @file gsBoundaryConditions_test.cpp

    @brief test gsPde/gsBoundaryConditions

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris,  H. Weiner

**/

#include "gismo_unittest.h"
#include <typeinfo>
#include <memory>
#include <gsAssembler/gsDofMapperCreator.h>

std::string getBoxSideExpectedString(std::string string, int index)
{
    std::ostringstream stream;
    std::string result;
    stream << string << " (" << index << ")";
    result = stream.str();
    return result;
}

std::string getBoxSideActualString(gismo::boxSide boxSide)
{
    std::ostringstream stream;
    std::string result;
    stream << boxSide;
    result = stream.str();
    return result;
}

std::string getFunctionExprExpectedString(std::string string)
{
    std::ostringstream stream;
    std::string result;
    stream << "[ " << string << " ]";
    result = stream.str();
    return result;
}

std::string getFunctionExprActualString(gsFunctionExpr<real_t> func)
{
    std::ostringstream stream;
    std::string result;
    func.print(stream);
    result = stream.str();
    return result;
}

gsBoundaryConditions<real_t> gsBoundaryConditions_loadFromFile(std::string path)
{
    gsBoundaryConditions<real_t> result;
    gsReadFile<>(path, result);
    return result;
}

void gsBoundaryConditions_saveToFile(std::string path,
        gsBoundaryConditions<real_t> &sut)
{
    // clean-up before using file
    remove(path.c_str());
    // now save...
    gsFileData<> write;
    write << sut;
    write.dump(path);
}

// create the same gsBoundary condition as in test-data file "bc.xml"
gsBoundaryConditions<real_t> createBcGsBoundaryConditiions()
{
    // set-up
    gsBoundaryConditions<real_t> result;
    return result;
}

gsBoundaryConditions<real_t> createSimpleGsBoundaryConditiions()
{
    gsBoundaryConditions<real_t> result;
    return result;
}

gsFunctionExpr<real_t> getFunctionExpr(boundary_condition<real_t> bc)
{
    CHECK( 0 != dynamic_cast<gsFunctionExpr<real_t>*>(bc.m_function.get()) );
    gsFunctionSet<real_t>::Ptr ptr = bc.m_function;
    gsFunctionExpr<real_t> * ptr2 =
        dynamic_cast<gsFunctionExpr<real_t> *>(ptr.get());
    gsFunctionExpr<real_t> result = *ptr2;
    return result;
}

void checkBoundaryCondition(boundary_condition<real_t> bc, bool parametric,
        std::string label, gismo::condition_type::type conditionType, index_t patch,
        index_t index, int unknown, int unkcomp, short_t domainDim,
        std::string funcName)
{
    // check boundary condition itself
    CHECK_EQUAL(parametric, bc.m_parametric);
    CHECK_EQUAL(label, bc.m_label);
    CHECK_EQUAL(conditionType, bc.m_type);
    CHECK_EQUAL(patch, bc.ps.patch);
    CHECK_EQUAL(index, bc.ps.m_index);
    CHECK_EQUAL(unknown, bc.m_unknown);
    CHECK_EQUAL(unkcomp, bc.m_unkcomp);
    // check functionExpr
    gismo::gsFunctionExpr<real_t> func = getFunctionExpr(bc);
    CHECK_EQUAL(domainDim, func.domainDim());
    std::string expectedName = getFunctionExprExpectedString(funcName);
    std::string actualName = getFunctionExprActualString(func);
    CHECK_EQUAL(expectedName, actualName);
}

void checkGsBoundaryCondition(const gsBoundaryConditions<real_t> & sut)
{
    // check corner value(s)
    gismo::gsBoundaryConditions<real_t>::cornerContainer c1 =
            sut.cornerValues();
    unsigned elems1 = 1;
    CHECK_EQUAL(elems1, c1.size());
    gismo::corner_value<real_t> cv1 = c1[0];
    CHECK_EQUAL(0, cv1.corner);
    CHECK_EQUAL(0, cv1.corner.m_index);
    CHECK_EQUAL(0, cv1.patch);
    CHECK_EQUAL(0.0, cv1.value);
    CHECK_EQUAL(0, cv1.unknown);

    // check dirichlet conditions
    std::string label1 = "Dirichlet";
    gismo::gsBoundaryConditions<real_t>::bcContainer bcc0 = sut.container(
            label1);
    gismo::gsBoundaryConditions<real_t>::bcContainer bcc1 =
            sut.dirichletSides();
    unsigned elems2 = 6;
    CHECK_EQUAL(elems2, bcc0.size());
    CHECK_EQUAL(elems2, bcc1.size());
    // check boundary conditions themselves
    std::string funcName0 = "0";
    int patches[4] =
    { 0, 0, 1, 1 };
    int indizes[4] =
    { 1, 3, 1, 2 };
    int unknown = 0;
    int unkcomp = -1; //option not present in the XML yields default value -1
    short_t domainDim = 2;
    for (int i = 0; i < 4; i++)
    {
        checkBoundaryCondition(bcc0[i], false, label1,
                gismo::condition_type::dirichlet, patches[i], indizes[i],
                unknown, unkcomp, domainDim, funcName0);
    }

    std::string funcName1 = "sin(pi*x)*sin(pi*y)";
    int patch4 = 0;
    int index4 = 2;
    int patch5 = 0;
    int index5 = 4;
    checkBoundaryCondition(bcc0[4], false, label1,
            gismo::condition_type::dirichlet, patch4, index4, unknown, unkcomp,
            domainDim, funcName1);
    checkBoundaryCondition(bcc0[5], false, label1,
            gismo::condition_type::dirichlet, patch5, index5, unknown, unkcomp,
            domainDim, funcName1);

    // check neumann conditions
    std::string label2 = "Neumann";
    gismo::gsBoundaryConditions<real_t>::bcContainer bcc2 = sut.container(
            label2);
    gismo::gsBoundaryConditions<real_t>::bcContainer bcc3 = sut.neumannSides();
    unsigned elems3 = 2;
    CHECK_EQUAL(elems3, bcc2.size());
    CHECK_EQUAL(elems3, bcc3.size());
    int patch6 = 1;
    int index6 = 3;
    int patch7 = 1;
    int index7 = 4;
    checkBoundaryCondition(bcc2[0], false, label2,
            gismo::condition_type::neumann, patch6, index6, unknown, unkcomp,
            domainDim, funcName0);
    checkBoundaryCondition(bcc3[0], false, label2,
            gismo::condition_type::neumann, patch6, index6, unknown, unkcomp,
            domainDim, funcName0);
    checkBoundaryCondition(bcc2[1], false, label2,
            gismo::condition_type::neumann, patch7, index7, unknown, unkcomp,
            domainDim, funcName0);
    checkBoundaryCondition(bcc3[1], false, label2,
            gismo::condition_type::neumann, patch7, index7, unknown, unkcomp,
            domainDim, funcName0);

    // check robin conditions
    std::string label3 = "Robin";
    gismo::gsBoundaryConditions<real_t>::bcContainer bcc4 = sut.container(
            label3);
    gismo::gsBoundaryConditions<real_t>::bcContainer bcc5 = sut.robinSides();
    unsigned elems4 = 0;
    CHECK_EQUAL(elems4, bcc4.size());
    CHECK_EQUAL(elems4, bcc5.size());
    // check bctype_iterator
    typedef gismo::gsBoundaryConditions<real_t>::const_bciterator bctype_it;
    int c = 0;
    for (bctype_it it = sut.beginAll(); it != sut.endAll(); ++it)
    {
        c++;
    }
    CHECK_EQUAL(3, c);
}

SUITE(gsBoundaryConditions_test)
{
    TEST(test_condition_type)
    {
        gismo::condition_type::type myType = gismo::condition_type::neumann;
        CHECK_EQUAL(gismo::condition_type::neumann, myType);
        CHECK_EQUAL(1, myType);
    }

    TEST(test_function_expr)
    {
        int dim1 = 1;
        std::string funcName1 = "tan(x)";
        gsFunctionExpr<real_t> func1 = gsFunctionExpr<real_t>(funcName1, dim1);
        short_t domainDim1 = func1.domainDim();
        CHECK_EQUAL(dim1, domainDim1);
        std::string expectedName1 = getFunctionExprExpectedString(funcName1);
        std::string actualName1 = getFunctionExprActualString(func1);
        CHECK_EQUAL(expectedName1, actualName1);
        int dim2 = 2;
        std::string funcName2 = "sin(x)*sin(y)";
        gsFunctionExpr<real_t> func2 = gsFunctionExpr<real_t>(funcName2, dim2);
        short_t domainDim2 = func2.domainDim();
        CHECK_EQUAL(dim2, domainDim2);
        std::string expectedName2 = getFunctionExprExpectedString(funcName2);
        std::string actualName2 = getFunctionExprActualString(func2);
        CHECK_EQUAL(expectedName2, actualName2);
    }

    TEST(test_box_side)
    {
        int index1 = 1;
        gismo::boxSide boxSide1 = gismo::boxSide(index1);
        CHECK_EQUAL(index1, boxSide1.m_index);
        std::string expect1 = getBoxSideExpectedString("west", index1);
        std::string actual1 = getBoxSideActualString(boxSide1);
        CHECK_EQUAL(expect1, actual1);
        int index2 = 7;
        gismo::boxSide boxSide2 = gismo::boxSide(index2);
        CHECK_EQUAL(index2, boxSide2.m_index);
        std::string expect2 = getBoxSideExpectedString("side", index2);
        std::string actual2 = getBoxSideActualString(boxSide2);
        CHECK_EQUAL(expect2, actual2);
    }

    TEST(test_boundary_condition)
    {
        int dim1 = 1;
        std::string funcName1 = "tan(x)";
        index_t index1 = 1; // Eigen Index
        index_t index2 = 2; // index_t
        gismo::boxSide boxSide1 = gismo::boxSide(index1);
        gismo::boundary_condition<real_t>::function_ptr funcPtr1 =
                gismo::memory::make_shared(
                        new gsFunctionExpr<real_t>(funcName1, dim1));
        std::string label1 = "Dirichlet";
        bool parametric1 = true;
        int unknown1 = 1;
        int unkcomp1 = 2;
        gismo::boundary_condition<real_t> bound = gismo::boundary_condition<real_t>(
                index2, boxSide1, funcPtr1, label1, unknown1, unkcomp1,
                parametric1);
        CHECK_EQUAL(parametric1, bound.m_parametric);
        CHECK_EQUAL(label1, bound.m_label);
        CHECK_EQUAL(gismo::condition_type::dirichlet, bound.m_type);
        CHECK_EQUAL(index2, bound.ps.patch);
        CHECK_EQUAL(index2, bound.patch());
        CHECK_EQUAL(index1, bound.ps.m_index);
        CHECK_EQUAL(funcPtr1, bound.m_function);
        CHECK_EQUAL(unknown1, bound.m_unknown);
        CHECK_EQUAL(unkcomp1, bound.m_unkcomp);
    }

    TEST(test_box_corner)
    {
        int index1 = 3;
        gismo::boxCorner c1 = gismo::boxCorner(index1);
        CHECK_EQUAL(index1, c1.m_index);
    }

    TEST(test_corner_value)
    {
        int index1 = 3;
        gismo::boxCorner c1 = gismo::boxCorner(index1);
        index_t p1 = 2;
        real_t v1 = 3.0;
        int u1 = 4;
        gismo::corner_value<real_t> cornerVal1 = gismo::corner_value<real_t>(p1, c1,
                v1, u1);
        CHECK_EQUAL(c1, cornerVal1.corner);
        CHECK_EQUAL(index1, cornerVal1.corner.m_index);
        CHECK_EQUAL(p1, cornerVal1.patch);
        CHECK_EQUAL(v1, cornerVal1.value);
        CHECK_EQUAL(u1, cornerVal1.unknown);
    }

    /***
     * test loading from bc.xml
     */
    TEST(load_from_bc_xml)
    {
        std::string path = gsFileManager::findInDataDir( "gsBoundaryConditions/bc.xml" );
        gsBoundaryConditions<real_t> sut = gsBoundaryConditions_loadFromFile(path);
        checkGsBoundaryCondition(sut);
    }

    /***
     * test loading from bc.xml and
     * saving to bc2.xml
     * and ensure that bc.xml and bc2.xml have
     * the same content
     */
    TEST(save_load_bc_xml)
    {
        std::string path1 = gsFileManager::findInDataDir( "gsBoundaryConditions/bc.xml" );
        std::string path2 = gsFileManager::getTempPath() + "/bc2.xml";

        gsBoundaryConditions<real_t> sut = gsBoundaryConditions_loadFromFile(path1);
        gsBoundaryConditions_saveToFile(path2, sut);
        gsBoundaryConditions<real_t> sut2 = gsBoundaryConditions_loadFromFile(path2);
        checkGsBoundaryCondition(sut2);
    }

    // Property: a condition built without a trace selector selects the
    // essential trace. Expected values come from the declaration of
    // trace_type (essential = 0), not from running the code.
    TEST(trace_default_is_essential)
    {
        CHECK_EQUAL(0, trace_type::essential);

        // Direct construction with the (patch, side, function, type, unknown, parametric) constructor
        gsFunctionExpr<real_t> g("0", 2);
        boundary_condition<real_t>::function_ptr fp =
            memory::make_shared_not_owned(&g);
        boundary_condition<real_t> bc(0, boundary::west, fp,
                                      condition_type::dirichlet, 0, false);
        CHECK_EQUAL(trace_type::essential, bc.trace());

        // Conditions added through the overload that has no trace argument
        gsBoundaryConditions<real_t> bcs;
        bcs.addCondition(0, boundary::west, condition_type::dirichlet, &g);
        bcs.addCondition(0, boundary::east, condition_type::neumann, &g);
        CHECK_EQUAL(1u, bcs.dirichletSides().size());
        CHECK_EQUAL(1u, bcs.neumannSides().size());
        CHECK_EQUAL(trace_type::essential, bcs.dirichletSides()[0].trace());
        CHECK_EQUAL(trace_type::essential, bcs.neumannSides()[0].trace());
    }

    // Property: a data file that predates the trace selector (no "trace"
    // attribute on any <bc>) reads as essential everywhere. bc.xml holds 6
    // Dirichlet and 2 Neumann conditions (see checkGsBoundaryCondition); the
    // count check makes sure the loop below is not vacuous.
    TEST(trace_xml_missing_attribute_reads_essential)
    {
        std::string path = gsFileManager::findInDataDir("gsBoundaryConditions/bc.xml");
        gsBoundaryConditions<real_t> bcs = gsBoundaryConditions_loadFromFile(path);
        CHECK_EQUAL(6u, bcs.dirichletSides().size());
        CHECK_EQUAL(2u, bcs.neumannSides().size());
        for (size_t i = 0; i < bcs.dirichletSides().size(); ++i)
            CHECK_EQUAL(trace_type::essential, bcs.dirichletSides()[i].trace());
        for (size_t i = 0; i < bcs.neumannSides().size(); ++i)
            CHECK_EQUAL(trace_type::essential, bcs.neumannSides()[i].trace());
    }

    // Property: traces survive a write/read cycle and the "trace" attribute
    // appears in the file. The traces written are the ones assigned below, so
    // the reference is the input itself. The west and east conditions share
    // a function, so only their traces keep the XML nodes separate.
    TEST(trace_xml_round_trip)
    {
        gsFunctionExpr<real_t> g0("0", 2), g1("1", 2), g3("3", 2);
        gsBoundaryConditions<real_t> bcs;
        bcs.addCondition(0, boundary::west, condition_type::dirichlet,
                         trace_type::normal, &g1);
        bcs.addCondition(0, boundary::east, condition_type::dirichlet,
                         trace_type::tangential, &g1);
        bcs.addCondition(0, boundary::south, condition_type::dirichlet, &g0);
        bcs.addCondition(0, boundary::north, condition_type::neumann,
                         trace_type::all, &g3);

        const std::string path = gsFileManager::getTempPath() + "/bc_trace.xml";
        gsBoundaryConditions_saveToFile(path, bcs);

        // Text of the dumped file: a non-essential trace must be written out
        std::ifstream in(path.c_str());
        std::stringstream ss;
        ss << in.rdbuf();
        CHECK(std::string::npos != ss.str().find("trace="));

        gsBoundaryConditions<real_t> back = gsBoundaryConditions_loadFromFile(path);
        CHECK_EQUAL(3u, back.dirichletSides().size());
        CHECK_EQUAL(1u, back.neumannSides().size());

        // Expected (side, trace) pairs are the ones assigned above; the first
        // three are Dirichlet, the last is Neumann. The trace is looked up by
        // patch and side because the container order is not part of the contract.
        const boxSide sides[4] = { boundary::west, boundary::east,
                                   boundary::south, boundary::north };
        const int expected[4] = { trace_type::normal, trace_type::tangential,
                                  trace_type::essential, trace_type::all };
        for (index_t k = 0; k < 4; ++k)
        {
            const gsBoundaryConditions<real_t>::bcContainer & list =
                (k < 3 ? back.dirichletSides() : back.neumannSides());
            int found = -1;
            for (auto it = list.begin(); it != list.end(); ++it)
                if (it->patch() == 0 && it->side() == sides[k])
                    found = static_cast<int>(it->trace());
            CHECK_EQUAL(expected[k], found);
        }
    }

    // Property: a set with only default traces writes no "trace" attribute
    // (files stay readable by older versions) and reads back as essential.
    // The set is built both through the old overload and through the new one
    // with trace_type::essential, which must be indistinguishable.
    TEST(trace_xml_default_not_written)
    {
        gsFunctionExpr<real_t> g0("0", 2), g1("1", 2);
        gsBoundaryConditions<real_t> bcs;
        bcs.addCondition(0, boundary::west, condition_type::dirichlet, &g0);
        bcs.addCondition(0, boundary::east, condition_type::dirichlet,
                         trace_type::essential, &g1);
        CHECK_EQUAL(2u, bcs.dirichletSides().size());

        const std::string path = gsFileManager::getTempPath() + "/bc_trace_default.xml";
        gsBoundaryConditions_saveToFile(path, bcs);
        std::ifstream in(path.c_str());
        std::stringstream ss;
        ss << in.rdbuf();
        CHECK(!ss.str().empty());
        CHECK(std::string::npos == ss.str().find("trace="));

        gsBoundaryConditions<real_t> back = gsBoundaryConditions_loadFromFile(path);
        CHECK_EQUAL(2u, back.dirichletSides().size());
        for (size_t i = 0; i < back.dirichletSides().size(); ++i)
            CHECK_EQUAL(trace_type::essential, back.dirichletSides()[i].trace());
    }

    // Property: isSame distinguishes conditions that differ only in the
    // trace, and still identifies conditions with equal traces. Expected
    // truth values follow from the definition (same patch side, unknown,
    // component and trace) and from the duplicate rule of addCondition.
    TEST(trace_isSame)
    {
        gsFunctionExpr<real_t> g("0", 2), h("1", 2);
        gsBoundaryConditions<real_t> d, n1c, n2c;
        d  .addCondition(0, boundary::west, condition_type::dirichlet, &g);
        n1c.addCondition(0, boundary::west, condition_type::dirichlet,
                         trace_type::normal, &g);
        n2c.addCondition(0, boundary::west, condition_type::dirichlet,
                         trace_type::normal, &h);

        const auto & a  = d.dirichletSides()[0];
        const auto & n1 = n1c.dirichletSides()[0];
        const auto & n2 = n2c.dirichletSides()[0];
        CHECK_EQUAL(trace_type::normal, n1.trace());
        CHECK(a.isSame(a));
        CHECK(!a.isSame(n1));
        CHECK(!n1.isSame(a));
        CHECK(n1.isSame(n2));

        // Default and normal condition on the same side are both kept
        gsBoundaryConditions<real_t> both;
        both.addCondition(0, boundary::west, condition_type::dirichlet, &g);
        both.addCondition(0, boundary::west, condition_type::dirichlet,
                          trace_type::normal, &g);
        // Repeating either trace with different data keeps the first function.
        both.addCondition(0, boundary::west, condition_type::dirichlet,
                          trace_type::essential, &h);
        both.addCondition(0, boundary::west, condition_type::dirichlet,
                          trace_type::normal, &h);
        CHECK_EQUAL(2u, both.dirichletSides().size());
        CHECK(both.dirichletSides().at(0).function().get() == &g);
        CHECK(both.dirichletSides().at(1).function().get() == &g);

        // The verbose summary distinguishes otherwise identical conditions.
        std::ostringstream summary;
        both.print(summary, true);
        CHECK(summary.str().find("Trace") != std::string::npos);
        CHECK(summary.str().find("essential") != std::string::npos);
        CHECK(summary.str().find("normal") != std::string::npos);
    }

    // Patch restriction changes only the patch number, even for custom labels.
    TEST(trace_patch_restriction)
    {
        gsFunctionSet<real_t>::Ptr g(new gsFunctionExpr<real_t>("x", 2));
        gsBoundaryConditions<real_t> bcs, patch;
        bcs.add(2, boundary::west, "custom", g, 3, 1, true, trace_type::normal);
        bcs.add(2, boundary::west, "custom", g, 3, 1, true, trace_type::tangential);
        bcs.add(1, boundary::west, "custom", g);
        bcs.addCornerValue(boundary::southwest, 0, 2, 3, 1);
        bcs.getConditionsForPatch(2, patch);

        const auto & sides = patch.container("custom");
        CHECK_EQUAL(2u, sides.size());
        CHECK_EQUAL(trace_type::normal, sides.at(0).trace());
        CHECK_EQUAL(trace_type::tangential, sides.at(1).trace());
        CHECK_EQUAL(0, sides.at(0).patch());
        CHECK_EQUAL(3, sides.at(0).unknown());
        CHECK_EQUAL(1, sides.at(0).unkComponent());
        CHECK(sides.at(0).parametric());
        CHECK(sides.at(0).function() == g);
        CHECK_EQUAL(1, patch.cornerValues().at(0).component);
    }

    // Property: the trace overload of addCondition stores the component it is
    // given (unknown 0, not parametric, component 1) together with the trace,
    // and keeps -1 (all components) when no component is passed.
    TEST(trace_with_component)
    {
        gsFunctionExpr<real_t> g("0", 2);
        gsBoundaryConditions<real_t> bcs;
        bcs.addCondition(0, boundary::west, condition_type::dirichlet,
                         trace_type::normal, &g, 0, false, 1);
        bcs.addCondition(0, boundary::east, condition_type::dirichlet,
                         trace_type::normal, &g);
        CHECK_EQUAL(2u, bcs.dirichletSides().size());
        CHECK_EQUAL(trace_type::normal, bcs.dirichletSides()[0].trace());
        CHECK_EQUAL(1, bcs.dirichletSides()[0].unkComponent());
        CHECK_EQUAL(trace_type::normal, bcs.dirichletSides()[1].trace());
        CHECK_EQUAL(-1, bcs.dirichletSides()[1].unkComponent());
    }

    // Property: the trace is inert for dof numbering and Dirichlet data. Two
    // condition sets that differ only in the traces (A without, B with
    // trace_type::normal / tangential on the same sides, function and
    // unknown) must give the same mapper in createMapper, in the expression
    // assembler space (mapper and interpolated Dirichlet values) and in
    // gsPoissonAssembler. The reference is always the set without traces.
    TEST(trace_inert)
    {
        // Two unit-square patches, degree 2, 2 knots inserted per span (3x3
        // elements, 5x5 functions per patch): small, with boundary dofs on every side.
        gsMultiPatch<real_t> mp = gsNurbsCreator<real_t>::BSplineSquareGrid(2, 1, 1.0);
        gsMultiBasis<real_t> mb(mp);
        mb.degreeElevate(1);
        mb.uniformRefine(2);

        // Dirichlet data g on (patch 0, west) and (patch 1, east)
        gsFunctionExpr<real_t> g("x*y", 2), rhs("1", 2);
        gsBoundaryConditions<real_t> A, B;
        A.addCondition(0, boundary::west, condition_type::dirichlet, &g);
        A.addCondition(1, boundary::east, condition_type::dirichlet, &g);
        B.addCondition(0, boundary::west, condition_type::dirichlet,
                       trace_type::normal, &g);
        B.addCondition(1, boundary::east, condition_type::dirichlet,
                       trace_type::tangential, &g);
        A.setGeoMap(mp);
        B.setGeoMap(mp);

        // Guards against a vacuous comparison: B really carries traces
        CHECK_EQUAL(2u, B.dirichletSides().size());
        for (size_t i = 0; i < B.dirichletSides().size(); ++i)
            CHECK(trace_type::essential != B.dirichletSides()[i].trace());

        // createMapper
        gsDofMapper cA = createMapper(mb, A, 1, 0, true, true);
        gsDofMapper cB = createMapper(mb, B, 1, 0, true, true);
        CHECK(cA.boundarySize() > 0);
        CHECK_EQUAL(cA.size(), cB.size());
        CHECK_EQUAL(cA.freeSize(), cB.freeSize());
        CHECK_EQUAL(cA.boundarySize(), cB.boundarySize());
        CHECK(cA.asVector(0) == cB.asVector(0));

        // Expression-assembler space
        gsExprAssembler<real_t> eaA(1,1), eaB(1,1);
        eaA.setIntegrationElements(mb);
        eaB.setIntegrationElements(mb);
        auto uA = eaA.getSpace(mb);
        auto uB = eaB.getSpace(mb);
        uA.setup(A, dirichlet::interpolation, 0);
        uB.setup(B, dirichlet::interpolation, 0);
        CHECK(uA.mapper().boundarySize() > 0);
        CHECK_EQUAL(uA.mapper().size(), uB.mapper().size());
        CHECK_EQUAL(uA.mapper().freeSize(), uB.mapper().freeSize());
        CHECK_EQUAL(uA.mapper().boundarySize(), uB.mapper().boundarySize());
        CHECK(uA.mapper().asVector(0) == uB.mapper().asVector(0));

        // x*y is not identically zero on the Dirichlet sides, so the
        // interpolated values are non-trivial; they must agree exactly since
        // the same data goes through the same code path.
        const gsMatrix<real_t> & fA = uA.fixedPart();
        const gsMatrix<real_t> & fB = uB.fixedPart();
        CHECK_EQUAL(fA.rows(), fB.rows());
        CHECK_EQUAL(fA.cols(), fB.cols());
        CHECK(fA.rows() > 0);
        CHECK(fA.cwiseAbs().maxCoeff() > 0);
        if (fA.rows() == fB.rows() && fA.cols() == fB.cols())
            CHECK(fA == fB);

        // gsPoissonAssembler: same number of dofs and same mapper
        gsPoissonAssembler<real_t> pA(mp, mb, A, rhs);
        gsPoissonAssembler<real_t> pB(mp, mb, B, rhs);
        CHECK_EQUAL(pA.numDofs(), pB.numDofs());
        const gsDofMapper & mA = pA.system().colMapper(0);
        const gsDofMapper & mB = pB.system().colMapper(0);
        CHECK(mA.boundarySize() > 0);
        CHECK_EQUAL(mA.size(), mB.size());
        CHECK_EQUAL(mA.freeSize(), mB.freeSize());
        CHECK_EQUAL(mA.boundarySize(), mB.boundarySize());
        CHECK(mA.asVector(0) == mB.asVector(0));
    }

}
