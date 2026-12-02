/** @file gsCmdLine_test.cpp

    @brief Tests gsCmdLine::passThrough, which hands the arguments after
    the first "--" on to an external parser.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): H.M. Verhelst
**/

#include "gismo_unittest.h"

#include <string>

SUITE(gsCmdLine_test)
{
    // Without a "--" nothing is handed on: only the program name remains and
    // the list is terminated. The expected values are the specification:
    // argc == 1 and argv[1] == nullptr.
    TEST(pass_through_no_separator)
    {
        char p0[] = "prog", p1[] = "-n", p2[] = "3";
        char * argv[] = {p0, p1, p2, nullptr};
        int argc = 3;
        gsCmdLine::passThrough(argc, argv);
        CHECK_EQUAL(1, argc);
        CHECK(argv[0] == p0);
        CHECK(argv[argc] == nullptr);
    }

    // A trailing "--" has nothing after it, so the result is the program
    // name alone.
    TEST(pass_through_separator_last)
    {
        char p0[] = "prog", p1[] = "-n", p2[] = "3", p3[] = "--";
        char * argv[] = {p0, p1, p2, p3, nullptr};
        int argc = 4;
        gsCmdLine::passThrough(argc, argv);
        CHECK_EQUAL(1, argc);
        CHECK(argv[0] == p0);
        CHECK(argv[argc] == nullptr);
    }

    // The own flags before the "--" are dropped and the four foreign
    // arguments after it follow the program name in their original order:
    // prog -ksp_type cg -pc_type lu.
    TEST(pass_through_separator_in_middle)
    {
        // Argument list: program name, two own flags (three strings), "--", and
        // four foreign arguments.
        char p0[] = "prog", p1[] = "-n", p2[] = "3", p3[] = "-v", p4[] = "--",
             p5[] = "-ksp_type", p6[] = "cg", p7[] = "-pc_type", p8[] = "lu";
        char * argv[] = {p0, p1, p2, p3, p4, p5, p6, p7, p8, nullptr};
        int argc = 9;
        gsCmdLine::passThrough(argc, argv);

        // 5 = program name + the four arguments after the "--"; their order is
        // that of the input, and the list stays terminated.
        CHECK_EQUAL(5, argc);
        CHECK(argv[0] == p0);
        CHECK_EQUAL("-ksp_type", std::string(argv[1]));
        CHECK_EQUAL("cg",        std::string(argv[2]));
        CHECK_EQUAL("-pc_type",  std::string(argv[3]));
        CHECK_EQUAL("lu",        std::string(argv[4]));
        CHECK(argv[argc] == nullptr);
    }

    // Only the first "--" separates: the second one is an ordinary argument
    // and is passed on, giving prog -a -- -b.
    TEST(pass_through_second_separator_verbatim)
    {
        // Argument list: program name, "--", then three arguments of which the
        // middle one is a second "--".
        char p0[] = "prog", p1[] = "--", p2[] = "-a", p3[] = "--", p4[] = "-b";
        char * argv[] = {p0, p1, p2, p3, p4, nullptr};
        int argc = 5;
        gsCmdLine::passThrough(argc, argv);

        // 4 = program name + the three arguments after the first "--", the
        // second "--" among them, in the order of the input.
        CHECK_EQUAL(4, argc);
        CHECK(argv[0] == p0);
        CHECK_EQUAL("-a", std::string(argv[1]));
        CHECK_EQUAL("--", std::string(argv[2]));
        CHECK_EQUAL("-b", std::string(argv[3]));
        CHECK(argv[argc] == nullptr);
    }

    // An empty argument list is left untouched, including its terminator.
    TEST(pass_through_empty_list)
    {
        char * argv[] = {nullptr};
        int argc = 0;
        gsCmdLine::passThrough(argc, argv);
        CHECK_EQUAL(0, argc);
        CHECK(argv[0] == nullptr);
    }

    // The full user-code sequence. Verified: getValues sets the own options
    // from the arguments before the "--" (n = 7 from "-n 7", v from "-v") and
    // does not throw on the rest; passThrough then leaves the program name and
    // the three arguments after the "--" (argc 4), in their input order.
    // Oracle: the values written in the argument list below.
    // The ignore-rest flag of the bundled TCLAP is process-global and is
    // never reset, so after a parse that saw "--" every later gsCmdLine
    // parse in the process ignores all its flags. The unittests binary runs
    // every suite in one process, so the constraint holds for the whole
    // process: no test that runs after this one, in any suite, may rely on a
    // gsCmdLine parse.
    TEST(get_values_ignores_rest_then_pass_through)
    {
        char p0[] = "prog", p1[] = "-n", p2[] = "7", p3[] = "-v", p4[] = "--",
             p5[] = "-foo", p6[] = "1", p7[] = "-bar";
        char * argv[] = {p0, p1, p2, p3, p4, p5, p6, p7, nullptr};
        int argc = 8;

        // Options: the integer n and the switch v, both with a default that the
        // parse must change.
        gsCmdLine cmd("test");
        index_t n = 0;
        cmd.addInt("n", "num", "", n);
        bool v = false;
        cmd.addSwitch("v", "verbose", "", v);

        // Parse: the own options are read, the "-foo 1 -bar" after the "--" are
        // not parsed as options.
        bool threw = false;
        try { cmd.getValues(argc, argv); } catch (int) { threw = true; }
        CHECK(!threw);
        CHECK_EQUAL(7, n);
        CHECK(v);

        // Hand-over: what is left is the program name and the three arguments
        // after the "--".
        gsCmdLine::passThrough(argc, argv);
        CHECK_EQUAL(4, argc);
        CHECK(argv[0] == p0);
        CHECK_EQUAL("-foo", std::string(argv[1]));
        CHECK_EQUAL("1",    std::string(argv[2]));
        CHECK_EQUAL("-bar", std::string(argv[3]));
        CHECK(argv[argc] == nullptr);
    }
}
