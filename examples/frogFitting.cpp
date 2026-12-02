/** @file frogFitting.cpp

    @brief Fit a function in a FROG basis on a FROG mesh and export to ParaView.

    The mesh is either loaded from a file (-m/--mesh: .xml via gsFileData,
    .off/.obj/.stl via gsSurfMesh::read, geometry = degree-p linear
    interpolation of the vertex positions) or, if no mesh file is given,
    created synthetically as a single-EV disk (-v/--valence) with the x/y
    taken from the reference configuration (-r/--refDir), see
    gsFrogMesh::makeSyntheticEV. The complete gsFrogBasis is built from the
    FROG directory (-d/--frogDir, one template per EV valence present in the
    mesh).

    The target function is given as a string (-f/--function, parsed with
    gsFunctionExpr, variables x/y/z) and fitted in the basis by least squares
    over -q/--quadPoints Gauss-Legendre points per direction per patch
    (physical L2, i.e. quadrature weights times the Jacobian determinant of
    the geometry map; see gsFrogMesh::addFitDimension). If the function uses
    more variables than the mesh has dimensions, zero dims are appended
    first, so the fit becomes a later dimension. The fitted control values
    are appended as one more geometry dimension and the mesh is written to a
    single-timestep ParaView collection (gsFrogMesh::writeParaview): the
    first three dims as geometry, the rest as scalar fields. The L^infty and
    L^2 errors (absolute and relative) at the quadrature points are printed.

    Output layout: <output>/<frogDirName>/fit-<base>.pvd
    (plus one .vts per patch), where <base> is full-v<valence>p<degree> for
    the synthetic mesh and mesh-<meshFileBasename>-p<degree> for a mesh file.
    With --controlNet, a second collection fit-<base>_cnet.pvd with the
    control nets is written.

    Command line parameters (see also --help):
    \code
    -v, --valence    Valence of the extraordinary vertex for the synthetic
                     single-EV mesh.                           (default: 3)
    -p, --degree     Degree of the Bezier patches (equal in both
                     tensor directions).                          (default: 4)
    -m, --mesh       Mesh file (.xml/.off/.obj/.stl, resolved via
                     gsFileManager). If given, it supersedes --valence
                     and provides the geometry (no refconfig).(default: none)
    -d, --frogDir    Frog directory containing full-v<valence>p<degree>.xml
                     (resolved via gsFileManager).    (default: frog/systems/lagrange)
    -r, --refDir     Reference-configuration directory containing
                     refconfig-v<valence>p<degree>.xml (synthetic mesh only).
                                                              (default: frog/reference-configurations/typeA)
    -f, --function   Target function as a string in x/y/z, e.g. "sin(x)*cos(y)".
                                                              (default: sin(x)*cos(y))
    -q, --quadPoints Gauss-Legendre quadrature points per direction per patch.
                                                              (default: 2p+1)
    -o, --output     Output folder; a subfolder named after the
                     frog directory is created inside it.         (default: output)
    -c, --controlNet Also export the control net of each patch into a separate
                     .pvd collection.                             (default: off)
    \endcode

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#include <iostream>
#include <string>
#include <gismo.h>

using namespace gismo;

int main(int argc, char* argv[])
{
    index_t valence = 3;
    index_t degree  = 4;
    std::string meshFile("");
    std::string frogDir("frog/systems/lagrange");
    std::string refDir ("frog/reference-configurations/typeA");
    std::string funcStr("sin(x)*cos(y)");
    index_t quadPoints = -1;   // -1 = default 2p+1
    std::string output ("output");
    bool controlNet = false;

    gsCmdLine cmd("Fit a function in a FROG basis on a FROG mesh and export to ParaView.");
    cmd.addInt   ("v", "valence", "Valence of the extraordinary vertex for the synthetic single-EV mesh", valence);
    cmd.addInt   ("p", "degree",  "Degree of the Bezier patches (equal in both tensor directions)", degree);
    cmd.addString("m", "mesh",    "Mesh file (.xml/.off/.obj/.stl); if given, it supersedes --valence and provides the geometry", meshFile);
    cmd.addString("d", "frogDir", "Frog directory containing full-v<valence>p<degree>.xml (resolved via gsFileManager)", frogDir);
    cmd.addString("r", "refDir",  "Reference-configuration directory containing refconfig-v<valence>p<degree>.xml (synthetic mesh only)", refDir);
    cmd.addString("f", "function", "Target function as a string in x/y/z, e.g. \"sin(x)*cos(y)\"", funcStr);
    cmd.addInt   ("q", "quadPoints", "Gauss-Legendre quadrature points per direction per patch (default: 2p+1)", quadPoints);
    cmd.addString("o", "output",  "Output folder; a subfolder named after the frog directory is created inside it", output);
    cmd.addSwitch("c", "controlNet", "Additionally export the control net (control point grid) of each patch", controlNet);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    const short_t p = static_cast<short_t>(degree);
    if (quadPoints < 0) quadPoints = 2 * degree + 1;

    // (1) create the mesh and build the basis on it
    gsFrogMesh<real_t>::Ptr mesh;
    std::string base;
    if (meshFile.empty())
    {
        mesh.reset(new gsFrogMesh<real_t>(
            gsFrogMesh<real_t>::makeSyntheticEV(valence, p, frogDir, refDir)));
        base = "full-v" + std::to_string(mesh->layoutValence()) + "p" + std::to_string(p);
    }
    else
    {
        mesh.reset(new gsFrogMesh<real_t>(gsFrogMesh<real_t>::fromMeshFile(meshFile, p)));
        base = "mesh-" + gsFileManager::getBasename(meshFile) + "-p" + std::to_string(p);
    }
    gsFrogBasis<real_t> basis;
    basis.loadFromTemplate(mesh, frogDir, p);
    gsInfo << "Mesh: faces=" << mesh->nFaces() << " geoDim=" << mesh->geoDim() << " degree="
           << mesh->degree() << ", basis " << basis.size() << " dofs ("
           << basis.numTemplateFunctions() << " template functions)\n";

    // (2) parse the target function; if it uses z but the mesh is 2D, the mesh
    //     is padded with a zero dim inside addFitDimension
    short_t fdim = mesh->geoDim() < 3 && funcStr.find('z') != std::string::npos ? 3 : mesh->geoDim();
    gsFunctionExpr<real_t> func(funcStr, fdim);
    gsInfo << "Fitting \"" << funcStr << "\" (domainDim=" << func.domainDim()
           << ", " << quadPoints << " Gauss points per direction per patch)\n";

    // (3) least-squares fit; the fitted values become one more geometry dim
    //     (addFitDimension also prints the relative L^2 error)
    const std::pair<real_t,real_t> err = mesh->addFitDimension(func, basis, quadPoints);
    gsInfo << "Fit done: geoDim=" << mesh->geoDim() << "\n"
           << "  L^infty error = " << err.first << "\n"
           << "  L^2     error = " << err.second << " (absolute)\n";

    // (4) export the mesh (with the fitted dim) as a single-timestep collection
    gsFileManager::mkdir(output);
    const std::string outDir  = output + "/" + gsFileManager::getFilename(frogDir);
    gsFileManager::mkdir(outDir);
    const std::string collFn  = outDir + "/fit-" + base + ".pvd";
    if (controlNet)
    {
        gsParaviewCollection<real_t> pc(collFn);
        const std::string netBase = "fit-" + base + "_cnet";
        const std::string netDir  = outDir + "/" + netBase + "_pvd";
        gsFileManager::mkdir(netDir);
        gsParaviewCollection<real_t> pcNet(outDir + "/" + netBase + ".pvd");
        mesh->addParaviewTimeStep(pc, 0, &pcNet, netDir, netBase);
        pc.save();
        pcNet.save();
        gsInfo << "Wrote " << collFn << " and " << outDir << "/" << netBase << ".pvd\n";
    }
    else
    {
        mesh->writeParaview(collFn);
        gsInfo << "Wrote " << collFn << "\n";
    }

    return EXIT_SUCCESS;
}
