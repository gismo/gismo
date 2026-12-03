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
    are appended as one more geometry dimension.

    With -l/--levels (default 3; 0 = no subdivision) the program iterates:
    fit on the current mesh, export that level as one ParaView timestep
    (time value = level), remove the fitted dim again, subdivide the mesh
    once (gsFrogMesh::subdivide with the subdivision matrices from
    -s/--subdivDir near EVs, deCasteljau elsewhere), and fit again on the
    refined mesh with a freshly built basis. So the collection has levels+1
    timesteps, one per level. The errors {L^infty, L^2 absolute, L^2 relative}
    of every level are printed and written to a CSV table fit-<base>.csv
    (columns level,faces,dofs,Linf,L2,L2rel) next to the .pvd.

    Output layout: <output>/<frogDirName>/fit-<base>.pvd
    (plus one .vts per patch per timestep) and fit-<base>.csv, where <base> is
    full-v<valence>p<degree> for the synthetic mesh and
    mesh-<meshFileBasename>-p<degree> for a mesh file.
    With --controlNet, a second collection fit-<base>_cnet.pvd with the
    control nets (one set per timestep) is written.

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
    -l, --levels     Number of fit-subdivide iterations; 0 = fit only, no
                     subdivision.                               (default: 3)
    -s, --subdivDir  Directory with the subdivision matrices
                     subdiv-v<valence>p<degree>.xml (default:
                     frog/subdivision/<frogDir name>/<refDir name>)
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
#include <fstream>
#include <sstream>
#include <iomanip>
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
    index_t levels  = 3;
    std::string subdivDir("");
    std::string output ("output");
    bool controlNet = false;

    gsCmdLine cmd("Fit a function in a FROG basis on a FROG mesh (optionally with subdivision levels) and export to ParaView.");
    cmd.addInt   ("v", "valence", "Valence of the extraordinary vertex for the synthetic single-EV mesh", valence);
    cmd.addInt   ("p", "degree",  "Degree of the Bezier patches (equal in both tensor directions)", degree);
    cmd.addString("m", "mesh",    "Mesh file (.xml/.off/.obj/.stl); if given, it supersedes --valence and provides the geometry", meshFile);
    cmd.addString("d", "frogDir", "Frog directory containing full-v<valence>p<degree>.xml (resolved via gsFileManager)", frogDir);
    cmd.addString("r", "refDir",  "Reference-configuration directory containing refconfig-v<valence>p<degree>.xml (synthetic mesh only)", refDir);
    cmd.addString("f", "function", "Target function as a string in x/y/z, e.g. \"sin(x)*cos(y)\"", funcStr);
    cmd.addInt   ("q", "quadPoints", "Gauss-Legendre quadrature points per direction per patch (default: 2p+1)", quadPoints);
    cmd.addInt   ("l", "levels",  "Number of fit-subdivide iterations (0 = fit only, no subdivision)", levels);
    cmd.addString("s", "subdivDir", "Directory with subdivision matrices subdiv-v<valence>p<degree>.xml (default: frog/subdivision/<frogDir name>/<refDir name>)", subdivDir);
    cmd.addString("o", "output",  "Output folder; a subfolder named after the frog directory is created inside it", output);
    cmd.addSwitch("c", "controlNet", "Additionally export the control net (control point grid) of each patch", controlNet);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    const short_t p = static_cast<short_t>(degree);
    if (quadPoints < 0) quadPoints = 2 * degree + 1;
    if (subdivDir.empty())
        subdivDir = "frog/subdivision/" + gsFileManager::getFilename(frogDir)
                  + "/" + gsFileManager::getFilename(refDir);

    // (1) create the mesh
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
    gsInfo << "Mesh: faces=" << mesh->nFaces() << " geoDim=" << mesh->geoDim() << " degree="
           << mesh->degree() << "\n";

    // (2) parse the target function; if it uses z but the mesh is 2D, the mesh
    //     is padded with a zero dim inside addFitDimension
    short_t fdim = mesh->geoDim() < 3 && funcStr.find('z') != std::string::npos ? 3 : mesh->geoDim();
    gsFunctionExpr<real_t> func(funcStr, fdim);
    gsInfo << "Fitting \"" << funcStr << "\" (domainDim=" << func.domainDim()
           << ", " << quadPoints << " Gauss points per direction per patch, levels="
           << levels << ")\n";

    // (3) output folder + collections
    gsFileManager::mkdir(output);
    const std::string outDir  = output + "/" + gsFileManager::getFilename(frogDir);
    gsFileManager::mkdir(outDir);
    const std::string collFn  = outDir + "/fit-" + base + ".pvd";
    gsParaviewCollection<real_t> pc(collFn);
    const std::string netBase = "fit-" + base + "_cnet";
    const std::string netDir  = outDir + "/" + netBase + "_pvd";
    memory::unique_ptr<gsParaviewCollection<real_t> > pcNet;
    if (controlNet)
    {
        gsFileManager::mkdir(netDir);
        pcNet = memory::make_unique<gsParaviewCollection<real_t> >(
            new gsParaviewCollection<real_t>(outDir + "/" + netBase + ".pvd"));
    }

    // (4) iterate: fit -> timestep -> drop fit dim -> subdivide -> fit again
    std::ostringstream csv;
    csv << std::setprecision(16);
    csv << "level,faces,dofs,Linf,L2,L2rel\n";
    for (index_t level = 0; level <= static_cast<index_t>(levels); ++level)
    {
        gsFrogBasis<real_t> basis;
        basis.loadFromTemplate(mesh, frogDir, p);
        gsInfo << "Level " << level << ": faces=" << mesh->nFaces() << ", basis "
               << basis.size() << " dofs (" << basis.numTemplateFunctions()
               << " template functions)\n";

        const index_t g0 = mesh->geoDim();
        const gsVector<real_t> err = mesh->addFitDimension(func, basis, quadPoints);
        gsInfo << "  L^infty error = " << err(0) << "\n"
               << "  L^2     error = " << err(1) << " (absolute, relative " << err(2) << ")\n";
        csv << level << "," << mesh->nFaces() << "," << basis.size() << ","
            << err(0) << "," << err(1) << "," << err(2) << "\n";

        // one timestep per level (fit is the last geometry dim -> scalar field)
        mesh->addParaviewTimeStep(pc, static_cast<real_t>(level), pcNet.get(),
                                  netDir, netBase + "_t" + std::to_string(level));
        mesh->dropDims(mesh->geoDim() - g0);   // remove this level's fit dim again

        if (level < static_cast<index_t>(levels))
        {
            std::map<index_t, gsSparseMatrix<real_t> > mats =
                gsFrogLoadSubdivisionMatrices<real_t>(subdivDir, *mesh);
            mesh = mesh->subdivide(mats);
            gsInfo << "  subdivided: faces=" << mesh->nFaces() << "\n";
        }
    }
    pc.save();
    if (pcNet) pcNet->save();

    // (5) CSV table next to the paraview output
    const std::string csvFn = outDir + "/fit-" + base + ".csv";
    std::ofstream csvFile(csvFn.c_str());
    GISMO_ASSERT(csvFile.good(), "frogFitting: cannot write " << csvFn);
    csvFile << csv.str();
    csvFile.close();

    gsInfo << "Wrote " << collFn << " (" << (levels + 1) << " timesteps, one per level)"
           << " and " << csvFn << "\n";
    if (pcNet) gsInfo << "Wrote " << outDir << "/" << netBase << ".pvd\n";

    return EXIT_SUCCESS;
}
