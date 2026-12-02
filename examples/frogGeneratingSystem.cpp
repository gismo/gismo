/** @file frogGeneratingSystem.cpp

    @brief Export the functions of a FROG basis to ParaView.

    The mesh is either loaded from a file (-m/--mesh: .xml via gsFileData,
    .off/.obj/.stl via gsSurfMesh::read, geometry = degree-p linear
    interpolation of the vertex positions) or, if no mesh file is given,
    created synthetically as a single-EV disk (-v/--valence) with the x/y
    taken from the reference configuration (-r/--refDir,
    gsFrogMesh::addDimsFromFile). In both cases the complete gsFrogBasis is
    built from the FROG directory (-d/--frogDir): with a template object for
    the synthetic mesh, from the directory (one template per EV valence
    present in the mesh) otherwise. No files are read after the basis exists.

    Every basis function is appended to the mesh as one more geometry
    dimension (makeSpline + gsFrogMesh::addDims) and exported via
    gsFrogMesh::addParaviewTimeStep, which writes the first three dimensions
    as the geometry and every further dimension as a scalar field (ParaView
    heatmap). Hence synthetic meshes (geoDim 2 + function = 3) appear as 3D
    hypersurfaces (x, y, funcValue), while 3D meshes (geoDim 3 + function = 4)
    appear as the 3D surface with the function as the field "dim3".

    One timestep per basis function (basis.size() timesteps; the first
    numTemplateFunctions() are the generating-system functions of the full
    file in file order, the rest are the regular C1 stencil basis functions).
    With --allAtOnce, all basis functions are appended at once and a single
    timestep is written (file suffix _all). With --controlNet, a second
    collection <base>_cnet.pvd with the control nets is written, so surface
    and control net can be colored independently in ParaView.

    Output layout: <output>/<frogDirName>/<base>.pvd
    (plus one .vts file per patch per timestep), where <base> is
    full-v<valence>p<degree> for the synthetic mesh and
    mesh-<meshFileBasename>-p<degree> for a mesh file (each with optional
    _all suffix).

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
    -o, --output     Output folder; a subfolder named after the
                     frog directory is created inside it.         (default: output)
    -c, --controlNet Also export the control net of every patch for every
                     timestep into a separate .pvd collection.    (default: off)
    -a, --allAtOnce  Append all basis functions at once and write a single
                     timestep (file suffix _all) instead of one
                     timestep per function.                        (default: off)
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
    std::string output ("output");
    bool controlNet = false;
    bool allAtOnce  = false;

    gsCmdLine cmd("Export the functions of a FROG basis to ParaView timesteps.");
    cmd.addInt   ("v", "valence", "Valence of the extraordinary vertex for the synthetic single-EV mesh", valence);
    cmd.addInt   ("p", "degree",  "Degree of the Bezier patches (equal in both tensor directions)", degree);
    cmd.addString("m", "mesh",    "Mesh file (.xml/.off/.obj/.stl); if given, it supersedes --valence and provides the geometry", meshFile);
    cmd.addString("d", "frogDir", "Frog directory containing full-v<valence>p<degree>.xml (resolved via gsFileManager)", frogDir);
    cmd.addString("r", "refDir",  "Reference-configuration directory containing refconfig-v<valence>p<degree>.xml (synthetic mesh only)", refDir);
    cmd.addString("o", "output",  "Output folder; a subfolder named after the frog directory is created inside it", output);
    cmd.addSwitch("c", "controlNet", "Additionally export the control net (control point grid) of each patch for every timestep", controlNet);
    cmd.addSwitch("a", "allAtOnce", "Append all basis functions at once and write a single timestep (file suffix _all) instead of one timestep per function", allAtOnce);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    const short_t p = static_cast<short_t>(degree);

    // (1) create the mesh and build the basis on it
    gsFrogMesh<real_t>::Ptr mesh;
    gsFrogBasis<real_t> basis;
    std::string base;
    if (meshFile.empty())
    {
        // synthetic single-EV mesh; template loaded once, basis built from
        // the template object (no further file loading)
        gsFrogTemplate<real_t> tmpl;
        tmpl.load(frogDir, valence, p);
        const index_t v = tmpl.valence();
        const index_t R = tmpl.rings();
        mesh.reset(new gsFrogMesh<real_t>(gsFrogMesh<real_t>::makeSingleEV(v, R, p)));
        basis.loadFromTemplate(mesh, tmpl, p);
        base = "full-v" + std::to_string(v) + "p" + std::to_string(p);

        // reference configuration as the first two geometry dimensions (x/y)
        const std::string refFn = refDir + "/refconfig-v" + std::to_string(v) + "p" + std::to_string(p) + ".xml";
        std::string refPath = gsFileManager::findInDataDir(refFn);
        if (refPath.empty()) refPath = gsFileManager::find(refFn);
        if (refPath.empty() && gsFileManager::fileExists(refFn)) refPath = refFn;
        if (refPath.empty())
        {
            gsWarn << "Cannot find reference configuration " << refFn << "\n";
            return EXIT_FAILURE;
        }
        mesh->addDimsFromFile(refPath);
        gsInfo << "Synthetic single-EV mesh v=" << v << " R=" << R << " p=" << p << " + refconfig "
               << refPath << " (geoDim=" << mesh->geoDim() << "), basis " << basis.size() << " dofs ("
               << basis.numTemplateFunctions() << " template functions)\n";
    }
    else
    {
        // mesh from file (supersedes --valence); basis from the frog
        // directory (one template per EV valence present in the mesh)
        mesh.reset(new gsFrogMesh<real_t>(gsFrogMesh<real_t>::fromMeshFile(meshFile, p)));
        basis.loadFromTemplate(mesh, frogDir, p);
        base = "mesh-" + gsFileManager::getBasename(meshFile) + "-p" + std::to_string(p);
        gsInfo << "Loaded mesh " << meshFile << ": faces=" << mesh->nFaces() << " geoDim="
               << mesh->geoDim() << " degree=" << mesh->degree() << ", basis " << basis.size()
               << " dofs (" << basis.numTemplateFunctions() << " template functions)\n";
    }

    const index_t T = basis.size();   // one timestep per basis function
    if (allAtOnce) base += "_all";

    // (2) output folder and collections: <output>/<name of frog dir>/<base>.pvd,
    //     plus a separate control-net collection <base>_cnet.pvd with -c
    gsFileManager::mkdir(output);
    const std::string sysName = gsFileManager::getFilename(frogDir);
    const std::string outDir  = output + "/" + sysName;
    gsFileManager::mkdir(outDir);
    const std::string collFn  = outDir + "/" + base + ".pvd";
    const std::string netBase = base + "_cnet";
    const std::string netDir  = outDir + "/" + netBase + "_pvd";

    gsParaviewCollection<real_t> pc(collFn);
    memory::unique_ptr<gsParaviewCollection<real_t> > pcNet;
    if (controlNet)
    {
        gsFileManager::mkdir(netDir);
        pcNet = memory::make_unique<gsParaviewCollection<real_t> >(
            new gsParaviewCollection<real_t>(outDir + "/" + netBase + ".pvd"));
    }

    // (3) export: append each basis function as one more geometry dimension
    //     and write one timestep (gsFrogMesh::addParaviewTimeStep writes the
    //     first three dims as geometry, the rest as scalar fields)
    if (allAtOnce)
    {
        for (index_t f = 0; f < T; ++f)
        {
            gsVector<real_t> e = gsVector<real_t>::Zero(T);
            e(f) = 1;
            mesh->addDims(basis.makeSpline(e));
        }
        mesh->addParaviewTimeStep(pc, 0, pcNet.get(), netDir, netBase);
        pc.save();
        if (pcNet) pcNet->save();
        gsInfo << "Wrote " << collFn << " with 1 timestep: geometry (first 3 dims) + "
               << (mesh->geoDim() - std::min<index_t>(mesh->geoDim(), 3)) << " scalar fields for all "
               << T << " basis functions\n";
    }
    else
    {
        for (index_t f = 0; f < T; ++f)
        {
            gsVector<real_t> e = gsVector<real_t>::Zero(T);
            e(f) = 1;
            mesh->addDims(basis.makeSpline(e));   // function f as last dim
            mesh->addParaviewTimeStep(pc, static_cast<real_t>(f), pcNet.get(), netDir,
                                      netBase + "_t" + std::to_string(f));
            mesh->dropDims(1);                    // back to the mesh geometry only
        }
        pc.save();
        if (pcNet) pcNet->save();
        gsInfo << "Wrote " << collFn << " with " << T << " timesteps (one per basis function"
               << (controlNet ? "; control nets in " + outDir + "/" + netBase + ".pvd" : "") << ")\n";
    }

    return EXIT_SUCCESS;
}
