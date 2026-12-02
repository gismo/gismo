/** @file frogGeneratingSystem.cpp

    @brief Export the functions of a FROG basis to ParaView.

    Two modes:

    * Synthetic single-EV mesh (default, or -v given): the abstract mesh is
      makeSingleEV(valence, rings, p) and its x/y come from the reference
      configuration (`refconfig-v<valence>p<degree>.xml` in the given
      reference-configuration directory), loaded via gsFrogMesh::addDimsFromFile.
      The template `full-v<valence>p<degree>.xml` in the FROG directory is
      loaded once as a gsFrogTemplate and the complete gsFrogBasis is built
      from it (loadFromTemplate with the template object). Each basis function
      is appended as one more geometry dimension (makeSpline + addDims), so
      every timestep is a 3D hypersurface (x, y, funcValue), then the last
      dimension is dropped again (dropDims).

    * Mesh file (-m/--mesh, supersedes -v): the mesh is loaded with
      gsFrogMesh::fromMeshFile (gismo mesh IO: .xml via gsFileData, .off/.obj/
      .stl via gsSurfMesh::read) and its geometry is the degree-p linear
      interpolation of the vertex positions (geoDim 3). The basis is built
      from the FROG directory (loadFromTemplate with the directory, which loads
      one template per EV valence present in the mesh; no refconfig is used).
      Here each basis function is written as a scalar point-data field on the
      3D surface (gsField + addField), so ParaView shows it as a heatmap.

    In both modes, for each of the basis.size() basis functions one timestep is
    written to a ParaView collection (.pvd) (the first numTemplateFunctions()
    basis functions are the generating-system functions of the full file in
    file order, the remaining ones are the regular C1 stencil basis functions).
    With --allAtOnce, a single timestep containing all basis functions at once
    is written instead (file suffix _all). With --controlNet, a second
    collection <base>_cnet.pvd is written containing the control nets, so that
    surface and control net can be colored independently in ParaView.

    Output layout: <output>/<frogDirName>/<base>.pvd
    (plus one .vts file per patch per timestep), where <base> is
    full-v<valence>p<degree> in synthetic mode and
    mesh-<meshFileBasename>-p<degree> in mesh mode (each with optional _all).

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
                     refconfig-v<valence>p<degree>.xml (synthetic mode only).
                                                              (default: frog/reference-configurations/typeA)
    -o, --output     Output folder; a subfolder named after the
                     frog directory is created inside it.         (default: output)
    -c, --controlNet Also export the control net of every patch for every
                     timestep into a separate .pvd collection.    (default: off)
    -a, --allAtOnce  Show all basis functions overlapping in a single
                     timestep (output files get the suffix _all) instead
                     of one timestep per function.                 (default: off)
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
    cmd.addString("r", "refDir",  "Reference-configuration directory containing refconfig-v<valence>p<degree>.xml (synthetic mode only)", refDir);
    cmd.addString("o", "output",  "Output folder; a subfolder named after the frog directory is created inside it", output);
    cmd.addSwitch("c", "controlNet", "Additionally export the control net (control point grid) of each patch for every timestep", controlNet);
    cmd.addSwitch("a", "allAtOnce", "Show all basis functions overlapping in a single timestep (file suffix _all) instead of one timestep per function", allAtOnce);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    const short_t p = static_cast<short_t>(degree);

    // (1) mesh + basis. Synthetic single-EV mesh if no mesh file is given
    //     (valence superseded by --mesh), otherwise load the mesh file and
    //     build the basis from the frog directory (one template per EV valence
    //     present in the mesh, discovered from the mesh topology).
    gsFrogMesh<real_t>::Ptr mesh;
    gsFrogBasis<real_t> basis;
    std::string base;
    const bool synthetic = meshFile.empty();
    if (synthetic)
    {
        gsFrogTemplate<real_t> tmpl;
        tmpl.load(frogDir, valence, p);
        const index_t v = tmpl.valence();
        const index_t R = tmpl.rings();
        mesh.reset(new gsFrogMesh<real_t>(gsFrogMesh<real_t>::makeSingleEV(v, R, p)));
        basis.loadFromTemplate(mesh, tmpl, p);   // from the template object, no more file loading
        base = "full-v" + std::to_string(v) + "p" + std::to_string(p);
        gsInfo << "Synthetic single-EV mesh v=" << v << " R=" << R << " p=" << p << ": basis "
               << basis.size() << " dofs (" << basis.numTemplateFunctions() << " template functions)\n";

        // (2) reference configuration as the first two geometry dimensions (x/y)
        const std::string refFn = refDir + "/refconfig-v" + std::to_string(v) + "p" + std::to_string(p) + ".xml";
        std::string refPath = gsFileManager::findInDataDir(refFn);
        if (refPath.empty()) refPath = gsFileManager::find(refFn);
        if (refPath.empty() && gsFileManager::fileExists(refFn)) refPath = refFn;
        if (refPath.empty())
        {
            gsWarn << "Cannot find reference configuration " << refFn << "\n";
            return EXIT_FAILURE;
        }
        const index_t refDim = mesh->addDimsFromFile(refPath);
        gsInfo << "Loaded reference configuration " << refPath << " as " << refDim
               << " geometry dims (geoDim=" << mesh->geoDim() << ")\n";
    }
    else
    {
        mesh.reset(new gsFrogMesh<real_t>(gsFrogMesh<real_t>::fromMeshFile(meshFile, p)));
        basis.loadFromTemplate(mesh, frogDir, p); // directory: per-EV-valence templates
        base = "mesh-" + gsFileManager::getBasename(meshFile) + "-p" + std::to_string(p);
        gsInfo << "Loaded mesh " << meshFile << ": faces=" << mesh->nFaces() << " geoDim="
               << mesh->geoDim() << " degree=" << mesh->degree() << ", basis " << basis.size()
               << " dofs (" << basis.numTemplateFunctions() << " template functions)\n";
    }

    const index_t nF = mesh->nFaces();
    const index_t T = basis.size();   // one timestep per basis function
    if (allAtOnce) base += "_all";

    // (3) output folder: <output>/<name of frog dir>/
    gsFileManager::mkdir(output);
    const std::string sysName = gsFileManager::getFilename(frogDir);
    const std::string outDir  = output + "/" + sysName;
    gsFileManager::mkdir(outDir);
    const std::string collFn  = outDir + "/" + base + ".pvd";

    gsParaviewCollection<real_t> pc(collFn);
    // separate collection for the control nets, so that surface and control
    // net can be opened (and colored) independently in ParaView
    const std::string netBase = base + "_cnet";
    const std::string netDir  = outDir + "/" + netBase + "_pvd";
    memory::unique_ptr<gsParaviewCollection<real_t> > pcNet;
    if (controlNet)
    {
        gsFileManager::mkdir(netDir);
        pcNet = memory::make_unique<gsParaviewCollection<real_t> >(
            new gsParaviewCollection<real_t>(outDir + "/" + netBase + ".pvd"));
    }

    if (!synthetic)
    {
        // (4m) mesh mode: the 3D mesh geometry is the surface; each basis
        //      function is a scalar point-data field (heatmap) on it
        gsMultiPatch<real_t> geo = mesh->toMultiPatch();
        if (allAtOnce)
        {
            pc.newTimeStep(geo, 0);
            for (index_t f = 0; f < T; ++f)
            {
                gsVector<real_t> e = gsVector<real_t>::Zero(T);
                e(f) = 1;
                // NB: gsField stores a non-owning pointer to the function
                // multipatch, so it must outlive the addField call
                gsMultiPatch<real_t> funMp = basis.makeSpline(e).toMultiPatch();
                gsField<real_t> field(geo, funMp);
                pc.addField(field, "func" + std::to_string(f));
            }
            pc.saveTimeStep();
            if (pcNet)
                for (index_t k = 0; k < nF; ++k)
                {
                    const std::string fn = netBase + "_cnet" + std::to_string(k);
                    writeSingleControlNet(geo.piece(k), netDir + "/" + fn);
                    pcNet->addPart("./" + netBase + "_pvd/" + fn + ".vtp", 0,
                                   "Control Net" + std::to_string(k));
                }
            pc.save();
            if (pcNet) pcNet->save();
            gsInfo << "Wrote " << collFn << " with 1 timestep, 3D mesh surface + " << T
                   << " scalar fields\n";
            return EXIT_SUCCESS;
        }
        for (index_t f = 0; f < T; ++f)
        {
            gsVector<real_t> e = gsVector<real_t>::Zero(T);
            e(f) = 1;
            // NB: gsField stores a non-owning pointer to the function
            // multipatch, so it must outlive the addField call
            gsMultiPatch<real_t> funMp = basis.makeSpline(e).toMultiPatch();
            gsField<real_t> field(geo, funMp);
            pc.newTimeStep(geo, (real_t)f);
            pc.addField(field, "func");
            pc.saveTimeStep();
            if (pcNet)
                for (index_t k = 0; k < nF; ++k)
                {
                    const std::string fn = netBase + "_t" + std::to_string(f) + "_cnet" + std::to_string(k);
                    writeSingleControlNet(geo.piece(k), netDir + "/" + fn);
                    pcNet->addPart("./" + netBase + "_pvd/" + fn + ".vtp",
                                   static_cast<real_t>(f), "Control Net" + std::to_string(k));
                }
        }
        pc.save();
        if (pcNet)
        {
            pcNet->save();
            gsInfo << "Wrote " << outDir << "/" << netBase << ".pvd (" << T << " timesteps of the mesh control net)\n";
        }
        gsInfo << "Wrote " << collFn << " with " << T << " timesteps (3D mesh surface, one .vts per patch, field 'func')\n";
        return EXIT_SUCCESS;
    }

    if (allAtOnce)
    {
        // (4a) synthetic mode, all basis functions at once: one single timestep
        //      whose multipatch contains the patches of every basis function
        //      (T * nF pieces), so all functions overlap in one view
        typename gsMultiPatch<real_t>::PatchContainer patches;
        patches.reserve(T * nF);
        for (index_t f = 0; f < T; ++f)
        {
            gsVector<real_t> e = gsVector<real_t>::Zero(T);
            e(f) = 1;
            mesh->addDims(basis.makeSpline(e));      // append function f as last dim
            for (index_t k = 0; k < nF; ++k)
                patches.push_back(new gsTensorBSpline<2,real_t>(mesh->bezierPatch(k, mesh->coefs(k))));
            mesh->dropDims(1);                       // back to the reference configuration
        }
        gsMultiPatch<real_t> all(patches);           // C^-1, no interfaces needed for plotting
        pc.newTimeStep(all, 0);
        pc.saveTimeStep();
        if (pcNet)
            for (index_t k = 0; k < all.nPieces(); ++k)
            {
                const std::string fn = netBase + "_cnet" + std::to_string(k);
                writeSingleControlNet(all.piece(k), netDir + "/" + fn); // writes fn + ".vtp"
                pcNet->addPart("./" + netBase + "_pvd/" + fn + ".vtp", 0,
                               "Control Net" + std::to_string(k));
            }
        pc.save();
        if (pcNet) pcNet->save();
        gsInfo << "Wrote " << collFn << " with 1 timestep containing all " << T
               << " basis functions (" << all.nPieces() << " patches)\n";
        if (pcNet)
            gsInfo << "Wrote " << outDir << "/" << netBase << ".pvd with 1 timestep containing all "
                   << all.nPieces() << " control nets\n";
        return EXIT_SUCCESS;
    }

    // (4b) synthetic mode, one timestep per basis function: append basis
    //      function f as the last geometry dimension, write (refX, refY,
    //      funcValue), then remove the last dimension again
    for (index_t f = 0; f < T; ++f)
    {
        gsVector<real_t> e = gsVector<real_t>::Zero(T);
        e(f) = 1;
        gsFrogSpline<real_t> fun = basis.makeSpline(e);  // f-th basis function
        mesh->addDims(fun);                              // geoDim: refDim + 1
        gsMultiPatch<real_t> mp = mesh->toMultiPatch();
        pc.newTimeStep(mp, (real_t)f);  // timestep value = function index (file order)
        pc.saveTimeStep();
        if (pcNet)
        {
            for (index_t k = 0; k < nF; ++k)
            {
                const std::string fn = netBase + "_t" + std::to_string(f) + "_cnet" + std::to_string(k);
                writeSingleControlNet(mp.piece(k), netDir + "/" + fn); // writes fn + ".vtp"
                pcNet->addPart("./" + netBase + "_pvd/" + fn + ".vtp",
                               static_cast<real_t>(f), "Control Net" + std::to_string(k));
            }
        }
        mesh->dropDims(1);  // back to the reference configuration only
    }

    pc.save();
    gsInfo << "Wrote " << collFn << " with " << T << " timesteps (one .vts per patch per function)\n";

    if (pcNet)
    {
        pcNet->save();
        gsInfo << "Wrote " << outDir << "/" << netBase << ".pvd with " << T
               << " timesteps (one .vtp control net per patch per function)\n";
    }

    return EXIT_SUCCESS;
}
