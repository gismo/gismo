/** @file frogGeneratingSystem.cpp

    @brief Export the functions of a FROG generating system to ParaView timesteps.

    For each function of `full-v<valence>p<degree>.xml` in the given FROG
    directory, one timestep is written to a ParaView collection (.pvd). Each
    timestep is a 2D hypersurface (a gsMultiPatch of v*R^2 Bezier patches
    around a single extraordinary vertex) whose control points have x/y
    coordinates from the respective reference configuration
    (`refconfig-v<valence>p<degree>.xml` in the given reference-configuration
    directory) and z coordinate equal to the function value. (Implemented by
    loading the reference configuration onto the gsFrogMesh as two geometry
    dimensions via gsFrogMesh::addDimsFromFile and appending each function as
    one more dimension via gsFrogMesh::addDims.)

    Output layout: <output>/<frogDirName>/full-v<valence>p<degree>.pvd
    (plus one .vts file per patch per timestep), timesteps ordered as in the
    full file. With --controlNet, a second collection
    full-v<valence>p<degree>_cnet.pvd is written next to it, containing one
    .vtp control-net file per patch per timestep (the (p+1)x(p+1) control
    point grid of the patch, with the same x/y/z coordinates as the surface),
    so that surface and control net can be colored independently in ParaView.

    Command line parameters (see also --help):
    \code
    -v, --valence    Valence of the extraordinary vertex.          (default: 3)
    -p, --degree     Degree of the Bezier patches (equal in both
                     tensor directions).                          (default: 4)
    -d, --frogDir    Frog directory containing the file
                     full-v<valence>p<degree>.xml, resolved via
                     gsFileManager (data dir first, then cwd).    (default: frog/systems/lagrange)
    -r, --refDir     Directory containing the reference
                     configuration refconfig-v<valence>p<degree>.xml.
                                                              (default: frog/reference-configurations/typeA)
    -o, --output     Output folder; a subfolder named after the
                     frog directory is created inside it.         (default: output)
    -c, --controlNet Also export the control net of every patch for every
                     timestep into a separate .pvd collection.    (default: off)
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
    std::string frogDir("frog/systems/lagrange");
    std::string refDir ("frog/reference-configurations/typeA");
    std::string output ("output");
    bool controlNet = false;

    gsCmdLine cmd("Export the functions of a FROG generating system to ParaView timesteps.");
    cmd.addInt   ("v", "valence", "Valence of the extraordinary vertex", valence);
    cmd.addInt   ("p", "degree",  "Degree of the Bezier patches (equal in both tensor directions)", degree);
    cmd.addString("d", "frogDir", "Frog directory containing full-v<valence>p<degree>.xml (resolved via gsFileManager)", frogDir);
    cmd.addString("r", "refDir",  "Reference-configuration directory containing refconfig-v<valence>p<degree>.xml", refDir);
    cmd.addString("o", "output",  "Output folder; a subfolder named after the frog directory is created inside it", output);
    cmd.addSwitch("c", "controlNet", "Additionally export the control net (control point grid) of each patch for every timestep", controlNet);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    const short_t p = static_cast<short_t>(degree);

    // (1) load the generating system (full file)
    gsFrogTemplate<real_t> tmpl;
    tmpl.load(frogDir, valence, p);
    const index_t v = tmpl.valence();
    const index_t R = tmpl.rings();
    const index_t T = tmpl.numFunctions();
    gsInfo << "Loaded " << T << " functions (v=" << v << ", p=" << p << ", R=" << R << ") from "
           << frogDir << "/full-v" << v << "p" << p << ".xml\n";

    // (2) resolve the reference configuration file (patch (s,a,b) is stored
    //     under the label "surface_s_a_b")
    const std::string refFn = refDir + "/refconfig-v" + std::to_string(v) + "p" + std::to_string(p) + ".xml";
    std::string refPath = gsFileManager::findInDataDir(refFn);
    if (refPath.empty()) refPath = gsFileManager::find(refFn);
    if (refPath.empty() && gsFileManager::fileExists(refFn)) refPath = refFn;
    if (refPath.empty())
    {
        gsWarn << "Cannot find reference configuration " << refFn << "\n";
        return EXIT_FAILURE;
    }

    // (3) combinatorial single-EV mesh (R rings) for the patch layout/topology;
    //     face index = s*R*R + a*R + b matches patch (s,a,b). The reference
    //     configuration is loaded onto the mesh as the first two geometry
    //     dimensions (x/y).
    gsFrogMesh<real_t>::Ptr mesh(new gsFrogMesh<real_t>(gsFrogMesh<real_t>::makeSingleEV(v, R, p)));
    const index_t nF = mesh->nFaces();
    const index_t per = (p + 1) * (p + 1);
    const index_t refDim = mesh->addDimsFromFile(refPath);
    gsInfo << "Loaded reference configuration " << refPath << " as " << refDim
           << " geometry dims (geoDim=" << mesh->geoDim() << ")\n";

    // (4) output folder: <output>/<name of frog dir>/
    gsFileManager::mkdir(output);
    const std::string sysName = gsFileManager::getFilename(frogDir);
    const std::string outDir  = output + "/" + sysName;
    gsFileManager::mkdir(outDir);
    const std::string collFn  = outDir + "/full-v" + std::to_string(v) + "p" + std::to_string(p) + ".pvd";

    // (5) one timestep per function: 3D control net (refX, refY, funcValue)
    gsParaviewCollection<real_t> pc(collFn);
    // separate collection for the control nets, so that surface and control
    // net can be opened (and colored) independently in ParaView
    const std::string netBase = "full-v" + std::to_string(v) + "p" + std::to_string(p) + "_cnet";
    const std::string netDir  = outDir + "/" + netBase + "_pvd";
    memory::unique_ptr<gsParaviewCollection<real_t> > pcNet;
    if (controlNet)
    {
        gsFileManager::mkdir(netDir);
        pcNet = memory::make_unique<gsParaviewCollection<real_t> >(
            new gsParaviewCollection<real_t>(outDir + "/" + netBase + ".pvd"));
    }

    for (index_t f = 0; f < T; ++f)
    {
        // scalar control values of function f per face (patch (s,a,b) = face s*R*R+a*R+b)
        std::vector<gsMatrix<real_t> > fc(nF);
        for (index_t s = 0; s < v; ++s)
            for (index_t a = 0; a < R; ++a)
                for (index_t b = 0; b < R; ++b)
                {
                    const index_t face = s * R * R + a * R + b;
                    gsMatrix<real_t> c(per, 1);
                    for (index_t i = 0; i <= p; ++i)
                        for (index_t j = 0; j <= p; ++j)
                            c(i + (p + 1) * j, 0) = tmpl.coef(f, s, a, b, i, j);
                    fc[face] = c;
                }
        // append the function as one more geometry dimension: (refX, refY, funcValue)
        gsFrogSpline<real_t> fun(mesh, fc);
        mesh->addDims(fun);
        GISMO_ASSERT(mesh->geoDim() == refDim + 1, "unexpected geoDim after addDims");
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
