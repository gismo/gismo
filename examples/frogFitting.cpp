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

    Isogeometric setup: before fitting, all geometry dimensions are L2-
    projected into the basis (gsFrogMesh::projectDimsIntoBasis), so the
    physical domain is itself a FROG spline; for the synthetic meshes this
    is a no-op up to round-off (the reference configuration already lies in
    the space), for file meshes the geometry is approximated in the space.
    The projection errors per dimension are printed.

    The target function is given as a string (-f/--function, parsed with
    gsFunctionExpr, variables x/y/z) and fitted in the basis by least squares
    over -q/--quadPoints Gauss-Legendre points per direction per patch
    (physical L2, i.e. quadrature weights times the Jacobian determinant of
    the geometry map; see gsFrogMesh::addFitDimension). If the function uses
    more variables than the mesh has dimensions, zero dims are appended
    first, so the fit becomes a later dimension. The fitted control values
    are appended as one more geometry dimension. The errors {L^infty, L^2
    absolute, L^2 relative} are printed.

    Output layout: <output>/<frogDirName>/fit-<base>.pvd (one timestep, plus
    one .vts per patch), where <base> is full-v<valence>p<degree> for the
    synthetic mesh and mesh-<meshFileBasename>-p<degree> for a mesh file.
    The surface is always exported with four dimensions (missing dims are
    filled with the fit), so it can also be viewed as a heatmap.
    With --controlNet, a second collection fit-<base>_cnet.pvd with the
    control nets is written. With --error, a third collection
    fit-<base>_err.pvd with the original mesh (without the appended fit
    dimension) plus the exact pointwise absolute fit error |f - fit| as a
    scalar field "error" is written.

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
                     (resolved via gsFileManager).    (default:
   frog/systems/bubble) -r, --refDir     Reference-configuration directory
   containing refconfig-v<valence>p<degree>.xml (synthetic mesh only). (default:
   frog/reference-configurations) -f, --function   Target function as a string
   in x/y/z, e.g. "sin(x)*cos(y)". (default: sin(x)*cos(y)) -q, --quadPoints
   Gauss-Legendre quadrature points per direction per patch. (default: 2p+1) -o,
   --output     Output folder; a subfolder named after the frog directory is
   created inside it.         (default: output) -c, --controlNet Also export the
   control net (control point grid) of each patch into a separate .pvd
   collection.                             (default: off)
    -e, --error      Also export the original mesh plus the exact pointwise
   absolute fit error as a scalar
   field into fit-<base>_err.pvd.       (default: off)
    \endcode

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
*/

#include <gismo.h>
#include <iostream>
#include <string>

using namespace gismo;

int main(int argc, char* argv[])
{
    index_t valence = 3;
    index_t degree = 4;
    std::string meshFile("");
    std::string frogDir("frog/systems/bubble");
    std::string refDir("frog/reference-configurations");
    std::string funcStr("sin(x)*cos(y)");
    index_t quadPoints = -1; // -1 = default 2p+1
    std::string output("output");
    bool controlNet = false;
    bool exportError = false;

    gsCmdLine cmd("Fit a function in a FROG basis on a FROG mesh and export to "
                  "ParaView.");
    cmd.addInt(
        "v", "valence",
        "Valence of the extraordinary vertex for the synthetic single-EV mesh",
        valence);
    cmd.addInt("p", "degree",
               "Degree of the Bezier patches (equal in both tensor directions)",
               degree);
    cmd.addString("m", "mesh",
                  "Mesh file (.xml/.off/.obj/.stl); if given, it supersedes "
                  "--valence and provides the geometry",
                  meshFile);
    cmd.addString("d", "frogDir",
                  "Frog directory containing full-v<valence>p<degree>.xml "
                  "(resolved via gsFileManager)",
                  frogDir);
    cmd.addString("r", "refDir",
                  "Reference-configuration directory containing "
                  "refconfig-v<valence>p<degree>.xml (synthetic mesh only)",
                  refDir);
    cmd.addString(
        "f", "function",
        "Target function as a string in x/y/z, e.g. \"sin(x)*cos(y)\"",
        funcStr);
    cmd.addInt("q", "quadPoints",
               "Gauss-Legendre quadrature points per direction per patch "
               "(default: 2p+1)",
               quadPoints);
    cmd.addString("o", "output",
                  "Output folder; a subfolder named after the frog directory "
                  "is created inside it",
                  output);
    cmd.addSwitch("c", "controlNet",
                  "Additionally export the control net (control point grid) of "
                  "each patch",
                  controlNet);
    cmd.addSwitch("e", "error",
                  "Additionally export the original mesh plus the exact "
                  "pointwise absolute fit error as a scalar field into "
                  "fit-<base>_err.pvd",
                  exportError);
    try
    {
        cmd.getValues(argc, argv);
    }
    catch (int rv)
    {
        return rv;
    }

    const short_t p = static_cast<short_t>(degree);
    if (quadPoints < 0)
        quadPoints = 2 * degree + 1;

    // (1) create the mesh
    gsFrogMesh<real_t>::Ptr mesh;
    std::string base;
    if (meshFile.empty())
    {
        mesh.reset(new gsFrogMesh<real_t>(
            gsFrogMesh<real_t>::makeSyntheticEV(valence, p, frogDir, refDir)));
        base = "full-v" + std::to_string(mesh->layoutValence()) + "p" +
               std::to_string(p);
    }
    else
    {
        mesh.reset(new gsFrogMesh<real_t>(
            gsFrogMesh<real_t>::fromMeshFile(meshFile, p)));
        base = "mesh-" + gsFileManager::getBasename(meshFile) + "-p" +
               std::to_string(p);
    }
    gsInfo << "Mesh: faces=" << mesh->nFaces() << " geoDim=" << mesh->geoDim()
           << " degree=" << mesh->degree() << "\n";

    // (2) parse the target function; if it uses z but the mesh is 2D, the mesh
    //     is padded with a zero dim inside addFitDimension
    short_t fdim = mesh->geoDim() < 3 && funcStr.find('z') != std::string::npos
                       ? 3
                       : mesh->geoDim();
    gsFunctionExpr<real_t> func(funcStr, fdim);
    gsInfo << "Fitting \"" << funcStr << "\" (domainDim=" << func.domainDim()
           << ", " << quadPoints << " Gauss points per direction per patch)\n";

    // (3) basis
    gsFrogBasis<real_t> basis;
    basis.loadFromTemplate(mesh, frogDir, p);
    gsInfo << "Basis: " << basis.size() << " dofs ("
           << basis.numTemplateFunctions() << " template functions)\n";

    // (3b) isogeometric setup: L2-project the geometry dims into the basis,
    //      so the physical domain is itself a FROG spline (a no-op up to
    //      round-off for the synthetic meshes, whose reference configuration
    //      already lies in the space)
    mesh->projectDimsIntoBasis(basis, quadPoints);

    // (4) fit and export
    const typename gsFrogMesh<real_t>::FitResult fit =
        mesh->addFitDimension(func, basis, quadPoints);
    gsInfo << "L^infty error = " << fit.linf << "\n"
           << "L^2     error = " << fit.l2 << " (absolute, relative "
           << fit.l2rel << ")\n";

    gsFileManager::mkdir(output);
    const std::string outDir =
        output + "/" + gsFileManager::getFilename(frogDir);
    gsFileManager::mkdir(outDir);
    const std::string collFn = outDir + "/fit-" + base + ".pvd";
    gsParaviewCollection<real_t> pc(collFn);
    const std::string netBase = "fit-" + base + "_cnet";
    const std::string netDir = outDir + "/" + netBase + "_pvd";
    memory::unique_ptr<gsParaviewCollection<real_t>> pcNet;
    if (controlNet)
    {
        gsFileManager::mkdir(netDir);
        pcNet = memory::make_unique<gsParaviewCollection<real_t>>(
            new gsParaviewCollection<real_t>(outDir + "/" + netBase + ".pvd"));
    }

    // export the surface with four dimensions: fill up missing dims with
    // the fit (the last dim), so the surface can also be viewed as a
    // heatmap (scalar field "dim3") in ParaView
    const index_t gFit = mesh->geoDim(); // includes the fit dim
    const index_t nPad = std::max<index_t>(4 - gFit, 0);
    if (nPad > 0)
    {
        std::vector<gsMatrix<real_t>> pad(mesh->nFaces());
        for (index_t f = 0; f < mesh->nFaces(); ++f)
            pad[f] = mesh->coefs(f).col(gFit - 1).replicate(1, nPad);
        mesh->addDims(pad);
    }

    // one timestep (the fit is the last geometry dim -> scalar field)
    mesh->addParaviewTimeStep(pc, 0, pcNet.get(), netDir, netBase);

    if (pcNet)
    {
        // global DOF coefficients as a point cloud in the control-net
        // collection: row j = the coefficient vector of dof j over all
        // geometry dims (existing dims projected to global coefs, the fit
        // dim from the fit itself); first min(geoDim,3) dims are the point
        // coordinates, further dims scalar point-data fields. The cloud
        // always has four dimensions: if the mesh is 2D (geoDim 3 incl.
        // the fit), the fit is used for both the third coordinate and the
        // fourth (scalar field) dimension.
        const index_t nD = basis.size();
        const index_t g = gFit; // includes the fit dim, before surface padding
        const index_t g4 = std::max<index_t>(g, 4);
        gsMatrix<real_t> dofCoefs(nD, g4);
        for (index_t d = 0; d + 1 < g; ++d)
        {
            std::vector<gsMatrix<real_t>> c1(mesh->nFaces());
            for (index_t f = 0; f < mesh->nFaces(); ++f)
                c1[f] = mesh->coefs(f).col(d);
            dofCoefs.col(d) =
                basis.projectToGlobal(gsFrogSpline<real_t>(mesh, c1));
        }
        dofCoefs.col(g - 1) = fit.coefs;
        for (index_t d = g; d < g4; ++d)
            dofCoefs.col(d) = fit.coefs; // fill up to four dims with the fit
        gsFrogMesh<real_t>::writeDofCloudParaview(
            dofCoefs, netDir + "/" + netBase + "_dofs");
        pcNet->addPart("./" + gsFileManager::getFilename(netDir) + "/" +
                           netBase + "_dofs.vtp",
                       0, "Global DOFs");
    }
    pc.save();
    gsInfo << "Wrote " << collFn << " (1 timestep)\n";

    if (pcNet)
    {
        pcNet->save();
        gsInfo << "Wrote " << outDir << "/" << netBase << ".pvd\n";
    }

    if (exportError)
    {
        // original mesh (without the appended fit dim) + exact |f - fit|
        // scalar field on it
        const std::string errFn = outDir + "/fit-" + base + "_err.pvd";
        mesh->dropDims(nPad + 1); // undo surface padding + appended fit dim
        mesh->writeParaviewError(errFn, func, basis.makeSpline(fit.coefs));
        gsInfo << "Wrote " << errFn << " (original mesh + error field)\n";
    }

    return EXIT_SUCCESS;
}
