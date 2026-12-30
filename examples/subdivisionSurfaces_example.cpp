/** @file subdivisionSurfaces_example.cpp

    @brief Subdivides a mesh with a chosen subdivision scheme

    Each scheme has its own options, and ignores those of the other schemes:

    Doo-Sabin:
      --dsBoundary    0 - Chaikin's scheme along the boundary (default).
                      1 - Trimmed boundary, using the regular Doo-Sabin mask.

    Loop:
      --loopMask      0 - Simplified Loop's scheme (Warren, Weimer 2002).
                      1 - Original Loop's scheme (Loop 1987, default).
      --loopBoundary  0 - All boundary corners are rounded (default).
                      1 - The boundary corners keep their position.
      --loopAngle     Boundary vertices with a smaller angle (in degrees) are
                      corners (default 110). Used only with --loopBoundary 1.

    Catmull-Clark has no options.

    Author(s): A. Mantzaflaris, M.Marsala, D.Tolis, L. Mussmaecher
*/

#include <gismo.h>

using namespace gismo;

int main(int argc, char** argv)
{
    // General options
    std::string fn("off/cube.off");
    std::string scheme_name("Catmull-Clark");
    index_t r(1);
    bool plot = false;
    bool dm = false;
    
    // Options of the schemes (same defaults as in the classes)
    index_t dsBoundary(0);
    index_t loopMask(1);
    index_t loopBoundary(0);
    real_t  loopAngle(110);

    // Read command-line options
    gsCmdLine cmd("Subdivides a mesh with a chosen subdivision scheme.");
    cmd.addPlainString("filename", "File containing mesh", fn);
    cmd.addString("s", "scheme",
                  "Subdivision scheme: Catmull-Clark (default), Doo-Sabin, Loop",
                  scheme_name);
    cmd.addInt("r", "ref", "Number of refinement steps", r);
    cmd.addSwitch("plot", "Plot the results", plot);
    cmd.addSwitch("dual", "Create the dual mesh (graph)", dm);
    cmd.addInt("", "dsBoundary",
               "Doo-Sabin boundary: 0 = Chaikin (default), 1 = trimmed",
               dsBoundary);
    cmd.addInt("", "loopMask",
               "Loop mask: 0 = simplified, 1 = original (default)",
               loopMask);
    cmd.addInt("", "loopBoundary",
               "Loop boundary corners: 0 = rounded (default), 1 = exact",
               loopBoundary);
    cmd.addReal("", "loopAngle",
                "Loop: boundary vertices with a smaller angle (degrees) are "
                "corners (default: 110), used with --loopBoundary 1",
                loopAngle);
    try { cmd.getValues(argc,argv); } catch (int rv) { return rv; }

    // Read the mesh
    gsSurfMesh<> mesh;
    gsReadFile<>(fn, mesh);

    gsInfo << "Input: " << mesh.n_vertices() << " vertices, "
        << mesh.n_edges() << " edges, " << mesh.n_faces() << " faces. \n";

    // Create the scheme and set its options
    gsSubdivisionScheme<>* scheme = nullptr;

    if (scheme_name == "Doo-Sabin")
    {
        scheme = new gsDooSabin<>();
        scheme->options().setInt("ds.boundaryMask", dsBoundary);
    }
    else if (scheme_name == "Loop")
    {
        scheme = new gsLoop<>();
        scheme->options().setInt("loop.maskType", loopMask);
        scheme->options().setInt("loop.boundaryMask", loopBoundary);
        scheme->options().setReal("loop.cornerAngle", loopAngle);
    }
    else
    {
        if (scheme_name != "Catmull-Clark")
        {
            gsWarn << "Unknown scheme \"" << scheme_name
                   << "\", using Catmull-Clark. See -h for the choices.\n";
            scheme_name = "Catmull-Clark";
        }
        scheme = new gsCatmullClark<>();
    }

    gsInfo << scheme_name << " subdivision " << r << " times.\n";
    scheme->assign(&mesh);
    scheme->subdivide(r);  
   
    mesh.write("mesh_out.off"); // write mesh as .off file.
    if (dm) // Dual mesh
        mesh.dual_mesh_inplace();

    gsInfo << "Output: " << mesh.n_vertices() << " vertices, "
        << mesh.n_edges() << " edges, " << mesh.n_faces() << " faces. \n";

    if (plot)
    {
        gsParaview<real_t> pv;
        pv.options().setSwitch("show", true);
        pv.write(mesh, "mesh_out");
    }

    delete scheme;

    return EXIT_SUCCESS;
}
