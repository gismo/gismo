/** @file frogSubdivisionMatrices.cpp

    @brief Compute the EV subdivision matrix of a FROG system and store it as XML.

    For a single-EV mesh of valence v and degree p (rings R read from
    full-v<v>p<p>.xml in the FROG directory), this example builds the coarse
    mesh and its combinatorial subdivision (quad_split, one level), builds the
    fresh template basis on the refined mesh, and computes the subdivision
    matrix near the EV (see gsFrogBasis::computeSubdivisionMatrix):

      rows = fine local Bezier coefs of the faces within 2R rings of the EV,
      cols = coarse local Bezier coefs of the faces within the inner R rings
      (R = template rings)
             (EV-map patch ordering (s,a,b), patch frame, cp index i+(p+1)*j).

    Each column is obtained by sampling the corresponding coarse local Bezier
    basis function at (q)^2 Gauss-Legendre points per fine patch of the 2R-ring
    neighborhood (coarse parameter point via the combinatorial fine->coarse
    map of the subdivision) and least-squares fitting it in the fine basis
    restricted to dofs with support in that neighborhood; the fitted fine
    global coefficients are mapped to fine local coefs via the fine coupling
    map.

    The matrix is written to <output>/subdiv-v<v>p<p>.xml as a G+Smo XML file
    (gsFileData, sparse matrix + metadata strings). The actual subdivision of
    a FROG mesh loads these files with gsFrogLoadSubdivisionMatrices and uses
    them near EVs (gsFrogMesh::subdivide).

    Command line parameters (see also --help):
    \code
    -v, --valence    Valence of the extraordinary vertex.     (default: 3)
    -p, --degree     Degree of the Bezier patches.            (default: 4)
    -q, --quadrature Gauss-Legendre points per direction per
                     fine patch (0 = p+2).                    (default: 0)
    -t, --tol        Drop matrix entries with |val| <= tol * max|entry|
                     (solver noise).                          (default: 1e-9)
    -d, --frogDir    Frog system directory containing
                     full-v<valence>p<degree>.xml (resolved
                     via gsFileManager).  (default: frog/systems/lagrange)
    -r, --refDir     Reference-configuration directory; only
                     used for the default output path.
                                          (default: frog/reference-configurations/typeA)
    -o, --output     Output directory for subdiv-v<v>p<p>.xml
                     (default: <data dir>/frog/subdivision/<frogDir name>/<refDir name>)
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
    index_t valence  = 3;
    index_t degree   = 4;
    index_t quPerDir = 0;   // 0 -> p+2
    real_t  dropTol  = 1e-9;
    std::string frogDir("frog/systems/lagrange");
    std::string refDir ("frog/reference-configurations/typeA");
    std::string output("");

    gsCmdLine cmd("Compute the EV subdivision matrix of a FROG system and store it as XML.");
    cmd.addInt   ("v", "valence", "Valence of the extraordinary vertex", valence);
    cmd.addInt   ("p", "degree",  "Degree of the Bezier patches (equal in both tensor directions)", degree);
    cmd.addInt   ("q", "quadrature", "Gauss-Legendre points per direction per fine patch (0 = p+2)", quPerDir);
    cmd.addReal  ("t", "tol", "Drop matrix entries with |val| <= tol * max|entry| (solver noise)", dropTol);
    cmd.addString("d", "frogDir", "Frog system directory containing full-v<valence>p<degree>.xml (resolved via gsFileManager)", frogDir);
    cmd.addString("r", "refDir",  "Reference-configuration directory (only used for the default output path)", refDir);
    cmd.addString("o", "output",  "Output directory for subdiv-v<valence>p<degree>.xml (default: <data dir>/frog/subdivision/<frogDir name>/<refDir name>)", output);
    try { cmd.getValues(argc, argv); } catch (int rv) { return rv; }

    const short_t p = static_cast<short_t>(degree);
    if (quPerDir <= 0) quPerDir = degree + 2;

    // template gives valence and ring count R
    gsFrogTemplate<real_t> tmpl;
    tmpl.load(frogDir, valence, p);
    const index_t v = tmpl.valence();
    const index_t R = tmpl.rings();

    // coarse single-EV mesh and its combinatorial subdivision (no geometry stored)
    gsFrogMesh<real_t> coarse = gsFrogMesh<real_t>::makeSingleEV(v, R, p);
    std::map<index_t, gsSparseMatrix<real_t> > noMats;
    gsFrogMesh<real_t>::SubdivisionMap map;
    gsFrogMesh<real_t>::Ptr fine = coarse.subdivide(noMats, &map);
    gsInfo << "Coarse single-EV mesh v=" << v << " R=" << R << " p=" << p
           << " (" << coarse.nFaces() << " faces); refined: " << fine->nFaces() << " faces\n";

    // fresh template basis on the refined mesh
    gsFrogBasis<real_t> basis;
    basis.loadFromTemplate(fine, frogDir, p);
    gsInfo << "Fine basis: " << basis.size() << " dofs\n";

    // the subdivision matrix
    gsSparseMatrix<real_t> M = gsFrogBasis<real_t>::computeSubdivisionMatrix(
        coarse, *fine, map, basis, quPerDir, dropTol);
    gsInfo << "Subdivision matrix: " << M.rows() << " x " << M.cols()
           << ", nnz = " << M.nonZeros() << "\n";

    // output path (default: inside the gismo data dir)
    if (output.empty())
        output = std::string(GISMO_DATA_DIR) + "frog/subdivision/"
               + gsFileManager::getFilename(frogDir) + "/"
               + gsFileManager::getFilename(refDir);
    // mkdir -p
    std::string acc;
    for (size_t i = 0; i < output.size(); ++i)
    {
        acc += output[i];
        if (output[i] == '/' && acc.size() > 1)
            gsFileManager::mkdir(acc.substr(0, acc.size() - 1));
    }
    gsFileManager::mkdir(output);
    GISMO_ASSERT(gsFileManager::fileExists(output),
                 "frogSubdivisionMatrices: cannot create output directory " << output);

    const std::string fn = output + "/subdiv-v" + std::to_string(v) + "p"
                         + std::to_string(p) + ".xml";
    gsFrogSaveSubdivisionMatrix(fn, M, v, p, R);
    gsInfo << "Wrote " << fn << "\n";
    return EXIT_SUCCESS;
}
