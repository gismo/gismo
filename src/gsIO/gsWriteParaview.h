/** @file gsWriteParaview.h

    @brief Provides declaration of functions writing Paraview files.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris
*/

#include <gsCore/gsForwardDeclarations.h>
#include <gsCore/gsExport.h>

#include <sstream>
#include <fstream>

#pragma once

#define NS 1000


namespace gismo {


/// \brief Export a gsGeometry (without scalar information) to paraview file
///
/// \param Geo a geometry object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each patch
/// \param mesh if true, the parameter mesh is plotted as well
/// \param ctrlNet if true, the control net is plotted as well
///
/// \ingroup IO
template<class T>
void gsWriteParaview(const gsGeometry<T> & Geo, std::string const & fn,
                     unsigned npts=NS, bool mesh = false, bool ctrlNet = false,
                     bool skipPvd = false, unsigned precision = 5);

/**
 * @brief      Writes a gsMappedSpline geometry
 *
 * @param      mspline  The mapped spline
 * @param      fn       The filename
 * @param[in]  npts     The number of sampling points
 *
 */
template<class T>
void gsWriteParaview(gsMappedSpline<2,T> const& mspline,
                     std::string const & fn,unsigned npts = NS, bool skipPvd = false,
                     unsigned precision = 5);




/**
 * @brief      Plot the basis functions of a multi-basis
 *
 * @param      mp    A multi-patch geometry to plot the basis on
 * @param      mb    The multi-basis
 * @param      fn    The file name
 * @param[in]  npts  The number of points
 *
 */
template<class T>
void gsWriteParaview(gsMultiPatch<T> const& mp, gsMultiBasis<T> const& mb,
                     std::string const & fn, unsigned npts = NS, bool skipPvd = false,
                     unsigned precision = 5);

/**
 * @brief      Writes a gsMappedBasis over a gsMappedSpline geometry
 *
 * @param      mspline      The mapped spline
 * @param      mbasis       The mapped basis
 * @param      fn           The filename
 * @param      fullsupport  Plot the basis over the whole domain
 * @param      indices      Basis functions to be plotted
 * @param[in]  npts         The number of sampling points
 *
 */
template<class T>
void gsWriteParaview(gsFunctionSet<T> const& geom,
                     gsMappedBasis<2,T>  const& mbasis,
                     std::string const & fn,unsigned npts = NS,
                     const bool fullsupport = false,
                     const std::vector<index_t> indices = std::vector<index_t>(),
                     bool skipPvd = false, unsigned precision = 5);

/// \brief Export a mesh to paraview file
///
/// \param sl a gsMesh object
/// \param fn filename where paraview file is written
/// \param pvd if true, a .pvd file is generated (for compatibility)
/// \param precision digits after the decimal point (fixed notation)
///
/// Declared in gsCore/gsForwardDeclarations.h, which holds its default
/// arguments; a second declaration here could not repeat them.
//template <class T>
//void gsWriteParaview(gsMesh<T> const& sl, std::string const & fn, bool pvd = true,
//                     unsigned precision = 5);

/// \brief Exports a parametrized mesh.
template <class T>
void gsWriteParaview(gsMesh<T> const& sl, std::string const & fn, const gsMatrix<T>& params,
                     unsigned precision = 5);

template<class Scalar>
void gsWriteParaview(const gsSurfMesh<Scalar> & sm,
                                  std::string const & fn, unsigned precision = 5);

template<class Scalar>
void gsWriteParaview(const gsSurfMesh<Scalar> & sm,
                                  std::string const & fn,
                                  std::vector<std::string> props, unsigned precision = 5); //{ }

/// \brief Exports a mesh with the halfedge corresponding to each face.
///
/// \param sm: mesh pointer.
/// \param fn: filename.
/// \param eps: parameter for offset of the halfedges between the edges.
template<class Scalar>
void gsWriteHalfedgesParaview(const gsSurfMesh<Scalar>& sm, 
                              const std::string& fn,
                              real_t eps = 0.02);

/// \brief Export a vector of meshes, each mesh in its own file.
///
/// \param meshes vector of gsMesh objects
/// \param fn filename
template <typename T>
void gsWriteParaview(const std::vector<gsMesh<T> >& meshes, std::string const& fn,
                     unsigned precision = 5);


/// \brief Write a file containing a solution field (as color on its geometry) to paraview file
///
/// \param fn filename where paraview file is written
/// \param field a field object
/// \param npts number of points used for sampling each patch
/// \param mesh if true, the parameter mesh is plotted as well
/// \param pDelim is the delimiter that is used to separate fn from the patch index
template<class T>
void gsWriteParaview(const gsField<T> & field, std::string const & fn,
                     unsigned npts=NS, bool mesh = false, const std::string pDelim = "",
                     bool skipPvd = false, unsigned precision = 5);

/// \brief Write a file containing a solution \a func (as color on its geometry \a geo), defined using functionsets, to paraview file
///
/// \param geo  a \a gsFunctionSet representing the geometry to be plotted
/// \param func a \a gsFunctionSet representing the function to be plotted
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each patch
template<class T>
void gsWriteParaview(gsFunctionSet<T> const& geo, gsFunctionSet<T> const& func,
                     std::string const & fn, unsigned npts = NS, const std::string pDelim = "",
                     bool skipPvd = false, unsigned precision = 5);

/// \brief Export a multipatch Geometry (without scalar information) to paraview file
///
/// \param Geo a multipatch object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each patch
/// \param mesh if true, the parameter mesh is plotted as well
/// \param ctrlNet if true, the control net is plotted as well
template<class T>
void gsWriteParaview(const gsMultiPatch<T> & Geo, std::string const & fn,
                     unsigned npts=NS, bool mesh = false, bool ctrlNet = false, const std::string pDelim = "_",
                     unsigned precision = 5)
{
    gsWriteParaview( Geo.patches(), fn, npts, mesh, ctrlNet, pDelim, precision);
}

/// \brief Export a multipatch Geometry (without scalar information) to paraview file using Bezier elements.
///
/// \param Geo a multipatch object
/// \param fn filename where paraview file is written
/// \param singleFile if true, the entire gsMultiPatch is exported in one .vtu file, to reduce clutter
/// \param ctrlNet if true, the control net is plotted as well
template<class T>
void gsWriteParaviewBezier(const gsMultiPatch<T> & mPatch, std::string const & filename, bool ctrlNet = false);

/// \brief Export a multipatch geometry to a single unstructured-grid .vtu file.
///
/// \param mPatch a multipatch object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each patch
/// \param export_base64 if true, exports binary base64 encoded arrays
/// \param skipPvd if true, skip writing a wrapper .pvd collection
/// \param blockColors if true, an extra per-cell "BlockColor" array is written,
///        holding the patch index modulo 12, so that the patches (blocks) can be
///        colored with a cyclic color table in Paraview
template<class T>
void gsWriteParaviewUnstructuredGrid(const gsMultiPatch<T> & mPatch,
                                     std::string const & fn,
                                     unsigned npts = NS,
                                     bool export_base64 = false,
                                     bool skipPvd = false,
                                     unsigned precision = 5,
                                     bool blockColors = true);

/// \brief Export a field to a single unstructured-grid .vtu file.
///
/// \param field a field object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each patch
/// \param export_base64 if true, exports binary base64 encoded arrays
/// \param skipPvd if true, skip writing a wrapper .pvd collection
/// \param blockColors if true, an extra per-cell "BlockColor" array is written,
///        holding the patch index modulo 12, so that the patches (blocks) can be
///        colored with a cyclic color table in Paraview
template<class T>
void gsWriteParaviewUnstructuredGrid(const gsField<T> & field,
                                     std::string const & fn,
                                     unsigned npts = NS,
                                     bool export_base64 = false,
                                     bool skipPvd = false,
                                     unsigned precision = 5,
                                     bool blockColors = true);

/// \brief Export a multipatch Geometry (without scalar information) to paraview file
///
/// \param Geo a vector of the geometries to be plotted
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each geometry
/// \param mesh if true, the parameter mesh is plotted as well
/// \param ctrlNet if true, the control net is plotted as well
template<class T>
void gsWriteParaview( std::vector<gsGeometry<T> *> const & Geo,
                      std::string const & fn, unsigned npts=NS,
                      bool mesh = false, bool ctrlNet = false, const std::string pDelim = "_",
                      unsigned precision = 5);

/// \brief Export a computational mesh to paraview file
template<class T>
void gsWriteParaview(const gsMultiBasis<T> & mb, const gsMultiPatch<T> & domain,
                     std::string const & fn, unsigned npts, unsigned precision = 5);

/// \brief Export i-th Basis function to paraview file
///
/// \param i index of a basis function
/// \param basis a basis object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each curve
template<class T>
void gsWriteParaview_basisFnct(int i, gsBasis<T> const& basis,
                               std::string const & fn, unsigned npts =NS,
                               unsigned precision = 5);


/// \brief Export a Geometry slice to paraview file
///
/// \param Geo a gsGeometrySlice
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each curve
template<class T>
void gsWriteParaview(const gsGeometrySlice<T> & Geo,
                     std::string const & fn, unsigned npts =NS, unsigned precision = 5);

/// \brief Export a functionSet plot to paraview file
///
/// \param func a functionSet object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling the domain
template<class T>
void gsWriteParaview(gsFunctionSet<T> const& func,
                     std::string const & fn,
                     unsigned npts =NS, unsigned precision = 5);

/// \brief Export a function plot to paraview file
///
/// \param func a function object
/// \param supp a matrix with two columns defining (lower and upper
/// corner of) a box: this is the domain over which we shall evaluate
/// the function, after sampling
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling the domain
/// \param graph if true, plot the graph of the (first component of the)
/// function over a 1D or 2D domain; for a 3D domain the sampling grid
/// is written instead. If false, the function values are the points.
/// In all cases the first component is also written as point data.
template<class T>
void gsWriteParaview(gsFunction<T> const& func,
                     gsMatrix<T> const& supp,
                     std::string const & fn,
                     unsigned npts =NS,
                     bool graph = true,
                     unsigned precision = 5);

/// \brief Export Basis functions to paraview files
///
/// \param basis a basis object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each curve
/// \param mesh if true, the parameter mesh is plotted as well
template<class T>
void gsWriteParaview(gsBasis<T> const& basis, std::string const & fn,
                     unsigned npts =NS, bool mesh = false, unsigned precision = 5);

/// \brief Export Basis functions to paraview files
///
/// \param basis a basis object
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each curve
/// \param mesh if true, the parameter mesh is plotted as well
template<class T>
void gsWriteParaview(gsBasis<T> const& basis,
                     std::vector<index_t> const & indices,
                     std::string const & fn,
                     unsigned npts =NS, bool mesh = false, unsigned precision = 5);

/// \brief Export elements \a box to paraview files
///
/// \param box an matrix representing boxes, each box is represented by two columns
/// \param fn filename where paraview file is written
/// \param values a vector of values, each value corresponds to a box
template<class T>
void gsWriteParaview(const gsMatrix<T> & box, std::string const & fn, const std::vector<T> & values = {},
                     unsigned precision = 5);
template<class T>
void gsWriteParaview(const gsMatrix<T> & box, std::string const & fn, const gsVector<T> & values,
                     unsigned precision = 5);
template<class T>
void gsWriteParaview(const gsMatrix<T> & box, std::string const & fn, T value,
                     unsigned precision = 5);

/// \brief Export gsHBox to paraview files
///
/// \param box a gsHBox
/// \param fn filename where paraview file is written
/// \param mode controls the output format: 0 (colored by level), 1 (colored by error)
template<short_t d, class T>
void gsWriteParaview(const gsHBox<d,T> & box, std::string const & fn, short_t mode = 0);

/// \brief Export gsHBoxContainer to paraview files
///
/// \param box a gsHBoxContainer
/// \param fn filename where paraview file is written

/// \param mode controls the output format: 0 (colored by level), 1 (colored by error)
template<short_t d, class T>
void gsWriteParaview(const gsHBoxContainer<d,T> & box, std::string const & fn, short_t mode = 0);

/// \brief Export 2D Point set to Paraview file
///
/// \param X  1 times n matrix of values for x direction
/// \param Y  1 times n matrix of values for y direction
/// \param fn filename where paraview file is written
template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& X,
                           gsMatrix<T> const& Y,
                           std::string const & fn,
                           unsigned precision = 5);

/// \brief Export 3D Point set to Paraview file
///
/// \param X  1 times n matrix of values for x direction
/// \param Y  1 times n matrix of values for y direction
/// \param Z  1 times n matrix of values for z-direction
/// \param fn filename where paraview file is written
template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& X,
                           gsMatrix<T> const& Y,
                           gsMatrix<T> const& Z,
                           std::string const & fn,
                           unsigned precision = 5);

/// \brief Export 3D Point set to Paraview file
///
/// \param X  1 times n matrix of values for x direction
/// \param Y  1 times n matrix of values for y direction
/// \param Z  1 times n matrix of values for z-direction
/// \param V  1 times n matrix of values for values
/// \param fn filename where paraview file is written
template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& X,
                           gsMatrix<T> const& Y,
                           gsMatrix<T> const& Z,
                           gsMatrix<T> const& V,
                           std::string const & fn,
                           unsigned precision = 5);

/// \brief Export Point set to Paraview file
///
/// \param points matrix that contain 2D or 3D points, points are columns
/// \param fn filename where paraview file is written
template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& points, std::string const & fn,
                           unsigned precision = 5);

/// \brief Export tensor-structured point set with field data to Paraview file
///
/// \param points matrix that contain 2D or 3D points, points are columns
/// \param data
/// \param np
/// \param fn filename where paraview file is written
//template<class T>
//void gsWriteParaviewTPgrid(gsMatrix<T> const& points,
//                          gsMatrix<T> const& data,
//                           const gsVector<index_t> & np,
//                           std::string const & fn);

/// \brief Depicting edge graph of each volume of one gsSolid with a segmenting loop
///
/// \param sl a gsMesh object
/// \param fn filename where paraview file is written
/// \param numPoints_for_eachCurve number of points used for sampling each curve
/// \param vol_Num ID of face(s), that should be written
/// \param edgeThick thickness of edges
/// \param translate "translate" vector, toward the volume is translated
/// \param color_convex Color, if face is convex and not eloop.
/// \param color_nonconvex Color, if face is not convex
/// \param color_eloop Color, if is in heSet and convex
/// \param eloop     a vector of ID numbers of vertices, often for representing a segmenting loop
/// \todo please document
template <class T>
void gsWriteParaview(gsSolid<T> const& sl, std::string const & fn,
                     unsigned numPoints_for_eachCurve=50, int vol_Num=0,
                     T edgeThick=0.01, gsVector3d<T> const & translate=gsVector3d<T>(0,0,0),
                     int color_convex=0, int color_nonconvex=20, int color_eloop=10,
                     std::vector<unsigned> const & eloop=std::vector<unsigned>(),
                     unsigned precision = 5);

/// Export a gsSolid to Paraview file
template <class T>
void gsWriteParaviewSolid(gsSolid<T> const& sl,
                          std::string const & fn,
                          unsigned numSamples = NS,
                          unsigned precision = 5);

/// \brief Visualizing a gsCurveLoop
///
/// \param cloop the curve loop
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling each curve
template<class T>
void gsWriteParaview(gsCurveLoop<T> const & cloop, std::string const & fn, unsigned npts,
                     unsigned precision = 5)
{
    std::vector<gsGeometry<T> *> all_curves;
    for(index_t j =0; j< cloop.numCurves() ; j++)
        all_curves.push_back( const_cast<gsCurve<T> *>(& cloop.curve(j)) );

    gsWriteParaview( all_curves, fn, npts, false, false, "_", precision);
}

/// \brief Visualizing a gsPlanarDomain
///
/// \param pdomain the planar domain
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling
template<class T>
void gsWriteParaview(gsPlanarDomain<T> const & pdomain,
                     std::string const & fn, unsigned npts=NS, unsigned precision = 5);

/// Visualizing a gsTrimSurface
template<class T>
void gsWriteParaview(const gsTrimSurface<T> & ts, std::string const & fn,
                     unsigned npts=NS, bool trimCurves = false, unsigned precision = 5);

/// \brief Export a volumeBlock.
///
/// Currently: output file shows boundary curves of this block.
///
/// \param volBlock pointer to the volume block
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling of a curve
template<typename T>
void gsWriteParaview(const gsVolumeBlock<T>& volBlock,
                     std::string const & fn,
                     unsigned npts = NS, unsigned precision = 5);

/**
 * @brief      Writes the boundaries of a multipatch to paraview
 *
 * @param      patches  The patches
 * @param      fn       The filename
 * @param[in]  npts     The number of sampling points per boundary
 * @param[in]  ctrlNet  Plot the control net
 */
template<class T>
void gsWriteParaviewBdr(gsMultiPatch<T> const & patches,
                     std::string const & fn,
                     unsigned npts, bool ctrlNet, unsigned precision = 5);

/**
 * @brief      Writes the interfaces of a multipatch to paraview
 *
 * @param      patches  The patches
 * @param      fn       The filename
 * @param[in]  npts     The number of sampling points per interface
 * @param[in]  ctrlNet  Plot the control net
 */
template<class T>
void gsWriteParaviewIfc(gsMultiPatch<T> const & patches,
                     std::string const & fn,
                     unsigned npts, bool ctrlNet, unsigned precision = 5);

/// \brief Visualizing boundary conditions
///
/// \param pdomain the planar domain
/// \param fn filename where paraview file is written
/// \param npts number of points used for sampling
template<class T>
void gsWriteParaview(gsMultiPatch<T> const & patches,
                     typename gsBoundaryConditions<T>::bcContainer const & bcs,
                     std::string const & fn, unsigned npts=NS, bool ctrlNet=false,
                     unsigned precision = 5);

/// \brief Export a boundary/hole curve in trimmed surface
///
/// \param surf trimmed surface
/// \param idLoop curve loop number of a curve (0 - boundary, > 0 - hole)
/// \param idCurve curve number in a curve loop
/// \param fn filename (output paraview file)
/// \param npts number of points used for sampling a curve
template<typename T>
void gsWriteParaviewTrimmedCurve(const gsTrimSurface<T>& surf,
                                 const unsigned idLoop,
                                 const unsigned idCurve,
                                 const std::string fn,
                                 unsigned npts = NS,
                                 unsigned precision = 5);

// function to plot a field on a single patch
template<class T>
void writeSinglePatchField(const gsFunction<T> & geometry,
                           const gsFunction<T> & parField,
                           const bool isParam,
                           std::string const & fn, unsigned npts,
                           unsigned precision = 5);

template<class T>
void writeSingleBasisMesh(const gsBasis<T> & basis,
                          std::string const & fn,
                          unsigned precision = 5);

/// Export a computational mesh
template<class T>
void writeSingleCompMesh(const gsBasis<T> & basis, const gsGeometry<T> & Geo,
                         std::string const & fn, unsigned resolution = 8,
                         unsigned precision = 5);

/// Export an element \a box
template<class T>
GISMO_DEPRECATED
void writeSingleBox(const gsMatrix<T> & box, std::string const & fn, T value,
                    unsigned precision = 5);

/// Export a gsHBox
template<short_t d, class T>
void writeSingleHBox(const gsHBox<d,T> & box, std::string const & fn,
                     unsigned precision = 5);

/// Export a control net
template<class T>
void writeSingleControlNet(const gsGeometry<T> & Geo,
                           std::string const & fn,
                           unsigned precision = 5);

/// \brief Export the computational mesh of a whole multipatch as one file.
///
/// The per-patch meshes are concatenated into a single gsMesh, so the output is
/// one file irrespective of the number of patches. Counterpart of
/// \ref writeSingleCompMesh for the single-file export path.
template<class T>
void writeMultiPatchCompMesh(const gsMultiPatch<T> & mp,
                             std::string const & fn,
                             unsigned resolution = 8,
                             unsigned precision = 5);

/// \brief Export the control net of a whole multipatch as one file.
///
/// As \ref writeMultiPatchCompMesh, but for the control nets.
template<class T>
void writeMultiPatchControlNet(const gsMultiPatch<T> & mp,
                               std::string const & fn,
                               unsigned precision = 5);

// Please document
template <class T>
void plot_errors(const gsMatrix<T> & orig,
                 const gsMatrix<T> & comp,
                 std::vector<T> const & errors,
                 std::string const & fn,
                 unsigned precision = 5);


#ifdef GISMO_WITH_PYBIND11

  /**
   * @brief Initializes the Python wrapper for the class: gsWriteParaview
   */
  void pybind11_init_gsWriteParaview(pybind11::module &m);

#endif // GISMO_WITH_PYBIND11


} // namespace gismo



#undef NS


#ifndef GISMO_BUILD_LIB
#include GISMO_HPP_HEADER(gsWriteParaview.hpp)
#endif
