/** @file gsWriteParaview.hpp

    @brief Provides implementation of functions writing Paraview files.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris
*/


#pragma once

#include <gsIO/gsParaviewCollection.h>
#include <gsIO/gsBase64.h>

#include <gsCore/gsGeometry.h>
#include <gsCore/gsGeometrySlice.h>
#include <gsCore/gsField.h>
#include <gsCore/gsDebug.h>

#include <gsCore/gsMultiPatch.h>

#include <gsMesh2/gsSurfMesh.h>

#include <gsModeling/gsTrimSurface.h>
#include <gsModeling/gsSolid.h>

#include <gsHSplines/gsHBoxContainer.h>

#include <type_traits>

namespace gismo
{

namespace pv_unstructured_detail
{
template <typename Scalar>
inline std::string vtkTypeName()
{
    if (std::is_same<Scalar, unsigned char>::value)
        return "UInt8";
    if (std::is_same<Scalar, char>::value || std::is_same<Scalar, signed char>::value)
        return "Int8";
    if (std::is_same<Scalar, unsigned short>::value)
        return "UInt16";
    if (std::is_same<Scalar, short>::value)
        return "Int16";
    if (std::is_same<Scalar, unsigned int>::value)
        return "UInt32";
    if (std::is_same<Scalar, int>::value)
        return "Int32";
    if (std::is_same<Scalar, unsigned long>::value)
        return sizeof(unsigned long) == 4 ? "UInt32" : "UInt64";
    if (std::is_same<Scalar, long>::value)
        return sizeof(long) == 4 ? "Int32" : "Int64";
    if (std::is_same<Scalar, unsigned long long>::value)
        return "UInt64";
    if (std::is_same<Scalar, long long>::value)
        return "Int64";
    if (std::is_same<Scalar, float>::value)
        return "Float32";
    if (std::is_same<Scalar, double>::value)
        return "Float64";

    GISMO_ERROR("Unsupported scalar type for VTK DataArray");
    return "";
}

template <class MatrixType>
inline void writeDataArray(std::ostream & stream,
                           const MatrixType & matrix,
                           const std::string & name,
                           unsigned precision,
                           bool export_base64)
{
    typedef typename MatrixType::Scalar Scalar;
    stream << "<DataArray type=\"" << vtkTypeName<Scalar>()
           << "\" format=\"" << (export_base64 ? "binary" : "ascii") << "\" ";
    if (!name.empty())
        stream << "Name=\"" << name << "\" ";
    if (matrix.rows() > 1)
        stream << "NumberOfComponents=\"" << matrix.rows() << "\" ";
    stream << ">\n";

    if (export_base64)
    {
        std::vector<Scalar> values;
        values.reserve(static_cast<std::size_t>(matrix.rows()) * static_cast<std::size_t>(matrix.cols()));
        for (index_t j = 0; j < matrix.cols(); ++j)
            for (index_t i = 0; i < matrix.rows(); ++i)
                values.push_back(matrix(i, j));

        std::vector<uint64_t> header(1, static_cast<uint64_t>(values.size() * sizeof(Scalar)));
        stream << Base64::Encode(header) << Base64::Encode(values) << "\n";
    }
    else
    {
        // char/unsigned char must be promoted to int, otherwise operator<<
        // writes them as characters (e.g. the raw byte 0x09) instead of
        // the decimal text VTK's ASCII parser expects.
        typedef typename std::conditional<
            std::is_same<Scalar, char>::value || std::is_same<Scalar, unsigned char>::value
                || std::is_same<Scalar, signed char>::value,
            int, Scalar>::type PrintScalar;

        stream.setf(std::ios::fixed);
        stream.precision(precision);
        for (index_t j = 0; j < matrix.cols(); ++j)
            for (index_t i = 0; i < matrix.rows(); ++i)
                stream << static_cast<PrintScalar>(matrix(i, j)) << " ";
        stream << "\n";
    }

    stream << "</DataArray>\n";
}

template <class MatrixType>
inline void writeUnstructuredGrid(std::ostream & file,
                                  const MatrixType & allPoints,
                                  const gsMatrix<index_t> & connectivity,
                                  const gsMatrix<index_t> & offsets,
                                  const gsMatrix<unsigned char> & types,
                                  const gsMatrix<index_t> & patchIds,
                                  bool export_base64,
                                  unsigned precision,
                                  bool blockColors)
{
    file << "<Points>\n";
    writeDataArray(file, allPoints, "", precision, export_base64);
    file << "</Points>\n";

    file << "<Cells>\n";
    writeDataArray(file, connectivity, "connectivity", precision, export_base64);
    writeDataArray(file, offsets, "offsets", precision, export_base64);
    writeDataArray(file, types, "types", precision, export_base64);
    file << "</Cells>\n";

    file << "<CellData Scalars=\"PatchID\">\n";
    writeDataArray(file, patchIds, "PatchID", precision, export_base64);
    if (blockColors)
    {
        // Cyclic color index, so that neighboring patches (blocks) get
        // distinct colors when the patch count exceeds the color table.
        gsMatrix<index_t> colors = patchIds;
        for (index_t i = 0; i != colors.cols(); ++i)
            colors(0, i) = colors(0, i) % 12;
        writeDataArray(file, colors, "BlockColor", precision, export_base64);
    }
    file << "</CellData>\n";
}
} // namespace pv_unstructured_detail

// Export a 3D parametric mesh
template<class T>
void writeSingleBasisMesh3D(const gsMesh<T> & sl,
                            std::string const & fn,
                            unsigned precision)
{
    const unsigned numVer = sl.numVertices();
    const unsigned numEl  = numVer / 8;
    std::string mfn(fn);
    mfn.append(".vtu");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"writeSingleBasisMesh3D: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<UnstructuredGrid>\n";

    // Number of vertices and number of cells
    file <<"<Piece NumberOfPoints=\""<< numVer <<"\" NumberOfCells=\""<<numEl<<"\">\n";

    // Coordinates of vertices
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (typename std::vector< gsVertex<T>* >::const_iterator it=sl.vertices().begin(); it!=sl.vertices().end(); ++it)
    {
        const gsVertex<T>& vertex = **it;
        file << vertex[0] << " " << vertex[1] << " " << vertex[2] << " \n";
    }
    file << "\n";
    file <<"</DataArray>\n";
    file <<"</Points>\n";

    // Point data
    file <<"<PointData Scalars=\"CellVolume\">\n";
    file <<"<DataArray type=\"Float32\" Name=\"CellVolume\" format=\"ascii\" NumberOfComponents=\"1\">\n";
    for (typename std::vector< gsVertex<T>* >::const_iterator it=sl.vertices().begin(); it!=sl.vertices().end(); ++it)
    {
        file << (*it)->data <<" ";
    }
    file << "\n";
    file <<"</DataArray>\n";
    file <<"</PointData>\n";

    // Cells
    file <<"<Cells>\n";

    // Connectivity
    file <<"<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (unsigned i = 0; i!= numVer;++i)
    {
        file << i << " ";
    }
    file << "\n";
    file <<"</DataArray>\n";

    // Offsets
    file << "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    for (unsigned i = 1; i<= numEl;++i)
    {
        file << 8*i << " ";
    }
    file << "\n";
    file << "</DataArray>\n";

    // Type
    file << "<DataArray type=\"Int32\" Name=\"types\" format=\"ascii\">\n";
    for (unsigned i = 1; i<= numEl;++i)
    {
        file << "11 ";
    }
    file << "\n";
    file << "</DataArray>\n";

    file <<"</Cells>\n";
    file << "</Piece>\n";
    file <<"</UnstructuredGrid>\n";
    file <<"</VTKFile>\n";
    file.close();

    //if( pvd ) // make a pvd file
    //    gsParaviewCollection<T>::make(fn, ".vtp");
}

// Export a 2D parametric mesh -- note: duplicates code from writeSingleBasisMesh3D,
//
template<class T>
void writeSingleBasisMesh2D(const gsMesh<T> & sl,
                            std::string const & fn,
                            unsigned precision)
{
    const unsigned numVer = sl.numVertices();
    const unsigned numEl  = numVer / 4; //(1<<dim)
    std::string mfn(fn);
    mfn.append(".vtu");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"writeSingleBasisMesh2D: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<UnstructuredGrid>\n";

    // Number of vertices and number of cells
    file <<"<Piece NumberOfPoints=\""<< numVer <<"\" NumberOfCells=\""<<numEl<<"\">\n";

    // Coordinates of vertices
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (typename std::vector< gsVertex<T>* >::const_iterator it=sl.vertices().begin(); it!=sl.vertices().end(); it+=4)
    {
        // order is important!
        const gsVertex<T>& vertex0 = **it;
        const gsVertex<T>& vertex1 = **(it+1);
        const gsVertex<T>& vertex3 = **(it+3);
        const gsVertex<T>& vertex2 = **(it+2);
        file << vertex0[0] << " " << vertex0[1] << " " << vertex0[2] << " \n";
        file << vertex1[0] << " " << vertex1[1] << " " << vertex1[2] << " \n";
        file << vertex3[0] << " " << vertex3[1] << " " << vertex3[2] << " \n";
        file << vertex2[0] << " " << vertex2[1] << " " << vertex2[2] << " \n";
    }
    file << "\n";
    file <<"</DataArray>\n";
    file <<"</Points>\n";

    // Point data
    file <<"<PointData Scalars=\"CellArea\">\n";
    file <<"<DataArray type=\"Float32\" Name=\"CellVolume\" format=\"ascii\" NumberOfComponents=\"1\">\n";
    for (typename std::vector< gsVertex<T>* >::const_iterator it=sl.vertices().begin(); it!=sl.vertices().end(); ++it)
    {
        file << (*it)->data <<" ";
    }
    file << "\n";
    file <<"</DataArray>\n";
    file <<"</PointData>\n";

    // Cells
    file <<"<Cells>\n";

    // Connectivity
    file <<"<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (unsigned i = 0; i!= numVer;++i)
    {
        file << i << " ";
    }
    file << "\n";
    file <<"</DataArray>\n";

    // Offsets
    file << "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    for (unsigned i = 1; i<= numEl;++i)
    {
        file << 4*i << " "; //step: (1<<dim)
    }
    file << "\n";
    file << "</DataArray>\n";

    // Type
    file << "<DataArray type=\"Int32\" Name=\"types\" format=\"ascii\">\n";
    for (unsigned i = 1; i<= numEl;++i)
    {
        file << "9 ";// 11: 3D, 9: 2D
    }
    file << "\n";
    file << "</DataArray>\n";

    file <<"</Cells>\n";
    file << "</Piece>\n";
    file <<"</UnstructuredGrid>\n";
    file <<"</VTKFile>\n";
    file.close();

    //if( pvd ) // make a pvd file
    //    gsParaviewCollection<T>::make(fn, ".vtp");
}


/// Export a parametric mesh
template<class T>
void writeSingleBasisMesh(const gsBasis<T> & basis,
                         std::string const & fn,
                         unsigned precision)
{
    gsMesh<T> msh(basis, 0);
    if ( basis.dim() == 3)
        writeSingleBasisMesh3D(msh,fn,precision);
    else if ( basis.dim() == 2)
        writeSingleBasisMesh2D(msh,fn,precision);
    else
        gsWriteParaview(msh, fn, false, precision);
}

/// Export a computational mesh
template<class T>
void writeSingleCompMesh(const gsBasis<T> & basis, const gsGeometry<T> & Geo,
                         std::string const & fn, unsigned resolution,
                         unsigned precision)
{
    gsMesh<T> msh(basis, resolution);
    Geo.evaluateMesh(msh);

    // if ( basis.dim() == 3)
    //     writeSingleBasisMesh3D(msh,fn);
    // else if ( basis.dim() == 2)
    //     writeSingleBasisMesh2D(msh,fn);
    // else
        gsWriteParaview(msh, fn, false, precision);
}

namespace pv_mesh_detail {

/// Appends \a src to \a target, shifting the vertex indices of the copied edges
/// by the number of vertices already in \a target. gsMesh::addVertex assigns
/// ids sequentially (gsMesh.hpp:134), so a source vertex's shifted index is its
/// id plus that offset. Both the computational mesh and the control net
/// populate only edges, never faces, so only vertices and edges are carried
/// over.
template<class T>
void appendMesh(gsMesh<T> & target, const gsMesh<T> & src)
{
    const int offset = static_cast<int>(target.numVertices());

    for (size_t i = 0; i != src.numVertices(); ++i)
    {
        const gsVertex<T> & v = src.vertex(i);
        target.addVertex(v[0], v[1], v[2]);
    }

    for (size_t i = 0; i != src.numEdges(); ++i)
        target.addEdge(offset + src.edge(i).source->getId(),
                       offset + src.edge(i).target->getId());
}

} // namespace pv_mesh_detail

template<class T>
void writeMultiPatchCompMesh(const gsMultiPatch<T> & mp, std::string const & fn,
                             unsigned resolution, unsigned precision)
{
    gsMesh<T> all;
    for (size_t p = 0; p != mp.nPatches(); ++p)
    {
        gsMesh<T> msh(mp.patch(p).basis(), resolution);
        mp.patch(p).evaluateMesh(msh);
        pv_mesh_detail::appendMesh(all, msh);
    }
    gsWriteParaview(all, fn, false, precision);
}

template<class T>
void writeMultiPatchControlNet(const gsMultiPatch<T> & mp, std::string const & fn,
                               unsigned precision)
{
    gsMesh<T> all;
    for (size_t p = 0; p != mp.nPatches(); ++p)
    {
        gsMesh<T> msh;
        mp.patch(p).controlNet(msh);
        pv_mesh_detail::appendMesh(all, msh);
    }
    gsWriteParaview(all, fn, false, precision);
}

/// Export a control net
template<class T>
void writeSingleControlNet(const gsGeometry<T> & Geo,
                           std::string const & fn,
                           unsigned precision)
{
    const int d = Geo.parDim();
    const unsigned n = Geo.geoDim();

    // We can only write control nets up to dimension 4.
    // For a 4D net, we need to fall back to an unstructured point cloud.
    if (n == 4)
    {
        gsDebug << "Fallling back to writing 4-dimensional control net as "
                   "point cloud.\n";
        const gsMatrix<T>& cp = Geo.coefs();
        gsWriteParaviewPoints<T>(cp.transpose(), fn, precision);
        return;
    }

    // A >4D net is not supported at all.
    if (n > 4)
    {
        gsWarn << "Skipping writing of control net of dimension " << n
               << ". Control nets are only supported up to dimension 4.";
        return;
    }

    // A <4D net works with the normal process.
    gsMesh<T> msh;
    Geo.controlNet(msh);
    if (n == 1)
    {
        gsMatrix<T> anch = Geo.basis().anchors();
        // Lift vertices at anchor positions
        for (size_t i = 0; i != msh.numVertices(); ++i)
        {
            msh.vertex(i)[d] = msh.vertex(i)[0];
            msh.vertex(i).topRows(d) = anch.col(i);
        }
    }

    gsWriteParaview(msh, fn, false, precision);
}

template<class T>
void gsWriteParaviewTPgrid(const gsMatrix<T> & eval_geo  ,
                           const gsMatrix<T> & eval_field,
                           const gsVector<index_t> & np,
                           std::string const & fn,
                           unsigned precision)
{
    const int n = eval_geo.rows();
    GISMO_ASSERT(eval_geo.cols()==eval_field.cols()
                 && static_cast<index_t>(np.prod())==eval_geo.cols(),
                 "Data do not match");

    std::string mfn(fn);
    mfn.append(".vts");
    std::ofstream file(mfn.c_str());
    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    index_t np1 = (np.size()>1 ? np(1)-1 : 0);
    index_t np2 = (np.size()>2 ? np(2)-1 : 0);
    index_t dd = eval_field.rows();

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
    file <<"<StructuredGrid WholeExtent=\"0 "<< np(0)-1<<" 0 "<< np1 <<" 0 "
         << np2 <<"\">\n";
    file <<"<Piece Extent=\"0 "<< np(0)-1<<" 0 "<<np1<<" 0 "
         << np2 <<"\">\n";
    file <<"<PointData "<< ( dd==1 ?"Scalars":(dd>3?"Tensors":"Vectors"))<<"=\"SolutionField\">\n";
    index_t ncomp = (dd!=1) ? math::max<index_t>(3,dd) : dd;
    file <<"<DataArray type=\"Float32\" Name=\"SolutionField\" format=\"ascii\" NumberOfComponents=\""<< ncomp <<"\">\n";
    if ( dd==1 )
        for ( index_t j=0; j<eval_field.cols(); ++j)
            file<< eval_field.at(j) <<" ";
    else
    {
        for ( index_t j=0; j<eval_field.cols(); ++j)
        {
            for ( index_t i=0; i!=dd; ++i)
                file<< eval_field(i,j) <<" ";
            for ( index_t i=dd; i<3; ++i)
                file<<"0 ";
        }
    }
    file <<"</DataArray>\n";
    file <<"</PointData>\n";
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\">\n";
    for ( index_t j=0; j<eval_geo.cols(); ++j)
    {
        for ( index_t i=0; i!=n; ++i)
            file<< eval_geo(i,j) <<" ";
        for ( index_t i=n; i<3; ++i)
            file<<"0 ";
    }
    file <<"</DataArray>\n";
    file <<"</Points>\n";
    file <<"</Piece>\n";
    file <<"</StructuredGrid>\n";
    file <<"</VTKFile>\n";

    file.close();
}

template<class T>
void writeSinglePatchField(const gsFunction<T> & geometry,
                           const gsFunction<T> & parField,
                           const bool isParam,
                           std::string const & fn, unsigned npts,
                           unsigned precision)
{
    const int n = geometry.targetDim();
    const int d = geometry.domainDim();

    gsMatrix<T> ab = geometry.support();
    gsVector<T> a = ab.col(0);
    gsVector<T> b = ab.col(1);

    gsVector<unsigned> np = uniformSampleCount(a, b, npts);
    gsMatrix<T> pts = gsPointGrid(a, b, np);

    gsMatrix<T> eval_geo = geometry.eval(pts);//pts
    gsMatrix<T>  eval_field = isParam ? parField.eval(pts) : parField.eval(eval_geo);

    if ( 3 - d > 0 )
    {
        np.conservativeResize(3);
        np.bottomRows(3-d).setOnes();
    }
    else if (d > 3)
    {
        gsWarn<< "Cannot plot 4D data.\n";
        return;
    }

    if ( 3 - n > 0 )
    {
        eval_geo.conservativeResize(3,eval_geo.cols() );
        eval_geo.bottomRows(3-n).setZero();
    }
    else if (n > 3)
    {
        gsWarn<< "Data is more than 3 dimensions.\n";
    }

   if ( eval_field.rows() == 2)
    {
        eval_field.conservativeResize(3,eval_geo.cols() );
        eval_field.bottomRows(1).setZero(); // 3-field.dim()
    }

    gsWriteParaviewTPgrid(eval_geo, eval_field, np.template cast<index_t>(), fn, precision);
}

/// Write a file containing a solution field over a single geometry
template<class T>
void writeSinglePatchField(const gsField<T> & field, int patchNr,
                           std::string const & fn, unsigned npts,
                           unsigned precision)
{
    writeSinglePatchField(field.patch(patchNr), field.function(patchNr), field.isParametric(), fn, npts, precision);
/*
    const int n = field.geoDim();
    const int d = field.parDim();

    gsMatrix<T> ab = field.patches().parameterRange(patchNr);
    gsVector<T> a = ab.col(0);
    gsVector<T> b = ab.col(1);

    gsVector<unsigned> np = uniformSampleCount(a, b, npts);
    gsMatrix<T> pts = gsPointGrid(a, b, np);

    gsMatrix<T> eval_geo = field.point ( pts, patchNr );//pts

    if ( 3 - d > 0 )
    {
        np.conservativeResize(3);
        np.bottomRows(3-d).setOnes();
    }
    else if (d > 3)
    {
        gsWarn<< "Cannot plot 4D data.\n";
        return;
    }

    if ( 3 - n > 0 )
    {
        eval_geo.conservativeResize(3,eval_geo.cols() );
        eval_geo.bottomRows(3-n).setZero();
    }
    else if (d > 3)
    {
        gsWarn<< "Cannot plot 4D data.\n";
        return;
    }

    gsMatrix<T>  eval_field = field.value ( pts, patchNr );//values
    GISMO_ASSERT( eval_field.rows() == field.dim(), "Error in field dimension");
    if ( eval_field.rows() > 1 )
    {
        eval_field.conservativeResize(3,eval_geo.cols() );
        eval_field.bottomRows( 3-field.dim() ).setZero();
    }

    std::string mfn(fn);
    mfn.append(".vts");
    std::ofstream file(mfn.c_str());
    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
    file <<"<StructuredGrid WholeExtent=\"0 "<< np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    file <<"<Piece Extent=\"0 "<< np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    file <<"<PointData "<< ( field.dim()==1 ?"Scalars":"Vectors")<<"=\"SolutionField\">\n";
    file <<"<DataArray type=\"Float32\" Name=\"SolutionField\" format=\"ascii\" NumberOfComponents=\""<< eval_field.rows() <<"\">\n";
    for ( index_t j=0; j<eval_field.cols(); ++j)
        for ( index_t i=0; i<eval_field.rows(); ++i)
            file<< eval_field(i,j) <<" ";
    file <<"</DataArray>\n";
    file <<"</PointData>\n";
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\""<<eval_geo.rows()<<"\">\n";
    for ( index_t j=0; j<eval_geo.cols(); ++j)
        for ( index_t i=0; i<eval_geo.rows(); ++i)
            file<< eval_geo(i,j) <<" ";
    file <<"</DataArray>\n";
    file <<"</Points>\n";
    file <<"</Piece>\n";
    file <<"</StructuredGrid>\n";
    file <<"</VTKFile>\n";

    file.close();
*/
}

/// Export a geometry represented by \a func
template<class T>
void writeSingleGeometry(gsFunction<T> const& func,
                         gsMatrix<T> const& supp,
                         std::string const & fn, unsigned npts,
                         unsigned precision)
{
    int n = func.targetDim();
    const int d = func.domainDim();

    gsVector<T> a = supp.col(0);
    gsVector<T> b = supp.col(1);
    gsVector<unsigned> np = uniformSampleCount(a,b, npts );
    gsMatrix<T> pts = gsPointGrid(a,b,np) ;

    gsMatrix<T>  eval_func = func.eval  ( pts ) ;//pts

    if ( 3 - d > 0 )
    {
        np.conservativeResize(3);
        np.bottomRows(3-d).setOnes();
    }

    if ( 3 - n > 0 )
    {
        eval_func.conservativeResize(3,eval_func.cols() );
        eval_func.bottomRows(3-n).setZero();

        if ( n == 1 )
        {
            if (d==3)
            {
                n = 4;
                eval_func.conservativeResize(4,eval_func.cols() );
            }

            //std::swap( eval_geo.row(d),  eval_geo.row(0) );
            eval_func.row(d) = eval_func.row(0);
            eval_func.topRows(d) = pts;
        }
    }

    std::string mfn(fn);
    mfn.append(".vts");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"writeSingleGeometry: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);
    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
    file <<"<StructuredGrid WholeExtent=\"0 "<<np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    file <<"<Piece Extent=\"0 "<< np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    // Add norm of the point as data
    // file <<"<PointData Scalars =\"PointNorm\">\n";
    // file <<"<DataArray type=\"Float32\" Name=\"PointNorm\" format=\"ascii\" NumberOfComponents=\""<< 1 <<"\">\n";
    // for ( index_t j=0; j<eval_geo.cols(); ++j)
    //     file<< eval_geo.col(j).norm() <<" ";
    // file <<"</DataArray>\n";
    // file <<"</PointData>\n";
    // end norm

    //---------
    if (n > 3)
    {
        //gsWarn<< "4th dimension as scalar data.\n";
        file <<"<PointData "<< "Scalars=\"Coordinate4\">\n";
        file <<"<DataArray type=\"Float32\" Name=\"Coordinate4\" format=\"ascii\" NumberOfComponents=\"1\">\n";
        for ( index_t j=0; j!=eval_func.cols(); ++j)
            file<< eval_func(3,j) <<" ";
        file <<"</DataArray>\n";
        file <<"</PointData>\n";
    }
    //---------

    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\">\n";
    for ( index_t j=0; j<eval_func.cols(); ++j)
        for ( index_t i=0; i!=3; ++i)
            file<< eval_func(i,j) <<" ";
    file <<"</DataArray>\n";
    file <<"</Points>\n";
    file <<"</Piece>\n";
    file <<"</StructuredGrid>\n";
    file <<"</VTKFile>\n";
    file.close();
}

/// Export a curve geometry represented by \a func
template<class T>
void writeSingleCurve(gsFunction<T> const& func,
                      gsMatrix<T> const& supp,
                      std::string const & fn, unsigned npts,
                      unsigned precision)
{
    const unsigned n = func.targetDim();
    const unsigned d = func.domainDim();
    GISMO_ASSERT( d == 1, "Not a curve");

    gsVector<T> a = supp.col(0);
    gsVector<T> b = supp.col(1);
    gsVector<unsigned> np = uniformSampleCount(a,b, npts );
    gsMatrix<T> pts = gsPointGrid(a,b,np) ;

    gsMatrix<T>  eval_func = func.eval  ( pts ) ;//pts

    np.conservativeResize(3);
    np.bottomRows(2).setOnes();

    if ( 3 - n > 0 )
    {
        eval_func.conservativeResize(3,eval_func.cols() );
        eval_func.bottomRows(3-n).setZero();

        if ( n == 1 )
        {
            //std::swap( eval_geo.row(d),  eval_geo.row(0) );
            eval_func.row(d) = eval_func.row(0);
            eval_func.topRows(d) = pts;
        }
    }

    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"writeSingleCurve: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);
    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";
    // Accounting
    file <<"<Piece NumberOfPoints=\""<< npts
         <<"\" NumberOfVerts=\"0\" NumberOfLines=\""<< npts-1
         <<"\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\""<<eval_func.rows()<<"\">\n";
    for ( index_t j=0; j<eval_func.cols(); ++j)
        for ( index_t i=0; i<eval_func.rows(); ++i)
            file<< eval_func(i,j) <<" ";
    file <<"\n</DataArray>\n";
    file <<"</Points>\n";
    // Lines
    file <<"<Lines>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<npts-1<<"\">\n";
    for (unsigned i=0; i< npts-1; ++i )
    {
        file << i << " " << i+1 << " ";
    }
    // offsets
    file <<"\n</DataArray>\n";
    unsigned offset(0);
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<npts-1<<"\">\n";
    for (unsigned i=0; i< npts-1; ++i )
    {
        offset +=2;
        file << offset << " ";
    }
    file <<"\n</DataArray>\n";
    file <<"</Lines>\n";
    // Closing
    file <<"</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();
}

template<class T>
void writeSingleCurve(const gsGeometry<T> & Geo, std::string const & fn, unsigned npts,
                      unsigned precision)
{
    gsMatrix<T> ab = Geo.parameterRange();
    writeSingleCurve( Geo, ab, fn, npts, precision);
}

template<class T>
void writeSingleGeometry(const gsGeometry<T> & Geo, std::string const & fn, unsigned npts,
                         unsigned precision)
{
    /*
      gsMesh<T> msh;
      Geo.toMesh(msh, npts);
      gsWriteParaview(msh, fn, false, precision);
      return;
    */
    gsMatrix<T> ab = Geo.parameterRange();
    writeSingleGeometry( Geo, ab, fn, npts, precision);
}

template<class T>
void writeSingleTrimSurface(const gsTrimSurface<T> & surf,
                            std::string const & fn,
                            unsigned npts,
                            unsigned precision)
{
    typename gsMesh<T>::uPtr msh = surf.toMesh(npts);
    gsWriteParaview( *msh, fn, false, precision);
}

/// Write a file containing a solution field over a geometry
template<class T>
void gsWriteParaview(const gsField<T> & field,
                     std::string const & fn,
                     unsigned npts, bool mesh,
                     const std::string pDelim, bool skipPvd,
                     unsigned precision)
{
    /*
    if (mesh && (!field.isParametrized()) )
    {
        gsWarn<< "Cannot plot mesh from non-parametric field.";
        mesh = false;
    }
    */

    const unsigned n = field.nPieces();
    typename gsParaviewCollection<T>::uPtr collection;
    if (!skipPvd) collection = memory::make_unique(new gsParaviewCollection<T>(fn));
    std::string fileName, fileName_nopath;

    for ( unsigned i=0; i < n; ++i )
    {
        const gsBasis<T> & dom = field.isParametrized() ?
            field.igaFunction(i).basis() : field.patch(i).basis();

        fileName = fn + pDelim + util::to_string(i);
        fileName_nopath = gsFileManager::getFilename(fileName);
        writeSinglePatchField( field, i, fileName, npts, precision );
        if (collection) collection->addPart(fileName_nopath + ".vts");
        if ( mesh )
        {
            fileName+= "_mesh";
            fileName_nopath = gsFileManager::getFilename(fileName);
            writeSingleCompMesh(dom, field.patch(i), fileName, 8, precision);

            if (collection) collection->addPart(fileName_nopath + ".vtp");
        }

    }
    if (collection) collection->save();
}

/// Write a file containing a solution field over a geometry
template<class T>
void gsWriteParaview(gsFunctionSet<T> const& geo,
                     gsFunctionSet<T> const& func,
                     std::string const & fn,
                     unsigned npts, const std::string pDelim, bool skipPvd,
                     unsigned precision)
{
    /*
    if (mesh && (!field.isParametrized()) )
    {
        gsWarn<< "Cannot plot mesh from non-parametric field.";
        mesh = false;
    }
    */

    GISMO_ASSERT(geo.nPieces()==func.nPieces(),"Function sets must have same number of pieces, but func has "<<func.nPieces()<<" and geo has "<<geo.nPieces());

    const unsigned n = geo.nPieces();
    typename gsParaviewCollection<T>::uPtr collection;
    if (!skipPvd) collection = memory::make_unique(new gsParaviewCollection<T>(fn));
    std::string fileName, fileName_nopath;

    for ( unsigned i=0; i < n; ++i )
    {
        fileName = fn + pDelim + util::to_string(i);
        fileName_nopath = gsFileManager::getFilename(fileName);
        writeSinglePatchField( geo.function(i), func.function(i), true, fileName, npts, precision );
        if (collection) collection->addPart(fileName_nopath + ".vts");
    }
    if (collection) collection->save();
}

/// Write a file containing a solution field over a geometry
template<class T>
void gsWriteParaview(gsMappedSpline<2,T> const& mspline,
                     std::string const & fn,
                     unsigned npts, bool skipPvd,
                     unsigned precision)
{
    typename gsParaviewCollection<T>::uPtr collection;
    if (!skipPvd) collection = memory::make_unique(new gsParaviewCollection<T>(fn));
    std::string fileName, fileName_nopath;
    for ( index_t p=0; p < mspline.nPieces(); ++p )
    {
        // Compute the geometry
        fileName = fn + "_" + util::to_string(p);
        fileName_nopath = gsFileManager::getFilename(fileName);
        writeSingleGeometry(mspline.piece(p),mspline.piece(p).support(),fileName,npts,precision);
        if (collection) collection->addPart(fileName_nopath + ".vts",-1,"",p);
    }
    if (collection) collection->save();
}

/// Write a file containing a solution field over a geometry
template<class T>
void gsWriteParaview(gsFunctionSet<T> const& geom,
                     gsMappedBasis<2,T>  const& mbasis,
                     std::string const & fn,
                     unsigned npts,
                     const bool fullsupport,
                     const std::vector<index_t> indices,
                     bool skipPvd,
                     unsigned precision)
{
    /*
        We loop over all global basis functions.
        For each global basis function, we find the patches on which it is active
        On the patches, we call evalSingle_into and construct a local Paraview file
        Then, the paraview file is combined as part in a collection.
    */
    GISMO_ASSERT(geom.nPieces()==mbasis.nPieces(),"Function sets must have same number of pieces, but the basis has "<<mbasis.nPieces()<<" and the geometry has "<<geom.nPieces());

    std::vector<index_t> plotIndices;
    if (indices.size()==0)
    {
        plotIndices.resize(mbasis.globalSize());
        std::generate(plotIndices.begin(), plotIndices.end(), [n = 0] () mutable { return n++; });
    }
    else
        plotIndices = indices;

    typename gsParaviewCollection<T>::uPtr collection;
    if (!skipPvd) collection = memory::make_unique(new gsParaviewCollection<T>(fn));
    std::string fileName, fileName_nopath;
    gsMatrix<T> eval_geo, eval_basis, pts, ab;
    gsVector<T> a, b;
    gsVector<unsigned> np;
    for ( index_t p=0; p < geom.nPieces(); ++p )
    {
        if (fullsupport)
        {
            // Compute the geometry
            ab = geom.piece(p).support();
            a = ab.col(0);
            b = ab.col(1);

            if (a.prod() == 0 && b.prod()==0)
                continue;

            np = uniformSampleCount(a, b, npts);
            pts = gsPointGrid(a, b, np);

            eval_geo = geom.piece(p).eval(pts);//pts
        }

        for (std::vector<index_t>::const_iterator i = plotIndices.begin(); i!=plotIndices.end(); i++)//, k++)
        {
            if (!fullsupport)
            {
                // Compute the geometry on the support of the basis function
                ab = mbasis.piece(p).support(*i);
                // ab = mbasis.piece(p).support();
                a = ab.col(0);
                b = ab.col(1);
                if (a.prod() == 0 && b.prod()==0)
                    continue;

                np = uniformSampleCount(a, b, npts);
                pts = gsPointGrid(a, b, np);

                eval_geo = geom.piece(p).eval(pts);//pts
            }

            fileName = fn + util::to_string(*i) + "_" + util::to_string(p);
            fileName_nopath = gsFileManager::getFilename(fileName);

            eval_basis = mbasis.piece(p).evalSingle(*i,pts);
            gsWriteParaviewTPgrid(eval_geo, eval_basis, np.template cast<index_t>(), fileName, precision);

            if (collection) collection->addPart(fileName_nopath + ".vts",*i,"",p);
        }
        // for (index_t k = 0; k < mbasis.globalSize(); k++)
        // {
        //     fileName = fn + util::to_string(k) + "_" + util::to_string(p);
        //     fileName_nopath = gsFileManager::getFilename(fileName);

        //     eval_basis = mbasis.piece(p).evalSingle(k,pts);
        //     gsWriteParaviewTPgrid(eval_geo, eval_basis, np.template cast<index_t>(), fileName);

        //     collection.addPart(fileName_nopath + ".vts",k,"",p);
        // }
    }
    if (collection) collection->save();
}

/// Export a Geometry without scalar information
template<class T>
void gsWriteParaview(const gsGeometry<T> & Geo, std::string const & fn,
                     unsigned npts, bool mesh, bool ctrlNet, bool skipPvd,
                     unsigned precision)
{
    const bool curve = ( Geo.domainDim() == 1 );

    typename gsParaviewCollection<T>::uPtr collection;
    if (!skipPvd) collection = memory::make_unique(new gsParaviewCollection<T>(fn));
    std::string fn_nopath = gsFileManager::getFilename(fn);
    if ( curve )
    {
        writeSingleCurve(Geo, fn, npts, precision);
        if (collection) collection->addPart(fn_nopath + ".vtp");
    }
    else
    {
        writeSingleGeometry(Geo, fn, npts, precision);
        if (collection) collection->addPart(fn_nopath + ".vts");
    }

    if ( mesh ) // Output the underlying mesh
    {
        const std::string fileName = fn + "_mesh";
        std::string fileName_nopath = gsFileManager::getFilename(fileName);

    	int ptsPerEdge;

    	// If not using default, compute the resolution from npts.
    	if(npts!=8)
    	{
    	    const T evalPtsPerElem = npts * (1.0 / Geo.basis().numElements());

    	    // The following complicated formula should ensure similar
    	    // resolution of the mesh edges and the surface. The
    	    // additional multiplication by deg - 1 ensures quadratic
    	    // elements to be approximated by at least two lines etc.
    	    ptsPerEdge = cast<T,int>(
                static_cast<T>(math::max(Geo.basis().maxDegree()-1, (short_t)1)) * math::pow(evalPtsPerElem, T(1.0)/static_cast<T>(Geo.domainDim())) );
    	}
    	else
    	{
    	    ptsPerEdge = npts;
    	}

        writeSingleCompMesh(Geo.basis(), Geo, fileName, ptsPerEdge, precision);
        if (collection) collection->addPart(fileName_nopath + ".vtp");
    }

    if ( ctrlNet ) // Output the control net
    {
        const std::string fileName = fn + "_cnet";
        std::string fileName_nopath = gsFileManager::getFilename(fileName);
        writeSingleControlNet(Geo, fileName, precision);
        if (collection) collection->addPart(fileName_nopath + ".vtp");
    }

    // Write out the collection file
    if (collection) collection->save();
}

// Export a multibasis mesh
template<class T>
void gsWriteParaview(const gsMultiBasis<T> & mb, const gsMultiPatch<T> & domain,
                     std::string const & fn, unsigned npts, unsigned precision)
{
    // GISMO_ASSERT sizes

    gsParaviewCollection<T> collection(fn);

    for (size_t i = 0; i != domain.nPatches(); ++i)
    {
        const std::string fileName = fn + util::to_string(i) + "_mesh";
        const std::string fileName_nopath = gsFileManager::getFilename(fileName);
        writeSingleCompMesh(mb[i], domain.patch(i), fileName, npts, precision);
        collection.addPart(fileName_nopath + ".vtp");
    }

    // Write out the collection file
    collection.save();
}

/// Export a Geometry without scalar information
template<class T>
void gsWriteParaview(const gsGeometrySlice<T> & Geo,
                     std::string const & fn,
                     unsigned npts, unsigned precision)
{
    const gsMatrix<T> supp = Geo.parameterRange();
    writeSingleGeometry(Geo, supp, fn, npts, precision);
    // Write out a pvd file
    gsParaviewCollection<T>::make(fn, ".vts"); // make also a pvd file
}


/// Export a multipatch Geometry without scalar information
template<class T>
void gsWriteParaview( std::vector<gsGeometry<T> *> const & Geo,
                      std::string const & fn,
                      unsigned npts, bool mesh, bool ctrlNet, const std::string pDelim,
                      unsigned precision)
{
    const size_t n = Geo.size();

    gsParaviewCollection<T> collection(fn);
    std::string fnBase, fnBase_nopath;

    for ( size_t i=0; i<n ; i++)
    {
        fnBase = fn + pDelim + util::to_string(i);
        fnBase_nopath = gsFileManager::getFilename(fnBase);

        if ( Geo.at(i)->domainDim() == 1 )
        {
            writeSingleCurve(*Geo[i], fnBase, npts, precision);
            collection.addPart(fnBase_nopath + ".vtp");
        }
        else
        {
            writeSingleGeometry( *Geo[i], fnBase, npts, precision ) ;
            collection.addPart(fnBase_nopath + ".vts");
        }

        if ( mesh )
        {
            const std::string fileName = fnBase + "_mesh";
            const std::string fileName_nopath = gsFileManager::getFilename(fileName);
            writeSingleCompMesh(Geo[i]->basis(), *Geo[i], fileName, 8, precision);
            collection.addPart(fileName_nopath + ".vtp");
        }

        if ( ctrlNet ) // Output the control net
        {
            const std::string fileName = fnBase + "_cnet";
            const std::string fileName_nopath = gsFileManager::getFilename(fileName);
            writeSingleControlNet(*Geo[i], fileName, precision);
            collection.addPart(fileName_nopath + ".vtp");
        }
    }
    collection.save();
}

/// Export a multipatch Geometry without scalar information using Bezier elements
template <class T>
void gsWriteParaviewBezier(const gsMultiPatch<T> & mPatch, std::string const & filename, bool ctrlNet)
{
    std::string fnBase;

    // Write file contents to the respective file
    std::ofstream file(filename + ".vtu");
    file << BezierVTK(mPatch);
    file.close();

    if ( ctrlNet ) // Output the control net
    {
        gsParaviewCollection<T> collection(filename);
        collection.addPart(gsFileManager::getFilename(filename) + ".vtu");
        for (size_t patch=0; patch<mPatch.nPatches();++patch)
        {
            const std::string fileName = filename + "_" + util::to_string(patch) + "_cnet";
            const std::string fileName_nopath = gsFileManager::getFilename(fileName);

            writeSingleControlNet(mPatch.patch(patch), fileName);
            collection.addPart(fileName_nopath + ".vtp");
        }
        collection.save();
    }
}

template<class T>
void gsWriteParaviewUnstructuredGrid(const gsMultiPatch<T> & mPatch,
                                     std::string const & fn,
                                     unsigned npts,
                                     bool export_base64,
                                     bool skipPvd,
                                     unsigned precision,
                                     bool blockColors)
{
    const index_t nPatches = static_cast<index_t>(mPatch.nPatches());
    GISMO_ASSERT(nPatches > 0, "Cannot export empty multipatch");

    std::ofstream file((fn + ".vtu").c_str());
    if ( !file.is_open() )
        gsWarn << "gsWriteParaviewUnstructuredGrid: Problem opening file \"" << fn << "\"" << std::endl;

    index_t totalPoints = 0;
    index_t totalCells = 0;
    index_t totalConnectivityEntries = 0;

    std::vector<gsMatrix<T> > patchPoints;
    std::vector<gsVector<unsigned> > patchNp;
    std::vector<index_t> patchPointCounts;

    gsMatrix<T> ab;
    gsVector<T> a, b;
    gsVector<unsigned> np;
    gsMatrix<T> pts, eval_geo;

    for (index_t p = 0; p < nPatches; ++p)
    {
        const gsGeometry<T>& geo = mPatch.patch(p);
        const int d = geo.domainDim();
        GISMO_ASSERT(d >= 1 && d <= 3, "Unstructured export supports only 1D/2D/3D patches");

        ab = geo.support();
        a = ab.col(0);
        b = ab.col(1);
        np = uniformSampleCount(a, b, npts);
        pts = gsPointGrid(a, b, np);
        eval_geo = geo.eval(pts);

        if (eval_geo.rows() < 3)
            eval_geo.conservativeResizeLike(gsMatrix<T>::Zero(3, eval_geo.cols()));

        index_t cellsInPatch = 1;
        for (int dim = 0; dim < d; ++dim)
            cellsInPatch *= (np[dim] - 1);

        const index_t vertsPerCell = (d == 1 ? 2 : (d == 2 ? 4 : 8));

        patchPoints.push_back(eval_geo);
        patchNp.push_back(np);
        patchPointCounts.push_back(eval_geo.cols());

        totalPoints += eval_geo.cols();
        totalCells += cellsInPatch;
        totalConnectivityEntries += cellsInPatch * vertsPerCell;
    }

    file << "<?xml version=\"1.0\"?>\n";
    file << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\"";
    if (export_base64)
        file << " byte_order=\"LittleEndian\" header_type=\"UInt64\"";
    file << ">\n";
    file << "<UnstructuredGrid>\n";
    file << "<Piece NumberOfPoints=\"" << totalPoints << "\" NumberOfCells=\"" << totalCells << "\">\n";

    gsMatrix<T> allPoints(3, totalPoints);
    gsMatrix<index_t> connectivity(1, totalConnectivityEntries);
    gsMatrix<index_t> offsets(1, totalCells);
    gsMatrix<unsigned char> types(1, totalCells);
    gsMatrix<index_t> patchIds(1, totalCells);

    index_t pointOffset = 0;
    index_t connOffset = 0;
    index_t cellOffset = 0;
    index_t runningOffsets = 0;

    for (index_t p = 0; p < nPatches; ++p)
    {
        const gsVector<unsigned>& _np = patchNp[p];
        const int d = mPatch.patch(p).domainDim();
        const index_t nPoints = patchPointCounts[p];
        const index_t vertsPerCell = (d == 1 ? 2 : (d == 2 ? 4 : 8));
        const unsigned char cellType = static_cast<unsigned char>(d == 1 ? 3 : (d == 2 ? 9 : 12));
        const index_t nu = static_cast<index_t>(_np[0]);
        const index_t nv = (_np.rows() > 1 ? static_cast<index_t>(_np[1]) : 1);
        const index_t nw = (_np.rows() > 2 ? static_cast<index_t>(_np[2]) : 1);

        allPoints.block(0, pointOffset, 3, nPoints) = patchPoints[p];

        if (d == 1)
        {
            for (index_t i = 0; i < nu - 1; ++i)
            {
                connectivity(0, connOffset++) = pointOffset + i;
                connectivity(0, connOffset++) = pointOffset + i + 1;
                runningOffsets += vertsPerCell;
                offsets(0, cellOffset) = runningOffsets;
                types(0, cellOffset) = cellType;
                patchIds(0, cellOffset) = p;
                ++cellOffset;
            }
        }
        else if (d == 2)
        {
            for (index_t j = 0; j < nv - 1; ++j)
            {
                for (index_t i = 0; i < nu - 1; ++i)
                {
                    const index_t i0 = pointOffset + i + j * nu;
                    const index_t i1 = i0 + 1;
                    const index_t i2 = i0 + nu + 1;
                    const index_t i3 = i0 + nu;

                    connectivity(0, connOffset++) = i0;
                    connectivity(0, connOffset++) = i1;
                    connectivity(0, connOffset++) = i2;
                    connectivity(0, connOffset++) = i3;
                    runningOffsets += vertsPerCell;
                    offsets(0, cellOffset) = runningOffsets;
                    types(0, cellOffset) = cellType;
                    patchIds(0, cellOffset) = p;
                    ++cellOffset;
                }
            }
        }
        else
        {
            for (index_t k = 0; k < nw - 1; ++k)
            {
                for (index_t j = 0; j < nv - 1; ++j)
                {
                    for (index_t i = 0; i < nu - 1; ++i)
                    {
                        const index_t i0 = pointOffset + i + j * nu + k * nu * nv;
                        const index_t i1 = i0 + 1;
                        const index_t i2 = i0 + nu + 1;
                        const index_t i3 = i0 + nu;
                        const index_t i4 = i0 + nu * nv;
                        const index_t i5 = i4 + 1;
                        const index_t i6 = i4 + nu + 1;
                        const index_t i7 = i4 + nu;

                        connectivity(0, connOffset++) = i0;
                        connectivity(0, connOffset++) = i1;
                        connectivity(0, connOffset++) = i2;
                        connectivity(0, connOffset++) = i3;
                        connectivity(0, connOffset++) = i4;
                        connectivity(0, connOffset++) = i5;
                        connectivity(0, connOffset++) = i6;
                        connectivity(0, connOffset++) = i7;
                        runningOffsets += vertsPerCell;
                        offsets(0, cellOffset) = runningOffsets;
                        types(0, cellOffset) = cellType;
                        patchIds(0, cellOffset) = p;
                        ++cellOffset;
                    }
                }
            }
        }

        pointOffset += nPoints;
    }

    pv_unstructured_detail::writeUnstructuredGrid(
        file, allPoints, connectivity, offsets, types, patchIds,
        export_base64, precision, blockColors);

    file << "</Piece>\n";
    file << "</UnstructuredGrid>\n";
    file << "</VTKFile>\n";
    file.close();

    if (!skipPvd)
        gsParaviewCollection<T>::make(fn, ".vtu");
}

template<class T>
void gsWriteParaviewUnstructuredGrid(const gsField<T> & field,
                                     std::string const & fn,
                                     unsigned npts,
                                     bool export_base64,
                                     bool skipPvd,
                                     unsigned precision,
                                     bool blockColors)
{
    const index_t nPieces = static_cast<index_t>(field.nPieces());
    GISMO_ASSERT(nPieces > 0, "Cannot export empty field");

    std::ofstream file((fn + ".vtu").c_str());
    if ( !file.is_open() )
        gsWarn << "gsWriteParaviewUnstructuredGrid: Problem opening file \"" << fn << "\"" << std::endl;

    index_t totalPoints = 0;
    index_t totalCells = 0;
    index_t totalConnectivityEntries = 0;

    std::vector<gsMatrix<T> > patchPoints;
    std::vector<gsMatrix<T> > patchFields;
    std::vector<gsVector<unsigned> > patchNp;
    std::vector<index_t> patchPointCounts;

    gsMatrix<T> pts, ab, eval_geo, eval_field;
    gsVector<T> a, b;
    gsVector<unsigned> np;

    for (index_t p = 0; p < nPieces; ++p)
    {
        const gsFunction<T>& geo = field.patch(p);
        const gsFunction<T>& func = field.function(p);
        const int d = geo.domainDim();
        GISMO_ASSERT(d >= 1 && d <= 3, "Unstructured export supports only 1D/2D/3D patches");

        ab = geo.support();
        a = ab.col(0);
        b = ab.col(1);
        np = uniformSampleCount(a, b, npts);
        pts = gsPointGrid(a, b, np);
        eval_geo = geo.eval(pts);
        eval_field = field.isParametric() ? func.eval(pts) : func.eval(eval_geo);

        if (eval_geo.rows() < 3)
            eval_geo.conservativeResizeLike(gsMatrix<T>::Zero(3, eval_geo.cols()));

        index_t cellsInPatch = 1;
        for (int dim = 0; dim < d; ++dim)
            cellsInPatch *= (np[dim] - 1);

        const index_t vertsPerCell = (d == 1 ? 2 : (d == 2 ? 4 : 8));

        patchPoints.push_back(eval_geo);
        patchFields.push_back(eval_field);
        patchNp.push_back(np);
        patchPointCounts.push_back(eval_geo.cols());

        totalPoints += eval_geo.cols();
        totalCells += cellsInPatch;
        totalConnectivityEntries += cellsInPatch * vertsPerCell;
    }

    const index_t fieldRows = patchFields.front().rows();
    const bool fieldIsVector = (fieldRows > 1 && fieldRows <= 3);
    const bool padVector = fieldIsVector && fieldRows < 3;
    const index_t fieldComponents = padVector ? 3 : fieldRows;

    gsMatrix<T> allPoints(3, totalPoints);
    gsMatrix<T> allField = gsMatrix<T>::Zero(fieldComponents, totalPoints);
    gsMatrix<index_t> connectivity(1, totalConnectivityEntries);
    gsMatrix<index_t> offsets(1, totalCells);
    gsMatrix<unsigned char> types(1, totalCells);
    gsMatrix<index_t> patchIds(1, totalCells);

    index_t pointOffset = 0;
    index_t connOffset = 0;
    index_t cellOffset = 0;
    index_t runningOffsets = 0;

    for (index_t p = 0; p < nPieces; ++p)
    {
        const gsVector<unsigned>& _np = patchNp[p];
        const int d = field.patch(p).domainDim();
        const index_t nPoints = patchPointCounts[p];
        const index_t vertsPerCell = (d == 1 ? 2 : (d == 2 ? 4 : 8));
        const unsigned char cellType = static_cast<unsigned char>(d == 1 ? 3 : (d == 2 ? 9 : 12));
        const index_t nu = static_cast<index_t>(_np[0]);
        const index_t nv = (_np.rows() > 1 ? static_cast<index_t>(_np[1]) : 1);
        const index_t nw = (_np.rows() > 2 ? static_cast<index_t>(_np[2]) : 1);

        allPoints.block(0, pointOffset, 3, nPoints) = patchPoints[p];
        allField.block(0, pointOffset, patchFields[p].rows(), nPoints) = patchFields[p];

        if (d == 1)
        {
            for (index_t i = 0; i < nu - 1; ++i)
            {
                connectivity(0, connOffset++) = pointOffset + i;
                connectivity(0, connOffset++) = pointOffset + i + 1;
                runningOffsets += vertsPerCell;
                offsets(0, cellOffset) = runningOffsets;
                types(0, cellOffset) = cellType;
                patchIds(0, cellOffset) = p;
                ++cellOffset;
            }
        }
        else if (d == 2)
        {
            for (index_t j = 0; j < nv - 1; ++j)
            {
                for (index_t i = 0; i < nu - 1; ++i)
                {
                    const index_t i0 = pointOffset + i + j * nu;
                    const index_t i1 = i0 + 1;
                    const index_t i2 = i0 + nu + 1;
                    const index_t i3 = i0 + nu;

                    connectivity(0, connOffset++) = i0;
                    connectivity(0, connOffset++) = i1;
                    connectivity(0, connOffset++) = i2;
                    connectivity(0, connOffset++) = i3;
                    runningOffsets += vertsPerCell;
                    offsets(0, cellOffset) = runningOffsets;
                    types(0, cellOffset) = cellType;
                    patchIds(0, cellOffset) = p;
                    ++cellOffset;
                }
            }
        }
        else
        {
            for (index_t k = 0; k < nw - 1; ++k)
            {
                for (index_t j = 0; j < nv - 1; ++j)
                {
                    for (index_t i = 0; i < nu - 1; ++i)
                    {
                        const index_t i0 = pointOffset + i + j * nu + k * nu * nv;
                        const index_t i1 = i0 + 1;
                        const index_t i2 = i0 + nu + 1;
                        const index_t i3 = i0 + nu;
                        const index_t i4 = i0 + nu * nv;
                        const index_t i5 = i4 + 1;
                        const index_t i6 = i4 + nu + 1;
                        const index_t i7 = i4 + nu;

                        connectivity(0, connOffset++) = i0;
                        connectivity(0, connOffset++) = i1;
                        connectivity(0, connOffset++) = i2;
                        connectivity(0, connOffset++) = i3;
                        connectivity(0, connOffset++) = i4;
                        connectivity(0, connOffset++) = i5;
                        connectivity(0, connOffset++) = i6;
                        connectivity(0, connOffset++) = i7;
                        runningOffsets += vertsPerCell;
                        offsets(0, cellOffset) = runningOffsets;
                        types(0, cellOffset) = cellType;
                        patchIds(0, cellOffset) = p;
                        ++cellOffset;
                    }
                }
            }
        }

        pointOffset += nPoints;
    }

    file << "<?xml version=\"1.0\"?>\n";
    file << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\"";
    if (export_base64)
        file << " byte_order=\"LittleEndian\" header_type=\"UInt64\"";
    file << ">\n";
    file << "<UnstructuredGrid>\n";
    file << "<Piece NumberOfPoints=\"" << totalPoints << "\" NumberOfCells=\"" << totalCells << "\">\n";

    if (fieldRows == 1)
        file << "<PointData Scalars=\"SolutionField\">\n";
    else if (fieldRows > 3)
        file << "<PointData Tensors=\"SolutionField\">\n";
    else
        file << "<PointData Vectors=\"SolutionField\">\n";
    pv_unstructured_detail::writeDataArray(file, allField, "SolutionField", precision, export_base64);
    file << "</PointData>\n";

    pv_unstructured_detail::writeUnstructuredGrid(
        file, allPoints, connectivity, offsets, types, patchIds,
        export_base64, precision, blockColors);

    file << "</Piece>\n";
    file << "</UnstructuredGrid>\n";
    file << "</VTKFile>\n";
    file.close();

    if (!skipPvd)
        gsParaviewCollection<T>::make(fn, ".vtu");
}

/// Export i-th Basis function
template<class T>
void gsWriteParaview_basisFnct(int i, gsBasis<T> const& basis, std::string const & fn, unsigned npts,
                               unsigned precision)
{
    // basis.support(i) --> returns a (tight) bounding box for the
    // supp. of i-th basis func.
    int d= basis.dim();
    int n= d+1;

    gsMatrix<T> ab = basis.support(i) ;
    gsVector<T> a = ab.col(0);
    gsVector<T> b = ab.col(1);
    gsVector<unsigned> np = uniformSampleCount(a,b, npts );
    gsMatrix<T> pts = gsPointGrid(a,b,np) ;

    gsMatrix<T>  eval_geo = basis.evalSingle ( i, pts ) ;
    if ( 3 - d > 0 )
    {
        np.conservativeResize(3);
        np.bottomRows(3-d).setOnes();
    }

    if ( 2 - d > 0 )
    {
        pts.conservativeResize(2,eval_geo.cols());
        pts.bottomRows(2-d).setZero();
    }

    if ( d > 2 )
    {
//        gsWarn<<"Info: The dimension is to big, projecting into first 2 coordinatess..\n";
        d=2;
        pts.conservativeResize(2,eval_geo.cols());
    }

    if ( 3 - n > 0 )
    {
        eval_geo.conservativeResize(3,eval_geo.cols() );
        eval_geo.bottomRows(3-n).setZero();
    }

    std::string mfn(fn);
    mfn.append(".vts");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"gsWriteParaview_basisFnct: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);
    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
    file <<"<StructuredGrid WholeExtent=\"0 "<<np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    file <<"<Piece Extent=\"0 "<< np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    // Scalar information
    file <<"<PointData "<< "Scalars"<<"=\"SolutionField\">\n";
    file <<"<DataArray type=\"Float32\" Name=\"SolutionField\" format=\"ascii\" NumberOfComponents=\""<<1<<"\">\n";
    for ( index_t j=0; j<eval_geo.cols(); ++j)
            file<< eval_geo(0,j) <<" ";
    file <<"</DataArray>\n";
    file <<"</PointData>\n";
    //
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\""<<3<<"\">\n";
    for ( index_t j=0; j<eval_geo.cols(); ++j)
    {
        for ( int l=0; l!=d; ++l)
            file<< pts(l,j) <<" ";
        file<< eval_geo(0,j) <<" ";
         for ( index_t l=d; l!=pts.rows(); ++l)
             file<< pts(l,j) <<" ";
    }
    file <<"</DataArray>\n";
    file <<"</Points>\n";
    file <<"</Piece>\n";
    file <<"</StructuredGrid>\n";
    file <<"</VTKFile>\n";
    file.close();
}

// Export a functionSet mesh
template<class T>
void gsWriteParaview(gsFunctionSet<T> const& func, std::string const & fn, unsigned npts,
                     unsigned precision)
{
    // GISMO_ASSERT sizes

    gsParaviewCollection<T> collection(fn);

    for (index_t i = 0; i != func.size(); ++i)
    {
        const std::string fileName = fn + util::to_string(i);
        const std::string fileName_nopath = gsFileManager::getFilename(fileName);
        gsWriteParaview(func.function(i), func.function(i).support(), fileName, npts, false, precision);
        collection.addPart(fileName_nopath + ".vts");
    }

    // Write out the collection file
    collection.save();
}

/// Export a function
template<class T>
void gsWriteParaview(gsFunction<T> const& func, gsMatrix<T> const& supp, std::string const & fn, unsigned npts, bool graph,
                     unsigned precision)
{
    int d = func.domainDim(); // tested for d==2

    gsVector<T> a = supp.col(0);
    gsVector<T> b = supp.col(1);
    gsVector<unsigned> np = uniformSampleCount(a,b, npts );
    gsMatrix<T> pts = gsPointGrid(a,b,np);

    gsMatrix<T> ev;
    func.eval_into(pts, ev);

    if ( 3 - d > 0 )
    {
        np.conservativeResize(3);
        np.bottomRows(3-d).setOnes();
    }

    std::string mfn(fn);
    mfn.append(".vts");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"gsWriteParaview: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);
    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
    file <<"<StructuredGrid WholeExtent=\"0 "<<np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    file <<"<Piece Extent=\"0 "<< np(0)-1<<" 0 "<<np(1)-1<<" 0 "<<np(2)-1<<"\">\n";
    // Scalar information (Not really used)
    file <<"<PointData "<< "Scalars"<<"=\"SolutionField\">\n";
    file <<"<DataArray type=\"Float32\" Name=\"SolutionField\" format=\"ascii\" NumberOfComponents=\""<< 1 <<"\">\n";
    for ( index_t j=0; j<ev.cols(); ++j)
            file<< ev(0,j) <<" ";
    file <<"</DataArray>\n";
    file <<"</PointData>\n";
    //
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\""<<3<<"\">\n";
    if (graph && d < 3)
    {
        // Graph (x, f(x)) or (x, y, f(x,y)), padded to 3 components
        for ( index_t j=0; j<ev.cols(); ++j)
        {
            for ( int i=0; i< d; ++i)
                file<< pts(i,j) <<" ";
            file<< ev(0,j) <<" ";
            for ( int i=d+1; i<3; ++i)
                file<<"0 ";
        }
    }
    else if (graph)
    {
        // The graph of a function on a 3D domain would need 4 components:
        // write the sampling grid itself; the values are in SolutionField
        for ( index_t j=0; j<ev.cols(); ++j)
            for ( int i=0; i<3; ++i)
                file<< pts(i,j) <<" ";
    }
    else
    {
        for ( index_t j=0; j<ev.cols(); ++j)
        {
            for ( index_t i=0; i!=ev.rows(); ++i)
                file<< ev(i,j) <<" ";
            for ( index_t i=ev.rows(); i<3; ++i)
                file<<"0 ";
        }
    }
    file <<"</DataArray>\n";
    file <<"</Points>\n";
    file <<"</Piece>\n";
    file <<"</StructuredGrid>\n";
    file <<"</VTKFile>\n";
    file.close();
}


/// Export Basis functions
template<class T>
void gsWriteParaview(gsBasis<T> const& basis, std::string const & fn,
                     unsigned npts, bool mesh, unsigned precision)
{
    const index_t n = basis.size();
    gsParaviewCollection<T> collection(fn);

    for ( index_t i=0; i< n; i++)
    {
        std::string fileName = fn + util::to_string(i);
        std::string fileName_nopath = gsFileManager::getFilename(fileName);
        gsWriteParaview_basisFnct<T>(i, basis, fileName, npts, precision ) ;
        collection.addPart(fileName_nopath + ".vts");
    }

    if ( mesh )
    {
        std::string fileName = fn + "_mesh";
        std::string fileName_nopath = gsFileManager::getFilename(fileName);
        writeSingleBasisMesh(basis, fileName, precision);
        //collection.addPart(fileName, ".vtp");
        collection.addPart(fileName_nopath + ".vtu");
    }

    collection.save();
}

/// Export Basis functions
template<class T>
void gsWriteParaview(gsBasis<T> const& basis,
                     const std::vector<index_t> & indices,
                     std::string const & fn,
                     unsigned npts, bool mesh, unsigned precision)
{
    gsParaviewCollection<T> collection(fn);

    for (typename std::vector<index_t>::const_iterator idx = indices.cbegin();
                                                       idx != indices.cend();
                                                       idx++)
    {
        std::string fileName = fn + util::to_string(*idx);
        std::string fileName_nopath = gsFileManager::getFilename(fileName);
        gsWriteParaview_basisFnct<T>(*idx, basis, fileName, npts, precision ) ;
        collection.addPart(fileName_nopath + ".vts");
    }

    if ( mesh )
    {
        std::string fileName = fn + "_mesh";
        std::string fileName_nopath = gsFileManager::getFilename(fileName);
        writeSingleBasisMesh(basis, fileName, precision);
        //collection.addPart(fileName, ".vtp");
        collection.addPart(fileName_nopath + ".vtu");
    }

    collection.save();
}

/// Writes a single \ref gsHBox \a box to a file with name \a fn
template<class T>
void writeSingleBox(const gsMatrix<T> & box, std::string const & fn, T value,
                    unsigned precision)
{
    gsMatrix<T> points;
    gsVector<unsigned> np(box.rows());
    np.setConstant(2);
    points = gsPointGrid<T>(box.col(0),box.col(1),np);
    // The following is needed since gsPointGrid uses gsVector<unsigned> and gsWriteParaviewTPgrid uses gsVector<index_t>...
    gsVector<index_t> np2(box.rows());
    np2.setConstant(2);


    gsMatrix<T> values(1,np.prod());
    values.setConstant(value);
    gsWriteParaviewTPgrid(points,values,np2,fn,precision);
}

/// Writes \a boxes to a file with name \a fn
template<class T>
void gsWriteParaview(const gsMatrix<T> & boxes, std::string const & fn, const std::vector<T> & values,
                     unsigned precision)
{
    GISMO_ASSERT(boxes.cols()/2==(index_t)values.size() || values.size()==0,
        "Values should have size 0 or equal to the number of boxes (i.e., boxes.cols()/2 = " +
        std::to_string(boxes.cols()/2) + "), but got values.size() = " +
        std::to_string(values.size()));

    const short_t d = boxes.rows();
    gsMesh<T> mesh; // only needs vertices
    gsMatrix<> tmpbox;
    gsVector<unsigned> np(d);
    np.setConstant(2);
    gsMatrix<T> corners;
    for (index_t k=0; k!=boxes.cols()/2; k++)
    {
        tmpbox = boxes.middleCols(2*k,2);
        corners = gsPointGrid<T>(tmpbox.col(0),tmpbox.col(1),np);
        for (index_t i=0; i!=corners.cols(); i++)
        {
            typename gsMesh<T>::VertexHandle vertex = mesh.addVertex(corners.col(i));
            if (values.size()!=0)
                vertex->data = values[k];
        }
    }

    if ( boxes.rows() == 3)
        writeSingleBasisMesh3D(mesh,fn,precision);
    else if ( boxes.rows() == 2)
        writeSingleBasisMesh2D(mesh,fn,precision);
    else
        gsWriteParaview(mesh, fn, false, precision);
}

template<class T>
void gsWriteParaview(const gsMatrix<T> & boxes, std::string const & fn, const gsVector<T> & values,
                     unsigned precision)
{
    std::vector<T> v(values.data(), values.data() + values.size());
    gsWriteParaview(boxes,fn,v,precision);
}

template<class T>
void gsWriteParaview(const gsMatrix<T> & boxes, std::string const & fn, const T value,
                     unsigned precision)
{
    std::vector<T> v(boxes.cols()/2,value);
    gsWriteParaview(boxes,fn,v,precision);
}

/// Writes a single \ref gsHBox \a box to a file with name \a fn
template<short_t d, class T>
void writeSingleHBox(const gsHBox<d,T> & box, std::string const & fn,
                     unsigned precision)
{
    box.computeCoordinates();
    gsVector<index_t,d> np;
    np.setConstant(2);
    gsGridIterator<T,CUBE,d> grid(box.getCoordinates(),np);
    gsMatrix<T> points = grid.toMatrix();
    gsMatrix<T> values(3,points.cols());
    values.row(0).setConstant(box.level());
    values.row(1).setConstant(box.error());
    values.row(2).setConstant(box.projectedErrorRef());
    gsWriteParaviewTPgrid(points,values,np,fn,precision);
}

/// Writes a single \ref gsHBox \a box to a file with name \a fn
template<short_t d, class T>
void gsWriteParaview(const gsHBox<d,T> & box, std::string const & fn, short_t mode)
{
    box.computeCoordinates();
    switch (mode)
    {
        case 1:
            gsWriteParaview(box.getCoordinates(), fn, box.error());
            break;
        case 2:
            gsWriteParaview(box.getCoordinates(), fn, box.projectedErrorRef());
            break;
        default:
            gsWriteParaview(box.getCoordinates(), fn, (T)box.level());
            break;
    }
}

template<short_t d, class T>
void gsWriteParaview(const gsHBoxContainer<d,T> & boxes, std::string const & fn, short_t mode)
{
    gsMatrix<T> boxCoords(d,boxes.totalSize()*2);
    gsVector<T> boxValues(boxes.totalSize());
    boxCoords.setZero();
    index_t i=0;
    std::string fileName;
    for (typename gsHBoxContainer<d,T>::cHIterator Hit = boxes.cbegin(); Hit!=boxes.cend(); Hit++)
        for (typename gsHBoxContainer<d,T>::cIterator Cit = Hit->cbegin(); Cit!=Hit->cend(); Cit++, i++)
        {
            Cit->computeCoordinates();
            boxCoords.middleCols(i*2,2) = Cit->getCoordinates();
            switch (mode)
            {
                case 1:
                    boxValues(i) = Cit->error();
                    break;
                case 2:
                    boxValues(i) = Cit->projectedErrorRef();
                    break;
                default:
                    boxValues(i) = Cit->level();
                    break;
            }
        }
    gsWriteParaview(boxCoords, fn, boxValues);
}

/// Export basis functions
template<class T>
void gsWriteParaview(gsMultiPatch<T> const& mp, gsMultiBasis<T> const& mb,
                     std::string const & fn, unsigned npts, bool skipPvd,
                     unsigned precision)
{
    GISMO_ENSURE(mp.nPatches()==mb.nBases(),"Number of bases and patches do not correspond");

    typename gsParaviewCollection<T>::uPtr collection;
    if (!skipPvd) collection = memory::make_unique(new gsParaviewCollection<T>(fn));

    gsMatrix<T> eval_geo, eval_basis, pts, ab;
    gsVector<T> a, b;

    index_t k=0;
    for (size_t p=0; p!=mp.nPatches(); p++)
        for ( index_t i=0; i< mb.basis(p).size(); i++, k++)
        {
            // Compute the geometry on the support of the basis function
            ab = mb.basis(p).support(i);
            a = ab.col(0);
            b = ab.col(1);

            gsVector<unsigned> np = uniformSampleCount(a, b, npts);
            pts = gsPointGrid(a, b, np);

            eval_geo = mp.patch(p).eval(pts);//pts

            std::string fileName = fn + "_" + util::to_string(k);
            std::string fileName_nopath = gsFileManager::getFilename(fileName);

            eval_basis = mb.basis(p).evalSingle(i,pts);
            gsWriteParaviewTPgrid(eval_geo, eval_basis, np.template cast<index_t>(), fileName, precision);
            // gsWriteParaview_basisFnct<T>(i, basis, fileName, npts ) ;
            // collection.addPart(fileName_nopath + ".vts",-1,"",k);
            if (collection) collection->addPart(fileName_nopath + ".vts",k);
        }
    if (collection) collection->save();
}

/// Export Point set to Paraview
template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& X, gsMatrix<T> const& Y, std::string const & fn,
                           unsigned precision)
{
    GISMO_ASSERT( X.cols() == Y.cols(), "X and Y must have the same number of columns!" );
    GISMO_ASSERT( X.rows() == 1 && Y.rows() == 1, "X and Y must have only one row!" );
    index_t np = X.cols();

    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"gsWriteParaviewPoints: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);
    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";
    file <<"<Piece NumberOfPoints=\""<<np<<"\" NumberOfVerts=\"1\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";
    file <<"<PointData>\n";
    file <<"</PointData>\n";
    file <<"<CellData>\n";
    file <<"</CellData>\n";
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\" RangeMin=\""<<X.minCoeff()<<"\" RangeMax=\""<<X.maxCoeff()<<"\">\n";
    for (index_t i=0; i< np; ++i )
        file << X(0,i) <<" "<<Y(0,i)<<" "<< 0.0 <<"\n";
    file <<"\n</DataArray>\n";
    file <<"</Points>\n";
    file <<"<Verts>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\""<<0<<"\" RangeMax=\""<<np-1<<"\">\n";
    for (index_t i=0; i< np; ++i )
        file << i<<" ";
    file <<"\n</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n"<<np<<"\n";
    file <<"</DataArray>\n";
    file <<"</Verts>\n";
    file <<"<Lines>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Lines>\n";
    file <<"<Strips>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Strips>\n";
    file <<"<Polys>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Polys>\n";
    file <<"</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();

    gsParaviewCollection<T>::make(fn, ".vtp"); // make also a pvd file
}

template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& X,
                           gsMatrix<T> const& Y,
                           gsMatrix<T> const& Z,
                           std::string const & fn,
                           unsigned precision)
{
    GISMO_ASSERT(X.cols() == Y.cols() && X.cols() == Z.cols(),
                 "X, Y and Z must have the same size of columns!");
    GISMO_ASSERT(X.rows() == 1 && Y.rows() == 1 && Z.cols(),
                 "X, Y and Z must be row matrices!");
    index_t np = X.cols();

    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());

    if (!file.is_open())
    {
        gsWarn << "Problem opening " << fn << " Aborting..." << std::endl;
        return;
    }

    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";
    file <<"<Piece NumberOfPoints=\""<<np<<"\" NumberOfVerts=\"1\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";
    file <<"<PointData>\n"; //empty
    file <<"</PointData>\n";
    file <<"<CellData>\n";
    file <<"</CellData>\n";
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\" RangeMin=\""<<X.minCoeff()<<"\" RangeMax=\""<<X.maxCoeff()<<"\">\n";

    for (index_t i = 0; i < np; ++i)
    {
        file << X(0, i) << " " << Y(0, i) << " " << Z(0, i) << "\n";
    }

    file <<"\n</DataArray>\n";
    file <<"</Points>\n";
    file <<"<Verts>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\""<<0<<"\" RangeMax=\""<<np-1<<"\">\n";

    for (index_t i=0; i< np; ++i )
    {
        file << i << " ";
    }

    file <<"\n</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n"<<np<<"\n";
    file <<"</DataArray>\n";
    file <<"</Verts>\n";
    file <<"<Lines>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Lines>\n";
    file <<"<Strips>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Strips>\n";
    file <<"<Polys>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Polys>\n";
    file <<"</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();

    gsParaviewCollection<T>::make(fn, ".vtp"); // make also a pvd file
}

template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& X,
                           gsMatrix<T> const& Y,
                           gsMatrix<T> const& Z,
                           gsMatrix<T> const& V,
                           std::string const & fn,
                           unsigned precision)
{
    GISMO_ASSERT(X.cols() == Y.cols() && X.cols() == Z.cols(),
                 "X, Y and Z must have the same size of columns!");
    GISMO_ASSERT(X.rows() == 1 && Y.rows() == 1 && Z.cols(),
                 "X, Y and Z must be row matrices!");
    index_t np = X.cols();

    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());

    if (!file.is_open())
    {
        gsWarn << "Problem opening " << fn << " Aborting..." << std::endl;
        return;
    }

    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";
    file <<"<Piece NumberOfPoints=\""<<np<<"\" NumberOfVerts=\"1\" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";
    //---------
    file <<"<PointData "<< "Scalars=\"PointInfo\">\n";
    file <<"<DataArray type=\"Float32\" Name=\"PointInfo\" format=\"ascii\" NumberOfComponents=\"1\">\n";
    for ( index_t j=0; j<np; ++j)
        file<< V(0,j) <<" ";
    file <<"</DataArray>\n";
    file <<"</PointData>\n";
    //---------
    file <<"<CellData>\n";
    file <<"</CellData>\n";
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\" RangeMin=\""<<X.minCoeff()<<"\" RangeMax=\""<<X.maxCoeff()<<"\">\n";

    for (index_t i = 0; i < np; ++i)
    {
        file << X(0, i) << " " << Y(0, i) << " " << Z(0, i) << "\n";
    }

    file <<"\n</DataArray>\n";
    file <<"</Points>\n";
    file <<"<Verts>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\""<<0<<"\" RangeMax=\""<<np-1<<"\">\n";

    for (index_t i=0; i< np; ++i )
    {
        file << i << " ";
    }

    file <<"\n</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n"<<np<<"\n";
    file <<"</DataArray>\n";
    file <<"</Verts>\n";
    file <<"<Lines>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Lines>\n";
    file <<"<Strips>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Strips>\n";
    file <<"<Polys>\n";
    file <<"<DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\" RangeMin=\"0\" RangeMax=\""<<np-1<<"\">\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\" RangeMin=\""<<np<<"\" RangeMax=\""<<np<<"\">\n";
    file <<"</DataArray>\n";
    file <<"</Polys>\n";
    file <<"</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();

    gsParaviewCollection<T>::make(fn, ".vtp"); // make also a pvd file
}

template<class T>
void gsWriteParaviewPoints(gsMatrix<T> const& points, std::string const & fn,
                           unsigned precision)
{
    const index_t rows = points.rows();
    switch (rows)
    {
    case 1:
        gsWriteParaviewPoints<T>(points.row(0), gsMatrix<T>::Zero(1, points.cols()), fn, precision);
        break;
    case 2:
        gsWriteParaviewPoints<T>(points.row(0), points.row(1), fn, precision);
        break;
    case 3:
        gsWriteParaviewPoints<T>(points.row(0), points.row(1), points.row(2), fn, precision);
        break;
    case 4:
        gsWriteParaviewPoints<T>(points.row(0), points.row(1), points.row(2), points.row(3), fn, precision);
        break;
    default:
        GISMO_ERROR("Point plotting is implemented just for 2D, 3D and 4D (rows== 1, 2, 3 or 4).");
    }
}

// Depicting edge graph of each volume of one gsSolid with a segmenting loop
// INPUTS:
// \param eloop: a vector of ID numbers of vertices, often for representing a segmenting loop
template <class T>
void gsWriteParaview(gsSolid<T> const& sl, std::string const & fn, unsigned numPoints_for_eachCurve, int vol_Num,
                     T edgeThick, gsVector3d<T> const & translate, int color_convex,
                     int color_nonconvex, int color_eloop, std::vector<unsigned> const & eloop,
                     unsigned precision)
{
    // options
    int color=color_convex;

    gsSolidHalfFace<T>* face;
    int numOfCurves;
    int numOfPoints = numPoints_for_eachCurve;

    T faceThick = edgeThick;
//    T camera1 = 1;
//    T camera2 = 1;
//    T camera3 = 1;

    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"gsWriteParaview: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);
    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";


    // collect HEs representing the edge loop
    numOfCurves = eloop.size();
    gsSolidHalfEdge<T>* he;
    std::vector< typename gsSolid<T>::gsSolidHalfEdgeHandle > heSet;
    typename gsSolid<T>::gsSolidHeVertexHandle source,target;
    if (eloop.size()>0){
    for (int iedge=0; iedge!= numOfCurves; iedge++)
    {
        source = sl.vertex[eloop[iedge]];
        target = sl.vertex[eloop[(iedge+1)%numOfCurves]];
        he = source->getHalfEdge(target);
        heSet.push_back(he);
        face = he->face;
    }}


    //gsDebug<<"\n ------------------------------------- number of hafl faces: "<< sl.nHalfFaces();
    for (int iface=0;iface!= sl.nHalfFaces();iface++)
    {
        face = sl.getHalfFaceFromID(iface);
        //gsDebug<<"\n ------------------------------------- vol of face:"<< face->vol->getId()<< " :for face: "<< iface <<"\n";
        //gsDebug << std::flush;
        if (face->vol->getId()==vol_Num)
        {
            numOfCurves=face->nCurvesOfOneLoop(0);
            //gsDebug<<"\n -----------INSIDE-------------------- vol of face:"<< face->vol->getId()<< " :for face: "<< iface <<"\n";

            for (int iedge=0; iedge!= numOfCurves; iedge++)
            {
                he = face->getHalfEdgeFromBoundaryOrder(iedge);
                // search if he is in heSet
                bool isMember(false);
                for (size_t iheSet=0;iheSet<heSet.size();iheSet++)
                {
                    if ( he->isEquiv(heSet.at(iheSet))==true || he->mate->isEquiv(heSet.at(iheSet))==true)
                    {isMember=true;
                        break;}
                }
                gsMatrix<T> curvePoints = face->surf->sampleBoundaryCurve(iedge, numPoints_for_eachCurve);
                GISMO_ASSERT( iedge != 0 || numOfPoints == curvePoints.cols(), "Inconsistent number of points!" );
                color=color_convex;
                if (isMember==true) color=color_eloop;
                if (face->getHalfEdgeFromBoundaryOrder(iedge)->is_convex==false){color = color_nonconvex;}
                /// Number of vertices and number of faces
                file <<"<Piece NumberOfPoints=\""<< 2*numOfPoints <<"\" NumberOfVerts=\"0\" NumberOfLines=\""<< 0
                    <<"\" NumberOfStrips=\"0\" NumberOfPolys=\""<< numOfPoints-1 << "\">\n";

                /// Coordinates of vertices
                file <<"<Points>\n";
                file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
                // translate the volume towards the *translate* vector
                for (index_t iCol = 0;iCol!=curvePoints.cols();iCol++)
                {
                    file << curvePoints(0,iCol) + translate(0) << " " << curvePoints(1,iCol) + translate(1) << " " << curvePoints(2,iCol) + translate(2) << " \n";
                    // translate the vertex about along the vector (faceThick,0,0)
                    file << curvePoints(0,iCol) + faceThick + translate(0) << " " << curvePoints(1,iCol) + faceThick + translate(1)
                         << " " << curvePoints(2,iCol) +faceThick + translate(2) << " \n";
                };
                file << "\n";
                file <<"</DataArray>\n";
                file <<"</Points>\n";

                /// Scalar field attached to each degenerate face on the "edge"
                file << "<CellData Scalars=\"cell_scalars\">\n";
                file << "<DataArray type=\"Int32\" Name=\"cell_scalars\" format=\"ascii\">\n";
                /// limit: for now, assign all scalars to 0
                for (index_t iCol = 0;iCol!=curvePoints.cols()-1;iCol++)
                {
                    file << color << " ";
                }
                file << "\n";
                file << "</DataArray>\n";
                file << "</CellData>\n";

                /// Which vertices belong to which faces
                file << "<Polys>\n";
                file << "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
                for (index_t iCol = 0;iCol<=curvePoints.cols()-2;iCol++)
                {
                    //file << iCol << " " << iCol+1 << " "<< iCol+1 << " " << iCol << " ";
                    file << 2*iCol << " " << 2*iCol+1 << " "<< 2*iCol+3 << " " << 2*iCol+2 << " ";
                }
                //file << curvePoints.cols()-1 << " " << 0 << " "<< 0 << " "<< curvePoints.cols()-1 << " ";
                file << "\n";
                file << "</DataArray>\n";
                file << "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
                unsigned offsets(0);
                for (index_t iCol = 0;iCol!=curvePoints.cols()-1;iCol++)
                {
                    offsets +=4;
                    file << offsets << " ";
                }
                file << "\n";
                file << "</DataArray>\n";
                file << "</Polys>\n";

                file << "</Piece>\n";

                /// Space between edges
                file << "\n";
                file << "\n";
            }
        }
    }

    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();

    gsParaviewCollection<T>::make(fn, ".vtp"); // make also a pvd file
}

template <class T>
void gsWriteParaviewSolid(gsSolid<T> const& sl,
                          std::string const & fn,
                          unsigned numSamples,
                          unsigned precision)
{
    const size_t n = sl.numHalfFaces;
    gsParaviewCollection<T> collection(fn);

    // for( typename gsSolid<T>::const_face_iterator it = sl.begin();
    //      it != sl.end(); ++it)

    for ( size_t i=0; i<n ; i++)
    {
        std::string fnBase = fn + util::to_string(i);
        std::string fnBase_nopath = gsFileManager::getFilename(fnBase);
        writeSingleTrimSurface(*sl.face[i]->surf, fnBase, numSamples, precision);
        collection.addPart(fnBase_nopath + ".vtp");
    }

    // Write out the collection file
    collection.save();
}


/// Visualizing a mesh
// The default arguments live in the declaration in
// gsCore/gsForwardDeclarations.h, which is visible to every caller.
template <class T>
void gsWriteParaview(gsMesh<T> const& sl, std::string const & fn, bool pvd,
                     unsigned precision)
{
    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"gsWriteParaview: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";

    /// Number of vertices and number of faces
    file <<"<Piece NumberOfPoints=\""<< sl.numVertices() <<"\" NumberOfVerts=\"0\" NumberOfLines=\""
         << sl.numEdges()<<"\" NumberOfStrips=\"0\" NumberOfPolys=\""<< sl.numFaces() << "\">\n";

    /// Coordinates of vertices
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (typename std::vector< gsVertex<T>* >::const_iterator it=sl.vertices().begin(); it!=sl.vertices().end(); ++it)
    {
        const gsVertex<T>& vertex = **it;
        file << vertex[0] << " ";
        file << vertex[1] << " ";
        file << vertex[2] << " \n";
    }

    file << "\n";
    file <<"</DataArray>\n";
    file <<"</Points>\n";

    // Scalar field attached to each face
    // file << "<PointData Scalars=\"point_scalars\">\n";
    // file << "<DataArray type=\"Int32\" Name=\"point_scalars\" format=\"ascii\">\n";
    // for (typename std::vector< gsVertex<T>* >::const_iterator it=sl.vertex.begin();
    //      it!=sl.vertex.end(); ++it)
    // {
    //     file << 0 << " ";
    // }
    // file << "\n";
    // file << "</DataArray>\n";
    // file << "</PointData>\n";

    // Write out edges
    file << "<Lines>\n";
    file << "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (typename std::vector< gsEdge<T> >::const_iterator it=sl.edges().begin();
         it!=sl.edges().end(); ++it)
    {
            file << it->source->getId() << " " << it->target->getId() << "\n";
    }
    file << "</DataArray>\n";
    file << "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    int count=0;
    for (typename std::vector< gsEdge<T> >::const_iterator it=sl.edges().begin();
         it!=sl.edges().end(); ++it)
    {
        count+=2;
        file << count << " ";
    }
    file << "\n";
    file << "</DataArray>\n";
    file << "</Lines>\n";

    // Scalar field attached to each face (* if edges exists, this has a problem)
    // file << "<CellData Scalars=\"cell_scalars\">\n";
    // file << "<DataArray type=\"Int32\" Name=\"cell_scalars\" format=\"ascii\">\n";
    // for (typename std::vector< gsFace<T>* >::const_iterator it=sl.face.begin();
    //      it!=sl.face.end(); ++it)
    // {
    //     file << 1 << " ";
    // }
    // file << "\n";
    // file << "</DataArray>\n";
    // file << "</CellData>\n";

    /// Which vertices belong to which faces
    file << "<Polys>\n";
    file << "<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (typename std::vector< gsFace<T>* >::const_iterator it=sl.faces().begin();
         it!=sl.faces().end(); ++it)
    {
        for (typename std::vector< gsVertex<T>* >::const_iterator vit= (*it)->vertices.begin();
             vit!=(*it)->vertices.end(); ++vit)
        {
            file << (*vit)->getId() << " ";
        }
        file << "\n";
    }
    file << "</DataArray>\n";
    file << "<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    count=0;
    for (typename std::vector< gsFace<T>* >::const_iterator it=sl.faces().begin();
         it!=sl.faces().end(); ++it)
    {
        count += (*it)->vertices.size();
        file << count << " ";
    }
    file << "\n";
    file << "</DataArray>\n";
    file << "</Polys>\n";

    file << "</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();

    if( pvd ) // make also a pvd file
        gsParaviewCollection<T>::make(fn, ".vtp");
}

template <class T>
void gsWriteParaview(gsMesh<T> const& sl, std::string const & fn, const gsMatrix<T>& params,
                     unsigned precision)
{
    GISMO_ASSERT((index_t)sl.numVertices()==params.cols(),
                 "Incorrect number of data: "<< params.cols() <<" != "<< sl.numVertices() );

    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"gsWriteParaview: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";
    file <<"<Piece NumberOfPoints=\""<< sl.numVertices() <<"\" NumberOfVerts=\"0\""
         <<" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\""
         << sl.numFaces() <<"\">\n";

    // Vertices
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (typename std::vector< gsVertex<T>* >::const_iterator it=sl.vertices().begin();
         it!=sl.vertices().end(); ++it)
    {
        const gsVertex<T>& vertex = **it;
        file << vertex[0] << " " << vertex[1] << " " << vertex[2] << "\n";
    }
    file <<"</DataArray>\n";
    file <<"</Points>\n";

    // Data
    const index_t nc = params.rows();
    // Only arrays of at most 4 components can be the active scalars of a dataset
    file <<"<PointData";
    if ( 3 == nc )     file <<" Vectors=\"Data\"";
    else if ( 4 >= nc) file <<" Scalars=\"Data\"";
    file <<">\n";
    file <<"<DataArray type=\"Float32\" Name=\"Data\" NumberOfComponents=\""<< nc
         <<"\" format=\"ascii\">\n";
    for(index_t j=0; j<params.cols(); j++)
    {
        for(index_t i=0; i<nc; i++)
            file << params(i,j) << " ";
        file << "\n";
    }
    file <<"</DataArray>\n";
    file <<"</PointData>\n";

    // Triangles or quads
    file <<"<Polys>\n";
    file <<"<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (typename std::vector< gsFace<T>* >::const_iterator it=sl.faces().begin();
         it!=sl.faces().end(); ++it)
    {
        for (typename std::vector< gsVertex<T>* >::const_iterator vit=
                 (*it)->vertices.begin(); vit!=(*it)->vertices.end(); ++vit)
        {
            file << (*vit)->getId() << " ";
        }
        file << "\n";
    }
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    int count = 0;
    for (typename std::vector< gsFace<T>* >::const_iterator it=sl.faces().begin();
         it!=sl.faces().end(); ++it)
    {
        count += (*it)->vertices.size();
        file << count << " ";
    }
    file << "\n";
    file <<"</DataArray>\n";
    file <<"</Polys>\n";

    file <<"</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();
}

template<class Scalar>
void gsWriteParaview(gsSurfMesh<Scalar> const & sm,
                     std::string const & fn,
                     unsigned precision)
{
    std::vector<std::string> pname = sm.vertex_properties();
    gsWriteParaview(sm, fn, pname, precision);
}

template<class Scalar>
inline void gsWriteParaview(const gsSurfMesh<Scalar> & sm,
                            std::string const & fn,
                            std::vector<std::string> props,
                            unsigned precision)
{
    using MeshT = gsSurfMesh<Scalar>;

    std::string mfn(fn);
    mfn.append(".vtp");
    std::ofstream file(mfn.c_str());
    if ( ! file.is_open() )
        gsWarn<<"gsWriteParaview: Problem opening file \""<<fn<<"\""<<std::endl;
    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    //https://vtk.org/wp-content/uploads/2015/04/file-formats.pdf (Sec. XML formats)
    //todo: count props starting with v:, f:, e:
    // The active attribute names must be known before <PointData> is opened,
    // hence the properties are classified first and written afterwards.
    enum { NORMAL = 0, VECTOR, SCALAR, INDEX, BOOLEAN };
    std::vector< std::pair<std::string,short_t> > fields;
    std::string nrmName, vecName, sclName;
    for( auto & pr : props )
    {
        if (pr == "v:connectivity") continue;
        if (pr == "v:deleted") continue;

        if (pr == "v:normal")
        {
            GISMO_ASSERT(sm.template get_vertex_property<typename MeshT::Point>(pr),
                         "No normals found");
            fields.push_back( std::make_pair(pr,(short_t)NORMAL) );
            if (nrmName.empty()) nrmName = pr;
        }
        else if (sm.template get_vertex_property<typename MeshT::Point>(pr))
        {
            fields.push_back( std::make_pair(pr,(short_t)VECTOR) );
            if (vecName.empty()) vecName = pr;
        }
        else if (sm.template get_vertex_property<Scalar>(pr))
        {
            fields.push_back( std::make_pair(pr,(short_t)SCALAR) );
            if (sclName.empty()) sclName = pr;
        }
        else if (sm.template get_vertex_property<index_t>(pr))
        {
            fields.push_back( std::make_pair(pr,(short_t)INDEX) );
            if (sclName.empty()) sclName = pr;
        }
        else if (sm.template get_vertex_property<bool>(pr))
        {
            fields.push_back( std::make_pair(pr,(short_t)BOOLEAN) );
            if (sclName.empty()) sclName = pr;
        }
        else
        {
            const std::type_info & ti = sm.get_vertex_property_type(pr);
            gsWarn<< "gsWriteParaview: Property "<< pr << " ignored, "<<ti.name()<<".\n";
        }
    }

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";
    file <<"<Piece NumberOfPoints=\""<< sm.n_vertices() <<"\" NumberOfVerts=\"0\""
         <<" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\""
         << sm.n_faces() <<"\">\n";

    // Vertices
    auto vpt = sm.template get_vertex_property<typename MeshT::Point>("v:point");
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (auto v : sm.vertices() )
        file << vpt[v].transpose() <<"\n";
    file <<"</DataArray>\n";
    file <<"</Points>\n";

    // Vertex properties
    if ( !fields.empty() )
    {
        file <<"<PointData";
        if (!sclName.empty()) file <<" Scalars=\""<< sclName <<"\"";
        if (!vecName.empty()) file <<" Vectors=\""<< vecName <<"\"";
        if (!nrmName.empty()) file <<" Normals=\""<< nrmName <<"\"";
        file <<">\n";

        for( auto & fl : fields )
        {
            file <<"<DataArray type=\"Float32\" Name=\""<< fl.first
                 <<"\" NumberOfComponents=\""<< (VECTOR >= fl.second ? 3 : 1)
                 <<"\" format=\"ascii\">\n";
            switch (fl.second)
            {
            case NORMAL:
            case VECTOR:
            {
                auto vp = sm.template get_vertex_property<typename MeshT::Point>(fl.first);
                for (auto v : sm.vertices() )
                    file << vp[v].transpose() <<"\n";
                break;
            }
            case SCALAR:
            {
                auto vs = sm.template get_vertex_property<Scalar>(fl.first);
                for (auto v : sm.vertices() )
                    file << vs[v] <<" ";
                file <<"\n";
                break;
            }
            case INDEX:
            {
                auto vi = sm.template get_vertex_property<index_t>(fl.first);
                for (auto v : sm.vertices() )
                    file << vi[v] <<" ";
                file <<"\n";
                break;
            }
            default: //BOOLEAN
            {
                auto vb = sm.template get_vertex_property<bool>(fl.first);
                for (auto v : sm.vertices() )
                    file << vb[v] <<" ";
                file <<"\n";
                break;
            }
            }
            file <<"</DataArray>\n";
        }
        file <<"</PointData>\n";
    }

    // Triangles or quads
    file <<"<Polys>\n";
    file <<"<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (auto f : sm.faces())
    {
        for (auto v : sm.vertices(f))
            file << v.idx() << " ";
        file << "\n";
    }
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    index_t count = 0;
    for (auto f : sm.faces())
    {
        count += sm.valence(f); //3: triangles, 4: quads
        file << count << " ";
    }
    file << "\n";
    file <<"</DataArray>\n";
    file <<"</Polys>\n";

    file <<"</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();

    gsParaviewCollection<Scalar>::make(fn, ".vtp");
}

template<class Scalar>
inline void gsWriteHalfedgesParaview(const gsSurfMesh<Scalar>& sm, 
                                    const std::string& fn,
                                    real_t eps)
{
    std::ofstream file(fn + ".vtp");

    const index_t nH = sm.n_faces();

    std::vector<gsSurfMesh<>::Point> centers;
    std::vector<gsSurfMesh<>::Point> directions;

    centers.reserve(nH);
    directions.reserve(nH);

    for (auto f : sm.faces())
    {
        auto h = sm.halfedge(f);

        auto v0 = sm.from_vertex(h);
        auto v1 = sm.to_vertex(h);

        gsSurfMesh<>::Point p0 = sm.position(v0);
        gsSurfMesh<>::Point p1 = sm.position(v1);

        gsSurfMesh<>::Point dir = p1 - p0;
        dir.normalize();

        gsSurfMesh<>::Point center = 0.5 * (p0 + p1);

        if (!sm.is_boundary(h))
        {
            auto n = sm.compute_face_normal(f);
            center += eps * n.cross(dir);
        }

        centers.push_back(center);
        directions.push_back(dir);
    }

    file <<"<?xml version=\"1.0\"?>\n";
    file <<"<VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\">\n";
    file <<"<PolyData>\n";
    file <<"<Piece NumberOfPoints=\""<< nH <<"\" NumberOfVerts=\""<< nH <<"\""
         <<" NumberOfLines=\"0\" NumberOfStrips=\"0\" NumberOfPolys=\"0\">\n";

    // Add points (halfedges)
    file <<"<Points>\n";
    file <<"<DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (auto const& p : centers)
        file << p.transpose() << "\n";
    file <<"</DataArray>\n";
    file <<"</Points>\n";

    // Direction vectors
    file <<"<PointData Vectors=\"direction\">\n";
    file <<"<DataArray type=\"Float32\" Name=\"direction\""
         <<" NumberOfComponents=\"3\" format=\"ascii\">\n";
    for (auto const& d : directions)
        file << d.transpose() << "\n";
    file <<"</DataArray>\n";
    file <<"</PointData>\n";

    // One vertex cell per point
    file <<"<Verts>\n";
    file <<"<DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">\n";
    for (index_t i = 0; i < nH; ++i)
        file << i << " ";
    file << "\n";
    file <<"</DataArray>\n";
    file <<"<DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">\n";
    for (index_t i = 0; i < nH; ++i)
        file << i+1 << " ";
    file << "\n";
    file <<"</DataArray>\n";
    file <<"</Verts>\n";

    file <<"</Piece>\n";
    file <<"</PolyData>\n";
    file <<"</VTKFile>\n";
    file.close();
}

template <typename T>
void gsWriteParaview(const std::vector<gsMesh<T> >& meshes,
                     const std::string& fn,
                     unsigned precision)
{
    for (unsigned index = 0; index < meshes.size(); index++)
    {
        std::string file = fn + "Level" + util::to_string(index);
        gsWriteParaview(meshes[index], file, false, precision);
    }
}

template<class T>
void gsWriteParaview(gsPlanarDomain<T> const & pdomain, std::string const & fn, unsigned npts,
                     unsigned precision)
{
    std::vector<gsGeometry<T> *> all_curves;
    for(index_t i =0; i<pdomain.numLoops();i++)
        for(index_t j =0; j< pdomain.loop(i).numCurves() ; j++)
            all_curves.push_back( const_cast<gsCurve<T> *>(&pdomain.loop(i).curve(j)) );

    gsWriteParaview( all_curves, fn, npts, false, false, "_", precision);
}

template<class T>
void gsWriteParaview(const gsTrimSurface<T> & surf, std::string const & fn,
                     unsigned npts, bool trimCurves, unsigned precision)
{
    gsParaviewCollection<T> collection(fn);

    writeSingleTrimSurface(surf, fn, npts, precision);
    std::string fn_nopath = gsFileManager::getFilename(fn);
    collection.addPart(fn_nopath + ".vtp");

    if ( trimCurves )
    {
        gsWarn<<"trimCurves: To do.\n";
    }

    // Write out the collection file
    collection.save();
}

template<typename T>
void gsWriteParaview(const gsVolumeBlock<T>& volBlock,
                     std::string const & fn,
                     unsigned npts, unsigned precision)
{
    using util::to_string;

    gsParaviewCollection<T> collection(fn);

    // for each face
    for (unsigned idFace = 0; idFace != volBlock.face.size(); idFace++)
    {
        typename gsVolumeBlock<T>::HalfFace* face = volBlock.face[idFace];
        gsPlanarDomain<T>& domain = face->surf->domain();

        // for each curve loop (boundary + holes)
        unsigned numLoops = static_cast<unsigned>(domain.numLoops());
        for (unsigned idLoop = 0; idLoop < numLoops; idLoop++)
        {
            gsCurveLoop<T>& curveLoop = domain.loop(idLoop);

            unsigned clSize = static_cast<unsigned>(curveLoop.size());

            // for each curve in curve loop
            for (unsigned idCurve = 0; idCurve < clSize; idCurve++)
            {
                // file name is fn_curve_Fface_Lloop_Ccurve
                std::string fileName = fn + "_curve_F";
                std::string fileName_nopath = gsFileManager::getFilename(fileName);
                fileName += to_string(idFace) + "_L" +
                            to_string(idLoop) + "_C" +
                            to_string(idCurve);

                gsWriteParaviewTrimmedCurve(*(face->surf), idLoop, idCurve,
                                            fileName, npts, precision);

                collection.addPart(fileName_nopath + ".vts");

            } // for each curve
        } // for each curve loop
    } // for each face

    collection.save();
}

template<typename T>
void gsWriteParaviewBdr(gsMultiPatch<T> const & patches,
                     std::string const & fn,
                     unsigned npts, bool ctrlNet, unsigned precision)
{
    typename gsMultiPatch<T>::BoundaryRep const & brep = patches.boundaryRep();
    GISMO_ENSURE(brep.size()!=0,"Boundary representation is empty. Call gsMultiPatch::constructBoundaryRep first!");
    gsMultiPatch<T> bnd_net;
    for (auto it = brep.begin(); it!=brep.end(); ++it)
        bnd_net.addPatch((*it->second));
    gsWriteParaview<T>(bnd_net,fn,npts,false,ctrlNet,"_",precision);
}

template<typename T>
void gsWriteParaviewIfc(gsMultiPatch<T> const & patches,
                     std::string const & fn,
                     unsigned npts, bool ctrlNet, unsigned precision)
{

    typename gsMultiPatch<T>::InterfaceRep const & irep = patches.interfaceRep();
    GISMO_ENSURE(irep.size()!=0,"Interface representation is empty. Call gsMultiPatch::constructInterfaceRep first!");
    gsMultiPatch<T> iface_net;
    for (auto it = irep.begin(); it!=irep.end(); ++it)
        iface_net.addPatch((*it->second));
    gsWriteParaview<T>(iface_net,fn,npts,false,ctrlNet,"_",precision);
}

template<typename T>
void gsWriteParaview(gsMultiPatch<T> const & patches,
                     typename gsBoundaryConditions<T>::bcContainer const & bcs,
                     std::string const & fn, unsigned npts, bool ctrlNet,
                     unsigned precision)
{
    gsMultiPatch<T> bc_net;
    for (typename gsBoundaryConditions<T>::const_iterator bc=bcs.begin(); bc!=bcs.end(); bc++)
        bc_net.addPatch(patches[bc->patch()].boundary(bc->side()));
    gsWriteParaview<T>(bc_net,fn,npts,false,ctrlNet,"_",precision);
}

template<typename T>
void gsWriteParaviewTrimmedCurve(const gsTrimSurface<T>& surf,
                                 const unsigned idLoop,
                                 const unsigned idCurve,
                                 const std::string fn,
                                 unsigned npts,
                                 unsigned precision)
{
    // computing parameters and points

    int idL = static_cast<int>(idLoop);
    int idC = static_cast<int>(idCurve);

    gsCurve<T>& curve = surf.getCurve(idL, idC);

    gsMatrix<T> ab = curve.parameterRange() ;
    gsVector<T> a = ab.col(0);
    gsVector<T> b = ab.col(1);

    gsVector<unsigned> np = uniformSampleCount(a, b, npts);
    gsMatrix<T> param = gsPointGrid(a, b, np);

    gsMatrix<T> points;
    surf.evalCurve_into(idLoop, idCurve, param, points);

    np.conservativeResize(3);
    np.bottomRows(3 - 1).setOnes();


    // writing to the file

    std::string myFile(fn);
    myFile.append(".vts");

    std::ofstream file(myFile.c_str());
    if (!file.is_open())
    {
        gsWarn << "Problem opening " << fn << " Aborting..." << std::endl;
        return;
    }

    file << std::fixed; // no exponents
    file << std::setprecision (precision);

    file << "<?xml version=\"1.0\"?>\n";
    file << "<VTKFile type=\"StructuredGrid\" version=\"0.1\">\n";
    file << "<StructuredGrid WholeExtent=\"0 "<< np(0) - 1 <<
            " 0 " << np(1) - 1 << " 0 " << np(2) - 1 << "\">\n";

    file << "<Piece Extent=\"0 " << np(0) - 1 << " 0 " << np(1) - 1 << " 0 "
         << np(2) - 1 << "\">\n";

    file << "<Points>\n";
    file << "<DataArray type=\"Float32\" NumberOfComponents=\"" << points.rows()
         << "\">\n";

    for (index_t j = 0; j < points.cols(); ++j)
    {
        for (index_t i = 0; i < points.rows(); ++i)
        {
            file << points(i, j) << " ";
        }
        file << "\n";
    }

    file << "</DataArray>\n";
    file << "</Points>\n";
    file << "</Piece>\n";
    file << "</StructuredGrid>\n";
    file << "</VTKFile>\n";
    file.close();

}

} // namespace gismo
