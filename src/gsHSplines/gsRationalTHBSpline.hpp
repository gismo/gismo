/** @file gsRationalTHBSpline.h

    @brief Represents a rational truncated hierarchical B-Spline patch

    This file is part of the G+Smo library. 

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.
    
    Author(s): A. Mantzaflaris, C. Karampatzakis
*/
 
#pragma once

#include <gsIO/gsXml.h>
#include <gsIO/gsXmlGenericUtils.hpp>
#include <gsUtils/gsQuasiInterpolate.h>

namespace gismo
{

template<short_t d, class T>
void gsRationalTHBSpline<d,T>::degreeElevate(short_t const i, short_t const dir)
{
    typename Basis::uPtr b = this->basis().clone();
    b->degreeElevate(i, dir);
    gsMatrix<T> coefs;
    gsQuasiInterpolate<T>::localIntpl(*b, *this, coefs);
    delete this->m_basis;
    this->m_basis = b.release();
    this->m_coefs.swap(coefs);
}

template<short_t d, class T>
void gsRationalTHBSpline<d,T>::degreeReduce(short_t const i, short_t const dir)
{
    typename Basis::uPtr b = this->basis().clone();
    b->degreeReduce(i, dir);
    gsMatrix<T> coefs;
    gsQuasiInterpolate<T>::localIntpl(*b, *this, coefs);
    delete this->m_basis;
    this->m_basis = b.release();
    this->m_coefs.swap(coefs);
}

template<short_t d, class T>
void gsRationalTHBSpline<d,T>::degreeIncrease(short_t const i, short_t const dir)
{
    typename Basis::uPtr b = this->basis().clone();
    b->degreeIncrease(i, dir);
    gsMatrix<T> coefs;
    gsQuasiInterpolate<T>::localIntpl(*b, *this, coefs);
    delete this->m_basis;
    this->m_basis = b.release();
    this->m_coefs.swap(coefs);
}

template<short_t d, class T>
void gsRationalTHBSpline<d,T>::degreeDecrease(short_t const i, short_t const dir)
{
    typename Basis::uPtr b = this->basis().clone();
    b->degreeDecrease(i, dir);
    gsMatrix<T> coefs;
    gsQuasiInterpolate<T>::localIntpl(*b, *this, coefs);
    delete this->m_basis;
    this->m_basis = b.release();
    this->m_coefs.swap(coefs);
}

namespace internal
{

/// Get a RationalTHBSPline from XML data
template<short_t d, class T>
class gsXml< gsRationalTHBSpline<d,T> >
{
private:
    gsXml() { }
public:
    GSXML_COMMON_FUNCTIONS(gsRationalTHBSpline<TMPLA2(d,T)>);
    static std::string tag () { return "Geometry"; }
    static std::string type () { return "RationalTHBSpline"+to_string(d); }

    static gsRationalTHBSpline<d,T> * get (gsXmlNode * node)
    {
        return getGeometryFromXml< gsRationalTHBSpline<d,T> >( node );
    }

    static gsXmlNode * put (const gsRationalTHBSpline<d,T> & obj,
                            gsXmlTree & data )
    {
        return putGeometryToXml(obj,data);
    }
};


} // namespace internal
} // namespace gismo
