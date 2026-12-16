/** @file gsAABB.h

    @brief Declarations of the class gsAABB, i.e., the axis-aligned
    bounding box.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): A. Mantzaflaris, D. Mokris
*/

# pragma once

#include <gsCore/gsLinearAlgebra.h>

namespace gismo {

/**
    @brief Struct of for an Axis-aligned bounding box

    Template parameters
    \param d is the dimension
    \param Z is the box-coordinate index type

    \ingroup HSplines
*/

template<short_t d, class Z = index_t>
struct gsAABB
{
public:
    typedef gsVector<Z, d> point;

    gsAABB(const point & low, const point & upp, index_t lvl)
    :
    first(low), second(upp), level(lvl)
    { }

    gsAABB(const point & low, const point & upp)
    :
    gsAABB(low, upp, -1)
    { }

    gsAABB(const point & upp)
    :
    second(upp), level(-1)
    {
        first.setZero();
    }

    gsAABB()
    :
    level(-1)
    {
        first.setZero();
        second.setZero();
    }

    /// Copy constructor (makes deep copy)
    gsAABB( const gsAABB<d,Z>& other )
    {
        operator=(other);
    }

    /// Move constructor
    gsAABB( gsAABB<d,Z>&& other )
    {
        operator=(give(other));
    }

    /// Assignment operator
    gsAABB<d,Z>& operator= ( const gsAABB<d,Z>& other )
    {
        if (this!=&other)
        {
            first  = other.first;
            second = other.second;
            level  = other.level;
        }
        return *this;
    }

    /// Move assignment operator
    gsAABB<d,Z>& operator= ( gsAABB<d,Z>&& other )
    {
        first  = give(other.first);
        second = give(other.second);
        level  = give(other.level);
        return *this;
    }

    /// @brief True if the box is empty, i.e. first[i] >= second[i] in some direction i.
    bool isDegenerate() const
    { return (first.array() >= second.array()).any(); }

    /// @brief True if the box with lower corner \a k1 and upper corner \a k2 is empty, i.e. k1[i] >= k2[i] for some i.
    static bool isDegenerate(point const & k1, point const & k2)
    { return (k1.array() >= k2.array()).any(); }

public:

    point first;
    point second;

    /// Level in which the box lives
    index_t level;

    // see http://eigen.tuxfamily.org/dox-devel/group__TopicStructHavingEigenMembers.html
#   define Eigen gsEigen
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
#   undef Eigen
};

} // namespace gismo
