/** @file gsHTree_.cpp

    @brief Explicit instantiations of gsHTree for dimensions 1 to 4 with index_t coordinates.

    This file is part of the G+Smo library.

    This Source Code Form is subject to the terms of the Mozilla Public
    License, v. 2.0. If a copy of the MPL was not distributed with this
    file, You can obtain one at http://mozilla.org/MPL/2.0/.

    Author(s): G. Kiss, A. Mantzaflaris, H.M. Verhelst
*/

#include <gsCore/gsTemplateTools.h>

#include <gsHSplines/gsHTree.h>
#include <gsHSplines/gsHTree.hpp>

namespace gismo
{
    CLASS_TEMPLATE_INST gsHTree<1,index_t>;
    CLASS_TEMPLATE_INST gsHTree<2,index_t>;
    CLASS_TEMPLATE_INST gsHTree<3,index_t>;
    CLASS_TEMPLATE_INST gsHTree<4,index_t>;
}
