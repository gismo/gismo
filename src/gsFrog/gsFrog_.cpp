
#include <gsCore/gsTemplateTools.h>

#include <gsFrog/gsFrogMesh.h>
#include <gsFrog/gsFrogMesh.hpp>

#include <gsFrog/gsFrogSpline.h>
#include <gsFrog/gsFrogSpline.hpp>

#include <gsFrog/gsFrogBasis.h>
#include <gsFrog/gsFrogBasis.hpp>

#include <gsFrog/gsFrogTemplate.h>
#include <gsFrog/gsFrogTemplate.hpp>

#include <gsFrog/gsFrogLoader.h>
#include <gsFrog/gsFrogLoader.hpp>

namespace gismo
{
    CLASS_TEMPLATE_INST gsFrogMesh<real_t>;
    CLASS_TEMPLATE_INST gsFrogSpline<real_t>;
    CLASS_TEMPLATE_INST gsFrogBasis<real_t>;
    CLASS_TEMPLATE_INST gsFrogTemplate<real_t>;

    template gsSparseMatrix<real_t> gsFrogBuildCouplingMap<real_t>(
        const gsFrogMesh<real_t> &, const std::string &, short_t, index_t *);
    template gsSparseMatrix<real_t> gsFrogBuildCouplingMap<real_t>(
        const gsFrogMesh<real_t> &, const gsFrogTemplate<real_t> &, short_t, index_t *);
    template gsSparseMatrix<real_t> gsFrogBuildCouplingMap<real_t>(
        const gsFrogMesh<real_t> &, const std::map<index_t, gsFrogTemplate<real_t> > &,
        short_t, index_t *);

    template GISMO_EXPORT void gsFrogSaveSubdivisionMatrix<real_t>(
        const std::string &, const gsSparseMatrix<real_t> &, index_t, short_t, index_t);
    template GISMO_EXPORT gsSparseMatrix<real_t> gsFrogLoadSubdivisionMatrix<real_t>(
        const std::string &, index_t, short_t);
    template GISMO_EXPORT std::map<index_t, gsSparseMatrix<real_t> > gsFrogLoadSubdivisionMatrices<real_t>(
        const std::string &, const gsFrogMesh<real_t> &);
}
