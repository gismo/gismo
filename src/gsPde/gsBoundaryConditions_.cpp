#include <gsCore/gsTemplateTools.h>

#include <gsPde/gsBoundaryConditions.h>
#include <gsPde/gsBoundaryConditions.hpp>

namespace gismo
{
    CLASS_TEMPLATE_INST gsBoundaryConditions<real_t>;
    CLASS_TEMPLATE_INST internal::gsXml< gsBoundaryConditions<real_t> >;

#ifdef GISMO_WITH_PYBIND11

namespace py = pybind11;

void pybind11_enum_gsBoundaryConditions(py::module &m)
{
    py::enum_<condition_type::type>(m, "bctype")
        .value("unknownType"   , condition_type::unknownType )
        .value("dirichlet"     , condition_type::dirichlet )
        .value("weak_dirichlet", condition_type::weak_dirichlet)
        .value("neumann"       , condition_type::neumann)
        .value("robin"         , condition_type::robin)
        .value("clamped"       , condition_type::clamped )
        .value("weak_clamped"  , condition_type::weak_clamped)
        .value("collapsed"     , condition_type::collapsed)
        .value("laplace"       , condition_type::laplace)
        .export_values();

    py::enum_<trace_type::type>(m, "tracetype")
        .value("essential" , trace_type::essential )
        .value("all"       , trace_type::all       )
        .value("normal"    , trace_type::normal    )
        .value("tangential", trace_type::tangential);
}

template <typename Side>
static void addTraceCondition(gsBoundaryConditions<real_t> & self, int p, Side s,
                              condition_type::type t, trace_type::type tr,
                              const gsFunctionSet<real_t> * f, short_t unknown,
                              bool parametric, int comp)
{
    // Copies of the conditions can outlive both Python objects.
    gsFunctionSet<real_t>::Ptr fun;
    if (f)
        fun.reset(f->clone().release());
    self.addCondition(p,boxSide(s),t,tr,fun,unknown,parametric,comp);
}

void pybind11_init_gsBoundaryConditions(py::module &m)
{
  using Class = gsBoundaryConditions<real_t>;
  py::class_<Class>(m, "gsBoundaryConditions")

    // Constructors
    .def(py::init<>())
    // Member functions
    .def("clear", &Class::clear, "Clears the gsBoundaryConditions object")
    .def("size", &Class::size, "Number of boundary conditions assigned")

    .def("add", static_cast<void (Class::*)(int, boxSide, const std::string &, const gsFunctionSet<real_t>::Ptr &, short_t, int, bool)> (&Class::add), "Adds a boundary condition")
    .def("add", static_cast<void (Class::*)(int, boxSide, const std::string &,       gsFunctionSet<real_t>      *, short_t, int, bool)> (&Class::add), "Adds a boundary condition")
    .def("add", static_cast<void (Class::*)(int, boxSide, const std::string &, const gsFunctionSet<real_t>      &, short_t, int, bool)> (&Class::add), "Adds a boundary condition")


    .def("addCondition", static_cast<void (Class::*)(int, boundary::side, condition_type::type, const gsFunctionSet<real_t> &     , short_t, bool, int)> (&Class::addCondition),
                            "Adds a boundary condition"//,
                            // py::arg("unknown") = 0,
                            // py::arg("parametric") = false,
                            // py::arg("comp") = -1
                            )
    .def("addCondition", static_cast<void (Class::*)(int, boundary::side, condition_type::type,       gsFunctionSet<real_t> *     , short_t, bool, int)> (&Class::addCondition),
                            "Adds a boundary condition"//,
                            // py::arg("unknown") = 0,
                            // py::arg("parametric") = false,
                            // py::arg("comp") = -1
                            )
    .def("addCondition", static_cast<void (Class::*)(const patchSide&, condition_type::type,       gsFunctionSet<real_t> *     , short_t, bool, int)> (&Class::addCondition),
        "Adds a boundary condition"//,
        // py::arg("unknown") = 0,
        // py::arg("parametric") = false,
        // py::arg("comp") = -1
        )
    .def("addCondition", &addTraceCondition<boundary::side>,
        "Adds a boundary condition with a trace selector and a copy of the function",
        py::arg("p"), py::arg("s"), py::arg("t"), py::arg("tr"), py::arg("f"),
        py::arg("unknown") = 0, py::arg("parametric") = false, py::arg("comp") = -1)
    .def("addCondition", &addTraceCondition<boxSide>,
        "Adds a boundary condition with a trace selector and a copy of the function",
        py::arg("p"), py::arg("s"), py::arg("t"), py::arg("tr"), py::arg("f"),
        py::arg("unknown") = 0, py::arg("parametric") = false, py::arg("comp") = -1)
      .def("addCornerValue", static_cast<void (Class::*)(boundary::corner, real_t, int, short_t, int)> (&Class::addCornerValue),
                            "Adds a boundary condition"//,
                            // py::arg("p") = 0,
                            // py::arg("unknown") = 0
                            )

    .def("setGeoMap", &Class::setGeoMap, "Sets the geometry map for the boundary computations")

     .def("__str__", [] (Class & self)
     {
         std::ostringstream os;
         self.print(os);
         return os.str();
     },
     "Returns a string with information about the object.")
    ;
}

#endif

}

