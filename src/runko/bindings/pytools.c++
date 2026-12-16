// Copyright 2016 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/bindings/runko_cpp_bindings.h"

#include "pybind11/operators.h"
#include "pybind11/stl.h"
#include "runko/actions/star_bc.h"
#include "runko/communication_common.h"
#include "runko/particles_common.h"
#include "runko/tools/gpu_memory.h"

#include <array>
#include <exception>

namespace tools{

void bind_tools(pybind11::module& m)
{
  // mpi mode
  m.def("_virtual_tile_sync_handshake_mode", &runko::virtual_tile_sync_handshake_mode);

  py::module m_3d = m.def_submodule("threeD", "3D specializations");

  // Common communication enums.
  py::enum_<runko::comm_mode>(m, "comm_mode")
     .value("emf_E", runko::comm_mode::emf_E)
     .value("emf_B", runko::comm_mode::emf_B)
     .value("emf_J", runko::comm_mode::emf_J)
     .value("pic_particle", runko::comm_mode::pic_particle)
     .value("pic_particle_extra", runko::comm_mode::pic_particle_extra)
     .value("emf_J_exchange", runko::comm_mode::emf_J_exchange);

  // Common particle enums.
  py::enum_<runko::particle>(m, "particle")
     .value("electron", runko::particle::electron)
     .value("ion", runko::particle::ion)
     .value("photon", runko::particle::photon);

  m.def("_get_gpu_mem_kB", &runko::get_gpu_mem_kB,
        "Return GPU device memory in use (kB), or -1 on CPU backend.");

  // star boundary condition struct (prototype: tua/fdtd3d_star.py class Star)
  using SBC = runko::star_bc;
  using svt = SBC::value_type;
  py::class_<SBC>(m_3d, "star_bc")
    .def(
      py::init([](std::array<svt, 3> cen,
                  svt rad_star,
                  svt b_depth,
                  svt delta_e,
                  svt delta_b,
                  svt B0,
                  svt chi,
                  svt rad_lc) {
        return SBC { .cen      = cen,
                     .rad_star = rad_star,
                     .b_depth  = b_depth,
                     .delta_e  = delta_e,
                     .delta_b  = delta_b,
                     .B0       = B0,
                     .chi      = chi,
                     .rad_lc   = rad_lc };
      }),
      py::kw_only(),
      py::arg("cen")      = std::array<svt, 3> { 0, 0, 0 },
      py::arg("rad_star") = svt { 0 },
      py::arg("b_depth")  = svt { 1 },
      py::arg("delta_e")  = svt { 0.5 },
      py::arg("delta_b")  = svt { 0.5 },
      py::arg("B0")       = svt { 0 },
      py::arg("chi")      = svt { 0 },
      py::arg("rad_lc")   = svt { 0 })
    .def_readwrite("cen", &SBC::cen)
    .def_readwrite("rad_star", &SBC::rad_star)
    .def_readwrite("b_depth", &SBC::b_depth)
    .def_readwrite("delta_e", &SBC::delta_e)
    .def_readwrite("delta_b", &SBC::delta_b)
    .def_readwrite("B0", &SBC::B0)
    .def_readwrite("chi", &SBC::chi)
    .def_readwrite("rad_lc", &SBC::rad_lc);

}

} // end of namespace tools
