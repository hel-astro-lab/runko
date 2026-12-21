// Copyright 2016 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "pybind11/pybind11.h"

//--------------------------------------------------

namespace emf {

namespace py = pybind11;

void
  bind_emf(py::module& m_sub)
{

  //--------------------------------------------------
  // 1D bindings
  // TODO

  //--------------------------------------------------
  // 2D bindings
  // TODO

  //--------------------------------------------------
  // 3D bindings
  m_sub.def_submodule("threeD", "3D specializations");
}
}  // namespace emf
