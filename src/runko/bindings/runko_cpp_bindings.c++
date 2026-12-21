// Copyright 2025 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <tuple>

#include "runko/bcs/bcs.h"
#include "runko/communication_common.h"
#include "runko/bindings/runko_cpp_bindings.h"

//--------------------------------------------------

// python bindings for plasma classes & functions
PYBIND11_MODULE(runko_cpp_bindings, m_base) {
  m_base.doc() = "Runko Python3 bindings";

  /// auxiliary tools
  py::module m_tools = m_base.def_submodule("tools", "auxiliary tools");
  tools::bind_tools(m_tools);

  /// emf
  py::module m_emf = m_base.def_submodule("emf", "emf module");
  emf::bind_emf(m_emf);

  /// pic
  py::module m_pic = m_base.def_submodule("pic", "pic module");
  pic::bind_pic(m_pic);

  /// boundary conditions, see runko/bcs/bcs.h
  py::module m_bcs = m_base.def_submodule("bcs", "boundary conditions");
  runko::for_each_bc_type([&]<typename BC>() { BC::bind(m_bcs); });

  py::module m_actions = m_base.def_submodule("actions", "actions");
  actions::bind_actions(m_actions);
}

