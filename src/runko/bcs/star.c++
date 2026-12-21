// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/bcs/star.h"

namespace runko {

void
  star::update_e(simulation_context&, std::span<const star>)
{}

void
  star::update_b(simulation_context&, std::span<const star>)
{}

void
  star::update_j(simulation_context&, std::span<const star>)
{}

void
  star::update_prtcls(simulation_context&, std::span<const star>)
{}

void
  star::bind(pybind11::module& m)
{
  pybind11::class_<star>(m, "star", "Rotating conducting star (pulsar).")
    .def(pybind11::init<>());
}

}  // namespace runko
