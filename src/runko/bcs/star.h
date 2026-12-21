// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "pybind11/pybind11.h"
#include "runko/simulation_context.h"

#include <span>
#include <type_traits>

namespace runko {

/// Rotating conducting star (pulsar); see projects/pic-pulsar and bcs/bcs.h.
///
/// Placeholder: every hook is a no-op.
struct star {
  [[nodiscard]] constexpr bool operator==(const star&) const = default;

  static void update_e(simulation_context&, std::span<const star>);
  static void update_b(simulation_context&, std::span<const star>);
  static void update_j(simulation_context&, std::span<const star>);
  static void update_prtcls(simulation_context&, std::span<const star>);

  /// Python class runko.bcs.star.
  static void bind(pybind11::module&);
};

static_assert(std::is_trivially_copyable_v<star>);

}  // namespace runko
