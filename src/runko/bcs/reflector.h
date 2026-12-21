// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "pybind11/pybind11.h"
#include "runko/simulation_context.h"

#include <span>
#include <type_traits>

namespace runko {

/// Reflecting wall (conducting piston) in the yz-plane, for particles.
///
/// Example of a boundary condition that moves particles; see bcs/bcs.h.
///
/// Wall normal is the x-direction; the plasma is at x > walloc.
/// Particles that crossed the wall during the last push are reflected
/// (u_x -> -u_x for a stationary wall); particles behind the wall that did not
/// cross it during the last push are removed. J is corrected for both, so
/// that it holds the current of the reflected path and none behind the wall.
///
/// The fields of a conducting wall (E_y = E_z = 0 behind it) are set by an
/// edge_region at walloc; see projects/pic-shock/pic.py.
struct reflector_wall {
  using value_type = float;

  /// Current x-coordinate of the wall in global (code-unit) coordinates.
  value_type walloc = 0;

  /// Wall velocity: beta = v_wall / c.
  value_type betawall = 0;

  /// Lorentz factor of the wall: gamma = 1/sqrt(1 - beta^2).
  value_type gammawall = 1;

  [[nodiscard]] constexpr bool operator==(const reflector_wall&) const = default;

  /// Reflects particles that crossed a wall during the last push and corrects J.
  ///
  /// Run after deposit_current and before particles and J are communicated.
  static void update_prtcls(simulation_context&, std::span<const reflector_wall>);

  /// Moves the walls: walloc += betawall * cfl.
  static void advance(simulation_context&, std::span<reflector_wall>);

  /// Python class runko.bcs.reflector_wall.
  static void bind(pybind11::module&);
};

static_assert(std::is_trivially_copyable_v<reflector_wall>);

}  // namespace runko
