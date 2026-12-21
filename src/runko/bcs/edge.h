// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "pybind11/pybind11.h"
#include "runko/simulation_context.h"

#include <cstdint>
#include <span>
#include <type_traits>

namespace runko {

/// Sets E, B and J to fixed values in an edge region (field boundary condition).
///
/// Example of a boundary condition that only touches fields; see bcs/bcs.h.
///
/// The edge region is defined by a direction (0=x, 1=y, 2=z), a side
/// (0=left of position, 1=right of position), and a global coordinate
/// position. Each tile computes its own coverage from the global position.
/// The region includes the halo, so tiles adjacent to it see the set values too.
///
/// The region covers whole cells, including the cell at position. On the Yee
/// lattice the normal components of E and J of that cell lie half a cell
/// beyond position (e.g. Jx at position + 1/2 for direction 0).
///
/// Per-component masks allow setting only specific components (e.g., only
/// Ey/Ez for a conducting boundary).
///
/// Edge regions are applied in registration order; later overwrites earlier in
/// overlap regions.
///
/// This struct is trivially copyable (POD) for GPU/SIMD kernel capture.
struct edge_region {
  using value_type = float;

  std::uint8_t direction = 0;  ///< Edge normal: 0=x, 1=y, 2=z
  std::uint8_t side      = 0;  ///< 0=left of position, 1=right of position
  value_type position    = 0;  ///< Edge location in global coordinates

  value_type Ex = 0, Ey = 0, Ez = 0;
  value_type Bx = 0, By = 0, Bz = 0;
  value_type Jx = 0, Jy = 0, Jz = 0;

  /// Per-component masks (bit 0=x, 1=y, 2=z). Only masked components are set.
  std::uint8_t E_components = 0b111;
  std::uint8_t B_components = 0b111;
  std::uint8_t J_components = 0b111;

  [[nodiscard]] constexpr bool operator==(const edge_region&) const = default;

  /// Set the masked E components in the edge regions.
  static void update_e(simulation_context&, std::span<const edge_region>);

  /// Set the masked B components in the edge regions.
  static void update_b(simulation_context&, std::span<const edge_region>);

  /// Set the masked J components in the edge regions.
  static void update_j(simulation_context&, std::span<const edge_region>);

  /// Python class runko.bcs.edge_region.
  static void bind(pybind11::module&);
};

static_assert(std::is_trivially_copyable_v<edge_region>);

}  // namespace runko
