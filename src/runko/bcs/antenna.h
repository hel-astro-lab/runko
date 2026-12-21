// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "pybind11/pybind11.h"
#include "runko/simulation_context.h"
#include "runko/tools/vector.h"

#include <complex>
#include <optional>
#include <span>
#include <variant>
#include <vector>

namespace runko {

/// One vector potential Fourier mode of an external driving current (antenna).
///
/// Example of a boundary condition that is a current source with its own time
/// evolution; see bcs/bcs.h.
///
/// Values are in code units.
///
/// Resulting current is calculated as:
///
///     J = Re((c / 4pi) * curl(curl(A * phi[n] * exp(i * dot(k, x)))))
///
/// where phi = lap_coeffs, n = lap and x = location in global coordinates.
///
/// In code units:
///
///     J = Re(cfl * curl(curl(A * phi[n] * exp(i * dot(k, x)))))
///
/// runko.sample_oscillating_langevin_antenna gives phi for an oscillating
/// Langevin antenna (TenBarge et al. 2014).
struct antenna_mode {
  using value_type = double;

  struct wave_vector {
    toolbox::Vec3<value_type> k;

    [[nodiscard]] constexpr bool operator==(const wave_vector&) const = default;
  };
  struct wave_number {
    toolbox::Vec3<value_type> n;

    [[nodiscard]] constexpr bool operator==(const wave_number&) const = default;
  };

  toolbox::Vec3<value_type> A;
  std::variant<wave_vector, wave_number> wave_data;

  /// phi of the remaining laps in reverse order: the current lap is the last one.
  ///
  /// If not given, phi = 1 for every lap.
  std::optional<std::vector<std::complex<value_type>>> lap_coeffs {};

  [[nodiscard]] constexpr bool operator==(const antenna_mode&) const = default;

  /// Adds the current of all modes at the current lap to J in the non-halo region.
  ///
  /// Throws if a mode has run out of lap_coeffs.
  static void add_j(simulation_context&, std::span<const antenna_mode>);

  /// Moves every mode to the next lap_coeffs.
  static void advance(simulation_context&, std::span<antenna_mode>);

  /// Python class runko.bcs.antenna_mode.
  static void bind(pybind11::module&);
};

}  // namespace runko
