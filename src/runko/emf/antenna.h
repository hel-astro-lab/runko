// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once


#include "runko/tools/vector.h"

#include <complex>
#include <optional>
#include <variant>
#include <vector>


namespace emf {

/// Represents single vector potential Fourier mode.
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
  std::optional<std::vector<std::complex<value_type>>> lap_coeffs {};

  [[nodiscard]] constexpr bool operator==(const antenna_mode&) const = default;
};

}  // namespace emf
