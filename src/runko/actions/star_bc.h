// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "runko/communication_common.h"
#include "runko/simulation_context.h"
#include "runko/tools/math.h"
#include "tyvi/actions_ast.h"

#include <array>
#include <cstddef>
#include <numbers>
#include <type_traits>
#include <vector>

/// Rotating, magnetized conducting star (e.g. a neutron star).
///
/// This is the runko version of class Star in the numpy prototype
/// tua/fdtd3d_star.py; names follow the prototype. Differences:
///
///   - the prototype precomputes arrays on a cube around the star,
///     here everything is computed per lattice point inside a kernel,
///     so the functions below must be constexpr and must not allocate;
///   - positions are global coordinates (cells), time is in laps,
///     exactly as in the prototype (c = dx = 1, dt = cfl).
///
/// SKELETON: geometry, blending and rotation of mu are in place.
/// e_cor and b_dip (the target fields) are placeholders returning zero.
///
/// Namespaces: the parameters (star_bc) and the actions are in runko;
/// the physics helpers are in runko::star.
namespace runko {

/// Parameters of the star; the conf values of the prototype.
///
/// Trivially copyable (POD) so that it can be captured by value in kernels.
struct star_bc {
  using value_type = float;

  std::array<value_type, 3> cen = { 0, 0, 0 };  ///< centre of the star (cells)

  value_type rad_star = 0;    ///< stellar radius, where E is held
  value_type b_depth  = 1;    ///< B is held this much deeper than E
  value_type delta_e  = 0.5;  ///< width of the E blending zone at rad_star
  value_type delta_b  = 0.5;  ///< width of the B blending zone at rad_star - b_depth

  value_type B0     = 0;  ///< surface field at the magnetic equator
  value_type chi    = 0;  ///< obliquity of mu from Omega (degrees)
  value_type rad_lc = 0;  ///< light cylinder radius c/Omega (cells); 0 = no rotation
};

static_assert(std::is_trivially_copyable_v<star_bc>);

namespace star {

using vec3 = std::array<double, 3>;

/// smooth step: 1 for r << r0, 0 for r >> r0. (prototype: shape)
///
/// 0.5 (1 - tanh(u)) written as 1 / (1 + exp(2u)), as there is no device tanh.
constexpr double
  shape(const double r, const double r0, const double delta)
{
  return 1.0 / (1.0 + sstd::exp(2.0 * (r - r0) / delta));
}

/// Half-width of the cube where the BCs act; blends are < 1e-5 beyond it.
/// (prototype: Star.n)
constexpr double
  star_n(const star_bc& s)
{
  const double rad_e_thr = s.rad_star;
  const double rad_b_thr = s.rad_star - s.b_depth;
  return sstd::ceil(
    sstd::max(rad_e_thr + 6.0 * s.delta_e, rad_b_thr + 6.0 * s.delta_b));
}

/// Angular velocity in rad per lap: Omega = cfl / rad_lc. (prototype: Star.Omega)
constexpr double
  star_Omega(const star_bc& s, const double cfl)
{
  return s.rad_lc > 0 ? cfl / s.rad_lc : 0.0;
}

/// Magnetic moment at rotation phase Omega * lap. (prototype: Star.mu)
constexpr vec3
  star_mu(const star_bc& s, const double Omega, const double lap)
{
  const double mu0   = double { s.B0 } * s.rad_star * s.rad_star * s.rad_star;
  const double chi   = s.chi * std::numbers::pi / 180.0;
  const double phase = Omega * lap;
  return { mu0 * sstd::sin(chi) * sstd::cos(phase),
           mu0 * sstd::sin(chi) * sstd::sin(phase),
           mu0 * sstd::cos(chi) };
}

/// Omega x mu with c = 1. (prototype: mudot in Star.update_e_bcs)
constexpr vec3
  star_mudot(const star_bc& s, const vec3& mu)
{
  if(s.rad_lc <= 0) { return { 0, 0, 0 }; }
  return { -mu[1] / s.rad_lc, mu[0] / s.rad_lc, 0 };
}

/// Dipole vector potential A = mu x r / r^3; A = 0 at r = 0.
/// (prototype: dipole_potential)
constexpr vec3
  dipole_potential(const double x, const double y, const double z, const vec3& mu)
{
  const double r2 = x * x + y * y + z * z;
  const double r3 = sstd::max(r2 * sstd::sqrt(r2), 1e-30);
  return { (mu[1] * z - mu[2] * y) / r3,
           (mu[2] * x - mu[0] * z) / r3,
           (mu[0] * y - mu[1] * x) / r3 };
}

/// Target E component c at an E edge, (x, y, z) relative to the star centre.
/// (prototype: e_cor in Star.update_e_bcs)
///
/// TODO(physics): placeholder, returns zero. The prototype has
///   e_cor = -(mudot . A_unit + mu . gradphi_unit)
/// where, for this edge,
///   A_unit       is dipole_potential at the edge, and
///   gradphi_unit is the difference along c of phi = (-y A_x + x A_y) / rad_lc
///                between the two nodes at the ends of the edge (-1/2 and +1/2 along c).
/// Everything is linear in mu, so this can be written directly with mu and mudot
/// instead of the unit moments.
constexpr double
  e_cor(
    [[maybe_unused]] const star_bc& s,
    [[maybe_unused]] const vec3& mu,
    [[maybe_unused]] const vec3& mudot,
    [[maybe_unused]] const std::size_t c,
    [[maybe_unused]] const double x,
    [[maybe_unused]] const double y,
    [[maybe_unused]] const double z)
{
  return 0.0;
}

/// Target B component c at a B face, (x, y, z) relative to the star centre.
/// (prototype: b_dip in Star.update_b_bcs)
///
/// TODO(physics): placeholder, returns zero. The prototype has b_dip = curl A on the
/// lattice (push_b(A_unit, B_unit, -1)), e.g. for c = 0:
///   B_x = (A_z(y + 1/2) - A_z(y - 1/2)) - (A_y(z + 1/2) - A_y(z - 1/2))
/// with A from dipole_potential at the surrounding E edges. This keeps div B = 0
/// to round-off; an analytic dipole B would not.
constexpr double
  b_dip(
    [[maybe_unused]] const star_bc& s,
    [[maybe_unused]] const vec3& mu,
    [[maybe_unused]] const std::size_t c,
    [[maybe_unused]] const double x,
    [[maybe_unused]] const double y,
    [[maybe_unused]] const double z)
{
  return 0.0;
}

}  // namespace star

/// Registered stars; an entt::registry context variable.
struct star_boundary_conditions {
  std::vector<star_bc> stars;
};

/// Registers a given star_bc as a entt::registry context variable.
///
/// Type of the context variable is runko::star_boundary_conditions.
void register_star_bc(simulation_context&, const star_bc&);

/// Applies registered star boundary conditions to local tiles at time lap.
///
/// Supports comm_mode::emf_E (prototype: Star.update_e_bcs),
/// comm_mode::emf_B (prototype: Star.update_b_bcs) and
/// comm_mode::pic_particle (absorb particles inside the star and in the outer
/// absorber, inject them at the surface; call after the particle push and before
/// current deposition).
///
/// For E and B: F = blend * target + (1 - blend) * F for every component at its own staggered
/// position (including halo), with blend = shape(r, rad_star, delta_e) for E and
/// shape(r, rad_star - b_depth, delta_b) for B, cut at r = star_n.
tyvi::actions::sexpr_sender apply_star_bcs(simulation_context&, comm_mode, double lap);

}  // namespace runko
