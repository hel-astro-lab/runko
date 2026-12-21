// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/bcs/reflector.h"

#include "runko/actions/pic.h"
#include "runko/comm/cartesian_grid.h"
#include "runko/coords.h"
#include "runko/emf/common.h"
#include "runko/emf/yee_lattice.h"
#include "runko/pic/particle.h"
#include "runko/tools/math.h"
#include "runko/tools/vector.h"
#include "thrust/memory.h"
#include "tyvi/mdgrid.h"

#include <cstdint>

namespace runko {

namespace {

using value_type = pic::ParticleContainer::value_type;
using Vec3i      = toolbox::Vec3<uint32_t>;
using Vec3v      = toolbox::Vec3<value_type>;
using toolbox::dot;

constexpr value_type EPS = 1e-10f;

/// Atomic zigzag current deposit of charge moving from x1 to x2.
///
/// x1 and x2 are in lattice coordinates (origin at the corner of the halo).
/// The body is a copy of the per-particle body of the atomic
/// pic::ParticleContainer::current_zigzag_1st (pic/particle_current_zigzag_1st.c++),
/// where x1, x2 and charge come from the particle. Keep the two identical.
template<typename Jmds_t>
__attribute__((always_inline)) constexpr void
  zigzag_1st_deposit_atomic(
    const Jmds_t Jmds,
    const Vec3v x1,
    const Vec3v x2,
    const value_type charge)
{
  // Float floor for relay and weight computation (pure float — no 64-bit
  // integers)
  const auto fi1 =
    Vec3v(sstd::floor(x1(0)), sstd::floor(x1(1)), sstd::floor(x1(2)));
  const auto fi2 =
    Vec3v(sstd::floor(x2(0)), sstd::floor(x2(1)), sstd::floor(x2(2)));

  const auto relay = [&](const runko::index_t j) -> value_type {
    const auto a  = sstd::min(fi1(j), fi2(j)) + value_type { 1 };
    const auto b1 = sstd::max(fi1(j), fi2(j));
    const auto b2 = value_type { 0.5 } * (x1(j) + x2(j));
    const auto b  = sstd::max(b1, b2);
    return sstd::min(a, b);
  };

  const auto x_relay = Vec3v(relay(0), relay(1), relay(2));

  const auto F1 = charge * (x_relay - x1);
  const auto F2 = charge * (x2 - x_relay);

  const auto i1 = fi1.template as<uint32_t>();
  const auto i2 = fi2.template as<uint32_t>();

  const auto W1 = value_type { 0.5 } * (x1 + x_relay) - fi1;
  const auto W2 = value_type { 0.5 } * (x2 + x_relay) - fi2;

  const auto [Fx1, Fy1, Fz1] = F1.data;
  const auto [Fx2, Fy2, Fz2] = F2.data;
  const auto [Wx1, Wy1, Wz1] = W1.data;
  const auto [Wx2, Wy2, Wz2] = W2.data;

  const auto store_current = [&](const Vec3i& index, const Vec3v& current) {
    const auto si  = index.template as<runko::index_t>();
    auto* const Jx = &thrust::raw_reference_cast(Jmds[si.data][0]);
    auto* const Jy = &thrust::raw_reference_cast(Jmds[si.data][1]);
    auto* const Jz = &thrust::raw_reference_cast(Jmds[si.data][2]);

    sstd::atomic_add(Jx, current[0]);
    sstd::atomic_add(Jy, current[1]);
    sstd::atomic_add(Jz, current[2]);
  };

  static constexpr auto one = value_type { 1 };

  store_current(
    i1,
    Vec3v(
      Fx1 * (one - Wy1) * (one - Wz1),
      Fy1 * (one - Wx1) * (one - Wz1),
      Fz1 * (one - Wx1) * (one - Wy1)));

  store_current(
    i2,
    Vec3v(
      Fx2 * (one - Wy2) * (one - Wz2),
      Fy2 * (one - Wx2) * (one - Wz2),
      Fz2 * (one - Wx2) * (one - Wy2)));
  store_current(
    i1 + Vec3i(1, 0, 0),
    Vec3v(0, Fy1 * Wx1 * (one - Wz1), Fz1 * Wx1 * (one - Wy1)));
  store_current(
    i2 + Vec3i(1, 0, 0),
    Vec3v(0, Fy2 * Wx2 * (one - Wz2), Fz2 * Wx2 * (one - Wy2)));
  store_current(
    i1 + Vec3i(0, 1, 0),
    Vec3v(Fx1 * Wy1 * (one - Wz1), 0, Fz1 * (one - Wx1) * Wy1));
  store_current(
    i2 + Vec3i(0, 1, 0),
    Vec3v(Fx2 * Wy2 * (one - Wz2), 0, Fz2 * (one - Wx2) * Wy2));
  store_current(
    i1 + Vec3i(0, 0, 1),
    Vec3v(Fx1 * (one - Wy1) * Wz1, Fy1 * (one - Wx1) * Wz1, 0));
  store_current(
    i2 + Vec3i(0, 0, 1),
    Vec3v(Fx2 * (one - Wy2) * Wz2, Fy2 * (one - Wx2) * Wz2, 0));
  store_current(i1 + Vec3i(0, 1, 1), Vec3v(Fx1 * Wy1 * Wz1, 0, 0));
  store_current(i2 + Vec3i(0, 1, 1), Vec3v(Fx2 * Wy2 * Wz2, 0, 0));
  store_current(i1 + Vec3i(1, 0, 1), Vec3v(0, Fy1 * Wx1 * Wz1, 0));
  store_current(i2 + Vec3i(1, 0, 1), Vec3v(0, Fy2 * Wx2 * Wz2, 0));
  store_current(i1 + Vec3i(1, 1, 0), Vec3v(0, 0, Fz1 * Wx1 * Wy1));
  store_current(i2 + Vec3i(1, 1, 0), Vec3v(0, 0, Fz2 * Wx2 * Wy2));
}

/// Reflects the particles of one container that crossed the wall during the
/// last push and removes those behind it that did not; corrects J for both.
///
/// deposit_current has already put the straight path x1 -> x2 of every particle
/// into J. For a particle behind the wall that path is cancelled; a reflected
/// particle then deposits its true path x1 -> x_col -> x_refl, which stays in
/// front of the wall. Positions are in lattice coordinates (origin at the
/// corner of the halo), as in the depositer.
void
  reflect_at_wall(
    pic::ParticleContainer& particles,
    const reflector_wall& wall,
    const auto Jmds,
    const Vec3v origo,
    const value_type c)
{
  const auto pos_mds = particles.pos_mds();
  const auto vel_mds = particles.vel_mds();
  const auto ids_mds = particles.ids_mds();

  const value_type charge    = static_cast<value_type>(particles.args().charge);
  const value_type betawall  = wall.betawall;
  const value_type gammawall = wall.gammawall;

  // Wall location now and at the start of the lap.
  const value_type wall1 = wall.walloc - origo(0);
  const value_type wall0 = wall1 - betawall * c;

  tyvi::mdgrid_work {}
    .for_each_index(
      pos_mds,
      [=](const auto idx) {
        if(ids_mds[idx][] == runko::dead_prtc_id) { return; }

        const Vec3v x2 = Vec3v(pos_mds[idx]) - origo;
        if(x2(0) >= wall1) { return; }  // in front of the wall

        // x1 is computed as in particle_current_zigzag_1st.c++,
        // so that the cancellation below is exact.
        const Vec3v u           = Vec3v(vel_mds[idx]);
        const value_type gam    = sstd::sqrt(1.0f + dot(u, u));
        const value_type invgam = 1.0f / gam;
        const Vec3v x1          = x2 - c * invgam * u;

        zigzag_1st_deposit_atomic(Jmds, x1, x2, -charge);

        // Fraction of the lap at which the particle met the wall.
        const value_type dt =
          sstd::abs((x1(0) - wall0) / (betawall * c - c * u(0) * invgam + EPS));

        // Behind the wall without crossing it during the last push: remove.
        if(not(wall0 - x1(0) <= c and dt <= 1.0f)) {
          ids_mds[idx][] = runko::dead_prtc_id;
          return;
        }

        const Vec3v x_col = x1 + c * dt * invgam * u;

        // Reflect u_x in the wall frame (u_x -> -u_x for a stationary wall).
        const value_type ux_new =
          gammawall * gammawall * gam *
          (2.0f * betawall - u(0) * invgam * (1.0f + betawall * betawall));
        const Vec3v u_new(ux_new, u(1), u(2));
        const value_type invgam_new = 1.0f / sstd::sqrt(1.0f + dot(u_new, u_new));

        // Remaining fraction of the lap after the collision.
        const value_type dt_refl =
          sstd::min(1.0f, sstd::abs((x2(0) - x_col(0)) / (x2(0) - x1(0) + EPS)));
        const Vec3v x_refl = x_col + c * dt_refl * invgam_new * u_new;

        zigzag_1st_deposit_atomic(Jmds, x1, x_col, charge);
        zigzag_1st_deposit_atomic(Jmds, x_col, x_refl, charge);

        pos_mds[idx][0] = x_refl(0) + origo(0);
        pos_mds[idx][1] = x_refl(1) + origo(1);
        pos_mds[idx][2] = x_refl(2) + origo(2);
        vel_mds[idx][0] = ux_new;
      })
    .wait();
}

}  // namespace

void
  reflector_wall::update_prtcls(
    simulation_context& sim,
    const std::span<const reflector_wall> walls)
{
  const auto cfl = static_cast<value_type>(sim.config.template get_or_throw<double>("cfl"));

  for(auto&& [_, yee, particles, idx]: sim.template view_tiles<
                                       emf::YeeLattice,
                                       pic::particle_containers,
                                       const cartesian_index<3>,
                                       local_tile_tag>()) {

    const auto gc   = global_coordinates(sim, idx.template as<double>().data);
    const auto mins = gc.mins();
    const auto maxs = gc.maxs();

    // A particle moves at most cfl per lap, so a wall further than that
    // from the tile can not have been crossed by its particles.
    const auto wall_is_in_tile = [&](const reflector_wall& w) {
      return w.walloc >= static_cast<value_type>(mins[0]) - cfl &&
             w.walloc <= static_cast<value_type>(maxs[0]);
    };

    const auto origo = Vec3v(static_cast<value_type>(mins[0]) - emf::halo_size,
                             static_cast<value_type>(mins[1]) - emf::halo_size,
                             static_cast<value_type>(mins[2]) - emf::halo_size);

    for(const auto& wall: walls) {
      if(not wall_is_in_tile(wall)) { continue; }

      for(auto& [_, pbuff]: particles) {
        reflect_at_wall(pbuff, wall, yee.mds_J(), origo, cfl);
      }
    }
  }
}

void
  reflector_wall::advance(simulation_context& sim, const std::span<reflector_wall> walls)
{
  const auto cfl = sim.config.template get_or_throw<double>("cfl");
  for(auto& wall: walls) { wall.walloc += wall.betawall * static_cast<value_type>(cfl); }
}

void
  reflector_wall::bind(pybind11::module& m)
{
  namespace py = pybind11;
  using vt     = reflector_wall::value_type;

  py::class_<reflector_wall>(m, "reflector_wall", "Reflecting wall for particles.")
    .def(
      py::init([](vt walloc, vt betawall, vt gammawall) {
        return reflector_wall { walloc, betawall, gammawall };
      }),
      py::kw_only(),
      py::arg("walloc"),
      py::arg("betawall")  = vt { 0 },
      py::arg("gammawall") = vt { 1 })
    .def_readwrite("walloc", &reflector_wall::walloc)
    .def_readwrite("betawall", &reflector_wall::betawall)
    .def_readwrite("gammawall", &reflector_wall::gammawall);
}

}  // namespace runko
