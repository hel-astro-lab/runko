// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/pic/reflector_wall.h"

#include "runko/emf/yee_lattice.h"
#include "runko/pic/particle.h"
#include "runko/tools/vector.h"
#include "tyvi/mdgrid.h"
#include "tyvi/sstd.h"

#include <algorithm>
#include <cstdint>
#include <ranges>

namespace {

using value_type = pic::ParticleContainer::value_type;
using Vec3       = toolbox::Vec3<value_type>;
using Vec3uz     = toolbox::Vec3<uint32_t>;
using toolbox::dot;

constexpr value_type EPS = 1e-10f;

}  // namespace


namespace pic {

/// Atomic zigzag current deposit for a single-particle sub-trajectory x1 → x2.
///
/// x1 and x2 are in lattice-local coordinates (relative to lattice origin).
/// Mirrors the atomic variant in particle_current_zigzag_1st.c++:276-329.
template<typename Jmds_t>
__attribute__((always_inline)) constexpr void
  zigzag_deposit_single(
    const Jmds_t Jmds,
    const Vec3 x1,
    const Vec3 x2,
    const value_type charge)
{
  const auto fi1 = Vec3(sstd::floor(x1(0)), sstd::floor(x1(1)), sstd::floor(x1(2)));
  const auto fi2 = Vec3(sstd::floor(x2(0)), sstd::floor(x2(1)), sstd::floor(x2(2)));

  // Relay point: branchless min/max (no lambda return → SIMD-safe)
  const auto relay = [&](const uint32_t j) {
    const auto a = sstd::min(fi1(j), fi2(j)) + value_type { 1 };
    const auto b =
      sstd::max(sstd::max(fi1(j), fi2(j)), value_type { 0.5 } * (x1(j) + x2(j)));
    return sstd::min(a, b);
  };

  const auto x_relay = Vec3(relay(0), relay(1), relay(2));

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

  const auto store_current = [&](const Vec3uz& index, const Vec3& current) {
    const auto si  = index.template as<uint32_t>();
    auto* const Jx = &thrust::raw_reference_cast(Jmds[si.data][0]);
    auto* const Jy = &thrust::raw_reference_cast(Jmds[si.data][1]);
    auto* const Jz = &thrust::raw_reference_cast(Jmds[si.data][2]);

    sstd::atomic_add(Jx, current[0]);
    sstd::atomic_add(Jy, current[1]);
    sstd::atomic_add(Jz, current[2]);
  };

  static constexpr auto one = value_type { 1 };

  // clang-format off
  store_current(i1,                   Vec3(Fx1*(one - Wy1)*(one - Wz1),
                                           Fy1*(one - Wx1)*(one - Wz1),
                                           Fz1*(one - Wx1)*(one - Wy1)));
  store_current(i2,                   Vec3(Fx2*(one - Wy2)*(one - Wz2),
                                           Fy2*(one - Wx2)*(one - Wz2),
                                           Fz2*(one - Wx2)*(one - Wy2)));
  store_current(i1 + Vec3uz(1, 0, 0), Vec3(0,
                                           Fy1*Wx1*(one - Wz1),
                                           Fz1*Wx1*(one - Wy1)));
  store_current(i2 + Vec3uz(1, 0, 0), Vec3(0,
                                           Fy2*Wx2*(one - Wz2),
                                           Fz2*Wx2*(one - Wy2)));
  store_current(i1 + Vec3uz(0, 1, 0), Vec3(Fx1*Wy1*(one - Wz1),
                                           0,
                                           Fz1*(one - Wx1)*Wy1));
  store_current(i2 + Vec3uz(0, 1, 0), Vec3(Fx2*Wy2*(one - Wz2),
                                           0,
                                           Fz2*(one - Wx2)*Wy2));
  store_current(i1 + Vec3uz(0, 0, 1), Vec3(Fx1*(one - Wy1)*Wz1,
                                           Fy1*(one - Wx1)*Wz1,
                                           0));
  store_current(i2 + Vec3uz(0, 0, 1), Vec3(Fx2*(one - Wy2)*Wz2,
                                           Fy2*(one - Wx2)*Wz2,
                                           0));
  store_current(i1 + Vec3uz(0, 1, 1), Vec3(Fx1*Wy1*Wz1, 0, 0));
  store_current(i2 + Vec3uz(0, 1, 1), Vec3(Fx2*Wy2*Wz2, 0, 0));
  store_current(i1 + Vec3uz(1, 0, 1), Vec3(0, Fy1*Wx1*Wz1, 0));
  store_current(i2 + Vec3uz(1, 0, 1), Vec3(0, Fy2*Wx2*Wz2, 0));
  store_current(i1 + Vec3uz(1, 1, 0), Vec3(0, 0, Fz1*Wx1*Wy1));
  store_current(i2 + Vec3uz(1, 1, 0), Vec3(0, 0, Fz2*Wx2*Wy2));
  // clang-format on
}


/// Reflect particles behind the wall and deposit correction currents.
///
/// For each particle behind the wall: unwind to pre-push position, find the
/// collision point, reflect ux (relativistic Lorentz boost for moving walls),
/// and advance to the reflected position. Dual correction currents (+q real
/// path, -q cancellation) are deposited into correction_J so that no net
/// current remains behind the wall after the normal deposit pass.
void
  ParticleContainer::reflect_at_wall(
    const reflector_wall& wall,
    runko::VecGrid<emf::YeeLattice::value_type>& correction_J,
    const std::array<value_type, 3> lattice_origo_coordinates,
    const double cfl)
{
  const auto pos_mds = pos_.mds();
  const auto vel_mds = vel_.mds();
  const auto ids_mds = ids_.mds();
  const auto Jmds    = correction_J.mds();

  const value_type walloc    = wall.walloc;
  const value_type betawall  = wall.betawall;
  const value_type gammawall = wall.gammawall;
  const value_type charge    = static_cast<value_type>(charge_);
  const value_type c         = static_cast<value_type>(cfl);

  // previous wall location
  const value_type walloc0 = walloc - betawall * c;

  const auto origo = Vec3(lattice_origo_coordinates);

  tyvi::mdgrid_work {}
    .for_each_index(
      pos_mds,
      [=](const auto idx) {
        if(ids_mds[idx][] == runko::dead_prtc_id) { return; }

        // Branchless reflector wall: all particles execute the full
        // computation; float masks zero out effects for non-affected particles.
        //
        // Position convention:
        //   pos_1    = current post-push position (may be behind wall)
        //   pos_0    = unwound pre-push position (start of timestep)
        //   pos_col  = wall collision point
        //   pos_refl = final reflected position (in front of wall)
        const Vec3 pos_1        = Vec3(pos_mds[idx]);
        const Vec3 u            = Vec3(vel_mds[idx]);
        const value_type gam    = sstd::sqrt(1.0f + dot(u, u));
        const value_type invgam = 1.0f / gam;

        // finite float32 rounding safe start of a step, as in particle_current_zigzag_1st.c++
        const Vec3 ones = Vec3(1, 1, 1);

        // pos_0 = pos_1 - c * invgam * u
        const Vec3 pos_0 = (pos_1 + (ones - c * invgam * u)) - ones;

        // --- masks (0.0f or 1.0f) ---
        // mask_skip: particle is in front of wall (no action needed)
        const value_type mask_skip = (pos_1(0) >= walloc) ? 1.0f : 0.0f;

        // close_enough: pre-push position was within c of the wall
        const value_type mask_close = (walloc0 - pos_0(0) <= c) ? 1.0f : 0.0f;

        // time fraction to wall crossing
        const value_type denom = betawall * c - c * u(0) * invgam;
        const value_type dt    = sstd::abs((pos_0(0) - walloc0) / (denom + EPS));

        // crossed: particle genuinely crossed the wall this timestep
        const value_type mask_crossed = (dt <= 1.0f) ? 1.0f : 0.0f;

        // composite masks (mutually exclusive, sum to 1)
        const value_type mask_refl = (1.0f - mask_skip) * mask_close * mask_crossed;
        const value_type mask_park = (1.0f - mask_skip) - mask_refl;

        // collision point (3D)
        const Vec3 pos_col = pos_0 + c * dt * invgam * u;

        // reflect x-velocity (general Lorentz boost; reduces to -ux when
        // betawall=0, gammawall=1)
        const value_type ux_new =
          gammawall * gammawall * gam *
          (2.0f * betawall - u(0) * invgam * (1.0f + betawall * betawall));

        const Vec3 u_new(ux_new, u(1), u(2));
        const value_type gam_new    = sstd::sqrt(1.0f + dot(u_new, u_new));
        const value_type invgam_new = 1.0f / gam_new;

        // reflected time fraction: remaining portion after collision
        const value_type dt_refl = sstd::min(
          1.0f,
          sstd::abs((pos_1(0) - pos_col(0)) / (pos_1(0) - pos_0(0) + EPS)));

        // new position after reflection
        const Vec3 pos_refl = pos_col + c * dt_refl * invgam_new * u_new;

        // --- safe current deposits with coordinate blending ---
        // For non-reflected particles, pos_col may be out-of-bounds.
        // Blend coordinates so non-reflected particles use p1l (always
        // valid in-tile), and zero the charge to produce no current.
        const Vec3 p1l = pos_1 - origo;

        // +q deposit: real current from pos_0 to pos_col
        const Vec3 dep_fwd_from = p1l + mask_refl * (pos_0 - pos_1);
        const Vec3 dep_fwd_to   = p1l + mask_refl * (pos_col - pos_1);
        zigzag_deposit_single(Jmds, dep_fwd_from, dep_fwd_to, mask_refl * charge);

        // -q deposit: cancel behind-wall current

        // x1_deposit = pos_refl - c * invgam_new * u_new
        const Vec3 x1_deposit   = (pos_refl + (ones - c * invgam_new * u_new)) - ones;
        const Vec3 dep_rev_from = p1l + mask_refl * (x1_deposit - pos_1);
        const Vec3 dep_rev_to   = p1l + mask_refl * (pos_col - pos_1);
        zigzag_deposit_single(Jmds, dep_rev_from, dep_rev_to, mask_refl * (-charge));

        // --- final blending ---
        // Only reflected particles update pos/vel; skip and park leave pos_1/u
        // untouched. Park particles (behind-wall artifacts that didn't cross
        // this step) are tagged as dead below so every downstream kernel —
        // push, current deposit, sort, IO — skips them cleanly.
        pos_mds[idx][0] = (1.0f - mask_refl) * pos_1(0) + mask_refl * pos_refl(0);
        pos_mds[idx][1] = (1.0f - mask_refl) * pos_1(1) + mask_refl * pos_refl(1);
        pos_mds[idx][2] = (1.0f - mask_refl) * pos_1(2) + mask_refl * pos_refl(2);
        vel_mds[idx][0] = (1.0f - mask_refl) * u(0) + mask_refl * ux_new;

        if(mask_park > 0.5f) { ids_mds[idx][] = runko::dead_prtc_id; }
      })
    .wait();
}

}  // namespace pic
