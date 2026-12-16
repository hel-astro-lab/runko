// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/actions/star_bc.h"

#include "runko/emf/common.h"
#include "runko/emf/yee_lattice.h"
#include "tyvi/mdgrid.h"

#include <array>
#include <cstddef>
#include <format>
#include <stdexcept>

namespace emf {

namespace {

/// Offsets (in cells) of the staggered Yee lattice positions of the x, y and z
/// components, relative to the lattice point (i, j, k). (prototype: h in Star)
using yee_offsets = std::array<std::array<double, 3>, 3>;

constexpr yee_offsets pos_edges = { { { 0.5, 0.0, 0.0 },  // Ex
                                      { 0.0, 0.5, 0.0 },  // Ey
                                      { 0.0, 0.0, 0.5 } } };  // Ez

constexpr yee_offsets pos_faces = { { { 0.0, 0.5, 0.5 },  // Bx
                                      { 0.5, 0.0, 0.5 },  // By
                                      { 0.5, 0.5, 0.0 } } };  // Bz

/// F = blend * target + (1 - blend) * F, with blend = shape(r, r_thr, delta) cut at
/// r = star_n. mds spans the whole lattice including halo.
///
/// target(c, x, y, z) gives component c at (x, y, z) relative to the star centre;
/// it is captured by value in the kernel, so it must only capture values.
void
  blend_fields(
    const auto mds,
    const star_bc& s,
    const runko::global_coordinates_closure<3>& coords,
    const yee_offsets& offsets,
    const double r_thr,
    const double delta,
    const auto target)
{
  const auto co  = coords;
  const auto off = offsets;
  const auto cen = vec3 { s.cen[0], s.cen[1], s.cen[2] };
  const auto n   = star_n(s);

  tyvi::mdgrid_work {}
    .for_each_index(
      mds,
      [=](const auto idx) {
        // The loop is over all indices (including halo) but the global coordinate
        // map is defined s.t. (0, 0, 0) is located at the corner of the non-halo
        // region.
        const auto i = static_cast<double>(idx[0]) - emf::halo_size;
        const auto j = static_cast<double>(idx[1]) - emf::halo_size;
        const auto k = static_cast<double>(idx[2]) - emf::halo_size;

        for(auto c = 0uz; c < 3uz; ++c) {
          const auto p = co(i + off[c][0], j + off[c][1], k + off[c][2]);
          const auto x = p[0] - cen[0];
          const auto y = p[1] - cen[1];
          const auto z = p[2] - cen[2];
          const auto r = sstd::sqrt(x * x + y * y + z * z);
          if(r >= n) { continue; }

          const auto blend = shape(r, r_thr, delta);
          const auto F     = static_cast<double>(mds[idx][c]);
          mds[idx][c] =
            static_cast<YeeLattice::value_type>(blend * target(c, x, y, z) + (1 - blend) * F);
        }
      })
    .wait();
}

/// prototype: Star.update_e_bcs
void
  update_e_bcs(
    YeeLattice& yee,
    const star_bc& s,
    const runko::global_coordinates_closure<3>& coords,
    const double cfl,
    const double lap)
{
  const auto mu    = star_mu(s, star_Omega(s, cfl), lap);
  const auto mudot = star_mudot(s, mu);
  const auto sc    = s;
  const auto rad_e_thr = static_cast<double>(s.rad_star);

  blend_fields(
    yee.mds_E(),
    s,
    coords,
    pos_edges,
    rad_e_thr,
    s.delta_e,
    [=](const std::size_t c, const double x, const double y, const double z) {
      return e_cor(sc, mu, mudot, c, x, y, z);
    });
}

/// prototype: Star.update_b_bcs
void
  update_b_bcs(
    YeeLattice& yee,
    const star_bc& s,
    const runko::global_coordinates_closure<3>& coords,
    const double cfl,
    const double lap)
{
  const auto mu        = star_mu(s, star_Omega(s, cfl), lap);
  const auto sc        = s;
  const auto rad_b_thr = static_cast<double>(s.rad_star) - s.b_depth;

  blend_fields(
    yee.mds_B(),
    s,
    coords,
    pos_faces,
    rad_b_thr,
    s.delta_b,
    [=](const std::size_t c, const double x, const double y, const double z) {
      return b_dip(sc, mu, c, x, y, z);
    });
}

}  // namespace

void
  apply_star_bc(
    YeeLattice& yee,
    const star_bc& s,
    const runko::global_coordinates_closure<3>& coords,
    const runko::comm_mode mode,
    const double cfl,
    const double lap)
{
  switch(mode) {
    case runko::comm_mode::emf_E: update_e_bcs(yee, s, coords, cfl, lap); break;
    case runko::comm_mode::emf_B: update_b_bcs(yee, s, coords, cfl, lap); break;
    default:
      throw std::runtime_error { std::format(
        "apply_star_bc does not support given communication mode: {} "
        "(only emf_E and emf_B)",
        mode) };
  }
}

}  // namespace emf
