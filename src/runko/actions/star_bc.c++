// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/actions/star_bc.h"

#include "runko/comm/cartesian_grid.h"
#include "runko/coords.h"
#include "runko/emf/common.h"
#include "runko/emf/yee_lattice.h"
#include "tyvi/execution.h"
#include "tyvi/mdgrid.h"

#include <array>
#include <cstddef>
#include <format>
#include <stdexcept>
#include <tuple>

namespace runko {

namespace ta = tyvi::actions;
namespace te = tyvi::exec;

namespace {

using namespace runko::star;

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
    const global_coordinates_closure<3>& coords,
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
            static_cast<emf::YeeLattice::value_type>(blend * target(c, x, y, z) + (1 - blend) * F);
        }
      })
    .wait();
}

/// prototype: Star.update_e_bcs
void
  update_e_bcs(
    emf::YeeLattice& yee,
    const star_bc& s,
    const global_coordinates_closure<3>& coords,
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
    emf::YeeLattice& yee,
    const star_bc& s,
    const global_coordinates_closure<3>& coords,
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
  register_star_bc(simulation_context& sim, const star_bc& bc)
{
  std::ignore = sim.set_context_variable(star_boundary_conditions {});
  auto& bcs   = sim.get_context_variable<star_boundary_conditions>();
  bcs.stars.push_back(bc);
}

ta::sexpr_sender
  apply_star_bcs(simulation_context& x, const comm_mode y, const double lap)
{
  if(not x.has_context_variable<star_boundary_conditions>()) {
    return te::just(ta::null);
  }
  if(y != comm_mode::emf_E and y != comm_mode::emf_B) {
    throw std::runtime_error { std::format(
      "apply_star_bcs does not support given communication mode: {} "
      "(only emf_E and emf_B)",
      y) };
  }
  const auto cfl = x.config.template get_or_throw<double>("cfl");
  const auto& bcs = x.get_context_variable<star_boundary_conditions>();

  return te::just() | te::then([&x, &bcs, y, cfl, lap] {
           for(auto&& [_, yee, idx]: x.view_tiles<
                                     emf::YeeLattice,
                                     cartesian_index<3>,
                                     local_tile_tag>()) {

             const auto coords = global_coordinates(x, idx.template as<double>().data);

             for(const auto& s: bcs.stars) {
               if(y == comm_mode::emf_E) {
                 update_e_bcs(yee, s, coords, cfl, lap);
               } else {
                 update_b_bcs(yee, s, coords, cfl, lap);
               }
             }
           }

           return ta::null;
         });
}

}  // namespace runko
