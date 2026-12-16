// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/actions/star_bc.h"

#include "runko/actions/pic.h"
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

/// Removes particles of one species that are inside the star or far away.
///
/// TODO(physics): placeholder, does nothing. To be decided/implemented:
///   - which particles, with r from the particle position (particle positions
///     are global coordinates, like star_bc::cen):
///       - inside the star, e.g. r < rad_star;
///       - in the outer spherical absorber, e.g. r > r_abs (prototype: Absorber),
///         so that they do not reach the periodic box faces. Needs the absorber
///         parameters (r_abs, n_abs) in star_bc, which are not there yet;
///   - how: a particle is removed by setting its id to runko::dead_prtc_id
///     (see pic/reflector_wall.c++). The public pos_mds()/vel_mds()/ids_mds() of
///     ParticleContainer are read-only, so this needs writable accessors or a
///     ParticleContainer member function in pic/;
///   - charge conservation: the current of a removed particle may need a
///     correction in J (see pic::correction_J in reflect_particles, actions/pic.c++).
void
  absorb_particles(
    [[maybe_unused]] pic::ParticleContainer& particles,
    [[maybe_unused]] const star_bc& s,
    [[maybe_unused]] const global_coordinates_closure<3>& coords,
    [[maybe_unused]] const double cfl,
    [[maybe_unused]] const double lap)
{}

/// Injects particles at the stellar surface.
///
/// TODO(physics): placeholder, does nothing. To be decided/implemented:
///   - where: e.g. in a thin shell at r = rad_star;
///   - how many: e.g. from the local fields (E.B, or the field normal to the
///     surface), read from yee (E and B are staggered, see pos_edges/pos_faces);
///   - which species: e.g. electron-positron pairs at the same position, so that
///     the injected net charge is zero (gets all species of the tile);
///   - velocity: e.g. corotation or the E x B / B^2 drift;
///   - particle ids: from the tile's pic::particle_id_generator.
void
  inject_particles(
    [[maybe_unused]] pic::particle_containers& particles,
    [[maybe_unused]] const emf::YeeLattice& yee,
    [[maybe_unused]] const star_bc& s,
    [[maybe_unused]] const global_coordinates_closure<3>& coords,
    [[maybe_unused]] const double cfl,
    [[maybe_unused]] const double lap)
{}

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
  if(y != comm_mode::emf_E and y != comm_mode::emf_B and y != comm_mode::pic_particle) {
    throw std::runtime_error { std::format(
      "apply_star_bcs does not support given communication mode: {} "
      "(only emf_E, emf_B and pic_particle)",
      y) };
  }
  const auto cfl = x.config.template get_or_throw<double>("cfl");
  const auto& bcs = x.get_context_variable<star_boundary_conditions>();

  return te::just() | te::then([&x, &bcs, y, cfl, lap] {
           if(y == comm_mode::pic_particle) {
             // Only tiles with particles; a no-op in a field-only simulation.
             for(auto&& [_, yee, particles, idx]: x.view_tiles<
                                                emf::YeeLattice,
                                                pic::particle_containers,
                                                cartesian_index<3>,
                                                local_tile_tag>()) {

               const auto coords = global_coordinates(x, idx.template as<double>().data);

               for(const auto& s: bcs.stars) {
                 for(auto& [species, pbuff]: particles) {
                   absorb_particles(pbuff, s, coords, cfl, lap);
                 }
                 inject_particles(particles, yee, s, coords, cfl, lap);
               }
             }
             return ta::null;
           }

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
