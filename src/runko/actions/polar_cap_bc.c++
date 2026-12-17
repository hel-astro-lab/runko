// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/actions/polar_cap_bc.h"

#include "runko/actions/pic.h"
#include "runko/comm/cartesian_grid.h"
#include "runko/coords.h"
#include "runko/emf/yee_lattice.h"
#include "tyvi/execution.h"

#include <format>
#include <stdexcept>
#include <tuple>

namespace runko {

namespace ta = tyvi::actions;
namespace te = tyvi::exec;

namespace {

// All functions below get the fields or particles of one tile, the polar cap
// parameters, the map from the tile's lattice indices to global coordinates,
// cfl and the time in laps.
//
// Field updates loop over the lattice with tyvi::mdgrid_work{}.for_each_index;
// see apply_edge_bc in emf/yee_lattice.c++ or the star boundary
// (actions/star_bc.c++ on branch feat/star-bc) for examples.

/// Sets E at the boundaries of the polar cap simulation.
///
/// TODO(physics): placeholder, does nothing. E.g. corotation E at and below the
/// stellar surface, and E at the side and top boundaries.
void
  update_e_bcs(
    [[maybe_unused]] emf::YeeLattice& yee,
    [[maybe_unused]] const polar_cap_bc& pc,
    [[maybe_unused]] const global_coordinates_closure<3>& coords,
    [[maybe_unused]] const double cfl,
    [[maybe_unused]] const double lap)
{}

/// Sets B at the boundaries of the polar cap simulation.
///
/// TODO(physics): placeholder, does nothing. E.g. the surface field at and below
/// the stellar surface, and B at the side and top boundaries.
void
  update_b_bcs(
    [[maybe_unused]] emf::YeeLattice& yee,
    [[maybe_unused]] const polar_cap_bc& pc,
    [[maybe_unused]] const global_coordinates_closure<3>& coords,
    [[maybe_unused]] const double cfl,
    [[maybe_unused]] const double lap)
{}

/// Removes particles of one species, e.g. below the stellar surface and at the
/// top (and sides) of the box.
///
/// TODO(physics): placeholder, does nothing. A particle is removed by marking its
/// id as runko::dead_prtc_id, which needs a method of ParticleContainer (its
/// particle data is private). The current of removed particles may need a
/// correction in J (see pic::correction_J in reflect_particles, actions/pic.c++).
void
  absorb_particles(
    [[maybe_unused]] pic::ParticleContainer& particles,
    [[maybe_unused]] const polar_cap_bc& pc,
    [[maybe_unused]] const global_coordinates_closure<3>& coords,
    [[maybe_unused]] const double cfl,
    [[maybe_unused]] const double lap)
{}

/// Injects particles, e.g. at the stellar surface.
///
/// TODO(physics): placeholder, does nothing. Gets all species of the tile (for
/// injecting pairs) and read access to E and B (for field-dependent injection).
/// Particles can be added with ParticleContainer::add_particles or append; ids
/// come from the tile's pic::particle_id_generator.
void
  inject_particles(
    [[maybe_unused]] pic::particle_containers& particles,
    [[maybe_unused]] const emf::YeeLattice& yee,
    [[maybe_unused]] const polar_cap_bc& pc,
    [[maybe_unused]] const global_coordinates_closure<3>& coords,
    [[maybe_unused]] const double cfl,
    [[maybe_unused]] const double lap)
{}

}  // namespace

void
  register_polar_cap_bc(simulation_context& sim, const polar_cap_bc& bc)
{
  std::ignore = sim.set_context_variable(polar_cap_boundary_conditions {});
  auto& bcs   = sim.get_context_variable<polar_cap_boundary_conditions>();
  bcs.caps.push_back(bc);
}

ta::sexpr_sender
  apply_polar_cap_bcs(simulation_context& x, const comm_mode y, const double lap)
{
  if(not x.has_context_variable<polar_cap_boundary_conditions>()) {
    return te::just(ta::null);
  }
  if(y != comm_mode::emf_E and y != comm_mode::emf_B and y != comm_mode::pic_particle) {
    throw std::runtime_error { std::format(
      "apply_polar_cap_bcs does not support given communication mode: {} "
      "(only emf_E, emf_B and pic_particle)",
      y) };
  }
  const auto cfl  = x.config.template get_or_throw<double>("cfl");
  const auto& bcs = x.get_context_variable<polar_cap_boundary_conditions>();

  return te::just() | te::then([&x, &bcs, y, cfl, lap] {
           if(y == comm_mode::pic_particle) {
             // Only tiles with particles; a no-op in a field-only simulation.
             for(auto&& [_, yee, particles, idx]: x.view_tiles<
                                                emf::YeeLattice,
                                                pic::particle_containers,
                                                cartesian_index<3>,
                                                local_tile_tag>()) {

               const auto coords = global_coordinates(x, idx.template as<double>().data);

               for(const auto& pc: bcs.caps) {
                 for(auto& [species, pbuff]: particles) {
                   absorb_particles(pbuff, pc, coords, cfl, lap);
                 }
                 inject_particles(particles, yee, pc, coords, cfl, lap);
               }
             }
             return ta::null;
           }

           for(auto&& [_, yee, idx]: x.view_tiles<
                                     emf::YeeLattice,
                                     cartesian_index<3>,
                                     local_tile_tag>()) {

             const auto coords = global_coordinates(x, idx.template as<double>().data);

             for(const auto& pc: bcs.caps) {
               if(y == comm_mode::emf_E) {
                 update_e_bcs(yee, pc, coords, cfl, lap);
               } else {
                 update_b_bcs(yee, pc, coords, cfl, lap);
               }
             }
           }

           return ta::null;
         });
}

}  // namespace runko
