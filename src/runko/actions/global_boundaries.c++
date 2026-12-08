// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/actions/global_boundaries.h"

#include "runko/actions/pic.h"
#include "runko/comm/cartesian_grid.h"
#include "runko/emf/yee_lattice.h"
#include "runko/pic/particle.h"

namespace runko {

void
  register_absorbing_boundary(
    runko::simulation_context& sim,
    const runko::absorbing_boundary& bc)
{
  sim
    .get_n_set_context_variable<runko::absorbing_boundaries>(
      [](auto&&) { return runko::absorbing_boundaries { .boundaries {} }; })
    .boundaries.push_back(bc);
}

void
  apply_absorbing_boundaries_to_fields(
    runko::simulation_context& sim,
    const runko::comm_mode mode)
{
  if(not sim.has_context_variable<runko::absorbing_boundaries>()) { return; }
  const auto& bcs = sim.get_context_variable<runko::absorbing_boundaries>();

  for(auto&& [_, yee, idx]: sim.view_tiles<
                            emf::YeeLattice,
                            runko::cartesian_index<3>,
                            runko::local_tile_tag>()) {

    for(const auto& bc: bcs.boundaries) {
      yee.apply_absorbing_boundary(bc, mode /* what else? */);
    }
  }
}

void
  apply_absorbing_boundaries_to_particles(runko::simulation_context& sim)
{
  if(not sim.has_context_variable<runko::absorbing_boundaries>()) { return; }
  auto& bcs = sim.get_context_variable<runko::absorbing_boundaries>();
  if(bcs.boundaries.empty()) { return; }

  for(auto&& [tile_id, particles, idx]: sim.template view_tiles<
                                        pic::particle_containers,
                                        const runko::cartesian_index<3>>()) {


    for(const auto& bc: bcs.boundaries) {
      for(auto& [_, pbuff]: particles) {
        pbuff.apply_absorbing_boundary(bc /* What else? */);
      }
    }
  }
}


}  // namespace runko
