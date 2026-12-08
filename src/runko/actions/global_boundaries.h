// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "runko/boundaries_common.h"
#include "runko/communication_common.h"
#include "runko/simulation_context.h"

namespace runko {

struct absorbing_boundaries {
  std::vector<absorbing_boundary> boundaries;

  // TODO: add operator== and check for dublicates in pyactions.c++/add_tiles.
  // emf::antennas, emf::boundary_conditions and pic::reflectors for example..
};

/// Registers the given absorbing boundary as a context variable absorbing_boundaries.
void register_absorbing_boundary(
  runko::simulation_context&,
  const runko::absorbing_boundary&);

/// Apply registered absorbing boundaries to the specified field in local tiles.
void apply_absorbing_boundaries_to_fields(
  runko::simulation_context&,
  const runko::comm_mode);

/// Apply registered absorbing boundaries to particles in local tiles.
void apply_absorbing_boundaries_to_particles(runko::simulation_context&);


}  // namespace runko
