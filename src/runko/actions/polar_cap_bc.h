// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include "runko/communication_common.h"
#include "runko/simulation_context.h"
#include "tyvi/actions_ast.h"

#include <type_traits>
#include <vector>

/// Boundary conditions for a local 3D simulation of a pulsar polar cap
/// (pair discharge region above the stellar surface).
///
/// SKELETON: only the structure is in place. The parameters, the field updates
/// and the particle injection/absorption are all still to be written; see the
/// TODO comments here and in polar_cap_bc.c++.
namespace runko {

/// Parameters of the polar cap boundary conditions.
///
/// Trivially copyable (POD) so that it can be captured by value in kernels.
///
/// TODO: add the parameters, e.g.
///   - position of the stellar surface (e.g. z of the bottom of the box);
///   - polar cap axis and radius;
///   - surface field strength and direction, rotation (corotation E);
///   - widths of blending zones, depth where fields are held;
///   - what happens at the side and top boundaries (absorber parameters).
/// When adding them, also update the Python constructor in bindings/pytools.c++.
struct polar_cap_bc {};

static_assert(std::is_trivially_copyable_v<polar_cap_bc>);

/// Registered polar caps; an entt::registry context variable.
struct polar_cap_boundary_conditions {
  std::vector<polar_cap_bc> caps;
};

/// Registers a given polar_cap_bc as a entt::registry context variable.
///
/// Type of the context variable is runko::polar_cap_boundary_conditions.
void register_polar_cap_bc(simulation_context&, const polar_cap_bc&);

/// Applies registered polar cap boundary conditions to local tiles at time lap.
///
/// Supports comm_mode::emf_E (update_e_bcs), comm_mode::emf_B (update_b_bcs) and
/// comm_mode::pic_particle (absorb and inject particles; call after the particle
/// push and before current deposition).
tyvi::actions::sexpr_sender
  apply_polar_cap_bcs(simulation_context&, comm_mode, double lap);

}  // namespace runko
