// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

/// A BC is a struct listed in bc_types. Instances are registered from Python
/// with tile.register_bc(bc) and kept, in registration order, in the context
/// variable registered_bcs<BC>.
///
/// BC functionality is defined by hooks:
///   static void update_b(simulation_context&, std::span<const BC>);
///   static void update_e(simulation_context&, std::span<const BC>);
///   static void update_j(simulation_context&, std::span<const BC>);
///   static void add_j(simulation_context&, std::span<const BC>);
///   static void update_prtcls(simulation_context&, std::span<const BC>);
///   static void advance(simulation_context&, std::span<BC>);
///
/// A hook that is not declared is skipped.
///
/// The lap function decides where the hooks run:
///   update_b       apply_bcs(emf_B)         after push_half_b
///   update_e       apply_bcs(emf_E)         after push_e and/or add_current
///   update_j       apply_bcs(emf_J)         after J is exchanged and/or filtered
///   add_j          add_bcs_j                once, before add_current
///   update_prtcls  apply_bcs(pic_particle)  after deposit_current, before particle and J comm
///   advance        advance_bcs              once, at the end of the lap
///
/// update_* hooks set values and may run more than once per lap;
/// add_j adds to J and must run exactly once.
/// update_prtcls sees J holding the current of the unmodified particles,
/// so a hook that moves or removes particles corrects J itself.
///
/// Hooks act on local tiles; the halo is synced by the comm_local / comm_external that follow them.

#include "runko/bcs/antenna.h"
#include "runko/bcs/edge.h"
#include "runko/bcs/reflector.h"
#include "runko/bcs/star.h"
#include "runko/communication_common.h"
#include "runko/simulation_context.h"
#include "runko/tools/algorithm.h"
#include "tyvi/actions_ast.h"

#include <tuple>
#include <type_traits>
#include <vector>

namespace runko {

/// Every boundary condition, in the order in which they are applied.
using bc_types = std::tuple<antenna_mode, reflector_wall, edge_region, star>;

/// Registered instances of BC; an entt::registry context variable.
template<typename BC>
struct registered_bcs {
  std::vector<BC> bcs;

  /// It does not matter in which order the BCs are.
  [[nodiscard]] constexpr bool operator==(const registered_bcs& other) const
  { return toolbox::same_elements(this->bcs, other.bcs); }
};

/// Calls f.template operator()<BC>() for every BC in bc_types, in order.
template<typename F>
constexpr void
  for_each_bc_type(F&& f)
{
  [&]<typename... BC>(std::type_identity<std::tuple<BC...>>) {
    (f.template operator()<BC>(), ...);
  }(std::type_identity<bc_types> {});
}

/// Registers bc, which has to hold one of bc_types.
void register_bc(simulation_context&, const tyvi::actions::atom& bc);

/// Runs the update hook of every registered BC corresponding to mode:
/// emf_E -> update_e, emf_B -> update_b, emf_J -> update_j,
/// pic_particle -> update_prtcls.
void apply_bcs(simulation_context&, comm_mode);

/// Runs the add_j hook of every registered BC.
void add_bcs_j(simulation_context&);

/// Runs the advance hook of every registered BC.
void advance_bcs(simulation_context&);

/// Removes every registered BC.
void clear_bcs(simulation_context&);

}  // namespace runko
