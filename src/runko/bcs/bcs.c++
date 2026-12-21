// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/bcs/bcs.h"

#include "tyvi/actions_format.h"

#include <format>
#include <span>
#include <stdexcept>

namespace runko {

namespace {

/// Calls f(std::span<BC>) with the registered instances of every registered BC type.
void
  for_each_registered(simulation_context& sim, auto&& f)
{
  for_each_bc_type([&]<typename BC>() {
    if(not sim.has_context_variable<registered_bcs<BC>>()) { return; }
    f(std::span<BC>(sim.get_context_variable<registered_bcs<BC>>().bcs));
  });
}

}  // namespace

void
  register_bc(simulation_context& sim, const tyvi::actions::atom& bc)
{
  auto registered = false;
  for_each_bc_type([&]<typename BC>() {
    if(const auto x = tyvi::actions::atom_cast<BC>(bc)) {
      std::ignore = sim.set_context_variable(registered_bcs<BC> {});
      sim.get_context_variable<registered_bcs<BC>>().bcs.push_back(x.value());
      registered = true;
    }
  });

  if(not registered) {
    throw std::runtime_error { std::format(
      "register_bc: {} is not a boundary condition (see runko::bc_types).",
      bc) };
  }
}

void
  apply_bcs(simulation_context& sim, const comm_mode mode)
{
  using enum comm_mode;
  if(mode != emf_E and mode != emf_B and mode != emf_J and mode != pic_particle) {
    throw std::runtime_error { std::format(
      "apply_bcs does not support communication mode {} "
      "(only emf_E, emf_B, emf_J and pic_particle).",
      mode) };
  }

  for_each_registered(sim, [&]<typename BC>(const std::span<BC> registered) {
    const auto bcs = std::span<const BC>(registered);

    // Hooks that BC does not declare are skipped.
    if constexpr(requires { BC::update_e(sim, bcs); }) {
      if(mode == emf_E) { BC::update_e(sim, bcs); }
    }
    if constexpr(requires { BC::update_b(sim, bcs); }) {
      if(mode == emf_B) { BC::update_b(sim, bcs); }
    }
    if constexpr(requires { BC::update_j(sim, bcs); }) {
      if(mode == emf_J) { BC::update_j(sim, bcs); }
    }
    if constexpr(requires { BC::update_prtcls(sim, bcs); }) {
      if(mode == pic_particle) { BC::update_prtcls(sim, bcs); }
    }
  });
}

void
  add_bcs_j(simulation_context& sim)
{
  for_each_registered(sim, [&]<typename BC>(const std::span<BC> registered) {
    const auto bcs = std::span<const BC>(registered);
    if constexpr(requires { BC::add_j(sim, bcs); }) { BC::add_j(sim, bcs); }
  });
}

void
  advance_bcs(simulation_context& sim)
{
  for_each_registered(sim, [&]<typename BC>(const std::span<BC> bcs) {
    if constexpr(requires { BC::advance(sim, bcs); }) { BC::advance(sim, bcs); }
  });
}

void
  clear_bcs(simulation_context& sim)
{
  for_each_bc_type([&]<typename BC>() { sim.tiles.ctx().erase<registered_bcs<BC>>(); });
}

}  // namespace runko
