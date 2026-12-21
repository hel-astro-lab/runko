// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/bcs/edge.h"

#include "runko/comm/cartesian_grid.h"
#include "runko/coords.h"
#include "runko/emf/common.h"
#include "runko/emf/yee_lattice.h"
#include "tyvi/mdgrid.h"
#include "tyvi/mdspan.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <optional>
#include <tuple>

namespace runko {

namespace {

/// Number of non-halo cells of the tile in the edge region,
/// counted from the tile boundary on bc.side; nullopt if the tile is outside it.
std::optional<std::size_t>
  edge_width(
    const edge_region& bc,
    const global_coordinates_closure<3>& tile_coords,
    const std::array<std::size_t, 3>& tile_extents)
{
  const auto d        = bc.direction;
  const auto tile_min = static_cast<edge_region::value_type>(tile_coords.mins()[d]);
  const auto tile_max = static_cast<edge_region::value_type>(tile_coords.maxs()[d]);
  const auto Nd       = tile_extents[d];

  if(bc.side == 0) {
    if(bc.position <= tile_min) return std::nullopt;
    if(bc.position >= tile_max) return Nd;
    return static_cast<std::size_t>(bc.position - tile_min) + 1;
  } else {
    if(bc.position >= tile_max) return std::nullopt;
    if(bc.position <= tile_min) return Nd;
    return Nd - static_cast<std::size_t>(bc.position - tile_min);
  }
}

/// Sets the components of one field (E, B or J) selected by mask to (vx, vy, vz)
/// in the edge region of every bc, in every local tile.
///
/// mds_of(yee) returns the mdspan of the field including halo;
/// mask, vx, vy and vz point to the corresponding members of edge_region.
void
  set_in_edge_regions(
    simulation_context& sim,
    const std::span<const edge_region> bcs,
    const auto mds_of,
    std::uint8_t edge_region::* const mask,
    edge_region::value_type edge_region::* const vx,
    edge_region::value_type edge_region::* const vy,
    edge_region::value_type edge_region::* const vz)
{
  constexpr auto h = emf::halo_size;

  for(auto&& [_, yee, idx]:
      sim.view_tiles<emf::YeeLattice, cartesian_index<3>, local_tile_tag>()) {
    const auto coords = global_coordinates(sim, idx.template as<double>().data);
    const auto dims   = yee.extents_with_halo();

    for(const auto& bc: bcs) {
      const auto width = edge_width(bc, coords, yee.extents_wout_halo());
      if(not width or width.value() == 0) { continue; }

      const auto d  = bc.direction;
      const auto Nd = yee.extents_wout_halo()[d];
      const auto w  = std::min(width.value(), Nd);

      // Whole lattice (with halo) in the other directions.
      auto range = [&](const std::size_t dim) -> std::tuple<std::size_t, std::size_t> {
        if(dim != d) return { 0uz, dims[dim] };
        if(bc.side == 0) return { 0uz, h + w };
        return { h + Nd - w, dims[dim] };
      };

      const auto region = std::submdspan(mds_of(yee), range(0), range(1), range(2));

      const auto m = bc.*mask;
      const auto x = bc.*vx;
      const auto y = bc.*vy;
      const auto z = bc.*vz;

      tyvi::mdgrid_work {}
        .for_each_index(
          region,
          [=](const auto i) {
            if(m & 1u) region[i][0] = x;
            if(m & 2u) region[i][1] = y;
            if(m & 4u) region[i][2] = z;
          })
        .wait();
    }
  }
}

}  // namespace

void
  edge_region::update_e(simulation_context& sim, const std::span<const edge_region> bcs)
{
  set_in_edge_regions(
    sim,
    bcs,
    [](emf::YeeLattice& yee) { return yee.mds_E(); },
    &edge_region::E_components,
    &edge_region::Ex,
    &edge_region::Ey,
    &edge_region::Ez);
}

void
  edge_region::update_b(simulation_context& sim, const std::span<const edge_region> bcs)
{
  set_in_edge_regions(
    sim,
    bcs,
    [](emf::YeeLattice& yee) { return yee.mds_B(); },
    &edge_region::B_components,
    &edge_region::Bx,
    &edge_region::By,
    &edge_region::Bz);
}

void
  edge_region::update_j(simulation_context& sim, const std::span<const edge_region> bcs)
{
  set_in_edge_regions(
    sim,
    bcs,
    [](emf::YeeLattice& yee) { return yee.mds_J(); },
    &edge_region::J_components,
    &edge_region::Jx,
    &edge_region::Jy,
    &edge_region::Jz);
}

void
  edge_region::bind(pybind11::module& m)
{
  namespace py = pybind11;
  using vt     = edge_region::value_type;

  py::class_<edge_region>(m, "edge_region", "Sets E, B and J to fixed values in an edge region.")
    .def(
      py::init([](
                 std::uint8_t direction,
                 std::uint8_t side,
                 vt position,
                 vt Ex,
                 vt Ey,
                 vt Ez,
                 vt Bx,
                 vt By,
                 vt Bz,
                 vt Jx,
                 vt Jy,
                 vt Jz,
                 std::uint8_t E_components,
                 std::uint8_t B_components,
                 std::uint8_t J_components) {
        return edge_region { direction, side, position,     Ex,           Ey,
                         Ez,        Bx,   By,           Bz,           Jx,
                         Jy,        Jz,   E_components, B_components, J_components };
      }),
      py::kw_only(),
      py::arg("direction")    = std::uint8_t { 0 },
      py::arg("side")         = std::uint8_t { 0 },
      py::arg("position")     = vt { 0 },
      py::arg("Ex")           = vt { 0 },
      py::arg("Ey")           = vt { 0 },
      py::arg("Ez")           = vt { 0 },
      py::arg("Bx")           = vt { 0 },
      py::arg("By")           = vt { 0 },
      py::arg("Bz")           = vt { 0 },
      py::arg("Jx")           = vt { 0 },
      py::arg("Jy")           = vt { 0 },
      py::arg("Jz")           = vt { 0 },
      py::arg("E_components") = std::uint8_t { 0b111 },
      py::arg("B_components") = std::uint8_t { 0b111 },
      py::arg("J_components") = std::uint8_t { 0b111 })
    .def_readwrite("direction", &edge_region::direction)
    .def_readwrite("side", &edge_region::side)
    .def_readwrite("position", &edge_region::position)
    .def_readwrite("Ex", &edge_region::Ex)
    .def_readwrite("Ey", &edge_region::Ey)
    .def_readwrite("Ez", &edge_region::Ez)
    .def_readwrite("Bx", &edge_region::Bx)
    .def_readwrite("By", &edge_region::By)
    .def_readwrite("Bz", &edge_region::Bz)
    .def_readwrite("Jx", &edge_region::Jx)
    .def_readwrite("Jy", &edge_region::Jy)
    .def_readwrite("Jz", &edge_region::Jz)
    .def_readwrite("E_components", &edge_region::E_components)
    .def_readwrite("B_components", &edge_region::B_components)
    .def_readwrite("J_components", &edge_region::J_components);
}

}  // namespace runko
