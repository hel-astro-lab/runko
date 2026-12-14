// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "pybind11/functional.h"
#include "pybind11/numpy.h"
#include "pybind11/pybind11.h"
#include "pybind11/stl.h"
#include "runko/actions/emf.h"
#include "runko/actions/env.h"
#include "runko/actions/pic.h"
#include "runko/comm/cartesian_grid.h"
#include "runko/comm/pic.h"
#include "runko/communication_common.h"
#include "runko/coords.h"
#include "runko/emf/antenna.h"
#include "runko/emf/yee_lattice.h"
#include "runko/pic/reflector_wall.h"
#include "runko/runtime.h"
#include "runko/simulation_context.h"
#include "tyvi/actions_ast.h"
#include "tyvi/actions_eval.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cstddef>
#include <exception>
#include <limits>
#include <mpi.h>
#include <pika/execution.hpp>
#include <pika/init.hpp>
#include <pika/thread.hpp>
#include <print>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <tuple>
#include <vector>

namespace {

namespace py = pybind11;
namespace ta = tyvi::actions;
namespace te = tyvi::exec;
namespace rn = std::ranges;
namespace rv = std::views;

ta::sexpr
  parse_element(const py::handle &obj)
{
  if(py::isinstance<py::int_>(obj)) {
    return obj.cast<long>();
  } else if(py::isinstance<py::float_>(obj)) {
    return obj.cast<double>();
  } else if(py::isinstance<py::str>(obj)) {
    return obj.cast<std::string>();
  } else if(py::isinstance<ta::intrinsic>(obj)) {
    return obj.cast<ta::intrinsic>();
  } else if(py::isinstance<runko::symbol>(obj)) {
    return obj.cast<runko::symbol>();
  } else if(py::isinstance<runko::comm_mode>(obj)) {
    return obj.cast<runko::comm_mode>();
  } else if(py::isinstance<py::function>(obj)) {
    return obj.cast<py::function>();
  } else if(py::isinstance<emf::antenna_mode>(obj)) {
    return obj.cast<emf::antenna_mode>();
  } else if(py::isinstance<emf::edge_bc>(obj)) {
    return obj.cast<emf::edge_bc>();
  } else if(py::isinstance<pic::reflector_wall>(obj)) {
    return obj.cast<pic::reflector_wall>();
  } else if(py::isinstance<py::list>(obj)) {
    return obj.cast<py::list>();
  } else if(py::isinstance<py::tuple>(obj)) {
    const auto tup = obj.cast<py::tuple>();

    if(rn::empty(tup)) { return ta::cons(); }

    const auto n = rn::size(tup);
    auto tail    = ta::sexpr { ta::cons(parse_element(tup[n - 1uz]), ta::null) };
    for(const auto i: rv::iota(0uz, n) | rv::reverse | rv::drop(1)) {
      tail = ta::cons(parse_element(tup[i]), std::move(tail));
    }

    return tail;
  } else {
    throw std::runtime_error { "Trying to parse unsupported type." };
  }
}

void
  empty_context_eval(const py::handle &body_py)
{
  const auto body = parse_element(body_py);

  [[maybe_unused]] runko::RuntimeActivator _;

  try {
    tyvi::this_thread::sync_wait(ta::eval<runko::symbol>(body, runko::build_std_env()));
  } catch(const std::exception &e) {
    throw std::runtime_error(
      std::format("Evaluation exception in empty_context_eval: {}", e.what()));
  }
}

void
  simulation_context_eval(const py::handle &body_py, runko::simulation_context &sim)
{
  const auto body = parse_element(body_py);

  [[maybe_unused]] runko::RuntimeActivator _;

  try {
    tyvi::this_thread::sync_wait(
      ta::eval<runko::symbol>(body, runko::build_sim_env(sim)));
  } catch(const std::exception &e) {
    throw std::runtime_error(
      std::format("Evaluation exception in simulation_context_eval: {}", e.what()));
  }
}
void
  add_tile(runko::simulation_context &sim, const std::array<std::ptrdiff_t, 3> idx)
{
  const auto id = sim.tiles.create();
  sim.tiles.emplace<runko::cartesian_index<3>>(id, idx);
  sim.tiles.emplace<runko::local_tile_tag>(id);
}

void
  add_tiles(runko::simulation_context &sim, const py::handle &tiles)
{
  for(const auto &tile: tiles) {
    const auto other_id =
      tile.attr("tile_id").cast<runko::simulation_context::tile_id_type>();
    auto other_sim_py = tile.attr("sim_context");

    auto &other_sim = other_sim_py.cast<runko::simulation_context &>();

    using index_type   = runko::cartesian_index<3>;
    const auto idx_ptr = other_sim.tiles.try_get<index_type>(other_id);
    if(not idx_ptr) {
      std::runtime_error {
        "add_init_tiles: added tile does not have runko::cartesian_index<3>"
      };
    }

    const auto id = sim.tiles.create();
    sim.tiles.emplace<index_type>(id, *idx_ptr);
    sim.tiles.emplace<runko::local_tile_tag>(id);

    if(const auto yee = other_sim.tiles.try_get<emf::YeeLattice>(other_id)) {
      sim.tiles.emplace<emf::YeeLattice>(id, std::move(*yee));
    }

    if(other_sim.tiles.ctx().contains<emf::antennas>()) {
      if(sim.tiles.ctx().contains<emf::antennas>()) {
        if(not(
             sim.tiles.ctx().get<emf::antennas>() ==
             other_sim.tiles.ctx().get<emf::antennas>())) {
          throw std::logic_error {
            "pyactions.c++:add_tiles: trying to add tile from simulation_context which "
            "contains incompatible antennas. Note that antennas are not tile specific "
            "and thus must match between all the proxy tiles."
          };
        }
      } else {
        sim.tiles.ctx().emplace<emf::antennas>(
          other_sim.tiles.ctx().get<emf::antennas>());
      }
    }

    if(other_sim.tiles.ctx().contains<pic::reflectors>()) {
      if(sim.tiles.ctx().contains<pic::reflectors>()) {
        if(not(
             sim.tiles.ctx().get<pic::reflectors>() ==
             other_sim.tiles.ctx().get<pic::reflectors>())) {
          throw std::logic_error {
            "pyactions.c++:add_tiles: trying to add tile from simulation_context"
            "which contains incompatible refelctors. Note that reflectors are not tile "
            "specific and"
            "thus must match between all the proxy tiles."
          };
        }
      } else {
        sim.tiles.ctx().emplace<pic::reflectors>(
          other_sim.tiles.ctx().get<pic::reflectors>());
      }
    }

    if(other_sim.tiles.ctx().contains<emf::boundary_conditions>()) {
      if(sim.tiles.ctx().contains<emf::boundary_conditions>()) {
        if(not(
             sim.tiles.ctx().get<emf::boundary_conditions>() ==
             other_sim.tiles.ctx().get<emf::boundary_conditions>())) {
          throw std::logic_error {
            "pyactions.c++:add_tiles: trying to add tile from simulation_context which "
            "contains incompatible emf::boundary_conditions. Note that these are not "
            "tile specific "
            "and thus must match between all the proxy tiles."
          };
        }
      } else {
        sim.tiles.ctx().emplace<emf::boundary_conditions>(
          other_sim.tiles.ctx().get<emf::boundary_conditions>());
      }
    }

    if(const auto p = other_sim.tiles.try_get<pic::particle_containers>(other_id)) {
      sim.tiles.emplace<pic::particle_containers>(id, std::move(*p));

      if(const auto q = other_sim.tiles.try_get<pic::particle_id_generator>(other_id)) {
        sim.tiles.emplace<pic::particle_id_generator>(id, std::move(*q));
      } else {
        throw std::logic_error {
          "Trying to add tile which has particle containers but not a particle id "
          "generator."
        };
      }
    }
  }
}


/// MVP implementation.
auto
  to_ndarrays(const emf::YeeLattice::YeeLatticeHostCopy &lattice)
{

  const auto grid_shape = std::array { lattice.grid_extents().extent(0),
                                       lattice.grid_extents().extent(1),
                                       lattice.grid_extents().extent(2) };

  auto Ex = py::array_t<double, py::array::c_style>(grid_shape);
  auto Ey = py::array_t<double, py::array::c_style>(grid_shape);
  auto Ez = py::array_t<double, py::array::c_style>(grid_shape);
  auto Bx = py::array_t<double, py::array::c_style>(grid_shape);
  auto By = py::array_t<double, py::array::c_style>(grid_shape);
  auto Bz = py::array_t<double, py::array::c_style>(grid_shape);
  auto Jx = py::array_t<double, py::array::c_style>(grid_shape);
  auto Jy = py::array_t<double, py::array::c_style>(grid_shape);
  auto Jz = py::array_t<double, py::array::c_style>(grid_shape);

  auto Exv = Ex.template mutable_unchecked<3>();
  auto Eyv = Ey.template mutable_unchecked<3>();
  auto Ezv = Ez.template mutable_unchecked<3>();
  auto Bxv = Bx.template mutable_unchecked<3>();
  auto Byv = By.template mutable_unchecked<3>();
  auto Bzv = Bz.template mutable_unchecked<3>();
  auto Jxv = Jx.template mutable_unchecked<3>();
  auto Jyv = Jy.template mutable_unchecked<3>();
  auto Jzv = Jz.template mutable_unchecked<3>();

  for(const auto mds = lattice.mds(); const auto idx: tyvi::sstd::index_space(mds)) {
    const auto [i, j, k] = idx;
    const auto F         = mds[idx][];

    Exv(i, j, k) = F.Ex;
    Eyv(i, j, k) = F.Ey;
    Ezv(i, j, k) = F.Ez;
    Bxv(i, j, k) = F.Bx;
    Byv(i, j, k) = F.By;
    Bzv(i, j, k) = F.Bz;
    Jxv(i, j, k) = F.Jx;
    Jyv(i, j, k) = F.Jy;
    Jzv(i, j, k) = F.Jz;
  }

  return std::tuple { std::tuple { std::move(Ex), std::move(Ey), std::move(Ez) },
                      std::tuple { std::move(Bx), std::move(By), std::move(Bz) },
                      std::tuple { std::move(Jx), std::move(Jy), std::move(Jz) } };
}

template<typename T>
auto
  to_ndarray(const std::vector<T> &vec)
{
  const auto grid_shape = std::array { vec.size() };
  auto mda              = py::array_t<T, py::array::c_style>(grid_shape);
  auto mda_mut          = mda.template mutable_unchecked<1>();

  for(const auto i: std::views::iota(0uz, vec.size())) { mda_mut(i) = vec[i]; }

  return std::move(mda);
}

auto
  get_EBJ(
    runko::simulation_context &sim,
    const runko::simulation_context::tile_id_type id)
{
  if(const auto p = sim.tiles.try_get<emf::YeeLattice>(id)) {
    return to_ndarrays(p->get_EBJ());
  } else {
    throw std::runtime_error(
      "internal logic error: Trying to invoke get_EBJ of a tile which do not have "
      "YeeLattice.");
  }
}

auto
  get_EBJ_with_halo(
    runko::simulation_context &sim,
    const runko::simulation_context::tile_id_type id)
{
  if(const auto p = sim.tiles.try_get<emf::YeeLattice>(id)) {
    return to_ndarrays(p->get_EBJ_with_halo());
  } else {
    throw std::runtime_error(
      "internal logic error: Trying to invoke get_EBJ_with_halo of a tile which do not "
      "have YeeLattice.");
  }
}

auto
  get_positions(
    runko::simulation_context &sim,
    const runko::simulation_context::tile_id_type id,
    const std::size_t ptype)
{
  if(const auto p = sim.tiles.try_get<pic::particle_containers>(id)) {
    const auto [x, y, z] = p->at(ptype).get_positions();
    return std::tuple { to_ndarray(x), to_ndarray(y), to_ndarray(z) };
  } else {
    throw std::runtime_error(
      "internal logic error: Trying to invoke get_positions of a tile which does not "
      "have pic::particle_containers.");
  }
}

auto
  get_velocities(
    runko::simulation_context &sim,
    const runko::simulation_context::tile_id_type id,
    const std::size_t ptype)
{
  if(const auto p = sim.tiles.try_get<pic::particle_containers>(id)) {
    const auto [x, y, z] = p->at(ptype).get_velocities();
    return std::tuple { to_ndarray(x), to_ndarray(y), to_ndarray(z) };
  } else {
    throw std::runtime_error(
      "internal logic error: Trying to invoke get_velocities of a tile which does not "
      "have pic::particle_containers.");
  }
}

auto
  get_ids(
    runko::simulation_context &sim,
    const runko::simulation_context::tile_id_type id,
    const std::size_t ptype)
{
  if(const auto p = sim.tiles.try_get<pic::particle_containers>(id)) {
    return to_ndarray(p->at(ptype).get_ids());
  } else {
    throw std::runtime_error(
      "internal logic error: Trying to invoke get_ids of a tile which does not "
      "have pic::particle_containers.");
  }
}


auto
  debug_cartesian_grid(const runko::simulation_context &sim)
{
  for(const auto [id, idx, neighs]: sim.view_tiles<
                                    runko::cartesian_index<3>,
                                    runko::cartesian_neighbors<3>,
                                    runko::local_tile_tag>()) {
    std::println("local tile at: {} {} {}", idx[0], idx[1], idx[2]);
    std::println("has neighbors:");

    using neigh_type = runko::grid_neighbor<3>;

    for(const auto dir:
        rv::iota(0uz, std::pow(3uz, 3uz)) |
          rv::transform([&](const auto n) { return neigh_type::from_index(n); }) |
          rv::filter(
            [](const auto &x) { return x != runko::grid_neighbor_origo<3>; })) {

      const auto dir_vec = dir.to_vec<int>();
      std::print("{} {} {}: ", dir_vec[0], dir_vec[1], dir_vec[2]);
      if(const auto neigh_id = neighs.get(dir)) {
        const auto i = sim.tiles.try_get<runko::cartesian_index<3>>(neigh_id.value());
        if(i) {
          std::println("{} {} {}", (*i)[0], (*i)[1], (*i)[2]);
        } else {
          std::println("id from cartesian_neighbors did not point to valid tile");
        }

      } else {
        std::println("no cartesian index");
      }
    }
  }
}

auto
  debug_cartesian_grid_comm(const runko::simulation_context &sim)
{
  for(const auto [id, idx]:
      sim.view_tiles<runko::cartesian_index<3>, runko::local_tile_tag>()) {
    std::println("local tile at: {} {} {}", idx[0], idx[1], idx[2]);
  }

  for(const auto [id, idx, virt]:
      sim.view_tiles<runko::cartesian_index<3>, runko::virtual_tile_tag>()) {
    std::println(
      "virtual tile at (rank: {}, tag: {}): {} {} {}",
      virt.source_info.rank,
      virt.source_info.tag,
      idx[0],
      idx[1],
      idx[2]);
  }

  for(const auto [id, idx, boundary]:
      sim.view_tiles<runko::cartesian_index<3>, runko::boundary_tile_tag>()) {
    std::println("boundary tile at: {} {} {}", idx[0], idx[1], idx[2]);

    for(const auto &x: boundary.dest_infos) {
      std::println("rank: {}, tag: {}", x.rank, x.tag);
    }
  }
}

// Minimal MPI functionality exposed as methods of RuntimeInstance in Python.
// The RuntimeInstance guarantees that MPI is initialized.
// All operations are done in MPI_COMM_WORLD.

void
  check_mpi(const int ret, const std::string_view what)
{
  if(ret != MPI_SUCCESS) {
    throw std::runtime_error { std::string { what } + " failed!" };
  }
}

int
  mpi_rank()
{
  int rank {};
  check_mpi(MPI_Comm_rank(MPI_COMM_WORLD, &rank), "MPI_Comm_rank");
  return rank;
}

int
  mpi_size()
{
  int size {};
  check_mpi(MPI_Comm_size(MPI_COMM_WORLD, &size), "MPI_Comm_size");
  return size;
}

void
  check_root(const int root)
{
  const auto size = mpi_size();
  if(root < 0 or root >= size) {
    throw std::invalid_argument { "MPI root rank " + std::to_string(root) +
                                  " is out of range [0, " + std::to_string(size) +
                                  ")." };
  }
}

int
  checked_count(const std::size_t n)
{
  if(n > static_cast<std::size_t>(std::numeric_limits<int>::max())) {
    throw std::length_error { "Too many bytes for a single MPI message." };
  }
  return static_cast<int>(n);
}

/// Broadcast bytes from root to every rank. `data` is only significant on root.
std::string
  mpi_bcast_bytes(const std::string &data, const int root)
{
  check_root(root);
  const auto is_root = mpi_rank() == root;

  auto n = is_root ? checked_count(data.size()) : 0;
  check_mpi(MPI_Bcast(&n, 1, MPI_INT, root, MPI_COMM_WORLD), "MPI_Bcast");

  auto buffer = is_root ? data : std::string(static_cast<std::size_t>(n), '\0');
  check_mpi(MPI_Bcast(buffer.data(), n, MPI_BYTE, root, MPI_COMM_WORLD), "MPI_Bcast");
  return buffer;
}

/// Gather bytes from every rank to root.
/// Returns the bytes ordered by rank on root and empty vector on other ranks.
std::vector<std::string>
  mpi_gather_bytes(const std::string &data, const int root)
{
  check_root(root);
  const auto is_root = mpi_rank() == root;

  const auto n = checked_count(data.size());
  auto counts  = std::vector<int>(is_root ? static_cast<std::size_t>(mpi_size()) : 0uz);
  check_mpi(
    MPI_Gather(&n, 1, MPI_INT, counts.data(), 1, MPI_INT, root, MPI_COMM_WORLD),
    "MPI_Gather");

  auto displs = std::vector<int>(counts.size());
  auto total  = std::size_t { 0 };
  for(auto i = 0uz; i < counts.size(); ++i) {
    displs[i] = checked_count(total);
    total += static_cast<std::size_t>(counts[i]);
  }
  if(is_root) { checked_count(total); }

  auto recv_buffer = std::string(total, '\0');
  check_mpi(
    MPI_Gatherv(
      data.data(),
      n,
      MPI_BYTE,
      recv_buffer.data(),
      counts.data(),
      displs.data(),
      MPI_BYTE,
      root,
      MPI_COMM_WORLD),
    "MPI_Gatherv");

  auto result = std::vector<std::string> {};
  result.reserve(counts.size());
  for(auto i = 0uz; i < counts.size(); ++i) {
    result.push_back(recv_buffer.substr(
      static_cast<std::size_t>(displs[i]),
      static_cast<std::size_t>(counts[i])));
  }
  return result;
}

}  // namespace


namespace actions {

void
  bind_actions(py::module &m_sub)
{
  py::enum_<ta::intrinsic>(m_sub, "intrinsic")
    .value("car", ta::intrinsic::car)
    .value("cdr", ta::intrinsic::cdr)
    .value("quote", ta::intrinsic::quote)
    .export_values();

  py::enum_<runko::symbol>(m_sub, "symbol")
    .value("print", runko::symbol::print)
    .value("println", runko::symbol::println)
    .value("format", runko::symbol::format)
    .value("version", runko::symbol::version)
    .value("mt_showcase", runko::symbol::mt_showcase)
    .value("comm_local", runko::symbol::comm_local)
    .value("comm_external", runko::symbol::comm_external)
    .value("current_context", runko::symbol::current_context)
    .value(
      "ensure_constructed_yee_lattices",
      runko::symbol::ensure_constructed_yee_lattices)
    .value("set_EBJ", runko::symbol::set_EBJ)
    .value("batch_set_EBJ", runko::symbol::batch_set_EBJ)
    .value("add_current", runko::symbol::add_current)
    .value("register_antenna", runko::symbol::register_antenna)
    .value("deposit_antenna_current", runko::symbol::deposit_antenna_current)
    .value("push_e", runko::symbol::push_e)
    .value("push_half_b", runko::symbol::push_half_b)
    .value("filter_current", runko::symbol::filter_current)
    .value("register_edge_bc", runko::symbol::register_edge_bc)
    .value("apply_edge_bc", runko::symbol::apply_edge_bc)
    .value("apply_edge_bcs", runko::symbol::apply_edge_bcs)
    .value("clear_bcs", runko::symbol::clear_bcs)
    .value(
      "ensure_constructed_particle_containers",
      runko::symbol::ensure_constructed_particle_containers)
    .value("inject_to_each_cell", runko::symbol::inject_to_each_cell)
    .value("inject", runko::symbol::inject)
    .value("batch_inject_to_cells", runko::symbol::batch_inject_to_cells)
    .value("batch_inject_in_x_stripe", runko::symbol::batch_inject_in_x_stripe)
    .value("push_particles", runko::symbol::push_particles)
    .value("deposit_current", runko::symbol::deposit_current)
    .value("sort_particles", runko::symbol::sort_particles)
    .value("register_reflector_wall", runko::symbol::register_reflector_wall)
    .value("reflect_particles", runko::symbol::reflect_particles)
    .value("advance_reflector_walls", runko::symbol::advance_reflector_walls)
    .value("emf_snapshot", runko::symbol::emf_snapshot)
    .value("prtcl_snapshot", runko::symbol::prtcl_snapshot)
    .value("spectra_snapshot", runko::symbol::spectra_snapshot)
    .value("average_B_energy_density", runko::symbol::average_B_energy_density)
    .value("average_E_energy_density", runko::symbol::average_E_energy_density)
    .value("average_kinetic_energy", runko::symbol::average_kinetic_energy)
    .value(
      "set_periodic_cartesian_neighbors",
      runko::symbol::set_periodic_cartesian_neighbors)
    .value("set_cartesian_comm_infos", runko::symbol::set_cartesian_comm_infos)
    .value("sequence", runko::symbol::sequence)
    .value("parallel", runko::symbol::parallel)
    .export_values();

  m_sub.def("empty_context_eval", &::empty_context_eval);

  py::class_<runko::RuntimeInstance>(m_sub, "RuntimeInstance", R"(
Handle to the runko runtime.

MPI is initialized (if not already) when the first runtime instance is created
and finalized (if runko initialized it) when the last one is destroyed.
Importing runko does not initialize MPI.

The ``mpi_*`` methods provide the minimal MPI functionality needed by runko.
All of them operate in ``MPI_COMM_WORLD`` and the collective ones
have to be called on every rank.
)")
    .def(py::init<>())
    .def(
      "mpi_rank",
      [](const runko::RuntimeInstance &) { return mpi_rank(); },
      "Rank of this process.")
    .def(
      "mpi_size",
      [](const runko::RuntimeInstance &) { return mpi_size(); },
      "Number of MPI processes.")
    .def(
      "mpi_barrier",
      [](const runko::RuntimeInstance &) {
        check_mpi(MPI_Barrier(MPI_COMM_WORLD), "MPI_Barrier");
      },
      "Block until every rank has called this (collective).")
    .def(
      "mpi_bcast",
      [](const runko::RuntimeInstance &, const py::object &obj, const int root) {
        const auto pickle  = py::module_::import("pickle");
        const auto is_root = mpi_rank() == root;

        auto data = std::string {};
        if(is_root) { data = pickle.attr("dumps")(obj).cast<std::string>(); }

        data = mpi_bcast_bytes(data, root);

        return pickle.attr("loads")(py::bytes(data));
      },
      py::arg("obj"),
      py::arg("root") = 0,
      R"(
Broadcast picklable object from root to every rank (collective).

Value of ``obj`` is ignored on non-root ranks.
Returns the object from root on every rank.
)")
    .def(
      "mpi_gather",
      [](const runko::RuntimeInstance &, const py::object &obj, const int root)
        -> py::object {
        const auto pickle = py::module_::import("pickle");
        const auto data   = pickle.attr("dumps")(obj).cast<std::string>();

        const auto gathered = mpi_gather_bytes(data, root);

        if(mpi_rank() != root) { return py::none(); }

        auto result = py::list {};
        for(const auto &x: gathered) {
          result.append(pickle.attr("loads")(py::bytes(x)));
        }
        return result;
      },
      py::arg("obj"),
      py::arg("root") = 0,
      R"(
Gather picklable objects from every rank to root (collective).

Returns list of the objects ordered by rank on root and None on other ranks.
)");

  py::class_<runko::simulation_context::tile_id_type>(m_sub, "TileID")
    .def(py::init<>());

  py::class_<runko::simulation_context>(m_sub, "SimulationContext")
    .def(py::init([](const py::handle &config) {
      return runko::simulation_context { .config { toolbox::ConfigParser(config) },
                                         .tiles {},
                                         .durations {} };
    }))
    .def(
      "eval",
      [](runko::simulation_context &sim, const py::handle &body_py) {
        simulation_context_eval(body_py, sim);
      })
    .def("add_tile", &add_tile)
    .def("add_tiles", &add_tiles)
    .def(
      "get_local_tile_ids",
      [](const runko::simulation_context &sim) {
        auto ids = std::vector<runko::simulation_context::tile_id_type> {};
        for(const auto [id]: sim.view_tiles<runko::local_tile_tag>()) {
          ids.push_back(id);
        }
        return ids;
      })
    .def("get_EBJ", &get_EBJ)
    .def("get_EBJ_with_halo", &get_EBJ_with_halo)
    .def("get_positions", &get_positions)
    .def("get_velocities", &get_velocities)
    .def("get_ids", &get_ids)
    .def(
      "index",
      [](
        runko::simulation_context &sim,
        const runko::simulation_context::tile_id_type id) {
        if(const auto p = sim.tiles.try_get<runko::cartesian_index<3>>(id)) {
          return (*p).data;
        } else {
          throw std::runtime_error(
            "error in simulatio_context.index: tile does not have cartesian_index<3>");
        }
      })
    .def(
      "mins",
      [](
        runko::simulation_context &sim,
        const runko::simulation_context::tile_id_type id) {
        if(const auto p = sim.tiles.try_get<runko::cartesian_index<3>>(id)) {
          return runko::global_coordinates(sim, p->as<double>().data).mins();
        } else {
          throw std::runtime_error(
            "error in simulatio_context.mins: tile does not have cartesian_index<3>");
        }
      })
    .def(
      "maxs",
      [](
        runko::simulation_context &sim,
        const runko::simulation_context::tile_id_type id) {
        if(const auto p = sim.tiles.try_get<runko::cartesian_index<3>>(id)) {
          return runko::global_coordinates(sim, p->as<double>().data).maxs();
        } else {
          throw std::runtime_error(
            "error in simulatio_context.maxs: tile does not have cartesian_index<3>");
        }
      })
    .def(
      "global_coordinate_map",
      [](
        runko::simulation_context &sim,
        const runko::simulation_context::tile_id_type id) {
        if(const auto p = sim.tiles.try_get<runko::cartesian_index<3>>(id)) {
          return std::function<std::array<double, 3>(std::array<double, 3>)>(
            [gc = runko::global_coordinates(sim, p->as<double>().data)](
              const std::array<double, 3> &arr) { return gc(arr[0], arr[1], arr[2]); });
        } else {
          throw std::runtime_error(
            "error in global_coordinate_map: tile does not have cartesian_index<3>");
        }
      })
    .def(
      "get_timer_data",
      [](runko::simulation_context &sim) {
        auto [keys, durs, metadata] = sim.durations.get_all();
        auto r                      = py::module::import("runko");
        auto tm                     = r.attr("TimeMeasurement");

        auto v = durs | std::views::transform([&](const auto &x) {
                   return tm(
                     std::chrono::duration_cast<std::chrono::microseconds>(
                       x.begin.time_since_epoch())
                       .count(),
                     std::chrono::duration_cast<std::chrono::microseconds>(
                       x.end.time_since_epoch())
                       .count());
                 });

        return std::tuple { std::move(keys),
                            std::vector(v.begin(), v.end()),
                            std::move(metadata) };
      })
    .def("debug_cartesian_grid_comm", &debug_cartesian_grid_comm)
    .def("debug_cartesian_grid", &debug_cartesian_grid);
}
}  // namespace actions
