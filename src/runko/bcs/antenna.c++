// Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
// SPDX-License-Identifier: GPL-3.0-or-later

#include "runko/bcs/antenna.h"

#include "pybind11/numpy.h"
#include "pybind11/stl.h"
#include "runko/comm/cartesian_grid.h"
#include "runko/coords.h"
#include "runko/emf/common.h"
#include "runko/emf/yee_lattice.h"
#include "runko/mdgrid_common.h"
#include "runko/tools/math.h"
#include "tyvi/mdgrid.h"
#include "tyvi/mdspan.h"

#include <algorithm>
#include <array>
#include <cstddef>
#include <functional>
#include <numbers>
#include <ranges>
#include <stdexcept>
#include <tuple>
#include <type_traits>

namespace runko {

namespace {

using F = emf::YeeLattice::value_type;

/// Scratch grids reused between laps; an entt::registry context variable.
struct antenna_buffers {
  VecGrid<F> vec_pot;
  VecGrid<F> generated_B;
};

/// Adds the current of the given modes at the current lap to J of yee.
void
  deposit_antenna_current(
    emf::YeeLattice& yee,
    const std::span<const antenna_mode> modes,
    const global_coordinates_closure<3>& coords,
    const auto global_coords_mins,
    const auto global_coords_maxs,
    const auto cfl,
    antenna_buffers& buffs)
{
  using vec_list = VecList<F>;

  // Fake complex numbers with arrays.
  using complex_list = ScalarList<std::array<F, 2>>;

  const auto num_of_modes = modes.size();
  auto A                  = vec_list(num_of_modes);
  auto K                  = vec_list(num_of_modes);
  auto lap_coeffs         = complex_list(num_of_modes);

  auto host_A          = HostMirror<vec_list>(num_of_modes);
  auto host_K          = HostMirror<vec_list>(num_of_modes);
  auto host_lap_coeffs = HostMirror<complex_list>(num_of_modes);

  const auto sA_mds          = host_A.mds();
  const auto sk_mds          = host_K.mds();
  const auto slap_coeffs_mds = host_lap_coeffs.mds();

  auto get_wave_vector = [&](const antenna_mode& wm) {
    auto handle_wave_data = [&](auto&& data) -> toolbox::Vec3<antenna_mode::value_type> {
      using T = std::decay_t<decltype(data)>;
      if constexpr(std::is_same_v<T, antenna_mode::wave_vector>) {
        return data.k;
      } else if constexpr(std::is_same_v<T, antenna_mode::wave_number>) {
        using G         = antenna_mode::value_type;
        const auto mins = toolbox::Vec3<G>(global_coords_mins);
        const auto maxs = toolbox::Vec3<G>(global_coords_maxs);
        const auto L    = maxs - mins;

        // toolbox::VecD does not have element wise divide.
        const auto tmp = 2 * std::numbers::pi_v<G> * data.n;
        return toolbox::Vec3<G>(tmp[0] / L[0], tmp[1] / L[1], tmp[2] / L[2]);
      }
    };

    return std::visit(handle_wave_data, wm.wave_data);
  };

  for(const auto n: std::views::iota(0uz, num_of_modes)) {
    const auto wave_vector = get_wave_vector(modes[n]);
    for(const auto i: std::views::iota(0uz, 3uz)) {
      sA_mds[n][i] = static_cast<F>(modes[n].A[i]);
      sk_mds[n][i] = static_cast<F>(wave_vector[i]);
    }

    if(modes[n].lap_coeffs and modes[n].lap_coeffs.value().empty()) {
      throw std::logic_error {
        "Can not deposit antenna current, antenna_mode ran out of lap_coeffs!"
      };
    } else if(modes[n].lap_coeffs) {
      const auto z = modes[n].lap_coeffs.value().back();

      slap_coeffs_mds[n][][0] = static_cast<F>(z.real());
      slap_coeffs_mds[n][][1] = static_cast<F>(z.imag());
    } else {
      slap_coeffs_mds[n][][0] = 1;
      slap_coeffs_mds[n][][1] = 0;
    }
  }

  const tyvi::mdgrid_work w {};
  thrust_copy(w, host_A, A);
  thrust_copy(w, host_K, K);
  thrust_copy(w, host_lap_coeffs, lap_coeffs);

  auto& vec_pot = buffs.vec_pot;
  vec_pot.invalidating_resize(yee.extents_with_halo());

  const auto A_mds          = A.mds();
  const auto K_mds          = K.mds();
  const auto lap_coeffs_mds = lap_coeffs.mds();
  const auto vec_pot_mds    = vec_pot.mds();

  w.for_each_index(vec_pot_mds, [=](const auto idx) {
    // For each is over all indices (including halo region)
    // but the global coordinate map is defined s.t. (0, 0, 0) is located at corner of
    // non-halo region.
    const auto i = static_cast<double>(idx[0]) - emf::halo_size;
    const auto j = static_cast<double>(idx[1]) - emf::halo_size;
    const auto k = static_cast<double>(idx[2]) - emf::halo_size;

    using vec        = toolbox::Vec3<double>;
    const auto x_loc = vec(coords(i + 0.5, j, k));
    const auto y_loc = vec(coords(i, j + 0.5, k));
    const auto z_loc = vec(coords(i, j, k + 0.5));

    vec_pot_mds[idx][0] = 0;
    vec_pot_mds[idx][1] = 0;
    vec_pot_mds[idx][2] = 0;

    for(auto n = 0uz; n < num_of_modes; ++n) {
      // std::complex is contexpr only in c++26 and thus not usable in kernel.
      // Here we do manual complex arithmeitc as a work around.

      const auto phi_x = static_cast<F>(toolbox::dot(x_loc, vec(K_mds[n])));
      const auto phi_y = static_cast<F>(toolbox::dot(y_loc, vec(K_mds[n])));
      const auto phi_z = static_cast<F>(toolbox::dot(z_loc, vec(K_mds[n])));

      const auto x_re = sstd::cos(phi_x);
      const auto x_im = sstd::sin(phi_x);
      const auto y_re = sstd::cos(phi_y);
      const auto y_im = sstd::sin(phi_y);
      const auto z_re = sstd::cos(phi_z);
      const auto z_im = sstd::sin(phi_z);

      const auto w    = std::array<F, 2>(lap_coeffs_mds[n][]);
      const auto w_re = w[0];
      const auto w_im = w[1];


      vec_pot_mds[idx][0] =
        vec_pot_mds[idx][0] + A_mds[n][0] * (w_re * x_re - w_im * x_im);
      vec_pot_mds[idx][1] =
        vec_pot_mds[idx][1] + A_mds[n][1] * (w_re * y_re - w_im * y_im);
      vec_pot_mds[idx][2] =
        vec_pot_mds[idx][2] + A_mds[n][2] * (w_re * z_re - w_im * z_im);
    }
  });

  auto& generated_B = buffs.generated_B;
  generated_B.invalidating_resize(yee.extents_with_halo());

  const auto B_mds = generated_B.mds();

  // We have to calculate B = curl(vec_pot) only in non-halo region + one deep shell in
  // halo region.

  const auto h = emf::halo_size;

  const auto [ex, ey, ez] = yee.extents_wout_halo();
  const auto i1           = std::tuple { h - 1uz, h + ex + 1uz };
  const auto j1           = std::tuple { h - 1uz, h + ey + 1uz };
  const auto k1           = std::tuple { h - 1uz, h + ez + 1uz };

  const auto i1p1 = std::tuple { h, h + ex + 2uz };
  const auto j1p1 = std::tuple { h, h + ey + 2uz };
  const auto k1p1 = std::tuple { h, h + ez + 2uz };

  // FIXME: unify this with emf fdtd2.
  auto curl = [&](
                const auto coeff_,
                const auto out,
                const auto X,
                const auto Xip1,
                const auto Xjp1,
                const auto Xkp1) {
    const auto coeff = static_cast<decltype(out)::element_type::element_type>(coeff_);
    w.for_each_index(out, [=](const auto idx) {
      const auto Dk = Xkp1[idx][1] - X[idx][1];
      const auto Dj = Xjp1[idx][2] - X[idx][2];
      out[idx][0]   = coeff * (Dj - Dk);
    });
    w.for_each_index(out, [=](const auto idx) {
      const auto Di = Xip1[idx][2] - X[idx][2];
      const auto Dk = Xkp1[idx][0] - X[idx][0];
      out[idx][1]   = coeff * (Dk - Di);
    });
    w.for_each_index(out, [=](const auto idx) {
      const auto Dj = Xjp1[idx][0] - X[idx][0];
      const auto Di = Xip1[idx][1] - X[idx][1];
      out[idx][2]   = coeff * (Di - Dj);
    });
  };

  curl(
    1,
    std::submdspan(B_mds, i1, j1, k1),
    std::submdspan(vec_pot_mds, i1, j1, k1),
    std::submdspan(vec_pot_mds, i1p1, j1, k1),
    std::submdspan(vec_pot_mds, i1, j1p1, k1),
    std::submdspan(vec_pot_mds, i1, j1, k1p1));


  // Now curl(B) in non-halo region.
  // We can reuse vec_pot container.

  const auto i   = std::tuple { h, h + ex };
  const auto j   = std::tuple { h, h + ey };
  const auto k   = std::tuple { h, h + ez };
  const auto im1 = std::tuple { h - 1uz, h + ex - 1uz };
  const auto jm1 = std::tuple { h - 1uz, h + ey - 1uz };
  const auto km1 = std::tuple { h - 1uz, h + ez - 1uz };

  // Here we negate cfl, as we put (im1, jm1, km1) instead of (ip1, jp1, kp1).
  curl(
    -cfl,
    std::submdspan(vec_pot_mds, i, j, k),
    std::submdspan(B_mds, i, j, k),
    std::submdspan(B_mds, im1, j, k),
    std::submdspan(B_mds, i, jm1, k),
    std::submdspan(B_mds, i, j, km1));

  // The current is in the non-halo region of vec_pot; its halo still holds A.
  const auto Jmds    = yee.nonhalo_submds(yee.mds_J());
  const auto Jantmds = yee.nonhalo_submds(vec_pot_mds);
  w.for_each_index(Jmds, [=](const auto idx, const auto tidx) {
    Jmds[idx][tidx] = Jmds[idx][tidx] + Jantmds[idx][tidx];
  });
  w.wait();
}

}  // namespace

void
  antenna_mode::add_j(simulation_context& sim, const std::span<const antenna_mode> modes)
{
  if(not sim.has_context_variable<antenna_buffers>()) {
    sim.tiles.ctx().emplace<antenna_buffers>();
  }
  auto& buffs = sim.get_context_variable<antenna_buffers>();

  const auto cfl          = sim.config.template get_or_throw<double>("cfl");
  const auto [mins, maxs] = global_coordinate_extents<3>(sim);

  for(auto&& [_, yee, idx]:
      sim.view_tiles<emf::YeeLattice, cartesian_index<3>, local_tile_tag>()) {
    const auto coords = global_coordinates(sim, idx.template as<double>().data);
    deposit_antenna_current(yee, modes, coords, mins, maxs, cfl, buffs);
  }
}

void
  antenna_mode::advance(simulation_context&, const std::span<antenna_mode> modes)
{
  for(auto& mode: modes) {
    if(mode.lap_coeffs and not mode.lap_coeffs.value().empty()) {
      mode.lap_coeffs.value().pop_back();
    }
  }
}

void
  antenna_mode::bind(pybind11::module& m)
{
  namespace py               = pybind11;
  using antenna_pyvec         = py::array_t<antenna_mode::value_type>;
  using antenna_complex_pyvec = py::array_t<std::complex<antenna_mode::value_type>>;

  py::class_<antenna_mode>(
    m,
    "antenna_mode",
    "Vector potential Fourier mode of an external driving current.")
    .def(
      py::init([](
                 antenna_pyvec A,
                 std::optional<antenna_pyvec> k,
                 std::optional<antenna_pyvec> n,
                 std::optional<antenna_complex_pyvec> lap_coeffs) {
        if((k and n) or (not k and not n)) {
          throw std::runtime_error(
            "antenna_mode expects k or n to be defined but not both.");
        }


        auto assert_3d_vec = [](auto& x) {
          if(x.ndim() != 1) {
            throw std::runtime_error(
              "Antenna expects A and k/n to be rank-1 arrays (specifically 3D "
              "vectors).");
          }

          if(x.shape(0) != 3) {
            throw std::runtime_error("Antenna expects A and k/n to be 3D vectors.");
          }
        };

        const auto wave_data = std::invoke([&] -> decltype(antenna_mode::wave_data) {
          if(k) {
            assert_3d_vec(k.value());
            const auto kv = k.value().template unchecked<1>();
            return antenna_mode::wave_vector { { kv(0), kv(1), kv(2) } };
          } else {
            assert_3d_vec(n.value());
            const auto nv = n.value().template unchecked<1>();
            return antenna_mode::wave_number { { nv(0), nv(1), nv(2) } };
          }
        });

        assert_3d_vec(A);
        const auto Av = A.template unchecked<1>();

        // Stored in reverse order, see antenna_mode::lap_coeffs.
        auto to_reversed_stdvec = [](antenna_complex_pyvec& p)
          -> std::optional<std::vector<std::complex<antenna_mode::value_type>>> {
          if(p.ndim() != 1) {
            throw std::runtime_error { "lap_coeffs must be 1D array." };
          }

          const auto N  = static_cast<std::size_t>(p.shape(0));
          auto vec      = std::vector<std::complex<antenna_mode::value_type>>(N);
          const auto pv = p.template unchecked<1>();

          for(auto i = 0uz; i < N; ++i) { vec[N - 1uz - i] = pv(i); }
          return vec;
        };

        return antenna_mode { .A { Av(0), Av(1), Av(2) },
                              .wave_data { wave_data },
                              .lap_coeffs { lap_coeffs.and_then(to_reversed_stdvec) } };
      }),
      py::kw_only(),
      py::arg("A"),
      py::arg("k")          = std::optional<antenna_pyvec> {},
      py::arg("n")          = std::optional<antenna_pyvec> {},
      py::arg("lap_coeffs") = std::optional<antenna_complex_pyvec> {});
}

}  // namespace runko
