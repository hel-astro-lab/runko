# Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

import unittest
import numpy as np
import runko

# NOTE: emf.star_bc is a skeleton: the target fields e_cor and b_dip are
# placeholders returning zero (src/runko/actions/star_bc.h). These tests check the
# geometry, blending and wiring. When the physics is implemented, the expected
# target fields here have to be updated accordingly.

E_init = (1.0, 2.0, 3.0)
B_init = (4.0, 5.0, 6.0)
nonzero_E = lambda x, y, z: E_init
nonzero_B = lambda x, y, z: B_init
nonzero_J = lambda x, y, z: (0.1, 0.2, 0.3)

# Staggered Yee lattice positions of the x, y and z components (prototype: pos_edges, pos_faces).
pos_edges = ((0.5, 0, 0), (0, 0.5, 0), (0, 0, 0.5))
pos_faces = ((0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0))


def shape(r, r0, delta):  # same as in tua/fdtd3d_star.py
    return 0.5 * (1.0 - np.tanh((r - r0) / delta))


def star_n(s):
    return np.ceil(max(s.rad_star + 6 * s.delta_e, s.rad_star - s.b_depth + 6 * s.delta_b))


def expected(F0, shp, mins, offset, s, r_thr, delta):
    """Placeholder target is zero: F = (1 - blend) F0 for r < n, else F0."""
    i, j, k = np.meshgrid(*(np.arange(n) for n in shp), indexing="ij")
    x = mins[0] + i + offset[0] - s.cen[0]
    y = mins[1] + j + offset[1] - s.cen[1]
    z = mins[2] + k + offset[2] - s.cen[2]
    r = np.sqrt(x * x + y * y + z * z)
    blend = shape(r, r_thr, delta) * (r < star_n(s))
    return (1 - blend) * F0, blend > 1e-3


def make_tile(tile_idx=(0, 0, 0)):
    config = runko.Configuration(None)
    config.n_tiles = [2, 2, 2]
    config.n_cells_per_tile = [10, 11, 13]
    config.cfl = 0.45
    config.field_propagator = "fdtd2"
    tile = runko.emf.threeD.Tile(tile_idx, config)
    tile.set_EBJ(nonzero_E, nonzero_B, nonzero_J)
    return tile


def make_star(cen):
    return runko.emf.threeD.star_bc(cen=cen, rad_star=2.0, b_depth=1.0,
                                    delta_e=0.5, delta_b=0.5, B0=1.0, chi=30.0, rad_lc=20.0)


class emf_star_bc(unittest.TestCase):

    def check(self, F, F_init, mins, offsets, s, r_thr, delta):
        """Returns True if the star touched this field."""
        touched = False
        for c in range(3):
            exp, affected = expected(F_init[c], F[c].shape, mins, offsets[c], s, r_thr, delta)
            np.testing.assert_allclose(F[c], exp, rtol=1e-5, atol=1e-4)
            touched = touched or bool(np.any(affected))
        return touched

    def test_parameters(self):
        s = make_star([1.0, 2.0, 3.0])
        self.assertEqual(list(s.cen), [1.0, 2.0, 3.0])
        self.assertEqual((s.rad_star, s.b_depth, s.delta_e, s.delta_b, s.B0, s.chi, s.rad_lc),
                         (2.0, 1.0, 0.5, 0.5, 1.0, 30.0, 20.0))

    def test_update_e_bcs(self):
        tile = make_tile()
        _, B0, J0 = tile.get_EBJ()
        s = make_star([5.0, 5.5, 6.5])
        tile.register_star_bc(s)
        tile.apply_star_bcs(runko.tools.comm_mode.emf_E, 3)

        E, B, J = tile.get_EBJ()
        self.assertTrue(self.check(E, E_init, tile.mins, pos_edges, s, s.rad_star, s.delta_e))
        for c in range(3):
            self.assertTrue(np.all(B[c] == B0[c]))
            self.assertTrue(np.all(J[c] == J0[c]))

    def test_update_b_bcs(self):
        tile = make_tile()
        E0, _, J0 = tile.get_EBJ()
        s = make_star([5.0, 5.5, 6.5])
        tile.register_star_bc(s)
        tile.apply_star_bcs(runko.tools.comm_mode.emf_B, 3.5)

        E, B, J = tile.get_EBJ()
        self.assertTrue(self.check(B, B_init, tile.mins, pos_faces, s, s.rad_star - s.b_depth, s.delta_b))
        for c in range(3):
            self.assertTrue(np.all(E[c] == E0[c]))
            self.assertTrue(np.all(J[c] == J0[c]))

    def test_star_in_other_tile_is_noop(self):
        tile = make_tile((1, 0, 0))   # covers x = 10..19; the star reaches x < 7
        E0, _, _ = tile.get_EBJ()
        tile.register_star_bc(make_star([2.0, 5.5, 6.5]))
        tile.apply_star_bcs(runko.tools.comm_mode.emf_E)

        E, _, _ = tile.get_EBJ()
        for c in range(3):
            self.assertTrue(np.all(E[c] == E0[c]))

    def test_no_registered_star_is_noop(self):
        tile = make_tile()
        E0, _, _ = tile.get_EBJ()
        tile.apply_star_bcs(runko.tools.comm_mode.emf_E)

        E, _, _ = tile.get_EBJ()
        for c in range(3):
            self.assertTrue(np.all(E[c] == E0[c]))

    def test_J_mode_is_not_supported(self):
        tile = make_tile()
        tile.register_star_bc(make_star([5.0, 5.5, 6.5]))
        with self.assertRaises(Exception):
            tile.apply_star_bcs(runko.tools.comm_mode.emf_J)

    def test_star_registered_on_simulation_spans_tiles(self):
        """Register once on the combined simulation (prelude), star across tiles."""
        conf = runko.Configuration(None)
        conf.tile_partitioning = "catepillar_track"
        conf.catepillar_track_length = 1
        conf.n_tiles = [4, 1, 1]
        conf.n_cells_per_tile = [7, 7, 7]
        conf.n_laps = 1
        conf.cfl = 0.45
        conf.field_propagator = "fdtd2"
        tile_grid = runko.TileGrid(conf)

        for idx in tile_grid.local_tile_indices():
            tile = runko.emf.threeD.Tile(idx, conf)
            tile.set_EBJ(nonzero_E, nonzero_B, nonzero_J)
            tile_grid.add_tile(tile, idx)

        simulation = tile_grid.configure_simulation(conf)

        # Centred on the boundary between tiles 1 (x = 7..13) and 2 (x = 14..20).
        s = make_star([14.0, 3.5, 3.5])
        simulation.prelude(lambda x: x.grid_register_star_bc(s))
        simulation.for_one_lap(
            lambda x: x.grid_apply_star_bcs(runko.tools.comm_mode.emf_E, float(simulation.lap)))

        covered = []
        for tile in simulation.local_tiles():
            E, _, _ = tile.get_EBJ()
            if self.check(E, E_init, tile.mins, pos_edges, s, s.rad_star, s.delta_e):
                covered.append(tuple(tile.index))

        self.assertEqual(sorted(covered), [(1, 0, 0), (2, 0, 0)])


if __name__ == "__main__":
    _ = runko.actions.RuntimeInstance()
    unittest.main()
