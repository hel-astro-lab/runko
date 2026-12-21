# Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

"""Generic boundary condition machinery (runko/bcs/bcs.h).

The behaviour of each BC is tested in its own file
(test_bcs_edge.py, test_bcs_reflector.py, test_bcs_antenna*.py).
"""

import unittest
import numpy as np
import runko

comm_mode = runko.tools.comm_mode
zero = lambda x, y, z: (0, 0, 0)


def make_tile():
    config = runko.Configuration(None)
    config.n_tiles = [4, 4, 4]
    config.n_cells_per_tile = [10, 11, 13]
    config.cfl = 1
    config.field_propagator = "fdtd2"
    config.q0 = -1
    config.m0 = 1
    config.particle_pusher = "boris"
    config.field_interpolator = "linear_1st"
    config.current_depositer = "zigzag_1st"
    return runko.pic.threeD.Tile((0, 0, 0), config)


class bcs(unittest.TestCase):

    def test_register_rejects_non_bc(self):
        tile = make_tile()
        with self.assertRaises(Exception):
            tile.register_bc(42)

    def test_apply_rejects_unsupported_mode(self):
        tile = make_tile()
        with self.assertRaises(Exception):
            tile.apply_bcs(comm_mode.number_of_particles)

    def test_clear_bcs(self):
        tile = make_tile()
        tile.set_EBJ(zero, zero, zero)
        tile.register_bc(runko.bcs.edge_region(direction=0, side=0, position=5.0, Ex=7.0))

        tile.sim_context.eval((runko.actions.clear_bcs, runko.actions.current_context))
        tile.apply_bcs(comm_mode.emf_E)

        (Ex, _, _), _, _ = tile.get_EBJ()
        self.assertFalse(np.any(Ex))

    def test_sources_only_in_add_bcs_j(self):
        """apply_bcs(emf_J) only sets J, so it can run any number of times;
        add_bcs_j adds the sources, and a later apply_bcs(emf_J) constrains them."""
        tile = make_tile()
        tile.set_EBJ(zero, zero, zero)
        tile.register_bc(runko.bcs.antenna_mode(A=(1, 2, 3), k=(0.3, 0.2, 0.1)))
        tile.register_bc(runko.bcs.edge_region(direction=0, side=0, position=5.0))

        tile.apply_bcs(comm_mode.emf_J)
        tile.apply_bcs(comm_mode.emf_J)
        _, _, J = tile.get_EBJ()
        self.assertFalse(np.any(J))

        tile.add_bcs_j()
        tile.apply_bcs(comm_mode.emf_J)

        _, _, (Jx, Jy, Jz) = tile.get_EBJ()
        for J in (Jx, Jy, Jz):
            self.assertFalse(np.any(J[:6, :, :]))
            self.assertTrue(np.any(J[6:, :, :]))

    def test_advance_moves_reflector(self):
        """Particle at rest at x=6 is in front of the wall at 5, behind it at 7."""
        P = runko.pic.threeD.ParticleState
        vx = {}
        for n_advance in (0, 4):
            tile = make_tile()
            tile.set_EBJ(zero, zero, zero)
            tile.register_bc(runko.bcs.reflector_wall(walloc=5.0, betawall=0.5,
                                                      gammawall=1 / np.sqrt(0.75)))
            tile.inject(0, [P(pos=(6.0, 5.5, 6.5), vel=(0.0, 0.0, 0.0))])

            for _ in range(n_advance):  # walloc += betawall * cfl
                tile.advance_bcs()
            tile.apply_bcs(comm_mode.pic_particle)

            vx[n_advance] = tile.get_velocities(0)[0]

        self.assertEqual(vx[0][0], 0.0)
        self.assertGreater(vx[4][0], 0.0)


if __name__ == "__main__":
    _ = runko.actions.RuntimeInstance()
    unittest.main()
