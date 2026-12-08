# Copyright 2025 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

import unittest
import numpy as np
import runko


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

    return config, runko.pic.threeD.Tile((0, 0, 0), config)


class absorbing_boundary(unittest.TestCase):

    def test_todo_add_test_name_but_it_has_to_begin_with_test(self):
        _, tile = make_tile()

        bc = runko.tools.threeD.absorbing_boundary()
        tile.register_absorbing_boundary(bc)

        self.assertAlmostEqual(True, True)


if __name__ == "__main__":
    _ = runko.actions.RuntimeInstance()
    unittest.main()
