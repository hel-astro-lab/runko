# Copyright 2025 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

import mpi_unittest
import numpy as np
import tempfile

import runko

def create_test_grid():
    config = runko.Configuration(None)
    config.tile_partitioning = "hilbert_curve"
    config.n_laps = 3
    config.n_tiles = [2, 2, 2]
    config.n_cells_per_tile = [10, 11, 13]
    config.cfl = 1
    config.field_propagator = "fdtd2"
    config.io_outdir = tempfile.mkdtemp(prefix="runko-emf-test-output")

    return config, runko.TileGrid(config)


def emf_communication():
    """
    TileGrid with only emf tiles, which have been initialized
    to have some constant E and B vector fields (curl(E or B) = 0).
    Initially the halo regions of each tile have not been initialized,
    which means that curl(E or B) != 0 next to halo
    and pushing fields will not keep them constant.

    In order to initialize the halos one has to do virtual tile sync
    for each tile and then pariwise moore communication.
    """

    conf, tile_grid = create_test_grid()

    E0 = lambda x, y, z: (1, 2, 3)
    B0 = lambda x, y, z: (4, 5, 6)
    J0 = lambda x, y, z: (0, 0, 0)

    for idx in tile_grid.local_tile_indices():
        tile = runko.emf.threeD.Tile(idx, conf)
        tile.set_EBJ(E0, B0, J0)
        tile_grid.add_tile(tile, idx)

    simulation = tile_grid.configure_simulation(conf)

    def assertConstantFields():
        asserts = []
        A = lambda x: mpi_unittest.assertEqualDeferred(True, x)

        for tile in simulation.local_tiles():
            (Ex, Ey, Ez), (Bx, By, Bz), _ = tile.get_EBJ()

            asserts.append(A(np.all(Ex == 1)))
            asserts.append(A(np.all(Ey == 2)))
            asserts.append(A(np.all(Ez == 3)))
            asserts.append(A(np.all(Bx == 4)))
            asserts.append(A(np.all(By == 5)))
            asserts.append(A(np.all(Bz == 6)))

        mpi_unittest.assertDeferredResults(asserts)
        mpi_unittest.assertEqual(True, len(asserts) >= 1)

    # Initial fields are constant.
    assertConstantFields()

    def f(x):
        EBmodes = (runko.tools.comm_mode.emf_E, runko.tools.comm_mode.emf_B)

        x.comm_external(*EBmodes)
        x.comm_local(*EBmodes)

        x.grid_push_half_b()
        x.grid_push_e()


    # Fields stay constant even after pushing them.
    simulation.for_one_lap(f)
    assertConstantFields()

    simulation.for_each_lap(f)
    assertConstantFields()


def emf_J_exchange():
    """
    TileGrid with only emf tiles, and the local tiles have been initialized
    to have some constant J0 in non-halo regions. Then after external communication,
    local communication and another external communication,
    the halo regions of virtual tiles should also have the current J0 (*).

    Now when J exchange is executed,
    all non-halo J should be either J0, 2 * J0, 4 * J0 or 8 * J0.
    It is fiddly to check exactly that right cells have correct amounts,
    se we only check that there are correct amount of each.

    (*) The first external communication sets J0 to non-halo regions of virtual tiles.
    Local communications sets J0 to halo regions of local tiles.
    The external communication sets J0 to non-halo regions of virtual tiles.
    """

    conf, tile_grid = create_test_grid()

    E = lambda x, y, z: (0, 0, 0)
    B = lambda x, y, z: (0, 0, 0)

    J0 = np.array((1, 2, 3))

    def J(x, y, z):
        return J0

    for idx in tile_grid.local_tile_indices():
        tile = runko.emf.threeD.Tile(idx, conf)
        tile.set_EBJ(E, B, J)
        tile_grid.add_tile(tile, idx)

    simulation = tile_grid.configure_simulation(conf)

    def f(x):
        x.comm_external(runko.tools.comm_mode.emf_J)
        x.comm_local(runko.tools.comm_mode.emf_J)
        x.comm_external(runko.tools.comm_mode.emf_J)
        x.comm_local(runko.tools.comm_mode.emf_J_exchange)

    for tile in simulation.local_tiles():
        _, _, (Jx, Jy, Jz) = tile.get_EBJ()
        break

    simulation.for_one_lap(f)


    nx, ny, nz = conf.n_cells_per_tile
    halo_width = 3
    twohalo = 2 * halo_width

    expected_num_of_J0 = (nx - twohalo) * (ny - twohalo) * (nz - twohalo)

    exp_num_of_2J0_a = 2 * (nx - twohalo) * (ny - twohalo) * halo_width
    exp_num_of_2J0_b = 2 * (ny - twohalo) * (nz - twohalo) * halo_width
    exp_num_of_2J0_c = 2 * (nx - twohalo) * (nz - twohalo) * halo_width
    expected_num_of_2J0 = exp_num_of_2J0_a + exp_num_of_2J0_b + exp_num_of_2J0_c

    exp_num_of_4J0_a = 4 * (nx - twohalo) * halo_width * halo_width
    exp_num_of_4J0_b = 4 * (ny - twohalo) * halo_width * halo_width
    exp_num_of_4J0_c = 4 * (nz - twohalo) * halo_width * halo_width
    expected_num_of_4J0 = exp_num_of_4J0_a + exp_num_of_4J0_b + exp_num_of_4J0_c

    expected_num_of_8J0 = 8 * halo_width * halo_width * halo_width

    asserts = []
    A = lambda x, y: asserts.append(mpi_unittest.assertEqualDeferred(x, y))

    for tile in simulation.local_tiles():
        _, _, (Jx, Jy, Jz) = tile.get_EBJ()

        # Assume that np.unique returns sorted unique values.
        unique_Jx, counts_Jx = np.unique(Jx, return_counts=True)
        unique_Jy, counts_Jy = np.unique(Jy, return_counts=True)
        unique_Jz, counts_Jz = np.unique(Jz, return_counts=True)

        A(len(unique_Jx), 4)
        A(len(unique_Jy), 4)
        A(len(unique_Jz), 4)

        A(unique_Jx[0], J0[0])
        A(unique_Jx[1], 2 * J0[0])
        A(unique_Jx[2], 4 * J0[0])
        A(unique_Jx[3], 8 * J0[0])

        A(unique_Jy[0], J0[1])
        A(unique_Jy[1], 2 * J0[1])
        A(unique_Jy[2], 4 * J0[1])
        A(unique_Jy[3], 8 * J0[1])

        A(unique_Jz[0], J0[2])
        A(unique_Jz[1], 2 * J0[2])
        A(unique_Jz[2], 4 * J0[2])
        A(unique_Jz[3], 8 * J0[2])

        A(counts_Jx[0], expected_num_of_J0)
        A(counts_Jx[1], expected_num_of_2J0)
        A(counts_Jx[2], expected_num_of_4J0)
        A(counts_Jx[3], expected_num_of_8J0)

        A(counts_Jy[0], expected_num_of_J0)
        A(counts_Jy[1], expected_num_of_2J0)
        A(counts_Jy[2], expected_num_of_4J0)
        A(counts_Jy[3], expected_num_of_8J0)

        A(counts_Jz[0], expected_num_of_J0)
        A(counts_Jz[1], expected_num_of_2J0)
        A(counts_Jz[2], expected_num_of_4J0)
        A(counts_Jz[3], expected_num_of_8J0)

    mpi_unittest.assertDeferredResults(asserts)


def emf_antenna_sanity_check():
    """
    Make sure that the added antennas to independent tiles are copied over to
    the configured simulation.
    """
    conf, tile_grid = create_test_grid()

    E0 = lambda x, y, z: (1, 2, 3)
    B0 = lambda x, y, z: (4, 5, 6)
    J0 = lambda x, y, z: (0, 0, 0)

    antenna = runko.emf.threeD.antenna_mode(A=(1, 2, 3), k=(1, 2, 3))

    for idx in tile_grid.local_tile_indices():
        tile = runko.emf.threeD.Tile(idx, conf)
        tile.set_EBJ(E0, B0, J0)
        tile.register_antenna(antenna)
        tile_grid.add_tile(tile, idx)

    simulation = tile_grid.configure_simulation(conf)

    asserts = []

    def is_zero():
        for tile in simulation.local_tiles():
            _, _, (Jx, Jy, Jz) = tile.get_EBJ()
            asserts.append(mpi_unittest.assertEqualDeferred(False, np.any(Jx)))
            asserts.append(mpi_unittest.assertEqualDeferred(False, np.any(Jy)))
            asserts.append(mpi_unittest.assertEqualDeferred(False, np.any(Jz)))


    def is_non_zero():
        for tile in simulation.local_tiles():
            _, _, (Jx, Jy, Jz) = tile.get_EBJ()
            asserts.append(mpi_unittest.assertEqualDeferred(True, np.any(Jx)))
            asserts.append(mpi_unittest.assertEqualDeferred(True, np.any(Jy)))
            asserts.append(mpi_unittest.assertEqualDeferred(True, np.any(Jz)))


    is_zero()
    simulation.for_one_lap(lambda x: x.grid_deposit_antenna_current())
    is_non_zero()

    mpi_unittest.assertDeferredResults(asserts)


def emf_incompatible_antennas():
    """
    Make sure that trying to use incompatible antennas throws.
    """
    conf, tile_grid = create_test_grid()

    n = 1

    for idx in tile_grid.local_tile_indices():
        tile = runko.emf.threeD.Tile(idx, conf)
        antenna = runko.emf.threeD.antenna_mode(A=(1, n, 3), k=(1, 2, 3))
        n += 1
        tile.register_antenna(antenna)
        tile_grid.add_tile(tile, idx)

    ok = False

    try:
        simulation = tile_grid.configure_simulation(conf)
    except Exception as e:
        ok = "antenna" in f"{e}"

    mpi_unittest.assertEqual(ok, True)


def emf_edge_bc_sanity_check():
    """
    Make sure that the added edge_bcs to independent tiles are copied over to
    the configured simulation.
    """
    conf, tile_grid = create_test_grid()

    zero = lambda x, y, z: (0, 0, 0)
    for idx in tile_grid.local_tile_indices():
        tile = runko.emf.threeD.Tile(idx, conf)
        tile.set_EBJ(zero, zero, zero)
        bc = runko.emf.threeD.edge_bc(direction=0, side=0, position=5.0,
                                      Ex=42.0, Ey=42.0, Ez=42.0)
        tile.register_edge_bc(bc)
        tile_grid.add_tile(tile, idx)

    simulation = tile_grid.configure_simulation(conf)
    asserts = []
    def check(x):
        for tile in simulation.local_tiles():
            if tuple(tile.index) == (0, 0, 0):
                (Ex, _, _), _, _ = tile.get_EBJ()
                asserts.append(mpi_unittest.assertEqualDeferred(Ex[3, 1, 2], x))

    check(0)
    simulation.for_one_lap(lambda x: x.grid_apply_edge_bcs(runko.tools.comm_mode.emf_E))
    check(42)

    mpi_unittest.assertDeferredResults(asserts)


def emf_incompatible_edge_bcs():
    """
    Make sure that trying to use incompatible edge_bcs throws.
    """
    conf, tile_grid = create_test_grid()
    n = 1

    for idx in tile_grid.local_tile_indices():
        tile = runko.emf.threeD.Tile(idx, conf)
        bc = runko.emf.threeD.edge_bc(direction=0, side=0, position=5.0,
                                      Ex=42.0 + n, Ey=42.0, Ez=42.0)
        tile.register_edge_bc(bc)
        n += 1
        tile_grid.add_tile(tile, idx)

    ok = False

    try:
        simulation = tile_grid.configure_simulation(conf)
    except Exception as e:
        ok = "boundary_condition" in f"{e}"

    mpi_unittest.assertEqual(ok, True)




if __name__ == "__main__":
    _ = runko.actions.RuntimeInstance()
    emf_communication()
    emf_J_exchange()
    emf_antenna_sanity_check()
    emf_incompatible_antennas()
    emf_edge_bc_sanity_check()
    emf_incompatible_edge_bcs()
