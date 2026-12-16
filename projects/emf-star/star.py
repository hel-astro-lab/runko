# Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Rotating, magnetized star (pulsar) in runko.

This is the runko version of the numpy prototype tua/fdtd3d_star.py; names,
conf values and the order of operations follow the prototype. Where things live:

  prototype                     runko
  ---------                     -----
  push_b, push_e                x.grid_push_half_b(), x.grid_push_e()
  add_current, filter_current   x.grid_add_current(), x.grid_filter_current()
  Star (parameters)             runko.tools.threeD.star_bc(...)
  Star.update_b_bcs(B, lap)     update_b_bcs(x, lap)   -> src/runko/actions/star_bc.{h,c++}
  Star.update_e_bcs(E, lap)     update_e_bcs(x, lap)   -> src/runko/actions/star_bc.{h,c++}
  Absorber                      TODO: not in runko yet (same pattern as star_bc)
  ffe_current, ffe_limit        TODO: not in runko yet
  (particles, no prototype)     x.grid_apply_star_bcs(pic_particle, lap): absorb/inject stubs (absorb: inside star + far away)
  FluxShell, plot_slice         TODO: diagnostics, can be done in python via tile.get_EBJ()

SKELETON: the target fields e_cor and b_dip in src/runko/actions/star_bc.h are still
placeholders returning zero. Until they are implemented, use --test-pulse to
see the BCs act on something: a light pulse is sent towards the star.

Run (from this folder):

    python star.py --laps 100 --test-pulse
    mpiexec -n 4 python star.py --laps 100 --test-pulse
"""

import argparse
import numpy as np
import runko


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Rotating star (pulsar) in runko")
    parser.add_argument("--laps", type=int, default=None, help="number of laps (default: n_periods rotations)")
    parser.add_argument("--test-pulse", action="store_true", help="initial light pulse instead of zero fields")
    parser.add_argument("--outdir", type=str, default="star_output", help="output folder")
    args = parser.parse_args()

    logger = runko.runko_logger()

    # --------------------------------------------------
    # conf: same names as in the prototype (debug size, see the comment there)

    conf = runko.Configuration(None)
    # [io]
    conf.io_output_interval = 20
    conf.io_outdir = args.outdir
    # [grid]
    conf.tile_partitioning = "hilbert_curve"
    conf.n_tiles = [2, 2, 2]
    conf.n_cells_per_tile = [64, 64, 64]
    # [simulation]
    conf.cfl = 0.3
    conf.field_propagator = "fdtd2"
    conf.n_periods = 5
    # [problem]
    conf.B0 = 1.0         # surface field at the magnetic equator
    conf.rad_star = 8.0   # stellar radius, where E is held
    conf.chi = 30.0       # obliquity of mu from Omega (degrees)
    conf.delta_e = 0.5    # width of the E blending zone at rad_star
    conf.delta_b = 0.5    # width of the B blending zone at rad_star - b_depth
    conf.b_depth = 1.0    # B is held this much deeper than E
    conf.n_abs = 16       # absorbing layer depth (absorber not in runko yet)
    conf.sig_abs = 0.25   # damping per lap at depth n_abs (absorber not in runko yet)
    conf.abs_in_lc = 1.25 # absorber inner radius in light-cylinder radii

    # --------------------------------------------------
    # Problem specific configuration (as in the prototype)

    full_grid = [n * m for n, m in zip(conf.n_tiles, conf.n_cells_per_tile)]
    L_num = full_grid[0]                        # assumes cubic box
    conf.r_abs = L_num / 2 - conf.n_abs         # absorber inner radius
    conf.rad_lc = conf.r_abs / conf.abs_in_lc   # light cylinder radius c/Omega
    laps_per_period = 2 * np.pi * conf.rad_lc / conf.cfl
    conf.n_laps = args.laps if args.laps is not None else int(conf.n_periods * laps_per_period)

    cen = [n // 2 for n in full_grid]           # on a node: no staggered point at r = 0

    star = runko.tools.threeD.star_bc(cen=cen,
                                    rad_star=conf.rad_star, b_depth=conf.b_depth,
                                    delta_e=conf.delta_e, delta_b=conf.delta_b,
                                    B0=conf.B0, chi=conf.chi, rad_lc=conf.rad_lc)

    logger.info(f"full grid = {full_grid}, laps = {conf.n_laps}, laps per period = {laps_per_period:.6g}")
    logger.info(f"rad_star = {conf.rad_star}, rad_lc = {conf.rad_lc:.6g}, r_abs = {conf.r_abs}")

    # --------------------------------------------------
    # Initialize fields
    #
    # TODO: the prototype starts from a static dipole B = curl A (div B = 0 to
    # round-off). Until then: zero fields, or a test pulse moving in +x towards
    # the star (E along z, B along -y).

    if args.test_pulse:
        x0, width = cen[0] - 3 * conf.rad_star, 4.0
        pulse = lambda x: np.exp(-((x - x0) / width)**2)
        E0 = lambda x, y, z: (0, 0, pulse(x))
        B0 = lambda x, y, z: (0, -pulse(x), 0)
    else:
        E0 = lambda x, y, z: (0, 0, 0)
        B0 = lambda x, y, z: (0, 0, 0)
    J0 = lambda x, y, z: (0, 0, 0)

    tile_grid = runko.TileGrid(conf)
    for idx in tile_grid.local_tile_indices():
        tile = runko.emf.threeD.Tile(idx, conf)
        tile.set_EBJ(E0, B0, J0)
        tile_grid.add_tile(tile, idx)

    simulation = tile_grid.configure_simulation(conf)

    # --------------------------------------------------
    # Boundary conditions. The star is registered once, on the combined simulation.

    Ecomm, Bcomm = runko.tools.comm_mode.emf_E, runko.tools.comm_mode.emf_B

    def update_b_bcs(x, lap):  # prototype: star.update_b_bcs(B, lap); absorb.update_b_bcs(B)
        x.grid_apply_star_bcs(Bcomm, float(lap))
        # TODO: absorber
        x.comm_external(Bcomm)
        x.comm_local(Bcomm)

    def update_e_bcs(x, lap):  # prototype: star.update_e_bcs(E, lap); absorb.update_e_bcs(E)
        x.grid_apply_star_bcs(Ecomm, float(lap))
        # TODO: absorber
        x.comm_external(Ecomm)
        x.comm_local(Ecomm)

    def prelude(x):
        x.grid_register_star_bc(star)
        x.comm_external(Ecomm, Bcomm)
        x.comm_local(Ecomm, Bcomm)

    simulation.prelude(prelude)

    # --------------------------------------------------
    # main loop (prototype: simulation_step)

    def simulation_step(x):
        lap = simulation.lap

        # --- half B push ---
        x.grid_push_half_b()
        update_b_bcs(x, lap)

        # --- particle push + current deposit + filter would fill J here ---
        # TODO: force-free current (prototype: ffe_current, filter_current)
        # In a PIC simulation (pic tiles), the star's particle step goes between
        # the particle push and the current deposit:
        #   x.prtcl_push()
        #   x.grid_apply_star_bcs(runko.tools.comm_mode.pic_particle, float(lap))
        #   x.comm_external(runko.tools.comm_mode.pic_particle)
        #   x.comm_local(runko.tools.comm_mode.pic_particle)
        #   x.prtcl_deposit_current()

        # --- second half B push ---
        x.grid_push_half_b()
        update_b_bcs(x, lap + 0.5)

        # --- E push + add current ---
        x.grid_push_e()
        # x.grid_add_current()   # once J is filled
        # TODO: ffe_limit
        update_e_bcs(x, lap + 1)

        # --- IO ---
        if lap % conf.io_output_interval == 0:
            x.io_average_E_energy_density()
            x.io_average_B_energy_density()
            x.io_emf_snapshot() 

    simulation.for_each_lap(simulation_step)

    # --------------------------------------------------
    # Check (this rank): fields inside the star vs outside

    max_inside, max_outside = 0.0, 0.0
    for tile in simulation.local_tiles():
        (_, _, Ez), _, _ = tile.get_EBJ()
        i, j, k = np.meshgrid(*(np.arange(n) for n in Ez.shape), indexing="ij")
        x = tile.mins[0] + i - cen[0]
        y = tile.mins[1] + j - cen[1]
        z = tile.mins[2] + k + 0.5 - cen[2]      # Ez lives at (i, j, k + 1/2)
        inside = x * x + y * y + z * z < (conf.rad_star - 2 * conf.delta_e)**2
        if np.any(inside):
            max_inside = max(max_inside, float(np.abs(Ez[inside]).max()))
        if np.any(~inside):
            max_outside = max(max_outside, float(np.abs(Ez[~inside]).max()))

    logger.info(f"lap {simulation.lap}: max |Ez| inside star = {max_inside:.3e}, "
                f"outside = {max_outside:.3e} (this rank)")
