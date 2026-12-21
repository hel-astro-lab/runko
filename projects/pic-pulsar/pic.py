# Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Particle-in-cell simulation of a pulsar magnetosphere using runko.

The star is the boundary condition runko.bcs.star; it does nothing yet.
"""

import runko
import numpy as np
import argparse

if __name__ == "__main__":
    logger = runko.runko_logger()

    parser = argparse.ArgumentParser(description="PIC pulsar simulation")
    parser.add_argument("--conf", type=str, default="pulsar.ini",
                        help="Path to .ini configuration file")
    args = parser.parse_args()
    conf = runko.Configuration(args.conf)

    # --------------------------------------------------
    # Problem specific configuration

    n_e_num = conf.ppc # electron number density (ppc)
    n_num = 2 * n_e_num # total particle density
    plasma_freq_num = conf.cfl / conf.n_cells_per_skindepth
    conf.q0 = -(plasma_freq_num**2.0) / n_num
    conf.q1 = abs(conf.q0)

    delgam0 = conf.theta0
    delgam1 = conf.theta1_to_theta0 * delgam0

    zero_field = lambda x, y, z: np.zeros_like(x)

    # --------------------------------------------------
    # Print setup summary
    if runko.on_main_rank():
        from runko.auto_outdir import resolve_outdir
        W = 21
        logger.info(f"{'--- [io] ---':}")
        logger.info(f"  {'outdir':<{W}}= {conf.io_outdir}")
        logger.info(f"  {'resolved outdir':<{W}}= {resolve_outdir(conf)}")
        logger.info(f"  {'output_interval':<{W}}= {conf.io_output_interval}")

        logger.info(f"{'--- [grid] ---':}")
        logger.info(f"  {'tiles':<{W}}= {conf.n_tiles}")
        logger.info(f"  {'mesh per tile':<{W}}= {conf.n_cells_per_tile}")
        full_grid = np.array(conf.n_tiles) * np.array(conf.n_cells_per_tile)
        logger.info(f"  {'full grid':<{W}}= {full_grid}")

        logger.info(f"{'--- [simulation] ---':}")
        logger.info(f"  {'laps':<{W}}= {conf.n_laps}")
        logger.info(f"  {'cfl':<{W}}= {conf.cfl}")

        logger.info(f"{'--- [particles] ---':}")
        logger.info(f"  {'ppc':<{W}}= {n_e_num}")
        logger.info(f"  {'m0 / m1':<{W}}= {conf.m0} / {conf.m1}")
        logger.info(f"  {'q0 / q1':<{W}}= {conf.q0:.6g} / {conf.q1:.6g}")
        logger.info(f"  {'theta_e / theta_i':<{W}}= {delgam0:.6g} / {delgam1:.6g}")

        logger.info(f"{'--- [algorithms] ---':}")
        logger.info(f"  {'field_propagator':<{W}}= {conf.field_propagator}")
        logger.info(f"  {'particle_pusher':<{W}}= {conf.particle_pusher}")
        logger.info(f"  {'field_interpolator':<{W}}= {conf.field_interpolator}")
        logger.info(f"  {'current_depositer':<{W}}= {conf.current_depositer}")
        logger.info(f"  {'current_filter':<{W}}= {conf.current_filter}")
        logger.info(f"  {'n_filter_passes':<{W}}= {conf.n_filter_passes}")
        logger.info(f"  {'tile_partitioning':<{W}}= {conf.tile_partitioning}")


    def pgen0(x, y, z):
        N = len(x)

        # Here we don't sample off a seeded rng as we want different mpi ranks to use different seeds.
        dx = np.random.random(N)
        dy = np.random.random(N)
        dz = np.random.random(N)

        # Particles 1 are going on top of particles 0,
        # so these positions has to be saved such that pgen1 can get them.
        pgen0.pos = x + dx, y + dy, z + dz
        vel = runko.sample_boosted_juttner_synge(N, delgam0, beta=0)
        return runko.pic.threeD.ParticleStateBatch(pos=pgen0.pos, vel=vel)

    def pgen1(x, y, z):
        vel = runko.sample_boosted_juttner_synge(len(x), delgam1, beta=0)
        return runko.pic.threeD.ParticleStateBatch(pos=pgen0.pos, vel=vel)

    tile_grid = runko.TileGrid(conf)

    if not tile_grid.initialized_from_restart_file():
        for idx in tile_grid.local_tile_indices():
            tile = runko.pic.threeD.Tile(idx, conf)
            tile.batch_set_EBJ(zero_field, zero_field, zero_field,
                               zero_field, zero_field, zero_field,
                               zero_field, zero_field, zero_field)
            tile.register_bc(runko.bcs.star())
            for _ in range(n_e_num):
                tile.batch_inject_to_cells(0, pgen0)
                tile.batch_inject_to_cells(1, pgen1)
            tile_grid.add_tile(tile, idx)

    simulation = tile_grid.configure_simulation(conf)

    def sync_EB(x):
        EB = (runko.tools.comm_mode.emf_E, runko.tools.comm_mode.emf_B)
        x.comm_external(*EB)
        x.comm_local(*EB)

    simulation.prelude(sync_EB)

    # --------------------------------------------------
    # Main PIC loop

    def pic_simulation_step(x):

        # --- half B push + B BCs ---
        x.grid_push_half_b()
        x.grid_apply_bcs(runko.tools.comm_mode.emf_B)
        x.comm_external(runko.tools.comm_mode.emf_B)
        x.comm_local(runko.tools.comm_mode.emf_B)

        # --- particle push + current deposit + particle BCs ---
        x.prtcl_push()
        x.prtcl_deposit_current()
        x.grid_apply_bcs(runko.tools.comm_mode.pic_particle)
        x.comm_external(runko.tools.comm_mode.pic_particle)
        x.comm_local(runko.tools.comm_mode.pic_particle)

        if simulation.lap % 5 == 0:
            x.prtcl_sort()

        # --- current communicate + J BCs ---
        x.comm_external(runko.tools.comm_mode.emf_J)
        x.comm_local(runko.tools.comm_mode.emf_J_exchange)
        x.comm_external(runko.tools.comm_mode.emf_J)
        x.comm_local(runko.tools.comm_mode.emf_J)
        x.grid_apply_bcs(runko.tools.comm_mode.emf_J)

        # --- current filter ---
        for i in range(conf.n_filter_passes):
            if i > 0 and i % 3 == 0:
                x.comm_external(runko.tools.comm_mode.emf_J)
                x.comm_local(runko.tools.comm_mode.emf_J)
            x.grid_filter_current()

        # --- second half B push + B BCs ---
        x.grid_push_half_b()
        x.grid_apply_bcs(runko.tools.comm_mode.emf_B)
        x.comm_external(runko.tools.comm_mode.emf_B)
        x.comm_local(runko.tools.comm_mode.emf_B)

        # --- E push + add current + E BCs ---
        x.grid_push_e()
        x.grid_add_current()
        x.grid_apply_bcs(runko.tools.comm_mode.emf_E)
        x.comm_external(runko.tools.comm_mode.emf_E)
        x.comm_local(runko.tools.comm_mode.emf_E)

        # --- IO ---
        x.io_average_kinetic_energy()
        x.io_average_B_energy_density()
        x.io_average_E_energy_density()
        x.io_ram_usage()

        if simulation.lap % conf.io_output_interval == 0:
            x.io_emf_snapshot()
            x.io_prtcl_snapshot()
            simulation.log_timer_statistics()

    simulation.for_each_lap(pic_simulation_step)
    simulation.log_timer_statistics()
