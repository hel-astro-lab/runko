# Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Particle-in-cell simulation of a collisionless shock
"""

import runko
import numpy as np
import argparse
import logging


if __name__ == "__main__":
    runtime = runko.default_runtime()
    mpi_rank = runtime.mpi_rank()
    rng = np.random.default_rng(seed=mpi_rank)

    logger = runko.runko_logger()

    if runko.on_main_rank():
        pass
        # logger.setLevel(logging.DEBUG)

    parser = argparse.ArgumentParser(description="PIC collisionless shock simulation")
    parser.add_argument("--conf", type=str, default="3d_shock.ini",
                        help="Path to .ini configuration file")
    args = parser.parse_args()

    conf = runko.Configuration(args.conf)

    # --------------------------------------------------
    # Problem specific configuration

    ppc = conf.ppc
    sigma = conf.sigma
    c_omp = conf.n_cells_per_skindepth
    theta = conf.theta0                # dimensionless temperature kT/(mc^2)
    theta_ratio = conf.theta1_to_theta0    # T_ion / T_electron
    upstream_gamma = conf.upstream_gamma
    n_filter_passes = conf.n_filter_passes or 3
    output_interval = conf.io_output_interval or 20
    use_reflector = True if conf.use_reflector is None else conf.use_reflector

    full_grid = np.array(conf.n_tiles) * np.array(conf.n_cells_per_tile)
    Lx = full_grid[0]

    # Bulk flow (upstream_gamma is always a Lorentz factor >= 1)
    beta = np.sqrt(1.0 - 1.0 / upstream_gamma**2)

    # Charges and masses
    oppc = 2 * ppc
    omp = conf.cfl / c_omp
    conf.q0 = -(omp**2 * upstream_gamma) / (0.5 * oppc * (1.0 + conf.m0 / conf.m1))
    conf.q1 = abs(conf.q0)

    m0 = conf.m0 * abs(conf.q0)
    m1 = conf.m1 * abs(conf.q1)

    # Temperatures per species
    theta0 = theta                  # electron
    theta1 = theta_ratio * theta0   # ion/positron

    # B-field from sigma
    binit = np.sqrt(upstream_gamma * oppc * 0.5 * conf.cfl**2 * m0 * (1.0 + m0/m1) * sigma)

    # --------------------------------------------------
    # Upstream field values
    Ex_up = 0.0
    Ey_up = -beta*binit*conf.b_proj[2]
    Ez_up = +beta*binit*conf.b_proj[1]
    Bx_up = binit*conf.b_proj[0]
    By_up = binit*conf.b_proj[1]
    Bz_up = binit*conf.b_proj[2]

    # Field initialization
    Z  = lambda x, y, z: np.zeros_like(x)
    Bx = lambda x, y, z: np.full_like(x, Bx_up)
    By = lambda x, y, z: np.full_like(x, By_up)
    Bz = lambda x, y, z: np.full_like(x, Bz_up)
    Ey = lambda x, y, z: np.full_like(x, Ey_up)
    Ez = lambda x, y, z: np.full_like(x, Ez_up)

    # --------------------------------------------------
    # Print setup summary
    if runko.on_main_rank():
        from runko.auto_outdir import resolve_outdir
        W = 21
        logger.info(f"{'--- [io] ---':}")
        logger.info(f"  {'outdir':<{W}}= {conf.io_outdir}")
        logger.info(f"  {'resolved outdir':<{W}}= {resolve_outdir(conf)}")
        logger.info(f"  {'prefix / postfix':<{W}}= {conf.io_outdir_prefix} / {conf.io_outdir_postfix}")
        logger.info(f"  {'output_interval':<{W}}= {output_interval}")
        logger.info(f"  {'spectra_nbins':<{W}}= {conf.io_n_spectra_bins}")
        logger.info(f"  {'spectra_umin':<{W}}= {conf.io_spectra_umin}")
        logger.info(f"  {'spectra_umax':<{W}}= {conf.io_spectra_umax}")

        logger.info(f"{'--- [grid] ---':}")
        logger.info(f"  {'tiles':<{W}}= {conf.n_tiles}")
        logger.info(f"  {'mesh per tile':<{W}}= {conf.n_cells_per_tile}")
        logger.info(f"  {'full grid':<{W}}= {full_grid}")
        logger.info(f"  {'grid in c/wp':<{W}}= {full_grid / c_omp}")

        logger.info(f"{'--- [simulation] ---':}")
        logger.info(f"  {'Nt':<{W}}= {conf.n_laps}")
        logger.info(f"  {'cfl':<{W}}= {conf.cfl}")
        logger.info(f"  {'max plasma time':<{W}}= {conf.n_laps * c_omp:.1f} wp^-1")

        logger.info(f"{'--- [particles] ---':}")
        logger.info(f"  {'ppc':<{W}}= {ppc}")
        logger.info(f"  {'m0 / m1':<{W}}= {conf.m0} / {conf.m1}")
        logger.info(f"  {'q0 / q1':<{W}}= {conf.q0:.6g} / {conf.q1:.6g}")
        logger.info(f"  {'theta_e / theta_i':<{W}}= {theta0:.6g} / {theta1:.6g}")

        logger.info(f"{'--- [problem] ---':}")
        logger.info(f"  {'setup':<{W}}= {'shock' if use_reflector else 'cherenkov'}")
        logger.info(f"  {'sigma':<{W}}= {sigma}")
        logger.info(f"  {'c/wp':<{W}}= {c_omp}")
        logger.info(f"  {'upstream gamma':<{W}}= {upstream_gamma}")
        logger.info(f"  {'upstream beta':<{W}}= {beta:.6g}")
        logger.info(f"  {'B_init':<{W}}= {binit:.6g}")
        logger.info(f"  {'B direction':<{W}}= {conf.b_proj}")
        logger.info(f"  {'n_filter_passes':<{W}}= {n_filter_passes}")
        logger.info(f"  {'v_A':<{W}}= {np.sqrt(sigma / (1.0 + sigma)):.6g}")
        logger.info(f"  {'Lx crossing':<{W}}= {full_grid[0]/conf.cfl:.0f} laps")
        logger.info(f"  {'beta_ion / beta_e':<{W}}= {2.0*theta1 / (sigma*(m1/m0+1.0)/(m1/m0)):.6g} / {2.0*theta0 / (sigma*(1.0/m0+1.0)):.6g}")

        logger.info(f"{'--- [algorithms] ---':}")
        logger.info(f"  {'field_propagator':<{W}}= {conf.field_propagator}")
        logger.info(f"  {'particle_pusher':<{W}}= {conf.particle_pusher}")
        logger.info(f"  {'field_interpolator':<{W}}= {conf.field_interpolator}")
        logger.info(f"  {'current_depositer':<{W}}= {conf.current_depositer}")
        logger.info(f"  {'current_filter':<{W}}= {conf.current_filter}")
        logger.info(f"  {'tile_partitioning':<{W}}= {conf.tile_partitioning}")

    # --------------------------------------------------
    # Reflector wall and moving injector (shock only)

    if use_reflector:
        walloc = 15.0  # cell location of wall (leave >10 cells for BCs)
        wall = runko.bcs.reflector_wall(walloc=walloc)
        # conductor: tangential E and J (on the wall nodes) vanish. Jx of the wall cell
        # sits at walloc + 1/2, in the plasma; reflector_wall keeps Jx behind the wall zero.
        conducting_bc = runko.bcs.edge_region(direction=0, side=0, position=walloc,
                                              E_components=0b110, B_components=0, J_components=0b110)
        upstream_bc = runko.bcs.edge_region(direction=0, side=1, position=Lx - 5,
                                            Ex=Ex_up, Ey=Ey_up, Ez=Ez_up,
                                            Bx=Bx_up, By=By_up, Bz=Bz_up,
                                            J_components=0b111)

        injloc0 = walloc + 10.0 * c_omp  # initial injection right edge
        n_inj = 50
        injector = runko.MovingInjector(
            injloc=injloc0, beta_inj=1.0, beta_flow=beta,
            cfl=conf.cfl, n_inj=n_inj, walloc=walloc, Lx=Lx)

        logger.info(f"Reflector wall at x={walloc}")
        logger.info(f"Moving injector at x={injloc0}, beta_inj=1.0, beta_flow={beta:.4g}, n_inj={n_inj}")

    # --------------------------------------------------
    # Particle generators

    def pgen0(x, y, z):
        N = len(x)
        dx, dy, dz = rng.random(N), rng.random(N), rng.random(N)
        # Save positions so pgen1 places positrons on top of electrons
        pgen0.pos = x + dx, y + dy, z + dz
        vel = runko.sample_boosted_juttner_synge(
            N, theta0, Gamma=upstream_gamma, direction="-x", gen=rng)
        return runko.pic.threeD.ParticleStateBatch(pos=pgen0.pos, vel=vel)

    def pgen1(x, y, z):
        vel = runko.sample_boosted_juttner_synge(
            len(x), theta1, Gamma=upstream_gamma, direction="-x", gen=rng)
        return runko.pic.threeD.ParticleStateBatch(pos=pgen0.pos, vel=vel)

    # --------------------------------------------------
    # Grid and tile setup

    tile_grid = runko.TileGrid(conf)

    if not tile_grid.initialized_from_restart_file():
        for idx in tile_grid.local_tile_indices():
            tile = runko.pic.threeD.Tile(idx, conf)
            tile.batch_set_EBJ(Z, Ey, Ez, Bx, By, Bz, Z, Z, Z)
            if use_reflector: # shock: plasma between wall and injector
                tile.register_bc(wall)
                tile.register_bc(conducting_bc)
                tile.register_bc(upstream_bc)
                for _ in range(ppc):
                    tile.batch_inject_in_x_stripe(0, pgen0, walloc, injloc0)
                    tile.batch_inject_in_x_stripe(1, pgen1, walloc, injloc0)
            else: # cherenkov: drifting plasma fills the periodic box
                for _ in range(ppc):
                    tile.batch_inject_to_cells(0, pgen0)
                    tile.batch_inject_to_cells(1, pgen1)
            tile_grid.add_tile(tile, idx)

    # --------------------------------------------------
    # Configure and start simulation

    simulation = tile_grid.configure_simulation(conf)
    simulation.verbose_laps = False # do not print lap info every time; only statistics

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

        # --- particle push + current deposit + reflect (corrects J) ---
        x.prtcl_push()
        x.prtcl_deposit_current()
        x.grid_apply_bcs(runko.tools.comm_mode.pic_particle)

        # --- particle communicate ---
        x.comm_external(runko.tools.comm_mode.pic_particle)
        x.comm_local(runko.tools.comm_mode.pic_particle)

        if simulation.lap % 5 == 0:
            x.prtcl_sort()

        # --- current communicate ---
        x.comm_external(runko.tools.comm_mode.emf_J)
        x.comm_local(runko.tools.comm_mode.emf_J_exchange)
        x.comm_external(runko.tools.comm_mode.emf_J)
        x.comm_local(runko.tools.comm_mode.emf_J)
        x.grid_apply_bcs(runko.tools.comm_mode.emf_J)

        # --- current filter ---
        for i in range(n_filter_passes):
            if i > 0 and i % 3 == 0:
                x.comm_external(runko.tools.comm_mode.emf_J)
                x.comm_local(runko.tools.comm_mode.emf_J)
            x.grid_filter_current()
        x.grid_apply_bcs(runko.tools.comm_mode.emf_J)

        # --- second half B push + B BCs ---
        x.grid_push_half_b()
        x.grid_apply_bcs(runko.tools.comm_mode.emf_B)
        x.comm_external(runko.tools.comm_mode.emf_B)
        x.comm_local(runko.tools.comm_mode.emf_B)

        # --- E push + E BCs + add current ---
        x.grid_push_e()
        x.grid_apply_bcs(runko.tools.comm_mode.emf_E)
        x.grid_add_current()
        x.grid_apply_bcs(runko.tools.comm_mode.emf_E)
        x.comm_external(runko.tools.comm_mode.emf_E)
        x.comm_local(runko.tools.comm_mode.emf_E)

        # --- advance BCs: wall position (for moving wall; no-op for stationary) ---
        x.grid_advance_bcs()

        # --- moving particle injector ---
        if use_reflector:
            injector.inject(simulation, [(0, pgen0), (1, pgen1)], ppc)

        # --- IO ---
        runtime.mpi_barrier()
        x.io_average_kinetic_energy()
        x.io_average_B_energy_density()
        x.io_average_E_energy_density()
        x.io_ram_usage()

        if simulation.lap % output_interval == 0:
            runtime.mpi_barrier()
            x.io_emf_snapshot()

            #x.io_prtcl_snapshot()

            runtime.mpi_barrier()
            x.io_spectra_snapshot()

            simulation.log_timer_statistics()
            simulation.reset_timers()

    simulation.for_each_lap(pic_simulation_step)
    simulation.log_timer_statistics()
