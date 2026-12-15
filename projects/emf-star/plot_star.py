# Copyright 2026 - 2026, Miro Palmu, Joonas Nättilä and the runko contributors
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Plot E and B fields of the star simulation (star.py).

Reads the field snapshots {outdir}/flds_{lap}.bin written by x.io_emf_snapshot()
and shows, for each chosen field component:

  row 1: slice in the xy plane through the star centre (z = cen)
  row 2: slice in the xz plane through the star centre (y = cen)
  row 3: profile along x through the star centre

The stellar surface (rad_star) is drawn as a dashed circle, and the B holding
radius (rad_star - b_depth) as a dotted circle.

Usage (from this folder, after running star.py):

    python plot_star.py                       # latest snapshot, shown on screen
    python plot_star.py --lap 60              # a specific lap
    python plot_star.py --all                 # every snapshot -> star_output/plots/*.png
    python plot_star.py --vars ez by          # only some components
    python plot_star.py --vmax 0.5            # fixed colour range (same for every lap)
"""

import argparse
import re
from pathlib import Path

import numpy as np
import matplotlib

from runko.mpiio_reader import read_field_snapshot, read_header


# Colour maps as in projects/pic-shock/plot_shock_2d.py
CMAPS = {"e": "PiYG", "b": "BrBG", "j": "RdBu_r"}
LABELS = {
    "ex": r"$E_x$", "ey": r"$E_y$", "ez": r"$E_z$",
    "bx": r"$B_x$", "by": r"$B_y$", "bz": r"$B_z$",
    "jx": r"$J_x$", "jy": r"$J_y$", "jz": r"$J_z$",
}


def list_snapshots(outdir):
    """Return {lap: path} of all flds_{lap}.bin files in outdir."""
    snaps = {}
    for p in Path(outdir).glob("flds_*.bin"):
        m = re.fullmatch(r"flds_(\d+)\.bin", p.name)
        if m:
            snaps[int(m.group(1))] = p
    return dict(sorted(snaps.items()))


def plot_snapshot(path, args, fig=None):
    """Plot one snapshot file. Returns the figure."""
    import matplotlib.pyplot as plt

    hdr = read_header(path)
    flds = read_field_snapshot(path)   # each field is a (nz, ny, nx) array
    stride = hdr["stride"]
    nx, ny, nz = hdr["nx"], hdr["ny"], hdr["nz"]

    # Star centre in global cells; default as in star.py (box centre, on a node).
    full = (nx * stride, ny * stride, nz * stride)
    cen = args.cen if args.cen is not None else [n // 2 for n in full]
    ic, jc, kc = (min(c // stride, n - 1) for c, n in zip(cen, (nx, ny, nz)))

    # Cell coordinates relative to the star centre (cell edges for imshow).
    ext_x = (-cen[0], full[0] - cen[0])
    ext_y = (-cen[1], full[1] - cen[1])
    ext_z = (-cen[2], full[2] - cen[2])
    xs = np.arange(nx) * stride - cen[0]

    ncol = len(args.vars)
    if fig is None:
        fig = plt.figure(figsize=(3.2 * ncol, 9.0))
    axs = fig.subplots(3, ncol, squeeze=False,
                       gridspec_kw={"height_ratios": [1, 1, 0.6]})

    for col, var in enumerate(args.vars):
        if var not in flds:
            raise KeyError(f"{var} not in {path.name}; available: {list(flds)}")
        data = flds[var]
        xy = data[kc, :, :]   # (ny, nx)
        xz = data[:, jc, :]   # (nz, nx)
        prof = data[kc, jc, :]

        peak = max(float(np.abs(xy).max()), float(np.abs(xz).max()))
        zero = " = 0" if peak == 0 else ""
        vmax = args.vmax if args.vmax is not None else (peak if peak > 0 else 1.0)
        kw = dict(origin="lower", cmap=CMAPS[var[0]], vmin=-vmax, vmax=vmax,
                  interpolation="nearest")

        ax = axs[0, col]
        im = ax.imshow(xy, extent=(*ext_x, *ext_y), **kw)
        ax.set_title(f"{LABELS.get(var, var)}{zero}   (z = 0)")
        ax.set_xlabel("x - cen")
        ax.set_ylabel("y - cen")
        fig.colorbar(im, ax=ax, shrink=0.8)

        ax = axs[1, col]
        im = ax.imshow(xz, extent=(*ext_x, *ext_z), **kw)
        ax.set_title(f"{LABELS.get(var, var)}{zero}   (y = 0)")
        ax.set_xlabel("x - cen")
        ax.set_ylabel("z - cen")
        fig.colorbar(im, ax=ax, shrink=0.8)

        for ax in axs[:2, col]:
            for r, ls in ((args.rad_star, "--"), (args.rad_star - args.b_depth, ":")):
                if r > 0:
                    ax.add_patch(matplotlib.patches.Circle(
                        (0, 0), r, fill=False, ls=ls, lw=0.8, color="k"))
            if args.zoom:
                ax.set_xlim(-args.zoom, args.zoom)
                ax.set_ylim(-args.zoom, args.zoom)

        ax = axs[2, col]
        ax.plot(xs, prof, lw=1)
        ax.axhline(0, color="0.7", lw=0.5)
        for s in (-1, 1):
            ax.axvline(s * args.rad_star, color="k", ls="--", lw=0.8)
        ax.set_xlabel("x - cen  (y = z = 0)")
        ax.set_ylim(-vmax * 1.05, vmax * 1.05)
        if args.zoom:
            ax.set_xlim(-args.zoom, args.zoom)

    fig.suptitle(f"{path.parent.name}/{path.name}   lap {hdr['lap']}")
    fig.tight_layout()
    return fig


def main():
    parser = argparse.ArgumentParser(description="Plot E and B of star.py output")
    parser.add_argument("--outdir", default="star_output", help="folder with flds_*.bin (default: star_output)")
    parser.add_argument("--lap", type=int, default=None, help="lap to plot (default: latest)")
    parser.add_argument("--all", action="store_true", help="save a PNG of every snapshot to {outdir}/plots/")
    parser.add_argument("--save", action="store_true", help="save the PNG instead of showing it")
    parser.add_argument("--vars", nargs="+", default=["ex", "ey", "ez", "bx", "by", "bz"],
                        help="field components to plot (default: ex ey ez bx by bz)")
    parser.add_argument("--vmax", type=float, default=None, help="fixed colour range +-vmax (default: per panel)")
    parser.add_argument("--zoom", type=float, default=None, help="show only |x|,|y|,|z| < zoom around the star")
    parser.add_argument("--cen", type=int, nargs=3, default=None, help="star centre in cells (default: box centre)")
    parser.add_argument("--rad_star", type=float, default=8.0, help="stellar radius for the circle (default: 8, as in star.py)")
    parser.add_argument("--b_depth", type=float, default=1.0, help="B depth for the inner circle (default: 1, as in star.py)")
    args = parser.parse_args()

    snaps = list_snapshots(args.outdir)
    if not snaps:
        raise SystemExit(f"No flds_*.bin files in {args.outdir}. Run star.py first.")

    if args.all or args.save:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if args.all:
        plotdir = Path(args.outdir) / "plots"
        plotdir.mkdir(exist_ok=True)
        for lap, path in snaps.items():
            fig = plot_snapshot(path, args)
            out = plotdir / f"flds_{lap:06d}.png"
            fig.savefig(out, dpi=120)
            plt.close(fig)
            print(f"wrote {out}")
        return

    lap = args.lap if args.lap is not None else max(snaps)
    if lap not in snaps:
        raise SystemExit(f"No snapshot for lap {lap}. Available laps: {list(snaps)}")
    fig = plot_snapshot(snaps[lap], args)
    if args.save:
        out = Path(args.outdir) / f"flds_{lap:06d}.png"
        fig.savefig(out, dpi=120)
        print(f"wrote {out}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
