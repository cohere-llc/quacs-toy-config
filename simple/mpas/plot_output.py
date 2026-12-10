# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Plots results from runs of the simple configuration

Usage: plot_output.py [OUTPUT_NC] [--time INDEX] [--outdir DIR]
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # save to pngs
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

TIME_DIM = "Time"
CELL_DIM = "nCells"
LEVEL_DIM = "nVertLevels"


def read(ds, name, time_index, dims):
    """Return variable `name` at one output time, with its dimensions ordered as `dims`."""
    var = ds.variables[name]
    names = [d for d in var.dimensions if d != TIME_DIM]
    if sorted(names) != sorted(dims):
        raise SystemExit(
            f"{name} has dimensions {var.dimensions}; expected {dims}, optionally with {TIME_DIM}"
        )
    index = tuple(time_index if d == TIME_DIM else slice(None) for d in var.dimensions)
    return np.transpose(var[index], [names.index(d) for d in dims]).astype(float)


def plot_profiles(foo, pressure, path):
    """Plot the horizontal mean of foo and pressure_base at each level."""
    levels = np.arange(1, foo.shape[1] + 1)
    fig, (ax_foo, ax_pressure) = plt.subplots(
        1, 2, sharey=True, figsize=(9, 5), constrained_layout=True
    )

    ax_foo.plot(foo.mean(axis=0), levels, "o-", label="foo")
    ax_foo.plot(
        0.001 * pressure.mean(axis=0), levels, "k--", label="0.001 x pressure_base"
    )
    ax_foo.set_xlabel("horizontal-mean foo [Pa]")
    ax_foo.set_ylabel("level (1 = surface)")
    ax_foo.legend()

    ax_pressure.plot(pressure.mean(axis=0), levels, "o-", color="tab:red")
    ax_pressure.set_xlabel("horizontal-mean pressure_base [Pa]")

    fig.suptitle("Vertically resolved horizontal means")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_maps(lon, lat, foo_column_mean, bar, path):
    """Plot maps of column-average foo, bar, and their difference."""
    diff = bar - foo_column_mean
    vmin = min(foo_column_mean.min(), bar.min())
    vmax = max(foo_column_mean.max(), bar.max())
    limit = np.abs(diff).max() or 1.0
    panels = [
        (foo_column_mean, "column-average foo [Pa]", "viridis", vmin, vmax),
        (bar, "bar [Pa]", "viridis", vmin, vmax),
        (diff, "bar: column-average foo [Pa]", "RdBu_r", -limit, limit),
    ]

    fig, axes = plt.subplots(
        3, 1, sharex=True, figsize=(9, 11), constrained_layout=True
    )
    for ax, (values, title, cmap, lo, hi) in zip(axes, panels):
        points = ax.scatter(lon, lat, c=values, s=12, cmap=cmap, vmin=lo, vmax=hi)
        fig.colorbar(points, ax=ax)
        ax.set_title(title)
        ax.set_ylabel("latitude [°]")
        ax.set_xlim(-180, 180)
        ax.set_ylim(-90, 90)
    axes[-1].set_xlabel("longitude [°]")

    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "output",
        nargs="?",
        type=Path,
        default=Path("data/jw_480km/output.nc"),
        help="MPAS output file (default: %(default)s)",
    )
    parser.add_argument(
        "--time",
        type=int,
        default=-1,
        help="index of the output time to plot (default: last)",
    )
    parser.add_argument(
        "--outdir",
        type=Path,
        help="where to write the plots (default: next to the output file)",
    )
    args = parser.parse_args()
    outdir = args.outdir or args.output.parent
    outdir.mkdir(parents=True, exist_ok=True)

    with Dataset(args.output) as ds:
        ds.set_auto_mask(False)
        foo = read(ds, "foo", args.time, (CELL_DIM, LEVEL_DIM))
        pressure = read(ds, "pressure_base", args.time, (CELL_DIM, LEVEL_DIM))
        bar = read(ds, "bar", args.time, (CELL_DIM,))
        lat = np.degrees(read(ds, "latCell", args.time, (CELL_DIM,)))
        lon = np.degrees(read(ds, "lonCell", args.time, (CELL_DIM,)))
    lon = np.where(lon > 180.0, lon - 360.0, lon)

    foo_column_mean = foo.mean(axis=1)
    print(
        f"max |foo - 0.001 * pressure_base| = {np.abs(foo - 0.001 * pressure).max():.3e}"
    )
    print(
        f"max |bar - column-average foo|    = {np.abs(bar - foo_column_mean).max():.3e}"
    )

    plot_profiles(foo, pressure, outdir / "profiles.png")
    plot_maps(lon, lat, foo_column_mean, bar, outdir / "column_average.png")
    print(f"Wrote {outdir / 'profiles.png'} and {outdir / 'column_average.png'}")


if __name__ == "__main__":
    main()
