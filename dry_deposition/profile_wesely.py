# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Profiles the Wesely dry deposition scheme.

Run inside the `quacs-toy` container with:
    /usr/local/quacs-venv/bin/python quacs-toy-config/dry_deposition/profile_wesely.py
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import species
from parameterizations.dry_deposition.wesely import (
    WESELY_DATA,
    LandCoverTypes,
    WeselyDeposition,
    depositing_species,
)
from quacs import VariableSpec
from quacs.array_host import ArrayHostAdapter
from quacs.profiler import ProfileReport, SimpleHost, profile
from quacs.shapes import GridShape

# The scheme sets the loss rate in the grid cell at the surface only. With one level,
# the times in the report are per column, and the mean of a loss rate over the domain
# is the loss rate at the surface.
NLEVELS = 1
SAMPLES = 50

# The compiled run needs many columns, or the time to start each operation hides the
# time per column. The interpreted run takes the same time per column for any number.
INTERPRETED_COLUMNS = 200
COMPILED_COLUMNS = 20_000

# The land cover categories of the host application are the land cover types of the
# scheme, numbered from 0, so that every type is sampled.
CATEGORIES = dict(enumerate(LandCoverTypes))

# The range of each variable that the scheme reads. Every sample has one value from
# each range, which is used for every column.
#
# The air pressure must stay below the surface pressure by enough that the lowest grid
# cell is above the roughness length of every land cover type.
RANGES = {
    "air_temperature": (240.0, 310.0),  # K
    "air_pressure": (9.60e4, 9.85e4),  # Pa
    "wind_speed": (0.1, 20.0),  # m s-1
    "specific_humidity": (1.0e-4, 2.0e-2),  # kg kg-1
    "layer_thickness": (20.0, 100.0),  # m
    "surface_temperature": (240.0, 315.0),  # K
    "surface_pressure": (9.90e4, 1.01e5),  # Pa
    "surface_downward_shortwave_flux": (0.0, 1000.0),  # W m-2
    "snow_depth": (0.0, 0.0125),  # m. Above 0.01 m is the snow season: 1 sample in 5
    "soil_moisture": (0.05, 0.45),  # m3 m-3
    "precipitation_rate": (0.0, 2.0e-7),  # m s-1. Above 1e-7 is rain: 1 sample in 2
    "land_cover": (0, len(CATEGORIES) - 1),
    "latitude": (-1.5, 1.5),  # rad
    "month": (1, 12),
}

def run(ncolumns: int, compiled: bool) -> ProfileReport:
    wesely = WeselyDeposition(depositing_species(species), WESELY_DATA, CATEGORIES)
    return profile(wesely, SimpleHost(ncolumns, NLEVELS, compiled), RANGES, samples=SAMPLES)


interpreted = run(INTERPRETED_COLUMNS, compiled=False)
compiled = run(COMPILED_COLUMNS, compiled=True)

print("Interpreted")
print(interpreted)
print("\nCompiled")
print(compiled)

# Both runs have the same samples, and every column of a sample has the same values.
for name, means in interpreted.ending_means.items():
    np.testing.assert_allclose(compiled.ending_means[name], means, rtol=1e-12)
print(
    f"\nThe two runs give the same results. Compiled is "
    f"{interpreted.mean / compiled.mean:.1f} times as fast as interpreted."
)
