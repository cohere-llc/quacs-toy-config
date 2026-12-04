# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""A stand-in for a real photolysis rate constant calculator."""

import math

import variables

from quacs import QuacsState, attach_variables
from quacs.accessors import Variable


@attach_variables(
    [
        variables.oxygen_photolysis_rate.own(),
        variables.ozone_photolysis_rate.own(),
        variables.latitude.read_only(),
        variables.air_pressure.read_only(),
    ]
)
class PhotoBomb:
    """Sets toy photolysis rates in every grid cell.

    The sun is overhead at the equator, at every longitude and all the time. The rates
    fall with the cosine of the latitude, and with pressure: they are `oxygen_rate` and
    `ozone_rate` [s-1] at the top of the atmosphere, and smaller by a factor of e for
    every `pressure_scale` [Pa] below it.
    """

    name = "photo-bomb"

    def __init__(
        self,
        oxygen_rate: float = 1.0e-10,
        ozone_rate: float = 5.0e-4,
        pressure_scale: float = 3000.0,
    ) -> None:
        self._oxygen_rate = oxygen_rate
        self._ozone_rate = ozone_rate
        self._pressure_scale = pressure_scale

    def run(self, state: QuacsState) -> None:
        def set_rates(
            oxygen_photolysis_rate: Variable,
            ozone_photolysis_rate: Variable,
            latitude: Variable,
            air_pressure: Variable,
            oxygen_rate: float,
            ozone_rate: float,
            pressure_scale: float,
        ) -> None:
            sunlight = max(math.cos(latitude.get()), 0.0)
            sunlight *= math.exp(-air_pressure.get() / pressure_scale)
            oxygen_photolysis_rate.set(oxygen_rate * sunlight)
            ozone_photolysis_rate.set(ozone_rate * sunlight)

        state.for_each_cell(
            set_rates,
            "oxygen_photolysis_rate",
            "ozone_photolysis_rate",
            "latitude",
            "air_pressure",
            self._oxygen_rate,
            self._ozone_rate,
            self._pressure_scale,
        )
