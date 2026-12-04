# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Diagnostic air properties derived from MPAS dynamics outputs."""

import variables

from quacs import QuacsState, attach_variables
from quacs.accessors import Variable

GAS_CONSTANT = 8.31446261815324  # J mol-1 K-1
VAPOR_TO_DRY_AIR_GAS_CONSTANT = 461.6 / 287.0  # R_v / R_d, as in MPAS


@attach_variables(
    [
        variables.moist_potential_temperature.read_only(),
        variables.exner_function.read_only(),
        variables.base_state_pressure.read_only(),
        variables.perturbation_pressure.read_only(),
        variables.scaled_dry_air_density.read_only(),
        variables.vertical_metric.read_only(),
        variables.water_vapor.read_only(),
        variables.air_temperature.own(),
        variables.air_pressure.own(),
        variables.air_density.own(),
        variables.dry_air_density.own(),
    ]
)
class MpasAir:
    """Calculates the temperature, pressure and densities of the air in every grid cell
    from the variables that the MPAS dynamics keeps up to date."""

    name = "mpas-air"

    def run(self, state: QuacsState) -> None:
        def set_air(
            moist_potential_temperature: Variable,
            exner_function: Variable,
            base_state_pressure: Variable,
            perturbation_pressure: Variable,
            scaled_dry_air_density: Variable,
            vertical_metric: Variable,
            water_vapor: Variable,
            air_temperature: Variable,
            air_pressure: Variable,
            air_density: Variable,
            dry_air_density: Variable,
        ) -> None:
            potential_temperature = moist_potential_temperature.get() / (
                1.0 + VAPOR_TO_DRY_AIR_GAS_CONSTANT * water_vapor.get()
            )
            temperature = potential_temperature * exner_function.get()
            pressure = base_state_pressure.get() + perturbation_pressure.get()
            air_temperature.set(temperature)
            air_pressure.set(pressure)
            air_density.set(pressure / (GAS_CONSTANT * temperature))
            dry_air_density.set(scaled_dry_air_density.get() * vertical_metric.get())

        state.for_each_cell(
            set_air,
            "moist_potential_temperature",
            "exner_function",
            "base_state_pressure",
            "perturbation_pressure",
            "scaled_dry_air_density",
            "vertical_metric",
            "water_vapor",
            "air_temperature",
            "air_pressure",
            "air_density",
            "dry_air_density",
        )
