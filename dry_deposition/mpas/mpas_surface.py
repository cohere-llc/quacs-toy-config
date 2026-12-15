# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Near-surface properties derived from MPAS dynamics and physics outputs."""

import math
from typing import Annotated

import variables
from quacs import QuacsState, attach_variables
from quacs.accessors import Column, Lower, Upper

from . import fields

MM_TO_M = 1.0e-3


@attach_variables(
    [
        fields.zonal_wind.read_only(),
        fields.meridional_wind.read_only(),
        fields.interface_height.read_only(),
        fields.soil_moisture_by_layer.read_only(),
        fields.grid_scale_precipitation.read_only(),
        fields.convective_precipitation.read_only(),
        variables.water_vapor.read_only(),
        variables.time_step.read_only(),
        variables.wind_speed.own(),
        variables.specific_humidity.own(),
        variables.layer_thickness.own(),
        variables.soil_moisture.own(),
        variables.precipitation_rate.own(),
    ]
)
class MpasSurface:
    """Calculates the wind speed, specific humidity and thickness of every grid cell, and
    the soil moisture and precipitation rate of every column, from the fields that MPAS
    keeps up to date.

    The soil moisture is that of the top soil layer. The precipitation rate needs an
    MPAS physics suite with cloud microphysics and convection.
    """

    name = "mpas-surface"

    def run(self, state: QuacsState) -> None:
        def set_cells(
            zonal_wind: fields.zonal_wind,
            meridional_wind: fields.meridional_wind,
            water_vapor: variables.water_vapor,
            bottom: Lower[fields.interface_height],
            top: Upper[fields.interface_height],
            wind_speed: variables.wind_speed,
            specific_humidity: variables.specific_humidity,
            layer_thickness: variables.layer_thickness,
        ) -> None:
            wind_speed.set(math.hypot(zonal_wind.get(), meridional_wind.get()))
            specific_humidity.set(water_vapor.get() / (1.0 + water_vapor.get()))
            layer_thickness.set(top.get() - bottom.get())

        def set_columns(
            column: Column,
            soil_by_layer: fields.soil_moisture_by_layer,
            grid_scale: fields.grid_scale_precipitation,
            convective: fields.convective_precipitation,
            soil_moisture: variables.soil_moisture,
            precipitation_rate: variables.precipitation_rate,
            time_step: Annotated[float, variables.time_step],
        ) -> None:
            soil_moisture.set(soil_by_layer.get(0))
            precipitation_rate.set(MM_TO_M * (grid_scale.get() + convective.get()) / time_step)

        state.for_each_cell(set_cells)
        state.for_each_column(set_columns)
