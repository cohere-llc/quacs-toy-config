# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Variables used by the Chapman parameterizations."""

from quacs.shapes import GridShape
from quacs.variables import VariableDefinition

moist_potential_temperature = VariableDefinition(
    "moist_potential_temperature",
    GridShape.CELL,
    "float",
    "K",
    "Moist potential temperature: theta * (1 + q_v * R_v / R_d)",
)
exner_function = VariableDefinition(
    "exner_function",
    GridShape.CELL,
    "float",
    "1",
    "Exner function",
)
base_state_pressure = VariableDefinition(
    "base_state_pressure",
    GridShape.CELL,
    "float",
    "Pa",
    "Base-state pressure",
)
perturbation_pressure = VariableDefinition(
    "perturbation_pressure",
    GridShape.CELL,
    "float",
    "Pa",
    "Pressure minus the base-state pressure",
)
scaled_dry_air_density = VariableDefinition(
    "scaled_dry_air_density",
    GridShape.CELL,
    "float",
    "kg m-3",
    "Dry air density divided by the vertical metric term",
)
vertical_metric = VariableDefinition(
    "vertical_metric",
    GridShape.CELL,
    "float",
    "1",
    "Vertical metric term, d(zeta)/dz",
)
water_vapor = VariableDefinition(
    "water_vapor",
    GridShape.CELL,
    "float",
    "kg kg-1",
    "Water vapor mass mixing ratio in dry air",
)
latitude = VariableDefinition(
    "latitude",
    GridShape.COLUMN,
    "float",
    "rad",
    "Latitude",
)
time_step = VariableDefinition(
    "time_step",
    GridShape.DOMAIN,
    "float",
    "s",
    "Model time step",
)
air_temperature = VariableDefinition(
    "air_temperature",
    GridShape.CELL,
    "float",
    "K",
    "Air temperature",
)
air_pressure = VariableDefinition(
    "air_pressure",
    GridShape.CELL,
    "float",
    "Pa",
    "Air pressure",
)
air_density = VariableDefinition(
    "air_density",
    GridShape.CELL,
    "float",
    "mol m-3",
    "Amount of air per volume",
)
dry_air_density = VariableDefinition(
    "dry_air_density",
    GridShape.CELL,
    "float",
    "kg m-3",
    "Mass of dry air per volume",
)
oxygen_photolysis_rate = VariableDefinition(
    "oxygen_photolysis_rate",
    GridShape.CELL,
    "float",
    "s-1",
    "Rate of photolysis of molecular oxygen",
)
ozone_photolysis_rate = VariableDefinition(
    "ozone_photolysis_rate",
    GridShape.CELL,
    "float",
    "s-1",
    "Rate of photolysis of ozone",
)
atomic_oxygen = VariableDefinition(
    "atomic_oxygen",
    GridShape.CELL,
    "float",
    "kg kg-1",
    "Atomic oxygen mass mixing ratio in dry air",
    transported=True,
)
oxygen = VariableDefinition(
    "oxygen",
    GridShape.CELL,
    "float",
    "kg kg-1",
    "Molecular oxygen mass mixing ratio in dry air",
    transported=True,
)
ozone = VariableDefinition(
    "ozone",
    GridShape.CELL,
    "float",
    "kg kg-1",
    "Ozone mass mixing ratio in dry air",
    transported=True,
)