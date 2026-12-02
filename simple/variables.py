# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Variables used by the simple parameterizations."""

from quacs.shapes import GridShape
from quacs.variables import VariableDefinition

base_state_pressure = VariableDefinition(
    "base_state_pressure",
    GridShape.CELL,
    "float",
    "Pa",
    "base-state pressure",
)

foo = VariableDefinition(
    "foo",
    GridShape.CELL,
    "float",
    "Pa",
    "fooooo",
)

bar = VariableDefinition(
    "bar",
    GridShape.COLUMN,
    "float",
    "Pa",
    "baaaar",
)
