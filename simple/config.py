# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""A QUACS configuration to run a simple set of toy parameterizations.

Set `config_quacs_config_file` to the path of this file
"""

from parameterizations import FooBar
import variables


parameterizations = [FooBar()]

hooks = {
    "initial_conditions": [],
    "before_dynamics": ["foobar"],
}

names = {
    variables.base_state_pressure: "pressure_base",
}
