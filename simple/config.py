# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""A QUACS configuration to run a simple set of toy parameterizations.

Set `config_quacs_config_file` to the path of this file
"""

from parameterizations import FooBar
import variables


# Here we populate `parameterizations` with every parameterization in the set,
# in any order. If a parameterization is run multiple times, you still only
# list it once here.
parameterizations = [FooBar()]

# Here we tell QUACS which parameterizations to run at each CheMPAS embedded
# hook. EVERY hook must be included, even if no parameterizations are run
# for it. Parameterizations can be included as many times in the same and/or
# multiple hooks as needed. Parameterizations are run in the order listed.
hooks = {
    "initial_conditions": [],
    "before_dynamics": ["foobar"],
}

# Here we map the variables used by the parameterization set to the MPAS
# variable names. We only need entries here when the names differ between
# MPAS and the parameterization set variables.
names = {
    variables.base_state_pressure: "pressure_base",
}
