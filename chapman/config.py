# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""CheMPAS configuration for a simplified QUACS Chapman configuration using MICM."""

import variables
from mechanism import chemistry
from parameterizations import InitialComposition, MpasAir, PhotoBomb


# The parameterizations to run at each CheMPAS hook, in order.
hooks = {
    "initial_conditions": [InitialComposition()],
    "before_dynamics": [MpasAir(), PhotoBomb(), chemistry],
}

# The MPAS names of the variables that MPAS has. `config_dt` is a namelist option:
# a variable with one value for the whole domain can be mapped to one.
names = {
    variables.moist_potential_temperature: "theta_m",
    variables.exner_function: "exner",
    variables.base_state_pressure: "pressure_base",
    variables.perturbation_pressure: "pressure_p",
    variables.scaled_dry_air_density: "rho_zz",
    variables.vertical_metric: "zz",
    variables.water_vapor: "qv",
    variables.latitude: "latCell",
    variables.time_step: "config_dt",
}