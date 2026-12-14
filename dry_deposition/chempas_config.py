# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""CheMPAS configuration for a simplified QUACS Chapman configuration using MICM."""

import inspect

import species
import variables
from mechanism import Chapman
from mpas import MpasAir
from parameterizations import InitialComposition, PhotoBomb
from quacs.micm import mass_mixing_ratios

# Convert between MPAS and MUSICA units for species amounts
MOLECULAR_WEIGTHS = {
    cls.name: cls.molecular_weight_kg_mol
    for _, cls in inspect.getmembers(species, inspect.isclass)
    if cls.__module__ == species.__name__ and hasattr(cls, "molecular_weight_kg_mol")
}

# defines the MICM parameterization for Chapman with the conversion to MPAS species amount units
chapman = Chapman(
    "chapman", mass_mixing_ratios(variables.dry_air_density, MOLECULAR_WEIGTHS)
)

# The parameterizations to run at each CheMPAS hook, in order.
hooks = {
    "initial_conditions": [InitialComposition()],
    "before_dynamics": [MpasAir(), PhotoBomb(), chapman],
}

# The MPAS names of the variables used by this set of parameterizations. `config_dt` is a
# namelist option. A variable with one value for the whole domain can be mapped to a
# namelist option in this way.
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
