# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""CheMPAS configuration for a simplified QUACS Chapman configuration using MICM."""

import inspect

from quacs.micm import MicmChemistry, mass_mixing_ratios

import variables
from mechanism import mechanism
from parameterizations import InitialComposition, MpasAir, PhotoBomb

MOLAR_MASSES = {
    cls.name: cls.molar_mass
    for _, cls in inspect.getmembers(variables, inspect.isclass)
    if cls.__module__ == variables.__name__ and hasattr(cls, "molar_mass")
}  # kg mol-1

# define a MICM parameterization configured for MPAS
chemistry = MicmChemistry(
    mechanism,
    species={
        "O": variables.atomic_oxygen.own(),
        "O2": variables.oxygen.own(),
        "O3": variables.ozone.own(),
    },
    rate_parameters={
        "PHOTO.O2": variables.oxygen_photolysis_rate,
        "PHOTO.O3": variables.ozone_photolysis_rate,
    },
    temperature=variables.air_temperature,
    pressure=variables.air_pressure,
    air_density=variables.air_density,
    time_step=variables.time_step,
    conversion=mass_mixing_ratios(variables.dry_air_density, MOLAR_MASSES),
    name="chapman",
)

# Every parameterization in the set, in any order.
parameterizations = [MpasAir(), PhotoBomb(), InitialComposition(), chemistry]

# The parameterizations to run at each CheMPAS hook, in order. `micm` is the name of
# the `MicmChemistry` parameterization.
hooks = {
    "initial_conditions": ["initial_composition"],
    "before_dynamics": ["mpas-air", "photo-bomb", "chapman"],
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