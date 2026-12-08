# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Toy Chapman mechanism for MICM solves.

The simplified mechanism includes:

    O2 + light -> O + O
    O + O2 + M -> O3 + M
    O3 + light -> O + O2
    O + O3     -> O2 + O2
"""

import inspect

import musica.mechanism_configuration as mc
from quacs.micm import MicmChemistry, mass_mixing_ratios

import variables 

PER_MOLE = 6.02214076e23 * 1.0e-6  # cm3 molecule-1 to m3 mol-1

O = mc.Species(name="O")
O2 = mc.Species(name="O2")
O3 = mc.Species(name="O3")
M = mc.Species(name="M", is_third_body=True)
gas = mc.Phase(name="gas", species=[O, O2, O3, M])

mechanism = mc.Mechanism(
    name="Chapman",
    species=[O, O2, O3, M],
    phases=[gas],
    reactions=[
        mc.Photolysis(name="O2", reactants=[O2], products=[(O, 2)], gas_phase=gas),
        mc.Arrhenius(
            name="O+O2",
            A=6.0e-34 * PER_MOLE**2,
            B=-2.4,
            reactants=[O, O2, M],
            products=[O3, M],
            gas_phase=gas,
        ),
        mc.Photolysis(name="O3", reactants=[O3], products=[O, O2], gas_phase=gas),
        mc.Arrhenius(
            name="O+O3",
            A=8.0e-12 * PER_MOLE,
            C=-2060.0,
            reactants=[O, O3],
            products=[(O2, 2)],
            gas_phase=gas,
        ),
    ],
)

# Convert from 
MOLAR_MASSES = {
    cls.name: cls.molar_mass
    for _, cls in inspect.getmembers(variables, inspect.isclass)
    if cls.__module__ == variables.__name__ and hasattr(cls, "molar_mass")
}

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
