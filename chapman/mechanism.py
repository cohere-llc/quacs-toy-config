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
from collections.abc import Callable
from typing import Any

import musica.mechanism_configuration as mc
from quacs.micm import MicmChemistry

import species
import variables
from species import *

PER_MOLE = 6.02214076e23 * 1.0e-6  # cm3 molecule-1 to m3 mol-1

# third-body species (parameterized by MICM as air density)
M = mc.Species(name="M", is_third_body=True)

# Phase definitions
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


def is_micm_species(obj: Any) -> bool:
    return isinstance(obj, mc.Species)


class Chapman(MicmChemistry):

    def __init__(self, name:str, conversion: Callable) -> None:
        super().__init__(
            mechanism,
            species={
                s.name: species.host_variables.get(s.name)
                for _, s in inspect.getmembers(species, is_micm_species)
            },
            rate_parameters={
                rc.name: rc
                for _, rc in inspect.getmembers(variables, inspect.isclass)
                if rc.__module__ == variables.__name__
                and hasattr(rc, "is_rate_constant")
                and rc.is_rate_constant
            },
            temperature=variables.air_temperature,
            pressure=variables.air_pressure,
            air_density=variables.air_density,
            time_step=variables.time_step,
            conversion=conversion,
            name=name,
        )
