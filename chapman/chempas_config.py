# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""CheMPAS configuration for a simplified QUACS Chapman configuration using MICM."""

import inspect

import species
from mechanism import Chapman
from mpas import MAPPING, tracers
from parameterizations import InitialComposition, PhotoBomb
from quacs.variables import is_definition

SPECIES = [definition for _, definition in inspect.getmembers(species, is_definition)]

# The mass mixing ratios [kg kg-1] that the chemistry starts from, in every grid cell
INITIAL_COMPOSITION = {
    species.oxygen: 0.2314,
    species.ozone: 1.0e-7,
}

chapman = Chapman("chapman")

# The parameterizations to run at each CheMPAS hook, in order.
hooks = {
    "initial_conditions": [InitialComposition(INITIAL_COMPOSITION)],
    "before_dynamics": [PhotoBomb(), chapman],
}

# How MPAS provides the variables that the parameterizations use
mapping = {**MAPPING, **tracers(SPECIES)}