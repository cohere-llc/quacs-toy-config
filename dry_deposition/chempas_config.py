# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""CheMPAS configuration for simplified Chapman chemistry with Wesely dry deposition,
using MICM."""

import inspect

import species
from mechanism import Chapman
from mpas import MAPPING, MODIS_TO_WESELY, tracers
from parameterizations import InitialComposition, PhotoBomb
from parameterizations.dry_deposition.wesely import (
    WESELY_DATA,
    WeselyDeposition,
    depositing_species,
)
from quacs.variables import is_definition

SPECIES = [definition for _, definition in inspect.getmembers(species, is_definition)]

# The mass mixing ratios [kg kg-1] that the chemistry starts from, in every grid cell
INITIAL_COMPOSITION = {
    species.oxygen: 0.2314,
    species.ozone: 1.0e-7,
    species.sulfur_dioxide: 1.0e-9,
    species.hydrogen: 3.5e-8,
    species.carbon_monoxide: 1.0e-7,
    species.peroxy_acetyl_nitrate: 1.0e-9,
    species.nitrogen_dioxide: 1.0e-9,
    species.nitrogen_monoxide: 1.0e-10,
    species.nitric_acid: 1.0e-9,
    species.hydrogen_peroxide: 1.0e-9,
    species.formaldehyde: 1.0e-9,
    species.methyl_hydroperoxide: 1.0e-9,
    species.ammonia: 1.0e-9,
    species.methane: 1.0e-6,
}

# Dry deposition of every species that has properties for the Wesely scheme. MPAS is
# assumed to use its default land use data, MODIFIED_IGBP_MODIS_NOAH.
wesely = WeselyDeposition(depositing_species(species), WESELY_DATA, MODIS_TO_WESELY)

chapman = Chapman("chapman", wesely.rates.values())

# The parameterizations to run at each CheMPAS hook, in order.
hooks = {
    "initial_conditions": [InitialComposition(INITIAL_COMPOSITION)],
    "before_dynamics": [PhotoBomb(), wesely, chapman],
}

# How MPAS provides the variables that the parameterizations use
mapping = {**MAPPING, **tracers(SPECIES)}
