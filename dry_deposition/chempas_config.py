# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""CheMPAS configuration for simplified Chapman chemistry with Wesely dry deposition,
using MICM."""

import inspect

import species
import variables
from mechanism import Chapman
from mpas import MODIS_TO_WESELY, MpasAir, MpasSurface, fields
from parameterizations import InitialComposition, PhotoBomb
from parameterizations.dry_deposition.wesely import (
    WESELY_DATA,
    WeselyDeposition,
    depositing_species,
)
from quacs.micm import mass_mixing_ratios
from quacs.variables import is_definition

# Convert between MPAS and MUSICA units for species amounts
MOLECULAR_WEIGTHS = {
    definition.name: definition.molecular_weight_kg_mol
    for _, definition in inspect.getmembers(species, is_definition)
}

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

# defines the MICM parameterization for Chapman with the conversion to MPAS species amount units
chapman = Chapman(
    "chapman",
    mass_mixing_ratios(variables.dry_air_density, MOLECULAR_WEIGTHS),
    wesely.rates.values(),
)

# The parameterizations to run at each CheMPAS hook, in order.
hooks = {
    "initial_conditions": [InitialComposition(INITIAL_COMPOSITION)],
    "before_dynamics": [MpasAir(), MpasSurface(), PhotoBomb(), wesely, chapman],
}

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
    variables.month: "quacs_month",
    variables.surface_temperature: "skintemp",
    variables.surface_downward_shortwave_flux: "swdnb",
    variables.snow_depth: "snowh",
    variables.land_cover: "ivgtyp",
    fields.zonal_wind: "uReconstructZonal",
    fields.meridional_wind: "uReconstructMeridional",
    fields.interface_height: "zgrid",
    fields.soil_moisture_by_layer: "smois",
    fields.grid_scale_precipitation: "rainncv",
    fields.convective_precipitation: "raincv",
}
