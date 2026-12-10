# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Variables used by the Chapman parameterizations."""

from quacs import PerCell, PerColumn, PerDomain


class moist_potential_temperature(PerCell[float]):
    """Moist potential temperature: theta * (1 + q_v * R_v / R_d)"""

    units = "K"


class exner_function(PerCell[float]):
    """Exner function"""

    units = "1"


class base_state_pressure(PerCell[float]):
    """Base-state pressure"""

    units = "Pa"


class perturbation_pressure(PerCell[float]):
    """Pressure minus the base-state pressure"""

    units = "Pa"


class scaled_dry_air_density(PerCell[float]):
    """Dry air density divided by the vertical metric term"""

    units = "kg m-3"


class vertical_metric(PerCell[float]):
    """Vertical metric term, d(zeta)/dz"""

    units = "1"


class water_vapor(PerCell[float]):
    """Water vapor mass mixing ratio in dry air"""

    units = "kg kg-1"


class latitude(PerColumn[float]):
    """Latitude"""

    units = "rad"


class time_step(PerDomain[float]):
    """Model time step"""

    units = "s"


class air_temperature(PerCell[float]):
    """Air temperature"""

    units = "K"


class air_pressure(PerCell[float]):
    """Air pressure"""

    units = "Pa"


class air_density(PerCell[float]):
    """Amount of air per volume"""

    units = "mol m-3"


class dry_air_density(PerCell[float]):
    """Mass of dry air per volume"""

    units = "kg m-3"


class oxygen_photolysis_rate(PerCell[float]):
    """Rate of photolysis of molecular oxygen"""

    name = "PHOTO.O2"
    units = "s-1"
    is_rate_constant = True
    hook_scoped = True
    clear_at_hook_start = False


class ozone_photolysis_rate(PerCell[float]):
    """Rate of photolysis of ozone"""

    name = "PHOTO.O3"
    units = "s-1"
    is_rate_constant = True
    hook_scoped = True
    clear_at_hook_start = False
