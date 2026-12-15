# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Variables used by the Chapman parameterizations."""

from quacs import PerCell, PerColumn, PerDomain, PerSurfaceCell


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


class wind_speed(PerCell[float]):
    """Horizontal wind speed"""

    units = "m s-1"
    hook_scoped = True


class specific_humidity(PerCell[float]):
    """Mass of water vapor per mass of moist air"""

    units = "kg kg-1"
    hook_scoped = True


class layer_thickness(PerCell[float]):
    """Height of a grid cell, from its lower to its upper interface"""

    units = "m"
    hook_scoped = True


class surface_temperature(PerSurfaceCell[float]):
    """Temperature of the ground or water surface"""

    units = "K"


class surface_pressure(PerSurfaceCell[float]):
    """Air pressure at the surface"""

    units = "Pa"


class surface_downward_shortwave_flux(PerSurfaceCell[float]):
    """Downward shortwave radiation at the surface"""

    units = "W m-2"


class snow_depth(PerSurfaceCell[float]):
    """Depth of the snow on the ground"""

    units = "m"


class soil_moisture(PerSurfaceCell[float]):
    """Volume of water per volume of soil, near the top of the soil"""

    units = "m3 m-3"
    hook_scoped = True


class precipitation_rate(PerSurfaceCell[float]):
    """Rate of rainfall at the surface, as a depth of water per time"""

    units = "m s-1"
    hook_scoped = True


class land_cover(PerSurfaceCell[int]):
    """Land cover category of the surface, as the host application numbers them"""

    units = "1"


class month(PerDomain[int]):
    """Month of the year, from 1 to 12"""

    units = "1"
