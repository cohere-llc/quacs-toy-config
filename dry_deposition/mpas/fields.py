# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""MPAS fields that are only used to derive the variables that parameterizations use."""

from quacs import HOST_SIZED, PerCell, PerInterface, PerSurfaceCell


class zonal_wind(PerCell[float]):
    """Eastward wind at the centers of grid cells"""

    units = "m s-1"


class meridional_wind(PerCell[float]):
    """Northward wind at the centers of grid cells"""

    units = "m s-1"


class interface_height(PerInterface[float]):
    """Height of the interfaces between grid cells above mean sea level"""

    units = "m"


class soil_moisture_by_layer(PerSurfaceCell[float]):
    """Volume of water per volume of soil, in each soil layer from the top down"""

    units = "m3 m-3"
    extra_dimension = HOST_SIZED


class grid_scale_precipitation(PerSurfaceCell[float]):
    """Precipitation from the cloud microphysics in the last time step"""

    units = "mm"


class convective_precipitation(PerSurfaceCell[float]):
    """Precipitation from the convection scheme in the last time step"""

    units = "mm"
