# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""MPAS fields that are only used to derive the variables that parameterizations use."""

from quacs import PerCell


class theta_m(PerCell[float]):
    """Moist potential temperature: theta * (1 + q_v * R_v / R_d)"""

    units = "K"


class exner(PerCell[float]):
    """Exner function"""

    units = "1"


class pressure_base(PerCell[float]):
    """Base-state pressure"""

    units = "Pa"


class pressure_p(PerCell[float]):
    """Pressure minus the base-state pressure"""

    units = "Pa"


class rho_zz(PerCell[float]):
    """Dry air density divided by the vertical metric term"""

    units = "kg m-3"


class zz(PerCell[float]):
    """Vertical metric term, d(zeta)/dz"""

    units = "1"


class qv(PerCell[float]):
    """Water vapor mass mixing ratio in dry air"""

    units = "kg kg-1"
