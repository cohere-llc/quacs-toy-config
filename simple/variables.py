# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Variables used by the simple parameterizations."""

from quacs import PerCell, PerColumn


class base_state_pressure(PerCell[float]):
    """base-state pressure"""

    units = "Pa"


class foo(PerCell[float]):
    """fooooo"""

    units = "Pa"


class bar(PerColumn[float]):
    """baaaar"""

    units = "Pa"
