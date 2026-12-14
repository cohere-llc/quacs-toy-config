# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Wesley Land Cover data.

This module contains an instance of `LandCoverTypes` based on [FILL IN]
"""

import inspect
from typing import Any

import species
from .types import (
    LandCoverSet,
    LandCoverTypes as LCT,
    Seasons as SNS,
    SeasonalValues,
)
import musica.mechanism_configuration as mc


def is_micm_species(obj: Any) -> bool:
    return isinstance(obj, mc.Species)


def get_wesley_season(month: int, latitude: float, snow: float = 0.0) -> SNS:
    if snow > 0.01:
        return SNS.WINTER
    nh_map = {
        1: SNS.WINTER,  # January
        2: SNS.WINTER,  # February
        3: SNS.SPRING,  # March
        4: SNS.SPRING,  # April
        5: SNS.SUMMER,  # May
        6: SNS.SUMMER,  # June
        7: SNS.SUMMER,  # July
        8: SNS.SUMMER,  # August
        9: SNS.AUTUMN,  # September
        10: SNS.AUTUMN,  # October
        11: SNS.LATE_AUTUMN,  # November
        12: SNS.WINTER,  # December
    }
    if latitude >= 0:
        return nh_map[month]
    
    # Southern Hemisphere: shift by 6 months to flip seasons
    # In the Southern Hemisphere, July is winter, January is summer.
    # This is a simplification, real models use LAI (leaf area index) data to determine season per grid cell.
    # Our code uses this simple month/lat approach as a reasonable standalone approximation.
    sh_month = ((month - 1 + 6) % 12) + 1
    return nh_map[sh_month]


WESLEY_DATA = LandCoverSet(
    minimum_stomatal_resistance={
            LCT.URBAN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.AGRICULTURAL: SeasonalValues({SNS.SUMMER: 60.0, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 120.0, }),
            LCT.RANGE: SeasonalValues({SNS.SUMMER: 120.0, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 240.0, }),
            LCT.DECIDUOUS: SeasonalValues({SNS.SUMMER: 70.0, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 140.0, }),
            LCT.CONIFEROUS: SeasonalValues({SNS.SUMMER: 130.0, SNS.AUTUMN: 250.0, SNS.LATE_AUTUMN: 250.0, SNS.WINTER: 400.0, SNS.SPRING: 250.0, }),
            LCT.MIXED_FOREST: SeasonalValues({SNS.SUMMER: 100.0, SNS.AUTUMN: 500.0, SNS.LATE_AUTUMN: 500.0, SNS.WINTER: 800.0, SNS.SPRING: 190.0, }),
            LCT.WATER: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.BARREN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.WETLAND: SeasonalValues({SNS.SUMMER: 80.0, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 160.0, }),
            LCT.MIXED_RANGE: SeasonalValues({SNS.SUMMER: 100.0, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 200.0, }),
            LCT.ROCKY: SeasonalValues({SNS.SUMMER: 150.0, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 300.0, }),
    },
    upper_canopy_leaf_resistance={
            LCT.URBAN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.AGRICULTURAL: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 4000.0, }),
            LCT.RANGE: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 1e+36, SNS.SPRING: 4000.0, }),
            LCT.DECIDUOUS: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 1e+36, SNS.SPRING: 4000.0, }),
            LCT.CONIFEROUS: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 4000.0, SNS.LATE_AUTUMN: 4000.0, SNS.WINTER: 6000.0, SNS.SPRING: 2000.0, }),
            LCT.MIXED_FOREST: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 8000.0, SNS.LATE_AUTUMN: 8000.0, SNS.WINTER: 9000.0, SNS.SPRING: 3000.0, }),
            LCT.WATER: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.BARREN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.WETLAND: SeasonalValues({SNS.SUMMER: 2500.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 9000.0, SNS.SPRING: 4000.0, }),
            LCT.MIXED_RANGE: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 9000.0, SNS.SPRING: 4000.0, }),
            LCT.ROCKY: SeasonalValues({SNS.SUMMER: 4000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 9000.0, SNS.SPRING: 8000.0, }),
    },
    roughness_length={
            LCT.URBAN: SeasonalValues({SNS.SUMMER: 100.0, SNS.AUTUMN: 100.0, SNS.LATE_AUTUMN: 100.0, SNS.WINTER: 100.0, SNS.SPRING: 100.0, }),
            LCT.AGRICULTURAL: SeasonalValues({SNS.SUMMER: 200.0, SNS.AUTUMN: 150.0, SNS.LATE_AUTUMN: 10.0, SNS.WINTER: 10.0, SNS.SPRING: 50.0, }),
            LCT.RANGE: SeasonalValues({SNS.SUMMER: 100.0, SNS.AUTUMN: 100.0, SNS.LATE_AUTUMN: 100.0, SNS.WINTER: 10.0, SNS.SPRING: 80.0, }),
            LCT.DECIDUOUS: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 1500.0, SNS.LATE_AUTUMN: 1000.0, SNS.WINTER: 1000.0, SNS.SPRING: 1200.0, }),
            LCT.CONIFEROUS: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 2000.0, SNS.LATE_AUTUMN: 2000.0, SNS.WINTER: 2000.0, SNS.SPRING: 2000.0, }),
            LCT.MIXED_FOREST: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 1700.0, SNS.LATE_AUTUMN: 1500.0, SNS.WINTER: 1500.0, SNS.SPRING: 1500.0, }),
            LCT.WATER: SeasonalValues({SNS.SUMMER: 0.0, SNS.AUTUMN: 0.0, SNS.LATE_AUTUMN: 0.0, SNS.WINTER: 0.0, SNS.SPRING: 0.0, }),
            LCT.BARREN: SeasonalValues({SNS.SUMMER: 0.0, SNS.AUTUMN: 0.0, SNS.LATE_AUTUMN: 0.0, SNS.WINTER: 0.0, SNS.SPRING: 0.0, }),
            LCT.WETLAND: SeasonalValues({SNS.SUMMER: 300.0, SNS.AUTUMN: 200.0, SNS.LATE_AUTUMN: 100.0, SNS.WINTER: 50.0, SNS.SPRING: 200.0, }),
            LCT.MIXED_RANGE: SeasonalValues({SNS.SUMMER: 150.0, SNS.AUTUMN: 120.0, SNS.LATE_AUTUMN: 50.0, SNS.WINTER: 10.0, SNS.SPRING: 60.0, }),
            LCT.ROCKY: SeasonalValues({SNS.SUMMER: 200.0, SNS.AUTUMN: 140.0, SNS.LATE_AUTUMN: 120.0, SNS.WINTER: 50.0, SNS.SPRING: 120.0, }),
    },
    species={
        s: s.wesley
        for _, s in inspect.getmembers(species, is_micm_species)
        if hasattr(species, "wesley")
    },
    get_season=get_wesley_season,
)
