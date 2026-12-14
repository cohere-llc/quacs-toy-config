# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Wesley scheme for dry deposition.

The enums `Seasons` and `LandCoverTypes` are defined as [FILL IN]

A different set of land-cover types and /or seasons can be used by defining
an instance `LandCoverSet[MyLandCoverTypesEnum, MySeasonsEnum]` populated
with the data for your seasons and land cover types.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from enum import StrEnum, auto
from typing import Optional

import musica.mechanism_configuration as mc


class Seasons(StrEnum):
    """Wesley seasons"""

    SUMMER = auto()
    """Mid-summer with lush vegetation"""

    AUTUMN = auto()
    """Autumn with unharvested crops"""
    
    LATE_AUTUMN = auto()
    """Late autumn after frost, no snow"""
    
    WINTER = auto()
    """Winter, snow on ground, subfreezing"""
    
    SPRING = auto()
    """Transitional spring with partially green short annuals"""


class LandCoverTypes(StrEnum):
    """Wesley land cover types"""

    URBAN = auto()
    """Urban land"""

    AGRICULTURAL = auto()
    """Agricultural land"""

    RANGE = auto()
    """Range land"""

    DECIDUOUS = auto()
    """Deciduous forest"""

    CONIFEROUS = auto()
    """Coniferous forest"""

    MIXED_FOREST = auto()
    """Mixed forest including wetland"""

    WATER = auto()
    """Water (salt and fresh)"""

    BARREN = auto()
    """Barren land, mostly desert"""

    WETLAND = auto()
    """Non-forested wetland"""

    MIXED_RANGE = auto()
    """Mixed agricultural and range land"""

    ROCKY = auto()
    """Rocky open areas with low growing shrubs"""


@dataclass(frozen=True)
class SeasonalValues[SNS=Seasons, T=float]:
    """Values of a property for each season."""

    value: dict[SNS, T]


@dataclass(frozen=True)
class Species[LCT=LandCoverTypes, SNS=Seasons]:
    """Properties of a chemical species for land cover types and seasons"""

    reactivity: float
    """Reactivity factor (0-1) [dimensionless].
    
    How chemically reactive the gas is, specifically toward biological surfaces.
    1 = highly reactive (e.g., O3)
    """

    surface_resistance: dict[LCT, SeasonalValues[SNS]] | None
    """Ground surface resistence [s/m].
    
    The ground surface resistance depends on the chemical nature of the gas. The
    ground absorbs SO2 and O3 through different mechanisms:
      - SO2 dissolves in soil water (acid rain chemistry)
      - O3 reacts with soil organic matter
    Wesely defined one table refrence for SO2 and one for O3. For any other gas,
    you interpolate between these two extremes using Henry's Law (H*) and
    reactivity (f0), as:
    ```
        Rgs_gas = cts + 1 / (H* / (1e5 * rgss) + f0 / rgso)
    ```
    """

    lower_canopy_resistance: dict[LCT, SeasonalValues[SNS]] | None
    """Lower canopy resistance [s/m]"""

    soil_coefficients: dict[LCT, tuple[float, ...]] | None
    """Polynomial coefficients for soil microbial consumption.
    
    Species like H2 and CO are deposited almost entirely by soil microbial
    consumption. This is different from the resistance framework used for other
    gases. The deposition rate depends on soil moisture in a non-linear way:
        Too dry -> no microbes active.
        Too wet -> oxygen limited. 
    The quadratic formula:
    ```
    dv_soil = h2_c[lt] + soilw * (h2_b[lt] + soilw * h2_a[lt])
    ```
    is a polynomial fit to measured soil uptake vs soil moisture.
    """

    lamarque_coefficients: dict[LCT, tuple[float, float]] | None
    """Lamarque empirical update coefficients (`c0`, `k`)
    
    These parameters are used to apply the J.F. Lamarque (JFL) modification in
    the CAM code for uptake, based on empirical observations.

    PAN (peroxyacetyl nitrate) has very low solubility (H* ~ 2.9 M/atm) AND
    low reactivity (f0 = 0.1). The standard Wesely formula gives unrealistically
    high Rc. But measurements show PAN does deposit, particularly on moist vegetated
    surfaces. The special exponential saturation formula is:
    ```
    Rsmx = 1 / (c0 * (1 - exp(-k * dewm * rs * drat * 1e-2)))
    ```
    At high stomatal resistance, PAN deposition reaches a maximum set by `c0`. 
    The `k` parameter controls how fast it saturates. This is purely empirical,
    fitted to match observations.
    """

@dataclass(frozen=True)
class LandCoverSet[LCT=LandCoverTypes, SNS=Seasons]:
    """Physical properties of the Wesley scheme for a collection of land cover
    types"""

    minimum_stomatal_resistance: dict[LCT, SeasonalValues[SNS]]
    """Minimum stomatal resistence [s/m]
    
    The resistance to gas diffusion through leaf pores (stomata) when they are
    maximally open (sunny, warm summer day). When they close (night, winter,
    drought), resistance shoots up to near-infinite. Depends on both what kind
    of vegetation it is AND what season it is.
    """
    
    upper_canopy_leaf_resistance: dict[LCT, SeasonalValues[SNS]]
    """Resistance of leaves in the upper canopy. [s/m]
    
    The resistance to gas uptake through the outer surface of leaves (cuticle)
    not through stomata, but through the waxy leaf coating. In autumn/winter,
    this value increases dramatically (leaves fall, cuticle dries out)
    so values go from 2000 to 9000 or 1e36.
    """

    roughness_length: dict[LCT, SeasonalValues[SNS]]
    """Roughness length [m]
    
    The aerodynamic roughness length [m], the height at which wind speed
    theoretically goes to zero due to surface friction. It characterizes how
    rough the surface is. Roughness order:
        forest > agricultural >  desert > water 
    It also changes with season: Crops grow in summer and harvested in fall
    and frozen/bare in winter
    Roughness length feeds directly into the aerodynamic resistance calculation:
    rougher surfaces (large z0) create more turbulence -> lower Ra ->
    faster deposition.
    """

    species: dict[mc.Species, Species[LCT, SNS]]
    """Gas-phase species properties for this combination of land cover and season"""

    get_season: Callable[(...), SNS]
    """A function that returns the Season enum value for the current season.
    
    The function arguments are:
    `month: int` - current month (1-12)
    `latitude: float` - latitude [degrees], positive = Northern Hemisphere
    `snow: float = 0.0` - snow depth [m]; defaults to 0.0 m
    """
