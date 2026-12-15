# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Wesely parameterization for dry deposition rates

Python implementation of the Wesely (1989) gas dry deposition scheme, as in CAM
(mo_drydep.F90). The aerodynamic resistance follows Walcek et al. (1986).
"""

import math
from collections.abc import Callable, Iterable, Mapping
from types import SimpleNamespace
from typing import Annotated, Any

import variables
from quacs import PerCell, QuacsState, VariableSpec, define
from quacs.accessors import Column, Variable
from quacs.variables import Definition

from ._helpers import INPUTS, loss_rate_name, tables, validate
from .constants import GRAV, LARGE, P00, R_DRY, RIC, ROVCP, TMELT, VONKAR
from .types import LandCoverSet


def _physics(t: SimpleNamespace) -> tuple[Callable[..., int], Callable[..., float]]:
    """Compiles the calculations of the scheme, with the tables as constants.

    Returns a function for the season, and one for the deposition velocity [m s-1].
    """
    ri, rlu, rac, z0 = t.ri, t.rlu, t.rac, t.z0
    rgss, rgso, rcls, rclo = t.rgss, t.rgso, t.rcls, t.rclo
    known, water = t.known, t.water
    season_of, snow_season, snow_threshold = t.season_of, t.snow_season, t.snow_threshold
    reactivity, diffusivity, velocity_factor = t.reactivity, t.diffusivity, t.velocity_factor
    mesophyll, reference = t.mesophyll, t.reference
    wet_limit, wet_parallel, wet_override = t.wet_limit, t.wet_parallel, t.wet_override
    has_soil, soil, soil_factor = t.has_soil, t.soil, t.soil_factor
    soil_log, soil_active = t.soil_log, t.soil_active
    has_lamarque, lamarque, lamarque_active = t.has_lamarque, t.lamarque, t.lamarque_active

    def season_index(month, latitude, snow_depth):
        if month < 1 or month > 12:
            raise ValueError("The month must be from 1 to 12.")
        if snow_season >= 0 and snow_depth > snow_threshold:
            return snow_season
        return season_of[0 if latitude >= 0.0 else 1, month - 1]

    def aerodynamics(c, s, wind, t_air, p_air, q, t_sfc, p_sfc):
        """Aerodynamic resistance [s m-1] and friction velocity [m s-1] for the height of
        the air above the surface."""
        va = max(0.01, wind)
        moist = 1.0 + 0.61 * q
        # Virtual potential temperatures of the air and of the surface
        tha = t_air * (P00 / p_air) ** ROVCP * moist
        thg = t_sfc * (P00 / p_sfc) ** ROVCP * moist
        z = max(-R_DRY / GRAV * t_air * moist * math.log(p_air / p_sfc), 1.0)
        ribn = min(z * GRAV * (tha - thg) / thg / (va * va), RIC)
        unstable = ribn < 0.0

        # The product of the wind speed and friction velocity, for the tabulated roughness
        z0_c = z0[c, s]
        if z <= z0_c:
            raise ValueError("The lowest grid cell is not above the roughness length of the surface.")
        cvar = VONKAR / math.log(z / z0_c)
        if unstable:
            b = 9.4 * cvar**2 * math.sqrt(abs(ribn) * z / z0_c)
            ustar = cvar * va * math.sqrt(1.0 - 9.4 * ribn / (1.0 + 7.4 * b))
        else:
            ustar = cvar * va / (1.0 + 4.7 * ribn)
        uustar = va * ustar

        if water[c]:
            # The roughness of open water depends on the wind (Charnock relation)
            ustar = math.sqrt(max(0.0, uustar * cvar))
            z0_c = 0.016 * ustar**2 / GRAV + 1.5e-5 / (9.1 * max(ustar, 1.0e-6))
        z0_c = max(z0_c, 1.0e-6)
        cvar = VONKAR / math.log(z / z0_c)
        b = 9.4 * cvar**2 * math.sqrt(abs(ribn) * z / z0_c)
        hvar = (va / 0.74) * (tha - thg) * cvar**2
        if unstable:
            ustar = math.sqrt(
                max(0.0, cvar * uustar * math.sqrt(1.0 - 9.4 * ribn / (1.0 + 7.4 * b)))
            )
            h = hvar * (1.0 - 9.4 * ribn / (1.0 + 5.3 * b))
        else:
            ustar = math.sqrt(max(0.0, cvar * uustar / (1.0 + 4.7 * ribn)))
            h = hvar / (1.0 + 4.7 * ribn) ** 2
        if abs(h) < 1.0e-10:
            h = 1.0e-10

        # Stability correction, from the Monin-Obukhov length
        xmol = thg * ustar**2 / (VONKAR * GRAV * h)
        zovl = z / xmol
        if xmol < 0.0:
            zovl = max(-1.0, zovl)
            psih = math.exp(0.598 + 0.39 * math.log(-zovl) - 0.09 * math.log(-zovl) ** 2)
        else:
            psih = -5.0 * min(1.0, zovl)
        ra = max(0.0, (VONKAR - psih * cvar) / (max(ustar, 1.0e-6) * VONKAR * cvar))
        return ra, ustar

    def surface_resistance(i, c, s, heff, t_sfc, p_sfc, q, solar, rain, soilw):
        """Bulk surface resistance [s m-1], from four pathways in parallel: the stomata,
        the leaves of the upper canopy, the lower canopy, and the ground."""
        tc = t_sfc - TMELT
        dew = False
        if t_sfc >= TMELT:
            es = 611.0 * math.exp(5414.77 * tc / (TMELT * t_sfc))
            ws = 0.622 * es / (p_sfc - es)
            dew = ws / (1.0 + ws) <= q
        wet = dew or rain > 1.0e-7
        dewm = 3.0 if wet else 1.0
        # The stomata open with sunlight, and between 0 and 40 degrees C
        if t_sfc > TMELT and t_sfc < 313.15:
            crs = (1.0 + (200.0 / (solar + 0.1)) ** 2) * (400.0 / max(tc * (40.0 - tc), 1.0))
        else:
            crs = LARGE
        rdc = 100.0 * (1.0 + 1000.0 / (solar + 10.0))
        cts = 1000.0 * math.exp(-tc - 4.0)  # frost
        f0, drat = reactivity[i], diffusivity[i]

        # Ground
        rgsx = cts + 1.0 / (heff / (1.0e5 * max(rgss[c, s], 1.0)) + f0 / max(rgso[c, s], 1.0))
        if has_soil[i]:
            rgsx = LARGE
            if soil_active[i, s]:
                sw = max(0.1, min(soilw, 0.3))
                if soil_log[i, c]:
                    sw = math.log(sw)
                dv = soil[i, c, 2] + sw * (soil[i, c, 1] + sw * soil[i, c, 0])
                if dv > 0.0:
                    rgsx = soil_factor[i] / (dv * 1.0e-4)

        rsmx = LARGE
        rlux = LARGE
        rclx = LARGE
        if not water[c]:
            # Stomata and mesophyll
            rs = ri[c, s] * crs
            rsmx = dewm * rs * drat
            if mesophyll[i]:
                rsmx += 1.0 / (heff / 3000.0 + 100.0 * f0)
            if has_lamarque[i] and lamarque_active[i, s]:
                dv = lamarque[i, c, 0] * (
                    1.0 - math.exp(-lamarque[i, c, 1] * dewm * rs * drat * 1.0e-2)
                )
                if dv > 0.0:
                    rsmx = 1.0 / dv

            # Lower canopy, and the leaves of the upper canopy
            rclx = cts + 1.0 / (
                heff / (1.0e5 * max(rcls[c, s], 1.0)) + f0 / max(rclo[c, s], 1.0)
            )
            rlux = cts + rlu[c, s] / (1.0e-5 * heff + f0)
            if reference[i] != 0:
                if wet and t_sfc > TMELT:
                    k = 0 if dew else 1
                    rlux = wet_limit[i, k]
                    if wet_parallel[i, k]:
                        rlux = 1.0 / (1.0 / wet_limit[i, k] + 1.0 / (3.0 * rlu[c, s]))
                rclx = cts + (rcls[c, s] if reference[i] == 1 else rclo[c, s])
                rlux = cts + rlux
                if wet and not math.isnan(wet_override[i, c]):
                    rlux = wet_override[i, c]

        rc = 1.0 / (
            1.0 / max(rsmx, 1.0)
            + 1.0 / max(rlux, 1.0)
            + 1.0 / (rdc + max(rclx, 1.0))
            + 1.0 / (rac[c, s] + max(rgsx, 1.0))
        )
        return max(10.0, rc)

    def velocity(i, c, s, heff, wind, t_air, p_air, q, t_sfc, p_sfc, solar, rain, soilw):
        """Deposition velocity [m s-1] of species `i` on land cover category `c` in
        season `s`."""
        if c < 0 or c >= known.size or not known[c]:
            raise ValueError("A column has a land cover category with no Wesely land cover type.")
        ra, ustar = aerodynamics(c, s, wind, t_air, p_air, q, t_sfc, p_sfc)
        rb = diffusivity[i] ** 0.666 / max(ustar, 1.0e-6)  # quasi-laminar sublayer
        rc = surface_resistance(i, c, s, heff, t_sfc, p_sfc, q, solar, rain, soilw)
        return velocity_factor[i] / (ra + rb + rc)

    return season_index, velocity


def _kernel(
    henry: Callable[..., float],
    season_index: Callable[..., int],
    velocity: Callable[..., float],
) -> Callable[..., None]:
    """Returns the function that sets the loss rate of one species for a column."""

    def deposit(
        column: Column,
        loss_rate: Variable,
        air_temperature: variables.air_temperature,
        air_pressure: variables.air_pressure,
        wind_speed: variables.wind_speed,
        specific_humidity: variables.specific_humidity,
        layer_thickness: variables.layer_thickness,
        surface_temperature: variables.surface_temperature,
        surface_pressure: variables.surface_pressure,
        shortwave: variables.surface_downward_shortwave_flux,
        snow_depth: variables.snow_depth,
        soil_moisture: variables.soil_moisture,
        precipitation_rate: variables.precipitation_rate,
        land_cover: variables.land_cover,
        latitude: variables.latitude,
        month: Annotated[int, variables.month],
        species_index: int,
    ) -> None:
        # The column starts at the surface, so these are for the lowest grid cell. Host
        # applications may hold single precision values.
        t_sfc = float(surface_temperature.get())
        season = season_index(month, float(latitude.get()), float(snow_depth.get()))
        vd = velocity(
            species_index,
            land_cover.get(),
            season,
            henry(t_sfc),
            float(wind_speed.get()),
            float(air_temperature.get()),
            float(air_pressure.get()),
            float(specific_humidity.get()),
            t_sfc,
            float(surface_pressure.get()),
            float(shortwave.get()),
            float(precipitation_rate.get()),
            float(soil_moisture.get()),
        )
        loss_rate.set(vd / float(layer_thickness.get()))

    return deposit


class WeselyDeposition:
    """Sets the dry deposition loss rate [s-1] of each species in the grid cell at the
    surface, for a chemistry solver to apply. The rates are zero everywhere else.

    `species`: the variable definitions of the species that are deposited. Each needs
               a `wesely` property, `molecular_weight_kg_mol`, and
               `effective_Henrys_Law_Constant`.
    `land_cover`: the properties of the land cover types.
    `categories`: the land cover type of `land_cover` for each land cover category
                  number of the host application.

    `rates` has the loss rate variable of each species, by the name of the species. They
    are hook-scoped variables, named by `loss_rate_name`.

    Raises `ValueError` if a species or the land cover is missing something that the
    scheme uses.
    """

    name = "wesely"

    def __init__(
        self,
        species: Iterable[Definition],
        land_cover: LandCoverSet[Any, Any],
        categories: Mapping[int, Any],
    ) -> None:
        self._species = list(species)
        validate(self._species, land_cover, categories)
        self.tables = tables(self._species, land_cover, categories)
        season_index, velocity = _physics(self.tables)
        self.rates: dict[str, Definition] = {
            definition.name: define(
                loss_rate_name(definition),
                PerCell[float],
                units="s-1",
                description=f"Dry deposition loss rate of {definition.name}",
                hook_scoped=True,
                is_rate_constant=True,
            )
            for definition in self._species
        }
        self._kernels = [
            _kernel(definition.effective_Henrys_Law_Constant, season_index, velocity)
            for definition in self._species
        ]

    def register_variables(self) -> list[VariableSpec]:
        return [
            *(definition.read_only() for definition in INPUTS),
            *(rate.own() for rate in self.rates.values()),
        ]

    def run(self, state: QuacsState) -> None:
        for index, (kernel, rate) in enumerate(zip(self._kernels, self.rates.values(), strict=True)):
            state.for_each_column(kernel, loss_rate=rate, species_index=index)
