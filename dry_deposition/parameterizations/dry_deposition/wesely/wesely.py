# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Wesely parameterization for dry deposition rates

Python implementation of the Wesely (1989) gas dry deposition scheme, as in CAM
(mo_drydep.F90). The aerodynamic resistance follows Walcek et al. (1986).
"""

import inspect
import math
from collections.abc import Callable, Iterable, Mapping
from types import ModuleType, SimpleNamespace
from typing import Annotated, Any

import numpy as np
import variables
from quacs import PerCell, QuacsState, VariableSpec, define
from quacs.accessors import Column, Variable
from quacs.variables import Definition, is_definition

from .types import LandCoverSet, Reference, Species

WATER_KG_MOL = 0.018  # molecular weight of water, which diffusivities are relative to
LARGE = 1.0e36  # a resistance that lets nothing through [s m-1]
VONKAR = 0.4  # von Karman constant
GRAV = 9.80665  # m s-2
R_DRY = 287.04  # gas constant of dry air [J kg-1 K-1]
RIC = 0.2  # critical Richardson number
ROVCP = R_DRY / 1004.0
P00 = 1.0e5  # reference pressure [Pa]
TMELT = 273.15  # K

# The tables of a `LandCoverSet` with a value for each land cover type and season, by the
# names that the calculations use for them.
_SEASONAL = {
    "ri": "minimum_stomatal_resistance",
    "rlu": "upper_canopy_leaf_resistance",
    "rac": "canopy_aerodynamic_resistance",
    "z0": "roughness_length",
    "rgss": "ground_resistance_soluble",
    "rgso": "ground_resistance_reactive",
    "rcls": "lower_canopy_resistance_soluble",
    "rclo": "lower_canopy_resistance_reactive",
}

# The variables that the scheme reads
_INPUTS = (
    variables.air_temperature,
    variables.air_pressure,
    variables.wind_speed,
    variables.specific_humidity,
    variables.layer_thickness,
    variables.surface_temperature,
    variables.surface_pressure,
    variables.surface_downward_shortwave_flux,
    variables.snow_depth,
    variables.soil_moisture,
    variables.precipitation_rate,
    variables.land_cover,
    variables.latitude,
    variables.month,
)


def depositing_species(module: ModuleType) -> list[Definition]:
    """Returns the variable definitions in `module` that have a `wesely` property."""
    return [d for _, d in inspect.getmembers(module, is_definition) if hasattr(d, "wesely")]


def loss_rate_name(species: Definition) -> str:
    """Returns the name of the variable for the dry deposition loss rate of a species.

    This is MICM's name for the rate of a first-order loss reaction called
    `dry_deposition_<species>`.
    """
    return f"LOSS.dry_deposition_{species.name}"


def _seasons(land_cover: LandCoverSet[Any, Any]) -> list[Any]:
    """Every season of the set that `land_cover` uses, in the order of the tables."""
    return list(type(next(iter(land_cover.season_by_month.values()))))


def _validate(
    species: list[Definition],
    land_cover: LandCoverSet[Any, Any],
    categories: Mapping[int, Any],
) -> None:
    """Raises a `ValueError` that lists everything the scheme needs and was not given."""
    problems: list[str] = []
    if not categories or any(
        isinstance(index, bool) or not isinstance(index, int) or index < 0 for index in categories
    ):
        problems.append("`categories` must give a land cover type for category numbers >= 0")
    if set(land_cover.season_by_month) != set(range(1, 13)):
        problems.append("the land cover `season_by_month` needs every month, 1 to 12")
    if problems:
        raise ValueError(_message(problems))

    seasons = _seasons(land_cover)
    covers = set(categories.values())
    for field in _SEASONAL.values():
        table = getattr(land_cover, field)
        for cover in sorted(covers, key=str):
            values = table[cover].value if cover in table else {}
            if missing := [str(season) for season in seasons if season not in values]:
                problems.append(f"the land cover `{field}` has no value for '{cover}' in {missing}")

    names = [definition.name for definition in species]
    if repeated := sorted({name for name in names if names.count(name) > 1}):
        problems.append(f"these species were given more than once: {repeated}")
    for definition in species:
        label = f"species '{definition.name}'"
        wesely = getattr(definition, "wesely", None)
        if not isinstance(wesely, Species):
            problems.append(f"{label}: `wesely` must be a wesely `Species`, not {wesely!r}")
            continue
        weight = getattr(definition, "molecular_weight_kg_mol", None)
        if isinstance(weight, bool) or not isinstance(weight, (int, float)) or weight <= 0.0:
            problems.append(f"{label}: needs `molecular_weight_kg_mol` > 0 [kg mol-1]")
        henry = getattr(definition, "effective_Henrys_Law_Constant", None)
        if not callable(henry):
            problems.append(
                f"{label}: needs `effective_Henrys_Law_Constant`, a function of the "
                f"surface temperature [K] that returns [M atm-1]"
            )
        else:
            try:
                value = float(henry(298.0))
            except Exception as error:  # noqa: BLE001
                reason = str(error).strip().splitlines()[0]
                problems.append(f"{label}: `effective_Henrys_Law_Constant(298.0)` failed: {reason}")
            else:
                if not (math.isfinite(value) and value > 0.0):
                    problems.append(f"{label}: `effective_Henrys_Law_Constant(298.0)` is {value}")
        if isinstance(wesely.reactivity, bool) or not 0.0 <= wesely.reactivity <= 1.0:
            problems.append(f"{label}: `reactivity` must be between 0 and 1")
        if wesely.velocity_factor <= 0.0:
            problems.append(f"{label}: `velocity_factor` must be greater than 0")
        if wesely.reference is not None and (wesely.dew is None or wesely.rain is None):
            problems.append(f"{label}: a reference gas needs `dew` and `rain`")
        if wesely.reference is None and (
            wesely.dew is not None or wesely.rain is not None or wesely.wet_leaf_overrides
        ):
            problems.append(
                f"{label}: `dew`, `rain` and `wet_leaf_overrides` are only used for a "
                f"reference gas. Set `reference`."
            )
        for field, uptake in (
            ("soil_uptake", wesely.soil_uptake),
            ("lamarque_uptake", wesely.lamarque_uptake),
        ):
            if uptake is None:
                continue
            if missing := sorted(str(cover) for cover in covers - set(uptake.coefficients)):
                problems.append(f"{label}: `{field}` has no coefficients for {missing}")
    if problems:
        raise ValueError(_message(problems))


def _message(problems: list[str]) -> str:
    return "The Wesely dry deposition scheme cannot be set up:\n" + "\n".join(
        f"  - {problem}" for problem in problems
    )


def _tables(
    species: list[Definition],
    land_cover: LandCoverSet[Any, Any],
    categories: Mapping[int, Any],
) -> SimpleNamespace:
    """Returns the arrays that the calculations use.

    The land cover arrays are indexed by the host application's category number, then
    by season. The species arrays are indexed by the position of the species in
    `species`. `known` says which category numbers have a land cover type.
    """
    seasons = _seasons(land_cover)
    wesely = [definition.wesely for definition in species]
    ncat, nsea, nspe = max(categories) + 1, len(seasons), len(species)

    def seasonal(table: Mapping[Any, Any]) -> np.ndarray:
        out = np.zeros((ncat, nsea))
        for index, cover in categories.items():
            out[index] = [table[cover].value[season] for season in seasons]
        return out

    def coefficients(uptakes: list[Any], width: int) -> np.ndarray:
        out = np.zeros((nspe, ncat, width))
        for i, uptake in enumerate(uptakes):
            if uptake is not None:
                for index, cover in categories.items():
                    out[i, index] = uptake.coefficients[cover]
        return out

    def active(uptakes: list[Any]) -> np.ndarray:
        return np.array(
            [
                [uptake is not None and season not in uptake.inactive_seasons for season in seasons]
                for uptake in uptakes
            ],
            dtype=np.bool_,
        ).reshape(nspe, nsea)

    soil = [w.soil_uptake for w in wesely]
    lamarque = [w.lamarque_uptake for w in wesely]
    by_month = land_cover.season_by_month
    known = np.zeros(ncat, dtype=np.bool_)
    water = np.zeros(ncat, dtype=np.bool_)
    wet_override = np.full((nspe, ncat), np.nan)
    soil_log = np.zeros((nspe, ncat), dtype=np.bool_)
    for index, cover in categories.items():
        known[index] = True
        water[index] = cover in land_cover.open_water
        for i, w in enumerate(wesely):
            wet_override[i, index] = (w.wet_leaf_overrides or {}).get(cover, np.nan)
            soil_log[i, index] = soil[i] is not None and cover in soil[i].log_soil_moisture

    return SimpleNamespace(
        **{name: seasonal(getattr(land_cover, field)) for name, field in _SEASONAL.items()},
        known=known,
        water=water,
        # The season of each month, in the northern and then the southern hemisphere
        season_of=np.array(
            [
                [seasons.index(by_month[month]) for month in range(1, 13)],
                [seasons.index(by_month[(month + 5) % 12 + 1]) for month in range(1, 13)],
            ]
        ),
        snow_season=-1 if land_cover.snow_season is None else seasons.index(land_cover.snow_season),
        snow_threshold=float(land_cover.snow_depth_threshold),
        reactivity=np.array([w.reactivity for w in wesely], dtype=np.float64),
        # The diffusivity of water vapor relative to that of the species
        diffusivity=np.sqrt(
            np.array([d.molecular_weight_kg_mol for d in species], dtype=np.float64) / WATER_KG_MOL
        ),
        velocity_factor=np.array([w.velocity_factor for w in wesely], dtype=np.float64),
        mesophyll=np.array([w.mesophyll_resistance for w in wesely], dtype=np.bool_),
        reference=np.array(
            [{None: 0, Reference.SOLUBLE: 1, Reference.REACTIVE: 2}[w.reference] for w in wesely]
        ),
        # For dew and then rain
        wet_limit=np.array(
            [[np.nan if leaf is None else leaf.limit for leaf in (w.dew, w.rain)] for w in wesely]
        ).reshape(nspe, 2),
        wet_parallel=np.array(
            [[leaf is not None and leaf.dry_leaf_pathway for leaf in (w.dew, w.rain)] for w in wesely],
            dtype=np.bool_,
        ).reshape(nspe, 2),
        wet_override=wet_override,
        has_soil=np.array([uptake is not None for uptake in soil], dtype=np.bool_),
        soil=coefficients(soil, 3),
        soil_factor=np.array([1.0 if u is None else u.resistance_factor for u in soil]),
        soil_log=soil_log,
        soil_active=active(soil),
        has_lamarque=np.array([uptake is not None for uptake in lamarque], dtype=np.bool_),
        lamarque=coefficients(lamarque, 2),
        lamarque_active=active(lamarque),
    )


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
        _validate(self._species, land_cover, categories)
        self.tables = _tables(self._species, land_cover, categories)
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
            *(definition.read_only() for definition in _INPUTS),
            *(rate.own() for rate in self.rates.values()),
        ]

    def run(self, state: QuacsState) -> None:
        for index, (kernel, rate) in enumerate(zip(self._kernels, self.rates.values(), strict=True)):
            state.for_each_column(kernel, loss_rate=rate, species_index=index)
