# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Species definitions for the Chapman mechanism."""

from collections.abc import Callable

import numpy as np

import musica.mechanism_configuration as mc
from quacs import PerCell, VariableSpec
from quacs.micm import host_species

from parameterizations.dry_deposition.wesley import (
    LandCoverTypes as LCT,
    SeasonalValues,
    Seasons as SNS,
    Species as Wesley,
)


host_variables: dict[str, VariableSpec] = {}


def tracked(variable: VariableSpec) -> mc.Species:
    host_variables[variable.name] = variable
    return host_species(variable)


# -------------------------------------------------------------------------
# Common property calculation functions
# -------------------------------------------------------------------------

def van_t_hoff(ref_value: float, dH: float, ref_temp: float) -> Callable[(...), float]:
    """Generates a van't Hoff function.
    
    `ref_value` is the value of the calculated property at the reference temperature `ref_temp`.
    `dH` is the standard enthalpy change
    """
    def calc(temperature: float) -> float:
        return ref_value * np.exp(dH * (1.0 / temperature - 1.0 / ref_temp))
    return calc



# -------------------------------------------------------------------------
# Short-lived species (not tracked across time steps)
# -------------------------------------------------------------------------

class atomic_oxygen(mc.Species):
    """Atomic oxygen"""

    name = "atomic_oxygen"
    
O = atomic_oxygen()


# -------------------------------------------------------------------------
# Long-lived species (registered as per-cell variables with the host model)
# -------------------------------------------------------------------------

class oxygen(PerCell[float], mc.Species):
    """Molecular oxygen mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.0319988  # kg mol-1
    transported = True


O2 = tracked(oxygen.own())


class ozone(PerCell[float], mc.Species):
    """Ozone mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.0479982  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(1.13e-2, 2300.0)
    wesley = Wesley(
        reactivity=1.0,
        surface_resistance={
            LCT.URBAN: SeasonalValues({SNS.SUMMER: 300.0, SNS.AUTUMN: 300.0, SNS.LATE_AUTUMN: 300.0, SNS.WINTER: 600.0, SNS.SPRING: 300.0, }),
            LCT.AGRICULTURAL: SeasonalValues({SNS.SUMMER: 150.0, SNS.AUTUMN: 150.0, SNS.LATE_AUTUMN: 150.0, SNS.WINTER: 3500.0, SNS.SPRING: 150.0, }),
            LCT.RANGE: SeasonalValues({SNS.SUMMER: 200.0, SNS.AUTUMN: 200.0, SNS.LATE_AUTUMN: 200.0, SNS.WINTER: 3500.0, SNS.SPRING: 200.0, }),
            LCT.DECIDUOUS: SeasonalValues({SNS.SUMMER: 200.0, SNS.AUTUMN: 200.0, SNS.LATE_AUTUMN: 200.0, SNS.WINTER: 3500.0, SNS.SPRING: 200.0, }),
            LCT.CONIFEROUS: SeasonalValues({SNS.SUMMER: 200.0, SNS.AUTUMN: 200.0, SNS.LATE_AUTUMN: 200.0, SNS.WINTER: 3500.0, SNS.SPRING: 200.0, }),
            LCT.MIXED_FOREST: SeasonalValues({SNS.SUMMER: 300.0, SNS.AUTUMN: 300.0, SNS.LATE_AUTUMN: 300.0, SNS.WINTER: 3500.0, SNS.SPRING: 300.0, }),
            LCT.WATER: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 2000.0, SNS.LATE_AUTUMN: 2000.0, SNS.WINTER: 2000.0, SNS.SPRING: 2000.0, }),
            LCT.BARREN: SeasonalValues({SNS.SUMMER: 400.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 400.0, SNS.WINTER: 400.0, SNS.SPRING: 400.0, }),
            LCT.WETLAND: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 800.0, SNS.LATE_AUTUMN: 1000.0, SNS.WINTER: 3500.0, SNS.SPRING: 1000.0, }),
            LCT.MIXED_RANGE: SeasonalValues({SNS.SUMMER: 180.0, SNS.AUTUMN: 180.0, SNS.LATE_AUTUMN: 180.0, SNS.WINTER: 3500.0, SNS.SPRING: 180.0, }),
            LCT.ROCKY: SeasonalValues({SNS.SUMMER: 200.0, SNS.AUTUMN: 200.0, SNS.LATE_AUTUMN: 200.0, SNS.WINTER: 3500.0, SNS.SPRING: 200.0, }),
        },
        lower_canopy_resistance={
            LCT.URBAN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.AGRICULTURAL: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 1000.0, SNS.WINTER: 1000.0, SNS.SPRING: 1000.0, }),
            LCT.RANGE: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 400.0, SNS.WINTER: 1000.0, SNS.SPRING: 500.0, }),
            LCT.DECIDUOUS: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 400.0, SNS.WINTER: 400.0, SNS.SPRING: 500.0, }),
            LCT.CONIFEROUS: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 1000.0, SNS.LATE_AUTUMN: 1000.0, SNS.WINTER: 1500.0, SNS.SPRING: 1500.0, }),
            LCT.MIXED_FOREST: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 600.0, SNS.LATE_AUTUMN: 600.0, SNS.WINTER: 600.0, SNS.SPRING: 700.0, }),
            LCT.WATER: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.BARREN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.WETLAND: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 800.0, SNS.WINTER: 800.0, SNS.SPRING: 600.0, }),
            LCT.MIXED_RANGE: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 600.0, SNS.WINTER: 1000.0, SNS.SPRING: 800.0, }),
            LCT.ROCKY: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 600.0, SNS.WINTER: 800.0, SNS.SPRING: 800.0, }),
        }
    )

O3 = tracked(ozone.own())


class sulfur_dioxide(PerCell[float], mc.Species):
    """Sulfur dioxide mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.064066  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(1.23e5, 3120.0)
    wesley = Wesley(
        reactivity=0.0,
        surface_resistance={
            LCT.URBAN: SeasonalValues({SNS.SUMMER: 400.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 400.0, SNS.WINTER: 100.0, SNS.SPRING: 500.0, }),
            LCT.AGRICULTURAL: SeasonalValues({SNS.SUMMER: 150.0, SNS.AUTUMN: 200.0, SNS.LATE_AUTUMN: 150.0, SNS.WINTER: 100.0, SNS.SPRING: 150.0, }),
            LCT.RANGE: SeasonalValues({SNS.SUMMER: 350.0, SNS.AUTUMN: 350.0, SNS.LATE_AUTUMN: 350.0, SNS.WINTER: 100.0, SNS.SPRING: 350.0, }),
            LCT.DECIDUOUS: SeasonalValues({SNS.SUMMER: 500.0, SNS.AUTUMN: 500.0, SNS.LATE_AUTUMN: 500.0, SNS.WINTER: 100.0, SNS.SPRING: 500.0, }),
            LCT.CONIFEROUS: SeasonalValues({SNS.SUMMER: 500.0, SNS.AUTUMN: 500.0, SNS.LATE_AUTUMN: 500.0, SNS.WINTER: 100.0, SNS.SPRING: 500.0, }),
            LCT.MIXED_FOREST: SeasonalValues({SNS.SUMMER: 100.0, SNS.AUTUMN: 100.0, SNS.LATE_AUTUMN: 200.0, SNS.WINTER: 100.0, SNS.SPRING: 200.0, }),
            LCT.WATER: SeasonalValues({SNS.SUMMER: 0.0, SNS.AUTUMN: 0.0, SNS.LATE_AUTUMN: 0.0, SNS.WINTER: 0.0, SNS.SPRING: 0.0, }),
            LCT.BARREN: SeasonalValues({SNS.SUMMER: 1000.0, SNS.AUTUMN: 1000.0, SNS.LATE_AUTUMN: 1000.0, SNS.WINTER: 1000.0, SNS.SPRING: 1000.0, }),
            LCT.WETLAND: SeasonalValues({SNS.SUMMER: 0.0, SNS.AUTUMN: 0.0, SNS.LATE_AUTUMN: 0.0, SNS.WINTER: 100.0, SNS.SPRING: 0.0, }),
            LCT.MIXED_RANGE: SeasonalValues({SNS.SUMMER: 220.0, SNS.AUTUMN: 300.0, SNS.LATE_AUTUMN: 200.0, SNS.WINTER: 100.0, SNS.SPRING: 250.0, }),
            LCT.ROCKY: SeasonalValues({SNS.SUMMER: 400.0, SNS.AUTUMN: 400.0, SNS.LATE_AUTUMN: 400.0, SNS.WINTER: 50.0, SNS.SPRING: 400.0, }),
        },
        lower_canopy_resistance={
            LCT.URBAN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.AGRICULTURAL: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 4000.0, }),
            LCT.RANGE: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 1e+36, SNS.SPRING: 4000.0, }),
            LCT.DECIDUOUS: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 9000.0, SNS.SPRING: 4000.0, }),
            LCT.CONIFEROUS: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 2000.0, SNS.LATE_AUTUMN: 3000.0, SNS.WINTER: 200.0, SNS.SPRING: 2000.0, }),
            LCT.MIXED_FOREST: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 4000.0, SNS.LATE_AUTUMN: 6000.0, SNS.WINTER: 400.0, SNS.SPRING: 3000.0, }),
            LCT.WATER: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.BARREN: SeasonalValues({SNS.SUMMER: 1e+36, SNS.AUTUMN: 1e+36, SNS.LATE_AUTUMN: 1e+36, SNS.WINTER: 1e+36, SNS.SPRING: 1e+36, }),
            LCT.WETLAND: SeasonalValues({SNS.SUMMER: 2500.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 9000.0, SNS.SPRING: 4000.0, }),
            LCT.MIXED_RANGE: SeasonalValues({SNS.SUMMER: 2000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 1e+36, SNS.SPRING: 4000.0, }),
            LCT.ROCKY: SeasonalValues({SNS.SUMMER: 4000.0, SNS.AUTUMN: 9000.0, SNS.LATE_AUTUMN: 9000.0, SNS.WINTER: 9000.0, SNS.SPRING: 8000.0, }),
        }
    )

SO2 = tracked(sulfur_dioxide.own())


class hydrogen(PerCell[float], mc.Species):
    """Molecular hydrogen mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.002016  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(7.8e-4, 500.0)
    wesley = Wesley(
        reactivity=0.0,
        soil_coefficients={
            LCT.URBAN: (0.0, 0.0, 0.0,),
            LCT.AGRICULTURAL: (0.0, -41.39, 16.85,),
            LCT.RANGE: (0.27, -0.472, 1.235,),
            LCT.DECIDUOUS: (0.0, -41.9, 19.7,),
            LCT.CONIFEROUS: (0.0, -41.9, 19.7,),
            LCT.MIXED_FOREST: (0.0, -41.9, 19.7,),
            LCT.WATER: (0.0, 0.0, 0.0,),
            LCT.BARREN: (0.0, 0.0, 0.0,),
            LCT.WETLAND: (0.0, 0.0, 0.0,),
            LCT.MIXED_RANGE: (0.0, -41.39, 17.7,),
            LCT.ROCKY: (0.0, 0.0, 1.0,),
        }
    )

H2 = tracked(hydrogen.own())


class carbon_monoxide(PerCell[float], mc.Species):
    """Carbon monoxide mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.02801  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(9.7e-4, 1300.0)
    wesley = Wesley(
        reactivity=0.028,
        soil_coefficients={
            LCT.URBAN: (0.0, 0.0, 0.0,),
            LCT.AGRICULTURAL: (0.0, -41.39, 16.85,),
            LCT.RANGE: (0.27, -0.472, 1.235,),
            LCT.DECIDUOUS: (0.0, -41.9, 19.7,),
            LCT.CONIFEROUS: (0.0, -41.9, 19.7,),
            LCT.MIXED_FOREST: (0.0, -41.9, 19.7,),
            LCT.WATER: (0.0, 0.0, 0.0,),
            LCT.BARREN: (0.0, 0.0, 0.0,),
            LCT.WETLAND: (0.0, 0.0, 0.0,),
            LCT.MIXED_RANGE: (0.0, -41.39, 17.7,),
            LCT.ROCKY: (0.0, 0.0, 1.0,),
        }
    )

CO = tracked(carbon_monoxide.own())


class peroxy_acetyl_nitrate(PerCell[float], mc.Species):
    """Peroxyacetyl nitrate (C2H3NO5) mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.12105  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(2.9, 5900.0)
    wesley = Wesley(
        reactivity=0.1,
        lamarque_coefficients={
            LCT.URBAN: (0.0, 0.0,),
            LCT.AGRICULTURAL: (0.006, 0.01,),
            LCT.RANGE: (0.002, 0.005,),
            LCT.DECIDUOUS: (0.009, 0.004,),
            LCT.CONIFEROUS: (0.015, 0.003,),
            LCT.MIXED_FOREST: (0.006, 0.005,),
            LCT.WATER: (0.0, 0.0,),
            LCT.BARREN: (0.0, 0.0,),
            LCT.WETLAND: (0.0, 0.0,),
            LCT.MIXED_RANGE: (0.002, 0.075,),
            LCT.ROCKY: (0.002, 0.002,),
        }
    )


class nitrogen_dioxide(PerCell[float], mc.Species):
    """Nitrogen dioxide mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.046  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(6.4e-3, 2500.0)
    wesley = Wesley(
        reactivity=0.1,
    )

NO2 = tracked(nitrogen_dioxide.own())


class nitrogen_monoxide(PerCell[float], mc.Species):
    """Nitrogen monoxide mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.03  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(1.9e-3, 1480.0)
    wesley = Wesley(
        reactivity = 0.0,
    )

NO = tracked(nitrogen_monoxide.own())


class nitric_acid(PerCell[float], mc.Species):
    """Nitric acid (HNO3) mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.063  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(2.1e5, 8700.0)
    wesley = Wesley(
        reactivity = 0.0,
    )

HNO3 = tracked(nitric_acid.own())


class hydrogen_peroxide(PerCell[float], mc.Species):
    """Hydrogen peroxide (H2O2) mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.034
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(8.3e4, 7400.0)
    wesley = Wesley(
        reactivity = 1.0,
    )

H2O2 = tracked(hydrogen_peroxide.own())


class formaldehyde(PerCell[float], mc.Species):
    """Formaldehyde (CH2O) mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.03  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(3.2e3, 7200.0)
    wesley = Wesley(
        reactivity=0.0,
    )

CH2O = tracked(formaldehyde.own())


class acetic_acid(PerCell[float], mc.Species):
    """Acetic acid (CH3OOH) mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.048  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(3.1e2, 5200.0)
    wesley = Wesley(
        reactivity=0.1,
    )

CH3OOH = tracked(acetic_acid.own())


class ammonia(PerCell[float], mc.Species):
    """Ammonia (NH3) mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.017
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(5.8e4, 4085.0)
    wesley = Wesley(
        reactivity=0.0,
    )

NH3 = tracked(ammonia.own())


class methane(PerCell[float], mc.Species):
    """Methane (CH4) mixing ratio"""

    units = "mol mol-1"
    molecular_weight_kg_mol = 0.016  # kg mol-1
    transported = True
    effective_Henrys_Law_Constant = van_t_hoff(1.3e-3, 1700.0)
    wesley = Wesley(
        reactivity=0.0,
    )

CH4 = tracked(methane.own())
