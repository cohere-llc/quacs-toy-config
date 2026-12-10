# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Sets initial values for gas-phase chemical species."""

import species
from quacs import QuacsState, attach_variables


@attach_variables([species.oxygen.update(), species.ozone.update()])
class InitialComposition:
    """Sets the mass mixing ratios that the chemistry starts from, in every grid cell.

    The chemistry owns the species, so MPAS creates them as zero. This parameterization
    runs once, before the first time step.
    """

    name = "initial_composition"

    def __init__(self, oxygen: float = 0.2314, ozone: float = 1.0e-7) -> None:
        self._oxygen = oxygen
        self._ozone = ozone

    def run(self, state: QuacsState) -> None:
        def fill(
            oxygen: species.oxygen,
            ozone: species.ozone,
            initial_oxygen: float,
            initial_ozone: float,
        ) -> None:
            oxygen.set(initial_oxygen)
            ozone.set(initial_ozone)

        state.for_each_cell(
            fill, initial_oxygen=self._oxygen, initial_ozone=self._ozone
        )
