# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""Sets initial values for gas-phase chemical species."""

from collections.abc import Mapping

from quacs import QuacsState, VariableSpec
from quacs.accessors import Variable
from quacs.variables import Definition


class InitialComposition:
    """Sets the amount that each species starts from, in every grid cell.

    `amounts` gives the amount for the variable definition of each species, in the
    units that the host application holds the species in. A species that is not given
    an amount is left as it is.

    The chemistry owns the species, so the host application creates them as zero. This
    parameterization runs once, before the first time step.
    """

    name = "initial_composition"

    def __init__(self, amounts: Mapping[Definition, float]) -> None:
        self._amounts = dict(amounts)

    def register_variables(self) -> list[VariableSpec]:
        return [definition.update() for definition in self._amounts]

    def run(self, state: QuacsState) -> None:
        def fill(species: Variable, amount: float) -> None:
            species.set(amount)

        for definition, amount in self._amounts.items():
            state.for_each_cell(fill, definition, float(amount))
