# Copyright (C) 2026 University of Arizona and University Corporation for Atmospheric Research
# SPDX-License-Identifier: Apache-2.0
"""The toy foobar parameterization.

foobar sets the `foo` state variable to 1/1000 of the base-state pressure in each
grid cell. It then sets the column-average `foo` value to `bar`.
"""

import variables

from quacs import QuacsState, attach_variables
from quacs.accessors import Column, Variable


@attach_variables(
    [
        variables.base_state_pressure.read_only(),
        variables.foo.own(),
        variables.bar.own(),
    ]
)
class FooBar:
    """Sets `foo` to 1/1000 of the base-state pressure.
    
    Saves column-average `foo` values to `bar`.
    """

    name = "foobar"

    def run(self, state: QuacsState) -> None:
        def set_foo(
            pressure: Variable,
            foo: Variable,
        ) -> None:
            """Set foo in each grid cell."""
            foo.set(pressure.get() * 0.001)

        def set_bar(
            column: Column,
            foo: Variable,
            bar: Variable[int],
        ) -> None:
            """Set bar for each column."""
            avg_foo = 0.0
            n_foo = 0
            while True:
                avg_foo += foo.get()
                n_foo += 1
                if column.at_model_top():
                    break
                column.step_toward_model_top()
            bar.set(avg_foo / n_foo)

        # Apply the parameterization
        state.for_each_cell(
            set_foo,
            "base_state_pressure",
            "foo",
        )
        state.for_each_column(
            set_bar,
            "foo",
            "bar",
            start="surface",
        )
