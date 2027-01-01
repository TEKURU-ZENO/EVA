"""Composing the pinned modules into something that actually runs.

A module on its own is not a model: libcellml's analyser reports every port
variable as an unknown type and no states at all. These tests pin that fact,
and pin that connecting the declared ports turns the collection into a
determinate ODE system.
"""

from __future__ import annotations

import libcellml
import pytest

from backend.simulation.standards.cellml_composition import (
    RESPIRATORY_LOOP,
    compose_respiratory_loop,
    loop_modules,
    port_of,
    unconnected_entrances,
)
from backend.simulation.standards.cellml_reference import load_cellml_module


def test_a_single_module_is_not_a_determinate_system() -> None:
    """Why composition is necessary at all."""
    model = load_cellml_module("respiratory", "pulmonary_GE", "Albanese2016_v01")

    analyser = libcellml.Analyser()
    analyser.analyseModel(model)

    assert analyser.errorCount() > 0
    assert analyser.analyserModel().stateCount() == 0


def test_the_loop_connects_every_port_it_declares() -> None:
    """Each connection names a port type both ends actually declare."""
    for connection in RESPIRATORY_LOOP:
        source = port_of(connection.source, connection.port_type, "exit_ports")
        target = port_of(connection.target, connection.port_type, "entrance_ports")
        assert len(source["variables"]) == len(target["variables"])


def test_the_composed_loop_has_states() -> None:
    model = compose_respiratory_loop()

    analyser = libcellml.Analyser()
    analyser.analyseModel(model)

    assert analyser.analyserModel().stateCount() > 0


def test_the_composed_loop_carries_every_module_once() -> None:
    model = compose_respiratory_loop()

    names = [model.component(i).name() for i in range(model.componentCount())]

    assert len(names) == len(set(names))
    assert len(names) >= 9


def test_unconnected_entrances_are_named_rather_than_left_silent() -> None:
    """A boundary condition EVA must supply is a declaration, not a surprise."""
    missing = unconnected_entrances()

    assert missing
    for (module, port_type), variables in missing.items():
        assert variables
        assert isinstance(module, str)
        assert isinstance(port_type, str)


@pytest.mark.parametrize("connection", RESPIRATORY_LOOP, ids=lambda c: c.label)
def test_every_connection_joins_two_modules_in_the_loop(connection) -> None:
    names = {entry[1] for entry in loop_modules()}

    assert connection.source[1] in names
    assert connection.target[1] in names
