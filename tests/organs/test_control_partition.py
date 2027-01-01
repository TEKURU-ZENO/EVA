"""The control layer partitions into nine organs that EVA can assemble."""

from __future__ import annotations

import pytest

from backend.organs.control.partition import (
    ControlComponent,
    component_name,
    control_modules,
    control_system,
    reproduces_reference,
)
from backend.simulation.core.evidence import EvidenceTier
from backend.simulation.standards import control_network as network


def test_there_is_one_organ_per_component() -> None:
    organs = control_modules()
    assert len(organs) == 9
    assert "body_fluid_control" in organs


def test_every_state_of_the_reference_is_owned_by_exactly_one_organ() -> None:
    organs = control_modules()
    owned: list[str] = []
    for organ in organs.values():
        owned.extend(organ.initial_state().variables)
    assert len(owned) == 33
    assert set(owned) == set(network.initial_state())
    assert len(set(owned)) == len(owned)


def test_the_body_fluid_organ_carries_the_irreducible_loop() -> None:
    # Nine submodels and nineteen states that cannot be separated without
    # cutting a feedback loop.
    organ = control_modules()["body_fluid_control"]
    assert len(organ.initial_state().variables) == 19
    for state in ("NAE", "KTOT", "VTW", "ADHC", "AMC", "AU1"):
        assert state in organ.initial_state().variables, state


def test_each_organ_starts_where_the_reference_starts() -> None:
    start = network.initial_state()
    for organ in control_modules().values():
        for name, value in organ.initial_state().variables.items():
            assert value == pytest.approx(start[name]), name


def test_the_nine_organs_assemble_into_one_engine() -> None:
    # The claim the component partition exists to support: condensing by
    # strongly-connected components always gives an acyclic graph, and the
    # engine refuses a cycle in the signal graph, so a system that builds is
    # a system whose control loops were cut in the right places.
    engine = control_system()
    engine.assemble_rhs()
    assert len(engine.evaluation_order()) == 9
    # 33 control states plus EVA's default pools, which these organs do not
    # touch and which the engine requires a compartment for.
    assert len(engine.variable_names()) == 38


def test_a_component_is_evaluated_after_the_components_it_reads() -> None:
    engine = control_system()
    engine.assemble_rhs()
    position = {name: index for index, name in enumerate(engine.evaluation_order())}
    for name in engine.evaluation_order():
        module = engine.module(name)
        for signal in module.required_signals():
            producers = [
                other
                for other in engine.evaluation_order()
                if signal in engine.module(other).provided_signals()
            ]
            assert len(producers) == 1, (signal, producers)
            assert position[producers[0]] < position[name], (signal, name)


def test_the_partition_reproduces_the_whole_network_exactly() -> None:
    # Nine organs exchanging signals compute what one undivided evaluation
    # of the same 176 rules computes. Not approximately: the same floats.
    ours = reproduces_reference()
    theirs = network.restored_derivatives(network.initial_state())
    assert set(ours) == set(theirs)
    for name, value in theirs.items():
        assert ours[name] == value, name


def test_every_organ_claims_reproduction_and_no_capability() -> None:
    for organ in control_modules().values():
        assert organ.evidence() is EvidenceTier.REPRODUCED
        assert organ.capabilities() == frozenset()


def test_no_organ_touches_a_pool() -> None:
    # The reference's volumes are its own internal variables, frozen at its
    # own operating point. Calling them EVA's blood would claim a shared
    # compartment that does not exist.
    for organ in control_modules().values():
        assert organ.required_pools() == frozenset()
        assert organ.contributed_pools() == frozenset()


def test_every_signal_is_declared_dimensionless() -> None:
    # Which is what the files say: four declare every quantity
    # dimensionless and fifteen never define the time unit they name.
    for organ in control_modules().values():
        for unit in organ.signal_units().values():
            assert unit == "dimensionless"
        for unit in organ.required_signal_units().values():
            assert unit == "dimensionless"


def test_the_algebraic_component_has_no_state_but_still_reads_its_inputs() -> None:
    organ = control_modules()["heart_rate_and_stroke_volume"]
    assert organ.initial_state().variables == {}
    assert organ.required_signals() == frozenset({"AUR", "HMD"})


def test_an_unnamed_component_is_refused() -> None:
    with pytest.raises(KeyError, match="no EVA name"):
        component_name(("NotASubmodel",))


def test_a_component_with_the_wrong_states_is_refused() -> None:
    organ = ControlComponent(("Angiotensin",))
    organ._states = ("NAE",)
    with pytest.raises(ValueError, match="are not the reference's"):
        organ.validate()
