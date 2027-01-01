"""The whole cardiovascular system, with the regulated nephron swapped in.

Assembling it is the test. The engine refuses a signal with two producers, a
signal with none, a unit mismatch across a boundary, a flux to an undeclared
pool and a cycle in the signal graph -- so a system that assembles at all is
evidence that the regulated modules are drop-in replacements and that the
loops they close are acyclic in the signal graph, with the pools carrying
what has to come back round.
"""

from __future__ import annotations

import math
from collections import Counter

import pytest

from backend.organs.cardiovascular.system import cardiovascular_modules
from backend.organs.renal import regulated_system


def test_the_regulated_system_assembles() -> None:
    engine = regulated_system.regulated_renal_system()
    names = set(engine.evaluation_order())
    assert "regulated_glomerular_filtration" in names
    assert "glomerular_filtration" not in names
    # One swap each, not five additions.
    assert len(names) == len(cardiovascular_modules())


def test_every_module_the_swap_does_not_touch_is_the_pinned_one() -> None:
    swapped = set(regulated_system.REPLACES)
    regulated_names = set(regulated_system.regulated_renal_modules())
    pinned_names = set(cardiovascular_modules())
    assert pinned_names - regulated_names == swapped
    assert len(regulated_names - pinned_names) == len(swapped)


def test_the_right_hand_side_is_finite() -> None:
    engine = regulated_system.regulated_renal_system()
    rhs = engine.assemble_rhs()
    start = engine.initial_vector()
    assert start.size, "the assembled system has no states"
    rates = rhs(0.0, start)
    for name, value in zip(engine.variable_names(), rates, strict=True):
        assert math.isfinite(value), f"{name} is {value}"


def test_the_pinned_system_is_unchanged_by_all_of_this() -> None:
    # WP-04's equivalence claim is about these modules. If swapping a module
    # in elsewhere could change them, the claim would no longer hold.
    pinned = cardiovascular_modules()
    regulated_system.regulated_renal_modules()
    again = cardiovascular_modules()
    assert set(pinned) == set(again)
    for name in pinned:
        assert type(pinned[name]) is type(again[name]), name


def test_the_regulated_system_carries_the_extra_state_the_loop_needs() -> None:
    # Compared by variable name, not by module-qualified name: the swap
    # renames the modules it replaces, so a qualified comparison would report
    # the glomerulus's three states as new when they are the same states.
    def variables(modules: dict[str, object]) -> list[str]:
        return sorted(
            variable
            for module in modules.values()
            for variable in module.initial_state().variables  # type: ignore[attr-defined]
        )

    pinned = variables(cardiovascular_modules())  # type: ignore[arg-type]
    regulated = variables(regulated_system.regulated_renal_modules())  # type: ignore[arg-type]

    gained = Counter(regulated) - Counter(pinned)
    lost = Counter(pinned) - Counter(regulated)
    # Aldosterone gains its secretion state; nothing is lost.
    assert dict(gained) == {"aldosterone_secretion_signal": 1}
    assert not lost


def test_the_glucose_excretion_kidney_is_untouched_by_the_swap() -> None:
    assert "kidney" not in regulated_system.REPLACES
    assert not any("kidney" in name for name in regulated_system.REPLACES)


@pytest.mark.parametrize(
    "signal",
    ["aldosterone_concentration", "adh_concentration", "natriuretic_peptide"],
)
def test_each_restored_hormone_has_exactly_one_producer(signal: str) -> None:
    producers = [
        name
        for name, module in regulated_system.regulated_renal_modules().items()
        if signal in module.provided_signals()
    ]
    assert len(producers) == 1, producers
