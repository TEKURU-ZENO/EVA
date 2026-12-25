"""Shared test support.

`assert_conforms_to_contract` lives here rather than in `backend/` because it
is test-only: production code should not carry a self-inspection harness.
Every organ module's test suite uses it, so it is a fixture rather than an
import.
"""

from types import MappingProxyType

import pytest

from backend.digital_human.state.schema import OrganState
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator


def _assert_conforms_to_contract(organ: OrganSimulator) -> None:
    """Check an initialised organ honours the `OrganSimulator` contract."""
    assert isinstance(organ, OrganSimulator)
    assert organ.name, "an organ must name itself"

    required = organ.required_pools()
    contributed = organ.contributed_pools()
    assert isinstance(required, frozenset)
    assert isinstance(contributed, frozenset)

    organ.validate()

    state = organ.initial_state()
    assert isinstance(state, OrganState)

    inputs = {pool: 1.0 for pool in required}
    signals = dict.fromkeys(organ.required_signals(), 1.0)
    derivatives = organ.step(0.0, inputs, state, signals)

    assert isinstance(derivatives, OrganDerivatives)
    assert set(derivatives.signals) <= organ.provided_signals(), (
        "step published a signal the organ did not declare"
    )
    assert set(derivatives.derivatives) == set(state.variables), (
        "step must return one derivative per state variable: "
        f"got {sorted(derivatives.derivatives)}, "
        f"state has {sorted(state.variables)}"
    )
    assert set(derivatives.fluxes) <= contributed, (
        "step returned a flux to a pool the organ did not declare"
    )
    assert isinstance(organ.get_outputs(), MappingProxyType | dict)

    payload = organ.serialize()
    assert isinstance(payload, dict)
    assert payload.get("name") == organ.name


@pytest.fixture
def assert_conforms_to_contract():
    return _assert_conforms_to_contract
