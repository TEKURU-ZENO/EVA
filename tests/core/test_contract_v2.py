"""Contract V2: what a module must say about itself before it may join a system.

V1 enforced *structure* -- a module could not touch a pool or publish a signal
it had not declared. It said nothing about *standing*: a new organ with no
registry entry and no evidence behind it could join an engine and nothing
noticed, so a run could rest on it without the output admitting as much.

V2 adds declarations with enforcement behind them. Two here:

* `evidence()` -- the tier standing behind this module's equations. The default
  is UNVALIDATED, so a module that says nothing is treated as the weakest
  thing it could be rather than waved through.
* `capabilities()` -- which V2 features this module uses. A module that uses
  one without declaring it is refused at assembly, so the declaration cannot
  drift away from the code.
"""

import pytest

from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.registry.coverage import unvalidated_components
from backend.simulation.core.capability import Capability, UndeclaredCapability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.core.evidence import EvidenceTier
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine


class Quiet(OrganSimulator):
    """Declares the V1 minimum and nothing more."""

    name = "quiet"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset({"plasma_glucose"})

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(derivatives={}, fluxes={"plasma_glucose": 1.0})

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Reproducing(Quiet):
    name = "reproducing"

    def evidence(self) -> EvidenceTier:
        return EvidenceTier.REPRODUCED


class TransportsWithoutSaying(Quiet):
    """Uses the transport feature but declares no capability for it."""

    name = "silent_transport"

    def transported_pairs(self) -> frozenset[tuple[str, str]]:
        return frozenset({("plasma_glucose", "portal_insulin")})


class TransportsAndSaysSo(TransportsWithoutSaying):
    name = "declared_transport"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.TRANSPORT})


def _engine(modules: dict[str, OrganSimulator]) -> CouplingEngine:
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(name="plasma_glucose", value=90.0, unit="mg/dL"),
            "portal_insulin": Pool(name="portal_insulin", value=0.0, unit="pmol/L"),
        }
    )
    params = ParameterSet(values={}, units={}, unsourced=[])
    for module in modules.values():
        module.initialize(params, module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


# -- evidence ------------------------------------------------------------


def test_a_module_that_declares_no_evidence_is_unvalidated():
    """Silence is the weakest claim, not an exemption from making one."""
    assert Quiet().evidence() is EvidenceTier.UNVALIDATED


def test_a_module_can_declare_a_stronger_tier():
    assert Reproducing().evidence() is EvidenceTier.REPRODUCED


def test_an_unvalidated_module_is_labelled_with_no_registry_entry():
    """The defect V2 closes: this module appears in no registry entry at all.

    Before `evidence()` existed, `unvalidated_components` read the registry
    only, so a module nobody had written an entry for contributed to a run
    that then declared nothing about it.
    """
    engine = _engine({"quiet": Quiet()})

    declared = unvalidated_components(engine)

    assert any("quiet" in entry for entry in declared), declared


def test_a_module_declaring_a_strong_tier_is_not_labelled():
    engine = _engine({"reproducing": Reproducing()})

    assert unvalidated_components(engine) == []


# -- capabilities --------------------------------------------------------


def test_using_a_feature_without_declaring_it_is_refused():
    with pytest.raises(UndeclaredCapability) as excinfo:
        _engine({"silent_transport": TransportsWithoutSaying()})

    message = str(excinfo.value)
    assert "silent_transport" in message
    assert "transport" in message


def test_declaring_the_capability_lets_the_module_assemble():
    engine = _engine({"declared_transport": TransportsAndSaysSo()})

    assert engine.evaluation_order() == ["declared_transport"]


def test_declarations_reach_the_serialized_description():
    module = TransportsAndSaysSo()
    module.initialize(
        ParameterSet(values={}, units={}, unsourced=[]), module.initial_state()
    )

    description = module.serialize()

    assert description["evidence"] == EvidenceTier.UNVALIDATED.value
    assert description["capabilities"] == [Capability.TRANSPORT.value]
