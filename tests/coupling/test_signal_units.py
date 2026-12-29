"""Units on signals, and the only kind of conversion EVA allows.

A signal is the one value that crosses between modules without a declared
unit anywhere. `provided_signals` returns bare names; the pancreas publishes
a secretion rate and the liver reads it, and nothing in between has ever said
what either thought the number meant. A producer that switched from mg/dL to
mmol/L would change every result and break no test.

Contract V2 gives signals units and checks them where they cross. The
existing rule stands -- `backend/digital_human/state/units.py` says EVA never
converts silently, "because silent conversion is how a unit bug turns into a
number that looks plausible and is wrong". So a mismatch still raises. What
V2 adds is the escape the message already pointed at: the consumer may
*declare* the conversion, with a reason, and then it happens in the open.
"""

from typing import ClassVar

import pytest

from backend.digital_human.state.quantities import Quantity, UnitConversion
from backend.digital_human.state.schema import OrganState, ParameterSet, Pool
from backend.digital_human.state.units import UnitMismatch
from backend.simulation.core.capability import Capability, UndeclaredCapability
from backend.simulation.core.contracts import OrganDerivatives, OrganSimulator
from backend.simulation.coupling.blood import BloodCompartment
from backend.simulation.coupling.engine import CouplingEngine

PUBLISHED_MG_DL = 90.0
#: 1 mg/dL of glucose is 1/18.0156 mmol/L. Rounded here on purpose: the test
#: cares that the declared factor is applied, not that it is the right factor.
MG_DL_TO_MMOL_L = 1.0 / 18.0156


class Producer(OrganSimulator):
    """Publishes a glucose concentration, in mg/dL, and says so."""

    name = "producer"

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({"glucose_concentration"})

    def signal_units(self) -> dict[str, str]:
        return {"glucose_concentration": "mg/dL"}

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={}, signals={"glucose_concentration": PUBLISHED_MG_DL}
        )

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Agreeing(OrganSimulator):
    """Reads the signal and expects the unit the producer publishes."""

    name = "agreeing"
    seen: ClassVar[list[float]] = []

    def required_pools(self) -> frozenset[str]:
        return frozenset()

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({"glucose_concentration"})

    def required_signal_units(self) -> dict[str, str]:
        return {"glucose_concentration": "mg/dL"}

    def initial_state(self) -> OrganState:
        return OrganState(variables={}, units={})

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        type(self).seen = [signals["glucose_concentration"]]
        return OrganDerivatives(derivatives={})

    def get_outputs(self):
        return {}

    def validate(self) -> None:
        return None


class Disagreeing(Agreeing):
    """Expects mmol/L and declares no conversion."""

    name = "disagreeing"

    def required_signal_units(self) -> dict[str, str]:
        return {"glucose_concentration": "mmol/L"}


class Converting(Disagreeing):
    """Expects mmol/L and says how to get there."""

    name = "converting"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset({Capability.UNIT_CONVERSION})

    def signal_conversions(self) -> dict[str, UnitConversion]:
        return {
            "glucose_concentration": UnitConversion(
                from_unit="mg/dL",
                to_unit="mmol/L",
                factor=MG_DL_TO_MMOL_L,
                note="this module's equations are written in SI concentration",
            )
        }


class ConvertingSilently(Converting):
    """Declares the conversion and not the capability."""

    name = "silent_converter"

    def capabilities(self) -> frozenset[Capability]:
        return frozenset()


class WrongWayRound(Converting):
    """Declares a conversion whose source unit is not what is published."""

    name = "wrong_way"

    def signal_conversions(self) -> dict[str, UnitConversion]:
        return {
            "glucose_concentration": UnitConversion(
                from_unit="mmol/L",
                to_unit="mg/dL",
                factor=18.0156,
                note="backwards on purpose",
            )
        }


class RateConsumer(Agreeing):
    """Reads a pool's summed derivative, and declares a unit for it."""

    name = "rate_consumer"

    def required_signals(self) -> frozenset[str]:
        return frozenset({"rate:plasma_glucose"})

    def required_signal_units(self) -> dict[str, str]:
        return {"rate:plasma_glucose": "mg/kg/min"}

    def _compute(self, t, inputs, state, signals) -> OrganDerivatives:
        type(self).seen = [signals["rate:plasma_glucose"]]
        return OrganDerivatives(derivatives={})


class RateConsumerWithWrongUnit(RateConsumer):
    name = "confused_rate_consumer"

    def required_signal_units(self) -> dict[str, str]:
        return {"rate:plasma_glucose": "mmol/L/min"}


def _engine(modules: dict[str, OrganSimulator]) -> CouplingEngine:
    blood = BloodCompartment(
        pools={
            "plasma_glucose": Pool(name="plasma_glucose", value=178.0, unit="mg/kg"),
        }
    )
    params = ParameterSet(values={}, units={}, unsourced=[])
    for module in modules.values():
        module.initialize(params, module.initial_state())
    return CouplingEngine(modules=modules, blood=blood)


# -- the quantity itself -------------------------------------------------


def test_a_quantity_will_not_convert_itself_without_being_told_how():
    """`to` takes a conversion. There is no table of factors to fall back on."""
    glucose = Quantity(value=PUBLISHED_MG_DL, unit="mg/dL")

    with pytest.raises(UnitMismatch) as excinfo:
        glucose.to("mmol/L")

    assert "mmol/L" in str(excinfo.value)


def test_a_quantity_converts_when_given_the_conversion():
    glucose = Quantity(value=PUBLISHED_MG_DL, unit="mg/dL")
    conversion = UnitConversion(
        from_unit="mg/dL",
        to_unit="mmol/L",
        factor=MG_DL_TO_MMOL_L,
        note="clinical reporting unit",
    )

    converted = glucose.to("mmol/L", conversion)

    assert converted.unit == "mmol/L"
    assert converted.value == pytest.approx(PUBLISHED_MG_DL * MG_DL_TO_MMOL_L)


def test_a_conversion_that_does_not_start_where_the_quantity_is_is_refused():
    glucose = Quantity(value=PUBLISHED_MG_DL, unit="mg/dL")
    conversion = UnitConversion(
        from_unit="mmol/L", to_unit="mg/dL", factor=18.0156, note="backwards"
    )

    with pytest.raises(UnitMismatch):
        glucose.to("mg/dL", conversion)


def test_a_conversion_must_say_why_it_is_allowed():
    """The note is the whole point: a bare factor is a silent conversion."""
    with pytest.raises(ValueError):
        UnitConversion(from_unit="mg/dL", to_unit="mmol/L", factor=0.0555, note="")


# -- signals across a boundary -------------------------------------------


def test_agreeing_units_assemble_and_the_value_passes_through():
    engine = _engine({"producer": Producer(), "agreeing": Agreeing()})

    engine.assemble_rhs()(0.0, engine.initial_vector())

    assert Agreeing.seen == [PUBLISHED_MG_DL]


def test_a_unit_mismatch_on_a_signal_is_refused_at_assembly():
    """Caught when the system is built, not on the first evaluation."""
    with pytest.raises(UnitMismatch) as excinfo:
        _engine({"producer": Producer(), "disagreeing": Disagreeing()})

    message = str(excinfo.value)
    assert "glucose_concentration" in message
    assert "mg/dL" in message and "mmol/L" in message


def test_a_declared_conversion_is_applied_to_that_consumer_only():
    engine = _engine({"producer": Producer(), "converting": Converting()})

    engine.assemble_rhs()(0.0, engine.initial_vector())

    assert Converting.seen == [pytest.approx(PUBLISHED_MG_DL * MG_DL_TO_MMOL_L)]


def test_a_conversion_pointing_the_wrong_way_is_refused():
    with pytest.raises(UnitMismatch):
        _engine({"producer": Producer(), "wrong_way": WrongWayRound()})


def test_converting_without_declaring_the_capability_is_refused():
    with pytest.raises(UndeclaredCapability) as excinfo:
        _engine({"producer": Producer(), "silent_converter": ConvertingSilently()})

    assert "unit conversion" in str(excinfo.value)


# -- units the engine itself supplies -------------------------------------


def test_the_engine_gives_a_rate_signal_the_pool_unit_per_minute():
    engine = _engine({"rate_consumer": RateConsumer()})

    assert engine.signal_units()["rate:plasma_glucose"] == "mg/kg/min"


def test_a_wrong_unit_on_an_engine_supplied_rate_is_refused():
    with pytest.raises(UnitMismatch) as excinfo:
        _engine({"confused": RateConsumerWithWrongUnit()})

    assert "mg/kg/min" in str(excinfo.value)
