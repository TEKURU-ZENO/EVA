"""The atria, as the pressure wave they contribute.

The reference has no atrial submodel. `LA_PULSE` lives inside
`Left_ventricle` and `RA_PULSE` inside `Right_ventricle`, each a call to the
same `atrium_pulse` body, and each added to the pressure of the vein feeding
that ventricle. Here they are modules of their own, for two reasons, one
physiological and one structural.

The physiological one: the atrial contraction is a chamber's contribution,
not a ventricle's. An encoding that puts it in the ventricle because that is
where it is consumed has lost the fact that there is an atrium.

The structural one: `LA_PULSE` depends on the cardiac timing and the systemic
arterial pressure, while the left ventricle's own flows depend on the
pulmonary venous pressure, which depends on `LA_PULSE`. Published from the
ventricle, that is a cycle through the pulmonary veins; published from the
atrium it is a chain. Nothing about the equations changes -- only which module
owns the one rule that was sitting on the wrong side of the seam.

An atrium here is a pressure source and nothing else. It holds no volume,
because the reference tracks none: atrial blood is part of the venous
compartment it adds its pulse to, so the model's six volumes still account for
all of it. Calling these modules "atria" names what the rule is, not a chamber
EVA simulates.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    assignment Left_ventricle__LA_PULSE  -> LeftAtrium
    assignment Right_ventricle__RA_PULSE -> RightAtrium
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState
from backend.organs.cardiovascular.functions import atrium_pulse
from backend.organs.cardiovascular.signals import (
    LEFT_ATRIAL_PULSE,
    RIGHT_ATRIAL_PULSE,
    SYSTEMIC_ARTERIAL_PRESSURE,
)
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = ["LeftAtrium", "RightAtrium"]


class _Atrium(_Reproduced):
    """One `atrium_pulse` call, scaled by the systemic arterial pressure.

    Both atria take the *systemic* arterial pressure, including the right.
    That is the encoding's own wiring, not a transcription slip: `RA_PULSE`
    is `atrium_pulse_1(Left_ventricle__Cycle_Length,
    Right_ventricle__Systole_Length_R, Systemic_arteries__P_AL,
    Right_ventricle__Cycle_Time)`. A right atrial pulse scaled by the aortic
    pressure is hard to defend physiologically, and it is what the reference
    computes; this module reproduces the reference.
    """

    _cycle_time_pool: str
    _systole_length_pool: str
    _signal: str

    def required_pools(self) -> frozenset[str]:
        return frozenset(
            {"cardiac_cycle_length", self._cycle_time_pool, self._systole_length_pool}
        )

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def required_signals(self) -> frozenset[str]:
        return frozenset({SYSTEMIC_ARTERIAL_PRESSURE})

    def required_signal_units(self) -> Mapping[str, str]:
        return {SYSTEMIC_ARTERIAL_PRESSURE: "mmHg"}

    def provided_signals(self) -> frozenset[str]:
        return frozenset({self._signal})

    def signal_units(self) -> Mapping[str, str]:
        return {self._signal: "mmHg"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        return OrganDerivatives(
            derivatives={},
            signals={
                self._signal: atrium_pulse(
                    inputs["cardiac_cycle_length"],
                    inputs[self._systole_length_pool],
                    signals[SYSTEMIC_ARTERIAL_PRESSURE],
                    inputs[self._cycle_time_pool],
                )
            },
        )


class LeftAtrium(_Atrium):
    """Adds its pulse to the pulmonary venous pressure."""

    name = "left_atrium"

    _cycle_time_pool = "left_cycle_time"
    _systole_length_pool = "left_systole_length"
    _signal = LEFT_ATRIAL_PULSE


class RightAtrium(_Atrium):
    """Adds its pulse to the systemic venous pressure."""

    name = "right_atrium"

    _cycle_time_pool = "right_cycle_time"
    _systole_length_pool = "right_systole_length"
    _signal = RIGHT_ATRIAL_PULSE
