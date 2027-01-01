"""Whether the heart is in systole at all.

One rule, and it earns its own module because both ventricles read it and
neither owns it: `Systole` is 1 while *either* ventricle is contracting, and
each ventricle's pressure rule uses the difference between the pair's state
and its own. A ventricle that computed it for itself would be computing the
other ventricle's state.

    Systole := piecewise(0, (Systole_L == 0) && (Systole_R == 0), 1)

Both flags are pools, set by the ventricles' beat and valve-closure events, so
this module imposes no evaluation order on anything: it reads state, and state
is known before the right-hand side starts.

The equality against zero is transcribed as a threshold at one half. The flags
only ever hold exactly 0.0 or exactly 1.0 -- events assign them and nothing
integrates them -- so the two forms agree on every value the model produces,
and the threshold form does not depend on floating-point equality holding
across an event boundary.

**Provenance.** Transcribed from the committed
`models/published/cardiovascular/MODEL2202160001_flat.xml`:

    assignment Coordination_of_LV_and_RV_systolic_time_intervals__Systole
"""

from __future__ import annotations

from collections.abc import Mapping

from backend.digital_human.state.schema import OrganState
from backend.organs.cardiovascular.signals import SYSTOLE
from backend.organs.cardiovascular.systemic import _Reproduced
from backend.simulation.core.contracts import OrganDerivatives

__all__ = ["SystolicCoordination"]


class SystolicCoordination(_Reproduced):
    """Publishes `Systole`: 1 while either ventricle is contracting."""

    name = "systolic_coordination"

    def required_pools(self) -> frozenset[str]:
        return frozenset({"left_systole", "right_systole"})

    def contributed_pools(self) -> frozenset[str]:
        return frozenset()

    def provided_signals(self) -> frozenset[str]:
        return frozenset({SYSTOLE})

    def signal_units(self) -> Mapping[str, str]:
        return {SYSTOLE: "dimensionless"}

    def _compute(
        self,
        t: float,
        inputs: Mapping[str, float],
        state: OrganState,
        signals: Mapping[str, float],
    ) -> OrganDerivatives:
        quiet = inputs["left_systole"] < 0.5 and inputs["right_systole"] < 0.5
        return OrganDerivatives(
            derivatives={}, signals={SYSTOLE: 0.0 if quiet else 1.0}
        )
