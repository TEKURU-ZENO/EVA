"""The shared medium between organs.

No organ module owns a shared pool. Plasma and tissue glucose, and plasma and
portal insulin, live here and are reached only through the coupling engine.
The liver owns insulin *extraction kinetics*; it does not own the portal pool
it draws from.

There is deliberately no `cardiovascular` module holding the blood: Dalla Man
2007 has no heart, and inventing one to own these pools would be scaffolding
pretending to be physiology. See the design document, section 7.
"""

from __future__ import annotations

from backend.digital_human.state.schema import Pool

__all__ = ["BloodCompartment"]

#: The pools the Dalla Man decomposition exchanges through, with the units the
#: reference model's manifest records for them.
#:
#: These hold the model's *mass* state variables (G_p, G_t, I_p, I_l), not the
#: clinical concentrations. mg/dL glucose and pmol/L insulin -- the numbers a
#: lab reports -- are derived observables, G_p / V_G and I_p / V_I, and are
#: computed where they are reported rather than stored here. Labelling these
#: pools with concentration units would make every flux's unit check a lie.
DEFAULT_POOL_UNITS = {
    "plasma_glucose": "mg/kg",
    "tissue_glucose": "mg/kg",
    "liver_insulin": "pmol/kg",
    "plasma_insulin": "pmol/kg",
    "portal_insulin": "pmol/kg",
}


class BloodCompartment:
    """A named set of shared pools, in a fixed order."""

    def __init__(self, pools: dict[str, Pool]):
        if not pools:
            raise ValueError("a blood compartment with no pools couples nothing")
        for name, pool in pools.items():
            if pool.name != name:
                raise ValueError(
                    f"pool keyed {name!r} is named {pool.name!r}; "
                    f"a pool's key and name must agree"
                )
        self._pools = dict(pools)

    @classmethod
    def default(cls, values: dict[str, float] | None = None) -> BloodCompartment:
        """The four pools of the glucose decomposition, zeroed unless given."""
        values = values or {}
        return cls(
            pools={
                name: Pool(name=name, value=values.get(name, 0.0), unit=unit)
                for name, unit in DEFAULT_POOL_UNITS.items()
            }
        )

    def pool_names(self) -> list[str]:
        """Pool names in the engine's state-vector order."""
        return list(self._pools)

    def initial_values(self) -> list[float]:
        return [pool.value for pool in self._pools.values()]

    def unit(self, name: str) -> str:
        return self._pools[name].unit

    def __contains__(self, name: object) -> bool:
        return name in self._pools

    def __len__(self) -> int:
        return len(self._pools)
