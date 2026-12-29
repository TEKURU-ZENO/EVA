"""Conservation a module declares, rather than a validator assumes.

A balance asks whether the change in what a system stores matches what its
parts report having added and removed. Answering it needs three facts: which
pools store the quantity, which reported rates bring it in from outside, and
which carry it out. Those are facts about an organ, so the organ states them.

The rates are read from `get_outputs`, deliberately, and not from the fluxes
the engine summed. A residual built from the engine's own fluxes is zero
whether or not a flux went missing, because the trajectory and the residual
would come from the same accounting. Reading the self-reports makes the two
sides independent, so a module that reports more than it delivers shows up --
see `tests/validation/test_conservation.py`.
"""

from __future__ import annotations

from dataclasses import dataclass

__all__ = ["AggregateQuantity", "ConservedQuantity"]


@dataclass(frozen=True)
class ConservedQuantity:
    """One module's share of one quantity's book.

    `pools` are the shared pools this module says store the quantity.
    `produces` and `disposes` are keys of this module's own `get_outputs`,
    naming rates that cross the system boundary: production adds from
    outside, disposal removes to outside. Transfers between two pools that
    both hold the quantity are internal and belong in neither -- they cancel
    in the sum over `pools`.
    """

    name: str
    pools: frozenset[str] = frozenset()
    produces: frozenset[str] = frozenset()
    disposes: frozenset[str] = frozenset()

    def __post_init__(self) -> None:
        if not self.name:
            raise ValueError("a conserved quantity needs a name")
        overlap = sorted(self.produces & self.disposes)
        if overlap:
            raise ValueError(
                f"{self.name}: {overlap} declared as both production and "
                f"disposal. One rate cannot be both; split it or pick a sign."
            )
        if not (self.pools or self.produces or self.disposes):
            raise ValueError(
                f"{self.name}: a declaration that names no pool and no rate "
                f"says nothing about the quantity"
            )


@dataclass(frozen=True)
class AggregateQuantity:
    """One quantity's book across every module that keeps part of it.

    `produces` and `disposes` carry the owning module's key alongside the
    output key, because two modules may report rates under the same name and
    a validator has to read each from its own module.
    """

    name: str
    pools: frozenset[str]
    produces: tuple[tuple[str, str], ...]
    disposes: tuple[tuple[str, str], ...]
