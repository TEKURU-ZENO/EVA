"""The renal and endocrine regulation the SBML export of the reference lost.

`backend.organs.renal.glomerulus`, `.tubules`, `backend.organs.endocrine.raas`
and `.hormonal` reproduce the committed flat SBML exactly, and that file
declares twenty-eight variables without giving them rules. Twenty-two of those
are the nephron's regulatory layer and six more are the sympathetic drive and
aldosterone pool it depends on. Reproduced faithfully, they are constants:
angiotensin cannot reach aldosterone, aldosterone cannot reach the distal
tubule, the macula densa cannot reach renin, and osmolality cannot reach the
collecting duct. The nephron filters and excretes, and regulates nothing.

This module restores them from the authors' own repository, pinned by commit
in `backend.simulation.standards.biouml_reference`.

**The modules that reproduce the export are not changed.** They are how EVA
claims equivalence with a pinned reference, and that claim is about a file
which has these as constants. What is built here is a second layer, used by
`build_regulated_renal_system`, exactly as WP-05 put
`OxygenCoupledTissueMetabolism` beside the pinned `TissueMetabolism` rather
than inside it. Both run; they answer different questions.

**Nothing here retypes a formula.** `recompute` evaluates the pinned text.
What this module adds is the one thing the text leaves implicit: which
quantity each bare name in it refers to.
"""

from __future__ import annotations

from functools import lru_cache

from backend.organs.cardiovascular import CITATION
from backend.simulation.standards import biouml_reference as reference

__all__ = [
    "CITATION",
    "RESTORED",
    "recompute",
    "resolve",
    "restored_operating_point",
]

#: Every frozen quantity this module restores: the renal and endocrine
#: regulatory layer, in the reference's own qualified names. Read from the
#: ledger and the pinned equations rather than listed by hand, so a change to
#: either shows up here instead of being silently contradicted.
RESTORED: tuple[str, ...] = tuple(sorted(reference.frozen_variable_split()[0]))


@lru_cache(maxsize=1)
def _by_bare_name() -> dict[str, tuple[str, ...]]:
    """Every qualified name in the reference, grouped by its bare name."""
    grouped: dict[str, list[str]] = {}
    for qualified in reference.reference_steady_state():
        _, _, bare = qualified.partition("__")
        grouped.setdefault(bare, []).append(qualified)
    return {bare: tuple(sorted(names)) for bare, names in grouped.items()}


def resolve(module: str, name: str) -> str:
    """The qualified quantity a bare `name` in `module`'s formula refers to.

    Within its own module first: two modules may use the same bare name for
    different quantities, and `glucose` is one such -- the hormonal system's
    and the sodium module's are separate variables. Failing that, the name
    belongs to another module, as the sympathetic drive's `MAP` belongs to the
    left ventricle. An ambiguous name is an error rather than a guess.
    """
    own = f"{module}__{name}"
    candidates = _by_bare_name().get(name, ())
    if own in candidates:
        return own
    if len(candidates) == 1:
        return candidates[0]
    if not candidates:
        raise KeyError(f"{module}.{name}: no quantity called {name!r} in the reference")
    raise KeyError(
        f"{module}.{name}: {name!r} is ambiguous across {', '.join(candidates)}"
    )


def recompute(
    module: str,
    variable: str,
    overrides: dict[str, float] | None = None,
) -> float:
    """Evaluate the reference's equation for `module.variable`.

    Inputs come from the reference's own operating point unless `overrides`
    replaces them, keyed by qualified name. An override of a quantity the
    equation does not read changes nothing, which is what lets a whole
    recomputed cascade be passed in at once.
    """
    equation = reference.equation(module, variable)
    state = reference.reference_steady_state()
    supplied = overrides or {}
    names: dict[str, float] = {}
    for bare in reference.free_names(equation.formula):
        qualified = resolve(module, bare)
        names[bare] = supplied.get(qualified, state[qualified])
    return reference.evaluate(equation.formula, names)


def restored_operating_point() -> dict[str, float]:
    """Every restored assignment, recomputed from the reference's own values.

    The reference's steady state with its frozen constants replaced by what
    their equations say. At the reference's operating point this returns the
    constants back, which is the check in
    `tests/organs/test_renal_regulation.py`; away from it, it is the regulated
    nephron's actual state.
    """
    point: dict[str, float] = {}
    for qualified in RESTORED:
        module, variable = qualified.split("__", 1)
        if reference.equation(module, variable).kind == "scalar":
            point[qualified] = recompute(module, variable)
    return point
