"""Every endocrine equation against the EVA organ that carries it.

Three pinned deposits, three shapes. The hypothalamic-pituitary-adrenal and
growth-hormone axes are rate rules and assignment rules, so each row is one
rule. The calcium deposit is a reaction network, so each row is one
reaction, and the rows are generated from the partition's own ownership map
rather than listed here -- a reaction that changed hands would change the
table, which is the point of generating it.

The fourth column is what a reader actually wants: which organ in EVA
evaluates that equation. A reference equation with no organ is a gap, and a
row whose organ does not exist is a stale table; the drift test in
`tests/registry/test_endocrine_traceability.py` catches both.
"""

from __future__ import annotations

import csv
import io
from collections.abc import Sequence

from backend.organs.endocrine import calcium, growth_hormone, hpa
from backend.simulation.standards import calcium_network, endocrine_reference

__all__ = [
    "EQUATION_HEADER",
    "RULE_OWNERS",
    "equation_rows",
    "render_csv",
]

EQUATION_HEADER = (
    "axis",
    "biomodels_id",
    "curation_status",
    "kind",
    "reference_symbol",
    "eva_module",
    "eva_pool_or_state",
    "agreement",
)

#: The two rule-based axes, rule by rule. Written out because there are
#: nine of them and each is a deliberate placement: `f` is the stressor's,
#: not the hypothalamus's, and the two secretagogue gains belong to the
#: organs that read them rather than to the module that publishes the dose.
RULE_OWNERS: dict[tuple[str, str], tuple[str, str, str]] = {
    ("hpa", "c"): (hpa.Hypothalamus.name, "hypophyseal_portal_crh", "rate rule"),
    ("hpa", "a"): (
        hpa.AnteriorPituitary.name,
        "plasma_corticotropin",
        "rate rule",
    ),
    ("hpa", "o"): (hpa.AdrenalCortex.name, "plasma_cortisol", "rate rule"),
    ("hpa", "r"): (
        hpa.GlucocorticoidReceptor.name,
        "glucocorticoid_receptor",
        "rate rule",
    ),
    ("hpa", "f"): (
        hpa.CircadianStressor.name,
        hpa.PSYCHOSOCIAL_STRESS,
        "assignment rule",
    ),
    ("growth_hormone", "GH"): (
        growth_hormone.Somatotrophs.name,
        "plasma_growth_hormone",
        "rate rule",
    ),
    ("growth_hormone", "SRIF_PeV"): (
        growth_hormone.PeriventricularNucleus.name,
        "periventricular_somatostatin",
        "rate rule",
    ),
    ("growth_hormone", "SRIF_ArC"): (
        growth_hormone.ArcuateSomatostatinNeurons.name,
        "arcuate_somatostatin",
        "rate rule",
    ),
    ("growth_hormone", "GHRH"): (
        growth_hormone.ArcuateGhrhNeurons.name,
        "hypophyseal_portal_ghrh",
        "rate rule",
    ),
    ("growth_hormone", "ghr_GHRH"): (
        growth_hormone.GhrhBolus.name,
        "injected_ghrh",
        "rate rule",
    ),
    ("growth_hormone", "inject"): (
        growth_hormone.GhrhBolus.name,
        "injected_ghrh",
        "assignment rule",
    ),
    ("growth_hormone", "F1_GHS"): (
        growth_hormone.Somatotrophs.name,
        "plasma_growth_hormone",
        "assignment rule",
    ),
    ("growth_hormone", "F2_GHS"): (
        growth_hormone.ArcuateGhrhNeurons.name,
        "hypophyseal_portal_ghrh",
        "assignment rule",
    ),
    ("growth_hormone", "dghr_GHRH_dt"): (
        growth_hormone.GhrhBolus.name,
        "injected_ghrh",
        "assignment rule (restated derivative; not evaluated)",
    ),
}

#: What each axis's partition was measured to agree with, to what. One
#: sentence per axis rather than per row, because the measurement is of the
#: assembled axis and not of a rule in isolation.
_AGREEMENT: dict[str, str] = {
    "hpa": "derivatives 1e-12; 24 h trajectory 1.6e-07 of range",
    "growth_hormone": "derivatives 1e-12; 12 h bolus run 8.4e-09 of range",
    "calcium": "derivatives bit-exact (0.0); 96 h run 2.1e-08 of range",
}


def equation_rows() -> list[tuple[str, ...]]:
    """One row per reference equation, across all three axes."""
    rows: list[tuple[str, ...]] = []

    for axis_key in ("hpa", "growth_hormone"):
        axis = endocrine_reference.axis(axis_key)
        for (key, symbol), (module, target, kind) in RULE_OWNERS.items():
            if key != axis_key:
                continue
            rows.append(
                (
                    axis_key,
                    axis.model_id,
                    axis.curation_status,
                    kind,
                    symbol,
                    module,
                    target,
                    _AGREEMENT[axis_key],
                )
            )

    axis = endocrine_reference.axis("calcium")
    owner = {
        identifier: module
        for module, identifiers in calcium.OWNED_REACTIONS.items()
        for identifier in identifiers
    }
    for reaction in calcium_network.reactions():
        touched = sorted(calcium.POOL_NAMES[symbol] for symbol in reaction.touches)
        rows.append(
            (
                "calcium",
                axis.model_id,
                axis.curation_status,
                f"reaction ({reaction.compartment or 'transport'})",
                reaction.identifier,
                owner[reaction.identifier],
                " ".join(touched),
                _AGREEMENT["calcium"],
            )
        )
    return rows


def render_csv(header: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    """The table as CSV, with newline endings on every platform."""
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(header)
    writer.writerows(rows)
    return buffer.getvalue()
