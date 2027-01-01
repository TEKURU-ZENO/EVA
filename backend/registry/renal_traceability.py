"""What each restored renal equation is, and how closely it lands.

One row per quantity the SBML deposit froze and the authors' repository
restores. The formula is the reference's own text; `frozen_constant` is what
the deposit gives; `recomputed` is what the equation returns at the deposit's
operating point; `relative_difference` is between them. The table is generated
rather than kept by hand, so it cannot drift from either the pinned equations
or the code that evaluates them.
"""

from __future__ import annotations

import csv
import io
from collections.abc import Sequence

from backend.organs.renal.regulated import (
    RegulatedAldosterone,
    RegulatedDiuresis,
    RegulatedGlomerularFiltration,
    RegulatedHormonalSystem,
    RegulatedTubularSodium,
)
from backend.organs.renal.regulation import RESTORED, recompute
from backend.simulation.standards import biouml_reference as reference

__all__ = [
    "EQUATION_HEADER",
    "IMPLEMENTED_BY",
    "equation_rows",
    "render_csv",
]

#: Which regulated module evaluates each restored quantity. A quantity with
#: no module is restored and checked but not yet wired into one -- the
#: sympathetic drive's three terms are the case: the pinned
#: `NeurohumoralControl` publishes the drive as the deposit's constant, and
#: replacing it reaches past the nephron into the baroreflex, which is WP-08.
IMPLEMENTED_BY: dict[str, str] = {
    "Aldosterone__C_al": RegulatedAldosterone.name,
    "Aldosterone__N_al": RegulatedAldosterone.name,
    "Aldosterone__N_als": RegulatedAldosterone.name,
    "Aldosterone__ksi_at": RegulatedAldosterone.name,
    "Aldosterone__ksi_k_sod": RegulatedAldosterone.name,
    "Sodium__eta_pt_sodreab": RegulatedGlomerularFiltration.name,
    "Sodium__Fi_pt_sodreab": RegulatedGlomerularFiltration.name,
    "Sodium__gamma_at": RegulatedGlomerularFiltration.name,
    "Sodium__gamma_filsod": RegulatedGlomerularFiltration.name,
    "Sodium__gamma_rsna": RegulatedGlomerularFiltration.name,
    "Sodium__eta_dt_sodreab": RegulatedTubularSodium.name,
    "Sodium__Fi_dt_sodreab": RegulatedTubularSodium.name,
    "Sodium__psi_al": RegulatedTubularSodium.name,
    "Sodium__eta_cd_sodreab": RegulatedTubularSodium.name,
    "Sodium__Fi_cd_sodreab": RegulatedTubularSodium.name,
    "Sodium__lambda_dt": RegulatedTubularSodium.name,
    "Sodium__lambda_anp": RegulatedTubularSodium.name,
    "Diuresis__Fi_t_wreab": RegulatedDiuresis.name,
    "Diuresis__mu_adh": RegulatedDiuresis.name,
    "Hormonal_system__C_adh": RegulatedHormonalSystem.name,
    "Hormonal_system__osmolality": RegulatedHormonalSystem.name,
}

EQUATION_HEADER = (
    "reference_module",
    "reference_symbol",
    "kind",
    "formula",
    "reads",
    "frozen_constant",
    "recomputed",
    "relative_difference",
    "eva_module",
)


def equation_rows() -> list[tuple[str, ...]]:
    """One row per restored equation, measured against its frozen constant."""
    state = reference.reference_steady_state()
    rows: list[tuple[str, ...]] = []
    for qualified in RESTORED:
        module, variable = qualified.split("__", 1)
        equation = reference.equation(module, variable)
        recomputed = recompute(module, variable)
        frozen = state[qualified]
        if equation.kind == "rate":
            # A derivative's target at a steady state is zero, not the stored
            # value, so a ratio against the stored value would mean nothing.
            difference = "n/a (rate; vanishes at steady state)"
        else:
            difference = f"{abs(recomputed - frozen) / abs(frozen):.3e}"
        rows.append(
            (
                module,
                variable,
                equation.kind,
                equation.formula,
                " ".join(sorted(reference.free_names(equation.formula))),
                repr(frozen),
                repr(recomputed),
                difference,
                IMPLEMENTED_BY.get(qualified, "not wired into a module (see WP-08)"),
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
