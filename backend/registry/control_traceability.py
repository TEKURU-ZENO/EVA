"""Every rule of the control layer, traced to the organ that carries it.

Two hundred and nine rules across seventeen files is more than anyone will
check by reading, so this table is derived from the committed SBML rather
than retyped: the submodel, its BioModels id and curation status, the rule's
kind, the symbol, the EVA organ that owns it, and whether the quantity
crosses an organ boundary. A rule that moved would change the table, and
the drift test in `tests/registry/test_control_traceability.py` fails.

The agreement column is the only judgement in it, and it records the
cross-link measurement: whether the quantity a consumer reads agrees with
what its producer computes at the reference's own initial state. Nine of
the twenty-one agree to the last digit; the rest differ by the distance
between two operating points, which is a property of the deposit and not of
this code.
"""

from __future__ import annotations

from collections.abc import Sequence
from typing import cast

from backend.organs.control.partition import component_name
from backend.simulation.standards import control_network as network
from backend.simulation.standards import control_reference as reference

__all__ = [
    "EQUATION_HEADER",
    "equation_rows",
    "render_csv",
]

EQUATION_HEADER = (
    "submodel",
    "biomodels_id",
    "curation_status",
    "kind",
    "reference_symbol",
    "eva_organ",
    "crosses_organ_boundary",
    "agreement",
)

#: What the submodel file calls itself, keyed by EVA's reference key. The
#: merged network names an owner by the file's own model name, which is not
#: the key the manifest uses.
_OWNER_OF_KEY: dict[str, str] = {
    "aldosterone": "Aldosterone",
    "angiotensin": "Angiotensin",
    "antidiuretic_hormone": "AntidiureticHormone",
    "atrial_natriuretic_peptide": "AtrialNatriureticPeptide",
    "autonomics": "Autonomics",
    "capillary_dynamics": "CapillaryDynamics",
    "electrolytes": "Electrolytes",
    "heart_hypertrophy": "HeartHypertrophy",
    "heart_rate_stroke_volume": "HeartRateStrokeVolume",
    "muscle_blood_flow": "MuscleBloodFlowControl",
    "non_muscle_blood_flow": "NonMuscleBloodFlowControl",
    "pulmonary_fluid": "PulmonaryFluidDynamics",
    "pulmonary_oxygen": "PulmonaryOxygenIntake",
    "red_cells": "RedCells_Viscosity",
    "stress_relaxation": "StressRelaxation",
    "thirst_salt_appetite": "ThirstDrinking_SaltAppetite",
    "volume_receptors": "volumeReceptors",
}


def _organ_of_owner() -> dict[str, str]:
    """Which EVA organ carries each submodel, from the components."""
    placed: dict[str, str] = {}
    for component in network.components():
        name = component_name(component)
        for member in component:
            placed[member] = name
    return placed


def equation_rows() -> list[tuple[str, ...]]:
    """One row per assignment and rate rule, across all seventeen files."""
    net = network._network()
    organs = _organ_of_owner()
    organs_of = organs
    crossing = {
        (consumer, quantity): producer
        for consumer, quantity, producer in network.cross_links()
        if organs_of[consumer] != organs_of[producer]
    }
    agreement = {link["quantity"]: link for link in network.consistency()}

    rows: list[tuple[str, ...]] = []
    for key in reference.SUBMODELS:
        entry = reference.submodel(key)
        owner = _OWNER_OF_KEY[key]
        own = sorted(name for name, holder in net.owner.items() if holder == owner)
        for symbol in own:
            kind = "rate" if symbol in net.rates else "assignment"
            consumers = sorted(
                consumer for (consumer, quantity) in crossing if quantity == symbol
            )
            if consumers:
                # Two consumers in one organ is one boundary, not two.
                boundary = "read by " + ", ".join(
                    sorted({organs[consumer] for consumer in consumers})
                )
                link = agreement.get(symbol)
                verdict = (
                    "producer and consumer agree"
                    if link and link["agrees"]
                    else (
                        "frozen {:.6g} vs restored {:.6g}".format(
                            cast("float", link["frozen"]),
                            cast("float", link["restored"]),
                        )
                        if link
                        else "not measured"
                    )
                )
            else:
                boundary = "no"
                verdict = "internal to its organ"
            rows.append(
                (
                    key,
                    entry.model_id,
                    entry.curation_status,
                    kind,
                    symbol,
                    organs[owner],
                    boundary,
                    verdict,
                )
            )
    return rows


def render_csv(header: Sequence[str], rows: Sequence[Sequence[str]]) -> str:
    """The table as CSV, newline-terminated, in the order given."""
    lines = [",".join(header)]
    for row in rows:
        lines.append(",".join(f'"{field}"' if "," in field else field for field in row))
    return "\n".join(lines) + "\n"
