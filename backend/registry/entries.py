"""The registry itself.

The `NOT_IMPLEMENTED` entries are this project's own enumeration of the scope
EVA's vision describes. The vision names twenty numbered modules; rather than
transcribe a numbered list that could not be checked against the source
document at the time of writing, the absent components are listed by organ
system and by biological scale, which is what a reader needs in order to know
what this slice does not do. See ledger Ruling 53.
"""

from __future__ import annotations

from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT
from backend.registry.coverage import CoverageEntry, EvidenceTier

__all__ = ["REGISTRY", "entry_for"]

_REFERENCE = (
    "Dalla Man, Rizza & Cobelli (2007), IEEE Trans. Biomed. Eng. "
    "54(10):1740-1749, as encoded in BioModels BIOMD0000000379"
)


def _absent(component: str, notes: str) -> CoverageEntry:
    return CoverageEntry(
        component=component,
        tier=EvidenceTier.NOT_IMPLEMENTED,
        citation=None,
        notes=notes,
    )


REGISTRY: list[CoverageEntry] = [
    CoverageEntry(
        component="glucose-insulin system (gut, liver, pancreas, kidney, periphery)",
        tier=EvidenceTier.REPRODUCED,
        citation=_REFERENCE,
        notes=(
            "The partitioned system reproduces the monolithic published model "
            "to a maximum relative deviation of 1.7e-09 on plasma glucose and "
            "1.0e-08 on plasma insulin, against a criterion of 1e-4, with all "
            "twelve state variables compared separately. This is the only "
            "entry in the registry that rests on a demonstration rather than "
            "on an assertion."
        ),
        modules=[
            "gut",
            "liver",
            "pancreas",
            "kidney",
            "periphery",
            "glucose_distribution",
            "insulin_distribution",
        ],
    ),
    CoverageEntry(
        component="normal-subject parameter set",
        tier=EvidenceTier.PUBLISHED_PARAMETERS,
        citation=_REFERENCE,
        notes=(
            "Every value is transcribed from the curated SBML and carries that "
            "citation. None has been independently calibrated by this project, "
            "and the source paper itself could not be read to cross-check the "
            "transcription -- see the manifest's paper_cross_check field."
        ),
    ),
    CoverageEntry(
        component="renal excretion threshold rule",
        tier=EvidenceTier.PUBLISHED_PARAMETERS,
        citation=_REFERENCE + ", with the rule reconstructed from the paper",
        notes=(
            "The curated SBML hardcodes renal excretion to zero while "
            "declaring k_e1 and k_e2 and referencing neither. EVA implements "
            "the threshold form using those parameters. It contributes exactly "
            "zero to the baseline, so the reproduction claim is unaffected, "
            "but it is active in the type 2 diabetes scenario, which crosses "
            "the threshold. The parameters are published; the rule's exact "
            "form is inferred from their presence."
        ),
    ),
    CoverageEntry(
        component="type-2-diabetes",
        tier=EvidenceTier.UNVALIDATED,
        citation=None,
        notes=(
            "The design anticipated a published parameter set at tier "
            "'published parameters'. No such set was obtainable: the paper's "
            "diabetes section is paywalled and BioModels curates only the "
            "normal subject. The scenario is therefore an explicit "
            "perturbation -- peripheral and hepatic insulin sensitivity and "
            "beta-cell responsivity each halved -- whose directions are "
            "standard pathophysiology and whose magnitudes are this project's "
            "choice. It produces impaired glucose tolerance with a "
            "diabetic-range two-hour value, not frank fasting hyperglycaemia. "
            "It supports no quantitative claim about a patient."
        ),
    ),
    CoverageEntry(
        component=METFORMIN_PD_COMPONENT,
        tier=EvidenceTier.UNVALIDATED,
        citation=None,
        notes=(
            "One-compartment pharmacokinetics with Emax pharmacodynamics. The "
            "implementation reproduces its own Bateman closed form to 1e-8, "
            "which is a statement about the code and not about the drug. Every "
            "pharmacokinetic parameter is an illustrative placeholder, marked "
            "unsourced, chosen for shape. Nothing here is fitted to or checked "
            "against clinical data, and no dosing conclusion may be drawn. "
            "Concretely: at the illustrative E_max the treated arm's fasting "
            "glucose falls below the healthy subject's, which a real drug at a "
            "real dose would not do. The over-correction is left in and "
            "documented rather than tuned away, because tuning an unsourced "
            "parameter until the comparison tells a tidy story is how an "
            "unvalidated model starts looking validated."
        ),
        modules=["pharmacokinetics"],
    ),
    _absent(
        "cardiovascular",
        "No heart, vessels or haemodynamics. The reference model has none, and "
        "the shared blood pools are a compartment owned by the coupling "
        "engine, not a circulation.",
    ),
    _absent("respiratory", "No gas exchange, ventilation or acid-base balance."),
    _absent(
        "nervous",
        "No central or peripheral nervous system. Insulin-independent glucose "
        "utilization, which is largely cerebral, appears only as a constant "
        "drain in the peripheral module.",
    ),
    _absent("immune", "No innate or adaptive immunity, and no inflammation."),
    _absent("musculoskeletal", "No muscle mechanics, bone or exercise response."),
    _absent(
        "adipose",
        "No adipose tissue as a compartment. Fat's contribution appears only "
        "inside lumped peripheral glucose uptake.",
    ),
    _absent("lymphatic", "No lymphatic transport or drainage."),
    _absent("reproductive", "No reproductive endocrinology or pregnancy."),
    _absent("integumentary", "No skin, thermoregulation or wound response."),
    _absent("haematologic", "No blood cells, haemostasis or oxygen carriage."),
    _absent(
        "molecular scale",
        "No gene expression, protein interaction or signalling networks. "
        "Insulin's action is a rate constant, not a receptor.",
    ),
    _absent(
        "cellular scale",
        "No individual cells. The beta cell appears as a secretion rate, not "
        "as a population of cells with their own state.",
    ),
    _absent(
        "tissue scale",
        "No spatial structure, diffusion or mechanics. Every compartment is "
        "well mixed by assumption.",
    ),
    _absent(
        "temporal scale",
        "No ageing, disease progression or adaptation. A simulation covers "
        "hours; nothing in the model changes over years.",
    ),
]


def entry_for(component: str) -> CoverageEntry | None:
    """The registry entry for a component, or None."""
    for entry in REGISTRY:
        if entry.component == component:
            return entry
    return None
