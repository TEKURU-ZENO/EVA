"""The model coverage registry.

EVA's vision spans five biological scales and a whole body. This slice
implements a glucose-insulin system in five organs. The registry is where that
gap is stated rather than left for a reader to discover, and where any output
depending on an unvalidated component gets labelled.
"""

import pytest

from backend.disease.metabolic.t2d import T2D_PARAMETERS
from backend.experiments.config import BASELINE_CONFIG, build_baseline
from backend.experiments.runner import run_experiment
from backend.pharmacology.intervention import METFORMIN_PD_COMPONENT, Intervention
from backend.registry.coverage import (
    REQUIRES_LABEL,
    CoverageEntry,
    EvidenceTier,
    conflicting_evidence,
    unvalidated_components,
)
from backend.registry.entries import REGISTRY, entry_for
from backend.simulation.core.contracts import OrganSimulator

#: Organ systems and scales the vision names and this slice does not build.
#: Declared here, so the registry must satisfy the list rather than define it.
EXPECTED_ABSENT = (
    "cardiovascular",
    "respiratory",
    "nervous",
    "immune",
    "musculoskeletal",
    "adipose",
    "lymphatic",
    "reproductive",
    "integumentary",
    "haematologic",
    "molecular scale",
    "cellular scale",
    "tissue scale",
    "temporal scale",
)


def test_registry_has_an_entry_at_each_populated_tier():
    tiers = {entry.tier for entry in REGISTRY}

    assert EvidenceTier.REPRODUCED in tiers
    assert EvidenceTier.PUBLISHED_PARAMETERS in tiers
    assert EvidenceTier.UNVALIDATED in tiers
    assert EvidenceTier.NOT_IMPLEMENTED in tiers


def test_reproduced_entry_cites_the_demonstration():
    reproduced = [e for e in REGISTRY if e.tier is EvidenceTier.REPRODUCED]

    assert reproduced, "nothing claims to be reproduced"
    for entry in reproduced:
        assert entry.citation, f"{entry.component} claims reproduction with no source"
        assert "BIOMD0000000379" in entry.citation


def test_unimplemented_organs_listed_explicitly():
    """Everything the vision promises and this slice omits must be named."""
    absent = {
        entry.component
        for entry in REGISTRY
        if entry.tier is EvidenceTier.NOT_IMPLEMENTED
    }

    missing = [name for name in EXPECTED_ABSENT if name not in absent]
    assert not missing, f"not declared absent: {missing}"


def test_nothing_unimplemented_claims_a_citation():
    for entry in REGISTRY:
        if entry.tier is EvidenceTier.NOT_IMPLEMENTED:
            assert entry.citation is None, (
                f"{entry.component} is not implemented but cites {entry.citation}"
            )


def test_every_entry_has_notes():
    for entry in REGISTRY:
        assert entry.notes.strip(), f"{entry.component} has no explanation"


def test_registry_components_are_unique():
    components = [entry.component for entry in REGISTRY]
    assert len(components) == len(set(components))


def test_an_unvalidated_entry_cannot_claim_independent_evidence():
    with pytest.raises(ValueError):
        CoverageEntry(
            component="wishful",
            tier=EvidenceTier.NOT_IMPLEMENTED,
            citation="a paper that cannot describe code that does not exist",
            notes="x",
        )


def test_metformin_is_registered_as_unvalidated():
    entry = entry_for(METFORMIN_PD_COMPONENT)

    assert entry is not None
    assert entry.tier is EvidenceTier.UNVALIDATED
    assert entry.tier in REQUIRES_LABEL


def test_t2d_is_not_registered_as_published_parameters():
    """The design expected a published set; no such set was obtainable.

    See ledger Rulings 48 and 52: the paper is paywalled and BioModels curates
    only the normal subject, so the T2D scenario is a labelled perturbation and
    the registry must not grant it a tier it has not earned.
    """
    entry = entry_for("type-2-diabetes")

    assert entry is not None
    assert entry.tier is not EvidenceTier.PUBLISHED_PARAMETERS
    assert entry.tier in REQUIRES_LABEL


def test_baseline_run_is_not_flagged(tmp_path):
    """The reproduced model depends on nothing unvalidated."""
    short = BASELINE_CONFIG.model_copy(update={"name": "clean", "t_end_min": 30.0})
    record = run_experiment(short, tmp_path)

    assert record.unvalidated_components == []


def test_run_touching_metformin_is_flagged(tmp_path):
    """A treated scenario must carry the label into its record."""
    treated = BASELINE_CONFIG.model_copy(
        update={
            "name": "treated",
            "t_end_min": 30.0,
            "interventions": [
                Intervention(
                    drug="metformin",
                    dose_mg=500.0,
                    times_min=[0.0],
                    target="egp",
                )
            ],
        }
    )
    record = run_experiment(treated, tmp_path)

    assert record.unvalidated_components, "a treated run carries no label"
    assert any(
        "metformin" in component for component in record.unvalidated_components
    ), record.unvalidated_components


def test_run_on_unsourced_parameters_is_flagged(tmp_path):
    """A scenario built on unsourced numbers must say so, module or not.

    The T2D scenario changes no module -- it only perturbs parameters -- so
    inspecting the engine's modules would miss it entirely.
    """
    diabetic = BASELINE_CONFIG.model_copy(
        update={"name": "t2d", "parameters": T2D_PARAMETERS, "t_end_min": 30.0}
    )
    record = run_experiment(diabetic, tmp_path)

    assert any(
        "unsourced parameter" in component
        for component in record.unvalidated_components
    ), record.unvalidated_components


def test_unvalidated_components_reads_the_assembled_engine():
    from backend.experiments.config import build_baseline

    assert unvalidated_components(build_baseline(BASELINE_CONFIG)) == []


# -- contract V2: the module's own declaration ----------------------------


def test_no_module_in_the_baseline_contradicts_the_registry():
    """The registry and the module now both record the tier. They must agree.

    Before contract V2 only the registry said it, so there was nothing to
    disagree with. Now that a module declares its own standing, the two
    records can drift, and this is where that shows.
    """
    engine = build_baseline(BASELINE_CONFIG)

    assert conflicting_evidence(engine) == []


def test_every_baseline_module_is_accounted_for():
    """A module covered by no entry and declaring nothing is the hole V2 closes.

    Either the registry covers the module, or the module declares a tier that
    is not the default. A module that does neither would reach a run with
    nobody having said anything about it.
    """
    engine = build_baseline(BASELINE_CONFIG)
    covered = {module for entry in REGISTRY for module in entry.modules}

    silent = [
        key
        for key in engine.evaluation_order()
        if key not in covered
        and engine.module(key).evidence() is EvidenceTier.UNVALIDATED
        and type(engine.module(key)).evidence is OrganSimulator.evidence
    ]

    assert silent == []
