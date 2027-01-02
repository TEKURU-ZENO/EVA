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
    "nervous",
    "immune",
    "musculoskeletal",
    # "adipose" was here until WP-09 gave it six states of its own; the
    # guard below keeps it from quietly returning.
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


def test_reproduced_entry_cites_a_model_pinned_on_disk():
    """A reproduction claim must name a file whose bytes cannot drift.

    Checked against the manifests rather than a literal identifier, so adding
    a third reference does not require editing this test, and so a claim that
    cites a model EVA does not actually pin fails here. Both pinned models
    must also be claimed by something: a reference acquired and then never
    reproduced is a gap worth failing on.
    """
    import json
    from pathlib import Path

    # A reference is identified by whatever pins its bytes. For the two
    # BioModels files that is an accession; for the respiratory CellML
    # library there is no accession at all, and the thing that fixes the
    # bytes is the commit the modules were fetched at. Both are read from
    # the manifests, so adding a reference does not mean editing this test.
    pinned = {
        json.loads(Path(path).read_text(encoding="utf-8"))["biomodels_id"]
        for path in (
            "models/published/manifest.json",
            "models/published/cardiovascular/manifest.json",
        )
    }
    respiratory = json.loads(
        Path("models/published/respiratory/manifest.json").read_text(encoding="utf-8")
    )
    pinned.add(respiratory["library_commit"][:7])
    # The three endocrine axes, each pinned as its own file under its own key.
    endocrine = json.loads(
        Path("models/published/endocrine/manifest.json").read_text(encoding="utf-8")
    )
    pinned |= {axis["model_id"] for axis in endocrine["axes"].values()}

    # The seventeen Guyton 1972 control submodels, pinned as one set.
    control = json.loads(
        Path("models/published/control/manifest.json").read_text(encoding="utf-8")
    )
    pinned |= {one["model_id"] for one in control["submodels"].values()}

    # The nine WP-09 metabolism deposits.
    metabolic = json.loads(
        Path("models/published/metabolic/manifest.json").read_text(encoding="utf-8")
    )
    pinned |= {one["model_id"] for one in metabolic["deposits"].values()}

    # WP-11's data collection is pinned on disk under the same discipline --
    # a digest per file, recorded in a manifest -- so a reproduction claim
    # may cite one of its releases. These are datasets rather than models,
    # which is why they are named by release.
    biological = json.loads(
        Path("data/reference/manifest.json").read_text(encoding="utf-8")
    )
    pinned |= {one["dataset"] for one in biological["sources"].values()}
    reproduced = [e for e in REGISTRY if e.tier is EvidenceTier.REPRODUCED]

    assert reproduced, "nothing claims to be reproduced"
    cited: set[str] = set()
    for entry in reproduced:
        assert entry.citation, f"{entry.component} claims reproduction with no source"
        named = {name for name in pinned if name in entry.citation}
        assert named, (
            f"{entry.component} cites {entry.citation!r}, which names none of "
            f"the pinned models {sorted(pinned)}"
        )
        cited |= named

    assert cited == pinned, f"pinned but unclaimed: {sorted(pinned - cited)}"


def test_a_non_curated_reference_says_so_wherever_it_is_cited():
    """BioModels curation is a claim about reproducing published figures.

    MODEL2202160001 has not been through it, nor have two of the three
    endocrine deposits, so every entry resting on one of those files has to
    say so where a reader will see it -- in the citation, not in a manifest
    they would have to go and find. Without this the registry would present
    two reproduction claims as equally well attested when one rests on a
    file nobody has checked against its paper.

    The non-curated ids are read from the manifests rather than listed here,
    so a reference that changes branch cannot leave a stale exemption behind.
    """
    import json
    from pathlib import Path

    endocrine = json.loads(
        Path("models/published/endocrine/manifest.json").read_text(encoding="utf-8")
    )
    control = json.loads(
        Path("models/published/control/manifest.json").read_text(encoding="utf-8")
    )
    unchecked = (
        {"MODEL2202160001"}
        | {
            axis["model_id"]
            for axis in endocrine["axes"].values()
            if axis["curation_status"] != "CURATED"
        }
        | {
            one["model_id"]
            for one in control["submodels"].values()
            if one["curation_status"] != "CURATED"
        }
    )
    metabolic = json.loads(
        Path("models/published/metabolic/manifest.json").read_text(encoding="utf-8")
    )
    unchecked |= {
        one["model_id"]
        for one in metabolic["deposits"].values()
        if one["curation_status"] != "CURATED"
    }
    # One cardiovascular, two of the three endocrine axes, all seventeen
    # control submodels, and three of the nine metabolism deposits -- six of
    # those nine carry BioModels' own check.
    assert len(unchecked) == 23, sorted(unchecked)

    for entry in REGISTRY:
        for identifier in unchecked:
            if entry.citation and identifier in entry.citation:
                assert "NON_CURATED" in entry.citation, (
                    f"{entry.component} cites the non-curated {identifier} "
                    f"without saying so: {entry.citation!r}"
                )


def test_unimplemented_organs_listed_explicitly():
    """Everything the vision promises and this slice omits must be named."""
    absent = {
        entry.component
        for entry in REGISTRY
        if entry.tier is EvidenceTier.NOT_IMPLEMENTED
    }

    missing = [name for name in EXPECTED_ABSENT if name not in absent]
    assert not missing, f"not declared absent: {missing}"
    # "cardiovascular" left this list when the partition landed,
    # "respiratory" when gas exchange did, and "adipose" when WP-09 made it
    # an organ with six states of its own. Anything else leaving it should be
    # a deliberate edit here, not a side effect.
    assert "adipose" not in absent, (
        "adipose is declared absent again; if the organ was removed, its "
        "registry entry and this test should say so together"
    )
    assert "cardiovascular" not in absent, (
        "cardiovascular is declared absent again; if the partition was "
        "removed, its registry entry and this test should say so together"
    )
    # Respiratory left the list when ventilation, gas exchange, transport
    # and chemoreceptor control all landed. Two things it does not have must
    # stay named: without them the entry reads as a whole respiratory system
    # rather than one with its venous side and its oxygen sensing held fixed.
    assert any("acid-base" in name for name in absent), (
        "nothing declares acid-base balance absent; a model that carries "
        "carbon dioxide invites the assumption that it computes pH"
    )
    assert any("carotid body" in name for name in absent), (
        "nothing declares the carotid body absent; with its firing held at "
        "nominal the system has no ventilatory response to hypoxia at all"
    )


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


def test_every_endocrine_module_an_entry_names_exists():
    """A registry entry naming an organ that does not exist traces nothing.

    `test_every_baseline_module_is_accounted_for` checks the other
    direction, and only for the glucose baseline, so an endocrine entry
    could name a renamed organ and nothing would notice.
    """
    from backend.organs.endocrine.system import integrated_modules

    organs = set(integrated_modules())
    endocrine_entries = [
        entry
        for entry in REGISTRY
        if entry.modules
        and any(
            word in entry.component for word in ("adrenal", "growth-hormone", "calcium")
        )
    ]
    assert len(endocrine_entries) == 3, [e.component for e in endocrine_entries]
    for entry in endocrine_entries:
        missing = [name for name in entry.modules if name not in organs]
        assert not missing, f"{entry.component} names absent organs: {missing}"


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
