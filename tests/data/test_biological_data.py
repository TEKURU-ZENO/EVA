"""The curated collection: ingested, harmonized, QC'd and queryable.

WP-11's acceptance is "at least two modalities are ingested, harmonized,
QC'd and queryable with complete sample provenance". These are that claim.
"""

from __future__ import annotations

import json

import pytest

from backend.data import store
from backend.data.harmonization.identifiers import (
    agreement,
    crosswalk,
    join_on_gene,
    unversioned,
)
from backend.data.provenance.manifest import (
    MANIFEST_PATH,
    ProvenanceDrift,
    records,
    source,
    verify,
)
from backend.data.quality_control.checks import (
    CAVEATS,
    coverage_gaps,
    disagreements,
    missingness,
    organ_agreement,
    suspect,
    tissue_specificity,
)
from backend.data.registry.collection import (
    COLLECTION,
    by_symbol,
    organs,
    symbols,
    without_gtex_tissue,
)

MODALITIES = ("uniprot_proteins", "gtex_median_expression")


# -- ingested ----------------------------------------------------------


def test_two_modalities_are_recorded() -> None:
    # The manifest is shared: WP-12 records its Reactome files in the same
    # file. So these two must be present and correctly labelled, not alone.
    assert set(MODALITIES) <= set(records())
    assert {source(key).modality for key in MODALITIES} == {
        "proteomics",
        "transcriptomics",
    }


def test_both_files_verify_against_their_digests() -> None:
    for key in MODALITIES:
        assert verify(key)


def test_every_curated_molecule_is_present_in_both_modalities() -> None:
    found = missingness()
    assert found["curated"] == len(COLLECTION) == 29
    assert found["proteomics"] == found["curated"]
    assert found["transcriptomics"] == found["curated"]


def test_the_collection_is_curated_rather_than_crawled() -> None:
    # WP-11: "Avoid downloading every available dataset. Build a carefully
    # curated reference collection first." Twenty-nine molecules across
    # twelve organs, each one the correlate of something EVA models.
    assert len(COLLECTION) == 29
    assert len(organs()) == 12
    assert all(molecule.role for molecule in COLLECTION)


def test_tissue_metadata_covers_the_whole_release() -> None:
    assert len(store.tissues()) == 54
    assert "Pancreas" in store.tissues()


# -- harmonized --------------------------------------------------------


def test_the_versioned_join_loses_most_of_the_collection() -> None:
    # The finding this subpackage exists for. Joining on the identifier as
    # each source gives it matches nine of twenty-nine; joining on the
    # accession matches all of them. The loss is silent in both directions.
    measured = agreement()
    assert measured["molecules"] == 29
    assert measured["unversioned"] == 29
    assert measured["versioned"] == 9


def test_the_accession_join_resolves_every_molecule() -> None:
    assert len(crosswalk()) == 29
    for entry in crosswalk():
        assert entry.gene.startswith("ENSG")
        assert entry.uniprot_accession


def test_unversioned_strips_only_the_release_suffix() -> None:
    assert unversioned("ENSG00000174697.6") == "ENSG00000174697"
    assert unversioned("ENSG00000174697") == "ENSG00000174697"


def test_the_release_suffix_is_kept_as_provenance() -> None:
    # Dropping it entirely would be the opposite mistake: it records which
    # annotation release a number was computed against.
    entry = join_on_gene("LEP")
    assert entry.gtex_versioned.startswith(f"{entry.gene}.")
    assert all(one.startswith(f"{entry.gene}.") for one in entry.uniprot_versioned)
    assert not entry.versions_agree


def test_one_protein_can_map_to_two_genes() -> None:
    # A real case in this collection, not a parsing error.
    entry = join_on_gene("SLC2A4")
    assert len(entry.uniprot_versioned) == 2


# -- quality controlled ------------------------------------------------


def test_most_of_eva_s_organ_assignments_are_confirmed_by_the_atlas() -> None:
    # A falsifiable prediction about EVA's partition, checked against data
    # EVA had no part in producing: if EVA says the pancreas secretes
    # insulin, the pancreas should be where the transcript is.
    verdict = organ_agreement()
    assert sum(verdict.values()) == 23
    assert len(verdict) == 29


def test_every_disagreement_has_a_documented_cause() -> None:
    # The six that disagree are not reassignments. Each has a named
    # limitation of bulk tissue transcriptomics behind it, and a test that
    # merely tolerated them would be hiding the interesting part.
    assert set(disagreements()) == set(CAVEATS)
    for symbol in disagreements():
        reason = suspect(symbol)
        assert reason is not None
        assert reason[0] in {
            "rare-cell dilution",
            "isoform invisibility",
            "name against expression",
            "atlas coverage",
        }
        assert len(reason[1]) > 40


def test_insulin_is_overwhelmingly_pancreatic() -> None:
    # The clearest confirmation in the collection, and the reason the
    # prediction is worth making at all.
    found = tissue_specificity("INS")
    assert found.top == "Pancreas"
    assert found.fold > 1000


def test_a_coverage_gap_is_not_a_missing_value() -> None:
    # Re-fetching cannot fix it: the gap is in the atlas.
    assert set(coverage_gaps()) == {"parathyroid"}
    assert without_gtex_tissue() == ("PTH",)
    assert by_symbol("PTH").expected_tissue is None


def test_an_unsampled_tissue_is_refused_by_name() -> None:
    with pytest.raises(KeyError, match="no record for tissue"):
        store.expression_in("INS", "Parathyroid")


# -- queryable, with provenance ----------------------------------------


def test_a_protein_record_is_queryable() -> None:
    found = store.protein("INS")
    assert found["accession"] == "P01308"
    assert found["length"] == 110  # preproinsulin


def test_expression_is_queryable_by_tissue() -> None:
    assert store.expression_in("INS", "Pancreas") > 1000
    assert store.expression_in("LEP", "Adipose_Subcutaneous") > 100


def test_every_modality_carries_complete_provenance() -> None:
    # "Complete sample provenance": no value can be read out of this package
    # without its source, release, query, retrieval time, digest, licence
    # and citation being available beside it.
    for key in MODALITIES:
        found = store.provenance_of(key)
        for field in (
            "citation",
            "dataset",
            "endpoint",
            "licence",
            "modality",
            "query",
            "retrieved_at",
            "sha256",
            "source",
        ):
            assert found[field], f"{key} has no {field}"


def test_the_licence_of_each_modality_is_recorded() -> None:
    assert "CC BY 4.0" in source("uniprot_proteins").licence
    assert "open-access" in source("gtex_median_expression").licence


def test_the_release_is_recorded_for_versioning() -> None:
    # Both sources ask a redistributor to say which data it carries.
    assert source("gtex_median_expression").dataset == "gtex_v10"


def test_only_open_access_summary_data_was_taken() -> None:
    # No individual-level genotypes, no donor metadata: those are protected
    # and held behind an access request, and nothing here asks for them.
    licence = source("gtex_median_expression").licence
    assert "never individual-level" in licence
    assert "dbGaP" in licence
    payload = json.loads(
        source("gtex_median_expression").file.read_text(encoding="utf-8")
    )
    # Every record is an aggregate: a median over a tissue, with no donor.
    assert all(
        set(record) == {"gencode_id", "median", "symbol", "tissue", "unit"}
        for record in payload
    )


def test_a_query_refuses_an_uncurated_symbol() -> None:
    with pytest.raises(KeyError, match="not in the curated collection"):
        store.protein("TP53")


def test_drift_in_a_committed_file_is_refused() -> None:
    record = source("uniprot_proteins")
    original = record.file.read_bytes()
    try:
        record.file.write_bytes(original + b"\n")
        store._load.cache_clear()
        with pytest.raises(ProvenanceDrift, match="digests"):
            verify("uniprot_proteins")
    finally:
        record.file.write_bytes(original)
        store._load.cache_clear()
    assert verify("uniprot_proteins")


def test_the_manifest_is_committed_and_parses() -> None:
    parsed = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))
    assert set(MODALITIES) <= set(parsed["sources"])
    assert "curated" in parsed["note"]
    assert symbols()[0] == "INS"


def test_writing_the_manifest_keeps_sources_another_script_owns() -> None:
    # Each fetch script owns its own keys. WP-12 adds Reactome sources to
    # the same manifest, and a write that replaced the whole sources map
    # would delete whichever modality was fetched least recently -- silently,
    # and only noticed when a digest check reported a file it no longer
    # knew about.
    from dataclasses import replace

    from backend.data.provenance.manifest import load_manifest, write_manifest

    original = MANIFEST_PATH.read_bytes()
    try:
        mine = replace(source("uniprot_proteins"), key="uniprot_proteins")
        write_manifest([mine], note="only one source given")
        load_manifest.cache_clear()
        records.cache_clear()
        after = set(records())
        assert "gtex_median_expression" in after, (
            "a source this write did not mention was dropped"
        )
        assert "uniprot_proteins" in after
    finally:
        MANIFEST_PATH.write_bytes(original)
        load_manifest.cache_clear()
        records.cache_clear()
    assert set(MODALITIES) <= set(records())
